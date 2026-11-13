# =============================================================================
# scripts/spatial_cnv.R  (VisiumFlow) - Spatial CNV
# fastCNV (Cabrejas et al. 2025, bioRxiv; human, Visium and Visium HD) or a
# built-in smoothed-expression CNV score (the inferCNV/CopyKAT idea): gene
# expression relative to normal reference spots, averaged over windows of
# neighbouring genes along each chromosome. Clones are k-means clusters of the
# window profiles. Results: 'cnv_score' and 'cnv_clone' metadata columns.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

# data.frame(gene, chr, start) ordered along the genome.
vst_sp_gene_positions <- function(species = "human") {
  hook <- getOption("vstdavis.gene_positions")
  if (is.data.frame(hook)) return(hook)
  pos <- NULL
  if (identical(species, "human") && requireNamespace("fastCNV", quietly = TRUE)) {
    env <- new.env()
    ok <- tryCatch({ utils::data("geneMetadata", package = "fastCNV", envir = env); TRUE }, error = function(e) FALSE)
    if (ok && exists("geneMetadata", envir = env)) {
      gm <- as.data.frame(get("geneMetadata", envir = env))
      pos <- data.frame(gene = gm$hgnc_symbol, chr = gm$chromosome_name, start = gm$start_position, stringsAsFactors = FALSE)
    }
  }
  if (is.null(pos)) {
    db_pkg <- if (identical(species, "mouse")) "EnsDb.Mmusculus.v79" else "EnsDb.Hsapiens.v86"
    if (!(requireNamespace(db_pkg, quietly = TRUE) && requireNamespace("ensembldb", quietly = TRUE))) {
      stop("Gene positions are needed: install '", db_pkg, "' (BiocManager::install('", db_pkg, "'))",
           if (identical(species, "human")) " or the fastCNV package." else ".")
    }
    db <- get(db_pkg, envir = asNamespace(db_pkg))
    g <- as.data.frame(ensembldb::genes(db, columns = c("gene_name", "seq_name", "gene_seq_start"), return.type = "data.frame"))
    pos <- data.frame(gene = g$gene_name, chr = g$seq_name, start = g$gene_seq_start, stringsAsFactors = FALSE)
  }
  pos$chr <- sub("^chr", "", as.character(pos$chr))
  autosomes <- if (identical(species, "mouse")) as.character(1:19) else as.character(1:22)
  pos <- pos[pos$chr %in% c(autosomes, "X") & !is.na(pos$gene) & nzchar(pos$gene), , drop = FALSE]
  pos <- pos[!duplicated(pos$gene), , drop = FALSE]
  chr_num <- suppressWarnings(as.integer(pos$chr))
  chr_num[pos$chr == "X"] <- length(autosomes) + 1L
  pos <- pos[order(chr_num, pos$start), , drop = FALSE]
  pos$chr <- factor(pos$chr, levels = c(autosomes, "X"))
  rownames(pos) <- NULL
  pos
}

datainput_sp_cnv <- function(index_object, index_annotation_field = NULL, index_method = "fastcnv",
                             index_species = "human", index_groupby = "predicted", index_reference = NULL,
                             index_window = 101, index_clones = 4) {
  obj <- index_object
  method <- as.character(index_method %||% "fastcnv")
  species <- as.character(index_species %||% "human")
  clones <- max(2, as.integer(index_clones %||% 4))
  window <- max(21, as.integer(index_window %||% 101))
  groups <- vst_sp_group_values(obj, index_groupby, index_annotation_field)
  refs <- intersect(as.character(index_reference %||% character()), unique(groups))
  if (length(refs)) {
    message("Reference (normal) groups: ", paste(refs, collapse = ", "), " (", sum(groups %in% refs), " spots/bins).")
  } else {
    message("No reference groups chosen; the average of all spots/bins is used as the normal reference.")
  }
  coords <- vst_sp_coords(obj)

  res <- if (identical(method, "fastcnv")) {
    vst_sp_cnv_fastcnv(obj, groups, refs, species, clones)
  } else {
    vst_sp_cnv_builtin(obj, groups, refs, species, window, clones)
  }
  obj$cnv_score <- res$score[colnames(obj)]
  obj$cnv_clone <- factor(res$clone[colnames(obj)], levels = sort(unique(res$clone)))

  # heatmap of the mean window profile per group (clusters / cell types) and clone
  prof <- res$group_profiles
  win <- res$windows
  long <- data.frame(group = rep(rownames(prof), ncol(prof)), window = rep(colnames(prof), each = nrow(prof)),
                     value = as.vector(prof), stringsAsFactors = FALSE)
  long$chr <- win$chr[match(long$window, win$window)]
  long$pos <- win$index[match(long$window, win$window)]
  lim <- stats::quantile(abs(long$value), 0.99, na.rm = TRUE)
  lim <- if (is.finite(lim) && lim > 0) lim else 1
  long$value <- pmax(pmin(long$value, lim), -lim)
  long$group <- factor(long$group, levels = rev(rownames(prof)))
  plot1 <- ggplot2::ggplot(long, ggplot2::aes(x = pos, y = group, fill = value)) +
    ggplot2::geom_raster() +
    ggplot2::facet_grid(. ~ chr, scales = "free_x", space = "free_x", switch = "x") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                                  limits = c(-lim, lim), name = "Relative\nexpression") +
    ggplot2::labs(x = "Chromosome", y = NULL, title = paste("CNV profile by", vst_sp_group_labels[[index_groupby]] %||% "group", "and CNV clone"),
                  subtitle = if (length(refs)) paste("Reference:", paste(refs, collapse = ", ")) else "Reference: average of all spots/bins") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(0.5, "pt"), strip.placement = "outside",
                   strip.text.x = ggplot2::element_text(size = 7), panel.grid = ggplot2::element_blank())

  plot2 <- vst_sp_map(obj, "cnv_score", legend_title = res$score_label, coords = coords, discrete = FALSE)
  plot3 <- vst_sp_map(obj, "cnv_clone", legend_title = "CNV clone", coords = coords)

  g <- groups[colnames(obj)]
  table1 <- data.frame(
    group = names(tapply(obj$cnv_score, g, mean)),
    spots = as.vector(table(g)[names(tapply(obj$cnv_score, g, mean))]),
    mean_cnv_score = round(as.vector(tapply(obj$cnv_score, g, mean)), 5),
    median_cnv_score = round(as.vector(tapply(obj$cnv_score, g, stats::median)), 5),
    reference = names(tapply(obj$cnv_score, g, mean)) %in% refs,
    stringsAsFactors = FALSE
  )
  table1 <- table1[order(-table1$mean_cnv_score), , drop = FALSE]
  rownames(table1) <- NULL
  table2 <- data.frame(cell = colnames(obj), sample = coords[colnames(obj), "sample"], group = g,
                       cnv_score = round(obj$cnv_score, 5), cnv_clone = as.character(obj$cnv_clone), stringsAsFactors = FALSE)
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = table1, table2 = table2, object = obj,
       labels = data.frame(cell = colnames(obj), cnv_score = obj$cnv_score, cnv_clone = as.character(obj$cnv_clone)),
       text_summary = res$score_label)
}

# ---------------------------------------------------------------------------
# Built-in: smoothed relative expression along the genome
# ---------------------------------------------------------------------------
vst_sp_cnv_builtin <- function(obj, groups, refs, species, window, clones) {
  expr <- vst_sp_lognorm(obj)
  pos <- vst_sp_gene_positions(species)
  pos <- pos[pos$gene %in% rownames(expr), , drop = FALSE]
  if (nrow(pos) < 500) stop("Only ", nrow(pos), " genes could be placed on chromosomes. Check the species setting.")
  # keep the most expressed genes (CNV signal is unreliable for rarely detected genes)
  mean_expr <- Matrix::rowMeans(expr[pos$gene, , drop = FALSE])
  keep_n <- min(nrow(pos), 7000)
  pos <- pos[pos$gene %in% names(sort(mean_expr, decreasing = TRUE))[seq_len(keep_n)], , drop = FALSE]
  message("Using ", nrow(pos), " expressed genes placed along ", length(unique(pos$chr)), " chromosomes.")
  E <- expr[pos$gene, colnames(obj), drop = FALSE]
  ref_cells <- if (length(refs)) names(groups)[groups %in% refs] else colnames(obj)
  ref_mean <- Matrix::rowMeans(E[, intersect(ref_cells, colnames(E)), drop = FALSE])

  # window matrix: windows x genes (mean of 'window' consecutive genes, step = window/5, within a chromosome)
  step <- max(5, floor(window / 5))
  rows_i <- integer(); cols_j <- integer(); win_chr <- character(); win_name <- character()
  wi <- 0L
  for (ch in levels(droplevels(pos$chr))) {
    gi <- which(pos$chr == ch)
    if (length(gi) < 10) next
    w <- min(window, length(gi))
    starts <- unique(c(seq(1, length(gi) - w + 1, by = step), length(gi) - w + 1))
    for (st in starts) {
      wi <- wi + 1L
      rows_i <- c(rows_i, rep(wi, w)); cols_j <- c(cols_j, gi[st:(st + w - 1)])
      win_chr <- c(win_chr, ch); win_name <- c(win_name, paste0(ch, "_", st))
    }
  }
  Wwin <- Matrix::sparseMatrix(i = rows_i, j = cols_j, x = 1, dims = c(wi, nrow(pos)))
  Wwin <- Matrix::Diagonal(x = 1 / Matrix::rowSums(Wwin)) %*% Wwin
  ref_w <- as.vector(Wwin %*% ref_mean)

  cells <- colnames(E)
  score <- stats::setNames(numeric(length(cells)), cells)
  # profiles of a subset of spots (for clustering and heatmaps)
  set.seed(11)
  prof_cells <- if (length(cells) > 20000) sample(cells, 20000) else cells
  prof <- matrix(0, length(prof_cells), wi, dimnames = list(prof_cells, win_name))
  chunks <- split(seq_along(cells), ceiling(seq_along(cells) / 5000))
  for (ch in chunks) {
    S <- as.matrix(Wwin %*% E[, ch, drop = FALSE]) - ref_w
    S <- pmax(pmin(S, 3), -3)
    # remove each spot's overall shift so only chromosome-level changes remain
    S <- sweep(S, 2, apply(S, 2, stats::median))
    score[cells[ch]] <- colMeans(S^2)
    hit <- intersect(cells[ch], prof_cells)
    if (length(hit)) prof[hit, ] <- t(S[, match(hit, cells[ch]), drop = FALSE])
  }
  km <- stats::kmeans(prof, centers = min(clones, nrow(unique(round(prof, 6)))), nstart = 5, iter.max = 50)
  # order clones by mean CNV score so C1 is the most normal-like
  ord <- order(tapply(score[prof_cells], km$cluster, mean))
  clone_of <- stats::setNames(paste0("C", match(km$cluster, ord)), prof_cells)
  centers <- km$centers[ord, , drop = FALSE]
  clone <- stats::setNames(character(length(cells)), cells)
  clone[prof_cells] <- clone_of
  rest <- setdiff(cells, prof_cells)
  if (length(rest)) {
    for (ch in split(rest, ceiling(seq_along(rest) / 5000))) {
      S <- as.matrix(Wwin %*% E[, ch, drop = FALSE]) - ref_w
      S <- pmax(pmin(S, 3), -3)
      S <- sweep(S, 2, apply(S, 2, stats::median))
      nn <- RANN::nn2(centers, t(S), k = 1)
      clone[ch] <- paste0("C", nn$nn.idx[, 1])
    }
  }
  windows <- data.frame(window = win_name, chr = factor(win_chr, levels = levels(pos$chr)), stringsAsFactors = FALSE)
  windows$index <- stats::ave(seq_len(nrow(windows)), windows$chr, FUN = seq_along)
  g <- groups[prof_cells]
  gp <- rowsum(prof, g) / as.vector(table(g)[rownames(rowsum(prof, g))])
  cp <- rowsum(prof, clone_of) / as.vector(table(clone_of)[rownames(rowsum(prof, clone_of))])
  rownames(cp) <- paste("Clone", rownames(cp))
  list(score = score, clone = clone, group_profiles = rbind(gp, cp), windows = windows,
       score_label = "CNV score (mean squared relative expression)")
}

# ---------------------------------------------------------------------------
# fastCNV
# ---------------------------------------------------------------------------
# fastCNV's own default, getGenes(), loads its gene table with data(geneMetadata)
# without naming the package, which only works when fastCNV is attached with
# library(). Load the table (Ensembl 113) from the package explicitly instead.
vst_sp_fastcnv_genes <- function() {
  env <- new.env()
  ok <- tryCatch({
    utils::data("geneMetadata", package = "fastCNV", envir = env)
    exists("geneMetadata", envir = env, inherits = FALSE)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (isTRUE(ok)) return(get("geneMetadata", envir = env))
  gm <- tryCatch(getExportedValue("fastCNV", "geneMetadata"), error = function(e) NULL)
  if (!is.null(gm)) return(gm)
  stop("The fastCNV gene annotation (geneMetadata, Ensembl 113) could not be loaded. Reinstall fastCNV ",
       "(remotes::install_github('must-bioinfo/fastCNV')) or choose the built-in method.")
}

vst_sp_cnv_fastcnv <- function(obj, groups, refs, species, clones) {
  if (!requireNamespace("fastCNV", quietly = TRUE)) {
    stop("fastCNV is not installed (remotes::install_github('must-bioinfo/fastCNV')). Choose the built-in method to run without it.")
  }
  if (!identical(species, "human")) stop("fastCNV currently supports human data only. Use the built-in method for mouse data.")
  obj$.vst_cnv_group <- groups[colnames(obj)]
  assay <- vst_sp_counts_assay(obj)
  Seurat::DefaultAssay(obj) <- assay
  samples <- unique(as.character(obj$orig.ident))
  gene_metadata <- vst_sp_fastcnv_genes()
  message("fastCNV gene annotation: ", nrow(as.data.frame(gene_metadata)), " genes (Ensembl 113, from the fastCNV package).")
  # fastCNV turns the counts into dense matrices (genes x spots/bins) and keeps
  # only its 7,000 most expressed annotated genes: pass the 8,000 most expressed
  # annotated genes, which gives the same result with far less memory
  gm <- as.data.frame(gene_metadata)
  annotated <- unique(gm$hgnc_symbol[gm$gene_biotype %in% c("protein_coding", "lncRNA") &
                                       gm$chromosome_name %in% c(1:22, "X") & gm$hgnc_symbol != ""])
  counts_all <- vst_sp_counts(obj)
  usable <- intersect(rownames(counts_all), annotated)
  if (length(usable) < 1000) stop("Fewer than 1,000 genes match the fastCNV (human Ensembl) gene annotation. fastCNV needs human gene symbols.")
  totals <- Matrix::rowSums(counts_all[usable, , drop = FALSE])
  keep_genes <- names(sort(totals, decreasing = TRUE))[seq_len(min(8000L, length(usable)))]
  rm(counts_all); invisible(gc())
  dense_gb <- length(keep_genes) * ncol(obj) * 8 / 1024^3
  message(sprintf("fastCNV input: %s genes x %s spots/bins (dense matrices of about %.1f GB).",
                  format(length(keep_genes), big.mark = ","), format(ncol(obj), big.mark = ","), dense_gb),
          if (dense_gb > 3) " For Visium HD, 16 um bins need four times less memory than 8 um bins." else "")
  obj <- subset(obj, features = keep_genes)
  # one object per sample; join the (now single-sample) layers afterwards,
  # which is much lighter than JoinLayers on the merged object
  obj_list <- lapply(samples, function(s) {
    o <- subset(obj, cells = colnames(obj)[obj$orig.ident == s])
    o@images <- o@images[vapply(o@images, function(im) length(intersect(SeuratObject::Cells(im), colnames(o))) > 0, logical(1))]
    if (inherits(o[[assay]], "Assay5") && length(SeuratObject::Layers(o[[assay]], search = "counts")) > 1) {
      o[[assay]] <- SeuratObject::JoinLayers(o[[assay]])
    }
    o
  })
  names(obj_list) <- samples
  rm(obj); invisible(gc())
  # fastCNV's own CNV clustering fails when genomic windows are constant (for
  # example normal tissue without copy-number changes) and needs a cells x cells
  # distance matrix below 30,000 spots/bins; the clones are computed below instead
  out <- fastCNV::fastCNV(
    seuratObj = if (length(obj_list) == 1) obj_list[[1]] else obj_list,
    sampleName = samples,
    geneMetadata = gene_metadata,
    referenceVar = ".vst_cnv_group",
    referenceLabel = if (length(refs)) refs else NULL,
    getCNVClusters = FALSE,
    doPlot = FALSE,
    printPlot = FALSE,
    savePath = NULL
  )
  if (inherits(out, "Seurat")) out <- list(out)
  score <- numeric(); clone <- character(); prof_list <- list()
  for (o in out) {
    md <- o@meta.data
    sc <- md$cnv_fraction %||% rep(NA_real_, nrow(md))
    score <- c(score, stats::setNames(as.numeric(sc), rownames(md)))
    gs <- tryCatch(as.matrix(SeuratObject::LayerData(o[["genomicScores"]], layer = "data")), error = function(e) NULL)
    if (is.null(gs)) gs <- tryCatch(as.matrix(Seurat::GetAssayData(o, assay = "genomicScores", slot = "data")), error = function(e) NULL)
    if (!is.null(gs)) prof_list[[length(prof_list) + 1]] <- t(gs)
  }
  if (!length(prof_list)) stop("fastCNV did not return genomic scores.")
  prof <- do.call(rbind, lapply(prof_list, function(p) p[, colnames(prof_list[[1]]), drop = FALSE]))
  clone <- vst_sp_cnv_clones(prof, clones, score)
  wins <- colnames(prof)
  chr <- sub("\\..*$", "", wins)
  chr[chr == "23"] <- "X"
  chr_levels <- c(as.character(1:22), "X")
  windows <- data.frame(window = wins, chr = factor(chr, levels = chr_levels), stringsAsFactors = FALSE)
  windows$index <- stats::ave(seq_len(nrow(windows)), windows$chr, FUN = seq_along)
  g <- groups[rownames(prof)]
  gp <- rowsum(prof, g) / as.vector(table(g)[rownames(rowsum(prof, g))])
  cl <- clone[rownames(prof)]
  cp <- rowsum(prof, cl) / as.vector(table(cl)[rownames(rowsum(prof, cl))])
  rownames(cp) <- paste("Clone", rownames(cp))
  list(score = score, clone = clone, group_profiles = rbind(gp, cp), windows = windows,
       score_label = "CNV fraction (fastCNV)")
}

# CNV clones from the genomic window scores (cells x windows): PCA on the
# windows that vary, then k-means; C1 is the clone with the lowest CNV score.
# Constant windows (no copy-number change anywhere) are ignored; when no window
# varies, every spot/bin is in clone C1.
vst_sp_cnv_clones <- function(prof, clones, score = NULL) {
  cells <- rownames(prof)
  sds <- apply(prof, 2, stats::sd)
  var_cols <- which(is.finite(sds) & sds > 1e-8)
  if (length(var_cols) < 2 || nrow(prof) < 3) {
    message("No copy-number variation was detected (the genomic window scores are constant); all spots/bins are in clone C1.")
    return(stats::setNames(rep("C1", length(cells)), cells))
  }
  if (length(var_cols) < ncol(prof)) {
    message(ncol(prof) - length(var_cols), " of ", ncol(prof), " genomic windows have no copy-number change in any spot/bin and are not used for the clones.")
  }
  x <- prof[, var_cols, drop = FALSE]
  npc <- min(30L, ncol(x) - 1L, nrow(x) - 1L)
  pcs <- if (npc >= 2) stats::prcomp(x, center = TRUE, scale. = TRUE, rank. = npc)$x else x
  k <- min(as.integer(clones), nrow(unique(round(pcs, 6))))
  if (k < 2) return(stats::setNames(rep("C1", length(cells)), cells))
  set.seed(42)
  km <- suppressWarnings(stats::kmeans(pcs, centers = k, nstart = 5, iter.max = 100))
  burden <- if (!is.null(score) && all(cells %in% names(score))) as.numeric(score[cells]) else rowMeans(abs(prof))
  burden[!is.finite(burden)] <- 0
  ord <- order(tapply(burden, km$cluster, mean))
  stats::setNames(paste0("C", match(km$cluster, ord)), cells)
}
