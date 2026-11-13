# =============================================================================
# scripts/spatial_domains.R  (VisiumFlow) - Spatial Domains
# BANKSY (Banksy package; Singhal et al. 2024 Nat Genet), a built-in
# BANKSY-style neighbourhood-augmented clustering, or BayesSpace (standard
# Visium spots). Domains are stored as metadata column 'spatial_domain'.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

datainput_sp_domain <- function(index_object, index_annotation_field = NULL, index_method = "banksy",
                                index_lambda = 0.8, index_k = 15, index_resolution = 0.5,
                                index_npcs = 20, index_q = 7, index_nrep = 10000,
                                index_compare = "predicted", index_markers = TRUE, index_integrate = TRUE) {
  obj <- index_object
  method <- as.character(index_method %||% "banksy")
  lambda <- min(1, max(0, as.numeric(index_lambda %||% 0.8)))
  k <- max(4, as.integer(index_k %||% 15))
  resolution <- as.numeric(index_resolution %||% 0.5)
  npcs <- max(5, as.integer(index_npcs %||% 20))

  coords <- vst_sp_coords(obj)
  if (!setequal(coords$cell, colnames(obj))) obj <- obj[, coords$cell]
  expr <- vst_sp_lognorm(obj)
  hvg <- intersect(Seurat::VariableFeatures(obj), rownames(expr))
  if (length(hvg) < 200) hvg <- vst_sp_top_variable(expr, n = 2000, min_cells = 10)
  hvg <- head(hvg, 2000)
  message("Using ", length(hvg), " variable genes and ", nrow(coords), " spots/bins in ", length(unique(coords$sample)), " sample(s).")

  # keep only the variable genes in memory (BANKSY makes several dense copies)
  X <- expr[hvg, coords$cell, drop = FALSE]
  rm(expr); invisible(gc())
  domains <- switch(
    method,
    banksy = vst_sp_domains_banksy(X, coords, lambda, k, npcs, resolution, isTRUE(as.logical(index_integrate))),
    builtin = vst_sp_domains_builtin(X, coords, lambda, k, npcs, resolution, isTRUE(as.logical(index_integrate))),
    bayesspace = vst_sp_domains_bayesspace(obj, coords, npcs, as.integer(index_q %||% 7), as.integer(index_nrep %||% 10000)),
    stop("Unknown spatial domain method: ", method)
  )
  rm(X); invisible(gc())
  domains <- domains[colnames(obj)]
  lv <- sort(unique(domains))
  obj$spatial_domain <- factor(paste0("D", domains), levels = paste0("D", lv))
  message("Found ", nlevels(obj$spatial_domain), " spatial domains.")

  plot1 <- vst_sp_map(obj, "spatial_domain", legend_title = "Domain", coords = coords)

  # composition: domain vs clusters / cell types
  cmp_col <- tryCatch(vst_sp_group_column(obj, index_compare %||% "predicted", index_annotation_field), error = function(e) "seurat_clusters")
  comp <- as.data.frame(table(domain = obj$spatial_domain, group = obj@meta.data[[cmp_col]]))
  comp <- comp[comp$Freq > 0, , drop = FALSE]
  plot2 <- ggplot2::ggplot(comp, ggplot2::aes(x = domain, y = Freq, fill = group)) +
    ggplot2::geom_col(position = "fill") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::scale_fill_manual(values = vst_sp_palette(length(unique(comp$group)))) +
    ggplot2::labs(x = "Spatial domain", y = "Share of spots/bins", fill = vst_sp_group_labels[[index_compare %||% "predicted"]] %||% cmp_col,
                  title = "What each domain is made of") +
    ggplot2::theme_bw()

  counts_tab <- as.data.frame.matrix(table(obj$spatial_domain, obj$orig.ident))
  counts_tab <- cbind(Domain = rownames(counts_tab), counts_tab, Total = rowSums(counts_tab))
  rownames(counts_tab) <- NULL

  markers <- data.frame()
  plot3 <- vst_sp_message_plot("Domain marker genes were not requested.")
  if (isTRUE(as.logical(index_markers)) && nlevels(obj$spatial_domain) > 1) {
    # each domain against the rest (Wilcoxon), at most 3000 spots/bins per
    # domain so marker detection stays fast on Visium HD
    dom <- obj$spatial_domain
    names(dom) <- colnames(obj)
    mk_cells <- vst_sp_cap_cells(stats::setNames(as.character(dom), names(dom)), per_group = 3000)
    mk_expr <- vst_sp_lognorm(obj, cells = colnames(obj)[colnames(obj) %in% mk_cells])
    markers <- tryCatch(
      vst_sp_markers(mk_expr, dom, only_pos = TRUE, min_pct = 0.1, logfc = 0.25),
      error = function(e) { message("Domain markers could not be computed: ", conditionMessage(e)); data.frame() }
    )
    if (nrow(markers)) {
      markers$cluster <- factor(markers$cluster, levels = levels(dom))
      markers <- markers[order(markers$cluster, markers$p_val_adj >= 0.05, -markers$avg_log2FC), , drop = FALSE]
      rownames(markers) <- NULL
      message(sum(markers$p_val_adj < 0.05), " domain marker genes (adjusted p < 0.05).")
      sig <- markers[markers$p_val_adj < 0.05, , drop = FALSE]
      top5 <- unique(unlist(lapply(split(sig, sig$cluster), function(d) head(d$gene, 5))))
      plot3 <- vst_sp_dotplot(mk_expr, dom, top5, title = "Top marker genes per spatial domain", group_label = "Spatial domain")
    }
    rm(mk_expr)
  }
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = counts_tab, table2 = markers,
       object = obj, labels = data.frame(cell = colnames(obj), spatial_domain = as.character(obj$spatial_domain)))
}

# Harmony on the (BANKSY) PCs so that domains are shared across samples, as
# recommended by the BANKSY authors for multi-sample data.
vst_sp_integrate_pcs <- function(pcs, samples, integrate = TRUE) {
  if (!isTRUE(integrate) || length(unique(samples)) < 2) return(pcs)
  if (!requireNamespace("harmony", quietly = TRUE)) {
    message("Harmony is not installed; domains are found without sample integration.")
    return(pcs)
  }
  md <- data.frame(vst_sample = as.character(samples), row.names = rownames(pcs))
  out <- tryCatch(
    suppressWarnings(harmony::RunHarmony(pcs, meta_data = md, vars_use = "vst_sample", verbose = FALSE)),
    error = function(e) tryCatch(
      harmony::HarmonyMatrix(pcs, meta_data = md, vars_use = "vst_sample", do_pca = FALSE, verbose = FALSE),
      error = function(e2) { message("Harmony integration failed (", conditionMessage(e2), "); using the unintegrated PCs."); NULL })
  )
  if (is.null(out)) return(pcs)
  out <- as.matrix(out)
  if (nrow(out) != nrow(pcs) && ncol(out) == nrow(pcs)) out <- t(out)
  rownames(out) <- rownames(pcs)
  message("Samples integrated with Harmony on the ", ncol(out), " PCs.")
  out
}

# Cluster a cells x PCs matrix with Seurat's SNN + Louvain.
vst_sp_cluster_pcs <- function(pcs, resolution = 0.5, k = 20) {
  graphs <- Seurat::FindNeighbors(pcs, k.param = k, verbose = FALSE, compute.SNN = TRUE)
  cl <- Seurat::FindClusters(graphs$snn, resolution = resolution, verbose = FALSE)
  v <- as.integer(as.character(cl[[1]])) + 1L
  stats::setNames(v, rownames(pcs))
}

vst_sp_domains_banksy <- function(X, coords, lambda, k, npcs, resolution, integrate = TRUE) {
  if (!(requireNamespace("Banksy", quietly = TRUE) && requireNamespace("SpatialExperiment", quietly = TRUE))) {
    stop("BANKSY needs the 'Banksy' and 'SpatialExperiment' Bioconductor packages (BiocManager::install('Banksy')). Choose the built-in BANKSY-style method to run without them.")
  }
  xy <- vst_sp_staggered(coords)
  fa <- names(formals(Banksy::runBanksyPCA))
  lazy <- "lazy" %in% fa
  multi <- length(unique(coords$sample)) > 1
  # newer Banksy (lazy PCA) works on the sparse matrix without building the
  # BANKSY matrix, which keeps memory low for Visium HD and multi-sample data
  assay_x <- if (lazy) methods::as(X, "CsparseMatrix") else as.matrix(X)
  spe <- SpatialExperiment::SpatialExperiment(assays = list(normcounts = assay_x), spatialCoords = xy)
  SummarizedExperiment::colData(spe)$vst_sample <- coords$sample
  pca_args <- list(se = spe, use_agf = FALSE, lambda = lambda, npcs = npcs, assay_name = "normcounts")
  # the lazy path is also given the sample column for a single sample: its
  # per-group (C++) code path is the one that handles sparse matrices
  if ("group" %in% fa && (multi || lazy)) pca_args$group <- "vst_sample"
  if ("seed" %in% fa) pca_args$seed <- 1000
  run_standard <- function(args) {
    message("BANKSY: computing neighbourhood matrices (k_geom = ", k, ", lambda = ", lambda, ").")
    se <- SpatialExperiment::SpatialExperiment(assays = list(normcounts = as.matrix(X)), spatialCoords = xy)
    SummarizedExperiment::colData(se)$vst_sample <- coords$sample
    args$se <- Banksy::computeBanksy(se, assay_name = "normcounts", compute_agf = FALSE, k_geom = k)
    if (!multi) args$group <- NULL
    if ("lazy" %in% fa) args$lazy <- FALSE
    args <- args[intersect(names(args), c("se", fa))]
    do.call(Banksy::runBanksyPCA, args)
  }
  rm(assay_x)
  if (lazy) {
    message("BANKSY: lazy PCA (k_geom = ", k, ", lambda = ", lambda, ").")
    lazy_args <- pca_args
    lazy_args$lazy <- TRUE
    lazy_args$k_geom <- as.integer(k)
    lazy_args$M <- 0
    lazy_args <- lazy_args[intersect(names(lazy_args), c("se", fa))]
    spe <- tryCatch(do.call(Banksy::runBanksyPCA, lazy_args), error = function(e) {
      message("BANKSY lazy PCA failed (", conditionMessage(e), "); using the standard BANKSY matrix instead.")
      run_standard(pca_args)
    })
  } else {
    spe <- run_standard(pca_args)
  }
  rd <- SingleCellExperiment::reducedDimNames(spe)
  pc_name <- rd[grepl("^PCA", rd)][1]
  pcs <- SingleCellExperiment::reducedDim(spe, pc_name)
  rownames(pcs) <- coords$cell
  rm(spe)
  pcs <- vst_sp_integrate_pcs(pcs, coords$sample, integrate)
  vst_sp_cluster_pcs(pcs, resolution = resolution)
}

vst_sp_domains_builtin <- function(X, coords, lambda, k, npcs, resolution, integrate = TRUE) {
  # scale genes within each sample, average over the k_geom nearest neighbours
  # (Gaussian weights), and weight own vs neighbourhood expression by lambda
  Xs <- matrix(0, ncol(X), nrow(X), dimnames = list(colnames(X), rownames(X)))
  for (s in unique(coords$sample)) {
    rows <- which(coords$sample == s)
    m <- as.matrix(Matrix::t(X[, rows, drop = FALSE]))
    m <- scale(m)
    m[!is.finite(m)] <- 0
    Xs[rows, ] <- m
  }
  knn <- vst_sp_knn(coords, k = k)
  n <- nrow(coords)
  sigma <- apply(knn$dist, 1, stats::median, na.rm = TRUE)
  sigma[!is.finite(sigma) | sigma <= 0] <- 1
  w <- exp(-(knn$dist^2) / (2 * sigma^2))
  w[is.na(w)] <- 0
  i <- rep(seq_len(n), ncol(knn$idx))
  j <- as.vector(knn$idx)
  keep <- !is.na(j)
  W <- Matrix::sparseMatrix(i = i[keep], j = j[keep], x = as.vector(w)[keep], dims = c(n, n))
  rs <- Matrix::rowSums(W); rs[rs == 0] <- 1
  W <- Matrix::Diagonal(x = 1 / rs) %*% W
  Xn <- as.matrix(W %*% Xs)
  feats <- cbind(sqrt(1 - lambda) * Xs, sqrt(lambda) * Xn)
  npcs <- min(npcs, ncol(feats) - 1, nrow(feats) - 1)
  pca <- irlba::prcomp_irlba(feats, n = npcs, center = TRUE, scale. = FALSE)
  pcs <- pca$x
  rownames(pcs) <- coords$cell
  pcs <- vst_sp_integrate_pcs(pcs, coords$sample, integrate)
  vst_sp_cluster_pcs(pcs, resolution = resolution)
}

# BayesSpace needs the Visium spot grid; rebuild it from pixel positions
# (hexagonal layout, 100 um centre-to-centre).
vst_sp_domains_bayesspace <- function(obj, coords, npcs, q, nrep) {
  if (!requireNamespace("BayesSpace", quietly = TRUE)) {
    stop("BayesSpace needs the 'BayesSpace' Bioconductor package (BiocManager::install('BayesSpace')).")
  }
  if ("bin_size_um" %in% colnames(obj@meta.data) && any(is.finite(suppressWarnings(as.numeric(obj$bin_size_um))))) {
    stop("BayesSpace is for standard Visium 55 \u00b5m spots. Use BANKSY for Visium HD bins or cells.")
  }
  if (!is.null(obj@misc$visium_hd_segmentation)) {
    stop("BayesSpace is for standard Visium 55 \u00b5m spots. Use BANKSY for Visium HD cell segmentation data.")
  }
  counts <- vst_sp_counts(obj)
  result <- character(0)
  for (s in unique(coords$sample)) {
    sc <- coords[coords$sample == s, , drop = FALSE]
    step_um <- 100 # Visium spot pitch
    col <- round((sc$x_um - min(sc$x_um)) / (step_um / 2))
    row <- round((sc$y_um - min(sc$y_um)) / (step_um * sqrt(3) / 2))
    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = counts[, sc$cell, drop = FALSE]),
      colData = S4Vectors::DataFrame(row = row, col = col, imagerow = sc$y, imagecol = sc$x, row.names = sc$cell)
    )
    sce <- BayesSpace::spatialPreprocess(sce, platform = "Visium", n.PCs = npcs, n.HVGs = 2000, log.normalize = TRUE)
    sce <- BayesSpace::spatialCluster(sce, q = q, platform = "Visium", d = npcs, init.method = "mclust",
                                      model = "t", gamma = 2, nrep = nrep, burn.in = min(1000, floor(nrep / 10)))
    lab <- SummarizedExperiment::colData(sce)$spatial.cluster
    result <- c(result, stats::setNames(paste0(s, "_", lab), sc$cell))
  }
  # one sample: plain numbers; several samples: domains are sample-specific
  if (length(unique(coords$sample)) == 1) result <- sub("^.*_", "", result)
  ids <- as.integer(factor(result))
  stats::setNames(ids, names(result))
}
