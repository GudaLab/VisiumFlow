# =============================================================================
# scripts/spatial_dsp.R  (VisiumFlow) - Differential Spatial Patterns
# DESpace (Cai et al.): counts are summed per sample and spatial domain and
# the domain-by-condition interaction is tested with edgeR. The built-in
# method fits the same pseudobulk interaction model directly with edgeR.
# Conditions are the sample groups from the QC page ('condition' column).
#
# Without replicates (a condition with a single sample, for example when no
# sample groups were defined and every sample is its own condition), each
# sample is split into spatially contiguous blocks (k-means on the spot/bin
# coordinates) that act as pseudo-replicates. Their dispersion reflects only
# the variability within a tissue section, so these results are exploratory.
#
# With a single condition (one sample, or several samples in one group) there
# is nothing to compare between conditions; the page then finds spatially
# variable patterns instead: genes whose expression differs between the
# spatial domains/groups (edgeR on the pseudobulk counts per domain, the model
# of DESpace's svg_test fitted on summed counts to keep memory low).
# =============================================================================
source_app_script("scripts/spatial_utils.R")

datainput_sp_dsp <- function(index_object, index_annotation_field = NULL, index_groupby = "spatial_domain",
                             index_method = "despace", index_min_counts = 20, index_top = 4, index_blocks = 3) {
  obj <- index_object
  method <- as.character(index_method %||% "despace")
  min_counts <- max(1, as.numeric(index_min_counts %||% 20))
  top_n <- max(1, as.integer(index_top %||% 4))
  n_blocks <- max(2L, as.integer(index_blocks %||% 3))
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("Differential spatial patterns need the 'edgeR' Bioconductor package.")
  if (!"condition" %in% colnames(obj@meta.data)) obj$condition <- obj$orig.ident

  domain <- vst_sp_group_values(obj, index_groupby, index_annotation_field)
  md <- data.frame(cell = colnames(obj), sample = as.character(obj$orig.ident), condition = as.character(obj$condition),
                   domain = as.character(domain[colnames(obj)]), stringsAsFactors = FALSE)
  md <- md[!is.na(md$domain), , drop = FALSE]
  design_tab <- unique(md[, c("sample", "condition")])
  per_cond <- table(design_tab$condition)
  mode <- if (length(per_cond) < 2) "svg" else "dsp"
  pseudo_rep <- any(per_cond < 2)
  msg_cond <- paste(names(per_cond), per_cond, sep = " = ", collapse = ", ")

  if (identical(mode, "svg")) {
    message("Only one condition (", names(per_cond), ", ", per_cond, " sample", if (per_cond > 1) "s", "): there is nothing to compare between conditions, ",
            "so genes whose expression differs between the spatial domains/groups are tested instead (spatially variable patterns). ",
            "Define two or more sample groups on the Sample Groups and QC Filtering page to compare conditions.")
  } else if (pseudo_rep) {
    message("Samples per condition: ", msg_cond, ". Not every condition has two or more samples, so each sample is split into ",
            n_blocks, " spatial blocks used as pseudo-replicates. Without true replicates the results are exploratory.")
  }
  # replicate units: the samples, or spatial blocks of each sample without replicates
  md$unit_sample <- if (pseudo_rep) vst_sp_spatial_blocks(obj, md, n_blocks = n_blocks) else md$sample
  rep_tab <- unique(md[, c("unit_sample", "condition")])
  message(nrow(rep_tab), if (pseudo_rep) " pseudo-replicates" else " samples", " in ", length(per_cond), " condition",
          if (length(per_cond) > 1) "s", "; ", length(unique(md$domain)), " domains/groups.")

  # domains that can be tested: in every condition, in two or more replicate
  # units with 10 or more spots/bins each
  units <- as.data.frame(table(domain = md$domain, sample = md$unit_sample), stringsAsFactors = FALSE)
  units <- units[units$Freq >= 10, , drop = FALSE]
  units$condition <- rep_tab$condition[match(units$sample, rep_tab$unit_sample)]
  reps <- tapply(units$sample, list(units$domain, units$condition), function(x) length(unique(x)))
  reps[is.na(reps)] <- 0
  # (two per condition to compare conditions; one is enough to compare domains within a condition)
  min_reps <- if (identical(mode, "dsp")) 2 else 1
  shared <- rownames(reps)[apply(reps, 1, function(r) length(r) == length(per_cond) && all(r >= min_reps))]
  dropped <- setdiff(unique(md$domain), shared)
  if (length(dropped)) {
    message(if (identical(mode, "dsp")) "Domains/groups not present in every condition (or in fewer than two replicates) are left out: "
            else "Domains/groups with fewer than 10 spots/bins are left out: ",
            paste(utils::head(sort(dropped), 30), collapse = ", "), if (length(dropped) > 30) ", ..." else "", ".")
  }
  if (length(shared) < 2) {
    if (identical(mode, "dsp")) {
      stop("Fewer than two spatial domains/groups are shared by all conditions, so a change of spatial pattern cannot be tested. ",
           "Clusters computed without integration are often specific to one sample: run the normalization with Harmony (or CCA/RPCA) integration and re-cluster, ",
           "or run Spatial Domains, or use the predicted cell types as the spatial structure.")
    }
    stop("Fewer than two spatial domains/groups with enough spots/bins were found. Run Spatial Domains or clustering first, or choose another spatial structure.")
  }
  md <- md[md$domain %in% shared, , drop = FALSE]
  counts <- vst_sp_counts(obj)
  counts <- counts[, md$cell, drop = FALSE]
  counts@x <- round(counts@x)

  pb <- vst_sp_pseudobulk(counts, md)
  if (identical(method, "despace") && identical(mode, "svg")) {
    # DESpace's spatially variable pattern test (svg_test) fits every spot/bin
    # (dense matrices, many GB of memory and long run times); with one
    # condition the same edgeR model is fitted on the pseudobulk counts per domain
    message("With one condition, the domain effect is tested with edgeR on the pseudobulk counts per domain ",
            "(the model of DESpace's spatially variable pattern test, fitted on summed counts to keep memory and time low).")
    method <- "builtin"
  }
  if (identical(method, "despace")) {
    if (!(requireNamespace("DESpace", quietly = TRUE) && requireNamespace("SpatialExperiment", quietly = TRUE))) {
      stop("DESpace needs the 'DESpace' and 'SpatialExperiment' Bioconductor packages (BiocManager::install('DESpace')). Choose the built-in method to run without them.")
    }
    coords <- vst_sp_coords(obj)
    # replicate units (samples, or spatial blocks of a single sample): DESpace then
    # works on pseudobulk counts, which keeps memory low for Visium HD data
    cd <- data.frame(sample = factor(md$unit_sample), condition = factor(md$condition), domain = factor(md$domain),
                     row.names = md$cell)
    spe <- SpatialExperiment::SpatialExperiment(
      assays = list(counts = counts),
      colData = S4Vectors::DataFrame(cd),
      spatialCoords = as.matrix(coords[md$cell, c("x_um", "y_um")])
    )
    # some DESpace versions call SingleCellExperiment()/rowData() without
    # importing them (they expect SpatialExperiment to be attached): attach it
    # for this call only and restore the search path afterwards
    search_before <- search()
    suppressPackageStartupMessages(suppressWarnings(library("SpatialExperiment", character.only = TRUE)))
    on.exit({
      for (p in setdiff(search(), search_before)) try(detach(p, character.only = TRUE), silent = TRUE)
    }, add = TRUE)
    res <- DESpace::dsp_test(spe, cluster_col = "domain", sample_col = "sample", condition_col = "condition",
                             min_counts = min_counts, verbose = FALSE)
    # older DESpace returns list(gene_results = ...); newer returns the table itself when verbose = FALSE
    gene_res <- as.data.frame(if (is.data.frame(res)) res else res$gene_results)
    if (!"gene_id" %in% colnames(gene_res)) gene_res$gene_id <- rownames(gene_res)
    rm(spe); invisible(gc())
    # per-domain tests (each domain against the rest): the same edgeR model
    # DESpace::individual_dsp / individual_svg fits, run on the pseudobulk counts
    dom_res <- vst_sp_dsp_edger(pb$counts, pb$info, min_counts, mode = mode, gene_test = FALSE)$domain
  } else {
    fit <- vst_sp_dsp_edger(pb$counts, pb$info, min_counts, mode = mode)
    gene_res <- fit$gene
    dom_res <- fit$domain
  }
  gene_col <- intersect(c("gene_id", "genes", "gene"), colnames(gene_res))[1]
  gene_res <- data.frame(gene = gene_res[[gene_col]], gene_res[, setdiff(colnames(gene_res), gene_col), drop = FALSE], check.names = FALSE)
  gene_res <- gene_res[order(gene_res$FDR, gene_res$PValue), , drop = FALSE]
  # readable effect columns (logFC_<domain>_<condition>) after the main statistics
  lfc <- grep("^logFC", colnames(gene_res), value = TRUE)
  if (length(lfc) > 1) {
    new_lfc <- make.unique(vst_sp_dsp_lfc_names(lfc))
    colnames(gene_res)[match(lfc, colnames(gene_res))] <- new_lfc
    lfc <- new_lfc
  }
  gene_res <- gene_res[, c(setdiff(colnames(gene_res), lfc), lfc), drop = FALSE]
  rownames(gene_res) <- NULL
  if (is.null(dom_res)) dom_res <- data.frame()
  if (nrow(dom_res)) {
    gc <- intersect(c("gene_id", "genes", "gene"), colnames(dom_res))[1]
    dom_res <- data.frame(domain = dom_res$domain, gene = dom_res[[gc]],
                          dom_res[, setdiff(colnames(dom_res), c("domain", gc)), drop = FALSE], check.names = FALSE)
    dom_res <- dom_res[order(dom_res$FDR, dom_res$PValue), , drop = FALSE]
    # keep the nominally significant domain-level results (the full table has genes x domains rows)
    dom_res <- dom_res[!is.na(dom_res$PValue) & dom_res$PValue < 0.05, , drop = FALSE]
    rownames(dom_res) <- NULL
  }
  message(sum(gene_res$FDR < 0.05, na.rm = TRUE), " genes with FDR < 0.05.")

  top_genes <- intersect(head(gene_res$gene, top_n), rownames(counts))
  if (!length(top_genes)) {
    return(list(plot1 = vst_sp_message_plot("No genes to plot."), plot2 = vst_sp_message_plot("No genes to plot."),
                table1 = gene_res, table2 = dom_res, object = obj))
  }
  # pseudobulk log-CPM of the top genes (library size = all genes per unit)
  unit_lib <- Matrix::colSums(pb$counts)
  pb_top <- vst_sp_pseudobulk(counts[top_genes, , drop = FALSE], md)
  rm(counts, pb); invisible(gc())
  lib <- unit_lib[colnames(pb_top$counts)]
  cpm <- log2(t(t(as.matrix(pb_top$counts)) / pmax(lib, 1) * 1e6) + 1)

  expr <- vst_sp_lognorm(obj, features = top_genes)
  top_maps <- intersect(top_genes, rownames(expr))
  plot1 <- if (length(top_maps)) {
    vst_sp_feature_maps(obj, as.matrix(Matrix::t(expr[top_maps, , drop = FALSE])), ncol = 2)
  } else vst_sp_message_plot("No genes to plot.")
  rm(expr)
  long <- data.frame(gene = rep(rownames(cpm), ncol(cpm)), unit = rep(colnames(cpm), each = nrow(cpm)), logCPM = as.vector(cpm))
  long <- cbind(long, pb_top$info[match(long$unit, pb_top$info$unit), c("sample", "condition", "domain")])
  long$gene <- factor(long$gene, levels = top_genes)
  subtitle <- if (pseudo_rep) "Exploratory: no replicates, points are spatial blocks of each sample (pseudo-replicates)" else NULL
  plot2 <- if (identical(mode, "dsp")) {
    ggplot2::ggplot(long, ggplot2::aes(x = domain, y = logCPM, fill = condition)) +
      ggplot2::geom_boxplot(outlier.shape = NA, position = ggplot2::position_dodge(0.8)) +
      ggplot2::geom_point(position = ggplot2::position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8), size = 1.5) +
      ggplot2::labs(fill = "Condition", title = "Top genes with condition-dependent spatial patterns", subtitle = subtitle)
  } else {
    ggplot2::ggplot(long, ggplot2::aes(x = domain, y = logCPM, fill = domain)) +
      ggplot2::geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
      ggplot2::geom_jitter(width = 0.15, height = 0, size = 1.5, show.legend = FALSE) +
      ggplot2::labs(title = "Top spatially variable genes across domains (one condition)", subtitle = subtitle)
  }
  plot2 <- plot2 +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    ggplot2::labs(x = "Spatial domain / group", y = "Pseudobulk log2 CPM") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  list(plot1 = plot1, plot2 = plot2, table1 = gene_res, table2 = dom_res, object = obj)
}

# logFC column names from edgeR/DESpace coefficients -> logFC_<domain>_<condition>
# (or logFC_<condition> / logFC_<domain> when only one of them is present)
vst_sp_dsp_lfc_names <- function(cn) {
  vapply(cn, function(x) {
    cond <- if (grepl("condition", x)) sub("^.*condition([^.]*).*$", "\\1", x) else ""
    dom <- if (grepl("cluster_id", x)) sub("^.*cluster_id([^.]*).*$", "\\1", x)
           else if (grepl("\\.domain", x)) sub("^.*\\.domain([^.]*).*$", "\\1", x) else ""
    parts <- c(dom, cond)
    parts <- parts[nzchar(parts)]
    if (!length(parts)) x else paste0("logFC_", paste(parts, collapse = "_"))
  }, character(1), USE.NAMES = FALSE)
}

# rbind data frames whose columns differ (missing columns become NA)
vst_sp_bind_rows <- function(tabs) {
  tabs <- Filter(function(x) !is.null(x) && nrow(x) > 0, tabs)
  if (!length(tabs)) return(NULL)
  cols <- unique(unlist(lapply(tabs, colnames)))
  do.call(rbind, lapply(tabs, function(x) {
    for (cc in setdiff(cols, colnames(x))) x[[cc]] <- NA
    x[, cols, drop = FALSE]
  }))
}

# Pseudo-replicates: split each sample into n spatially contiguous blocks
# (k-means on its coordinates). Returns the new sample label of every cell.
vst_sp_spatial_blocks <- function(obj, md, n_blocks = 3) {
  n_blocks <- max(2L, as.integer(n_blocks))
  coords <- vst_sp_coords(obj)
  xy <- as.matrix(coords[md$cell, c("x_um", "y_um")])
  out <- md$sample
  for (s in unique(md$sample)) {
    i <- which(md$sample == s & stats::complete.cases(xy))
    k <- min(n_blocks, max(1L, floor(length(i) / 50)))
    if (k < 2) {
      message("Sample ", s, " has too few spots/bins to be split into spatial blocks.")
      next
    }
    set.seed(17)
    km <- suppressWarnings(stats::kmeans(xy[i, , drop = FALSE], centers = k, nstart = 5, iter.max = 100))
    out[i] <- paste0(s, "_block", km$cluster)
    message("Sample ", s, ": ", k, " spatial blocks of ", paste(as.integer(table(km$cluster)), collapse = ", "), " spots/bins.")
  }
  out
}

# Sum counts per replicate unit x domain.
vst_sp_pseudobulk <- function(counts, md) {
  smp <- if ("unit_sample" %in% colnames(md)) md$unit_sample else md$sample
  unit <- paste(smp, md$domain, sep = "::")
  f <- factor(unit)
  mm <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)),
                             dimnames = list(md$cell, levels(f)))
  if (!identical(colnames(counts), md$cell)) counts <- counts[, md$cell, drop = FALSE]
  pb <- counts %*% mm
  info <- unique(data.frame(unit = unit, sample = smp, condition = md$condition, domain = md$domain, stringsAsFactors = FALSE))
  info <- info[match(colnames(pb), info$unit), , drop = FALSE]
  list(counts = pb, info = info, lib = Matrix::colSums(pb))
}

# edgeR quasi-likelihood tests on the pseudobulk counts.
#  mode "dsp": domain:condition interaction (change of spatial pattern between conditions)
#  mode "svg": domain effect within one condition (spatially variable pattern)
vst_sp_dsp_edger <- function(pb_counts, info, min_counts = 20, mode = "dsp", gene_test = TRUE) {
  norm_fun <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) edgeR::normLibSizes else edgeR::calcNormFactors
  y <- edgeR::DGEList(as.matrix(pb_counts))
  keep <- rowSums(y$counts) >= min_counts * ncol(y$counts) / 10 & rowSums(y$counts > 0) >= 2
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- norm_fun(y)
  domain <- factor(info$domain)
  condition <- factor(info$condition)
  sample <- factor(info$sample)
  multi_unit <- nlevels(sample) > 1
  gene <- NULL
  if (isTRUE(gene_test)) {
    if (identical(mode, "dsp")) {
      design <- vst_sp_full_rank(stats::model.matrix(~ domain * condition))
      test <- grep(":", colnames(design))
      if (!length(test)) stop("The domain-by-condition interaction cannot be estimated (each domain needs spots in every condition).")
    } else {
      design <- vst_sp_full_rank(if (multi_unit) stats::model.matrix(~ sample + domain) else stats::model.matrix(~ domain))
      test <- grep("^domain", colnames(design))
    }
    y <- edgeR::estimateDisp(y, design)
    fit <- edgeR::glmQLFit(y, design)
    gene <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = test), n = Inf)$table
    gene$gene <- rownames(gene)
  }
  # each domain against the rest of the tissue
  dom_tabs <- lapply(levels(domain), function(d) {
    if (identical(mode, "dsp") && length(unique(info$condition[info$domain == d])) < 2) {
      message("Domain ", d, " is present in only one condition; skipped in the per-domain tests.")
      return(NULL)
    }
    tryCatch({
      one <- factor(ifelse(info$domain == d, "in_domain", "other"), levels = c("other", "in_domain"))
      des <- if (identical(mode, "dsp")) {
        vst_sp_full_rank(stats::model.matrix(~ one * condition))
      } else {
        vst_sp_full_rank(if (multi_unit) stats::model.matrix(~ sample + one) else stats::model.matrix(~ one))
      }
      ii <- if (identical(mode, "dsp")) grep(":", colnames(des)) else grep("^one", colnames(des))
      if (!length(ii)) return(NULL)
      yy <- edgeR::estimateDisp(y, des)
      ff <- edgeR::glmQLFit(yy, des)
      tt <- edgeR::topTags(edgeR::glmQLFTest(ff, coef = ii), n = Inf)$table
      # the same column names for every domain (logFC_<condition>, or logFC for the domain)
      lc <- grep("^logFC", colnames(tt))
      if (length(lc)) {
        colnames(tt)[lc] <- if (length(lc) == 1) "logFC" else paste0("logFC_", sub("^.*condition", "", colnames(tt)[lc]))
      }
      data.frame(domain = d, gene = rownames(tt), tt, row.names = NULL, check.names = FALSE)
    }, error = function(e) { message("Domain ", d, ": ", conditionMessage(e)); NULL })
  })
  list(gene = gene, domain = vst_sp_bind_rows(dom_tabs))
}

# Drop empty and non-estimable columns of a design matrix.
vst_sp_full_rank <- function(design) {
  design <- design[, colSums(abs(design)) > 0, drop = FALSE]
  q <- qr(design)
  if (q$rank < ncol(design)) design <- design[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  design
}
