# =============================================================================
# scripts/spatial_svg.R  (VisiumFlow) - Spatially Variable Genes
# Methods: SPARK-X (SPARK package), Moran's I (built-in, sparse kNN weights),
# nnSVG (nnSVG package). Each sample is tested on its own coordinates; genes
# are ranked by score within a sample and ranks are averaged across samples
# (Li et al. 2025 Genome Biology recommend ranking over p-value thresholds).
# =============================================================================
source_app_script("scripts/spatial_utils.R")

datainput_sp_svg <- function(index_object, index_method = "sparkx", index_ngenes = 2000,
                             index_min_spots = 10, index_k = 6, index_top = 6,
                             index_max_spots = 50000) {
  obj <- index_object
  method <- as.character(index_method %||% "sparkx")
  ngenes <- max(10, as.integer(index_ngenes %||% 2000))
  min_spots <- max(1, as.integer(index_min_spots %||% 10))
  k <- max(3, as.integer(index_k %||% 6))
  top_n <- max(1, min(24, as.integer(index_top %||% 6)))
  max_spots <- as.numeric(index_max_spots %||% 50000)

  if (identical(method, "sparkx") && !requireNamespace("SPARK", quietly = TRUE)) {
    stop("SPARK-X needs the 'SPARK' package: remotes::install_github('xzhoulab/SPARK'). Choose Moran's I to run without it.")
  }
  if (identical(method, "nnsvg") && !(requireNamespace("nnSVG", quietly = TRUE) && requireNamespace("SpatialExperiment", quietly = TRUE))) {
    stop("nnSVG needs the 'nnSVG' and 'SpatialExperiment' Bioconductor packages: BiocManager::install('nnSVG').")
  }

  coords_all <- vst_sp_coords(obj)
  cells <- vst_sp_subsample(coords_all, max_spots)
  coords <- coords_all[cells, , drop = FALSE]
  message("Testing ", length(cells), " spots/bins in ", length(unique(coords$sample)), " sample(s).")

  expr_all <- vst_sp_lognorm(obj)
  expr <- if (length(cells) == ncol(expr_all)) expr_all else expr_all[, cells, drop = FALSE]
  genes <- vst_sp_top_variable(expr, n = ngenes, min_cells = min_spots)
  if (identical(method, "nnsvg") && length(genes) > 500) {
    message("nnSVG is slow (about 1-2 s per gene per 2,500 spots); testing the top 500 variable genes.")
    genes <- genes[seq_len(500)]
  }
  message("Testing ", length(genes), " genes with ", switch(method, sparkx = "SPARK-X", moran = "Moran's I", nnsvg = "nnSVG"), ".")

  per_sample <- list()
  for (s in unique(coords$sample)) {
    sc <- coords[coords$sample == s, , drop = FALSE]
    if (nrow(sc) < 20) {
      message("Sample ", s, " has fewer than 20 spots; skipped.")
      next
    }
    X <- expr[genes, sc$cell, drop = FALSE]
    keep <- Matrix::rowSums(X > 0) >= min(min_spots, max(3, floor(nrow(sc) * 0.01)))
    X <- X[keep, , drop = FALSE]
    message("Sample ", s, ": ", nrow(sc), " spots/bins, ", nrow(X), " genes.")
    res <- switch(
      method,
      moran = vst_sp_moran(X, sc, k = k),
      sparkx = vst_sp_sparkx(obj, rownames(X), sc),
      nnsvg = vst_sp_nnsvg(X, vst_sp_counts(obj)[rownames(X), sc$cell, drop = FALSE], sc)
    )
    res$sample <- s
    res$rank <- rank(-res$score, ties.method = "min")
    per_sample[[s]] <- res
  }
  if (!length(per_sample)) stop("No sample had enough spots/bins for the spatially variable gene test.")
  long <- do.call(rbind, per_sample)
  rownames(long) <- NULL

  # combine samples: mean rank (missing genes get the worst rank of that sample)
  all_genes <- unique(long$gene)
  rank_mat <- sapply(per_sample, function(r) {
    v <- stats::setNames(rep(nrow(r) + 1, length(all_genes)), all_genes)
    v[r$gene] <- r$rank
    v
  })
  score_mat <- sapply(per_sample, function(r) {
    v <- stats::setNames(rep(NA_real_, length(all_genes)), all_genes)
    v[r$gene] <- r$score
    v
  })
  padj_mat <- sapply(per_sample, function(r) {
    v <- stats::setNames(rep(NA_real_, length(all_genes)), all_genes)
    v[r$gene] <- r$padj
    v
  })
  rank_mat <- matrix(rank_mat, nrow = length(all_genes), dimnames = list(all_genes, names(per_sample)))
  score_mat <- matrix(score_mat, nrow = length(all_genes), dimnames = list(all_genes, names(per_sample)))
  padj_mat <- matrix(padj_mat, nrow = length(all_genes), dimnames = list(all_genes, names(per_sample)))
  combined <- data.frame(
    gene = all_genes,
    mean_rank = rowMeans(rank_mat),
    mean_score = rowMeans(score_mat, na.rm = TRUE),
    min_padj = suppressWarnings(apply(padj_mat, 1, min, na.rm = TRUE)),
    samples_tested = rowSums(!is.na(score_mat)),
    stringsAsFactors = FALSE
  )
  combined$min_padj[!is.finite(combined$min_padj)] <- NA
  combined <- combined[order(combined$mean_rank, -combined$mean_score), , drop = FALSE]
  combined$combined_rank <- seq_len(nrow(combined))
  if (ncol(score_mat) > 1) {
    sc_df <- as.data.frame(score_mat[combined$gene, , drop = FALSE])
    colnames(sc_df) <- paste0("score_", colnames(sc_df))
    combined <- cbind(combined, sc_df)
  }
  rownames(combined) <- NULL
  score_label <- switch(method, moran = "Moran's I", sparkx = "-log10 combined p (SPARK-X)", nnsvg = "Likelihood ratio (nnSVG)")

  top_genes <- head(combined$gene, top_n)
  vals <- as.matrix(Matrix::t(expr_all[top_genes, , drop = FALSE]))
  plot1 <- vst_sp_feature_maps(obj, vals, ncol = 3, coords = coords_all)

  top30 <- head(combined, 30)
  top30$gene <- factor(top30$gene, levels = rev(top30$gene))
  plot2 <- ggplot2::ggplot(top30, ggplot2::aes(x = gene, y = mean_score, fill = mean_rank)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_viridis_c(direction = -1, name = "Mean rank") +
    ggplot2::labs(x = NULL, y = paste("Mean", score_label), title = "Top spatially variable genes") +
    ggplot2::theme_bw()

  list(plot1 = plot1, plot2 = plot2, table1 = combined, table2 = long, object = obj, text_summary = score_label)
}

# Moran's I with a row-standardised kNN weight matrix; z-test under normality.
vst_sp_moran <- function(X, coords, k = 6) {
  knn <- vst_sp_knn(coords, k = k)
  W <- vst_sp_weights(knn)
  n <- ncol(X)
  Wt <- Matrix::t(W)
  S0 <- sum(W)
  S1 <- 0.5 * sum((W + Wt)^2)
  S2 <- sum((Matrix::rowSums(W) + Matrix::colSums(W))^2)
  EI <- -1 / (n - 1)
  VI <- (n^2 * S1 - n * S2 + 3 * S0^2) / ((n^2 - 1) * S0^2) - EI^2
  out <- vector("list", 0)
  chunks <- split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / 200))
  I <- numeric(nrow(X))
  for (ch in chunks) {
    Z <- as.matrix(X[ch, , drop = FALSE])
    Z <- Z - rowMeans(Z)
    num <- rowSums(as.matrix(Z %*% Wt) * Z)
    den <- rowSums(Z^2)
    I[ch] <- (n / S0) * num / pmax(den, 1e-12)
  }
  z <- (I - EI) / sqrt(max(VI, 1e-12))
  p <- stats::pnorm(z, lower.tail = FALSE)
  data.frame(gene = rownames(X), score = I, statistic = z, pval = p,
             padj = stats::p.adjust(p, "BH"), stringsAsFactors = FALSE)
}

vst_sp_sparkx <- function(object, genes, coords) {
  counts <- vst_sp_counts(object)[genes, coords$cell, drop = FALSE]
  loc <- as.matrix(coords[, c("x_um", "y_um")])
  rownames(loc) <- coords$cell
  res <- SPARK::sparkx(count_in = counts, locus_in = loc, X_in = NULL, numCores = 1, option = "mixture", verbose = FALSE)
  mt <- res$res_mtest
  p <- mt$combinedPval
  data.frame(gene = rownames(mt), score = -log10(pmax(p, 1e-300)), statistic = NA_real_, pval = p,
             padj = mt$adjustedPval, stringsAsFactors = FALSE)
}

vst_sp_nnsvg <- function(X, counts, coords) {
  keep_genes <- Matrix::rowSums(counts) > 0
  keep_cells <- Matrix::colSums(counts[keep_genes, , drop = FALSE]) > 0
  X <- X[keep_genes, keep_cells, drop = FALSE]
  counts <- counts[keep_genes, keep_cells, drop = FALSE]
  coords <- coords[keep_cells, , drop = FALSE]
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = counts, logcounts = X),
    spatialCoords = as.matrix(coords[, c("x_um", "y_um")])
  )
  spe <- nnSVG::nnSVG(spe, assay_name = "logcounts", n_threads = 1, verbose = FALSE)
  rd <- as.data.frame(SummarizedExperiment::rowData(spe))
  data.frame(gene = rownames(rd), score = rd$LR_stat, statistic = rd$LR_stat, pval = rd$pval,
             padj = rd$padj, stringsAsFactors = FALSE)
}
