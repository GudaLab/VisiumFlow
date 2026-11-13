# =============================================================================
# scripts/spatial_qc.R  (VisiumFlow) - Spatial QC: local outliers
# SpotSweeper (Totty et al. 2025 Nat Methods) compares every spot/bin with its
# k nearest spatial neighbours instead of using one global threshold, so
# low-quality spots inside otherwise good tissue (and good spots in naturally
# low-count regions) are judged fairly. Robust local z-score:
#   z = qnorm(0.75) * (x - median(neighbours)) / MAD(neighbours)
# Low library size / low detected genes (log scale) and high mitochondrial
# percentage are flagged when |z| exceeds the cutoff. The built-in method
# computes the same score without the SpotSweeper package.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

vst_local_z <- function(values, idx) {
  nb <- matrix(values[idx], nrow = nrow(idx))
  med <- if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMedians(nb, na.rm = TRUE)
  } else {
    apply(nb, 1, stats::median, na.rm = TRUE)
  }
  dev <- abs(nb - med)
  mad <- if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMedians(dev, na.rm = TRUE)
  } else {
    apply(dev, 1, stats::median, na.rm = TRUE)
  }
  z <- stats::qnorm(0.75) * (values - med) / mad
  z[!is.finite(z)] <- 0
  z
}

# Returns a data.frame (one row per spot/bin) with local z-scores and flags.
vst_spatial_local_outliers <- function(object, feature_col, count_col, mito_col = "percent.mt",
                                       method = "spotsweeper", k = 36, cutoff = 3) {
  k <- max(4L, as.integer(k %||% 36))
  cutoff <- max(0.5, as.numeric(cutoff %||% 3))
  coords <- vst_sp_coords(object)
  md <- object@meta.data[coords$cell, , drop = FALSE]
  metrics <- list(
    list(name = "count", col = count_col, direction = "lower", log = TRUE),
    list(name = "feature", col = feature_col, direction = "lower", log = TRUE),
    list(name = "mito", col = mito_col, direction = "higher", log = FALSE)
  )
  metrics <- Filter(function(m) !is.null(m$col) && !is.na(m$col) && m$col %in% colnames(md) &&
                      stats::var(as.numeric(md[[m$col]]), na.rm = TRUE) > 0, metrics)
  if (!length(metrics)) stop("No QC metric varies between spots/bins; local outliers cannot be computed.")
  small <- names(which(table(coords$sample) <= k))
  if (length(small)) stop("Each sample needs more spots/bins than k = ", k, " (too small: ", paste(small, collapse = ", "), ").")

  use_ss <- identical(method, "spotsweeper") && requireNamespace("SpotSweeper", quietly = TRUE) &&
    requireNamespace("SpatialExperiment", quietly = TRUE)
  if (identical(method, "spotsweeper") && !use_ss) message("SpotSweeper is not installed; using the built-in local z-score.")
  out <- data.frame(cell = coords$cell, sample = coords$sample, stringsAsFactors = FALSE)
  if (use_ss) {
    cd <- data.frame(sample_id = coords$sample, row.names = coords$cell)
    for (m in metrics) cd[[m$name]] <- as.numeric(md[[m$col]])
    dummy <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 0, dims = c(1L, nrow(cd)), dimnames = list("placeholder", coords$cell))
    spe <- SpatialExperiment::SpatialExperiment(assays = list(counts = dummy), colData = S4Vectors::DataFrame(cd),
                                                spatialCoords = as.matrix(coords[, c("x_um", "y_um")]))
    for (m in metrics) {
      spe <- SpotSweeper::localOutliers(spe, metric = m$name, direction = m$direction, n_neighbors = k,
                                        samples = "sample_id", log = m$log, cutoff = cutoff)
    }
    res <- as.data.frame(SummarizedExperiment::colData(spe))
    for (m in metrics) {
      out[[paste0(m$name, "_z")]] <- round(as.numeric(res[[paste0(m$name, "_z")]]), 3)
      out[[paste0(m$name, "_outlier")]] <- as.logical(res[[paste0(m$name, "_outliers")]])
    }
    method_label <- "SpotSweeper"
  } else {
    knn <- vst_sp_knn(coords, k = k)
    for (m in metrics) {
      v <- as.numeric(md[[m$col]])
      if (isTRUE(m$log)) v <- log1p(v)
      z <- vst_local_z(v, knn$idx)
      out[[paste0(m$name, "_z")]] <- round(z, 3)
      out[[paste0(m$name, "_outlier")]] <- if (identical(m$direction, "lower")) z < -cutoff else z > cutoff
    }
    method_label <- "built-in local z-score"
  }
  flag_cols <- grep("_outlier$", colnames(out), value = TRUE)
  out$local_outlier <- Reduce(`|`, lapply(flag_cols, function(cn) out[[cn]] %in% TRUE))
  attr(out, "method") <- method_label
  message(sum(out$local_outlier), " of ", nrow(out), " spots/bins are local outliers (", method_label, ", k = ", k, ", cutoff = ", cutoff, ").")
  out
}

# Summary table per sample and a map of the flagged spots/bins.
vst_spatial_qc_report <- function(object, flags) {
  tab <- do.call(rbind, lapply(split(flags, flags$sample), function(d) {
    data.frame(
      Sample = d$sample[1],
      Spots_or_bins = nrow(d),
      Low_library_size = sum(d$count_outlier %in% TRUE),
      Low_detected_genes = sum(d$feature_outlier %in% TRUE),
      High_mito_percent = sum(d$mito_outlier %in% TRUE),
      Local_outliers = sum(d$local_outlier),
      Percent_outliers = round(100 * mean(d$local_outlier), 2),
      stringsAsFactors = FALSE
    )
  }))
  rownames(tab) <- NULL
  lab <- stats::setNames(ifelse(flags$local_outlier, "Local outlier", "Not an outlier"), flags$cell)
  pal <- c("Not an outlier" = "grey80", "Local outlier" = "#d62728")
  plot <- vst_sp_map(object, factor(lab, levels = names(pal)), legend_title = "Spatial QC", palette = pal,
                     title = paste0("Local outliers (", attr(flags, "method") %||% "local z-score", ")"))
  list(table = tab, plot = plot)
}
