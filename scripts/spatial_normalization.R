# =============================================================================
# scripts/spatial_normalization.R  (VisiumFlow) - SpaNorm
# SpaNorm (Salim et al. 2025 Genome Biology) models library size as a smooth
# function of tissue position (thin-plate splines in a negative binomial GLM)
# and removes it while keeping spatially structured biology. Used per sample
# as a drop-in replacement for LogNormalize: the normalised values are written
# to the 'data' layer and the rest of the workflow (variable genes, scaling,
# PCA, integration) is unchanged.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

vst_spanorm_seurat <- function(x, assay, max_fit_spots = 10000, df_tps = 6) {
  if (!(requireNamespace("SpaNorm", quietly = TRUE) && requireNamespace("SpatialExperiment", quietly = TRUE))) {
    stop("SpaNorm needs the 'SpaNorm' and 'SpatialExperiment' Bioconductor packages (BiocManager::install('SpaNorm')). Choose LogNormalize or SCTransform to run without them.")
  }
  coords <- vst_sp_coords(x)
  counts <- vst_sp_layer(x, assay, "counts")
  if (is.null(counts)) stop("No raw counts found in assay '", assay, "' for SpaNorm.")
  coords <- coords[match(colnames(counts), coords$cell), , drop = FALSE]
  if (anyNA(coords$cell)) stop("Some spots/bins have no tissue coordinates; SpaNorm needs the spatial image data.")
  # genes seen in at least 10 spots/bins (or 0.5% of them) are modelled
  detected <- Matrix::rowSums(counts > 0) >= max(10, ceiling(0.005 * ncol(counts)))
  if (sum(detected) < 50) stop("Too few genes are detected for SpaNorm.")
  counts@x <- round(counts@x)
  # a DelayedArray makes SpaNorm normalise in gene blocks (lower peak memory)
  y <- counts[detected, , drop = FALSE]
  if (requireNamespace("DelayedArray", quietly = TRUE)) y <- DelayedArray::DelayedArray(y)
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = y),
    spatialCoords = as.matrix(coords[, c("x_um", "y_um")])
  )
  sample_p <- min(0.25, max_fit_spots / ncol(spe))
  message("SpaNorm: ", sum(detected), " genes, ", ncol(spe), " spots/bins; fitting on ", round(100 * sample_p, 1), "% of them.")
  spe <- SpaNorm::SpaNorm(spe, sample.p = sample_p, df.tps = df_tps, verbose = FALSE)
  norm <- SummarizedExperiment::assay(spe, "logcounts")
  norm <- methods::as(norm, "dgCMatrix")
  norm@x[!is.finite(norm@x) | norm@x < 0] <- 0
  norm <- Matrix::drop0(norm)
  # genes not modelled (detected in too few spots/bins) are set to 0
  P <- Matrix::sparseMatrix(i = which(detected), j = seq_len(sum(detected)), x = 1,
                            dims = c(nrow(counts), sum(detected)))
  full <- methods::as(P %*% norm, "dgCMatrix")
  dimnames(full) <- dimnames(counts)
  x <- SeuratObject::SetAssayData(x, assay = assay, layer = "data", new.data = full[rownames(x[[assay]]), colnames(x), drop = FALSE])
  x
}
