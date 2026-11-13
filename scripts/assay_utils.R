get_assay_layer_matrix <- function(object,
                                   assay = "RNA",
                                   layer = "counts",
                                   slot_fallback = "counts",
                                   as_sparse = TRUE) {
  data <- tryCatch(
    SeuratObject::LayerData(object = object, assay = assay, layer = layer),
    error = function(e) NULL
  )

  if (is.null(data)) {
    data <- tryCatch(
      Seurat::GetAssayData(object, assay = assay, layer = layer),
      error = function(e) NULL
    )
  }

  if (is.null(data)) {
    data <- tryCatch(
      Seurat::GetAssayData(object, assay = assay, slot = slot_fallback),
      error = function(e) NULL
    )
  }

  if (is.null(data)) {
    assay_obj <- tryCatch(object[[assay]], error = function(e) NULL)

    if (!is.null(assay_obj)) {
      layer_names <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
      if (layer %in% layer_names) {
        data <- tryCatch(SeuratObject::LayerData(assay_obj, layer = layer), error = function(e) NULL)
      }

      if (is.null(data) && slot_fallback %in% slotNames(assay_obj)) {
        data <- tryCatch(slot(assay_obj, slot_fallback), error = function(e) NULL)
      }
    }
  }

  if (is.null(data)) {
    stop("Could not retrieve assay data for assay '", assay, "' and layer '", layer, "'.")
  }

  if (as_sparse && !inherits(data, "dgCMatrix")) {
    data <- as(data, "dgCMatrix")
  }

  data
}

sanitize_seurat_for_normalization <- function(object,
                                              assay = NULL,
                                              sample_name = NULL,
                                              min_cells = 2L,
                                              min_features = 2L) {
  assay_name <- assay
  if (is.null(assay_name) || !nzchar(assay_name)) {
    assay_name <- tryCatch(Seurat::DefaultAssay(object), error = function(e) NULL)
  }
  if (is.null(assay_name) || !nzchar(assay_name)) {
    stop("Could not determine the assay to normalize.")
  }

  sample_label <- sample_name
  if (is.null(sample_label) || !nzchar(sample_label)) {
    sample_label <- "sample"
  }

  Seurat::DefaultAssay(object) <- assay_name
  counts <- get_assay_layer_matrix(
    object = object,
    assay = assay_name,
    layer = "counts",
    slot_fallback = "counts",
    as_sparse = TRUE
  )

  if (inherits(counts, "dgCMatrix") && any(!is.finite(counts@x))) {
    stop(
      sprintf(
        "Sample '%s' contains non-finite count values in assay '%s'. Please re-check the uploaded matrix.",
        sample_label,
        assay_name
      )
    )
  }

  cell_totals <- Matrix::colSums(counts)
  keep_cells <- is.finite(cell_totals) & (cell_totals > 0)
  removed_cells <- sum(!keep_cells)

  if (!all(keep_cells)) {
    object <- object[, colnames(counts)[keep_cells], drop = FALSE]
  }

  counts <- get_assay_layer_matrix(
    object = object,
    assay = assay_name,
    layer = "counts",
    slot_fallback = "counts",
    as_sparse = TRUE
  )
  feature_totals <- Matrix::rowSums(counts)
  keep_features <- is.finite(feature_totals) & (feature_totals > 0)
  removed_features <- sum(!keep_features)

  if (!all(keep_features)) {
    object <- object[rownames(counts)[keep_features], , drop = FALSE]
  }

  counts <- get_assay_layer_matrix(
    object = object,
    assay = assay_name,
    layer = "counts",
    slot_fallback = "counts",
    as_sparse = TRUE
  )

  if (ncol(counts) < as.integer(min_cells)) {
    stop(
      sprintf(
        "Sample '%s' has %d valid bins/spots after removing zero-count bins. Please relax QC thresholds or re-check the uploaded data.",
        sample_label,
        ncol(counts)
      )
    )
  }

  if (nrow(counts) < as.integer(min_features)) {
    stop(
      sprintf(
        "Sample '%s' has %d valid genes after removing zero-count genes. Please relax QC thresholds or re-check the uploaded data.",
        sample_label,
        nrow(counts)
      )
    )
  }

  remaining_totals <- Matrix::colSums(counts)
  if (any(!is.finite(remaining_totals)) || any(remaining_totals <= 0)) {
    stop(
      sprintf(
        "Sample '%s' still has non-finite or zero total counts after cleanup, so normalization cannot continue.",
        sample_label
      )
    )
  }

  if (removed_cells > 0 || removed_features > 0) {
    message(
      sprintf(
        "Normalization cleanup for '%s': removed %d zero-count bins/spots and %d zero-count genes.",
        sample_label,
        removed_cells,
        removed_features
      )
    )
  }

  object
}

# Cells to draw in a heatmap: all of them up to `max_cells`; above that an
# equal-size random sample of every group (fixed seed: the same cells each
# run). A heatmap of hundreds of thousands of Visium HD bins cannot be read
# and needs GBs of memory for its data and its drawing; the marker tests
# themselves always use every cell. NULL = all cells.
vst_heatmap_cells <- function(object, group.by = NULL, max_cells = 30000L, seed = 42L) {
  n <- ncol(object)
  if (n <= max_cells) return(NULL)
  g <- if (!is.null(group.by) && group.by %in% colnames(object@meta.data)) object@meta.data[[group.by]] else Seurat::Idents(object)
  g <- as.character(g)
  groups <- unique(g)
  per <- max(50L, floor(max_cells / max(1L, length(groups))))
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  pick <- unlist(lapply(groups, function(k) {
    idx <- which(g == k)
    if (length(idx) > per) idx[sort(sample.int(length(idx), per))] else idx
  }), use.names = FALSE)
  colnames(object)[sort(pick)]
}

# Caption for a heatmap drawn from a sample of the cells
vst_heatmap_caption <- function(cells, object) {
  if (is.null(cells)) return(NULL)
  sprintf("%s of %s cells shown (an equal random sample of each group); the marker genes come from all cells.",
          format(length(cells), big.mark = ","), format(ncol(object), big.mark = ","))
}

# Rows of a SingleR result to draw: all up to `max_cells`; above that an
# equal-size random sample of every predicted label (fixed seed).
vst_singler_display_rows <- function(pred, max_cells = 30000L, seed = 42L) {
  n <- nrow(pred)
  if (n <= max_cells) return(seq_len(n))
  lab <- as.character(pred$labels)
  groups <- unique(lab)
  per <- max(50L, floor(max_cells / max(1L, length(groups))))
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  sort(unlist(lapply(groups, function(k) {
    idx <- which(lab == k)
    if (length(idx) > per) idx[sample.int(length(idx), per)] else idx
  }), use.names = FALSE))
}
