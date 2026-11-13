# =============================================================================
# scripts/spatial_deconvolution.R  (VisiumFlow) - Cell Type Deconvolution
# RCTD from the spacexr package (Cable et al. 2022 Nat Biotechnol). Works with
# the Bioconductor API (createRctd/runRctd) and the GitHub API
# (create.RCTD/run.RCTD). The reference can be a Seurat object, a
# SingleCellExperiment, a spacexr Reference or list(counts, cell_types).
# Results are stored as 'deconv_first_type' and 'deconv_<cell type>' weights.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

# Example reference: the downsampled lymph-node reference distributed with
# spacexr (dmcable/spacexr, inst/extdata/Reference/Visium_Lymph_Ref). It is
# copied to www/example_reference/ when VisiumFlow is installed and downloaded
# from GitHub on first use otherwise.
vst_sp_example_reference_path <- function() {
  local_file <- vstdavis_app_file("www", "example_reference", "spacexr_lymph_node_reference.rds")
  if (file.exists(local_file)) return(local_file)
  dir.create(dirname(local_file), recursive = TRUE, showWarnings = FALSE)
  url <- "https://raw.githubusercontent.com/dmcable/spacexr/master/inst/extdata/Reference/Visium_Lymph_Ref/ref_downsampled.rds"
  message("Downloading the example single-cell reference from ", url)
  utils::download.file(url, local_file, mode = "wb", quiet = TRUE)
  local_file
}

# Tumour reference of the GSE230207 example (primary CNS lymphoma, Visium):
# the single-cell RNA-seq of primary CNS lymphoma GEO GSE181304 (Chromium 3'
# v2; tumour B cells, T cells, macrophages, microglia, oligodendrocytes),
# the data set the authors of GSE230207 used for their deconvolution. Built
# once with scripts/tools/make_pcnsl_reference.R; kept in
# www/example_reference/ and downloaded from the VisiumFlow web server on first
# use when it is missing.
VST_PCNSL_REFERENCE <- "PCNSL_GSE181304_reference.rds"
vst_sp_pcnsl_reference_path <- function() {
  local_file <- vstdavis_app_file("www", "example_reference", VST_PCNSL_REFERENCE)
  if (file.exists(local_file)) return(local_file)
  dir.create(dirname(local_file), recursive = TRUE, showWarnings = FALSE)
  base <- if (exists("vst_example_base_url", mode = "function")) sub("/example_data$", "", vst_example_base_url()) else
    "https://www.gudalab-rtools.net/VisiumFlow"
  url <- paste0(base, "/example_reference/", VST_PCNSL_REFERENCE)
  message("Downloading the primary CNS lymphoma reference (GSE181304) from ", url)
  ok <- tryCatch({ utils::download.file(url, local_file, mode = "wb", quiet = TRUE); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!isTRUE(ok) || !file.exists(local_file) || file.size(local_file) < 1000) {
    unlink(local_file)
    stop("The primary CNS lymphoma reference is not available yet. Build it once with ",
         "scripts/tools/make_pcnsl_reference.R from the GEO GSE181304 files (see the comments in that script) ",
         "or upload your own reference.", call. = FALSE)
  }
  local_file
}

# list(counts = genes x cells dgCMatrix of integers, cell_types = named character)
vst_sp_read_reference <- function(ref, cell_type_col = NULL) {
  if (is.character(ref) && length(ref) == 1 && file.exists(ref)) ref <- readRDS(ref)
  counts <- NULL
  types <- NULL
  if (inherits(ref, "Seurat")) {
    assay <- if ("RNA" %in% Seurat::Assays(ref)) "RNA" else Seurat::DefaultAssay(ref)
    counts <- vst_sp_layer(ref, assay, "counts")
    if (is.null(cell_type_col) || !cell_type_col %in% colnames(ref@meta.data)) stop("Choose the reference column that holds the cell types.")
    types <- stats::setNames(as.character(ref@meta.data[colnames(counts), cell_type_col]), colnames(counts))
  } else if (inherits(ref, "SummarizedExperiment")) {
    an <- SummarizedExperiment::assayNames(ref)
    counts <- SummarizedExperiment::assay(ref, if ("counts" %in% an) "counts" else an[1])
    cd <- as.data.frame(SummarizedExperiment::colData(ref))
    if (is.null(cell_type_col) || !cell_type_col %in% colnames(cd)) stop("Choose the reference column that holds the cell types.")
    types <- stats::setNames(as.character(cd[[cell_type_col]]), colnames(counts))
  } else if (isS4(ref) && all(c("counts", "cell_types") %in% methods::slotNames(ref))) {
    counts <- methods::slot(ref, "counts")
    types <- stats::setNames(as.character(methods::slot(ref, "cell_types")), names(methods::slot(ref, "cell_types")))
  } else if (is.list(ref) && all(c("counts", "cell_types") %in% names(ref))) {
    counts <- ref$counts
    types <- ref$cell_types
    if (is.null(names(types))) names(types) <- colnames(counts)
  } else {
    stop("Unsupported reference file. Use a Seurat object, a SingleCellExperiment or a spacexr Reference saved with saveRDS().")
  }
  if (!inherits(counts, "dgCMatrix")) counts <- methods::as(counts, "dgCMatrix")
  types <- types[colnames(counts)]
  keep <- !is.na(types) & nzchar(types)
  counts <- counts[, keep, drop = FALSE]
  types <- types[keep]
  # spacexr does not accept '/' in cell type names
  types <- gsub("/", "_", types, fixed = TRUE)
  counts@x <- round(counts@x)
  list(counts = counts, cell_types = types)
}

# Column names that can hold cell types (used to fill the selector in the UI)
vst_sp_reference_columns <- function(ref) {
  if (is.character(ref) && length(ref) == 1 && file.exists(ref)) ref <- readRDS(ref)
  md <- NULL
  if (inherits(ref, "Seurat")) md <- ref@meta.data
  if (inherits(ref, "SummarizedExperiment")) md <- as.data.frame(SummarizedExperiment::colData(ref))
  if (is.null(md)) return(c("cell_types"))
  cand <- names(md)[vapply(md, function(x) (is.character(x) || is.factor(x)) && length(unique(x)) >= 2 && length(unique(x)) <= 200, logical(1))]
  if (!length(cand)) cand <- names(md)
  cand
}

datainput_sp_deconv <- function(index_object, index_annotation_field = NULL, index_reference = NULL,
                                index_ref_column = NULL, index_mode = "full", index_umi_min = 50,
                                index_max_spots = 50000, index_cores = 2, index_top = 6) {
  if (!requireNamespace("spacexr", quietly = TRUE)) {
    stop("Deconvolution needs the 'spacexr' package (RCTD): BiocManager::install('spacexr') or remotes::install_github('dmcable/spacexr').")
  }
  obj <- index_object
  mode <- match.arg(as.character(index_mode %||% "full"), c("full", "doublet", "multi"))
  umi_min <- max(1, as.numeric(index_umi_min %||% 50))
  cores <- max(1, as.integer(index_cores %||% 2))
  top_n <- max(1, as.integer(index_top %||% 6))
  if (is.null(index_reference)) stop("Upload a single-cell reference or choose the example reference.")

  ref <- vst_sp_read_reference(index_reference, index_ref_column)
  type_counts <- table(ref$cell_types)
  small <- names(type_counts)[type_counts < 25]
  if (length(small)) {
    message("Cell types with fewer than 25 reference cells were removed: ", paste(small, collapse = ", "))
    keep <- !ref$cell_types %in% small
    ref$counts <- ref$counts[, keep, drop = FALSE]
    ref$cell_types <- ref$cell_types[keep]
  }
  if (length(unique(ref$cell_types)) < 2) stop("The reference needs at least two cell types with 25 or more cells.")
  message("Reference: ", ncol(ref$counts), " cells, ", length(unique(ref$cell_types)), " cell types.")

  coords_all <- vst_sp_coords(obj)
  count_assay <- vst_sp_counts_assay(obj)
  shared <- intersect(rownames(obj[[count_assay]]), rownames(ref$counts))
  if (length(shared) < 500) {
    stop("The reference and the spatial data share only ", length(shared), " gene names. Check that both are from the same species and use gene symbols.")
  }
  message(length(shared), " genes are shared between the reference and the spatial data.")

  run_cells <- vst_sp_subsample(coords_all, index_max_spots)
  coords <- coords_all[run_cells, , drop = FALSE]
  xy <- vst_sp_staggered(coords)
  rownames(xy) <- coords$cell
  # only the shared genes of the spots that are run (keeps memory low)
  sp_counts <- vst_sp_counts(obj, cells = coords$cell, features = shared)
  shared <- intersect(shared, rownames(sp_counts))
  sp_counts <- sp_counts[shared, coords$cell, drop = FALSE]
  sp_counts@x <- round(sp_counts@x)
  # total UMIs per spot over all genes, as RCTD expects
  n_umi_col <- paste0("nCount_", count_assay)
  n_umi <- if (n_umi_col %in% colnames(obj@meta.data)) {
    stats::setNames(round(obj@meta.data[coords$cell, n_umi_col]), coords$cell)
  } else {
    Matrix::colSums(sp_counts)
  }
  n_umi <- pmax(n_umi, Matrix::colSums(sp_counts))
  ref_counts <- ref$counts[shared, , drop = FALSE]
  ref_counts@x <- round(ref_counts@x)
  message("Running RCTD (", mode, " mode) on ", ncol(sp_counts), " spots/bins with ", cores, " core(s).")
  invisible(gc())

  ns <- asNamespace("spacexr")
  if (exists("createRctd", envir = ns, inherits = FALSE)) {
    spe <- SpatialExperiment::SpatialExperiment(assays = list(counts = sp_counts), spatialCoords = xy)
    ref_se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = ref_counts),
      colData = S4Vectors::DataFrame(cell_type = ref$cell_types[colnames(ref_counts)])
    )
    rctd_data <- spacexr::createRctd(spe, ref_se, cell_type_col = "cell_type", UMI_min = umi_min)
    res <- spacexr::runRctd(rctd_data, rctd_mode = mode, max_cores = cores)
    W <- t(as.matrix(SummarizedExperiment::assay(res, "weights")))
    cd <- as.data.frame(SummarizedExperiment::colData(res))
    first <- if ("first_type" %in% colnames(cd)) stats::setNames(as.character(cd$first_type), rownames(cd)) else NULL
  } else {
    reference <- spacexr::Reference(ref_counts, factor(ref$cell_types[colnames(ref_counts)]), n_max_cells = 10000)
    puck <- withCallingHandlers(
      spacexr::SpatialRNA(as.data.frame(xy), sp_counts, nUMI = n_umi),
      warning = function(w) if (grepl("nUMI does not match", conditionMessage(w))) invokeRestart("muffleWarning")
    )
    rctd <- spacexr::create.RCTD(puck, reference, max_cores = cores, UMI_min = umi_min)
    rctd <- spacexr::run.RCTD(rctd, doublet_mode = mode)
    if (identical(mode, "multi")) {
      res_list <- rctd@results
      types_all <- rctd@cell_type_info$info[[2]]
      W <- t(vapply(res_list, function(r) {
        v <- stats::setNames(rep(0, length(types_all)), types_all)
        v[names(r$sub_weights)] <- r$sub_weights
        v
      }, numeric(length(types_all))))
      rownames(W) <- colnames(rctd@spatialRNA@counts)
      first <- NULL
    } else {
      W <- as.matrix(spacexr::normalize_weights(rctd@results$weights))
      first <- NULL
      if (identical(mode, "doublet")) {
        df <- rctd@results$results_df
        first <- stats::setNames(as.character(df$first_type), rownames(df))
      }
    }
  }
  W[!is.finite(W)] <- 0
  rs <- rowSums(W)
  W[rs > 0, ] <- W[rs > 0, , drop = FALSE] / rs[rs > 0]
  if (is.null(first)) first <- stats::setNames(colnames(W)[max.col(W, ties.method = "first")], rownames(W))
  first[rs == 0] <- NA
  message("RCTD finished: ", sum(rs > 0), " spots/bins deconvolved.")

  # spots not deconvolved (subset or below UMI_min): copy from 5 nearest
  # deconvolved spots in expression space
  missing <- setdiff(colnames(obj), rownames(W)[rs > 0])
  source_tag <- stats::setNames(rep("RCTD", ncol(obj)), colnames(obj))
  if (length(missing)) {
    red <- if ("harmony" %in% Seurat::Reductions(obj)) "harmony" else if ("pca" %in% Seurat::Reductions(obj)) "pca" else NULL
    done <- rownames(W)[rs > 0]
    if (!is.null(red) && length(done) >= 5) {
      emb <- Seurat::Embeddings(obj, red)[, seq_len(min(20, ncol(Seurat::Embeddings(obj, red)))), drop = FALSE]
      nn <- RANN::nn2(emb[done, , drop = FALSE], emb[missing, , drop = FALSE], k = 5)
      Wm <- t(vapply(seq_along(missing), function(i) colMeans(W[done[nn$nn.idx[i, ]], , drop = FALSE]), numeric(ncol(W))))
      rownames(Wm) <- missing
      W <- rbind(W[done, , drop = FALSE], Wm)
      first <- c(first[done], stats::setNames(colnames(W)[max.col(Wm, ties.method = "first")], missing))
      source_tag[missing] <- "nearest neighbours"
      message(length(missing), " spots/bins were labelled from their nearest deconvolved neighbours.")
    } else {
      W <- W[done, , drop = FALSE]
    }
  }
  W <- W[intersect(colnames(obj), rownames(W)), , drop = FALSE]
  type_names <- colnames(W)
  safe <- make.names(paste0("deconv_", type_names), unique = TRUE)
  obj$deconv_first_type <- first[colnames(obj)]
  for (j in seq_along(type_names)) obj@meta.data[[safe[j]]] <- W[colnames(obj), j]
  obj$deconv_source <- source_tag[colnames(obj)]

  plot1 <- vst_sp_map(obj, "deconv_first_type", legend_title = "Dominant cell type", coords = coords_all)
  top_types <- names(sort(colMeans(W), decreasing = TRUE))[seq_len(min(top_n, ncol(W)))]
  plot2 <- vst_sp_feature_maps(obj, W[, top_types, drop = FALSE], ncol = 3, coords = coords_all)

  grp <- obj$seurat_clusters %||% obj$orig.ident
  g <- as.character(grp[colnames(obj)])
  sums <- rowsum(W[colnames(obj), , drop = FALSE], g)
  mean_w <- sums / as.vector(table(g)[rownames(sums)])
  long <- data.frame(cluster = rep(rownames(mean_w), ncol(mean_w)), cell_type = rep(colnames(mean_w), each = nrow(mean_w)), weight = as.vector(mean_w))
  cl_levels <- rownames(mean_w)[order(suppressWarnings(as.numeric(rownames(mean_w))), rownames(mean_w))]
  long$cluster <- factor(long$cluster, levels = cl_levels)
  plot3 <- ggplot2::ggplot(long, ggplot2::aes(x = cluster, y = weight, fill = cell_type)) +
    ggplot2::geom_col(position = "fill") +
    ggplot2::scale_fill_manual(values = vst_sp_palette(ncol(W))) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = "Seurat cluster", y = "Mean cell type weight", fill = "Cell type", title = "Deconvolved composition of each cluster") +
    ggplot2::theme_bw()

  table1 <- data.frame(cluster = rownames(mean_w), round(mean_w, 4), check.names = FALSE, row.names = NULL)
  table2 <- data.frame(cell = rownames(W), sample = coords_all[rownames(W), "sample"], dominant_type = first[rownames(W)],
                       source = source_tag[rownames(W)], round(W, 4), check.names = FALSE, row.names = NULL)
  labels <- data.frame(cell = colnames(obj), deconv_first_type = obj$deconv_first_type, obj@meta.data[, safe, drop = FALSE],
                       check.names = FALSE, row.names = NULL)
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = table1, table2 = table2, object = obj, labels = labels)
}
