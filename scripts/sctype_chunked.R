# =============================================================================
# scripts/sctype_chunked.R
#
# ScType cluster scores without a dense genes x cells matrix.
#
# ScType (scripts/sctype/sctype_score_.R) takes the whole expression matrix as
# a dense matrix: for Visium HD (hundreds of thousands of bins) the dense copy
# of every gene x every bin alone needs hundreds of GB, and the score of every
# cell is then computed in an R loop. vst_sctype_cluster_table() gives the
# same per-cluster table as
#
#   es.max <- sctype_score(as.matrix(mat), scaled, gs, gs2)
#   rowSums(es.max[, cells of each cluster]), sorted, top 10 per cluster
#
# but reads only the marker genes of the gene sets and works through the
# cells in blocks (`chunk_size`), so memory stays small whatever the number of
# cells. The arithmetic is ScType's own: genes z-scored across all cells when
# the input is not scaled, marker-sensitivity weights, positive markers summed
# / sqrt(n), negative markers subtracted / sqrt(n) (0 when there are none or
# the sum is NA), cell-type rows that are NA for every cell left out.
# =============================================================================

vst_sctype_cluster_table <- function(mat, scaled, gs, gs2 = NULL, clusters, chunk_size = 50000L, top = 10L) {
  if (is.null(rownames(mat)) || is.null(colnames(mat))) stop("ScType needs gene and cell names on the matrix.")
  if (length(clusters) != ncol(mat)) stop("ScType: one cluster label is needed for every cell of the matrix.")
  up <- toupper(rownames(mat))

  # marker sensitivity: how many positive gene sets use a gene (all gene sets, as in sctype_score)
  marker_stat <- sort(table(unlist(gs)), decreasing = TRUE)
  sensitivity <- scales::rescale(as.numeric(marker_stat), to = c(0, 1), from = c(length(gs), 1))
  names(sensitivity) <- names(marker_stat)

  # genes of each set found in the data, in the data's row order (as sctype_score)
  found <- function(g) up[up %in% as.character(g)]
  types <- names(gs)
  pos <- lapply(gs, found)
  neg <- lapply(types, function(t) if (!is.null(gs2) && t %in% names(gs2)) found(gs2[[t]]) else character(0))
  names(neg) <- types

  genes <- unique(c(unlist(pos), unlist(neg)))
  if (!length(genes)) stop("None of the ScType marker genes of this tissue were found in the data.")
  rows <- match(genes, up)                       # first row of each name, as Z[name, ] does
  pos_i <- lapply(pos, function(g) match(g, genes))
  neg_i <- lapply(neg, function(g) match(g, genes))
  # rows multiplied by their marker sensitivity: the genes of the positive sets
  weighted <- genes %in% unique(unlist(pos))
  w <- rep(1, length(genes))
  w[weighted] <- sensitivity[genes[weighted]]
  w[is.na(w)] <- 1

  sub <- mat[rows, , drop = FALSE]               # marker genes only (sparse stays sparse)
  n <- ncol(sub)
  if (!isTRUE(scaled)) {
    # z-score of each gene across all cells (scale(): mean, sd with n - 1)
    if (inherits(sub, "Matrix")) {
      mu <- Matrix::rowMeans(sub)
      sq <- Matrix::rowSums(sub^2)
    } else {
      mu <- rowMeans(sub)
      sq <- rowSums(sub^2)
    }
    sdev <- sqrt(pmax(sq - n * mu^2, 0) / (n - 1))
  }

  cl <- as.character(clusters)
  cl_levels <- unique(cl)
  sums <- matrix(0, nrow = length(types), ncol = length(cl_levels), dimnames = list(types, cl_levels))
  for (start in seq(1L, n, by = chunk_size)) {
    cols <- start:min(n, start + chunk_size - 1L)
    Z <- as.matrix(sub[, cols, drop = FALSE])
    if (!isTRUE(scaled)) Z <- (Z - mu) / sdev
    Z <- Z * w
    es <- vapply(types, function(t) {
      p <- pos_i[[t]]
      t1 <- colSums(Z[p, , drop = FALSE]) / sqrt(length(p))
      q <- neg_i[[t]]
      t2 <- if (length(q)) -colSums(Z[q, , drop = FALSE]) / sqrt(length(q)) else rep(NA_real_, length(cols))
      t2[is.na(t2)] <- 0
      t1 + t2
    }, numeric(length(cols)))
    if (length(cols) == 1L) es <- matrix(es, nrow = 1L, dimnames = list(NULL, types))
    # per-cluster sums of this block (cell types in columns of `es`)
    block <- rowsum(es, cl[cols], reorder = FALSE)
    sums[, rownames(block)] <- sums[, rownames(block)] + t(block)
    rm(Z, es, block)
  }
  # cell types that are NA for every cell (no marker in the data) are left out, as in es.max
  all_na <- vapply(types, function(t) length(pos_i[[t]]) == 0L, logical(1))
  sums <- sums[!all_na, , drop = FALSE]

  out <- do.call("rbind", lapply(cl_levels, function(k) {
    s <- sort(sums[, k], decreasing = TRUE)
    utils::head(data.frame(cluster = k, type = names(s), scores = s, ncells = sum(cl == k)), top)
  }))
  out
}

# The matrix ScType reads, as the annotation step chose it before: the assay's
# scale.data when it has one (scaled = TRUE), otherwise its data (or counts),
# which ScType z-scores itself. The matrix is not copied or made dense here.
vst_sctype_source <- function(obj, assay_name) {
  scaled_mat <- tryCatch(
    get_assay_layer_matrix(object = obj, assay = assay_name, layer = "scale.data",
                           slot_fallback = "scale.data", as_sparse = FALSE),
    error = function(e) NULL
  )
  if (!is.null(scaled_mat) && nrow(scaled_mat) > 0 && ncol(scaled_mat) > 0) {
    return(list(mat = scaled_mat, scaled = TRUE))
  }
  for (layer_name in c("data", "counts")) {
    m <- tryCatch(
      get_assay_layer_matrix(object = obj, assay = assay_name, layer = layer_name,
                             slot_fallback = layer_name, as_sparse = FALSE),
      error = function(e) NULL
    )
    if (!is.null(m) && nrow(m) > 0 && ncol(m) > 0) return(list(mat = m, scaled = FALSE))
  }
  stop("Could not retrieve a usable matrix for assay '", assay_name, "'.")
}
