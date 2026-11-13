# =============================================================================
# scripts/spatial_utils.R  (VisiumFlow)
# Shared helpers for the Spatial Analysis menu: tissue coordinates in microns
# for every platform, spatial nearest neighbours, expression access that works
# with split Seurat v5 layers, grouping columns and spatial map plots.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ---------------------------------------------------------------------------
# Coordinates
# ---------------------------------------------------------------------------

# Microns per coordinate unit for one image of a Seurat object.
vst_sp_um_per_unit <- function(object, image_name, cells) {
  img <- object@images[[image_name]]
  sf <- tryCatch(Seurat::ScaleFactors(img), error = function(e) NULL)
  spot_px <- suppressWarnings(as.numeric(sf$spot %||% NA))
  # Space Ranger's spot_diameter_fullres is the pixel width of a theoretical
  # 65 um spot (standard Visium; the capture spots themselves are 55 um), and
  # the bin width for Visium HD bins
  spot_um <- 65
  if ("bin_size_um" %in% colnames(object@meta.data)) {
    b <- suppressWarnings(as.numeric(object@meta.data[cells, "bin_size_um"]))
    b <- b[is.finite(b)]
    if (length(b)) spot_um <- stats::median(b)
  }
  seg <- object@misc$visium_hd_segmentation
  if (!is.null(seg) && is.finite(suppressWarnings(as.numeric(seg$microns_per_pixel %||% NA)))) {
    return(as.numeric(seg$microns_per_pixel))
  }
  if (!is.finite(spot_px) || spot_px <= 0) return(1)
  spot_um / spot_px
}

# data.frame(cell, x, y, x_um, y_um, sample, image) for every cell with a position.
# x/y are full-resolution image pixels (Visium / Visium HD).
vst_sp_coords <- function(object) {
  images <- names(object@images)
  if (!length(images)) {
    stop("This object has no spatial image/coordinates. Spatial analyses need the spatial folder of each sample.")
  }
  out <- list()
  for (img_name in images) {
    img <- object@images[[img_name]]
    xy <- NULL
    if (inherits(img, "VisiumV1")) {
      xy <- tryCatch(Seurat::GetTissueCoordinates(img, scale = NULL, cols = c("imagecol", "imagerow")), error = function(e) NULL)
      if (!is.null(xy)) xy <- data.frame(cell = rownames(xy), x = xy[[1]], y = xy[[2]])
    } else {
      xy <- tryCatch(Seurat::GetTissueCoordinates(img), error = function(e) NULL)
      if (!is.null(xy)) {
        if (!"cell" %in% colnames(xy)) xy$cell <- rownames(xy)
        if (all(c("x", "y") %in% colnames(xy))) {
          xy <- data.frame(cell = xy$cell, x = xy$x, y = xy$y)
        } else if (all(c("imagecol", "imagerow") %in% colnames(xy))) {
          xy <- data.frame(cell = xy$cell, x = xy$imagecol, y = xy$imagerow)
        } else {
          xy <- data.frame(cell = xy$cell, x = xy[[1]], y = xy[[2]])
        }
      }
    }
    if (is.null(xy) || !nrow(xy)) next
    xy <- xy[xy$cell %in% colnames(object), , drop = FALSE]
    if (!nrow(xy)) next
    upu <- vst_sp_um_per_unit(object, img_name, xy$cell)
    xy$x_um <- xy$x * upu
    xy$y_um <- xy$y * upu
    xy$image <- img_name
    out[[img_name]] <- xy
  }
  coords <- do.call(rbind, out)
  if (is.null(coords) || !nrow(coords)) {
    stop("No spatial coordinates could be read from the object.")
  }
  coords <- coords[!duplicated(coords$cell), , drop = FALSE]
  sample_col <- if ("orig.ident" %in% colnames(object@meta.data)) "orig.ident" else NULL
  coords$sample <- if (is.null(sample_col)) coords$image else as.character(object@meta.data[coords$cell, sample_col])
  coords$sample[is.na(coords$sample)] <- coords$image[is.na(coords$sample)]
  rownames(coords) <- coords$cell
  coords
}

# ---------------------------------------------------------------------------
# Neighbours
# ---------------------------------------------------------------------------

# k nearest spatial neighbours within each sample. Returns a list with the
# neighbour index matrix (rows follow coords) and the distances in microns.
vst_sp_knn <- function(coords, k = 6) {
  k <- max(1L, as.integer(k))
  n <- nrow(coords)
  idx <- matrix(NA_integer_, n, k)
  dst <- matrix(NA_real_, n, k)
  for (s in unique(coords$sample)) {
    rows <- which(coords$sample == s)
    if (length(rows) < 2) next
    kk <- min(k, length(rows) - 1L)
    nn <- RANN::nn2(as.matrix(coords[rows, c("x_um", "y_um")]), k = kk + 1L)
    idx[rows, seq_len(kk)] <- matrix(rows[nn$nn.idx[, -1, drop = FALSE]], ncol = kk)
    dst[rows, seq_len(kk)] <- nn$nn.dists[, -1, drop = FALSE]
  }
  list(idx = idx, dist = dst)
}

# Stagger samples far apart so neighbourhoods never cross samples.
vst_sp_staggered <- function(coords) {
  xy <- as.matrix(coords[, c("x_um", "y_um")])
  offset <- 0
  for (s in unique(coords$sample)) {
    rows <- coords$sample == s
    xy[rows, 1] <- xy[rows, 1] - min(xy[rows, 1]) + offset
    offset <- max(xy[rows, 1]) + 1e6
  }
  colnames(xy) <- c("sdimx", "sdimy")
  xy
}

# Row-standardised sparse spatial weight matrix from a knn result.
vst_sp_weights <- function(knn) {
  n <- nrow(knn$idx)
  i <- rep(seq_len(n), ncol(knn$idx))
  j <- as.vector(knn$idx)
  keep <- !is.na(j)
  W <- Matrix::sparseMatrix(i = i[keep], j = j[keep], x = 1, dims = c(n, n))
  W <- (W + Matrix::t(W)) > 0
  W <- methods::as(W * 1, "CsparseMatrix")
  rs <- Matrix::rowSums(W)
  rs[rs == 0] <- 1
  Matrix::Diagonal(x = 1 / rs) %*% W
}

# ---------------------------------------------------------------------------
# Expression access
# ---------------------------------------------------------------------------

# Matrix of one layer (joins split v5 layers). 'cells' and 'features' limit
# the columns/rows before the layers are joined, which keeps memory low on
# Visium HD data.
vst_sp_layer <- function(object, assay, layer = "counts", cells = NULL, features = NULL) {
  a <- object[[assay]]
  m <- NULL
  if (inherits(a, "Assay5")) {
    found <- SeuratObject::Layers(a, search = layer)
    if (length(found) > 1) {
      # layers split per sample (counts.1, counts.2, ...): join the sparse
      # matrices on the assay's genes in a single pass (JoinLayers or cbind
      # make several full copies, which runs out of memory on large data)
      genes <- rownames(a)
      if (!is.null(features)) genes <- genes[genes %in% features]
      i_list <- x_list <- p_list <- cn_list <- vector("list", length(found))
      offset <- 0
      for (k in seq_along(found)) {
        x <- SeuratObject::LayerData(a, layer = found[k])
        if (!is.null(cells)) {
          sel <- colnames(x) %in% cells
          if (!all(sel)) x <- x[, sel, drop = FALSE]
        }
        if (!is.null(features)) x <- x[rownames(x) %in% features, , drop = FALSE]
        if (!ncol(x)) next
        if (!inherits(x, "dgCMatrix")) x <- methods::as(x, "dgCMatrix")
        idx <- match(rownames(x), genes)
        if (anyNA(idx) && is.null(features)) {
          genes <- c(genes, rownames(x)[is.na(idx)])
          idx <- match(rownames(x), genes)
        }
        if (is.unsorted(idx)) {
          o <- order(idx)
          x <- x[o, , drop = FALSE]
          idx <- idx[o]
        }
        i_list[[k]] <- idx[x@i + 1L] - 1L
        x_list[[k]] <- x@x
        p_list[[k]] <- x@p[-1] + offset
        offset <- offset + length(x@x)
        cn_list[[k]] <- colnames(x)
        rm(x)
      }
      cn <- unlist(cn_list, use.names = FALSE)
      if (!length(cn)) return(NULL)
      m <- methods::new("dgCMatrix", i = as.integer(unlist(i_list, use.names = FALSE)),
                        x = as.numeric(unlist(x_list, use.names = FALSE)),
                        p = c(0L, as.integer(unlist(p_list, use.names = FALSE))),
                        Dim = c(length(genes), length(cn)), Dimnames = list(genes, cn))
      rm(i_list, x_list, p_list)
    } else if (length(found)) {
      m <- SeuratObject::LayerData(a, layer = found[1])
    }
  } else {
    m <- tryCatch(Seurat::GetAssayData(object, assay = assay, layer = layer), error = function(e) NULL)
    if (is.null(m)) m <- tryCatch(Seurat::GetAssayData(object, assay = assay, slot = layer), error = function(e) NULL)
  }
  if (is.null(m) || !length(m)) return(NULL)
  if (!is.null(features)) {
    fk <- rownames(m) %in% features
    if (!all(fk)) m <- m[fk, , drop = FALSE]
  }
  keep <- intersect(if (is.null(cells)) colnames(object) else cells, colnames(m))
  if (!identical(keep, colnames(m))) m <- m[, keep, drop = FALSE]
  if (!inherits(m, "dgCMatrix")) m <- methods::as(m, "dgCMatrix")
  m
}

# Assay holding raw counts ("Spatial" for Visium, "RNA" for older objects).
vst_sp_counts_assay <- function(object) {
  assays <- Seurat::Assays(object)
  for (a in c("Spatial", "RNA")) if (a %in% assays) return(a)
  setdiff(assays, c("SCT", "integrated", "sketch", "BANKSY"))[1] %||% Seurat::DefaultAssay(object)
}

vst_sp_counts <- function(object, cells = NULL, features = NULL) {
  a <- vst_sp_counts_assay(object)
  m <- vst_sp_layer(object, a, "counts", cells = cells, features = features)
  if (is.null(m)) stop("No raw counts found in assay '", a, "'.")
  m
}

# Log-normalised expression (genes x cells). Uses SCT data when present,
# otherwise the counts assay 'data' layer, otherwise log-normalises counts.
vst_sp_lognorm <- function(object, cells = NULL, features = NULL) {
  assays <- Seurat::Assays(object)
  m <- NULL
  if ("SCT" %in% assays) m <- vst_sp_layer(object, "SCT", "data", cells = cells, features = features)
  if (is.null(m)) {
    a <- vst_sp_counts_assay(object)
    m <- vst_sp_layer(object, a, "data", cells = cells, features = features)
    cnt <- NULL
    if (!is.null(m)) {
      # an un-normalised 'data' layer holds integer counts; normalise instead
      probe <- m@x[seq_len(min(5000, length(m@x)))]
      if (!length(probe) || all(probe == round(probe))) m <- NULL
    }
    if (is.null(m)) {
      if (is.null(cnt)) cnt <- vst_sp_counts(object, cells = cells, features = features)
      lib_col <- paste0("nCount_", a)
      lib <- if (!is.null(features) && lib_col %in% colnames(object@meta.data)) {
        object@meta.data[colnames(cnt), lib_col]
      } else if (!is.null(features)) {
        Matrix::colSums(vst_sp_counts(object, cells = colnames(cnt)))
      } else {
        Matrix::colSums(cnt)
      }
      lib[lib == 0] <- 1
      m <- cnt %*% Matrix::Diagonal(x = 1e4 / lib)
      m@x <- log1p(m@x)
      colnames(m) <- colnames(cnt)
      m <- methods::as(m, "dgCMatrix")
    }
  }
  m
}

# Marker genes from a log-normalised matrix (genes x cells) - same output
# columns as Seurat::FindMarkers / FindAllMarkers, computed on sparse data
# without building a Seurat object. Wilcoxon rank-sum test via presto when it
# is installed (as Seurat itself does), otherwise a built-in version.
#   ident_1 = NULL       : every group against all other spots/bins
#   ident_1, ident_2=NULL: ident_1 against all other spots/bins
#   ident_1, ident_2     : ident_1 against ident_2
vst_sp_markers <- function(expr, groups, ident_1 = NULL, ident_2 = NULL, only_pos = FALSE,
                           min_pct = 0.1, logfc = 0.25, max_cells = 5000, seed = 1) {
  groups <- groups[colnames(expr)]
  keep <- !is.na(groups)
  if (!is.null(ident_1) && !is.null(ident_2)) keep <- keep & groups %in% c(ident_1, ident_2)
  lab <- as.character(groups[keep])
  names(lab) <- colnames(expr)[keep]
  if (!is.null(ident_1) && is.null(ident_2)) lab[lab != ident_1] <- ".rest"
  # cap the spots/bins per group so large Visium HD data stays fast
  cells <- vst_sp_cap_cells(lab, per_group = max_cells, seed = seed)
  cells <- colnames(expr)[colnames(expr) %in% cells]
  lab <- lab[cells]
  X <- if (length(cells) == ncol(expr)) expr else expr[, cells, drop = FALSE]
  if (!inherits(X, "dgCMatrix")) X <- methods::as(X, "dgCMatrix")
  lv <- unique(lab)
  targets <- if (is.null(ident_1)) lv else ident_1
  if (length(lv) < 2) stop("Marker tests need at least two groups of spots/bins.")
  n <- as.vector(table(factor(lab, levels = lv)))
  G <- Matrix::sparseMatrix(i = seq_along(lab), j = match(lab, lv), x = 1, dims = c(length(lab), length(lv)))
  B <- X
  B@x <- rep(1, length(B@x))
  det <- as.matrix(B %*% G)
  rm(B)
  E <- X
  E@x <- expm1(E@x)
  esum <- as.matrix(E %*% G)
  rm(E)
  colnames(det) <- colnames(esum) <- lv
  det_all <- rowSums(det)
  esum_all <- rowSums(esum)
  use_presto <- requireNamespace("presto", quietly = TRUE)
  auc <- NULL
  if (use_presto) {
    auc <- tryCatch(presto::wilcoxauc(X, lab, verbose = FALSE), error = function(e) NULL)
    if (is.null(auc)) use_presto <- FALSE
  }
  out <- lapply(targets, function(t) {
    j <- match(t, lv)
    n1 <- n[j]
    n2 <- sum(n) - n1
    pct1 <- det[, j] / n1
    pct2 <- (det_all - det[, j]) / n2
    fc <- log2(esum[, j] / n1 + 1) - log2((esum_all - esum[, j]) / n2 + 1)
    ok <- pmax(pct1, pct2) >= min_pct & (if (isTRUE(only_pos)) fc >= logfc else abs(fc) >= logfc)
    genes <- rownames(X)[ok]
    if (!length(genes)) return(NULL)
    if (use_presto) {
      a <- auc[auc$group == t, , drop = FALSE]
      p <- a$pval[match(genes, a$feature)]
    } else {
      p <- vst_sp_wilcox(X[genes, , drop = FALSE], lab == t)
    }
    data.frame(p_val = p, avg_log2FC = round(fc[ok], 4), pct.1 = round(pct1[ok], 3), pct.2 = round(pct2[ok], 3),
               p_val_adj = pmin(1, p * nrow(X)), cluster = t, gene = genes, stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out)
  if (is.null(res) || !nrow(res)) {
    return(data.frame(p_val = numeric(), avg_log2FC = numeric(), pct.1 = numeric(), pct.2 = numeric(),
                      p_val_adj = numeric(), cluster = character(), gene = character()))
  }
  res <- res[order(match(res$cluster, targets), res$p_val, -abs(res$avg_log2FC)), , drop = FALSE]
  rownames(res) <- NULL
  res
}

# Wilcoxon rank-sum p-values (normal approximation with continuity and tie
# correction), genes in rows; 'in_group' is a logical vector over the columns.
vst_sp_wilcox <- function(X, in_group) {
  n1 <- sum(in_group)
  n2 <- sum(!in_group)
  nn <- n1 + n2
  p <- numeric(nrow(X))
  row_ranks <- if (requireNamespace("matrixStats", quietly = TRUE)) {
    function(M) matrixStats::rowRanks(M, ties.method = "average")
  } else {
    function(M) t(apply(M, 1, rank))
  }
  for (ch in split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / 200))) {
    M <- as.matrix(X[ch, , drop = FALSE])
    R <- row_ranks(M)
    U <- rowSums(R[, in_group, drop = FALSE]) - n1 * (n1 + 1) / 2
    ties <- apply(M, 1, function(v) { t <- tabulate(match(v, unique(v))); sum(t^3 - t) })
    sigma <- sqrt(n1 * n2 / 12 * ((nn + 1) - ties / (nn * (nn - 1))))
    d <- U - n1 * n2 / 2
    z <- (d - sign(d) * 0.5) / pmax(sigma, 1e-12)
    p[ch] <- 2 * stats::pnorm(-abs(z))
  }
  p
}

# Dot plot of genes by group (colour: scaled mean expression, size: % of
# spots/bins expressing), drawn from the sparse matrix.
vst_sp_dotplot <- function(expr, groups, genes, title = NULL, group_label = "Group", max_cells = 5000) {
  genes <- intersect(genes, rownames(expr))
  if (!length(genes)) return(vst_sp_message_plot("No genes to plot."))
  groups <- groups[colnames(expr)]
  keep <- !is.na(groups)
  lab <- as.character(groups[keep])
  names(lab) <- colnames(expr)[keep]
  cells <- vst_sp_cap_cells(lab, per_group = max_cells)
  X <- expr[genes, cells, drop = FALSE]
  lab <- lab[cells]
  lv <- if (is.factor(groups)) intersect(levels(groups), unique(lab)) else sort(unique(lab))
  G <- Matrix::sparseMatrix(i = seq_along(lab), j = match(lab, lv), x = 1, dims = c(length(lab), length(lv)))
  n <- as.vector(table(factor(lab, levels = lv)))
  E <- X
  E@x <- expm1(E@x)
  avg <- log1p(as.matrix(E %*% G) / rep(n, each = length(genes)))
  B <- X
  B@x <- rep(1, length(B@x))
  pct <- 100 * as.matrix(B %*% G) / rep(n, each = length(genes))
  z <- t(scale(t(avg)))
  z[!is.finite(z)] <- 0
  z <- pmin(pmax(z, -2.5), 2.5)
  long <- data.frame(gene = factor(rep(genes, length(lv)), levels = genes),
                     group = factor(rep(lv, each = length(genes)), levels = rev(lv)),
                     z = as.vector(z), pct = as.vector(pct))
  ggplot2::ggplot(long, ggplot2::aes(x = gene, y = group)) +
    ggplot2::geom_point(ggplot2::aes(size = pct, colour = z)) +
    ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "grey90", high = "#b2182b", midpoint = 0, name = "Scaled\naverage") +
    ggplot2::scale_size_continuous(range = c(0.3, 6), name = "% expressing") +
    ggplot2::labs(x = NULL, y = group_label, title = title) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8))
}

# Up to 'per_group' cells of each group (keeps marker tests fast on Visium HD).
vst_sp_cap_cells <- function(groups, per_group = 2000, seed = 11) {
  set.seed(seed)
  unlist(lapply(split(names(groups), groups), function(cc) if (length(cc) > per_group) sample(cc, per_group) else cc), use.names = FALSE)
}

# Most variable genes of a log-normalised matrix (simple mean-variance ranking).
vst_sp_top_variable <- function(expr, n = 2000, min_cells = 10) {
  # per-gene detection, mean and mean square without copying the matrix
  detected <- tabulate(expr@i + 1L, nbins = nrow(expr))
  sums <- numeric(nrow(expr)); sq_sums <- numeric(nrow(expr))
  for (ch in split(seq_len(ncol(expr)), ceiling(seq_len(ncol(expr)) / 5000))) {
    blk <- expr[, ch, drop = FALSE]
    sums <- sums + Matrix::rowSums(blk)
    blk@x <- blk@x^2
    sq_sums <- sq_sums + Matrix::rowSums(blk)
  }
  ok_genes <- detected >= min_cells
  if (!any(ok_genes)) stop("No genes are detected in enough spots/bins.")
  mu <- (sums / ncol(expr))[ok_genes]
  sq <- (sq_sums / ncol(expr))[ok_genes]
  expr_names <- rownames(expr)[ok_genes]
  v <- pmax(sq - mu^2, 0)
  # residual of log variance vs log mean (loess-free, robust)
  ok <- mu > 0 & v > 0
  score <- rep(-Inf, length(mu))
  if (sum(ok) > 10) {
    fit <- stats::lm(log(v[ok]) ~ poly(log(mu[ok]), 2))
    score[ok] <- stats::residuals(fit)
  }
  names(score) <- expr_names
  head(names(sort(score, decreasing = TRUE)), min(n, sum(is.finite(score))))
}

# ---------------------------------------------------------------------------
# Groups
# ---------------------------------------------------------------------------

vst_sp_group_labels <- c(
  seurat_clusters = "Seurat clusters",
  predicted = "Cell type labels",
  spatial_domain = "Spatial domains",
  deconv_first_type = "Dominant deconvolved cell type",
  niche = "Niches",
  region = "Regions"
)

# Name of the metadata column for a group choice. 'predicted' uses the
# annotation column chosen on the Cell Type Prediction page.
vst_sp_group_column <- function(object, groupby, annotation_field = NULL) {
  col <- if (identical(groupby, "predicted")) (annotation_field %||% "seurat_clusters") else groupby
  if (!col %in% colnames(object@meta.data)) {
    hint <- switch(groupby,
      spatial_domain = "Run the Spatial Domains page first.",
      deconv_first_type = "Run the Cell Type Deconvolution page first.",
      niche = "Run the Niche and Neighborhood page first.",
      region = "Define regions on the Region and Boundary Analysis page first.",
      "Complete the Cell Type Prediction step first."
    )
    stop("The grouping '", vst_sp_group_labels[[groupby]] %||% groupby, "' is not available yet. ", hint)
  }
  col
}

vst_sp_group_values <- function(object, groupby, annotation_field = NULL) {
  col <- vst_sp_group_column(object, groupby, annotation_field)
  v <- as.character(object@meta.data[[col]])
  v[is.na(v) | !nzchar(v)] <- "NA"
  stats::setNames(v, colnames(object))
}

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

vst_sp_message_plot <- function(text) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = paste(strwrap(text, 70), collapse = "\n"), size = 5) +
    ggplot2::theme_void()
}

vst_sp_point_size <- function(n) {
  max(0.05, min(2.8, 120 / sqrt(max(n, 1))))
}

vst_sp_has_visium_images <- function(object) {
  length(object@images) > 0 && all(vapply(object@images, function(i) inherits(i, c("VisiumV1", "VisiumV2")), logical(1)))
}

vst_sp_palette <- function(n) {
  base <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
            "#bcbd22", "#17becf", "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94",
            "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5")
  if (n <= length(base)) base[seq_len(n)] else grDevices::colorRampPalette(base)(n)
}

# Map of a metadata column or a numeric vector on the tissue, one panel per sample.
#   values: named vector (names = cells) or a metadata column name
vst_sp_map <- function(object, values, title = NULL, discrete = NULL, coords = NULL,
                       use_seurat = TRUE, max_points = 150000, legend_title = NULL,
                       palette = NULL, limits = NULL) {
  if (is.character(values) && length(values) == 1 && values %in% colnames(object@meta.data)) {
    col_name <- values
    values <- stats::setNames(object@meta.data[[values]], colnames(object))
  } else {
    col_name <- NULL
  }
  if (is.null(discrete)) discrete <- !is.numeric(values)
  legend_title <- legend_title %||% (col_name %||% "value")
  # Visium HD bins and segmented cells are far smaller than standard spots:
  # draw them as tiles of their real size over the tissue image
  if (isTRUE(use_seurat) && vst_sp_is_hd(object)) {
    p <- tryCatch(vst_sp_tile_map(object, values, discrete = discrete, coords = coords, legend_title = legend_title,
                                  palette = palette, limits = limits, title = title),
                  error = function(e) { message("Tile map failed (", conditionMessage(e), "); using points."); NULL })
    if (!is.null(p)) return(p)
  }
  # Seurat's spatial plots show the tissue image; use them for Visium data of moderate size
  if (isTRUE(use_seurat) && vst_sp_has_visium_images(object) && ncol(object) <= max_points) {
    v <- values[colnames(object)]
    # Seurat's spatial plots fail when some spots have no value: plot the others
    has_value <- !is.na(v)
    obj2 <- tryCatch(vst_sp_plot_object(object, cells = colnames(object)[has_value]), error = function(e) NULL)
    if (is.null(obj2)) {
      obj2 <- object
      if (!all(has_value) && any(has_value)) obj2 <- subset(obj2, cells = colnames(obj2)[has_value])
    }
    obj2@meta.data$.vst_value <- if (discrete) factor(values[colnames(obj2)]) else as.numeric(values[colnames(obj2)])
    n_img <- length(SeuratObject::Images(obj2))
    img_cols <- if (n_img <= 3) n_img else min(3, ceiling(sqrt(n_img)))
    # Visium HD bins: square markers the size of a bin tile the tissue (newer
    # Seurat); standard 55 um spots keep Seurat's default circles
    marker_args <- list()
    bins <- suppressWarnings(as.numeric(obj2@meta.data$bin_size_um))
    if (length(bins) && any(is.finite(bins))) {
      fa <- names(formals(Seurat::SpatialPlot))
      if ("shape" %in% fa) marker_args$shape <- 22
      marker_args$pt.size.factor <- 1.15
    }
    p <- tryCatch(suppressMessages({
      if (discrete) {
        lv <- levels(obj2@meta.data$.vst_value)
        cols <- palette %||% stats::setNames(vst_sp_palette(length(lv)), lv)
        # same legend (all levels) on every image so one shared legend is shown
        pp <- do.call(Seurat::SpatialDimPlot, c(list(obj2, group.by = ".vst_value", cols = cols, stroke = NA, ncol = img_cols), marker_args)) &
          ggplot2::scale_fill_manual(values = cols, limits = lv, drop = FALSE, name = legend_title) &
          ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(size = 4)))
        if (n_img > 1) pp <- pp + patchwork::plot_layout(guides = "collect")
        pp
      } else {
        lims <- limits %||% range(obj2@meta.data$.vst_value, na.rm = TRUE)
        pp <- do.call(Seurat::SpatialFeaturePlot, c(list(obj2, features = ".vst_value", stroke = NA, ncol = img_cols), marker_args)) &
          ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, limits = lims, name = legend_title)
        if (n_img > 1) pp <- pp + patchwork::plot_layout(guides = "collect")
        pp
      }
    }), error = function(e) NULL)
    if (!is.null(p)) {
      if (!is.null(title)) p <- p + patchwork::plot_annotation(title = title)
      return(p)
    }
  }
  coords <- coords %||% vst_sp_coords(object)
  df <- coords
  df$value <- values[df$cell]
  df <- df[!is.na(df$value) | discrete, , drop = FALSE]
  if (nrow(df) > 400000) df <- df[sample.int(nrow(df), 400000), , drop = FALSE]
  if (discrete) df$value <- factor(df$value)
  pt <- vst_sp_point_size(nrow(df) / max(1, length(unique(df$sample))))
  lv <- if (discrete) levels(df$value) else NULL
  pal <- if (discrete) (palette %||% stats::setNames(vst_sp_palette(length(lv)), lv)) else NULL
  lims <- if (discrete) NULL else (limits %||% range(df$value, na.rm = TRUE))
  # one panel per sample, each with its own coordinate range and a fixed aspect ratio
  panels <- lapply(split(df, df$sample), function(d) {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = x_um, y = y_um, colour = value)) +
      ggplot2::geom_point(size = pt, shape = 16) +
      ggplot2::scale_y_reverse() +
      ggplot2::coord_fixed() +
      ggplot2::labs(x = "x (\u00b5m)", y = "y (\u00b5m)", colour = legend_title, subtitle = d$sample[1]) +
      ggplot2::theme_bw() +
      ggplot2::theme(panel.grid = ggplot2::element_blank())
    if (discrete) {
      p + ggplot2::scale_colour_manual(values = pal, limits = lv, drop = FALSE) +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 4)))
    } else {
      p + ggplot2::scale_colour_viridis_c(option = "magma", direction = -1, limits = lims)
    }
  })
  out <- patchwork::wrap_plots(panels, ncol = min(3, length(panels))) + patchwork::plot_layout(guides = "collect")
  if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
  out
}

# TRUE for Visium HD bins or Visium HD cell segmentation data.
vst_sp_is_hd <- function(object) {
  md <- object@meta.data
  if ("bin_size_um" %in% colnames(md) && any(is.finite(suppressWarnings(as.numeric(md$bin_size_um))))) return(TRUE)
  if (!is.null(object@misc$visium_hd_segmentation)) return(TRUE)
  "spatial_source_mode" %in% colnames(md) && any(grepl("seg", md$spatial_source_mode, ignore.case = TRUE))
}

# Map for Visium HD: one tile per bin/cell (tile = bin size, or the median
# spacing of segmented cells) on the lightened tissue image, one panel per
# sample. Works with every Seurat version (no SpatialPlot marker scaling).
vst_sp_tile_map <- function(object, values, discrete, coords = NULL, legend_title = "value",
                            palette = NULL, limits = NULL, title = NULL) {
  coords <- coords %||% vst_sp_coords(object)
  df <- coords
  df$value <- values[df$cell]
  if (!discrete) df <- df[!is.na(df$value), , drop = FALSE]
  if (!nrow(df)) stop("No values to plot.")
  if (nrow(df) > 600000) {
    set.seed(2)
    df <- df[sample.int(nrow(df), 600000), , drop = FALSE]
  }
  if (discrete) {
    df$value <- factor(df$value)
    lv <- levels(df$value)
    pal <- palette %||% stats::setNames(vst_sp_palette(length(lv)), lv)
  } else {
    lims <- limits %||% range(df$value, na.rm = TRUE)
  }
  md <- object@meta.data
  panels <- lapply(split(df, df$sample), function(d) {
    tile <- NA_real_
    if ("bin_size_um" %in% colnames(md)) tile <- stats::median(suppressWarnings(as.numeric(md[d$cell, "bin_size_um"])), na.rm = TRUE)
    if (!is.finite(tile)) {
      nn <- RANN::nn2(as.matrix(d[, c("x_um", "y_um")]), k = 2)$nn.dists[, 2]
      tile <- stats::median(nn[nn > 0], na.rm = TRUE)
    }
    if (!is.finite(tile) || tile <= 0) tile <- 8
    # robust extent (a few stray bins far from the tissue do not shrink the view)
    pad <- 3 * tile
    xr <- stats::quantile(d$x_um, c(0.001, 0.999), names = FALSE) + c(-pad, pad)
    yr <- stats::quantile(d$y_um, c(0.001, 0.999), names = FALSE) + c(-pad, pad)
    p <- ggplot2::ggplot()
    img_name <- d$image[1]
    im <- object@images[[img_name]]
    arr <- tryCatch(im@image, error = function(e) NULL)
    sf <- tryCatch(Seurat::ScaleFactors(im), error = function(e) NULL)
    upu <- vst_sp_um_per_unit(object, img_name, d$cell)
    lowres <- suppressWarnings(as.numeric(sf$lowres %||% NA))
    if (!is.null(arr) && length(dim(arr)) == 3 && is.finite(lowres) && lowres > 0) {
      f <- upu / lowres
      light <- arr[, , seq_len(min(3, dim(arr)[3])), drop = FALSE] * 0.55 + 0.45
      p <- p + ggplot2::annotation_raster(light, xmin = 0, xmax = dim(arr)[2] * f, ymin = -dim(arr)[1] * f, ymax = 0)
    }
    p <- p + ggplot2::geom_tile(data = d, ggplot2::aes(x = x_um, y = -y_um, fill = value), width = tile, height = tile) +
      ggplot2::coord_fixed(xlim = xr, ylim = -rev(yr), expand = FALSE) +
      ggplot2::scale_y_continuous(labels = function(v) format(-v, trim = TRUE)) +
      ggplot2::labs(x = "x (\u00b5m)", y = "y (\u00b5m)", fill = legend_title, subtitle = d$sample[1]) +
      ggplot2::theme_minimal() +
      ggplot2::theme(panel.grid = ggplot2::element_blank())
    if (discrete) {
      p + ggplot2::scale_fill_manual(values = pal, limits = lv, drop = FALSE) +
        ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(colour = NA)))
    } else {
      p + ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, limits = lims, oob = scales::squish)
    }
  })
  out <- patchwork::wrap_plots(panels, ncol = min(2, length(panels))) + patchwork::plot_layout(guides = "collect")
  if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
  out
}

# Slim copy for plotting: tissue images and metadata only, with a one-gene
# placeholder assay, so maps never copy the expression layers of the object.
vst_sp_plot_object <- function(object, cells = colnames(object)) {
  cells <- intersect(colnames(object), cells)
  if (!length(cells)) stop("No spots/bins to plot.")
  dummy <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, 1L), x = c(1, 1), dims = c(2L, length(cells)),
                                dimnames = list(c("vst-placeholder-1", "vst-placeholder-2"), cells))
  o <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = dummy, assay = "VSTPLOT",
                                                         meta.data = object@meta.data[cells, , drop = FALSE]))
  for (nm in SeuratObject::Images(object)) {
    im <- object@images[[nm]]
    ic <- intersect(SeuratObject::Cells(im), cells)
    if (!length(ic)) next
    if (length(ic) < length(SeuratObject::Cells(im))) im <- subset(im, cells = ic)
    SeuratObject::DefaultAssay(im) <- "VSTPLOT"
    o@images[[nm]] <- im
  }
  if (!length(o@images)) stop("No tissue image covers these spots/bins.")
  o
}

# Several continuous maps (e.g. top genes / activities) combined with patchwork.
vst_sp_feature_maps <- function(object, value_matrix, ncol = 3, coords = NULL, use_seurat = TRUE) {
  # value_matrix: cells x features (dense), rownames = cells
  plots <- lapply(colnames(value_matrix), function(f) {
    vals <- stats::setNames(value_matrix[, f], rownames(value_matrix))
    vst_sp_map(object, vals, title = f, discrete = FALSE, coords = coords, legend_title = f, use_seurat = use_seurat)
  })
  patchwork::wrap_plots(plots, ncol = min(ncol, length(plots)))
}

# Random subset of cells per sample (keeps every sample represented).
vst_sp_subsample <- function(coords, max_per_sample = 50000, seed = 1) {
  if (is.null(max_per_sample) || !is.finite(max_per_sample) || max_per_sample <= 0) return(coords$cell)
  set.seed(seed)
  unlist(lapply(split(coords$cell, coords$sample), function(cells) {
    if (length(cells) > max_per_sample) sample(cells, max_per_sample) else cells
  }), use.names = FALSE)
}
