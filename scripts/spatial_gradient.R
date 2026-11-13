# =============================================================================
# scripts/spatial_gradient.R  (VisiumFlow) - Spatial Gradients
# Distance of every spot/bin to the nearest spot of a chosen region (clusters,
# cell types, domains, niches or regions) within its own sample, then a
# Spearman trend test of each gene against distance - the idea behind SPATA2
# spatial annotation screening. Stored as metadata 'distance_to_region' (um).
# =============================================================================
source_app_script("scripts/spatial_utils.R")

datainput_sp_gradient <- function(index_object, index_annotation_field = NULL, index_groupby = "seurat_clusters",
                                  index_anchor = NULL, index_maxdist = 500, index_bins = 10,
                                  index_ngenes = 2000, index_top = 6) {
  obj <- index_object
  maxdist <- max(10, as.numeric(index_maxdist %||% 500))
  nbins <- max(3, as.integer(index_bins %||% 10))
  ngenes <- max(50, as.integer(index_ngenes %||% 2000))
  top_n <- max(1, as.integer(index_top %||% 6))
  anchors <- as.character(index_anchor %||% character())
  groups <- vst_sp_group_values(obj, index_groupby, index_annotation_field)
  # "Group(s) that form the region" is filled in after the page or "Region
  # defined by" changes; a run started before that (no group yet, or the
  # groups of the previous grouping) uses the first group the list shows
  # instead of failing
  if (!any(groups %in% anchors)) {
    lv <- if (is.factor(groups)) levels(droplevels(groups)) else sort(unique(as.character(groups)))
    lv <- lv[!is.na(lv) & nzchar(lv)]
    if (!length(lv)) stop("The chosen grouping has no groups in this data.")
    message("The region was not chosen (or its groups are not in '", index_groupby, "'); the region is group '", lv[1],
            "'. Choose the group(s) in 'Group(s) that form the region' and run again for another region.")
    anchors <- lv[1]
  }

  coords <- vst_sp_coords(obj)
  dist <- stats::setNames(rep(NA_real_, nrow(coords)), coords$cell)
  for (s in unique(coords$sample)) {
    sc <- coords[coords$sample == s, , drop = FALSE]
    in_region <- groups[sc$cell] %in% anchors
    if (!any(in_region)) {
      message("Sample ", s, " has no spots of the chosen region; skipped.")
      next
    }
    dist[sc$cell[in_region]] <- 0
    if (any(!in_region)) {
      nn <- RANN::nn2(as.matrix(sc[in_region, c("x_um", "y_um")]), as.matrix(sc[!in_region, c("x_um", "y_um")]), k = 1)
      dist[sc$cell[!in_region]] <- nn$nn.dists[, 1]
    }
  }
  obj$distance_to_region <- dist[colnames(obj)]
  outside <- names(dist)[is.finite(dist) & dist > 0 & dist <= maxdist]
  if (length(outside) < 30) stop("Fewer than 30 spots/bins lie within ", maxdist, " \u00b5m of the region. Increase the maximum distance.")
  message(length(outside), " spots/bins lie within ", maxdist, " \u00b5m outside the region.")

  set.seed(5)
  test_cells <- if (length(outside) > 50000) sample(outside, 50000) else outside
  expr <- vst_sp_lognorm(obj)
  genes <- vst_sp_top_variable(expr[, test_cells, drop = FALSE], n = ngenes, min_cells = max(5, floor(length(test_cells) * 0.01)))
  d_rank <- rank(dist[test_cells])
  n <- length(test_cells)
  r <- numeric(length(genes))
  for (ch in split(seq_along(genes), ceiling(seq_along(genes) / 200))) {
    X <- as.matrix(expr[genes[ch], test_cells, drop = FALSE])
    R <- t(apply(X, 1, rank))
    r[ch] <- as.vector(stats::cor(t(R), d_rank))
  }
  r[!is.finite(r)] <- 0
  t_stat <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12))
  p <- 2 * stats::pt(-abs(t_stat), df = n - 2)

  # mean expression per distance bin (bin 0 = inside the region)
  breaks <- seq(0, maxdist, length.out = nbins + 1)
  in_cells <- names(dist)[is.finite(dist) & dist == 0]
  set.seed(6)
  if (length(in_cells) > 20000) in_cells <- sample(in_cells, 20000)
  bin_cells <- c(in_cells, test_cells)
  bin <- ifelse(dist[bin_cells] == 0, "Region", as.character(cut(dist[bin_cells], breaks, include.lowest = TRUE, labels = FALSE)))
  bin_levels <- c("Region", as.character(seq_len(nbins)))
  mid <- c(0, (breaks[-1] + breaks[-length(breaks)]) / 2)
  names(mid) <- bin_levels
  binned <- function(gs) {
    X <- as.matrix(expr[gs, bin_cells, drop = FALSE])
    m <- t(rowsum(t(X), bin)) / rep(as.vector(table(bin)[colnames(t(rowsum(t(X), bin)))]), each = length(gs))
    m[, intersect(bin_levels, colnames(m)), drop = FALSE]
  }
  bm <- binned(genes)
  # Visium spots are ~100 um apart, so the narrowest bins can be empty: use
  # the nearest and farthest bins that contain spots
  outer_bins <- setdiff(colnames(bm), "Region")
  col_or_na <- function(b) if (length(b) && !is.na(b)) round(bm[, b], 4) else rep(NA_real_, nrow(bm))
  res <- data.frame(gene = genes, spearman_r = round(r, 4), pval = p, padj = stats::p.adjust(p, "BH"),
                    direction = ifelse(r > 0, "Increases away from region", "Decreases away from region"),
                    mean_in_region = col_or_na(intersect("Region", colnames(bm))[1]),
                    mean_nearest_bin = col_or_na(outer_bins[1]),
                    mean_farthest_bin = col_or_na(tail(outer_bins, 1)), stringsAsFactors = FALSE)
  res <- res[order(-abs(res$spearman_r)), , drop = FALSE]
  rownames(res) <- NULL
  up <- head(res$gene[res$spearman_r > 0], top_n)
  down <- head(res$gene[res$spearman_r < 0], top_n)
  message(sum(res$padj < 0.05), " genes with a significant trend (FDR < 0.05).")

  dvals <- obj$distance_to_region
  dvals[!is.finite(dvals) | dvals > maxdist] <- NA
  plot1 <- vst_sp_map(obj, stats::setNames(dvals, colnames(obj)), legend_title = "Distance (\u00b5m)", discrete = FALSE,
                      coords = coords, title = paste("Distance from", paste(anchors, collapse = ", ")))

  sel <- c(up, down)
  if (length(sel)) {
    m <- binned(sel)
    z <- t(scale(t(m)))
    z[!is.finite(z)] <- 0
    long <- data.frame(gene = rep(rownames(z), ncol(z)), bin = rep(colnames(z), each = nrow(z)), z = as.vector(z))
    long$distance <- mid[long$bin]
    long$direction <- ifelse(long$gene %in% up, "Increases away from region", "Decreases away from region")
    plot2 <- ggplot2::ggplot(long, ggplot2::aes(x = distance, y = z, colour = gene)) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_point(size = 1.5) +
      ggplot2::facet_wrap(~direction) +
      ggplot2::labs(x = "Distance from region (\u00b5m; 0 = inside)", y = "Scaled mean expression", colour = "Gene",
                    title = "Top genes along the distance from the region") +
      ggplot2::theme_bw()
    long$bin <- factor(long$bin, levels = bin_levels)
    long$gene <- factor(long$gene, levels = rev(sel))
    plot3 <- ggplot2::ggplot(long, ggplot2::aes(x = bin, y = gene, fill = z)) +
      ggplot2::geom_tile(colour = "white") +
      ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "Scaled\nmean") +
      ggplot2::scale_x_discrete(labels = function(b) vapply(b, function(x) {
        if (identical(x, "Region")) return("Region")
        i <- as.integer(x)
        paste0(round(breaks[i]), "-", round(breaks[i + 1]))
      }, character(1))) +
      ggplot2::labs(x = "Distance bin (\u00b5m)", y = NULL, title = "Expression across distance bins") +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  } else {
    plot2 <- plot3 <- vst_sp_message_plot("No gene showed a trend with distance.")
  }
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = res, object = obj,
       labels = data.frame(cell = colnames(obj), distance_to_region = obj$distance_to_region))
}
