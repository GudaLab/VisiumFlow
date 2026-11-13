# =============================================================================
# scripts/spatial_region.R  (VisiumFlow) - Region and Boundary Analysis
# Regions come from (a) lasso selections on an interactive plot or (b) the
# interface between two groups (spots of group A within a distance of group B,
# like Battlefield/SpNeigh boundary detection). Regions are compared with
# Seurat FindMarkers (Wilcoxon). Regions are stored as metadata 'region'.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

# Points for the lasso plot of one sample (random subset for large data).
vst_sp_lasso_data <- function(object, sample, groupby, annotation_field = NULL, max_points = 30000) {
  coords <- vst_sp_coords(object)
  coords <- coords[coords$sample == sample, , drop = FALSE]
  if (!nrow(coords)) stop("Sample '", sample, "' has no spatial coordinates.")
  grp <- tryCatch(vst_sp_group_values(object, groupby, annotation_field), error = function(e) stats::setNames(rep("spots", ncol(object)), colnames(object)))
  if (nrow(coords) > max_points) {
    set.seed(3)
    coords <- coords[sample.int(nrow(coords), max_points), , drop = FALSE]
  }
  data.frame(cell = coords$cell, x = coords$x_um, y = coords$y_um, group = grp[coords$cell], stringsAsFactors = FALSE)
}

# Spread a selection made on displayed points to every spot of that sample
# (each spot takes the selection state of its nearest displayed point).
vst_sp_expand_selection <- function(object, sample, displayed_cells, selected_cells) {
  coords <- vst_sp_coords(object)
  coords <- coords[coords$sample == sample, , drop = FALSE]
  if (length(displayed_cells) >= nrow(coords)) return(intersect(selected_cells, coords$cell))
  shown <- coords[coords$cell %in% displayed_cells, , drop = FALSE]
  nn <- RANN::nn2(as.matrix(shown[, c("x_um", "y_um")]), as.matrix(coords[, c("x_um", "y_um")]), k = 1)
  nearest <- shown$cell[nn$nn.idx[, 1]]
  coords$cell[nearest %in% selected_cells]
}

datainput_sp_region <- function(index_object, index_annotation_field = NULL, index_mode = "lasso",
                                index_regions = NULL, index_groupby = "seurat_clusters",
                                index_group_a = NULL, index_group_b = NULL, index_distance = 100,
                                index_test = "a_vs_b", index_logfc = 0.25, index_minpct = 0.1) {
  obj <- index_object
  mode <- as.character(index_mode %||% "lasso")
  coords <- vst_sp_coords(obj)
  region <- stats::setNames(rep("Other", ncol(obj)), colnames(obj))

  if (identical(mode, "lasso")) {
    if (is.null(index_regions) || !length(index_regions)) {
      stop("No regions selected yet. Draw a lasso on the plot and click 'Add selection to Region A' (and B).")
    }
    sel <- index_regions[names(index_regions) %in% colnames(obj)]
    region[names(sel)] <- sel
    ident_1 <- "Region A"
    ident_2 <- if (identical(index_test, "a_vs_rest")) NULL else "Region B"
  } else {
    a <- as.character(index_group_a %||% "")
    b <- as.character(index_group_b %||% "")
    if (!nzchar(a) || !nzchar(b) || identical(a, b)) stop("Choose two different groups A and B.")
    grp <- vst_sp_group_values(obj, index_groupby, index_annotation_field)
    d_max <- max(1, as.numeric(index_distance %||% 100))
    for (s in unique(coords$sample)) {
      sc <- coords[coords$sample == s, , drop = FALSE]
      ga <- sc[grp[sc$cell] == a, , drop = FALSE]
      gb <- sc[grp[sc$cell] == b, , drop = FALSE]
      if (!nrow(ga) || !nrow(gb)) next
      da <- RANN::nn2(as.matrix(gb[, c("x_um", "y_um")]), as.matrix(ga[, c("x_um", "y_um")]), k = 1)$nn.dists[, 1]
      db <- RANN::nn2(as.matrix(ga[, c("x_um", "y_um")]), as.matrix(gb[, c("x_um", "y_um")]), k = 1)$nn.dists[, 1]
      region[ga$cell] <- ifelse(da <= d_max, paste(a, "interface"), paste(a, "core"))
      region[gb$cell] <- ifelse(db <= d_max, paste(b, "interface"), paste(b, "core"))
    }
    if (!any(region == paste(a, "interface"))) stop("No spot of '", a, "' lies within ", d_max, " \u00b5m of '", b, "'. Increase the interface width.")
    ident_1 <- paste(a, "interface")
    ident_2 <- if (identical(index_test, "a_vs_rest")) NULL else paste(a, "core")
  }
  obj$region <- region[colnames(obj)]
  n1 <- sum(obj$region == ident_1)
  n2 <- if (is.null(ident_2)) sum(obj$region != ident_1) else sum(obj$region == ident_2)
  if (n1 < 3 || n2 < 3) stop("Each side of the comparison needs at least 3 spots/bins (", ident_1, ": ", n1, ", other side: ", n2, ").")
  message("Comparing '", ident_1, "' (", n1, ") with ", if (is.null(ident_2)) "all other spots" else paste0("'", ident_2, "'"), " (", n2, ").")

  lv <- unique(c(sort(setdiff(unique(obj$region), "Other")), "Other"))
  pal <- stats::setNames(c(vst_sp_palette(length(lv) - 1), "grey85"), lv)
  if ("Region A" %in% lv) pal["Region A"] <- "#d62728"
  if ("Region B" %in% lv) pal["Region B"] <- "#2ca02c"
  obj$region <- factor(obj$region, levels = lv)
  plot1 <- vst_sp_map(obj, "region", legend_title = "Region", coords = coords, palette = pal)

  # Wilcoxon test on the log-normalised data; at most 5000 spots/bins per
  # region keeps Visium HD fast
  reg <- obj$region
  names(reg) <- colnames(obj)
  de_cells <- vst_sp_cap_cells(stats::setNames(as.character(reg), names(reg)), per_group = 5000)
  de_expr <- vst_sp_lognorm(obj, cells = colnames(obj)[colnames(obj) %in% de_cells])
  de <- vst_sp_markers(de_expr, reg, ident_1 = ident_1, ident_2 = ident_2,
                       logfc = as.numeric(index_logfc %||% 0.25), min_pct = as.numeric(index_minpct %||% 0.1))
  de <- de[, c("gene", setdiff(colnames(de), c("gene", "cluster")))]
  de <- de[order(de$p_val_adj, -abs(de$avg_log2FC)), , drop = FALSE]
  rownames(de) <- NULL
  comp_label <- paste(ident_1, "vs", ident_2 %||% "all other spots")

  vd <- de
  vd$neg_log10_padj <- -log10(pmax(vd$p_val_adj, 1e-300))
  vd$direction <- ifelse(vd$p_val_adj < 0.05 & vd$avg_log2FC > 0, paste("Up in", ident_1),
                         ifelse(vd$p_val_adj < 0.05 & vd$avg_log2FC < 0, "Down", "Not significant"))
  lab <- head(vd[vd$p_val_adj < 0.05, , drop = FALSE], 20)
  plot2 <- ggplot2::ggplot(vd, ggplot2::aes(x = avg_log2FC, y = neg_log10_padj, colour = direction)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.7) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#b2182b", "#2166ac", "grey70"), c(paste("Up in", ident_1), "Down", "Not significant"))) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted p", colour = NULL, title = comp_label) +
    ggplot2::theme_bw()
  if (requireNamespace("ggrepel", quietly = TRUE) && nrow(lab)) {
    plot2 <- plot2 + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), size = 3, show.legend = FALSE, max.overlaps = 30)
  }

  up <- head(de$gene[de$avg_log2FC > 0], 10)
  down <- head(de$gene[de$avg_log2FC < 0], 10)
  genes <- unique(c(up, down))
  plot3 <- if (length(genes)) {
    dot_groups <- reg
    if (!identical(mode, "lasso")) dot_groups[dot_groups == "Other"] <- NA
    dot_groups <- droplevels(dot_groups)
    vst_sp_dotplot(de_expr, dot_groups, genes, title = paste("Top genes:", comp_label), group_label = "Region")
  } else vst_sp_message_plot("No differentially expressed genes passed the thresholds.")
  rm(de_expr)

  counts_tab <- as.data.frame.matrix(table(obj$region, obj$orig.ident))
  counts_tab <- cbind(Region = rownames(counts_tab), counts_tab, Total = rowSums(counts_tab))
  rownames(counts_tab) <- NULL
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = de, table2 = counts_tab, object = obj,
       labels = data.frame(cell = colnames(obj), region = as.character(obj$region)), text_summary = comp_label)
}
