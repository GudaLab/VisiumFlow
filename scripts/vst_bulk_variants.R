# =============================================================================
# scripts/vst_bulk_variants.R  (VisiumFlow)
#
# "Every plot variant" of Bulk Downloads (checkbox on the Bulk Downloads page,
# on by default): besides the figures as they are shown on the pages, the ZIP
# gets an "All plot variants" folder in these pages' folders:
#   Clustering and UMAP   UMAP / t-SNE by cluster, condition and sample, and
#                         the spatial plot by cluster, each with and without
#                         labels
#   Cell Annotation       UMAP / t-SNE and spatial plot by cell type, with and
#                         without labels
#   Gene Plots            every plot type (spatial, dot, violin, ridge,
#   Condition Comparison  feature; and the volcano plot) for the same genes
#   GO Enrichment, Pathway Analysis, GSEA
#                         every Visualization style
# (the same for the Subclustering pages). They are drawn from the results the
# session holds: nothing is run again.
# =============================================================================

VST_GENE_PLOT_TYPES <- c("Spatial plot" = "spatial_plot", "Dot plot" = "Dot Plot", "Violin plot" = "VlnPlot",
                         "Ridge plot" = "RidgePlot", "Feature plot" = "FeaturePlot")

vst_variant_name <- function(...) {
  x <- paste(..., sep = "_")
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

# One gene-expression figure of the Gene Plots / Condition Comparison pages
vst_gene_plot <- function(object, type, genes, group_by = "seurat_clusters", idents = NULL, split_by = NULL) {
  md <- colnames(object@meta.data)
  genes <- intersect(unique(as.character(genes)), rownames(object))
  if (!length(genes)) return(davis_notice_plot("Gene plot", "None of the selected genes is measured in the object."))
  group_by <- as.character(vst_or(group_by, "seurat_clusters"))[1]
  if (!group_by %in% md) group_by <- if ("seurat_clusters" %in% md) "seurat_clusters" else "orig.ident"
  split_by <- as.character(vst_or(split_by, "NULL"))[1]
  if (identical(split_by, "NULL") || !split_by %in% md) split_by <- NULL
  Seurat::Idents(object) <- group_by
  idents <- intersect(as.character(vst_or(idents, character())), levels(Seurat::Idents(object)))
  if (!length(idents)) idents <- NULL
  n_images <- max(1L, length(object@images))
  switch(type,
    "Dot Plot" = Seurat::DotPlot(object, idents = idents, features = rev(genes), group.by = group_by) +
      ggplot2::coord_flip() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)),
    "VlnPlot" = Seurat::VlnPlot(object, idents = idents, features = genes, ncol = min(5L, length(genes)),
                                group.by = group_by, split.by = split_by),
    "RidgePlot" = Seurat::RidgePlot(object, idents = idents, features = genes, ncol = min(5L, length(genes)),
                                    group.by = group_by),
    "FeaturePlot" = Seurat::FeaturePlot(object, features = genes, ncol = if (is.null(split_by)) min(5L, length(genes)) else NULL,
                                        split.by = split_by),
    "spatial_plot" = Seurat::SpatialFeaturePlot(object, features = genes, ncol = n_images),
    davis_notice_plot("Gene plot", paste("Unknown plot type:", type)))
}

# size (inches) of a gene figure: grows with the number of genes and images
vst_gene_plot_size <- function(type, n_genes, n_images = 1L) {
  n_genes <- max(1L, n_genes)
  if (identical(type, "Dot Plot")) return(c(width = 10, height = max(6, 0.3 * n_genes + 3)))
  if (identical(type, "spatial_plot")) return(c(width = max(6, 4.5 * n_images), height = max(5, 4 * n_genes)))
  rows <- ceiling(n_genes / 5)
  c(width = min(49, 4.5 * min(5L, n_genes) + 2), height = min(49, 4 * rows + 1))
}

# UMAP / t-SNE (and spatial) plots of the given groupings, with and without labels
# group_bys: named c(cluster = "seurat_clusters", ...); spatial_by: names of
# group_bys that also get a spatial plot
vst_bulk_label_variants <- function(object, group_bys, spatial_by = names(group_bys)[1]) {
  if (!inherits(object, "Seurat")) return(list())
  md <- colnames(object@meta.data)
  group_bys <- group_bys[group_bys %in% md]
  if (!length(group_bys)) return(list())
  reductions <- intersect(c(umap = "umap", tsne = "tsne"), names(object@reductions))
  names(reductions) <- c(umap = "UMAP", tsne = "tSNE")[reductions]
  labels <- c(with_labels = TRUE, without_labels = FALSE)
  out <- list()
  for (red in names(reductions)) for (g in names(group_bys)) for (l in names(labels)) {
    n_groups <- length(unique(object@meta.data[[group_bys[[g]]]]))
    out[[vst_variant_name(red, "by", g, l)]] <- list(
      plot = Seurat::DimPlot(object, reduction = reductions[[red]], group.by = group_bys[[g]], label = labels[[l]],
                             repel = TRUE, raster = FALSE) +
        ggplot2::ggtitle(paste(red, "by", g, if (labels[[l]]) "(labels)" else "(no labels)")),
      width = if (n_groups > 20) 12 else 9, height = 8)
  }
  if (length(object@images)) {
    n_images <- length(object@images)
    for (g in intersect(spatial_by, names(group_bys))) for (l in names(labels)) {
      out[[vst_variant_name("Spatial", "by", g, l)]] <- list(
        plot = Seurat::SpatialDimPlot(object, group.by = group_bys[[g]], label = labels[[l]], repel = TRUE,
                                      label.size = 3, ncol = min(n_images, 3L)),
        width = 7 * min(n_images, 3L), height = 7 * ceiling(n_images / 3))
    }
  }
  out
}

# Every plot type of a Gene Plots result (genes and settings kept in the result)
vst_bulk_gene_plot_variants <- function(res, object = res$data1) {
  if (!is.list(res) || !inherits(object, "Seurat") || !length(res$genes)) return(list())
  n_images <- max(1L, length(object@images))
  out <- list()
  for (lab in names(VST_GENE_PLOT_TYPES)) {
    type <- VST_GENE_PLOT_TYPES[[lab]]
    out[[vst_variant_name(lab)]] <- list(
      plot = vst_gene_plot(object, type, res$genes, group_by = res$group_by, idents = res$idents, split_by = res$split_by),
      size = vst_gene_plot_size(type, length(res$genes), n_images))
  }
  out
}

# Every plot type of a Condition Comparison result, and the volcano plot
vst_bulk_condition_variants <- function(res) {
  if (!is.list(res) || !inherits(res$data2, "Seurat") || !length(res$genes)) return(list())
  out <- vst_bulk_gene_plot_variants(res, object = res$data2)
  if (is.data.frame(res$data1) && all(c("avg_log2FC", "p_val_adj") %in% colnames(res$data1))) {
    tab <- res$data1
    if (!"gene" %in% colnames(tab)) tab$gene <- rownames(tab)
    out[["Volcano_plot"]] <- list(
      plot = davis_volcano(tab, logfc = "avg_log2FC", pval = "p_val_adj", gene = "gene",
                           lfc_cut = suppressWarnings(as.numeric(vst_or(res$lfc_cut, 0.25))), title = res$title),
      width = 9, height = 8)
  }
  out
}

# Every Visualization style of a GO / Pathway / GSEA result
vst_bulk_enrich_variants <- function(res, kind = c("go", "pathway", "gsea"), n = 10, title = NULL,
                                     term = NULL, box_source = NULL, prefix = "") {
  kind <- match.arg(kind)
  if (!is.list(res) || is.null(res$native)) return(list())
  wide <- c("emap", "cnet", "cnet_circular", "heat", "tree", "goplot", "upset", "gsea_table", "running")
  styles <- davis_enrich_styles(kind)
  out <- list()
  for (lab in names(styles)) {
    st <- styles[[lab]]
    out[[vst_variant_name(prefix, lab)]] <- list(
      plot = tryCatch(vst_enrich_render(res, st, n, title = title, term = term, box_source = box_source),
                      error = function(e) davis_notice_plot(lab, conditionMessage(e))),
      width = if (st %in% wide) 12 else 9, height = if (st %in% wide) 10 else 8)
  }
  out
}
