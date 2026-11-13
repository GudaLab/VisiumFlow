# =============================================================================
# scripts/vst_manual.R
#
# Manual page of VisiumFlow (same layout as ScMDAVis and the other SpatioProfiler apps:
# scripts/davis_common.R davis_man_*). Three tabs, one per reference run:
#   Visium HD                  - built-in GSE230207 example (four Visium sections)
#   Visium HD Bin data         - Visium HD human kidney, 8 um bins
#   Visium HD Segmented data   - Visium HD human kidney, segmented cells
# For each menu page: the menu screenshot (www/manual/hd, hd_bin, hd_segment),
# what the page does and what it works on (Input), every control with the value
# used in the reference run (VST_MANUAL_RUNS, scripts/vst_manual_runs.R, taken
# from the Run Logs of the runs), the files it writes to the Bulk Downloads ZIP
# with their format and contents, example figures of the run
# (www/manual/results_hd, results_bin, results_seg) and the time it took.
# =============================================================================

VST_MANUAL_MODES <- list(
  hd = list(label = "Visium HD", shots = "manual/hd", results = "manual/results_hd",
            run = "GSE230207 reference run",
            data = paste("the built-in example <b>Example Visium data (GSE230207)</b>: four Visium sections of primary CNS lymphoma",
                         "(TME_cold, TME_hot, TME_IME, TME_IMS; 17,930 spots), one sample per tumour microenvironment group",
                         "(TME_Cold, TME_Hot, TME_IME, TME_IMS). These are standard Visium spots (55 um); every page and control",
                         "is the same for Visium HD bins and segmented cells (the other two tabs).")),
  bin = list(label = "Visium HD Bin data", shots = "manual/hd_bin", results = "manual/results_bin",
             run = "8 um bin reference run",
             data = paste("10x Genomics Visium HD human kidney example (8 um bins), loaded with",
                          "<b>Select Input format = Example Visium HD bins (10x human kidney)</b>.")),
  seg = list(label = "Visium HD Segmented data", shots = "manual/hd_segment", results = "manual/results_seg",
             run = "cell segmentation reference run",
             data = paste("10x Genomics Visium HD human kidney sample with Space Ranger cell segmentation",
                          "(segmented_outputs: filtered_feature_cell_matrix.h5 and cell_segmentations.geojson),",
                          "loaded with <b>Select Input format = Visium HD Cell segmentation data</b>."))
)

# value of a control in the reference run ("" when it was not recorded)
vst_man_value <- function(mode, step, label) {
  v <- VST_MANUAL_RUNS[[mode]]$values[[step]]
  if (is.null(v) || !label %in% names(v)) return("")
  x <- as.character(v[[label]])
  if (!nzchar(x)) "(empty)" else htmltools::htmlEscape(x)
}
# rows: list(c(label in the app, description)); values from the run's step
vst_man_rows <- function(mode, step, rows) {
  davis_man_params(lapply(rows, function(r) c(r[[1]], r[[2]], vst_man_value(mode, step, r[[1]]))),
                   value_label = "Reference run")
}
vst_man_time <- function(mode, steps, note = NULL) {
  t <- VST_MANUAL_RUNS[[mode]]$times
  s <- sum(vapply(steps, function(k) if (k %in% names(t)) as.numeric(t[[k]]) else NA_real_, numeric(1)), na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(NULL)
  davis_man_time(paste0(vst_man_secs(s), " in the ", VST_MANUAL_MODES[[mode]]$run,
                        if (!is.null(note)) paste0(" (", note, ")") else "", "."))
}
vst_man_secs <- function(s) {
  if (!is.finite(s)) return("not timed")
  if (s < 60) return(sprintf("about %d s", as.integer(max(5, round(s / 5) * 5))))
  if (s < 3600) {
    m <- s / 60
    return(if (m < 10) sprintf("about %.1f min", m) else sprintf("about %d min", as.integer(round(m))))
  }
  sprintf("about %.1f h", s / 3600)
}
# menu screenshots are narrow (the parameter panel): shown at their own size,
# side by side when a page has several
vst_man_shot <- function(mode, file, caption = NULL) {
  dir <- VST_MANUAL_MODES[[mode]]$shots
  if (!file.exists(file.path(vstdavis_app_dir, "www", dir, file))) return(NULL)
  src <- paste(dir, file, sep = "/")
  shiny::tags$figure(style = "display:inline-block; vertical-align:top; margin:6px 14px 14px 0; max-width:380px; width:100%",
    shiny::tags$a(href = src, target = "_blank",
      shiny::tags$img(src = src, loading = "lazy", alt = caption %davis_or% file,
                      style = "width:100%; border:1px solid #d6d9de; border-radius:6px; box-shadow:0 1px 4px rgba(0,0,0,.12)")),
    if (!is.null(caption)) shiny::tags$figcaption(style = "color:#666; font-size:12px; padding-top:4px", caption))
}
vst_man_results <- function(mode, key, note = NULL) {
  files <- VST_MANUAL_RUNS[[mode]]$results[[key]]
  if (!length(files)) return(NULL)
  # (davis_man_results writes "Example results from the <run> run")
  davis_man_results(files, note = note, dir = VST_MANUAL_MODES[[mode]]$results,
                    run = sub(" run$", "", VST_MANUAL_MODES[[mode]]$run), app_dir = vstdavis_app_dir)
}
# Output files of a page: rows = list(c(file in the Bulk Downloads ZIP, kind, contents));
# kind "fig" = a figure in the image format chosen on Bulk Downloads, "csv" = a table
vst_man_files <- function(folder, rows) {
  shiny::tagList(
    davis_man_h("Output files"),
    davis_man_files(lapply(rows, function(r) {
      c(paste0(folder, "/", r[[1]]),
        switch(r[[2]], fig = "Figure", csv = "Table (CSV)", r[[2]]),
        r[[3]])
    })))
}

# One section per menu page --------------------------------------------------
vst_man_sections <- function(mode) {
  seg <- identical(mode, "seg")
  unit <- switch(mode, seg = "cell", hd = "spot", "bin")
  units <- paste0(unit, "s")
  P <- davis_man_p; H <- davis_man_h; I <- davis_man_input
  list(
    davis_man_sec("Input and output formats", icon_name = "file-lines",
      H("Input formats"),
      davis_man_files(head = c("Input", "Format", "What it holds"), list(
        c("Visium HD bins", "ZIP, one per sample", "The Space Ranger output of one sample: <code>binned_outputs/square_008um</code> (and/or <code>square_016um</code>, <code>square_002um</code>) with its <code>filtered_feature_bc_matrix.h5</code> (or the <code>filtered_feature_bc_matrix</code> folder) and <code>spatial</code> folder (<code>tissue_positions.parquet</code>, <code>scalefactors_json.json</code>, <code>tissue_lowres_image.png</code> / <code>tissue_hires_image.png</code>). Folders are found at any depth in the ZIP; the ZIP name becomes the sample name."),
        c("Visium HD cell segmentation", "ZIP, one per sample", "<code>segmented_outputs</code> with <code>filtered_feature_cell_matrix.h5</code> and <code>cell_segmentations.geojson</code> (cell polygons), plus one <code>spatial</code> folder with <code>scalefactors_json.json</code> and the tissue images."),
        c("Standard Visium", "ZIP, one per sample", "<code>filtered_feature_bc_matrix.h5</code> with the <code>spatial</code> folder (<code>tissue_positions.csv</code> or <code>tissue_positions_list.csv</code>, <code>scalefactors_json.json</code>, images). A sample without Visium HD bins is read this way automatically."),
        c("Separate files", "MTX, TSV, ZIP", "<code>matrix.mtx.gz</code>, <code>features.tsv.gz</code> and <code>barcodes.tsv.gz</code> with the spatial folder in a ZIP, selected together (Upload multiple files at once)."),
        c("Saved VisiumFlow object", "RDS", "A processed Seurat object downloaded from Bulk Downloads; keep its file name (it tells the app after which step it was saved) and the workflow continues from that step."),
        c("Single-cell reference (Cell Type Deconvolution)", "RDS", "A Seurat or SingleCellExperiment object with raw counts and a cell type column, from the same species, with at least 25 cells per cell type."),
        c("Own genes (Gene Plots, Pathway and TF Activity)", "Text in the page", "Gene symbols typed or pasted (one per line or separated by commas)."))),
      H("Output formats"),
      davis_man_files(head = c("Output", "Format", "What it holds"), list(
        c("Figures", "JPG (default), PNG, TIFF, BMP; PDF, SVG, EPS, PS", "Every figure, from its page (Download plot) or with all others from <b>Bulk Downloads</b>. Raster formats use the chosen dpi (72-600, default 300); PDF, SVG, EPS and PS are vector. A figure keeps the size it is shown with, or more when its content needs the room."),
        c("Tables", "CSV", "Comma separated with a header row; gene, cluster and sample names as in the data."),
        c("Bulk Downloads ZIP", "ZIP", "One folder per menu page, named as in the menu (subfolders for Subclustering, Cell-Cell Communication, Trajectory and the selected TF) with every completed figure and table, and an <code>All plot variants</code> folder in the pages with several plot types or label options. At the top: <code>RUN_REPORT.txt</code>, <code>CONSOLE_LOG.txt</code>, <code>EXPORT_LOG.txt</code>, <code>Run Log/run-log.csv</code> and <code>Session Info/session-info.txt</code> (see Run Log and Bulk Downloads)."),
        c("Processed Seurat object", "RDS", "The object after any completed step, with the file name that Data Upload recognises."),
        c("Per-cell data", "H5AD, MTX, CSV", "For Python (scanpy, squidpy) and other tools: AnnData with counts, normalized data, metadata, PCA / UMAP and spatial coordinates; 10x matrices with features and barcodes; a spot / cell table with metadata and embeddings."))),
    ),

    davis_man_sec("Visium Analysis > Data Upload", collapsed = FALSE, icon_name = "upload",
      vst_man_shot(mode, "Data_Upload_and_Stats_menu.png", "Data Upload menu"),
      P(shiny::HTML(paste0("Loads one or more samples and reports the per-", unit, " statistics before any filtering. ",
        "Each sample is one ZIP file (or the built-in example). Reference data: ", VST_MANUAL_MODES[[mode]]$data))),
      I(paste0("one ZIP per sample (Space Ranger output with its spatial folder), several samples selected together, or a built-in example; ",
               "or a VisiumFlow object saved earlier. Nothing has to be run before.")),
      H("How to prepare the input"),
      davis_man_outputs(c(
        "<b>Visium HD bins</b>: the sample ZIP holds <code>binned_outputs/square_008um</code> (and/or <code>square_016um</code>, <code>square_002um</code>) together with the <code>spatial</code> folder. Choose the bin size in <b>Visium HD bin size</b>.",
        "<b>Visium HD cell segmentation</b>: the sample ZIP holds <code>segmented_outputs</code> (<code>filtered_feature_cell_matrix.h5</code> and <code>cell_segmentations.geojson</code>) and one <code>spatial</code> folder with <code>scalefactors_json.json</code> and the tissue images.",
        "<b>Standard Visium</b>: <code>filtered_feature_bc_matrix.h5</code> with the <code>spatial</code> folder; a sample without Visium HD bins is loaded this way automatically.",
        "<b>Saved VisiumFlow object</b>: an RDS downloaded from the app (keep its file name) restores the completed workflow page.",
        "Name each ZIP after its sample (for example <code>TME_hot.zip</code>): the name is used in every plot and table.")),
      H("Controls"),
      vst_man_rows(mode, "load", list(
        c("Select Input format", "Example data, Visium HD bins, Visium HD cell segmentation, standard Space Ranger output or a saved object."),
        c("Spatial loading mode", "<b>Auto detect</b> loads Visium HD bins when the ZIP contains them and the standard structure otherwise; choose a mode to force one."),
        c("Visium HD bin size", "Bin folder to load: 8 um (default, the usual resolution), 16 um (4x fewer bins, faster, less memory) or 2 um (very large). Ignored for standard Visium spots."),
        c("Local outlier detection", "Spatial QC with SpotSweeper or the built-in local z-score: <b>Flag only</b> marks local outliers in the metadata (column <code>local_outlier</code>), <b>Remove</b> drops them at QC, <b>Off</b> skips the test."),
        c("Method", "Local outlier method: SpotSweeper when installed, otherwise the built-in robust z-score against the spatial neighbours."),
        c("Spatial neighbours (k; 36 for Visium spots)", "Neighbours compared with each spot/bin for the local outlier test (36 = two rings of Visium spots; 8-24 for bins)."),
        c("Outlier cut-off (robust z-score)", "A spot/bin is a local outlier above this robust z-score (3 is the usual cut-off; higher flags fewer)."),
        c("Doublet detection (scDblFinder)", "Optional for segmented cells: flags (or removes) cells whose profile looks like two cells."),
        c("Expected doublet rate (%; empty = scDblFinder default)", "Expected fraction of doublets; empty uses scDblFinder's own estimate."))),
      vst_man_files("Data Upload", list(
        c("QC_before_filtering.jpg", "fig", paste0("Violin plots of genes (nFeature), counts (nCount) and percent mitochondrial counts per ", unit, ", one violin per sample, before filtering.")),
        c("feature_feature_relationships_plot.jpg", "fig", "Counts against genes (and against percent mitochondrial counts) per sample, with the correlation."),
        c("spatial_feature_plot.jpg", "fig", "Counts and genes on the tissue image of each sample."),
        c("Number_of_cells.csv", "csv", paste0("Columns <i>Sample names</i>, <i>Cell counts</i>: ", units, " loaded per sample.")))),
      vst_man_results(mode, "data"),
      vst_man_time(mode, "load")),

    davis_man_sec("Visium Analysis > Quality Control", icon_name = "filter",
      vst_man_shot(mode, "Sample_Groups_and_QC_Filtering_menu.png", "Sample Groups and QC Filtering menu"),
      P(paste0("Defines up to six sample groups (conditions) and filters ", units, " and genes. The group names become the 'condition' ",
               "used by Condition Comparison, Differential Spatial Patterns and the split options of the plots.")),
      I(paste0("the samples of Data Upload with their per-", unit, " statistics (genes, counts, percent mitochondrial counts, local outlier flags).")),
      H("Controls"),
      vst_man_rows(mode, "qc", list(
        c("Select number of sample group(s)", "Number of groups (1 to 6); with one group every sample is analysed together."),
        c("Type Group1 name", "Name of the first group (used as the condition label in plots and tables)."),
        c("Group1 Samples", "Samples that belong to the group; every sample must be in exactly one group."),
        c("Keep the minimum nFeature Spatial/bin", paste0("Removes ", units, " with fewer detected genes. Visium spots: 100-200; 8 um bins: 0-50; segmented cells: 20-100.")),
        c("Keep the maximum nFeature Spatial/bin", paste0("Removes ", units, " with unusually many genes (possible overlaps or artefacts).")),
        c("Keep the minimum nCount Spatial/bin", paste0("Removes ", units, " with fewer total counts.")),
        c("Keep the maximum nCount Spatial/bin", paste0("Removes ", units, " with unusually high counts.")),
        c("Filter cells that have more than this percentage mitochondrial counts", "Maximum percent of mitochondrial counts. 5-20% suits most tissues; mitochondria-rich tissue (kidney tubules, muscle, heart) needs more (the kidney runs used 50%)."),
        c("Minimum cells expressing each gene (min.cells)", "Keeps genes detected in at least this many retained spots/bins (0 = no gene filter)."))),
      vst_man_files("Quality Control", list(
        c("QC_after_filtering_sample_based.jpg, QC_after_filtering_group_based.jpg", "fig", "Violin plots of genes, counts and percent mitochondrial counts after filtering, per sample and per group."),
        c("Spatial_plot_after_filtering.jpg", "fig", paste0("The kept ", units, " on the tissue image of each sample.")),
        c("Spatial_QC_local_outliers.jpg", "fig", "Local outliers on the tissue (when Local outlier detection is on)."),
        c("Bar_plot_sample_based.jpg, Bar_plot_group_based.jpg", "fig", paste0(tools::toTitleCase(units), " per sample and per group after QC.")),
        c("Cell_count_after_QC.csv, Cell_count_by_group_after_QC.csv", "csv", paste0("Columns <i>Samples</i> (or <i>Groups</i>), <i>Cell counts after QC</i>.")),
        c("Local_outliers_per_sample.csv", "csv", "Per sample: spots/bins tested, low library size, low detected genes, high mitochondrial percent, local outliers and their percent."))),
      vst_man_results(mode, "qc"),
      vst_man_time(mode, "qc")),

    davis_man_sec("Visium Analysis > Normalization and PCA", icon_name = "sliders",
      vst_man_shot(mode, "Normalization_and_PCA_Analysis_menu.png", "Normalization and PCA menu"),
      P("Normalizes each sample, finds the variable genes, integrates the samples and runs PCA."),
      I(paste0("the filtered ", units, " and genes of Quality Control, with the sample groups.")),
      H("Controls"),
      vst_man_rows(mode, "norm", list(
        c("Normalization method", "<b>SCTransform</b> (default; regularized negative binomial, recommended for Visium and Visium HD) or <b>LogNormalize</b> (faster, less memory)."),
        c("LogNormalize size factors", "Size factors for LogNormalize: total counts per spot/bin, or SpaNorm spatially smooth size factors (corrects regional differences in library size)."),
        c("Assay to use", "Auto detect, Spatial, RNA or SCT."),
        c("Integration method", "CCA (default), RPCA (faster, for many or large samples), Harmony or none (merge only). With a single sample no integration is needed."),
        c("variable genes detection", "Method for the variable genes: vst, mean.var.plot or dispersion."),
        c("Number of top variable features", "Variable genes kept (default 2000; 3000 for complex tissue)."),
        c("Scale factor", "Scale factor of LogNormalize (default 10000)."),
        c("Number of dimensions (PCA)", "Principal components computed (default 30); check the elbow plot."))),
      vst_man_files("Normalization and PCA", list(
        c("After_normalization_elbow_plot.jpg", "fig", "Standard deviation of each principal component: choose the dimensions where the curve flattens."),
        c("PCA_plot_sample_based.jpg, PCA_plot_group_based.jpg", "fig", paste0(tools::toTitleCase(units), " on the first two principal components, coloured by sample and by group (after integration the samples should overlap).")),
        c("After_normalization_PCA_heatmap.jpg", "fig", "Top loading genes of the first principal components."))),
      vst_man_results(mode, "norm"),
      vst_man_time(mode, "norm")),

    davis_man_sec("Visium Analysis > Clustering and UMAP", icon_name = "project-diagram",
      vst_man_shot(mode, "Clustering_menu.png", "Clustering menu"),
      P("Builds the nearest-neighbour graph, finds the Seurat clusters and computes the UMAP. Large Visium HD data are clustered on a sketch (a representative subset) and the result is projected to every spot/bin."),
      I("the normalized (and integrated) data and PCA of Normalization and PCA."),
      H("Controls"),
      vst_man_rows(mode, "cluster", list(
        c("Clustering algorithm", "Louvain (default), refined Louvain, SLM or Leiden."),
        c("Resolution", "Higher values give more clusters (0.3-0.8 is typical)."),
        c("Number of dimensions", "Principal components used for the graph and UMAP (from the elbow plot)."),
        c("k.param", "Neighbours of the shared nearest-neighbour graph."),
        c("k-nearest-neighbours", "Neighbours used by UMAP."),
        c("min.dist", "UMAP min.dist: smaller packs the clusters tighter."),
        c("Sketch-based clustering (large Visium HD data)", "Auto clusters a sketch when there are more spots/bins than the sketch size."),
        c("Sketch size (spots/bins clustered directly)", "Size of the sketch (default 50,000)."),
        c("Plot Options", "UMAP or t-SNE for the plots."),
        c("Show label", "Write the cluster numbers on the plots."))),
      vst_man_files("Clustering and UMAP", list(
        c("Cluster_plot.jpg", "fig", "UMAP (or t-SNE) coloured by cluster."),
        c("Condition_based_plot.jpg, Sample_based_plot.jpg", "fig", "The same embedding coloured by group and by sample."),
        c("Cluster_based_plot_split_by_condition.jpg, Cluster_based_plot_split_by_samples.jpg, Cluster_split_by_condition.jpg", "fig", "The clusters in one panel per group or sample."),
        c("Spatial_plot.jpg, Spatial_plot_split_by_clusters.jpg", "fig", "Clusters on the tissue image; one panel per cluster."),
        c("Cluster_based_bar_plot.jpg, Condition_based_bar_plot.jpg, Sample_based_bar_plot.jpg", "fig", paste0(tools::toTitleCase(units), " per cluster, and the share of each cluster per group and sample.")),
        c("Number_of_cells_in_clusters.csv", "csv", "Columns <i>Clusters</i>, <i>Counts</i>."),
        c("Number_of_cells_in_clusters_based_on_condition.csv, ..._based_on_samples.csv", "csv", paste0(tools::toTitleCase(units), " of each cluster (rows) in each group / sample (columns)).")),
        c("All plot variants/UMAP_by_&lt;cluster|condition|sample&gt;_&lt;with|without&gt;_labels.jpg", "fig", "Every colouring with and without labels."))),
      vst_man_results(mode, "cluster"),
      vst_man_time(mode, "cluster")),

    davis_man_sec("Visium Analysis > Markers and DE", icon_name = "dna",
      vst_man_shot(mode, "Markers_Identification_menu.png", "Markers and DE menu"),
      P("Finds the marker genes of every cluster (FindAllMarkers), between two clusters (FindMarkers) or conserved across conditions."),
      I("the clusters of Clustering and UMAP and the normalized expression."),
      H("Controls"),
      vst_man_rows(mode, "markers", list(
        c("Select the analysis type", "All clusters, one cluster against another, or markers conserved across the groups."),
        c("Statistical test", "wilcox (default; fast Wilcoxon rank-sum), wilcox_limma, bimod, roc, t, LR, MAST."),
        c("Return only positive markers", "Only genes higher in the cluster (usual for markers)."),
        c("Minimal percentage of cells", "min.pct: fraction of spots/bins expressing the gene in either group."),
        c("log fold change threshold", "Minimum log2 fold change tested."))),
      vst_man_files("Markers and DE", list(
        c("Heatmap_with_Top5_expressed_genes.jpg", "fig", paste0("Scaled expression of the top 5 markers of each cluster (above 30,000 ", units, " an equal random sample per cluster is drawn).")),
        c("Identified_markers_or_differentially_expressed_genes.csv", "csv", "One row per gene and cluster: <i>p_val</i>, <i>avg_log2FC</i>, <i>pct.1</i> (fraction expressing in the cluster), <i>pct.2</i> (in the rest), <i>p_val_adj</i> (Bonferroni), <i>cluster</i>, <i>gene</i>."))),
      vst_man_results(mode, "markers"),
      vst_man_time(mode, "markers")),

    davis_man_sec("Visium Analysis > Cell Annotation", icon_name = "tags",
      vst_man_shot(mode, "Cell_Type_Prediction_menu.png", "Cell Annotation menu"),
      P("Names the clusters with SingleR (celldex references), ScType, GPTCelltype (your OpenAI key, used for one run only) or your own labels."),
      I("the clusters and markers of the previous steps; SingleR uses the normalized expression of every spot/bin, ScType the marker genes of its tissue, GPTCelltype the top markers."),
      H("Controls"),
      vst_man_rows(mode, "celltype", list(
        c("Cell type prediction method", "SingleR, ScType, GPTCelltype or own labels."),
        c("Select tissue", "SingleR reference (Human primary cell atlas, Blueprint/ENCODE, Monaco immune, mouse references ...)."),
        c("DE.method", "SingleR marker method: classic, wilcox or t."),
        c("Select reference data", "ScType tissue (immune system, brain, kidney, liver ...)."),
        c("Top gene numbers to predict cell type", "Top markers per cluster sent to GPTCelltype."),
        c("Select model", "GPTCelltype model."),
        c("Dim plots label", "Write the cell type names on the UMAP and tissue plots (Plot options; redraws only these plots)."),
        c("split.by", "One panel per sample or group (Plot options)."))),
      vst_man_files("Cell Annotation", list(
        c("Dimplot_with_celltype.jpg, Spatial_Dimplot_with_celltype.jpg", "fig", "UMAP and tissue coloured by cell type."),
        c("Heatmap_with_top5_expressed_genes_by_celltype.jpg", "fig", "Top 5 markers of each cell type."),
        c("score_plot.jpg, delta_distribution_plot.jpg", "fig", "SingleR scores of every reference label and the distribution of the score difference to the next label (low = uncertain)."),
        c("Markers_with_celltype_names.csv", "csv", "The cluster markers with the cell type of each cluster (<i>cell_type</i>, <i>cell_type_pct_of_cluster</i>)."),
        c("Number_of_cells_per_celltype.csv", "csv", paste0("Columns <i>Cell type</i>, <i>Cell counts</i>, <i>Percentage of cells</i>.")),
        c("predicted_celltype_scores.csv", "csv", "SingleR: one row per spot/bin, one column per reference label (<i>scores.&lt;label&gt;</i>)."),
        c("All plot variants/", "fig", "UMAP and tissue plots with and without labels."))),
      vst_man_results(mode, "celltype"),
      vst_man_time(mode, "celltype", if (identical(mode, "bin")) "SingleR on all bins" else NULL)),

    davis_man_sec("Visium Analysis > Gene Plots", icon_name = "chart-bar",
      vst_man_shot(mode, "Gene_Plots_menu.png", "Gene Plots menu"),
      P("Plots the top markers of each cluster or your own genes as dot, violin, ridge, feature, spatial or volcano plots."),
      I("the markers of Markers and DE (or genes you choose) and the clusters / cell types."),
      H("Controls"),
      vst_man_rows(mode, "geneplots", list(
        c("No. of features to display", "Top markers per cluster to plot (or choose genes from the list)."),
        c("Plot type", "Dot, Violin, Ridge, Feature, Spatial or Volcano plot."),
        c("group.by", "Seurat clusters, predicted cell types or own labels."),
        c("split.by", "None, sample or condition."))),
      vst_man_files("Gene Plots", list(
        c("Plots_for_top_or_selected_markers.jpg", "fig", "The chosen plot of the genes."),
        c("Top_or_selected_Cell_counts_proportion.csv", "csv", paste0("Columns <i>Markers</i>, <i>Cell_count</i>, <i>Cell_proportion</i>: ", units, " expressing each gene.")),
        c("All plot variants/", "fig", "Every plot type of the same genes."))),
      vst_man_results(mode, "geneplots"),
      vst_man_time(mode, "geneplots")),

    davis_man_sec("Visium Analysis > Condition Comparison", icon_name = "code-compare",
      vst_man_shot(mode, "Condition_Comparison_menu.png", "Condition Comparison menu"),
      P(paste0("Differential expression between two groups (conditions), within the selected clusters or cell types: a cell-level test (Seurat FindMarkers) or a replicate-aware pseudobulk test (edgeR) when each group has several samples.")),
      I("the groups of Quality Control (at least two) with the clusters or cell types; for the pseudobulk test, two or more samples per group."),
      H("Controls"),
      vst_man_rows(mode, "cond", list(
        c("Condition 1", "First group (the reference of the fold change)."),
        c("Condition 2", "Second group."),
        c("Restrict the analysis to selected", "Seurat clusters or predicted / own labels."),
        c("Clusters compared", "Clusters (or cell types) whose spots/bins are compared."),
        c("DE method", "Cell-level test (Seurat FindMarkers) or Pseudobulk, replicate-aware (edgeR)."),
        c("Biological replicate column (pseudobulk)", "Column that names the replicates (samples)."),
        c("Statistical test", "Test of the cell-level method."),
        c("Return only positive markers", "Only genes higher in the second group."),
        c("Minimal percentage of cells", "min.pct of the genes tested."),
        c("log fold change threshold", "Minimum log2 fold change tested."),
        c("Plot type", "Plot of the top genes: dot, violin, ridge, feature, spatial or volcano."),
        c("No. of features to display", "Top genes plotted."))),
      vst_man_files("Condition Comparison", list(
        c("Plots_for_top_selected_markers.jpg", "fig", "The top differentially expressed genes in the chosen plot type."),
        c("Differentially_expressed_genes_sample_based.csv", "csv", "One row per gene: <i>p_val</i>, <i>avg_log2FC</i>, <i>pct.1</i>, <i>pct.2</i>, <i>p_val_adj</i>, <i>gene</i>, <i>direction</i> (up / down in the second group)."),
        c("All plot variants/", "fig", "Every plot type of the top genes."))),
      vst_man_results(mode, "cond"),
      vst_man_time(mode, "cond")),

    davis_man_sec("Subclustering (Cell Selection to Condition Comparison)", icon_name = "object-group",
      vst_man_shot(mode, "Subclustering_Cell_Selection_and_Stats_menu.png", "Subclustering - Cell Selection"),
      P("Re-analyses selected clusters or cell types on their own: the spots/bins are selected (by cluster, cell type or genes), normalized, clustered, and their markers, cell types, gene plots and condition comparison found again, with the same controls as the main workflow."),
      I("the annotated object of Cell Annotation; choose the clusters, cell types or genes that define the subset."),
      H("Controls"),
      vst_man_rows(mode, "sub_select", list(
        c("Select the cluster type for sub clustering", "Seurat clusters (default), predicted cell types or gene-based selection."))),
      vst_man_shot(mode, "Subclustering_Normalization_and_PCA_Analysis.png", "Subclustering - Normalization and PCA"),
      vst_man_shot(mode, "Subclustering_Clustering_menu.png", "Subclustering - Clustering and UMAP"),
      vst_man_rows(mode, "sub_cluster", list(
        c("Resolution", "Cluster resolution of the subclusters."),
        c("Number of dimensions", "Principal components used."))),
      vst_man_shot(mode, "Subclustering_Markers_Identification_menu.png", "Subclustering - Markers and DE"),
      vst_man_shot(mode, "Subclustering_Cell_Type_Prediction_menu.png", "Subclustering - Cell Annotation"),
      vst_man_shot(mode, "Subclustering_Cluster-Based_Plots_menu.png", "Subclustering - Gene Plots"),
      vst_man_files("Subclustering", list(
        c("Cell Selection/QC_for_the_selected_subclusters.jpg, ..._with_spatial_image.jpg", "fig", "QC violins of the selected spots/bins and where they are on the tissue."),
        c("Cell Selection/Number_of_cells.csv", "csv", "Selected spots/bins per sample."),
        c("Normalization and PCA/, Clustering and UMAP/, Markers and DE/, Cell Annotation/, Gene Plots/, Condition Comparison/", "fig / csv", "The same files as the pages of the main workflow, for the subset."))),
      vst_man_results(mode, "subcluster"),
      vst_man_time(mode, c("sub_select", "sub_norm", "sub_cluster", "sub_markers", "sub_celltype", "sub_plots", "sub_cond"), "all subclustering steps")),

    davis_man_sec("Spatial Analysis > Spatial Statistics", icon_name = "wave-square",
      vst_man_shot(mode, "Spatial_Statistics_menu.png", "Spatial Statistics menu"),
      P("Spatially variable genes with SPARK-X, Moran's I or nnSVG; each sample is tested on its own coordinates and the ranks are averaged."),
      I(paste0("the normalized expression and the tissue coordinates of the ", units, " (Visium Analysis or Subclustering, as chosen in Input data).")),
      H("Controls"),
      vst_man_rows(mode, "svg", list(
        c("Method", "SPARK-X (fast, default), Moran's I (built-in) or nnSVG (most accurate, slow; at most 500 genes)."),
        c("Genes to test (most variable genes)", "Number of variable genes tested."),
        c("Minimum spots/bins expressing a gene", "Genes detected in fewer spots/bins are skipped."),
        c("Spatial neighbours (Moran's I)", "Neighbours of the Moran's I weights (6 for Visium spots)."),
        c("Maximum spots/bins per sample (random subset, 0 = all)", "Large Visium HD samples are tested on a random subset."),
        c("Top genes to plot", "Genes mapped on the tissue."))),
      vst_man_files("Spatial Statistics", list(
        c("Top30_SVG_ranks.jpg", "fig", "The 30 most spatially variable genes with their combined rank."),
        c("Top_SVG_maps.jpg", "fig", "Expression of the top genes on the tissue."),
        c("Spatially_variable_genes.csv", "csv", "One row per gene: <i>mean_rank</i>, <i>mean_score</i>, <i>min_padj</i>, <i>samples_tested</i>, <i>combined_rank</i> and the score in each sample."),
        c("Spatially_variable_genes_per_sample.csv", "csv", "Per sample and gene: <i>score</i>, <i>statistic</i>, <i>pval</i>, <i>padj</i>, <i>rank</i>."))),
      vst_man_results(mode, "svg"),
      vst_man_time(mode, "svg")),

    davis_man_sec("Spatial Analysis > Spatial Domains", icon_name = "draw-polygon",
      vst_man_shot(mode, "Spatial_Domains_menu.png", "Spatial Domains menu"),
      P("Tissue domains from expression and neighbourhood with BANKSY, a built-in BANKSY-style method or BayesSpace (standard Visium only). Domains are saved as 'spatial_domain'."),
      I(paste0("the normalized expression and coordinates of the ", units, "; the cell types or clusters for the composition.")),
      H("Controls"),
      vst_man_rows(mode, "domain", list(
        c("Method", "BANKSY (default), built-in or BayesSpace."),
        c("Spatial weight lambda (higher = smoother domains)", "Weight of the neighbourhood. Visium: 0.2 (cell typing) to 0.8 (domains); Visium HD: 0.8 for tissue domains."),
        c("Spatial neighbours (k_geom)", "Neighbours of each spot/bin (Visium 6; Visium HD 15-30)."),
        c("Clustering resolution (BANKSY)", "Higher = more domains."),
        c("Principal components", "PCs used."),
        c("Integrate samples with Harmony (several samples)", "Finds the same domains in every sample."),
        c("Find domain marker genes", "Marker genes of each domain."),
        c("Compare domains with", "Composition of the domains by cell type or cluster."))),
      vst_man_files("Spatial Domains", list(
        c("Spatial_domains_map.jpg", "fig", "Domains on the tissue of each sample."),
        c("Domain_composition.jpg", "fig", "Cell type (or cluster) composition of each domain."),
        c("Domain_markers_dotplot.jpg", "fig", "Top marker genes of each domain."),
        c("Spots_per_domain.csv", "csv", "Spots/bins of each domain (rows) per sample (columns) and in total."),
        c("Domain_markers.csv", "csv", "Marker genes of each domain (columns as in Markers and DE; <i>cluster</i> = domain)."))),
      vst_man_results(mode, "domain"),
      vst_man_time(mode, "domain")),

    davis_man_sec("Spatial Analysis > Cell Type Deconvolution", icon_name = "chart-pie",
      vst_man_shot(mode, "Cell_Type_Deconvolution_menu.png", "Cell Type Deconvolution menu"),
      P("Estimates the cell type mix of every spot/bin with RCTD (spacexr) and a single-cell reference (.rds with raw counts and a cell type column). Large data are deconvolved on a subset and the rest is labelled from the nearest deconvolved neighbours."),
      I(paste0("the raw counts and coordinates of the ", units, " and a single-cell reference: the example reference, the GSE230207 tumour reference, or your own .rds (the file box appears for <b>Upload my reference</b>).")),
      H("Controls"),
      vst_man_rows(mode, "deconv", list(
        c("Single-cell reference", "Upload my reference, the example reference, or the tumour reference for the GSE230207 example (primary CNS lymphoma, GEO GSE181304)."),
        c("Sp Deconv Ref Column", "Cell type column of the reference (Cell type column of the reference)."),
        c("RCTD mode", "Full (standard 55 um spots, many cell types per spot), Doublet (Visium HD 8 um bins and segmented cells) or Multi (up to 4 types per spot)."),
        c("Minimum UMIs per spot/bin", "Spots/bins with fewer UMIs are not deconvolved."),
        c("Maximum spots/bins to deconvolve (0 = all; the rest are labelled from nearest neighbours)", "Subset size for large Visium HD data."),
        c("CPU cores", "Cores used by RCTD."),
        c("Cell types to map", "Cell types shown as weight maps."))),
      vst_man_files("Cell Type Deconvolution", list(
        c("Dominant_cell_type_map.jpg", "fig", "The cell type with the highest weight in every spot/bin."),
        c("Cell_type_weight_maps.jpg", "fig", "The weight (0-1) of each mapped cell type on the tissue."),
        c("Composition_per_cluster.jpg", "fig", "Mean cell type weights of each cluster."),
        c("Mean_weights_per_cluster.csv", "csv", "One row per cluster, one column per cell type."),
        c("Weights_per_spot.csv", "csv", "One row per spot/bin: <i>cell</i>, <i>sample</i>, <i>dominant_type</i>, <i>source</i> (deconvolved or labelled from neighbours) and the weight of every cell type."))),
      vst_man_results(mode, "deconv"),
      vst_man_time(mode, "deconv")),

    davis_man_sec("Spatial Analysis > Neighborhoods and Niches", icon_name = "circle-nodes",
      vst_man_shot(mode, "Niche_and_Neighborhood_menu.png", "Neighborhoods and Niches menu"),
      P("Niches from the cell type mix of the k nearest neighbours, and a permutation test of cell type co-localization."),
      I(paste0("cell labels of every ", unit, " (predicted cell types, deconvolution or spatial domains) and the coordinates.")),
      H("Controls"),
      vst_man_rows(mode, "niche", list(
        c("Cell labels", "Predicted cell types, deconvolution or spatial domains."),
        c("Neighbours per spot/bin", "k nearest neighbours of each spot/bin."),
        c("Number of niches", "Niches found (k-means)."),
        c("Permutations for co-localization", "Random relabellings for the co-localization z-scores."))),
      vst_man_files("Neighborhoods and Niches", list(
        c("Niches_map.jpg", "fig", "Niches on the tissue."),
        c("Niche_composition.jpg", "fig", "Cell type mix of each niche."),
        c("Cell_type_colocalization.jpg", "fig", "Z-scores of each pair of cell types (positive = found together more often than by chance)."),
        c("Niche_composition.csv", "csv", "One row per niche: spots/bins and the fraction of each cell type."),
        c("Neighbourhood_enrichment.csv", "csv", "Per pair of cell types: <i>observed_pairs</i>, <i>expected_pairs</i>, <i>z_score</i>."))),
      vst_man_results(mode, "niche"),
      vst_man_time(mode, "niche")),

    davis_man_sec("Spatial Analysis > Region and Boundary Analysis", icon_name = "vector-square",
      vst_man_shot(mode, "Region_and_Boundary_Analysis_menu.png", "Region and Boundary Analysis menu"),
      P("Compares regions drawn with the lasso (Region A against B or the rest) or the interface of two groups with their core, with a Wilcoxon test."),
      I(paste0("one sample's ", units, " on the tissue; draw Region A and Region B with the lasso, or choose two groups for the interface.")),
      H("Controls"),
      vst_man_rows(mode, "region", list(
        c("Sample", "Sample whose tissue is shown for drawing."),
        c("How to define regions", "Draw regions with the lasso, or the interface between two groups."),
        c("Colour / group spots by", "Colouring of the spots/bins while drawing (and the groups of the interface)."),
        c("Comparison", "Region A vs Region B (or A interface vs A core), or Region A vs the rest."),
        c("Interface width (um)", "Distance from the boundary that counts as interface."),
        c("log2 fold-change threshold", "Minimum log2 fold change tested."),
        c("Minimum fraction expressing", "Genes expressed in fewer spots/bins of both regions are skipped."))),
      vst_man_files("Region and Boundary Analysis", list(
        c("Regions_map.jpg", "fig", "The regions on the tissue."),
        c("Volcano_plot.jpg", "fig", "log2 fold change against significance of every gene."),
        c("Top_genes_dotplot.jpg", "fig", "Top genes of each region."),
        c("Differential_expression.csv", "csv", "One row per gene: <i>p_val</i>, <i>avg_log2FC</i>, <i>pct.1</i>, <i>pct.2</i>, <i>p_val_adj</i>."),
        c("Spots_per_region.csv", "csv", "Spots/bins of each region per sample and in total."))),
      vst_man_results(mode, "region"),
      vst_man_time(mode, "region")),

    davis_man_sec("Spatial Analysis > Differential Spatial Patterns", icon_name = "code-compare",
      vst_man_shot(mode, "Differential_Spatial_Patterns_menu.png", "Differential Spatial Patterns menu"),
      P("Genes whose spatial pattern changes between conditions (DESpace or the built-in pseudobulk edgeR model). With one condition the page finds genes that differ between the spatial domains instead."),
      I("a spatial structure (spatial domains of Spatial Domains, clusters or cell types) and the groups of Quality Control."),
      H("Controls"),
      vst_man_rows(mode, "dsp", list(
        c("Spatial structure (domains or clusters)", "Spatial domains (run Spatial Domains first), clusters or cell types."),
        c("Method", "DESpace or built-in edgeR pseudobulk."),
        c("Minimum pseudobulk counts per gene", "Genes with fewer counts are skipped."),
        c("Spatial blocks per sample when a condition has one sample", "Pseudo-replicates for single-sample conditions."),
        c("Top genes to plot", "Genes mapped on the tissue."))),
      vst_man_files("Differential Spatial Patterns", list(
        c("Top_genes_maps.jpg", "fig", "The top genes on the tissue of each sample."),
        c("Pseudobulk_by_domain_and_condition.jpg", "fig", "Pseudobulk expression of the top genes per domain and group."),
        c("Gene_level_results.csv", "csv", "One row per gene: <i>logCPM</i>, <i>F</i>, <i>PValue</i>, <i>FDR</i> and the fold changes of the domain and group terms."),
        c("Domain_level_results.csv", "csv", "Per domain and gene: fold change of each group against the first, <i>logCPM</i>, <i>F</i>, <i>PValue</i>, <i>FDR</i>."))),
      vst_man_results(mode, "dsp"),
      vst_man_time(mode, "dsp")),

    davis_man_sec("Spatial Analysis > Spatial CNV", icon_name = "dna",
      vst_man_shot(mode, "Spatial_CNV_menu.png", "Spatial CNV menu"),
      P("Copy number changes inferred from expression along each chromosome (fastCNV or built-in), relative to normal reference cells."),
      I(paste0("the counts of the ", units, " and the groups (cell types or clusters) chosen as the normal reference.")),
      H("Controls"),
      vst_man_rows(mode, "cnv", list(
        c("Method", "fastCNV (human) or built-in (human and mouse)."),
        c("Species", "Human or mouse."),
        c("Groups used to pick the normal reference", "Column used to choose the reference groups."),
        c("Sp Cnv Reference", "Groups expected to be normal (immune, stromal, endothelial)."),
        c("Genes per smoothing window", "Window of neighbouring genes."),
        c("Number of CNV clones", "k-means clones of the CNV profiles."))),
      vst_man_files("Spatial CNV", list(
        c("CNV_score_map.jpg", "fig", "CNV score of every spot/bin on the tissue (higher = more copy number change)."),
        c("CNV_clones_map.jpg", "fig", "CNV clones on the tissue."),
        c("CNV_profile_by_chromosome.jpg", "fig", "Smoothed CNV profile along the chromosomes per group."),
        c("CNV_score_per_spot.csv", "csv", "One row per spot/bin: <i>cell</i>, <i>sample</i>, <i>group</i>, <i>cnv_score</i>, <i>cnv_clone</i>."),
        c("CNV_score_per_group.csv", "csv", "Per group: spots/bins, mean and median CNV score, and whether it was a reference group."))),
      vst_man_results(mode, "cnv"),
      vst_man_time(mode, "cnv")),

    davis_man_sec("Spatial Analysis > Pathway and TF Activity", icon_name = "bolt",
      vst_man_shot(mode, "Pathway_and_TF_Activity_menu.png", "Pathway and TF Activity menu"),
      P("PROGENy pathway or CollecTRI/DoRothEA transcription factor activity with decoupleR, or Hallmark/own gene-set scores, mapped on the tissue."),
      I(paste0("the normalized expression of the ", units, "; the groups for the summary.")),
      H("Controls"),
      vst_man_rows(mode, "activity", list(
        c("Activity", "PROGENy, CollecTRI, DoRothEA, Hallmark or own genes."),
        c("Species", "Human or mouse."),
        c("decoupleR method", "ulm (default), mlm, wsum, ..."),
        c("Summarise by", "Grouping of the heatmap."),
        c("Activities to map", "Most variable activities mapped."))),
      vst_man_files("Pathway and TF Activity", list(
        c("Activity_maps.jpg", "fig", "The most variable activities on the tissue."),
        c("Activity_per_group_heatmap.jpg", "fig", "Mean activity of each pathway / TF per group."),
        c("Activity_per_spot.csv", "csv", "One row per spot/bin (<i>cell</i>, <i>sample</i>), one column per pathway or TF."),
        c("Activity_per_group.csv", "csv", "One row per group: spots/bins and the mean activity of each pathway or TF."))),
      vst_man_results(mode, "activity"),
      vst_man_time(mode, "activity")),

    davis_man_sec("Spatial Analysis > Spatial Gradients", icon_name = "ruler-horizontal",
      vst_man_shot(mode, "Spatial_Gradients_menu.png", "Spatial Gradients menu"),
      P("Distance (um) of every spot/bin to a region (clusters, cell types, domains or niches) and the genes that rise or fall with it (Spearman)."),
      I(paste0("the coordinates and expression of the ", units, " and the groups that form the region.")),
      H("Controls"),
      vst_man_rows(mode, "gradient", list(
        c("Region defined by", "Seurat clusters (default), cell types, domains or niches."),
        c("Sp Gradient Anchor", "Group(s) forming the region."),
        c("Maximum distance from the region (um)", "Spots/bins farther away are not used."),
        c("Distance bins", "Bins of the heatmap."),
        c("Genes to test (most variable genes)", "Variable genes tested."),
        c("Top genes to plot (each direction)", "Genes shown as trends."))),
      vst_man_files("Spatial Gradients", list(
        c("Distance_from_region_map.jpg", "fig", "Distance of every spot/bin to the region on the tissue."),
        c("Gene_trends.jpg", "fig", "Expression of the top rising and falling genes against the distance."),
        c("Distance_bin_heatmap.jpg", "fig", "Mean expression of the top genes per distance bin."),
        c("Gradient_genes.csv", "csv", "One row per gene: <i>spearman_r</i>, <i>pval</i>, <i>padj</i>, <i>direction</i>, mean expression in the region, in the nearest and in the farthest bin."))),
      vst_man_results(mode, "gradient"),
      vst_man_time(mode, "gradient")),

    davis_man_sec("Advanced Analysis > Gene Network", icon_name = "share-nodes",
      vst_man_shot(mode, "Gene_Network_menu.png", "Gene Network menu"),
      P("Correlation network of the top marker genes of each cluster."),
      I("the markers and clusters (or cell types) of Visium Analysis or Subclustering."),
      H("Controls"),
      vst_man_rows(mode, "network", list(
        c("Select the celltype method", "Seurat clusters or cell types."),
        c("Correlation method", "Spearman (default) or Pearson."))),
      vst_man_files("Gene Network", list(
        c("Cluster_based_correlation_network_plot.jpg", "fig", "Network of the clusters (or cell types) linked by the correlation of their mean expression."),
        c("Cluster_based_correlation_matrix_plot.jpg", "fig", "The correlation matrix."),
        c("Cluster_based_correlation_table.csv", "csv", "The correlation of every pair of clusters (square matrix)."))),
      vst_man_results(mode, "network"),
      vst_man_time(mode, "network")),

    davis_man_sec("Advanced Analysis > GO Enrichment", icon_name = "sitemap",
      vst_man_shot(mode, "GO_Terms_menu.png", "GO Enrichment menu"),
      P("Gene Ontology over-representation of the marker genes of the selected cluster(s) (clusterProfiler)."),
      I("the marker genes of a cluster (Markers and DE of Visium Analysis or Subclustering)."),
      H("Controls"),
      vst_man_rows(mode, "go", list(
        c("Select the celltype method", "Seurat clusters or cell types."),
        c("Organism", "Human or mouse."),
        c("Ontology", "BP (biological process), MF (molecular function), CC (cellular component) or ALL."),
        c("pAdjustMethod", "Multiple-testing correction."),
        c("p_val_adj", "Adjusted p-value cut-off of the marker genes."),
        c("pvalueCutoff", "Term p-value cut-off."),
        c("qvalueCutoff", "Term q-value cut-off."),
        c("Minimal size of genes", "Minimum genes per GO term (the app now uses 3 by default)."),
        c("Maximal size of genes", "Maximum genes per GO term."),
        c("Terms to show", "Terms in the plot."))),
      vst_man_files("GO Enrichment", list(
        c("GO_terms_plot.jpg", "fig", "The top terms in the chosen Visualization (dot, bar, ...)."),
        c("GO_terms_summary_table.csv", "csv", "One row per term: <i>ID</i>, <i>Description</i>, <i>GeneRatio</i>, <i>BgRatio</i>, <i>FoldEnrichment</i>, <i>pvalue</i>, <i>p.adjust</i>, <i>qvalue</i>, <i>geneID</i> (genes, / separated), <i>Count</i>."),
        c("All plot variants/", "fig", "Every Visualization style of the same terms."))),
      vst_man_results(mode, "go"),
      vst_man_time(mode, "go")),

    davis_man_sec("Advanced Analysis > Pathway Analysis", icon_name = "diagram-project",
      vst_man_shot(mode, "Pathway_Analysis_menu.png", "Pathway Analysis menu"),
      P("KEGG, Reactome or WikiPathways over-representation of the marker genes (offline MSigDB gene sets)."),
      I("the marker genes of a cluster, as for GO Enrichment."),
      H("Controls"),
      vst_man_rows(mode, "pathway", list(
        c("Pathway database", "KEGG, Reactome or WikiPathways."),
        c("Organism", "Human or mouse."),
        c("pvalueCutoff", "Pathway p-value cut-off."),
        c("Minimal size of genes", "Minimum genes per pathway (3 by default)."),
        c("Terms to show", "Pathways in the plot."))),
      vst_man_files("Pathway Analysis", list(
        c("Pathway_plot.jpg", "fig", "The top pathways in the chosen Visualization."),
        c("Pathway_summary_table.csv", "csv", "One row per pathway, with the columns of the GO table."),
        c("All plot variants/", "fig", "Every Visualization style."))),
      vst_man_results(mode, "pathway"),
      vst_man_time(mode, "pathway")),

    davis_man_sec("Advanced Analysis > GSEA", icon_name = "chart-line",
      vst_man_shot(mode, "GSEA_menu.png", "GSEA menu"),
      P("Gene set enrichment analysis of the ranked genes of a cluster against MSigDB collections (fgsea)."),
      I("all genes of a cluster ranked by fold change (Markers and DE)."),
      H("Controls"),
      vst_man_rows(mode, "gsea", list(
        c("Collection (from MSigDB)", "Hallmark, curated (C2), GO (C5), ..."),
        c("ScoreType", "std, pos or neg."),
        c("Minimal size of genes", "Minimum genes per set (3 by default)."),
        c("Maximal size of genes", "Maximum genes per set."),
        c("Number of permutations", "Permutations of the p-values."),
        c("Gene sets to show", "Sets in the plot."))),
      vst_man_files("GSEA", list(
        c("GSEA_plot.jpg", "fig", "The top gene sets in the chosen Visualization (NES and significance)."),
        c("GSEA_summary_table.csv", "csv", "One row per gene set: <i>pathway</i>, <i>pval</i>, <i>padj</i>, <i>ES</i>, <i>NES</i>, <i>size</i>, <i>leadingEdge</i> (genes that drive the enrichment)."),
        c("All plot variants/", "fig", "Every Visualization style."))),
      vst_man_results(mode, "gsea"),
      vst_man_time(mode, "gsea")),

    davis_man_sec("Advanced Analysis > Cell-Cell Communication", icon_name = "comments",
      vst_man_shot(mode, "Cell-Cell_Communication1_menu.png", "Communication inference"),
      vst_man_shot(mode, "Cell-Cell_Communication2_menu.png", "Selected pathway visualization"),
      P("CellChat with spatial distance constraints: interaction numbers and strengths, signalling roles, communication patterns and single pathways on the tissue."),
      I("the clusters or cell types with the normalized expression and the coordinates (CellChatDB of the organism)."),
      H("Controls"),
      vst_man_rows(mode, "cellchat", list(
        c("Organism", "Human or mouse CellChatDB."),
        c("Methods for computing the average gene expression per cell group", "truncatedMean (default) or triMean."),
        c("Trim fraction for truncatedMean (lower it, e.g. 0.05, for sparse Visium HD bins)", "Trim of truncatedMean."),
        c("Threshold of p-values", "Interactions kept."),
        c("Minmum number of cells required in each cell group for cell-cell communication", "Groups with fewer cells are dropped."),
        c("Communication pattern k-value", "Number of communication patterns."))),
      vst_man_files("Cell-Cell Communication", list(
        c("Communication Inference/Number_of_interactions_circle_plot.jpg, Interaction_weights_or_strength_circle_plot.jpg", "fig", "Number and strength of the interactions between groups."),
        c("Communication Inference/Interactions_heatmap.jpg", "fig", "Interactions between every pair of groups."),
        c("Communication Inference/Signaling_patterns.jpg, Communication_patterns.jpg", "fig", "Outgoing and incoming signalling roles and the communication patterns."),
        c("Communication Inference/CellChat_summary_table.csv", "csv", "One row per ligand-receptor pair and pair of groups: <i>source</i>, <i>target</i>, <i>ligand</i>, <i>receptor</i>, <i>prob</i>, <i>pval</i>, <i>interaction_name</i>, <i>pathway_name</i>, <i>annotation</i>, <i>evidence</i>."),
        c("Communication Inference/CellChat_signaling_pathways.csv", "csv", "The signalling pathways found."),
        c("Selected Pathway Visualization/Selected_pathway_circle_plot.jpg, _chord_plot.jpg, _hierarchy_plot.jpg, _heatmap.jpg", "fig", "The selected pathway between the groups."),
        c("Selected Pathway Visualization/Network_analysis_contribution_bar_plot.jpg, Bubble_plot.jpg, Gene_expression_plot.jpg, Interactions_spatial_plot.jpg", "fig", "Contribution of each ligand-receptor pair, their probabilities, expression of the pathway genes, and the interactions on the tissue."),
        c("Selected Pathway Visualization/Selected_pathway_interaction_table.csv", "csv", "The interactions of the selected pathway (columns as above)."))),
      vst_man_results(mode, "cellchat"),
      vst_man_time(mode, c("cellchat", "cellchat_path"))),

    davis_man_sec("Advanced Analysis > Trajectory and Pseudotime Analysis", icon_name = "route",
      vst_man_shot(mode, "Trajectory1_menu.png", "Build Trajectory"),
      vst_man_shot(mode, "Trajectory2_menu.png", "Pseudotime Ordering"),
      vst_man_shot(mode, "Trajectory3_menu.png", "Pseudotime Feature Analysis"),
      vst_man_shot(mode, "Trajectory4_menu.png", "Pseudotime Gene Plots"),
      P("Monocle 3: learns the trajectory graph on the UMAP, orders the cells in pseudotime from a root cluster, finds genes that change along the trajectory and plots them on UMAP and tissue."),
      I("the UMAP and clusters (or cell types) of Visium Analysis or Subclustering; choose the root group in step 2."),
      H("Controls"),
      vst_man_rows(mode, "traj_build", list(
        c("use_partition", "Learn one graph per partition (Yes) or one graph through all cells."),
        c("close_loop", "Allow closed loops in the graph."),
        c("label_branch_points", "Mark branch points."),
        c("neighbor_graph", "Principal graph or KNN for the test of genes along the trajectory (Moran's I)."),
        c("No. of genes to display", "Genes plotted along pseudotime."))),
      vst_man_files("Trajectory and Pseudotime Analysis", list(
        c("Build Trajectory/Trajectory_plot.jpg", "fig", "The principal graph on the UMAP with branch points, roots and leaves."),
        c("Pseudotime Ordering/Cells_in_pseudotime.jpg, Cells_ordered_by_Monocle3_pseudotime.jpg", "fig", "Pseudotime on the UMAP and per group."),
        c("Pseudotime Feature Analysis/FeaturePlot_with_pseudotime.jpg, Spatial_plot_with_pseudotime.jpg", "fig", "Pseudotime on the UMAP and on the tissue."),
        c("Pseudotime Feature Analysis/Genes_that_change_as_a_function_of_pseudotime.csv", "csv", "One row per gene: <i>status</i>, <i>p_value</i>, <i>morans_test_statistic</i>, <i>morans_I</i>, <i>gene_short_name</i>, <i>q_value</i>."),
        c("Pseudotime Gene Plots/FeaturePlot_with_pseudotime_for_selected_genes.jpg, ..._with_spatial_images.jpg", "fig", "The selected genes on the UMAP and on the tissue."))),
      vst_man_results(mode, "traj"),
      vst_man_time(mode, c("traj_build", "traj_order", "traj_feat", "traj_heat"), "all four steps")),

    davis_man_sec("Advanced Analysis > Co-expression Network Analysis", icon_name = "circle-nodes",
      vst_man_shot(mode, "Co-expression_Network_Analysis_menu.png", "Co-expression Network Analysis menu"),
      P("hdWGCNA: metacells, soft power, co-expression modules, hub genes and module scores on UMAP and tissue."),
      I("the normalized expression with the clusters or cell types (metacells are built within each group)."),
      H("Controls"),
      vst_man_rows(mode, "coexp", list(
        c("Network Type", "signed (default) or unsigned."),
        c("Nearest-neighbors parameter (k)", "Neighbours of the metacells."),
        c("Maximum target number of metacells to construct", "Metacells built."),
        c("Show top N hub genes", "Hub genes per module."))),
      vst_man_files("Co-expression Network Analysis", list(
        c("Soft_power_threshold_plots.jpg", "fig", "Scale-free fit and connectivity of each soft power (the chosen power is the first above the fit threshold)."),
        c("Module_ranked_by_eigengene_based_connectivity_kME.jpg", "fig", "Genes of each module ranked by kME (hub genes on top)."),
        c("Module_feature_plots.jpg, Module_feature_plots_with_spatial_image.jpg", "fig", "Module scores on the UMAP and on the tissue."),
        c("Module_with_Seurat_dot_plot.jpg, UMAP_plot.jpg", "fig", "Module scores per group, and the UMAP of the hub genes."),
        c("Soft_power_threshold_table.csv", "csv", "Per power: <i>SFT.R.sq</i>, <i>slope</i>, <i>truncated.R.sq</i>, mean, median and max connectivity."),
        c("Module_assignment_table.csv", "csv", "One row per gene: <i>module</i>, <i>color</i> and the kME of every module."),
        c("Top_N_hub_genes.csv", "csv", "Columns <i>gene_name</i>, <i>module</i>, <i>kME</i>."))),
      vst_man_results(mode, "coexp"),
      vst_man_time(mode, "coexp")),

    davis_man_sec("Advanced Analysis > TF Regulatory Network Analysis", icon_name = "project-diagram",
      vst_man_shot(mode, "TF_Regulatory_NetworkAnalysis_menu.png", "TF network"),
      vst_man_shot(mode, "TF_Regulatory_NetworkAnalysis2_menu.png", "Selected TF"),
      vst_man_shot(mode, "TF_interest_menu.png", "TF of interest"),
      P("hdWGCNA transcription factor regulatory networks (XGBoost on motif-based TF-target pairs) and regulon scores; then the network and targets of one TF."),
      I("the co-expression modules of Co-expression Network Analysis (run it first) and the TF motifs of the organism."),
      H("Controls"),
      vst_man_rows(mode, "tf", list(
        c("Organism", "Human or mouse."),
        c("max_depth", "XGBoost tree depth."),
        c("eta", "XGBoost learning rate."),
        c("Threshold for regulatory score", "Minimum TF-gene score."),
        c("The number of top TFs to keep for each gene", "Top regulators per gene."))),
      vst_man_rows(mode, "tf_target", list(
        c("TF of interest", "TF whose network and targets are shown (step 2)."),
        c("Number of top and bottom target genes", "Targets shown."))),
      vst_man_files("TF Regulatory Network Analysis", list(
        c("Module_regulatory_network_plot_both.jpg, _positive.jpg, _negative.jpg, _module_UMAP.jpg", "fig", "Regulatory network between the modules (positive, negative or both) and the module UMAP."),
        c("TF_network_table.csv", "csv", "One row per TF-target pair: <i>tf</i>, <i>gene</i>, <i>Gain</i>, <i>Cover</i>, <i>Frequency</i> (XGBoost importance) and <i>Cor</i> (correlation)."),
        c("table_data2.csv, table_data4.csv, table_data5.csv", "csv", "The TFs of the network, and the positive and negative regulon scores of every spot/bin (rows) and TF (columns)."),
        c("Selected TF/Feature_plot_of_selected_TF.jpg, ..._with_spatial_image.jpg", "fig", "Expression of the TF of interest on the UMAP and on the tissue."),
        c("Selected TF/TF_network_plot_positive.jpg, _negative.jpg, _both.jpg", "fig", "Network of the TF with its positive and negative targets."),
        c("Selected TF/Top_target_genes_within_TF_regulons.jpg", "fig", "Top and bottom targets of the TF."))),
      vst_man_results(mode, "tf"),
      vst_man_time(mode, c("tf", "tf_target"))),

    davis_man_sec("Run Log and Bulk Downloads", icon_name = "file-zipper",
      vst_man_shot(mode, "Run_log_menu.png", "Run Log"),
      vst_man_shot(mode, "Bulk_Downloads_menu.png", "Bulk Downloads"),
      P("The Run Log shows every step with its parameters, the live console, memory messages (results of earlier steps moved to disk) and the time each step took. Bulk Downloads exports every completed figure and table (one folder per menu, every plot variant) and the processed Seurat object of any step."),
      I("every completed step; nothing else is needed. The ZIP is built on the server and the download starts on its own when it is ready (the button is greyed meanwhile; <b>Download the ZIP again</b> fetches it again)."),
      H("Controls"),
      davis_man_params(list(
        c("Image format", "JPG (default), PNG, TIFF, BMP, or vector PDF, SVG, EPS, PS.", ""),
        c("Image resolution (dpi)", "72-600 (default 300) for the raster formats.", ""),
        c("Also include every plot variant", "Adds the 'All plot variants' folders (every label option and plot type); untick for a smaller, faster ZIP.", ""),
        c("Processed Seurat object - Analysis step", "Step whose object is written (.RDS, reloadable with Data Upload).", ""),
        c("Per-cell data", "AnnData (.h5ad), 10x matrices (.mtx.gz) and / or a cell table (.csv) of the selected step.", "")),
        value_label = ""),
      H("Output files"),
      davis_man_files(list(
        c("VisiumFlow_bulk_results_&lt;date&gt;_&lt;time&gt;.zip", "ZIP", "One folder per completed page (the files listed in each section above)."),
        c("RUN_REPORT.txt", "Text", "Every step with its status, start and end time and all its settings."),
        c("CONSOLE_LOG.txt", "Text", "The live console of the Run Log (R output, warnings, memory messages)."),
        c("EXPORT_LOG.txt", "Text", "Every file written, and every output that could not be written with the reason."),
        c("Run Log/run-log.csv", "Table (CSV)", "<i>run_id</i>, <i>started_at</i>, <i>finished_at</i>, <i>section</i>, <i>action</i>, <i>status</i>, <i>parameters</i>, <i>message</i>."),
        c("Session Info/session-info.txt", "Text", "R version, operating system and the version of every package used."),
        c("&lt;step file name&gt;.RDS", "RDS", "Processed Seurat object (Bulk Downloads > Processed Seurat object)."))))
  )
}

vst_man_runtime_table <- function(mode) {
  t <- VST_MANUAL_RUNS[[mode]]$times
  lab <- c(load = "Data Upload", qc = "Quality Control", norm = "Normalization and PCA", cluster = "Clustering and UMAP",
           markers = "Markers and DE", celltype = "Cell Annotation", geneplots = "Gene Plots", cond = "Condition Comparison",
           svg = "Spatial Statistics",
           domain = "Spatial Domains", deconv = "Cell Type Deconvolution", niche = "Neighborhoods and Niches",
           region = "Region and Boundary Analysis", dsp = "Differential Spatial Patterns", cnv = "Spatial CNV",
           activity = "Pathway and TF Activity", gradient = "Spatial Gradients", network = "Gene Network",
           go = "GO Enrichment", pathway = "Pathway Analysis", gsea = "GSEA", cellchat = "Cell-Cell Communication",
           cellchat_path = "Cell-Cell Communication (selected pathway)", traj_build = "Trajectory: build",
           traj_order = "Trajectory: pseudotime ordering", traj_feat = "Trajectory: feature analysis",
           traj_heat = "Trajectory: gene plots", coexp = "Co-expression Network Analysis",
           tf = "TF Regulatory Network Analysis", tf_target = "TF Regulatory Network (target genes)",
           sub_select = "Subclustering: cell selection", sub_norm = "Subclustering: normalization",
           sub_cluster = "Subclustering: clustering", sub_markers = "Subclustering: markers",
           sub_celltype = "Subclustering: cell annotation", sub_plots = "Subclustering: gene plots",
           sub_cond = "Subclustering: condition comparison")
  keys <- intersect(names(lab), names(t))
  rows <- lapply(keys, function(k) c(lab[[k]], vst_man_secs(as.numeric(t[[k]])), ""))
  rows[[length(rows) + 1L]] <- c("<b>All steps</b>", paste0("<b>", vst_man_secs(sum(as.numeric(t[keys]), na.rm = TRUE)), "</b>"), "one run of every page")
  davis_man_runtime(rows, head = c("Step", VST_MANUAL_MODES[[mode]]$run, ""))
}

vst_manual_mode_ui <- function(mode) {
  m <- VST_MANUAL_MODES[[mode]]
  shiny::tagList(
    shiny::fluidRow(shinydashboard::box(width = 12, status = "info", solidHeader = TRUE,
      title = paste(m$label, "- reference run"),
      davis_man_p(shiny::HTML(paste0("<b>Data:</b> ", m$data))),
      davis_man_p("The values in the 'Reference run' columns are the settings of this run, read from its Run Log; the figures are from its Bulk Downloads ZIP. Times are those of the computer of the run; with more spots/bins or samples they grow roughly in proportion."),
      davis_man_p("Each section shows the menu of the page, what the page does, what it works on (Input), every control with how to choose it and the value used, the files it adds to the Bulk Downloads ZIP with their format and contents, example figures and the time it took. 'Input and output formats' (first section) describes the files the app reads and writes."),
      davis_man_tip("Work through the menus in order: a page stays locked (greyed, with a lock) until the step it needs has finished. Spatial Analysis and Advanced Analysis open after Cell Annotation and then run independently of each other."),
      shiny::tags$details(style = "margin-top:8px",
        shiny::tags$summary(style = "cursor:pointer; font-weight:600", "Approximate time of every step"),
        vst_man_runtime_table(mode)))),
    shiny::fluidRow(vst_man_sections(mode))
  )
}

vst_manual_ui <- function() {
  davis_man_page("VisiumFlow",
    intro = paste("Visium and Visium HD spatial transcriptomics: data upload, QC, normalization, clustering, markers,",
                  "cell annotation, subclustering, spatial statistics and domains, deconvolution, niches, CNV,",
                  "gradients, enrichment, cell-cell communication, trajectories and gene networks."),
    tabs = list(
      "Visium HD" = vst_manual_mode_ui("hd"),
      "Visium HD Bin data" = vst_manual_mode_ui("bin"),
      "Visium HD Segmented data" = vst_manual_mode_ui("seg")),
    id = "vst_manual_tabs", selected = "Visium HD")
}
