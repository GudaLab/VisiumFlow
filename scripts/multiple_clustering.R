datainput_multiple_clustering <- function(index_multiple_clustering_input, index_multiple_sample_normalization_method, index_m_clustering1, index_m_clustering2, index_m_clustering3, index_m_clustering4, index_m_clustering5, index_m_clustering6, index_m_clustering7, index_m_clustering8, index_m_clustering9, index_m_clustering10, index_m_clustering11, index_m_clustering12, index_m_clustering_sketch = "auto", index_m_clustering_sketch_cells = 50000){
  get_reductions <- function(object) {
    tryCatch(Seurat::Reductions(object), error = function(e) character(0))
  }
  pick_clustering_reduction <- function(object) {
    if ("harmony" %in% get_reductions(object)) "harmony" else "pca"
  }
  safe_dims <- function(object, reduction, requested_dims) {
    requested_dims <- as.integer(requested_dims)
    if (is.na(requested_dims) || requested_dims < 1) requested_dims <- 1
    embeddings <- tryCatch(Seurat::Embeddings(object, reduction = reduction), error = function(e) NULL)
    available_dims <- if (is.null(embeddings)) requested_dims else ncol(embeddings)
    seq_len(max(1, min(requested_dims, available_dims)))
  }

  index_m_clustering5 <- as.numeric(index_m_clustering5)
  index_m_clustering10 <- as.logical(index_m_clustering10)
  index_m_clustering12 <- as.logical(index_m_clustering12)
  label_size <- ifelse(as.logical(index_m_clustering10) | as.logical(index_m_clustering12), 3.5, 0)
  clustering_reduction <- pick_clustering_reduction(index_multiple_clustering_input)
  neighbor_dims <- safe_dims(index_multiple_clustering_input, clustering_reduction, index_m_clustering1)
  
  # Sketch-based clustering for large Visium HD data (scripts/sketch_clustering.R)
  sketch_mode <- if (is.null(index_m_clustering_sketch) || !length(index_m_clustering_sketch)) "auto" else as.character(index_m_clustering_sketch[[1]])
  sketch_cells <- suppressWarnings(as.integer(index_m_clustering_sketch_cells))
  if (!length(sketch_cells) || is.na(sketch_cells[1]) || sketch_cells[1] < 1000) sketch_cells <- 50000L
  use_sketch <- identical(sketch_mode, "on") ||
    (identical(sketch_mode, "auto") && ncol(index_multiple_clustering_input) > sketch_cells)
  if (use_sketch) {
    source_app_script("scripts/sketch_clustering.R")
    multiple_sample_clustering <- vst_sketch_cluster(
      index_multiple_clustering_input, reduction = clustering_reduction, dims = neighbor_dims,
      k_param = index_m_clustering2, n_trees = index_m_clustering3, resolution = index_m_clustering4,
      algorithm = index_m_clustering5, n_sketch = sketch_cells, dimred = index_m_clustering6,
      umap_dims = safe_dims(index_multiple_clustering_input, clustering_reduction, index_m_clustering7),
      umap_neighbors = index_m_clustering8, umap_min_dist = index_m_clustering9,
      tsne_dims = safe_dims(index_multiple_clustering_input, clustering_reduction, index_m_clustering11)
    )
  } else {
    multiple_sample_clustering<- FindNeighbors(index_multiple_clustering_input, reduction = clustering_reduction, dims = neighbor_dims , k.param = index_m_clustering2, n.trees = index_m_clustering3)
    multiple_sample_clustering<- FindClusters(multiple_sample_clustering, resolution = index_m_clustering4, algorithm = index_m_clustering5)
  }
    if (index_m_clustering6 == "umap")
    { 
   umap_dims <- safe_dims(multiple_sample_clustering, clustering_reduction, index_m_clustering7)
   if (!use_sketch) multiple_sample_clustering<- RunUMAP(multiple_sample_clustering, reduction = clustering_reduction, dims = umap_dims, n.neighbors = index_m_clustering8, min.dist = index_m_clustering9)
   plots16 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, group.by = "seurat_clusters")
   plots17 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, group.by = "condition")
   plots18 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, group.by = "orig.ident")
   plots22 <-SpatialDimPlot(multiple_sample_clustering, label = index_m_clustering10)
   #spatial_cells <- CellsByIdentities(multiple_sample_clustering)
   #plots23 <-SpatialDimPlot(multiple_sample_clustering, images = "TME_cold", label = FALSE, cells.highlight = spatial_cells[setdiff(names(spatial_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T) + NoLegend()
   plots24 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, raster=FALSE, group.by = "seurat_clusters", split.by= "condition", ncol = 6)
   plots25 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, raster=FALSE, group.by = "seurat_clusters", split.by= "orig.ident", ncol = 6)
   plots26 <-DimPlot(multiple_sample_clustering, reduction = "umap", label = index_m_clustering10, raster=FALSE, group.by = "condition", split.by= "seurat_clusters", ncol = 6)
  }
    else if (index_m_clustering6 == "tsne")
    {
      tsne_dims <- safe_dims(multiple_sample_clustering, clustering_reduction, index_m_clustering11)
      if (!use_sketch) multiple_sample_clustering<- RunTSNE(multiple_sample_clustering, reduction = clustering_reduction, dims = tsne_dims)
      plots16 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering12, group.by = "seurat_clusters")
      plots17 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering12, group.by = "condition")
      plots18 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering12, group.by = "orig.ident")
      plots22 <-SpatialDimPlot(multiple_sample_clustering, label = index_m_clustering10)
	  #spatial_cells <- CellsByIdentities(multiple_sample_clustering)
      #plots23 <-SpatialDimPlot(multiple_sample_clustering, images = "TME_cold", label = FALSE, cells.highlight = spatial_cells[setdiff(names(spatial_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T) + NoLegend()
      plots24 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering10, raster=FALSE, group.by = "seurat_clusters", split.by= "condition", ncol = 6)
      plots25 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering10, raster=FALSE, group.by = "seurat_clusters", split.by= "orig.ident", ncol = 6)
	  plots26 <-DimPlot(multiple_sample_clustering, reduction = "tsne", label = index_m_clustering10, raster=FALSE, group.by = "condition", split.by= "seurat_clusters", ncol = 6)
  }
    #cell_couts_in_custer
    multiple_sample_clustering_cell_couts_in_custer <- table(multiple_sample_clustering@meta.data$seurat_clusters) %>% as.data.table
    colnames(multiple_sample_clustering_cell_couts_in_custer) <- c("Clusters", "Counts")
    
    plots19 <- ggplot(multiple_sample_clustering@meta.data, aes(seurat_clusters, fill = seurat_clusters)) +
      geom_bar(stat="count", position = position_dodge())+
      geom_text(stat='count', aes(label=after_stat(count)), vjust=-0.5, position = position_dodge(0.9), size=label_size)+
      theme(panel.background = element_blank(), panel.border=element_rect(fill=NA),panel.grid.major = element_blank(),panel.grid.minor = element_blank(),strip.background=element_blank(), plot.margin=unit(c(1,1,1,1),"line")) +
      theme(axis.text.x=element_blank())+ guides(fill=guide_legend(title="Cell count"))+
      theme(axis.text.x = element_text(angle = 90, vjust = 1))
    
    #cell_couts_in_custer_for_each_condition
    multiple_sample_clustering_cell_couts_in_condition <- multiple_sample_clustering@meta.data %>% as.data.table
    multiple_sample_clustering_total_cell_couts_in_custer_for_each_condition <- data.frame(t(multiple_sample_clustering_cell_couts_in_condition[, .N, by = c("condition", "seurat_clusters")] %>% dcast(., condition ~ seurat_clusters, value.var = "N"))) %>%  tibble::rownames_to_column(var = "condition") %>% `colnames<-`(.[1, ]) %>%  .[-1, ]
    
    plots20 <- ggplot(multiple_sample_clustering@meta.data, aes(seurat_clusters, fill = condition)) +
      geom_bar(stat="count")+
      geom_text(stat='count', aes(label=after_stat(count)), position = position_stack(vjust = 0.5), size=label_size)+
      theme(panel.background = element_blank(), panel.border=element_rect(fill=NA),panel.grid.major = element_blank(),panel.grid.minor = element_blank(),strip.background=element_blank(), plot.margin=unit(c(1,1,1,1),"line")) +
      theme(axis.text.x=element_blank())+ guides(fill=guide_legend(title="Condition"))+
      theme(axis.text.x = element_text(angle = 90, vjust = 1))
    
    #cell_couts_in_custer_for_each_samples
    multiple_sample_clustering_cell_couts_in_samples <- multiple_sample_clustering@meta.data %>% as.data.table
    multiple_sample_clustering_total_cell_couts_in_custer_for_each_samples <- data.frame(t(multiple_sample_clustering_cell_couts_in_samples[, .N, by = c("orig.ident", "seurat_clusters")] %>% dcast(., orig.ident ~ seurat_clusters, value.var = "N"))) %>%  tibble::rownames_to_column(var = "Clusters") %>% `colnames<-`(.[1, ]) %>%  .[-1, ]
    colnames(multiple_sample_clustering_total_cell_couts_in_custer_for_each_samples)[1] <- "Clusters"
    
    plots21 <- ggplot(multiple_sample_clustering@meta.data, aes(seurat_clusters, fill = orig.ident)) +
      geom_bar(stat="count")+
      geom_text(stat='count', aes(label=after_stat(count)), position = position_stack(vjust = 0.5), size=label_size)+
      theme(panel.background = element_blank(), panel.border=element_rect(fill=NA),panel.grid.major = element_blank(),panel.grid.minor = element_blank(),strip.background=element_blank(), plot.margin=unit(c(1,1,1,1),"line")) +
      theme(axis.text.x=element_blank())+ guides(fill=guide_legend(title="Clusters"))+
      theme(axis.text.x = element_text(angle = 90, vjust = 1))
        
    cluster_type = "seurat_clusters"
	 # Load required package
  library(patchwork)
  
   # Define the target identities (TME_cold and TME_hot)
  target_idents <- unique(multiple_sample_clustering$orig.ident)
  
  # Create an empty list to store plots
  plot_list <- list()

  # The image of a sample: its cells are drawn from the whole object on that
  # image, without subset() -- a subset is a full copy of the sample's data
  # and the plot would keep it (Visium HD: gigabytes per sample).
  vst_image_of_cells <- function(object, cells) {
    imgs <- tryCatch(SeuratObject::Images(object), error = function(e) character(0))
    if (!length(imgs)) return(NULL)
    n <- vapply(imgs, function(im) length(intersect(SeuratObject::Cells(object[[im]]), cells)), integer(1))
    if (!any(n > 0L)) return(NULL)
    imgs[which.max(n)]
  }
  
  # Loop through the target identities and generate SpatialDimPlot
  for (i in seq_along(target_idents)) {
    ident <- target_idents[i]  # Get the current ident
    ident_cells <- colnames(multiple_sample_clustering)[as.character(multiple_sample_clustering$orig.ident) == ident]
    ident_image <- vst_image_of_cells(multiple_sample_clustering, ident_cells)
    
    # Print message for debugging
    print(paste("Generating plot for:", ident))
    
    spatial_cells <- CellsByIdentities(multiple_sample_clustering, cells = ident_cells)
    # Generate SpatialDimPlot with facet highlighting (the sample's own image)
    plot_list[[i]] <- SpatialDimPlot(multiple_sample_clustering, images = ident_image, label = FALSE, 
                                     cells.highlight = spatial_cells[setdiff(names(spatial_cells), "NA")], 
                                     cols.highlight = c("#FFFF00", "grey50"), 
                                     facet.highlight = TRUE) + NoLegend()
  }
  
  # Combine plots vertically using patchwork
  plots23 <- wrap_plots(plot_list, ncol = 1)  # Stack vertically
  
  # Print the combined plot
  # plots23 <- combined_plot
  
 # if (index_multiple_sample_normalization_method == "LogNormalize"){
#	DefaultAssay(multiple_sample_clustering) <- "Spatial"
 #   multiple_sample_clustering <- JoinLayers(multiple_sample_clustering)
 # }
 # else if (index_multiple_sample_normalization_method == "SCTransform"){
 # multiple_sample_clustering <- PrepSCTFindMarkers(multiple_sample_clustering, assay = "SCT", verbose = TRUE)
 # }
 #multiple_sample_clustering <- JoinLayers(multiple_sample_clustering) 
  return(list(plot1 = plots16, plot2 = plots19, plot3 = plots17, plot4 = plots20, plot5 = plots18, plot6 = plots21, data1 = multiple_sample_clustering_cell_couts_in_custer, data2 = multiple_sample_clustering_total_cell_couts_in_custer_for_each_condition, data3 = multiple_sample_clustering_total_cell_couts_in_custer_for_each_samples, data4 = multiple_sample_clustering, data5 = unique(multiple_sample_clustering@meta.data$seurat_clusters), data6 = max(as.numeric(multiple_sample_clustering@meta.data$seurat_clusters)), data7 = unique(multiple_sample_clustering@meta.data$condition), text_summary=cluster_type, plot7 = plots22, plot8 = plots23, plot9 = plots24, plot10 = plots25, plot11 = plots26))
  
}
