source_app_script("scripts/spatial_utils.R")  # vst_sp_coords(): coordinates in microns
datainput_single_multiple_sample_cellchat1<- function(index_multiple_sample_cellchat1_input, index_subclustering_multiple_sample_cellchat1_input, index_multiple_sample_cellchat1_input2, index_subclustering_multiple_sample_cellchat1_input2, index_multiple_sample_normalization_method_cellchat1, index_subclustering_multiple_sample_normalization_method_cellchat1, index_s_cellchat1, index_s_cellchat2, index_s_cellchat3, index_s_cellchat4, index_s_cellchat5, index_s_cellchat6, index_s_cellchat7, index_s_cellchat8, index_s_cellchat9, index_s_cellchat10, index_s_cellchat13, index_s_cellchat14, index_s_cellchat15, index_s_cellchat16, index_s_cellchat17, index_s_cellchat18 = 0.1){
  suppressPackageStartupMessages(require("ggalluvial", character.only = TRUE, quietly = TRUE))
  index_s_cellchat10 <- as.logical(index_s_cellchat10)
  index_s_cellchat13 <- as.logical(index_s_cellchat13)
  index_s_cellchat16 <- as.logical(index_s_cellchat16)
  index_s_cellchat9 <- suppressWarnings(as.integer(index_s_cellchat9))
  if (is.na(index_s_cellchat9) || index_s_cellchat9 < 1) {
    index_s_cellchat9 <- 2L
  }
  index_s_cellchat18 <- suppressWarnings(as.numeric(index_s_cellchat18))
  if (!length(index_s_cellchat18) || !is.finite(index_s_cellchat18) || index_s_cellchat18 < 0 || index_s_cellchat18 >= 0.5) {
    index_s_cellchat18 <- 0.1
  }

  make_info_plot <- function(label_text) {
    ggplot2::ggplot(data.frame(x = 1, y = 1, label = label_text), ggplot2::aes(x = x, y = y, label = label)) +
      ggplot2::geom_text(lineheight = 1.1, size = 4) +
      ggplot2::theme_void() +
      ggplot2::xlim(0.5, 1.5) +
      ggplot2::ylim(0.5, 1.5)
  }

  scale_pattern_matrix <- function(mat, margin = c("r1", "c1")) {
    margin <- match.arg(margin)
    mat <- as.matrix(mat)

    if (margin == "r1") {
      denom <- rowSums(mat, na.rm = TRUE)
      denom[!is.finite(denom) | denom == 0] <- 1
      return(sweep(mat, 1, denom, "/", check.margin = FALSE))
    }

    denom <- colSums(mat, na.rm = TRUE)
    denom[!is.finite(denom) | denom == 0] <- 1
    sweep(mat, 2, denom, "/", check.margin = FALSE)
  }

  safe_identify_communication_patterns <- function(object, pattern_name, k_value, slot.name = "netP") {
    pattern_name <- match.arg(pattern_name, c("incoming", "outgoing"))
    suppressPackageStartupMessages(require("NMF", character.only = TRUE, quietly = TRUE))
    prob <- methods::slot(object, slot.name)$prob

    if (pattern_name == "outgoing") {
      data_sender <- apply(prob, c(1, 3), sum)
      data_sender <- sweep(
        data_sender,
        2L,
        apply(data_sender, 2, function(x) max(x, na.rm = TRUE)),
        "/",
        check.margin = FALSE
      )
      data0 <- as.matrix(data_sender)
    } else {
      data_receiver <- apply(prob, c(2, 3), sum)
      data_receiver <- sweep(
        data_receiver,
        2L,
        apply(data_receiver, 2, function(x) max(x, na.rm = TRUE)),
        "/",
        check.margin = FALSE
      )
      data0 <- as.matrix(data_receiver)
    }

    data <- data0[rowSums(data0, na.rm = TRUE) != 0, , drop = FALSE]
    if (nrow(data) == 0 || ncol(data) == 0) {
      stop(sprintf("No non-zero signaling matrix is available for %s pattern analysis.", pattern_name))
    }

    max_rank <- min(nrow(data), ncol(data))
    if (!is.finite(max_rank) || max_rank < 1) {
      stop(sprintf("No valid NMF rank is available for %s pattern analysis.", pattern_name))
    }

    k_use <- min(as.integer(k_value), as.integer(max_rank))
    unique_row_count <- nrow(unique(as.data.frame(data)))
    if (is.finite(unique_row_count) && unique_row_count >= 1) {
      k_use <- min(k_use, as.integer(unique_row_count))
    }
    if (k_use < 1) {
      stop(sprintf("The requested pattern rank is invalid for %s pattern analysis.", pattern_name))
    }

    if (k_use != as.integer(k_value)) {
      message(sprintf("CellChat %s pattern rank reduced from %d to %d to match the available signaling matrix.", pattern_name, as.integer(k_value), k_use))
    }

    nmf_fit <- tryCatch(
      NMF::nmf(data, rank = k_use, method = "lee", seed = "nndsvd"),
      error = function(e1) {
        message(sprintf("CellChat %s pattern NMF fallback 1: %s", pattern_name, conditionMessage(e1)))
        tryCatch(
          NMF::nmf(data, rank = k_use, method = "lee", seed = 123456L),
          error = function(e2) {
            message(sprintf("CellChat %s pattern NMF fallback 2: %s", pattern_name, conditionMessage(e2)))
            tryCatch(
              NMF::nmf(data, rank = k_use, method = "brunet", seed = 123456L),
              error = function(e3) {
                message(sprintf("CellChat %s pattern NMF fallback 3: %s", pattern_name, conditionMessage(e3)))
                NULL
              }
            )
          }
        )
      }
    )

    if (inherits(nmf_fit, "NMFfit")) {
      W <- scale_pattern_matrix(nmf_fit@fit@W, "r1")
      H <- scale_pattern_matrix(nmf_fit@fit@H, "c1")
    } else {
      km_fit <- stats::kmeans(data, centers = k_use, nstart = max(10L, k_use * 5L), iter.max = 200)
      W <- matrix(0, nrow = nrow(data), ncol = k_use)
      W[cbind(seq_len(nrow(data)), km_fit$cluster)] <- 1
      rownames(W) <- rownames(data)
      H <- scale_pattern_matrix(km_fit$centers, "c1")
      message(sprintf("CellChat %s pattern analysis used k-means fallback because NMF fitting was unavailable.", pattern_name))
    }

    if (is.null(rownames(W))) {
      rownames(W) <- rownames(data)
    }
    colnames(W) <- paste0("Pattern ", seq_len(ncol(W)))
    if (is.null(colnames(H))) {
      colnames(H) <- colnames(data)
    }
    rownames(H) <- paste0("Pattern ", seq_len(nrow(H)))

    data_W <- as.data.frame(as.table(W))
    colnames(data_W) <- c("CellGroup", "Pattern", "Contribution")
    data_H <- as.data.frame(as.table(H))
    colnames(data_H) <- c("Pattern", "Signaling", "Contribution")

    methods::slot(object, slot.name)$pattern[[pattern_name]] <- list(
      data = data0,
      pattern = list(cell = data_W, signaling = data_H)
    )

    object
  }

  has_pattern_result <- function(object, pattern_name, slot.name = "netP") {
    pattern_res <- tryCatch(methods::slot(object, slot.name)$pattern[[pattern_name]], error = function(e) NULL)
    !is.null(pattern_res) && !is.null(pattern_res$pattern)
  }

  # Spatial inputs for createCellChat(). Coordinates are taken in microns for
  # every platform (vst_sp_coords: Visium spots, Visium HD bins and segmented
  # cells), in the object's own cell order, so 'ratio' is 1. 'tol' is half the
  # spot / bin / cell size. 'samples' is a factor (one level per sample) and
  # spatial.factors has one row per level, in the same order.
  vst_cellchat_spatial_inputs <- function(obj) {
    cells <- colnames(obj)
    md <- obj@meta.data
    samples <- if ("orig.ident" %in% colnames(md)) as.character(md[cells, "orig.ident"]) else rep("sample1", length(cells))
    samples[is.na(samples) | !nzchar(samples)] <- "sample1"
    samples <- factor(samples, levels = unique(samples))
    coords <- tryCatch(vst_sp_coords(obj), error = function(e) {
      message("CellChat: spatial coordinates could not be read (", conditionMessage(e), ").")
      NULL
    })
    xy <- matrix(NA_real_, nrow = length(cells), ncol = 2, dimnames = list(cells, c("x", "y")))
    if (!is.null(coords)) {
      hit <- match(cells, coords$cell)
      xy[, 1] <- coords$x_um[hit]
      xy[, 2] <- coords$y_um[hit]
    }
    missing <- !is.finite(xy[, 1]) | !is.finite(xy[, 2])
    if (any(missing)) {
      message("CellChat: ", sum(missing), " cells/spots have no spatial position; random positions are used for them.")
      set.seed(123)
      xy[missing, 1] <- stats::runif(sum(missing), min = 0, max = 100)
      xy[missing, 2] <- stats::runif(sum(missing), min = 0, max = 100)
    }
    is_seg <- !is.null(obj@misc$visium_hd_segmentation)
    bins <- if ("bin_size_um" %in% colnames(md)) suppressWarnings(as.numeric(md[cells, "bin_size_um"])) else rep(NA_real_, length(cells))
    tol <- vapply(levels(samples), function(s) {
      rows <- which(samples == s)
      b <- bins[rows]
      b <- b[is.finite(b) & b > 0]
      if (length(b)) return(stats::median(b) / 2)
      if (is_seg && length(rows) > 2) {
        nn <- tryCatch(RANN::nn2(xy[rows, , drop = FALSE], k = 2)$nn.dists[, 2], error = function(e) NULL)
        if (length(nn) && is.finite(stats::median(nn))) return(min(max(stats::median(nn) / 2, 2.5), 15))
        return(5)
      }
      65 / 2  # standard Visium: CellChat uses the 65 um theoretical spot size
    }, numeric(1))
    spatial_factors <- data.frame(ratio = rep(1, length(tol)), tol = unname(tol), row.names = levels(samples))
    if (any(is.finite(bins) & bins > 0) || is_seg) {
      message("CellChat: Visium HD data (", if (is_seg) "segmented cells" else paste0(paste(unique(bins[is.finite(bins)]), collapse = "/"), " um bins"),
              ", ", length(cells), " ", if (is_seg) "cells" else "bins", "). Large HD objects can take a long time; ",
              "16 um bins or a subclustered subset run much faster.")
    }
    list(coordinates = xy, spatial.factors = spatial_factors, samples = samples)
  }

  # computeCommunProbPathway() drops the third dimension when only one
  # pathway is significant; keep netP$prob a cell x cell x pathway array.
  vst_cellchat_keep_netp_3d <- function(object) {
    p <- object@netP$prob
    pw <- object@netP$pathways
    if (length(pw) == 1 && length(dim(p)) == 2) {
      object@netP$prob <- array(p, dim = c(dim(p), 1L), dimnames = c(dimnames(p), list(pw)))
    }
    object
  }
  
  if (index_s_cellchat1 == "multiple_sample" & index_s_cellchat2 == "seurat_clusters"){
    single_multiple_sample_clustering <- index_multiple_sample_cellchat1_input 
    current_clusters <- levels(single_multiple_sample_clustering)
    # Create new names for clusters (e.g., "Cluster0", "Cluster1", ...)
    new_cluster_names <- paste0("Cluster", current_clusters)
    # Rename clusters in the Seurat object
    names(new_cluster_names) <- current_clusters
    single_multiple_sample_clustering <- RenameIdents(single_multiple_sample_clustering, new_cluster_names)
    levels(single_multiple_sample_clustering)
    single_multiple_sample_clustering$new_cluster_names <- Idents(single_multiple_sample_clustering)
    
	if (index_multiple_sample_normalization_method_cellchat1 == "LogNormalize"){
	DefaultAssay(single_multiple_sample_clustering) <- "RNA"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    }
	else if (index_multiple_sample_normalization_method_cellchat1 == "SCTransform"){
	DefaultAssay(single_multiple_sample_clustering) <- "SCT"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "SCT", layer = "data") # normalized data matrix
    }
	
	single_multiple_sample_clustering@meta.data$samples <- single_multiple_sample_clustering@meta.data$orig.ident
	
  # Coordinates (microns), per-sample spatial factors and a factor 'samples' column
  sp_in <- vst_cellchat_spatial_inputs(single_multiple_sample_clustering)
  single_multiple_sample_clustering@meta.data$samples <- sp_in$samples
  cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, datatype = "spatial", group.by = "new_cluster_names", coordinates = sp_in$coordinates, spatial.factors = sp_in$spatial.factors)
  
  
	#Convert Seurat Object to CellChat Object
    #cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, group.by = "new_cluster_names") 
  }
  
  else if (index_s_cellchat1 == "multiple_sample_subclustering" & index_s_cellchat2 == "seurat_clusters"){
    single_multiple_sample_clustering <- index_subclustering_multiple_sample_cellchat1_input  
    current_clusters <- levels(single_multiple_sample_clustering)
    # Create new names for clusters (e.g., "Cluster0", "Cluster1", ...)
    new_cluster_names <- paste0("Cluster", current_clusters)
    # Rename clusters in the Seurat object
    names(new_cluster_names) <- current_clusters
    single_multiple_sample_clustering <- RenameIdents(single_multiple_sample_clustering, new_cluster_names)
    levels(single_multiple_sample_clustering)
    
	single_multiple_sample_clustering$new_cluster_names <- Idents(single_multiple_sample_clustering)
    if (index_subclustering_multiple_sample_normalization_method_cellchat1 == "LogNormalize"){
	DefaultAssay(single_multiple_sample_clustering) <- "RNA"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    }
	else if (index_subclustering_multiple_sample_normalization_method_cellchat1 == "SCTransform"){
	DefaultAssay(single_multiple_sample_clustering) <- "SCT"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "SCT", layer = "data") # normalized data matrix
    }
  # Coordinates (microns), per-sample spatial factors and a factor 'samples' column
  sp_in <- vst_cellchat_spatial_inputs(single_multiple_sample_clustering)
  single_multiple_sample_clustering@meta.data$samples <- sp_in$samples
  cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, datatype = "spatial", group.by = "new_cluster_names", coordinates = sp_in$coordinates, spatial.factors = sp_in$spatial.factors)
  
	}
  
  else if (index_s_cellchat1 == "multiple_sample" & index_s_cellchat2 == "predicted"){
    single_multiple_sample_clustering <- index_multiple_sample_cellchat1_input
    #data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    #Convert Seurat Object to CellChat Object
    #cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, group.by = index_multiple_sample_cellchat1_input2) 
   if (index_multiple_sample_normalization_method_cellchat1 == "LogNormalize"){
	DefaultAssay(single_multiple_sample_clustering) <- "RNA"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    }
	else if (index_multiple_sample_normalization_method_cellchat1 == "SCTransform"){
	DefaultAssay(single_multiple_sample_clustering) <- "SCT"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "SCT", layer = "data") # normalized data matrix
    }
	
	single_multiple_sample_clustering@meta.data$samples <- single_multiple_sample_clustering@meta.data$orig.ident
	
  # Coordinates (microns), per-sample spatial factors and a factor 'samples' column
  sp_in <- vst_cellchat_spatial_inputs(single_multiple_sample_clustering)
  single_multiple_sample_clustering@meta.data$samples <- sp_in$samples
  cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, datatype = "spatial", group.by = index_multiple_sample_cellchat1_input2, coordinates = sp_in$coordinates, spatial.factors = sp_in$spatial.factors)
  
   
   }
  else if (index_s_cellchat1 == "multiple_sample_subclustering" & index_s_cellchat2 == "predicted"){
    single_multiple_sample_clustering <- index_subclustering_multiple_sample_cellchat1_input
    #data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    #Convert Seurat Object to CellChat Object
    #cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, group.by = index_subclustering_multiple_sample_cellchat1_input2) 
    
	  if (index_subclustering_multiple_sample_normalization_method_cellchat1 == "LogNormalize"){
	DefaultAssay(single_multiple_sample_clustering) <- "RNA"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "RNA", layer = "data") # normalized data matrix
    }
	else if (index_subclustering_multiple_sample_normalization_method_cellchat1 == "SCTransform"){
	DefaultAssay(single_multiple_sample_clustering) <- "SCT"
	#data.input <- GetAssayData(single_multiple_sample_clustering, assay = "SCT", layer = "data") # normalized data matrix
    }
	
	single_multiple_sample_clustering@meta.data$samples <- single_multiple_sample_clustering@meta.data$orig.ident
	
  # Coordinates (microns), per-sample spatial factors and a factor 'samples' column
  sp_in <- vst_cellchat_spatial_inputs(single_multiple_sample_clustering)
  single_multiple_sample_clustering@meta.data$samples <- sp_in$samples
  cellchat <- createCellChat(object = single_multiple_sample_clustering, meta = single_multiple_sample_clustering@meta.data, datatype = "spatial", group.by = index_subclustering_multiple_sample_cellchat1_input2, coordinates = sp_in$coordinates, spatial.factors = sp_in$spatial.factors)
  
	
	}
  
  #Set the Database for Cell-Cell Interaction
  if(index_s_cellchat3 == "PPI.human"){
  CellChatDB <- CellChatDB.human  
  cellchat@DB <- CellChatDB
  }
  else if(index_s_cellchat3 == "PPI.mouse"){
    CellChatDB <- CellChatDB.mouse 
    cellchat@DB <- CellChatDB
  }
  
  # Subset the expression data and signaling genes
  cellchat <- subsetData(cellchat)  # This subsets the expression data to include only the signaling genes
  # Identify overexpressed genes and interactions
  cellchat <- identifyOverExpressedGenes(cellchat, thresh.pc = index_s_cellchat4, thresh.fc = index_s_cellchat5, thresh.p = index_s_cellchat6)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # Project the data onto the PPI network
  if(index_s_cellchat3 == "PPI.human"){
  cellchat <- smoothData(cellchat, adj = PPI.human)  # for human, or PPI.mouse for mouse
  }
  else if(index_s_cellchat3 == "PPI.mouse"){
  cellchat <- smoothData(cellchat, adj = PPI.mouse)  
  }
  
  
  if (identical(index_s_cellchat7, "triMean") && any(is.finite(suppressWarnings(as.numeric(cellchat@meta$bin_size_um))))) {
    message("CellChat: 'triMean' needs a gene in at least 25% of the bins of a group; sparse Visium HD bins often give no interactions with it. ",
            "'truncatedMean' (trim 0.1 or lower) is recommended for Visium HD.")
  }
  # Compute the communication probability
  if (index_s_cellchat13 == FALSE){
  cellchat <- computeCommunProb(cellchat, type = index_s_cellchat7, trim = index_s_cellchat18, distance.use = index_s_cellchat13, scale.distance = NULL, interaction.range = index_s_cellchat15, contact.dependent = index_s_cellchat16, contact.range = index_s_cellchat17)
  }
  else if (index_s_cellchat13 == TRUE){
  cellchat <- computeCommunProb(cellchat, type = index_s_cellchat7, trim = index_s_cellchat18, distance.use = index_s_cellchat13, scale.distance = index_s_cellchat14, interaction.range = index_s_cellchat15, contact.dependent = index_s_cellchat16, contact.range = index_s_cellchat17)
  }
    
  # Filter communication based on a probability threshold
  cellchat <- filterCommunication(cellchat, min.cells = index_s_cellchat8)
  
  
  # Infer the communication network
  cellchat <- computeCommunProbPathway(cellchat)
  if (!length(cellchat@netP$pathways)) {
    n_lr <- tryCatch(sum(cellchat@net$prob > 0 & cellchat@net$pval <= 0.05, na.rm = TRUE), error = function(e) NA)
    stop("CellChat found no significant signaling pathways (", n_lr, " significant ligand-receptor links). ",
         "With sparse Visium HD bins this usually means the average expression per group is zero for most ligands and receptors. ",
         "Try 'truncatedMean' with a lower trim (for example 0.05), set the percent-expressed and logFC thresholds to 0, ",
         "use 16 um bins, or use fewer, larger cell groups (for example predicted cell types).", call. = FALSE)
  }
  cellchat <- vst_cellchat_keep_netp_3d(cellchat)
  
  
  # Aggregate the communication network
  cellchat <- aggregateNet(cellchat)
  
  
  #Visualize the Results
  #Plot Interaction Networks
  # Visualize the interaction network of all signaling pathways
  groupSize <- as.numeric(table(cellchat@idents))
  
      
  #Signaling Role Analysis
  # Perform a role analysis (sender, receiver, mediator, influencer)
  # (centrality of the pathway network 'netP' is computed once, below)
  # Visualize signaling roles using circle plot
  #par(mfrow = c(1,2), xpd=TRUE)
  #grid.newpage() 
  plots601 <- netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= index_s_cellchat10, title.name = "Number of interactions")
  plots602 <- netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= index_s_cellchat10, title.name ="Interaction weights/strength")
  #plots601+plots602
  #Heatmap of Interactions
  # Plot a heatmap of communication probabilities
  plots603 <- netVisual_heatmap(cellchat, measure = "weight")
  # Extract all communication interactions
  interaction_table <- subsetCommunication(cellchat)
  
  #Systems analysis of cell-cell communication network
  pathways_show_all <- as.data.frame(cellchat@netP$pathways)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups

  plots604 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", height = 20)
  plots605 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", height = 20)
  #index_s_cellchat9
  pattern_messages <- character(0)
  cellchat <- tryCatch(
    safe_identify_communication_patterns(cellchat, pattern_name = "incoming", k_value = index_s_cellchat9),
    error = function(e) {
      pattern_messages <<- c(pattern_messages, paste0("Incoming pattern analysis skipped: ", conditionMessage(e)))
      cellchat
    }
  )
  cellchat <- tryCatch(
    safe_identify_communication_patterns(cellchat, pattern_name = "outgoing", k_value = index_s_cellchat9),
    error = function(e) {
      pattern_messages <<- c(pattern_messages, paste0("Outgoing pattern analysis skipped: ", conditionMessage(e)))
      cellchat
    }
  )

  plots606 <- if (has_pattern_result(cellchat, "incoming")) {
    tryCatch(
      netAnalysis_river(cellchat, pattern = "incoming"),
      error = function(e) make_info_plot(paste("Incoming communication pattern plot is unavailable.", conditionMessage(e), sep = "\n"))
    )
  } else {
    make_info_plot(paste(c("Incoming communication pattern plot is unavailable.", pattern_messages[grepl("^Incoming", pattern_messages)]), collapse = "\n"))
  }

  plots607 <- if (has_pattern_result(cellchat, "outgoing")) {
    tryCatch(
      netAnalysis_river(cellchat, pattern = "outgoing"),
      error = function(e) make_info_plot(paste("Outgoing communication pattern plot is unavailable.", conditionMessage(e), sep = "\n"))
    )
  } else {
    make_info_plot(paste(c("Outgoing communication pattern plot is unavailable.", pattern_messages[grepl("^Outgoing", pattern_messages)]), collapse = "\n"))
  }
  
  return(list(plot1 = plots601, plot2 = plots602, plot3 = plots603, plot4 = plots604+plots605, plot5 = plots606+plots607, data1 =interaction_table, data3=pathways_show_all, data2=cellchat)) 
  
}
    
