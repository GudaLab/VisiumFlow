# =============================================================================
# scripts/sketch_clustering.R  (VisiumFlow) - Sketch-based clustering
# For large Visium HD data (hundreds of thousands of bins or cells), the graph
# clustering and UMAP are run on a "sketch": a representative subset chosen by
# leverage-score sampling on the PCA (or Harmony) embedding, which keeps rare
# states (the idea behind Seurat v5 SketchData; Hao et al. 2024 Nat Biotechnol).
# Every other spot/bin then receives the cluster of its nearest sketch
# neighbours, and is projected into the sketch UMAP (uwot::umap_transform).
# The object keeps its assays unchanged; 'sketch_cell' marks the sketch.
# =============================================================================

vst_sketch_sample <- function(emb, n_sketch, seed = 17) {
  n <- nrow(emb)
  if (n_sketch >= n) return(seq_len(n))
  x <- scale(emb, center = TRUE, scale = FALSE)
  q <- qr.Q(qr(x))
  lev <- rowSums(q^2)
  # half leverage, half uniform: favours rare states without ignoring common ones
  p <- 0.5 * lev / sum(lev) + 0.5 / n
  set.seed(seed)
  # weighted sampling without replacement (Efraimidis-Spirakis), O(n log n)
  key <- stats::rexp(n) / p
  sort(order(key)[seq_len(n_sketch)])
}

vst_sketch_transfer <- function(emb_ref, labels, emb_query, k = 10) {
  k <- min(k, nrow(emb_ref))
  nn <- RANN::nn2(emb_ref, emb_query, k = k)
  lab <- as.integer(labels)
  lv <- levels(labels)
  w <- 1 / (1 + nn$nn.dists)
  votes <- Matrix::sparseMatrix(i = rep(seq_len(nrow(emb_query)), k), j = lab[as.vector(nn$nn.idx)],
                                x = as.vector(w), dims = c(nrow(emb_query), length(lv)))
  best <- max.col(as.matrix(votes), ties.method = "first")
  list(labels = factor(lv[best], levels = lv), nn = nn)
}

vst_sketch_cluster <- function(object, reduction = "pca", dims = 1:30, k_param = 20, n_trees = 50,
                               resolution = 0.5, algorithm = 1, n_sketch = 50000, dimred = "umap",
                               umap_dims = 1:30, umap_neighbors = 30, umap_min_dist = 0.3, tsne_dims = 1:30) {
  emb_all <- Seurat::Embeddings(object, reduction = reduction)
  dims <- dims[dims <= ncol(emb_all)]
  n <- nrow(emb_all)
  n_sketch <- max(1000L, min(as.integer(n_sketch), n))
  idx <- vst_sketch_sample(emb_all[, dims, drop = FALSE], n_sketch)
  sk_cells <- rownames(emb_all)[idx]
  message("Sketch clustering: ", length(sk_cells), " of ", n, " spots/bins selected by leverage-score sampling on '", reduction, "'.")

  emb_sk <- emb_all[sk_cells, dims, drop = FALSE]
  graphs <- Seurat::FindNeighbors(emb_sk, k.param = k_param, n.trees = n_trees, compute.SNN = TRUE, verbose = FALSE)
  cl <- Seurat::FindClusters(graphs$snn, resolution = resolution, algorithm = as.integer(algorithm), verbose = FALSE)[[1]]
  names(cl) <- sk_cells
  # clusters numbered by size, like Seurat
  sizes <- sort(table(cl), decreasing = TRUE)
  relabel <- stats::setNames(as.character(seq_along(sizes) - 1L), names(sizes))
  cl <- factor(relabel[as.character(cl)], levels = as.character(seq_along(sizes) - 1L))
  names(cl) <- sk_cells

  rest <- setdiff(rownames(emb_all), sk_cells)
  all_cl <- stats::setNames(factor(rep(NA_character_, n), levels = levels(cl)), rownames(emb_all))
  all_cl[sk_cells] <- cl
  tr <- NULL
  if (length(rest)) {
    tr <- vst_sketch_transfer(emb_sk, cl, emb_all[rest, dims, drop = FALSE], k = 10)
    all_cl[rest] <- tr$labels
    message("Clusters transferred to ", length(rest), " spots/bins from their 10 nearest sketch neighbours.")
  }
  object$seurat_clusters <- all_cl[colnames(object)]
  Seurat::Idents(object) <- "seurat_clusters"
  object$sketch_cell <- colnames(object) %in% sk_cells

  # project every spot/bin into an embedding computed on the sketch
  project_knn <- function(sk_coords) {
    out <- matrix(0, n, 2, dimnames = list(rownames(emb_all), NULL))
    out[sk_cells, ] <- sk_coords
    if (length(rest)) {
      nn <- if (identical(dims, umap_dims) || identical(dimred, "tsne")) tr$nn else RANN::nn2(emb_sk, emb_all[rest, dims, drop = FALSE], k = 10)
      w <- 1 / (1 + nn$nn.dists)
      w <- w / rowSums(w)
      for (d in 1:2) {
        v <- matrix(sk_coords[nn$nn.idx, d], ncol = ncol(nn$nn.idx))
        out[rest, d] <- rowSums(v * w)
      }
    }
    out
  }
  assay <- Seurat::DefaultAssay(object)
  if (identical(dimred, "tsne")) {
    td <- tsne_dims[tsne_dims <= ncol(emb_all)]
    ts <- suppressWarnings(Seurat::RunTSNE(emb_all[sk_cells, td, drop = FALSE], verbose = FALSE))
    coords <- project_knn(Seurat::Embeddings(ts))
    colnames(coords) <- c("tSNE_1", "tSNE_2")
    object[["tsne"]] <- Seurat::CreateDimReducObject(embeddings = coords[colnames(object), ], key = "tSNE_", assay = assay)
  } else {
    ud <- umap_dims[umap_dims <= ncol(emb_all)]
    coords <- NULL
    sk_coords <- NULL
    if (requireNamespace("uwot", quietly = TRUE)) {
      # uwot directly (Seurat's settings: cosine metric), keeping the model to project the rest
      set.seed(42)
      model <- tryCatch(uwot::umap(emb_all[sk_cells, ud, drop = FALSE], n_neighbors = umap_neighbors, min_dist = umap_min_dist,
                                   metric = "cosine", ret_model = TRUE, verbose = FALSE),
                        error = function(e) { message("uwot UMAP failed: ", conditionMessage(e)); NULL })
      if (!is.null(model)) {
        sk_coords <- model$embedding
        rownames(sk_coords) <- sk_cells
        if (length(rest)) {
          proj <- tryCatch(uwot::umap_transform(emb_all[rest, ud, drop = FALSE], model, verbose = FALSE),
                           error = function(e) { message("UMAP projection fell back to nearest-neighbour placement: ", conditionMessage(e)); NULL })
          if (!is.null(proj)) {
            coords <- matrix(0, n, 2, dimnames = list(rownames(emb_all), NULL))
            coords[sk_cells, ] <- sk_coords
            coords[rest, ] <- proj
            message("UMAP computed on the sketch; ", length(rest), " spots/bins projected with uwot::umap_transform.")
          }
        }
      }
    }
    if (is.null(sk_coords)) {
      um <- suppressWarnings(Seurat::RunUMAP(emb_all[sk_cells, ud, drop = FALSE], n.neighbors = umap_neighbors,
                                             min.dist = umap_min_dist, verbose = FALSE))
      sk_coords <- Seurat::Embeddings(um)
    }
    if (is.null(coords)) coords <- project_knn(sk_coords)
    colnames(coords) <- c("umap_1", "umap_2")
    object[["umap"]] <- Seurat::CreateDimReducObject(embeddings = coords[colnames(object), ], key = "umap_", assay = assay)
  }
  message("Found ", nlevels(object$seurat_clusters), " clusters.")
  object
}
