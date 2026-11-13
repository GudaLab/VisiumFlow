# =============================================================================
# scripts/spatial_niche.R  (VisiumFlow) - Niche and Neighborhood
# Niches: each spot/bin is described by the cell type mix of itself and its k
# nearest neighbours; these profiles are clustered with k-means (the approach
# of Seurat's BuildNicheAssay). Co-localization: observed neighbour pairs of
# every two cell types compared with label permutations within each sample
# (neighbourhood enrichment z-score).
# =============================================================================
source_app_script("scripts/spatial_utils.R")

datainput_sp_niche <- function(index_object, index_annotation_field = NULL, index_groupby = "predicted",
                               index_k = 10, index_n = 6, index_perm = 100) {
  obj <- index_object
  k <- max(3, as.integer(index_k %||% 10))
  n_niche <- max(2, as.integer(index_n %||% 6))
  n_perm <- max(10, as.integer(index_perm %||% 100))

  coords <- vst_sp_coords(obj)
  if (!setequal(coords$cell, colnames(obj))) obj <- obj[, coords$cell]
  labels <- vst_sp_group_values(obj, index_groupby, index_annotation_field)[coords$cell]
  types <- sort(unique(labels))
  if (length(types) < 2) stop("At least two cell labels are needed for niche analysis.")
  message(length(types), " cell labels, ", nrow(coords), " spots/bins, k = ", k, " neighbours.")

  knn <- vst_sp_knn(coords, k = k)
  lab_id <- match(labels, types)
  # composition of each neighbourhood (including the spot itself)
  n <- nrow(coords)
  nb <- cbind(seq_len(n), knn$idx)
  comp <- matrix(0, n, length(types), dimnames = list(coords$cell, types))
  for (j in seq_len(ncol(nb))) {
    ok <- !is.na(nb[, j])
    comp[cbind(which(ok), lab_id[nb[ok, j]])] <- comp[cbind(which(ok), lab_id[nb[ok, j]])] + 1
  }
  comp <- comp / pmax(rowSums(comp), 1)

  set.seed(42)
  km <- stats::kmeans(comp, centers = n_niche, nstart = 10, iter.max = 50)
  # order niches by their dominant cell type for readable labels
  niche <- paste0("N", km$cluster)
  obj$niche <- factor(niche, levels = paste0("N", seq_len(n_niche)))
  message("Assigned ", nrow(coords), " spots/bins to ", n_niche, " niches.")

  plot1 <- vst_sp_map(obj, "niche", legend_title = "Niche", coords = coords)

  niche_comp <- rowsum(comp, niche) / as.vector(table(niche)[rownames(rowsum(comp, niche))])
  long <- data.frame(niche = rep(rownames(niche_comp), ncol(niche_comp)),
                     cell_type = rep(colnames(niche_comp), each = nrow(niche_comp)),
                     fraction = as.vector(niche_comp))
  long$niche <- factor(long$niche, levels = paste0("N", seq_len(n_niche)))
  plot2 <- ggplot2::ggplot(long, ggplot2::aes(x = cell_type, y = niche, fill = fraction)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(fraction >= 0.05, sprintf("%.2f", fraction), "")), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#b2182b", name = "Mean fraction") +
    ggplot2::labs(x = NULL, y = "Niche", title = "Cell type composition of each niche") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  # neighbourhood enrichment on a subset for very large data
  sub_cells <- vst_sp_subsample(coords, 50000)
  sub_rows <- match(sub_cells, coords$cell)
  sc <- coords[sub_rows, , drop = FALSE]
  sknn <- vst_sp_knn(sc, k = min(k, 6))
  from <- rep(seq_len(nrow(sc)), ncol(sknn$idx))
  to <- as.vector(sknn$idx)
  ok <- !is.na(to)
  from <- from[ok]; to <- to[ok]
  sl <- lab_id[sub_rows]
  nt <- length(types)
  count_pairs <- function(l) {
    m <- matrix(tabulate((l[from] - 1L) * nt + l[to], nbins = nt * nt), nt, nt, byrow = TRUE)
    m + t(m)
  }
  obs <- count_pairs(sl)
  perm_sum <- matrix(0, nt, nt); perm_sq <- matrix(0, nt, nt)
  groups <- split(seq_len(nrow(sc)), sc$sample)
  set.seed(7)
  for (p in seq_len(n_perm)) {
    pl <- sl
    for (g in groups) pl[g] <- sl[g][sample.int(length(g))]
    m <- count_pairs(pl)
    perm_sum <- perm_sum + m
    perm_sq <- perm_sq + m^2
  }
  mu <- perm_sum / n_perm
  sdv <- sqrt(pmax(perm_sq / n_perm - mu^2, 1e-9))
  z <- (obs - mu) / sdv
  dimnames(z) <- list(types, types)
  zl <- data.frame(cell_type_1 = rep(types, nt), cell_type_2 = rep(types, each = nt), z_score = as.vector(z))
  lim <- max(abs(zl$z_score[is.finite(zl$z_score)]), 1)
  plot3 <- ggplot2::ggplot(zl, ggplot2::aes(x = cell_type_1, y = cell_type_2, fill = z_score)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-lim, lim), name = "z-score") +
    ggplot2::labs(x = NULL, y = NULL, title = "Neighbourhood enrichment",
                  subtitle = "Positive: the two labels are neighbours more often than by chance; negative: they avoid each other") +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  table1 <- data.frame(niche = rownames(niche_comp), spots = as.vector(table(niche)[rownames(niche_comp)]),
                       round(niche_comp, 4), check.names = FALSE, row.names = NULL)
  table1 <- table1[order(as.integer(sub("N", "", table1$niche))), , drop = FALSE]
  table2 <- data.frame(cell_type_1 = zl$cell_type_1, cell_type_2 = zl$cell_type_2,
                       observed_pairs = as.vector(obs), expected_pairs = round(as.vector(mu), 2),
                       z_score = round(zl$z_score, 3), stringsAsFactors = FALSE)
  table2 <- table2[table2$cell_type_1 <= table2$cell_type_2, , drop = FALSE]
  table2 <- table2[order(-table2$z_score), , drop = FALSE]
  rownames(table2) <- NULL
  list(plot1 = plot1, plot2 = plot2, plot3 = plot3, table1 = table1, table2 = table2, object = obj,
       labels = data.frame(cell = colnames(obj), niche = as.character(obj$niche)))
}
