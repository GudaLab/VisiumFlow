# =============================================================================
# scripts/spatial_activity.R  (VisiumFlow) - Pathway and TF Activity
# decoupleR (Badia-i-Mompel et al. 2022) with PROGENy pathway footprints or
# CollecTRI / DoRothEA TF regulons, and UCell signature scores for MSigDB
# Hallmark or user gene sets. Built-in fallbacks: univariate linear model
# (same statistic as decoupleR ulm) and mean scaled expression.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

# Prior-knowledge network: data.frame(source, target, mor)
vst_sp_activity_network <- function(type, species) {
  organism <- if (identical(species, "mouse")) "mouse" else "human"
  if (identical(type, "progeny")) {
    net <- NULL
    if (requireNamespace("progeny", quietly = TRUE)) {
      e <- new.env()
      nm <- if (identical(organism, "mouse")) "model_mouse_full" else "model_human_full"
      ok <- tryCatch({ utils::data(list = nm, package = "progeny", envir = e); TRUE }, error = function(e) FALSE)
      if (ok && exists(nm, envir = e)) {
        m <- get(nm, envir = e)
        m <- m[order(m$pathway, m$p.value), , drop = FALSE]
        m <- do.call(rbind, lapply(split(m, m$pathway), function(d) head(d, 500)))
        net <- data.frame(source = as.character(m$pathway), target = as.character(m$gene), mor = m$weight, stringsAsFactors = FALSE)
      }
    }
    if (is.null(net) && requireNamespace("decoupleR", quietly = TRUE)) {
      p <- tryCatch(decoupleR::get_progeny(organism = organism, top = 500), error = function(e) NULL)
      if (!is.null(p)) net <- data.frame(source = p$source, target = p$target, mor = p$weight, stringsAsFactors = FALSE)
    }
    if (is.null(net)) stop("PROGENy needs the 'progeny' Bioconductor package (BiocManager::install('progeny')) or decoupleR with internet access.")
    return(net)
  }
  if (identical(type, "tf")) {
    net <- NULL
    if (requireNamespace("decoupleR", quietly = TRUE)) {
      ct <- tryCatch(decoupleR::get_collectri(organism = organism, split_complexes = FALSE), error = function(e) {
        message("CollecTRI could not be downloaded (", conditionMessage(e), "); trying DoRothEA.")
        NULL
      })
      if (!is.null(ct) && nrow(ct)) {
        net <- data.frame(source = ct$source, target = ct$target, mor = ct$mor, stringsAsFactors = FALSE)
        message("Using CollecTRI regulons (", length(unique(net$source)), " TFs).")
      }
    }
    if (is.null(net) && requireNamespace("dorothea", quietly = TRUE)) {
      e <- new.env()
      nm <- if (identical(organism, "mouse")) "dorothea_mm" else "dorothea_hs"
      utils::data(list = nm, package = "dorothea", envir = e)
      d <- get(nm, envir = e)
      d <- d[d$confidence %in% c("A", "B", "C"), , drop = FALSE]
      net <- data.frame(source = d$tf, target = d$target, mor = d$mor, stringsAsFactors = FALSE)
      message("Using DoRothEA regulons, confidence A-C (", length(unique(net$source)), " TFs).")
    }
    if (is.null(net)) stop("TF activity needs decoupleR with internet access (CollecTRI) or the 'dorothea' package.")
    return(net)
  }
  stop("Unknown network type: ", type)
}

vst_sp_gene_sets <- function(type, species, genes_text = "") {
  if (identical(type, "custom")) {
    g <- unique(trimws(unlist(strsplit(genes_text %||% "", "[,;\n\r\t ]+"))))
    g <- g[nzchar(g)]
    if (length(g) < 2) stop("Type at least two genes for your signature.")
    return(list(My_signature = g))
  }
  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("Hallmark gene sets need the 'msigdbr' package.")
  sp <- if (identical(species, "mouse")) "Mus musculus" else "Homo sapiens"
  h <- tryCatch(msigdbr::msigdbr(species = sp, collection = "H"), error = function(e) NULL)
  if (is.null(h)) h <- msigdbr::msigdbr(species = sp, category = "H")
  sets <- split(as.character(h$gene_symbol), sub("^HALLMARK_", "", h$gs_name))
  lapply(sets, unique)
}

# Univariate linear model per source (t statistic of the weight slope); same
# statistic as decoupleR::run_ulm. expr: genes x cells (log-normalised).
vst_sp_ulm <- function(expr, net, minsize = 5) {
  net <- net[net$target %in% rownames(expr), , drop = FALSE]
  sizes <- table(net$source)
  sources <- names(sizes)[sizes >= minsize]
  if (!length(sources)) stop("No source has at least ", minsize, " target genes in the data.")
  genes <- rownames(expr)
  W <- matrix(0, length(genes), length(sources), dimnames = list(genes, sources))
  W[cbind(match(net$target[net$source %in% sources], genes), match(net$source[net$source %in% sources], sources))] <-
    net$mor[net$source %in% sources]
  n <- length(genes)
  out <- matrix(0, ncol(expr), length(sources), dimnames = list(colnames(expr), sources))
  Wc <- scale(W, center = TRUE, scale = FALSE)
  ssw <- colSums(Wc^2)
  for (ch in split(seq_len(ncol(expr)), ceiling(seq_len(ncol(expr)) / 5000))) {
    X <- as.matrix(expr[, ch, drop = FALSE])
    Xc <- sweep(X, 2, colMeans(X))
    b <- crossprod(Xc, Wc) / rep(ssw, each = length(ch))
    sst <- colSums(Xc^2)
    ssr <- (b^2) * rep(ssw, each = length(ch))
    sse <- pmax(sst - ssr, 1e-12)
    out[ch, ] <- b / sqrt(sse / (n - 2) / rep(ssw, each = length(ch)))
  }
  out
}

datainput_sp_activity <- function(index_object, index_annotation_field = NULL, index_type = "progeny",
                                  index_species = "human", index_groupby = "predicted", index_method = "ulm",
                                  index_top = 6, index_genes = "") {
  obj <- index_object
  type <- as.character(index_type %||% "progeny")
  species <- as.character(index_species %||% "human")
  method <- as.character(index_method %||% "ulm")
  top_n <- max(1, as.integer(index_top %||% 6))
  coords <- vst_sp_coords(obj)
  expr <- vst_sp_lognorm(obj)

  if (type %in% c("progeny", "tf")) {
    net <- vst_sp_activity_network(type, species)
    shared <- intersect(unique(net$target), rownames(expr))
    message(length(shared), " network target genes found in the data.")
    if (length(shared) < 50) stop("Too few network genes match the data. Check the species setting.")
    if (requireNamespace("decoupleR", quietly = TRUE)) {
      run_fun <- switch(method, ulm = decoupleR::run_ulm, mlm = decoupleR::run_mlm, wmean = decoupleR::run_wmean, decoupleR::run_ulm)
      res <- list()
      for (ch in split(colnames(expr), ceiling(seq_len(ncol(expr)) / 10000))) {
        r <- run_fun(mat = as.matrix(expr[, ch, drop = FALSE]), network = net, .source = "source", .target = "target",
                     .mor = "mor", minsize = 5)
        if ("statistic" %in% colnames(r) && identical(method, "wmean")) r <- r[r$statistic == "norm_wmean", , drop = FALSE]
        res[[length(res) + 1]] <- r
      }
      r <- do.call(rbind, res)
      scores <- tapply(r$score, list(r$condition, r$source), function(x) x[1])
      scores <- scores[colnames(expr), , drop = FALSE]
      scores[!is.finite(scores)] <- 0
      score_label <- paste0("decoupleR ", method, " score")
    } else {
      message("decoupleR is not installed; using the built-in univariate linear model.")
      scores <- vst_sp_ulm(expr, net)
      score_label <- "ULM t-score (built-in)"
    }
  } else {
    sets <- vst_sp_gene_sets(type, species, index_genes)
    sets <- lapply(sets, function(g) intersect(g, rownames(expr)))
    sets <- sets[vapply(sets, length, integer(1)) >= 2]
    if (!length(sets)) stop("None of the gene sets has at least two genes in the data.")
    if (requireNamespace("UCell", quietly = TRUE)) {
      scores <- UCell::ScoreSignatures_UCell(matrix = expr, features = sets, chunk.size = 2000, ncores = 1)
      colnames(scores) <- sub("_UCell$", "", colnames(scores))
      score_label <- "UCell score"
    } else {
      message("UCell is not installed; using the mean scaled expression of each gene set.")
      scores <- sapply(sets, function(g) {
        m <- as.matrix(expr[g, , drop = FALSE])
        colMeans(t(scale(t(m))), na.rm = TRUE)
      })
      rownames(scores) <- colnames(expr)
      score_label <- "Mean scaled expression"
    }
    scores <- as.matrix(scores)[colnames(expr), , drop = FALSE]
  }
  scores <- as.matrix(scores)
  message("Scored ", ncol(scores), " activities in ", nrow(scores), " spots/bins.")

  v <- apply(scores, 2, stats::var, na.rm = TRUE)
  top <- names(sort(v, decreasing = TRUE))[seq_len(min(top_n, ncol(scores)))]
  plot1 <- vst_sp_feature_maps(obj, scores[, top, drop = FALSE], ncol = 3, coords = coords)

  groups <- vst_sp_group_values(obj, index_groupby, index_annotation_field)[rownames(scores)]
  means <- rowsum(scores, groups) / as.vector(table(groups)[rownames(rowsum(scores, groups))])
  show <- if (ncol(means) > 40) names(sort(v, decreasing = TRUE))[1:40] else colnames(means)
  z <- scale(means[, show, drop = FALSE])
  z[!is.finite(z)] <- 0
  long <- data.frame(group = rep(rownames(z), ncol(z)), activity = rep(colnames(z), each = nrow(z)), z = as.vector(z))
  hc <- if (ncol(z) > 2) stats::hclust(stats::dist(t(z)))$order else seq_len(ncol(z))
  long$activity <- factor(long$activity, levels = colnames(z)[hc])
  plot2 <- ggplot2::ggplot(long, ggplot2::aes(x = activity, y = group, fill = z)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "Scaled\nmean") +
    ggplot2::labs(x = NULL, y = vst_sp_group_labels[[index_groupby]] %||% "Group",
                  title = paste("Mean activity per group (", score_label, ")", sep = "")) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  table1 <- data.frame(group = rownames(means), spots = as.vector(table(groups)[rownames(means)]), round(means, 4),
                       check.names = FALSE, row.names = NULL)
  out <- list(plot1 = plot1, plot2 = plot2, table1 = table1, object = obj, text_summary = score_label)
  if (nrow(scores) <= 50000) {
    out$table2 <- data.frame(cell = rownames(scores), sample = coords[rownames(scores), "sample"], round(scores, 4),
                             check.names = FALSE, row.names = NULL)
  }
  out
}
