# =============================================================================
# Doublet review for Visium HD cell segmentation (Quality Control page)
# -----------------------------------------------------------------------------
# scDblFinder scores each segmented cell against artificial doublets made from
# the same sample, as MerscopeFlow, XeniumFlow and CosmxFlow do for imaging data.
# Standard Visium spots (55 um) and 8/16 um bins hold several cells by design,
# so the screen is meant for the Space Ranger cell segmentation; it runs on the
# cells that pass the global QC thresholds and either flags them (metadata
# columns doublet_score / doublet_class) or removes the flagged cells.
# =============================================================================
source_app_script("scripts/spatial_utils.R")

vst_doublet_theme <- function() if (exists("davis_theme", mode = "function")) davis_theme() else ggplot2::theme_bw()

vst_doublet_scores <- function(object, cells = colnames(object), sample_col = "orig.ident",
                               assay = "Spatial", rate = NULL, seed = 1234L) {
  for (pkg in c("scDblFinder", "SingleCellExperiment", "BiocParallel"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Doublet detection needs the '", pkg, "' package. Restart VisiumFlow to install it automatically, ",
           "or install it with BiocManager::install('", pkg, "').", call. = FALSE)
  if (!assay %in% Seurat::Assays(object)) assay <- Seurat::DefaultAssay(object)
  a <- object[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1L)
    object[[assay]] <- SeuratObject::JoinLayers(a)
  counts <- SeuratObject::LayerData(object, assay = assay, layer = "counts")
  cells <- intersect(cells, colnames(counts))
  md <- object@meta.data
  samples <- if (sample_col %in% colnames(md)) as.character(md[cells, sample_col]) else rep("sample_1", length(cells))
  samples[is.na(samples) | !nzchar(samples)] <- "sample_1"
  rate <- suppressWarnings(as.numeric(rate))
  rows <- lapply(seq_along(unique(samples)), function(i) {
    s <- unique(samples)[i]
    sc <- cells[samples == s]
    if (length(sc) < 100L) {
      message("Doublet detection skipped sample ", s, ": fewer than 100 cells.")
      return(NULL)
    }
    m <- counts[, sc, drop = FALSE]
    m <- m[Matrix::rowSums(m) > 0, , drop = FALSE]
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m))
    set.seed(seed + i - 1L)
    args <- list(sce, nfeatures = min(1000L, nrow(sce)), dims = min(20L, nrow(sce) - 2L, ncol(sce) - 2L),
                 BPPARAM = BiocParallel::SerialParam(), verbose = FALSE)
    if (length(rate) == 1L && is.finite(rate) && rate > 0) args$dbr <- rate / 100
    sce <- do.call(scDblFinder::scDblFinder, args)
    message("Doublet detection (scDblFinder) in ", s, ": ", sum(sce$scDblFinder.class == "doublet"),
            " of ", length(sc), " cells flagged.")
    data.frame(cell = sc, sample = s, doublet_score = as.numeric(sce$scDblFinder.score),
               doublet_class = as.character(sce$scDblFinder.class), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out) || !nrow(out)) stop("No sample has the 100 cells doublet detection needs.")
  rownames(out) <- out$cell
  out
}

vst_doublet_report <- function(object, flags, removed = FALSE) {
  tab <- do.call(rbind, lapply(split(flags, flags$sample), function(d) {
    data.frame(Sample = d$sample[1], Cells_screened = nrow(d),
               Doublets = sum(d$doublet_class == "doublet"),
               Percent_doublets = round(100 * mean(d$doublet_class == "doublet"), 2),
               Median_score = round(stats::median(d$doublet_score), 3),
               Action = if (removed) "Removed" else "Flagged only", stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
  flags$doublet_class <- factor(ifelse(flags$doublet_class == "doublet", "Doublet", "Singlet"), levels = c("Singlet", "Doublet"))
  pal <- c(Singlet = "grey75", Doublet = "#d62728")
  hist <- ggplot2::ggplot(flags, ggplot2::aes(x = doublet_score, fill = doublet_class)) +
    ggplot2::geom_histogram(bins = 50, colour = NA) +
    ggplot2::scale_fill_manual(values = pal, name = NULL) +
    ggplot2::facet_wrap(~sample, scales = "free_y") +
    ggplot2::labs(x = "scDblFinder doublet score", y = "Cells", title = "Doublet scores") +
    vst_doublet_theme()
  bars <- ggplot2::ggplot(tab, ggplot2::aes(x = Sample, y = Percent_doublets)) +
    ggplot2::geom_col(fill = "#d62728", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = Doublets), vjust = -0.4, size = 3.5) +
    ggplot2::labs(x = NULL, y = "Doublets (% of screened cells)", title = "Doublets per sample") +
    vst_doublet_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  lab <- stats::setNames(rep("Not screened (failed QC)", ncol(object)), colnames(object))
  lab[as.character(flags$cell)] <- as.character(flags$doublet_class)
  map_pal <- c(pal, "Not screened (failed QC)" = "grey92")
  map <- tryCatch(vst_sp_map(object, factor(lab, levels = names(map_pal)), legend_title = "scDblFinder",
                             palette = map_pal, title = "Doublets on the tissue"),
                  error = function(e) { message("Doublet map failed: ", conditionMessage(e)); NULL })
  plot <- if (is.null(map)) hist + bars else (hist + bars) / map + patchwork::plot_layout(heights = c(1, 1.6))
  list(table = tab, plot = plot)
}
