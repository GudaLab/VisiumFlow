# =============================================================================
# scripts/vst_enrichment_views.R  (VisiumFlow)
# GO Enrichment, Pathway Analysis and GSEA keep the clusterProfiler result of
# a run ($native) and draw it in the style chosen in the figure box
# (Visualization), as in the other SpatioProfiler apps: changing the style or the number
# of terms redraws at once, without running the analysis again. The styles are
# drawn by davis_enrich_plot() (scripts/davis_common.R); the list is the same
# as in the other apps, with the term-gene expression boxplot (GO, Pathway) or
# leading-edge expression boxplot (GSEA): the expression of the genes of the
# term chosen in "Term" in every spot / bin / cell of the analysed object, by
# cluster or cell type.
# =============================================================================

# Old "Plot type" values of saved sessions and run logs, mapped to the styles.
vst_enrich_style <- function(style) {
  style <- as.character(vst_or(style, "dot"))[1]
  map <- c(dotplot = "dot", barplot = "bar", cnetplot = "cnet", upsetplot = "upset",
           GSEA_plot = "running", plotGseaTable = "gsea_table")
  if (style %in% names(map)) map[[style]] else style
}

# Term choices of a result (Description shown, ID kept), best terms first
vst_enrich_term_choices <- function(res, max_terms = 200L) {
  native <- if (is.list(res)) res$native else NULL
  if (is.null(native)) return(character())
  d <- davis_enrich_df(native)
  if (!nrow(d)) return(character())
  utils::head(stats::setNames(as.character(d$ID), as.character(d$Description)), max_terms)
}

# box_source(): list(object = Seurat object, groups = vector per cell,
# label = "Cluster" / "Cell type") of the data the page analysed
vst_enrich_box_plot <- function(native, term = NULL, box_source = NULL) {
  d <- davis_enrich_df(native)
  if (!nrow(d)) return(davis_notice_plot("No enriched terms", "No term passed the selected cutoffs."))
  src <- if (is.function(box_source)) tryCatch(box_source(), error = function(e) NULL) else NULL
  if (is.null(src) || is.null(src$object)) {
    return(davis_notice_plot("Expression boxplot",
                             "The analysed object is not available: complete the analysis up to Cell Type Prediction."))
  }
  gsea <- davis_enrich_is_gsea(native)
  term <- as.character(vst_or(term, ""))[1]
  if (is.na(term)) term <- ""
  i <- if (nzchar(term)) match(term, d$ID) else NA_integer_
  if (is.na(i) && nzchar(term)) i <- match(term, d$Description)
  if (is.na(i)) i <- 1L
  genes <- davis_enrich_genes(d[i, , drop = FALSE], gsea)[[1]]
  genes <- intersect(unique(as.character(genes)), rownames(src$object))
  if (!length(genes)) {
    return(davis_notice_plot(as.character(d$Description[i]), "No gene of this term is measured in the analysed object."))
  }
  # normalized expression (layer "data" of the default assay; split layers joined)
  expr <- tryCatch(SeuratObject::FetchData(src$object, vars = genes, layer = "data"), error = function(e) NULL)
  if (is.null(expr)) expr <- tryCatch(Seurat::FetchData(src$object, vars = genes), error = function(e) NULL)
  if (is.null(expr) || !ncol(expr)) {
    return(davis_notice_plot("Expression boxplot", "The expression of the term genes could not be read."))
  }
  groups <- src$groups
  if (!is.null(names(groups))) groups <- groups[rownames(expr)]
  davis_term_boxplot(t(as.matrix(expr)), groups, colnames(expr), term_label = as.character(d$Description[i]),
                     group_label = vst_or(src$label, "Group"), value_label = "Mean normalized expression")
}

vst_enrich_render <- function(res, style = "dot", n = 10, title = NULL, term = NULL, box_source = NULL) {
  if (is.null(res)) return(NULL)
  native <- res$native
  if (is.null(native)) return(res[[1]])
  n <- suppressWarnings(as.integer(n)); if (!length(n) || is.na(n) || n < 1L) n <- 10L
  style <- vst_enrich_style(style)
  if (identical(style, "box")) return(vst_enrich_box_plot(native, term, box_source))
  davis_enrich_plot(native, style, n = n, title = title, term = term)
}

# Result list for Bulk Downloads: the figure in the selected style, no object.
vst_enrich_bulk <- function(res, style = "dot", n = 10, title = NULL, term = NULL, box_source = NULL) {
  if (is.null(res)) return(NULL)
  res$plot1 <- vst_enrich_render(res, style, n, title, term = term, box_source = box_source)
  res$native <- NULL
  res
}
