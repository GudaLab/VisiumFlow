# =============================================================================
# scripts/server_vst2.R  (VisiumFlow)
# Server logic for the features added in VisiumFlow:
#   * Spatial QC (local outliers) on the Sample Groups and QC Filtering page
#   * SpaNorm option on the Normalization page
#   * the nine Spatial Analysis pages
#   * their Bulk Downloads entries (see vst2_bulk_groups())
# Sourced at the end of shinyServer(function(input, output, session) {...})
# with local = TRUE, so it shares input/output/session and the reactives of
# server.R (datainput_multiple_celltype_level() etc.).
# =============================================================================

vst2_env <- new.env(parent = environment())
for (vst2_file in c("spatial_utils.R", "spatial_region.R", "spatial_deconvolution.R")) {
  source(vstdavis_app_file("scripts", vst2_file), local = vst2_env)
}
rm(vst2_file)

vst2_plot_formats <- list("JPG" = ".jpg", "PNG" = ".png", "TIFF" = ".tiff", "PDF" = ".pdf", "SVG" = ".svg",
                          "BMP" = ".bmp", "EPS" = ".eps", "PS" = ".ps")

# ---------------------------------------------------------------------------
# Output helpers (same download dialog as the rest of the app)
# ---------------------------------------------------------------------------
vst2_wire_plot <- function(out_id, getter, file_stub, width = 10, height = 8, title = "Download plot") {
  output[[out_id]] <- renderPlot({
    p <- getter()
    req(!is.null(p))
    p
  })
  dl_id <- paste0(out_id, "_downloadoutput")
  observeEvent(input[[paste0("download_", out_id)]], {
    showModal(modalDialog(
      title = strong(title),
      numericInput(paste0(out_id, "_height"), label = h5("Figure height (up to 49 inches)"), value = height, width = "300px"),
      numericInput(paste0(out_id, "_width"), label = h5("Figure width (up to 49 inches)"), value = width, width = "300px"),
      numericInput(paste0(out_id, "_dpi"), label = h5("Figure resolution (dpi: 72 to 300)"), value = 300, width = "300px"),
      selectInput(paste0(out_id, "_type"), label = "Image format", choices = vst2_plot_formats, selected = ".jpg"),
      downloadBttn(dl_id, "Download"),
      size = "s",
      easyClose = TRUE
    ))
  })
  output[[dl_id]] <- downloadHandler(
    filename = function() paste0(file_stub, input[[paste0(out_id, "_type")]] %||% ".jpg"),
    content = function(file) {
      p <- getter()
      req(!is.null(p))
      bulk_save_plot(
        p, file, input[[paste0(out_id, "_type")]] %||% ".jpg",
        width = max(1, min(49, as.numeric(input[[paste0(out_id, "_width")]] %||% width))),
        height = max(1, min(49, as.numeric(input[[paste0(out_id, "_height")]] %||% height))),
        dpi = max(72, min(600, as.numeric(input[[paste0(out_id, "_dpi")]] %||% 300)))
      )
    }
  )
}

vst2_wire_table <- function(out_id, getter, file_stub) {
  output[[out_id]] <- DT::renderDataTable({
    d <- getter()
    req(is.data.frame(d))
    # no column filters: their slider widget is not loaded on every page and a
    # failing table would stop the plots of the same update from showing
    DT::datatable(d, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 10))
  }, server = TRUE)
  output[[paste0("download_", out_id)]] <- downloadHandler(
    filename = function() paste0(file_stub, ".csv"),
    content = function(file) utils::write.csv(getter(), file, row.names = FALSE)
  )
}

vst2_help <- function(btn, title, ...) {
  observeEvent(input[[btn]], {
    showModal(modalDialog(title = strong(title), ..., size = "l", easyClose = TRUE, footer = modalButton("Close")))
  })
}

# ---------------------------------------------------------------------------
# Spatial QC: local outliers (Sample Groups and QC Filtering page)
# ---------------------------------------------------------------------------
shinyjs::hide("m_qc_filter_box8")
vst2_qc_result <- function() {
  r <- tryCatch(datainput_multiple_qc_filter_level(), error = function(e) NULL)
  if (is.list(r)) r else NULL
}
observe({
  r <- vst2_qc_result()
  if (!is.null(r) && !is.null(r$plot6)) shinyjs::show("m_qc_filter_box8") else shinyjs::hide("m_qc_filter_box8")
})
vst2_wire_plot("m_qc_local_outliers_plot", function() vst2_qc_result()$plot6, "Spatial_QC_local_outliers", 12, 9,
               title = "Download spatial QC plot")
vst2_wire_table("m_qc_local_outliers_table", function() vst2_qc_result()$data4, "Local_outliers_per_sample")

# Doublet review (Visium HD cell segmentation), same page
shinyjs::hide("m_qc_filter_box9")
observe({
  r <- vst2_qc_result()
  if (!is.null(r) && !is.null(r$plot7)) shinyjs::show("m_qc_filter_box9") else shinyjs::hide("m_qc_filter_box9")
})
vst2_wire_plot("m_qc_doublet_plot", function() vst2_qc_result()$plot7, "Doublet_review", 12, 11,
               title = "Download doublet review plot")
vst2_wire_table("m_qc_doublet_table", function() vst2_qc_result()$data5, "Doublets_per_sample")

# ---------------------------------------------------------------------------
# SpaNorm option: only with LogNormalize
# ---------------------------------------------------------------------------
observe({
  if (identical(input$multiple_sample_normalization_method, "LogNormalize")) {
    shinyjs::show("multiple_sample_lognorm_variant")
  } else {
    shinyjs::hide("multiple_sample_lognorm_variant")
  }
})

# ---------------------------------------------------------------------------
# Spatial Analysis: shared input object and labels
# ---------------------------------------------------------------------------
vst2_sp_pages <- c("svg", "domain", "deconv", "niche", "region", "dsp", "cnv", "activity", "gradient")
vst2_res <- reactiveValues()
vst2_labels <- reactiveValues(multiple_sample = NULL, multiple_sample_subclustering = NULL)

vst2_celltype_result <- function(src) {
  r <- tryCatch(
    if (identical(src, "multiple_sample_subclustering")) datainput_subclustering_multiple_celltype_level() else datainput_multiple_celltype_level(),
    error = function(e) NULL
  )
  if (is.list(r) && length(r) >= 4 && inherits(r[[1]], "Seurat")) r else NULL
}

vst2_sp_available <- reactive({
  c(multiple_sample = !is.null(vst2_celltype_result("multiple_sample")),
    multiple_sample_subclustering = !is.null(vst2_celltype_result("multiple_sample_subclustering")))
})

# Seurat object of the chosen source with the labels of earlier spatial analyses
vst2_sp_input <- function(src) {
  src <- src %||% "multiple_sample"
  r <- vst2_celltype_result(src)
  if (is.null(r)) {
    stop(if (identical(src, "multiple_sample_subclustering")) {
      "Complete the subclustering analysis up to Cell Type Prediction first."
    } else {
      "Complete the Single or Multiple Samples analysis up to Cell Type Prediction first."
    }, call. = FALSE)
  }
  obj <- r[[1]]
  lab <- isolate(vst2_labels[[src]])
  if (!is.null(lab) && nrow(lab)) {
    m <- match(colnames(obj), lab$cell)
    for (cn in setdiff(colnames(lab), "cell")) obj@meta.data[[cn]] <- lab[[cn]][m]
  }
  list(object = obj, field = as.character(r[[4]] %||% "seurat_clusters"))
}

vst2_store_labels <- function(src, labels) {
  if (is.null(labels) || !is.data.frame(labels) || !nrow(labels)) return(invisible(NULL))
  cur <- isolate(vst2_labels[[src]])
  new_cols <- setdiff(colnames(labels), "cell")
  if (!is.null(cur) && any(startsWith(new_cols, "deconv_"))) {
    cur <- cur[, !startsWith(colnames(cur), "deconv_") | colnames(cur) == "cell", drop = FALSE]
  }
  all_cells <- union(if (is.null(cur)) character() else cur$cell, labels$cell)
  out <- data.frame(cell = all_cells, stringsAsFactors = FALSE)
  if (!is.null(cur)) for (cn in setdiff(colnames(cur), c("cell", new_cols))) out[[cn]] <- cur[[cn]][match(all_cells, cur$cell)]
  for (cn in new_cols) {
    v <- labels[[cn]]
    if (is.factor(v)) v <- as.character(v)
    out[[cn]] <- v[match(all_cells, labels$cell)]
  }
  vst2_labels[[src]] <- out
  invisible(NULL)
}

# group values of the current source (for the dynamic selectors)
vst2_group_values <- function(src, groupby) {
  b <- tryCatch(vst2_sp_input(src), error = function(e) NULL)
  if (is.null(b)) return(character())
  v <- tryCatch(vst2_env$vst_sp_group_values(b$object, groupby, b$field), error = function(e) NULL)
  if (is.null(v)) return(character())
  lv <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v)))
  lv[!is.na(lv) & nzchar(lv)]
}

# box0 (notice) / box1 (settings) / box2 (results)
for (pg in vst2_sp_pages) {
  shinyjs::hide(paste0("sp_", pg, "_box1"))
  shinyjs::hide(paste0("sp_", pg, "_box2"))
}
observe({
  ok <- any(vst2_sp_available())
  for (pg in vst2_sp_pages) {
    if (ok) {
      shinyjs::hide(paste0("sp_", pg, "_box0"))
      shinyjs::show(paste0("sp_", pg, "_box1"))
    } else {
      shinyjs::show(paste0("sp_", pg, "_box0"))
      shinyjs::hide(paste0("sp_", pg, "_box1"))
    }
  }
})

# Runs one spatial analysis through the Run Log; stores the result and the labels
vst2_finish <- function(page, src, res) {
  # still running in the background R session, another analysis is running,
  # or it was cancelled: keep what the page shows
  if (inherits(res, "vst_bg_skip")) return(invisible(NULL))
  if (is.null(res)) {
    vst2_res[[page]] <- NULL
    shinyjs::hide(paste0("sp_", page, "_box2"))
    return(invisible(NULL))
  }
  vst2_res[[page]] <- res
  if (!is.null(res$labels)) vst2_store_labels(src, res$labels)
  shinyjs::show(paste0("sp_", page, "_box2"))
  invisible(NULL)
}
vst2_fail <- function(e) {
  if (inherits(e, "vst_bg_pending") || inherits(e, "vst_bg_skip")) return(structure(list(), class = "vst_bg_skip"))
  # a background run that failed was already reported (notification, Run Log)
  if (inherits(e, "vst_bg_failed")) return(NULL)
  msg <- conditionMessage(e)
  showNotification(paste("Spatial analysis failed:", msg), type = "error", duration = 20)
  NULL
}

# ---------------------------------------------------------------------------
# 1. Spatially variable genes
# ---------------------------------------------------------------------------
vst_bg_observeEvent(key = "sp_svg", input$sp_svg_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Spatially Variable Genes",
    params = capture_run_inputs("sp_svg_"),
    expr = {
      source_app_script("scripts/spatial_svg.R")
      sp_in <- vst2_sp_input(input$sp_svg_source)
      datainput_sp_svg(index_object = sp_in$object, index_method = input$sp_svg_method, index_ngenes = input$sp_svg_ngenes,
                       index_min_spots = input$sp_svg_min_spots, index_k = input$sp_svg_k, index_top = input$sp_svg_top,
                       index_max_spots = input$sp_svg_max_spots)
    }
  ), error = vst2_fail)
  vst2_finish("svg", input$sp_svg_source, res)
})
vst2_wire_plot("sp_svg1_plot", function() vst2_res$svg$plot1, "Spatially_variable_genes_maps", 14, 12)
vst2_wire_plot("sp_svg2_plot", function() vst2_res$svg$plot2, "Spatially_variable_genes_top30", 8, 8)
vst2_wire_table("sp_svg1_table", function() vst2_res$svg$table1, "Spatially_variable_genes")

# ---------------------------------------------------------------------------
# 2. Spatial domains
# ---------------------------------------------------------------------------
vst_bg_observeEvent(key = "sp_domain", input$sp_domain_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Spatial Domains",
    params = capture_run_inputs("sp_domain_"),
    expr = {
      source_app_script("scripts/spatial_domains.R")
      sp_in <- vst2_sp_input(input$sp_domain_source)
      datainput_sp_domain(index_object = sp_in$object, index_annotation_field = sp_in$field, index_method = input$sp_domain_method,
                          index_lambda = input$sp_domain_lambda, index_k = input$sp_domain_k,
                          index_resolution = input$sp_domain_resolution, index_npcs = input$sp_domain_npcs,
                          index_q = input$sp_domain_q, index_nrep = input$sp_domain_nrep,
                          index_compare = input$sp_domain_compare, index_markers = input$sp_domain_markers,
                          index_integrate = input$sp_domain_integrate)
    }
  ), error = vst2_fail)
  vst2_finish("domain", input$sp_domain_source, res)
})
vst2_wire_plot("sp_domain1_plot", function() vst2_res$domain$plot1, "Spatial_domains_map", 12, 10)
vst2_wire_plot("sp_domain2_plot", function() vst2_res$domain$plot2, "Spatial_domain_composition", 10, 7)
vst2_wire_plot("sp_domain3_plot", function() vst2_res$domain$plot3, "Spatial_domain_markers_dotplot", 14, 9)
vst2_wire_table("sp_domain1_table", function() vst2_res$domain$table1, "Spatial_domain_counts")
vst2_wire_table("sp_domain2_table", function() vst2_res$domain$table2, "Spatial_domain_markers")

# ---------------------------------------------------------------------------
# 3. Cell type deconvolution (RCTD)
# ---------------------------------------------------------------------------
vst2_deconv_ref_path <- reactive({
  if (identical(input$sp_deconv_ref_source, "example")) {
    return("example")
  }
  if (identical(input$sp_deconv_ref_source, "pcnsl")) {
    return("pcnsl")
  }
  f <- input$sp_deconv_ref_file
  if (is.null(f) || !nrow(f)) return(NULL)
  f$datapath[1]
})
vst2_deconv_ref_columns <- reactive({
  p <- vst2_deconv_ref_path()
  if (is.null(p)) return(NULL)
  if (p %in% c("example", "pcnsl")) return(if (identical(p, "pcnsl")) c("cell_types", "cell_types_fine") else "cell_types")
  tryCatch(vst2_env$vst_sp_reference_columns(p), error = function(e) {
    showNotification(paste("The reference could not be read:", conditionMessage(e)), type = "error", duration = 15)
    NULL
  })
})
# the GSE230207 example (primary CNS lymphoma) is deconvolved with its own
# tumour reference by default
observeEvent(input$multiple_sample_format, {
  if (identical(input$multiple_sample_format, "exampledata")) {
    updateSelectInput(session, "sp_deconv_ref_source", selected = "pcnsl")
  }
}, ignoreInit = TRUE)
output$sp_deconv_ref_column_ui <- renderUI({
  cols <- vst2_deconv_ref_columns()
  if (is.null(cols)) return(helpText("Upload a reference (or choose the example) to pick its cell type column."))
  sel <- intersect(c("cell_types", "cell_type", "celltype", "CellType", "cell_type_major", "annotation", "labels"), cols)[1]
  selectInput("sp_deconv_ref_column", label = "Cell type column of the reference", choices = cols, selected = sel %||% cols[1])
})
vst_bg_observeEvent(key = "sp_deconv", input$sp_deconv_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Cell Type Deconvolution",
    params = capture_run_inputs("sp_deconv_"),
    expr = {
      source_app_script("scripts/spatial_deconvolution.R")
      sp_in <- vst2_sp_input(input$sp_deconv_source)
      ref <- vst2_deconv_ref_path()
      if (is.null(ref)) stop("Upload a single-cell reference or choose the example reference.", call. = FALSE)
      if (identical(ref, "example")) ref <- vst_sp_example_reference_path()
      if (identical(ref, "pcnsl")) ref <- vst_sp_pcnsl_reference_path()
      datainput_sp_deconv(index_object = sp_in$object, index_annotation_field = sp_in$field, index_reference = ref,
                          index_ref_column = input$sp_deconv_ref_column, index_mode = input$sp_deconv_mode,
                          index_umi_min = input$sp_deconv_umi_min, index_max_spots = input$sp_deconv_max_spots,
                          index_cores = input$sp_deconv_cores, index_top = input$sp_deconv_top)
    }
  ), error = vst2_fail)
  vst2_finish("deconv", input$sp_deconv_source, res)
})
vst2_wire_plot("sp_deconv1_plot", function() vst2_res$deconv$plot1, "Deconvolution_dominant_cell_type", 12, 10)
vst2_wire_plot("sp_deconv2_plot", function() vst2_res$deconv$plot2, "Deconvolution_cell_type_weights", 14, 12)
vst2_wire_plot("sp_deconv3_plot", function() vst2_res$deconv$plot3, "Deconvolution_composition_per_cluster", 10, 7)
vst2_wire_table("sp_deconv1_table", function() vst2_res$deconv$table1, "Deconvolution_mean_weights_per_cluster")
vst2_wire_table("sp_deconv2_table", function() vst2_res$deconv$table2, "Deconvolution_weights_per_spot")

# ---------------------------------------------------------------------------
# 4. Niche and neighbourhood analysis
# ---------------------------------------------------------------------------
vst_bg_observeEvent(key = "sp_niche", input$sp_niche_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Niche and Neighborhood Analysis",
    params = capture_run_inputs("sp_niche_"),
    expr = {
      source_app_script("scripts/spatial_niche.R")
      sp_in <- vst2_sp_input(input$sp_niche_source)
      datainput_sp_niche(index_object = sp_in$object, index_annotation_field = sp_in$field, index_groupby = input$sp_niche_groupby,
                         index_k = input$sp_niche_k, index_n = input$sp_niche_n, index_perm = input$sp_niche_perm)
    }
  ), error = vst2_fail)
  vst2_finish("niche", input$sp_niche_source, res)
})
vst2_wire_plot("sp_niche1_plot", function() vst2_res$niche$plot1, "Niches_map", 12, 10)
vst2_wire_plot("sp_niche2_plot", function() vst2_res$niche$plot2, "Niche_composition", 10, 7)
vst2_wire_plot("sp_niche3_plot", function() vst2_res$niche$plot3, "Cell_type_colocalization", 9, 8)
vst2_wire_table("sp_niche1_table", function() vst2_res$niche$table1, "Niche_composition")
vst2_wire_table("sp_niche2_table", function() vst2_res$niche$table2, "Neighbourhood_enrichment")

# ---------------------------------------------------------------------------
# 5. Region and boundary analysis (lasso or interface)
# ---------------------------------------------------------------------------
vst2_region <- reactiveValues(regions = stats::setNames(character(), character()))
observeEvent(input$sp_region_source, {
  vst2_region$regions <- stats::setNames(character(), character())
}, ignoreInit = TRUE)

output$sp_region_sample_ui <- renderUI({
  b <- tryCatch(vst2_sp_input(input$sp_region_source), error = function(e) NULL)
  if (is.null(b)) return(NULL)
  samples <- sort(unique(as.character(b$object$orig.ident)))
  selectInput("sp_region_sample", label = "Sample to draw on", choices = samples, selected = samples[1])
})

vst2_lasso_points <- reactive({
  req(identical(input$sp_region_mode, "lasso"), input$sp_region_sample)
  b <- tryCatch(vst2_sp_input(input$sp_region_source), error = function(e) NULL)
  req(b)
  tryCatch(vst2_env$vst_sp_lasso_data(b$object, input$sp_region_sample, input$sp_region_groupby, b$field),
           error = function(e) { showNotification(conditionMessage(e), type = "warning", duration = 10); NULL })
})

if (requireNamespace("plotly", quietly = TRUE)) {
  output$sp_region_lasso_plot <- plotly::renderPlotly({
    d <- vst2_lasso_points()
    req(d)
    rg <- vst2_region$regions
    d$label <- ifelse(d$cell %in% names(rg), rg[d$cell], as.character(d$group))
    d$label[is.na(d$label)] <- "NA"
    size <- if (nrow(d) > 20000) 3 else if (nrow(d) > 5000) 4 else 6
    p <- plotly::plot_ly(d, x = ~x, y = ~y, key = ~cell, color = ~label, type = "scattergl", mode = "markers",
                         marker = list(size = size), text = ~paste0(cell, "<br>", group), hoverinfo = "text",
                         source = "sp_region")
    p <- plotly::layout(p, dragmode = "lasso",
                        xaxis = list(title = "x (&#181;m)", zeroline = FALSE),
                        yaxis = list(title = "y (&#181;m)", autorange = "reversed", scaleanchor = "x", zeroline = FALSE),
                        legend = list(itemsizing = "constant"))
    plotly::event_register(p, "plotly_selected")
  })
}

vst2_add_region <- function(label) {
  sel <- if (requireNamespace("plotly", quietly = TRUE)) plotly::event_data("plotly_selected", source = "sp_region") else NULL
  if (is.null(sel) || !NROW(sel) || is.null(sel$key)) {
    showNotification("Select spots/bins with the lasso (or box) tool first.", type = "warning", duration = 8)
    return(invisible(NULL))
  }
  d <- vst2_lasso_points()
  b <- vst2_sp_input(input$sp_region_source)
  cells <- vst2_env$vst_sp_expand_selection(b$object, input$sp_region_sample, d$cell, as.character(sel$key))
  rg <- vst2_region$regions
  rg[cells] <- label
  vst2_region$regions <- rg
  append_run_log_entry("Spatial Analysis", "Region and Boundary Analysis", status = "Completed",
                       message = paste0(length(cells), " spots/bins added to ", label, " (sample ", input$sp_region_sample, ")."),
                       console_text = paste0("[Region] ", length(cells), " spots/bins -> ", label))
  invisible(NULL)
}
observeEvent(input$sp_region_add_a, vst2_add_region("Region A"))
observeEvent(input$sp_region_add_b, vst2_add_region("Region B"))
observeEvent(input$sp_region_clear, {
  vst2_region$regions <- stats::setNames(character(), character())
})
output$sp_region_selection_text <- renderText({
  rg <- vst2_region$regions
  paste0("Region A: ", sum(rg == "Region A"), " spots/bins\nRegion B: ", sum(rg == "Region B"), " spots/bins")
})
output$sp_region_group_a_ui <- renderUI({
  v <- vst2_group_values(input$sp_region_source, input$sp_region_groupby)
  selectInput("sp_region_group_a", label = "Group A", choices = v, selected = v[1])
})
output$sp_region_group_b_ui <- renderUI({
  v <- vst2_group_values(input$sp_region_source, input$sp_region_groupby)
  selectInput("sp_region_group_b", label = "Group B", choices = v, selected = if (length(v) > 1) v[2] else v[1])
})
vst_bg_observeEvent(key = "sp_region", input$sp_region_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Region and Boundary Analysis",
    params = capture_run_inputs("sp_region_"),
    expr = {
      source_app_script("scripts/spatial_region.R")
      sp_in <- vst2_sp_input(input$sp_region_source)
      datainput_sp_region(index_object = sp_in$object, index_annotation_field = sp_in$field, index_mode = input$sp_region_mode,
                          index_regions = isolate(vst2_region$regions), index_groupby = input$sp_region_groupby,
                          index_group_a = input$sp_region_group_a, index_group_b = input$sp_region_group_b,
                          index_distance = input$sp_region_distance, index_test = input$sp_region_test,
                          index_logfc = input$sp_region_logfc, index_minpct = input$sp_region_minpct)
    }
  ), error = vst2_fail)
  vst2_finish("region", input$sp_region_source, res)
})
vst2_wire_plot("sp_region1_plot", function() vst2_res$region$plot1, "Regions_map", 12, 10)
vst2_wire_plot("sp_region2_plot", function() vst2_res$region$plot2, "Region_volcano_plot", 9, 7)
vst2_wire_plot("sp_region3_plot", function() vst2_res$region$plot3, "Region_top_genes_dotplot", 12, 6)
vst2_wire_table("sp_region1_table", function() vst2_res$region$table1, "Region_differential_expression")
vst2_wire_table("sp_region2_table", function() vst2_res$region$table2, "Spots_per_region")

# ---------------------------------------------------------------------------
# 6. Differential spatial patterns (conditions)
# ---------------------------------------------------------------------------
vst_bg_observeEvent(key = "sp_dsp", input$sp_dsp_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Differential Spatial Patterns",
    params = capture_run_inputs("sp_dsp_"),
    expr = {
      source_app_script("scripts/spatial_dsp.R")
      sp_in <- vst2_sp_input(input$sp_dsp_source)
      datainput_sp_dsp(index_object = sp_in$object, index_annotation_field = sp_in$field, index_groupby = input$sp_dsp_groupby,
                       index_method = input$sp_dsp_method, index_min_counts = input$sp_dsp_min_counts, index_top = input$sp_dsp_top,
                       index_blocks = input$sp_dsp_blocks)
    }
  ), error = vst2_fail)
  vst2_finish("dsp", input$sp_dsp_source, res)
})
vst2_wire_plot("sp_dsp1_plot", function() vst2_res$dsp$plot1, "Differential_spatial_patterns_maps", 12, 12)
vst2_wire_plot("sp_dsp2_plot", function() vst2_res$dsp$plot2, "Differential_spatial_patterns_pseudobulk", 12, 8)
vst2_wire_table("sp_dsp1_table", function() vst2_res$dsp$table1, "Differential_spatial_patterns_genes")
vst2_wire_table("sp_dsp2_table", function() vst2_res$dsp$table2, "Differential_spatial_patterns_domains")

# ---------------------------------------------------------------------------
# 7. Copy number inference
# ---------------------------------------------------------------------------
output$sp_cnv_reference_ui <- renderUI({
  v <- vst2_group_values(input$sp_cnv_source, input$sp_cnv_groupby)
  guess <- v[grepl("immune|t cell|b cell|macrophage|strom|fibro|endothel|myeloid|nk|plasma|normal", v, ignore.case = TRUE)]
  pickerInput("sp_cnv_reference", label = "Normal reference groups", choices = v, selected = guess, multiple = TRUE,
              options = list(`actions-box` = TRUE, `live-search` = TRUE))
})
vst_bg_observeEvent(key = "sp_cnv", input$sp_cnv_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Copy Number Inference",
    params = capture_run_inputs("sp_cnv_"),
    expr = {
      source_app_script("scripts/spatial_cnv.R")
      sp_in <- vst2_sp_input(input$sp_cnv_source)
      datainput_sp_cnv(index_object = sp_in$object, index_annotation_field = sp_in$field, index_method = input$sp_cnv_method,
                       index_species = input$sp_cnv_species, index_groupby = input$sp_cnv_groupby,
                       index_reference = input$sp_cnv_reference, index_window = input$sp_cnv_window,
                       index_clones = input$sp_cnv_clones)
    }
  ), error = vst2_fail)
  vst2_finish("cnv", input$sp_cnv_source, res)
})
vst2_wire_plot("sp_cnv1_plot", function() vst2_res$cnv$plot1, "CNV_profile_by_chromosome", 14, 8)
vst2_wire_plot("sp_cnv2_plot", function() vst2_res$cnv$plot2, "CNV_score_map", 12, 10)
vst2_wire_plot("sp_cnv3_plot", function() vst2_res$cnv$plot3, "CNV_clones_map", 12, 10)
vst2_wire_table("sp_cnv1_table", function() vst2_res$cnv$table1, "CNV_score_per_group")
vst2_wire_table("sp_cnv2_table", function() vst2_res$cnv$table2, "CNV_score_per_spot")

# ---------------------------------------------------------------------------
# 8. Pathway and TF activity
# ---------------------------------------------------------------------------
observe({
  type <- input$sp_activity_type %||% "progeny"
  if (identical(type, "custom")) shinyjs::show("sp_activity_genes") else shinyjs::hide("sp_activity_genes")
  if (type %in% c("progeny", "tf")) shinyjs::show("sp_activity_method") else shinyjs::hide("sp_activity_method")
})
vst_bg_observeEvent(key = "sp_activity", input$sp_activity_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Pathway and TF Activity",
    params = capture_run_inputs("sp_activity_"),
    expr = {
      source_app_script("scripts/spatial_activity.R")
      sp_in <- vst2_sp_input(input$sp_activity_source)
      datainput_sp_activity(index_object = sp_in$object, index_annotation_field = sp_in$field, index_type = input$sp_activity_type,
                            index_species = input$sp_activity_species, index_groupby = input$sp_activity_groupby,
                            index_method = input$sp_activity_method, index_top = input$sp_activity_top,
                            index_genes = input$sp_activity_genes)
    }
  ), error = vst2_fail)
  vst2_finish("activity", input$sp_activity_source, res)
})
vst2_wire_plot("sp_activity1_plot", function() vst2_res$activity$plot1, "Activity_maps", 14, 12)
vst2_wire_plot("sp_activity2_plot", function() vst2_res$activity$plot2, "Activity_per_group_heatmap", 12, 7)
vst2_wire_table("sp_activity1_table", function() vst2_res$activity$table1, "Activity_per_group")

# ---------------------------------------------------------------------------
# 9. Spatial gradients
# ---------------------------------------------------------------------------
output$sp_gradient_anchor_ui <- renderUI({
  v <- vst2_group_values(input$sp_gradient_source, input$sp_gradient_groupby)
  pickerInput("sp_gradient_anchor", label = "Group(s) that form the region", choices = v, selected = v[1], multiple = TRUE,
              options = list(`actions-box` = TRUE, `live-search` = TRUE))
})
vst_bg_observeEvent(key = "sp_gradient", input$sp_gradient_submit, {
  res <- tryCatch(run_logged_analysis(
    section = "Spatial Analysis",
    action = "Spatial Gradients",
    params = capture_run_inputs("sp_gradient_"),
    expr = {
      source_app_script("scripts/spatial_gradient.R")
      sp_in <- vst2_sp_input(input$sp_gradient_source)
      datainput_sp_gradient(index_object = sp_in$object, index_annotation_field = sp_in$field, index_groupby = input$sp_gradient_groupby,
                            index_anchor = input$sp_gradient_anchor, index_maxdist = input$sp_gradient_maxdist,
                            index_bins = input$sp_gradient_bins, index_ngenes = input$sp_gradient_ngenes,
                            index_top = input$sp_gradient_top)
    }
  ), error = vst2_fail)
  vst2_finish("gradient", input$sp_gradient_source, res)
})
vst2_wire_plot("sp_gradient1_plot", function() vst2_res$gradient$plot1, "Distance_from_region_map", 12, 10)
vst2_wire_plot("sp_gradient2_plot", function() vst2_res$gradient$plot2, "Gradient_gene_trends", 12, 6)
vst2_wire_plot("sp_gradient3_plot", function() vst2_res$gradient$plot3, "Gradient_heatmap", 10, 8)
vst2_wire_table("sp_gradient1_table", function() vst2_res$gradient$table1, "Gradient_genes")

# ---------------------------------------------------------------------------
# Help dialogs
# ---------------------------------------------------------------------------
vst2_help("info_btn_sp_svg", "Spatially Variable Genes",
  p("Finds genes whose expression is organised in space rather than scattered at random. Each sample is tested on its own coordinates; genes are ranked within each sample and the ranks are averaged."),
  tags$ul(
    tags$li(tags$b("SPARK-X"), " (Zhu et al. 2021, Genome Biology): fast non-parametric test with several spatial kernels; suited to Visium and Visium HD."),
    tags$li(tags$b("Moran's I"), " (built-in): spatial autocorrelation on the k nearest neighbours with a z-test."),
    tags$li(tags$b("nnSVG"), " (Weber et al. 2023, Nature Communications): Gaussian-process model; most accurate but slow, so at most 500 genes are tested.")
  ),
  p("Outputs: maps of the top genes, a bar chart of the 30 highest-ranked genes, and the full table (per-sample statistics, adjusted p-values, mean rank).")
)
vst2_help("info_btn_sp_domain", "Spatial Domains",
  p("Groups spots/bins into tissue domains using both their expression and the expression of their neighbours."),
  tags$ul(
    tags$li(tags$b("BANKSY"), " (Singhal et al. 2024, Nature Genetics): augments each spot with its neighbourhood mean; lambda sets the weight of the neighbourhood. Standard Visium: lambda 0.2, k_geom 6. Visium HD: lambda 0.8, k_geom 15-30."),
    tags$li(tags$b("Built-in"), ": the same idea (Gaussian-weighted neighbourhood mean) without the Banksy package."),
    tags$li(tags$b("BayesSpace"), " (Zhao et al. 2021, Nature Biotechnology): Bayesian clustering on the Visium spot grid; standard Visium only, fixed number of domains.")
  ),
  p("With several samples, Harmony integrates the principal components so that the same domain is found in every sample. Domains are saved as 'spatial_domain' and appear as a grouping option on the other Spatial Analysis pages.")
)
vst2_help("info_btn_sp_deconv", "Cell Type Deconvolution",
  p("Estimates the cell type mix of each spot/bin with RCTD (spacexr; Cable et al. 2022, Nature Biotechnology) and a single-cell reference of the same tissue and species."),
  tags$ul(
    tags$li(tags$b("Full"), ": any number of cell types per spot - standard Visium 55 um spots."),
    tags$li(tags$b("Doublet"), ": at most two cell types - Visium HD 8 um bins and segmented cells."),
    tags$li(tags$b("Multi"), ": up to four cell types per spot.")
  ),
  p("The reference is an .rds file with a Seurat or SingleCellExperiment object (raw counts plus a cell type column). The example reference is the small lymph node reference of the spacexr package (human, 11 cell types), useful to try the page."),
  p("Large Visium HD data are deconvolved on a random subset; other spots/bins take the mean weights of their 5 nearest deconvolved neighbours in PCA space.")
)
vst2_help("info_btn_sp_niche", "Niche and Neighborhood Analysis",
  p("Describes each spot/bin by the cell type mix of its k nearest neighbours and clusters these profiles into niches (the approach of Seurat BuildNicheAssay)."),
  p("Co-localization counts how often two cell types are neighbours compared with random relabelling (permutations); positive z-scores mean the types sit together more than expected (squidpy-style neighbourhood enrichment)."),
  p("Use cell type predictions, deconvolution results or spatial domains as the labels. Niches are saved as 'niche'.")
)
vst2_help("info_btn_sp_region", "Region and Boundary Analysis",
  p(tags$b("Lasso"), ": choose a sample, draw around spots/bins with the lasso tool, and add them to Region A or Region B. Then compare A with B or A with all other spots."),
  p(tags$b("Interface"), ": spots of group A within the chosen distance of group B form 'A interface'; the rest of A forms 'A core'. Compare the interface with the core, or with all other spots - for example the tumour-immune border."),
  p("Differential expression uses the Wilcoxon rank-sum test (presto when installed) on log-normalised data. Regions are saved as 'region'.")
)
vst2_help("info_btn_sp_dsp", "Differential Spatial Patterns",
  p("Finds genes whose spatial pattern changes between conditions (the sample groups defined on the Sample Groups and QC Filtering page), using DESpace (Cai et al. 2024, Bioinformatics) or the same pseudobulk edgeR model built in."),
  p("Counts are summed per sample and domain and the domain-by-condition interaction is tested. Run Spatial Domains first, or use clusters or cell types as the spatial structure."),
  p("Replicates: with two or more samples per condition, the samples are the replicates (recommended). When a condition has a single sample (for example the GSE230207 example without sample groups, where each sample is its own condition), each sample is split into spatially contiguous blocks (k-means on the spot/bin coordinates) that act as pseudo-replicates. Their variability is only the variability within one tissue section, so p-values are optimistic and the results are exploratory."),
  p("One condition: with a single sample (for example a Visium HD sample), or several samples in one group, there is nothing to compare between conditions. The page then finds spatially variable patterns instead: genes whose expression differs between the spatial domains (edgeR on the pseudobulk counts per domain, the model of DESpace's spatially variable gene test, with spatial blocks as pseudo-replicates for a single sample)."),
  p("The domain-level table tests each domain against the rest of the tissue.")
)
vst2_help("info_btn_sp_cnv", "Copy Number Inference",
  p("Infers large-scale copy number changes from expression averaged over neighbouring genes along each chromosome, relative to normal reference spots - the approach of inferCNV, made fast and spatial by fastCNV (Visium and Visium HD)."),
  p("Choose groups expected to be normal (immune, stromal or endothelial cells) as the reference. The CNV score summarises the deviation of each spot; CNV clones group spots with similar profiles, which often outline tumour subclones."),
  p("fastCNV supports human data; the built-in method works for human and mouse (gene positions from Ensembl)."),
  p("CNV clones are k-means clusters of the genomic window scores (after PCA); windows without any copy-number change are ignored, and normal tissue without changes gives a single clone C1. fastCNV works on dense matrices: for Visium HD, 16 um bins need about four times less memory than 8 um bins.")
)
vst2_help("info_btn_sp_activity", "Pathway and TF Activity",
  p("Scores biological activities in every spot/bin and maps them on the tissue."),
  tags$ul(
    tags$li(tags$b("PROGENy"), ": 14 signalling pathways from footprint genes (Schubert et al. 2018)."),
    tags$li(tags$b("CollecTRI / DoRothEA"), ": transcription factor activity from regulons, with decoupleR (Badia-i-Mompel et al. 2022)."),
    tags$li(tags$b("Hallmark / own genes"), ": gene-set scores with UCell (Andreatta and Carmona 2021).")
  ),
  p("The most variable activities are mapped and the mean activity per group is shown as a heatmap.")
)
vst2_help("info_btn_sp_gradient", "Spatial Gradients",
  p("Measures the distance (um) of every spot/bin to the nearest spot of a chosen region - for example a tumour domain, a cell type or a niche - and tests each gene for a monotonic trend with distance (Spearman correlation), as in SPATA2 spatial annotation screening."),
  p("Outputs: a distance map, trend lines and a heatmap of the top genes across distance bins, and the full gene table. The distance is saved as 'distance_to_region'.")
)

# ---------------------------------------------------------------------------
# Bulk Downloads entries (appended to bulk_download_groups() in server.R)
# ---------------------------------------------------------------------------
vst2_bulk_groups <- function() {
  strip <- function(r) {
    if (is.null(r)) return(NULL)
    r$object <- NULL
    r$labels <- NULL
    r$text_summary <- NULL
    r
  }
  sp <- function(page, folder, labels, sizes) {
    bulk_group(
      folder = folder,  # one folder per page, named as in the menu
      trigger = paste0("sp_", page, "_submit"),
      result = function() strip(vst2_res[[page]]),
      labels = labels,
      sizes = sizes
    )
  }
  list(
    sp("svg", "Spatial Statistics",
       c(plot1 = "Top_SVG_maps", plot2 = "Top30_SVG_ranks", table1 = "Spatially_variable_genes", table2 = "Spatially_variable_genes_per_sample"),
       list(plot1 = c(width = 14, height = 12), plot2 = c(width = 8, height = 8))),
    sp("domain", "Spatial Domains",
       c(plot1 = "Spatial_domains_map", plot2 = "Domain_composition", plot3 = "Domain_markers_dotplot",
         table1 = "Spots_per_domain", table2 = "Domain_markers"),
       list(plot1 = c(width = 12, height = 10), plot2 = c(width = 10, height = 7), plot3 = c(width = 14, height = 9))),
    sp("deconv", "Cell Type Deconvolution",
       c(plot1 = "Dominant_cell_type_map", plot2 = "Cell_type_weight_maps", plot3 = "Composition_per_cluster",
         table1 = "Mean_weights_per_cluster", table2 = "Weights_per_spot"),
       list(plot1 = c(width = 12, height = 10), plot2 = c(width = 14, height = 12), plot3 = c(width = 10, height = 7))),
    sp("niche", "Neighborhoods and Niches",
       c(plot1 = "Niches_map", plot2 = "Niche_composition", plot3 = "Cell_type_colocalization",
         table1 = "Niche_composition", table2 = "Neighbourhood_enrichment"),
       list(plot1 = c(width = 12, height = 10), plot2 = c(width = 10, height = 7), plot3 = c(width = 9, height = 8))),
    sp("region", "Region and Boundary Analysis",
       c(plot1 = "Regions_map", plot2 = "Volcano_plot", plot3 = "Top_genes_dotplot",
         table1 = "Differential_expression", table2 = "Spots_per_region"),
       list(plot1 = c(width = 12, height = 10), plot2 = c(width = 9, height = 7), plot3 = c(width = 12, height = 6))),
    sp("dsp", "Differential Spatial Patterns",
       c(plot1 = "Top_genes_maps", plot2 = "Pseudobulk_by_domain_and_condition", table1 = "Gene_level_results", table2 = "Domain_level_results"),
       list(plot1 = c(width = 12, height = 12), plot2 = c(width = 12, height = 8))),
    sp("cnv", "Spatial CNV",
       c(plot1 = "CNV_profile_by_chromosome", plot2 = "CNV_score_map", plot3 = "CNV_clones_map",
         table1 = "CNV_score_per_group", table2 = "CNV_score_per_spot"),
       list(plot1 = c(width = 14, height = 8), plot2 = c(width = 12, height = 10), plot3 = c(width = 12, height = 10))),
    sp("activity", "Pathway and TF Activity",
       c(plot1 = "Activity_maps", plot2 = "Activity_per_group_heatmap", table1 = "Activity_per_group", table2 = "Activity_per_spot"),
       list(plot1 = c(width = 14, height = 12), plot2 = c(width = 12, height = 7))),
    sp("gradient", "Spatial Gradients",
       c(plot1 = "Distance_from_region_map", plot2 = "Gene_trends", plot3 = "Distance_bin_heatmap", table1 = "Gradient_genes"),
       list(plot1 = c(width = 12, height = 10), plot2 = c(width = 12, height = 6), plot3 = c(width = 10, height = 8)))
  )
}
