# =====================================================================
# VisiumFlow :: ui.R
# ScMDAVis-style dashboard: left sidebar menu (built from VST_TAB_MAP in
# global.R), one page per analysis step, solid-header boxes.
# =====================================================================
library(shiny)
library(shinythemes)
library(DT)
library(shinyjs)
library(shinyWidgets)
library(shinycssloaders)
library(shinydashboard)

gpt_celltype_model_choices <- c(
  "GPT-6 Astra (limited rollout)" = "gpt-6-astra",
  "GPT-5.6 Sol" = "gpt-5.6-sol",
  "GPT-5.6 Terra" = "gpt-5.6-terra",
  "GPT-5.6 Luna" = "gpt-5.6-luna",
  "GPT-5.5" = "gpt-5.5",
  "GPT-5.4" = "gpt-5.4",
  "GPT-5.4 Mini" = "gpt-5.4-mini",
  "GPT-5.4 Nano" = "gpt-5.4-nano",
  "GPT-5.2" = "gpt-5.2",
  "GPT-5.1" = "gpt-5.1",
  "GPT-5" = "gpt-5",
  "GPT-5 Mini" = "gpt-5-mini",
  "GPT-5 Nano" = "gpt-5-nano",
  "GPT-4.1" = "gpt-4.1",
  "GPT-4.1 Mini" = "gpt-4.1-mini",
  "GPT-4o" = "gpt-4o",
  "GPT-4o Mini" = "gpt-4o-mini"
)


timeoutSeconds <- 86400

inactivity <- sprintf("function idleTimer() {
var t = setTimeout(logout, %s);
window.onmousemove = resetTimer; // catches mouse movements
window.onmousedown = resetTimer; // catches mouse movements
window.onclick = resetTimer;     // catches mouse clicks
window.onscroll = resetTimer;    // catches scrolling
window.onkeypress = resetTimer;  //catches keyboard actions

function logout() {
Shiny.setInputValue('timeOut', '%ss')
}

function resetTimer() {
clearTimeout(t);
t = setTimeout(logout, %s);  // time is in milliseconds (1000 is 1 second)
}
}
idleTimer();", timeoutSeconds*1000, timeoutSeconds, timeoutSeconds*1000)

# one box style for every page: menus blue, figures orange, tables green,
# each figure and table in its own collapsible box (scripts/ui_restyle.R)
source(vstdavis_app_file("scripts", "ui_restyle.R"), local = TRUE)

shinyUI(vst_restyle_ui(
  dashboardPage(
    skin = "black",
    title = "VisiumFlow",
    dashboardHeader(
      title = "VisiumFlow", titleWidth = 290,
      shiny::tags$li(class = "dropdown", shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", icon("globe"), " Gudalab-Rtools"))
    ),
    dashboardSidebar(
      width = 290,
      vst_sidebar_menu("menu_tabs")
    ),
    dashboardBody(
      useShinyjs(),
    shiny::tags$head(
      shiny::tags$style(HTML("
      /* ---- ScMDAVis-style dashboard look ---- */
      .content-wrapper, .right-side { background: #f4f6f9; }
      .box { border-radius: 4px; box-shadow: 0 1px 3px rgba(0,0,0,.10); border-top: 3px solid #3c8dbc; overflow: visible; }
      .box-body { overflow: visible; }
      .small-box { border-radius: 6px; }
      .shiny-plot-output { width: 100% !important; }
      .box-body .btn { white-space: normal; }
      /* a titled box whose body is hidden by shinyjs (step not reached yet) disappears completely */
      .box:not(.vst-box):not(.collapsed-box):has(> .box-body[style*='display: none']) { display: none; }
      .vst-page-header { display: flex; align-items: baseline; gap: 12px; margin: 0 0 12px 2px; flex-wrap: wrap; }
      .vst-page-header h2 { margin: 0; font-size: 22px; font-weight: 600; color: #2c3e50; }
      .vst-page-header h2 .fa, .vst-page-header h2 .fas, .vst-page-header h2 svg { margin-right: 8px; color: #3c8dbc; }
      .vst-page-group { color: #6e7781; font-size: 13px; }
      .main-header .logo { font-weight: 700; letter-spacing: .3px; }
      .sidebar-menu .treeview-menu > li > a { white-space: normal; line-height: 1.3; padding-top: 6px; padding-bottom: 6px; }
      .sidebar-menu > li > a { white-space: normal; }
      /* workflow pages that are not unlocked yet: greyed out with a lock, not clickable */
      .sidebar-menu li .vst-lock-icon { display: none; }
      .sidebar-menu li.vst-menu-locked { cursor: not-allowed; }
      .sidebar-menu li.vst-menu-locked > a { pointer-events: none; opacity: .45; }
      .sidebar-menu li.vst-menu-locked .vst-lock-icon { display: inline-block; float: right; margin: 2px 4px 0 6px; font-size: 11px; }
      .vst-dots-switch { display: inline-block; vertical-align: middle; margin: 0 0 0 14px; }
      .vst-dots-switch .form-group { margin: 0; }
      .vst-dots-switch .material-switch { margin-top: 0; }
      .vst-bulk-track { margin-bottom: 12px; }
      #export_inventory { white-space: pre-wrap; word-break: break-word; max-height: 420px; overflow: auto; }
      .vst-bulk-track .progress-bar { transition: width .3s ease; }
      pre.vst-bulk-status { white-space: pre-wrap; word-break: break-word; max-height: 160px; overflow: auto; }
      .vst-cancel-row { display: flex; align-items: center; flex-wrap: wrap; gap: 12px; margin: 2px 0 14px 0; }
      .vst-cancel-row .help-block { margin: 0; flex: 1 1 260px; }
      .vst-cancel-row .bttn[disabled] { opacity: .45; cursor: not-allowed; }
      /* Home page */
      .vst-subhead { margin: 14px 0 6px 0; padding-top: 10px; border-top: 1px dashed #d2d6de; color: #333; }
        .vst-hero { background: linear-gradient(120deg, #1f3b57 0%, #3c8dbc 100%); color: #fff; border-radius: 6px; padding: 28px 30px; margin-bottom: 18px; box-shadow: 0 1px 3px rgba(0,0,0,.15); }
      .vst-hero h1 { margin: 0 0 6px; font-size: 34px; font-weight: 700; }
      .vst-hero .lead { font-size: 18px; margin-bottom: 10px; opacity: .95; }
      .vst-hero p { max-width: 980px; font-size: 15px; }
      .vst-hero-actions { margin-top: 16px; display: flex; flex-wrap: wrap; gap: 10px; }
      .vst-hero-actions .btn { border-radius: 4px; }
      .vst-hero-actions .btn-primary { background: #fff; color: #1f3b57; border-color: #fff; font-weight: 600; }
      .vst-hero-actions .btn-primary:hover { background: #eaf2f8; color: #1f3b57; }
      .small-box .inner p { font-size: 14px; }
      .small-box h3 { font-size: 34px; }
      .vst-hero-actions .btn-default { background: rgba(255,255,255,.12); color: #fff; border-color: rgba(255,255,255,.55); }
      .vst-hero-actions .btn-default:hover { background: rgba(255,255,255,.25); color: #fff; }
      .vst-flow { display: flex; flex-wrap: wrap; gap: 8px; align-items: stretch; }
      .vst-flow .step { flex: 1 1 150px; background: #fff; border: 1px solid #d2d6de; border-left: 4px solid #3c8dbc; border-radius: 4px; padding: 10px 12px; }
      .vst-flow .step b { display: block; color: #2c3e50; margin-bottom: 3px; }
      .vst-flow .step span { color: #555; font-size: 13px; }
      .vst-flow .step.new { border-left-color: #00a65a; }
      .vst-flow .arrow { align-self: center; color: #9aa5b1; font-size: 18px; }
      .vst-feature-list { padding-left: 18px; margin: 0; }
      .vst-feature-list li { margin-bottom: 6px; }
      .vst-badge-new { display: inline-block; background: #00a65a; color: #fff; font-size: 11px; font-weight: 700; padding: 1px 6px; border-radius: 3px; margin-left: 6px; vertical-align: 1px; }
      #view_count { font-weight: 700; }
      ")),
      shiny::tags$style(HTML(vst_restyle_css)),
      # idle timer (24 h): the server closes the session and the page says why
      # (scripts/davis_common.R)
      davis_idle_timeout_ui(timeoutSeconds / 3600),
      # Sidebar helpers used by server.R:
      #  - vst_menu_visibility: lock / unlock a sidebar page (step-by-step workflow;
      #    locked pages stay listed, greyed out with a lock; the server unlocks a
      #    page when the step before it has finished, see vst_tab_ready in server.R)
      #  - vst_set_input: keep the older tab ids (multiple_tabsets, ...) in step with the sidebar
      shiny::tags$script(HTML(paste0("window.VST_LOCKED_TITLE = ", jsonlite::toJSON(VST_LOCKED_TITLE, auto_unbox = TRUE), ";"))),
      shiny::tags$script(HTML("
      (function() {
        function menuItem(tab) {
          return $('.sidebar-menu a[data-value=' + JSON.stringify(tab) + ']').closest('li');
        }
        function setLocked(tab, locked) {
          var li = menuItem(tab);
          if (!li.length) return;
          li.toggleClass('vst-menu-locked', locked);
          var a = li.children('a');
          if (locked) {
            li.attr('title', window.VST_LOCKED_TITLE || '');
            a.attr('aria-disabled', 'true').attr('tabindex', '-1');
          } else {
            li.removeAttr('title');
            a.removeAttr('aria-disabled').removeAttr('tabindex');
          }
        }
        window.vstSetMenuLocked = setLocked;
        function register() {
          Shiny.addCustomMessageHandler('vst_menu_visibility', function(m) { setLocked(m.tab, !m.show); });
          // Bulk Downloads progress bar and status, updated while the ZIP is built
          Shiny.addCustomMessageHandler('vst_bulk_progress', function(m) {
            var bar = document.getElementById('vst_bulk_bar');
            var st = document.getElementById('vst_bulk_status');
            if (bar) {
              var pct = Math.max(0, Math.min(100, Math.round(m.percent || 0)));
              bar.style.width = pct + '%';
              bar.textContent = pct + '%';
              bar.setAttribute('aria-valuenow', pct);
              bar.className = 'progress-bar ' + (m.state === 'running' ? 'progress-bar-info progress-bar-striped active' :
                m.state === 'done' ? 'progress-bar-success' : m.state === 'failed' ? 'progress-bar-danger' : 'progress-bar-info');
            }
            if (st && typeof m.text === 'string') st.textContent = m.text;
          });
          Shiny.addCustomMessageHandler('vst_set_input', function(m) {
            Shiny.setInputValue(m.id, m.value, {priority: 'event'});
          });
        }
        if (window.Shiny && Shiny.addCustomMessageHandler) { register(); }
        else { $(document).one('shiny:connected', register); }

        // settings column (scripts/ui_restyle.R): stays in view while the
        // results scroll, when it fits the window (a taller one scrolls)
        var fitPending = false;
        function fitSettings() {
          if (fitPending) return;
          fitPending = true;
          window.requestAnimationFrame(function() {
            fitPending = false;
            var room = window.innerHeight - 80;
            var cols = document.querySelectorAll('.vst-settings-col');
            for (var i = 0; i < cols.length; i++) {
              var c = cols[i], res = c.parentNode.querySelector('.vst-results-col');
              var fits = c.offsetHeight > 0 && c.offsetHeight < room && res && res.offsetHeight > c.offsetHeight + 40;
              if (fits !== c.classList.contains('vst-sticky')) c.classList.toggle('vst-sticky', fits);
            }
          });
        }
        $(window).on('resize', fitSettings);
        $(document).on('shown.bs.tab shown shiny:value shiny:visualchange', function() { setTimeout(fitSettings, 150); });
        $(document).on('click', '.box .btn-box-tool', function() { setTimeout(fitSettings, 600); });
      })();
      "))
    ),
      tabItems(
      tabItem(
        tabName = "home",
        fluidRow(
          column(
            width = 12,
            shiny::tags$div(
              class = "vst-hero",
              shiny::tags$h1("VisiumFlow"),
              shiny::tags$p(
                "A browser-based R Shiny application for 10x Genomics Visium and Visium HD spatial transcriptomics.",
                "Upload Space Ranger outputs (spots, Visium HD bins or Visium HD cell segmentations) and move from QC,",
                "normalization and clustering to spatial domains, cell type deconvolution, niches, region comparisons,",
                "copy-number and pathway activity maps, without writing code."
              ),
              shiny::tags$div(
                class = "vst-hero-actions",
                actionButton("home_go_start", "Start an analysis", icon = icon("play"), class = "btn-primary btn-lg"),
                actionButton("home_go_example", "Try the Visium example", icon = icon("flask"), class = "btn-default btn-lg"),
                actionButton("home_go_example_hd", "Try the Visium HD example", icon = icon("border-all"), class = "btn-default btn-lg"),
                actionButton("home_go_spatial", "Spatial Analysis", icon = icon("map-location-dot"), class = "btn-default btn-lg"),
                actionButton("home_go_manual", "Read the manual", icon = icon("book-open"), class = "btn-default btn-lg")
              )
            )
          )
        ),
        fluidRow(
          shinydashboard::valueBox("4", "Visium input types: Space Ranger h5, matrix files, Visium HD bins and Visium HD cell segmentation", icon = icon("file-import"), color = "light-blue", width = 3),
          shinydashboard::valueBox("9", "New spatial analyses in the Spatial Analysis menu", icon = icon("map-location-dot"), color = "green", width = 3),
          shinydashboard::valueBox("8", "Figure formats, CSV tables and a one-click bulk ZIP", icon = icon("file-image"), color = "purple", width = 3),
          shinydashboard::valueBox(textOutput("view_count", inline = TRUE), "Total views", icon = icon("users"), color = "teal", width = 3)
        ),
        fluidRow(
          box(
            width = 12, title = "Workflow", status = "primary", solidHeader = TRUE,
            shiny::tags$div(
              class = "vst-flow",
              shiny::tags$div(class = "step", shiny::tags$b("1. Upload"), shiny::tags$span("Space Ranger ZIPs for Visium, Visium HD bins or Visium HD cell segmentations, or a saved VisiumFlow object")),
              shiny::tags$div(class = "arrow", HTML("&#10140;")),
              shiny::tags$div(class = "step", shiny::tags$b("2. QC and groups"), shiny::tags$span("Thresholds, spatial outlier detection, up to six sample groups")),
              shiny::tags$div(class = "arrow", HTML("&#10140;")),
              shiny::tags$div(class = "step", shiny::tags$b("3. Normalize and cluster"), shiny::tags$span("SCTransform, LogNormalize or SpaNorm; Harmony/CCA/RPCA; sketch clustering for Visium HD")),
              shiny::tags$div(class = "arrow", HTML("&#10140;")),
              shiny::tags$div(class = "step", shiny::tags$b("4. Annotate"), shiny::tags$span("Markers, ScType, SingleR, GPTCelltype or your own labels")),
              shiny::tags$div(class = "arrow", HTML("&#10140;")),
              shiny::tags$div(class = "step new", shiny::tags$b("5. Spatial Analysis"), shiny::tags$span("SVGs, domains, deconvolution, niches, regions, CNV, activity, gradients")),
              shiny::tags$div(class = "arrow", HTML("&#10140;")),
              shiny::tags$div(class = "step", shiny::tags$b("6. Advanced and export"), shiny::tags$span("GO, pathways, GSEA, CellChat, trajectory, hdWGCNA; bulk ZIP and Run Log"))
            )
          )
        ),
        fluidRow(
          box(
            width = 4, title = "Core workflow", status = "primary", solidHeader = TRUE,
            shiny::tags$ul(
              class = "vst-feature-list",
              shiny::tags$li(shiny::tags$b("Visium Analysis:"), " upload and stats, sample groups and QC filtering, normalization and PCA, clustering, marker identification, cell type prediction, cluster-based and condition-based plots."),
              shiny::tags$li(shiny::tags$b("Subclustering:"), " re-analyse selected clusters, cell types or cells expressing (or not expressing) genes of interest with the same steps."),
              shiny::tags$li(shiny::tags$b("Inputs:"), " filtered_feature_bc_matrix.h5 or matrix/features/barcodes with the spatial folder, Visium HD binned outputs (2, 8 or 16 um) and Visium HD segmented outputs (cell segmentation). VisiumFlow is dedicated to 10x Genomics Visium data.")
            )
          ),
          box(
            width = 4, title = HTML("Spatial Analysis <span class='vst-badge-new'>NEW</span>"), status = "success", solidHeader = TRUE,
            shiny::tags$ul(
              class = "vst-feature-list",
              shiny::tags$li(shiny::tags$b("Spatially variable genes:"), " SPARK-X, Moran's I or nnSVG."),
              shiny::tags$li(shiny::tags$b("Spatial domains:"), " BANKSY (neighbourhood-augmented clustering) or BayesSpace."),
              shiny::tags$li(shiny::tags$b("Cell type deconvolution:"), " RCTD (spacexr) with your own single-cell reference."),
              shiny::tags$li(shiny::tags$b("Niche and neighbourhood:"), " niche clustering and cell type co-localization enrichment."),
              shiny::tags$li(shiny::tags$b("Region and boundary analysis:"), " lasso-select regions or detect interfaces between two groups, then compare them."),
              shiny::tags$li(shiny::tags$b("Differential spatial patterns:"), " DESpace across conditions."),
              shiny::tags$li(shiny::tags$b("Spatial CNV, pathway/TF activity and gradients:"), " fastCNV, PROGENy/CollecTRI with decoupleR, UCell signatures and distance-to-region gene screening.")
            )
          ),
          box(
            width = 4, title = "Advanced analysis", status = "primary", solidHeader = TRUE,
            shiny::tags$ul(
              class = "vst-feature-list",
              shiny::tags$li(shiny::tags$b("Correlation network:"), " cluster correlation matrix and network (genesorteR)."),
              shiny::tags$li(shiny::tags$b("GO terms, pathways and GSEA:"), " clusterProfiler, ReactomePA, fgsea and MSigDB."),
              shiny::tags$li(shiny::tags$b("Cell-cell communication:"), " CellChat with spatial distance constraints."),
              shiny::tags$li(shiny::tags$b("Trajectory and pseudotime:"), " Monocle3."),
              shiny::tags$li(shiny::tags$b("Co-expression and TF networks:"), " hdWGCNA modules and motif-based TF regulatory networks."),
              shiny::tags$li(shiny::tags$b("Run Log and Bulk Downloads:"), " live console of every step and one ZIP with all figures, tables and the run log.")
            )
          )
        ),
        fluidRow(
          box(
            width = 6, title = "Quick start", status = "primary", solidHeader = TRUE,
            shiny::tags$ol(
              class = "vst-feature-list",
              shiny::tags$li("Open ", shiny::tags$b("Visium Analysis > Data Upload"), ", choose the input format and upload one ZIP per sample (or pick the example data), then click ", shiny::tags$b("Submit"), "."),
              shiny::tags$li("Follow the ", shiny::tags$b("NEXT STEP"), " buttons through QC, normalization, clustering, markers and cell type prediction. Each page appears in the sidebar once the previous step is done."),
              shiny::tags$li("Use ", shiny::tags$b("Spatial Analysis"), " and ", shiny::tags$b("Advanced Analysis"), " for downstream analyses; each page has its own Help button."),
              shiny::tags$li("Watch progress in ", shiny::tags$b("Run Log"), " and download everything at once from ", shiny::tags$b("Bulk Downloads"), ".")
            )
          ),
          box(
            width = 6, title = "Run VisiumFlow locally", status = "primary", solidHeader = TRUE,
            shiny::tags$p(shiny::tags$b("GitHub:"), shiny::tags$a(href = "https://github.com/GudaLab/VisiumFlow", target = "_blank", rel = "noopener noreferrer", "https://github.com/GudaLab/VisiumFlow")),
            shiny::tags$p("Tested with R 4.5, Bioconductor 3.22 or later, and Shiny 1.11 or later. Some spatial packages (BANKSY, SpotSweeper, SpaNorm, DESpace) need R 4.4 or later."),
            shiny::tags$pre("install.packages('shiny')\nshiny::runGitHub('VisiumFlow', 'GudaLab')"),
            shiny::tags$p("Or download the source code and run:"),
            shiny::tags$pre("library(shiny)\nrunApp('/path/to/VisiumFlow', launch.browser = TRUE)"),
            shiny::tags$p("Missing packages are installed the first time global.R runs. Optional spatial packages are listed in the Manual.")
          )
        ),
        fluidRow(
          box(
            width = 7, title = "Previous version (VST-DAVis)", status = "primary", solidHeader = TRUE,
            shiny::tags$p("VisiumFlow is the next version of VST-DAVis. Citation for VST-DAVis (previous version):"),
            shiny::tags$p(
              "Jagadesan S, Guda C. VST-DAVis: An R shiny Application and web-browser for Spatial Transcriptomics Data Analysis and Visualization. ",
              shiny::tags$i("Bioinformatics Advances"), ", Volume 6, Issue 1, 2026; vbag007. ",
              shiny::tags$a(href = "https://doi.org/10.1093/bioadv/vbag007", target = "_blank", "https://doi.org/10.1093/bioadv/vbag007")
            ),
            shiny::tags$p(shiny::tags$b("Web app: "),
                          shiny::tags$a(href = "https://www.gudalab-rtools.net/VST-DAVis", target = "_blank", "https://www.gudalab-rtools.net/VST-DAVis")),
            shiny::tags$p(shiny::tags$b("GitHub: "),
                          shiny::tags$a(href = "https://github.com/GudaLab/VST-DAVis", target = "_blank", "https://github.com/GudaLab/VST-DAVis"))
          ),
          box(
            width = 5, title = "Contact", status = "primary", solidHeader = TRUE,
            shiny::tags$p(shiny::tags$b("Developed and maintained by")),
            shiny::tags$p("VisiumFlow was developed by Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. ",
                          "We share a passion for developing a user-friendly tool for biologists, particularly those who do not have access to bioinformaticians or programming expertise."),
            shiny::tags$p(shiny::tags$b("Gudalab-Rtools: "),
                          shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", "https://www.gudalab-rtools.net")),
            shiny::tags$p(shiny::tags$b("Questions and bug reports: "), "open an issue on ",
                          shiny::tags$a(href = "https://github.com/GudaLab", target = "_blank", "GitHub (GudaLab)"), ".")
          )
        )
      ),
      tabItem(
        tabName = "m_stats",
        vst_page_header("m_stats"),
        fluidRow(
          column(width = 3,
            box(id = "multiple_upload_box", title = "Data upload", width = 12, status = "primary", solidHeader = TRUE,
              actionButton("info_btn1", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "File upload and Stats"),
              selectInput("multiple_sample_format", label = "Select Input format", choices = list("SpaceRanger h5" = "h5", "SpaceRanger Matrix, Feature, Barcodes and spatial image files" ="MFB", "Visium HD Bin data" = "visium_bin", "Visium HD Cell segmentation data" = "visium_seg", "Previously generated VisiumFlow Seurat object" = "saved_seurat_object", "Example Visium data (GSE230207)"="exampledata", "Example Visium HD bins (10x human kidney)"="exampledata_hd", "Example Visium HD cell segmentation (10x human kidney)"="exampledata_hd_seg" ), selected = "h5"),
              selectInput("multiple_sample_spatial_mode", label = "Spatial loading mode", choices = list("Auto detect Visium HD bins or standard spatial" = "auto", "Visium HD binned outputs" = "visium_hd"), selected = "auto"),
              selectInput("multiple_sample_hd_bin_size", label = "Visium HD bin size", choices = list("8 um" = "8", "16 um" = "16", "2 um" = "2"), selected = "8"),
              div(id = "multiple_sample_hd_hint", helpText("If a sample does not contain Visium HD binned outputs, the app will fall back to the standard spatial file structure automatically.")),
              conditionalPanel(
                     condition = "input.multiple_sample_format == 'visium_seg'",
                     helpText("Cell segmentation results come from Space Ranger 4.0 or later (outs/segmented_outputs). Each ZIP needs the segmented_outputs folder (filtered_feature_cell_matrix.h5 and cell_segmentations.geojson) and one spatial folder with scalefactors_json.json and the tissue images. Each cell is placed at the centre of its segmented outline.")
                   ),
              uiOutput("multiple_sample_upload_heading"),
              uiOutput("multiple_sample_file_ui"),
              uiOutput("saved_seurat_object_message"),
              fileInput("multiple_sample_file_mfb", label = "Upload multiple files at once (eg: matrix.mtx.gz, features.tsv, barcodes.tsv.gz and spatial image in zip format)", multiple = T, accept ="zip"),
              actionBttn("multiple_sample_submit", "Submit",  style = "unite",color = "primary")
            )
          ),
          column(width = 9,
            box(id = "m_bf_box1", width = 12,
                     h3("Sample names of uploaded file(s)"),
                     verbatimTextOutput("text_level"),
                     ),
            box(id = "m_bf_box0", width = 12,
                         h3("Instructions for Uploading Sample Files"),
                         
                         HTML("<h5 style='color:black;'>Each sample should be packaged into a separate ZIP file, following the specific directory structure outlined below. Our system supports the simultaneous upload of multiple ZIP files, enabling the analysis of multiple samples at once.</h5>"),
                         
                         h3("File Structure Requirements"),
                         
                         HTML("<h5 style='color:black;'>Within each ZIP file, the internal folder and file names must exactly match the output format generated by Space Ranger. Longer file names should be separated using underscores. Refer the below image or example dataset. Create a folder (e.g., Sample_1), and copy either the standard filtered_feature_bc_matrix.h5 plus the spatial folder, the Visium HD binned_outputs folder plus the spatial folder, or the Visium HD segmented_outputs folder plus the spatial folder, into it. Then, use WinRAR to zip the folder as Sample_1.zip.</h5>"),
                         
                         HTML("<img src='images/folder_image.jpg' width='1200' height='750' alt=''/>"), 
                         
                         h3("Clarification Example"),
                         
                         HTML("<h5 style='color:black;'>To assist with formatting, we have provided an example dataset that includes:</h5>"),
                         
                         HTML("<h5 style='color:black;'>A correctly structured H5 file and the required spatial folder contents</h5>"),
                         
                         HTML("<h5 style='color:black;'>Barcode, matrix, and feature files in the expected format and their spatial folder contents</h5>"),
                         
                         HTML("<h5 style='color:black;'>Visium HD bins: the Space Ranger binned_outputs folder (square_008um and/or square_016um, each with filtered_feature_bc_matrix.h5 and its spatial folder) and the spatial folder with the tissue images</h5>"),
                         
                         HTML("<h5 style='color:black;'>Visium HD cell segmentation: the Space Ranger segmented_outputs folder (filtered_feature_cell_matrix.h5, cell_segmentations.geojson and its spatial folder) and the spatial folder with the tissue images</h5>"),
                         
                         HTML("<h5 style='color:black;'>Users can download and extract this example dataset to better understand the required structure. Following this reference will help ensure that your files are correctly prepared and fully compatible with our tool.</h5>"),
                         
                          shiny::tags$b("SpaceRanger h5 / Visium HD output and spatial image files"),
                         br(),
                         
                          shiny::tags$a(href = "example_files/P1_ON1_A.zip",
                                "H5 File and spatial image files (Organism: Human; GEO accession: GSM5591748)",
                                style = "color:red;",
                                download = NA, target = "_blank"),
                         br(),
                         
                          shiny::tags$b("SpaceRanger Matrix, Feature, Barcodes and spatial image files"),
                         br(),
                         
                          shiny::tags$a(href = "https://www.gudalab-rtools.net/VisiumFlow/example_files/control_e14_2.zip",
                                "Matrix, Feature, Barcodes and spatial image files (Organism: Mouse; accession: GSM7804885)",
                                style = "color:red;",
                                download = NA, target = "_blank"),
                         br(),
                         br(),
                          shiny::tags$b("Visium HD bin data (binned_outputs folder and spatial folder)"),
                         br(),
                          shiny::tags$a(href = "https://www.gudalab-rtools.net/VisiumFlow/example_data/VisiumHD_human_kidney_bins.zip",
                                "Visium HD 8 um and 16 um bins: binned_outputs/square_008um and square_016um, each with filtered_feature_bc_matrix.h5 and spatial/ (Organism: Human; 10x Genomics Visium HD Human Kidney FFPE, CC BY 4.0)",
                                style = "color:red;",
                                download = NA, target = "_blank"),
                         br(),
                          shiny::tags$b("Visium HD cell segmentation data (segmented_outputs folder and spatial folder)"),
                         br(),
                          shiny::tags$a(href = "https://www.gudalab-rtools.net/VisiumFlow/example_data/VisiumHD_human_kidney_segmentation.zip",
                                "Visium HD cell segmentation: segmented_outputs with filtered_feature_cell_matrix.h5, cell_segmentations.geojson and spatial/ (Organism: Human; 10x Genomics Visium HD Human Kidney FFPE, CC BY 4.0)",
                                style = "color:red;",
                                download = NA, target = "_blank"),
                         br(),
                         HTML("<h5 style='color:black;'>The two Visium HD examples are also built into the app: choose <b>Example Visium HD bins</b> or <b>Example Visium HD cell segmentation</b> as the input format. To use a downloaded example as your own upload, choose <b>Visium HD Bin data</b> or <b>Visium HD Cell segmentation data</b> and upload the ZIP as it is.</h5>")
                     ),
            fluidRow(
                       box(id = "m_bf_box2", width = 10,
                       column(
                     h3("Number of cells in the given sample(s)"), 
                     downloadBttn(outputId = "download_multiple_cell_table", label = "Download as csv"),
                     withSpinner(dataTableOutput("multiple_cell_table")), width = 6),
                       ),
                       ),
            fluidRow(
                       box(id = "m_bf_box3", 
                           h3("QC Plot"), 
                          actionBttn("download_m_qc_before_filtering", "Download plot",  style = "unite",color = "primary",icon = icon("download")), 
                  shiny::tags$div(class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_qc_before_filtering_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                           status = "warning", 
                           solidHeader = F,
                           withSpinner(plotOutput("m_qc_before_filtering", width = "1000px", height = "1000px"))),
                     ),
            fluidRow(
                     box(id = "m_bf_box4", 
                         h3("Spatial Feature QC Plot"), 
                         actionBttn("download_m_sf_before_filtering", "Download plot",  style = "unite",color = "primary",icon = icon("download")), 
                         status = "warning", 
                         solidHeader = F,
                         withSpinner(plotOutput("m_sf_before_filtering", width = "1000px", height = "1000px"))),
                   ),
            fluidRow(
                       box(id = "m_bf_box5", 
                           h3("Feature-Feature relationships plot"), 
                           actionBttn("download_m_ff_before_filtering", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                           status = "warning", 
                           solidHeader = F,
                           withSpinner(plotOutput("m_ff_before_filtering", width = "1000px", height = "500px"))),
                     ),
            box(id = "m_bf_box6",  width = 12,
                     hr(),
                     downloadBttn(outputId = "m_so_before_filtering", label = "Download Seurat Object"),
                     actionLink("link_m_qc_filtering", actionBttn("MNextButtonLoad", "NEXT STEP (Quality Control)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                     )
          )
        )
      ),

      tabItem(
        tabName = "m_qc",
        vst_page_header("m_qc"),
        fluidRow(column(width = 12,
          actionButton("info_btn2", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Quality Control"),
          selectInput("multiple_group_count", label="Select number of sample group(s)", multiple = F, choices = c("1"=1, "2" = 2, "3"=3, "4" = "4",  "5" = 5, "6" = "6" ), selected = 1),
          fluidRow(
              column(width =2, textInput("group1_name",label ="Type Group1 name", value = "Group1", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group1_samples1")),
              column(width =2, textInput("group2_name",label ="Type Group2 name", value = "Group2", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group2_samples2")),
            ),
          fluidRow(
              column(width =2, textInput("group3_name",label ="Type Group3 name", value = "Group3", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group3_samples3")),
              column(width =2, textInput("group4_name",label ="Type Group4 name", value = "Group4", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group4_samples4")),
            ),
          fluidRow(
              column(width =2, textInput("group5_name",label ="Type Group5 name", value = "Group5", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group5_samples5")),
              column(width =2, textInput("group6_name",label ="Type Group6 name", value = "Group6", width = NULL, placeholder = NULL)),
              column(width =2, uiOutput("group6_samples6")),
            ),
          fluidRow(
              titlePanel("Define filtering parameters"),
              
              #p("Exclude cells based on their number of expressed genes and the percentage of reads that map to the mitochondrial genome."),
              #   p("The parameters can be set on the right side of the plot and must be set using a higher value than the ones above. Otherwise, they will have no effect since the cells were already excluded."),
              
              
              column(width =3, numericInput("multiple_sample_min_count", label = "Keep the minimum nFeature Spatial/bin", value = 0)),
              column(width =3, numericInput("multiple_sample_max_count", label = "Keep the maximum nFeature Spatial/bin", value = 10000)),
              column(width =3, numericInput("multiple_sample_min_ncount", label = "Keep the minimum nCount Spatial/bin", value = 0)),
              column(width =3, numericInput("multiple_sample_max_ncount", label = "Keep the maximum nCount Spatial/bin", value = 100000)),
              column(width =3, numericInput("multiple_sample_max_mito_perc", label="Filter cells that have more than this percentage mitochondrial counts",  value = 5)),
              column(width =3, numericInput("multiple_sample_min_cells", label = "Minimum cells expressing each gene (min.cells)", value = 0, min = 0, step = 1)),
              column(width = 12, tags$p(class = "vst-subhead", icon("map-location-dot"), tags$b(" Spatial QC: local outliers (SpotSweeper)"), " - compares each spot/bin with its spatial neighbours instead of one global cut-off")),
              column(width =3, selectInput("multiple_sample_spatial_qc", label = "Local outlier detection", choices = c("Flag only (keep all)" = "flag", "Remove local outliers" = "remove", "Off" = "none"), selected = "flag")),
              column(width =3, selectInput("multiple_sample_spatial_qc_method", label = "Method", choices = c("SpotSweeper (if installed)" = "spotsweeper", "Built-in local robust z-score" = "builtin"), selected = "spotsweeper")),
              column(width =3, numericInput("multiple_sample_spatial_qc_k", label = "Spatial neighbours (k; 36 for Visium spots)", value = 36, min = 6, max = 200, step = 1)),
              column(width =3, numericInput("multiple_sample_spatial_qc_cutoff", label = "Outlier cut-off (robust z-score)", value = 3, min = 1, max = 10, step = 0.5)),
              column(width = 12, tags$p(class = "vst-subhead", icon("clone"), tags$b(" Doublet review (Visium HD cell segmentation)"), " - scDblFinder flags segmented cells that look like a mix of two cells; Visium spots and 8/16 um bins hold several cells by design, so leave it off for them")),
              column(width =3, selectInput("multiple_sample_doublet", label = "Doublet detection (scDblFinder)", choices = c("Off" = "none", "Flag only (keep all)" = "flag", "Remove flagged doublets" = "remove"), selected = "none")),
              column(width =3, numericInput("multiple_sample_doublet_rate", label = "Expected doublet rate (%; empty = scDblFinder default)", value = NA, min = 0, max = 50, step = 0.5)),
              br(),
              br(),
              column(width =3, actionBttn("multiple_sample_qc_filtering", "Update filtered data",  style = "unite",color = "primary", icon = icon("download"))),
              
            ),
          hr(),
          fluidRow(
              box(id = "m_qc_filter_box1",
                  h3("Number of cells after QC"),
                  column(
                    h3("Sample(s) based"), 
                    downloadBttn(outputId = "download_multiple_cell_table_after_qc", label = "Download as csv"),
                    withSpinner(dataTableOutput("multiple_cell_table_after_qc")), width = 6),
                  column(
                    h3("Group(s) based"), 
                    downloadBttn(outputId = "download_multiple_cell_table_after_qc2", label = "Download as csv"),
                    withSpinner(dataTableOutput("multiple_cell_table_after_qc2")), width = 6),
              ),
            ),
          fluidRow(
              
              box(id = "m_qc_filter_box2", 
                  h3("QC plot after filtering"),
                  h3("Sample(s) based"),
                  column(
                    actionBttn("download_m_qc_after_filtering", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                  shiny::tags$div(class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_qc_after_filtering_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                    status = "warning", 
                    solidHeader = F,
                    withSpinner(plotOutput("m_qc_after_filtering", width = "900px", height = "1000px")), width = 7),
              ),
              
              box(id = "m_qc_filter_box3", 
                  br(),
                  br(),
                  h3("Group(s) based"), 
                  column(
                    actionBttn("download_m_qc_after_filtering2", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                  shiny::tags$div(class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_qc_after_filtering2_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                    status = "warning", 
                    solidHeader = F,
                    withSpinner(plotOutput("m_qc_after_filtering2", width = "500px", height = "1000px")), width = 5),
              ),
            ),
          fluidRow(
              
              box(id = "m_qc_filter_box7", 
                  h3("Spatial QC plot after filtering"),
                    column(
                    actionBttn("download_m_qc_after_filtering5", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                    status = "warning", 
                    solidHeader = F,
                    withSpinner(plotOutput("m_qc_after_filtering5", width = "900px", height = "1000px")), width = 7),
              ),
            ),
          fluidRow(
              box(id = "m_qc_filter_box8",
                  h3("Spatial QC: local outliers"),
                  column(
                    actionBttn("download_m_qc_local_outliers_plot", "Download plot",  style = "unite",color = "primary", icon = icon("download")),
                    withSpinner(plotOutput("m_qc_local_outliers_plot", width = "100%", height = "750px")), width = 12),
                  column(
                    h4("Local outliers per sample"),
                    downloadBttn(outputId = "download_m_qc_local_outliers_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_qc_local_outliers_table")), width = 12),
                  helpText("Low library size and low detected genes (log scale) and high mitochondrial percentage are compared with the k nearest spots/bins of the same sample. Spots/bins beyond the cut-off are local outliers; they are only removed when 'Remove local outliers' is chosen."),
                  status = "warning",
                  solidHeader = F, width = 12),
            ),
          fluidRow(
              box(id = "m_qc_filter_box9",
                  h3("Doublet review (scDblFinder)"),
                  column(
                    actionBttn("download_m_qc_doublet_plot", "Download plot",  style = "unite",color = "primary", icon = icon("download")),
                    withSpinner(plotOutput("m_qc_doublet_plot", width = "100%", height = "850px")), width = 12),
                  column(
                    h4("Doublets per sample"),
                    downloadBttn(outputId = "download_m_qc_doublet_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_qc_doublet_table")), width = 12),
                  helpText("Each sample is scored separately against artificial doublets made from its own cells, using the cells that pass the thresholds above. The score and class are kept in the metadata columns doublet_score and doublet_class; flagged cells are only removed when 'Remove flagged doublets' is chosen."),
                  status = "warning",
                  solidHeader = F, width = 12),
            ),
          fluidRow(
              box(id = "m_qc_filter_box4", 
                  column(
                    h3("Bar plots"),
                    h3("Sample(s) based"), 
                    actionBttn("download_m_qc_after_filtering3", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                    status = "warning", 
                    solidHeader = F,
                    withSpinner(plotOutput("m_qc_after_filtering3", width = "900px", height = "800px")), width = 7),
              ),
              
              box(id = "m_qc_filter_box5", 
                  column(
                    br(),
                    h3("Group(s) based"), 
                    actionBttn("download_m_qc_after_filtering4", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                    status = "warning", 
                    solidHeader = F,
                    withSpinner(plotOutput("m_qc_after_filtering4", width = "500px", height = "800px")),width = 5),
              ),
            ),
          fluidRow(
              box(id = "m_qc_filter_box6", width = 12,
                  column(
                    hr(),
                    downloadBttn(outputId = "m_so_after_filtering", label = "Download Seurat Object"),
                    actionLink("link_m_normalization", actionBttn("MNORMALIZATIONButtonLoad", "NEXT STEP (Normalization and PCA analysis)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                    width = 12),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "m_norm",
        vst_page_header("m_norm"),
        fluidRow(column(width = 12,
          actionButton("info_btn3", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Normalization and PCA"),
          fluidRow(
              
              column(width =4, selectInput("multiple_sample_normalization_method", label = "Normalization method", choices = c("LogNormalize"="LogNormalize", "SCTransform"="SCTransform"), selected = "SCTransform")),
              column(width =4, selectInput("multiple_sample_normalization_method1", label = "Integration method", choices = c("CCAIntegration" = "cca", "RPCAIntegration" = "rpca", "HarmonyIntegration" = "harmony", "None (merge only)" = "none"), selected = "cca")),
              column(width =4, selectInput("multiple_sample_assay", label = "Assay to use", choices = c("Auto detect" = "auto", "RNA" = "RNA", "Spatial" = "Spatial", "SCT" = "SCT"), selected = "auto")),
            ),
          fluidRow( 
              #box(id = "boxLogNormalize",
              column(width =4, numericInput("multiple_sample_scale_factor", label = "Scale factor", value = 10000)),
              column(width =4, selectInput("multiple_sample_lognorm_variant", label = "LogNormalize size factors", choices = c("Standard (total counts per spot/bin)" = "standard", "SpaNorm (spatially aware; slower, standard Visium)" = "spanorm"), selected = "standard")),
              column(width =4, selectInput("multiple_sample_normalization_variable_genes", label = "variable genes detection", choices = c( "vst"="vst", "mean.var.plot (mvp)"="mean.var.plot", "dispersion (disp)"="dispersion"), selected = "vst")),  
              column(width =4, numericInput("multiple_sample_var_genes", label = "Number of top variable features", value = 2000)),
              
              #),
              column(width =4, numericInput("multiple_sample_var_genes1", label = "Number of top variable features", value = 2000)),
              column(width =4, numericInput("multiple_sample_pca_dim", label = "Number of dimensions (PCA)", value = 30)),
              br(),
              column(width =4, actionBttn("multiple_sample_normalization", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
            ),
          hr(),
          fluidRow(
              box(id = "m_pca_box1", 
                  h3("Dimension reduction heatmap  for PCA data"), 
                  actionBttn("download_m_pca_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_pca_plot", height = 600))),
              
              box(id = "m_elbow_box", 
                  h3("Elbow plot"), 
                  actionBttn("download_m_elbow_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_elbow_plot", height = 600))),
            ),
          fluidRow(
              
              box(id = "m_pca_box2", 
                  h3("PCA sample(s) based"), 
                  actionBttn("download_m_pca2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_pca2_plot", height = 600))),
              
              box(id = "m_pca_box3", 
                  h3("PCA group(s) based"), 
                  actionBttn("download_m_pca3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_pca3_plot", height = 600))),
            ),
          box(id = "m_pca_box4", width = 12,
                hr(),
                downloadBttn(outputId = "m_normalization", label = "Download Seurat Object"),
                actionLink("link_m_clustering", actionBttn("MCLUSTERINGButtonLoad", "NEXT STEP (Clustering)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
            )
        ))
      ),

      tabItem(
        tabName = "m_clust",
        vst_page_header("m_clust"),
        fluidRow(column(width = 12,
          fluidRow(
              actionButton("info_btn4", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Clustering"),
              h3("Nearest-neighbour graph construction"),
              column(4, numericInput("m_clustering1", label = "Number of dimensions", min = 0, max = 100, value = 30, step = 1)),
              column(4, numericInput("m_clustering2", label = "k.param", value = 20, step = 1)),
              column(4, numericInput("m_clustering3", label = "n.trees", value = 50, step = 1)),
            ),
          fluidRow(		
              h3("Clustering parameters and integration method"),
              column(4, numericInput("m_clustering4", label = "Resolution", min = 0, max = 10, value = 0.5, step = 0.1)),
              column(4, selectInput("m_clustering5", label = "Clustering algorithm", choices = c("Louvain" = 1, "Louvain with multilevel refinement" = 2, "Smart local moving (SLM)" = 3, "Leiden" = 4), selected = 1)),
              column(4, selectInput("m_clustering_sketch", label = "Sketch-based clustering (large Visium HD data)", choices = c("Auto (when more spots/bins than the sketch size)" = "auto", "Always" = "on", "Off" = "off"), selected = "auto")),
              column(4, numericInput("m_clustering_sketch_cells", label = "Sketch size (spots/bins clustered directly)", value = 50000, min = 1000, max = 1000000, step = 5000)),
              # ),
              # fluidRow(
              #   h3("Select integration method"),
              # column(4, selectInput("m_clustering13", label = "Integration method (except none, minimum two samples are required)", choices = c("None" = "None", "HarmonyIntegration" = "HarmonyIntegration", "CCAIntegration" = "CCAIntegration", "RPCAIntegration" = "RPCAIntegration", JointPCAIntegration = "JointPCAIntegration" ), selected = "cca")),
            ),
          fluidRow( 
              h3("Dimension reduction"),
              column(3, radioButtons("m_clustering6", label = "Plot Options", choices = c("UMAP" = "umap", "t-SNE" = "tsne"), selected = "umap", inline=T)),
            ),
          fluidRow(   
              box(id = "m_umap_box",                      
                  h3("UMAP parameters"), 
                  column(3, numericInput("m_clustering7", label = "Number of dimensions", min = 0, max = 100, value = 30, step = 1)),
                  column(3, numericInput("m_clustering8", label = "k-nearest-neighbours", min = 0, max = 50, value = 20, step = 1)),
                  column(3, numericInput("m_clustering9", label = "min.dist", min = 0.001, max = 0.5, value = 0.3, step = 0.01)),
                  column(3, selectInput("m_clustering10", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
              ),
            ),
          fluidRow(                  
              box(id = "m_tsne_box",                      
                  h3("t-SNE parameters"),                 
                  column(3, numericInput("m_clustering11", label = "Number of dimensions",  min = 0, max = 100, value = 30, step = 1)),
                  column(3, selectInput("m_clustering12", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
              ),
            ),
          fluidRow(
              column(width =3, actionBttn("multiple_sample_clustering", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
            ),
          hr(),
          fluidRow(
              box(id = "m_clustering_box1", 
                  h3("UMAP / t-SNE cluster plot"), 
                  actionBttn("download_m_umap_tsne1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne1_plot", height = 600))),
              
              box(id = "m_clustering_box2", 
                  h3("Cluster based count bar plot"), 
                  actionBttn("download_m_umap_tsne_bar1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne_bar1_plot", height = 600))),
            ),
          fluidRow(
              box(id = "m_clustering_box11", 
                  h3("UMAP / t-SNE cluster Spatial plot"), 
                  actionBttn("download_m_umap_tsne4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne4_plot", height = 600))),
                ),
          fluidRow(
              box(id = "m_clustering_box3", 
                  h3("UMAP / t-SNE condition(s) based plot"), 
                  actionBttn("download_m_umap_tsne2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne2_plot", height = 600))),
              
              box(id = "m_clustering_box4", 
                  h3("Condition(s) based count bar plot"), 
                  actionBttn("download_m_umap_tsne_bar2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne_bar2_plot", height = 600))),
            ),
          fluidRow(
              box(id = "m_clustering_box5", 
                  h3("UMAP / t-SNE sample(s) based plot"), 
                  actionBttn("download_m_umap_tsne3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne3_plot", height = 600))),
              
              box(id = "m_clustering_box6", 
                  h3("Sample(s) based  count Bar plot"), 
                  actionBttn("download_m_umap_tsne_bar3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne_bar3_plot", height = 600))),
            ),
          fluidRow(
              box(id = "m_clustering_box7", width = 5,
                  column(
                    h3("Number of cells in clusters", downloadBttn(outputId = "download_m_clustering_table1", label = "Download as csv")),
                    withSpinner(dataTableOutput("m_clustering_table1")), width = 5),
              ),
              box(id = "m_clustering_box9", width = 7,
                  column(
                    h3("Number of cells in clusters based on condition(s)", downloadBttn(outputId = "download_m_clustering_table2", label = "Download as csv")),
                    withSpinner(dataTableOutput("m_clustering_table2")), width = 7),
              ),
              box(id = "m_clustering_box10", width = 11,
                  column(
                    h3("Number of cells in clusters based on sample(s)", downloadBttn(outputId = "download_m_clustering_table3", label = "Download as csv")),
                    withSpinner(dataTableOutput("m_clustering_table3")), width = 11),
              ),    
            ),
          fluidRow(
              box(id = "m_clustering_box12", width=10,
                  h3("Spatial plot highlights each cluster separately, distinguishing individual samples"),
                  actionBttn("download_m_umap_tsne5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne5_plot", height = 900)),
              ),
            ),
          fluidRow(
              box(id = "m_clustering_box13", width=10,
                  h3("Clusters split by condition(s)"),
                  actionBttn("download_m_umap_tsne6_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne6_plot", height = 900)),
              ),
              box(id = "m_clustering_box14", width=10,
                  h3("Clusters split by and sample(s)"),
                  actionBttn("download_m_umap_tsne7_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne7_plot", height = 900)),
              ),
              box(id = "m_clustering_box15", width=10,
                  h3("Clusters split by and condition(s) and clusters"),
                  actionBttn("download_m_umap_tsne8_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_umap_tsne8_plot", height = 900)),
              ),
            ),
          box(id = "m_clustering_box8", width = 12,
                hr(),
                downloadBttn(outputId = "m_clustering", label = "Download Seurat Object"),
                #actionLink("link_m_doublet", actionBttn("MDOUBLETButtonLoad", "NEXT STEP (Remove Doublets)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                actionLink("link_m_marker", actionBttn("MMARKERButtonLoad", "NEXT STEP (Markers and DE)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
            )
        ))
      ),

      tabItem(
        tabName = "m_marker",
        vst_page_header("m_marker"),
        fluidRow(column(width = 12,
          actionButton("info_btn6", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Markers and DE"),
          fluidRow(   
              box(id = "m_marker_box1",
                  h3("Markers identification or Differential expression analysis"),
                  column(6, selectInput("m_marker1", label = "Select the analysis type", choices = c("Identify markers in all clusters" = 1, "Identify markers in one specific cluster" = 2, "Identify markers distinguishing a cluster from other cluster(s)" = 3, "Find conserved markers in one vs. all clusters" = 4, "Find conserved markers between two clusters" = 5), selected = 1)),
              ),
            ),
          fluidRow(   
              box(id = "m_marker_box2",                      
                  h3("Gene expression markers parameters"), 
                  column(3, numericInput("m_marker2", label = "Minimal percentage of cells", min = 0.01, max = 0.99, value = 0.25)),
                  column(3, numericInput("m_marker3", label = "log fold change threshold", min = 0.01, max = 0.99, value = 0.25)),
                  column(3, selectInput("m_marker4", label = "Statistical test", choices = c("wilcox"="wilcox", "wilcox_limma"="wilcox_limma", "bimod"="bimod", "roc"="roc", "t-test"="t", "LR"="LR", "MAST"="MAST"), selected = "wilcox")),
                  column(3, selectInput("m_marker5", label = "Return only positive markers", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  
              ),
            ),
          fluidRow(   
              box(id = "m_marker_box3",  
                  column(6, uiOutput("m_marker_6")),
                  column(6, uiOutput("m_marker_7")),
                  column(6, uiOutput("m_marker_8")),
                  column(6, uiOutput("m_marker_9")),
                  column(3, selectInput("m_marker10", label = "group.var", choices = c("Condition" = "condition", "Samples" = "orig.ident"), selected = "condition")),
              ),
            ),
          fluidRow(   
              box(id = "m_marker_box4",                      
                  column(width =3, actionBttn("multiple_sample_marker", "Detect marker genes",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "m_marker_box5",status = "warning", width = 11,
                  solidHeader = F,
                  column(
                    h3("Identified markers / differentially expressed genes", id = "m_marker11"), 
                    h3("Conserved Markers genes", id = "m_marker12"),  
                    downloadBttn(outputId = "download_m_marker1_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_marker1_table")), width = 11)
              ),
            ),
          fluidRow(
              box(id = "m_marker_box6", width=10,height = "1000px",
                  br(),
                  br(),
                  h3("Heatmap for top 5 marker genes in cluster(s)"),
                  actionBttn("download_m_marker1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_marker1_plot",height = "900px")),
                  br(),
                  br(),
              ),
            ),
          box(id = "m_marker_box7", width = 12,
                hr(),
                br(),
                downloadBttn(outputId = "m_marker", label = "Download Seurat Object"),
                actionLink("link_m_prediction", actionBttn("MANNOTATIONButtonLoad", "NEXT STEP (Cell Type Annotation)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
            )
        ))
      ),

      tabItem(
        tabName = "m_celltype",
        vst_page_header("m_celltype"),
        fluidRow(column(width = 12,
          actionButton("info_btn7", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Cell Annotation"),
          fluidRow(   
              box(id = "m_celltype_box1",
                  h3("Predict Cell Type "),
                  h5("Please make sure 'Identify markers in all clusters' was run in the previous step before using GPTCelltype."),
                  column(6, selectInput("m_celltype1", label = "Cell type prediction method", choices = c("ScType" = 1, "SingleR" = 2, "GPTCelltype" = 3, "Use Own Labels" = 4), selected = 2)),
              ),
            ),
          fluidRow(   
              box(id = "m_celltype_box2",                      
                  column(6, selectInput("m_celltype2", label = "Select reference data", choices = c("Adrenal"="Adrenal","Brain"="Brain","Eye"="Eye","Heart"="Heart","Immune system"="Immune system","Intestine"="Intestine","Kidney"="Kidney","Liver"="Liver","Lung"="Lung","Muscle"="Muscle","Pancreas"="Pancreas","Placenta"="Placenta","Spleen"="Spleen","Stomach"="Stomach","Thymus"="Thymus"))),  
              ),
            ),
          fluidRow(   
              box(id = "m_celltype_box3",                      
                  column(6, selectInput("m_celltype3", label = "Select tissue", choices = c("Human primary cell atlas"="hpca","Blueprint/ENCODE"="blueprint_encode","Mouse RNA-seq"="mouse_rnaseq","Immunological Genome Project"="immgen","Database of Immune Cell Expression/eQTLs/Epigenomics"="dice","Novershtern hematopoietic data"="novershtern_hematopoietic","Monaco immune data"="monaco_immune"))),  
                  column(6, selectInput("m_celltype4", label = "DE.method", choices = c("classic"="classic", "wilcox"="wilcox", "t"="t"))),  
              ),
            ),
          fluidRow(   
              box(id = "m_celltype_box4",                      
                  column(6, selectInput("m_celltype5", label = "Select model", choices = gpt_celltype_model_choices, selected = "gpt-5.6-terra")),  
                  column(6, numericInput("m_celltype6", label = "Top gene numbers to predict cell type",  min = 1, max = 25, value = 10)),  
                  column(
                    12,
                    passwordInput(
                      "m_celltype_api_key",
                      label = "OpenAI API key (required for this GPTCelltype run)",
                      value = "",
                      width = "100%",
                      placeholder = "Paste your OpenAI API key"
                    ),
                    tags$p(
                      class = "text-info",
                      tags$strong("Key privacy: "),
                      "Your key is used only for this GPTCelltype analysis. It will be disabled in VisiumFlow and cleared from this session when the run finishes. It is not stored, logged, reused, or shared with other users."
                    )
                  )
              ),
            ),
          fluidRow(   
              box(id = "m_celltype_box5",
                  uiOutput("m_celltype7"),
              ),
            ),
          fluidRow(   
              box(id = "m_celltype_box6", 
                  column(12, actionBttn("multiple_sample_celltype", "Detect cell type",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          # Plot options: a menu of its own. Its button redraws only the two
          # cell type plots; the prediction, tables and heatmaps are not rerun.
          fluidRow(
              box(id = "m_celltype_box13",
                  h3("Plot options"),
                  column(12, selectInput("m_celltype8", label = "Dim plots label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(12, selectInput("m_celltype_splitby", label = "split.by", choices = c("none" = "none", "condition" = "condition", "orig.ident" = "orig.ident"), selected = "none")),
                  column(12, helpText("Redraws only the UMAP / t-SNE and spatial cell type plots. The cell types, tables and heatmaps stay as they are.")),
                  column(12, actionBttn("m_celltype_replot", "Update plots",  style = "unite",color = "primary", icon = icon("rotate"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "m_celltype_box7", width=10,height = "1000px",
                  br(),
                  br(),
                  h3("Dimplot of annotated clusters"),
                  actionBttn("download_m_celltype1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_celltype1_plot",height = "900px")),
                  #verbatimTextOutput("celltype_text_level"),
                  br(),
                  br(),
              ),
            ),
          fluidRow(
              box(id = "m_celltype_box11", width=10,height = "1000px",
                  br(),
                  br(),
                  h3("Spatial Dimplot of annotated clusters"),
                  actionBttn("download_m_celltype4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_celltype4_plot",height = "900px")),
                  #verbatimTextOutput("celltype_text_level"),
                  br(),
                  br(),
              ),
            ),
          fluidRow(
              box(id = "m_celltype_box12", status = "warning", width = 11,
                  solidHeader = F,
                  hr(),
                  column(
                    h3("Number of cells per cell type (assigned names)"),
                    downloadBttn(outputId = "download_m_celltype2_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_celltype2_table")),
                    br(),
                    hr(),
                    h3("Marker genes with the assigned cell type names"),
                    h5("Marker table from 'Identify markers in all clusters' with the cell type name of each cluster. Own labels, ScType and GPTCelltype name whole clusters; SingleR names single cells, so each cluster shows its most frequent SingleR label."),
                    downloadBttn(outputId = "download_m_celltype3_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_celltype3_table")),
                    br(),
                    hr(),
                    h3("Heatmap of top 5 marker genes per cluster, grouped by the assigned cell type names"),
                    actionBttn("download_m_celltype5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                    withSpinner(plotOutput("m_celltype5_plot",height = "900px")),
                    width = 11)
              ),
            ),
          fluidRow(
              box(id = "m_celltype_box8",status = "warning", width = 11,
                  solidHeader = F,
                  hr(),
                  column(
                    h3("ScType scores", id = "m_celltype9"), 
                    h3("SingleR Scores", id = "m_celltype10"), 
                    downloadBttn(outputId = "download_m_celltype1_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_celltype1_table")), width = 11)
              ),
            ),
          fluidRow(
              box(id = "m_celltype_box9",
                  br(),
                  h3("SingleR score heatmap"),
                  actionBttn("download_m_celltype2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("m_celltype2_plot")),
                  br(),
                  h3("SingleR Delta distribution"),
                  actionBttn("download_m_celltype3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  withSpinner(plotOutput("m_celltype3_plot")),
                  br(),
              ),
            ),
          box(id = "m_celltype_box10", width = 12,
                hr(),
                br(),
                downloadBttn(outputId = "m_celltype", label = "Download Seurat Object"),
                actionLink("link_m_clusterbased", actionBttn("MCPlotsButtonLoad", "NEXT STEP (Cluster Based Plots)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
            )
        ))
      ),

      tabItem(
        tabName = "m_clusterplots",
        vst_page_header("m_clusterplots"),
        fluidRow(column(width = 12,
          actionButton("info_btn8", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Gene Plots"),
          fluidRow(   
              box(id = "m_clusterbased_box1",                      
                  h3("Select the plot type to display"), 
                  h5("Please make sure 'Identify markers in all clusters' and the same 'cell prediction method' were runned in the previous steps."),
                  column(6, selectInput("m_clusterbased1", label = "No. of features to display", choices = c("1" = 1, "2" = 2, "3"= 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10, "List of gene names" = "gene_name_list"), selected = 1)),
                  column(6, textAreaInput("m_clusterbased2", label ="Enter your genes for ploting (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  column(3, selectInput("m_clusterbased3", label = "Plot type", choices = c("Spatial Plot" = "spatial_plot", "Dot Plot" = "Dot Plot", "Violin Plot" = "VlnPlot", "Ridge Plot"= "RidgePlot", "Feature Plot" = "FeaturePlot"), selected = "spatial_plot")),
                  column(3, selectInput("m_clusterbased4", label = "group.by", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(6, uiOutput("m_clusterbased_6")),
                  column(3, selectInput("m_clusterbased5", label = "split.by", choices = c("None" = "NULL", "Condition" = "condition", "Samples" = "orig.ident"), selected = "NULL")),
                  br(),
                  br(),
                  column(3, actionBttn("multiple_sample_clusterbased", "Generate plots",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "m_clusterbased_box2", width=10,height = "2500px",
                  
                  br(),
                  h3("Spatial feature/ Dot / Violin / Ridge / Feature plot"),
                  actionBttn("download_m_clusterbased1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  conditionalPanel(condition = "input.m_clusterbased3 == 'VlnPlot'", class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_clusterbased1_plot_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_clusterbased1_plot",height = "2400px")),
              ),
            ),
          fluidRow(
              box(id = "m_clusterbased_box3",status = "warning", width = 11,
                  solidHeader = F,
                  hr(),
                  column(
                    h3("Top or selected genes, cell counts and proportion"),
                    downloadBttn(outputId = "download_m_clusterbased1_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_clusterbased1_table")), width = 11)
              ),
            ),
          box(id = "m_clusterbased_box4", width = 12,
                hr(),
                br(),
                downloadBttn(outputId = "m_clusterbased", label = "Download Seurat Object"),
                actionLink("link_m_conditionbased", actionBttn("MCLUSTERButtonLoad", "NEXT STEP (Condition based analysis)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
            )
        ))
      ),

      tabItem(
        tabName = "m_condition",
        vst_page_header("m_condition"),
        fluidRow(column(width = 12,
          actionButton("info_btn9", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Condition Based Plots"),
          fluidRow(   
              box(id = "m_conditionbased_box1",     
                  h3(" Differential expression analysis between two groups"),
                  column(6, uiOutput("m_conditionbased_1")),
                  column(6, uiOutput("m_conditionbased_2")),
                  column(6, selectInput("m_conditionbased_cellgroup", label = "Restrict the analysis to selected", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(6, uiOutput("m_conditionbased_cells_ui")),
                  h3("Parameters to find the DEGs"), 
                  column(3, numericInput("m_conditionbased3", label = "Minimal percentage of cells", min = 0.01, max = 0.99, value = 0.25)),
                  column(3, numericInput("m_conditionbased4", label = "log fold change threshold", min = 0.01, max = 0.99, value = 0.25)),
                  column(3, selectInput("m_conditionbased5", label = "Statistical test", choices = c("wilcox"="wilcox", "wilcox_limma"="wilcox_limma", "bimod"="bimod", "roc"="roc", "t-test"="t", "LR"="LR", "MAST"="MAST"), selected = "wilcox")),
                  column(3, selectInput("m_conditionbased6", label = "Return only positive markers", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(6, selectInput("m_conditionbased_method", label = "DE method", choices = c("Cell-level test (Seurat FindMarkers)" = "cell", "Pseudobulk, replicate-aware (edgeR)" = "pseudobulk"), selected = "cell")),
                  column(6, selectInput("m_conditionbased_replicate", label = "Biological replicate column (pseudobulk)", choices = c("Samples (orig.ident)" = "orig.ident", "Sample" = "sample"), selected = "orig.ident")),
                  column(12, helpText("Pseudobulk sums the counts of each biological replicate (sample) and tests the conditions with edgeR; it needs at least two samples per condition. The cell-level test treats cells as replicates and is exploratory.")),
              ),
            ),
          fluidRow( 
              box(id = "m_conditionbased_box2",  
                  h3("Parameters for ploting"),
                  column(3, selectInput("m_conditionbased7", label = "Plot type", choices = c("Spatial Plot" = "spatial_plot", "Dot Plot" = "Dot Plot", "Violin Plot" = "VlnPlot", "Ridge Plot"= "RidgePlot", "Feature Plot" = "FeaturePlot", "Volcano Plot" = "VolcanoPlot"), selected = "spatial_plot")),
                  column(3, selectInput("m_conditionbased8", label = "group.by", choices = c("Condition" = "condition", "Samples" = "orig.ident"), selected = "condition")),
                  column(6, selectInput("m_conditionbased9", label = "No. of features to display", choices = c("1" = 1, "2" = 2, "3"= 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10,"11" = 11, "12" = 12, "13"= 13, "14" = 14, "15" = 15, "16" = 16, "17" = 17, "18" = 18, "19" = 19, "20" = 20, "21" = 1, "22" = 22, "23"= 23, "24" = 24, "25" = 25, "List of gene names" = "gene_name_list"), selected = 5)),
                  column(6, textAreaInput("m_conditionbased10", label ="Enter your genes for ploting (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  #column(6, numericInput("m_conditionbased9", label = "No. of features to display",  min = 1, max = 50, value = 15)),
                  br(),
                  column(3, actionBttn("multiple_sample_conditionbased", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "m_conditionbased_box3", width=10,height = "2000px",
                  h3("Spatial feature / Dot / Violin / Ridge / Feature / Volcano plot"),
                  actionBttn("download_m_conditionbased1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  conditionalPanel(condition = "input.m_conditionbased7 == 'VlnPlot'", class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_conditionbased1_plot_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                  status = "warning",
                  solidHeader = F,
                  withSpinner(plotOutput("m_conditionbased1_plot",height = "1900px")),
              ),
            ),
          fluidRow(
              box(id = "m_conditionbased_box4",status = "warning", width = 11,
                  solidHeader = F,
                  column(
                    h3("Differentially expressed genes"), 
                    downloadBttn(outputId = "download_m_conditionbased1_table", label = "Download as csv"),
                    withSpinner(dataTableOutput("m_conditionbased1_table")), width = 11)
              ),
            ),
          box(id = "m_conditionbased_box5", width = 12,
                hr(),
                br(),
                downloadBttn(outputId = "m_conditionbased", label = "Download Seurat Object"),
            )
        ))
      ),

      tabItem(
        tabName = "s_stats",
        vst_page_header("s_stats"),
        fluidRow(
          column(width = 3,
            box(id = "subclustering_selection_box", title = "Select cells for subclustering", width = 12, status = "primary", solidHeader = TRUE,
              actionButton("info_btn10", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Subclustering"),
              h3(id = "m_subclustering0", "Please run upto Single or Multiple samples Analysis upto Celltype prediction to begin this analysis"),
              selectInput("m_subclustering1", label = "Select the cluster type for sub clustering", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted", "Select the gene of interest to extract the cells (positive selection)"="selected_gene", "Exclude cells expressing the selected genes, and retain the remaining cells (negative selection)"="exclude_selected_gene"), selected = "seurat_clusters"),
              uiOutput("m_subclustering_2"),
              uiOutput("m_subclustering_3"),
              textInput("m_subclustering_4", label ="Type gene name to extract the cells eg: (MEF2B) or (MEF2B,DTX1)", value = "", width = NULL, placeholder = NULL),
              textInput("m_subclustering_5", label ="Type gene name to exclude the cells eg: (MEF2B) or (MEF2B,DTX1)", value = "", width = NULL, placeholder = NULL),
              actionBttn("subclustering_multiple_sample_submit", "Submit", style = "unite",color = "primary")
            )
          ),
          column(width = 9,
            box(id = "m_subclustering_box1", width = 10,
                                  # h4("Total number of cells in the selected clusters"),
                                  # withSpinner(verbatimTextOutput("subclustering_multiple_cell_text_level")),
                                  h3("Number of cells in the sample(s)"), 
                                  downloadBttn(outputId = "download_subclustering_multiple_cell_table", label = "Download as csv"),
                                  withSpinner(dataTableOutput("subclustering_multiple_cell_table"))
                              ),
            fluidRow(
                                box(id = "m_subclustering_box2", 
                                    h3("QC Stats for sleected sub clusters"), 
                                    actionBttn("download_m_subclustering_qc", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                  shiny::tags$div(class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_subclustering_qc_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                                    status = "warning", 
                                    solidHeader = F,
                                    withSpinner(plotOutput("m_subclustering_qc", width = "1000px", height = "500px"))),
                              ),
            fluidRow(
                                box(id = "m_subclustering_box4", 
                                    h3("QC Stats for sleected sub clusters spatial image"), 
                                    actionBttn("download_m_subclustering_qc_sp", "Download plot",  style = "unite",color = "primary", icon = icon("download")), 
                                    status = "warning", 
                                    solidHeader = F,
                                    withSpinner(plotOutput("m_subclustering_qc_sp", width = "1000px", height = "500px"))),
                              ),
            box(id = "m_subclustering_box3", width =12,
                                  hr(),
                                  downloadBttn(outputId = "m_subclustering_stats", label = "Download Seurat Object"),
                                  actionLink("link_m_subclustering_normalization", actionBttn("MSUBQCButtonLoad", "NEXT STEP (Normalization and PCA analysis)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                              )
          )
        )
      ),

      tabItem(
        tabName = "s_norm",
        vst_page_header("s_norm"),
        fluidRow(column(width = 12,
          actionButton("info_btn11", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Normalization and PCA"),
          h5("Please use the same normalization method used in single or multiple samples analysis"),
          fluidRow(
                              column(width =4, selectInput("subclustering_multiple_sample_normalization_method", label = "Normalization method", choices = c("LogNormalize"="LogNormalize", "SCTransform"="SCTransform"), selected = "SCTransform")),
                              column(width =4, selectInput("subclustering_multiple_sample_assay", label = "Assay to use", choices = c("Auto detect" = "auto", "RNA" = "RNA", "Spatial" = "Spatial", "SCT" = "SCT"), selected = "auto")),
                            ),
          fluidRow( 
                              #box(id = "boxLogNormalize",
                              column(width =4, numericInput("subclustering_multiple_sample_scale_factor", label = "Scale factor", value = 10000)),
                              column(width =4, selectInput("subclustering_multiple_sample_normalization_variable_genes", label = "variable genes detection", choices = c( "vst"="vst", "mean.var.plot (mvp)"="mean.var.plot", "dispersion (disp)"="dispersion"), selected = "vst")),  
                              column(width =4, numericInput("subclustering_multiple_sample_var_genes", label = "Number of top variable features", value = 2000)),
                              #),
                              column(width =4, numericInput("subclustering_multiple_sample_var_genes1", label = "Number of top variable features", value = 1000)),
                              column(width =4, numericInput("subclustering_multiple_sample_pca_dim", label = "Number of dimensions (PCA)", value = 30)),
                              br(),
                              column(width =4, actionBttn("subclustering_multiple_sample_normalization", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_pca_box1", 
                                  h3("Dimension reduction heatmap  for PCA data"), 
                                  actionBttn("download_m_subclustering_pca_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_pca_plot", height = 600))),
                              
                              box(id = "m_subclustering_elbow_box", 
                                  h3("Elbow plot"), 
                                  actionBttn("download_m_subclustering_elbow_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_elbow_plot", height = 600))),
                            ),
          fluidRow(
                              
                              box(id = "m_subclustering_pca_box2", 
                                  h3("PCA sample(s) based"), 
                                  actionBttn("download_m_subclustering_pca2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_pca2_plot", height = 600))),
                              
                              box(id = "m_subclustering_pca_box3", 
                                  h3("PCA group(s) based"), 
                                  actionBttn("download_m_subclustering_pca3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_pca3_plot", height = 600))),
                            ),
          box(id = "m_subclustering_pca_box4", width = 12,
                                hr(),
                                downloadBttn(outputId = "m_subclustering_normalization", label = "Download Seurat Object"),
                                actionLink("link_m_subclustering_clustering", actionBttn("MSUBCLUSTERINGButtonLoad", "NEXT STEP (Clustering)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      tabItem(
        tabName = "s_clust",
        vst_page_header("s_clust"),
        fluidRow(column(width = 12,
          actionButton("info_btn12", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Clustering"),
          fluidRow(
                              h3("Nearest-neighbour graph construction"),
                              column(3, numericInput("m_subclustering_clustering1", label = "Number of dimensions", min = 0, max = 100, value = 30, step = 1)),
                              column(3, numericInput("m_subclustering_clustering2", label = "k.param", value = 20, step = 1)),
                              column(3, numericInput("m_subclustering_clustering3", label = "n.trees", value = 50, step = 1)),
                            ),
          fluidRow(		
                              h3("Clustering parameters and integration method"),
                              column(3, numericInput("m_subclustering_clustering4", label = "Resolution", min = 0, max = 10, value = 0.5, step = 0.1)),
                              column(3, selectInput("m_subclustering_clustering5", label = "Clustering algorithm", choices = c("Louvain" = 1, "Louvain with multilevel refinement" = 2, "Smart local moving (SLM)" = 3, "Leiden" = 4), selected = 1)),
                              # ),
                              # fluidRow(
                              #   h3("Select integration method"),
                              #column(3, selectInput("m_subclustering_clustering13", label = "Integration method (except none, minimum two samples are required)", choices = c("None" = "None", "HarmonyIntegration" = "HarmonyIntegration", "CCAIntegration" = "CCAIntegration", "RPCAIntegration" = "RPCAIntegration", JointPCAIntegration = "JointPCAIntegration" ), selected = "cca")),
                            ),
          fluidRow( 
                              h3("Dimension reduction"),
                              column(3, radioButtons("m_subclustering_clustering6", label = "Plot Options", choices = c("UMAP" = "umap", "t-SNE" = "tsne"), selected = "umap", inline=T)),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_umap_box",                      
                                  h3("UMAP parameters"), 
                                  column(3, numericInput("m_subclustering_clustering7", label = "Number of dimensions", min = 0, max = 100, value = 30, step = 1)),
                                  column(3, numericInput("m_subclustering_clustering8", label = "k-nearest-neighbours", min = 0, max = 50, value = 20, step = 1)),
                                  column(3, numericInput("m_subclustering_clustering9", label = "min.dist", min = 0.001, max = 0.5, value = 0.3, step = 0.01)),
                                  column(3, selectInput("m_subclustering_clustering10", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                              ),
                            ),
          fluidRow(                  
                              box(id = "m_subclustering_tsne_box",                      
                                  h3("t-SNE parameters"),                 
                                  column(3, numericInput("m_subclustering_clustering11", label = "Number of dimensions",  min = 0, max = 100, value = 30, step = 1)),
                                  column(3, selectInput("m_subclustering_clustering12", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                              ),
                            ),
          fluidRow(
                              column(width =3, actionBttn("subclustering_multiple_sample_clustering", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_clustering_box1", 
                                  h3("UMAP / t-SNE cluster plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne1_plot", height = 600))),
                              
                              box(id = "m_subclustering_clustering_box2", 
                                  h3("Cluster based count bar plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne_bar1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne_bar1_plot", height = 600))),
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box11", 
                                  h3("UMAP / t-SNE cluster Spatial plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne4_plot", height = 600))),
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box3", 
                                  h3("UMAP / t-SNE condition(s) based plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne2_plot", height = 600))),
                              
                              box(id = "m_subclustering_clustering_box4", 
                                  h3("Condition(s) based count bar plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne_bar2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne_bar2_plot", height = 600))),
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box5", 
                                  h3("UMAP / t-SNE sample(s) based plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne3_plot", height = 600))),
                              
                              box(id = "m_subclustering_clustering_box6", 
                                  h3("Sample(s) based  count Bar plot"), 
                                  actionBttn("download_m_subclustering_umap_tsne_bar3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne_bar3_plot", height = 600))),
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box7", width = 5,
                                  column(
                                    h3("Number of cells in clusters", downloadBttn(outputId = "download_m_subclustering_clustering_table1", label = "Download as csv")),
                                    withSpinner(dataTableOutput("m_subclustering_clustering_table1")), width = 5),
                              ),
                              box(id = "m_subclustering_clustering_box9", width = 7,
                                  column(
                                    h3("Number of cells in clusters based on condition(s)", downloadBttn(outputId = "download_m_subclustering_clustering_table2", label = "Download as csv")),
                                    withSpinner(dataTableOutput("m_subclustering_clustering_table2")), width = 7),
                              ),
                              box(id = "m_subclustering_clustering_box10", width = 11,
                                  column(
                                    h3("Number of cells in clusters based on sample(s)", downloadBttn(outputId = "download_m_subclustering_clustering_table3", label = "Download as csv")),
                                    withSpinner(dataTableOutput("m_subclustering_clustering_table3")), width = 11),
                              ),    
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box12", width=10,
                                  h3("Spatial plot highlights each cluster separately, distinguishing individual samples"),
                                  actionBttn("download_m_subclustering_umap_tsne5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne5_plot", height = 900)),
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_clustering_box13", width=10,
                                  h3("Clusters split by condition(s)"),
                                  actionBttn("download_m_subclustering_umap_tsne6_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne6_plot", height = 900)),
                              ),
                              box(id = "m_subclustering_clustering_box14", width=10,
                                  h3("Clusters split by and sample(s)"),
                                  actionBttn("download_m_subclustering_umap_tsne7_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne7_plot", height = 900)),
                              ),
                              box(id = "m_subclustering_clustering_box15", width=10,
                                  h3("Clusters split by and condition(s) and clusters"),
                                  actionBttn("download_m_subclustering_umap_tsne8_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_umap_tsne8_plot", height = 900)),
                              ),
                            ),
          box(id = "m_subclustering_clustering_box8", width = 12,
                                hr(),
                                downloadBttn(outputId = "m_subclustering_clustering", label = "Download Seurat Object"),
                                actionLink("link_m_subclustering_marker", actionBttn("MSUBMARKERButtonLoad", "NEXT STEP (Markers and DE)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      tabItem(
        tabName = "s_marker",
        vst_page_header("s_marker"),
        fluidRow(column(width = 12,
          actionButton("info_btn13", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Markers and DE"),
          fluidRow(   
                              box(id = "m_subclustering_marker_box1",
                                  h5("Note: Please ensure you have more than one cluster before proceeding. If only a single cluster is present, subclustering will not work and downstream analyses will be unavailable. Select a different cluster or at least two clusters, then start subclustering again"),
                                  h3("Markers identification or Differential expression analysis"),
                                  column(6, selectInput("m_subclustering_marker1", label = "Select the analysis type", choices = c("Identify markers in all clusters" = 1, "Identify markers in one specific cluster" = 2, "Identify markers distinguishing a cluster from other cluster(s)" = 3, "Find conserved markers in one vs. all clusters" = 4, "Find conserved markers between two clusters" = 5), selected = 1)),
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_marker_box2",                      
                                  h3("Gene expression markers parameters"), 
                                  column(3, numericInput("m_subclustering_marker2", label = "Minimal percentage of cells", min = 0.01, max = 0.99, value = 0.25)),
                                  column(3, numericInput("m_subclustering_marker3", label = "log fold change threshold", min = 0.01, max = 0.99, value = 0.25)),
                                  column(3, selectInput("m_subclustering_marker4", label = "Statistical test", choices = c("wilcox"="wilcox", "wilcox_limma"="wilcox_limma", "bimod"="bimod", "roc"="roc", "t-test"="t", "LR"="LR", "MAST"="MAST"), selected = "wilcox")),
                                  column(3, selectInput("m_subclustering_marker5", label = "Return only positive markers", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                                  
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_marker_box3",  
                                  column(6, uiOutput("m_subclustering_marker_6")),
                                  column(6, uiOutput("m_subclustering_marker_7")),
                                  column(6, uiOutput("m_subclustering_marker_8")),
                                  column(6, uiOutput("m_subclustering_marker_9")),
                                  column(3, selectInput("m_subclustering_marker10", label = "group.var", choices = c("Condition" = "condition", "Samples" = "orig.ident"), selected = "condition")),
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_marker_box4",                      
                                  column(width =3, actionBttn("subclustering_multiple_sample_marker", "Detect marker genes",  style = "unite",color = "primary", icon = icon("download"))),
                              ),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_marker_box5",status = "warning", width = 11,
                                  solidHeader = F,
                                  column(
                                    h3("Identified markers / differentially expressed genes", id = "m_subclustering_marker11"), 
                                    h3("Conserved Markers genes", id = "m_subclustering_marker12"),  
                                    downloadBttn(outputId = "download_m_subclustering_marker1_table", label = "Download as csv"),
                                    withSpinner(dataTableOutput("m_subclustering_marker1_table")), width = 11)
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_marker_box6", width=10,height = "1000px",
                                  br(),
                                  br(),
                                  h3("Heatmap for top 5 marker genes in cluster(s)"),
                                  actionBttn("download_m_subclustering_marker1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_marker1_plot",height = "900px")),
                                  br(),
                                  br(),
                              ),
                            ),
          box(id = "m_subclustering_marker_box7", width = 12,
                                hr(),
                                br(),
                                downloadBttn(outputId = "m_subclustering_marker", label = "Download Seurat Object"),
                                actionLink("link_m_subclustering_prediction", actionBttn("MSUBANNOTATIONButtonLoad", "NEXT STEP (Cell Type Annotation)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      tabItem(
        tabName = "s_celltype",
        vst_page_header("s_celltype"),
        fluidRow(column(width = 12,
          actionButton("info_btn14", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Cell Annotation"),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box1",
                                  h3("Predict Cell Type "),
                                  h5("Please make sure 'Identify markers in all clusters' was run in the previous step before using GPTCelltype."),
                                  column(6, selectInput("m_subclustering_celltype1", label = "Cell type prediction method", choices = c("ScType" = 1, "SingleR" = 2, "GPTCelltype" = 3, "Use Own Labels" = 4), selected = 2)),
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box2",                      
                                  column(6, selectInput("m_subclustering_celltype2", label = "Select reference data", choices = c("Adrenal"="Adrenal","Brain"="Brain","Eye"="Eye","Heart"="Heart","Immune system"="Immune system","Intestine"="Intestine","Kidney"="Kidney","Liver"="Liver","Lung"="Lung","Muscle"="Muscle","Pancreas"="Pancreas","Placenta"="Placenta","Spleen"="Spleen","Stomach"="Stomach","Thymus"="Thymus"))),  
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box3",                      
                                  column(6, selectInput("m_subclustering_celltype3", label = "Select tissue", choices = c("Human primary cell atlas"="hpca","Blueprint/ENCODE"="blueprint_encode","Mouse RNA-seq"="mouse_rnaseq","Immunological Genome Project"="immgen","Database of Immune Cell Expression/eQTLs/Epigenomics"="dice","Novershtern hematopoietic data"="novershtern_hematopoietic","Monaco immune data"="monaco_immune"))),  
                                  column(6, selectInput("m_subclustering_celltype4", label = "DE.method", choices = c("classic"="classic", "wilcox"="wilcox", "t"="t"))),  
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box4",                      
                                  column(6, selectInput("m_subclustering_celltype5", label = "Select model", choices = gpt_celltype_model_choices, selected = "gpt-5.6-terra")),  
                                  column(6, numericInput("m_subclustering_celltype6", label = "Top gene numbers to predict cell type",  min = 1, max = 25, value = 10)),  
                                  column(
                                    12,
                                    passwordInput(
                                      "m_subclustering_celltype_api_key",
                                      label = "OpenAI API key (required for this GPTCelltype run)",
                                      value = "",
                                      width = "100%",
                                      placeholder = "Paste your OpenAI API key"
                                    ),
                                    tags$p(
                                      class = "text-info",
                                      tags$strong("Key privacy: "),
                                      "Your key is used only for this GPTCelltype analysis. It will be disabled in VisiumFlow and cleared from this session when the run finishes. It is not stored, logged, reused, or shared with other users."
                                    )
                                  )
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box5",
                                  uiOutput("m_subclustering_celltype7"),
                              ),
                            ),
          fluidRow(   
                              box(id = "m_subclustering_celltype_box6", 
                                  column(12, actionBttn("subclustering_multiple_sample_celltype", "Detect cell type",  style = "unite",color = "primary", icon = icon("download"))),
                              ),
                            ),
          # Plot options: a menu of its own (see the Cell Annotation page above)
          fluidRow(
                              box(id = "m_subclustering_celltype_box13",
                                  h3("Plot options"),
                                  column(12, selectInput("m_subclustering_celltype8", label = "Dim plots label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                                  column(12, selectInput("m_subclustering_celltype_splitby", label = "split.by", choices = c("none" = "none", "condition" = "condition", "orig.ident" = "orig.ident"), selected = "none")),
                                  column(12, helpText("Redraws only the UMAP / t-SNE and spatial cell type plots. The cell types, tables and heatmaps stay as they are.")),
                                  column(12, actionBttn("m_subclustering_celltype_replot", "Update plots",  style = "unite",color = "primary", icon = icon("rotate"))),
                              ),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_celltype_box7", width=10,height = "1000px",
                                  br(),
                                  br(),
                                  h3("Dimplot of annotated clusters"),
                                  actionBttn("download_m_subclustering_celltype1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_celltype1_plot",height = "900px")),
                                  #verbatimTextOutput("celltype_text_level"),
                                  br(),
                                  br(),
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_celltype_box11", width=10,height = "1000px",
                                  br(),
                                  br(),
                                  h3("Spatial Dimplot of annotated clusters"),
                                  actionBttn("download_m_subclustering_celltype4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_celltype4_plot",height = "900px")),
                                  #verbatimTextOutput("celltype_text_level"),
                                  br(),
                                  br(),
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_celltype_box12", status = "warning", width = 11,
                                  solidHeader = F,
                                  hr(),
                                  column(
                                    h3("Number of cells per cell type (assigned names)"),
                                    downloadBttn(outputId = "download_m_subclustering_celltype2_table", label = "Download as csv"),
                                    withSpinner(dataTableOutput("m_subclustering_celltype2_table")),
                                    br(),
                                    hr(),
                                    h3("Marker genes with the assigned cell type names"),
                                    h5("Marker table from 'Identify markers in all clusters' with the cell type name of each cluster. Own labels, ScType and GPTCelltype name whole clusters; SingleR names single cells, so each cluster shows its most frequent SingleR label."),
                                    downloadBttn(outputId = "download_m_subclustering_celltype3_table", label = "Download as csv"),
                                    withSpinner(dataTableOutput("m_subclustering_celltype3_table")),
                                    br(),
                                    hr(),
                                    h3("Heatmap of top 5 marker genes per cluster, grouped by the assigned cell type names"),
                                    actionBttn("download_m_subclustering_celltype5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                    withSpinner(plotOutput("m_subclustering_celltype5_plot",height = "900px")),
                                    width = 11)
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_celltype_box8",status = "warning", width = 11,
                                  solidHeader = F,
                                  hr(),
                                  column(
                                    h3("ScType scores", id = "m_subclustering_celltype9"), 
                                    h3("SingleR Scores", id = "m_subclustering_celltype10"), 
                                    downloadBttn(outputId = "download_m_subclustering_celltype1_table", label = "Download as csv"),
                                    withSpinner(dataTableOutput("m_subclustering_celltype1_table")), width = 11)
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_celltype_box9",
                                  br(),
                                  h3("SingleR score heatmap"),
                                  actionBttn("download_m_subclustering_celltype2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                                  status = "warning", 
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_celltype2_plot")),
                                  br(),
                                  h3("SingleR Delta distribution"),
                                  actionBttn("download_m_subclustering_celltype3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                                  withSpinner(plotOutput("m_subclustering_celltype3_plot")),
                                  br(),
                              ),
                            ),
          box(id = "m_subclustering_celltype_box10", width = 12,
                                hr(),
                                br(),
                                downloadBttn(outputId = "m_subclustering_celltype", label = "Download Seurat Object"),
                                actionLink("link_m_subclustering_clusterbased", actionBttn("MSUBCPlotsButtonLoad", "NEXT STEP (Cluster Based Plots)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      tabItem(
        tabName = "s_clusterplots",
        vst_page_header("s_clusterplots"),
        fluidRow(column(width = 12,
          actionButton("info_btn15", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Gene Plots"),
          fluidRow(   
                              box(id = "m_subclustering_clusterbased_box1",                      
                                  h3("Select the plot type to display"), 
                                  h5("Please make sure 'Identify markers in all clusters' and the same 'cell prediction method' were runned in the previous steps."),
                                  column(6, selectInput("m_subclustering_clusterbased1", label = "No. of features to display", choices = c("1" = 1, "2" = 2, "3"= 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10, "List of gene names" = "gene_name_list"), selected = 3)),
                                  column(6, textAreaInput("m_subclustering_clusterbased2", label ="Enter your genes for ploting (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                                  column(3, selectInput("m_subclustering_clusterbased3", label = "Plot type", choices = c("Spatial Plot" = "spatial_plot", "Dot Plot" = "Dot Plot", "Violin Plot" = "VlnPlot", "Ridge Plot"= "RidgePlot", "Feature Plot" = "FeaturePlot"), selected = "spatial_plot")),
                                  column(3, selectInput("m_subclustering_clusterbased4", label = "group.by", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                                  column(6, uiOutput("m_subclustering_clusterbased_6")),
                                  column(3, selectInput("m_subclustering_clusterbased5", label = "split.by", choices = c("None" = "NULL", "Condition" = "condition", "Samples" = "orig.ident"), selected = "NULL")),
                                  br(),
                                  br(),
                                  column(3, actionBttn("subclustering_multiple_sample_clusterbased", "Generate plots",  style = "unite",color = "primary", icon = icon("download"))),
                              ),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_clusterbased_box2", width=10,height = "2500px",
                                  
                                  br(),
                                  h3("Spatial feature / Dot / Violin / Ridge / Feature plot"),
                                  actionBttn("download_m_subclustering_clusterbased1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  conditionalPanel(condition = "input.m_subclustering_clusterbased3 == 'VlnPlot'", class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_subclustering_clusterbased1_plot_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_clusterbased1_plot",height = "2400px")),
                              ),
                            ),
          fluidRow(
                             box(id = "m_subclustering_clusterbased_box3",status = "warning", width = 11,
                                 solidHeader = F,
                                 hr(),
                                 column(
                                  h3("Top or selected genes, cell counts and proportion"),
                                   downloadBttn(outputId = "download_m_subclustering_clusterbased1_table", label = "Download as csv"),
                                   withSpinner(dataTableOutput("m_subclustering_clusterbased1_table")), width = 11)
                             ),
                            ),
          box(id = "m_subclustering_clusterbased_box4", width = 12,
                                hr(),
                                br(),
                                downloadBttn(outputId = "m_subclustering_clusterbased", label = "Download Seurat Object"),
                                actionLink("link_m_subclustering_conditionbased", actionBttn("MSUBCLUSTERButtonLoad", "NEXT STEP (Condition based analysis)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      tabItem(
        tabName = "s_condition",
        vst_page_header("s_condition"),
        fluidRow(column(width = 12,
          actionButton("info_btn16", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Condition Comparison"),
          fluidRow(   
                              box(id = "m_subclustering_conditionbased_box1",     
                                  h3(" Differential expression analysis between two groups"),
                                  column(6, uiOutput("m_subclustering_conditionbased_1")),
                                  column(6, uiOutput("m_subclustering_conditionbased_2")),
                                  column(6, selectInput("m_subclustering_conditionbased_cellgroup", label = "Restrict the analysis to selected", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                                  column(6, uiOutput("m_subclustering_conditionbased_cells_ui")),
                                  h3("Parameters to find the DEGs"), 
                                  column(3, numericInput("m_subclustering_conditionbased3", label = "Minimal percentage of cells", min = 0.01, max = 0.99, value = 0.25)),
                                  column(3, numericInput("m_subclustering_conditionbased4", label = "log fold change threshold", min = 0.01, max = 0.99, value = 0.25)),
                                  column(3, selectInput("m_subclustering_conditionbased5", label = "Statistical test", choices = c("wilcox"="wilcox", "wilcox_limma"="wilcox_limma", "bimod"="bimod", "roc"="roc", "t-test"="t", "LR"="LR", "MAST"="MAST"), selected = "wilcox")),
                                  column(3, selectInput("m_subclustering_conditionbased6", label = "Return only positive markers", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                                  column(6, selectInput("m_subclustering_conditionbased_method", label = "DE method", choices = c("Cell-level test (Seurat FindMarkers)" = "cell", "Pseudobulk, replicate-aware (edgeR)" = "pseudobulk"), selected = "cell")),
                                  column(6, selectInput("m_subclustering_conditionbased_replicate", label = "Biological replicate column (pseudobulk)", choices = c("Samples (orig.ident)" = "orig.ident", "Sample" = "sample"), selected = "orig.ident")),
                                  column(12, helpText("Pseudobulk sums the counts of each biological replicate (sample) and tests the conditions with edgeR; it needs at least two samples per condition. The cell-level test treats cells as replicates and is exploratory.")),
                              ),
                            ),
          fluidRow( 
                              box(id = "m_subclustering_conditionbased_box2",  
                                  h3("Parameters for ploting"),
                                  column(3, selectInput("m_subclustering_conditionbased7", label = "Plot type", choices = c("Spatial Plot" = "spatial_plot", "Dot Plot" = "Dot Plot", "Violin Plot" = "VlnPlot", "Ridge Plot"= "RidgePlot", "Feature Plot" = "FeaturePlot", "Volcano Plot" = "VolcanoPlot"), selected = "spatial_plot")),
                                  column(3, selectInput("m_subclustering_conditionbased8", label = "group.by", choices = c("Condition" = "condition", "Samples" = "orig.ident"), selected = "condition")),
                                  column(6, selectInput("m_subclustering_conditionbased9", label = "No. of features to display", choices = c("1" = 1, "2" = 2, "3"= 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10,"11" = 11, "12" = 12, "13"= 13, "14" = 14, "15" = 15, "16" = 16, "17" = 17, "18" = 18, "19" = 19, "20" = 20, "21" = 1, "22" = 22, "23"= 23, "24" = 24, "25" = 25, "List of gene names" = "gene_name_list"), selected = 5)),
                                  column(6, textAreaInput("m_subclustering_conditionbased10", label ="Enter your genes for ploting (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                                  br(),
                                  column(3, actionBttn("subclustering_multiple_sample_conditionbased", "Submit",  style = "unite",color = "primary", icon = icon("download"))),
                              ),
                            ),
          hr(),
          fluidRow(
                              box(id = "m_subclustering_conditionbased_box3", width=10,height = "2000px",
                                  br(),
                                  h3("Spatial feature / Dot / Violin / Ridge / Feature / Volcano plot"),
                                  actionBttn("download_m_subclustering_conditionbased1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  conditionalPanel(condition = "input.m_subclustering_conditionbased7 == 'VlnPlot'", class = "vst-dots-switch", shinyWidgets::materialSwitch(inputId = "m_subclustering_conditionbased1_plot_dots", label = "Show dots", value = TRUE, status = "primary", inline = TRUE)),
                                  status = "warning",
                                  solidHeader = F,
                                  withSpinner(plotOutput("m_subclustering_conditionbased1_plot",height = "1900px")),
                              ),
                            ),
          fluidRow(
                              box(id = "m_subclustering_conditionbased_box4",status = "warning", width = 11,
                                  solidHeader = F,
                                  column(
                                    h3("Differentially expressed genes"), 
                                    downloadBttn(outputId = "download_m_subclustering_conditionbased1_table", label = "Download as csv"),
                                    withSpinner(dataTableOutput("m_subclustering_conditionbased1_table")), width = 11)
                              ),
                            ),
          box(id = "m_subclustering_conditionbased_box5", width = 12,
                                hr(),
                                br(),
                                downloadBttn(outputId = "m_subclustering_conditionbased", label = "Download Seurat Object"),
                                #actionLink("link_m_subclustering_conditionbased", actionBttn("MSUBCONDITIONButtonLoad", "NEXT STEP (Cell Annotation)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                            )
        ))
      ),

      ##########################################################################################################
      ##################################### Spatial Analysis (new in VisiumFlow) ###############################
      ##########################################################################################################
      tabItem(
        tabName = "sp_svg",
        vst_page_header("sp_svg"),
        actionButton("info_btn_sp_svg", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Spatial Statistics"),
        fluidRow(
          box(id = "sp_svg_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_svg_box1", width = 12,
              h3("Find genes whose expression follows a spatial pattern"),
              fluidRow(
                column(3, selectInput("sp_svg_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_svg_method", label = "Method", choices = c("SPARK-X (SPARK package)" = "sparkx", "Moran's I (built-in)" = "moran", "nnSVG (slow; tests up to 500 genes)" = "nnsvg"), selected = "sparkx")),
                column(3, numericInput("sp_svg_ngenes", label = "Genes to test (most variable genes)", value = 2000, min = 100, max = 30000)),
                column(3, numericInput("sp_svg_min_spots", label = "Minimum spots/bins expressing a gene", value = 10, min = 1, max = 1000))
              ),
              fluidRow(
                column(3, numericInput("sp_svg_k", label = "Spatial neighbours (Moran's I)", value = 6, min = 3, max = 50)),
                column(3, numericInput("sp_svg_top", label = "Top genes to plot", value = 6, min = 1, max = 24)),
                column(3, numericInput("sp_svg_max_spots", label = "Maximum spots/bins per sample (random subset, 0 = all)", value = 50000, min = 0, max = 2000000)),
                column(3, br(), actionBttn("sp_svg_submit", "Find spatially variable genes", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("Each sample is tested separately on its own tissue coordinates. Genes are ranked by score within each sample and the ranks are averaged across samples. For large Visium HD data, a random subset of bins keeps run time reasonable.")
          )
        ),
        fluidRow(
          box(id = "sp_svg_box2", width = 12, status = "warning",
              h3("Spatially variable genes"),
              h4("Top spatially variable genes on the tissue"),
              actionBttn("download_sp_svg1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_svg1_plot", height = "900px")),
              h4("Top 30 genes by combined rank"),
              actionBttn("download_sp_svg2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_svg2_plot", height = "600px")),
              h4("Spatially variable gene table"),
              downloadBttn(outputId = "download_sp_svg1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_svg1_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_domain",
        vst_page_header("sp_domain"),
        actionButton("info_btn_sp_domain", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Spatial Domains"),
        fluidRow(
          box(id = "sp_domain_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_domain_box1", width = 12,
              h3("Identify tissue domains using expression and spatial neighbourhood"),
              fluidRow(
                column(3, selectInput("sp_domain_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_domain_method", label = "Method", choices = c("BANKSY (Banksy package)" = "banksy", "BANKSY-style neighbourhood smoothing (built-in)" = "builtin", "BayesSpace (standard Visium spots only)" = "bayesspace"), selected = "banksy")),
                column(3, sliderInput("sp_domain_lambda", label = "Spatial weight lambda (higher = smoother domains)", min = 0, max = 1, value = 0.2, step = 0.05)),
                column(3, numericInput("sp_domain_k", label = "Spatial neighbours (k_geom)", value = 6, min = 4, max = 100))
              ),
              fluidRow(
                column(3, numericInput("sp_domain_resolution", label = "Clustering resolution (BANKSY)", value = 0.5, min = 0.05, max = 3, step = 0.05)),
                column(3, numericInput("sp_domain_npcs", label = "Principal components", value = 20, min = 5, max = 50)),
                column(3, numericInput("sp_domain_q", label = "Number of domains (BayesSpace)", value = 7, min = 2, max = 30)),
                column(3, numericInput("sp_domain_nrep", label = "MCMC iterations (BayesSpace)", value = 10000, min = 1000, max = 50000, step = 1000))
              ),
              fluidRow(
                column(3, selectInput("sp_domain_compare", label = "Compare domains with", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own cell type labels" = "predicted"), selected = "predicted")),
                column(3, checkboxInput("sp_domain_markers", label = "Find domain marker genes", value = TRUE)),
                column(3, checkboxInput("sp_domain_integrate", label = "Integrate samples with Harmony (several samples)", value = TRUE)),
                column(3, br(), actionBttn("sp_domain_submit", "Find spatial domains", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("Suggested settings: standard Visium 55 um spots - lambda 0.2 and k_geom 6 (the six touching spots); Visium HD 8-16 um bins or segmented cells - lambda 0.8 and k_geom 15 to 30. Raise lambda for smoother, larger domains. With several samples, Harmony on the BANKSY principal components gives domains shared across samples."),
              helpText("Domains are stored as 'spatial_domain' and can be used as groups on the other Spatial Analysis pages.")
          )
        ),
        fluidRow(
          box(id = "sp_domain_box2", width = 12, status = "warning",
              h3("Spatial domains"),
              h4("Domains on the tissue"),
              actionBttn("download_sp_domain1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_domain1_plot", height = "800px")),
              h4("Domain composition"),
              actionBttn("download_sp_domain2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_domain2_plot", height = "600px")),
              h4("Domain marker genes (top 5 per domain)"),
              actionBttn("download_sp_domain3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_domain3_plot", height = "800px")),
              h4("Spots/bins per domain and sample"),
              downloadBttn(outputId = "download_sp_domain1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_domain1_table")),
              h4("Domain marker genes"),
              downloadBttn(outputId = "download_sp_domain2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_domain2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_deconv",
        vst_page_header("sp_deconv"),
        actionButton("info_btn_sp_deconv", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Cell Type Deconvolution"),
        fluidRow(
          box(id = "sp_deconv_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_deconv_box1", width = 12,
              h3("Estimate cell type composition with a single-cell reference (RCTD)"),
              fluidRow(
                column(3, selectInput("sp_deconv_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_deconv_ref_source", label = "Single-cell reference", choices = c("Upload my reference" = "upload", "Example reference (downloaded on first use)" = "example", "Tumour reference for the GSE230207 example (primary CNS lymphoma, GEO GSE181304)" = "pcnsl"), selected = "upload")),
                # the file box only for "Upload my reference"
                column(3, conditionalPanel("input.sp_deconv_ref_source == 'upload'",
                  fileInput("sp_deconv_ref_file", label = "Reference (.rds Seurat or SingleCellExperiment with a cell type column)", accept = c(".rds", ".RDS")))),
                column(3, uiOutput("sp_deconv_ref_column_ui"))
              ),
              fluidRow(
                column(3, selectInput("sp_deconv_mode", label = "RCTD mode", choices = c("Doublet (Visium HD bins / cells)" = "doublet", "Full (Visium 55 um spots)" = "full", "Multi (up to 4 types per spot)" = "multi"), selected = "full")),
                column(3, numericInput("sp_deconv_umi_min", label = "Minimum UMIs per spot/bin", value = 50, min = 1, max = 1000)),
                column(3, numericInput("sp_deconv_max_spots", label = "Maximum spots/bins to deconvolve (0 = all; the rest are labelled from nearest neighbours)", value = 50000, min = 0, max = 2000000)),
                column(3, numericInput("sp_deconv_cores", label = "CPU cores", value = 2, min = 1, max = 32))
              ),
              fluidRow(
                column(3, numericInput("sp_deconv_top", label = "Cell types to map", value = 6, min = 1, max = 30)),
                column(3, br(), actionBttn("sp_deconv_submit", "Run deconvolution", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("The reference must be from the same species and should contain at least 25 cells per cell type. The dominant cell type is stored as 'deconv_first_type' and the weights as 'deconv_<cell type>'.")
          )
        ),
        fluidRow(
          box(id = "sp_deconv_box2", width = 12, status = "warning",
              h3("Cell type deconvolution"),
              h4("Dominant cell type per spot/bin"),
              actionBttn("download_sp_deconv1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_deconv1_plot", height = "800px")),
              h4("Cell type weights on the tissue"),
              actionBttn("download_sp_deconv2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_deconv2_plot", height = "900px")),
              h4("Cell type composition per cluster"),
              actionBttn("download_sp_deconv3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_deconv3_plot", height = "600px")),
              h4("Mean cell type weights per cluster"),
              downloadBttn(outputId = "download_sp_deconv1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_deconv1_table")),
              h4("Cell type weights per spot/bin"),
              downloadBttn(outputId = "download_sp_deconv2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_deconv2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_niche",
        vst_page_header("sp_niche"),
        actionButton("info_btn_sp_niche", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Neighborhoods and Niches"),
        fluidRow(
          box(id = "sp_niche_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_niche_box1", width = 12,
              h3("Find cellular niches and co-localized cell types"),
              fluidRow(
                column(3, selectInput("sp_niche_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_niche_groupby", label = "Cell labels", choices = vst_sp_group_choices, selected = "predicted")),
                column(3, numericInput("sp_niche_k", label = "Neighbours per spot/bin", value = 10, min = 3, max = 100)),
                column(3, numericInput("sp_niche_n", label = "Number of niches", value = 6, min = 2, max = 30))
              ),
              fluidRow(
                column(3, numericInput("sp_niche_perm", label = "Permutations for co-localization", value = 100, min = 10, max = 1000)),
                column(3, br(), actionBttn("sp_niche_submit", "Find niches", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("Each spot/bin is described by the cell type mix of its nearest neighbours; these profiles are clustered into niches (as in Seurat BuildNicheAssay). Co-localization compares observed neighbour pairs with label permutations (z-scores). Niches are stored as 'niche'.")
          )
        ),
        fluidRow(
          box(id = "sp_niche_box2", width = 12, status = "warning",
              h3("Niches and neighbourhoods"),
              h4("Niches on the tissue"),
              actionBttn("download_sp_niche1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_niche1_plot", height = "800px")),
              h4("Cell type composition of each niche"),
              actionBttn("download_sp_niche2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_niche2_plot", height = "600px")),
              h4("Cell type co-localization (neighbourhood enrichment z-score)"),
              actionBttn("download_sp_niche3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_niche3_plot", height = "650px")),
              h4("Niche composition"),
              downloadBttn(outputId = "download_sp_niche1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_niche1_table")),
              h4("Neighbourhood enrichment"),
              downloadBttn(outputId = "download_sp_niche2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_niche2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_region",
        vst_page_header("sp_region"),
        actionButton("info_btn_sp_region", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Region and Boundary Analysis"),
        fluidRow(
          box(id = "sp_region_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_region_box1", width = 12,
              h3("Define regions and compare them"),
              fluidRow(
                column(3, selectInput("sp_region_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_region_mode", label = "How to define regions", choices = c("Draw regions with the lasso" = "lasso", "Interface between two groups" = "boundary"), selected = "lasso")),
                column(3, selectInput("sp_region_groupby", label = "Colour / group spots by", choices = vst_sp_group_choices, selected = "seurat_clusters")),
                column(3, uiOutput("sp_region_sample_ui"))
              ),
              conditionalPanel(
                condition = "input.sp_region_mode == 'lasso'",
                helpText("Use the lasso or box tool of the plot to select spots, then add them to Region A or Region B. Large datasets are shown as a random subset; unselected spots take the label of their nearest shown spot."),
                if (requireNamespace("plotly", quietly = TRUE)) plotly::plotlyOutput("sp_region_lasso_plot", height = "650px") else helpText("Install the 'plotly' package to draw regions with the lasso: install.packages('plotly')."),
                fluidRow(
                  column(3, actionBttn("sp_region_add_a", "Add selection to Region A", style = "unite", color = "danger", icon = icon("plus"))),
                  column(3, actionBttn("sp_region_add_b", "Add selection to Region B", style = "unite", color = "success", icon = icon("plus"))),
                  column(3, actionBttn("sp_region_clear", "Clear regions", style = "unite", color = "warning", icon = icon("eraser"))),
                  column(3, verbatimTextOutput("sp_region_selection_text"))
                )
              ),
              conditionalPanel(
                condition = "input.sp_region_mode == 'boundary'",
                fluidRow(
                  column(3, uiOutput("sp_region_group_a_ui")),
                  column(3, uiOutput("sp_region_group_b_ui")),
                  column(3, numericInput("sp_region_distance", label = "Interface width (um)", value = 100, min = 5, max = 2000))
                ),
                helpText("Spots of group A within this distance of group B form 'A interface'; the rest of group A forms 'A core' (and the same for group B).")
              ),
              fluidRow(
                column(3, selectInput("sp_region_test", label = "Comparison", choices = c("Region A vs Region B (or A interface vs A core)" = "a_vs_b", "Region A vs all other spots" = "a_vs_rest"), selected = "a_vs_b")),
                column(3, numericInput("sp_region_logfc", label = "log2 fold-change threshold", value = 0.25, min = 0, max = 5, step = 0.05)),
                column(3, numericInput("sp_region_minpct", label = "Minimum fraction expressing", value = 0.1, min = 0, max = 1, step = 0.05)),
                column(3, br(), actionBttn("sp_region_submit", "Compare regions", style = "unite", color = "primary", icon = icon("play")))
              )
          )
        ),
        fluidRow(
          box(id = "sp_region_box2", width = 12, status = "warning",
              h3("Region comparison"),
              h4("Regions on the tissue"),
              actionBttn("download_sp_region1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_region1_plot", height = "750px")),
              h4("Volcano plot"),
              actionBttn("download_sp_region2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_region2_plot", height = "600px")),
              h4("Top differentially expressed genes"),
              actionBttn("download_sp_region3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_region3_plot", height = "600px")),
              h4("Differential expression between regions"),
              downloadBttn(outputId = "download_sp_region1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_region1_table")),
              h4("Spots/bins per region"),
              downloadBttn(outputId = "download_sp_region2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_region2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_dsp",
        vst_page_header("sp_dsp"),
        actionButton("info_btn_sp_dsp", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Differential Spatial Patterns"),
        fluidRow(
          box(id = "sp_dsp_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_dsp_box1", width = 12,
              h3("Find genes whose spatial pattern changes between conditions"),
              fluidRow(
                column(3, selectInput("sp_dsp_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_dsp_groupby", label = "Spatial structure (domains or clusters)", choices = vst_sp_group_choices, selected = "spatial_domain")),
                column(3, selectInput("sp_dsp_method", label = "Method", choices = c("DESpace (DESpace package)" = "despace", "Pseudobulk edgeR interaction test (built-in)" = "builtin"), selected = "despace")),
                column(3, numericInput("sp_dsp_min_counts", label = "Minimum pseudobulk counts per gene", value = 20, min = 1, max = 1000))
              ),
              fluidRow(
                column(3, numericInput("sp_dsp_top", label = "Top genes to plot", value = 4, min = 1, max = 12)),
                column(3, numericInput("sp_dsp_blocks", label = "Spatial blocks per sample when a condition has one sample", value = 3, min = 2, max = 10)),
                column(3, br(), actionBttn("sp_dsp_submit", "Find differential spatial patterns", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("Counts are summed per sample and domain, and the condition-by-domain interaction is tested with edgeR. The groups defined on the Quality Control page are the conditions (without groups, each sample is its own condition). With two or more samples per condition the samples are the replicates; when a condition has a single sample, each sample is split into spatial blocks that act as pseudo-replicates, and the results are exploratory. With a single condition (for example one sample), genes whose expression differs between the spatial domains are found instead (spatially variable patterns).")
          )
        ),
        fluidRow(
          box(id = "sp_dsp_box2", width = 12, status = "warning",
              h3("Differential spatial patterns"),
              h4("Top genes on the tissue, by sample"),
              actionBttn("download_sp_dsp1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_dsp1_plot", height = "900px")),
              h4("Pseudobulk expression by domain and condition"),
              actionBttn("download_sp_dsp2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_dsp2_plot", height = "600px")),
              h4("Gene-level results"),
              downloadBttn(outputId = "download_sp_dsp1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_dsp1_table")),
              h4("Domain-level results"),
              downloadBttn(outputId = "download_sp_dsp2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_dsp2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_cnv",
        vst_page_header("sp_cnv"),
        actionButton("info_btn_sp_cnv", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Spatial CNV"),
        fluidRow(
          box(id = "sp_cnv_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_cnv_box1", width = 12,
              h3("Infer copy-number changes and map tumour clones"),
              fluidRow(
                column(3, selectInput("sp_cnv_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_cnv_method", label = "Method", choices = c("fastCNV (fastCNV package)" = "fastcnv", "Smoothed expression CNV score (built-in)" = "builtin"), selected = "fastcnv")),
                column(3, selectInput("sp_cnv_species", label = "Species", choices = c("Human" = "human", "Mouse" = "mouse"), selected = "human")),
                column(3, selectInput("sp_cnv_groupby", label = "Groups used to pick the normal reference", choices = vst_sp_group_choices, selected = "predicted"))
              ),
              fluidRow(
                column(3, uiOutput("sp_cnv_reference_ui")),
                column(3, numericInput("sp_cnv_window", label = "Genes per smoothing window", value = 101, min = 21, max = 301, step = 10)),
                column(3, numericInput("sp_cnv_clones", label = "Number of CNV clones", value = 4, min = 2, max = 15)),
                column(3, br(), actionBttn("sp_cnv_submit", "Infer CNV", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("Choose the clusters or cell types that are expected to be normal (for example immune or stromal cells) as the reference. Without a reference, the average of all spots is used, which works only when most spots are normal.")
          )
        ),
        fluidRow(
          box(id = "sp_cnv_box2", width = 12, status = "warning",
              h3("Copy-number inference"),
              h4("CNV profile by chromosome"),
              actionBttn("download_sp_cnv1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_cnv1_plot", height = "700px")),
              h4("CNV score on the tissue"),
              actionBttn("download_sp_cnv2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_cnv2_plot", height = "750px")),
              h4("CNV clones on the tissue"),
              actionBttn("download_sp_cnv3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_cnv3_plot", height = "750px")),
              h4("CNV score per group"),
              downloadBttn(outputId = "download_sp_cnv1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_cnv1_table")),
              h4("CNV score and clone per spot/bin"),
              downloadBttn(outputId = "download_sp_cnv2_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_cnv2_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_activity",
        vst_page_header("sp_activity"),
        actionButton("info_btn_sp_activity", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Pathway and TF Activity"),
        fluidRow(
          box(id = "sp_activity_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_activity_box1", width = 12,
              h3("Score pathway, transcription factor or gene-signature activity per spot/bin"),
              fluidRow(
                column(3, selectInput("sp_activity_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_activity_type", label = "Activity", choices = c("PROGENy pathways (decoupleR)" = "progeny", "Transcription factors, CollecTRI/DoRothEA (decoupleR)" = "tf", "MSigDB Hallmark gene sets (UCell)" = "hallmark", "My gene signature (UCell)" = "custom"), selected = "progeny")),
                column(3, selectInput("sp_activity_species", label = "Species", choices = c("Human" = "human", "Mouse" = "mouse"), selected = "human")),
                column(3, selectInput("sp_activity_groupby", label = "Summarise by", choices = vst_sp_group_choices, selected = "predicted"))
              ),
              fluidRow(
                column(3, selectInput("sp_activity_method", label = "decoupleR method", choices = c("Univariate linear model (ulm)" = "ulm", "Multivariate linear model (mlm)" = "mlm", "Weighted mean (wmean)" = "wmean"), selected = "ulm")),
                column(3, numericInput("sp_activity_top", label = "Activities to map", value = 6, min = 1, max = 24)),
                column(3, textAreaInput("sp_activity_genes", label = "My gene signature (comma or line separated)", value = "", rows = 3, placeholder = "e.g. CD3D, CD3E, CD2, CD247")),
                column(3, br(), actionBttn("sp_activity_submit", "Score activity", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("PROGENy and CollecTRI networks are read from the progeny/dorothea packages or downloaded through decoupleR/OmnipathR on first use. Hallmark gene sets come from msigdbr.")
          )
        ),
        fluidRow(
          box(id = "sp_activity_box2", width = 12, status = "warning",
              h3("Activity scores"),
              h4("Most variable activities on the tissue"),
              actionBttn("download_sp_activity1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_activity1_plot", height = "900px")),
              h4("Mean activity per group"),
              actionBttn("download_sp_activity2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_activity2_plot", height = "650px")),
              h4("Mean activity per group (table)"),
              downloadBttn(outputId = "download_sp_activity1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_activity1_table"))
          )
        )
      ),
      tabItem(
        tabName = "sp_gradient",
        vst_page_header("sp_gradient"),
        actionButton("info_btn_sp_gradient", "Help", icon = icon("info-circle"), style = "margin-top: 5px; margin-bottom: 8px;", title = "Spatial Gradients"),
        fluidRow(
          box(id = "sp_gradient_box0", width = 12,
              h3("To begin this analysis, please complete Visium Analysis or Subclustering until the Cell Annotation step."))
        ),
        fluidRow(
          box(id = "sp_gradient_box1", width = 12,
              h3("Find genes that change with distance from a region"),
              fluidRow(
                column(3, selectInput("sp_gradient_source", label = "Input data", choices = vst_sp_source_choices, selected = "multiple_sample")),
                column(3, selectInput("sp_gradient_groupby", label = "Region defined by", choices = vst_sp_group_choices, selected = "seurat_clusters")),
                column(3, uiOutput("sp_gradient_anchor_ui")),
                column(3, numericInput("sp_gradient_maxdist", label = "Maximum distance from the region (um)", value = 500, min = 20, max = 10000))
              ),
              fluidRow(
                column(3, numericInput("sp_gradient_bins", label = "Distance bins", value = 10, min = 4, max = 40)),
                column(3, numericInput("sp_gradient_ngenes", label = "Genes to test (most variable genes)", value = 2000, min = 100, max = 30000)),
                column(3, numericInput("sp_gradient_top", label = "Top genes to plot (each direction)", value = 6, min = 1, max = 20)),
                column(3, br(), actionBttn("sp_gradient_submit", "Screen gradients", style = "unite", color = "primary", icon = icon("play")))
              ),
              helpText("For every spot/bin outside the chosen region, the distance to the nearest spot of the region is computed within its own sample. Genes are tested for a monotonic trend with distance (Spearman correlation), similar to SPATA2 spatial annotation screening.")
          )
        ),
        fluidRow(
          box(id = "sp_gradient_box2", width = 12, status = "warning",
              h3("Spatial gradients"),
              h4("Distance from the region"),
              actionBttn("download_sp_gradient1_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_gradient1_plot", height = "750px")),
              h4("Top genes along the distance"),
              actionBttn("download_sp_gradient2_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_gradient2_plot", height = "650px")),
              h4("Expression of top genes across distance bins"),
              actionBttn("download_sp_gradient3_plot", "Download plot", style = "unite", color = "primary", icon = icon("download")),
              withSpinner(plotOutput("sp_gradient3_plot", height = "650px")),
              h4("Gradient table"),
              downloadBttn(outputId = "download_sp_gradient1_table", label = "Download as csv"),
              withSpinner(dataTableOutput("sp_gradient1_table"))
          )
        )
      ),
      tabItem(
        tabName = "adv_cccn",
        vst_page_header("adv_cccn"),
        fluidRow(column(width = 12,
          actionButton("info_btn17", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Correlation"),
          fluidRow( 
              box(id = "s_cccn_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_cccn_box1",
                  h3("Cell cluster correlation network analysis"),
                  h3("Select the input data and celltype method for analysis"),
                  column(3, selectInput("s_cccn1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering"), selected = "multiple_sample")),
                  column(3, selectInput("s_cccn2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(3, selectInput("s_cccn3", label = "Correlation method", choices = c("pearson"="pearson","spearman"="spearman","kendall"="kendall"), selected = "spearman")),
                  column(3, actionBttn("single_multiple_sample_cccn", "Cluster correlation network",  style = "unite",color = "primary", icon = icon("download"))),		
              ),
            ),
          hr(),
          fluidRow(
              box(id = "s_cccn_box2",status = "warning", width=12,
                  
                  h3("Cluster-based correlation matrix plot"),
                  actionBttn("download_s_cccn1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cccn1_plot", height = "600px")),
                  h3("Cluster-based Correlation Network plot"),
                  actionBttn("download_s_cccn2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cccn2_plot", height = "600px")),
                  br(),
                  h3("Cluster-based correlation table"), 
                  downloadBttn(outputId = "download_s_cccn1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_cccn1_table")),
                  hr(),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_go",
        vst_page_header("adv_go"),
        fluidRow(column(width = 12,
          actionButton("info_btn18", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Gene Ontology"),
          fluidRow( 
              box(id = "s_go_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_go_box1",
                  h3("Select the input data and cluster(s) for analysis"),
                  column(6, selectInput("s_go1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering", "List of gene names" = "gene_name_list"), selected = "multiple_sample")),
                  column(6, textAreaInput("s_go14", label ="Enter your genes (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  column(6, selectInput("s_go2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(6, uiOutput("s_go_3")),
                  column(6, numericInput("s_go4", label = "p_val_adj", value = 0.05)),
                  
              ),
              box(id = "s_go_box2",
                  h3("GO term parameters"),
                  column(4, selectInput("s_go5", label = "Organism", choices = c("Human"="org.Hs.eg.db", "Mouse"="org.Mm.eg.db", "Rat"="org.Rn.eg.db", "Pig"="org.Ss.eg.db", "Rhesus"="org.Mmu.eg.db"), selected = "org.Hs.eg.db")),
                  column(4, selectInput("s_go6", label = "Ontology", choices = c("BP"="BP", "MF"="MF", "CC"="CC", "ALL"="ALL"), selected = "BP")),
                  column(4, selectInput("s_go7", label = "pAdjustMethod", choices = c("holm"="holm", "hochberg"="hochberg", "hommel"="hommel", "bonferroni"="bonferroni", "BH"="BH", "BY"="BY", "fdr"="fdr", "none"="none"), selected = "BH")),
                  column(4, numericInput("s_go8", label = "pvalueCutoff", value = 0.05)),
                  column(4, numericInput("s_go9", label = "qvalueCutoff", value = 0.2)),
                  column(4, numericInput("s_go10", label = "Minimal size of genes", value = 10)),
                  column(4, numericInput("s_go11", label = "Maximal size of genes", value = 500)),
                  column(4, actionBttn("single_multiple_sample_go", "Go term",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "s_go_box3",status = "warning", width = 12,
                  
                  h3("GO enrichment plot"),
                  fluidRow(
                    column(4, selectInput("s_go12", label = "Visualization", choices = davis_enrich_styles("go"), selected = "dot")),
                    column(3, numericInput("s_go13", label = "Terms to show", value = 10, min = 1, max = 50)),
                    column(5, selectInput("s_go_term", label = "Enriched term (expression boxplot)", choices = character()))),
                  helpText("Change the visualization or the number of terms at any time; the plot is redrawn without running the analysis again."),
                  actionBttn("download_s_go1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_go1_plot", height = "600px")),
                  br(),
                  h3("Summary table"), 
                  downloadBttn(outputId = "download_s_go1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_go1_table")),
                  hr(),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_pathway",
        vst_page_header("adv_pathway"),
        fluidRow(column(width = 12,
          actionButton("info_btn19", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Pathway Analysis"),
          fluidRow( 
              box(id = "s_pathway_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_pathway_box1",
                  h3("Select the input data and cluster(s) for analysis"),
                  column(4, selectInput("s_pathway6", label = "Pathway database", choices = c("KEGG (offline, MSigDB gene sets)" = "msigdb_kegg", "Reactome (offline, MSigDB gene sets)" = "msigdb_reactome", "WikiPathways (offline, MSigDB gene sets)" = "msigdb_wikipathways", "Hallmark (offline, MSigDB gene sets)" = "msigdb_hallmark", "KEGG (online, KEGG web service)" = "KEGG", "Reactome (ReactomePA)" = "Reactome"), selected = "msigdb_kegg")),
                  column(4, selectInput("s_pathway1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering", "List of gene names" = "gene_name_list"), selected = "multiple_sample")),
                  column(4, textAreaInput("s_pathway14", label ="Enter your genes (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  column(4, selectInput("s_pathway2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(4, uiOutput("s_pathway_3")),
                  column(4, numericInput("s_pathway4", label = "p_val_adj", value = 0.05)),
              ),
              box(id = "s_pathway_box2",
                  h3("Pathway parameters"), 
                  column(4, selectInput("s_pathway5", label = "Organism", choices = c("Human"="org.Hs.eg.db", "Mouse"="org.Mm.eg.db", "Rat"="org.Rn.eg.db"), selected = "org.Hs.eg.db")),
                  column(4, selectInput("s_pathway7", label = "pAdjustMethod", choices = c("holm"="holm", "hochberg"="hochberg", "hommel"="hommel", "bonferroni"="bonferroni", "BH"="BH", "BY"="BY", "fdr"="fdr", "none"="none"), selected = "BH")),
                  column(4, numericInput("s_pathway8", label = "pvalueCutoff", value = 0.05)),
                  column(4, numericInput("s_pathway9", label = "qvalueCutoff", value = 0.2)),
                  column(4, numericInput("s_pathway10", label = "Minimal size of genes", value = 10)),
                  column(4, numericInput("s_pathway11", label = "Maximal size of genes", value = 500)),
                  column(4, actionBttn("single_multiple_sample_pathway", "Pathway analysis",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "s_pathway_box3",status = "warning", width = 12,
                  
                  h3("Pathway plot"),
                  fluidRow(
                    column(4, selectInput("s_pathway12", label = "Visualization", choices = davis_enrich_styles("pathway"), selected = "dot")),
                    column(3, numericInput("s_pathway13", label = "Terms to show", value = 10, min = 1, max = 50)),
                    column(5, selectInput("s_pathway_term", label = "Pathway (expression boxplot)", choices = character()))),
                  helpText("Change the visualization or the number of terms at any time; the plot is redrawn without running the analysis again."),
                  actionBttn("download_s_pathway1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_pathway1_plot", height = "600px")),
                  br(),
                  h3("Summary table"), 
                  downloadBttn(outputId = "download_s_pathway1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_pathway1_table")),
                  hr(),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_gsea",
        vst_page_header("adv_gsea"),
        fluidRow(column(width = 12,
          actionButton("info_btn20", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "GSEA"),
          fluidRow( 
              box(id = "s_gsea_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_gsea_box1",
                  #h5("Run the single or multiple samples analysis before start this analysis"),
                  h3("Select the input data and cluster(s) for analysis"),
                  column(6, selectInput("s_gsea1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering"), selected = "multiple_sample")),
                  #column(6, textAreaInput("s_gsea13", label ="Enter your genes (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  column(6, selectInput("s_gsea2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  column(6, uiOutput("s_gsea_3")),
                  column(6, numericInput("s_gsea4", label = "p_val_adj", value = 0.05)),
              ),
              box(id = "s_gsea_box2",
                  h3("GSEA parameters"), 
                  column(4, selectInput("s_gsea5", label = "Organism", choices = c("Human"="Homo sapiens", "Mouse"="Mus musculus"), selected = "Homo sapiens")),
                  column(4, selectInput("s_gsea6", label = "Collection (from MSigDB)", choices = c("Hallmark gene sets (H)"="H", "Positional gene sets (C1)"="C1", "Curated gene sets (C2)"="C2", "Regulatory target gene sets (C3)"="C3", "Computational gene sets (C4)"="C4", "Ontology gene sets (C5)" ="C5", "Oncogenic signature gene sets (C6)"="C6", "Immunologic signature gene sets (C7)"="C7", "Cell type signature gene sets (C8)"="C8", "Computational perturbation signature gene sets (C9)"="C9"), selected = "C2")),
                  column(4, selectInput("s_gsea7", label = "ScoreType", choices = c("std"="std", "pos"="pos", "neg"="neg"), selected = "std")),
                  column(4, numericInput("s_gsea8", label = "Minimal size of genes", value = 15)),
                  column(4, numericInput("s_gsea9", label = "Maximal size of genes", value = 50)),
                  column(4, numericInput("s_gsea10", label = "Number of permutations", value = 100)),
                  column(4, actionBttn("single_multiple_sample_gsea", "GSEA analysis",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "s_gsea_box3",status = "warning", width = 12,
                  
                  h3("GSEA plot"),
                  fluidRow(
                    column(4, selectInput("s_gsea11", label = "Visualization", choices = davis_enrich_styles("gsea"), selected = "dot")),
                    column(3, numericInput("s_gsea12", label = "Gene sets to show", value = 10, min = 2, max = 40)),
                    column(5, selectInput("s_gsea_term", label = "Gene set (expression boxplot, running score)", choices = character()))),
                  helpText("Change the visualization or the number of gene sets at any time; the plot is redrawn without running the analysis again."),
                  actionBttn("download_s_gsea1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_gsea1_plot", height="800px")),
                  br(),
                  h3("Summary table"), 
                  downloadBttn(outputId = "download_s_gsea1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_gsea1_table")),
                  hr(),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_cellchat",
        vst_page_header("adv_cellchat"),
        fluidRow(column(width = 12,
          actionButton("info_btn21", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Cell-Cell Communication Analysis (Cell-chat)"),
          fluidRow( 
              box(id = "s_cellchat_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_cellchat_box1",
                  h3("Select the input data and celltype method for analysis"),
                  column(6, selectInput("s_cellchat1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering"), selected = "multiple_sample")),
                  column(6, selectInput("s_cellchat2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  h3("Cell-cell communication parameters  (CellChat)"),
                  column(6, selectInput("s_cellchat3", label = "Organism", choices = c("Human"="PPI.human", "Mouse"="PPI.mouse"), selected = "PPI.human")),
                  column(6, numericInput("s_cellchat4", label = "Threshold of the percent of cells expressed", value = 0)),
                  column(6, numericInput("s_cellchat5", label = "Threshold of Log Fold Change", value = 0)),
                  column(6, numericInput("s_cellchat6", label = "Threshold of p-values", value = 0.05)),
                  column(6, selectInput("s_cellchat7", label = "Methods for computing the average gene expression per cell group", choices = c("triMean"="triMean", "truncatedMean"="truncatedMean", "thresholdedMean"="thresholdedMean", "median"="median"), selected = "truncatedMean")),
                  column(6, numericInput("s_cellchat18", label = "Trim fraction for truncatedMean (lower it, e.g. 0.05, for sparse Visium HD bins)", value = 0.1, min = 0, max = 0.45, step = 0.01)),
                  column(6, selectInput("s_cellchat13", label = "distance.use", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(6, selectInput("s_cellchat14", label = "scale.distance", choices = c("1" = 1, "0.1" = 0.1, "0.01" = 0.01, "0.001" = 0.001, "0.11" = 0.11, "0.011" = 0.011), selected = 0.1)),
                  column(6, numericInput("s_cellchat15", label = "The maximum interaction/diffusion length of ligands (Unit: microns)", value = 250, min=1, max=1000)),
                  column(6, selectInput("s_cellchat16", label = "contact.dependent", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(6, numericInput("s_cellchat17", label = "center-to-center distance, unit: microns)", value = 100, min=1, max=1000)),
                  
                  column(6, numericInput("s_cellchat8", label = "Minmum number of cells required in each cell group for cell-cell communication", value = 10)),
                  column(6, numericInput("s_cellchat9", label = "Communication pattern k-value", value = 2)),
                  column(6, selectInput("s_cellchat10", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(6, actionBttn("single_multiple_sample_cellchat1", "Cell-Cell communication analysis",  style = "unite",color = "primary", icon = icon("download"))),
              ),
              
            ),
          hr(),
          fluidRow(
              br(),
              box(id = "s_cellchat_box2",status = "warning", width = 6,
                  h3("Interactions plot with counts"),
                  #actionBttn("download_s_cellchat1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat1_plot", width="600px",height = "600px")),
              ),
              box(id = "s_cellchat_box3",status = "warning", width = 6,
                  h3("Interactions plot with weights/strength"),
                  #actionBttn("download_s_cellchat2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat2_plot", width="600px",height = "600px")),
                  br(),
              ),
              box(id = "s_cellchat_box4",status = "warning", width = 12,
                  h3("Interaction heatmap"),
                  #actionBttn("download_s_cellchat3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat3_plot", height = "800px")),
                  br(),
              ),
              box(id = "s_cellchat_box5",status = "warning", width = 12,
                  h3("Incoming and outgoing signaling patterns"),
                  #actionBttn("download_s_cellchat4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat4_plot", height = "1000px")),
                  br(),
                  h3("Incoming and Outgoing communication pattern of target and secreting cells"),
                  #actionBttn("download_s_cellchat12_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                  withSpinner(plotOutput("s_cellchat12_plot", height = "1000px")),
                  br(),
                  h3("Interaction table"), 
                  downloadBttn(outputId = "download_s_cellchat1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_cellchat1_table")),
                  hr(),
              ),
            ),
          fluidRow(   
              box(id = "s_cellchat_box6", width = 12,  
                  h3("Show all the significant interactions associated with certain signaling pathways"), 
                  column(4, uiOutput("s_cellchat_11")),
                  column(4, selectInput("s_cellchat12", label = "Show label", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  br(),
                  column(4, actionBttn("single_multiple_sample_cellchat2", "Vizualize selected pathway",  style = "unite",color = "primary", icon = icon("download"))),
                  br(),
              ),
              box(id = "s_cellchat_box12",status = "warning", width = 12,
                  hr(),
                  br(),
                  h3("Interactions plot (Spatial)"),
                  actionBttn("download_s_cellchat13_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat13_plot", width="600px",height = "600px")),
              ),
              box(id = "s_cellchat_box7",status = "warning", width = 6,
                  h3("Interactions plot (Circle)"),
                  #actionBttn("download_s_cellchat5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat5_plot", width="600px",height = "600px")),
              ),
              box(id = "s_cellchat_box8",status = "warning", width = 6,
                  h3("Interactions plot (Chord)"),
                  #actionBttn("download_s_cellchat6_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat6_plot", width="600px",height = "600px")),
              ),
              box(id = "s_cellchat_box9",status = "warning", width = 12,
                  h3("Interaction heatmap"),
                  #actionBttn("download_s_cellchat7_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat7_plot", height = "800px")),
              ),
              box(id = "s_cellchat_box10",status = "warning", width = 12,
                  h3("Hierachy plot"),
                  #actionBttn("download_s_cellchat11_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat11_plot", height = "800px")),
                  h3("Bubble plot"),
                  actionBttn("download_s_cellchat8_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat8_plot", height = "800px")),
              ),
              box(id = "s_cellchat_box11",status = "warning", width = 12,
                  h3("Network analysis contribution bar plot"),
                  actionBttn("download_s_cellchat9_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat9_plot", height = "800px")),
                  br(),
                  h3("Gene expression plot"),
                  actionBttn("download_s_cellchat10_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_cellchat10_plot", height = "1000px")),
                  br(),
                  h3("Interaction table"), 
                  downloadBttn(outputId = "download_s_cellchat2_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_cellchat2_table")),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_traj",
        vst_page_header("adv_traj"),
        fluidRow(column(width = 12,
          actionButton("info_btn22", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Trajectory & Pseudotime Analysis (Monocle3)"),
          fluidRow( 
              box(id = "s_trajectory_box0",  width=12,
                  h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation and Markers and DE step."),
              ),
            ),
          fluidRow(   
              box(id = "s_trajectory_box1", 
                  h3("Select the input data and annotation method"),
                  column(6, selectInput("s_trajectory1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering"), selected = "multiple_sample")),
                  column(6, selectInput("s_trajectory2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                  h3("Parameters to Learn Trajectory"), 
                  h5("Please make sure you have used UMAP in the clustering steps"),
                  column(3, selectInput("s_trajectory3", label = "use_partition", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(3, selectInput("s_trajectory4", label = "close_loop", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, selectInput("s_trajectory5", label = "label_groups_by_cluster", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(3, selectInput("s_trajectory6", label = "label_branch_points", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, selectInput("s_trajectory7", label = "label_roots", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, selectInput("s_trajectory8", label = "label_leaves", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  br(),
                  column(3, actionBttn("single_multiple_sample_trajectory1", "Learn Trajectory",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          hr(),
          fluidRow(
              box(id = "s_trajectory_box2", width=12,
                  
                  br(),
                  h3("Trajectory plot"),
                  actionBttn("download_s_trajectory1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("s_trajectory1_plot", width="800px",height = "600px")),
                  br(),
                  hr(),
              ),
            ),
          fluidRow(   
              box(id = "s_trajectory_box3",                      
                  h3("Order cells in pseudotime"), 
                  #column(3, selectInput("s_trajectory9", label = "use_partition", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(3, uiOutput("s_trajectory_10")),
                  column(3, selectInput("s_trajectory11", label = "label_groups_by_cluster", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, selectInput("s_trajectory12", label = "label_branch_points", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, selectInput("s_trajectory13", label = "label_roots", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  column(3, selectInput("s_trajectory14", label = "label_leaves", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                  br(),
                  column(3, actionBttn("single_multiple_sample_trajectory2", "Pseudotime analysis",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          fluidRow(
              box(id = "s_trajectory_box4", width=12,
                  hr(),
                  br(),
                  h3("Cells plotted in pseudotime"),
                  actionBttn("download_s_trajectory2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  status = "warning", 
                  solidHeader = F,
                  withSpinner(plotOutput("s_trajectory2_plot", width="800px",height = "600px")),
                  br(),
                  h3("Cells ordered by Seurat cluster and Monocle3 pseudotime"),
                  actionBttn("download_s_trajectory3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_trajectory3_plot", height = "600px")),
                  br(),
                  hr(),
              ),
            ),
          fluidRow(   
              box(id = "s_trajectory_box5",                      
                  h3("Find genes that changes function during the pseudotime"), 
                  column(3, selectInput("s_trajectory15", label = "neighbor_graph", choices = c("Principal graph" = "principal_graph", "KNN" = "knn"), selected = "principal_graph")),
                  column(3, selectInput("s_trajectory16", label = "label_groups_by_cluster", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                  column(3, actionBttn("single_multiple_sample_trajectory3", "Find genes",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          fluidRow(
              box(id = "s_trajectory_box6",status = "warning", width = 11,
                  hr(),
                  h3("Pseudotime plot"),
                  actionBttn("download_s_trajectory4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_trajectory4_plot", width="600px",height = "600px")),
                  br(),
                  h3("Pseudotime plot with spatial images"),
                  actionBttn("download_s_trajectory7_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_trajectory7_plot", width="600px",height = "600px")),
                  br(),
                  h3("List of genes that changes function during the pseudotime"), 
                  downloadBttn(outputId = "download_s_trajectory1_table", label = "Download as csv"),
                  withSpinner(dataTableOutput("s_trajectory1_table")),
                  hr(),
              ),
            ),
          fluidRow(   
              box(id = "s_trajectory_box7",                      
                  h3("Plot the top or user listed genes to see the changes in pseudotime"), 
                  column(6, selectInput("s_trajectory17", label = "No. of genes to display", choices = c("1" = 1, "2" = 2, "3"= 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10, "List of gene names" = "gene_name_list"), selected = 5)),
                  column(6, textAreaInput("s_trajectory18", label ="Enter your genes for ploting (eg: gene names separated by , )", value = "", placeholder = "KLK2,KLK3,CTSG,MS4A3,CLEC4OP,KDR", height = '400px')),
                  column(3, actionBttn("single_multiple_sample_trajectory4", "Plot genes",  style = "unite",color = "primary", icon = icon("download"))),
              ),
            ),
          fluidRow(
              box(id = "s_trajectory_box8", width=12, status = "warning", 
                  hr(),
                  br(),
                  h3("Pseudotime plot for the top selected genes"),
                  actionBttn("download_s_trajectory5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_trajectory5_plot", height = "1000px")),
                  br(),
                  hr(),
                  h3("Pseudotime plot for the top selected genes with Spatial images"),
                  actionBttn("download_s_trajectory6_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                  withSpinner(plotOutput("s_trajectory6_plot", height = "1000px")),
                  br(),
                  hr(),
              ),
            )
        ))
      ),

      tabItem(
        tabName = "adv_coexp",
        vst_page_header("adv_coexp"),
        fluidRow(column(width = 12,
          actionButton("info_btn23", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Co-expression & Network Analysis (hdWGCNA)"),
          fluidRow( 
                  box(id = "s_hdwgcna_box0",  width=12,
                      h3("To begin this analysis, please complete Visium Analysis or Subclustering until Cell Annotation step."),
                  ),
                ),
          fluidRow(   
                  box(id = "s_hdwgcna_box1",
                      h3("Co-expression network analysis using hdWGCNA"),
                      h3("Select the input data and cluster(s) for analysis"),
                      column(6, selectInput("s_hdwgcna1", label = "Input data", choices = c("Output from single or multiple samples" = "multiple_sample", "Output from subclustering" = "multiple_sample_subclustering"), selected = "multiple_sample")),
                      column(6, selectInput("s_hdwgcna2", label = "Select the celltype method", choices = c("Seurat clusters" = "seurat_clusters", "Predicted or own label from previous methods" = "predicted"), selected = "seurat_clusters")),
                      column(6, uiOutput("s_hdwgcna_3")),
                      column(6, selectInput("s_hdwgcna4", label = " select the reduction type", choices = c("umap"="umap", "PCA"="PCA"), selected = "umap")),
                  ),
                  box(id = "s_hdwgcna_box2",
                      h3("Construct metacells"),
                      column(6, numericInput("s_hdwgcna5", label = "Nearest-neighbors parameter (k)", value = 10, min = 1, max = 100)),
                      column(6, numericInput("s_hdwgcna6", label = "Minimum number of cells in a particular grouping to construct metacells", value = 10, min = 1, max = 100)),
                      column(6, numericInput("s_hdwgcna7", label = "Maximum number of shared cells between two metacells", value = 15, min = 1, max = 100)),
                      column(6, numericInput("s_hdwgcna8", label = "Maximum target number of metacells to construct", value = 1000)),
                  ),
                  box(id = "s_hdwgcna_box3",
                      h3("Select soft-power"),
                      column(6, selectInput("s_hdwgcna9", label = "Network Type", choices = c("signed"="signed", "unsigned"="unsigned", "signed hybrid"="signed hybrid"), selected = "signed")),
                  ),
                  box(id = "s_hdwgcna_box4",
                      h3("Module eigengenes and connectivity"),
                      column(6, selectInput("s_hdwgcna10", label = "Scale model", choices = c("linear"="linear", "poisson"="poisson", "negbinom"="negbinom"), selected = "linear")),
                      column(6, selectInput("s_hdwgcna11", label = "Harmonized module eigengenes", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE")),
                      column(6, numericInput("s_hdwgcna12", label = "Show top N hub genes", value = 10, min = 1, max = 25)),
                  ),
                  box(id = "s_hdwgcna_box5",
                      h3("Module based UMAP Plot"),
                      column(6, numericInput("s_hdwgcna13", label = "No. of hub genes to label in each module", value = 5, min = 1, max = 10)),
                      column(6, selectInput("s_hdwgcna14", label = "Show edges between genes in different modules (grey edges)", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE")),
                      column(6, actionBttn("single_multiple_sample_hdwgcna", "WGCNA analysis",  style = "unite",color = "primary", icon = icon("download"))),
                  ),
                  hr(),
                ),
          fluidRow(
                  box(id = "s_hdwgcna_box6",
                      h3("UMAP plot to check the loaded the data is correct"),
                      actionBttn("download_s_hdwgcna1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna1_plot", height = "600px")),
                      h3("Soft power threshold plots"),
                      actionBttn("download_s_hdwgcna2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna2_plot", height = "600px")),
                      h3("Co-expression network plot"),
                      #verbatimTextOutput("text_level_test"),
                      withSpinner(uiOutput("s_hdwgcna3_plot")),
                      h3("Module ranked by eigengene-based connectivity kME"),
                      actionBttn("download_s_hdwgcna4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna4_plot", height = "600px")),
                      h3("Module feature plots"),
                      actionBttn("download_s_hdwgcna5_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna5_plot", height = "600px")),
                      h3("Module feature plots with Spatial image"),
                      actionBttn("download_s_hdwgcna10_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna10_plot", height = "900px")),
                      h3("Module correlagram plot"),
                      withSpinner(uiOutput("s_hdwgcna6_plot")),
                      h3("Module with Seurat’s dot plot"),
                      actionBttn("download_s_hdwgcna7_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_hdwgcna7_plot", height = "600px")),
                      h3("Individual module network plots"),
                      withSpinner(uiOutput("s_hdwgcna8_plot")),
                      h3("UMAP plot for co-expression networks"),
                      withSpinner(uiOutput("s_hdwgcna9_plot")),
                  ),
                  box(id = "s_hdwgcna_box7", width=8,
                      h3("Soft-power threshold table"), 
                      downloadBttn(outputId = "download_s_hdwgcna1_table", label = "Download as csv"),
                      withSpinner(dataTableOutput("s_hdwgcna1_table")),
                  ),
                  box(id = "s_hdwgcna_box8", width=12,
                      h3("Module assignment table"), 
                      downloadBttn(outputId = "download_s_hdwgcna2_table", label = "Download as csv"),
                      withSpinner(dataTableOutput("s_hdwgcna2_table")),
                  ),
                  box(id = "s_hdwgcna_box9", width=5,
                      h3("Top N hub genes"), 
                      downloadBttn(outputId = "download_s_hdwgcna3_table", label = "Download as csv"),
                      withSpinner(dataTableOutput("s_hdwgcna3_table")),
                      br(),
                  ),
                  hr(),
                  box(id = "s_hdwgcna_box10", width=12,
                      downloadBttn(outputId = "s_hdwgcna", label = "Download Object file"),
                      actionLink("link_s_tfrn", actionBttn("SNextButtonLoad", "NEXT STEP (Transcription factor regulatory network analysis)", style = "unite",color = "primary",icon = icon("arrow-right"), size = "md")),
                  ),
                )
        ))
      ),

      tabItem(
        tabName = "adv_tf",
        vst_page_header("adv_tf"),
        fluidRow(column(width = 12,
          actionButton("info_btn24", "Help", icon = icon("info-circle"), style = "margin-top: 5px;", title = "Transcription Factor Regulatory Network Analysis (hdWGCNA)"),
          fluidRow(   
                  box(id = "s_tfrn_box1",
                      h3("Transcription factor regulatory network analysis"),
                      column(6, selectInput("s_tfrn1", label = "Organism", choices = c("Human"="EnsDb.Hsapiens.v86", "Mouse"="EnsDb.Mmusculus.v79"), selected = "EnsDb.Hsapiens.v86")),
                  ),
                  box(id = "s_tfrn_box2",
                      h3("Identify TFs in promoter regions (uses JASPAR 2024 database, Motif scan and XGBoost)"),
                      column(6, numericInput("s_tfrn2", label = "max_depth", value = 1)),
                      column(6, numericInput("s_tfrn3", label = "eta", value = 0.1)),
                      column(6, numericInput("s_tfrn4", label = "alpha", value = 0.5)),
                  ),
                  box(id = "s_tfrn_box3",
                      h3("Define TF Regulons"),
                      column(6, numericInput("s_tfrn5", label = "Threshold for regulatory score", value = 0.01, min=0, max=1)),
                      column(6, numericInput("s_tfrn6", label = "The number of top TFs to keep for each gene", value = 10, min=1, max=20)),
                  ),
                  box(id = "s_tfrn_box4",
                      h3("Calculate regulon expression signatures"),
                      column(6, numericInput("s_tfrn7", label = "Positive regulon score thresold", value = 0.05, min = 0, max = 1)),
                      column(6, numericInput("s_tfrn8", label = "Negative regulon score thresold", value = -0.05, min = 0, max = -1)),
                      column(6, actionBttn("single_multiple_sample_tfrn1", "Transcription factor analysis",  style = "unite",color = "primary", icon = icon("download"))),
                  ),
                ),
          hr(),
          fluidRow(
                  box(id = "s_tfrn_box5", width=12,
                      h3("Module regulatory network plot (Positive)"),
                      actionBttn("download_s_tfrn1_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn1_plot", width="800px", height = "600px")),
                      
                      h3("Module regulatory network plot (Negative)"),
                      actionBttn("download_s_tfrn2_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn2_plot", width="800px", height = "600px")),
                      
                      h3("Module regulatory network plot (Both)"),
                      actionBttn("download_s_tfrn3_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                      withSpinner(plotOutput("s_tfrn3_plot", width="800px",height = "600px")),
                      
                      h3("Module regulatory network plot (Module UMAP)"),
                      actionBttn("download_s_tfrn4_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn4_plot", width="800px", height = "600px")),
                      
                      h3("TF network table"), 
                      downloadBttn(outputId = "download_s_tfrn1_table", label = "Download as csv"),
                      withSpinner(dataTableOutput("s_tfrn1_table")),
                      hr(),
                  ),
                ),
          fluidRow(   
                  box(id = "s_tfrn_box6", width = 12,  
                      h3("Select a TF of interest"), 
                      column(6, uiOutput("s_tfrn_11")),
                      h3("Bar plot parameter"), 
                      column(6, numericInput("s_tfrn12", label = "Number of top and bottom target genes", value = 10, min = 1 , max = 25)),
                      h3("Network plot parameter"), 
                      column(4, selectInput("s_tfrn13", label = "Attribute to color the network edges", choices = c("Cor" = "Cor", "Gain" = "Gain"), selected = "Cor")),
                      column(4, selectInput("s_tfrn14", label = "Number of layers to extend the TF network", choices = c("Primary" = 1, "Primary and secondary" = 2, "Primary, secondary and tertiary" = 3), selected = 2)),
                      column(4, actionBttn("single_multiple_sample_tfrn2", "Plot networks",  style = "unite",color = "primary", icon = icon("download"))),
                      br(),
                      
                  ),
                ),
          hr(),
          fluidRow(
                  box(id = "s_tfrn_box7", width=12,
                      h3("Feature plot of selected TF"),
                      actionBttn("download_s_tfrn11_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn11_plot", width="800px", height = "600px")),
                      
                      h3("Feature plot of selected TF with spatial image"),
                      actionBttn("download_s_tfrn16_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn16_plot", width="800px", height = "600px")),
                      
                      h3("Top target genes within TF regulons"),
                      actionBttn("download_s_tfrn12_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn12_plot", width="800px", height = "600px")),
                      
                      h3("TF network plot (Positive)"),
                      actionBttn("download_s_tfrn13_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")),
                      withSpinner(plotOutput("s_tfrn13_plot", width="800px",height = "600px")),
                      
                      h3("TF network plot (Negative)"),
                      actionBttn("download_s_tfrn14_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn14_plot", width="800px", height = "600px")),
                      
                      h3("TF network plot (Both)"),
                      actionBttn("download_s_tfrn15_plot", "Download plot", style = "unite",color = "primary", icon = icon("download")), 
                      withSpinner(plotOutput("s_tfrn15_plot", width="800px", height = "800px")),
                      hr(),
                      br(),
                      downloadBttn(outputId = "s_tfrn", label = "Download Object file"),
                  ),
                )
        ))
      ),

      tabItem(
        tabName = "run_log",
        vst_page_header("run_log"),
        fluidRow(column(width = 12,
          tags$style(HTML("
              .vstdavis-console-note { color: #555555; margin-bottom: 8px; }
              .vstdavis-console-toolbar {
                display: flex; flex-wrap: wrap; align-items: center; gap: 8px 16px;
                margin-bottom: 8px;
              }
              .vstdavis-console-toolbar label { font-weight: normal; margin: 0; cursor: pointer; }
              .vstdavis-console-toolbar input[type='checkbox'] { margin: 0 4px 0 0; vertical-align: -1px; }
              .vstdavis-console-toolbar select { width: auto; display: inline-block; }
              .vstdavis-console-toolbar .vstdavis-console-count { color: #6e7781; font-size: 12px; margin-left: auto; }
              .vstdavis-console-legend { font-size: 12px; color: #555555; margin-bottom: 6px; }
              .vstdavis-console-legend span { margin-right: 14px; white-space: nowrap; }
              .vstdavis-console-legend span::before {
                content: ''; display: inline-block; width: 9px; height: 9px; border-radius: 2px;
                margin-right: 5px; vertical-align: 0; background: currentColor;
              }
              .vstdavis-console {
                height: 520px; overflow: auto; margin: 0;
                background: #fbfbfb; color: #1f1f1f;
                border: 1px solid #d0d7de; border-radius: 4px; padding: 8px 12px;
                font-family: Consolas, 'Lucida Console', Menlo, Monaco, 'Courier New', monospace;
                font-size: 12.5px; line-height: 1.45;
                white-space: pre-wrap; word-break: break-word; overflow-wrap: anywhere;
              }
              .vstdavis-console.nowrap { white-space: pre; word-break: normal; overflow-wrap: normal; }
              .vstdavis-console:focus { outline: 2px solid #2fa4e7; outline-offset: 1px; }
              .vstdavis-console .cl { min-height: 1.45em; }
              .cl-cmd { color: #0451a5; }
              .cl-out { color: #1f1f1f; }
              .cl-message { color: #a3420b; }
              .cl-warning { color: #8a5a00; }
              .cl-error { color: #c62828; font-weight: 600; background: #fdecea; }
              .cl-success { color: #1a7f37; }
              .cl-click { color: #1a7f37; font-weight: 600; }
              .cl-nav { color: #6f42c1; }
              .cl-event { color: #57606a; }
              .cl-info { color: #6e7781; font-style: italic; }
              .vstdavis-console.filter-actions .cl:not(.cl-click):not(.cl-nav):not(.cl-event):not(.cl-success):not(.cl-error) { display: none; }
              .vstdavis-console.filter-commands .cl:not(.cl-cmd):not(.cl-click) { display: none; }
              .vstdavis-console.filter-issues .cl:not(.cl-warning):not(.cl-error) { display: none; }
            ")),
          tags$script(HTML("
              (function() {
                var MAX_LINES = 20000;
                function box() { return document.getElementById('vstdavis-console'); }
                function autoScrollOn() {
                  var el = document.querySelector('.vstdavis-console-autoscroll');
                  return !el || el.checked;
                }
                function nearBottom(el) {
                  return el.clientHeight === 0 || el.scrollHeight - el.scrollTop - el.clientHeight < 40;
                }
                function scrollToEnd() {
                  var el = box();
                  if (el && autoScrollOn()) { el.scrollTop = el.scrollHeight; }
                }
                function updateCount() {
                  var el = box();
                  var counter = document.querySelector('.vstdavis-console-count');
                  if (el && counter) { counter.textContent = el.childElementCount.toLocaleString() + ' lines'; }
                }
                function append(msg) {
                  var el = box();
                  if (!el || !msg || !msg.entries) { return; }
                  var follow = nearBottom(el);
                  var frag = document.createDocumentFragment();
                  for (var i = 0; i < msg.entries.length; i++) {
                    var entry = msg.entries[i];
                    var line = document.createElement('div');
                    line.className = 'cl cl-' + (entry.t || 'out');
                    line.textContent = entry.x;
                    frag.appendChild(line);
                  }
                  el.appendChild(frag);
                  var extra = el.childElementCount - MAX_LINES;
                  while (extra-- > 0) { el.removeChild(el.firstChild); }
                  updateCount();
                  if (follow) { scrollToEnd(); }
                }
                function register() { Shiny.addCustomMessageHandler('vstdavis_console_append', append); }
                if (window.Shiny && Shiny.addCustomMessageHandler) { register(); }
                else { $(document).one('shiny:connected', register); }
          
                $(document).on('change', '.vstdavis-console-autoscroll', scrollToEnd);
                $(document).on('change', '.vstdavis-console-wrap', function() {
                  $('#vstdavis-console').toggleClass('nowrap', !this.checked);
                });
                $(document).on('change', '.vstdavis-console-filter', function() {
                  var el = $('#vstdavis-console');
                  el.removeClass('filter-actions filter-commands filter-issues');
                  if (this.value !== 'all') { el.addClass('filter-' + this.value); }
                  scrollToEnd();
                });
                $(document).on('click', '.vstdavis-console-clear', function() {
                  var el = box();
                  if (el) { el.innerHTML = ''; updateCount(); }
                });
                $(document).on('shown.bs.tab', scrollToEnd);
              })();
            ")),
          fluidRow(
              box(width = 4,
                  h4("Current Run"),
                  shiny::tags$b("Section"),
                  verbatimTextOutput("run_log_current_section"),
                  shiny::tags$b("Action"),
                  verbatimTextOutput("run_log_current_action"),
                  shiny::tags$b("Status"),
                  verbatimTextOutput("run_log_current_status"),
                  shiny::tags$b("Started"),
                  verbatimTextOutput("run_log_current_started"),
                  shiny::tags$b("Finished"),
                  verbatimTextOutput("run_log_current_finished")
              ),
              box(width = 8,
                  h4("Progress"),
                  uiOutput("run_log_progress_ui"),
                  shiny::tags$div(class = "vst-cancel-row",
                    shinyjs::disabled(shinyWidgets::actionBttn("cancel_job", "Cancel running analysis", style = "bordered", color = "danger", icon = icon("stop"), size = "sm")),
                    shiny::tags$span(class = "help-block", "Analyses run in a background R session. This stops the one that is running; results from earlier runs stay on the pages.")
                  ),
                  shiny::tags$b("Running status"),
                  verbatimTextOutput("run_log_current_detail"),
                  shiny::tags$b("Latest selected parameters"),
                  verbatimTextOutput("run_log_latest_params")
              )
            ),
          fluidRow(
              box(width = 12,
                  h4("Live Console"),
                  tags$p(
                    class = "vstdavis-console-note",
                    "Everything this session does, as it happens: menu and sub-tab changes, button clicks with the selected parameters, the R commands each analysis runs, and the output, messages, warnings and errors shown in the R/RStudio console. The full log is included as CONSOLE_LOG.txt, and the run history as Run Log/run-log.csv, in the Bulk Download ZIP."
                  ),
                  tags$div(
                    class = "vstdavis-console-toolbar",
                    tags$label(tags$input(type = "checkbox", class = "vstdavis-console-autoscroll", checked = NA), "Auto-scroll"),
                    tags$label(tags$input(type = "checkbox", class = "vstdavis-console-wrap", checked = NA), "Wrap long lines"),
                    tags$select(
                      class = "form-control input-sm vstdavis-console-filter",
                      `aria-label` = "Show lines",
                      tags$option(value = "all", "Show everything"),
                      tags$option(value = "actions", "Clicks, navigation and status"),
                      tags$option(value = "commands", "Commands only"),
                      tags$option(value = "issues", "Warnings and errors")
                    ),
                    tags$button(
                      type = "button",
                      class = "btn btn-default btn-sm vstdavis-console-clear",
                      title = "Clears the screen only; the downloaded log keeps every line.",
                      icon("eraser"), "Clear screen"
                    ),
                    downloadButton("run_console_download", "Download log (.txt)", class = "btn-sm"),
                    tags$span(class = "vstdavis-console-count", "0 lines")
                  ),
                  tags$div(
                    class = "vstdavis-console-legend",
                    tags$span(class = "cl-cmd", "Command"),
                    tags$span(class = "cl-out", "Output"),
                    tags$span(class = "cl-message", "Message"),
                    tags$span(class = "cl-warning", "Warning"),
                    tags$span(class = "cl-error", style = "background: none;", "Error"),
                    tags$span(class = "cl-click", "Button click"),
                    tags$span(class = "cl-nav", "Navigation"),
                    tags$span(class = "cl-event", "Run status")
                  ),
                  tags$div(id = "vstdavis-console", class = "vstdavis-console", role = "log", tabindex = "0")
              )
            ),
          fluidRow(
              box(width = 12,
                  h4("Run History"),
                  downloadBttn("download_run_log", "Download run-log.csv"),
                  withSpinner(dataTableOutput("run_log_table"))
              )
            ),
          fluidRow(
              box(width = 6,
                  h4("Selected Run Parameters"),
                  verbatimTextOutput("run_log_selected_params")
              ),
              box(width = 6,
                  h4("Selected Run Messages"),
                  verbatimTextOutput("run_log_selected_message")
              )
            )
        ))
      ),

      tabItem(
        tabName = "bulk_download",
        vst_page_header("bulk_download"),
        # same layout as the Bulk Downloads page of XeniumFlow and TetonFlow:
        # settings and Prepare on the left, progress on the right, then the
        # included sections, the processed Seurat object and the inventory
        fluidRow(
          box(id = "bulk_settings_box", width = 4, title = "Bulk Results Download", status = "primary", solidHeader = TRUE,
              selectInput("bulk_image_format", label = "Image format",
                          choices = c("JPG" = ".jpg", "PNG" = ".png", "TIFF" = ".tiff", "PDF" = ".pdf", "SVG" = ".svg", "BMP" = ".bmp", "EPS" = ".eps", "PS" = ".ps"),
                          selected = ".jpg"),
              numericInput("bulk_image_dpi", label = "Image resolution (dpi)", value = 300, min = 72, max = 600, step = 50),
              helpText("Each figure keeps the width and height it is shown with, or more when its content needs the room. Raster formats (JPG, PNG, TIFF, BMP) use the selected dpi; PDF, SVG, EPS and PS are vector. Tables are written as CSV."),
              checkboxInput("bulk_all_variants", "Also include every plot variant", value = TRUE),
              helpText("An 'All plot variants' folder in these pages' folders: UMAP / t-SNE and spatial plots with and without labels (Clustering and UMAP, Cell Annotation), every plot type of Gene Plots and Condition Comparison, and every Visualization style of GO Enrichment, Pathway Analysis and GSEA. Subclustering pages too. Untick it for a smaller, faster ZIP."),
              shinyWidgets::actionBttn("prepare_bulk", "Download completed results ZIP", style = "unite", color = "primary", icon = icon("download"), block = TRUE),
              # the prepare buttons are greyed from the click until the file is
              # ready (the server enables them again), so that a second click
              # does not start the build again
              shiny::tags$script(shiny::HTML("$(document).on('click', '#prepare_bulk, #prepare_object, #prepare_percell', function () { var b = this; setTimeout(function () { b.disabled = true; $(b).addClass('disabled'); }, 0); });")),
              shinyjs::hidden(shiny::tags$div(id = "download_bulk_wrap", style = "margin-top: 8px;",
                shinyWidgets::downloadBttn("download_bulk_results", "Download the ZIP again", style = "unite", color = "success", size = "sm", block = TRUE)))
          ),
          box(id = "bulk_progress_box", width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
              shiny::tags$div(class = "progress vst-bulk-track",
                shiny::tags$div(id = "vst_bulk_bar", class = "progress-bar progress-bar-info", role = "progressbar",
                                `aria-valuenow` = "0", `aria-valuemin` = "0", `aria-valuemax` = "100",
                                style = "width: 0%; min-width: 3em;", "0%")),
              shiny::tags$b("Status"),
              shiny::tags$pre(id = "vst_bulk_status", class = "vst-bulk-status", "Idle\nNo bulk download has started."),
              shiny::tags$b("Available completed outputs"),
              verbatimTextOutput("bulk_download_summary"),
              shiny::tags$p(class = "help-block",
                "The ZIP holds a folder per page, named as in the menu, with every completed figure and table; EXPORT_LOG.txt (every file written and every output that could not be written, with the reason), RUN_REPORT.txt (the settings each step ran with), CONSOLE_LOG.txt (the Run Log live console), Run Log/run-log.csv and Session Info/session-info.txt.")
          )
        ),
        fluidRow(
          box(id = "bulk_sections_box", width = 12, title = "Included Analysis Sections", status = "success", solidHeader = TRUE, collapsible = TRUE,
              shinyWidgets::actionBttn("refresh_bulk_download_table", "Refresh table", style = "unite", color = "primary", icon = icon("refresh"), size = "sm"),
              br(),
              br(),
              withSpinner(dataTableOutput("bulk_download_table"))
          )
        ),
        fluidRow(
          box(id = "bulk_object_box", width = 4, title = "Processed Seurat object", status = "primary", solidHeader = TRUE,
              selectInput("bulk_object_stage", label = "Analysis step", choices = c("No completed step yet" = "")),
              helpText("Prepare the object first; the download starts automatically when it is written. It keeps the file name VisiumFlow recognises, so it can be loaded again later with Data Upload > Previously generated VisiumFlow Seurat object."),
              shinyWidgets::actionBttn("prepare_object", "Prepare and download .rds object", style = "unite", color = "primary", icon = icon("box-archive"), block = TRUE),
              shinyjs::hidden(shiny::tags$div(id = "download_object_wrap", style = "margin-top: 8px;",
                shinyWidgets::downloadBttn("download_bulk_object", "Download the object again", style = "unite", color = "success", size = "sm", block = TRUE)))
          ),
          box(id = "bulk_percell_box", width = 4, title = "Per-cell data", status = "primary", solidHeader = TRUE,
              helpText("For Python (scanpy, squidpy) and other tools, from the analysis step selected on the left: AnnData with counts, normalized data, metadata, UMAP / PCA and spatial coordinates; 10x matrices; a spot / cell table with metadata and embeddings. The files are zipped and the download starts automatically."),
              checkboxGroupInput("percell_formats", NULL, c("AnnData (.h5ad)" = "h5ad", "10x matrices (.mtx.gz)" = "10x",
                                                            "Cell table (.csv)" = "table"), selected = c("h5ad", "table")),
              shinyWidgets::actionBttn("prepare_percell", "Prepare and download per-cell data", style = "unite", color = "primary", icon = icon("table-cells"), block = TRUE),
              shinyjs::hidden(shiny::tags$div(id = "download_percell_wrap", style = "margin-top: 8px;",
                shinyWidgets::downloadBttn("download_percell", "Download per-cell data again", style = "unite", color = "success", size = "sm", block = TRUE)))
          ),
          box(id = "bulk_inventory_box", width = 4, title = "Export inventory", status = "primary", solidHeader = TRUE, collapsible = TRUE, collapsed = TRUE,
              helpText("Every figure and table each completed page adds to the ZIP."),
              verbatimTextOutput("export_inventory")
          )
        )
      ),
      tabItem(
        tabName = "manual",
        vst_page_header("manual"),
        # page by page guide with the two Visium HD reference runs (scripts/vst_manual.R)
        vst_manual_ui()
      ),

      tabItem(
        tabName = "session_info",
        vst_page_header("session_info"),
        davis_session_value_boxes_ui(),
        fluidRow(
          box(width = 12, title = "R session", status = "primary", solidHeader = TRUE,
          downloadBttn("download_sess", "Download session-info.txt"),
          br(),
          withSpinner(verbatimTextOutput("sess"))
          )
        )
      ),

      tabItem(
        tabName = "about",
        vst_page_header("about"),
        fluidRow(
          box(
            width = 12, title = "About VisiumFlow", status = "primary", solidHeader = TRUE,
            shiny::tags$p(shiny::tags$b("VisiumFlow"), " is a pure-R Shiny application for end-to-end analysis of 10x Genomics Visium and Visium HD data, built on Seurat and Bioconductor."),
            shiny::tags$p(shiny::tags$b("Workflow:"), " upload Space Ranger outputs, run spatial QC and filtering, normalization (SCTransform, LogNormalize or SpaNorm) with optional Harmony/CCA/RPCA integration, clustering (with sketching for large Visium HD data), marker identification and cell type prediction, then spatial analyses (spatially variable genes, spatial domains, deconvolution, niches, region and boundary comparisons, differential spatial patterns, copy-number inference, pathway/TF activity and spatial gradients) and advanced analyses (GO, pathways, GSEA, cell-cell communication, trajectory, co-expression and TF networks)."),
            shiny::tags$p(shiny::tags$b("Outputs:"), " every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS and every table as CSV, individually or together in the Bulk Downloads ZIP, which also includes the run report, the session information and the full run log; the processed object and per-cell data (AnnData, 10x, cell table) are downloaded from Bulk Downloads."),
            shiny::tags$p(shiny::tags$b("What is new in VisiumFlow:"), " a sidebar dashboard layout with a Home page; the Spatial Analysis menu (nine new analyses); spatially aware QC, SpaNorm normalization and sketch-based clustering for large Visium HD datasets. VisiumFlow is dedicated to 10x Genomics Visium and Visium HD data."),
            shiny::tags$p(shiny::tags$b("Data and method provenance:")),
            shiny::tags$ul(
              shiny::tags$li(shiny::tags$a(href = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230207", target = "_blank", rel = "noopener noreferrer", "Public multi-sample Visium example: GEO GSE230207")),
              shiny::tags$li(shiny::tags$a(href = "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe-v4", target = "_blank", rel = "noopener noreferrer", "Visium HD example (bins and segmented cells): 10x Genomics human kidney FFPE dataset")),
              shiny::tags$li(shiny::tags$a(href = "https://satijalab.org/seurat/articles/spatial_vignette", target = "_blank", rel = "noopener noreferrer", "Seurat sequencing-based spatial analysis vignette")),
              shiny::tags$li(shiny::tags$a(href = "https://satijalab.org/seurat/articles/visiumhd_analysis_vignette", target = "_blank", rel = "noopener noreferrer", "Seurat Visium HD analysis vignette")),
              shiny::tags$li(shiny::tags$a(href = "https://www.10xgenomics.com/support/software/space-ranger/latest", target = "_blank", rel = "noopener noreferrer", "10x Genomics Space Ranger output documentation"))),
            shiny::tags$p(shiny::tags$b("Session policy:"), " a session closes after 24 hours without mouse, keyboard, touch, scroll or click activity. The visitor counter increments once for every new Shiny session (not unique people) and persists across app restarts; no third-party analytics are used."),
            shiny::tags$p(shiny::tags$b("Developers:"), " Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of ", shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", rel = "noopener noreferrer", "Gudalab-Rtools", .noWS = "after"), "."),
            shiny::tags$p(shiny::tags$b("Previous version (VST-DAVis):"), " Jagadesan S, Guda C. VST-DAVis: An R shiny Application and web-browser for Spatial Transcriptomics Data Analysis and Visualization. Bioinformatics Advances 6(1), 2026; vbag007. ",
                          shiny::tags$a(href = "https://doi.org/10.1093/bioadv/vbag007", target = "_blank", "doi:10.1093/bioadv/vbag007"),
                          ". Web app: ",
                          shiny::tags$a(href = "https://www.gudalab-rtools.net/VST-DAVis", target = "_blank", "https://www.gudalab-rtools.net/VST-DAVis"),
                          "; GitHub: ",
                          shiny::tags$a(href = "https://github.com/GudaLab/VST-DAVis", target = "_blank", "https://github.com/GudaLab/VST-DAVis"), ".")
          )
        )
      )      )
    )
  )
))
