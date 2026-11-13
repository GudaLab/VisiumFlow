# ## Check packages and install ##
if (!exists("vstdavis_valid_paths", mode = "function", inherits = TRUE)) {
  vstdavis_valid_paths <- function(x) {
    if (is.null(x) || !length(x)) {
      return(character())
    }
    x <- as.character(x)
    x[!is.na(x) & nzchar(x)]
  }
}

if (!exists("vstdavis_normalize_dir", mode = "function", inherits = TRUE)) {
  vstdavis_normalize_dir <- function(path) {
    path <- vstdavis_valid_paths(path)
    if (!length(path)) {
      return(character())
    }
    normalized <- tryCatch(
      suppressWarnings(normalizePath(path[[1]], winslash = "/", mustWork = FALSE)),
      error = function(e) path[[1]]
    )
    vstdavis_valid_paths(normalized)
  }
}

if (!exists("vstdavis_has_scripts_dir", mode = "function", inherits = TRUE)) {
  vstdavis_has_scripts_dir <- function(path) {
    path <- vstdavis_valid_paths(path)
    if (!length(path)) {
      return(FALSE)
    }
    isTRUE(dir.exists(file.path(path[[1]], "scripts")))
  }
}

if (!exists("vstdavis_find_app_dir", mode = "function", inherits = TRUE)) {
  vstdavis_find_app_dir <- function() {
    frame_paths <- unlist(lapply(sys.frames(), function(frame) {
      vstdavis_valid_paths(frame$ofile)
    }), use.names = FALSE)

    app_paths <- frame_paths[grepl("server\\.R$|global\\.R$", frame_paths, ignore.case = TRUE)]
    candidate_dirs <- vstdavis_valid_paths(dirname(app_paths))
    current_root <- tryCatch(getwd(), error = function(e) character())
    candidate_dirs <- unique(c(candidate_dirs, vstdavis_valid_paths(current_root), "."))

    for (candidate in candidate_dirs) {
      normalized <- vstdavis_normalize_dir(candidate)
      if (length(normalized) && vstdavis_has_scripts_dir(normalized)) {
        return(normalized[[1]])
      }
    }

    fallback <- vstdavis_normalize_dir(vstdavis_valid_paths(current_root))
    if (length(fallback)) fallback[[1]] else "."
  }
}

vstdavis_app_dir <- vstdavis_find_app_dir()

if (!exists("vstdavis_app_file", mode = "function", inherits = TRUE)) {
  vstdavis_app_file <- function(...) {
    root <- vstdavis_valid_paths(vstdavis_app_dir)
    if (!length(root) || !vstdavis_has_scripts_dir(root)) {
      root <- vstdavis_valid_paths(vstdavis_find_app_dir())
    }
    if (!length(root)) {
      root <- "."
    }
    normalizePath(file.path(root, ...), winslash = "/", mustWork = FALSE)
  }
}

if (!exists("vstdavis_safe_getwd", mode = "function", inherits = TRUE)) {
  vstdavis_safe_getwd <- function() {
    current <- tryCatch(getwd(), error = function(e) character())
    current <- vstdavis_valid_paths(current)
    if (length(current) && isTRUE(dir.exists(current[[1]]))) {
      return(normalizePath(current[[1]], winslash = "/", mustWork = TRUE))
    }

    root <- vstdavis_valid_paths(vstdavis_app_dir)
    if (length(root) && isTRUE(dir.exists(root[[1]]))) {
      return(root[[1]])
    }

    tempdir()
  }
}

if (!exists("vstdavis_restore_wd", mode = "function", inherits = TRUE)) {
  vstdavis_restore_wd <- function(path) {
    path <- vstdavis_valid_paths(path)
    if (length(path) && isTRUE(dir.exists(path[[1]]))) {
      tryCatch(setwd(path[[1]]), error = function(e) NULL)
    }
    invisible(NULL)
  }
}

if (!exists("source_app_script", mode = "function", inherits = TRUE)) {
  source_app_script <- function(script_path, local = parent.frame()) {
    resolved_path <- if (grepl("^[A-Za-z]:|^/", script_path)) script_path else vstdavis_app_file(script_path)
    if (!file.exists(resolved_path)) {
      stop("Required script file not found: ", resolved_path)
    }
    # Echoes the command in the Run Log live console (scripts/run_console_log.R).
    if (exists("vstdavis_source", mode = "function", inherits = TRUE)) {
      vstdavis_source(resolved_path, local = local, display = script_path)
    } else {
      source(resolved_path, local = local)
    }
  }
}
# options(repos = c(CRAN = "https://cloud.r-project.org"))
# 
# if (.Platform$OS.type == "windows") {
#   r_minor <- strsplit(R.version$minor, "\\.")[[1]][1]
#   user_lib <- file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", paste(R.version$major, r_minor, sep = "."))
#   if (!dir.exists(user_lib)) {
#     dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
#   }
#   .libPaths(c(user_lib, .libPaths()))
# }
# 
# is_missing_pkg <- function(pkg) {
#   !requireNamespace(pkg, quietly = TRUE)
# }
# 
# install_cran_if_missing <- function(pkg, ..., repos = getOption("repos")) {
#   if (is_missing_pkg(pkg)) {
#     install.packages(pkg, repos = repos, dependencies = TRUE, ...)
#   }
# }
# 
# install_bioc_if_missing <- function(pkg, ...) {
#   install_cran_if_missing("BiocManager")
#   if (is_missing_pkg(pkg)) {
#     BiocManager::install(pkg, ask = FALSE, update = FALSE, ...)
#   }
# }
# 
# install_github_if_missing <- function(pkg, repo, ...) {
#   install_cran_if_missing("remotes")
#   if (is_missing_pkg(pkg)) {
#     remotes::install_github(repo, upgrade = "never", dependencies = TRUE, ...)
#   }
# }
# 
# cran_pkgs <- c(
#   "shiny", "DT", "shinythemes", "shinyjs", "shinyFiles", "shinyWidgets",
#   "shinycssloaders", "ggplot2", "devtools", "ggplotify", "data.table",
#   "ggpubr", "shinydashboard", "dplyr", "tibble", "pheatmap", "HGNChelper", "openai",
#   "metap", "ggrepel", "R.utils", "circlize", "hdf5r", "ggupset",
#   "gridExtra", "ggalluvial", "NMF", "filelock", "ggraph", "igraph",
#   "cowplot", "pdftools", "xgboost", "Seurat", "arrow", "msigdbr",
#   "SeuratObject", "openxlsx", "WGCNA", "patchwork"
# )
# 
# bioc_pkgs <- c(
#   "sctransform", "celldex", "SingleR", "scRNAseq", "GenomicRanges",
#   "glmGamPoi", "scran", "EnhancedVolcano", "ComplexHeatmap",
#   "clusterProfiler", "org.Hs.eg.db", "org.Mm.eg.db", "org.Mmu.eg.db",
#   "org.Rn.eg.db", "org.Ss.eg.db", "ReactomePA", "fgsea", "enrichplot",
#   "multtest", "JASPAR2020", "JASPAR2024", "EnsDb.Hsapiens.v86",
#   "EnsDb.Mmusculus.v79", "BSgenome.Hsapiens.UCSC.hg38",
#   "BSgenome.Mmusculus.UCSC.mm10"
# )
# 
# for (pkg in cran_pkgs) {
#   install_cran_if_missing(pkg)
# }
# 
# if (is_missing_pkg("msigdf")) {
#   install.packages(
#     "msigdf",
#     repos = c(getOption("repos"), igordot = "https://igordot.r-universe.dev")
#   )
# }
# 
# for (pkg in bioc_pkgs) {
#   install_bioc_if_missing(pkg)
# }
# 
# github_pkgs <- list(
#   GPTCelltype = "Winnie09/GPTCelltype",
#   presto = "immunogenomics/presto",
#   monocle3 = "cole-trapnell-lab/monocle3",
#   SeuratWrappers = "satijalab/seurat-wrappers",
#   SeuratDisk = "mojaveazure/seurat-disk",
#   CellChat = "jinworks/CellChat",
#   genesorteR = "mahmoudibrahim/genesorteR",
#   hdWGCNA = "smorabit/hdWGCNA"
# )
# 
# for (pkg in names(github_pkgs)) {
#   install_github_if_missing(pkg, github_pkgs[[pkg]])
# }
# 
# runtime_attach_pkgs <- c(
#   "shiny", "DT", "shinythemes", "shinyjs", "shinyFiles", "shinyWidgets",
#   "shinycssloaders", "shinydashboard", "ggplot2", "patchwork", "dplyr",
#   "data.table", "reshape2", "Seurat", "SeuratObject", "filelock",
#   "SingleR", "celldex", "HGNChelper", "GPTCelltype", "EnhancedVolcano", "clusterProfiler",
#   "ReactomePA", "fgsea", "enrichplot", "ComplexHeatmap", "hdWGCNA",
#   "WGCNA", "CellChat", "NMF", "monocle3", "SeuratWrappers", "SeuratDisk",
#   "msigdbr", "ggraph", "igraph", "cowplot", "gridExtra", "ggrepel", "ggalluvial",
#   "circlize", "R.utils", "openxlsx", "arrow"
# )
# 
# for (pkg in runtime_attach_pkgs) {
#   suppressPackageStartupMessages(require(pkg, character.only = TRUE, quietly = TRUE))
# }
## Check packages and install ##
# Every package VisiumFlow needs is checked before the app starts and missing
# ones are installed automatically (scripts/davis_packages.R, the same check in
# all six SpatioProfiler apps): CRAN with install.packages(), Bioconductor with
# BiocManager::install(ask = FALSE, update = FALSE) and GitHub with
# remotes::install_github(upgrade = "never"). Only missing packages are
# installed, so a set-up computer starts at once, in RStudio or with
# Rscript -e "shiny::runApp()" on Linux.
#   core      the app stops with a clear message if one cannot be installed
#   optional  one page or method each (TF networks, hdWGCNA, CellChat, Monocle 3,
#             spatial methods); a failed install only disables that method
# DAVIS_SKIP_DEPCHECK=1 skips the check (e.g. a server with a read-only
# library); VSTDAVIS_SKIP_OPTIONAL_INSTALL=true installs core packages only.
# Background R sessions (VSTDAVIS_WORKER=true) never install.
source(vstdavis_app_file("scripts", "davis_packages.R"), local = globalenv())
if (identical(tolower(Sys.getenv("VSTDAVIS_SKIP_OPTIONAL_INSTALL")), "true"))
  Sys.setenv(DAVIS_SKIP_OPTIONAL_INSTALL = "1")
VST_PACKAGES_CORE <- c(
  shiny = "CRAN", DT = "CRAN", shinythemes = "CRAN", shinyjs = "CRAN", shinyWidgets = "CRAN",
  shinycssloaders = "CRAN", ggplot2 = "CRAN", ggplotify = "CRAN", data.table = "CRAN",
  shinydashboard = "CRAN", dplyr = "CRAN", tibble = "CRAN", pheatmap = "CRAN", HGNChelper = "CRAN",
  openai = "CRAN", metap = "CRAN", ggrepel = "CRAN", R.utils = "CRAN", circlize = "CRAN", hdf5r = "CRAN",
  gridExtra = "CRAN", ggalluvial = "CRAN", NMF = "CRAN", filelock = "CRAN", ggraph = "CRAN",
  igraph = "CRAN", cowplot = "CRAN", pdftools = "CRAN", Seurat = "CRAN", arrow = "CRAN",
  msigdbr = "CRAN", SeuratObject = "CRAN", openxlsx = "CRAN", patchwork = "CRAN", harmony = "CRAN",
  reshape2 = "CRAN", callr = "CRAN", processx = "CRAN", later = "CRAN", FNN = "CRAN",
  sctransform = "Bioc", celldex = "Bioc", SingleR = "Bioc", GenomicRanges = "Bioc",
  glmGamPoi = "Bioc", scran = "Bioc", ComplexHeatmap = "Bioc", clusterProfiler = "Bioc",
  org.Hs.eg.db = "Bioc", org.Mm.eg.db = "Bioc", ReactomePA = "Bioc", fgsea = "Bioc",
  enrichplot = "Bioc", multtest = "Bioc", edgeR = "Bioc", limma = "Bioc")
VST_PACKAGES_OPTIONAL <- c(
  WGCNA = "CRAN", plotly = "CRAN", RANN = "CRAN", leidenbase = "CRAN", irlba = "CRAN",
  org.Mmu.eg.db = "Bioc", org.Rn.eg.db = "Bioc", org.Ss.eg.db = "Bioc", JASPAR2020 = "Bioc",
  JASPAR2024 = "Bioc", EnsDb.Hsapiens.v86 = "Bioc", EnsDb.Mmusculus.v79 = "Bioc",
  BSgenome.Hsapiens.UCSC.hg38 = "Bioc", BSgenome.Mmusculus.UCSC.mm10 = "Bioc",
  SpatialExperiment = "Bioc", SingleCellExperiment = "Bioc", scDblFinder = "Bioc", MAST = "Bioc",
  spacexr = "Bioc", Banksy = "Bioc", BayesSpace = "Bioc", nnSVG = "Bioc", DESpace = "Bioc",
  SpotSweeper = "Bioc", SpaNorm = "Bioc", DelayedArray = "Bioc", decoupleR = "Bioc",
  OmnipathR = "Bioc", progeny = "Bioc", dorothea = "Bioc", UCell = "Bioc",
  GPTCelltype = "github:Winnie09/GPTCelltype", presto = "github:immunogenomics/presto",
  monocle3 = "github:cole-trapnell-lab/monocle3", SeuratWrappers = "github:satijalab/seurat-wrappers",
  CellChat = "github:jinworks/CellChat", genesorteR = "github:mahmoudibrahim/genesorteR",
  hdWGCNA = "github:smorabit/hdWGCNA", SPARK = "github:xzhoulab/SPARK", fastCNV = "github:must-bioinfo/fastCNV")
davis_check_packages("VisiumFlow", VST_PACKAGES_CORE, VST_PACKAGES_OPTIONAL, skip_var = "VSTDAVIS_WORKER")

# Attach the packages the analysis scripts call without pkg:: (as before; the
# spatial methods and other optional packages are called as pkg::fun()).
VST_ATTACH <- c(
  "shiny", "DT", "shinythemes", "shinyjs", "shinyWidgets", "shinycssloaders", "ggplot2", "ggplotify",
  "data.table", "shinydashboard", "dplyr", "tibble", "pheatmap", "HGNChelper", "openai", "metap",
  "ggrepel", "R.utils", "circlize", "hdf5r", "gridExtra", "ggalluvial", "NMF", "filelock", "ggraph",
  "igraph", "cowplot", "pdftools", "Seurat", "arrow", "msigdbr", "SeuratObject", "openxlsx", "WGCNA",
  "patchwork", "harmony", "reshape2", "sctransform", "celldex", "SingleR", "GenomicRanges", "glmGamPoi",
  "scran", "ComplexHeatmap", "clusterProfiler", "org.Hs.eg.db", "org.Mm.eg.db", "org.Mmu.eg.db",
  "org.Rn.eg.db", "org.Ss.eg.db", "ReactomePA", "fgsea", "enrichplot", "multtest", "JASPAR2020",
  "JASPAR2024", "EnsDb.Hsapiens.v86", "EnsDb.Mmusculus.v79", "BSgenome.Hsapiens.UCSC.hg38",
  "BSgenome.Mmusculus.UCSC.mm10", "GPTCelltype", "presto", "monocle3", "SeuratWrappers", "CellChat",
  "genesorteR", "hdWGCNA")
for (pkg in VST_ATTACH)
  if (requireNamespace(pkg, quietly = TRUE))
    suppressWarnings(suppressPackageStartupMessages(require(pkg, character.only = TRUE, quietly = TRUE)))
rm(pkg)

# Theme, colours, enrichment plots and volcano shared by the six SpatioProfiler apps.
source(vstdavis_app_file("scripts", "davis_common.R"), local = globalenv())
source(vstdavis_app_file("scripts", "davis_methods.R"), local = globalenv())
source(vstdavis_app_file("scripts", "vst_enrichment_views.R"), local = globalenv())
# every plot variant for Bulk Downloads (scripts/vst_bulk_variants.R)
source(vstdavis_app_file("scripts", "vst_bulk_variants.R"), local = globalenv())
# Seurat objects of finished steps wait on disk (scripts/result_store.R)
source(vstdavis_app_file("scripts", "result_store.R"), local = globalenv())
# Manual page (scripts/vst_manual.R) with the values of the two reference runs
source(vstdavis_app_file("scripts", "vst_manual_runs.R"), local = globalenv())
source(vstdavis_app_file("scripts", "vst_manual.R"), local = globalenv())
ggplot2::theme_set(davis_theme())

# =============================================================================
# Sidebar layout (ScMDAVis-style dashboard)
# -----------------------------------------------------------------------------
# SINGLE SOURCE OF TRUTH for the sidebar pages. ui.R builds the menu from this
# table, server.R uses it to keep the older tab-based navigation working
# (Next buttons, step unlocking, saved-object restore) and the Run Log uses it
# to name pages. Columns:
#   tab     tabName of the page (tabItem)
#   label   text shown in the sidebar
#   group   sidebar group the page sits under ("" = top level)
#   icon    Font Awesome icon name
#   tabset  id of the tabset the page belonged to before VisiumFlow
#   legacy  title of that old tab (used by updateTabsetPanel/hideTab/showTab)
#   top     old top-level navbar title
# =============================================================================
VST_TAB_MAP <- data.frame(
  rbind(
    c("home",          "Home",                                 "",                                    "house",            "menu_tabs",                      "VisiumFlow",                       "VisiumFlow"),
    c("m_stats",       "Data Upload",                "Visium Analysis", "upload",           "multiple_tabsets",               "Stats",                           "Single or Multiple Samples Analysis"),
    c("m_qc",          "Quality Control",       "Visium Analysis", "filter",           "multiple_tabsets",               "Sample Groups and QC Filtering",  "Single or Multiple Samples Analysis"),
    c("m_norm",        "Normalization and PCA",       "Visium Analysis", "sliders",          "multiple_tabsets",               "Normalization and PCA Analysis",  "Single or Multiple Samples Analysis"),
    c("m_clust",       "Clustering and UMAP",                           "Visium Analysis", "project-diagram",  "multiple_tabsets",               "Clustering",                      "Single or Multiple Samples Analysis"),
    c("m_marker",      "Markers and DE",               "Visium Analysis", "dna",              "multiple_tabsets",               "Markers Identification",          "Single or Multiple Samples Analysis"),
    c("m_celltype",    "Cell Annotation",                 "Visium Analysis", "tags",             "multiple_tabsets",               "Cell Type Prediction",            "Single or Multiple Samples Analysis"),
    c("m_clusterplots","Gene Plots",                  "Visium Analysis", "chart-bar",        "multiple_tabsets",               "Cluster-Based Plots",             "Single or Multiple Samples Analysis"),
    c("m_condition",   "Condition Comparison",             "Visium Analysis", "balance-scale",    "multiple_tabsets",               "Condition Based Analysis",        "Single or Multiple Samples Analysis"),
    c("s_stats",       "Cell Selection",             "Subclustering",                       "object-group",     "subclustering_multiple_tabsets", "Cell Stats",                      "Subclustering"),
    c("s_norm",        "Normalization and PCA",       "Subclustering",                       "sliders",          "subclustering_multiple_tabsets", "Normalization and PCA Analysis",  "Subclustering"),
    c("s_clust",       "Clustering and UMAP",                           "Subclustering",                       "project-diagram",  "subclustering_multiple_tabsets", "Clustering",                      "Subclustering"),
    c("s_marker",      "Markers and DE",               "Subclustering",                       "dna",              "subclustering_multiple_tabsets", "Markers Identification",          "Subclustering"),
    c("s_celltype",    "Cell Annotation",                 "Subclustering",                       "tags",             "subclustering_multiple_tabsets", "Cell Type Prediction",            "Subclustering"),
    c("s_clusterplots","Gene Plots",                  "Subclustering",                       "chart-bar",        "subclustering_multiple_tabsets", "Cluster-Based Plots",             "Subclustering"),
    c("s_condition",   "Condition Comparison",             "Subclustering",                       "balance-scale",    "subclustering_multiple_tabsets", "Condition Based Analysis",        "Subclustering"),
    c("sp_svg",        "Spatial Statistics",             "Spatial Analysis",                    "wave-square",      "spatial_tabsets",                "Spatially Variable Genes",        "Spatial Analysis"),
    c("sp_domain",     "Spatial Domains",                      "Spatial Analysis",                    "draw-polygon",     "spatial_tabsets",                "Spatial Domains",                 "Spatial Analysis"),
    c("sp_deconv",     "Cell Type Deconvolution",              "Spatial Analysis",                    "chart-pie",        "spatial_tabsets",                "Cell Type Deconvolution",         "Spatial Analysis"),
    c("sp_niche",      "Neighborhoods and Niches",               "Spatial Analysis",                    "circle-nodes",     "spatial_tabsets",                "Niche and Neighborhood",          "Spatial Analysis"),
    c("sp_region",     "Region and Boundary Analysis",         "Spatial Analysis",                    "vector-square",    "spatial_tabsets",                "Region and Boundary Analysis",    "Spatial Analysis"),
    c("sp_dsp",        "Differential Spatial Patterns",        "Spatial Analysis",                    "code-compare",     "spatial_tabsets",                "Differential Spatial Patterns",   "Spatial Analysis"),
    c("sp_cnv",        "Spatial CNV",                          "Spatial Analysis",                    "dna",              "spatial_tabsets",                "Spatial CNV",                     "Spatial Analysis"),
    c("sp_activity",   "Pathway and TF Activity",              "Spatial Analysis",                    "bolt",             "spatial_tabsets",                "Pathway and TF Activity",         "Spatial Analysis"),
    c("sp_gradient",   "Spatial Gradients",                    "Spatial Analysis",                    "ruler-horizontal", "spatial_tabsets",                "Spatial Gradients",               "Spatial Analysis"),
    c("adv_cccn",      "Gene Network",                  "Advanced Analysis",                   "share-nodes",      "menu_tabs",                      "Correlation Network",             "Correlation Network"),
    c("adv_go",        "GO Enrichment",                             "Advanced Analysis",                   "sitemap",          "menu_tabs",                      "GO Terms",                        "GO Terms"),
    c("adv_pathway",   "Pathway Analysis",                     "Advanced Analysis",                   "diagram-project",  "menu_tabs",                      "Pathway Analysis",                "Pathway Analysis"),
    c("adv_gsea",      "GSEA",                        "Advanced Analysis",                   "chart-line",       "menu_tabs",                      "GSEA Analysis",                   "GSEA Analysis"),
    c("adv_cellchat",  "Cell-Cell Communication",              "Advanced Analysis",                   "comments",         "menu_tabs",                      "Cell-Cell Communication",         "Cell-Cell Communication"),
    c("adv_traj",      "Trajectory and Pseudotime Analysis",   "Advanced Analysis",                   "route",            "menu_tabs",                      "Trajectory and Pseudotime Analysis", "Trajectory and Pseudotime Analysis"),
    c("adv_coexp",     "Co-expression Network Analysis",       "Advanced Analysis",                   "circle-nodes",     "Coexpression_tabsets",           "Co-expression Network Analysis",  "Co-expression and TF Analysis"),
    c("adv_tf",        "TF Regulatory Network Analysis",       "Advanced Analysis",                   "project-diagram",  "Coexpression_tabsets",           "Transcription Factor Regulatory Network Analysis", "Co-expression and TF Analysis"),
    c("run_log",       "Run Log",                              "",                                    "terminal",         "menu_tabs",                      "Run Log",                         "Run Log"),
    c("bulk_download", "Bulk Downloads",                       "",                                    "file-archive",     "menu_tabs",                      "Bulk Download",                   "Bulk Download"),
    c("manual",        "Manual",                               "",                                    "book-open",        "menu_tabs",                      "Manual",                          "Manual"),
    c("session_info",  "Session Info",                         "",                                    "circle-info",      "menu_tabs",                      "Session Info",                    "Session Info"),
    c("about",         "About",                                "",                                    "book",             "menu_tabs",                      "About",                           "About")
  ),
  stringsAsFactors = FALSE
)
colnames(VST_TAB_MAP) <- c("tab", "label", "group", "icon", "tabset", "legacy", "top")

# small helper (global.R has no %||% of its own)
vst_or <- function(x, y) if (is.null(x) || !length(x)) y else x

# Input choices shared by the Spatial Analysis pages
vst_sp_source_choices <- c(
  "Output from single or multiple samples" = "multiple_sample",
  "Output from subclustering" = "multiple_sample_subclustering"
)
vst_sp_group_choices <- c(
  "Seurat clusters" = "seurat_clusters",
  "Predicted or own cell type labels" = "predicted",
  "Spatial domains (Spatial Domains page)" = "spatial_domain",
  "Dominant deconvolved cell type (Cell Type Deconvolution page)" = "deconv_first_type",
  "Niches (Niche and Neighborhood page)" = "niche",
  "Regions (Region and Boundary page)" = "region"
)

VST_GROUP_ICONS <- c(
  "Visium Analysis" = "layer-group",
  "Subclustering" = "sitemap",
  "Spatial Analysis" = "map-location-dot",
  "Advanced Analysis" = "flask"
)

# "Group > Page" text for a tabName (used by the Run Log and page headers)
vst_tab_path <- function(tab) {
  tab <- as.character(vst_or(tab, ""))[1]
  i <- match(tab, VST_TAB_MAP$tab)
  if (is.na(i)) return(tab)
  parts <- c(VST_TAB_MAP$group[i], VST_TAB_MAP$label[i])
  paste(parts[nzchar(parts)], collapse = " > ")
}

# tabName for an old tabset title, e.g. ("multiple_tabsets", "Clustering") -> "m_clust"
vst_legacy_tab <- function(tabset, title) {
  title <- as.character(vst_or(title, ""))[1]
  hit <- VST_TAB_MAP$tab[VST_TAB_MAP$tabset == tabset & VST_TAB_MAP$legacy == title]
  if (length(hit)) return(hit[1])
  if (identical(tabset, "menu_tabs")) {
    hit <- VST_TAB_MAP$tab[VST_TAB_MAP$top == title]
    if (length(hit)) return(hit[1])
  }
  NA_character_
}

# Workflow pages that start locked (shown greyed out with a lock in the
# sidebar). server.R unlocks each one when the step before it has finished
# successfully (vst_tab_ready), or directly when a saved object is restored.
# hdWGCNA unlocks after Cell Type Prediction, TF regulatory networks after
# hdWGCNA has found modules. The Spatial Analysis and Advanced Analysis pages
# work on the annotated object: they unlock after Cell Annotation (of all
# cells or of the subclusters) and then run independently of each other.
VST_LOCKED_AT_START <- c(
  "m_qc", "m_norm", "m_clust", "m_marker", "m_celltype", "m_clusterplots", "m_condition",
  "s_stats", "s_norm", "s_clust", "s_marker", "s_celltype", "s_clusterplots", "s_condition",
  "sp_svg", "sp_domain", "sp_deconv", "sp_niche", "sp_region", "sp_dsp", "sp_cnv", "sp_activity", "sp_gradient",
  "adv_cccn", "adv_go", "adv_pathway", "adv_gsea", "adv_cellchat", "adv_traj",
  "adv_coexp", "adv_tf"
)
VST_LOCKED_TITLE <- "Complete the previous step to unlock this page"

# Sidebar menu built from VST_TAB_MAP
vst_sidebar_menu <- function(id = "menu_tabs") {
  items <- list()
  done_groups <- character()
  for (i in seq_len(nrow(VST_TAB_MAP))) {
    row <- VST_TAB_MAP[i, ]
    if (!nzchar(row$group)) {
      items[[length(items) + 1]] <- shinydashboard::menuItem(row$label, tabName = row$tab, icon = shiny::icon(row$icon))
      next
    }
    if (row$group %in% done_groups) next
    done_groups <- c(done_groups, row$group)
    members <- VST_TAB_MAP[VST_TAB_MAP$group == row$group, ]
    subs <- lapply(seq_len(nrow(members)), function(j) {
      it <- shinydashboard::menuSubItem(members$label[j], tabName = members$tab[j], icon = shiny::icon(members$icon[j]))
      # lock icon (visible only while the page is locked)
      it$children[[1]] <- htmltools::tagAppendChild(it$children[[1]], shiny::tags$span(class = "vst-lock-icon", shiny::icon("lock")))
      if (members$tab[j] %in% VST_LOCKED_AT_START) {
        it <- htmltools::tagAppendAttributes(it, class = "vst-menu-locked", title = VST_LOCKED_TITLE)
        it$children[[1]] <- htmltools::tagAppendAttributes(it$children[[1]], `aria-disabled` = "true", tabindex = "-1")
      }
      it
    })
    items[[length(items) + 1]] <- do.call(shinydashboard::menuItem, c(
      list(row$group, icon = shiny::icon(if (row$group %in% names(VST_GROUP_ICONS)) VST_GROUP_ICONS[[row$group]] else "folder"),
           startExpanded = identical(row$group, "Visium Analysis")),
      subs
    ))
  }
  do.call(shinydashboard::sidebarMenu, c(list(id = id), items))
}

# Page title shown at the top of every page
vst_page_header <- function(tab) {
  i <- match(tab, VST_TAB_MAP$tab)
  group <- if (is.na(i)) "" else VST_TAB_MAP$group[i]
  label <- if (is.na(i)) tab else VST_TAB_MAP$label[i]
  icon_name <- if (is.na(i)) "file" else VST_TAB_MAP$icon[i]
  shiny::tags$div(
    class = "vst-page-header",
    shiny::tags$h2(shiny::icon(icon_name), label),
    if (nzchar(group)) shiny::tags$span(class = "vst-page-group", group)
  )
}


source_app_script("scripts/run_console_log.R")
source_app_script("scripts/PrctCellExpringGene.R")
options(shiny.maxRequestSize=3000*1024^2)
options(future.globals.maxSize= 925289600000)

if (.Platform$OS.type == "windows") {
  # For Windows
  cache_path <- file.path(Sys.getenv("LOCALAPPDATA"), "R", "cache", "R", "BiocFileCache")
} else {
  # For Linux/macOS
  cache_path <- file.path(Sys.getenv("HOME"), ".cache", "R", "BiocFileCache")
}

# Create directory if it doesn't exist
if (!dir.exists(cache_path)) {
  dir.create(cache_path, recursive = TRUE, showWarnings = FALSE)
}

# Set BiocFileCache directory environment variable
Sys.setenv("BIOCFILECACHE_DIR" = cache_path)

# Example datasets are no longer downloaded at start-up: each example in the
# input menu is one ZIP in www/example_data/, checked (and, when missing,
# downloaded from https://www.gudalab-rtools.net/VisiumFlow/example_data/)
# when the example is submitted. See scripts/example_data.R.



#views
vstdavis_prepare_runtime_dir <- function() {
  runtime_candidates <- c(
    if (vstdavis_has_scripts_dir(vstdavis_app_dir)) file.path(vstdavis_app_dir, "www", ".runtime") else character(),
    file.path(tempdir(), "VisiumFlow-runtime")
  )

  for (runtime_dir in runtime_candidates) {
    runtime_dir <- vstdavis_valid_paths(runtime_dir)
    if (!length(runtime_dir)) {
      next
    }
    runtime_dir <- runtime_dir[[1]]
    if (!dir.exists(runtime_dir)) {
      dir.create(runtime_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (isTRUE(dir.exists(runtime_dir))) {
      return(runtime_dir)
    }
  }

  tempdir()
}

runtime_dir <- vstdavis_prepare_runtime_dir()
count_file <- file.path(runtime_dir, "view_counter.rds")
lock_file  <- file.path(runtime_dir, "view_counter.lock")

ensure_count_file <- function() {
  count_dir <- dirname(count_file)
  if (!dir.exists(count_dir)) {
    dir.create(count_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!file.exists(count_file)) {
    saveRDS(0L, count_file)
  }
}

ensure_count_file()

read_count <- function() {
  ensure_count_file()
  tryCatch(readRDS(count_file), error = function(e) 0L)
}

increment_count <- function() {
  ensure_count_file()
  lock <- tryCatch(filelock::lock(lock_file, timeout = 5000), error = function(e) NULL)
  if (!is.null(lock)) {
    on.exit(filelock::unlock(lock), add = TRUE)
  }

  n <- read_count()
  n <- suppressWarnings(as.integer(n))
  if (is.na(n)) {
    n <- 0L
  }
  n <- n + 1L
  saveRDS(n, count_file)
  n
}
