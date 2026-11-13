# =============================================================================
# scripts/example_data.R  (VisiumFlow) - built-in example datasets
#
# Every example in the "Choose input format" menu is one ZIP file in the
# example folder www/example_data/:
#
#   GSE230207.zip                            Visium (55 um spots): four tumour
#                                            microenvironment samples (GEO GSE230207)
#   VisiumHD_human_kidney_bins.zip           Visium HD 8 um and 16 um bins
#   VisiumHD_human_kidney_segmentation.zip   Visium HD cell segmentation
#
# The two Visium HD examples are a region of the 10x Genomics public dataset
# "Visium HD Spatial Gene Expression Library, Human Kidney (FFPE)" (Space
# Ranger 4.0.1, CC BY 4.0), cut out with scripts/tools/make_hd_example.py and
# reduced to the files VisiumFlow reads.
#
# When an example is chosen and Submit is clicked:
#   1. the extracted folder www/example_data/<name>/ is used if it is complete;
#   2. otherwise the ZIP in www/example_data/ is extracted, then used;
#   3. otherwise the ZIP is downloaded from the VisiumFlow web server
#      (https://www.gudalab-rtools.net/VisiumFlow/example_data/<zip>), kept in
#      www/example_data/, extracted and used. This happens only once.
# When www/ is not writable (for example on a shared server), the downloaded
# files are kept in the user's R cache folder instead.
#
# Another download location can be set with
#   options(vstdavis.example_url = "https://my.server/VisiumFlow/example_data")
# or the environment variable VSTDAVIS_EXAMPLE_URL.
# =============================================================================

vst_example_default_url <- "https://www.gudalab-rtools.net/VisiumFlow/example_data"

vst_example_base_url <- function() {
  url <- getOption("vstdavis.example_url", "")
  if (!nzchar(url)) url <- Sys.getenv("VSTDAVIS_EXAMPLE_URL", "")
  if (!nzchar(url)) url <- vst_example_default_url
  sub("/+$", "", url)
}

# Source of the two Visium HD examples (shown in the upload summary)
vst_hd_example_info <- list(
  label = "10x Genomics Visium HD Human Kidney FFPE dataset (2 x 2 mm region)",
  source = "https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe-v4",
  license = "CC BY 4.0",
  bins = c(8L, 16L)
)

vst_examples <- list(
  exampledata = list(
    type = "visium",
    folder = "GSE230207",
    zip = "GSE230207.zip",
    size_mb = 140,
    label = "Visium example data GSE230207 with four tumour microenvironment samples",
    samples = c("TME_IME", "TME_IMS", "TME_cold", "TME_hot")
  ),
  exampledata_hd = list(
    type = "hd_bins",
    folder = "VisiumHD_human_kidney_bins",
    zip = "VisiumHD_human_kidney_bins.zip",
    size_mb = 37,
    label = "Visium HD bin example (10x Genomics human kidney FFPE, 8 um and 16 um bins)"
  ),
  exampledata_hd_seg = list(
    type = "hd_seg",
    folder = "VisiumHD_human_kidney_segmentation",
    zip = "VisiumHD_human_kidney_segmentation.zip",
    size_mb = 21,
    label = "Visium HD cell segmentation example (10x Genomics human kidney FFPE)"
  )
)

vst_example_get <- function(key) {
  ex <- vst_examples[[key]]
  if (is.null(ex)) stop("Unknown example dataset: ", key)
  ex$key <- key
  ex
}

# ---- folders ---------------------------------------------------------------

# The example folder of the app (www/example_data)
vst_example_app_root <- function() {
  vstdavis_app_file("www", "example_data")
}

# Fallback folder when www/example_data cannot be written to
vst_example_cache_root <- function() {
  base <- tryCatch(tools::R_user_dir("VSTDAVis2", which = "cache"), error = function(e) file.path(tempdir(), "VSTDAVis2"))
  file.path(base, "example_data")
}

vst_example_writable <- function(dir) {
  if (!dir.exists(dir)) {
    ok <- tryCatch(dir.create(dir, recursive = TRUE, showWarnings = FALSE), error = function(e) FALSE)
    if (!isTRUE(ok) && !dir.exists(dir)) return(FALSE)
  }
  probe <- file.path(dir, paste0(".write_test_", Sys.getpid()))
  ok <- tryCatch(file.create(probe, showWarnings = FALSE), error = function(e) FALSE)
  if (isTRUE(ok)) unlink(probe)
  isTRUE(ok)
}

vst_example_roots <- function() {
  unique(c(vst_example_app_root(), vst_example_cache_root()))
}

# Folder new files are written to: www/example_data, or the cache folder
vst_example_write_root <- function() {
  app_root <- vst_example_app_root()
  if (vst_example_writable(app_root)) return(app_root)
  cache_root <- vst_example_cache_root()
  message("The app folder ", app_root, " is not writable; example data are kept in ", cache_root, ".")
  dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
  cache_root
}

# ---- completeness checks -----------------------------------------------------

vst_example_has_images <- function(dir) {
  length(list.files(file.path(dir, "spatial"), pattern = "\\.(png|jpg|jpeg)$", ignore.case = TRUE)) > 0
}

vst_example_visium_sample_ready <- function(dir) {
  sp <- file.path(dir, "spatial")
  (file.exists(file.path(dir, "filtered_feature_bc_matrix.h5")) || dir.exists(file.path(dir, "filtered_feature_bc_matrix"))) &&
    file.exists(file.path(sp, "scalefactors_json.json")) &&
    any(file.exists(file.path(sp, c("tissue_positions_list.csv", "tissue_positions.csv", "tissue_positions.parquet")))) &&
    vst_example_has_images(dir)
}

vst_hd_example_ready <- function(data_dir, part = c("bins", "segmentation"), bins = vst_hd_example_info$bins) {
  part <- match.arg(part)
  if (!dir.exists(data_dir) || !vst_example_has_images(data_dir)) return(FALSE)
  if (identical(part, "segmentation")) {
    sd <- file.path(data_dir, "segmented_outputs")
    return((file.exists(file.path(sd, "filtered_feature_cell_matrix.h5")) || dir.exists(file.path(sd, "filtered_feature_cell_matrix"))) &&
             file.exists(file.path(sd, "cell_segmentations.geojson")) &&
             file.exists(file.path(sd, "spatial", "scalefactors_json.json")))
  }
  all(vapply(bins, function(b) {
    bd <- file.path(data_dir, "binned_outputs", sprintf("square_%03dum", b))
    (file.exists(file.path(bd, "filtered_feature_bc_matrix.h5")) || dir.exists(file.path(bd, "filtered_feature_bc_matrix"))) &&
      dir.exists(file.path(bd, "spatial"))
  }, logical(1)))
}

vst_example_ready <- function(ex, data_dir) {
  if (!dir.exists(data_dir)) return(FALSE)
  switch(ex$type,
         visium = all(vapply(ex$samples, function(s) vst_example_visium_sample_ready(file.path(data_dir, s)), logical(1))),
         hd_bins = vst_hd_example_ready(data_dir, "bins"),
         hd_seg = vst_hd_example_ready(data_dir, "segmentation"),
         FALSE)
}

# ---- status (shown when the example is chosen in the menu) ------------------

vst_example_status <- function(key) {
  ex <- vst_example_get(key)
  for (root in vst_example_roots()) {
    data_dir <- file.path(root, ex$folder)
    if (vst_example_ready(ex, data_dir)) return(list(state = "ready", path = data_dir, example = ex))
  }
  for (root in vst_example_roots()) {
    zip_path <- file.path(root, ex$zip)
    if (file.exists(zip_path)) return(list(state = "zip", path = zip_path, example = ex))
  }
  list(state = "download", path = paste0(vst_example_base_url(), "/", ex$zip), example = ex)
}

vst_example_status_text <- function(key) {
  st <- tryCatch(vst_example_status(key), error = function(e) NULL)
  if (is.null(st)) return("")
  ex <- st$example
  switch(st$state,
         ready = "The example files are on this computer; the analysis starts as soon as you click Submit.",
         zip = paste0("The example ZIP (", ex$zip, ") is in the example folder; it is extracted when you click Submit, then the analysis starts."),
         download = paste0("The example files are not on this computer yet. When you click Submit, ", ex$zip, " (about ", ex$size_mb,
                           " MB) is downloaded from ", vst_example_base_url(), "/ into the example folder (www/example_data) and extracted, ",
                           "then the analysis starts. This happens only once."))
}

# ---- progress helper ---------------------------------------------------------

vst_example_progress <- function(detail) {
  message(detail)
  if (requireNamespace("shiny", quietly = TRUE) && !is.null(shiny::getDefaultReactiveDomain())) {
    try(shiny::setProgress(detail = detail), silent = TRUE)
  }
  invisible(NULL)
}

# ---- download and extraction --------------------------------------------------

vst_example_zip_ok <- function(zip_path) {
  entries <- tryCatch(utils::unzip(zip_path, list = TRUE), error = function(e) NULL)
  !is.null(entries) && nrow(entries) > 0
}

# Download url to dest (via dest.<pid>.part, so an interrupted download never
# leaves a broken ZIP behind). Returns TRUE on success.
vst_example_download <- function(url, dest, what, size_mb) {
  part_file <- paste0(dest, ".", Sys.getpid(), ".part")
  if (file.exists(part_file)) unlink(part_file)
  old_timeout <- getOption("timeout")
  options(timeout = max(3600, old_timeout))
  on.exit(options(timeout = old_timeout), add = TRUE)
  vst_example_progress(paste0("Downloading ", basename(dest), " (", what, ", about ", size_mb, " MB) from ", url, " ..."))
  method <- if (isTRUE(capabilities("libcurl"))) "libcurl" else "auto"
  started <- Sys.time()
  status <- tryCatch(
    suppressWarnings(utils::download.file(url, part_file, mode = "wb", quiet = TRUE, method = method)),
    error = function(e) e
  )
  failed <- inherits(status, "error") || !identical(as.integer(status), 0L) || !file.exists(part_file) ||
    !isTRUE(file.size(part_file) > 0) || !vst_example_zip_ok(part_file)
  if (failed) {
    reason <- if (inherits(status, "error")) conditionMessage(status) else if (!file.exists(part_file)) "no file received" else "the file received is not a valid ZIP"
    if (file.exists(part_file)) unlink(part_file)
    message("Download failed: ", reason)
    return(FALSE)
  }
  secs <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  if (file.exists(dest)) {
    # another session finished the same download first
    unlink(part_file)
  } else if (!isTRUE(file.rename(part_file, dest))) {
    ok <- file.copy(part_file, dest, overwrite = TRUE)
    unlink(part_file)
    if (!isTRUE(ok)) stop("Could not save the downloaded file to ", dest)
  }
  message(sprintf("Downloaded %.1f MB in %.0f s; saved to %s.", file.size(dest) / 1e6, secs, dest))
  TRUE
}

# Extract an example ZIP so that its files end up in root/<folder>. The ZIP
# may contain the folder itself (GSE230207/...) or only its contents.
vst_example_unzip <- function(zip_path, root, folder) {
  entries <- utils::unzip(zip_path, list = TRUE)$Name
  entries <- entries[!grepl("^__MACOSX/", entries)]
  has_top <- length(entries) && all(startsWith(entries, paste0(folder, "/")))
  data_dir <- file.path(root, folder)
  tmp <- file.path(root, paste0(".extract_", folder, "_", Sys.getpid()))
  if (dir.exists(tmp)) unlink(tmp, recursive = TRUE, force = TRUE)
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  vst_example_progress(paste0("Extracting ", basename(zip_path), " (", length(entries), " files) ..."))
  utils::unzip(zip_path, files = entries, exdir = tmp)
  src <- if (has_top) file.path(tmp, folder) else tmp
  if (dir.exists(data_dir)) unlink(data_dir, recursive = TRUE, force = TRUE)
  if (!isTRUE(file.rename(src, data_dir))) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    items <- list.files(src, full.names = TRUE, all.files = TRUE, no.. = TRUE)
    ok <- file.copy(items, data_dir, recursive = TRUE, overwrite = TRUE)
    if (!all(ok)) stop("Could not extract ", basename(zip_path), " into ", data_dir)
  }
  message("Extracted to ", data_dir, ".")
  invisible(data_dir)
}

# Folder of an example dataset: checks the example folder, extracts the local
# ZIP, or downloads the ZIP first. Returns the folder path.
vst_example_dir <- function(key) {
  ex <- vst_example_get(key)
  vst_example_progress(paste0("Checking the example folder for the ", ex$label, " ..."))
  for (root in vst_example_roots()) {
    data_dir <- file.path(root, ex$folder)
    if (vst_example_ready(ex, data_dir)) {
      message("Example files found: ", data_dir, ". Starting the analysis.")
      return(data_dir)
    }
  }

  # a local ZIP (shipped with the app or downloaded earlier)
  for (root in vst_example_roots()) {
    zip_path <- file.path(root, ex$zip)
    if (!file.exists(zip_path)) next
    if (!vst_example_zip_ok(zip_path)) {
      message("The example ZIP ", zip_path, " is damaged or incomplete and is skipped.")
      next
    }
    out_root <- if (vst_example_writable(root)) root else vst_example_write_root()
    message("Example ZIP found: ", zip_path, ".")
    data_dir <- vst_example_unzip(zip_path, out_root, ex$folder)
    if (vst_example_ready(ex, data_dir)) {
      message("Starting the analysis.")
      return(data_dir)
    }
    message("The example ZIP ", zip_path, " does not contain the expected files.")
  }

  # download from the VisiumFlow server
  root <- vst_example_write_root()
  zip_path <- file.path(root, ex$zip)
  url <- paste0(vst_example_base_url(), "/", ex$zip)
  message("The example files are not on this computer yet; they are downloaded once.")
  if (file.exists(zip_path) && !vst_example_zip_ok(zip_path)) unlink(zip_path)
  if (vst_example_download(url, zip_path, ex$label, ex$size_mb)) {
    data_dir <- vst_example_unzip(zip_path, root, ex$folder)
    if (vst_example_ready(ex, data_dir)) {
      message("Starting the analysis.")
      return(data_dir)
    }
    message("The downloaded ZIP does not contain the expected files.")
  }

  stop("The ", ex$label, " could not be found or downloaded. Check the internet connection, or download ", url,
       " by hand and place it in the example folder (", vst_example_app_root(), "), then click Submit again.")
}
