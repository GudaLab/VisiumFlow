# =============================================================================
# scripts/result_store.R
#
# Seurat objects of finished steps wait on disk
#
# Every step keeps its result for its page: the figures, the tables and the
# Seurat object it produced (data upload, QC, normalization, clustering, ...).
# With Visium HD data each of these objects can take gigabytes, and keeping all
# of them made the memory of the app grow with every step. Once a later step
# has finished, an earlier step's object is written to a file in the session's
# temporary folder and let go; the figures and tables stay in memory. When the
# object is needed again (re-running the next step, Bulk Downloads, a download
# button) it is read back from the file, and let go again a few minutes later.
#
# Only objects that would free a real amount of memory are written: most of
# the data of the normalized object is shared with the clustered one, and
# writing it would free nothing. The objects of one step are written to one
# file and read back together, so that the data they share (the merged object
# and the per-sample objects of the upload step, for example) stays shared.
#
# Turn it off with options(vstdavis.spill_results = FALSE) or the environment
# variable VSTDAVIS_SPILL_RESULTS=false.
# =============================================================================

.vst_store_hooks <- new.env(parent = emptyenv())

vst_spill_enabled <- function() {
  opt <- getOption("vstdavis.spill_results", NULL)
  if (!is.null(opt)) return(isTRUE(opt))
  !identical(tolower(Sys.getenv("VSTDAVIS_SPILL_RESULTS", "true")), "false")
}

# A Seurat object (or a list of them) in a step's result
vst_box_wanted <- function(v) {
  inherits(v, "Seurat") ||
    (is.list(v) && !is.object(v) && length(v) > 0L &&
       all(vapply(seq_along(v), function(i) inherits(v[[i]], "Seurat"), logical(1))))
}
# A box holds one object of a result; the boxes of a result share a group
# (its file on disk). hook names the browser session (.vst_store_hooks) told
# when objects are read back.
vst_box <- function(obj, group, k) {
  b <- new.env(parent = emptyenv())
  b$obj <- obj
  b$what <- class(obj)
  b$group <- group
  b$k <- k
  class(b) <- "vst_box"
  b
}
vst_group_load <- function(g) {
  if (is.null(g$file) || !file.exists(g$file)) {
    stop("The saved object of this step is no longer available; please run the step again.")
  }
  vals <- readRDS(g$file)
  unpack <- .vst_store_hooks$.unpack
  if (is.function(unpack)) vals <- unpack(vals, list())
  for (k in seq_along(g$boxes)) g$boxes[[k]]$obj <- vals[[k]]
  h <- if (length(g$hook) == 1L && nzchar(g$hook)) .vst_store_hooks[[g$hook]] else NULL
  if (is.function(h)) try(h(), silent = TRUE)
  invisible(TRUE)
}
vst_box_get <- function(b) {
  if (is.null(b$obj) && !is.null(b$group$file)) vst_group_load(b$group)
  b$obj
}
vst_unbox <- function(v) if (inherits(v, "vst_box")) vst_box_get(v) else v

# The result list of a step, with its Seurat objects in boxes
vst_result_wrap <- function(value, hook = "") {
  if (!vst_spill_enabled() || !is.list(value) || is.object(value) || !length(value)) return(value)
  wanted <- which(vapply(seq_along(value), function(i) vst_box_wanted(value[[i]]), logical(1)))
  if (!length(wanted)) return(value)
  g <- new.env(parent = emptyenv())
  g$file <- NULL
  g$hook <- hook
  g$boxes <- list()
  for (k in seq_along(wanted)) {
    b <- vst_box(value[[wanted[k]]], g, k)
    g$boxes[[k]] <- b
    value[wanted[k]] <- list(b)
  }
  class(value) <- c("vst_result", "list")
  value
}

`[[.vst_result` <- function(x, i, ...) vst_unbox(.subset2(x, i, ...))
`$.vst_result` <- function(x, name) vst_unbox(.subset2(x, name, exact = FALSE))
`[.vst_result` <- function(x, i, ...) {
  out <- unclass(x)[i, ...]
  for (k in seq_along(out)) if (inherits(out[[k]], "vst_box")) out[k] <- list(vst_box_get(out[[k]]))
  out
}
print.vst_result <- function(x, ...) {
  print(lapply(stats::setNames(seq_along(x), names(x)), function(i) {
    v <- .subset2(x, i)
    if (inherits(v, "vst_box")) paste0("<", v$what[1], if (is.null(v$obj)) " on disk" else "", ">") else v
  }), ...)
  invisible(x)
}

# Whether element `i` of a result is a Seurat object, without reading it back
vst_result_is_seurat <- function(x, i) {
  v <- tryCatch(.subset2(x, i), error = function(e) NULL)
  if (inherits(v, "vst_box")) return("Seurat" %in% v$what)
  inherits(v, "Seurat")
}

vst_result_group <- function(x) {
  if (!inherits(x, "vst_result")) return(NULL)
  for (v in unclass(x)) if (inherits(v, "vst_box")) return(v$group)
  NULL
}

# Writes to `dir` (and lets go) the objects of the results in `kept` whose
# keys are not in `protect`, when letting go of a result's objects frees at
# least `min_mb`. Returns a data frame (key, mb, written) of the results whose
# objects were let go; `detail` (a function) receives one line per result
# looked at.
vst_spill_results <- function(kept, protect = character(), dir, min_mb = 64, log = NULL, detail = NULL) {
  done <- data.frame(key = character(), mb = numeric(), written = logical(), stringsAsFactors = FALSE)
  if (!vst_spill_enabled() || !exists("davis_memory_walk", mode = "function")) return(done)
  kept <- kept[!vapply(kept, is.null, logical(1))]
  # the steps whose objects are in memory and may go to disk
  cand <- list()
  for (key in setdiff(names(kept), protect)) {
    g <- vst_result_group(kept[[key]])
    if (is.null(g) || !length(g$boxes) || is.null(g$boxes[[1]]$obj)) next
    cand[[key]] <- g
  }
  if (!length(cand)) return(done)
  objs <- lapply(cand, function(g) lapply(g$boxes, function(b) b$obj))
  restore <- function(key) {
    g <- cand[[key]]
    for (k in seq_along(g$boxes)) g$boxes[[k]]$obj <- objs[[key]][[k]]
  }
  # What each step's objects hold that nothing else holds, in one pass (one
  # walk through the results per clean-up, not one per step, which took
  # minutes): first everything the results hold without these objects, then
  # the data of each step's objects that is not in it, with the number of
  # steps whose objects share each piece.
  for (g in cand) for (b in g$boxes) b$obj <- NULL
  base <- new.env(parent = emptyenv())
  owners <- new.env(parent = emptyenv())
  bytes <- new.env(parent = emptyenv())
  leaves <- tryCatch({
    davis_memory_walk(kept, base, max_nodes = 5e6)
    lapply(names(cand), function(key) {
      got <- character()
      davis_memory_walk(objs[[key]], new.env(parent = emptyenv()), max_nodes = 5e6, base = base,
                        on_leaf = function(a, b) {
                          got[length(got) + 1L] <<- a
                          bytes[[a]] <- b
                        })
      for (a in got) owners[[a]] <- if (is.null(owners[[a]])) 1L else owners[[a]] + 1L
      got
    })
  }, error = function(e) NULL)
  rm(base)
  if (is.null(leaves)) {
    for (key in names(cand)) restore(key)
    if (is.function(log)) log("The memory held by each step could not be measured; nothing was moved to disk.")
    return(done)
  }
  names(leaves) <- names(cand)
  for (key in names(cand)) {
    g <- cand[[key]]
    got <- leaves[[key]]
    # data in this step's objects only (pieces shared with objects that went
    # to disk before count here: they are only kept by this step now)
    mb <- sum(vapply(got, function(a) if (owners[[a]] == 1L) bytes[[a]] else 0, numeric(1))) / 1024^2
    if (is.function(detail)) detail(paste0(key, ": ", round(mb), " MB only in its objects"))
    if (mb < min_mb) {
      restore(key)
      next
    }
    written <- FALSE
    if (is.null(g$file) || !file.exists(g$file)) {
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      f <- tempfile(paste0(sub("_level$", "", sub("^datainput_", "", key)), "_"), tmpdir = dir, fileext = ".rds")
      pack <- .vst_store_hooks$.pack
      ok <- tryCatch({
        saveRDS(if (is.function(pack)) pack(objs[[key]]) else objs[[key]], f, compress = FALSE)
        TRUE
      }, error = function(e) {
        unlink(f)
        if (is.function(log)) log(paste0("Could not write an object to disk (", conditionMessage(e), "); it stays in memory."))
        FALSE
      })
      if (!ok) {
        restore(key)
        next
      }
      g$file <- f
      written <- TRUE
    }
    # its pieces are no longer held here
    for (a in got) owners[[a]] <- owners[[a]] - 1L
    objs[key] <- list(NULL)
    done[nrow(done) + 1L, ] <- list(key, mb, written)
  }
  done
}
