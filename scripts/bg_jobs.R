# =============================================================================
# scripts/bg_jobs.R
#
# Background analyses for VisiumFlow.
#
# Every browser session gets its own private R session (callr). Analyses run
# there, so the app stays responsive while they run and a run can be stopped
# with "Cancel running analysis" on the Run Log page. The background session
# loads the app (global.R) as soon as the browser session opens, so the first
# analysis does not wait for the packages to load.
#
#   main process  vst_bg_manager(): starts the background session, sends it one
#                 job at a time, shows its console lines in the Run Log live
#                 console and hands the result back to the page.
#   background    vst_bg_worker_init() loads the app; vst_bg_worker_run() runs
#                 one analysis function.
#
# The job (function name, argument values, scripts to source) travels in an
# uncompressed RDS file instead of callr's argument list: callr passes its
# arguments through do.call(), which would put the whole Seurat object into the
# call stack, and Seurat functions that deparse sys.calls() are then very slow.
#
# To run every analysis in the main R session instead (no Cancel button), set
#   options(vstdavis.background = FALSE)
# or the environment variable VSTDAVIS_BACKGROUND=false before starting the app.
#
# Memory (Visium HD):
#   - an analysis whose input data are larger than vst_bg_max_input_mb() (1/8
#     of the computer's memory, at least 2 GB; options(vstdavis.bg_max_input_mb))
#     runs in the main R session: the background session would need a second
#     full copy of them;
#   - before a large result (>= 256 MB, options(vstdavis.bg_free_before_read_mb))
#     is read back, the background session is ended so that its memory is free;
#     if the main session still runs out of memory, the step runs in the main
#     session the next time;
#   - the Run Log shows the peak R memory of every analysis.
# =============================================================================

vst_bg_null_or <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# Background R session side
# ---------------------------------------------------------------------------

# The main process already installed what it could; the background session
# never installs packages (global.R would otherwise retry missing ones).
vst_bg_stub_installers <- function() {
  noop <- function(...) invisible(NULL)
  specs <- list(c("utils", "install.packages"), c("BiocManager", "install"), c("remotes", "install_github"))
  for (spec in specs) {
    if (!requireNamespace(spec[1], quietly = TRUE)) next
    targets <- list(asNamespace(spec[1]))
    attached <- paste0("package:", spec[1])
    if (attached %in% search()) targets <- c(targets, list(as.environment(attached)))
    for (env in targets) {
      if (!exists(spec[2], envir = env, inherits = FALSE)) next
      try({
        locked <- bindingIsLocked(spec[2], env)
        if (locked) unlockBinding(spec[2], env)
        assign(spec[2], noop, envir = env)
        if (locked) lockBinding(spec[2], env)
      }, silent = TRUE)
    }
  }
  invisible(TRUE)
}

# Loads the app into the background R session: global.R (packages, helpers,
# Run Log console) and the example-data helpers the upload step uses.
vst_bg_worker_init <- function(app_dir) {
  started <- Sys.time()
  Sys.setenv(VSTDAVIS_WORKER = "true", VSTDAVIS_SKIP_OPTIONAL_INSTALL = "true")
  vst_bg_stub_installers()
  setwd(app_dir)
  source(file.path(app_dir, "global.R"), local = globalenv())
  vst_bg_stub_installers()
  source(file.path(app_dir, "scripts", "example_data.R"), local = globalenv())
  setwd(app_dir)
  list(pid = Sys.getpid(), seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1))
}

# Run Log logger for the background session. The live-console lines are
# appended to `events_file` ("type<TAB>text" per line); the main process reads
# them while the analysis runs and shows them in the Run Log.
vst_bg_worker_logger <- function(events_file) {
  logger <- new.env(parent = emptyenv())
  logger$path <- nullfile()
  logger$pending <- list()
  logger$last_send <- 0
  logger$last_error <- NULL
  logger$session <- list(
    isClosed = function() FALSE,
    sendCustomMessage = function(type, message) {
      entries <- message$entries
      if (!length(entries)) return(invisible(NULL))
      t <- vapply(entries, function(e) as.character(vst_bg_null_or(e$t, "out"))[1], character(1))
      x <- vapply(entries, function(e) as.character(vst_bg_null_or(e$x, ""))[1], character(1))
      x <- gsub("[\r\n\t]", " ", x)
      cat(paste0(t, "\t", x, "\n"), file = events_file, append = TRUE, sep = "")
      invisible(NULL)
    }
  )
  logger
}

# Runs one analysis: sources its scripts (echoed in the Run Log like in the
# main session), calls the analysis function and saves the result.
vst_bg_worker_run <- function(job_file, events_file, result_file) {
  invisible(gc(reset = TRUE))
  # references the main session cut out of the job (its own environment) read as empty
  job <- readRDS(job_file, refhook = function(name) emptyenv())
  unlink(job_file)

  # parts the inputs share (two objects with the same count matrices) were
  # written once; share them again
  job$values <- vst_bg_unpack(job$values, list())
  env <- new.env(parent = globalenv())
  inputs <- job$values
  arg_syms <- paste0(".vst_arg", seq_along(job$values))
  for (i in seq_along(job$values)) {
    assign(arg_syms[i], job$values[[i]], envir = env)
  }
  # arguments that could not be read in the main session fail only when used
  for (k in names(job$unavailable)) {
    info <- job$unavailable[[k]]
    msg <- if (isTRUE(info$missing_step) || !nzchar(vst_bg_null_or(info$message, ""))) {
      "This analysis needs results from an earlier step that are not available yet. Complete the earlier steps (for example Cell Type Prediction) and run it again."
    } else {
      info$message
    }
    delayedAssign(arg_syms[as.integer(k)], stop(.vst_missing),
                  eval.env = list2env(list(.vst_missing = errorCondition(msg, class = "vst_bg_missing_input")), parent = baseenv()),
                  assign.env = env)
  }
  job$values <- NULL
  call_args <- lapply(arg_syms, as.name)
  names(call_args) <- job$arg_names
  fn_call <- as.call(c(list(as.name(job$fn)), call_args))
  # the Run Log shows the call as the app wrote it (input values, not .vst_arg1)
  assign(".vstdavis_call_lines", job$call_lines, envir = env)

  logger <- vst_bg_worker_logger(events_file)
  devices <- grDevices::dev.list()
  # plots drawn while the analysis runs go to a null device, not Rplots.pdf;
  # its display list is on so that recordPlot() (CellChat's circle, chord and
  # hierarchy plots) records them, as on the page's plot device
  grDevices::pdf(NULL, width = 7, height = 7, bg = "white")
  grDevices::dev.control(displaylist = "enable")
  on.exit({
    for (d in setdiff(grDevices::dev.list(), devices)) try(grDevices::dev.off(d), silent = TRUE)
  }, add = TRUE)

  messages <- character()
  value <- vstdavis_capture(
    withCallingHandlers(
      {
        for (s in job$scripts) eval(call("source_app_script", s), env)
        eval(fn_call, env)
      },
      message = function(m) {
        messages <<- c(messages, paste("Message:", conditionMessage(m)))
      },
      warning = function(w) {
        messages <<- c(messages, paste("Warning:", conditionMessage(w)))
      }
    ),
    logger = logger
  )

  # the inputs are still in the main process: send only what is new
  rm(list = intersect(c(arg_syms, ".vstdavis_call_lines"), ls(env, all.names = TRUE)), envir = env)
  # figures made inside the analysis function keep its local variables (the
  # unfiltered object, per-sample copies ...): those are not sent back
  if (exists("davis_drop_hidden_copies", mode = "function")) {
    n_dropped <- tryCatch(davis_drop_hidden_copies(value), error = function(e) 0L)
    if (n_dropped > 0L) {
      cat(paste0("info\tMemory: ", n_dropped, " intermediate object(s) kept only by figures were not sent back.\n"),
          file = events_file, append = TRUE)
    }
  }
  pack_trace <- NULL
  packed <- tryCatch(withCallingHandlers(vst_bg_pack(value, inputs), error = function(e) {
    calls <- sys.calls()
    pack_trace <<- utils::tail(vapply(calls, function(cl) paste(utils::head(deparse(cl, width.cutoff = 100L), 1L), collapse = " "), ""), 8L)
  }), error = function(e) {
    cat(paste0("warning\tNote: the result is sent back in full (", gsub("[\r\n\t]", " ", conditionMessage(e)), ")\n"),
        file = events_file, append = TRUE)
    if (length(pack_trace)) cat(paste0("info\t  at ", gsub("[\r\n\t]", " ", pack_trace), "\n"), file = events_file, append = TRUE, sep = "")
    value
  })
  saveRDS(list(value = packed, messages = utils::head(unique(messages), 20)), result_file, compress = FALSE)
  rm(value, packed, env, inputs)
  # the most memory R held for its data during the analysis (inputs included),
  # and the size of what is sent back (the new data only)
  peak <- tryCatch(sum(gc(verbose = FALSE)[, 6]), error = function(e) NA_real_)
  if (length(peak) && is.finite(peak)) {
    mem_text <- function(mb) if (exists("davis_memory_text", mode = "function")) davis_memory_text(mb) else paste(round(mb), "MB")
    sent <- suppressWarnings(as.numeric(file.size(result_file)) / 1024^2)
    cat(paste0("info\t[Memory] Peak R memory during this analysis (background R session): ", mem_text(peak),
               if (length(sent) && is.finite(sent)) paste0("; result sent back: ", mem_text(sent)), "\n"),
        file = events_file, append = TRUE)
  }
  # give the memory of the analysis back to the system (Linux: malloc_trim)
  if (exists("davis_release_memory", mode = "function")) davis_release_memory() else gc(verbose = FALSE)
  TRUE
}

# Memory of the background R session (resident set, MB); NA when unknown
vst_bg_worker_memory_mb <- function(rs) {
  if (is.null(rs)) return(NA_real_)
  rss <- tryCatch(rs$get_memory_info()[["rss"]], error = function(e) NA_real_)
  if (!length(rss) || !is.finite(rss)) {
    rss <- tryCatch(ps::ps_memory_info(ps::ps_handle(rs$get_pid()))[["rss"]], error = function(e) NA_real_)
  }
  if (length(rss) && is.finite(rss)) as.numeric(rss) / 1024^2 else NA_real_
}

# ---------------------------------------------------------------------------
# Main process side
# ---------------------------------------------------------------------------

# TRUE when an error says that R ran out of memory
vst_bg_is_memory_error <- function(e) {
  msg <- if (inherits(e, "condition")) tryCatch(conditionMessage(e), error = function(x) "") else as.character(e)
  inherits(e, "vst_bg_memory_error") ||
    any(grepl("cannot allocate|memory exhausted|vector memory limit|bad_alloc|out of memory", msg, ignore.case = TRUE))
}

# Reads the result the background session wrote. On Windows a virus scanner
# can hold a new file for a moment ("cannot open the connection"), so it is
# tried again for a few seconds; the error then names the reason. When R runs
# out of memory reading it, reading again cannot help: that error comes back
# at once (class vst_bg_memory_error).
vst_bg_read_result <- function(path, tries = 12L, wait = 0.5) {
  reason <- ""
  for (i in seq_len(tries)) {
    if (file.exists(path)) {
      warned <- ""
      res <- tryCatch(
        withCallingHandlers(readRDS(path), warning = function(w) {
          warned <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }),
        error = function(e) e
      )
      if (!inherits(res, "error")) return(res)
      reason <- paste(c(conditionMessage(res), if (nzchar(warned)) paste0("(", warned, ")")), collapse = " ")
      if (vst_bg_is_memory_error(res) || vst_bg_is_memory_error(warned)) {
        stop(errorCondition(reason, class = "vst_bg_memory_error"))
      }
    } else {
      reason <- "the result file was not found"
    }
    Sys.sleep(wait)
  }
  stop(reason, call. = FALSE)
}

vst_bg_available <- function() {
  if (identical(tolower(Sys.getenv("VSTDAVIS_WORKER")), "true")) return(FALSE)
  if (identical(tolower(Sys.getenv("VSTDAVIS_BACKGROUND")), "false")) return(FALSE)
  if (isFALSE(getOption("vstdavis.background", TRUE))) return(FALSE)
  all(vapply(c("callr", "processx", "later"), requireNamespace, logical(1), quietly = TRUE))
}

# Plain message of an error from the background session (callr wraps it as
# "in callr subprocess. Caused by error in ...").
vst_bg_error_text <- function(e) {
  while (inherits(e, "callr_error") && inherits(e$parent, "condition")) e <- e$parent
  msg <- tryCatch(conditionMessage(e), error = function(x) "The analysis failed.")
  msg <- gsub("\033\\[[0-9;]*m", "", paste(msg, collapse = "\n"))
  msg <- trimws(sub("^!\\s*", "", msg))
  if (!nzchar(msg)) msg <- "The analysis failed."
  msg
}

# ---------------------------------------------------------------------------
# Sending a result back without copying what the main session already has
# ---------------------------------------------------------------------------
# A result reuses most of its inputs: the Seurat object after QC still holds
# the count matrices and images it was given, and a plot keeps the variables
# of the function that drew it (the input object among them). Written as it
# is, every step would send the whole object back and the main session would
# hold another full copy of it. vst_bg_pack() (background session) replaces
# every part of the result that is the very same object as a part of an input,
# and every repeat of a part already written, by a small reference;
# vst_bg_unpack() (main session) puts its own objects back in their place. So
# only new data travels, and unchanged data is stored once, as when the
# analysis ran in the main session.

# bytes of a vector or sparse/dense Matrix (a "leaf"); -1 for containers
vst_bg_leaf_size <- function(v) {
  tryCatch(vst_bg_leaf_size_(v), error = function(e) -1)
}
vst_bg_leaf_size_ <- function(v) {
  if (is.atomic(v)) {
    bytes <- switch(typeof(v), double = 8, integer = 4, logical = 4, complex = 16, character = 8, raw = 1, 8)
    return(as.numeric(length(v)) * bytes)
  }
  if (isS4(v) && !inherits(v, "S7_object") && methods::is(v, "Matrix")) {
    total <- 0
    for (s in c("x", "i", "j", "p")) {
      if (methods::.hasSlot(v, s)) {
        x <- methods::slot(v, s)
        total <- total + as.numeric(length(x)) * if (is.double(x)) 8 else 4
      }
    }
    return(total)
  }
  -1
}

# environments of R and of packages: not followed
vst_bg_special_env <- function(e) {
  identical(e, globalenv()) || identical(e, emptyenv()) || identical(e, baseenv()) ||
    isNamespace(e) || nzchar(environmentName(e))
}

# environments of the arguments of frame e that were never evaluated
# (scripts/davis_common.R; with rlang >= 1.2 and older rlang alike)
vst_bg_promise_envs <- function(e) {
  if (exists("davis_promise_envs", mode = "function")) {
    return(tryCatch(davis_promise_envs(e), error = function(err) list()))
  }
  f <- tryCatch(utils::getFromNamespace("promise_env", "rlang"), error = function(err) NULL)
  if (!is.function(f)) return(list())
  nms <- setdiff(ls(e, all.names = TRUE), "...")
  lazy <- tryCatch(rlang::env_binding_are_lazy(e, nms), error = function(err) rep(FALSE, length(nms)))
  out <- lapply(nms[lazy], function(nm) list(env = tryCatch(f(as.name(nm), e), error = function(err) NULL)))
  Filter(function(p) is.environment(p$env), out)
}

# steps from a container to its parts: list elements, S4 slots, S7 properties
vst_bg_children <- function(x) {
  if (inherits(x, "S7_object")) {
    nms <- setdiff(names(attributes(x)), c("class", "S7_class", "names"))
    return(lapply(nms, function(n) list(t = "a", k = n)))
  }
  if (isS4(x)) {
    nms <- setdiff(tryCatch(methods::slotNames(class(x)), error = function(e) character()), c(".Data", ".xData", ".S3Class"))
    return(lapply(nms, function(n) list(t = "s", k = n)))
  }
  if (is.list(x) && !inherits(x, "data.table")) {
    # the stored elements (length() of a patchwork counts its plots)
    return(lapply(seq_len(length(unclass(x))), function(i) list(t = "l", k = i)))
  }
  list()
}

vst_bg_get_step <- function(x, st) {
  switch(st$t,
         l = .subset2(x, st$k),
         s = methods::slot(x, st$k),
         a = attr(x, st$k, exact = TRUE))
}

vst_bg_set_step <- function(x, st, value) {
  if (st$t == "s") {
    methods::slot(x, st$k, check = FALSE) <- value
    return(x)
  }
  if (st$t == "a") {
    attr(x, st$k) <- value
    return(x)
  }
  # list element, bypassing [[<- methods (data.frame, ggplot, ...)
  at <- attributes(x)
  y <- unclass(x)
  y[[st$k]] <- value
  attributes(y) <- at
  y
}

# Walks a result: its lists, S4 slots and S7 properties, then the
# environments they reach (plot and function environments). visit(x, path)
# returns NULL to go on into x or list(v = replacement). `path` (steps from
# the result) is NULL inside environments.
# `journal` (an environment) records every binding changed in an environment,
# so that vst_bg_pack() can undo them when it does not complete.
vst_bg_rewrite <- function(root, visit, max_depth = 60L, envs = TRUE, journal = NULL) {
  seen <- new.env(parent = emptyenv())
  queue <- list()
  enqueue <- function(e) {
    while (!is.null(e) && is.environment(e) && !vst_bg_special_env(e)) {
      id <- rlang::obj_address(e)
      if (!is.null(seen[[id]])) return(invisible())
      seen[[id]] <- TRUE
      queue[[length(queue) + 1L]] <<- e
      e <- parent.env(e)
    }
    invisible()
  }
  walk <- function(x, path, depth) {
    if (is.null(x) || depth > max_depth) return(NULL)
    if (is.environment(x)) {
      if (envs) enqueue(x)
      return(NULL)
    }
    if (is.function(x)) {
      if (envs) enqueue(environment(x))
      return(NULL)
    }
    r <- visit(x, path)
    if (!is.null(r)) return(r)
    # aesthetics of a plot are quosures: their environment holds the plot's data
    if (envs && inherits(x, c("quosure", "formula"))) {
      qe <- attr(x, ".Environment", exact = TRUE)
      if (is.environment(qe)) enqueue(qe)
    }
    if (vst_bg_leaf_size(x) >= 0) return(NULL)
    changed <- FALSE
    for (st in vst_bg_children(x)) {
      child <- tryCatch(vst_bg_get_step(x, st), error = function(e) NULL)
      if (is.null(child)) next
      r <- walk(child, if (is.null(path)) NULL else c(path, list(st)), depth + 1L)
      if (!is.null(r)) {
        # a part that cannot be replaced stays as it is
        x2 <- tryCatch(vst_bg_set_step(x, st, r$v), error = function(e) NULL)
        if (!is.null(x2)) {
          x <- x2
          changed <- TRUE
        }
      }
    }
    if (changed) list(v = x) else NULL
  }
  r <- walk(root, list(), 0L)
  if (!is.null(r)) root <- r$v
  i <- 1L
  while (i <= length(queue)) {
    e <- queue[[i]]
    i <- i + 1L
    nms <- ls(e, all.names = TRUE)
    if (!length(nms)) next
    # plain environments, and the layer instances of ggplot2 plots: a layer
    # keeps its parameters (a Seurat spatial plot: the tissue image) in its
    # own environment; left as it is, every layer of every spatial plot
    # travelled with its own full copy of the image (Visium HD hires images:
    # hundreds of MB each), so the main session held one copy per layer
    writable <- is.null(attr(e, "class", exact = TRUE)) || inherits(e, "LayerInstance")
    # never force a promise that was not evaluated (it would run code), but
    # follow the environment it would be evaluated in (an argument passed on
    # from the calling function keeps that function's variables). Every
    # Seurat plot has such arguments, and the frame of the call holds the
    # whole object: not followed (rlang >= 1.2 has no promise_env() any
    # more), that object was written into the result once per frame -- the
    # 30-60 GB results of four Visium samples
    lazy <- tryCatch(rlang::env_binding_are_lazy(e, nms), error = function(err) rep(TRUE, length(nms)))
    active <- tryCatch(rlang::env_binding_are_active(e, nms), error = function(err) rep(TRUE, length(nms)))
    for (p in vst_bg_promise_envs(e)) enqueue(p$env)
    for (nm in nms[!lazy & !active]) {
      # (a missing argument cannot be read). A forced promise can also hold
      # the missing argument (rlang::missing_arg(), seen in Seurat / uwot
      # plot frames): read into a variable it fails on first use ("argument
      # 'val' is missing"), which made every such result travel in full
      if (vst_bg_is_missing_arg(nm, e)) next
      val <- tryCatch(get(nm, envir = e, inherits = FALSE), error = function(err) NULL)
      if (is.null(val)) next
      r <- walk(val, NULL, 0L)
      # objects (ggproto classes, R6) are followed but never changed: only
      # plain function environments and plot layer instances are
      if (!is.null(r) && writable && !isTRUE(tryCatch(bindingIsLocked(nm, e), error = function(err) TRUE))) {
        if (!is.null(journal)) journal$log[[length(journal$log) + 1L]] <- list(env = e, name = nm, value = val)
        assign(nm, r$v, envir = e)
      }
    }
  }
  root
}

vst_bg_ref <- function(...) structure(list(...), class = "vst_bg_ref")

# MB of data in `x` (count matrices, dense matrices, vectors of 1 MB or more),
# parts shared between objects counted once. Environments are not followed.
vst_bg_size_mb <- function(x, min_bytes = 1e6) {
  seen <- new.env(parent = emptyenv())
  total <- 0
  walk <- function(v, depth) {
    if (is.null(v) || depth > 60L || is.environment(v) || is.function(v) || inherits(v, "data.table")) return(invisible())
    size <- vst_bg_leaf_size(v)
    if (size >= 0) {
      if (size >= min_bytes) {
        a <- rlang::obj_address(v)
        if (is.null(seen[[a]])) {
          seen[[a]] <- TRUE
          total <<- total + size
        }
      }
      return(invisible())
    }
    for (st in vst_bg_children(v)) {
      child <- tryCatch(vst_bg_get_step(v, st), error = function(e) NULL)
      if (!is.null(child)) walk(child, depth + 1L)
    }
    invisible()
  }
  walk(x, 0L)
  total / 1024^2
}

# Inputs larger than this (MB) are not sent to the background R session: it
# would hold a second full copy of them while the analysis runs (and the job
# file a third, on disk). Such an analysis runs in the main R session.
#   options(vstdavis.bg_max_input_mb = ...)   default: 1/8 of the computer's
#   memory, at least 2 GB (32 GB RAM: 4 GB; 256 GB: 32 GB); Inf = never
vst_bg_max_input_mb <- function() {
  opt <- suppressWarnings(as.numeric(getOption("vstdavis.bg_max_input_mb", NA)))
  if (length(opt) == 1L && !is.na(opt)) return(opt)
  total <- tryCatch(as.numeric(ps::ps_system_memory()[["total"]]) / 1024^2, error = function(e) NA_real_)
  if (!length(total) || !is.finite(total)) return(4096)
  max(2048, total / 8)
}

# TRUE when the binding nm of e is (or evaluates to) the missing argument
vst_bg_is_missing_arg <- function(nm, e) {
  isTRUE(tryCatch(identical(get(nm, envir = e, inherits = FALSE), quote(expr = )), error = function(err) TRUE))
}

# Background session: result -> result with references
# envs = FALSE leaves environments alone (used in the main session on the job
# inputs, whose environments belong to results still on the pages)
vst_bg_pack <- function(value, inputs = list(), min_bytes = 1e6, envs = TRUE) {
  known <- new.env(parent = emptyenv())
  index <- function(x, arg, path, depth) {
    if (is.null(x) || depth > 60L || is.environment(x) || is.function(x) || inherits(x, "data.table")) return(invisible())
    size <- vst_bg_leaf_size(x)
    if (size >= 0 && size < min_bytes) return(invisible())
    a <- rlang::obj_address(x)
    if (is.null(known[[a]])) known[[a]] <- list(arg = arg, path = path)
    if (size >= 0) return(invisible())
    for (st in vst_bg_children(x)) {
      child <- tryCatch(vst_bg_get_step(x, st), error = function(e) NULL)
      if (!is.null(child)) index(child, arg, c(path, list(st)), depth + 1L)
    }
    invisible()
  }
  for (i in seq_along(inputs)) index(inputs[[i]], i, list(), 0L)

  first <- new.env(parent = emptyenv())
  stats <- c(reused = 0, repeats = 0)
  visit <- function(x, path) {
    size <- vst_bg_leaf_size(x)
    if (size >= 0 && size < min_bytes) return(NULL)
    if (inherits(x, "data.table")) return(NULL)
    a <- rlang::obj_address(x)
    k <- known[[a]]
    if (!is.null(k)) {
      stats[["reused"]] <<- stats[["reused"]] + 1
      return(list(v = vst_bg_ref(kind = "in", arg = k$arg, path = k$path)))
    }
    f <- first[[a]]
    if (!is.null(f)) {
      stats[["repeats"]] <<- stats[["repeats"]] + 1
      return(list(v = vst_bg_ref(kind = "out", path = f)))
    }
    if (!is.null(path)) first[[a]] <- path
    NULL
  }
  # environments are changed in place: when packing does not complete, every
  # change is undone so that the result can be sent as it is
  journal <- new.env(parent = emptyenv())
  journal$log <- list()
  packed <- tryCatch(vst_bg_rewrite(value, visit, envs = envs, journal = journal), error = function(e) {
    for (k in rev(seq_along(journal$log))) {
      j <- journal$log[[k]]
      try(assign(j$name, j$value, envir = j$env), silent = TRUE)
    }
    stop(e)
  })
  attr(packed, "vst_bg_packed") <- stats
  packed
}

# Main session: result with references -> result using this session's objects
vst_bg_unpack <- function(value, refs) {
  stats <- attr(value, "vst_bg_packed")
  if (is.null(stats)) return(value)
  attr(value, "vst_bg_packed") <- NULL
  navigate <- function(root, path) {
    for (st in path) root <- vst_bg_get_step(root, st)
    root
  }
  value <- vst_bg_rewrite(value, function(x, path) {
    if (inherits(x, "vst_bg_ref") && identical(x$kind, "in")) return(list(v = navigate(refs[[x$arg]], x$path)))
    NULL
  })
  # a repeat points to the first place the part was written; that part can
  # itself hold repeats (resolved first, once, so the copies stay shared)
  # (environments are left to the walk over the whole result: a plot's
  # function environment can point back to the list that holds the plot)
  resolved <- value
  memo <- new.env(parent = emptyenv())
  busy <- new.env(parent = emptyenv())
  resolve_path <- function(path) {
    key <- paste(vapply(path, function(st) paste0(st$t, ":", st$k), ""), collapse = "/")
    hit <- memo[[key]]
    if (!is.null(hit)) return(hit)
    if (!is.null(busy[[key]])) stop("circular reference in the result at ", key)
    busy[[key]] <- TRUE
    target <- vst_bg_rewrite(navigate(resolved, path), visit_out, envs = FALSE)
    memo[[key]] <- target
    target
  }
  visit_out <- function(x, path) {
    if (inherits(x, "vst_bg_ref") && identical(x$kind, "out")) return(list(v = resolve_path(x$path)))
    NULL
  }
  value <- vst_bg_rewrite(value, visit_out)
  # nothing may be left unresolved
  left <- 0L
  vst_bg_rewrite(value, function(x, path) {
    if (inherits(x, "vst_bg_ref")) left <<- left + 1L
    NULL
  })
  if (left > 0L) stop(left, " part(s) of the result could not be rebuilt.")
  value
}

# One background R session per browser session.
#   session     Shiny session (its token names the job folder)
#   app_dir     app folder (global.R)
#   bg_file     this file (sourced into the background session)
#   relay       function(types, lines): live-console lines from a job
vst_bg_manager <- function(session, app_dir, bg_file, relay = NULL) {
  m <- new.env(parent = emptyenv())
  token <- gsub("[^A-Za-z0-9]", "", as.character(vst_bg_null_or(session$token, "local")))
  m$session <- session
  m$app_dir <- app_dir
  m$bg_file <- bg_file
  m$relay <- relay
  m$dir <- file.path(tempdir(), "VisiumFlow_background", paste0(substr(token, 1, 12), "_", format(Sys.time(), "%H%M%S")))
  m$worker_tmp <- file.path(m$dir, "tmp")
  dir.create(m$worker_tmp, recursive = TRUE, showWarnings = FALSE)
  m$rs <- NULL
  m$phase <- "off"     # off, starting, loading, idle, busy, failed
  m$job <- NULL
  m$failure <- NULL
  m$closed <- FALSE
  m$polling <- FALSE
  m$crashes <- 0L
  m$on_busy <- NULL    # function(busy) when a job starts or ends
  m$on_note <- NULL    # function(text, type) for status lines

  note <- function(text, type = "info") {
    if (is.function(m$on_note)) try(m$on_note(text, type), silent = TRUE)
  }

  m$enabled <- function() !m$closed && !identical(m$phase, "failed")
  m$busy <- function() !is.null(m$job)
  m$ready <- function() identical(m$phase, "idle") || identical(m$phase, "busy")

  m$start <- function() {
    if (m$closed || !m$phase %in% c("off")) return(invisible(FALSE))
    rs <- tryCatch(
      callr::r_session$new(
        options = callr::r_session_options(
          env = c(TERM = "dumb", VSTDAVIS_WORKER = "true", VSTDAVIS_SKIP_OPTIONAL_INSTALL = "true",
                  TMPDIR = normalizePath(m$worker_tmp, winslash = "/", mustWork = FALSE)),
          supervise = TRUE
        ),
        wait = FALSE
      ),
      error = function(e) e
    )
    if (inherits(rs, "error")) {
      m$fail(paste("the background R session could not be started:", conditionMessage(rs)))
      return(invisible(FALSE))
    }
    m$rs <- rs
    m$phase <- "starting"
    m$started_at <- Sys.time()
    m$schedule(0.5)
    invisible(TRUE)
  }

  m$fail <- function(reason) {
    m$phase <- "failed"
    m$failure <- reason
    if (!is.null(m$rs)) try(m$rs$kill_tree(), silent = TRUE)
    m$rs <- NULL
    note(paste0("Background R session not available (", reason, "). Analyses run in the main R session; Cancel is not available."), "warning")
    job <- m$job
    m$job <- NULL
    if (!is.null(job)) {
      m$deliver(job, list(status = "error", error = paste0(
        "The background R session is not available (", reason, "). ",
        "Click the button again to run the analysis in the main R session."
      )))
    }
  }

  # job: environment with label, job_file, refs (the input values, for vst_bg_unpack()),
  # on_done(outcome), on_poll(job) and on_progress(detail)
  m$submit <- function(job) {
    if (!is.null(m$job)) stop("An analysis is already running.", call. = FALSE)
    job$submitted_at <- Sys.time()
    job$offset <- 0
    m$job <- job
    if (is.function(m$on_busy)) try(m$on_busy(TRUE), silent = TRUE)
    if (identical(m$phase, "idle") && (is.null(m$rs) || !m$rs$is_alive())) {
      m$rs <- NULL
      m$phase <- "off"
    }
    if (identical(m$phase, "off")) m$start()
    if (identical(m$phase, "idle")) {
      m$run_job()
    } else if (!is.null(m$job)) {
      m$progress(job, "Waiting for the background R session to finish loading the packages...")
    }
    m$schedule(0.1)
    invisible(TRUE)
  }

  m$run_job <- function() {
    job <- m$job
    if (is.null(job)) return(invisible(FALSE))
    job$events_file <- tempfile("events_", m$dir, fileext = ".txt")
    job$result_file <- tempfile("result_", m$dir, fileext = ".rds")
    file.create(job$events_file, showWarnings = FALSE)
    job$offset <- 0
    ok <- tryCatch({
      m$rs$call(
        function(job_file, events_file, result_file) vst_bg_worker_run(job_file, events_file, result_file),
        list(job_file = job$job_file, events_file = job$events_file, result_file = job$result_file)
      )
      TRUE
    }, error = function(e) e)
    if (inherits(ok, "error")) {
      m$job <- NULL
      m$deliver(job, list(status = "error", error = paste("The background R session did not accept the analysis:", conditionMessage(ok))))
      try(m$rs$kill_tree(), silent = TRUE)
      m$rs <- NULL
      m$phase <- "off"
      m$start()
      return(invisible(FALSE))
    }
    job$run_started <- Sys.time()
    m$phase <- "busy"
    m$progress(job, "Running in the background R session...")
    invisible(TRUE)
  }

  m$progress <- function(job, detail) {
    if (is.function(job$on_progress)) {
      try(shiny::withReactiveDomain(m$session, shiny::isolate(job$on_progress(detail))), silent = TRUE)
    }
  }

  m$deliver <- function(job, outcome) {
    unlink(c(job$job_file, job$events_file, job$result_file))
    if (is.function(m$on_busy)) try(m$on_busy(FALSE), silent = TRUE)
    if (is.function(job$on_done)) {
      tryCatch(
        shiny::withReactiveDomain(m$session, shiny::isolate(job$on_done(outcome))),
        error = function(e) message("VisiumFlow: could not deliver a background result: ", conditionMessage(e))
      )
    }
  }

  # Live-console lines the job wrote since the last call.
  m$drain_events <- function(job = m$job) {
    if (is.null(job) || is.null(job$events_file) || !file.exists(job$events_file)) return(invisible())
    size <- file.size(job$events_file)
    if (is.na(size) || size <= job$offset) return(invisible())
    con <- file(job$events_file, "rb")
    on.exit(close(con), add = TRUE)
    seek(con, job$offset)
    bytes <- readBin(con, "raw", n = size - job$offset)
    nl <- which(bytes == as.raw(10L))
    if (!length(nl)) return(invisible())
    last <- max(nl)
    job$offset <- job$offset + last
    text <- rawToChar(bytes[seq_len(last - 1L)])
    Encoding(text) <- "UTF-8"
    lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
    if (!length(lines)) return(invisible())
    types <- sub("\t.*$", "", lines)
    texts <- sub("^[^\t]*\t", "", lines)
    # the step shown in the progress: the first line of the latest command
    cmds <- texts[types == "cmd" & grepl("^\\s*>", texts)]
    if (length(cmds)) job$last_cmd <- cmds[length(cmds)]
    if (is.function(m$relay)) try(m$relay(types, texts), silent = TRUE)
    invisible()
  }

  # Output written outside R's own console (compiled code) and anything the
  # session prints between jobs; read so its pipes never fill up.
  m$drain_pipes <- function() {
    rs <- m$rs
    if (is.null(rs)) return(invisible())
    out <- tryCatch(rs$read_output(), error = function(e) "")
    err <- tryCatch(rs$read_error(), error = function(e) "")
    if (!is.null(m$job) && identical(m$phase, "busy") && is.function(m$relay)) {
      txt <- c(if (nzchar(out)) strsplit(out, "\n", fixed = TRUE)[[1]], if (nzchar(err)) strsplit(err, "\n", fixed = TRUE)[[1]])
      txt <- txt[nzchar(trimws(txt))]
      if (length(txt)) try(m$relay(rep("out", length(txt)), txt), silent = TRUE)
    }
    invisible()
  }

  m$handle <- function(msg) {
    code <- suppressWarnings(as.integer(vst_bg_null_or(msg$code, 0L)))
    if (is.na(code)) code <- 0L
    if (code == 201L) {
      m$phase <- "loading"
      ok <- tryCatch({
        m$rs$call(
          function(bg_file, app_dir) {
            source(bg_file, local = globalenv())
            vst_bg_worker_init(app_dir)
          },
          list(bg_file = m$bg_file, app_dir = m$app_dir)
        )
        TRUE
      }, error = function(e) e)
      if (inherits(ok, "error")) m$fail(paste("loading the app failed:", conditionMessage(ok)))
      return(invisible())
    }
    if (code == 200L) {
      if (identical(m$phase, "loading")) {
        if (!is.null(msg$error)) {
          m$fail(paste("loading the app failed:", vst_bg_error_text(msg$error)))
          return(invisible())
        }
        m$phase <- "idle"
        m$crashes <- 0L
        # memory of the session with the app loaded, before any analysis
        m$base_mb <- vst_bg_worker_memory_mb(m$rs)
        info <- tryCatch(msg$result, error = function(e) NULL)
        secs <- if (is.list(info) && !is.null(info$seconds)) info$seconds else round(as.numeric(difftime(Sys.time(), m$started_at, units = "secs")), 1)
        note(sprintf("Background R session ready (packages loaded in %s s).", secs), "info")
        if (!is.null(m$job)) m$run_job()
        return(invisible())
      }
      if (identical(m$phase, "busy")) m$finish(msg)
      return(invisible())
    }
    if (code >= 500L) {
      # the R session ended: crash, out of memory, killed from outside
      was <- m$phase
      m$rs <- NULL
      m$phase <- "off"
      job <- m$job
      if (!is.null(job) && identical(was, "busy")) {
        m$job <- NULL
        m$drain_events(job)
        m$deliver(job, list(status = "error", crashed = TRUE, error = paste(
          "The background R session stopped while running this analysis, most likely because the computer ran out of memory",
          "(the background session holds its own copy of the data while it runs).",
          "Click the button again: this analysis then runs in the main R session, which needs less memory but cannot be cancelled."
        )))
      }
      m$crashes <- m$crashes + 1L
      if (was %in% c("starting", "loading") || m$crashes > 3L) {
        m$fail(paste("it stopped while loading the app:", vst_bg_null_or(msg$message, "unknown reason")))
        return(invisible())
      }
      m$start()
    }
    invisible()
  }

  m$finish <- function(msg) {
    job <- m$job
    m$job <- NULL
    m$phase <- "idle"
    if (is.null(job)) return(invisible())
    m$drain_events(job)
    outcome <- if (!is.null(msg$error)) {
      list(status = "error", error = vst_bg_error_text(msg$error))
    } else {
      m$read_back(job)
    }
    m$deliver(job, outcome)
    rm(outcome)
    gc(verbose = FALSE)
    # a background session ended to make room for the result starts again now
    if (is.null(m$rs) && identical(m$phase, "off") && !m$closed) m$start() else m$recycle_if_large()
    invisible()
  }

  # Ends the background R session (its memory goes back to the system at once)
  # without starting a new one yet.
  m$release_worker <- function() {
    if (is.null(m$rs)) return(invisible(FALSE))
    try(m$rs$kill_tree(), silent = TRUE)
    m$rs <- NULL
    m$phase <- "off"
    invisible(TRUE)
  }

  # Takes the result over from the background session. This session needs as
  # much free memory again as the result is large, while the background
  # session still holds the memory the analysis used (the system does not
  # always take it back, Windows in particular). For a large result the
  # background session is therefore ended first - the result is already on
  # disk - and started again afterwards. If memory still runs out, the step
  # runs in this R session the next time (vst_bg$main_only), which needs less
  # memory than the two sessions together.
  #   options(vstdavis.bg_free_before_read_mb = ...)  result size (MB) from
  #   which the background session is ended first; 256 by default.
  m$read_back <- function(job) {
    size_mb <- suppressWarnings(as.numeric(file.size(job$result_file)) / 1024^2)
    size_text <- if (length(size_mb) && is.finite(size_mb)) {
      if (exists("davis_memory_text", mode = "function")) davis_memory_text(size_mb) else paste(round(size_mb), "MB")
    } else NULL
    limit <- suppressWarnings(as.numeric(getOption("vstdavis.bg_free_before_read_mb", 256)))
    if (!length(limit) || is.na(limit)) limit <- 256
    if (length(size_mb) && is.finite(size_mb) && size_mb >= limit && !is.null(m$rs)) {
      m$release_worker()
      note(paste0("The background R session was ended before its result (", size_text,
                  ") was taken over, so that the memory it used is free; it loads the packages again for the next analysis."), "info")
    }
    take <- function() {
      res <- vst_bg_read_result(job$result_file)
      # put this session's own objects back for the parts that did not change
      value <- vst_bg_unpack(res$value, job$refs)
      list(status = "ok", value = value, messages = res$messages)
    }
    out <- tryCatch(take(), error = function(e) e)
    if (inherits(out, "error") && vst_bg_is_memory_error(out)) {
      # free everything that can be freed and try once more
      m$release_worker()
      gc(verbose = FALSE, full = TRUE)
      out <- tryCatch(take(), error = function(e) e)
    }
    if (!inherits(out, "error")) {
      unlink(job$result_file)
      return(out)
    }
    if (vst_bg_is_memory_error(out)) {
      return(list(status = "error", main_only = TRUE, error = paste0(
        "The analysis finished, but this computer ran out of memory while its result",
        if (!is.null(size_text)) paste0(" (", size_text, ")"),
        " was taken over from the background R session (", conditionMessage(out), "). ",
        "Close programs and browser tabs you do not need and click the button again: the analysis then runs ",
        "in the main R session, which needs less memory (it cannot be cancelled there). ",
        "With Visium HD data, larger bins (16 µm instead of 8 or 2 µm) need much less memory."
      )))
    }
    list(status = "error", error = paste("The result could not be read back from the background R session:", conditionMessage(out)))
  }

  # After an analysis that left the background session much larger than when
  # it had just loaded the app, the session is replaced by a fresh one (it
  # loads the packages again while the result is being looked at): all the
  # memory it used goes back to the system at once. The limit (MB above the
  # freshly loaded session) is options(vstdavis.bg_recycle_mb = ...), 1024 by
  # default; 0 replaces it after every analysis, Inf never.
  m$recycle_if_large <- function() {
    if (m$closed || !is.null(m$job) || !identical(m$phase, "idle") || is.null(m$rs)) return(invisible(FALSE))
    limit <- suppressWarnings(as.numeric(getOption("vstdavis.bg_recycle_mb", 1024)))
    if (!length(limit) || is.na(limit)) limit <- 1024
    now <- vst_bg_worker_memory_mb(m$rs)
    base <- vst_bg_null_or(m$base_mb, NA_real_)
    if (!is.finite(now) || !is.finite(base) || now - base < limit) return(invisible(FALSE))
    extra <- if (exists("davis_memory_text", mode = "function")) davis_memory_text(now - base) else paste(round(now - base), "MB")
    note(paste0("The background R session was restarted to give back ", extra,
                " of memory; it loads the packages again for the next analysis."), "info")
    try(m$rs$kill_tree(), silent = TRUE)
    m$rs <- NULL
    m$phase <- "off"
    m$start()
    invisible(TRUE)
  }

  m$pump <- function() {
    rs <- m$rs
    if (is.null(rs)) return(invisible())
    m$drain_pipes()
    if (identical(m$phase, "busy")) m$drain_events()
    state <- tryCatch(rs$poll_process(0), error = function(e) "error")
    if (identical(state, "ready")) {
      msg <- tryCatch(rs$read(), error = function(e) list(code = 599L, message = conditionMessage(e)))
      if (!is.null(msg)) m$handle(msg)
    } else if (!isTRUE(tryCatch(rs$is_alive(), error = function(e) FALSE))) {
      m$handle(list(code = 501L, message = "the background R session stopped"))
    }
    job <- m$job
    if (!is.null(job) && identical(m$phase, "busy") && is.function(job$on_poll)) {
      try(job$on_poll(job), silent = TRUE)
    }
    invisible()
  }

  m$schedule <- function(delay = 0.3) {
    if (m$polling || m$closed) return(invisible())
    m$polling <- TRUE
    later::later(function() {
      m$polling <- FALSE
      if (m$closed) return(invisible())
      tryCatch(
        shiny::withReactiveDomain(m$session, shiny::isolate(m$pump())),
        error = function(e) message("VisiumFlow background session: ", conditionMessage(e))
      )
      if (m$phase %in% c("starting", "loading", "busy") || !is.null(m$job)) m$schedule()
    }, delay)
    invisible()
  }

  # Stops the running analysis (the background R session is ended and a new
  # one is loaded for the next analysis). Returns FALSE when nothing runs.
  m$cancel <- function() {
    job <- m$job
    if (is.null(job)) return(FALSE)
    m$job <- NULL
    if (identical(m$phase, "busy")) {
      m$drain_events(job)
      if (!is.null(m$rs)) try(m$rs$kill_tree(), silent = TRUE)
      m$rs <- NULL
      m$phase <- "off"
      m$start()
    }
    m$deliver(job, list(status = "cancelled"))
    TRUE
  }

  m$close <- function() {
    m$closed <- TRUE
    if (!is.null(m$rs)) try(m$rs$kill_tree(), silent = TRUE)
    m$rs <- NULL
    m$job <- NULL
    unlink(m$dir, recursive = TRUE)
    invisible()
  }

  m
}
