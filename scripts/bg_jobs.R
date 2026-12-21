# =============================================================================
# scripts/bg_jobs.R
#
# Background analyses for MetaDAVis2.
#
# Every browser session gets its own private R session (callr). Analyses run
# there, so the app stays responsive while they run and a run can be stopped
# with "Cancel running analysis" on the Run Log page. The background session
# loads the app (global.R) as soon as the browser session opens. An early
# analysis waits in the queue until package loading finishes.
#
#   main process  md_bg_manager(): starts the background session, sends it one
#                 job at a time, shows its console lines in the Run Log live
#                 console and hands the result back to the page.
#   background    md_bg_worker_init() loads the app; md_bg_worker_run() runs
#                 one analysis function.
#
# The job (function name, argument values, scripts to source) travels in an
# uncompressed RDS file instead of callr's argument list: callr passes its
# arguments through do.call(). Keeping the input data in files also keeps the
# worker command and log readable.
#
# To run every analysis in the main R session instead (no Cancel button), set
#   options(metadavis.background = FALSE)
# or the environment variable METADAVIS_BACKGROUND=false before starting the app.
# =============================================================================

md_bg_null_or <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# Background R session side
# ---------------------------------------------------------------------------

# Loads the app into the background R session: global.R (packages, helpers,
# Run Log console) and the example-data helpers the upload step uses.
md_bg_worker_init <- function(app_dir) {
  started <- Sys.time()
  Sys.setenv(METADAVIS_WORKER = "true", METADAVIS_WORKERS = "1", METADAVIS_BACKGROUND = "false")
  setwd(app_dir)
  source(file.path(app_dir, "global.R"), local = globalenv())
  list(pid = Sys.getpid(), seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1))
}

# Run Log logger for the background session. The live-console lines are
# appended to `events_file` ("type<TAB>text" per line); the main process reads
# them while the analysis runs and shows them in the Run Log.
md_bg_worker_logger <- function(events_file) {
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
      t <- vapply(entries, function(e) as.character(md_bg_null_or(e$t, "out"))[1], character(1))
      x <- vapply(entries, function(e) as.character(md_bg_null_or(e$x, ""))[1], character(1))
      x <- gsub("[\r\n\t]", " ", x)
      cat(paste0(t, "\t", x, "\n"), file = events_file, append = TRUE, sep = "")
      invisible(NULL)
    }
  )
  logger
}

# Runs one analysis: sources its scripts (echoed in the Run Log like in the
# main session), calls the analysis function and saves the result.
md_bg_worker_run <- function(job_file, events_file, result_file) {
  job <- readRDS(job_file)
  unlink(job_file)
  env <- new.env(parent = globalenv())
  env$input <- job$inputs
  for (name in names(job$variables)) assign(name, job$variables[[name]], env)
  for (name in names(job$values)) {
    value <- job$values[[name]]
    assign(name, local({snapshot <- value; function() snapshot}), env)
  }
  env$completed_actions <- function(...) invisible(NULL)
  env$ecology_archive <- function(...) list()
  scripts <- character()
  env$source <- function(file, local = FALSE, ...) {
    scripts <<- unique(c(scripts, file))
    # Plot objects can retain their function's enclosing environment. Keep
    # sourced functions outside the job frame so serializing a plot does not
    # traverse the still-running job and its result-writing promises.
    metadavis_source(file, local = globalenv(), ...)
  }
  logger <- md_bg_worker_logger(events_file)
  grDevices::pdf(NULL, width = 7, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)
  runner <- eval(call("function", NULL, job$body), env)
  value <- metadavis_capture(runner(), label = job$label, call = job$body, caller = env, logger = logger)
  saveRDS(list(value = value, messages = character(), scripts = scripts), result_file, compress = FALSE)
  TRUE
}

# ---------------------------------------------------------------------------
# Main process side
# ---------------------------------------------------------------------------

# Reads the result the background session wrote. On Windows a virus scanner
# can hold a new file for a moment ("cannot open the connection"), so it is
# tried again for a few seconds; the error then names the reason.
md_bg_read_result <- function(path, tries = 12L, wait = 0.5) {
  reason <- ""
  for (i in seq_len(tries)) {
    if (file.exists(path)) {
      res <- tryCatch(
        withCallingHandlers(readRDS(path), warning = function(w) {
          reason <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }),
        error = function(e) {
          reason <<- paste(c(conditionMessage(e), if (nzchar(reason)) paste0("(", reason, ")")), collapse = " ")
          NULL
        }
      )
      if (!is.null(res)) return(res)
    } else {
      reason <- "the result file was not found"
    }
    Sys.sleep(wait)
  }
  stop(reason, call. = FALSE)
}

md_bg_available <- function() {
  if (identical(tolower(Sys.getenv("METADAVIS_WORKER")), "true")) return(FALSE)
  if (identical(tolower(Sys.getenv("METADAVIS_BACKGROUND")), "false")) return(FALSE)
  if (isFALSE(getOption("metadavis.background", TRUE))) return(FALSE)
  all(vapply(c("callr", "processx", "later"), requireNamespace, logical(1), quietly = TRUE))
}

# Plain message of an error from the background session (callr wraps it as
# "in callr subprocess. Caused by error in ...").
md_bg_error_text <- function(e) {
  while (inherits(e, "callr_error") && inherits(e$parent, "condition")) e <- e$parent
  msg <- tryCatch(conditionMessage(e), error = function(x) "The analysis failed.")
  msg <- gsub("\033\\[[0-9;]*m", "", paste(msg, collapse = "\n"))
  msg <- trimws(sub("^!\\s*", "", msg))
  if (!nzchar(msg)) msg <- "The analysis failed."
  msg
}

# One background R session per browser session.
#   session     Shiny session (its token names the job folder)
#   app_dir     app folder (global.R)
#   bg_file     this file (sourced into the background session)
#   relay       function(types, lines): live-console lines from a job
md_bg_manager <- function(session, app_dir, bg_file, relay = NULL) {
  m <- new.env(parent = emptyenv())
  token <- gsub("[^A-Za-z0-9]", "", as.character(md_bg_null_or(session$token, "local")))
  m$session <- session
  m$app_dir <- app_dir
  m$bg_file <- bg_file
  m$relay <- relay
  m$dir <- file.path(tempdir(), "MetaDAVis2_background", paste0(substr(token, 1, 12), "_", format(Sys.time(), "%H%M%S")))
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
          env = c(TERM = "dumb", METADAVIS_WORKER = "true", METADAVIS_SKIP_OPTIONAL_INSTALL = "true", METADAVIS_WORKERS = "1",
                  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
                  BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1",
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

  # job: environment with label, job_file,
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
        function(job_file, events_file, result_file) md_bg_worker_run(job_file, events_file, result_file),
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
        error = function(e) message("MetaDAVis2: could not deliver a background result: ", conditionMessage(e))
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
    code <- suppressWarnings(as.integer(md_bg_null_or(msg$code, 0L)))
    if (is.na(code)) code <- 0L
    if (code == 201L) {
      m$phase <- "loading"
      ok <- tryCatch({
        m$rs$call(
          function(bg_file, app_dir) {
            source(bg_file, local = globalenv())
            md_bg_worker_init(app_dir)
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
          m$fail(paste("loading the app failed:", md_bg_error_text(msg$error)))
          return(invisible())
        }
        m$phase <- "idle"
        m$crashes <- 0L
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
        m$fail(paste("it stopped while loading the app:", md_bg_null_or(msg$message, "unknown reason")))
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
      list(status = "error", error = md_bg_error_text(msg$error))
    } else {
      tryCatch({
        res <- md_bg_read_result(job$result_file)
        unlink(job$result_file)
        value <- res$value
        list(status = "ok", value = value, messages = res$messages, scripts = res$scripts)
      }, error = function(e) list(status = "error", error = paste("The result could not be read back from the background R session:", conditionMessage(e))))
    }
    m$deliver(job, outcome)
    gc(verbose = FALSE)
    invisible()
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
        error = function(e) message("MetaDAVis2 background session: ", conditionMessage(e))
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
