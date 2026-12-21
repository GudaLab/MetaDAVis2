# =============================================================================
# scripts/run_console_log.R
#
# Live run log / console capture for MetaDAVis2.
#
# Every Shiny session gets its own plain-text log file. The log records:
#   * navigation between menus and sub-tabs, and every button click
#     (with the selected parameters when an analysis is submitted),
#   * the R commands the app runs for an analysis: the source() call, the
#     analysis function call with its argument values, and each step inside
#     the analysis function ("> " lines),
#   * everything those commands print to the R / RStudio console: printed
#     output, messages, warnings and errors.
#
# Lines are streamed to the browser while the analysis is still running and
# shown in the "Run Log" tab. Console output is teed, not redirected, so it
# still appears in the RStudio console as before.
# =============================================================================

.metadavis_console <- new.env(parent = emptyenv())
.metadavis_console$depth <- 0L         # > 0 while a capture is active
.metadavis_console$logger <- NULL      # logger of the active capture
.metadavis_console$tc <- NULL          # text connection receiving stdout
.metadavis_console$buffer <- NULL      # environment holding the captured lines
.metadavis_console$sink_level <- NA_integer_
.metadavis_console$writing <- FALSE

metadavis_console_strip_ansi <- function(x) {
  gsub("\033\\[[0-9;]*[A-Za-z]", "", x, perl = TRUE)
}

metadavis_console_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}

# ---------------------------------------------------------------------------
# Logger lifecycle
# ---------------------------------------------------------------------------

metadavis_console_start <- function(session) {
  log_dir <- file.path(tempdir(), "MetaDAVis2_run_logs")
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

  token <- gsub("[^A-Za-z0-9]", "", as.character(session$token %||% "local"))
  logger <- new.env(parent = emptyenv())
  logger$session <- session
  logger$started <- Sys.time()
  logger$path <- file.path(
    log_dir,
    sprintf("MetaDAVis2_run_log_%s_%s.txt", format(logger$started, "%Y%m%d_%H%M%S"), substr(token, 1, 8))
  )
  logger$pending <- list()
  logger$last_send <- 0
  logger$last_error <- NULL
  file.create(logger$path, showWarnings = FALSE)

  session$userData$metadavis_console <- logger
  session$onSessionEnded(function() {
    unlink(logger$path)
  })

  shiny_version <- tryCatch(as.character(utils::packageVersion("shiny")), error = function(e) "unknown")
  metadavis_console_write(
    c(
      "==================== MetaDAVis2 run log ====================",
      paste("Session started:", format(logger$started, "%Y-%m-%d %H:%M:%S %Z")),
      paste0(R.version.string, " | ", R.version$platform, " | shiny ", shiny_version),
      "Lines starting with '>' are R commands run by the app; indented '>' lines are",
      "steps inside an analysis function. Output, messages, warnings and errors follow",
      "the command that produced them.",
      "=========================================================="
    ),
    type = "info",
    logger = logger,
    flush = TRUE
  )
  logger
}

# Logger for the code that is running now: the active capture, otherwise the
# logger of the current Shiny session.
metadavis_console_current <- function() {
  if (!is.null(.metadavis_console$logger)) {
    return(.metadavis_console$logger)
  }
  session <- tryCatch(shiny::getDefaultReactiveDomain(), error = function(e) NULL)
  if (is.null(session)) {
    return(NULL)
  }
  tryCatch(session$userData$metadavis_console, error = function(e) NULL)
}

# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

metadavis_console_send <- function(logger) {
  if (is.null(logger) || length(logger$pending) == 0) {
    return(invisible(FALSE))
  }
  entries <- logger$pending
  logger$pending <- list()
  logger$last_send <- as.numeric(Sys.time())

  session <- logger$session
  if (is.null(session)) {
    return(invisible(FALSE))
  }
  closed <- tryCatch(isTRUE(session$isClosed()), error = function(e) FALSE)
  if (closed) {
    return(invisible(FALSE))
  }

  chunk_size <- 1000L
  starts <- seq(1L, length(entries), by = chunk_size)
  for (start in starts) {
    chunk <- entries[start:min(length(entries), start + chunk_size - 1L)]
    tryCatch(
      session$sendCustomMessage("metadavis_console_append", list(entries = chunk)),
      error = function(e) NULL
    )
  }
  invisible(TRUE)
}

# type: one of "cmd", "out", "message", "warning", "error", "event", "nav",
# "success", "info". It only controls the colour in the browser.
metadavis_console_write <- function(text, type = "out", logger = metadavis_console_current(), flush = NULL) {
  if (is.null(logger) || isTRUE(.metadavis_console$writing)) {
    return(invisible(FALSE))
  }
  .metadavis_console$writing <- TRUE
  on.exit(.metadavis_console$writing <- FALSE, add = TRUE)

  tryCatch(
    {
      text <- as.character(unlist(text, use.names = FALSE))
      text <- text[!is.na(text)]
      if (length(text) == 0) {
        return(invisible(FALSE))
      }
      # Replace invalid bytes so string functions below cannot fail.
      text <- iconv(enc2utf8(text), from = "UTF-8", to = "UTF-8", sub = "?")
      text[is.na(text)] <- ""
      lines <- unlist(strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE), use.names = FALSE)
      if (length(lines) == 0) {
        lines <- ""
      }
      lines <- metadavis_console_strip_ansi(lines)
      lines <- sub("\r+$", "", lines)
      # Progress bars redraw a line with carriage returns; keep the final state.
      lines <- sub("^.*\r", "", lines)

      cat(paste0(lines, "\n"), file = logger$path, append = TRUE, sep = "")

      too_long <- nchar(lines, type = "chars", allowNA = TRUE) > 4000
      too_long[is.na(too_long)] <- FALSE
      browser_lines <- lines
      browser_lines[too_long] <- paste0(substr(lines[too_long], 1, 4000), " ... [line truncated]")
      logger$pending <- c(logger$pending, lapply(browser_lines, function(line) list(t = type, x = line)))

      if (is.null(flush)) {
        recent <- (as.numeric(Sys.time()) - logger$last_send) < 0.1
        flush <- !(type %in% c("out", "message") && recent && length(logger$pending) < 200)
      }
      if (isTRUE(flush)) {
        metadavis_console_send(logger)
      }
      invisible(TRUE)
    },
    error = function(e) invisible(FALSE),
    warning = function(w) invisible(FALSE)
  )
}

# A timestamped line for user actions (navigation, clicks, downloads).
metadavis_console_event <- function(text, type = "event", logger = metadavis_console_current()) {
  text <- as.character(unlist(text, use.names = FALSE))
  if (length(text) == 0) {
    return(invisible(FALSE))
  }
  text[1] <- paste0("[", metadavis_console_timestamp(), "] ", text[1])
  metadavis_console_pump()
  metadavis_console_write(text, type = type, logger = logger, flush = TRUE)
}

# Moves printed output collected by the active capture into the log.
metadavis_console_pump <- function() {
  state <- .metadavis_console
  if (state$depth < 1L || is.null(state$tc) || is.null(state$logger)) {
    return(invisible(FALSE))
  }
  # Only touch the sink stack when our sink is on top (capture.output() or
  # other code may have pushed their own sink above it).
  if (!identical(sink.number(), state$sink_level)) {
    return(invisible(FALSE))
  }
  sink(type = "output")
  close(state$tc)
  lines <- state$buffer$captured
  metadavis_console_open_sink()
  if (length(lines) > 0) {
    metadavis_console_write(lines, type = "out", logger = state$logger, flush = FALSE)
  }
  invisible(TRUE)
}

metadavis_console_open_sink <- function() {
  state <- .metadavis_console
  state$buffer <- new.env(parent = baseenv())
  state$tc <- eval(quote(textConnection("captured", open = "w", local = TRUE)), state$buffer)
  sink(state$tc, split = TRUE, type = "output")
  state$sink_level <- sink.number()
  invisible(TRUE)
}

metadavis_console_close_sink <- function() {
  state <- .metadavis_console
  if (is.null(state$tc)) {
    return(character())
  }
  if (!is.na(state$sink_level)) {
    while (sink.number() >= state$sink_level) {
      sink(type = "output")
    }
  }
  try(close(state$tc), silent = TRUE)
  lines <- state$buffer$captured
  state$tc <- NULL
  state$buffer <- NULL
  state$sink_level <- NA_integer_
  if (is.null(lines)) character() else lines
}

# Writes anything still buffered (call before copying the log file).
metadavis_console_flush <- function(logger = metadavis_console_current()) {
  metadavis_console_pump()
  if (!is.null(logger)) {
    metadavis_console_send(logger)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------

metadavis_console_condition_call <- function(cond) {
  call <- tryCatch(conditionCall(cond), error = function(e) NULL)
  if (is.null(call)) {
    return("")
  }
  text <- tryCatch(paste(deparse(call, width.cutoff = 200L, nlines = 1L), collapse = " "), error = function(e) "")
  if (nchar(text) > 120) {
    text <- paste0(substr(text, 1, 117), "...")
  }
  text
}

metadavis_console_format_error <- function(cond) {
  message_text <- sub("\n+$", "", conditionMessage(cond))
  call_text <- metadavis_console_condition_call(cond)
  if (nzchar(call_text)) {
    paste0("Error in ", call_text, " : ", message_text)
  } else {
    paste0("Error: ", message_text)
  }
}

metadavis_console_format_warning <- function(cond) {
  message_text <- sub("\n+$", "", conditionMessage(cond))
  call_text <- metadavis_console_condition_call(cond)
  if (nzchar(call_text)) {
    paste0("Warning in ", call_text, " : ", message_text)
  } else {
    paste0("Warning: ", message_text)
  }
}

metadavis_console_format_seconds <- function(start_time) {
  secs <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  if (secs < 60) {
    sprintf("%.1f s", secs)
  } else {
    sprintf("%d min %02d s", as.integer(secs %/% 60), as.integer(round(secs %% 60)))
  }
}

metadavis_console_sensitive <- function(x) {
  grepl("api_key|apikey|password|secret|token", x, ignore.case = TRUE)
}

# Value of an argument written as input$id / input[["id"]], read from the
# caller's Shiny input object without creating a reactive dependency.
metadavis_console_input_value <- function(arg_expr, caller_env, arg_name = "") {
  if (!is.call(arg_expr) || length(arg_expr) != 3) {
    return(NULL)
  }
  op <- as.character(arg_expr[[1]])
  if (!op %in% c("$", "[[") || !identical(arg_expr[[2]], as.name("input"))) {
    return(NULL)
  }
  input_id <- if (is.name(arg_expr[[3]])) as.character(arg_expr[[3]]) else arg_expr[[3]]
  if (!is.character(input_id) || length(input_id) != 1) {
    return(NULL)
  }
  if (metadavis_console_sensitive(input_id) || metadavis_console_sensitive(arg_name)) {
    return("\"<hidden>\"")
  }
  input_obj <- tryCatch(get0("input", envir = caller_env, inherits = TRUE), error = function(e) NULL)
  if (!inherits(input_obj, "reactivevalues")) {
    return(NULL)
  }
  value <- tryCatch(shiny::isolate(input_obj[[input_id]]), error = function(e) NULL)
  if (is.null(value)) {
    return("NULL")
  }
  if (is.data.frame(value)) {
    if ("name" %in% names(value)) {
      return(paste0("<uploaded file(s): ", paste(value$name, collapse = ", "), ">"))
    }
    return(sprintf("<data.frame %d x %d>", nrow(value), ncol(value)))
  }
  if (is.atomic(value) && length(value) <= 25) {
    text <- tryCatch(paste(deparse(value, width.cutoff = 500L, control = "keepNA"), collapse = " "), error = function(e) NULL)
    if (!is.null(text) && nchar(text) <= 300) {
      return(text)
    }
  }
  sprintf("<%s of length %d>", class(value)[1], length(value))
}

# "> fun(arg = value, ...)" lines for an analysis function call.
metadavis_console_format_call <- function(call, caller_env) {
  # lines prepared beforehand (an analysis run in the background R session is
  # shown with the call and input values of the page that started it)
  if (is.character(call)) {
    return(call)
  }
  fun_text <- tryCatch(paste(deparse(call[[1]]), collapse = ""), error = function(e) "<function>")
  args <- as.list(call)[-1]
  if (length(args) == 0) {
    return(paste0("> ", fun_text, "()"))
  }
  arg_names <- names(args)
  if (is.null(arg_names)) {
    arg_names <- rep("", length(args))
  }
  parts <- vapply(seq_along(args), function(i) {
    if (identical(args[[i]], quote(expr = ))) {
      value_text <- ""
    } else {
      arg_expr <- args[[i]]
      value_text <- metadavis_console_input_value(arg_expr, caller_env, arg_names[i])
      if (is.null(value_text) && !is.language(arg_expr) &&
          !(is.atomic(arg_expr) && length(arg_expr) <= 25)) {
        # A value embedded in the call (e.g. via do.call); don't deparse it.
        value_text <- sprintf("<%s>", class(arg_expr)[1])
      }
      if (is.null(value_text)) {
        value_text <- tryCatch(paste(deparse(arg_expr, width.cutoff = 500L), collapse = " "), error = function(e) "<expr>")
        if (nchar(value_text) > 200) {
          value_text <- paste0(substr(value_text, 1, 197), "...")
        }
      }
    }
    if (nzchar(arg_names[i])) paste0(arg_names[i], " = ", value_text) else value_text
  }, character(1))

  if (length(parts) <= 2 && sum(nchar(parts)) < 80) {
    return(paste0("> ", fun_text, "(", paste(parts, collapse = ", "), ")"))
  }
  c(
    paste0("> ", fun_text, "("),
    paste0("+     ", parts, c(rep(",", length(parts) - 1L), ")"))
  )
}

# Echo text for one statement inside an analysis function.
metadavis_console_statement_lines <- function(stmt, depth, header = NULL, max_lines = 10L) {
  indent <- strrep("  ", depth)
  lines <- if (!is.null(header)) {
    header
  } else {
    tryCatch(deparse(stmt, width.cutoff = 100L), error = function(e) "<expression>")
  }
  if (length(lines) > max_lines) {
    hidden <- length(lines) - (max_lines - 1L)
    lines <- c(lines[seq_len(max_lines - 1L)], sprintf("    ... (%d more lines)", hidden))
  }
  prefix <- c("> ", rep("+ ", length(lines) - 1L))
  paste0(indent, prefix, lines)
}

# ---------------------------------------------------------------------------
# Capture
# ---------------------------------------------------------------------------

# Evaluates `expr`, teeing printed output to the log and recording messages,
# warnings and errors. Conditions are never muffled, so the RStudio console
# and the app's own error handling behave exactly as before. Nested calls just
# evaluate inside the outer capture.
metadavis_capture <- function(expr, label = NULL, call = NULL, caller = NULL,
                             logger = metadavis_console_current()) {
  if (is.null(logger)) {
    return(expr)
  }

  start_time <- Sys.time()
  failure <- NULL
  outermost <- .metadavis_console$depth < 1L

  if (outermost) {
    .metadavis_console$logger <- logger
    logger$last_error <- NULL
    metadavis_console_open_sink()
  }
  .metadavis_console$depth <- .metadavis_console$depth + 1L

  on.exit({
    metadavis_console_pump()
    .metadavis_console$depth <- .metadavis_console$depth - 1L
    if (outermost) {
      remaining <- metadavis_console_close_sink()
      if (length(remaining) > 0) {
        metadavis_console_write(remaining, type = "out", logger = logger, flush = FALSE)
      }
    }
    if (!is.null(label)) {
      if (is.null(failure)) {
        metadavis_console_write(
          sprintf("[%s] %s finished in %s", metadavis_console_timestamp(), label, metadavis_console_format_seconds(start_time)),
          type = "success", logger = logger, flush = TRUE
        )
      } else {
        metadavis_console_write(
          sprintf("[%s] %s stopped after %s (%s)", metadavis_console_timestamp(), label, metadavis_console_format_seconds(start_time), failure),
          type = "error", logger = logger, flush = TRUE
        )
      }
    }
    if (outermost) {
      .metadavis_console$depth <- 0L
      .metadavis_console$logger <- NULL
      metadavis_console_send(logger)
    }
  }, add = TRUE)

  if (!is.null(call)) {
    call_lines <- tryCatch(metadavis_console_format_call(call, caller), error = function(e) NULL)
    if (!is.null(call_lines)) {
      metadavis_console_pump()
      metadavis_console_write(call_lines, type = "cmd", logger = logger, flush = TRUE)
    }
  }

  if (!outermost) {
    # The outer capture records output, messages and warnings. Errors are
    # logged here too because Shiny reactives catch and re-raise them, which
    # would otherwise put the error after this step's finish line.
    return(withCallingHandlers(
      expr,
      error = function(e) {
        failure <<- metadavis_console_log_error(e, logger)
      }
    ))
  }

  withCallingHandlers(
    expr,
    message = function(m) {
      metadavis_console_pump()
      metadavis_console_write(sub("\n+$", "", conditionMessage(m)), type = "message", logger = logger)
    },
    warning = function(w) {
      metadavis_console_pump()
      metadavis_console_write(metadavis_console_format_warning(w), type = "warning", logger = logger, flush = TRUE)
    },
    error = function(e) {
      failure <<- metadavis_console_log_error(e, logger)
    }
  )
}

# Identifies an error so it is logged once even when Shiny re-raises it
# (a re-raised condition can carry extra attributes, so compare the text).
metadavis_console_error_signature <- function(e) {
  paste(class(e)[1], conditionMessage(e), metadavis_console_condition_call(e), sep = "\r")
}

# Records an error once and returns a short reason for the finish line.
metadavis_console_log_error <- function(e, logger) {
  silent <- inherits(e, "shiny.silent.error")
  reason <- if (silent) "required input not available" else "error"
  signature <- metadavis_console_error_signature(e)
  if (identical(logger$last_error, signature)) {
    return(reason)
  }
  logger$last_error <- signature
  metadavis_console_pump()
  if (silent) {
    metadavis_console_write(
      "Note: stopped because a required input or earlier result is not available yet (req()).",
      type = "warning", logger = logger, flush = TRUE
    )
  } else if (inherits(e, c("shiny.custom.error", "validation"))) {
    metadavis_console_write(paste("Note:", conditionMessage(e)), type = "warning", logger = logger, flush = TRUE)
  } else {
    metadavis_console_write(metadavis_console_format_error(e), type = "error", logger = logger, flush = TRUE)
  }
  reason
}

# Echo one statement before it runs (used by instrumented functions).
metadavis_console_echo <- function(lines) {
  logger <- metadavis_console_current()
  if (is.null(logger)) {
    return(invisible(NULL))
  }
  metadavis_console_pump()
  metadavis_console_write(lines, type = "cmd", logger = logger, flush = TRUE)
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Instrumenting analysis functions so each step is echoed like the console
# ---------------------------------------------------------------------------

.metadavis_wrapper_calls <- c("tryCatch", "withCallingHandlers", "suppressWarnings", "suppressMessages", "local")

metadavis_console_echo_call <- function(lines) {
  as.call(list(metadavis_console_echo, lines))
}

metadavis_instrument_block <- function(stmts, depth, header_lines = NULL) {
  out <- list(as.name("{"))
  if (!is.null(header_lines)) {
    out <- c(out, list(metadavis_console_echo_call(header_lines)))
  }
  for (stmt in stmts) {
    out <- c(
      out,
      list(metadavis_console_echo_call(metadavis_instrument_header(stmt, depth))),
      list(metadavis_instrument_statement(stmt, depth))
    )
  }
  as.call(out)
}

metadavis_instrument_branch <- function(branch, depth, header_lines = NULL) {
  stmts <- if (is.call(branch) && identical(branch[[1]], as.name("{"))) as.list(branch)[-1] else list(branch)
  metadavis_instrument_block(stmts, depth, header_lines)
}

metadavis_is_wrapper_call <- function(stmt) {
  is.call(stmt) && is.name(stmt[[1]]) && as.character(stmt[[1]]) %in% .metadavis_wrapper_calls &&
    length(stmt) >= 2 && is.call(stmt[[2]]) && identical(stmt[[2]][[1]], as.name("{"))
}

metadavis_is_assignment <- function(stmt) {
  is.call(stmt) && is.name(stmt[[1]]) && as.character(stmt[[1]]) %in% c("<-", "=", "<<-") && length(stmt) == 3
}

# Text echoed before a statement runs.
metadavis_instrument_header <- function(stmt, depth) {
  if (is.call(stmt) && identical(stmt[[1]], as.name("if"))) {
    cond <- paste(deparse(stmt[[2]], width.cutoff = 500L), collapse = " ")
    return(metadavis_console_statement_lines(NULL, depth, header = paste0("if (", cond, ") {")))
  }
  if (metadavis_is_wrapper_call(stmt) ||
      (metadavis_is_assignment(stmt) && metadavis_is_wrapper_call(stmt[[3]]))) {
    first_line <- tryCatch(deparse(stmt, width.cutoff = 100L)[1], error = function(e) "<expression>")
    return(metadavis_console_statement_lines(NULL, depth, header = first_line))
  }
  metadavis_console_statement_lines(stmt, depth)
}

# Statement with its nested blocks instrumented (if/else branches and blocks
# passed to tryCatch()/suppressWarnings()/... are followed step by step;
# loops are echoed once, not on every iteration).
metadavis_instrument_statement <- function(stmt, depth) {
  if (is.call(stmt) && identical(stmt[[1]], as.name("if"))) {
    stmt[[3]] <- metadavis_instrument_branch(stmt[[3]], depth + 1L)
    if (length(stmt) == 4) {
      else_branch <- stmt[[4]]
      if (is.call(else_branch) && identical(else_branch[[1]], as.name("if"))) {
        cond <- paste(deparse(else_branch[[2]], width.cutoff = 500L), collapse = " ")
        header <- metadavis_console_statement_lines(NULL, depth, header = paste0("} else if (", cond, ") {"))
        stmt[[4]] <- as.call(list(
          as.name("{"),
          metadavis_console_echo_call(header),
          metadavis_instrument_statement(else_branch, depth)
        ))
      } else {
        header <- metadavis_console_statement_lines(NULL, depth, header = "} else {")
        stmt[[4]] <- metadavis_instrument_branch(else_branch, depth + 1L, header_lines = header)
      }
    }
    return(stmt)
  }
  if (metadavis_is_wrapper_call(stmt)) {
    stmt[[2]] <- metadavis_instrument_branch(stmt[[2]], depth + 1L)
    return(stmt)
  }
  if (metadavis_is_assignment(stmt) && metadavis_is_wrapper_call(stmt[[3]])) {
    rhs <- stmt[[3]]
    rhs[[2]] <- metadavis_instrument_branch(rhs[[2]], depth + 1L)
    stmt[[3]] <- rhs
    return(stmt)
  }
  stmt
}

# Returns a wrapper that runs the function inside a capture. The original
# function still runs in its own frame under its own name, so sys.call(),
# lazy arguments and "Error in datainput_x(...)" messages are unchanged.
metadavis_make_capture_wrapper <- function(target, fn_name) {
  force(target)
  force(fn_name)
  function(...) {
    call <- sys.call()
    caller <- parent.frame()
    run_env <- new.env(parent = caller)
    assign(fn_name, target, envir = run_env)
    call[[1]] <- as.name(fn_name)
    shown <- get0(".metadavis_call_lines", envir = caller, inherits = FALSE)
    if (!is.character(shown)) shown <- call
    metadavis_capture(eval(call, run_env), label = paste0(fn_name, "()"), call = shown, caller = caller)
  }
}

metadavis_instrument_function <- function(fn, fn_name) {
  if (!is.function(fn) || is.primitive(fn) || isTRUE(attr(fn, "metadavis_instrumented"))) {
    return(fn)
  }
  original <- fn
  echoing <- tryCatch(
    {
      fn_body <- body(fn)
      stmts <- if (is.call(fn_body) && identical(fn_body[[1]], as.name("{"))) as.list(fn_body)[-1] else list(fn_body)
      body(fn) <- metadavis_instrument_block(stmts, depth = 1L)
      fn
    },
    error = function(e) original
  )
  wrapper <- metadavis_make_capture_wrapper(echoing, fn_name)
  attr(wrapper, "metadavis_instrumented") <- TRUE
  attr(wrapper, "metadavis_original") <- original
  wrapper
}

# Used by source_app_script() (global.R / server.R) in place of source(): echoes
# the command and instruments the datainput_* analysis functions the file
# defines. `display` is the path shown in the log (e.g. "scripts/go.R").
metadavis_source <- function(file, local = FALSE, display = file, ...) {
  envir <- if (isTRUE(local)) parent.frame() else if (is.environment(local)) local else globalenv()
  metadavis_console_echo(paste0("> source(\"", display, "\")"))
  result <- base::source(file, local = envir, ...)

  function_names <- tryCatch(
    {
      exprs <- parse(file, keep.source = FALSE)
      found <- vapply(exprs, function(expr) {
        if (is.call(expr) && length(expr) == 3 &&
            as.character(expr[[1]]) %in% c("<-", "=") &&
            is.name(expr[[2]]) &&
            is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) {
          as.character(expr[[2]])
        } else {
          NA_character_
        }
      }, character(1))
      unique(found[!is.na(found) & grepl("^datainput_|_summary$|_analysis$|^data_input_RA$", found)])
    },
    error = function(e) character()
  )

  for (fn_name in function_names) {
    if (exists(fn_name, envir = envir, inherits = FALSE)) {
      assign(fn_name, metadavis_instrument_function(get(fn_name, envir = envir, inherits = FALSE), fn_name), envir = envir)
    }
  }
  invisible(result)
}

# ---------------------------------------------------------------------------
# UI helpers
# ---------------------------------------------------------------------------

# Index of the inputs and buttons declared in ui.R: id, label, kind
# ("button" or "input") and the tab they sit on ("Menu > Sub-tab"). Built from
# the parsed UI code, so multi-line calls are handled.
metadavis_ui_index <- function(ui_path = "ui.R") {
  empty <- data.frame(id = character(), label = character(), kind = character(), tab = character(), stringsAsFactors = FALSE)
  exprs <- tryCatch(parse(ui_path, keep.source = FALSE, encoding = "UTF-8"), error = function(e) NULL)
  if (is.null(exprs)) {
    return(empty)
  }
  button_funs <- c("actionButton", "actionBttn", "actionLink")
  input_funs <- c(
    "selectInput", "selectizeInput", "numericInput", "textInput", "textAreaInput", "passwordInput",
    "fileInput", "sliderInput", "checkboxInput", "checkboxGroupInput", "radioButtons",
    "dateInput", "dateRangeInput", "pickerInput"
  )
  rows <- list()

  string_arg <- function(args, name, position) {
    arg_names <- names(args)
    if (is.null(arg_names)) {
      arg_names <- rep("", length(args))
    }
    value <- NULL
    if (name %in% arg_names) {
      value <- args[[which(arg_names == name)[1]]]
    } else {
      unnamed <- which(arg_names == "")
      if (length(unnamed) >= position) {
        value <- args[[unnamed[position]]]
      }
    }
    # Labels written as h5("text") / strong("text")
    text_tags <- c("h1", "h2", "h3", "h4", "h5", "h6", "strong", "b", "em", "span", "p", "HTML")
    if (is.call(value) && is.name(value[[1]]) && as.character(value[[1]]) %in% text_tags &&
        length(value) >= 2 && is.character(value[[2]])) {
      value <- value[[2]]
    }
    if (is.character(value) && length(value) == 1) value else NULL
  }

  walk <- function(x, path) {
    if (!is.call(x)) {
      return(invisible(NULL))
    }
    head <- x[[1]]
    fun_name <- if (is.name(head)) {
      as.character(head)
    } else if (is.call(head) && length(head) == 3 && as.character(head[[1]]) %in% c("::", ":::")) {
      as.character(head[[3]])
    } else {
      ""
    }
    args <- as.list(x)[-1]
    present <- vapply(seq_along(args), function(i) !identical(args[[i]], quote(expr = )), logical(1))
    args <- args[present]

    if (identical(fun_name, "tabPanel")) {
      title <- string_arg(args, "title", 1)
      if (!is.null(title)) {
        path <- c(path, title)
      }
    }
    # MetaDAVis2 dashboard pages: tabItem(tabName = "m_qc", ...) -> "Group > Page"
    if (identical(fun_name, "tabItem")) {
      tab_name <- string_arg(args, "tabName", 1)
      if (!is.null(tab_name)) {
        page <- if (exists("vst_tab_path", mode = "function")) vst_tab_path(tab_name) else tab_name
        path <- c(path, page)
      }
    }
    # A link wrapped around a button: the inner button is recorded instead.
    wraps_button <- identical(fun_name, "actionLink") && any(vapply(args, function(arg) {
      is.call(arg) && is.name(arg[[1]]) && as.character(arg[[1]]) %in% button_funs
    }, logical(1)))
    if (fun_name %in% c(button_funs, input_funs) && !wraps_button) {
      id <- string_arg(args, "inputId", 1)
      if (!is.null(id)) {
        label <- string_arg(args, "label", 2)
        rows[[length(rows) + 1]] <<- data.frame(
          id = id,
          label = if (is.null(label) || !nzchar(label)) id else label,
          kind = if (fun_name %in% button_funs) "button" else "input",
          tab = paste(path, collapse = " > "),
          stringsAsFactors = FALSE
        )
      }
    }
    for (arg in args) {
      walk(arg, path)
    }
    invisible(NULL)
  }

  for (expr in exprs) {
    walk(expr, character())
  }
  if (length(rows) == 0) {
    return(empty)
  }
  index <- do.call(rbind, rows)
  index[!duplicated(index$id), , drop = FALSE]
}

# id -> label for every button in ui.R.
metadavis_ui_button_labels <- function(ui_path = "ui.R", index = metadavis_ui_index(ui_path)) {
  buttons <- index[index$kind == "button", , drop = FALSE]
  stats::setNames(buttons$label, buttons$id)
}

# Errors raised in outputs/observers outside a capture (e.g. while drawing a
# plot) are printed by Shiny as "Warning: Error in ..."; record them too.
metadavis_shiny_error_hook <- function() {
  frame <- parent.frame()
  cond <- tryCatch(
    {
      values <- mget(ls(frame, all.names = TRUE), envir = frame, ifnotfound = list(NULL))
      found <- Filter(function(x) inherits(x, "condition"), values)
      if (length(found) > 0) found[[1]] else NULL
    },
    error = function(e) NULL
  )
  if (is.null(cond) || inherits(cond, c("shiny.silent.error", "shiny.custom.error", "validation"))) {
    return(invisible(NULL))
  }
  logger <- metadavis_console_current()
  signature <- metadavis_console_error_signature(cond)
  if (is.null(logger) || identical(logger$last_error, signature)) {
    return(invisible(NULL))
  }
  logger$last_error <- signature
  metadavis_console_write(
    paste0("[", metadavis_console_timestamp(), "] ", metadavis_console_format_error(cond)),
    type = "error", logger = logger, flush = TRUE
  )
  invisible(NULL)
}

if (is.null(getOption("shiny.error"))) {
  options(shiny.error = metadavis_shiny_error_hook)
}

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x
  }
}
