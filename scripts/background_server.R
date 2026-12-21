# Session-local bridge between the VST-style worker manager and eventReactive.
md_async <- new.env(parent = emptyenv())
md_async$ticks <- list(); md_async$done <- list(); md_async$last <- list(); md_async$manager <- NULL
md_async_tick <- function(key) {
  if (is.null(md_async$ticks[[key]])) md_async$ticks[[key]] <- reactiveVal(0L)
  md_async$ticks[[key]]
}
md_async_enabled <- function() !is.null(md_async$manager) && isTRUE(md_async$manager$enabled())
md_async_pending <- function() stop(structure(list(message = "", call = NULL),
  class = c("md_async_pending", "shiny.silent.error", "validation", "error", "condition")))
md_bg_format_elapsed <- function(seconds) {
  seconds <- max(0, round(seconds))
  if (seconds < 60) return(paste0(seconds, " s"))
  if (seconds < 3600) return(sprintf("%d min %02d s", seconds %/% 60, seconds %% 60))
  sprintf("%d h %02d min", seconds %/% 3600, (seconds %% 3600) %/% 60)
}

if (md_bg_available()) {
  md_async$manager <- md_bg_manager(session, normalizePath(getwd()), normalizePath("scripts/bg_jobs.R"),
    relay = function(types, lines) {
      for (i in seq_along(lines)) metadavis_console_write(lines[i], type = types[i], logger = run_console, flush = FALSE)
      metadavis_console_send(run_console)
    })
  md_async$manager$on_note <- function(text, type) {
    metadavis_console_event(paste("[Background]", text), type = type, logger = run_console)
    run_state$current_timestamp <- Sys.time()
  }
  md_async$manager$on_busy <- function(busy) {
    for (id in names(tracked_actions)) shinyjs::toggleState(id, condition = !busy)
    shinyjs::toggleState("cancel_job", condition = busy)
  }
  md_async$manager$start()
  session$onSessionEnded(function() md_async$manager$close())
}

# A completion tick lets an eventReactive receive a result without another click.
eventReactive <- function(eventExpr, valueExpr, ...) {
  env <- parent.frame(); ev <- substitute(eventExpr)
  event_fn <- eval(call("function", NULL, ev), env)
  value_fn <- eval(call("function", NULL, substitute(valueExpr)), env)
  if (!is.call(ev) || !identical(ev[[1]], as.name("$")) || !identical(ev[[2]], as.name("input")))
    return(shiny::eventReactive(event_fn(), value_fn(), ...))
  key <- as.character(ev[[3]])
  tick <- md_async_tick(key)
  shiny::eventReactive({tick(); event_fn()}, {
    done <- md_async$done[[key]]
    md_async$done[[key]] <- NULL
    if (!is.null(done)) {
      if (identical(done$status, "ok")) return(done$value)
      if (identical(done$status, "cancelled")) {
        previous <- md_async$last[[key]]
        if (!is.null(previous) && identical(previous$revision, isolate(data_revision()))) return(previous$value)
      }
      validate(need(FALSE, if (identical(done$status, "cancelled")) "Analysis cancelled." else done$error))
    }
    tryCatch(value_fn(), md_async_pending = function(e) {
      previous <- md_async$last[[key]]
      if (!is.null(previous) && identical(previous$revision, isolate(data_revision()))) return(previous$value)
      req(FALSE)
    })
  }, ...)
}

md_async_payload <- function(runner, action_id) {
  body <- body(runner)
  input_ids <- character()
  walk <- function(x) {
    if (!is.call(x)) return(invisible(NULL))
    if (identical(x[[1]], as.name("$")) && identical(x[[2]], as.name("input"))) {
      input_ids <<- c(input_ids, as.character(x[[3]])); return(invisible(NULL))
    }
    parts <- as.list(x)[-1]
    for (i in seq_along(parts)) {
      if (!identical(parts[[i]], quote(expr = ))) walk(parts[[i]])
    }
  }
  walk(body)
  input_ids <- unique(input_ids)
  if (any(grepl("api_key|apikey|password|secret|token", input_ids, ignore.case = TRUE))) stop("Secret-bearing analyses must run in the main R session.")
  inputs <- stats::setNames(lapply(input_ids, function(id) isolate(input[[id]])), input_ids)
  globals <- codetools::findGlobals(runner, merge = FALSE)
  snapshots <- list()
  # findGlobals also sees calls inside branches that this workflow never runs.
  # Reading an inactive workflow's eventReactive would require a second import
  # and fail QC/ecology even though the selected workflow already has valid data.
  workflow <- if (identical(action_id, "tp_action")) "taxprofiler" else if (identical(action_id, "action_level")) "s16" else isolate(input$analysis_mode)
  sources <- c("dataInput_RA_level", if (identical(workflow, "taxprofiler"))
    c("tp_data", "tp_available", "tp_metadata_path") else "dataInput_RA_raw")
  for (name in intersect(globals$functions, sources)) {
    snapshots[name] <- list(get(name, envir = environment(runner), inherits = TRUE)())
  }
  variables <- list()
  for (name in setdiff(globals$variables, "input")) {
    value <- get(name, envir = environment(runner), inherits = TRUE)
    if (is.environment(value) || is.function(value)) stop("Unsupported background input: ", name)
    variables[name] <- list(value)
  }
  list(body = body, inputs = inputs, values = snapshots, variables = variables,
       label = tracked_actions[[action_id]]$task)
}

run_with_tracking_bg <- function(action_id, runner) {
  manager <- md_async$manager
  if (manager$busy()) {
    showNotification("An analysis is already running. Wait or use Cancel running analysis in Run Log.", type = "warning", duration = 5)
    md_async_pending()
  }
  cfg <- tracked_actions[[action_id]]
  params <- collect_parameters(cfg$params)
  run_id <- isolate(run_state$counter) + 1L
  run_state$counter <- run_id
  revision <- isolate(data_revision())
  fail <- function(message) {
    mark_action_incomplete(action_id)
    set_current_run_state("Failed", cfg$menu, cfg$tab, message, params)
    append_run_log("Failed", cfg$menu, cfg$tab, message, params, run_id)
    append_console(cfg$tab, message)
    showNotification(message, type = "error", duration = 15)
    validate(need(FALSE, message))
  }
  built <- tryCatch({
    check_analysis_inputs(action_id, cfg)
    md_async_payload(runner, action_id)
  }, error = function(e) e)
  if (inherits(built, "error")) {
    detail <- conditionMessage(built)
    if (!nzchar(detail)) detail <- "Load data for the selected workflow before running this analysis."
    fail(detail)
  }
  job <- new.env(parent = emptyenv())
  job$label <- cfg$task; job$action <- action_id; job$revision <- revision
  job$job_file <- tempfile("job_", manager$dir, fileext = ".rds")
  saveRDS(built, job$job_file, compress = FALSE)
  Sys.chmod(job$job_file, "0600")
  progress <- shiny::Progress$new(session, min = 0, max = 1)
  progress$set(message = paste(cfg$menu, cfg$tab, sep = " - "), detail = "Preparing the inputs...", value = 0.05)
  set_current_run_state("Loading", cfg$menu, cfg$tab, "Preparing the background analysis...", params)
  append_run_log("Submitted", cfg$menu, cfg$tab, "Submitted to the background R session.", params, run_id)
  job$on_progress <- function(detail) {
    progress$set(detail = detail)
    set_current_run_state("Running", cfg$menu, cfg$tab, detail, params)
  }
  last_update <- 0
  job$on_poll <- function(job) {
    now <- as.numeric(Sys.time())
    if (now - last_update < 1) return(invisible(NULL))
    last_update <<- now
    elapsed <- now - as.numeric(if (is.null(job$run_started)) Sys.time() else job$run_started)
    fraction <- 0.1 + 0.85 * (1 - exp(-elapsed / 240))
    step <- trimws(sub("^\\s*[>+]\\s*", "", if (is.null(job$last_cmd)) "" else job$last_cmd))
    detail <- if (nzchar(step)) paste0("Running: ", substr(step, 1, 90)) else "Running in the background R session..."
    detail <- paste0(detail, " (", md_bg_format_elapsed(elapsed), ")")
    progress$set(value = fraction, detail = detail)
    run_state$current_message <- detail
  }
  job$on_done <- function(outcome) {
    progress$close()
    if (identical(outcome$status, "ok") && !identical(revision, isolate(data_revision()))) outcome <- list(status = "cancelled")
    if (identical(outcome$status, "ok")) {
      for (script in outcome$scripts) base::source(script, local = globalenv())
      if (action_id %in% c("action_level", "tp_action")) invalidate_analysis_results(keep_input = FALSE)
      result_revision[[action_id]] <- isolate(data_revision())
      md_async$last[[action_id]] <- list(value = outcome$value, revision = isolate(data_revision()))
      if (startsWith(action_id, "action_ecology")) {
        method <- outcome$value$method
        archive <- isolate(ecology_archive()); archive[[method]] <- outcome$value; ecology_archive(archive)
      }
      mark_action_completed(action_id)
      message <- paste(cfg$task, "completed successfully.")
      set_current_run_state("Completed successfully", cfg$menu, cfg$tab, message, params)
      append_run_log("Completed successfully", cfg$menu, cfg$tab, message, params, run_id)
      showNotification(message, type = "message", duration = 5)
    } else if (identical(outcome$status, "cancelled")) {
      message <- "Cancelled. Results from earlier completed runs were kept."
      set_current_run_state("Cancelled", cfg$menu, cfg$tab, message, params)
      append_run_log("Cancelled", cfg$menu, cfg$tab, message, params, run_id)
    } else {
      mark_action_incomplete(action_id)
      message <- paste(cfg$task, "failed:", outcome$error)
      set_current_run_state("Failed", cfg$menu, cfg$tab, message, params)
      append_run_log("Failed", cfg$menu, cfg$tab, message, params, run_id)
      showNotification(message, type = "error", duration = 15)
    }
    append_console(cfg$tab, message)
    md_async$done[[action_id]] <- outcome
    tick <- md_async_tick(action_id); tick(isolate(tick()) + 1L)
  }
  tryCatch(manager$submit(job), error = function(e) {progress$close(); fail(conditionMessage(e))})
  md_async_pending()
}

observeEvent(input$cancel_job, {
  if (md_async_enabled() && md_async$manager$busy()) md_async$manager$cancel()
}, ignoreInit = TRUE, priority = 1000)
observeEvent(data_revision(), {
  if (md_async_enabled() && md_async$manager$busy() && !identical(md_async$manager$job$revision, data_revision())) md_async$manager$cancel()
}, ignoreInit = TRUE, priority = 100)
output$background_status <- renderText({
  run_state$current_status
  run_state$current_timestamp
  if (md_async_enabled()) "Stops the running background analysis. Results from earlier runs stay on the pages."
  else "Background execution is disabled or unavailable; cancellation is not available in the main R session."
})
