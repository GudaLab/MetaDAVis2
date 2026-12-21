# Sourced inside server(): every object and result belongs to this Shiny session.
tracked_actions$tp_action <- list(menu = "Whole metagenome", tab = "Load taxprofiler / MEGAN results", task = "Whole-metagenome profile import",
  params = c("tp_source", "tp_profile", "tp_file", "tp_meta", "tp_format", "tp_rank", "tp_group", "tp_abundance"))
tracked_actions$action_ecology <- list(menu = "Community ecology", tab = "Community ecology", task = "Community ecology analysis",
  params = c("ecology_method", "core_detection", "core_prevalence", "ecology_distance", "ecology_pseudocount", "ecology_covariates", "ecology_strata", "ecology_permutations", "dmm_k", "dmm_top", "simper_group1", "simper_group2", "simper_permutations", "simper_top", "compare_reference", "compare_distance", "compare_permutations"))

tp_example_root <- file.path("www", "example_data", "taxprofiler", "GSE113540")
tp_available <- reactive({
  if (identical(input$tp_source, "megan_example")) return(data.frame(label = "MEGAN / whole-metagenome example", file = normalizePath("www/example_data/Megan_WGS_output.tsv"), format = "megan", abundance_type = "counts"))
  catalog <- tp_discover(tp_example_root)
  reference <- tp_profile_catalog()
  match_id <- match(basename(catalog$file), reference$id)
  known <- !is.na(match_id)
  catalog$label[known] <- reference$label[match_id[known]]
  catalog
})
observeEvent(tp_available(), {
  profiles <- tp_available()
  preferred <- which(grepl("/metaphlan/", profiles$file))[1]
  updateSelectInput(session, "tp_profile", choices = stats::setNames(profiles$file, profiles$label),
    selected = if (length(preferred) && !is.na(preferred)) profiles$file[preferred] else head(profiles$file, 1))
  reference <- profiles$file[grepl("/sylph/", profiles$file)]
  updateSelectInput(session, "compare_reference", choices = stats::setNames(profiles$file, profiles$label),
    selected = if (length(reference)) reference[1] else head(profiles$file, 1))
}, ignoreInit = FALSE)

tp_metadata_path <- reactive({
  if (identical(input$tp_source, "example")) return(file.path(tp_example_root, "metadata.tsv"))
  if (identical(input$tp_source, "megan_example")) return("www/example_data/Megan_WGS_metadata.tsv")
  if (!is.null(input$tp_meta)) return(input$tp_meta$datapath)
  NULL
})
observeEvent(tp_metadata_path(), {
  path <- tp_metadata_path()
  req(path)
  fields <- tryCatch(names(tp_read_table(path))[-1], error = function(e) character())
  preferred <- fields[tolower(fields) == "condition"]
  previous <- isolate(input$tp_group)
  selected <- if (isTRUE(previous %in% fields)) previous else if (length(preferred)) preferred[1] else head(fields, 1)
  updateSelectInput(session, "tp_group", choices = fields, selected = selected)
})

tp_data <- eventReactive(input$tp_action, {
  run_with_tracking("tp_action", function() {
    if (!isTRUE(input$tp_source %in% c("example", "megan_example", "upload"))) stop("Choose a bundled example or upload a merged table.")
    metadata <- tp_metadata_path()
    if (is.null(metadata)) stop("Upload matching sample metadata, or choose a bundled example.")
    if (identical(input$tp_source, "upload")) {
      if (is.null(input$tp_file)) stop("Upload a merged profile table.")
      profile <- input$tp_file$datapath
      spec <- tp_upload_spec(input$tp_format, abundance_type = input$tp_abundance)
      format <- spec$format
      scale <- spec$abundance_type
      label <- paste(spec$profiler, input$tp_file$name, sep = " / ")
      taxonomy <- if (!is.null(input$tp_taxonomy)) input$tp_taxonomy$datapath else NULL
    } else if (identical(input$tp_source, "megan_example")) {
      profile <- "www/example_data/Megan_WGS_output.tsv"; format <- "megan"; scale <- "counts"
      label <- "MEGAN / whole-metagenome example"; taxonomy <- NULL
    } else {
      available <- tp_available()
      row <- available[match(input$tp_profile, available$file), , drop = FALSE]
      if (!nrow(row) || is.na(row$file)) stop("Select a bundled profiler / database.")
      profile <- row$file; format <- row$format; scale <- row$abundance_type; label <- row$label
      taxonomy <- file.path(tp_example_root, "taxonomy.tsv")
    }
    imported <- tp_import(profile, metadata, format, input$tp_rank, scale, taxonomy,
                           group = input$tp_group, profiler = label)
    # A new dataset invalidates the export inventory of earlier analysis runs.
    completed_actions(character())
    imported
  })
})
output$tp_profiles <- renderDT({
  table <- tp_available()[, c("label", "format", "abundance_type"), drop = FALSE]
  DT::datatable(table, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
})
output$tp_summary <- renderText({
  d <- tp_data()
  paste(c(d[[1]], d[[2]], d$import_notes), collapse = "\n")
})
output$tp_preview <- renderDT(DT::datatable(tp_data()[[4]], options = list(pageLength = 10, scrollX = TRUE)))
output$tp_metadata <- renderDT(DT::datatable(tp_data()[[9]], rownames = FALSE, options = list(scrollX = TRUE)))
output$tp_sample_map <- renderDT(DT::datatable(tp_data()$sample_map, rownames = FALSE, options = list(scrollX = TRUE)))
output$tp_download_abundance <- downloadHandler(filename = function() "MetaDAVis2_abundance.csv",
  content = function(file) write.csv(tp_data()[[4]], file))

observeEvent(input$home_go_start, {
  updateTabItems(session, "main_navbar", if (identical(input$analysis_mode, "taxprofiler")) "tp_upload" else "upload")
})
observeEvent(input$home_go_example, {
  updateRadioButtons(session, "analysis_mode", selected = "s16")
  updateSelectInput(session, "select_file_type", selected = "example_16s")
  session$onFlushed(function() updateTabItems(session, "main_navbar", "upload"), once = TRUE)
})
observeEvent(input$home_go_shotgun, {
  updateRadioButtons(session, "analysis_mode", selected = "taxprofiler")
  updateRadioButtons(session, "tp_source", selected = "example")
  session$onFlushed(function() updateTabItems(session, "main_navbar", "tp_upload"), once = TRUE)
})
observeEvent(input$home_go_manual, updateTabItems(session, "main_navbar",
  if (identical(input$analysis_mode, "taxprofiler")) "manual_wmtp" else "manual_16s"))
base::source("scripts/ecology_controls_server.R", local = TRUE)

base::source("scripts/ecology_runner_server.R", local = TRUE)

observeEvent(ecology_result(), updateSelectInput(session, "ecology_table_name", choices = names(ecology_result()$tables)))
observeEvent(ecology_result(), {
  for (table_name in names(ecology_result()$tables)) local({
    name <- table_name
    output[[paste0("ecology_table__", name)]] <- renderDT(DT::datatable(ecology_result()$tables[[name]], options = list(scrollX = TRUE, pageLength = 15)))
    output[[paste0("ecology_download__", name)]] <- downloadHandler(filename = function() paste0("MetaDAVis2_", name, ".csv"),
      content = function(file) write.csv(ecology_result()$tables[[name]], file, row.names = TRUE))
  })
})
output$ecology_tables <- renderUI({
  result <- ecology_result()
  tagList(lapply(names(result$tables), function(name) fluidRow(
    shinydashboard::box(width = 12, title = tools::toTitleCase(gsub("_", " ", name)), status = "success", solidHeader = TRUE, collapsible = TRUE,
      downloadButton(paste0("ecology_download__", name), "Download CSV"),
      DTOutput(paste0("ecology_table__", name))))))
})
output$ecology_summary <- renderText(ecology_result()$summary)
output$ecology_plot <- renderPlot(ecology_result()$plot)
output$ecology_table <- renderDT({
  req(input$ecology_table_name %in% names(ecology_result()$tables))
  DT::datatable(ecology_result()$tables[[input$ecology_table_name]], options = list(scrollX = TRUE, pageLength = 15))
})
output$ecology_download_figure <- downloadHandler(
  filename = function() paste0("MetaDAVis2_ecology", md_default(input$ecology_image, ".jpg")),
  content = function(file) ggplot2::ggsave(file, ecology_result()$plot, device = sub("^\\.", "", md_default(input$ecology_image, ".jpg")), width = 8, height = 8, dpi = 300, limitsize = FALSE))
output$ecology_download_tables <- downloadHandler(filename = function() "MetaDAVis2_ecology_tables.zip", content = function(file) {
  folder <- tempfile("ecology_"); dir.create(folder); on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  tables <- ecology_result()$tables
  for (name in names(tables)) write.csv(tables[[name]], file.path(folder, paste0(name, ".csv")), row.names = TRUE)
  zip::zipr(file, list.files(folder, full.names = TRUE), root = folder)
})
output$download_tse <- downloadHandler(filename = function() "MetaDAVis2_TreeSummarizedExperiment.rds",
  content = function(file) saveRDS(md_as_tse(dataInput_RA_level()), file))
base::source("scripts/ecology_pages_server.R", local = TRUE)
output$package_status <- renderDT(DT::datatable(md_package_status(), rownames = FALSE, options = list(scrollX = TRUE)))

# The VST-DAVis2 Run Log page consumes these outputs.
output$run_log_current_section <- renderText(run_state$current_menu)
output$run_log_current_action <- renderText(run_state$current_tab)
output$run_log_current_status <- renderText(run_state$current_status)
output$run_log_current_started <- renderText(run_state$started_at)
output$run_log_current_finished <- renderText(run_state$finished_at)
output$run_log_current_detail <- renderText(run_state$current_message)
output$run_log_latest_params <- renderText(paste(run_state$current_parameters, collapse = "\n"))
output$run_log_progress_ui <- renderUI({
  running <- run_state$current_status %in% c("Loading", "Running")
  pct <- if (running) 50 else if (run_state$current_status == "Completed successfully") 100 else 0
  div(class = "progress", div(class = paste("progress-bar", if (running) "progress-bar-striped active" else "progress-bar-success"),
      role = "progressbar", `aria-valuenow` = pct, `aria-valuemin` = 0, `aria-valuemax` = 100,
      style = paste0("width:", pct, "%;"), if (running) "Running" else run_state$current_status))
})
md_history_table <- reactive({
  entries <- run_history()
  if (!length(entries)) return(data.frame(Time = character(), Run = integer(), Section = character(), Action = character(), Status = character(), Parameters = character(), Message = character()))
  do.call(rbind, lapply(entries, function(e) data.frame(Time = format_timestamp(e$timestamp), Run = e$run_id,
    Section = e$menu, Action = e$tab, Status = e$status, Parameters = paste(e$parameters, collapse = "\n"), Message = e$message)))
})
output$run_log_table <- renderDT(DT::datatable(md_history_table(), rownames = FALSE, selection = "single",
  options = list(pageLength = 15, scrollX = TRUE)))
selected_history <- reactive({
  table <- md_history_table(); i <- input$run_log_table_rows_selected
  if (!length(i)) i <- 1L
  table[head(i, 1), , drop = FALSE]
})
output$run_log_selected_params <- renderText(selected_history()$Parameters)
output$run_log_selected_message <- renderText(selected_history()$Message)
output$download_run_log <- downloadHandler(filename = function() "MetaDAVis2_run_log.csv", content = function(file) write.csv(md_history_table(), file, row.names = FALSE))
output$run_console_download <- downloadHandler(filename = function() "MetaDAVis2_run_log.txt", content = function(file) {
  metadavis_console_flush(run_console)
  file.copy(run_console$path, file, overwrite = TRUE)
})

# Record every button click; only configured analysis parameters are logged.
# Password/key fields are never read by this observer.
button_index <- rbind(metadavis_ui_index(), metadavis_ui_index("scripts/metadavis2_ui.R"))
for (button_id in button_index$id[button_index$kind == "button"]) local({
  id <- button_id
  observeEvent(input[[id]], {
    label <- button_index$label[match(id, button_index$id)]
    metadavis_console_event(paste0("[Click] ", label, " (", id, ")"), type = "click", logger = run_console)
  }, ignoreInit = TRUE, priority = 100)
})
