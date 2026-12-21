# VST-DAVis2-style prepare/download lifecycle, scoped to this Shiny session.
bulk_prepared <- reactiveValues(zip = NULL, object = NULL)
bulk_dir <- tempfile("MetaDAVis2_bulk_")
dir.create(bulk_dir)
session$onSessionEnded(function() unlink(bulk_dir, recursive = TRUE))
bulk_dpi <- function() {
  dpi <- suppressWarnings(as.numeric(default_if_missing(input$bulk_image_dpi, 300)))
  if (!is.finite(dpi)) dpi <- 300
  max(72, min(600, dpi))
}
bulk_set_progress <- function(state, detail, percent) {
  message <- paste(state, detail, sep = "\n")
  session$sendCustomMessage("md_bulk_progress", list(state = state, text = message, percent = percent))
  metadavis_console_event(paste("[Bulk download]", state, detail), logger = run_console)
}
bulk_sections <- reactive({
  actions <- completed_actions()
  items <- bulk_result_items()
  rows <- lapply(actions[!startsWith(actions, "action_ecology")], function(action) {
    cfg <- tracked_actions[[action]]
    selected <- Filter(function(item) identical(item$action, action), items)
    count <- sum(vapply(selected, bulk_item_output_count, integer(1)))
    if (action == "tp_action") count <- 3L
    data.frame(Section = cfg$menu, Analysis = cfg$tab, Outputs = count, Status = "Completed")
  })
  for (method in names(ecology_archive())) {
    result <- ecology_archive()[[method]]
    rows[[length(rows) + 1]] <- data.frame(Section = "Community ecology", Analysis = method,
      Outputs = length(md_ecology_figures(result)) + length(result$tables), Status = "Completed")
  }
  if (!length(rows)) return(data.frame(Section = character(), Analysis = character(), Outputs = integer(), Status = character()))
  do.call(rbind, rows)
})
output$bulk_download_summary <- renderText({
  rows <- bulk_sections()
  if (!nrow(rows)) "No completed analysis outputs are available yet." else paste(nrow(rows), "completed sections;", sum(rows$Outputs), "available outputs.")
})
output$bulk_download_table <- renderDT({
  input$refresh_bulk_download_table
  DT::datatable(bulk_sections(), rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
})
output$export_inventory <- renderText({
  actions <- completed_actions()
  items <- Filter(function(item) item$action %in% actions, bulk_result_items())
  lines <- vapply(items, function(item) {
    label <- if (item$type %in% c("plot", "plot_pages", "base_plot", "plotly"))
      paste0(item$filename_base(), " (", bulk_item_output_count(item), " image(s))") else item$type
    paste(paste(item$path, collapse = " / "), label, sep = " : ")
  }, character(1))
  if ("tp_action" %in% actions) lines <- c(lines, "shotgun_abundance.csv", "shotgun_metadata.csv", "shotgun_import_notes.txt")
  for (method in names(ecology_archive())) lines <- c(lines,
    paste0("Community_ecology/", method, "/", names(md_ecology_export_figures(ecology_archive()[[method]])), default_if_missing(input$bulk_image_type, ".jpg")),
    paste0("Community_ecology/", method, "/", names(ecology_archive()[[method]]$tables), ".csv"))
  paste(c(lines, "Always included: sessionInfo.txt, MetaDAVis2_run_log.txt, MetaDAVis2_run_log.csv, bulkExportLog.txt"), collapse = "\n")
})

bulk_ecology_dimensions <- reactive({
  runs <- ecology_archive()
  lapply(names(runs), function(method) lapply(names(md_ecology_figures(runs[[method]])), function(name)
    ecology_page_dimensions(method, name)[c("width", "height", "font")]))
})
bulk_presence_dimensions <- reactive({
  if (!"action_pangenome" %in% completed_actions()) return(NULL)
  lapply(names(md_presence_plot_labels), function(name) pangenome_dimensions(name)[c("width", "height", "font")])
})
bulk_run_changes <- reactive({
  lapply(names(tracked_actions), function(action) list(input[[action]], md_async_tick(action)()))
})
bulk_figure_settings <- reactive({
  items <- Filter(function(item) item$action %in% completed_actions(), bulk_result_items())
  lapply(items, function(item) list(width = if (is.function(item$width)) item$width(),
    height = if (is.function(item$height)) item$height(),
    font = if (is.function(item$font_size)) item$font_size()))
})
observeEvent(list(input$bulk_image_type, input$bulk_image_dpi, data_revision(), completed_actions(), ecology_archive(), bulk_ecology_dimensions(), bulk_presence_dimensions(),
  bulk_run_changes(), bulk_figure_settings(), input$phylo_show_tip, input$phylo_show_support, input$phylo_tip_size,
  input$network_label_size, input$network_node_size, input$network_label_scale, input$network_show_labels, input$select_pca3d_color_palette), {
  if (!is.null(bulk_prepared$zip)) unlink(bulk_prepared$zip)
  if (!is.null(bulk_prepared$object)) unlink(bulk_prepared$object)
  bulk_prepared$zip <- bulk_prepared$object <- NULL
  shinyjs::hide("download_bulk_wrap")
  shinyjs::hide("download_object_wrap")
}, ignoreInit = TRUE, priority = 50)

observeEvent(input$prepare_bulk, {
  file <- file.path(bulk_dir, paste0("MetaDAVis2_bulk_results_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".zip"))
  ok <- tryCatch({bulk_build_zip(file); file.exists(file)}, error = function(e) {
    bulk_set_progress("Failed", conditionMessage(e), 0)
    showNotification(conditionMessage(e), type = "error", duration = 15)
    FALSE
  })
  if (!ok) return(invisible(NULL))
  bulk_prepared$zip <- file
  shinyjs::show("download_bulk_wrap")
  session$sendCustomMessage("md_download_ready", list(id = "download_bulk_results"))
})
output$download_bulk_results <- downloadHandler(
  filename = function() if (!is.null(bulk_prepared$zip)) basename(bulk_prepared$zip) else paste0("MetaDAVis2_bulk_results_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".zip"),
  content = function(file) {
    if (!is.null(bulk_prepared$zip) && file.exists(bulk_prepared$zip)) file.copy(bulk_prepared$zip, file, overwrite = TRUE)
    else bulk_build_zip(file)
  }, contentType = "application/zip")

bulk_prepare_object <- function() {
  stage <- default_if_missing(input$bulk_object_stage, "active")
  data <- if (stage == "raw") {
    if (identical(input$analysis_mode, "taxprofiler")) tp_data() else dataInput_RA_raw()
  } else dataInput_RA_level()
  path <- file.path(bulk_dir, paste0("MetaDAVis2_", stage, "_TreeSummarizedExperiment.rds"))
  saveRDS(md_as_tse(data), path)
  path
}
observeEvent(input$prepare_object, {
  path <- tryCatch(bulk_prepare_object(), error = function(e) {
    showNotification(conditionMessage(e), type = "error", duration = 15); NULL
  })
  if (is.null(path)) return(invisible(NULL))
  bulk_prepared$object <- path
  shinyjs::show("download_object_wrap")
  session$sendCustomMessage("md_download_ready", list(id = "download_bulk_object"))
})
observeEvent(input$bulk_object_stage, {
  if (!is.null(bulk_prepared$object)) unlink(bulk_prepared$object)
  bulk_prepared$object <- NULL
  shinyjs::hide("download_object_wrap")
}, ignoreInit = TRUE, priority = 50)
output$download_bulk_object <- downloadHandler(
  filename = function() if (!is.null(bulk_prepared$object)) basename(bulk_prepared$object) else "MetaDAVis2_TreeSummarizedExperiment.rds",
  content = function(file) {
    path <- bulk_prepared$object
    if (is.null(path) || !file.exists(path)) path <- bulk_prepare_object()
    file.copy(path, file, overwrite = TRUE)
  })
