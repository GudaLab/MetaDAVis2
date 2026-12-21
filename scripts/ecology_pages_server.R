ecology_page_result <- function(method) {
  result <- ecology_archive()[[method]]
  validate(need(!is.null(result), "Run this analysis for the active dataset to see its figures and tables."))
  result
}
ecology_page_dimensions <- function(method, figure = NULL) {
  prefix <- paste0("ecology_", method)
  value <- function(field, default) {
    per_figure <- if (!is.null(figure)) input[[paste0(prefix, "_", figure, "_output_", field)]] else NULL
    md_default(per_figure, md_default(input[[paste0(prefix, "_", field)]], default))
  }
  list(width = value("width", 8), height = value("height", 8), dpi = value("dpi", 300),
    font = md_font_pct(value("font_size", md_font_size_default)),
    image = md_default(input[[paste0(prefix, "_image")]], ".jpg"))
}
for (method_name in names(md_ecology_labels)) local({
  method <- method_name; prefix <- paste0("ecology_", method)
  output[[paste0(prefix, "_data_status")]] <- renderText({
    d <- dataInput_RA_level()
    paste(ncol(d[[4]]), "samples;", nrow(d[[4]]), "taxa at", d[[6]], "rank.",
      if (identical(input$use_filtered_data, "yes")) "Using QC-filtered data." else "Using the loaded data; enable Use filtered data on Quality control to apply QC.")
  })
  output[[paste0(prefix, "_summary")]] <- renderText(ecology_page_result(method)$summary)
  output[[paste0(prefix, "_figures")]] <- renderUI({
    figures <- md_ecology_figures(ecology_page_result(method))
    tagList(lapply(names(figures), function(name) {
      settings <- isolate(ecology_page_dimensions(method, name))
      control <- paste0(prefix, "_", name, "_output_")
      fluidRow(box(width = 12,
        title = tools::toTitleCase(gsub("_", " ", name)), status = "warning", solidHeader = TRUE, collapsible = TRUE,
        withSpinner(plotOutput(paste0(prefix, "_plot_", name), height = "650px")),
        fluidRow(
          column(3, numericInput(paste0(control, "height"), "Figure height (inches, up to 49)", settings$height, min = 2, max = 49)),
          column(3, numericInput(paste0(control, "width"), "Figure width (inches, up to 49)", settings$width, min = 2, max = 49)),
          column(3, numericInput(paste0(control, "dpi"), "Figure resolution (DPI: 72 to 300)", settings$dpi, min = 72, max = 300)),
          column(3, md_font_size_input(paste0(control, "font_size"), settings$font, label = "Font size (% of default)", width = NULL))),
        downloadButton(paste0(prefix, "_download_", name), "Download plot")))
    }))
  })
  output[[paste0(prefix, "_tables")]] <- renderUI({
    result <- ecology_page_result(method)
    tagList(lapply(names(result$tables), function(name) fluidRow(box(width = 12,
      title = tools::toTitleCase(gsub("_", " ", name)), status = "success", solidHeader = TRUE, collapsible = TRUE,
      DTOutput(paste0(prefix, "_table_", name)), downloadButton(paste0(prefix, "_csv_", name), "Download as csv")))))
  })
  observeEvent(ecology_archive()[[method]], {
    result <- ecology_archive()[[method]]
    for (plot_name in names(md_ecology_figures(result))) local({
      name <- plot_name
      output[[paste0(prefix, "_plot_", name)]] <- renderPlot(md_scale_plot_text(md_ecology_figures(ecology_page_result(method))[[name]], ecology_page_dimensions(method, name)$font))
      output[[paste0(prefix, "_download_", name)]] <- downloadHandler(
        filename = function() paste0("MetaDAVis2_", method, "_", name, ecology_page_dimensions(method, name)$image),
        content = function(file) {
          settings <- ecology_page_dimensions(method, name)
          ggplot2::ggsave(file, md_scale_plot_text(md_ecology_figures(ecology_page_result(method))[[name]], settings$font), device = sub("^\\.", "", settings$image),
            width = settings$width, height = settings$height, dpi = settings$dpi, limitsize = FALSE)
        })
    })
    for (table_name in names(result$tables)) local({
      name <- table_name
      output[[paste0(prefix, "_table_", name)]] <- renderDT(DT::datatable(ecology_page_result(method)$tables[[name]], options = list(scrollX = TRUE, pageLength = 15)))
      output[[paste0(prefix, "_csv_", name)]] <- downloadHandler(filename = function() paste0(method, "_", name, ".csv"),
        content = function(file) write.csv(ecology_page_result(method)$tables[[name]], file, row.names = TRUE))
    })
  })
  output[[paste0(prefix, "_tables_zip")]] <- downloadHandler(filename = function() paste0("MetaDAVis2_", method, "_tables.zip"), content = function(file) {
    folder <- tempfile("ecology_tables_"); dir.create(folder); on.exit(unlink(folder, recursive = TRUE), add = TRUE)
    tables <- ecology_page_result(method)$tables
    for (name in names(tables)) write.csv(tables[[name]], file.path(folder, paste0(name, ".csv")), row.names = TRUE)
    zip::zipr(file, list.files(folder, full.names = TRUE), root = folder)
  })
})
