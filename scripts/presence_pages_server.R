pangenome_dimensions <- function(figure) {
  value <- function(field, default) md_default(input[[paste0("pangenome_", figure, "_output_", field)]],
    md_default(input[[paste0("pangenome_output_", field)]], default))
  list(width = value("width", 9), height = value("height", 7), dpi = value("dpi", 300),
    font = md_font_pct(value("font_size", md_font_size_default)),
    image = md_default(input$select_image_type_pangenome, ".jpg"))
}
pangenome_figure_fields <- c(binary_heatmap = "heatmap_values", occupancy_spectrum = "occupancy_spectrum", sample_richness = "sample_summary",
  sample_composition = "sample_composition", similarity_heatmap = "similarity", ordination = "ordination")
output$pangenome_more_figures <- renderUI({
  result <- data_pangenome()
  tagList(lapply(names(pangenome_figure_fields), function(name) {
    settings <- isolate(pangenome_dimensions(name))
    prefix <- paste0("pangenome_", name, "_output_")
    tagList(
      fluidRow(box(width = 12, title = md_presence_plot_labels[[name]], status = "warning", solidHeader = TRUE, collapsible = TRUE,
        withSpinner(plotOutput(paste0("plot_pangenome_", name), height = "650px")),
        fluidRow(column(3, numericInput(paste0(prefix, "height"), "Figure height (inches)", settings$height, min = 2, max = 49)),
          column(3, numericInput(paste0(prefix, "width"), "Figure width (inches)", settings$width, min = 2, max = 49)),
          column(3, numericInput(paste0(prefix, "dpi"), "Figure resolution (DPI)", settings$dpi, min = 72, max = 300)),
          column(3, md_font_size_input(paste0(prefix, "font_size"), settings$font, label = "Font size (% of default)", width = NULL))),
        downloadButton(paste0("download_plot_pangenome_", name), "Download plot"))),
      fluidRow(box(width = 12, title = paste(md_presence_plot_labels[[name]], "data"), status = "success", solidHeader = TRUE, collapsible = TRUE, collapsed = TRUE,
        DTOutput(paste0("pangenome_", name, "_data_table")),
        downloadButton(paste0("download_result_pangenome_", name, "_data"), "Download as csv"))))
  }))
})
for (figure in names(pangenome_figure_fields)) local({
  name <- figure; field <- pangenome_figure_fields[[name]]
  output[[paste0("plot_pangenome_", name)]] <- renderPlot(md_scale_plot_text(data_pangenome()$plots[[name]], pangenome_dimensions(name)$font))
  output[[paste0("pangenome_", name, "_data_table")]] <- renderDT(DT::datatable(data_pangenome()[[field]], rownames = FALSE,
    options = list(scrollX = TRUE, pageLength = 10)))
  output[[paste0("download_plot_pangenome_", name)]] <- downloadHandler(
    filename = function() paste0(pangenome_export_name(name), pangenome_dimensions(name)$image),
    content = function(file) {
      settings <- pangenome_dimensions(name)
      ggplot2::ggsave(file, md_scale_plot_text(data_pangenome()$plots[[name]], settings$font), device = sub("^\\.", "", settings$image),
        width = settings$width, height = settings$height, dpi = settings$dpi)
    })
  output[[paste0("download_result_pangenome_", name, "_data")]] <- downloadHandler(
    filename = function() paste0(pangenome_export_name(field), ".csv"),
    content = function(file) utils::write.csv(data_pangenome()[[field]], file, row.names = FALSE))
})
