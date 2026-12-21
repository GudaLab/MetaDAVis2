# Keep only plotting data in worker results; never serialize model-fitting closures.
md_differential_context_fields <- list(
  wilcoxtest = c("colors", "df", "group_index1", "OTU_input1", "plot_taxa", "res_tax", "res_tax_sig", "show_plot_labels", "unique_conditions"),
  ttest = c("colors", "df", "group_index1", "OTU_input1", "plot_taxa", "res_tax", "res_tax_sig", "show_plot_labels", "unique_conditions"),
  metagenomeseq = c("All_Mean", "colors", "df", "df1", "group_index", "metagenomeseq_color_palette", "res_tax", "res_tax_sig", "show_plot_labels"),
  deseq2 = c("colors", "deseq2_color_palette", "df", "df1", "group_index", "res_tax", "res_tax_sig", "show_plot_labels"),
  limma = c("All_Mean", "base_cols", "cond_colors", "df", "df1", "res_tax", "res_tax_sig", "setupinfo", "show_plot_labels"),
  edger = c("cond_colors", "df", "df1", "edger_color_palette", "res_tax", "res_tax_sig", "setupinfo", "show_plot_labels"),
  kruskal_wallis_test = c("base_cols", "cond_cols", "df", "df1", "group_index1", "res_tax_sig", "show_plot_labels"),
  anova = c("base_cols", "cond_cols", "df", "df1", "group_index1", "res_tax_sig", "show_plot_labels"),
  ancombc2 = c("ancombc2_color_palette", "colors", "df", "df1", "group_index", "res_tax", "res_tax_sig", "show_plot_labels"),
  aldex2 = c("aldex2_color_palette", "colors", "df", "df1", "group_index", "res_tax", "res_tax_sig", "show_plot_labels")
)

md_differential_context <- function(engine, frame) {
  fields <- md_differential_context_fields[[engine]]
  if (is.null(fields)) stop("Unknown differential plot engine: ", engine)
  list(engine = engine, selected = as.character(get("plot_method", envir = frame)),
    data = mget(fields, envir = frame, inherits = FALSE, ifnotfound = list(NULL)))
}

md_differential_heatmap <- function(matrix, ...) {
  matrix <- as.matrix(matrix)
  if (!nrow(matrix) || !ncol(matrix)) stop("No significant taxa are available for the heatmap.")
  # Scaling constant columns produces NaN. Those centered values are zero.
  matrix[!is.finite(matrix)] <- 0
  args <- list(...)
  if (nrow(matrix) < 2L) args$cluster_rows <- FALSE
  if (ncol(matrix) < 2L) args$cluster_columns <- FALSE
  do.call(ComplexHeatmap::Heatmap, c(list(matrix = matrix), args))
}

md_differential_heatmap_plot <- function(heatmap) {
  grob <- grid::grid.grabExpr(ComplexHeatmap::draw(heatmap), wrap = FALSE)
  ggplotify::as.ggplot(grob)
}

source("scripts/differential_plot_renderers.R", local = TRUE)

md_differential_render <- function(context, method) {
  if (is.null(context) || !context$engine %in% names(md_differential_context_fields))
    stop("Plot data are unavailable. Submit the differential analysis again.")
  render <- get(paste0("md_render_", context$engine), mode = "function")
  render(context$data, as.character(method))
}

md_differential_view_choices <- function(result, include_extra = TRUE) {
  context <- result$plot_context
  if (is.null(context)) return(c(selected_plot = "selected"))
  if (!nrow(context$data$res_tax_sig)) return(character())
  choices <- c(grouped_boxplot = "1", individual_boxplots = "2")
  if (context$engine %in% c("edger", "kruskal_wallis_test", "anova")) {
    choices <- c(choices, heatmap = "3")
  } else choices <- c(choices, volcano = "3", heatmap = "4")
  if (isTRUE(include_extra) && !context$engine %in% c("kruskal_wallis_test", "anova"))
    choices <- c(choices, log2FC_bar = "5", MA = "6", Cleveland_dot = "7", Manhattan = "8")
  choices
}

md_differential_pages <- function(result, plot_index, method = "selected") {
  context <- result$plot_context
  if (identical(method, "selected") || (!is.null(context) && identical(as.character(method), context$selected))) {
    rendered <- list(plot = result[[plot_index]], individual_plots = result$individual_plots)
  } else rendered <- md_differential_render(context, method)
  if (length(rendered$individual_plots)) return(rendered$individual_plots)
  if (is.null(rendered$plot)) return(list())
  list("Plot 1" = rendered$plot)
}

md_differential_page_count <- function(result, method) {
  if (identical(method, "selected")) return(max(1L, length(result$individual_plots)))
  if (!identical(as.character(method), "2")) return(1L)
  df <- result$plot_context$data$df
  if (is.null(df) || !nrow(df)) return(0L)
  as.integer(ceiling(length(unique(df$Taxa)) / 25))
}
