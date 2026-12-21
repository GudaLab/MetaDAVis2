# Figure views use completed results and saved inputs, without fitting new models.
md_distribution_views <- c(abundance_percent = "1", abundance_value = "2", relative_frequency = "3")
md_correlation_views <- c(circle = "circle", tile = "tile", text = "text")
md_tree_views <- c(fan = "fan", phylogram = "phylogram", cladogram = "cladogram", radial = "radial", unrooted = "unrooted")

md_distribution_view <- function(plot, type) {
  context <- attr(plot, "md_distribution_export", exact = TRUE)
  if (is.null(context)) stop("Plot inputs are unavailable. Submit the distribution analysis again.")
  args <- context$args
  args$plot_type <- as.character(type)
  scope <- new.env(parent = environment())
  script <- if (identical(context$kind, "group")) "scripts/group_bar_plot.R" else "scripts/individual_bar_plot.R"
  sys.source(script, envir = scope)
  render <- if (identical(context$kind, "group")) scope$Bar_Plot_Group_OTU else scope$Bar_Plot_Individual_OTU
  do.call(render, args)
}

md_alpha_view <- function(context, type) {
  plot <- context$base + if (identical(type, "boxplot")) ggplot2::geom_boxplot() else ggplot2::geom_violin()
  if (!is.null(context$annotation)) plot <- plot + context$annotation
  plot
}

md_correlation_view <- function(cordf, shape = "circle", label_size = 3, kind = "taxa") {
  p <- ggplot2::ggplot(cordf, ggplot2::aes(x = Var1, y = Var2))
  if (identical(shape, "tile")) {
    p <- p + ggplot2::geom_tile(ggplot2::aes(fill = corr)) +
      ggplot2::scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
        midpoint = 0, limits = c(-1, 1), name = NULL)
  } else if (identical(shape, "text")) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = corr, color = corr), size = label_size) +
      ggplot2::scale_color_gradient2(low = "#3B4CC0", mid = "grey70", high = "#B40426",
        midpoint = 0, limits = c(-1, 1), name = NULL)
  } else {
    p <- p + ggplot2::geom_point(ggplot2::aes(color = corr, size = abs(corr))) +
      ggplot2::scale_color_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426",
        midpoint = 0, limits = c(-1, 1), name = NULL) +
      ggplot2::scale_size_continuous(range = c(0.5, 6), limits = c(0, 1), guide = "none")
  }
  p <- p + ggplot2::coord_fixed() + ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_minimal()
  if (identical(kind, "taxa")) {
    p + ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 8, angle = 45, hjust = 1, vjust = 1, color = "black"),
      axis.text.y = ggplot2::element_text(size = 8, color = "black"),
      legend.title = ggplot2::element_text(size = 12), legend.text = ggplot2::element_text(size = 10),
      panel.grid.major = ggplot2::element_blank(), plot.margin = ggplot2::margin(20, 20, 20, 20))
  } else {
    p + ggplot2::theme(axis.text = ggplot2::element_text(size = 12, color = "black"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      legend.title = ggplot2::element_text(size = 12), legend.text = ggplot2::element_text(size = 10),
      panel.grid.major = ggplot2::element_blank())
  }
}
