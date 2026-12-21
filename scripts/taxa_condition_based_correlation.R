source("scripts/plot_export_views.R", local = TRUE)
# library(ggpubr)
# library(GGally)
# library(ggplot2)
# library(dplyr)

taxa_condition_based_correlation_plot_table <- function(
    OTU_input,
    group_index,
    group1,
    method,
    labe_size,
    select_taxa_condition_geom_shape,
    taxa_scope = "all",
    taxa_top_n = 50,
    show_head = TRUE,
    head_n = 5
){
  log_head <- function(x, label){
    if (show_head) {
      view <- utils::head(x, head_n)
      if (is.matrix(view) || is.data.frame(view)) view <- view[, seq_len(min(ncol(view), head_n)), drop = FALSE]
      msg <- paste0(
        "\n--- ", label, " (head ", head_n, ") ---\n",
        paste(utils::capture.output(view), collapse = "\n"),
        "\n"
      )
      cat(msg, file = stderr())
      flush.console()
    }
  }

  
  # 1) subset metadata to selected conditions
  group_index <- subset(group_index, (group_index$Condition %in% group1))
  log_head(group_index, "group_index (filtered to selected Condition(s))")
  
  # 2) transpose OTU so samples become rows
  OTU_input <- as.data.frame(t(OTU_input))
  log_head(OTU_input, "OTU_input (transposed; samples as rows)")
  
  # 3) move rownames -> first column "Samples"
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  log_head(OTU_input, "OTU_input (+ 'Samples' column)")
  
  # 4) keep only samples present in filtered metadata
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  log_head(OTU_input, "OTU_input (matched to metadata Samples)")
  
  # 5) first column back to rownames
  OTU_input <- OTU_input %>%
    tibble::remove_rownames() %>%
    tibble::column_to_rownames(var = "Samples")
  
  # 6) ensure it's a plain data.frame (variables = taxa as columns)
  OTU_input <- as.data.frame(OTU_input)
  log_head(OTU_input, "OTU_input (final for ggcorr)")

  # 6b) optionally keep only the top-N most variable taxa (columns) for a readable matrix
  if (identical(taxa_scope, "topn")) {
    n_keep <- suppressWarnings(as.integer(taxa_top_n))
    if (is.na(n_keep) || n_keep < 2) n_keep <- 2
    if (ncol(OTU_input) > n_keep) {
      col_var <- vapply(OTU_input, function(col) stats::var(as.numeric(col), na.rm = TRUE), numeric(1))
      col_var[is.na(col_var)] <- -Inf
      keep <- names(sort(col_var, decreasing = TRUE))[seq_len(n_keep)]
      # preserve original column order among the kept taxa
      OTU_input <- OTU_input[, colnames(OTU_input) %in% keep, drop = FALSE]
      cat(paste0("\n--- kept top ", n_keep, " most variable taxa (of ",
                 length(col_var), ") ---\n"), file = stderr()); flush.console()
    }
  }

  # 7) correlation matrix computed directly (GGally::ggcorr leaves blank bands when some
  #    taxa give NA correlations; building it by hand guarantees a clean, gap-free triangle)
  mat <- as.matrix(OTU_input)
  storage.mode(mat) <- "numeric"
  # drop constant (zero-variance) taxa: they yield NA correlations and tear the matrix apart
  nonconst <- vapply(seq_len(ncol(mat)),
                     function(k) { v <- stats::var(mat[, k], na.rm = TRUE); is.finite(v) && v > 0 },
                     logical(1))
  mat <- mat[, nonconst, drop = FALSE]
  if (ncol(mat) < 2) stop("Need at least two taxa with non-zero variance to compute correlations.")
  vars <- colnames(mat)
  cormat <- stats::cor(mat, method = method, use = "pairwise.complete.obs")
  cormat[!is.finite(cormat)] <- NA

  # Construct only the unique pairs, avoiding an N-by-N long data frame.
  pairs <- which(upper.tri(cormat), arr.ind = TRUE)
  cordf <- data.frame(
    Var1 = structure(pairs[, 1], levels = vars, class = "factor"),
    Var2 = structure(pairs[, 2], levels = vars, class = "factor"),
    corr = cormat[pairs],
    stringsAsFactors = FALSE
  )
  cordf <- cordf[!is.na(cordf$corr), , drop = FALSE]
  cordf$corr <- round(cordf$corr, 2)
  log_head(cordf, "cordf (long correlation table)")

  # Render each geometry from the same completed correlation coefficients.
  geom_shape <- if (length(select_taxa_condition_geom_shape)) select_taxa_condition_geom_shape else "circle"
  p <- md_correlation_view(cordf, geom_shape, labe_size, "taxa")
  export_context <- list(kind = "taxa", shape = geom_shape, label_size = labe_size, method = method)

  preview <- p
  preview_note <- ""
  if (length(vars) > 300L) {
    # A single raster draws the complete matrix without hundreds of thousands
    # of individual circles/text grobs. Only axis labels are thinned.
    ticks <- vars[unique(round(seq(1, length(vars), length.out = 30)))]
    preview <- ggplot2::ggplot(cordf, ggplot2::aes(x = Var1, y = Var2, fill = corr)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 0, limits = c(-1,1), name = NULL) +
      ggplot2::scale_x_discrete(limits = vars, breaks = ticks, drop = FALSE) +
      ggplot2::scale_y_discrete(limits = vars, breaks = ticks, drop = FALSE) +
      ggplot2::coord_fixed() + ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = ggplot2::element_text(size = 8), panel.grid = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(20,20,20,20))
    preview_note <- paste(format(length(vars), big.mark = ","), "taxa and", format(nrow(cordf), big.mark = ","),
      "pairs shown as a raster overview with fewer axis labels. All pairs remain in the table and CSV; plot downloads retain the selected geometry. Choose Top N for a detailed view.")
  }
  return(list(plot = p, data = cordf, preview = preview, preview_note = preview_note, taxa = vars, plot_context = export_context))
}
