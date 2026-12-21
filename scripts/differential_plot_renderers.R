# Plot rendering from saved differential results. Statistical models are fitted only on Submit.

md_render_wilcoxtest <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        scale_y_log10() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("log10(Relative frequency)") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Relative frequency")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot(res_tax, aes(x = as.numeric(All_mean_relative_frequency), y = as.numeric(log2FC), color = PlotSignificant)) +
        geom_point(size = 2) +
        scale_x_log10() +
        scale_color_manual(values = c("black", "red")) +
        labs(x = "log10(Mean relative abundance)", y = "Log2FC") +
        theme_bw()

      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + geom_text(
          data = subset(res_tax, PlotSignificant == "Yes"),
          aes(label = OTU), size = 3.5, vjust = 1
        )
      }
    } else if (plot_method == "4") {
      # Heatmap for significant taxa
      OTU_input2 <- OTU_input1[rownames(OTU_input1) %in% plot_taxa, , drop = FALSE]
      df1 <- scale(OTU_input2)
      # annotation aligned to columns of df1
      annot_vec <- setNames(group_index1$Condition, group_index1$Samples)[colnames(df1)]
      color_mapping <- setNames(colors, unique_conditions)
      ha <- ComplexHeatmap::HeatmapAnnotation(Group = annot_vec, col = list(Group = color_mapping))
      # simple continuous palette for matrix
      hm_cols <- colorRampPalette(c("navy", "white", "firebrick"))(101)
      p4 <- md_differential_heatmap(
        df1, name = "Z", show_row_names = isTRUE(show_plot_labels), row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p4)
    } else {
      message("Unknown plot_method; returning results without plot.")
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_ttest <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        scale_y_log10() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("log10(Relative frequency)") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Relative frequency")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot(res_tax, aes(x = as.numeric(All_mean_relative_frequency), y = as.numeric(log2FC), color = PlotSignificant)) +
        geom_point(size = 2) +
        scale_x_log10() +
        scale_color_manual(values = c("black", "red")) +
        labs(x = "log10(Mean relative abundance)", y = "Log2FC") +
        theme_bw()

      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                             aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      # Heatmap for significant taxa
      OTU_input2 <- OTU_input1[rownames(OTU_input1) %in% plot_taxa, , drop = FALSE]
      df1 <- scale(OTU_input2)
      annot_vec <- setNames(group_index1$Condition, group_index1$Samples)[colnames(df1)]
      color_mapping <- setNames(colors, unique_conditions)
      ha <- ComplexHeatmap::HeatmapAnnotation(Group = annot_vec, col = list(Group = color_mapping))
      hm_cols <- colorRampPalette(c("navy", "white", "firebrick"))(101)
      p4 <- md_differential_heatmap(
        df1, name = "Z", show_row_names = isTRUE(show_plot_labels), row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p4)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_metagenomeseq <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("Log-relative normalized") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot(res_tax, aes(x = All_Mean, y = log2FC, color = PlotSignificant)) +
        geom_point(size = 2) +
        scale_x_log10() +
        scale_color_manual(values = c("black", "red")) +
        labs(x = "log10(Mean abundance)", y = "Log2FC") +
        theme_bw()

      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                             aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      # Align annotation vector to the heatmap columns
      annot_vec <- setNames(group_index$Condition, group_index$Samples)[colnames(df1)]
      conds     <- unique(annot_vec)
      
      # Build a named color map: names must be the condition levels
      max_n   <- RColorBrewer::brewer.pal.info[metagenomeseq_color_palette, "maxcolors"]
      base_cs <- RColorBrewer::brewer.pal(min(max_n, max(3, length(conds))), metagenomeseq_color_palette)
      ann_cols <- setNames(colorRampPalette(base_cs)(length(conds)), conds)
      
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)  # <-- named vector!
      )
      
      # Continuous color mapping for the matrix
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p4 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels),  row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p4)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_deseq2 <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("Log-relative normalized") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot(res_tax, aes(x = Basemean, y = log2FC, color = PlotSignificant)) +
        geom_point(size = 2) +
        scale_x_log10() +
        scale_color_manual(values = c("black", "red")) +
        labs(x = "log10(Mean abundance)", y = "Log2FC") +
        theme_bw()

      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                             aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      # Align annotation vector to the heatmap columns
      annot_vec <- setNames(group_index$Condition, group_index$Samples)[colnames(df1)]
      conds     <- unique(annot_vec)
      
      # Build a named color map: names must be the condition levels
      max_n   <- RColorBrewer::brewer.pal.info[deseq2_color_palette, "maxcolors"]
      base_cs <- RColorBrewer::brewer.pal(min(max_n, max(3, length(conds))), deseq2_color_palette)
      ann_cols <- setNames(colorRampPalette(base_cs)(length(conds)), conds)
      
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)  # <-- named vector!
      )
      
      # Continuous color mapping for the matrix
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p4 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels),  row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p4)
    }
    
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_limma <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (exists("res_tax_sig") && nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("Log-relative normalized") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = cond_colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, cond_colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot(res_tax, aes(x = All_Mean, y = log2FC, color = PlotSignificant)) +
        geom_point(size = 2) +
        scale_x_log10() +
        scale_color_manual(values = c("black", "red")) +
        labs(x = "log10(Mean abundance)", y = "Log2FC") +
        theme_bw()

      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                             aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      # Annotation: align to heatmap columns & use a NAMED vector for colors
      annot_vec <- setNames(setupinfo$Condition, rownames(setupinfo))[colnames(df1)]
      conds     <- unique(annot_vec)
      ann_cols  <- setNames(colorRampPalette(base_cols)(length(conds)), conds)
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)
      )
      
      # Continuous colormap for matrix values
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p4 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels),  row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p4)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_edger <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (exists("res_tax_sig") && nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("Log-relative normalized") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = cond_colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, cond_colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      # Heatmap with properly named annotation colors aligned to columns
      annot_vec <- setNames(setupinfo$Condition, rownames(setupinfo))[colnames(df1)]
      conds     <- unique(annot_vec)
      max_n   <- RColorBrewer::brewer.pal.info[edger_color_palette, "maxcolors"]
      base_cs <- RColorBrewer::brewer.pal(min(max_n, max(3, length(conds))), edger_color_palette)
      ann_cols <- setNames(colorRampPalette(base_cs)(length(conds)), conds)
      
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)
      )
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p3 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels),  row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p3)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_kruskal_wallis_test <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        scale_y_log10() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("log10(Relative frequency)") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = cond_cols)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, cond_cols, "Relative frequency")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method == "3") {
      # Heatmap annotation: align to df1 columns and use NAMED vector for colors
      # Ensure rownames of metadata are sample IDs
      group_index1_rown <- group_index1 %>%
        tibble::remove_rownames() %>%
        tibble::column_to_rownames("Samples")
      annot_vec <- setNames(group_index1_rown$Condition, rownames(group_index1_rown))[colnames(df1)]
      conds     <- unique(annot_vec)
      ann_cols  <- setNames(colorRampPalette(base_cols)(length(conds)), conds)
      
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)
      )
      # continuous colormap for matrix values
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p3 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels), row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p3)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_anova <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL
  individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot(df, aes(x = Taxa1, y = Value, color = Condition)) +
        geom_boxplot() +
        scale_y_log10() +
        ggtitle("Significant Taxa") +
        xlab("Taxa") + ylab("log10(Relative frequency)") +
        theme_bw() +
        theme(legend.position = "right",
              axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        scale_color_manual(values = cond_cols)
      
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, cond_cols, "Relative frequency")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
      
    } else if (plot_method == "3") {
      # Heatmap: align annotation to column order and use named color mapping
      gi <- if ("Samples" %in% colnames(group_index1)) {
        group_index1 %>% tibble::remove_rownames() %>% tibble::column_to_rownames("Samples")
      } else {
        group_index1
      }
      annot_vec <- setNames(gi$Condition, rownames(gi))[colnames(df1)]
      conds     <- unique(annot_vec)
      ann_cols  <- setNames(colorRampPalette(base_cols)(length(conds)), conds)
      
      ha <- ComplexHeatmap::HeatmapAnnotation(
        Group = annot_vec,
        col   = list(Group = ann_cols)
      )
      # continuous colormap for z-scored values
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      
      p3 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels),  row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols
      )
      p1 <- md_differential_heatmap_plot(p3)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_ancombc2 <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL; individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot2::ggplot(df, ggplot2::aes(x = Taxa1, y = Value, color = Condition)) +
        ggplot2::geom_boxplot() + ggplot2::ggtitle("Significant Taxa") +
        ggplot2::xlab("Taxa") + ggplot2::ylab("Log-relative normalized") + ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "right",
                       axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        ggplot2::scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot2::ggplot(res_tax, ggplot2::aes(x = Basemean, y = log2FC, color = PlotSignificant)) +
        ggplot2::geom_point(size = 2) + ggplot2::scale_x_log10() +
        ggplot2::scale_color_manual(values = c("black", "red")) +
        ggplot2::labs(x = "log10(Mean abundance)", y = "Log2FC") + ggplot2::theme_bw()
      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + ggplot2::geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                                      ggplot2::aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      annot_vec <- setNames(group_index$Condition, group_index$Samples)[colnames(df1)]
      conds <- unique(annot_vec)
      max_n2  <- RColorBrewer::brewer.pal.info[ancombc2_color_palette, "maxcolors"]
      base_cs <- RColorBrewer::brewer.pal(min(max_n2, max(3, length(conds))), ancombc2_color_palette)
      ann_cols <- setNames(grDevices::colorRampPalette(base_cs)(length(conds)), conds)
      ha <- ComplexHeatmap::HeatmapAnnotation(Group = annot_vec, col = list(Group = ann_cols))
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      p4 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels), row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols)
      p1 <- md_differential_heatmap_plot(p4)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}

md_render_aldex2 <- function(context, plot_method) {
  list2env(context, envir = environment())
  p1 <- NULL; individual_plots <- list()
  if (nrow(res_tax_sig) >= 1) {
    if (plot_method == "1") {
      p1 <- ggplot2::ggplot(df, ggplot2::aes(x = Taxa1, y = Value, color = Condition)) +
        ggplot2::geom_boxplot() + ggplot2::ggtitle("Significant Taxa") +
        ggplot2::xlab("Taxa") + ggplot2::ylab("Log-relative normalized") + ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "right",
                       axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        ggplot2::scale_color_manual(values = colors)
    } else if (plot_method == "2") {
      individual_plots <- differential_individual_boxplots(df, colors, "Log-relative normalized")
      p1 <- if (length(individual_plots)) individual_plots[[1]] else NULL
    } else if (plot_method %in% c("5", "6", "7", "8")) {
      p1 <- differential_extra_plots(res_tax, plot_method, show_labels = isTRUE(show_plot_labels))
    } else if (plot_method == "3") {
      p1 <- ggplot2::ggplot(res_tax, ggplot2::aes(x = Basemean, y = log2FC, color = PlotSignificant)) +
        ggplot2::geom_point(size = 2) + ggplot2::scale_x_log10() +
        ggplot2::scale_color_manual(values = c("black", "red")) +
        ggplot2::labs(x = "log10(Mean abundance)", y = "Log2FC (median CLR difference)") + ggplot2::theme_bw()
      if (isTRUE(show_plot_labels)) {
        p1 <- p1 + ggplot2::geom_text(data = subset(res_tax, PlotSignificant == "Yes"),
                                      ggplot2::aes(label = OTU), size = 3.5, vjust = 1)
      }
    } else if (plot_method == "4") {
      annot_vec <- setNames(group_index$Condition, group_index$Samples)[colnames(df1)]
      conds2 <- unique(annot_vec)
      max_n2  <- RColorBrewer::brewer.pal.info[aldex2_color_palette, "maxcolors"]
      base_cs <- RColorBrewer::brewer.pal(min(max_n2, max(3, length(conds2))), aldex2_color_palette)
      ann_cols <- setNames(grDevices::colorRampPalette(base_cs)(length(conds2)), conds2)
      ha <- ComplexHeatmap::HeatmapAnnotation(Group = annot_vec, col = list(Group = ann_cols))
      hm_cols <- circlize::colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
      p4 <- md_differential_heatmap(
        df1, name = "Z",
        show_row_names = isTRUE(show_plot_labels), row_names_gp = grid::gpar(fontsize = 7),
        show_column_names = isTRUE(show_plot_labels), column_names_gp = grid::gpar(fontsize = 7),
        show_row_dend = TRUE, show_column_dend = FALSE, cluster_columns = FALSE,
        top_annotation = ha, col = hm_cols)
      p1 <- md_differential_heatmap_plot(p4)
    }
  }
  list(plot = p1, individual_plots = individual_plots)
}
