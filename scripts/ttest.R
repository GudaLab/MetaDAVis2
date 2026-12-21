library("ggplot2")
library("tibble")
library("qvalue")
library("RColorBrewer")
library("ComplexHeatmap")
library("ggplotify")
library("dplyr")
source("scripts/differential_plot_helpers.R")

ttest_summary <- function(
    OTU_input,
    group_index,
    index_pvalue,
    group1,
    group2,
    plot_method,
    alpha,
    ttest_color_palette,
    show_plot_labels = TRUE,
    plot_top_n = 25,
    plot_taxa_mode = "all",
    show_head = TRUE,
    head_n = 5,
    show_colors = TRUE
){
  log_head <- function(x, label){
    if (show_head) {
      msg <- paste0(
        "\n--- ", label, " (head ", head_n, ") ---\n",
        paste(utils::capture.output(utils::head(x, head_n)), collapse = "\n"),
        "\n"
      )
      cat(msg, file = stderr())
      flush.console()
    }
  }
  log_head_vec <- function(x, label){
    if (show_head) {
      x <- as.vector(x)
      msg <- paste0(
        "\n--- ", label, " (first ", head_n, ") ---\n",
        paste(utils::capture.output(utils::head(x, head_n)), collapse = "\n"),
        "\n"
      )
      cat(msg, file = stderr())
      flush.console()
    }
  }
  
  if (group1 == group2) {
    text_ttest_summary <- "Please select different group in condition1 or condition2"
    message(text_ttest_summary)
    return(list(ttest_result_summary = text_ttest_summary))
  }
  
  # keep just the two groups; align order
  group_index <- subset(group_index, (group_index$Condition %in% c(group1, group2)))
  log_head(group_index, "group_index (filtered to two groups)")
  
  # map OTU_input to metadata samples (and order)
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  OTU_input <- OTU_input[match(group_index$Samples, OTU_input$Samples), , drop = FALSE]
  OTU_input <- OTU_input %>% tibble::remove_rownames() %>% tibble::column_to_rownames("Samples")
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input  <- OTU_input[rowSums(OTU_input[]) > 0, , drop = FALSE]
  OTU_input1 <- OTU_input
  log_head(OTU_input, "OTU_input (aligned & filtered taxa)")
  
  # per-sample totals
  parent_seq_count <- as.data.frame(colSums(OTU_input))
  parent_seq_count <- tibble::rownames_to_column(parent_seq_count, "Samples")
  colnames(parent_seq_count)[2] <- "Total_counts"
  log_head(parent_seq_count, "parent_seq_count (per-sample totals)")
  
  # relative frequency (%)
  rel_freq <- sweep(OTU_input, 2, colSums(OTU_input), "/") * 100
  rel_freq[!is.finite(as.matrix(rel_freq))] <- 0
  OTU_input <- as.data.frame(rel_freq)
  log_head(OTU_input, "OTU_input (relative frequency %)")
  
  # group vector aligned to samples
  group_index1 <- group_index
  group_vec <- setNames(group_index1$Condition, group_index1$Samples)
  group_vec <- group_vec[colnames(OTU_input)]
  log_head_vec(group_vec, "group_vec (aligned to samples)")
  
  # t-tests per taxon
  g_names <- names(table(group_vec))
  test_summary <- matrix(NA, nrow = nrow(OTU_input), ncol = 11)
  colnames(test_summary) <- c(
    "OTU",
    paste("Present_in_no_of", g_names, sep = "_"),
    paste("Mean_relative_frequency", g_names, sep = "_"),
    "All_mean_relative_frequency", "Difference_between_means",
    "fold_change", "log2FC", "PValue", "q_value"
  )
  
  for (i in 1:nrow(OTU_input)) {
    OTU_tmp <- OTU_input[i, ]
    g1_vals <- as.numeric(OTU_tmp[group_vec == g_names[1]])
    g2_vals <- as.numeric(OTU_tmp[group_vec == g_names[2]])
    tt <- suppressWarnings(t.test(g1_vals, g2_vals))
    
    mean1 <- mean(g1_vals, na.rm = TRUE)
    mean2 <- mean(g2_vals, na.rm = TRUE)
    ratio <- if (mean1 == 0) Inf else mean2 / mean1
    log2fc <- if (is.finite(ratio) && ratio > 0) log2(ratio) else NA_real_
    
    test_summary[i, paste("Mean_relative_frequency", g_names[1], sep = "_")] <- signif(mean1, 4)
    test_summary[i, paste("Mean_relative_frequency", g_names[2], sep = "_")] <- signif(mean2, 4)
    test_summary[i, "All_mean_relative_frequency"] <- signif((mean1 + mean2) / 2, 4)
    test_summary[i, "Difference_between_means"] <- signif(mean1 - mean2, 4)
    test_summary[i, "fold_change"] <- signif(ratio, 4)
    test_summary[i, "log2FC"] <- signif(log2fc, 4)
    test_summary[i, paste("Present_in_no_of", g_names[1], sep = "_")] <- sum(g1_vals != 0, na.rm = TRUE)
    test_summary[i, paste("Present_in_no_of", g_names[2], sep = "_")] <- sum(g2_vals != 0, na.rm = TRUE)
    test_summary[i, "OTU"] <- rownames(OTU_input)[i]
    test_summary[i, "PValue"] <- signif(tt$p.value, 4)
  }
  
  test_summary2 <- test_summary[!is.na(test_summary[, "PValue"]), , drop = FALSE]
  test_summary2[, "q_value"] <- signif(p.adjust(as.numeric(test_summary2[, "PValue"]), "BH"), 4)
  
  res_tax <- as.data.frame(test_summary2, stringsAsFactors = FALSE)
  rownames(res_tax) <- res_tax[, "OTU"]
  suppressWarnings({
    res_tax$log2FC  <- as.numeric(res_tax$log2FC)
    res_tax$PValue  <- as.numeric(res_tax$PValue)
    res_tax$q_value <- as.numeric(res_tax$q_value)
  })
  res_tax$log2FC[!is.finite(res_tax$log2FC)] <- 0
  log_head(res_tax, "res_tax (test summary)")
  
  # significance filter
  fold <- 1  # |log2FC| > 1 (~2-fold)
  if (identical(index_pvalue, "padj")) {
    res_tax_sig <- subset(res_tax, q_value < alpha & fold < abs(log2FC))
  } else if (identical(index_pvalue, "pvalue")) {
    res_tax_sig <- subset(res_tax, PValue < alpha & fold < abs(log2FC))
  } else {
    stop("`index_pvalue` must be 'padj' or 'pvalue'.")
  }
  log_head(res_tax_sig, "res_tax_sig (significant)")
  
  # mark significant
  res_tax$Significant <- ifelse(rownames(res_tax) %in% rownames(res_tax_sig), "Yes", "No")
  plot_taxa <- differential_plot_taxa(res_tax_sig, plot_top_n, plot_taxa_mode)
  res_tax$PlotSignificant <- ifelse(rownames(res_tax) %in% plot_taxa, "Yes", "No")
  
  # palette
  if (!ttest_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid `ttest_color_palette`. Choose a valid RColorBrewer palette.")
  }
  unique_conditions <- unique(group_index1$Condition)
  n_cond <- length(unique_conditions)
  max_n  <- RColorBrewer::brewer.pal.info[ttest_color_palette, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, min(max_n, n_cond))), ttest_color_palette)
  colors <- colorRampPalette(base_cols)(n_cond)
  if (show_head && show_colors) {
    cat("\n--- colors (first few) ---\n"); print(utils::head(colors, head_n))
  }
  log_head_vec(unique_conditions, "Condition levels")
  
  # build long df for plots 1/2
  df <- NULL
  if (nrow(res_tax_sig) >= 1) {
    data_long <- as.data.frame(t(OTU_input))  # samples x taxa
    cond_vec <- setNames(group_index1$Condition, group_index1$Samples)[rownames(data_long)]
    metric_label <- if (identical(index_pvalue, "padj")) "q_value" else "PValue"
    
    for (i in res_tax[plot_taxa, "OTU"]) {
      tmp <- data.frame(
        Value     = data_long[, i],
        Condition = cond_vec,
        Taxa1     = i,
        Taxa      = paste0(i, " ", metric_label, " = ", round(res_tax[i, metric_label], 4)),
        row.names = NULL,
        check.names = FALSE
      )
      df <- if (is.null(df)) tmp else rbind(df, tmp)
    }
    log_head(df, "df (plotting table for significant taxa)")
  }
  
  # summary text
  text_ttest_summary <- if (nrow(res_tax_sig) >= 1) {
    paste("Total of ", nrow(res_tax_sig), " taxa were identified as significant.", sep = "")
  } else if (identical(index_pvalue, "padj")) {
    "No significant taxa were identified. Adjust FDR (alpha) or change the correction method."
  } else {
    "No significant taxa were identified. Adjust P-value (alpha) or change the correction method."
  }
  
  # plots
  plot_context <- md_differential_context("ttest", environment())
  rendered <- md_differential_render(plot_context, plot_method)
  p1 <- rendered$plot
  individual_plots <- rendered$individual_plots
  
  return(list(
    ttest_result_summary     = text_ttest_summary,
    ttest_result_significant = if (exists("res_tax_sig")) res_tax_sig else NULL,
    ttest_result_table       = res_tax,
    ttest_relative_frequency = rel_freq,
    total_counts             = parent_seq_count,
    plot                     = p1,
    individual_plots         = individual_plots,
    plot_context = plot_context
  ))
}
