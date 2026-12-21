library(limma)
library(edgeR)
library(ggplot2)
library(tibble)
library(dplyr)
library(RColorBrewer)
library(ComplexHeatmap)
library(ggplotify)
library(circlize)
source("scripts/differential_plot_helpers.R")

limma_summary <- function(
    OTU_input,
    group_index,
    index_pvalue,
    group1,
    group2,
    plot_method,
    alpha,
    limma_color_palette,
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
    txt <- "Please select different group in condition1 or condition2"
    message(txt)
    return(list(limma_result_summary = txt))
  }
  if (!limma_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid `limma_color_palette`. Choose a valid RColorBrewer palette.")
  }
  
  # ---- keep only the two groups & align sample order ----
  group_index <- subset(group_index, group_index$Condition %in% c(group1, group2))
  log_head(group_index, "group_index (filtered to two groups)")
  
  # transpose -> samples as rows, align to metadata order, back to taxa x samples
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  OTU_input <- OTU_input[match(group_index$Samples, OTU_input$Samples), , drop = FALSE]
  OTU_input <- OTU_input %>% tibble::remove_rownames() %>% tibble::column_to_rownames("Samples")
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- OTU_input[rowSums(OTU_input[]) > 0, , drop = FALSE]
  log_head(OTU_input, "OTU_input (aligned & nonzero taxa)")
  
  # per-sample totals
  parent_seq_count <- as.data.frame(colSums(OTU_input))
  parent_seq_count <- tibble::rownames_to_column(parent_seq_count, "Samples")
  colnames(parent_seq_count)[2] <- "Total_counts"
  log_head(parent_seq_count, "parent_seq_count (per-sample totals)")
  
  # design data
  setupinfo <- data.frame(sample_ID = group_index$Samples, Condition = group_index$Condition)
  setupinfo$Condition <- factor(setupinfo$Condition, levels = c(group1, group2))
  rownames(setupinfo) <- setupinfo$sample_ID
  log_head(setupinfo, "setupinfo (design)")
  
  # colors for conditions
  unique_conditions <- unique(setupinfo$Condition)
  n_cond <- length(unique_conditions)
  max_n  <- RColorBrewer::brewer.pal.info[limma_color_palette, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, n_cond)), limma_color_palette)
  cond_colors <- colorRampPalette(base_cols)(n_cond)
  if (show_head && show_colors) {
    msg <- paste0(
      "\n--- colors (first few) ---\n",
      paste(utils::capture.output(utils::head(colors, head_n)), collapse = "\n"),
      "\n"
    )
    cat(msg, file = stderr()); flush.console()
  }
  log_head_vec(unique_conditions, "Condition levels")
  
  # ---- limma-voom pipeline ----
  design <- model.matrix(~ factor(setupinfo$Condition, levels = c(group1, group2)))
  y <- edgeR::DGEList(counts = OTU_input, group = setupinfo$Condition)
  y <- edgeR::calcNormFactors(y)
  v <- limma::voom(y, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  fit <- limma::eBayes(fit)
  
  results <- limma::topTable(fit, coef = 2, number = nrow(fit), adjust.method = "BH", sort.by = "none")
  results$foldChange <- 2 ^ results$logFC
  res_tax <- cbind(as.data.frame(results), OTU = rownames(results))
  res_tax <- res_tax[, c("OTU", "foldChange", "logFC", "P.Value", "adj.P.Val")]
  colnames(res_tax) <- c("OTU", "foldChange", "log2FC", "PValue", "FDR")
  rownames(res_tax) <- res_tax$OTU
  res_tax <- res_tax[order(res_tax$FDR, res_tax$PValue), ]
  log_head(res_tax, "res_tax (limma-voom results)")
  
  # Means on linear CPM scale from voom
  group_exp <- 2^(v$E)  # linear CPM approximation
  Group1.Mean <- rowMeans(group_exp[, setupinfo$Condition == group1, drop = FALSE], na.rm = TRUE)
  Group2.Mean <- rowMeans(group_exp[, setupinfo$Condition == group2, drop = FALSE], na.rm = TRUE)
  All_Mean <- (Group1.Mean + Group2.Mean) / 2
  Means <- cbind(Group1.Mean, Group2.Mean, All_Mean)
  colnames(Means) <- c(paste0("Mean_", group1), paste0("Mean_", group2), "All_Mean")
  
  # align and attach means
  Means <- Means[rownames(res_tax), , drop = FALSE]
  res_tax <- cbind(res_tax, Means)
  log_head(res_tax, "res_tax (+Means)")
  
  # ---- significance filter ----
  fold <- 1  # |log2FC| > 1 (~2-fold)
  if (identical(index_pvalue, "padj")) {
    res_tax_sig <- subset(res_tax, FDR < alpha & fold < abs(log2FC))
  } else if (identical(index_pvalue, "pvalue")) {
    res_tax_sig <- subset(res_tax, PValue < alpha & fold < abs(log2FC))
  } else {
    stop("`index_pvalue` must be 'padj' or 'pvalue'.")
  }
  log_head(res_tax_sig, "res_tax_sig (significant)")
  
  # mark significance
  res_tax$Significant <- ifelse(rownames(res_tax) %in% rownames(res_tax_sig), "Yes", "No")
  plot_taxa <- differential_plot_taxa(res_tax_sig, plot_top_n, plot_taxa_mode)
  res_tax$PlotSignificant <- ifelse(rownames(res_tax) %in% plot_taxa, "Yes", "No")
  
  # ---- build plotting tables (if significant) ----
  df <- NULL
  df1 <- NULL
  if (nrow(res_tax_sig) >= 1) {
    # z-scored matrix for heatmap (counts of significant taxa)
    OTU_input_sig <- OTU_input[rownames(OTU_input) %in% plot_taxa, , drop = FALSE]
    df1 <- scale(OTU_input_sig)
    
    # log-relative normalization for box/violin plots
    abund_table <- t(OTU_input) # samples x taxa
    data_lr <- log((abund_table + 1) / (rowSums(abund_table) + ncol(abund_table)))
    data_lr <- as.data.frame(data_lr)
    
    groups <- setupinfo$Condition  # aligned to rows of abund_table
    for (i in res_tax[plot_taxa, "OTU"]) {
      label_col <- if (identical(index_pvalue, "padj")) "FDR" else "PValue"
      tmp <- data.frame(
        Value = data_lr[, i],
        Condition = groups,
        Taxa1 = i,
        Taxa = paste(i, label_col, "=", round(res_tax[i, label_col], 4)),
        check.names = FALSE
      )
      df <- if (is.null(df)) tmp else rbind(df, tmp)
    }
    log_head(df, "df (plotting table for significant taxa)")
  }
  
  # ---- plots ----
  text_limma_summary <- if (exists("res_tax_sig") && nrow(res_tax_sig) >= 1) {
    paste0("Total of ", nrow(res_tax_sig), " taxa were identified as significant.")
  } else if (identical(index_pvalue, "padj")) {
    "No significant taxa were identified. Adjust the FDR value or change the test correction method."
  } else {
    "No significant taxa were identified. Adjust the P-value value or change the test correction method."
  }
  
  plot_context <- md_differential_context("limma", environment())
  rendered <- md_differential_render(plot_context, plot_method)
  p1 <- rendered$plot
  individual_plots <- rendered$individual_plots
  
  return(list(
    limma_result_summary     = text_limma_summary,
    limma_result_significant = if (exists("res_tax_sig")) res_tax_sig else NULL,
    limma_result_table       = res_tax,
    total_counts             = parent_seq_count,
    plot                     = p1,
    individual_plots         = individual_plots,
    plot_context = plot_context
  ))
}
