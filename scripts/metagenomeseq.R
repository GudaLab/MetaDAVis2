# library("metagenomeSeq")
library("ggplot2")
library("tibble")
library("RColorBrewer")
library("ComplexHeatmap")
library("ggplotify")
library("dplyr")
source("scripts/differential_plot_helpers.R")

metagenomeseq_summary <- function(
    OTU_input,
    group_index,
    index_pvalue,
    group1,
    group2,
    plot_method,
    alpha,
    metagenomeseq_color_palette,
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
    text_metagenomeseq_summary <- "Please select different group in condition1 or condition2"
    message(text_metagenomeseq_summary)
    return(list(metagenomeseq_result_summary = text_metagenomeseq_summary))
  }
  
  # keep only the two groups
  group_index <- subset(group_index, (group_index$Condition %in% c(group1, group2)))
  log_head(group_index, "group_index (filtered to two groups)")
  
  # transpose -> samples as rows; align to metadata order
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  OTU_input <- OTU_input[match(group_index$Samples, OTU_input$Samples), , drop = FALSE]
  OTU_input <- OTU_input %>% tibble::remove_rownames() %>% tibble::column_to_rownames("Samples")
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input  <- OTU_input[rowSums(OTU_input[]) > 0, , drop = FALSE]
  OTU_input1 <- OTU_input
  log_head(OTU_input, "OTU_input (aligned & filtered taxa)")
  
  # totals
  parent_seq_count <- as.data.frame(colSums(OTU_input))
  parent_seq_count <- tibble::rownames_to_column(parent_seq_count, "Samples")
  colnames(parent_seq_count)[2] <- "Total_counts"
  log_head(parent_seq_count, "parent_seq_count (per-sample totals)")
  
  # setup info (phenodata)
  setupinfo <- data.frame(sample_ID = group_index$Samples, Condition = group_index$Condition)
  setupinfo$Condition <- factor(setupinfo$Condition, levels = c(group1, group2))
  setupinfo <- setupinfo %>% tibble::remove_rownames() %>% tibble::column_to_rownames("sample_ID")
  log_head(setupinfo, "setupinfo (phenoData)")
  
  # align columns strictly to setupinfo rownames
  OTU_input <- OTU_input[, colnames(OTU_input) %in% rownames(setupinfo), drop = FALSE]
  OTU_input <- OTU_input[, rownames(setupinfo), drop = FALSE]
  
  # ---- metagenomeSeq pipeline ----
  if (!requireNamespace("metagenomeSeq", quietly = TRUE)) {
    stop("Package 'metagenomeSeq' is required. Please install it before running this function.")
  }
  obj <- metagenomeSeq::newMRexperiment(OTU_input,
                                        phenoData = methods::new("AnnotatedDataFrame", data = setupinfo))
  p <- metagenomeSeq::cumNormStatFast(obj)
  obj <- metagenomeSeq::cumNorm(obj, p = p)
  
  mod <- stats::model.matrix(~ factor(setupinfo$Condition, levels = c(group1, group2)),
                             data = Biobase::pData(obj))
  res <- metagenomeSeq::fitFeatureModel(obj = obj, mod = mod, coef = 2)
  
  results <- metagenomeSeq::MRtable(obj = res, number = Inf, by = 2, adjustMethod = "BH")
  results$foldChange <- 2 ^ results$logFC
  All_Mean <- (results$`counts in group 0` + results$`counts in group 1`) / nrow(setupinfo)
  results <- cbind(results, All_Mean)
  
  res_tax <- data.frame(OTU = rownames(results), results, check.names = FALSE)
  colnames(res_tax) <- c(
    "OTU",
    paste0("Present_in_no_of_", group1),
    paste0("Present_in_no_of_", group2),
    paste0("Counts_in_", group1),
    paste0("Counts_in_", group2),
    "log2FC", "standard_error", "PValue", "FDR", "foldChange", "All_Mean"
  )
  rownames(res_tax) <- res_tax$OTU
  res_tax <- res_tax[order(res_tax$FDR, res_tax$PValue), ]
  log_head(res_tax, "res_tax (full results)")
  
  # significance filter
  fold <- 1
  if (identical(index_pvalue, "padj")) {
    res_tax_sig <- subset(res_tax, FDR < alpha & fold < abs(log2FC))
  } else if (identical(index_pvalue, "pvalue")) {
    res_tax_sig <- subset(res_tax, PValue < alpha & ((log2FC >= 1) | (log2FC <= -1)))
  } else {
    stop("`index_pvalue` must be 'padj' or 'pvalue'.")
  }
  log_head(res_tax_sig, "res_tax_sig (significant)")
  
  # mark significance
  res_tax$Significant <- ifelse(rownames(res_tax) %in% rownames(res_tax_sig), "Yes", "No")
  plot_taxa <- differential_plot_taxa(res_tax_sig, plot_top_n, plot_taxa_mode)
  res_tax$PlotSignificant <- ifelse(rownames(res_tax) %in% plot_taxa, "Yes", "No")
  
  # build plotting table (log-relative normalized values), if significant
  df <- NULL
  df1 <- NULL
  if (nrow(res_tax_sig) >= 1) {
    # scale matrix for heatmap
    OTU_input_sig <- OTU_input1[rownames(OTU_input1) %in% plot_taxa, , drop = FALSE]
    df1 <- scale(OTU_input_sig)
    
    # log-relative normalization for box/violin plots
    abund_table <- t(OTU_input)
    data_lr <- log((abund_table + 1) / (rowSums(abund_table) + ncol(abund_table)))
    data_lr <- as.data.frame(data_lr)
    
    groups <- group_index$Condition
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
  
  # colors
  if (!metagenomeseq_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid `metagenomeseq_color_palette`. Choose a valid RColorBrewer palette.")
  }
  unique_conditions <- unique(group_index$Condition)
  n_cond <- length(unique_conditions)
  max_n  <- RColorBrewer::brewer.pal.info[metagenomeseq_color_palette, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, min(max_n, n_cond))), metagenomeseq_color_palette)
  colors <- colorRampPalette(base_cols)(n_cond)
  if (show_head && show_colors) {
    cat("\n--- colors (first few) ---\n"); print(utils::head(colors, head_n))
  }
  log_head_vec(unique_conditions, "Condition levels")
  
  # plots
  plot_context <- md_differential_context("metagenomeseq", environment())
  rendered <- md_differential_render(plot_context, plot_method)
  p1 <- rendered$plot
  individual_plots <- rendered$individual_plots
  
  # summary text
  text_metagenomeseq_summary <- if (exists("res_tax_sig") && nrow(res_tax_sig) >= 1) {
    paste("Total of ", nrow(res_tax_sig), " taxa were identified as significant.", sep = "")
  } else if (identical(index_pvalue, "padj")) {
    "No significant taxa were identified. Adjust the FDR value or change the test correction method."
  } else {
    "No significant taxa were identified. Adjust the P-value value or change the test correction method."
  }
  
  return(list(
    metagenomeseq_result_summary   = text_metagenomeseq_summary,
    metagenomeseq_result_significant = if (exists("res_tax_sig")) res_tax_sig else NULL,
    metagenomeseq_result_table     = res_tax,
    total_counts                   = parent_seq_count,
    plot                           = p1,
    individual_plots               = individual_plots,
    plot_context = plot_context
  ))
}
