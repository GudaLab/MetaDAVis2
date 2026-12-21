# Requires: ALDEx2, ggplot2, tibble, dplyr, RColorBrewer, ComplexHeatmap, ggplotify, circlize
# ALDEx2 compositional (CLR) two-group differential abundance, returning the SAME
# structure and plot types as the other differential-abundance methods (DESeq2 etc.).
library("ggplot2")
library("tibble")
library("dplyr")
library("RColorBrewer")
library("ComplexHeatmap")
library("ggplotify")
source("scripts/differential_plot_helpers.R")

aldex2_summary <- function(
    OTU_input,
    group_index,
    index_pvalue,
    group1,
    group2,
    plot_method,
    alpha,
    aldex2_color_palette,
    mc_samples = 128,
    test_type  = "t",          # "t" (Welch) or "wilcox"
    show_plot_labels = TRUE,
    plot_top_n = 25,
    plot_taxa_mode = "all",
    show_head = TRUE,
    head_n = 5
){
  log_head <- function(x, label){
    if (show_head) {
      cat(paste0("\n--- ", label, " (head ", head_n, ") ---\n",
                 paste(utils::capture.output(utils::head(x, head_n)), collapse = "\n"), "\n"),
          file = stderr()); flush.console()
    }
  }
  if (!requireNamespace("ALDEx2", quietly = TRUE)) {
    stop("Package 'ALDEx2' is required. Install with BiocManager::install('ALDEx2').")
  }
  if (group1 == group2) {
    return(list(aldex2_result_summary = "Please select different group in condition1 or condition2"))
  }

  # keep only target groups, align OTU columns to metadata
  group_index <- subset(group_index, group_index$Condition %in% c(group1, group2))
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  OTU_input <- OTU_input[match(group_index$Samples, OTU_input$Samples), , drop = FALSE]
  OTU_input <- OTU_input %>% tibble::remove_rownames() %>% tibble::column_to_rownames("Samples")
  OTU_input <- as.data.frame(t(OTU_input))
  OTU_input <- OTU_input[rowSums(OTU_input[]) > 0, , drop = FALSE]
  log_head(OTU_input, "OTU_input (aligned & filtered taxa)")

  parent_seq_count <- as.data.frame(colSums(OTU_input))
  parent_seq_count <- tibble::rownames_to_column(parent_seq_count, "Samples")
  colnames(parent_seq_count)[2] <- "Total_counts"

  counts <- as.matrix(OTU_input[, group_index$Samples, drop = FALSE])
  storage.mode(counts) <- "integer"
  conds <- as.character(group_index$Condition)   # aligned to columns

  test_type <- if (identical(test_type, "wilcox")) "t" else "t"  # aldex() computes both t & wilcox when test="t"
  ax <- ALDEx2::aldex(reads = counts, conditions = conds,
                      mc.samples = as.numeric(mc_samples), test = "t", effect = TRUE,
                      denom = "all", verbose = FALSE)
  log_head(ax, "ALDEx2 raw output")

  # ALDEx2 diff.btw is the median CLR (log2) difference between groups; effect is std. effect size
  p_raw <- if (identical(index_pvalue, "pvalue")) ax$we.ep  else ax$we.ep
  q_raw <- if (identical(index_pvalue, "pvalue")) ax$we.eBH else ax$we.eBH
  res_tax <- data.frame(
    OTU      = rownames(ax),
    Basemean = rowMeans(counts)[rownames(ax)],
    log2FC   = ax$diff.btw,
    effect   = ax$effect,
    PValue   = ax$we.ep,
    FDR      = ax$we.eBH,
    wilcox_p = ax$wi.ep,
    wilcox_FDR = ax$wi.eBH,
    stringsAsFactors = FALSE
  )
  res_tax$foldChange <- 2 ^ abs(res_tax$log2FC)
  res_tax <- res_tax[, c("OTU", "Basemean", "foldChange", "log2FC", "effect", "PValue", "FDR", "wilcox_p", "wilcox_FDR")]
  rownames(res_tax) <- res_tax$OTU
  res_tax <- res_tax[order(res_tax$FDR, res_tax$PValue), ]
  log_head(res_tax, "res_tax (ALDEx2 results)")

  # significance filter (same logic as the other methods)
  fold <- 1
  if (identical(index_pvalue, "padj")) {
    res_tax_sig <- subset(res_tax, FDR < alpha & fold < abs(log2FC))
  } else if (identical(index_pvalue, "pvalue")) {
    res_tax_sig <- subset(res_tax, PValue < alpha & ((log2FC >= 1) | (log2FC <= -1)))
  } else {
    stop("`index_pvalue` must be 'padj' or 'pvalue'.")
  }
  res_tax$Significant <- ifelse(rownames(res_tax) %in% rownames(res_tax_sig), "Yes", "No")
  plot_taxa <- differential_plot_taxa(res_tax_sig, plot_top_n, plot_taxa_mode)
  res_tax$PlotSignificant <- ifelse(rownames(res_tax) %in% plot_taxa, "Yes", "No")

  abund_table <- t(OTU_input)
  data_lr <- as.data.frame(log((abund_table + 1) / (rowSums(abund_table) + ncol(abund_table))))

  df <- NULL; df1 <- NULL
  if (nrow(res_tax_sig) >= 1) {
    OTU_input_sig <- OTU_input[rownames(OTU_input) %in% plot_taxa, , drop = FALSE]
    df1 <- scale(OTU_input_sig)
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
  }

  if (!aldex2_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid `aldex2_color_palette`. Choose a valid RColorBrewer palette.")
  }
  unique_conditions <- unique(group_index$Condition)
  n_cond <- length(unique_conditions)
  max_n  <- RColorBrewer::brewer.pal.info[aldex2_color_palette, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, min(max_n, n_cond))), aldex2_color_palette)
  colors <- grDevices::colorRampPalette(base_cols)(n_cond)

  plot_context <- md_differential_context("aldex2", environment())
  rendered <- md_differential_render(plot_context, plot_method)
  p1 <- rendered$plot
  individual_plots <- rendered$individual_plots

  text_summary <- if (nrow(res_tax_sig) >= 1) {
    paste0("Total of ", nrow(res_tax_sig), " taxa were identified as significant (ALDEx2).")
  } else if (identical(index_pvalue, "padj")) {
    "No significant taxa were identified. Adjust the FDR value or change the test correction method."
  } else {
    "No significant taxa were identified. Adjust the P-value value or change the test correction method."
  }

  list(
    aldex2_result_summary     = text_summary,           # [[1]]
    aldex2_result_significant = res_tax_sig,            # [[2]]
    aldex2_result_table       = res_tax,                # [[3]]
    aldex2_relative_frequency = as.data.frame(data_lr), # [[4]]
    total_counts              = parent_seq_count,       # [[5]]
    plot                      = p1,                     # [[6]]
    individual_plots          = individual_plots,        # [[7]]
    plot_context = plot_context
  )
}
