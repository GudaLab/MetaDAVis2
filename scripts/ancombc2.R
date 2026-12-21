# Requires: ANCOMBC, TreeSummarizedExperiment, SummarizedExperiment, S4Vectors,
#           ggplot2, RColorBrewer, ComplexHeatmap, ggplotify, circlize
# ANCOM-BC2 bias-corrected two-group differential abundance, returning the SAME
# structure and plot types as the other differential-abundance methods (DESeq2 etc.).
library("ggplot2")
library("tibble")
library("dplyr")
library("RColorBrewer")
library("ComplexHeatmap")
library("ggplotify")
source("scripts/differential_plot_helpers.R")

ancombc2_summary <- function(
    OTU_input,
    group_index,
    index_pvalue,
    group1,
    group2,
    plot_method,
    alpha,
    ancombc2_color_palette,
    prevalence_cut = 0.10,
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

  for (pkg in c("ANCOMBC", "TreeSummarizedExperiment", "SummarizedExperiment", "S4Vectors")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Install with BiocManager::install('", pkg, "').")
    }
  }

  if (group1 == group2) {
    return(list(ancombc2_result_summary = "Please select different group in condition1 or condition2"))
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

  # per-sample totals
  parent_seq_count <- as.data.frame(colSums(OTU_input))
  parent_seq_count <- tibble::rownames_to_column(parent_seq_count, "Samples")
  colnames(parent_seq_count)[2] <- "Total_counts"

  cond <- factor(group_index$Condition, levels = c(group1, group2))   # group1 = reference
  counts <- as.matrix(OTU_input[, group_index$Samples, drop = FALSE])
  storage.mode(counts) <- "integer"

  tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays  = S4Vectors::SimpleList(counts = counts),
    colData = S4Vectors::DataFrame(Condition = cond, row.names = colnames(counts))
  )

  out <- ANCOMBC::ancombc2(
    data = tse, assay_name = "counts",
    fix_formula = "Condition", group = "Condition",
    p_adj_method = "BH", prv_cut = as.numeric(prevalence_cut),
    lib_cut = 0, struc_zero = TRUE, neg_lb = FALSE,
    alpha = as.numeric(alpha), global = FALSE, verbose = FALSE
  )
  res <- out$res
  lfc_col <- grep("^lfc_Condition", names(res), value = TRUE)[1]
  p_col   <- grep("^p_Condition",   names(res), value = TRUE)[1]
  q_col   <- grep("^q_Condition",   names(res), value = TRUE)[1]
  taxon_col <- if ("taxon" %in% names(res)) "taxon" else names(res)[1]

  # build a DESeq2-style results table (log2 fold change = lfc / ln(2))
  res_tax <- data.frame(
    OTU      = as.character(res[[taxon_col]]),
    Basemean = rowMeans(counts)[as.character(res[[taxon_col]])],
    log2FC   = if (!is.na(lfc_col)) res[[lfc_col]] / log(2) else NA_real_,
    PValue   = if (!is.na(p_col)) res[[p_col]] else NA_real_,
    FDR      = if (!is.na(q_col)) res[[q_col]] else NA_real_,
    stringsAsFactors = FALSE
  )
  res_tax$foldChange <- 2 ^ abs(res_tax$log2FC)
  res_tax <- res_tax[, c("OTU", "Basemean", "foldChange", "log2FC", "PValue", "FDR")]
  rownames(res_tax) <- res_tax$OTU
  res_tax <- res_tax[order(res_tax$FDR, res_tax$PValue), ]
  log_head(res_tax, "res_tax (ANCOM-BC2 results)")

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

  # log-relative normalized table for box/violin plots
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

  # colors
  if (!ancombc2_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid `ancombc2_color_palette`. Choose a valid RColorBrewer palette.")
  }
  unique_conditions <- unique(group_index$Condition)
  n_cond <- length(unique_conditions)
  max_n  <- RColorBrewer::brewer.pal.info[ancombc2_color_palette, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, min(max_n, n_cond))), ancombc2_color_palette)
  colors <- grDevices::colorRampPalette(base_cols)(n_cond)

  # plots (same four types as the other methods)
  plot_context <- md_differential_context("ancombc2", environment())
  rendered <- md_differential_render(plot_context, plot_method)
  p1 <- rendered$plot
  individual_plots <- rendered$individual_plots

  text_summary <- if (nrow(res_tax_sig) >= 1) {
    paste0("Total of ", nrow(res_tax_sig), " taxa were identified as significant (ANCOM-BC2).")
  } else if (identical(index_pvalue, "padj")) {
    "No significant taxa were identified. Adjust the FDR value or change the test correction method."
  } else {
    "No significant taxa were identified. Adjust the P-value value or change the test correction method."
  }

  list(
    ancombc2_result_summary     = text_summary,      # [[1]]
    ancombc2_result_significant = res_tax_sig,       # [[2]]
    ancombc2_result_table       = res_tax,           # [[3]]
    ancombc2_relative_frequency = as.data.frame(data_lr), # [[4]]
    total_counts                = parent_seq_count,  # [[5]]
    plot                        = p1,                # [[6]]
    individual_plots            = individual_plots,   # [[7]]
    plot_context = plot_context
  )
}
