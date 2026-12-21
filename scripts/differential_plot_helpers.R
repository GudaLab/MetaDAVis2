source("scripts/differential_plot_exports.R", local = TRUE)

differential_individual_boxplots <- function(df, colors, y_label, facets_per_page = 25, ncol = 5, nrow = 5) {
  if (is.null(df) || !is.data.frame(df) || !nrow(df) || !"Taxa" %in% names(df)) {
    return(list())
  }

  taxa_levels <- unique(as.character(df$Taxa))
  taxa_levels <- taxa_levels[!is.na(taxa_levels) & nzchar(taxa_levels)]

  if (!length(taxa_levels)) {
    return(list())
  }

  condition_levels <- unique(as.character(df$Condition))
  condition_levels <- condition_levels[!is.na(condition_levels) & nzchar(condition_levels)]

  if (!is.null(colors) && length(colors) >= length(condition_levels) && is.null(names(colors))) {
    colors <- setNames(colors[seq_along(condition_levels)], condition_levels)
  }

  taxa_pages <- split(taxa_levels, ceiling(seq_along(taxa_levels) / facets_per_page))
  plots <- lapply(seq_along(taxa_pages), function(page_index) {
    taxa_page <- taxa_pages[[page_index]]
    plot_df <- df[df$Taxa %in% taxa_page, , drop = FALSE]
    plot_df$Taxa <- factor(plot_df$Taxa, levels = taxa_page)

    ggplot(plot_df, aes(Condition, Value, colour = Condition)) +
      ylab(y_label) +
      geom_boxplot() +
      geom_jitter(width = 0.2, alpha = 0.7) +
      theme_bw() +
      facet_wrap(~ Taxa, scales = "free", ncol = ncol, nrow = nrow) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
      scale_color_manual(values = colors)
  })

  names(plots) <- vapply(seq_along(taxa_pages), function(page_index) {
    start_index <- ((page_index - 1) * facets_per_page) + 1
    end_index <- min(page_index * facets_per_page, length(taxa_levels))
    paste0("Plot ", page_index, " (taxa ", start_index, "-", end_index, ")")
  }, character(1))

  plots
}

differential_plot_top_n <- function(plot_top_n, default = 25, minimum = 2, maximum = 100) {
  plot_top_n <- suppressWarnings(as.integer(plot_top_n))

  if (!length(plot_top_n) || is.na(plot_top_n[1])) {
    plot_top_n <- default
  }

  min(maximum, max(minimum, plot_top_n[1]))
}

differential_plot_taxa <- function(res_tax_sig, plot_top_n, plot_taxa_mode = "all") {
  if (is.null(res_tax_sig) || !is.data.frame(res_tax_sig) || !nrow(res_tax_sig)) {
    return(character(0))
  }

  taxa <- rownames(res_tax_sig)

  if (is.null(taxa) || any(!nzchar(taxa))) {
    taxa <- as.character(res_tax_sig[[1]])
  }

  taxa <- taxa[!is.na(taxa) & nzchar(taxa)]
  plot_taxa_mode <- tolower(as.character(plot_taxa_mode))
  if (!length(plot_taxa_mode) || is.na(plot_taxa_mode[1]) || !nzchar(plot_taxa_mode[1])) {
    plot_taxa_mode <- "all"
  } else {
    plot_taxa_mode <- plot_taxa_mode[1]
  }

  if (plot_taxa_mode %in% c("selected", "selected_number", "top_n", "limited")) {
    taxa[seq_len(min(length(taxa), differential_plot_top_n(plot_top_n)))]
  } else {
    taxa
  }
}

# Extra differential-abundance plot types shared across all pairwise methods:
#   "5" log2 fold-change bar plot, "6" MA plot, "7" Cleveland dot plot, "8" Manhattan plot.
# Columns are auto-detected so it works with each method's result table (res_tax). Wrapped in
# tryCatch so a plotting failure yields a message plot instead of an app error.
differential_extra_plots <- function(res_df, plot_method, show_labels = TRUE, top_n = 40) {
  blank <- function(msg) ggplot2::ggplot() + ggplot2::labs(title = msg) + ggplot2::theme_void()
  tryCatch({
    if (is.null(res_df) || !is.data.frame(res_df) || !nrow(res_df)) return(blank("No data to plot."))
    nm   <- names(res_df)
    pick <- function(cands) { h <- nm[tolower(nm) %in% tolower(cands)]; if (length(h)) h[1] else NA_character_ }
    eff  <- pick(c("log2FC", "log2FoldChange", "logFC", "lfc", "effect", "diff.btw", "coef", "estimate"))
    ab   <- pick(c("Basemean", "baseMean", "All_Mean", "All_mean_relative_frequency", "AveExpr", "rawMean", "mean_abundance", "abundance", "mean"))
    pv   <- pick(c("PValue", "pvalue", "p_value", "p.value", "pval"))
    fdr  <- pick(c("FDR", "padj", "p_adjust", "adj.P.Val", "qvalue", "q_value"))
    sigc <- pick(c("PlotSignificant", "Significant", "significant"))
    taxc <- pick(c("OTU", "Taxon", "taxon", "feature", "Feature", "name", "Name")); if (is.na(taxc)) taxc <- nm[1]

    d <- data.frame(
      taxon = as.character(res_df[[taxc]]),
      eff   = if (!is.na(eff)) suppressWarnings(as.numeric(res_df[[eff]])) else NA_real_,
      ab    = if (!is.na(ab))  suppressWarnings(as.numeric(res_df[[ab]]))  else NA_real_,
      p     = if (!is.na(pv))  suppressWarnings(as.numeric(res_df[[pv]]))
              else if (!is.na(fdr)) suppressWarnings(as.numeric(res_df[[fdr]])) else NA_real_,
      stringsAsFactors = FALSE
    )
    d$is_sig <- if (!is.na(sigc)) as.character(res_df[[sigc]]) %in% c("Yes", "yes", "TRUE", "Significant", "Sig") else (is.finite(d$p) & d$p < 0.05)
    sig_cols <- c("No" = "grey70", "Yes" = "#d73027")

    if (plot_method == "5") {                       # log2 fold-change bar plot
      ds <- d[d$is_sig & is.finite(d$eff), , drop = FALSE]
      if (!nrow(ds)) return(blank("No significant taxa with an effect size to plot."))
      ds <- ds[order(-abs(ds$eff)), , drop = FALSE][seq_len(min(nrow(ds), top_n)), , drop = FALSE]
      ds <- ds[order(ds$eff), , drop = FALSE]; ds$taxon <- factor(ds$taxon, levels = ds$taxon)
      ds$dir <- ifelse(ds$eff >= 0, "Up in condition2 (Test)", "Up in condition1 (Control)")
      ggplot2::ggplot(ds, ggplot2::aes(x = taxon, y = eff, fill = dir)) +
        ggplot2::geom_col() + ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c("Up in condition1 (Control)" = "#4575b4", "Up in condition2 (Test)" = "#d73027")) +
        ggplot2::labs(x = NULL, y = "log2 fold-change", fill = NULL, title = "Effect size of significant taxa") +
        ggplot2::theme_bw() + ggplot2::theme(legend.position = "top")

    } else if (plot_method == "6") {                # MA plot (all taxa)
      dd <- d[is.finite(d$eff) & is.finite(d$ab), , drop = FALSE]
      if (!nrow(dd)) return(blank("MA plot needs abundance and effect-size columns."))
      dd$Significant <- ifelse(dd$is_sig, "Yes", "No")
      g <- ggplot2::ggplot(dd, ggplot2::aes(x = ab, y = eff, color = Significant)) +
        ggplot2::geom_point(size = 2, alpha = 0.8) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        ggplot2::scale_x_log10() + ggplot2::scale_color_manual(values = sig_cols) +
        ggplot2::labs(x = "log10(mean abundance)", y = "log2 fold-change", title = "MA plot") +
        ggplot2::theme_bw()
      if (isTRUE(show_labels)) g <- g + ggplot2::geom_text(data = dd[dd$is_sig, , drop = FALSE],
            ggplot2::aes(label = taxon), size = 3, vjust = -0.6, show.legend = FALSE)
      g

    } else if (plot_method == "7") {                # Cleveland dot plot (significant taxa)
      ds <- d[d$is_sig & is.finite(d$eff), , drop = FALSE]
      if (!nrow(ds)) return(blank("No significant taxa with an effect size to plot."))
      ds <- ds[order(-abs(ds$eff)), , drop = FALSE][seq_len(min(nrow(ds), top_n)), , drop = FALSE]
      ds <- ds[order(ds$eff), , drop = FALSE]; ds$taxon <- factor(ds$taxon, levels = ds$taxon)
      ggplot2::ggplot(ds, ggplot2::aes(x = eff, y = taxon)) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = eff, y = taxon, yend = taxon), color = "grey60") +
        ggplot2::geom_point(ggplot2::aes(color = eff), size = 3) +
        ggplot2::scale_color_gradient2(low = "#4575b4", mid = "grey80", high = "#d73027", midpoint = 0) +
        ggplot2::labs(x = "log2 fold-change", y = NULL, color = "log2FC", title = "Cleveland dot plot (significant taxa)") +
        ggplot2::theme_bw()

    } else if (plot_method == "8") {                # Manhattan plot (all taxa)
      dd <- d[is.finite(d$p), , drop = FALSE]
      if (!nrow(dd)) return(blank("Manhattan plot needs a p-value column."))
      dd <- dd[order(dd$taxon), , drop = FALSE]; dd$idx <- seq_len(nrow(dd))
      dd$neglog <- -log10(pmax(dd$p, .Machine$double.xmin))
      dd$Significant <- ifelse(dd$is_sig, "Yes", "No")
      g <- ggplot2::ggplot(dd, ggplot2::aes(x = idx, y = neglog, color = Significant)) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_color_manual(values = sig_cols) +
        ggplot2::labs(x = "Taxon (ordered)", y = "-log10(p)", title = "Manhattan plot") +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
      if (isTRUE(show_labels)) g <- g + ggplot2::geom_text(data = dd[dd$is_sig, , drop = FALSE],
            ggplot2::aes(label = taxon), size = 3, vjust = -0.6, show.legend = FALSE)
      g

    } else {
      blank("Unknown plot type.")
    }
  }, error = function(e) blank(paste("Plot unavailable:", conditionMessage(e))))
}
