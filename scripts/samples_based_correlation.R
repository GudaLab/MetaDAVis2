source("scripts/plot_export_views.R", local = TRUE)
library(ggpubr)
library(GGally)
library(ggplot2)
library(dplyr)

samples_based_correlation_plot_table <- function(
    OTU_input,
    group_index,
    method,
    labe_size,
    group1,
    select_sample_geom_shape,
    show_head = TRUE,
    head_n = 5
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

  
  # 1) subset metadata to selected groups
  group_index <- subset(group_index, (group_index$Condition %in% group1))
  log_head(group_index, "group_index (filtered to group1)")
  
  # 2) transpose OTU -> samples as rows
  OTU_input <- as.data.frame(t(OTU_input))
  log_head(OTU_input, "OTU_input (transposed; samples as rows)")
  
  # 3) rownames -> first column
  OTU_input <- tibble::rownames_to_column(OTU_input, "Samples")
  log_head(OTU_input, "OTU_input (with 'Samples' column)")
  
  # 4) keep only samples present in metadata
  OTU_input <- OTU_input[OTU_input$Samples %in% group_index$Samples, ]
  log_head(OTU_input, "OTU_input (matched to metadata Samples)")
  
  # 5) first column back to rownames
  OTU_input <- OTU_input %>% tibble::remove_rownames() %>% tibble::column_to_rownames(var = "Samples")
  
  # 6) transpose back so taxa as rows (GGally::ggcorr expects variables as columns)
  OTU_input <- as.data.frame(t(OTU_input))
  log_head(OTU_input, "OTU_input (final for ggcorr)")
  
  # 7) correlation matrix computed directly (GGally::ggcorr leaves blank bands when some
  #    samples give NA correlations; building it by hand guarantees a clean, gap-free triangle)
  mat <- as.matrix(OTU_input)
  storage.mode(mat) <- "numeric"
  # drop constant (zero-variance) samples: they yield NA correlations and tear the matrix apart
  nonconst <- vapply(seq_len(ncol(mat)),
                     function(k) { v <- stats::var(mat[, k], na.rm = TRUE); is.finite(v) && v > 0 },
                     logical(1))
  mat <- mat[, nonconst, drop = FALSE]
  if (ncol(mat) < 2) stop("Need at least two samples with non-zero variance to compute correlations.")
  vars <- colnames(mat)
  cormat <- stats::cor(mat, method = method, use = "pairwise.complete.obs")
  cormat[!is.finite(cormat)] <- NA

  # long format, upper triangle only, NA cells dropped
  cordf <- data.frame(
    Var1 = factor(rep(vars, times = length(vars)), levels = vars),
    Var2 = factor(rep(vars, each  = length(vars)), levels = vars),
    corr = as.vector(cormat),
    stringsAsFactors = FALSE
  )
  cordf <- cordf[as.integer(cordf$Var1) < as.integer(cordf$Var2) & !is.na(cordf$corr), , drop = FALSE]
  cordf$corr <- round(cordf$corr, 2)
  log_head(cordf, "cordf (long correlation table)")

  # Render each geometry from the same completed correlation coefficients.
  geom_shape <- if (length(select_sample_geom_shape)) select_sample_geom_shape else "circle"
  p <- md_correlation_view(cordf, geom_shape, labe_size, "samples")
  export_context <- list(kind = "samples", shape = geom_shape, label_size = labe_size, method = method)

  return(list(plot = p, data = cordf, plot_context = export_context))
}
