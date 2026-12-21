library("ComplexHeatmap")
library("scales")
library("ggplotify")
library("circlize")
library("RColorBrewer")

set.seed(123)
heatmap_abundance <- function(
    OTU_input,
    group_index,
    heatmap_clustering_method_rows,
    heatmap_clustering_method_columns,
    heatmap_color_palette,
    heatmap_normalization,
    heatmap_row_names,
    heatmap_row_names_size,
    heatmap_column_names,
    heatmap_column_names_size,
    heatmap_row_dend,
    heatmap_column_dend,
    show_head = TRUE,
    head_n = 5,
    show_colors = TRUE,
    taxa_scope = "all",
    taxa_top_n = 50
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
  
  heatmap_row_dend    <- as.logical(heatmap_row_dend)
  heatmap_column_dend <- as.logical(heatmap_column_dend)
  
  taxa_scope <- match.arg(taxa_scope, c("all", "topn"))
  OTU_input <- as.matrix(OTU_input)
  storage.mode(OTU_input) <- "double"
  if (any(!is.finite(OTU_input)) || any(OTU_input < 0)) stop("Heatmap abundances must be finite, non-missing and nonnegative.")
  if (ncol(OTU_input) < 2) stop("Heatmaps need at least two active samples.")
  OTU_input <- OTU_input[rowSums(OTU_input) > 0, , drop = FALSE]
  if (!nrow(OTU_input)) stop("No nonzero taxa are available for the heatmap.")
  available_taxa <- nrow(OTU_input)
  variances <- apply(OTU_input, 1, stats::var)
  if (taxa_scope == "topn") {
    if (length(taxa_top_n) != 1 || !is.finite(taxa_top_n) || taxa_top_n < 1 || taxa_top_n != as.integer(taxa_top_n))
      stop("Choose a positive integer for Top N taxa.")
    keep <- names(sort(variances, decreasing = TRUE))[seq_len(min(as.integer(taxa_top_n), available_taxa))]
    OTU_input <- OTU_input[rownames(OTU_input) %in% keep, , drop = FALSE]
  }
  selected_data <- OTU_input
  selection_note <- paste(nrow(OTU_input), "of", available_taxa, "nonzero taxa;",
    if (taxa_scope == "topn") "most variable taxa selected before normalization." else "all taxa selected.")
  sample_rows <- match(colnames(OTU_input), as.character(group_index$Samples))
  if (anyNA(sample_rows)) stop("Heatmap sample IDs do not match the loaded metadata.")
  group_index <- group_index[sample_rows, , drop = FALSE]
  log_head(OTU_input, "OTU_input (filtered: row sums > 0)")
  
  # ----- normalization -----
  if (heatmap_normalization == "scale") {
    df1 <- suppressWarnings(scale(OTU_input))  # Z-score across columns
  } else if (heatmap_normalization == "minmax") {
    minima <- apply(OTU_input, 2, min)
    ranges <- apply(OTU_input, 2, max) - minima
    ranges[ranges == 0] <- 1
    df1 <- sweep(sweep(OTU_input, 2, minima, "-"), 2, ranges, "/")
  } else if (heatmap_normalization == "log") {
    df1 <- log(OTU_input + 1)
  } else if (heatmap_normalization == "row") {
    df1 <- sweep(OTU_input, 1, rowSums(OTU_input), "/")
  } else if (heatmap_normalization == "column") {
    df1 <- sweep(OTU_input, 2, colSums(OTU_input), "/")
  } else {
    df1 <- OTU_input
  }
  df1 <- as.matrix(df1)
  df1[!is.finite(df1)] <- 0
  log_head(df1, paste0("df1 (after '", heatmap_normalization, "' normalization)"))
  
  # ----- palette checks & construction -----
  if (!heatmap_color_palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid heatmap_color_palette. Choose a valid palette from RColorBrewer.")
  }
  # Breakpoints for color mapping; adapt to data when not scaled
  if (heatmap_normalization %in% c("scale")) {
    breaks <- c(-4, 0, 4)
  } else {
    rng <- range(df1, finite = TRUE)
    mid <- mean(rng)
    breaks <- c(rng[1], mid, rng[2])
    if (is.finite(mid) && rng[1] == rng[2]) breaks <- c(mid - 0.5, mid, mid + 0.5)
    if (!is.finite(mid)) breaks <- c(-4, 0, 4)  # fallback
  }
  base_cols <- RColorBrewer::brewer.pal(3, heatmap_color_palette)
  color_scheme <- circlize::colorRamp2(breaks, base_cols)
  if (show_head && show_colors) {
    cat("\n--- heatmap color breakpoints ---\n"); print(breaks)
    cat("\n--- base colors ---\n"); print(base_cols)
  }
  
  # ----- sample annotation -----
  conds <- unique(group_index$Condition)
  n_cond <- length(conds)
  max_n  <- RColorBrewer::brewer.pal.info[heatmap_color_palette, "maxcolors"]
  anno_base <- RColorBrewer::brewer.pal(min(max_n, max(3, min(max_n, n_cond))), heatmap_color_palette)
  anno_cols <- colorRampPalette(anno_base)(n_cond)
  names(anno_cols) <- conds
  if (show_head && show_colors) {
    msg <- paste0(
      "\n--- colors (first few) ---\n",
        paste(utils::capture.output(utils::head(anno_cols, head_n)), collapse = "\n"),
      "\n"
    )
    cat(msg, file = stderr()); flush.console()
  }
  log_head_vec(conds, "Condition levels (annotation)")
  
  ha <- ComplexHeatmap::HeatmapAnnotation(
    Group = group_index$Condition,
    annotation_height = grid::unit(4, "mm"),
    col = list(Group = anno_cols)
  )
  
  # ----- build heatmap -----
  p <- ComplexHeatmap::Heatmap(
    df1, name = ifelse(heatmap_normalization == "scale", "Z", "Value"),
    show_row_names = heatmap_row_names,
    row_names_gp = grid::gpar(fontsize = heatmap_row_names_size),
    show_column_names = heatmap_column_names,
    column_names_gp = grid::gpar(fontsize = heatmap_column_names_size),
    show_row_dend = heatmap_row_dend,
    show_column_dend = heatmap_column_dend,
    cluster_rows = nrow(df1) > 1,
    cluster_columns = ncol(df1) > 1,
    top_annotation = ha,
    col = color_scheme,
    clustering_method_columns = heatmap_clustering_method_columns,
    clustering_method_rows = heatmap_clustering_method_rows
  )
  
  # Transfer the completed drawing rather than the live ComplexHeatmap object.
  # Its internal environments can unwind a background serialization without
  # producing a result file. Grid grobs remain drawable after the worker exits.
  drawing <- grid::grid.grabExpr(ComplexHeatmap::draw(p), warn = 0)
  q <- ggplotify::as.ggplot(drawing)
  
  return(list(plot = drawing, plot1 = q, taxa = rownames(selected_data), selected_data = selected_data,
    heatmap_data = df1, taxa_scope = taxa_scope, selection_note = selection_note))
}
