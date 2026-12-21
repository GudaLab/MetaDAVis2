md_presence_plot_labels <- c(accumulation = "Accumulation", composition = "Core, shared and singleton composition",
  binary_heatmap = "Presence / absence heatmap", occupancy_spectrum = "Occupancy spectrum",
  sample_richness = "Observed features per sample / genome", sample_composition = "Composition per sample / genome",
  similarity_heatmap = "Jaccard similarity heatmap", ordination = "Jaccard PCoA")

md_presence_figures <- function(binary, occupancy, sample_summary, pairwise, entity,
                                heatmap_scope = "topn", heatmap_top_n = 50,
                                sample_order = "condition", labels = FALSE) {
  heatmap_scope <- match.arg(heatmap_scope, c("all", "topn"))
  sample_order <- match.arg(sample_order, c("condition", "cluster", "input"))
  if (length(heatmap_top_n) != 1 || !is.finite(heatmap_top_n) || heatmap_top_n < 1 || heatmap_top_n != as.integer(heatmap_top_n))
    stop("Choose a positive integer for the presence heatmap Top N.")
  n <- ncol(binary); feature <- if (entity == "taxon") "Taxon" else "Gene"
  feature_plural <- if (entity == "taxon") "taxa" else "gene clusters"
  unit <- if (entity == "taxon") "Sample" else "Genome"
  ids <- colnames(binary)
  groups <- if ("Condition" %in% names(sample_summary)) as.character(sample_summary$Condition) else rep(paste("All", tolower(paste0(unit, "s"))), n)
  palette <- c(Core = "#2166AC", Shared = "#FDAE61", Singleton = "#B2182B", Absent = "#BDBDBD")
  distance <- matrix(0, n, n, dimnames = list(ids, ids))
  ij <- cbind(match(pairwise$Unit_1, ids), match(pairwise$Unit_2, ids))
  distance[ij] <- pairwise$Jaccard_dissimilarity
  distance[ij[, 2:1, drop = FALSE]] <- pairwise$Jaccard_dissimilarity
  nonempty <- which(colSums(binary) > 0)
  diag(distance)[colSums(binary) == 0] <- NA_real_
  ordered <- seq_len(n)
  if (sample_order == "condition") ordered <- order(match(groups, unique(groups)), seq_len(n))
  if (sample_order == "cluster" && length(nonempty) > 1) {
    clustered <- stats::hclust(stats::as.dist(distance[nonempty, nonempty, drop = FALSE]), method = "average")$order
    ordered <- c(nonempty[clustered], setdiff(seq_len(n), nonempty))
  }
  ticks <- function(count, maximum = 30L) if (isTRUE(labels) || count <= maximum) seq_len(count) else unique(round(seq(1, count, length.out = maximum)))
  variance <- apply(binary, 1, stats::var)
  selected <- seq_len(nrow(binary))
  if (heatmap_scope == "topn") {
    ranked <- order(-variance, seq_along(variance))
    selected <- sort(head(ranked, as.integer(heatmap_top_n)))
  }
  shown <- binary[selected, ordered, drop = FALSE]
  cells <- data.frame(X = rep(seq_len(ncol(shown)), each = nrow(shown)),
    Y = rep(rev(seq_len(nrow(shown))), times = ncol(shown)), Present = as.vector(shown))
  yt <- ticks(nrow(shown)); xt <- ticks(ncol(shown))
  heatmap <- ggplot2::ggplot(cells, ggplot2::aes(x = X, y = Y, fill = factor(Present, levels = c(0,1)))) +
    ggplot2::geom_raster() + ggplot2::scale_fill_manual(values = c("#EEEEEE", "#2166AC"), labels = c("Absent (0)", "Present (1)"), drop = FALSE, name = "Presence") +
    ggplot2::scale_x_continuous(breaks = xt, labels = colnames(shown)[xt], expand = c(0,0)) +
    ggplot2::scale_y_continuous(breaks = nrow(shown) + 1 - yt, labels = rownames(shown)[yt], expand = c(0,0)) +
    ggplot2::labs(title = "Presence / absence", subtitle = paste(nrow(shown), "of", nrow(binary), feature_plural, "; sample order:", sample_order),
      x = paste0(unit, "s"), y = feature, caption = "Top N uses variance of binary presence. All observations remain in the generated matrix; dense axis labels are thinned.") +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, size = 7), axis.text.y = ggplot2::element_text(size = 7))
  spectrum <- data.frame(Present_in = 0:n, Feature_count = tabulate(rowSums(binary) + 1L, nbins = n + 1L))
  spectrum$Category <- ifelse(spectrum$Present_in == 0, "Absent", ifelse(spectrum$Present_in == n, "Core", ifelse(spectrum$Present_in == 1, "Singleton", "Shared")))
  spectrum_plot <- ggplot2::ggplot(spectrum, ggplot2::aes(x = Present_in, y = Feature_count, fill = Category)) +
    ggplot2::geom_col() + ggplot2::scale_fill_manual(values = palette) + ggplot2::theme_bw() +
    ggplot2::labs(title = "Occupancy spectrum", x = paste("Number of", tolower(paste0(unit, "s")), "with presence"), y = paste("Number of", feature_plural))
  richness <- data.frame(Unit = ids, Observed_features = colSums(binary), Condition = groups)
  if (length(unique(groups)) > 1) {
    richness_plot <- ggplot2::ggplot(richness, ggplot2::aes(x = Condition, y = Observed_features, color = Condition)) +
      ggplot2::geom_boxplot(outlier.shape = NA, color = "#555555") +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 2026), alpha = 0.6) +
      ggplot2::labs(x = "Condition", caption = "Each point is one sample; this figure is descriptive.")
  } else {
    richness$Unit <- factor(richness$Unit, levels = ids[ordered])
    richness_plot <- ggplot2::ggplot(richness, ggplot2::aes(x = Unit, y = Observed_features)) +
      ggplot2::geom_col(fill = "#2166AC") + ggplot2::scale_x_discrete(breaks = ids[ordered][ticks(n)]) + ggplot2::labs(x = unit)
  }
  richness_plot <- richness_plot + ggplot2::theme_bw() + ggplot2::labs(title = paste("Observed", feature_plural, "per", tolower(unit)), y = paste("Observed", feature_plural)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "none")
  categories <- c("Core", "Shared", "Singleton")
  per_unit <- vapply(categories, function(k) colSums(binary[occupancy$Category == k, , drop = FALSE]), numeric(n))
  composition <- data.frame(Unit = rep(ids, times = 3), Category = rep(categories, each = n), Count = as.vector(per_unit))
  composition$Unit <- factor(composition$Unit, levels = ids[ordered])
  composition$Category <- factor(composition$Category, levels = categories)
  sample_plot <- ggplot2::ggplot(composition, ggplot2::aes(x = Unit, y = Count, fill = Category)) +
    ggplot2::geom_col() + ggplot2::scale_fill_manual(values = palette) + ggplot2::scale_x_discrete(breaks = ids[ordered][ticks(n)]) +
    ggplot2::theme_bw() + ggplot2::labs(title = paste("Presence composition per", tolower(unit)), x = unit, y = paste("Number of", feature_plural)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, size = 7))
  similarity <- 1 - distance[ordered, ordered, drop = FALSE]
  sim_cells <- data.frame(X = rep(seq_len(n), each = n), Y = rep(rev(seq_len(n)), times = n), Similarity = as.vector(similarity))
  sim_plot <- ggplot2::ggplot(sim_cells, ggplot2::aes(x = X, y = Y, fill = Similarity)) + ggplot2::geom_raster() +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#08306B", limits = c(0,1), na.value = "#BDBDBD") +
    ggplot2::scale_x_continuous(breaks = ticks(n), labels = ids[ordered][ticks(n)], expand = c(0,0)) +
    ggplot2::scale_y_continuous(breaks = n + 1 - ticks(n), labels = ids[ordered][ticks(n)], expand = c(0,0)) +
    ggplot2::coord_fixed() + ggplot2::theme_bw() + ggplot2::labs(title = "Jaccard similarity", x = unit, y = unit,
      caption = "1 = identical observed features; 0 = no shared features. Empty/empty comparisons are undefined (grey).") +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, size = 7), axis.text.y = ggplot2::element_text(size = 7))

  scores <- data.frame(Unit = ids, PCoA1 = NA_real_, PCoA2 = NA_real_, Condition = groups, Included = colSums(binary) > 0)
  percentages <- c(0,0); correction <- 0
  note <- "Jaccard dissimilarity; Lingoes correction; zero-feature units excluded."
  if (length(nonempty) < 2) {
    ord_plot <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "PCoA needs at least two nonempty samples / genomes.") + ggplot2::theme_void()
    note <- "Fewer than two nonempty units; no PCoA fitted."
  } else {
    d <- distance[nonempty, nonempty, drop = FALSE]
    if (max(d) <= .Machine$double.eps) {
      scores[nonempty, c("PCoA1", "PCoA2")] <- 0
      note <- "All nonempty units have identical presence profiles; all coordinates are zero."
    } else {
      fit <- vegan::wcmdscale(stats::as.dist(d), k = min(2L, length(nonempty) - 1L), eig = TRUE, add = "lingoes")
      coords <- as.matrix(fit$points)
      scores$PCoA1[nonempty] <- coords[,1]
      scores$PCoA2[nonempty] <- if (ncol(coords) >= 2) coords[,2] else 0
      positive <- pmax(fit$eig, 0)
      percentages[seq_len(min(2L, ncol(coords)))] <- 100 * head(positive, min(2L, ncol(coords))) / sum(positive)
      correction <- fit$ac
    }
    ord_plot <- ggplot2::ggplot(scores[scores$Included, , drop = FALSE], ggplot2::aes(x = PCoA1, y = PCoA2, color = Condition)) +
      ggplot2::geom_point(size = 2.5, alpha = 0.75) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Jaccard PCoA", x = sprintf("PCoA1 (%.1f%%)", percentages[1]), y = sprintf("PCoA2 (%.1f%%)", percentages[2]), caption = note)
    if (isTRUE(labels)) ord_plot <- ord_plot + ggplot2::geom_text(ggplot2::aes(label = Unit), check_overlap = TRUE, vjust = -0.6, size = 2.5)
  }
  heatmap_features <- data.frame(Feature = rownames(binary)[selected], Presence_variance = variance[selected], Prevalence_percent = 100 * rowMeans(binary)[selected], row.names = NULL)
  names(heatmap_features)[1] <- feature
  heatmap_values <- data.frame(Feature = rownames(shown), shown, check.names = FALSE, row.names = NULL)
  names(heatmap_values)[1] <- feature
  similarity_values <- data.frame(Unit = rownames(similarity), similarity, check.names = FALSE, row.names = NULL)
  list(plots = list(binary_heatmap = heatmap, occupancy_spectrum = spectrum_plot, sample_richness = richness_plot,
      sample_composition = sample_plot, similarity_heatmap = sim_plot, ordination = ord_plot),
    tables = list(heatmap_features = heatmap_features, heatmap_values = heatmap_values,
      occupancy_spectrum = spectrum, sample_composition = composition, similarity = similarity_values, ordination = scores,
      ordination_info = data.frame(Method = "Jaccard PCoA", Lingoes_constant = correction, PCoA1_percent = percentages[1], PCoA2_percent = percentages[2], Note = note)))
}
