# Complementary analyses for taxonomy profiles; no inferred functional data.
md_simper <- function(data, group1, group2, permutations = 999, top_n = 20, seed = 2026,
                      cumulative_pct = 100, strata = "") {
  x <- md_abundances(data)
  groups <- as.character(data[[7]][colnames(x), "Condition"])
  if (length(group1) != 1 || length(group2) != 1 || identical(group1, group2) || !all(c(group1, group2) %in% groups)) stop("Select two different conditions from the loaded metadata.")
  keep <- groups %in% c(group1, group2)
  x <- x[, keep, drop = FALSE]
  groups <- factor(groups[keep], levels = c(group1, group2))
  if (min(table(groups)) < 2) stop("SIMPER needs at least two samples in each selected condition.")
  rel <- sweep(x, 2, colSums(x), "/")
  rel <- rel[rowSums(rel) > 0, , drop = FALSE]
  if (!any(vegan::vegdist(t(rel), "bray") > 0)) stop("All selected samples have identical compositions.")
  set.seed(seed)
  perm_control <- as.integer(permutations)
  if (nzchar(strata)) {
    metadata <- data[[7]][colnames(x), , drop = FALSE]
    if (!strata %in% names(metadata) || anyNA(metadata[[strata]])) stop("Choose a complete metadata column for permutation blocks.")
    perm_control <- permute::how(nperm = as.integer(permutations), blocks = factor(metadata[[strata]]))
  }
  fit <- vegan::simper(t(rel), group = groups, permutations = perm_control)[[1]]
  table <- data.frame(Taxon = fit$species, Average_contribution = fit$average,
    Contribution_percent = 100 * fit$average / fit$overall, SD = fit$sd,
    Mean_group1_percent = 100 * fit$ava, Mean_group2_percent = 100 * fit$avb,
    P_value = if (length(fit$p)) fit$p else rep(NA_real_, length(fit$average)), row.names = NULL)
  table$Group1 <- group1; table$Group2 <- group2
  table$FDR <- stats::p.adjust(table$P_value, method = "BH")
  table <- table[order(table$Average_contribution, decreasing = TRUE), , drop = FALSE]
  table$Cumulative_percent <- cumsum(table$Contribution_percent)
  cutoff <- which(table$Cumulative_percent >= cumulative_pct)[1]
  if (is.na(cutoff)) cutoff <- nrow(table)
  view <- head(table, min(as.integer(top_n), cutoff))
  view$Taxon <- factor(view$Taxon, levels = rev(view$Taxon))
  plot <- ggplot2::ggplot(view, ggplot2::aes(x = Contribution_percent, y = Taxon)) +
    ggplot2::geom_col(fill = "#3c8dbc") + ggplot2::theme_bw() +
    ggplot2::labs(title = "Taxa contributing to Bray-Curtis dissimilarity", subtitle = paste(group1, "versus", group2),
      x = "Contribution to average dissimilarity (%)", y = NULL)
  cumulative <- table; cumulative$Rank <- seq_len(nrow(cumulative))
  cumulative_plot <- ggplot2::ggplot(cumulative, ggplot2::aes(x = Rank, y = Cumulative_percent)) +
    ggplot2::geom_line(color = "#3c8dbc") + ggplot2::geom_hline(yintercept = cumulative_pct, linetype = 2) +
    ggplot2::theme_bw() + ggplot2::labs(title = "Cumulative SIMPER contribution", x = "Taxa ranked by average contribution", y = "Cumulative contribution (%)")
  abundance_plot <- ggplot2::ggplot(view, ggplot2::aes(x = Mean_group1_percent, y = Mean_group2_percent, color = Contribution_percent)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_abline(linetype = 2) + ggplot2::scale_color_viridis_c() +
    ggplot2::theme_bw() + ggplot2::labs(title = "Mean abundance of contributing taxa", x = paste(group1, "mean (%)"), y = paste(group2, "mean (%)"), color = "Contribution (%)")
  list(plot = plot, plots = list(taxon_contributions = plot, cumulative_contributions = cumulative_plot, group_mean_abundances = abundance_plot), tables = list(simper = table,
    comparison = data.frame(Group1 = group1, Group2 = group2, Mean_Bray_Curtis = fit$overall)),
    summary = "SIMPER is descriptive: abundant or variable taxa can contribute strongly without being differentially abundant. Inspect permutation p-values and BH FDR alongside the contributions.")
}

md_compare_profiles <- function(data, reference, distance = "bray", permutations = 999, seed = 2026,
                               correlation = "spearman", axes_n = 2, labels = FALSE) {
  if (!identical(data[[6]], reference[[6]])) stop("Both profiles must use the same taxonomic rank.")
  if (!is.null(data$source) && !is.null(reference$source) && identical(data$source, reference$source)) stop("Choose a different reference profiler / database.")
  a <- md_abundances(data); b <- md_abundances(reference)
  shared <- intersect(colnames(a), colnames(b))
  if (length(shared) < 4) stop("At least four matching samples are required to compare profiles.")
  a <- a[, shared, drop = FALSE]; b <- b[, shared, drop = FALSE]
  get_distance <- function(x) {
    rel <- sweep(x, 2, colSums(x), "/")
    if (distance == "bray") vegan::vegdist(t(rel), method = "bray")
    else if (distance == "jaccard") vegan::vegdist(t(rel), method = "jaccard", binary = TRUE)
    else stop("Choose Bray-Curtis or Jaccard distance.")
  }
  da <- get_distance(a); db <- get_distance(b)
  if (stats::sd(as.numeric(da)) == 0 || stats::sd(as.numeric(db)) == 0) stop("Profile distances must vary across samples.")
  axes <- function(d) {
    coords <- as.matrix(vegan::wcmdscale(d, k = min(as.integer(axes_n), length(shared) - 2L), add = "lingoes", eig = TRUE)$points)
    if (ncol(coords) < 2) coords <- cbind(coords, Axis2 = 0)
    coords
  }
  aa <- axes(da); bb <- axes(db)
  set.seed(seed)
  mantel <- vegan::mantel(da, db, method = correlation, permutations = as.integer(permutations), parallel = 1)
  protest <- vegan::protest(aa, bb, permutations = as.integer(permutations))
  fit <- vegan::procrustes(aa, bb, symmetric = TRUE)
  points <- data.frame(Samples = shared, Condition = data[[7]][shared, "Condition"],
    Active_axis1 = fit$X[,1], Active_axis2 = fit$X[,2],
    Reference_axis1 = fit$Yrot[,1], Reference_axis2 = fit$Yrot[,2],
    Residual = as.numeric(stats::residuals(fit)), row.names = NULL)
  plot <- ggplot2::ggplot(points, ggplot2::aes(color = Condition)) +
    ggplot2::geom_segment(ggplot2::aes(x = Reference_axis1, y = Reference_axis2,
      xend = Active_axis1, yend = Active_axis2), alpha = 0.6, arrow = grid::arrow(length = grid::unit(0.07, "inches"))) +
    ggplot2::geom_point(ggplot2::aes(x = Active_axis1, y = Active_axis2), size = 2) +
    ggplot2::coord_equal() + ggplot2::theme_bw() +
    ggplot2::labs(title = "Profiler agreement: Procrustes alignment", subtitle = "Arrows connect reference to active-profile coordinates", x = "Axis 1", y = "Axis 2")
  if (isTRUE(labels)) plot <- plot + ggplot2::geom_text(ggplot2::aes(x = Active_axis1, y = Active_axis2, label = Samples), size = 2.5, check_overlap = TRUE)
  pair_table <- data.frame(Active_distance = as.numeric(da), Reference_distance = as.numeric(db))
  distance_plot <- ggplot2::ggplot(pair_table, ggplot2::aes(x = Reference_distance, y = Active_distance)) +
    ggplot2::geom_point(alpha = 0.3, color = "#3c8dbc") + ggplot2::theme_bw() +
    ggplot2::labs(title = "Agreement of sample distances", subtitle = "Descriptive; pairs share samples")
  residual_plot <- ggplot2::ggplot(points, ggplot2::aes(x = Condition, y = Residual, color = Condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA) + ggplot2::geom_jitter(width = 0.1, alpha = 0.6) + ggplot2::theme_bw() +
    ggplot2::labs(title = "Procrustes residuals by condition", y = "Alignment residual", x = NULL)
  stats <- data.frame(Test = c(paste("Mantel", correlation, "(all pairwise distances)"), paste("PROTEST (", ncol(aa), "PCoA axes)")),
    Statistic = c(unname(mantel$statistic), unname(protest$t0)),
    P_value = c(mantel$signif, protest$signif), Shared_samples = length(shared),
    Distance = distance, Active_profile = data$profiler, Reference_profile = reference$profiler)
  list(plot = plot, plots = list(procrustes = plot, distance_agreement = distance_plot, alignment_residuals = residual_plot), tables = list(agreement_tests = stats, aligned_samples = points,
    sample_matching = data.frame(Profile = c("Active", "Reference"), Total_samples = c(ncol(data[[4]]), ncol(reference[[4]])),
      Shared_samples = length(shared), Excluded_samples = c(ncol(data[[4]]), ncol(reference[[4]])) - length(shared))),
    summary = paste("Compares sample-to-sample structure, without matching taxa across taxonomies. Agreement is not accuracy. Mantel method:", correlation,
      "; PROTEST axes:", ncol(aa), ". The alignment figure shows the first two axes. Active QC filters apply only to the active profile; the reference is imported at the same rank without those filters."))
}
