# Additional downstream analyses; values stay in their original measurement scale.
md_ecology_labels <- c(core = "Core microbiome", ordination = "Composition and dispersion",
  simper = "SIMPER taxon contributions", compare = "Profiler / database agreement",
  dmm = "Community types")
md_ecology_figures <- function(result) if (length(result$plots)) result$plots else list(ecology = result$plot)
md_ecology_export_figures <- function(result) {
  plots <- md_ecology_figures(result)
  names(plots)[1] <- "ecology"
  plots
}
md_default <- function(x, default) if (is.null(x) || !length(x)) default else x
md_decontam_value_options <- function(values) {
  v <- tolower(trimws(as.character(values)))
  available <- unique(trimws(as.character(values)))
  available <- available[!is.na(available) & nzchar(available)]
  boolean <- length(available) > 0 && !anyNA(v) && all(v %in% c("true", "false", "yes", "no", "0", "1"))
  list(values = available, boolean = boolean,
    selected = if (boolean) available[tolower(available) %in% c("true", "yes", "1")] else character())
}
md_decontam_flag <- function(values, negative_values = NULL) {
  raw <- trimws(as.character(values))
  if (anyNA(raw) || any(!nzchar(raw))) stop("The negative-control column contains missing values. Record the control status for every active sample.")
  options <- md_decontam_value_options(values)
  if (is.null(negative_values) && options$boolean)
    return(tolower(raw) %in% c("true", "yes", "1"))
  selected <- unique(trimws(as.character(negative_values)))
  if (!length(selected) || anyNA(selected) || any(!nzchar(selected)))
    stop("Select the values identifying laboratory negative controls in the chosen metadata column.")
  absent <- setdiff(selected, options$values)
  if (length(absent)) stop("Selected control values are not present in the chosen metadata column: ", paste(absent, collapse = ", "), ". Select the values again.")
  raw %in% selected
}
md_decontam_columns <- function(meta, neg_column = "", negative_values = NULL) {
  negative <- names(meta)
  flags <- names(meta)[vapply(meta, function(values) md_decontam_value_options(values)$boolean, logical(1))]
  biological <- rep(TRUE, nrow(meta))
  if (length(neg_column) == 1 && neg_column %in% negative) {
    neg <- tryCatch(md_decontam_flag(meta[[neg_column]], negative_values), error = function(e) NULL)
    if (!is.null(neg)) biological <- !neg
  }
  concentration <- names(meta)[vapply(meta, function(values) {
    v <- suppressWarnings(as.numeric(as.character(values)))
    v <- v[biological]
    length(v) > 1 && all(is.finite(v)) && all(v > 0) && length(unique(v)) > 1
  }, logical(1))]
  list(negative = negative, flags = flags, concentration = concentration)
}

md_need_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Install package '", package,
    "' using scripts/install_packages.R, then restart MetaDAVis2.")
}

md_abundances <- function(data) {
  x <- tp_numeric_matrix(data[[4]])
  if (nrow(x) < 2 || ncol(x) < 3) stop("This analysis requires at least two taxa and three samples.")
  if (any(colSums(x) <= 0)) stop("Remove samples with zero total abundance before analysis.")
  x
}

md_as_tse <- function(data) {
  md_need_package("TreeSummarizedExperiment")
  x <- as.matrix(data[[4]])
  rel <- sweep(x, 2, colSums(x), "/")
  assays <- list(relabundance = rel)
  if (!identical(data$abundance_type, "relative")) assays <- c(list(counts = x), assays)
  TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays = assays, rowData = S4Vectors::DataFrame(if (is.null(data$Tax_data_full)) data[[8]] else data$Tax_data_full, row.names = rownames(x)),
    colData = S4Vectors::DataFrame(data[[7]][colnames(x), , drop = FALSE]),
    metadata = list(application = "MetaDAVis2", abundance_type = data$abundance_type,
                    profiler = data$profiler, source = data$source, notes = data$import_notes))
}

md_core_microbiome <- function(data, detection_pct = 0.1, prevalence_pct = 80, top_n = 30,
                               rank_by = "abundance", core_only = FALSE) {
  md_need_package("mia")
  x <- md_abundances(data)
  rel <- sweep(x, 2, colSums(x), "/")
  group <- as.character(data[[7]][colnames(x), "Condition"])
  categories <- c("All samples", unique(group))
  result <- lapply(categories, function(g) {
    values <- rel[, if (g == "All samples") rep(TRUE, length(group)) else group == g, drop = FALSE]
    p <- mia::getPrevalence(values, detection = detection_pct / 100)
    data.frame(Taxon = rownames(values), Group = g, Prevalence_percent = 100 * as.numeric(p),
               Mean_abundance_percent = 100 * rowMeans(values),
               Core = as.numeric(p) >= prevalence_pct / 100, check.names = FALSE)
  })
  table <- do.call(rbind, result)
  overall <- table[table$Group == "All samples", , drop = FALSE]
  score <- if (rank_by == "prevalence") overall$Prevalence_percent else overall$Mean_abundance_percent
  candidates <- order(score, decreasing = TRUE)
  if (isTRUE(core_only)) candidates <- candidates[overall$Core[candidates]]
  top <- head(overall$Taxon[candidates], as.integer(top_n))
  view <- table[table$Taxon %in% top, , drop = FALSE]
  view$Taxon <- factor(view$Taxon, levels = rev(top))
  plot <- ggplot2::ggplot(view, ggplot2::aes(x = Group, y = Taxon, fill = Prevalence_percent)) +
    ggplot2::geom_tile() + ggplot2::geom_point(data = view[view$Core, , drop = FALSE], shape = 8, size = 2) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 100)) + ggplot2::theme_bw() +
    ggplot2::labs(title = "Core microbiome", subtitle = paste0("Detected above ", detection_pct,
      "%; * = prevalence >= ", prevalence_pct, "%"), x = NULL, y = NULL, fill = "Prevalence (%)")
  abundance <- ggplot2::ggplot(table, ggplot2::aes(x = Mean_abundance_percent, y = Prevalence_percent, color = Core)) +
    ggplot2::geom_point(alpha = 0.6) + ggplot2::facet_wrap(~Group) + ggplot2::theme_bw() +
    ggplot2::geom_hline(yintercept = prevalence_pct, linetype = 2) +
    ggplot2::labs(title = "Taxon abundance and prevalence", x = "Mean relative abundance (%)", y = "Prevalence (%)")
  totals <- stats::aggregate(Core ~ Group, table, sum)
  counts <- ggplot2::ggplot(totals, ggplot2::aes(x = Group, y = Core)) + ggplot2::geom_col(fill = "#3c8dbc") +
    ggplot2::theme_bw() + ggplot2::labs(title = "Core taxa in each group", y = "Number of core taxa", x = NULL)
  list(plot = plot, plots = list(prevalence_heatmap = plot, abundance_prevalence = abundance, core_taxon_counts = counts), tables = list(core_microbiome = table),
       summary = paste(sum(table$Core & table$Group == "All samples"), "core taxa across all samples."))
}

md_community_ecology <- function(data, distance = "aitchison", pseudocount = 1e-5,
                                permutations = 999, covariates = character(), strata = "", seed = 2026,
                                dispersion_center = "median", test_by = "margin", labels = FALSE, ellipses = FALSE) {
  x <- md_abundances(data)
  rel <- sweep(x, 2, colSums(x), "/")
  if (!is.finite(pseudocount) || pseudocount <= 0) stop("The CLR pseudocount must be positive.")
  meta <- data[[7]][colnames(x), , drop = FALSE]
  selected <- unique(c("Condition", covariates, if (nzchar(strata)) strata))
  if (!all(selected %in% names(meta))) stop("Choose available metadata columns.")
  if (anyNA(meta[, selected, drop = FALSE])) stop("Selected metadata columns contain missing values.")
  covariates <- setdiff(covariates, c("Condition", strata))
  if (distance == "aitchison") {
    logrel <- log(rel + pseudocount)
    d <- stats::dist(t(sweep(logrel, 2, colMeans(logrel), "-")))
  } else if (distance == "bray") d <- vegan::vegdist(t(rel), method = "bray")
  else if (distance == "jaccard") d <- vegan::vegdist(t(rel), method = "jaccard", binary = TRUE)
  else stop("Unknown distance.")
  if (!any(d > 0)) stop("All samples have identical compositions.")
  ord <- vegan::wcmdscale(d, k = 2, eig = TRUE, add = "lingoes")
  coords <- as.matrix(ord$points)
  if (ncol(coords) < 2) coords <- cbind(coords, Axis2 = 0)
  points <- data.frame(Samples = rownames(coords), Axis1 = coords[, 1], Axis2 = coords[, 2], Condition = meta$Condition)
  plot <- ggplot2::ggplot(points, ggplot2::aes(x = Axis1, y = Axis2, color = Condition)) +
    ggplot2::geom_point(size = 3, alpha = 0.85) + ggplot2::theme_bw() +
    ggplot2::labs(title = paste(distance, "PCoA"), subtitle = "Lingoes correction used when needed")
  if (isTRUE(labels)) plot <- plot + ggplot2::geom_text(ggplot2::aes(label = Samples), size = 2.5, vjust = -0.5, check_overlap = TRUE)
  if (isTRUE(ellipses)) {
    eligible <- names(which(table(points$Condition) >= 4))
    plot <- plot + ggplot2::stat_ellipse(data = points[points$Condition %in% eligible, , drop = FALSE], level = 0.95, na.rm = TRUE)
  }
  model_data <- meta[, c("Condition", covariates), drop = FALSE]
  original_names <- names(model_data)
  names(model_data) <- paste0("v", seq_along(model_data))
  model_data[] <- lapply(model_data, function(v) if (is.character(v) || is.logical(v)) factor(v) else v)
  if (any(vapply(model_data, function(v) length(unique(v)) < 2, logical(1)))) stop("Grouping variables and covariates must vary across samples.")
  design <- stats::model.matrix(stats::reformulate(names(model_data)), model_data)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) stop("The selected model is confounded or has no residual degrees of freedom. Remove covariates.")
  perm_control <- if (nzchar(strata)) permute::how(nperm = as.integer(permutations), blocks = factor(meta[[strata]])) else as.integer(permutations)
  set.seed(seed)
  form <- stats::reformulate(names(model_data), response = "d", env = environment())
  permanova <- as.data.frame(vegan::adonis2(form, data = model_data, permutations = perm_control, by = test_by))
  permanova$Term <- rownames(permanova)
  for (i in seq_along(original_names)) permanova$Term[permanova$Term == names(model_data)[i]] <- original_names[i]
  group <- factor(meta$Condition)
  if (min(table(group)) < 2) stop("Dispersion testing requires at least two samples in every condition.")
  dispersion <- vegan::betadisper(d, group, type = dispersion_center, add = "lingoes", bias.adjust = TRUE)
  test <- as.data.frame(vegan::permutest(dispersion, permutations = perm_control)$tab)
  test$Term <- rownames(test)
  ds <- data.frame(Samples = names(dispersion$distances), Condition = group, Distance_to_center = dispersion$distances, Center_type = dispersion_center)
  dispersion_plot <- ggplot2::ggplot(ds, ggplot2::aes(x = Condition, y = Distance_to_center, color = Condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA) + ggplot2::geom_jitter(width = 0.1, alpha = 0.6) +
    ggplot2::theme_bw() + ggplot2::labs(title = "Community dispersion", y = paste("Distance to group", dispersion_center), x = NULL)
  matrix <- as.matrix(d)
  pairs <- which(lower.tri(matrix), arr.ind = TRUE)
  pair_table <- data.frame(Sample1 = rownames(matrix)[pairs[,1]], Sample2 = colnames(matrix)[pairs[,2]],
    Comparison = ifelse(group[pairs[,1]] == group[pairs[,2]], "Within condition", "Between conditions"), Distance = matrix[pairs])
  pair_plot <- ggplot2::ggplot(pair_table, ggplot2::aes(x = Comparison, y = Distance, fill = Comparison)) +
    ggplot2::geom_boxplot(outlier.shape = NA) + ggplot2::theme_bw() +
    ggplot2::labs(title = "Within and between condition distances", subtitle = "Descriptive; pairwise distances are not independent", x = NULL)
  list(plot = plot, plots = list(pcoa = plot, dispersion = dispersion_plot, pairwise_distances = pair_plot), tables = list(ordination = points, permanova = permanova, dispersion_test = test,
                                  dispersion_distances = ds, distances = as.data.frame(as.matrix(d))),
       summary = paste("PERMANOVA tests community composition; inspect dispersion alongside it. Term tests:", test_by,
         "; dispersion center:", dispersion_center, ". CLR adds the chosen pseudocount to proportions."))
}

md_community_types <- function(data, max_k = 4, top_n = 100, seed = 2026, criterion = "Laplace", confidence = 0.8) {
  md_need_package("DirichletMultinomial")
  md_require_counts(data, "Dirichlet-multinomial community typing")
  x <- md_abundances(data)
  if (any(abs(x - round(x)) > 1e-7)) stop("Community typing needs integer sequencing counts.")
  x <- x[head(order(rowSums(x), decreasing = TRUE), as.integer(top_n)), , drop = FALSE]
  if (any(colSums(x) <= 0)) stop("Some samples have no counts among the selected taxa. Increase Top taxa.")
  max_k <- min(as.integer(max_k), 6L, floor(ncol(x) / 3))
  if (max_k < 1) stop("Too few samples for community typing.")
  fits <- vector("list", max_k)
  criteria <- data.frame(K = seq_len(max_k), Laplace = NA_real_, BIC = NA_real_, Error = "")
  for (k in seq_len(max_k)) {
    message("Fitting community types: K = ", k)
    fit <- tryCatch(DirichletMultinomial::dmn(t(x), k = k, seed = seed + k), error = identity)
    if (inherits(fit, "error")) criteria$Error[k] <- conditionMessage(fit)
    else {
      fits[[k]] <- fit
      criteria$Laplace[k] <- DirichletMultinomial::laplace(fit)
      criteria$BIC[k] <- DirichletMultinomial::BIC(fit)
    }
  }
  if (!criterion %in% c("Laplace", "BIC")) stop("Choose Laplace or BIC model selection.")
  score <- criteria[[criterion]]
  if (!any(is.finite(score))) stop("No community model produced a finite selection score. Try fewer taxa or a different profile.")
  best <- which.min(ifelse(is.finite(score), score, Inf))
  probs <- DirichletMultinomial::mixture(fits[[best]])
  colnames(probs) <- paste0("Probability_type_", seq_len(ncol(probs)))
  assignments <- data.frame(Samples = rownames(probs), Condition = data[[7]][rownames(probs), "Condition"],
                            Community_type = max.col(probs), probs, check.names = FALSE)
  assignments$Max_probability <- apply(probs, 1, max)
  assignments$Confident_assignment <- assignments$Max_probability >= confidence
  criteria$Selection_score <- score
  plot <- ggplot2::ggplot(criteria, ggplot2::aes(x = K, y = Selection_score)) +
    ggplot2::geom_point(na.rm = TRUE) + ggplot2::geom_vline(xintercept = best, linetype = 2, color = "#00a65a") +
    ggplot2::theme_bw() + ggplot2::labs(title = "Community typing model selection", y = criterion, subtitle = paste("Selected K =", best, "by minimum finite", criterion))
  if (nrow(criteria) > 1) plot <- plot + ggplot2::geom_line(na.rm = TRUE)
  membership <- data.frame(Samples = rep(rownames(probs), times = ncol(probs)), Type = rep(colnames(probs), each = nrow(probs)), Probability = as.vector(probs))
  order_samples <- assignments$Samples[order(assignments$Community_type, -assignments$Max_probability)]
  membership$Samples <- factor(membership$Samples, levels = order_samples)
  membership_plot <- ggplot2::ggplot(membership, ggplot2::aes(x = Samples, y = Type, fill = Probability)) +
    ggplot2::geom_tile() + ggplot2::scale_fill_viridis_c(limits = c(0,1)) + ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) + ggplot2::labs(title = "Posterior community membership")
  composition <- ggplot2::ggplot(assignments, ggplot2::aes(x = Condition, fill = factor(Community_type))) +
    ggplot2::geom_bar(position = "fill") + ggplot2::theme_bw() + ggplot2::labs(title = "Community types by condition", y = "Sample fraction", fill = "Community type")
  uncertainty <- ggplot2::ggplot(assignments, ggplot2::aes(x = Max_probability, fill = Condition)) +
    ggplot2::geom_histogram(bins = 20, position = "identity", alpha = 0.6) + ggplot2::geom_vline(xintercept = confidence, linetype = 2) +
    ggplot2::theme_bw() + ggplot2::labs(title = "Assignment confidence", x = "Maximum posterior probability")
  list(plot = plot, plots = list(model_selection = plot, membership = membership_plot, condition_composition = composition, assignment_confidence = uncertainty), tables = list(model_selection = criteria, assignments = assignments),
       summary = paste("Exploratory community types:", best, "components using", nrow(x), "taxa. Selection:", criterion, "; confidence threshold:", confidence, ". Interpret assignments with their probabilities."))
}

md_decontam_prepare <- function(data, method = "prevalence", neg_column = "", concentration_column = "", threshold = 0.1, negative_values = NULL) {
  method <- match.arg(method, c("prevalence", "frequency", "combined"))
  md_require_counts(data, "decontam")
  x <- md_abundances(data)
  meta <- data[[7]][colnames(x), , drop = FALSE]
  if (length(threshold) != 1 || !is.finite(threshold) || threshold <= 0 || threshold >= 1)
    stop("Choose a classification threshold between 0 and 1.")
  neg <- conc <- NULL
  has_neg <- length(neg_column) == 1 && !is.na(neg_column) && nzchar(neg_column)
  if (method != "frequency" || has_neg) {
    if (!has_neg || !neg_column %in% names(meta)) stop("Select a metadata column indicating actual negative controls, then select its control values. Upload metadata containing laboratory control status if it is missing.")
    neg <- md_decontam_flag(meta[[neg_column]], negative_values)
    if (method != "frequency" && (sum(neg) < 2 || sum(!neg) < 2))
      stop("Provide at least two negative controls and two biological samples in the active data. QC may have removed controls; lower the sample-total threshold or use the loaded data.")
  }
  biological <- if (is.null(neg)) rep(TRUE, ncol(x)) else !neg
  if (method %in% c("frequency", "combined")) {
    if (length(concentration_column) != 1 || !nzchar(concentration_column) || !concentration_column %in% names(meta)) stop("Select the measured DNA concentration column. Upload metadata containing those measurements.")
    conc <- suppressWarnings(as.numeric(as.character(meta[[concentration_column]])))
    used <- conc[biological]
    if (length(used) < 2 || any(!is.finite(used)) || any(used <= 0) || length(unique(used)) < 2)
      stop("DNA concentrations must be measured, positive, finite and variable for biological samples. Select the negative-control flag to exclude blanks from the frequency model.")
  }
  list(x = x, metadata = meta, neg = neg, conc = conc, biological = biological, method = method, threshold = threshold)
}

md_contaminants <- function(data, method = "prevalence", neg_column = "", concentration_column = "", threshold = 0.1, diagnostic_top = 6, negative_values = NULL) {
  md_need_package("decontam")
  prepared <- md_decontam_prepare(data, method, neg_column, concentration_column, threshold, negative_values = negative_values)
  x <- prepared$x; neg <- prepared$neg; conc <- prepared$conc; biological <- prepared$biological
  method <- prepared$method
  # decontam checks every concentration before excluding controls. Fit frequency
  # on biological samples directly, so no concentration is invented for blanks.
  if (method != "frequency")
    result <- decontam::isContaminant(t(x), method = "prevalence", neg = neg, threshold = threshold)
  if (method != "prevalence") {
    frequency <- decontam::isContaminant(t(x[, biological, drop = FALSE]), method = "frequency",
      conc = conc[biological], threshold = threshold)
    if (method == "frequency") {
      result <- frequency
      result$freq <- rowMeans(sweep(x, 2, colSums(x), "/"))
      result$prev <- rowSums(x > 0)
    } else {
      result$p.freq <- frequency[rownames(result), "p.freq"]
      # The same Fisher combination used by decontam's combined method.
      result$p <- stats::pchisq(-2 * log(result$p.freq * result$p.prev), df = 4, lower.tail = FALSE)
      result$contaminant <- !is.na(result$p) & result$p < threshold
    }
  }
  result$Taxon <- rownames(result)
  result$Mean_abundance_percent <- 100 * rowMeans(sweep(x, 2, colSums(x), "/"))
  plot <- ggplot2::ggplot(result, ggplot2::aes(x = Mean_abundance_percent, y = p, color = contaminant)) +
    ggplot2::geom_point() + ggplot2::geom_hline(yintercept = threshold, linetype = 2) + ggplot2::theme_bw() +
    ggplot2::labs(title = "Contaminant screening", y = "decontam score", color = "Flagged")
  score_plot <- ggplot2::ggplot(result, ggplot2::aes(x = p, fill = contaminant)) + ggplot2::geom_histogram(bins = 30) +
    ggplot2::geom_vline(xintercept = threshold, linetype = 2) + ggplot2::theme_bw() + ggplot2::labs(title = "Distribution of contamination scores", x = "decontam score", fill = "Flagged")
  plots <- list(abundance_scores = plot, score_distribution = score_plot)
  tables <- list(contaminants = result, screening_samples = data.frame(Samples = colnames(x),
    Negative_control = if (is.null(neg)) rep(NA, ncol(x)) else neg,
    Control_metadata_column = if (is.null(neg)) NA_character_ else neg_column,
    Control_metadata_value = if (is.null(neg)) rep(NA_character_, ncol(x)) else as.character(prepared$metadata[[neg_column]]),
    DNA_concentration = if (is.null(conc)) rep(NA_real_, ncol(x)) else conc,
    Used_for_prevalence = method != "frequency", Used_for_frequency = method != "prevalence" & biological))
  if (!is.null(neg) && any(neg) && any(!neg)) {
    prevalence <- data.frame(Taxon = rownames(x), Controls = rowMeans(x[, neg, drop = FALSE] > 0), Biological = rowMeans(x[, !neg, drop = FALSE] > 0), Flagged = result$contaminant)
    plots$control_prevalence <- ggplot2::ggplot(prevalence, ggplot2::aes(x = Biological, y = Controls, color = Flagged)) +
      ggplot2::geom_point(alpha = 0.6) + ggplot2::geom_abline(linetype = 2) + ggplot2::theme_bw() +
      ggplot2::labs(title = "Taxon detection in controls and biological samples", x = "Biological prevalence", y = "Negative-control prevalence")
    tables$control_prevalence <- prevalence
  }
  if (!is.null(conc)) {
    if (length(diagnostic_top) != 1 || !is.finite(diagnostic_top) || diagnostic_top < 1)
      stop("Choose at least one taxon for concentration diagnostics.")
    top <- head(order(result$p, na.last = TRUE), as.integer(diagnostic_top))
    rel <- sweep(x[, biological, drop = FALSE], 2, colSums(x)[biological], "/")
    diagnostics <- data.frame(Taxon = rep(rownames(x)[top], each = sum(biological)), Samples = rep(colnames(x)[biological], times = length(top)),
      DNA_concentration = rep(conc[biological], times = length(top)), Relative_abundance = as.vector(t(rel[top, , drop = FALSE])))
    plots$concentration_diagnostics <- ggplot2::ggplot(diagnostics[diagnostics$Relative_abundance > 0, , drop = FALSE], ggplot2::aes(x = DNA_concentration, y = Relative_abundance)) +
      ggplot2::geom_point(alpha = 0.6) + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() + ggplot2::facet_wrap(~Taxon, scales = "free_y") +
      ggplot2::theme_bw() + ggplot2::labs(title = "DNA concentration diagnostics", subtitle = "Biological samples; taxa with the lowest scores; zero abundances omitted on log axes")
    tables$concentration_diagnostics <- diagnostics
  }
  list(plot = plot, plots = plots, tables = tables,
       summary = paste(sum(result$contaminant, na.rm = TRUE), "taxa flagged using", method, "screening.",
         if (!is.null(neg)) paste(sum(neg), "negative controls;", sum(biological), "biological samples.") else "No negative-control flag selected.",
         if (!is.null(conc)) "Frequency fitting uses biological samples only; control DNA concentrations are not required." else "",
         "This screen does not remove taxa from the active dataset."))
}
