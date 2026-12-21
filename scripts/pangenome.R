# Presence/absence summaries for taxonomic profiles and uploaded gene clusters.
# Rows are features; columns are samples/genomes. Taxa are never called genes.
source("scripts/presence_figures.R")

md_presence_matrix <- function(abundance) {
  x <- tp_numeric_matrix(abundance)
  if (nrow(x) < 1 || ncol(x) < 2) stop("Presence/absence analysis needs at least one feature and two samples or genomes.")
  for (ids in list(rownames(x), colnames(x))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
      stop("Feature and sample/genome IDs must be non-missing and unique.")
  }
  binary <- x > 0
  storage.mode(binary) <- "integer"
  if (!any(binary)) stop("No features are present in the selected data.")
  binary
}

md_presence_analysis <- function(abundance, entity = c("taxon", "gene"), n_perm = 100,
                                 seed = 2026, metadata = NULL, heatmap_scope = "topn", heatmap_top_n = 50,
                                 sample_order = "condition", labels = FALSE) {
  entity <- match.arg(entity)
  binary <- md_presence_matrix(abundance)
  if (length(n_perm) != 1 || !is.finite(n_perm) || n_perm < 2 || n_perm > 9999 || n_perm != as.integer(n_perm))
    stop("Choose 2 to 9999 accumulation permutations.")
  if (length(seed) != 1 || !is.finite(seed) || seed < 1 || seed > .Machine$integer.max || seed != as.integer(seed))
    stop("Choose a positive integer random seed.")
  n_units <- ncol(binary)
  frequency <- rowSums(binary)
  feature_label <- if (entity == "taxon") "Taxon" else "Gene"
  units <- if (entity == "taxon") "Samples" else "Genomes"
  features <- if (entity == "taxon") "taxa" else "gene clusters"
  category <- ifelse(frequency == 0, "Absent", ifelse(frequency == n_units, "Core",
    ifelse(frequency == 1, "Singleton", "Shared")))
  composition <- data.frame(Category = factor(c("Core", "Shared", "Singleton", "Absent"),
    levels = c("Core", "Shared", "Singleton", "Absent")),
    Count = vapply(c("Core", "Shared", "Singleton", "Absent"), function(k) sum(category == k), numeric(1)), row.names = NULL)
  occupancy <- data.frame(Feature = rownames(binary), Present_in = frequency,
    Prevalence_percent = 100 * frequency / n_units, Category = category, row.names = NULL)
  names(occupancy)[1] <- feature_label
  sample_summary <- data.frame(Units = colnames(binary), Observed_features = colSums(binary), row.names = NULL)
  names(sample_summary)[1] <- if (entity == "taxon") "Samples" else "Genome"
  if (!is.null(metadata)) {
    if (is.null(rownames(metadata)) || !all(colnames(binary) %in% rownames(metadata))) stop("Sample metadata does not match the presence/absence matrix.")
    sample_summary <- cbind(sample_summary, metadata[colnames(binary), , drop = FALSE])
    rownames(sample_summary) <- NULL
  }

  set.seed(as.integer(seed))
  # Explicit orderings permit repeated draws and also work with only two samples.
  orderings <- t(replicate(as.integer(n_perm), sample.int(n_units)))
  accumulation <- vegan::specaccum(t(binary[frequency > 0, , drop = FALSE]), method = "random", permutations = orderings)
  accumulation_table <- data.frame(Units = accumulation$sites, Mean_features = accumulation$richness,
    SD_features = accumulation$sd, Minimum = apply(accumulation$perm, 1, min), Maximum = apply(accumulation$perm, 1, max))
  rare_plot <- ggplot2::ggplot(accumulation_table, ggplot2::aes(x = Units, y = Mean_features)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(0, Mean_features - SD_features),
      ymax = pmin(sum(frequency > 0), Mean_features + SD_features)), fill = "#2C7FB8", alpha = 0.2) +
    ggplot2::geom_line(color = "#2C7FB8") + ggplot2::geom_point(color = "#2C7FB8", size = 1) +
    ggplot2::labs(title = if (entity == "taxon") "Taxon accumulation across samples" else "Gene-cluster accumulation across genomes",
      x = paste("Number of", tolower(units)), y = paste("Cumulative observed", features),
      caption = "Mean ± SD across random orderings; observed data only.") + ggplot2::theme_bw()
  comp_plot <- ggplot2::ggplot(composition, ggplot2::aes(x = Category, y = Count, fill = Category)) +
    ggplot2::geom_col() + ggplot2::labs(title = if (entity == "taxon") "Taxon occupancy across samples" else "Gene-cluster occupancy across genomes",
      y = features, caption = "Core: all units; shared: 2 to N−1; singleton: one; absent: none.") +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")

  shared <- crossprod(binary)
  pairs <- which(upper.tri(shared), arr.ind = TRUE)
  sizes <- colSums(binary)
  first <- sizes[pairs[, 1]]; second <- sizes[pairs[, 2]]; overlap <- shared[pairs]
  union <- first + second - overlap
  unique_total <- first + second - 2 * overlap
  pairwise <- data.frame(Unit_1 = colnames(binary)[pairs[, 1]], Unit_2 = colnames(binary)[pairs[, 2]],
    Shared_features = overlap, Unique_1 = first - overlap, Unique_2 = second - overlap,
    Jaccard_dissimilarity = ifelse(union > 0, unique_total / union, NA_real_),
    Symmetric_turnover = ifelse(first + second > 0, unique_total / (first + second), NA_real_), row.names = NULL)
  valid <- is.finite(pairwise$Symmetric_turnover)
  fluidity <- data.frame(Metric = if (entity == "taxon") "Pairwise taxon turnover" else "Genomic fluidity (all genome pairs)",
    Mean = if (any(valid)) mean(pairwise$Symmetric_turnover[valid]) else NA_real_,
    SD_across_pairs = if (sum(valid) > 1) stats::sd(pairwise$Symmetric_turnover[valid]) else NA_real_,
    Pairs = sum(valid), Undefined_empty_pairs = sum(!valid),
    Definition = "Features unique to either unit / sum of features in the two units")
  summary <- data.frame(Metric = c(units, paste("Input", features), paste("Observed", features),
    paste("Core", features), paste("Shared", features), paste("Singleton", features), paste("Absent", features)),
    Value = c(n_units, nrow(binary), sum(frequency > 0), sum(category == "Core"), sum(category == "Shared"), sum(category == "Singleton"), sum(category == "Absent")))
  presence_absence <- data.frame(Feature = rownames(binary), binary, row.names = NULL, check.names = FALSE)
  id_column <- feature_label
  while (id_column %in% colnames(binary)) id_column <- paste0(id_column, "_ID")
  names(presence_absence)[1] <- id_column
  interpretation <- if (entity == "taxon")
    "Taxon incidence across samples; no gene content or open/closed genomic pangenome is inferred." else
    "Gene-cluster presence across the genomes supplied in the uploaded matrix."
  heaps <- data.frame(Parameter = "Heaps law", Value = NA_real_, Note = if (entity == "taxon")
    "Gene-level Heaps law is not applied to taxonomic profiles." else
    "Install optional package micropan with scripts/install_packages.R --all to fit the gene-level Heaps model.")
  if (entity == "gene" && requireNamespace("micropan", quietly = TRUE)) {
    heaps <- tryCatch({
      fit <- micropan::heaps(t(binary[frequency > 0, , drop = FALSE]), n.perm = as.integer(n_perm))
      data.frame(Parameter = names(fit), Value = as.numeric(fit), Note = "Gene-cluster Heaps model; assumes independently sampled genomes.")
    }, error = function(e) data.frame(Parameter = "Heaps law", Value = NA_real_, Note = conditionMessage(e)))
  }
  figures <- md_presence_figures(binary, occupancy, sample_summary, pairwise, entity,
    heatmap_scope, heatmap_top_n, sample_order, labels)
  result <- list(source = if (entity == "taxon") "taxonomy" else "genes", binary = binary,
    text = paste(n_units, tolower(units), ";", sum(frequency > 0), "observed", features, ";",
      sum(category == "Core"), "core /", sum(category == "Shared"), "shared /", sum(category == "Singleton"), "singletons.", interpretation),
    summary = summary, presence_absence = presence_absence, occupancy = occupancy, sample_summary = sample_summary,
    accumulation = accumulation_table, pairwise = pairwise, heaps = heaps, fluidity = fluidity,
    rare_plot = rare_plot, comp_plot = comp_plot,
    plots = c(list(accumulation = rare_plot, composition = comp_plot), figures$plots),
    parameters = data.frame(Parameter = c("Source", "Presence rule", "Permutations", "Random seed", "Interpretation", "Heatmap taxa", "Heatmap Top N", "Sample order", "Label sample IDs"),
      Value = c(entity, "Abundance > 0 becomes 1; zero becomes 0", n_perm, seed, interpretation, heatmap_scope, heatmap_top_n, sample_order, labels)))
  c(result, figures$tables)
}

taxon_presence_analysis <- function(data, n_perm = 100, seed = 2026, filtered = FALSE,
                                    heatmap_scope = "topn", heatmap_top_n = 50, sample_order = "condition", labels = FALSE) {
  result <- md_presence_analysis(data[[4]], "taxon", n_perm, seed, metadata = data[[7]],
    heatmap_scope = heatmap_scope, heatmap_top_n = heatmap_top_n, sample_order = sample_order, labels = labels)
  rank <- as.character(data[[6]])
  state <- if (isTRUE(filtered)) "QC-filtered data" else "Loaded data"
  result$text <- paste(result$text, "Rank:", rank, ".", state, ".")
  result$parameters <- rbind(result$parameters, data.frame(Parameter = c("Taxonomic rank", "Data", "Input abundance type"),
    Value = c(rank, state, if (is.null(data$abundance_type)) "counts" else data$abundance_type)))
  result
}

md_read_gene_presence <- function(pa_file, orientation = c("features", "genomes")) {
  orientation <- match.arg(orientation)
  if (is.null(pa_file) || length(pa_file) != 1 || !file.exists(pa_file)) stop("Upload a gene presence/absence file (Roary/Panaroo CSV or a numeric matrix).")
  raw <- tp_read_table(pa_file)
  roary_meta <- c("Gene", "Non-unique Gene name", "Annotation", "No. isolates", "No. sequences",
    "Avg sequences per isolate", "Genome Fragment", "Order within Fragment", "Accessory Fragment",
    "Accessory Order with Fragment", "QC", "Min group size nuc", "Max group size nuc", "Avg group size nuc")
  if ("Gene" %in% names(raw) && any(setdiff(roary_meta, "Gene") %in% names(raw))) {
    genome_cols <- setdiff(names(raw), roary_meta)
    cells <- as.matrix(raw[, genome_cols, drop = FALSE])
    binary <- !is.na(cells) & nzchar(trimws(cells))
    storage.mode(binary) <- "integer"
    rownames(binary) <- as.character(raw$Gene)
  } else {
    if (ncol(raw) < 2) stop("A matrix needs an ID column followed by numeric feature/sample columns.")
    binary <- tp_numeric_matrix(raw[, -1, drop = FALSE])
    rownames(binary) <- as.character(raw[[1]])
    if (orientation == "genomes") binary <- t(binary)
  }
  md_presence_matrix(binary)
}

pangenome_analysis <- function(pa_file, n_perm = 100, theta = 1e-3, orientation = "features", seed = 2026,
                                heatmap_scope = "topn", heatmap_top_n = 50, sample_order = "condition", labels = FALSE) {
  md_presence_analysis(md_read_gene_presence(pa_file, orientation), "gene", n_perm, seed,
    heatmap_scope = heatmap_scope, heatmap_top_n = heatmap_top_n, sample_order = sample_order, labels = labels)
}
