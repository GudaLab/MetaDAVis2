# Quality-control filtering for MetaDAVis2.
# Filters a loaded data object (the list returned by data_input_RA) by:
#   * minimum taxon prevalence (% of samples in which a taxon is detected)
#   * minimum total count per taxon (summed across samples)
#   * minimum library size per sample (summed counts)
# Returns a NEW list with the SAME element order/shape as data_input_RA, so it is a
# drop-in replacement consumed by every downstream tab.
#
# raw list indices (from scripts/data_input.R):
#   [[1]] text_OTU_summary  [[2]] metadata_summary  [[3]] Number_of_samples
#   [[4]] Data_OTU (taxa x samples)  [[5]] Data_Index (condition vector)
#   [[6]] Type  [[7]] Data_Index1 (rownames=samples, col Condition)
#   [[8]] Tax_data  [[9]] Data_Index2 (Samples, Condition)
#   [[10]] Data_Index3 (unique Condition)  [[11]] total_counts (Samples, Total_counts)

qc_filter_data <- function(raw, min_prevalence_pct = 10, min_total_count = 10, min_libsize = 0) {
  min_prevalence_pct <- suppressWarnings(as.numeric(min_prevalence_pct)); if (!is.finite(min_prevalence_pct)) min_prevalence_pct <- 0
  min_total_count    <- suppressWarnings(as.numeric(min_total_count));    if (!is.finite(min_total_count))    min_total_count <- 0
  min_libsize        <- suppressWarnings(as.numeric(min_libsize));        if (!is.finite(min_libsize))        min_libsize <- 0

  otu <- as.matrix(raw[[4]])
  storage.mode(otu) <- "numeric"

  # 1) sample filter by library size
  libsize <- colSums(otu)
  keep_samples <- libsize >= min_libsize
  if (sum(keep_samples) < 2) stop("Fewer than two samples pass the sample-total threshold. Lower the threshold.")
  otu <- otu[, keep_samples, drop = FALSE]

  # 2) taxon filter by prevalence + total count
  n_s <- max(1, ncol(otu))
  prevalence <- rowSums(otu > 0) / n_s * 100
  total <- rowSums(otu)
  keep_taxa <- prevalence >= min_prevalence_pct & total >= min_total_count
  if (sum(keep_taxa) < 1) stop("No taxa pass the prevalence and abundance thresholds. Lower the thresholds.")

  otu_f <- otu[keep_taxa, , drop = FALSE]
  if (any(colSums(otu_f) == 0)) stop("Filtering leaves samples with zero abundance. Lower the thresholds.")
  kept_samp <- colnames(otu_f)
  kept_taxa_idx <- which(keep_taxa)

  # rebuild metadata / taxonomy consistently
  idx1 <- raw[[7]][kept_samp, , drop = FALSE]                       # rownames = samples
  idx2_all <- raw[[9]]
  samp_col <- names(idx2_all)[1]
  idx2 <- idx2_all[idx2_all[[samp_col]] %in% kept_samp, , drop = FALSE]
  rownames(idx2) <- NULL
  tax  <- as.data.frame(raw[[8]])[kept_taxa_idx, , drop = FALSE]
  cond_vec <- as.character(idx1[["Condition"]])
  idx3 <- unique(idx2["Condition"]); rownames(idx3) <- NULL
  total_counts <- data.frame(Samples = kept_samp, Total_counts = colSums(otu_f), row.names = NULL)

  out <- raw
  out[[4]]  <- as.data.frame(otu_f)
  out[[5]]  <- cond_vec
  out[[7]]  <- idx1
  out[[8]]  <- tax
  out[[9]]  <- idx2
  out[[10]] <- idx3
  out[[11]] <- total_counts
  out[[3]]  <- ncol(otu_f)
  out[[1]]  <- paste0("There are ", nrow(otu_f), " taxa at the ", raw[[6]], " level (after QC).")
  out[[2]]  <- paste("Number of ", names(table(cond_vec)), ": ", table(cond_vec), collapse = ", ", sep = "")
  if (length(out) >= 12 && !is.null(raw[[12]])) {
    out[[12]] <- as.data.frame(raw[[12]])[kept_taxa_idx, , drop = FALSE]
  }
  out
}

# Build a before/after comparison table for the QC tab.
qc_filter_summary <- function(raw, min_prevalence_pct = 10, min_total_count = 10, min_libsize = 0) {
  filt <- qc_filter_data(raw, min_prevalence_pct, min_total_count, min_libsize)
  raw_otu <- as.matrix(raw[[4]]); filt_otu <- as.matrix(filt[[4]])
  data.frame(
    Metric = c("Taxa", "Samples",
               "Min prevalence (%)", "Min total count / taxon", "Min library size / sample"),
    Before = c(nrow(raw_otu), ncol(raw_otu), NA, NA, NA),
    After  = c(nrow(filt_otu), ncol(filt_otu),
               as.numeric(min_prevalence_pct), as.numeric(min_total_count), as.numeric(min_libsize)),
    stringsAsFactors = FALSE
  )
}
