# Taxprofiler profiles -> the shared MetaDAVis2 data contract. No network needed.
tp_levels <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

tp_profile_catalog <- function(root = "www/example_data/taxprofiler/GSE113540") {
  catalog <- tp_discover(root)
  catalog$id <- basename(catalog$file)
  catalog$label <- vapply(seq_len(nrow(catalog)), function(i) {
    tool <- sub("_.*$", "", catalog$id[i])
    tool_name <- c(centrifuge = "Centrifuge", diamond = "DIAMOND", kaiju = "Kaiju",
      kraken2 = "Kraken2", krakenuniq = "KrakenUniq", metaphlan = "MetaPhlAn", motus = "mOTUs", sylph = "Sylph")[[tool]]
    database <- sub(paste0("^", tool, "_"), "", catalog$id[i])
    database <- sub("_combined_reports\\.(txt|tsv)$|\\.tsv$", "", database)
    paste0(tool_name, " / ", database, " (", if (catalog$format[i] == "taxpasta") "TAXPASTA" else "native merged", ")")
  }, character(1))
  catalog
}

tp_upload_spec <- function(selection, catalog = tp_profile_catalog(), abundance_type = "counts") {
  row <- catalog[match(selection, catalog$id), , drop = FALSE]
  if (nrow(row) && !is.na(row$id)) return(list(format = row$format, abundance_type = row$abundance_type, profiler = row$label))
  if (!length(abundance_type)) abundance_type <- "counts"
  if (selection %in% c("taxpasta", "mpa", "motus", "wide", "megan")) return(list(format = selection,
    abundance_type = if (selection == "mpa") "relative" else abundance_type,
    profiler = if (selection == "megan") "MEGAN / taxonomy and abundance table" else "Custom merged table"))
  stop("Select a supported profiler / database or a custom table format.")
}

tp_read_table <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  lines <- readLines(path, warn = FALSE)
  header <- which(grepl("^#?(clade_name|consensus_taxonomy|taxonomy_id)(\t|,)", lines))
  if (length(header)) {
    lines <- lines[header[1]:length(lines)]
    lines[1] <- sub("^#", "", lines[1])
  } else lines <- lines[!grepl("^#", lines)]
  if (!length(lines)) stop("The table is empty.")
  sep <- if (grepl("\t", lines[1])) "\t" else ","
  utils::read.table(text = paste(lines, collapse = "\n"), header = TRUE, sep = sep,
                    check.names = FALSE, quote = "\"", comment.char = "", fill = FALSE,
                    stringsAsFactors = FALSE, na.strings = c("NA", ""))
}

tp_discover <- function(root) {
  empty <- data.frame(label = character(), file = character(), format = character(),
                      abundance_type = character(), stringsAsFactors = FALSE)
  if (!length(root) || is.na(root) || !dir.exists(root)) return(empty)
  files <- list.files(root, recursive = TRUE, full.names = TRUE, pattern = "\\.(tsv|txt)$")
  # Exclude retired Ganon examples from both old TAXPASTA and profiler folders.
  files <- files[!grepl("^ganon([_.]|$)", basename(files), ignore.case = TRUE)]
  count_pattern <- "/taxpasta/[^/]+\\.tsv$|/(centrifuge|diamond|kaiju|kraken2|krakenuniq|motus)/\\1_[^/]+\\.tsv$"
  files <- files[grepl(count_pattern, files) | grepl("/(metaphlan|sylph|motus)/[^/]*combined_reports\\.(txt|tsv)$", files)]
  if (!length(files)) return(empty)
  # The example also exposes TAXPASTA tables in profiler-specific folders.
  # Prefer those copies without listing identical tables twice. Different
  # tables with the same filename are retained.
  files <- files[order(grepl("/taxpasta/", files), files)]
  repeated <- duplicated(basename(files)) | duplicated(basename(files), fromLast = TRUE)
  key <- files
  if (any(repeated)) key[repeated] <- paste(basename(files[repeated]), unname(tools::md5sum(files[repeated])))
  files <- sort(files[!duplicated(key)])
  counts <- grepl(count_pattern, files) & !grepl("combined_reports\\.(txt|tsv)$", files)
  mpa <- !counts & grepl("/(metaphlan|sylph)/", files)
  motus <- !counts & grepl("/motus/", files)
  profiler <- ifelse(counts, sub("_.*$", "", basename(files)), basename(dirname(files)))
  data.frame(label = paste(profiler, basename(files), sep = " / "),
             file = normalizePath(files), format = ifelse(mpa, "mpa", ifelse(motus, "motus", "taxpasta")),
             abundance_type = ifelse(mpa | grepl("metaphlan|sylph", basename(files)), "relative", "counts"),
             stringsAsFactors = FALSE)
}

md_metadata_frame <- function(meta, group = NULL, sample_column = NULL) {
  if (ncol(meta) < 2) stop("Metadata needs a sample ID column and a grouping column.")
  if (is.null(sample_column)) sample_column <- names(meta)[1]
  fields <- setdiff(names(meta), sample_column)
  if (is.null(group) || !length(group) || !nzchar(group)) {
    preferred <- fields[tolower(fields) == "condition"]
    group <- if (length(preferred)) preferred[1] else fields[1]
  } else if (!group %in% names(meta) && tolower(group) == "condition") {
    preferred <- fields[tolower(fields) == "condition"]
    if (length(preferred)) group <- preferred[1]
  }
  if (!sample_column %in% names(meta) || !group %in% names(meta)) stop("Select valid metadata sample and grouping columns.")
  samples <- trimws(as.character(meta[[sample_column]]))
  conditions <- trimws(as.character(meta[[group]]))
  if (anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples)) stop("Metadata sample IDs must be present and unique.")
  if (anyNA(conditions) || any(!nzchar(conditions))) stop("The grouping column contains missing values.")
  rest <- meta[, setdiff(names(meta), c(sample_column, group)), drop = FALSE]
  rest_names <- as.character(names(rest))
  reserved <- rest_names %in% c("Samples", "Condition")
  rest_names[reserved] <- paste0("Metadata_", rest_names[reserved])
  names(rest) <- make.unique(rest_names)
  data.frame(Samples = samples, Condition = conditions, rest, row.names = samples, check.names = FALSE)
}

tp_metadata <- function(path, group = NULL, sample_column = NULL) {
  md_metadata_frame(tp_read_table(path), group, sample_column)
}

tp_match_samples <- function(columns, samples) {
  matched <- vapply(columns, function(column) {
    if (column %in% samples) return(column)
    candidates <- samples[vapply(samples, function(s) startsWith(column, paste0(s, "_")) ||
                                  startsWith(column, paste0(s, ".")), logical(1))]
    if (!length(candidates)) stop("Profile sample has no metadata match: ", column)
    candidates[which.max(nchar(candidates))]
  }, character(1), USE.NAMES = FALSE)
  if (anyDuplicated(matched)) stop("Multiple profile columns map to the same sample. Select one profiler/database table.")
  matched
}

tp_numeric_matrix <- function(x) {
  ans <- as.matrix(x)
  suppressWarnings(storage.mode(ans) <- "double")
  if (any(!is.finite(ans)) || any(ans < 0)) stop("Abundances must be numeric, finite, non-missing and nonnegative.")
  ans
}

tp_import <- function(profile, metadata, format = "taxpasta", rank = "Species",
                      abundance_type = "counts", taxonomy = NULL, group = NULL,
                      sample_column = NULL, profiler = basename(profile)) {
  if (!rank %in% c(tp_levels, "Feature")) stop("Unknown taxonomic rank.")
  if (!abundance_type %in% c("counts", "relative")) stop("Select counts or relative abundance.")
  meta <- tp_metadata(metadata, group, sample_column)
  tab <- tp_read_table(profile)
  if (ncol(tab) < 3 || nrow(tab) < 1) stop("A profile needs feature IDs and at least two sample columns.")
  notes <- character()
  lineage <- matrix("", nrow(tab), 7, dimnames = list(NULL, tp_levels))
  ids <- as.character(tab[[1]])
  if (anyNA(ids) || any(!nzchar(ids))) stop("Feature IDs must not be missing.")

  if (format == "megan") {
    named_ranks <- match(tolower(tp_levels), tolower(names(tab)))
    if (!anyNA(named_ranks)) {
      rank_columns <- names(tab)[named_ranks]
    } else if (ncol(tab) >= 9 && identical(tolower(names(tab)[1:7]), paste0("level_", 1:7))) {
      rank_columns <- names(tab)[1:7]
    } else stop("MEGAN input needs seven taxonomy columns (Level_1 through Level_7, or Kingdom through Species), followed by at least two sample columns.")
    lineage <- as.matrix(tab[, rank_columns, drop = FALSE]); lineage[is.na(lineage)] <- ""
    colnames(lineage) <- tp_levels
    sample_columns <- setdiff(names(tab), rank_columns)
    values <- tp_numeric_matrix(tab[, sample_columns, drop = FALSE])
    j <- if (rank == "Feature") length(tp_levels) else match(rank, tp_levels)
    feature <- apply(lineage[, seq_len(j), drop = FALSE], 1, paste, collapse = ";")
    keep <- if (rank == "Feature") rowSums(lineage != "") > 0 else nzchar(lineage[, rank])
    notes <- c(notes, paste("MEGAN taxonomy columns supplied the lineage;", sum(!keep), "rows without a selected-rank label were excluded."),
      "Named unclassified/null bins are retained as labelled; no external taxonomy map is required.")
    values <- values[keep, , drop = FALSE]; feature <- feature[keep]; lineage <- lineage[keep, , drop = FALSE]
  } else if (format == "mpa") {
    abundance_type <- "relative"
    # Select exactly one terminal rank, never sum parent and child clades.
    terminal <- vapply(strsplit(ids, "|", fixed = TRUE), tail, character(1), n = 1)
    prefixes <- c(Kingdom = "[dk]", Phylum = "p", Class = "c", Order = "o", Family = "f", Genus = "g", Species = "s")
    if (rank == "Feature") stop("Choose a taxonomic rank for a MetaPhlAn/Sylph clade table.")
    keep <- grepl(paste0("^", prefixes[[rank]], "__.+"), terminal)
    tab <- tab[keep, , drop = FALSE]; ids <- ids[keep]
    lineage <- matrix("", length(ids), 7, dimnames = list(NULL, tp_levels))
    for (i in seq_along(ids)) for (part in strsplit(ids[i], "|", fixed = TRUE)[[1]]) {
      prefix <- substr(part, 1, 1)
      j <- match(prefix, c("k", "p", "c", "o", "f", "g", "s"))
      if (prefix == "d") j <- 1L
      if (!is.na(j)) lineage[i, j] <- part
    }
    feature <- ids
    sample_columns <- setdiff(names(tab)[-1], c("NCBI_tax_id", "additional_species"))
    values <- tp_numeric_matrix(tab[, sample_columns, drop = FALSE])
    notes <- c(notes, "Selected terminal clades at one rank; parent clades and strain/SGB children were not added together.")
  } else if (format == "motus") {
    if (rank != "Species" && rank != "Feature") stop("The mOTUs consensus table supports Species or Feature; use a taxonomy-annotated TAXPASTA table for other ranks.")
    sample_columns <- setdiff(names(tab)[-1], "NCBI_tax_id")
    keep <- !ids %in% c("-1", "unassigned", "unclassified")
    tab <- tab[keep, , drop = FALSE]; ids <- ids[keep]
    values <- tp_numeric_matrix(tab[, sample_columns, drop = FALSE])
    lineage <- matrix("", length(ids), 7, dimnames = list(NULL, tp_levels))
    lineage[, "Species"] <- ids
    feature <- ids
  } else {
    annotation <- c("taxonomy_id", "name", "rank", "lineage", "lineage_names", tp_levels, paste0(tp_levels, "_id"))
    sample_columns <- setdiff(names(tab)[-1], annotation)
    values <- tp_numeric_matrix(tab[, sample_columns, drop = FALSE])
    feature <- ids
    map <- if (!is.null(taxonomy) && file.exists(taxonomy)) tp_read_table(taxonomy) else NULL
    if (all(tp_levels %in% names(tab))) {
      lineage <- as.matrix(tab[, tp_levels]); lineage[is.na(lineage)] <- ""
    } else if (!is.null(map)) {
      if (!all(c("taxonomy_id", tp_levels) %in% names(map))) stop("Taxonomy map needs taxonomy_id and Kingdom through Species columns.")
      if (anyDuplicated(map$taxonomy_id)) stop("Taxonomy map contains duplicate taxonomy_id values.")
      idx <- match(ids, as.character(map$taxonomy_id))
      lineage <- as.matrix(map[idx, tp_levels]); lineage[is.na(lineage)] <- ""
    } else if (rank != "Feature") stop("TAXPASTA IDs require a taxonomy.tsv map for rank aggregation. Upload the map or choose Feature.")
    if (rank != "Feature") {
      # Direct assignments roll into the selected ancestor; unresolved IDs are excluded.
      j <- match(rank, tp_levels)
      feature <- apply(lineage[, seq_len(j), drop = FALSE], 1, paste, collapse = ";")
      keep <- nzchar(lineage[, rank]) & !ids %in% c("0", "1", "-1")
      notes <- c(notes, paste(sum(!keep), "rows unresolved at", rank, "were excluded."))
      values <- values[keep, , drop = FALSE]; feature <- feature[keep]; lineage <- lineage[keep, , drop = FALSE]
    } else {
      keep <- !ids %in% c("0", "1", "-1")
      values <- values[keep, , drop = FALSE]; feature <- feature[keep]; lineage <- lineage[keep, , drop = FALSE]
    }
    if (grepl("metaphlan|sylph", profiler, ignore.case = TRUE)) abundance_type <- "relative"
    if (abundance_type == "relative" && format == "taxpasta") {
      notes <- c(notes, "This standardized table may contain scaled abundance values. Prefer the native merged clade table for MetaPhlAn/Sylph.")
    }
  }
  if (!nrow(values) || !ncol(values)) stop("No taxa or samples remain at the selected rank.")
  aliases <- tp_match_samples(colnames(values), meta$Samples)
  sample_map <- data.frame(profile_column = colnames(values), Samples = aliases)
  colnames(values) <- aliases
  extra <- setdiff(meta$Samples, aliases)
  if (length(extra)) notes <- c(notes, paste(length(extra), "metadata samples absent from this profile were excluded."))
  meta <- meta[aliases, , drop = FALSE]
  if (nrow(meta) < 2) stop("At least two matching samples are required.")
  if (abundance_type == "counts" && any(abs(values - round(values)) > 1e-7)) stop("The selected count table contains fractional values. Select relative abundance instead; counts will not be fabricated.")
  collapsed <- rowsum(values, group = feature, reorder = FALSE)
  tax <- as.data.frame(lineage[match(rownames(collapsed), feature), , drop = FALSE], stringsAsFactors = FALSE)
  rownames(tax) <- rownames(collapsed)
  keep <- rowSums(collapsed) > 0
  collapsed <- collapsed[keep, , drop = FALSE]; tax <- tax[keep, , drop = FALSE]
  if (!nrow(collapsed)) stop("All taxa have zero abundance.")
  # Keep full lineage in taxonomy, with compact rank labels for figures/tables.
  # Homonyms retain their lineage key so separate clades remain separate.
  if (rank %in% tp_levels) {
    labels <- as.character(tax[[rank]])
    ambiguous <- !nzchar(labels) | duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[ambiguous] <- rownames(collapsed)[ambiguous]
    rownames(collapsed) <- rownames(tax) <- make.unique(labels)
  }
  if (any(colSums(collapsed) == 0)) stop("Samples with zero abundance at this rank: ", paste(colnames(collapsed)[colSums(collapsed) == 0], collapse = ", "), ". Choose a broader rank or another profile.")
  if (abundance_type == "relative") notes <- c(notes, "Values are relative abundance, not sequencing counts. Count-only methods are disabled.")
  message("Imported ", profiler, ": ", nrow(collapsed), " taxa, ", ncol(collapsed), " samples; ", abundance_type, ".")
  if (length(notes)) message(paste(notes, collapse = "\n"))
  list(text_OTU_summary = paste(nrow(collapsed), "taxa at", rank, "level;", abundance_type, "from", profiler),
       metadata_summary = paste(names(table(meta$Condition)), table(meta$Condition), collapse = "; "),
       Number_of_samples = nrow(meta), Data_OTU = as.data.frame(collapsed), Data_Index = meta$Condition,
       Type = rank, Data_Index1 = meta[, setdiff(names(meta), "Samples"), drop = FALSE],
       Tax_data = data.frame(Taxon = rownames(collapsed), row.names = rownames(collapsed)),
       Data_Index2 = meta, Data_Index3 = unique(meta["Condition"]),
       total_counts = data.frame(Samples = colnames(collapsed), Total_counts = colSums(collapsed), row.names = NULL),
       Tax_data_full = tax, abundance_type = abundance_type, profiler = profiler,
       source = normalizePath(profile), import_notes = notes, sample_map = sample_map)
}

md_require_counts <- function(data, method) {
  if (identical(data$abundance_type, "relative")) stop(method, " requires sequencing counts. This profile contains relative abundances. Use a count profile or an abundance-compatible method.")
  invisible(TRUE)
}
