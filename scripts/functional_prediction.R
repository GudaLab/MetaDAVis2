# Requires: ggpicrust2, ggplot2, tibble, dplyr
# Functional/pathway differential abundance from a PICRUSt2 prediction table.
#
# NOTE on input: true 16S->function prediction (PICRUSt2) needs representative sequences,
# so it cannot be produced from a collapsed taxa-count table. This module therefore takes a
# user-supplied PICRUSt2 abundance table (KO_metagenome_out/pred_metagenome_unstrat.tsv,
# or a KEGG/MetaCyc pathway abundance table) and performs DA + visualization in-app.
#
# abundance_file : path to a TSV; first column = feature ID (KO/EC/pathway), remaining = sample counts
# group_index    : data.frame, rownames = samples, "Condition" column ([[7]])

functional_prediction_analysis <- function(
    abundance_file,
    group_index,
    daa_method   = "ALDEx2",   # "ALDEx2","DESeq2","edgeR","limma voom","metagenomeSeq","Maaslin2"
    pvalue       = 0.05,
    feature_type = "KO",       # "KO","EC","MetaCyc" (for optional annotation)
    mapping_file = NULL        # optional TSV (feature ID + name) to add descriptions
){
  if (!requireNamespace("ggpicrust2", quietly = TRUE)) {
    stop("Package 'ggpicrust2' is required. Install with install.packages('ggpicrust2').")
  }
  if (is.null(abundance_file) || !file.exists(abundance_file)) {
    stop("Please upload a PICRUSt2 abundance table (TSV) for the Functional Prediction tab.")
  }

  # quote = "" so descriptions containing quote characters don't corrupt the column parse.
  abund <- utils::read.delim(abundance_file, header = TRUE, sep = "\t", check.names = FALSE, quote = "")
  colnames(abund)[1] <- "feature"
  abund <- abund[!duplicated(abund$feature), , drop = FALSE]

  # If the table carries a built-in name column (PICRUSt2 *_descrip.tsv: function,
  # description, samples...), pull it out as a feature->name map so it is NOT treated as
  # a sample. An optional separate mapping file (ID + name) is merged and takes priority.
  desc_map <- NULL
  dcol <- names(abund)[tolower(names(abund)) %in% c("description", "descriptions", "name", "names", "label")]
  # Fallback: no obviously-named description column, but the 2nd column is text (non-numeric)
  # while sample columns are numeric -> treat column 2 as the name column.
  if (!length(dcol) && ncol(abund) >= 3) {
    c2 <- as.character(abund[[2]])
    if (mean(is.na(suppressWarnings(as.numeric(c2)))) > 0.5) dcol <- names(abund)[2]
  }
  message("Functional prediction: read ", nrow(abund), " features x ", max(0, ncol(abund) - 1),
          " other columns; first feature = '", if (nrow(abund)) as.character(abund$feature)[1] else "?",
          "'; description column ", if (length(dcol)) paste0("= '", dcol[1], "'") else "NOT detected", ".")
  if (length(dcol)) {
    dcol <- dcol[1]
    desc_map <- data.frame(feature = as.character(abund$feature),
                           description = as.character(abund[[dcol]]), stringsAsFactors = FALSE)
    abund[[dcol]] <- NULL
  }
  if (!is.null(mapping_file) && nzchar(mapping_file) && file.exists(mapping_file)) {
    mp <- tryCatch(utils::read.delim(mapping_file, header = TRUE, sep = "\t", check.names = FALSE, quote = ""),
                   error = function(e) NULL)
    if (!is.null(mp) && ncol(mp) >= 2) {
      # column 1 = feature ID; the name column is a detected name-like column, else column 2
      # (so an ASV_tax table [ASV ID + lineage] can supply Species/Genus names too).
      ncand <- names(mp)[tolower(names(mp)) %in% c("description", "name", "label", "species",
                                                   "genus", "taxon", "taxonomy", "function")]
      ncol_name <- if (length(ncand)) ncand[1] else names(mp)[2]
      mp2 <- data.frame(feature = as.character(mp[[1]]), description = as.character(mp[[ncol_name]]),
                        stringsAsFactors = FALSE)
      desc_map <- unique(rbind(mp2, desc_map))   # mapping file wins on duplicate IDs
      message("Functional prediction: loaded ", nrow(mp2), " ID->name pairs from the mapping file (name column: '", ncol_name, "').")
    }
  }

  meta <- data.frame(sample = rownames(group_index),
                     Condition = as.character(group_index[["Condition"]]),
                     stringsAsFactors = FALSE)
  # keep only samples present in both
  common <- intersect(meta$sample, colnames(abund))
  if (length(common) < 4) {
    stop("Fewer than 4 overlapping samples between the abundance table and the metadata.")
  }
  meta <- meta[meta$sample %in% common, , drop = FALSE]
  abund <- abund[, c("feature", common), drop = FALSE]

  daa <- ggpicrust2::pathway_daa(
    abundance = tibble::column_to_rownames(abund, "feature"),
    metadata  = meta, group = "Condition",
    daa_method = daa_method, select = NULL, reference = NULL
  )

  # pathway_daa can return several sub-methods from a single call (e.g. ALDEx2 yields
  # both "ALDEx2_Welch's t test" and "ALDEx2_Wilcoxon rank test"). pathway_errorbar
  # rejects a daa_results_df that mixes methods, so keep just one (prefer Wilcoxon) for
  # the significance table and the error-bar plot.
  if ("method" %in% names(daa)) {
    methods_present <- unique(as.character(daa$method))
    if (length(methods_present) > 1) {
      pick <- methods_present[grepl("Wilcoxon", methods_present, ignore.case = TRUE)]
      pick <- if (length(pick)) pick[1] else methods_present[1]
      message("Functional prediction: pathway_daa returned multiple methods (",
              paste(methods_present, collapse = "; "), "); using '", pick,
              "' for the significance table and error-bar plot.")
      daa <- daa[as.character(daa$method) == pick, , drop = FALSE]
    }
  }

  # Attach human-readable descriptions: prefer the built-in/uploaded map, else fall back
  # to ggpicrust2 annotation for standard KO/EC/MetaCyc IDs.
  if (!is.null(desc_map)) {
    daa$description <- desc_map$description[match(as.character(daa$feature), as.character(desc_map$feature))]
    has_desc <- TRUE
  } else {
    daa <- tryCatch({
      ann <- ggpicrust2::pathway_annotation(pathway = feature_type, daa_results_df = daa, ko_to_kegg = FALSE)
      if (is.data.frame(ann) && "description" %in% names(ann) && nrow(ann) == nrow(daa)) ann else daa
    }, error = function(e) {
      message("Functional prediction: could not annotate ", feature_type,
              " descriptions (", conditionMessage(e), "); showing feature IDs only.")
      daa
    })
    has_desc <- "description" %in% names(daa)
  }
  if (has_desc) {
    daa$description <- ifelse(is.na(daa$description) | daa$description == "", daa$feature, daa$description)
    # If nothing useful was added (every "description" just echoes the feature ID - e.g.
    # ASV/hash IDs with no mapping), drop the duplicate column and tell the user.
    if (all(as.character(daa$description) == as.character(daa$feature))) {
      daa$description <- NULL
      has_desc <- FALSE
      message("Functional prediction: feature IDs were not recognised as ", feature_type,
              " identifiers and no mapping matched, so no names were added. Upload a *_descrip.tsv ",
              "table (function, description, samples...) or a mapping file (ID + name) to get names.")
    } else {
      daa <- daa[, c("feature", "description", setdiff(names(daa), c("feature", "description"))), drop = FALSE]
    }
  }

  sig <- daa[which(daa$p_adjust < as.numeric(pvalue)), , drop = FALSE]

  # Error-bar plot of the top significant pathways
  plot_obj <- tryCatch({
    top_feats <- utils::head(sig$feature[order(sig$p_adjust)], 30)
    ab_mat <- tibble::column_to_rownames(abund, "feature")
    ggpicrust2::pathway_errorbar(
      abundance = ab_mat[rownames(ab_mat) %in% top_feats, , drop = FALSE],
      daa_results_df = daa[daa$feature %in% top_feats, , drop = FALSE],
      Group = meta$Condition, p_values_threshold = as.numeric(pvalue),
      order = "group", select = NULL, ko_to_kegg = FALSE,
      x_lab = if (has_desc) "description" else "feature"
    )
  }, error = function(e) {
    message("Functional prediction: error-bar plot unavailable: ", conditionMessage(e))
    ggplot2::ggplot() + ggplot2::labs(title = paste("Error-bar plot unavailable:", conditionMessage(e))) +
      ggplot2::theme_void()
  })

  name_note <- if (isTRUE(has_desc)) {
    " Names are shown in the 'description' column."
  } else {
    paste0(" NOTE: no names were added - the feature IDs (e.g. '",
           if (nrow(daa)) as.character(daa$feature)[1] else "?",
           "') are not ", feature_type,
           " identifiers; they look like ASV/sequence IDs. Upload a PICRUSt2 *_descrip.tsv table ",
           "(EC/KO/MetaCyc - download links are in the sidebar) as the abundance table.")
  }
  # Coerce to plain data.frames and flatten any list/matrix columns: ggpicrust2 can return
  # non-atomic columns that make DT::datatable render a blank table (the plot then looks like
  # the only thing that "works"). This keeps the Significant/All results tabs, the CSV
  # downloads and the bulk export all rendering correctly.
  flatten_df <- function(x) {
    if (is.null(x) || !NROW(x)) return(as.data.frame(x, stringsAsFactors = FALSE))
    x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
    for (nm in names(x)) {
      col <- x[[nm]]
      if (is.list(col) || !is.null(dim(col))) {
        x[[nm]] <- vapply(seq_len(nrow(x)),
                          function(r) paste(unlist(col[r]), collapse = "; "), character(1))
      }
    }
    x
  }
  sig <- flatten_df(sig)
  daa <- flatten_df(daa)

  list(
    text        = paste0("Functional DA (", daa_method, "): ", nrow(sig),
                         " significant features at adj.p < ", pvalue, " (", feature_type, ").", name_note),
    significant = sig,
    all_results = daa,
    plot        = plot_obj
  )
}
