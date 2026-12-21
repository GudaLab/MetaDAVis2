# Requires: microbiomeMarker, phyloseq, ggplot2
# Unified microbial marker discovery (LEfSe / ALDEx2 / ANCOM ...) with cladogram + effect-size plot.
#
# OTU_input   : counts matrix, taxa in rows, samples in columns ([[4]])
# group_index : data.frame, rownames = samples, "Condition" column ([[7]])
# tax_index   : single-column taxonomy data.frame ([[8]])

microbiome_marker_analysis <- function(
    OTU_input,
    group_index,
    tax_index,
    rank          = "Species", # the taxonomic level the data was collapsed to (Kingdom..Species)
    tax_full      = NULL,      # optional multi-rank lineage (Kingdom..rank) for the LEfSe cladogram
    method        = "lefse",   # "lefse","aldex","ancom","edger","deseq2","metagenomeseq"
    lda_cutoff    = 2,
    pvalue        = 0.05,
    draw_cladogram = FALSE,     # LEfSe cladogram is opt-in: plot_cladogram (ggtree) can crash R
    color_palette = "Set1",
    plot_taxa_mode = "all",    # effect-size plot: "all" significant markers or a "selected" number
    plot_top_n    = 25         # markers in the plot when plot_taxa_mode = "selected" (2-100)
){
  for (pkg in c("microbiomeMarker", "phyloseq")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Install with BiocManager::install('", pkg, "').")
    }
  }

  counts <- as.matrix(OTU_input)
  storage.mode(counts) <- "integer"

  # microbiomeMarker requires the tax_table column name(s) to be valid taxonomic
  # ranks (Kingdom..Species).
  valid_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  rank <- as.character(rank)[1]
  if (is.na(rank) || !rank %in% valid_ranks) rank <- "Species"

  # Prefer the full multi-rank lineage (enables a LEfSe cladogram). Fall back to a
  # single-rank table when it is unavailable.
  multi_rank <- FALSE
  tf <- tryCatch(as.data.frame(tax_full, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(tf) && nrow(tf) == nrow(counts) && ncol(tf) >= 2 &&
      all(colnames(tf) %in% valid_ranks)) {
    tf <- tf[, colnames(tf) %in% valid_ranks, drop = FALSE]
    tf[is.na(tf) | tf == ""] <- "unclassified"
    rownames(tf) <- rownames(counts)
    tax_mat <- as.matrix(tf)
    multi_rank <- TRUE
  } else {
    tx <- as.data.frame(tax_index, stringsAsFactors = FALSE)
    colnames(tx)[1] <- "Taxon"
    rownames(tx) <- rownames(counts)
    tax_mat <- matrix(tx$Taxon, ncol = 1, dimnames = list(rownames(counts), rank))
  }
  # LEfSe needs cross-rank aggregation ("all") to build a cladogram; the other
  # methods stay at the single chosen level.
  lefse_rank <- if (multi_rank) "all" else rank

  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(counts, taxa_are_rows = TRUE),
    phyloseq::tax_table(tax_mat),
    phyloseq::sample_data(data.frame(Condition = factor(group_index[colnames(counts), "Condition"]),
                                     row.names = colnames(counts)))
  )

  mm <- switch(
    method,
    lefse = microbiomeMarker::run_lefse(ps, group = "Condition", taxa_rank = lefse_rank, norm = "CPM",
                                        lda_cutoff = as.numeric(lda_cutoff),
                                        kw_cutoff = as.numeric(pvalue), wilcoxon_cutoff = as.numeric(pvalue)),
    aldex = microbiomeMarker::run_aldex(ps, group = "Condition", taxa_rank = rank, p_adjust = "BH"),
    ancom = microbiomeMarker::run_ancom(ps, group = "Condition", taxa_rank = rank),
    edger = microbiomeMarker::run_edger(ps, group = "Condition", taxa_rank = rank, pvalue_cutoff = as.numeric(pvalue)),
    deseq2 = microbiomeMarker::run_deseq2(ps, group = "Condition", taxa_rank = rank, pvalue_cutoff = as.numeric(pvalue)),
    metagenomeseq = microbiomeMarker::run_metagenomeseq(ps, group = "Condition", taxa_rank = rank, pvalue_cutoff = as.numeric(pvalue)),
    stop("Unknown method: ", method)
  )

  marker_df <- as.data.frame(microbiomeMarker::marker_table(mm))
  # microbiomeMarker's marker_table is an S4 data.frame *subclass*; write.csv() on it can
  # emit only the header row (DT renders it fine, which hides the problem). Rebuild as a
  # plain base data.frame so both the single-table and bulk CSV downloads keep every row.
  if (!identical(class(marker_df), "data.frame")) {
    rn <- rownames(marker_df)
    marker_df <- data.frame(marker_df, check.names = FALSE, stringsAsFactors = FALSE)
    if (!"feature" %in% names(marker_df) && length(rn) == nrow(marker_df) &&
        !all(rn == as.character(seq_len(nrow(marker_df))))) {
      marker_df <- cbind(feature = rn, marker_df)
    }
  }

  # Markers drawn in the effect-size plot: all significant markers, or a selected number
  # (the same "All significant / Selected number" choice as the Differential analysis
  # menus). The selected markers are those with the largest |effect size| (LDA score,
  # log2 fold change, ...; ties broken by the smaller adjusted p-value). The Markers table
  # and its CSV always keep every significant marker.
  plot_taxa_mode <- tolower(as.character(plot_taxa_mode)[1])
  if (!length(plot_taxa_mode) || is.na(plot_taxa_mode) || !nzchar(plot_taxa_mode)) plot_taxa_mode <- "all"
  plot_top_n <- suppressWarnings(as.integer(plot_top_n)[1])
  if (!length(plot_top_n) || is.na(plot_top_n)) plot_top_n <- 25L
  plot_top_n <- min(100L, max(2L, plot_top_n))
  n_markers <- nrow(marker_df)
  plot_features <- NULL
  if (plot_taxa_mode %in% c("selected", "selected_number", "top_n") &&
      n_markers > plot_top_n && "feature" %in% names(marker_df)) {
    ef_col <- grep("^ef_", names(marker_df), value = TRUE)[1]
    ef  <- if (!is.na(ef_col)) abs(suppressWarnings(as.numeric(marker_df[[ef_col]]))) else rep(NA_real_, n_markers)
    pad <- if ("padj" %in% names(marker_df)) suppressWarnings(as.numeric(marker_df$padj)) else rep(NA_real_, n_markers)
    ord <- order(-ef, pad, na.last = TRUE)
    plot_features <- as.character(marker_df$feature[ord[seq_len(plot_top_n)]])
  }

  # Effect-size bar plot (always available)
  ef_plot <- tryCatch({
    p <- if (is.null(plot_features)) {
      microbiomeMarker::plot_ef_bar(mm)
    } else {
      # plot_ef_bar(markers = ) draws only the chosen markers; older microbiomeMarker
      # versions without that argument get a marker_table subset instead.
      tryCatch(
        microbiomeMarker::plot_ef_bar(mm, markers = plot_features),
        error = function(e) {
          mt <- microbiomeMarker::marker_table(mm)
          keep <- which(as.character(data.frame(mt)$feature) %in% plot_features)
          microbiomeMarker::plot_ef_bar(microbiomeMarker::`marker_table<-`(mm, mt[keep, ]))
        }
      )
    }
    p + ggplot2::theme_bw()
  }, error = function(e) ggplot2::ggplot() + ggplot2::labs(title = "Effect-size plot unavailable") + ggplot2::theme_void())

  # Cladogram (LEfSe only; needs the multi-rank lineage)
  clado_img  <- NULL
  clado_msg  <- NULL
  if (identical(method, "lefse")) {
    if (!isTRUE(draw_cladogram)) {
      clado_msg <- "Cladogram is off by default (it can be unstable with some ggtree/treeio versions and may close the app). Tick 'Draw LEfSe cladogram' in the sidebar and re-run to generate it. The marker table and effect-size plot are unaffected."
    } else if (!multi_rank) {
      clado_msg <- "Cladogram needs a multi-rank taxonomy. Re-run after loading data so the full lineage (Kingdom..level) is available."
    } else if (!nrow(marker_df)) {
      clado_msg <- "No significant markers were found, so there is nothing to draw on the cladogram. Loosen the LDA / p-value cut-offs."
    } else if (!requireNamespace("callr", quietly = TRUE)) {
      clado_msg <- "The cladogram needs the 'callr' package so it can render in an isolated process (plot_cladogram/ggtree can crash R). Install it with install.packages('callr'), then re-run. The marker table and effect-size plot are unaffected."
    } else {
      # microbiomeMarker::plot_cladogram is ggtree-based and can crash R at the C level
      # (e.g. "INTEGER() ... unknown type #27" / segfault) on some ggtree/treeio versions.
      # A C-level crash cannot be caught with tryCatch, so render it in a SEPARATE R
      # process via callr, straight to a PNG. If that process dies, only it dies - the
      # app stays open, and we show the image on success or a clear message on failure.
      grp <- tryCatch(unique(as.character(marker_df$enrich_group)), error = function(e) NULL)
      ng  <- max(2, if (length(grp)) length(grp) else 2)
      palettes <- list(
        grDevices::rainbow(ng),
        c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF")[seq_len(ng)],
        NULL
      )
      out_png <- tempfile(fileext = ".png")
      cond_vec <- as.character(group_index[colnames(counts), "Condition"])
      # IMPORTANT: pass only plain matrices/vectors to the subprocess (NOT the S4
      # microbiomeMarker object). An S4 object fails to deserialize before its class is
      # loaded, which crashes the fresh R at startup ("could not start R"). So we rebuild
      # the phyloseq and re-run LEfSe inside the subprocess, then plot straight to a PNG.
      res <- tryCatch(
        callr::r(
          function(counts, tax_mat, cond, lefse_rank, lda_cutoff, pvalue, out_png, palettes) {
            suppressPackageStartupMessages({ library(phyloseq); library(microbiomeMarker); library(ggplot2) })
            ps <- phyloseq::phyloseq(
              phyloseq::otu_table(counts, taxa_are_rows = TRUE),
              phyloseq::tax_table(tax_mat),
              phyloseq::sample_data(data.frame(Condition = factor(cond), row.names = colnames(counts))))
            mm <- microbiomeMarker::run_lefse(ps, group = "Condition", taxa_rank = lefse_rank, norm = "CPM",
                                              lda_cutoff = as.numeric(lda_cutoff), kw_cutoff = as.numeric(pvalue),
                                              wilcoxon_cutoff = as.numeric(pvalue))
            last_err <- NULL
            for (pc in palettes) {
              ok <- tryCatch({
                p <- if (is.null(pc)) microbiomeMarker::plot_cladogram(mm) else microbiomeMarker::plot_cladogram(mm, color = pc)
                ggplot2::ggsave(out_png, plot = p + ggplot2::theme(legend.position = "right"),
                                width = 9, height = 8, dpi = 150, limitsize = FALSE)
                TRUE
              }, error = function(e) { last_err <<- conditionMessage(e); FALSE })
              if (isTRUE(ok)) return(list(ok = TRUE))
            }
            list(ok = FALSE, err = if (is.null(last_err)) "unknown error" else last_err)
          },
          args = list(counts = counts, tax_mat = tax_mat, cond = cond_vec, lefse_rank = lefse_rank,
                      lda_cutoff = lda_cutoff, pvalue = pvalue, out_png = out_png, palettes = palettes)
        ),
        error = function(e) list(ok = FALSE, crashed = TRUE, err = conditionMessage(e))
      )
      if (isTRUE(res$ok) && file.exists(out_png)) {
        clado_img <- out_png
      } else {
        .err <- if (!is.null(res$err)) res$err else "unknown error"
        clado_msg <- paste0(
          "Cladogram could not be drawn (", .err, "). ",
          if (isTRUE(res$crashed))
            "The ggtree/treeio plotting step crashed its isolated R process - the app stayed open. This is a package version mismatch; update with BiocManager::install(c('ggtree','treeio','tidytree','ape')). "
          else
            "This is typically a ggtree/treeio/tidytree version mismatch - update with BiocManager::install(c('ggtree','treeio','tidytree')). ",
          "The effect-size plot and marker table are unaffected."
        )
      }
    }
  } else {
    clado_msg <- "Cladogram is available for the LEfSe method only."
  }

  list(
    text       = paste0("microbiomeMarker (", method, "): ", nrow(marker_df), " markers identified.",
                        if (!is.null(plot_features))
                          paste0(" The effect-size plot shows the ", length(plot_features),
                                 " with the largest |effect size|; the Markers table lists all ",
                                 nrow(marker_df), ".") else ""),
    markers    = marker_df,
    ef_plot    = ef_plot,
    clado_img  = clado_img,
    has_clado  = !is.null(clado_img),
    clado_msg  = if (is.null(clado_msg)) "Cladogram unavailable." else clado_msg
  )
}
