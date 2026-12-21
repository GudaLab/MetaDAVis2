# Requires: ape, phyloseq, picante, vegan, ggplot2, RColorBrewer
# Phylogenetic-tree analyses that the collapsed taxa tables cannot do:
#   * Faith's phylogenetic diversity (alpha) per sample, compared by condition
#   * weighted / unweighted UniFrac (beta) with PCoA ordination + PERMANOVA
#   * a compact phylogenetic tree plot
#
# asv_file    : path to an ASV/feature count table (feature IDs in col 1, samples in the rest)
# tree_file   : path to a Newick (.nwk) tree whose tips are the feature IDs
# group_index : data.frame with Samples + Condition (dataInput_RA_level()[[9]])

phylotree_analysis <- function(
    asv_file,
    tree_file,
    group_index,
    unifrac_type = "weighted",   # "weighted" or "unweighted"
    color_palette = "RdYlBu",
    permutations = 999,
    show_head = TRUE
){
  for (pkg in c("ape", "phyloseq", "picante", "vegan")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Install with install.packages('", pkg,
           "') or BiocManager::install('phyloseq').")
    }
  }
  if (is.null(asv_file) || !file.exists(asv_file)) stop("Please upload an ASV/feature count table.")
  if (is.null(tree_file) || !file.exists(tree_file)) stop("Please upload a Newick (.nwk) phylogenetic tree.")

  # --- read ASV table (features x samples) ---
  sep <- if (grepl("\\.csv$", asv_file, ignore.case = TRUE)) "," else "\t"
  asv <- utils::read.delim(asv_file, header = TRUE, sep = sep, check.names = FALSE)
  colnames(asv)[1] <- "FeatureID"
  asv <- asv[!duplicated(asv$FeatureID), ]
  rownames(asv) <- asv$FeatureID
  asv$FeatureID <- NULL
  counts <- as.matrix(asv)
  storage.mode(counts) <- "numeric"

  # --- read + align tree ---
  tree <- ape::read.tree(tree_file)
  if (is.null(tree)) stop("Could not read the Newick tree.")
  common_feat <- intersect(rownames(counts), tree$tip.label)
  if (length(common_feat) < 3) {
    stop("Fewer than 3 features shared between the ASV table and the tree tips - are they from the same run?")
  }
  counts <- counts[common_feat, , drop = FALSE]
  tree <- ape::keep.tip(tree, common_feat)

  # --- align samples to metadata ---
  meta <- data.frame(Samples = as.character(group_index[[1]]),
                     Condition = as.character(group_index[[2]]), stringsAsFactors = FALSE)
  common_samp <- intersect(colnames(counts), meta$Samples)
  if (length(common_samp) < 4) stop("Fewer than 4 samples shared between the ASV table and the loaded metadata.")
  counts <- counts[, common_samp, drop = FALSE]
  meta <- meta[match(common_samp, meta$Samples), , drop = FALSE]
  rownames(meta) <- meta$Samples
  cond <- factor(meta$Condition)

  # colors
  pal_ok <- color_palette %in% rownames(RColorBrewer::brewer.pal.info)
  ncond <- length(levels(cond))
  base_cols <- if (pal_ok) {
    RColorBrewer::brewer.pal(min(RColorBrewer::brewer.pal.info[color_palette, "maxcolors"], max(3, ncond)), color_palette)
  } else c("#4575b4", "#d73027", "#1a9850", "#984ea3", "#ff7f00")
  colors <- grDevices::colorRampPalette(base_cols)(ncond)

  # --- Faith's PD (alpha) ---
  pd_df <- picante::pd(samp = t(counts), tree = tree, include.root = FALSE)
  pd_df$Samples <- rownames(pd_df)
  pd_df$Condition <- meta[rownames(pd_df), "Condition"]
  pd_tbl <- pd_df[, c("Samples", "Condition", "PD", "SR")]
  colnames(pd_tbl) <- c("Samples", "Condition", "Faith_PD", "Species_Richness")

  comps <- if (ncond >= 2) combn(levels(cond), 2, simplify = FALSE) else NULL
  pd_plot <- ggplot2::ggplot(pd_tbl, ggplot2::aes(x = Condition, y = Faith_PD, color = Condition)) +
    ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.6) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = NULL) +
    ggplot2::theme_bw()
  if (!is.null(comps) && requireNamespace("ggpubr", quietly = TRUE)) {
    pd_plot <- pd_plot + ggpubr::stat_compare_means(comparisons = comps, method = "wilcox.test", label = "p.format")
  }

  # --- UniFrac (beta) + PCoA + PERMANOVA ---
  weighted <- identical(unifrac_type, "weighted")
  physeq <- phyloseq::phyloseq(
    phyloseq::otu_table(counts, taxa_are_rows = TRUE),
    phyloseq::phy_tree(tree),
    phyloseq::sample_data(meta)
  )
  uni <- phyloseq::UniFrac(physeq, weighted = weighted, normalized = TRUE, parallel = FALSE)

  pcoa <- ape::pcoa(as.matrix(uni))
  eig <- pcoa$values$Relative_eig
  scores <- as.data.frame(pcoa$vectors[, 1:2, drop = FALSE])
  colnames(scores) <- c("PCoA1", "PCoA2")
  scores$Condition <- meta[rownames(scores), "Condition"]
  ax1 <- paste0("PCoA1 (", round(100 * eig[1], 1), "%)")
  ax2 <- paste0("PCoA2 (", round(100 * eig[2], 1), "%)")
  unifrac_plot <- ggplot2::ggplot(scores, ggplot2::aes(PCoA1, PCoA2, color = Condition)) +
    ggplot2::geom_point(size = 3, alpha = 0.85) +
    ggplot2::stat_ellipse(type = "norm", linetype = 2) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::labs(title = paste0(ifelse(weighted, "Weighted", "Unweighted"), " UniFrac PCoA"),
                  x = ax1, y = ax2) +
    ggplot2::theme_bw()

  permanova <- tryCatch({
    ad <- vegan::adonis2(uni ~ Condition, data = meta, permutations = as.numeric(permutations))
    df <- as.data.frame(ad)
    data.frame(Term = rownames(df), df, row.names = NULL, check.names = FALSE)
  }, error = function(e) data.frame(Note = paste("PERMANOVA failed:", conditionMessage(e)), stringsAsFactors = FALSE))

  list(
    text        = paste0("Phylogenetic analysis on ", length(common_feat), " features x ",
                         length(common_samp), " samples. ",
                         ifelse(weighted, "Weighted", "Unweighted"), " UniFrac."),
    pd_table    = pd_tbl,
    pd_plot     = pd_plot,
    unifrac_plot = unifrac_plot,
    permanova   = permanova,
    tree        = tree   # the pruned tree; drawn separately so display toggles are instant
  )
}

# Draw the phylogenetic tree with user-controlled display options.
# Kept separate from phylotree_analysis so toggling labels does not recompute UniFrac/PD.
phylo_tree_plot <- function(tree, show_tip = FALSE, show_support = FALSE,
                            tip_size = 0.5, layout = "fan") {
  if (!requireNamespace("ape", quietly = TRUE)) stop("Package 'ape' is required.")
  if (is.null(tree)) { graphics::plot.new(); graphics::title("Run the analysis to view the tree."); return(invisible(NULL)) }
  layout <- as.character(layout)[1]
  if (!layout %in% c("phylogram", "cladogram", "fan", "unrooted", "radial")) layout <- "fan"
  tip_size <- suppressWarnings(as.numeric(tip_size)); if (!is.finite(tip_size) || tip_size <= 0) tip_size <- 0.5

  op <- graphics::par(mar = c(1, 1, 2, 1)); on.exit(graphics::par(op), add = TRUE)
  ape::plot.phylo(tree, type = layout, show.tip.label = isTRUE(show_tip),
                  cex = tip_size, edge.width = 0.5, label.offset = 0.002,
                  main = paste0("Phylogenetic tree (", length(tree$tip.label), " features)"))
  if (isTRUE(show_support) && !is.null(tree$node.label) && any(nzchar(as.character(tree$node.label)))) {
    lab <- tree$node.label
    supp <- suppressWarnings(as.numeric(lab))
    lab_show <- ifelse(is.finite(supp), formatC(supp, format = "g", digits = 2), lab)
    ape::nodelabels(text = lab_show, frame = "none", col = "red",
                    cex = max(0.3, tip_size * 0.85), adj = c(1.2, -0.2))
  }
}
