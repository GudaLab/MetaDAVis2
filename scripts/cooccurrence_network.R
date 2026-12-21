# Requires: NetCoMi (GitHub: stefpeschel/NetCoMi), SpiecEasi (GitHub: zdk123/SpiecEasi), igraph
# Microbial co-occurrence network construction, hub detection, and two-group comparison.
#
# OTU_input   : counts matrix, taxa in rows, samples in columns (dataInput_RA_level()[[4]])
# group_index : data.frame with rownames = sample IDs and a "Condition" column ([[7]])
source("scripts/network_tables.R", local = TRUE)

cooccurrence_network <- function(
    OTU_input,
    group_index,
    measure        = "spearman",   # "spearman","pearson","sparcc","spieceasi"
    n_taxa         = 50,            # keep this many highest-frequency taxa
    assoc_thresh   = 0.3,          # absolute association threshold for an edge
    compare_groups = TRUE,         # build UC-vs-HC comparison when 2 groups exist
    seed           = 12345
){
  if (!requireNamespace("NetCoMi", quietly = TRUE)) {
    stop("Package 'NetCoMi' is required. Install with: devtools::install_github('stefpeschel/NetCoMi', dependencies = TRUE)")
  }

  # NetCoMi expects samples in ROWS, taxa in columns
  mat <- t(as.matrix(OTU_input))
  storage.mode(mat) <- "numeric"

  cond <- as.character(group_index[["Condition"]])
  names(cond) <- rownames(group_index)
  cond <- cond[rownames(mat)]
  groups <- unique(cond[!is.na(cond)])

  n_taxa <- max(5, min(as.numeric(n_taxa), ncol(mat)))
  assoc_thresh <- as.numeric(assoc_thresh)

  two_group <- isTRUE(compare_groups) && length(groups) == 2

  # Shared netConstruct arguments (single- and two-group calls differ only in data).
  netConstruct_args <- list(
    measure = measure,
    filtTax = "highestFreq", filtTaxPar = list(highestFreq = n_taxa),
    zeroMethod = "multRepl", normMethod = "clr",
    sparsMethod = "threshold", thresh = assoc_thresh,
    dissFunc = "signed", verbose = 0, seed = seed
  )
  # Wrap construction so a NetCoMi/igraph failure surfaces as an actionable message
  # instead of a cryptic "argument is of length zero".
  net <- tryCatch(
    if (two_group) {
      g1 <- mat[cond == groups[1], , drop = FALSE]
      g2 <- mat[cond == groups[2], , drop = FALSE]
      do.call(NetCoMi::netConstruct, c(list(data = g1, data2 = g2), netConstruct_args))
    } else {
      do.call(NetCoMi::netConstruct, c(list(data = mat), netConstruct_args))
    },
    error = function(e) stop(
      "Co-occurrence network construction failed: ", conditionMessage(e),
      ". Try the Spearman measure, fewer 'Top N taxa', or a lower 'Edge |association| threshold'."
    )
  )

  # netAnalyze restricted to the largest connected component (centrLCC = TRUE) with
  # eigenvector hubs fails with "argument is of length zero" when too few edges pass
  # the threshold - the LCC is empty or a single node, common once samples are split
  # into two groups. Fall back to the full network with degree-based hubs so the user
  # still gets a result; only error out (with guidance) if that also fails.
  props <- tryCatch(
    NetCoMi::netAnalyze(net, centrLCC = TRUE, hubPar = "eigenvector",
                        clustMethod = "cluster_fast_greedy", normDeg = FALSE),
    error = function(e) tryCatch(
      NetCoMi::netAnalyze(net, centrLCC = FALSE, hubPar = "degree",
                          clustMethod = "cluster_fast_greedy", normDeg = FALSE),
      error = function(e2) stop(
        "Network analysis failed: ", conditionMessage(e2),
        ". Too few edges passed the threshold - lower the 'Edge |association| threshold' ",
        "(e.g. 0.2) or increase 'Top N taxa'."
      )
    )
  )

  # Hub taxa table
  hubs <- props$hubs
  hub_df <- if (two_group) {
    data.frame(
      Group_1_hubs = paste(if (length(hubs$hubs1)) hubs$hubs1 else "none", collapse = ", "),
      Group_2_hubs = paste(if (length(hubs$hubs2)) hubs$hubs2 else "none", collapse = ", "),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(Hub_taxa = paste(if (length(hubs$hubs1)) hubs$hubs1 else "none", collapse = ", "),
               stringsAsFactors = FALSE)
  }

  # Centrality / degree summary table
  centr <- md_network_centrality_table(props, groups, two_group)

  # Comparison summary (two groups only)
  comp_df <- data.frame(Note = "Comparison requires exactly two conditions.", stringsAsFactors = FALSE)
  if (two_group) {
    comp_df <- tryCatch({
      cmp <- NetCoMi::netCompare(props, permTest = FALSE, verbose = FALSE)
      s <- summary(cmp, groupNames = groups)
      md_network_comparison_table(s)
    }, error = function(e) data.frame(Note = paste("netCompare failed:", conditionMessage(e)), stringsAsFactors = FALSE))
  }

  list(
    props      = props,       # drawn separately so label/size toggles are instant (no re-fit)
    two_group  = two_group,
    groups     = groups,
    hub_table  = hub_df,
    centrality = centr,
    comparison = comp_df,
    text       = paste0("Network built with measure='", measure, "' on top ", n_taxa,
                        " taxa; edge |assoc| >= ", assoc_thresh,
                        if (two_group) paste0("; comparing ", groups[1], " vs ", groups[2], ".") else ".")
  )
}

# Draw the co-occurrence network with user-controlled label/node sizing.
# Kept separate from cooccurrence_network() so adjusting labels does not re-fit the network.
# Use the S3 generic plot(); NetCoMi registers plot.microNetProps but does not export it.
cooccurrence_network_plot <- function(res, label_size = 1.2, node_size = 1.5,
                                      label_scale = FALSE, show_labels = TRUE,
                                      hub_label_size = NULL) {
  if (is.null(res) || is.null(res$props)) { graphics::plot.new(); graphics::title("Run the analysis to view the network."); return(invisible(NULL)) }
  label_size <- suppressWarnings(as.numeric(label_size)); if (!is.finite(label_size) || label_size <= 0) label_size <- 1.2
  node_size  <- suppressWarnings(as.numeric(node_size));  if (!is.finite(node_size)  || node_size  <= 0) node_size  <- 1.5
  hub_cex    <- if (is.null(hub_label_size) || !is.finite(suppressWarnings(as.numeric(hub_label_size)))) label_size * 1.1 else as.numeric(hub_label_size)
  two_group  <- isTRUE(res$two_group); groups <- res$groups
  # hide labels by shrinking them to ~0 (robust across NetCoMi versions)
  eff_label <- if (isTRUE(show_labels)) label_size else 1e-8
  eff_hub   <- if (isTRUE(show_labels)) hub_cex   else 1e-8

  # Draw with a given node-sizing. The single-network call must NOT pass the two-group
  # params (sameLayout / layoutGroup / title2) - passing them (as FALSE/NULL) makes
  # NetCoMi's plot.microNetProps fail when 'Compare two conditions' = No.
  draw <- function(size_by) {
    if (two_group) {
      plot(res$props, sameLayout = TRUE, layoutGroup = 1,
           nodeColor = "cluster", nodeSize = size_by, labelScale = isTRUE(label_scale),
           cexNodes = node_size, cexLabels = eff_label, cexHubLabels = eff_hub,
           title1 = groups[1], title2 = groups[2])
    } else {
      plot(res$props,
           nodeColor = "cluster", nodeSize = size_by, labelScale = isTRUE(label_scale),
           cexNodes = node_size, cexLabels = eff_label, cexHubLabels = eff_hub,
           title1 = "Co-occurrence network")
    }
  }
  # Eigenvector node-sizing can make plot.microNetProps fail on sparse/disconnected
  # networks; fall back to degree sizing, then a minimal plot, then a readable message.
  tryCatch(draw("eigenvector"), error = function(e1)
    tryCatch(draw("degree"), error = function(e2)
      tryCatch(
        plot(res$props, cexNodes = node_size, cexLabels = eff_label,
             title1 = if (two_group) groups[1] else "Co-occurrence network"),
        error = function(e3) {
          graphics::plot.new()
          graphics::title(paste0("Network plot unavailable: ", conditionMessage(e3),
                                 "\nTry Spearman, fewer taxa, or a lower threshold."))
        })))
}
