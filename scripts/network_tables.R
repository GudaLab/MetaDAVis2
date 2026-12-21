# NetCoMi returns named centrality vectors and propdiffs/propdiffs_lcc summaries.
# Keep empty optional results informative rather than crashing or exporting an empty CSV.
md_network_centrality_table <- function(props, groups = NULL, two_group = FALSE) {
  pieces <- lapply(seq_len(if (isTRUE(two_group)) 2L else 1L), function(i) {
    values <- props$centralities
    degree <- values[[paste0("degree", i)]]
    if (!length(degree) || is.null(names(degree))) return(NULL)
    taxa <- names(degree)
    metric <- function(key) {
      x <- values[[paste0(key, i)]]
      if (!length(x)) return(rep(NA_real_, length(taxa)))
      if (!is.null(names(x))) return(as.numeric(x[match(taxa, names(x))]))
      if (length(x) == length(taxa)) as.numeric(x) else rep(NA_real_, length(taxa))
    }
    out <- data.frame(Taxon = taxa, Degree = as.numeric(degree),
      Betweenness = metric("between"), Closeness = metric("close"),
      Eigenvector = metric("eigenv"), stringsAsFactors = FALSE)
    if (isTRUE(two_group)) out$Condition <- if (length(groups) >= i) groups[i] else paste("Group", i)
    out[order(-out$Degree, out$Taxon, na.last = TRUE), , drop = FALSE]
  })
  pieces <- Filter(Negate(is.null), pieces)
  if (!length(pieces)) return(data.frame(Note = "Centrality values are unavailable for this network."))
  out <- do.call(rbind, pieces); rownames(out) <- NULL
  out
}

md_network_comparison_table <- function(summary) {
  pieces <- lapply(c(propdiffs = "Whole network", propdiffs_lcc = "Largest connected component"), function(scope) {
    key <- if (scope == "Whole network") "propdiffs" else "propdiffs_lcc"
    values <- summary[[key]]
    if (is.null(values) || !NROW(values) || !NCOL(values)) return(NULL)
    values <- as.data.frame(values, check.names = FALSE)
    names(values) <- make.unique(trimws(names(values)))
    data.frame(Scope = scope, Metric = rownames(values), values,
      row.names = NULL, check.names = FALSE)
  })
  pieces <- Filter(Negate(is.null), pieces)
  if (!length(pieces)) return(data.frame(Note = "No global comparison metrics were returned. Inspect the network summary."))
  # Different package versions can add columns to one scope only.
  columns <- unique(unlist(lapply(pieces, names), use.names = FALSE))
  pieces <- lapply(pieces, function(x) { for (n in setdiff(columns, names(x))) x[[n]] <- NA; x[, columns, drop = FALSE] })
  out <- do.call(rbind, pieces); rownames(out) <- NULL
  out
}
