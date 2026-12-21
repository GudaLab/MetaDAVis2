md_package_catalog <- data.frame(
  Package = c("mia", "vegan", "DirichletMultinomial", "TreeSummarizedExperiment", "ANCOMBC", "ALDEx2", "maaslin3", "NetCoMi", "mikropml"),
  Analysis = c("Core microbiome and prevalence", "Compositional PCoA, PERMANOVA, dispersion, SIMPER and cross-profiler Mantel/PROTEST", "Count-based community typing", "Portable annotated assay export", "Bias-corrected count differential abundance", "Count compositional differential abundance", "Multivariable abundance and prevalence associations", "Co-occurrence networks", "Cross-validated classification"),
  Source = c("https://microbiome.github.io/mia/reference/getPrevalence.html", "https://vegandevs.github.io/vegan/reference/adonis.html", "https://bioconductor.org/packages/DirichletMultinomial", "https://bioconductor.org/packages/TreeSummarizedExperiment", "https://bioconductor.org/packages/ANCOMBC", "https://bioconductor.org/packages/ALDEx2", "https://github.com/biobakery/maaslin3", "https://github.com/stefpeschel/NetCoMi", "https://cran.r-project.org/package=mikropml"),
  stringsAsFactors = FALSE)
md_package_catalog <- rbind(md_package_catalog, data.frame(Package = "micropan",
  Analysis = "Optional Heaps-law model for uploaded gene-cluster matrices; taxon presence/accumulation uses vegan",
  Source = "https://search.r-project.org/CRAN/refmans/micropan/html/heaps.html"))

md_package_status <- function() {
  out <- md_package_catalog
  out$Installed <- vapply(out$Package, requireNamespace, logical(1), quietly = TRUE)
  out$Version <- vapply(out$Package, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "Not installed", character(1))
  out
}
