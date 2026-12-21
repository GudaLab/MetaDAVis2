# Run explicitly before launching the app. Optional engines install on request.
# Rscript scripts/install_packages.R              (core + ecology tools)
# Rscript scripts/install_packages.R --all        (all analysis engines)
lib <- Sys.getenv("METADAVIS_R_LIB", unset = .libPaths()[1])
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("shiny", "future", "promises", "DT", "shinythemes", "shinyFiles", "shinyjs", "shinyWidgets",
          "shinydashboard", "ggplot2", "ggpubr", "vegan", "ggfortify", "ggplotify",
          "reshape2", "tibble", "scales", "dunn.test", "tidyr", "dplyr", "patchwork",
          "GGally", "plotly", "zip", "filelock", "callr", "processx", "later", "shinycssloaders", "RColorBrewer", "ape", "permute")
bioc <- c("phyloseq", "microbiome", "mia", "TreeSummarizedExperiment", "SummarizedExperiment",
          "S4Vectors", "DirichletMultinomial")
if ("--all" %in% commandArgs(TRUE)) {
  cran <- c(cran, "mikropml", "pROC", "picante", "micropan", "ggpicrust2", "umap", "Rtsne")
  bioc <- c(bioc, "ComplexHeatmap", "qvalue", "scater", "DESeq2", "limma", "edgeR",
            "metagenomeSeq", "bluster", "lefser", "ANCOMBC", "ALDEx2", "microbiomeMarker", "tidytree", "treeio", "ggtree")
}
missing <- function(p) p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing(cran))) install.packages(missing(cran), lib = lib)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (length(missing(bioc))) BiocManager::install(missing(bioc), lib = lib, update = FALSE, ask = FALSE)
if ("--all" %in% commandArgs(TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
  github <- c(maaslin3 = "biobakery/maaslin3", microbiomeutilities = "microsud/microbiomeutilities",
              SpiecEasi = "zdk123/SpiecEasi", NetCoMi = "stefpeschel/NetCoMi")
  for (p in missing(names(github))) remotes::install_github(github[[p]], lib = lib, upgrade = "never")
}
