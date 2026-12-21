## --- User library path ---
## Passed to background (future) workers so they load packages from the same
## library as the main session. Uses the current .libPaths() first entry (the
## user library where packages are installed) rather than a hardcoded path, so
## the app stays portable across machines and R versions.
user_lib_path <- .libPaths()[1]

# Install dependencies explicitly with Rscript scripts/install_packages.R.
# Starting a Shiny session never downloads or updates packages.
source("scripts/package_registry.R")
md_core_packages <- c("shiny", "future", "promises", "DT", "shinythemes", "shinyFiles",
  "shinyjs", "shinyWidgets", "shinydashboard", "ggplot2", "vegan", "dplyr", "tidyr", "plotly",
  "shinycssloaders", "filelock", "RColorBrewer", "zip", "callr", "processx", "later")
missing_core <- md_core_packages[!vapply(md_core_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_core)) stop("Missing required packages: ", paste(missing_core, collapse = ", "),
  ". Run Rscript scripts/install_packages.R before starting MetaDAVis2.")
md_legacy_packages <- c("shiny", "future", "promises", "DT", "shinythemes", "shinyFiles", "shinyjs", "shinydashboard", "ggplot2", "ggpubr", "vegan", "ggfortify", "ggplotify", "reshape2", "tibble", "scales", "dunn.test", "tidyr", "dplyr", "patchwork", "GGally", "plotly", "zip", "filelock", "callr", "shinycssloaders", "RColorBrewer", "phyloseq", "microbiome", "ComplexHeatmap", "qvalue", "scater", "DESeq2", "limma", "edgeR", "metagenomeSeq", "bluster", "mia", "microbiomeutilities", "maaslin3", "lefser", "mikropml", "pROC", "ape", "picante", "micropan", "ggpicrust2", "TreeSummarizedExperiment", "SummarizedExperiment", "S4Vectors", "ANCOMBC", "ALDEx2", "microbiomeMarker", "tidytree", "treeio", "ggtree")
for (package in md_legacy_packages) {
  if (requireNamespace(package, quietly = TRUE)) suppressPackageStartupMessages(library(package, character.only = TRUE))
}
source("scripts/taxprofiler_input.R")
source("scripts/microbiome_ecology.R")
source("scripts/taxprofiler_comparisons.R")
source("scripts/run_console_log.R")
source("scripts/bg_jobs.R")

source("scripts/data_input.R")
source("scripts/qc_filter.R")
source("scripts/differential_plot_helpers.R")
source("scripts/plot_export_views.R")
source("scripts/label_size.R")
source("scripts/phylotree.R")
source("scripts/cooccurrence_network.R")
source("scripts/pangenome.R")

## Shared image-format choices - one constant reused by every "Output image format"
## selector so all tabs offer the same 7 formats.
image_format_choices <- list(
  "JPG"  = ".jpg",
  "TIFF" = ".tiff",
  "PDF"  = ".pdf",
  "SVG"  = ".svg",
  "BMP"  = ".bmp",
  "EPS"  = ".eps",
  "PS"   = ".ps"
)

## Future backend for engines that use futures. The private analysis worker
## sets METADAVIS_WORKERS=1 to avoid nested worker pools.
library(future)
library(promises)
md_workers <- suppressWarnings(as.integer(Sys.getenv("METADAVIS_WORKERS", "2")))
if (!is.finite(md_workers) || md_workers < 1) md_workers <- 1L
if (md_workers == 1L) future::plan(future::sequential) else tryCatch(
  future::plan(future::multisession, workers = md_workers),
  error = function(e) { message("Background workers unavailable; using the main R session: ", conditionMessage(e)); future::plan(future::sequential) })
options(shiny.maxRequestSize=2000*1024^2)
options(future.globals.maxSize= 925289600000)
#views
count_file <- "view_counter.rds"
lock_file  <- "view_counter.lock"
if (!file.exists(count_file)) saveRDS(0L, count_file)

read_count <- function() {
  readRDS(count_file)
}
increment_count <- function() {
  lock <- lock(lock_file, timeout = 5000)   # wait up to 5s for the lock
  on.exit(unlock(lock), add = TRUE)
  n <- readRDS(count_file)
  n <- n + 1L
  saveRDS(n, count_file)
  n
}
