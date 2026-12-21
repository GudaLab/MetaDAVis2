# MetaDAVis2

## Introduction

MetaDAVis2, interactive Metagenome Data Analysis and Visualization version 2, is a browser-based R Shiny application for analyzing and visualizing 16S rRNA amplicon and whole-metagenome taxonomic profiling results from kingdom to species level. It extends [MetaDAVis](https://github.com/GudaLab/MetaDAVis) to the output tables of the nf-core/ampliseq and nf-core/taxprofiler pipelines. Quality control, diversity, differential abundance, machine learning, networks, community ecology, marker and functional analysis, and export all happen in one interface, so researchers can run a complete microbiome analysis without writing R code or moving between separate tools.

MetaDAVis2 has two workflows:

1. **16S Metagenome (ampliseq)**: QIIME2 level-7 taxonomy tables (SILVA, Greengenes2 or SBDI-GTDB) or a tab-separated taxa count file, with a sample metadata table. Optional inputs are the ASV table and Newick tree from nf-core/ampliseq (phylogeny) and PICRUSt2 KO, EC or MetaCyc tables (functional prediction).
2. **Whole Metagenome Taxonomic Profiling (WMTP)**: nine nf-core/taxprofiler profile formats (six TAXPASTA tables from Centrifuge, DIAMOND, Kaiju, Kraken2, KrakenUniq and mOTUs, and three native merged profiles from MetaPhlAn, mOTUs and Sylph) and MEGAN tables.

MetaDAVis2 includes:

1. Quality control and filtering
2. Data summary and abundance distribution
3. Diversity analysis: alpha, beta and, for 16S data, phylogenetic diversity (Faith's PD, UniFrac and PERMANOVA)
4. Dimension reduction: PCA-2D, PCA-3D, t-SNE and UMAP
5. Machine-learning classifier with ROC, precision-recall, confusion matrix, cross-validation and feature importance
6. Correlation analysis: taxa-based, sample-based and co-occurrence networks
7. Heatmap
8. Differential abundance for two-group (Wilcoxon rank sum, t-test, metagenomeSeq, DESeq2, Limma-Voom, edgeR, ANCOM-BC2 and ALDEx2) and multi-group (Kruskal-Wallis and ANOVA) comparisons
9. Effect size and multivariable models: LEfSe and MaAsLin3
10. Community ecology: core microbiome, composition and dispersion, SIMPER taxon contributions, community types and, for shotgun data, profiler/database agreement
11. Marker discovery and, for 16S data, functional prediction from PICRUSt2 tables
12. Taxon presence and pangenome analysis
13. Bulk download for all completed outputs, with a Run Log and Session Info for every analysis

Every figure has its own height, width, resolution and font-size settings and can be saved as JPG, TIFF, PDF, SVG, BMP, EPS or PS.

## What's New in MetaDAVis2

![MetaDAVis2 workflow: two input workflows, shared core analyses, new modules and export](www/manual/MetaDAVis2_workflow.jpg)

The flowchart shows the four steps of MetaDAVis2: input, shared core analyses, new modules, and interpretation and export. Everything marked **NEW** is new compared with MetaDAVis:

- **New inputs**: nine nf-core/taxprofiler profile formats for whole-metagenome data; for 16S data, the ASV table and Newick tree from nf-core/ampliseq and PICRUSt2 KO, EC or pathway tables.
- **New modules in both workflows**: ML classifier, co-occurrence network, effect size and multivariable models, community ecology, marker and functional analysis\*, and taxon presence / pangenome.
- **New for 16S data**: 16S phylogeny (Faith's PD, UniFrac PCoA and PERMANOVA).

\* In the whole-metagenome workflow, marker and functional analysis covers marker discovery on profiler taxon counts; functional-table (KO, EC or pathway) analysis is available in the 16S workflow.

## Use MetaDAVis2 Online

MetaDAVis2 is deployed at:

https://www.gudalab-rtools.net/MetaDAVis2

## Local Requirements

Recommended versions:

- R >= 4.6.2
- RStudio (optional)
- Bioconductor release that matches your R version
- Shiny >= 1.14.0

Recommended local build tools (also needed for the packages installed from GitHub):

- Windows: install Rtools for your R version from https://cran.r-project.org/bin/windows/Rtools/
- macOS: install Xcode Command Line Tools with `xcode-select --install`
- Ubuntu/Debian Linux: install development libraries before installing R packages:

```bash
sudo apt-get update
sudo apt-get install -y build-essential gfortran libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libharfbuzz-dev libfribidi-dev
```

- Red Hat/CentOS/Fedora Linux: install development libraries before installing R packages:

```bash
sudo yum install -y gcc gcc-c++ gcc-gfortran make libcurl-devel openssl-devel libxml2-devel fontconfig-devel freetype-devel libpng-devel libtiff-devel libjpeg-turbo-devel harfbuzz-devel fribidi-devel
```

## Install MetaDAVis2 Locally

MetaDAVis2 does not install or update packages when it starts. Install the required R packages first (see the next section).

### Option 1: Run Directly From GitHub

Open R or RStudio and run:

```r
install.packages("shiny", repos = "https://cloud.r-project.org")
library(shiny)
shiny::runGitHub("MetaDAVis2", "GudaLab")
```

### Option 2: Download and Run From a Local Folder

Download or clone the MetaDAVis2 repository:

```bash
git clone https://github.com/GudaLab/MetaDAVis2.git
cd MetaDAVis2
```

Then open R or RStudio in the MetaDAVis2 folder and run:

```r
library(shiny)
runApp(".", launch.browser = TRUE)
```

If you downloaded a ZIP file instead of using Git, unzip it, open R/RStudio in that folder, and run the same `runApp()` command.

## Install All Required R Packages

From the MetaDAVis2 folder, run the installer once:

```bash
Rscript scripts/install_packages.R --all
```

Without `--all`, only the core and community-ecology packages are installed. The analysis engines (for example DESeq2, ANCOM-BC2, ALDEx2, mikropml, NetCoMi and MaAsLin3) need `--all`. To install into a separate library, set the `METADAVIS_R_LIB` environment variable to that folder before running the script.

The same installation can be run in R or RStudio:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "shiny",
  "future",
  "promises",
  "DT",
  "shinythemes",
  "shinyFiles",
  "shinyjs",
  "shinyWidgets",
  "shinydashboard",
  "ggplot2",
  "ggpubr",
  "vegan",
  "ggfortify",
  "ggplotify",
  "reshape2",
  "tibble",
  "scales",
  "dunn.test",
  "tidyr",
  "dplyr",
  "patchwork",
  "GGally",
  "plotly",
  "zip",
  "filelock",
  "callr",
  "processx",
  "later",
  "shinycssloaders",
  "RColorBrewer",
  "ape",
  "permute",
  "mikropml",
  "pROC",
  "picante",
  "micropan",
  "ggpicrust2",
  "umap",
  "Rtsne"
)

missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  install.packages(missing_cran, dependencies = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "phyloseq",
  "microbiome",
  "mia",
  "TreeSummarizedExperiment",
  "SummarizedExperiment",
  "S4Vectors",
  "DirichletMultinomial",
  "ComplexHeatmap",
  "qvalue",
  "scater",
  "DESeq2",
  "limma",
  "edgeR",
  "metagenomeSeq",
  "bluster",
  "lefser",
  "ANCOMBC",
  "ALDEx2",
  "microbiomeMarker",
  "tidytree",
  "treeio",
  "ggtree"
)

missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

github_packages <- c(
  maaslin3 = "biobakery/maaslin3",
  microbiomeutilities = "microsud/microbiomeutilities",
  SpiecEasi = "zdk123/SpiecEasi",
  NetCoMi = "stefpeschel/NetCoMi"
)

for (pkg in names(github_packages)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    remotes::install_github(github_packages[[pkg]], upgrade = "never")
  }
}
```

If a GitHub package fails to install through `remotes::install_github()`, install it with `devtools`:

```r
devtools::install_github("biobakery/maaslin3")
devtools::install_github("microsud/microbiomeutilities")
devtools::install_github("zdk123/SpiecEasi")
devtools::install_github("stefpeschel/NetCoMi")
```

The **Guide** menu inside MetaDAVis2 lists the downstream analysis packages and shows whether each one is installed.

## Tool and Package Summary

| MetaDAVis2 tool | Main R packages used |
| --- | --- |
| Upload and preprocessing | `tidyr`, `dplyr`, `tibble` |
| Group and individual abundance distribution | `ggplot2`, `scales`, `RColorBrewer` |
| Alpha diversity | `vegan`, `ggpubr`, `RColorBrewer` |
| Beta diversity | `phyloseq`, `vegan`, `reshape2`, `ggplot2`, `ggpubr`, `patchwork` |
| Phylogenetic diversity (16S) | `ape`, `picante`, `phyloseq`, `vegan`, `ggplot2`, `ggpubr` |
| PCA-2D | `ggfortify`, `ggplot2`, `RColorBrewer`, `dplyr` |
| PCA-3D | `plotly`, `RColorBrewer` |
| t-SNE and UMAP | `phyloseq`, `mia`, `scater`, `bluster`, `patchwork`, `RColorBrewer`, `dplyr` |
| ML classifier | `mikropml`, `caret`, `pROC`, `ggplot2`, `future` |
| Taxa and sample correlation | `GGally`, `ggpubr`, `ggplot2`, `RColorBrewer`, `dplyr` |
| Co-occurrence network | `NetCoMi`, `SpiecEasi` |
| Heatmap | `ComplexHeatmap`, `circlize`, `scales`, `ggplotify`, `RColorBrewer` |
| Wilcoxon and t-test | `ggplot2`, `tibble`, `qvalue`, `ComplexHeatmap`, `ggplotify`, `RColorBrewer`, `dplyr` |
| metagenomeSeq | `metagenomeSeq`, `ggplot2`, `tibble`, `ComplexHeatmap`, `ggplotify`, `dplyr` |
| DESeq2 | `DESeq2`, `ggplot2`, `tibble`, `qvalue`, `ComplexHeatmap`, `ggplotify`, `dplyr` |
| Limma-Voom and edgeR | `limma`, `edgeR`, `ggplot2`, `tibble`, `ComplexHeatmap`, `ggplotify`, `circlize`, `dplyr` |
| ANCOM-BC2 | `ANCOMBC`, `TreeSummarizedExperiment`, `ggplot2`, `ComplexHeatmap`, `ggplotify` |
| ALDEx2 | `ALDEx2`, `ggplot2`, `ComplexHeatmap`, `ggplotify` |
| Kruskal-Wallis and ANOVA | `ggplot2`, `tibble`, `qvalue`, `dunn.test`, `ComplexHeatmap`, `ggplotify`, `RColorBrewer` |
| LEfSe | `phyloseq`, `lefser`, `mia`, `tibble`, `ggplot2`, `RColorBrewer`, `dplyr` |
| MaAsLin3 | `maaslin3`, `tibble`, `dplyr` |
| Community ecology | `mia`, `vegan`, `permute`, `DirichletMultinomial`, `TreeSummarizedExperiment`, `ggplot2` |
| Marker discovery | `microbiomeMarker`, `phyloseq`, `callr`, `ggplot2` |
| Functional prediction (16S) | `ggpicrust2`, `ggplot2`, `tibble` |
| Taxon presence / Pangenome | `vegan`, `micropan`, `ggplot2` |
| Bulk download | `zip`, `filelock`, `TreeSummarizedExperiment`, base R |
| Background analyses | `future`, `promises`, `callr`, `processx` |
| User interface | `shiny`, `DT`, `shinythemes`, `shinyFiles`, `shinyjs`, `shinyWidgets`, `shinydashboard`, `shinycssloaders` |

## Usage

Open the **Manual** menu inside the MetaDAVis2 application for the step-by-step tutorials of the **16S Metagenome (ampliseq)** and **Whole metagenome taxonomic profiling** workflows, and the **Guide** menu for input formats and method notes.

Quick start:

1. Choose the **Analysis type**: 16S Metagenome (ampliseq) or Whole Metagenome Taxonomic Profiling.
2. Load data:
   - 16S: open **Upload files** and set **Select Input format** to **16S Greengenes example - GSE113690 (no upload)**, or upload your own QIIME2 table or taxa count file with its metadata.
   - Whole metagenome: open **Load taxprofiler / MEGAN results**, choose the bundled GSE113540 example or upload a profile with its metadata, and click **Load profile**.
3. Check **Quality control**, then open any analysis menu and click **Submit**.
4. Download single figures and tables from each menu, or everything at once with **Bulk Download**. The **Run Log** and **Session Info** record each analysis so that it can be repeated.

Example data are included in:

```text
www/example_data
```

- `16S_ampliseq/`: Greengenes2, SILVA and SBDI-GTDB level-7 tables, ASV tables, trees and PICRUSt2 tables for GSE113690 (16S rRNA, 286 samples: 143 ASD and 143 control), processed with nf-core/ampliseq 2.18.0
- `taxprofiler/GSE113540/`: the nine nf-core/taxprofiler 2.0.1 profiles, metadata and taxonomy map for GSE113540 (shotgun, 60 samples)
- MetaDAVis example files: QIIME2 (SILVA and Greengenes), taxa count and MEGAN tables

## Tested Platforms

MetaDAVis2 has been tested on:

- Windows: 11 (R 4.6.1), Ubuntu 24.04.5

## Citation

If you use MetaDAVis2, please cite:

Jagadesan S, Guda C (2025) MetaDAVis: An R shiny application for metagenomic data analysis and visualization. PLoS ONE 20(4): e0319949. https://doi.org/10.1371/journal.pone.0319949

A protocol chapter describing MetaDAVis2 is in preparation; its citation will be added here.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
