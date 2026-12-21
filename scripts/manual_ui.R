# Separate pages keep the manuals usable with the application's flattened result boxes.
md_manual_ui <- function(workflow = c("16s", "wmtp")) {
  workflow <- match.arg(workflow)
  label <- if (workflow == "16s") "16S Metagenome (ampliseq)" else "Whole Metagenome Taxonomic Profiling"
  file <- paste0("manual/", workflow, ".html")
  tabItem(tabName = paste0("manual_", workflow), md_page_header(paste("Manual:", label), "book-open"),
    fluidRow(box(width = 12, title = paste("Manual —", label), status = "primary", solidHeader = TRUE,
      p("Detailed instructions, all parameter choices, supplied example figures and measured run timings. ",
        a(href = file, target = "_blank", rel = "noopener", "Open manual in a new tab"), " for printing or a larger view."),
      tags$iframe(src = file, title = paste("MetaDAVis2 manual", label),
        style = "width:100%;height:calc(100vh - 230px);min-height:650px;border:1px solid #d2d6de;"))))
}

md_about_ui <- function() tabItem(tabName = "about", md_page_header("About us", "circle-info"),
  fluidRow(box(width = 12, title = "About MetaDAVis2", status = "primary", solidHeader = TRUE,
    p(tags$b("MetaDAVis2"), " (Metagenome Data Analysis and Visualization, version 2) is an R Shiny application for downstream analysis of 16S amplicon and whole-metagenome taxonomic profiles."),
    p(tags$b("Workflow:"), " upload QIIME2/ampliseq tables, merged taxprofiler profiles or MEGAN outputs with matching metadata; select a grouping column and taxonomic rank; inspect QC; explore abundance, diversity, ordination, correlations and heatmaps; compare groups and export results."),
    p(tags$b("Outputs:"), " figures in JPG, TIFF, PDF, SVG, BMP, EPS or PS, tables in CSV, annotated R objects and a Bulk Download ZIP with supported figure variants, session information and the run log. JPG is the default; bulk export also offers PNG."),
    p(tags$b("What is new in MetaDAVis2:"), " a dashboard with workflow-specific menus, detailed manuals and nine bundled taxprofiler/database profiles; 16S phylogenetic analysis; ML classification, co-occurrence networks, effect-size and multivariable analysis, community ecology, marker/functional-table analysis, and taxon presence or gene-input pangenome analysis. Methods are available according to their required inputs; functional-table analysis is currently exposed in the 16S workflow."),
    p(tags$b("Developers:"), " Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center."),
    p(tags$b("Previous version (MetaDAVis):"), " Jagadesan S, Guda C (2025). MetaDAVis: An R shiny application for metagenomic data analysis and visualization. PLoS ONE 20(4): e0319949. ",
      a(href = "https://doi.org/10.1371/journal.pone.0319949", target = "_blank", "doi:10.1371/journal.pone.0319949"),
      ". Web app: ", a(href = "https://www.gudalab-rtools.net/MetaDAVis", target = "_blank", "MetaDAVis"),
      "; GitHub: ", a(href = "https://github.com/GudaLab/MetaDAVis", target = "_blank", "GudaLab/MetaDAVis"), "."),
    p(tags$b("Workflow artwork:"), " ", a(href = "manual/MetaDAVis2_workflow.jpg", download = NA, "JPG"), " · ",
      a(href = "manual/MetaDAVis2_workflow.psd", download = NA, "Editable Photoshop layers"), " · ",
      a(href = "manual/MetaDAVis2_workflow.svg", download = NA, "Editable SVG"), " · ",
      a(href = "manual/MetaDAVis2_workflow_editable.zip", download = NA, "Workflow files and fonts ZIP")))))
