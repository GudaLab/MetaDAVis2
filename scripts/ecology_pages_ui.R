md_ecology_parameters <- function(method) switch(method,
  core = tagList(
    numericInput("core_detection", "Detection above relative abundance (%)", 0.1, min = 0, max = 100, step = 0.01),
    numericInput("core_prevalence", "Core prevalence at least (%)", 80, min = 0, max = 100),
    numericInput("core_top", "Taxa displayed", 30, min = 2, max = 200),
    selectInput("core_rank_by", "Rank displayed taxa by", c("Mean abundance" = "abundance", "Prevalence" = "prevalence")),
    checkboxInput("core_only", "Display only taxa core across all samples", FALSE)),
  ordination = tagList(
    selectInput("ecology_distance", "Distance", c("Aitchison (CLR)" = "aitchison", "Bray-Curtis" = "bray", "Jaccard (presence/absence)" = "jaccard")),
    numericInput("ecology_pseudocount", "CLR pseudocount on proportions", 1e-5, min = 1e-10, max = 1, step = 1e-5),
    numericInput("ecology_permutations", "Permutations", 999, min = 99, max = 9999),
    selectInput("ecology_covariates", "PERMANOVA covariates", choices = character(), multiple = TRUE),
    selectInput("ecology_strata", "Restrict permutations within", choices = c("None" = "")),
    selectInput("ecology_test_by", "PERMANOVA term tests", c("Marginal" = "margin", "Sequential (model order)" = "terms")),
    selectInput("ecology_center", "Dispersion center", c("Spatial median" = "median", "Centroid" = "centroid")),
    numericInput("ecology_seed", "Random seed", 2026, min = 1),
    checkboxInput("ecology_labels", "Label sample IDs", FALSE),
    checkboxInput("ecology_ellipses", "Show 95% group ellipses (at least four samples)", FALSE)),
  simper = tagList(
    selectInput("simper_group1", "Condition 1", choices = character()),
    selectInput("simper_group2", "Condition 2", choices = character()),
    numericInput("simper_permutations", "SIMPER permutations", 999, min = 99, max = 9999),
    selectInput("simper_strata", "Restrict permutations within", choices = c("None" = "")),
    numericInput("simper_top", "Maximum taxa displayed", 20, min = 1, max = 200),
    numericInput("simper_cumulative", "Display contributors up to cumulative (%)", 100, min = 1, max = 100),
    numericInput("simper_seed", "Random seed", 2026, min = 1),
    helpText("Contributions describe Bray-Curtis dissimilarity. Inspect permutation p-values and FDR separately from contribution size.")),
  compare = tagList(
    selectInput("compare_reference", "Reference profiler / database", choices = character()),
    selectInput("compare_distance", "Comparison distance", c("Bray-Curtis" = "bray", "Jaccard presence/absence" = "jaccard")),
    selectInput("compare_correlation", "Mantel correlation", c("Spearman" = "spearman", "Pearson" = "pearson", "Kendall" = "kendall")),
    numericInput("compare_axes", "PCoA axes used by PROTEST", 2, min = 2, max = 10),
    numericInput("compare_permutations", "Permutations", 999, min = 99, max = 9999),
    numericInput("compare_seed", "Random seed", 2026, min = 1),
    checkboxInput("compare_labels", "Label sample IDs", FALSE),
    helpText("Matches samples at the active rank. Active QC applies to the active profile; the reference is imported without those filters. Agreement is not accuracy.")),
  dmm = tagList(
    numericInput("dmm_k", "Maximum community types", 4, min = 1, max = 6),
    numericInput("dmm_top", "Most abundant taxa used", 100, min = 2, max = 500),
    selectInput("dmm_criterion", "Model selection", c("Laplace" = "Laplace", "BIC" = "BIC")),
    numericInput("dmm_confidence", "Assignment confidence threshold", 0.8, min = 0, max = 1, step = 0.05),
    numericInput("dmm_seed", "Random seed", 2026, min = 1),
    helpText("Fits K = 1 through the maximum on sequencing counts. The confidence threshold flags uncertain assignments without changing the model.")))

md_ecology_page_ui <- function(method) {
  prefix <- paste0("ecology_", method)
  tabItem(tabName = prefix, md_page_header(md_ecology_labels[[method]], "seedling"),
    sidebarLayout(sidebarPanel(
      h3(md_ecology_labels[[method]]), md_ecology_parameters(method),
      selectInput(paste0(prefix, "_image"), "Output image format", choices = image_format_choices, selected = ".jpg"),
      actionButton(paste0("action_ecology_", method), "Submit")),
    mainPanel(
      box(width = 12, title = "Active data and QC", status = "primary", solidHeader = TRUE, collapsible = TRUE,
        textOutput(paste0(prefix, "_data_status"))),
      box(width = 12, title = "Analysis summary", status = "primary", solidHeader = TRUE, collapsible = TRUE,
        verbatimTextOutput(paste0(prefix, "_summary"))),
      uiOutput(paste0(prefix, "_figures")), uiOutput(paste0(prefix, "_tables")),
      if (method == "core") box(width = 12, title = "Annotated data object", status = "primary", solidHeader = TRUE, collapsible = TRUE,
        downloadButton("download_tse", "Download annotated R object")))))
}
