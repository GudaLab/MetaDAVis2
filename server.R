# global.R is loaded once by Shiny before ui.R and server.R.
#library("R.utils")
#options(warn=-1)
server <- function(input, output, session) {
  run_console <- metadavis_console_start(session)
  analysis_artifact_dir <- tempfile("MetaDAVis2_analysis_")
  dir.create(analysis_artifact_dir)
  session$onSessionEnded(function() unlink(analysis_artifact_dir, recursive = TRUE))
  source <- function(file, local = FALSE, ...) metadavis_source(file, local = local, ...)
  downloadHandler <- function(filename, content, ...) shiny::downloadHandler(filename = filename,
    content = function(file) {
      metadavis_console_event(paste("[Download]", if (is.function(filename)) filename() else filename), logger = run_console)
      metadavis_capture(content(file), logger = run_console)
    }, ...)

  #Timeout
  observeEvent(input$timeOut, { 
    print(paste0("Session (", session$token, ") timed out at: ", Sys.time()))
    showModal(modalDialog(
      title = "Timeout",
      paste("Session timeout due to", input$timeOut, "inactivity -", Sys.time()),
      footer = NULL
    ))
    session$close()
  })
  
  points <- eventReactive(input$recalc, {
    cbind(rnorm(40) * 2 + 13, rnorm(40) + 48)
  }, ignoreNULL = FALSE)
  

    # Increment exactly once when the session first renders
  session$onFlushed(function() {
    current <- increment_count()
    output$view_count <- renderText(format(current, big.mark = ","))
  }, once = TRUE)

  default_if_missing <- function(x, y) {
    if (is.null(x) || length(x) == 0) {
      return(y)
    }

    if (is.character(x) && length(x) == 1 && !nzchar(x)) {
      return(y)
    }

    x
  }

  format_timestamp <- function(x) {
    format(x, "%Y-%m-%d %I:%M:%S %p")
  }

  format_scope <- function(menu, tab) {
    menu <- default_if_missing(menu, "")
    tab <- default_if_missing(tab, "")

    if (!nzchar(menu)) {
      return(tab)
    }

    if (!nzchar(tab) || identical(menu, tab)) {
      return(menu)
    }

    paste(menu, tab, sep = " > ")
  }

  status_class <- function(status) {
    tolower(gsub("[^a-z0-9]+", "-", status))
  }

  extract_ui_input_labels <- function(path = "ui.R") {
    if (!file.exists(path)) {
      return(character(0))
    }

    lines <- readLines(path, warn = FALSE)
    labels <- list()
    input_pattern <- "(?:selectInput|numericInput|radioButtons|sliderInput|checkboxInput|checkboxGroupInput|dateInput|fileInput|textInput)"
    patterns <- c(
      paste0(".*", input_pattern, "\\(\"([^\"]+)\"\\s*,\\s*label\\s*=\\s*h[1-6]\\(\"([^\"]+)\".*"),
      paste0(".*", input_pattern, "\\(\"([^\"]+)\"\\s*,\\s*label\\s*=\\s*\"([^\"]+)\".*"),
      paste0(".*", input_pattern, "\\(\"([^\"]+)\"\\s*,\\s*h[1-6]\\(\"([^\"]+)\".*"),
      paste0(".*", input_pattern, "\\(\"([^\"]+)\"\\s*,\\s*\"([^\"]+)\".*")
    )

    for (line in lines) {
      for (pattern in patterns) {
        match <- regmatches(line, regexec(pattern, line, perl = TRUE))[[1]]

        if (length(match) == 3) {
          labels[[match[2]]] <- trimws(match[3])
          break
        }
      }
    }

    unlist(labels, use.names = TRUE)
  }

  ui_input_labels <- c(extract_ui_input_labels("ui.R"), extract_ui_input_labels("scripts/metadavis2_ui.R"),
    extract_ui_input_labels("scripts/ecology_pages_ui.R"))

  format_input_value <- function(value) {
    if (is.null(value) || length(value) == 0) {
      return("Not selected")
    }

    if (is.data.frame(value) && "name" %in% names(value)) {
      value <- value$name
    } else if (is.list(value) && !is.data.frame(value)) {
      value <- unlist(value, use.names = FALSE)
    }

    if (is.null(value) || length(value) == 0) {
      return("Not selected")
    }

    value <- value[!is.na(value)]

    if (!length(value)) {
      return("Not selected")
    }

    paste(as.character(value), collapse = ", ")
  }

  format_input_label <- function(input_id) {
    default_if_missing(
      if (input_id %in% names(ui_input_labels)) ui_input_labels[[input_id]] else NULL,
      tools::toTitleCase(gsub("_", " ", input_id))
    )
  }

  collect_parameters <- function(param_ids = character(0)) {
    if (!length(param_ids)) {
      return(character(0))
    }

    # Hidden example controls can retain stale values after switching to upload.
    # Record only the source-specific fields that are actually used by import.
    if ("tp_source" %in% param_ids) {
      if (identical(isolate(input$tp_source), "upload")) {
        param_ids <- setdiff(param_ids, "tp_profile")
        spec <- tryCatch(tp_upload_spec(isolate(input$tp_format),
          abundance_type = isolate(input$tp_abundance)), error = function(e) NULL)
        if (!is.null(spec) && !isTRUE(isolate(input$tp_format) %in% c("taxpasta", "mpa", "motus", "wide", "megan")))
          param_ids <- setdiff(param_ids, "tp_abundance")
      } else {
        param_ids <- setdiff(param_ids, c("tp_file", "tp_format", "tp_abundance", "tp_taxonomy", "tp_meta"))
      }
    }
    if ("ml_importance" %in% param_ids && !identical(isolate(input$ml_importance), "permutation"))
      param_ids <- setdiff(param_ids, c("ml_importance_top_n", "ml_importance_permutations"))

    vapply(
      param_ids,
      function(input_id) {
        paste0(
          format_input_label(input_id),
          ": ",
          format_input_value(isolate(input[[input_id]]))
        )
      },
      character(1)
    )
  }

  build_run_card <- function(entry) {
    params_text <- if (length(entry$parameters)) {
      paste(entry$parameters, collapse = "\n")
    } else {
      "No parameters recorded."
    }

    div(
      class = paste("run-log-card", status_class(entry$status)),
      div(class = "run-log-title", format_scope(entry$menu, entry$tab)),
      div(
        class = "run-log-meta",
        paste(
          c(
            format_timestamp(entry$timestamp),
            if (!is.na(entry$run_id)) paste0("Run #", sprintf("%03d", entry$run_id)),
            paste("Status:", entry$status)
          ),
          collapse = " | "
        )
      ),
      div(
        class = "run-log-message",
        span(class = paste("run-status-badge", status_class(entry$status)), entry$status),
        span(entry$message)
      ),
      tags$pre(class = "run-log-params", params_text)
    )
  }

  run_history <- reactiveVal(list())
  run_state <- reactiveValues(
    counter = 0L,
    current_status = "Idle",
    current_menu = "",
    current_tab = "No active analysis",
    current_message = "Load data or submit an analysis to see progress here.",
    current_parameters = character(0),
    started_at = "", finished_at = "",
    current_timestamp = Sys.time()
  )
  action_run_cache <- reactiveValues()
  completed_actions <- reactiveVal(character(0))
  data_revision <- reactiveVal(0L)
  result_revision <- reactiveValues()
  ecology_archive <- reactiveVal(list())
  invalidate_analysis_results <- function(keep_input = TRUE) {
    data_revision(isolate(data_revision()) + 1L)
    ready <- if (keep_input) intersect(isolate(completed_actions()), if (identical(isolate(input$analysis_mode), "taxprofiler")) "tp_action" else "action_level") else character()
    completed_actions(ready)
    ecology_archive(list())
  }
  observeEvent(list(input$analysis_mode, input$use_filtered_data, input$qc_min_prevalence,
                    input$qc_min_count, input$qc_min_libsize), {
    invalidate_analysis_results()
  }, ignoreInit = TRUE, priority = 20)

  # Live console: worker output is relayed to the per-session log while it runs.
  console_log_path <- run_console$path
  if (!file.exists(console_log_path)) file.create(console_log_path)
  console_buffer <- reactiveVal(character(0))   # kept for compatibility
  write_console_file <- function(lines) {
    lines <- as.character(lines); lines <- lines[nzchar(lines)]
    if (length(lines)) metadavis_console_write(lines, type = "message", logger = run_console, flush = TRUE)
  }
  append_console <- function(tab, lines) {
    lines <- as.character(lines)
    lines <- lines[nzchar(lines)]
    if (!length(lines)) return(invisible(NULL))
    entry <- c(paste0("[", format(Sys.time(), "%H:%M:%S"), " | ", tab, "]"), lines)
    metadavis_console_write(entry, type = "event", logger = run_console, flush = TRUE)
    # Echo to the R console (stderr) too, so messages appear in BOTH the Live console
    # tab and the R/terminal session running the app.
    try(cat(paste0(entry, collapse = "\n"), "\n", file = stderr()), silent = TRUE)
    buf <- c(isolate(console_buffer()), entry, "")
    if (length(buf) > 500) buf <- utils::tail(buf, 500)
    console_buffer(buf)
  }

  set_current_run_state <- function(status, menu = "", tab = "", message = "", parameters = character(0)) {
    if (identical(status, "Loading")) {
      run_state$started_at <- format_timestamp(Sys.time())
      run_state$finished_at <- ""
    }
    if (status %in% c("Completed successfully", "Failed", "Cancelled")) run_state$finished_at <- format_timestamp(Sys.time())
    run_state$current_status <- status
    run_state$current_menu <- default_if_missing(menu, "")
    run_state$current_tab <- default_if_missing(tab, "No active analysis")
    run_state$current_message <- default_if_missing(message, "")
    run_state$current_parameters <- default_if_missing(parameters, character(0))
    run_state$current_timestamp <- Sys.time()
  }

  append_run_log <- function(status, menu, tab, message, parameters = character(0), run_id = NA_integer_) {
    entry <- list(
      run_id = run_id,
      timestamp = Sys.time(),
      status = status,
      menu = menu,
      tab = tab,
      message = message,
      parameters = parameters
    )

    run_history(c(list(entry), run_history()))
    invisible(entry)
  }

  mark_action_completed <- function(action_id) {
    completed_actions(unique(c(isolate(completed_actions()), action_id)))
  }

  mark_action_incomplete <- function(action_id) {
    completed_actions(setdiff(isolate(completed_actions()), action_id))
  }

  tracked_actions <- list(
    action_level = list(
      menu = "Upload files",
      tab = "Upload files",
      task = "Data upload and preprocessing",
      params = c("select_file_type", "file1", "file1_split", "metadata", "metadata_split", "metadata_group_column", "select_RA_type"),
      loading_detail = "Validating the uploaded inputs",
      running_detail = "Loading and preparing the selected data"
    ),
    action_qc = list(
      menu = "Quality control",
      tab = "Quality control",
      task = "Quality-control filtering",
      params = c("qc_min_prevalence", "qc_min_count", "qc_min_libsize", "use_filtered_data")
    ),
    action_m1_bar_plot_group = list(
      menu = "Distribution",
      tab = "Group",
      task = "Group abundance distribution",
      params = c("input_RA_bar_plot_group", "select_plot_type_group", "color_palette_group", "top_n_bar_plot_group", "select_image_type_group")
    ),
    action_m1_bar_plot_individual = list(
      menu = "Distribution",
      tab = "Individual",
      task = "Sample abundance distribution",
      params = c("input_RA_bar_plot_individual", "select_plot_type_individual", "color_palette_individual", "top_n_bar_plot_individual", "select_image_type_individual")
    ),
    action_alpha_diversity = list(
      menu = "Diversity",
      tab = "Alpha",
      task = "Alpha diversity analysis",
      params = c("input_RA_Alpha", "select_alpha", "select_alpha_pvalue", "select_plot", "select_alpha_color_palette", "select_image_type_alpha")
    ),
    action_beta_diversity = list(
      menu = "Diversity",
      tab = "Beta",
      task = "Beta diversity analysis",
      params = c("input_RA_Beta", "select_beta", "adonis_permutations", "adonis_dissimilarities", "select_beta_boxplot_pvalue", "select_beta_pvalue", "select_method", "select_beta_color_palette", "select_image_type_beta")
    ),
    action_phylo = list(
      menu = "Diversity",
      tab = "Phylogenetic",
      task = "Phylogenetic diversity analysis",
      params = c("input_phylo_asv", "input_phylo_tree", "phylo_unifrac", "phylo_permutations", "phylo_color_palette", "select_image_type_phylo")
    ),
    action_pca = list(
      menu = "Dimension reduction",
      tab = "PCA-2D",
      task = "PCA-2D analysis",
      params = c("input_RA_pca", "select_pca_label", "select_pca_label_size", "select_pca_frame", "select_pca_color_palette", "select_image_type_pca")
    ),
    action_pca3d = list(
      menu = "Dimension reduction",
      tab = "PCA-3D",
      task = "PCA-3D analysis",
      params = c("input_RA_pca3d", "select_pca3d_color_palette")
    ),
    action_tsne = list(
      menu = "Dimension reduction",
      tab = "t-SNE",
      task = "t-SNE analysis",
      params = c("input_tsne", "select_tsne_method", "select_tsne_dimension", "select_tsne_color_palette", "select_image_type_tsne")
    ),
    action_umap = list(
      menu = "Dimension reduction",
      tab = "UMAP",
      task = "UMAP analysis",
      params = c("input_umap", "select_umap_method", "select_umap_kvalue", "select_umap_color_palette", "select_image_type_umap")
    ),
    action_taxa_condition_based_correlation = list(
      menu = "Correlation",
      tab = "Taxa-based",
      task = "Taxa-condition correlation analysis",
      params = c("input_taxa_condition_based_correlation", "input_taxa_condition_based_correlation2", "select_taxa_condition_based_correlation_method", "select_taxa_condition_based_correlation_label_size", "select_taxa_condition_geom_shape", "taxa_condition_correlation_taxa_scope", "taxa_condition_correlation_top_n", "select_image_taxa_condition_based_correlation")
    ),
    action_samples_based_correlation = list(
      menu = "Correlation",
      tab = "Sample-based",
      task = "Sample correlation analysis",
      params = c("input_samples_based_correlation", "input_samples_based_correlation2", "select_samples_based_correlation_method", "select_samples_based_correlation_label_size", "select_sample_geom_shape", "select_image_type_samples_based_correlation")
    ),
    action_heatmap = list(
      menu = "Heatmap",
      tab = "Heatmap",
      task = "Heatmap analysis",
      params = c("input_heatmap", "heatmap_taxa_scope", "heatmap_top_n", "heatmap_clustering_method_rows", "heatmap_clustering_method_columns", "heatmap_normalization", "heatmap_color_palette", "heatmap_row_names", "heatmap_row_names_size", "heatmap_column_names", "heatmap_column_names_size", "heatmap_row_dend", "heatmap_column_dend", "select_image_type_heatmap")
    ),
    action_wilcoxtest = list(
      menu = "Differential analysis",
      tab = "Wilcoxon Rank Sum test",
      task = "Wilcoxon Rank Sum test",
      params = c("input_wilcoxtest", "group1_wilcoxtest", "group2_wilcoxtest", "select_wilcoxtest_pvalue", "wilcoxtest_pvalue", "wilcox_color_palette", "select_wilcoxtest_plot", "wilcoxtest_plot_taxa_mode", "wilcoxtest_plot_top_n", "show_wilcoxtest_plot_labels", "select_image_type_wilcoxtest")
    ),
    action_ttest = list(
      menu = "Differential analysis",
      tab = "t-test",
      task = "t-test",
      params = c("input_ttest", "group1_ttest", "group2_ttest", "select_ttest_pvalue", "ttest_pvalue", "ttest_color_palette", "select_ttest_plot", "ttest_plot_taxa_mode", "ttest_plot_top_n", "show_ttest_plot_labels", "select_image_type_ttest")
    ),
    action_metagenomeseq = list(
      menu = "Differential analysis",
      tab = "metagenomeSeq",
      task = "metagenomeSeq analysis",
      params = c("input_RA_metagenomeseq", "group1_metagenomeseq", "group2_metagenomeseq", "select_metagenomeseq_pvalue", "metagenomeseq_pvalue", "metagenomeseq_color_palette", "select_metagenomeseq_plot", "metagenomeseq_plot_taxa_mode", "metagenomeseq_plot_top_n", "show_metagenomeseq_plot_labels", "select_image_type_metagenomeseq")
    ),
    action_deseq2 = list(
      menu = "Differential analysis",
      tab = "DESeq2",
      task = "DESeq2 analysis",
      params = c("input_RA_deseq2", "group1_deseq2", "group2_deseq2", "select_deseq2_pvalue", "deseq2_pvalue", "deseq2_color_palette", "select_deseq2_plot", "deseq2_plot_taxa_mode", "deseq2_plot_top_n", "show_deseq2_plot_labels", "select_image_type_deseq2")
    ),
    action_LEfSe = list(
      menu = "Effect size & multivariable",
      tab = "LEfSe",
      task = "LEfSe analysis",
      params = c("input_RA_LEfSe", "group1_LEfSe", "group2_LEfSe", "select_LEfSe_method", "select_LEfSe_pvalue", "select_LEfSe_threshold", "select_LEfSe_color_palette", "select_image_type_LEfSe")
    ),
    action_MaAsLin3 = list(
      menu = "Effect size & multivariable",
      tab = "MaAsLin3",
      task = "MaAsLin3 analysis",
      params = c("input_RA_MaAsLin3", "group1_MaAsLin3", "group2_MaAsLin3", "select_MaAsLin3_normalization", "select_MaAsLin3_transformation", "select_MaAsLin3_correction", "select_MaAsLin3_pvalue")
    ),
    action_limma = list(
      menu = "Differential analysis",
      tab = "Limma-Voom",
      task = "Limma-Voom analysis",
      params = c("input_RA_limma", "group1_limma", "group2_limma", "select_limma_pvalue", "limma_pvalue", "limma_color_palette", "select_limma_plot", "limma_plot_taxa_mode", "limma_plot_top_n", "show_limma_plot_labels", "select_image_type_limma")
    ),
    action_edger = list(
      menu = "Differential analysis",
      tab = "edgeR",
      task = "edgeR analysis",
      params = c("input_RA_edger", "group1_edger", "group2_edger", "select_edger_pvalue", "edger_pvalue", "edger_color_palette", "select_edger_plot", "edger_plot_taxa_mode", "edger_plot_top_n", "show_edger_plot_labels", "select_image_type_edger")
    ),
    action_kruskal_wallis_test = list(
      menu = "Differential analysis",
      tab = "Kruskal-Wallis test",
      task = "Kruskal-Wallis test",
      params = c("input_kruskal_wallis_test", "select_kruskal_wallis_test_pvalue", "kruskal_wallis_test_pvalue", "kruskal_wallis_test_ad_hoc", "kruskal_wallis_test_color_palette", "kruskal_wallis_test_plot", "kruskal_wallis_test_plot_taxa_mode", "kruskal_wallis_test_plot_top_n", "show_kruskal_wallis_test_plot_labels", "select_image_type_kruskal_wallis_test")
    ),
    action_anova = list(
      menu = "Differential analysis",
      tab = "ANOVA",
      task = "ANOVA",
      params = c("input_anova", "select_anova_pvalue", "anova_pvalue", "anova_ad_hoc", "anova_color_palette", "anova_plot", "anova_plot_taxa_mode", "anova_plot_top_n", "show_anova_plot_labels", "select_image_type_anova")
    ),
    action_cooccurrence_network = list(
      menu = "Correlation",
      tab = "Co-occurrence network",
      task = "Co-occurrence network analysis",
      params = c("input_RA_network", "network_measure", "network_n_taxa", "network_thresh", "network_compare", "select_image_type_network")
    ),
    action_ancombc2 = list(
      menu = "Differential analysis",
      tab = "ANCOM-BC2",
      task = "ANCOM-BC2 analysis",
      params = c("input_RA_ancombc2", "group1_ancombc2", "group2_ancombc2", "select_ancombc2_pvalue", "ancombc2_pvalue", "ancombc2_prevalence", "ancombc2_color_palette", "select_ancombc2_plot", "ancombc2_plot_taxa_mode", "ancombc2_plot_top_n", "show_ancombc2_plot_labels", "select_image_type_ancombc2")
    ),
    action_aldex2 = list(
      menu = "Differential analysis",
      tab = "ALDEx2",
      task = "ALDEx2 analysis",
      params = c("input_RA_aldex2", "group1_aldex2", "group2_aldex2", "select_aldex2_pvalue", "aldex2_pvalue", "aldex2_mc_samples", "aldex2_color_palette", "select_aldex2_plot", "aldex2_plot_taxa_mode", "aldex2_plot_top_n", "show_aldex2_plot_labels", "select_image_type_aldex2")
    ),
    action_diff = list(
      menu = "Differential analysis",
      tab = "Differential analysis",
      task = "Differential analysis",
      params = c("diff_type", "diff_method", "group1_diff", "group2_diff", "diff_pvalue", "diff_alpha", "diff_plot", "diff_taxa_mode", "diff_top_n", "diff_labels", "diff_adhoc", "diff_ancombc2_prev", "diff_aldex2_mc", "diff_color", "select_image_type_diff")
    ),
    action_microbiome_marker = list(
      menu = "Marker & Functional",
      tab = "Marker discovery",
      task = "Marker discovery analysis",
      params = c("input_RA_marker", "marker_method", "marker_lda", "marker_pvalue", "marker_taxa_mode", "marker_top_n", "select_image_type_marker")
    ),
    action_functional_prediction = list(
      menu = "Marker & Functional",
      tab = "Functional prediction",
      task = "Functional prediction analysis",
      params = c("functional_file", "functional_method", "functional_pvalue", "functional_feature_type", "select_image_type_functional")
    ),
    action_ml_classifier = list(
      menu = "ML classifier",
      tab = "ML classifier",
      task = "ML classifier analysis",
      params = c("input_RA_ml", "ml_method", "ml_kfold", "ml_training_frac", "ml_importance", "ml_importance_top_n", "ml_importance_permutations", "ml_cpus", "select_image_type_ml")
    ),
    action_pangenome = list(
      menu = "Taxon presence / Pangenome",
      tab = "Taxon presence / Pangenome",
      task = "Presence/absence analysis",
      params = c("pangenome_source", "pangenome_file", "pangenome_orientation", "pangenome_nperm", "pangenome_seed", "pangenome_heatmap_scope", "pangenome_heatmap_top_n", "pangenome_sample_order", "pangenome_labels", "use_filtered_data", "select_image_type_pangenome")
    )
  )

  # PICRUSt2 tables bundled with the one-click 16S Greengenes example (GSE113690), one per
  # Feature type. Returns NULL when the example is not active or the file is missing.
  functional_example_file <- function() {
    if (!identical(input$analysis_mode, "s16") || !identical(input$select_file_type, "example_16s")) return(NULL)
    f <- switch(as.character(input$functional_feature_type),
      "KO" = "www/example_data/16S_ampliseq/greengenes2/picrust/KO_pred_metagenome_unstrat_descrip.tsv",
      "EC" = "www/example_data/16S_ampliseq/greengenes2/picrust/EC_pred_metagenome_unstrat_descrip.tsv",
      "www/example_data/16S_ampliseq/greengenes2/picrust/METACYC_path_abun_unstrat_descrip.tsv")
    if (file.exists(f)) f else NULL
  }

  check_analysis_inputs <- function(action_id, cfg) {
        if (identical(action_id, "action_functional_prediction") && is.null(functional_example_file()) &&
            (is.null(input$functional_file) || !file.exists(input$functional_file$datapath)))
          stop("Upload a KO, EC or pathway abundance TSV on the Functional prediction page before submitting, or load the 16S Greengenes example (its PICRUSt2 tables load automatically).")
        if (identical(input$analysis_mode, "taxprofiler") && action_id %in% c("action_phylo", "action_functional_prediction")) stop("This analysis needs additional 16S/tree or functional inputs and is not available for taxonomic profiles.")
        count_actions <- c("action_metagenomeseq", "action_deseq2", "action_limma", "action_edger",
                           "action_ancombc2", "action_aldex2", "action_microbiome_marker")
        if (action_id %in% count_actions) md_require_counts(dataInput_RA_level(), cfg$task)
        if (action_id == "action_diff" && input$diff_method %in% c("metagenomeseq", "deseq2", "limma", "edger", "ancombc2", "aldex2")) md_require_counts(dataInput_RA_level(), input$diff_method)
        if (action_id == "action_alpha_diversity" && identical(dataInput_RA_level()$abundance_type, "relative") && !input$select_alpha %in% c("4", "5", "6")) stop("Relative abundance supports Shannon, Simpson and inverse Simpson. Richness estimators require sequencing counts.")
    invisible(TRUE)
  }
  base::source("scripts/background_server.R", local = TRUE)

  run_with_tracking <- function(action_id, runner) {
    cfg <- tracked_actions[[action_id]]

    if (is.null(cfg)) {
      stop("No tracking configuration found for action: ", action_id)
    }

    if (md_async_enabled()) return(run_with_tracking_bg(action_id, runner))
    action_click <- isolate(input[[action_id]])
    cache_key <- paste(action_id, action_click, isolate(data_revision()), sep = "::")
    failure_notification_id <- paste0("run-failed-", action_id)
    cached_run <- isolate(action_run_cache[[cache_key]])

    if (!is.null(cached_run)) {
      if (identical(cached_run$status, "success")) {
        mark_action_completed(action_id)
        return(cached_run$value)
      }

      mark_action_incomplete(action_id)
      validate(need(FALSE, cached_run$message))
    }

    run_id <- isolate(run_state$counter) + 1L
    params <- collect_parameters(cfg$params)
    loading_message <- default_if_missing(cfg$loading_detail, paste("Loading", tolower(cfg$task), "..."))
    running_message <- default_if_missing(cfg$running_detail, paste("Running", tolower(cfg$task), "..."))
    completed_message <- paste(cfg$task, "completed successfully.")
    progress_title <- paste(cfg$menu, cfg$tab, sep = " - ")

    run_state$counter <- run_id
    removeNotification(failure_notification_id)
    append_run_log("Submitted", cfg$menu, cfg$tab, paste0(cfg$task, " submitted."), params, run_id)
    append_console(cfg$tab, paste0("==> Submitted: ", cfg$task))
    set_current_run_state("Loading", cfg$menu, cfg$tab, loading_message, params)
    append_run_log("Loading", cfg$menu, cfg$tab, loading_message, params, run_id)

    tryCatch({
      progress <- shiny::Progress$new(session, min = 0, max = 1)
      on.exit(progress$close(), add = TRUE)
      progress$set(message = progress_title, detail = loading_message, value = 0)
      progress$inc(0.15, detail = loading_message)
      
      result <- {
        set_current_run_state("Running", cfg$menu, cfg$tab, running_message, params)
        append_run_log("Running", cfg$menu, cfg$tab, running_message, params, run_id)
        progress$inc(0.2, detail = running_message)
        # Capture the runner's message()s as they are emitted - withCallingHandlers fires
        # synchronously DURING the run, so each line streams live to the progress popup
        # (detail) and the R console + Live-console file, instead of being sunk and shown
        # only after the job finishes.
        check_analysis_inputs(action_id, cfg)
        result_value <- metadavis_capture(runner(), label = cfg$task,
          call = body(runner), caller = environment(runner), logger = run_console)
        progress$set(value = 1, detail = "Completed successfully.")
        result_value
      }

      if (action_id %in% c("action_level", "tp_action")) invalidate_analysis_results(keep_input = FALSE)
      result_revision[[action_id]] <- isolate(data_revision())
      action_run_cache[[cache_key]] <- list(status = "success", value = result)
      mark_action_completed(action_id)
      set_current_run_state("Completed successfully", cfg$menu, cfg$tab, completed_message, params)
      append_run_log("Completed successfully", cfg$menu, cfg$tab, completed_message, params, run_id)
      append_console(cfg$tab, paste0("<== Completed successfully: ", cfg$task))
      removeNotification(failure_notification_id)
      showNotification(completed_message, type = "message", duration = 5)
      result
    }, error = function(err) {
      failed_message <- if (inherits(err, "shiny.silent.error")) {
        paste(cfg$task, "needs valid input before it can run.")
      } else {
        paste(cfg$task, "failed:", conditionMessage(err))
      }

      action_run_cache[[cache_key]] <- list(status = "failed", message = failed_message)
      mark_action_incomplete(action_id)
      set_current_run_state("Failed", cfg$menu, cfg$tab, failed_message, params)
      append_run_log("Failed", cfg$menu, cfg$tab, failed_message, params, run_id)
      append_console(cfg$tab, paste0("<== FAILED: ", failed_message))
      showNotification(
        failed_message,
        id = failure_notification_id,
        type = if (inherits(err, "shiny.silent.error")) "warning" else "error",
        duration = NULL,
        closeButton = TRUE
      )
      
      validate(need(FALSE, failed_message))
    })
  }

  base::source("scripts/metadavis2_server.R", local = TRUE)

  ## Dynamic sidebar: the menu tree depends on the selected analysis mode.
  output$sidebar_menu <- renderMenu({
    mode <- input$analysis_mode
    if (is.null(mode) || !nzchar(mode)) mode <- "s16"
    # Data-dependent menu updates must keep the user's page. Without a
    # selected item, shinydashboard activates the first item (Home) again.
    current_page <- isolate(input$main_navbar)
    menuItem <- function(..., tabName = NULL, selected = !is.null(tabName) && identical(tabName, current_page)) {
      shinydashboard::menuItem(..., tabName = tabName, selected = selected)
    }
    menuSubItem <- function(..., tabName = NULL, selected = !is.null(tabName) && identical(tabName, current_page)) {
      shinydashboard::menuSubItem(..., tabName = tabName, selected = selected)
    }
    relative_profile <- identical(mode, "taxprofiler") && tryCatch(identical(tp_data()$abundance_type, "relative"), error = function(e) FALSE)
    sidebarMenu(id = "main_navbar",
      menuItem("Home", tabName = "home", icon = icon("house")),
      if (identical(mode, "taxprofiler")) menuItem("Load taxprofiler / MEGAN results", tabName = "tp_upload", icon = icon("upload")) else menuItem("Upload files", tabName = "upload", icon = icon("upload")),
      menuItem("Quality control", tabName = "qc", icon = icon("filter")),
      menuItem("Distribution", icon = icon("chart-column"),
        menuSubItem("Group", tabName = "dist_group"),
        menuSubItem("Individual", tabName = "dist_individual")
      ),
      menuItem("Diversity", icon = icon("seedling"),
        menuSubItem("Alpha", tabName = "div_alpha"),
        menuSubItem("Beta", tabName = "div_beta"),
        if (!identical(mode, "taxprofiler")) menuSubItem("Phylogenetic", tabName = "div_phylo")
      ),
      menuItem("Dimension reduction", icon = icon("project-diagram"),
        menuSubItem("PCA-2D", tabName = "dr_pca2d"),
        menuSubItem("PCA-3D", tabName = "dr_pca3d"),
        menuSubItem("t-SNE", tabName = "dr_tsne"),
        menuSubItem("UMAP", tabName = "dr_umap")
      ),
      menuItem("ML classifier", tabName = "dr_ml", icon = icon("robot")),
      menuItem("Correlation", icon = icon("link"),
        menuSubItem("Taxa-based", tabName = "corr_taxa"),
        menuSubItem("Sample-based", tabName = "corr_sample"),
        menuSubItem("Co-occurrence network", tabName = "corr_network")
      ),
      menuItem("Heatmap", tabName = "heatmap", icon = icon("table-cells")),
      menuItem("Differential analysis", tabName = "diff", icon = icon("chart-bar")),
      menuItem("Effect size & multivariable", icon = icon("chart-simple"),
        menuSubItem("LEfSe", tabName = "da_lefse"),
        menuSubItem("MaAsLin3", tabName = "da_maaslin3")
      ),
      menuItem("Community ecology", icon = icon("seedling"),
        menuSubItem("Core microbiome", tabName = "ecology_core"),
        menuSubItem("Composition and dispersion", tabName = "ecology_ordination"),
        menuSubItem("SIMPER taxon contributions", tabName = "ecology_simper"),
        if (identical(mode, "taxprofiler")) menuSubItem("Profiler / database agreement", tabName = "ecology_compare"),
        if (!relative_profile) menuSubItem("Community types", tabName = "ecology_dmm")
      ),
      if (identical(mode, "taxprofiler")) {
        if (!relative_profile) menuItem("Marker discovery", tabName = "da_marker", icon = icon("microscope"))
      } else menuItem("Marker & Functional", icon = icon("microscope"),
        menuSubItem("Marker discovery", tabName = "da_marker"),
        menuSubItem("Functional prediction", tabName = "da_functional")
      ),
      menuItem("Taxon presence / Pangenome", tabName = "pangenome", icon = icon("dna")),
      menuItem("Bulk Download", tabName = "bulk", icon = icon("download")),
      menuItem("Run Log", tabName = "runlog", icon = icon("clock-rotate-left")),
      menuItem("Session Info", tabName = "sessioninfo", icon = icon("circle-info")),
      menuItem("Manual", icon = icon("book-open"),
        menuSubItem("16S Metagenome (ampliseq)", tabName = "manual_16s"),
        menuSubItem("Whole metagenome taxonomic profiling", tabName = "manual_wmtp")),
      menuItem("Guide", tabName = "guide", icon = icon("circle-question")),
      menuItem("About us", tabName = "about", icon = icon("circle-info"))
    )
  })

  output$run_status_panel <- renderUI({
    build_run_card(list(
      run_id = if (run_state$counter > 0) run_state$counter else NA_integer_,
      timestamp = run_state$current_timestamp,
      status = run_state$current_status,
      menu = run_state$current_menu,
      tab = run_state$current_tab,
      message = run_state$current_message,
      parameters = run_state$current_parameters
    ))
  })

  # Live console panel (Run Log tab) - tails the log file every 600 ms so
  # asynchronous jobs stream their messages in real time.
  console_reader <- reactiveFileReader(600, session, console_log_path, function(f) {
    if (file.exists(f)) paste(readLines(f, warn = FALSE), collapse = "\n") else ""
  })
  output$console_stream <- renderText({
    txt <- console_reader()
    if (!nzchar(txt)) "Console output will appear here as jobs run." else txt
  })
  # Keep tailing the log even when the Live console tab is not the active one, so the
  # messages are already there (not blank) when the user switches to it.
  outputOptions(output, "console_stream", suspendWhenHidden = FALSE)
  observeEvent(input$clear_console, {
    console_buffer(character(0))
    if (file.exists(console_log_path)) writeLines(character(0), console_log_path)
  })

  output$run_log_ui <- renderUI({
    entries <- run_history()

    if (!length(entries)) {
      return(div(class = "run-log-empty", "Run history will appear here after data loading or analysis submission."))
    }

    do.call(tagList, lapply(entries, build_run_card))
  })

  observeEvent(input$main_navbar, ignoreInit = TRUE, {
    selected_tab <- input$main_navbar

    if (is.null(selected_tab) || !nzchar(selected_tab) || identical(selected_tab, "Run Log")) {
      return()
    }

    metadavis_console_event(paste("[Navigation]", selected_tab), type = "nav", logger = run_console)
    append_run_log(
      status = "Viewed",
      menu = "Navigation",
      tab = as.character(selected_tab),
      message = paste("Opened", as.character(selected_tab), "tab."),
      parameters = character(0)
    )
  })
  
######session info
  
  # --- server ---
  # Show session info in the tab and enable download as .txt
  sess_txt <- function() {
    paste(capture.output(utils::sessionInfo()), collapse = "\n")
  }
  
  output$sess <- renderPrint({
    run_state$current_timestamp
    cat(sess_txt())
  })
  
  output$download_sess <- downloadHandler(
    filename = function() {
      paste0("MetaDAVis2_session-info_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".txt")
    },
    content = function(file) {
      writeLines(sess_txt(), con = file, useBytes = TRUE)
    }
  )
  
###########################
##         Input         ##
###########################  
  observe({
    if (identical(input$select_file_type, "example_16s")) {
      shinyjs::hide("box1")
      shinyjs::hide("box2")
    }
    else {
      shinyjs::show("box1")
      shinyjs::show("box2")
    }
  })
  
  observe({
    kind <- input$select_file_type
    custom <- !identical(kind, "example_16s")
    path <- if (custom) input$metadata$datapath else "www/example_data/16S_ampliseq/greengenes2/metadata_16S.csv"
    req(path)
    separator <- if (custom) input$metadata_split else ","
    req(separator)
    fields <- tryCatch(names(utils::read.delim(path, sep = separator, check.names = FALSE, nrows = 1))[-1], error = function(e) character())
    preferred <- fields[tolower(fields) == "condition"]
    previous <- isolate(input$metadata_group_column)
    selected <- if (isTRUE(previous %in% fields)) previous else if (length(preferred)) preferred[1] else head(fields, 1)
    updateSelectInput(session, "metadata_group_column", choices = fields, selected = selected)
  })

  # QC wrapper: every downstream tab reads dataInput_RA_level(). It returns the raw
  # loaded data, or the QC-filtered data when the "Use filtered data" toggle is "yes".
  dataInput_RA_level <- reactive({
    raw <- if (identical(input$analysis_mode, "taxprofiler")) tp_data() else dataInput_RA_raw()
    if (identical(input$use_filtered_data, "yes")) {
      qc_filter_data(raw,
                     min_prevalence_pct = input$qc_min_prevalence,
                     min_total_count    = input$qc_min_count,
                     min_libsize        = input$qc_min_libsize)
    } else {
      raw
    }
  })

  dataInput_RA_raw <- eventReactive(input$action_level, {
    run_with_tracking("action_level", function() {
      # Check the selected file type
      if (input$select_file_type %in% c("Megan", "example")) stop("MEGAN has moved to Whole Metagenome Taxonomic Profiling. Choose the MEGAN example or upload a table with the MEGAN format there.")
      if (input$select_file_type %in% c("check", "qiime_format")) {
        inFile1 <- input$file1
        inFile2 <- input$metadata
        sep <- input$file1_split
        sep1 <- input$metadata_split
        type <- input$select_file_type
        
        req(inFile1, inFile2)  # Ensure files are uploaded
        
        # Check file extension and validate
        ext <- tools::file_ext(inFile1$name)
        ext1 <- tools::file_ext(inFile2$name)

        validate(
          need(
            ((type == "check" && ext == "tsv" && sep == "\t") ||
               (type == "qiime_format" && ext == "csv" && sep == ",")),
            "Please select the proper input format and 'Fields separated by'."
          ),
          need(
            ((type == "check" && ext1 == "tsv" && sep1 == "\t") ||
               (type == "qiime_format" && ext1 == "csv" && sep1 == ",")),
            "Please select the proper input format and 'Fields separated by'."
          )
        )
      } else if (input$select_file_type == "example_16s") {
        # One-click 16S Greengenes (GSE113690): QIIME2 barplot level-7 CSV + metadata CSV.
        inFile1 <- "www/example_data/16S_ampliseq/greengenes2/greengenes2_level7.csv"
        inFile2 <- "www/example_data/16S_ampliseq/greengenes2/metadata_16S.csv"
        sep1 <- ","
      } else {
        return(list("Input is missing", "Input is missing", 30, "Input is missing"))
      }
      
      # Check if files are uploaded
      if (is.null(inFile1) || is.null(inFile2)) {
        return(list("Input is missing", "Input is missing", 30, "Input is missing"))
      }
      
      # Call the data_input_RA function with provided inputs
      imported <- if (input$select_file_type == "example_16s") {
        # Parsed with the QIIME2 loader (barplot level-7 CSV, comma-separated).
        data_input_RA(
          Input = inFile1,
          Index = inFile2,
          type = input$select_RA_type,
          sep = ",",
          sep1 = sep1,
          file_type = "qiime_format",
          group_column = input$metadata_group_column
        )
      } else {
        data_input_RA(
          Input = inFile1$datapath,
          Index = inFile2$datapath,
          type = input$select_RA_type,
          sep = input$file1_split,
          sep1 = input$metadata_split,
          file_type = input$select_file_type,
          group_column = input$metadata_group_column
        )
      }
      imported$input_label <- if (identical(input$select_file_type, "example_16s"))
        "16S Greengenes2 example / greengenes2_level7.csv" else inFile1$name
      imported
    })
  })
  
  
  # Labels follow the submitted dataset, including example/upload switches and QC.
  active_input_label <- reactive({
    data <- dataInput_RA_level()
    default_if_missing(data$input_label, default_if_missing(data$profiler, paste(data[[6]], "taxa (loaded data)")))
  })
  observeEvent(active_input_label(), {
    label <- active_input_label()
    for (id in c("input_RA_qc",
      "input_RA_bar_plot_group",
      "input_RA_bar_plot_individual",
      "input_RA_Alpha",
      "input_RA_Beta",
      "input_RA_pca",
      "input_RA_pca3d",
      "input_tsne",
      "input_umap",
      "input_RA_ml",
      "input_taxa_condition_based_correlation",
      "input_samples_based_correlation",
      "input_RA_network",
      "input_heatmap",
      "input_wilcoxtest",
      "input_ttest",
      "input_RA_metagenomeseq",
      "input_RA_deseq2",
      "input_RA_LEfSe",
      "input_RA_MaAsLin3",
      "input_RA_limma",
      "input_RA_edger",
      "input_RA_ancombc2",
      "input_RA_aldex2",
      "input_RA_marker",
      "input_kruskal_wallis_test",
      "input_anova"))
      updateSelectInput(session, id, choices = label, selected = label)
  })

  output$text_level<- renderText({
    paste(dataInput_RA_level()[[1]])
  })
  output$text_metadata<- renderText({
    paste(dataInput_RA_level()[[2]])
  })
  output$taxonomy_table <- renderDataTable(DT::datatable(dataInput_RA_level()[[8]],options = list(pageLength = 15,scrollX = TRUE)))
  output$metadata_table <- renderDataTable(DT::datatable(dataInput_RA_level()[[7]],options = list(pageLength = 15,scrollX = TRUE)))
  output$conditions_table <- renderDataTable(DT::datatable(dataInput_RA_level()[[10]],options = list(pageLength = 15,scrollX = TRUE)))
  output$count_table <- renderDataTable(DT::datatable(dataInput_RA_level()[[11]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_taxonomy_table <- downloadHandler(
    filename = function() { 
      paste("taxonomy_table", '.csv', sep='') },
    content = function(file){
      write.csv(dataInput_RA_level()[[4]], file, row.names = TRUE)
    }
  )
  output$download_metadata_table <- downloadHandler(
    filename = function() { 
      paste("metadata_table", '.csv', sep='') },
    content = function(file){
      write.csv(dataInput_RA_level()[[7]], file, row.names = TRUE)
    }
  )
  output$download_conditions_table <- downloadHandler(
    filename = function() { 
      paste("conditions_table", '.csv', sep='') },
    content = function(file){
      write.csv(dataInput_RA_level()[[10]], file, row.names = TRUE)
    }
  )
  output$download_count_table <- downloadHandler(
    filename = function() { 
      paste("count_table", '.csv', sep='') },
    content = function(file){
      write.csv(dataInput_RA_level()[[11]], file, row.names = FALSE)
    }
  )

  
  
  ###########################
  ##    Bar-Plot: group    ##
  ###########################   


  
  data_bar_plot_group <- eventReactive(input$action_m1_bar_plot_group,{
    run_with_tracking("action_m1_bar_plot_group", function() {
      source("scripts/group_bar_plot.R")
      Bar_Plot_Group_OTU(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[5]], color_palette_group = input$color_palette_group, n_top = input$top_n_bar_plot_group, names = dataInput_RA_level()[[6]], plot_type=input$select_plot_type_group)
    })
  })
  
  output$bar_plot_group <- renderPlot({ md_scale_plot_text({
    data_bar_plot_group()
  }, input$bar_plot_group_output_font_size) })
  
  output$download_bar_plot_group<- downloadHandler(
    filename = function(){
      paste("Bar_Plot_Group_Top_", input$top_n_bar_plot_group,"_", dataInput_RA_level()[[6]],input$select_image_type_group, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_bar_plot_group(), input$bar_plot_group_output_font_size), width = input$bar_plot_group_output_width, height = input$bar_plot_group_output_height, dpi = input$bar_plot_group_output_dpi, units = "in")
    }
  )
  
  
 
  ###########################
  ##  Bar-Plot: individual ##
  ###########################   

  
  data_bar_plot_individual <- eventReactive(input$action_m1_bar_plot_individual,{
    run_with_tracking("action_m1_bar_plot_individual", function() {
      source("scripts/individual_bar_plot.R")
      Bar_Plot_Individual_OTU(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], color_palette_individual = input$color_palette_individual, n_top = input$top_n_bar_plot_individual, names = dataInput_RA_level()[[6]], plot_type=input$select_plot_type_individual)
    })
  })
  
  output$bar_plot_individual <- renderPlot({ md_scale_plot_text({
    data_bar_plot_individual()
  }, input$bar_plot_individual_output_font_size) })
  
  
  output$download_bar_plot_individual<- downloadHandler(
    filename = function(){
      paste("Bar_Plot_Individual_Top_", input$top_n_bar_plot_individual,"_", dataInput_RA_level()[[6]],input$select_image_type_individual, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_bar_plot_individual(), input$bar_plot_individual_output_font_size), width = input$bar_plot_individual_output_width, height = input$bar_plot_individual_output_height, dpi = input$bar_plot_individual_output_dpi, units = "in")
    }
  )
  
  
  ###########################
  ##        Heatmap        ##
  ########################### 
  

  
  data_heatmap <- eventReactive(input$action_heatmap,{
    run_with_tracking("action_heatmap", function() {
      source("scripts/heatmap.R")
      heatmap_abundance(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], heatmap_clustering_method_rows = input$heatmap_clustering_method_rows, heatmap_clustering_method_columns = input$heatmap_clustering_method_columns, heatmap_color_palette = input$heatmap_color_palette, heatmap_normalization = input$heatmap_normalization, heatmap_row_names = input$heatmap_row_names, heatmap_row_names_size = input$heatmap_row_names_size, heatmap_column_names = input$heatmap_column_names, heatmap_column_names_size = input$heatmap_column_names_size, heatmap_row_dend = input$heatmap_row_dend, heatmap_column_dend = input$heatmap_column_dend,
        taxa_scope = md_default(input$heatmap_taxa_scope, "all"), taxa_top_n = md_default(input$heatmap_top_n, 50))
    })
  })
  
  output$plot_heatmap <- renderPlot({
    grid::grid.draw(data_heatmap()[[1]])
  })
  output$heatmap_selection_status <- renderText(data_heatmap()$selection_note)
  
  output$download_heatmap<- downloadHandler(
    filename = function(){
      paste("Heatmap",input$select_image_type_heatmap, sep="")
    },
    content = function(file){
      ggsave(file,plot = data_heatmap()[[2]], width = input$heatmap_output_width, height = input$heatmap_output_height, dpi = input$heatmap_output_dpi, units = "in")
    }
  )
  
  
  ###########################
  ##    Alpha Diversity    ##
  ###########################   


  
  data_Alpha_Div_plot <- eventReactive(input$action_alpha_diversity,{
    run_with_tracking("action_alpha_diversity", function() {
      source("scripts/alpha_diversity.R")
      alpha_diversity_boxplot(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], tax_index = dataInput_RA_level()[[8]], index_method = input$select_alpha, select_alpha_color_palette = input$select_alpha_color_palette, plot_method = input$select_plot, pvalue=input$select_alpha_pvalue, abundance_type = dataInput_RA_level()$abundance_type)
    })
  })
  
  output$boxplot_Alpha_Div <- renderPlot({ md_scale_plot_text({
    data_Alpha_Div_plot()[1]
  }, input$Boxplot_alpha_div_output_font_size) })
  
  
  output$download_Boxplot_Alpha_Div<- downloadHandler(
    filename = function(){
      method_tmp <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson", "Fisher", "All_Combined")
      paste("Alpha_Diversity_", method_tmp[as.numeric(input$select_alpha)],"_index", input$select_image_type_alpha, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_Alpha_Div_plot()[[1]], input$Boxplot_alpha_div_output_font_size), width = input$Boxplot_alpha_div_output_width, height = input$Boxplot_alpha_div_output_height, dpi = input$Boxplot_alpha_div_output_dpi, units = "in")
    }
  )
  
  output$alpha_table <- renderDataTable(DT::datatable(data_Alpha_Div_plot()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  
  output$download_result_alpha <- downloadHandler(
    filename = function() { 
      paste("Alpha_diversity_result", '.csv', sep='') },
    content = function(file){
      write.csv(data_Alpha_Div_plot()[[2]], file)
    }
  )

  
  ###########################
  ##     Beta Diversity    ##
  ########################### 
  


  
  data_Beta_Div_plot <- eventReactive(input$action_beta_diversity,{
    run_with_tracking("action_beta_diversity", function() {
      source("scripts/beta_diversity.R")
      beta_diversity_boxplot(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], tax_index = dataInput_RA_level()[[8]], select_beta_color_palette=input$select_beta_color_palette, index_method = input$select_beta, plot_method = input$select_method, adonis_dissimilarities = input$adonis_dissimilarities, adonis_permutations = input$adonis_permutations, pvalue = input$select_beta_pvalue, boxplot_pvalue = input$select_beta_boxplot_pvalue)
    })
  })
  
  output$boxplot_Beta_Div <- renderPlot({ md_scale_plot_text({
    data_Beta_Div_plot()[1]
  }, input$Boxplot_beta_div_output_font_size) })
  
  output$download_Boxplot_beta_Div<- downloadHandler(
    filename = function(){
      paste("Beta_Diversity_", input$select_beta, "_",input$select_method, input$select_image_type_beta, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_Beta_Div_plot()[[1]], input$Boxplot_beta_div_output_font_size), width = input$Boxplot_beta_div_output_width, height = input$Boxplot_beta_div_output_height, dpi = input$Boxplot_beta_div_output_dpi, units = "in")
    }
  )


  output$beta_table <- renderDataTable(DT::datatable(data_Beta_Div_plot()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_beta <- downloadHandler(
    filename = function() { 
      paste("Beta_diversity_result", '.csv', sep='') },
    content = function(file){
      write.csv(data_Beta_Div_plot()[[2]], file)
    }
  )
  
  output$beta_table2 <- renderDataTable(DT::datatable(data_Beta_Div_plot()[[3]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_beta2 <- downloadHandler(
    filename = function() { 
      paste("Beta_diversity_adonis_result", '.csv', sep='') },
    content = function(file){
      write.csv(data_Beta_Div_plot()[[3]], file)
    }
  )
  
  
  ###########################
  ##         PCA-2D        ##
  ###########################  
  

  
  
  data_pca_plot <- eventReactive(input$action_pca,{
    run_with_tracking("action_pca", function() {
      source("scripts/pca_plot.R")
      pca_plot(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], pca_label1 = input$select_pca_label, pca_label_size = input$select_pca_label_size, pca_frame = input$select_pca_frame, select_pca_color_palette=input$select_pca_color_palette)
    })
  })
  
  output$plot_pca <- renderPlot({ md_scale_plot_text({
    data_pca_plot()[[1]]
  }, input$pca_plot_output_font_size) })
  
  output$download_plot_pca <- downloadHandler(
    filename = function(){
     paste("PCA_plot", input$select_image_type_pca, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_pca_plot()[[1]], input$pca_plot_output_font_size), width = input$pca_plot_output_width, height = input$pca_plot_output_height, dpi = input$pca_plot_output_dpi, units = "in")
    }
  )  
  
  output$pca_table <- renderDataTable(DT::datatable(data_pca_plot()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_pca <- downloadHandler(
    filename = function() { 
      paste("pca_result", '.csv', sep='') },
    content = function(file){
      write.csv(data_pca_plot()[[2]], file)
    }
  )
    
  ###########################
  ##         PCA-3D        ##
  ###########################  
  
  

  
  data_pca3d_table <- eventReactive(input$action_pca3d,{
    run_with_tracking("action_pca3d", function() {
      source("scripts/pca3d_plot.R")
      pca3d_plot(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], select_pca3d_color_palette=input$select_pca3d_color_palette)
    })
  })
  
  output$pca3d_table <- renderDataTable(DT::datatable(data_pca3d_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_pca3d <- downloadHandler(
    filename = function() { 
      paste("pca3d_result", '.csv', sep='') },
    content = function(file){
      write.csv(data_pca3d_table()[[2]], file)
    }
  )
  
    output$plot_pca3d <- renderPlotly({
      data_pca3d_table()[[1]]
  })
  
  
  
  ###########################
  ##          t-SNE        ##
  ###########################  
  
  

  
  data_tsne_table <- eventReactive(input$action_tsne,{
    run_with_tracking("action_tsne", function() {
      source("scripts/tsne.R")
      tsne_plot_table(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], tax_index = dataInput_RA_level()[[8]], method = input$select_tsne_method, dimension = input$select_tsne_dimension, select_tsne_color_palette = input$select_tsne_color_palette)
    })
  })
  
  output$tsne_table <- renderDataTable(DT::datatable(data_tsne_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_tsne <- downloadHandler(
    filename = function() { 
      paste("tsne_result_", input$select_tsne_method, '.csv', sep='') },
    content = function(file){
      write.csv(data_tsne_table()[[2]], file)
    }
  )
  
  output$plot_tsne <- renderPlot({ md_scale_plot_text({
    data_tsne_table()[[1]]
  }, input$tsne_plot_output_font_size) })
  
  output$download_plot_tsne <- downloadHandler(
    filename = function(){
      paste("tsne_plot_", input$select_tsne_method, input$select_image_type_tsne, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_tsne_table()[[1]], input$tsne_plot_output_font_size), width = input$tsne_plot_output_width, height = input$tsne_plot_output_height, dpi = input$tsne_plot_output_dpi, units = "in")
    }
  )  
  
  
  
  ###########################
  ##          UMAP         ##
  ###########################  
  
  

  
  data_umap_table <- eventReactive(input$action_umap,{
    run_with_tracking("action_umap", function() {
      source("scripts/umap.R")
      umap_plot_table(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], tax_index = dataInput_RA_level()[[8]], method = input$select_umap_method, kvalue = input$select_umap_kvalue, select_umap_color_palette=input$select_umap_color_palette)
    })
  })
  
  output$umap_table <- renderDataTable(DT::datatable(data_umap_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_umap <- downloadHandler(
    filename = function() { 
      paste("umap_result_based_on_condition_", input$select_umap_method, '.csv', sep='') },
    content = function(file){
      write.csv(data_umap_table()[[2]], file)
    }
  )
  
  output$umap_table1 <- renderDataTable(DT::datatable(data_umap_table()[[3]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_umap1 <- downloadHandler(
    filename = function() { 
      paste("umap_resul_based_on_cluster_", input$select_umap_method, '.csv', sep='') },
    content = function(file){
      write.csv(data_umap_table()[[3]], file)
    }
  )
  
  output$plot_umap <- renderPlot({ md_scale_plot_text({
    data_umap_table()[[1]]
  }, input$umap_plot_output_font_size) })
  
  output$download_plot_umap <- downloadHandler(
    filename = function(){
      paste("umap_plot_", input$select_umap_method, input$select_image_type_umap, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_umap_table()[[1]], input$umap_plot_output_font_size), width = input$umap_plot_output_width, height = input$umap_plot_output_height, dpi = input$umap_plot_output_dpi, units = "in")
    }
  )  
  
  
  #############################
  ## Correlation: Taxa-based ##
  #############################  
  
  
  # observe({
  #   labels_data_type<- input$file1$name
  #   updateSelectInput(session, "input_taxa_based_correlation", choices = labels_data_type)
  # })
  # 
  # data_taxa_based_correlation_table <- eventReactive(input$action_taxa_based_correlation,{
  #   source("scripts/taxa_based_correlation.R")
  #   labels_data_type<- input$file1$name
  #   taxa_based_correlation_plot_table(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]], method = input$select_taxa_based_correlation_method, labe_size =input$select_taxa_based_correlation_label_size,  select_taxa_geom_shape=input$select_taxa_geom_shape)
  # })
  # 
  # output$taxa_based_correlation_table <- renderDataTable(DT::datatable(data_taxa_based_correlation_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  # 
  # output$download_result_taxa_based_correlation <- downloadHandler(
  #   filename = function() { 
  #     paste("taxa_based_correlation_result_", input$select_taxa_based_correlation_method, '.csv', sep='') },
  #   content = function(file){
  #     write.csv(data_taxa_based_correlation_table()[[2]], file)
  #   }
  # )
  # 
  # output$plot_taxa_based_correlation <- renderPlot({
  #   data_taxa_based_correlation_table()[[1]]
  # })
  # 
  # output$download_plot_taxa_based_correlation <- downloadHandler(
  #   filename = function(){
  #     paste("taxa_based_correlation_plot_", input$select_taxa_based_correlation_method, input$select_image_type_taxa_based_correlation, sep="")
  #   },
  #   content = function(file){
  #     ggsave(file,plot = data_taxa_based_correlation_table()[[1]], width = input$taxa_based_correlation_output_width, height = input$taxa_based_correlation_output_height, dpi = input$taxa_based_correlation_output_dpi, units = "in")
  #   }
  # )  
  
  ################################
  ## Correlation: Samples-based ##
  ################################ 
  
  
  # Both correlation pages use the active data, including taxprofiler examples
  # and QC-filtered metadata. They do not depend on the 16S Upload button.
  observeEvent(dataInput_RA_level(), {
    data <- dataInput_RA_level()
    conditions <- unique(as.character(data[[7]][["Condition"]]))
    conditions <- conditions[!is.na(conditions) & nzchar(conditions)]
    for (id in c("input_samples_based_correlation2", "input_taxa_condition_based_correlation2")) {
      selected <- intersect(isolate(input[[id]]), conditions)
      if (!length(selected)) selected <- head(conditions, 1)
      updateSelectInput(session, id, choices = conditions, selected = selected)
    }
  })
  
  data_samples_based_correlation_table <- eventReactive(input$action_samples_based_correlation,{
    run_with_tracking("action_samples_based_correlation", function() {
      source("scripts/samples_based_correlation.R")
      data <- dataInput_RA_level()
      conditions <- input$input_samples_based_correlation2
      validate(need(length(conditions) > 0 && all(conditions %in% data[[7]]$Condition), "Select one or more conditions from the loaded dataset."))
      samples_based_correlation_plot_table(OTU_input = data[[4]], group_index = data[[9]], group1 = conditions, method = input$select_samples_based_correlation_method, labe_size =input$select_samples_based_correlation_label_size, select_sample_geom_shape=input$select_sample_geom_shape)
    })
  })
  
  output$samples_based_correlation_table <- renderDataTable(DT::datatable(data_samples_based_correlation_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_samples_based_correlation <- downloadHandler(
    filename = function() { 
      paste("samples_based_correlation_result_", input$select_samples_based_correlation_method, '.csv', sep='') },
    content = function(file){
      write.csv(data_samples_based_correlation_table()[[2]], file)
    }
  )
  
  output$plot_samples_based_correlation <- renderPlot({ md_scale_plot_text({
    data_samples_based_correlation_table()[[1]]
  }, input$samples_based_correlation_output_font_size) })
  
  output$download_plot_samples_based_correlation <- downloadHandler(
    filename = function(){
      paste("samples_based_correlation_plot_", input$select_samples_based_correlation_method, input$select_image_type_samples_based_correlation, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_samples_based_correlation_table()[[1]], input$samples_based_correlation_output_font_size), width = input$samples_based_correlation_output_width, height = input$samples_based_correlation_output_height, dpi = input$samples_based_correlation_output_dpi, units = "in")
    }
  )  
  
  ##########################################
  ##   Correlation: Taxa-condition based  ##
  ##########################################  
  
  
  data_taxa_condition_based_correlation_table <- eventReactive(input$action_taxa_condition_based_correlation,{
    run_with_tracking("action_taxa_condition_based_correlation", function() {
      source("scripts/taxa_condition_based_correlation.R")
      data <- dataInput_RA_level()
      conditions <- input$input_taxa_condition_based_correlation2
      validate(need(length(conditions) > 0 && all(conditions %in% data[[7]]$Condition), "Select one or more conditions from the loaded dataset."))
      taxa_condition_based_correlation_plot_table(OTU_input = data[[4]], group_index = data[[9]], group1 = conditions, method = input$select_taxa_condition_based_correlation_method, labe_size =input$select_taxa_condition_based_correlation_label_size, select_taxa_condition_geom_shape=input$select_taxa_condition_geom_shape, taxa_scope = input$taxa_condition_correlation_taxa_scope, taxa_top_n = input$taxa_condition_correlation_top_n)
    })
  })
  
  output$taxa_condition_based_correlation_table <- renderDataTable(DT::datatable(data_taxa_condition_based_correlation_table()[[2]],options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_taxa_condition_based_correlation <- downloadHandler(
    filename = function() { 
      paste("taxa_condition_based_correlation_result_", input$select_taxa_condition_based_correlation_method, '.csv', sep='') },
    content = function(file){
      write.csv(data_taxa_condition_based_correlation_table()[[2]], file)
    }
  )

  taxa_condition_based_correlation_plot_dims <- reactive({
    result <- data_taxa_condition_based_correlation_table()
    plot_data <- result[[2]]

    if (is.null(plot_data) || nrow(plot_data) == 0) {
      return(list(width = 1100, height = 1000))
    }

    axis_labels <- result$taxa
    if (is.null(axis_labels)) axis_labels <- unique(c(
      if (is.factor(plot_data$Var1)) levels(plot_data$Var1) else as.character(plot_data$Var1),
      if (is.factor(plot_data$Var2)) levels(plot_data$Var2) else as.character(plot_data$Var2)))
    axis_labels <- axis_labels[!is.na(axis_labels) & nzchar(axis_labels)]

    label_count <- length(axis_labels)
    max_label_length <- if (label_count > 0) max(nchar(axis_labels), na.rm = TRUE) else 0

    list(
      width = max(1100, min(3200, 220 + label_count * 22 + max_label_length * 7)),
      height = max(1000, min(3200, 220 + label_count * 20 + max_label_length * 4))
    )
  })

  output$taxa_condition_based_correlation_plot_ui <- renderUI({
    req(input$action_taxa_condition_based_correlation > 0)

    dims <- taxa_condition_based_correlation_plot_dims()
    result <- data_taxa_condition_based_correlation_table()
    note <- default_if_missing(result$preview_note, "")
    tagList(
      if (nzchar(note)) tags$p(class = "help-block", note),
      div(
        class = "md-correlation-scroll",
        style = "width: 100%; min-height: 450px; max-height: 80vh; overflow: auto;",
        div(style = paste0("width: ", dims$width, "px; min-width: ", dims$width, "px; height: ", dims$height, "px;"),
          withSpinner(plotOutput("plot_taxa_condition_based_correlation", width = "100%", height = paste0(dims$height, "px"))))
      )
    )
  })
  
  output$plot_taxa_condition_based_correlation <- renderPlot({ md_scale_plot_text({
    result <- data_taxa_condition_based_correlation_table()
    if (!is.null(result$preview)) result$preview else result[[1]]
  }, input$taxa_condition_based_correlation_output_font_size) }, width = function() taxa_condition_based_correlation_plot_dims()$width,
     height = function() taxa_condition_based_correlation_plot_dims()$height, res = 96)
  
  output$download_plot_taxa_condition_based_correlation <- downloadHandler(
    filename = function(){
      paste("taxa_condition_based_correlation_plot_", input$select_taxa_condition_based_correlation_method, input$select_image_taxa_condition_based_correlation, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_taxa_condition_based_correlation_table()[[1]], input$taxa_condition_based_correlation_output_font_size), width = input$taxa_condition_based_correlation_output_width, height = input$taxa_condition_based_correlation_output_height, dpi = input$taxa_condition_based_correlation_output_dpi, units = "in")
    }
  )  

  metadata_condition_choices <- function() {
    conditions <- tryCatch(dataInput_RA_level()[[7]][["Condition"]], error = function(err) character())
    conditions <- unique(as.character(conditions))
    conditions <- conditions[!is.na(conditions) & nzchar(conditions)]
    conditions
  }

  has_metadata_conditions <- function(conditions) {
    length(conditions) > 0
  }

  update_differential_condition_pair <- function(group1_id, group2_id) {
    conditions <- metadata_condition_choices()

    if (!has_metadata_conditions(conditions)) {
      updateSelectInput(session, group1_id, choices = conditions, selected = character())
      updateSelectInput(session, group2_id, choices = conditions, selected = character())
      return(invisible(NULL))
    }

    selected_group1 <- input[[group1_id]]
    if (is.null(selected_group1) || !length(selected_group1) || !(selected_group1 %in% conditions)) {
      selected_group1 <- conditions[1]
    }

    group2_choices <- conditions[conditions != selected_group1]
    selected_group2 <- input[[group2_id]]

    if (!length(group2_choices)) {
      selected_group2 <- character(0)
    } else if (is.null(selected_group2) || !length(selected_group2) || !(selected_group2 %in% group2_choices)) {
      selected_group2 <- group2_choices[1]
    }

    updateSelectInput(session, group1_id, choices = conditions, selected = selected_group1)
    updateSelectInput(session, group2_id, choices = group2_choices, selected = selected_group2)
  }

  observe_differential_condition_pair <- function(group1_id, group2_id) {
    observeEvent(dataInput_RA_level(), {
      update_differential_condition_pair(group1_id, group2_id)
    })

    observeEvent(input[[group1_id]], {
      update_differential_condition_pair(group1_id, group2_id)
    }, ignoreInit = TRUE)
  }

  differential_plot_pages <- function(result, plot_index) {
    if (is.null(result) || !length(result)) {
      return(list())
    }

    individual_plots <- result[["individual_plots"]]
    if (is.list(individual_plots) && length(individual_plots)) {
      return(individual_plots)
    }

    plot_obj <- if (length(result) >= plot_index) result[[plot_index]] else NULL
    if (is.null(plot_obj)) {
      return(list())
    }

    list("Plot 1" = plot_obj)
  }

  differential_selected_page <- function(page_input_id, page_count) {
    page_index <- suppressWarnings(as.integer(input[[page_input_id]]))

    if (length(page_index) == 0 || is.na(page_index[1]) || page_index[1] < 1 || page_index[1] > page_count) {
      return(1L)
    }

    page_index[1]
  }

  differential_selected_plot <- function(result, plot_index, page_input_id) {
    plot_pages <- differential_plot_pages(result, plot_index)
    validate(need(length(plot_pages) > 0, "No plot is available."))
    plot_pages[[differential_selected_page(page_input_id, length(plot_pages))]]
  }

  differential_individual_plot_page_ui <- function(result, plot_index, page_input_id) {
    plot_pages <- differential_plot_pages(result, plot_index)

    if (length(plot_pages) <= 1) {
      return(NULL)
    }

    plot_names <- names(plot_pages)
    if (is.null(plot_names) || any(!nzchar(plot_names))) {
      plot_names <- paste("Plot", seq_along(plot_pages))
    }

    selectInput(
      page_input_id,
      label = "Individual plot image",
      choices = stats::setNames(seq_along(plot_pages), plot_names),
      selected = differential_selected_page(page_input_id, length(plot_pages)),
      width = "360px"
    )
  }

  differential_plot_filename <- function(filename_base, extension, result, plot_index, page_input_id) {
    plot_pages <- differential_plot_pages(result, plot_index)
    filename <- filename_base

    if (length(plot_pages) > 1) {
      filename <- paste0(filename, "_page_", sprintf("%02d", differential_selected_page(page_input_id, length(plot_pages))))
    }

    paste0(filename, default_if_missing(extension, ".jpg"))
  }
  
  ###########################
  ##      wilcox-test      ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_wilcoxtest", "group2_wilcoxtest")
  
  data_wilcoxtest <- eventReactive(input$action_wilcoxtest,{
    run_with_tracking("action_wilcoxtest", function() {
      source("scripts/wilcoxtest.R")
      wilcoxtest_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_wilcoxtest_pvalue, group1 = input$group1_wilcoxtest, group2 = input$group2_wilcoxtest,  plot_method = input$select_wilcoxtest_plot, alpha = input$wilcoxtest_pvalue, wilcox_color_palette=input$wilcox_color_palette, show_plot_labels = input$show_wilcoxtest_plot_labels, plot_top_n = input$wilcoxtest_plot_top_n, plot_taxa_mode = input$wilcoxtest_plot_taxa_mode)
    })
  })
  
  output$text_wilcoxtest_level<- renderText({
    paste(data_wilcoxtest()[[1]])
  })
  
  output$wilcoxtest_table <- renderDataTable(DT::datatable((data_wilcoxtest()[[2]]),options = list(pageLength = 15,scrollX = TRUE)))
  
  output$download_result_wilcoxtest_1 <- downloadHandler(
    filename = function() { 
      paste("wilcoxtest_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_wilcoxtest()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_wilcoxtest_2 <- downloadHandler(
    filename = function() { 
      paste("wilcoxtest_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_wilcoxtest()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_wilcoxtest_3 <- downloadHandler(
    filename = function() { 
      paste("wilcoxtest_relative_frequency", '.csv', sep='') },
    content = function(file){
      write.csv(data_wilcoxtest()[[4]], file)
    }
  )
  output$download_result_wilcoxtest_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_wilcoxtest()[[5]], file, row.names = FALSE)
    }
  )
  

  output$boxplot_wilcoxtest <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_wilcoxtest(), 6, "wilcoxtest_individual_plot_page")
  }, input$Boxplot_wilcoxtest_output_font_size) })

  output$wilcoxtest_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_wilcoxtest(), 6, "wilcoxtest_individual_plot_page")
  })
  
  
  output$download_Boxplot_wilcoxtest<- downloadHandler(
    filename = function(){
      differential_plot_filename("wilcoxtest_plot", input$select_image_type_wilcoxtest, data_wilcoxtest(), 6, "wilcoxtest_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_wilcoxtest(), 6, "wilcoxtest_individual_plot_page"), input$Boxplot_wilcoxtest_output_font_size), width = input$Boxplot_wilcoxtest_output_width, height = input$Boxplot_wilcoxtest_output_height, dpi = input$Boxplot_wilcoxtest_output_dpi, units = "in")
    }
  )    
  
  
  
  ###########################
  ##         T-test        ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_ttest", "group2_ttest")
  
  data_ttest <- eventReactive(input$action_ttest,{
    run_with_tracking("action_ttest", function() {
      source("scripts/ttest.R")
      ttest_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_ttest_pvalue, group1 = input$group1_ttest, group2 = input$group2_ttest,  plot_method = input$select_ttest_plot, alpha = input$ttest_pvalue, ttest_color_palette = input$ttest_color_palette, show_plot_labels = input$show_ttest_plot_labels, plot_top_n = input$ttest_plot_top_n, plot_taxa_mode = input$ttest_plot_taxa_mode)
    })
  })
  
  output$text_ttest_level<- renderText({
    paste(data_ttest()[[1]])
  })
  
  output$ttest_table <- renderDataTable(DT::datatable((data_ttest()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_ttest_1 <- downloadHandler(
    filename = function() { 
      paste("ttest_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_ttest()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_ttest_2 <- downloadHandler(
    filename = function() { 
      paste("ttest_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_ttest()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_ttest_3 <- downloadHandler(
    filename = function() { 
      paste("ttest_relative_frequency", '.csv', sep='') },
    content = function(file){
      write.csv(data_ttest()[[4]], file)
    }
  )
  output$download_result_ttest_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_ttest()[[5]], file, row.names = FALSE)
    }
  )
  

  output$boxplot_ttest <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_ttest(), 6, "ttest_individual_plot_page")
  }, input$Boxplot_ttest_output_font_size) })

  output$ttest_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_ttest(), 6, "ttest_individual_plot_page")
  })
  
  
  output$download_Boxplot_ttest<- downloadHandler(
    filename = function(){
      differential_plot_filename("ttest_plot", input$select_image_type_ttest, data_ttest(), 6, "ttest_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_ttest(), 6, "ttest_individual_plot_page"), input$Boxplot_ttest_output_font_size), width = input$Boxplot_ttest_output_width, height = input$Boxplot_ttest_output_height, dpi = input$Boxplot_ttest_output_dpi, units = "in")
    }
  )    
  
  
  ###########################
  ##     metagenomeSeq     ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_metagenomeseq", "group2_metagenomeseq")
  
  
  data_metagenomeseq <- eventReactive(input$action_metagenomeseq,{
    run_with_tracking("action_metagenomeseq", function() {
      source("scripts/metagenomeseq.R")
      metagenomeseq_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_metagenomeseq_pvalue, group1 = input$group1_metagenomeseq, group2 = input$group2_metagenomeseq,  plot_method = input$select_metagenomeseq_plot, alpha = input$metagenomeseq_pvalue, metagenomeseq_color_palette = input$metagenomeseq_color_palette, show_plot_labels = input$show_metagenomeseq_plot_labels, plot_top_n = input$metagenomeseq_plot_top_n, plot_taxa_mode = input$metagenomeseq_plot_taxa_mode)
    })
  })
  
  output$text_metagenomeseq_level<- renderText({
    paste(data_metagenomeseq()[[1]])
  })
  
  output$metagenomeseq_table <- renderDataTable(DT::datatable((data_metagenomeseq()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_metagenomeseq_1 <- downloadHandler(
    filename = function() { 
      paste("metagenomeseq_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_metagenomeseq()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_metagenomeseq_2 <- downloadHandler(
    filename = function() { 
      paste("metagenomeseq_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_metagenomeseq()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_metagenomeseq_3 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_metagenomeseq()[[4]], file, row.names = FALSE)
    }
  )
  
  output$boxplot_metagenomeseq <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_metagenomeseq(), 5, "metagenomeseq_individual_plot_page")
  }, input$Boxplot_metagenomeseq_output_font_size) })

  output$metagenomeseq_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_metagenomeseq(), 5, "metagenomeseq_individual_plot_page")
  })
  
  
  output$download_Boxplot_metagenomeseq<- downloadHandler(
    filename = function(){
      differential_plot_filename("metagenomeseq_plot", input$select_image_type_metagenomeseq, data_metagenomeseq(), 5, "metagenomeseq_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_metagenomeseq(), 5, "metagenomeseq_individual_plot_page"), input$Boxplot_metagenomeseq_output_font_size), width = input$Boxplot_metagenomeseq_output_width, height = input$Boxplot_metagenomeseq_output_height, dpi = input$Boxplot_metagenomeseq_output_dpi, units = "in")
    }
  )    
  
  
  
  ###########################
  ##         DESeq2        ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_deseq2", "group2_deseq2")
  
  
  
  data_deseq2 <- eventReactive(input$action_deseq2,{
    run_with_tracking("action_deseq2", function() {
      source("scripts/deseq2.R")
      deseq2_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_deseq2_pvalue, group1 = input$group1_deseq2, group2 = input$group2_deseq2,  plot_method = input$select_deseq2_plot, alpha = input$deseq2_pvalue, deseq2_color_palette = input$deseq2_color_palette, show_plot_labels = input$show_deseq2_plot_labels, plot_top_n = input$deseq2_plot_top_n, plot_taxa_mode = input$deseq2_plot_taxa_mode)
    })
  })
  
  output$text_deseq2_level<- renderText({
    paste(data_deseq2()[[1]])
  })
 
  output$deseq2_table <- renderDataTable(DT::datatable((data_deseq2()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_deseq2_1 <- downloadHandler(
    filename = function() { 
      paste("deseq2_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_deseq2()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_deseq2_2 <- downloadHandler(
    filename = function() { 
      paste("deseq2_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_deseq2()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_deseq2_3 <- downloadHandler(
    filename = function() { 
      paste("deseq2_normalized_count", '.csv', sep='') },
    content = function(file){
      write.csv(data_deseq2()[[4]], file)
    }
  )
  output$download_result_deseq2_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_deseq2()[[5]], file, row.names = FALSE)
    }
  )
  output$boxplot_deseq2 <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_deseq2(), 6, "deseq2_individual_plot_page")
  }, input$Boxplot_deseq2_output_font_size) })

  output$deseq2_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_deseq2(), 6, "deseq2_individual_plot_page")
  })
  
  
  output$download_Boxplot_deseq2<- downloadHandler(
    filename = function(){
      differential_plot_filename("deseq2_plot", input$select_image_type_deseq2, data_deseq2(), 6, "deseq2_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_deseq2(), 6, "deseq2_individual_plot_page"), input$Boxplot_deseq2_output_font_size), width = input$Boxplot_deseq2_output_width, height = input$Boxplot_deseq2_output_height, dpi = input$Boxplot_deseq2_output_dpi, units = "in")
    }
  )    
  
  
  
  ###########################
  ##         LEfSe        ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_LEfSe", "group2_LEfSe")
  
  
  
  data_LEfSe <- eventReactive(input$action_LEfSe,{
    run_with_tracking("action_LEfSe", function() {
      source("scripts/LEfSe.R")
      LEfSe_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], group1 = input$group1_LEfSe, group2 = input$group2_LEfSe,  select_LEfSe_method = input$select_LEfSe_method, select_LEfSe_pvalue = input$select_LEfSe_pvalue, select_LEfSe_threshold = input$select_LEfSe_threshold, select_LEfSe_color_palette = input$select_LEfSe_color_palette)
    })
  })
  
  output$text_LEfSe_level<- renderText({
    paste(data_LEfSe()[[1]])
  })
  
  output$LEfSe_table <- renderDataTable(DT::datatable((data_LEfSe()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_LEfSe_1 <- downloadHandler(
    filename = function() { 
      paste("LEfSe_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_LEfSe()[[2]], file, row.names = FALSE)
    }
  )
  
  output$download_result_LEfSe_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_LEfSe()[[3]], file, row.names = FALSE)
    }
  )
  output$boxplot_LEfSe <- renderPlot({ md_scale_plot_text({
    data_LEfSe()[4]
  }, input$Boxplot_LEfSe_output_font_size) })
  
  
  output$download_Boxplot_LEfSe<- downloadHandler(
    filename = function(){
      paste("LEfSe_plot", input$select_image_type_LEfSe, sep="")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(data_LEfSe()[[4]], input$Boxplot_LEfSe_output_font_size), width = input$Boxplot_LEfSe_output_width, height = input$Boxplot_LEfSe_output_height, dpi = input$Boxplot_LEfSe_output_dpi, units = "in")
    }
  )  
  
  
  ###########################
  ##        MaAsLin3       ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_MaAsLin3", "group2_MaAsLin3")
  
  data_MaAsLin3 <- eventReactive(input$action_MaAsLin3,{
    run_with_tracking("action_MaAsLin3", function() {
      files_to_delete <- c(
        "www/hmp2_output",
        "www/hmp2_output.zip"
      )

      for (file in files_to_delete) {
        full_path <- file.path(getwd(), file)

        if (file.exists(full_path)) {
          unlink(full_path, recursive = TRUE, force = TRUE)
          cat("Deleted:", full_path, "\n")
        } else {
          cat("File or folder not found, skipping:", full_path, "\n")
        }
      }

      source("scripts/MaAsLin3.R")
      MaAsLin3_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], group1 = input$group1_MaAsLin3, group2 = input$group2_MaAsLin3,  select_MaAsLin3_normalization = input$select_MaAsLin3_normalization, select_MaAsLin3_transformation = input$select_MaAsLin3_transformation, select_MaAsLin3_correction = input$select_MaAsLin3_correction, select_MaAsLin3_pvalue = input$select_MaAsLin3_pvalue, output_dir = tempfile("maaslin3_", tmpdir = analysis_artifact_dir))
    })
  })
  
  output$text_MaAsLin3_level<- renderText({
    paste(data_MaAsLin3()[[1]])
  })

  
  #temp_dir <- getwd()
  zip_path <- file.path(getwd(),"/www/hmp2_output.zip")
  # Provide the ZIP file for download
  output$download_zip_MaAsLin3 <- downloadHandler(
    filename = function() {
      "Maaslin3_output.zip"
    },
    content = function(file) {
      # Copy the zip file to the location Shiny specifies
      file.copy(zip_path, file)
    },
    contentType = "application/zip"
  )

  
  ###########################
  ##      limma-voom       ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_limma", "group2_limma")
  
  
  
  data_limma <- eventReactive(input$action_limma,{
    run_with_tracking("action_limma", function() {
      source("scripts/limma.R")
      limma_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_limma_pvalue, group1 = input$group1_limma, group2 = input$group2_limma,  plot_method = input$select_limma_plot, alpha = input$limma_pvalue, limma_color_palette = input$limma_color_palette, show_plot_labels = input$show_limma_plot_labels, plot_top_n = input$limma_plot_top_n, plot_taxa_mode = input$limma_plot_taxa_mode)
    })
  })
  
  output$text_limma_level<- renderText({
    paste(data_limma()[[1]])
  })
  
  output$limma_table <- renderDataTable(DT::datatable((data_limma()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_limma_1 <- downloadHandler(
    filename = function() { 
      paste("limma_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_limma()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_limma_2 <- downloadHandler(
    filename = function() { 
      paste("limma_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_limma()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_limma_3 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_limma()[[4]], file, row.names = FALSE)
    }
  )
 
  
  output$boxplot_limma <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_limma(), 5, "limma_individual_plot_page")
  }, input$Boxplot_limma_output_font_size) })

  output$limma_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_limma(), 5, "limma_individual_plot_page")
  })
  
  
  output$download_Boxplot_limma<- downloadHandler(
    filename = function(){
      differential_plot_filename("limma_plot", input$select_image_type_limma, data_limma(), 5, "limma_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_limma(), 5, "limma_individual_plot_page"), input$Boxplot_limma_output_font_size), width = input$Boxplot_limma_output_width, height = input$Boxplot_limma_output_height, dpi = input$Boxplot_limma_output_dpi, units = "in")
    }
  )    
  
  
  
  
  ###########################
  ##         EdgeR         ##
  ###########################  
  

  
  observe_differential_condition_pair("group1_edger", "group2_edger")
  
  
  data_edger <- eventReactive(input$action_edger,{
    run_with_tracking("action_edger", function() {
      source("scripts/edger.R")
      edger_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_edger_pvalue, group1 = input$group1_edger, group2 = input$group2_edger, plot_method = input$select_edger_plot, alpha = input$edger_pvalue, edger_color_palette = input$edger_color_palette, show_plot_labels = input$show_edger_plot_labels, plot_top_n = input$edger_plot_top_n, plot_taxa_mode = input$edger_plot_taxa_mode)
    })
  })
  
  output$text_edger_level<- renderText({
    paste(data_edger()[[1]])
  })
  
  output$edger_table <- renderDataTable(DT::datatable((data_edger()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_edger_1 <- downloadHandler(
    filename = function() { 
      paste("edger_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_edger()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_edger_2 <- downloadHandler(
    filename = function() { 
      paste("edger_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_edger()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_edger_3 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_edger()[[4]], file, row.names = FALSE)
    }
  )
  
 
  output$boxplot_edger <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_edger(), 5, "edger_individual_plot_page")
  }, input$Boxplot_edger_output_font_size) })

  output$edger_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_edger(), 5, "edger_individual_plot_page")
  })
  
  
  output$download_Boxplot_edger<- downloadHandler(
    filename = function(){
      differential_plot_filename("edger_plot", input$select_image_type_edger, data_edger(), 5, "edger_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_edger(), 5, "edger_individual_plot_page"), input$Boxplot_edger_output_font_size), width = input$Boxplot_edger_output_width, height = input$Boxplot_edger_output_height, dpi = input$Boxplot_edger_output_dpi, units = "in")
    }
  )   
  
  ###########################
  ##  Kruskal-Wallis Test  ##
  ###########################  
  

  
  data_kruskal_wallis_test <- eventReactive(input$action_kruskal_wallis_test,{
    run_with_tracking("action_kruskal_wallis_test", function() {
      source("scripts/kruskal_wallis_test.R")
      kruskal_wallis_test_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_kruskal_wallis_test_pvalue, ad_hoc = input$kruskal_wallis_test_ad_hoc, plot_method = input$kruskal_wallis_test_plot, alpha = input$kruskal_wallis_test_pvalue, kruskal_wallis_test_color_palette = input$kruskal_wallis_test_color_palette, show_plot_labels = input$show_kruskal_wallis_test_plot_labels, plot_top_n = input$kruskal_wallis_test_plot_top_n, plot_taxa_mode = input$kruskal_wallis_test_plot_taxa_mode)
    })
  })
  
  output$text_kruskal_wallis_test_level<- renderText({
    paste(data_kruskal_wallis_test()[[1]])
  })
  
  output$kruskal_wallis_test_table <- renderDataTable(DT::datatable((data_kruskal_wallis_test()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_kruskal_wallis_test_1 <- downloadHandler(
    filename = function() { 
      paste("kruskal_wallis_test_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_kruskal_wallis_test()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_kruskal_wallis_test_2 <- downloadHandler(
    filename = function() { 
      paste("kruskal_wallis_test_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_kruskal_wallis_test()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_kruskal_wallis_test_3 <- downloadHandler(
    filename = function() { 
      paste("kruskal_wallis_test_relative_frequency", '.csv', sep='') },
    content = function(file){
      write.csv(data_kruskal_wallis_test()[[4]], file)
    }
  )
  output$download_result_kruskal_wallis_test_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_kruskal_wallis_test()[[5]], file, row.names = FALSE)
    }
  )
  
   output$boxplot_kruskal_wallis_test <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_kruskal_wallis_test(), 6, "kruskal_wallis_test_individual_plot_page")
  }, input$Boxplot_kruskal_wallis_test_output_font_size) })

  output$kruskal_wallis_test_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_kruskal_wallis_test(), 6, "kruskal_wallis_test_individual_plot_page")
  })
  
  
  output$download_Boxplot_kruskal_wallis_test<- downloadHandler(
    filename = function(){
      differential_plot_filename("kruskal_wallis_test_plot", input$select_image_type_kruskal_wallis_test, data_kruskal_wallis_test(), 6, "kruskal_wallis_test_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_kruskal_wallis_test(), 6, "kruskal_wallis_test_individual_plot_page"), input$Boxplot_kruskal_wallis_test_output_font_size), width = input$Boxplot_kruskal_wallis_test_output_width, height = input$Boxplot_kruskal_wallis_test_output_height, dpi = input$Boxplot_kruskal_wallis_test_output_dpi, units = "in")
    }
  ) 
  
  ###########################
  ##         ANOVA         ##
  ###########################  
  

  
  data_anova <- eventReactive(input$action_anova,{
    run_with_tracking("action_anova", function() {
      source("scripts/anova.R")
      anova_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]], index_pvalue = input$select_anova_pvalue, ad_hoc = input$anova_ad_hoc, plot_method = input$anova_plot, alpha = input$anova_pvalue, anova_color_palette = input$anova_color_palette, show_plot_labels = input$show_anova_plot_labels, plot_top_n = input$anova_plot_top_n, plot_taxa_mode = input$anova_plot_taxa_mode)
    })
  })
  
  output$text_anova_level<- renderText({
    paste(data_anova()[[1]])
  })
  
  output$anova_table <- renderDataTable(DT::datatable((data_anova()[[2]]), options = list( pageLength = 15, scrollX = TRUE)))
  
  output$download_result_anova_1 <- downloadHandler(
    filename = function() { 
      paste("anova_result_significant", '.csv', sep='') },
    content = function(file){
      write.csv(data_anova()[[2]], file, row.names = FALSE)
    }
  )
  output$download_result_anova_2 <- downloadHandler(
    filename = function() { 
      paste("anova_result_all", '.csv', sep='') },
    content = function(file){
      write.csv(data_anova()[[3]], file, row.names = FALSE)
    }
  )
  output$download_result_anova_3 <- downloadHandler(
    filename = function() { 
      paste("anova_relative_frequency", '.csv', sep='') },
    content = function(file){
      write.csv(data_anova()[[4]], file)
    }
  )
  output$download_result_anova_4 <- downloadHandler(
    filename = function() { 
      paste("total_counts_in_each_samples", '.csv', sep='') },
    content = function(file){
      write.csv(data_anova()[[5]], file, row.names = FALSE)
    }
  )
  
  
  output$boxplot_anova <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_anova(), 6, "anova_individual_plot_page")
  }, input$Boxplot_anova_output_font_size) })

  output$anova_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_anova(), 6, "anova_individual_plot_page")
  })
  
  
  output$download_Boxplot_anova<- downloadHandler(
    filename = function(){
      differential_plot_filename("anova_plot", input$select_image_type_anova, data_anova(), 6, "anova_individual_plot_page")
    },
    content = function(file){
      ggsave(file,plot = md_scale_plot_text(differential_selected_plot(data_anova(), 6, "anova_individual_plot_page"), input$Boxplot_anova_output_font_size), width = input$Boxplot_anova_output_width, height = input$Boxplot_anova_output_height, dpi = input$Boxplot_anova_output_dpi, units = "in")
    }
  )    

  ###########################
  ##   Quality control      ##
  ###########################


  data_qc <- eventReactive(input$action_qc, {
    run_with_tracking("action_qc", function() {
      raw <- if (identical(input$analysis_mode, "taxprofiler")) tp_data() else dataInput_RA_raw()
      list(
        summary  = qc_filter_summary(raw, input$qc_min_prevalence, input$qc_min_count, input$qc_min_libsize),
        filtered = qc_filter_data(raw, input$qc_min_prevalence, input$qc_min_count, input$qc_min_libsize)
      )
    })
  })
  output$qc_summary_text <- renderText({
    s <- data_qc()$summary
    paste0("Taxa: ", s$Before[1], " -> ", s$After[1],
           "  |  Samples: ", s$Before[2], " -> ", s$After[2],
           "  |  Downstream analyses currently use: ",
           if (identical(input$use_filtered_data, "yes")) "FILTERED data" else "RAW (unfiltered) data")
  })
  output$qc_summary_table <- renderDataTable(DT::datatable(data_qc()$summary, options = list(pageLength = 10, scrollX = TRUE)))
  output$qc_libsize_table <- renderDataTable(DT::datatable(data_qc()$filtered[[11]], options = list(pageLength = 15, scrollX = TRUE)))
  output$download_qc_summary <- downloadHandler(
    filename = function() "qc_filtering_summary.csv",
    content = function(file) write.csv(data_qc()$summary, file, row.names = FALSE))

  ###########################
  ##   Extensions (new)     ##
  ###########################

  # Helper: save a base-graphics plot (drawn by a closure) to the requested image format
  save_base_plot <- function(file, ext, draw_fun, width = 8, height = 6, dpi = 300) {
    width  <- suppressWarnings(as.numeric(width));  if (!is.finite(width)  || width  <= 0) width  <- 8
    height <- suppressWarnings(as.numeric(height)); if (!is.finite(height) || height <= 0) height <- 6
    dpi    <- suppressWarnings(as.numeric(dpi));    if (!is.finite(dpi)    || dpi    <= 0) dpi    <- 300
    switch(ext,
      ".pdf"  = grDevices::pdf(file, width = width, height = height),
      ".svg"  = grDevices::svg(file, width = width, height = height),
      ".png"  = grDevices::png(file, width = width, height = height, units = "in", res = dpi),
      ".bmp"  = grDevices::bmp(file, width = width, height = height, units = "in", res = dpi),
      ".tiff" = grDevices::tiff(file, width = width, height = height, units = "in", res = dpi),
      ".jpg"  = grDevices::jpeg(file, width = width, height = height, units = "in", res = dpi, quality = 100),
      ".eps"  = grDevices::postscript(file, width = width, height = height, horizontal = FALSE, onefile = FALSE, paper = "special"),
      ".ps"   = grDevices::postscript(file, width = width, height = height, horizontal = FALSE, onefile = TRUE, paper = "special"),
      grDevices::pdf(file, width = width, height = height)
    )
    on.exit(grDevices::dev.off(), add = TRUE)
    draw_fun()
  }

  ###########################
  ## Consolidated Diff. analysis ##
  ###########################
  observe({
    d <- dataInput_RA_level()
    req(input$diff_type)
    if (identical(input$diff_type, "multi")) {
      updateSelectInput(session, "diff_method",
        choices = c("Kruskal-Wallis test" = "kruskal", "ANOVA" = "anova"))
      # Multi-group has no two-group fold change - offer only the plot types that apply.
      updateRadioButtons(session, "diff_plot",
        choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Heatmap" = 4),
        selected = if (isTRUE(input$diff_plot %in% c("1", "2", "4"))) input$diff_plot else "1")
    } else {
      choices <- c("Wilcoxon Rank Sum" = "wilcox", "t-test" = "ttest")
      if (!identical(d$abundance_type, "relative")) choices <- c(choices,
        "metagenomeSeq" = "metagenomeseq", "DESeq2" = "deseq2", "Limma-Voom" = "limma",
        "edgeR" = "edger", "ANCOM-BC2" = "ancombc2", "ALDEx2" = "aldex2")
      updateSelectInput(session, "diff_method", choices = choices,
        selected = if (isTRUE(input$diff_method %in% choices)) input$diff_method else "wilcox")
      plot_choices <- c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4,
                        "log2FC bar plot" = 5, "MA plot" = 6, "Cleveland dot plot" = 7, "Manhattan plot" = 8)
      if (identical(input$diff_method, "edger")) plot_choices <- plot_choices[plot_choices != 3]
      updateRadioButtons(session, "diff_plot",
        choices = plot_choices,
        selected = if (isTRUE(input$diff_plot %in% plot_choices)) input$diff_plot else "1")
    }
  })

  observe_differential_condition_pair("group1_diff", "group2_diff")

  data_diff <- eventReactive(input$action_diff, {
    run_with_tracking("action_diff", function() {
      m   <- input$diff_method
      otu <- dataInput_RA_level()[[4]]   # taxonomic level is chosen on the Upload page
      gi  <- dataInput_RA_level()[[9]]
      ip  <- input$diff_pvalue; a <- input$diff_alpha
      g1  <- input$group1_diff; g2 <- input$group2_diff
      sl  <- isTRUE(input$diff_labels); ptn <- input$diff_top_n; ptm <- input$diff_taxa_mode; col <- input$diff_color
      pm  <- input$diff_plot
      three_tab <- m %in% c("metagenomeseq", "limma", "edger")
      pm_use <- if (m %in% c("kruskal", "anova")) { if (pm %in% c("5", "6", "7", "8")) "1" else if (identical(pm, "4")) "3" else if (identical(pm, "3")) "1" else pm } else pm
      if (identical(m, "edger")) pm_use <- if (identical(pm, "4")) "3" else if (identical(pm, "3")) "1" else pm
      res <- switch(m,
        wilcox        = { source("scripts/wilcoxtest.R"); wilcoxtest_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, wilcox_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        ttest         = { source("scripts/ttest.R"); ttest_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, ttest_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        metagenomeseq = { source("scripts/metagenomeseq.R"); metagenomeseq_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, metagenomeseq_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        deseq2        = { source("scripts/deseq2.R"); deseq2_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, deseq2_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        limma         = { source("scripts/limma.R"); limma_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, limma_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        edger         = { source("scripts/edger.R"); edger_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, edger_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        ancombc2      = { source("scripts/ancombc2.R"); ancombc2_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, ancombc2_color_palette = col, prevalence_cut = input$diff_ancombc2_prev, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        aldex2        = { source("scripts/aldex2.R"); aldex2_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, group1 = g1, group2 = g2, plot_method = pm_use, alpha = a, aldex2_color_palette = col, mc_samples = input$diff_aldex2_mc, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        kruskal       = { source("scripts/kruskal_wallis_test.R"); kruskal_wallis_test_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, ad_hoc = input$diff_adhoc, plot_method = pm_use, alpha = a, kruskal_wallis_test_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        anova         = { source("scripts/anova.R"); anova_summary(OTU_input = otu, group_index = gi, index_pvalue = ip, ad_hoc = input$diff_adhoc, plot_method = pm_use, alpha = a, anova_color_palette = col, show_plot_labels = sl, plot_top_n = ptn, plot_taxa_mode = ptm) },
        stop("Unknown method: ", m)
      )
      list(res = res, method = m, plot_idx = if (three_tab) 5L else 6L, tc_idx = if (three_tab) 4L else 5L)
    })
  })

  output$text_diff_level <- renderText({ paste(data_diff()$res[[1]]) })
  output$diff_table <- renderDataTable(DT::datatable(data_diff()$res[[2]], options = list(pageLength = 15, scrollX = TRUE)))
  output$download_diff_1 <- downloadHandler(filename = function() "differential_significant.csv",
    content = function(file) write.csv(data_diff()$res[[2]], file, row.names = FALSE))
  output$download_diff_2 <- downloadHandler(filename = function() "differential_all.csv",
    content = function(file) write.csv(data_diff()$res[[3]], file, row.names = FALSE))
  output$download_diff_3 <- downloadHandler(filename = function() "total_counts_in_each_samples.csv",
    content = function(file) write.csv(data_diff()$res[[ data_diff()$tc_idx ]], file, row.names = FALSE))
  output$boxplot_diff <- renderPlot({ md_scale_plot_text({ d <- data_diff(); differential_selected_plot(d$res, d$plot_idx, "diff_plot_page") }, input$Boxplot_diff_output_font_size) })
  output$diff_plot_page_ui <- renderUI({ d <- data_diff(); differential_individual_plot_page_ui(d$res, d$plot_idx, "diff_plot_page") })
  output$download_boxplot_diff <- downloadHandler(
    filename = function() { d <- data_diff(); differential_plot_filename("differential_plot", input$select_image_type_diff, d$res, d$plot_idx, "diff_plot_page") },
    content = function(file) { d <- data_diff(); ggsave(file, plot = md_scale_plot_text(differential_selected_plot(d$res, d$plot_idx, "diff_plot_page"), input$Boxplot_diff_output_font_size), width = input$Boxplot_diff_output_width, height = input$Boxplot_diff_output_height, dpi = input$Boxplot_diff_output_dpi, units = "in") })

  ## --- Phylogenetic diversity (UniFrac + Faith's PD + tree) ---
  data_phylo <- eventReactive(input$action_phylo, {
    run_with_tracking("action_phylo", function() {
      source("scripts/phylotree.R")
      # One-click 16S Greengenes example: auto-load the ASV table + tree if none uploaded.
      ex16 <- identical(input$analysis_mode, "s16") && identical(input$select_file_type, "example_16s")
      asv_file  <- if (!is.null(input$input_phylo_asv))  input$input_phylo_asv$datapath  else if (ex16) "www/example_data/16S_ampliseq/greengenes2/ASV_table.tsv" else NULL
      tree_file <- if (!is.null(input$input_phylo_tree)) input$input_phylo_tree$datapath else if (ex16) "www/example_data/16S_ampliseq/greengenes2/tree.nwk" else NULL
      phylotree_analysis(
        asv_file = asv_file,
        tree_file = tree_file,
        group_index = dataInput_RA_level()[[9]],
        unifrac_type = input$phylo_unifrac,
        color_palette = input$phylo_color_palette,
        permutations = input$phylo_permutations
      )
    })
  })
  output$text_phylo <- renderText({ data_phylo()$text })
  output$plot_phylo_pd <- renderPlot({ md_scale_plot_text({ data_phylo()$pd_plot }, input$phylo_pd_output_font_size) })
  output$plot_phylo_unifrac <- renderPlot({ md_scale_plot_text({ data_phylo()$unifrac_plot }, input$phylo_unifrac_output_font_size) })
  output$plot_phylo_tree <- renderPlot({
    phylo_tree_plot(data_phylo()$tree,
                    show_tip = isTRUE(input$phylo_show_tip),
                    show_support = isTRUE(input$phylo_show_support),
                    tip_size = input$phylo_tip_size,
                    layout = input$phylo_tree_layout)
  })
  output$phylo_permanova_table <- renderDataTable(DT::datatable(data_phylo()$permanova, options = list(pageLength = 15, scrollX = TRUE)))
  output$download_plot_phylo_pd <- downloadHandler(
    filename = function() paste0("phylo_faith_pd", input$select_image_type_phylo),
    content = function(file) ggsave(file, plot = md_scale_plot_text(data_phylo()$pd_plot, input$phylo_pd_output_font_size), width = input$phylo_pd_output_width, height = input$phylo_pd_output_height, dpi = input$phylo_pd_output_dpi, units = "in"))
  output$download_plot_phylo_unifrac <- downloadHandler(
    filename = function() paste0("phylo_unifrac_pcoa", input$select_image_type_phylo),
    content = function(file) ggsave(file, plot = md_scale_plot_text(data_phylo()$unifrac_plot, input$phylo_unifrac_output_font_size), width = input$phylo_unifrac_output_width, height = input$phylo_unifrac_output_height, dpi = input$phylo_unifrac_output_dpi, units = "in"))
  output$download_plot_phylo_tree <- downloadHandler(
    filename = function() paste0("phylo_tree", input$select_image_type_phylo),
    content = function(file) save_base_plot(file, input$select_image_type_phylo,
      function() phylo_tree_plot(data_phylo()$tree, show_tip = isTRUE(input$phylo_show_tip),
                                 show_support = isTRUE(input$phylo_show_support),
                                 tip_size = input$phylo_tip_size, layout = input$phylo_tree_layout),
      width = input$phylo_tree_output_width, height = input$phylo_tree_output_height, dpi = input$phylo_tree_output_dpi))
  output$download_result_phylo_pd <- downloadHandler(
    filename = function() "phylo_faith_pd.csv",
    content = function(file) write.csv(data_phylo()$pd_table, file, row.names = FALSE))
  output$download_result_phylo_permanova <- downloadHandler(
    filename = function() "phylo_permanova.csv",
    content = function(file) write.csv(data_phylo()$permanova, file, row.names = FALSE))

  ## --- 1. Co-occurrence network (NetCoMi) ---


  data_network <- eventReactive(input$action_cooccurrence_network, {
    run_with_tracking("action_cooccurrence_network", function() {
      source("scripts/cooccurrence_network.R")
      cooccurrence_network(
        OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]],
        measure = input$network_measure, n_taxa = input$network_n_taxa,
        assoc_thresh = input$network_thresh, compare_groups = as.logical(input$network_compare)
      )
    })
  })
  output$text_network <- renderText({ data_network()$text })
  network_draw <- function() cooccurrence_network_plot(
    data_network(),
    label_size = input$network_label_size, node_size = input$network_node_size,
    label_scale = isTRUE(input$network_label_scale), show_labels = isTRUE(input$network_show_labels))
  output$plot_network <- renderPlot({ network_draw() })
  output$network_hub_table <- renderDataTable(DT::datatable(data_network()$hub_table, options = list(pageLength = 15, scrollX = TRUE)))
  output$network_centrality_table <- renderDataTable(DT::datatable(data_network()$centrality, options = list(pageLength = 15, scrollX = TRUE)))
  output$network_comparison_table <- renderDataTable(DT::datatable(data_network()$comparison, options = list(pageLength = 15, scrollX = TRUE)))
  output$download_plot_network <- downloadHandler(
    filename = function() paste0("cooccurrence_network", input$select_image_type_network),
    content = function(file) {
      save_base_plot(file, input$select_image_type_network, network_draw,
                     width = input$network_output_width, height = input$network_output_height, dpi = input$network_output_dpi)
    }
  )
  output$download_result_network_hub <- downloadHandler(
    filename = function() "cooccurrence_network_hubs.csv",
    content = function(file) write.csv(data_network()$hub_table, file, row.names = FALSE))
  output$download_result_network_centrality <- downloadHandler(
    filename = function() "cooccurrence_network_centrality.csv",
    content = function(file) write.csv(data_network()$centrality, file, row.names = FALSE))
  output$download_result_network_comparison <- downloadHandler(
    filename = function() "cooccurrence_network_comparison.csv",
    content = function(file) write.csv(data_network()$comparison, file, row.names = FALSE))

  ## --- 2. ANCOM-BC2 (DESeq2-style differential abundance) ---

  observe_differential_condition_pair("group1_ancombc2", "group2_ancombc2")

  data_ancombc2 <- eventReactive(input$action_ancombc2, {
    run_with_tracking("action_ancombc2", function() {
      source("scripts/ancombc2.R")
      ancombc2_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]],
        index_pvalue = input$select_ancombc2_pvalue, group1 = input$group1_ancombc2, group2 = input$group2_ancombc2,
        plot_method = input$select_ancombc2_plot, alpha = input$ancombc2_pvalue,
        ancombc2_color_palette = input$ancombc2_color_palette, prevalence_cut = input$ancombc2_prevalence,
        show_plot_labels = input$show_ancombc2_plot_labels, plot_top_n = input$ancombc2_plot_top_n,
        plot_taxa_mode = input$ancombc2_plot_taxa_mode)
    })
  })
  output$text_ancombc2_level <- renderText({ paste(data_ancombc2()[[1]]) })
  output$ancombc2_table <- renderDataTable(DT::datatable((data_ancombc2()[[2]]), options = list(pageLength = 15, scrollX = TRUE)))
  output$download_result_ancombc2_1 <- downloadHandler(
    filename = function() "ancombc2_result_significant.csv",
    content = function(file) write.csv(data_ancombc2()[[2]], file, row.names = FALSE))
  output$download_result_ancombc2_2 <- downloadHandler(
    filename = function() "ancombc2_result_all.csv",
    content = function(file) write.csv(data_ancombc2()[[3]], file, row.names = FALSE))
  output$download_result_ancombc2_3 <- downloadHandler(
    filename = function() "ancombc2_log_relative_frequency.csv",
    content = function(file) write.csv(data_ancombc2()[[4]], file))
  output$download_result_ancombc2_4 <- downloadHandler(
    filename = function() "total_counts_in_each_samples.csv",
    content = function(file) write.csv(data_ancombc2()[[5]], file, row.names = FALSE))
  output$boxplot_ancombc2 <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_ancombc2(), 6, "ancombc2_individual_plot_page")
  }, input$Boxplot_ancombc2_output_font_size) })
  output$ancombc2_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_ancombc2(), 6, "ancombc2_individual_plot_page")
  })
  output$download_Boxplot_ancombc2 <- downloadHandler(
    filename = function() differential_plot_filename("ancombc2_plot", input$select_image_type_ancombc2, data_ancombc2(), 6, "ancombc2_individual_plot_page"),
    content = function(file) ggsave(file, plot = md_scale_plot_text(differential_selected_plot(data_ancombc2(), 6, "ancombc2_individual_plot_page"), input$Boxplot_ancombc2_output_font_size), width = input$Boxplot_ancombc2_output_width, height = input$Boxplot_ancombc2_output_height, dpi = input$Boxplot_ancombc2_output_dpi, units = "in"))

  ## --- 2b. ALDEx2 (DESeq2-style compositional DA) ---

  observe_differential_condition_pair("group1_aldex2", "group2_aldex2")

  data_aldex2 <- eventReactive(input$action_aldex2, {
    run_with_tracking("action_aldex2", function() {
      source("scripts/aldex2.R")
      aldex2_summary(OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[9]],
        index_pvalue = input$select_aldex2_pvalue, group1 = input$group1_aldex2, group2 = input$group2_aldex2,
        plot_method = input$select_aldex2_plot, alpha = input$aldex2_pvalue,
        aldex2_color_palette = input$aldex2_color_palette, mc_samples = input$aldex2_mc_samples,
        show_plot_labels = input$show_aldex2_plot_labels, plot_top_n = input$aldex2_plot_top_n,
        plot_taxa_mode = input$aldex2_plot_taxa_mode)
    })
  })
  output$text_aldex2_level <- renderText({ paste(data_aldex2()[[1]]) })
  output$aldex2_table <- renderDataTable(DT::datatable((data_aldex2()[[2]]), options = list(pageLength = 15, scrollX = TRUE)))
  output$download_result_aldex2_1 <- downloadHandler(
    filename = function() "aldex2_result_significant.csv",
    content = function(file) write.csv(data_aldex2()[[2]], file, row.names = FALSE))
  output$download_result_aldex2_2 <- downloadHandler(
    filename = function() "aldex2_result_all.csv",
    content = function(file) write.csv(data_aldex2()[[3]], file, row.names = FALSE))
  output$download_result_aldex2_3 <- downloadHandler(
    filename = function() "aldex2_log_relative_frequency.csv",
    content = function(file) write.csv(data_aldex2()[[4]], file))
  output$download_result_aldex2_4 <- downloadHandler(
    filename = function() "total_counts_in_each_samples.csv",
    content = function(file) write.csv(data_aldex2()[[5]], file, row.names = FALSE))
  output$boxplot_aldex2 <- renderPlot({ md_scale_plot_text({
    differential_selected_plot(data_aldex2(), 6, "aldex2_individual_plot_page")
  }, input$Boxplot_aldex2_output_font_size) })
  output$aldex2_individual_plot_page_ui <- renderUI({
    differential_individual_plot_page_ui(data_aldex2(), 6, "aldex2_individual_plot_page")
  })
  output$download_Boxplot_aldex2 <- downloadHandler(
    filename = function() differential_plot_filename("aldex2_plot", input$select_image_type_aldex2, data_aldex2(), 6, "aldex2_individual_plot_page"),
    content = function(file) ggsave(file, plot = md_scale_plot_text(differential_selected_plot(data_aldex2(), 6, "aldex2_individual_plot_page"), input$Boxplot_aldex2_output_font_size), width = input$Boxplot_aldex2_output_width, height = input$Boxplot_aldex2_output_height, dpi = input$Boxplot_aldex2_output_dpi, units = "in"))

  ## --- 3. microbiomeMarker ---


  ## Marker discovery uses the shared tracking and background runner.
  data_marker <- eventReactive(input$action_microbiome_marker, {
    run_with_tracking("action_microbiome_marker", function() {
      source("scripts/microbiome_marker.R")
      microbiome_marker_analysis(
        OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]],
        tax_index = dataInput_RA_level()[[8]], rank = dataInput_RA_level()[[6]],
        tax_full = dataInput_RA_level()[[12]],
        method = input$marker_method,
        lda_cutoff = input$marker_lda, pvalue = input$marker_pvalue,
        plot_taxa_mode = input$marker_taxa_mode, plot_top_n = input$marker_top_n
      )
    })
  })
  output$text_marker <- renderText({ data_marker()$text })
  output$plot_marker_ef <- renderPlot({ md_scale_plot_text({ data_marker()$ef_plot }, input$marker_output_font_size) })
  output$marker_table <- renderDataTable(DT::datatable(data_marker()$markers, options = list(pageLength = 15, scrollX = TRUE)))
  output$download_plot_marker_ef <- downloadHandler(
    filename = function() paste0("marker_effect_size", input$select_image_type_marker),
    content = function(file) ggsave(file, plot = md_scale_plot_text(data_marker()$ef_plot, input$marker_output_font_size), width = input$marker_output_width, height = input$marker_output_height, dpi = input$marker_output_dpi, units = "in"))
  output$download_result_marker <- downloadHandler(
    filename = function() "microbiome_markers.csv",
    content = function(file) write.csv(data_marker()$markers, file, row.names = FALSE))

  ## --- 4. Functional prediction (ggpicrust2) ---
  data_functional <- eventReactive(input$action_functional_prediction, {
    # Choose the abundance table here, in the main session. A background worker only
    # receives input values and plain variables (not server helper functions), so the
    # analysis below gets the resolved path. While the 16S Greengenes example is active
    # the upload box is hidden and the bundled PICRUSt2 table for the chosen Feature type
    # is used; otherwise the uploaded table.
    functional_abund_file <- functional_example_file()
    if (is.null(functional_abund_file) && !is.null(input$functional_file)) functional_abund_file <- input$functional_file$datapath
    run_with_tracking("action_functional_prediction", function() {
      source("scripts/functional_prediction.R")
      functional_prediction_analysis(
        abundance_file = functional_abund_file, group_index = dataInput_RA_level()[[7]],
        daa_method = input$functional_method, pvalue = input$functional_pvalue,
        feature_type = input$functional_feature_type
      )
    })
  })
  output$text_functional <- renderText({ data_functional()$text })
  output$plot_functional <- renderPlot({ md_scale_plot_text({ data_functional()$plot }, input$functional_output_font_size) })
  output$functional_sig_table <- renderDataTable(DT::datatable(data_functional()$significant, options = list(pageLength = 15, scrollX = TRUE)))
  output$functional_all_table <- renderDataTable(DT::datatable(data_functional()$all_results, options = list(pageLength = 15, scrollX = TRUE)))
  output$download_plot_functional <- downloadHandler(
    filename = function() paste0("functional_pathways", input$select_image_type_functional),
    content = function(file) ggsave(file, plot = md_scale_plot_text(data_functional()$plot, input$functional_output_font_size), width = input$functional_output_width, height = input$functional_output_height, dpi = input$functional_output_dpi, units = "in"))
  output$download_result_functional_sig <- downloadHandler(
    filename = function() "functional_significant.csv",
    content = function(file) write.csv(data_functional()$significant, file, row.names = FALSE))
  output$download_result_functional_all <- downloadHandler(
    filename = function() "functional_all_results.csv",
    content = function(file) write.csv(data_functional()$all_results, file, row.names = FALSE))

  ## --- 5. ML classifier (mikropml) ---


  ## ML classifier (mikropml) uses the shared tracking and background runner.
  data_ml <- eventReactive(input$action_ml_classifier, {
    run_with_tracking("action_ml_classifier", function() {
      source("scripts/ml_classifier.R")
      ml_classifier_analysis(
        OTU_input = dataInput_RA_level()[[4]], group_index = dataInput_RA_level()[[7]],
        method = input$ml_method, kfold = input$ml_kfold,
        training_frac = input$ml_training_frac, importance_method = input$ml_importance,
        importance_top_n = input$ml_importance_top_n, importance_permutations = input$ml_importance_permutations,
        max_cpus = input$ml_cpus
      )
    })
  })

  output$text_ml <- renderText({ data_ml()$text })
  output$plot_ml <- renderPlot({ md_scale_plot_text({ data_ml()$plot }, input$ml_output_font_size) })
  output$plot_ml_roc <- renderPlot({ md_scale_plot_text({ data_ml()$plot_roc }, input$ml_roc_output_font_size) })
  output$plot_ml_pr <- renderPlot({ md_scale_plot_text({ data_ml()$plot_pr }, input$ml_pr_output_font_size) })
  output$plot_ml_confusion <- renderPlot({ md_scale_plot_text({ data_ml()$plot_confusion }, input$ml_confusion_output_font_size) })
  output$plot_ml_cv <- renderPlot({ md_scale_plot_text({ data_ml()$plot_cv }, input$ml_cv_output_font_size) })
  output$ml_performance_table <- renderDataTable(DT::datatable(data_ml()$performance, options = list(pageLength = 15, scrollX = TRUE)))
  output$ml_importance_table <- renderDataTable(DT::datatable(data_ml()$importance, options = list(pageLength = 15, scrollX = TRUE)))
  # shared figure-size download helper for all ML plots
  # each ML figure tab has its own size boxes: <pfx>_output_height / _width / _dpi / _font_size
  ml_plot_dl <- function(plot_fun, base, pfx = "ml") downloadHandler(
    filename = function() paste0(base, input$select_image_type_ml),
    content = function(file) ggsave(file, plot = md_scale_plot_text(plot_fun(), input[[paste0(pfx, "_output_font_size")]]),
      width = input[[paste0(pfx, "_output_width")]], height = input[[paste0(pfx, "_output_height")]],
      dpi = input[[paste0(pfx, "_output_dpi")]], units = "in"))
  output$download_plot_ml           <- ml_plot_dl(function() data_ml()$plot,           "ml_feature_importance")
  output$download_plot_ml_roc       <- ml_plot_dl(function() data_ml()$plot_roc,        "ml_roc_curve", "ml_roc")
  output$download_plot_ml_pr        <- ml_plot_dl(function() data_ml()$plot_pr,         "ml_precision_recall", "ml_pr")
  output$download_plot_ml_confusion <- ml_plot_dl(function() data_ml()$plot_confusion,  "ml_confusion_matrix", "ml_confusion")
  output$download_plot_ml_cv        <- ml_plot_dl(function() data_ml()$plot_cv,         "ml_cross_validation", "ml_cv")
  output$download_result_ml_roc <- downloadHandler(
    filename = function() "ml_roc_data.csv",
    content = function(file) write.csv(data_ml()$roc_table, file, row.names = FALSE))
  output$download_result_ml_performance <- downloadHandler(
    filename = function() "ml_performance.csv",
    content = function(file) write.csv(data_ml()$performance, file, row.names = FALSE))
  output$download_result_ml_importance <- downloadHandler(
    filename = function() "ml_feature_importance.csv",
    content = function(file) write.csv(data_ml()$importance, file, row.names = FALSE))

  ## --- 7. Automatic taxon presence / uploaded gene pangenome ---
  data_pangenome <- eventReactive(input$action_pangenome, {
    # Separate runners prevent an independent gene upload from requiring a
    # snapshot of an unloaded taxonomy workflow in the background worker.
    if (identical(input$pangenome_source, "genes")) {
      run_with_tracking("action_pangenome", function() {
        source("scripts/pangenome.R")
        pangenome_analysis(input$pangenome_file$datapath, n_perm = md_default(input$pangenome_nperm, 100),
          orientation = md_default(input$pangenome_orientation, "features"), seed = md_default(input$pangenome_seed, 2026),
          heatmap_scope = md_default(input$pangenome_heatmap_scope, "topn"), heatmap_top_n = md_default(input$pangenome_heatmap_top_n, 50),
          sample_order = md_default(input$pangenome_sample_order, "condition"), labels = isTRUE(input$pangenome_labels))
      })
    } else {
      run_with_tracking("action_pangenome", function() {
        source("scripts/pangenome.R")
        taxon_presence_analysis(dataInput_RA_level(), n_perm = md_default(input$pangenome_nperm, 100),
          seed = md_default(input$pangenome_seed, 2026), filtered = identical(input$use_filtered_data, "yes"),
          heatmap_scope = md_default(input$pangenome_heatmap_scope, "topn"), heatmap_top_n = md_default(input$pangenome_heatmap_top_n, 50),
          sample_order = md_default(input$pangenome_sample_order, "condition"), labels = isTRUE(input$pangenome_labels))
      })
    }
  })
  output$pangenome_input_status <- renderText({
    if (identical(input$pangenome_source, "genes")) return("Gene upload: feature clusters across genomes; independent of the loaded taxonomic profile.")
    d <- tryCatch(dataInput_RA_level(), error = function(e) NULL)
    if (is.null(d)) return("Load a 16S or whole-metagenome taxonomic profile, then click Submit to generate the 0/1 matrix.")
    paste(nrow(d[[4]]), "taxa;", ncol(d[[4]]), "samples; rank:", d[[6]], ";",
      if (identical(input$use_filtered_data, "yes")) "using QC-filtered data." else "using the loaded data.")
  })
  output$text_pangenome <- renderText({ data_pangenome()$text })
  output$plot_pangenome_rare <- renderPlot({ md_scale_plot_text({ data_pangenome()$rare_plot }, input$pangenome_output_font_size) })
  output$plot_pangenome_comp <- renderPlot({ md_scale_plot_text({ data_pangenome()$comp_plot }, input$pangenome_composition_output_font_size) })
  pangenome_export_name <- function(field) {
    taxonomy <- identical(data_pangenome()$source, "taxonomy")
    if (field == "presence_absence") return(if (taxonomy) "taxon_presence_absence" else "gene_presence_absence")
    paste0(if (taxonomy) "taxon_presence" else "gene_pangenome", "_", field)
  }
  output$download_plot_pangenome_rare <- downloadHandler(
    filename = function() paste0(pangenome_export_name("accumulation"), md_default(input$select_image_type_pangenome, ".jpg")),
    content = function(file) ggsave(file, plot = md_scale_plot_text(data_pangenome()$rare_plot, input$pangenome_output_font_size), device = sub("^\\.", "", md_default(input$select_image_type_pangenome, ".jpg")),
      width = md_default(input$pangenome_output_width, 9), height = md_default(input$pangenome_output_height, 7), dpi = md_default(input$pangenome_output_dpi, 300), units = "in"))
  output$download_plot_pangenome_comp <- downloadHandler(
    filename = function() paste0(pangenome_export_name("composition"), md_default(input$select_image_type_pangenome, ".jpg")),
    content = function(file) {
      settings <- pangenome_dimensions("composition")
      ggsave(file, plot = md_scale_plot_text(data_pangenome()$comp_plot, settings$font), device = sub("^\\.", "", settings$image), width = settings$width, height = settings$height, dpi = settings$dpi, units = "in")
    })
  pangenome_tables <- c(summary = "summary", presence = "presence_absence", occupancy = "occupancy", samples = "sample_summary",
    accumulation = "accumulation", fluidity = "fluidity", pairwise = "pairwise", heaps = "heaps", parameters = "parameters")
  for (table_id in names(pangenome_tables)) local({
    id <- table_id; field <- pangenome_tables[[id]]
    output[[paste0("pangenome_", id, "_table")]] <- renderDataTable(DT::datatable(data_pangenome()[[field]], rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE)))
    output[[paste0("download_result_pangenome_", id)]] <- downloadHandler(
      filename = function() paste0(pangenome_export_name(field), ".csv"),
      content = function(file) write.csv(data_pangenome()[[field]], file, row.names = FALSE))
  })
  base::source("scripts/presence_pages_server.R", local = TRUE)

  ###########################
  ##    Bulk Download ZIP   ##
  ###########################

  as_bulk_fun <- function(value) {
    if (is.function(value)) {
      return(value)
    }

    function() value
  }

  bulk_table_item <- function(action, path, filename, data, row_names = TRUE) {
    list(
      type = "table",
      action = action,
      path = path,
      filename = as_bulk_fun(filename),
      data = data,
      row_names = row_names
    )
  }

  bulk_plot_item <- function(action, path, filename_base, plot, width, height, dpi, font_size = md_font_size_default) {
    list(
      type = "plot",
      action = action,
      path = path,
      filename_base = as_bulk_fun(filename_base),
      plot = plot,
      width = as_bulk_fun(width),
      height = as_bulk_fun(height),
      dpi = as_bulk_fun(dpi),
      font_size = as_bulk_fun(font_size)
    )
  }

  bulk_plot_pages_item <- function(action, path, filename_base, plots, width, height, dpi, font_size = md_font_size_default) {
    list(
      type = "plot_pages",
      action = action,
      path = path,
      filename_base = as_bulk_fun(filename_base),
      plots = plots,
      width = as_bulk_fun(width),
      height = as_bulk_fun(height),
      dpi = as_bulk_fun(dpi),
      font_size = as_bulk_fun(font_size)
    )
  }

  bulk_plotly_item <- function(action, path, filename_base, plot, width, height) {
    list(
      type = "plotly",
      action = action,
      path = path,
      filename_base = as_bulk_fun(filename_base),
      plot = plot,
      width = as_bulk_fun(width),
      height = as_bulk_fun(height)
    )
  }

  bulk_base_plot_item <- function(action, path, filename_base, draw) {
    list(
      type = "base_plot",
      action = action,
      path = path,
      filename_base = as_bulk_fun(filename_base),
      draw = draw   # a function that DRAWS the base-graphics plot when called
    )
  }

  bulk_maaslin3_item <- function(action, path) {
    list(
      type = "maaslin3",
      action = action,
      path = path
    )
  }

  sanitize_path_part <- function(value, fallback = "Untitled") {
    value <- paste(as.character(value), collapse = "_")
    value <- gsub("[<>:\"/\\\\|?*]+", "_", value)
    value <- gsub("[[:cntrl:]]+", "", value)
    value <- gsub("[[:space:]]+", " ", value)
    value <- trimws(value)

    if (!nzchar(value)) {
      return(fallback)
    }

    value
  }

  sanitize_filename <- function(value) {
    sanitize_path_part(value, fallback = "output")
  }

  safe_numeric_input <- function(value, fallback) {
    value <- suppressWarnings(as.numeric(value))

    if (length(value) == 0 || is.na(value[1]) || value[1] <= 0) {
      return(fallback)
    }

    value[1]
  }

  clamp_numeric <- function(value, minimum, maximum) {
    value <- safe_numeric_input(value, minimum)
    max(minimum, min(maximum, value))
  }

  bulk_count_samples <- function() {
    tryCatch({
      max(1, ncol(dataInput_RA_level()[[4]]))
    }, error = function(err) {
      1
    })
  }

  bulk_count_taxa <- function() {
    tryCatch({
      max(1, nrow(dataInput_RA_level()[[4]]))
    }, error = function(err) {
      1
    })
  }

  bulk_count_conditions <- function() {
    tryCatch({
      metadata <- dataInput_RA_level()[[7]]

      if (is.data.frame(metadata) && "Condition" %in% names(metadata)) {
        return(max(1, length(unique(metadata$Condition))))
      }

      max(1, length(dataInput_RA_level()[[10]]))
    }, error = function(err) {
      1
    })
  }

  bulk_result_rows <- function(action_id) {
    tryCatch({
      rows <- switch(
        action_id,
        action_wilcoxtest = nrow(data_wilcoxtest()[[2]]),
        action_ttest = nrow(data_ttest()[[2]]),
        action_metagenomeseq = nrow(data_metagenomeseq()[[2]]),
        action_deseq2 = nrow(data_deseq2()[[2]]),
        action_LEfSe = nrow(data_LEfSe()[[2]]),
        action_limma = nrow(data_limma()[[2]]),
        action_edger = nrow(data_edger()[[2]]),
        action_kruskal_wallis_test = nrow(data_kruskal_wallis_test()[[2]]),
        action_anova = nrow(data_anova()[[2]]),
        1
      )

      max(1, rows)
    }, error = function(err) {
      1
    })
  }

  auto_bulk_plot_dimensions <- function(item, plot_obj = NULL) {
    sample_count <- bulk_count_samples()
    taxa_count <- bulk_count_taxa()
    condition_count <- bulk_count_conditions()
    dims <- list(width = 8, height = 6, dpi = 300)

    dims <- switch(
      item$action,
      action_m1_bar_plot_group = list(
        width = clamp_numeric(4 + condition_count * 0.9, 8, 18),
        height = clamp_numeric(5 + safe_numeric_input(input$top_n_bar_plot_group, 15) * 0.28, 7, 26),
        dpi = 300
      ),
      action_m1_bar_plot_individual = list(
        width = clamp_numeric(5 + sample_count * 0.35, 10, 40),
        height = clamp_numeric(5 + safe_numeric_input(input$top_n_bar_plot_individual, 15) * 0.28, 7, 26),
        dpi = 300
      ),
      action_alpha_diversity = list(
        width = clamp_numeric(5 + condition_count * 1.1 + ifelse(identical(input$select_alpha, "8"), 4, 0), 8, 18),
        height = if (identical(input$select_alpha, "8")) 10 else 7,
        dpi = 300
      ),
      action_beta_diversity = list(
        width = clamp_numeric(8 + condition_count * 1.1, 12, 22),
        height = 7,
        dpi = 300
      ),
      action_pca = list(
        width = clamp_numeric(7 + sqrt(sample_count), 8, 18),
        height = 7,
        dpi = 300
      ),
      action_pca3d = list(
        width = clamp_numeric(7 + sqrt(sample_count), 8, 18),
        height = 7,
        dpi = 300
      ),
      action_tsne = list(
        width = clamp_numeric(7 + sqrt(sample_count), 8, 18),
        height = 7,
        dpi = 300
      ),
      action_umap = list(
        width = clamp_numeric(7 + sqrt(sample_count), 8, 18),
        height = 7,
        dpi = 300
      ),
      action_taxa_condition_based_correlation = {
        plot_dims <- tryCatch(taxa_condition_based_correlation_plot_dims(), error = function(err) list(width = 1100, height = 1000))
        list(
          width = clamp_numeric(plot_dims$width / 100, 9, 32),
          height = clamp_numeric(plot_dims$height / 100, 8, 32),
          dpi = 300
        )
      },
      action_samples_based_correlation = list(
        width = clamp_numeric(8 + sample_count * 0.15, 10, 32),
        height = clamp_numeric(8 + sample_count * 0.15, 10, 32),
        dpi = 300
      ),
      action_heatmap = list(
        width = clamp_numeric(6 + sample_count * 0.28, 10, 35),
        height = clamp_numeric(6 + length(data_heatmap()$taxa) * 0.16, 8, 40),
        dpi = 300
      ),
      action_wilcoxtest = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_ttest = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_metagenomeseq = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_deseq2 = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_LEfSe = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_limma = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_edger = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 28),
        height = clamp_numeric(6 + bulk_result_rows(item$action) * 0.28, 8, 40),
        dpi = 300
      ),
      action_kruskal_wallis_test = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 30),
        height = clamp_numeric(7 + bulk_result_rows(item$action) * 0.3, 10, 45),
        dpi = 300
      ),
      action_anova = list(
        width = clamp_numeric(8 + sample_count * 0.18, 8, 30),
        height = clamp_numeric(7 + bulk_result_rows(item$action) * 0.3, 10, 45),
        dpi = 300
      ),
      action_taxa_condition_based_correlation = list(
        width = clamp_numeric(6 + taxa_count * 0.22, 8, 40),
        height = clamp_numeric(6 + taxa_count * 0.22, 8, 40),
        dpi = 300
      ),
      action_samples_based_correlation = list(
        width = clamp_numeric(6 + sample_count * 0.22, 8, 40),
        height = clamp_numeric(6 + sample_count * 0.22, 8, 40),
        dpi = 300
      ),
      action_phylo = list(
        width = clamp_numeric(9 + taxa_count * 0.02, 9, 22),
        height = clamp_numeric(8 + taxa_count * 0.02, 8, 22),
        dpi = 300
      ),
      action_cooccurrence_network = list(
        width = clamp_numeric(9 + taxa_count * 0.05, 9, 26),
        height = clamp_numeric(9 + taxa_count * 0.05, 9, 26),
        dpi = 300
      ),
      dims
    )

    if (is.function(item$width)) dims$width <- max(dims$width, safe_numeric_input(item$width(), dims$width))
    if (is.function(item$height)) dims$height <- max(dims$height, safe_numeric_input(item$height(), dims$height))
    dims$width <- clamp_numeric(dims$width, 4, 50)
    dims$height <- clamp_numeric(dims$height, 4, 50)
    dims$dpi <- bulk_dpi()
    dims
  }

  bulk_pca3d_static_plot <- function() {
    pca3d_data <- data_pca3d_table()[[2]]
    required_columns <- c("Samples", "PC1", "PC2", "PC3", "Condition")
    missing_columns <- setdiff(required_columns, names(pca3d_data))

    if (length(missing_columns)) {
      stop("PCA-3D result is missing columns: ", paste(missing_columns, collapse = ", "))
    }

    condition_values <- unique(pca3d_data$Condition)
    condition_values <- condition_values[!is.na(condition_values)]
    palette_name <- default_if_missing(input$select_pca3d_color_palette, "RdYlBu")

    if (!palette_name %in% rownames(RColorBrewer::brewer.pal.info)) {
      palette_name <- "RdYlBu"
    }

    max_colors <- RColorBrewer::brewer.pal.info[palette_name, "maxcolors"]
    base_colors <- RColorBrewer::brewer.pal(
      min(max_colors, max(3, min(max_colors, length(condition_values)))),
      palette_name
    )
    colors <- colorRampPalette(base_colors)(max(1, length(condition_values)))

    ggplot2::ggplot(
      pca3d_data,
      ggplot2::aes(x = PC1, y = PC2, color = Condition, size = PC3)
    ) +
      ggplot2::geom_point(alpha = 0.9) +
      ggplot2::scale_color_manual(values = colors) +
      ggplot2::scale_size_continuous(range = c(2.5, 8)) +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = "PCA-3D",
        subtitle = "Static export: PC1 vs PC2 with PC3 encoded by point size",
        x = "PC1",
        y = "PC2",
        color = "Condition",
        size = "PC3"
      )
  }

  # Map a bulk item's legacy path (Group, Submenu, Leaf) to the folder used in the ZIP:
  # the current menu name + submenu, with the trailing plot/table "leaf" dropped so a tab's
  # plots and tables land in the SAME folder.
  bulk_folder <- function(path) {
    path <- as.character(path)
    if (length(path) >= 2) path <- path[seq_len(length(path) - 1L)]
    main <- if (length(path) >= 1) path[1] else ""
    sub  <- if (length(path) >= 2) path[2] else NA_character_
    if (identical(main, "Extensions")) {
      main <- switch(if (is.na(sub)) "" else sub,
        "Co-occurrence network" = "Correlation",
        "Marker discovery"      = "Marker & Functional",
        "Functional prediction" = "Marker & Functional",
        "ML classifier"         = "ML classifier",
        "Pangenome"             = "Pangenome",
        main)
    } else if (identical(main, "Differential abundance")) {
      main <- if (!is.na(sub) && sub %in% c("LEfSe", "MaAsLin3")) "Effect size & multivariable" else "Differential analysis"
    }
    parts <- c(main, sub)
    parts <- parts[!is.na(parts) & nzchar(parts)]
    parts[!duplicated(parts)]
  }

  bulk_path <- function(root, path, filename) {
    safe_parts <- vapply(path, sanitize_path_part, character(1))
    dir_path <- do.call(file.path, c(list(root), as.list(safe_parts)))
    dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
    file.path(dir_path, sanitize_filename(filename))
  }

  relative_path_parts <- function(relative_path) {
    dir_part <- dirname(relative_path)

    if (identical(dir_part, ".") || !nzchar(dir_part)) {
      return(character(0))
    }

    unlist(strsplit(dir_part, "[/\\\\]"), use.names = FALSE)
  }

  write_bulk_table <- function(value, file, row_names) {
    if (is.null(value)) {
      stop("No table data is available.")
    }

    if (!is.data.frame(value)) {
      value <- as.data.frame(value)
    }

    utils::write.csv(value, file, row.names = isTRUE(row_names))
  }

  write_bulk_zip <- function(zip_file, archive_root, temp_root) {
    if (!requireNamespace("zip", quietly = TRUE)) {
      stop("The zip package is required to create the bulk download.")
    }

    export_folder <- basename(archive_root)
    zip_args <- list(
      zipfile = zip_file,
      files = export_folder,
      recurse = TRUE,
      root = temp_root
    )

    if ("include_directories" %in% names(formals(zip::zipr))) {
      zip_args$include_directories <- TRUE
    }

    do.call(zip::zipr, zip_args)
  }

  bulk_item_font <- function(item) {
    if (is.function(item$font_size)) tryCatch(item$font_size(), error = function(e) md_font_size_default) else md_font_size_default
  }

  save_bulk_item <- function(item, root, image_ext) {
    folder <- bulk_folder(item$path)
    if (identical(item$type, "table")) {
      output_file <- bulk_path(root, folder, item$filename())
      write_bulk_table(item$data(), output_file, item$row_names)
      return(character(0))
    }

    if (identical(item$type, "plot")) {
      plot_obj <- md_scale_plot_text(item$plot(), bulk_item_font(item))
      plot_dims <- auto_bulk_plot_dimensions(item, plot_obj)
      output_file <- bulk_path(root, folder, paste0(item$filename_base(), image_ext))
      ggsave(
        output_file,
        plot = plot_obj,
        width = plot_dims$width,
        height = plot_dims$height,
        dpi = plot_dims$dpi,
        units = "in"
      )
      return(character(0))
    }

    if (identical(item$type, "base_plot")) {
      plot_dims <- auto_bulk_plot_dimensions(item)
      output_file <- bulk_path(root, folder, paste0(item$filename_base(), image_ext))
      save_base_plot(output_file, image_ext, item$draw,
                     width = plot_dims$width, height = plot_dims$height, dpi = plot_dims$dpi)
      return(character(0))
    }

    if (identical(item$type, "plot_pages")) {
      plot_pages <- md_scale_plot_text(item$plots(), bulk_item_font(item))

      if (inherits(plot_pages, "ggplot")) {
        plot_pages <- list(plot_pages)
      }

      if (!is.list(plot_pages) || !length(plot_pages)) {
        stop("No plot pages are available.")
      }

      plot_dims <- auto_bulk_plot_dimensions(item)

      page_warnings <- character()
      for (page_index in seq_along(plot_pages)) {
        filename_suffix <- if (length(plot_pages) > 1) {
          paste0("_page_", sprintf("%02d", page_index))
        } else {
          ""
        }

        output_file <- bulk_path(root, folder, paste0(item$filename_base(), filename_suffix, image_ext))
        page_error <- tryCatch({ ggsave(
          output_file,
          plot = plot_pages[[page_index]],
          width = plot_dims$width,
          height = plot_dims$height,
          dpi = plot_dims$dpi,
          units = "in"
        ); NULL }, error = function(error) {
          if (file.exists(output_file)) unlink(output_file)
          paste(basename(output_file), "could not be exported:", conditionMessage(error))
        })
        page_warnings <- c(page_warnings, page_error)
      }

      return(page_warnings)
    }

    if (identical(item$type, "plotly")) {
      plotly_format <- switch(
        tolower(image_ext),
        ".jpg" = "jpeg",
        ".jpeg" = "jpeg",
        ".png" = "png",
        ".pdf" = "pdf",
        ".svg" = "svg",
        ".eps" = "eps",
        NULL
      )

      if (is.null(plotly_format)) {
        stop("Plotly image export does not support ", image_ext, " format.")
      }

      if (!requireNamespace("plotly", quietly = TRUE)) {
        stop("The plotly package is not available for static image export.")
      }

      plot_dims <- auto_bulk_plot_dimensions(item)
      output_file <- bulk_path(root, folder, paste0(item$filename_base(), image_ext))
      plotly::save_image(
        item$plot(),
        file = output_file,
        format = plotly_format,
        width = round(plot_dims$width * 100),
        height = round(plot_dims$height * 100)
      )
      return(character(0))
    }

    if (identical(item$type, "maaslin3")) {
      result <- data_MaAsLin3()
      output_dir <- result$output_dir

      if (is.null(output_dir) || is.na(output_dir) || !dir.exists(output_dir)) {
        return("MaAsLin3 output directory was not available.")
      }

      warnings <- character(0)
      output_zip <- result$output_zip

      # Include ONLY the single MaAsLin3 output ZIP (it already bundles every table and figure).
      if (!is.null(output_zip) && length(output_zip) && !is.na(output_zip) && file.exists(output_zip)) {
        output_file <- bulk_path(root, folder, "Maaslin3_output.zip")
        file.copy(output_zip, output_file, overwrite = TRUE)
      } else {
        fallback_zip <- file.path(dirname(output_dir), paste0(basename(output_dir), ".zip"))

        if (file.exists(fallback_zip)) {
          output_file <- bulk_path(root, folder, "Maaslin3_output.zip")
          file.copy(fallback_zip, output_file, overwrite = TRUE)
        } else {
          warnings <- c(warnings, "MaAsLin3 ZIP file was not available for inclusion in the bulk download.")
        }
      }

      return(warnings)
    }

    paste("Unsupported bulk item type:", item$type)
  }

  base::source("scripts/bulk_plot_views_server.R", local = TRUE)

  bulk_result_items <- function() {
    alpha_methods <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson", "Fisher", "All_Combined")
    alpha_index <- suppressWarnings(as.integer(default_if_missing(input$select_alpha, 1)))

    if (!length(alpha_index) || is.na(alpha_index) || alpha_index < 1 || alpha_index > length(alpha_methods)) {
      alpha_index <- 1
    }

    alpha_method <- alpha_methods[alpha_index]

    if (is.na(alpha_method)) {
      alpha_method <- "Alpha"
    }

    items <- list(
      bulk_table_item("action_level", c("Upload files", "Taxonomy table"), "taxonomy_table.csv", function() dataInput_RA_level()[[4]], row_names = TRUE),
      bulk_table_item("action_level", c("Upload files", "Metadata table"), "metadata_table.csv", function() dataInput_RA_level()[[7]], row_names = TRUE),
      bulk_table_item("action_level", c("Upload files", "No. of conditions"), "conditions_table.csv", function() dataInput_RA_level()[[10]], row_names = TRUE),
      bulk_table_item("action_level", c("Upload files", "Counts in samples"), "count_table.csv", function() dataInput_RA_level()[[11]], row_names = FALSE),

      bulk_table_item("action_qc", c("Quality control", "Filter summary"), "qc_filter_summary.csv", function() data_qc()$summary, row_names = FALSE),
      bulk_table_item("action_qc", c("Quality control", "Library sizes"), "qc_library_sizes.csv", function() data_qc()$filtered[[11]], row_names = FALSE),

      bulk_plot_item("action_m1_bar_plot_group", c("Distribution", "Group", "Plot"), function() paste0("Bar_Plot_Group_Top_", input$top_n_bar_plot_group, "_", dataInput_RA_level()[[6]]), function() data_bar_plot_group(), function() input$bar_plot_group_output_width, function() input$bar_plot_group_output_height, function() input$bar_plot_group_output_dpi, font_size = function() input$bar_plot_group_output_font_size),
      bulk_plot_item("action_m1_bar_plot_individual", c("Distribution", "Individual", "Plot"), function() paste0("Bar_Plot_Individual_Top_", input$top_n_bar_plot_individual, "_", dataInput_RA_level()[[6]]), function() data_bar_plot_individual(), function() input$bar_plot_individual_output_width, function() input$bar_plot_individual_output_height, function() input$bar_plot_individual_output_dpi, font_size = function() input$bar_plot_individual_output_font_size),

      bulk_plot_item("action_alpha_diversity", c("Diversity", "Alpha", "Alpha diversity plot"), function() paste0("Alpha_Diversity_", alpha_method, "_index"), function() data_Alpha_Div_plot()[[1]], function() input$Boxplot_alpha_div_output_width, function() input$Boxplot_alpha_div_output_height, function() input$Boxplot_alpha_div_output_dpi, font_size = function() input$Boxplot_alpha_div_output_font_size),
      bulk_table_item("action_alpha_diversity", c("Diversity", "Alpha", "Summary Table"), "Alpha_diversity_result.csv", function() data_Alpha_Div_plot()[[2]], row_names = TRUE),

      bulk_plot_item("action_beta_diversity", c("Diversity", "Beta", "Beta diversity Plot"), function() paste0("Beta_Diversity_", input$select_beta, "_", input$select_method), function() data_Beta_Div_plot()[[1]], function() input$Boxplot_beta_div_output_width, function() input$Boxplot_beta_div_output_height, function() input$Boxplot_beta_div_output_dpi, font_size = function() input$Boxplot_beta_div_output_font_size),
      bulk_table_item("action_beta_diversity", c("Diversity", "Beta", "Summary Table"), "Beta_diversity_result.csv", function() data_Beta_Div_plot()[[2]], row_names = TRUE),
      bulk_table_item("action_beta_diversity", c("Diversity", "Beta", "Adonis Table"), "Beta_diversity_adonis_result.csv", function() data_Beta_Div_plot()[[3]], row_names = TRUE),

      bulk_plot_item("action_phylo", c("Diversity", "Phylogenetic", "Faith PD plot"), "phylo_faith_pd", function() data_phylo()$pd_plot, function() input$phylo_pd_output_width, function() input$phylo_pd_output_height, function() input$phylo_pd_output_dpi, font_size = function() input$phylo_pd_output_font_size),
      bulk_plot_item("action_phylo", c("Diversity", "Phylogenetic", "UniFrac plot"), "phylo_unifrac_pcoa", function() data_phylo()$unifrac_plot, function() input$phylo_unifrac_output_width, function() input$phylo_unifrac_output_height, function() input$phylo_unifrac_output_dpi, font_size = function() input$phylo_unifrac_output_font_size),
      bulk_base_plot_item("action_phylo", c("Diversity", "Phylogenetic", "Tree plot"), "phylo_tree", function() phylo_tree_plot(data_phylo()$tree, show_tip = isTRUE(input$phylo_show_tip), show_support = isTRUE(input$phylo_show_support), tip_size = input$phylo_tip_size, layout = input$phylo_tree_layout)),
      bulk_table_item("action_phylo", c("Diversity", "Phylogenetic", "Faith PD table"), "phylo_faith_pd.csv", function() data_phylo()$pd_table, row_names = FALSE),
      bulk_table_item("action_phylo", c("Diversity", "Phylogenetic", "PERMANOVA"), "phylo_permanova.csv", function() data_phylo()$permanova, row_names = FALSE),

      bulk_plot_item("action_pca", c("Dimension reduction", "PCA-2D", "PCA 2D Plot"), "PCA_plot", function() data_pca_plot()[[1]], function() input$pca_plot_output_width, function() input$pca_plot_output_height, function() input$pca_plot_output_dpi, font_size = function() input$pca_plot_output_font_size),
      bulk_table_item("action_pca", c("Dimension reduction", "PCA-2D", "Summary Table"), "pca_result.csv", function() data_pca_plot()[[2]], row_names = TRUE),
      bulk_plot_item("action_pca3d", c("Dimension reduction", "PCA-3D", "PCA 3D Plot"), "PCA3D_plot", function() bulk_pca3d_static_plot(), 8, 7, 300),
      bulk_table_item("action_pca3d", c("Dimension reduction", "PCA-3D", "Summary Table"), "pca3d_result.csv", function() data_pca3d_table()[[2]], row_names = TRUE),
      bulk_plot_item("action_tsne", c("Dimension reduction", "t-SNE", "t-SNE Plot"), function() paste0("tsne_plot_", input$select_tsne_method), function() data_tsne_table()[[1]], function() input$tsne_plot_output_width, function() input$tsne_plot_output_height, function() input$tsne_plot_output_dpi, font_size = function() input$tsne_plot_output_font_size),
      bulk_table_item("action_tsne", c("Dimension reduction", "t-SNE", "Summary Table"), function() paste0("tsne_result_", input$select_tsne_method, ".csv"), function() data_tsne_table()[[2]], row_names = TRUE),
      bulk_plot_item("action_umap", c("Dimension reduction", "UMAP", "UMAP Plot"), function() paste0("umap_plot_", input$select_umap_method), function() data_umap_table()[[1]], function() input$umap_plot_output_width, function() input$umap_plot_output_height, function() input$umap_plot_output_dpi, font_size = function() input$umap_plot_output_font_size),
      bulk_table_item("action_umap", c("Dimension reduction", "UMAP", "Summary Table based on condition"), function() paste0("umap_result_based_on_condition_", input$select_umap_method, ".csv"), function() data_umap_table()[[2]], row_names = TRUE),
      bulk_table_item("action_umap", c("Dimension reduction", "UMAP", "Summary Table based on cluster"), function() paste0("umap_result_based_on_cluster_", input$select_umap_method, ".csv"), function() data_umap_table()[[3]], row_names = TRUE),

      bulk_plot_item("action_taxa_condition_based_correlation", c("Correlation", "Taxa-based", "Correlation plot"), function() paste0("taxa_condition_based_correlation_plot_", input$select_taxa_condition_based_correlation_method), function() data_taxa_condition_based_correlation_table()[[1]], function() input$taxa_condition_based_correlation_output_width, function() input$taxa_condition_based_correlation_output_height, function() input$taxa_condition_based_correlation_output_dpi, font_size = function() input$taxa_condition_based_correlation_output_font_size),
      bulk_table_item("action_taxa_condition_based_correlation", c("Correlation", "Taxa-based", "Summary Table"), function() paste0("taxa_condition_based_correlation_result_", input$select_taxa_condition_based_correlation_method, ".csv"), function() data_taxa_condition_based_correlation_table()[[2]], row_names = TRUE),
      bulk_plot_item("action_samples_based_correlation", c("Correlation", "Sample-based", "Correlation plot"), function() paste0("samples_based_correlation_plot_", input$select_samples_based_correlation_method), function() data_samples_based_correlation_table()[[1]], function() input$samples_based_correlation_output_width, function() input$samples_based_correlation_output_height, function() input$samples_based_correlation_output_dpi, font_size = function() input$samples_based_correlation_output_font_size),
      bulk_table_item("action_samples_based_correlation", c("Correlation", "Sample-based", "Summary Table"), function() paste0("samples_based_correlation_result_", input$select_samples_based_correlation_method, ".csv"), function() data_samples_based_correlation_table()[[2]], row_names = TRUE),

      bulk_plot_item("action_heatmap", c("Heatmap", "Heatmap", "Plot"), "Heatmap", function() data_heatmap()[[2]], function() input$heatmap_output_width, function() input$heatmap_output_height, function() input$heatmap_output_dpi),

      bulk_table_item("action_wilcoxtest", c("Differential abundance", "Wilcoxon Rank Sum test", "Summary Table"), "wilcoxtest_result_significant.csv", function() data_wilcoxtest()[[2]], row_names = FALSE),
      bulk_table_item("action_wilcoxtest", c("Differential abundance", "Wilcoxon Rank Sum test", "Summary Table"), "wilcoxtest_result_all.csv", function() data_wilcoxtest()[[3]], row_names = FALSE),
      bulk_table_item("action_wilcoxtest", c("Differential abundance", "Wilcoxon Rank Sum test", "Summary Table"), "wilcoxtest_relative_frequency.csv", function() data_wilcoxtest()[[4]], row_names = TRUE),
      bulk_table_item("action_wilcoxtest", c("Differential abundance", "Wilcoxon Rank Sum test", "Summary Table"), "total_counts_in_each_samples.csv", function() data_wilcoxtest()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_wilcoxtest", c("Differential abundance", "Wilcoxon Rank Sum test", "Plot"), "wilcoxtest_plot", function() differential_plot_pages(data_wilcoxtest(), 6), function() input$Boxplot_wilcoxtest_output_width, function() input$Boxplot_wilcoxtest_output_height, function() input$Boxplot_wilcoxtest_output_dpi, font_size = function() input$Boxplot_wilcoxtest_output_font_size),

      bulk_table_item("action_ttest", c("Differential abundance", "t-test", "Summary Table"), "ttest_result_significant.csv", function() data_ttest()[[2]], row_names = FALSE),
      bulk_table_item("action_ttest", c("Differential abundance", "t-test", "Summary Table"), "ttest_result_all.csv", function() data_ttest()[[3]], row_names = FALSE),
      bulk_table_item("action_ttest", c("Differential abundance", "t-test", "Summary Table"), "ttest_relative_frequency.csv", function() data_ttest()[[4]], row_names = TRUE),
      bulk_table_item("action_ttest", c("Differential abundance", "t-test", "Summary Table"), "total_counts_in_each_samples.csv", function() data_ttest()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_ttest", c("Differential abundance", "t-test", "Plot"), "ttest_plot", function() differential_plot_pages(data_ttest(), 6), function() input$Boxplot_ttest_output_width, function() input$Boxplot_ttest_output_height, function() input$Boxplot_ttest_output_dpi, font_size = function() input$Boxplot_ttest_output_font_size),

      bulk_table_item("action_metagenomeseq", c("Differential abundance", "metagenomeSeq", "Summary Table"), "metagenomeseq_result_significant.csv", function() data_metagenomeseq()[[2]], row_names = FALSE),
      bulk_table_item("action_metagenomeseq", c("Differential abundance", "metagenomeSeq", "Summary Table"), "metagenomeseq_result_all.csv", function() data_metagenomeseq()[[3]], row_names = FALSE),
      bulk_table_item("action_metagenomeseq", c("Differential abundance", "metagenomeSeq", "Summary Table"), "total_counts_in_each_samples.csv", function() data_metagenomeseq()[[4]], row_names = FALSE),
      bulk_plot_pages_item("action_metagenomeseq", c("Differential abundance", "metagenomeSeq", "Plot"), "metagenomeseq_plot", function() differential_plot_pages(data_metagenomeseq(), 5), function() input$Boxplot_metagenomeseq_output_width, function() input$Boxplot_metagenomeseq_output_height, function() input$Boxplot_metagenomeseq_output_dpi, font_size = function() input$Boxplot_metagenomeseq_output_font_size),

      bulk_table_item("action_deseq2", c("Differential abundance", "DESeq2", "Summary Table"), "deseq2_result_significant.csv", function() data_deseq2()[[2]], row_names = FALSE),
      bulk_table_item("action_deseq2", c("Differential abundance", "DESeq2", "Summary Table"), "deseq2_result_all.csv", function() data_deseq2()[[3]], row_names = FALSE),
      bulk_table_item("action_deseq2", c("Differential abundance", "DESeq2", "Summary Table"), "deseq2_normalized_count.csv", function() data_deseq2()[[4]], row_names = TRUE),
      bulk_table_item("action_deseq2", c("Differential abundance", "DESeq2", "Summary Table"), "total_counts_in_each_samples.csv", function() data_deseq2()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_deseq2", c("Differential abundance", "DESeq2", "Plot"), "deseq2_plot", function() differential_plot_pages(data_deseq2(), 6), function() input$Boxplot_deseq2_output_width, function() input$Boxplot_deseq2_output_height, function() input$Boxplot_deseq2_output_dpi, font_size = function() input$Boxplot_deseq2_output_font_size),

      bulk_table_item("action_LEfSe", c("Differential abundance", "LEfSe", "Summary Table"), "LEfSe_result_significant.csv", function() data_LEfSe()[[2]], row_names = FALSE),
      bulk_table_item("action_LEfSe", c("Differential abundance", "LEfSe", "Summary Table"), "total_counts_in_each_samples.csv", function() data_LEfSe()[[3]], row_names = FALSE),
      bulk_plot_item("action_LEfSe", c("Differential abundance", "LEfSe", "Plot"), "LEfSe_plot", function() data_LEfSe()[[4]], function() input$Boxplot_LEfSe_output_width, function() input$Boxplot_LEfSe_output_height, function() input$Boxplot_LEfSe_output_dpi, font_size = function() input$Boxplot_LEfSe_output_font_size),

      bulk_maaslin3_item("action_MaAsLin3", c("Differential abundance", "MaAsLin3", "Results")),

      bulk_table_item("action_limma", c("Differential abundance", "Limma-Voom", "Summary Table"), "limma_result_significant.csv", function() data_limma()[[2]], row_names = FALSE),
      bulk_table_item("action_limma", c("Differential abundance", "Limma-Voom", "Summary Table"), "limma_result_all.csv", function() data_limma()[[3]], row_names = FALSE),
      bulk_table_item("action_limma", c("Differential abundance", "Limma-Voom", "Summary Table"), "total_counts_in_each_samples.csv", function() data_limma()[[4]], row_names = FALSE),
      bulk_plot_pages_item("action_limma", c("Differential abundance", "Limma-Voom", "Plot"), "limma_plot", function() differential_plot_pages(data_limma(), 5), function() input$Boxplot_limma_output_width, function() input$Boxplot_limma_output_height, function() input$Boxplot_limma_output_dpi, font_size = function() input$Boxplot_limma_output_font_size),

      bulk_table_item("action_edger", c("Differential abundance", "edgeR", "Summary Table"), "edger_result_significant.csv", function() data_edger()[[2]], row_names = FALSE),
      bulk_table_item("action_edger", c("Differential abundance", "edgeR", "Summary Table"), "edger_result_all.csv", function() data_edger()[[3]], row_names = FALSE),
      bulk_table_item("action_edger", c("Differential abundance", "edgeR", "Summary Table"), "total_counts_in_each_samples.csv", function() data_edger()[[4]], row_names = FALSE),
      bulk_plot_pages_item("action_edger", c("Differential abundance", "edgeR", "Plot"), "edger_plot", function() differential_plot_pages(data_edger(), 5), function() input$Boxplot_edger_output_width, function() input$Boxplot_edger_output_height, function() input$Boxplot_edger_output_dpi, font_size = function() input$Boxplot_edger_output_font_size),

      bulk_table_item("action_kruskal_wallis_test", c("Differential abundance", "Kruskal-Wallis test", "Summary Table"), "kruskal_wallis_test_result_significant.csv", function() data_kruskal_wallis_test()[[2]], row_names = FALSE),
      bulk_table_item("action_kruskal_wallis_test", c("Differential abundance", "Kruskal-Wallis test", "Summary Table"), "kruskal_wallis_test_result_all.csv", function() data_kruskal_wallis_test()[[3]], row_names = FALSE),
      bulk_table_item("action_kruskal_wallis_test", c("Differential abundance", "Kruskal-Wallis test", "Summary Table"), "kruskal_wallis_test_relative_frequency.csv", function() data_kruskal_wallis_test()[[4]], row_names = TRUE),
      bulk_table_item("action_kruskal_wallis_test", c("Differential abundance", "Kruskal-Wallis test", "Summary Table"), "total_counts_in_each_samples.csv", function() data_kruskal_wallis_test()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_kruskal_wallis_test", c("Differential abundance", "Kruskal-Wallis test", "Plot"), "kruskal_wallis_test_plot", function() differential_plot_pages(data_kruskal_wallis_test(), 6), function() input$Boxplot_kruskal_wallis_test_output_width, function() input$Boxplot_kruskal_wallis_test_output_height, function() input$Boxplot_kruskal_wallis_test_output_dpi, font_size = function() input$Boxplot_kruskal_wallis_test_output_font_size),

      bulk_table_item("action_anova", c("Differential abundance", "ANOVA", "Summary Table"), "anova_result_significant.csv", function() data_anova()[[2]], row_names = FALSE),
      bulk_table_item("action_anova", c("Differential abundance", "ANOVA", "Summary Table"), "anova_result_all.csv", function() data_anova()[[3]], row_names = FALSE),
      bulk_table_item("action_anova", c("Differential abundance", "ANOVA", "Summary Table"), "anova_relative_frequency.csv", function() data_anova()[[4]], row_names = TRUE),
      bulk_table_item("action_anova", c("Differential abundance", "ANOVA", "Summary Table"), "total_counts_in_each_samples.csv", function() data_anova()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_anova", c("Differential abundance", "ANOVA", "Plot"), "anova_plot", function() differential_plot_pages(data_anova(), 6), function() input$Boxplot_anova_output_width, function() input$Boxplot_anova_output_height, function() input$Boxplot_anova_output_dpi, font_size = function() input$Boxplot_anova_output_font_size),

      bulk_base_plot_item("action_cooccurrence_network", c("Extensions", "Co-occurrence network", "Network plot"), "cooccurrence_network", function() network_draw()),
      bulk_table_item("action_cooccurrence_network", c("Extensions", "Co-occurrence network", "Hub taxa"), "cooccurrence_network_hubs.csv", function() data_network()$hub_table, row_names = FALSE),
      bulk_table_item("action_cooccurrence_network", c("Extensions", "Co-occurrence network", "Centrality"), "cooccurrence_network_centrality.csv", function() data_network()$centrality, row_names = FALSE),
      bulk_table_item("action_cooccurrence_network", c("Extensions", "Co-occurrence network", "Comparison"), "cooccurrence_network_comparison.csv", function() data_network()$comparison, row_names = FALSE),

      bulk_table_item("action_ancombc2", c("Differential abundance", "ANCOM-BC2", "Summary Table"), "ancombc2_result_significant.csv", function() data_ancombc2()[[2]], row_names = FALSE),
      bulk_table_item("action_ancombc2", c("Differential abundance", "ANCOM-BC2", "Summary Table"), "ancombc2_result_all.csv", function() data_ancombc2()[[3]], row_names = FALSE),
      bulk_table_item("action_ancombc2", c("Differential abundance", "ANCOM-BC2", "Summary Table"), "total_counts_in_each_samples.csv", function() data_ancombc2()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_ancombc2", c("Differential abundance", "ANCOM-BC2", "Plot"), "ancombc2_plot", function() differential_plot_pages(data_ancombc2(), 6), function() input$Boxplot_ancombc2_output_width, function() input$Boxplot_ancombc2_output_height, function() input$Boxplot_ancombc2_output_dpi, font_size = function() input$Boxplot_ancombc2_output_font_size),

      bulk_table_item("action_aldex2", c("Differential abundance", "ALDEx2", "Summary Table"), "aldex2_result_significant.csv", function() data_aldex2()[[2]], row_names = FALSE),
      bulk_table_item("action_aldex2", c("Differential abundance", "ALDEx2", "Summary Table"), "aldex2_result_all.csv", function() data_aldex2()[[3]], row_names = FALSE),
      bulk_table_item("action_aldex2", c("Differential abundance", "ALDEx2", "Summary Table"), "total_counts_in_each_samples.csv", function() data_aldex2()[[5]], row_names = FALSE),
      bulk_plot_pages_item("action_aldex2", c("Differential abundance", "ALDEx2", "Plot"), "aldex2_plot", function() differential_plot_pages(data_aldex2(), 6), function() input$Boxplot_aldex2_output_width, function() input$Boxplot_aldex2_output_height, function() input$Boxplot_aldex2_output_dpi, font_size = function() input$Boxplot_aldex2_output_font_size),

      bulk_table_item("action_diff", c("Differential analysis", "Result"), "differential_result_significant.csv", function() data_diff()$res[[2]], row_names = FALSE),
      bulk_table_item("action_diff", c("Differential analysis", "All results"), "differential_result_all.csv", function() data_diff()$res[[3]], row_names = FALSE),
      bulk_table_item("action_diff", c("Differential analysis", "Total counts"), "total_counts_in_each_samples.csv", function() { d <- data_diff(); d$res[[d$tc_idx]] }, row_names = FALSE),
      bulk_plot_pages_item("action_diff", c("Differential analysis", "Plot"), function() paste0("differential_plot_", data_diff()$method), function() { d <- data_diff(); differential_plot_pages(d$res, d$plot_idx) }, function() input$Boxplot_diff_output_width, function() input$Boxplot_diff_output_height, function() input$Boxplot_diff_output_dpi, font_size = function() input$Boxplot_diff_output_font_size),

      bulk_plot_item("action_microbiome_marker", c("Extensions", "Marker discovery", "Effect size"), "marker_effect_size", function() data_marker()$ef_plot, function() input$marker_output_width, function() input$marker_output_height, function() input$marker_output_dpi, font_size = function() input$marker_output_font_size),
      bulk_table_item("action_microbiome_marker", c("Extensions", "Marker discovery", "Markers"), "microbiome_markers.csv", function() as.data.frame(data_marker()$markers), row_names = FALSE),

      bulk_plot_item("action_functional_prediction", c("Extensions", "Functional prediction", "Pathway plot"), "functional_pathways", function() data_functional()$plot, function() input$functional_output_width, function() input$functional_output_height, function() input$functional_output_dpi, font_size = function() input$functional_output_font_size),
      bulk_table_item("action_functional_prediction", c("Extensions", "Functional prediction", "Significant"), "functional_significant.csv", function() data_functional()$significant, row_names = FALSE),
      bulk_table_item("action_functional_prediction", c("Extensions", "Functional prediction", "All results"), "functional_all_results.csv", function() data_functional()$all_results, row_names = FALSE),

      bulk_plot_item("action_ml_classifier", c("Extensions", "ML classifier", "Feature importance"), "ml_feature_importance", function() data_ml()$plot, function() input$ml_output_width, function() input$ml_output_height, function() input$ml_output_dpi, font_size = function() input$ml_output_font_size),
      bulk_plot_item("action_ml_classifier", c("Extensions", "ML classifier", "ROC curve"), "ml_roc_curve", function() data_ml()$plot_roc, function() input$ml_roc_output_width, function() input$ml_roc_output_height, function() input$ml_roc_output_dpi, font_size = function() input$ml_roc_output_font_size),
      bulk_plot_item("action_ml_classifier", c("Extensions", "ML classifier", "Precision-recall"), "ml_precision_recall", function() data_ml()$plot_pr, function() input$ml_pr_output_width, function() input$ml_pr_output_height, function() input$ml_pr_output_dpi, font_size = function() input$ml_pr_output_font_size),
      bulk_plot_item("action_ml_classifier", c("Extensions", "ML classifier", "Confusion matrix"), "ml_confusion_matrix", function() data_ml()$plot_confusion, function() input$ml_confusion_output_width, function() input$ml_confusion_output_height, function() input$ml_confusion_output_dpi, font_size = function() input$ml_confusion_output_font_size),
      bulk_plot_item("action_ml_classifier", c("Extensions", "ML classifier", "CV performance"), "ml_cross_validation", function() data_ml()$plot_cv, function() input$ml_cv_output_width, function() input$ml_cv_output_height, function() input$ml_cv_output_dpi, font_size = function() input$ml_cv_output_font_size),
      bulk_table_item("action_ml_classifier", c("Extensions", "ML classifier", "Performance"), "ml_performance.csv", function() data_ml()$performance, row_names = FALSE),
      bulk_table_item("action_ml_classifier", c("Extensions", "ML classifier", "Importance"), "ml_feature_importance.csv", function() data_ml()$importance, row_names = FALSE),

      bulk_plot_item("action_pangenome", c("Taxon presence and Pangenome", "Accumulation"), function() pangenome_export_name("accumulation"), function() data_pangenome()$rare_plot, function() input$pangenome_output_width, function() input$pangenome_output_height, function() input$pangenome_output_dpi, font_size = function() input$pangenome_output_font_size),
      bulk_plot_item("action_pangenome", c("Taxon presence and Pangenome", "Composition"), function() pangenome_export_name("composition"), function() data_pangenome()$comp_plot, function() pangenome_dimensions("composition")$width, function() pangenome_dimensions("composition")$height, function() pangenome_dimensions("composition")$dpi,
        font_size = function() pangenome_dimensions("composition")$font),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Summary"), function() paste0(pangenome_export_name("summary"), ".csv"), function() data_pangenome()$summary, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Generated matrix"), function() paste0(pangenome_export_name("presence_absence"), ".csv"), function() data_pangenome()$presence_absence, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Occupancy"), function() paste0(pangenome_export_name("occupancy"), ".csv"), function() data_pangenome()$occupancy, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Sample summary"), function() paste0(pangenome_export_name("sample_summary"), ".csv"), function() data_pangenome()$sample_summary, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Accumulation"), function() paste0(pangenome_export_name("accumulation"), ".csv"), function() data_pangenome()$accumulation, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Turnover"), function() paste0(pangenome_export_name("fluidity"), ".csv"), function() data_pangenome()$fluidity, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Pairwise comparisons"), function() paste0(pangenome_export_name("pairwise"), ".csv"), function() data_pangenome()$pairwise, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Model"), function() paste0(pangenome_export_name("heaps"), ".csv"), function() data_pangenome()$heaps, row_names = FALSE),
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Parameters"), function() paste0(pangenome_export_name("parameters"), ".csv"), function() data_pangenome()$parameters, row_names = FALSE)
    )
    more_plots <- lapply(setdiff(names(md_presence_plot_labels), c("accumulation", "composition")), function(name) {
      force(name)
      bulk_plot_item("action_pangenome", c("Taxon presence and Pangenome", md_presence_plot_labels[[name]]),
        function() pangenome_export_name(name), function() data_pangenome()$plots[[name]],
        function() pangenome_dimensions(name)$width, function() pangenome_dimensions(name)$height, function() pangenome_dimensions(name)$dpi,
        font_size = function() pangenome_dimensions(name)$font)
    })
    more_tables <- lapply(c("heatmap_features", "heatmap_values", "occupancy_spectrum", "sample_composition", "similarity", "ordination", "ordination_info"), function(field) {
      force(field)
      bulk_table_item("action_pangenome", c("Taxon presence and Pangenome", "Figure data"),
        function() paste0(pangenome_export_name(field), ".csv"), function() data_pangenome()[[field]], row_names = FALSE)
    })
    bulk_expand_plot_views(c(items, more_plots, more_tables))
  }

  base::source("scripts/bulk_download_server.R", local = TRUE)

  bulk_build_zip <- function(file) {

      image_ext <- default_if_missing(isolate(input$bulk_image_type), ".jpg")
      bulk_set_progress("Running", "Preparing completed results", 0)
      actions <- isolate(completed_actions())
      items <- bulk_result_items()
      selected_items <- Filter(function(item) item$action %in% actions, items)
      export_stamp <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
      tmp_root <- file.path(tempdir(), paste0("MetaDAVis2_bulk_", session$token, "_", as.integer(Sys.time())))
      archive_root <- file.path(tmp_root, paste0("MetaDAVis2_bulk_results_", export_stamp))

      if (dir.exists(tmp_root)) {
        unlink(tmp_root, recursive = TRUE, force = TRUE)
      }

      dir.create(archive_root, recursive = TRUE, showWarnings = FALSE)
      on.exit(unlink(tmp_root, recursive = TRUE, force = TRUE), add = TRUE)

      progress <- shiny::Progress$new(session, min = 0, max = 1, style = "notification")
      on.exit(progress$close(), add = TRUE)

      total_steps <- length(selected_items) + 2L
      current_step <- 0L
      warnings <- character(0)

      set_bulk_progress <- function(detail, value = NULL) {
        if (is.null(value)) {
          current_step <<- current_step + 1L
          value <- min(0.95, current_step / max(total_steps, 1L))
        }

        progress$set(message = "Preparing bulk download", detail = detail, value = value)
        bulk_set_progress("Running", detail, 100 * value)
      }

      set_bulk_progress("Adding sessionInfo.txt")
      writeLines(sess_txt(), con = file.path(archive_root, "sessionInfo.txt"), useBytes = TRUE)
      metadavis_console_flush(run_console)
      file.copy(run_console$path, file.path(archive_root, "MetaDAVis2_run_log.txt"), overwrite = TRUE)
      write.csv(md_history_table(), file.path(archive_root, "MetaDAVis2_run_log.csv"), row.names = FALSE)
      if (identical(input$analysis_mode, "taxprofiler") && "tp_action" %in% completed_actions()) {
        write.csv(dataInput_RA_level()[[4]], file.path(archive_root, "shotgun_abundance.csv"))
        write.csv(dataInput_RA_level()[[9]], file.path(archive_root, "shotgun_metadata.csv"), row.names = FALSE)
        writeLines(tp_data()$import_notes, file.path(archive_root, "shotgun_import_notes.txt"))
      }
      ecology_runs <- isolate(ecology_archive())
      for (method in names(ecology_runs)) {
        ecology_folder <- file.path(archive_root, "Community_ecology", method)
        dir.create(ecology_folder, recursive = TRUE)
        ecology <- ecology_runs[[method]]
        for (name in names(ecology$tables)) write.csv(ecology$tables[[name]], file.path(ecology_folder, paste0(name, ".csv")))
        figures <- md_ecology_figures(ecology)
        export_names <- names(md_ecology_export_figures(ecology))
        for (i in seq_along(figures)) {
          settings <- ecology_page_dimensions(method, names(figures)[i])
          ggplot2::ggsave(file.path(ecology_folder, paste0(export_names[i], image_ext)), md_scale_plot_text(figures[[i]], settings$font),
            width = settings$width, height = settings$height, dpi = bulk_dpi())
        }
        writeLines(ecology$summary, file.path(ecology_folder, "summary.txt"))
      }

      if (!length(selected_items)) {
        set_bulk_progress(if (length(ecology_runs) || "tp_action" %in% actions) "Completed profile and ecology exports" else "No completed analysis outputs to extract")
      } else {
        for (item in selected_items) {
          output_label <- paste(c(bulk_folder(item$path), item$type), collapse = " / ")
          set_bulk_progress(paste("Extracting", output_label))

          item_warnings <- tryCatch(
            save_bulk_item(item, archive_root, image_ext),
            error = function(err) {
              paste(output_label, "could not be exported:", conditionMessage(err))
            }
          )

          warnings <- c(warnings, item_warnings)
        }
      }

      warnings <- warnings[nzchar(warnings)]
      writeLines(if (length(warnings)) warnings else "All completed outputs exported successfully.", file.path(archive_root, "bulkExportLog.txt"))

      if (length(warnings)) {
        writeLines(
          warnings,
          con = file.path(archive_root, "bulkDownload_warnings.txt"),
          useBytes = TRUE
        )
      }

      set_bulk_progress("Compressing ZIP file", value = 0.98)

      if (file.exists(file)) {
        unlink(file)
      }

      write_bulk_zip(file, archive_root, tmp_root)
      ready_message <- if (length(warnings)) paste0("ZIP ready with ", length(warnings),
        " export issue(s). See bulkExportLog.txt in the ZIP.") else "Bulk download ZIP is ready."
      progress$set(message = "Preparing bulk download", detail = ready_message, value = 1)
      bulk_set_progress("Completed", ready_message, 100)
      showNotification(ready_message, type = if (length(warnings)) "warning" else "message", duration = 8)
    
  }

  
  
  
 
  

  guard_result <- function(original, action_id) {
    force(original); force(action_id)
    reactive({
      value <- original()
      revision <- data_revision()
      validate(need(identical(result_revision[[action_id]], revision),
        "The active dataset or filters changed. Submit this analysis again."))
      value
    })
  }
  if (exists("data_bar_plot_group", inherits = FALSE)) data_bar_plot_group <- guard_result(data_bar_plot_group, "action_m1_bar_plot_group")
  if (exists("data_bar_plot_individual", inherits = FALSE)) data_bar_plot_individual <- guard_result(data_bar_plot_individual, "action_m1_bar_plot_individual")
  if (exists("data_heatmap", inherits = FALSE)) data_heatmap <- guard_result(data_heatmap, "action_heatmap")
  if (exists("data_Alpha_Div_plot", inherits = FALSE)) data_Alpha_Div_plot <- guard_result(data_Alpha_Div_plot, "action_alpha_diversity")
  if (exists("data_Beta_Div_plot", inherits = FALSE)) data_Beta_Div_plot <- guard_result(data_Beta_Div_plot, "action_beta_diversity")
  if (exists("data_pca_plot", inherits = FALSE)) data_pca_plot <- guard_result(data_pca_plot, "action_pca")
  if (exists("data_pca3d_table", inherits = FALSE)) data_pca3d_table <- guard_result(data_pca3d_table, "action_pca3d")
  if (exists("data_tsne_table", inherits = FALSE)) data_tsne_table <- guard_result(data_tsne_table, "action_tsne")
  if (exists("data_umap_table", inherits = FALSE)) data_umap_table <- guard_result(data_umap_table, "action_umap")
  if (exists("data_taxa_based_correlation_table", inherits = FALSE)) data_taxa_based_correlation_table <- guard_result(data_taxa_based_correlation_table, "action_taxa_based_correlation")
  if (exists("data_samples_based_correlation_table", inherits = FALSE)) data_samples_based_correlation_table <- guard_result(data_samples_based_correlation_table, "action_samples_based_correlation")
  if (exists("data_taxa_condition_based_correlation_table", inherits = FALSE)) data_taxa_condition_based_correlation_table <- guard_result(data_taxa_condition_based_correlation_table, "action_taxa_condition_based_correlation")
  if (exists("data_wilcoxtest", inherits = FALSE)) data_wilcoxtest <- guard_result(data_wilcoxtest, "action_wilcoxtest")
  if (exists("data_ttest", inherits = FALSE)) data_ttest <- guard_result(data_ttest, "action_ttest")
  if (exists("data_metagenomeseq", inherits = FALSE)) data_metagenomeseq <- guard_result(data_metagenomeseq, "action_metagenomeseq")
  if (exists("data_deseq2", inherits = FALSE)) data_deseq2 <- guard_result(data_deseq2, "action_deseq2")
  if (exists("data_LEfSe", inherits = FALSE)) data_LEfSe <- guard_result(data_LEfSe, "action_LEfSe")
  if (exists("data_MaAsLin3", inherits = FALSE)) data_MaAsLin3 <- guard_result(data_MaAsLin3, "action_MaAsLin3")
  if (exists("data_limma", inherits = FALSE)) data_limma <- guard_result(data_limma, "action_limma")
  if (exists("data_edger", inherits = FALSE)) data_edger <- guard_result(data_edger, "action_edger")
  if (exists("data_kruskal_wallis_test", inherits = FALSE)) data_kruskal_wallis_test <- guard_result(data_kruskal_wallis_test, "action_kruskal_wallis_test")
  if (exists("data_anova", inherits = FALSE)) data_anova <- guard_result(data_anova, "action_anova")
  if (exists("data_qc", inherits = FALSE)) data_qc <- guard_result(data_qc, "action_qc")
  if (exists("data_diff", inherits = FALSE)) data_diff <- guard_result(data_diff, "action_diff")
  if (exists("data_phylo", inherits = FALSE)) data_phylo <- guard_result(data_phylo, "action_phylo")
  if (exists("data_network", inherits = FALSE)) data_network <- guard_result(data_network, "action_cooccurrence_network")
  if (exists("data_ancombc2", inherits = FALSE)) data_ancombc2 <- guard_result(data_ancombc2, "action_ancombc2")
  if (exists("data_aldex2", inherits = FALSE)) data_aldex2 <- guard_result(data_aldex2, "action_aldex2")
  if (exists("data_marker", inherits = FALSE)) data_marker <- guard_result(data_marker, "action_microbiome_marker")
  if (exists("data_functional", inherits = FALSE)) data_functional <- guard_result(data_functional, "action_functional_prediction")
  if (exists("data_ml", inherits = FALSE)) data_ml <- guard_result(data_ml, "action_ml_classifier")
  if (exists("data_pangenome", inherits = FALSE)) data_pangenome <- guard_result(data_pangenome, "action_pangenome")
  if (exists("ecology_result", inherits = FALSE)) ecology_result <- guard_result(ecology_result, "action_ecology")
}
