run_ecology <- function(method, action_id) {
  run_with_tracking(action_id, function() {
    d <- dataInput_RA_level()
    result <- switch(method,
      core = md_core_microbiome(d, input$core_detection, input$core_prevalence, input$core_top,
        md_default(input$core_rank_by, "abundance"), isTRUE(input$core_only)),
      ordination = md_community_ecology(d, input$ecology_distance, input$ecology_pseudocount,
        input$ecology_permutations, input$ecology_covariates, input$ecology_strata,
        seed = md_default(input$ecology_seed, 2026), dispersion_center = md_default(input$ecology_center, "median"),
        test_by = md_default(input$ecology_test_by, "margin"), labels = isTRUE(input$ecology_labels), ellipses = isTRUE(input$ecology_ellipses)),
      simper = md_simper(d, input$simper_group1, input$simper_group2, input$simper_permutations, input$simper_top,
        seed = md_default(input$simper_seed, 2026), cumulative_pct = md_default(input$simper_cumulative, 100), strata = md_default(input$simper_strata, "")),
      compare = {
        if (!identical(input$analysis_mode, "taxprofiler")) stop("Profiler comparison is available in Whole Metagenome Taxonomic Profiling.")
        profiles <- tp_available()
        reference <- profiles[match(input$compare_reference, profiles$file), , drop = FALSE]
        if (!nrow(reference) || is.na(reference$file)) stop("Choose a detected reference profiler / database.")
        meta_file <- tempfile(fileext = ".tsv")
        on.exit(unlink(meta_file), add = TRUE)
        utils::write.table(tp_data()[[9]], meta_file, row.names = FALSE, sep = "\t", quote = TRUE)
        taxonomy <- file.path(tp_example_root, "taxonomy.tsv")
        other <- tp_import(reference$file, meta_file, reference$format, d[[6]], reference$abundance_type,
          taxonomy = taxonomy, group = "Condition", profiler = reference$label)
        md_compare_profiles(d, other, input$compare_distance, input$compare_permutations,
          seed = md_default(input$compare_seed, 2026), correlation = md_default(input$compare_correlation, "spearman"),
          axes_n = md_default(input$compare_axes, 2), labels = isTRUE(input$compare_labels))
      },
      dmm = md_community_types(d, input$dmm_k, input$dmm_top, seed = md_default(input$dmm_seed, 2026),
        criterion = md_default(input$dmm_criterion, "Laplace"), confidence = md_default(input$dmm_confidence, 0.8)),
      stop("Choose an ecology analysis."))
    result$method <- method
    archive <- isolate(ecology_archive()); archive[[method]] <- result; ecology_archive(archive)
    result
  })
}

# Preserve the shared endpoint for saved workflows and integration scripts.
ecology_result <- eventReactive(input$action_ecology, run_ecology(input$ecology_method, "action_ecology"))
ecology_page_results <- list()
ecology_parameters <- list(
  core = c("core_detection", "core_prevalence", "core_top", "core_rank_by", "core_only"),
  ordination = c("ecology_distance", "ecology_pseudocount", "ecology_permutations", "ecology_covariates", "ecology_strata", "ecology_center", "ecology_test_by", "ecology_seed", "ecology_labels", "ecology_ellipses"),
  simper = c("simper_group1", "simper_group2", "simper_permutations", "simper_top", "simper_strata", "simper_cumulative", "simper_seed"),
  compare = c("compare_reference", "compare_distance", "compare_permutations", "compare_correlation", "compare_axes", "compare_labels", "compare_seed"),
  dmm = c("dmm_k", "dmm_top", "dmm_criterion", "dmm_confidence", "dmm_seed"))
for (method_name in names(md_ecology_labels)) {
  id <- paste0("action_ecology_", method_name)
  tracked_actions[[id]] <- list(menu = "Community ecology", tab = md_ecology_labels[[method_name]],
    task = paste(md_ecology_labels[[method_name]], "analysis"), params = ecology_parameters[[method_name]])
  expression <- substitute(eventReactive(input$BUTTON, run_ecology(METHOD, ACTION)),
    list(BUTTON = as.name(id), METHOD = method_name, ACTION = id))
  ecology_page_results[[method_name]] <- eval(expression)
  local({
    result <- ecology_page_results[[method_name]]
    observeEvent(result(), {result()})
  })
}
