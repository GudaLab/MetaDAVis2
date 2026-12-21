# Expand figure selectors for completed analyses. Each closure retains that run's result.
bulk_differential_result <- function(action) {
  if (identical(action, "action_diff")) {
    value <- data_diff()
    return(list(result = value$res, index = value$plot_idx,
      prefix = paste0("differential_plot_", value$method), extra = TRUE))
  }
  value <- switch(action,
    action_wilcoxtest = data_wilcoxtest(), action_ttest = data_ttest(),
    action_metagenomeseq = data_metagenomeseq(), action_deseq2 = data_deseq2(),
    action_limma = data_limma(), action_edger = data_edger(),
    action_kruskal_wallis_test = data_kruskal_wallis_test(), action_anova = data_anova(),
    action_ancombc2 = data_ancombc2(), action_aldex2 = data_aldex2(), NULL)
  if (is.null(value)) return(NULL)
  list(result = value, index = if (action %in% c("action_metagenomeseq", "action_limma", "action_edger")) 5L else 6L,
    prefix = paste0(sub("^action_", "", action), "_plot"), extra = FALSE)
}

bulk_expand_plot_item <- function(item, actions) {
  if (!item$action %in% actions || !item$type %in% c("plot", "plot_pages", "base_plot")) return(list(item))
  differential <- bulk_differential_result(item$action)
  if (!is.null(differential)) {
    result <- differential$result
    index <- differential$index
    prefix <- differential$prefix
    views <- md_differential_view_choices(result, include_extra = differential$extra)
    return(lapply(names(views), function(name) {
      method <- views[[name]]
      variant <- item
      variant$type <- "plot_pages"
      variant$path[length(variant$path)] <- gsub("_", " ", name, fixed = TRUE)
      variant$filename_base <- local({ filename <- paste0(prefix, "_", name); function() filename })
      variant$plots <- local({ selected_method <- method; function() md_differential_pages(result, index, selected_method) })
      variant$output_count <- md_differential_page_count(result, method)
      variant
    }))
  }
  if (item$action %in% c("action_m1_bar_plot_group", "action_m1_bar_plot_individual")) {
    plot <- if (identical(item$action, "action_m1_bar_plot_group")) data_bar_plot_group() else data_bar_plot_individual()
    context <- attr(plot, "md_distribution_export", exact = TRUE)
    if (is.null(context)) return(list(item))
    prefix <- paste0("Bar_Plot_", if (context$kind == "group") "Group" else "Individual",
      "_Top_", context$args$n_top, "_", context$args$names)
    return(lapply(names(md_distribution_views), function(name) {
      type <- md_distribution_views[[name]]
      variant <- item
      variant$path[length(variant$path)] <- gsub("_", " ", name, fixed = TRUE)
      variant$filename_base <- local({ filename <- paste0(prefix, "_", name); function() filename })
      variant$plot <- local({ view <- type; function() md_distribution_view(plot, view) })
      variant
    }))
  }
  if (identical(item$action, "action_alpha_diversity")) {
    result <- data_Alpha_Div_plot()
    context <- result$plot_context
    if (is.null(context)) return(list(item))
    metric <- if (length(context$measures) > 1L) "All_Combined" else context$measures
    return(lapply(c("boxplot", "violin"), function(type) {
      force(type)
      variant <- item
      variant$path[length(variant$path)] <- type
      variant$filename_base <- local({ filename <- paste0("Alpha_Diversity_", metric, "_", type); function() filename })
      variant$plot <- function() md_alpha_view(context, type)
      variant
    }))
  }
  if (item$action %in% c("action_taxa_condition_based_correlation", "action_samples_based_correlation")) {
    result <- if (identical(item$action, "action_taxa_condition_based_correlation")) data_taxa_condition_based_correlation_table() else data_samples_based_correlation_table()
    context <- result$plot_context
    if (is.null(context)) return(list(item))
    prefix <- paste0(if (context$kind == "taxa") "taxa_condition_based" else "samples_based", "_correlation_plot_", context$method)
    return(lapply(md_correlation_views, function(shape) {
      force(shape)
      variant <- item
      variant$path[length(variant$path)] <- shape
      variant$filename_base <- local({ filename <- paste0(prefix, "_", shape); function() filename })
      variant$plot <- function() md_correlation_view(result$data, shape, context$label_size, context$kind)
      variant
    }))
  }
  if (identical(item$action, "action_phylo") && identical(item$type, "base_plot")) {
    tree <- data_phylo()$tree
    show_tip <- isTRUE(input$phylo_show_tip)
    show_support <- isTRUE(input$phylo_show_support)
    tip_size <- input$phylo_tip_size
    return(lapply(md_tree_views, function(layout) {
      force(layout)
      variant <- item
      variant$path[length(variant$path)] <- paste("Tree", layout)
      variant$filename_base <- local({ filename <- paste0("phylo_tree_", layout); function() filename })
      variant$draw <- function() phylo_tree_plot(tree, show_tip = show_tip, show_support = show_support,
        tip_size = tip_size, layout = layout)
      variant
    }))
  }
  list(item)
}

bulk_expand_plot_views <- function(items) {
  actions <- completed_actions()
  unlist(lapply(items, bulk_expand_plot_item, actions = actions), recursive = FALSE, use.names = FALSE)
}

bulk_item_output_count <- function(item) {
  if (!is.null(item$output_count)) return(as.integer(item$output_count))
  1L
}
