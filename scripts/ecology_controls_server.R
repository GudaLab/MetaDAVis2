# Update on the first successful import, as well as regrouping and QC changes.
# ignoreInit=TRUE would skip the first valid dataset after an initial req().
observeEvent(dataInput_RA_level(), {
  d <- dataInput_RA_level()
  columns <- setdiff(names(d[[7]]), "Condition")
  updateSelectInput(session, "ecology_covariates", choices = columns,
    selected = intersect(isolate(input$ecology_covariates), columns))
  for (id in c("ecology_strata", "simper_strata")) {
    previous <- isolate(input[[id]])
    updateSelectInput(session, id, choices = c("None" = "", stats::setNames(columns, columns)),
      selected = if (isTRUE(previous %in% columns)) previous else "")
  }
  update_differential_condition_pair("simper_group1", "simper_group2")
  relative <- identical(d$abundance_type, "relative")
  alpha <- if (relative) c("Shannon" = 4, "Simpson" = 5, "InvSimpson" = 6) else c("Observed" = 1, "Chao1" = 2, "ACE" = 3, "Shannon" = 4, "Simpson" = 5, "InvSimpson" = 6, "Fisher" = 7, "All combined" = 8)
  previous_alpha <- isolate(input$select_alpha)
  updateSelectInput(session, "select_alpha", choices = alpha,
    selected = if (isTRUE(previous_alpha %in% alpha)) previous_alpha else if (relative) 4 else 1)
})
observeEvent(input$simper_group1, {
  update_differential_condition_pair("simper_group1", "simper_group2")
})
