md_ml_importance_method <- function(method = "model", legacy = NULL) {
  if (!is.null(legacy)) return(if (isTRUE(legacy)) "permutation" else "none")
  if (!length(method) || is.na(method[1])) return("model")
  method <- as.character(method[1])
  if (method == "TRUE") method <- "permutation"
  if (method == "FALSE") method <- "none"
  if (!method %in% c("model", "permutation", "none")) stop("Select a feature-importance method.")
  method
}

md_ml_model_importance <- function(model) {
  # Avoid caret's automatic per-feature statistical fallback for unsupported models (e.g. SVM).
  if (!is.function(model$modelInfo$varImp))
    stop("This algorithm has no native importance measure. Choose permutation importance or None.")
  values <- as.data.frame(caret::varImp(model, scale = FALSE, useModel = TRUE)$importance)
  numeric <- vapply(values, is.numeric, logical(1))
  if (!nrow(values) || !any(numeric)) stop("The fitted model did not provide feature importance.")
  scores <- rowMeans(as.matrix(values[, numeric, drop = FALSE]), na.rm = TRUE)
  result <- data.frame(Feature = rownames(values), Importance = scores,
    Importance_method = "Model-based (mean across classes when applicable)", stringsAsFactors = FALSE)
  result <- result[is.finite(result$Importance), , drop = FALSE]
  result[order(-result$Importance, result$Feature), , drop = FALSE]
}

md_ml_score <- function(model, test, outcome) {
  levels <- model$levels
  if (length(levels) < 2L || !outcome %in% names(test)) stop("Labelled classification test data are required.")
  scores <- data.frame(obs = factor(test[[outcome]], levels = levels),
    pred = factor(stats::predict(model, newdata = test), levels = levels))
  if (isTRUE(model$control$classProbs)) scores <- cbind(scores, stats::predict(model, newdata = test, type = "prob"))
  metrics <- model$control$summaryFunction(scores, lev = levels, model = model$method)
  value <- unname(metrics[model$metric])
  if (length(value) != 1L || !is.finite(value)) stop("The held-out ", model$metric, " metric is not finite.")
  value
}

md_ml_importance_candidates <- function(model, test, outcome, top_n) {
  features <- setdiff(names(test), outcome)
  eligible <- features[vapply(test[features], function(x) is.numeric(x) && all(is.finite(x)) && length(unique(x)) > 1L, logical(1))]
  if (!length(eligible)) stop("No features vary in the held-out samples; permutation importance is unavailable.")
  native <- tryCatch(md_ml_model_importance(model), error = function(e) NULL)
  if (!is.null(native) && any(native$Feature %in% eligible)) {
    ranking <- intersect(native$Feature, eligible)
    selection <- "Ranked by training-model importance"
  } else {
    training <- model$trainingData
    ranking <- intersect(eligible, names(training))
    if (!length(ranking)) stop("Training data are unavailable for selecting permutation features.")
    variance <- vapply(training[ranking], stats::var, numeric(1), na.rm = TRUE)
    ranking <- ranking[order(-variance, ranking, na.last = NA)]
    selection <- "Ranked by training-data variance (native model importance unavailable)"
  }
  list(features = head(ranking, top_n), selection = selection,
    constant = length(features) - length(eligible), eligible = length(eligible))
}

md_ml_permute_feature <- function(index, features, model, test, outcome, baseline, nperms, seed) {
  feature <- features[index]
  values <- test[[feature]]
  set.seed(seed + index)
  permuted_scores <- vapply(seq_len(nperms), function(iteration) {
    test[[feature]] <- values[sample.int(length(values))]
    md_ml_score(model, test, outcome)
  }, numeric(1))
  # Positive importance always means worse performance after permutation, including log loss.
  drop <- if (isTRUE(model$maximize)) baseline - permuted_scores else permuted_scores - baseline
  data.frame(Feature = feature, Importance = mean(drop), Permutation_SD = stats::sd(drop),
    Baseline = baseline, Metric = model$metric, Permutations = nperms,
    Importance_method = "Individual-feature held-out permutation", stringsAsFactors = FALSE)
}

md_ml_permutation_importance <- function(model, test, outcome = "Condition", top_n = 50L, nperms = 20L, seed = 2026L) {
  bounded_integer <- function(x, default, minimum, maximum) {
    value <- suppressWarnings(as.integer(x)[1])
    if (!length(value) || !is.finite(value)) value <- default
    max(minimum, min(maximum, value))
  }
  top_n <- bounded_integer(top_n, 50L, 1L, 500L)
  nperms <- bounded_integer(nperms, 20L, 2L, 100L)
  candidates <- md_ml_importance_candidates(model, test, outcome, top_n)
  features <- candidates$features
  if (!length(features)) stop("No eligible features were selected for permutation importance.")
  baseline <- md_ml_score(model, test, outcome)
  message("Permutation importance: ", length(features), " features x ", nperms, " permutations; ",
    candidates$constant, " constant/non-finite held-out features excluded. ", candidates$selection, ".")
  workers <- max(1L, future::nbrOfWorkers())
  batches <- split(seq_along(features), ceiling(seq_along(features) / workers))
  results <- list()
  completed <- 0L
  for (batch in batches) {
    values <- future.apply::future_lapply(batch, md_ml_permute_feature,
      features = features, model = model, test = test, outcome = outcome, baseline = baseline,
      nperms = nperms, seed = as.integer(seed), future.seed = TRUE)
    results <- c(results, values)
    completed <- completed + length(batch)
    message("Permutation importance: ", completed, "/", length(features), " features completed.")
  }
  table <- do.call(rbind, results)
  table$Selection <- candidates$selection
  table <- table[order(-table$Importance, table$Feature), , drop = FALSE]
  list(table = table, note = paste0("Individual-feature permutation importance: ", length(features),
    " features, ", nperms, " permutations each; metric ", model$metric, ". ", candidates$selection,
    ". Correlated features are not permuted as a group. SD describes variation across permutations."))
}

md_ml_feature_importance <- function(model, test, method, top_n = 50L, nperms = 20L, seed = 2026L) {
  if (method == "none") return(list(table = data.frame(Note = "Feature importance was not requested."),
    note = "Feature importance: None.", axis = "Importance"))
  tryCatch({
    if (method == "model") {
      message("Extracting model-based feature importance...")
      list(table = md_ml_model_importance(model),
        note = "Model-based feature importance; scores depend on the algorithm and are not held-out permutation effects.",
        axis = "Model-based importance")
    } else {
      result <- md_ml_permutation_importance(model, test, top_n = top_n, nperms = nperms, seed = seed)
      result$axis <- paste0("Decrease in held-out performance (", model$metric, ")")
      result
    }
  }, error = function(error) {
    note <- paste("Feature importance unavailable:", conditionMessage(error))
    message(note, " Trained-model results are retained.")
    list(table = data.frame(Note = note), note = note, axis = "Importance")
  })
}
