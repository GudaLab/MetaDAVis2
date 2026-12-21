# Requires: mikropml, ggplot2, pROC, caret (caret comes with mikropml)
#           plus the chosen engine: ranger/kernlab/glmnet/xgboost
# Supervised ML classification of samples by Condition, with a panel of diagnostic plots:
#   feature importance, ROC curve, precision-recall curve, confusion matrix, CV/tuning.
#
# OTU_input   : counts matrix, taxa in rows, samples in columns ([[4]])
# group_index : data.frame, rownames = samples, "Condition" column ([[7]])
source("scripts/ml_parallel.R", local = TRUE)
source("scripts/ml_importance.R", local = TRUE)
source("scripts/ml_training.R", local = TRUE)

ml_classifier_analysis <- function(
    OTU_input,
    group_index,
    method        = "glmnet",
    kfold         = 5,
    training_frac = 0.8,
    seed          = 2026,
    perm_importance = NULL,
    max_cpus      = 8L,
    importance_method = "model",
    importance_top_n = 50L,
    importance_permutations = 20L
){
  if (!requireNamespace("mikropml", quietly = TRUE)) {
    stop("Package 'mikropml' is required. Install with install.packages('mikropml').")
  }

  importance_method <- md_ml_importance_method(importance_method, perm_importance)

  feat <- as.data.frame(t(as.matrix(OTU_input)), check.names = FALSE)
  cond <- as.character(group_index[rownames(feat), "Condition"])
  keep <- !is.na(cond) & nzchar(cond)
  feat <- feat[keep, , drop = FALSE]; cond <- cond[keep]

  if (length(unique(cond)) < 2) stop("ML classification needs at least two conditions with labelled samples.")
  split <- md_ml_training_split(cond, training_frac, kfold, seed)
  kfold <- split$kfold
  training_frac <- split$training_fraction
  if (!ncol(feat) || any(!vapply(feat, is.numeric, logical(1))) || any(!is.finite(as.matrix(feat))))
    stop("ML predictors must be a nonempty finite numeric abundance matrix.")

  df <- cbind(Condition = cond, feat)
  colnames(df) <- make.names(colnames(df), unique = TRUE)
  outcome <- "Condition"

  parallel_run <- md_ml_parallel_start(max_cpus)
  on.exit(if (is.function(parallel_run$stop)) parallel_run$stop(), add = TRUE)

  # caret fits preprocessing inside each training resample and in the final
  # training fit. The test set never contributes means, scales or NZV decisions.
  run_args <- list(
      dataset = df, method = method, outcome_colname = outcome,
      kfold = kfold, training_frac = split$training, cv_times = 5,
      seed = as.numeric(seed), find_feature_importance = FALSE,
      preProcess = c("nzv", "center", "scale")
  )
  message("ML split: ", length(split$training), " training and ", length(split$testing),
          " held-out samples; ", kfold, "-fold CV. Preprocessing is fitted within training resamples.")
  # Cross-validation owns the pool; avoid a second pool inside each XGBoost fit.
  if (identical(method, "xgbTree")) run_args$nthread <- 1L
  res <- tryCatch(
    do.call(mikropml::run_ml, run_args),
    error = function(e) stop("mikropml run_ml failed: ", conditionMessage(e),
                             " (try fewer folds, a different method, or QC-filter the data first).")
  )
  # Training and optional importance are separate, so an importance failure retains the fitted results.
  model <- res$trained_model
  test <- res$test_data
  importance <- md_ml_feature_importance(model, test, importance_method,
    top_n = importance_top_n, nperms = importance_permutations, seed = seed)
  imp <- importance$table
  parallel_run$stop()
  parallel_run$stop <- NULL

  perf <- as.data.frame(res$performance)
  cv_metric <- model$metric
  cv_column <- intersect(paste0("cv_metric_", cv_metric), names(perf))
  cv_value <- if (length(cv_column)) suppressWarnings(as.numeric(perf[[cv_column[1]]][1])) else NA_real_
  if (!is.finite(cv_value) && is.data.frame(model$results) && cv_metric %in% names(model$results)) {
    best <- rep(TRUE, nrow(model$results))
    for (parameter in names(model$bestTune)) best <- best & model$results[[parameter]] == model$bestTune[[parameter]][1]
    if (any(best, na.rm = TRUE)) cv_value <- model$results[[cv_metric]][which(best)[1]]
  }
  cv_note <- if (is.data.frame(model$results) && cv_metric %in% names(model$results) &&
    any(!is.finite(model$results[[cv_metric]]))) " Some tuning settings had missing CV scores; inspect model performance." else ""

  blank_plot <- function(msg) ggplot2::ggplot() + ggplot2::labs(title = msg) + ggplot2::theme_void()

  imp_plot <- tryCatch({
    if (!"Importance" %in% names(imp)) stop("no importance")
    top <- utils::head(imp[is.finite(imp$Importance), , drop = FALSE], 20)
    ggplot2::ggplot(top, ggplot2::aes(x = stats::reorder(Feature, Importance), y = Importance)) +
      ggplot2::geom_col(fill = "#2C7FB8") + ggplot2::coord_flip() +
      ggplot2::labs(x = "Feature (taxon)", y = importance$axis,
                    title = paste0("Top features - ", method)) + ggplot2::theme_bw()
  }, error = function(e) blank_plot(importance$note))

  ## ---- test-set predictions for ROC / PR / confusion ----
  roc_plot <- blank_plot("ROC curve unavailable")
  pr_plot  <- blank_plot("Precision-recall curve unavailable")
  conf_plot <- blank_plot("Confusion matrix unavailable")
  cv_plot   <- blank_plot("Cross-validation plot unavailable")
  roc_table <- data.frame(Note = "ROC data unavailable", stringsAsFactors = FALSE)
  test_auc <- NA

  if (!is.null(model) && !is.null(test) && is.data.frame(test) && outcome %in% names(test)) {
    truth <- factor(test[[outcome]])
    levs <- levels(truth)
    probs <- tryCatch(stats::predict(model, test, type = "prob"), error = function(e) NULL)
    preds <- tryCatch(stats::predict(model, test), error = function(e) NULL)

    if (!is.null(probs) && requireNamespace("pROC", quietly = TRUE)) {
      roc_rows <- list()
      aucs <- c()
      for (cl in levs) {
        bin <- as.integer(truth == cl)
        if (length(unique(bin)) < 2 || !cl %in% names(probs)) next
        ro <- tryCatch(pROC::roc(response = bin, predictor = as.numeric(probs[[cl]]),
                                 quiet = TRUE, direction = "<"), error = function(e) NULL)
        if (is.null(ro)) next
        aucs <- c(aucs, as.numeric(pROC::auc(ro)))
        roc_rows[[cl]] <- data.frame(Class = cl,
                                     FPR = 1 - ro$specificities,
                                     TPR = ro$sensitivities)
      }
      if (length(roc_rows)) {
        roc_df <- do.call(rbind, roc_rows)
        roc_df <- roc_df[order(roc_df$Class, roc_df$FPR), ]
        test_auc <- round(mean(aucs, na.rm = TRUE), 3)
        roc_table <- roc_df
        roc_plot <- ggplot2::ggplot(roc_df, ggplot2::aes(FPR, TPR, color = Class)) +
          ggplot2::geom_line(linewidth = 1) +
          ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
          ggplot2::labs(x = "False positive rate", y = "True positive rate", color = "Positive class",
                        title = paste0("ROC curve (test set, mean AUC = ", test_auc, ")"),
                        caption = "Each colored line = one class treated as the positive class (one-vs-rest); dashed line = random guessing.") +
          ggplot2::coord_equal() + ggplot2::theme_bw() +
          ggplot2::theme(legend.position = "right")

        # Precision-recall (one row per class)
        pr_rows <- list()
        for (cl in levs) {
          if (!cl %in% names(probs)) next
          bin <- as.integer(truth == cl)
          if (length(unique(bin)) < 2) next
          ro <- tryCatch(pROC::roc(response = bin, predictor = as.numeric(probs[[cl]]),
                                   quiet = TRUE, direction = "<"), error = function(e) NULL)
          if (is.null(ro)) next
          co <- tryCatch(pROC::coords(ro, "all", ret = c("recall", "precision"), transpose = FALSE),
                         error = function(e) NULL)
          if (is.null(co) || !nrow(co)) next
          co$Class <- cl
          pr_rows[[cl]] <- co
        }
        if (length(pr_rows)) {
          pr_df <- do.call(rbind, pr_rows)
          pr_df <- pr_df[is.finite(pr_df$recall) & is.finite(pr_df$precision), ]
          pr_plot <- ggplot2::ggplot(pr_df, ggplot2::aes(recall, precision, color = Class)) +
            ggplot2::geom_line(linewidth = 1) +
            ggplot2::labs(x = "Recall", y = "Precision", color = "Positive class",
                          title = "Precision-recall curve (test set)",
                          caption = "Each colored line = one class treated as the positive class (one-vs-rest).") +
            ggplot2::ylim(0, 1) + ggplot2::xlim(0, 1) + ggplot2::theme_bw() +
            ggplot2::theme(legend.position = "right")
        }
      }
    }

    # Confusion matrix
    if (!is.null(preds)) {
      ct <- as.data.frame(table(Prediction = factor(preds, levels = levs),
                                Reference  = factor(truth, levels = levs)))
      acc <- round(sum(preds == truth) / length(truth), 3)
      conf_plot <- ggplot2::ggplot(ct, ggplot2::aes(Reference, Prediction, fill = Freq)) +
        ggplot2::geom_tile(color = "white") +
        ggplot2::geom_text(ggplot2::aes(label = Freq), size = 5) +
        ggplot2::scale_fill_gradient(low = "#deebf7", high = "#3182bd") +
        ggplot2::labs(title = paste0("Confusion matrix (test set, accuracy = ", acc, ")")) +
        ggplot2::theme_bw()
    }
  }

  # Cross-validation / hyperparameter tuning plot
  cv_plot <- tryCatch({
    g <- ggplot2::ggplot(model)
    g + ggplot2::labs(title = "Cross-validation performance vs hyperparameters") + ggplot2::theme_bw()
  }, error = function(e) blank_plot("CV/tuning plot not available for this model"))

  list(
    text          = paste0("mikropml ", method, " classifier. CV ", cv_metric, " = ",
                           ifelse(is.finite(cv_value), round(cv_value, 3), "NA"),
                           ifelse(is.na(test_auc), "", paste0("; test-set AUC = ", test_auc)),
                           " (", kfold, "-fold CV, train frac ", training_frac, "; ", parallel_run$workers, " CPU(s)).", cv_note, "\n", importance$note),
    performance   = perf,
    importance    = imp,
    roc_table     = roc_table,
    plot          = imp_plot,      # feature-importance bar (kept as the main 'plot')
    plot_roc      = roc_plot,
    plot_pr       = pr_plot,
    plot_confusion = conf_plot,
    plot_cv       = cv_plot,
    workers       = parallel_run$workers,
    importance_method = importance_method,
    importance_note = importance$note
  )
}
