# Split labels before any feature preprocessing. Every class contributes at least
# two training observations and one held-out observation.
md_ml_training_split <- function(outcome, training_frac = 0.8, kfold = 5, seed = 2026) {
  outcome <- as.character(outcome)
  if (!length(outcome) || anyNA(outcome) || any(!nzchar(outcome))) stop("ML outcome labels must be present.")
  sizes <- table(outcome)
  if (length(sizes) < 2L) stop("ML classification needs at least two conditions.")
  if (any(sizes < 3L)) stop("Each condition needs at least 3 samples: at least 2 for training/CV and 1 held out.")
  training_frac <- suppressWarnings(as.numeric(training_frac))
  if (length(training_frac) != 1L || !is.finite(training_frac) || training_frac < .5 || training_frac > .95) training_frac <- .8
  kfold <- suppressWarnings(as.integer(kfold))
  if (length(kfold) != 1L || is.na(kfold) || kfold < 2L) kfold <- 2L
  set.seed(as.integer(seed))
  rows <- split(seq_along(outcome), outcome)
  training <- sort(unlist(lapply(rows, function(idx) {
    n <- max(2L, min(length(idx) - 1L, floor(length(idx) * training_frac)))
    idx[sample.int(length(idx), n)]
  }), use.names = FALSE))
  list(training = training, testing = setdiff(seq_along(outcome), training),
       kfold = min(kfold, min(table(outcome[training]))),
       training_fraction = length(training) / length(outcome))
}
