#' Cross-Validated Predictive Accuracy by Training-Fold Refitting
#'
#' Each fold reruns preprocessing, variable selection, latent-response
#' augmentation and MCMC using training subjects only, then calls [predict.imr()].
#' All hyperparameters and MCMC budgets are copied from the original user inputs.
#'
#' @param object A fitted imr object containing the training data and controls.
#' @param k Number of folds, at least two (default `5`).
#' @param rounds Number of repetitions (default `2`).
#' @param max_models Maximum training-fit models used by prediction (default `100`).
#' @param seed Optional integer seed for fold assignment and fold-fit seeds.
#'   With an explicit seed, the caller's RNG state is restored. With `NULL`,
#'   one seed is consumed from the caller's RNG, then its state is restored
#'   after that draw, so `set.seed()` remains reproducible.
#' @param verbose Print fold-fitting progress (default `FALSE`).
#' @param folds Optional data frame with `id`, `round`, and `fold` columns.
#'   Each evaluated ID must appear exactly once per round. Supplying folds
#'   permits paired comparisons and outcome-isolation checks.
#'
#' @details
#' Splits are balanced within availability subgroups and stratified by event
#' status for survival or class for binary outcomes. Automatically generated
#' splits use every fold, even when each subgroup has fewer than `k` subjects.
#' Supplied fold assignments are validated and used unchanged. Rare classes can be
#' absent from a test fold; undefined AUC/C-index values are `NA`, with a warning.
#' Each training fit applies its own `ssize` filter. Unmodelled test subjects
#' remain in the held-out table with missing predictions and are counted explicitly.
#' Each availability subgroup in the eligible input data is reported, even
#' if it was excluded from the full fit. Coverage is the fraction of held-out
#' records with predictions. Scores use only predicted records. A subgroup
#' without predictions has zero coverage and undefined scores.
#' Each training fold determines the factor levels and the parameters of
#' formula terms such as `poly()` and `scale()`. Prediction on the held-out
#' rows reuses these values. Unseen factor levels trigger an error.
#' See [imr()] for custom transformations. Any tuning or screening performed before the
#' supplied inputs is outside this CV and requires a separate nested procedure.
#' Runtime requires `k * rounds` MCMC fits. Budgets are not silently shortened.
#'
#' @return An imr_cv object. Use [cv_scores()] for pooled or fold-mean
#'   scores, summary() for coverage and as.data.frame() for predictions.
#'   Undefined fold scores propagate to their mean.
#' @seealso [imr()], [predict.imr()]
#' @export
cv_imr <- function(object, k = 5, rounds = 2, max_models = 100,
                   seed = NULL, verbose = FALSE, folds = NULL) {
  if (!inherits(object, "imr")) .imr_abort("`object` must be an `imr` object.")
  st <- object$fit_settings
  if (is.null(st)) .imr_abort("This older fit has no `fit_settings`; refit with the current version before calling `cv_imr()`.")
  k <- .imr_check_integer_scalar(k, "k", min = 2)
  rounds <- .imr_check_integer_scalar(rounds, "rounds", min = 1)
  max_models <- .imr_check_integer_scalar(max_models, "max_models", min = 1)
  .imr_check_flag(verbose, "verbose")
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  rng <- .imr_save_rng(); on.exit(.imr_restore_rng(rng), add = TRUE)
  seed <- .imr_check_integer_scalar(seed, "seed", min = 0)
  set.seed(seed)
  dat <- object$input_data
  if (!inherits(dat, "imr_data") || is.null(dat$outcome)) .imr_abort("Fit has no raw `input_data`; refit before cross-validation.")
  av <- dat$availability
  if (k > nrow(av)) .imr_abort("`k` must not exceed the evaluated sample size.")
  y <- dat$outcome[match(av$id, dat$outcome$id), , drop = FALSE]
  type <- st$type_outcome
  strata <- if (type == "continuous") rep(1L, nrow(y)) else y[[ncol(y)]]
  if (is.null(folds)) {
    assignments <- lapply(seq_len(rounds), function(r) {
      f <- integer(nrow(av))
      for (g in unique(av$subgroup)) {
        offset <- sample.int(k, 1L) - 1L
        for (z in unique(strata[av$subgroup == g])) {
          ix <- which(av$subgroup == g & strata == z)
          ix <- ix[sample.int(length(ix))]
          f[ix] <- (seq_along(ix) - 1L + offset) %% k + 1L
          offset <- (offset + length(ix)) %% k
        }
      }
      # Independent subgroup offsets can leave a fold empty when all
      # subgroups are smaller than k. Moving one record preserves balance
      # within its subgroup and stratum. Supplied assignments are never moved.
      sizes <- tabulate(f, nbins = k)
      for (empty in which(sizes == 0L)) {
        donor <- which.max(sizes)
        candidates <- which(f == donor)
        f[candidates[sample.int(length(candidates), 1L)]] <- empty
        sizes[donor] <- sizes[donor] - 1L
        sizes[empty] <- 1L
      }
      data.frame(id = av$id, round = r, fold = f)
    })
    folds <- do.call(rbind, assignments)
  }
  .imr_cv_validate_folds(folds, av$id, k, rounds)
  if (!is.null(object$formula) && is.null(object$formula_data))
    .imr_abort("Formula fit has no original formula data; refit with the current version.")
  columns <- c(sort(unique(av$subgroup)), "all")
  total <- subset <- matrix(NA_real_, rounds, length(columns), dimnames = list(NULL, columns))
  missing <- matrix(0L, rounds, length(columns), dimnames = list(NULL, columns))
  predictions <- audits <- list(); undefined <- 0L
  for (r in seq_len(rounds)) {
    # Work with an explicit round slice: supplied fold rows need not be sorted.
    fr <- folds[folds$round == r, , drop = FALSE]
    f <- fr$fold[match(av$id, fr$id)]
    round_rows <- list(); fold_scores <- matrix(NA_real_, k, length(columns))
    for (fold in seq_len(k)) {
      train_ids <- av$id[f != fold]; test_ids <- av$id[f == fold]
      tr <- .imr_cv_subset(dat, train_ids); te <- .imr_cv_subset(dat, test_ids)
      fold_seed <- as.integer((as.double(seed) + 104729 * r + 1009 * fold) %% .Machine$integer.max)
      if (verbose) cat("CV round", r, "fold", fold, "training subjects", length(train_ids), "\n")
      controls <- st; controls$seed <- fold_seed; controls$verbose <- verbose
      active <- which(vapply(tr$platforms, nrow, 0L) > 0L)
      controls$nu <- st$nu[active]
      train_counts <- table(av$subgroup[f != fold])
      fit <- if (all(train_counts <= st$ssize)) NULL else {
        if (is.null(object$formula)) {
          do.call(imr.default, c(list(platform_data_list = tr$platforms[active],
            outcome = tr$outcome, cov = tr$covariates), controls))
        } else {
          raw <- object$formula_data
          id_name <- object$formula_id
          train_data <- droplevels(raw[raw[[id_name]] %in% train_ids, , drop = FALSE])
          platforms <- lapply(tr$platforms[active], function(x) {
            names(x)[1L] <- id_name
            x
          })
          do.call(imr.formula, c(list(platform_data_list = object$formula,
            data = train_data, platforms = platforms, id = id_name), controls))
        }
      }
      pr <- data.frame(id = test_ids, subgroup = av$subgroup[f == fold],
        round = r, fold = fold, prediction = NA_real_)
      test_y <- te$outcome[match(test_ids, te$outcome$id), -1L, drop = FALSE]
      names(test_y) <- if (type == "right.censored") c("time", "status") else "observed"
      pr <- cbind(pr, test_y)
      fitted_groups <- if (is.null(fit)) character() else fit$model_bitstrings
      if (!is.null(fit) && length(active) != length(dat$platforms)) {
        fitted_groups <- vapply(fitted_groups, function(g) {
          bits <- rep("0", length(dat$platforms))
          bits[active] <- rev(strsplit(g, "", fixed = TRUE)[[1L]])
          paste(rev(bits), collapse = "")
        }, character(1L), USE.NAMES = FALSE)
      }
      predict_ids <- test_ids[pr$subgroup %in% fitted_groups]
      if (!is.null(fit) && length(predict_ids)) {
        inputs <- .imr_cv_subset(dat, predict_ids)
        platforms <- inputs$platforms[active]
        keep <- which(vapply(platforms, nrow, 0L) > 0L)
        cov <- inputs$covariates
        if (!is.null(object$formula) && !is.null(cov)) {
          raw <- object$formula_data
          cov <- raw[raw[[object$formula_id]] %in% predict_ids, , drop = FALSE]
        }
        pred <- stats::predict(fit, newdata = platforms[keep],
          platform_names = as.character(keep), covariates = cov,
          max_models = max_models, verbose = verbose)
        flat <- as.data.frame(pred)
        if (!is.null(flat) && nrow(flat)) {
          idx <- match(pr$id, flat$id)
          pr$prediction <- flat$predict[idx]
        }
      }
      audits[[length(audits) + 1L]] <- list(round = r, fold = fold,
        seed = fold_seed, train_ids = train_ids, test_ids = test_ids,
        modelled_subgroups = fitted_groups,
        train_centers = if (is.null(fit)) NULL else fit$data2[[4]],
        train_scales = if (is.null(fit)) NULL else fit$data2[[5]])
      round_rows[[fold]] <- pr
      for (j in seq_along(columns)) {
        keep <- if (columns[j] == "all") rep(TRUE, nrow(pr)) else pr$subgroup == columns[j]
        fold_scores[fold, j] <- .imr_cv_score(pr[keep, , drop = FALSE], type)
        if (is.na(fold_scores[fold, j])) undefined <- undefined + 1L
      }
      rm(fit)
    }
    pr <- do.call(rbind, round_rows)
    for (j in seq_along(columns)) {
      ix <- if (columns[j] == "all") rep(TRUE, nrow(pr)) else pr$subgroup == columns[j]
      total[r, j] <- .imr_cv_score(pr[ix, , drop = FALSE], type)
      missing[r, j] <- sum(is.na(pr$prediction[ix]))
      subset[r, j] <- mean(fold_scores[, j])
    }
    predictions[[r]] <- pr
  }
  if (any(missing[, "all"] > 0L)) .imr_warn("Some test subjects were not predicted after training-fold subgroup filtering; inspect summary() for coverage before interpreting scores.")
  if (undefined > 0L || anyNA(total)) .imr_warn("Some CV scores are undefined (no comparable survival pairs, a single class, or no predictions); NA values are retained.")
  result <- list(pooled = total, fold_mean = subset,
    predictions = do.call(rbind, predictions), n_unpredicted = missing)
  result$metric <- switch(type, right.censored = "C-index", binary = "AUC", continuous = "MSE")
  result$validation <- "training-refit"
  result$folds <- folds
  result$training_audit <- audits
  result$settings <- list(k = k, rounds = rounds, max_models = max_models,
    seed = seed, fit_settings = st)
  structure(result, class = "imr_cv")
}

.imr_cv_subset <- function(dat, ids) {
  subset <- function(x) if (is.null(x)) NULL else x[x$id %in% ids, , drop = FALSE]
  list(platforms = lapply(dat$platforms, subset), outcome = subset(dat$outcome),
    covariates = subset(dat$covariates))
}

.imr_cv_validate_folds <- function(folds, ids, k, rounds) {
  if (!is.data.frame(folds) || !all(c("id", "round", "fold") %in% names(folds)))
    .imr_abort("`folds` must contain id, round and fold columns.")
  if (anyNA(folds) || any(!folds$round %in% seq_len(rounds)) || any(!folds$fold %in% seq_len(k)))
    .imr_abort("Invalid fold or round labels.")
  for (r in seq_len(rounds)) {
    f <- folds[folds$round == r, , drop = FALSE]
    if (anyDuplicated(f$id) || !setequal(f$id, ids) || !setequal(f$fold, seq_len(k)))
      .imr_abort("Each round must assign every evaluated ID exactly once to a valid fold.")
  }
  invisible(TRUE)
}

.imr_cv_score <- function(data, type) {
  data <- data[!is.na(data$prediction), , drop = FALSE]
  if (!nrow(data)) return(NA_real_)
  p <- data$prediction
  if (any(!is.finite(p))) .imr_abort("Non-finite out-of-fold predictions.")
  # The response columns follow id/subgroup/round/fold/prediction.
  y <- data[[6L]]
  if (type == "continuous") return(mean((p - y)^2))
  if (type == "binary") {
    n1 <- sum(y == 1); n0 <- sum(y == 0)
    if (!n1 || !n0) return(NA_real_)
    return((sum(rank(p, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0))
  }
  event <- data[[7L]]; numerator <- denominator <- 0
  if (length(y) < 2L) return(NA_real_)
  for (i in seq_len(length(y) - 1L)) {
    j <- seq.int(i + 1L, length(y))
    first <- (y[i] < y[j] & event[i] == 1) | (y[i] == y[j] & event[i] == 1 & event[j] == 0)
    second <- (y[j] < y[i] & event[j] == 1) | (y[j] == y[i] & event[j] == 1 & event[i] == 0)
    numerator <- numerator + sum((p[i] < p[j]) * first + .5 * (p[i] == p[j]) * first +
      (p[j] < p[i]) * second + .5 * (p[i] == p[j]) * second)
    denominator <- denominator + sum(first | second)
  }
  if (!denominator) NA_real_ else numerator / denominator
}

#' Inspect cross-validation results
#'
#' @param x,object An imr_cv result or its summary for printing or subsetting.
#' @param type Pool held-out predictions within each round or average
#'   fold scores within the round. Undefined scores are retained.
#' @param row.names,optional Reserved data frame arguments.
#' @param ... For subsetting a summary, standard data frame indices and
#'   the optional `drop` argument. Reserved for other methods.
#' @return cv_scores() gives a matrix with one row per round, one column
#'   per eligible availability subgroup and an overall `all` column.
#'   cv_folds() returns fold assignments and cv_audit() the per-fold
#'   training records. as.data.frame() returns all held-out rows. summary()
#'   reports means and between-round standard deviations of pooled scores,
#'   the mean of fold scores and coverage over all rounds, including counts
#'   of missing predictions. Subsets that remain data frames retain the
#'   metric, number of folds and number of rounds. Print methods return
#'   their input invisibly.
#' @export
cv_scores <- function(object, type = c("pooled", "fold_mean")) {
  .imr_require(object, "imr_cv")
  object[[match.arg(type)]]
}

#' @rdname cv_scores
#' @export
cv_folds <- function(object) {
  .imr_require(object, "imr_cv")
  object$folds
}

#' @rdname cv_scores
#' @export
cv_audit <- function(object) {
  .imr_require(object, "imr_cv")
  object$training_audit
}

#' @rdname cv_scores
#' @export
as.data.frame.imr_cv <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$predictions
}

#' @rdname cv_scores
#' @export
summary.imr_cv <- function(object, ...) {
  scores <- cv_scores(object)
  rows <- as.data.frame(object)
  groups <- colnames(scores)
  n <- vapply(groups, function(g) {
    if (g == "all") nrow(rows) else sum(rows$subgroup == g)
  }, integer(1))
  predicted <- n - colSums(object$n_unpredicted)
  d <- data.frame(subgroup = groups, pooled = colMeans(scores),
                  sd = apply(scores, 2L, stats::sd),
                  fold_mean = colMeans(cv_scores(object, "fold_mean")),
                  predicted = predicted, missing = n - predicted, coverage = predicted / n,
                  row.names = NULL)
  structure(d, class = c("summary.imr_cv", "data.frame"), metric = object$metric,
            k = object$settings$k, rounds = object$settings$rounds)
}

#' @rdname cv_scores
#' @export
`[.summary.imr_cv` <- function(x, ...) {
  out <- NextMethod("[")
  # Column selection by [.data.frame can drop the summary's attributes.
  if (is.data.frame(out)) {
    for (key in c("metric", "k", "rounds")) {
      attr(out, key) <- attr(x, key, exact = TRUE)
    }
  }
  out
}

#' @rdname cv_scores
#' @export
print.summary.imr_cv <- function(x, ...) {
  rounds <- attr(x, "rounds")
  cat(sprintf("%d-fold cross-validation (%d %s), %s\n",
              attr(x, "k"), rounds, if (rounds == 1L) "round" else "rounds",
              attr(x, "metric")))
  display <- x
  if (rounds == 1L && ncol(display) > 1L) display$sd <- NULL
  print.data.frame(display, digits = 4, row.names = FALSE)
  invisible(x)
}

#' @rdname cv_scores
#' @export
print.imr_cv <- function(x, ...) {
  print(summary(x))
  invisible(x)
}
