#' Cross-Validated Predictive Accuracy by Training-Fold Refitting
#'
#' Each fold reruns preprocessing, variable selection, latent-response
#' augmentation and MCMC using training subjects only, then calls [predict.imr()].
#' All hyperparameters and MCMC budgets are copied from the original user inputs.
#' This replaces the post-fit evaluator in versions <= 0.1.3; no legacy mode is
#' provided. Previously reported CV scores must be recomputed.
#'
#' @param object An `imr` fit created by the current version. Old objects without
#'   `fit_settings` must be refitted.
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
#' status for survival or class for binary outcomes. Rare classes can still be
#' absent from a test fold; undefined AUC/C-index values are `NA`, with a warning.
#' Each training fit applies its own `ssize` filter. Unmodelled test subjects
#' remain in `predictions` with missing predictions and are counted explicitly.
#' All raw input subjects are evaluated; the `all` column also counts subgroups
#' absent from the full fit. Report coverage alongside accuracy: pooled metrics
#' use predicted subjects only.
#' Formula transformations are reconstructed from the original training rows;
#' test data use the training factor levels and transformation bases. Unseen
#' factor levels fail explicitly. Any tuning or screening performed before the
#' supplied inputs is outside this CV and requires a separate nested procedure.
#' Runtime requires `k * rounds` MCMC fits. Budgets are not silently shortened.
#'
#' @return A list containing `total_cindex` and `subset_cindex` matrices, each
#'   `rounds` by `(fitted subgroups + 1)`. The former scores pooled out-of-fold
#'   predictions per round; the latter averages fold-level scores without
#'   discarding undefined values. `predictions` records every evaluated subject,
#'   prediction, response, round and fold. `n_unpredicted` is a matrix of missing
#'   prediction counts with the same shape. Attributes record the metric,
#'   actual folds, fold seeds and training/test audit metadata.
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
      data.frame(id = av$id, round = r, fold = f)
    })
    folds <- do.call(rbind, assignments)
  }
  .imr_cv_validate_folds(folds, av$id, k, rounds)
  if (!is.null(object$formula) && is.null(object$formula_data))
    .imr_abort("Formula fit has no original formula data; refit with the current version.")
  columns <- c(object$model_bitstrings, "all")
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
        if (!is.null(object$formula)) {
          raw <- object$formula_data
          cov <- raw[raw[[object$formula_id]] %in% predict_ids, , drop = FALSE]
        }
        pred <- stats::predict(fit, newdata = platforms[keep],
          platform_names = as.character(keep), covariates = cov,
          max_models = max_models, verbose = verbose)
        flat <- do.call(rbind, pred)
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
  if (any(missing[, "all"] > 0L)) .imr_warn("Some test subjects were not predicted after training-fold subgroup filtering; inspect `n_unpredicted` and coverage before interpreting scores.")
  if (undefined > 0L || anyNA(total)) .imr_warn("Some CV scores are undefined (no comparable survival pairs, a single class, or no predictions); NA values are retained.")
  result <- list(total_cindex = total, subset_cindex = subset,
    predictions = do.call(rbind, predictions), n_unpredicted = missing)
  attr(result, "metric") <- switch(type, right.censored = "C-index", binary = "AUC", continuous = "MSE")
  attr(result, "validation") <- "training-refit"
  attr(result, "folds") <- folds
  attr(result, "training_audit") <- audits
  attr(result, "settings") <- list(k = k, rounds = rounds, max_models = max_models,
    seed = seed, fit_settings = st)
  result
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
