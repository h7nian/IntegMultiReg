#' Predict Outcomes for New Subjects
#'
#' @description
#' `predict()` method for objects of class `"imr"` produced by [imr()].  New
#' subjects are matched to the availability subgroup models learned during
#' training, missing platforms are handled automatically, and the
#' test features are standardized with the training set's centring and scaling
#' factors before Bayesian model averaging.
#'
#' @param object A fitted object of class `"imr"` returned by [imr()].
#' @param newdata Omit for fitted values. Otherwise supply a list of data frames with the new platform measurements, or
#'   an [imr_data()] object created for prediction. When an `imr_data` object is
#'   supplied, its covariates are used automatically.
#'   Each data frame must include `id` as the first column, followed by finite
#'   numeric feature columns matching the corresponding training platform.
#'   When `platform_names` is `NULL`, named lists are matched to the fitted
#'   platform names; every name must be non-empty, known and unique. Partially
#'   named lists are rejected. Unnamed lists follow the training platform order.
#' @param platform_names A character vector giving, for each element of
#'   `newdata`, the index (`"1"`, `"2"`, ...) of the corresponding training
#'   platform. Defaults to `NULL`, which matches a named list by name and an
#'   unnamed list by position. Explicit indices take precedence over list names.
#' @param covariates An optional data frame of clinical covariates for the test
#'   subjects, including `id` as the first column.  Required when the model was
#'   fitted with covariates and ignored with a warning when it was not.
#'   For a formula fit, supply the original predictor columns (including factors
#'   and variables used in transformations). The training terms, factor levels
#'   and contrasts are reused. Direct `poly()` and `scale()` terms use the
#'   polynomial basis and centring or scaling constants fitted on the training
#'   data. See [imr()] for custom transformations. The training identifier
#'   name is also accepted.
#'   Alternatively, an already encoded numeric model matrix may be supplied as
#'   a data frame with `id` and exactly the fitted covariate column names.
#' @param max_models Integer; the maximum number of distinct selection models
#'   (gamma configurations) used for Bayesian model averaging.  Default `100`.
#' @param verbose Logical; if `TRUE`, print the C routine's diagnostics.
#'   Defaults to `FALSE`.
#' @param ... Unused; present for S3 compatibility.
#'
#' @details
#' Each subject needs an observed platform and any required covariates.
#' For binary responses the sampler applies the probit link before model
#' averaging. Continuous predictions use the response scale. For survival
#' fits the default is log time. Exponentiating gives a transformed point
#' estimate. See [predict.imr_posterior()] for time-scale intervals.
#'
#' @return An `imr_prediction` object grouped by modeled subgroup.
#'   Convert it with `as.data.frame()` to see the subject identifier,
#'   subgroup, prediction and reason for any missing prediction.
#'   Fitted values use the same scale. The method `nobs()` counts
#'   modeled subjects.
#' @seealso [imr()], [cv_imr()]
#'
#' @examples
#' \donttest{
#' data("simIMR_binary", package = "IntegMultiReg")
#' fit <- imr(
#'   simIMR_binary,
#'   nu = c(-4, -3, -4), sample_mcmc = c(200, 100), ssize = 5, seed = 1
#' )
#' head(as.data.frame(fitted(fit)))
#' summary(predict(fit, newdata = simIMR_binary))
#' }
#' @export
predict.imr <- function(object, newdata = NULL, platform_names = NULL,
                        covariates = NULL, max_models = 100,
                        verbose = FALSE, ...) {
  if (is.null(newdata)) {
    if (!is.null(platform_names) || !is.null(covariates)) {
      .imr_abort("Supply newdata when specifying platform names or covariates.")
    }
    return(stats::fitted(object, max_models = max_models, verbose = verbose))
  }
  .imr_point_prediction(object, newdata, platform_names, covariates, max_models, verbose)
}

#' @rdname predict.imr
#' @export
fitted.imr <- function(object, max_models = 100, verbose = FALSE, ...) {
  .imr_point_prediction(object, NULL, NULL, NULL, max_models, verbose)
}

#' @rdname predict.imr
#' @export
nobs.imr <- function(object, ...) sum(subgroup_sizes(object))

.imr_point_prediction <- function(object, newdata, platform_names, covariates,
                                  max_models, verbose) {
  .imr_check_flag(verbose, "verbose")
  max_models <- .imr_check_integer_scalar(max_models, "max_models", min = 1)
  inputs <- .imr_prediction_inputs(object, newdata, platform_names, covariates)
  if (!is.null(inputs$empty)) return(.imr_predictions(inputs$empty, inputs$excluded))
  .imr_check_mrf_size(object$data1[[2]], object$platform_names)
  x_train <- inputs$x_train
  x_test <- inputs$x_test
  cova_test <- inputs$cova_test
  sample_ids <- inputs$sample_ids
  samplesize_test <- inputs$samplesize_test
  model_names <- inputs$model_names
  n_platform <- inputs$n_platform
  type_outcome <- object$type_outcome
  method <- object$method
  method_c <- as.character(method)
  results <- .quietly(verbose, .Call("mainFunctionPredictionTest",
    h0_c = object$list_hyperpara[1],
    hh_c = object$list_hyperpara[2],
    alpha_c = object$list_hyperpara[3],
    psi_c = object$list_hyperpara[4],
    alpha0_c = object$list_hyperpara[5],
    beta0_c = object$list_hyperpara[6],
    seed_c = object$list_hyperpara[7],
    nu_c = object$list_hyperpara[8:(7 + n_platform)],
    y_latent = object$estimate_latent_y,
    gam_sample_c = object$gam_sample,
    theta_c = object$theta_mean,
    method_c = method_c,
    n_platform_c = as.integer(n_platform),
    platform_models_c = object$data1[[2]],
    model_platforms_c = object$data1[[3]],
    n_models = as.integer(object$data1[[4]]),
    sample_size = as.integer(object$data1[[5]]),
    n_features = as.integer(object$data1[[6]]),
    n_cov = as.integer(object$data1[[7]]),
    x_filtered = x_train,
    cov_list = object$data2[[3]],
    ## data1[[9]] is the number of retained MCMC draws (= length(gam_sample));
    ## it indexes the draws used for Bayesian model averaging.
    sample = as.integer(object$data1[[9]]),
    x_test = x_test,
    c_test = cova_test,
    samplesize_test_c = as.integer(samplesize_test),
    max_models_pred = as.integer(max_models),
    type_outcome = as.integer(switch(type_outcome, right.censored = 1, binary = 2, continuous = 3))
  ))
  names(results) <- model_names
  res <- mapply(function(x, y) {
    data.frame(id = x, predict = y, row.names = NULL, stringsAsFactors = FALSE)
  }, sample_ids, results, SIMPLIFY = FALSE)

  names(res) <- paste("model:", model_names, sep = "")
  .imr_predictions(res, inputs$excluded)
}

#' @keywords internal
#' @noRd
.imr_prediction_covariates <- function(object, covariates) {
  if (!is.data.frame(covariates)) {
    .imr_abort("`covariates` must be a data frame.")
  }
  id <- if ("id" %in% names(covariates)) "id" else object$formula_id
  if (is.null(id) || !id %in% names(covariates)) {
    .imr_abort("`covariates` must contain the subject identifier column.")
  }
  ids <- covariates[[id]]
  .imr_check_id_frame(data.frame(id = ids), "covariates",
                      require_rows = FALSE, require_features = FALSE)
  tt <- stats::delete.response(object$terms)
  variables <- intersect(all.vars(tt), names(object$formula_data))
  if (!all(variables %in% names(covariates))) {
    # Preserve the component-wise interface for explicitly encoded matrices.
    if (identical(setdiff(names(covariates), id), object$covariate_names)) {
      names(covariates)[names(covariates) == id] <- "id"
      return(covariates[, c("id", object$covariate_names), drop = FALSE])
    }
    .imr_abort(sprintf("`covariates` is missing formula variable(s): %s.",
                       paste(setdiff(variables, names(covariates)), collapse = ", ")))
  }
  .imr_check_formula_transforms(tt, names(covariates))
  mf <- stats::model.frame(tt, data = covariates, na.action = stats::na.fail,
                            xlev = object$xlevels)
  mm <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
  mm <- mm[, attr(mm, "assign") != 0L, drop = FALSE]
  if (nrow(mm) != length(ids) ||
      !identical(colnames(mm), object$covariate_names)) {
    .imr_abort("Formula covariates do not match the training model matrix.")
  }
  data.frame(id = ids, mm, check.names = FALSE, row.names = NULL)
}

# Shared routing/standardization for point and posterior predictions.
.imr_prediction_inputs <- function(object, newdata, platform_names, covariates) {
  if (!inherits(object, "imr")) {
    .imr_abort("`object` must be an `imr` object returned by `imr()`.")
  }
  n_platform <- as.integer(object$data1[[1]])
  n_cov <- as.integer(object$data1[[7]])

  training <- is.null(newdata)
  if (training) {
    if (!is.null(platform_names) || !is.null(covariates)) {
      .imr_abort("Supply newdata when specifying platform names or covariates.")
    }
    newdata <- object$input_data
  }
  if (inherits(newdata, "imr_data")) {
    validate_imr_data(newdata)
    if (!is.null(covariates)) {
      .imr_abort(
        "Supply covariates either inside `newdata` or through `covariates`, not both."
      )
    }
    covariates <- newdata$covariates
    if (is.null(platform_names)) {
      matched <- match(names(newdata$platforms), object$platform_names)
      if (anyNA(matched) || anyDuplicated(matched)) {
        .imr_abort(paste0(
          "Platform names in `newdata` must uniquely match the fitted model: ",
          paste(object$platform_names, collapse = ", "), "."
        ))
      }
      platform_names <- as.character(matched)
    }
    newdata <- newdata$platforms
  }

  if (!is.list(newdata) || length(newdata) == 0L) {
    .imr_abort("`newdata` must be a non-empty list of data frames.")
  }
  if (length(newdata) > n_platform) {
    .imr_abort("`newdata` cannot contain more platforms than the fitted model.")
  }

  if (is.null(platform_names)) {
    supplied_names <- names(newdata)
    if (is.null(supplied_names)) {
      platform_names <- as.character(seq_along(newdata))
    } else {
      matched <- match(supplied_names, object$platform_names)
      if (anyNA(supplied_names) || any(!nzchar(supplied_names)) ||
          anyNA(matched) || anyDuplicated(matched)) {
        .imr_abort(paste0(
          "Platform names in `newdata` must be non-empty and uniquely match the fitted model: ",
          paste(object$platform_names, collapse = ", "), "."
        ))
      }
      platform_names <- as.character(matched)
    }
  } else {
    if (length(platform_names) != length(newdata)) {
      .imr_abort("`platform_names` must have the same length as `newdata`.")
    }
    platform_names <- as.character(platform_names)
    if (anyNA(platform_names) || anyDuplicated(platform_names)) {
      .imr_abort("`platform_names` must not contain missing or duplicated values.")
    }
    valid_platforms <- as.character(seq_len(n_platform))
    if (any(!platform_names %in% valid_platforms)) {
      .imr_abort(sprintf(
        "`platform_names` must use training platform indices in {%s}.",
        paste(valid_platforms, collapse = ", ")
      ))
    }
  }
  names(newdata) <- platform_names
  model_names <- names((object$data2[[1]])) ### binary indicators of platforms active in each subgroup

  for (i in seq_along(newdata)) {
    arg <- sprintf("newdata[[%d]]", i)
    platform_index <- as.integer(platform_names[i])
    .imr_check_id_frame(newdata[[i]], arg, require_rows = FALSE)
    .imr_check_numeric_columns(newdata[[i]], arg)
    expected_n <- object$data1[[6]][platform_index]
    if (ncol(newdata[[i]]) - 1L != expected_n) {
      .imr_abort(sprintf(
        "`%s` must contain %d feature column(s) for training platform %s.",
        arg, expected_n, platform_names[i]
      ))
    }
    expected_names <- object$feature_names[[platform_index]]
    if (!is.null(expected_names) &&
        !identical(colnames(newdata[[i]])[-1], expected_names)) {
      .imr_abort(sprintf(
        "Feature columns in `%s` must match the training feature names.",
        arg
      ))
    }
  }

  if (n_cov > 0L && is.null(covariates)) {
    .imr_abort("`covariates` is required because the model was fitted with covariates.")
  }
  if (n_cov == 0L && !is.null(covariates)) {
    .imr_warn(
      "`covariates` was supplied, but the model was fitted without covariates; ignoring it."
    )
    covariates <- NULL
  }
  if (!is.null(covariates)) {
    if (!training && !is.null(object$terms)) {
      covariates <- .imr_prediction_covariates(object, covariates)
    }
    .imr_check_id_frame(covariates, "covariates", require_rows = FALSE)
    .imr_check_numeric_columns(covariates, "covariates")
    if (ncol(covariates) - 1L != n_cov) {
      .imr_abort(sprintf(
        "`covariates` must contain %d covariate column(s).", n_cov
      ))
    }
    expected_covariates <- object$covariate_names
    if (!is.null(expected_covariates) && length(expected_covariates) > 0L &&
        !identical(colnames(covariates)[-1], expected_covariates)) {
      .imr_abort("Columns in `covariates` must match the training covariate names.")
    }
  }

  all_ids <- .imr_platform_ids(newdata)
  if (!length(all_ids)) {
    .imr_warn("No subjects have both the required covariates and at least one platform.")
    return(list(empty = .imr_empty_predictions(model_names)))
  }
  # Rows correspond to subjects and columns correspond to platforms.
  presence <- data.frame(do.call(cbind, lapply(newdata, function(df) {
    all_ids %in% df$id
  })))
  names(presence) <- platform_names
  not_active_platform <- setdiff(as.character(1:n_platform), names(presence))
  for (l in not_active_platform) {
    presence[[l]] <- rep(FALSE, length(all_ids))
  }
  presence <- presence[, as.character(c(1:n_platform)), drop = FALSE]

  bitstrings <- apply(
    presence, 1,
    function(x) paste(as.integer(rev(x)), collapse = "")
  )

  reason <- rep(NA_character_, length(all_ids))
  reason[!bitstrings %in% model_names] <- "unmodeled subgroup"
  if (!is.null(covariates)) reason[!all_ids %in% covariates$id] <- "missing covariates"
  if (training) {
    reason[!all_ids %in% object$input_data$outcome$id] <- "missing outcome"
  }
  excluded <- data.frame(id = all_ids, subgroup = bitstrings, reason = reason,
                         row.names = NULL)[!is.na(reason), , drop = FALSE]
  rownames(excluded) <- NULL
  if (!training && any(reason == "unmodeled subgroup", na.rm = TRUE)) {
    .imr_warn(sprintf("%d subject(s) do not belong to availability subgroup models retained during training and were not predicted.",
                      sum(reason == "unmodeled subgroup", na.rm = TRUE)))
  }
  if (all(!is.na(reason))) {
    if (all(reason == "missing covariates")) {
      .imr_warn("No subjects have both the required covariates and at least one platform.")
    }
    return(list(empty = .imr_empty_predictions(model_names), excluded = excluded))
  }
  all_ids <- all_ids[is.na(reason)]
  bitstrings <- bitstrings[is.na(reason)]
  x_train <- object$data2[[1]]
  unique_patterns <- model_names
  platforms <- newdata
  for (l in not_active_platform) {
    platforms[[l]] <- data.frame(matrix(nrow = 0, ncol = ncol(x_train[[1]][[as.numeric(l)]])))
  }

  platforms <- platforms[as.character(c(1:n_platform))]
  nplat <- n_platform
  x_test <- list()
  sample_ids <- list()

  for (pat in unique_patterns) {
    subgroup_ids <- all_ids[bitstrings == pat]
    subgroup_list <- vector("list", nplat)
    names(subgroup_list) <- paste0("platform", seq_len(nplat))
    for (i in seq_len(nplat)) {
      bit <- substr(pat, nplat - i + 1, nplat - i + 1)
      if (bit == "1") {
        subgroup_list[[i]] <- .imr_match_rows(
          platforms[[i]], subgroup_ids, sprintf("newdata platform %d", i)
        )
      } else {
        subgroup_list[[i]] <- platforms[[i]][FALSE, , drop = FALSE]
      }
    }
    sample_ids[[pat]] <- subgroup_ids
    x_test[[pat]] <- subgroup_list
  }

  ### Create a vector that shows the presence of models in the test data
  samplesize_test <- unlist(lapply(sample_ids, length))
  if (!is.null(covariates)) {
    cova_test <- lapply(sample_ids, function(x) {
      .imr_match_rows(covariates, x, "covariates")
    })
  } else {
    cova_test <- lapply(sample_ids, function(x) matrix(numeric(0), nrow = length(x), ncol = 0))
  }
  x_test <- lapply(x_test, function(subgroup) {
    lapply(subgroup, function(platform_data) {
      if (is.data.frame(platform_data) && "id" %in% colnames(platform_data)) {
        mat <- as.matrix(platform_data[, -1, drop = FALSE])
      } else if (!is.null(colnames(platform_data)) &&
        colnames(platform_data)[1] == "id") {
        mat <- as.matrix(platform_data[, -1, drop = FALSE])
      } else {
        mat <- as.matrix(platform_data)
      }
      storage.mode(mat) <- "double"
      return(mat)
    })
  })

  if (!is.null(covariates)) {
    cova_test <- lapply(
      seq_along(cova_test),
      function(i) as.matrix(cova_test[[i]][, -1, drop = FALSE])
    )
  }

  norm_mean <- object$data2[[4]]
  norm_sd <- object$data2[[5]]

  x_test <- normalize_nested_list_known_mean_sd(x_test, norm_mean, norm_sd)

  mean_cov <- object$data2[[6]]
  sd_cov <- object$data2[[7]]

  if (!is.null(covariates)) {
    cova_test <- mapply(normalize_matrix_known_mean_variance,
      cova_test, mean_cov, sd_cov,
      SIMPLIFY = FALSE
    )
  }

  list(excluded = excluded, x_train = x_train, x_test = x_test, cova_test = cova_test,
       sample_ids = sample_ids, samplesize_test = samplesize_test,
       model_names = model_names, n_platform = n_platform)
}
