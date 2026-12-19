#' Fit the Integrative Bayesian Multi-Platform Regression Model
#'
#' @description
#' `imr()` fits the integrative multi-regression (IMR) model of Chekouo et al.
#' (2017) by Markov chain Monte Carlo (MCMC).
#' It identifies biomarkers associated with a time-to-event, binary or
#' continuous outcome while borrowing information across all subjects,
#' regardless of which platforms each subject has measured.  Subjects are
#' partitioned into availability subgroups defined by their pattern of platform
#' availability; one regression is built per subgroup and information is shared
#' across subgroups through a Markov random field (MRF) prior on the
#' variable-selection indicators together with non-local priors on the
#' regression coefficients.  The sampler is implemented in C for efficiency.
#'
#' The arguments are grouped by the orthogonal aspect of the analysis that each
#' one controls: the *data* (`platform_data_list`, `outcome`, `cov`), the
#' *likelihood* (`type_outcome`), the *model* (`method`), subgroup *filtering*
#' (`ssize`), the *priors* (`nu`, `hh`, `h0`, `sig_alpha_psi`, `thet_alph_bet`),
#' the *computation* (`sample_mcmc`, `seed`) and the *output* (`verbose`).
#'
#' @param platform_data_list An [imr_data()] object, a formula or a list of
#'   data frames, one per platform. For the list interface, each
#'   data frame must contain an `id` column (the subject identifier, taken to be
#'   the first column); the remaining columns are finite numeric features
#'   measured on that platform.  Subject identifiers must be unique within each
#'   data frame.  The `id` column links subjects across platforms and to the
#'   outcome and covariate data.
#' @param outcome A data frame containing an `id` column and the response.  For
#'   `type_outcome = "right.censored"` it must also contain the event/censoring
#'   time and a censoring indicator (three columns in total).  For `"binary"`
#'   the response must be coded 0/1 and for `"continuous"` it is a numeric
#'   response (two columns in total).  The `id` column must be first and unique.
#' @param cov An optional data frame of clinical covariates including an `id`
#'   column followed by finite numeric covariates.  Covariates are always
#'   included in every regression (they are not subject to selection).  Defaults
#'   to `NULL` (no covariates).
#' @param type_outcome Character string specifying the outcome type, one of
#'   `"right.censored"` (default), `"binary"` or `"continuous"`.
#' @param method Character string specifying the method, `"IMR"` (default) for
#'   the integrative model that shares information across subgroups via the MRF
#'   prior, or `"BMS"` for the non-integrative Bayesian multi-step variant that
#'   fits each subgroup independently (MRF interaction parameters set to zero).
#' @param ssize Retain an availability subgroup only if its size is
#'   strictly greater than `ssize` (default `30`).
#' @param nu A numeric vector of MRF sparsity parameters, one value per
#'   platform, controlling the prior sparsity of the selected features.
#'   The default is -3 for each platform.
#' @param hh Scale of the non-local (product moment) prior on the slab
#'   regression effects (default `0.087`).
#' @param h0 pMOM prior scale for the always-included intercept and clinical
#'   coefficients (default `10000`), corresponding to tau_0 in the original
#'   paper. This is not the marginal prior variance.
#' @param sig_alpha_psi Shape and rate of the inverse-gamma prior for
#'   the residual variance, defaulting to 0.001 each. For binary outcomes
#'   the sampler fixes both parameters at 100000 to concentrate the
#'   variance near one for probit identification.
#' @param thet_alph_bet Length-2 numeric vector with the shape and rate of the
#'   gamma prior on the MRF interaction parameters theta, which borrow
#'   information across subgroups (default `c(40, 10)`).
#' @param sample_mcmc An integer vector `c(n_retained, n_burnin)` giving the
#'   number of post-burn-in draws to retain and the number of burn-in
#'   iterations to discard.  The sampler runs `n_retained + n_burnin`
#'   iterations in total, so the returned `log_posterior` has
#'   `sum(sample_mcmc)` entries.  Default is `c(2000, 1000)`.
#' @param seed Optional integer seed for the sampler.  If `NULL` (the default) a
#'   seed is drawn from the current R RNG state, so a run is reproducible
#'   whenever [set.seed()] is called beforehand or an explicit `seed` is passed.
#' @param verbose Logical; if `TRUE`, print the sampler's progress and
#'   diagnostics to the console.  Defaults to `FALSE` (quiet).
#' @param survival_scale The default log scale transforms positive event
#'   and censoring times internally. The identity scale uses raw times.
#'   Applies only to right-censored outcomes.
#' @param ... Additional fitting arguments passed from the formula or
#'   `imr_data` method to the default method. Unused arguments are rejected.
#'
#' @details
#' Selection updates combine local flips/swaps with subgroup blocks and
#' model-size-preserving feature exchanges. Censored latent responses use a
#' truncated Student-t proposal with a Metropolis-Hastings correction against
#' the original non-local score. These updates change finite-chain trajectories,
#' not the likelihood or prior specification. Inspect multichain diagnostics
#' before interpreting marginal inclusion probabilities.
#'
#' Formula predictors can include factors, interactions and row-wise
#' transformations such as `I(age^2)`. Use `poly(age, 2)` or `scale(age)`
#' directly as formula terms to retain their training parameters. For
#' centring alone, use `scale(age, scale = FALSE)`. The formula interface
#' rejects expressions such as `I(age - mean(age))` that would recompute
#' a sample statistic on new subjects. Supply fixed breakpoints to `cut()`,
#' for example `cut(age, breaks = c(-Inf, 45, 65, Inf))`. Weighted means and
#' cumulative sums also depend on other rows. Custom transformations should act
#' on each row independently or retain their fitted parameters through
#' [stats::makepredictcall()].
#'
#' The log MRF normalizing constant is computed by enumerating binary
#' selection configurations and rescaling large weights before exponentiation.
#' The cost grows exponentially with the number of retained
#' availability subgroups containing a given platform. Both `"IMR"` and
#' `"BMS"` support at most 30 such subgroups per platform after filtering
#' by `ssize`.
#'
#' All feature and covariate data are standardized internally (mean 0, standard
#' deviation 1); the centring and scaling factors are stored in the returned
#' object so that [predict.imr()] can apply the same transformation to new
#' subjects.  For right-censored outcomes the latent log-survival times of
#' censored subjects are imputed within the sampler; for binary outcomes a
#' probit data-augmentation latent variable is sampled.
#'
#' @return An `imr` fit with training data and controls for prediction
#'   and cross-validation. Extract mPIP matrices with [inclusion_probabilities()].
#'   Use [posterior_summary()] to inspect selection and interactions.
#'   For working responses see [latent_responses()]. For regression
#'   effects see [posterior_draws()].
#'
#' @references
#' Chekouo T, Stingo FC, Doecke JD, Do K-A (2017). "A Bayesian Integrative
#' Approach for Multi-Platform Genomic Data: A Kidney Cancer Case Study."
#' \emph{Biometrics}, \strong{73}(2), 615--624. \doi{10.1111/biom.12587}
#'
#' @seealso [predict.imr()], [cv_imr()], [summary.imr()], [plot.imr()]
#'
#' @examples
#' \donttest{
#' data("simIMR_binary", package = "IntegMultiReg")
#' fit <- imr(
#'   simIMR_binary,
#'   nu = c(-4, -3, -4),
#'   sample_mcmc = c(200, 100),
#'   ssize = 5,
#'   seed = 1
#' )
#' fit
#' }
#' @export
imr <- function(platform_data_list = NULL, ..., formula = NULL) {
  if (!is.null(formula)) {
    if (!is.null(platform_data_list)) {
      .imr_abort("Supply either `formula` or `platform_data_list`, not both.")
    }
    fit <- imr.formula(formula, ...)
    fit$call <- match.call()
    return(fit)
  }
  if (is.null(platform_data_list)) {
    .imr_abort("Supply model inputs or a `formula`.")
  }
  UseMethod("imr")
}

#' @rdname imr
#' @export
imr.default <- function(platform_data_list,
                                           outcome,
                                           cov = NULL,
                                           type_outcome = c("right.censored", "binary", "continuous"),
                                           method = c("IMR", "BMS"),
                                           ssize = 30,
                                           nu = rep(-3, length(platform_data_list)),
                                           hh = 0.087,
                                           h0 = 10000,
                                           sig_alpha_psi = c(0.001, 0.001),
                                           thet_alph_bet = c(40, 10),
                                           sample_mcmc = c(2000, 1000),
                                           seed = NULL,
                                           verbose = FALSE,
                                           survival_scale = c("log", "identity"),
                                           ...) {
  dots <- list(...)
  if (length(dots) > 0L) {
    .imr_abort(sprintf("Unused argument: `%s`.", names(dots)[1L]))
  }
  cl <- match.call()
  cl[[1L]] <- quote(imr)
  type_outcome <- match.arg(type_outcome)
  survival_scale <- match.arg(survival_scale)
  method <- match.arg(method)

  .imr_check_flag(verbose, "verbose")
  validated <- imr_data(
    platforms = platform_data_list,
    outcome = outcome,
    covariates = cov,
    type_outcome = type_outcome
  )
  platform_data_list <- validated$platforms
  outcome <- validated$outcome
  cov <- validated$covariates
  n_platform <- length(platform_data_list)

  ssize <- .imr_check_integer_scalar(ssize, "ssize", min = 0)
  nu <- .imr_check_numeric_vector(nu, "nu", length = n_platform)
  h0 <- .imr_check_numeric_vector(h0, "h0", length = 1, positive = TRUE)
  hh <- .imr_check_numeric_vector(hh, "hh", length = 1, positive = TRUE)
  sig_alpha_psi <- .imr_check_numeric_vector(
    sig_alpha_psi, "sig_alpha_psi", length = 2, positive = TRUE
  )
  thet_alph_bet <- .imr_check_numeric_vector(
    thet_alph_bet, "thet_alph_bet", length = 2, positive = TRUE
  )
  sample_mcmc <- .imr_check_integer_vector(
    sample_mcmc, "sample_mcmc", length = 2, min = 0
  )
  if (sample_mcmc[1] <= 0L) {
    .imr_abort("`sample_mcmc[1]` (retained draws) must be positive.")
  }
  if (!is.null(seed)) {
    seed <- .imr_check_integer_scalar(seed, "seed", min = 0)
  }

  ## The sampler draws on both R's RNG and a GSL RNG seeded by `seed`.  With an
  ## explicit seed we call set.seed() so the run is fully reproducible; when
  ## `seed` is NULL we instead draw one from the ambient R RNG, so results follow
  ## the user's own set.seed() like other R modelling functions.
  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  } else {
    set.seed(seed)
  }
  type_out <- 1
  if (type_outcome == "binary") {
    type_out <- 2
  } else if (type_outcome == "continuous") {
    type_out <- 3
  }

  ## Record human-readable platform and feature names (the first column of each
  ## platform is the 'id' and is dropped before modelling).
  platform_names <- names(platform_data_list)
  if (is.null(platform_names) || any(platform_names == "")) {
    platform_names <- paste0("platform", seq_len(n_platform))
  }
  feature_names <- lapply(platform_data_list, function(df) colnames(df)[-1])

  dat <- subgroup_data(outcome, cov, platform_data_list)
  n_sample <- sample_mcmc[1]
  n_burnin <- sample_mcmc[2]
  # Prepare scalar parameters.
  h0_c <- as.numeric(h0)
  hh_c <- as.numeric(hh)
  alpha_c <- as.numeric(sig_alpha_psi[1])
  psi_c <- as.numeric(sig_alpha_psi[2])
  if (type_outcome == "binary") {
    # A probit outcome fixes the residual variance at 1 for identifiability
    # (the latent utility is z = eta + e with e ~ N(0, 1)).  The marginal
    # likelihood otherwise integrates sigma^2 out under this inverse-gamma
    # prior, which leaves the latent scale only weakly identified and makes the
    # binary chain drift and mix poorly.  Concentrating the prior at 1 pins
    # sigma^2 = 1; any large shape/rate gives an effectively fixed unit variance.
    probit_unit_variance <- 1e5
    alpha_c <- psi_c <- probit_unit_variance
  }
  alpha0_c <- as.numeric(thet_alph_bet[1])
  beta0_c <- as.numeric(thet_alph_bet[2])
  seed_c <- as.numeric(seed)

  storage.mode(h0_c) <- "double"
  storage.mode(hh_c) <- "double"
  storage.mode(alpha_c) <- "double"
  storage.mode(psi_c) <- "double"
  storage.mode(alpha0_c) <- "double"
  storage.mode(beta0_c) <- "double"
  storage.mode(seed_c) <- "double"

  method_c <- as.character(method)

  #################################################################
  # Process the platform data and extract subgroup id vectors.
  #################################################################
  dat_orig <- dat # Preserve the original data (with "id" columns intact)
  # For each subgroup, extract the id vector from the first nonempty platform.
  dat_ids <- lapply(dat_orig[[3]], function(subgroup) {
    nonempty <- which(sapply(subgroup, function(platform_data) {
      if (is.data.frame(platform_data) && "id" %in% colnames(platform_data)) {
        return(nrow(platform_data))
      } else {
        return(0)
      }
    }) > 0)
    if (length(nonempty) > 0) {
      return(subgroup[[nonempty[1]]]$id)
    } else {
      return(character(0))
    }
  })

  # Now convert the platform data into a list of numeric matrices by dropping
  # the "id" column.
  dat[[3]] <- lapply(dat[[3]], function(subgroup) {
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

  n_features <- as.integer(vapply(
    platform_data_list, function(x) ncol(x) - 1L, integer(1)
  ))
  # Compute representative row counts for each subgroup.
  subgroup_rows <- sapply(dat[[3]], function(subgroup) {
    nonempty <- which(sapply(subgroup, function(mat) nrow(mat)) > 0)
    if (length(nonempty) > 0) {
      nrow(subgroup[[nonempty[1]]])
    } else {
      0
    }
  })

  # Keep only subgroups with more than 'ssize' rows.
  model_index <- as.integer(which(subgroup_rows > ssize))
  if (length(model_index) == 0) {
    .imr_abort(
      "No availability subgroup has more than `ssize` subjects; lower `ssize` or check the data."
    )
  }
  sample_size <- as.integer(subgroup_rows[model_index])

  # Filter the platform data to include only subgroups meeting the threshold.
  dat_filtered <- lapply(dat, function(x) x[model_index])

  # Also filter the original id vectors accordingly.
  subgroup_ids_filtered <- dat_ids[model_index]

  #############################################################
  # Process the response and covariates using the filtered subgroup ids.
  #############################################################
  ### Match ids and drop the id column from the outcome and covariate frames.
  dat_filtered[[1]] <- lapply(
    seq_along(dat_filtered[[1]]),
    function(i) {
      .imr_match_rows(
        dat_filtered[[1]][[i]], subgroup_ids_filtered[[i]], "outcome"
      )[, -1, drop = FALSE]
    }
  )
  if (!is.null(cov)) {
    dat_filtered[[2]] <- lapply(
      seq_along(dat_filtered[[2]]),
      function(i) {
        .imr_match_rows(
          dat_filtered[[2]][[i]], subgroup_ids_filtered[[i]], "cov"
        )[, -1, drop = FALSE]
      }
    )
  }

  dat_normalized <- dat_filtered

  mean_train <- mean_nested_list(dat_filtered[[3]])
  sd_train <- sd_nested_list(dat_filtered[[3]])
  if (!is.null(cov)) {
    mean_cov_train <- lapply(dat_filtered[[2]], mean_matrix)
    sd_cov_train <- lapply(dat_filtered[[2]], sd_matrix)
  } else {
    mean_cov_train <- NULL
    sd_cov_train <- NULL
  }

  dat_normalized[[3]] <- normalize_nested_list(dat_filtered[[3]])
  ### Normalized covariates
  if (!is.null(cov)) {
    dat_normalized[[2]] <- lapply(dat_filtered[[2]], normalize_matrix)
  }
  ## outcome: force double storage (the C sampler reads it with REAL())
  dat_normalized[[1]] <- lapply(dat_filtered[[1]], function(x) {
    m <- as.matrix(x)
    storage.mode(m) <- "double"
    m
  })

  if (verbose) {
    cat("Sample sizes for modelled availability subgroups:", sample_size, "\n")
  }

  ### For each model, list the corresponding platforms involved in the model
  n_models <- length(model_index)

  model_platforms_c <- sapply(1:n_models, function(x) {
    as.integer((seq_along(dat_normalized[[3]][[x]]) - 1)[unlist(lapply(
      seq_along(dat_normalized[[3]][[x]]),
      function(i) nrow(dat_normalized[[3]][[x]][[i]])
    )) > 0])
  }, simplify = FALSE)

  ### For each platform, obtain the model indices where that platform is involved
  platform_models_c <- sapply(1:n_platform, function(x) {
    as.integer((seq(1, n_models) - 1)[unlist(lapply(
      model_platforms_c,
      function(y) (x - 1) %in% y
    ))])
  }, simplify = FALSE)
  .imr_check_mrf_size(platform_models_c, platform_names)

  n_platform_c <- n_platform
  x_filtered <- dat_normalized[[3]]
  y_list <- dat_normalized[[1]]
  if (type_outcome == "right.censored" && survival_scale == "log") {
    y_list <- lapply(y_list, function(y) {
      y[, 1L] <- log(y[, 1L])
      y
    })
  }

  if (!is.null(cov)) {
    n_cov <- ncol(dat_normalized[[2]][[1]])
  } else {
    n_cov <- 0
  }
  if (n_cov == 0) {
    cov_list <- lapply(y_list, function(x) {
      matrix(numeric(0), nrow = nrow(x), ncol = 0)
    })
  } else {
    cov_list <- dat_normalized[[2]]
  }

  nu_c <- as.double(nu)

  ###########################################
  # Call the compiled MCMC sampler.
  ###########################################
  results <- .quietly(verbose, .Call("mainFunction", h0_c, hh_c, alpha_c, psi_c,
    alpha0_c, beta0_c, seed_c, nu_c, method_c,
    n_platform_c = as.integer(n_platform_c),
    platform_models_c = platform_models_c, model_platforms_c = model_platforms_c,
    n_models = as.integer(n_models),
    sample_size = as.integer(sample_size),
    n_features = as.integer(n_features),
    n_cov = as.integer(n_cov),
    x_filtered = x_filtered, y_list = y_list,
    type_outcome = as.integer(type_out),
    cov_list = cov_list,
    sample = as.integer(n_sample),
    burnin = as.integer(n_burnin)
  ))

  results$list_hyperpara <- c(
    h0_c, hh_c, alpha_c, psi_c, alpha0_c, beta0_c, seed_c, nu_c
  )
  # total number of hyper-parameters = 7 + n_platform

  results$data1 <- list(
    n_platform_c, platform_models_c, model_platforms_c,
    n_models, sample_size, n_features, n_cov, type_out,
    n_sample
  )
  results$data2 <- list(
    xx = x_filtered, yy = y_list, cc = cov_list,
    mean_train, sd_train, mean_cov_train, sd_cov_train
  )

  ## Run metadata for the print / summary / plot / predict methods.
  model_bitstrings <- names(x_filtered)
  results$call <- cl
  results$type_outcome <- type_outcome
  results$response_scale <- if (type_outcome == "right.censored") {
    survival_scale
  } else if (type_outcome == "binary") "probit" else "identity"
  results$method <- method
  results$n_platform <- n_platform
  results$platform_names <- platform_names
  results$feature_names <- feature_names
  results$covariate_names <- if (!is.null(cov)) colnames(cov)[-1] else character(0)
  results$model_bitstrings <- model_bitstrings
  results$subject_ids <- stats::setNames(subgroup_ids_filtered, model_bitstrings)
  results$sample_size <- stats::setNames(sample_size, model_bitstrings)
  results$model_platforms <- lapply(model_platforms_c, function(x) x + 1L)
  results$platform_models <- lapply(platform_models_c, function(x) x + 1L)
  results$nu <- nu
  results$ssize <- ssize
  results$sample_mcmc <- c(total = n_sample, burnin = n_burnin)
  results$input_data <- validated
  results$package_version <- as.character(getNamespaceVersion("IntegMultiReg"))
  results$sampler_kernel <- "blocked-selection-and-conditional-censoring"
  results$fit_settings <- list(type_outcome = type_outcome, method = method,
    ssize = ssize, nu = nu, hh = hh, h0 = h0, sig_alpha_psi = sig_alpha_psi,
    thet_alph_bet = thet_alph_bet, sample_mcmc = sample_mcmc,
    survival_scale = survival_scale)

  class(results) <- "imr"
  return(results)
}


#' @rdname imr
#' @param formula A model formula. This named argument is equivalent to passing
#'   the formula as the first argument.
#'   The model always includes an intercept: `0`/`-1` and `offset()` terms are
#'   rejected. The identifier column is excluded when expanding `.`.
#' @param data A data frame used with the formula interface.
#' @param platforms A list of platform data frames used with the formula
#'   interface.
#' @param id Name of the identifier column in `data` and `platforms`.
#' @export
imr.formula <- function(platform_data_list, data, platforms, id = "id",
                        type_outcome = c("right.censored", "binary", "continuous"),
                        ...) {
  formula <- platform_data_list
  type_outcome <- match.arg(type_outcome)
  if (!inherits(formula, "formula")) {
    .imr_abort("The first argument must be a formula.")
  }
  if (!is.data.frame(data)) {
    .imr_abort("`data` must be a data frame for the formula interface.")
  }
  if (!id %in% names(data)) {
    .imr_abort(sprintf("`data` must contain the identifier column `%s`.", id))
  }
  if (anyNA(data[[id]]) || anyDuplicated(data[[id]])) {
    .imr_abort("The identifier column in `data` must be complete and unique.")
  }

  # The identifier aligns subjects; it must not become a predictor via `.`.
  formula_data <- data[, setdiff(names(data), id), drop = FALSE]
  mf <- stats::model.frame(formula, data = formula_data,
                           na.action = stats::na.fail)
  response <- stats::model.response(mf)
  terms_object <- stats::terms(mf)
  if (attr(terms_object, "intercept") != 1L) {
    .imr_abort("IMR requires an intercept; formulas with `0` or `-1` are not supported.")
  }
  if (length(attr(terms_object, "offset")) > 0L) {
    .imr_abort("IMR does not support `offset()` terms in formulas.")
  }
  .imr_check_formula_transforms(stats::delete.response(terms_object), names(formula_data))
  model_matrix <- stats::model.matrix(terms_object, mf)
  contrasts <- attr(model_matrix, "contrasts")
  xlevels <- stats::.getXlevels(terms_object, mf)
  keep <- attr(model_matrix, "assign") != 0L
  model_matrix <- model_matrix[, keep, drop = FALSE]

  response_matrix <- if (is.matrix(response) || is.data.frame(response)) {
    as.matrix(response)
  } else {
    matrix(response, ncol = 1L)
  }
  expected_response_columns <- if (type_outcome == "right.censored") 2L else 1L
  if (ncol(response_matrix) != expected_response_columns) {
    .imr_abort(sprintf(
      "The formula response must produce %d column(s) for `%s` outcomes.",
      expected_response_columns, type_outcome
    ))
  }
  outcome <- data.frame(
    id = data[[id]], response_matrix,
    check.names = FALSE, row.names = NULL
  )
  names(outcome)[1L] <- id
  names(outcome) <- c(
    id, if (type_outcome == "right.censored") c("time", "status") else "response"
  )
  covariates <- if (ncol(model_matrix) == 0L) {
    NULL
  } else {
    data.frame(
      id = data[[id]], model_matrix,
      check.names = FALSE, row.names = NULL
    )
  }
  if (!is.null(covariates)) names(covariates)[1L] <- id
  dat <- imr_data(
    platforms = platforms, outcome = outcome, covariates = covariates,
    type_outcome = type_outcome, id = id
  )
  fit <- imr.imr_data(dat, ...)
  fit$call <- match.call()
  fit$call[[1L]] <- quote(imr)
  fit$formula_data <- data
  fit$formula <- formula
  fit$terms <- terms_object
  fit$contrasts <- contrasts
  fit$xlevels <- xlevels
  fit$formula_id <- id
  fit
}

# Inspect the predictor calls R will evaluate on new rows, after makepredictcall()
# has inserted any parameters estimated on the training data.
.imr_check_formula_transforms <- function(tt, columns) {
  summaries <- c("mean", "sd", "var", "median", "quantile", "IQR", "mad",
                 "min", "max", "range", "sum", "length", "rank",
                 "weighted.mean", "cumsum", "cumprod", "cummin", "cummax")
  check <- function(expr) {
    if (!is.call(expr)) return(invisible(NULL))
    fn <- expr[[1L]]
    if (is.call(fn) && as.character(fn[[1L]])[1L] %in% c("::", ":::")) {
      fn <- fn[[3L]]
    }
    name <- if (is.symbol(fn)) as.character(fn) else ""
    if (name %in% c(summaries, "scale", "poly", "cut") && any(all.vars(expr) %in% columns)) {
      unsafe <- name %in% summaries
      if (name == "cut") {
        breaks <- match.call(base::cut.default, expr)$breaks
        if (is.symbol(breaks) && !as.character(breaks) %in% columns) {
          breaks <- get0(as.character(breaks), envir = environment(tt))
        }
        # A single number specifies a bin count, not fixed cut points.
        unsafe <- (is.numeric(breaks) && length(breaks) == 1L) ||
          (is.call(breaks) && identical(breaks[[1L]], quote(c)) && length(breaks) == 2L)
      } else if (name == "scale") {
        args <- match.call(base::scale, expr)
        unsafe <- is.null(args$center) || isTRUE(args$center) ||
          is.null(args$scale) || isTRUE(args$scale)
      } else if (name == "poly") {
        unsafe <- is.null(expr$coefs) && !isTRUE(expr$raw)
      }
      if (unsafe) {
        hint <- switch(name,
          mean = , sd = paste0("Use `scale(x, scale = FALSE)` for centring ",
                               "or `scale(x)` for standardization."),
          scale = "Use `scale()` directly as a formula term.",
          poly = "Use `poly()` directly as a formula term.",
          cut = "Supply fixed cut points instead of a number of intervals.",
          "Use a transformation that retains its training parameters."
        )
        .imr_abort(sprintf("`%s()` would recompute sample statistics at prediction time. %s",
                           name, hint))
      }
    }
    for (i in seq_along(expr)[-1L]) check(expr[[i]])
  }
  calls <- attr(tt, "predvars")
  check(if (is.null(calls)) attr(tt, "variables") else calls)
}


#' @rdname imr
#' @export
imr.imr_data <- function(platform_data_list, ...) {
  validate_imr_data(platform_data_list)
  if (is.null(platform_data_list$outcome)) {
    .imr_abort("An `imr_data` object used for fitting must contain an outcome.")
  }
  fit <- imr.default(
    platform_data_list = platform_data_list$platforms,
    outcome = platform_data_list$outcome,
    cov = platform_data_list$covariates,
    type_outcome = platform_data_list$type_outcome,
    ...
  )
  fit$call <- match.call()
  fit$call[[1L]] <- quote(imr)
  fit$input_data <- platform_data_list
  fit
}


#' @keywords internal
#' @noRd
subgroup_data <- function(outcome, cov = NULL, platform_data_list) {
  # Collect all the input data frames into a list
  nplat <- length(platform_data_list)
  ### Intersection of outcome and covariate ids with the union of platform ids
  ids_out_cov <- outcome$id
  if (!is.null(cov)) {
    ids_out_cov <- intersect(outcome$id, cov$id)
  }

  platforms <- lapply(platform_data_list, function(x) {
    x[x$id %in% ids_out_cov, , drop = FALSE]
  })

  all_ids <- .imr_platform_ids(platforms)
  if (length(all_ids) == 0L) {
    .imr_abort(
      "No subjects have both outcome/covariate data and at least one platform."
    )
  }
  outcome1 <- outcome[outcome$id %in% all_ids, , drop = FALSE]
  cov1 <- if (!is.null(cov)) {
    cov[cov$id %in% all_ids, , drop = FALSE]
  } else {
    NULL
  }

  # Check that each platform has at least one column named "id"
  if (!all(sapply(platforms, function(df) "id" %in% colnames(df)))) {
    .imr_abort("Each input data frame must have an `id` column.")
  }

  # Build a presence matrix (rows = subjects, columns = platforms).
  presence <- do.call(cbind, lapply(platforms, function(df) all_ids %in% df$id))

  # Create a binary string for each subject.
  # Convention: the rightmost digit is presence in the first platform, etc.
  bitstrings <- apply(presence, 1, function(x) paste(as.integer(rev(x)), collapse = ""))

  # Identify the unique binary patterns (subgroups) sorted in ascending order.
  unique_patterns <- sort(unique(bitstrings))

  x1 <- list()
  sample_ids <- list()

  for (pat in unique_patterns) {
    subgroup_ids <- all_ids[bitstrings == pat]
    subgroup_list <- vector("list", nplat)
    names(subgroup_list) <- paste0("platform", seq_len(nplat))
    for (i in seq_len(nplat)) {
      # For the i-th platform, the corresponding bit is at position nplat - i + 1.
      bit <- substr(pat, nplat - i + 1, nplat - i + 1)
      if (bit == "1") {
        subgroup_list[[i]] <- .imr_match_rows(
          platforms[[i]], subgroup_ids, sprintf("platform_data_list[[%d]]", i)
        )
      } else {
        subgroup_list[[i]] <- platforms[[i]][FALSE, , drop = FALSE]
      }
    }
    sample_ids[[pat]] <- subgroup_ids
    x1[[pat]] <- subgroup_list
  }
  ## Align the outcome and covariate rows to each subgroup's canonical subject
  ## order (`sample_ids`, taken from the platform data) with match(), rather than
  ## relying on the inputs sharing the same row order.  The compiled sampler
  ## pairs outcome / covariate / platform rows by position, so this keeps them
  ## correctly aligned even when the outcome or covariate frames are supplied in
  ## a different order (for id-sorted inputs it is a no-op).
  outcome2 <- lapply(sample_ids, function(x) .imr_match_rows(outcome1, x, "outcome"))
  cov2 <- if (!is.null(cov1)) {
    lapply(sample_ids, function(x) .imr_match_rows(cov1, x, "cov"))
  } else {
    lapply(sample_ids, function(x) data.frame(id = x))
  }

  return(list(outcome = outcome2, covariate = cov2, platform_data = x1))
}

#' @keywords internal
#' @noRd
normalize_matrix <- function(mat) {
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    return(matrix(numeric(0), nrow = nrow(mat), ncol = ncol(mat)))
  }
  nm <- apply(mat, 2, function(col) {
    m <- mean(col, na.rm = TRUE)
    s <- sd(col, na.rm = TRUE)
    if (is.na(s) || s == 0) {
      rep(0, length(col))
    } else {
      (col - m) / s
    }
  })
  if (is.null(dim(nm))) {
    nm <- matrix(nm, nrow = nrow(mat), ncol = ncol(mat))
  }
  return(nm)
}

#' @keywords internal
#' @noRd
mean_matrix <- function(mat) {
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    return(rep(0, ncol(mat)))
  }
  apply(mat, 2, function(col) mean(col, na.rm = TRUE))
}

#' @keywords internal
#' @noRd
sd_matrix <- function(mat) {
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    return(rep(1, ncol(mat)))
  }
  apply(mat, 2, function(col) {
    s <- sd(col, na.rm = TRUE)
    if (is.na(s) || s == 0) 1 else s
  })
}

#' @keywords internal
#' @noRd
normalize_matrix_known_mean_variance <- function(mat, mean, sd) {
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    return(matrix(numeric(0), nrow = nrow(mat), ncol = ncol(mat)))
  }
  nm <- sapply(1:NCOL(mat), function(col) {
    (mat[, col] - mean[col]) / sd[col]
  })
  if (is.null(dim(nm))) {
    nm <- matrix(nm, nrow = nrow(mat), ncol = ncol(mat))
  }
  return(nm)
}

#' @keywords internal
#' @noRd
normalize_nested_list <- function(nested_list) {
  lapply(nested_list, function(subgroup) lapply(subgroup, normalize_matrix))
}

#' @keywords internal
#' @noRd
mean_nested_list <- function(nested_list) {
  lapply(nested_list, function(subgroup) lapply(subgroup, mean_matrix))
}

#' @keywords internal
#' @noRd
sd_nested_list <- function(nested_list) {
  lapply(nested_list, function(subgroup) lapply(subgroup, sd_matrix))
}

#' @keywords internal
#' @noRd
normalize_nested_list_known_mean_sd <- function(nested_list, mean_nested_list, sd_nested_list) {
  mapply(function(x, y, z) {
    mapply(normalize_matrix_known_mean_variance, x, y, z, SIMPLIFY = FALSE)
  }, nested_list, mean_nested_list, sd_nested_list, SIMPLIFY = FALSE)
}
