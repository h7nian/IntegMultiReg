test_that("outcome dimension is validated per outcome type", {
  # binary/continuous need exactly 2 columns (id + response)
  bad <- data.frame(id = simIMR_binary$outcome$id,
                    y = simIMR_binary$outcome$y, extra = 1)
  expect_error(
    imr(simIMR_binary$platforms, bad,
      type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 30),
    "id"
  )
  # right.censored needs exactly 3 columns
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "right.censored", sample_mcmc = c(50, 25), ssize = 30),
    "right-censored"
  )
})

test_that("retained-draw and burn-in counts are validated", {
  # the number of retained draws must be positive
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "binary", sample_mcmc = c(0, 25), ssize = 30),
    "retained draws"
  )
  # a retained count below the burn-in is allowed (sample_mcmc = retained + burn-in)
  expect_s3_class(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "binary", sample_mcmc = c(60, 80), ssize = 30, seed = 1),
    "imr"
  )
})

test_that("an ssize that excludes every subgroup is an error", {
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 1e6),
    "No availability subgroup"
  )
})

mrf_size_data <- function(patterns, sizes) {
  pattern <- rep(patterns, times = sizes)
  id <- seq_along(pattern)
  platforms <- lapply(0:5, function(bit) {
    ids <- id[bitwAnd(pattern, 2^bit) != 0L]
    data.frame(id = ids, marker = sin(ids))
  })
  names(platforms) <- paste0("P", 1:6)
  imr_data(platforms, data.frame(id = id, y = cos(id)), type_outcome = "continuous")
}

test_that("the MRF limit counts retained subgroups separately for each platform", {
  # Stop at the native boundary even for valid inputs to avoid enumerating 2^30 states.
  testthat::local_mocked_bindings(
    .quietly = function(verbose, code) stop("reached sampler"),
    .package = "IntegMultiReg"
  )

  # All odd patterns contain P1. One group has exactly four subjects.
  shared <- mrf_size_data(seq(1L, 61L, 2L), c(rep(5L, 30L), 4L))
  # These 31 patterns have at most 15 groups per platform.
  spread <- mrf_size_data(c(1:30, 32L), 5L)
  for (method in c("IMR", "BMS")) {
    expect_error(imr(shared, method = method, ssize = 3, seed = 1),
                 "Platform 'P1'.*31 retained.*at most 30")
    expect_error(imr(shared, method = method, ssize = 4, seed = 1), "reached sampler")
    expect_error(imr(spread, method = method, ssize = 3, seed = 1), "reached sampler")
  }
})

test_that("the native sampler enforces the MRF limit independently of R", {
  testthat::local_mocked_bindings(
    .imr_check_mrf_size = function(...) NULL,
    .package = "IntegMultiReg"
  )
  shared <- mrf_size_data(seq(1L, 61L, 2L), 5L)
  expect_error(imr(shared, method = "BMS", ssize = 3, sample_mcmc = c(1, 0), seed = 1),
               "MRF normalizer.*30 retained subgroups per platform.*received 31")
})

test_that("point prediction checks the training subgroups before calling C", {
  testthat::local_mocked_bindings(
    .quietly = function(verbose, code) stop("reached predictor"),
    .package = "IntegMultiReg"
  )
  fit <- fit_bin
  fit$data1[[2]][[2]] <- 0:30
  fit$platform_models[[2]] <- 1:31
  msg <- "Platform 'proteomic'.*31 retained.*at most 30"
  expect_error(fitted(fit), msg)
  expect_error(predict(fit, newdata = simIMR_binary), msg)
})

test_that("type_outcome and method are matched against their choices", {
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "poisson", sample_mcmc = c(50, 25)),
    "should be one of"
  )
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
      type_outcome = "binary", method = "lasso", sample_mcmc = c(50, 25)),
    "should be one of"
  )
})

test_that("downstream functions reject non-imr input", {
  expect_error(cv_imr(list(1)), "imr")
  expect_error(IntegMultiReg:::predict.imr(list(1), newdata = list()), "imr")
})

test_that("input data frames have standard id and numeric-column validation", {
  no_id <- simIMR_binary$platforms
  names(no_id[[1]])[1] <- "sample_id"
  expect_error(
    imr(no_id, simIMR_binary$outcome, cov = simIMR_binary$covariates,
        type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 30),
    "id.*first column"
  )

  dup_id <- simIMR_binary$platforms
  dup_id[[1]]$id[2] <- dup_id[[1]]$id[1]
  expect_error(
    imr(dup_id, simIMR_binary$outcome, cov = simIMR_binary$covariates,
        type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 30),
    "unique subject identifiers"
  )

  non_numeric <- simIMR_binary$platforms
  non_numeric[[1]]$G01 <- as.character(non_numeric[[1]]$G01)
  expect_error(
    imr(non_numeric, simIMR_binary$outcome, cov = simIMR_binary$covariates,
        type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 30),
    "must be numeric"
  )

  bad_binary <- simIMR_binary$outcome
  bad_binary$y[1] <- 2
  expect_error(
    imr(simIMR_binary$platforms, bad_binary, cov = simIMR_binary$covariates,
        type_outcome = "binary", sample_mcmc = c(50, 25), ssize = 30),
    "0/1"
  )

  bad_survival <- simIMR_survival$outcome
  bad_survival$time[1] <- 0
  expect_error(
    imr(simIMR_binary$platforms, bad_survival, cov = simIMR_binary$covariates,
        type_outcome = "right.censored", sample_mcmc = c(50, 25), ssize = 30),
    "positive"
  )
})

test_that("scalar and hyper-parameter arguments are validated before sampling", {
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
        type_outcome = "binary", nu = c(-3, -3), sample_mcmc = c(50, 25)),
    "`nu`"
  )
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
        type_outcome = "binary", hh = -1, sample_mcmc = c(50, 25)),
    "`hh`"
  )
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
        type_outcome = "binary", sample_mcmc = c(50.5, 25)),
    "`sample_mcmc`"
  )
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
        type_outcome = "binary", ssize = -1, sample_mcmc = c(50, 25)),
    "`ssize`"
  )
  expect_error(
    imr(simIMR_binary$platforms, simIMR_binary$outcome,
        type_outcome = "binary", verbose = NA, sample_mcmc = c(50, 25)),
    "`verbose`"
  )
})
