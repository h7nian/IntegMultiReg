test_that("imr_data validates and summarizes multi-platform inputs", {
  dat <- imr_data(
    simIMR_binary$platforms,
    outcome = simIMR_binary$outcome,
    covariates = simIMR_binary$covariates,
    type_outcome = "binary"
  )
  expect_s3_class(dat, "imr_data")
  expect_true(validate_imr_data(dat))
  expect_setequal(names(dat$subgroup_sizes), c("011", "100", "101", "111"))
  expect_equal(sum(dat$subgroup_sizes), 300L)
  expect_s3_class(summary(dat), "summary.imr_data")
  expect_identical(as.data.frame(dat), dat$availability)
  expect_output(print(dat), "Validated IMR")
})

test_that("imr_data detects corrupted availability metadata", {
  dat <- imr_data(simIMR_binary$platforms)
  dat$availability$subgroup[1L] <- "000"
  expect_error(validate_imr_data(dat), "does not match")
})

test_that("imr_data reports subjects lacking required aligned rows", {
  outcome <- simIMR_binary$outcome[-1L, ]
  dat <- imr_data(
    simIMR_binary$platforms, outcome = outcome, type_outcome = "binary"
  )
  expect_equal(dat$n_platform_subjects, 300L)
  expect_equal(nrow(dat$availability), 299L)
  expect_equal(length(dat$excluded_ids), 1L)
  expect_output(print(dat), "299 eligible of 300")
})

test_that("imr_data supports a non-standard identifier name", {
  platforms <- lapply(simIMR_binary$platforms, function(x) {
    names(x)[1L] <- "subject"
    x
  })
  outcome <- simIMR_continuous$outcome
  names(outcome)[1L] <- "subject"
  dat <- imr_data(
    platforms, outcome = outcome,
    type_outcome = "continuous", id = "subject"
  )
  expect_identical(names(dat$platforms[[1L]])[1L], "id")
  expect_identical(names(dat$outcome)[1L], "id")
})

test_that("an imr_data object can be fitted directly", {
  dat <- imr_data(
    simIMR_binary$platforms,
    outcome = simIMR_binary$outcome,
    covariates = simIMR_binary$covariates,
    type_outcome = "binary"
  )
  fit <- imr(
    dat, nu = c(-4, -3, -4), sample_mcmc = c(60, 30),
    ssize = 30, seed = 71
  )
  expect_s3_class(fit, "imr")
  expect_s3_class(fit$input_data, "imr_data")
})

test_that("the formula/data interface builds outcome and model matrix", {
  clinical <- merge(
    simIMR_binary$outcome, simIMR_binary$covariates,
    by = "id", sort = FALSE
  )
  fit <- imr(
    y ~ age + sex + stage,
    data = clinical,
    platforms = simIMR_binary$platforms,
    type_outcome = "binary",
    nu = c(-4, -3, -4), sample_mcmc = c(60, 30),
    ssize = 30, seed = 72
  )
  expect_s3_class(fit, "imr")
  expect_equal(fit$covariate_names, c("age", "sex", "stage"))
  expect_true(inherits(fit$formula, "formula"))
})

test_that("the formula interface accepts the standard named formula argument", {
  clinical <- merge(
    simIMR_binary$outcome, simIMR_binary$covariates,
    by = "id", sort = FALSE
  )
  clinical$age_group <- factor(clinical$age > stats::median(clinical$age))
  fit <- imr(
    formula = y ~ sex + age_group,
    data = clinical, platforms = simIMR_binary$platforms,
    type_outcome = "binary", nu = c(-4, -3, -4),
    sample_mcmc = c(30, 10), ssize = 30, seed = 73
  )
  expect_s3_class(fit, "imr")
  expect_true(any(grepl("^age_group", fit$covariate_names)))
})

test_that("imr_data can carry prediction platforms and covariates", {
  pred_data <- imr_data(
    platforms = list(
      genomic = simIMR_binary$platforms$genomic[1:12, ],
      proteomic = simIMR_binary$platforms$proteomic[1:12, ]
    ),
    covariates = simIMR_binary$covariates
  )
  out <- predict(fit_bin, newdata = pred_data)
  expect_equal(nrow(out[["model:011"]]), 12L)
})

test_that("prediction imr_data maps named platforms to the fitted model", {
  pred_data <- imr_data(platforms = list(
    metabolomic = simIMR_binary$platforms$metabolomic[1:12, ]
  ), covariates = simIMR_binary$covariates)
  out <- predict(fit_bin, newdata = pred_data)
  expect_equal(nrow(out[["model:100"]]), 12L)

  wrong <- imr_data(platforms = list(
    unknown = simIMR_binary$platforms$proteomic[1:12, ]
  ), covariates = simIMR_binary$covariates)
  expect_error(
    predict(fit_bin, newdata = wrong),
    "uniquely match"
  )
})

test_that("predict returns full precision", {
  out <- predict(
    fit_bin,
    newdata = list(
      simIMR_binary$platforms$genomic[1:20, ],
      simIMR_binary$platforms$proteomic[1:20, ]
    ),
    covariates = simIMR_binary$covariates
  )
  values <- unlist(lapply(out, `[[`, "predict"), use.names = FALSE)
  expect_true(any(abs(values - round(values, 3L)) > 1e-8))
})

test_that("factor IDs match by label across input, prediction and CV", {
  set.seed(1)
  ids <- sprintf("P%02d", 1:20)
  assays <- list(A = data.frame(id = ids, x = rnorm(20)),
                 B = data.frame(id = ids[11:20], b = rnorm(10)))
  y <- data.frame(id = ids, y = rnorm(20))
  ref <- imr_data(assays, y, type_outcome = "continuous")
  for (j in 1:2) {
    mixed <- assays
    mixed[[j]]$id <- factor(mixed[[j]]$id, levels = rev(ids))
    dat <- imr_data(mixed, transform(y, id = factor(id)), type_outcome = "continuous")
    expect_identical(dat, ref)
    expect_equal(subgroup_sizes(dat), c("01" = 10L, "11" = 10L))
    fit <- imr(dat, ssize = 1, sample_mcmc = c(20, 10), seed = 1)
    expect_equal(nobs(fit), 20L)
    expect_equal(as.data.frame(predict(fit, mixed)), as.data.frame(predict(fit, assays)))
    held <- as.data.frame(cv_imr(fit, k = 3, rounds = 1, seed = 4))
    expect_setequal(held$id, ids)
    expect_true(all(is.finite(held$prediction)))
  }
})
