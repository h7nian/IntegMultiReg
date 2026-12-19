test_that("named prediction lists follow training names in any order", {
  # Equal feature counts and names expose silent positional misrouting.
  first <- data.frame(id = 1:40, marker = seq(-2, 2, length.out = 40))
  second <- data.frame(id = 1:40, marker = cos(1:40))
  outcome <- data.frame(id = 1:40,
    y = 3 * first$marker + second$marker + sin(1:40) / 10)
  fit <- imr(list(first = first, second = second), outcome,
    type_outcome = "continuous", hh = 1, nu = c(1, 1),
    sample_mcmc = c(100, 50), ssize = 5, seed = 17)
  plain <- predict(fit, list(first, second))
  expect_identical(predict(fit, list(first = first, second = second)), plain)
  expect_identical(predict(fit, list(second = second, first = first)), plain)
})

test_that("named prediction subsets use their actual platform indices", {
  genomic <- simIMR_binary$platforms$genomic[121:140, ]
  metabolomic <- simIMR_binary$platforms$metabolomic[1:20, ]
  expected <- predict(fit_bin, list(genomic, metabolomic),
    platform_names = c("1", "3"), covariates = simIMR_binary$covariates)
  actual <- predict(fit_bin, list(metabolomic = metabolomic, genomic = genomic),
    covariates = simIMR_binary$covariates)
  expect_identical(actual, expected)
  expect_identical(actual[["model:101"]]$id, genomic$id)
  expect_equal(sum(vapply(actual, nrow, 0L)), 20L)
})

test_that("named prediction lists require complete unique training names", {
  genomic <- simIMR_binary$platforms$genomic[1:10, ]
  proteomic <- simIMR_binary$platforms$proteomic[1:10, ]
  known <- "genomic, proteomic, metabolomic"
  expect_error(predict(fit_bin, list(unknown = genomic),
    covariates = simIMR_binary$covariates), known)
  expect_error(predict(fit_bin, list(genomic = genomic, proteomic),
    covariates = simIMR_binary$covariates), known)
  expect_error(predict(fit_bin, list(genomic = genomic, genomic = proteomic),
    covariates = simIMR_binary$covariates), known)
  missing <- list(genomic, proteomic)
  names(missing) <- c("genomic", NA_character_)
  expect_error(predict(fit_bin, missing,
    covariates = simIMR_binary$covariates), known)
})

test_that("explicit platform indices take precedence over prediction list names", {
  genomic <- simIMR_binary$platforms$genomic[1:10, ]
  proteomic <- simIMR_binary$platforms$proteomic[1:10, ]
  expected <- predict(fit_bin, list(genomic, proteomic),
    covariates = simIMR_binary$covariates)
  expect_identical(predict(fit_bin, list(arbitrary = genomic, labels = proteomic),
    platform_names = c("1", "2"), covariates = simIMR_binary$covariates), expected)
})
