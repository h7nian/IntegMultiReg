test_that("example data have a single validated outcome and a shared design", {
  for (x in list(simIMR_binary, simIMR_continuous, simIMR_survival)) {
    expect_true(validate_imr_data(x))
    expect_identical(model_inputs(x), model_inputs(simIMR_binary))
    expect_equal(nrow(as.data.frame(x)), 300L)
    expect_equal(lengths(model_inputs(x, "truth")), c(genomic = 3L, proteomic = 2L, metabolomic = 1L))
  }
  x <- model_inputs(simIMR_binary)[[1]]
  names(x)[3] <- names(x)[2]
  expect_error(imr_data(list(omics = x)), "unique")
  expect_error(imr_data(list(id = x)), "Platform names")
})

test_that("fitted values and explicit predictions agree on all three scales", {
  for (x in list(simIMR_binary, simIMR_continuous, simIMR_survival)) {
    fit <- imr(x, ssize = 30, sample_mcmc = c(30, 15), seed = 12)
    expect_identical(fitted(fit), predict(fit))
    expect_identical(predict(fit, x), fitted(fit))
    expect_identical(fitted(fit, max_models = 2), predict(fit, max_models = 2))
    expect_equal(nobs(fit), 300L)
    expect_match(deparse(fit$call)[1L], "^imr[(]")
    flat <- as.data.frame(fitted(fit))
    expect_equal(nrow(flat), 300L)
    expect_false(anyDuplicated(flat$id) > 0)
    expect_equal(sum(summary(fitted(fit))$predicted), nobs(fit))
    z <- latent_responses(fit)
    expect_equal(lengths(z), subgroup_sizes(fit))
    for (g in names(z)) {
      expect_equal(names(z[[g]]), as.character(flat$id[flat$subgroup == g]))
    }
  }
})

test_that("filtering reports missing outcomes and unmodeled subgroups", {
  dat <- imr_data(model_inputs(simIMR_binary), model_inputs(simIMR_binary, "outcome")[-1, ],
                  model_inputs(simIMR_binary, "covariates"), "binary")
  fit <- imr(dat, ssize = 60, sample_mcmc = c(20, 10), seed = 18)
  pr <- as.data.frame(fitted(fit))
  expect_equal(nrow(pr), 300L)
  expect_equal(nobs(fit), 119L)
  expect_equal(pr$reason[pr$id == 1], "missing outcome")
  expect_equal(sum(is.na(pr$predict)), 181L)
  expect_true(validate_imr(fit))
  expect_equal(nrow(as.data.frame(posterior_summary(fit))), 30L)
  expect_equal(nrow(posterior_intervals(fit)), 0L)
  expect_equal(ncol(selection_draws(fit, "metabolomic")), 0L)
  expect_silent(compare_imr(fit, fit))
})

test_that("selection, traces, and summaries use consistent labels and precision", {
  m <- inclusion_probabilities(fit_bin, "genomic")
  expect_equal(unname(colMeans(selection_draws(fit_bin, 1))), as.numeric(m))
  expect_equal(colnames(interaction_draws(fit_bin, 1)), c("011:101","011:111","101:111"))
  d <- as.data.frame(summary(fit_bin, threshold = 0))
  for (p in platform_names(fit_bin)) {
    m <- inclusion_probabilities(fit_bin, p)
    v <- d[d$platform == p, ]
    expect_equal(v$max_mpip, unname(apply(m, 2L, max)[v$feature]))
  }
  intervals <- posterior_intervals(fit_bin, "selection")
  expect_true(all(c(intervals$lower, intervals$upper) %in% c(0, 1)))
  expect_equal(nrow(as.data.frame(summary(fit_bin, threshold = 1))), 0)
  bad <- fit_bin
  bad$estimate_latent_y[[1]] <- numeric()
  expect_error(validate_imr(bad), "latent responses")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(fit_bin, type = "theta_trace", platform = "genomic",
                     parameter = c("011", "101")))
  expect_silent(plot(fit_bin, type = "selection_trace", platform = "genomic",
                     subgroup = "111", feature = "G05"))
})
