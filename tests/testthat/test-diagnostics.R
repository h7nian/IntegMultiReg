test_that("validate_imr checks fitted object integrity", {
  expect_true(validate_imr(fit_bin))
  bad <- fit_bin
  bad$gam_mean[[1L]][1L, 1L] <- 2
  expect_error(validate_imr(bad), "in \\[0, 1\\]")

  bad_draws <- fit_bin
  bad_draws$gam_sample[[1L]][[1L]] <- matrix(0, 1, 1)
  expect_error(validate_imr(bad_draws), "inconsistent")

  missing_metadata <- fit_bin
  missing_metadata$sample_mcmc <- NULL
  expect_error(validate_imr(missing_metadata), "missing `sample_mcmc`")

  malformed_mcmc <- fit_bin
  malformed_mcmc$sample_mcmc <- c(burnin = 2)
  expect_error(validate_imr(malformed_mcmc), "integer `total` and `burnin`")

  bad_theta <- fit_bin
  bad_theta$theta_sample[[1L]] <- bad_theta$theta_sample[[1L]][, -1L, drop = FALSE]
  expect_error(validate_imr(bad_theta), "theta_sample")
})

test_that("posterior summaries include uncertainty for gamma and theta", {
  out <- posterior_summary(fit_bin, level = 0.9)
  expect_s3_class(out, "posterior_summary.imr")
  expect_named(out, c("level", "selection", "theta"))
  expect_true(all(c("mean", "sd", "lower", "median", "upper") %in%
                    names(out$selection$genomic)))
  expect_true(nrow(out$selection$genomic) > 0L)
  expect_true(nrow(out$theta$genomic) > 0L)
  expect_output(print(out), "posterior summary")
  ci <- posterior_intervals(fit_bin, type = "theta", level = 0.9)
  expect_equal(ci, as.data.frame(out, type = "theta"))
})

test_that("compare_imr creates a common descriptive table", {
  out <- compare_imr(binary = fit_bin, copy = fit_bin, threshold = 0.5)
  expect_equal(nrow(out), 2L)
  expect_named(out, c(
    "fit", "outcome", "method", "platforms", "subgroups",
    "retained_draws", "selected_features"
  ))

  incompatible <- fit_bin
  incompatible$type_outcome <- "continuous"
  expect_error(compare_imr(fit_bin, incompatible), "same outcome type")
})

test_that("additional parameter trace plots run", {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  expect_invisible(plot(fit_bin, type = "theta_trace", platform = 1,
                        parameter = 1))
  expect_invisible(plot(fit_bin, type = "selection_trace", platform = 1,
                        subgroup = 1, feature = 1))
  grDevices::dev.off()
  expect_true(file.exists(file))
})

test_that("selection intervals use the lower value at an exact empirical jump", {
  fit <- fit_demo("continuous", total = 40, burn = 10)
  for (i in seq_along(fit$gam_sample)) {
    fit$gam_sample[[i]][[1L]][1L, 1:3] <- as.integer(i > c(1L, 20L, 39L))
  }
  fit$gam_mean[[1L]][1L, 1:3] <- c(39, 20, 1) / 40
  ci <- posterior_summary(fit, level = 0.95)$selection[[1L]]
  expect_equal(ci$mean[1:3], c(.975, .5, .025))
  expect_equal(ci$lower[1:3], c(0, 0, 0))
  expect_equal(ci$median[1:3], c(1, 0, 0))
  expect_equal(ci$upper[1:3], c(1, 1, 0))
})
