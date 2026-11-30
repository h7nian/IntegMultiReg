test_that("CV is unchanged when prediction platform names are omitted", {
  object <- fit_bin
  object$fit_settings$sample_mcmc <- c(50L, 20L)
  named <- cv_imr(object, k = 3, rounds = 1, seed = 406)
  routing <- IntegMultiReg:::.imr_prediction_inputs
  testthat::local_mocked_bindings(
    .imr_prediction_inputs = function(object, newdata, platform_names, covariates) {
      routing(object, unname(newdata), platform_names, covariates)
    },
    .package = "IntegMultiReg"
  )
  positional <- cv_imr(object, k = 3, rounds = 1, seed = 406)
  expect_identical(named, positional)
})
