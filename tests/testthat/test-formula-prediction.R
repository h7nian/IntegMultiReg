formula_fixture <- function(formula, clinical = NULL, id = "id") {
  if (is.null(clinical)) {
    clinical <- merge(simIMR$outcome.continuous, simIMR$covariates,
                      by = "id", sort = FALSE)
    clinical$group <- factor(ifelse(clinical$age > 0, "older", "younger"))
  }
  platforms <- simIMR$platforms
  if (id != "id") {
    names(clinical)[names(clinical) == "id"] <- id
    platforms <- lapply(platforms, function(x) {
      names(x)[1L] <- id
      x
    })
  }
  imr(formula, data = clinical, platforms = platforms, id = id,
      type_outcome = "continuous", sample_mcmc = c(30, 10),
      ssize = 30, seed = 73)
}

test_that("unsupported formula semantics fail before sampling", {
  expect_error(formula_fixture(y ~ 0 + age), "requires an intercept")
  expect_error(formula_fixture(y ~ age - 1), "requires an intercept")
  expect_error(formula_fixture(y ~ age + offset(sex)), "does not support.*offset")
})

test_that("formula predictions preserve training transformations and contrasts", {
  clinical <- merge(simIMR$outcome.continuous, simIMR$covariates,
                    by = "id", sort = FALSE)
  clinical$group <- factor(ifelse(clinical$age > 0, "older", "younger"))
  contrasts(clinical$group) <- stats::contr.sum(2)
  fit <- formula_fixture(y ~ poly(age, 2) + group * sex, clinical)
  expect_equal(fit$contrasts$group, contrasts(clinical$group))
  expect_identical(fit$xlevels$group, levels(clinical$group))

  # A subset with reversed rows and a single observed factor level must still
  # use the original polynomial basis and the original factor coding.
  test <- clinical[clinical$group == "older", , drop = FALSE]
  test <- test[rev(seq_len(nrow(test))), , drop = FALSE]
  test$group <- droplevels(test$group)
  tt <- stats::delete.response(fit$terms)
  mf <- stats::model.frame(tt, test, xlev = fit$xlevels)
  mm <- stats::model.matrix(tt, mf, contrasts.arg = fit$contrasts)[, -1, drop = FALSE]
  encoded <- data.frame(id = test$id, mm, check.names = FALSE)
  expect_equal(
    predict(fit, simIMR$platforms, covariates = test),
    predict(fit, simIMR$platforms, covariates = encoded)
  )
  test$group <- "unseen"
  expect_error(predict(fit, simIMR$platforms, covariates = test), "new level")
  expect_error(predict(fit, simIMR$platforms,
                       covariates = clinical[c("id", "age")]), "missing formula")
  test <- clinical
  test$age[1] <- NA_real_
  expect_error(predict(fit, simIMR$platforms, covariates = test), "missing values")
})

test_that("dot expansion excludes identifiers and custom IDs work for prediction", {
  clinical <- merge(simIMR$outcome.continuous, simIMR$covariates,
                    by = "id", sort = FALSE)
  explicit <- formula_fixture(y ~ age + sex + stage, clinical)
  dotted <- formula_fixture(y ~ ., clinical)
  expect_identical(dotted$covariate_names, explicit$covariate_names)
  expect_identical(dotted$log_posterior, explicit$log_posterior)
  custom <- formula_fixture(y ~ I(age^2) + sex, clinical, id = "subject")
  names(clinical)[1L] <- "subject"
  out <- predict(custom, simIMR$platforms, covariates = clinical)
  expect_equal(sum(vapply(out, nrow, integer(1L))), nrow(clinical))
  expect_true(all(is.finite(unlist(lapply(out, `[[`, "predict")))))
})


test_that("CV reconstructs polynomial bases from training rows only", {
  fit <- formula_fixture(y ~ poly(age, 2) + sex)
  a <- cv_imr(fit, k = 3, rounds = 1, seed = 802)
  folds <- attr(a, "folds")
  held <- folds$id[folds$fold == 1L]
  changed <- fit
  changed$formula_data$y[changed$formula_data$id %in% held] <- 1e8
  b <- cv_imr(changed, k = 3, rounds = 1, seed = 802, folds = folds)
  expect_identical(a$predictions$prediction[a$predictions$fold == 1L],
    b$predictions$prediction[b$predictions$fold == 1L])
  z <- attr(a, "training_audit")[[1]]
  clinical <- droplevels(fit$formula_data[fit$formula_data$id %in% z$train_ids, ])
  tr <- lapply(simIMR$platforms, function(x) x[x$id %in% z$train_ids, ])
  independent <- imr(y ~ poly(age, 2) + sex, data = clinical, platforms = tr,
    type_outcome = "continuous", sample_mcmc = c(30, 10), ssize = 30, seed = z$seed)
  test <- lapply(simIMR$platforms, function(x) x[x$id %in% held, ])
  pr <- do.call(rbind, predict(independent, test,
    covariates = fit$formula_data[fit$formula_data$id %in% held, ]))
  own <- a$predictions[a$predictions$fold == 1L, ]
  expect_equal(own$prediction, pr$predict[match(own$id, pr$id)])
})


test_that("formula CV preserves custom identifier names during refitting", {
  fit <- formula_fixture(y ~ age + sex, id = "subject")
  cv <- cv_imr(fit, k = 3, rounds = 1, seed = 55)
  expect_equal(nrow(cv$predictions), nrow(fit$input_data$availability))
  expect_true(all(is.finite(cv$predictions$prediction)))
  expect_true(all(cv$n_unpredicted == 0))
})
