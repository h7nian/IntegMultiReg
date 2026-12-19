formula_fixture <- function(formula, clinical = NULL, id = "id") {
  if (is.null(clinical)) {
    clinical <- merge(simIMR_continuous$outcome, simIMR_binary$covariates,
                      by = "id", sort = FALSE)
    clinical$group <- factor(ifelse(clinical$age > 0, "older", "younger"))
  }
  platforms <- simIMR_binary$platforms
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

test_that("formulas reject summaries that would be recomputed on new subjects", {
  expect_error(formula_fixture(y ~ I(age - mean(age)) + sex), "mean.*scale")
  expect_error(formula_fixture(y ~ I((age - base::mean(age)) / sd(age))), "mean.*scale")
  expect_error(formula_fixture(y ~ I(age / stats::sd(age))), "sd.*scale")
  expect_error(formula_fixture(y ~ I(age > median(age))), "median.*prediction")
  expect_error(formula_fixture(y ~ I(scale(age))), "scale.*prediction")
  expect_error(formula_fixture(y ~ I(poly(age, 2)[, 1])), "poly.*prediction")
  expect_s3_class(formula_fixture(y ~ I(age - mean(c(1, 2))) + sex), "imr")
})

test_that("prediction checks stored formula terms before evaluating them on new rows", {
  fit <- formula_fixture(y ~ age + sex)
  fit$terms <- terms(model.frame(y ~ I(age - mean(age)) + sex, fit$formula_data))
  expect_error(predict(fit, simIMR_binary$platforms, covariates = fit$formula_data),
               "mean.*prediction.*scale")
})

test_that("a subject's point and posterior mean predictions are independent of batch size", {
  fit <- formula_fixture(y ~ scale(age, scale = FALSE) + poly(stage, 2) + I(sex^2))
  raw <- fit$formula_data
  assays <- simIMR_binary$platforms
  id <- Reduce(intersect, lapply(assays, `[[`, "id"))[1L]
  single <- lapply(assays, function(x) x[x$id == id, , drop = FALSE])
  check_batch <- function(object, cols) {
    one <- as.data.frame(predict(object, single, covariates = raw[raw$id == id, ]))
    batch <- as.data.frame(predict(object, assays, covariates = raw))
    expect_equal(nrow(one), 1L)
    expect_true(all(is.finite(unlist(one[cols]))))
    expect_equal(unlist(one[cols]), unlist(batch[batch$id == id, cols, drop = FALSE]))
  }
  check_batch(fit, "predict")
  post <- withCallingHandlers(
    posterior_draws(fit, draws = 20, burnin = 50, conditional_draws = 20, seed = 13),
    warning = function(w) {
      expect_match(conditionMessage(w), "Conditional split R-hat")
      invokeRestart("muffleWarning")
    }
  )
  check_batch(post, c("predict", "lower", "upper"))
})

test_that("formula predictions preserve training transformations and contrasts", {
  clinical <- merge(simIMR_continuous$outcome, simIMR_binary$covariates,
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
    predict(fit, simIMR_binary$platforms, covariates = test),
    predict(fit, simIMR_binary$platforms, covariates = encoded)
  )
  test$group <- "unseen"
  expect_error(predict(fit, simIMR_binary$platforms, covariates = test), "new level")
  expect_error(predict(fit, simIMR_binary$platforms,
                       covariates = clinical[c("id", "age")]), "missing formula")
  test <- clinical
  test$age[1] <- NA_real_
  expect_error(predict(fit, simIMR_binary$platforms, covariates = test), "missing values")
})

test_that("dot expansion excludes identifiers and custom IDs work for prediction", {
  clinical <- merge(simIMR_continuous$outcome, simIMR_binary$covariates,
                    by = "id", sort = FALSE)
  explicit <- formula_fixture(y ~ age + sex + stage, clinical)
  dotted <- formula_fixture(y ~ ., clinical)
  expect_identical(dotted$covariate_names, explicit$covariate_names)
  expect_identical(dotted$log_posterior, explicit$log_posterior)
  custom <- formula_fixture(y ~ I(age^2) + sex, clinical, id = "subject")
  names(clinical)[1L] <- "subject"
  out <- predict(custom, simIMR_binary$platforms, covariates = clinical)
  expect_equal(sum(vapply(out, nrow, integer(1L))), nrow(clinical))
  expect_true(all(is.finite(unlist(lapply(out, `[[`, "predict")))))
})


test_that("CV reconstructs polynomial bases from training rows only", {
  fit <- formula_fixture(y ~ poly(age, 2) + sex)
  a <- cv_imr(fit, k = 3, rounds = 1, seed = 802)
  folds <- a$folds
  held <- folds$id[folds$fold == 1L]
  changed <- fit
  changed$formula_data$y[changed$formula_data$id %in% held] <- 1e8
  b <- cv_imr(changed, k = 3, rounds = 1, seed = 802, folds = folds)
  expect_identical(a$predictions$prediction[a$predictions$fold == 1L],
    b$predictions$prediction[b$predictions$fold == 1L])
  z <- a$training_audit[[1]]
  clinical <- droplevels(fit$formula_data[fit$formula_data$id %in% z$train_ids, ])
  tr <- lapply(simIMR_binary$platforms, function(x) x[x$id %in% z$train_ids, ])
  independent <- imr(y ~ poly(age, 2) + sex, data = clinical, platforms = tr,
    type_outcome = "continuous", sample_mcmc = c(30, 10), ssize = 30, seed = z$seed)
  test <- lapply(simIMR_binary$platforms, function(x) x[x$id %in% held, ])
  pr <- do.call(rbind, predict(independent, test,
    covariates = fit$formula_data[fit$formula_data$id %in% held, ]))
  own <- a$predictions[a$predictions$fold == 1L, ]
  expect_equal(own$prediction, pr$predict[match(own$id, pr$id)])
})


test_that("formula CV uses each training fold's centre and scale", {
  fit <- formula_fixture(y ~ scale(age) + sex)
  cv <- cv_imr(fit, k = 3, rounds = 1, seed = 802)
  raw <- fit$formula_data
  subset_assays <- function(ids) {
    lapply(simIMR_binary$platforms, function(x) x[x$id %in% ids, ])
  }
  for (fold in cv$training_audit) {
    train <- raw[raw$id %in% fold$train_ids, ]
    test <- raw[raw$id %in% fold$test_ids, ]
    refit <- imr(y ~ scale(age) + sex, data = train, platforms = subset_assays(train$id),
                 type_outcome = "continuous", sample_mcmc = c(30, 10), ssize = 30,
                 seed = fold$seed)
    encoded <- data.frame(id = test$id, check.names = FALSE,
                          `scale(age)` = (test$age - mean(train$age)) / sd(train$age),
                          sex = test$sex)
    ref <- as.data.frame(predict(refit, subset_assays(test$id), covariates = encoded))
    expect_equal(cv$predictions$prediction[match(ref$id, cv$predictions$id)], ref$predict)
  }
})

test_that("formula CV preserves custom identifier names during refitting", {
  fit <- formula_fixture(y ~ age + sex, id = "subject")
  cv <- cv_imr(fit, k = 3, rounds = 1, seed = 55)
  expect_equal(nrow(cv$predictions), nrow(fit$input_data$availability))
  expect_true(all(is.finite(cv$predictions$prediction)))
  expect_true(all(cv$n_unpredicted == 0))
})

test_that("weighted and cumulative summaries and batch-dependent cuts are rejected", {
  expect_error(formula_fixture(y ~ I(age - stats::weighted.mean(age, sex + 1))),
               "weighted.mean.*prediction")
  expect_error(formula_fixture(y ~ I(cumsum(age))), "cumsum.*prediction")
  expect_error(formula_fixture(y ~ cut(age, breaks = 3, labels = FALSE)),
               "cut.*fixed cut points")
  bins <- 3L
  expect_error(formula_fixture(y ~ base::cut(age, bins)), "cut.*fixed cut points")
  bounds <- c(-Inf, 0, Inf)
  fit <- formula_fixture(y ~ cut(age, breaks = bounds, labels = FALSE))
  raw <- fit$formula_data
  assays <- simIMR_binary$platforms
  id <- Reduce(intersect, lapply(assays, `[[`, "id"))[1L]
  single <- lapply(assays, function(x) x[x$id == id, , drop = FALSE])
  one <- as.data.frame(predict(fit, single, covariates = raw[raw$id == id, ]))
  batch <- as.data.frame(predict(fit, assays, covariates = raw))
  expect_equal(one$predict, batch$predict[batch$id == id])
})

test_that("intercept-only formula CV passes no unused covariates", {
  fit <- formula_fixture(y ~ 1)
  expect_silent(cv <- cv_imr(fit, k = 3, rounds = 1, seed = 802))
  expect_true(all(is.finite(as.data.frame(cv)$prediction)))
})
