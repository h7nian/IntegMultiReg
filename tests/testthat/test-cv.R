test_that("cv_imr returns labelled accuracy matrices", {
  cv <- cv_imr(fit_bin, k = 5, rounds = 2)
  expect_s3_class(cv, "imr_cv")
  expect_equal(cv_scores(cv), cv$pooled)
  expect_equal(cv_scores(cv, "fold_mean"), cv$fold_mean)
  expect_equal(as.data.frame(cv), cv$predictions)
  expect_true(all(summary(cv)$coverage == 1))
  expect_output(print(cv), "AUC")
  expect_output(print(summary(cv)[c("subgroup", "pooled")]), "2 rounds.*AUC")
  expect_equal(ncol(cv$pooled), length(fit_bin$model_bitstrings) + 1L)
  expect_equal(nrow(cv$pooled), 2L)
  expect_equal(tail(colnames(cv$pooled), 1), "all")
  expect_identical(cv$metric, "AUC")
  expect_true(all(is.finite(cv$pooled)))
})

test_that("CV summaries retain print metadata after data frame subsetting", {
  cv <- cv_imr(fit_demo("right.censored", total = 40, burn = 20),
               k = 5, rounds = 1, seed = 47)
  s <- summary(cv)
  cols <- c("subgroup", "coverage")
  for (d in list(s[, cols], s[cols], s[1:2, cols], s[, "coverage", drop = FALSE])) {
    expect_s3_class(d, "summary.imr_cv")
    for (key in c("metric", "k", "rounds")) {
      expect_identical(attr(d, key), attr(s, key))
    }
    expect_output(returned <- print(d), "5-fold cross-validation \\(1 round\\), C-index")
    expect_identical(returned, d)
  }
  expect_identical(s[, cols]$coverage, s$coverage)
  expect_identical(s[, "coverage"], s$coverage)
  expect_identical(s[1:2, cols]$subgroup, s$subgroup[1:2])
  expect_output(print(s[, "sd", drop = FALSE]), "sd")
  expect_output(returned <- print(s), "C-index")
  expect_identical(returned, s)
})

test_that("the cross-validated metric reflects the outcome type", {
  fc <- fit_demo("continuous", total = 200, burn = 100, seed = 4)
  expect_identical(cv_imr(fc, k = 5, rounds = 1)$metric, "MSE")
  fs <- fit_demo("right.censored", total = 200, burn = 100, seed = 4)
  expect_identical(cv_imr(fs, k = 5, rounds = 1)$metric, "C-index")
})

test_that("survival cross-validated C-index beats chance", {
  fs <- fit_demo("right.censored", total = 800, burn = 300, seed = 8)
  cv <- cv_imr(fs, k = 5, rounds = 3)
  expect_gt(mean(cv$pooled[, "all"]), 0.6)
})

test_that("cv_imr validates cross-validation controls", {
  expect_error(cv_imr(fit_bin, k = 1), "`k`")
  expect_error(cv_imr(fit_bin, k = nrow(fit_bin$input_data$availability) + 1), "sample size")
  expect_error(cv_imr(fit_bin, rounds = 0), "`rounds`")
  expect_error(cv_imr(fit_bin, max_models = 0), "`max_models`")
  expect_error(cv_imr(fit_bin, seed = -1), "`seed`")
  old <- fit_bin; old$fit_settings <- NULL
  expect_error(cv_imr(old), "refit with the current version")
})

test_that("cv_imr copies the fitted method", {
  fit_bms <- imr(
    simIMR_binary$platforms, simIMR_binary$outcome, cov = simIMR_binary$covariates,
    type_outcome = "binary", method = "BMS", nu = c(-4, -3, -4),
    sample_mcmc = c(80, 40), ssize = 30, seed = 14
  )
  cv <- cv_imr(fit_bms, k = 5, rounds = 1, seed = 12)
  expect_identical(cv$settings$fit_settings$method, "BMS")
  expect_identical(cv$metric, "AUC")
  expect_true(all(vapply(fit_bms$theta_sample, is.null, logical(1))))
})


test_that("fold refitting isolates held-out outcomes and is reproducible", {
  # Fixed folds are essential: response-stratified reassignment would change them.
  x <- fit_bin
  x$fit_settings$sample_mcmc <- c(100L, 50L)
  set.seed(918)
  before <- .Random.seed
  a <- cv_imr(x, k = 3, rounds = 1, seed = 712)
  expect_identical(.Random.seed, before)
  b <- cv_imr(x, k = 3, rounds = 1, seed = 712)
  expect_identical(a, b)
  fold <- a$folds
  held <- fold$id[fold$fold == 1L]
  mutated <- x
  ii <- mutated$input_data$outcome$id %in% held
  mutated$input_data$outcome[ii, 2L] <- 1 - mutated$input_data$outcome[ii, 2L]
  c <- cv_imr(mutated, k = 3, rounds = 1, seed = 712, folds = fold)
  expect_identical(a$predictions$prediction[a$predictions$fold == 1L],
    c$predictions$prediction[c$predictions$fold == 1L])
  expect_identical(a$training_audit[[1]], c$training_audit[[1]])
  audit <- a$training_audit
  expect_true(all(vapply(audit, function(z) !length(intersect(z$train_ids, z$test_ids)), logical(1))))
  expect_true(all(a$n_unpredicted == 0))
  expect_equal(nrow(a$predictions), nrow(x$input_data$availability))
})

test_that("training subgroup filtering retains all test subjects and counts coverage", {
  x <- fit_bin
  x$fit_settings$sample_mcmc <- c(50L, 20L)
  # Every original subgroup is retained in the supplied fit, but none can pass
  # this strict threshold in a training fold. No evaluation row may disappear.
  x$fit_settings$ssize <- max(x$sample_size)
  warnings <- character()
  a <- withCallingHandlers(cv_imr(x, k = 3, rounds = 1, seed = 7), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("not predicted", warnings)))
  expect_true(any(grepl("undefined", warnings)))
  expect_true(all(is.na(a$predictions$prediction)))
  expect_equal(unname(a$n_unpredicted[1, "all"]), nrow(x$input_data$availability))
  expect_true(all(is.na(a$pooled)))
  sm <- summary(a)
  expect_equal(sm$missing[sm$subgroup == "all"], nrow(as.data.frame(a)))
  expect_true(all(sm$coverage == 0))
})

test_that("coverage includes subgroups excluded from the full fit", {
  fit <- imr(simIMR_continuous, ssize = 60, sample_mcmc = c(30, 10), seed = 17)
  expect_identical(fit$model_bitstrings, "011")
  expect_warning(
    expect_warning(cv <- cv_imr(fit, k = 3, rounds = 2, seed = 41), "not predicted"),
    "scores are undefined"
  )
  groups <- c("011", "100", "101", "111", "all")
  s <- summary(cv)
  expect_identical(s$subgroup, groups)
  expect_identical(colnames(cv_scores(cv)), groups)
  expect_identical(colnames(cv_scores(cv, "fold_mean")), groups)
  expect_equal(s$coverage, c(1, 0, 0, 0, 0.4))
  expect_equal(s$predicted, c(240, 0, 0, 0, 240))
  expect_equal(s$missing, c(0, 120, 120, 120, 360))
  expect_true(all(is.na(s$pooled[2:4]) & is.na(s$fold_mean[2:4])))
  expect_equal(s$pooled[1], s$pooled[5])
})

test_that("metrics handle ties and agree with independent references", {
  score <- IntegMultiReg:::.imr_cv_score
  d <- function(y, p, status = NULL) {
    a <- data.frame(id = seq_along(y), subgroup = "1", round = 1, fold = 1,
                    prediction = p, observed = y)
    if (!is.null(status)) a$status <- status
    a
  }
  expect_equal(score(d(c(0, 1, 0, 1), c(0, 0, 1, 1)), "binary"), .5)
  expect_equal(score(d(c(0, 1, 1), c(.2, .9, .8)), "binary"), 1)
  expect_true(is.na(score(d(c(1, 1), c(.2, .7)), "binary")))
  expect_equal(score(d(c(1, 2), c(4, 0)), "continuous"), 6.5)
  expect_equal(score(d(c(1, 2), c(0, 0), c(1, 1)), "right.censored"), .5)
  expect_equal(score(d(c(1, 1), c(0, 1), c(1, 0)), "right.censored"), 1)
  expect_true(is.na(score(d(c(1, 1), c(0, 1), c(1, 1)), "right.censored")))
  skip_if_not_installed("survival")
  set.seed(320)
  for (i in 1:25) {
    y <- sample(1:12, 40, TRUE); p <- sample(1:9, 40, TRUE)
    event <- sample(0:1, 40, TRUE)
    ref <- survival::concordance(survival::Surv(y, event) ~ p, timewt = "n")$concordance
    expect_equal(score(d(y, p, event), "right.censored"), unname(ref), tolerance = 1e-12)
  }
})

test_that("original hyperparameters survive probit concentration", {
  expect_identical(fit_bin$fit_settings$sig_alpha_psi, c(.001, .001))
  expect_equal(unname(fit_bin$list_hyperpara[3:4]), c(1e5, 1e5))
  expect_identical(fit_bin$fit_settings$sample_mcmc, c(300L, 150L))
})


test_that("partly dropped subgroups do not inflate prediction coverage", {
  x <- fit_bin
  x$fit_settings$ssize <- 50L
  x$fit_settings$sample_mcmc <- c(50L,20L)
  warnings <- character()
  a <- withCallingHandlers(cv_imr(x, k = 3, rounds = 1, seed = 6), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  predicted <- !is.na(a$predictions$prediction)
  expect_true(any(predicted) && any(!predicted))
  expect_equal(unname(a$n_unpredicted[1,"all"]), sum(!predicted))
  expect_true(any(grepl("not predicted", warnings)))
  score <- IntegMultiReg:::.imr_cv_score(a$predictions[predicted,], "binary")
  expect_equal(unname(a$pooled[1,"all"]), score)
})


test_that("NULL CV seed consumes one caller seed without leaking fold RNG", {
  x <- fit_bin; x$fit_settings$sample_mcmc <- c(30L, 10L)
  set.seed(64)
  expected <- sample.int(.Machine$integer.max, 1L)
  after <- .Random.seed
  set.seed(64)
  a <- cv_imr(x, k = 3, rounds = 1)
  expect_identical(a$settings$seed, expected)
  expect_identical(.Random.seed, after)
  set.seed(64)
  b <- cv_imr(x, k = 3, rounds = 1)
  expect_identical(a, b)
})


test_that("a platform absent from a training fold does not borrow held-out rows", {
  a <- data.frame(id = 1:18, x = seq(-1,1,length.out=18))
  rare <- data.frame(id = 1L, z = 2)
  y <- data.frame(id = a$id, observed = a$x + sin(a$id)/10)
  fit <- imr(list(common = a, rare = rare), y, type_outcome = "continuous",
    nu = c(-4,-4), ssize = 1, sample_mcmc = c(30,10), seed = 13)
  expect_warning(
    expect_warning(cv <- cv_imr(fit, k = 3, rounds = 1, seed = 8), "not predicted"),
    "scores are undefined"
  )
  expect_equal(summary(cv)$coverage, c(1, 0, 17 / 18))
  expect_equal(nrow(cv$predictions),18L)
  expect_equal(unname(cv$n_unpredicted[1,"all"]),1L)
  expect_true(is.na(cv$predictions$prediction[cv$predictions$id == 1]))
  expect_true(all(is.finite(cv$predictions$prediction[cv$predictions$id != 1])))
})

test_that("automatic folds stay nonempty with subgroups smaller than k", {
  set.seed(88)
  x <- data.frame(id = 1:6, a = rnorm(6))
  y <- data.frame(id = 1:6, y = rnorm(6))
  fit <- imr(list(A = x, B = x[1:3, ]), y, type_outcome = "continuous",
             ssize = 1, sample_mcmc = c(20, 10), seed = 1)
  for (k in 5:6) {
    expect_warning(cv <- cv_imr(fit, k = k, rounds = 2, seed = 1), "scores are undefined")
    folds <- cv_folds(cv)
    expect_true(all(table(folds$round, factor(folds$fold, levels = seq_len(k))) > 0))
    expect_true(all(table(folds$id, folds$round) == 1L))
    expect_true(all(is.finite(as.data.frame(cv)$prediction)))
  }
  bad <- data.frame(id = 1:6, round = 1, fold = c(1:5, 1))
  expect_error(cv_imr(fit, k = 6, rounds = 1, folds = bad), "valid fold")
})
