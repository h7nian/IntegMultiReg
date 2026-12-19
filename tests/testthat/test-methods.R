test_that("print returns its argument invisibly and prints key fields", {
  out <- capture.output(res <- print(fit_bin))
  expect_identical(res, fit_bin)
  expect_true(any(grepl("Outcome type", out)))
  expect_true(any(grepl("Platform key", out)))
  expect_true(any(grepl("P1 = genomic", out, fixed = TRUE)))
  expect_true(any(grepl("Availability subgroups modelled", out)))
  expect_true(any(grepl("011 : P1 + P2", out, fixed = TRUE)))
})

test_that("summary produces a per-platform selection table", {
  s <- summary(fit_bin, threshold = 0.5)
  expect_s3_class(s, "summary.imr")
  expect_named(s$selected, c("genomic", "proteomic", "metabolomic"))
  for (df in s$selected) {
    expect_true(all(c("feature", "max_mpip", "subgroup") %in% names(df)))
    if (nrow(df) > 0) expect_true(all(df$max_mpip > 0.5))
  }
  expect_output(print(s), "summary")
})

test_that("inclusion_probabilities returns named per-platform mPIP matrices", {
  mp <- inclusion_probabilities(fit_bin)
  expect_type(mp, "list")
  expect_named(mp, c("genomic", "proteomic", "metabolomic"))
  expect_equal(rownames(mp$genomic),
               fit_bin$model_bitstrings[fit_bin$platform_models[[1]]])
})

test_that("mPIPs and reported selections agree exactly with retained indicators", {
  # This run previously selected genomic G11 with a maximum count of 20/40.
  fits <- lapply(c("IMR", "BMS"), function(method) {
    imr(simIMR_binary, method = method, nu = c(-2, -2, -2),
        thet_alph_bet = c(40, 40), sample_mcmc = c(40, 10), seed = 3)
  })
  totals <- vapply(fits, function(fit) {
    selected <- summary(fit)$selected
    printed <- capture.output(print(fit))
    counts <- vapply(platform_names(fit), function(p) {
      draws <- selection_draws(fit, p)
      m <- inclusion_probabilities(fit, p)
      expect_identical(as.vector(m), unname(colMeans(draws)))
      hits <- matrix(colSums(draws), nrow = nrow(m))
      keep <- apply(hits, 2, max) > nrow(draws) / 2
      expect_setequal(selected[[p]]$feature, colnames(m)[keep])
      line <- sprintf("%s +: %d of %d$", p, sum(keep), ncol(m))
      expect_true(any(grepl(line, printed)))
      sum(keep)
    }, integer(1))
    sum(counts)
  }, integer(1))
  expect_identical(compare_imr(fits)$selected_features, totals)
})

test_that("selection strictly excludes ties at the reporting threshold", {
  fit <- fit_bin
  fit$gam_mean[[1]][] <- 0
  fit$gam_mean[[1]][1, 1:4] <- c(19, 20, 21, 40) / 40
  fit$gam_mean[[1]][2, 3] <- 20 / 40
  expect_identical(summary(fit)$selected$genomic$feature, c("G04", "G03"))
  expect_identical(summary(fit, threshold = 21 / 40)$selected$genomic$feature, "G04")
})

test_that("plot methods run without error for each type", {
  tmp <- tempfile(fileext = ".pdf")
  pdf(tmp)
  on.exit({ dev.off(); unlink(tmp) }, add = TRUE)
  expect_silent(plot(fit_bin, type = "selection"))
  expect_silent(plot(fit_bin, type = "theta"))
  expect_silent(plot(fit_bin, type = "trace"))
  expect_silent(plot(fit_bin, type = "selection", platform = 1))
  expect_silent(plot(fit_bin, type = "selection", platform = "genomic"))
})
