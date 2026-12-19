test_that("interaction draws and summaries identify the same pairs as the MRF matrix", {
  # Nested platforms occur in five, four, three, two and one subgroups.
  set.seed(41)
  id <- seq_len(100L)
  platforms <- lapply(1:5, function(p) {
    ids <- id[id > 20L * (p - 1L)]
    data.frame(id = ids, marker = rnorm(length(ids)))
  })
  names(platforms) <- LETTERS[1:5]
  dat <- imr_data(platforms, data.frame(id = id, y = rnorm(length(id))),
                  type_outcome = "continuous")
  fit <- imr(dat, ssize = 10, sample_mcmc = c(40, 20),
             thet_alph_bet = c(40, 40), seed = 12)
  groups <- c("00001", "00011", "00111", "01111", "11111")
  expected <- c("00001:00011", "00001:00111", "00011:00111",
                "00001:01111", "00011:01111", "00111:01111",
                "00001:11111", "00011:11111", "00111:11111", "01111:11111")
  expect_identical(colnames(interaction_draws(fit, "A")), expected)

  summary_table <- as.data.frame(posterior_summary(fit), type = "theta")
  expect_equal(posterior_intervals(fit, "theta"), summary_table)
  for (p in 1:4) {
    labels <- groups[p:5]
    draws <- interaction_draws(fit, p)
    means <- fit$theta_mean[[p]]
    dimnames(means) <- list(labels, labels)
    rows <- summary_table[summary_table$platform == LETTERS[p], ]
    pairs <- cbind(rows$subgroup1, rows$subgroup2)
    expect_identical(colnames(draws), paste(rows$subgroup1, rows$subgroup2, sep = ":"))
    expect_equal(unname(colMeans(draws)), means[pairs])
    expect_equal(rows$mean, means[pairs])
    bounds <- apply(draws, 2, stats::quantile, probs = c(.025, .975), type = 8)
    expect_equal(unname(t(bounds)), unname(as.matrix(rows[c("lower", "upper")])))
  }
  expect_equal(dim(interaction_draws(fit, "E")), c(40L, 0L))
  expect_equal(nrow(posterior_intervals(fit, "theta", platform = "E")), 0L)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(fit, type = "theta_trace", platform = "B",
                        parameter = c("00111", "01111")))
  expect_invisible(plot(fit, type = "theta_trace", platform = "B",
                        parameter = c("11111", "00011")))

  bms <- imr(dat, method = "BMS", ssize = 10, sample_mcmc = c(12, 6), seed = 12)
  expect_equal(dim(interaction_draws(bms, "A")), c(12L, 0L))
  expect_equal(nrow(posterior_intervals(bms, "theta")), 0L)
})
