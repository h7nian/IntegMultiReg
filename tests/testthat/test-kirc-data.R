test_that("kircIMR matches the reduced TCGA-KIRC example structure", {
  data("kircIMR", package = "IntegMultiReg")

  expect_named(kircIMR$platforms, c("mrna", "mirna", "methylation"))
  expect_equal(sapply(kircIMR$platforms, ncol), c(mrna = 51L, mirna = 31L,
                                                  methylation = 51L))
  expect_equal(ncol(kircIMR$covariates), 5L)
  expect_equal(names(kircIMR$outcome), c("id", "time", "status"))
  expect_s3_class(kircIMR, "imr_data")
  expect_true(validate_imr_data(kircIMR))
  expect_false(any(c("outcome.survival", "platform_availability",
                     "model_subgroup_sizes") %in% names(kircIMR)))
  expect_equal(nrow(as.data.frame(kircIMR)), 522L)

  all_ids <- unname(unlist(c(
    list(kircIMR$covariates$id, kircIMR$outcome$id),
    lapply(kircIMR$platforms, `[[`, "id")
  )))
  expect_true(all(grepl("^KIRC[0-9]{3}$", all_ids)))
  expect_false(any(grepl("^TCGA-", all_ids)))
  expect_match(kircIMR$source$data_access, "public UCSC Xena")
  expect_match(kircIMR$source$data_access, "controlled-access")
  expect_match(kircIMR$source$id_policy, "package-internal")
  expect_match(kircIMR$source$id_policy, "not attempt participant re-identification")

  expect_equal(subgroup_sizes(kircIMR),
               c("100" = 1L, "011" = 63L, "101" = 139L, "001" = 147L, "111" = 172L))
  screening <- model_inputs(kircIMR, "feature_screening")
  alignment <- model_inputs(kircIMR, "paper_alignment")
  expect_match(screening$method, "Cox")
  expect_identical(screening, kircIMR$feature_screening)
  expect_false("analysis_ssize" %in% names(alignment))
  expect_equal(alignment$reference_screened_features,
               c(mrna = 776L, mirna = 91L, methylation = 729L))
  fit <- imr(kircIMR, sample_mcmc = c(10, 5), seed = 1)
  expect_identical(model_inputs(fit, "paper_alignment"), alignment)
  expect_identical(model_inputs(fit, "feature_screening"), screening)
  expect_error(model_inputs(simIMR_binary, "feature_screening"), "unavailable")
  expect_error(model_inputs(simIMR_binary, "paper_alignment"), "unavailable")
})

test_that("KIRC screening reports negative log10 Wald p-values", {
  skip_if_not_installed("survival")
  screening <- model_inputs(kircIMR, "feature_screening")
  expect_match(screening$method, "two-sided Wald")
  outcome <- model_inputs(kircIMR, "outcome")
  platforms <- model_inputs(kircIMR, "platforms")
  for (nm in names(platforms)) {
    tab <- screening[[nm]]
    expect_named(tab, c("feature", "neg_log10_wald_p"))
    x <- platforms[[nm]]
    y <- outcome[match(x$id, outcome$id), ]
    fit <- survival::coxph(survival::Surv(y$time, y$status) ~ x[[2L]], ties = "breslow")
    p <- summary(fit)$coefficients[1L, "Pr(>|z|)"]
    expect_equal(tab$neg_log10_wald_p[1L], round(-log10(p), 4))
  }
})
