## IntegMultiReg: Table 9, Table 10 and four-seed selection diagnostics.
## Run from this directory: Rscript IntegMultiReg-tables.R
##
## refit = FALSE checks the supplied intermediate results in seconds.
## Set refit = TRUE to repeat all model fitting and cross-validation.
## Approximate times on the recorded system:
##   simIMR: 8-12 seconds per full-data fit;
##   150 cross-validation training fits: 7 minutes with four R processes;
##   kircIMR: 43 seconds per chain.
## A complete refit, including diagnostics, takes about 10-15 minutes.

n_cores <- 4L
refit <- FALSE
results_dir <- "results"

options(width = 160, stringsAsFactors = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)
library("IntegMultiReg")
stopifnot(as.character(packageVersion("IntegMultiReg")) == "0.1.5")
stopifnot(length(n_cores) == 1L, is.finite(n_cores), n_cores >= 1L)
if (.Platform$OS.type == "windows") {
  n_cores <- 1L
}
data("simIMR")

outcomes <- c("binary", "continuous", "survival")
model_methods <- c("IMR", "BMS")
groups <- c("011", "100", "101", "111", "all")
measures <- c(binary = "AUC", continuous = "MSE", survival = "C-index")

read_result <- function(file, ...) {
  read.csv(file.path(results_dir, file),
    check.names = FALSE,
    stringsAsFactors = FALSE, ...
  )
}

## Fixed design used by both IMR and BMS.
folds <- setNames(lapply(outcomes, function(type) {
  read_result(file.path("design", paste0(type, "-folds.csv")))
}), outcomes)
round_seeds <- read_result(file.path("design", "round-seeds.csv"))
for (type in outcomes) {
  for (round in 1:5) {
    design <- folds[[type]][folds[[type]]$round == round, ]
    stopifnot(
      nrow(design) == 300L, !anyDuplicated(design$id),
      setequal(design$fold, 1:5)
    )
  }
}

## Diagnostics for an iterations-by-chains matrix.
series_diagnostics <- function(x, kind) {
  constant <- min(x) == max(x)
  safe <- function(fun) {
    if (constant) {
      return(NA_real_)
    }
    suppressWarnings(tryCatch(as.numeric(fun(x)),
      error = function(e) NA_real_
    ))
  }
  rhat <- safe(posterior::rhat)
  bulk <- safe(posterior::ess_bulk)
  tail <- safe(posterior::ess_tail)
  mcse <- safe(posterior::mcse_mean)
  chain_range <- diff(range(colMeans(x)))
  half <- nrow(x) %/% 2L
  drift <- max(abs(
    colMeans(x[seq_len(half), , drop = FALSE]) -
      colMeans(x[seq.int(half + 1L, nrow(x)), , drop = FALSE])
  ))
  unavailable <- any(!is.finite(c(rhat, bulk, mcse)))
  if (kind == "theta") {
    unavailable <- unavailable || !is.finite(tail)
  }
  attention <- FALSE
  if (!unavailable) {
    attention <- rhat > 1.01 || bulk < 400
    if (kind == "gamma") {
      attention <- attention || mcse > 0.02 || chain_range > 0.05 ||
        drift > 0.05
    } else {
      attention <- attention || tail < 400
    }
  }
  status <- if (constant) {
    "constant_unassessable"
  } else if (unavailable) {
    "diagnostics_unavailable"
  } else if (attention) {
    "needs_attention"
  } else {
    "within_targets"
  }
  data.frame(
    rhat = rhat, bulk_ess = bulk, tail_ess = tail, mcse = mcse,
    chain_range = chain_range, drift = drift, status = status
  )
}

selection_diagnostics <- function(fits) {
  stopifnot(length(fits) == 4L)
  n <- length(fits[[1]]$gam_sample)
  stopifnot(all(vapply(fits, function(fit) {
    length(fit$gam_sample) == n
  }, logical(1))))
  gamma_rows <- list()
  theta_rows <- list()
  for (platform in seq_along(coef(fits[[1]]))) {
    size <- length(coef(fits[[1]])[[platform]])
    chains <- lapply(fits, function(fit) {
      t(vapply(fit$gam_sample, function(state) {
        as.numeric(state[[platform]])
      }, numeric(size)))
    })
    for (feature_cell in seq_len(size)) {
      x <- vapply(chains, function(chain) chain[, feature_cell], numeric(n))
      gamma_rows[[length(gamma_rows) + 1L]] <- series_diagnostics(x, "gamma")
    }
    theta <- fits[[1]]$theta_sample[[platform]]
    if (!is.null(theta) && ncol(theta) > 0L) {
      for (parameter in seq_len(ncol(theta))) {
        x <- vapply(fits, function(fit) {
          fit$theta_sample[[platform]][, parameter]
        }, numeric(n))
        theta_rows[[length(theta_rows) + 1L]] <-
          series_diagnostics(x, "theta")
      }
    }
  }
  gamma <- do.call(rbind, gamma_rows)
  theta <- do.call(rbind, theta_rows)
  finite_min <- function(x) {
    if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
  }
  finite_max <- function(x) {
    if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  }
  data.frame(
    retained = n,
    chains = length(fits),
    gamma_cells = nrow(gamma),
    gamma_constant = sum(gamma$status == "constant_unassessable"),
    gamma_unavailable = sum(gamma$status == "diagnostics_unavailable"),
    gamma_needing_attention = sum(gamma$status == "needs_attention"),
    gamma_within_targets = sum(gamma$status == "within_targets"),
    gamma_max_rhat = finite_max(gamma$rhat),
    gamma_min_bulk_ess = finite_min(gamma$bulk_ess),
    gamma_max_mcse = finite_max(gamma$mcse),
    gamma_max_chain_range = max(gamma$chain_range),
    gamma_max_half_difference = max(gamma$drift),
    theta_max_rhat = finite_max(theta$rhat),
    theta_min_bulk_ess = finite_min(theta$bulk_ess),
    theta_min_tail_ess = finite_min(theta$tail_ess),
    theta_needing_attention = sum(theta$status != "within_targets")
  )
}

run_jobs <- function(indices, worker) {
  answer <- if (n_cores > 1L) {
    parallel::mclapply(indices, worker,
      mc.cores = n_cores,
      mc.preschedule = FALSE, mc.set.seed = FALSE
    )
  } else {
    lapply(indices, worker)
  }
  if (any(vapply(answer, inherits, logical(1), what = "try-error"))) {
    stop("A model-fitting or cross-validation worker failed.")
  }
  answer
}

## Optional complete calculation: four chains for each outcome and method.
## Fits are held in memory; no display-fits.rds or external worker scripts are used.
if (refit) {
  stopifnot(requireNamespace("posterior", quietly = TRUE))
  recovery_rows <- list()
  diagnostic_rows <- list()
  base_fits <- list()
  for (type in c("survival", "continuous", "binary")) {
    for (method in model_methods) {
      cat("Fitting four chains:", type, method, "\n")
      fits <- run_jobs(1:4, function(seed) {
        imr(
          platform_data_list = simIMR$platforms,
          outcome = simIMR[[paste0("outcome.", type)]],
          cov = simIMR$covariates,
          type_outcome = if (type == "survival") "right.censored" else type,
          method = method,
          nu = c(-4, -3, -4),
          thet_alph_bet = c(40, 40),
          sample_mcmc = c(8000, 2000),
          ssize = 30,
          seed = seed
        )
      })
      base_fits[[paste(type, method, sep = "/")]] <- fits[[1]]
      diagnostic_rows[[length(diagnostic_rows) + 1L]] <- cbind(
        outcome = type, method = method, selection_diagnostics(fits)
      )
      for (platform in seq_along(simIMR$platforms)) {
        pooled <- Reduce("+", lapply(fits, function(fit) {
          coef(fit)[[platform]]
        })) / length(fits)
        associated <- simIMR$truth[[platform]]
        null <- setdiff(seq_len(ncol(pooled)), associated)
        recovery_rows[[length(recovery_rows) + 1L]] <- data.frame(
          outcome = type,
          method = method,
          platform = names(simIMR$platforms)[platform],
          min_true_mpip = min(pooled[, associated, drop = FALSE]),
          max_true_mpip = max(pooled[, associated, drop = FALSE]),
          max_null_mpip = max(pooled[, null, drop = FALSE]),
          mean_null_mpip = mean(pooled[, null, drop = FALSE]),
          selected_true_cells = sum(pooled[, associated, drop = FALSE] > 0.5),
          selected_null_cells = sum(pooled[, null, drop = FALSE] > 0.5)
        )
      }
      rm(fits)
      invisible(gc())
    }
  }
  recovery <- do.call(rbind, recovery_rows)
  full_diagnostics <- do.call(rbind, diagnostic_rows)

  ## Five paired repetitions of five-fold cross-validation: 150 training fits.
  jobs <- expand.grid(
    outcome = outcomes, method = model_methods, round = 1:5,
    stringsAsFactors = FALSE
  )
  cat("Running 150 cross-validation training fits.\n")
  cv_runs <- run_jobs(seq_len(nrow(jobs)), function(i) {
    job <- jobs[i, ]
    design <- folds[[job$outcome]]
    design <- design[design$round == job$round, ]
    design$round <- 1L
    cv_seed <- round_seeds$cv_seed[
      round_seeds$outcome == job$outcome & round_seeds$round == job$round
    ]
    stopifnot(length(cv_seed) == 1L)
    cv_imr(
      base_fits[[paste(job$outcome, job$method, sep = "/")]],
      k = 5, rounds = 1, max_models = 100,
      seed = cv_seed, folds = design
    )
  })
  names(cv_runs) <- apply(jobs, 1, paste, collapse = "/")
  oof <- setNames(vector("list", length(outcomes)), outcomes)
  for (type in outcomes) {
    prediction_rows <- list()
    for (method in model_methods) {
      for (round in 1:5) {
        cv <- cv_runs[[paste(type, method, round, sep = "/")]]
        stopifnot(
          all(cv$n_unpredicted == 0L),
          all(is.finite(cv$predictions$prediction))
        )
        prediction <- cv$predictions
        prediction$round <- round
        prediction$outcome <- type
        prediction$method <- method
        prediction_rows[[length(prediction_rows) + 1L]] <- prediction
      }
    }
    oof[[type]] <- do.call(rbind, prediction_rows)
    for (round in 1:5) {
      imr_cv <- cv_runs[[paste(type, "IMR", round, sep = "/")]]
      bms_cv <- cv_runs[[paste(type, "BMS", round, sep = "/")]]
      stopifnot(identical(attr(imr_cv, "folds"), attr(bms_cv, "folds")))
      left <- attr(imr_cv, "training_audit")
      right <- attr(bms_cv, "training_audit")
      for (fold in 1:5) {
        for (field in c(
          "seed", "train_ids", "test_ids",
          "train_centers", "train_scales"
        )) {
          stopifnot(identical(left[[fold]][[field]], right[[fold]][[field]]))
        }
      }
    }
  }

  ## Reduced KIRC: four independent seeds at the stated MCMC budget.
  data("kircIMR")
  cat("Fitting four KIRC chains.\n")
  kirc_fits <- run_jobs(1:4, function(seed) {
    imr(
      platform_data_list = kircIMR$platforms,
      outcome = kircIMR$outcome.survival,
      cov = kircIMR$covariates,
      type_outcome = "right.censored",
      nu = c(-4, -3, -4),
      thet_alph_bet = c(40, 40),
      sample_mcmc = c(16000, 4000),
      ssize = 30,
      survival_scale = "log",
      seed = seed
    )
  })
  kirc_diagnostics <- selection_diagnostics(kirc_fits)
  rm(kirc_fits, cv_runs, base_fits)
  invisible(gc())
  output_dir <- file.path(results_dir, "refitted")
  dir.create(output_dir, showWarnings = FALSE)
  write.csv(recovery, file.path(output_dir, "full-selection-recovery.csv"),
    row.names = FALSE
  )
  write.csv(full_diagnostics,
    file.path(output_dir, "full-selection-diagnostics.csv"),
    row.names = FALSE
  )
  write.csv(kirc_diagnostics,
    file.path(output_dir, "kirc-selection-diagnostics.csv"),
    row.names = FALSE
  )
  for (type in outcomes) {
    write.csv(oof[[type]],
      file.path(output_dir, paste0(type, "-oof-predictions.csv")),
      row.names = FALSE
    )
  }
} else {
  recovery <- read_result("full-selection-recovery.csv")
  full_diagnostics <- read_result("full-selection-diagnostics.csv")
  kirc_diagnostics <- read_result("kirc-selection-diagnostics.csv")
  oof <- setNames(lapply(outcomes, function(type) {
    read_result(paste0(type, "-oof-predictions.csv"),
      colClasses = c(subgroup = "character")
    )
  }), outcomes)
}

## Recalculate the scores from subject-level out-of-fold predictions.
score_predictions <- function(d, type) {
  stopifnot(nrow(d) > 0L, all(is.finite(d$prediction)))
  if (type == "continuous") {
    return(mean((d$prediction - d$observed)^2))
  }
  if (type == "binary") {
    positive <- d$observed == 1L
    n_positive <- sum(positive)
    n_negative <- sum(!positive)
    stopifnot(n_positive > 0L, n_negative > 0L)
    return(
      (sum(rank(d$prediction, ties.method = "average")[positive]) -
        n_positive * (n_positive + 1) / 2) / (n_positive * n_negative)
    )
  }
  survival::concordance(
    survival::Surv(time, status) ~ prediction,
    data = d, timewt = "n"
  )$concordance
}

summary_rows <- list()
for (type in outcomes) {
  for (method in model_methods) {
    for (group in groups) {
      scores <- vapply(1:5, function(round) {
        d <- oof[[type]]
        d <- d[d$method == method & d$round == round, ]
        stopifnot(nrow(d) == 300L, !anyDuplicated(d$id))
        design <- folds[[type]]
        design <- design[design$round == round, ]
        stopifnot(identical(d$fold, design$fold[match(d$id, design$id)]))
        if (group != "all") {
          d <- d[d$subgroup == group, ]
        }
        score_predictions(d, type)
      }, numeric(1))
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        outcome = type, measure = measures[type], method = method,
        subgroup = group, mean = mean(scores), sd = sd(scores), rounds = 5L
      )
    }
  }
}
prediction_summary <- do.call(rbind, summary_rows)
overall <- prediction_summary[prediction_summary$subgroup == "all", ]
comparison_rows <- list()
for (type in outcomes) {
  for (method in model_methods) {
    d <- prediction_summary[
      prediction_summary$outcome == type & prediction_summary$method == method,
    ]
    d <- d[match(groups, d$subgroup), ]
    comparison_rows[[length(comparison_rows) + 1L]] <- data.frame(
      outcome = type, measure = measures[type], method = method,
      as.list(setNames(sprintf("%.3f (%.3f)", d$mean, d$sd), groups)),
      check.names = FALSE
    )
  }
}
table10 <- do.call(rbind, comparison_rows)

## Table 9 uses inclusion frequencies pooled equally across four survival chains.
d <- recovery[recovery$outcome == "survival" & recovery$method == "IMR", ]
d <- d[match(names(simIMR$platforms), d$platform), ]
table9 <- data.frame(
  Platform = d$platform,
  "#features" = vapply(simIMR$platforms, ncol, integer(1)) - 1L,
  "#true" = lengths(simIMR$truth),
  "max mPIP (true)" = sprintf("%.3f", d$max_true_mpip),
  "max mPIP (null)" = sprintf("%.3f", d$max_null_mpip),
  check.names = FALSE
)

if (refit) {
  write.csv(table10, file.path(output_dir, "comparison-mean-sd.csv"),
    row.names = FALSE
  )
  write.csv(overall, file.path(output_dir, "overall-comparison.csv"),
    row.names = FALSE
  )
} else {
  supplied_table10 <- read_result("comparison-mean-sd.csv")
  supplied_overall <- read_result("overall-comparison.csv")
  stopifnot(identical(unname(as.matrix(table10)), unname(as.matrix(supplied_table10))))
  stopifnot(isTRUE(all.equal(
    unname(as.matrix(overall[, c("mean", "sd")])),
    unname(as.matrix(supplied_overall[, c("mean", "sd")])),
    tolerance = 1e-10
  )))
}

cat("\nTable 9: survival inclusion-probability summary\n")
print(table9, row.names = FALSE)
cat("\nTable 10: mean (SD) over five repetitions of five-fold cross-validation\n")
print(table10, row.names = FALSE)
cat("\nSIM selection diagnostics\n")
print(
  full_diagnostics[, c(
    "outcome", "method", "gamma_max_rhat",
    "gamma_min_bulk_ess", "gamma_max_mcse"
  )],
  row.names = FALSE, digits = 6
)
cat("\nKIRC selection diagnostics (four seeds)\n")
print(
  kirc_diagnostics[, c(
    "retained", "chains", "gamma_max_rhat",
    "gamma_min_bulk_ess", "gamma_max_mcse"
  )],
  row.names = FALSE, digits = 6
)
