## Shared fixtures for the test suite.  Small MCMC runs keep R CMD check fast
## while still exercising the full fit -> predict -> cv pipeline.

data("simIMR_binary", "simIMR_continuous", "simIMR_survival", package = "IntegMultiReg")

fit_demo <- function(type = c("binary", "continuous", "right.censored"),
                     total = 300, burn = 150, seed = 42) {
  type <- match.arg(type)
  dat <- switch(type, binary = simIMR_binary, continuous = simIMR_continuous,
                right.censored = simIMR_survival)
  imr(
    dat,
    nu = c(-4, -3, -4),
    sample_mcmc = c(total, burn),
    ssize = 30,
    seed = seed
  )
}

## A binary fit reused across several test files.
fit_bin <- fit_demo("binary", seed = 42)
