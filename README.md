# IntegMultiReg

**Integrative Bayesian Multiple Regression for Multi-Platform Biomarkers.**

`IntegMultiReg` implements the integrative multi-regression (IMR) model of
Chekouo, Stingo, Doecke and Do (2017, *Biometrics*) and extends it from
time-to-event outcomes to continuous (Gaussian) and binary (probit) outcomes.

IMR groups subjects by the platforms observed for each subject and fits a
regression for every group that meets the sample size threshold. A Markov
random field (MRF) prior links selection indicators across groups that
share a platform. Active biomarker coefficients have non-local product
moment (pMOM) priors.

## Installation

The package contains C code that links against the
[GNU Scientific Library (GSL)](https://www.gnu.org/software/gsl/), which must be
installed first:

* macOS: `brew install gsl`
* Debian/Ubuntu: `sudo apt-get install libgsl-dev`
* Windows: GSL is provided by Rtools.

The examples below use version 0.1.5. Install it from GitHub with

```r
install.packages("remotes")
remotes::install_github("h7nian/IntegMultiReg")
```

To install the current CRAN release, run

```r
install.packages("IntegMultiReg")
```

For the article examples, install the supplied source package with

```r
install.packages("IntegMultiReg_0.1.5.tar.gz", repos = NULL, type = "source")
```

See the [getting-started tutorial](https://h7nian.github.io/IntegMultiReg/articles/IntegMultiReg.html)
and the [function reference](https://h7nian.github.io/IntegMultiReg/reference/).

The CRAN checking tools `checkbashisms` and `qpdf` are not runtime
dependencies. Package users do not need them. Maintainers running
`R CMD check --as-cran` locally can install them with
`brew install checkbashisms qpdf` on macOS or
`sudo apt-get install devscripts qpdf` on Debian/Ubuntu.

## Quick start

The binary and KIRC examples use the article's MRF interaction prior
(`thet_alph_bet = c(40, 40)`) and shorter chains for illustration.

```r
library(IntegMultiReg)
data("simIMR_binary", "simIMR_continuous", "simIMR_survival")

fit <- imr(
  simIMR_binary,
  nu                 = c(-4, -3, -4),
  thet_alph_bet      = c(40, 40),
  sample_mcmc        = c(2000, 1000),
  ssize              = 30,
  seed               = 1
)

fit                       # short summary
summary(fit)              # selected biomarkers per platform
inclusion_probabilities(fit)  # per-platform mPIP matrices
plot(fit, type = "selection")
plot_top_features(fit)    # ranked biomarker bar chart
head(as.data.frame(fitted(fit)))
summary(predict(fit, newdata = simIMR_binary))
summary(cv_imr(fit))      # refit on each training fold
```

For details on feature selection and cross-validation, see
[Interpreting the output](https://h7nian.github.io/IntegMultiReg/articles/interpretation.html).
The [uncertainty guide](https://h7nian.github.io/IntegMultiReg/articles/uncertainty.html)
illustrates coefficient and predictive intervals.

## Real-data example

`kircIMR` is a reduced public UCSC Xena TCGA-KIRC survival example aligned with
the Biometrics kidney cancer case study: mRNA expression, miRNA expression, DNA
methylation, clinical covariates and right-censored survival.  It is derived
from public UCSC Xena TCGA-KIRC sampleMap files, not from controlled-access
TCGA/GDC files, and contains only a reduced Cox-screened feature panel.

The package replaces TCGA barcodes with package-internal IDs such as `KIRC001`
and does not distribute a barcode mapping.  Users should not attempt
participant re-identification or linkage to external resources.

```r
data("kircIMR")
summary(kircIMR)

kirc_fit <- imr(
  kircIMR,
  nu = c(-4, -3, -4),
  thet_alph_bet = c(40, 40),
  sample_mcmc = c(4000, 1000),
  ssize = 30,
  seed = 1
)
```

See the package vignette `vignette("IntegMultiReg")` for a complete walk-through.

## Reference

Chekouo T, Stingo FC, Doecke JD, Do K-A (2017). "A Bayesian Integrative
Approach for Multi-Platform Genomic Data: A Kidney Cancer Case Study."
*Biometrics*, **73**(2), 615–624. <https://doi.org/10.1111/biom.12587>

When using `kircIMR`, please also acknowledge TCGA, the National Cancer
Institute Genomic Data Commons, and UCSC Xena as the public data sources.

## Coefficient and predictive uncertainty

After fitting, `posterior_draws(fit)` adds conditional pMOM coefficient and
variance draws to the retained selection models. `summary(draws)` and
`confint(draws)` report coefficient intervals including point mass at zero for
inactive molecular features. Clinical covariates remain always included.

Conditional chains run for each distinct subgroup model. The article
illustrates the calculation with a single marker and a continuous outcome.
Here `hh = 1` gives the marker coefficient a wider pMOM prior.

```r
interval_x <- data.frame(id = 1:40, marker = seq(-1, 1, length.out = 40))
interval_y <- data.frame(id = interval_x$id,
                         y = 1 + interval_x$marker + sin(interval_x$id) / 3)
interval_data <- imr_data(list(assay = interval_x), interval_y,
                          type_outcome = "continuous")
interval_fit <- imr(interval_data, hh = 1, sample_mcmc = c(500, 250), seed = 1)
draws <- posterior_draws(interval_fit, draws = 1000, burnin = 1000,
                         chains = 2, conditional_draws = 1000, seed = 2)
posterior_diagnostics(draws)
coef(draws, subgroup = "1")
confint(draws, subgroup = "1")
vcov(draws, subgroup = "1")
interval_new <- imr_data(list(assay = data.frame(id = 41, marker = 0)))
predict(draws, interval_new, type = "mean")
predict(draws, interval_new, type = "response")
```

The intervals use model weights from the Laplace approximation. Check the
selection chain and the conditional split R-hat separately. Coefficients
use subgroup-standardized predictor scales. For binary outcomes,
`type = "mean"` gives probability intervals and `type = "response"` gives
discrete predictive intervals for future observations.

## Survival predictions

Supply positive event and censoring times. The default model takes their logarithms internally.

For a log-time survival fit, `predict(fit, ...)` returns a log-time point prediction.
`predict(draws, ...)` returns time-scale intervals and median point summaries.
The time-scale posterior mean need not exist under the variance mixture; it is
not estimated by averaging exponentiated draws. With `type = "mean"` the interval
summarizes conditional mean time, whereas `type = "response"` includes future
outcome variability. The censoring process for future observations is not modeled.
