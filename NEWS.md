# IntegMultiReg 0.1.5

* Match named platform lists in `predict()` to training platforms by name.
  Unnamed lists retain positional matching; explicit `platform_names` indices
  take precedence. Reject unknown, duplicated or partially supplied names.
* For up to eight uniformly selected features per platform per sweep, update
  each feature's subgroup indicators jointly by conditional enumeration.
* Add whole-platform column exchanges and within-subgroup cross-platform
  exchanges with the corresponding invariant/symmetric proposal rules.
* Replace censoring-tail random walks by truncated Student-t independence
  proposals from a Gaussian reference conditional, corrected using the original
  pMOM score. No statistical prior defaults or observed data are changed.
* Record the package version and sampler kernel in fitted objects. Use the
  same deterministic 40-iteration mode limit across augmented-data updates.
* Fixed-budget KIRC checks show substantially better mixing, but remaining
  precision/stability flags preclude claiming complete convergence.

# IntegMultiReg 0.1.4

* Replace `cv_imr()` with training-fold refitting via `imr()` and `predict()`.
  Standardization, selection, latent responses and MCMC use training rows only.
  No legacy evaluator is exposed. Scores from <= 0.1.3 must be recomputed and
  are not directly comparable with the new estimator. Runtime requires
  `k * rounds` complete MCMC fits with the original fitting budget.
* Remove the unused `method` argument from CV; copy it from the fit. Add `seed`
  and optional replayable `folds`, return subject-level out-of-fold predictions
  and `n_unpredicted`, and preserve the two existing score matrix names.
  `total_cindex` now scores pooled out-of-fold predictions per repetition.
* Store original fitting controls and raw formula data. Older fits without this
  metadata must be refitted before CV. Rebuild formula transformations on each
  training fold and apply its bases and factor levels to held-out predictors.
* Remove the old native post-fit CV evaluator, registration, metrics and unused
  Local likelihood branch. The historical CV weights were inverse predictive
  density importance weights, as in the original paper, so their positive sign
  alone is not treated as a predictive-density sign bug. The old path reused
  full-data preprocessing/selection/latent responses and held-out responses;
  the new estimator obtains all model weights exclusively from training data.
* Align the selection MRF update with its symmetric quadratic form, add the
  Hastings correction at empty/full model boundaries, and correct the Gamma
  rate sign in saved log-posterior scores.
* Select the pMOM coordinate root by its actual objective at the current other
  coordinates, using numerically stable roots.
* Remove the hard-coded upper bound on censored identity-scale latent times;
  use an unbounded exponential proposal with its Hastings correction.
* Average binary model probabilities after each model's probit transformation.
* Handle tied predictions in Harrell's C-index and rank-based AUC. Undefined
  metrics remain NA with warnings; filtered test rows remain explicitly counted.
* Clarify the minimum retained conditional-chain iterations in posterior_draws
  help, and retain coefficient-sampling details in the manuscript supplement.

# IntegMultiReg 0.1.3

* Explicitly initialize conditional outcome pointers for strict compiler diagnostics.

- Corrected survival preprocessing to log positive event/censoring times once,
  matching the original supplementary C code. Survival fits must be rerun;
  `survival_scale = "identity"` explicitly reproduces the historical raw-time
  implementation. The CV partitioning and selection sampler order are unchanged.
- Added optional `posterior_draws()` with subgroup coefficient intervals and
  posterior predictive intervals. All active coefficients, including intercepts
  and clinical effects, use the original pMOM prior. Clinical effects remain
  always included; automatic clinical variable selection is not implemented.
- Conditional sampling reaugments binary and censored responses and reports
  classical split R-hat. Model averaging retains the fitted selection sampler's
  Laplace approximation; it is not an exact model-weight calculation.
- Survival posterior prediction uses time-scale medians as point summaries
  because inverse-gamma variance mixtures need not have finite time-scale means.
- Added independent analytic/integration checks and survival-scale regressions.

# IntegMultiReg 0.1.2

## Native-code reliability

- Fixed premature unprotection of R return objects in the fitting and
  prediction entry points.
- Fixed an allocation leak in binary cross-validation prediction.
- Initialized cross-validation work arrays and moved input-sized buffers off
  the C stack.
- Added dedicated valgrind CI and macOS ARM vignette checks under ASAN/UBSAN.

## User interface

- Added the validated `imr_data` class for training and prediction inputs.
- Added an `imr()` formula/data method while preserving the original interface.
- Formula predictions reuse training transformations, factor levels and
  contrasts; subject IDs are excluded from dot-formula expansion.
- Unsupported no-intercept and offset formulas now fail explicitly instead
  of silently fitting a different model.
- Added fitted-object validation, fit comparison, posterior uncertainty
  summaries, credible intervals and parameter-specific trace plots.
- `predict.imr()` now returns values at full numeric precision.

## Reproducibility

- Expanded the standalone replication script to execute every R command shown
  in the manuscript and to fail when full-run reference results drift.
