## IntegMultiReg: commands displayed in the article, in order of appearance.
## Run from this directory: Rscript IntegMultiReg-replication.R
## The worked examples take about 2-3 minutes on the recorded system.
## Figures are exported at the end of this script.

options(width = 68, stringsAsFactors = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)
stopifnot(as.character(utils::packageVersion("IntegMultiReg")) == "0.1.5")

## Section 3.2: Fitting the model
## Manuscript block 1
library("IntegMultiReg")
data("simIMR")
analysis_data <- imr_data(
   platforms    = simIMR$platforms,
   outcome      = simIMR$outcome.survival,
   covariates   = simIMR$covariates,
   type_outcome = "right.censored")
fit <- imr(
   platform_data_list = analysis_data,
   nu                 = c(-4, -3, -4),
   thet_alph_bet      = c(40, 40),
   sample_mcmc        = c(8000, 2000),
   ssize              = 30,
   seed               = 1)

## Section 3.2: Fitting the model
## Manuscript block 2
clinical <- merge(simIMR$outcome.continuous, simIMR$covariates, by = "id")
clinical$stage_group <- cut(clinical$stage, c(-Inf, 0, Inf),
   labels = c("low", "high"))
formula_fit <- imr(y ~ age + sex + stage_group, data = clinical,
   platforms = simIMR$platforms, type_outcome = "continuous",
   nu = c(-4, -3, -4), thet_alph_bet = c(40, 40),
   sample_mcmc = c(1000, 500), ssize = 30, seed = 1)
formula_fit$covariate_names

## Section 3.2: Fitting the model
## Manuscript block 3
print(fit, threshold = 0.5)

## Section 3.2: Fitting the model
## Manuscript block 4
print(fit, rank = TRUE, top = 3)

## Section 3.4: The fitted object and its methods
## Manuscript block 5
summary(fit, threshold = 0.5)

## Section 3.4: The fitted object and its methods
## Manuscript block 6
validate_imr(fit)
posterior_summary(fit)
print(confint(fit, parm = "theta")$genomic, digits = 3,
   row.names = FALSE)

## Section 3.4: The fitted object and its methods
## Manuscript block 7
fit_bms <- imr(analysis_data, method = "BMS",
   nu = c(-4, -3, -4), thet_alph_bet = c(40, 40),
   sample_mcmc = c(8000, 2000),
   ssize = 30, seed = 1)
compare_imr(list(IMR = fit, BMS = fit_bms))

## Section 3.4: The fitted object and its methods
## Manuscript block 8
latent_summary <- t(vapply(fit$estimate_latent_y,
   function(z) c(n = length(z), mean = mean(z), min = min(z),
                 median = median(z), max = max(z)), numeric(5)))
rownames(latent_summary) <- fit$model_bitstrings
round(latent_summary, 3)

## Section 3.4: The fitted object and its methods
## Manuscript block 9
plot(fit, type = "theta_trace", platform = 1, parameter = 1)
plot(fit, type = "selection_trace", platform = 1,
   subgroup = 3, feature = 5)

## Section 3.5: Coefficient and predictive intervals
## Manuscript block 10
interval_x <- data.frame(id = 1:40,
   marker = seq(-1, 1, length.out = 40))
interval_y <- data.frame(id = interval_x$id,
   y = 1 + interval_x$marker + sin(interval_x$id) / 3)
interval_fit <- imr(list(assay = interval_x), interval_y,
   type_outcome = "continuous", hh = 1,
   sample_mcmc = c(500, 250), seed = 1)
post <- posterior_draws(interval_fit, draws = 1000,
   burnin = 1000, chains = 2, conditional_draws = 1000, seed = 2)

## Section 3.5: Coefficient and predictive intervals
## Manuscript block 11
print(confint(post)[[1]][, c("term", "mean", "lower", "upper")],
   digits = 3, row.names = FALSE)
sigma2 <- post$variance[[1]]
round(rbind(sigma2 = quantile(sigma2, c(.025, .5, .975)),
   sigma = quantile(sqrt(sigma2), c(.025, .5, .975))), 3)
print(post$diagnostics, digits = 3, row.names = FALSE)

## Section 3.5: Coefficient and predictive intervals
## Manuscript block 12
interval_new <- list(assay = data.frame(id = 41, marker = 0))
print(predict(post, interval_new, type = "mean")[[1]], digits = 3)
print(predict(post, interval_new, type = "response")[[1]], digits = 3)

## Section 3.6: Prediction and cross-validation
## Manuscript block 13
newX <- simIMR$platforms$genomic[1:20, ]
newP <- simIMR$platforms$proteomic[1:20, ]
pred <- predict(fit, newdata = list(genomic = newX, proteomic = newP),
   covariates = simIMR$covariates)
print(pred[["model:011"]][1:3, ], digits = 3)

## Section 3.6: Prediction and cross-validation
## Manuscript block 14
cv <- cv_imr(fit, k = 5, rounds = 1, seed = 47)
attr(cv, "metric")
round(colMeans(cv$total_cindex), 3)
colSums(cv$n_unpredicted)

## Section 4.5: Real-data workflow with kircIMR
## Manuscript block 15
data("kircIMR")
dims <- sapply(kircIMR$platforms, dim)
rownames(dims) <- c("subjects", "variables")
dims

## Section 4.5: Real-data workflow with kircIMR
## Manuscript block 16
kircIMR$model_subgroup_sizes

## Section 4.5: Real-data workflow with kircIMR
## Manuscript block 17
fit_kirc <- imr(
   platform_data_list = kircIMR$platforms,
   outcome            = kircIMR$outcome.survival,
   cov                = kircIMR$covariates,
   type_outcome       = "right.censored",
   nu                 = c(-4, -3, -4),
   thet_alph_bet      = c(40, 40),
   sample_mcmc        = c(16000, 4000),
   ssize              = 30,
   seed               = 1)
summary(fit_kirc, threshold = 0.5)

## Figure export: reproduce the article and appendix PDF figures.
## Device management and presentation settings are kept after the examples.
invisible(grDevices::graphics.off())
dir.create("figures", showWarnings = FALSE)

# Presentation only: public IntegMultiReg plotting arguments, no model changes.
# UMN palette: https://brand.umn.edu/colors (accessed 2026-11-22).
umn <- list(maroon = "#6D001F", gold = "#FFCC33", grey = "#5A5A5A")
umn$platform <- unname(unlist(umn))
umn$heat <- grDevices::colorRampPalette(c("#F5F1EC", umn$maroon))(64)

# The 6.5-inch device is included at 6.125 inches in the JSS article.
# Scale type and strokes with device width so multipanel figures match it.
# Probe the actual device: capabilities("cairo") alone can be misleading on macOS.
replay_cairo_available <- local({
  available <- NULL
  function() {
    if (is.null(available)) {
      file <- tempfile(fileext = ".pdf")
      device <- grDevices::dev.cur()
      available <<- tryCatch(withCallingHandlers(
        {
          grDevices::cairo_pdf(file)
          graphics::plot.new()
          grDevices::dev.off()
          isTRUE(file.info(file)$size > 1000)
        },
        warning = function(w) stop(conditionMessage(w))
      ), error = function(e) FALSE)
      if (grDevices::dev.cur() != device) grDevices::dev.off()
      unlink(file)
    }
    available
  }
})
replay_pdf <- function(file, width = 6.5, height = 3, pointsize = 10, family = "Nimbus Sans", ...) {
  if (replay_cairo_available()) {
    grDevices::cairo_pdf(file, width = width, height = height, pointsize = pointsize, family = family, ...)
  } else {
    grDevices::pdf(file, width = width, height = height, pointsize = pointsize, family = "Helvetica", useDingbats = FALSE, ...)
  }
}

umn_pdf <- function(file, width = 6.5, height = 3, code) {
  scale <- width / 6.5
  replay_pdf(file,
    width = width, height = height,
    pointsize = 10 * scale, family = "Nimbus Sans"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(
    bty = "l", lwd = 0.8 * scale, fg = "#242424",
    col.axis = "#242424", col.lab = "#242424",
    col.main = "#242424", lend = "round"
  )
  force(code)
  invisible(NULL)
}

umn_trace <- function(fit, type = "trace", ...) {
  plot(fit,
    type = type, col = umn$maroon, base_cex = 0.9,
    lwd = 0.8, las = 1, ...
  )
}

umn_selection <- function(fit, platform = NULL) {
  plot(fit,
    type = "selection", platform = platform, col = umn$heat,
    cex_axis = 0.85, cex_lab = 1, cex_main = 1.05
  )
}

umn_top_features <- function(fit, top = 10) {
  # Same max-mPIP ranking as plot_top_features(), with contrast-aware labels.
  m <- stats::coef(fit)
  rows <- lapply(seq_along(m), function(i) {
    data.frame(
      platform = fit$platform_names[i], feature = colnames(m[[i]]),
      mpip = apply(m[[i]], 2, max),
      subgroup = rownames(m[[i]])[apply(m[[i]], 2, which.max)],
      row.names = NULL
    )
  })
  tab <- do.call(rbind, rows)
  tab <- tab[order(tab$mpip, decreasing = TRUE), , drop = FALSE]
  tab <- head(tab, top)
  ord <- rev(seq_len(nrow(tab)))
  platform <- match(tab$platform[ord], fit$platform_names)
  op <- graphics::par(mar = c(4.8, 8.8, 3.2, 1), mgp = c(2.7, 0.8, 0))
  on.exit(graphics::par(op), add = TRUE)
  bp <- graphics::barplot(tab$mpip[ord],
    horiz = TRUE, las = 1,
    names.arg = paste0(tab$feature[ord], " (", tab$platform[ord], ")"),
    xlim = c(0, 1), col = umn$platform[platform], border = NA,
    xlab = "Maximum subgroup mPIP",
    main = sprintf("Top %d features by max subgroup mPIP", nrow(tab)),
    cex.axis = 0.9, cex.lab = 1, cex.main = 1.05, cex.names = 0.9
  )
  graphics::abline(v = 0.5, lty = 2, col = umn$grey, lwd = 0.8)
  inside <- tab$mpip[ord] >= 0.5
  text_col <- ifelse(inside & platform != 2L, "white", "#242424")
  graphics::text(tab$mpip[ord], bp,
    labels = tab$subgroup[ord],
    pos = ifelse(inside, 2, 4), offset = 0.35,
    col = text_col, cex = 0.9
  )
  invisible(tab)
}

umn_pdf(file.path("figures", "selection.pdf"),
  width = 9, height = 4.2,
  code = umn_selection(fit)
)
umn_pdf(file.path("figures", "top_features.pdf"),
  height = 3.6,
  code = umn_top_features(fit)
)
umn_pdf(file.path("figures", "trace.pdf"), code = umn_trace(fit))
umn_pdf(file.path("figures", "theta-trace.pdf"),
  code = umn_trace(fit, type = "theta_trace", platform = 1, parameter = 1)
)
umn_pdf(file.path("figures", "selection-trace.pdf"),
  code = umn_trace(fit,
    type = "selection_trace", platform = 1,
    subgroup = 3, feature = 5
  )
)
