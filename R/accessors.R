.imr_index <- function(value, labels, arg, multiple = FALSE) {
  idx <- if (is.character(value)) match(value, labels) else value
  if (!is.numeric(idx) || !length(idx) || (!multiple && length(idx) != 1L) ||
      any(!is.finite(idx)) || any(idx != floor(idx)) ||
      any(idx < 1L | idx > length(labels)) || anyDuplicated(idx)) {
    .imr_abort(sprintf("Invalid `%s`. Select by name or whole-number index.", arg))
  }
  as.integer(idx)
}

.imr_require <- function(object, cls) {
  if (!inherits(object, cls)) .imr_abort(sprintf("Expected an object of class %s.", cls))
}

.imr_bind <- function(tables, label) {
  rows <- lapply(seq_along(tables), function(i) {
    d <- tables[[i]]
    d[[label]] <- rep(names(tables)[i], nrow(d))
    d[c(label, setdiff(names(d), label))]
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

#' Inspect model inputs and fitted subgroups
#'
#' @param object An imr_data object or a fitted imr model. Latent responses
#'   require a fit. Example metadata are also available on fits made
#'   directly from the corresponding data object.
#' @param type Input to extract. The simulated data provide `"truth"`.
#'   For `kircIMR`, use `"source"` for provenance, `"feature_screening"` for
#'   the screening method and scores, and `"paper_alignment"` for the
#'   comparison with the published case study.
#' @return Platform and covariate names are character vectors. Subgroup
#'   counts cover eligible subjects for data and modeled subjects for a fit.
#'   latent_responses() returns posterior mean working responses by subgroup,
#'   named by subject ID. model_inputs() returns platform tables, a response
#'   or covariate table, the list of active simulated features or the
#'   requested metadata list.
#' @examples
#' subgroup_sizes(kircIMR)
#' model_inputs(kircIMR, "paper_alignment")$package_screened_features
#' platform_names(simIMR_survival)
#' @export
platform_names <- function(object) {
  if (inherits(object, "imr_data")) return(names(object$platforms))
  .imr_require(object, "imr")
  object$platform_names
}

#' @rdname platform_names
#' @export
covariate_names <- function(object) {
  if (inherits(object, "imr_data")) return(setdiff(names(object$covariates), "id"))
  .imr_require(object, "imr")
  object$covariate_names
}

#' @rdname platform_names
#' @export
subgroup_sizes <- function(object) {
  if (inherits(object, "imr_data")) {
    return(stats::setNames(as.integer(object$subgroup_sizes), names(object$subgroup_sizes)))
  }
  .imr_require(object, "imr")
  object$sample_size
}

#' @rdname platform_names
#' @export
model_inputs <- function(object, type = c("platforms", "outcome", "covariates",
                                         "truth", "source", "feature_screening",
                                         "paper_alignment")) {
  if (inherits(object, "imr")) object <- object$input_data
  .imr_require(object, "imr_data")
  type <- match.arg(type)
  if (!type %in% names(object)) .imr_abort("Requested metadata is unavailable for these data.")
  object[[type]]
}

#' @rdname platform_names
#' @export
latent_responses <- function(object) {
  .imr_require(object, "imr")
  z <- Map(stats::setNames, object$estimate_latent_y, object$subject_ids)
  stats::setNames(z, object$model_bitstrings)
}

#' Extract retained selection and interaction draws
#'
#' @param object An imr fit.
#' @param platform One platform name or index.
#' @return A matrix with one row per retained draw. Columns identify a
#'   subgroup and feature (subgroups vary fastest) or a subgroup pair.
#'   A platform without interactions has zero interaction columns.
#' @export
selection_draws <- function(object, platform) {
  .imr_require(object, "imr")
  p <- .imr_index(platform, platform_names(object), "platform")
  template <- .imr_mpip(object, p)
  n <- length(object$gam_sample)
  out <- matrix(unlist(lapply(object$gam_sample, function(x) x[[p]]),
                       use.names = FALSE), nrow = length(template), ncol = n)
  if (length(template)) {
    rownames(out) <- as.vector(outer(rownames(template), colnames(template), paste, sep = ":"))
  }
  t(out)
}

# The sampler stores the lower triangle row by row. Reading the symmetric
# upper triangle by column gives the same order: (1,2), (1,3), (2,3), ...
.imr_theta_pairs <- function(object, platform) {
  groups <- object$model_bitstrings[object$platform_models[[platform]]]
  idx <- which(upper.tri(object$theta_mean[[platform]]), arr.ind = TRUE)
  data.frame(subgroup1 = groups[idx[, 1L]], subgroup2 = groups[idx[, 2L]])
}

#' @rdname selection_draws
#' @export
interaction_draws <- function(object, platform) {
  .imr_require(object, "imr")
  p <- .imr_index(platform, platform_names(object), "platform")
  x <- object$theta_sample[[p]]
  if (is.null(x)) return(matrix(numeric(), length(object$gam_sample), 0L))
  if (ncol(x)) {
    pairs <- .imr_theta_pairs(object, p)
    colnames(x) <- paste(pairs$subgroup1, pairs$subgroup2, sep = ":")
  }
  x
}
