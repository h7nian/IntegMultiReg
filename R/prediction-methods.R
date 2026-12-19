.imr_predictions <- function(tables, excluded) {
  structure(tables, class = "imr_prediction", excluded = excluded)
}

#' Inspect grouped IMR predictions
#'
#' @param x,object An imr_prediction object.
#' @param row.names,optional,... Reserved method arguments.
#' @return A subject-level data frame, a summary of prediction coverage
#'   by subgroup or the input invisibly when printed. Missing predictions
#'   have an exclusion reason. Posterior predictions also include endpoints.
#' @export
as.data.frame.imr_prediction <- function(x, row.names = NULL, optional = FALSE, ...) {
  d <- .imr_bind(x, "subgroup")
  d$subgroup <- sub("^model:", "", d$subgroup)
  d$reason <- rep(NA_character_, nrow(d))
  excluded <- attr(x, "excluded")
  if (NROW(excluded)) {
    for (nm in setdiff(names(d), names(excluded))) excluded[[nm]] <- NA_real_
    d <- rbind(d, excluded[names(d)])
  }
  d[c("id", setdiff(names(d), "id"))]
}

#' @rdname as.data.frame.imr_prediction
#' @export
summary.imr_prediction <- function(object, ...) {
  d <- as.data.frame(object)
  groups <- unique(c(sub("^model:", "", names(object)), d$subgroup))
  g <- match(d$subgroup, groups)
  n <- tabulate(g, length(groups))
  ok <- tabulate(g[is.finite(d$predict)], length(groups))
  data.frame(subgroup = groups, subjects = n, predicted = ok, excluded = n - ok)
}

#' @rdname as.data.frame.imr_prediction
#' @export
print.imr_prediction <- function(x, ...) {
  print(summary(x), row.names = FALSE)
  invisible(x)
}
