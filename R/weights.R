#' Resolve sampling weights to one scaled weight per unit
#'
#' Sampling weights belong to the independent units the likelihood sums over:
#' the groups of a two-level fit, the rows of a single-level one, the persons
#' of a transition fit. A weight that varies inside a unit would be a
#' within-unit weight, which needs a different estimator, so it is refused.
#' The weights are scaled to sum to the number of units with a positive
#' weight, as Mplus scales to the sample size, so the pseudo log likelihood and
#' the information criteria stay on the sample's scale. A unit of weight zero
#' contributes nothing and is not part of that sample: counting it inflated
#' every other weight, so adding four zero-weight groups to fifteen scaled the
#' log likelihood by 19/15 (review 2026-10-26, ML-1).
#'
#' Rows grouped into clusters with no group-level model (`multilpa(id =,
#' n_group_classes = 1)`, Mplus `TYPE = COMPLEX`) are the observations: the
#' clusters group them only for the standard errors. Their weights are scaled,
#' as Mplus scales them, so the rows of positive weight sum to their number
#' (`rows = TRUE`); the units would sum to the number of clusters instead, and
#' with clusters of unequal size the pseudo log likelihood, the information
#' criteria and the MLR scaling correction would differ from Mplus's by a
#' constant factor (equivalence/mplus-fixtures, complex-weights). Estimates and
#' robust errors do not depend on this scale.
#'
#' @param data The data frame of the fit.
#' @param weights `NULL`, or the name of a numeric column of `data`.
#' @param group_index Integer unit of each row, `1..n_groups`.
#' @param n_groups Number of units.
#' @param rows Whether to scale the rows, not the units, to their number.
#' @return `NULL` for no weights, otherwise a numeric vector of length
#'   `n_groups` (one weight per unit) that sums to the number of units with a
#'   positive weight, or, with `rows = TRUE`, whose value on each row sums to
#'   the number of rows with a positive weight.
#' @noRd
.latents_sampling_weights <- function(data, weights, group_index, n_groups, rows = FALSE) {
  stopifnot("`rows` must be TRUE or FALSE" = isTRUE(rows) || isFALSE(rows))
  if (is.null(weights)) return(NULL)
  if (!is.character(weights) || length(weights) != 1L || is.na(weights) ||
      !weights %in% names(data)) {
    stop(errorCondition(
      "`weights` must name one column of `data` holding a sampling weight per unit.",
      class = "latents_bad_weights", call = NULL))
  }
  values <- data[[weights]]
  if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) ||
      any(values < 0)) {
    stop(errorCondition(sprintf(
      "Sampling weights in `%s` must be finite, non-missing and non-negative.",
      weights), class = "latents_bad_weights", call = NULL))
  }
  stopifnot("one unit per row" = length(group_index) == length(values))
  unit <- as.vector(tapply(values, group_index, min))
  maximum <- as.vector(tapply(values, group_index, max))
  # Compare relative variation before normalizing. An absolute floor of one
  # accepted genuinely varying weights whenever their common units were small.
  spread <- ifelse(maximum > 0, 1 - unit / maximum, 0)
  if (any(spread > sqrt(.Machine$double.eps))) {
    stop(errorCondition(sprintf(paste(
      "Sampling weights in `%s` vary inside a unit. The pseudo likelihood",
      "weights the independent units (the `id` groups, or the rows of a",
      "single-level fit); a within-unit weight is not supported."), weights),
      class = "latents_bad_weights", call = NULL))
  }
  if (sum(unit) <= 0 || sum(unit > 0) < 2L) {
    stop(errorCondition(sprintf(
      "Sampling weights in `%s` must be positive for at least two units.", weights),
      class = "latents_bad_weights", call = NULL))
  }
  stopifnot("one weight per unit" = length(unit) == n_groups)
  # Normalize before summing or multiplying: finite raw weights can overflow
  # both operations even though their relative weights are well defined.
  relative <- unit / max(unit)
  # A positive ratio smaller than the representable range must not turn a
  # sampled unit into an absent unit, or lower the normalization of every
  # other weight. Its negligible mass is represented by the smallest double.
  relative[unit > 0 & relative == 0] <- .Machine$double.xmin * .Machine$double.eps
  if (rows) {
    per_row <- relative[group_index]
    return(relative * (sum(per_row > 0) / sum(per_row)))
  }
  relative * (sum(unit > 0) / sum(relative))
}

#' Refuse an option that sampling weights do not support
#' @param what The option, as the caller should read it.
#' @return Never returns; raises `latents_unsupported_weights`.
#' @noRd
.latents_refuse_weights <- function(what) {
  stop(errorCondition(sprintf(paste(
    "Sampling weights are not supported with %s."), what),
    class = "latents_unsupported_weights", call = NULL))
}

#' Weighted fits report sandwich standard errors only
#'
#' Under pseudo maximum likelihood the inverse Hessian of the weighted log
#' likelihood is not the variance of the estimate, and neither is the outer
#' product of the weighted scores alone; the sandwich of the two is.
#' A weighted fit therefore defaults to `"robust"` and refuses the others.
#'
#' The refusal names only the alternatives the caller's family offers: the
#' sandwich always, and the bootstrap only where the caller says its
#' inference has one for a weighted fit. A mixture regression, whose
#' inference has no bootstrap, was told to use `method = "bootstrap"`.
#'
#' @param weighted Whether the fit carries sampling weights.
#' @param vcov_type The requested type, already matched.
#' @param defaulted Whether the caller left `vcov_type` at its default.
#' @param bootstrap Whether the caller's inference offers
#'   `method = "bootstrap"` for this weighted fit, so the refusal may name it.
#' @return The type to use; raises `latents_unsupported_weights` for a
#'   non-robust type asked of a weighted fit.
#' @noRd
.latents_weighted_vcov <- function(weighted, vcov_type, defaulted,
                                   bootstrap = FALSE) {
  stopifnot("`bootstrap` must be TRUE or FALSE" =
              isTRUE(bootstrap) || isFALSE(bootstrap))
  if (!isTRUE(weighted)) return(vcov_type)
  if (defaulted) return("robust")
  if (!identical(vcov_type, "robust")) {
    stop(errorCondition(sprintf(paste(
      "A fit with sampling weights is a pseudo likelihood fit, whose",
      "`vcov_type = \"%s\"` errors are not valid; use `vcov_type = \"robust\"`",
      "(the default for weighted fits)%s."), vcov_type,
      if (bootstrap) " or `method = \"bootstrap\"`" else ""),
      class = "latents_unsupported_weights", call = NULL))
  }
  vcov_type
}

#' Whether a fit carries sampling weights
#' @param fit Any fit of the package.
#' @return `TRUE` when the fit was made with `weights`.
#' @noRd
.latents_is_weighted <- function(fit) {
  is.list(fit) && !is.null(fit$sampling_weights)
}

#' Print the sampling-weight line of a weighted fit
#'
#' Kish's effective sample size, `(sum w)^2 / sum w^2`, says how much the
#' weights cost in precision; it is shown beside the column name.
#'
#' @param x A fit.
#' @return `NULL`, invisibly; prints one line for a weighted fit, nothing
#'   otherwise.
#' @noRd
.latents_print_weights <- function(x) {
  if (!.latents_is_weighted(x)) return(invisible(NULL))
  weights <- x$sampling_weights
  # The units of positive weight are the sample; zero-weight units are named
  # apart (DOC-1).
  zero <- sum(weights <= 0)
  cat(sprintf(paste("Sampling weights `%s` (pseudo maximum likelihood): Kish",
                    "effective n %.1f of %d units%s\n"),
              x$weights, sum(weights)^2 / sum(weights^2), sum(weights > 0),
              if (zero > 0L) sprintf(" (%d more of weight zero)", zero) else ""))
  .latents_print_level_weights(x)
  invisible(NULL)
}
