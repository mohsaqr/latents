# Step three adjusted for differential item functioning (Vermunt and Magidson
# 2021; Janssen, van Laar, de Rooij, Kuha and Bakk 2019; Latent GOLD's
# `dif =`). When a step-three covariate G has direct effects on indicators,
# the classification errors differ between its categories, P(W | X, G), and a
# single pooled error matrix biases the step-three estimates. The step-one
# model includes G (as a covariate of class membership, with the direct
# effects), and step three uses one error matrix for each category of G:
#
#   D_g[t, s] = sum_{i in g} p_it 1(W_i = s) / sum_{i in g} p_it.

#' Check the `dif` argument of [r3step()] and return each unit's category
#'
#' @param x The step-one fit.
#' @param data The data.
#' @param dif The DIF covariates.
#' @param covariates The step-three covariates.
#' @param level,by_group_class As given to [r3step()].
#' @return `NULL`, invisibly; the caller groups units with
#'   `.step3_dif_groups()`.
#' @noRd
.step3_check_dif <- function(x, data, dif, covariates, level, by_group_class) {
  bad <- function(...) {
    stop(errorCondition(paste(...), class = "latents_bad_argument", call = NULL))
  }
  .latents_require(
    "`dif` must be a character vector of distinct column names" =
      is.character(dif) && !anyNA(dif) && !anyDuplicated(dif))
  if (length(dif) == 0L) return(invisible(NULL))
  if (!all(dif %in% covariates)) {
    bad("`dif` names the step-three covariates whose categories have their own",
        "classification errors; each must also be one of `covariates`.")
  }
  if (.trajectory_is_fit(x) || inherits(x, c("multilpa_known_class", "multilpa_transitions",
                                              "multilpa_lta"))) {
    stop(errorCondition(paste(
      "`dif` is available for a profile or class fit from lpa(), lca(), multilpa()",
      "or multilca()."), class = "latents_unsupported_three_step", call = NULL))
  }
  if (!identical(level, "individuals") || isTRUE(by_group_class)) {
    bad("`dif` applies to `level = \"individuals\"` with `by_group_class = FALSE`.")
  }
  step_one <- .step3_fit_covariates(x)
  outside <- setdiff(step_one, dif)
  if (length(outside) > 0L) {
    stop(errorCondition(sprintf(paste(
      "The step-one fit uses %s, which `dif` does not name: its classification",
      "errors then depend on covariates the adjustment does not condition on."),
      .latents_name_list(outside)), class = "latents_unsupported_three_step", call = NULL))
  }
  distinct <- vapply(dif, function(name) length(unique(data[[name]])), integer(1))
  if (any(distinct > 10L)) {
    stop(errorCondition(sprintf(paste(
      "`dif` needs categorical covariates: %s %s more than ten values, and an",
      "error matrix is estimated for each value."),
      .latents_name_list(dif[distinct > 10L]),
      if (sum(distinct > 10L) > 1L) "have" else "has"),
      class = "latents_bad_covariate", call = NULL))
  }
  # A covariate step one never used did not move its classification, so the
  # errors estimated within its categories differ only by the covariate's
  # association with the classes, the effect step three is after: conditioning
  # on them takes part of that effect away.
  unused <- setdiff(dif, step_one)
  if (length(unused) > 0L) {
    bad(sprintf(paste(
      "`dif` names %s, which the step-one fit does not use: its classification",
      "errors do not depend on %s, and errors estimated within its categories",
      "would absorb part of its effect on class membership. Fit step one with",
      "it (`direct_effects`, and `profile_covariates`), or leave it out of `dif`",
      "for the pooled correction."),
      .latents_name_list(unused), if (length(unused) > 1L) "them" else "it"))
  }
  invisible(NULL)
}

#' The covariates a step-one fit uses: membership covariates and the
#' covariates of direct effects on indicators
#' @param x A fit.
#' @return A character vector.
#' @noRd
.step3_fit_covariates <- function(x) {
  unique(c(x$profile_covariates, x$group_covariates, .step3_direct_covariates(x)))
}

#' The covariates with direct effects on indicators in a step-one fit
#' @param x A fit.
#' @return A character vector; continuous, categorical, ordinal and count
#'   indicators are covered.
#' @noRd
.step3_direct_covariates <- function(x) {
  names(.latents_direct_covariate_frame(x$extra_data)) %||% character()
}

#' A distal-outcome analysis on a fit with direct effects
#'
#' A covariate with a direct effect on an indicator moves the classification
#' with it: the errors differ between its values, and the single pooled error
#' matrix of [three_step()] reads that measurement non-invariance as a
#' difference between the classes. The class means and probabilities of the
#' released analysis are still given, with a warning; the class regressions,
#' count models and inverse propensity weights are refused. The caller asks
#' under the methods that use the errors (BCH and ML) only.
#' @param x The step-one fit.
#' @param refuse Whether the analysis is refused rather than warned about.
#' @return `NULL`, invisibly, after a `latents_pooled_errors` warning; or
#'   `latents_unsupported_three_step`.
#' @noRd
.step3_check_direct_effects <- function(x, refuse) {
  direct <- .step3_direct_covariates(x)
  if (length(direct) == 0L) return(invisible(NULL))
  reason <- sprintf(paste(
    "The step-one fit has direct effects of %s on its indicators, so its",
    "classification errors differ with %s, and three_step() corrects with one",
    "error matrix pooled over every unit:"),
    .latents_name_list(direct), if (length(direct) > 1L) "them" else "it")
  if (refuse) {
    stop(errorCondition(paste(
      reason, "`covariates`, `confounders` and a count `family` are not available",
      "for this fit. A membership regression conditions on the direct effects",
      "with `r3step(dif = )`; for a distal outcome, fit step one without them."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  warning(warningCondition(paste(
    reason, "a difference in measurement between its values can appear as a",
    "difference between the classes. A membership regression conditions on the",
    "direct effects with `r3step(dif = )`."),
    class = "latents_pooled_errors", call = NULL))
  invisible(NULL)
}

#' The units' assigned-class likelihoods under category-specific errors
#'
#' @param pieces The analysed units (posteriors and modal classes).
#' @param groups One category code per unit.
#' @return A list: `by_assigned` (units by classes, `D_g(i)[t, W_i]`) and
#'   `errors` (the error matrix of each category, in category order).
#' @noRd
.step3_dif_assigned <- function(pieces, groups) {
  categories <- sort(unique(groups))
  errors <- lapply(categories, function(category) {
    .multilpa_error_matrix(.multilpa_subset_pieces(pieces, groups == category))
  })
  if (any(vapply(errors, function(matrix) anyNA(matrix), logical(1)))) {
    stop(errorCondition(paste(
      "A category of the `dif` covariates has no posterior weight in some class,",
      "so its classification errors cannot be estimated."),
      class = "latents_inseparable_classes", call = NULL))
  }
  at <- match(groups, categories)
  by_assigned <- t(vapply(seq_along(groups), function(i) {
    errors[[at[[i]]]][, pieces$modal[[i]]]
  }, numeric(pieces$n_classes)))
  list(by_assigned = matrix(by_assigned, ncol = pieces$n_classes), errors = errors)
}

#' One category code per unit from the `dif` covariates
#' @param data The data, already restricted to the analysed units.
#' @param dif The DIF covariates.
#' @return An integer vector.
#' @noRd
.step3_dif_groups <- function(data, dif) {
  keys <- do.call(paste, c(lapply(dif, function(name) format(data[[name]], digits = 15)),
                           sep = "\r"))
  match(keys, sort(unique(keys)))
}
