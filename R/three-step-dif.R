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
  invisible(NULL)
}

#' The covariates a step-one fit uses: membership covariates and the
#' covariates of direct effects on indicators
#' @param x A fit.
#' @return A character vector.
#' @noRd
.step3_fit_covariates <- function(x) {
  # Direct effects on continuous indicators and on categorical, ordinal or
  # count items are stored apart.
  unique(c(x$profile_covariates, x$group_covariates,
           x$extra_data$direct$effects$covariate,
           x$extra_data$item_direct$effects$covariate))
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
