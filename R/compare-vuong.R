# Vuong's (1989) tests between two models fitted to the same units, nested,
# overlapping or non-nested, in the three forms Latent GOLD 6 reports
# (Vermunt and Magidson 2021, section 10.3): the robust likelihood-ratio
# test, the test of distinguishability on the variance of the unit
# log-likelihood differences, and the z test of non-nested models.

#' Add Vuong's tests to a comparison of profile and class models
#'
#' Each row is compared with the row before it. With `m_i` the difference
#' of unit `i`'s log-likelihood contributions (this row's minus the earlier
#' row's) over the `n` independent units, `LR = 2 sum m_i`,
#' `omega2 = mean(m^2) - mean(m)^2` and `z = sqrt(n) mean(m) / omega`.
#' `LR` and `n omega2` are referred to weighted sums of chi-square(1)
#' variables whose weights are the eigenvalues of Vuong's `W`, and their
#' squares, built from both models' unit scores and observed information
#' (`.latents_vuong_weights()`, the matrix of the Lo-Mendell-Rubin test);
#' `z` to the standard normal, one-sided, so a small `vuong_p` favours this
#' row's model over the earlier one. `vuong_regime` names which reference
#' applies (`.latents_vuong_regime()`), and only its p-values are given.
#'
#' @param table A `latents_comparison` with its `models` attribute.
#' @return `table` with `vuong_regime`, `vuong_lr`, `vuong_lr_p`, `omega2`,
#'   `omega2_p`, `vuong_z` and `vuong_p`, `NA` in the first row, and their
#'   display.
#' @noRd
.latents_comparison_vuong <- function(table) {
  models <- attr(table, "models")
  labels <- names(models)
  # Per-unit scores and the observed information are what Vuong's weights
  # are built from; parameter_inference() gives them for profile and class
  # models without membership covariates only.
  unscored <- vapply(models, inherits, logical(1),
                     c("multilpa_covariates", "multilpa_transitions", "multilpa_lta"))
  if (any(unscored)) {
    stop(errorCondition(sprintf(paste(
      "`compare_models(test = \"vuong\")` compares profile and class models",
      "without membership covariates, whose per-unit scores and observed",
      "information it needs; %s %s membership covariates or transitions.",
      "Compare them with test = \"lrt\" or bootstrap_lrt()."),
      paste(labels[unscored], collapse = ", "), if (sum(unscored) > 1L) "have" else "has"),
      class = "latents_unsupported_inference", call = NULL))
  }
  invisible(lapply(models, function(fit) {
    if (.latents_is_weighted(fit)) {
      .latents_refuse_weights(paste(
        "`compare_models(test = \"vuong\")`: Vuong's reference distributions",
        "are those of independent, equally weighted units"))
    }
    .multilpa_refuse_noise(fit, "`compare_models(test = \"vuong\")`")
    if (!is.null(fit$prior)) {
      stop(errorCondition(paste(
        "`compare_models(test = \"vuong\")` needs maximum-likelihood fits; a fit",
        "with `prior` is estimated at a posterior mode. Refit without `prior`."),
        class = "latents_unsupported_prior", call = NULL))
    }
  }))
  # Vuong's reference distributions assume every parameter inside its range;
  # a factor mixture with an estimate held at its edge has standard errors
  # conditional on it, but no Vuong test.
  # A variance the user held fixed is a constant, not an estimate at its edge.
  bounded <- vapply(models, function(fit) {
    isTRUE(fit$boundary) && !("variances" %in% (fit$fixed %||% character()))
  }, logical(1))
  if (any(bounded)) {
    stop(errorCondition(sprintf(paste(
      "%s %s an estimate at the edge of its range (such as a unique variance",
      "of zero), where Vuong's reference distributions do not hold. Compare",
      "with bootstrap_lrt(), or refit without that edge."),
      paste(labels[bounded], collapse = ", "), if (sum(bounded) > 1L) "have" else "has"),
      class = "latents_boundary_fit", call = NULL))
  }
  converged <- vapply(models, function(fit) isTRUE(fit$converged), logical(1))
  if (!all(converged)) {
    stop(errorCondition(sprintf(paste(
      "%s did not converge, so Vuong's tests would compare unfinished fits."),
      paste(labels[!converged], collapse = ", ")),
      class = "latents_no_converge", call = NULL))
  }
  parts <- lapply(models, function(fit) {
    scored <- .latents_vuong_parts(fit)
    units <- .multilpa_inference_groups(fit)
    contributions <- unname(fit$group_log_likelihood)
    stopifnot("one log-likelihood contribution per scored unit" =
                length(contributions) == length(units) &&
                sum(units) == nrow(scored$scores))
    scored$contributions <- contributions[units]
    scored
  })
  rows <- lapply(seq_along(models)[-1L], function(i) {
    .latents_vuong_pair(parts[[i]], parts[[i - 1L]],
                        .latents_vuong_regime(models[[i]], models[[i - 1L]]))
  })
  empty <- data.frame(vuong_regime = NA_character_, vuong_lr = NA_real_,
                      vuong_lr_p = NA_real_, omega2 = NA_real_, omega2_p = NA_real_,
                      vuong_z = NA_real_, vuong_p = NA_real_, stringsAsFactors = FALSE)
  tests <- do.call(rbind, c(list(empty), rows))
  table[names(tests)] <- tests
  column <- .latents_column
  attr(table, "display") <- c(attr(table, "display"), list(
    column("Vuong", "vuong_regime", "text"),
    column("LR", "vuong_lr"), column("p(LR)", "vuong_lr_p", "p"),
    column("omega2", "omega2", "number"), column("p(omega2)", "omega2_p", "p"),
    column("z", "vuong_z"), column("p(z)", "vuong_p", "p")))
  table
}

# The level of Vuong's test of distinguishability at which a pair that is not
# nested is read as distinguishable, and the z test applied (Vuong 1989,
# section 6). A fixed, stated level rather than a tuning parameter.
.latents_vuong_alpha <- 0.05

#' Which of Vuong's references applies to a pair of fits
#'
#' * `"nested"`: the same numbers of classes and one model a restriction of
#'   the other (as for `test = "lrt"`): `LR`, oriented from the restricted
#'   model to the general one, against the weighted chi-squares (Vuong's
#'   robust likelihood-ratio test). The z test does not apply, since under
#'   the null the models coincide and `omega2` is zero.
#' * `"class_count"`: different numbers of classes, the smaller model's
#'   measurement a restriction of the larger's. The weighted tail of `LR` is
#'   then the Vuong-Lo-Mendell-Rubin approximation, not an exact reference
#'   (the null lies on the boundary of the larger model).
#' * otherwise (and for a factor mixture model, whose nesting is not
#'   charted) the models overlap or are not nested, and Vuong's sequential
#'   procedure applies: the test of distinguishability first (`omega2`, or
#'   `LR`, against its weighted reference); if it does not reject at the 5%
#'   level the pair is `"overlapping"` (the data cannot tell the models
#'   apart) and no z test is made; if it does, the pair is `"non_nested"`
#'   and `vuong_z` is referred to the standard normal.
#'
#' @param model,reference This row's fit and the earlier row's.
#' @return A list of `regime` (`"nested"`, `"class_count"` or `NA` for a pair
#'   decided by the distinguishability test) and `restricted` (`"model"`,
#'   `"reference"` or `NA`): which fit is the restricted one.
#' @noRd
.latents_vuong_regime <- function(model, reference) {
  undecided <- list(regime = NA_character_, restricted = NA_character_)
  # The nesting of a factor mixture model in another model is not charted
  # (`.multilpa_lrt_nesting()` covers the covariance structures); such a
  # pair is decided by the distinguishability test.
  factor <- vapply(list(model, reference), function(fit) {
    .latents_is_factor_structure(fit$covariance_structure)
  }, logical(1))
  if (any(factor)) return(undecided)
  counts <- function(fit) c(fit$n_profiles, fit$n_group_classes %||% 1L)
  within <- function(inner, outer) {
    is.null(.multilpa_lrt_nesting(inner, outer)) &&
      outer$n_parameters > inner$n_parameters
  }
  same <- identical(as.integer(counts(model)), as.integer(counts(reference)))
  if (same) {
    if (within(reference, model)) return(list(regime = "nested", restricted = "reference"))
    if (within(model, reference)) return(list(regime = "nested", restricted = "model"))
    return(undecided)
  }
  if (all(counts(reference) <= counts(model)) && within(reference, model)) {
    return(list(regime = "class_count", restricted = "reference"))
  }
  if (all(counts(model) <= counts(reference)) && within(model, reference)) {
    return(list(regime = "class_count", restricted = "model"))
  }
  undecided
}

#' Vuong's three tests of one model against another
#'
#' @param model,reference From `.latents_vuong_parts()` with the unit
#'   contributions added, for this row's model and the row before.
#' @param regime From `.latents_vuong_regime()`.
#' @return A one-row data frame: the regime and the six statistics, each
#'   p-value `NA` where its reference does not apply.
#' @noRd
.latents_vuong_pair <- function(model, reference, regime) {
  if (length(model$contributions) != length(reference$contributions)) {
    stop(errorCondition(
      "Vuong's tests compare models fitted to the same units; these count different units.",
      class = "latents_incomparable_models", call = NULL))
  }
  difference <- model$contributions - reference$contributions
  n <- length(difference)
  lr <- 2 * sum(difference)
  omega2 <- mean(difference^2) - mean(difference)^2
  lambda <- .latents_vuong_weights(model, reference)
  z <- if (omega2 > 0) sqrt(n) * mean(difference) / sqrt(omega2) else NA_real_
  # LR from the restricted model to the general one: W's eigenvalues change
  # sign with the order of the two models, and so does LR.
  sign <- if (identical(regime$restricted, "model")) -1 else 1
  lr_p <- .latents_imhof_upper(sign * lr, sign * lambda)
  omega2_p <- .latents_imhof_upper(n * omega2, lambda^2)
  z_p <- if (is.na(z)) NA_real_ else stats::pnorm(z, lower.tail = FALSE)
  label <- regime$regime
  if (is.na(label)) {
    label <- if (isTRUE(omega2_p < .latents_vuong_alpha)) "non_nested" else "overlapping"
  }
  data.frame(vuong_regime = label, vuong_lr = lr,
             vuong_lr_p = lr_p,
             omega2 = omega2,
             omega2_p = if (label %in% c("overlapping", "non_nested")) omega2_p else NA_real_,
             vuong_z = z,
             vuong_p = if (identical(label, "non_nested")) z_p else NA_real_,
             stringsAsFactors = FALSE)
}
