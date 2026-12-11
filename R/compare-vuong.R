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
#' row's model over the earlier one.
#'
#' @param table A `latents_comparison` with its `models` attribute.
#' @return `table` with `vuong_lr`, `vuong_lr_p`, `omega2`, `omega2_p`,
#'   `vuong_z` and `vuong_p`, `NA` in the first row, and their display.
#' @noRd
.latents_comparison_vuong <- function(table) {
  models <- attr(table, "models")
  labels <- names(models)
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
    .latents_vuong_pair(parts[[i]], parts[[i - 1L]])
  })
  empty <- data.frame(vuong_lr = NA_real_, vuong_lr_p = NA_real_, omega2 = NA_real_,
                      omega2_p = NA_real_, vuong_z = NA_real_, vuong_p = NA_real_)
  tests <- do.call(rbind, c(list(empty), rows))
  table[names(tests)] <- tests
  column <- .latents_column
  attr(table, "display") <- c(attr(table, "display"), list(
    column("LR", "vuong_lr"), column("p(LR)", "vuong_lr_p", "p"),
    column("omega2", "omega2", "number"), column("p(omega2)", "omega2_p", "p"),
    column("z", "vuong_z"), column("p(z)", "vuong_p", "p")))
  table
}

#' Vuong's three tests of one model against another
#'
#' @param model,reference From `.latents_vuong_parts()` with the unit
#'   contributions added, for this row's model and the row before.
#' @return A one-row data frame of the six statistics.
#' @noRd
.latents_vuong_pair <- function(model, reference) {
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
  data.frame(vuong_lr = lr, vuong_lr_p = .latents_imhof_upper(lr, lambda),
             omega2 = omega2, omega2_p = .latents_imhof_upper(n * omega2, lambda^2),
             vuong_z = z,
             vuong_p = if (is.na(z)) NA_real_ else stats::pnorm(z, lower.tail = FALSE))
}
