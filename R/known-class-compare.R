# compare_models() for fits with known classes (R/known-class.R): the
# comparison table, and the likelihood-ratio test of measurement invariance.

#' Compare fits with known classes, and test one invariance level against
#' the next
#'
#' The levels are nested: `"full"` within `"measurement"` within `"means"`
#' within `"none"`. Two fits are nested when they have the same data, known
#' classes, indicators, number of classes, covariance structure and settings,
#' and the first holds more equal across the known classes. Twice the
#' difference in log likelihoods is then referred to the chi-square
#' distribution with the difference in free parameters (the class sizes,
#' variances or means freed in every known class but one).
#'
#' @param fits The fits, all of class `multilpa_known_class`.
#' @param labels Their row labels.
#' @param test `"none"` or `"lrt"`.
#' @return A `latents_comparison`.
#' @noRd
.latents_known_compare <- function(fits, labels, test) {
  if (length(fits) < 2L) {
    stop(errorCondition("`compare_models()` needs two or more fits.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.",
                        class = "latents_bad_argument", call = NULL))
  }
  signature <- function(fit) {
    list(variable = fit$known_class$variable, levels = fit$known_class$levels,
         index = fit$known_class$index, vars = fit$vars,
         data = get_results(fit, "data"))
  }
  reference <- signature(fits[[1L]])
  same <- vapply(fits, function(fit) {
    isTRUE(all.equal(signature(fit), reference, tolerance = 0))
  }, logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data or known classes from %s: models are",
      "compared only on the same observations and the same known classes."),
      paste(labels[!same], collapse = ", "), if (sum(!same) > 1L) "are" else "is",
      labels[1L]), class = "latents_incomparable_models", call = NULL))
  }
  table <- do.call(rbind, lapply(seq_along(fits), function(i) {
    criteria <- .latents_known_criteria(fits[[i]])
    data.frame(model = labels[[i]], n_profiles = as.integer(fits[[i]]$n_profiles),
               invariance = fits[[i]]$invariance,
               structure = fits[[i]]$covariance_structure,
               n_parameters = as.integer(fits[[i]]$n_parameters),
               log_likelihood = fits[[i]]$log_likelihood, aic = criteria$aic,
               bic = criteria$bic, sabic = criteria$sabic, icl = criteria$icl,
               relative_entropy = criteria$relative_entropy,
               converged = isTRUE(fits[[i]]$converged),
               n_best_replicated = as.integer(fits[[i]]$n_best_replicated),
               stringsAsFactors = FALSE)
  }))
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  column <- .latents_column
  display <- list(
    column("Model", "model", "text"), column("Invariance", "invariance", "text"),
    column("k", "n_parameters", "integer"), column("LogLik", "log_likelihood"),
    column("BIC", "bic"),
    column(if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC", "delta_bic"),
    column("Weight", "bic_weight", "share"), column("Entropy", "relative_entropy"))
  if (identical(test, "lrt")) {
    tests <- lapply(seq_along(fits)[-1L], function(i) {
      .latents_known_lrt(fits[[i - 1L]], fits[[i]], labels[[i - 1L]], labels[[i]])
    })
    table$lr_statistic <- c(NA_real_, vapply(tests, `[[`, numeric(1), "statistic"))
    table$lr_df <- c(NA_integer_, vapply(tests, `[[`, integer(1), "df"))
    table$lr_p_value <- stats::pchisq(table$lr_statistic, table$lr_df,
                                      lower.tail = FALSE)
    display <- c(display, list(column("LR", "lr_statistic"),
                               column("df", "lr_df", "integer"),
                               column("p", "lr_p_value", "p")))
  }
  table <- .latents_table(table, title = "Model comparison, known classes",
                          display = display)
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}

#' The likelihood-ratio test of one invariance level against a freer one
#' @param null,alternative Consecutive known-class fits.
#' @param null_label,alternative_label Their labels.
#' @return A list with `statistic` and `df`; raises `latents_bad_nesting`,
#'   `latents_no_converge` or `latents_reversed_likelihood` otherwise.
#' @noRd
.latents_known_lrt <- function(null, alternative, null_label, alternative_label) {
  refuse <- function(reason) {
    stop(errorCondition(sprintf(paste(
      "%s is not nested in %s for a likelihood-ratio test: %s. List the models",
      "from the most restricted to the most general."),
      null_label, alternative_label, reason),
      class = "latents_bad_nesting", call = NULL))
  }
  if (!isTRUE(null$converged) || !isTRUE(alternative$converged)) {
    stop(errorCondition(sprintf(paste(
      "%s did not converge, so the likelihood-ratio test would compare",
      "unfinished fits."), if (!isTRUE(null$converged)) null_label else alternative_label),
      class = "latents_no_converge", call = NULL))
  }
  settings <- function(fit) {
    arguments <- fit$arguments
    arguments[c("n_starts", "max_iter", "tol", "seed", "select_start", "acceleration",
                "cores", "search", "n_screen", "screen_iter", "boundary")] <- NULL
    list(verb = fit$verb, structure = fit$covariance_structure,
         categorical = sort(fit$categorical), ordinal = sort(fit$ordinal),
         count = sort(fit$count), missing = fit$missing,
         arguments = arguments[order(names(arguments))])
  }
  if (!identical(null$n_profiles, alternative$n_profiles)) {
    refuse(paste("they differ in the number of classes, where the chi-square",
                 "reference does not hold; use the information criteria"))
  }
  if (!isTRUE(all.equal(settings(null), settings(alternative)))) {
    refuse(paste("they differ in the covariance structure, the indicators' coding",
                 "or the estimation settings"))
  }
  rank <- match(c(null$invariance, alternative$invariance), .latents_known_levels())
  if (rank[[1L]] >= rank[[2L]]) {
    refuse(sprintf("invariance \"%s\" is not more restricted than \"%s\"",
                   null$invariance, alternative$invariance))
  }
  df <- as.integer(alternative$n_parameters - null$n_parameters)
  if (df <= 0L) {
    refuse(sprintf("the second estimates %d free parameters against %d",
                   alternative$n_parameters, null$n_parameters))
  }
  tolerance <- max(null$arguments$tol %||% 1e-8, alternative$arguments$tol %||% 1e-8)
  window <- 100 * tolerance * (1 + abs(null$log_likelihood))
  statistic <- 2 * (alternative$log_likelihood - null$log_likelihood)
  if (statistic < -window) {
    stop(errorCondition(sprintf(paste(
      "%s has a lower likelihood than %s, in which it is nested, by %.3g:",
      "refit %s with more starts first."), alternative_label, null_label,
      -statistic / 2, alternative_label),
      class = "latents_reversed_likelihood", call = NULL))
  }
  list(statistic = max(0, statistic), df = df)
}
