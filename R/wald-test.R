# Wald tests of linear hypotheses on the parameters of a fitted model,
# without refitting it: Mplus's MODEL TEST and Latent GOLD's user-defined
# Wald tests (Wald 1943; Agresti 2013, section 1.3).

#' Test linear hypotheses about a fitted model's parameters with Wald tests
#'
#' @description
#' `wald_test()` tests whether linear combinations of a fitted model's
#' parameters equal given values, using the estimates and their covariance
#' matrix from [parameter_inference()]: for example, whether a class mean
#' is the same in every class, without fitting the restricted model. Each
#' test may hold several restrictions, tested jointly, and one call may
#' carry several tests.
#'
#' @details
#' `hypothesis` names the parameters by the columns of
#' `parameter_inference(x)` (`level`, `outcome`, `term`, `parameter`): any
#' of these columns it has must identify exactly one parameter per row. A
#' restriction `sum_j c_j theta_j = d` is the rows sharing a `restriction`
#' label, with `c_j` in `weight` (default 1) and `d` in `value` (default 0,
#' the same on every row of a restriction). Restrictions sharing a `test`
#' label are tested together. Without a `restriction` column the rows of a
#' test form one restriction, one linear combination (give each row its own
#' `restriction` label to test several parameters jointly); without `test`
#' every restriction is in one test. This is
#' Latent GOLD's `{(c1) p1 + (c2) p2 = (d)}` and Mplus's
#' `MODEL TEST: d = c1 p1 + c2 p2`.
#'
#' With `R` the restrictions' weights, `r` their values, `theta` the
#' estimates and `V` their covariance, the statistic
#' `W = (R theta - r)' (R V R')^-1 (R theta - r)` is referred to the
#' chi-square distribution with as many degrees of freedom as restrictions.
#' A test of one restriction also reports the contrast `R theta - r`, its
#' standard error and confidence interval, the effect size the test is
#' about. The tests are on the scale `parameter_inference()` reports
#' (probabilities, not logits, for categorical indicators); a Wald test is
#' not invariant to a nonlinear change of scale. `p_adjusted` corrects the
#' p-values across the tests of the call.
#'
#' @param x A fitted model that [parameter_inference()] accepts, including
#'   a fit with membership covariates or with known classes (`known_class`).
#' @param hypothesis A data frame, one row per parameter entering a
#'   restriction: one or more of `level`, `outcome`, `term` and `parameter`
#'   (and `known_class` for a fit with known classes) to name it, and optionally `weight`, `value`, `restriction` and `test`
#'   (see *Details*).
#' @param vcov_type The covariance of the estimates, as in
#'   [parameter_inference()]: `"observed"` (default; `"robust"` for a
#'   weighted fit), `"robust"` or `"opg"`.
#' @param level Confidence level of the contrasts' intervals (default 0.95).
#' @param adjust Multiplicity correction across the tests, any
#'   [stats::p.adjust()] method (default `"BH"`).
#' @return A data frame of class `latents_table`, one row per test: `test`,
#'   `n_restrictions`, `statistic` (the Wald chi-square), `df`, `p_value`,
#'   `p_adjusted` and, for a test of one restriction, `estimate`,
#'   `standard_error`, `conf_low` and `conf_high` of its contrast (`NA` for
#'   joint tests).
#'
#'   Errors: `latents_bad_argument` for a malformed `hypothesis` (a column
#'   not described above, a row naming no parameter or several, unequal
#'   values within a restriction, a parameter without a standard error);
#'   `latents_singular_restriction` when a test's restrictions are linearly
#'   dependent given the covariance (for example two restrictions that say
#'   the same, or probabilities of one indicator that sum to one), judged on
#'   their correlation scale so that rescaling a restriction's weights does
#'   not change the verdict; and the
#'   errors of [parameter_inference()].
#' @references
#' Wald, A. (1943). Tests of statistical hypotheses concerning several
#' parameters when the number of observations is large. *Transactions of the
#' American Mathematical Society*, 54(3), 426-482.
#'
#' Agresti, A. (2013). *Categorical data analysis* (3rd ed.). Wiley.
#' @seealso [parameter_inference()] for the parameters and their names;
#'   [compare_models()] for likelihood-ratio tests of nested fits.
#' @examples
#' fit <- lpa(student_esm, c("happy", "relaxed", "exhausted"),
#'            n_profiles = 2, n_starts = 2, seed = 1)
#' hypothesis <- data.frame(outcome = c("profile_1", "profile_2"),
#'                          term = "happy", parameter = "mean",
#'                          weight = c(1, -1))
#' wald_test(fit, hypothesis)
#' @export
wald_test <- function(x, hypothesis, vcov_type = NULL, level = 0.95, adjust = "BH") {
  known <- inherits(x, "multilpa_known_class")
  if (!known) .latents_require_fit(x, substitute(x))
  .latents_require(
    "`hypothesis` must be a data frame with at least one row" =
      is.data.frame(hypothesis) && nrow(hypothesis) > 0L,
    "`level` must be a single number between 0 and 1" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  adjust <- .latents_match_arg(adjust, .multilpa_p_adjust_methods, "adjust")
  # A known-class fit's parameters are also named by their known class.
  keys <- c(if (known) "known_class", "level", "outcome", "term", "parameter")
  allowed <- c(keys, "weight", "value", "restriction", "test")
  unknown <- setdiff(names(hypothesis), allowed)
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`hypothesis` has the column%s %s; it takes %s."),
      if (length(unknown) > 1L) "s" else "",
      paste(sprintf("`%s`", unknown), collapse = ", "),
      paste(sprintf("`%s`", allowed), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  named_by <- intersect(keys, names(hypothesis))
  if (length(named_by) == 0L) {
    stop(errorCondition(paste(
      "`hypothesis` names each parameter by one or more of the columns",
      "`level`, `outcome`, `term` and `parameter` of parameter_inference(x)."),
      class = "latents_bad_argument", call = NULL))
  }
  inference <- if (known) {
    .latents_known_inference(x, vcov_type = .latents_match_arg(
      vcov_type %||% "observed", c("observed", "robust", "opg"), "vcov_type"),
      covariance = TRUE)
  } else if (is.null(vcov_type)) parameter_inference(x) else
    parameter_inference(x, vcov_type = vcov_type)
  covariance <- attr(inference, "covariance")
  stopifnot("the inference table carries its covariance" =
              is.matrix(covariance) && nrow(covariance) == nrow(inference))
  text <- function(frame) {
    do.call(paste, c(lapply(frame[named_by], \(v) ifelse(is.na(v), "<NA>", as.character(v))),
                     sep = "\r"))
  }
  wanted <- text(hypothesis)
  available <- text(inference)
  matches <- lapply(wanted, \(key) which(available == key))
  count <- lengths(matches)
  if (any(count != 1L)) {
    bad <- which(count != 1L)[[1L]]
    stop(errorCondition(sprintf(paste(
      "Row %d of `hypothesis` names %s of parameter_inference(x); each row",
      "must name exactly one (match on %s)."), bad,
      if (count[[bad]] == 0L) "no parameter" else sprintf("%d parameters", count[[bad]]),
      paste(sprintf("`%s`", named_by), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  index <- unlist(matches)
  if (any(!is.finite(inference$standard_error[index]) |
          inference$standard_error[index] <= 0)) {
    stop(errorCondition(paste(
      "A parameter in `hypothesis` has no standard error (it is fixed, at a",
      "bound or not estimated), so a Wald test cannot use it."),
      class = "latents_bad_argument", call = NULL))
  }
  n <- nrow(hypothesis)
  weight <- if (is.null(hypothesis$weight)) rep(1, n) else hypothesis$weight
  value <- if (is.null(hypothesis$value)) rep(0, n) else hypothesis$value
  restriction <- if (is.null(hypothesis$restriction)) rep(1L, n) else hypothesis$restriction
  test <- if (is.null(hypothesis$test)) rep("test_1", n) else as.character(hypothesis$test)
  .latents_require(
    "`weight` and `value` must be finite numbers" =
      is.numeric(weight) && is.numeric(value) && all(is.finite(weight)) &&
      all(is.finite(value)),
    "`restriction` and `test` must have no missing labels" =
      !anyNA(restriction) && !anyNA(test))
  restriction_key <- paste(test, restriction, sep = "\r")
  constant <- tapply(value, restriction_key, \(v) length(unique(v)) == 1L)
  if (!all(constant)) {
    stop(errorCondition(
      "Every row of one restriction must carry the same `value`, its right-hand side.",
      class = "latents_bad_argument", call = NULL))
  }
  tests <- unique(test)
  quantile <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(tests, function(label) {
    in_test <- test == label
    keys_in <- unique(restriction_key[in_test])
    weights <- t(vapply(keys_in, function(key) {
      row <- numeric(nrow(inference))
      members <- which(restriction_key == key)
      # A parameter named twice in a restriction adds its weights.
      contributions <- tapply(weight[members], index[members], sum)
      row[as.integer(names(contributions))] <- contributions
      row
    }, numeric(nrow(inference))))
    targets <- vapply(keys_in, \(key) value[restriction_key == key][[1L]], numeric(1))
    # Only the parameters the test names enter its covariance.
    used <- colSums(weights != 0) > 0
    weights <- weights[, used, drop = FALSE]
    named <- covariance[used, used, drop = FALSE]
    contrast <- drop(weights %*% inference$estimate[used]) - targets
    middle <- weights %*% named %*% t(weights)
    if (!.latents_full_rank_restrictions(weights, named, middle)) {
      stop(errorCondition(sprintf(paste(
        "The restrictions of test `%s` are linearly dependent given the",
        "covariance of the estimates (or one of them has no variance), so they",
        "cannot be tested jointly; drop the redundant ones."), label),
        class = "latents_singular_restriction", call = NULL))
    }
    statistic <- drop(crossprod(contrast, solve(middle, contrast)))
    single <- length(contrast) == 1L
    error <- if (single) sqrt(middle[1L, 1L]) else NA_real_
    data.frame(test = label, n_restrictions = length(contrast), statistic = statistic,
               df = length(contrast),
               p_value = stats::pchisq(statistic, df = length(contrast), lower.tail = FALSE),
               estimate = if (single) contrast[[1L]] else NA_real_,
               standard_error = error,
               conf_low = if (single) contrast[[1L]] - quantile * error else NA_real_,
               conf_high = if (single) contrast[[1L]] + quantile * error else NA_real_,
               stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  table$p_adjusted <- stats::p.adjust(table$p_value, method = adjust)
  table <- table[c("test", "n_restrictions", "statistic", "df", "p_value", "p_adjusted",
                   "estimate", "standard_error", "conf_low", "conf_high")]
  .latents_table(table, level = level, title = sprintf(
    "Wald tests (%s covariance; p adjusted by %s)",
    attr(inference, "vcov_type") %||% "observed", adjust))
}

#' Are the restrictions of a test linearly independent given the covariance?
#'
#' Scale free: each restriction's variance is compared with the largest it
#' could have, `(sum_j |c_j| se_j)^2`, so a contrast of probabilities that
#' sum to one (whose variance cancels) is caught whatever the weights' scale;
#' the restrictions are then checked on their correlation matrix, so
#' multiplying a restriction by a constant changes nothing.
#' @param weights The restrictions, one row each.
#' @param covariance The covariance of the estimates.
#' @param middle `weights %*% covariance %*% t(weights)`.
#' @return A single logical.
#' @noRd
.latents_full_rank_restrictions <- function(weights, covariance, middle) {
  tolerance <- sqrt(.Machine$double.eps)
  variances <- diag(middle)
  bound <- drop(abs(weights) %*% sqrt(pmax(diag(covariance), 0)))^2
  if (any(!is.finite(variances)) || any(bound <= 0) ||
      any(variances <= tolerance * bound)) {
    return(FALSE)
  }
  scale <- 1 / sqrt(variances)
  correlation <- middle * tcrossprod(scale)
  values <- eigen(correlation, symmetric = TRUE, only.values = TRUE)$values
  min(values) > tolerance * max(values)
}
