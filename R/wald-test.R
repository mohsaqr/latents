# Wald tests of linear hypotheses on the parameters of a fitted model,
# without refitting it: Mplus's MODEL TEST and Latent GOLD's user-defined
# Wald tests (Wald 1943; Agresti 2013, section 1.3).

#' Test linear hypotheses about a fitted model's parameters with Wald tests
#'
#' @description
#' `wald_test()` tests whether linear combinations of a fitted model's
#' parameters equal specified values. It uses the parameter estimates and their
#' covariance matrix from [parameter_inference()], so you can test hypotheses
#' such as equal class means without refitting a restricted model. A single
#' call can run several tests, and each test can evaluate one or more
#' restrictions jointly.
#'
#' @details
#' To specify a hypothesis, build a data frame in which each row identifies one
#' parameter from `parameter_inference(x)` using its key columns (`known_class`
#' for known-class fits, plus `level`, `outcome`, `term`, and `parameter`).
#' Rows with the same `restriction` label (defaulting to `1` for all rows)
#' within a `test` define one linear restriction `sum_j c_j * theta_j = d`. The
#' weights `c_j` come from `weight` (default `1`), and if the same parameter
#' appears more than once in a restriction, its weights are summed. The target
#' `d` comes from `value` (default `0`) and must be equal on every row of a
#' given restriction. Restrictions sharing a `test` label (defaulting to
#' `"test_1"`) are tested jointly; if `restriction` is omitted, the rows of a
#' test form one restriction. To test several parameters jointly, give each row
#' its own `restriction` label. This matches Latent GOLD's
#' `{(c1) p1 + (c2) p2 = (d)}` syntax and Mplus's
#' `MODEL TEST: d = c1 p1 + c2 p2`.
#'
#' Let `R` be the matrix of restriction weights for a test, `r` the vector of
#' target values, `theta` the parameter estimates, and `V` the covariance
#' matrix restricted to the parameters used by that test. The test computes the
#' contrast `R theta - r` and the Wald statistic
#' `W = (R theta - r)' (R V R')^-1 (R theta - r)`. Under the null hypothesis,
#' `W` is referred to a chi-square distribution with degrees of freedom equal
#' to the number of restrictions in the test. The restrictions of one test must
#' be linearly independent given the covariance: two restrictions that say the
#' same, or the probabilities of one indicator that sum to one, cannot be
#' tested jointly. Rescaling the weights of a restriction does not change this.
#'
#' When a test has one restriction, the output also reports the contrast
#' estimate, its standard error (`sqrt(R V R')`), and a normal-based confidence
#' interval at `level`. Tests are evaluated on the scale reported by
#' [parameter_inference()] (probabilities rather than logits for categorical
#' indicators). Because a Wald test is not invariant to nonlinear
#' reparameterizations, changing the scale can change the result. Across the
#' tests in a call, `p_adjusted` applies `stats::p.adjust()` with `adjust`.
#'
#' @param x A profile, class or basic transition fit accepted by
#'   [parameter_inference()], including a fit with membership covariates or a fit
#'   with known classes.
#' @param hypothesis A data frame with at least one row, where each row names
#'   one parameter entering a restriction. It must include one or more of the key
#'   columns `level`, `outcome`, `term`, and `parameter` (plus `known_class` for
#'   a fit with known classes), and may also include `weight`, `value`,
#'   `restriction`, and `test`. Each row's key values must match exactly one
#'   parameter in `parameter_inference(x)` that has a finite, positive standard
#'   error.
#' @param vcov_type The covariance estimator passed to [parameter_inference()].
#'   The default `NULL` uses that function's default (`"observed"`, or `"robust"`
#'   for a weighted fit). For a known-class fit, `NULL` defaults to `"observed"`.
#'   Accepted values are `"observed"`, `"robust"`, or `"opg"`. Changing
#'   `vcov_type` changes the covariance matrix used in the Wald statistic,
#'   standard errors, and confidence intervals.
#' @param level A single number strictly between `0` and `1` giving the
#'   confidence level for the contrast intervals, defaulting to `0.95`. Higher
#'   values widen the confidence intervals reported for single-restriction tests.
#' @param adjust The method for adjusting p-values across all tests in the
#'   call, matched to the methods supported by `stats::p.adjust()` and defaulting
#'   to `"BH"`. Changing `adjust` alters `p_adjusted` without changing `p_value`
#'   or the test statistics.
#' @return
#' A data frame with one row per test, containing:
#'
#' * `test`: The test label.
#' * `n_restrictions`: The number of restrictions in the test.
#' * `statistic`: The Wald chi-square statistic.
#' * `df`: The degrees of freedom, equal to `n_restrictions`.
#' * `p_value`: The upper-tail chi-square p-value for `statistic`.
#' * `p_adjusted`: The p-value adjusted across tests using `adjust`.
#' * `estimate`: The contrast `R theta - r` for a single-restriction test, or
#'   `NA` for a joint test.
#' * `standard_error`: The standard error of the contrast for a
#'   single-restriction test, or `NA` for a joint test.
#' * `conf_low`: The lower confidence bound for a single-restriction test, or
#'   `NA` for a joint test.
#' * `conf_high`: The upper confidence bound for a single-restriction test, or
#'   `NA` for a joint test.
#' @references
#' Wald, A. (1943). Tests of statistical hypotheses concerning several
#' parameters when the number of observations is large. _Transactions of the
#' American Mathematical Society_, 54(3), 426-482.
#'
#' Agresti, A. (2013). _Categorical data analysis_ (3rd ed.). Wiley.
#' @seealso
#' [parameter_inference()] for the parameters and their names;
#' [compare_models()] for likelihood-ratio tests of nested fits.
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
