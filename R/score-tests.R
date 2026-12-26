# Score (Lagrange multiplier) tests and expected parameter changes for the
# local dependencies a fitted profile or class model leaves out: Latent
# GOLD's ScoreTest output (Oberski, van Kollenburg and Vermunt 2013) and
# Mplus's MODINDICES for WITH statements within classes (Sorbom 1989).
#
# For an omitted parameter set `s` the extended model is evaluated at the
# restricted estimates with `s` at zero. With `H` its observed information
# (minus the Hessian of the log likelihood), split into the free block 1 and
# the omitted block 2, and `g2` the gradient of the omitted parameters,
# `Sigma22 = (H22 - H21 H11^-1 H12)^-1`, the score statistic is
# `g2' Sigma22 g2` (chi-square with |s| degrees of freedom) and the expected
# parameter change `EPC = Sigma22 g2`. The gradient is the complex-step
# derivative of the extended log likelihood, written here independently of
# the estimation engine, and the Hessian its central differences.

#' Score tests and expected parameter changes for omitted local dependencies
#'
#' @description
#' `score_tests()` tests whether a fitted latent profile or latent class model
#' would fit better if omitted local dependencies were freed. It evaluates
#' every pair of indicators across each class, as well as shared and
#' class-varying scopes, without refitting those extended models. Each row
#' reports a score test as the estimated drop in `-2 log L` and its expected
#' parameter change (EPC), which approximates the value the freed parameter
#' would take. It is computed in one step from the fitted model, so it can be
#' far off when the omitted effect is strong.
#'
#' @details
#' Local dependence means that two indicators still relate to one another after
#' conditioning on the latent class. For example, in a reading test, two items
#' from the same passage may share extra covariance beyond the reader's latent
#' profile.
#'
#' For two continuous indicators, the omitted parameter is their within-class
#' partial association, which is the off-diagonal entry of their within-class
#' precision (inverse covariance) matrix. This matches `y1 WITH y2` in a class
#' in Mplus and `y1 <-> y2 | Class` in Latent GOLD. The EPC is the within-class
#' covariance implied by that parameter, matching Mplus's EPC. A `"shared"`
#' continuous row frees one covariance common to every class.
#'
#' For two categorical indicators, the test targets the within-class log-linear
#' association. The joint probability `P(a = s, b = t | k)` is proportional to
#' `P(a = s | k) * P(b = t | k) * exp(d_st)`, with `d_st = 0` for the first
#' category of either indicator. For two binary items, this is one log odds
#' ratio, and Latent GOLD's `a <-> b` effect-coded parameter equals one quarter
#' of it.
#'
#' In the `class` column, `"profile_k"` denotes a dependence in class `k` alone
#' (matching Mplus's modification index for `WITH` in a class). `"shared"`
#' denotes one dependence common to all classes (matching Latent GOLD's
#' `a <-> b`). `"varying"` denotes a separate dependence in every class, tested
#' jointly (matching Latent GOLD's `a <-> b | Class`). A one-class model
#' produces only `"profile_1"` rows because shared and varying restrictions
#' coincide when there is one class.
#'
#' ## Testing and screening
#'
#' The score statistic is referred to a chi-square distribution with `df`
#' degrees of freedom. For categorical pairs, `df` is `(C_a - 1) * (C_b - 1)`,
#' and for a covariance it is `1`, multiplied by the number of classes for
#' `"varying"`. The column `p_adjusted` applies `adjust` across all rows. For a
#' one-parameter set, `epc_z` gives the EPC divided by its standard error under
#' the extended model, signed by the direction of the EPC scale so positive
#' values indicate positive dependence.
#'
#' When `x` includes `profile_covariates`, the rows instead test direct effects
#' of each covariate on each indicator, constrained to be equal across classes
#' (differential item functioning; Masyn, 2017). For continuous indicators this
#' is a mean shift per unit of the covariate; for categorical indicators it is
#' a shift in each baseline-category logit (`df` equals categories minus one).
#' This matches `direct_effects = "indicator ~ covariate"`. The fit must
#' satisfy the conditions for `x` except for membership covariates.
#'
#' When `covariates` is supplied, the rows test omitted direct effects of the
#' named covariates on every indicator, whether or not those covariates are
#' already in the model. Scopes are `"profile_k"` (Mplus modification index for
#' `y ON x` in a class), `"shared"` (uniform differential item functioning;
#' Latent GOLD `y <- x`), and `"varying"` (non-uniform differential item
#' functioning; Latent GOLD `y <- x | Class`). For a continuous indicator,
#' `"profile_k"` enters over that class's variance (reproducing Mplus), whereas
#' `"shared"` and `"varying"` use the slope itself (matching Latent GOLD); the
#' EPC is always the slope. The statistics of these scopes therefore differ in
#' the second order when the effect is large. For a categorical indicator the
#' effect is the shift in each baseline-category logit per unit of the
#' covariate. Eligible fits are [lpa()] or [lca()] models meeting the `x`
#' conditions (with or without `profile_covariates`), or [lta()] latent
#' transition models with first-order transitions (constant or
#' `transitions = "occasion"`, with or without `initial_covariates` and
#' `transition_covariates`), equal measurement across occasions, diagonal
#' covariances, one group class, and complete observation at every occasion,
#' where covariates may vary across occasions and `"profile_k"` denotes state
#' `k`.
#'
#' ## Information and derivatives
#'
#' The derivatives are evaluated at the fitted estimates. With `covariates`,
#' they are evaluated at the maximum of the fitted model's likelihood, which
#' Newton steps reach from the fitted estimates (EM stops about `1e-5` short of
#' it, and a score is of first order in that distance). The tests use the
#' observed information (minus the Hessian) from central differences of the
#' complex-step gradient. Each coordinate is probed on its own scale, such as a
#' mean on its indicator's standard deviation or an omitted covariance on the
#' fitted variances.
#'
#' Because the statistic uses observed information, its value depends on how
#' the omitted parameter is parameterized when dependence is strong. Treat a
#' large score statistic as a guide to which dependence to free and refit,
#' rather than as an estimate of the likelihood-ratio statistic.
#'
#' @param x A fitted model object passed to the test. By default, it must be a
#'   single-level model from [lpa()] with diagonal covariance (`"EEI"` or
#'   `"VVI"`) and all continuous indicators, or from [lca()] with all categorical
#'   indicators. The fit must be converged and free of missing values, membership
#'   covariates, direct effects, local dependencies, constraints, fixed
#'   parameters, boundary parameters, sampling weights, survey design elements
#'   (`strata`, `fpc`), priors other than `bayes_constants(0, 0, 0)` (which
#'   corresponds to maximum likelihood), and noise components. When `covariates`
#'   is supplied, the fit may also include membership covariates or be a latent
#'   transition model from [lta()] under the conditions in Details.
#' @param adjust The method used to adjust p-values for multiple testing across
#'   all rows. It accepts any method supported by `stats::p.adjust()` and
#'   defaults to `"BH"`. Changing it alters the multiple-testing correction
#'   applied to `p_adjusted`.
#' @param alpha The significance threshold on adjusted p-values used to flag
#'   direct effects when screening a fit with `profile_covariates` or testing
#'   `covariates`. It defaults to `0.05` and must be a single finite number
#'   between `0` and `1`. Changing it changes which rows receive `flagged = TRUE`
#'   and, when `refit = TRUE`, which direct effects are freed in the refit.
#' @param refit Controls whether a `profile_covariates` screen refits the model
#'   with the flagged direct effects freed and returns the model comparison
#'   instead of the screening table. It defaults to `FALSE` and must be `TRUE` or
#'   `FALSE`. It cannot be combined with `covariates`, and it cannot be used when
#'   the fit has no `profile_covariates` screen or when no effect is flagged. The
#'   refit works for categorical indicators only, because direct effects on
#'   continuous indicators are not fitted together with `profile_covariates`.
#' @param covariates Specifies covariates whose omitted direct effects on the
#'   indicators are tested. You can supply column names from the data used to fit
#'   `x`, or a numeric data frame or named matrix with one row per row of that
#'   data in the same order, with no missing values and no constant column. The
#'   default `NULL` returns the standard local-dependence or `profile_covariates`
#'   tables described in Value.
#' @return
#' A data frame with one row per indicator pair and scope (`"profile_1"`, ...,
#' `"shared"`, `"varying"`, or only `"profile_1"` for a one-class model):
#'
#' * `class`: Scope label for the tested dependence.
#' * `indicator_1`: Name of the first indicator in the pair.
#' * `indicator_2`: Name of the second indicator in the pair.
#' * `parameter`: Parameter type, `"covariance"` or `"association"`.
#' * `df`: Degrees of freedom for the score test.
#' * `statistic`: Score test statistic, or `NA`, with a warning, when the freed
#'   dependence is not identified at the fitted estimates (as for a dependence
#'   in every class of a pair with many categories).
#' * `p_value`: Upper-tail chi-square p-value for `statistic`.
#' * `p_adjusted`: Multiplicity-adjusted p-value computed with `adjust`.
#' * `epc`: Expected parameter change for a one-parameter set, or `NA` when
#'   `df > 1` or unidentified.
#' * `epc_z`: Standardized EPC (`epc` divided by its standard error) for a
#'   one-parameter set, or `NA` when `df > 1` or unidentified.
#'
#' For a fit with `profile_covariates` and `refit = FALSE`, the table has one
#' row per covariate and indicator:
#'
#' * `covariate`: Covariate name.
#' * `indicator`: Indicator name.
#' * `df`: Degrees of freedom (categories minus one for categorical
#'   indicators).
#' * `statistic`: Score test statistic.
#' * `p_value`: Upper-tail chi-square p-value.
#' * `p_adjusted`: Multiplicity-adjusted p-value computed with `adjust`.
#' * `epc`: Expected direct effect in the units of
#'   `get_results(fit, "direct_effects")`, or `NA` when `df > 1`.
#' * `flagged`: Logical indicator of whether `p_adjusted < alpha`.
#'
#' With `profile_covariates` and `refit = TRUE`, the returned table compares
#' the screened and refitted models, with one row per quantity:
#'
#' * `quantity`: `"log_likelihood"`, `"n_parameters"`, `"bic"`, or
#'   `"<term> -> <class>"` for each membership coefficient.
#' * `screened`: Value from the initial model.
#' * `refitted`: Value after freeing the flagged direct effects.
#' * `change`: Difference between the refitted and screened values.
#'
#' With `covariates` supplied, the table has one row per covariate, indicator,
#' and scope (`"profile_1"`, ..., `"shared"`, `"varying"`):
#'
#' * `class`: Scope label (`"profile_k"` denotes state `k` for [lta()]).
#' * `covariate`: Covariate name.
#' * `indicator`: Indicator name.
#' * `df`: Degrees of freedom (categories minus one for categorical indicators,
#'   multiplied by the number of classes for `"varying"`).
#' * `statistic`: Score test statistic.
#' * `p_value`: Upper-tail chi-square p-value.
#' * `p_adjusted`: Multiplicity-adjusted p-value computed with `adjust`.
#' * `epc`: Expected direct effect, or `NA` when `df > 1`.
#' * `epc_z`: Standardized EPC, or `NA` when `df > 1`.
#' * `flagged`: Logical indicator of whether `p_adjusted < alpha`.
#' @references
#' Oberski, D. L., van Kollenburg, G. H., & Vermunt, J. K. (2013). A Monte
#' Carlo evaluation of three methods to detect local dependence in binary data
#' latent class models. _Advances in Data Analysis and Classification_, 7(3),
#' 267-279.
#'
#' Masyn, K. E. (2017). Measurement invariance and differential item
#' functioning in latent class analysis with stepwise multiple indicator
#' multiple cause modeling. _Structural Equation Modeling_, 24(2), 180-197.
#'
#' Sorbom, D. (1989). Model modification. _Psychometrika_, 54(3), 371-384.
#'
#' Rao, C. R. (1948). Large sample tests of statistical hypotheses concerning
#' several parameters with applications to problems of estimation.
#' _Mathematical Proceedings of the Cambridge Philosophical Society_, 44(1),
#' 50-57.
#' @seealso
#' [get_residuals()] for bivariate residuals, [get_moment_residuals()] for
#' residual covariances; `local_dependence` in [lca()] and [lpa()] to free a
#' dependence the tests point to.
#' @examples
#' # Three scores that depend on each other only through the profile.
#' set.seed(1)
#' profile <- stats::rbinom(300, 1, 0.5)
#' scores <- data.frame(y1 = stats::rnorm(300, 2 * profile),
#'                      y2 = stats::rnorm(300, 2 * profile),
#'                      y3 = stats::rnorm(300, 2 * profile))
#' fit <- lpa(scores, c("y1", "y2", "y3"), n_profiles = 2, model = "VVI",
#'            n_starts = 2, seed = 1)
#' score_tests(fit)
#'
#' # Does a covariate shift a score beyond what the profile explains?
#' scores <- transform(scores, g = stats::rbinom(300, 1, 0.5))
#' scores <- transform(scores, y2 = y2 + 0.6 * g)
#' shifted <- lpa(scores, c("y1", "y2", "y3"), n_profiles = 2, model = "VVI",
#'                n_starts = 2, seed = 1)
#' score_tests(shifted, covariates = "g")
#' @export
score_tests <- function(x, adjust = "BH", alpha = 0.05, refit = FALSE, covariates = NULL) {
  adjust <- .latents_match_arg(adjust, .multilpa_p_adjust_methods, "adjust")
  if (!(is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) && alpha > 0 && alpha < 1) ||
      !(isTRUE(refit) || isFALSE(refit))) {
    stop(errorCondition(
      "`alpha` must be a single number between 0 and 1, and `refit` `TRUE` or `FALSE`.",
      class = "latents_bad_argument", call = NULL))
  }
  # Named covariates: their omitted direct effects on the indicators, in one
  # class, shared and class-varying (R/score-covariates.R).
  if (!is.null(covariates)) {
    if (refit) {
      stop(errorCondition(paste(
        "`refit = TRUE` refits the screen of a fit with `profile_covariates` and is",
        "not combined with `covariates`."), class = "latents_bad_argument", call = NULL))
    }
    return(.latents_covariate_scores(x, covariates, adjust, alpha))
  }
  # A fit with membership covariates is screened for their direct effects on
  # the indicators (R/dif-screen.R).
  if (inherits(x, "multilpa_covariates")) {
    return(.latents_dif_screen(x, adjust, alpha, refit, env = parent.frame()))
  }
  if (refit) {
    stop(errorCondition(paste(
      "`refit = TRUE` refits with the flagged direct effects of a fit with",
      "`profile_covariates`; this fit has none."),
      class = "latents_bad_argument", call = NULL))
  }
  model <- .latents_score_model(x)
  theta <- model$theta
  p <- length(theta)
  # The free parameters' information, once: minus the Hessian, from central
  # differences of the complex-step gradient.
  # Each coordinate is probed on its own scale (a mean on its indicator's
  # standard deviation), so a small variance does not put the probe outside
  # the positive definite region.
  steps <- ifelse(is.na(model$scale), 1e-4 * pmax(1, abs(theta)), 1e-4 * model$scale)
  restricted <- function(t) model$log_likelihood(t, NULL)
  information <- -.latents_gradient_jacobian(restricted, theta, seq_len(p), steps)
  information <- (information + t(information)) / 2
  if (inherits(tryCatch(chol(information), error = identity), "error")) {
    stop(errorCondition(paste(
      "The observed information of the fitted parameters is not positive",
      "definite, so the score tests cannot be computed."),
      class = "latents_singular_information", call = NULL))
  }
  inverse <- chol2inv(chol(information))
  rows <- lapply(model$sets, function(set) {
    size <- set$size
    extended <- function(v) {
      model$log_likelihood(v[seq_len(p)], list(set = set, value = v[p + seq_len(size)]))
    }
    at <- c(theta, numeric(size))
    omitted <- p + seq_len(size)
    gradient <- .latents_complex_gradient(extended, at)[omitted]
    # Columns of the extended Hessian for the omitted parameters: their
    # cross derivatives with the free ones, and their own block.
    columns <- -.latents_gradient_jacobian(extended, at, omitted,
                                           c(steps, rep(1e-4, size)))
    cross <- columns[seq_len(p), , drop = FALSE]
    own <- columns[omitted, , drop = FALSE]
    own <- (own + t(own)) / 2
    schur <- own - crossprod(cross, inverse %*% cross)
    schur <- (schur + t(schur)) / 2
    # A set whose information, given the free parameters, is not positive
    # definite is not identified at the restricted estimates (a dependence in
    # every class of a pair with many categories can be): no statistic.
    curvature <- eigen(schur, symmetric = TRUE, only.values = TRUE)$values
    identified <- min(curvature) > sqrt(.Machine$double.eps) * max(abs(curvature))
    sigma <- if (identified) chol2inv(chol(schur)) else NULL
    if (is.null(sigma)) {
      statistic <- NA_real_
      epc <- NA_real_
      epc_z <- NA_real_
    } else {
      statistic <- drop(crossprod(gradient, sigma %*% gradient))
      change <- drop(sigma %*% gradient)
      epc <- if (size == 1L) change * model$epc_scale(set) else NA_real_
      epc_z <- if (size == 1L) sign(model$epc_scale(set)) * change / sqrt(sigma[1L, 1L]) else NA_real_
    }
    data.frame(class = set$label, indicator_1 = set$items[[1L]],
               indicator_2 = set$items[[2L]], parameter = model$parameter,
               df = size, statistic = statistic,
               p_value = stats::pchisq(statistic, df = size, lower.tail = FALSE),
               epc = epc, epc_z = epc_z, stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows)
  unidentified <- is.na(table$statistic)
  if (any(unidentified)) {
    warning(warningCondition(sprintf(paste(
      "The freed dependence is not identified at the fitted estimates for %d",
      "row%s (%s); their statistic is NA."), sum(unidentified),
      if (sum(unidentified) == 1L) "" else "s",
      toString(sprintf("%s %s-%s", table$class[unidentified],
                       table$indicator_1[unidentified], table$indicator_2[unidentified]))),
      class = "latents_unidentified_dependence", call = NULL))
  }
  table$p_adjusted <- stats::p.adjust(table$p_value, method = adjust)
  table <- table[c("class", "indicator_1", "indicator_2", "parameter", "df",
                   "statistic", "p_value", "p_adjusted", "epc", "epc_z")]
  .latents_table(table, title = sprintf(
    "Score tests for omitted local dependencies (p adjusted by %s)", adjust))
}

#' The gradient of a real-analytic function by the complex step
#'
#' `Im(f(x + i h e_j)) / h` has no subtractive cancellation, so a step of
#' `1e-20` gives the derivative to the precision of `f` itself (Squire and
#' Trapp 1998). `f` must be written with operations that extend to complex
#' arguments.
#' @param f A function of one numeric vector returning one number.
#' @param at The point.
#' @return The gradient, a numeric vector.
#' @noRd
.latents_complex_gradient <- function(f, at) {
  step <- 1e-20
  vapply(seq_along(at), function(j) {
    point <- complex(real = at, imaginary = 0)
    point[j] <- complex(real = at[j], imaginary = step)
    Im(f(point)) / step
  }, numeric(1))
}

#' Selected columns of a Hessian, by central differences of the gradient
#' @param f A function of one numeric vector.
#' @param at The point.
#' @param columns The coordinates to differentiate the gradient along.
#' @param steps The step of each coordinate of `at`.
#' @return A `length(at)` by `length(columns)` matrix.
#' @noRd
.latents_gradient_jacobian <- function(f, at, columns, steps = 1e-4 * pmax(1, abs(at))) {
  stopifnot("one positive step per coordinate" =
              length(steps) == length(at) && all(steps > 0))
  matrix(vapply(columns, function(j) {
    up <- at
    up[j] <- up[j] + steps[j]
    down <- at
    down[j] <- down[j] - steps[j]
    (.latents_complex_gradient(f, up) - .latents_complex_gradient(f, down)) /
      (2 * steps[j])
  }, numeric(length(at))), nrow = length(at))
}

#' The extended log likelihood of a fit, and the sets of omitted parameters
#'
#' @param x The fit.
#' @return A list: `theta` (the free parameters at their estimates, in an
#'   unconstrained chart), `log_likelihood(theta, omitted)` with `omitted`
#'   `NULL` or `list(set =, value =)`, `sets` (each with `label`, `classes`,
#'   `items`, `size`) and `parameter`.
#' @noRd
.latents_score_model <- function(x) {
  verb <- "score_tests"
  if (!inherits(x, .latents_model_classes) && !inherits(x, "multilpa_known_class")) {
    stop(errorCondition(sprintf(
      "%s() takes a fitted profile or class model, but `x` is %s.", verb,
      .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  refuse <- function(reason) {
    stop(errorCondition(sprintf("%s() is not available for this fit: %s", verb, reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  if (!inherits(x, "multilpa") ||
      inherits(x, c("multilpa_covariates", "multilpa_transitions", "multilpa_lta",
                    "multilpa_additive", "multilpa_cross_level"))) {
    refuse("it takes a profile or class model from lpa() or lca() without covariates.")
  }
  if (x$n_group_classes > 1L || !(isTRUE(x$single_level) ||
      identical(as.integer(x$n_groups), as.integer(x$n_observations)))) {
    refuse("it takes a single-level model.")
  }
  if (.latents_is_weighted(x)) refuse("sampling weights are not supported.")
  if (.latents_has_design(x)) {
    refuse(paste("`strata` and `fpc` define a design-based variance, and the score",
                 "statistic's chi-square reference is model-based."))
  }
  if (isTRUE(x$noise)) refuse("a noise component is not supported.")
  if (.latents_posterior_mode(x$prior)) {
    refuse("a fit with `prior` is not at a maximum of the likelihood.")
  }
  if (!is.null(x$local_dependence) || !is.null(x$covariance_pattern)) {
    refuse("the model already frees local dependencies.")
  }
  if (length(.latents_fit_direct_argument(x$extra_data)) > 0L ||
      length(x$fixed %||% character()) > 0L || .latents_has_constraints(x)) {
    refuse("direct effects, fixed parameters and constraints are not supported.")
  }
  if (!isTRUE(x$converged)) refuse("the fit did not converge.")
  # The free parameters are charted without bounds; a parameter on its bound
  # (a variance at `min_variance`, a probability at its floor) has no score
  # in that chart, and the chi-square reference does not hold there.
  if (.latents_boundary_active(x)) {
    refuse("a parameter is on its bound (a variance or a response probability at its floor).")
  }
  continuous <- .multilpa_continuous_names(x)
  categorical <- x$categorical %||% character()
  others <- setdiff(x$vars, c(continuous, categorical))
  if (length(others) > 0L || (length(continuous) > 0L && length(categorical) > 0L)) {
    refuse("every indicator must be continuous, or every indicator categorical.")
  }
  if (length(x$vars) < 2L) refuse("it needs two or more indicators.")
  shares <- drop(x$profile_probabilities)
  n_classes <- x$n_profiles
  logits <- log(shares[-n_classes] / shares[n_classes])
  sets <- .latents_score_sets(x$vars, n_classes)
  if (length(continuous) > 0L) {
    structure <- x$covariance_structure %||% ""
    if (!structure %in% c("EEI", "VVI")) {
      refuse("a profile model needs the diagonal structure \"EEI\" or \"VVI\".")
    }
    y <- x$indicator_data[, continuous, drop = FALSE]
    if (anyNA(y)) refuse("missing indicator values are not supported.")
    return(.latents_score_gaussian(y, logits, x$means[, continuous, drop = FALSE],
                                   x$variances[, continuous, drop = FALSE],
                                   equal = identical(structure, "EEI"), sets = sets))
  }
  codes <- x$categorical_data[, x$vars, drop = FALSE]
  if (anyNA(codes)) refuse("missing indicator values are not supported.")
  .latents_score_categorical(codes, logits, x$response_probabilities[x$vars], sets)
}

#' The omitted parameter sets of each pair of indicators
#'
#' A dependence in one class (`"profile_k"`), one dependence shared by every
#' class (`"shared"`), and a separate dependence in every class, tested
#' jointly (`"varying"`). A one-class model has only `"profile_1"`: its
#' shared and varying dependences are the same restriction.
#' @param vars Indicator names.
#' @param n_classes Number of classes.
#' @return A list of sets with `label`, `classes`, `varying`, `items` (two
#'   names) and `index` (their positions); `size` is filled in by the family.
#' @noRd
.latents_score_sets <- function(vars, n_classes) {
  pairs <- utils::combn(seq_along(vars), 2L, simplify = FALSE)
  scopes <- c(lapply(seq_len(n_classes), function(k) {
    list(label = sprintf("profile_%d", k), classes = k, varying = FALSE)
  }), if (n_classes > 1L) list(
    list(label = "shared", classes = seq_len(n_classes), varying = FALSE),
    list(label = "varying", classes = seq_len(n_classes), varying = TRUE)))
  unlist(lapply(pairs, function(pair) lapply(scopes, function(scope) {
    c(scope, list(items = vars[pair], index = pair))
  })), recursive = FALSE)
}

#' The extended likelihood of a diagonal Gaussian profile model
#'
#' The free parameters are the class logits (last class the reference), the
#' means, and the log variances (one per class and indicator, or one per
#' indicator when they are equal across classes). A set of one class, and
#' each class of a `"varying"` set, adds the off-diagonal element `w` of the
#' pair's within-class precision (inverse covariance) matrix: the class
#' covariance is `-w * variance_a * variance_b`, the precision element to
#' the order the score test uses, the parameterization of Mplus and Latent
#' GOLD. A `"shared"` set adds one covariance common to its classes.
#'
#' Each omitted parameter enters unit free, divided by a constant from the
#' fitted variances: `w sqrt(variance_a variance_b)` for a precision element
#' in class `k` (at class `k`'s fitted variances) and the covariance over the
#' smallest fitted `sqrt(variance_a variance_b)` for a shared one. A linear
#' change of scale leaves the score statistic unchanged and the EPC is
#' returned in covariance units, but the probes of the derivatives then stay
#' inside the positive definite region whatever the indicators' units.
#' `scale` gives each free coordinate's natural step: the standard
#' deviation for a mean, `NA` (the default step) for the others.
#' @noRd
.latents_score_gaussian <- function(y, logits, means, variances, equal, sets) {
  n_classes <- nrow(means)
  n_vars <- ncol(means)
  # The units of the omitted parameters, from the fitted variances.
  precision_unit <- function(set, k) 1 / sqrt(prod(variances[k, set$index]))
  shared_unit <- function(set) {
    min(sqrt(variances[set$classes, set$index[[1L]]] * variances[set$classes, set$index[[2L]]]))
  }
  log_variances <- if (equal) log(variances[1L, ]) else log(as.vector(t(variances)))
  theta <- c(logits, as.vector(t(means)), log_variances)
  unpack <- function(t) {
    at <- n_classes - 1L
    logit <- c(t[seq_len(at)], 0)
    mean <- matrix(t[at + seq_len(n_classes * n_vars)], n_classes, n_vars, byrow = TRUE)
    at <- at + n_classes * n_vars
    variance <- if (equal) matrix(exp(t[at + seq_len(n_vars)]), n_classes, n_vars, byrow = TRUE) else
      matrix(exp(t[at + seq_len(n_classes * n_vars)]), n_classes, n_vars, byrow = TRUE)
    list(log_share = logit - .latents_log_sum(logit), mean = mean, variance = variance)
  }
  log_likelihood <- function(t, omitted) {
    parts <- unpack(t)
    columns <- vapply(seq_len(n_classes), function(k) {
      residual <- sweep(y, 2L, parts$mean[k, ], "-")
      variance <- parts$variance[k, ]
      terms <- -0.5 * (log(2 * pi * matrix(variance, nrow(y), n_vars, byrow = TRUE)) +
                         sweep(residual^2, 2L, variance, "/"))
      density <- rowSums(terms)
      if (!is.null(omitted) && k %in% omitted$set$classes) {
        j <- omitted$set$index[[1L]]
        l <- omitted$set$index[[2L]]
        covariance <- if (identical(omitted$set$label, "shared")) {
          omitted$value * shared_unit(omitted$set)
        } else {
          -omitted$value[[if (omitted$set$varying) k else 1L]] * precision_unit(omitted$set, k) *
            variance[j] * variance[l]
        }
        determinant <- variance[j] * variance[l] - covariance^2
        quadratic <- (variance[l] * residual[, j]^2 - 2 * covariance * residual[, j] *
                        residual[, l] + variance[j] * residual[, l]^2) / determinant
        # Replace the pair's two univariate terms by their bivariate density.
        density <- density - terms[, j] - terms[, l] -
          log(2 * pi) - 0.5 * log(determinant) - 0.5 * quadratic
      }
      parts$log_share[k] + density
    }, vector(mode(t), nrow(y)))
    sum(.latents_row_log_sum(columns))
  }
  sets <- lapply(sets, function(set) {
    c(set, list(size = if (set$varying) length(set$classes) else 1L))
  })
  # The EPC of a one-parameter set is reported as the class covariance it
  # implies (Mplus's EPC), its z value in the same direction.
  epc_scale <- function(set) {
    if (identical(set$label, "shared")) return(shared_unit(set))
    -prod(variances[set$classes, set$index]) * precision_unit(set, set$classes)
  }
  scale <- c(rep(NA_real_, n_classes - 1L), sqrt(as.vector(t(variances))),
             rep(NA_real_, length(log_variances)))
  list(theta = theta, log_likelihood = log_likelihood, sets = sets,
       parameter = "covariance", epc_scale = epc_scale, scale = scale)
}

#' The extended likelihood of a latent class model for categorical items
#'
#' The free parameters are the class logits and, per class and item, the
#' log odds of each category against the first. An omitted set adds the
#' log-linear association of its pair, `(C_a - 1)(C_b - 1)` parameters shared
#' by its classes, normalized within each class over the pair's table.
#' @noRd
.latents_score_categorical <- function(codes, logits, probabilities, sets) {
  n_classes <- length(logits) + 1L
  n_categories <- vapply(probabilities, ncol, integer(1))
  item_logits <- lapply(probabilities, function(p) {
    log(p[, -1L, drop = FALSE] / p[, 1L])
  })
  theta <- c(logits, unlist(lapply(item_logits, \(l) as.vector(t(l)))))
  sizes <- vapply(item_logits, length, integer(1))
  unpack <- function(t) {
    logit <- c(t[seq_len(n_classes - 1L)], 0)
    ends <- cumsum(c(n_classes - 1L, sizes))
    log_probability <- lapply(seq_along(sizes), function(j) {
      block <- matrix(t[(ends[j] + 1L):ends[j + 1L]], n_classes, n_categories[j] - 1L,
                      byrow = TRUE)
      full <- cbind(0, block)
      full - .latents_row_log_sum(full)
    })
    list(log_share = logit - .latents_log_sum(logit), log_probability = log_probability)
  }
  rows <- nrow(codes)
  log_likelihood <- function(t, omitted) {
    parts <- unpack(t)
    columns <- vapply(seq_len(n_classes), function(k) {
      terms <- vapply(seq_along(parts$log_probability), function(j) {
        parts$log_probability[[j]][k, codes[, j]]
      }, vector(mode(t), rows))
      density <- rowSums(terms)
      if (!is.null(omitted) && k %in% omitted$set$classes) {
        a <- omitted$set$index[[1L]]
        b <- omitted$set$index[[2L]]
        association <- matrix(0, n_categories[a], n_categories[b])
        block <- (n_categories[a] - 1L) * (n_categories[b] - 1L)
        association[-1L, -1L] <- if (omitted$set$varying)
          omitted$value[(k - 1L) * block + seq_len(block)] else omitted$value
        joint <- outer(parts$log_probability[[a]][k, ], parts$log_probability[[b]][k, ], "+") +
          association
        density <- density + association[cbind(codes[, a], codes[, b])] -
          .latents_log_sum(as.vector(joint))
      }
      parts$log_share[k] + density
    }, vector(mode(t), rows))
    sum(.latents_row_log_sum(columns))
  }
  sets <- lapply(sets, function(set) {
    block <- (n_categories[[set$index[[1L]]]] - 1L) * (n_categories[[set$index[[2L]]]] - 1L)
    c(set, list(size = block * if (set$varying) length(set$classes) else 1L))
  })
  list(theta = theta, log_likelihood = log_likelihood, sets = sets,
       parameter = "association", epc_scale = function(set) 1,
       scale = rep(NA_real_, length(theta)))
}

#' Log of a sum of exponentials of a vector, real or complex
#'
#' The shift is the largest real part, so a complex-step argument keeps its
#' imaginary part through the sum.
#' @param v A numeric or complex vector.
#' @return A single number of the same mode.
#' @noRd
.latents_log_sum <- function(v) {
  top <- max(Re(v))
  top + log(sum(exp(v - top)))
}

#' Row-wise log of a sum of exponentials, real or complex
#' @param m A numeric or complex matrix.
#' @return A vector of the same mode, one value per row.
#' @noRd
.latents_row_log_sum <- function(m) {
  top <- apply(Re(m), 1L, max)
  top + log(rowSums(exp(m - top)))
}
