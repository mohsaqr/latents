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
#' `score_tests()` asks, for every pair of indicators and every class, how
#' much the fit of a profile or class model would improve if the two
#' indicators were allowed to depend on each other within that class (and
#' within all classes at once), without fitting any of those models. Each row
#' is a score test, the estimated drop in `-2 log L` from freeing that
#' dependence, with its expected parameter change (EPC), the value the freed
#' parameter is expected to take.
#'
#' @details
#' For two continuous indicators the omitted parameter is their partial
#' association within the class, the off-diagonal element of the pair's
#' within-class precision (inverse covariance) matrix, as Mplus
#' (`y1 WITH y2` in a class) and Latent GOLD (`y1 <-> y2 | Class`)
#' parameterize it, and the EPC is the within-class covariance it implies
#' (Mplus's EPC); a `"shared"` continuous row frees one covariance common to
#' every class. For two categorical
#' indicators, the log-linear association of the pair within the class,
#' `P(a = s, b = t | k)` proportional to `P(a = s | k) P(b = t | k) exp(d_st)`
#' with `d_st = 0` for the first category of either (one log odds ratio for
#' two binary items; Latent GOLD's `a <-> b`, whose effect-coded parameter
#' is a quarter of it). `class` is `"profile_k"` for a dependence in class
#' `k` alone (Mplus's modification index for `WITH` in a class),
#' `"shared"` for one dependence common to every class (Latent GOLD's
#' `a <-> b`), and `"varying"` for a separate dependence in every class,
#' tested jointly (Latent GOLD's `a <-> b | Class`). A one-class model
#' has `"profile_1"` rows only: with one class the shared and the varying
#' dependence are that same restriction.
#'
#' The score statistic is referred to the chi-square distribution with `df`
#' degrees of freedom (`(C_a - 1)(C_b - 1)` for categorical items and 1 for
#' a covariance, times the number of classes for `"varying"`); `p_adjusted`
#' corrects across all rows with `adjust`. The EPC
#' and its standardized form (the EPC divided by its standard error under
#' the extended model, a z value) are reported for a one-parameter set. The
#' derivatives are the observed information at the restricted estimates,
#' computed by central differences of the complex-step gradient, each
#' coordinate probed on its own scale (a mean on its standard deviation, an
#' omitted covariance on the fitted variances). With the
#' observed information the statistic depends on how the omitted parameter
#' enters (a covariance gives another value than the precision element when
#' the dependence is strong); a large score marks a dependence to free and
#' refit, not an estimate of the likelihood-ratio statistic.
#'
#' For a fit with `profile_covariates` the rows are instead the direct
#' effects of every covariate on every indicator, the same in every class
#' (differential item functioning; Masyn 2017): the shift of a continuous
#' indicator's mean, or of each baseline-category logit of a categorical one
#' (`df` is its categories minus one), per unit of the covariate, as
#' `direct_effects = "indicator ~ covariate"` would estimate it. Such a fit
#' meets the conditions of `x` below other than the membership covariates.
#'
#' With `covariates` the rows are the omitted direct effects of the named
#' covariates on every indicator, whether or not the covariates are in the
#' model: the effect in one class alone (`"profile_k"`; Mplus's modification
#' index of `y ON x` in a class), one effect common to every class
#' (`"shared"`, uniform differential item functioning; Latent GOLD's
#' `y <- x`) and a separate effect in every class, tested jointly
#' (`"varying"`, non-uniform differential item functioning; Latent GOLD's
#' `y <- x | Class`). The effect is the shift of a continuous indicator's
#' mean, or of each baseline-category logit of a categorical one, per unit of
#' the covariate. Each scope follows the program that reports it: for a
#' continuous indicator the effect in one class alone enters over that
#' class's variance (the natural parameter of the normal density, which
#' reproduces Mplus's index), the other two as the slope itself (Latent
#' GOLD's); the statistics differ in the second order when the effect is
#' large, and the EPC is the slope in every scope. The fit is a model of [lpa()] or [lca()] under the
#' conditions of `x` below, with or without `profile_covariates`, or a latent
#' transition model of [lta()] with first-order transitions (the same at
#' every occasion or `transitions = "occasion"`, with or without
#' `initial_covariates` and `transition_covariates`), measurement equal over
#' the occasions, diagonal covariances, one group class and every person
#' observed at every occasion; there a covariate may change over the
#' occasions, and `"profile_k"` is state `k`. These tests are evaluated at
#' the maximum of the fitted model's likelihood, which Newton steps reach
#' from the fitted estimates (EM stops about 1e-5 short of it, and a score is
#' of first order in that distance).
#'
#' @param x A fitted model. A single-level model from [lpa()] (diagonal covariance,
#'   `"EEI"` or `"VVI"`, every indicator continuous) or [lca()] (every
#'   indicator categorical), converged, without missing values, membership
#'   covariates, direct effects, local dependencies, constraints of any kind,
#'   fixed parameters, a parameter on its bound, sampling weights, a survey
#'   design (`strata`, `fpc`), a prior (other than
#'   `bayes_constants(0, 0, 0)`, which is maximum likelihood) or a noise
#'   component. With `covariates`, also such a model with membership
#'   covariates, or a latent transition model from [lta()] (see Details).
#' @param adjust Multiplicity correction across the rows, any
#'   [stats::p.adjust()] method (default `"BH"`).
#' @param alpha For a fit with `profile_covariates`: the level a direct
#'   effect is flagged at, on its adjusted p-value (default 0.05).
#' @param refit For a fit with `profile_covariates`: `TRUE` fits the model
#'   again with the flagged direct effects freed and returns the comparison
#'   of the two fits instead of the screen (for categorical indicators:
#'   direct effects on continuous indicators are not fitted together with
#'   `profile_covariates`, and such a refit raises `latents_refit_failed`).
#' @param covariates The covariates whose omitted direct effects on the
#'   indicators are tested: names of columns of the data the model was fitted
#'   to, or a data frame (or a matrix with column names) with one row per row
#'   of that data, in its order. Numeric, without missing values. `NULL` (the
#'   default) gives the tables described above.
#' @return A data frame of class `latents_table`, one row per pair of
#'   indicators and scope (`"profile_1"`, ..., `"shared"`, `"varying"`; one
#'   `"profile_1"` row per pair for a one-class model):
#'   `class`, `indicator_1`,
#'   `indicator_2`, `parameter` (`"covariance"` or `"association"`), `df`,
#'   `statistic`, `p_value`, `p_adjusted`, `epc` and `epc_z` (`NA` when
#'   `df > 1`; `epc_z` is positive for a positive dependence).
#'
#'   For a fit with `profile_covariates`, one row per covariate and
#'   indicator: `covariate`, `indicator`, `df`, `statistic`, `p_value`,
#'   `p_adjusted`, `epc` (the expected direct effect, in the units of
#'   `get_results(fit, "direct_effects")`; `NA` when `df > 1`) and `flagged`
#'   (`p_adjusted < alpha`). With `refit = TRUE`, one row per quantity:
#'   `quantity` (`"log_likelihood"`, `"n_parameters"`, `"bic"`, then every
#'   membership coefficient as `"<term> -> <class>"`), `screened`,
#'   `refitted` and `change`; `latents_no_flagged_effects` is raised when
#'   no effect is flagged.
#'
#'   With `covariates`, one row per covariate, indicator and scope
#'   (`"profile_1"`, ..., `"shared"`, `"varying"`): `class`, `covariate`,
#'   `indicator`, `df` (the categories of a categorical indicator minus one,
#'   times the number of classes for `"varying"`), `statistic`, `p_value`,
#'   `p_adjusted`, `epc` and `epc_z` (the expected direct effect and its z
#'   value, `NA` when `df > 1`) and `flagged` (`p_adjusted < alpha`).
#'
#'   Errors: `latents_unsupported_fit_statistic` for a fit outside the
#'   models above; `latents_not_a_fit` for an object that is not a fit;
#'   `latents_singular_information` when the information of the free
#'   parameters is singular; `latents_bad_argument` for `covariates` that are
#'   not in the data, not numeric, constant, or of another number of rows.
#'   Warning: `latents_unidentified_dependence`
#'   when a freed set is not identified at the fitted estimates (its
#'   information given the free parameters is not positive definite, as for
#'   a dependence in every class of a pair with many categories); its
#'   statistic is `NA`.
#' @references
#' Oberski, D. L., van Kollenburg, G. H., & Vermunt, J. K. (2013). A Monte
#' Carlo evaluation of three methods to detect local dependence in binary
#' data latent class models. *Advances in Data Analysis and
#' Classification*, 7(3), 267-279.
#'
#' Masyn, K. E. (2017). Measurement invariance and differential item
#' functioning in latent class analysis with stepwise multiple indicator
#' multiple cause modeling. *Structural Equation Modeling*, 24(2), 180-197.
#'
#' Sorbom, D. (1989). Model modification. *Psychometrika*, 54(3), 371-384.
#'
#' Rao, C. R. (1948). Large sample tests of statistical hypotheses
#' concerning several parameters with applications to problems of
#' estimation. *Mathematical Proceedings of the Cambridge Philosophical
#' Society*, 44(1), 50-57.
#' @seealso [get_residuals()] for bivariate residuals, [get_moment_residuals()]
#'   for residual covariances; `local_dependence` in [lca()] and [lpa()] to
#'   free a dependence the tests point to.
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
