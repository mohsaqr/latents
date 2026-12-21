# Tables, printing and accessors of growth mixtures with numerically
# integrated random effects (class `latents_growth_integrated`; the engine is
# R/growth-integrated.R).

#' Growth mixtures of binary, ordinal, count, censored and proportion outcomes
#'
#' `mixture_regression()` with `random` and a `family` other than
#' `"gaussian"` fits a growth mixture model whose random effects are
#' integrated numerically: Mplus's `ALGORITHM = INTEGRATION` growth mixtures
#' of a categorical, count or censored outcome (User's Guide examples 8.3 to
#' 8.5).
#'
#' Within class \eqn{k}, the outcomes of person \eqn{i} follow the class's
#' regression of the chosen family, with linear predictor
#' \deqn{\eta_{ijk} = x_{ij}'\beta_k + c_{ij}'\beta_c + z_{ij}'b_i, \quad
#'   b_i \sim N(0, G_k),}{eta_ijk = x_ij' beta_k + c_ij' beta_c + z_ij' b_i,
#'   b_i ~ N(0, G_k),}
#' with `z` the design of `random` (usually one to three random effects, such as an
#' intercept and a slope) and \eqn{c} the `common` terms. The class density
#' of a person is the integral over \eqn{b_i} of the product of the row
#' densities: the logit or probit (`"binomial"`), the cumulative logit or
#' probit (`"ordinal"`), Poisson, negative binomial, zero-inflated Poisson
#' or negative binomial, the censored normal (Tobit) or the beta density of
#' the families of [mixture_regression()].
#'
#' @section Estimation:
#' The integral is taken by adaptive Gauss-Hermite quadrature (Pinheiro and
#' Bates, 1995): each person's product rule of `integration_points` nodes per
#' random effect is centred at the mode of its posterior in each class and
#' spread by the inverse curvature there. The defaults (`integration_points
#' = NULL`) are 15 points for one random effect (as Mplus), 11 for two and 7
#' for three. The function
#' maximized is this adaptive log likelihood itself: at every evaluation the
#' nodes are placed afresh at the modes there (a damped Newton search with a
#' line search; a zero-inflated person's posterior can have two modes, and is
#' searched from both; a beta density is not log-concave in its linear
#' predictor, so the search of a beta outcome starts from the mode of a normal
#' stand-in for the logits of the outcomes and steps with the expected
#' information where the curvature is not positive definite). The quasi-Newton search uses the analytic score at the
#' nodes; a start has converged when the gradient of the adaptive log
#' likelihood itself, by differences, promises a Newton step a gain of no more
#' than `tol` per observation (at least 1e-4 of a log-likelihood unit, 0.014
#' standard errors from the stationary point), and where it does not the
#' search continues with that gradient. A person whose mode is not found leaves the fit
#' unconverged. `integration_points` is from 3 to 50.
#' `get_results(fit, "fit")` reports the
#' change of the log likelihood under a rule of four more points per random
#' effect (`quadrature_change`); a change well below the differences being
#' compared means the integration is accurate enough, and one above 0.01 is
#' warned about (`latents_quadrature_inaccurate`): a rule of three points
#' has a maximum of its own, away from the model's. The starts are the
#' maxima of the latent class growth model of the same family (the fit without
#' `random`) over `n_starts` random and informed partitions, each given a
#' small random-effect covariance. `ceiling(n_starts / 4)` starts are refined
#' (`ceiling(n_starts / 2)` for a binary, censored or two-part outcome, whose
#' likelihood has more local maxima):
#' the best distinct maxima and, when there are fewer of them, random
#' perturbations of them (class coefficients, class intercepts of the
#' membership model and the random-effect scale), as Mplus perturbs its
#' starting values; the highest log likelihood is reported
#' (`get_results(fit, "starts")`, one row per start; `perturbed_from` names
#' the start a perturbed one came from; `rounds` is 2 where the search was
#' continued). For a censored outcome the maxima without random effects
#' usually coincide, so its refined starts are the best of them, the end
#' points of the Gaussian growth mixture of the same data (censoring ignored;
#' `kind` is `"gaussian"`) and perturbations of the best refinement so far.
#' With a single refinement the Gaussian mixture is not run; a Gaussian start
#' that cannot be built or run is left out (`latents_failed_starts`); and
#' where neither the best maximum nor a Gaussian end point gives a usable
#' refinement, the rest are the next maxima without random effects and
#' perturbations of those starts, the search of the other families.
#' A refined start in which a class emptied or a residual
#' variance reached its floor is set aside (`degenerate`). Standard errors
#' come from the observed information (numerical derivatives of the score,
#' the nodes re-placed at every point) or, with `vcov_type = "robust"`, the
#' sandwich with the persons' scores.
#'
#' A random effect's standard deviation is bounded below by 1e-4 on the link
#' scale at a typical row (1e-4 over the root mean square of its design
#' column), so the fit does not depend on the units of time. Random terms
#' whose covariance entries the design cannot tell apart (a column and its
#' double) are refused (`latents_not_identified`), and a covariance matrix
#' estimated singular is reported as a boundary.
#'
#' With one row per person a random intercept is refused
#' (`latents_not_identified`) where it cannot be told from the rest of the
#' model: with a censored normal outcome its variance adds to the residual
#' variance, and with a binary or ordinal one it only rescales the link
#' (exactly under the probit link, \eqn{\Phi(\eta / \sqrt{1 +
#' \sigma^2})}{pnorm(eta / sqrt(1 + sigma^2))}; to within the difference
#' between a logistic and a logistic-normal curve under the logit). A count
#' is different: one Poisson or negative binomial count per person with a
#' random intercept is the Poisson log-normal model, whose variance exceeds
#' its mean by \eqn{\mu^2 (e^{\sigma^2} - 1)}{mu^2 (exp(sigma^2) - 1)}, so the
#' variance is identified and the model is fitted, as is a binomial count of
#' more than one trial.
#'
#' With `variance = "occasion"` (or `"occasion_by_class"`) a censored outcome
#' has one residual variance per occasion and a negative-binomial one a
#' dispersion per occasion, shared by the classes (or per class), as Mplus
#' estimates them; they are in `get_results(fit, "residual_variances")`. With
#' `thresholds = "equal"` an ordinal outcome's thresholds are shared and the
#' classes differ in level, the first class's zero, Mplus's parameterization
#' of a categorical growth mixture. The random-effect covariance is one per
#' class (`random_covariance = "varying"`) or shared (`"equal"`, Mplus's
#' default), with or without covariances (`random_diagonal`).
#'
#' @section Monte Carlo integration:
#' A product Gauss-Hermite rule has as many nodes as its points raised to
#' the number of random effects, which confines it to a few dimensions.
#' `integration_points = "montecarlo"` replaces it by a Monte Carlo rule of
#' 500 draws, and `integration_points = c(montecarlo = n)` by one of `n`
#' draws (an even number from 20 to 100000), whatever the number of random
#' effects (Mplus's `INTEGRATION = MONTECARLO (n)`). The draws are from a
#' multivariate Student t distribution with four degrees of freedom, in
#' antithetic pairs, and each person's are moved to the mode of its
#' posterior and scaled by the curvature there, as the Gauss-Hermite nodes
#' are: importance sampling around the mode (Kuk, 1999), with a proposal
#' whose tails are wider than the posterior's, so that the weights are
#' bounded, and with weights normalized to sum to one, so that a normal
#' posterior is integrated exactly. Each person has a set of draws of its
#' own, so the errors of the persons' integrals are independent and average
#' out in the log likelihood (with one set for all persons they share their
#' sign and add up). A set is quasi-random: the Halton sequence, shifted by
#' a random vector of the person's (Halton, 1960; Cranley & Patterson,
#' 1976), whose points fill the space more evenly than random draws do
#' (beyond eleven random effects the draws are pseudo-random). The draws
#' are fixed by `seed` (by a constant without one) and are the same at every
#' evaluation, so the likelihood that is maximized is a smooth function of
#' the parameters and a fit is reproducible; another seed gives other draws
#' and estimates that differ by Monte Carlo error.
#' `get_results(fit, "fit")` then has `integration` (`"montecarlo"`), the
#' draws in `integration_points`, `integration_se`, the Monte Carlo standard
#' error of the log likelihood at the estimates, and in `quadrature_change`
#' the change of the log likelihood under independent draws of the same
#' number (the next seed). The standard error is from those two rules: half
#' the squared difference of each person's two log likelihoods, summed over
#' the persons. A standard error above 0.1 is warned about
#' (`latents_quadrature_inaccurate`). The observed information has the
#' rule's error too, which `integration_se` does not measure: the standard
#' errors of a weakly identified parameter (a variance or covariance of the
#' random effects near its bound, say) differ from seed to seed, and the
#' information can fail to be positive definite
#' (`latents_singular_information`, no standard errors). More draws reduce
#' that error. Likelihood-based
#' comparisons of two fits (information criteria, likelihood-ratio tests)
#' carry the Monte Carlo error of both; where a product rule is affordable
#' it is the more accurate one. Beyond three random effects there is no
#' default rule: `integration_points` is `"montecarlo"`, or a number of
#' Gauss-Hermite points whose product rule has at most 20000 nodes. The
#' other models with integrated random effects ([multilevel-random],
#' [lta-random-logits]) take Gauss-Hermite rules only.
#'
#' Not covered here (they need the Gaussian family and are refused with
#' `latents_bad_argument`): `cluster`, `known_class`, `residual_correlation`,
#' `constraints` and `random_covariance = "proportional"`; sampling `weights`
#' are refused with `latents_unsupported_weights`, and `family = "nominal"`
#' with `latents_bad_argument`.
#'
#' @section Tables:
#' `get_results()` (`as.data.frame()` gives `"coefficients"`) returns one
#' tidy data frame per name: `"coefficients"`, one row per class
#' (`"common"` for shared terms) and term, with the thresholds
#' (`"threshold:0|1"`), dispersions, residual standard deviations and
#' inflation logits (`"inflation:(Intercept)"`, `"inflation:<covariate>"`) as
#' rows of their own (`parameter` names the kind), and `estimate`,
#' `std_error`, `statistic`, `p_value`, `conf_low`, `conf_high`; `"random"`,
#' the variances, standard deviations, covariances and correlations of the
#' random effects (intervals on the log scale, or Fisher's z for a
#' correlation); `"classes"`, `"membership"`, `"fit"`, `"assignments"` (one
#' row per person, with every class posterior), `"random_effects"` (each
#' person's posterior mean of \eqn{b_i} in its most likely class),
#' `"trajectories"` (each class's linear predictor at \eqn{b = 0} over the
#' time variable, with its interval; `response`, the mean of the outcome
#' there: probability, expected category scored 1 to C, expected count, with
#' zero inflation \eqn{(1 - \pi)\mu}{(1 - pi) mu} and the count part's mean
#' in `count_mean`, or latent mean; and `marginal_response`, that mean over
#' the class's random effects: for a count the closed form \eqn{\exp(\eta +
#' z'G_kz / 2)}{exp(eta + z' G_k z / 2)}, for a probability or a category
#' score a Gauss-Hermite rule at the random effects' distribution),
#' `"starts"` and, with occasion variances,
#' `"residual_variances"`; a fit made with `defaults` has `"defaults"`.
#' `print()`, `summary()`, `plot()` and [plot_trajectories()] (the class
#' trajectories), [plot_coefficients()], `coef()`, `vcov()`, `confint()`,
#' `logLik()` and `nobs()` (persons) apply.
#' `predict()` has the types of the Gaussian growth mixture's: `"response"`
#' and `"class_response"` (each row's mean outcome over the random effects,
#' and over the classes' priors), `"posterior"`, `"conditional"` and
#' `"class_conditional"` (the mean given the person's outcomes) and
#' `"random_effects"`, for the fitted rows or `newdata`.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` as above; `latents_not_identified` for
#' random terms the design cannot separate, or one binary, ordinal or
#' censored observation per person with a random intercept (a count is
#' fitted, see *Estimation*); `latents_no_valid_start` when every
#' start degenerates. Warnings: `latents_unconverged` when the reported
#' start did not converge; `latents_degenerate_start` when refined starts
#' were set aside; `latents_failed_starts` when a Gaussian start of a
#' censored outcome failed; `latents_random_boundary` when a random-effect standard
#' deviation, a variance or a dispersion is on its lower bound (it then has
#' no standard error) or a covariance matrix is singular;
#' `latents_quadrature_inaccurate` when the rule is too coarse.
#'
#' @references
#' Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#' outcomes using the EM algorithm. Biometrics, 55(2), 463-469.
#'
#' Cranley, R., & Patterson, T. N. L. (1976). Randomization of number
#' theoretic methods for multiple integration. SIAM Journal on Numerical
#' Analysis, 13(6), 904-914.
#'
#' Halton, J. H. (1960). On the efficiency of certain quasi-random sequences
#' of points in evaluating multi-dimensional integrals. Numerische
#' Mathematik, 2, 84-90.
#'
#' Kuk, A. Y. C. (1999). Laplace importance sampling for generalized linear
#' mixed models. Journal of Statistical Computation and Simulation, 63(2),
#' 143-158.
#'
#' Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#' log-likelihood function in the nonlinear mixed-effects model. Journal of
#' Computational and Graphical Statistics, 4(1), 12-35.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#' mixed models using latent classes and latent processes: The R package
#' lcmm. Journal of Statistical Software, 78(2), 1-56.
#'
#' @seealso [mixture_regression()] for the arguments; the Gaussian growth
#'   mixture integrates its random effects in closed form.
#' @examples
#' \donttest{
#' passed <- transform(growth_scores, passed = as.integer(score >= 50))
#' fit <- mixture_regression(passed ~ wave, data = passed, n_classes = 2,
#'                           family = "binomial", id = "student",
#'                           class_level = "group", random = "intercept",
#'                           n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "random")
#' }
#' @name growth-integration
NULL

utils::globalVariables(c("trajectory_time", "response", "class_label"))

#' Every reported quantity of an integrated growth mixture
#'
#' One row per quantity on the scale it is reported on: coefficients and
#' logits as estimated, thresholds as thresholds (not their log gaps),
#' dispersions, residual variances and random-effect variances and
#' covariances on their natural scales. `value(theta)` recomputes the
#' estimates at a packed vector, for the delta method.
#' @param x The fit.
#' @return A list with `table` (columns `block`, `class`, `term`, `parameter`)
#'   and `value`, a function of the packed vector.
#' @noRd
.gi_natural <- function(x) {
  spec <- x$spec
  params <- x$params
  classes <- paste0("class_", seq_len(spec$n_classes))
  theta <- .gi_pack(spec, params)
  names_theta <- names(theta)
  parts <- strsplit(names_theta, ".", fixed = TRUE)
  head_of <- vapply(parts, `[`, character(1), 1L)
  owner_of <- vapply(parts, `[`, character(1), 2L)
  rest_of <- vapply(parts, function(p) paste(p[-(1:2)], collapse = "."), character(1))
  rows <- list()
  add <- function(block, class, term, parameter) {
    # A block without rows (no class coefficient in `y ~ 1` with thresholds).
    if (length(term) == 0L) return(invisible(NULL))
    rows[[length(rows) + 1L]] <<- data.frame(block = block, class = class, term = term,
                                             parameter = parameter,
                                             stringsAsFactors = FALSE)
  }
  coefficient <- head_of == "coefficient"
  add("coefficients", ifelse(owner_of[coefficient] == "common", "common",
                             owner_of[coefficient]), rest_of[coefficient], "coefficient")
  shared_thresholds <- identical(spec$family, "ordinal") && .ordinal_shared(spec)
  if (identical(spec$family, "ordinal")) {
    labels <- rownames(params$thresholds) %||%
      sprintf("%d", seq_len(nrow(params$thresholds)))
    owners <- if (shared_thresholds) "common" else classes
    add("coefficients", rep(owners, each = length(labels)),
        rep(paste0("threshold:", labels), length(owners)), "threshold")
  }
  dispersion <- head_of %in% c("log_dispersion", "log_sigma", "log_precision") &
    !grepl("occasion_", names_theta, fixed = TRUE)
  if (any(dispersion)) {
    label <- if (.gi_normal(spec$family)) "residual_sd" else
      if (.mixture_beta(spec$family)) "precision" else "dispersion"
    add("coefficients", ifelse(owner_of[dispersion] == "all", "common", owner_of[dispersion]),
        label, label)
  }
  inflation <- head_of == "logit_inflation"
  if (any(inflation)) {
    add("coefficients", ifelse(owner_of[inflation] %in% c("all", "common"), "common",
                               owner_of[inflation]),
        ifelse(rest_of[inflation] == "", "inflation:(Intercept)",
               paste0("inflation:", rest_of[inflation])), "inflation_logit")
  }
  if (.growth_is_occasion(spec)) {
    occasion_classes <- if (identical(spec$variance, "occasion")) "common" else classes
    add("residual_variances", rep(occasion_classes, each = length(spec$occasion_levels)),
        rep(as.character(seq_along(spec$occasion_levels)), length(occasion_classes)),
        if (.gi_normal(spec$family)) "variance" else "dispersion")
  }
  terms <- colnames(spec$random_design)
  owners <- if (identical(spec$random_covariance, "equal")) "common" else classes
  pairs <- which(lower.tri(diag(length(terms))), arr.ind = TRUE)
  invisible(lapply(owners, function(owner) {
    add("random", owner, terms, "Variance")
    add("random", owner, terms, "SD")
    if (nrow(pairs) > 0L && !isTRUE(spec$random_diagonal)) {
      add("random", owner, sprintf("%s ~ %s", terms[pairs[, 2L]], terms[pairs[, 1L]]),
          "Covariance")
      add("random", owner, sprintf("%s ~ %s", terms[pairs[, 2L]], terms[pairs[, 1L]]),
          "Correlation")
    }
  }))
  membership <- head_of == "membership"
  if (any(membership)) add("membership", owner_of[membership], rest_of[membership], "logit")
  value <- function(v) {
    point <- .gi_unpack(spec, v, params)
    c(v[coefficient],
      if (identical(spec$family, "ordinal")) {
        # Shared thresholds are the first class's column, whose level is 0.
        if (shared_thresholds) point$thresholds[, 1L] else as.vector(point$thresholds)
      },
      exp(v[dispersion]),
      v[inflation],
      if (.growth_is_occasion(spec)) {
        if (identical(spec$variance, "occasion")) point$occasion_variance[, 1L] else
          as.vector(point$occasion_variance)
      },
      unlist(lapply(.gi_covariances(point), function(covariance) {
        sd <- sqrt(diag(covariance))
        c(diag(covariance), sd,
          if (nrow(pairs) > 0L && !isTRUE(spec$random_diagonal))
            c(covariance[pairs], covariance[pairs] / (sd[pairs[, 1L]] * sd[pairs[, 2L]])))
      })),
      v[membership])
  }
  list(table = do.call(rbind, rows), value = value)
}

#' The inference of a fit, computing it when absent or of another type
#' @noRd
.gi_resolve_inference <- function(x, vcov_type = NULL) {
  stored <- x$inference
  if (!is.null(stored) && (is.null(vcov_type) || identical(stored$vcov_type, vcov_type))) {
    return(stored)
  }
  .gi_inference(x, vcov_type %||% "observed")
}

#' Wald table of the reported quantities of one block
#' @noRd
.gi_wald_block <- function(x, block, level, inference) {
  natural <- .gi_natural(x)
  theta <- inference$theta
  vcov <- inference$vcov
  held <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  jacobian <- .inference_numeric_jacobian(natural$value, theta,
                                          scale = sqrt(pmax(diag(vcov), 0)))
  estimate <- natural$value(theta)
  std_error <- .inference_delta_se(jacobian, vcov)
  # A quantity moved by a held coordinate has no standard error.
  std_error[as.vector(abs(jacobian[, held, drop = FALSE]) %*% rep(1, sum(held))) > 0] <- NA_real_
  # Standard deviations and correlations are reported without a test.
  wald <- .inference_wald(estimate, std_error, level)
  out <- cbind(natural$table, wald)
  out <- out[out$block == block, setdiff(names(out), "block"), drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
.gi_coefficient_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "coefficients", level, inference)
  out <- out[c("class", "term", "parameter", "estimate", "std_error", "statistic", "p_value",
               "conf_low", "conf_high")]
  # A two-part outcome's terms are of its binary or its continuous part.
  if (.tp_is(x$spec)) .tp_part_column(out) else out
}

#' @noRd
.gi_random_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "random", level, inference)
  out$boundary <- is.na(out$std_error)
  # Variances and standard deviations are bounded below by zero and a
  # correlation by -1 and 1: their intervals are Wald intervals of the log
  # and of Fisher's z, carried back.
  z <- .inference_critical(level)
  positive <- out$parameter %in% c("Variance", "SD") & out$estimate > 0
  spread <- z * out$std_error[positive] / out$estimate[positive]
  out$conf_low[positive] <- out$estimate[positive] * exp(-spread)
  out$conf_high[positive] <- out$estimate[positive] * exp(spread)
  correlation <- out$parameter == "Correlation" & abs(out$estimate) < 1
  centre <- atanh(out$estimate[correlation])
  half <- z * out$std_error[correlation] / (1 - out$estimate[correlation]^2)
  out$conf_low[correlation] <- tanh(centre - half)
  out$conf_high[correlation] <- tanh(centre + half)
  out <- out[c("class", "parameter", "term", "estimate", "std_error", "conf_low",
               "conf_high", "boundary")]
  if (.tp_is(x$spec)) .tp_part_column(out) else out
}

#' @noRd
.gi_membership_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "membership", level, inference)
  out[c("class", "term", "estimate", "std_error", "statistic", "p_value", "conf_low",
        "conf_high")]
}

#' @noRd
.gi_occasion_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "residual_variances", level, inference)
  time <- x$spec$occasion_time
  occasion <- as.integer(out$term)
  # A two-part outcome's variances are of its positive amounts.
  counted <- if (.tp_is(x$spec)) !x$spec$part_binary else rep(TRUE, x$spec$n)
  observations <- tabulate(x$spec$occasion_index[counted], length(x$spec$occasion_levels))
  table <- data.frame(class = out$class, time = x$spec$occasion_levels[occasion],
                      n_observations = observations[occasion],
                      parameter = out$parameter, estimate = out$estimate,
                      std_error = out$std_error, conf_low = out$conf_low,
                      conf_high = out$conf_high, boundary = is.na(out$std_error))
  names(table)[names(table) == "time"] <- time
  table
}

#' Class sizes, assigned persons and average posteriors
#' @noRd
.gi_class_table <- function(x) {
  posterior <- x$evaluation$posterior
  modal <- max.col(posterior, ties.method = "first")
  k <- x$spec$n_classes
  data.frame(class = paste0("class_", seq_len(k)),
             share = colMeans(posterior),
             assigned_persons = tabulate(modal, k),
             average_posterior = vapply(seq_len(k), function(j) {
               if (any(modal == j)) mean(posterior[modal == j, j]) else NA_real_
             }, numeric(1)),
             stringsAsFactors = FALSE)
}

#' Fit statistics of an integrated growth mixture
#' @noRd
.gi_fit_table <- function(x) {
  posterior <- x$evaluation$posterior
  n_persons <- nrow(posterior)
  log_likelihood <- x$log_likelihood
  n_parameters <- x$n_parameters
  entropy_sum <- -sum(posterior * log(pmax(posterior, .Machine$double.xmin)))
  bic <- -2 * log_likelihood + n_parameters * log(n_persons)
  two_part <- .tp_is(x$spec)
  # A two-part outcome is fitted as two stacked rows; it is observed once.
  n_observations <- if (two_part) sum(x$spec$part_binary) else x$spec$n
  out <- data.frame(
    n_classes = x$spec$n_classes, n_persons = n_persons,
    n_observations = n_observations,
    family = x$spec$family,
    random = .growth_random_description(x$spec),
    random_covariance = x$spec$random_covariance,
    integration_points = x$spec$integration_points,
    n_parameters = n_parameters, log_likelihood = log_likelihood,
    aic = -2 * log_likelihood + 2 * n_parameters, bic = bic,
    bic_rows = -2 * log_likelihood + n_parameters * log(n_observations),
    sabic = -2 * log_likelihood + n_parameters * log((n_persons + 2) / 24),
    icl = bic + 2 * entropy_sum,
    entropy = if (x$spec$n_classes > 1L)
      1 - entropy_sum / (n_persons * log(x$spec$n_classes)) else 1,
    smallest_share = min(colMeans(posterior)),
    quadrature_change = x$quadrature_change,
    converged = x$converged, n_best_replicated = x$n_best_replicated,
    random_boundary = length(x$boundary) + length(x$singular_covariance) > 0L,
    stringsAsFactors = FALSE)
  # A Monte Carlo rule: `integration_points` are its draws, and the standard
  # error of the log likelihood they leave is reported.
  if (.gi_monte_carlo(x$spec)) {
    at <- match("integration_points", names(out))
    out <- cbind(out[seq_len(at - 1L)], integration = "montecarlo", out[at],
                 integration_se = x$integration_se, out[-seq_len(at)],
                 stringsAsFactors = FALSE)
  }
  if (!two_part) return(out)
  # The distribution of the positive part and the number of positive amounts.
  at <- match("family", names(out))
  cbind(out[seq_len(at)], positive = x$spec$positive,
        n_positive = sum(!x$spec$part_binary), out[-seq_len(at)],
        stringsAsFactors = FALSE)
}

#' Each person's most likely class and its posterior
#' @noRd
.gi_assignment_table <- function(x) {
  posterior <- x$evaluation$posterior
  identifiers <- .mixture_output_identifiers(x$spec)
  modal <- max.col(posterior, ties.method = "first")
  out <- data.frame(id = x$spec$group_levels,
                    class = paste0("class_", modal),
                    probability = posterior[cbind(seq_along(modal), modal)],
                    stringsAsFactors = FALSE)
  posteriors <- as.data.frame(posterior)
  names(posteriors) <- paste0("posterior_class_", seq_len(ncol(posterior)))
  out <- cbind(out, posteriors)
  names(out)[1L] <- identifiers$id
  out
}

#' Predicted random effects: each person's posterior mean in its most
#' likely class, b = L u averaged over the nodes
#' @noRd
.gi_random_effects_table <- function(x) {
  spec <- x$spec
  posterior <- x$evaluation$posterior
  modal <- max.col(posterior, ties.method = "first")
  n_persons <- spec$n_groups
  factors <- .gi_factors(spec, x$params)
  q <- spec$n_random
  means <- vapply(seq_len(spec$n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    weights <- x$evaluation$node_posterior[[k]]
    u <- vapply(seq_len(q), function(a) rowSums(weights * x$nodes$u[[a]][rows, , drop = FALSE]),
                numeric(n_persons))
    matrix(u, n_persons, q) %*% t(factors[[k]])
  }, matrix(0, n_persons, q))
  means <- array(means, c(n_persons, q, spec$n_classes))
  chosen <- t(vapply(seq_len(n_persons), function(i) means[i, , modal[i]], numeric(q)))
  chosen <- matrix(chosen, n_persons, q, dimnames = list(NULL, colnames(spec$random_design)))
  identifiers <- .mixture_output_identifiers(spec)
  out <- data.frame(id = spec$group_levels, class = paste0("class_", modal),
                    stringsAsFactors = FALSE)
  names(out)[1L] <- identifiers$id
  cbind(out, as.data.frame(chosen, check.names = FALSE))
}

#' The mean of the outcome in one class at given linear predictors
#'
#' The probability (binomial), the mean proportion (beta), the expected category score with the
#' categories scored 1 to C (ordinal), the latent mean (censored normal), the
#' expected count (Poisson, negative binomial) or, zero-inflated, the
#' expected count of the outcome, (1 - pi) exp(eta).
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param k The class.
#' @param eta Linear predictors, a vector or matrix (the class's own level
#'   not added: the thresholds carry it).
#' @param inflation The class's zero-inflation probabilities, recycled over
#'   `eta`; unused by the other families.
#' @return The means, the shape of `eta`.
#' @noRd
.gi_class_response <- function(spec, params, k, eta, inflation = 0) {
  out <- switch(spec$family,
    binomial = .mixture_inverse_link(eta, .mixture_link(spec)),
    ordinal = drop(.ordinal_probabilities(as.vector(eta), params$thresholds[, k],
                                          .mixture_link(spec)) %*%
                     seq_len(nrow(params$thresholds) + 1L)),
    censored_normal = eta,
    beta = stats::plogis(eta),
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = (1 - inflation) * exp(eta),
    exp(eta))
  if (is.matrix(eta)) dim(out) <- dim(eta)
  out
}

#' A Gauss-Hermite rule at the random effects' prior, for marginal means
#'
#' 25, 15 or 9 points per effect with one, two or three: the mean of a smooth
#' response over b ~ N(0, G) needs no adaptive placement.
#' @return A list with `nodes` (M x q, standard normal) and `weights`.
#' @noRd
.gi_prior_rule <- function(n_random) {
  stopifnot("the prior product rule is for one to three random effects" = n_random <= 3L)
  rule <- .agh_rule(c(25L, 15L, 9L)[n_random], n_random, prune = 1e-12)
  list(nodes = rule$nodes,
       weights = exp(rule$log_weight + rowSums(stats::dnorm(rule$nodes, log = TRUE))))
}

#' Mean response of every row in every class over the random effects
#'
#' E g(eta_k + z'b) for b ~ N(0, G_k). Under the log link of the count
#' families it is the closed form exp(eta_k + z' G_k z / 2) (times the share
#' that is not structurally zero): a fixed rule at the prior loses the upper
#' tail of exp(z'b) once z' G_k z is large (at a standard deviation of 7.5 on
#' the log scale it gave 4e-1 of the mean, at 10 2e-3; review 2026-12-12).
#' The bounded and linear responses of the other families are taken by the
#' prior rule.
#' @param spec The integrated specification (for the family).
#' @param params The parameter list.
#' @param eta Rows-by-classes linear predictors at b = 0.
#' @param random_design The rows' random design.
#' @param inflation Rows-by-classes zero-inflation probabilities.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_marginal_response <- function(spec, params, eta, random_design, inflation) {
  log_link <- spec$family %in% c("poisson", "negative_binomial", "zero_inflated_poisson",
                                 "zero_inflated_negative_binomial")
  # Beyond three random effects the product rule is out of reach and not
  # needed: a row's z'b is one normal variable of variance z' G_k z, so its
  # mean response is a one-dimensional integral.
  reduced <- spec$n_random > 3L
  rule <- .gi_prior_rule(if (reduced) 1L else spec$n_random)
  factors <- .gi_factors(spec, params)
  vapply(seq_len(spec$n_classes), function(k) {
    if (log_link) {
      spread <- rowSums((random_design %*% factors[[k]])^2)
      return((1 - inflation[, k]) * exp(eta[, k] + spread / 2))
    }
    effects <- if (reduced) sqrt(rowSums((random_design %*% factors[[k]])^2)) %o%
      rule$nodes[, 1L] else random_design %*% factors[[k]] %*% t(rule$nodes)
    drop(.gi_class_response(spec, params, k, eta[, k] + effects, inflation[, k]) %*%
           rule$weights)
  }, numeric(nrow(eta))) |> matrix(nrow(eta), spec$n_classes)
}

#' Zero-inflation probabilities of rows, classes in columns (0 otherwise)
#' @param spec A specification whose `inflation_x` are the rows'.
#' @param params The parameter list.
#' @param n_rows Number of rows.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_inflation_of <- function(spec, params, n_rows) {
  if (!.mixture_zero_inflated(spec$family)) return(matrix(0, n_rows, spec$n_classes))
  if (.mixture_inflation_regressed(spec)) {
    return(stats::plogis(.mixture_inflation_logits(spec, params)))
  }
  matrix(params$inflation, n_rows, spec$n_classes, byrow = TRUE)
}

#' Class trajectories over the time variable
#'
#' The linear predictor of each class over a grid of the time variable at
#' the random effects' mean (b = 0), the other predictors at their means,
#' with its Wald interval (`NA` where the covariance of the estimates is not
#' available: an interval of zero width would claim a certainty the fit does
#' not have). `response` is the mean of the outcome there (see
#' `.gi_class_response()`); a zero-inflated fit also has `count_mean`, the
#' mean of its count part. `marginal_response` is the mean of the outcome
#' over the class's random effects.
#' @noRd
.gi_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  spec <- x$spec
  time <- .growth_time_variable(x, time)
  data <- spec$model_data
  grid <- seq(min(data[[time]]), max(data[[time]]), length.out = n_points)
  predictors <- Reduce(union, list(
    setdiff(all.vars(stats::delete.response(spec$terms)), spec$id),
    all.vars(spec$inflation_covariates %||% ~1), all.vars(spec$random)))
  typical <- .mixture_typical_rows(data[predictors], time, grid)
  design <- .growth_design(x, typical)
  specific <- design[, colnames(spec$x), drop = FALSE]
  shared <- design[, colnames(spec$z), drop = FALSE]
  theta <- inference$theta
  vcov <- inference$vcov
  held <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  # Shared ordinal thresholds carry each class's level: class k's column is
  # the first class's less its level.
  level_shift <- identical(spec$family, "ordinal") && .ordinal_shared(spec)
  raw <- function(point) {
    eta <- specific %*% point$beta
    if (ncol(shared) > 0L) eta <- eta + drop(shared %*% point$common)
    eta + attr(design, "offset")
  }
  predictor <- function(v) {
    point <- .gi_unpack(spec, v, x$params)
    eta <- raw(point)
    if (level_shift) {
      eta <- sweep(eta, 2L, point$thresholds[1L, 1L] - point$thresholds[1L, ], "+")
    }
    as.vector(eta)
  }
  estimate <- predictor(theta)
  jacobian <- .inference_numeric_jacobian(predictor, theta)
  std_error <- .inference_delta_se(jacobian, vcov)
  # A trajectory moved by a coordinate without a variance has no interval.
  std_error[as.vector(abs(jacobian[, held, drop = FALSE]) %*% rep(1, sum(held))) > 0] <- NA_real_
  wald <- .inference_wald(estimate, std_error, level)
  k <- spec$n_classes
  eta <- raw(x$params)
  at_grid <- spec
  if (.mixture_inflation_regressed(spec)) {
    at_grid$inflation_x <- .mixture_inflation_rows(spec, typical)
  }
  inflation <- .gi_inflation_of(at_grid, x$params, n_points)
  response <- vapply(seq_len(k), function(j) {
    .gi_class_response(spec, x$params, j, eta[, j], inflation[, j])
  }, numeric(n_points))
  marginal <- .gi_marginal_response(spec, x$params, eta,
                                    .growth_random_design(spec, typical), inflation)
  out <- data.frame(class = rep(paste0("class_", seq_len(k)), each = n_points),
                    time = rep(grid, k), linear_predictor = estimate,
                    conf_low = wald$conf_low, conf_high = wald$conf_high,
                    response = as.vector(response), stringsAsFactors = FALSE)
  if (.mixture_zero_inflated(spec$family)) out$count_mean <- as.vector(exp(eta))
  out$marginal_response <- as.vector(marginal)
  names(out)[2L] <- time
  out
}
#' Names of the tables of an integrated growth mixture
#' @noRd
.gi_tables <- function(x = NULL) {
  c("coefficients", "classes", "random", "membership", "fit", "assignments",
    "random_effects", "trajectories", "starts",
    if (!is.null(x) && .growth_is_occasion(x$spec)) "residual_variances",
    # Only a fit made with a preset of another program's defaults has it.
    if (!is.null(x) && !is.null(x$defaults)) "defaults")
}

#' One table of an integrated growth mixture, with its printed layout
#' @noRd
.gi_table <- function(x, what, level = 0.95, vcov_type = NULL, time = NULL) {
  if (identical(what, "defaults")) return(.latents_defaults_frame(x))
  inference <- if (what %in% c("coefficients", "random", "membership", "trajectories",
                               "residual_variances")) .gi_resolve_inference(x, vcov_type)
  table <- switch(what,
    coefficients = .gi_coefficient_table(x, level, inference),
    classes = .gi_class_table(x),
    random = .gi_random_table(x, level, inference),
    membership = .gi_membership_table(x, level, inference),
    fit = .gi_fit_table(x),
    assignments = .gi_assignment_table(x),
    random_effects = .gi_random_effects_table(x),
    trajectories = if (.tp_is(x$spec)) .tp_trajectory_table(x, level, inference, time) else
      .gi_trajectory_table(x, level, inference, time),
    starts = x$starts,
    residual_variances = .gi_occasion_table(x, level, inference))
  .gi_present(table, what, level, x)
}

#' Attach the printed layout of a table
#' @noRd
.gi_present <- function(table, what, level, x) {
  column <- .latents_column
  percent <- format(100 * level)
  interval <- function(from) {
    column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci", from)
  }
  id <- .mixture_output_identifiers(x$spec)$id
  # A two-part fit's tables name the part of every row.
  part <- if ("part" %in% names(table)) list(column("Part", "part", "label"))
  plan <- switch(what,
    coefficients = list(
      title = sprintf("Trajectory coefficients (%s%% CI)", percent),
      display = c(list(column("Class", "class", "label")), part,
                  list(column("Term", "term", "label"),
                       column("Estimate", "estimate"), interval("estimate"),
                       column("p", "p_value", "p")))),
    classes = list(
      title = "Classes",
      display = list(column("Class", "class", "label"), column("Share", "share"),
                     column("Persons", "assigned_persons", "integer"),
                     column("Avg. posterior", "average_posterior"))),
    random = list(
      title = sprintf("Random effects (%s%% CI)", percent),
      display = c(list(column("Class", "class", "label")), part,
                  list(column("Parameter", "parameter", "label"),
                       column("Term", "term", "label"), column("Estimate", "estimate"),
                       interval("estimate")))),
    membership = list(
      title = sprintf("Class membership (log odds against Class 1, %s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    fit = list(
      title = "Model fit",
      display = list(column("Classes", "n_classes", "integer"),
                     column("Persons", "n_persons", "integer"),
                     column("Observations", "n_observations", "integer"),
                     column("Family", "family", "text"),
                     column("Random effects", "random", "text"),
                     column("Covariance", "random_covariance", "text"),
                     column("Quadrature points", "integration_points", "integer"),
                     column("Parameters", "n_parameters", "integer"),
                     column("Log likelihood", "log_likelihood"),
                     column("AIC", "aic"), column("BIC", "bic"), column("SABIC", "sabic"),
                     column("ICL", "icl"), column("Entropy", "entropy"),
                     column("Smallest class", "smallest_share", "percent"),
                     column("Change, finer rule", "quadrature_change"),
                     column("Converged", "converged", "logical"),
                     column("Boundary", "random_boundary", "logical"))),
    assignments = list(
      title = "Class assignments",
      display = list(column(id, id, "text"), column("Class", "class", "label"),
                     column("Probability", "probability"))),
    random_effects = list(
      title = "Predicted random effects (most likely class)",
      display = c(list(column(id, id, "text"), column("Class", "class", "label")),
                  lapply(colnames(x$spec$random_design), function(term) {
                    column(.latents_label(term), term)
                  }))),
    trajectories = list(
      title = sprintf("Class trajectories (%s%% CI)", percent),
      display = c(list(column("Class", "class", "label"),
                       column(names(table)[2L], names(table)[2L])), part,
                  list(column("Linear predictor", "linear_predictor"),
                       interval("linear_predictor"), column("Response", "response"),
                       column("Marginal response", "marginal_response")))),
    starts = list(title = "Starts", display = NULL),
    residual_variances = list(
      title = sprintf("%s by occasion (%s%% CI)",
                      if (.gi_normal(x$spec$family)) "Residual variances" else
                        "Dispersions", percent),
      display = list(column("Class", "class", "label"),
                     column(x$spec$occasion_time, x$spec$occasion_time),
                     column("Observations", "n_observations", "integer"),
                     column("Estimate", "estimate"), interval("estimate"))))
  table <- .latents_table(table, level, plan$title, plan$display)
  if (identical(what, "fit")) attr(table, "card") <- TRUE
  if (what %in% c("random", "residual_variances")) {
    attr(table, "marks") <- ifelse(table$boundary, "  boundary: no interval", "")
  }
  table
}

#' @noRd
#' @export
get_results.latents_growth_integrated <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = NULL, time = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A growth mixture's tables take `level`, `vcov_type` and `time`."))
  what <- .multilpa_match_table(what, .gi_tables(x))
  .mixture_require_level(level)
  if (identical(what, "all")) {
    return(.latents_relabel(stats::setNames(lapply(.gi_tables(x), function(w) {
      .gi_table(x, w, level, vcov_type, time)
    }), .gi_tables(x)), x))
  }
  .latents_relabel(.gi_table(x, what, level, vcov_type, time), x, what)
}

#' @noRd
#' @param row.names,optional Unused; for the generic.
#' @export
as.data.frame.latents_growth_integrated <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "coefficients", ...) {
  .latents_unrounded(get_results.latents_growth_integrated(x, what = what, ...))
}

#' @noRd
#' @export
print.latents_growth_integrated <- function(x, digits = 4L, ...) {
  fit <- .gi_fit_table(x)
  cat(sprintf("Growth mixture model of a %s outcome\n",
              gsub("_", " ", x$spec$family, fixed = TRUE)))
  cat(sprintf("  %d classes, %d persons, %d observations\n", fit$n_classes,
              fit$n_persons, fit$n_observations))
  random <- paste("random", .growth_random_description(x$spec))
  cat(sprintf(paste0("  %s%s, covariance %s; ", if (.gi_monte_carlo(x$spec))
    "adaptive Monte Carlo integration, %d draws\n" else
      "adaptive quadrature, %d points per effect\n"),
              toupper(substr(random, 1L, 1L)), substring(random, 2L),
              if (identical(fit$random_covariance, "equal")) "shared across classes" else
                "class-specific", fit$integration_points))
  cat(sprintf("  Log likelihood %.3f, BIC %.2f, entropy %.2f, %s\n", fit$log_likelihood,
              fit$bic, fit$entropy, if (fit$converged) "converged" else "NOT converged"))
  .latents_print_defaults(x)
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nMore: get_results(x, \"random\"), plot(x), summary(x)\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_growth_integrated <- function(object, level = 0.95, vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- c("fit", "classes", "coefficients", "random",
              if (.growth_is_occasion(object$spec)) "residual_variances", "membership")
  structure(.latents_relabel(stats::setNames(lapply(tables, function(w) {
    .gi_table(object, w, level, vcov_type)
  }), tables), object), class = "summary_latents_growth_mixture")
}

#' @noRd
#' @param object A `latents_growth_integrated` fit.
#' @export
coef.latents_growth_integrated <- function(object, ...) .gi_pack(object$spec, object$params)

#' @noRd
#' @param type As `vcov_type`.
#' @export
vcov.latents_growth_integrated <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .gi_resolve_inference(object, type)$vcov
}

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @export
confint.latents_growth_integrated <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the covariance stored with the fit; for another, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  inference <- .gi_resolve_inference(object)
  table <- .inference_wald(unname(inference$theta),
                           sqrt(pmax(diag(inference$vcov), 0)), level)
  out <- data.frame(parameter = names(inference$theta),
                    table[c("estimate", "conf_low", "conf_high")],
                    stringsAsFactors = FALSE)
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, names(inference$theta)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
logLik.latents_growth_integrated <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = nobs(object), class = "logLik")
}

#' @noRd
#' @export
nobs.latents_growth_integrated <- function(object, ...) object$spec$n_groups

#' One row per class: share, label, colour, line type and shape
#'
#' The growth mixture's key (`.growth_class_key()`), from this fit's
#' posteriors.
#' @noRd
.gi_class_key <- function(x) {
  share <- colMeans(x$evaluation$posterior)
  n_classes <- length(share)
  ordering <- order(-share, seq_len(n_classes))
  rank <- integer(n_classes)
  rank[ordering] <- seq_len(n_classes)
  label <- sprintf("%s (%s)",
                   .latents_names(x, "profiles", sprintf("Class %d", seq_len(n_classes))),
                   .gg_percent(share))
  data.frame(class = paste0("class_", seq_len(n_classes)), rank = rank, share = share,
             label = factor(label, levels = label[ordering]),
             colour = .latents_colours(x, "profiles",
                                       rep_len(.gg_class_palette, n_classes)[rank]),
             linetype = rep_len(c("solid", "dashed", "dotdash", "longdash", "twodash",
                                  "dotted"), n_classes)[rank],
             shape = rep_len(.gg_shapes, n_classes)[rank],
             stringsAsFactors = FALSE)
}

#' @noRd
#' @param what `"trajectories"` (default), each class's mean outcome over
#'   time at the random effects' mean, or `"coefficients"`, the estimates
#'   with their intervals.
#' @param time The time variable to draw along; the first numeric one of the
#'   model by default.
#' @param level Confidence level of the coefficient intervals.
#' @param main,subtitle Titles; defaults describe the view.
#' @export
plot.latents_growth_integrated <- function(x, what = c("trajectories", "coefficients"),
                                           time = NULL, level = 0.95, main = NULL,
                                           subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  what <- .latents_match_formal(what)
  .mixture_require_level(level)
  key <- .gi_class_key(x)
  if (identical(what, "coefficients")) {
    table <- as.data.frame(get_results(.latents_unlabelled(x), "coefficients", level = level))
    # A two-part fit's panels are of a part and a term: the binary part's
    # panels come first, and no two parts share one.
    if (.tp_is(x$spec)) {
      table$term <- sprintf("%s part: %s", ifelse(table$part == "binary", "Binary",
                                                  "Continuous"), table$term)
    }
    # An estimate on a bound has no interval to draw.
    return(.growth_plot_coefficients(x, key, level, main, subtitle,
                                     table = subset(table, !is.na(std_error))))
  }
  if (.tp_is(x$spec)) return(.tp_plot_trajectories(x, key, time, level, main, subtitle))
  table <- as.data.frame(.gi_trajectory_table(x, level, .gi_resolve_inference(x), time))
  names(table)[2L] <- "trajectory_time"
  table$class_label <- key$label[match(table$class, key$class)]
  # Classes differ in colour and in line type, so the plot reads without colour.
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, response, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    .growth_scales(key, legend = TRUE) +
    ggplot2::labs(x = .growth_time_variable(x, time),
                  y = switch(x$spec$family,
                             binomial = "Probability",
                             ordinal = "Expected category (1 to C)",
                             censored_normal = "Latent mean",
                             "Expected count"),
                  colour = "Class", linetype = "Class") +
    .gg_titles(main, subtitle, "Class trajectories",
               "Mean outcome of each class at the random effects' mean") +
    ggplot2::theme_minimal(base_size = 12)
}

#' Predictions from a growth mixture with integrated random effects
#'
#' The types of the Gaussian growth mixture's `predict()`, with the mean of
#' the outcome taken over the random effects by quadrature, since the mean
#' at the random effects' mean is not the mean of a non-Gaussian outcome.
#'
#' @param object A `latents_growth_integrated` fit.
#' @param newdata `NULL` for the fitted rows, or a data frame with the
#'   predictors and `id` (and the outcome, for the types that condition on
#'   it); every person in it is a new person.
#' @param type `"response"`: each row's mean outcome, over the classes'
#'   prior probabilities and the random effects. `"class_response"`: the
#'   same per class, with the `prior`. `"posterior"`: each person's most
#'   likely class and class posteriors given the outcomes.
#'   `"conditional"`: each row's mean outcome given the person's outcomes
#'   (over the class posteriors and the posterior of the random effects).
#'   `"class_conditional"`: the same per class, with the `posterior`.
#'   `"random_effects"`: each person's posterior mean of the random effects
#'   in every class.
#' @param ... Unused.
#' @return A data frame: `row` and `fitted` (`"response"`, `"conditional"`);
#'   `row`, `class`, `prior` or `posterior`, `fitted` (the class types); one
#'   row per person with `class`, `probability` and a `posterior_class_k`
#'   per class (`"posterior"`); one row per person and class with
#'   `posterior` and a column per random effect (`"random_effects"`). The
#'   mean is a probability (binomial), an expected category score (ordinal),
#'   an expected count (zero inflation included) or the latent mean
#'   (censored normal).
#' @noRd
#' @export
predict.latents_growth_integrated <- function(object, newdata = NULL,
                                              type = c("response", "class_response",
                                                       "posterior", "conditional",
                                                       "class_conditional",
                                                       "random_effects"), ...) {
  type <- .latents_match_formal(type)
  .latents_warn_unused_arguments(list(...), "predict()",
    "A growth mixture prediction takes `newdata` and `type`.")
  conditions <- type %in% c("posterior", "conditional", "class_conditional",
                            "random_effects")
  params <- object$params
  spec <- if (is.null(newdata)) object$spec else .gi_new_spec(object, newdata, conditions)
  k <- spec$n_classes
  classes <- paste0("class_", seq_len(k))
  person <- spec$group_index
  inflation <- .gi_inflation_of(spec, params, spec$n)
  if (!conditions) {
    means <- .gi_marginal_response(spec, params, .mixture_linear_predictors(spec, params),
                                   spec$random_design, inflation)
    priors <- exp(.mixture_log_softmax(spec$w, params$gamma))[person, , drop = FALSE]
    if (identical(type, "response")) {
      return(data.frame(row = spec$kept_rows, fitted = rowSums(priors * means)))
    }
    return(data.frame(row = rep(spec$kept_rows, k), class = rep(classes, each = spec$n),
                      prior = as.vector(priors), fitted = as.vector(means),
                      stringsAsFactors = FALSE))
  }
  nodes <- if (is.null(newdata)) object$nodes else .gi_locate(spec, params)
  evaluation <- if (is.null(newdata)) object$evaluation else
    .gi_evaluate(spec, params, nodes)
  if (identical(type, "posterior")) {
    return(.gi_assignment_table(list(spec = spec, evaluation = evaluation)))
  }
  posterior <- evaluation$posterior
  n_nodes <- ncol(nodes$log_weight)
  if (identical(type, "random_effects")) {
    terms <- colnames(spec$random_design)
    out <- data.frame(id = rep(spec$group_levels, k),
                      class = rep(classes, each = spec$n_groups),
                      posterior = as.vector(posterior),
                      do.call(rbind, .gi_posterior_effects(spec, params, nodes, evaluation)),
                      stringsAsFactors = FALSE)
    names(out) <- c(.mixture_output_identifiers(spec)$id, "class", "posterior", terms)
    return(out)
  }
  # A row's mean under class k given the person's outcomes: the response at
  # every node, weighted by the person's node posterior in that class.
  eta <- .gi_node_predictors(spec, params, nodes)$eta
  own <- vapply(seq_len(k), function(j) {
    at_nodes <- .gi_class_response(spec, params, j, matrix(eta[, j], spec$n, n_nodes),
                                   inflation[, j])
    rowSums(at_nodes * evaluation$node_posterior[[j]][person, , drop = FALSE])
  }, numeric(spec$n)) |> matrix(spec$n, k)
  row_posterior <- posterior[person, , drop = FALSE]
  if (identical(type, "conditional")) {
    return(data.frame(row = spec$kept_rows, fitted = rowSums(row_posterior * own)))
  }
  data.frame(row = rep(spec$kept_rows, k), class = rep(classes, each = spec$n),
             posterior = as.vector(row_posterior), fitted = as.vector(own),
             stringsAsFactors = FALSE)
}

#' The fitted specification rebuilt on new persons
#' @param object The fit.
#' @param newdata Rows with the predictors and `id`.
#' @param with_response Whether the outcome must be present.
#' @return An integrated specification.
#' @noRd
.gi_new_spec <- function(object, newdata, with_response) {
  spec <- object$spec
  new <- .growth_new_spec(object, newdata, with_response)
  carried <- c("random_covariance", "random_diagonal", "n_random", "integration_points",
               "rule", "integrated")
  new[carried] <- spec[carried]
  new
}

#' Each person's posterior mean of the random effects in every class
#' @return A list of K persons-by-q matrices of b = L u.
#' @noRd
.gi_posterior_effects <- function(spec, params, nodes, evaluation) {
  n_persons <- spec$n_groups
  q <- spec$n_random
  factors <- .gi_factors(spec, params)
  lapply(seq_len(spec$n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    weights <- evaluation$node_posterior[[k]]
    u <- vapply(seq_len(q), function(a) {
      rowSums(weights * nodes$u[[a]][rows, , drop = FALSE])
    }, numeric(n_persons))
    matrix(u, n_persons, q) %*% t(factors[[k]])
  })
}
