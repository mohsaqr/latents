# Growth mixture models of binary, ordinal, count, censored and proportion
# outcomes: mixture_regression(random =) with a family other than "gaussian".
#
# Within class k, person i's outcomes y_ij have the class's regression family
# (logit or probit, cumulative logit or probit, Poisson, negative binomial,
# zero-inflated, censored normal, beta) with linear predictor
#
#   eta_ijk = x_ij' beta_k + c_ij' beta_c + z_ij' b_i,   b_i ~ N(0, G_k),
#
# so the class density of person i is the integral over b_i of the product of
# the row densities (Muthen and Shedden, 1999; Muthen, 2004; Proust-Lima,
# Philipps and Liquet, 2017). With b = L_k u, u ~ N(0, I) and L_k the Cholesky
# factor of G_k, the integral is taken by adaptive Gauss-Hermite quadrature
# (R/quadrature-multi.R): each person's nodes sit at the mode of its class
# posterior of u and are spread by the inverse curvature there.
#
# The function maximized is the adaptive log likelihood itself: the nodes are
# placed afresh at every evaluation (lme4's and GLMMadaptive's objective),
# so the estimate is a stationary point of one function. The quasi-Newton
# search takes as its gradient the score at those nodes held fixed: analytic
# in every coordinate that enters the linear predictor (the coefficients and
# the Cholesky factors: d eta / d L_k = z u'), by Fisher's identity the node-
# and class-posterior-weighted derivative of the row densities, with the few
# family coordinates (thresholds, dispersions, inflation, residual variances)
# from analytic row scores. That score is the gradient of the integral, and
# differs from the gradient of the adaptive rule by the derivative of the
# quadrature error in the node placement: nothing at fifteen points, a great
# deal at three (1000 persons with two Bernoulli outcomes: the score vanished
# at a random-intercept standard deviation of 1.992, where the adaptive
# three-point likelihood had a slope of -31.6 in its log and its maximum at
# 1.687; review 2026-12-12). Convergence is therefore judged on the gradient
# of the adaptive log likelihood by differences, and the search continued
# with it where needed (.gi_maximize()). Standard errors are the inverse of
# the numerical Jacobian of the score with the nodes re-placed at every
# differenced point, through the inference service.
#
# Starting values come from the latent class growth model of the same family
# (mixture_regression() without `random`): its distinct maxima, each given a
# small random-effect covariance, are refined, and the highest log likelihood
# is reported.
#
# References:
#   Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#     outcomes using the EM algorithm. Biometrics, 55, 463-469.
#   Muthen, B. (2004). Latent variable analysis: Growth mixture modeling and
#     related techniques for longitudinal data. In D. Kaplan (Ed.), Handbook
#     of quantitative methodology for the social sciences (pp. 345-368). Sage.
#   Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#     log-likelihood function in the nonlinear mixed-effects model. Journal
#     of Computational and Graphical Statistics, 4, 12-35.
#   Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#     mixed models using latent classes and latent processes: The R package
#     lcmm. Journal of Statistical Software, 78(2), 1-56.

#' Families whose growth mixture integrates the random effects numerically
#' @noRd
.gi_families <- function() {
  c("binomial", "poisson", "negative_binomial", "zero_inflated_poisson",
    "zero_inflated_negative_binomial", "ordinal", "censored_normal", "two_part", "beta")
}

#' Default number of quadrature points per random effect
#'
#' Fifteen for one random effect (Mplus's default), eleven for two (121
#' nodes) and seven for three (343): adaptive placement makes the error fall
#' geometrically with the points, and `get_results(fit, "fit")` reports the
#' change of the log likelihood under a finer rule, which the fit warns about
#' above `.gi_quadrature_tolerance()`.
#' @param n_random Number of random effects.
#' @noRd
.gi_default_points <- function(n_random) c(15L, 11L, 7L)[n_random]

#' The integration rule `integration_points` asks for
#'
#' `NULL` or a whole number from 3 to 50 is a product Gauss-Hermite rule of
#' that many points per random effect. `"montecarlo"` is a Monte Carlo rule
#' of `.gi_monte_carlo_draws()` draws, and `c(montecarlo = n)` one of `n`
#' draws (Mplus's `INTEGRATION = MONTECARLO (n)`): an even number, since the
#' draws are antithetic (`.agh_rule_monte_carlo()`).
#' @param integration_points The argument of [mixture_regression()].
#' @return A list with `method` (`"gauss_hermite"` or `"montecarlo"`) and
#'   `points` (`NULL` for the default of a product rule); raises
#'   `latents_bad_argument`.
#' @noRd
.gi_integration <- function(integration_points) {
  bad <- function() {
    stop(errorCondition(paste(
      "`integration_points` must be NULL, a single whole number from 3 to 50",
      "(Gauss-Hermite points per random effect), \"montecarlo\", or",
      "c(montecarlo = n) with n an even whole number of draws from 20 to 100000."),
      class = "latents_bad_argument", call = NULL))
  }
  if (is.null(integration_points)) return(list(method = "gauss_hermite", points = NULL))
  if (length(integration_points) != 1L || is.na(integration_points)) bad()
  if (is.character(integration_points)) {
    if (!identical(unname(integration_points), "montecarlo")) bad()
    return(list(method = "montecarlo", points = .gi_monte_carlo_draws()))
  }
  if (!is.numeric(integration_points) || !is.finite(integration_points) ||
      integration_points != round(integration_points)) bad()
  if (identical(names(integration_points), "montecarlo")) {
    if (integration_points < 20 || integration_points > 1e5 ||
        integration_points %% 2 != 0) bad()
    return(list(method = "montecarlo", points = as.integer(integration_points)))
  }
  # Three is the fewest for which the score at the nodes is a usable
  # search gradient (one node, the Laplace approximation, has no curvature
  # of the integrand in it); a coarse rule is warned about after the fit.
  if (!is.null(names(integration_points)) || integration_points < 3 ||
      integration_points > 50) bad()
  list(method = "gauss_hermite", points = as.integer(integration_points))
}

#' Default number of draws of a Monte Carlo rule
#'
#' 500, Mplus's default for `INTEGRATION = MONTECARLO`. The fit reports the
#' Monte Carlo standard error of its log likelihood (`integration_se`).
#' @noRd
.gi_monte_carlo_draws <- function() 500L

#' The seed of a Monte Carlo rule in a fit without a seed
#' @noRd
.gi_monte_carlo_seed <- function() 20261220L

#' Largest number of nodes of a product rule beyond three dimensions
#' @noRd
.gi_product_nodes <- function() 20000L

#' The points per random effect of a product Gauss-Hermite rule
#'
#' One to three random effects have a default (`.gi_default_points()`). A
#' product rule in more dimensions is taken only at a stated number of points
#' and up to `.gi_product_nodes()` nodes: it grows as `points^q`, and the
#' Monte Carlo rule is the one for those dimensions.
#' @param points The points asked for, or `NULL`.
#' @param n_random Number of random effects.
#' @return The points per random effect; raises `latents_bad_argument`.
#' @noRd
.gi_product_points <- function(points, n_random) {
  if (n_random <= 3L) return(as.integer(points %||% .gi_default_points(n_random)))
  if (is.null(points)) {
    stop(errorCondition(sprintf(paste(
      "%d random effects: there is no default Gauss-Hermite rule beyond three.",
      "Set `integration_points = \"montecarlo\"` (or `c(montecarlo = n)` for n",
      "draws), or a number of Gauss-Hermite points per random effect."), n_random),
      class = "latents_bad_argument", call = NULL))
  }
  if (points^n_random > .gi_product_nodes()) {
    stop(errorCondition(sprintf(paste(
      "%d Gauss-Hermite points for each of %d random effects are %.0f nodes, more",
      "than the %d a product rule is taken at. Use fewer points, or",
      "`integration_points = \"montecarlo\"`."), points, n_random, points^n_random,
      .gi_product_nodes()), class = "latents_bad_argument", call = NULL))
  }
  as.integer(points)
}

#' Whether a specification integrates by Monte Carlo
#' @noRd
.gi_monte_carlo <- function(spec) identical(spec$rule$method, "montecarlo")

#' Refuse what the integrated growth mixture does not cover
#' @return `NULL`, invisibly; raises `latents_bad_argument` or
#'   `latents_unsupported_weights`.
#' @noRd
.gi_check_arguments <- function(family, random_covariance, cluster, weights,
                                known_class, residual_correlation, constraints,
                                integration_points) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!family %in% .gi_families()) {
    bad(sprintf(paste(
      "Random effects within classes are not implemented for `family = \"%s\"`;",
      "they are for the gaussian, binomial, poisson, negative binomial,",
      "zero-inflated, ordinal, censored normal and beta families."), family))
  }
  refused <- c(
    cluster = !is.null(cluster), known_class = !is.null(known_class),
    residual_correlation = !identical(residual_correlation, "none"),
    constraints = !is.null(constraints),
    `random_covariance = "proportional"` = identical(random_covariance, "proportional"))
  if (any(refused)) {
    bad(sprintf(paste(
      "A growth mixture of a %s outcome integrates its random effects",
      "numerically and does not take %s; these need the gaussian family."),
      family, paste0("`", names(refused)[refused], "`", collapse = ", ")))
  }
  if (!is.null(weights)) {
    .latents_refuse_weights(sprintf("a growth mixture of a %s outcome", family))
  }
  .gi_integration(integration_points)
  invisible(NULL)
}

#' The specification of an integrated growth mixture
#'
#' @param spec The regression specification with `random_design` (and, for
#'   occasion variances, `occasion_index`).
#' @param random_covariance,random_diagonal As in [mixture_regression()].
#' @param integration_points Points per random effect, a Monte Carlo rule
#'   (`.gi_integration()`), or `NULL`.
#' @param seed The fit's seed, from which a Monte Carlo rule is drawn.
#' @return `spec` with `random_covariance`, `random_diagonal`, `n_random`,
#'   `integration_points` and `rule`; with a Monte Carlo rule also
#'   `integration_seed`.
#' @noRd
.gi_spec <- function(spec, random_covariance, random_diagonal, integration_points,
                     seed = NULL) {
  n_random <- ncol(spec$random_design)
  if (n_random < 1L) {
    stop(errorCondition(paste(
      "`random` has no terms (`~ 0`): a growth mixture needs at least one random",
      "effect. Leave `random` out for a latent class growth model."),
      class = "latents_bad_argument", call = NULL))
  }
  if (.growth_is_occasion(spec) &&
      !(.gi_normal(spec$family) || .mixture_overdispersed(spec$family))) {
    stop(errorCondition(paste(
      "Occasion-specific variances need a family with a variance or a dispersion:",
      "the censored normal or negative binomial families."),
      class = "latents_bad_argument", call = NULL))
  }
  spec$random_covariance <- random_covariance
  spec$random_diagonal <- random_diagonal
  spec$n_random <- n_random
  integration <- .gi_integration(integration_points)
  if (identical(integration$method, "montecarlo")) {
    # The draws are the fit's own: a function of its seed, or of a fixed one.
    spec$integration_points <- integration$points
    spec$integration_seed <- as.integer(seed %||% .gi_monte_carlo_seed())
    spec$rule <- .agh_rule_monte_carlo(integration$points, n_random, spec$integration_seed,
                                       n_sets = spec$n_groups)
  } else {
    spec$integration_points <- .gi_product_points(integration$points, n_random)
    spec$rule <- .agh_rule(spec$integration_points, n_random)
  }
  spec$integrated <- TRUE
  spec
}

#' Whether one row per person identifies a random intercept
#'
#' A count does: one Poisson (or negative binomial, or zero-inflated) count
#' per person with a normal random intercept is the Poisson log-normal
#' model, overdispersed by mu^2 (exp(sigma^2) - 1), and a binomial count of
#' more than one trial is overdispersed likewise. A Gaussian or censored
#' normal outcome is not (the variance adds to the residual's), and neither
#' is a binary or ordinal one (it rescales the link).
#' @param spec The regression specification.
#' @param carrying Which rows have positive weight.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gi_singleton_identified <- function(spec, carrying) {
  family <- spec$family %||% "gaussian"
  family %in% c("poisson", "negative_binomial", "zero_inflated_poisson",
                "zero_inflated_negative_binomial") ||
    (identical(family, "binomial") && any(spec$trials[carrying] > 1))
}

#' Check that the random design identifies the covariance components
#'
#' The Gaussian growth mixture's structural check
#' (`.growth_check_covariance_design()`): two random design columns that are
#' multiples of each other, say, give covariance entries no data can tell
#' apart. The censored normal has the Gaussian residual variance (or occasion
#' variances) and is checked with it; the other families have none.
#' @param spec The integrated specification.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @noRd
.gi_check_covariance_design <- function(spec) {
  if (.tp_is(spec)) return(.tp_check_covariance_design(spec))
  .growth_check_covariance_design(spec, residual = .gi_normal(spec$family))
}

#' The specification with every row repeated once per quadrature node
#'
#' Row j of node m is row `(m - 1) n + j`, so a rows-by-nodes matrix read by
#' column is in this order.
#' @param spec The integrated specification.
#' @param n_nodes Number of nodes.
#' @noRd
.gi_expand <- function(spec, n_nodes) {
  if (n_nodes == 1L) return(spec)
  rows <- rep(seq_len(spec$n), n_nodes)
  out <- spec
  by_row <- function(value) if (length(value) == spec$n) value[rows] else value
  out$y <- spec$y[rows]
  out$trials <- by_row(spec$trials)
  out$log_normalizer <- by_row(spec$log_normalizer)
  if (!is.null(spec$inflation_x)) out$inflation_x <- spec$inflation_x[rows, , drop = FALSE]
  if (!is.null(spec$occasion_index)) out$occasion_index <- spec$occasion_index[rows]
  # A two-part outcome's rows: which part, and the Jacobian of the log.
  if (!is.null(spec$part_binary)) out$part_binary <- spec$part_binary[rows]
  if (!is.null(spec$jacobian)) out$jacobian <- spec$jacobian[rows]
  out$n <- length(rows)
  out
}

#' The specification the packing of the base parameters reads
#'
#' Occasion variances are packed apart; the base packing sees one shared
#' variance, whose coordinate is then dropped.
#' @noRd
.gi_pack_spec <- function(spec) {
  if (.growth_is_occasion(spec)) spec$variance <- "equal"
  # A two-part outcome packs its residual variance as the censored normal's.
  if (.tp_is(spec)) spec$family <- "censored_normal"
  spec
}

#' Variances or dispersions of every row and class
#' @param spec The (expanded) specification.
#' @param params The parameter list.
#' @param eta Rows-by-classes linear predictors, for the shape.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_dispersion <- function(spec, params, eta) {
  if (.growth_is_occasion(spec)) {
    return(params$occasion_variance[spec$occasion_index, , drop = FALSE])
  }
  matrix(params$sigma2, nrow(eta), ncol(eta), byrow = TRUE)
}

#' Censored-normal (Tobit) log density and derivatives with row variances
#'
#' As `.mixture_censored_pieces()`, with a variance per row and class.
#' @return A list of rows-by-classes matrices `log_density`, `gradient` and
#'   `weight` (minus the second derivative in eta).
#' @references Tobin, J. (1958). Estimation of relationships for limited
#'   dependent variables. Econometrica, 26(1), 24-36.
#' @noRd
.gi_censored <- function(spec, params, eta, derivatives = TRUE) {
  sigma <- sqrt(.gi_dispersion(spec, params, eta))
  y <- matrix(spec$y, nrow(eta), ncol(eta))
  standardized <- (y - eta) / sigma
  out <- list(log_density = -0.5 * log(2 * pi) - log(sigma) - standardized^2 / 2,
              gradient = standardized / sigma, weight = 1 / sigma^2)
  sides <- list(list(rows = spec$y <= spec$bounds[["lower"]], sign = -1,
                     point = function(rows) (spec$bounds[["lower"]] -
                                               eta[rows, , drop = FALSE]) /
                       sigma[rows, , drop = FALSE]),
                list(rows = spec$y >= spec$bounds[["upper"]], sign = 1,
                     point = function(rows) (eta[rows, , drop = FALSE] -
                                               spec$bounds[["upper"]]) /
                       sigma[rows, , drop = FALSE]))
  Reduce(function(pieces, side) {
    rows <- side$rows
    if (!any(rows)) return(pieces)
    a <- side$point(rows)
    pieces$log_density[rows, ] <- stats::pnorm(a, log.p = TRUE)
    if (derivatives) {
      s <- sigma[rows, , drop = FALSE]
      excess <- .mixture_mills_excess(a)
      mills <- excess - a
      pieces$gradient[rows, ] <- side$sign * mills / s
      pieces$weight[rows, ] <- mills * excess / s^2
    }
    pieces
  }, sides, out)
}

#' Log density of the count part with row dispersions
#'
#' The Poisson and negative binomial densities of the regression mixture,
#' and where the mean exp(eta) leaves the range of a double their own stable
#' forms in eta: y eta - exp(eta) - log y! below eta = -30, where the mean is
#' below 1e-13 and `dpois()` would take the log of a rounded mean (-Inf for a
#' positive count once the mean underflows); and for the negative binomial
#' beyond |eta| = 700, with r = 1 / alpha and s = log(r + exp(eta)) by
#' log-sum-exp, log Gamma(y + r) - log Gamma(r) - log y! + y (eta - s) +
#' r (log r - s). A quadrature node can sit at such a predictor while the
#' search is far from the maximum; its density is small, not impossible.
#' @noRd
.gi_count_log_density <- function(spec, params, eta) {
  y <- matrix(spec$y, nrow(eta), ncol(eta))
  if (.mixture_overdispersed(spec$family)) {
    alpha <- .gi_dispersion(spec, params, eta)
    extreme <- is.finite(eta) & abs(eta) > 700
    inside <- eta
    inside[extreme] <- 0
    out <- .mixture_negative_binomial_log_density(spec$y, exp(inside), alpha)
    if (any(extreme)) {
      size <- 1 / alpha[extreme]
      at <- eta[extreme]
      count <- y[extreme]
      total <- pmax(log(size), at) + log1p(exp(-abs(at - log(size))))
      out[extreme] <- lgamma(count + size) - lgamma(size) - lgamma(count + 1) +
        count * (at - total) + size * (log(size) - total)
    }
    return(out)
  }
  out <- matrix(stats::dpois(spec$y, exp(eta), log = TRUE), nrow(eta), ncol(eta))
  small <- is.finite(eta) & eta < -30
  out[small] <- (y * eta - exp(eta) - lgamma(y + 1))[small]
  out
}

#' Zero-inflation logits of every row and class
#' @return A rows-by-classes matrix, the shape of `eta`.
#' @noRd
.gi_inflation_logits <- function(spec, params, eta) {
  if (.mixture_inflation_regressed(spec)) return(.mixture_inflation_logits(spec, params))
  matrix(stats::qlogis(params$inflation), nrow(eta), ncol(eta), byrow = TRUE)
}

#' Zero-inflated log density and the share of the count state, in logs
#'
#' With a the inflation logit, log pi = log F(a) and log(1 - pi) = log F(-a)
#' from `plogis(log.p = TRUE)`: a positive count has log(1 - pi) + log f(y),
#' finite however large a is, and a zero the log-sum-exp of log pi and
#' log(1 - pi) + log f(0). `count_state` is the posterior probability that
#' the row came from the count part (1 for a positive count).
#' @return A list of rows-by-classes matrices `log_density`, `count_state`
#'   and `probability` (pi).
#' @references Lambert, D. (1992). Zero-inflated Poisson regression, with an
#'   application to defects in manufacturing. Technometrics, 34(1), 1-14.
#' @noRd
.gi_zero_inflated <- function(spec, params, eta) {
  logit <- .gi_inflation_logits(spec, params, eta)
  log_structural <- stats::plogis(logit, log.p = TRUE)
  log_count <- stats::plogis(-logit, log.p = TRUE) + .gi_count_log_density(spec, params, eta)
  zero <- matrix(spec$y == 0, nrow(eta), ncol(eta))
  top <- pmax(log_structural, log_count)
  either <- top + log(exp(log_structural - top) + exp(log_count - top))
  either[top == -Inf] <- -Inf
  count_state <- exp(log_count - either)
  count_state[!zero | either == -Inf] <- 1
  list(log_density = ifelse(zero, either, log_count), count_state = count_state,
       probability = stats::plogis(logit))
}

#' Row log densities at given linear predictors
#' @param spec The (expanded) specification.
#' @param params The parameter list.
#' @param eta Rows-by-classes linear predictors, random effects included.
#' @return A rows-by-classes matrix.
#' @noRd
.gi_log_density <- function(spec, params, eta) {
  y <- spec$y
  switch(spec$family,
    binomial = if (.mixture_probit(spec)) {
      .mixture_probit_pieces(y, spec$trials, eta, derivatives = FALSE)$log_density +
        spec$log_normalizer
    } else y * eta - spec$trials * .mixture_log1pexp(eta) + spec$log_normalizer,
    poisson = ,
    negative_binomial = .gi_count_log_density(spec, params, eta),
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = .gi_zero_inflated(spec, params, eta)$log_density,
    ordinal = .gi_ordinal_log_density(spec, params, eta),
    censored_normal = .gi_censored(spec, params, eta, derivatives = FALSE)$log_density,
    beta = .gi_beta(spec, params, eta, derivatives = FALSE)$log_density,
    two_part = .tp_log_density(spec, params, eta))
}

#' Largest logit of a beta mean the row derivatives are evaluated at
#'
#' At a logit of -300 the mean is 5e-131 and the first shape of a precision
#' of order one about as small: its digamma and trigamma, of the order of the
#' inverse shape and its square, are still doubles, and so are their products
#' with the mean. Beyond, the trigamma overflows against a squared mean that
#' underflows. A proportion recorded to fifteen digits has a logit within 35,
#' so a node out there has no weight; it keeps the density and derivatives
#' of the bound.
#' @noRd
.gi_beta_extreme_logit <- function() 300

#' Beta log density and its derivatives in the linear predictor
#'
#' `.mixture_beta_pieces()` at the nodes, with what the mode search of the
#' random effects needs besides. The log density of a beta outcome is not
#' concave in the logit of its mean: with m = mu (1 - mu) and g its first
#' derivative, the second is (1 - 2 mu) g - w, where w = phi^2 m^2
#' (trigamma(mu phi) + trigamma((1 - mu) phi)) is the expected information.
#' It is positive for an outcome far enough in the tail the mean is not on
#' (g and 1 - 2 mu of one sign, and w small). The mode search takes Newton
#' steps with minus that second derivative, `curvature`, and where a person's
#' sum of them (with the prior's identity) is not positive definite, with
#' the expected information `weight`, which always is (`.agh_mode()`).
#' @inheritParams .gi_log_density
#' @param derivatives Whether to compute the derivatives too.
#' @return A list of rows-by-classes matrices: `log_density` and, with
#'   `derivatives`, `gradient`, `weight`, `curvature` and
#'   `score_log_precision`.
#' @references Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for
#'   modelling rates and proportions. Journal of Applied Statistics, 31,
#'   799-815.
#' @noRd
.gi_beta <- function(spec, params, eta, derivatives = TRUE) {
  bound <- .gi_beta_extreme_logit()
  eta <- pmin(pmax(eta, -bound), bound)
  pieces <- .mixture_beta_pieces(spec$y, eta, params$sigma2, derivatives = derivatives)
  if (!derivatives) return(pieces)
  # 1 - 2 mu, each half from its own tail.
  pieces$curvature <- pieces$weight -
    (stats::plogis(-eta) - stats::plogis(eta)) * pieces$gradient
  pieces
}

#' Mean and variance of a standard normal truncated to a short interval
#'
#' By the ten-node Gauss-Legendre rule of `.probit_log_interval()`, about the
#' interval's centre, so an interval of width 1e-20 has its mean at the
#' centre and a variance of the order of the width squared instead of the
#' ratio of two rounded differences. The interval is given by its lower
#' bound and its width, which stays positive where the two bounds round to
#' one number.
#' @param lower Finite lower bounds.
#' @param width Positive widths.
#' @return A list of `mean`, `variance` and `log_probability`, one per
#'   interval.
#' @noRd
.gi_truncated_moments <- function(lower, width) {
  half <- width / 2
  centre <- lower + half
  rule <- .probit_interval_rule
  log_terms <- stats::dnorm(outer(centre, rep(1, length(rule$nodes))) +
                              outer(half, rule$nodes), log = TRUE) +
    matrix(log(rule$weights), length(lower), length(rule$nodes), byrow = TRUE)
  total <- .latents_log_sum_exp(log_terms)
  weights <- exp(log_terms - total)
  offset <- drop(weights %*% rule$nodes)
  spread <- drop(weights %*% rule$nodes^2) - offset^2
  list(mean = centre + half * offset, variance = half^2 * pmax(spread, 0),
       log_probability = log(half) + total)
}

#' Which probit intervals are short: the ordinal engine's rule, by the width
#' @param bounds From `.ordinal_bounds()`.
#' @noRd
.gi_short_interval <- function(bounds) {
  is.finite(bounds$upper) & is.finite(bounds$lower) & bounds$gap > 0 &
    bounds$gap * (1 + pmax(abs(bounds$upper), abs(bounds$lower))) <= 1
}

#' Ordinal row log probabilities
#'
#' `.ordinal_log_density()`, and under the probit link a short interval by
#' its width: two thresholds 1e-20 apart less a linear predictor of 2 are one
#' number, which has no probability, while their interval has.
#' @inheritParams .gi_log_density
#' @return A rows-by-classes matrix.
#' @noRd
.gi_ordinal_log_density <- function(spec, params, eta) {
  out <- .ordinal_log_density(spec, params, eta)
  if (!.mixture_probit(spec)) return(out)
  bounds <- .ordinal_bounds(spec, params, eta)
  short <- .gi_short_interval(bounds)
  if (any(short)) {
    out[short] <- .gi_truncated_moments(bounds$lower[short],
                                        bounds$gap[short])$log_probability
  }
  out
}

#' Ordinal derivatives of the row log probabilities in eta
#'
#' With a and b the upper and lower bounds less eta: under the logit link
#' the first derivative is F(a) + F(b) - 1 and minus the second
#' F(a)(1 - F(a)) + F(b)(1 - F(b)), in which the terms in 1 / (exp(a - b) - 1)
#' of the derivatives in a and b have cancelled exactly, so two nearly equal
#' thresholds leave them finite and right. Under the probit link they are the
#' mean of a standard normal truncated to (b, a) and one less its variance;
#' a short interval takes them from `.gi_truncated_moments()`.
#' @return A list of rows-by-classes matrices `gradient` and `weight`.
#' @noRd
.gi_ordinal_eta <- function(spec, params, eta) {
  bounds <- .ordinal_bounds(spec, params, eta)
  if (!.mixture_probit(spec)) {
    upper <- stats::plogis(bounds$upper)
    lower <- stats::plogis(bounds$lower)
    return(list(gradient = upper + lower - 1,
                weight = upper * stats::plogis(bounds$upper, lower.tail = FALSE) +
                  lower * stats::plogis(bounds$lower, lower.tail = FALSE)))
  }
  short <- .gi_short_interval(bounds)
  # The long intervals by the ordinal engine's derivatives in the bounds.
  long <- bounds
  long$upper[short] <- Inf
  long$lower[short] <- -Inf
  d <- .ordinal_probit_derivatives(long)
  out <- list(gradient = -(d$upper + d$lower),
              weight = pmax(-(d$upper_upper + d$lower_lower + 2 * d$upper_lower), 0))
  if (any(short)) {
    moments <- .gi_truncated_moments(bounds$lower[short], bounds$gap[short])
    out$gradient[short] <- moments$mean
    out$weight[short] <- pmax(1 - moments$variance, 0)
  }
  out
}

#' First derivative of the row log densities in eta and a positive weight
#'
#' The gradient is exact. The weight is minus the second derivative, or zero
#' where that is negative (a zero of a zero-inflated row between its two
#' states): it only places the quadrature nodes, and a weight that is never
#' negative keeps every person's curvature positive definite. The
#' zero-inflated families also return `curvature`, minus the second
#' derivative itself.
#' The count derivatives are formed without the mean overflowing: the
#' negative binomial's in exp(-|eta|), r (y - mu) / (r + mu) = r (y e^-eta -
#' 1) / (r e^-eta + 1) above zero, and the Poisson's with the mean held at
#' exp(600) (its density is zero long before; the derivative then only says
#' which way the mode lies).
#' @inheritParams .gi_log_density
#' @param inflated `NULL`, or the result of `.gi_zero_inflated()` at `eta`
#'   when the caller has it.
#' @return A list of rows-by-classes matrices `gradient` and `weight`.
#' @noRd
.gi_eta_derivatives <- function(spec, params, eta, inflated = NULL) {
  y <- spec$y
  count_part <- function() {
    if (!.mixture_overdispersed(spec$family)) {
      mu <- exp(pmin(eta, 600))
      return(list(gradient = y - mu, weight = mu))
    }
    size <- 1 / .gi_dispersion(spec, params, eta)
    decay <- exp(-abs(eta))
    above <- eta > 0
    ratio <- ifelse(above, (y * decay - 1) / (size * decay + 1), (y - decay) / (size + decay))
    curve <- ifelse(above, decay / (size * decay + 1)^2, decay / (size + decay)^2)
    list(gradient = size * ratio, weight = size * (size + y) * curve)
  }
  # A zero of a zero-inflated row: with s the share of the count state, the
  # gradient is s g and minus the second derivative s w - s (1 - s) g^2 (g
  # and w the count part's), which is negative where the row's log density
  # is convex in eta, between its two states; there the weight is zero.
  inflated_count <- function(count_state) {
    part <- count_part()
    curvature <- count_state * part$weight -
      .gi_weigh(count_state * (1 - count_state), part$gradient^2)
    list(gradient = count_state * part$gradient, weight = pmax(curvature, 0),
         curvature = curvature)
  }
  switch(spec$family,
    binomial = if (.mixture_probit(spec)) {
      .mixture_probit_pieces(y, spec$trials, eta)[c("gradient", "weight")]
    } else {
      p <- stats::plogis(eta)
      list(gradient = y - spec$trials * p, weight = spec$trials * p * (1 - p))
    },
    poisson = ,
    negative_binomial = count_part(),
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = inflated_count(
      (inflated %||% .gi_zero_inflated(spec, params, eta))$count_state),
    ordinal = .gi_ordinal_eta(spec, params, eta),
    censored_normal = .gi_censored(spec, params, eta)[c("gradient", "weight")],
    beta = .gi_beta(spec, params, eta)[c("gradient", "weight", "curvature")],
    two_part = .tp_eta_derivatives(spec, params, eta))
}

#' The latent structure of an integrated growth mixture: classes of persons
#' @noRd
.gi_structure <- function(spec) {
  list(nesting = "observation", n_classes = spec$n_classes, n = spec$n_groups,
       w = spec$w, intercept_only = spec$intercept_only, sampling_weights = NULL,
       row_weights = NULL)
}

#' Random-effect Cholesky factors of every class
#' @return A list of K lower-triangular q x q matrices.
#' @noRd
.gi_factors <- function(spec, params) {
  if (identical(spec$random_covariance, "equal")) {
    rep(list(params$random_factor[[1L]]), spec$n_classes)
  } else params$random_factor
}

# ---------------------------------------------------------------------------
# Packing

#' Names and layout of the estimation vector
#'
#' The base coordinates of the regression mixture (`.mixture_pack()`: class
#' and common coefficients, the family's coordinates, the membership logits),
#' less a shared variance replaced by occasion variances, then the occasion
#' log standard deviations (censored normal) or log dispersions (negative
#' binomial), then the log-Cholesky coordinates of each random-effect
#' covariance, named as in the Gaussian growth mixture.
#' @return A list with `base_names`, `dropped` (the base coordinate replaced
#'   by occasion variances, or 0), `occasion_names` and `random_names`.
#' @noRd
.gi_layout <- function(spec, params) {
  base_names <- names(.mixture_pack(.gi_pack_spec(spec), params))
  occasion <- .growth_is_occasion(spec)
  dropped <- if (occasion) {
    which(base_names %in% c("log_sigma.all", "log_dispersion.all"))
  } else 0L
  prefix <- if (.gi_normal(spec$family)) "log_sigma" else "log_dispersion"
  occasion_names <- if (!occasion) character() else {
    labels <- sprintf("occasion_%d", seq_along(spec$occasion_levels))
    if (identical(spec$variance, "occasion")) sprintf("%s.%s", prefix, labels) else
      as.vector(outer(labels, paste0("class_", seq_len(spec$n_classes)),
                      function(o, k) sprintf("%s.%s.%s", prefix, k, o)))
  }
  terms <- colnames(spec$random_design)
  owners <- if (identical(spec$random_covariance, "equal")) "shared" else
    paste0("class_", seq_len(spec$n_classes))
  pairs <- which(lower.tri(diag(length(terms))), arr.ind = TRUE)
  random_names <- unlist(lapply(owners, function(owner) {
    c(sprintf("random.log_cholesky.%s.%s:%s", owner, terms, terms),
      if (!isTRUE(spec$random_diagonal) && nrow(pairs) > 0L)
        sprintf("random.cholesky.%s.%s:%s", owner, terms[pairs[, 1L]], terms[pairs[, 2L]]))
  }))
  list(base_names = base_names, dropped = dropped, occasion_names = occasion_names,
       random_names = random_names)
}

#' Pack an integrated growth-mixture parameter list
#' @noRd
.gi_pack <- function(spec, params) {
  layout <- .gi_layout(spec, params)
  base <- .mixture_pack(.gi_pack_spec(spec), params)
  if (layout$dropped > 0L) base <- base[-layout$dropped]
  occasion <- if (length(layout$occasion_names) == 0L) numeric() else {
    values <- if (identical(spec$variance, "occasion")) params$occasion_variance[, 1L] else
      as.vector(params$occasion_variance)
    if (.gi_normal(spec$family)) 0.5 * log(values) else log(values)
  }
  # One factor when the covariance is shared, one per class otherwise.
  random <- unlist(lapply(params$random_factor, function(factor) {
    c(log(diag(factor)),
      if (!isTRUE(spec$random_diagonal)) factor[lower.tri(factor)])
  }))
  stats::setNames(c(base, occasion, random),
                  c(names(base), layout$occasion_names, layout$random_names))
}

#' Unpack an estimation vector
#' @param template A parameter list with every field's shape.
#' @noRd
.gi_unpack <- function(spec, theta, template) {
  layout <- .gi_layout(spec, template)
  n_base <- length(layout$base_names) - (layout$dropped > 0L)
  n_occasion <- length(layout$occasion_names)
  base <- theta[seq_len(n_base)]
  if (layout$dropped > 0L) base <- append(base, 0, after = layout$dropped - 1L)
  params <- .mixture_unpack(.gi_pack_spec(spec), unname(base), template)
  if (n_occasion > 0L) {
    values <- theta[n_base + seq_len(n_occasion)]
    values <- if (.gi_normal(spec$family)) exp(2 * values) else exp(values)
    params$occasion_variance[] <- if (identical(spec$variance, "occasion")) {
      rep(values, spec$n_classes)
    } else values
    params$sigma2[] <- colMeans(params$occasion_variance)
  }
  q <- spec$n_random
  per <- if (isTRUE(spec$random_diagonal)) q else q * (q + 1L) / 2L
  random <- unname(theta[n_base + n_occasion + seq_len(length(theta) - n_base - n_occasion)])
  n_matrices <- length(random) / per
  params$random_factor <- lapply(seq_len(n_matrices), function(m) {
    values <- random[(m - 1L) * per + seq_len(per)]
    factor <- diag(exp(values[seq_len(q)]), q)
    if (per > q) factor[lower.tri(factor)] <- values[-seq_len(q)]
    factor
  })
  params
}

#' Random-effect covariance matrices from the factors
#' @return A list of q x q matrices, one per class (or one, shared).
#' @noRd
.gi_covariances <- function(params) lapply(params$random_factor, tcrossprod)

# ---------------------------------------------------------------------------
# Quadrature nodes

#' A weight times a value, zero where the weight is zero
#'
#' 0 * -Inf and 0 * NaN are NaN; a row or node of no weight contributes
#' nothing whatever its density or derivative is there.
#' @param weight Weights, recycled over `values`.
#' @param values A vector or matrix.
#' @return `weight * values`, with zeros where `weight` is zero.
#' @noRd
.gi_weigh <- function(weight, values) {
  out <- weight * values
  out[(weight == 0) & rep(TRUE, length(out))] <- 0
  out
}

#' Place every person's nodes in every class
#'
#' The modes and curvatures of all persons in all classes are found together:
#' person i of class k is unit `(k - 1) N + i`.
#'
#' Every family but the zero-inflated ones and the beta has a log-concave
#' density in eta, so the posterior of u has one mode and the search may
#' start anywhere: at `start`, the modes of the last evaluation, when given.
#' A beta outcome's density is not log-concave in eta (`.gi_beta()`), so a
#' person's posterior may have a second, lower mode away from its data. Its
#' search starts, at every evaluation, from the mode of a log-concave
#' stand-in (`.gi_beta_working()`) and never from `start`: the nodes are
#' then a function of the parameters alone, and sit at the mode nearest the
#' person's outcomes. A zero-inflated
#' person's posterior is a mixture over which of its zeros are structural and
#' can have two modes (all structural: the mode of its positive counts alone;
#' none: the mode of the count part on every row). Those two modes are of
#' log-concave posteriors, found from `start` like any other; the search of
#' the person's own posterior then starts from both, and each person keeps
#' the higher end point, so the nodes are a function of the parameters alone.
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param start The `warm` element of an earlier call (starting modes), or
#'   `NULL` for zeros.
#' @return A list with `u` (q units-by-nodes matrices), `log_weight`, `mode`,
#'   `unit_converged` (one per person and class), `converged` and `warm`,
#'   what the next call may start from: the modes, or for a zero-inflated
#'   family the two modes of the count part.
#' @noRd
.gi_locate <- function(spec, params, start = NULL) {
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  eta0 <- .mixture_linear_predictors(spec, params)
  factors <- .gi_factors(spec, params)
  block <- function(k) (k - 1L) * n_persons + seq_len(n_persons)
  pairs <- expand.grid(a = seq_len(q), b = seq_len(q))
  # The derivatives of the unit log likelihoods under `family_spec`, the rows
  # weighted by `rows` (1, or 0 to leave a row out).
  derivatives_of <- function(family_spec, rows = 1) {
    function(u) {
      eta <- eta0 + vapply(seq_len(n_classes), function(k) {
        b <- u[block(k), , drop = FALSE] %*% t(factors[[k]])
        rowSums(z * b[group, , drop = FALSE])
      }, numeric(spec$n))
      # A zero-inflated row's density and derivatives share their pieces.
      inflated <- if (.mixture_zero_inflated(family_spec$family)) {
        .gi_zero_inflated(family_spec, params, eta)
      }
      pieces <- .gi_eta_derivatives(family_spec, params, eta, inflated)
      density <- .gi_weigh(rows, inflated$log_density %||%
                             .gi_log_density(family_spec, params, eta))
      slope <- .gi_weigh(rows, pieces$gradient)
      weight <- .gi_weigh(rows, pieces$weight)
      value <- as.vector(rowsum(density, group, reorder = TRUE))
      gradient <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
        rowsum(z * slope[, k], group, reorder = TRUE) %*% factors[[k]]
      }))
      information_of <- function(weight) {
        do.call(rbind, lapply(seq_len(n_classes), function(k) {
          zwz <- vapply(seq_len(nrow(pairs)), function(r) {
            rowsum(z[, pairs$a[r]] * z[, pairs$b[r]] * weight[, k], group,
                   reorder = TRUE)[, 1L]
          }, numeric(n_persons))
          matrix(zwz, n_persons, q * q) %*% kronecker(factors[[k]], factors[[k]])
        })) |> matrix(ncol = q * q)
      }
      out <- list(value = value, gradient = matrix(gradient, ncol = q),
                  information = information_of(weight))
      # The exact curvature where it differs from the positive weight: a
      # person's sum is usually positive definite though a row's is not.
      if (!is.null(pieces$curvature)) {
        out$fallback <- out$information
        out$information <- information_of(.gi_weigh(rows, pieces$curvature))
      }
      out
    }
  }
  zeros <- matrix(0, n_persons * n_classes, q)
  if (.mixture_beta(spec$family)) {
    # The stand-in is quadratic in u: Newton's step from zero is its mode.
    working <- .gi_beta_working(spec, params, eta0)
    weighted <- function(row_values) {
      function(u) {
        eta <- eta0 + vapply(seq_len(n_classes), function(k) {
          b <- u[block(k), , drop = FALSE] %*% t(factors[[k]])
          rowSums(z * b[group, , drop = FALSE])
        }, numeric(spec$n))
        row_values(eta)
      }
    }
    stand_in <- function(u) {
      residual <- weighted(function(eta) working$logit - eta)(u)
      information <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
        zwz <- vapply(seq_len(nrow(pairs)), function(r) {
          rowsum(z[, pairs$a[r]] * z[, pairs$b[r]] * working$weight[, k], group,
                 reorder = TRUE)[, 1L]
        }, numeric(n_persons))
        matrix(zwz, n_persons, q * q) %*% kronecker(factors[[k]], factors[[k]])
      })) |> matrix(ncol = q * q)
      list(value = as.vector(rowsum(-working$weight * residual^2 / 2, group, reorder = TRUE)),
           gradient = matrix(do.call(rbind, lapply(seq_len(n_classes), function(k) {
             rowsum(z * (working$weight[, k] * residual[, k]), group, reorder = TRUE) %*%
               factors[[k]]
           })), ncol = q),
           information = information)
    }
    located <- .agh_mode(derivatives_of(spec), .agh_mode(stand_in, zeros)$mode)
    warm <- located$mode
  } else if (!.mixture_zero_inflated(spec$family)) {
    located <- .agh_mode(derivatives_of(spec), start %||% zeros)
    warm <- located$mode
  } else {
    part <- spec
    part$family <- sub("^zero_inflated_", "", spec$family)
    warm <- list(
      positive = .agh_mode(derivatives_of(part, as.numeric(spec$y > 0)),
                           start$positive %||% zeros)$mode,
      every = .agh_mode(derivatives_of(part), start$every %||% zeros)$mode)
    located <- .agh_mode_best(derivatives_of(spec), unname(warm))
  }
  nodes <- .agh_nodes(located$mode, located$factor, .gi_rule(spec))
  c(nodes, located[c("mode", "unit_converged", "converged")], list(warm = warm))
}

#' A log-concave stand-in for the beta rows, to start the mode search
#'
#' Under a beta density the logit of the outcome has mean digamma(mu phi) -
#' digamma((1 - mu) phi) and variance trigamma(mu phi) + trigamma((1 - mu)
#' phi). The stand-in is the normal density of the outcome's logit about the
#' linear predictor with that variance at the class's fixed part (random
#' effects at zero): quadratic in the random effects, so its posterior mode
#' is one Newton step from anywhere and a function of the parameters alone.
#' It only says where the search of the beta posterior starts.
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param eta0 Rows-by-classes linear predictors without random effects.
#' @return A list with `logit` (the outcomes' logits, one per row) and
#'   `weight` (rows by classes, the inverse variances).
#' @noRd
.gi_beta_working <- function(spec, params, eta0) {
  bound <- .gi_beta_extreme_logit()
  eta0 <- pmin(pmax(eta0, -bound), bound)
  phi <- matrix(params$sigma2, nrow(eta0), ncol(eta0), byrow = TRUE)
  list(logit = stats::qlogis(spec$y),
       weight = 1 / (trigamma(stats::plogis(eta0) * phi) +
                       trigamma(stats::plogis(-eta0) * phi)))
}

#' The rule of a specification, for its persons
#'
#' A Monte Carlo rule has a set of draws for each person of the fit. Another
#' set of persons (`newdata`) has draws of its own, from the same seed.
#' @param spec The integrated specification.
#' @return `spec$rule`, or a Monte Carlo rule of as many draws with
#'   `spec$n_groups` sets.
#' @noRd
.gi_rule <- function(spec) {
  rule <- spec$rule
  # One set of draws serves any persons.
  if (is.null(rule$unit_nodes) || nrow(rule$weight) == spec$n_groups) return(rule)
  .agh_rule_monte_carlo(rule$n_points, rule$n_random, rule$seed,
                        n_sets = spec$n_groups, sequence = rule$sequence)
}

#' Starting modes carried to a relabelling of the classes
#' @param warm The `warm` element of `.gi_locate()`.
#' @param rows The units in their new order.
#' @noRd
.gi_warm_rows <- function(warm, rows) {
  if (is.list(warm)) return(lapply(warm, function(mode) mode[rows, , drop = FALSE]))
  warm[rows, , drop = FALSE]
}

# ---------------------------------------------------------------------------
# Likelihood and scores at fixed nodes

#' The linear predictors of every row, node and class
#' @return A list with `eta` ((n M)-by-K, row j of node m at `(m - 1) n + j`)
#'   and `b` (per class, the q persons-by-nodes matrices of b = L u).
#' @noRd
.gi_node_predictors <- function(spec, params, nodes) {
  n_persons <- spec$n_groups
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  eta0 <- .mixture_linear_predictors(spec, params)
  factors <- .gi_factors(spec, params)
  columns <- lapply(seq_len(spec$n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    u <- lapply(nodes$u, function(values) values[rows, , drop = FALSE])
    b <- lapply(seq_len(q), function(a) {
      Reduce(`+`, lapply(seq_len(a), function(c) factors[[k]][a, c] * u[[c]]))
    })
    random <- Reduce(`+`, lapply(seq_len(q), function(a) z[, a] * b[[a]][group, , drop = FALSE]))
    list(eta = as.vector(eta0[, k] + random), u = u)
  })
  list(eta = do.call(cbind, lapply(columns, `[[`, "eta")),
       u = lapply(columns, `[[`, "u"))
}

#' Log likelihood (and per-person scores) at fixed nodes
#'
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param nodes Result of `.gi_locate()`.
#' @param scores Whether to compute the per-person scores.
#' @param expanded The specification expanded to the nodes (`.gi_expand()`).
#' @return A list with `log_likelihood`, `unit_log_likelihood`, `posterior`
#'   (persons by classes), `log_density` (persons by classes), `node_posterior`
#'   (per class, persons by nodes), `structure` and, with `scores`, `scores`
#'   (persons by coordinates).
#' @noRd
.gi_evaluate <- function(spec, params, nodes, scores = FALSE,
                         expanded = .gi_expand(spec, ncol(nodes$log_weight))) {
  n <- spec$n
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  n_nodes <- ncol(nodes$log_weight)
  group <- spec$group_index
  predictors <- .gi_node_predictors(spec, params, nodes)
  density <- .gi_log_density(expanded, params, predictors$eta)
  by_person <- function(values) rowsum(matrix(values, n, n_nodes), group, reorder = TRUE)
  marginals <- lapply(seq_len(n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    .agh_marginal(by_person(density[, k]), nodes$log_weight[rows, , drop = FALSE])
  })
  log_density <- vapply(marginals, `[[`, numeric(n_persons), "log_likelihood") |>
    matrix(n_persons, n_classes)
  structure <- .gi_structure(spec)
  mixing <- .mixture_structure_expectation(structure, params, log_density)
  out <- list(log_likelihood = mixing$log_likelihood,
              unit_log_likelihood = mixing$unit_log_likelihood,
              posterior = mixing$tau, log_density = log_density,
              node_posterior = lapply(marginals, `[[`, "posterior"),
              structure = mixing)
  if (!scores) return(out)
  out$scores <- .gi_scores(spec, params, nodes, expanded, predictors, density, out)
  out
}

#' Per-person scores at fixed nodes
#'
#' By Fisher's identity the score of a person's log likelihood is the
#' posterior expectation, over classes and nodes, of the derivative of the
#' complete-data log likelihood. Coefficients and Cholesky factors enter the
#' linear predictor (d eta / d L_k[a, c] = z_a u_c) and are analytic; the
#' family coordinates are differenced at the fixed linear predictors.
#' @noRd
.gi_scores <- function(spec, params, nodes, expanded, predictors, density, evaluation) {
  theta <- .gi_pack(spec, params)
  n <- spec$n
  n_persons <- spec$n_groups
  n_classes <- spec$n_classes
  n_nodes <- ncol(nodes$log_weight)
  q <- spec$n_random
  group <- spec$group_index
  z <- spec$random_design
  posterior <- evaluation$posterior
  scores <- matrix(0, n_persons, length(theta), dimnames = list(NULL, names(theta)))
  gradient <- .gi_eta_derivatives(expanded, params, predictors$eta)$gradient
  # Per class: the derivative in eta weighted by the class and node posteriors.
  weighted <- lapply(seq_len(n_classes), function(k) {
    .gi_weigh((evaluation$node_posterior[[k]] * posterior[, k])[group, , drop = FALSE],
              matrix(gradient[, k], n, n_nodes))
  })
  row_sums <- lapply(weighted, rowSums)
  p <- ncol(spec$x)
  if (p > 0L) {
    scores[, seq_len(p * n_classes)] <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      rowsum(spec$x * row_sums[[k]], group, reorder = TRUE)
    }))
  }
  if (ncol(spec$z) > 0L) {
    scores[, p * n_classes + seq_len(ncol(spec$z))] <-
      rowsum(spec$z * Reduce(`+`, row_sums), group, reorder = TRUE)
  }
  # Cholesky coordinates: per class, then summed when the matrix is shared.
  factors <- .gi_factors(spec, params)
  entries <- rbind(cbind(seq_len(q), seq_len(q)),
                   if (!isTRUE(spec$random_diagonal) && q > 1L)
                     which(lower.tri(diag(q)), arr.ind = TRUE))
  per_class <- lapply(seq_len(n_classes), function(k) {
    values <- vapply(seq_len(nrow(entries)), function(r) {
      a <- entries[r, 1L]
      c <- entries[r, 2L]
      along <- rowSums(weighted[[k]] * predictors$u[[k]][[c]][group, , drop = FALSE])
      rowsum(z[, a] * along, group, reorder = TRUE)[, 1L]
    }, numeric(n_persons))
    values <- matrix(values, n_persons, nrow(entries))
    # Log-diagonal coordinates: d / d log L_aa = L_aa d / d L_aa.
    values[, seq_len(q)] <- sweep(values[, seq_len(q), drop = FALSE], 2L,
                                  diag(factors[[k]]), "*")
    values
  })
  random_at <- which(startsWith(names(theta), "random."))
  scores[, random_at] <- if (identical(spec$random_covariance, "equal")) {
    Reduce(`+`, per_class)
  } else do.call(cbind, per_class)
  structure_scores <- .mixture_structure_scores(.gi_structure(spec), evaluation$structure)
  structure_at <- which(startsWith(names(theta), "membership."))
  if (length(structure_at)) scores[, structure_at] <- structure_scores
  # Family coordinates: analytic scores in the family's natural parameters,
  # carried to the estimation coordinates by the Jacobian of the unpacking,
  # which involves no data.
  analytic <- c(seq_len(p * n_classes + ncol(spec$z)), random_at, structure_at)
  family_at <- setdiff(seq_along(theta), analytic)
  if (length(family_at)) {
    node_weight <- lapply(seq_len(n_classes), function(k) {
      (evaluation$node_posterior[[k]] * posterior[, k])[group, , drop = FALSE]
    })
    natural <- .gi_natural_scores(spec, expanded, params, predictors$eta, node_weight)
    jacobian <- .inference_numeric_jacobian(function(v) {
      moved <- theta
      moved[family_at] <- v
      .gi_family_natural(spec, .gi_unpack(spec, moved, params))
    }, unname(theta[family_at]))
    scores[, family_at] <- natural %*% jacobian
  }
  scores
}

# ---------------------------------------------------------------------------
# Maximization

#' Root mean square of each column of a design, one where it is zero
#' @noRd
.gi_column_scale <- function(design) {
  scale <- sqrt(colMeans(design^2))
  scale[!is.finite(scale) | scale <= 0] <- 1
  scale
}

#' Lower bounds of the estimation vector
#'
#' A dispersion above 1e-8, a residual variance above the floor
#' `min_variance`, and each random effect's standard deviation (the diagonal
#' of the Cholesky factor) above 1e-4 on the link scale at a typical row:
#' 1e-4 over the root mean square of the effect's design column, which is one
#' for an intercept. The bound is then the same model whatever the units of
#' the column are (a slope per day or per second).
#' @noRd
.gi_lower <- function(spec, theta) {
  lower <- rep(-Inf, length(theta))
  at <- function(prefix) startsWith(names(theta), prefix)
  # One block of q diagonals per covariance matrix, in the design's order.
  lower[at("random.log_cholesky.")] <- log(1e-4) - log(.gi_column_scale(spec$random_design))
  lower[at("log_dispersion.")] <- log(1e-8)
  lower[at("log_sigma.")] <- 0.5 * log(spec$min_variance)
  lower
}

#' Typical magnitude of every coordinate, for the search's scaling
#'
#' A coefficient of a design column moves the linear predictor by the
#' column's root mean square per unit, and so does an off-diagonal Cholesky
#' entry of its row's random-effect column: their typical magnitudes are the
#' inverses, which makes the quasi-Newton search and its difference steps the
#' same in any units of the predictors. Every other coordinate is a log, a
#' logit or a threshold of order one.
#' @return One positive number per coordinate of `theta`.
#' @noRd
.gi_parscale <- function(spec, theta) {
  scale <- rep(1, length(theta))
  p <- ncol(spec$x)
  n_fixed <- p * spec$n_classes + ncol(spec$z)
  scale[seq_len(n_fixed)] <- 1 / c(rep(.gi_column_scale(spec$x), spec$n_classes),
                                   .gi_column_scale(spec$z))
  off <- which(startsWith(names(theta), "random.cholesky."))
  if (length(off)) {
    rows <- which(lower.tri(diag(spec$n_random)), arr.ind = TRUE)[, 1L]
    scale[off] <- 1 / .gi_column_scale(spec$random_design)[rows]
  }
  scale
}

#' The adaptive log likelihood as a function of the packed vector
#'
#' The function that is maximized and differentiated: at every vector the
#' nodes are placed afresh at the posterior modes there. The modes of the
#' last finite evaluation start the next search (they only speed it: the
#' modes found do not depend on where it starts, see `.gi_locate()`).
#' @param spec The integrated specification.
#' @param template A parameter list with every field's shape.
#' @param modes Starting modes (the `warm` element of `.gi_locate()`), or
#'   `NULL`.
#' @return A function of the packed vector and `scores`, returning
#'   `.gi_evaluate()`'s list with the `nodes`, or `NULL` where the likelihood
#'   is not finite.
#' @noRd
.gi_adaptive <- function(spec, template, modes = NULL) {
  expanded <- .gi_expand(spec, nrow(spec$rule$nodes))
  warm <- new.env()
  warm$modes <- modes
  function(theta, scores = FALSE) {
    point <- .gi_unpack(spec, theta, template)
    result <- tryCatch({
      nodes <- .gi_locate(spec, point, start = warm$modes)
      c(.gi_evaluate(spec, point, nodes, scores = scores, expanded = expanded),
        list(nodes = nodes))
    }, latents_vanished_density = function(condition) NULL)
    if (is.null(result) || !is.finite(result$log_likelihood) ||
        (scores && any(!is.finite(result$scores)))) return(NULL)
    warm$modes <- result$nodes$warm
    result
  }
}

#' Gradient of the adaptive log likelihood by central differences
#'
#' Each coordinate moves by 1e-4 of its typical magnitude (`.gi_parscale()`).
#' @param adaptive From `.gi_adaptive()`.
#' @param theta The packed vector.
#' @param parscale Typical magnitudes.
#' @return The gradient; `NA` in a coordinate whose step left the likelihood
#'   not finite.
#' @noRd
.gi_adaptive_gradient <- function(adaptive, theta, parscale) {
  vapply(seq_along(theta), function(j) {
    step <- 1e-4 * parscale[[j]]
    at <- function(shift) {
      moved <- theta
      moved[j] <- moved[j] + shift
      adaptive(moved)$log_likelihood %||% NA_real_
    }
    (at(step) - at(-step)) / (2 * step)
  }, numeric(1))
}

#' Gradient and curvature of the adaptive log likelihood by central differences
#'
#' The same two evaluations per coordinate give the gradient (differences of
#' the log likelihood) and a column of the observed information (differences
#' of the score, the nodes re-placed at each point).
#' @inheritParams .gi_adaptive_gradient
#' @return A list with `gradient` and the symmetric `information`; `NA` where
#'   a step left the likelihood not finite.
#' @noRd
.gi_adaptive_curvature <- function(adaptive, theta, parscale) {
  columns <- lapply(seq_along(theta), function(j) {
    step <- 1e-4 * parscale[[j]]
    at <- function(shift) {
      moved <- theta
      moved[j] <- moved[j] + shift
      result <- adaptive(moved, scores = TRUE)
      if (is.null(result)) return(rep(NA_real_, length(theta) + 1L))
      c(result$log_likelihood, colSums(result$scores))
    }
    (at(step) - at(-step)) / (2 * step)
  })
  differences <- do.call(cbind, columns)
  information <- -differences[-1L, , drop = FALSE]
  list(gradient = differences[1L, ], information = (information + t(information)) / 2)
}

#' How far a point is from a maximum of the adaptive log likelihood
#'
#' The gain in log likelihood a Newton step would make, g' A^-1 g / 2, with g
#' the gradient of the adaptive log likelihood and A its observed
#' information, both by differences (`.gi_adaptive_curvature()`); a
#' coordinate on its lower bound that would move below it is held. In units
#' of the coordinates' typical magnitudes (`.gi_parscale()`), the
#' eigenvalues of A are taken in absolute value, so a point that is not a
#' maximum counts by its gradient, and are floored at 1e-6 of the largest:
#' a direction the data say nothing about (a standard deviation near its
#' bound, fewer persons than coordinates) has a gradient of rounding error,
#' which then counts for nothing.
#' @param adaptive From `.gi_adaptive()`.
#' @param theta The packed vector.
#' @param lower Its lower bounds.
#' @param parscale Typical magnitudes.
#' @return A list with `gradient`, `gain` (`Inf` when the likelihood or a
#'   difference is not finite), `step` (the Newton step A^-1 g, zero in a
#'   held coordinate) and `evaluation`, the evaluation at `theta`.
#' @noRd
.gi_stationarity <- function(adaptive, theta, lower, parscale) {
  evaluation <- adaptive(theta, scores = TRUE)
  none <- rep(0, length(theta))
  if (is.null(evaluation)) {
    return(list(gradient = NULL, gain = Inf, step = none, evaluation = NULL))
  }
  curvature <- .gi_adaptive_curvature(adaptive, theta, parscale)
  gradient <- curvature$gradient
  if (anyNA(gradient) || anyNA(curvature$information)) {
    return(list(gradient = gradient, gain = Inf, step = none, evaluation = evaluation))
  }
  free <- !(theta <= lower + 1e-6 & gradient <= 0)
  if (!any(free)) {
    return(list(gradient = gradient, gain = 0, step = none, evaluation = evaluation))
  }
  scaled <- gradient[free] * parscale[free]
  spectrum <- eigen(curvature$information[free, free, drop = FALSE] *
                      tcrossprod(parscale[free]), symmetric = TRUE)
  size <- abs(spectrum$values)
  size <- pmax(size, 1e-6 * max(size), .Machine$double.xmin)
  along <- drop(crossprod(spectrum$vectors, scaled))
  step <- none
  step[free] <- drop(spectrum$vectors %*% (along / size)) * parscale[free]
  list(gradient = gradient, gain = sum(along^2 / size) / 2, step = step,
       evaluation = evaluation)
}

#' The gain of a Newton step below which a start has converged
#'
#' `tol` per observation, as the EM stopping rule, and at least 1e-4 of a
#' log-likelihood unit: a gain g leaves the estimates within sqrt(2 g)
#' standard errors of the stationary point, 0.014 at 1e-4, and a smaller
#' demand would be met by the rounding of the differenced gradient only at
#' great cost.
#' @param tol Convergence tolerance per observation.
#' @param scale Number of observations.
#' @noRd
.gi_gain_tolerance <- function(tol, scale) max(tol * scale, 1e-4)

#' Maximize the adaptive log likelihood
#'
#' Quasi-Newton (L-BFGS-B) on the adaptive log likelihood itself: every
#' evaluation places the nodes at the posterior modes of the point evaluated.
#' The search's gradient is the score at those nodes held fixed (analytic,
#' `.gi_scores()`), which differs from the gradient of the adaptive log
#' likelihood only by the dependence of the quadrature error on the placement:
#' nothing at the default numbers of points, something at three. So the
#' gradient of the adaptive log likelihood itself, by differences, judges the
#' result (`.gi_stationarity()`). While a Newton step would still gain more
#' than `tol` per observation, the search goes on with that gradient: by up
#' to ten Newton steps with the observed information (halved until the
#' adaptive log likelihood rises), which settle the small remainder a fine
#' rule leaves, and then, if the gain is still above `.gi_gain_tolerance()`,
#' by quasi-Newton with the differenced gradient. A start has converged when
#' the gain is within that tolerance and every person's mode search
#' converged.
#'
#' @param spec The integrated specification.
#' @param params Starting parameter list.
#' @param tol Convergence tolerance per observation.
#' @param max_iter Maximum quasi-Newton iterations of each search.
#' @return A list with `params`, `nodes`, `log_likelihood`, `posterior`,
#'   `converged`, `gain`, `rounds` (1, or 2 when the search went on with the
#'   differenced gradient) and `modes_unconverged`, the number of persons and
#'   classes whose mode search did not converge.
#' @noRd
.gi_maximize <- function(spec, params, tol, max_iter = 500L) {
  scale <- spec$n
  theta <- .gi_pack(spec, params)
  lower <- .gi_lower(spec, theta)
  parscale <- .gi_parscale(spec, theta)
  theta <- pmax(theta, lower)
  adaptive <- .gi_adaptive(spec, params)
  threshold <- .gi_gain_tolerance(tol, scale)
  # A point without a finite likelihood is far worse than any other, and
  # still a number the line search can step back from.
  penalty <- sqrt(.Machine$double.xmax)
  # The search stops when a step gains less than a thousandth of `tol` per
  # observation: its gradient is not exactly the objective's, so a stop at
  # the last bits of the likelihood would not come, and the result is judged
  # by `.gi_stationarity()` in any case.
  control <- list(maxit = max_iter, pgtol = 0,
                  factr = max(1e3, 1e-3 * tol / .Machine$double.eps))
  # The objective and its gradient share one evaluation per point.
  last <- new.env()
  evaluate <- function(v) {
    if (!identical(last$theta, v)) {
      result <- adaptive(v, scores = TRUE)
      last$theta <- v
      last$value <- if (is.null(result)) penalty else -result$log_likelihood
      last$gradient <- if (is.null(result)) rep(0, length(v)) else -colSums(result$scores)
    }
    last
  }
  if (is.null(adaptive(theta))) {
    stop(errorCondition("The likelihood is not finite at the starting values.",
                        class = "latents_vanished_density", call = NULL))
  }
  finish <- .latents_quasi_newton(theta, lower, function(v) evaluate(v)$value,
                                  function(v) evaluate(v)$gradient, tol, control,
                                  scale = scale, parscale = parscale)
  theta <- finish$par
  state <- .gi_stationarity(adaptive, theta, lower, parscale)
  rounds <- 1L
  steps <- 0L
  # Newton steps with the differenced gradient: each starts from the last.
  while (state$gain > tol * scale && is.finite(state$gain) && steps < 10L) {
    rounds <- 2L
    steps <- steps + 1L
    current <- state$evaluation$log_likelihood
    halvings <- 0L
    moved <- NULL
    # Step halving until the adaptive log likelihood rises.
    while (is.null(moved) && halvings <= 8L) {
      candidate <- pmax(theta + state$step / 2^halvings, lower)
      value <- adaptive(candidate)$log_likelihood %||% -Inf
      if (value > current) moved <- candidate
      halvings <- halvings + 1L
    }
    if (is.null(moved)) break
    theta <- moved
    state <- .gi_stationarity(adaptive, theta, lower, parscale)
  }
  if (state$gain > threshold) {
    rounds <- 2L
    value <- function(v) {
      result <- adaptive(v)
      if (is.null(result)) penalty else -result$log_likelihood
    }
    gradient <- function(v) {
      found <- -.gi_adaptive_gradient(adaptive, v, parscale)
      found[is.na(found)] <- 0
      found
    }
    control$maxit <- min(max_iter, 200L)
    finish <- .latents_quasi_newton(theta, lower, value, gradient, tol, control,
                                    scale = scale, parscale = parscale)
    theta <- finish$par
    state <- .gi_stationarity(adaptive, theta, lower, parscale)
  }
  final <- state$evaluation
  if (is.null(final)) {
    stop(errorCondition("The likelihood is not finite where the search stopped.",
                        class = "latents_vanished_density", call = NULL))
  }
  modes_unconverged <- sum(!final$nodes$unit_converged)
  list(params = .gi_unpack(spec, theta, params), nodes = final$nodes,
       log_likelihood = final$log_likelihood, posterior = final$posterior,
       converged = state$gain <= threshold && modes_unconverged == 0L,
       gain = state$gain, rounds = rounds, modes_unconverged = modes_unconverged)
}

# ---------------------------------------------------------------------------
# Starts, selection and the fit

#' Starting random-effect and occasion parameters from a model without them
#'
#' A random-effect covariance of half a unit on the link scale for the
#' intercept (half the residual variance for a censored outcome, whose
#' residual then keeps the other half), and for every other random term the
#' variance that gives it a quarter of the intercept's spread over the
#' term's range of values; occasion variances start at the shared one.
#' @param spec The integrated specification.
#' @param params Parameters of the latent class growth model.
#' @return The parameter list with `random_factor` and, for occasion
#'   variances, `occasion_variance`.
#' @noRd
.gi_start_params <- function(spec, params) {
  if (.tp_is(spec)) return(.tp_start_params(spec, params))
  normal <- .gi_normal(spec$family)
  level <- if (normal) mean(params$sigma2) / 2 else 0.5
  if (normal) params$sigma2 <- params$sigma2 / 2
  spread <- apply(spec$random_design, 2L, stats::var)
  intercept <- colnames(spec$random_design) == "(Intercept)"
  variances <- ifelse(intercept | spread <= 0, level,
                      level / 4 / pmax(spread, .Machine$double.eps))
  n_matrices <- if (identical(spec$random_covariance, "equal")) 1L else spec$n_classes
  params$random_factor <- rep(list(diag(sqrt(variances), spec$n_random)), n_matrices)
  if (.growth_is_occasion(spec)) {
    params$occasion_variance <- matrix(mean(params$sigma2),
                                       length(spec$occasion_levels), spec$n_classes)
  }
  params
}

#' The latent class growth specification that seeds the starts
#' @noRd
.gi_seed_spec <- function(spec) {
  seed <- spec
  if (.growth_is_occasion(seed)) seed$variance <- "equal"
  seed$acceleration <- "squarem"
  seed
}

#' Relabel the classes of an integrated growth-mixture parameter list
#' @noRd
.gi_permute <- function(spec, params, order) {
  out <- .mixture_permute(.gi_pack_spec(spec), params, order)
  if (identical(spec$random_covariance, "varying")) {
    out$random_factor <- params$random_factor[order]
  }
  if (!is.null(params$occasion_variance)) {
    out$occasion_variance <- params$occasion_variance[, order, drop = FALSE]
  }
  out
}

#' Starts of a censored growth mixture from the Gaussian growth mixture
#'
#' Without random effects the classes split the persons by their level,
#' which a random intercept absorbs, so every maximum of that model can lie
#' in one basin of this one. The Gaussian growth mixture of the same
#' outcomes, the censored values taken as observed, has the random effects
#' and a closed-form likelihood: its EM is run from every start of the model
#' without random effects and from the persons' own trajectories (the starts
#' of the Gaussian growth mixture, `.growth_fit()`), and its distinct end
#' points are starts here. In the recovery design of the censored outcome
#' (400 persons, four occasions, a random intercept and slope) they reached
#' a higher maximum than the starts without random effects in 5 of 50
#' samples.
#' @param spec The integrated specification of a censored normal outcome.
#' @param seeds The starts of the model without random effects
#'   (`.mixture_run_starts()`).
#' @param max_iter Maximum EM iterations.
#' @return A list of starting parameter lists, the highest Gaussian log
#'   likelihood first; empty when no start could be built. A candidate that
#'   cannot be built, run or turned into a start is that candidate's failure
#'   (`latents_failed_starts`, a warning), never the call's: the starts
#'   without random effects are refined in any case.
#' @noRd
.gi_gaussian_starts <- function(spec, seeds, max_iter) {
  gaussian <- spec
  gaussian$family <- "gaussian"
  gaussian$integrated <- NULL
  failure <- function(condition) list(failed = conditionMessage(condition))
  # What every candidate shares: without it there is no Gaussian start.
  setup <- tryCatch(list(stats = .growth_statistics(gaussian),
                         seed_spec = .growth_seed_spec(gaussian),
                         template = .gi_start_params(
                           spec, .mixture_null_params(.gi_seed_spec(spec)))),
                    error = failure)
  usable <- Filter(function(seed) is.finite(seed$expectation$log_likelihood), seeds)
  builders <- c(lapply(usable, function(seed) function() seed),
                list(function() .growth_trajectory_seed(setup$seed_spec)))
  as_start <- function(end) {
    start <- setup$template
    start$beta[] <- end$beta
    start$common[] <- end$common
    start$gamma[] <- end$gamma
    variances <- end$occasion_variance %||% end$sigma2
    if (.growth_is_occasion(spec)) {
      start$occasion_variance[] <- variances
      start$sigma2[] <- colMeans(start$occasion_variance)
    } else start$sigma2[] <- variances
    start$random_factor <- lapply(end$random_covariance, .growth_factor)
    start
  }
  ends <- lapply(builders, function(build) {
    if (!is.null(setup$failed)) return(setup)
    tryCatch({
      end <- .growth_em(gaussian, setup$stats,
                        .growth_start(gaussian, setup$stats, build(), first = FALSE),
                        min(max_iter, 300L), 1e-6)
      end$start <- as_start(end$params)
      end
    }, error = failure)
  })
  failed <- vapply(ends, function(end) !is.null(end$failed), logical(1))
  if (any(failed)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts from the Gaussian growth mixture failed and were left",
      "out (the first: %s)."), sum(failed), length(ends), ends[[which(failed)[1L]]]$failed),
      class = "latents_failed_starts", call = NULL))
  }
  value <- vapply(ends, function(end) {
    if (!is.null(end$failed) || isTRUE(end$degenerate)) -Inf else
      end$expectation$log_likelihood
  }, numeric(1))
  ranked <- which(is.finite(value))
  ranked <- ranked[order(-value[ranked])]
  if (length(ranked) == 0L) return(list())
  tolerance <- .latents_replication_tolerance(spec$n)
  distinct <- Reduce(function(kept, i) {
    if (any(abs(value[kept] - value[i]) <= tolerance)) kept else c(kept, i)
  }, ranked[-1L], ranked[1L])
  lapply(distinct, function(i) ends[[i]]$start)
}

#' How many refinements of a censored fit start from Gaussian end points
#'
#' All but the best start without random effects and one perturbation; one
#' of two; none when a single start is refined, and the Gaussian growth
#' mixture is then not run at all.
#' @param n_refined The number of refined starts.
#' @return A non-negative integer.
#' @noRd
.gi_gaussian_slots <- function(n_refined) {
  max(n_refined - 2L, min(n_refined - 1L, 1L))
}

#' A random perturbation of a start
#'
#' Mplus-style random starting values around a latent class growth maximum:
#' each class coefficient moves by a normal draw scaled by the spread of that
#' coefficient over the classes (0.5 where the classes agree), each class
#' intercept of the membership model by a standard normal draw, and the
#' random-effect factors by a common factor between exp(-0.7) and exp(0.7).
#' @param spec The integrated specification.
#' @param params A start (from `.gi_start_params()`).
#' @return The perturbed start.
#' @noRd
.gi_perturb <- function(spec, params) {
  k <- spec$n_classes
  if (k > 1L && length(params$beta) > 0L) {
    spread <- apply(params$beta, 1L, stats::sd)
    spread[!is.finite(spread) | spread <= 0] <- 0.5
    params$beta <- params$beta +
      matrix(stats::rnorm(length(params$beta)), nrow(params$beta)) * spread
  }
  if (k > 1L) params$gamma[1L, -1L] <- params$gamma[1L, -1L] + stats::rnorm(k - 1L)
  scale <- exp(stats::runif(1L, -0.7, 0.7))
  params$random_factor <- lapply(params$random_factor, function(factor) factor * scale)
  params
}

#' An integrated growth mixture's replicate start: the full-sample estimates
#'
#' The fit's estimates are in the data's coordinates, as the replicate's
#' search is, and are refined by the engine's own search
#' (`.gi_maximize()`).
#' @param spec The replicate's integrated specification.
#' @param max_iter,tol The controls of the search.
#' @return The refined start, as `.gi_maximize()` gives it, or `NULL`:
#'   outside a replicate's fit, for a specification whose parameters are not
#'   the fit's, and where the search from the estimates fails or ends in a
#'   degenerate solution; the replicate then has the starts of the fit.
#' @noRd
.gi_replicate_start <- function(spec, max_iter, tol) {
  fit <- .latents_replicate_warm(c("latents_growth_two_part", "latents_growth_integrated"))
  if (is.null(fit) || is.null(fit$params)) return(NULL)
  refined <- tryCatch({
    theta <- .gi_pack(spec, fit$params)
    stopifnot(identical(spec$family, fit$spec$family),
              identical(names(theta), names(.gi_pack(fit$spec, fit$params))),
              all(is.finite(theta)))
    refined <- .gi_maximize(spec, fit$params, tol, max_iter = max_iter)
    stopifnot(is.finite(refined$log_likelihood), !.gi_degenerate(spec, refined))
    refined
  }, error = \(condition) NULL)
  if (!is.null(refined)) .latents_replicate_taken()
  refined
}

#' Fit an integrated growth mixture: seeds, refinement, selection
#'
#' @param spec The integrated specification.
#' @param n_starts,max_iter,tol,select_start,search As in
#'   [mixture_regression()].
#' @return An unclassed list of the fit's pieces (see
#'   `.gi_assemble()`).
#' @noRd
.gi_fit <- function(spec, n_starts, max_iter, tol, select_start, search) {
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .gi_replicate_start(spec, max_iter, tol)
  if (!is.null(warm)) {
    starts <- data.frame(
      start = 1L, kind = "estimates", perturbed_from = NA_integer_,
      seed_log_likelihood = NA_real_, refined = TRUE,
      log_likelihood = warm$log_likelihood, converged = isTRUE(warm$converged),
      degenerate = FALSE, rounds = as.integer(warm$rounds), selected = TRUE)
    return(.gi_assemble(spec, warm, starts, 1L, .latents_replication_tolerance(spec$n),
                        keep_order = TRUE))
  }
  # A two-part outcome has its own model without random effects.
  seeds <- if (.tp_is(spec)) .tp_seeds(spec, n_starts, max_iter, tol, search) else
    .mixture_run_starts(.gi_seed_spec(spec), n_starts, max_iter, tol, search)
  seed_ll <- vapply(seeds, function(r) r$expectation$log_likelihood, numeric(1))
  usable <- which(is.finite(seed_ll) &
                    !vapply(seeds, `[[`, logical(1), "degenerate"))
  if (length(usable) == 0L) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d starts of the model without random effects",
      "degenerated: a class emptied. Fewer classes or more starts may help."),
      length(seeds)), class = "latents_no_valid_start", call = NULL))
  }
  # The distinct maxima, best first: two seeds within the replication
  # tolerance are one maximum and are refined once.
  tolerance <- .latents_replication_tolerance(spec$n)
  ranked <- usable[order(-seed_ll[usable])]
  distinct <- Reduce(function(kept, i) {
    if (any(abs(seed_ll[kept] - seed_ll[i]) <= tolerance)) kept else c(kept, i)
  }, ranked[-1L], ranked[1L])
  n_refined <- .gi_n_refined(spec, n_starts)
  refine <- function(start) {
    tryCatch(.gi_maximize(spec, start, tol, max_iter = max_iter),
             latents_vanished_density = function(condition) NULL)
  }
  if (identical(spec$family, "censored_normal")) {
    # A censored outcome (`.gi_gaussian_starts()`): the best maximum without
    # random effects, the end points of the Gaussian growth mixture's EM,
    # then perturbations of the best of those. The Gaussian mixture is run
    # only when the budget has room for one of its end points.
    slots <- .gi_gaussian_slots(n_refined)
    gaussian <- if (slots > 0L) {
      utils::head(.gi_gaussian_starts(spec, seeds, max_iter), slots)
    } else list()
    refined_at <- distinct[1L]
    first <- lapply(c(list(.gi_start_params(spec, seeds[[refined_at]]$params)),
                      gaussian), refine)
    first_ll <- vapply(first, function(r) {
      if (is.null(r) || .gi_degenerate(spec, r)) -Inf else r$log_likelihood
    }, numeric(1))
    extra_kind <- rep("gaussian", length(gaussian))
    extra_from <- rep(NA_integer_, length(gaussian))
    n_left <- n_refined - length(first)
    from_seeds <- list()
    perturbed <- list()
    if (n_left > 0L && any(is.finite(first_ll))) {
      incumbent <- which.max(first_ll)
      perturbed <- lapply(seq_len(n_left), function(i) {
        refine(.gi_perturb(spec, first[[incumbent]]$params))
      })
      # The incumbent's row of the starts table: its seed, or its own row.
      extra_from <- c(extra_from, rep(if (incumbent == 1L) refined_at else
        length(seeds) + incumbent - 1L, n_left))
    } else if (n_left > 0L) {
      # Nothing to perturb: the best start degenerated or lost its density,
      # and no Gaussian end point came through. The rest of the budget goes
      # to the search of the other families: the next distinct maxima
      # without random effects, then perturbations of those starts in turn.
      others <- utils::head(distinct[-1L], n_left)
      sources <- rep_len(c(refined_at, others), n_left - length(others))
      from_seeds <- lapply(others, function(i) {
        refine(.gi_start_params(spec, seeds[[i]]$params))
      })
      perturbed <- lapply(sources, function(i) {
        refine(.gi_perturb(spec, .gi_start_params(spec, seeds[[i]]$params)))
      })
      refined_at <- c(refined_at, others)
      extra_from <- c(extra_from, sources)
    }
    extra_kind <- c(extra_kind, rep("perturbed", length(perturbed)))
    # In the order of the starts table: the seeds' rows, then the others.
    refined <- c(first[1L], from_seeds, first[-1L], perturbed)
  } else {
    refined_at <- utils::head(distinct, n_refined)
    # The latent class growth maxima are often one: the remaining refinements
    # start from random perturbations of them, in turn (Mplus's random starts).
    extra_from <- rep_len(refined_at, n_refined - length(refined_at))
    extra_kind <- rep("perturbed", length(extra_from))
    refined <- lapply(c(
      lapply(refined_at, function(i) .gi_start_params(spec, seeds[[i]]$params)),
      lapply(extra_from, function(i) {
        .gi_perturb(spec, .gi_start_params(spec, seeds[[i]]$params))
      })), refine)
  }
  final_ll <- vapply(refined, function(r) if (is.null(r)) -Inf else r$log_likelihood,
                     numeric(1))
  if (!any(is.finite(final_ll))) {
    stop(errorCondition(paste(
      "No start reached a finite integrated log likelihood: the random effects",
      "drove a density to zero at every start."),
      class = "latents_no_valid_start", call = NULL))
  }
  converged <- vapply(refined, function(r) isTRUE(r$converged), logical(1))
  # The screen of the starts without random effects, on the refined fits: a
  # class emptied by the refinement, or a residual variance on its floor, is
  # not a solution to report.
  degenerate <- is.finite(final_ll) &
    vapply(refined, function(r) !is.null(r) && .gi_degenerate(spec, r), logical(1))
  if (all(degenerate | !is.finite(final_ll))) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d refined starts degenerated: a class emptied or a",
      "residual variance reached its floor. Fewer classes, more starts, or a",
      "larger `min_variance` may help."), sum(degenerate)),
      class = "latents_no_valid_start", call = NULL))
  }
  if (any(degenerate)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d refined starts degenerated (an emptied class or a residual",
      "variance on its floor) and were set aside."), sum(degenerate), length(refined)),
      class = "latents_degenerate_start", call = NULL))
  }
  best <- .multilpa_select_start(ifelse(degenerate, -Inf, final_ll), converged,
                                 select_start)
  chosen <- refined[[best]]
  # One row per seed of the model without random effects, then one per
  # Gaussian end point (censored outcomes) and per perturbed start
  # (`perturbed_from` names the row it was perturbed from).
  rows <- c(refined_at, seq_along(extra_kind) + length(seeds))
  starts <- data.frame(
    start = seq_len(length(seeds) + length(extra_kind)),
    kind = c(vapply(seeds, `[[`, character(1), "kind"), extra_kind),
    perturbed_from = c(rep(NA_integer_, length(seeds)), as.integer(extra_from)),
    seed_log_likelihood = c(seed_ll, rep(NA_real_, length(extra_kind))),
    refined = FALSE, log_likelihood = NA_real_, converged = NA, degenerate = NA,
    rounds = NA_integer_, selected = FALSE)
  starts$refined[rows] <- TRUE
  starts$log_likelihood[rows] <- final_ll
  starts$converged[rows] <- converged
  starts$degenerate[rows] <- degenerate
  starts$rounds[rows] <- vapply(refined, function(r) {
    if (is.null(r)) NA_integer_ else as.integer(r$rounds)
  }, integer(1))
  starts$selected[rows[best]] <- TRUE
  if (!chosen$converged) {
    warning(warningCondition(sprintf(paste(
      "The selected start did not converge: %s. Raise `max_iter`, or",
      "`integration_points` when the modes are at fault."),
      if (chosen$modes_unconverged > 0L) sprintf(paste(
        "the posterior mode of the random effects was not found for %d",
        "person-class pairs, whose quadrature nodes are then badly placed"),
        chosen$modes_unconverged) else paste(
        "the gradient of the adaptive log likelihood is not zero where the",
        "search stopped")),
      class = "latents_unconverged", call = NULL))
  }
  replicated <- sum(!degenerate & abs(final_ll - chosen$log_likelihood) <= tolerance)
  .gi_assemble(spec, chosen, starts, replicated, tolerance)
}

#' How many starts are refined with the random effects
#'
#' A quarter of `n_starts`, and half of them for a binary outcome, whose
#' likelihood has more local maxima for the perturbed starts to find: in a
#' recovery design (600 persons, eight occasions, a random intercept and
#' slope, two classes) two refinements stopped below the maximum in 2 of 25
#' samples, by 0.6 and 2.3, and four in none. Half also for a censored
#' outcome (400 persons, four occasions, a random intercept and slope: two
#' refinements stopped below the highest maximum found in 7 of 50 samples,
#' by 1.4 on average) and for a two-part one.
#' @param spec The integrated specification.
#' @param n_starts The number of starts asked for.
#' @return A positive integer.
#' @noRd
.gi_n_refined <- function(spec, n_starts) {
  share <- if (spec$family %in% c("binomial", "two_part", "censored_normal")) 1 / 2 else
    1 / 4
  max(1L, as.integer(ceiling(n_starts * share)))
}

#' Whether a refined start is a degenerate solution
#'
#' The regression mixture's screen (`.mixture_em()`): a class with fewer rows
#' than its own parameters (its coefficients and an intercept, or its
#' thresholds), a censored-normal residual variance on its floor, or a beta
#' precision at its ceiling.
#' @param spec The integrated specification.
#' @param refined A result of `.gi_maximize()`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gi_degenerate <- function(spec, refined) {
  # A two-part outcome's observations are its binary rows: the continuous
  # rows repeat the positive ones.
  counted <- if (.tp_is(spec)) spec$group_index[spec$part_binary] else spec$group_index
  sizes <- colSums(refined$posterior[counted, , drop = FALSE])
  class_parameters <- ncol(spec$x) +
    if (identical(spec$family, "ordinal") && !.ordinal_shared(spec)) {
      spec$n_categories - 1L
    } else 1L
  theta <- .gi_pack(spec, refined$params)
  residual <- startsWith(names(theta), "log_sigma.")
  # A beta class that fits its rows exactly: the precision at its ceiling
  # (`.latents_beta_precision_ceiling()`), as in the model without random
  # effects.
  spike <- .mixture_beta(spec$family) &&
    any(refined$params$sigma2 >= spec$precision_ceiling * (1 - 1e-6))
  any(sizes < class_parameters) || spike ||
    any(theta[residual] <= .gi_lower(spec, theta)[residual] + 1e-6)
}

#' Order the classes, evaluate at the final nodes and assemble the fit
#' @param keep_order Whether the classes keep the order of the start (a fit
#'   started from given estimates) and are not ordered by size.
#' @noRd
.gi_assemble <- function(spec, chosen, starts, replicated, tolerance,
                         keep_order = FALSE) {
  evaluation <- .gi_evaluate(spec, chosen$params, chosen$nodes)
  sizes <- colSums(evaluation$posterior)
  tie_break <- if (nrow(chosen$params$beta) > 0L) chosen$params$beta[1L, ] else
    chosen$params$thresholds[1L, ]
  order <- if (keep_order) seq_along(sizes) else order(-round(sizes, 8), tie_break)
  params <- .gi_permute(spec, chosen$params, order)
  # The modes found by the search go with their classes: the nodes are
  # placed from them, not from zero.
  blocks <- unlist(lapply(order, function(k) (k - 1L) * spec$n_groups + seq_len(spec$n_groups)))
  nodes <- .gi_locate(spec, params, start = .gi_warm_rows(chosen$nodes$warm, blocks))
  evaluation <- .gi_evaluate(spec, params, nodes)
  theta <- .gi_pack(spec, params)
  boundary <- names(theta)[theta <= .gi_lower(spec, theta) + 1e-6]
  singular <- .gi_singular_covariances(spec, params)
  # A two-part class without zeros or without positive amounts.
  separated <- character()
  if (.tp_is(spec)) {
    separation <- .tp_separation(spec, evaluation$posterior, names(theta))
    .tp_warn_separation(separation)
    separated <- separation$held
  }
  .gi_warn_separation(spec, params, evaluation$posterior)
  params$membership_separation <- .gi_membership_separated(spec, params)
  .gi_warn_membership_separation(params$membership_separation)
  if (length(boundary) || length(singular)) {
    described <- c(
      if (length(boundary)) sprintf(paste(
        "%s %s on %s lower bound (a random effect's standard deviation of 1e-4",
        "on the link scale, or a variance or dispersion at its floor), with no",
        "standard error"), paste(boundary, collapse = ", "),
        if (length(boundary) == 1L) "is" else "are",
        if (length(boundary) == 1L) "its" else "their"),
      if (length(singular)) sprintf(paste(
        "the random-effect covariance matrix of %s is singular (a correlation",
        "of 1 or -1)"), paste(singular, collapse = ", ")))
    warning(warningCondition(sprintf("%s: a boundary fit.",
                                     paste(described, collapse = "; ")),
                             class = "latents_random_boundary", call = NULL))
  }
  accuracy <- if (.gi_monte_carlo(spec)) {
    .gi_monte_carlo_accuracy(spec, params, nodes, evaluation)
  } else {
    .gi_product_accuracy(spec, params, nodes, evaluation)
  }
  quadrature_change <- accuracy$change
  list(spec = spec, params = params, nodes = nodes, evaluation = evaluation,
       log_likelihood = evaluation$log_likelihood, n_parameters = length(theta),
       converged = chosen$converged && nodes$converged, rounds = chosen$rounds,
       gain = chosen$gain, modes_unconverged = sum(!nodes$unit_converged),
       starts = starts, boundary = boundary, separated = separated,
       singular_covariance = singular,
       n_best_replicated = replicated, replication_tolerance = tolerance,
       quadrature_change = quadrature_change, integration_se = accuracy$se)
}

#' The accuracy of a product Gauss-Hermite rule at the estimates
#'
#' The log likelihood under a rule with four more points per random effect,
#' nodes placed afresh. Whole product rules, as the fit's: see `.agh_rule()`
#' on why an adaptive rule is not pruned.
#' @return A list with `change`; warns (`latents_quadrature_inaccurate`)
#'   above `.gi_quadrature_tolerance()`.
#' @noRd
.gi_product_accuracy <- function(spec, params, nodes, evaluation) {
  finer <- spec
  finer$rule <- .agh_rule(spec$integration_points + 4L, spec$n_random)
  check <- .gi_evaluate(finer, params,
                        .gi_locate(finer, params, start = nodes$warm))$log_likelihood
  quadrature_change <- check - evaluation$log_likelihood
  if (abs(quadrature_change) > .gi_quadrature_tolerance()) {
    warning(warningCondition(sprintf(paste(
      "%d quadrature points per random effect are too few here: %d points",
      "change the log likelihood at the estimates by %.3g, so the estimates",
      "are those of the rule more than of the model. Raise `integration_points`."),
      spec$integration_points, spec$integration_points + 4L, quadrature_change),
      class = "latents_quadrature_inaccurate", call = NULL))
  }
  list(change = quadrature_change, se = NULL)
}

#' Monte Carlo standard error of the log likelihood at fixed parameters
#'
#' Each person has draws of its own (`.agh_rule_monte_carlo()`), so the
#' errors of the persons' log likelihoods are independent and the variance
#' of their sum is the sum of their variances. A person's is estimated from
#' two independent rules of the same number of draws, the fit's and another:
#' half the squared difference of its two log likelihoods, which is unbiased
#' whatever the draws are, quasi-random ones included (the sample variance
#' of a person's weighted draws would describe random draws, and overstate
#' the error of quasi-random ones). One difference says little about one
#' person; the sum over the persons is the estimate.
#' @param evaluation,other Results of `.gi_evaluate()` at the same
#'   parameters under two independent rules of the same number of draws.
#' @return The standard error of the log likelihood under either rule.
#' @noRd
.gi_monte_carlo_se <- function(evaluation, other) {
  stopifnot("the two evaluations must be of the same persons" =
              length(evaluation$unit_log_likelihood) == length(other$unit_log_likelihood))
  sqrt(sum((evaluation$unit_log_likelihood - other$unit_log_likelihood)^2) / 2)
}

#' Monte Carlo standard error of the log likelihood beyond which a fit warns
#'
#' A tenth: information criteria and likelihood-ratio statistics are read to
#' their first decimal, which two fits with standard errors below this
#' leave as it is to within a few units.
#' @noRd
.gi_monte_carlo_tolerance <- function() 0.1

#' The accuracy of a Monte Carlo rule at the estimates
#'
#' The log likelihood under an independent rule of the same number of draws
#' (the next seed), nodes placed afresh: its change, and from the persons'
#' differences the Monte Carlo standard error (`.gi_monte_carlo_se()`).
#' @return A list with `change` and `se`; warns
#'   (`latents_quadrature_inaccurate`) when the standard error is above
#'   `.gi_monte_carlo_tolerance()`.
#' @noRd
.gi_monte_carlo_accuracy <- function(spec, params, nodes, evaluation) {
  other <- spec
  other$rule <- .agh_rule_monte_carlo(spec$integration_points, spec$n_random,
                                      spec$integration_seed + 1L, n_sets = spec$n_groups,
                                      sequence = spec$rule$sequence)
  check <- .gi_evaluate(other, params, .gi_locate(other, params, start = nodes$warm))
  se <- .gi_monte_carlo_se(evaluation, check)
  if (se > .gi_monte_carlo_tolerance()) {
    warning(warningCondition(sprintf(paste(
      "The Monte Carlo integration is not accurate here: the log likelihood at the",
      "estimates has a Monte Carlo standard error of %.3g with %d draws (above %g).",
      "Raise the draws (`integration_points = c(montecarlo = n)`)."),
      se, spec$integration_points, .gi_monte_carlo_tolerance()),
      class = "latents_quadrature_inaccurate", call = NULL))
  }
  list(change = check$log_likelihood - evaluation$log_likelihood, se = se)
}

#' Classes of a binary outcome whose coefficients have no finite maximum
#'
#' A class whose outcome the predictors determine (one side of a value of x
#' all ones, the other all zeros) has a likelihood that rises towards a limit
#' as its coefficients run to infinity: the search stops somewhere on the
#' flat part. Such a class has a fitted logit or probit (random effects
#' at zero) beyond `.mixture_extreme_predictor()`, or a curvature that has
#' vanished along some direction (`.mixture_flat_curvature()`), for a search
#' that stopped before that bound. Both are free of the predictors' units.
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param posterior Persons-by-classes posterior probabilities.
#' @return The numbers of the classes concerned; none for another family.
#' @noRd
.gi_separated_classes <- function(spec, params, posterior) {
  if (!identical(spec$family, "binomial")) return(integer())
  eta <- .mixture_linear_predictors(spec, params)
  bound <- .mixture_extreme_predictor(.mixture_link(spec))
  trials <- rep_len(spec$trials %||% 1, spec$n)
  design <- spec$x
  separated <- vapply(seq_len(spec$n_classes), function(k) {
    if (any(abs(eta[, k]) > bound)) return(TRUE)
    if (ncol(design) == 0L) return(FALSE)
    weight <- posterior[spec$group_index, k] * trials
    # The outcome's variance per trial: the curvature's weight for the logit,
    # and vanishing with it for the probit.
    tail <- if (.mixture_probit(spec)) stats::pnorm(-abs(eta[, k])) else
      stats::plogis(-abs(eta[, k]))
    .mixture_flat_curvature(crossprod(design, weight * tail * (1 - tail) * design),
                            crossprod(design, weight * design))
  }, logical(1))
  which(separated)
}

#' Warn about the classes of `.gi_separated_classes()`
#'
#' The warning is all that happens: estimates, standard errors and the choice
#' of the solution are those of the fit without it.
#' @inheritParams .gi_separated_classes
#' @return `NULL`, invisibly.
#' @noRd
.gi_warn_separation <- function(spec, params, posterior) {
  classes <- .gi_separated_classes(spec, params, posterior)
  if (length(classes) == 0L) return(invisible(NULL))
  warning(warningCondition(sprintf(paste(
    "Class %s: the predictors separate the outcome almost perfectly, so the",
    "coefficients have no finite estimate. Their reported size is only where",
    "the search stopped; other values fit equally well. Do not interpret these",
    "coefficients, their standard errors, intervals or p-values."),
    paste(classes, collapse = ", ")),
    class = "latents_separation", call = NULL))
  invisible(NULL)
}

#' Whether the membership covariates separate the classes
#'
#' The membership coefficients of an integrated model are coordinates of the
#' quasi-Newton search, not the result of the multinomial M step whose fitter
#' reports separation for a regression mixture without random effects
#' (`.mixture_multinomial()`), so the flag is set here, by that fitter's rule:
#' a person whose prior probability of some class is below `exp(-30)`. When a
#' value of a covariate divides the persons into the classes, the likelihood
#' rises towards a limit as the membership coefficients run to infinity and
#' the search stops somewhere on the flat part (Mplus fixes such logits and
#' says so).
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @return `TRUE` or `FALSE`; `FALSE` without membership covariates.
#' @noRd
.gi_membership_separated <- function(spec, params) {
  if (isTRUE(spec$intercept_only) || spec$n_classes < 2L) return(FALSE)
  any(.mixture_log_softmax(spec$w, params$gamma) < -30)
}

#' Membership coefficients without a finite estimate
#'
#' Under `.gi_membership_separated()` the coefficients of a class whose logit
#' against the first class is beyond 30 in size for some person have run off
#' along a flat direction: the scores of those coordinates are zero and the
#' information matrix is singular. They are held where the search stopped,
#' with no standard error, and the standard errors of the other parameters
#' are conditional on them, which is what Mplus reports for such a solution
#' ("multinomial logit parameters were fixed to avoid singularity of the
#' information matrix"). Without it no parameter would have a standard error.
#' @param spec The integrated specification.
#' @param params The parameter list.
#' @param coordinates The names of the packed parameter vector.
#' @return The names of the held membership coordinates; none without
#'   separation.
#' @noRd
.gi_membership_held <- function(spec, params, coordinates) {
  if (!isTRUE(params$membership_separation)) return(character())
  logits <- abs(spec$w %*% params$gamma)
  classes <- which(apply(logits, 2L, max) > 30)
  unlist(lapply(classes, function(k) {
    grep(sprintf("^membership\\.class_%d\\.", k), coordinates, value = TRUE)
  })) %||% character()
}

#' Warn that the membership covariates separate the classes
#'
#' The warning changes nothing: the estimates and the choice of the solution
#' are those of the fit without it. The standard errors follow the flag
#' (`.gi_membership_held()`), not the warning.
#' @param separated The value of `.gi_membership_separated()`.
#' @return `NULL`, invisibly.
#' @noRd
.gi_warn_membership_separation <- function(separated) {
  if (!isTRUE(separated)) return(invisible(NULL))
  warning(warningCondition(paste(
    "The membership covariates separate the classes almost perfectly: some",
    "person's prior probability of a class is below exp(-30), so the membership",
    "coefficients have no finite estimate. Their reported size is only where",
    "the search stopped; other values fit equally well. They are reported",
    "without standard errors, and the standard errors of the other parameters",
    "hold them fixed."),
    class = "latents_separation", call = NULL))
  invisible(NULL)
}

#' Largest change of the log likelihood under a finer rule that goes unremarked
#'
#' A hundredth of a log-likelihood unit: below it no information criterion or
#' likelihood ratio moves in its second decimal.
#' @noRd
.gi_quadrature_tolerance <- function() 1e-2

#' Classes whose random-effect covariance matrix is singular
#'
#' A covariance matrix is singular when two random effects correlate at 1 or
#' -1 though no Cholesky diagonal is on its bound: the matrix has fewer
#' dimensions than random effects. It is judged on the correlation matrix,
#' whose smallest eigenvalue is then below 1e-6.
#' @return The owners (`"class_k"`, or `"all classes"`) of singular matrices.
#' @noRd
.gi_singular_covariances <- function(spec, params) {
  if (spec$n_random == 1L) return(character())
  owners <- if (identical(spec$random_covariance, "equal")) "all classes" else
    paste0("class_", seq_len(spec$n_classes))
  singular <- vapply(.gi_covariances(params), function(covariance) {
    spread <- sqrt(diag(covariance))
    min(eigen(covariance / tcrossprod(spread), symmetric = TRUE,
              only.values = TRUE)$values) < 1e-6
  }, logical(1))
  owners[singular]
}

# ---------------------------------------------------------------------------
# Inference

#' Covariance of the integrated growth-mixture estimates
#'
#' The observed information is minus the Jacobian of the score of the
#' adaptive log likelihood (the nodes re-placed at every differenced point,
#' so the dependence of the score on where the nodes sit is in it), by
#' central differences with each coordinate's step a thousandth of its
#' standard-error scale (as for the Gaussian growth mixture); the robust
#' covariance is the sandwich with the persons'
#' scores (CR1), and the OPG the inverse cross-product of the scores.
#' Coordinates on a lower bound are held there and have no variance.
#' @param fit The assembled fit.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `theta`, `vcov`, `vcov_type`, `information` and
#'   `score_norm`.
#' @noRd
.gi_inference <- function(fit, vcov_type = c("observed", "robust", "opg")) {
  vcov_type <- .latents_match_formal(vcov_type)
  spec <- fit$spec
  params <- fit$params
  nodes <- fit$nodes
  expanded <- .gi_expand(spec, ncol(nodes$log_weight))
  theta <- .gi_pack(spec, params)
  scores <- .gi_evaluate(spec, params, nodes, scores = TRUE, expanded = expanded)$scores
  n_units <- nrow(scores)
  # Held: on a lower bound, of a two-part class without zeros or without
  # positive amounts (`.tp_separation()`), or the membership coefficients of
  # a class the covariates separate (`.gi_membership_held()`).
  held <- c(fit$boundary, fit$separated, .gi_membership_held(spec, params, names(theta)))
  free <- !names(theta) %in% held
  if (identical(vcov_type, "robust")) {
    # The coordinates held on a bound have no variance and are not counted.
    .multilpa_require_clusters(n_units, max(sum(free), 1L), "A robust growth covariance",
                               unit = "independent units")
  }
  # The score of the adaptive log likelihood: the nodes follow the point.
  adaptive <- .gi_adaptive(spec, params, nodes$warm)
  total <- function(v) {
    result <- adaptive(v, scores = TRUE)
    if (is.null(result)) rep(NA_real_, length(v)) else colSums(result$scores)
  }
  information <- if (identical(vcov_type, "opg")) crossprod(scores) else
    .inference_score_information(total, theta, 1e-3, scheme = "central",
                                 h_rule = "scaled", scale = 1 / sqrt(colSums(scores^2)))
  dimnames(information) <- list(names(theta), names(theta))
  inverse <- matrix(0, length(theta), length(theta))
  inverse[free, free] <- .gi_invert(spec, information[free, free, drop = FALSE])
  vcov <- inverse
  if (identical(vcov_type, "robust")) {
    vcov[free, free] <- .inference_sandwich(inverse[free, free, drop = FALSE],
                                            crossprod(scores[, free, drop = FALSE]),
                                            n_units)
  }
  dimnames(vcov) <- list(names(theta), names(theta))
  list(theta = theta, vcov = .growth_unreported_held(vcov, held),
       vcov_type = vcov_type, information = information,
       score_norm = max(abs(colSums(scores))))
}

#' Invert the information of the free coordinates
#'
#' As `.mixture_invert()`. For a two-part outcome the estimate is first
#' checked for local identification: the information is a numerical
#' derivative of the score, exact to about seven digits, so along a
#' direction in which the likelihood is flat (a random effect of one part
#' the persons' rows cannot tell from another parameter) its curvature is
#' rounding of either sign, and the rule of `.mixture_invert()` (1e-10) lets
#' a positive one through as a standard error of thousands. A smallest
#' eigenvalue of the unit-diagonal information below
#' `.gi_flat_information()` is no curvature.
#' @param spec The integrated specification.
#' @param information The information of the free coordinates.
#' @return Its inverse, or a matrix of `NA` with a
#'   `latents_singular_information` warning.
#' @noRd
.gi_invert <- function(spec, information) {
  if (!.tp_is(spec) || !.gi_flat_direction(information)) {
    return(.mixture_invert(information))
  }
  warning(warningCondition(paste(
    "The information matrix has no curvature in some direction: the model is",
    "not identified at this estimate (random effects of the two parts that",
    "the persons' rows cannot tell from other parameters, say). The standard",
    "errors are NA."),
    class = "latents_singular_information", call = NULL))
  matrix(NA_real_, nrow(information), ncol(information))
}

#' Relative curvature below which a direction of the likelihood is flat
#' @noRd
.gi_flat_information <- function() 1e-7

#' Whether an information matrix is flat in some direction
#' @param information A symmetric information matrix.
#' @return `TRUE` when it is finite with a positive diagonal and the smallest
#'   eigenvalue of its unit-diagonal form is at most `.gi_flat_information()`
#'   times the largest; `FALSE` otherwise (`.mixture_invert()` then judges
#'   it).
#' @noRd
.gi_flat_direction <- function(information) {
  diagonal <- diag(information)
  if (length(diagonal) == 0L || any(!is.finite(information)) || any(diagonal <= 0)) {
    return(FALSE)
  }
  scale <- 1 / sqrt(diagonal)
  values <- eigen(information * tcrossprod(scale), symmetric = TRUE,
                  only.values = TRUE)$values
  min(values) <= .gi_flat_information() * max(abs(values))
}

#' The natural family parameters: thresholds, log variances or dispersions,
#' inflation logits and slopes
#'
#' The parameters the row densities read directly, in a fixed order: the
#' threshold matrix by column (ordinal); the log variance (censored normal),
#' log dispersion (negative binomial) or log precision (beta) of every class,
#' or of every occasion and class; the inflation logit of every class and the inflation
#' slopes (zero-inflated).
#' @noRd
.gi_family_natural <- function(spec, params) {
  dispersion <- .gi_normal(spec$family) || .mixture_overdispersed(spec$family) ||
    .mixture_beta(spec$family)
  c(if (identical(spec$family, "ordinal")) as.vector(params$thresholds),
    if (dispersion) {
      log(if (.growth_is_occasion(spec)) as.vector(params$occasion_variance) else
        params$sigma2)
    },
    if (.mixture_zero_inflated(spec$family)) {
      c(stats::qlogis(params$inflation),
        if (.mixture_inflation_regressed(spec)) params$inflation_slopes)
    })
}

#' Per-person scores in the natural family parameters at fixed nodes
#'
#' @param spec The integrated specification; `expanded` repeats its rows
#'   over the nodes.
#' @param eta The (n M)-by-K linear predictors.
#' @param node_weight Per class, the rows-by-nodes products of the class and
#'   node posteriors of each row's person.
#' @return Persons by natural parameters, in `.gi_family_natural()` order.
#' @noRd
.gi_natural_scores <- function(spec, expanded, params, eta, node_weight) {
  n <- spec$n
  n_classes <- spec$n_classes
  n_nodes <- ncol(node_weight[[1L]])
  group <- spec$group_index
  # Posterior expectation over the nodes of a row derivative, per class.
  collapse <- function(values, k) {
    rowSums(.gi_weigh(node_weight[[k]], matrix(values, n, n_nodes)))
  }
  person <- function(values) rowsum(values, group, reorder = TRUE)
  blocks <- list()
  if (identical(spec$family, "ordinal")) {
    d <- .ordinal_derivatives(expanded, params, eta)
    n_thresholds <- nrow(params$thresholds)
    blocks$thresholds <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      upper <- collapse(d$upper[, k], k)
      lower <- collapse(d$lower[, k], k)
      person(vapply(seq_len(n_thresholds), function(c) {
        upper * (spec$y == c) + lower * (spec$y - 1L == c)
      }, numeric(n)))
    }))
  }
  if (.gi_normal(spec$family) || .mixture_overdispersed(spec$family) ||
      .mixture_beta(spec$family)) {
    row_score <- .gi_log_dispersion_scores(expanded, params, eta)
    occasion <- .growth_is_occasion(spec)
    n_slots <- if (occasion) length(spec$occasion_levels) else 1L
    blocks$dispersion <- do.call(cbind, lapply(seq_len(n_classes), function(k) {
      expected <- collapse(row_score[, k], k)
      slot <- if (occasion) spec$occasion_index else rep(1L, n)
      person(vapply(seq_len(n_slots), function(s) expected * (slot == s), numeric(n)))
    }))
  }
  if (.mixture_zero_inflated(spec$family)) {
    # d / d logit of log(pi + (1 - pi) f(0)) is the structural share less pi;
    # of log(1 - pi), for a positive count, -pi.
    pieces <- .gi_zero_inflated(expanded, params, eta)
    row_score <- (1 - pieces$count_state) - pieces$probability
    expected <- vapply(seq_len(n_classes), function(k) collapse(row_score[, k], k),
                       numeric(n))
    expected <- matrix(expected, n, n_classes)
    blocks$inflation <- person(expected)
    if (.mixture_inflation_regressed(spec)) {
      blocks$slopes <- person(spec$inflation_x * rowSums(expected))
    }
  }
  do.call(cbind, unname(blocks))
}

#' Row derivatives of the log density in the log variance, log dispersion or
#' log precision
#' @return A rows-by-classes matrix.
#' @noRd
.gi_log_dispersion_scores <- function(spec, params, eta) {
  if (.tp_is(spec)) return(.tp_log_variance_scores(spec, params, eta))
  if (.mixture_beta(spec$family)) return(.gi_beta(spec, params, eta)$score_log_precision)
  dispersion <- .gi_dispersion(spec, params, eta)
  if (.gi_normal(spec$family)) {
    # d / d log sigma^2 = (z^2 - 1) / 2 inside the bounds and -a lambda / 2
    # at a bound (a the standardized bound, lambda its inverse Mills ratio).
    sigma <- sqrt(dispersion)
    standardized <- (spec$y - eta) / sigma
    out <- (standardized^2 - 1) / 2
    sides <- list(list(rows = spec$y <= spec$bounds[["lower"]], sign = 1,
                       bound = spec$bounds[["lower"]]),
                  list(rows = spec$y >= spec$bounds[["upper"]], sign = -1,
                       bound = spec$bounds[["upper"]]))
    return(Reduce(function(current, side) {
      if (!any(side$rows)) return(current)
      a <- side$sign * (side$bound - eta[side$rows, , drop = FALSE]) /
        sigma[side$rows, , drop = FALSE]
      current[side$rows, ] <- -a * (.mixture_mills_excess(a) - a) / 2
      current
    }, sides, out))
  }
  # The mean stays a positive double: beyond that the row's density is zero
  # (or its derivative in the dispersion is), and its node has no weight.
  mu <- exp(pmin(pmax(eta, -700), 700))
  # The stable derivative takes one dispersion per column: apply it to the
  # rows of each distinct dispersion of each class.
  score <- matrix(0, nrow(eta), ncol(eta))
  invisible(lapply(seq_len(ncol(eta)), function(k) {
    distinct <- unique(dispersion[, k])
    slot <- match(dispersion[, k], distinct)
    lapply(seq_along(distinct), function(s) {
      rows <- which(slot == s)
      score[rows, k] <<- .latents_negative_binomial_dispersion_derivatives(
        spec$y[rows], matrix(mu[rows, k], ncol = 1L), distinct[[s]])$score[, 1L]
    })
  }))
  if (.mixture_zero_inflated(spec$family)) {
    score <- .gi_weigh(.gi_zero_inflated(spec, params, eta)$count_state, score)
  }
  score
}
