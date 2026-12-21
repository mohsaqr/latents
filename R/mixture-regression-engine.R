# Estimation engine for finite mixtures of regressions.
#
# One likelihood covers three nestings. Write f_k(y_i) for the density of row i
# under the regression of class k.
#
#   "observation"  every row has its own class:
#                  L = prod_i sum_k pi_ik f_k(y_i)
#   "group"        every row of a group shares one class:
#                  L = prod_j sum_k pi_jk prod_{i in j} f_k(y_i)
#   "two-level"    rows have their own class, and a group class h shifts how
#                  probable each class is for the rows of its groups:
#                  L = prod_j sum_h eta_jh prod_{i in j} sum_k pi_ik|h f_k(y_i)
#
# The class probabilities are multinomial logits of the membership covariates,
# with the first class as the reference. In the two-level model each group
# class has its own intercepts and the covariate slopes are shared.
#
# Everything is estimated by EM. The regression M-step maximizes the
# posterior-weighted complete-data likelihood by Newton-Raphson, which for the
# Gaussian family is a single weighted least-squares solve; the mixing M-step
# is a weighted multinomial logit fitted to the posterior counts.
#
# References: DeSarbo, W. S., & Cron, W. L. (1988). A maximum likelihood
# methodology for clusterwise linear regression. Journal of Classification, 5,
# 249-282. Wedel, M., & DeSarbo, W. S. (1995). A mixture likelihood approach
# for generalized linear models. Journal of Classification, 12, 21-55.
# Lambert, D. (1992). Zero-inflated Poisson regression, with an application
# to defects in manufacturing. Technometrics, 34, 1-14. Greene, W. H. (1994).
# Accounting for excess zeros and sample selection in Poisson and negative
# binomial regression models (Working Paper EC-94-10). New York University.
# Vermunt, J. K. (2003). Multilevel latent class models. Sociological
# Methodology, 33, 213-239. Ferrari, S., & Cribari-Neto, F. (2004). Beta
# regression for modelling rates and proportions. Journal of Applied
# Statistics, 31, 799-815. Gruen, B., Kosmidis, I., & Zeileis, A. (2012).
# Extended beta regression in R: Shaken, stirred, mixed, and partitioned.
# Journal of Statistical Software, 48(11), 1-25.

#' Stable log(1 + exp(x))
#' @param x Numeric vector.
#' @return Numeric vector of the same length.
#' @noRd
.mixture_log1pexp <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

#' Linear predictors of every class
#' @param spec The model specification from `.mixture_spec()`.
#' @param params The parameter list.
#' @return An `n x K` matrix.
#' @noRd
.mixture_linear_predictors <- function(spec, params) {
  design <- spec$x
  common_design <- spec$z
  coefficients <- params$beta
  intercept <- match("(Intercept)", colnames(design), nomatch = 0L)
  if (intercept > 0L && nrow(design) > 0L &&
      (any(abs(design) > 1e6) || any(abs(common_design) > 1e6))) {
    center <- function(matrix) {
      if (ncol(matrix) == 0L) return(numeric())
      means <- colMeans(matrix)
      spread <- apply(abs(sweep(matrix, 2L, means, "-")), 2L, max)
      means[abs(means) <= 1e6 | abs(means) <= 1e4 * spread] <- 0
      means
    }
    x_center <- center(design)
    z_center <- center(common_design)
    if (any(c(x_center, z_center) != 0)) {
      # Avoid a different large-intercept cancellation on every row. Any
      # unavoidable rounding of the raw intercept remains one common shift.
      coefficients[intercept, ] <- coefficients[intercept, ] +
        as.vector(crossprod(x_center, coefficients)) + sum(z_center * params$common)
      design <- sweep(design, 2L, x_center, "-")
      if (ncol(common_design) > 0L) common_design <- sweep(common_design, 2L, z_center, "-")
    }
  }
  eta <- design %*% coefficients
  if (ncol(common_design) > 0L) eta <- eta + drop(common_design %*% params$common)
  eta + spec$offset
}

#' Log density of every row under every class
#' @param spec The model specification.
#' @param params The parameter list.
#' @return An `n x K` matrix of log densities.
#' @noRd
.mixture_log_density <- function(spec, params) {
  # A nominal outcome has one linear predictor per category but the first in
  # every class, so its density has its own block.
  if (identical(spec$family, "nominal")) return(.nominal_log_density(spec, params))
  eta <- .mixture_linear_predictors(spec, params)
  y <- spec$y
  switch(spec$family,
    gaussian = {
      sigma2 <- matrix(params$sigma2, nrow(eta), ncol(eta), byrow = TRUE)
      -0.5 * (log(2 * pi * sigma2) + (y - eta)^2 / sigma2)
    },
    binomial = if (.mixture_probit(spec)) {
      .mixture_probit_pieces(y, spec$trials, eta, derivatives = FALSE)$log_density +
        spec$log_normalizer
    } else y * eta - spec$trials * .mixture_log1pexp(eta) + spec$log_normalizer,
    poisson = matrix(stats::dpois(y, exp(eta), log = TRUE), nrow(eta), ncol(eta)),
    negative_binomial = .mixture_negative_binomial_log_density(
      y, exp(eta), matrix(params$sigma2, nrow(eta), ncol(eta), byrow = TRUE)),
    beta = .mixture_beta_pieces(y, eta, params$sigma2, derivatives = FALSE)$log_density,
    zero_inflated_poisson = ,
    zero_inflated_negative_binomial = .mixture_zero_inflated_log_density(
      y, .mixture_count_log_density(spec, params, eta),
      .mixture_inflation_probability(spec, params)),
    ordinal = .ordinal_log_density(spec, params, eta),
    censored_normal = .mixture_censored_pieces(spec$y, eta, params$sigma2, spec$bounds,
                                               derivatives = FALSE)$log_density)
}

#' Censored-normal (Tobit) log density and its derivatives
#'
#' A latent normal outcome with mean eta and standard deviation sigma,
#' observed at the censoring point when it lies beyond it (Tobin, 1958). A
#' row inside the bounds has the normal density; a row at the lower bound c
#' has log Phi(a), a = (c - eta) / sigma, and one at the upper bound d has
#' log Phi(b), b = (eta - d) / sigma. With lambda = phi / Phi (the inverse
#' Mills ratio, in logs so that it stays finite far in the tail), the
#' derivatives at a bound are, in eta, -/+ lambda / sigma and the
#' information lambda (a + lambda) / sigma^2 (positive: log Phi is concave),
#' and, in s = log sigma, -a lambda and a lambda (1 - a (a + lambda)), which
#' can be positive.
#'
#' @param y The outcome, one per row.
#' @param eta Means, rows by classes.
#' @param sigma2 Variances, one per class.
#' @param bounds `c(lower =, upper =)`, infinite on an uncensored side.
#' @param derivatives Whether to compute the derivatives too.
#' @return A list of rows-by-classes matrices: `log_density`, and with
#'   `derivatives`, `gradient` and `weight` (the first and minus the second
#'   derivative in eta) and `score_log_sigma` and `curvature_log_sigma` (the
#'   first and second derivative in log sigma).
#' @references Tobin, J. (1958). Estimation of relationships for limited
#'   dependent variables. Econometrica, 26(1), 24-36.
#' @noRd
.mixture_censored_pieces <- function(y, eta, sigma2, bounds, derivatives = TRUE) {
  sigma <- matrix(sqrt(sigma2), nrow(eta), ncol(eta), byrow = TRUE)
  standardized <- (y - eta) / sigma
  out <- list(log_density = -0.5 * log(2 * pi) - log(sigma) - standardized^2 / 2)
  if (derivatives) {
    out$gradient <- standardized / sigma
    out$weight <- 1 / sigma^2
    out$score_log_sigma <- standardized^2 - 1
    out$curvature_log_sigma <- -2 * standardized^2
  }
  censored <- list(list(rows = y <= bounds[["lower"]], sign = -1,
                        point = (bounds[["lower"]] - eta) / sigma),
                   list(rows = y >= bounds[["upper"]], sign = 1,
                        point = (eta - bounds[["upper"]]) / sigma))
  # The two sides fill disjoint rows of the same matrices.
  Reduce(function(pieces, side) {
    rows <- side$rows
    if (!any(rows)) return(pieces)
    a <- side$point[rows, , drop = FALSE]
    pieces$log_density[rows, ] <- stats::pnorm(a, log.p = TRUE)
    if (!derivatives) return(pieces)
    s <- sigma[rows, , drop = FALSE]
    excess <- .mixture_mills_excess(a)
    mills <- excess - a
    pieces$gradient[rows, ] <- side$sign * mills / s
    pieces$weight[rows, ] <- mills * excess / s^2
    pieces$score_log_sigma[rows, ] <- -a * mills
    pieces$curvature_log_sigma[rows, ] <- a * mills * (1 - a * excess)
    pieces
  }, censored, out)
}

#' Beta log density and its derivatives, mean on the logit scale
#'
#' A proportion y in (0, 1) with mean mu = plogis(eta) and precision phi
#' (Ferrari and Cribari-Neto, 2004): y ~ Beta(mu phi, (1 - mu) phi), variance
#' mu (1 - mu) / (1 + phi). With y* = logit(y), mu* = digamma(mu phi) -
#' digamma((1 - mu) phi) and m = mu (1 - mu), d log f / d eta = phi m (y* -
#' mu*). The second derivative in eta changes sign with y, so the curvature
#' weight is the expected information, phi^2 m^2 (trigamma(mu phi) +
#' trigamma((1 - mu) phi)), which is positive: Fisher scoring, each step an
#' ascent direction. In s = log phi the score is phi (digamma(phi) - mu
#' digamma(mu phi) - (1 - mu) digamma((1 - mu) phi) + mu log y + (1 - mu)
#' log(1 - y)), and the second derivative that score plus phi^2
#' (trigamma(phi) - mu^2 trigamma(mu phi) - (1 - mu)^2 trigamma((1 - mu)
#' phi)); the bracket is negative (the density is log-concave in its two
#' shapes, hence along the ray of a fixed mean).
#'
#' @param y Proportions, one per row.
#' @param eta Logits of the means, rows by classes.
#' @param precision Precisions, one per class.
#' @param derivatives Whether to compute the derivatives too.
#' @return A list of rows-by-classes matrices: `log_density` and, with
#'   `derivatives`, `gradient` and `weight` (in eta) and `score_log_precision`
#'   and `curvature_log_precision`.
#' @references Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for
#'   modelling rates and proportions. Journal of Applied Statistics, 31,
#'   799-815.
#' @noRd
.mixture_beta_pieces <- function(y, eta, precision, derivatives = TRUE) {
  phi <- matrix(precision, nrow(eta), ncol(eta), byrow = TRUE)
  mu <- stats::plogis(eta)
  # 1 - plogis(eta) loses the upper tail to rounding; plogis(-eta) keeps it.
  other <- stats::plogis(-eta)
  log_y <- matrix(log(y), nrow(eta), ncol(eta))
  log_other <- matrix(log1p(-y), nrow(eta), ncol(eta))
  first <- mu * phi
  second <- other * phi
  # `stats::dbeta()` evaluates the density from the binomial deviance: the
  # log gammas of a large precision would cancel and lose its last digits.
  out <- list(log_density = matrix(
    stats::dbeta(matrix(y, nrow(eta), ncol(eta)), first, second, log = TRUE),
    nrow(eta), ncol(eta)))
  if (!derivatives) return(out)
  slope <- mu * other
  out$gradient <- phi * slope * (log_y - log_other - digamma(first) + digamma(second))
  out$weight <- phi^2 * slope^2 * (trigamma(first) + trigamma(second))
  out$score_log_precision <- phi * (digamma(phi) - mu * digamma(first) -
                                      other * digamma(second) + mu * log_y +
                                      other * log_other)
  out$curvature_log_precision <- out$score_log_precision +
    phi^2 * (trigamma(phi) - mu^2 * trigamma(first) - other^2 * trigamma(second))
  out
}

#' Score and curvature of a (zero-inflated) NB2 log density in log alpha
#'
#' Under zero inflation a zero counts towards the dispersion only as far as it
#' is not structural: with s the structural-zero probability and g, h the
#' count part's first and second derivatives in log alpha, d log f = (1 - s) g
#' and d2 log f = (1 - s) h + s (1 - s) g^2, since s moves with log alpha as
#' -s (1 - s) g (review 2026-12-11: the sign of the second term was wrong).
#' @param y Counts.
#' @param mu Means, rows by classes.
#' @param alpha Dispersions, one per class.
#' @param inflation `NULL`, or structural-zero probabilities (one per class, or
#'   rows by classes).
#' @return A list of rows-by-classes matrices `score` and `curvature`.
#' @noRd
.mixture_dispersion_terms <- function(y, mu, alpha, inflation = NULL) {
  derivatives <- .latents_negative_binomial_dispersion_derivatives(y, mu, alpha)
  if (is.null(inflation)) return(derivatives[c("score", "curvature")])
  share <- .mixture_structural_zero(
    y, .mixture_negative_binomial_log_density(
      y, mu, matrix(alpha, nrow(mu), ncol(mu), byrow = TRUE)), inflation)
  list(score = (1 - share) * derivatives$score,
       curvature = (1 - share) * (derivatives$curvature +
                                    share * derivatives$score^2))
}

#' The inverse Mills ratio's excess over the standardized bound
#'
#' For a bound at a, the inverse Mills ratio is lambda = dnorm(a) / pnorm(a)
#' and the Tobit information needs a + lambda, which tends to -1 / a as a
#' goes to minus infinity. The log-density difference that gives lambda loses
#' that residual to rounding below about a = -1e3; there the excess comes from
#' Laplace's continued fraction for the Mills ratio, 1 / (x + 2 / (x + 3 / (x
#' + ...))) at x = -a, exact to rounding for x > 8 with 80 terms.
#' @param a Standardized bounds.
#' @return a + lambda, elementwise, with the shape of `a`.
#' @noRd
.mixture_mills_excess <- function(a) {
  out <- exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE)) + a
  far <- a < -8
  if (any(far)) {
    x <- -a[far]
    out[far] <- Reduce(function(tail, k) k / (x + tail), 80:2, 0) |>
      (\(tail) 1 / (x + tail))()
  }
  out
}

#' The link of a binomial or ordinal outcome
#'
#' `"probit"` when the fit asked for it; otherwise `"logit"`. A logit fit
#' records no link, so its specification is the one it has always been.
#' @param spec The model specification.
#' @return `"logit"` or `"probit"`.
#' @noRd
.mixture_link <- function(spec) spec$link %||% "logit"

#' Whether a binomial or ordinal outcome has the probit link
#' @param spec The model specification.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mixture_probit <- function(spec) identical(spec$link, "probit")

#' The response probability of a binary outcome under its link
#' @param eta Linear predictors.
#' @param link `"logit"` or `"probit"`.
#' @return Probabilities, the shape of `eta`.
#' @noRd
.mixture_inverse_link <- function(eta, link = "logit") {
  if (identical(link, "probit")) stats::pnorm(eta) else stats::plogis(eta)
}

#' The size of a linear predictor beyond which a class is called separating
#'
#' A logit of 30, or the probit predictor of the same scale: the logistic
#' distribution's standard deviation is pi / sqrt(3) times the normal's, so
#' probit coefficients are that much smaller than logit ones (Amemiya,
#' 1981), and 30 / (pi / sqrt(3)), about 16.5, is the probit's bound. (Its
#' tail probability there is far smaller than the logit's at 30: matching
#' probabilities instead, about 7.4, would call ordinary probit fits with a
#' wide predictor separating.)
#' @param link `"logit"` or `"probit"`.
#' @return A positive number.
#' @references Amemiya, T. (1981). Qualitative response models: A survey.
#'   Journal of Economic Literature, 19(4), 1483-1536.
#' @noRd
.mixture_extreme_predictor <- function(link = "logit") {
  if (identical(link, "probit")) 30 / (pi / sqrt(3)) else 30
}

#' Binomial probit log density and its derivatives in eta
#'
#' With y successes of t trials and P = Phi(eta), log f = y log Phi(eta) +
#' (t - y) log Phi(-eta) (the binomial coefficient apart), each term in its
#' own tail so neither loses precision. With l1 = phi / Phi(eta) and l0 = phi
#' / Phi(-eta) (inverse Mills ratios, in logs), d log f / d eta = y l1 - (t
#' - y) l0 and -d2 log f / d eta2 = y l1 (eta + l1) + (t - y) l0 (l0 - eta),
#' both terms positive: log Phi is concave, so the class objective is too
#' and Newton's direction ascends. Far in the tail opposite to an outcome,
#' eta + l1 (or l0 - eta) is the small residual of two nearly equal numbers,
#' so it comes from `.mixture_mills_excess()` instead of that difference
#' (review 2026-12-11: at eta = -1e5 the difference gave a weight of -3170,
#' not 1).
#'
#' @param y Successes, one per row.
#' @param trials Trials, one per row.
#' @param eta Linear predictors, rows by classes.
#' @param derivatives Whether to compute the derivatives too.
#' @return A list of rows-by-classes matrices: `log_density` and, with
#'   `derivatives`, `gradient` and `weight`.
#' @references Bliss, C. I. (1934). The method of probits. Science, 79(2037),
#'   38-39.
#' @noRd
.mixture_probit_pieces <- function(y, trials, eta, derivatives = TRUE) {
  log_success <- stats::pnorm(eta, log.p = TRUE)
  log_failure <- stats::pnorm(eta, lower.tail = FALSE, log.p = TRUE)
  failures <- trials - y
  # 0 * log Phi is 0 even where log Phi is -Inf (an infinite predictor).
  weighted <- function(count, value) {
    count <- matrix(count, nrow(value), ncol(value))
    out <- count * value
    out[count == 0] <- 0
    out
  }
  out <- list(log_density = weighted(y, log_success) + weighted(failures, log_failure))
  if (!derivatives) return(out)
  log_phi <- stats::dnorm(eta, log = TRUE)
  success_excess <- .mixture_mills_excess(eta)
  failure_excess <- .mixture_mills_excess(-eta)
  success_ratio <- exp(log_phi - log_success)
  failure_ratio <- exp(log_phi - log_failure)
  # Beyond 8 in the opposite tail the ratio is the excess less the bound, free
  # of the rounding of two large log probabilities.
  success_ratio[eta < -8] <- (success_excess - eta)[eta < -8]
  failure_ratio[eta > 8] <- (failure_excess + eta)[eta > 8]
  out$gradient <- y * success_ratio - failures * failure_ratio
  out$weight <- y * success_ratio * success_excess +
    failures * failure_ratio * failure_excess
  out
}

#' Negative-binomial (NB2) log density, accurate near the Poisson limit
#'
#' With size r = 1 / alpha, log Gamma(y + r) - log Gamma(r) + r log(r / (r +
#' mu)) + y log(mu / (r + mu)) - log y!. Where alpha max(y, mu) < 1e-3 that
#' difference of large gamma terms carries rounding noise of about 1e-9 per
#' row (1e-7 over a few hundred rows at alpha = 1e-8), larger than the change
#' the dispersion step must resolve there; the Poisson log density plus the
#' fourth-order expansion of the NB-to-Poisson log ratio in alpha (whose
#' derivatives `.latents_negative_binomial_dispersion_derivatives()` uses) is
#' exact to about 4e-16 instead (review 2026-10-26, round 2, N4).
#'
#' @param y Counts, one per row.
#' @param mu Means, rows by classes.
#' @param alpha Dispersions, rows by classes.
#' @return A rows-by-classes matrix of log densities.
#' @noRd
.mixture_negative_binomial_log_density <- function(y, mu, alpha) {
  count <- matrix(y, nrow(mu), ncol(mu))
  out <- matrix(stats::dnbinom(count, size = 1 / alpha, mu = mu, log = TRUE),
                nrow(mu), ncol(mu))
  small <- alpha * pmax(count, mu) < 1e-3
  if (any(small)) {
    k <- count[small]
    m <- mu[small]
    a <- alpha[small]
    sums <- list(k * (k - 1) / 2, k * (k - 1) * (2 * k - 1) / 6,
                 (k * (k - 1) / 2)^2,
                 k * (k - 1) * (2 * k - 1) * (3 * k^2 - 3 * k - 1) / 30)
    ratio <- Reduce(`+`, lapply(seq_len(4L), function(order) {
      (-1)^(order + 1) * a^order *
        ((sums[[order]] - k * m^order) / order + m^(order + 1) / (order + 1))
    }))
    out[small] <- stats::dpois(k, m, log = TRUE) + ratio
  }
  out
}

#' Lowest logit of a zero-inflation probability
#'
#' A class with no excess zeros has its probability at 0, a logit of minus
#' infinity. The estimate is held at this logit instead, as Mplus holds it,
#' and reported as a boundary.
#' @noRd
.latents_min_inflation_logit <- -15

#' Families with a structural-zero probability per class
#' @noRd
.mixture_zero_inflated <- function(family) {
  family %in% c("zero_inflated_poisson", "zero_inflated_negative_binomial")
}

#' Classes of a zero-inflated mixture with less than one positive count
#'
#' A zero-inflated class's structural-zero probability and count part are told
#' apart by its positive counts. A class whose posterior weight on them is
#' below one (its rows' counts all zero) has a likelihood that depends on its
#' count part and probability only through its probability of a zero, pi +
#' (1 - pi) f(0): flat along a ridge on which EM stops anywhere (a count
#' mean of 0.0025 with a probability of 0.36, or a log mean running to minus
#' infinity), so neither has a standard error (review 2026-12-11; the rule
#' of `.latents_inflation_unsupported()` for count indicators).
#' @param spec The model specification.
#' @param params The parameter list.
#' @return One logical per class; all `FALSE` for other families.
#' @noRd
.mixture_inflation_unsupported <- function(spec, params) {
  if (!.mixture_zero_inflated(spec$family)) return(rep(FALSE, spec$n_classes))
  tau <- .mixture_expectation(spec, params)$tau
  colSums(tau * (spec$y > 0)) < 1
}

#' Families with a normal residual whose variance `sigma2` holds per class
#' @noRd
.mixture_normal <- function(family) {
  family %in% c("gaussian", "censored_normal")
}

#' Families with a negative-binomial dispersion per class
#' @noRd
.mixture_overdispersed <- function(family) {
  family %in% c("negative_binomial", "zero_inflated_negative_binomial")
}

#' The family with a beta precision per class, held in `sigma2`
#' @noRd
.mixture_beta <- function(family) identical(family, "beta")

#' Whether the zero-inflation logit has covariates
#' @param spec The model specification.
#' @noRd
.mixture_inflation_regressed <- function(spec) {
  !is.null(spec$inflation_x) && ncol(spec$inflation_x) > 0L
}

#' Structural-zero probability of every row in every class
#'
#' `logit(pi_ik) = a_k + w_i' g`: the class's (or the shared) inflation logit
#' `a_k`, which `params$inflation` holds as a probability, plus the
#' covariates of `inflation_covariates` with slopes `g` shared by the classes
#' (Mplus's `u#1 ON x` in `%OVERALL%`). Without covariates every row of a
#' class has the class's probability.
#' @param spec The model specification.
#' @param params The parameter list.
#' @return An `n x K` matrix of probabilities.
#' @noRd
.mixture_inflation_probability <- function(spec, params) {
  if (!.mixture_inflation_regressed(spec)) {
    return(matrix(params$inflation, spec$n, spec$n_classes, byrow = TRUE))
  }
  stats::plogis(.mixture_inflation_logits(spec, params))
}

#' Zero-inflation logits of rows with covariates
#' @return An `n x K` matrix of logits.
#' @noRd
.mixture_inflation_logits <- function(spec, params) {
  outer(drop(spec$inflation_x %*% params$inflation_slopes),
        stats::qlogis(params$inflation), "+")
}

#' Inflation probabilities as a rows-by-classes matrix
#' @param inflation One probability per class, or already a matrix.
#' @param base A rows-by-classes matrix giving the shape.
#' @noRd
.mixture_inflation_matrix <- function(inflation, base) {
  if (is.matrix(inflation)) return(inflation)
  matrix(inflation, nrow(base), ncol(base), byrow = TRUE)
}

#' Log density of the count part: Poisson or negative binomial
#' @param spec The model specification.
#' @param params The parameter list.
#' @param eta Linear predictors, rows by classes.
#' @return A rows-by-classes matrix.
#' @noRd
.mixture_count_log_density <- function(spec, params, eta) {
  if (.mixture_overdispersed(spec$family)) {
    return(.mixture_negative_binomial_log_density(
      spec$y, exp(eta), matrix(params$sigma2, nrow(eta), ncol(eta), byrow = TRUE)))
  }
  matrix(stats::dpois(spec$y, exp(eta), log = TRUE), nrow(eta), ncol(eta))
}

#' Zero-inflated log density from that of the count part
#'
#' A structural zero with probability `inflation`, otherwise a count from the
#' Poisson or negative binomial part (Lambert, 1992; Greene, 1994): log(pi +
#' (1 - pi) f(0)) at zero, log(1 - pi) + log f(y) above it.
#'
#' @param y Counts, one per row.
#' @param base Log density of each row's count under the count part, rows by
#'   classes.
#' @param inflation Structural-zero probabilities: one per class, or a
#'   rows-by-classes matrix (`.mixture_inflation_probability()`).
#' @return A rows-by-classes matrix of log densities.
#' @noRd
.mixture_zero_inflated_log_density <- function(y, base, inflation) {
  probability <- .mixture_inflation_matrix(inflation, base)
  out <- log1p(-probability) + base
  zero <- y == 0
  if (any(zero)) {
    at <- probability[zero, , drop = FALSE]
    out[zero, ] <- log(at + (1 - at) * exp(base[zero, , drop = FALSE]))
  }
  out
}

#' Probability that a count is a structural zero, given the count
#'
#' pi / (pi + (1 - pi) f(0)) for a zero, and 0 for a positive count.
#' @inheritParams .mixture_zero_inflated_log_density
#' @return A rows-by-classes matrix.
#' @noRd
.mixture_structural_zero <- function(y, base, inflation) {
  probability <- .mixture_inflation_matrix(inflation, base)
  (y == 0) * probability / (probability + (1 - probability) * exp(base))
}

#' E-step: likelihood and posterior class probabilities
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @return A list with `log_likelihood`, the per-unit `unit_log_likelihood`,
#'   the row posteriors `tau` (`n x K`) and, by nesting, `group_tau`
#'   (`G x K`), or `rho` (`G x H`) and `tau_by_group_class` (a list of `H`
#'   `n x K` joint posteriors). `log_density` is kept for the scores.
#' @noRd
.mixture_expectation <- function(spec, params, weighted = TRUE) {
  expectation <- .mixture_unweighted_expectation(spec, params)
  if (!isTRUE(weighted) || is.null(spec$sampling_weights)) return(expectation)
  .mixture_weigh(spec, expectation)
}

#' The E-step without sampling weights: the regression block's log densities
#' under the specification's structure
#' @noRd
.mixture_unweighted_expectation <- function(spec, params) {
  .mixture_structure_expectation(
    spec, params, .mixture_training_density(spec, .mixture_log_density(spec, params)))
}

#' Family pieces for Newton-Raphson on the regression block
#'
#' @param family Family name.
#' @param y Response (successes for the binomial).
#' @param trials Binomial trials.
#' @param eta Linear predictor matrix, `n x K`.
#' @param sigma2 Gaussian variances, one per class.
#' @param inflation Structural-zero probabilities, one per class or a
#'   rows-by-classes matrix (zero-inflated families only).
#' @param bounds Censoring points (censored-normal family only).
#' @param link `"logit"` or `"probit"` (binomial family only).
#' @return A list of `gradient` (d loglik / d eta) and `weight`
#'   (-d2 loglik / d eta2), both `n x K`. The zero-inflated weight is that of
#'   the complete-data likelihood given the structural-zero probabilities,
#'   which is positive where the observed information need not be; the beta
#'   weight is the expected information, for the same reason.
#' @noRd
.mixture_family_derivatives <- function(family, y, trials, eta, sigma2,
                                        inflation = NULL, bounds = NULL,
                                        link = "logit") {
  switch(family,
    censored_normal = .mixture_censored_pieces(y, eta, sigma2, bounds)[c("gradient", "weight")],
    gaussian = {
      precision <- matrix(1 / sigma2, nrow(eta), ncol(eta), byrow = TRUE)
      list(gradient = (y - eta) * precision, weight = precision)
    },
    binomial = if (identical(link, "probit")) {
      .mixture_probit_pieces(y, trials, eta)[c("gradient", "weight")]
    } else {
      p <- stats::plogis(eta)
      list(gradient = y - trials * p, weight = trials * p * (1 - p))
    },
    poisson = {
      mu <- exp(eta)
      list(gradient = y - mu, weight = mu)
    },
    zero_inflated_poisson = {
      mu <- exp(eta)
      base <- matrix(stats::dpois(y, mu, log = TRUE), nrow(eta), ncol(eta))
      count_state <- 1 - .mixture_structural_zero(y, base, inflation)
      list(gradient = count_state * (y - mu), weight = count_state * mu)
    },
    zero_inflated_negative_binomial = {
      mu <- exp(eta)
      alpha <- matrix(sigma2, nrow(eta), ncol(eta), byrow = TRUE)
      count_state <- 1 - .mixture_structural_zero(
        y, .mixture_negative_binomial_log_density(y, mu, alpha), inflation)
      size <- 1 / alpha
      list(gradient = count_state * size * (y - mu) / (size + mu),
           weight = count_state * size * mu * (size + y) / (size + mu)^2)
    },
    beta = .mixture_beta_pieces(y, eta, sigma2)[c("gradient", "weight")],
    negative_binomial = {
      # The observed information, r mu (r + y) / (r + mu)^2, is positive for
      # every count, so the log-link objective is concave.
      mu <- exp(eta)
      size <- matrix(1 / sigma2, nrow(eta), ncol(eta), byrow = TRUE)
      list(gradient = size * (y - mu) / (size + mu),
           weight = size * mu * (size + y) / (size + mu)^2)
    })
}

#' Block-diagonal matrix from a list of square blocks
#' @param blocks List of numeric matrices.
#' @return A numeric matrix.
#' @noRd
.mixture_block_diagonal <- function(blocks) {
  sizes <- vapply(blocks, nrow, integer(1))
  ends <- cumsum(sizes)
  starts <- ends - sizes + 1L
  out <- matrix(0, sum(sizes), sum(sizes))
  placed <- Map(function(block, from, to) {
    list(index = seq.int(from, to), block = block)
  }, blocks, starts, ends)
  # Each block writes to its own diagonal window, so the order is immaterial.
  Reduce(function(matrix_so_far, piece) {
    matrix_so_far[piece$index, piece$index] <- piece$block
    matrix_so_far
  }, placed, out)
}

#' Posterior-weighted complete-data log likelihood of the regression block
#' @noRd
.mixture_regression_objective <- function(spec, params, tau) {
  sum(tau * .mixture_log_density(spec, params))
}

#' Whether an information matrix has lost its curvature in some direction
#'
#' The smallest generalized eigenvalue of the information against a
#' reference of the same rows at unit curvature, over the directions the
#' reference spans: invariant to the predictors' units and coding, and near
#' zero only when the likelihood has gone flat along a direction, as it does
#' when the estimate runs off to infinity under (quasi-)complete separation.
#' A fit with any overlap keeps curvature of the order of the share of rows
#' near the boundary; 1e-8 is far below that.
#' @param information The information (minus the Hessian).
#' @param reference The same rows' information at unit curvature.
#' @param tolerance Generalized eigenvalue below which a direction is flat.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mixture_flat_curvature <- function(information, reference, tolerance = 1e-8) {
  if (any(!is.finite(information)) || any(!is.finite(reference))) return(FALSE)
  decomposition <- eigen(reference, symmetric = TRUE)
  values <- decomposition$values
  if (length(values) == 0L || !(max(values) > 0)) return(FALSE)
  kept <- values > 1e-10 * max(values)
  basis <- decomposition$vectors[, kept, drop = FALSE] %*%
    diag(1 / sqrt(values[kept]), sum(kept))
  relative <- eigen(crossprod(basis, information %*% basis), symmetric = TRUE,
                    only.values = TRUE)$values
  min(relative) < tolerance
}

#' Centres of the design columns that sit far from their origin
#'
#' The column mean where it exceeds 1e4 times the column's spread about it,
#' zero elsewhere: such a column's cross-products lose the small variance
#' around its large origin, and an intercept absorbs the shift exactly.
#' @param design A design matrix.
#' @param supported Which rows count (positive posterior weight).
#' @return One centre per column (zero for a column left as it is).
#' @noRd
.mixture_centre_columns <- function(design, supported) {
  if (ncol(design) == 0L) return(numeric())
  rows <- design[supported, , drop = FALSE]
  means <- colMeans(rows)
  spread <- apply(abs(sweep(rows, 2L, means, "-")), 2L, max)
  # Constancy is read on the raw values: the rounded mean of an exactly
  # constant column (three 0.1s) leaves a spread of one ulp, and centring
  # would turn an aliased constant into a column of rounding noise.
  constant <- apply(rows, 2L, function(column) {
    length(column) == 0L || max(column) == min(column)
  })
  means[constant | abs(means) <= 1e4 * spread] <- 0
  means
}

#' M-step for the regression coefficients
#'
#' Newton-Raphson on the posterior-weighted complete-data log likelihood,
#' `sum_ik tau_ik log f_k(y_i)`, over the class-specific coefficients and the
#' coefficients shared by every class, holding the Gaussian variances fixed.
#' The objective is concave in the coefficients for all three canonical-link
#' families, and a step is halved until it does not decrease the objective, so
#' the update can only increase the EM likelihood.
#'
#' @param spec The model specification.
#' @param params The current parameter list.
#' @param tau Row posteriors, `n x K`.
#' @param max_newton Maximum Newton iterations.
#' @return The parameter list with `beta` and `common` updated, and
#'   `separation` set when a class's coefficients diverged.
#' @noRd
.mixture_update_regression <- function(spec, params, tau, max_newton = 50L) {
  # The ordinal family's thresholds enter the density outside the linear
  # predictor, so it has its own Newton step over thresholds and slopes.
  if (identical(spec$family, "ordinal")) {
    return(.ordinal_update(spec, params, tau, max_newton))
  }
  # So has the nominal family, whose classes carry one coefficient vector per
  # category but the first.
  if (identical(spec$family, "nominal")) {
    return(.nominal_update(spec, params, tau, max_newton))
  }
  n_classes <- spec$n_classes
  p <- ncol(spec$x)
  q <- ncol(spec$z)
  intercept <- match("(Intercept)", colnames(spec$x), nomatch = 0L)
  x_center <- numeric(p)
  z_center <- numeric(q)
  # Fixed and equal coefficients (R/coefficient-constraints.R): Newton runs in
  # the free coordinates psi of theta = theta0 + N psi, from the projection
  # of the current point. Centring would move a fixed intercept with the
  # slopes, so the constrained step is taken in the raw coordinates.
  constrained <- spec$coefficient_constraints
  if (!is.null(constrained)) {
    params <- .mixture_constrain_coefficients(params, constrained)
  }
  if (intercept > 0L && is.null(constrained)) {
    supported <- rowSums(tau) > 0
    x_center <- .mixture_centre_columns(spec$x, supported)
    z_center <- .mixture_centre_columns(spec$z, supported)
    # An intercept absorbs these shifts exactly. Construct cross-products in
    # this chart before they can lose the small variance around a large origin.
    params$beta[intercept, ] <- params$beta[intercept, ] +
      as.vector(crossprod(x_center, params$beta)) + sum(z_center * params$common)
    spec$x <- sweep(spec$x, 2L, x_center, "-")
    if (q > 0L) spec$z <- sweep(spec$z, 2L, z_center, "-")
  }
  if (identical(spec$family, "gaussian") && q == 0L && any(x_center != 0)) {
    # Absolute weighted QR avoids repeatedly rounding a very large raw
    # intercept in successive Newton increments. The class variance is a
    # common scalar in each independent least-squares problem and cancels.
    # An empty or rank-deficient class has no unique least-squares solution;
    # it is left to the ridge-stabilized Newton step below.
    systems <- lapply(seq_len(n_classes), function(class) {
      largest <- max(tau[, class])
      if (!(largest > 0)) return(NULL)
      weight <- sqrt(tau[, class] / largest)
      design <- spec$x * weight
      scale <- sqrt(colSums(design^2))
      if (!all(scale > 0)) return(NULL)
      decomposition <- qr(sweep(design, 2L, scale, "/"), tol = 1e-12)
      if (decomposition$rank < p) return(NULL)
      list(decomposition = decomposition, weight = weight, scale = scale)
    })
    if (!any(vapply(systems, is.null, logical(1)))) {
      coefficients <- lapply(systems, function(system) {
        coefficient <- qr.coef(system$decomposition,
                               (spec$y - spec$offset) * system$weight) / system$scale
        coefficient[intercept] <- coefficient[intercept] - sum(x_center * coefficient)
        coefficient
      })
      params$beta[,] <- do.call(cbind, coefficients)
      params$separation <- FALSE
      return(params)
    }
  }
  pack <- function(beta, common) c(as.vector(beta), common)
  unpack <- function(theta, pars) {
    pars$beta <- matrix(theta[seq_len(p * n_classes)], p, n_classes,
                        dimnames = dimnames(pars$beta))
    if (q > 0L) pars$common <- theta[p * n_classes + seq_len(q)]
    pars
  }
  objective <- function(pars) .mixture_regression_objective(spec, pars, tau)
  # The joint information of the class and shared coefficients from the rows'
  # curvature weights (rows by classes).
  information_of <- function(info_weight) {
    class_blocks <- lapply(seq_len(n_classes), function(k) {
      crossprod(spec$x, spec$x * info_weight[, k])
    })
    information <- .mixture_block_diagonal(class_blocks)
    if (q > 0L) {
      cross <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
        crossprod(spec$x, spec$z * info_weight[, k])
      }))
      common_block <- crossprod(spec$z, spec$z * rowSums(info_weight))
      information <- rbind(cbind(information, cross),
                           cbind(t(cross), common_block))
    }
    information
  }
  free_step <- function(pars) {
    eta <- .mixture_linear_predictors(spec, pars)
    pieces <- .mixture_family_derivatives(spec$family, spec$y, spec$trials,
                                         eta, pars$sigma2,
                                         .mixture_inflation_probability(spec, pars),
                                         spec$bounds, .mixture_link(spec))
    score_weight <- tau * pieces$gradient
    gradient <- c(as.vector(crossprod(spec$x, score_weight)),
                  if (q > 0L) rowSums(crossprod(spec$z, score_weight)) else
                    numeric())
    information <- information_of(tau * pieces$weight)
    if (!is.null(constrained)) {
      gradient <- as.vector(crossprod(constrained$basis, gradient))
      information <- crossprod(constrained$basis, information %*% constrained$basis)
    }
    # Solve in information-standardized coordinates when predictor units
    # differ greatly. A ridge based on the largest raw diagonal can otherwise
    # overwhelm the intercept (and turn an ordinary Gaussian MLE into a ridge
    # estimate). Keep the ordinary-scale path's arithmetic unchanged.
    diagonal <- diag(information)
    ridge <- 1e-10 * (1 + max(abs(diagonal)))
    if (any(ridge > 1e-7 * pmax(diagonal, .Machine$double.xmin))) {
      scale <- sqrt(pmax(diagonal, .Machine$double.xmin))
      standardized <- information / tcrossprod(scale)
      direction <- tryCatch(.mixture_solve(standardized, gradient / scale),
                            error = function(condition) {
        .mixture_solve(standardized + diag(1e-10, nrow(information)),
                       gradient / scale)
      })
      return(as.vector(direction / scale))
    }
    .mixture_solve(information + diag(ridge, nrow(information)), gradient)
  }
  newton_step <- function(pars) {
    direction <- free_step(pars)
    if (is.null(constrained)) direction else as.vector(constrained$basis %*% direction)
  }
  current <- objective(params)
  iteration <- 0L
  # Every coefficient fixed: nothing to move.
  movable <- is.null(constrained) || ncol(constrained$basis) > 0L
  # Newton iterations are inherently sequential; each needs the previous point.
  while (movable) {
    iteration <- iteration + 1L
    direction <- newton_step(params)
    theta <- pack(params$beta, params$common)
    step <- 1
    accepted <- FALSE
    while (step > 1e-8 && !accepted) {
      candidate <- unpack(theta + step * direction, params)
      value <- objective(candidate)
      accepted <- is.finite(value) && value >= current - 1e-12 * (1 + abs(current))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    gain <- value - current
    params <- candidate
    current <- value
    # The Gaussian objective is quadratic: one full step is the exact optimum.
    if (identical(spec$family, "gaussian") && isTRUE(all.equal(step, 1))) break
    if (gain <= 1e-12 * (1 + abs(current)) || iteration >= max_newton) break
  }
  # A raw slope changes with predictor units. Detect extreme fitted linear
  # predictors, which are invariant to that change of coordinates.
  supported <- (spec$row_weights %||% rep(1, spec$n)) > 0
  final_eta <- .mixture_linear_predictors(spec, params)
  # A class whose coefficients the constraints fix all (a zero class, its
  # intercept held at -15) is extreme by design, not by separation.
  estimated <- if (is.null(constrained)) seq_len(n_classes) else
    which(!apply(matrix(constrained$held[seq_len(p * n_classes)], p, n_classes), 2L, all))
  params$separation <- !.mixture_normal(spec$family) &&
    any(abs(final_eta[supported, estimated, drop = FALSE]) >
          .mixture_extreme_predictor(.mixture_link(spec)))
  if (identical(spec$family, "binomial") && .mixture_probit(spec) && !params$separation) {
    # The probit's tails are so thin that Newton stops, its gain below
    # rounding, long before a separating predictor reaches the bound (20
    # rows at x = -1 and 20 at 1, y = x == 1: a slope of 15.6 with errors of
    # 1e25; review 2026-12-11). The curvature has then vanished along the
    # diverging direction, measured against one unit per trial.
    params$separation <- .mixture_flat_curvature(
      information_of(tau * .mixture_probit_pieces(spec$y, spec$trials, final_eta)$weight),
      information_of(tau * spec$trials))
  }
  if (intercept > 0L) {
    params$beta[intercept, ] <- params$beta[intercept, ] -
      as.vector(crossprod(x_center, params$beta)) - sum(z_center * params$common)
  }
  params
}

#' M-step for the Gaussian variances or the negative-binomial dispersions
#'
#' `sigma2` holds each class's dispersion parameter: the residual variance of
#' the Gaussian family, the dispersion alpha of the negative binomial
#' (variance mu + alpha mu^2), the precision phi of the beta family (variance
#' mu (1 - mu) / (1 + phi)); binomial and Poisson classes have none.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @return The parameter list with `sigma2` updated.
#' @noRd
.mixture_update_variance <- function(spec, params, tau) {
  if (.mixture_overdispersed(spec$family)) {
    params <- .mixture_update_dispersion(spec, params, tau)
  }
  if (.mixture_beta(spec$family)) return(.mixture_update_precision(spec, params, tau))
  if (.mixture_zero_inflated(spec$family)) {
    params <- .mixture_update_inflation(spec, params, tau)
  }
  if (identical(spec$family, "censored_normal")) {
    return(.mixture_update_censored_variance(spec, params, tau))
  }
  if (!identical(spec$family, "gaussian")) return(params)
  residual2 <- (spec$y - .mixture_linear_predictors(spec, params))^2
  weighted <- colSums(tau * residual2)
  sizes <- colSums(tau)
  sigma2 <- if (identical(spec$variance, "equal")) {
    rep(sum(weighted) / sum(sizes), spec$n_classes)
  } else weighted / pmax(sizes, .Machine$double.eps)
  params$sigma2 <- pmax(sigma2, spec$min_variance)
  params
}

#' M-step for the censored-normal standard deviations
#'
#' Newton in s = log sigma on the posterior-weighted log likelihood, the
#' means held: one coordinate per class, or one shared under `variance =
#' "equal"`. The classes' objectives are separate, so each has its own step,
#' halved until its objective does not fall. Where a class's curvature is not
#' negative (a censored row's can be positive) the complete-data curvature,
#' -2 per unit of posterior weight, takes its place, which keeps the
#' direction ascending. A standard deviation is held at the floor
#' `sqrt(min_variance)` when its gradient points below it.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @param max_newton Maximum Newton iterations.
#' @return The parameter list with `sigma2` updated.
#' @noRd
.mixture_update_censored_variance <- function(spec, params, tau, max_newton = 50L) {
  eta <- .mixture_linear_predictors(spec, params)
  shared <- identical(spec$variance, "equal")
  collapse <- function(columns) if (shared) sum(columns) else columns
  pieces_at <- function(log_sigma) {
    .mixture_censored_pieces(spec$y, eta, exp(2 * rep_len(log_sigma, spec$n_classes)),
                             spec$bounds)
  }
  objective <- function(pieces) collapse(colSums(tau * pieces$log_density))
  floor <- 0.5 * log(spec$min_variance)
  log_sigma <- 0.5 * log(if (shared) params$sigma2[[1L]] else params$sigma2)
  pieces <- pieces_at(log_sigma)
  current <- objective(pieces)
  weight <- collapse(colSums(tau))
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    gradient <- collapse(colSums(tau * pieces$score_log_sigma))
    held <- log_sigma <= floor + 1e-12 & gradient < 0
    moving <- !held & abs(gradient) > 1e-10 * (1 + weight)
    if (!any(moving)) break
    curvature <- collapse(colSums(tau * pieces$curvature_log_sigma))
    curvature <- ifelse(curvature < 0, curvature, -2 * pmax(weight, 1e-12))
    direction <- ifelse(moving, -gradient / curvature, 0)
    step <- rep(1, length(log_sigma))
    accepted <- log_sigma
    # Halve each class's step until its own objective does not fall.
    while (any(moving)) {
      candidate <- ifelse(moving, pmax(log_sigma + step * direction, floor), log_sigma)
      value <- objective(pieces_at(candidate))
      good <- moving & is.finite(value) & value >= current - 1e-12 * (1 + abs(current))
      accepted[good] <- candidate[good]
      moving <- moving & !good
      step[moving] <- step[moving] / 2
      moving <- moving & step > 1e-10
    }
    if (all(accepted == log_sigma)) break
    log_sigma <- accepted
    pieces <- pieces_at(log_sigma)
    previous <- current
    current <- objective(pieces)
    iteration <- iteration + 1L
    if (sum(current) - sum(previous) <= 1e-13 * (1 + abs(sum(current)))) break
  }
  params$sigma2[] <- exp(2 * rep_len(log_sigma, spec$n_classes))
  params
}

#' M-step for the beta precisions
#'
#' Newton in s = log phi on the posterior-weighted log likelihood, the means
#' held: one coordinate per class, or one shared under `variance = "equal"`.
#' The objective is concave in phi, not in s, so where the curvature in s is
#' not negative its size is used and the direction still ascends; a step is
#' halved until the objective does not fall. A precision is held at the
#' ceiling `spec$precision_ceiling` (`.latents_beta_precision_ceiling()`) when
#' its gradient points above it: a class that fits its rows exactly has no
#' maximum.
#'
#' @param spec The model specification.
#' @param params The parameter list (`sigma2` holds the precisions).
#' @param tau Row posteriors.
#' @param max_newton Most Newton steps.
#' @return The parameter list with `sigma2` updated.
#' @noRd
.mixture_update_precision <- function(spec, params, tau, max_newton = 50L) {
  eta <- .mixture_linear_predictors(spec, params)
  shared <- identical(spec$variance, "equal")
  collapse <- function(columns) if (shared) sum(columns) else columns
  pieces_at <- function(log_precision) {
    .mixture_beta_pieces(spec$y, eta, exp(rep_len(log_precision, spec$n_classes)))
  }
  objective <- function(pieces) collapse(colSums(tau * pieces$log_density))
  ceiling <- log(spec$precision_ceiling)
  log_precision <- pmin(log(if (shared) params$sigma2[[1L]] else params$sigma2), ceiling)
  pieces <- pieces_at(log_precision)
  current <- objective(pieces)
  weight <- collapse(colSums(tau))
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    gradient <- collapse(colSums(tau * pieces$score_log_precision))
    held <- log_precision >= ceiling - 1e-12 & gradient > 0
    moving <- !held & abs(gradient) > 1e-10 * (1 + weight)
    if (!any(moving)) break
    curvature <- collapse(colSums(tau * pieces$curvature_log_precision))
    direction <- ifelse(moving, gradient / pmax(abs(curvature),
                                                1e-10 * (1 + abs(gradient))), 0)
    direction <- direction * pmin(1, 5 / pmax(abs(direction), .Machine$double.xmin))
    step <- rep(1, length(log_precision))
    accepted <- log_precision
    # Halve each class's step until its own objective does not fall.
    while (any(moving)) {
      candidate <- ifelse(moving, pmin(log_precision + step * direction, ceiling),
                          log_precision)
      value <- objective(pieces_at(candidate))
      good <- moving & is.finite(value) & value >= current - 1e-12 * (1 + abs(current))
      accepted[good] <- candidate[good]
      moving <- moving & !good
      step[moving] <- step[moving] / 2
      moving <- moving & step > 1e-10
    }
    if (all(accepted == log_precision)) break
    log_precision <- accepted
    pieces <- pieces_at(log_precision)
    previous <- current
    current <- objective(pieces)
    iteration <- iteration + 1L
    if (sum(current) - sum(previous) <= 1e-13 * (1 + abs(sum(current)))) break
  }
  params$sigma2[] <- exp(rep_len(log_precision, spec$n_classes))
  params
}

#' M-step for the zero-inflation probabilities
#'
#' The EM update given the structural-zero probabilities at the current
#' means: each class's posterior-weighted share of structural zeros. It
#' cannot lower the posterior-weighted log likelihood. A class with no excess
#' zeros goes to the lower bound at once. A probability is held
#' within the logits `.latents_min_inflation_logit` and its negative.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @return The parameter list with `inflation` updated.
#' @noRd
.mixture_update_inflation <- function(spec, params, tau) {
  if (.mixture_inflation_regressed(spec)) {
    return(.mixture_update_inflation_regression(spec, params, tau))
  }
  base <- .mixture_count_log_density(
    spec, params, .mixture_linear_predictors(spec, params))
  structural <- .mixture_structural_zero(spec$y, base, params$inflation)
  share <- if (identical(spec$inflation, "equal")) {
    rep(sum(tau * structural) / max(sum(tau), .Machine$double.eps), spec$n_classes)
  } else colSums(tau * structural) / pmax(colSums(tau), .Machine$double.eps)
  # The posterior-weighted log likelihood is concave in each probability, so
  # a non-positive derivative at zero, sum tau (1[y = 0] / f(0) - 1), puts
  # its maximum there. EM itself only creeps towards that boundary. 1 / f(0)
  # is each class's own: `ifelse()` on the row test returned a vector, so
  # every class read the first class's column, and a class with excess zeros
  # was put on the boundary whenever the first class's count mean was small
  # (the likelihood then fell, raised as latents_em_decrease).
  zero <- spec$y == 0
  inverse_zero <- matrix(0, nrow(base), ncol(base))
  inverse_zero[zero, ] <- exp(-base[zero, , drop = FALSE])
  at_zero <- colSums(tau * (inverse_zero - 1))
  if (identical(spec$inflation, "equal")) at_zero <- rep(sum(at_zero), spec$n_classes)
  share[at_zero <= 0] <- 0
  bound <- stats::plogis(.latents_min_inflation_logit)
  params$inflation[] <- pmin(pmax(share, bound), 1 - bound)
  params
}

#' M-step for a zero-inflation logit with covariates
#'
#' Ascent on the posterior-weighted log likelihood `sum_ik tau_ik log f_k(y_i)`
#' over the inflation logits (one per class, or one shared) and the slopes
#' of the covariates, the count part held. Its gradient is exact: by
#' Fisher's identity, `tau_ik (s_ik - pi_ik)` times the design, with `s_ik`
#' the probability that row i's zero is structural in class k. The curvature
#' is the observed one where it is positive definite, otherwise that of the
#' complete-data (fractional logistic) likelihood, `tau pi (1 - pi)`, which
#' always is, so each Newton direction ascends; a step is halved until the
#' objective does not fall. Intercept logits are held within `.latents_min_inflation_logit` and
#' its negative, as without covariates.
#'
#' @param spec The model specification.
#' @param params The parameter list.
#' @param tau Row posteriors.
#' @param max_newton Most Newton steps.
#' @return The parameter list with `inflation` and `inflation_slopes`
#'   updated.
#' @noRd
.mixture_update_inflation_regression <- function(spec, params, tau,
                                                 max_newton = 50L) {
  design <- spec$inflation_x
  shared <- identical(spec$inflation, "equal")
  k <- spec$n_classes
  limit <- -.latents_min_inflation_logit
  n_intercepts <- if (shared) 1L else k
  intercept_index <- seq_len(n_intercepts)
  base <- .mixture_count_log_density(
    spec, params, .mixture_linear_predictors(spec, params))
  at <- function(theta) {
    point <- params
    point$inflation[] <- stats::plogis(rep_len(theta[intercept_index], k))
    point$inflation_slopes[] <- theta[-intercept_index]
    point
  }
  # The count part is held, so its log density is computed once: the
  # objective is the posterior-weighted zero-inflated density over it, which
  # is the full objective's inflation-dependent part.
  objective <- function(point) {
    sum(tau * .mixture_zero_inflated_log_density(
      spec$y, base, .mixture_inflation_probability(spec, point)))
  }
  theta <- c(stats::qlogis(params$inflation)[intercept_index],
             params$inflation_slopes)
  current <- objective(params)
  scale <- 1 + sum(tau)
  # The information matrix of (intercepts, slopes) from per-row, per-class
  # weights.
  information_of <- function(weights) {
    intercept <- colSums(weights)
    cross <- crossprod(design, weights)
    if (shared) {
      intercept <- sum(intercept)
      cross <- matrix(rowSums(cross), ncol = 1L)
    }
    rbind(cbind(diag(intercept, n_intercepts), t(cross)),
          cbind(cross, crossprod(design, design * rowSums(weights))))
  }
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    probability <- .mixture_inflation_probability(spec, at(theta))
    share <- .mixture_structural_zero(spec$y, base, probability)
    residual <- tau * (share - probability)
    intercept_gradient <- colSums(residual)
    if (shared) intercept_gradient <- sum(intercept_gradient)
    gradient <- c(intercept_gradient, drop(crossprod(design, rowSums(residual))))
    # An intercept at its bound with the gradient pushing outward is held.
    intercepts <- theta[intercept_index]
    held <- c((intercepts <= -limit + 1e-12 & intercept_gradient < 0) |
                (intercepts >= limit - 1e-12 & intercept_gradient > 0),
              logical(ncol(design)))
    if (all(held | abs(gradient) <= 1e-10 * scale)) break
    free <- !held
    # The observed information, tau (p (1 - p) - s (1 - s)) per row and class
    # (s moves with the logit as s (1 - s)), where it is positive definite:
    # Newton then converges quadratically. Elsewhere (the zero-inflated
    # density is not concave in the logit) the complete-data information
    # tau p (1 - p), which is, so the direction still ascends.
    observed <- information_of(tau * (probability * (1 - probability) -
                                        share * (1 - share)))[free, free, drop = FALSE]
    definite <- min(eigen(observed, symmetric = TRUE, only.values = TRUE)$values) >
      1e-10 * max(1, max(abs(diag(observed))))
    direction <- numeric(length(theta))
    direction[free] <- qr.solve(if (definite) observed else
      information_of(tau * probability * (1 - probability))[free, free, drop = FALSE],
      gradient[free])
    direction <- direction * min(1, 5 / max(abs(direction)))
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- theta + step * direction
      candidate[intercept_index] <- pmin(pmax(candidate[intercept_index], -limit),
                                         limit)
      value <- objective(at(candidate))
      accepted <- is.finite(value) && value >= current - 1e-12 * (1 + abs(current))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    theta <- candidate
    current <- value
    iteration <- iteration + 1L
  }
  at(theta)
}

#' M-step for the negative-binomial dispersions
#'
#' Modified Newton on the log dispersion (one per class, or one shared), the
#' means held: the curvature's sign is reflected so every step ascends, and a
#' step is halved until the posterior-weighted log likelihood does not fall.
#' Where the overdispersion score at alpha = 0, sum tau ((y - mu)^2 - y) / 2,
#' is not positive the Poisson limit is a local maximum (Karush-Kuhn-Tucker),
#' and the dispersion is set to its floor unless the Newton point is higher.
#'
#' @param spec The model specification.
#' @param params The parameter list (`sigma2` holds the dispersions).
#' @param tau Row posteriors.
#' @param max_newton Most Newton steps.
#' @return The parameter list with `sigma2` updated.
#' @noRd
.mixture_update_dispersion <- function(spec, params, tau, max_newton = 50L) {
  mu <- exp(.mixture_linear_predictors(spec, params))
  shared <- identical(spec$variance, "equal")
  floor <- log(.latents_min_dispersion)
  zero_inflated <- .mixture_zero_inflated(spec$family)
  # The means and any zero inflation are held in this step: the objective is
  # the posterior-weighted density of the counts at those means.
  inflation <- if (zero_inflated) .mixture_inflation_probability(spec, params)
  count_density <- function(alpha) {
    .mixture_negative_binomial_log_density(
      spec$y, mu, matrix(alpha, nrow(mu), ncol(mu), byrow = TRUE))
  }
  objective <- function(alpha) {
    base <- count_density(alpha)
    sum(tau * if (zero_inflated) {
      .mixture_zero_inflated_log_density(spec$y, base, inflation)
    } else base)
  }
  # Under zero inflation a zero counts towards the dispersion only as far as
  # it is not structural: with s the structural-zero probability at the same
  # dispersion and g, h the count part's first and second derivatives in log
  # alpha, d log f = (1 - s) g and d2 log f = (1 - s) h + s (1 - s) g^2 (s
  # moves with alpha as -s (1 - s) g). Both are the objective's own, so Newton
  # converges quadratically and its steps are accepted.
  structural <- function(alpha) {
    if (!zero_inflated) return(0)
    .mixture_structural_zero(spec$y, count_density(alpha), inflation)
  }
  log_alpha <- log(pmax(params$sigma2, .latents_min_dispersion))
  if (shared) log_alpha <- log_alpha[1L]
  expand <- function(values) rep_len(exp(values), spec$n_classes)
  current <- objective(expand(log_alpha))
  # At the floor the score in log alpha is alpha times the score in alpha and
  # vanishes with it, so it cannot say whether the interior is higher. A
  # positive score in alpha at zero can: the dispersion then leaves the floor
  # for the best of a few interior values, if one raises the objective.
  stuck <- log_alpha <= floor + 1e-12
  if (any(stuck)) {
    rising <- colSums(tau * (1 - structural(rep_len(.latents_min_dispersion,
                                                    spec$n_classes))) *
                        ((spec$y - mu)^2 - spec$y)) > 0
    if (shared) rising <- sum(rising * colSums(tau)) > 0
    trial <- vapply(log(c(1e-3, 1e-2, 1e-1, 1)), function(value) {
      candidate <- ifelse(stuck & rising, value, log_alpha)
      objective(expand(candidate))
    }, numeric(1))
    if (any(stuck & rising) && max(trial) > current) {
      log_alpha <- ifelse(stuck & rising,
                          log(c(1e-3, 1e-2, 1e-1, 1))[which.max(trial)], log_alpha)
      current <- max(trial)
    }
  }
  iteration <- 0L
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    terms <- .mixture_dispersion_terms(spec$y, mu, expand(log_alpha),
                                       if (zero_inflated) inflation)
    gradient <- colSums(tau * terms$score)
    curvature <- colSums(tau * terms$curvature)
    if (shared) {
      gradient <- sum(gradient)
      curvature <- sum(curvature)
    }
    held <- log_alpha <= floor + 1e-12 & gradient < 0
    if (all(held | abs(gradient) <= 1e-10 * (1 + sum(tau)))) break
    direction <- ifelse(held, 0, gradient / pmax(abs(curvature),
                                                 1e-10 * (1 + abs(gradient))))
    direction <- direction * min(1, 5 / max(abs(direction)))
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- pmax(log_alpha + step * direction, floor)
      value <- objective(expand(candidate))
      accepted <- is.finite(value) && value >= current - 1e-12 * (1 + abs(current))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    log_alpha <- candidate
    current <- value
    iteration <- iteration + 1L
  }
  # The Poisson limit is a boundary maximum EM approaches only slowly. A
  # non-positive score at zero makes it a local maximum only: the profile in
  # alpha can rise again to a higher interior maximum, so a class moves to the
  # floor only when that does not lower its own objective.
  score_at_zero <- colSums(
    tau * (1 - structural(rep_len(.latents_min_dispersion, spec$n_classes))) *
      ((spec$y - mu)^2 - spec$y)) / 2
  boundary <- if (shared) sum(score_at_zero) <= 0 else score_at_zero <= 0
  if (any(boundary)) {
    class_objective <- function(values) {
      point <- params
      point$sigma2 <- expand(values)
      by_class <- colSums(tau * .mixture_log_density(spec, point))
      if (shared) sum(by_class) else by_class
    }
    at_floor <- log_alpha
    at_floor[boundary] <- floor
    reached <- class_objective(log_alpha)
    gain <- class_objective(at_floor) - reached
    boundary <- boundary & gain >= -1e-12 * (1 + abs(reached))
  }
  log_alpha[boundary] <- floor
  params$sigma2 <- expand(log_alpha)
  params
}

#' One full M-step
#' @noRd
.mixture_maximization <- function(spec, params, expectation) {
  tau <- expectation$tau
  params <- .mixture_update_regression(spec, params, tau)
  params <- .mixture_update_variance(spec, params, tau)
  .mixture_update_mixing(spec, params, expectation)
}

#' EM settings of the regression and growth mixtures
#'
#' Their M-steps solve inner Newton (or conditional) maximizations, whose
#' rounding allows a looser decrease guard than a closed-form step; a step to
#' a non-finite likelihood (a separating logit) ends the run, and a decrease
#' is a classed defect.
#' @noRd
.mixture_em_settings <- function(stop_scale = NULL, accelerate = NULL) {
  .latents_em_settings(decrease_tolerance = 1e-7, decrease_condition = "classed",
                       stop_on_nonfinite = TRUE, stop_scale = stop_scale,
                       accelerate = accelerate)
}

#' SQUAREM for a mixture regression, in its packed coordinates
#'
#' The packed vector of `.mixture_pack()` (coefficients, log dispersions or
#' standard deviations, inflation and class logits, ordinal log gaps) is
#' unconstrained, so an extrapolated point is a parameter list as long as it
#' is finite and respects the bounds EM itself keeps: a Gaussian variance at
#' least `min_variance`, a dispersion at least `.latents_min_dispersion`, an
#' inflation logit within `.latents_min_inflation_logit` and its negative, a
#' beta precision at most `spec$precision_ceiling`.
#' The kernel keeps an extrapolated point only when an EM step from it ends
#' no lower than two plain steps (`.latents_squarem_cycle()`; Varadhan and
#' Roland, 2008).
#' @param spec The model specification.
#' @return The `flatten`, `restore` and `valid` functions of the EM kernel.
#' @noRd
.mixture_accelerator <- function(spec) {
  list(
    flatten = function(point) unname(.mixture_pack(spec, point)),
    restore = function(point, values) .mixture_unpack(spec, values, point),
    valid = function(point) {
      theta <- .mixture_pack(spec, point)
      dispersion <- startsWith(names(theta), "log_dispersion.")
      inflation <- grepl("^logit_inflation\\.(class_[0-9]+|all)$", names(theta))
      all(is.finite(theta)) &&
        all(theta[dispersion] >= log(.latents_min_dispersion) - 1e-12) &&
        all(abs(theta[inflation]) <= -.latents_min_inflation_logit + 1e-12) &&
        (!.mixture_normal(spec$family) ||
           all(point$sigma2 >= spec$min_variance * (1 - 1e-12))) &&
        (!.mixture_beta(spec$family) ||
           all(point$sigma2 <= spec$precision_ceiling * (1 + 1e-12)))
    })
}

#' The outcomes a mixture regression likelihood sums over
#'
#' One per row of positive weight: the scale of the EM stopping rule and of
#' the replication tolerance.
#' @noRd
.mixture_observed <- function(spec) {
  if (is.null(spec$row_weights)) length(spec$y) else sum(spec$row_weights > 0)
}

#' Run EM from a starting point
#'
#' @param spec The model specification.
#' @param params Starting parameters.
#' @param max_iter Maximum EM iterations.
#' @param tol Relative convergence tolerance on the log likelihood.
#' @return A list with `params`, `expectation`, `converged`, `iterations`,
#'   `history` and `degenerate` (a class emptied, a variance hit the floor or
#'   a beta precision its ceiling).
#' @noRd
.mixture_em <- function(spec, params, max_iter, tol) {
  accelerator <- if (identical(spec$acceleration, "squarem")) .mixture_accelerator(spec)
  fit <- .latents_em(params, function(point) .mixture_expectation(spec, point),
                     function(point, expectation) {
                       .mixture_maximization(spec, point, expectation)
                     },
                     max_iter, tol,
                     # A unit-free stop (review 2026-10-26 round 2, K2-6).
                     .mixture_em_settings(stop_scale = .mixture_observed(spec),
                                          accelerate = accelerator))
  params <- fit$state
  expectation <- fit$expectation
  converged <- fit$converged
  iteration <- fit$iterations
  history <- fit$history
  sizes <- colSums(expectation$tau)
  # A class needs more rows than its own parameters: the slopes and an
  # intercept, or an ordinal class's C - 1 thresholds (its intercept alone
  # when the classes share their thresholds).
  # A nominal class has a coefficient vector per category but the first.
  class_parameters <- if (identical(spec$family, "nominal")) {
    ncol(spec$x) * (spec$n_categories - 1L)
  } else ncol(spec$x) +
    if (identical(spec$family, "ordinal") && !.ordinal_shared(spec)) {
      spec$n_categories - 1L
    } else 1L
  degenerate <- any(sizes < class_parameters) ||
    (.mixture_normal(spec$family) &&
       any(params$sigma2 <= spec$min_variance * (1 + 1e-8))) ||
    (.mixture_beta(spec$family) &&
       any(params$sigma2 >= spec$precision_ceiling * (1 - 1e-6)))
  list(params = params, expectation = expectation, converged = converged,
       iterations = iteration, history = history, degenerate = degenerate)
}
