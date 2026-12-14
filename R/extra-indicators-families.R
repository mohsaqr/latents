# Censored-normal (Tobit) and zero-inflated count indicators.
#
# Both join the ordinal and count indicators in the "extra" block
# (R/extra-indicators.R): conditionally independent of every other indicator
# given the profile, one n x C block of log densities in the E-step.
#
#   censored        a normal variable with one mean per profile and a
#                   variance per profile or shared (as the continuous
#                   indicators' `variance_model`), observed at the censoring
#                   point when it lies beyond it (Tobin, 1958): Mplus's
#                   `CENSORED ARE y (b)` and `(a)`, Latent GOLD's censored
#                   continuous scale type. The censoring point is the
#                   indicator's observed minimum (`"below"`), maximum
#                   (`"above"`) or both.
#   zero inflation  `count_model = "zero_inflated_poisson"` or
#                   `"zero_inflated_negative_binomial"`: a structural zero
#                   with probability pi per profile and indicator, otherwise a
#                   Poisson or negative-binomial count (Lambert, 1992): Mplus's
#                   `COUNT ARE u (i)` and `(nbi)`.
#
# The densities and their derivatives are those verified for
# mixture_regression() (R/mixture-regression-engine.R).

#' The count models of the count indicators
#' @noRd
.latents_count_models <- c("poisson", "negative_binomial", "zero_inflated_poisson",
                           "zero_inflated_negative_binomial", "binomial",
                           "beta_binomial", "truncated_poisson",
                           "truncated_negative_binomial")

#' Does a fit's count model carry a structural-zero probability?
#' @noRd
.latents_zero_inflated <- function(extra) {
  .mixture_zero_inflated(extra$count_model %||% "poisson")
}

#' The sides on which censored indicators may be censored
#' @noRd
.latents_censoring_sides <- c("below", "above", "both")

#' Resolve the censoring side of each censored indicator
#'
#' `censoring` is one side for every indicator in `censored`, or a character
#' vector named by those indicators giving each its own side. The whole
#' default vector means `"below"`.
#'
#' A refit's `censoring` (`.latents_refit_censoring()`) also carries the
#' fitted censoring points in its `censoring_points` attribute, which the
#' resolved sides keep.
#'
#' @param censored Names of the censored indicators.
#' @param censoring The side(s).
#' @return A character vector named by `censored`; empty when nothing is
#'   censored. A malformed value raises `latents_bad_argument`.
#' @noRd
.latents_resolve_censoring <- function(censored, censoring) {
  .latents_require(
    "`censored` must be a character vector of indicator names" =
      is.character(censored) && !anyNA(censored),
    "`censoring` must be \"below\", \"above\" or \"both\", or such values named by the `censored` indicators" =
      is.character(censoring) && length(censoring) >= 1L && !anyNA(censoring) &&
      all(censoring %in% .latents_censoring_sides))
  if (length(censored) == 0L) return(stats::setNames(character(), character()))
  if (is.null(names(censoring))) {
    if (identical(censoring, .latents_censoring_sides)) censoring <- "below"
    .latents_require("An unnamed `censoring` must be a single side" =
                       length(censoring) == 1L)
    return(stats::setNames(rep(censoring, length(censored)), censored))
  }
  .latents_require(
    "A named `censoring` must name every `censored` indicator exactly once" =
      setequal(names(censoring), censored) && !anyDuplicated(names(censoring)) &&
      length(censoring) == length(censored))
  points <- attr(censoring, "censoring_points")
  resolved <- censoring[censored]
  if (!is.null(points)) {
    .latents_require("The censoring points must cover every `censored` indicator" =
                       is.matrix(points) && all(censored %in% colnames(points)))
    attr(resolved, "censoring_points") <- points[, censored, drop = FALSE]
  }
  resolved
}

#' Prepare the censored indicators
#'
#' @param data The data frame of the fit.
#' @param censored Names of the censored indicators.
#' @param censoring Their sides, named (`.latents_resolve_censoring()`).
#'   With a `censoring_points` attribute (a refit), those points are the
#'   bounds instead of the observed minimum and maximum: a bootstrap or
#'   simulated sample need not reach the fitted censoring point, and its
#'   smallest draw is not censored (review 2026-12-11).
#' @param contributing One logical per row, `FALSE` for a row of weight zero.
#' @return `NULL` when nothing is censored; otherwise a list with `censored`
#'   (a numeric matrix), `censored_bounds` (2 x J, rows `lower` and `upper`,
#'   infinite on an uncensored side) and `censoring`. Refusals are
#'   `latents_bad_data`, among them a value beyond given censoring points.
#' @noRd
.latents_prepare_censored <- function(data, censored, censoring, contributing) {
  if (length(censored) == 0L) return(NULL)
  points <- attr(censoring, "censoring_points")
  values <- matrix(vapply(censored, function(name) {
    value <- data[[name]]
    observed <- value[!is.na(value)]
    if (!is.numeric(value) || !is.null(dim(value)) || any(!is.finite(observed))) {
      stop(errorCondition(sprintf(
        "Censored indicator `%s` must hold finite numbers.", name),
        class = "latents_bad_data", call = NULL))
    }
    as.numeric(value)
  }, numeric(nrow(data))), nrow(data), length(censored),
  dimnames = list(NULL, censored))
  bounds <- vapply(censored, function(name) {
    carried <- values[contributing & !is.na(values[, name]), name]
    if (length(carried) == 0L && is.null(points)) return(c(lower = -Inf, upper = Inf))
    bound <- if (is.null(points)) .mixture_censoring_bounds(carried, censoring[[name]]) else
      c(lower = points[["lower", name]], upper = points[["upper", name]])
    if (any(carried < bound[["lower"]] | carried > bound[["upper"]])) {
      stop(errorCondition(sprintf(paste(
        "Censored indicator `%s` has values beyond the fit's censoring points",
        "(%s to %s)."), name, format(bound[["lower"]]), format(bound[["upper"]])),
        class = "latents_bad_data", call = NULL))
    }
    # The normal part needs values strictly inside the bounds; without them
    # its mean and variance are not identified.
    if (sum(carried > bound[["lower"]] & carried < bound[["upper"]]) < 2L) {
      stop(errorCondition(sprintf(paste(
        "Censored indicator `%s` needs at least two observed values inside its",
        "censoring bounds."), name), class = "latents_bad_data", call = NULL))
    }
    bound
  }, numeric(2))
  dimnames(bounds) <- list(c("lower", "upper"), censored)
  list(censored = values, censored_bounds = bounds,
       censoring = stats::setNames(as.character(censoring[censored]), censored))
}

#' Fix how the censored variances vary across profiles
#' @param extra Prepared indicators, or `NULL`.
#' @param variance_model `"varying"` or `"equal"`, the continuous indicators'
#'   variance model, which the censored ones follow.
#' @return `extra` with `censored_variance` set when it has censored
#'   indicators.
#' @noRd
.latents_set_censored_variance <- function(extra, variance_model = "varying") {
  if (is.null(extra$censored)) return(extra)
  extra$censored_variance <- if (identical(variance_model, "equal")) "equal" else "varying"
  extra
}

#' How many variance rows each censored indicator has
#' @noRd
.latents_censored_variance_rows <- function(extra, n_profiles) {
  if (is.null(extra$censored)) return(0L)
  if (identical(extra$censored_variance, "equal")) 1L else as.integer(n_profiles)
}

#' Row-by-profile log density of one censored indicator, observed rows
#'
#' @param extra Prepared indicators.
#' @param parameters Carrying `censored_means` and `censored_variances`
#'   (C x J).
#' @param j The indicator.
#' @param derivatives Whether to return the derivatives too.
#' @return `.mixture_censored_pieces()` on the observed rows, with `observed`.
#' @noRd
.latents_censored_pieces <- function(extra, parameters, j, derivatives = FALSE) {
  value <- extra$censored[, j]
  observed <- !is.na(value)
  means <- parameters$censored_means[, j]
  eta <- matrix(means, sum(observed), length(means), byrow = TRUE)
  pieces <- .mixture_censored_pieces(value[observed], eta,
                                     parameters$censored_variances[, j],
                                     extra$censored_bounds[, j], derivatives)
  pieces$observed <- observed
  pieces
}

#' Log density of one count indicator's observed rows, rows x profiles
#'
#' Poisson or negative binomial, and, under a zero-inflated count model, the
#' mixture of a structural zero with that count.
#' @param y Observed counts.
#' @param extra Prepared indicators (for the count model).
#' @param means,dispersion,inflation One value per profile; `dispersion` and
#'   `inflation` are `NULL` where the model has none.
#' @return A matrix; with `base = TRUE` a list of the zero-inflated density
#'   (`log_density`) and that of the count part (`base`).
#' @noRd
.latents_count_log_density <- function(y, extra, means, dispersion = NULL,
                                       inflation = NULL, base = FALSE) {
  n_profiles <- length(means)
  mu <- matrix(means, length(y), n_profiles, byrow = TRUE)
  count_part <- if (.latents_negative_binomial(extra)) {
    .mixture_negative_binomial_log_density(
      y, mu, matrix(dispersion, length(y), n_profiles, byrow = TRUE))
  } else matrix(stats::dpois(y, mu, log = TRUE), length(y), n_profiles)
  density <- if (.latents_zero_inflated(extra)) {
    .mixture_zero_inflated_log_density(y, count_part, inflation)
  } else count_part
  if (base) list(log_density = density, base = count_part) else density
}

#' Maximize one zero-inflated count indicator's expected log likelihood
#'
#' A step first sets each profile's probability to its exact maximum with
#' the count part held, then refits the count part by EM over the structural
#' zeros (Lambert, 1992): every zero is split into its structural and count
#' parts (`.mixture_structural_zero()`) and the count part is refitted to the
#' rest -- the weighted mean count for a Poisson,
#' `.latents_negative_binomial_maximize()` for a negative binomial. With the
#' count part held, the weighted log likelihood of a profile, Z log(pi + (1 -
#' pi) f0) + N log(1 - pi) + const (Z and N the weights of the zero and the
#' positive counts, f0 the count part's probability of zero), is concave in
#' pi with its maximum at pi = 1 - N / ((Z + N)(1 - f0)), or on the boundary
#' when that is not positive; this replaces the EM share of structural zeros,
#' which from a small probability creeps up by a few percent a step, gaining
#' less per step than the stopping rule's threshold while the maximum lies
#' far away (review 2026-12-11). Each step raises the objective. By default
#' one step is taken per call: the structural zero is then one more latent
#' state of the fit's own EM, whose fixed point is the same maximum, and a
#' negative-binomial fit is ten times faster than iterating the inner EM to
#' convergence within every M-step. A probability whose maximum is on the
#' boundary is held at `plogis(.latents_min_inflation_logit)`, as in
#' `.mixture_update_inflation()`.
#'
#' @param value The indicator's counts (`NA` where unobserved).
#' @param posteriors n x C posterior weights.
#' @param extra Prepared indicators.
#' @param means,dispersion,inflation The current point, one per profile
#'   (`dispersion` `NULL` for a Poisson count part).
#' @param max_inner Most inner EM steps.
#' @return A list with `means`, `dispersion` and `inflation`.
#' @noRd
.latents_zero_inflated_maximize <- function(value, posteriors, extra, means, dispersion,
                                            inflation, max_inner = 1L) {
  observed <- !is.na(value)
  y <- value[observed]
  weight <- posteriors[observed, , drop = FALSE]
  negative_binomial <- .latents_negative_binomial(extra)
  shared <- identical(extra$count_dispersion, "equal")
  bound <- stats::plogis(.latents_min_inflation_logit)
  point <- list(means = means, dispersion = dispersion, inflation = inflation)
  objective <- function(at) {
    sum(weight * .latents_count_log_density(y, extra, at$means, at$dispersion,
                                            at$inflation))
  }
  zero_weight <- colSums(weight * (y == 0))
  positive_weight <- colSums(weight * (y > 0))
  step <- function(at) {
    # The count part's probability of zero, one per profile, as 1 - f0.
    not_zero <- -expm1(.latents_count_log_density(0, extra, at$means, at$dispersion,
                                                  at$inflation, base = TRUE)$base[1L, ])
    total <- zero_weight + positive_weight
    best <- 1 - positive_weight / pmax(total * not_zero, .Machine$double.xmin)
    # A profile without weight here has nothing to estimate; it stays on the
    # boundary, as the share of its (absent) structural zeros put it before.
    best[total <= 0] <- 0
    at$inflation <- pmin(pmax(best, bound), 1 - bound)
    base <- .latents_count_log_density(y, extra, at$means, at$dispersion,
                                       at$inflation, base = TRUE)$base
    structural <- .mixture_structural_zero(y, base, at$inflation)
    count_weight <- weight * (1 - structural)
    if (negative_binomial) {
      solved <- .latents_negative_binomial_maximize(y, count_weight, at$means,
                                                    at$dispersion, shared)
      at$means <- solved$means
      at$dispersion <- solved$dispersion
    } else {
      at$means <- pmax(colSums(count_weight * y) /
                         pmax(colSums(count_weight), .Machine$double.xmin), 1e-10)
    }
    at
  }
  current <- objective(point)
  iteration <- 0L
  # Inner EM steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_inner) {
    candidate <- step(point)
    value_now <- objective(candidate)
    iteration <- iteration + 1L
    # Rounding alone can lower the objective by a hair at the maximum.
    if (!is.finite(value_now) || value_now < current - 1e-12 * (1 + abs(current))) break
    point <- candidate
    gain <- value_now - current
    current <- value_now
    if (gain <= 1e-13 * (1 + abs(current))) break
  }
  point
}

#' Starting structural-zero probabilities of a zero-inflated count
#'
#' The weighted share of zeros beyond those a Poisson with the profile's mean
#' would give, held within 0.01 and 0.9.
#' @noRd
.latents_moment_inflation <- function(value, posteriors, means) {
  observed <- !is.na(value)
  weight <- posteriors * observed
  zeros <- colSums(weight * (ifelse(observed, value, 1) == 0)) /
    pmax(colSums(weight), .Machine$double.xmin)
  expected <- exp(-means)
  pmin(pmax((zeros - expected) / (1 - expected), 0.01), 0.9)
}

#' Maximize one censored indicator's expected log likelihood
#'
#' Newton-Raphson in Olsen's (1978) coordinates, gamma = mu / sigma and
#' h = 1 / sigma (one h per profile, or one shared), where the Tobit log
#' likelihood is globally concave: an interior value contributes
#' log h - (h y - gamma)^2 / 2, one at the lower bound c log Phi(h c - gamma)
#' and one at the upper bound d log Phi(gamma - h d). The exact Hessian is
#' negative definite, so each Newton direction ascends; a step is halved until
#' the objective does not fall. The variance is held at or above `floor`.
#' The update runs on the indicator standardized by its observed mean and
#' standard deviation and maps back, so it is equivariant under a shift or a
#' rescaling of the data: in raw coordinates a far-off origin (values near
#' 1e8) makes h y - gamma a difference of two huge numbers and the Hessian
#' too ill-conditioned for the Newton step (review 2026-12-11).
#'
#' @param value The indicator's values (`NA` where unobserved).
#' @param bounds `c(lower =, upper =)`.
#' @param posteriors n x C posterior weights.
#' @param means,variances The current point, one per profile.
#' @param shared Whether one variance is shared by every profile.
#' @param floor Smallest variance.
#' @param max_newton Most Newton steps.
#' @return A list with `means` and `variances` (one per profile).
#' @references Olsen, R. J. (1978). Note on the uniqueness of the maximum
#'   likelihood estimator for the Tobit model. Econometrica, 46(5), 1211-1215.
#' @noRd
.latents_censored_maximize <- function(value, bounds, posteriors, means, variances,
                                       shared = FALSE, floor = 0, max_newton = 100L) {
  observed <- !is.na(value)
  y <- value[observed]
  weight <- posteriors[observed, , drop = FALSE]
  n_profiles <- ncol(posteriors)
  n_scale <- if (shared) 1L else n_profiles
  # Which rows sit at a bound is read on the raw values, before the
  # standardization below can round one off its bound.
  lower <- y <= bounds[["lower"]]
  upper <- y >= bounds[["upper"]]
  interior <- !lower & !upper
  centre <- if (length(y) > 0L) mean(y) else 0
  spread <- if (length(y) > 1L) stats::sd(y) else 0
  if (!is.finite(spread) || spread <= 0) spread <- 1
  y <- (y - centre) / spread
  bounds <- (bounds - centre) / spread
  means <- (means - centre) / spread
  variances <- variances / spread^2
  floor <- floor / spread^2
  h_max <- if (floor > 0) 1 / sqrt(floor) else Inf
  unpack <- function(theta) {
    list(gamma = theta[seq_len(n_profiles)],
         h = rep_len(theta[n_profiles + seq_len(n_scale)], n_profiles))
  }
  # Per row and profile: the log density and its first and second
  # derivatives in gamma and h.
  pieces <- function(theta) {
    at <- unpack(theta)
    gamma <- matrix(at$gamma, length(y), n_profiles, byrow = TRUE)
    h <- matrix(at$h, length(y), n_profiles, byrow = TRUE)
    out <- list(value = matrix(0, length(y), n_profiles))
    out[c("g_gamma", "g_h", "h_gg", "h_gh", "h_hh")] <-
      rep(list(matrix(0, length(y), n_profiles)), 5L)
    if (any(interior)) {
      t_value <- h[interior, , drop = FALSE] * y[interior] - gamma[interior, , drop = FALSE]
      out$value[interior, ] <- log(h[interior, , drop = FALSE]) - t_value^2 / 2 -
        0.5 * log(2 * pi)
      out$g_gamma[interior, ] <- t_value
      out$g_h[interior, ] <- 1 / h[interior, , drop = FALSE] - t_value * y[interior]
      out$h_gg[interior, ] <- -1
      out$h_gh[interior, ] <- y[interior]
      out$h_hh[interior, ] <- -1 / h[interior, , drop = FALSE]^2 - y[interior]^2
    }
    # A bound row has index a = sign_gamma gamma + h * point_h, with
    # log Phi(a): derivative lambda, second derivative -lambda (a + lambda).
    sides <- list(list(rows = lower, sign = -1, point = bounds[["lower"]]),
                  list(rows = upper, sign = 1, point = -bounds[["upper"]]))
    Reduce(function(out, side) {
      rows <- side$rows
      if (!any(rows)) return(out)
      a <- side$sign * gamma[rows, , drop = FALSE] + h[rows, , drop = FALSE] * side$point
      log_phi <- stats::pnorm(a, log.p = TRUE)
      mills <- exp(stats::dnorm(a, log = TRUE) - log_phi)
      curvature <- -mills * (a + mills)
      out$value[rows, ] <- log_phi
      out$g_gamma[rows, ] <- side$sign * mills
      out$g_h[rows, ] <- side$point * mills
      out$h_gg[rows, ] <- curvature
      out$h_gh[rows, ] <- side$sign * side$point * curvature
      out$h_hh[rows, ] <- side$point^2 * curvature
      out
    }, sides, out)
  }
  objective <- function(theta) {
    if (any(theta[n_profiles + seq_len(n_scale)] <= 0)) return(-Inf)
    sum(weight * pieces(theta)$value)
  }
  derivatives <- function(theta) {
    part <- pieces(theta)
    sums <- lapply(part[c("g_gamma", "g_h", "h_gg", "h_gh", "h_hh")],
                   function(block) colSums(weight * block))
    collapse <- function(values) if (shared) sum(values) else values
    gradient <- c(sums$g_gamma, collapse(sums$g_h))
    hessian <- matrix(0, n_profiles + n_scale, n_profiles + n_scale)
    scale_at <- n_profiles + if (shared) rep(1L, n_profiles) else seq_len(n_profiles)
    hessian[cbind(seq_len(n_profiles), seq_len(n_profiles))] <- sums$h_gg
    hessian[cbind(seq_len(n_profiles), scale_at)] <- sums$h_gh
    hessian[cbind(scale_at, seq_len(n_profiles))] <- sums$h_gh
    hessian[n_profiles + seq_len(n_scale), n_profiles + seq_len(n_scale)] <-
      diag(collapse(sums$h_hh), n_scale)
    list(gradient = gradient, hessian = hessian)
  }
  sigma <- sqrt(pmax(variances, floor, .Machine$double.xmin))
  start_h <- 1 / sigma
  theta <- c(means / sigma, if (shared) mean(start_h) else start_h)
  theta[n_profiles + seq_len(n_scale)] <- pmin(theta[n_profiles + seq_len(n_scale)], h_max)
  value_now <- objective(theta)
  iteration <- 0L
  total_weight <- sum(weight)
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  while (iteration < max_newton) {
    parts <- derivatives(theta)
    at_cap <- n_profiles + which(theta[n_profiles + seq_len(n_scale)] >= h_max)
    held <- at_cap[parts$gradient[at_cap] > 0]
    free <- setdiff(seq_along(theta), held)
    if (max(abs(parts$gradient[free])) <= 1e-10 * (1 + total_weight)) break
    information <- -parts$hessian[free, free, drop = FALSE]
    ridge <- 1e-12 * (1 + max(abs(diag(information))))
    factor <- tryCatch(chol(information + diag(ridge, length(free))),
                       error = function(error) NULL)
    direction <- if (is.null(factor)) parts$gradient[free] /
      pmax(abs(diag(information)), 1) else
        backsolve(factor, forwardsolve(t(factor), parts$gradient[free]))
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- theta
      candidate[free] <- theta[free] + step * direction
      candidate[n_profiles + seq_len(n_scale)] <-
        pmin(candidate[n_profiles + seq_len(n_scale)], h_max)
      candidate_value <- objective(candidate)
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value_now - 1e-12 * (1 + abs(value_now))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    theta <- candidate
    value_now <- candidate_value
    iteration <- iteration + 1L
  }
  at <- unpack(theta)
  list(means = centre + spread * at$gamma / at$h, variances = spread^2 / at$h^2)
}

#' A moment start for the censored indicators: weighted mean and variance
#' per profile, the censored values taken as observed
#' @noRd
.latents_moment_censored <- function(value, posteriors, floor) {
  observed <- !is.na(value)
  y <- ifelse(observed, value, 0)
  weight <- posteriors * observed
  total <- pmax(colSums(weight), .Machine$double.xmin)
  means <- colSums(weight * y) / total
  variances <- colSums(weight * outer(y, means, "-")^2) / total
  list(means = means, variances = pmax(variances, floor, 1e-8 * stats::var(value[observed])))
}

#' The smallest variance of each censored indicator
#'
#' A profile that holds a single interior value would otherwise drive its
#' variance to zero and the likelihood to infinity, as `min_variance` stops
#' for the continuous indicators; the floor is 1e-8 of the indicator's
#' sample variance, far below any variance a fit reports. The variance is
#' that of every row the indicators were prepared on: a subset of rows (an
#' occasion's block, `.latents_extra_rows()`) carries the floor of the whole
#' data in `censored_floor`, since an occasion can observe one value or none,
#' where its own sample variance is `NA` (review 2026-12-11).
#' @noRd
.latents_censored_floor <- function(extra) {
  if (is.null(extra$censored)) return(numeric())
  if (!is.null(extra$censored_floor)) return(extra$censored_floor)
  vapply(seq_len(ncol(extra$censored)), function(j) {
    1e-8 * stats::var(extra$censored[, j], na.rm = TRUE)
  }, numeric(1))
}

#' Is a censored variance at its floor?
#'
#' A profile whose interior values are one repeated value, or that holds a
#' single one, has its censored variance held at the floor
#' (`.latents_censored_floor()`): a boundary of the fit, as a normal variance
#' at `min_variance` is.
#' @param parameters Carrying `censored_variances` (C x J), or `NULL`.
#' @param extra Prepared indicators.
#' @return A single logical.
#' @noRd
.latents_censored_at_floor <- function(parameters, extra) {
  variances <- parameters$censored_variances
  if (is.null(extra$censored) || is.null(variances)) return(FALSE)
  floors <- matrix(.latents_censored_floor(extra), nrow(variances), ncol(variances),
                   byrow = TRUE)
  any(variances <= floors * (1 + 1e-6))
}

#' Does a profile hold too few censored values inside the bounds?
#'
#' A Tobit mean and variance are identified by the values between the
#' censoring points; a profile whose posterior weight there is below one
#' (its members all at a bound) has its likelihood rising as its mean runs
#' off to minus or plus infinity, which EM follows to an arbitrary point
#' (review 2026-12-11). The preparation's check of two interior values is
#' pooled over profiles; this one is per profile and indicator, on the
#' posterior weights the M-step used.
#' @param extra Prepared indicators.
#' @param posteriors Rows x profiles M-step weights for the rows of `extra`.
#' @return A single logical.
#' @noRd
.latents_censored_unsupported <- function(extra, posteriors) {
  if (is.null(extra$censored) || is.null(posteriors)) return(FALSE)
  values <- extra$censored
  bounds <- extra$censored_bounds
  interior <- !is.na(values) &
    sweep(values, 2L, bounds["lower", ], ">") & sweep(values, 2L, bounds["upper", ], "<")
  interior[is.na(interior)] <- FALSE
  any(crossprod(posteriors, interior * 1) < 1)
}

#' Does a profile hold too few positive zero-inflated counts?
#'
#' A zero-inflated count's structural-zero probability and count mean are
#' told apart by the positive counts: a profile whose posterior weight on
#' them is below one (its members' counts all zero) has a likelihood that
#' depends on the two only through its probability of a zero, pi + (1 - pi)
#' f(0), so it is flat along a ridge on which EM stops anywhere (a mean of
#' 0.005 with a probability of 0.17, or a probability at its cap with any
#' mean), and its standard errors describe nothing (review 2026-12-11). As
#' `.latents_censored_unsupported()`, per profile and indicator, on the
#' posterior weights the M-step used.
#' @param extra Prepared indicators.
#' @param posteriors Rows x profiles M-step weights for the rows of `extra`.
#' @return A single logical.
#' @noRd
.latents_inflation_unsupported <- function(extra, posteriors) {
  if (is.null(extra$count) || is.null(posteriors) || !.latents_zero_inflated(extra)) {
    return(FALSE)
  }
  positive <- !is.na(extra$count) & extra$count > 0
  any(crossprod(posteriors, positive * 1) < 1)
}

#' The latents_boundary message of `.latents_inflation_unsupported()`
#' @noRd
.latents_inflation_unsupported_message <- paste(
  "A profile holds less than one positive count of a zero-inflated count",
  "indicator, so its structural-zero probability and count mean are not",
  "separately identified (only its probability of a zero is); this is a",
  "boundary fit.")

#' Is a structural-zero probability at its cap?
#'
#' A profile whose counts are all zeros puts its probability at
#' `plogis(-.latents_min_inflation_logit)`, where Wald inference does not
#' apply, as at the floor.
#' @param inflation Probabilities, or `NULL`.
#' @return A single logical.
#' @noRd
.latents_inflation_at_cap <- function(inflation) {
  length(inflation) > 0L &&
    any(inflation >= 1 - stats::plogis(.latents_min_inflation_logit) * (1 + 1e-6))
}

#' M-step of the censored indicators
#' @param extra Prepared indicators.
#' @param posteriors n x C posterior weights.
#' @param previous The current parameters (`NULL` blocks at the start).
#' @return A list with `censored_means` and `censored_variances` (C x J), or
#'   `NULL`s when there are none.
#' @noRd
.latents_censored_maximize_all <- function(extra, posteriors, previous) {
  if (is.null(extra$censored)) {
    return(list(censored_means = NULL, censored_variances = NULL))
  }
  n_profiles <- ncol(posteriors)
  floors <- .latents_censored_floor(extra)
  shared <- identical(extra$censored_variance, "equal")
  solved <- lapply(seq_len(ncol(extra$censored)), function(j) {
    value <- extra$censored[, j]
    start <- if (is.null(previous$censored_means)) {
      moments <- .latents_moment_censored(value, posteriors, floors[[j]])
      if (shared) moments$variances <- rep(mean(moments$variances), n_profiles)
      moments
    } else list(means = previous$censored_means[, j],
                variances = previous$censored_variances[, j])
    .latents_censored_maximize(value, extra$censored_bounds[, j], posteriors,
                               start$means, start$variances, shared, floors[[j]])
  })
  names_of <- list(NULL, colnames(extra$censored))
  list(censored_means = matrix(vapply(solved, `[[`, numeric(n_profiles), "means"),
                               n_profiles, dimnames = names_of),
       censored_variances = matrix(vapply(solved, `[[`, numeric(n_profiles), "variances"),
                                   n_profiles, dimnames = names_of))
}

#' Per-row scores of the censored indicators, on each profile's mean and log
#' variance
#'
#' Fisher's identity: the posterior times the derivative of the row's log
#' density, from `.mixture_censored_pieces()`; in log variance, half the
#' derivative in log sigma.
#' @return n x (J (C + rows)) matrix, per indicator the means then the
#'   variances (one shared column, or one per profile).
#' @noRd
.latents_censored_scores <- function(extra, posteriors, parameters) {
  n_rows <- nrow(posteriors)
  shared <- identical(extra$censored_variance, "equal")
  blocks <- lapply(seq_len(ncol(extra$censored) %||% 0L), function(j) {
    pieces <- .latents_censored_pieces(extra, parameters, j, derivatives = TRUE)
    observed <- pieces$observed
    means <- matrix(0, n_rows, ncol(posteriors))
    variances <- matrix(0, n_rows, ncol(posteriors))
    means[observed, ] <- posteriors[observed, , drop = FALSE] * pieces$gradient
    variances[observed, ] <- posteriors[observed, , drop = FALSE] *
      pieces$score_log_sigma / 2
    if (shared) variances <- matrix(rowSums(variances), n_rows)
    cbind(means, variances)
  })
  do.call(cbind, blocks)
}

#' The censored indicators as a tidy table
#' @param x A fit carrying censored indicators.
#' @param data Optional fitting data.
#' @param standard_errors Whether to add the Wald standard errors.
#' @return One row per profile and censored indicator: `profile`,
#'   `indicator`, `censoring`, `lower`, `upper` (the censoring points,
#'   infinite on an uncensored side), `mean` and `variance` of the latent
#'   normal variable; with `standard_errors`, `standard_error` and
#'   `variance_standard_error`.
#' @noRd
.latents_censored_frame <- function(x, data = NULL, standard_errors = TRUE) {
  means <- x$censored_means
  if (is.null(means)) {
    return(data.frame(profile = integer(), indicator = character(),
                      censoring = character(), lower = numeric(), upper = numeric(),
                      mean = numeric(), variance = numeric()))
  }
  extra <- x$extra_data
  indicator <- rep(colnames(means), each = nrow(means))
  frame <- data.frame(profile = rep(seq_len(nrow(means)), times = ncol(means)),
                      indicator = indicator,
                      censoring = unname(extra$censoring[indicator]),
                      lower = unname(extra$censored_bounds["lower", indicator]),
                      upper = unname(extra$censored_bounds["upper", indicator]),
                      mean = as.vector(means),
                      variance = as.vector(x$censored_variances),
                      stringsAsFactors = FALSE)
  if (!isTRUE(standard_errors)) return(frame)
  errors <- .multilpa_table_errors(x, data, boundary = "fix")
  shared <- identical(extra$censored_variance, "equal")
  frame$standard_error <- if (is.null(errors)) NA_real_ else
    .multilpa_match_error(errors, "censored_mean", frame$profile, frame$indicator)
  # As for the normal variances: a variance one profile shares with no
  # other (a one-profile fit) is labelled `shared` by the inference tables.
  owned_by <- function(owner) {
    .multilpa_match_error(errors, "censored_variance", owner, frame$indicator)
  }
  frame$variance_standard_error <- if (is.null(errors)) NA_real_ else {
    specific <- if (shared) rep(NA_real_, nrow(frame)) else owned_by(frame$profile)
    ifelse(is.na(specific), owned_by(rep("shared", nrow(frame))), specific)
  }
  frame
}

#' Draw censored values: a normal draw, held at the censoring points
#' @noRd
.latents_draw_censored <- function(object, profile) {
  extra <- object$extra_data
  draws <- lapply(seq_len(ncol(extra$censored) %||% 0L), function(j) {
    latent <- stats::rnorm(length(profile), object$censored_means[profile, j],
                           sqrt(object$censored_variances[profile, j]))
    pmin(pmax(latent, extra$censored_bounds["lower", j]),
         extra$censored_bounds["upper", j])
  })
  stats::setNames(draws, colnames(extra$censored))
}

#' Encode new rows' censored indicators on the fit's censoring points
#' @return The numeric matrix; a value beyond a censoring point, which the
#'   model gives no probability, raises `latents_bad_data`.
#' @noRd
.latents_censored_like <- function(extra, newdata, checked) {
  if (is.null(extra$censored)) return(NULL)
  n <- nrow(newdata)
  matrix(vapply(colnames(extra$censored), function(name) {
    value <- newdata[[name]]
    observed <- value[!is.na(value)]
    if (!is.numeric(value) || !is.null(dim(value)) || any(!is.finite(observed))) {
      stop(errorCondition(sprintf(
        "Censored indicator `%s` must hold finite numbers.", name),
        class = "latents_bad_data", call = NULL))
    }
    beyond <- !is.na(value) & checked &
      (value < extra$censored_bounds["lower", name] |
         value > extra$censored_bounds["upper", name])
    if (any(beyond)) {
      stop(errorCondition(sprintf(paste(
        "Censored indicator `%s` has values beyond the fit's censoring points",
        "(%s to %s)."), name, format(extra$censored_bounds["lower", name]),
        format(extra$censored_bounds["upper", name])),
        class = "latents_bad_data", call = NULL))
    }
    as.numeric(value)
  }, numeric(n)), n, dimnames = list(NULL, colnames(extra$censored)))
}

#' Per-row scores of one zero-inflated count indicator
#'
#' Fisher's identity with the structural zero as a further latent state:
#' with s the probability that a row's count is a structural zero, given the
#' count and the profile (`.mixture_structural_zero()`), the score of the
#' count part is (1 - s) times its own score, and that of the inflation
#' logit is s - pi.
#' @return n x (C + dispersion rows + C) matrix: log means, log dispersions
#'   (negative binomial), inflation logits.
#' @noRd
.latents_zero_inflated_scores <- function(extra, value, posteriors, parameters, j) {
  n_rows <- nrow(posteriors)
  n_profiles <- ncol(posteriors)
  observed <- !is.na(value)
  y <- value[observed]
  weight <- posteriors[observed, , drop = FALSE]
  means <- parameters$count_means[, j]
  dispersion <- parameters$count_dispersion[, j]
  inflation <- parameters$count_inflation[, j]
  base <- .latents_count_log_density(y, extra, means, dispersion, inflation,
                                     base = TRUE)$base
  structural <- .mixture_structural_zero(y, base, inflation)
  count_weight <- weight * (1 - structural)
  fill <- function(block) {
    out <- matrix(0, n_rows, ncol(block))
    out[observed, ] <- block
    out
  }
  if (.latents_negative_binomial(extra)) {
    parts <- .latents_negative_binomial_scores(y, means, dispersion)
    dispersion_scores <- count_weight * parts$log_dispersion
    if (identical(extra$count_dispersion, "equal")) {
      dispersion_scores <- matrix(rowSums(dispersion_scores), length(y))
    }
    mean_scores <- count_weight * parts$log_mean
  } else {
    dispersion_scores <- matrix(0, length(y), 0L)
    mean_scores <- count_weight * (y - matrix(means, length(y), n_profiles, byrow = TRUE))
  }
  inflation_scores <- weight * (structural -
                                  matrix(inflation, length(y), n_profiles, byrow = TRUE))
  cbind(fill(mean_scores), fill(dispersion_scores), fill(inflation_scores))
}

#' The `censoring` argument that refits a fit's censored indicators
#'
#' The sides, carrying the fit's censoring points in a `censoring_points`
#' attribute, so that a refit to a resample or a simulated sample keeps the
#' fit's bounds (`.latents_prepare_censored()`).
#' @param fit A fit.
#' @return The fit's named sides, or `"below"` when it has none.
#' @noRd
.latents_refit_censoring <- function(fit) {
  sides <- fit$extra_data$censoring
  if (length(sides) == 0L) return("below")
  sides <- stats::setNames(as.character(sides), names(sides))
  attr(sides, "censoring_points") <- fit$extra_data$censored_bounds
  sides
}

# Cumulative-link ordinal indicators -------------------------------------------
#
# `ordinal_model = "cumulative"`: P(Y <= k | c) = F(tau_k - eta_c), with
# thresholds tau_1 < ... < tau_(K-1) shared by every profile, one location
# eta_c per profile (the last profile's is 0) and F the logistic (`link =
# "logit"`, the proportional-odds model of McCullagh, 1980) or the normal
# distribution function (`link = "probit"`). The profile's own thresholds,
# tau_k - eta_c, are Mplus's class thresholds under thresholds held equal
# across classes up to a class shift, and Latent GOLD's `cumlogit` /
# `probit` scale types with a `Cluster` effect. The thresholds sit in the
# fit's `ordinal_intercepts` and the locations in `ordinal_locations`, the
# blocks of the adjacent-category model, so every engine carries them alike.

#' The ordinal model of a fit's ordinal indicators
#' @return `"adjacent"` or `"cumulative"`.
#' @noRd
.latents_ordinal_model <- function(extra) extra$ordinal_model %||% "adjacent"

#' Is a fit's ordinal model cumulative?
#' @noRd
.latents_cumulative <- function(extra) identical(.latents_ordinal_model(extra), "cumulative")

#' Fix the ordinal model of prepared indicators
#' @param extra Prepared indicators, or `NULL`.
#' @param ordinal_model `"adjacent"` or `"cumulative"`.
#' @param link `"logit"` or `"probit"`.
#' @return `extra` with `ordinal_model` and `ordinal_link` set when it has
#'   ordinal indicators and the model is cumulative (an adjacent-category
#'   fit keeps the fields it always had).
#' @noRd
.latents_set_ordinal_model <- function(extra, ordinal_model = "adjacent", link = "logit") {
  if (is.null(extra$ordinal) || identical(ordinal_model, "adjacent")) return(extra)
  extra$ordinal_model <- ordinal_model
  extra$ordinal_link <- link
  extra
}

#' Check the ordinal model arguments
#'
#' `link` is the link of the cumulative model; the adjacent-category model is
#' a logit model only, so `link = "probit"` with it is refused
#' (`latents_bad_argument`). Either argument given without ordinal
#' indicators changes nothing and warns (`latents_unused_argument`).
#' @noRd
.latents_check_ordinal_model <- function(ordinal, ordinal_model, link) {
  if (length(ordinal) > 0L && identical(ordinal_model, "adjacent") &&
      identical(link, "probit")) {
    stop(errorCondition(paste(
      "`link = \"probit\"` is a link of the cumulative ordinal model; the",
      "adjacent-category model is a logit model. Use `ordinal_model =",
      "\"cumulative\"`."), class = "latents_bad_argument", call = NULL))
  }
  unused <- c(if (length(ordinal) == 0L && !identical(ordinal_model, "adjacent"))
                list(ordinal_model = ordinal_model),
              if (length(ordinal) == 0L && !identical(link, "logit")) list(link = link))
  .latents_warn_unused_arguments(
    unused, "This model",
    "`ordinal_model` and `link` apply to the indicators named in `ordinal`.")
  invisible(NULL)
}

#' Distribution and density functions of a cumulative link
#' @noRd
.latents_link_functions <- function(link) {
  if (identical(link, "probit")) {
    list(cdf = stats::pnorm, density = stats::dnorm, quantile = stats::qnorm)
  } else {
    list(cdf = stats::plogis, density = stats::dlogis, quantile = stats::qlogis)
  }
}

#' Log category probabilities under a cumulative link, profiles x categories
#'
#' P(k | c) = F(tau_k - eta_c) - F(tau_(k-1) - eta_c), formed from the lower
#' tail where both bounds are below zero and from the upper tail where both
#' are above, so neither tail loses its digits to cancellation, and in log
#' space, `log F(a) + log(1 - F(b) / F(a))`, so a category far in a tail
#' keeps its finite log probability where the probability itself underflows
#' (a probit bound of -100: -5005.5, review M3, D8).
#' @param thresholds The K - 1 thresholds, increasing.
#' @param locations The C profile locations.
#' @param link `"logit"` or `"probit"`.
#' @return A C x K matrix of log probabilities; `-Inf` for a category whose
#'   thresholds are out of order. Out of order, the other categories'
#'   probabilities no longer sum to one, so callers keep the thresholds
#'   ordered (`.latents_cumulative_maximize()`, `.lta_ordered_chart()`).
#' @noRd
.latents_cumulative_log_probabilities <- function(thresholds, locations, link = "logit") {
  cdf <- .latents_link_functions(link)$cdf
  extended <- c(-Inf, thresholds, Inf)
  upper <- outer(-locations, extended[-1L], "+")
  lower <- outer(-locations, extended[-length(extended)], "+")
  from_upper_tail <- lower > 0
  # The larger and the smaller tail mass of the two bounds, as logs.
  larger <- ifelse(from_upper_tail, cdf(lower, lower.tail = FALSE, log.p = TRUE),
                   cdf(upper, log.p = TRUE))
  smaller <- ifelse(from_upper_tail, cdf(upper, lower.tail = FALSE, log.p = TRUE),
                    cdf(lower, log.p = TRUE))
  # `.ordinal_log1mexp()` (R/mixture-regression-ordinal.R) is log(1 - exp(-gap)).
  ordered <- upper > lower & larger > -Inf
  out <- rep(-Inf, length(upper))
  out[ordered] <- larger[ordered] +
    .ordinal_log1mexp(pmax(larger[ordered] - smaller[ordered], 0))
  dim(out) <- c(length(locations), length(extended) - 1L)
  out
}

#' Derivatives of the cumulative category probabilities
#'
#' For P(k | c) = F(a) - F(b), a = tau_k - eta_c, b = tau_(k-1) - eta_c:
#' dP / d tau_k = f(a), dP / d tau_(k-1) = -f(b), dP / d eta_c = f(b) - f(a),
#' an infinite bound contributing nothing. The same derivatives divided by
#' P are formed in log space, `exp(log f - log P)`, so they stay finite where
#' P and f both underflow.
#' @return A list: `probability` (C x K), `log_probability` (C x K),
#'   `thresholds` (C x K x (K - 1)) and `locations` (C x K), the derivatives
#'   of each probability, and `scaled_thresholds` and `scaled_locations`, the
#'   same divided by the probability (zero for a category of probability
#'   zero).
#' @noRd
.latents_cumulative_derivatives <- function(thresholds, locations, link = "logit") {
  density <- .latents_link_functions(link)$density
  n_profiles <- length(locations)
  n_thresholds <- length(thresholds)
  n_categories <- n_thresholds + 1L
  log_probability <- .latents_cumulative_log_probabilities(thresholds, locations, link)
  probability <- exp(log_probability)
  bounds <- outer(-locations, thresholds, "+")
  at <- density(bounds)
  dim(at) <- c(n_profiles, n_thresholds)
  log_at <- density(bounds, log = TRUE)
  dim(log_at) <- c(n_profiles, n_thresholds)
  upper <- cbind(at, 0)
  lower <- cbind(0, at)
  positive <- is.finite(log_probability)
  scaled <- function(log_value) {
    out <- matrix(0, n_profiles, n_categories)
    out[positive] <- exp(log_value[positive] - log_probability[positive])
    out
  }
  scaled_upper <- scaled(cbind(log_at, -Inf))
  scaled_lower <- scaled(cbind(-Inf, log_at))
  by_threshold <- array(0, c(n_profiles, n_categories, n_thresholds))
  scaled_threshold <- array(0, c(n_profiles, n_categories, n_thresholds))
  invisible(lapply(seq_len(n_thresholds), function(k) {
    by_threshold[, k, k] <<- at[, k]
    by_threshold[, k + 1L, k] <<- -at[, k]
    scaled_threshold[, k, k] <<- scaled_upper[, k]
    scaled_threshold[, k + 1L, k] <<- -scaled_lower[, k + 1L]
  }))
  list(probability = probability, log_probability = log_probability,
       thresholds = by_threshold, locations = lower - upper,
       scaled_thresholds = scaled_threshold,
       scaled_locations = scaled_lower - scaled_upper)
}

#' Maximize one cumulative ordinal indicator's expected log likelihood
#'
#' Fisher scoring on `sum_ck N_ck log P(k | c)`, the thresholds then the
#' first C - 1 locations: the expected information of a multinomial, which
#' is positive definite, with steps halved until the objective does not fall
#' and the thresholds stay ordered. The objective is concave (Pratt, 1981),
#' so the stationary point is the maximum.
#'
#' @param counts C x K posterior-weighted category counts.
#' @param thresholds,locations The current point; thresholds out of order
#'   (as at a start) are replaced by those of the pooled proportions.
#' @param link `"logit"` or `"probit"`.
#' @param max_newton Most scoring steps.
#' @return A list with `intercepts` (the thresholds) and `locations`.
#' @references Pratt, J. W. (1981). Concavity of the log likelihood. Journal
#'   of the American Statistical Association, 76, 103-106.
#' @noRd
.latents_cumulative_maximize <- function(counts, thresholds, locations, link = "logit",
                                         max_newton = 200L) {
  n_profiles <- nrow(counts)
  n_categories <- ncol(counts)
  n_thresholds <- n_categories - 1L
  if (!all(is.finite(thresholds)) || any(diff(thresholds) <= 0) ||
      length(thresholds) != n_thresholds) {
    pooled <- cumsum(colSums(counts) + 0.5)
    shares <- pooled[seq_len(n_thresholds)] / pooled[[n_categories]]
    thresholds <- .latents_link_functions(link)$quantile(shares)
    locations <- numeric(n_profiles)
  }
  totals <- rowSums(counts)
  free_locations <- seq_len(n_profiles - 1L)
  unpack <- function(theta) {
    list(thresholds = theta[seq_len(n_thresholds)],
         locations = c(theta[n_thresholds + free_locations], 0))
  }
  objective <- function(theta) {
    point <- unpack(theta)
    if (any(diff(point$thresholds) <= 0)) return(-Inf)
    log_probability <- .latents_cumulative_log_probabilities(point$thresholds,
                                                             point$locations, link)
    sum(ifelse(counts > 0, counts * log_probability, 0))
  }
  derivatives <- function(theta) {
    point <- unpack(theta)
    parts <- .latents_cumulative_derivatives(point$thresholds, point$locations, link)
    probability <- pmax(parts$probability, .Machine$double.xmin)
    # Per profile and category, the gradient of P in the free coordinates.
    by_cell <- lapply(seq_len(n_profiles), function(profile) {
      location <- matrix(0, n_categories, n_profiles - 1L)
      if (profile < n_profiles) location[, profile] <- parts$locations[profile, ]
      cbind(matrix(parts$thresholds[profile, , ], n_categories, n_thresholds), location)
    })
    gradient <- Reduce(`+`, lapply(seq_len(n_profiles), function(profile) {
      drop(crossprod(by_cell[[profile]], counts[profile, ] / probability[profile, ]))
    }))
    information <- Reduce(`+`, lapply(seq_len(n_profiles), function(profile) {
      totals[profile] * crossprod(by_cell[[profile]],
                                  by_cell[[profile]] / probability[profile, ])
    }))
    list(gradient = gradient, information = information)
  }
  theta <- c(thresholds, locations[free_locations])
  value <- objective(theta)
  iteration <- 0L
  # Scoring steps refine one estimate in sequence; nothing to vectorize. A
  # ridge far below the data scale keeps an unobserved category solvable.
  while (iteration < max_newton) {
    parts <- derivatives(theta)
    if (max(abs(parts$gradient)) <= 1e-10 * (1 + sum(totals))) break
    ridge <- 1e-10 * (1 + max(abs(diag(parts$information))))
    factor <- chol(parts$information + diag(ridge, nrow(parts$information)))
    direction <- backsolve(factor, forwardsolve(t(factor), parts$gradient))
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- theta + step * direction
      candidate_value <- objective(candidate)
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value - 1e-12 * (1 + abs(value))
      if (!accepted) step <- step / 2
    }
    if (!accepted) break
    theta <- candidate
    value <- candidate_value
    iteration <- iteration + 1L
  }
  point <- unpack(theta)
  list(intercepts = point$thresholds, locations = point$locations)
}

#' Per-row scores of one cumulative ordinal indicator
#'
#' Fisher's identity: the posterior times d log P(y_i | c), that is the
#' derivative of the observed category's probability over the probability.
#' @return n x ((K - 1) + (C - 1)): thresholds, then the first C - 1
#'   locations.
#' @noRd
.latents_cumulative_scores <- function(code, posteriors, thresholds, locations, link) {
  n_rows <- length(code)
  n_profiles <- ncol(posteriors)
  observed <- !is.na(code)
  parts <- .latents_cumulative_derivatives(thresholds, locations, link)
  probability <- pmax(parts$probability, .Machine$double.xmin)
  weight <- posteriors * observed
  cell <- ifelse(observed, code, 1L)
  threshold_scores <- vapply(seq_along(thresholds), function(k) {
    ratio <- parts$thresholds[, , k] / probability
    dim(ratio) <- dim(probability)
    rowSums(weight * t(ratio[, cell, drop = FALSE]))
  }, numeric(n_rows))
  location_ratio <- parts$locations / probability
  location_scores <- vapply(seq_len(n_profiles - 1L), function(profile) {
    weight[, profile] * location_ratio[profile, cell]
  }, numeric(n_rows))
  cbind(matrix(threshold_scores, n_rows), matrix(location_scores, n_rows))
}
