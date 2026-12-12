# Regression tests of the review of the integrated growth mixture
# (R/quadrature-multi.R, R/growth-integrated.R, R/growth-integrated-methods.R):
# one block per finding, each failing on the code before its fix.

skip_on_cran()

# Persons with five occasions and a random intercept (and slope on `day`).
review_counts <- function(n = 80L, seed = 11L, slope_sd = 0, intercept_sd = 0.5) {
  set.seed(seed)
  days <- 0:4
  out <- data.frame(id = rep(seq_len(n), each = length(days)), day = rep(days, n))
  intercept <- stats::rnorm(n, 0, intercept_sd)
  slope <- stats::rnorm(n, 0, slope_sd)
  class <- rep(c(0, 1), length.out = n)
  out$y <- stats::rpois(nrow(out), exp(0.3 + 0.9 * class[out$id] + 0.1 * out$day +
                                         intercept[out$id] + slope[out$id] * out$day))
  out
}

review_fit <- function(data, formula = y ~ day, family = "poisson", n_classes = 1,
                       random = "intercept", ...) {
  mixture_regression(formula, data = data, n_classes = n_classes, family = family,
                     id = "id", class_level = "group", random = random, seed = 1, ...)
}

# Small fixtures sit on a boundary, or have too few points on purpose: those
# two warnings, and no other, are expected of them.
review_expected <- function(expr) {
  muffle <- function(condition) invokeRestart("muffleWarning")
  withCallingHandlers(expr, latents_random_boundary = muffle,
                      latents_quadrature_inaccurate = muffle)
}

# ---------------------------------------------------------------------------
# 1. The posterior mode search

test_that("the mode of a zero count under a huge mean is found, not stopped at a cap", {
  # h(u) = -exp(100 + u) - u^2 / 2: a Newton step from 0 has length one.
  derivatives <- function(u) {
    mean <- exp(100 + u[, 1L])
    list(value = -mean, gradient = matrix(-mean, ncol = 1L),
         information = matrix(mean, ncol = 1L))
  }
  truth <- stats::uniroot(function(u) -exp(100 + u) - u, c(-100, -90), tol = 1e-13)$root
  found <- latents:::.agh_mode(derivatives, matrix(0, 1L, 1L))
  expect_equal(found$mode[1L, 1L], truth, tolerance = 1e-8)
  expect_true(found$converged)
  expect_lt(found$iterations, 60L)
})

test_that("a search that cannot move is not called converged", {
  # Every trial away from the start is NaN: no step is accepted.
  derivatives <- function(u) {
    list(value = ifelse(abs(u[, 1L]) < 1e-12, 0, NaN), gradient = matrix(3, nrow(u), 1L),
         information = matrix(1, nrow(u), 1L))
  }
  found <- latents:::.agh_mode(derivatives, matrix(0, 2L, 1L))
  expect_identical(found$unit_converged, c(FALSE, FALSE))
  expect_false(found$converged)
  expect_equal(found$mode, matrix(0, 2L, 1L))
})

test_that("a zero-inflated person's higher mode places the nodes", {
  data <- data.frame(id = rep(1:6, each = 2L), y = c(0, 0, 3, 1, 0, 2, 5, 0, 1, 1, 0, 4))
  fit <- review_expected(review_fit(data, y ~ 1, "zero_inflated_poisson",
                                     n_starts = 1, vcov_type = "none"))
  spec <- fit$spec
  params <- fit$params
  # Two zeros, inflation 0.01, eta = log(1000) + 5 u: zero is a stationary
  # point of the posterior (both zeros structural), the mode is near -1.73.
  params$beta[] <- log(1000)
  params$inflation[] <- 0.01
  params$random_factor <- list(matrix(5, 1L, 1L))
  likelihood <- function(u) (0.01 + 0.99 * exp(-1000 * exp(5 * u)))^2 * stats::dnorm(u)
  exact <- stats::integrate(likelihood, -Inf, -1, rel.tol = 1e-12)$value +
    stats::integrate(likelihood, -1, Inf, rel.tol = 1e-12)$value
  nodes <- latents:::.gi_locate(spec, params)
  expect_equal(nodes$mode[1L, 1L], -1.73, tolerance = 0.01)
  expect_true(nodes$converged)
  marginal <- exp(latents:::.gi_evaluate(spec, params, nodes)$log_density[1L, 1L])
  expect_equal(marginal, exact, tolerance = 0.02)
  # Where the last modes were does not change the nodes.
  again <- latents:::.gi_locate(spec, params, start = lapply(nodes$warm, \(mode) mode + 3))
  expect_equal(again$mode, nodes$mode, tolerance = 1e-7)
})

test_that("the nodes do not depend on where the mode search starts", {
  data <- review_counts(40L)
  fit <- review_fit(data, n_starts = 1, vcov_type = "none")
  cold <- latents:::.gi_locate(fit$spec, fit$params)
  warm <- latents:::.gi_locate(fit$spec, fit$params, start = cold$mode - 2)
  expect_equal(warm$mode, cold$mode, tolerance = 1e-7)
  expect_equal(latents:::.gi_evaluate(fit$spec, fit$params, warm)$log_likelihood,
               fit$log_likelihood, tolerance = 1e-10)
  # The final assembly keeps the search's modes: the fit's are the modes.
  expect_equal(fit$nodes$mode, cold$mode, tolerance = 1e-7)
})

test_that("a mode that is not found makes the fit unconverged", {
  data <- review_counts(30L)
  search <- latents:::.agh_mode
  testthat::local_mocked_bindings(
    .agh_mode = function(...) {
      found <- search(...)
      found$unit_converged[1L] <- FALSE
      found$converged <- FALSE
      found
    }, .package = "latents")
  expect_warning(fit <- review_fit(data, n_starts = 1, vcov_type = "none"),
                 class = "latents_unconverged")
  expect_false(fit$converged)
  expect_gt(fit$modes_unconverged, 0L)
  expect_false(get_results(fit, "fit")$converged)
})

# ---------------------------------------------------------------------------
# 2. The objective is the adaptive likelihood

# 1000 persons with two Bernoulli observations: 342 pairs of zeros, 316
# mixed and 342 pairs of ones.
review_pairs <- function() {
  data.frame(id = rep(seq_len(1000L), each = 2L),
             y = c(rep(c(0, 0), 342L), rep(c(0, 1), 316L), rep(c(1, 1), 342L)))
}

# The adaptive log likelihood of a one-class random-intercept fit as a
# function of the log standard deviation, the coefficients held.
review_adaptive <- function(fit, points = fit$spec$integration_points) {
  spec <- fit$spec
  spec$rule <- latents:::.agh_rule(points, 1L)
  function(log_sd) {
    params <- fit$params
    params$random_factor <- list(matrix(exp(log_sd), 1L, 1L))
    latents:::.gi_evaluate(spec, params, latents:::.gi_locate(spec, params))$log_likelihood
  }
}

test_that("the fit stops at a maximum of the adaptive likelihood, and says when the rule is coarse", {
  expect_warning(
    fit <- review_fit(review_pairs(), y ~ 1, "binomial", integration_points = 3,
                      n_starts = 1, vcov_type = "none"),
    class = "latents_quadrature_inaccurate")
  adaptive <- review_adaptive(fit)
  at <- log(fit$params$random_factor[[1L]][1L, 1L])
  slope <- (adaptive(at + 1e-5) - adaptive(at - 1e-5)) / 2e-5
  # Before: the search stopped at 1.992 with a slope of -31.6. A converged
  # start is within a gain of 1e-4 of the maximum, a slope well below one.
  expect_lt(abs(slope), 0.5)
  peak <- stats::optimize(function(v) -adaptive(v), c(log(0.5), log(4)), tol = 1e-10)
  expect_equal(exp(at), exp(peak$minimum), tolerance = 1e-3)
  expect_lt(-peak$objective - fit$log_likelihood, 1e-4)
  expect_true(fit$converged)
  expect_gt(abs(get_results(fit, "fit")$quadrature_change), 1)
})

test_that("the default rule reproduces direct integration", {
  fit <- review_fit(review_pairs(), y ~ 1, "binomial", n_starts = 1)
  # The maximum of the likelihood by direct integration of the three
  # response patterns (the intercept is zero by symmetry).
  direct <- function(log_sd) {
    pattern <- function(successes) {
      log(stats::integrate(function(u) {
        p <- stats::plogis(exp(log_sd) * u)
        p^successes * (1 - p)^(2 - successes) * stats::dnorm(u)
      }, -Inf, Inf, rel.tol = 1e-12)$value)
    }
    342 * pattern(0) + 316 * pattern(1) + 342 * pattern(2)
  }
  peak <- stats::optimize(function(v) -direct(v), c(log(0.5), log(4)), tol = 1e-10)
  expect_equal(fit$params$random_factor[[1L]][1L, 1L], exp(peak$minimum), tolerance = 1e-4)
  # Fifteen adaptive points on two observations per person: within 1e-3 of
  # the directly integrated log likelihood, as `quadrature_change` says.
  expect_equal(fit$log_likelihood, -peak$objective, tolerance = 1e-6)
  expect_lt(abs(get_results(fit, "fit")$quadrature_change), 1e-2)
  expect_lt(abs(fit$params$beta[1L, 1L]), 1e-4)
  # The standard error of the log standard deviation from the curvature of
  # the directly integrated likelihood.
  h <- 1e-3
  curvature <- -(direct(peak$minimum + h) - 2 * direct(peak$minimum) +
                   direct(peak$minimum - h)) / h^2
  name <- "random.log_cholesky.class_1.(Intercept):(Intercept)"
  expect_equal(vcov(fit)[name, name], 1 / curvature, tolerance = 1e-3)
})

test_that("the information is the curvature of the adaptive likelihood", {
  # Seven points: coarse enough that holding the nodes fixed changes the
  # curvature in the standard deviation.
  fit <- review_expected(review_fit(review_pairs(), y ~ 1, "binomial",
                                     integration_points = 7, n_starts = 1))
  adaptive <- review_adaptive(fit)
  at <- log(fit$params$random_factor[[1L]][1L, 1L])
  h <- 1e-3
  curvature <- -(adaptive(at + h) - 2 * adaptive(at) + adaptive(at - h)) / h^2
  name <- "random.log_cholesky.class_1.(Intercept):(Intercept)"
  expect_equal(fit$inference$information[name, name], curvature, tolerance = 0.02)
})

# ---------------------------------------------------------------------------
# 3. Densities and scores at extreme, finite predictors

test_that("count densities are finite and right far from the data", {
  data <- review_counts(20L)
  fit <- review_fit(data, n_starts = 1, vcov_type = "none")
  spec <- fit$spec
  spec$y <- c(1, 0)
  spec$n <- 2L
  eta <- matrix(c(-800, -800), 2L, 1L)
  expect_equal(latents:::.gi_log_density(spec, fit$params, eta)[, 1L], c(-800, 0),
               tolerance = 1e-12)
  derivatives <- latents:::.gi_eta_derivatives(spec, fit$params, matrix(c(800, -800), 2L, 1L))
  expect_true(all(is.finite(unlist(derivatives))))
  # Negative binomial with dispersion 0.5 (size 2): the exact log
  # probabilities by their closed forms in eta.
  spec$family <- "negative_binomial"
  params <- fit$params
  params$sigma2 <- 0.5
  low <- latents:::.gi_log_density(spec, params, eta)[, 1L]
  expect_equal(low[1L], log(2) - 800 - log(2), tolerance = 1e-10)
  expect_equal(low[2L], 0, tolerance = 1e-10)
  high <- latents:::.gi_log_density(spec, params, -eta)[, 1L]
  # P(1) = size (size / (size + mu))^size mu / (size + mu), mu = exp(800).
  expect_equal(high[1L], log(2) + 2 * (log(2) - 800), tolerance = 1e-10)
  expect_equal(high[2L], 2 * (log(2) - 800), tolerance = 1e-10)
  scores <- latents:::.gi_eta_derivatives(spec, params, -eta)
  expect_equal(scores$gradient[, 1L], c(-2, -2), tolerance = 1e-10)
  expect_true(all(is.finite(scores$weight)))
  expect_true(all(is.finite(latents:::.gi_log_dispersion_scores(spec, params, -eta))))
})

test_that("a zero-inflated positive count keeps a density at an inflation logit of 40", {
  set.seed(3)
  data <- data.frame(id = rep(1:40, each = 4L), t = rep(0:3, 40L))
  data$y <- ifelse(stats::runif(160L) < 0.4, 0, stats::rpois(160L, 3))
  fit <- review_expected(mixture_regression(
    y ~ t, data = data, n_classes = 1, family = "zero_inflated_poisson", id = "id",
    class_level = "group", random = "intercept", inflation_covariates = ~ t,
    n_starts = 1, seed = 1, vcov_type = "none"))
  spec <- fit$spec
  params <- fit$params
  params$inflation[] <- 0.5
  params$inflation_slopes[] <- 40 / 3
  eta <- matrix(1, spec$n, 1L)
  density <- latents:::.gi_log_density(spec, params, eta)[, 1L]
  last <- which(data$t == 3 & data$y > 0)[1L]
  expect_equal(density[last], stats::plogis(-40, log.p = TRUE) +
                 stats::dpois(data$y[last], exp(1), log = TRUE), tolerance = 1e-12)
  expect_true(all(is.finite(density)))
})

test_that("the likelihood and its score are finite at a predictor of -800", {
  data <- review_counts(20L)
  fit <- review_fit(data, n_starts = 1, vcov_type = "none")
  params <- fit$params
  params$beta[1L, 1L] <- -800
  nodes <- latents:::.gi_locate(fit$spec, params)
  evaluation <- latents:::.gi_evaluate(fit$spec, params, nodes, scores = TRUE)
  expect_true(is.finite(evaluation$log_likelihood))
  expect_true(all(is.finite(evaluation$scores)))
  # A unit with no density at any node has no node posterior, not NaN.
  empty <- latents:::.agh_marginal(matrix(-Inf, 1L, 3L), matrix(0, 1L, 3L))
  expect_identical(empty$posterior, matrix(0, 1L, 3L))
  expect_identical(latents:::.gi_weigh(c(0, 1), c(NaN, 2)), c(0, 2))
})

# ---------------------------------------------------------------------------
# 4. The floor of a random-effect standard deviation follows the design

test_that("rescaling time leaves the fit unchanged", {
  data <- review_counts(120L, slope_sd = 0.25, intercept_sd = 0)
  data$second <- data$day * 86400
  fit_in <- function(time) {
    review_fit(data, stats::reformulate(time, "y"), n_classes = 2,
               random = stats::reformulate(c("0", time)), n_starts = 4,
               vcov_type = "none")
  }
  days <- fit_in("day")
  seconds <- fit_in("second")
  expect_equal(seconds$log_likelihood, days$log_likelihood, tolerance = 1e-8)
  expect_equal(seconds$evaluation$posterior, days$evaluation$posterior, tolerance = 1e-4)
  expect_equal(seconds$params$beta[2L, ] * 86400, days$params$beta[2L, ], tolerance = 1e-4)
  expect_equal(vapply(seconds$params$random_factor, \(f) f[1L, 1L] * 86400, 0),
               vapply(days$params$random_factor, \(f) f[1L, 1L], 0), tolerance = 1e-3)
  # The bound is 1e-4 on the link scale at a typical row in either unit.
  lower <- function(fit) {
    theta <- coef(fit)
    exp(latents:::.gi_lower(fit$spec, theta)[startsWith(names(theta), "random.")])
  }
  expect_equal(lower(seconds) * 86400, lower(days), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# 5. Degenerate refined starts are set aside

test_that("a refined start with an emptied class is not selected", {
  data <- review_counts(60L)
  maximize <- latents:::.gi_maximize
  calls <- 0L
  testthat::local_mocked_bindings(
    .gi_maximize = function(spec, ...) {
      calls <<- calls + 1L
      refined <- maximize(spec, ...)
      if (calls == 1L) {
        # The first start: a higher likelihood with its second class empty.
        refined$log_likelihood <- refined$log_likelihood + 50
        refined$posterior <- cbind(rep(1, spec$n_groups), 0)
      }
      refined
    }, .package = "latents")
  expect_warning(fit <- review_fit(data, n_classes = 2, n_starts = 8, vcov_type = "none"),
                 class = "latents_degenerate_start")
  starts <- as.data.frame(get_results(fit, "starts"))
  refined <- subset(starts, refined)
  expect_identical(sum(refined$degenerate), 1L)
  expect_false(subset(refined, degenerate)$selected)
  expect_true(all(colSums(fit$evaluation$posterior) > 2))
})

test_that("every refined start degenerate is an error, and the screen reads the floor", {
  data <- review_counts(40L)
  maximize <- latents:::.gi_maximize
  testthat::local_mocked_bindings(
    .gi_maximize = function(spec, ...) {
      refined <- maximize(spec, ...)
      refined$posterior <- cbind(rep(1, spec$n_groups), 0)
      refined
    }, .package = "latents")
  expect_error(review_fit(data, n_classes = 2, n_starts = 4, vcov_type = "none"),
               class = "latents_no_valid_start")
})

test_that("a residual variance on its floor is a degenerate start", {
  set.seed(8)
  data <- data.frame(id = rep(1:40, each = 4L), day = rep(0:3, 40L))
  data$y <- pmax(1 + 0.3 * data$day + rep(stats::rnorm(40L), each = 4L) +
                   stats::rnorm(160L, 0, 0.5), 0)
  fit <- review_fit(data, family = "censored_normal", n_starts = 1, vcov_type = "none")
  refined <- list(params = fit$params, posterior = fit$evaluation$posterior)
  expect_false(latents:::.gi_degenerate(fit$spec, refined))
  refined$params$sigma2[] <- fit$spec$min_variance
  expect_true(latents:::.gi_degenerate(fit$spec, refined))
})

# ---------------------------------------------------------------------------
# 6. A curvature without a Cholesky factor

test_that("a unit whose curvature is not positive definite does not stop the others", {
  matrices <- rbind(c(-1, 0, 0, 1), c(NaN, 2, 2, 1), c(2, 1, 1, 2), c(1, 2, 2, 1))
  factor <- latents:::.agh_batch_cholesky(matrices, 2L)
  expect_identical(attr(factor, "failed"), c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(factor[1L, ], c(1, 0, 0, 1))
  expect_equal(tcrossprod(matrix(factor[3L, ], 2L)), matrix(c(2, 1, 1, 2), 2L),
               tolerance = 1e-12)
  # Unit 1's information is NaN: it is flagged, unit 2 converges.
  derivatives <- function(u) {
    list(value = -(u[, 1L] - 1)^2, gradient = matrix(-2 * (u[, 1L] - 1), ncol = 1L),
         information = matrix(c(NaN, 2), ncol = 1L))
  }
  found <- latents:::.agh_mode(derivatives, matrix(0, 2L, 1L))
  expect_identical(found$unit_converged, c(FALSE, TRUE))
  expect_equal(found$mode[2L, 1L], 2 / 3, tolerance = 1e-8)
  expect_equal(found$factor[1L, 1L], 1)
})

# ---------------------------------------------------------------------------
# 7. Ordinal derivatives at nearly equal thresholds

test_that("nearly coincident thresholds keep the eta score and curvature", {
  spec <- list(family = "ordinal", y = 2L, n = 1L, n_classes = 1L, link = "logit",
               n_categories = 3L)
  params <- list(thresholds = matrix(c(0, 1e-20), 2L, 1L))
  logit <- latents:::.gi_ordinal_eta(spec, params, matrix(2, 1L, 1L))
  # The limit: the logistic density's log derivative at -2.
  expect_equal(logit$gradient[1L, 1L], 2 * stats::plogis(-2) - 1, tolerance = 1e-12)
  expect_equal(logit$weight[1L, 1L], 2 * stats::plogis(-2) * stats::plogis(2),
               tolerance = 1e-12)
  spec$link <- "probit"
  probit <- latents:::.gi_ordinal_eta(spec, params, matrix(2, 1L, 1L))
  expect_equal(probit$gradient[1L, 1L], -2, tolerance = 1e-10)
  expect_equal(probit$weight[1L, 1L], 1, tolerance = 1e-10)
  # Against differences of the log probability, both links, ordinary and
  # short intervals.
  check <- function(link, thresholds, eta) {
    spec$link <- link
    params$thresholds <- matrix(thresholds, 2L, 1L)
    value <- function(e) latents:::.ordinal_log_density(spec, params, matrix(e, 1L, 1L))[1L, 1L]
    h <- 1e-4
    found <- latents:::.gi_ordinal_eta(spec, params, matrix(eta, 1L, 1L))
    expect_equal(found$gradient[1L, 1L], (value(eta + h) - value(eta - h)) / (2 * h),
                 tolerance = 1e-6)
    expect_equal(found$weight[1L, 1L],
                 -(value(eta + h) - 2 * value(eta) + value(eta - h)) / h^2, tolerance = 1e-4)
  }
  check("logit", c(-0.5, 1), 0.3)
  check("logit", c(0, 1e-3), 2)
  check("probit", c(-0.5, 1), 0.3)
  check("probit", c(0, 1e-3), 2)
})

# ---------------------------------------------------------------------------
# 8. Covariance components the design cannot tell apart

test_that("collinear random terms are refused and a singular covariance is a boundary", {
  data <- review_counts(40L, slope_sd = 0.2)
  data$twice <- 2 * data$day
  expect_error(review_fit(data, random = ~ 0 + day + twice, n_starts = 1),
               class = "latents_not_identified")
  fit <- review_fit(data, random = ~ day, n_starts = 1, vcov_type = "none")
  params <- fit$params
  expect_identical(latents:::.gi_singular_covariances(fit$spec, list(
    random_factor = list(matrix(c(1, 0.5, 0, 0.3), 2L)))), character())
  # A second diagonal of 1e-5 against an off-diagonal of 0.5: a correlation
  # of one with both diagonals above their bounds.
  expect_identical(latents:::.gi_singular_covariances(fit$spec, list(
    random_factor = list(matrix(c(1, 0.5, 0, 1e-5), 2L)))), "class_1")
  fit$singular_covariance <- "class_1"
  expect_true(get_results(fit, "fit")$random_boundary)
})

# ---------------------------------------------------------------------------
# 9. Trajectory intervals without a covariance

test_that("trajectories have no interval when the covariance is not available", {
  data <- review_counts(40L)
  fit <- review_fit(data, n_starts = 1)
  finite <- as.data.frame(get_results(fit, "trajectories"))
  expect_true(all(finite$conf_low < finite$conf_high))
  fit$inference$vcov[] <- NA_real_
  missing <- as.data.frame(get_results(fit, "trajectories"))
  expect_true(all(is.na(missing$conf_low)) && all(is.na(missing$conf_high)))
  expect_equal(missing$linear_predictor, finite$linear_predictor)
})

# ---------------------------------------------------------------------------
# 10. Thresholds without class coefficients

test_that("an intercept-only ordinal fit prints and summarizes", {
  set.seed(2)
  data <- data.frame(id = rep(1:60, each = 4L))
  data$y <- findInterval(rep(stats::rnorm(60L), each = 4L) + stats::rlogis(240L),
                         c(-1, 0.5)) + 1L
  fit <- review_expected(mixture_regression(
    y ~ 1, data = data, n_classes = 2, family = "ordinal", id = "id",
    class_level = "group", random = "intercept", thresholds = "varying",
    n_starts = 2, seed = 1))
  expect_output(print(fit), "Threshold")
  expect_s3_class(summary(fit), "summary_latents_growth_mixture")
  coefficients <- as.data.frame(fit)
  expect_identical(nrow(coefficients), 4L)
  expect_true(all(coefficients$parameter == "threshold"))
})

# ---------------------------------------------------------------------------
# 11. predict() and the named plots

test_that("predict() returns every type, and the marginal mean is the closed form", {
  data <- review_counts(60L)
  fit <- review_fit(data, n_classes = 2, n_starts = 4, vcov_type = "none")
  posterior <- predict(fit, type = "posterior")
  expect_equal(posterior, as.data.frame(get_results(fit, "assignments")),
               ignore_attr = TRUE)
  # New persons: the fitted data again gives the fitted posteriors.
  expect_equal(predict(fit, newdata = data, type = "posterior"), posterior,
               tolerance = 1e-8, ignore_attr = TRUE)
  by_class <- predict(fit, type = "class_response")
  expect_identical(names(by_class), c("row", "class", "prior", "fitted"))
  expect_identical(nrow(by_class), 2L * nrow(data))
  # A Poisson mean over a normal random intercept: exp(eta + variance / 2).
  eta <- cbind(1, data$day) %*% fit$params$beta
  variance <- vapply(fit$params$random_factor, \(f) f[1L, 1L]^2, 0)
  expect_equal(by_class$fitted, as.vector(exp(sweep(eta, 2L, variance / 2, "+"))),
               tolerance = 1e-8)
  response <- predict(fit, type = "response")
  shares <- exp(c(0, fit$params$gamma[1L, 2L]))
  shares <- shares / sum(shares)
  expect_equal(response$fitted,
               drop(exp(sweep(eta, 2L, variance / 2, "+")) %*% shares), tolerance = 1e-8)
  effects <- predict(fit, type = "random_effects")
  expect_identical(names(effects), c("id", "class", "posterior", "(Intercept)"))
  expect_identical(nrow(effects), 120L)
  # The modal class's rows are the table of predicted random effects.
  table <- as.data.frame(get_results(fit, "random_effects"))
  modal <- merge(table, effects, by = c("id", "class"))
  expect_equal(modal[["(Intercept).x"]], modal[["(Intercept).y"]], tolerance = 1e-12)
  conditional <- predict(fit, type = "conditional")
  class_conditional <- predict(fit, type = "class_conditional")
  expect_identical(nrow(conditional), nrow(data))
  expect_equal(conditional$fitted,
               as.vector(rowsum(class_conditional$posterior * class_conditional$fitted,
                                class_conditional$row)), tolerance = 1e-10)
  # A person's own mean tracks the person: closer to the data than the
  # marginal mean.
  expect_lt(mean((data$y - conditional$fitted)^2), mean((data$y - response$fitted)^2))
  expect_error(predict(fit, type = "class"), class = "latents_bad_argument")
})

test_that("plot_trajectories() and plot_coefficients() draw the fit", {
  skip_if_not_installed("ggplot2")
  data <- review_counts(60L)
  fit <- review_fit(data, n_classes = 2, n_starts = 4)
  expect_s3_class(plot_trajectories(fit), "ggplot")
  expect_s3_class(plot_coefficients(fit), "ggplot")
  expect_s3_class(plot(fit, what = "coefficients"), "ggplot")
  expect_s3_class(plot(fit), "ggplot")
  # A view this fit does not have is refused by class.
  expect_error(plot_individuals(fit), class = "latents_bad_argument")
})

# ---------------------------------------------------------------------------
# 12. One observation per person

test_that("one count per person with a random intercept is fitted: the Poisson log-normal", {
  set.seed(5)
  data <- data.frame(id = seq_len(400L))
  data$y <- stats::rpois(400L, exp(1 + stats::rnorm(400L, 0, 0.7)))
  fit <- review_fit(data, y ~ 1, n_starts = 1, vcov_type = "none")
  mean_log <- fit$params$beta[1L, 1L]
  sd <- fit$params$random_factor[[1L]][1L, 1L]
  counts <- table(data$y)
  exact <- sum(vapply(names(counts), function(value) {
    counts[[value]] * log(stats::integrate(function(u) {
      stats::dpois(as.numeric(value), exp(mean_log + sd * u)) * stats::dnorm(u)
    }, -Inf, Inf, rel.tol = 1e-12)$value)
  }, 0))
  expect_equal(fit$log_likelihood, exact, tolerance = 1e-8)
  expect_equal(sd, 0.7, tolerance = 0.15)
  # Where one observation does not identify the intercept's variance.
  data$b <- as.integer(data$y > 2)
  expect_error(review_fit(data, b ~ 1, "binomial", n_starts = 1),
               class = "latents_not_identified")
  data$c <- pmax(log1p(data$y), 0.5)
  expect_error(review_fit(data, c ~ 1, "censored_normal", n_starts = 1),
               class = "latents_not_identified")
})

# ---------------------------------------------------------------------------
# 13. The robust sample-size rule counts the coordinates it reports

test_that("a coordinate held on its bound is not counted against the persons", {
  data <- data.frame(id = rep(1:3, each = 6L), x = rep(c(0, 1), 9L),
                     y = c(0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1))
  fit <- review_expected(review_fit(data, y ~ x, "binomial", n_starts = 1,
                                     vcov_type = "none"))
  skip_if(length(fit$boundary) != 1L, "the random intercept is not on its bound")
  # Three persons, two free coefficients, the standard deviation held.
  robust <- review_expected(latents:::.gi_inference(fit, "robust"))
  errors <- sqrt(diag(robust$vcov))
  expect_true(all(is.finite(errors[1:2])))
  expect_true(is.na(errors[[3L]]))
})

# ---------------------------------------------------------------------------
# 14. The response of a zero-inflated trajectory

test_that("a zero-inflated trajectory reports the mean of the outcome", {
  set.seed(3)
  data <- data.frame(id = rep(1:100, each = 4L), t = rep(0:3, 100L))
  data$y <- ifelse(stats::runif(400L) < 0.8, 0, stats::rpois(400L, 10))
  fit <- review_expected(mixture_regression(
    y ~ t, data = data, n_classes = 1, family = "zero_inflated_poisson", id = "id",
    class_level = "group", random = "intercept", n_starts = 1, seed = 1))
  table <- as.data.frame(get_results(fit, "trajectories"))
  expect_true(all(c("response", "count_mean", "marginal_response") %in% names(table)))
  expect_equal(table$count_mean, exp(table$linear_predictor), tolerance = 1e-12)
  expect_equal(table$response, (1 - fit$params$inflation) * table$count_mean,
               tolerance = 1e-12)
  # Intensity near 10, inflation near 0.8: the outcome's mean is near 2.
  expect_equal(mean(table$response), mean(data$y), tolerance = 0.1)
  variance <- fit$params$random_factor[[1L]][1L, 1L]^2
  expect_equal(table$marginal_response, table$response * exp(variance / 2),
               tolerance = 1e-8)
})

# ---------------------------------------------------------------------------
# 15. `random = ~ 0` and presets

test_that("random = ~ 0 is refused by class and presets fit every family", {
  data <- review_counts(40L)
  expect_error(review_fit(data, random = ~ 0, n_starts = 1), class = "latents_bad_argument")
  fit <- review_fit(data, defaults = "mplus", n_starts = 1, vcov_type = "none")
  settings <- as.data.frame(get_results(fit, "defaults"))
  expect_false(subset(settings, argument == "variance")$applied)
  expect_true(subset(settings, argument == "random_covariance")$applied)
  expect_identical(fit$spec$random_covariance, "equal")
  expect_output(print(fit), "Defaults of Mplus")
  data$c <- pmax(log1p(data$y) + stats::rnorm(nrow(data), 0, 0.3), 0.5)
  censored <- review_fit(data, c ~ day, "censored_normal", defaults = "mplus",
                         n_starts = 1, vcov_type = "none")
  applied <- as.data.frame(get_results(censored, "defaults"))
  expect_true(subset(applied, argument == "variance")$applied)
  expect_true("defaults" %in% names(get_results(censored, "all")))
})

test_that("a binary outcome refines half of its starts, the other families a quarter", {
  expect_identical(latents:::.gi_n_refined(list(family = "binomial"), 10L), 5L)
  expect_identical(latents:::.gi_n_refined(list(family = "binomial"), 1L), 1L)
  expect_identical(latents:::.gi_n_refined(list(family = "poisson"), 10L), 3L)
  expect_identical(latents:::.gi_n_refined(list(family = "ordinal"), 1L), 1L)
  fit <- review_fit(review_pairs(), y ~ 1, "binomial", n_starts = 4)
  expect_identical(sum(get_results(fit, "starts")$refined), 2L)
})

# ---------------------------------------------------------------------------
# Start strategy of a censored outcome (recovery: the starts of the model
# without random effects stopped below the highest maximum in 7 of 50
# replicates of a two-class design with a random intercept and slope).

review_censored <- function(n = 150L, seed = 5L) {
  set.seed(seed)
  days <- 0:3
  out <- data.frame(id = rep(seq_len(n), each = length(days)), day = rep(days, n))
  class <- stats::rbinom(n, 1L, 0.4)
  intercept <- stats::rnorm(n, 0, 0.9)
  slope <- stats::rnorm(n, 0, 0.5)
  out$y <- pmax(1 + 2 * class[out$id] + (0.8 - 0.6 * class[out$id]) * out$day +
                  intercept[out$id] + slope[out$id] * out$day +
                  stats::rnorm(nrow(out), 0, 0.7), 0)
  out
}

test_that("a censored outcome refines half of its starts: a maximum without random effects, the Gaussian growth mixture's maxima and perturbations of the best", {
  expect_identical(latents:::.gi_n_refined(list(family = "censored_normal"), 8L), 4L)
  expect_identical(latents:::.gi_n_refined(list(family = "censored_normal"), 1L), 1L)
  fit <- review_expected(review_fit(review_censored(), y ~ day, "censored_normal", n_classes = 2,
                                    random = ~ day, random_covariance = "equal", n_starts = 8,
                                    vcov_type = "none"))
  starts <- as.data.frame(get_results(fit, "starts"))
  refined <- subset(starts, refined)
  expect_identical(nrow(refined), 4L)
  # The best maximum without random effects, then Gaussian end points, then
  # perturbations of the best refinement so far.
  expect_identical(sum(!refined$kind %in% c("gaussian", "perturbed")), 1L)
  expect_gte(sum(refined$kind == "gaussian"), 1L)
  expect_gte(sum(refined$kind == "perturbed"), 1L)
  perturbed <- subset(refined, kind == "perturbed")
  first_stage <- subset(refined, kind != "perturbed" & !degenerate)
  expect_true(all(perturbed$perturbed_from ==
                    first_stage$start[[which.max(first_stage$log_likelihood)]]))
  usable <- subset(refined, !degenerate)
  expect_equal(fit$log_likelihood, max(usable$log_likelihood))
  expect_identical(sum(starts$selected), 1L)
  # One start is the refinement of the model without random effects, as before.
  single <- review_expected(review_fit(review_censored(), y ~ day, "censored_normal",
                                       n_classes = 2, random = ~ day,
                                       random_covariance = "equal", n_starts = 1,
                                       vcov_type = "none"))
  expect_identical(subset(as.data.frame(get_results(single, "starts")), refined)$kind,
                   subset(starts, refined & !kind %in% c("gaussian", "perturbed"))$kind)
  expect_lte(single$log_likelihood, fit$log_likelihood + 1e-6)
})

test_that("the Gaussian growth mixture's maxima are distinct starts on the censored model's scale", {
  fit <- review_expected(review_fit(review_censored(), y ~ day, "censored_normal", n_classes = 2,
                                    random = ~ day, random_covariance = "equal", n_starts = 2,
                                    vcov_type = "none"))
  spec <- fit$spec
  seeds <- latents:::.mixture_run_starts(latents:::.gi_seed_spec(spec), 4L, 200L, 1e-8, "informed")
  gaussian <- latents:::.gi_gaussian_starts(spec, seeds, 200L)
  expect_gte(length(gaussian), 1L)
  expect_true(all(c("beta", "sigma2", "gamma", "random_factor") %in% names(gaussian[[1L]])))
  values <- vapply(gaussian, function(params) {
    latents:::.gi_evaluate(spec, params, latents:::.gi_locate(spec, params))$log_likelihood
  }, numeric(1))
  expect_true(all(is.finite(values)))
  # Each carries the factor of a positive definite covariance.
  expect_true(all(vapply(gaussian, function(params) {
    all(diag(params$random_factor[[1L]]) > 0)
  }, logical(1))))
})
