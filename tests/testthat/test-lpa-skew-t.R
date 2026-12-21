# lpa(distribution = "skew_t"): mixtures of multivariate skew-t distributions,
# y = location + (skew |u| + e) / sqrt(w), u standard normal, e normal with the
# scale matrix, w gamma with shape and rate df / 2 (LPA-05, BEY-10).

skew_t_design <- function(n = 300L, seed = 20261220L) {
  set.seed(seed)
  membership <- rep(1:2, each = n / 2L)
  w <- rgamma(n, 3, 3)
  values <- rbind(c(0, 0, 0), c(6, 5, -5))[membership, ] +
    (rbind(c(2, 1, 0), c(-1.5, 0, 2))[membership, ] * abs(rnorm(n)) +
       matrix(rnorm(n * 3L, sd = 0.7), n, 3L)) / sqrt(w)
  data.frame(a = values[, 1L], b = values[, 2L], c = values[, 3L])
}

# The joint density of y, the skewing variable t = |u| / sqrt(w) and the scale
# variable w, from the definition: y | t, w normal(location + skew t, scale / w),
# t | w half normal(0, 1 / w), w gamma(df / 2, df / 2).
skew_t_joint <- function(row, t, w, location, skew, scale, df) {
  inverse <- solve(scale)
  residual <- row - location - skew * t
  (2 * pi)^(-length(row) / 2) * w^(length(row) / 2) / sqrt(det(scale)) *
    exp(-0.5 * w * drop(t(residual) %*% inverse %*% residual)) *
    2 * dnorm(t, 0, 1 / sqrt(w)) * dgamma(w, df / 2, df / 2)
}
# The integral over t and w of `weight(t, w)` times the joint density.
skew_t_integral <- function(row, location, skew, scale, df, weight = function(t, w) 1) {
  inner <- function(w) {
    vapply(w, function(one) {
      integrate(function(t) {
        vapply(t, function(value) {
          weight(value, one) * skew_t_joint(row, value, one, location, skew, scale, df)
        }, numeric(1))
      }, 0, Inf, rel.tol = 1e-10, subdivisions = 500L)$value
    }, numeric(1))
  }
  integrate(inner, 0, Inf, rel.tol = 1e-9, subdivisions = 500L)$value
}

skew_t_internal_design <- function(n_profiles, ...) {
  design <- .lpa_distribution_design(list(...), "skew_t")
  design$n_profiles <- n_profiles
  design$df_fixed <- if (!is.null(design$df_fixed_value)) rep(design$df_fixed_value, n_profiles)
  design$min_variance <- 1e-8
  design
}

test_that("the skew-t log density equals its definition and its limits", {
  y <- as.matrix(skew_t_design())[c(1:4, 151:154), ]
  location <- c(0.2, -0.1, 0.4)
  skew <- c(1.5, -0.7, 0.3)
  scale <- matrix(c(1.2, 0.3, 0.1, 0.3, 0.8, -0.2, 0.1, -0.2, 1.5), 3L)
  ours <- .lpa_st_log_density(.lpa_st_parts(y, location, skew, scale), 4.3, 3L)
  hand <- apply(y, 1L, skew_t_integral, location = location, skew = skew, scale = scale, df = 4.3)
  expect_equal(ours, log(hand), tolerance = 1e-7)
  # No skew: the multivariate t density.
  flat <- .lpa_st_log_density(.lpa_st_parts(y, location, c(0, 0, 0), scale), 4.3, 3L)
  expect_equal(flat, .lpa_t_log_density(y, location, scale, 4.3)$log_density, tolerance = 1e-12)
  # Many degrees of freedom: the skew-normal density.
  wide <- .lpa_st_log_density(.lpa_st_parts(y, location, skew, scale), 1e8, 3L)
  expect_equal(wide, .lpa_sn_log_density(y, location, skew, scale)$log_density, tolerance = 1e-6)
  expect_error(.lpa_st_log_density(.lpa_st_parts(y, location, skew, scale), -1, 3L), "`df`")
})

test_that("the skew-t E step's conditional moments equal their integrals", {
  y <- as.matrix(skew_t_design())[c(1:3, 151:153), ]
  parameters <- list(
    proportions = 1, means = rbind(c(0.5, 0.2, -0.3)), skews = rbind(c(1.5, 0.8, -0.4)),
    scales = list(matrix(c(1.2, 0.3, 0.1, 0.3, 0.8, -0.2, 0.1, -0.2, 1.5), 3L)), df = 5.5)
  e <- .lpa_st_e_step(y, parameters)
  moment <- function(weight) {
    apply(y, 1L, function(row) {
      skew_t_integral(row, parameters$means[1L, ], parameters$skews[1L, ], parameters$scales[[1L]],
                      parameters$df, weight) /
        skew_t_integral(row, parameters$means[1L, ], parameters$skews[1L, ],
                        parameters$scales[[1L]], parameters$df)
    })
  }
  expect_equal(e$weights[, 1L], unname(moment(function(t, w) w)), tolerance = 1e-6)
  expect_equal(e$first[, 1L], unname(moment(function(t, w) w * t)), tolerance = 1e-6)
  expect_equal(e$second[, 1L], unname(moment(function(t, w) w * t^2)), tolerance = 1e-6)
  expect_equal(e$posteriors[, 1L], rep(1, nrow(y)))
})

test_that("the skew-t EM never lowers the likelihood, whatever is estimated", {
  y <- as.matrix(skew_t_design())
  partition <- rep(1:2, each = nrow(y) / 2L)
  settings <- list(list(), list(df = "equal"), list(df = 6), list(covariance_model = "full"),
                   list(variance_model = "equal"))
  invisible(lapply(settings, function(setting) {
    trace <- vapply(1:12, function(steps) {
      design <- do.call(skew_t_internal_design, c(list(2L, max_iter = steps, tol = 1e-300), setting))
      .lpa_t_em(y, partition, design)$log_likelihood
    }, numeric(1))
    expect_true(all(is.finite(trace)))
    expect_true(all(diff(trace) >= -1e-9), info = paste(names(setting), collapse = " "))
  }))
})

test_that("a skew-t fit has its parameter count, its tables and its limits", {
  data <- skew_t_design()
  vars <- c("a", "b", "c")
  fit <- lpa(data, vars, 2, distribution = "skew_t", n_starts = 3, seed = 1)
  expect_s3_class(fit, "latents_lpa_distribution")
  expect_true(fit$converged)
  # proportion, 2 x (3 locations, 3 skews, 3 scales, 1 df)
  expect_identical(fit$n_parameters, 21L)
  expect_identical(lpa(data, vars, 2, distribution = "skew_t", df = "equal", n_starts = 1,
                       seed = 1)$n_parameters, 20L)
  expect_identical(lpa(data, vars, 2, distribution = "skew_t", df = 5, n_starts = 1,
                       seed = 1)$n_parameters, 19L)
  expect_identical(lpa(data, vars, 2, distribution = "skew_t", covariance_model = "full",
                       variance_model = "equal", n_starts = 1, seed = 1)$n_parameters, 21L)
  profiles <- as.data.frame(fit, what = "profiles")
  expect_named(profiles, c("profile", "variable", "mean", "location", "skew", "scale",
                           "variance", "df"))
  expect_identical(nrow(as.data.frame(fit, what = "covariances")), 12L)
  degrees <- as.data.frame(fit, what = "degrees_of_freedom")
  expect_identical(nrow(degrees), 2L)
  expect_true(all(degrees$df >= 2 & degrees$df <= 200))
  expect_equal(rowSums(fit$posteriors), rep(1, nrow(data)), tolerance = 1e-12)
  expect_equal(sum(fit$parameters$proportions), 1, tolerance = 1e-12)
  expect_output(print(fit), "multivariate skew-t profiles")
  expect_output(print(fit), "Degrees of freedom")
  # The implied mean and variance are the moments of the indicator's own
  # (univariate skew-t) density, integrated numerically.
  first <- profiles[profiles$profile == 1L, ]
  expect_gt(first$df[[1L]], 2)
  density <- function(x, power) {
    parts <- .lpa_st_parts(matrix(x), first$location[[1L]], first$skew[[1L]],
                           matrix(first$scale[[1L]]))
    x^power * exp(.lpa_st_log_density(parts, first$df[[1L]], 1L))
  }
  moment <- function(power) {
    integrate(density, -Inf, Inf, power = power, rel.tol = 1e-10, subdivisions = 2000L)$value
  }
  expect_equal(moment(0), 1, tolerance = 1e-6)
  expect_equal(first$mean[[1L]], moment(1), tolerance = 1e-5)
  expect_equal(first$variance[[1L]], moment(2) - moment(1)^2, tolerance = 1e-4)
  # The skew-t model contains the t and the skew-normal models.
  t_fit <- lpa(data, vars, 2, distribution = "t", n_starts = 3, seed = 1)
  normal_skew <- lpa(data, vars, 2, distribution = "skew_normal", n_starts = 3, seed = 1)
  expect_gte(fit$log_likelihood, t_fit$log_likelihood - 1e-6)
  expect_gte(fit$log_likelihood, normal_skew$log_likelihood - 1e-6)
  # Fixed at many degrees of freedom it is the skew-normal fit.
  wide <- lpa(data, vars, 2, distribution = "skew_t", df = 1e8, n_starts = 3, seed = 1)
  expect_equal(wide$log_likelihood, normal_skew$log_likelihood, tolerance = 1e-6)
})

test_that("a skew-t profile without heavy tails ends on the upper bound of its degrees of freedom", {
  # One skewing variable and uniform errors, whose tails are lighter than
  # normal ones: the likelihood rises in the degrees of freedom up to the
  # bound (200), where the profile is all but skew-normal.
  set.seed(31)
  n <- 400L
  half <- abs(rnorm(n))
  data <- data.frame(a = 2 * half + runif(n, -1, 1), b = 1.5 * half + runif(n, -1, 1))
  fit <- lpa(data, c("a", "b"), 1, distribution = "skew_t", seed = 1)
  # The limit: the same fit with the degrees of freedom fixed far out.
  limit <- lpa(data, c("a", "b"), 1, distribution = "skew_t", df = 1e8, seed = 1)
  expect_true(fit$converged)
  expect_identical(fit$parameters$df, 200)
  # The bound keeps the fit a little below its limit, and not above it.
  difference <- as.numeric(logLik(limit)) - as.numeric(logLik(fit))
  expect_gt(difference, 0)
  expect_lt(difference, 2)
  # A fixed value at the bound is the same model with one parameter fewer.
  fixed <- lpa(data, c("a", "b"), 1, distribution = "skew_t", df = 200, seed = 1)
  expect_equal(as.numeric(logLik(fixed)), as.numeric(logLik(fit)), tolerance = 1e-6)
  expect_identical(fit$n_parameters - fixed$n_parameters, 1L)
})

test_that("one skew-t profile is started from both directions of its skew", {
  data <- skew_t_design()
  fit <- lpa(data, c("a", "b", "c"), 1, distribution = "skew_t", seed = 1)
  starts <- as.data.frame(fit, what = "starts")
  expect_identical(nrow(starts), 2L)
  expect_identical(as.numeric(logLik(fit)), max(starts$log_likelihood))
  one <- lpa(data, c("a", "b", "c"), 1, distribution = "skew_t", n_starts = 1, seed = 1)
  expect_identical(nrow(as.data.frame(one, what = "starts")), 1L)
  expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(one)))
  # The first start is the single start, so more starts never lower the fit.
  expect_identical(starts$log_likelihood[[1L]], as.numeric(logLik(one)))
})

test_that("the skew-t fit is invariant to row and column order and equivariant to scale", {
  data <- skew_t_design()
  vars <- c("a", "b", "c")
  fit <- lpa(data, vars, 2, distribution = "skew_t", covariance_model = "full", df = "equal",
             n_starts = 2, seed = 1, tol = 1e-10)
  set.seed(9)
  shuffled <- lpa(data[sample(nrow(data)), ], vars, 2, distribution = "skew_t",
                  covariance_model = "full", df = "equal", n_starts = 2, seed = 1, tol = 1e-10)
  expect_equal(shuffled$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  turned <- lpa(data, rev(vars), 2, distribution = "skew_t", covariance_model = "full",
                df = "equal", n_starts = 2, seed = 1, tol = 1e-10)
  expect_equal(turned$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  scaled <- data
  scaled$a <- 10 + 3 * data$a
  scaled$b <- -2 * data$b
  rescaled <- lpa(scaled, vars, 2, distribution = "skew_t", covariance_model = "full",
                  df = "equal", n_starts = 2, seed = 1, tol = 1e-10)
  expect_equal(rescaled$log_likelihood, fit$log_likelihood - nrow(data) * log(6),
               tolerance = 1e-6)
  expect_equal(rescaled$parameters$df, fit$parameters$df, tolerance = 1e-3)
})

test_that("skew-t requests that cannot be fitted are refused by class", {
  data <- skew_t_design()
  vars <- c("a", "b", "c")
  expect_error(lpa(data, vars, 2, distribution = "skew_t", df = -1),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, distribution = "skew_t", df = "free"),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, distribution = "skew_t", missing = "fiml"),
               class = "latents_unsupported_distribution")
  expect_error(lpa(data, vars, 2, distribution = "skew_t", known_class = "a"),
               class = "latents_unsupported_distribution")
  holed <- data
  holed$a[[3L]] <- NA
  expect_error(lpa(holed, vars, 2, distribution = "skew_t"),
               class = "latents_unsupported_distribution")
})
