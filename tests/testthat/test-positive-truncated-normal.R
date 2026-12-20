# Zero-truncated normal indicators, positive_model = "truncated_normal".
# Densities are checked against stats::dnorm() and pnorm(), the M-step against
# stats::optim(); the comparisons with VGAM, truncnorm-free independent code
# and Latent GOLD are in tests/equivalence/test-positive-truncated-normal.R.

draw_truncated_normal <- function(n, location, scale) {
  stats::qnorm(stats::runif(n, stats::pnorm(0, location, scale), 1), location, scale)
}

truncated_two_class <- function(seed = 5, n = 600) {
  withr::with_seed(seed, {
    second <- stats::rbinom(n, 1L, 0.45) == 1L
    data.frame(second = second,
               a = ifelse(second, draw_truncated_normal(n, 0.5, 1.2),
                          draw_truncated_normal(n, 4, 1)),
               b = ifelse(second, draw_truncated_normal(n, 2, 0.8),
                          draw_truncated_normal(n, -0.5, 1.5)))
  })
}

truncated_log_density <- function(y, location, scale) {
  stats::dnorm(y, location, scale, log = TRUE) -
    stats::pnorm(0, location, scale, lower.tail = FALSE, log.p = TRUE)
}

test_that("the truncated normal density integrates to one and is dnorm over its mass", {
  y <- c(0.01, 0.4, 1, 3.3, 9)
  ours <- .latents_positive_density(y, "truncated_normal", c(0.5, -1, 3), c(1.2, 2, 0.4))
  expect_equal(ours, cbind(truncated_log_density(y, 0.5, 1.2),
                           truncated_log_density(y, -1, 2),
                           truncated_log_density(y, 3, 0.4)), tolerance = 1e-12)
  mass <- stats::integrate(function(v) {
    exp(.latents_positive_density(v, "truncated_normal", -1, 2)[, 1L])
  }, 0, Inf, rel.tol = 1e-10)$value
  expect_equal(mass, 1, tolerance = 1e-8)
  mean_by_quadrature <- stats::integrate(function(v) {
    v * exp(.latents_positive_density(v, "truncated_normal", -1, 2)[, 1L])
  }, 0, Inf, rel.tol = 1e-10)$value
  expect_equal(.latents_positive_mean("truncated_normal", -1, 2), mean_by_quadrature,
               tolerance = 1e-8)
})

test_that("the truncated normal scores are the numerical derivatives", {
  skip_if_not_installed("numDeriv")
  y <- c(0.2, 1, 3.3)
  scores <- .latents_positive_density_scores(y, "truncated_normal", c(0.5, -1), c(1.2, 2))
  numeric_scores <- function(location, scale) {
    numDeriv::jacobian(function(point) {
      .latents_positive_density(y, "truncated_normal", point[[1L]], exp(point[[2L]]))[, 1L]
    }, c(location, log(scale)))
  }
  expect_equal(cbind(scores$first[, 1L], scores$second[, 1L]), numeric_scores(0.5, 1.2),
               tolerance = 1e-7)
  expect_equal(cbind(scores$first[, 2L], scores$second[, 2L]), numeric_scores(-1, 2),
               tolerance = 1e-7)
})

test_that("the weighted M-step of a truncated normal is the optimum optim() finds", {
  withr::local_seed(8)
  y <- draw_truncated_normal(500, 0.3, 1.4)
  weight <- stats::runif(500)
  solved <- .latents_positive_solve(y, weight, "truncated_normal")
  objective <- function(point) {
    -sum(weight * truncated_log_density(y, point[[1L]], exp(point[[2L]])))
  }
  reference <- stats::optim(c(mean(y), log(stats::sd(y))), objective, method = "BFGS",
                            control = list(reltol = 1e-15))
  expect_equal(solved, c(reference$par[[1L]], exp(reference$par[[2L]])), tolerance = 1e-5)
  expect_lte(objective(c(solved[[1L]], log(solved[[2L]]))), reference$value + 1e-9)
  # From the previous estimate the solve does not lower the objective.
  again <- .latents_positive_solve(y, weight, "truncated_normal", previous = c(2, 0.5))
  expect_equal(again, solved, tolerance = 1e-10)
  # A sample with a coefficient of variation above one has no finite maximum:
  # the location stops eight scales below zero.
  skewed <- stats::rexp(400)^1.3
  held <- .latents_positive_solve(skewed, rep(1, 400), "truncated_normal")
  expect_equal(held[[1L]] / held[[2L]], -8)
})

test_that("a two-class fit recovers the truncated normals and their likelihood", {
  data <- truncated_two_class()
  fit <- lpa(data, c("a", "b"), 2, positive = c("a", "b"),
             positive_model = "truncated_normal", n_starts = 5, tol = 1e-10, seed = 1)
  expect_true(fit$converged)
  table <- as.data.frame(get_results(fit, "positive"))
  expect_identical(names(table)[1:6],
                   c("profile", "indicator", "family", "location", "scale", "mean"))
  expect_true(all(c("location_standard_error", "scale_standard_error") %in% names(table)))
  expect_true(all(table$family == "truncated_normal"))
  # Log likelihood from the table, with dnorm and pnorm.
  share <- fit$profile_probabilities
  class_density <- function(profile) {
    rows <- table[table$profile == profile, ]
    truncated_log_density(data$a, rows$location[rows$indicator == "a"],
                          rows$scale[rows$indicator == "a"]) +
      truncated_log_density(data$b, rows$location[rows$indicator == "b"],
                            rows$scale[rows$indicator == "b"])
  }
  expected <- sum(log(share[[1L]] * exp(class_density(1L)) +
                        share[[2L]] * exp(class_density(2L))))
  expect_equal(as.numeric(logLik(fit)), expected, tolerance = 1e-9)
  # 1 share + 2 indicators x 2 profiles x (location, scale).
  expect_equal(attr(logLik(fit), "df"), 9)
  # Generating values within four standard errors.
  high <- table$profile[table$indicator == "a"][which.max(table$location[table$indicator == "a"])]
  truth <- function(indicator, profile) {
    if (indicator == "a") { if (profile == high) c(4, 1) else c(0.5, 1.2) } else
      if (profile == high) c(-0.5, 1.5) else c(2, 0.8)
  }
  within <- vapply(seq_len(nrow(table)), function(row) {
    target <- truth(table$indicator[[row]], table$profile[[row]])
    abs(table$location[[row]] - target[[1L]]) < 4 * table$location_standard_error[[row]] &&
      abs(table$scale[[row]] - target[[2L]]) < 4 * table$scale_standard_error[[row]]
  }, logical(1))
  expect_true(all(within))
  assigned <- max.col(fit$subject_posteriors, ties.method = "first")
  expect_gt(mean((assigned == high) == !data$second), 0.85)
  # The mean is that of the positive values, above the location.
  expect_true(all(table$mean > table$location))
  drawn <- simulate(fit, seed = 3)
  expect_true(all(drawn$a > 0 & drawn$b > 0))
})

test_that("a location below zero is estimated, and a negative value refused", {
  withr::local_seed(21)
  data <- data.frame(a = draw_truncated_normal(700, -1, 2),
                     b = draw_truncated_normal(700, 3, 1))
  fit <- lpa(data, c("a", "b"), 1, positive = c("a", "b"),
             positive_model = "truncated_normal")
  table <- as.data.frame(get_results(fit, "positive"))
  expect_lt(table$location[table$indicator == "a"], 0)
  expect_lt(abs(table$location[table$indicator == "a"] + 1),
            4 * table$location_standard_error[table$indicator == "a"])
  expect_error(lpa(transform(data, a = a - 1), c("a", "b"), 1, positive = c("a", "b"),
                   positive_model = "truncated_normal"), class = "latents_bad_data")
  expect_error(lpa(data, c("a", "b"), 1, positive = c("a", "b"),
                   positive_model = "half_normal"), class = "latents_bad_argument")
})

test_that("the earlier positive models keep their blocks and their fit", {
  expect_identical(eval(formals(multilpa)$positive_model)[1:3],
                   c("gamma", "lognormal", "weibull"))
  withr::local_seed(4)
  data <- data.frame(g = stats::rgamma(200, 2, 1), h = stats::rgamma(200, 5, 2))
  fit <- lpa(data, c("g", "h"), 1, positive = c("g", "h"))
  expect_null(fit$positive_location)
  expect_identical(dim(fit$positive_shape), c(1L, 2L))
  table <- as.data.frame(get_results(fit, "positive"))
  expect_true(all(c("shape", "scale", "mean", "shape_standard_error") %in% names(table)))
  expect_equal(as.numeric(logLik(fit)),
               sum(stats::dgamma(data$g, shape = table$shape[[1L]], scale = table$scale[[1L]],
                                 log = TRUE)) +
                 sum(stats::dgamma(data$h, shape = table$shape[[2L]],
                                   scale = table$scale[[2L]], log = TRUE)),
               tolerance = 1e-9)
})
