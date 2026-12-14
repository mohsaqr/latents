# The Monte Carlo rule for normal random effects (R/quadrature-monte-carlo.R).

test_that("the rule is a seeded, antithetic sample with weights 1 / M", {
  rule <- latents:::.agh_rule_monte_carlo(200L, 4L, seed = 7)
  expect_identical(dim(rule$nodes), c(200L, 4L))
  weights <- exp(rule$log_weight + rowSums(stats::dnorm(rule$nodes, log = TRUE)))
  expect_equal(weights, rep(1 / 200, 200L), tolerance = 1e-12)
  # Antithetic: every odd moment is zero exactly.
  expect_equal(colSums(weights * rule$nodes), rep(0, 4L), tolerance = 1e-14)
  expect_equal(sum(weights * rule$nodes[, 1]^3 * rule$nodes[, 2]^2), 0, tolerance = 1e-12)
  expect_identical(rule, latents:::.agh_rule_monte_carlo(200L, 4L, seed = 7))
  expect_false(identical(rule$nodes, latents:::.agh_rule_monte_carlo(200L, 4L, seed = 8)$nodes))
  # The caller's stream is where it was.
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  latents:::.agh_rule_monte_carlo(10L, 2L, seed = 3)
  expect_identical(stats::runif(1), before)
  expect_error(latents:::.agh_rule_monte_carlo(11L, 2L, seed = 3))
  expect_error(latents:::.agh_rule_monte_carlo(10L, 0L, seed = 3))
  expect_error(latents:::.agh_rule_monte_carlo(10L, 2L, seed = NA_real_))
})

test_that("it is exact for a normal posterior in four dimensions", {
  # Two normal observations of a'u per unit, u in R^4: the marginal is
  # bivariate normal with covariance a'a + sd^2 I, beyond the product rule's
  # three dimensions.
  y <- c(0.3, -1, 2)
  sd <- 0.7
  a <- c(1, 0.5, -0.4, 0.8)
  conditional <- function(u) {
    e <- Reduce(`+`, Map(`*`, u, a))
    matrix(stats::dnorm(y, e, sd, log = TRUE) + stats::dnorm(y + 0.1, e, sd, log = TRUE),
           nrow(e))
  }
  derivatives <- function(u) {
    e <- drop(u %*% a)
    g <- ((y - e) + (y + 0.1 - e)) / sd^2
    list(value = stats::dnorm(y, e, sd, log = TRUE) + stats::dnorm(y + 0.1, e, sd, log = TRUE),
         gradient = outer(g, a),
         information = matrix(2 / sd^2 * as.vector(tcrossprod(a)), length(y), 16L,
                              byrow = TRUE))
  }
  covariance <- matrix(sum(a^2), 2, 2) + diag(sd^2, 2)
  exact <- vapply(y, function(v) {
    point <- c(v, v + 0.1)
    -0.5 * (2 * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
              sum(point * solve(covariance, point)))
  }, 0)
  rule <- latents:::.agh_rule_monte_carlo(20L, 4L, seed = 5)
  found <- latents:::.agh_integrate(conditional, derivatives, 3L, rule)
  expect_equal(found$log_likelihood, exact, tolerance = 1e-9)
})

test_that("it converges to a logistic-normal integral", {
  outcome <- c(1, 1, 0, 1)
  logistic <- function(u) {
    e <- 0.5 + 2 * u[[1]]
    matrix(sum(outcome) * e - length(outcome) * log1p(exp(e)), nrow(e))
  }
  logistic_derivatives <- function(u) {
    e <- 0.5 + 2 * u[, 1]
    p <- stats::plogis(e)
    list(value = sum(outcome) * e - length(outcome) * log1p(exp(e)),
         gradient = matrix(2 * (sum(outcome) - length(outcome) * p), ncol = 1L),
         information = matrix(4 * length(outcome) * p * (1 - p), ncol = 1L))
  }
  truth <- log(stats::integrate(function(u) {
    e <- 0.5 + 2 * u
    exp(sum(outcome) * e - length(outcome) * log1p(exp(e))) * stats::dnorm(u)
  }, -Inf, Inf, rel.tol = 1e-12)$value)
  errors <- vapply(c(100L, 10000L), function(draws) {
    # Mean absolute error over five seeds, so one lucky draw decides nothing.
    mean(vapply(1:5, function(seed) {
      abs(latents:::.agh_integrate(logistic, logistic_derivatives, 1L,
                                   latents:::.agh_rule_monte_carlo(draws, 1L, seed))$log_likelihood -
            truth)
    }, 0))
  }, 0)
  expect_lt(errors[2L], errors[1L])
  # Monte Carlo error at 10000 draws, stated before the run: below 5e-3.
  expect_lt(errors[2L], 5e-3)
  # The Gauss-Hermite rule of 25 points agrees with the integral.
  product <- latents:::.agh_integrate(logistic, logistic_derivatives, 1L,
                                      latents:::.agh_rule(25L, 1L))$log_likelihood
  expect_equal(product, truth, tolerance = 1e-8)
})
