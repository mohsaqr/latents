# The integration engine of R/quadrature.R, against closed forms and
# stats::integrate().

# Nodes placed for a conditional likelihood, and the marginal on them.
quadrature_of <- function(log_conditional, n_units, n_nodes) {
  rule <- .quadrature_rule(n_nodes)
  location <- .quadrature_locate(log_conditional, n_units, rule)
  grid <- .quadrature_grid(location, rule)
  c(.quadrature_marginal(log_conditional(grid$eta), grid),
    list(grid = grid, location = location))
}

test_that("a normal likelihood integrates to its closed form", {
  observed <- c(-2.5, 0, 0.7, 4)
  spread <- 0.6
  log_conditional <- function(eta) stats::dnorm(observed, eta, spread, log = TRUE)
  result <- quadrature_of(log_conditional, length(observed), 61L)
  expect_equal(result$log_likelihood,
               stats::dnorm(observed, 0, sqrt(1 + spread^2), log = TRUE),
               tolerance = 1e-10)
  expect_equal(rowSums(result$posterior), rep(1, length(observed)), tolerance = 1e-12)
  expect_equal(rowSums(result$posterior * result$grid$eta),
               observed / (1 + spread^2), tolerance = 1e-8)
  expect_equal(result$location$scale,
               rep(sqrt(spread^2 / (1 + spread^2)), length(observed)), tolerance = 1e-3)
  expect_true(result$location$converged)
})

test_that("a posterior with two separate modes integrates to its closed form", {
  # An even mixture of two normal likelihoods far apart: the posterior has a
  # mode near each, with next to nothing between them, and the marginal is
  # the same mixture of the two closed forms.
  first <- c(-4, -3, -5)
  second <- c(4, 5, 2.5)
  spread <- 0.3
  # In logs, so that a node far from both modes has a finite value.
  log_conditional <- function(eta) {
    near_first <- stats::dnorm(first, eta, spread, log = TRUE)
    near_second <- stats::dnorm(second, eta, spread, log = TRUE)
    larger <- pmax(near_first, near_second)
    log(0.5) + larger + log(exp(near_first - larger) + exp(near_second - larger))
  }
  closed <- log(0.5 * stats::dnorm(first, 0, sqrt(1 + spread^2)) +
                  0.5 * stats::dnorm(second, 0, sqrt(1 + spread^2)))
  result <- quadrature_of(log_conditional, 3L, 241L)
  expect_equal(result$log_likelihood, closed, tolerance = 1e-9)
  # Both modes carry mass on the nodes of the first unit, whose modes weigh
  # the same.
  eta <- result$grid$eta[1L, ]
  expect_equal(sum(result$posterior[1L, eta < 0]), 0.5, tolerance = 1e-8)
  # The second and third units have a mode of less than a thousandth of the
  # mass, more than seven standard deviations of the large mode away: nodes
  # drawn in around the large mode alone would leave it out at any number of
  # nodes, by 6e-4 and 2e-4 in the log likelihood.
  coarse <- quadrature_of(log_conditional, 3L, 121L)
  expect_equal(coarse$log_likelihood[-1L], closed[-1L], tolerance = 1e-8)
  minor <- result$grid$eta[2L, ] > 0
  expect_equal(sum(result$posterior[2L, minor]),
               1 / (1 + exp(stats::dnorm(-3, 0, sqrt(1 + spread^2), log = TRUE) -
                              stats::dnorm(5, 0, sqrt(1 + spread^2), log = TRUE))),
               tolerance = 1e-8)
})

test_that("steep likelihoods agree with integrate()", {
  # Logistic items with slopes up to 7: plateaus with sharp edges.
  slopes <- c(3, 7, 7)
  cuts <- c(-1.5, 1, -2)
  responses <- rbind(c(1, 1, 1), c(0, 0, 0), c(1, 0, 1), c(0, 1, 0))
  one_unit <- function(eta, response) {
    logit <- outer(eta, slopes) + matrix(cuts, length(eta), 3L, byrow = TRUE)
    rowSums(matrix(response, length(eta), 3L, byrow = TRUE) * logit - log1p(exp(logit)))
  }
  log_conditional <- function(eta) {
    t(vapply(seq_len(nrow(responses)), function(unit) {
      one_unit(eta[unit, ], responses[unit, ])
    }, numeric(ncol(eta))))
  }
  reference <- vapply(seq_len(nrow(responses)), function(unit) {
    log(stats::integrate(function(eta) {
      exp(one_unit(eta, responses[unit, ])) * stats::dnorm(eta)
    }, -12, 12, rel.tol = 1e-12, subdivisions = 4000L)$value)
  }, numeric(1))
  result <- quadrature_of(log_conditional, nrow(responses), 241L)
  expect_equal(result$log_likelihood, reference, tolerance = 1e-9)
  # The error falls as the nodes are doubled.
  errors <- vapply(c(31L, 61L, 121L), function(n_nodes) {
    max(abs(quadrature_of(log_conditional, nrow(responses), n_nodes)$log_likelihood -
              reference))
  }, numeric(1))
  expect_lt(errors[3L], errors[1L])
  expect_lt(errors[3L], 1e-5)
})

test_that("doubling keeps every node and halving returns the rule", {
  rule <- .quadrature_rule(31L)
  doubled <- .quadrature_double(rule)
  expect_length(doubled$nodes, 61L)
  expect_equal(doubled$nodes[seq(1L, 61L, by = 2L)], rule$nodes, tolerance = 1e-14)
  expect_equal(doubled$spacing, rule$spacing / 2, tolerance = 1e-14)
  expect_equal(.quadrature_halve(doubled), rule, tolerance = 1e-14)
})

test_that("the marginal does not depend on where the nodes start", {
  log_conditional <- function(eta) stats::dnorm(c(1, -3), eta, 0.4, log = TRUE)
  rule <- .quadrature_rule(121L)
  placed <- function(start) {
    location <- .quadrature_locate(log_conditional, 2L, rule, start = start)
    grid <- .quadrature_grid(location, rule)
    .quadrature_marginal(log_conditional(grid$eta), grid)$log_likelihood
  }
  expect_equal(placed(list(centre = c(2, 2), scale = c(3, 0.2), widen = c(1, 1))),
               placed(NULL), tolerance = 1e-10)
})

test_that("a peak far narrower than the nodes is found, widened or not", {
  # A unit whose nodes were widened for an earlier, broader posterior has to
  # close in on a narrow one all the same.
  log_conditional <- function(eta) stats::dnorm(0.3, eta, 1e-3, log = TRUE)
  rule <- .quadrature_rule(31L)
  placed <- function(widen) {
    location <- .quadrature_locate(
      log_conditional, 1L, rule, start = list(centre = 0, scale = 1, widen = widen))
    grid <- .quadrature_grid(location, rule)
    c(location, .quadrature_marginal(log_conditional(grid$eta), grid))
  }
  results <- lapply(c(1, 2, 4, 8), placed)
  reference <- stats::dnorm(0.3, 0, sqrt(1 + 1e-6), log = TRUE)
  expect_equal(vapply(results, function(result) result$log_likelihood, numeric(1)),
               rep(reference, 4L), tolerance = 1e-6)
  expect_true(all(vapply(results, function(result) result$converged, logical(1))))
  expect_equal(vapply(results, function(result) result$scale, numeric(1)),
               rep(1e-3, 4L), tolerance = 0.05)
})

test_that("a peak on a faint broad tail settles where the nodes resolve it, and only there", {
  # Posterior: a normal peak of standard deviation `peak` on a flat component
  # of weight `tail`, with the closed form log(peak / sqrt(1 + peak^2) + tail).
  placed <- function(peak, tail) {
    log_conditional <- function(eta) log(exp(-eta^2 / (2 * peak^2)) + tail)
    found <- quadrature_of(log_conditional, 1L, 15L)
    list(converged = found$location$converged,
         error = abs(found$log_likelihood - log(peak / sqrt(1 + peak^2) + tail)))
  }
  # Edge mass just above the widening threshold beside a resolved peak: the
  # placement alternated between widened and closed in, and never settled.
  resolved <- placed(peak = 0.5, tail = 1e-7)
  expect_true(resolved$converged)
  expect_lt(resolved$error, 1e-7)
  # A peak a sixth of the spacing that the tail keeps the nodes from closing
  # in on: all mass on one node. This placement must not call itself settled.
  unresolved <- placed(peak = 0.05, tail = 1e-7)
  expect_false(unresolved$converged)
  expect_gt(unresolved$error, 0.1)
})

test_that("bad rules and vanished densities are refused", {
  expect_error(.quadrature_rule(30L), "odd whole number")
  expect_error(.quadrature_rule(3L), "odd whole number")
  expect_error(.quadrature_rule(31L, reach = -1), "positive number")
  rule <- .quadrature_rule(31L)
  grid <- .quadrature_grid(list(centre = 0, scale = 1), rule)
  expect_error(.quadrature_marginal(matrix(-Inf, 1L, 31L), grid),
               class = "latents_vanished_density")
  expect_error(.quadrature_grid(list(centre = 0, scale = 0), rule), "positive scale")
})
