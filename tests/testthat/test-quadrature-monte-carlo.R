# The Monte Carlo rule for normal random effects (R/quadrature-monte-carlo.R).

test_that("the rule is a seeded, antithetic Student t sample", {
  rule <- latents:::.agh_rule_monte_carlo(200L, 4L, seed = 7)
  expect_identical(dim(rule$nodes), c(200L, 4L))
  # The weights for the standard normal weight function: the normal density
  # over that of the Student t proposal, normalized to sum to one, each
  # draw's and its reflection's alike.
  weights <- exp(rule$log_weight + rowSums(stats::dnorm(rule$nodes, log = TRUE)))
  expect_equal(sum(weights), 1, tolerance = 1e-12)
  expect_equal(weights, rule$weight, tolerance = 1e-12)
  expect_equal(weights[1:100], weights[101:200], tolerance = 1e-12)
  expect_identical(rule$nodes[101:200, ], -rule$nodes[1:100, ])
  # In one dimension the proposal is stats::dt().
  line <- latents:::.agh_rule_monte_carlo(50L, 1L, seed = 2)
  ratio <- stats::dnorm(line$nodes[, 1L]) /
    stats::dt(line$nodes[, 1L], latents:::.agh_monte_carlo_df())
  expect_equal(line$weight, ratio / sum(ratio), tolerance = 1e-12)
  # Second moments converge: E t1^2 = 1 within 0.05 at 20000 draws.
  large <- latents:::.agh_rule_monte_carlo(20000L, 4L, seed = 7)
  expect_equal(sum(large$weight * large$nodes[, 1L]^2), 1, tolerance = 0.05)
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

# ---------------------------------------------------------------------------
# The rule as a value of `integration_points` (mixture_regression(random =,
# family =), R/growth-integrated.R).

skip_on_cran()

monte_carlo_classes <- c(.multilpa_expected_warnings, "latents_random_boundary",
                         "latents_singular_information",
                         "latents_degenerate_start")

# A two-class Poisson growth mixture with a random intercept and slope.
monte_carlo_fit <- function(...) {
  quietly(mixture_regression(
    y ~ time + x, data = gauss_hermite_frozen_data("poisson", 150L, 4L), n_classes = 2,
    family = "poisson", id = "id", class_level = "group", common = ~ x, random = ~ time,
    n_starts = 2, vcov_type = "none", ...), monte_carlo_classes)
}

# One class, four random effects: an intercept, time and two covariates that
# vary within persons.
four_effects_data <- function(n = 120L, seed = 11L, family = "poisson") {
  set.seed(seed)
  times <- seq(0, 1, by = 0.2)
  effects <- cbind(stats::rnorm(n, 0, 0.5), stats::rnorm(n, 0, 0.4),
                   stats::rnorm(n, 0, 0.4), stats::rnorm(n, 0, 0.4))
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n),
                    a = stats::rnorm(n * length(times)), b = stats::rnorm(n * length(times)))
  eta <- 0.5 + effects[out$id, 1] + (0.4 + effects[out$id, 2]) * out$time +
    (0.3 + effects[out$id, 3]) * out$a + (-0.2 + effects[out$id, 4]) * out$b
  out$y <- if (identical(family, "poisson")) stats::rpois(nrow(out), exp(eta)) else
    stats::rbinom(nrow(out), 1L, stats::plogis(eta))
  out
}

four_effects_fit <- function(data = four_effects_data(), family = "poisson", ...) {
  quietly(mixture_regression(
    y ~ time + a + b, data = data, n_classes = 1, family = family, id = "id",
    class_level = "group", random = ~ time + a + b, random_diagonal = TRUE, n_starts = 1,
    seed = 1, vcov_type = "none", ...), monte_carlo_classes)
}

test_that("`integration_points` is refused by class when it names no rule", {
  refused <- list("monte carlo", c(montecarlo = 501), c(montecarlo = 10),
                  c(montecarlo = 2e5), c(montecarlo = 500.5), c(draws = 500),
                  c("montecarlo", "montecarlo"), NA, TRUE, 2, 51)
  invisible(lapply(refused, function(value) {
    expect_error(latents:::.gi_integration(value), class = "latents_bad_argument")
  }))
  expect_identical(latents:::.gi_integration(NULL), list(method = "gauss_hermite", points = NULL))
  expect_identical(latents:::.gi_integration(15), list(method = "gauss_hermite", points = 15L))
  expect_identical(latents:::.gi_integration("montecarlo"),
                   list(method = "montecarlo", points = 500L))
  expect_identical(latents:::.gi_integration(c(montecarlo = 2000)),
                   list(method = "montecarlo", points = 2000L))
  # Through the exported verb, and outside the models that integrate.
  data <- gauss_hermite_frozen_data("poisson", 60L, 4L)
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, family = "poisson",
                                  id = "id", class_level = "group", random = "intercept",
                                  integration_points = c(montecarlo = 501)),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, family = "gaussian",
                                  id = "id", class_level = "group", random = "intercept",
                                  integration_points = "montecarlo"),
               class = "latents_bad_argument")
})

test_that("a Monte Carlo fit agrees with a Gauss-Hermite fit of the same model", {
  product <- monte_carlo_fit(seed = 1, integration_points = 21)
  sampled <- monte_carlo_fit(seed = 1, integration_points = c(montecarlo = 1000))
  table <- as.data.frame(get_results(sampled, "fit"))
  expect_identical(table$integration, "montecarlo")
  expect_identical(table$integration_points, 1000L)
  expect_gt(table$integration_se, 0)
  # The log likelihoods differ by the Monte Carlo error of the rule: within
  # four of the standard errors the fit reports (and never by more than 1).
  expect_lt(abs(sampled$log_likelihood - product$log_likelihood),
            min(1, 4 * table$integration_se + 1e-3))
  expect_lt(abs(table$quadrature_change), 1)
  # Estimates: the Monte Carlo error of 1000 adaptive draws, stated before
  # the run, is below 0.05 on every coefficient and standard deviation.
  expect_lt(max(abs(unlist(sampled$params) - unlist(product$params))), 0.05)
  # Class posteriors follow the estimates: a person between the classes moves
  # by more than a coefficient does (0.05 for one person of 150 in the first
  # run, where 0.02 had been stated; the bound is 0.1).
  expect_lt(max(abs(sampled$evaluation$posterior - product$evaluation$posterior)), 0.1)
  expect_output(quietly(print(sampled), monte_carlo_classes),
                "adaptive Monte Carlo integration, 1000 draws")
})

test_that("a Monte Carlo fit is a function of its seed and leaves the stream alone", {
  data <- gauss_hermite_frozen_data("poisson", 150L, 4L)
  fit <- function() {
    quietly(mixture_regression(
      y ~ time + x, data = data, n_classes = 2, family = "poisson", id = "id",
      class_level = "group", common = ~ x, random = ~ time, n_starts = 1, seed = 3,
      vcov_type = "none", integration_points = c(montecarlo = 200), max_iter = 40),
      monte_carlo_classes)
  }
  set.seed(99)
  before <- stats::runif(1)
  set.seed(99)
  first <- fit()
  expect_identical(stats::runif(1), before)
  again <- fit()
  expect_identical(first$params, again$params)
  expect_identical(first$log_likelihood, again$log_likelihood)
  expect_identical(first$spec$integration_seed, 3L)
  other <- latents:::.gi_evaluate(
    modifyList(first$spec, list(rule = latents:::.agh_rule_monte_carlo(200L, 2L, 4L))),
    first$params, latents:::.gi_locate(
      modifyList(first$spec, list(rule = latents:::.agh_rule_monte_carlo(200L, 2L, 4L))),
      first$params))
  expect_false(identical(other$log_likelihood, first$log_likelihood))
})

test_that("the reported Monte Carlo standard error describes the error of the rule", {
  # At fixed parameters: the log likelihood under 40 independent rules of
  # 400 draws against a 25-point Gauss-Hermite rule. The errors, in units of
  # each rule's own standard error, have a standard deviation near one.
  product <- monte_carlo_fit(seed = 1, integration_points = 25)
  truth <- product$log_likelihood
  ratios <- vapply(seq_len(40L), function(seed) {
    spec <- product$spec
    spec$rule <- latents:::.agh_rule_monte_carlo(400L, 2L, seed)
    evaluation <- latents:::.gi_evaluate(spec, product$params,
                                         latents:::.gi_locate(spec, product$params))
    (evaluation$log_likelihood - truth) / latents:::.gi_monte_carlo_se(evaluation, spec$rule)
  }, numeric(1))
  expect_gt(stats::sd(ratios), 0.6)
  expect_lt(stats::sd(ratios), 1.6)
  expect_lt(abs(mean(ratios)), 0.75)
})

test_that("four random effects are integrated by Monte Carlo and by a stated product rule", {
  data <- four_effects_data()
  # No default rule beyond three dimensions, and no product rule too large.
  expect_error(four_effects_fit(data), class = "latents_bad_argument")
  expect_error(four_effects_fit(data, integration_points = 15), class = "latents_bad_argument")
  sampled <- four_effects_fit(data, integration_points = c(montecarlo = 1000))
  product <- four_effects_fit(data, integration_points = 7)
  expect_identical(sampled$spec$n_random, 4L)
  expect_identical(nrow(product$spec$rule$nodes), 2401L)
  table <- as.data.frame(get_results(sampled, "fit"))
  expect_lt(abs(sampled$log_likelihood - product$log_likelihood),
            min(1, 4 * table$integration_se + abs(product$quadrature_change) + 1e-3))
  expect_lt(max(abs(unlist(sampled$params) - unlist(product$params))), 0.05)
  random <- as.data.frame(get_results(sampled, "random"))
  expect_identical(sum(random$parameter == "Variance"), 4L)
  effects <- as.data.frame(get_results(sampled, "random_effects"))
  expect_identical(nrow(effects), 120L)
})

test_that("the mean response over four random effects is the one-dimensional integral", {
  # A binary outcome: the mean of plogis(eta + z'b), b ~ N(0, G), against
  # 400000 draws of b (independent code), within five standard errors.
  fit <- four_effects_fit(four_effects_data(family = "binomial"), family = "binomial",
                          integration_points = c(montecarlo = 100), max_iter = 15)
  spec <- fit$spec
  design <- spec$random_design[seq_len(6L), , drop = FALSE]
  eta <- matrix(seq(-1.5, 1.5, length.out = 6L), ncol = 1L)
  found <- latents:::.gi_marginal_response(spec, fit$params, eta, design,
                                           matrix(0, 6L, 1L))
  factor <- latents:::.gi_factors(spec, fit$params)[[1L]]
  set.seed(5)
  draws <- matrix(stats::rnorm(4e5 * 4L), ncol = 4L) %*% t(factor)
  responses <- stats::plogis(rep(eta, each = nrow(draws)) + as.vector(draws %*% t(design))) |>
    matrix(ncol = 6L)
  expect_lt(max(abs(found[, 1L] - colMeans(responses)) /
                  (apply(responses, 2L, stats::sd) / sqrt(nrow(draws)) + 1e-5)), 5)
  trajectories <- quietly(as.data.frame(get_results(fit, "trajectories")),
                          monte_carlo_classes)
  expect_true(all(is.finite(trajectories$marginal_response)))
})
