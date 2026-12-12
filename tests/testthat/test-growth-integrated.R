# Growth mixtures of non-Gaussian outcomes with numerically integrated random
# effects (R/growth-integrated.R) and the multidimensional adaptive
# Gauss-Hermite rule (R/quadrature-multi.R).

skip_on_cran()

# Two classes of persons, a random intercept (and slope), four occasions.
integrated_data <- function(family = "binomial", n = 150L, seed = 3L, slope = FALSE,
                            n_classes = 2L) {
  set.seed(seed)
  times <- 0:3
  class <- sample(seq_len(n_classes), n, TRUE)
  x <- stats::rnorm(n)
  intercept <- stats::rnorm(n, 0, 0.8)
  random_slope <- if (slope) stats::rnorm(n, 0, 0.3) else rep(0, n)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n),
                    x = rep(x, each = length(times)))
  level <- c(-1, 1, 0)[class]
  trend <- c(0.6, -0.4, 0)[class]
  eta <- level[out$id] + trend[out$id] * out$time + 0.3 * out$x +
    intercept[out$id] + random_slope[out$id] * out$time
  out$y <- switch(family,
    binomial = stats::rbinom(nrow(out), 1L, stats::plogis(eta)),
    poisson = stats::rpois(nrow(out), exp(eta)),
    ordinal = findInterval(eta + stats::rlogis(nrow(out)), c(-1, 0.5, 2)),
    censored_normal = pmax(eta + stats::rnorm(nrow(out), 0, 0.7), -0.5))
  out
}

integrated_fit <- function(data, family = "binomial", ...) {
  mixture_regression(y ~ time + x, data = data, n_classes = 2, family = family,
                     id = "id", class_level = "group", common = ~ x,
                     random = "intercept", n_starts = 2, seed = 1, ...)
}

test_that("Gauss-Hermite rules integrate polynomials of degree 2n - 1 exactly", {
  double_factorial <- function(k) if (k <= 0) 1 else prod(seq(k, 1, by = -2))
  rule <- latents:::.agh_hermite(6L)
  expect_equal(sum(rule$weights), 1, tolerance = 1e-14)
  moments <- vapply(0:11, function(degree) sum(rule$weights * rule$nodes^degree), 0)
  exact <- vapply(0:11, function(degree) {
    if (degree %% 2 == 1) 0 else double_factorial(degree - 1)
  }, 0)
  expect_equal(moments, exact, tolerance = 1e-10)
  # Degree 12 = 2n is no longer exact.
  expect_gt(abs(sum(rule$weights * rule$nodes^12) - double_factorial(11)), 1)
  # The product rule in three dimensions: E[t1^4 t2^2 t3^2] = 3.
  product <- latents:::.agh_rule(4L, 3L)
  weights <- exp(product$log_weight + rowSums(stats::dnorm(product$nodes, log = TRUE)))
  expect_equal(sum(weights * product$nodes[, 1]^4 * product$nodes[, 2]^2 *
                     product$nodes[, 3]^2), 3, tolerance = 1e-10)
})

test_that("adaptive quadrature is exact for a normal posterior and converges otherwise", {
  # Two normal observations of u1 + u2 / 2: the posterior is normal, so one
  # adaptive node gives the exact marginal likelihood.
  y <- c(0.3, -1, 2)
  sd <- 0.7
  weights <- c(1, 0.5)
  conditional <- function(u) {
    e <- u[[1]] + 0.5 * u[[2]]
    matrix(stats::dnorm(y, e, sd, log = TRUE) + stats::dnorm(y + 0.1, e, sd, log = TRUE),
           nrow(e))
  }
  derivatives <- function(u) {
    e <- drop(u %*% weights)
    g <- ((y - e) + (y + 0.1 - e)) / sd^2
    list(value = stats::dnorm(y, e, sd, log = TRUE) + stats::dnorm(y + 0.1, e, sd, log = TRUE),
         gradient = cbind(g, g / 2),
         information = matrix(2 / sd^2 * as.vector(tcrossprod(weights)), length(y), 4L,
                              byrow = TRUE))
  }
  covariance <- matrix(1.25, 2, 2) + diag(sd^2, 2)
  exact <- vapply(y, function(v) {
    point <- c(v, v + 0.1)
    -0.5 * (2 * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
              sum(point * solve(covariance, point)))
  }, 0)
  one <- latents:::.agh_integrate(conditional, derivatives, 3L, latents:::.agh_rule(1L, 2L))
  expect_equal(one$log_likelihood, exact, tolerance = 1e-10)
  # A logistic-normal integral: the error falls as the points grow.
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
  errors <- vapply(c(3L, 7L, 15L), function(points) {
    abs(latents:::.agh_integrate(logistic, logistic_derivatives, 1L,
                                 latents:::.agh_rule(points, 1L))$log_likelihood - truth)
  }, 0)
  expect_true(all(diff(errors) < 0))
  expect_lt(errors[3L], 1e-6)
})

test_that("the analytic score matches differences of the integrated likelihood", {
  data <- integrated_data("ordinal", n = 80L, slope = TRUE)
  fit <- mixture_regression(y ~ time + x, data = data, n_classes = 2, family = "ordinal",
                            id = "id", class_level = "group", common = ~ x,
                            random = ~ time, integration_points = 5, n_starts = 1,
                            seed = 1, vcov_type = "none")
  spec <- fit$spec
  theta <- latents:::.gi_pack(spec, fit$params)
  moved <- theta + 0.05
  params <- latents:::.gi_unpack(spec, moved, fit$params)
  nodes <- fit$nodes
  analytic <- colSums(latents:::.gi_evaluate(spec, params, nodes, scores = TRUE)$scores)
  numeric <- vapply(seq_along(moved), function(j) {
    h <- 1e-5 * (1 + abs(moved[[j]]))
    at <- function(step) {
      point <- moved
      point[j] <- point[j] + step
      latents:::.gi_evaluate(spec, latents:::.gi_unpack(spec, point, fit$params),
                             nodes)$log_likelihood
    }
    (at(h) - at(-h)) / (2 * h)
  }, 0)
  expect_equal(unname(analytic), numeric, tolerance = 1e-6)
  expect_equal(latents:::.gi_pack(spec, params), moved, tolerance = 1e-10)
})

test_that("one class is the generalized linear mixed model", {
  data <- integrated_data("binomial", n = 120L)
  fit <- mixture_regression(y ~ time + x, data = data, n_classes = 1, family = "binomial",
                            id = "id", class_level = "group", random = "intercept",
                            n_starts = 1, seed = 1)
  # The marginal likelihood at the estimates by one-dimensional adaptive
  # integration of each person's conditional likelihood.
  beta <- fit$params$beta[, 1]
  sd <- sqrt(latents:::.gi_covariances(fit$params)[[1]][1, 1])
  eta <- drop(cbind(1, data$time, data$x) %*% beta)
  persons <- split(seq_len(nrow(data)), data$id)
  exact <- sum(vapply(persons, function(rows) {
    log(stats::integrate(function(b) {
      vapply(b, function(v) {
        exp(sum(stats::dbinom(data$y[rows], 1, stats::plogis(eta[rows] + v), log = TRUE)))
      }, 0) * stats::dnorm(b, 0, sd)
    }, -Inf, Inf, rel.tol = 1e-12)$value)
  }, 0))
  expect_equal(fit$log_likelihood, exact, tolerance = 1e-8)
  skip_if_not_installed("lme4")
  glmm <- lme4::glmer(y ~ time + x + (1 | id), data = data, family = stats::binomial,
                      nAGQ = 25)
  expect_equal(fit$log_likelihood, as.numeric(stats::logLik(glmm)), tolerance = 1e-5)
  expect_equal(unname(beta), unname(lme4::fixef(glmm)), tolerance = 1e-3)
})

test_that("relabelling the classes leaves the likelihood unchanged", {
  data <- integrated_data("poisson", n = 100L)
  fit <- integrated_fit(data, "poisson", random_covariance = "varying",
                        membership = ~ x, vcov_type = "none")
  spec <- fit$spec
  swapped <- latents:::.gi_permute(spec, fit$params, 2:1)
  value <- function(params) {
    latents:::.gi_evaluate(spec, params, latents:::.gi_locate(spec, params))$log_likelihood
  }
  expect_equal(value(swapped), fit$log_likelihood, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(swapped$beta, fit$params$beta)))
})

test_that("more quadrature points converge on one log likelihood", {
  data <- integrated_data("binomial", n = 100L, slope = TRUE)
  fit <- mixture_regression(y ~ time + x, data = data, n_classes = 2, family = "binomial",
                            id = "id", class_level = "group", common = ~ x,
                            random = ~ time, random_covariance = "equal",
                            n_starts = 1, seed = 1, vcov_type = "none")
  spec <- fit$spec
  values <- vapply(c(3L, 7L, 15L), function(points) {
    spec$rule <- latents:::.agh_rule(points, 2L)
    latents:::.gi_evaluate(spec, fit$params,
                           latents:::.gi_locate(spec, fit$params))$log_likelihood
  }, 0)
  expect_lt(abs(values[3L] - values[2L]), abs(values[2L] - values[1L]) + 1e-12)
  expect_lt(abs(values[3L] - fit$log_likelihood), 1e-3)
  expect_lt(abs(get_results(fit, "fit")$quadrature_change), 1e-3)
})

test_that("tables are tidy data frames with the documented columns", {
  data <- integrated_data("censored_normal", n = 100L)
  fit <- integrated_fit(data, "censored_normal", variance = "occasion",
                        random_covariance = "equal")
  expect_s3_class(fit, "latents_growth_integrated")
  coefficients <- as.data.frame(fit)
  expect_true(all(c("class", "term", "parameter", "estimate", "std_error", "p_value",
                    "conf_low", "conf_high") %in% names(coefficients)))
  expect_true(all(is.finite(coefficients$std_error)))
  occasions <- get_results(fit, "residual_variances")
  expect_identical(nrow(occasions), 4L)
  expect_true(all(occasions$estimate > 0))
  assignments <- get_results(fit, "assignments")
  expect_identical(nrow(assignments), 100L)
  expect_equal(unname(rowSums(as.data.frame(assignments)[c("posterior_class_1",
                                                    "posterior_class_2")])),
               rep(1, 100L), tolerance = 1e-12)
  fit_table <- get_results(fit, "fit")
  expect_identical(fit_table$n_parameters, length(coef(fit)))
  expect_equal(as.numeric(logLik(fit)), fit$log_likelihood)
  expect_identical(nobs(fit), 100L)
  expect_identical(dim(vcov(fit)), rep(length(coef(fit)), 2L))
  expect_s3_class(summary(fit), "summary_latents_growth_mixture")
  expect_output(print(fit), "Growth mixture model of a censored normal outcome")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("requests the integrated growth mixture does not cover are refused by class", {
  data <- integrated_data("binomial", n = 60L)
  data$school <- rep(seq_len(10L), each = 24L)
  data$w <- 1
  expect_error(integrated_fit(data, cluster = "school"), class = "latents_bad_argument")
  expect_error(integrated_fit(data, weights = "w"), class = "latents_unsupported_weights")
  expect_error(integrated_fit(data, random_covariance = "proportional"),
               class = "latents_bad_argument")
  expect_error(integrated_fit(data, residual_correlation = "ar"),
               class = "latents_bad_argument")
  expect_error(integrated_fit(data, integration_points = 0), class = "latents_bad_argument")
  # One node (Laplace) and two are refused: with the nodes held fixed in a round
  # they leave the random-effect scale unsettled.
  expect_error(integrated_fit(data, integration_points = 1), class = "latents_bad_argument")
  expect_error(integrated_fit(data, integration_points = 2), class = "latents_bad_argument")
  expect_error(integrated_fit(data, variance = "occasion"), class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, id = "id",
                                  class_level = "group", integration_points = 5),
               class = "latents_bad_argument")
  data$category <- factor(sample(c("a", "b", "c"), nrow(data), TRUE))
  expect_error(mixture_regression(category ~ time, data = data, n_classes = 2,
                                  family = "nominal", id = "id", class_level = "group",
                                  random = "intercept"),
               class = "latents_bad_argument")
  data$t2 <- data$time^2
  data$t3 <- data$time^3
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, family = "binomial",
                                  id = "id", class_level = "group",
                                  random = ~ time + t2 + t3),
               class = "latents_bad_argument")
})
