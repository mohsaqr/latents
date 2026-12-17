# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-positive-indicators.R's models with other R packages. They are
# here because those packages are not in Suggests.

positive_two_class <- function() {
  set.seed(1411)
  n <- 600L
  second <- rbinom(n, 1L, 0.6) == 1L
  data.frame(
    second = second,
    gamma = rgamma(n, shape = ifelse(second, 8, 3), scale = ifelse(second, 2, 1)),
    lognormal = rlnorm(n, meanlog = ifelse(second, 1.5, 0), sdlog = ifelse(second, 0.3, 0.4)),
    weibull = rweibull(n, shape = ifelse(second, 4, 1.5), scale = ifelse(second, 5, 1)),
    beta = rbeta(n, ifelse(second, 0.7 * 25, 0.2 * 15), ifelse(second, 0.3 * 25, 0.8 * 15)))
}

# Largest absolute difference below a stated tolerance.
expect_close <- function(object, expected, tolerance) {
  expect_lt(max(abs(unname(as.vector(object)) - unname(as.vector(expected)))), tolerance)
}

fit_positive <- function(data, name, model, n_profiles) {
  lpa(data, name, n_profiles, positive = name, positive_model = model,
      n_starts = 5, tol = 1e-10, seed = 1)
}

# flexmix's log densities of an intercept-only fit, rows by components, from
# the density function each fitted component carries.
flexmix_log_density <- function(reference, y) {
  design <- matrix(1, length(y), 1L, dimnames = list(NULL, "(Intercept)"))
  vapply(reference@components, function(component) {
    as.vector(component[[1L]]@logLik(design, matrix(y, ncol = 1L)))
  }, numeric(length(y)))
}

test_that("the lognormal density reproduces flexmix's Gaussian mixture on the log scale", {
  skip_if_not_installed("flexmix")
  data <- positive_two_class()
  data$log_value <- log(data$lognormal)
  fit <- fit_positive(data, "lognormal", "lognormal", 2)
  set.seed(3)
  reference <- flexmix::flexmix(log_value ~ 1, data = data, k = 2,
                                cluster = as.integer(data$second) + 1L)
  jacobian <- sum(data$log_value)
  density <- latents:::.latents_positive_density(
    data$lognormal, "lognormal", flexmix::parameters(reference)["sigma", ],
    exp(flexmix::fitted(reference)[1L, ]))
  theirs <- flexmix_log_density(reference, data$log_value)
  # The lognormal density is the Gaussian density of the logarithm over y.
  expect_close(density, theirs - data$log_value, 1e-6)
  at_reference <- sum(log(exp(density) %*% flexmix::prior(reference)))
  expect_close(at_reference,
               sum(log(exp(theirs) %*% flexmix::prior(reference))) - jacobian, 1e-6)
  expect_gte(as.numeric(fit$log_likelihood), as.numeric(flexmix::logLik(reference)) - jacobian)
})

test_that("the gamma density reproduces flexmix's gamma GLM mixture", {
  skip_if_not_installed("flexmix")
  data <- positive_two_class()
  fit <- fit_positive(data, "gamma", "gamma", 2)
  set.seed(3)
  reference <- flexmix::flexmix(gamma ~ 1, data = data, k = 2,
                                cluster = as.integer(data$second) + 1L,
                                model = flexmix::FLXMRglm(family = "Gamma"))
  shape <- flexmix::parameters(reference)["shape", ]
  density <- latents:::.latents_positive_density(data$gamma, "gamma", shape,
                                       flexmix::fitted(reference)[1L, ] / shape)
  theirs <- flexmix_log_density(reference, data$gamma)
  expect_close(density, theirs, 1e-6)
  at_reference <- sum(log(exp(density) %*% flexmix::prior(reference)))
  expect_close(at_reference, sum(log(exp(theirs) %*% flexmix::prior(reference))), 1e-6)
  expect_gte(as.numeric(fit$log_likelihood), as.numeric(flexmix::logLik(reference)))
})

test_that("the gamma mixture equals mixtools::gammamixEM", {
  skip_if_not_installed("mixtools")
  data <- positive_two_class()
  fit <- fit_positive(data, "gamma", "gamma", 2)
  set.seed(3)
  reference <- mixtools::gammamixEM(data$gamma, lambda = c(0.4, 0.6), alpha = c(3, 8),
                                    beta = c(1, 2), k = 2, epsilon = 1e-10,
                                    maxit = 5000, verb = FALSE)
  ours <- as.numeric(fit$log_likelihood)
  expect_gte(ours, reference$loglik - 1e-6)
  expect_lt(abs(ours - reference$loglik), 1e-2)
  expect_lt(max(abs(sort(fit$positive_shape[, 1L]) /
                      sort(reference$gamma.pars["alpha", ]) - 1)), 2e-2)
  expect_lt(max(abs(sort(fit$positive_scale[, 1L]) /
                      sort(reference$gamma.pars["beta", ]) - 1)), 2e-2)
  expect_lt(max(abs(sort(as.vector(fit$profile_probabilities)) /
                      sort(reference$lambda) - 1)), 2e-2)
})
