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

# A value per row and component, with names for the comparison.
by_component <- function(values) {
  values <- as.matrix(values)
  matrix(values, nrow(values), dimnames = list(sprintf("row %d", seq_len(nrow(values))),
                                               sprintf("component_%d", seq_len(ncol(values)))))
}

density_note <- "Package side: the internal density (.latents_positive_density) of lpa(positive = ), evaluated at flexmix's estimates; reference: the log density each fitted flexmix component carries."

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
  skip_without_reference("flexmix")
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
  # 1e-6 absolute, the tolerance of the original test: flexmix reports sigma and the
  # fitted mean to its own convergence.
  expect_reference(by_component(density), by_component(theirs - data$log_value), reference = "flexmix",
                   covers = "lpa()", quantity = "lognormal log density at flexmix's estimates",
                   tolerance = 1e-6, measure = "absolute", note = density_note)
  at_reference <- sum(log(exp(density) %*% flexmix::prior(reference)))
  expect_reference(at_reference, sum(log(exp(theirs) %*% flexmix::prior(reference))) - jacobian,
                   reference = "flexmix", covers = "lpa()",
                   quantity = "lognormal mixture log likelihood at flexmix's estimates",
                   tolerance = 1e-6, measure = "absolute", note = density_note)
  expect_gte(as.numeric(fit$log_likelihood), as.numeric(flexmix::logLik(reference)) - jacobian)
})

test_that("the gamma density reproduces flexmix's gamma GLM mixture", {
  skip_without_reference("flexmix")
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
  # 1e-6 absolute, the tolerance of the original test.
  expect_reference(by_component(density), by_component(theirs), reference = "flexmix",
                   covers = "lpa()", quantity = "gamma log density at flexmix's estimates",
                   tolerance = 1e-6, measure = "absolute", note = density_note)
  at_reference <- sum(log(exp(density) %*% flexmix::prior(reference)))
  expect_reference(at_reference, sum(log(exp(theirs) %*% flexmix::prior(reference))),
                   reference = "flexmix", covers = "lpa()",
                   quantity = "gamma mixture log likelihood at flexmix's estimates",
                   tolerance = 1e-6, measure = "absolute", note = density_note)
  expect_gte(as.numeric(fit$log_likelihood), as.numeric(flexmix::logLik(reference)))
})

test_that("the gamma mixture equals mixtools::gammamixEM", {
  skip_without_reference("mixtools")
  data <- positive_two_class()
  fit <- fit_positive(data, "gamma", "gamma", 2)
  set.seed(3)
  reference <- mixtools::gammamixEM(data$gamma, lambda = c(0.4, 0.6), alpha = c(3, 8),
                                    beta = c(1, 2), k = 2, epsilon = 1e-10,
                                    maxit = 5000, verb = FALSE)
  ours <- as.numeric(fit$log_likelihood)
  expect_gte(ours, reference$loglik - 1e-6)
  # 1e-2 on the log likelihood and 2e-2 relative on the estimates, the tolerances of the
  # original test: gammamixEM stops short of the maximum latents reaches (the line above).
  expect_reference(ours, reference$loglik, reference = "mixtools", covers = "lpa()",
                   quantity = "log likelihood, two-profile gamma mixture", tolerance = 1e-2,
                   measure = "absolute")
  sorted <- c("smaller", "larger")
  expect_reference(unname(sort(fit$positive_shape[, 1L])), unname(sort(reference$gamma.pars["alpha", ])),
                   reference = "mixtools", covers = "lpa()", quantity = "gamma shape, sorted",
                   tolerance = 2e-2, measure = "relative", key = sorted)
  expect_reference(unname(sort(fit$positive_scale[, 1L])), unname(sort(reference$gamma.pars["beta", ])),
                   reference = "mixtools", covers = "lpa()", quantity = "gamma scale, sorted",
                   tolerance = 2e-2, measure = "relative", key = sorted)
  expect_reference(sort(as.vector(fit$profile_probabilities)), sort(reference$lambda),
                   reference = "mixtools", covers = "lpa()", quantity = "profile proportion, sorted",
                   tolerance = 2e-2, measure = "relative", key = sorted)
})
