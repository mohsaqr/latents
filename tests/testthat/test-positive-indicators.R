# Positive (gamma, lognormal, Weibull) and proportion (beta) indicators.
# Design, references and tolerances: equivalence/positive-beta-indicators/README.md.

positive_one_class <- function() {
  set.seed(1410)
  n <- 400L
  data.frame(gamma = rgamma(n, shape = 2.5, scale = 1.8),
             lognormal = rlnorm(n, meanlog = 0.4, sdlog = 0.6),
             weibull = rweibull(n, shape = 1.7, scale = 2.2),
             beta = rbeta(n, 0.3 * 8, 0.7 * 8))
}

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

fit_proportion <- function(data, n_profiles) {
  lpa(data, "beta", n_profiles, proportion = "beta", n_starts = 5, tol = 1e-10, seed = 1)
}

# The reference density of each family in the package's parametrisation.
reference_density <- function(y, model, first, second) {
  switch(model,
         gamma = dgamma(y, shape = first, scale = second, log = TRUE),
         lognormal = dlnorm(y, meanlog = log(second), sdlog = first, log = TRUE),
         weibull = dweibull(y, shape = first, scale = second, log = TRUE),
         beta = dbeta(y, first * second, (1 - first) * second, log = TRUE))
}

# Observed-data log-likelihood of a two-class mixture in unconstrained
# coordinates: logit share of class 1, then (first, second) of each class.
mixture_log_likelihood <- function(theta, y, model) {
  share <- plogis(theta[[1L]])
  natural <- function(pair) {
    c(if (identical(model, "beta")) plogis(pair[[1L]]) else exp(pair[[1L]]), exp(pair[[2L]]))
  }
  one <- natural(theta[2:3])
  two <- natural(theta[4:5])
  # A line search can step to where exp() overflows or underflows; there the
  # density is undefined and the point is simply not a candidate.
  if (!all(is.finite(c(one, two)) & c(one, two) > 0)) return(-Inf)
  # A Weibull power (y / scale)^shape beyond the double range makes dweibull()
  # return NaN; such a point is far from any maximum and is not a candidate.
  overflows <- function(pair) max(pair[[1L]] * abs(log(y / pair[[2L]]))) > 700
  if (identical(model, "weibull") && (overflows(one) || overflows(two))) return(-Inf)
  sum(log(share * exp(reference_density(y, model, one[[1L]], one[[2L]])) +
            (1 - share) * exp(reference_density(y, model, two[[1L]], two[[2L]]))))
}

# The fitted pair blocks and shares of a one-indicator fit, as that theta.
fitted_theta <- function(fit, model) {
  beta <- identical(model, "beta")
  first <- if (beta) qlogis(fit$proportion_mean[, 1L]) else log(fit$positive_shape[, 1L])
  second <- log(if (beta) fit$proportion_precision[, 1L] else fit$positive_scale[, 1L])
  c(qlogis(fit$profile_probabilities[[1L]]), first[[1L]], second[[1L]],
    first[[2L]], second[[2L]])
}

test_that("log densities equal dgamma, dlnorm, dweibull and dbeta", {
  y <- c(0.03, 0.4, 1, 2.7, 15)
  first <- c(0.7, 2.5, 6)
  second <- c(0.2, 1.8, 9)
  for (model in c("gamma", "lognormal", "weibull")) { # one family per pass
    expect_equal(.latents_positive_density(y, model, first, second),
                 vapply(seq_along(first), function(k) {
                   reference_density(y, model, first[[k]], second[[k]])
                 }, numeric(length(y))), tolerance = 1e-12, info = model)
  }
  p <- c(0.001, 0.2, 0.5, 0.93, 0.999)
  mu <- c(0.1, 0.5, 0.8)
  phi <- c(0.9, 8, 40)
  expect_equal(.latents_positive_density(p, "beta", mu, phi),
               vapply(seq_along(mu), function(k) {
                 reference_density(p, "beta", mu[[k]], phi[[k]])
               }, numeric(length(p))), tolerance = 1e-12)
})

test_that("analytic scores equal numerical derivatives of the log density", {
  skip_if_not_installed("numDeriv")
  cases <- list(gamma = c(2.5, 1.8, 3.1), lognormal = c(0.6, 1.4, 3.1),
                weibull = c(1.7, 2.2, 3.1), beta = c(0.3, 8, 0.41))
  for (model in names(cases)) { # one family per pass
    case <- cases[[model]]
    beta <- identical(model, "beta")
    analytic <- .latents_positive_density_scores(case[[3L]], model, case[[1L]], case[[2L]])
    numeric <- numDeriv::grad(function(theta) {
      reference_density(case[[3L]], model,
                        if (beta) plogis(theta[[1L]]) else exp(theta[[1L]]), exp(theta[[2L]]))
    }, c(if (beta) qlogis(case[[1L]]) else log(case[[1L]]), log(case[[2L]])))
    expect_equal(c(analytic$first, analytic$second), numeric, tolerance = 1e-6,
                 info = model)
  }
})

test_that("a one-class fit is the maximum-likelihood fit of the family", {
  data <- positive_one_class()
  for (model in c("gamma", "lognormal", "weibull", "beta")) { # one family per pass
    y <- data[[model]]
    beta <- identical(model, "beta")
    fit <- if (beta) fit_proportion(data, 1) else fit_positive(data, model, model, 1)
    ours <- if (beta) c(fit$proportion_mean, fit$proportion_precision) else
      c(fit$positive_shape, fit$positive_scale)
    direct <- optim(c(if (beta) 0 else 0, 0), function(theta) {
      -sum(reference_density(y, model, if (beta) plogis(theta[[1L]]) else exp(theta[[1L]]),
                             exp(theta[[2L]])))
    }, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    expect_identical(direct$convergence, 0L, info = model)
    expect_close(as.numeric(fit$log_likelihood), -direct$value, 1e-6)
    expect_gte(as.numeric(fit$log_likelihood), -direct$value - 1e-8)
    reference <- c(if (beta) plogis(direct$par[[1L]]) else exp(direct$par[[1L]]),
                   exp(direct$par[[2L]]))
    expect_lt(max(abs(unname(ours) / reference - 1)), 1e-4)
    expect_equal(fit$n_parameters, 2)
  }
})

test_that("one-class gamma, lognormal and Weibull fits equal MASS::fitdistr", {
  skip_if_not_installed("MASS")
  data <- positive_one_class()
  gamma_fit <- fit_positive(data, "gamma", "gamma", 1)
  reference <- MASS::fitdistr(data$gamma, "gamma", lower = c(1e-8, 1e-8))$estimate
  expect_lt(abs(gamma_fit$positive_shape[[1L]] / reference[["shape"]] - 1), 1e-3)
  expect_lt(abs(gamma_fit$positive_scale[[1L]] * reference[["rate"]] - 1), 1e-3)
  lognormal_fit <- fit_positive(data, "lognormal", "lognormal", 1)
  reference <- MASS::fitdistr(data$lognormal, "lognormal")$estimate
  expect_lt(abs(lognormal_fit$positive_shape[[1L]] / reference[["sdlog"]] - 1), 1e-3)
  expect_lt(abs(log(lognormal_fit$positive_scale[[1L]]) / reference[["meanlog"]] - 1), 1e-3)
  weibull_fit <- fit_positive(data, "weibull", "weibull", 1)
  reference <- MASS::fitdistr(data$weibull, "weibull", lower = c(1e-8, 1e-8))$estimate
  expect_lt(abs(weibull_fit$positive_shape[[1L]] / reference[["shape"]] - 1), 1e-3)
  expect_lt(abs(weibull_fit$positive_scale[[1L]] / reference[["scale"]] - 1), 1e-3)
})

test_that("the score of the observed-data likelihood is zero at a two-class fit", {
  skip_if_not_installed("numDeriv")
  data <- positive_two_class()
  for (model in c("gamma", "lognormal", "weibull", "beta")) { # one family per pass
    fit <- if (identical(model, "beta")) fit_proportion(data, 2) else
      fit_positive(data, model, model, 2)
    theta <- fitted_theta(fit, model)
    expect_close(mixture_log_likelihood(theta, data[[model]], model),
                 as.numeric(fit$log_likelihood), 1e-8)
    gradient <- numDeriv::grad(mixture_log_likelihood, theta, y = data[[model]],
                               model = model)
    expect_lt(max(abs(gradient)), 1e-3)
  }
})

test_that("a lognormal mixture is the Gaussian mixture of the logarithm plus the Jacobian", {
  data <- positive_two_class()
  data$log_value <- log(data$lognormal)
  lognormal <- fit_positive(data, "lognormal", "lognormal", 2)
  gaussian <- lpa(data, "log_value", 2, variance_model = "varying", n_starts = 5,
                  tol = 1e-10, seed = 1)
  expect_close(as.numeric(lognormal$log_likelihood),
               as.numeric(gaussian$log_likelihood) - sum(data$log_value), 1e-5)
  expect_close(sort(log(lognormal$positive_scale[, 1L])), sort(gaussian$means[, 1L]), 1e-4)
  expect_close(sort(lognormal$positive_shape[, 1L]), sort(sqrt(gaussian$variances[, 1L])), 1e-4)
  expect_equal(lognormal$n_parameters, gaussian$n_parameters)
})

# flexmix estimates a Gaussian sigma with a degrees-of-freedom correction and a
# gamma shape from the deviance, so neither is the maximum-likelihood fit and
# equal estimates are not expected. The comparison is of the density: ours,
# evaluated at flexmix's estimates, against flexmix's own component density
# functions at the same estimates, and so the two mixture log-likelihoods at
# those estimates; and our maximum is not below the log-likelihood flexmix
# reports. (The reported `logLik()` is not used for the equality: on these data
# it differs from the likelihood at the stored estimates by 6.7e-6 and 1.6e-5,
# CI run of 2026-12-14.)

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
  density <- .latents_positive_density(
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
  density <- .latents_positive_density(data$gamma, "gamma", shape,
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

test_that("Weibull and beta mixtures are maxima of the directly optimized likelihood", {
  data <- positive_two_class()
  for (model in c("weibull", "beta")) { # one family per pass
    fit <- if (identical(model, "beta")) fit_proportion(data, 2) else
      fit_positive(data, model, model, 2)
    ours <- as.numeric(fit$log_likelihood)
    truth <- if (identical(model, "beta"))
      c(qlogis(0.4), qlogis(0.2), log(15), qlogis(0.7), log(25)) else
        c(qlogis(0.4), log(1.5), log(1), log(4), log(5))
    starts <- list(fitted_theta(fit, model), truth)
    direct <- vapply(starts, function(start) {
      -optim(start, function(theta) -mixture_log_likelihood(theta, data[[model]], model),
             method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))$value
    }, numeric(1))
    expect_gte(ours, max(direct) - 1e-6)
    expect_lt(abs(ours - max(direct)), 1e-5)
  }
})

test_that("two-class fits recover the generating values", {
  data <- positive_two_class()
  truth <- list(gamma = rbind(c(3, 1), c(8, 2)), lognormal = rbind(c(0.4, 1), c(0.3, exp(1.5))),
                weibull = rbind(c(1.5, 1), c(4, 5)), beta = rbind(c(0.2, 15), c(0.7, 25)))
  for (model in names(truth)) { # one family per pass
    beta <- identical(model, "beta")
    fit <- if (beta) fit_proportion(data, 2) else fit_positive(data, model, model, 2)
    table <- get_results(fit, if (beta) "proportion" else "positive")
    estimates <- if (beta) cbind(table$mean, table$precision) else
      cbind(table$shape, table$scale)
    by_size <- order(estimates[, 2L])
    expect_lt(max(abs(estimates[by_size, ] / truth[[model]] - 1)), 0.2)
    expect_lt(max(abs(sort(as.vector(fit$profile_probabilities)) - c(0.4, 0.6))), 0.08)
  }
})

test_that("the tables are tidy, carry standard errors and the implied mean", {
  data <- positive_two_class()
  fit <- lpa(data, c("gamma", "beta"), 2, positive = "gamma", proportion = "beta",
             n_starts = 5, tol = 1e-10, seed = 1)
  positive <- get_results(fit, "positive")
  expect_named(positive, c("profile", "indicator", "family", "shape", "scale", "mean",
                           "shape_standard_error", "scale_standard_error"))
  expect_identical(nrow(positive), 2L)
  expect_equal(positive$mean, positive$shape * positive$scale)
  expect_true(all(is.finite(positive$shape_standard_error) &
                    positive$shape_standard_error > 0))
  proportion <- get_results(fit, "proportion")
  expect_named(proportion, c("profile", "indicator", "mean", "precision",
                             "standard_error", "precision_standard_error"))
  expect_true(all(is.finite(proportion$standard_error) & proportion$standard_error > 0))
  expect_equal(fit$n_parameters, 9)
  expect_identical(NROW(predict(fit, type = "posterior")), nrow(data))
  agreement <- mean((fit$subject_profiles == fit$subject_profiles[[which(data$second)[[1L]]]]) ==
                      data$second)
  expect_gt(agreement, 0.9)
})

test_that("a rescaled positive indicator rescales the scale and nothing else", {
  data <- positive_two_class()
  for (model in c("gamma", "lognormal", "weibull")) { # one family per pass
    fit <- fit_positive(data, model, model, 2)
    scaled <- data
    scaled[[model]] <- 7 * scaled[[model]]
    refit <- fit_positive(scaled, model, model, 2)
    expect_equal(sort(refit$positive_scale[, 1L]), 7 * sort(fit$positive_scale[, 1L]),
                 tolerance = 1e-5, ignore_attr = TRUE)
    expect_equal(sort(refit$positive_shape[, 1L]), sort(fit$positive_shape[, 1L]),
                 tolerance = 1e-5, ignore_attr = TRUE)
    expect_close(as.numeric(refit$log_likelihood),
                 as.numeric(fit$log_likelihood) - nrow(data) * log(7), 1e-6)
  }
})

test_that("missing values contribute nothing under FIML", {
  data <- positive_one_class()
  holed <- data
  holed$gamma[1:20] <- NA
  holed$beta[30:60] <- NA
  fit <- lpa(holed, c("gamma", "beta"), 1, positive = "gamma", proportion = "beta",
             missing = "fiml", n_starts = 1, seed = 1)
  alone_gamma <- fit_positive(data[-(1:20), ], "gamma", "gamma", 1)
  alone_beta <- fit_proportion(data[-(30:60), ], 1)
  expect_close(as.numeric(fit$log_likelihood),
               as.numeric(alone_gamma$log_likelihood) + as.numeric(alone_beta$log_likelihood), 1e-7)
  expect_error(lpa(holed, "gamma", 1, positive = "gamma"), class = "latents_bad_data")
})

test_that("values outside the support and bad arguments are refused by class", {
  data <- positive_one_class()
  zero <- data
  zero$gamma[[3L]] <- 0
  expect_error(lpa(zero, "gamma", 2, positive = "gamma"), class = "latents_bad_data")
  negative <- data
  negative$gamma[[3L]] <- -1
  expect_error(lpa(negative, "gamma", 2, positive = "gamma", positive_model = "weibull"),
               class = "latents_bad_data")
  one <- data
  one$beta[[5L]] <- 1
  expect_error(lpa(one, "beta", 2, proportion = "beta"), class = "latents_bad_data")
  nought <- data
  nought$beta[[5L]] <- 0
  expect_error(lpa(nought, "beta", 2, proportion = "beta"), class = "latents_bad_data")
  expect_error(lpa(data, "gamma", 2, positive = "weibull"), class = "latents_bad_argument")
  expect_error(lpa(data, c("gamma", "beta"), 2, positive = "gamma", count = "gamma"),
               class = "latents_bad_argument")
  expect_error(lpa(data, "gamma", 2, positive = "gamma", proportion = "gamma"),
               class = "latents_bad_argument")
  expect_error(lpa(data, "gamma", 2, positive = 1), class = "latents_bad_argument")
  expect_error(lpa(data, "gamma", 2, positive = "gamma", positive_model = "pareto"),
               class = "latents_bad_argument")
  expect_error(lpa(data, c("gamma", "lognormal"), 2, positive = "gamma", noise = TRUE),
               class = "latents_unsupported_indicator")
  constant <- data
  constant$gamma <- 2
  expect_error(lpa(constant, "gamma", 1, positive = "gamma"), class = "latents_bad_data")
})

test_that("fits without positive or proportion indicators are unchanged", {
  data <- positive_two_class()
  data$log_value <- log(data$lognormal)
  plain <- lpa(data, c("log_value", "gamma"), 2, n_starts = 3, seed = 4)
  explicit <- lpa(data, c("log_value", "gamma"), 2, n_starts = 3, seed = 4,
                  positive = character(), proportion = character())
  expect_identical(plain$log_likelihood, explicit$log_likelihood)
  expect_identical(plain$means, explicit$means)
  expect_identical(plain$variances, explicit$variances)
  expect_null(plain$extra_data)
  expect_null(plain$positive_shape)
})

test_that("print names the positive and proportion indicators and their tables", {
  data <- positive_two_class()
  fit <- lpa(data, c("gamma", "beta"), 2, positive = "gamma", proportion = "beta",
             n_starts = 2, seed = 1)
  expect_output(print(fit), "positive gamma \\(gamma; get_results\\(x, \"positive\"\\)\\)")
  expect_output(print(fit), "proportion beta \\(beta; get_results\\(x, \"proportion\"\\)\\)")
})
