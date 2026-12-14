# Bayesian latent profile analysis by Gibbs sampling, `lpa(estimator = "bayes")`
# (R/bayes-gibbs-gaussian.R): the full conditionals against a hand
# computation, the posterior against the ML fit, shift equivariance, the
# refusals. The stored Mplus BAYES / Stan posteriors are compared in
# equivalence/test-bayes-gibbs.R.

gaussian_profiles <- function(n = 300, seed = 4202) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
    data.frame(y1 = stats::rnorm(n, c(0, 3)[class], c(1, 0.7)[class]),
               y2 = stats::rnorm(n, c(0, -3)[class], c(0.8, 1.2)[class]),
               y3 = stats::rnorm(n, c(1, 4)[class], c(1, 1)[class]))
  })
}

gaussian_fit <- function(...) suppressMessages(lpa(..., estimator = "bayes"))

gaussian_data <- gaussian_profiles()
gaussian_shared <- gaussian_fit(gaussian_data, names(gaussian_data), n_profiles = 2,
                                n_chains = 4, n_iter = 1500, burn_in = 500, seed = 1)

test_that("the Gaussian membership conditional equals the hand computation", {
  y <- rbind(c(0.5, 1), c(2, -1), c(NA, 0.3), c(1.5, NA))
  parts <- latents:::.latents_gibbs_gaussian_data(y)
  sizes <- c(0.7, 0.3)
  means <- rbind(c(0, 1), c(2, -1))
  variances <- rbind(c(1, 0.5), c(2, 1.5))
  result <- latents:::.latents_gibbs_gaussian_membership(parts, sizes, means, variances)
  density <- function(value, class, item) {
    if (is.na(value)) 1 else stats::dnorm(value, means[class, item],
                                          sqrt(variances[class, item]))
  }
  joint <- t(vapply(seq_len(nrow(y)), function(unit) {
    vapply(1:2, function(class) {
      sizes[class] * density(y[unit, 1], class, 1) * density(y[unit, 2], class, 2)
    }, numeric(1))
  }, numeric(2)))
  expect_equal(result$probabilities, joint / rowSums(joint), tolerance = 1e-12)
  expect_equal(result$log_likelihood, sum(log(rowSums(joint))), tolerance = 1e-12)
})

test_that("the mean and variance conditionals equal the hand computation", {
  y <- rbind(c(0.5, 1), c(2, -1), c(NA, 0.3), c(1.5, NA))
  parts <- latents:::.latents_gibbs_gaussian_data(y)
  means <- rbind(c(0, 1), c(2, -1))
  variances <- rbind(c(1, 0.5), c(2, 1.5))
  shape <- latents:::.latents_gibbs_gaussian_conditional(
    parts, membership = c(1L, 2L, 1L, 1L), n_classes = 2L, means, variances,
    mean_prior = list(mean = c(0, 1), variance = c(10, 4)),
    variance_prior = list(shape = c(1, 3), scale = c(2, 0.5)))
  expect_identical(shape$count, c(3L, 1L))
  # Class 1, item 1: units 1 and 4 observed (0.5, 1.5), sigma2 = 1, prior N(0, 10).
  expect_equal(shape$mean_variance[1, 1], 1 / (1 / 10 + 2 / 1), tolerance = 1e-12)
  expect_equal(shape$mean_location[1, 1], (0 / 10 + 2 / 1) / (1 / 10 + 2 / 1),
               tolerance = 1e-12)
  # Class 1, item 2: units 1 and 3 observed (1, 0.3), sigma2 = 0.5, prior N(1, 4).
  expect_equal(shape$mean_location[1, 2],
               (1 / 4 + 1.3 / 0.5) / (1 / 4 + 2 / 0.5), tolerance = 1e-12)
  # Class 2, item 2: unit 2 (-1), sigma2 = 1.5, prior N(1, 4).
  expect_equal(shape$mean_location[2, 2],
               (1 / 4 + -1 / 1.5) / (1 / 4 + 1 / 1.5), tolerance = 1e-12)
  # Variances: IG(a + n / 2, b + sum (y - mu)^2 / 2).
  expect_equal(shape$variance_shape, rbind(c(2, 4), c(1.5, 3.5)), tolerance = 1e-12)
  expect_equal(shape$variance_scale[1, 1], 2 + ((0.5 - 0)^2 + (1.5 - 0)^2) / 2,
               tolerance = 1e-12)
  expect_equal(shape$variance_scale[1, 2], 0.5 + ((1 - 1)^2 + (0.3 - 1)^2) / 2,
               tolerance = 1e-12)
  expect_equal(shape$variance_scale[2, 1], 2 + (2 - 2)^2 / 2, tolerance = 1e-12)
})

test_that("the result holds the posterior of sizes, means and variances", {
  expect_s3_class(gaussian_shared, "latents_bayes")
  parameters <- as.data.frame(gaussian_shared)
  expect_identical(nrow(parameters), 2L + 2L * 3L * 2L)
  expect_setequal(unique(parameters$parameter), c("class_size", "mean", "variance"))
  expect_true(all(is.na(parameters$category)))
  expect_true(all(parameters$rhat < 1.05))
  expect_true(all(subset(parameters, parameter == "variance")$lower > 0))
  posteriors <- as.data.frame(gaussian_shared, what = "posteriors")
  expect_equal(posteriors$probability_1 + posteriors$probability_2,
               rep(1, nrow(gaussian_data)), tolerance = 1e-12)
  expect_output(print(gaussian_shared), "latent profile analysis")
})

test_that("under weak priors the posterior means are close to the ML estimates", {
  # The default variance prior, inverse gamma(1, the indicator's total
  # variance), is not weak for a tight profile: here the profiles lie 3 SD
  # apart, so the total variance of y1 is about six times the 0.49 of its
  # second profile. The weak prior is therefore given: inverse gamma(0.01, 0.01).
  weak <- gaussian_fit(gaussian_data, names(gaussian_data), n_profiles = 2,
                       n_chains = 4, n_iter = 1500, burn_in = 500, seed = 1,
                       variance_prior = c(0.01, 0.01))
  ml <- suppressMessages(lpa(gaussian_data, names(gaussian_data), n_profiles = 2, seed = 1))
  bayes <- as.data.frame(weak)
  bayes_means <- matrix(subset(bayes, parameter == "mean")$mean, 2L)
  bayes_variances <- matrix(subset(bayes, parameter == "variance")$mean, 2L)
  expect_lt(max(abs(bayes_means - unname(as.matrix(ml$means)))), 0.05)
  expect_lt(max(abs(bayes_variances / unname(as.matrix(ml$variances)) - 1)), 0.10)
  default_means <- matrix(subset(as.data.frame(gaussian_shared), parameter == "mean")$mean, 2L)
  expect_lt(max(abs(default_means - unname(as.matrix(ml$means)))), 0.05)
})

test_that("the default variance prior moves a variance by what the conjugate formula says", {
  # With a profile of n units known, the variance's posterior is inverse
  # gamma(1 + n / 2, s2 + sum (y - mu)^2 / 2), s2 the indicator's variance.
  # Averaged over the mean, its expectation is (1 + 1 / n) v + 2 s2 / n, v the
  # ML variance: the prior adds 2 s2 / n. The profiles are 3 SD apart on three
  # indicators, so membership is all but known.
  ml <- suppressMessages(lpa(gaussian_data, names(gaussian_data), n_profiles = 2, seed = 1))
  ml_variances <- unname(as.matrix(ml$variances))
  units <- nrow(gaussian_data) * as.vector(colMeans(as.matrix(ml$profile_probabilities)))
  total <- vapply(gaussian_data, stats::var, numeric(1))
  expected <- (1 + 1 / units) * ml_variances + 2 * outer(1 / units, total)
  bayes_variances <- matrix(
    subset(as.data.frame(gaussian_shared), parameter == "variance")$mean, 2L)
  expect_lt(max(abs(bayes_variances / expected - 1)), 0.03)
})

test_that("adding a constant to an indicator shifts its means and nothing else", {
  shifted <- transform(gaussian_data, y2 = y2 + 50)
  settings <- list(n_profiles = 2, n_chains = 2, n_iter = 400, burn_in = 200, seed = 7)
  original <- as.data.frame(do.call(gaussian_fit, c(list(gaussian_data, names(gaussian_data)),
                                                    settings)))
  moved <- as.data.frame(do.call(gaussian_fit, c(list(shifted, names(shifted)), settings)))
  shift <- ifelse(original$parameter == "mean" & original$indicator %in% "y2", 50, 0)
  expect_equal(moved$mean, original$mean + shift, tolerance = 1e-6)
  expect_equal(moved$sd, original$sd, tolerance = 1e-6)
})

test_that("the same seed gives the same posterior", {
  again <- gaussian_fit(gaussian_data, names(gaussian_data), n_profiles = 2,
                        n_chains = 4, n_iter = 1500, burn_in = 500, seed = 1)
  expect_identical(as.data.frame(again), as.data.frame(gaussian_shared))
})

test_that("the Gaussian sampler refuses what it cannot do, by class", {
  vars <- names(gaussian_data)
  lettered <- transform(gaussian_data, y3 = letters[1 + (y3 > 2)])
  expect_error(lpa(lettered, vars, 2, estimator = "bayes"), class = "latents_bad_argument")
  expect_error(lpa(gaussian_data, vars, 2, estimator = "bayes", model = "EEI"),
               class = "latents_bad_argument")
  expect_error(lpa(gaussian_data, vars, 2, estimator = "bayes", mean_prior = c(0, -1)),
               class = "latents_bad_argument")
  expect_error(lpa(gaussian_data, vars, 2, estimator = "bayes", variance_prior = c(0, 1)),
               class = "latents_bad_argument")
  expect_error(lpa(gaussian_data, vars, 2, estimator = "bayes", variance_prior = 1),
               class = "latents_bad_argument")
  expect_error(lpa(gaussian_data, vars, 2, estimator = "sampler"),
               class = "latents_bad_argument")
})

test_that("the maximum likelihood fit of lpa() is what it was without `estimator`", {
  plain <- suppressMessages(lpa(gaussian_data, names(gaussian_data), n_profiles = 2, seed = 1))
  named <- suppressMessages(lpa(gaussian_data, names(gaussian_data), n_profiles = 2, seed = 1,
                                estimator = "ml"))
  named$call <- plain$call
  expect_identical(named, plain)
})
