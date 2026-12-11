# Latent GOLD's Bayes constants, `prior = bayes_constants()`
# (R/bayes-constants.R). The comparison with Latent GOLD 6.1, BayesLCA and
# mclust is tests/equivalence/test-bayes-constants.R; here are the formula at
# the fixed point, the invariances and the refusals.

bayes_items <- function(n = 240, seed = 11) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
    draw <- function(first, second) {
      ifelse(stats::runif(n) < ifelse(class == 1, first, second), "yes", "no")
    }
    data.frame(a = draw(0.9, 0.2), b = draw(0.8, 0.3), c = draw(0.999, 0.4),
               d = sample(c("low", "mid", "high"), n, replace = TRUE))
  })
}

bayes_profiles <- function(n = 200, seed = 12) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, replace = TRUE)
    data.frame(y1 = stats::rnorm(n, c(0, 2)[class], c(1, 0.6)[class]),
               y2 = stats::rnorm(n, c(0, 1.5)[class], c(0.8, 1.1)[class]))
  })
}

quiet_fit <- function(expr) suppressMessages(expr)

test_that("bayes_constants() holds three non-negative constants and refuses others", {
  constants <- bayes_constants()
  expect_s3_class(constants, "latents_bayes_constants")
  expect_identical(unclass(constants), list(latent = 1, categorical = 1, variances = 1))
  expect_output(print(constants), "Latent GOLD Bayes constants")
  expect_error(bayes_constants(latent = -1), class = "latents_bad_argument")
  expect_error(bayes_constants(categorical = NA), class = "latents_bad_argument")
  expect_error(bayes_constants(variances = c(1, 2)), class = "latents_bad_argument")
  expect_error(bayes_constants(latent = "1"), class = "latents_bad_argument")
})

test_that("constants of zero reproduce the maximum-likelihood fit", {
  items <- bayes_items()
  ml <- lca(items, names(items), n_classes = 2, n_starts = 3, seed = 1, tol = 1e-12)
  zero <- quiet_fit(lca(items, names(items), n_classes = 2, n_starts = 3, seed = 1,
                        tol = 1e-12, prior = bayes_constants(0, 0, 0)))
  expect_equal(zero$log_likelihood, ml$log_likelihood, tolerance = 1e-10)
  expect_identical(zero$log_prior, 0)
  expect_identical(zero$log_posterior, zero$log_likelihood)
  expect_equal(zero$response_probabilities, ml$response_probabilities, tolerance = 1e-8)
  profiles <- bayes_profiles()
  ml <- lpa(profiles, c("y1", "y2"), 2, n_starts = 3, seed = 1, tol = 1e-12)
  zero <- quiet_fit(lpa(profiles, c("y1", "y2"), 2, n_starts = 3, seed = 1, tol = 1e-12,
                        prior = bayes_constants(0, 0, 0)))
  expect_equal(zero$log_likelihood, ml$log_likelihood, tolerance = 1e-10)
  expect_equal(zero$variances, ml$variances, tolerance = 1e-8)
  expect_equal(zero$means, ml$means, tolerance = 1e-8)
})

test_that("the latent class fit is the posterior mode of the stated priors", {
  items <- bayes_items()
  constants <- bayes_constants(latent = 2, categorical = 3, variances = 0)
  fit <- quiet_fit(lca(items, names(items), n_classes = 2, n_starts = 3, seed = 1,
                       tol = 1e-14, max_iter = 10000, prior = constants))
  posteriors <- fit$subject_posteriors
  k <- 2
  # The class proportions: (n_k + latent / K) / (N + latent).
  expect_equal(as.vector(fit$profile_probabilities),
               unname((colSums(posteriors) + 2 / k) / (nrow(items) + 2)), tolerance = 1e-9)
  # Each response probability: (n_kc + (categorical / K) m_c) / (n_k + categorical / K),
  # with m the observed shares to the power 1.01, renormalised.
  invisible(lapply(names(items), function(item) {
    levels <- fit$categorical_levels[[item]]
    shares <- as.vector(table(factor(items[[item]], levels = levels))) / nrow(items)
    prior <- shares^1.01 / sum(shares^1.01)
    counts <- crossprod(posteriors, outer(items[[item]], levels, "=="))
    expected <- sweep(counts, 2L, 3 / k * prior, "+") / (colSums(posteriors) + 3 / k)
    expect_equal(unname(fit$response_probabilities[[item]]), unname(expected),
                 tolerance = 1e-9)
  }))
  # The log prior, by hand.
  log_prior <- 2 / k * sum(log(fit$profile_probabilities)) +
    sum(vapply(names(items), function(item) {
      levels <- fit$categorical_levels[[item]]
      shares <- as.vector(table(factor(items[[item]], levels = levels))) / nrow(items)
      prior <- shares^1.01 / sum(shares^1.01)
      sum(sweep(log(fit$response_probabilities[[item]]), 2L, 3 / k * prior, "*"))
    }, numeric(1)))
  expect_equal(fit$log_prior, log_prior, tolerance = 1e-10)
  expect_equal(fit$log_posterior, fit$log_likelihood + fit$log_prior, tolerance = 1e-10)
})

test_that("the profile fit adds the variances constant's pseudo-cases", {
  profiles <- bayes_profiles()
  observed <- vapply(profiles, function(column) mean((column - mean(column))^2), numeric(1))
  check <- function(model, constant) {
    fit <- quiet_fit(lpa(profiles, c("y1", "y2"), 2, model = model, n_starts = 3, seed = 1,
                         tol = 1e-14, max_iter = 10000,
                         prior = bayes_constants(0, 0, constant)))
    posteriors <- fit$subject_posteriors
    y <- as.matrix(profiles)
    scatter <- lapply(1:2, function(profile) {
      residuals <- sweep(y, 2L, fit$means[profile, ], "-")
      crossprod(residuals, residuals * posteriors[, profile])
    })
    shared <- model %in% c("EEI", "EEE")
    expected <- if (shared) {
      rep(list((Reduce(`+`, scatter) + constant * diag(observed)) / (nrow(y) + constant)), 2)
    } else lapply(1:2, function(profile) {
      (scatter[[profile]] + constant / 2 * diag(observed)) /
        (sum(posteriors[, profile]) + constant / 2)
    })
    ours <- if (model %in% c("VVV", "EEE")) {
      lapply(1:2, function(profile) unname(fit$covariances[, , profile]))
    } else lapply(1:2, function(profile) diag(unname(fit$variances[profile, ])))
    target <- if (model %in% c("VVV", "EEE")) expected else
      lapply(expected, function(block) diag(diag(block)))
    # The EM stops on the log posterior, so the parameters sit within about
    # 1e-8 of the fixed point.
    expect_equal(ours, lapply(target, unname), tolerance = 1e-6, info = model)
  }
  invisible(lapply(c("VVI", "EEI", "VVV", "EEE"), check, constant = 4))
})

test_that("a larger categorical constant pulls a boundary probability inward", {
  items <- bayes_items()
  boundary <- function(constant) {
    fit <- quiet_fit(lca(items, names(items), n_classes = 2, n_starts = 3, seed = 1,
                         prior = bayes_constants(1, constant, 0)))
    min(fit$response_probabilities$c)
  }
  smallest <- vapply(c(0.5, 2, 8, 32), boundary, numeric(1))
  expect_true(all(diff(smallest) > 0))
})

test_that("the fit reports the log likelihood, the log prior and the log posterior", {
  items <- bayes_items()
  fit <- quiet_fit(lca(items, names(items), n_classes = 2, n_starts = 2, seed = 1,
                       prior = bayes_constants()))
  criteria <- get_results(fit, "information_criteria")
  expect_identical(names(criteria)[1:4],
                   c("log_likelihood", "log_prior", "log_posterior", "n_parameters"))
  expect_equal(criteria$aic, -2 * fit$log_likelihood + 2 * fit$n_parameters)
  starts <- get_results(fit, "starts")
  expect_true(all(c("log_likelihood", "log_posterior") %in% names(starts)))
  expect_equal(max(starts$log_posterior), fit$log_posterior, tolerance = 1e-8)
  expect_output(print(fit), "Bayes constants .*log prior .*log posterior")
  # The EM climbed the log posterior: its history never falls, and it is
  # named for what it traces.
  expect_null(fit$log_likelihood_history)
  expect_equal(tail(fit$log_posterior_history, 1L), fit$log_posterior, tolerance = 1e-8)
  expect_true(all(diff(fit$log_posterior_history) > -1e-8))
  plain <- lca(items, names(items), n_classes = 2, n_starts = 2, seed = 1)
  expect_false(any(c("log_prior", "log_posterior") %in%
                     names(get_results(plain, "information_criteria"))))
  expect_false("log_posterior" %in% names(get_results(plain, "starts")))
})

test_that("bayes_constants() refuses the models its priors are not defined for", {
  items <- bayes_items()
  profiles <- bayes_profiles()
  profiles$school <- rep(1:20, each = 10)
  profiles$w <- 1 + (seq_len(nrow(profiles)) %% 2)
  profiles$z <- stats::rnorm(nrow(profiles))
  prior <- bayes_constants()
  refused <- function(expr) {
    condition <- expect_error(expr, class = "latents_unsupported_prior")
    expect_s3_class(condition, "latents_bad_argument")
  }
  refused(lpa(profiles, c("y1", "y2"), 2, model = "VEI", prior = prior))
  refused(lpa(profiles, c("y1", "y2"), 2, weights = "w", prior = prior))
  refused(lpa(profiles, c("y1", "y2"), 2, profile_covariates = "z", prior = prior))
  refused(lpa(profiles, c("y1", "y2"), 2, local_dependence = "y1:y2", prior = prior))
  refused(lpa(profiles, c("y1", "y2"), 2, noise = TRUE, prior = prior))
  refused(lpa(profiles, c("y1", "y2"), 2, scaling = "grand", prior = prior))
  refused(multilpa(profiles, c("y1", "y2"), id = "school", n_profiles = 2,
                   n_group_classes = 2, prior = prior))
  refused(lca(items, names(items), n_classes = 2, local_dependence = "a:b", prior = prior))
  items$n <- rpois(nrow(items), 2)
  refused(lca(items, c("a", "b", "n"), n_classes = 2, count = "n", prior = prior))
})

test_that("a clustered single-level fit takes the constants as lpa() does", {
  profiles <- bayes_profiles()
  profiles$school <- rep(1:20, each = 10)
  single <- quiet_fit(lpa(profiles, c("y1", "y2"), 2, n_starts = 2, seed = 1, tol = 1e-12,
                          prior = bayes_constants()))
  clustered <- quiet_fit(multilpa(profiles, c("y1", "y2"), id = "school", n_profiles = 2,
                                  n_group_classes = 1, n_starts = 2, seed = 1, tol = 1e-12,
                                  prior = bayes_constants()))
  expect_equal(clustered$log_posterior, single$log_posterior, tolerance = 1e-8)
})
