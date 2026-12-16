# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-bayes-gibbs.R's models with other R packages. They are
# here because those packages are not in Suggests.

gibbs_items <- function(n = 300, seed = 4201) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
    draw <- function(first, second) {
      as.integer(stats::runif(n) < ifelse(class == 1, first, second))
    }
    data.frame(u1 = draw(0.9, 0.1), u2 = draw(0.85, 0.15), u3 = draw(0.9, 0.2),
               u4 = draw(0.8, 0.1), u5 = draw(0.9, 0.15))
  })
}

gibbs_fit <- function(...) suppressMessages(lca(..., estimator = "bayes"))

# One fit shared by the tests that read it.
gibbs_data <- gibbs_items()

gibbs_shared <- gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 2,
                          n_chains = 4, n_iter = 1500, burn_in = 500, seed = 1)

test_that("split R-hat and the effective sample size equal the posterior package's", {
  skip_if_not_installed("posterior")
  chains <- withr::with_seed(8, vapply(c(0, 0.3, 0.6, 0.9), function(rho) {
    as.numeric(stats::arima.sim(list(ar = rho), n = 501)) + rho
  }, numeric(501)))
  expect_equal(latents:::.latents_mcmc_rhat(chains),
               posterior::rhat_basic(chains, split = TRUE), tolerance = 1e-10)
  expect_equal(latents:::.latents_mcmc_ess(chains),
               posterior::ess_basic(chains, split = TRUE), tolerance = 1e-8)
  mixed <- withr::with_seed(9, matrix(stats::rnorm(4000), 1000))
  expect_equal(latents:::.latents_mcmc_rhat(mixed),
               posterior::rhat_basic(mixed, split = TRUE), tolerance = 1e-10)
  expect_equal(latents:::.latents_mcmc_ess(mixed),
               posterior::ess_basic(mixed, split = TRUE), tolerance = 1e-8)
  # An antithetic chain, where the effective size exceeds the number of draws.
  antithetic <- withr::with_seed(10, vapply(1:2, function(i) {
    as.numeric(stats::arima.sim(list(ar = -0.7), n = 400))
  }, numeric(400)))
  expect_equal(latents:::.latents_mcmc_ess(antithetic),
               posterior::ess_basic(antithetic, split = TRUE), tolerance = 1e-8)
})

test_that("the posterior means agree with BayesLCA::blca.gibbs within Monte Carlo error", {
  skip_if_not_installed("BayesLCA")
  reference <- withr::with_seed(11, BayesLCA::blca.gibbs(
    as.matrix(gibbs_data), G = 2, alpha = 1, beta = 1, delta = 1, iter = 6000,
    burn.in = 500, relabel = TRUE, verbose = FALSE))
  ours <- as.data.frame(gibbs_shared)
  ours_yes <- subset(ours, parameter == "response_probability" & category == "1")
  ours_probabilities <- matrix(ours_yes$mean, 2L)
  item <- reference$samples$itemprob                    # draws x classes x items
  reference_probabilities <- apply(item, c(2, 3), mean)
  # BayesLCA numbers the classes its own way.
  order <- latents:::.multilpa_match_order(ours_probabilities, reference_probabilities)
  reference_error <- apply(item, c(2, 3), function(draws) {
    stats::sd(draws) / sqrt(latents:::.latents_mcmc_ess(matrix(draws, ncol = 1L)))
  })
  ours_error <- matrix(ours_yes$sd / sqrt(ours_yes$ess), 2L)
  z <- (ours_probabilities - reference_probabilities[order, ]) /
    sqrt(ours_error^2 + reference_error[order, ]^2)
  expect_lt(max(abs(z)), 4)
  sizes <- subset(ours, parameter == "class_size")
  reference_sizes <- reference$samples$classprob[, order]
  size_error <- apply(reference_sizes, 2, function(draws) {
    stats::sd(draws) / sqrt(latents:::.latents_mcmc_ess(matrix(draws, ncol = 1L)))
  })
  z_sizes <- (sizes$mean - colMeans(reference_sizes)) /
    sqrt((sizes$sd / sqrt(sizes$ess))^2 + size_error^2)
  expect_lt(max(abs(z_sizes)), 4)
})
