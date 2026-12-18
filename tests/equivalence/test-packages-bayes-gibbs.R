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
  skip_without_reference("posterior")
  note <- "Package side: the internal convergence diagnostics (.latents_mcmc_rhat, .latents_mcmc_ess) behind the rhat and ess columns of lca(estimator = \"bayes\"); reference: posterior::rhat_basic() and ess_basic() with split = TRUE, on the same draws."
  chains <- withr::with_seed(8, vapply(c(0, 0.3, 0.6, 0.9), function(rho) {
    as.numeric(stats::arima.sim(list(ar = rho), n = 501)) + rho
  }, numeric(501)))
  # One formula evaluated by two programs on the same draws: rounding only.
  expect_reference(latents:::.latents_mcmc_rhat(chains), posterior::rhat_basic(chains, split = TRUE),
                   reference = "posterior", covers = "lca()", quantity = "split R-hat, four autoregressive chains",
                   tolerance = 1e-10, measure = "relative", note = note)
  # 1e-8, the tolerance of the original test for the effective size.
  expect_reference(latents:::.latents_mcmc_ess(chains), posterior::ess_basic(chains, split = TRUE),
                   reference = "posterior", covers = "lca()",
                   quantity = "effective sample size, four autoregressive chains",
                   tolerance = 1e-8, measure = "relative", note = note)
  mixed <- withr::with_seed(9, matrix(stats::rnorm(4000), 1000))
  expect_reference(latents:::.latents_mcmc_rhat(mixed), posterior::rhat_basic(mixed, split = TRUE),
                   reference = "posterior", covers = "lca()", quantity = "split R-hat, four independent chains",
                   tolerance = 1e-10, measure = "relative", note = note)
  expect_reference(latents:::.latents_mcmc_ess(mixed), posterior::ess_basic(mixed, split = TRUE),
                   reference = "posterior", covers = "lca()",
                   quantity = "effective sample size, four independent chains",
                   tolerance = 1e-8, measure = "relative", note = note)
  # An antithetic chain, where the effective size exceeds the number of draws.
  antithetic <- withr::with_seed(10, vapply(1:2, function(i) {
    as.numeric(stats::arima.sim(list(ar = -0.7), n = 400))
  }, numeric(400)))
  expect_reference(latents:::.latents_mcmc_ess(antithetic), posterior::ess_basic(antithetic, split = TRUE),
                   reference = "posterior", covers = "lca()",
                   quantity = "effective sample size, two antithetic chains",
                   tolerance = 1e-8, measure = "relative", note = note)
})

test_that("the posterior means agree with BayesLCA::blca.gibbs within Monte Carlo error", {
  skip_without_reference("BayesLCA")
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
  # Two Monte Carlo estimates of one posterior mean: both in units of the standard
  # error of their difference, four of which is the original bound.
  combined <- sqrt(ours_error^2 + reference_error[order, ]^2)
  cells <- list(sprintf("class_%d", 1:2), names(gibbs_data))
  note <- "Seeded Monte Carlo: both values are divided by the Monte Carlo standard error of their difference, so the tolerance is four standard errors."
  expect_reference(matrix(ours_probabilities / combined, 2L, dimnames = cells),
                   matrix(reference_probabilities[order, ] / combined, 2L, dimnames = cells),
                   reference = "BayesLCA", covers = c("lca()", "as.data.frame.latents_bayes()"),
                   quantity = "posterior mean response probability, in Monte Carlo standard errors",
                   tolerance = 4, measure = "absolute", note = note)
  sizes <- subset(ours, parameter == "class_size")
  reference_sizes <- reference$samples$classprob[, order]
  size_error <- apply(reference_sizes, 2, function(draws) {
    stats::sd(draws) / sqrt(latents:::.latents_mcmc_ess(matrix(draws, ncol = 1L)))
  })
  combined_sizes <- sqrt((sizes$sd / sqrt(sizes$ess))^2 + size_error^2)
  expect_reference(sizes$mean / combined_sizes, colMeans(reference_sizes) / combined_sizes,
                   reference = "BayesLCA", covers = c("lca()", "as.data.frame.latents_bayes()"),
                   quantity = "posterior mean class size, in Monte Carlo standard errors",
                   tolerance = 4, measure = "absolute", key = sprintf("class_%d", 1:2), note = note)
})
