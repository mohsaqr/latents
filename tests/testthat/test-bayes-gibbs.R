# Bayesian latent class analysis by Gibbs sampling, `lca(estimator = "bayes")`
# (R/bayes-gibbs.R). Here: the two full conditionals against a hand
# computation, the diagnostics against the posterior package, the posterior
# against the ML fit and against BayesLCA::blca.gibbs, the relabelling, the
# refusals. The stored Mplus BAYES / Stan / BayesLCA / JStats posteriors are
# compared in equivalence/test-bayes-gibbs.R (kit equivalence/bayes-gibbs).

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

test_that("the membership conditional equals the hand computation", {
  # Two binary items, two classes. Columns of the design: a = 0, a = 1,
  # b = 0, b = 1.
  codes <- cbind(a = c(1L, 2L, 2L, 1L, NA, 2L), b = c(1L, 1L, 2L, 2L, 2L, NA))
  design <- latents:::.latents_gibbs_design(codes, c(2L, 2L))
  expect_identical(unname(design[1, ]), c(1, 0, 1, 0))
  expect_identical(unname(design[5, ]), c(0, 0, 0, 1))
  sizes <- c(0.6, 0.4)
  probabilities <- rbind(c(0.2, 0.8, 0.3, 0.7), c(0.9, 0.1, 0.6, 0.4))
  result <- latents:::.latents_gibbs_membership(design, sizes, probabilities)
  # Unit 1 (a = 0, b = 0): 0.6 * 0.2 * 0.3 against 0.4 * 0.9 * 0.6.
  joint <- rbind(c(0.6 * 0.2 * 0.3, 0.4 * 0.9 * 0.6),
                 c(0.6 * 0.8 * 0.3, 0.4 * 0.1 * 0.6),
                 c(0.6 * 0.8 * 0.7, 0.4 * 0.1 * 0.4),
                 c(0.6 * 0.2 * 0.7, 0.4 * 0.9 * 0.4),
                 c(0.6 * 0.7, 0.4 * 0.4),         # a missing
                 c(0.6 * 0.8, 0.4 * 0.1))         # b missing
  expect_equal(result$probabilities, joint / rowSums(joint), tolerance = 1e-12)
  expect_equal(result$log_likelihood, sum(log(rowSums(joint))), tolerance = 1e-12)
})

test_that("the Dirichlet conditionals are the prior plus the counts", {
  codes <- cbind(a = c(1L, 2L, 2L, 1L, NA, 2L), b = c(1L, 1L, 2L, 2L, 2L, NA))
  design <- latents:::.latents_gibbs_design(codes, c(2L, 2L))
  shape <- latents:::.latents_gibbs_conditional(
    design, membership = c(1L, 1L, 2L, 2L, 1L, 2L), n_classes = 2L,
    class_prior = 2, item_prior = 0.5)
  expect_identical(shape$classes, c(5, 5))
  # Class 1 holds units 1, 2, 5: a = 0 once, a = 1 once; b = 0 twice, b = 1 once.
  # Class 2 holds units 3, 4, 6: a = 0 once, a = 1 twice; b = 1 twice.
  expect_equal(unname(shape$items), rbind(c(1.5, 1.5, 2.5, 1.5), c(1.5, 2.5, 0.5, 2.5)),
               tolerance = 1e-12)
})

test_that("Dirichlet draws sum to one within every item", {
  draws <- withr::with_seed(3, latents:::.latents_gibbs_dirichlet(
    matrix(c(1, 2, 0.5, 3, 1, 1, 4, 0.2, 2, 2), 2L), c(1L, 1L, 2L, 2L, 2L)))
  expect_equal(rowSums(draws[, 1:2]), c(1, 1), tolerance = 1e-12)
  expect_equal(rowSums(draws[, 3:5]), c(1, 1), tolerance = 1e-12)
  expect_true(all(draws > 0))
})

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

test_that("the effective sample size follows the autocorrelation of the chain", {
  # Independent draws: the effective size is the number of draws. AR(1) with
  # coefficient rho: draws times (1 - rho) / (1 + rho). No other package is
  # needed for these two.
  independent <- withr::with_seed(21, matrix(stats::rnorm(10000), 2500))
  expect_lt(abs(latents:::.latents_mcmc_ess(independent) / 10000 - 1), 0.15)
  correlated <- withr::with_seed(22, vapply(1:4, function(chain) {
    as.numeric(stats::arima.sim(list(ar = 0.5), n = 5000))
  }, numeric(5000)))
  expect_lt(abs(latents:::.latents_mcmc_ess(correlated) / (20000 / 3) - 1), 0.20)
  expect_true(is.na(latents:::.latents_mcmc_ess(matrix(1, 10, 2))))
})

test_that("R-hat follows the Gelman-Rubin formula on split chains", {
  chains <- withr::with_seed(8, matrix(stats::rnorm(400), 100) + rep(c(0, 0, 1, 1), each = 100))
  halves <- cbind(chains[1:50, ], chains[51:100, ])
  within <- mean(apply(halves, 2, stats::var))
  between <- 50 * stats::var(colMeans(halves))
  expect_equal(latents:::.latents_mcmc_rhat(chains),
               sqrt(((49 / 50) * within + between / 50) / within), tolerance = 1e-12)
  expect_gt(latents:::.latents_mcmc_rhat(chains), 1.1)
  expect_true(is.na(latents:::.latents_mcmc_rhat(matrix(1, 10, 2))))
})

test_that("the result holds tidy tables of the posterior", {
  expect_s3_class(gibbs_shared, "latents_bayes")
  parameters <- as.data.frame(gibbs_shared)
  expect_identical(names(parameters),
                   c("parameter", "class", "indicator", "category", "mean", "median",
                     "sd", "lower", "upper", "rhat", "ess"))
  expect_identical(nrow(parameters), 2L + 2L * 5L * 2L)
  expect_identical(get_results(gibbs_shared, "parameters"), parameters)
  expect_true(all(parameters$lower <= parameters$median &
                    parameters$median <= parameters$upper))
  expect_true(all(parameters$rhat < 1.05))
  expect_true(all(parameters$ess > 100))
  expect_equal(sum(subset(parameters, parameter == "class_size")$mean), 1,
               tolerance = 1e-12)

  posteriors <- as.data.frame(gibbs_shared, what = "posteriors")
  expect_identical(names(posteriors), c("row", "class", "probability_1", "probability_2"))
  expect_identical(nrow(posteriors), nrow(gibbs_data))
  expect_equal(posteriors$probability_1 + posteriors$probability_2,
               rep(1, nrow(gibbs_data)), tolerance = 1e-12)

  chains <- as.data.frame(gibbs_shared, what = "chains")
  expect_identical(names(chains), c("chain", "draws", "relabelled", "switched",
                                    "smallest_class", "log_posterior"))
  expect_identical(chains$draws, rep(1000L, 4L))
  expect_true(all(chains$relabelled >= 0 & chains$relabelled <= 1))
  expect_identical(nrow(as.data.frame(gibbs_shared, what = "draws")), 4000L)
  expect_output(print(gibbs_shared), "Relabelled to the maximum likelihood pivot")
})

test_that("under uniform priors the posterior means are within 0.02 of the ML estimates", {
  ml <- suppressMessages(lca(gibbs_data, names(gibbs_data), n_classes = 2, seed = 1))
  bayes <- as.data.frame(gibbs_shared)
  ml_probabilities <- do.call(cbind, lapply(ml$response_probabilities, as.matrix))
  bayes_probabilities <- matrix(
    subset(bayes, parameter == "response_probability")$mean, 2L)
  expect_lt(max(abs(bayes_probabilities - unname(ml_probabilities))), 0.02)
  ml_sizes <- colMeans(as.matrix(ml$profile_probabilities))
  expect_lt(max(abs(subset(bayes, parameter == "class_size")$mean - ml_sizes)), 0.02)
})

test_that("the same seed gives the same posterior and leaves the stream alone", {
  again <- gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 2,
                     n_chains = 4, n_iter = 1500, burn_in = 500, seed = 1)
  expect_identical(as.data.frame(again), as.data.frame(gibbs_shared))
  expect_identical(as.data.frame(again, what = "posteriors"),
                   as.data.frame(gibbs_shared, what = "posteriors"))
  withr::with_seed(5, {
    before <- stats::runif(1)
  })
  withr::with_seed(5, {
    gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 2, n_chains = 2,
              n_iter = 200, burn_in = 100, seed = 3)
    after <- stats::runif(1)
  })
  expect_identical(before, after)
})

test_that("thinning and burn-in set the kept sweeps", {
  thinned <- gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 2, n_chains = 2,
                       n_iter = 600, burn_in = 200, thin = 4, seed = 2)
  draws <- as.data.frame(thinned, what = "draws")
  expect_identical(nrow(draws), 200L)
  expect_identical(range(draws$iteration), c(204L, 600L))
  expect_identical(unique(diff(subset(draws, chain == 1)$iteration)), 4L)
})

test_that("relabelling undoes a known permutation of every draw", {
  pivot <- rbind(c(0.9, 0.1, 0.8, 0.2), c(0.5, 0.5, 0.5, 0.5), c(0.1, 0.9, 0.2, 0.8))
  sizes <- c(0.5, 0.3, 0.2)
  clean <- withr::with_seed(6, t(replicate(60, {
    c(sizes, pmin(pmax(pivot + stats::rnorm(12, sd = 0.02), 0.01), 0.99))
  })))
  # Rows 21 to 40 are stored under a 3-cycle, rows 41 to 60 under a swap.
  position <- matrix(seq_len(15), 3L)
  stored <- clean
  stored[21:40, ] <- clean[21:40, as.vector(position[c(2L, 3L, 1L), ])]
  stored[41:60, ] <- clean[41:60, as.vector(position[c(2L, 1L, 3L), ])]
  relabelled <- latents:::.latents_gibbs_relabel(stored, pivot)
  expect_equal(relabelled$draws, clean, tolerance = 1e-12)
  expect_identical(mean(rowSums(relabelled$orders != matrix(1:3, 60, 3, byrow = TRUE)) > 0),
                   40 / 60)
  # The cycle is undone by its inverse, not by itself.
  expect_identical(relabelled$orders[21, ], c(3L, 1L, 2L))
})

test_that("the pivot can be the draw of highest posterior density", {
  map <- gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 2, n_chains = 2,
                   n_iter = 800, burn_in = 300, seed = 4, pivot = "map")
  expect_output(print(map), "highest posterior density pivot")
  # The posterior does not depend on the pivot beyond the numbering of classes.
  sizes <- sort(subset(as.data.frame(map), parameter == "class_size")$mean)
  shared <- sort(subset(as.data.frame(gibbs_shared), parameter == "class_size")$mean)
  expect_lt(max(abs(sizes - shared)), 0.02)
})

test_that("a missing response is left out of the likelihood", {
  holed <- gibbs_data
  holed$u2[c(3, 40, 77)] <- NA
  holed$u5[c(3, 120)] <- NA
  fit <- gibbs_fit(holed, names(holed), n_classes = 2, n_chains = 2, n_iter = 600,
                   burn_in = 200, seed = 5)
  posteriors <- as.data.frame(fit, what = "posteriors")
  expect_identical(nrow(posteriors), nrow(holed))
  expect_false(anyNA(posteriors))
  expect_identical(nrow(as.data.frame(fit)), 22L)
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

test_that("the sampler refuses what it cannot do, by class", {
  vars <- names(gibbs_data)
  expect_error(lca(gibbs_data, vars, 2, estimator = "gibbs"), class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", n_starts = 5),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", known_class = "u1"),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", n_iter = 100, burn_in = 100),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", n_chains = 0),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", thin = 1.5),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", class_prior = 0),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", item_prior = c(1, 2)),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, vars, 2, estimator = "bayes", pivot = "first"),
               class = "latents_bad_argument")
  expect_error(lca(gibbs_data, c(vars, "absent"), 2, estimator = "bayes"),
               class = "latents_bad_argument")
  expect_error(as.data.frame(gibbs_shared, what = "nothing"),
               class = "latents_bad_argument")
})

test_that("chains that have not converged are reported", {
  expect_warning(
    gibbs_fit(gibbs_data, names(gibbs_data), n_classes = 4, n_chains = 2,
              n_iter = 12, burn_in = 4, seed = 1, pivot = "map"),
    class = "latents_no_converge")
})

test_that("the maximum likelihood fit is what it was without `estimator`", {
  expect_identical(eval(formals(lca)$estimator), c("ml", "bayes"))
  plain <- suppressMessages(lca(gibbs_data, names(gibbs_data), n_classes = 2, seed = 1))
  named <- suppressMessages(lca(gibbs_data, names(gibbs_data), n_classes = 2, seed = 1,
                                estimator = "ml"))
  expect_s3_class(plain, "multilpa")
  expect_identical(plain$call, quote(lca(data = gibbs_data, vars = names(gibbs_data),
                                         n_classes = 2, seed = 1)))
  named$call <- plain$call
  expect_identical(named, plain)
})
