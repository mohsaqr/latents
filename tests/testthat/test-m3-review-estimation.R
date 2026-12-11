# Regression tests for the M3 review of estimation (strata and fpc, the
# Bayes constants, pooling, start diagnostics). Each test failed on the code
# before its fix; the finding it covers is named in its title.

design_frame <- function() {
  # Two strata of four sampled units from populations of eight; unit 3 of
  # stratum `a` was sampled but observed nothing.
  data.frame(h = rep(c("a", "b"), each = 4L), pop = 8,
             y = c(1, 2, NA, 4, 3, 5, 6, 9), z = c(2, 1, NA, 3, 4, 4, 7, 8))
}

design_fit <- function(data, ...) {
  lpa(data, c("y", "z"), 1, model = "VVI", n_starts = 1, seed = 1, ...)
}

mean_errors <- function(fit) {
  subset(as.data.frame(parameter_inference(fit)), parameter == "mean")$standard_error
}

test_that("E2: a sampled unit without data counts in its stratum and its fraction", {
  data <- design_frame()
  fit <- design_fit(data, strata = "h", fpc = "pop", missing = "fiml")
  legacy <- design_fit(data, strata = "h", fpc = "pop", missing = "fiml",
                       drop_empty = FALSE)
  # Four of eight sampled in each stratum, whatever the unit observed.
  expect_equal(unname(fit$design$fraction), c(0.5, 0.5))
  expect_equal(mean_errors(fit), mean_errors(legacy), tolerance = 1e-12)
  skip_if_not_installed("survey")
  design <- survey::svydesign(ids = ~1, strata = ~h, fpc = ~pop, data = data)
  reference <- c(survey::SE(survey::svymean(~y, design, na.rm = TRUE)),
                 survey::SE(survey::svymean(~z, design, na.rm = TRUE)))
  expect_equal(mean_errors(fit), unname(reference), tolerance = 1e-8)
})

test_that("E6: a certainty unit (one unit, fraction one) adds no variance, as in survey", {
  data <- data.frame(h = c("a", "b", "b", "b", "b", "c", "c", "c"),
                     pop = c(1, 8, 8, 8, 8, 6, 6, 6),
                     y = c(1, 2, 3, 4, 6, 3, 5, 9), z = c(2, 1, 5, 3, 4, 4, 7, 8))
  data$w <- data$pop / c(a = 1, b = 4, c = 3)[data$h]
  fit <- design_fit(data, strata = "h", fpc = "pop", weights = "w")
  expect_identical(fit$design$fraction[["a"]], 1)
  errors <- mean_errors(fit)
  expect_true(all(is.finite(errors) & errors > 0))
  # A lone unit in a stratum that is not sampled completely is still refused.
  data$fraction <- 0.5
  expect_error(design_fit(data, strata = "h", fpc = "fraction", weights = "w"),
               class = "latents_bad_argument")
  skip_if_not_installed("survey")
  design <- survey::svydesign(ids = ~1, strata = ~h, fpc = ~pop, weights = ~w, data = data)
  expect_equal(errors, unname(survey::SE(survey::svymean(~y + z, design))), tolerance = 1e-8)
})

test_that("E11: a blank stratum label is refused by class, not by a subscript error", {
  data <- design_frame()
  data$y[3L] <- 3
  data$z[3L] <- 2
  data$h <- c("", "", "", "", "b", "b", "b", "b")
  expect_error(design_fit(data, strata = "h"), class = "latents_bad_argument")
})

test_that("E5: the Bayes M-step resolves an empty profile from the pseudo-counts", {
  set.seed(3)
  n <- 40L
  y <- c(stats::rnorm(n, -100), stats::rnorm(n, 100))
  start <- list(means = matrix(c(-100, 100), 2L, 1L), variances = matrix(1, 2L, 1L),
                profile_probabilities = matrix(0.5, 1L, 2L), group_probabilities = 1,
                response_probabilities = list(matrix(0.5, 2L, 2L)))
  # The binary item is observed in the first profile's rows only: the second
  # profile has no observed response, and its shares are the prior's.
  only_first <- data.frame(y = y, b = c(sample(1:2, n, TRUE), rep(NA, n)))
  fit <- suppressWarnings(lpa(only_first, c("y", "b"), 2, categorical = "b",
                              missing = "fiml", prior = bayes_constants(),
                              model = "VVI", start = start, n_starts = 1, seed = 1))
  expect_true(fit$converged)
  # Latent GOLD's marginal: the observed shares to the power 1.01, renormalised.
  share <- tabulate(only_first$b, 2L) / n
  marginal <- share^1.01 / sum(share^1.01)
  expect_equal(unname(fit$response_probabilities$b[2L, ]), marginal, tolerance = 1e-10)
  # A start whose second profile is so far away that its responsibilities
  # underflow: the profile keeps its mean and takes the prior's variance.
  far <- start
  far$means <- matrix(c(-100, 10000), 2L, 1L)
  both <- data.frame(y = y, b = sample(1:2, 2L * n, TRUE))
  empty <- suppressWarnings(lpa(both, c("y", "b"), 2, categorical = "b",
                                prior = bayes_constants(), model = "VVI",
                                start = far, n_starts = 1, seed = 1))
  expect_equal(empty$means[2L, 1L], 10000)
  expect_equal(empty$variances[2L, 1L], mean((y - mean(y))^2), tolerance = 1e-10)
  # Without the variance prior an empty profile is still undefined.
  expect_error(suppressWarnings(lpa(both, c("y", "b"), 2, categorical = "b",
                                    prior = bayes_constants(variances = 0),
                                    model = "VVI", start = far, n_starts = 1, seed = 1)),
               class = "latents_all_starts_failed")
})

test_that("E7: lca() with local_dependence and strata fits the design", {
  set.seed(5)
  n <- 400L
  probability <- c(0.25, 0.75)[sample(1:2, n, TRUE)]
  items <- data.frame(a = stats::rbinom(n, 1, probability),
                      b = stats::rbinom(n, 1, probability),
                      c = stats::rbinom(n, 1, probability),
                      e = stats::rbinom(n, 1, probability),
                      f = stats::rbinom(n, 1, probability),
                      h = rep(c("s1", "s2"), length.out = n), one = "all")
  fit_items <- function(...) {
    lca(items, c("a", "b", "c", "e", "f"), 2, local_dependence = "a:b", n_starts = 2,
        seed = 1, tol = 1e-12, ...)
  }
  stratified <- fit_items(strata = "h")
  expect_identical(names(stratified$design$fraction), c("s1", "s2"))
  expect_true(all(is.finite(parameter_inference(stratified)$standard_error)))
  # One stratum without a correction is the sandwich of the plain fit.
  expect_equal(parameter_inference(fit_items(strata = "one"))$standard_error,
               parameter_inference(fit_items(), vcov_type = "robust")$standard_error,
               tolerance = 1e-8)
})

test_that("E8: pool_imputations() takes the design's sandwich by default", {
  set.seed(7)
  completed <- lapply(1:2, \(index) {
    class <- sample(1:2, 120L, TRUE)
    data.frame(y1 = c(0, 3)[class] + stats::rnorm(120L),
               y2 = c(0, 3)[class] + stats::rnorm(120L),
               h = rep(c("a", "b", "c"), length.out = 120L))
  })
  pool <- \(...) suppressMessages(pool_imputations(
    completed, c("y1", "y2"), NULL, 2, n_group_classes = 1, strata = "h",
    n_starts = 2, seed = 1, ...))
  pooled <- pool()
  expect_identical(pooled$vcov_type, "robust")
  expect_true(all(is.finite(get_results(pooled, "estimates")$standard_error)))
  expect_error(pool(vcov_type = "observed"), class = "latents_bad_argument")
})

test_that("E9: start diagnostics under the Bayes constants name the log posterior", {
  set.seed(2)
  class <- sample(1:2, 150L, TRUE)
  data <- data.frame(y1 = c(0, 2)[class] + stats::rnorm(150L),
                     y2 = c(0, 2)[class] + stats::rnorm(150L))
  fit <- lpa(data, c("y1", "y2"), 2, prior = bayes_constants(), search = "emEM",
             n_starts = 3, n_screen = 6, seed = 1, model = "VVI")
  starts <- get_results(fit, "starts")
  expect_true("screened_log_posterior" %in% names(starts))
  expect_false("screened_log_likelihood" %in% names(starts))
  expect_null(fit$log_likelihood_history)
  expect_equal(tail(fit$log_posterior_history, 1L), fit$log_posterior, tolerance = 1e-8)
  expect_output(print(fit), "best log posterior reached by")
  # A maximum-likelihood fit keeps its released names.
  plain <- lpa(data, c("y1", "y2"), 2, search = "emEM", n_starts = 3, n_screen = 6,
               seed = 1, model = "VVI")
  expect_true("screened_log_likelihood" %in% names(get_results(plain, "starts")))
  expect_equal(tail(plain$log_likelihood_history, 1L), plain$log_likelihood,
               tolerance = 1e-8)
  expect_output(print(plain), "best log likelihood reached by")
})

test_that("E10: known classes and constraints with the Bayes constants raise latents_unsupported_prior", {
  set.seed(9)
  items <- data.frame(a = sample(1:2, 100L, TRUE), b = sample(1:2, 100L, TRUE),
                      c = sample(1:2, 100L, TRUE), k = sample(c("x", "y"), 100L, TRUE))
  known <- expect_error(lca(items, c("a", "b", "c"), 2, known_class = "k",
                            prior = bayes_constants(), n_starts = 1, seed = 1),
                        class = "latents_unsupported_prior")
  expect_s3_class(known, "latents_bad_argument")
  rules <- data.frame(class = 2, indicator = "a", category = "1", value = 0.9, equal = NA)
  constrained <- expect_error(lca(items, c("a", "b", "c"), 2, constraints = rules,
                                  prior = bayes_constants(), n_starts = 1, seed = 1),
                              class = "latents_unsupported_prior")
  expect_s3_class(constrained, "latents_bad_argument")
})

test_that("a fit holding `designs` (transition covariates) is not a sampling-design fit", {
  # `fit$design` partially matches `designs`; the design lookup is exact.
  fit <- list(designs = list(matrix(1, 2, 1)))
  expect_false(latents:::.latents_has_design(fit))
  expect_null(latents:::.latents_print_design(fit))
})
