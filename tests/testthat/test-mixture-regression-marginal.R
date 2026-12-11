# Average marginal effects and marginal estimated values of
# mixture_regression() (R/mixture-regression-marginal.R). The comparisons
# with Latent GOLD and marginaleffects are in
# tests/equivalence/test-mixture-marginal-effects.R.

skip_on_cran()

marginal_data <- function(seed = 5, n = 400) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) < 0.5)
  x <- stats::rnorm(n)
  f <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  data.frame(x = x, f = f,
             y = c(0, 4)[truth] + c(1, -1)[truth] * x + 0.5 * (f == "b") +
               stats::rnorm(n, sd = 0.6),
             visits = stats::rpois(n, exp(c(0.3, 1.5)[truth] + c(0.4, -0.3)[truth] * x)))
}
marginal_frame <- marginal_data()
gaussian_fit <- quietly(mixture_regression(y ~ x + f, marginal_frame, n_classes = 2,
                                           n_starts = 5, seed = 1))
poisson_fit <- quietly(mixture_regression(visits ~ x + f, marginal_frame, n_classes = 2,
                                          family = "poisson", n_starts = 5, seed = 1,
                                          tol = 1e-12))

test_that("under the identity link the marginal effects are the coefficients", {
  effects <- get_marginal_effects(gaussian_fit)
  coefficients <- gaussian_fit$params$beta
  expect_equal(effects$estimate[effects$predictor == "x"], unname(coefficients["x", ]),
               tolerance = 1e-8)
  expect_equal(effects$estimate[effects$predictor == "f" & effects$level == "b"],
               unname(coefficients["fb", ]), tolerance = 1e-10)
  means <- get_marginal_means(gaussian_fit)
  expect_equal(means$estimate[means$level == "c"] - means$estimate[means$level == "a"],
               effects$estimate[effects$predictor == "f" & effects$level == "c"],
               tolerance = 1e-10)
})

test_that("a Poisson effect is the posterior-weighted average of beta exp(eta)", {
  effects <- get_marginal_effects(poisson_fit)
  beta <- poisson_fit$params$beta
  eta <- poisson_fit$spec$x %*% beta
  tau <- poisson_fit$expectation$tau
  by_hand <- colSums(tau * sweep(exp(eta), 2L, beta["x", ], `*`)) / colSums(tau)
  expect_equal(effects$estimate[effects$predictor == "x"], unname(by_hand), tolerance = 1e-6)
  expect_true(all(effects$standard_error > 0))
  expect_identical(names(effects), c("class", "predictor", "level", "estimate",
                                     "standard_error", "statistic", "p_value", "conf_low",
                                     "conf_high"))
})

test_that("rescaling a predictor rescales its effect and leaves its test alone", {
  scaled <- quietly(mixture_regression(visits ~ x + f, transform(marginal_frame, x = 10 * x),
                                       n_classes = 2, family = "poisson", n_starts = 5,
                                       seed = 1, tol = 1e-12))
  plain <- get_marginal_effects(poisson_fit)
  moved <- get_marginal_effects(scaled)
  slope <- plain$predictor == "x"
  expect_equal(moved$estimate[slope], plain$estimate[slope] / 10, tolerance = 1e-5)
  expect_equal(moved$statistic[slope], plain$statistic[slope], tolerance = 1e-4)
  expect_equal(moved$estimate[!slope], plain$estimate[!slope], tolerance = 1e-5)
})

test_that("marginal effects refuse what they do not cover, by class", {
  expect_error(get_marginal_effects(poisson_fit, ci_level = 2), class = "latents_bad_argument")
  expect_error(get_marginal_effects(marginal_frame), class = "latents_bad_argument")
  expect_error(get_marginal_means(1), class = "latents_bad_argument")
  set.seed(2)
  nominal_data <- data.frame(x = stats::rnorm(300),
                             choice = factor(sample(c("a", "b", "c"), 300, replace = TRUE)))
  nominal_fit <- quietly(mixture_regression(choice ~ x, nominal_data, n_classes = 2,
                                            family = "nominal", n_starts = 2, seed = 1))
  expect_error(get_marginal_effects(nominal_fit), class = "latents_bad_argument")
  expect_error(get_marginal_means(nominal_fit), class = "latents_bad_argument")
  no_factor <- quietly(mixture_regression(y ~ x, marginal_frame, n_classes = 2, n_starts = 2,
                                          seed = 1))
  expect_identical(nrow(get_marginal_means(no_factor)), 0L)
})
