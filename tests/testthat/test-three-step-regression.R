# Step three with a regression inside each class, count outcomes, inverse
# propensity weighting and DIF-adjusted membership regressions:
# three_step(covariates =, family =, confounders =, ipw =) and
# r3step(dif =) (R/three-step-regression.R, R/three-step-dif.R). The
# comparisons with Mplus and Latent GOLD are in
# tests/equivalence/test-step-three-regression.R and
# tests/equivalence/test-step-three-causal-dif.R.

skip_on_cran()

regression_data <- function(seed = 31, n = 500) {
  set.seed(seed)
  truth <- 1L + as.integer(stats::runif(n) < 0.45)
  x <- stats::rnorm(n)
  data.frame(a = stats::rnorm(n, c(-1.3, 1.3)[truth]),
             b = stats::rnorm(n, c(-1.3, 1.3)[truth]),
             x = x, g = stats::rbinom(n, 1L, 0.5),
             y = c(0, 2)[truth] + c(0.5, -0.5)[truth] * x + stats::rnorm(n),
             visits = stats::rpois(n, exp(c(0.2, 1)[truth] + 0.3 * x)),
             passed = stats::runif(n) < c(0.3, 0.7)[truth],
             truth = truth)
}
regression_fit <- function(data) {
  quietly(lpa(data, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3, seed = 1))
}
step_data <- regression_data()
step_fit <- regression_fit(step_data)
pieces <- .multilpa_level_assignments(step_fit, "individuals")

test_that("the BCH regression is weighted least squares with the BCH weights", {
  weights <- .multilpa_step_weights(pieces, "bch")
  design <- cbind(1, step_data$x)
  by_hand <- vapply(seq_len(2L), function(k) {
    as.vector(solve(crossprod(design, design * weights[, k]),
                    crossprod(design, weights[, k] * step_data$y)))
  }, numeric(2))
  table <- as.data.frame(three_step(step_fit, step_data, "y", covariates = "x"))
  coefficients <- table[table$term %in% c("(Intercept)", "x"), , drop = FALSE]
  expect_equal(coefficients$estimate[coefficients$class == 1L], by_hand[, 1L],
               tolerance = 1e-8)
  expect_equal(coefficients$estimate[coefficients$class == 2L], by_hand[, 2L],
               tolerance = 1e-8)
})

test_that("a proportional Poisson regression is the posterior-weighted glm", {
  table <- as.data.frame(three_step(step_fit, step_data, "visits", covariates = "x",
                                    family = "poisson", method = "proportional"))
  by_hand <- vapply(seq_len(2L), function(k) {
    stats::coef(stats::glm(visits ~ x, family = stats::quasipoisson(), data = step_data,
                           weights = pieces$posteriors[, k]))
  }, numeric(2))
  expect_equal(table$estimate[table$class == 1L], unname(by_hand[, 1L]), tolerance = 1e-7)
  expect_equal(table$estimate[table$class == 2L], unname(by_hand[, 2L]), tolerance = 1e-7)
})

test_that("rescaling a covariate rescales its slopes and leaves the tests alone", {
  scaled <- transform(step_data, x = 10 * x + 3)
  for (method in c("bch", "ml")) {
    plain <- as.data.frame(three_step(step_fit, step_data, "y", covariates = "x",
                                      method = method))
    moved <- as.data.frame(three_step(step_fit, scaled, "y", covariates = "x",
                                      method = method))
    slope <- plain$term == "x"
    expect_equal(moved$estimate[slope], plain$estimate[slope] / 10, tolerance = 1e-6)
    expect_equal(moved$statistic[slope], plain$statistic[slope], tolerance = 1e-5)
  }
})

test_that("BCH count means without covariates are unchanged by the family", {
  plain <- as.data.frame(three_step(step_fit, step_data, "visits"))
  counted <- as.data.frame(three_step(step_fit, step_data, "visits", family = "poisson"))
  expect_equal(counted$estimate, plain$estimate, tolerance = 1e-10)
  ml <- as.data.frame(three_step(step_fit, step_data, "visits", family = "negative_binomial",
                                 method = "ml"))
  expect_true(all(ml$estimate > 0) && all(ml$dispersion >= 0))
  expect_identical(attr(ml, "family"), "negative_binomial")
})

test_that("inverse propensity weights reproduce the weighted BCH means by hand", {
  membership <- as.data.frame(r3step(step_fit, step_data, "x", vcov_type = "observed"))
  logit <- membership$estimate[membership$term == "(Intercept)"] +
    membership$estimate[membership$term == "x"] * step_data$x
  propensity <- cbind(stats::plogis(logit), 1 - stats::plogis(logit))
  weights <- .multilpa_step_weights(pieces, "bch")
  class_weights <- weights / propensity
  by_hand <- colSums(class_weights * step_data$y) / colSums(class_weights)
  table <- as.data.frame(three_step(step_fit, step_data, "y", confounders = "x"))
  expect_equal(table$estimate, unname(by_hand), tolerance = 1e-6)
  single <- 1 / rowSums(pieces$posteriors * propensity)
  bray <- as.data.frame(three_step(step_fit, step_data, "y", confounders = "x", ipw = "bray"))
  expect_equal(bray$estimate, unname(colSums(weights * single * step_data$y) /
                                       colSums(weights * single)), tolerance = 1e-6)
})

test_that("three_step() refuses what the regression does not cover, by class", {
  expect_error(three_step(step_fit, step_data, "passed", covariates = "x"),
               class = "latents_bad_argument")
  expect_error(three_step(step_fit, step_data, "y", family = "poisson"),
               class = "latents_bad_outcome")
  expect_error(three_step(step_fit, step_data, "visits", family = "poisson", method = "ml",
                          variance = "equal"), class = "latents_bad_argument")
  expect_error(three_step(step_fit, step_data, "y", covariates = "x", step_one = "estimated"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(step_fit, step_data, "y", covariates = "a"),
               class = "latents_bad_covariate")
  expect_error(three_step(step_fit, step_data, "y", confounders = "x", method = "ml"),
               class = "latents_bad_argument")
  expect_error(three_step(step_fit, step_data, "y", confounders = "x", ipw = "both"),
               class = "latents_bad_argument")
  expect_error(three_step(step_fit, step_data, "y", covariates = "missing_column"),
               class = "latents_bad_data")
})

test_that("r3step(dif =) uses an error matrix for each category", {
  set.seed(8)
  n <- 800
  g <- stats::rbinom(n, 1L, 0.5)
  truth <- 1L + as.integer(stats::runif(n) < stats::plogis(-0.2 + 0.6 * g))
  dif_data <- data.frame(a = stats::rnorm(n, c(-1, 1)[truth] + 0.8 * g),
                         b = stats::rnorm(n, c(-1, 1)[truth]), z = stats::rnorm(n), g = g)
  dif_fit <- quietly(lpa(dif_data, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3,
                         seed = 1, direct_effects = "a ~ g"))
  dif_pieces <- .multilpa_level_assignments(dif_fit, "individuals")
  built <- .step3_dif_assigned(dif_pieces, .step3_dif_groups(dif_data, "g"))
  # Each category's error matrix is the pooled formula on its own units.
  in_category <- .multilpa_subset_pieces(dif_pieces, g == 1L)
  expect_equal(unname(built$errors[[2L]]), unname(.multilpa_error_matrix(in_category)),
               tolerance = 1e-12)
  expect_equal(unname(rowSums(built$errors[[1L]])), c(1, 1), tolerance = 1e-12)
  adjusted <- as.data.frame(r3step(dif_fit, dif_data, c("z", "g"), dif = "g"))
  pooled <- as.data.frame(r3step(dif_fit, dif_data, c("z", "g")))
  expect_identical(adjusted$term, pooled$term)
  expect_false(isTRUE(all.equal(adjusted$estimate, pooled$estimate)))

  expect_error(r3step(dif_fit, dif_data, "z", dif = "g"), class = "latents_bad_argument")
  expect_error(r3step(dif_fit, dif_data, c("z", "g"), dif = "z"),
               class = "latents_unsupported_three_step")
  expect_error(r3step(dif_fit, dif_data, c("z", "g"), dif = c("g", "z")),
               class = "latents_bad_covariate")
  expect_error(r3step(dif_fit, dif_data, c("z", "g"), dif = "g", level = "groups"),
               class = "latents_bad_argument")
})

test_that("method = \"lanza\" gives the posterior-weighted means of a step-one covariate", {
  lanza_fit <- quietly(lpa(step_data, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3,
                           seed = 1, profile_covariates = "y"))
  table <- as.data.frame(three_step(lanza_fit, step_data, "y", method = "lanza"))
  posteriors <- lanza_fit$subject_posteriors
  expect_equal(table$estimate, unname(colSums(posteriors * step_data$y) / colSums(posteriors)),
               tolerance = 1e-10)
  expect_identical(unique(table$method), "lanza")
  expect_error(three_step(step_fit, step_data, "y", method = "lanza"),
               class = "latents_bad_argument")
  expect_error(three_step(lanza_fit, step_data, "y", method = "lanza", covariates = "x"),
               class = "latents_bad_argument")
  expect_error(three_step(lanza_fit, step_data, "x", method = "bch"),
               class = "latents_unsupported_three_step")
  # A fit with membership covariates enters r3step() through `dif`.
  # y takes hundreds of values, too many for a DIF category.
  expect_error(r3step(lanza_fit, step_data, c("x", "y"), dif = "y"),
               class = "latents_bad_covariate")
  group_fit <- quietly(lpa(step_data, c("a", "b"), n_profiles = 2, model = "VVI", n_starts = 3,
                           seed = 1, profile_covariates = "g"))
  expect_s3_class(r3step(group_fit, step_data, c("x", "g"), dif = "g"), "data.frame")
  expect_error(r3step(group_fit, step_data, c("x", "g")), class = "latents_unsupported_three_step")
})
