# Latent class factor analysis (FMM-1) of factors named by their indicators
# (Codex review of 2026-12-24, finding 16). The rule "q factors need q + 1
# profiles" is that of an exploratory model: the d by K - 1 matrix of mean
# differences Lambda A has rank K - 1 < q, and any Lambda spanning it will do.
# A pattern that gives each indicator one factor makes the rows of factor j
# the rank-one matrix lambda_j alpha_j', whose first row (the reference
# loading of one) is alpha_j': identified from two profiles. With K = 2 the
# model then has as many mean parameters as the profile model with equal
# variances, d + d (R/factor-mixture-clark.R, .latents_lcfa_pattern_identified()).

pattern_vars <- paste0("y", 1:6)
pattern_sets <- list(a = pattern_vars[1:3], b = pattern_vars[4:6])
pattern_data <- function() {
  withr::with_seed(5, {
    n <- 400L
    profile <- rep(1:2, each = n / 2L)
    values <- cbind(outer(c(0, 2)[profile], c(1, 0.8, 0.6)),
                    outer(c(0, -1.5)[profile], c(1, 1.2, 0.7))) +
      matrix(stats::rnorm(n * 6L, sd = 0.7), n, 6L)
    stats::setNames(as.data.frame(values), pattern_vars)
  })
}

test_that("two profiles identify two factors that share no indicator", {
  data <- pattern_data()
  # No warning that the factor means span too few dimensions.
  fit <- expect_no_warning(
    quietly(fmm(data, pattern_vars, 2, n_factors = pattern_sets, factor_variances = "zero",
                intercepts = "equal", n_starts = 4, seed = 1),
            setdiff(.multilpa_expected_warnings, "latents_unidentified")),
    class = "latents_unidentified")
  # The same means as the profile model with equal variances, in other
  # coordinates: the same maximum and the same number of parameters.
  profiles <- quietly(lpa(data, pattern_vars, n_profiles = 2, model = "EEI", n_starts = 4,
                          seed = 1))
  expect_equal(fit$log_likelihood, profiles$log_likelihood, tolerance = 1e-9)
  expect_identical(fit$n_parameters, profiles$n_parameters)
  # The loadings are the ratios of the mean differences, by hand.
  difference <- unname(profiles$means[2L, ] - profiles$means[1L, ])
  by_hand <- c(difference[1:3] / difference[1L], difference[4:6] / difference[4L])
  table <- as.data.frame(get_results(fit, "loadings"))
  own <- table[table$profile == 1L & table$factor == rep(c("a", "b"), each = 3L)[
    match(table$indicator, pattern_vars)], ]
  expect_equal(own$loading[match(pattern_vars, own$indicator)], by_hand, tolerance = 1e-6)
  free <- !own$indicator %in% c("y1", "y4")
  expect_true(all(is.finite(own$standard_error[free]) & own$standard_error[free] > 0))
})

test_that("the pattern decides how many profiles a latent class factor analysis needs", {
  factor <- function(sets) list(n_factors = length(sets), sets = sets)
  # Each indicator on one factor: two profiles, whatever the number of factors.
  expect_true(.latents_lcfa_pattern_identified(factor(list(1:3, 4:6)), 2L))
  expect_true(.latents_lcfa_pattern_identified(factor(list(1:3, 4:6, 7:9)), 2L))
  expect_true(.latents_lcfa_pattern_identified(factor(list(1:3, 4:6, 7:9)), 3L))
  # A factor of one indicator has only its reference loading.
  expect_true(.latents_lcfa_pattern_identified(factor(list(1L, 2:4)), 2L))
  # An indicator of both factors has two loadings and one mean difference.
  expect_false(.latents_lcfa_pattern_identified(factor(list(1:4, c(5L, 4L, 6L))), 2L))
  expect_true(.latents_lcfa_pattern_identified(factor(list(1:4, c(5L, 4L, 6L))), 3L))
  # One profile has no differences.
  expect_false(.latents_lcfa_pattern_identified(factor(list(1:3, 4:6)), 1L))
  data <- pattern_data()
  refused <- function(n_profiles, sets, text) {
    expect_error(fmm(data, pattern_vars, n_profiles, n_factors = sets,
                     factor_variances = "zero", intercepts = "equal"),
                 text, class = "latents_unidentified")
  }
  refused(1, pattern_sets, "at least 2 profiles")
  refused(2, list(a = pattern_vars[1:4], b = pattern_vars[c(5, 4, 6)]),
          "loads on several factors")
  # Without a pattern the rule is as before.
  refused(2, 2, "at least 3 profiles")
})

test_that("a factor with one mean in every profile leaves its loadings out of the mean differences", {
  # Profiles that differ on the first factor only: the loadings of the second
  # are columns of zeros, which the fit's warning reads.
  jacobian <- .latents_lcfa_jacobian(
    .latents_factor_layout(list(n_factors = 2L, sets = list(1:3, 4:6), family = "clark"), 6L),
    cbind(c(1, 0.8, 0.6, 0, 0, 0), c(0, 0, 0, 1, 1.2, 0.7)), matrix(c(2, 0), 2L, 1L))
  expect_identical(unname(colSums(jacobian^2) > 0), c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))
})
