# Regression tests for the M3 review of parameter constraints, polish(), the
# likelihood-ratio test and SQUAREM (review 2026-12-11). Each test failed on
# the code before its fix.

skip_on_cran()

standardized <- function(values, mean) {
  (values - base::mean(values)) / sqrt(base::mean((values - base::mean(values))^2)) + mean
}

# polish() returns a refit whose log likelihood is the input's up to the
# rounding of its sum (1e-12 relative) at a maximum.
expect_not_lower <- function(polished, fit) {
  expect_gte(polished$log_likelihood,
             fit$log_likelihood - 1e-12 * (1 + abs(fit$log_likelihood)))
}

# Finding 1a ---------------------------------------------------------------

test_that("polish() keeps a fixed regression coefficient fixed", {
  withr::local_seed(1)
  x <- stats::rnorm(200)
  data <- data.frame(y = 1 + 2 * x + stats::rnorm(200), x = x)
  fit <- mixture_regression(y ~ x, data, 1L, seed = 1,
                            constraints = data.frame(class = 1, term = "x", value = 0))
  polished <- quietly(polish(fit))
  expect_identical(unname(polished$params$beta["x", 1L]), 0)
  expect_identical(polished$n_parameters, fit$n_parameters)
  expect_not_lower(polished, fit)
  # The constrained maximum: the intercept is the mean of y, sigma^2 its
  # mean square about it.
  expect_equal(unname(polished$params$beta["(Intercept)", 1L]), mean(data$y),
               tolerance = 1e-8)
  table <- as.data.frame(get_results(polished, "constraints"))
  expect_identical(table$estimate, 0)
})

test_that("polish() keeps an equality set of regression coefficients equal", {
  withr::local_seed(2)
  n <- 400L
  class <- sample(1:2, n, TRUE)
  x <- stats::rnorm(n)
  data <- data.frame(y = c(-2, 2)[class] + c(1, 1.5)[class] * x + stats::rnorm(n, sd = 0.5),
                     x = x)
  fit <- mixture_regression(y ~ x, data, 2L, seed = 1, n_starts = 4L,
                            constraints = data.frame(class = 1:2, term = "x", equal = "s"))
  polished <- quietly(polish(fit))
  expect_identical(polished$params$beta["x", 1L], polished$params$beta["x", 2L])
  expect_not_lower(polished, fit)
})

# Finding 1b ---------------------------------------------------------------

tied_means_fit <- function() {
  withr::local_seed(2)
  data <- data.frame(a = standardized(stats::rnorm(300), 0),
                     b = standardized(stats::rnorm(300), 10))
  rules <- data.frame(class = 1, parameter = "mean", indicator = c("a", "b"),
                      value = NA, equal = "m")
  # Started at the constrained maximum near 0.101; the point 5 between the
  # two empirical means is a stationary point of lower likelihood.
  start <- list(means = matrix(0.1, 1L, 2L), variances = matrix(c(1.01, 99), 1L),
                profile_probabilities = matrix(1, 1L, 1L), group_probabilities = 1)
  quietly(lpa(data, c("a", "b"), 1L, constraints = rules, seed = 1, n_starts = 1L,
              start = start))
}

test_that("polish() of a constrained profile fit stays on the constraints and never falls", {
  fit <- tied_means_fit()
  expect_equal(unname(fit$means[1L, 1L]), 0.1010205, tolerance = 1e-6)
  polished <- quietly(polish(fit))
  expect_not_lower(polished, fit)
  # Equal in the centred units EM works in; the two centres round apart.
  expect_equal(polished$means[1L, "a"], polished$means[1L, "b"], tolerance = 1e-14)
  expect_equal(unname(polished$means[1L, 1L]), unname(fit$means[1L, 1L]), tolerance = 1e-5)
  expect_identical(polished$n_parameters, fit$n_parameters)
})

test_that("polish() refuses constrained probabilities and class proportions by class", {
  withr::local_seed(3)
  data <- data.frame(a = c(stats::rnorm(150), stats::rnorm(150, 3)),
                     b = c(stats::rnorm(150), stats::rnorm(150, 3)))
  rules <- data.frame(class = 1:2, parameter = "proportion", indicator = NA,
                      value = NA, equal = "p")
  fit <- quietly(lpa(data, c("a", "b"), 2L, constraints = rules, seed = 1, n_starts = 2L))
  expect_error(polish(fit), class = "latents_bad_argument")
})

# Finding 2 ----------------------------------------------------------------

test_that("the bounded constrained M-step releases a cell pinned at the floor", {
  rules <- data.frame(parameter = "transition", from = c(1, 1, 1, 2, 2), to = c(1, 2, 3, 1, 2),
                      value = NA, equal = c("a", "b", "b", "a", "a"))
  compiled <- .lta_compile_constraints(rules, 3L, 0.26)
  shares <- .latents_constrained_cells(c(100, 1, 1, 100, 100, 1), compiled, 0.26)
  # Rows (a, b, b) and (a, a, c): c reaches its floor first, so a = 0.37,
  # b = (1 - a) / 2 = 0.315 and c = 1 - 2a = 0.26.
  expect_equal(shares, c(0.37, 0.315, 0.315, 0.37, 0.37, 0.26), tolerance = 1e-10)
  # The maximum over a grid of the feasible a agrees.
  grid <- seq(0.26, 0.48, by = 1e-5)
  feasible <- grid[1 - 2 * grid >= 0.26 - 1e-12]
  value <- 300 * log(feasible) + 2 * log((1 - feasible) / 2) + log(1 - 2 * feasible)
  expect_equal(shares[[1L]], feasible[which.max(value)], tolerance = 1e-4)
})

test_that("the bounded M-step meets the floor and the KKT conditions on random problems", {
  rules <- data.frame(parameter = "transition", from = c(1, 1, 1, 2, 2), to = c(1, 2, 3, 1, 2),
                      value = NA, equal = c("a", "b", "b", "a", "a"))
  compiled <- .lta_compile_constraints(rules, 3L, 0.2)
  withr::local_seed(4)
  invisible(lapply(seq_len(25L), \(draw) {
    counts <- stats::rexp(6L)^3 * 50
    shares <- .latents_constrained_cells(counts, compiled, 0.2)
    expect_true(all(shares >= 0.2 - 1e-12))
    expect_equal(c(sum(shares[1:3]), sum(shares[4:6])), c(1, 1), tolerance = 1e-10)
    # No feasible point of the one free direction is better.
    objective <- function(a) {
      sum(counts * log(c(a, (1 - a) / 2, (1 - a) / 2, a, a, 1 - 2 * a)))
    }
    grid <- seq(0.2, 0.4, by = 1e-4)
    expect_gte(objective(shares[[1L]]), max(vapply(grid, objective, numeric(1))) - 1e-6)
  }))
})

# Finding 4 ----------------------------------------------------------------

test_that("the constrained ECM step keeps a cell no class weight reaches", {
  x <- cbind(c(0.1, -0.2, 0.3, NA), c(1, 2, 3, 4))
  posteriors <- cbind(c(1, 1, 1, 0), c(0, 0, 0, 1))
  table <- data.frame(parameter = "mean", class = 1:2, indicator = "b", value = NA,
                      equal = "m")
  compiled <- .latents_compile_parameter_constraints(table, 2L, c("a", "b"), "varying", 1e-6)
  previous <- list(means = matrix(c(0, 5, 2, 2), 2L), variances = matrix(c(1, 2, 1, 1), 2L))
  solved <- .latents_constrained_gaussian(x, posteriors, previous$variances, compiled, 1e-6,
                                          previous_means = previous$means)
  expect_true(all(is.finite(solved$means)))
  expect_true(all(is.finite(solved$variances)))
  # Class 2 observes no value of `a`: its mean and variance keep their values.
  expect_identical(solved$means[2L, 1L], 5)
  expect_identical(solved$variances[2L, 1L], 2)
  # Shared variances (EEI) are not poisoned either.
  compiled <- .latents_compile_parameter_constraints(table, 2L, c("a", "b"), "equal", 1e-6)
  solved <- .latents_constrained_gaussian(x, posteriors, previous$variances, compiled, 1e-6,
                                          previous_means = previous$means)
  expect_true(all(is.finite(solved$variances)))
})

test_that("a constrained FIML fit survives an indicator a class never observes", {
  withr::local_seed(4)
  n <- 100L
  data <- data.frame(a = c(stats::rnorm(n), stats::rnorm(n, 100)),
                     b = c(stats::rnorm(n), rep(NA, n)),
                     c = c(stats::rnorm(n), stats::rnorm(n, 100)))
  rules <- data.frame(class = 1:2, parameter = "variance", indicator = "c", value = NA,
                      equal = "v")
  fit <- quietly(lpa(data, c("a", "b", "c"), 2L, model = "VVI", constraints = rules,
                     missing = "fiml", seed = 1, n_starts = 2L))
  expect_true(is.finite(fit$log_likelihood))
  expect_true(all(is.finite(fit$means)))
  expect_identical(fit$variances[1L, "c"], fit$variances[2L, "c"])
})

# Finding 5 ----------------------------------------------------------------

test_that("a likelihood-ratio test against identical constrained profiles is refused", {
  withr::local_seed(5)
  data <- data.frame(a = stats::rnorm(300), b = stats::rnorm(300))
  tied <- data.frame(class = c(1, 2, 1, 2), parameter = "mean", indicator = c("a", "a", "b", "b"),
                     value = NA, equal = c("ma", "ma", "mb", "mb"))
  null <- quietly(lpa(data, c("a", "b"), 2L, model = "EEI", constraints = tied, seed = 1,
                      n_starts = 3L))
  alternative <- quietly(lpa(data, c("a", "b"), 2L, model = "EEI", seed = 1, n_starts = 3L))
  expect_error(compare_models(null = null, alternative = alternative, test = "lrt"),
               class = "latents_singular_restriction")
  # Distinct profiles under the same kind of restriction are still tested.
  one <- data.frame(class = c(1, 2), parameter = "mean", indicator = "a", value = NA,
                    equal = "ma")
  partial <- quietly(lpa(data, c("a", "b"), 2L, model = "EEI", constraints = one, seed = 1,
                         n_starts = 3L))
  expect_s3_class(compare_models(partial = partial, alternative = alternative, test = "lrt"),
                  "latents_comparison")
})

# Finding 6 ----------------------------------------------------------------

empty_row_panel <- function() {
  withr::local_seed(6)
  n <- 200L
  first <- sample(1:2, n, TRUE)
  second <- ifelse(stats::runif(n) < 0.5, first, 3L)
  data.frame(id = rep(seq_len(n), each = 2L), time = rep(1:2, n),
             y = stats::rnorm(2L * n, c(0, 10, 100)[as.vector(rbind(first, second))]))
}

test_that("a fixed transition row that is empty is not subtracted twice", {
  data <- empty_row_panel()
  free <- quietly(lta(data, "y", "id", 3L, "time", n_starts = 5L, seed = 1L))
  fixed <- quietly(lta(data, "y", "id", 3L, "time", n_starts = 5L, seed = 1L,
                       constraints = data.frame(parameter = "transition", from = 3,
                                                to = c(1, 2), value = c(0.2, 0.3))))
  expect_true(fixed$empty_transition_rows[3L, 1L])
  expect_identical(fixed$n_parameters, free$n_parameters)
  # The fixed row keeps its values and sums to one.
  expect_equal(unname(fixed$transition_probabilities[3L, , 1L]), c(0.2, 0.3, 0.5),
               tolerance = 1e-12)
})

# Finding 8 ----------------------------------------------------------------

test_that("a mixture regression with every coefficient fixed fits and reports no errors", {
  withr::local_seed(8)
  x <- stats::rnorm(200)
  data <- data.frame(u = stats::rpois(200, exp(0.5 + 0.3 * x)), x = x)
  fit <- mixture_regression(u ~ x, data, 1L, family = "poisson", seed = 1,
                            constraints = data.frame(class = 1, term = c("(Intercept)", "x"),
                                                     value = c(0.5, 0.3)))
  expect_identical(fit$n_parameters, 0L)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_identical(coefficients$estimate, c(0.5, 0.3))
  expect_true(all(is.na(coefficients$std_error)))
})

# Finding 9 ----------------------------------------------------------------

test_that("a variance fixed at min_variance is not a bound-active estimate", {
  withr::local_seed(9)
  data <- data.frame(a = c(stats::rnorm(150, 0), stats::rnorm(150, 4)),
                     b = c(rep(0, 150), stats::rnorm(150, 4)))
  floor <- quietly(lpa(data, c("a", "b"), 2L, model = "VVI", seed = 1,
                       n_starts = 1L))$min_variance
  rules <- data.frame(class = 1, parameter = "variance", indicator = "b", value = floor)
  fit <- quietly(lpa(data, c("a", "b"), 2L, model = "VVI", constraints = rules, seed = 1,
                     n_starts = 3L))
  expect_identical(fit$variances[1L, "b"], floor)
  expect_false(fit$boundary)
  errors <- sqrt(diag(vcov(fit)))
  expect_true(all(is.finite(errors)))
  expect_no_warning(lpa(data, c("a", "b"), 2L, model = "VVI", constraints = rules, seed = 1,
                        n_starts = 3L, boundary = "exclude"),
                    class = "latents_boundary")
})

# Finding 10 ---------------------------------------------------------------

test_that("a transition null fixing more of the same values is nested", {
  withr::local_seed(10)
  n <- 300L
  first <- sample(1:2, n, TRUE, c(0.7, 0.3))
  moves <- matrix(c(0.7, 0.3, 0.1, 0.9), 2L, byrow = TRUE)
  states <- Reduce(function(previous, occasion) {
    vapply(previous, function(from) sample.int(2L, 1L, prob = moves[from, ]), integer(1))
  }, 2:3, first, accumulate = TRUE)
  state <- as.vector(t(do.call(cbind, states)))
  data <- data.frame(id = rep(seq_len(n), each = 3L), time = rep(1:3, n),
                     y1 = stats::rnorm(3L * n, c(-1, 1)[state], 0.9),
                     y2 = stats::rnorm(3L * n, c(-1, 1)[state], 0.9))
  both <- quietly(lta(data, c("y1", "y2"), "id", 2L, "time", n_starts = 3L, seed = 1L,
                      constraints = data.frame(parameter = "transition", from = 1:2, to = 1:2,
                                               value = c(0.7, 0.9))))
  one <- quietly(lta(data, c("y1", "y2"), "id", 2L, "time", n_starts = 3L, seed = 1L,
                     constraints = data.frame(parameter = "transition", from = 1, to = 1,
                                              value = 0.7)))
  table <- as.data.frame(compare_models(both = both, one = one, test = "lrt"))
  expect_identical(table$lr_df[[2L]], 1L)
  # The reverse is not nested.
  expect_error(compare_models(one = one, both = both, test = "lrt"),
               class = "latents_bad_nesting")
  different <- quietly(lta(data, c("y1", "y2"), "id", 2L, "time", n_starts = 3L, seed = 1L,
                           constraints = data.frame(parameter = "transition", from = 1,
                                                    to = 1, value = 0.6)))
  expect_error(compare_models(both = both, different = different, test = "lrt"),
               class = "latents_bad_nesting")
})

test_that("EEI with a fixed mean is nested in VVI with the same fixed mean", {
  withr::local_seed(11)
  data <- data.frame(a = c(stats::rnorm(150), stats::rnorm(150, 3, 2)),
                     b = c(stats::rnorm(150), stats::rnorm(150, 3)))
  rules <- data.frame(class = 1, parameter = "mean", indicator = "a", value = 0)
  equal <- quietly(lpa(data, c("a", "b"), 2L, model = "EEI", constraints = rules, seed = 1,
                       n_starts = 3L))
  varying <- quietly(lpa(data, c("a", "b"), 2L, model = "VVI", constraints = rules, seed = 1,
                         n_starts = 3L))
  table <- as.data.frame(compare_models(eei = equal, vvi = varying, test = "lrt"))
  expect_identical(table$lr_df[[2L]], 2L)
  # A fixed EEI variance is a fixed variance in every class of the VVI fit.
  shared <- data.frame(class = 1, parameter = "variance", indicator = "b", value = 1)
  every <- data.frame(class = 1:2, parameter = "variance", indicator = "b", value = 1)
  equal <- quietly(lpa(data, c("a", "b"), 2L, model = "EEI", constraints = shared, seed = 1,
                       n_starts = 3L))
  varying <- quietly(lpa(data, c("a", "b"), 2L, model = "VVI", constraints = every, seed = 1,
                         n_starts = 3L))
  expect_s3_class(compare_models(eei = equal, vvi = varying, test = "lrt"),
                  "latents_comparison")
  one_class <- data.frame(class = 1, parameter = "variance", indicator = "b", value = 2)
  varying <- quietly(lpa(data, c("a", "b"), 2L, model = "VVI", constraints = one_class,
                         seed = 1, n_starts = 3L))
  expect_error(compare_models(eei = equal, vvi = varying, test = "lrt"),
               class = "latents_bad_nesting")
})

test_that("a shared direct effect is nested in the same effect varying by class", {
  withr::local_seed(10)
  n <- 400L
  class <- sample(1:2, n, TRUE)
  z <- stats::rnorm(n)
  data <- data.frame(u = stats::rnorm(n, c(0, 3)[class] + 0.5 * z),
                     v = stats::rnorm(n, c(0, 3)[class]), z = z)
  shared <- quietly(lpa(data, c("u", "v"), 2L, direct_effects = "u ~ z", seed = 1,
                        n_starts = 3L))
  varying <- quietly(lpa(data, c("u", "v"), 2L, direct_effects = list("u ~ z" = "varying"),
                         seed = 1, n_starts = 3L))
  table <- as.data.frame(compare_models(shared = shared, varying = varying, test = "lrt"))
  expect_identical(table$lr_df[[2L]], 1L)
  expect_error(compare_models(varying = varying, shared = shared, test = "lrt"),
               class = "latents_bad_nesting")
})

# Finding 11 ---------------------------------------------------------------

test_that("a SQUAREM proposal below the variance floor is never evaluated", {
  parameters <- list(means = matrix(0, 1L, 1L), variances = matrix(0.2, 1L, 1L),
                     profile_probabilities = matrix(1, 1L, 1L))
  accelerator <- .multilpa_accelerator(matrix(stats::qnorm(ppoints(20)), 20L, 1L), parameters,
                                       min_variance = 0.1)
  path <- c("0.2" = 0.15, "0.15" = 0.12)
  evaluated <- numeric()
  evaluate <- function(point) {
    evaluated <<- c(evaluated, point$variances[[1L]])
    list(log_likelihood = -1)
  }
  step <- function(state, expectation) {
    force(expectation)
    current <- state$variances[[1L]]
    following <- path[as.character(current)]
    state$variances[] <- if (is.na(following)) max(current, 0.1) else following
    list(state = state, expectation = list(log_likelihood = -1))
  }
  # 0.20 -> 0.15 -> 0.12 extrapolates to 0.075 at the first steplength.
  invisible(.latents_squarem_cycle(step, parameters, list(log_likelihood = -1), evaluate,
                                   accelerator))
  expect_true(length(evaluated) > 0L)
  expect_true(all(evaluated >= 0.1))
  expect_false(accelerator$valid(within(parameters, variances[] <- 0.075)))
  expect_true(accelerator$valid(within(parameters, variances[] <- 0.1)))
})

# E1 -----------------------------------------------------------------------

design_fits <- function() {
  data <- faithful
  data$stratum <- rep(1:2, length.out = nrow(data))
  data$fraction <- 0.1
  vars <- c("eruptions", "waiting")
  list(
    equal = quietly(lpa(data, vars, 2L, model = "EEI", seed = 1)),
    varying = quietly(lpa(data, vars, 2L, model = "VVI", seed = 1)),
    equal_design = quietly(lpa(data, vars, 2L, model = "EEI", seed = 1, strata = "stratum",
                               fpc = "fraction")),
    varying_design = quietly(lpa(data, vars, 2L, model = "VVI", seed = 1, strata = "stratum",
                                 fpc = "fraction")))
}

test_that("compare_models() tests fits with a sampling design only on one common design", {
  fits <- design_fits()
  expect_error(compare_models(a = fits$equal_design, b = fits$varying_design, test = "lrt"),
               class = "latents_bad_argument")
  expect_error(compare_models(a = fits$equal, b = fits$varying_design, test = "scaled_lrt"),
               class = "latents_incomparable_models")
  expect_error(compare_models(a = fits$equal_design, b = fits$varying, test = "scaled_lrt"),
               class = "latents_incomparable_models")
  scaled <- as.data.frame(compare_models(a = fits$equal_design, b = fits$varying_design,
                                         test = "scaled_lrt"))
  plain <- as.data.frame(compare_models(a = fits$equal, b = fits$varying, test = "scaled_lrt"))
  expect_true(is.finite(scaled$lr_p_value[[2L]]))
  # The design changes the scaling, not the likelihoods.
  expect_identical(scaled$log_likelihood, plain$log_likelihood)
  expect_false(isTRUE(all.equal(scaled$lr_scaling[[2L]], plain$lr_scaling[[2L]])))
})

# E3 -----------------------------------------------------------------------

test_that("polish() keeps a fit's sampling design", {
  fits <- design_fits()
  polished <- quietly(polish(fits$varying_design))
  expect_identical(polished$design, fits$varying_design$design)
  expect_equal(sqrt(diag(vcov(polished))), sqrt(diag(vcov(fits$varying_design))),
               tolerance = 1e-4)
})

# E10 ----------------------------------------------------------------------

test_that("Bayes constants of zero are maximum likelihood for vcov, polish and the LRT", {
  data <- faithful
  vars <- c("eruptions", "waiting")
  ml <- quietly(lpa(data, vars, 2L, model = "VVI", seed = 1))
  equal <- quietly(lpa(data, vars, 2L, model = "EEI", seed = 1))
  zero <- quietly(lpa(data, vars, 2L, model = "VVI", seed = 1,
                      prior = bayes_constants(0, 0, 0)))
  expect_equal(zero$log_likelihood, ml$log_likelihood, tolerance = 1e-10)
  expect_equal(sqrt(diag(vcov(zero))), sqrt(diag(vcov(ml))), tolerance = 1e-5)
  expect_not_lower(quietly(polish(zero)), zero)
  table <- as.data.frame(compare_models(equal = equal, zero = zero, test = "lrt"))
  expect_true(is.finite(table$lr_p_value[[2L]]))
  # Positive constants are still a posterior mode.
  positive <- quietly(lpa(data, vars, 2L, model = "VVI", seed = 1, prior = bayes_constants()))
  expect_error(vcov(positive), class = "latents_unsupported_inference")
  expect_error(polish(positive), class = "latents_bad_argument")
  expect_error(compare_models(equal = equal, positive = positive, test = "lrt"),
               class = "latents_unsupported_prior")
})

test_that("the LRT refuses factor mixture pairs by class instead of failing", {
  set.seed(1)
  d <- data.frame(a = c(rnorm(150), rnorm(150, 2)), b = c(rnorm(150), rnorm(150, 2)),
                  c = c(rnorm(150), rnorm(150, 2)))
  f1 <- fmm(d, c("a", "b", "c"), n_profiles = 2, n_starts = 4)
  f2 <- fmm(d, c("a", "b", "c"), n_profiles = 2, loadings = "varying", n_starts = 4)
  expect_error(compare_models(f1, f2, test = "lrt"), class = "latents_bad_nesting")
  l <- lpa(d, c("a", "b", "c"), n_profiles = 2, n_starts = 4)
  expect_error(compare_models(l, f1, test = "lrt"), class = "latents_bad_nesting")
})

test_that("a transition fit's covariate `design` is not a sampling design", {
  fit <- list(design = list(matrix(1, 2, 1)))
  expect_false(latents:::.latents_has_design(fit))
})
