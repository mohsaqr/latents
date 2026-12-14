# get_transition_checks(): model checks of a transition fit (LTA-19).
# Design and tolerances: equivalence/lta-structure-checks/README.md.

check_data <- structure_simulate(20261214, structure_transition("symmetric"))
check_fit <- structure_fit(check_data)
check_matrix <- matrix(check_fit$transition_probabilities[, , 1L], 3L)

test_that("the stationary distribution is the leading left eigenvector", {
  stationary <- get_transition_checks(check_fit, what = "stationary")
  expect_named(stationary, c("profile", "stationary", "initial"))
  vector <- Re(eigen(t(check_matrix))$vectors[, 1L])
  expect_equal(stationary$stationary, vector / sum(vector), tolerance = 1e-10)
  expect_equal(as.vector(stationary$stationary %*% check_matrix), stationary$stationary,
               tolerance = 1e-10)
  expect_equal(stationary$initial, as.vector(check_fit$initial_probabilities[1L, ]),
               tolerance = 1e-12)
  # A symmetric matrix is doubly stochastic: its stationary distribution is uniform.
  symmetric <- structure_fit(check_data, transition_structure = "symmetric")
  expect_equal(get_transition_checks(symmetric, what = "stationary")$stationary,
               rep(1 / 3, 3L), tolerance = 1e-8)
})

test_that("observed and expected moves are the hand count of modal profiles", {
  cells <- get_transition_checks(check_fit)
  expect_named(cells, c("from", "to", "observed", "expected", "probability", "residual"))
  # Rows of the simulated data are in unit and occasion order.
  modal <- matrix(max.col(as.matrix(check_fit$subject_posteriors), ties.method = "first"),
                  ncol = 5L, byrow = TRUE)
  observed <- table(factor(modal[, -5L], 1:3), factor(modal[, -1L], 1:3))
  expected <- rowSums(observed) * check_matrix
  expect_equal(cells$observed, as.vector(t(observed)), tolerance = 1e-10)
  expect_equal(cells$expected, as.vector(t(expected)), tolerance = 1e-10)
  expect_identical(sum(cells$observed), 300 * 4)
  statistic <- get_transition_checks(check_fit, what = "fit_statistic")
  expect_equal(statistic$chi_square, sum((observed - expected)^2 / expected),
               tolerance = 1e-10)
  expect_equal(statistic$g_square,
               2 * sum((observed * log(observed / expected))[observed > 0]),
               tolerance = 1e-10)
  # A free matrix has no degrees of freedom and no test.
  expect_identical(statistic$df, 0L)
  expect_true(is.na(statistic$p_chi_square))
  symmetric <- structure_fit(check_data, transition_structure = "symmetric")
  restricted <- get_transition_checks(symmetric, what = "fit_statistic")
  expect_identical(restricted$df, 3L)
  expect_equal(restricted$p_chi_square,
               stats::pchisq(restricted$chi_square, 3, lower.tail = FALSE), tolerance = 1e-12)
})

test_that("pseudo-residuals equal a hand forward-backward computation", {
  residuals <- get_transition_checks(check_fit, what = "pseudo_residuals")
  expect_named(residuals, c("group", "time", "indicator", "value", "uniform", "normal"))
  expect_identical(nrow(residuals), 300L * 5L * 2L)
  deviations <- sqrt(matrix(check_fit$variances, 3L))
  means <- matrix(check_fit$means, 3L)
  initial <- as.vector(check_fit$initial_probabilities[1L, ])
  largest <- vapply(1:2, function(j) {
    by_hand <- structure_pseudo_residuals(check_data, means, deviations, initial,
                                          check_matrix, j)
    package <- subset(residuals, indicator == c("y1", "y2")[[j]])
    package <- package[order(as.integer(package$group), package$time), ]
    expect_identical(as.integer(package$group), check_data$id)
    expect_identical(package$value, check_data[[c("y1", "y2")[[j]]]])
    max(abs(matrix(package$uniform, ncol = 5L, byrow = TRUE) - by_hand))
  }, numeric(1L))
  expect_lte(max(largest), 1e-8)
  expect_equal(residuals$normal, stats::qnorm(residuals$uniform), tolerance = 1e-12)
})

test_that("pseudo-residuals are standard normal under the generating model", {
  residuals <- get_transition_checks(check_fit, what = "pseudo_residuals")
  # Loose stated level of the kit: 0.001, one fixed seed.
  p_values <- vapply(c("y1", "y2"), function(name) {
    stats::ks.test(subset(residuals, indicator == name)$normal, "pnorm")$p.value
  }, numeric(1L))
  expect_true(all(p_values > 0.001))
  # A wrong measurement model shows: the same check on data whose first
  # indicator is skewed is rejected.
  set.seed(3)
  skewed <- transform(check_data, y1 = y1 + 2 * stats::rexp(length(y1)))
  wrong <- get_transition_checks(structure_fit(skewed), what = "pseudo_residuals")
  expect_lt(stats::ks.test(subset(wrong, indicator == "y1")$normal, "pnorm")$p.value, 0.001)
})

test_that("a missing value has a missing residual and the rest are kept", {
  holed <- check_data
  holed$y1[c(3L, 700L)] <- NA
  fit <- structure_fit(holed, missing = "fiml")
  residuals <- get_transition_checks(fit, what = "pseudo_residuals")
  expect_identical(sum(is.na(residuals$uniform)), 2L)
  expect_true(all(is.na(subset(residuals, is.na(value))$uniform)))
})

test_that("checks are refused by class where they are not defined", {
  expect_error(get_transition_checks(list()), class = "latents_not_a_fit")
  expect_error(get_transition_checks(check_fit, what = "residuals"),
               class = "latents_bad_argument")
  occasion <- structure_fit(check_data, transitions = "occasion")
  expect_error(get_transition_checks(occasion), class = "latents_bad_argument")
  full <- structure_fit(check_data, covariance_model = "full")
  expect_error(get_transition_checks(full, what = "pseudo_residuals"),
               class = "latents_bad_argument")
  expect_error(.lta_stationary(diag(2)), class = "latents_bad_argument")
})
