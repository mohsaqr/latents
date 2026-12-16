# enumerate_regressions() over growth mixtures with numerically integrated
# random effects (non-Gaussian outcomes): the table, the models taken from it,
# the class tree and the bootstrap test.

skip_on_cran()

enumeration_data <- function(n = 70L, seed = 11L) {
  set.seed(seed)
  persons <- data.frame(id = seq_len(n), class = sample(1:2, n, TRUE),
                        effect = stats::rnorm(n, 0, 0.7))
  out <- merge(persons, data.frame(time = 0:3))
  eta <- ifelse(out$class == 1, -1.2 + 0.7 * out$time, 1.2 - 0.5 * out$time) + out$effect
  out$binary <- stats::rbinom(nrow(out), 1L, stats::plogis(eta))
  out$count <- stats::rpois(nrow(out), exp(eta))
  out$category <- findInterval(eta + stats::rlogis(nrow(out)), c(-1, 0.5, 2))
  out$amount <- ifelse(out$binary == 1, exp(eta / 2 + stats::rnorm(nrow(out), 0, 0.4)), 0)
  out
}

enumerate_integrated <- function(formula, family, ..., data = enumeration_data()) {
  quietly(enumerate_regressions(
    formula, data, n_classes = 1:2, family = family, id = "id", class_level = "group",
    random = "intercept", random_covariance = "equal", n_starts = 2, seed = 1, ...),
    # A variance of zero in a small sample is an ordinary estimate here.
    classes = c(.multilpa_expected_warnings, "latents_random_boundary"))
}

test_that("every integrated family is tabulated, with the criteria of its own fits", {
  formulas <- list(binomial = binary ~ time, poisson = count ~ time, ordinal = category ~ time)
  invisible(Map(function(formula, family) {
    grid <- enumerate_integrated(formula, family)
    table <- as.data.frame(grid)
    expect_identical(table$n_classes, 1:2, label = family)
    expect_true(all(is.na(table$note)), label = family)
    # Two classes hold one: the likelihood cannot fall.
    expect_gte(diff(table$log_likelihood), -1e-4)
    k <- table$n_parameters
    expect_equal(table$aic, -2 * table$log_likelihood + 2 * k)
    expect_equal(table$bic, -2 * table$log_likelihood + log(70) * k)
    expect_equal(table$bic_rows, -2 * table$log_likelihood + log(280) * k)
    expect_identical(which(table$best_bic), which.min(table$bic))
    expect_true(all(table$n_best_replicated >= 1L))
  }, formulas, names(formulas)))
})

test_that("a model taken from the grid is the model fitted on its own", {
  data <- enumeration_data()
  grid <- enumerate_integrated(binary ~ time, "binomial", data = data)
  alone <- quietly(mixture_regression(
    binary ~ time, data, n_classes = 1, family = "binomial", id = "id",
    class_level = "group", random = "intercept", random_covariance = "equal",
    n_starts = 2, seed = 1))
  taken <- get_results(grid, "model", n_classes = 1)
  expect_s3_class(taken, "latents_growth_integrated")
  expect_equal(coef(taken), coef(alone), tolerance = 1e-6)
  # The grid fits without a covariance matrix; the model taken has one.
  expect_identical(taken$inference$vcov_type, "observed")
  expect_equal(vcov(taken), vcov(alone), tolerance = 1e-4)
  two <- get_results(grid, "model", n_classes = 2)
  expect_true(all(is.finite(get_results(two, "coefficients")$std_error)))
  expect_output(print(grid), "Lowest BIC")
})

test_that("the class tree and the classification views read the persons' posteriors", {
  skip_if_not_installed("ggplot2")
  grid <- enumerate_integrated(binary ~ time, "binomial")
  tree <- get_results(grid, "tree")
  expect_s3_class(tree, "data.frame")
  expect_gt(nrow(tree), 0L)
  expect_s3_class(plot(grid), "ggplot")
  quality <- latents:::.latents_grid_quality_table(grid)
  posterior <- get_results(grid, "model", n_classes = 2)$evaluation$posterior
  modal <- max.col(posterior, ties.method = "first")
  by_hand <- min(vapply(1:2, function(k) mean(posterior[modal == k, k]), numeric(1)))
  expect_equal(quality$avepp_min[[2L]], by_hand, tolerance = 1e-12)
  expect_true(all(is.na(quality$group_avepp_min)))
})

test_that("the bootstrap test draws from the model with its random effects", {
  # The draws of a regression without random effects must not be used.
  local_mocked_bindings(.mixture_draw = function(...) stop("drawn without random effects"))
  table <- as.data.frame(enumerate_integrated(binary ~ time, "binomial",
                                              bootstrap = 3, bootstrap_starts = 1))
  expect_true(is.na(table$blrt_statistic[[1L]]))
  expect_equal(table$blrt_statistic[[2L]], 2 * diff(table$log_likelihood))
  expect_identical(table$blrt_replicates[[2L]], 3L)
  expect_true(table$blrt_p_value[[2L]] > 0 && table$blrt_p_value[[2L]] <= 1)
})

# The bootstrap columns when every refit raises one condition, and returns the
# model's own one- or two-class fit.
replicates_raising <- function(grid, class) {
  fits <- .subset2(grid, "fits")
  local_mocked_bindings(.mixture_try_fit = function(formula, data, n_classes, ...) {
    warning(warningCondition("raised by a refit", class = class))
    fits[[n_classes]]
  })
  suppressWarnings(
    .mixture_blrt(fits, .subset2(grid, "grid"), 2L, 2L, 1L, list()),
    classes = "latents_failed_replicates")
}

test_that("separation and a zero variance leave a replicate of an integrated model valid", {
  grid <- enumerate_integrated(binary ~ time, "binomial")
  invisible(lapply(c("latents_separation", "latents_random_boundary"), function(class) {
    counted <- replicates_raising(grid, class)
    expect_identical(counted$blrt_replicates, 2L, label = class)
    expect_identical(counted$blrt_p_value, 1, label = class)
  }))
  invisible(lapply(c("latents_quadrature_inaccurate", "latents_unconverged"), function(class) {
    left_out <- replicates_raising(grid, class)
    expect_identical(left_out$blrt_n_invalid, 2L, label = class)
    expect_true(is.na(left_out$blrt_p_value), label = class)
  }))
})

test_that("separation leaves a replicate of a regression without random effects valid", {
  grid <- quietly(enumerate_regressions(score ~ hours, study_hours, n_classes = 1:2,
                                        n_starts = 2, seed = 1))
  counted <- replicates_raising(grid, "latents_separation")
  expect_identical(counted$blrt_replicates, 2L)
  expect_identical(counted$blrt_n_invalid, 0L)
  expect_identical(counted$blrt_p_value, 1)
  # A degenerate random-effect covariance or an unconverged refit still counts
  # as invalid.
  invisible(lapply(c("latents_random_boundary", "latents_unconverged"), function(class) {
    expect_identical(replicates_raising(grid, class)$blrt_n_invalid, 2L, label = class)
  }))
})

test_that("a two-part outcome is tabulated, and its bootstrap refused before any fit", {
  local({
    local_mocked_bindings(.mixture_try_fit = function(...) stop("fitted"))
    expect_error(enumerate_regressions(
      amount ~ time, enumeration_data(), n_classes = 1:2, bootstrap = 2, family = "two_part",
      id = "id", class_level = "group", random = "intercept"),
      "two_part", class = "latents_bad_argument")
  })
  table <- as.data.frame(enumerate_integrated(amount ~ time, "two_part", variance = "equal",
                                              integration_points = 7))
  expect_true(all(is.na(table$note)))
  # The rows of the data, not the stacked rows of the two parts.
  expect_equal(table$bic_rows - table$bic, table$n_parameters * log(280 / 70))
})
