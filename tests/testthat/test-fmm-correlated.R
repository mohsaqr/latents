# fmm(n_factors = list(f1 = ..., f2 = ...)): the factors of a confirmatory
# list are correlated (R/factor-mixture-correlated.R), and
# `factor_variances = "uncorrelated"` fixes the correlations at zero.
# Equivalence with lavaan, OpenMx and Mplus is in
# tests/equivalence/test-fmm-correlated.R.

skip_on_cran()

fc_vars <- paste0("y", 1:6)
fc_pattern <- list(f1 = fc_vars[1:3], f2 = fc_vars[4:6])
fc_truth <- 0.6
fc_simulate <- function(n = 500L, seed = 21L, correlation = fc_truth, share = 0.55) {
  withr::with_seed(seed, {
    profile <- 1L + (stats::runif(n) > share)
    scores <- matrix(stats::rnorm(2L * n), n) %*%
      chol(matrix(c(1, correlation, correlation, 1), 2L))
    loadings <- cbind(c(1, 0.8, 0.7, 0, 0, 0), c(0, 0, 0, 0.9, 0.8, 0.6))
    centres <- rbind(rep(0, 6L), c(3, 2, 2, -2, -1, 0.5))
    stats::setNames(as.data.frame(
      centres[profile, ] + scores %*% t(loadings) +
        matrix(stats::rnorm(6L * n, sd = 0.6), n, 6L)), fc_vars)
  })
}
fc_data <- fc_simulate()
fc_fit <- function(..., data = fc_data, n_starts = 3) {
  fmm(data, fc_vars, n_factors = fc_pattern, n_starts = n_starts, seed = 1, tol = 1e-12,
      max_iter = 10000, ...)
}
fc_default <- fc_fit()

# The mixture log likelihood from the tables alone, with solve() and
# determinant(): no code of the package.
fc_log_likelihood <- function(fit, data = fc_data) {
  table <- function(name) as.data.frame(get_results(fit, name))
  y <- as.matrix(data[fc_vars])
  shares <- table("profile_probabilities")
  terms <- vapply(seq_len(nrow(shares)), function(profile) {
    keep <- function(rows) rows[as.integer(rows$profile) == profile, ]
    loadings <- keep(table("loadings"))
    lambda <- matrix(0, 6L, 2L, dimnames = list(fc_vars, names(fc_pattern)))
    lambda[cbind(loadings$indicator, loadings$factor)] <- loadings$loading
    covariances <- keep(table("factor_covariances"))
    phi <- matrix(0, 2L, 2L, dimnames = list(names(fc_pattern), names(fc_pattern)))
    phi[cbind(covariances$factor, covariances$with)] <- covariances$covariance
    phi[cbind(covariances$with, covariances$factor)] <- covariances$covariance
    unique <- keep(table("unique_variances"))
    sigma <- lambda %*% phi %*% t(lambda) +
      diag(unique$unique_variance[match(fc_vars, unique$indicator)])
    means <- keep(table("profiles"))
    centred <- sweep(y, 2L, means$mean[match(fc_vars, means$indicator)])
    log(shares$probability[profile]) - 0.5 * (
      6 * log(2 * pi) + as.numeric(determinant(sigma)$modulus) +
        rowSums((centred %*% solve(sigma)) * centred))
  }, numeric(nrow(y)))
  largest <- apply(terms, 1L, max)
  sum(largest + log(rowSums(exp(terms - largest))))
}

test_that("a confirmatory list has correlated factors, one correlation for all profiles", {
  expect_identical(fc_default$covariance_structure, "CCUcor-2(1,2,3|4,5,6)")
  # 12 means, 6 loadings, a correlation, 6 unique variances, a proportion.
  expect_identical(as.integer(fc_default$n_parameters), 26L)
  table <- as.data.frame(get_results(fc_default, "factor_covariances"))
  expect_identical(nrow(table), 6L)
  variances <- table$factor == table$with
  expect_identical(table$covariance[variances], rep(1, 4L))
  expect_true(all(is.na(table$standard_error[variances])))
  correlation <- table[!variances, ]
  expect_identical(correlation$covariance[1L], correlation$covariance[2L])
  expect_lt(abs(correlation$covariance[1L] - fc_truth), 4 * correlation$standard_error[1L])
  expect_output(print(fc_default), "factors correlated")
})

test_that("the reported parameters give the reported likelihood and covariances", {
  fits <- c(list(fc_default), list(
    fc_fit(loadings = "varying"), fc_fit(variance_model = "varying"),
    fc_fit(variance_model = "isotropic"), fc_fit(variance_model = "proportional"),
    fc_fit(factor_variances = "varying")))
  invisible(lapply(fits, function(fit) {
    expect_true(fit$converged)
    expect_equal(fc_log_likelihood(fit), fit$log_likelihood, tolerance = 1e-10)
  }))
})

test_that("unit variances and reference loadings are one model", {
  # One profile: the shared and the profile-specific covariance coincide.
  single <- fc_simulate(share = 1)
  one <- fmm(single, fc_vars, n_profiles = 1, n_factors = fc_pattern, n_starts = 1,
             seed = 1, tol = 1e-13, max_iter = 20000)
  reference <- fmm(single, fc_vars, n_profiles = 1, n_factors = fc_pattern, n_starts = 1,
                   factor_variances = "varying", seed = 1, tol = 1e-13, max_iter = 20000)
  expect_equal(one$n_parameters, reference$n_parameters)
  expect_equal(one$log_likelihood, reference$log_likelihood, tolerance = 1e-9)
  expect_equal(get_results(one, "covariances")$covariance,
               get_results(reference, "covariances")$covariance, tolerance = 1e-5)
})

test_that("the models nest: uncorrelated, one correlation, a covariance per profile", {
  uncorrelated <- fc_fit(factor_variances = "uncorrelated")
  varying <- fc_fit(factor_variances = "varying")
  expect_identical(uncorrelated$covariance_structure, "CCU-2(1,2,3|4,5,6)")
  expect_identical(as.integer(uncorrelated$n_parameters), 25L)
  expect_identical(as.integer(varying$n_parameters), 29L)
  expect_gt(fc_default$log_likelihood, uncorrelated$log_likelihood + 10)
  expect_gt(varying$log_likelihood, fc_default$log_likelihood)
  # The implied correlation of indicators of different factors is zero.
  implied <- .multilpa_fitted_blocks(uncorrelated)[[1L]]
  expect_lt(max(abs(implied[1:3, 4:6])), 1e-10)
  expect_output(print(uncorrelated), "factors uncorrelated")
})

test_that("the chart's derivatives are those of the covariances", {
  skip_if_not_installed("numDeriv")
  fits <- list(fc_default, fc_fit(loadings = "varying", variance_model = "equal_volume"))
  invisible(lapply(fits, function(fit) {
    encoded <- .multilpa_chart_encode(fit)
    mapped <- .multilpa_chart_map(encoded$values, encoded$chart, NULL, derivatives = TRUE)
    numeric <- numDeriv::jacobian(function(point) {
      unlist(.multilpa_chart_map(point, encoded$chart, NULL)$sigma)
    }, unname(encoded$values))
    expect_equal(do.call(rbind, mapped$jacobian), numeric, tolerance = 1e-7)
    expect_equal(unlist(mapped$sigma), as.vector(fit$covariances), tolerance = 1e-8)
  }))
})

test_that("the search is monotone and the answer does not depend on scale or sign", {
  # The M-step raises the expected log likelihood of its scatter matrices.
  scatter <- lapply(1:2, function(profile) {
    weight <- fc_default$subject_posteriors[, profile]
    centred <- sweep(as.matrix(fc_data), 2L, as.matrix(fc_default$means)[profile, ])
    crossprod(centred * weight, centred)
  })
  weights <- colSums(fc_default$subject_posteriors)
  objective <- function(covariances) {
    -0.5 * sum(vapply(1:2, function(profile) {
      weights[profile] * as.numeric(determinant(covariances[, , profile])$modulus) +
        sum(solve(covariances[, , profile]) * scatter[[profile]])
    }, numeric(1)))
  }
  path <- vapply(1:15, function(steps) objective(.latents_correlated_maximize(
    scatter, weights, "UCUcor-2(1,2,3|4,5,6)", 1e-6, steps = steps)$covariances), numeric(1))
  expect_true(all(diff(path) > -1e-9))
  expect_gt(path[15L], path[1L])
  factors <- c(2, 0.5, 10, 1, 3, 0.1)
  scaled <- fc_fit(data = sweep(fc_data, 2L, factors, "*"))
  expect_equal(scaled$log_likelihood, fc_default$log_likelihood - 500 * sum(log(factors)),
               tolerance = 1e-8)
  expect_equal(get_results(scaled, "factor_covariances")$covariance,
               get_results(fc_default, "factor_covariances")$covariance, tolerance = 1e-5)
  # Reversing the second factor's indicators reverses the correlation only.
  reversed <- fc_fit(data = transform(fc_data, y4 = -y4, y5 = -y5, y6 = -y6))
  expect_equal(reversed$log_likelihood, fc_default$log_likelihood, tolerance = 1e-9)
  expect_equal(abs(get_results(reversed, "factor_covariances")$covariance),
               abs(get_results(fc_default, "factor_covariances")$covariance), tolerance = 1e-5)
})

test_that("factor scores and standardized estimates use the correlation", {
  posterior <- as.matrix(fc_default$subject_posteriors)
  sigma <- .multilpa_fitted_blocks(fc_default)
  scores <- lapply(1:2, function(profile) {
    lambda <- fc_default$loadings[, , profile]
    phi <- fc_default$factor_covariances[, , profile]
    centred <- sweep(as.matrix(fc_data), 2L, as.matrix(fc_default$means)[profile, ])
    centred %*% solve(sigma[[profile]], lambda %*% phi)
  })
  expected <- scores[[1L]] * posterior[, 1L] + scores[[2L]] * posterior[, 2L]
  table <- as.data.frame(get_results(fc_default, "factor_scores"))
  ours <- vapply(names(fc_pattern), function(name) table$score[table$factor == name],
                 numeric(500))
  expect_equal(unname(ours), unname(expected), tolerance = 1e-8)
  r_squared <- as.data.frame(get_results(fc_default, "r_squared"))
  expect_true(all(r_squared$r_squared > 0 & r_squared$r_squared < 1))
})

test_that("covariates keep the factors correlated", {
  skip_if_not_installed("numDeriv")
  covariate <- withr::with_seed(8, stats::rnorm(500))
  data <- transform(fc_data, x = covariate, z = covariate + rev(covariate))
  # Neither covariate matters: the fit nests the plain one, by a little.
  fit <- fmm(data, fc_vars, n_factors = fc_pattern, profile_covariates = "z",
             direct_effects = "y1 ~ x", n_starts = 4, seed = 1)
  expect_identical(fit$n_parameters, 28L)
  gain <- fit$log_likelihood - fc_default$log_likelihood
  expect_gt(gain, 0)
  expect_lt(gain, 12)
  point <- coef(fit) + 0.02
  analytic <- .fms_evaluate(point, fit$spec, fit$frame, scores = TRUE)
  numeric <- numDeriv::grad(function(value) {
    .fms_evaluate(value, fit$spec, fit$frame, gradient = FALSE)$log_likelihood
  }, point)
  expect_equal(analytic$gradient, numeric, tolerance = 1e-6)
  expect_equal(colSums(analytic$scores), analytic$gradient, tolerance = 1e-10)
})

test_that("one factor in a list and exploratory factors are what they were", {
  # A list with one factor and a number give the same structure, without a
  # correlation; the code, count and likelihood do not depend on the change.
  named <- fmm(fc_data, fc_vars, n_factors = list(g = fc_vars), n_starts = 2, seed = 1)
  counted <- fmm(fc_data, fc_vars, n_factors = 1, n_starts = 2, seed = 1)
  two <- fmm(fc_data, fc_vars, n_factors = 2, n_starts = 2, seed = 1)
  expect_false(any(grepl("cor", c(named$covariance_structure, counted$covariance_structure,
                                  two$covariance_structure))))
  expect_identical(as.integer(named$n_parameters), 25L)
  expect_identical(as.integer(two$n_parameters), 30L)
  expect_null(two$factor_covariances)
  expect_equal(named$log_likelihood, counted$log_likelihood, tolerance = 1e-8)
})

test_that("the uncorrelated model is refused where it is no model of its own", {
  refused <- function(...) {
    expect_error(fmm(fc_data, fc_vars, factor_variances = "uncorrelated", ...),
                 class = "latents_bad_argument")
  }
  refused(n_factors = 1)
  refused(n_factors = 2)
  refused(n_factors = list(f1 = fc_vars))
  refused(n_factors = fc_pattern, intercepts = "equal")
  expect_error(fmm(fc_data, fc_vars, n_factors = 2, factor_variances = "uncorrelated"),
               "depend on its rotation")
})

test_that("the refits and verbs keep the correlated model", {
  boot <- parameter_inference(fc_default, method = "bootstrap", iter = 5, seed = 1)
  expect_s3_class(boot, "data.frame")
  expect_true(any(is.finite(boot$standard_error)))
  arguments <- .latents_fmm_refit_arguments(fc_default)
  expect_identical(arguments$factor_variances, "equal")
  grid <- enumerate_fmm(fc_data, fc_vars, n_profiles = 2, n_factors = fc_pattern,
                        model = c("CCU", "UUU"), n_starts = 2, seed = 1)
  expect_true(all(grepl("cor-2", get_candidates(grid)$model)))
})

test_that("uncorrelated confirmatory factors are not rotated, and fit without a rotation", {
  expect_error(fc_fit(factor_variances = "uncorrelated", rotation = "geomin"),
               class = "latents_bad_argument")
  plain <- fc_fit(factor_variances = "uncorrelated")
  expect_true(is.finite(plain$log_likelihood))
})

test_that("a factor of two indicators that no other factor is correlated with is refused", {
  # Two loadings and two unique variances, four parameters, for the two
  # variances and the one covariance of the pair: one direction is free.
  data <- withr::with_seed(9, {
    n <- 300L
    first <- stats::rnorm(n)
    second <- stats::rnorm(n)
    values <- cbind(outer(first, c(0.9, 0.7)), outer(second, c(0.8, 0.7, 0.6, 0.9))) +
      matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
    stats::setNames(as.data.frame(values), paste0("y", 1:6))
  })
  vars <- paste0("y", 1:6)
  sets <- list(pair = vars[1:2], rest = vars[3:6])
  isolated <- function(...) {
    fmm(data, vars, n_factors = sets, factor_variances = "uncorrelated", n_starts = 2,
        seed = 1, ...)
  }
  expect_error(isolated(n_profiles = 1), class = "latents_unidentified")
  expect_error(isolated(n_profiles = 1), "`y1` and `y2`")
  expect_error(isolated(n_profiles = 2), class = "latents_unidentified")
  expect_error(isolated(n_profiles = 2, loadings = "varying", variance_model = "varying"),
               class = "latents_unidentified")
  # Correlated with the other factor, the pair is identified through it.
  expect_no_error(quietly(fmm(data, vars, 1, n_factors = sets, n_starts = 2, seed = 1)))
  # One unique variance for every indicator is identified by the other
  # factor's indicators, and the pair's two loadings by what is left.
  expect_no_error(quietly(isolated(n_profiles = 1, variance_model = "isotropic")))
  # enumerate_fmm() keeps the candidate's row, with the reason.
  grid <- quietly(enumerate_fmm(data, vars, n_profiles = 1, n_factors = sets,
                                factor_variances = "uncorrelated", n_starts = 2, seed = 1))
  expect_match(as.data.frame(grid)$error, "not identified")
})

test_that("the rank of the implied covariances tells identified patterns from others", {
  identified <- function(structure, k, d) {
    is.null(.latents_pattern_free_directions(structure, k, d))
  }
  # Two indicators a factor: identified when the factors are correlated.
  expect_true(identified("CCUcor-2(1,2|3,4)", 1L, 4L))
  expect_true(identified("UUUcor-3(1,2|3,4|5,6)", 2L, 6L))
  expect_false(identified("CCU-2(1,2|3,4)", 1L, 4L))
  expect_false(identified("UUU-2(1,2|3,4,5)", 2L, 5L))
  expect_false(identified("CUU-2(1,2|3,4,5)", 3L, 5L))
  # Three indicators a factor are identified without a correlation.
  expect_true(identified("CCU-2(1,2,3|4,5,6)", 1L, 6L))
  expect_true(identified("UUU-2(1,2,3|4,5,6)", 2L, 6L))
  # A pair that shares an indicator with the other factor has the free
  # direction all the same.
  expect_false(identified("CCU-2(1,2|3,4,5,2)", 1L, 5L))
  # One unique variance for every indicator, and unique variances in one
  # proportion across two profiles, are identified by the other indicators.
  expect_true(identified("CCC-2(1,2|3,4,5)", 1L, 5L))
  expect_true(identified("CCUU-2(1,2|3,4,5)", 2L, 5L))
  expect_false(identified("CCUU-2(1,2|3,4,5)", 1L, 5L))
  # The pair of the free direction is named.
  expect_identical(.latents_pattern_free_directions("CCU-3(1,2|3,4,5|6,7)", 1L, 7L),
                   list(1:2, 6:7))
})
