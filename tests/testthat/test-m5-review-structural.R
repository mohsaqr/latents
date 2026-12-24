# Regression tests of the review of the structural factor mixtures
# (fmm(profile_covariates =, factor_regressions =, direct_effects =) and the
# factor-score and standardized tables): one or more per finding, numbered as
# in the review.

skip_on_cran()

rs_rows <- function(n = 400L, seed = 11L) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    y[, 3L] <- y[, 3L] + 0.4 * w
    data <- data.frame(y, x = x, w = w)
    names(data)[1:5] <- paste0("y", 1:5)
    data
  })
}
rs_vars <- paste0("y", 1:5)
rs_data <- rs_rows()
rs_fit <- fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal",
              profile_covariates = "x", factor_regressions = "factor_1 ~ w",
              direct_effects = "y3 ~ w", n_starts = 6, seed = 1)
rs_plain <- fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal",
                factor_variances = "varying", n_starts = 4, seed = 1, tol = 1e-12,
                max_iter = 5000)
# Two factors of three indicators, the second regressed on the first.
rs_two <- withr::with_seed(3, {
  n <- 500L
  x <- stats::rnorm(n)
  a <- 0.6 * x + stats::rnorm(n)
  b <- 0.5 * a + 0.3 * x + stats::rnorm(n, sd = 0.8)
  y <- cbind(outer(a, c(1, 0.8, 0.7)), outer(b, c(1, 0.9, 0.6))) +
    matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
  data <- data.frame(y, x = x)
  names(data)[1:6] <- paste0("y", 1:6)
  data
})
rs_six <- paste0("y", 1:6)
rs_slopes <- function(fit) get_results(fit, "factor_regressions")

# 1 ---------------------------------------------------------------------------
test_that("1: effects of opposite sign in two profiles are found from the structural starts", {
  # Each row twice, with the covariate's sign reversed: no factor mixture
  # without the covariate shows the two profiles, whose slopes are 3 and -3.
  paired <- withr::with_seed(101, {
    m <- 200L
    x <- abs(stats::rnorm(m)) + 0.5
    f <- 3 * x * rep(c(1, -1), length.out = m) + stats::rnorm(m)
    y <- outer(f, c(1, 0.8, 0.7, 0.9)) + matrix(stats::rnorm(m * 4L, sd = 0.6), m, 4L)
    data <- data.frame(rbind(y, y), x = c(x, -x))
    names(data)[1:4] <- paste0("y", 1:4)
    data
  })
  fit <- fmm(paired, paste0("y", 1:4), n_profiles = 2, intercepts = "equal",
             factor_regressions = list("factor_1 ~ x" = "varying"), n_starts = 12, seed = 1)
  # The maximum reached from slopes of 3 and -3.
  problem <- .fms_problem(fit$spec, fit$frame)
  informed <- coef(fit)
  informed[grepl("^factor_regression", names(informed))] <- c(3, -3)
  reference <- .fms_search(.fms_phi(informed, problem), problem, 2000L)
  expect_equal(reference$log_likelihood, -2066.778, tolerance = 1e-6)
  expect_equal(fit$log_likelihood, reference$log_likelihood, tolerance = 1e-8)
  expect_true(fit$converged)
  expect_equal(sort(rs_slopes(fit)$estimate), c(-3.0953, 3.0953), tolerance = 1e-4)
  # The starts are of different kinds, and the replication is counted among
  # them as it happened: the factor mixture's own solution stays 271 below.
  starts <- get_results(fit, "starts")
  expect_identical(starts$kind, c("fmm", "posterior", "partition", "draws"))
  expect_lt(starts$log_likelihood[1L], fit$log_likelihood - 200)
  expect_identical(fit$n_best_replicated,
                   sum(starts$log_likelihood >= fit$log_likelihood - 1e-4))
  expect_lt(fit$n_best_replicated, nrow(starts))
})

# 2 ---------------------------------------------------------------------------
test_that("2: the units and the origin of a covariate change only what they must", {
  fit <- function(data) {
    fmm(data, rs_vars, n_profiles = 1, intercepts = "equal",
        factor_regressions = "factor_1 ~ w", n_starts = 1, seed = 1)
  }
  base <- fit(rs_data)
  changed <- function(scale, shift) {
    data <- rs_data
    data$w <- data$w * scale + shift
    fit(data)
  }
  tiny <- changed(1e-8, 0)
  expect_true(tiny$converged)
  expect_equal(tiny$log_likelihood, base$log_likelihood, tolerance = 1e-10)
  expect_equal(rs_slopes(tiny)$estimate * 1e-8, rs_slopes(base)$estimate, tolerance = 1e-7)
  expect_equal(rs_slopes(tiny)$standard_error * 1e-8, rs_slopes(base)$standard_error,
               tolerance = 1e-6)
  expect_equal(get_results(tiny, "loadings"), get_results(base, "loadings"), tolerance = 1e-6)
  # A covariate that varies is not constant because it is small or far from zero.
  smaller <- changed(1e-9, 0)
  expect_equal(smaller$log_likelihood, base$log_likelihood, tolerance = 1e-10)
  far <- changed(1, 1e6)
  expect_true(far$converged)
  expect_equal(far$log_likelihood, base$log_likelihood, tolerance = 1e-9)
  expect_equal(rs_slopes(far)$estimate, rs_slopes(base)$estimate, tolerance = 1e-7)
  expect_equal(rs_slopes(far)$standard_error, rs_slopes(base)$standard_error, tolerance = 1e-6)
  # A factor's origin is at covariate zero: its scores move by slope x shift.
  expect_equal(get_results(far, "factor_scores")$score - rs_slopes(far)$estimate * 1e6,
               get_results(base, "factor_scores")$score, tolerance = 1e-6)
  expect_true(changed(1, 1e10)$converged)
  constant <- rs_data
  constant$w <- 1e10
  expect_error(fit(constant), class = "latents_bad_data")
  # The stopping rule has no units: the scaled score is the same.
  expect_lt(tiny$score, 1e-8)
  expect_lt(far$score, 1e-8)
})

test_that("2: the search coordinates are the model on standardized covariates", {
  problem <- .fms_problem(rs_fit$spec, rs_fit$frame)
  expect_equal(unname(colMeans(problem$frame$x)), 0, tolerance = 1e-12)
  expect_equal(unname(colMeans(problem$frame$x^2)), 1, tolerance = 1e-12)
  expect_equal(crossprod(problem$frame$z1) / 400, diag(2), tolerance = 1e-12,
               ignore_attr = TRUE)
  # The two vectors are the same model: the likelihood, and back.
  there <- .fms_at(rs_fit$phi, problem, gradient = FALSE)$log_likelihood
  here <- .fms_evaluate(coef(rs_fit), rs_fit$spec, rs_fit$frame, gradient = FALSE)$log_likelihood
  expect_equal(there, here, tolerance = 1e-12)
  expect_equal(.fms_theta(.fms_phi(coef(rs_fit) + 0.1, problem), problem), coef(rs_fit) + 0.1,
               tolerance = 1e-12)
})

# 3 ---------------------------------------------------------------------------
test_that("3: the information is the curvature at the oriented estimate", {
  fit <- fmm(rs_data, rs_vars, n_profiles = 2, loadings = "equal", profile_covariates = "x",
             factor_regressions = "factor_1 ~ w", n_starts = 6, seed = 1)
  expect_identical(fit$spec$psi, "one")
  problem <- .fms_problem(fit$spec, fit$frame)
  # The same maximum with the factor's sign reversed, as a search can end.
  parts <- .fms_unpack(coef(fit), fit$spec)
  reflected <- .fms_pack(lapply(parts$profiles, function(part) {
    part$lambda <- -part$lambda
    part$alpha <- -part$alpha
    part$gamma <- -part$gamma
    part
  }), parts$logit, fit$spec)
  expect_equal(.fms_evaluate(reflected, fit$spec, fit$frame)$log_likelihood,
               fit$log_likelihood, tolerance = 1e-10)
  expect_gt(max(abs(reflected - coef(fit))), 0.5)
  polished <- .fms_polish(list(phi = .fms_phi(reflected, problem), boundary = FALSE,
                               extreme = FALSE), problem, 1e-8)
  expect_equal(polished$phi, fit$phi, tolerance = 1e-8)
  expect_equal(polished$information, fit$information, tolerance = 1e-6)
  expect_equal(fit$information, -.fms_hessian(fit$phi, problem), tolerance = 1e-6)
  # The reflected point's curvature is another matrix: the one reported before.
  expect_gt(max(abs(-.fms_hessian(.fms_phi(reflected, problem), problem) - fit$information)), 1)
})

# 4, 5, 6 ---------------------------------------------------------------------
test_that("4: direct effects on every indicator of a factor are identified through another factor", {
  factors <- list(a = rs_six[1:3], b = rs_six[4:6])
  fit <- fmm(rs_two, rs_six, n_profiles = 1, n_factors = factors, intercepts = "equal",
             factor_regressions = c("a ~ x", "b ~ a"),
             direct_effects = paste(rs_six[1:3], "~ x"), n_starts = 1, seed = 1)
  expect_true(fit$converged)
  expect_true(fit$identified)
  expect_gt(fit$smallest_eigenvalue, 1e-4)
  expect_true(all(is.finite(rs_slopes(fit)$standard_error)))
  expect_true(all(is.finite(get_results(fit, "direct_effects")$standard_error)))
})

test_that("4, 5: a model no data identify is refused by the rank of its moments", {
  # Both factors on x, and the only indicator without a direct effect loads
  # on both: the two slopes move one number.
  crossed <- list(a = rs_six[1:3], b = rs_six[c(4, 5, 6, 3)])
  expect_error(
    fmm(rs_two, rs_six, n_profiles = 1, n_factors = crossed, intercepts = "equal",
        factor_regressions = c("a ~ x", "b ~ x"),
        direct_effects = paste(rs_six[c(1, 2, 4, 5, 6)], "~ x"), n_starts = 1, seed = 1),
    class = "latents_unidentified")
  # Factor variances of zero: the regression among the factors is absorbed
  # by the profiles' factor means.
  classes <- withr::with_seed(8, {
    n <- 300L
    class <- sample(3L, n, replace = TRUE)
    y <- cbind(outer(c(0, 2, 4)[class], c(1, 0.8, 0.7)), outer(c(0, 1, 3)[class], c(1, 0.9, 0.6))) +
      matrix(stats::rnorm(n * 6L, sd = 0.7), n, 6L)
    stats::setNames(data.frame(y), rs_six)
  })
  expect_error(
    fmm(classes, rs_six, n_profiles = 3, n_factors = list(a = rs_six[1:3], b = rs_six[4:6]),
        intercepts = "equal", factor_variances = "zero", factor_regressions = "b ~ a",
        n_starts = 3, seed = 1),
    class = "latents_unidentified")
  # The rule itself, on specifications.
  spec <- function(regressions, direct) {
    factor <- .latents_factor_structure("FMM2-2(1,2,3|4,5,6)")
    .fms_spec(factor, rs_six, c("a", "b"), 1L, "x", character(),
              .fms_parse_terms(regressions, "factor_regressions"),
              .fms_parse_terms(direct, "direct_effects"), 1e-6)
  }
  expect_silent(.fms_check_identified(spec(c("a ~ x", "b ~ a"), paste(rs_six[1:3], "~ x"))))
  expect_silent(.fms_check_identified(spec(c("a ~ x", "b ~ x"), paste(rs_six[1:2], "~ x"))))
  expect_error(.fms_check_identified(spec("a ~ x", paste(rs_six[1:3], "~ x"))),
               class = "latents_unidentified")
  expect_error(.fms_check_identified(spec(c("a ~ x", "b ~ a"), paste(rs_six, "~ x"))),
               class = "latents_unidentified")
})

test_that("5: a fit that is not identified at its estimate says so and has no Wald inference", {
  singular <- matrix(c(4, 2, 2, 1), 2L)
  expect_false(.fms_information_state(singular)$identified)
  expect_false(.fms_information_state(-diag(2))$identified)
  expect_false(.fms_information_state(matrix(c(1, NA, NA, 1), 2L))$identified)
  # The verdict has no units: a coordinate in another scale changes nothing.
  regular <- matrix(c(2, 0.5, 0.5, 1), 2L)
  rescaled <- regular * tcrossprod(c(1e-8, 1e6))
  expect_true(.fms_information_state(rescaled)$identified)
  expect_equal(.fms_information_state(rescaled)$smallest,
               .fms_information_state(regular)$smallest, tolerance = 1e-10)
  expect_equal(.fms_information_state(rescaled)$inverse,
               solve(regular) / tcrossprod(c(1e-8, 1e6)), tolerance = 1e-10)
  flat <- rs_fit
  flat$identified <- FALSE
  flat$information <- NULL
  flat$smallest_eigenvalue <- 1e-12
  expect_warning(.fms_warn(flat), class = "latents_unidentified")
  expect_error(vcov(flat), class = "latents_boundary_fit")
  expect_true(all(is.na(get_results(flat, "coefficients")$standard_error)))
  expect_true(all(is.na(get_results(flat, "standardized")$standard_error)))
  expect_false(get_results(flat, "fit")$identified)
  expect_output(print(flat), "not identified at the estimate")
  expect_true(rs_fit$identified)
  expect_true(get_results(rs_fit, "fit")$identified)
})

test_that("5: a profile separated by a membership covariate is a boundary with its warning", {
  separated <- withr::with_seed(9, {
    n <- 400L
    z <- rep(0:1, each = n / 2L)
    f <- 3 * z + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9)) + matrix(stats::rnorm(n * 4L, sd = 0.5), n, 4L) + 4 * z
    data <- data.frame(y, z = z)
    names(data)[1:4] <- paste0("y", 1:4)
    data
  })
  expect_warning(
    fit <- fmm(separated, paste0("y", 1:4), n_profiles = 2, profile_covariates = "z",
               n_starts = 6, seed = 1),
    class = "latents_extreme_coefficients")
  expect_true(fit$boundary)
  expect_true(fit$extreme_logits)
  # The other parameters are at their maximum, and have their errors.
  expect_true(fit$converged)
  coefficients <- get_results(fit, "coefficients")
  expect_identical(is.na(coefficients$standard_error), coefficients$boundary)
  expect_true(all(startsWith(coefficients$parameter[coefficients$boundary], "logit")))
  expect_identical(nrow(get_results(fit, "factor_scores")), 400L)
})

test_that("6: collinear covariates are refused before the search", {
  collinear <- rs_data
  collinear$w2 <- 2 * collinear$w
  for (intercepts in c("equal", "varying")) {
    expect_error(
      fmm(collinear, rs_vars, n_profiles = 1, intercepts = intercepts,
          factor_regressions = "factor_1 ~ w + w2", n_starts = 1, seed = 1),
      class = "latents_bad_covariate")
  }
  collinear$x2 <- collinear$x * 1e-6 + 5
  expect_error(
    fmm(collinear, rs_vars, n_profiles = 2, intercepts = "equal",
        profile_covariates = c("x", "x2"), n_starts = 3, seed = 1),
    class = "latents_bad_covariate")
})

# 7 ---------------------------------------------------------------------------
test_that("7: the scores of the rows are the derivatives of their log likelihoods", {
  skip_if_not_installed("numDeriv")
  factor <- .latents_factor_structure("FMM2-2(1,2,3|4,5,6)")
  regressions <- .fms_parse_terms(list("b ~ a" = "varying", "a ~ x" = "equal", "b ~ x" = "varying"),
                                  "factor_regressions")
  direct <- .fms_parse_terms(list("y2 ~ x" = "varying"), "direct_effects")
  spec <- .fms_spec(factor, rs_six, c("a", "b"), 2L, "x", "z", regressions, direct, 1e-6)
  withr::local_seed(5)
  y <- matrix(stats::rnorm(60L * 6L), 60L, 6L)
  y[sample(length(y), 40L)] <- NA
  y[rowSums(!is.na(y)) == 0L, 1L] <- 0
  frame <- .fms_data(y, matrix(stats::rnorm(60L), 60L, 1L), matrix(stats::rnorm(60L), 60L, 1L))
  theta <- stats::setNames(stats::rnorm(spec$n, sd = 0.3), spec$names)
  found <- .fms_evaluate(theta, spec, frame, scores = TRUE)
  rows <- c(1L, 2L, 17L, 44L, 60L)
  numeric <- numDeriv::jacobian(function(point) {
    .fms_evaluate(point, spec, frame, gradient = FALSE)$row_log_likelihood[rows]
  }, theta)
  expect_equal(unname(found$scores[rows, ]), numeric, tolerance = 1e-6)
  expect_equal(colSums(found$scores), unname(found$gradient), tolerance = 1e-10)
})

test_that("7: row scores of 200 indicators need no matrix in the squared number of indicators", {
  # Before, a dense identity of dimension d + d px + d^2 = 40400 (12.2 GiB).
  d <- 200L
  vars <- sprintf("v%03d", seq_len(d))
  factor <- .latents_factor_structure(sprintf("FMM2-1(%s)", paste(seq_len(d), collapse = ",")))
  spec <- .fms_spec(factor, vars, "f", 1L, "x", character(),
                    .fms_parse_terms("f ~ x", "factor_regressions"),
                    .fms_parse_terms(character(), "direct_effects"), 1e-6)
  withr::local_seed(2)
  n <- 30L
  x <- matrix(stats::rnorm(n), n, 1L)
  y <- outer(0.5 * x[, 1L] + stats::rnorm(n), stats::runif(d, 0.5, 1)) +
    matrix(stats::rnorm(n * d), n, d)
  frame <- .fms_data(y, x, matrix(0, n, 0L))
  theta <- stats::setNames(stats::rnorm(spec$n, sd = 0.1), spec$names)
  found <- .fms_evaluate(theta, spec, frame, scores = TRUE)
  expect_identical(dim(found$scores), c(n, spec$n))
  expect_equal(colSums(found$scores), unname(found$gradient), tolerance = 1e-8)
  at <- c(1L, 200L, 201L, 399L, 400L, spec$n)
  step <- 1e-6
  numeric <- vapply(at, function(coordinate) {
    move <- replace(numeric(spec$n), coordinate, step)
    (.fms_evaluate(theta + move, spec, frame, gradient = FALSE)$row_log_likelihood -
       .fms_evaluate(theta - move, spec, frame, gradient = FALSE)$row_log_likelihood) / (2 * step)
  }, numeric(n))
  expect_equal(found$scores[, at], numeric, tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("7: a fit holds no row scores; the sandwich computes them", {
  expect_null(rs_fit$row_scores)
  problem <- .fms_problem(rs_fit$spec, rs_fit$frame)
  scores <- .fms_at(rs_fit$phi, problem, gradient = FALSE, scores = TRUE)$scores
  bread <- solve(rs_fit$information)
  jacobian <- .inference_numeric_jacobian(
    function(phi) .fms_theta(phi, problem), rs_fit$phi)
  expect_equal(vcov(rs_fit, type = "robust"),
               jacobian %*% bread %*% crossprod(scores) %*% bread %*% t(jacobian),
               tolerance = 1e-6, ignore_attr = TRUE)
})

# 8 ---------------------------------------------------------------------------
test_that("8: exogenous factors covary as they do without regressions", {
  three <- withr::with_seed(4, {
    n <- 400L
    ab <- matrix(stats::rnorm(n * 2L), n, 2L) %*% chol(matrix(c(1, 0.8, 0.8, 1), 2L))
    third <- 0.5 * ab[, 1L] + stats::rnorm(n, sd = 0.7)
    y <- cbind(outer(ab[, 1L], c(1, 0.8, 0.7)), outer(ab[, 2L], c(1, 0.9, 0.6)),
               outer(third, c(1, 0.7, 0.8))) + matrix(stats::rnorm(n * 9L, sd = 0.6), n, 9L)
    stats::setNames(data.frame(y), paste0("y", 1:9))
  })
  vars <- names(three)
  factors <- list(a = vars[1:3], b = vars[4:6], c = vars[7:9])
  covariances <- function(fit) {
    table <- get_results(fit, "factor_covariances")
    stats::setNames(table$covariance, paste(table$factor, table$with))
  }
  # A model of Clark et al.: the covariance of the exogenous factors is free,
  # as in the same model without the regression, and the regressed factor's
  # disturbance is uncorrelated with them.
  clark <- fmm(three, vars, n_profiles = 1, n_factors = factors, intercepts = "equal",
               factor_variances = "varying", factor_regressions = "c ~ a", n_starts = 1, seed = 1)
  expect_gt(covariances(clark)[["a b"]], 0.5)
  expect_identical(unname(covariances(clark)[c("a c", "b c")]), c(0, 0))
  plain <- fmm(three, vars, n_profiles = 1, n_factors = factors, intercepts = "equal",
               factor_variances = "varying", n_starts = 1, seed = 1)
  expect_gt(covariances(plain)[["a b"]], 0.5)
  # The default switches fit the same model with the factors' scale set by
  # their variances (residual variance one for the regressed factor).
  scaled <- fmm(three, vars, n_profiles = 1, n_factors = factors,
                factor_regressions = "c ~ a", n_starts = 1, seed = 1)
  expect_equal(scaled$log_likelihood, clark$log_likelihood, tolerance = 1e-8)
  expect_equal(scaled$n_parameters, clark$n_parameters)
  expect_equal(covariances(scaled)[["a b"]],
               covariances(clark)[["a b"]] /
                 sqrt(covariances(clark)[["a a"]] * covariances(clark)[["b b"]]),
               tolerance = 1e-5)
  expect_identical(unname(covariances(scaled)[c("a a", "b b", "c c", "a c", "b c")]),
                   c(1, 1, 1, 0, 0))
  # Uncorrelated factors stay so with or without the regression: the
  # structural fit adds the regression and no restriction, so it nests the
  # plain fit.
  default <- fmm(three, vars, n_profiles = 1, n_factors = factors,
                 factor_variances = "uncorrelated",
                 factor_regressions = "c ~ a", n_starts = 1, seed = 1)
  expect_identical(unname(covariances(default)[c("a b", "a c", "b c")]), c(0, 0, 0))
  same <- fmm(three, vars, n_profiles = 1, n_factors = factors,
              factor_variances = "uncorrelated", n_starts = 1, seed = 1)
  implied <- stats::cov2cor(as.matrix(.multilpa_fitted_blocks(same)[[1L]]))
  expect_lt(max(abs(implied[1:3, 4:6])), 1e-8)
  expect_gt(default$log_likelihood, same$log_likelihood)
  expect_equal(default$n_parameters, same$n_parameters + 1)
})

# 9, 12, 13, 16 ---------------------------------------------------------------
test_that("9: a plain fit's tables take the fitter's own verdict on the boundary", {
  # A factor variance below `min_variance` in a model whose bound is on the
  # indicators' common covariance: not a boundary.
  weak <- withr::with_seed(21, {
    n <- 500L
    f <- stats::rnorm(n, sd = 0.4)
    y <- outer(f, c(1, 0.9, 0.8, 1.1, 0.9)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    stats::setNames(data.frame(y), rs_vars)
  })
  fit <- fmm(weak, rs_vars, n_profiles = 1, intercepts = "equal", factor_variances = "varying",
             n_starts = 1, seed = 1, min_variance = 0.2, tol = 1e-12, max_iter = 5000)
  expect_true(fit$converged)
  expect_false(fit$boundary)
  expect_lt(get_results(fit, "factor_covariances")$covariance, 0.2)
  view <- .fms_view(fit)
  expect_false(view$boundary)
  expect_null(view$no_inference)
  standardized <- get_results(fit, "standardized")
  expect_true(all(is.finite(subset(standardized, parameter == "loading" &
                                     standardization == "stdyx")$standard_error)))
  expect_true(all(is.finite(get_results(fit, "r_squared")$standard_error)))
})

test_that("12: a plain fit's tables take the data the model was fitted to, and no other", {
  own <- get_results(rs_plain, "factor_scores")
  expect_identical(get_results(rs_plain, "factor_scores", data = rs_data), own)
  reversed <- rs_data[400:1, ]
  for (table in c("factor_scores", "class_factor_scores", "standardized", "r_squared")) {
    expect_error(get_results(rs_plain, table, data = reversed),
                 class = "latents_bad_inference_data")
  }
  other <- rs_data
  other$y2[7L] <- other$y2[7L] + 1
  expect_error(get_results(rs_plain, "standardized", data = other),
               class = "latents_bad_inference_data")
  expect_error(get_results(rs_plain, "factor_scores", data = "rs_data"),
               class = "latents_bad_data")
})

test_that("13: the score tables have one row per row of the data", {
  holed <- rs_data
  holed[1L, rs_vars] <- NA
  holed$y2[5L] <- NA
  fit <- fmm(holed, rs_vars, n_profiles = 2, intercepts = "equal", factor_variances = "varying",
             n_starts = 4, seed = 1, missing = "fiml")
  scores <- get_results(fit, "factor_scores")
  expect_identical(scores$row, 1:400)
  expect_true(is.na(scores$score[1L]) && is.na(scores$profile[1L]))
  expect_true(all(is.finite(scores$score[-1L])))
  assignments <- get_results(fit, "assignments")
  expect_identical(scores$profile, assignments$profile)
  by_profile <- get_results(fit, "class_factor_scores")
  expect_identical(nrow(by_profile), 800L)
  expect_identical(by_profile$row, rep(1:400, times = 2L))
  expect_identical(is.na(by_profile$score), by_profile$row == 1L)
})

test_that("16: a plain fit's robust errors are the same in every table", {
  small <- rs_rows(35L, 5L)
  fit <- fmm(small, rs_vars, n_profiles = 1, intercepts = "equal", factor_variances = "varying",
             n_starts = 1, seed = 1, tol = 1e-12, max_iter = 5000)
  own <- get_results(fit, "loadings", vcov_type = "robust")
  errors <- sqrt(diag(.fms_vcov(.fms_view(fit), "robust")))
  expect_equal(unname(errors[grepl("^loading", names(errors))]), own$standard_error[2:5],
               tolerance = 1e-5)
  observed <- sqrt(diag(.fms_vcov(.fms_view(fit), "observed")))
  expect_equal(unname(observed[grepl("^loading", names(observed))]),
               get_results(fit, "loadings")$standard_error[2:5], tolerance = 1e-5)
})

# 10 --------------------------------------------------------------------------
test_that("10: the stacked sandwich carries the covariates' own fourth moments", {
  # One profile: the posterior weights are one, the covariate's variance is
  # the sample's, and its sampling variance is (m4 - s^2) / n. A binary
  # covariate of prevalence 0.1: 0.0576 / n, and 0.0162 / n by normal theory.
  binary <- rs_data
  binary$w <- as.numeric(rank(-rs_data$w) <= 40)
  fit <- fmm(binary, rs_vars, n_profiles = 1, intercepts = "equal",
             factor_regressions = "factor_1 ~ w", n_starts = 1, seed = 1)
  joint <- .fms_joint_sandwich(fit)
  expect_identical(dim(joint), c(fit$n_parameters + 1L, fit$n_parameters + 1L))
  last <- nrow(joint)
  expect_equal(joint[last, last], 0.0576 / 400, tolerance = 1e-10)
  expect_equal(.fms_moment_covariance(fit$covariate_moments$profiles[[1L]], 400)[1L, 1L],
               0.0162 / 400, tolerance = 1e-10)
  expect_equal(joint[-last, -last], vcov(fit, type = "robust"), tolerance = 1e-8,
               ignore_attr = TRUE)
  # The table's default stays normal theory, which is what Mplus prints under
  # MLR; the stacked sandwich is the other choice of the same table.
  default <- .fms_standardized_table(fit, 0.95, "robust")
  stacked <- .fms_standardized_table(fit, 0.95, "robust", moments = "empirical")
  expect_identical(get_results(fit, "standardized", vcov_type = "robust"), default)
  slope <- function(table) {
    subset(table, parameter == "factor_regression" & standardization == "stdyx")$standard_error
  }
  expect_gt(slope(stacked), slope(default))
  expect_equal(stacked$estimate, default$estimate)
  # With two profiles the posterior weights depend on the parameters.
  two <- .fms_joint_sandwich(rs_fit)
  expect_identical(dim(two), c(22L, 22L))
  expect_gt(min(eigen(two, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_gt(max(abs(two[21:22, 1:20])), 0)
})

# 11 --------------------------------------------------------------------------
test_that("11: the origin of a covariate matters only where intercepts are equal at zero", {
  rows <- withr::with_seed(12, {
    n <- 500L
    class <- stats::rbinom(n, 1L, 0.5)
    x <- stats::rnorm(n)
    f <- 2 * class + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9)) + matrix(stats::rnorm(n * 4L, sd = 0.6), n, 4L)
    y[, 2L] <- y[, 2L] + ifelse(class == 1L, 0.8, -0.3) * x
    data <- data.frame(y, x = x)
    names(data)[1:4] <- paste0("y", 1:4)
    data
  })
  moved <- rows
  moved$x <- rows$x + 2
  vars <- paste0("y", 1:4)
  fit <- function(data, ...) {
    fmm(data, vars, n_profiles = 2, n_starts = 6, seed = 1, ...)
  }
  effects <- function(fit) get_results(fit, "direct_effects")
  # Invariant: profile intercepts free, or the direct effect equal.
  free <- list(direct_effects = list("y2 ~ x" = "varying"))
  equal <- list(intercepts = "equal", direct_effects = "y2 ~ x")
  for (model in list(free, equal)) {
    here <- do.call(fit, c(list(rows), model))
    there <- do.call(fit, c(list(moved), model))
    expect_true(all(.fms_origin_free(here$spec)))
    expect_equal(there$log_likelihood, here$log_likelihood, tolerance = 1e-9)
    expect_equal(effects(there)$estimate, effects(here)$estimate, tolerance = 1e-6)
    expect_equal(effects(there)$standard_error, effects(here)$standard_error, tolerance = 1e-5)
    expect_equal(get_results(there, "loadings")$loading, get_results(here, "loadings")$loading,
                 tolerance = 1e-6)
    expect_equal(there$posteriors, here$posteriors, tolerance = 1e-6)
  }
  # Not invariant: intercepts equal across profiles and the direct effect not.
  # The equality holds at covariate zero, so the model is another one.
  bound <- list(intercepts = "equal", direct_effects = list("y2 ~ x" = "varying"))
  here <- do.call(fit, c(list(rows), bound))
  there <- do.call(fit, c(list(moved), bound))
  expect_false(.fms_origin_free(here$spec))
  expect_gt(abs(there$log_likelihood - here$log_likelihood), 1)
  # Its covariate is scaled and not centred in the search.
  expect_identical(unname(.fms_problem(here$spec, here$frame)$centre), 0)
  expect_gt(abs(.fms_problem(do.call(fit, c(list(rows), equal))$spec, here$frame)$centre), 0)
})

# 14 --------------------------------------------------------------------------
test_that("14: the standard deviation of a combined score does not cancel far from zero", {
  factor <- .latents_factor_structure("FMM2-1")
  spec <- .fms_spec(factor, rs_vars, "factor_1", 1L, "w", character(),
                    .fms_parse_terms("factor_1 ~ w", "factor_regressions"),
                    .fms_parse_terms(character(), "direct_effects"), 1e-6)
  part <- list(list(nu = rep(0, 5), alpha = 0, lambda = matrix(c(1, 0.8, 0.7, 0.9, 0.6), 5L, 1L),
                    gamma = matrix(1, 1L, 1L), beta = matrix(0, 1L, 1L),
                    kappa = matrix(0, 5L, 1L), psi = matrix(1, 1L, 1L), theta = rep(1, 5)))
  theta <- .fms_pack(part, matrix(0, 1L, 1L), spec)
  x <- matrix(1e9, 3L, 1L)
  y <- x %*% t(c(1, 0.8, 0.7, 0.9, 0.6)) + withr::with_seed(1, matrix(stats::rnorm(15L), 3L, 5L))
  view <- list(spec = spec, coefficients = theta, frame = .fms_data(y, x, matrix(0, 3L, 0L)))
  by_profile <- .fms_score_table(view, combined = FALSE)
  combined <- .fms_score_table(view, combined = TRUE)
  expect_gt(min(abs(combined$score)), 9e8)
  expect_equal(by_profile$standard_error, rep(sqrt(1 / (1 + sum(c(1, 0.8, 0.7, 0.9, 0.6)^2))), 3L),
               tolerance = 1e-8)
  expect_equal(combined$standard_deviation, by_profile$standard_error, tolerance = 1e-8)
})

# 15 --------------------------------------------------------------------------
test_that("15: the start policy is matched as the factor mixture matches it", {
  fit <- fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal", profile_covariates = "x",
             n_starts = 3, seed = 1, boundary = "exc", select_start = "conv")
  expect_identical(fit$boundary_policy, "exclude")
  expect_identical(fit$select_start, "converged")
  expect_error(fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal",
                   profile_covariates = "x", n_starts = 3, seed = 1, boundary = "never"),
               class = "latents_bad_argument")
  expect_error(fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal",
                   profile_covariates = "x", n_starts = 3, seed = 1, select_start = "best"),
               class = "latents_bad_argument")
})

test_that("15: the reported start is a finished candidate, with the next as fallback", {
  problem <- .fms_problem(rs_fit$spec, rs_fit$frame)
  found <- .fms_search(rs_fit$phi, problem, 50L)
  attempt <- function(shift, ...) utils::modifyList(found, list(log_likelihood = found$log_likelihood + shift, ...))
  base <- list(covariance_structure = rs_fit$covariance_structure,
               log_likelihood = rs_fit$base_log_likelihood)
  settings <- list(tol = 1e-8, max_iter = 50L, n_starts = 3L, select_start = "converged",
                   boundary = "exclude", missing = "error", switches = list(), n_factors = 1)
  assemble <- function(attempts, ...) {
    .fms_assemble(attempts, rep("fmm", length(attempts)), problem, rs_fit$frame, rs_data, base,
                  NULL, utils::modifyList(settings, list(...)))
  }
  # A start on a bound that the policy excludes is no replicate of the
  # reported one, however high its log likelihood.
  excluded <- assemble(list(attempt(0), attempt(5, boundary = TRUE)))
  expect_identical(excluded$best_start, 1L)
  expect_identical(excluded$n_best_replicated, 1L)
  expect_true(excluded$converged)
  expect_identical(assemble(list(attempt(0), attempt(0), attempt(-3)))$n_best_replicated, 2L)
  # The quasi-Newton search's own flag does not decide: the finished
  # candidate does.
  unflagged <- assemble(list(attempt(0, converged = FALSE), attempt(-3)))
  expect_identical(unflagged$best_start, 1L)
  expect_true(unflagged$converged)
  # A candidate that does not finish at a maximum gives way to the next.
  finish <- .fms_polish
  testthat::local_mocked_bindings(.fms_polish = function(attempt, problem, tol) {
    polished <- finish(attempt, problem, tol)
    if (attempt$log_likelihood > found$log_likelihood + 1) polished$converged <- FALSE
    polished
  })
  fallback <- assemble(list(attempt(2), attempt(0)))
  expect_identical(fallback$best_start, 2L)
  expect_true(fallback$converged)
  # Under select_start = "likelihood" the highest is reported as it is.
  expect_warning(first <- assemble(list(attempt(2), attempt(0)), select_start = "likelihood"),
                 class = "latents_unconverged")
  expect_identical(first$best_start, 1L)
  expect_false(first$converged)
  # With none finished, the highest log likelihood is reported, not converged.
  expect_warning(none <- assemble(list(attempt(2), attempt(4))), class = "latents_unconverged")
  expect_false(none$converged)
})

# 17 --------------------------------------------------------------------------
test_that("17: the score table names the profile the assignment table names", {
  tied <- rs_fit
  tied$posteriors[1L, ] <- c(0.5, 0.5)
  tied$profiles[1L] <- 1L
  renumbered <- .fms_relabel(tied, 2:1)
  expect_identical(get_results(renumbered, "factor_scores")$profile,
                   get_results(renumbered, "assignments")$profile)
  expect_identical(get_results(renumbered, "assignments")$profile[1L], 2L)
  expect_identical(get_results(rs_fit, "factor_scores")$profile,
                   get_results(rs_fit, "assignments")$profile)
  # Renumbering leaves the likelihood, and recomputes the curvature there.
  swapped <- .fms_relabel(rs_fit, 2:1)
  problem <- .fms_problem(swapped$spec, swapped$frame)
  expect_equal(.fms_at(swapped$phi, problem)$log_likelihood, rs_fit$log_likelihood,
               tolerance = 1e-10)
  expect_equal(swapped$information, -.fms_hessian(swapped$phi, problem), tolerance = 1e-6)
})

# 18 --------------------------------------------------------------------------
test_that("18: arguments are read as written or refused", {
  for (term in c("factor_1 ~ x+", "factor_1 ~ x~", "factor_1 ~ + x", "factor_1 ~ x ~ w",
                 "~ x", "factor_1 ~")) {
    expect_error(.fms_parse_terms(term, "factor_regressions"), class = "latents_bad_argument")
  }
  expect_identical(.fms_parse_terms("factor_1 ~ x + w", "factor_regressions")$predictor,
                   c("x", "w"))
  # A name on a list's value does not change the value.
  named <- .fms_parse_terms(list("factor_1 ~ w" = c(mode = "varying")), "factor_regressions")
  expect_true(named$varying)
  expect_error(.fms_parse_terms(list("factor_1 ~ w" = c("varying", "equal")), "x"),
               class = "latents_bad_argument")
  call <- function(...) {
    fmm(rs_data, rs_vars, n_profiles = 2, intercepts = "equal", n_starts = 3, seed = 1, ...)
  }
  expect_error(call(profile_covariates = "x", tol = 1e-8, tol = 1e-3),
               class = "latents_bad_argument")
  reserved <- rs_data
  reserved[["(Intercept)"]] <- reserved$x
  expect_error(fmm(reserved, rs_vars, n_profiles = 2, intercepts = "equal",
                   profile_covariates = "(Intercept)", n_starts = 3, seed = 1),
               class = "latents_bad_argument")
  for (table in c("r_squared", "standardized", "factor_scores")) {
    expect_error(get_results(rs_plain, table, level = 5), class = "latents_bad_argument")
  }
  expect_error(get_results(rs_fit, "r_squared", level = 5), class = "latents_bad_argument")
})
