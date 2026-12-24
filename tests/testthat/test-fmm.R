# fmm(): mixtures of factor analysers (R/factor-mixture.R). The likelihood
# identities and the invariances are checked here; equivalence with pgmm,
# OpenMx and Mplus is in equivalence/test-fmm-oracles.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

fmm_data <- function(n = 300L, seed = 11L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.45, 0.55))
  factor_score <- stats::rnorm(n)
  loadings <- c(0.9, 0.8, 0.7, 0.6, 0.8, 0.5)
  centres <- rbind(rep(0, 6L), c(1.6, 1.2, 1.4, 0.8, 1.0, 1.2))
  values <- centres[profile, ] + outer(factor_score, loadings) +
    matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
  frame <- as.data.frame(values)
  names(frame) <- paste0("y", seq_len(6L))
  frame
}

fmm_vars <- paste0("y", seq_len(6L))

# The full normal log likelihood of a covariance at the divisor-n sample
# moments, the quantity factanal() maximizes.
normal_log_likelihood <- function(frame, sigma) {
  x <- as.matrix(frame)
  n <- nrow(x)
  scatter <- crossprod(sweep(x, 2L, colMeans(x))) / n
  -n / 2 * (ncol(x) * log(2 * pi) +
              as.numeric(determinant(sigma, logarithm = TRUE)$modulus) +
              sum(diag(solve(sigma, scatter))))
}

test_that("fmm() refuses bad arguments by class", {
  frame <- fmm_data()
  expect_error(fmm(frame, fmm_vars, n_factors = 6), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, n_factors = 1.5), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, n_profiles = 0), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, loadings = "free"), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, variance_model = "x"), class = "latents_bad_argument")
  expect_error(fmm(frame, c(fmm_vars, "nope")), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, prior = list()), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, categorical = "y1"), class = "latents_bad_argument")
  labelled <- transform(frame, y1 = as.character(y1 > 0))
  expect_error(fmm(labelled, fmm_vars), class = "latents_bad_argument")
  # Four indicators identify at most one factor: (4 - 2)^2 < 4 + 2.
  expect_error(fmm(frame, fmm_vars[1:4], n_factors = 2), class = "latents_unidentified")
  expect_error(fmm(as.matrix(frame), fmm_vars), class = "latents_bad_data")
})

test_that("the parameter count is McNicholas and Murphy's", {
  counts <- vapply(c("CCU", "CUU", "UCU", "UUU"), function(code) {
    c(.multilpa_structure_parameters(paste0(code, "-1"), 2L, 6L),
      .multilpa_structure_parameters(paste0(code, "-2"), 2L, 6L))
  }, numeric(2))
  # Spread only; the fitted count adds 12 means and 1 proportion.
  expect_identical(as.vector(counts[1, ]) + 13, c(25, 31, 31, 37))
  expect_identical(as.vector(counts[2, ]) + 13, c(30, 36, 41, 47))
  fit <- fmm(fmm_data(), fmm_vars, loadings = "varying", variance_model = "equal",
             n_starts = 2, seed = 1)
  expect_identical(fit$n_parameters, 31)
  expect_equal(fit$bic, -2 * fit$log_likelihood + log(300) * 31, tolerance = 1e-12)
})

test_that("one profile is stats::factanal()", {
  frame <- fmm_data(seed = 3L)
  lapply(1:2, function(q) {
    fit <- fmm(frame, fmm_vars, n_profiles = 1, n_factors = q, n_starts = 1,
               seed = 1, tol = 1e-13, max_iter = 20000)
    reference <- stats::factanal(frame, factors = q, control = list(
      lower = 1e-8, opt = list(maxit = 10000, factr = 1)))
    spread <- sqrt(colMeans(sweep(as.matrix(frame), 2L, colMeans(frame))^2))
    sigma <- diag(spread) %*% (tcrossprod(reference$loadings) +
                                 diag(reference$uniquenesses)) %*% diag(spread)
    expect_equal(fit$log_likelihood, normal_log_likelihood(frame, sigma),
                 tolerance = 1e-8)
    unique_variances <- get_results(fit, "unique_variances")
    expect_equal(unique_variances$unique_variance,
                 unname(reference$uniquenesses * spread^2), tolerance = 1e-4)
  })
})

test_that("with no factors the engine is lpa()'s diagonal model", {
  # The factor-analyser M-step with q = 0 is the EEI (equal unique variances)
  # or VVI (varying) model, exactly.
  frame <- fmm_data()
  invisible(lapply(c("CCU-0", "UUU-0"), function(code) {
    plan <- .multilpa_quiet_single_level(.multilpa_setup(
      frame, fmm_vars, id = NULL, n_profiles = 2, n_starts = 3, seed = 1,
      tol = 1e-12, .factor_structure = code))
    fit <- .multilpa_run_plan(plan, 1L)
    reference <- lpa(frame, fmm_vars, n_profiles = 2,
                     model = if (code == "CCU-0") "EEI" else "VVI",
                     n_starts = 3, seed = 1, tol = 1e-12)
    expect_equal(fit$log_likelihood, reference$log_likelihood, tolerance = 1e-10)
    expect_identical(fit$n_parameters, reference$n_parameters)
  }))
})

test_that("the implied covariance is the loadings and unique variances", {
  # The data have one factor, so the second is flat and EM alone stops while
  # the score is still a few percent of a standard error: the tables say so.
  em <- fmm(fmm_data(), fmm_vars, n_factors = 2, loadings = "varying",
            variance_model = "varying", n_starts = 3, seed = 2, finish = FALSE)
  expect_warning(get_results(em, "loadings"), class = "latents_unconverged")
  expect_warning(get_results(em, "unique_variances"), class = "latents_unconverged")
  # The finish (the default) takes the start on to its maximum. With a factor
  # too many that is a Heywood case: a unique variance loses no likelihood on
  # its bound and is settled there, in every start.
  fit <- quietly(fmm(fmm_data(), fmm_vars, n_factors = 2, loadings = "varying",
                     variance_model = "varying", n_starts = 3, seed = 2),
                 c("latents_all_starts_boundary", "latents_boundary"))
  expect_true(fit$converged)
  expect_gte(fit$log_likelihood, em$log_likelihood)
  loadings <- get_results(fit, "loadings")
  unique_variances <- get_results(fit, "unique_variances")
  expect_identical(nrow(loadings), 2L * 6L * 2L)
  expect_identical(names(loadings),
                   c("profile", "indicator", "factor", "loading", "standard_error", "boundary"))
  rebuilt <- lapply(1:2, function(k) {
    block <- matrix(subset(loadings, profile == k)$loading, 6L, 2L)
    tcrossprod(block) + diag(subset(unique_variances, profile == k)$unique_variance)
  })
  expect_equal(unname(fit$covariances[, , 1]), rebuilt[[1]], tolerance = 1e-12)
  expect_equal(unname(fit$covariances[, , 2]), rebuilt[[2]], tolerance = 1e-12)
  # Canonical rotation: the first indicator loads on the first factor only.
  expect_identical(subset(loadings, indicator == "y1" & factor == "factor_2")$loading,
                   c(0, 0))
  expect_true(all(is.na(subset(loadings, indicator == "y1" &
                                 factor == "factor_2")$standard_error)))
  # Equal loadings are one matrix in every profile.
  equal <- fmm(fmm_data(), fmm_vars, n_starts = 2, seed = 2)
  table <- get_results(equal, "loadings")
  expect_equal(subset(table, profile == 1)$loading, subset(table, profile == 2)$loading)
})

test_that("the fit does not depend on the order of the rows or the units", {
  frame <- fmm_data()
  fit <- fmm(frame, fmm_vars, variance_model = "varying", n_starts = 3, seed = 4,
             tol = 1e-12)
  shuffled <- frame[c(150:300, 1:149), ]
  refit <- fmm(shuffled, fmm_vars, variance_model = "varying", n_starts = 3,
               seed = 4, tol = 1e-12)
  expect_equal(refit$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  scaled <- transform(frame, y2 = 10 * y2)
  rescaled <- fmm(scaled, fmm_vars, variance_model = "varying", n_starts = 3,
                  seed = 4, tol = 1e-12)
  # Multiplying an indicator by 10 moves the log likelihood by -n log 10.
  expect_equal(rescaled$log_likelihood, fit$log_likelihood - 300 * log(10),
               tolerance = 1e-8)
  original <- align_labels(rescaled, fit)
  first <- get_results(fit, "loadings")
  second <- get_results(original, "loadings")
  expect_equal(subset(second, indicator == "y2")$loading,
               10 * subset(first, indicator == "y2")$loading, tolerance = 1e-5)
  expect_equal(subset(second, indicator == "y1")$loading,
               subset(first, indicator == "y1")$loading, tolerance = 1e-5)
})

test_that("standard errors come from the observed information", {
  fit <- fmm(fmm_data(), fmm_vars, loadings = "varying", n_starts = 3, seed = 5,
             tol = 1e-12)
  loadings <- get_results(fit, "loadings")
  expect_true(all(is.finite(loadings$standard_error) & loadings$standard_error > 0))
  inference <- parameter_inference(fit)
  expect_true(all(c("mean", "covariance", "probability") %in% inference$parameter))
  covariance <- attr(inference, "covariance_unconstrained")
  loading_rows <- grepl("^measurement\\.loading\\.", rownames(covariance))
  expect_identical(sum(loading_rows), 12L)
  expect_identical(sort(unname(sqrt(diag(covariance)[loading_rows]))),
                   sort(loadings$standard_error))
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_true(all(is.finite(robust$standard_error)))
})

test_that("loadings belong to fmm() fits only", {
  expect_error(get_results(lpa(fmm_data(), fmm_vars, n_profiles = 2, n_starts = 1,
                               seed = 1), "loadings"),
               class = "latents_bad_argument")
})

test_that("printing names the factor structure", {
  fit <- fmm(fmm_data(), fmm_vars, variance_model = "varying", n_starts = 2, seed = 1)
  output <- capture.output(print(fit))
  expect_match(output[1], "Mixture of factor analysers: 2 profiles, 1 factor", fixed = TRUE)
  expect_match(output[2], "(CUU-1)", fixed = TRUE)
  expect_true(all(c("loadings", "unique_variances") %in% names(get_results(fit, "all"))))
})

# ---------------------------------------------------------------------------
# Clark et al.'s (2013) factor mixture models FMM-1 to FMM-4
# (R/factor-mixture-clark.R).

# Two profiles that differ in their factor mean and variance under equal
# intercepts and loadings: FMM-2.
clark_data <- function(n = 400L, seed = 21L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.6, 0.4))
  factor_score <- c(0, 1.5)[profile] + stats::rnorm(n) * sqrt(c(1, 0.4))[profile]
  loadings <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75)
  values <- outer(factor_score, loadings) + matrix(stats::rnorm(n * 6L, sd = 0.7), n, 6L)
  frame <- as.data.frame(values)
  names(frame) <- fmm_vars
  frame
}

clark_switches <- list(
  "FMM1-1" = list(intercepts = "equal", factor_variances = "zero"),
  "FMM2E-1" = list(intercepts = "equal", factor_variances = "equal"),
  "FMM2-1" = list(intercepts = "equal", factor_variances = "varying"),
  "FMM3-1" = list(factor_variances = "varying"),
  "FMM4-1" = list(loadings = "varying", factor_variances = "varying"),
  "FMM4R-1" = list(loadings = "varying", variance_model = "varying",
                   factor_variances = "varying"))

# Runs stopped on purpose before convergence (a likelihood history, a broken
# step) warn that they did not converge; that warning, and only it, is expected.
without_unconverged <- function(expr) {
  withCallingHandlers(expr, latents_unconverged = function(w) invokeRestart("muffleWarning"))
}

clark_fit <- function(code, frame = clark_data(), ...) {
  settings <- utils::modifyList(c(list(n_profiles = 2, n_factors = 1),
                                  clark_switches[[code]]), list(...))
  do.call(fmm, c(list(frame, fmm_vars), settings))
}

test_that("fmm() refuses switch combinations that define no model, by class", {
  frame <- clark_data()
  # No factor variance and no factor mean: the factors explain nothing.
  expect_error(fmm(frame, fmm_vars, factor_variances = "zero"),
               class = "latents_bad_argument")
  # Equal intercepts need equal loadings.
  expect_error(fmm(frame, fmm_vars, intercepts = "equal", loadings = "varying"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, intercepts = "free"), class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, factor_variances = "fixed"),
               class = "latents_bad_argument")
  # Latent class factor analysis needs more profiles than factors.
  expect_error(fmm(frame, fmm_vars, n_profiles = 1, intercepts = "equal",
                   factor_variances = "zero"), class = "latents_unidentified")
  expect_error(fmm(frame, fmm_vars, n_profiles = 2, n_factors = 2, intercepts = "equal",
                   factor_variances = "zero"), class = "latents_unidentified")
  expect_identical(.latents_fmm_code("equal", "varying", "equal", "varying", 2L, 3L),
                   "FMM2R-2")
  expect_identical(.latents_fmm_code("varying", "equal", "varying", "equal", 1L, 2L),
                   "UCU-1")
})

test_that("the Clark models count the parameters of Clark et al. and pgmm", {
  counts <- vapply(names(clark_switches), function(code) {
    .multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full", structure = code)
  }, numeric(1))
  # equivalence/fmm-oracles/models.csv, as Mplus counts them.
  expect_identical(unname(counts), c(19, 20, 21, 26, 31, 37))
  # Exploratory loadings with q = 2: FMM-4 and FMM-4R are pgmm's UCU and UUU.
  expect_equal(.multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full",
                                          structure = "FMM4-2"), 41)
  expect_equal(.multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full",
                                          structure = "FMM4R-2"), 47)
  fit <- clark_fit("FMM2-1", n_starts = 2, seed = 1)
  expect_identical(fit$n_parameters, 21)
  expect_equal(fit$bic, -2 * fit$log_likelihood + log(400) * 21, tolerance = 1e-12)
})

test_that("latent class factor analysis with two profiles is lpa()'s EEI", {
  # FMM-1's mean difference Lambda alpha_2 has d free values, so at K = 2 it
  # spans every pair of profile means (Clark et al., 2013).
  frame <- clark_data()
  fit <- clark_fit("FMM1-1", frame, n_starts = 5, seed = 1, tol = 1e-12)
  reference <- lpa(frame, fmm_vars, n_profiles = 2, model = "EEI", n_starts = 5,
                   seed = 1, tol = 1e-12)
  expect_equal(fit$log_likelihood, reference$log_likelihood, tolerance = 1e-9)
  expect_identical(fit$n_parameters, reference$n_parameters)
})

test_that("FMM-4 and FMM-4R are the mixtures of factor analysers UCU and UUU", {
  frame <- clark_data()
  invisible(lapply(c("equal", "varying"), function(unique) {
    clark <- fmm(frame, fmm_vars, loadings = "varying", variance_model = unique,
                 factor_variances = "varying", n_starts = 10, seed = 3, tol = 1e-12)
    mfa <- fmm(frame, fmm_vars, loadings = "varying", variance_model = unique,
               n_starts = 10, seed = 3, tol = 1e-12)
    expect_equal(clark$log_likelihood, mfa$log_likelihood, tolerance = 1e-9)
    expect_identical(clark$n_parameters, mfa$n_parameters)
    mfa <- align_labels(mfa, clark)
    expect_equal(unname(clark$covariances), unname(mfa$covariances), tolerance = 1e-5)
    # Reference loading 1: lambda / lambda_1, and factor variance lambda_1^2.
    marker <- get_results(clark, "loadings")
    canonical <- get_results(mfa, "loadings")
    first <- subset(canonical, indicator == "y1")$loading
    expect_equal(marker$loading, canonical$loading / rep(first, each = 6L),
                 tolerance = 1e-5)
    expect_equal(get_results(clark, "factor_covariances")$covariance, first^2,
                 tolerance = 1e-5)
  }))
})

test_that("one profile of FMM-2E and FMM-3 is stats::factanal()", {
  frame <- clark_data(seed = 4L)
  reference <- stats::factanal(frame, factors = 1, control = list(
    lower = 1e-8, opt = list(maxit = 10000, factr = 1)))
  spread <- sqrt(colMeans(sweep(as.matrix(frame), 2L, colMeans(frame))^2))
  sigma <- diag(spread) %*% (tcrossprod(reference$loadings) +
                               diag(reference$uniquenesses)) %*% diag(spread)
  invisible(lapply(c("FMM2E-1", "FMM3-1"), function(code) {
    fit <- clark_fit(code, frame, n_profiles = 1, n_starts = 1, seed = 1, tol = 1e-13,
                     max_iter = 20000)
    expect_equal(fit$log_likelihood, normal_log_likelihood(frame, sigma),
                 tolerance = 1e-8)
  }))
})

test_that("the expectation-conditional maximization never lowers the likelihood", {
  frame <- clark_data()
  invisible(lapply(names(clark_switches), function(code) {
    fit <- without_unconverged(clark_fit(code, frame, n_starts = 1, seed = 6,
                                         acceleration = "none", max_iter = 300))
    steps <- diff(fit$log_likelihood_history)
    expect_true(all(steps >= -1e-8 * abs(fit$log_likelihood)), label = code)
  }))
})

test_that("the Clark tables rebuild the profile means and covariances", {
  fit <- clark_fit("FMM2-1", n_starts = 3, seed = 2, tol = 1e-12)
  intercepts <- get_results(fit, "intercepts")
  loadings <- get_results(fit, "loadings")
  factor_means <- get_results(fit, "factor_means")
  covariances <- get_results(fit, "factor_covariances")
  unique_variances <- get_results(fit, "unique_variances")
  expect_identical(names(factor_means),
                   c("profile", "factor", "mean", "standard_error", "boundary"))
  expect_identical(names(covariances),
                   c("profile", "factor", "with", "covariance", "standard_error", "boundary"))
  # The reference indicator and the first profile's factor mean are fixed.
  expect_identical(subset(loadings, indicator == "y1")$loading, c(1, 1))
  expect_true(all(is.na(subset(loadings, indicator == "y1")$standard_error)))
  expect_identical(subset(factor_means, profile == 1)$mean, 0)
  expect_true(is.na(subset(factor_means, profile == 1)$standard_error))
  expect_true(all(is.finite(c(subset(factor_means, profile == 2)$standard_error,
                              covariances$standard_error,
                              intercepts$standard_error))))
  invisible(lapply(1:2, function(k) {
    block <- subset(loadings, profile == k)$loading
    mean <- subset(intercepts, profile == k)$intercept +
      block * subset(factor_means, profile == k)$mean
    expect_equal(unname(fit$means[k, ]), mean, tolerance = 1e-10)
    sigma <- subset(covariances, profile == k)$covariance * tcrossprod(block) +
      diag(subset(unique_variances, profile == k)$unique_variance)
    expect_equal(unname(fit$covariances[, , k]), sigma, tolerance = 1e-10)
  }))
  # A mixture of factor analysers has none of these tables.
  mfa <- fmm(clark_data(), fmm_vars, n_starts = 1, seed = 1)
  expect_error(get_results(mfa, "factor_means"), class = "latents_bad_argument")
})

test_that("renumbering the profiles moves the reference of the factor means", {
  fit <- clark_fit("FMM2E-1", n_starts = 3, seed = 2, tol = 1e-12)
  swapped <- .multilpa_permute_profiles(fit, 2:1)
  before <- get_results(fit, "factor_means")
  after <- get_results(swapped, "factor_means")
  expect_equal(subset(after, profile == 2)$mean, -subset(before, profile == 2)$mean,
               tolerance = 1e-10)
  expect_equal(subset(after, profile == 2)$standard_error,
               subset(before, profile == 2)$standard_error, tolerance = 1e-4)
  shift <- subset(get_results(fit, "loadings"), profile == 1)$loading *
    subset(before, profile == 2)$mean
  expect_equal(subset(get_results(swapped, "intercepts"), profile == 1)$intercept,
               subset(get_results(fit, "intercepts"), profile == 1)$intercept + shift,
               tolerance = 1e-10)
})

# The analytic derivatives of the chart against central differences; the
# check is shown to have power by breaking the mean chain on purpose.
clark_jacobian_gap <- function(map) {
  fit <- clark_fit("FMM2-1", n_starts = 2, seed = 2)
  encoded <- .multilpa_chart_encode(fit)
  values <- unname(encoded$values)
  analytic <- map(values, encoded$chart, derivatives = TRUE)
  numeric <- vapply(seq_along(values), function(index) {
    step <- 1e-6 * max(1, abs(values[index]))
    up <- values
    down <- values
    up[index] <- up[index] + step
    down[index] <- down[index] - step
    flat <- function(point) {
      mapped <- map(point, encoded$chart)
      c(unlist(mapped$sigma), as.vector(t(mapped$means)))
    }
    (flat(up) - flat(down)) / (2 * step)
  }, numeric(2L * 36L + 12L))
  stacked <- rbind(do.call(rbind, analytic$jacobian),
                   do.call(rbind, analytic$mean_jacobian))
  max(abs(stacked - numeric))
}

test_that("the chart's analytic derivatives are the map's, and a wrong one is caught", {
  expect_lt(clark_jacobian_gap(.latents_clark_chart_map), 1e-6)
  broken <- function(phi, chart, derivatives = FALSE) {
    mapped <- .latents_clark_chart_map(phi, chart, derivatives)
    if (derivatives) {
      mapped$mean_jacobian <- lapply(mapped$mean_jacobian, function(block) {
        block[, chart$offsets[["loadings"]] + seq_len(chart$widths[["loadings"]])] <- 0
        block
      })
    }
    mapped
  }
  expect_gt(clark_jacobian_gap(broken), 1e-2)
})

test_that("standard errors and the MLR correction come from the Clark chart", {
  fit <- clark_fit("FMM2-1", n_starts = 3, seed = 2, tol = 1e-12)
  inference <- parameter_inference(fit)
  covariance <- attr(inference, "covariance_unconstrained")
  # The means are functions of the chart, so they are not coordinates.
  expect_false(any(grepl("^measurement\\.mean\\.", rownames(covariance))))
  expect_identical(nrow(covariance), as.integer(fit$n_parameters))
  expect_lt(max(abs(attr(inference, "gradient"))), 1e-3)
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_true(is.finite(attr(robust, "scaling_correction")))
  observed <- get_results(fit, "loadings")
  sandwich <- get_results(fit, "loadings", vcov_type = "robust")
  expect_identical(observed$loading, sandwich$loading)
  expect_false(isTRUE(all.equal(observed$standard_error, sandwich$standard_error)))
})

test_that("breaking the intercept step breaks the FMM-1 = EEI identity", {
  frame <- clark_data()
  reference <- lpa(frame, fmm_vars, n_profiles = 2, model = "EEI", n_starts = 3,
                   seed = 1, tol = 1e-12)
  # The first intercept moved off its least-squares value every cycle. (A
  # change to the factor means would not do: the loadings rescale to undo it.)
  exact <- .latents_clark_means
  local_mocked_bindings(.latents_clark_means = function(state, means, weights, factor) {
    state <- exact(state, means, weights, factor)
    state$intercepts[, 1L] <- state$intercepts[, 1L] + 0.25
    state
  })
  # A broken step is no longer monotone, so starts may fail as well. EM
  # alone is run (`finish = FALSE`): the finish searches the likelihood
  # itself and would climb back to the maximum from the broken EM's point.
  broken <- withCallingHandlers(
    without_unconverged(clark_fit("FMM1-1", frame, n_starts = 3, seed = 1, max_iter = 200,
                                  finish = FALSE)),
    latents_failed_starts = function(w) invokeRestart("muffleWarning"))
  expect_gt(reference$log_likelihood - broken$log_likelihood, 1)
})

test_that("printing names the Clark model", {
  fit <- clark_fit("FMM2-1", n_starts = 2, seed = 1, tol = 1e-12)
  output <- capture.output(print(fit))
  expect_match(output[1], "Factor mixture model FMM-2 (Clark et al., 2013)", fixed = TRUE)
  expect_match(output[2], "factor variances varying", fixed = TRUE)
  expect_match(output[2], "(FMM2-1)", fixed = TRUE)
  expect_true(all(c("intercepts", "factor_means", "factor_covariances") %in%
                    names(get_results(fit, "all"))))
  restricted <- capture.output(print(clark_fit("FMM2E-1", n_starts = 1, seed = 1)))
  expect_match(restricted[1], "FMM-2E (Clark et al.'s FMM-2 with factor covariances equal",
               fixed = TRUE)
})

test_that("structure codes of other models parse to nothing, silently", {
  # Regression: the factor parser coerced every code to a factor count, so
  # each lpa() fit raised "NAs introduced by coercion".
  invisible(lapply(c("VVV", "EEI", "E", "CUUU-1", "FMM6-1", "FMM5-1", "FMM-1"), function(code) {
    expect_no_warning(parsed <- .latents_factor_structure(code))
    expect_null(parsed)
  }))
  expect_no_warning(lpa(clark_data(), fmm_vars, n_profiles = 2, model = "VVV",
                        n_starts = 1, seed = 1))
  expect_identical(.latents_factor_structure("FMM4R-2")$n_factors, 2L)
  # FMM-2E: Clark et al.'s FMM-2 with the factor covariances equal.
  restricted <- .latents_factor_structure("FMM2ER-1")
  expect_identical(restricted$factor_variances, "equal")
  expect_true(restricted$intercepts_shared)
  expect_false(restricted$uniqueness_shared)
  expect_identical(.latents_factor_structure("FMM2-1")$factor_variances, "varying")
  expect_false(.latents_factor_structure("FMM3-1")$intercepts_shared)
  expect_false(.latents_factor_structure("FMM4-1")$loadings_shared)
  expect_identical(.latents_factor_structure("CUU-3")$family, "mfa")
})

# ---------------------------------------------------------------------------
# Confirmatory patterns (R/factor-mixture-pattern.R), refits, enumeration,
# the start from lpa() and the plots.

# Two correlated factors, y1-y3 and y4-y6, and two profiles apart in both.
two_factor_data <- function(n = 400L, seed = 31L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.5, 0.5))
  scores <- matrix(stats::rnorm(2L * n), n) %*% chol(matrix(c(1, 0.3, 0.3, 1), 2L))
  loadings <- cbind(c(1, 0.8, 0.7, 0, 0, 0), c(0, 0, 0, 1, 0.9, 0.6))
  centres <- rbind(rep(0, 6L), c(2, 1.6, 1.4, -1.5, -1.2, -1))
  values <- centres[profile, ] + scores %*% t(loadings) +
    matrix(stats::rnorm(n * 6L, sd = 0.5), n, 6L)
  frame <- as.data.frame(values)
  names(frame) <- fmm_vars
  frame
}

two_factor_pattern <- list(first = c("y1", "y2", "y3"), second = c("y4", "y5", "y6"))

test_that("a pattern is refused by class when it names no model", {
  frame <- two_factor_data()
  expect_error(fmm(frame, fmm_vars, n_factors = list(a = c("y1", "zz"))),
               class = "latents_bad_argument")
  expect_error(fmm(frame, fmm_vars, n_factors = list(a = c("y1", "y2"), a = c("y4", "y5"))),
               class = "latents_bad_argument")
  # A factor of one indicator, and two factors sharing their reference.
  expect_error(fmm(frame, fmm_vars, n_factors = list(a = "y1", b = c("y2", "y3"))),
               class = "latents_unidentified")
  expect_error(fmm(frame, fmm_vars, n_factors = list(a = c("y1", "y2"), b = c("y1", "y3"))),
               class = "latents_unidentified")
})

test_that("a pattern counts its free loadings and names its factors", {
  frame <- two_factor_data()
  mfa <- fmm(frame, fmm_vars, n_factors = two_factor_pattern, n_starts = 2, seed = 1)
  # Six loadings, a factor correlation, six unique variances, twelve means,
  # one proportion.
  expect_identical(as.integer(mfa$n_parameters), 26L)
  loadings <- get_results(mfa, "loadings")
  expect_setequal(unique(loadings$factor), c("first", "second"))
  off_pattern <- (loadings$factor == "first" & loadings$indicator %in% c("y4", "y5", "y6")) |
    (loadings$factor == "second" & loadings$indicator %in% c("y1", "y2", "y3"))
  expect_true(all(loadings$loading[off_pattern] == 0))
  clark <- fmm(frame, fmm_vars, n_factors = two_factor_pattern, intercepts = "equal",
               factor_variances = "varying", n_starts = 2, seed = 1)
  # Four free loadings, six intercepts, six unique variances, a factor mean
  # pair and a 2 x 2 covariance per profile but the first's means, one
  # proportion: 4 + 6 + 6 + 2 + 6 + 1.
  expect_identical(as.integer(clark$n_parameters), 25L)
  covariances <- get_results(clark, "factor_covariances")
  expect_setequal(unique(covariances$with), c("first", "second"))
  # The references load one, with no error.
  references <- subset(get_results(clark, "loadings"),
                       indicator %in% c("y1", "y4") & loading == 1)
  expect_identical(nrow(references), 4L)
  expect_true(all(is.na(references$standard_error)))
})

test_that("the order of the indicators does not move a confirmatory fit", {
  frame <- two_factor_data()
  fit <- fmm(frame, fmm_vars, n_factors = two_factor_pattern, intercepts = "equal",
             factor_variances = "varying", n_starts = 3, seed = 1)
  reordered <- fmm(frame, rev(fmm_vars), n_factors = two_factor_pattern,
                   intercepts = "equal", factor_variances = "varying",
                   n_starts = 3, seed = 1)
  expect_equal(reordered$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
})

test_that("collinear reference indicators warn by class, and only then", {
  frame <- two_factor_data()
  # y1 and y2 both measure the first factor.
  expect_warning(fmm(frame, fmm_vars, n_factors = 2, intercepts = "equal",
                     factor_variances = "varying", n_starts = 1, seed = 1),
                 class = "latents_collinear_references")
  expect_no_warning(fmm(frame, c("y1", "y4", "y2", "y3", "y5", "y6"), n_factors = 2,
                        intercepts = "equal", factor_variances = "varying",
                        n_starts = 1, seed = 1))
})

test_that("the refit arguments refit the same model", {
  frame <- two_factor_data()
  fits <- list(
    fmm(frame, fmm_vars, loadings = "varying", n_starts = 2, seed = 1),
    fmm(frame, fmm_vars, n_factors = two_factor_pattern, intercepts = "equal",
        factor_variances = "varying", n_starts = 2, seed = 1),
    fmm(frame, fmm_vars, n_factors = two_factor_pattern, variance_model = "varying",
        n_starts = 2, seed = 1),
    fmm(frame, fmm_vars, n_factors = two_factor_pattern,
        factor_variances = "uncorrelated", n_starts = 2, seed = 1))
  invisible(lapply(fits, function(fit) {
    refit <- do.call(fmm, c(list(frame), .latents_fmm_refit_arguments(fit),
                            list(n_starts = 2, seed = 1)))
    expect_identical(refit$covariance_structure, fit$covariance_structure)
    expect_equal(refit$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  }))
})

# Two profiles three standard deviations apart, on one factor.
separated_data <- function(n = 300L, seed = 5L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE)
  values <- rbind(rep(0, 6L), rep(3, 6L))[profile, ] +
    outer(stats::rnorm(n), c(0.9, 0.8, 0.7, 0.6, 0.8, 0.5)) +
    matrix(stats::rnorm(n * 6L, sd = 0.5), n, 6L)
  frame <- as.data.frame(values)
  names(frame) <- fmm_vars
  frame
}

test_that("bootstrap standard errors are close to the Wald errors when profiles separate", {
  skip_on_cran()
  fit <- fmm(separated_data(), fmm_vars, n_starts = 1, seed = 1)
  boot <- parameter_inference(fit, method = "bootstrap", iter = 40, seed = 1)
  wald <- parameter_inference(fit)
  informative <- wald$standard_error > 0
  ratio <- boot$standard_error[informative] / wald$standard_error[informative]
  expect_gt(stats::median(ratio), 0.75)
  expect_lt(stats::median(ratio), 1.35)
})

test_that("the bootstrap likelihood ratio test refits fmm() under both models", {
  skip_on_cran()
  frame <- separated_data()
  one <- fmm(frame, fmm_vars, n_profiles = 1, n_starts = 1, seed = 1)
  two <- fmm(frame, fmm_vars, n_profiles = 2, n_starts = 1, seed = 1)
  test <- as.data.frame(bootstrap_lrt(one, two, iter = 19, seed = 1))
  expect_identical(test$n_valid, 19L)
  # Every replicate drawn from one profile falls short of the observed
  # statistic, so the p value is its floor, 1 / (iter + 1).
  expect_gt(test$statistic, 100)
  expect_equal(test$p_value, 1 / 20)
})

test_that("seed sensitivity refits fmm() and finds one maximum", {
  fit <- fmm(separated_data(), fmm_vars, n_starts = 1, seed = 1)
  seeds <- as.data.frame(sensitivity(fit, seeds = 1:3))
  expect_identical(nrow(seeds), 3L)
  expect_true(all(abs(seeds$log_likelihood - fit$log_likelihood) < 1e-6))
})

test_that("the last start begins from lpa() and is named so", {
  fit <- fmm(two_factor_data(), fmm_vars, n_factors = two_factor_pattern,
             search = "emEM", n_starts = 3, seed = 1)
  starts <- get_results(fit, "starts")
  expect_identical(starts$kind[3], "lpa")
  expect_identical(starts$stage[3], "final")
})

test_that("enumerate_fmm() crosses profiles and structures as fmm() fits them", {
  frame <- two_factor_data()
  grid <- enumerate_fmm(frame, fmm_vars, n_profiles = 1:2, n_factors = two_factor_pattern,
                        model = c("CCU", "FMM-2"), n_starts = 2, seed = 1)
  candidates <- get_candidates(grid)
  expect_identical(nrow(candidates), 4L)
  expect_setequal(unique(candidates$model), c("CCUcor-2(1,2,3|4,5,6)", "FMM2-2(1,2,3|4,5,6)"))
  # Each candidate is the fit fmm() returns.
  direct <- fmm(frame, fmm_vars, n_profiles = 2, n_factors = two_factor_pattern,
                intercepts = "equal", factor_variances = "varying", n_starts = 2, seed = 1)
  candidate <- get_candidate(grid, 2, model = "FMM2-2(1,2,3|4,5,6)")
  expect_equal(candidate$log_likelihood, direct$log_likelihood, tolerance = 1e-8)
  expect_identical(dimnames(candidate$loadings)[[2]], c("first", "second"))
  expect_identical(as.character(candidate$call[[1]]), "fmm")
  lmr <- get_results(grid, "lmr")
  expect_identical(nrow(lmr), 2L)
  expect_true(all(lmr$vlmr_p >= 0 & lmr$vlmr_p <= 1))
})

test_that("enumerate_fmm() refuses unknown structures and contradictions by class", {
  frame <- two_factor_data()
  expect_error(enumerate_fmm(frame, fmm_vars, model = "VVV"), class = "latents_bad_argument")
  expect_error(enumerate_fmm(frame, fmm_vars, model = "CCU", loadings = "varying"),
               class = "latents_bad_argument")
  expect_error(enumerate_fmm(frame, fmm_vars, id = "y1"), class = "latents_bad_argument")
})

test_that("plot() draws an fmm() fit's profile means and loadings", {
  skip_if_not_installed("ggplot2")
  fit <- fmm(two_factor_data(), fmm_vars, n_factors = two_factor_pattern,
             loadings = "varying", n_starts = 2, seed = 1)
  plots <- plot(fit)
  expect_s3_class(plots, "latents_plots")
  expect_identical(names(plots), c("profiles", "loadings"))
  loadings <- plot(fit, what = "loadings")
  expect_s3_class(loadings, "ggplot")
  # One point per profile, indicator and factor of the pattern.
  expect_identical(nrow(loadings$data), 2L * 6L * 2L)
  expect_error(plot(lpa(fmm_data(), fmm_vars, n_profiles = 2, n_starts = 1, seed = 1),
                    what = "loadings"),
               class = "latents_nothing_to_plot")
})

# Review of 1.4.36 (2026-12-10): each test failed on that commit.

test_that("the factor-variance bound does not depend on the order of vars", {
  # One factor with loadings 0.25, 1, 1.3: with the first indicator as the
  # reference its factor variance is 0.0625, below min_variance = 0.2, so a
  # bound on Phi itself was active in one order and not the other.
  set.seed(5)
  loadings <- c(0.25, 1, 1.3)
  draws <- matrix(stats::rnorm(600), 200L, 3L) %*% chol(diag(3) + tcrossprod(loadings))
  frame <- as.data.frame(draws)
  names(frame) <- c("a", "b", "c")
  fit_order <- function(vars) {
    fmm(frame, vars, n_profiles = 1, n_factors = 1, intercepts = "equal",
        factor_variances = "varying", min_variance = 0.2, n_starts = 1, seed = 1,
        tol = 1e-12, max_iter = 5000)
  }
  first <- fit_order(c("a", "b", "c"))
  second <- fit_order(c("b", "a", "c"))
  expect_equal(first$log_likelihood, second$log_likelihood, tolerance = 1e-7)
  expect_false(first$boundary)
  swap <- c(2L, 1L, 3L)
  expect_equal(unname(first$covariances[, , 1L]),
               unname(second$covariances[swap, swap, 1L]), tolerance = 1e-5)
})

test_that("a free factor covariance is bounded and flagged even at zero", {
  loadings <- matrix(c(1, 0.5, 0.4), 3L, 1L)
  bounded <- .latents_clark_bound(matrix(0, 1L, 1L), loadings, 0.1)
  common <- .latents_factor_common(bounded, loadings)$values
  expect_equal(common, 0.1, tolerance = 1e-12)
  parameters <- list(covariances = array(diag(3), c(3L, 3L, 1L)),
                     loadings = array(loadings, c(3L, 1L, 1L)),
                     factor_covariances = array(0, c(1L, 1L, 1L)),
                     factor_variances_zero = FALSE)
  expect_true(.multilpa_covariance_boundary(parameters, 0.1))
  parameters$factor_variances_zero <- TRUE
  expect_false(.multilpa_covariance_boundary(parameters, 0.1))
})

test_that("the canonical rotation does not pivot and keeps Lambda Lambda'", {
  loadings <- rbind(c(1000, 0, 0), c(1000, 9e-5, 0), c(0, 0, 1), c(0, 1, 0), c(1, 2, 3))
  rotated <- .latents_factor_canonical(loadings)
  expect_equal(tcrossprod(rotated), tcrossprod(loadings), tolerance = 1e-12)
  expect_equal(tcrossprod(rotated)[2L, 4L], 9e-5, tolerance = 1e-10)
  expect_true(all(rotated[upper.tri(rotated)] == 0))
})

test_that("profile means a structure ties together keep their standard errors", {
  fit <- clark_fit("FMM2-1", n_starts = 2, seed = 1, tol = 1e-10)
  profiles <- get_results(fit, "profiles")
  expect_true(all(is.finite(profiles$mean_standard_error)))
  expect_true(all(profiles$mean_standard_error > 0))
  # The first profile's means are the shared intercepts.
  intercepts <- get_results(fit, "intercepts")
  first <- profiles$profile == 1L
  expect_equal(profiles$mean_standard_error[first],
               intercepts$standard_error[intercepts$profile == 1L], tolerance = 1e-8)
})

test_that("the factor tables of a weighted fit take parameter_inference()'s default", {
  frame <- clark_data()
  frame$w <- rep(c(0.6, 1.4), length.out = nrow(frame))
  fit <- fmm(frame, fmm_vars, n_profiles = 2, weights = "w", n_starts = 2, seed = 1)
  omitted <- get_results(fit, "loadings")
  robust <- get_results(fit, "loadings", vcov_type = "robust")
  expect_identical(omitted, robust)
  expect_true(any(is.finite(omitted$standard_error)))
  expect_true("loadings" %in% names(get_results(fit, "all")))
  expect_error(get_results(fit, "loadings", vcov_type = "observed"),
               class = "latents_unsupported_weights")
})

test_that("FMM-1 is identified by its profile means, not the Ledermann bound", {
  frame <- clark_data()
  two <- c("y1", "y2")
  fit <- fmm(frame, two, n_profiles = 2, n_factors = 1, intercepts = "equal",
             factor_variances = "zero", n_starts = 5, seed = 1, tol = 1e-12)
  eei <- lpa(frame, two, n_profiles = 2, model = "EEI", n_starts = 5, seed = 1, tol = 1e-12)
  expect_identical(as.integer(fit$n_parameters), as.integer(eei$n_parameters))
  expect_equal(fit$log_likelihood, eei$log_likelihood, tolerance = 1e-6)
  # A factor covariance model on two indicators is still refused.
  expect_error(fmm(frame, two, n_profiles = 2, intercepts = "equal",
                   factor_variances = "varying"), class = "latents_unidentified")
})

test_that("a one-profile factor covariance has its standard error", {
  fit <- clark_fit("FMM2-1", n_profiles = 1, n_starts = 1, seed = 1, tol = 1e-10)
  covariances <- get_results(fit, "factor_covariances")
  expect_true(all(is.finite(covariances$standard_error)))
  expect_true(all(covariances$standard_error > 0))
})

test_that("FMM-1 keeps its loadings where the factor means give no information", {
  # Regression: equal profile means leave the factors' second moment
  # (nearly) zero, and the loading update solved it anyway: an unclassed
  # singular-system error, or loadings thrown far from where they were.
  expect_identical(.latents_hold_solve(matrix(0, 1L, 1L), 0, 0.7, 0), 0.7)
  expect_equal(.latents_hold_solve(diag(c(2, 0)), c(4, 0), c(1, 0.3), 1e-12), c(2, 0.3))
  expect_equal(.latents_hold_solve(diag(2), c(1, 2), c(0, 0), 0), c(1, 2))
  fit <- clark_fit("FMM1-1", n_starts = 2, seed = 1)
  frame <- clark_data()
  equal_means <- matrix(colMeans(frame), 2L, 6L, byrow = TRUE)
  scatter <- rep(list(stats::cov(frame) * nrow(frame) / 2), 2L)
  previous <- list(loadings = unname(fit$loadings),
                   factor_covariances = unname(fit$factor_covariances),
                   covariances = unname(fit$covariances), means = unname(fit$means))
  solved <- .latents_clark_maximize(equal_means, scatter, rep(nrow(frame) / 2, 2L),
                                    "FMM1-1", 1e-6, previous = previous, steps = 3L)
  expect_equal(solved$loadings, previous$loadings, tolerance = 1e-8)
  # At convergence a rank-deficient FMM-1 warns by class.
  flat <- fit
  flat$means[] <- equal_means
  expect_warning(.latents_warn_unspanned_factors(flat), class = "latents_unidentified")
  expect_silent(.latents_warn_unspanned_factors(fit))
})
