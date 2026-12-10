# fmm(): mixtures of factor analysers (R/factor-mixture.R). The likelihood
# identities and the invariances are checked here; equivalence with pgmm,
# OpenMx and Mplus is in equivalence/test-fmm-oracles.R.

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
  fit <- fmm(fmm_data(), fmm_vars, n_factors = 2, loadings = "varying",
             variance_model = "varying", n_starts = 3, seed = 2)
  # The data have one factor, so the second is flat and EM stops while the
  # score is still a few percent of a standard error: the tables say so.
  expect_warning(loadings <- get_results(fit, "loadings"),
                 class = "latents_unconverged")
  expect_warning(unique_variances <- get_results(fit, "unique_variances"),
                 class = "latents_unconverged")
  expect_identical(nrow(loadings), 2L * 6L * 2L)
  expect_identical(names(loadings),
                   c("profile", "indicator", "factor", "loading", "standard_error"))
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

test_that("refitting verbs refuse a mixture of factor analysers", {
  fit <- fmm(fmm_data(), fmm_vars, n_starts = 2, seed = 1)
  expect_error(parameter_inference(fit, method = "bootstrap", iter = 2),
               class = "latents_unsupported_inference")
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
# Clark et al.'s (2013) factor mixture models FMM-1 to FMM-5
# (R/factor-mixture-clark.R).

# Two profiles that differ in their factor mean and variance under equal
# intercepts and loadings: FMM-3.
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
  "FMM2-1" = list(intercepts = "equal", factor_variances = "equal"),
  "FMM3-1" = list(intercepts = "equal", factor_variances = "varying"),
  "FMM4-1" = list(factor_variances = "varying"),
  "FMM5-1" = list(loadings = "varying", factor_variances = "varying"),
  "FMM5R-1" = list(loadings = "varying", variance_model = "varying",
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
                   "FMM3R-2")
  expect_identical(.latents_fmm_code("varying", "equal", "varying", "equal", 1L, 2L),
                   "UCU-1")
})

test_that("the Clark models count the parameters of Clark et al. and pgmm", {
  counts <- vapply(names(clark_switches), function(code) {
    .multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full", structure = code)
  }, numeric(1))
  # equivalence/fmm-oracles/models.csv, as Mplus counts them.
  expect_identical(unname(counts), c(19, 20, 21, 26, 31, 37))
  # Exploratory loadings with q = 2: FMM-5 and FMM-5R are pgmm's UCU and UUU.
  expect_equal(.multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full",
                                          structure = "FMM5-2"), 41)
  expect_equal(.multilpa_count_parameters(2L, 1L, 6L, NULL, "equal", "full",
                                          structure = "FMM5R-2"), 47)
  fit <- clark_fit("FMM3-1", n_starts = 2, seed = 1)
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

test_that("FMM-5 and FMM-5R are the mixtures of factor analysers UCU and UUU", {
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

test_that("one profile of FMM-2 and FMM-4 is stats::factanal()", {
  frame <- clark_data(seed = 4L)
  reference <- stats::factanal(frame, factors = 1, control = list(
    lower = 1e-8, opt = list(maxit = 10000, factr = 1)))
  spread <- sqrt(colMeans(sweep(as.matrix(frame), 2L, colMeans(frame))^2))
  sigma <- diag(spread) %*% (tcrossprod(reference$loadings) +
                               diag(reference$uniquenesses)) %*% diag(spread)
  invisible(lapply(c("FMM2-1", "FMM4-1"), function(code) {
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
  fit <- clark_fit("FMM3-1", n_starts = 3, seed = 2, tol = 1e-12)
  intercepts <- get_results(fit, "intercepts")
  loadings <- get_results(fit, "loadings")
  factor_means <- get_results(fit, "factor_means")
  covariances <- get_results(fit, "factor_covariances")
  unique_variances <- get_results(fit, "unique_variances")
  expect_identical(names(factor_means), c("profile", "factor", "mean", "standard_error"))
  expect_identical(names(covariances),
                   c("profile", "factor", "with", "covariance", "standard_error"))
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
  fit <- clark_fit("FMM2-1", n_starts = 3, seed = 2, tol = 1e-12)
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
  fit <- clark_fit("FMM3-1", n_starts = 2, seed = 2)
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
  fit <- clark_fit("FMM3-1", n_starts = 3, seed = 2, tol = 1e-12)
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
  # A broken step is no longer monotone, so starts may fail as well.
  broken <- withCallingHandlers(
    without_unconverged(clark_fit("FMM1-1", frame, n_starts = 3, seed = 1, max_iter = 200)),
    latents_failed_starts = function(w) invokeRestart("muffleWarning"))
  expect_gt(reference$log_likelihood - broken$log_likelihood, 1)
})

test_that("printing names the Clark model", {
  fit <- clark_fit("FMM3-1", n_starts = 2, seed = 1, tol = 1e-12)
  output <- capture.output(print(fit))
  expect_match(output[1], "Factor mixture model FMM-3 (Clark et al., 2013)", fixed = TRUE)
  expect_match(output[2], "factor variances varying", fixed = TRUE)
  expect_match(output[2], "(FMM3-1)", fixed = TRUE)
  expect_true(all(c("intercepts", "factor_means", "factor_covariances") %in%
                    names(get_results(fit, "all"))))
})

test_that("structure codes of other models parse to nothing, silently", {
  # Regression: the factor parser coerced every code to a factor count, so
  # each lpa() fit raised "NAs introduced by coercion".
  invisible(lapply(c("VVV", "EEI", "E", "CUUU-1", "FMM6-1", "FMM-1"), function(code) {
    expect_no_warning(parsed <- .latents_factor_structure(code))
    expect_null(parsed)
  }))
  expect_no_warning(lpa(clark_data(), fmm_vars, n_profiles = 2, model = "VVV",
                        n_starts = 1, seed = 1))
  expect_identical(.latents_factor_structure("FMM5R-2")$n_factors, 2L)
  expect_identical(.latents_factor_structure("CUU-3")$family, "mfa")
})
