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
