# fmm(): starts that vary the factor parameters (R/factor-mixture-starts.R).
# A start of the profile engine is a partition, and its loadings are a fixed
# function of it: with one profile every start was the same start. Checked
# here: which starts are varied, that the varied start is a point of the
# model, that the other starts keep their random numbers, and that a nested
# model does not end above the larger one on the data of the review that
# found it (fmm review of 2026-12-24, F3).

skip_on_cran()

test_that("with one profile every start after the first is varied, otherwise half of the second pool", {
  expect_false(.latents_fmm_varies(1L, 1L, NULL))
  expect_true(all(vapply(2:6, .latents_fmm_varies, logical(1), n_profiles = 1L, screen = NULL)))
  screen <- list(n_pool = 150L)
  expect_false(any(vapply(1:150, .latents_fmm_varies, logical(1), n_profiles = 2L, screen = screen)))
  second <- .latents_fmm_second_pool(screen, 3L)
  varied <- vapply(1:500, .latents_fmm_varies, logical(1), n_profiles = 3L, screen = second)
  expect_false(any(varied[1:150]))
  expect_identical(which(varied), seq(151L, 499L, by = 2L))
})

test_that("the draws of a varied start leave the session's random numbers as they were", {
  set.seed(5)
  before <- .Random.seed
  first <- .latents_own_stream(3L, 7L, \() stats::rnorm(4))
  expect_identical(.Random.seed, before)
  expect_identical(.latents_own_stream(3L, 7L, \() stats::rnorm(4)), first)
  expect_false(identical(.latents_own_stream(3L, 8L, \() stats::rnorm(4)), first))
  expect_false(identical(.latents_own_stream(4L, 7L, \() stats::rnorm(4)), first))
  # Without a seed the session's stream is used, and moves.
  .latents_own_stream(NULL, 7L, \() stats::rnorm(4))
  expect_false(identical(.Random.seed, before))
})

starts_frame <- function(n = 300L, seed = 9L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE)
  score <- stats::rnorm(n, c(0, 2)[profile], c(1, 0.6)[profile])
  values <- outer(score, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
  list(frame = stats::setNames(as.data.frame(values), paste0("y", 1:5)), profile = profile)
}
# A start as the engine draws it: the moments of a partition.
starts_initial <- function(drawn) {
  x <- as.matrix(drawn$frame)
  blocks <- lapply(1:2, \(k) stats::cov(x[drawn$profile == k, ]))
  list(means = t(vapply(1:2, \(k) colMeans(x[drawn$profile == k, ]), numeric(5))),
       variances = t(vapply(blocks, diag, numeric(5))),
       covariances = array(unlist(blocks), c(5L, 5L, 2L)),
       profile_probabilities = matrix(as.vector(table(drawn$profile)) / nrow(x), 1L),
       group_probabilities = 1)
}

test_that("a varied start is a point of its model, and the same for the same seed", {
  drawn <- starts_frame()
  initial <- starts_initial(drawn)
  structures <- list(
    mfa = quietly(fmm(drawn$frame, names(drawn$frame), loadings = "varying",
                      variance_model = "varying", n_starts = 1, seed = 1))$covariance_structure,
    shared = quietly(fmm(drawn$frame, names(drawn$frame), n_starts = 1,
                         seed = 1))$covariance_structure,
    clark = quietly(fmm(drawn$frame, names(drawn$frame), factor_variances = "varying",
                        n_starts = 1, seed = 1))$covariance_structure)
  invisible(lapply(structures, \(structure) {
    varied <- .latents_fmm_vary_start(initial, structure, 1e-6, 4L, 12L)
    expect_identical(.latents_fmm_vary_start(initial, structure, 1e-6, 4L, 12L), varied)
    expect_false(identical(.latents_fmm_vary_start(initial, structure, 1e-6, 4L, 13L)$loadings,
                           varied$loadings))
    # The partition's means and shares are the start's still.
    expect_identical(varied$means, initial$means)
    expect_identical(varied$profile_probabilities, initial$profile_probabilities)
    factor <- .latents_factor_structure(structure)
    invisible(lapply(1:2, \(k) {
      loadings <- matrix(varied$loadings[, , k], 5L, 1L)
      phi <- if (is.null(varied$factor_covariances)) diag(1) else
        matrix(varied$factor_covariances[, , k], 1L, 1L)
      rest <- varied$covariances[, , k] - loadings %*% phi %*% t(loadings)
      # What the loadings leave is diagonal and positive: unique variances.
      expect_equal(rest[upper.tri(rest)], rep(0, 10L), tolerance = 1e-12)
      expect_true(all(diag(rest) >= 1e-6 * (1 - 1e-8)))
      expect_equal(unname(varied$variances[k, ]), diag(varied$covariances[, , k]),
                   tolerance = 1e-12)
      expect_gt(phi[1L, 1L], 0)
    }))
    # Clark's reference indicator keeps its loading of one.
    if (identical(factor$family, "clark")) {
      expect_identical(varied$loadings[1L, 1L, ], c(1, 1))
    }
    # What the structure holds equal is moved by one draw.
    if (factor$loadings_shared) {
      expect_identical(varied$loadings[, , 1L], varied$loadings[, , 2L])
    } else {
      expect_false(identical(varied$loadings[, , 1L], varied$loadings[, , 2L]))
    }
  }))
  # No factors, or no covariances in the start: nothing to vary.
  expect_identical(.latents_fmm_vary_start(initial["means"], structures$mfa, 1e-6, 4L, 12L),
                   initial["means"])
})

test_that("with one profile the starts are no longer one start, and a nested model does not end above the larger", {
  skip_if_not_installed("MASS")
  # The data of the review (run/a3.R): two correlated factors, the rows
  # shifted by a binary variable the model does not have. Until latents
  # 1.8.13 every start ended at -4460.90 with varying factor variances
  # (19 parameters) and the model with uncorrelated factors of variance one
  # (18) at -4434.28. That smaller model is factor_variances = "uncorrelated":
  # since 1.8.15 "equal" gives the factors of a list a correlation, one
  # parameter more, and is no longer nested in "varying".
  set.seed(1)
  n <- 500
  eta <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .6, .6, 1), 2))
  loadings <- cbind(c(.9, .8, .7, 0, 0, 0), c(0, 0, 0, .9, .8, .7))
  base <- as.data.frame(eta %*% t(loadings) + matrix(stats::rnorm(n * 6, sd = .6), n))
  names(base) <- paste0("y", 1:6)
  z <- stats::rbinom(n, 1, .5)
  frame <- as.data.frame(as.matrix(base) + outer(z, c(2, 2, 2, -2, 2, 0)))
  sets <- list(f1 = c("y1", "y2", "y3"), f2 = c("y4", "y5", "y6"))
  expected <- c(.multilpa_expected_warnings, "latents_all_starts_boundary")
  fit <- function(variances, seed) {
    quietly(fmm(frame, names(frame), n_profiles = 1, n_factors = sets,
                factor_variances = variances, n_starts = 6, seed = seed), expected)
  }
  invisible(lapply(1:2, \(seed) {
    smaller <- fit("uncorrelated", seed)
    larger <- fit("varying", seed)
    expect_identical(larger$n_parameters, smaller$n_parameters + 1L)
    expect_gte(larger$log_likelihood, smaller$log_likelihood - 1e-6)
    # The final starts are not six copies of one start.
    starts <- get_results(larger, "starts")
    expect_gt(length(unique(round(starts$screened_log_likelihood, 6))), 1L)
  }))
})
