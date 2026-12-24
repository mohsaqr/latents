# Faults of the review of 2026-12-24 in lines that a change under way
# rewrites (the bounds of a factor covariance matrix, a correlation of one,
# the count of replications). Each test fails on features fc64739f; the
# fixes wait for that change.

held_sample <- function(n = 200, seed = 21) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  profile <- rbinom(n, 1, 0.5) + 1L
  first <- rnorm(n)
  f <- cbind(first, 0.4 * first + sqrt(1 - 0.16) * rnorm(n))
  thresholds <- rbind(c(-1.2, -0.8, -1, 1.1, 0.9, 1.3), c(1.2, 0.8, 1, -1.1, -0.9, -1.3))
  loadings <- c(1.2, 1, 1.4, 1.1, 1.3, 0.9)
  values <- vapply(1:6, function(item) {
    rbinom(n, 1, plogis(loadings[item] * f[, (item > 3) + 1L] - thresholds[profile, item]))
  }, numeric(n))
  frame <- as.data.frame(values)
  names(frame) <- paste0("u", 1:6)
  frame
}
held_sets <- list(verbal = c("u1", "u2", "u3"), spatial = c("u4", "u5", "u6"))

test_that("min_variance admits the same covariance matrices in either order of the factors (finding 4)", {
  vars <- paste0("u", 1:6)
  spec <- .fmc_working(.fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "equal", "varying",
                                 "varying", "adjacent", .latents_fmm_factors(held_sets, vars)))
  positions <- .fmq_holders(spec)[[1L]]$positions
  lower <- .fmc_lower(spec, 1e-4)[positions]
  # Whether a matrix is within the bounds of the scale the search runs on.
  admitted <- function(covariance) all(.fmq_chart_inverse(covariance, "free", 2L) >= lower)
  # Variances of 1 and 0.001, both above the bound, correlated at 0.96.
  covariance <- matrix(c(1, 0.96 * sqrt(0.001), 0.96 * sqrt(0.001), 0.001), 2, 2)
  expect_identical(admitted(covariance), admitted(covariance[2:1, 2:1]))
})

test_that("factors correlated at exactly one are reported as a fit at the edge, not an error (S5)", {
  data <- held_sample()
  # The start's correlation where its hyperbolic tangent is one in doubles.
  draw <- .fmc_start
  testthat::local_mocked_bindings(.fmc_start = function(spec, design) {
    theta <- draw(spec, design)
    theta[spec$covariance[[1L]]$covariance] <- 20
    theta
  })
  fit <- suppressWarnings(fmm(data, names(data), n_profiles = 2, n_factors = held_sets,
                              categorical = names(data), n_starts = 1, n_screen = 1, seed = 5,
                              max_iter = 0))
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_equal(unname(fit$parameters$covariances[[1L]][1, 2]), 1, tolerance = 1e-8)
  expect_true(fit$boundary)
})

test_that("the replications counted are those of the reported start (finding 13a)", {
  data <- held_sample()
  # Two starts that did not converge, ten above the one that is reported.
  search <- .fmc_search
  testthat::local_mocked_bindings(.fmc_search = function(context) {
    found <- search(context)
    others <- which(!found$table$selected & !is.na(found$table$log_likelihood))
    stopifnot(length(others) == 2L)
    found$table$log_likelihood[others] <-
      found$table$log_likelihood[found$table$selected] + 10
    found$table$converged[others] <- FALSE
    found
  })
  fit <- suppressWarnings(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                              n_starts = 3, n_screen = 3, seed = 3))
  expect_identical(sum(fit$starts$selected), 1L)
  expect_identical(fit$n_best_replicated, 1L)
})
