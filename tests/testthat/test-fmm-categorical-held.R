# A fault of the review of 2026-12-24, held here while it failed and mended
# since: the bound of `min_variance` on a covariance matrix of several
# factors depended on the order of the factors. The search now runs on the
# factors' standard deviations and the partial correlations of their
# correlation matrix, and the bound is on each factor's own variance.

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
