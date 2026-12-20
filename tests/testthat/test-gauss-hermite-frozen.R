# The Gauss-Hermite paths are as they were before the Monte Carlo rule became
# a value of `integration_points` (EST-06): the rules, an adaptive integral
# and four growth mixtures (helper-gauss-hermite-frozen.R) against the values
# the package gave at 47992a42 (version 1.8.5), stored to the last bit in
# fixtures/gauss-hermite-frozen.rds.

skip_on_cran()

# The product rule as it stood at 47992a42, copied whole: the released rule
# is this function of `.agh_hermite()`, on every platform.
frozen_agh_rule <- function(n_points, n_random, prune = 0) {
  base <- latents:::.agh_hermite(n_points)
  grid <- as.matrix(expand.grid(rep(list(base$nodes), n_random), KEEP.OUT.ATTRS = FALSE))
  log_w <- rowSums(as.matrix(expand.grid(rep(list(log(base$weights)), n_random),
                                         KEEP.OUT.ATTRS = FALSE)))
  keep <- log_w >= max(log_w) + log(prune)
  grid <- grid[keep, , drop = FALSE]
  log_w <- log_w[keep]
  dimnames(grid) <- NULL
  list(nodes = grid,
       log_weight = log_w - rowSums(stats::dnorm(grid, log = TRUE)),
       n_points = as.integer(n_points), n_random = as.integer(n_random))
}

test_that("the product Gauss-Hermite rule is the released one, bit for bit", {
  settings <- list(c(15, 1), c(11, 2), c(7, 3), c(3, 1), c(50, 1), c(5, 3))
  invisible(lapply(settings, function(setting) {
    expect_identical(latents:::.agh_rule(setting[1L], setting[2L]),
                     frozen_agh_rule(setting[1L], setting[2L]))
  }))
  expect_identical(latents:::.agh_rule(15L, 2L, prune = 1e-12),
                   frozen_agh_rule(15L, 2L, prune = 1e-12))
  # A Gauss-Hermite specification carries no trace of the Monte Carlo rule.
  expect_null(latents:::.agh_rule(15L, 2L)$method)
})

test_that("Gauss-Hermite fits reproduce the values stored before the change", {
  stored <- readRDS(test_path("fixtures", "gauss-hermite-frozen.rds"))
  now <- suppressWarnings(gauss_hermite_frozen_values())
  # Bit for bit on the platform the values were stored on (the Linux machine
  # the tests run on); elsewhere the linear algebra library and libm differ
  # in the last bits, and the comparison is to 1e-6 (a search's stopping
  # point, at a tolerance of that order, moves by more than rounding).
  same_platform <- identical(now$platform, stored$platform)
  compare <- function(actual, expected) {
    if (same_platform) expect_identical(actual, expected) else
      expect_equal(actual, expected, tolerance = 1e-6)
  }
  compare(now$rules, stored$rules)
  compare(now$integral, stored$integral)
  fits <- c("binomial_intercept", "poisson_slope", "ordinal_intercept_7",
            "binomial_quadratic_5")
  invisible(lapply(fits, function(name) {
    compare(now[[name]]$rule, stored[[name]]$rule)
    expect_identical(now[[name]]$integration_points, stored[[name]]$integration_points)
    compare(now[[name]]$log_likelihood, stored[[name]]$log_likelihood)
    compare(now[[name]]$quadrature_change, stored[[name]]$quadrature_change)
    if (same_platform) {
      expect_identical(now[[name]]$estimates, stored[[name]]$estimates)
      expect_identical(now[[name]]$posterior, stored[[name]]$posterior)
    } else {
      expect_equal(now[[name]]$posterior, stored[[name]]$posterior, tolerance = 1e-4)
    }
  }))
  if (!same_platform) {
    message("Gauss-Hermite frozen values: compared to tolerance, not bit for bit (",
            now$platform$platform, ", stored on ", stored$platform$platform, ")")
  }
})

test_that("a Gauss-Hermite fit's table and specification are unchanged in shape", {
  data <- gauss_hermite_frozen_data("ordinal", 150L, 5L)
  fit <- mixture_regression(y ~ time + x, data = data, n_classes = 2, family = "ordinal",
                            id = "id", class_level = "group", common = ~ x,
                            random = "intercept", n_starts = 2, seed = 1,
                            vcov_type = "none", integration_points = 7)
  table <- as.data.frame(get_results(fit, "fit"))
  expect_identical(names(table), c(
    "n_classes", "n_persons", "n_observations", "family", "random", "random_covariance",
    "integration_points", "n_parameters", "log_likelihood", "aic", "bic", "bic_rows",
    "sabic", "icl", "entropy", "smallest_share", "quadrature_change", "converged",
    "n_best_replicated", "random_boundary"))
  expect_null(fit$spec$integration_seed)
  expect_null(fit$integration_se)
})
