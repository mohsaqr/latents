# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-training-data.R's models with other R packages. They are
# here because those packages are not in Suggests.

cace_design <- function(n = 2000L, seed = 20261214L) {
  withr::with_seed(seed, {
    z <- stats::rbinom(n, 1L, 0.5)
    complier <- stats::rbinom(n, 1L, 0.6)
    d <- z * complier
    y <- ifelse(complier == 1L, 1, -0.5) + z * complier + stats::rnorm(n)
    data.frame(y = y, z = z, d = d,
               known = ifelse(z == 1L, ifelse(d == 1L, 1L, 2L), NA))
  })
}

test_that("two-stage least squares by hand is ivreg's", {
  package <- if (requireNamespace("ivreg", quietly = TRUE)) "ivreg" else "AER"
  skip_if_not_installed(package)
  data <- cace_design()
  reference <- getExportedValue(package, "ivreg")(y ~ d | z, data = data)
  wald <- stats::cov(data$y, data$z) / stats::cov(data$d, data$z)
  expect_equal(unname(stats::coef(reference)[["d"]]), wald, tolerance = 1e-8)
})
