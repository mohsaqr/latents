# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-calibrated-fit.R's models with other R packages. They are
# here because those packages are not in Suggests.

cf_items <- c("y1", "y2", "y3")

cf_truth <- rbind(c(0.85, 0.80, 0.75), c(0.20, 0.25, 0.30))

cf_draw_items <- function(class) {
  drawn <- lapply(seq_along(cf_items), function(j) {
    ifelse(stats::runif(length(class)) < cf_truth[class, j], "yes", "no")
  })
  as.data.frame(stats::setNames(drawn, cf_items), stringsAsFactors = FALSE)
}

cf_covariate_data <- withr::with_seed(11, {
  x <- stats::rnorm(300)
  class <- 1L + (stats::runif(300) < stats::plogis(-0.3 + x))
  cbind(data.frame(x = x), cf_draw_items(class))
})

cf_covariates <- suppressMessages(lca(cf_covariate_data, cf_items, n_classes = 2,
                                      profile_covariates = "x", n_starts = 3, seed = 1,
                                      tol = 1e-10))

cf_values <- function(fit) {
  result <- as.data.frame(goodness_of_fit(fit))
  stats::setNames(result$value, result$statistic)
}

test_that("the covariate table agrees with poLCA's Gsq and Chisq", {
  skip_without_reference("poLCA")
  coded <- cf_covariate_data
  coded[cf_items] <- lapply(coded[cf_items], \(v) as.integer(factor(v)))
  reference <- withr::with_seed(3, poLCA::poLCA(
    cbind(y1, y2, y3) ~ x, data = coded, nclass = 2, nrep = 5, tol = 1e-12,
    maxiter = 20000, verbose = FALSE))
  # Absolute tolerances, fixed in the kit README before the comparison.
  expect_reference(cf_covariates$log_likelihood, reference$llik, reference = "poLCA", covers = "lca()",
                   quantity = "log likelihood, two classes with a covariate", tolerance = 1e-5,
                   measure = "absolute")
  values <- cf_values(cf_covariates)
  expect_reference(values[["likelihood_ratio"]], reference$Gsq, reference = "poLCA",
                   covers = "goodness_of_fit()", quantity = "likelihood-ratio statistic (G-squared) with a covariate",
                   tolerance = 1e-3, measure = "absolute")
  expect_reference(values[["pearson"]], reference$Chisq, reference = "poLCA",
                   covers = "goodness_of_fit()", quantity = "Pearson chi-squared statistic with a covariate",
                   tolerance = 1e-3, measure = "absolute")
})
