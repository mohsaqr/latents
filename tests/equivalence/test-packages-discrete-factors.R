# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-discrete-factors.R's models with other R packages. They are
# here because those packages are not in Suggests.


test_that("one factor with two levels is the two-class model (D1)", {
  set.seed(1401)
  class <- sample.int(2, 600, replace = TRUE, prob = c(0.6, 0.4))
  probability <- rbind(c(0.15, 0.2, 0.1, 0.25, 0.3), c(0.8, 0.7, 0.85, 0.75, 0.6))
  data <- setNames(as.data.frame((matrix(runif(600 * 5), 600) < probability[class, ]) + 0L),
                   sprintf("y%d", 1:5))
  vars <- names(data)
  factor_fit <- lca(data, vars, factor_levels = 2, seed = 21)
  class_fit <- lca(data, vars, n_classes = 2, seed = 21)
  expect_s3_class(factor_fit, "latents_discrete_factors")
  expect_lt(max(abs(as.numeric(logLik(factor_fit)) -
                     as.numeric(logLik(class_fit)))), 1e-5)
  expect_identical(attr(logLik(factor_fit), "df"), 11L)

  implied <- as.data.frame(factor_fit, what = "probabilities")
  free <- get_results(class_fit, "responses")
  yes_factor <- subset(implied, category == "1")
  yes_free <- free[as.character(free$category) == "1", ]
  factor_matrix <- matrix(yes_factor$probability, nrow = 2,
                          dimnames = list(NULL, unique(yes_factor$indicator)))
  free_matrix <- tapply(yes_free$probability,
                        list(yes_free$profile, as.character(yes_free$indicator)), mean)[, vars]
  free_matrix <- free_matrix[order(rowSums(free_matrix)), ]
  factor_matrix <- factor_matrix[order(rowSums(factor_matrix)), ]
  expect_lt(max(abs(unname(factor_matrix) -
                     unname(free_matrix))), 1e-3)

  skip_without_reference("poLCA")
  recoded <- as.data.frame(lapply(data, \(x) x + 1L))
  set.seed(3)
  reference <- poLCA::poLCA(cbind(y1, y2, y3, y4, y5) ~ 1, recoded, nclass = 2,
                            nrep = 5, verbose = FALSE, tol = 1e-12, maxiter = 5000)
  # 1e-5: two programs' EM maxima of the same two-class model.
  expect_reference(as.numeric(logLik(factor_fit)), reference$llik, reference = "poLCA",
                   covers = c("lca()", "logLik.latents_discrete_factors()"),
                   quantity = "log likelihood, one factor with two levels", tolerance = 1e-5,
                   measure = "absolute")
})
