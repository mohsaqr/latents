# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm(): a unique variance that belongs at zero (a Heywood case).
#
# EM approaches a zero variance slowly and stops near 1e-3, above
# `min_variance`: until latents 1.8.13 such a fit reported the variance as an
# estimate with an ordinary standard error and `boundary = FALSE`, 0.013 to
# 0.015 short of the maximum in the log likelihood (fmm review of 2026-12-24,
# F4). The finish of a start (R/factor-mixture-finish.R) carries it to the
# bound. Reference: lavaan::cfa(bounds = "pos.var"), the same one-class
# two-factor model with every variance kept at or above zero, on the review's
# six data sets (n = 400; the fourth indicator has loading 0.98 and unique
# standard deviation 0.1). Where lavaan's smallest unique variance is zero,
# fmm() must end at lavaan's log likelihood and say the fit is at a bound;
# everywhere its log likelihood must be lavaan's or higher.

skip_without_reference("lavaan")
skip_if_not_installed("MASS")

heywood_data <- function(seed) {
  set.seed(seed)
  n <- 400
  scores <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .5, .5, 1), 2))
  loadings <- cbind(c(.9, .8, .7, 0, 0, 0), c(0, 0, 0, .98, .6, .5))
  spread <- c(.6, .6, .6, .1, .8, .8)
  values <- scores %*% t(loadings) + matrix(stats::rnorm(n * 6), n) %*% diag(spread)
  stats::setNames(as.data.frame(values), paste0("y", 1:6))
}
heywood_sets <- list(f1 = c("y1", "y2", "y3"), f2 = c("y4", "y5", "y6"))
heywood_expected <- c(.multilpa_expected_warnings, "latents_all_starts_boundary")
heywood_cases <- lapply(1:6, \(seed) {
  data <- heywood_data(seed)
  reference <- suppressWarnings(lavaan::cfa("f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6", data,
                                            meanstructure = TRUE, std.lv = TRUE,
                                            bounds = "pos.var"))
  fit <- quietly(fmm(data, names(data), n_profiles = 1, n_factors = heywood_sets,
                     factor_variances = "varying", boundary = "allow", seed = 1),
                 heywood_expected)
  data.frame(case = sprintf("seed %d", seed),
             lavaan = as.numeric(lavaan::fitMeasures(reference, "logl")),
             lavaan_smallest = min(diag(lavaan::lavInspect(reference, "est")$theta)),
             latents = as.numeric(logLik(fit)), boundary = isTRUE(fit$boundary),
             smallest = min(get_results(fit, "unique_variances")$unique_variance))
})
heywood <- do.call(rbind, heywood_cases)

test_that("a variance lavaan holds at zero is at its bound in fmm(), with lavaan's log likelihood", {
  at_zero <- heywood[heywood$lavaan_smallest < 1e-8, ]
  stopifnot("some of the six data sets have a variance at zero" = nrow(at_zero) >= 2L)
  expect_true(all(at_zero$boundary))
  expect_true(all(at_zero$smallest <= 1e-4))
  expect_reference(data.frame(case = at_zero$case, log_likelihood = at_zero$latents),
                   data.frame(case = at_zero$case, log_likelihood = at_zero$lavaan),
                   reference = "lavaan", authority = "open-source",
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood with a unique variance at zero, one class, two factors",
                   tolerance = 1e-4, key = "case",
                   note = paste("lavaan::cfa(bounds = \"pos.var\"); fmm() holds the variance at",
                                "min_variance (1e-6 of the indicator's variance), not at zero."))
})

test_that("fmm() never ends below lavaan's bounded maximum", {
  expect_true(all(heywood$latents >= heywood$lavaan - 1e-4))
})
