# enumerate_fmm(): each candidate is fitted with the search of fmm()
# (R/factor-mixture-enumeration.R).

skip_on_cran()

enumerate_search_data <- function(n = 400L, seed = 21L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.4, 0.6))
  score <- stats::rnorm(n) * c(1, 0.7)[profile] + c(0, 1.5)[profile]
  loadings <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75)
  values <- outer(score, loadings) + matrix(stats::rnorm(n * 6L, sd = 0.6), n, 6L)
  stats::setNames(as.data.frame(values), paste0("y", seq_len(6L)))
}
enumerate_search_vars <- paste0("y", seq_len(6L))


test_that("enumerate_fmm() fits each candidate with the search of fmm()", {
  frame <- enumerate_search_data(n = 250L, seed = 4L)
  grid <- quietly(enumerate_fmm(frame, enumerate_search_vars, n_profiles = 2,
                                model = c("CCU", "FMM-2", "FMM-3"), seed = 3))
  table <- get_candidates(grid)
  switches <- list(CCU = list(),
                   "FMM-2" = list(intercepts = "equal", factor_variances = "varying"),
                   "FMM-3" = list(intercepts = "varying", factor_variances = "varying"))
  invisible(lapply(names(switches), \(model) {
    alone <- quietly(do.call(fmm, c(list(frame, enumerate_search_vars, n_profiles = 2, seed = 3),
                                    switches[[model]])))
    candidate <- grid$fits[[which(table$model == alone$covariance_structure)]]
    # The same search, the same seed: the same maximum, to the finish's precision.
    expect_equal(candidate$log_likelihood, alone$log_likelihood, tolerance = 1e-10)
    expect_identical(candidate$n_starts, alone$n_starts)
    expect_identical(candidate$search, alone$search)
  }))
  # A control that is given is the candidate's.
  few <- quietly(enumerate_fmm(frame, enumerate_search_vars, n_profiles = 2, model = "CCU", seed = 3,
                               n_starts = 2, search = "kmeans"))
  expect_identical(few$fits[[1L]]$n_starts, 2L)
  expect_identical(few$fits[[1L]]$search, "kmeans")
  # The recorded call names the controls that were given, not the defaults.
  expect_false("search" %in% names(as.list(grid$fits[[1L]]$call)))
})
