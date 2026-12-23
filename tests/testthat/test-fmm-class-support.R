# get_checks() on a factor mixture: the smallest class against the number of
# parameters a class has of its own (R/diagnostics-checks.R,
# `.latents_factor_class_support()`).

skip_on_cran()

test_that("get_checks() sets the smallest class of a factor mixture against its own parameters", {
  set.seed(21)
  n <- 300L
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.8, 0.2))
  factor <- stats::rnorm(n, c(0, 2.5)[profile])
  frame <- as.data.frame(vapply(1:5, \(j) 0.8 * factor + stats::rnorm(n, 0, 0.5), numeric(n)))
  names(frame) <- paste0("y", 1:5)
  fit <- quietly(fmm(frame, names(frame), loadings = "varying", variance_model = "varying",
                     n_starts = 4, seed = 1))
  checks <- get_checks(fit)
  row <- checks[checks$check == "smallest class against its own parameters", ]
  expect_identical(nrow(row), 1L)
  # UUU with five indicators: five means, five loadings, five unique variances.
  own <- .latents_profile_parameters(5L, fit$variance_model, fit$covariance_model,
                                     fit$covariance_structure)
  expect_identical(as.integer(own), 15L)
  counts <- colSums(fit$subject_posteriors)
  expect_equal(row$value, min(counts) / own, tolerance = 1e-8)
  expect_identical(row$status, if (min(counts) < own) "check" else "info")
  # Fewer rows than parameters is marked, more is not.
  table <- data.frame(class = c("1", "2"), estimated_n = c(290, 10))
  thin <- .latents_factor_class_support(fit, "individuals", table)
  expect_identical(thin$status, "check")
  expect_match(thin$display, "10.0 rows for 15 parameters of its own (class 2)", fixed = TRUE)
  table$estimated_n <- c(200, 100)
  expect_identical(.latents_factor_class_support(fit, "individuals", table)$status, "info")
  # No row for a level of groups, a profile model, or a structure with no
  # parameter of a class's own.
  expect_null(.latents_factor_class_support(fit, "groups", table))
  profiles <- lpa(frame, names(frame), n_profiles = 2, n_starts = 2, seed = 1)
  expect_null(.latents_factor_class_support(profiles, "individuals", table))
  expect_false("smallest class against its own parameters" %in% get_checks(profiles)$check)
})
