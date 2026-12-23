# The lower bound of the scale matrices of skew-normal and skew-t profiles
# (R/lpa-distribution.R): a profile that runs to a singular scale ends on
# `min_variance` as a boundary fit.

# A half-normal sample: every value on one side of the location, so the
# likelihood of one skew-normal profile rises as its scale falls to zero.
half_normal_sample <- function() {
  set.seed(31)
  data.frame(a = abs(rnorm(150)))
}

test_that("scale matrices below the bound are put on it, others are left as they are", {
  inside <- matrix(c(2, 0.5, 0.5, 1), 2)
  thin <- tcrossprod(c(1, 1)) + diag(1e-9, 2)
  full <- list(min_variance = 1e-3, covariance_model = "full")
  bounded <- .lpa_bound_scales(list(inside, thin), full)
  expect_identical(bounded[[1L]], inside)
  expect_equal(eigen(bounded[[2L]], symmetric = TRUE)$values, c(2 + 1e-9, 1e-3), tolerance = 1e-10)
  expect_equal(eigen(bounded[[2L]], symmetric = TRUE)$vectors[, 1L]^2, c(0.5, 0.5), tolerance = 1e-8)
  diagonal <- list(min_variance = 1e-3, covariance_model = "diagonal")
  expect_identical(.lpa_bound_scales(list(diag(c(2, 1e-6))), diagonal)[[1L]], diag(c(2, 1e-3)))
  expect_identical(.lpa_bound_scales(list(diag(c(2, 1))), diagonal)[[1L]], diag(c(2, 1)))
  # No bound in the design: nothing is changed.
  expect_identical(.lpa_bound_scales(list(thin), list(covariance_model = "full"))[[1L]], thin)
  expect_true(.lpa_scales_at_bound(bounded, 1e-3))
  expect_false(.lpa_scales_at_bound(list(inside), 1e-3))
})

test_that("a skew-normal profile that runs to a singular scale ends as a boundary fit", {
  data <- half_normal_sample()
  expect_warning(
    fit <- lpa(data, "a", 1, distribution = "skew_normal", n_starts = 1, seed = 1,
               max_iter = 5000),
    class = "latents_boundary")
  expect_true(fit$converged)
  expect_true(fit$boundary)
  expect_lt(fit$iterations, 5000L)
  # The default bound: 1e-5 of the smallest indicator variance.
  expect_equal(fit$design$min_variance, 1e-5 * stats::var(data$a), tolerance = 1e-8)
  expect_equal(fit$parameters$scales[[1L]][1L, 1L], fit$design$min_variance, tolerance = 1e-8)
  expect_true(as.data.frame(fit, what = "fit")$boundary)
  expect_true(as.data.frame(fit, what = "starts")$boundary)
  expect_output(print(fit), "Boundary fit")
  # The bound is `min_variance`: a higher one is reached and reported.
  expect_warning(
    wide <- lpa(data, "a", 1, distribution = "skew_normal", n_starts = 1, seed = 1,
                min_variance = 1e-3),
    class = "latents_boundary")
  expect_equal(wide$parameters$scales[[1L]][1L, 1L], 1e-3, tolerance = 1e-8)
})

test_that("a skew-t profile that runs to a singular scale ends as a boundary fit", {
  data <- half_normal_sample()
  expect_warning(
    fit <- lpa(data, "a", 1, distribution = "skew_t", df = 30, n_starts = 1, seed = 1,
               min_variance = 1e-3),
    class = "latents_boundary")
  expect_true(fit$converged && fit$boundary)
  expect_equal(fit$parameters$scales[[1L]][1L, 1L], 1e-3, tolerance = 1e-8)
})

test_that("a skewed fit inside the bound is not a boundary fit", {
  set.seed(21)
  data <- data.frame(a = 2 * abs(rnorm(300)) + rnorm(300, sd = 0.6),
                     b = 1.5 * abs(rnorm(300)) + rnorm(300, sd = 0.6))
  expect_no_warning(
    fit <- lpa(data, c("a", "b"), 1, distribution = "skew_normal", n_starts = 2, seed = 1))
  expect_true(fit$converged)
  expect_false(fit$boundary)
  expect_false(any(fit$starts$boundary))
  expect_false(as.data.frame(fit, what = "fit")$boundary)
  # A t fit has no bound of this kind.
  expect_false(lpa(data, c("a", "b"), 1, distribution = "t", n_starts = 1, seed = 1)$boundary)
})

test_that("boundary = \"exclude\" reports a start off the bound, or warns that there is none", {
  data <- half_normal_sample()
  # Every start of the half-normal sample ends on the bound.
  conditions <- list()
  fit <- withCallingHandlers(
    lpa(data, "a", 1, distribution = "skew_normal", n_starts = 1, seed = 1,
        min_variance = 1e-3, boundary = "exclude"),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    })
  expect_true(any(vapply(conditions, inherits, logical(1), "latents_all_starts_boundary")))
  expect_true(fit$boundary)
  expect_error(lpa(data, "a", 1, distribution = "skew_normal", boundary = "none"),
               class = "latents_bad_argument")
  # A start on the bound is set aside for one that is not.
  set.seed(4)
  mixed <- data.frame(a = c(abs(rnorm(120)), rnorm(120, 6)))
  allowed <- suppressWarnings(lpa(mixed, "a", 2, distribution = "skew_normal", n_starts = 4,
                                  seed = 1, min_variance = 1e-3))
  excluded <- suppressWarnings(lpa(mixed, "a", 2, distribution = "skew_normal", n_starts = 4,
                                   seed = 1, min_variance = 1e-3, boundary = "exclude"))
  expect_identical(allowed$starts, excluded$starts)
  if (any(!excluded$starts$boundary %in% TRUE & is.finite(excluded$starts$log_likelihood))) {
    expect_false(excluded$boundary)
    expect_equal(excluded$log_likelihood,
                 max(excluded$starts$log_likelihood[!excluded$starts$boundary %in% TRUE]))
  } else {
    expect_true(excluded$boundary)
  }
})

test_that("a grid over distributions reports a boundary candidate", {
  data <- half_normal_sample()
  grid <- suppressWarnings(enumerate_lpa(data, "a", 1, distribution = c("normal", "skew_normal"),
                                         n_starts = 1, seed = 1, min_variance = 1e-3))
  table <- as.data.frame(get_candidates(grid))
  expect_true(all(table$boundary[table$distribution == "skew_normal"]))
  expect_false(any(table$boundary[table$distribution == "normal"]))
  expect_true(all(table$converged))
})

test_that("two or more skewed profiles get a start from an inner and an outer shell", {
  set.seed(8)
  y <- cbind(a = rnorm(200), b = rnorm(200))
  two <- .lpa_shell_partition(y, 2L)
  expect_identical(sort(unique(two)), 1:2)
  distance <- stats::mahalanobis(y, colMeans(y), stats::cov(y))
  expect_identical(two, 1L + (distance > stats::median(distance)))
  # Three profiles: the largest of two k-means groups is the one cut.
  shifted <- rbind(y, cbind(a = rnorm(60, 8), b = rnorm(60, 8)))
  three <- .lpa_shell_partition(shifted, 3L)
  expect_identical(sort(unique(three)), 1:3)
  expect_true(all(three[201:260] == three[[201L]]))
  expect_identical(as.integer(table(three[1:200])), c(100L, 100L))
  # A group without an invertible covariance matrix has no shells.
  expect_null(.lpa_shell_partition(cbind(a = 1:10, b = 1:10) + 0, 2L))
  data <- as.data.frame(y)
  fit <- suppressWarnings(lpa(data, c("a", "b"), 2, distribution = "skew_normal", n_starts = 2,
                              seed = 1, max_iter = 30))
  expect_identical(nrow(fit$starts), 3L)
  expect_identical(fit$log_likelihood, max(fit$starts$log_likelihood))
  expect_identical(nrow(suppressWarnings(
    lpa(data, c("a", "b"), 2, distribution = "skew_normal", n_starts = 1, seed = 1,
        max_iter = 30))$starts), 1L)
  expect_identical(nrow(suppressWarnings(
    lpa(data, c("a", "b"), 2, distribution = "t", n_starts = 2, seed = 1, max_iter = 30))$starts), 2L)
})
