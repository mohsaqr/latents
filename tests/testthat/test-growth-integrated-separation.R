# The separation warning of a mixture regression of a binary outcome with a
# random intercept (R/growth-integrated.R, `.gi_separated_classes()`): a class
# whose outcome the predictors determine has coefficients with no finite
# maximum. Nothing but the warning depends on it.

skip_on_cran()

# 60 clusters of 8; in the last 12 the outcome is 1 exactly where x > 0.3.
separating_data <- function(separated = TRUE, seed = 41L) {
  set.seed(seed)
  id <- rep(seq_len(60), each = 8)
  x <- stats::rnorm(length(id))
  second <- id > 48
  eta <- ifelse(second, 1 - 1.5 * x, -0.3 + 0.8 * x) + stats::rnorm(60, 0, 0.6)[id]
  y <- stats::rbinom(length(id), 1L, stats::plogis(eta))
  if (separated) y[second] <- as.integer(x[second] > 0.3)
  data.frame(id = id, x = x, y = y)
}

separation_fit <- function(data, ...) {
  mixture_regression(y ~ x, data, n_classes = 2, family = "binomial", id = "id",
                     class_level = "group", random = "intercept",
                     random_covariance = "equal", n_starts = 4, seed = 1, ...)
}

warning_classes <- function(expr) {
  seen <- character()
  withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, class(w)[[1L]])
    invokeRestart("muffleWarning")
  })
  seen
}

test_that("a class that a predictor separates is warned about by its number", {
  data <- separating_data()
  raised <- NULL
  fit <- withCallingHandlers(separation_fit(data), latents_separation = function(w) {
    raised <<- w
    invokeRestart("muffleWarning")
  })
  expect_s3_class(raised, "latents_separation")
  steep <- which.max(abs(fit$params$beta["x", ]))
  expect_match(conditionMessage(raised), sprintf("^Class %d:", steep))
  expect_match(conditionMessage(raised), "no finite estimate", fixed = TRUE)
})

test_that("the fit is the same with and without the warning", {
  data <- separating_data()
  warned <- suppressWarnings(separation_fit(data), classes = "latents_separation")
  local_mocked_bindings(.gi_warn_separation = function(...) invisible(NULL))
  silent <- separation_fit(data)
  expect_identical(coef(warned), coef(silent))
  expect_identical(logLik(warned), logLik(silent))
  expect_identical(vcov(warned), vcov(silent))
  expect_identical(as.data.frame(warned), as.data.frame(silent))
  expect_identical(warned$converged, silent$converged)
})

test_that("ordinary fits are not warned about, whatever the predictor's units", {
  invisible(lapply(1:6, function(seed) {
    data <- separating_data(separated = FALSE, seed = seed)
    expect_false("latents_separation" %in% warning_classes(separation_fit(data)),
                 label = sprintf("seed %d warns", seed))
  }))
  data <- separating_data(separated = FALSE)
  small_units <- transform(data, x = x / 1000)
  expect_false("latents_separation" %in% warning_classes(
    fit <- separation_fit(small_units)))
  expect_gt(max(abs(fit$params$beta["x", ])), 500)
})

test_that("the rule follows the fitted logits and the curvature, class by class", {
  set.seed(5)
  x <- seq(-2, 2, length.out = 80)
  spec <- list(family = "binomial", link = "logit", n = 80L, n_classes = 3L,
               x = cbind(`(Intercept)` = 1, x = x), z = matrix(0, 80L, 0L),
               trials = rep(1, 80), group_index = rep(1:20, 4), offset = rep(0, 80))
  posterior <- matrix(1 / 3, 20L, 3L)
  separated <- function(beta, ...) {
    .gi_separated_classes(utils::modifyList(spec, list(...)),
                          list(beta = beta, common = numeric()), posterior)
  }
  # A steep but finite class, a logit beyond 30, an intercept that ran off.
  expect_identical(separated(cbind(c(0, 5), c(0, 1), c(1, -1))), integer())
  expect_identical(separated(cbind(c(0, 5), c(0, 200), c(1, -1))), 2L)
  expect_identical(separated(cbind(c(0, 1), c(0, 1), c(-25, 0))), 3L)
  expect_identical(separated(cbind(c(0, 5), c(0, 200), c(1, -1)), family = "poisson"),
                   integer())
})
