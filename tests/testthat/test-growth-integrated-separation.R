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

# Separation in the membership model (`.gi_membership_separated()`): a value
# of a covariate divides the persons into the classes, so the membership
# coefficients run to infinity. 90 persons of 6 counts with a random
# intercept; the second class has the larger counts.
membership_data <- function(separated = TRUE, seed = 7L) {
  set.seed(seed)
  n <- 90L
  z <- stats::rnorm(n)
  second <- if (separated) z > 0.2 else stats::runif(n) < stats::plogis(0.8 * z)
  id <- rep(seq_len(n), each = 6L)
  time <- rep(seq(0, 1, length.out = 6L), n)
  eta <- ifelse(second, 2.2, 0)[id] + 0.3 * time + stats::rnorm(n, 0, 0.3)[id]
  data.frame(id = id, time = time, z = z[id], u = stats::rpois(length(id), exp(eta)))
}

membership_fit <- function(data, ...) {
  mixture_regression(u ~ time, data, n_classes = 2, family = "poisson", id = "id",
                     class_level = "group", membership = ~ z, random = ~ 1,
                     random_covariance = "equal", n_starts = 4, seed = 1,
                     vcov_type = "none", ...)
}

test_that("classes that a membership covariate separates are flagged and warned about", {
  raised <- NULL
  fit <- withCallingHandlers(membership_fit(membership_data()), latents_separation = function(w) {
    raised <<- w
    invokeRestart("muffleWarning")
  })
  expect_s3_class(raised, "latents_separation")
  expect_match(conditionMessage(raised), "membership covariates separate", fixed = TRUE)
  expect_true(fit$params$membership_separation)
  # Every person belongs to one class before the counts are seen.
  prior <- exp(.mixture_log_softmax(fit$spec$w, fit$params$gamma))
  expect_true(all(prior < 1e-6 | prior > 1 - 1e-6))
})

test_that("separated membership coefficients are held and the others keep their errors", {
  fit <- suppressWarnings(membership_fit(membership_data()), classes = "latents_separation")
  covariance <- vcov(fit, type = "observed")
  errors <- sqrt(diag(covariance))
  membership <- startsWith(names(errors), "membership.")
  expect_identical(sum(membership), 2L)
  expect_true(all(is.na(errors[membership])))
  expect_true(all(is.finite(errors[!membership]) & errors[!membership] > 0))
  # The other parameters' covariance is the inverse of their own block of the
  # information: the held coefficients are constants.
  information <- .gi_inference(fit, "observed")$information
  expect_equal(covariance[!membership, !membership],
               solve(information[!membership, !membership]), tolerance = 1e-8)
})

test_that("a membership model without separation is not flagged", {
  seen <- warning_classes(fit <- membership_fit(membership_data(separated = FALSE)))
  expect_false("latents_separation" %in% seen)
  expect_false(fit$params$membership_separation)
  expect_lt(max(abs(fit$params$gamma)), 10)
})

test_that("the fit is the same with and without the membership warning", {
  data <- membership_data()
  warned <- suppressWarnings(membership_fit(data), classes = "latents_separation")
  local_mocked_bindings(.gi_warn_membership_separation = function(...) invisible(NULL))
  silent <- membership_fit(data)
  expect_identical(coef(warned), coef(silent))
  expect_identical(logLik(warned), logLik(silent))
  expect_identical(warned$params, silent$params)
  expect_identical(warned$posterior, silent$posterior)
})

test_that("the membership rule is a prior probability below exp(-30), with covariates only", {
  w <- cbind(`(Intercept)` = 1, z = seq(-2, 2, length.out = 9L))
  spec <- list(n_classes = 2L, intercept_only = FALSE, w = w)
  gamma <- function(intercept, slope) cbind(0, c(intercept, slope))
  expect_false(.gi_membership_separated(spec, list(gamma = gamma(0.5, 2))))
  expect_false(.gi_membership_separated(spec, list(gamma = gamma(0, 14))))
  expect_true(.gi_membership_separated(spec, list(gamma = gamma(0, 16))))
  expect_true(.gi_membership_separated(spec, list(gamma = gamma(-3709, -13492))))
  # Shares without covariates are no separation, whatever their size.
  shares <- list(n_classes = 2L, intercept_only = TRUE, w = w[, 1L, drop = FALSE])
  expect_false(.gi_membership_separated(shares, list(gamma = cbind(0, -40))))
  expect_false(.gi_membership_separated(utils::modifyList(spec, list(n_classes = 1L)),
                                        list(gamma = matrix(0, 2L, 1L))))
  # Held: the coefficients of the classes with a logit beyond 30 for someone.
  coordinates <- c("coefficient.class_1.time", "membership.class_2.(Intercept)",
                   "membership.class_2.z", "membership.class_3.(Intercept)",
                   "membership.class_3.z")
  three <- list(n_classes = 3L, intercept_only = FALSE, w = w)
  held <- function(gamma, separated = TRUE) {
    .gi_membership_held(three, list(gamma = gamma, membership_separation = separated),
                        coordinates)
  }
  expect_identical(held(cbind(0, c(0.5, 1), c(0, 20))), coordinates[4:5])
  expect_identical(held(cbind(0, c(0, -20), c(0, 20))), coordinates[2:5])
  expect_identical(held(cbind(0, c(0.5, 1), c(0, 20)), separated = FALSE), character())
  expect_identical(held(cbind(0, c(0.5, 1), c(0, 2))), character())
  expect_null(.gi_warn_membership_separation(FALSE))
  expect_warning(.gi_warn_membership_separation(TRUE), class = "latents_separation")
})
