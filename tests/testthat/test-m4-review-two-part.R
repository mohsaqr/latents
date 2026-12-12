# Regression tests of the review of two-part growth mixtures and of the start
# strategy of censored growth mixtures (R/growth-two-part.R,
# R/growth-two-part-methods.R, R/growth-integrated.R; review 2026-12-12): one
# block per finding, each failing on the code before its fix unless it says
# that it pins a convention.

skip_on_cran()

# Persons with a zero or a positive amount on each of some occasions: a
# random intercept shared by the two parts.
tp_review_data <- function(n = 65L, seed = 15L, times = 0:3) {
  set.seed(seed)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
  level <- rep(stats::rnorm(n, 0, 0.4), each = length(times))
  any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(-0.1 + 0.2 * out$time + level))
  out$y <- ifelse(any_amount == 1L,
                  exp(0.2 + 0.05 * out$time + level + stats::rnorm(nrow(out), 0, 0.55)), 0)
  out
}

tp_review_fit <- function(data, formula = y ~ time, n_classes = 1, ...) {
  arguments <- utils::modifyList(
    list(formula = formula, data = data, n_classes = n_classes, family = "two_part",
         id = "id", class_level = "group", random = ~ 1, n_starts = 0, seed = 8,
         max_iter = 70, integration_points = 9, vcov_type = "none"),
    list(...))
  do.call(mixture_regression, arguments)
}

# Small fixtures sit on a boundary on purpose: that warning, and no other, is
# expected of them.
tp_review_expected <- function(expr) {
  withCallingHandlers(expr, latents_random_boundary = function(condition) {
    invokeRestart("muffleWarning")
  })
}

# A fitted object with another set of parameters, to evaluate the means at.
tp_review_at <- function(fit, covariance, beta = NULL, sigma2 = NULL) {
  fit$params$random_factor <- list(t(chol(covariance)))
  if (!is.null(beta)) fit$params$beta[] <- beta
  if (!is.null(sigma2)) fit$params$sigma2[] <- sigma2
  fit
}

# ---------------------------------------------------------------------------
# 1 and 11. The start search of a censored outcome

censored_review_data <- function() {
  set.seed(132)
  n <- 24L
  out <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  class <- rep(stats::rbinom(n, 1L, 0.4), each = 4L)
  level <- rep(stats::rnorm(n, 0, 0.4), each = 4L)
  out$y <- pmax(0, -1.7 + 2.8 * class + (0.5 - 0.45 * class) * out$time + level +
                  stats::rnorm(nrow(out), 0, 0.45 + 0.25 * (1 - class)))
  out
}

test_that("a censored search whose first start degenerates goes on to the others", {
  # Before: the best start without random effects degenerated, no Gaussian
  # end point came through, and the two refinements left were not tried:
  # latents_no_valid_start where the search before the Gaussian starts had
  # converged at -64.90066 through a perturbation of that start.
  fit <- withCallingHandlers(
    mixture_regression(y ~ time, censored_review_data(), 2, family = "censored_normal",
                       id = "id", class_level = "group", random = ~ 1,
                       random_covariance = "varying", n_starts = 6, seed = 32,
                       max_iter = 24, integration_points = 5, vcov_type = "none",
                       min_variance = 0.3),
    latents_degenerate_start = function(condition) invokeRestart("muffleWarning"),
    latents_failed_starts = function(condition) invokeRestart("muffleWarning"))
  expect_true(fit$converged)
  expect_gte(fit$log_likelihood, -64.90066 - 1e-5)
  starts <- subset(fit$starts, refined)
  # The whole budget of three refinements is used.
  expect_identical(nrow(starts), 3L)
  expect_identical(sum(starts$kind == "perturbed"), 2L)
  expect_true(all(starts$perturbed_from[starts$kind == "perturbed"] == 1L))
})

censored_plain_data <- function() {
  set.seed(59)
  n <- 60L
  out <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  out$y <- pmax(0, -0.8 + 0.43 * out$time + rep(stats::rnorm(n, 0, 0.7), each = 5L) +
                  stats::rnorm(nrow(out), 0, 0.8))
  out
}

censored_plain_fit <- function(n_starts) {
  mixture_regression(y ~ time, censored_plain_data(), 2, family = "censored_normal",
                     id = "id", class_level = "group", random = ~ 1,
                     random_covariance = "equal", n_starts = n_starts, seed = 8,
                     max_iter = 45, integration_points = 7, vcov_type = "none")
}

test_that("the Gaussian growth mixture is not run when no end point can be refined", {
  runs <- 0L
  em <- .growth_em
  local_mocked_bindings(.growth_em = function(...) {
    runs <<- runs + 1L
    em(...)
  })
  # One refinement (n_starts of 1 or 2): the best start without random
  # effects. Before, four and five Gaussian EM runs were made and discarded.
  expect_no_warning(one <- censored_plain_fit(1))
  expect_identical(runs, 0L)
  expect_no_warning(two <- censored_plain_fit(2))
  expect_identical(runs, 0L)
  expect_identical(sum(one$starts$refined), 1L)
  expect_false(any(c(one$starts$kind, two$starts$kind) == "gaussian"))
  # Two refinements: the Gaussian end points are candidates again.
  three <- censored_plain_fit(3)
  expect_gt(runs, 0L)
  expect_true("gaussian" %in% three$starts$kind[three$starts$refined])
})

test_that("a Gaussian candidate that cannot be built is that candidate's failure", {
  local_mocked_bindings(.growth_trajectory_seed = function(...) stop("no trajectories"))
  # Before: the error ended the call before any censored refinement.
  expect_no_warning(one <- censored_plain_fit(1))
  expect_true(is.finite(one$log_likelihood))
  expect_warning(seven <- censored_plain_fit(7), class = "latents_failed_starts")
  expect_true(is.finite(seven$log_likelihood))
  expect_identical(sum(seven$starts$refined), 4L)
})

test_that("a Gaussian mixture that cannot be set up leaves the censored search whole", {
  local_mocked_bindings(.growth_statistics = function(...) stop("no statistics"))
  expect_warning(fit <- censored_plain_fit(7), class = "latents_failed_starts")
  # The Gaussian slots go to perturbations of the best refinement.
  expect_identical(sum(fit$starts$refined), 4L)
  expect_identical(sum(fit$starts$kind == "perturbed"), 3L)
})

# ---------------------------------------------------------------------------
# 2. The normal positive part (a convention pinned, not a change)

test_that("a normal positive part is the untruncated normal of the two-part model", {
  data <- tp_review_data()
  fit <- tp_review_expected(tp_review_fit(data, binary_random = ~ 0, positive = "normal"))
  # The two parts are then separate models: a logistic regression of any
  # amount and a Gaussian random-intercept model of the positive amounts
  # (Mplus's DATA TWOPART with TRANSFORM = NONE), whose log likelihoods add.
  binary <- stats::glm(I(y > 0) ~ time, data = data, family = stats::binomial())
  positive <- mixture_regression(y ~ time, subset(data, y > 0), 1, id = "id",
                                 class_level = "group", random = ~ 1, n_starts = 0,
                                 vcov_type = "none")
  expect_equal(as.numeric(logLik(fit)),
               as.numeric(logLik(binary)) + as.numeric(logLik(positive)),
               tolerance = 1e-6)
  # Its mean is that model's mean, a line in time: below zero where the line
  # is, and the mean amount with it.
  new <- data.frame(id = 1, time = c(0, 1, -100))
  predicted <- predict(fit, new)
  line <- drop(cbind(1, new$time) %*% fit$params$beta[3:4, 1L])
  expect_equal(predicted$positive_mean, line, tolerance = 1e-10)
  expect_lt(predicted$positive_mean[3L], 0)
  expect_equal(predicted$fitted, predicted$probability * line, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# 3. Means over the random effects

test_that("the mean of an inverse link over a normal predictor is right in the tails", {
  by_integrate <- function(a, s, derivative = FALSE) {
    integrand <- function(t) {
      p <- stats::plogis(a + s * t)
      (if (derivative) p * (1 - p) else p) * stats::dnorm(t)
    }
    # The transition of the logistic function splits the range.
    cut <- max(min(-a / s, 30), -30)
    stats::integrate(integrand, -Inf, cut, rel.tol = 1e-12, abs.tol = 0)$value +
      stats::integrate(integrand, cut, Inf, rel.tol = 1e-12, abs.tol = 0)$value
  }
  grid <- expand.grid(a = c(-12, -3, -0.4, 0, 1.5, 6), s = c(0.05, 0.7, 2.5, 8))
  ours <- exp(.tp_log_mean_link(grid$a, grid$s))
  reference <- mapply(by_integrate, grid$a, grid$s)
  expect_equal(ours, reference, tolerance = 1e-9)
  ours <- exp(.tp_log_mean_link(grid$a, grid$s, derivative = TRUE))
  reference <- mapply(by_integrate, grid$a, grid$s, MoreArgs = list(derivative = TRUE))
  expect_equal(ours, reference, tolerance = 1e-9)
  # No random effect: the link itself. Far in the tail the log is kept:
  # log E plogis(a + s T) -> a + s^2 / 2 as a -> -Inf.
  expect_equal(.tp_log_mean_link(c(-2, 3), 0), stats::plogis(c(-2, 3), log.p = TRUE))
  expect_equal(.tp_log_mean_link(-900, 20), -900 + 200, tolerance = 1e-10)
  # The probit's closed forms, against the same integral.
  probit <- function(a, s) {
    stats::integrate(function(t) stats::pnorm(a + s * t) * stats::dnorm(t), -Inf, Inf,
                     rel.tol = 1e-12)$value
  }
  expect_equal(exp(.tp_log_mean_link(c(-1, 0.5), c(2, 0.3), "probit")),
               c(probit(-1, 2), probit(0.5, 0.3)), tolerance = 1e-9)
})

test_that("the lognormal mean over a random slope is exact at a large variance", {
  set.seed(55)
  n <- 60L
  data <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  slope <- stats::rnorm(n, 0, 0.5)
  data$y <- ifelse(stats::rbinom(nrow(data), 1L, 0.8) == 1L,
                   exp(1 + 0.1 * data$time + slope[data$id] * data$time +
                         stats::rnorm(nrow(data), 0, 0.3)), 0)
  fit <- tp_review_expected(tp_review_fit(data, random = ~ 0 + time, binary_random = ~ 0,
                                          link = "probit"))
  # A random slope of standard deviation 2.81, the review's case: the mean is
  # exp(mu + (sigma^2 + t^2 Var(b)) / 2). Before: 1.5e-5 of it at time 4.
  wide <- tp_review_at(fit, matrix(2.81^2))
  new <- data.frame(id = 999, time = 0:4)
  predicted <- predict(wide, new)
  mu <- drop(cbind(1, new$time) %*% wide$params$beta[3:4, 1L])
  exact <- exp(mu + (wide$params$sigma2 + new$time^2 * 2.81^2) / 2)
  expect_equal(predicted$positive_mean, exact, tolerance = 1e-10)
  expect_equal(predicted$fitted,
               exact * stats::pnorm(drop(cbind(1, new$time) %*% wide$params$beta[1:2, 1L])),
               tolerance = 1e-10)
  # The trajectories are the same means.
  trajectories <- as.data.frame(get_results(wide, "trajectories", time = "time",
                                            vcov_type = "observed"))
  last <- subset(trajectories, time == 4 & part == "continuous")
  expect_equal(last$marginal_response, exact[5L], tolerance = 1e-10)
})

test_that("means over correlated random effects of both parts match brute force", {
  data <- tp_review_data()
  covariance <- matrix(c(2.2^2, 0.75 * 2.2 * 2.81, 0.75 * 2.2 * 2.81, 2.81^2), 2L)
  new <- data.frame(id = 999, time = c(0, 2))
  # Brute force: the standard normal pair on a fine grid (trapezoid, step
  # 0.02 over +-12 around the tilted mean of the lognormal integrand).
  brute <- function(fit, lognormal) {
    factor <- fit$params$random_factor[[1L]]
    beta <- fit$params$beta[, 1L]
    centre <- if (lognormal) drop(crossprod(factor, c(0, 1))) else c(0, 0)
    axis <- seq(-12, 12, by = 0.02)
    nodes <- as.matrix(expand.grid(axis + centre[1L], axis + centre[2L]))
    weight <- stats::dnorm(nodes[, 1L]) * stats::dnorm(nodes[, 2L]) * 0.02^2
    effects <- nodes %*% t(factor)
    t(vapply(new$time, function(time) {
      inverse <- if (identical(fit$spec$link, "probit")) stats::pnorm else stats::plogis
      probability <- inverse(beta[1L] + beta[2L] * time + effects[, 1L])
      level <- beta[3L] + beta[4L] * time + effects[, 2L]
      amount <- if (lognormal) exp(level + fit$params$sigma2 / 2) else level
      c(probability = sum(weight * probability), fitted = sum(weight * probability * amount))
    }, numeric(2)))
  }
  check <- function(fit, lognormal) {
    wide <- tp_review_at(fit, covariance)
    predicted <- predict(wide, new)
    reference <- brute(wide, lognormal)
    expect_equal(predicted$probability, unname(reference[, "probability"]), tolerance = 1e-8)
    expect_equal(predicted$fitted, unname(reference[, "fitted"]), tolerance = 1e-8)
    expect_equal(predicted$positive_mean,
                 unname(reference[, "fitted"] / reference[, "probability"]),
                 tolerance = 1e-8)
  }
  # Before, by the fifteen-point rule at the prior: off in the fourth digit
  # at these variances (a probability of 0.5343 against 0.5342, a positive
  # mean of 153.48 against 153.49).
  check(tp_review_expected(tp_review_fit(data, max_iter = 20)), lognormal = TRUE)
  check(tp_review_expected(tp_review_fit(data, max_iter = 20, link = "probit")),
        lognormal = TRUE)
  check(tp_review_expected(tp_review_fit(data, max_iter = 20, positive = "normal")),
        lognormal = FALSE)
})

test_that("the count families' mean over a random slope is the closed form", {
  set.seed(3)
  n <- 80L
  data <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  slope <- stats::rnorm(n, 0, 0.3)
  data$y <- stats::rpois(nrow(data), exp(0.2 + 0.1 * data$time + slope[data$id] * data$time))
  fit <- mixture_regression(y ~ time, data, 1, family = "poisson", id = "id",
                            class_level = "group", random = ~ 0 + time, n_starts = 1,
                            seed = 1, vcov_type = "none")
  fit$params$random_factor[[1L]][1L, 1L] <- 2.5
  new <- data.frame(id = 999, time = 0:4)
  eta <- drop(cbind(1, new$time) %*% fit$params$beta[, 1L])
  # Before: 1.9e-3 of the mean at time 4 (a standard deviation of 10).
  expect_equal(predict(fit, new)$fitted, exp(eta + new$time^2 * 2.5^2 / 2),
               tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# 4. Covariance structures the design does not identify

test_that("a covariance of the two parts no person informs is refused", {
  set.seed(12)
  n <- 60L
  data <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  level <- rep(stats::rnorm(n, 0, 0.7), each = 5L)
  data$x <- as.integer(data$id <= n / 2)
  data$z <- 1 - data$x
  data$y <- ifelse(stats::rbinom(nrow(data), 1L, 0.6) == 1L,
                   exp(0.4 + level + stats::rnorm(nrow(data), 0, 0.65)), 0)
  # The binary part's random effect is active for half of the persons and
  # the continuous part's for the other half. Before: converged, with a
  # standard error of the covariance.
  expect_error(tp_review_fit(data, random = ~ 0 + z, binary_random = ~ 0 + x),
               class = "latents_not_identified")
  # Without the covariance the model is identified, and fitted.
  fit <- tp_review_expected(tp_review_fit(data, random = ~ 0 + z, binary_random = ~ 0 + x,
                                          random_diagonal = TRUE, max_iter = 30))
  expect_s3_class(fit, "latents_growth_two_part")
})

test_that("a binary random effect needs repeated observations of a person", {
  set.seed(923)
  n <- 140L
  data <- data.frame(id = seq_len(n), time = sample(0:4, n, TRUE))
  data$y <- stats::rbinom(n, 1L, stats::pnorm(-0.4 + 0.22 * data$time)) *
    exp(0.4 + 0.3 * data$time + stats::rnorm(n, 0, 0.4))
  # Before: converged, the random intercept's standard deviation trading off
  # with the scale of the coefficients at a constant likelihood.
  expect_error(tp_review_fit(data, random = ~ 0, binary_random = ~ 1, link = "probit"),
               class = "latents_not_identified")
  expect_error(tp_review_fit(data, random = ~ 0, binary_random = ~ 1),
               class = "latents_not_identified")
})

test_that("an information matrix without curvature in a direction gives no errors", {
  # The same model, past the refusal: the likelihood is flat along the
  # binary random intercept. Before: standard errors in the thousands.
  set.seed(923)
  n <- 140L
  data <- data.frame(id = seq_len(n), time = sample(0:4, n, TRUE))
  data$y <- stats::rbinom(n, 1L, stats::pnorm(-0.4 + 0.22 * data$time)) *
    exp(0.4 + 0.3 * data$time + stats::rnorm(n, 0, 0.4))
  spec <- .mixture_spec(y ~ time, data, 1L, "gaussian", "id", "group", 1L, NULL, ~ 1, ~ 1,
                        "equal", 1e-6, "error", ~ 0)
  spec$random_covariance <- "varying"
  spec$random_diagonal <- FALSE
  spec <- .tp_spec(spec, data, ~ 1, "lognormal", 1e-6)
  spec$link <- "probit"
  spec <- .gi_spec(spec, "varying", FALSE, 15L)
  fit <- tp_review_expected(.mixture_with_seed(8, .gi_fit(spec, 1L, 70L, 1e-8,
                                                          "likelihood", "informed")))
  expect_warning(inference <- .gi_inference(fit, "observed"),
                 class = "latents_singular_information")
  expect_true(all(is.na(inference$vcov)))
  # The rule itself: a unit-diagonal information with an eigenvalue of 1e-9
  # is flat, one of 1e-4 is not.
  flat <- matrix(c(1, 1 - 1e-9, 1 - 1e-9, 1), 2L)
  expect_true(.gi_flat_direction(flat))
  expect_false(.gi_flat_direction(matrix(c(1, 1 - 1e-4, 1 - 1e-4, 1), 2L)))
  expect_false(.gi_flat_direction(diag(c(1e-12, 5))))
})

# ---------------------------------------------------------------------------
# 5. A class without zeros, or without positive amounts

test_that("classes that are always zero and always positive are a flagged boundary", {
  set.seed(12)
  n <- 60L
  data <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  level <- rep(stats::rnorm(n, 0, 0.7), each = 5L)
  data$y <- ifelse(data$id <= n / 2, 0,
                   exp(1 + 0.1 * data$time + level + stats::rnorm(nrow(data), 0, 0.6)))
  # Before: converged without a flag, binary intercepts of -16 and 16 and a
  # standard error of 6e18 for the continuous intercept of the zero class.
  expect_warning(
    fit <- tp_review_fit(data, n_classes = 2, binary_random = ~ 0, variance = "equal",
                         random_covariance = "equal", n_starts = 3, max_iter = 180,
                         vcov_type = "observed"),
    class = "latents_separation")
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  zero_class <- subset(coefficients, part == "continuous" & term == "(Intercept)" &
                         is.na(std_error))$class
  expect_length(zero_class, 1L)
  held <- with(coefficients, part == "binary" | (part == "continuous" & class == zero_class))
  expect_true(all(is.na(coefficients$std_error[held])))
  expect_true(all(is.finite(coefficients$std_error[!held])))
  expect_lt(max(coefficients$std_error[!held]), 1)
  expect_setequal(fit$separated, names(coef(fit))[is.na(diag(vcov(fit)))])
  expect_length(fit$separated, 6L)
})

test_that("a refined start's classes are counted in observations, not stacked rows", {
  data <- tp_review_data()
  fit <- tp_review_expected(tp_review_fit(data, n_classes = 2, n_starts = 1, max_iter = 20))
  refined <- list(posterior = cbind(rep(1, fit$spec$n_groups), 0), params = fit$params)
  expect_true(.gi_degenerate(fit$spec, refined))
  # A class of one person with four observations, of which all positive: 8
  # stacked rows but 4 observations, fewer than its 5 parameters. Before:
  # counted as 8 and let through.
  positive <- which(tapply(data$y > 0, data$id, all))[1L]
  skip_if(is.na(positive))
  posterior <- cbind(rep(1, fit$spec$n_groups), 0)
  posterior[positive, ] <- c(0, 1)
  expect_true(.gi_degenerate(fit$spec, list(posterior = posterior, params = fit$params)))
})

# ---------------------------------------------------------------------------
# 6. Missing values in a variable only the binary part uses

test_that("missing = \"omit\" drops a row with a missing binary-only predictor", {
  data <- transform(tp_review_data(), u = time)
  data$u[2L] <- NA
  # Before: latents_bad_data, the complete cases taken before `binary_random`.
  expect_warning(
    fit <- tp_review_expected(tp_review_fit(data, binary_random = ~ 0 + u,
                                            missing = "omit", max_iter = 20)),
    class = "latents_rows_dropped")
  expect_identical(nrow(predict(fit)), nrow(data) - 1L)
  expect_false(2L %in% predict(fit)$row)
  expect_error(tp_review_fit(data, binary_random = ~ 0 + u),
               class = "latents_missing_data")
})

# ---------------------------------------------------------------------------
# 7. Offsets

test_that("an offset is refused on the formula, whatever its values", {
  data <- transform(tp_review_data(), off = 0)
  # Before: accepted while zero, then moved both parts of a prediction.
  expect_error(tp_review_fit(data, formula = y ~ time + offset(off)),
               class = "latents_bad_argument")
  expect_error(tp_review_fit(data, formula = y ~ 1, common = ~ time + offset(off)),
               class = "latents_bad_argument")
})

# ---------------------------------------------------------------------------
# 8. Positive amounts too few, constant, or with a deficient design

test_that("a positive part the data cannot estimate is refused by class", {
  data <- tp_review_data()
  # One positive amount. Before: "NA/NaN/Inf in foreign function call".
  one <- transform(data, y = ifelse(seq_along(y) == which(y > 0)[1L], y, 0))
  expect_error(tp_review_fit(one, formula = y ~ 1, random = ~ 0, binary_random = ~ 1),
               class = "latents_not_identified")
  # Zeros and ones only, both distributions of the positive part.
  set.seed(15)
  flags <- data.frame(id = rep(seq_len(40L), each = 5L), time = rep(0:4, 40L))
  flags$y <- stats::rbinom(nrow(flags), 1L, 0.7)
  expect_error(tp_review_fit(flags), class = "latents_not_identified")
  expect_error(tp_review_fit(flags, positive = "normal"), class = "latents_not_identified")
  # Every positive amount at u = 1: the continuous intercept and slope of u
  # are one column there. Before: converged.
  aliased <- transform(data, u = as.numeric(time >= 2))
  aliased$y <- ifelse(aliased$u == 1, pmax(aliased$y, 0.5), 0)
  expect_error(tp_review_fit(aliased, formula = y ~ u, binary_random = ~ 0),
               class = "latents_not_identified")
})

# ---------------------------------------------------------------------------
# 9. The time of the trajectories and of the occasions

test_that("the time variable is found in either part's design", {
  data <- tp_review_data()
  # Time only in the binary part's random effects. Before: "no numeric
  # predictor" from the trajectories and the plot.
  fit <- tp_review_expected(tp_review_fit(data, formula = y ~ 1, random = ~ 0,
                                          binary_random = ~ time, max_iter = 30))
  trajectories <- as.data.frame(get_results(fit, "trajectories", vcov_type = "observed"))
  expect_identical(names(trajectories)[2L], "time")
  expect_identical(range(trajectories$time), c(0, 3))
  expect_s3_class(plot(fit), "ggplot")
  # The same under the Mplus preset, whose occasion variances need the time.
  # Before: refused while the occasions' time was chosen.
  preset <- tp_review_expected(tp_review_fit(data, formula = y ~ 1, random = ~ 0,
                                             binary_random = ~ time, defaults = "mplus",
                                             max_iter = 30))
  expect_identical(preset$spec$occasion_time, "time")
  expect_equal(unique(as.data.frame(get_results(preset, "trajectories",
                                                vcov_type = "observed"))$time),
               c(0, 1, 2, 3))
  # Occasions named apart from the predictors: the default is their time.
  visits <- transform(data, visit = time, group = factor(ifelse(id %% 2, "a", "b")))
  apart <- tp_review_expected(tp_review_fit(visits, formula = y ~ group, binary_random = ~ 0,
                                            variance = "occasion", residual_time = "visit",
                                            max_iter = 30))
  expect_identical(
    as.data.frame(get_results(apart, "trajectories", vcov_type = "observed")),
    as.data.frame(get_results(apart, "trajectories", time = "visit",
                              vcov_type = "observed")))
})

# ---------------------------------------------------------------------------
# 10. The coefficient plot

test_that("the coefficient plot has a panel per part and term", {
  data <- tp_review_data()
  fit <- tp_review_fit(data, binary_random = ~ 0, vcov_type = "observed")
  drawn <- plot(fit, what = "coefficients")
  # Before: three panels, the two parts' intercepts in one and their slopes
  # in another.
  expect_setequal(unique(drawn$data$term),
                  c("Binary part: (Intercept)", "Binary part: time",
                    "Continuous part: (Intercept)", "Continuous part: time",
                    "Continuous part: residual_sd"))
  layout <- ggplot2::ggplot_build(drawn)$layout$layout
  expect_identical(nrow(layout), 5L)
  expect_true(all(startsWith(as.character(layout$term[1:2]), "Binary part")))
})

# ---------------------------------------------------------------------------
# 12. `search`

test_that("search = \"random\" leaves the start from the persons' trajectories out", {
  data <- tp_review_data()
  fit_with <- function(search) {
    tp_review_expected(tp_review_fit(data, n_starts = 4, max_iter = 30,
                                     integration_points = 7, search = search))
  }
  informed <- fit_with("informed")
  random <- fit_with("random")
  # Before: the same starts under both.
  expect_identical(informed$starts$kind[1L], "trajectories")
  expect_false("trajectories" %in% random$starts$kind)
  expect_identical(sum(random$starts$kind == "random"), 4L)
  # Without random starts there is still one to begin from.
  alone <- tp_review_expected(tp_review_fit(data, n_starts = 0, max_iter = 30,
                                            search = "random"))
  expect_identical(alone$starts$kind[1L], "random")
})

# ---------------------------------------------------------------------------
# 13. `binary_random`

test_that("a two-sided binary_random is refused", {
  data <- transform(tp_review_data(), extra = seq_along(time))
  # Before: fitted, and predict() on new rows failed for want of `extra`.
  expect_error(tp_review_fit(data, binary_random = extra ~ time),
               class = "latents_bad_argument")
})
