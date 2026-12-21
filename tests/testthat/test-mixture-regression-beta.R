# mixture_regression(family = "beta"): a proportion in (0, 1), its mean on the
# logit scale and a precision per class (Ferrari and Cribari-Neto, 2004).
# Comparisons with other software: tests/equivalence/test-beta-regression.R.

beta_rows <- function() {
  set.seed(2101)
  n <- 400L
  x <- rnorm(n)
  class <- rbinom(n, 1L, 0.4) + 1L
  mean <- plogis(c(-1, 1)[class] + c(0.8, -0.5)[class] * x)
  precision <- c(30, 12)[class]
  data.frame(y = rbeta(n, mean * precision, (1 - mean) * precision), x = x)
}

beta_persons <- function() {
  set.seed(2102)
  persons <- 80L
  class <- rep(rbinom(persons, 1L, 0.5) + 1L, each = 4L)
  time <- rep(0:3, persons)
  mean <- plogis(c(-1.2, 0.3)[class] + c(0.5, -0.3)[class] * time)
  precision <- c(20, 40)[class]
  data.frame(id = rep(seq_len(persons), each = 4L), time = time,
             y = rbeta(persons * 4L, mean * precision, (1 - mean) * precision))
}

test_that("the beta pieces are dbeta and its derivatives", {
  y <- c(0.02, 0.3, 0.5, 0.81, 0.97)
  eta <- cbind(c(-2, -0.5, 0, 1, 2.5), c(0.3, 0.1, -1, 2, 0))
  precision <- c(4, 60)
  pieces <- .mixture_beta_pieces(y, eta, precision)
  mean <- plogis(eta)
  phi <- matrix(precision, 5L, 2L, byrow = TRUE)
  expect_equal(pieces$log_density, dbeta(y, mean * phi, (1 - mean) * phi, log = TRUE),
               tolerance = 1e-12)
  density_at <- function(eta, log_precision) {
    .mixture_beta_pieces(y, eta, exp(log_precision), derivatives = FALSE)$log_density
  }
  step <- 1e-5
  expect_equal(pieces$gradient,
               (density_at(eta + step, log(precision)) -
                  density_at(eta - step, log(precision))) / (2 * step), tolerance = 1e-7)
  expect_equal(pieces$score_log_precision,
               (density_at(eta, log(precision) + step) -
                  density_at(eta, log(precision) - step)) / (2 * step), tolerance = 1e-7)
  expect_equal(pieces$curvature_log_precision,
               (density_at(eta, log(precision) + step) - 2 * density_at(eta, log(precision)) +
                  density_at(eta, log(precision) - step)) / step^2, tolerance = 1e-4)
  # The curvature weight in eta is the expected information: positive, and the
  # mean over the density of minus the second derivative.
  expect_true(all(pieces$weight > 0))
  grid <- seq(1e-6, 1 - 1e-6, length.out = 200001L)
  at <- matrix(c(0.4, -1.1), 1L)
  expected <- vapply(1:2, function(k) {
    density <- dbeta(grid, plogis(at[[k]]) * precision[[k]],
                     plogis(-at[[k]]) * precision[[k]])
    second <- vapply(c(-step, 0, step), function(shift) {
      dbeta(grid, plogis(at[[k]] + shift) * precision[[k]],
            plogis(-at[[k]] - shift) * precision[[k]], log = TRUE)
    }, numeric(length(grid)))
    -sum(density * (second[, 1L] - 2 * second[, 2L] + second[, 3L]) / step^2) *
      (grid[[2L]] - grid[[1L]])
  }, numeric(1))
  expect_equal(as.vector(.mixture_beta_pieces(0.5, at, precision)$weight), expected,
               tolerance = 1e-3)
})

test_that("a one-class fit is the maximum of the beta regression likelihood", {
  data <- beta_rows()
  fit <- mixture_regression(y ~ x, data, 1L, family = "beta", tol = 1e-13)
  negative <- function(theta) {
    mean <- plogis(theta[[1L]] + theta[[2L]] * data$x)
    -sum(dbeta(data$y, mean * exp(theta[[3L]]), (1 - mean) * exp(theta[[3L]]), log = TRUE))
  }
  direct <- optim(c(0, 0, 1), negative, method = "BFGS",
                  control = list(reltol = 1e-14, maxit = 1000L))
  expect_equal(fit$log_likelihood, -direct$value, tolerance = 1e-8)
  expect_equal(c(as.vector(fit$params$beta), log(fit$params$sigma2[[1L]])), direct$par,
               tolerance = 1e-4)
  expect_identical(fit$n_parameters, 3L)
  # Errors from the observed information of the same likelihood.
  errors <- sqrt(diag(solve(optimHess(direct$par, negative))))
  expect_equal(unname(sqrt(diag(fit$inference$vcov))), errors, tolerance = 1e-4)
})

test_that("the score is zero at a two-class fit and the classes are recovered", {
  data <- beta_rows()
  fit <- mixture_regression(y ~ x, data, 2L, family = "beta", seed = 1, tol = 1e-12)
  scores <- .mixture_unit_scores(fit$spec, fit$params,
                                 .mixture_expectation(fit$spec, fit$params))
  expect_lt(max(abs(colSums(scores))), 1e-3)
  expect_identical(colnames(scores)[5:6], c("log_precision.class_1", "log_precision.class_2"))
  expect_identical(fit$n_parameters, 7L)
  # Class 1 is the larger: intercept -1, slope 0.8, precision 30.
  expect_equal(as.vector(fit$params$beta), c(-1, 0.8, 1, -0.5), tolerance = 0.2)
  expect_equal(unname(fit$params$sigma2), c(30, 12), tolerance = 0.35)
  classes <- as.data.frame(get_results(fit, "classes"))
  expect_true(all(c("precision", "precision_std_error") %in% names(classes)))
  expect_equal(classes$precision, unname(fit$params$sigma2), tolerance = 1e-8)
  expect_true(all(is.finite(classes$precision_std_error) & classes$precision_std_error > 0))
  expect_output(print(fit), "Mixture of beta regressions", fixed = TRUE)
})

test_that("reflecting the outcome reflects the coefficients and nothing else", {
  # Invariant: 1 - y is beta with mean 1 - mu and the same precision.
  data <- beta_rows()
  fit <- mixture_regression(y ~ x, data, 2L, family = "beta", seed = 1, tol = 1e-12)
  data$reflected <- 1 - data$y
  mirror <- mixture_regression(reflected ~ x, data, 2L, family = "beta", seed = 1,
                               tol = 1e-12)
  expect_equal(mirror$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  expect_equal(mirror$params$beta, -fit$params$beta, tolerance = 1e-4)
  expect_equal(mirror$params$sigma2, fit$params$sigma2, tolerance = 1e-4)
})

test_that("a shared precision and a shared slope are one parameter each", {
  data <- beta_rows()
  fit <- mixture_regression(y ~ x, data, 2L, family = "beta", variance = "equal",
                            common = "x", seed = 1, tol = 1e-12)
  expect_identical(fit$n_parameters, 5L)
  expect_identical(unname(fit$params$sigma2[[1L]]), unname(fit$params$sigma2[[2L]]))
  expect_true("log_precision.all" %in% names(fit$inference$theta))
  free <- mixture_regression(y ~ x, data, 2L, family = "beta", seed = 1, tol = 1e-12)
  expect_lt(fit$log_likelihood, free$log_likelihood)
})

test_that("persons are classified by their trajectories of a proportion", {
  data <- beta_persons()
  fit <- mixture_regression(y ~ time, data, 2L, family = "beta", id = "id",
                            class_level = "group", seed = 1)
  expect_true(fit$converged)
  expect_identical(nrow(fit$expectation$group_tau), 80L)
  fitted <- predict(fit, newdata = data[1:4, ])
  expect_true(all(fitted$fitted > 0 & fitted$fitted < 1))
  drawn <- simulate(fit, seed = 3)
  expect_true(all(drawn$sim_1 > 0 & drawn$sim_1 < 1))
  expect_identical(nrow(drawn), nrow(data))
})

test_that("the beta family refuses what it does not fit, by class", {
  data <- beta_persons()
  outside <- transform(data, y = ifelse(time == 0, 0, y))
  expect_error(mixture_regression(y ~ time, outside, 2L, family = "beta"),
               class = "latents_bad_data")
  expect_error(mixture_regression(I(y + 1) ~ time, data, 2L, family = "beta"),
               class = "latents_bad_data")
  expect_error(mixture_regression(I(0 * y + 0.5) ~ time, data, 1L, family = "beta"),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ time, data, 2L, family = "beta", id = "id",
                                  class_level = "group", random = ~ 1),
               class = "latents_bad_argument")
  data$known <- rep(1:2, length.out = nrow(data))
  expect_error(mixture_regression(y ~ time, data, 2L, family = "beta", known_class = "known"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, 2L, family = "beta",
                                  restrict = c(time = "positive")),
               class = "latents_bad_argument")
  expect_error(mixture_regression(list(a = y ~ time, b = y ~ 1), data, 2L, id = "id",
                                  family = c("beta", "gaussian")),
               class = "latents_bad_argument")
})

test_that("the abbreviation \"b\" still names the binomial family", {
  data <- beta_persons()
  data$u <- as.integer(data$y > 0.4)
  fit <- mixture_regression(u ~ time, data, 1L, family = "b")
  expect_identical(fit$spec$family, "binomial")
  expect_identical(mixture_regression(y ~ time, data, 1L, family = "be")$spec$family, "beta")
})

test_that("a class on tied values is held at the ceiling and set aside", {
  set.seed(2103)
  data <- data.frame(y = c(rep(0.3, 40L), rbeta(60L, 0.6 * 6, 0.4 * 6)))
  ceiling <- .latents_beta_precision_ceiling(data$y)
  conditions <- list()
  fit <- tryCatch(withCallingHandlers(
    mixture_regression(y ~ 1, data, 2L, family = "beta", seed = 1),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- class(condition)
      invokeRestart("muffleWarning")
    }), latents_no_valid_start = function(condition) condition)
  flagged <- inherits(fit, "latents_no_valid_start") ||
    any(vapply(conditions, function(classes) "latents_degenerate_start" %in% classes,
               logical(1)))
  expect_true(flagged)
  if (!inherits(fit, "condition")) {
    expect_true(any(fit$starts$degenerate))
    expect_lt(max(fit$params$sigma2), ceiling * (1 - 1e-6))
  }
  # The M-step itself: every row in a class on the tied value.
  spec <- mixture_regression(y ~ 1, data, 1L, family = "beta")$spec
  tied <- matrix(as.numeric(data$y == 0.3), ncol = 1L)
  params <- list(beta = matrix(qlogis(0.3), 1L, 1L, dimnames = list("(Intercept)", "class_1")),
                 common = numeric(), sigma2 = 10)
  updated <- .mixture_update_precision(spec, params, tied)
  expect_equal(updated$sigma2, spec$precision_ceiling, tolerance = 1e-10)
})
