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
  # Random effects: one proportion per person, occasion precisions and known
  # classes are not fitted.
  expect_error(mixture_regression(y ~ time, data[data$time == 0, ], 1L, family = "beta",
                                  id = "id", class_level = "group", random = ~ 1),
               class = "latents_not_identified")
  expect_error(mixture_regression(y ~ time, data, 1L, family = "beta", id = "id",
                                  class_level = "group", random = ~ 1,
                                  variance = "occasion"),
               class = "latents_bad_argument")
  data$known <- as.integer(data$id %% 2L) + 1L
  expect_error(mixture_regression(y ~ time, data, 2L, family = "beta", id = "id",
                                  class_level = "group", random = ~ 1,
                                  known_class = "known"),
               class = "latents_bad_argument")
  # An order restriction with a family it does not cover.
  expect_error(mixture_regression(y ~ time, data, 2L, family = "negative_binomial",
                                  restrict = c(time = "positive")),
               class = "latents_bad_argument")
})

# ---- Random effects ----------------------------------------------------------

beta_random <- function() {
  set.seed(2103)
  persons <- 60L
  id <- rep(seq_len(persons), each = 5L)
  time <- rep(0:4, persons)
  mean <- plogis(-0.4 + 0.3 * time + rnorm(persons, 0, 0.8)[id])
  data.frame(id = id, time = time, y = rbeta(length(mean), mean * 12, (1 - mean) * 12))
}
# The log likelihood of a random-intercept beta regression from its
# definition: each person's density integrated over the intercept.
beta_random_definition <- function(data, intercept, slope, precision, sd) {
  sum(vapply(split(data, data$id), function(rows) {
    integrand <- function(u) vapply(u, function(value) {
      mean <- plogis(intercept + slope * rows$time + sd * value)
      exp(sum(dbeta(rows$y, mean * precision, (1 - mean) * precision, log = TRUE))) *
        dnorm(value)
    }, numeric(1))
    log(integrate(integrand, -Inf, Inf, rel.tol = 1e-10, subdivisions = 500L)$value)
  }, numeric(1)))
}

test_that("the beta row derivatives in the linear predictor are those of dbeta", {
  spec <- list(y = c(0.01, 0.2, 0.5, 0.9, 0.999))
  params <- list(sigma2 = c(0.6, 25))
  eta <- cbind(c(3, -1, 0.2, -2, -4), c(-2, 0.5, 0, 1.5, 3))
  pieces <- .gi_beta(spec, params, eta)
  density_at <- function(eta) .gi_beta(spec, params, eta, derivatives = FALSE)$log_density
  step <- 1e-4
  expect_equal(pieces$gradient, (density_at(eta + step) - density_at(eta - step)) / (2 * step),
               tolerance = 1e-6)
  expect_equal(pieces$curvature,
               -(density_at(eta + step) - 2 * density_at(eta) + density_at(eta - step)) / step^2,
               tolerance = 1e-4)
  # The log density is not concave in eta: the exact curvature is negative
  # somewhere here, and the expected information never is.
  expect_true(any(pieces$curvature < 0))
  expect_true(all(pieces$weight > 0))
  # Finite far out, where the mean has left the range of the digamma.
  far <- .gi_beta(spec, params, cbind(rep(-800, 5L), rep(800, 5L)))
  expect_true(all(is.finite(unlist(far[c("gradient", "weight", "curvature")]))))
})

test_that("a random intercept of a beta outcome integrates the definition", {
  data <- beta_random()
  fit <- mixture_regression(y ~ time, data, 1L, family = "beta", id = "id",
                            class_level = "group", random = ~ 1, seed = 1)
  expect_s3_class(fit, "latents_growth_integrated")
  expect_true(fit$converged)
  theta <- coef(fit)
  expect_identical(names(theta), c("coefficient.class_1.(Intercept)", "coefficient.class_1.time",
                                   "log_precision.class_1",
                                   "random.log_cholesky.class_1.(Intercept):(Intercept)"))
  expect_equal(fit$log_likelihood,
               beta_random_definition(data, theta[[1L]], theta[[2L]], exp(theta[[3L]]),
                                      exp(theta[[4L]])), tolerance = 1e-7)
  # A maximum of the definition: no neighbour is higher.
  around <- vapply(seq_along(theta), function(j) {
    vapply(c(-0.02, 0.02), function(shift) {
      moved <- theta
      moved[[j]] <- moved[[j]] + shift
      beta_random_definition(data, moved[[1L]], moved[[2L]], exp(moved[[3L]]), exp(moved[[4L]]))
    }, numeric(1))
  }, numeric(2))
  expect_true(all(around < fit$log_likelihood + 1e-6))
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_identical(coefficients$term, c("(Intercept)", "time", "precision"))
  expect_equal(coefficients$estimate[[3L]], exp(theta[[3L]]), tolerance = 1e-10)
  trajectories <- as.data.frame(get_results(fit, "trajectories"))
  expect_true(all(trajectories$response > 0 & trajectories$response < 1))
  drawn <- simulate(fit, seed = 4)
  expect_true(all(drawn$sim_1 > 0 & drawn$sim_1 < 1))
})

test_that("reflecting a beta outcome with a random intercept reflects its coefficients", {
  # Invariant: 1 - y has the mean's logit negated, the same precision and the
  # same random-intercept variance.
  data <- beta_random()
  fit <- mixture_regression(y ~ time, data, 1L, family = "beta", id = "id",
                            class_level = "group", random = ~ 1, seed = 1)
  data$reflected <- 1 - data$y
  mirror <- mixture_regression(reflected ~ time, data, 1L, family = "beta", id = "id",
                               class_level = "group", random = ~ 1, seed = 1)
  expect_equal(mirror$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  expect_equal(unname(coef(mirror)), unname(coef(fit)) * c(-1, -1, 1, 1), tolerance = 1e-3)
})

# ---- Known classes, restrictions, several outcomes ---------------------------

test_that("known classes of a beta outcome are the plain fit and the separate fits", {
  data <- beta_persons()
  data$known <- as.integer(data$id %% 2L) + 1L
  counts <- table(data$known[!duplicated(data$id)])
  multinomial <- sum(counts * log(counts / sum(counts)))
  fit_with <- function(...) {
    mixture_regression(y ~ time, data, 2L, family = "beta", id = "id",
                       class_level = "group", seed = 1, tol = 1e-12, ...)
  }
  plain <- fit_with()
  full <- fit_with(known_class = "known", invariance = "full")
  expect_s3_class(full, "latents_known_mixture")
  expect_equal(full$log_likelihood, plain$log_likelihood + multinomial, tolerance = 1e-8)
  separate <- vapply(1:2, function(h) {
    mixture_regression(y ~ time, data[data$known == h, ], 2L, family = "beta", id = "id",
                       class_level = "group", seed = 1, tol = 1e-12)$log_likelihood
  }, numeric(1))
  none <- fit_with(known_class = "known", invariance = "none")
  expect_equal(none$log_likelihood, sum(separate) + multinomial, tolerance = 1e-6)
  # The levels are nested: each frees more than the one before.
  measurement <- fit_with(known_class = "known", invariance = "measurement")
  variances <- fit_with(known_class = "known", invariance = "variances")
  likelihoods <- c(full$log_likelihood, measurement$log_likelihood,
                   variances$log_likelihood, none$log_likelihood)
  expect_true(all(diff(likelihoods) > -1e-6))
  expect_identical(c(full$n_parameters, measurement$n_parameters, variances$n_parameters,
                     none$n_parameters) - full$n_parameters, c(0L, 1L, 5L, 7L))
})

test_that("a sign restriction of a beta regression holds, and binds where the data push", {
  set.seed(2104)
  n <- 400L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  class <- rbinom(n, 1L, 0.45) + 1L
  mean <- plogis(c(-0.8, 0.7)[class] + c(0.6, -0.4)[class] * x1 + c(0.5, -0.2)[class] * x2)
  precision <- c(25, 12)[class]
  data <- data.frame(y = rbeta(n, mean * precision, (1 - mean) * precision), x1 = x1, x2 = x2)
  free <- mixture_regression(y ~ x1 + x2, data, 2L, family = "beta", seed = 1, tol = 1e-12)
  bound <- mixture_regression(y ~ x1 + x2, data, 2L, family = "beta", seed = 1, tol = 1e-12,
                              restrict = list(x2 = "positive"))
  slopes <- coef(bound)[grepl("[.]x2$", names(coef(bound)))]
  expect_true(all(slopes >= 0))
  expect_identical(sum(slopes == 0), 1L)
  expect_lt(bound$log_likelihood, free$log_likelihood)
  restrictions <- as.data.frame(get_results(bound, "restrictions"))
  expect_identical(sum(restrictions$active), 1L)
  expect_true(all(restrictions$multiplier[restrictions$active] > 0))
  errors <- sqrt(diag(vcov(bound)))
  expect_identical(unname(errors[names(slopes)[slopes == 0]]), 0)
  # A restriction the estimate satisfies leaves the fit as it is.
  satisfied <- mixture_regression(y ~ x1 + x2, data, 2L, family = "beta", seed = 1,
                                  tol = 1e-12, restrict = list(x1 = "positive", x2 = "negative"))
  expect_lte(satisfied$log_likelihood, free$log_likelihood + 1e-8)
  # "b" still names the binomial family under `restrict`.
  binary <- data.frame(u = rbinom(n, 1L, plogis(x1)), x1 = x1)
  expect_identical(mixture_regression(u ~ x1, binary, 1L, family = "b",
                                      restrict = list(x1 = "positive"))$spec$family,
                   "binomial")
})

test_that("a beta outcome beside others has the product of the densities", {
  set.seed(2105)
  n <- 300L
  x <- rnorm(n)
  class <- rbinom(n, 1L, 0.4) + 1L
  mean <- plogis(c(-0.9, 0.8)[class] + c(0.5, -0.3)[class] * x)
  precision <- c(20, 10)[class]
  data <- data.frame(p = rbeta(n, mean * precision, (1 - mean) * precision),
                     y = c(0, 1.5)[class] + 0.4 * x + rnorm(n, 0, 0.8), x = x)
  fit <- mixture_regression(list(p = p ~ x, y = y ~ x), data, 2L,
                            family = c("beta", "gaussian"), seed = 1, tol = 1e-12)
  expect_s3_class(fit, "latents_multivariate_regression")
  own <- fit$params$outcomes
  share <- exp(fit$params$gamma[1L, ]) / sum(exp(fit$params$gamma[1L, ]))
  joint <- vapply(1:2, function(k) {
    beta_mean <- plogis(own$p$beta[1L, k] + own$p$beta[2L, k] * data$x)
    log(share[[k]]) +
      dbeta(data$p, beta_mean * own$p$sigma2[[k]], (1 - beta_mean) * own$p$sigma2[[k]],
            log = TRUE) +
      dnorm(data$y, own$y$beta[1L, k] + own$y$beta[2L, k] * data$x, sqrt(own$y$sigma2[[k]]),
            log = TRUE)
  }, numeric(n))
  expect_equal(fit$log_likelihood, sum(log(rowSums(exp(joint)))), tolerance = 1e-10)
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_identical(residual$parameter[residual$outcome == "p"], rep("precision", 2L))
  expect_equal(residual$estimate[residual$outcome == "p"], unname(own$p$sigma2),
               tolerance = 1e-10)
  expect_true(all(is.finite(residual$std_error)))
  # The score vanishes at the estimates.
  expect_lt(max(abs(colSums(.mvr_unit_scores(fit$spec, fit$params,
                                             .mvr_expectation(fit$spec, fit$params,
                                                              derivatives = TRUE))))), 1e-3)
  drawn <- simulate(fit, seed = 2)
  expect_true(all(drawn$p > 0 & drawn$p < 1))
  # A proportion outside (0, 1) is refused here as in a single regression.
  expect_error(mixture_regression(list(p = I(p + 1) ~ x, y = y ~ x), data, 2L,
                                  family = c("beta", "gaussian")),
               class = "latents_bad_data")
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
