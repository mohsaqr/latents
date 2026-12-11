# Ordinal thresholds shared by the classes, mixture_regression(family =
# "ordinal", thresholds = "equal"): one set of thresholds t, a level a_k per
# class (a_1 = 0), P(Y <= c | k) = plogis(t_c - a_k - x' beta_k). Here: a
# likelihood written from that definition and maximized by optim(), the
# one-class model against MASS::polr(), the refusals, invariances, and the
# default (class-specific thresholds) unchanged. The comparisons with Mplus
# (User's Guide example 8.10) and Latent GOLD are in
# equivalence/test-mplus-ug-ordinal.R.

# Persons with four ordinal outcomes each (waves 0..3) from two classes that
# share their thresholds and differ in level and slope, and a person-level x.
shared_persons <- function(seed = 21, persons = 240, waves = 4) {
  latents:::.mixture_with_seed(seed, {
    class <- 1L + (stats::runif(persons) < 0.45)
    data <- data.frame(person = rep(seq_len(persons), each = waves),
                       wave = rep(seq_len(waves) - 1, persons))
    data$x <- rep(stats::rnorm(persons), each = waves)
    level <- c(0, 1.2)[class]
    slope <- c(-0.3, 0.7)[class]
    latent <- level[data$person] + slope[data$person] * data$wave + 0.4 * data$x +
      stats::rlogis(nrow(data))
    data$y <- rowSums(latent > matrix(c(-0.8, 0.6, 1.8), nrow(data), 3L, byrow = TRUE)) + 1
    data
  })
}

# The log likelihood from the definition: theta = (t_1, log gaps, a_2,
# slopes of wave by class, slope of x, logit of class 2).
shared_log_likelihood <- function(theta, data) {
  thresholds <- cumsum(c(theta[[1L]], exp(theta[2:3])))
  level <- c(0, theta[[4L]])
  wave <- theta[5:6]
  share <- stats::plogis(theta[[8L]])
  persons <- split(data, data$person)
  sum(vapply(persons, function(rows) {
    likelihood <- vapply(1:2, function(k) {
      eta <- level[[k]] + wave[[k]] * rows$wave + theta[[7L]] * rows$x
      upper <- c(thresholds, Inf)[rows$y]
      lower <- c(-Inf, thresholds)[rows$y]
      prod(stats::plogis(upper - eta) - stats::plogis(lower - eta))
    }, numeric(1))
    log(sum(c(1 - share, share) * likelihood))
  }, numeric(1)))
}

shared_fit <- function(data, ...) {
  mixture_regression(y ~ wave + x, data, n_classes = 2, family = "ordinal", id = "person",
                     class_level = "group", common = ~x, thresholds = "equal",
                     n_starts = 2, seed = 1, ...)
}

test_that("the shared-threshold maximum is the maximum of the likelihood written out", {
  skip_on_cran()
  data <- shared_persons()
  fit <- shared_fit(data, tol = 1e-12)
  theta <- coef(fit)
  mapped <- unname(c(theta[c("threshold.common.1|2", "log_threshold_gap.common.2|3",
                             "log_threshold_gap.common.3|4",
                             "coefficient.class_2.(Intercept)",
                             "coefficient.class_1.wave", "coefficient.class_2.wave",
                             "coefficient.common.x", "membership.class_2.(Intercept)")]))
  expect_equal(fit$log_likelihood, shared_log_likelihood(mapped, data), tolerance = 1e-10)
  # optim() from the generating values, not from latents' estimates.
  truth <- c(-0.8, log(1.4), log(1.2), 1.2, -0.3, 0.7, 0.4, 0)
  if (fit$params$beta["wave", 1L] > fit$params$beta["wave", 2L]) {
    truth <- c(-0.8 - 1.2, log(1.4), log(1.2), -1.2, 0.7, -0.3, 0.4, 0)
  }
  best <- stats::optim(truth, function(v) -shared_log_likelihood(v, data), method = "BFGS",
                       control = list(reltol = 1e-14, maxit = 1000))
  expect_identical(best$convergence, 0L)
  expect_equal(-best$value, fit$log_likelihood, tolerance = 1e-7)
  expect_equal(best$par, mapped, tolerance = 1e-3)
  expect_identical(fit$n_parameters, 8L)
  # The classes' thresholds are one set moved by each class's level.
  gaps <- diff(fit$params$thresholds)
  expect_equal(gaps[, 1L], gaps[, 2L], tolerance = 1e-12)
})

test_that("standard errors are the inverse of the numerical Hessian of the likelihood", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  data <- shared_persons()
  fit <- shared_fit(data, tol = 1e-12)
  theta <- coef(fit)
  negative <- function(v) {
    params <- latents:::.mixture_unpack(fit$spec, v, fit$params)
    -latents:::.mixture_expectation(fit$spec, params)$log_likelihood
  }
  hessian <- numDeriv::hessian(negative, theta)
  expect_equal(unname(sqrt(diag(vcov(fit)))), sqrt(diag(solve(hessian))), tolerance = 1e-5)
  coefficients <- get_results(fit, "coefficients")
  expect_setequal(coefficients$term[coefficients$class == "common"],
                  c("threshold:1|2", "threshold:2|3", "threshold:3|4", "x"))
  intercepts <- subset(coefficients, term == "(Intercept)")
  expect_identical(intercepts$class, "class_2")
  expect_true(is.na(intercepts$p_adjusted) && is.na(intercepts$exp_estimate))
})

test_that("one class with shared thresholds is MASS::polr()", {
  skip_if_not_installed("MASS")
  data <- shared_persons(persons = 120)
  shared <- mixture_regression(y ~ wave + x, data, n_classes = 1, family = "ordinal",
                               thresholds = "equal", n_starts = 0, seed = 1)
  varying <- mixture_regression(y ~ wave + x, data, n_classes = 1, family = "ordinal",
                                n_starts = 0, seed = 1)
  reference <- MASS::polr(factor(y) ~ wave + x, data, Hess = TRUE)
  expect_equal(shared$log_likelihood, as.numeric(stats::logLik(reference)), tolerance = 1e-7)
  expect_equal(shared$log_likelihood, varying$log_likelihood, tolerance = 1e-10)
  table <- get_results(shared, "coefficients")
  expect_equal(subset(table, startsWith(term, "threshold:"))$estimate, unname(reference$zeta),
               tolerance = 1e-5)
  expect_equal(subset(table, term %in% c("wave", "x"))$estimate,
               unname(stats::coef(reference)), tolerance = 1e-5)
  expect_equal(subset(table, term %in% c("wave", "x"))$std_error,
               unname(sqrt(diag(stats::vcov(reference)))[c("wave", "x")]), tolerance = 1e-3)
  expect_identical(shared$n_parameters, varying$n_parameters)
})

test_that("shared thresholds are refused outside the ordinal family, by class", {
  data <- shared_persons(persons = 60)
  expect_error(mixture_regression(x ~ wave, data, n_classes = 2, id = "person",
                                  class_level = "group", thresholds = "equal",
                                  n_starts = 1),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ wave, data, n_classes = 2, family = "ordinal",
                                  id = "person", class_level = "group",
                                  thresholds = "shared", n_starts = 1),
               class = "latents_bad_argument")
})

test_that("a shift of the predictors leaves the fit and the slopes' errors unchanged", {
  skip_on_cran()
  data <- shared_persons()
  fit <- shared_fit(data, tol = 1e-12)
  shifted <- transform(data, wave = wave + 2000, x = x - 50)
  moved <- shared_fit(shifted, tol = 1e-12)
  expect_equal(moved$log_likelihood, fit$log_likelihood, tolerance = 1e-9)
  slopes <- function(f) subset(get_results(f, "coefficients"), term %in% c("wave", "x"))
  expect_equal(slopes(moved)$estimate, slopes(fit)$estimate, tolerance = 1e-5)
  expect_equal(slopes(moved)$std_error, slopes(fit)$std_error, tolerance = 1e-5)
  # The class levels absorb the shift: a_2 moves by -2000 times the slope gap.
  level <- function(f) subset(get_results(f, "coefficients"), term == "(Intercept)")$estimate
  gap <- unname(diff(fit$params$beta["wave", ]))
  expect_equal(level(moved), level(fit) - 2000 * gap, tolerance = 1e-6)
  # Category probabilities depend on the model, not on its coordinates.
  expect_equal(predict(moved, type = "probabilities")$probability,
               predict(fit, type = "probabilities")$probability, tolerance = 1e-6)
})

test_that("tables, printing, trajectories and simulation follow the restriction", {
  skip_on_cran()
  data <- shared_persons()
  fit <- shared_fit(data, vcov_type = "robust")
  expect_output(print(fit), "thresholds shared by the classes")
  expect_s3_class(summary(fit), "summary_latents_mixture_regression")
  expect_identical(get_results(fit, "fit")$n_parameters, 8L)
  bounds <- confint(fit)
  expect_identical(rownames(bounds), names(coef(fit)))
  expect_true(all(bounds[, 1L] < bounds[, 2L]))
  trajectory <- latents:::.growth_trajectory_table(fit, 0.95,
                                                   latents:::.trajectory_inference(fit))
  expect_true(all(trajectory$conf_low <= trajectory$estimate &
                    trajectory$estimate <= trajectory$conf_high))
  draws <- simulate(fit, nsim = 1, seed = 3)
  refit <- shared_fit(transform(data, y = draws$sim_1))
  expect_identical(refit$n_parameters, fit$n_parameters)
  expect_error(parameter_inference(fit), class = "latents_bad_argument")
})

test_that("without `thresholds` the fit is the one released before the option", {
  skip_on_cran()
  data <- shared_persons()
  fit <- mixture_regression(y ~ wave + x, data, n_classes = 2, family = "ordinal",
                            id = "person", class_level = "group", common = ~x,
                            n_starts = 2, seed = 1, vcov_type = "robust",
                            acceleration = "none")
  # Values of 1.4.15, the version before `thresholds` (macOS, R 4.5.2), with
  # its plain EM.
  expect_null(fit$spec$thresholds)
  expect_equal(fit$log_likelihood, -1189.787968730899, tolerance = 1e-9)
  expect_equal(unname(coef(fit)),
               c(-0.4757163837, 0.7625493604, 0.4644851954, -1.1104627174, 0.3656368644,
                 0.0827465013, -2.2755669597, 0.6159193456, 0.0068714080, -0.3337705314),
               tolerance = 1e-6)
  expect_equal(unname(sqrt(diag(vcov(fit)))),
               c(0.0870423812, 0.1132487898, 0.0714327159, 0.1526568689, 0.0744566455,
                 0.1104486408, 0.3078153588, 0.1450804023, 0.1177502012, 0.1514430514),
               tolerance = 1e-5)
  expect_identical(fit$n_parameters, 10L)
  expect_identical(names(coef(fit))[4:5], c("threshold.class_1.1|2",
                                            "log_threshold_gap.class_1.2|3"))
})
