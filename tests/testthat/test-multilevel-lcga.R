# A two-level latent class growth model with a random class logit
# (R/multilevel-random.R, .mlr_block_trajectory(); R/multilevel-random-fit.R,
# .mlr_trajectory_fit()): mixture_regression() with id (persons),
# class_level = "group", cluster and random_membership = TRUE.

skip_on_cran()

# Persons in clusters with four occasions; the class logit of a person has a
# normal effect of its cluster. One outcome per family.
lcga_data <- function(n_clusters = 40L, size = 8L, seed = 21L, logit_sd = 1.1) {
  set.seed(seed)
  cluster <- rep(seq_len(n_clusters), each = size)
  n <- length(cluster)
  x <- stats::rnorm(n)
  class <- 1L + (stats::runif(n) < stats::plogis(0.2 + logit_sd * stats::rnorm(n_clusters)[cluster]))
  long <- data.frame(person = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  long$school <- cluster[long$person] + 100L
  long$x <- x[long$person]
  k <- class[long$person]
  eta <- c(-0.8, 0.6)[k] + c(0.1, 0.7)[k] * long$time
  latent <- eta + stats::rlogis(nrow(long))
  long$ordinal <- 1L + (latent > 0) + (latent > 1.2)
  long$binary <- as.integer(stats::runif(nrow(long)) < stats::plogis(eta))
  long$normal <- c(0, 1.5)[k] + c(0.2, 0.8)[k] * long$time + stats::rnorm(nrow(long))
  long$count <- stats::rpois(nrow(long), exp(c(0, 0.8)[k] + c(0.1, 0.3)[k] * long$time))
  long
}

fit_lcga <- function(formula, data, family, ...) {
  mixture_regression(formula, data, n_classes = 2, family = family, id = "person",
                     class_level = "group", cluster = "school", random_membership = TRUE,
                     n_starts = 2, seed = 1, ...)
}

# The density of every row in every class, written out from the estimates.
row_density <- function(fit, data, outcome, inverse_link = stats::plogis) {
  theta <- coef(fit)
  value <- function(name) unname(theta[[paste0("trajectory.", name)]])
  one_class <- function(k) {
    slope <- value(sprintf("coefficient.class_%d.time", k))
    switch(fit$family,
      ordinal = {
        shared <- "trajectory.threshold.common.1|2" %in% names(theta)
        scope <- if (shared) "common" else sprintf("class_%d", k)
        first <- value(sprintf("threshold.%s.1|2", scope))
        cuts <- c(first, first + exp(value(sprintf("log_threshold_gap.%s.2|3", scope))))
        intercept <- if (shared && k > 1L) value(sprintf("coefficient.class_%d.(Intercept)", k)) else 0
        eta <- intercept + slope * data$time
        cumulative <- cbind(0, stats::plogis(cuts[[1L]] - eta), stats::plogis(cuts[[2L]] - eta), 1)
        at <- cbind(seq_len(nrow(data)), data[[outcome]])
        cumulative[cbind(at[, 1L], at[, 2L] + 1L)] - cumulative[at]
      },
      binomial = stats::dbinom(data[[outcome]], 1L, inverse_link(
        value(sprintf("coefficient.class_%d.(Intercept)", k)) + slope * data$time)),
      gaussian = stats::dnorm(
        data[[outcome]],
        value(sprintf("coefficient.class_%d.(Intercept)", k)) + slope * data$time,
        exp(value(if ("trajectory.log_sigma.all" %in% names(theta)) "log_sigma.all" else
          sprintf("log_sigma.class_%d", k)))),
      poisson = stats::dpois(data[[outcome]], exp(
        value(sprintf("coefficient.class_%d.(Intercept)", k)) + slope * data$time)))
  }
  cbind(one_class(1L), one_class(2L))
}

# The log likelihood by stats::integrate() over the cluster's effect: the
# product over a cluster's persons of their two-class mixtures, the density of
# a person the product of its rows' densities.
written_log_likelihood <- function(fit, data, outcome, covariate = NULL,
                                   inverse_link = stats::plogis) {
  theta <- coef(fit)
  person_log <- rowsum(log(row_density(fit, data, outcome, inverse_link)), data$person)
  first <- !duplicated(data$person)
  school <- data$school[first]
  fixed <- theta[["membership.(Intercept).class_2"]] +
    if (is.null(covariate)) rep(0, sum(first)) else
      theta[[sprintf("membership.%s.class_2", covariate)]] * data[[covariate]][first]
  loading <- theta[["random.membership.class_2"]]
  one_cluster <- function(rows) {
    log_integrand <- function(u) {
      vapply(u, function(value) {
        eta <- fixed[rows] + loading * value
        first_class <- stats::plogis(-eta, log.p = TRUE) + person_log[rows, 1L]
        second_class <- stats::plogis(eta, log.p = TRUE) + person_log[rows, 2L]
        largest <- pmax(first_class, second_class)
        sum(largest + log(exp(first_class - largest) + exp(second_class - largest)))
      }, numeric(1))
    }
    centre <- stats::optimize(function(u) log_integrand(u) + stats::dnorm(u, log = TRUE),
                              c(-8, 8), maximum = TRUE)
    scaled <- function(u) exp(log_integrand(u) + stats::dnorm(u, log = TRUE) - centre$objective)
    centre$objective + log(stats::integrate(scaled, -Inf, Inf, rel.tol = 1e-11,
                                            subdivisions = 500L)$value)
  }
  sum(vapply(split(seq_along(school), school), one_cluster, numeric(1)))
}

data <- lcga_data()
fits <- list(
  ordinal = fit_lcga(ordinal ~ time, data, "ordinal", thresholds = "equal",
                     integration_points = 30),
  ordinal_varying = fit_lcga(ordinal ~ time, data, "ordinal", integration_points = 30),
  binary = fit_lcga(binary ~ time, data, "binomial", integration_points = 30),
  normal = fit_lcga(normal ~ time, data, "gaussian", integration_points = 30),
  count = fit_lcga(count ~ time, data, "poisson", integration_points = 30))
outcomes <- c(ordinal = "ordinal", ordinal_varying = "ordinal", binary = "binary",
              normal = "normal", count = "count")

# The adaptive rule of 30 points against the integral. The agreement shown is
# 3e-10 and 3e-9 (ordinal), 5e-8 (binary), 2e-11 (Gaussian) and 6e-12 (count)
# in the log likelihood; the bounds are ten times that, and no less than 1e-8,
# the accuracy asked of stats::integrate() over 40 clusters. (Until the review
# of 2026-12-13 the rule dropped its nodes of small Gauss-Hermite weight, 6 of
# the 30, and the binary fit was 8e-5 from the integral.)
test_that("the log likelihood is the cluster integral written out", {
  bound <- c(ordinal = 1e-8, ordinal_varying = 3e-8, binary = 5e-7, normal = 1e-8,
             count = 1e-8)
  for (name in names(fits)) {
    expect_s3_class(fits[[name]], "latents_multilevel_random")
    expect_lt(abs(as.numeric(logLik(fits[[name]])) -
                    written_log_likelihood(fits[[name]], data, outcomes[[name]])),
              bound[[name]], label = name)
  }
  expect_identical(vapply(fits, function(fit) length(coef(fit)), integer(1)),
                   c(ordinal = 7L, ordinal_varying = 8L, binary = 6L, normal = 8L, count = 6L))
})

test_that("a membership covariate of the persons enters the written likelihood", {
  fit <- fit_lcga(binary ~ time, data, "binomial", membership = ~ x, integration_points = 30)
  # Shown: 5.2e-8.
  expect_lt(abs(as.numeric(logLik(fit)) - written_log_likelihood(fit, data, "binary", "x")),
            5e-7)
  expect_true("membership.x.class_2" %in% names(coef(fit)))
})

test_that("the probit link and a shared residual variance enter the written likelihood", {
  probit <- fit_lcga(binary ~ time, data, "binomial", link = "probit", integration_points = 30)
  expect_lt(abs(as.numeric(logLik(probit)) -
                  written_log_likelihood(probit, data, "binary", inverse_link = stats::pnorm)),
            5e-7)
  equal <- fit_lcga(normal ~ time, data, "gaussian", variance = "equal",
                    integration_points = 30)
  expect_true("trajectory.log_sigma.all" %in% names(coef(equal)))
  expect_lt(abs(as.numeric(logLik(equal)) - written_log_likelihood(equal, data, "normal")), 1e-8)
  expect_lte(as.numeric(logLik(equal)), as.numeric(logLik(fits$normal)) + 1e-8)
})

test_that("the scores are the derivative of the written likelihood", {
  for (name in c("ordinal", "binary", "normal")) {
    fit <- fits[[name]]
    theta <- coef(fit) + 0.03
    moved <- fit
    analytic <- colSums(.mlr_adaptive(fit$spec)(theta, scores = TRUE)$scores)
    numeric <- vapply(seq_along(theta), function(j) {
      shifted <- function(step) {
        moved$theta <- replace(theta, j, theta[[j]] + step)
        written_log_likelihood(moved, data, outcomes[[name]])
      }
      (shifted(1e-4) - shifted(-1e-4)) / 2e-4
    }, numeric(1))
    # Relative agreement shown: 1.1e-7 at worst (ordinal), the accuracy of
    # the differences of the written likelihood.
    expect_equal(unname(analytic), numeric, tolerance = 2e-6, info = name)
  }
})

test_that("without spread the model is the latent class growth model", {
  for (name in c("ordinal", "binary", "normal")) {
    fit <- fits[[name]]
    single <- mixture_regression(
      stats::as.formula(paste(outcomes[[name]], "~ time")), data, n_classes = 2,
      family = fit$family, id = "person", class_level = "group", n_starts = 2, seed = 1,
      thresholds = if (identical(name, "ordinal")) "equal" else "varying")
    expect_equal(fit$baseline$log_likelihood, as.numeric(logLik(single)), tolerance = 1e-8,
                 info = name)
    at_zero <- fit$baseline$theta
    expect_equal(at_zero[["random.membership.class_2"]], 0)
    expect_equal(.mlr_adaptive(fit$spec)(at_zero)$log_likelihood,
                 as.numeric(logLik(single)), tolerance = 1e-8, info = name)
    expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(single)) - 1e-8)
  }
})

test_that("the fit does not depend on the order of the rows or the labels of the clusters", {
  fit <- fits$ordinal
  set.seed(5)
  shuffled <- data[sample(nrow(data)), ]
  shuffled$school <- 1000L - shuffled$school
  again <- fit_lcga(ordinal ~ time, shuffled, "ordinal", thresholds = "equal",
                    integration_points = 30)
  expect_equal(as.numeric(logLik(again)), as.numeric(logLik(fit)), tolerance = 1e-7)
  expect_equal(get_results(again, "random_effects")$variance,
               get_results(fit, "random_effects")$variance, tolerance = 1e-4)
  # Time in other units: the slopes scale, nothing else moves.
  slower <- transform(data, time = time * 10)
  scaled <- fit_lcga(ordinal ~ time, slower, "ordinal", thresholds = "equal",
                     integration_points = 30)
  expect_equal(as.numeric(logLik(scaled)), as.numeric(logLik(fit)), tolerance = 1e-7)
  # The classes are numbered by the search: compared in order of size.
  slopes <- c("trajectory.coefficient.class_1.time", "trajectory.coefficient.class_2.time")
  expect_equal(sort(unname(coef(scaled)[slopes])) * 10, sort(unname(coef(fit)[slopes])),
               tolerance = 1e-4)
})

test_that("the tables describe persons within clusters", {
  fit <- fits$ordinal
  n_persons <- length(unique(data$person))
  expect_true(all(c("thresholds", "trajectories", "random_effects", "clusters") %in%
                    names(get_results(fit, "all"))))
  assignments <- get_results(fit, "assignments")
  expect_identical(nrow(assignments), n_persons)
  expect_true(all(c("person", "school", "class", "posterior_class_1") %in% names(assignments)))
  first <- !duplicated(data$person)
  expect_identical(assignments$school, data$school[first][order(data$person[first])])
  expect_equal(assignments$posterior_class_1 + assignments$posterior_class_2,
               rep(1, n_persons), tolerance = 1e-12)
  clusters <- get_results(fit, "clusters")
  expect_identical(nrow(clusters), length(unique(data$school)))
  expect_identical(sum(clusters$n_units), n_persons)
  expect_equal(sum(clusters$log_likelihood), as.numeric(logLik(fit)), tolerance = 1e-10)
  # Thresholds: the shared ones moved down by each class's intercept.
  thresholds <- get_results(fit, "thresholds")
  theta <- coef(fit)
  shared <- theta[["trajectory.threshold.common.1|2"]] +
    c(0, exp(theta[["trajectory.log_threshold_gap.common.2|3"]]))
  expect_equal(thresholds$estimate,
               c(shared, shared - theta[["trajectory.coefficient.class_2.(Intercept)"]]),
               tolerance = 1e-10)
  expect_true(all(is.finite(thresholds$standard_error)))
  # Trajectories: the expected category from the cumulative probabilities.
  trajectories <- get_results(fit, "trajectories")
  expect_identical(nrow(trajectories), 8L)
  expected <- vapply(seq_len(8L), function(row) {
    k <- trajectories$class[[row]]
    cuts <- thresholds$estimate[thresholds$class == k]
    eta <- theta[[sprintf("trajectory.coefficient.class_%d.time", k)]] * trajectories$time[[row]]
    1 + sum(1 - stats::plogis(cuts - eta))
  }, numeric(1))
  expect_equal(trajectories$response, expected, tolerance = 1e-10)
  # The variance and its delta-method error from the loading.
  random <- get_results(fit, "random_effects")
  expect_equal(random$variance, theta[["random.membership.class_2"]]^2, tolerance = 1e-12)
  expect_equal(random$standard_error,
               2 * abs(theta[["random.membership.class_2"]]) * random$standard_deviation_error,
               tolerance = 1e-5)
  residual <- get_results(fits$normal, "residual_variances")
  expect_equal(residual$sd, unname(exp(coef(fits$normal)[
    c("trajectory.log_sigma.class_1", "trajectory.log_sigma.class_2")])), tolerance = 1e-10)
  expect_output(print(fit), "Two-level latent class growth model")
  expect_no_error(summary(fit))
})

test_that("requests the model does not take are refused by class", {
  crossed <- data
  crossed$school[[2L]] <- crossed$school[[nrow(crossed)]]
  expect_error(fit_lcga(binary ~ time, crossed, "binomial"), class = "latents_bad_data")
  unknown <- data
  unknown$school[[3L]] <- NA
  expect_error(fit_lcga(binary ~ time, unknown, "binomial"), class = "latents_bad_data")
  expect_error(fit_lcga(factor(ordinal) ~ time, data, "nominal"),
               class = "latents_bad_argument")
  expect_error(fit_lcga(normal ~ time, data, "gaussian", random = ~ time),
               class = "latents_bad_argument")
  expect_error(fit_lcga(binary ~ time, data, "binomial", n_group_classes = 2),
               class = "latents_bad_argument")
  expect_error(fit_lcga(binary ~ time, data, "binomial", weights = "x"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(binary ~ time, data, n_classes = 1, family = "binomial",
                                  id = "person", class_level = "group", cluster = "school",
                                  random_membership = TRUE), class = "latents_bad_argument")
  expect_error(mixture_regression(binary ~ time, data, n_classes = 2, family = "binomial",
                                  id = "person", class_level = "group",
                                  random_membership = TRUE), class = "latents_bad_argument")
  single <- transform(data, school = person)
  expect_error(fit_lcga(binary ~ time, single, "binomial"), class = "latents_not_identified")
  expect_error(predict(fits$binary), class = "latents_unsupported_prediction")
  drawn <- simulate(fits$binary, seed = 1)
  expect_named(drawn, "sim_1")
  expect_identical(nrow(drawn), fits$binary$n_rows)
  expect_true(all(drawn$sim_1 %in% 0:1))
})

test_that("the verbs that do not take the fit refuse it by class", {
  fit <- fits$binary
  expect_error(three_step(fit, data, outcome = "x"), class = "latents_not_a_fit")
  expect_error(bootstrap_lrt(fit, fit, iter = 2L), class = "latents_not_a_fit")
  expect_error(compare_models(fit, fit), class = "latents_bad_argument")
  expect_error(polish(fit), class = "latents_bad_argument")
  expect_error(wald_test(fit, "membership.(Intercept).class_2 = 0"),
               class = "latents_not_a_fit")
  expect_error(score_tests(fit), class = "latents_not_a_fit")
  expect_error(enumerate_regressions(binary ~ time, data, n_classes = 1:2, family = "binomial",
                                     id = "person", class_level = "group", cluster = "school",
                                     random_membership = TRUE),
               class = "latents_bad_argument")
})
