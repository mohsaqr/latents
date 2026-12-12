# Survival mixtures of mixture_regression(): accelerated failure time
# families, the Cox model and the discrete-time model. Likelihoods are
# checked against values written here with base R density functions and
# explicit sums; the comparisons with survival, flexsurv, Mplus and Latent
# GOLD are in tests/equivalence/test-survival-mixture.R.

survival_rows <- function(seed = 11, n = 400, family = "weibull") {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * z))
    error <- switch(family, weibull = log(stats::rexp(n)), lognormal = stats::rnorm(n),
                    loglogistic = stats::rlogis(n), exponential = log(stats::rexp(n)))
    scale <- if (identical(family, "exponential")) c(1, 1) else c(0.5, 0.4)
    location <- if (identical(family, "exponential")) c(0, 3) else c(0.5, 2.5)
    log_time <- location[class] + c(0.5, -0.4)[class] * x + scale[class] * error
    censor <- stats::rexp(n, 1 / 40)
    data.frame(time = pmin(exp(log_time), censor),
               event = as.numeric(exp(log_time) <= censor), x = x, z = z,
               g = factor(sample(c("a", "b"), n, replace = TRUE)))
  })
}

discrete_rows <- function(seed = 5, n = 600, n_periods = 4L) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(1.2 * z))
    intercepts <- rbind(c(-2.2, -2, -1.8, -1.6), c(-0.2, 0.1, 0.4, 0.6))
    hazard <- stats::plogis(intercepts[class, ] + 0.7 * x)
    fails <- matrix(stats::runif(n * n_periods), n) < hazard
    first <- apply(fails, 1L, function(row) if (any(row)) which(row)[1L] else n_periods + 1L)
    censor <- sample(c(3L, 4L, 4L), n, replace = TRUE)
    data.frame(period = pmin(first, censor), event = as.numeric(first <= censor),
               x = x, z = z)
  })
}

# The log likelihood of an accelerated failure time mixture from the
# estimates, with the distribution functions of base R.
aft_log_likelihood <- function(fit, data, family) {
  estimates <- coef(fit)
  prior_2 <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] +
                             estimates[["membership:class_2:z"]] * data$z)
  class_density <- function(class) {
    location <- estimates[[sprintf("class_%d:(Intercept)", class)]] +
      estimates[[sprintf("class_%d:x", class)]] * data$x
    scale <- if (identical(family, "exponential")) 1 else
      exp(estimates[[sprintf("class_%d:log_scale", class)]])
    density <- switch(family,
      exponential = stats::dexp(data$time, exp(-location)),
      weibull = stats::dweibull(data$time, 1 / scale, exp(location)),
      lognormal = stats::dlnorm(data$time, location, scale),
      loglogistic = stats::dlogis(log(data$time), location, scale) / data$time)
    survivor <- switch(family,
      exponential = stats::pexp(data$time, exp(-location), lower.tail = FALSE),
      weibull = stats::pweibull(data$time, 1 / scale, exp(location), lower.tail = FALSE),
      lognormal = stats::plnorm(data$time, location, scale, lower.tail = FALSE),
      loglogistic = stats::plogis(log(data$time), location, scale, lower.tail = FALSE))
    ifelse(data$event > 0, density, survivor)
  }
  sum(log((1 - prior_2) * class_density(1L) + prior_2 * class_density(2L)))
}

test_that("the log likelihood of each AFT family is the one base R's densities give", {
  invisible(lapply(c("exponential", "weibull", "lognormal", "loglogistic"), function(family) {
    data <- survival_rows(family = family)
    fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                              membership = ~z, n_starts = 4, seed = 1)
    expect_s3_class(fit, "latents_survival_mixture")
    expect_true(fit$converged)
    expect_equal(as.numeric(logLik(fit)), aft_log_likelihood(fit, data, family),
                 tolerance = 1e-10, label = family)
    # The score is zero at the maximum.
    expect_lt(fit$score_norm, 1e-3)
  }))
})

test_that("the Breslow likelihood of a Cox fit is the hand-written one, with ties", {
  data <- data.frame(time = c(2, 3, 3, 5, 5, 7, 8, 9), event = c(1, 1, 1, 0, 1, 1, 0, 1),
                     x = c(0.3, -1.1, 0.8, 0.2, -0.4, 1.5, -0.7, 0.1))
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = "cox")
  beta <- coef(fit)[["class_1:x"]]
  relative <- exp(beta * data$x)
  event_times <- c(2, 3, 5, 7, 9)
  n_events <- c(1, 2, 1, 1, 1)
  at_risk <- vapply(event_times, function(time) sum(relative[data$time >= time]), numeric(1))
  jump <- n_events / at_risk
  cumulative <- vapply(data$time, function(time) sum(jump[event_times <= time]), numeric(1))
  by_hand <- sum(data$event * (log(jump[match(data$time, event_times)]) + beta * data$x),
                 na.rm = TRUE) - sum(cumulative * relative)
  expect_equal(as.numeric(logLik(fit)), by_hand, tolerance = 1e-10)
  baseline <- as.data.frame(get_results(fit, "baseline"))
  expect_equal(baseline$time, event_times)
  expect_equal(baseline$n_events, n_events)
  expect_equal(baseline$hazard, jump, tolerance = 1e-8)
  # The coefficient solves the partial-likelihood score equation.
  score <- sum(data$event * data$x) -
    sum(n_events * vapply(event_times, function(time) {
      risk <- data$time >= time
      sum(relative[risk] * data$x[risk]) / sum(relative[risk])
    }, numeric(1)))
  expect_lt(abs(score), 1e-6)
})

test_that("the analytic score is the numerical derivative, and the rows' scores sum to it", {
  cases <- list(weibull = survival_rows(n = 150), cox = survival_rows(n = 150),
                loglogistic = survival_rows(n = 150, family = "loglogistic"),
                lognormal = survival_rows(n = 150, family = "lognormal"))
  invisible(lapply(names(cases), function(family) {
    fit <- mixture_regression(Surv(time, event) ~ x + g, cases[[family]], n_classes = 2,
                              family = family, membership = ~z, common = "g",
                              n_starts = 1, seed = 2, max_iter = 20, vcov_type = "none") |>
      withCallingHandlers(latents_unconverged = function(w) invokeRestart("muffleWarning"))
    point <- .survmix_pack(fit$layout, fit$params) + 0.03
    total <- function(theta) {
      sum(.survmix_evaluate(fit$spec, fit$layout,
                            .survmix_unpack(fit$layout, theta))$log_likelihood)
    }
    analytic <- .survmix_evaluate(fit$spec, fit$layout, .survmix_unpack(fit$layout, point),
                                  "gradient")$gradient
    numeric <- vapply(seq_along(point), function(j) {
      step <- replace(numeric(length(point)), j, 1e-5)
      (total(point + step) - total(point - step)) / 2e-5
    }, numeric(1))
    expect_equal(analytic, numeric, tolerance = 1e-5, label = family)
    scores <- .survmix_evaluate(fit$spec, fit$layout, .survmix_unpack(fit$layout, point),
                                "scores")$scores
    expect_equal(colSums(scores), analytic, tolerance = 1e-10)
  }))
})

test_that("a fit does not depend on the order of the rows or, beyond a shift, on the time unit", {
  data <- survival_rows(n = 300)
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "weibull",
                            n_starts = 4, seed = 3)
  shuffled <- data[rev(seq_len(nrow(data))), ]
  again <- mixture_regression(Surv(time, event) ~ x, shuffled, n_classes = 2,
                              family = "weibull", n_starts = 4, seed = 3)
  expect_equal(as.numeric(logLik(again)), as.numeric(logLik(fit)), tolerance = 1e-8)
  # Days instead of months: every location moves by log(30), nothing else,
  # and the log likelihood by minus the number of events times log(30).
  days <- transform(data, time = time * 30)
  rescaled <- mixture_regression(Surv(time, event) ~ x, days, n_classes = 2,
                                 family = "weibull", n_starts = 4, seed = 3)
  expect_equal(as.numeric(logLik(rescaled)),
               as.numeric(logLik(fit)) - sum(data$event) * log(30), tolerance = 1e-8)
  ordered <- function(object) {
    estimates <- coef(object)
    first <- which.min(estimates[c("class_1:(Intercept)", "class_2:(Intercept)")])
    unname(estimates[paste0("class_", c(first, 3L - first), ":",
                            rep(c("(Intercept)", "x", "log_scale"), each = 2L))])
  }
  expect_equal(ordered(rescaled), ordered(fit) + c(log(30), log(30), 0, 0, 0, 0),
               tolerance = 1e-5)
  # A Cox fit is unchanged by any increasing transformation of time.
  cox <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "cox",
                            membership = ~z, n_starts = 3, seed = 3)
  cox_squared <- mixture_regression(Surv(time^2, event) ~ x, data, n_classes = 2,
                                    family = "cox", membership = ~z, n_starts = 3, seed = 3)
  expect_equal(as.numeric(logLik(cox_squared)), as.numeric(logLik(cox)), tolerance = 1e-8)
  expect_equal(sort(unname(coef(cox_squared))), sort(unname(coef(cox))), tolerance = 1e-5)
})

test_that("shared coefficients and a shared scale are one parameter each", {
  data <- survival_rows(n = 300)
  free <- mixture_regression(Surv(time, event) ~ x + g, data, n_classes = 2,
                             family = "weibull", n_starts = 3, seed = 4)
  shared <- mixture_regression(Surv(time, event) ~ x + g, data, n_classes = 2,
                               family = "weibull", common = "g", variance = "equal",
                               n_starts = 3, seed = 4)
  expect_identical(length(coef(free)), 9L)
  expect_identical(length(coef(shared)), 7L)
  expect_true(all(c("common:gb", "log_scale") %in% names(coef(shared))))
  expect_lte(as.numeric(logLik(shared)), as.numeric(logLik(free)) + 1e-6)
  table <- as.data.frame(get_results(shared, "coefficients"))
  expect_identical(sum(table$class == "common"), 1L)
  scales <- as.data.frame(get_results(shared, "scales"))
  expect_identical(scales$class, c("common", "common"))
  expect_equal(prod(scales$estimate), 1, tolerance = 1e-12)
})

test_that("the tables are tidy and their derived quantities follow from the estimates", {
  data <- survival_rows(n = 300)
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "weibull",
                            membership = ~z, n_starts = 3, seed = 5)
  estimates <- coef(fit)
  tables <- get_results(fit, "all")
  expect_named(tables, c("coefficients", "scales", "hazard_ratios", "time_ratios",
                         "survival", "classes", "membership", "fit", "assignments",
                         "starts"))
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  # Weibull hazard ratio of a term: exp(-beta / sigma).
  hazard <- as.data.frame(tables$hazard_ratios)
  expect_equal(hazard$hazard_ratio,
               exp(-estimates[c("class_1:x", "class_2:x")] /
                     exp(estimates[c("class_1:log_scale", "class_2:log_scale")])),
               ignore_attr = TRUE, tolerance = 1e-12)
  # Its delta-method standard error, from the covariance of (beta, log sigma).
  covariance <- vcov(fit)[c("class_1:x", "class_1:log_scale"), c("class_1:x", "class_1:log_scale")]
  ratio <- hazard$log_hazard_ratio[[1L]]
  gradient <- c(-exp(-estimates[["class_1:log_scale"]]), -ratio)
  expect_equal(hazard$std_error[[1L]], sqrt(drop(gradient %*% covariance %*% gradient)),
               tolerance = 1e-10)
  expect_equal(as.data.frame(tables$time_ratios)$time_ratio,
               exp(unname(estimates[c("class_1:x", "class_2:x")])), tolerance = 1e-12)
  # Survival curves at the predictors' means are pweibull's.
  curve <- as.data.frame(get_results(fit, "survival", times = c(1, 4, 9)))
  expect_named(curve, c("class", "time", "survival", "conf_low", "conf_high",
                        "cumulative_hazard"))
  location <- estimates[["class_1:(Intercept)"]] + estimates[["class_1:x"]] * mean(data$x)
  expect_equal(curve$survival[1:3],
               stats::pweibull(c(1, 4, 9), exp(-estimates[["class_1:log_scale"]]),
                               exp(location), lower.tail = FALSE), tolerance = 1e-10)
  expect_true(all(curve$conf_low <= curve$survival & curve$survival <= curve$conf_high))
  expect_true(all(curve$conf_low >= 0 & curve$conf_high <= 1))
  classes <- as.data.frame(tables$classes)
  expect_equal(sum(classes$share), 1, tolerance = 1e-12)
  expect_identical(sum(classes$n_assigned), nrow(data))
  fit_table <- as.data.frame(tables$fit)
  expect_equal(fit_table$bic, -2 * fit_table$log_likelihood + log(300) * 8, tolerance = 1e-10)
  expect_identical(fit_table$n_events, sum(data$event))
  expect_identical(nobs(fit), 300L)
  expect_identical(attr(logLik(fit), "df"), 8L)
  expect_identical(dim(vcov(fit)), c(8L, 8L))
  expect_identical(nrow(confint(fit)), 8L)
  expect_identical(as.data.frame(fit), get_results(fit, "coefficients"))
  expect_output(print(fit), "Weibull accelerated failure time")
  expect_output(print(summary(fit)), "Hazard ratios")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
  # Every scale of the plot is used by a layer: building it warns of nothing.
  expect_no_warning(ggplot2::ggplot_build(plot(fit)))
})

test_that("a Cox mixture reports hazard ratios, a baseline and class survival curves", {
  data <- survival_rows(n = 300)
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "cox",
                            membership = ~z, n_starts = 3, seed = 6)
  estimates <- coef(fit)
  expect_named(estimates, c("class_1:x", "class_2:x", "class_2:(Intercept)",
                            "membership:class_2:(Intercept)", "membership:class_2:z"))
  hazard <- as.data.frame(get_results(fit, "hazard_ratios"))
  expect_equal(hazard$hazard_ratio,
               exp(unname(estimates[c("class_1:x", "class_2:(Intercept)", "class_2:x")])),
               tolerance = 1e-12)
  baseline <- as.data.frame(get_results(fit, "baseline"))
  expect_identical(nrow(baseline), length(unique(data$time[data$event > 0])))
  expect_equal(baseline$cumulative_hazard, cumsum(baseline$hazard), tolerance = 1e-12)
  at <- stats::median(data$time)
  curve <- as.data.frame(get_results(fit, "survival", times = c(0, at)))
  cumulative <- sum(baseline$hazard[baseline$time <= at])
  expect_equal(curve$survival,
               c(1, exp(-cumulative * exp(estimates[["class_1:x"]] * mean(data$x))),
                 1, exp(-cumulative * exp(estimates[["class_2:(Intercept)"]] +
                                            estimates[["class_2:x"]] * mean(data$x)))),
               tolerance = 1e-10)
  expect_true(all(is.na(curve$conf_low[curve$time == 0])))
  # The baseline jumps are not counted among the parameters.
  expect_identical(as.data.frame(get_results(fit, "fit"))$n_parameters, 5L)
  robust <- vcov(fit, type = "robust")
  expect_identical(dim(robust), c(5L, 5L))
  expect_true(all(diag(robust) > 0))
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
  # Every scale of the plot is used by a layer: building it warns of nothing.
  expect_no_warning(ggplot2::ggplot_build(plot(fit)))
})

test_that("the outcome and the arguments are validated, by class", {
  data <- survival_rows(n = 120)
  expect_error(mixture_regression(time ~ x, data, 2, family = "weibull"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, time, event) ~ x, data, 2, family = "weibull"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, x) ~ z, data, 2, family = "weibull"),
               class = "latents_bad_data")
  expect_error(mixture_regression(Surv(time - 5, event) ~ x, data, 2, family = "weibull"),
               class = "latents_bad_data")
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 2, family = "weibull",
                                  weights = "z"), class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 2, family = "cox",
                                  random = "x"), class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 2, family = "exponential",
                                  variance = "equal"), class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, event) ~ 0 + x, data, 2, family = "weibull"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(Surv(time, event) ~ 1, data, 2, family = "cox"),
               class = "latents_not_identified")
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 0, family = "cox"),
               class = "latents_bad_argument")
  # The outer product of the scores has no meaning with a jump per event time.
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 1, family = "cox",
                                  vcov_type = "opg"),
               class = "latents_unsupported_inference")
  expect_error(vcov(mixture_regression(Surv(time, event) ~ x, data, 1, family = "cox"),
                    type = "opg"), class = "latents_unsupported_inference")
  expect_error(get_results(mixture_regression(Surv(time, event) ~ x, data, 1,
                                              family = "weibull"), "baseline"),
               class = "latents_bad_argument")
  holed <- data
  holed$x[3] <- NA
  expect_error(mixture_regression(Surv(time, event) ~ x, holed, 1, family = "weibull"),
               class = "latents_missing_data")
  expect_message(omitted <- mixture_regression(Surv(time, event) ~ x, holed, 1,
                                               family = "weibull", missing = "omit"),
                 class = "latents_rows_dropped")
  expect_identical(nobs(omitted), 119L)
  # The other families are untouched by the survival branch.
  expect_error(mixture_regression(Surv(time, event) ~ x, data, 2), class = "error")
})

test_that("a seed makes the fit reproducible and leaves the caller's random stream alone", {
  data <- survival_rows(n = 200)
  set.seed(99)
  before <- .Random.seed
  first <- mixture_regression(Surv(time, event) ~ x, data, 2, family = "lognormal",
                              n_starts = 3, seed = 7)
  expect_identical(.Random.seed, before)
  second <- mixture_regression(Surv(time, event) ~ x, data, 2, family = "lognormal",
                               n_starts = 3, seed = 7)
  expect_identical(coef(first), coef(second))
  starts <- as.data.frame(get_results(first, "starts"))
  expect_named(starts, c("start", "kind", "log_likelihood", "converged", "iterations",
                         "stage", "degenerate", "selected"))
  expect_identical(sum(starts$selected), 1L)
})

test_that("the discrete-time model is the mixture of the period indicators", {
  data <- discrete_rows()
  fit <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 2,
                            family = "discrete_survival", common = "x", membership = ~z,
                            n_starts = 6, seed = 8)
  expect_s3_class(fit, c("latents_discrete_survival", "latents_mixture_regression"),
                  exact = TRUE)
  estimates <- coef(fit)
  # The likelihood from (period, event) directly: a person survives the
  # periods before the last and has the event, or not, in the last.
  logit <- function(class, period) {
    estimates[[sprintf("coefficient.class_%d.period%d", class, period)]] +
      estimates[["coefficient.common.x"]] * data$x
  }
  class_likelihood <- function(class) {
    terms <- vapply(seq_len(4L), function(period) {
      hazard <- stats::plogis(logit(class, period))
      ifelse(period < data$period, 1 - hazard,
             ifelse(period == data$period, ifelse(data$event > 0, hazard, 1 - hazard), 1))
    }, numeric(nrow(data)))
    apply(terms, 1L, prod)
  }
  prior_2 <- stats::plogis(estimates[["membership.class_2.(Intercept)"]] +
                             estimates[["membership.class_2.z"]] * data$z)
  by_hand <- sum(log((1 - prior_2) * class_likelihood(1L) + prior_2 * class_likelihood(2L)))
  expect_equal(as.numeric(logLik(fit)), by_hand, tolerance = 1e-9)
  expect_identical(nobs(fit), nrow(data))
  # Hazards at the mean of x, and survival as their running product.
  hazards <- as.data.frame(get_results(fit, "hazards"))
  expect_named(hazards, c("class", "period", "at_risk", "events", "hazard", "conf_low",
                          "conf_high", "logit", "std_error"))
  expect_identical(hazards$at_risk[1:4],
                   vapply(1:4, function(period) sum(data$period >= period), integer(1)))
  expect_identical(hazards$events[1:4],
                   vapply(1:4, function(period) {
                     sum(data$period == period & data$event > 0)
                   }, integer(1)))
  expected <- stats::plogis(estimates[sprintf("coefficient.class_1.period%d", 1:4)] +
                              estimates[["coefficient.common.x"]] * mean(data$x))
  expect_equal(hazards$hazard[1:4], unname(expected), tolerance = 1e-10)
  survival <- as.data.frame(get_results(fit, "survival"))
  expect_equal(survival$survival[1:4], cumprod(1 - unname(expected)), tolerance = 1e-10)
  expect_true(all(survival$conf_low <= survival$survival &
                    survival$survival <= survival$conf_high, na.rm = TRUE))
  expect_true(all(c("hazards", "survival", "coefficients") %in%
                    names(get_results(fit, "all"))))
  expect_output(print(fit), "Discrete-time survival mixture: 2 classes, 4 periods")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
  # Every scale of the plot is used by a layer: building it warns of nothing.
  expect_no_warning(ggplot2::ggplot_build(plot(fit)))
})

test_that("one discrete-time class is the logistic regression of the person-period rows", {
  data <- discrete_rows(n = 300)
  fit <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 1,
                            family = "discrete_survival")
  rows <- rep(seq_len(nrow(data)), data$period)
  at <- sequence(data$period)
  long <- data.frame(event = as.numeric(at == data$period[rows] & data$event[rows] > 0),
                     period = factor(at), x = data$x[rows])
  reference <- stats::glm(event ~ 0 + period + x, stats::binomial(), long)
  expect_equal(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
               tolerance = 1e-8)
  expect_equal(unname(coef(fit)), unname(stats::coef(reference)), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(fit)))), unname(sqrt(diag(stats::vcov(reference)))),
               tolerance = 1e-4)
})

test_that("the discrete-time model validates the period and its identification", {
  data <- discrete_rows(n = 200)
  expect_error(mixture_regression(Surv(period + 0.5, event) ~ x, data, 2,
                                  family = "discrete_survival"), class = "latents_bad_data")
  expect_error(mixture_regression(Surv(period, event) ~ 1, data, 2,
                                  family = "discrete_survival"),
               class = "latents_not_identified")
  gap <- transform(data, period = ifelse(period >= 2, period + 1, period))
  expect_error(mixture_regression(Surv(period, event) ~ x, gap, 2,
                                  family = "discrete_survival"), class = "latents_bad_data")
  expect_error(mixture_regression(Surv(period, event) ~ x, data, 2,
                                  family = "discrete_survival", random = "x"),
               class = "latents_bad_argument")
})
