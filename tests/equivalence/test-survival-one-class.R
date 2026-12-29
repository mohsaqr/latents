# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Survival models where latents has one class, or classes known without error,
# are models the survival package fits:
#
#   survival::survreg()   accelerated failure time fits of one class, under
#                         three codings of the predictor; the event part of a
#                         joint model; the two-stage step-three estimates of
#                         classes separated without error
#   survival::coxph()     Cox fits of one class (Breslow ties), their model-based
#                         and robust errors
#   survival::survfit()   the product-limit estimate of the censoring times
#   nlme::lme()           the longitudinal part of a one-class joint model
#
# These comparisons stood in tests/testthat/ (test-m6-review-survival.R,
# test-joint-survival.R, test-simulate-regressions.R, test-three-step-two-stage.R)
# with the tolerances they have here. A tolerance looser than 1e-8 is the one
# the comparison had: survreg(), coxph() and lme() stop at their own criteria,
# and their errors come from their own information matrices.

survival_fit_covers <- "mixture_regression()"

survival_review_rows <- function(seed = 1, n = 60) {
  withr::with_seed(seed, {
    data.frame(t = stats::rexp(n), e = stats::rbinom(n, 1L, 0.8), x = stats::rnorm(n))
  })
}

test_that("an AFT fit of one class is survival::survreg()'s under three codings of the predictor", {
  skip_without_reference("survival")
  data <- survival_review_rows()
  codings <- list(shifted = transform(data, x = x + 2000),
                  small = transform(data, x = x * 1e-8),
                  large = transform(data, x = x * 1e6))
  families <- c("exponential", "weibull", "lognormal", "loglogistic")
  cases <- expand.grid(coding = names(codings), family = families, stringsAsFactors = FALSE)
  compared <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
    recoded <- codings[[cases$coding[[i]]]]
    fit <- mixture_regression(Surv(t, e) ~ x, recoded, n_classes = 1, family = cases$family[[i]])
    reference <- survival::survreg(survival::Surv(t, e) ~ x, recoded, dist = cases$family[[i]])
    data.frame(case = paste(cases$family[[i]], cases$coding[[i]]), term = c("(Intercept)", "x"),
               log_likelihood = as.numeric(logLik(fit)),
               reference_log_likelihood = as.numeric(logLik(reference)),
               estimate = unname(coef(fit)[1:2]), reference_estimate = unname(coef(reference)),
               error = unname(sqrt(diag(vcov(fit)))[1:2]),
               reference_error = unname(sqrt(diag(stats::vcov(reference)))[1:2]))
  }))
  first <- compared$term == "(Intercept)"
  key <- paste(compared$case, compared$term, sep = ": ")
  expect_reference(stats::setNames(compared$log_likelihood[first], compared$case[first]),
                   stats::setNames(compared$reference_log_likelihood[first], compared$case[first]),
                   reference = "survival", covers = survival_fit_covers, tolerance = 1e-9,
                   measure = "relative", quantity = "log likelihood, one-class AFT fit")
  expect_reference(stats::setNames(compared$estimate, key),
                   stats::setNames(compared$reference_estimate, key),
                   reference = "survival", covers = c(survival_fit_covers, "coef.latents_survival_mixture()"),
                   tolerance = 1e-5, measure = "relative",
                   quantity = "intercept and coefficient, one-class AFT fit")
  expect_reference(stats::setNames(compared$error, key), stats::setNames(compared$reference_error, key),
                   reference = "survival", covers = c(survival_fit_covers, "vcov.latents_survival_mixture()"),
                   tolerance = 1e-4, measure = "relative",
                   quantity = "standard errors of the intercept and coefficient, one-class AFT fit")
})

test_that("a Cox fit of one class is survival::coxph()'s wherever the predictor's origin is", {
  skip_without_reference("survival")
  data <- survival_review_rows()
  shifts <- c(0, 4000, 5000)
  compared <- do.call(rbind, lapply(shifts, function(shift) {
    recoded <- transform(data, x = x + shift)
    fit <- mixture_regression(Surv(t, e) ~ x, recoded, n_classes = 1, family = "cox")
    reference <- survival::coxph(survival::Surv(t, e) ~ x, recoded, ties = "breslow")
    data.frame(estimate = unname(coef(fit)), reference_estimate = unname(coef(reference)),
               error = unname(sqrt(diag(vcov(fit)))),
               reference_error = unname(sqrt(diag(stats::vcov(reference)))))
  }))
  key <- sprintf("x + %d", shifts)
  expect_reference(stats::setNames(compared$estimate, key),
                   stats::setNames(compared$reference_estimate, key), reference = "survival",
                   covers = c(survival_fit_covers, "coef.latents_survival_mixture()"),
                   tolerance = 1e-6, measure = "relative",
                   quantity = "log hazard ratio, one-class Cox fit")
  expect_reference(stats::setNames(compared$error, key), stats::setNames(compared$reference_error, key),
                   reference = "survival", covers = c(survival_fit_covers, "vcov.latents_survival_mixture()"),
                   tolerance = 1e-5, measure = "relative",
                   quantity = "standard error of the log hazard ratio, one-class Cox fit")
})

test_that("the robust error of a one-class Cox fit is survival::coxph()'s", {
  skip_without_reference("survival")
  data <- withr::with_seed(2, data.frame(t = stats::rexp(400), e = 1, x = stats::rnorm(400)))
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox")
  reference <- survival::coxph(survival::Surv(t, e) ~ x, data, ties = "breslow", robust = TRUE)
  # coxph's robust variance has no n / (n - 1) factor; latents' has.
  expect_reference(unname(sqrt(diag(vcov(fit, type = "robust")) * 399 / 400)),
                   unname(sqrt(diag(stats::vcov(reference)))), reference = "survival",
                   covers = c(survival_fit_covers, "vcov.latents_survival_mixture()"),
                   tolerance = 1e-5, measure = "relative",
                   quantity = "robust standard error without the n / (n - 1) factor, one-class Cox fit, 400 events",
                   note = "latents' robust variance carries n / (n - 1); it is taken out before the comparison.")
})

test_that("the errors of a one-class Cox fit with 500 event times are survival::coxph()'s", {
  skip_without_reference("survival")
  data <- withr::with_seed(31, {
    class <- stats::rbinom(500, 1L, 0.5)
    z <- stats::rnorm(500) + class
    x <- stats::rnorm(500)
    time <- stats::rweibull(500, 2, exp(1 + 1.5 * class - 0.4 * x))
    data.frame(t = time, e = 1, x = x, z = z)
  })
  one <- mixture_regression(Surv(t, e) ~ x + z, data, n_classes = 1, family = "cox")
  reference <- survival::coxph(survival::Surv(t, e) ~ x + z, data, ties = "breslow")
  expect_reference(stats::setNames(unname(sqrt(diag(vcov(one)))), c("x", "z")),
                   stats::setNames(unname(sqrt(diag(stats::vcov(reference)))), c("x", "z")),
                   reference = "survival", covers = c(survival_fit_covers, "vcov.latents_survival_mixture()"),
                   tolerance = 1e-5, measure = "relative",
                   quantity = "standard errors, one-class Cox fit, 500 event times")
})

# ---- A joint model of one class ------------------------------------------------

survival_joint_rows <- function(seed = 3, n = 120, slope_sd = 0.3, intercept_sd = 1) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n, sd = intercept_sd)
    slope <- stats::rnorm(n, sd = slope_sd)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 12)[class] + intercept + (c(-0.2, -1.2)[class] + slope) * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long[order(long$id, long$visit), , drop = FALSE]
  })
}

test_that("a joint model of one class is nlme::lme()'s mixed model and survival::survreg()'s regression", {
  skip_without_reference(c("survival", "nlme"))
  data <- survival_joint_rows()
  fit <- suppressMessages(mixture_regression(
    list(score = y ~ visit, event = Surv(years, died) ~ x), data = data, n_classes = 1,
    family = "weibull", id = "id", class_level = "group", random = ~ 1 + visit,
    n_starts = 2, seed = 1))
  persons <- data[!duplicated(data$id), ]
  survreg <- survival::survreg(survival::Surv(years, died) ~ x, persons, dist = "weibull")
  mixed <- nlme::lme(y ~ visit, random = ~ 1 + visit | id, data = data, method = "ML")
  expect_reference(as.numeric(logLik(fit)),
                   as.numeric(logLik(survreg)) + as.numeric(logLik(mixed)), reference = "nlme",
                   covers = survival_fit_covers, tolerance = 1e-6, measure = "relative",
                   quantity = "log likelihood, one-class joint model",
                   note = "With one class the two parts share nothing: the reference is the sum of nlme::lme()'s and survival::survreg()'s log likelihoods.")
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  event <- subset(coefficients, outcome == "event")
  expect_reference(event$estimate, coef(survreg), reference = "survival",
                   covers = survival_fit_covers, tolerance = 1e-5, measure = "relative",
                   quantity = "coefficients of the event part, one-class joint model")
  expect_reference(event$std_error, sqrt(diag(vcov(survreg)))[1:2], reference = "survival",
                   covers = survival_fit_covers, tolerance = 1e-4, measure = "relative",
                   quantity = "standard errors of the event part, one-class joint model")
  expect_reference(subset(coefficients, outcome == "score")$estimate, nlme::fixef(mixed),
                   reference = "nlme", covers = survival_fit_covers, tolerance = 1e-5,
                   measure = "relative",
                   quantity = "fixed effects of the longitudinal part, one-class joint model")
  expect_reference(as.data.frame(get_results(fit, "residual"))$estimate, mixed$sigma,
                   reference = "nlme", covers = survival_fit_covers, tolerance = 1e-4,
                   measure = "relative",
                   quantity = "residual standard deviation of the longitudinal part, one-class joint model")
  expect_identical(nrow(as.data.frame(get_results(fit, "membership"))), 0L)
})

# ---- The censoring distribution that simulate() draws from -------------------------

test_that("the censoring distribution is survival::survfit()'s product-limit estimate", {
  skip_without_reference("survival")
  data <- withr::with_seed(11L, {
    n <- 500L
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.9 + 0.9 * z))
    log_time <- c(0.5, 2.5)[class] + c(0.5, -0.4)[class] * x +
      c(0.5, 0.4)[class] * log(stats::rexp(n))
    censor <- stats::rexp(n, 1 / 15)
    data.frame(time = pmin(exp(log_time), censor),
               event = as.numeric(exp(log_time) <= censor), x = x, z = z)
  })
  ours <- latents:::.survmix_censoring(data$time, data$event)
  theirs <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = data)
  covers <- "simulate.latents_survival_mixture()"
  note <- "Package side: the internal product-limit estimate (.survmix_censoring) from which simulate() draws censoring times; reference: survival::survfit() with the event indicator reversed."
  expect_reference(ours$time, theirs$time, reference = "survival", covers = covers, tolerance = 0,
                   quantity = "distinct times of the censoring distribution", note = note)
  # The largest time is an event here: survfit leaves its mass unplaced and
  # the draw places it at that time, so the last step is left out.
  expect_reference(utils::head(ours$cumulative, -1L), utils::head(1 - theirs$surv, -1L),
                   reference = "survival", covers = covers, tolerance = 1e-12, measure = "relative",
                   quantity = "cumulative probability of censoring before the last time", note = note)
})

# ---- Step three, two-stage, with classes known without error ---------------------

two_stage_persons <- function(seed = 41, n = 300) {
  withr::with_seed(seed, {
    truth <- 1L + stats::rbinom(n, 1L, 0.55)
    time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
    censoring <- stats::runif(n, 2, 12)
    data.frame(id = seq_len(n), years = pmin(time, censoring),
               died = as.numeric(time <= censoring), truth = truth)
  })
}

# The step-three table of the two-stage method when each person's class is
# known: the posteriors are zeros and ones.
two_stage_known <- function(persons, family = "weibull", variance = "varying") {
  pieces <- list(posteriors = cbind(persons$truth == 1, persons$truth == 2) * 1,
                 modal = persons$truth, n_classes = 2L, group_index = seq_along(persons$truth))
  as.data.frame(latents:::.step3_survival(pieces, persons$years, persons$died, family,
                                          "two_stage", "individuals", 0.95, "none", "BH",
                                          "observed", variance))
}
two_stage_note <- "Package side: the internal step-three survival routine (.step3_survival) of three_step(method = \"two_stage\"), given posteriors of zero and one."

test_that("with classes known the two-stage estimate is survival::survreg() in each class", {
  skip_without_reference("survival")
  persons <- two_stage_persons()
  families <- c("weibull", "exponential", "lognormal", "loglogistic")
  compared <- do.call(rbind, lapply(families, function(family) {
    references <- lapply(1:2, function(class) {
      survival::survreg(survival::Surv(years, died) ~ 1, persons[persons$truth == class, ],
                        dist = family)
    })
    table <- two_stage_known(persons, family)
    location <- subset(table, parameter == "location")
    scale <- subset(table, parameter == "scale")
    data.frame(case = sprintf("%s, class %d", family, 1:2), family = family,
               location = location$estimate,
               reference_location = unname(vapply(references, stats::coef, numeric(1))),
               error = location$standard_error,
               reference_error = unname(vapply(references, function(fit) sqrt(stats::vcov(fit)[1L, 1L]),
                                               numeric(1))),
               scale = if (identical(family, "exponential")) NA_real_ else scale$estimate,
               reference_scale = if (identical(family, "exponential")) NA_real_ else
                 vapply(references, `[[`, numeric(1), "scale"))
  }))
  expect_reference(stats::setNames(compared$location, compared$case),
                   stats::setNames(compared$reference_location, compared$case),
                   reference = "survival", covers = "three_step()", tolerance = 1e-5,
                   measure = "relative", quantity = "two-stage location, classes known",
                   note = two_stage_note)
  with_scale <- compared$family != "exponential"
  expect_reference(stats::setNames(compared$scale[with_scale], compared$case[with_scale]),
                   stats::setNames(compared$reference_scale[with_scale], compared$case[with_scale]),
                   reference = "survival", covers = "three_step()", tolerance = 1e-5,
                   measure = "relative", quantity = "two-stage scale, classes known",
                   note = two_stage_note)
  expect_reference(stats::setNames(compared$error, compared$case),
                   stats::setNames(compared$reference_error, compared$case),
                   reference = "survival", covers = "three_step()", tolerance = 1e-4,
                   measure = "relative",
                   quantity = "two-stage standard error of the location, classes known",
                   note = two_stage_note)
})

test_that("a shared Weibull scale is survival::survreg()'s proportional hazards model of the known classes", {
  skip_without_reference("survival")
  persons <- two_stage_persons()
  reference <- survival::survreg(survival::Surv(years, died) ~ factor(truth), persons,
                                 dist = "weibull")
  table <- two_stage_known(persons, variance = "equal")
  location <- subset(table, parameter == "location")$estimate
  scale <- subset(table, parameter == "scale")$estimate
  classes <- c("class 1", "class 2")
  expect_reference(stats::setNames(location, classes),
                   stats::setNames(c(stats::coef(reference)[[1L]], sum(stats::coef(reference))), classes),
                   reference = "survival", covers = "three_step()", tolerance = 1e-5,
                   measure = "relative", quantity = "two-stage location, shared scale, classes known",
                   note = two_stage_note)
  expect_reference(stats::setNames(scale, classes), stats::setNames(rep(reference$scale, 2L), classes),
                   reference = "survival", covers = "three_step()", tolerance = 1e-5,
                   measure = "relative", quantity = "two-stage scale, shared, classes known",
                   note = two_stage_note)
  log_hazard_ratio <- -(location[[2L]] - location[[1L]]) / scale[[1L]]
  expect_reference(log_hazard_ratio, -stats::coef(reference)[[2L]] / reference$scale,
                   reference = "survival", covers = "three_step()", tolerance = 1e-5,
                   measure = "relative",
                   quantity = "log hazard ratio of class 2 against class 1, shared scale, classes known",
                   note = two_stage_note)
  # coxph's partial likelihood estimate of the same ratio is a different
  # estimator: close, not equal, so it is no declared comparison.
  cox <- survival::coxph(survival::Surv(years, died) ~ factor(truth), persons)
  expect_lt(abs(log_hazard_ratio - stats::coef(cox)[[1L]]), 2 * sqrt(stats::vcov(cox)[1L, 1L]))
})
