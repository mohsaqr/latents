# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Survival mixtures, mixture_regression(family = "exponential", "weibull",
# "lognormal", "loglogistic", "cox" or "discrete_survival"). References:
#
#   one class      survival::survreg() and flexsurv::flexsurvreg() (the four
#                  accelerated failure time families), survival::coxph() with
#                  Breslow ties (the Cox model), stats::glm() on person-period
#                  rows (discrete time)
#   two classes    Latent GOLD 6.1's survival scale types (Syntax Guide p.
#                  38-40) and the Mplus 9.1.1 Demo (SURVIVAL with a
#                  non-parametric and a one-interval parametric baseline;
#                  discrete-time survival mixture analysis); lca() on the
#                  period indicators as an independent route to the
#                  discrete-time likelihood
#   known classes  Mplus User's Guide example 7.30 (posted output)
#
# Data, inputs and outputs: the kit equivalence/survival-mixtures; the stored
# numbers are fixtures/survival-mixture-{latentgold,mplus}.json, written by
# fixtures/make-survival-mixture-*.R.

survival_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/survival-%s.csv", name)))
}
aft_families <- c("exponential", "weibull", "lognormal", "loglogistic")
fit_covers <- c("mixture_regression()", "logLik.latents_survival_mixture()")
estimate_covers <- c("mixture_regression()", "coef.latents_survival_mixture()")
error_covers <- c("mixture_regression()", "vcov.latents_survival_mixture()")

# The log likelihood of a step-function baseline counts each event's jump;
# Mplus and Latent GOLD report the hazard rate instead, the jump over the time
# since the previous distinct time: any observed time (Mplus) or the previous
# event time (Latent GOLD). The two differ from latents' by these constants
# of the data.
baseline_constant <- function(data, program) {
  events <- data$time[data$event == 1]
  knots <- sort(unique(if (identical(program, "mplus")) data$time else events))
  -sum(log(diff(c(0, knots))[match(events, knots)]))
}

two_class_fit <- function(data, family, ...) {
  mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                     membership = ~z, n_starts = 10, seed = 1, tol = 1e-11,
                     max_iter = 5000, ...)
}

test_that("one accelerated failure time class is survival::survreg", {
  skip_without_reference("survival")
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1,
                              family = family)
    reference <- survival::survreg(survival::Surv(time, event) ~ x + z, data = data,
                                   dist = family)
    shaped <- !identical(family, "exponential")
    key <- c("(Intercept)", "x", "z", if (shaped) "log scale")
    # Both maximize the same likelihood of the times (not of their logs).
    expect_reference(as.numeric(logLik(fit)), reference$loglik[[2L]], reference = "survival",
                     covers = fit_covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood, one %s class", family))
    expect_reference(unname(coef(fit)),
                     c(unname(stats::coef(reference)), if (shaped) log(reference$scale)),
                     reference = "survival", covers = estimate_covers, tolerance = 1e-6,
                     key = key,
                     quantity = sprintf("coefficients and log scale, one %s class", family))
    # Both invert the observed information on the same coordinates.
    expect_reference(unname(sqrt(diag(vcov(fit)))),
                     unname(sqrt(diag(stats::vcov(reference)))), reference = "survival",
                     covers = error_covers, tolerance = 1e-5, measure = "relative", key = key,
                     quantity = sprintf("standard errors, one %s class", family))
    interval <- confint(fit)
    expected <- stats::confint(reference)
    expect_reference(unlist(interval[1:3, c("conf_low", "conf_high")], use.names = FALSE),
                     as.vector(expected), reference = "survival",
                     covers = c("mixture_regression()", "confint.latents_survival_mixture()"),
                     tolerance = 1e-5,
                     quantity = sprintf("95%% Wald limits of the coefficients, one %s class",
                                        family))
  }))
})

test_that("survival curves and hazard ratios of one class are flexsurv's", {
  skip_without_reference("flexsurv")
  skip_without_reference("survival")
  distributions <- c(exponential = "exp", weibull = "weibull", lognormal = "lnorm",
                     loglogistic = "llogis")
  times <- c(0.5, 2, 5, 10, 20)
  covers <- c("mixture_regression()", "get_results.latents_survival_mixture()",
              "as.data.frame.latents_survival_mixture()")
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = family)
    reference <- flexsurv::flexsurvreg(survival::Surv(time, event) ~ x, data = data,
                                       dist = distributions[[family]])
    expect_reference(as.numeric(logLik(fit)), reference$loglik, reference = "flexsurv",
                     covers = fit_covers, tolerance = 1e-8, measure = "relative",
                     quantity = sprintf("log likelihood, one %s class (flexsurv)", family))
    curve <- summary(reference, newdata = data.frame(x = mean(data$x)), t = times,
                     type = "survival", ci = FALSE)[[1L]]
    ours <- as.data.frame(get_results(fit, "survival", times = times))
    # flexsurv's optimizer stops at its own tolerance: 1e-5 on a probability.
    expect_reference(ours$survival, curve$est, reference = "flexsurv", covers = covers,
                     tolerance = 1e-5, key = paste("t =", times),
                     quantity = sprintf("survival function at the mean of x, one %s class",
                                        family))
  }))
  # The proportional-hazards Weibull of flexsurv estimates the log hazard
  # ratio directly; latents derives it, and its error, from the accelerated
  # failure time estimates (-beta / sigma, delta method).
  data <- survival_data("aft-weibull")
  fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = "weibull")
  reference <- flexsurv::flexsurvreg(survival::Surv(time, event) ~ x + z, data = data,
                                     dist = "weibullPH")
  ratios <- as.data.frame(get_results(fit, "hazard_ratios"))
  expect_reference(ratios$log_hazard_ratio, unname(reference$res.t[c("x", "z"), "est"]),
                   reference = "flexsurv", covers = covers, tolerance = 1e-4, key = c("x", "z"),
                   quantity = "Weibull log hazard ratios, one class")
  expect_reference(ratios$std_error, unname(reference$res.t[c("x", "z"), "se"]),
                   reference = "flexsurv", covers = covers, tolerance = 1e-3,
                   measure = "relative", key = c("x", "z"),
                   quantity = "delta-method standard errors of the Weibull log hazard ratios")
})

test_that("one Cox class is survival::coxph with Breslow ties, baseline and survival included", {
  skip_without_reference("survival")
  covers <- c("mixture_regression()", "get_results.latents_survival_mixture()")
  invisible(lapply(c("aft-weibull", "aft-weibull-tied"), function(name) {
    data <- survival_data(name)
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = "cox")
    reference <- survival::coxph(survival::Surv(time, event) ~ x + z, data = data,
                                 ties = "breslow")
    expect_reference(unname(coef(fit)), unname(stats::coef(reference)), reference = "survival",
                     covers = estimate_covers, tolerance = 1e-7, key = c("x", "z"),
                     quantity = sprintf("Cox coefficients, one class, %s", name))
    # The block of the inverse full information (baseline jumps included) is
    # the inverse information of the partial likelihood.
    expect_reference(unname(sqrt(diag(vcov(fit)))),
                     unname(sqrt(diag(stats::vcov(reference)))), reference = "survival",
                     covers = error_covers, tolerance = 1e-5, measure = "relative",
                     key = c("x", "z"),
                     quantity = sprintf("Cox standard errors, one class, %s", name))
    # The likelihood of the step-function baseline at its Breslow maximum is
    # the partial likelihood plus sum(d log d) - D over the event times.
    tied <- table(data$time[data$event == 1])
    expect_reference(as.numeric(logLik(fit)) - (sum(tied * log(tied)) - sum(tied)),
                     reference$loglik[[2L]], reference = "survival", covers = fit_covers,
                     tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("partial log likelihood, one class, %s", name))
    hazard <- survival::basehaz(reference, centered = FALSE)
    baseline <- as.data.frame(get_results(fit, "baseline"))
    expect_reference(baseline$cumulative_hazard,
                     hazard$hazard[match(baseline$time, hazard$time)], reference = "survival",
                     covers = covers, tolerance = 1e-6, measure = "relative",
                     quantity = sprintf("Breslow cumulative baseline hazard, %s", name))
    # coxph's robust variance has no G / (G - 1) factor; latents' has.
    robust <- survival::coxph(survival::Surv(time, event) ~ x + z, data = data,
                              ties = "breslow", robust = TRUE)
    n <- nrow(data)
    expect_reference(unname(sqrt(diag(vcov(fit, type = "robust")) * (n - 1) / n)),
                     unname(sqrt(diag(stats::vcov(robust)))), reference = "survival",
                     covers = error_covers, tolerance = 1e-5, measure = "relative",
                     key = c("x", "z"),
                     quantity = sprintf("robust Cox standard errors, one class, %s", name))
    times <- unname(stats::quantile(data$time, c(0.1, 0.3, 0.5, 0.7)))
    at <- data.frame(x = mean(data$x), z = mean(data$z))
    curve <- summary(survival::survfit(reference, newdata = at, conf.type = "log-log"),
                     times = times)
    ours <- as.data.frame(get_results(fit, "survival", times = times))
    expect_reference(ours$survival, curve$surv, reference = "survival", covers = covers,
                     tolerance = 1e-7,
                     quantity = sprintf("Cox survival function at the predictors' means, %s", name))
    expect_reference(c(ours$conf_low, ours$conf_high), c(curve$lower, curve$upper),
                     reference = "survival", covers = covers, tolerance = 1e-4,
                     quantity = sprintf("log-log limits of the Cox survival function, %s", name))
  }))
})

latentgold <- reference_fixture("fixtures/survival-mixture-latentgold.json")
latentgold_run <- function(name) {
  at <- match(name, latentgold$runs$run)
  list(log_likelihood = latentgold$runs$log_likelihood[[at]],
       values = stats::setNames(latentgold$runs$parameters[[at]], latentgold$runs$order[[at]]),
       errors = stats::setNames(latentgold$runs$standard_errors[[at]],
                                latentgold$runs$order[[at]]))
}

# latents' estimates in the order and metric of a two-class Latent GOLD run
# with the `aft` option or an accelerated failure time family: coefficients
# of log time, then the shape (one over the scale; the log-normal variance,
# the scale squared). latents' class for Cluster 1 is the one with the
# nearer intercept; when that is class 2 the membership logits change sign.
latentgold_metric <- function(fit, run, family) {
  estimates <- coef(fit)
  errors <- sqrt(diag(vcov(fit)))
  intercepts <- estimates[c("class_1:(Intercept)", "class_2:(Intercept)")]
  first <- which.min(abs(intercepts - run$values[["intercept 1"]]))
  classes <- c(first, 3L - first)
  sign <- if (first == 1L) 1 else -1
  named <- function(pattern) sprintf(pattern, classes)
  values <- c(sign * estimates[c("membership:class_2:(Intercept)", "membership:class_2:z")],
              estimates[named("class_%d:(Intercept)")], estimates[named("class_%d:x")])
  spread <- c(errors[c("membership:class_2:(Intercept)", "membership:class_2:z")],
              errors[named("class_%d:(Intercept)")], errors[named("class_%d:x")])
  if (!identical(family, "exponential")) {
    log_scale <- estimates[named("class_%d:log_scale")]
    power <- if (identical(family, "lognormal")) 2 else -1
    values <- c(values, exp(power * log_scale))
    spread <- c(spread, abs(power) * exp(power * log_scale) * errors[named("class_%d:log_scale")])
  }
  list(values = unname(values), errors = unname(spread))
}

test_that("two-class accelerated failure time mixtures are Latent GOLD 6.1's", {
  runs <- c(exponential = "exponential2aft", weibull = "weibull2aft",
            lognormal = "lognormal2", loglogistic = "loglogistic2")
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- two_class_fit(data, family)
    run <- latentgold_run(runs[[family]])
    ours <- latentgold_metric(fit, run, family)
    expect_reference(as.numeric(logLik(fit)), run$log_likelihood, reference = latentgold,
                     covers = fit_covers, tolerance = 1e-6,
                     quantity = sprintf("log likelihood, two %s classes", family))
    expect_reference(ours$values, unname(run$values), reference = latentgold,
                     covers = estimate_covers, tolerance = 1e-4, key = names(run$values),
                     quantity = sprintf("estimates in Latent GOLD's metric, two %s classes",
                                        family))
    expect_reference(ours$errors, unname(run$errors), reference = latentgold,
                     covers = error_covers, tolerance = 1e-3, measure = "relative",
                     key = names(run$values),
                     quantity = sprintf("standard errors, two %s classes", family))
  }))
})

test_that("Weibull and exponential hazard ratios are Latent GOLD's log-linear hazard effects", {
  covers <- c("mixture_regression()", "get_results.latents_survival_mixture()")
  invisible(lapply(c("exponential", "weibull"), function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- two_class_fit(data, family)
    run <- latentgold_run(paste0(family, "2"))
    ratios <- as.data.frame(get_results(fit, "hazard_ratios"))
    # Latent GOLD's default metric is the log hazard: its x effect is
    # latents' log hazard ratio; the class with the nearer value is its class.
    first <- which.min(abs(ratios$log_hazard_ratio - run$values[["x 1"]]))
    order <- c(first, 3L - first)
    expect_reference(ratios$log_hazard_ratio[order], unname(run$values[c("x 1", "x 2")]),
                     reference = latentgold, covers = covers, tolerance = 1e-4,
                     key = c("x 1", "x 2"),
                     quantity = sprintf("log hazard ratios of x, two %s classes", family))
    expect_reference(ratios$std_error[order], unname(run$errors[c("x 1", "x 2")]),
                     reference = latentgold, covers = covers, tolerance = 1e-3,
                     measure = "relative", key = c("x 1", "x 2"),
                     quantity = sprintf("standard errors of the log hazard ratios, two %s classes",
                                        family))
  }))
})

test_that("one Cox class is Latent GOLD 6.1's, the log likelihood up to its constant of the data", {
  data <- survival_data("aft-weibull")
  one <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = "cox")
  run <- latentgold_run("cox1")
  expect_reference(as.numeric(logLik(one)) + baseline_constant(data, "latentgold"),
                   run$log_likelihood, reference = latentgold, covers = fit_covers,
                   tolerance = 1e-6,
                   quantity = "Cox log likelihood with the baseline as a hazard rate, one class")
  expect_reference(coef(one)[["class_1:x"]], run$values[["x"]], reference = latentgold,
                   covers = estimate_covers, tolerance = 1e-6,
                   quantity = "Cox coefficient of x, one class")
  expect_reference(sqrt(vcov(one)[1L, 1L]), run$errors[["x"]], reference = latentgold,
                   covers = error_covers, tolerance = 1e-4, measure = "relative",
                   quantity = "Cox standard error of x, one class")
  tied <- survival_data("aft-weibull-tied")
  fit <- mixture_regression(Surv(time, event) ~ x, tied, n_classes = 1, family = "cox")
  expect_known_difference(
    coef(fit)[["class_1:x"]], latentgold_run("cox1tied")$values[["x"]],
    reference = latentgold, covers = estimate_covers, tolerance = 1e-6,
    quantity = "Cox coefficient of x, one class, tied event times",
    reason = paste(
      "Tied event times: latents uses Breslow's likelihood, as survival::coxph(ties =",
      "\"breslow\") (0.10439) and Mplus (0.104) do; Latent GOLD's value, 0.10562, is that",
      "of another treatment of ties, neither Efron's (0.09669) nor the exact partial",
      "likelihood (0.11523)."),
    agrees_with = "Breslow's treatment of ties, as survival::coxph(ties = \"breslow\") and Mplus")
})

mplus <- reference_fixture("fixtures/survival-mixture-mplus.json")
mplus_fit <- function(run) mplus$fit[mplus$fit$run == run, , drop = FALSE]
mplus_value <- function(run, block, section, name, column = "estimate") {
  rows <- mplus$parameters
  at <- rows$run == run & rows$section == section & rows$name == name &
    (is.na(block) | (!is.na(rows$block) & rows$block == block))
  stopifnot("one Mplus row" = sum(at) == 1L)
  rows[[column]][at]
}

test_that("one Cox class is Mplus 9.1.1's, with untied and tied event times", {
  invisible(lapply(c(cox1 = "aft-weibull", cox1tied = "aft-weibull-tied"), function(name) {
    run <- if (identical(name, "aft-weibull")) "cox1" else "cox1tied"
    data <- survival_data(name)
    fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = "cox",
                              vcov_type = "robust")
    # Printed to three decimals: half a unit of the last digit.
    expect_reference(as.numeric(logLik(fit)) + baseline_constant(data, "mplus"),
                     mplus_fit(run)$log_likelihood, reference = mplus, covers = fit_covers,
                     tolerance = 0.0005,
                     quantity = sprintf("Cox log likelihood with Mplus's constant, %s", run))
    expect_reference(length(coef(fit)), as.integer(mplus_fit(run)$n_parameters),
                     reference = mplus, covers = fit_covers, tolerance = 0,
                     quantity = sprintf("free parameters (baseline not counted), %s", run))
    expect_reference(coef(fit)[["class_1:x"]], mplus_value(run, NA, "T ON", "X"),
                     reference = mplus, covers = estimate_covers, tolerance = 0.0005,
                     quantity = sprintf("Cox coefficient of x, %s", run))
    expect_reference(sqrt(vcov(fit)[1L, 1L]), mplus_value(run, NA, "T ON", "X", "se"),
                     reference = mplus, covers = error_covers, tolerance = 0.0005,
                     quantity = sprintf("robust (MLR) standard error of x, %s", run))
  }))
})

# latents' values for the rows of a two-class Mplus Cox mixture: Mplus's
# class for latents' class 1 is the one with the nearer slope; Mplus fixes
# the intercept of its class 1 and gives the logit of class 1.
cox_against_mplus <- function(fit, run, type) {
  estimates <- coef(fit)
  errors <- sqrt(diag(vcov(fit, type = type)))
  slope <- function(class, column = "estimate") {
    mplus_value(run, sprintf("Latent Class %d", class), "T ON", "X", column)
  }
  first <- which.min(abs(c(slope(1L), slope(2L)) - estimates[["class_1:x"]]))
  # Mplus's class 2 against its class 1, and its class 1 against its class 2.
  sign <- if (first == 1L) 1 else -1
  ours <- c(estimates[[sprintf("class_%d:x", first)]],
            estimates[[sprintf("class_%d:x", 3L - first)]],
            sign * estimates[["class_2:(Intercept)"]],
            -sign * estimates[["membership:class_2:(Intercept)"]],
            -sign * estimates[["membership:class_2:z"]])
  names <- c(sprintf("class_%d:x", first), sprintf("class_%d:x", 3L - first),
             "class_2:(Intercept)", "membership:class_2:(Intercept)", "membership:class_2:z")
  list(key = c("x, class 1", "x, class 2", "intercept, class 2", "logit of class 1",
               "logit of class 1 on z"),
       estimate = ours, se = unname(errors[names]),
       mplus_estimate = c(slope(1L), slope(2L),
                          mplus_value(run, "Latent Class 2", "Intercepts", "T"),
                          mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1"),
                          mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z")),
       mplus_se = c(slope(1L, "se"), slope(2L, "se"),
                    mplus_value(run, "Latent Class 2", "Intercepts", "T", "se"),
                    mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1", "se"),
                    mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z", "se")))
}

test_that("two-class Cox mixtures are Mplus 9.1.1's", {
  cases <- list(list(run = "cox2ml", data = "aft-weibull", type = "observed"),
                list(run = "cox2", data = "aft-weibull", type = "robust"),
                list(run = "cox2tied", data = "aft-weibull-tied", type = "observed"))
  invisible(lapply(cases, function(case) {
    data <- survival_data(case$data)
    fit <- two_class_fit(data, "cox")
    rows <- cox_against_mplus(fit, case$run, case$type)
    expect_reference(as.numeric(logLik(fit)) + baseline_constant(data, "mplus"),
                     mplus_fit(case$run)$log_likelihood, reference = mplus,
                     covers = fit_covers, tolerance = 0.0005,
                     quantity = sprintf("Cox mixture log likelihood with Mplus's constant, %s",
                                        case$run))
    expect_reference(length(coef(fit)), as.integer(mplus_fit(case$run)$n_parameters),
                     reference = mplus, covers = fit_covers, tolerance = 0,
                     quantity = sprintf("free parameters (baseline not counted), %s", case$run))
    expect_reference(as.data.frame(get_results(fit, "fit"))$bic -
                       2 * baseline_constant(data, "mplus"),
                     mplus_fit(case$run)$bic, reference = mplus,
                     covers = c("mixture_regression()", "get_results.latents_survival_mixture()"),
                     tolerance = 0.001,
                     quantity = sprintf("BIC with Mplus's constant, %s", case$run))
    expect_reference(rows$estimate, rows$mplus_estimate, reference = mplus,
                     covers = estimate_covers, tolerance = 0.0005, key = rows$key,
                     quantity = sprintf("estimates of the Cox mixture, %s", case$run))
    # The slopes and the membership slope agree to the printed digit. Mplus's
    # errors of the two intercepts (the class's log hazard and the class
    # logit) are smaller than latents' by 2 to 5 percent.
    agreeing <- c(1L, 2L, 5L)
    expect_reference(rows$se[agreeing], rows$mplus_se[agreeing], reference = mplus,
                     covers = error_covers, tolerance = 0.0005, key = rows$key[agreeing],
                     quantity = sprintf("standard errors of the slopes (%s), %s", case$type,
                                        case$run))
    expect_known_difference(
      rows$se[-agreeing], rows$mplus_se[-agreeing], reference = mplus, covers = error_covers,
      tolerance = 0.0005, key = rows$key[-agreeing],
      quantity = sprintf("standard errors of the intercepts (%s), %s", case$type, case$run),
      reason = paste(
        "Mplus treats the non-parametric baseline as auxiliary (BASEHAZARD = OFF) and does",
        "not document how its uncertainty enters the standard errors; its errors of the class",
        "intercept and the class logit are 2 to 5 percent below latents', which inverts the",
        "full observed information, baseline jumps included. latents' errors equal",
        "survival::coxph's and Latent GOLD's with one class and a numerical Hessian of the",
        "profile log likelihood written without latents' score",
        "(equivalence/survival-mixtures/profile-check.R); their coverage in the kit's",
        "simulation is in equivalence/survival-mixtures/README.md."))
  }))
})

test_that("an exponential mixture is Mplus's one-interval parametric baseline", {
  data <- survival_data("aft-exponential")
  fit <- two_class_fit(data, "exponential")
  estimates <- coef(fit)
  errors <- sqrt(diag(vcov(fit)))
  run <- "exponential2"
  expect_reference(as.numeric(logLik(fit)), mplus_fit(run)$log_likelihood, reference = mplus,
                   covers = fit_covers, tolerance = 0.0005,
                   quantity = "log likelihood, exponential mixture")
  # Mplus: log hazard = log(base hazard) + [t] of the class + slope x, its
  # class 1 the reference; latents: log time = intercept + slope x, so every
  # coefficient changes sign. Mplus's class 1 is latents' class with the
  # nearer slope. The parameter count has one more in Mplus, the hazard of
  # the interval beyond the last time, which no observation reaches.
  slope <- function(class, column = "estimate") {
    mplus_value(run, sprintf("Latent Class %d", class), "T ON", "X", column)
  }
  first <- which.min(abs(c(-estimates[["class_1:x"]], -estimates[["class_2:x"]]) - slope(1L)))
  classes <- c(first, 3L - first)
  intercept <- estimates[sprintf("class_%d:(Intercept)", classes)]
  sign <- if (first == 1L) -1 else 1
  key <- c("x, class 1", "x, class 2", "intercept, class 2", "base hazard",
           "logit of class 1", "logit of class 1 on z")
  expect_reference(
    c(-estimates[[sprintf("class_%d:x", classes[[1L]])]],
      -estimates[[sprintf("class_%d:x", classes[[2L]])]],
      intercept[[1L]] - intercept[[2L]], exp(-intercept[[1L]]),
      sign * estimates[["membership:class_2:(Intercept)"]],
      sign * estimates[["membership:class_2:z"]]),
    c(slope(1L), slope(2L), mplus_value(run, "Latent Class 2", "Intercepts", "T"),
      mplus_value(run, "Latent Class 1", "Base Hazard Parameters", "T#1"),
      mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1"),
      mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z")),
    reference = mplus, covers = estimate_covers, tolerance = 0.0005, key = key,
    quantity = "estimates of the exponential mixture in Mplus's log-hazard metric")
  expect_reference(
    unname(errors[c(sprintf("class_%d:x", classes), "membership:class_2:(Intercept)",
                    "membership:class_2:z")]),
    c(slope(1L, "se"), slope(2L, "se"),
      mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1", "se"),
      mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z", "se")),
    reference = mplus, covers = error_covers, tolerance = 0.0005, key = key[c(1L, 2L, 5L, 6L)],
    quantity = "standard errors of the exponential mixture (ML)")
})

test_that("a Cox regression with known classes is the User's Guide example 7.30", {
  path <- reference_data("data/survival-ex7.30.dat")
  data <- stats::setNames(utils::read.table(path), c("time", "u", "x", "censored", "class"))
  data <- transform(data, event = 1 - censored, second = as.numeric(class == 2))
  # The classes are known (u@15 and u@-15), so the model is one Cox
  # regression with the class as a predictor, and the class shares are the
  # sample's.
  fit <- mixture_regression(Surv(time, event) ~ x + second, data, n_classes = 1,
                            family = "cox", vcov_type = "robust")
  share <- mean(data$class == 1)
  membership <- nrow(data) * (share * log(share) + (1 - share) * log(1 - share))
  expected <- mplus$ex7.30
  expect_reference(as.numeric(logLik(fit)) + baseline_constant(data, "mplus") + membership,
                   expected$log_likelihood, reference = mplus, covers = fit_covers,
                   tolerance = 0.0005, quantity = "log likelihood, ex7.30")
  expect_reference(unname(coef(fit)), c(expected$x$estimate, expected$class_2_intercept$estimate),
                   reference = mplus, covers = estimate_covers, tolerance = 0.0005,
                   key = c("x", "class 2"), quantity = "Cox coefficients, ex7.30")
  expect_reference(unname(sqrt(diag(vcov(fit)))),
                   c(expected$x$se, expected$class_2_intercept$se), reference = mplus,
                   covers = error_covers, tolerance = 0.0005, key = c("x", "class 2"),
                   quantity = "robust (MLR) standard errors, ex7.30")
})

discrete_covers <- c("mixture_regression()", "get_results.latents_discrete_survival()")
discrete_fit <- function(data, formula, ...) {
  mixture_regression(formula, data, n_classes = 2, family = "discrete_survival",
                     membership = ~z, n_starts = 20, seed = 1, tol = 1e-12, max_iter = 20000,
                     ...)
}

test_that("a discrete-time survival mixture is Mplus 9.1.1's", {
  data <- survival_data("discrete")
  fit <- discrete_fit(data, Surv(period, event) ~ x, common = "x")
  run <- "discrete2"
  estimates <- coef(fit)
  errors <- stats::setNames(sqrt(diag(vcov(fit))), names(estimates))
  expect_reference(as.numeric(logLik(fit)), mplus_fit(run)$log_likelihood, reference = mplus,
                   covers = discrete_covers, tolerance = 0.0005,
                   quantity = "log likelihood, discrete-time survival mixture")
  expect_reference(length(estimates), as.integer(mplus_fit(run)$n_parameters),
                   reference = mplus, covers = discrete_covers, tolerance = 0,
                   quantity = "free parameters, discrete-time survival mixture")
  # A Mplus threshold is minus the hazard logit; Mplus's class 1 is latents'
  # class with the nearer first-period logit.
  threshold <- function(class, period, column = "estimate") {
    mplus_value(run, sprintf("Latent Class %d", class), "Thresholds",
                sprintf("U%d$1", period), column)
  }
  first <- which.min(abs(c(estimates[["coefficient.class_1.period1"]],
                           estimates[["coefficient.class_2.period1"]]) + threshold(1L, 1L)))
  classes <- c(first, 3L - first)
  names <- c(sprintf("coefficient.class_%d.period%d", rep(classes, each = 5L), rep(1:5, 2L)),
             "coefficient.common.x", "membership.class_2.(Intercept)", "membership.class_2.z")
  sign <- if (first == 1L) -1 else 1
  ours <- unname(estimates[names]) * c(rep(-1, 10L), 1, sign, sign)
  slope_row <- mplus$parameters$run == run & mplus$parameters$section == "U1 ON" &
    mplus$parameters$block == "Latent Class 1"
  theirs <- c(vapply(1:5, function(period) threshold(1L, period), numeric(1)),
              vapply(1:5, function(period) threshold(2L, period), numeric(1)),
              mplus$parameters$estimate[slope_row],
              mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1"),
              mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z"))
  their_errors <- c(vapply(1:5, function(period) threshold(1L, period, "se"), numeric(1)),
                    vapply(1:5, function(period) threshold(2L, period, "se"), numeric(1)),
                    mplus$parameters$se[slope_row],
                    mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1", "se"),
                    mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z", "se"))
  key <- c(sprintf("threshold, class %d, period %d", rep(1:2, each = 5L), rep(1:5, 2L)),
           "x", "logit of class 1", "logit of class 1 on z")
  expect_reference(ours, theirs, reference = mplus, covers = discrete_covers,
                   tolerance = 0.0005, key = key,
                   quantity = "thresholds, slope and class logits, discrete-time mixture")
  expect_reference(unname(errors[names]), their_errors, reference = mplus,
                   covers = discrete_covers, tolerance = 0.0005, key = key,
                   quantity = "standard errors (ML), discrete-time mixture")
})

test_that("the discrete-time likelihood is the latent class model of the period indicators", {
  # Without a predictor of the hazard the classes are told apart by z alone:
  # data with a strong effect of z (kit, make-data.R), where the maximum is
  # sharp enough for two engines to reach the same value.
  data <- survival_data("discrete-separated")
  fit <- mixture_regression(Surv(period, event) ~ 1, data, n_classes = 2,
                            family = "discrete_survival", membership = ~z, n_starts = 10,
                            seed = 1, tol = 1e-11, max_iter = 20000)
  # The same model by another engine: lca() of one binary indicator per
  # period, missing after the event or the censoring, with z on the classes.
  indicator <- function(at) {
    factor(ifelse(at > data$period, NA, as.integer(at == data$period & data$event == 1)),
           levels = c(0, 1))
  }
  wide <- data.frame(u1 = indicator(1L), u2 = indicator(2L), u3 = indicator(3L),
                     u4 = indicator(4L), u5 = indicator(5L), z = data$z)
  reference <- lca(wide, paste0("u", 1:5), n_classes = 2, profile_covariates = "z",
                   missing = "fiml", n_starts = 10, seed = 1, tol = 1e-11, max_iter = 20000)
  expect_reference(as.numeric(logLik(fit)), as.numeric(logLik(reference)),
                   reference = "latents lca()", authority = "internal",
                   covers = discrete_covers, tolerance = 1e-5,
                   quantity = "log likelihood, discrete-time mixture without predictors")
  hazards <- as.data.frame(get_results(fit, "hazards"))
  survival <- as.data.frame(get_results(fit, "survival"))
  by_class <- split(hazards$hazard, hazards$class)
  expect_reference(survival$survival, unlist(lapply(by_class, function(h) cumprod(1 - h)),
                                             use.names = FALSE),
                   reference = "independent: running product of one minus the hazards, base R",
                   covers = discrete_covers, tolerance = 1e-12,
                   quantity = "survival as the running product of one minus the hazards")
})
