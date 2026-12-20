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

# summary() and its tables, predict(), and the discrete-time fit's own
# as.data.frame() and vcov(): the numbers read through each method.

summary_covers <- c("mixture_regression()", "summary.latents_survival_mixture()")
summary_frame_covers <- c(summary_covers, "as.data.frame.summary_latents_survival_mixture()")
summary_table_covers <- c(summary_covers, "get_results.summary_latents_survival_mixture()")
predict_covers <- c("mixture_regression()", "predict.latents_survival_mixture()")

test_that("the summary of one accelerated failure time class is summary(survreg)'s", {
  skip_without_reference("survival")
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = family)
    reference <- survival::survreg(survival::Surv(time, event) ~ x + z, data = data,
                                   dist = family)
    expected <- summary(reference)$table
    key <- c("(Intercept)", "x", "z")
    described <- summary(fit)
    ours <- as.data.frame(described)
    ours <- ours[match(key, ours$term), ]
    # The tolerances of the coefficients and errors of the fit (above).
    expect_reference(ours$estimate, unname(expected[key, "Value"]), reference = "survival",
                     covers = summary_frame_covers, tolerance = 1e-6, key = key,
                     quantity = sprintf("summary: coefficients, one %s class", family))
    expect_reference(ours$std_error, unname(expected[key, "Std. Error"]),
                     reference = "survival", covers = summary_frame_covers, tolerance = 1e-5,
                     measure = "relative", key = key,
                     quantity = sprintf("summary: standard errors, one %s class", family))
    expect_reference(ours$statistic, unname(expected[key, "z"]), reference = "survival",
                     covers = summary_frame_covers, tolerance = 1e-5, measure = "relative",
                     key = key, quantity = sprintf("summary: z statistics, one %s class", family))
    expect_reference(ours$p_value, unname(expected[key, "p"]), reference = "survival",
                     covers = summary_frame_covers, tolerance = 1e-6, key = key,
                     quantity = sprintf("summary: two-sided p-values, one %s class", family))
    # A level other than the default one.
    limits <- as.data.frame(summary(fit, level = 0.9))
    limits <- limits[match(key, limits$term), ]
    expect_reference(c(limits$conf_low, limits$conf_high),
                     as.vector(stats::confint(reference, level = 0.9)[key, ]),
                     reference = "survival", covers = summary_frame_covers, tolerance = 1e-5,
                     quantity = sprintf("summary(level = 0.9): Wald limits, one %s class", family))
    # survreg's robust errors are the sandwich without latents' n / (n - 1).
    robust <- survival::survreg(survival::Surv(time, event) ~ x + z, data = data,
                                dist = family, robust = TRUE)
    sandwich <- as.data.frame(summary(fit, vcov_type = "robust"))
    sandwich <- sandwich[match(key, sandwich$term), ]
    n <- nrow(data)
    expect_reference(sandwich$std_error * sqrt((n - 1) / n),
                     unname(sqrt(diag(stats::vcov(robust)))[key]), reference = "survival",
                     covers = summary_frame_covers, tolerance = 1e-5, measure = "relative",
                     key = key,
                     quantity = sprintf("summary(vcov_type = \"robust\"): standard errors, one %s class",
                                        family))
    statistics <- as.data.frame(get_results(described, "fit"))
    degrees <- attr(stats::logLik(reference), "df")
    expect_reference(
      c(statistics$log_likelihood, statistics$n_parameters, statistics$aic, statistics$bic,
        statistics$n_events),
      c(reference$loglik[[2L]], degrees, stats::AIC(reference),
        -2 * reference$loglik[[2L]] + log(n) * degrees, sum(data$event)),
      reference = "survival", covers = summary_table_covers, tolerance = 1e-8,
      measure = "relative",
      key = c("log likelihood", "parameters", "AIC", "BIC", "events"),
      quantity = sprintf("summary: fit statistics, one %s class", family))
    if (!identical(family, "exponential")) {
      scale <- as.data.frame(get_results(described, "scales"))
      scale <- scale[scale$parameter == "scale", ]
      log_scale <- expected["Log(scale)", ]
      expect_reference(
        c(scale$estimate, scale$conf_low, scale$conf_high),
        unname(exp(log_scale[["Value"]] +
                     c(0, -1, 1) * stats::qnorm(0.975) * log_scale[["Std. Error"]])),
        reference = "survival", covers = summary_table_covers, tolerance = 1e-5,
        key = c("scale", "lower limit", "upper limit"),
        quantity = sprintf("summary: scale of log time and its limits, one %s class", family))
    }
  }))
})

latentgold_summary <- reference_fixture("fixtures/survival-mixture-latentgold-summary.json")
latentgold_runs <- c(exponential = "exponential2aft", weibull = "weibull2aft",
                     lognormal = "lognormal2", loglogistic = "loglogistic2")
latentgold_extra <- function(name) {
  at <- match(name, latentgold_summary$runs$run)
  values <- lapply(latentgold_summary$runs, function(column) column[[at]])
  # The modal table by row: latent class in rows, assigned class in columns.
  values$modal <- matrix(values$modal, 2L, 2L, byrow = TRUE)
  values
}
# latents' classes in the order of Latent GOLD's clusters: its Cluster 1 is
# the class with the nearer intercept (as latentgold_metric() above).
latentgold_classes <- function(fit, run) {
  intercepts <- coef(fit)[c("class_1:(Intercept)", "class_2:(Intercept)")]
  first <- which.min(abs(intercepts - run$values[["intercept 1"]]))
  c(first, 3L - first)
}

test_that("the summary's tables of two accelerated failure time classes are Latent GOLD 6.1's", {
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- two_class_fit(data, family)
    run <- latentgold_run(latentgold_runs[[family]])
    extra <- latentgold_extra(latentgold_runs[[family]])
    classes <- latentgold_classes(fit, run)
    sign <- if (classes[[1L]] == 1L) 1 else -1
    described <- summary(fit)
    table <- as.data.frame(described)
    at <- match(paste(rep(sprintf("class_%d", classes), 2L),
                      rep(c("(Intercept)", "x"), each = 2L)),
                paste(table$class, table$term))
    key <- c("intercept 1", "intercept 2", "x 1", "x 2")
    expect_reference(table$estimate[at], unname(run$values[key]), reference = latentgold,
                     covers = summary_frame_covers, tolerance = 1e-4, key = key,
                     quantity = sprintf("summary: coefficients of log time, two %s classes",
                                        family))
    expect_reference(table$std_error[at], unname(run$errors[key]), reference = latentgold,
                     covers = summary_frame_covers, tolerance = 1e-3, measure = "relative",
                     key = key,
                     quantity = sprintf("summary: standard errors, two %s classes", family))
    # Latent GOLD lists z-values to four decimals (half a unit: 5e-5); the
    # estimates of the two programs agree to seven digits, so a z of 100
    # agrees to 1e-4 of its size: scaled by the larger of one and the z.
    z <- stats::setNames(extra$z_values, extra$order)
    expect_reference(table$statistic[at], unname(z[key]), reference = latentgold_summary,
                     covers = summary_frame_covers, tolerance = 1e-4, measure = "scaled",
                     key = key,
                     quantity = sprintf("summary: z statistics, two %s classes", family))
    membership <- as.data.frame(get_results(described, "membership"))
    membership <- membership[match(c("(Intercept)", "z"), membership$term), ]
    logits <- c("membership intercept", "membership z")
    expect_reference(sign * membership$estimate, unname(run$values[logits]),
                     reference = latentgold, covers = summary_table_covers, tolerance = 1e-4,
                     key = logits,
                     quantity = sprintf("summary: membership logits, two %s classes", family))
    expect_reference(membership$std_error, unname(run$errors[logits]), reference = latentgold,
                     covers = summary_table_covers, tolerance = 1e-3, measure = "relative",
                     key = logits,
                     quantity = sprintf("summary: errors of the membership logits, two %s classes",
                                        family))
    expect_reference(sign * membership$statistic, unname(z[logits]),
                     reference = latentgold_summary, covers = summary_table_covers,
                     tolerance = 1e-4, measure = "scaled", key = logits,
                     quantity = sprintf("summary: z of the membership logits, two %s classes",
                                        family))
    # Listed to two significant digits: half a unit of the second is at most
    # five percent. A p-value below the smallest double is listed and is zero here.
    p <- stats::setNames(extra$p_values, extra$order)
    expect_reference(membership$p_value, unname(p[logits]), reference = latentgold_summary,
                     covers = summary_table_covers, tolerance = 0.05, measure = "relative",
                     key = logits,
                     quantity = sprintf("summary: p-values of the membership logits, two %s classes",
                                        family))
    statistics <- as.data.frame(get_results(described, "fit"))
    # BIC, AIC and SABIC as listed (four decimals); ICL-BIC from the write file.
    expect_reference(c(statistics$n_parameters, statistics$aic, statistics$bic,
                       statistics$sabic),
                     c(extra$n_parameters, extra$aic, extra$bic, extra$sabic),
                     reference = latentgold_summary, covers = summary_table_covers,
                     tolerance = 1e-4, key = c("parameters", "AIC", "BIC", "SABIC"),
                     quantity = sprintf("summary: information criteria, two %s classes", family))
    expect_reference(statistics$icl, extra$icl_bic, reference = latentgold_summary,
                     covers = summary_table_covers, tolerance = 1e-4,
                     quantity = sprintf("summary: ICL (Latent GOLD's ICL-BIC), two %s classes",
                                        family))
    shares <- as.data.frame(get_results(described, "classes"))[classes, ]
    assigned <- colSums(extra$modal)
    expect_reference(c(shares$share, shares$count, shares$n_assigned, shares$mean_posterior),
                     c(extra$sizes, rowSums(extra$modal), assigned, diag(extra$modal) / assigned),
                     reference = latentgold_summary, covers = summary_table_covers,
                     tolerance = 1e-4,
                     key = paste(rep(c("share", "expected count", "rows assigned",
                                       "average posterior of the assigned"), each = 2L),
                                 rep(c("Cluster 1", "Cluster 2"), 4L)),
                     quantity = sprintf("summary: class table, two %s classes", family))
    if (!identical(family, "exponential")) {
      scales <- as.data.frame(get_results(described, "scales"))
      scales <- scales[scales$parameter == "scale", ]
      scales <- scales[match(sprintf("class_%d", classes), scales$class), ]
      # Latent GOLD's shape is one over the scale; its log-normal variance the square.
      ours <- if (identical(family, "lognormal")) scales$estimate^2 else 1 / scales$estimate
      expect_reference(ours, unname(run$values[c("shape 1", "shape 2")]),
                       reference = latentgold, covers = summary_table_covers, tolerance = 1e-4,
                       key = c("shape 1", "shape 2"),
                       quantity = sprintf("summary: scales in Latent GOLD's metric, two %s classes",
                                          family))
    }
  }))
})

test_that("predicted survival of one class at new rows is survreg's and survfit(coxph)'s", {
  skip_without_reference("survival")
  new <- data.frame(x = c(-1, 0, 0.5, 2), z = c(1, -0.5, 0, 0.3))
  times <- c(0.5, 2, 5, 10)
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = family)
    reference <- survival::survreg(survival::Surv(time, event) ~ x + z, data = data,
                                   dist = family)
    linear <- unname(stats::predict(reference, newdata = new, type = "lp"))
    ours <- predict(fit, newdata = new, type = "survival", times = times)
    expect_reference(ours$survival,
                     1 - survival::psurvreg(rep(times, each = nrow(new)),
                                            mean = rep(linear, length(times)),
                                            scale = reference$scale, distribution = family),
                     reference = "survival", covers = predict_covers, tolerance = 1e-6,
                     key = sprintf("row %d, t = %s", ours$row, ours$time),
                     quantity = sprintf("predict(type = \"survival\") at new rows, one %s class",
                                        family))
    fitted <- predict(fit, type = "survival", times = 2)
    expect_reference(fitted$survival,
                     1 - survival::psurvreg(2, mean = unname(reference$linear.predictors),
                                            scale = reference$scale, distribution = family),
                     reference = "survival", covers = predict_covers, tolerance = 1e-6,
                     quantity = sprintf("predict(type = \"survival\") of the fitted rows at t = 2, one %s class",
                                        family))
  }))
  invisible(lapply(c("aft-weibull", "aft-weibull-tied"), function(name) {
    data <- survival_data(name)
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = "cox")
    reference <- survival::coxph(survival::Surv(time, event) ~ x + z, data = data,
                                 ties = "breslow")
    at <- unname(stats::quantile(data$time, c(0.1, 0.3, 0.5, 0.7)))
    curve <- summary(survival::survfit(reference, newdata = new), times = at)
    ours <- predict(fit, newdata = new, type = "survival", times = at)
    # survfit's matrix has a row per time and a column per new row.
    expect_reference(ours$survival, as.vector(t(curve$surv)), reference = "survival",
                     covers = predict_covers, tolerance = 1e-7,
                     key = sprintf("row %d, time %d", ours$row,
                                   rep(seq_along(at), each = nrow(new))),
                     quantity = sprintf("predict(type = \"survival\") at new rows, Cox, %s", name))
  }))
})

# Latent GOLD's estimates of a two-class run as the parameters of its model:
# coefficients of log time, the scale of log time and the membership logits.
latentgold_model <- function(run, family) {
  scale <- if (identical(family, "exponential")) c(1, 1) else {
    shape <- unname(run$values[c("shape 1", "shape 2")])
    if (identical(family, "lognormal")) sqrt(shape) else 1 / shape
  }
  list(intercept = unname(run$values[c("intercept 1", "intercept 2")]),
       slope = unname(run$values[c("x 1", "x 2")]), scale = scale,
       logit = unname(run$values[c("membership intercept", "membership z")]))
}

test_that("predictions of two accelerated failure time classes are Latent GOLD 6.1's", {
  skip_without_reference("survival")
  new <- data.frame(x = c(-1, 0, 0.5, 2), z = c(1, -0.5, 0, 0.3))
  times <- c(0.5, 2, 5, 10)
  invisible(lapply(aft_families, function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- two_class_fit(data, family)
    run <- latentgold_run(latentgold_runs[[family]])
    extra <- latentgold_extra(latentgold_runs[[family]])
    classes <- latentgold_classes(fit, run)
    # The classification table of Latent GOLD: the posteriors of each latent
    # class summed over the rows assigned to each class. It is a sum over 800
    # rows of posteriors that agree as the estimates do.
    cross <- function(posterior, assigned) {
      vapply(classes, function(to) {
        vapply(classes, function(latent) {
          sum(posterior[[sprintf("probability_class_%d", latent)]][assigned == to])
        }, numeric(1))
      }, numeric(2))
    }
    key <- c("latent 1, assigned 1", "latent 2, assigned 1", "latent 1, assigned 2",
             "latent 2, assigned 2")
    posterior <- predict(fit, type = "posterior")
    modal <- predict(fit, type = "class")
    expect_reference(as.vector(cross(posterior, modal$class)), as.vector(extra$modal),
                     reference = latentgold_summary, covers = predict_covers, tolerance = 1e-3,
                     key = key,
                     quantity = sprintf("predict(): modal classification table of the fitted rows, two %s classes",
                                        family))
    expect_reference(1 - mean(modal$posterior), extra$classification_error,
                     reference = latentgold_summary, covers = predict_covers, tolerance = 1e-6,
                     quantity = sprintf("predict(type = \"class\"): classification error, two %s classes",
                                        family))
    # The same rows given as new data are classified from the estimates alone.
    scored <- predict(fit, newdata = data, type = "posterior")
    expect_reference(as.vector(cross(scored, predict(fit, newdata = data)$class)),
                     as.vector(extra$modal), reference = latentgold_summary,
                     covers = predict_covers, tolerance = 1e-3, key = key,
                     quantity = sprintf("predict(newdata): modal classification table, two %s classes",
                                        family))
    # The survival of a new row under Latent GOLD's estimates, the classes
    # weighted by its membership probabilities, with survival's distributions.
    model <- latentgold_model(run, family)
    second <- stats::plogis(model$logit[[1L]] + model$logit[[2L]] * new$z)
    weight <- cbind(1 - second, second)
    by_class <- vapply(1:2, function(class) {
      1 - survival::psurvreg(rep(times, each = nrow(new)),
                             mean = rep(model$intercept[[class]] + model$slope[[class]] * new$x,
                                        length(times)),
                             scale = model$scale[[class]], distribution = family)
    }, numeric(nrow(new) * length(times)))
    ours <- predict(fit, newdata = new, type = "survival", times = times)
    labels <- sprintf("row %d, t = %s", ours$row, ours$time)
    expect_reference(ours$survival,
                     rowSums(weight[rep(seq_len(nrow(new)), length(times)), ] * by_class),
                     reference = latentgold, covers = predict_covers, tolerance = 1e-5,
                     key = labels,
                     note = "Latent GOLD's estimates through survival::psurvreg",
                     quantity = sprintf("predict(type = \"survival\") at new rows, two %s classes",
                                        family))
    expect_reference(
      c(ours[[sprintf("survival_class_%d", classes[[1L]])]],
        ours[[sprintf("survival_class_%d", classes[[2L]])]]),
      as.vector(by_class), reference = latentgold, covers = predict_covers, tolerance = 1e-5,
      key = paste(rep(c("Cluster 1", "Cluster 2"), each = length(labels)), labels),
      note = "Latent GOLD's estimates through survival::psurvreg",
      quantity = sprintf("predict(type = \"survival\"): class survival at new rows, two %s classes",
                         family))
  }))
})

discrete_frame_covers <- c("mixture_regression()", "as.data.frame.latents_discrete_survival()")
discrete_vcov_covers <- c("mixture_regression()", "vcov.latents_discrete_survival()")

test_that("one discrete-time class: as.data.frame() and vcov() are glm's on the person-period rows", {
  skip_without_reference("numDeriv")
  data <- survival_data("discrete")
  fit <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 1,
                            family = "discrete_survival")
  # One row per person and period at risk; the event is in the last one.
  rows <- data[rep(seq_len(nrow(data)), data$period), c("period", "event", "x")]
  rows$at <- sequence(data$period)
  rows$y <- as.integer(rows$at == rows$period & rows$event == 1)
  reference <- stats::glm(y ~ 0 + factor(at) + x, family = stats::binomial(), data = rows,
                          control = stats::glm.control(epsilon = 1e-12, maxit = 100))
  expected <- summary(reference)$coefficients
  key <- c(sprintf("period %d", 1:5), "x")
  table <- as.data.frame(fit)
  stopifnot("a row per period and one of x" = nrow(table) == 6L,
            "periods first, then x" = identical(table$term[[6L]], "x"))
  expect_reference(table$estimate, unname(expected[, "Estimate"]), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-6, key = key,
                   quantity = "as.data.frame(): hazard logits and slope, one discrete-time class")
  expect_reference(table$std_error, unname(expected[, "Std. Error"]), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-5, measure = "relative",
                   key = key, quantity = "as.data.frame(): standard errors, one discrete-time class")
  expect_reference(table$statistic, unname(expected[, "z value"]), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-5, measure = "relative",
                   key = key, quantity = "as.data.frame(): z statistics, one discrete-time class")
  expect_reference(c(table$conf_low, table$conf_high),
                   as.vector(stats::confint.default(reference)), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-5,
                   quantity = "as.data.frame(): 95% Wald limits, one discrete-time class")
  expect_reference(as.vector(vcov(fit)), as.vector(stats::vcov(reference)),
                   reference = "stats", covers = discrete_vcov_covers, tolerance = 1e-7,
                   quantity = "vcov(): covariance of the estimates, one discrete-time class")
  # The hazard of each period at the mean of x, its logit's error and limits.
  at_mean <- data.frame(at = 1:5, x = mean(data$x))
  link <- stats::predict(reference, newdata = at_mean, type = "link", se.fit = TRUE)
  hazards <- as.data.frame(fit, what = "hazards")
  periods <- sprintf("period %d", 1:5)
  expect_reference(c(hazards$at_risk, hazards$events),
                   c(as.vector(table(rows$at)), as.vector(tapply(rows$y, rows$at, sum))),
                   reference = "stats", covers = discrete_frame_covers, tolerance = 0,
                   quantity = "as.data.frame(what = \"hazards\"): persons at risk and events")
  expect_reference(hazards$hazard, unname(stats::plogis(link$fit)), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-7, key = periods,
                   quantity = "as.data.frame(what = \"hazards\"): hazards at the mean of x")
  expect_reference(hazards$std_error, unname(link$se.fit), reference = "stats",
                   covers = discrete_frame_covers, tolerance = 1e-5, measure = "relative",
                   key = periods,
                   quantity = "as.data.frame(what = \"hazards\"): errors of the hazard logits")
  expect_reference(c(hazards$conf_low, hazards$conf_high),
                   unname(stats::plogis(c(link$fit - stats::qnorm(0.975) * link$se.fit,
                                          link$fit + stats::qnorm(0.975) * link$se.fit))),
                   reference = "stats", covers = discrete_frame_covers, tolerance = 1e-6,
                   quantity = "as.data.frame(what = \"hazards\"): 95% limits of the hazards")
  # Survival after each period and its limits on the log(-log) scale, the
  # delta method with a numerical derivative of glm's estimates.
  design <- stats::model.matrix(~ 0 + factor(at) + x, at_mean)
  log_cumulative <- function(theta) {
    log(-cumsum(stats::plogis(-as.vector(design %*% theta), log.p = TRUE)))
  }
  center <- log_cumulative(stats::coef(reference))
  jacobian <- numDeriv::jacobian(log_cumulative, stats::coef(reference))
  spread <- sqrt(diag(jacobian %*% stats::vcov(reference) %*% t(jacobian)))
  survival <- as.data.frame(fit, what = "survival")
  expect_reference(c(survival$survival, survival$conf_low, survival$conf_high),
                   exp(-exp(c(center, center + stats::qnorm(0.975) * spread,
                              center - stats::qnorm(0.975) * spread))),
                   reference = "stats", covers = discrete_frame_covers, tolerance = 1e-6,
                   key = paste(rep(c("survival", "lower limit", "upper limit"), each = 5L),
                               periods),
                   note = "glm's estimates and covariance; the delta method with numDeriv's Jacobian",
                   quantity = "as.data.frame(what = \"survival\"): survival and its log(-log) limits")
})

mplus_posteriors <- reference_fixture("fixtures/survival-mixture-mplus-posteriors.json")
mplus_saved <- function(name) {
  at <- match(name, mplus_posteriors$runs$run)
  lapply(mplus_posteriors$runs, function(column) column[[at]])
}

test_that("posteriors, classes and the summary's class statistics are Mplus 9.1.1's saved ones", {
  # Mplus's class 1 is latents' class with the nearer slope of x; Mplus's
  # exponential slope is of the log hazard, minus latents' of log time.
  cases <- list(list(run = "exponential2p", data = "aft-exponential", family = "exponential",
                     slope_sign = -1),
                list(run = "cox2mlp", data = "aft-weibull", family = "cox", slope_sign = 1))
  invisible(lapply(cases, function(case) {
    data <- survival_data(case$data)
    fit <- two_class_fit(data, case$family)
    saved <- mplus_saved(case$run)
    slopes <- case$slope_sign * coef(fit)[c("class_1:x", "class_2:x")]
    first <- which.min(abs(slopes - saved$slope_class_1))
    classes <- c(first, 3L - first)
    column <- sprintf("probability_class_%d", first)
    # Saved to ten decimals. The two programs stop at estimates that agree
    # to Mplus's three printed decimals; a posterior moves with them.
    posterior <- predict(fit, type = "posterior")
    expect_reference(posterior[[column]], saved$cprob1, reference = mplus_posteriors,
                     covers = predict_covers, tolerance = 1e-3,
                     quantity = sprintf("predict(type = \"posterior\"): probability of Mplus's class 1, every fitted row, %s",
                                        case$run))
    scored <- predict(fit, newdata = data, type = "posterior")
    expect_reference(scored[[column]], saved$cprob1, reference = mplus_posteriors,
                     covers = predict_covers, tolerance = 1e-3,
                     quantity = sprintf("predict(newdata, type = \"posterior\"): probability of Mplus's class 1, %s",
                                        case$run))
    # The most likely class, where Mplus's probability is not within 0.005
    # of one half (there the third decimal of an estimate decides).
    clear <- abs(saved$cprob1 - 0.5) > 0.005
    modal <- predict(fit, type = "class")
    expect_reference(match(modal$class, classes)[clear], saved$class[clear],
                     reference = mplus_posteriors, covers = predict_covers, tolerance = 0,
                     quantity = sprintf("predict(type = \"class\"): most likely class, %s",
                                        case$run))
    described <- summary(fit)
    statistics <- as.data.frame(get_results(described, "fit"))
    # A Cox log likelihood differs from Mplus's by a constant of the data.
    constant <- if (identical(case$family, "cox")) baseline_constant(data, "mplus") else 0
    # Mplus counts one parameter more in the exponential mixture, the hazard
    # of the interval beyond the last time, which no observation reaches (the
    # log likelihoods are equal, above): its criteria carry that penalty.
    uncounted <- saved$n_parameters - statistics$n_parameters
    n <- nrow(data)
    expect_reference(uncounted, if (identical(case$family, "cox")) 0 else 1,
                     reference = mplus_posteriors, covers = summary_table_covers,
                     tolerance = 0,
                     quantity = sprintf("summary: parameters Mplus counts beyond latents', %s",
                                        case$run))
    expect_reference(c(statistics$aic, statistics$bic, statistics$sabic) - 2 * constant +
                       uncounted * c(2, log(n), log((n + 2) / 24)),
                     c(saved$aic, saved$bic, saved$sabic), reference = mplus_posteriors,
                     covers = summary_table_covers, tolerance = 0.001,
                     key = c("AIC", "BIC", "sample-size adjusted BIC"),
                     quantity = sprintf("summary: information criteria, %s", case$run))
    expect_reference(statistics$entropy, saved$entropy, reference = mplus_posteriors,
                     covers = summary_table_covers, tolerance = 0.0005,
                     quantity = sprintf("summary: entropy, %s", case$run))
    shares <- as.data.frame(get_results(described, "classes"))[classes, ]
    # Counts printed to five decimals; they move with the estimates.
    expect_reference(shares$count, saved$counts_model, reference = mplus_posteriors,
                     covers = summary_table_covers, tolerance = 0.01,
                     key = c("class 1", "class 2"),
                     quantity = sprintf("summary: expected class counts, %s", case$run))
    expect_reference(shares$share, saved$counts_model / nrow(data),
                     reference = mplus_posteriors, covers = summary_table_covers,
                     tolerance = 1e-4, key = c("class 1", "class 2"),
                     quantity = sprintf("summary: class shares, %s", case$run))
  }))
})
