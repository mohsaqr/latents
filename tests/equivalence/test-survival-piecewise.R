# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Piecewise exponential survival mixtures,
# mixture_regression(family = "piecewise_exponential", breaks = ). References:
#
#   one class      stats::glm(family = poisson) on the rows split at the
#                  breaks by survival::survSplit(), with the log time at risk
#                  as offset (Holford, 1980; Laird & Olivier, 1981): the same
#                  likelihood up to a constant of the data
#   two classes    the mixture likelihood written here in base R and
#                  maximized by stats::optim() from a start of its own;
#                  Mplus 9.1.1 (SURVIVAL = t (...) with BASEHAZARD = ON) and
#                  Latent GOLD 6.1 (exponential upper = (...)), stored in
#                  fixtures/survival-piecewise-{mplus,latentgold}.json
#
# Data: the Weibull and log-logistic sets of the survival-mixtures kit (n = 800,
# two classes, membership on z). Inputs and outputs of the two programs: the
# kit equivalence/piecewise-exponential.

piecewise_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/survival-aft-%s.csv", name)))
}
piecewise_breaks <- list(weibull = c(1, 3, 8), loglogistic = c(1, 2, 4, 9))
fit_covers <- c("mixture_regression()", "logLik.latents_survival_mixture()")
estimate_covers <- c("mixture_regression()", "coef.latents_survival_mixture()")
error_covers <- c("mixture_regression()", "vcov.latents_survival_mixture()")

two_class_piecewise <- function(name, ...) {
  mixture_regression(Surv(time, event) ~ x, piecewise_data(name), n_classes = 2,
                     family = "piecewise_exponential", breaks = piecewise_breaks[[name]],
                     membership = ~z, n_starts = 10, seed = 1, tol = 1e-11,
                     max_iter = 5000, ...)
}

test_that("one piecewise exponential class is the Poisson regression of the split rows", {
  skip_without_reference("survival")
  invisible(lapply(names(piecewise_breaks), function(name) {
    data <- piecewise_data(name)
    breaks <- piecewise_breaks[[name]]
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1,
                              family = "piecewise_exponential", breaks = breaks)
    # survSplit() reads the response by the name `Surv`.
    Surv <- survival::Surv
    split <- survival::survSplit(Surv(time, event) ~ x + z, data, cut = breaks,
                                 episode = "interval")
    split$at_risk <- split$time - split$tstart
    reference <- stats::glm(event ~ 0 + factor(interval) + x + z + offset(log(at_risk)),
                            family = stats::poisson(), data = split,
                            control = stats::glm.control(epsilon = 1e-12, maxit = 100L))
    n_intervals <- length(breaks) + 1L
    order <- c(n_intervals + 1:2, seq_len(n_intervals))
    key <- c("x", "z", paste("log hazard, interval", seq_len(n_intervals)))
    expect_reference(unname(coef(fit)), unname(stats::coef(reference))[order],
                     reference = "stats", covers = estimate_covers, tolerance = 1e-6,
                     key = key,
                     quantity = sprintf("log hazard ratios and log baseline hazards, one class (%s data)", name))
    expect_reference(unname(sqrt(diag(vcov(fit)))),
                     unname(sqrt(diag(stats::vcov(reference))))[order], reference = "stats",
                     covers = error_covers, tolerance = 1e-4, measure = "relative", key = key,
                     quantity = sprintf("standard errors, one class (%s data)", name))
    # The Poisson likelihood of the split rows has the event's log time at
    # risk in its last interval as an extra term; the survival density has not.
    last <- split[split$event == 1, , drop = FALSE]
    expect_reference(as.numeric(logLik(fit)),
                     as.numeric(stats::logLik(reference)) - sum(log(last$at_risk)),
                     reference = "stats", covers = fit_covers, tolerance = 1e-9,
                     measure = "relative",
                     quantity = sprintf("log likelihood, one class (%s data)", name))
    baseline <- as.data.frame(get_results(fit, "baseline"))
    expect_reference(baseline$n_events,
                     as.vector(tapply(split$event, split$interval, sum)),
                     reference = "survival",
                     covers = c("mixture_regression()", "get_results.latents_survival_mixture()",
                                "as.data.frame.latents_survival_mixture()"),
                     tolerance = 0,
                     quantity = sprintf("events per interval (%s data)", name))
    expect_reference(baseline$exposure,
                     as.vector(tapply(split$at_risk, split$interval, sum)),
                     reference = "survival",
                     covers = c("mixture_regression()", "get_results.latents_survival_mixture()",
                                "as.data.frame.latents_survival_mixture()"),
                     tolerance = 1e-9, measure = "relative",
                     quantity = sprintf("time at risk per interval (%s data)", name))
  }))
})

# The mixture likelihood written without the package: one row per person,
# hazards and cumulative hazards interval by interval.
independent_piecewise <- function(data, breaks) {
  lower <- c(0, breaks)
  upper <- c(breaks, Inf)
  n_intervals <- length(lower)
  at_risk <- vapply(seq_len(n_intervals), function(j) {
    pmax(pmin(data$time, upper[[j]]) - lower[[j]], 0)
  }, numeric(nrow(data)))
  interval <- rowSums(outer(data$time, lower, ">"))
  function(theta) {
    log_hazard <- theta[seq_len(n_intervals)]
    rest <- theta[-seq_len(n_intervals)]
    cumulative <- as.vector(at_risk %*% exp(log_hazard))
    eta <- cbind(rest[[1L]] * data$x, rest[[3L]] + rest[[2L]] * data$x)
    log_density <- data$event * (log_hazard[interval] + eta) - cumulative * exp(eta)
    prior_2 <- stats::plogis(rest[[4L]] + rest[[5L]] * data$z)
    sum(log((1 - prior_2) * exp(log_density[, 1L]) + prior_2 * exp(log_density[, 2L])))
  }
}

test_that("a two-class piecewise exponential mixture is the maximum of the likelihood written in base R", {
  invisible(lapply(names(piecewise_breaks), function(name) {
    data <- piecewise_data(name)
    breaks <- piecewise_breaks[[name]]
    fit <- two_class_piecewise(name)
    estimates <- coef(fit)
    n_intervals <- length(breaks) + 1L
    ours <- c(estimates[paste0("log_baseline:", seq_len(n_intervals))],
              estimates[c("class_1:x", "class_2:x", "class_2:(Intercept)",
                          "membership:class_2:(Intercept)", "membership:class_2:z")])
    log_likelihood <- independent_piecewise(data, breaks)
    expect_reference(as.numeric(logLik(fit)), log_likelihood(ours),
                     reference = "independent: the mixture likelihood summed in base R",
                     covers = fit_covers, tolerance = 1e-9, measure = "relative",
                     quantity = sprintf("log likelihood at the estimates (%s data)", name))
    # A start of its own: the estimates rounded to one decimal.
    searched <- stats::optim(round(unname(ours), 1), function(theta) -log_likelihood(theta),
                             method = "BFGS", control = list(reltol = 1e-14, maxit = 2000L))
    searched <- stats::optim(searched$par, function(theta) -log_likelihood(theta),
                             method = "BFGS", control = list(reltol = 1e-14, maxit = 2000L))
    expect_reference(as.numeric(logLik(fit)), -searched$value,
                     reference = "stats", covers = fit_covers, tolerance = 1e-6,
                     quantity = sprintf("maximized log likelihood, two classes (%s data)", name))
    expect_reference(unname(ours), searched$par, reference = "stats",
                     covers = estimate_covers, tolerance = 2e-3, key = names(ours),
                     quantity = sprintf("estimates, two classes (%s data)", name))
    hessian <- stats::optimHess(unname(ours), function(theta) -log_likelihood(theta))
    expect_reference(unname(sqrt(diag(vcov(fit)))[names(ours)]),
                     sqrt(diag(solve(hessian))), reference = "stats", covers = error_covers,
                     tolerance = 1e-3, measure = "relative", key = names(ours),
                     quantity = sprintf("standard errors from the Hessian of the base R likelihood (%s data)", name))
  }))
})

published <- reference_fixture("fixtures/survival-piecewise-mplus-ug.json")

test_that("User's Guide example 6.21, a parametric proportional hazards model, is the shipped output's", {
  data <- utils::read.table(reference_data("data/survival-ex6.21.dat"),
                            col.names = c("t", "x", "tc"))
  data$event <- 1 - data$tc
  # SURVIVAL = t (20*1): twenty intervals of length one, and beyond 20.
  fit <- mixture_regression(Surv(t, event) ~ x, data, n_classes = 1,
                            family = "piecewise_exponential", breaks = 1:20,
                            vcov_type = "robust")
  hazards <- published$parameters[published$parameters$section == "Base Hazard Parameters", ]
  slope <- published$parameters[published$parameters$section == "T ON", ]
  stopifnot("twenty-one posted hazards and one slope" = nrow(hazards) == 21L && nrow(slope) == 1L)
  # Three printed decimals: half a unit of the last place.
  expect_reference(as.numeric(logLik(fit)), published$fit$log_likelihood,
                   reference = published, covers = fit_covers, tolerance = 0.0005,
                   quantity = "log likelihood, ex6.21")
  expect_reference(as.numeric(attr(logLik(fit), "df")), as.numeric(published$fit$n_parameters),
                   reference = published, covers = fit_covers, tolerance = 0,
                   quantity = "number of free parameters, ex6.21")
  expect_reference(as.data.frame(get_results(fit, "fit"))$bic, published$fit$bic,
                   reference = published,
                   covers = c("mixture_regression()", "get_results.latents_survival_mixture()"),
                   tolerance = 0.001, quantity = "BIC, ex6.21")
  expect_reference(coef(fit)[["class_1:x"]], slope$estimate, reference = published,
                   covers = estimate_covers, tolerance = 0.0005,
                   quantity = "log hazard ratio of x, ex6.21")
  baseline <- as.data.frame(get_results(fit, "baseline", vcov_type = "robust"))
  key <- paste("interval", seq_len(21L))
  expect_reference(baseline$hazard, hazards$estimate, reference = published,
                   covers = c("mixture_regression()", "get_results.latents_survival_mixture()",
                              "as.data.frame.latents_survival_mixture()"),
                   tolerance = 0.0005, key = key,
                   quantity = "baseline hazards of the 21 intervals, ex6.21")
  # Mplus's MLR error is the sandwich without the n / (n - 1) factor.
  n <- nrow(data)
  shrink <- sqrt((n - 1) / n)
  expect_reference(sqrt(vcov(fit)["class_1:x", "class_1:x"]) * shrink, slope$se,
                   reference = published, covers = error_covers, tolerance = 0.0005,
                   quantity = "robust (MLR) standard error of x, ex6.21")
  expect_reference(baseline$std_error * shrink, hazards$se, reference = published,
                   covers = c("mixture_regression()", "get_results.latents_survival_mixture()",
                              "as.data.frame.latents_survival_mixture()"),
                   tolerance = 0.0005, key = key,
                   quantity = "robust (MLR) standard errors of the baseline hazards, ex6.21")
})
