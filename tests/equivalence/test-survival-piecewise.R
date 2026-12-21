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
#                  Latent GOLD 6.1 (its log-rate form of the model: the event
#                  indicators of the records split at the breaks as Poisson
#                  counts with the time at risk as exposure and the interval
#                  as a nominal predictor), stored in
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


mplus <- reference_fixture("fixtures/survival-piecewise-mplus.json")
mplus_fit <- function(run) mplus$fit[mplus$fit$run == run, , drop = FALSE]
mplus_value <- function(run, block, section, name, column = "estimate") {
  rows <- mplus$parameters[mplus$parameters$run == run & mplus$parameters$block == block &
                             mplus$parameters$section == section &
                             mplus$parameters$name == name, , drop = FALSE]
  stopifnot("one Mplus row per parameter" = nrow(rows) == 1L)
  rows[[column]]
}

# latents' estimates in Mplus's layout: log hazard = log(base hazard of the
# interval) + [t] of the class + slope x, Mplus's class 1 the reference; the
# membership logit is that of Mplus's class 1. Mplus's class 1 is latents'
# class with the nearer slope; when it is latents' class 2, the reference
# moves: the intercept changes sign and joins the log baseline hazards.
in_mplus_layout <- function(fit, run) {
  estimates <- coef(fit)
  covariance <- vcov(fit)
  slope <- function(class, column = "estimate") {
    mplus_value(run, sprintf("Latent Class %d", class), "T ON", "X", column)
  }
  first <- which.min(abs(estimates[c("class_1:x", "class_2:x")] - slope(1L)))
  classes <- c(first, 3L - first)
  sign <- if (first == 1L) 1 else -1
  baseline <- grep("^log_baseline:", names(estimates), value = TRUE)
  shift <- if (first == 1L) 0 else estimates[["class_2:(Intercept)"]]
  hazard <- exp(estimates[baseline] + shift)
  log_hazard_variance <- diag(covariance)[baseline] + if (first == 1L) 0 else
    covariance["class_2:(Intercept)", "class_2:(Intercept)"] +
      2 * covariance[baseline, "class_2:(Intercept)"]
  names <- c(sprintf("class_%d:x", classes), "class_2:(Intercept)",
             "membership:class_2:(Intercept)", "membership:class_2:z")
  list(key = c("x, class 1", "x, class 2", "intercept, class 2", "logit of class 1",
               "logit of class 1 on z", paste("base hazard", seq_along(baseline))),
       estimate = unname(c(estimates[names] * c(1, 1, sign, -sign, -sign), hazard)),
       se = unname(c(sqrt(diag(covariance)[names]), hazard * sqrt(log_hazard_variance))),
       mplus = function(column) {
         c(slope(1L, column), slope(2L, column),
           mplus_value(run, "Latent Class 2", "Intercepts", "T", column),
           mplus_value(run, "Categorical Latent Variables", "Intercepts", "C#1", column),
           mplus_value(run, "Categorical Latent Variables", "C#1 ON", "Z", column),
           vapply(seq_along(baseline), function(j) {
             mplus_value(run, "Latent Class 1", "Base Hazard Parameters",
                         sprintf("T#%d", j), column)
           }, numeric(1)))
       })
}

test_that("a two-class piecewise exponential mixture is Mplus's parametric baseline hazard", {
  cases <- list(list(run = "pw2weibull", data = "weibull", vcov_type = "observed"),
                list(run = "pw2weibullmlr", data = "weibull", vcov_type = "robust"),
                list(run = "pw2loglogistic", data = "loglogistic", vcov_type = "observed"))
  invisible(lapply(cases, function(case) {
    fit <- two_class_piecewise(case$data, vcov_type = case$vcov_type)
    ours <- in_mplus_layout(fit, case$run)
    # Mplus's MLR error is the sandwich without the n / (n - 1) factor.
    shrink <- if (case$vcov_type == "robust") sqrt((nobs(fit) - 1) / nobs(fit)) else 1
    # Three printed decimals: half a unit of the last one.
    expect_reference(as.numeric(logLik(fit)), mplus_fit(case$run)$log_likelihood,
                     reference = mplus, covers = fit_covers, tolerance = 0.0005,
                     quantity = sprintf("log likelihood (%s)", case$run))
    expect_reference(as.data.frame(get_results(fit, "fit"))$bic, mplus_fit(case$run)$bic,
                     reference = mplus,
                     covers = c("mixture_regression()", "get_results.latents_survival_mixture()"),
                     tolerance = 0.001, quantity = sprintf("BIC (%s)", case$run))
    expect_reference(length(coef(fit)), as.integer(mplus_fit(case$run)$n_parameters),
                     reference = mplus, covers = estimate_covers, tolerance = 0,
                     quantity = sprintf("number of free parameters (%s)", case$run))
    expect_reference(ours$estimate, ours$mplus("estimate"), reference = mplus,
                     covers = estimate_covers, tolerance = 0.0005, key = ours$key,
                     quantity = sprintf("estimates in Mplus's layout (%s)", case$run))
    expect_reference(ours$se * shrink, ours$mplus("se"), reference = mplus, covers = error_covers,
                     tolerance = 0.0005, key = ours$key,
                     quantity = sprintf("standard errors, %s information (%s)",
                                        case$vcov_type, case$run))
  }))
})

# ---- Latent GOLD 6.1 --------------------------------------------------------
#
# Latent GOLD states the piecewise exponential model as a log-rate model (its
# example demolgs/jobchange_continuous_time.lgs, "piecewise exponential model
# with 3 time categories"): one record per case and interval entered, the
# event indicator `d` a Poisson count with the time at risk in the interval as
# `exposure`, the interval a nominal predictor, the case's records joined by
# `caseid`. The kit splits the records without the package
# (equivalence/piecewise-exponential/make-latentgold.py). Its `exponential`
# dependent variable with `upper=` is another model (a bounded continuous
# variable) and is not used.
#
# With indicators of 0 and 1 the Poisson likelihood of the records is the
# survival likelihood times the product of the event records' exposures, so
# Latent GOLD's log likelihood less the sum of their logs is the package's.
# Latent GOLD's parameters (dummy coding, first category the reference): the
# log hazard of the first interval in each cluster, the differences of the
# later intervals' log hazards from the first, the slope of x by cluster, and
# the logit of cluster 2 with its slope on z. The package's estimates are put
# in that layout, its standard errors by the linear map of vcov(); when
# Latent GOLD's cluster 1 is the package's class 2 the classes are swapped.
# Robust errors: both programs' sandwich over the 800 cases with n / (n - 1).
#
# Tolerances, stated before the runs: log likelihood 1e-6, estimates 1e-5,
# standard errors 1e-5, the number of parameters exactly.
latentgold <- reference_fixture("fixtures/survival-piecewise-latentgold.json")

# The sum of the logs of the time at risk in the interval of each event.
event_exposure_constant <- function(data, breaks) {
  lower <- c(0, breaks)[findInterval(data$time, breaks, left.open = TRUE) + 1L]
  sum(log(data$time - lower)[data$event == 1])
}

in_latentgold_layout <- function(fit, rows) {
  estimates <- coef(fit)
  covariance <- vcov(fit)
  value <- function(term) rows$estimate[match(term, rows$term)]
  theirs_x1 <- rows$estimate[grepl("^d <- x .*Cluster\\(1\\)$", rows$term)]
  stopifnot("Latent GOLD's slope of x in cluster 1 is found" = length(theirs_x1) == 1L)
  first <- which.min(abs(estimates[c("class_1:x", "class_2:x")] - theirs_x1))
  baseline <- grep("^log_baseline:", names(estimates), value = TRUE)
  names <- names(estimates)
  row <- function(...) {
    weights <- c(...)
    out <- stats::setNames(numeric(length(names)), names)
    out[names(weights)] <- weights
    out
  }
  one <- function(name, sign = 1) stats::setNames(sign, name)
  intercepts <- list(c(one(baseline[[1L]])), c(one(baseline[[1L]]), one("class_2:(Intercept)")))
  sign <- if (first == 1L) 1 else -1
  map <- rbind(
    row(one("membership:class_2:(Intercept)", sign)),
    row(one("membership:class_2:z", sign)),
    row(intercepts[[first]]),
    row(intercepts[[3L - first]]),
    do.call(rbind, lapply(baseline[-1L], \(name) row(one(name), one(baseline[[1L]], -1)))),
    row(one(sprintf("class_%d:x", first))),
    row(one(sprintf("class_%d:x", 3L - first))))
  list(key = c("logit of cluster 2", "logit of cluster 2 on z", "log hazard of interval 1, cluster 1",
               "log hazard of interval 1, cluster 2",
               sprintf("log hazard of interval %d less interval 1", seq_along(baseline)[-1L]),
               "x, cluster 1", "x, cluster 2"),
       estimate = as.vector(map %*% estimates[names]),
       se = sqrt(diag(map %*% covariance[names, names] %*% t(map))))
}

test_that("a two-class piecewise exponential mixture is Latent GOLD's log-rate model", {
  invisible(lapply(seq_len(nrow(latentgold$fit)), function(i) {
    run <- latentgold$fit[i, ]
    rows <- latentgold$parameters[latentgold$parameters$run == run$run, ]
    data <- piecewise_data(run$data)
    fit <- two_class_piecewise(run$data, vcov_type = if (run$standard_errors == "robust")
      "robust" else "observed")
    ours <- in_latentgold_layout(fit, rows)
    stopifnot("Latent GOLD's rows are in the layout's order" = nrow(rows) == length(ours$key),
              "one case per person" = run$n_cases == nobs(fit))
    expect_reference(as.numeric(logLik(fit)),
                     run$log_likelihood - event_exposure_constant(data, piecewise_breaks[[run$data]]),
                     reference = latentgold, covers = fit_covers, tolerance = 1e-6,
                     quantity = sprintf("log likelihood (%s)", run$run),
                     note = paste("Latent GOLD's Poisson log likelihood of the split records less the",
                                  "sum of the logs of the event records' exposures."))
    expect_reference(length(coef(fit)), as.integer(run$n_parameters), reference = latentgold,
                     covers = estimate_covers, tolerance = 0,
                     quantity = sprintf("number of free parameters (%s)", run$run))
    expect_reference(ours$estimate, rows$estimate, reference = latentgold,
                     covers = estimate_covers, tolerance = 1e-5, key = ours$key,
                     quantity = sprintf("estimates in Latent GOLD's layout (%s)", run$run))
    expect_reference(ours$se, rows$se, reference = latentgold, covers = error_covers,
                     tolerance = 1e-5, key = ours$key,
                     quantity = sprintf("standard errors, %s (%s)", run$standard_errors, run$run))
  }))
})
