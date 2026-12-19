# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Survival mixtures, mixture_regression(family = "exponential", "weibull",
# "lognormal", "loglogistic", "cox" or "discrete_survival"): the layers that
# test-survival-mixture.R (other programs and packages) does not hold.
#
#   independent   the log likelihood written here in base R from the hazard
#                 and the survivor function of each family, evaluated at
#                 coef(); the class posteriors by Bayes' rule; the Breslow
#                 jumps of the Cox baseline from their defining equation
#   recovery      data drawn here in base R from known parameters, three
#                 seeds per family
#   published     Mplus User's Guide examples 6.19 (discrete-time survival)
#                 and 6.20 (Cox regression), the outputs posted by Muthen &
#                 Muthen (Mplus 8.8): fixtures/survival-published-mplus-ug.json,
#                 written by fixtures/make-survival-published.R
#
# An event contributes log h(t) + log S(t), a right-censored time log S(t).

surv_fit_covers <- c("mixture_regression()", "logLik.latents_survival_mixture()")
surv_estimate_covers <- c("mixture_regression()", "coef.latents_survival_mixture()")
surv_table_covers <- c("mixture_regression()", "get_results.latents_survival_mixture()",
                       "as.data.frame.latents_survival_mixture()")
surv_discrete_covers <- c("mixture_regression()", "get_results.latents_discrete_survival()")
surv_independent <- "independent: likelihood from the hazard and survivor functions, base R"
surv_aft <- c("exponential", "weibull", "lognormal", "loglogistic")

surv_stored <- function(name) {
  utils::read.csv(reference_data(sprintf("data/survival-%s.csv", name)))
}

# log h(t) and log S(t) of an accelerated failure time family, log T =
# eta + scale * e: e standard extreme value (minimum), normal or logistic.
surv_aft_terms <- function(family, time, eta, scale) {
  z <- (log(time) - eta) / scale
  switch(family,
    exponential = , weibull = list(log_hazard = z - log(scale) - log(time), log_survivor = -exp(z)),
    lognormal = {
      log_survivor <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
      list(log_hazard = stats::dnorm(z, log = TRUE) - log(scale) - log(time) - log_survivor,
           log_survivor = log_survivor)
    },
    loglogistic = list(log_hazard = z - log(scale) - log(time) - log1p(exp(z)),
                       log_survivor = -log1p(exp(z))))
}

# Class shares of each row from the membership logits (class 1 the reference).
surv_shares <- function(theta, z, n_classes, separator) {
  logits <- vapply(seq_len(n_classes), \(class) {
    if (class == 1L) return(numeric(nrow(z)))
    names <- sprintf("membership%sclass_%d%s%s", separator, class, separator, colnames(z))
    as.vector(z %*% theta[names])
  }, numeric(nrow(z)))
  dim(logits) <- c(nrow(z), n_classes)
  exp(logits) / rowSums(exp(logits))
}

# The mixture's log likelihood and posteriors from rows-by-classes log densities.
surv_mixture <- function(log_density, shares) {
  joint <- log(shares) + log_density
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  list(log_likelihood = sum(row_log), posterior = exp(joint - row_log))
}

surv_aft_reference <- function(theta, data, family, n_classes = 2L) {
  log_density <- vapply(seq_len(n_classes), \(class) {
    name <- function(term) sprintf("class_%d:%s", class, term)
    scale <- if (identical(family, "exponential")) 1 else exp(theta[[name("log_scale")]])
    terms <- surv_aft_terms(family, data$time, theta[[name("(Intercept)")]] +
                              theta[[name("x")]] * data$x, scale)
    data$event * terms$log_hazard + terms$log_survivor
  }, numeric(nrow(data)))
  surv_mixture(log_density, surv_shares(theta, cbind("(Intercept)" = 1, z = data$z), n_classes, ":"))
}

# The Cox mixture: hazard h0(t) exp(alpha_k + beta_k x), alpha_1 = 0, the
# cumulative baseline a step function with the jumps of the baseline table.
surv_cox_reference <- function(theta, baseline, data, n_classes = 2L) {
  jump <- baseline$hazard[match(data$time, baseline$time)]
  cumulative <- vapply(data$time, \(time) sum(baseline$hazard[baseline$time <= time]), numeric(1))
  risk <- vapply(seq_len(n_classes), \(class) {
    alpha <- if (class == 1L) 0 else theta[[sprintf("class_%d:(Intercept)", class)]]
    alpha + theta[[sprintf("class_%d:x", class)]] * data$x
  }, numeric(nrow(data)))
  # A censored row has no jump of its own.
  log_jump <- ifelse(data$event == 1, log(jump), 0)
  log_density <- data$event * (log_jump + risk) - cumulative * exp(risk)
  c(surv_mixture(log_density, surv_shares(theta, cbind("(Intercept)" = 1, z = data$z), n_classes, ":")),
    list(risk = risk))
}

surv_posterior <- function(fit) {
  assignments <- as.data.frame(get_results(fit, "assignments"))
  unname(as.matrix(assignments[grep("^probability_class_", names(assignments))]))
}

surv_two_class <- function(data, family, ...) {
  mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                     membership = ~z, n_starts = 10, seed = 1, tol = 1e-11, max_iter = 5000, ...)
}

# ---- independent code ---------------------------------------------------------

test_that("the accelerated failure time likelihoods are the hazard and survivor functions'", {
  invisible(lapply(surv_aft, \(family) {
    data <- surv_stored(paste0("aft-", family))
    fit <- surv_two_class(data, family)
    reference <- surv_aft_reference(coef(fit), data, family)
    expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                     reference = surv_independent, covers = surv_fit_covers,
                     tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood at coef(), two classes, %s", family))
    expect_reference(surv_posterior(fit), unname(reference$posterior),
                     reference = surv_independent, covers = surv_table_covers, tolerance = 1e-9,
                     quantity = sprintf("class posteriors, two classes, %s", family))
  }))
})

test_that("the Cox mixture's likelihood and baseline are the step-function hazard's", {
  invisible(lapply(c("aft-weibull", "aft-weibull-tied"), \(name) {
    data <- surv_stored(name)
    fit <- surv_two_class(data, "cox")
    baseline <- as.data.frame(get_results(fit, "baseline"))
    reference <- surv_cox_reference(coef(fit), baseline, data)
    expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                     reference = surv_independent, covers = surv_fit_covers,
                     tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood at coef() and the baseline jumps, %s", name))
    expect_reference(surv_posterior(fit), unname(reference$posterior),
                     reference = surv_independent, covers = surv_table_covers, tolerance = 1e-9,
                     quantity = sprintf("class posteriors, Cox mixture, %s", name))
    # Breslow's jump at an event time: its events over the posterior-weighted
    # relative hazards of the rows still at risk. The fit's jumps are those of
    # its last M-step, the posteriors here those of the estimates it returned
    # (one E-step later): the equation holds to the size of the last EM step,
    # which stops on the change of the log likelihood (tol = 1e-11). Observed:
    # 4.2e-6 of a jump at most; the rule is 1e-5.
    weight <- rowSums(reference$posterior * exp(reference$risk))
    jumps <- vapply(baseline$time, \(time) {
      sum(data$event == 1 & data$time == time) / sum(weight[data$time >= time])
    }, numeric(1))
    expect_reference(baseline$hazard, jumps, reference = surv_independent,
                     covers = surv_table_covers, tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("baseline jumps as Breslow's equation at the estimates, %s", name))
  }))
})

# The discrete-time mixture: logit h_kj(x) = tau_kj + beta x; a person observed
# for t periods survives the first t - 1 and has the event, or not, in the last.
surv_discrete_reference <- function(theta, data, periods, n_classes = 2L, membership = TRUE) {
  slope <- function(class) {
    if ("coefficient.common.x" %in% names(theta)) theta[["coefficient.common.x"]] else
      theta[[sprintf("coefficient.class_%d.x", class)]]
  }
  log_density <- vapply(seq_len(n_classes), \(class) {
    logits <- theta[sprintf("coefficient.class_%d.period%d", class, seq_len(periods))]
    hazard <- stats::plogis(outer(slope(class) * data$x, logits, `+`))
    vapply(seq_len(nrow(data)), \(row) {
      last <- data$period[[row]]
      survived <- sum(log1p(-hazard[row, seq_len(last - 1L)]))
      survived + if (data$event[[row]] == 1) log(hazard[row, last]) else log1p(-hazard[row, last])
    }, numeric(1))
  }, numeric(nrow(data)))
  dim(log_density) <- c(nrow(data), n_classes)
  z <- if (membership) cbind("(Intercept)" = 1, z = data$z) else cbind("(Intercept)" = rep(1, nrow(data)))
  surv_mixture(log_density, surv_shares(theta, z, n_classes, "."))
}

test_that("the discrete-time likelihood is the product of the period hazards'", {
  data <- surv_stored("discrete")
  shared <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 2,
                               family = "discrete_survival", membership = ~z, common = "x",
                               n_starts = 20, seed = 1, tol = 1e-12, max_iter = 20000)
  expect_reference(as.numeric(logLik(shared)),
                   surv_discrete_reference(coef(shared), data, 5L)$log_likelihood,
                   reference = surv_independent, covers = surv_discrete_covers,
                   tolerance = 1e-10, measure = "relative",
                   quantity = "log likelihood at coef(), discrete time, one effect of x")
  own <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 2,
                            family = "discrete_survival", membership = ~z, n_starts = 20,
                            seed = 1, tol = 1e-12, max_iter = 20000)
  expect_reference(as.numeric(logLik(own)),
                   surv_discrete_reference(coef(own), data, 5L)$log_likelihood,
                   reference = surv_independent, covers = surv_discrete_covers,
                   tolerance = 1e-10, measure = "relative",
                   quantity = "log likelihood at coef(), discrete time, an effect of x per class")
})

# ---- recovery -----------------------------------------------------------------

# Two classes with a membership covariate; the designs of the kit
# equivalence/survival-mixtures/recovery, drawn here in base R.
surv_membership <- c(-0.3, 1)
surv_draw_covariates <- function(n) {
  z <- stats::rnorm(n)
  data.frame(x = stats::rnorm(n), z = z,
             class = 1L + stats::rbinom(n, 1L, stats::plogis(surv_membership[[1L]] +
                                                               surv_membership[[2L]] * z)))
}
surv_seeded <- function(seed, draw) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  draw()
}
surv_draw_aft <- function(seed, n, family, location, slope, scale) {
  surv_seeded(seed, \() {
    data <- surv_draw_covariates(n)
    error <- switch(family, lognormal = stats::rnorm(n), loglogistic = stats::rlogis(n),
                    log(stats::rexp(n)))
    time <- exp(location[data$class] + slope[data$class] * data$x + scale[data$class] * error)
    censor <- stats::rexp(n, 1 / 40)
    data$time <- pmin(time, censor)
    data$event <- as.numeric(time <= censor)
    data
  })
}
surv_draw_discrete <- function(seed, n, logit, slope) {
  surv_seeded(seed, \() {
    data <- surv_draw_covariates(n)
    hazard <- stats::plogis(logit[data$class, ] + slope * data$x)
    fails <- matrix(stats::runif(n * ncol(logit)), n) < hazard
    first <- apply(fails, 1L, \(row) if (any(row)) which(row)[[1L]] else ncol(logit) + 1L)
    censor <- sample(c(3L, 4L, 5L, 5L, 5L), n, replace = TRUE)
    data$period <- pmin(first, censor)
    data$event <- as.numeric(first <= censor)
    data
  })
}

# Each estimate within four of its standard errors (latents' observed
# information, compared with survreg, Latent GOLD and Mplus in
# test-survival-mixture.R) of the generating parameter: a two-sided test at
# about 6e-5 per parameter, fixed before the first run. `truth` is named as
# coef() names it for the generating labelling; `swap` says the fit's class 1
# is the generating class 2, and then the membership logits change sign.
expect_surv_recovered <- function(fit, truth, swap, covers, design, seed) {
  estimates <- coef(fit)
  errors <- stats::setNames(sqrt(diag(vcov(fit))), names(estimates))
  swap_class <- function(name) {
    exchanged <- gsub("class_1", "class_#", name, fixed = TRUE)
    exchanged <- gsub("class_2", "class_1", exchanged, fixed = TRUE)
    ifelse(grepl("^membership", name), name, gsub("class_#", "class_2", exchanged, fixed = TRUE))
  }
  fitted <- if (swap) swap_class(names(truth)) else names(truth)
  sign <- ifelse(swap & grepl("^membership", names(truth)), -1, 1)
  stopifnot("every generating parameter is in coef()" = all(fitted %in% names(estimates)),
            "every compared parameter has a standard error" = all(is.finite(errors[fitted])))
  invisible(lapply(seq_along(truth), \(index) {
    expect_reference(sign[[index]] * estimates[[fitted[[index]]]], truth[[index]],
                     reference = "independent: recovery of the parameters of data drawn in base R from the model",
                     covers = covers, tolerance = 4 * errors[[fitted[[index]]]],
                     quantity = sprintf("%s, %s, seed %d", design, names(truth)[[index]], seed),
                     note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
  }))
}

surv_seeds <- c(301L, 302L, 303L)

test_that("the accelerated failure time mixtures recover their parameters", {
  # n = 2000: a class location has a standard error near 0.02 to 0.05, the
  # membership slope near 0.07.
  invisible(lapply(surv_aft, \(family) {
    exponential <- identical(family, "exponential")
    location <- if (exponential) c(0, 3) else c(0.5, 2.5)
    scale <- if (exponential) c(1, 1) else c(0.5, 0.35)
    truth <- c("class_1:(Intercept)" = location[[1L]], "class_1:x" = 0.6,
               "class_2:(Intercept)" = location[[2L]], "class_2:x" = -0.4,
               if (!exponential) c("class_1:log_scale" = log(scale[[1L]]),
                                   "class_2:log_scale" = log(scale[[2L]])),
               "membership:class_2:(Intercept)" = surv_membership[[1L]],
               "membership:class_2:z" = surv_membership[[2L]])
    invisible(lapply(surv_seeds, \(seed) {
      data <- surv_draw_aft(seed, 2000L, family, location, c(0.6, -0.4), scale)
      fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                                membership = ~z, n_starts = 6, seed = 1)
      swap <- coef(fit)[["class_1:(Intercept)"]] > coef(fit)[["class_2:(Intercept)"]]
      expect_surv_recovered(fit, truth, swap, c(surv_estimate_covers, "vcov.latents_survival_mixture()"),
                            sprintf("%s mixture, n = 2000", family), seed)
    }))
  }))
})

test_that("the Cox mixture recovers the hazard ratios of proportional Weibull classes", {
  # Weibull times with one scale (0.5) have proportional hazards between the
  # classes: log hazard ratios minus the location effects over the scale.
  # n = 2000: the slopes have a standard error near 0.05, the class intercept
  # near 0.16.
  truth <- c("class_1:x" = -0.6 / 0.5, "class_2:x" = 0.4 / 0.5, "class_2:(Intercept)" = -2 / 0.5,
             "membership:class_2:(Intercept)" = surv_membership[[1L]],
             "membership:class_2:z" = surv_membership[[2L]])
  invisible(lapply(surv_seeds, \(seed) {
    data <- surv_draw_aft(seed, 2000L, "weibull", c(0.5, 2.5), c(0.6, -0.4), c(0.5, 0.5))
    fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "cox",
                              membership = ~z, n_starts = 6, seed = 1)
    estimates <- coef(fit)
    errors <- stats::setNames(sqrt(diag(vcov(fit))), names(estimates))
    # The generating class 1 has the higher hazard: it is the fit's class 2
    # when the fit's class intercept is positive, and then the intercept and
    # the membership logits change sign.
    swap <- estimates[["class_2:(Intercept)"]] > 0
    fitted <- c(if (swap) c("class_2:x", "class_1:x") else c("class_1:x", "class_2:x"),
                "class_2:(Intercept)", "membership:class_2:(Intercept)", "membership:class_2:z")
    sign <- c(1, 1, rep(if (swap) -1 else 1, 3L))
    invisible(lapply(seq_along(truth), \(index) {
      expect_reference(sign[[index]] * estimates[[fitted[[index]]]], truth[[index]],
                       reference = "independent: recovery of the parameters of data drawn in base R from the model",
                       covers = c(surv_estimate_covers, "vcov.latents_survival_mixture()"),
                       tolerance = 4 * errors[[fitted[[index]]]],
                       quantity = sprintf("Cox mixture, n = 2000, %s, seed %d", names(truth)[[index]], seed),
                       note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
    }))
  }))
})

test_that("the discrete-time mixture recovers its hazards", {
  # n = 4000, five periods: a period logit has a standard error from 0.08
  # (first periods of the frequent class) to 0.6 (last period of the class
  # whose members have mostly had the event).
  logit <- rbind(c(-0.2, 0.1, 0.4, 0.6, 0.8), c(-2.2, -2.0, -1.8, -1.6, -1.4))
  truth <- c(stats::setNames(logit[1L, ], sprintf("coefficient.class_1.period%d", 1:5)),
             stats::setNames(logit[2L, ], sprintf("coefficient.class_2.period%d", 1:5)),
             "coefficient.common.x" = 0.7,
             "membership.class_2.(Intercept)" = surv_membership[[1L]],
             "membership.class_2.z" = surv_membership[[2L]])
  invisible(lapply(surv_seeds, \(seed) {
    data <- surv_draw_discrete(seed, 4000L, logit, 0.7)
    fit <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 2,
                              family = "discrete_survival", common = "x", membership = ~z,
                              n_starts = 6, seed = 1)
    swap <- coef(fit)[["coefficient.class_1.period1"]] < coef(fit)[["coefficient.class_2.period1"]]
    expect_surv_recovered(fit, truth, swap, surv_discrete_covers,
                          "discrete-time mixture, n = 4000", seed)
  }))
})

# ---- published: Mplus User's Guide examples 6.19 and 6.20 ---------------------

surv_published <- reference_fixture("fixtures/survival-published-mplus-ug.json")
surv_published_value <- function(example, section, name, column) {
  rows <- surv_published$parameters
  at <- rows$example == example & rows$section == section & rows$name == name
  stopifnot("one posted row" = sum(at) == 1L)
  rows[[column]][at]
}

test_that("User's Guide example 6.20, a Cox regression, is the posted output's", {
  data <- utils::read.table(reference_data("data/survival-ex6.20.dat"), col.names = c("t", "x", "tc"))
  data$event <- 1 - data$tc
  fit <- mixture_regression(Surv(t, event) ~ x, data, n_classes = 1, family = "cox",
                            vcov_type = "robust")
  posted <- surv_published$fit[surv_published$fit$example == "ex6.20", ]
  # Mplus reports the baseline as a hazard rate, each jump over the time since
  # the previous distinct observed time: its log likelihood is latents' less
  # the sum of the logs of those gaps over the events.
  knots <- sort(unique(data$t))
  events <- data$t[data$event == 1]
  constant <- -sum(log(diff(c(0, knots))[match(events, knots)]))
  # Three printed decimals: half a unit of the last place.
  expect_reference(as.numeric(logLik(fit)) + constant, posted$log_likelihood,
                   reference = surv_published, covers = surv_fit_covers, tolerance = 0.0005,
                   quantity = "log likelihood with Mplus's baseline constant, ex6.20")
  expect_reference(attr(logLik(fit), "df"), posted$n_parameters, reference = surv_published,
                   covers = surv_fit_covers, tolerance = 0,
                   quantity = "number of free parameters, ex6.20")
  expect_reference(coef(fit)[["class_1:x"]], surv_published_value("ex6.20", "T ON", "X", "estimate"),
                   reference = surv_published, covers = surv_estimate_covers, tolerance = 0.0005,
                   quantity = "log hazard ratio of x, ex6.20")
  # Mplus's MLR error is the sandwich without the n / (n - 1) factor.
  n <- nrow(data)
  expect_reference(sqrt(vcov(fit)[1L, 1L] * (n - 1) / n),
                   surv_published_value("ex6.20", "T ON", "X", "se"),
                   reference = surv_published,
                   covers = c("mixture_regression()", "vcov.latents_survival_mixture()"),
                   tolerance = 0.0005, quantity = "robust (MLR) standard error of x, ex6.20")
})

test_that("User's Guide example 6.19, a discrete-time survival analysis, is the posted output's", {
  wide <- utils::read.table(reference_data("data/survival-ex6.19.dat"),
                            col.names = c(sprintf("u%d", 1:4), "x"))
  indicators <- as.matrix(wide[sprintf("u%d", 1:4)])
  indicators[indicators == 999] <- NA
  # The last observed period, and whether the event happened in it.
  data <- data.frame(period = rowSums(!is.na(indicators)), x = wide$x)
  data$event <- indicators[cbind(seq_len(nrow(data)), data$period)]
  fit <- mixture_regression(Surv(period, event) ~ x, data, n_classes = 1,
                            family = "discrete_survival", vcov_type = "robust", tol = 1e-12)
  posted <- surv_published$fit[surv_published$fit$example == "ex6.19", ]
  estimates <- coef(fit)
  expect_reference(as.numeric(logLik(fit)), posted$log_likelihood, reference = surv_published,
                   covers = surv_discrete_covers, tolerance = 0.0005,
                   quantity = "log likelihood, ex6.19")
  expect_reference(length(estimates), posted$n_parameters, reference = surv_published,
                   covers = surv_discrete_covers, tolerance = 0,
                   quantity = "number of free parameters, ex6.19")
  # A Mplus threshold is minus the hazard logit of the period.
  names <- c(sprintf("coefficient.class_1.period%d", 1:4), "coefficient.class_1.x")
  key <- c(sprintf("threshold of period %d", 1:4), "effect of x")
  theirs <- function(column) {
    c(vapply(1:4, \(period) {
      surv_published_value("ex6.19", "Thresholds", sprintf("U%d$1", period), column)
    }, numeric(1)), surv_published_value("ex6.19", "F ON", "X", column))
  }
  expect_reference(unname(estimates[names]) * c(rep(-1, 4L), 1), theirs("estimate"),
                   reference = surv_published, covers = surv_discrete_covers, tolerance = 0.0005,
                   key = key, quantity = "thresholds and the effect of x, ex6.19")
  n <- nrow(data)
  errors <- stats::setNames(sqrt(diag(vcov(fit)) * (n - 1) / n), names(estimates))
  expect_reference(unname(errors[names]), theirs("se"), reference = surv_published,
                   covers = surv_discrete_covers, tolerance = 0.0005, key = key,
                   quantity = "robust (MLR) standard errors, ex6.19")
})
