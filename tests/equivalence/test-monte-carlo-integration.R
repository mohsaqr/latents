# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Monte Carlo integration of the random effects of a growth mixture, and
# numerical integration over more than three of them:
# mixture_regression(random =, family =, integration_points = "montecarlo" or
# c(montecarlo = n), or a number of Gauss-Hermite points with four random
# effects) (R/quadrature-monte-carlo.R, R/growth-integrated.R; ledger row
# EST-06). References:
#   Mplus 9.1.1   fixtures/monte-carlo-integration.json, ALGORITHM =
#                 INTEGRATION, of
#                 "ex84"     User's Guide example 8.4, an ordinal growth mixture
#                            with a random intercept and slope;
#                 "slopes4"  a two-class Poisson growth mixture with four random
#                            effects, an intercept, the slope of time and the
#                            slopes of two time-varying covariates, simulated
#                            data;
#                 each with a Gauss-Hermite rule (INTEGRATION = 40; 9, which is
#                 6561 nodes, and also 7 and 5) and with INTEGRATION =
#                 MONTECARLO (2000) under MCSEED 1 to 5, all started at the
#                 same values (STARTS = 0).
#   GLMMadaptive  mixed_model() of the one-class Poisson model with the four
#                 random effects (independent), 7 adaptive Gauss-Hermite
#                 points a dimension, on the first 200 persons of "slopes4".
#   latents       the Gauss-Hermite log likelihood of the same model at the
#                 same parameters ("independent": another rule, same package).
#
# Monte Carlo error is allowed for on both sides, and where it is allowed for
# it is measured, never assumed:
#
# 1. The integral, at fixed parameters (the estimates of latents'
#    Gauss-Hermite fit): the log likelihood under ten Monte Carlo rules
#    (seeds 1 to 10) of 500 draws (the default) and of 1000, against Mplus's
#    Gauss-Hermite log likelihood and latents' own. The tolerance is
#    `monte_carlo_bound` = 4 root mean squared errors of that log likelihood
#    against a finer Gauss-Hermite rule over 20 other seeds (201 to 220; the
#    fixture's `spread`, kit equivalence/monte-carlo-integration,
#    error-by-draws.R): a normal error exceeds four standard deviations once
#    in 16000. Against Mplus the 0.05 of a Gauss-Hermite
#    comparison is added (test-growth-integrated.R: Mplus's adaptive
#    integration moves its value by up to 0.033).
# 2. The estimates of Monte Carlo fits, 500 draws (the default; a fit of
#    example 8.4 at 2000 draws takes twelve minutes), `fit_seeds` seeds,
#    against Mplus's Gauss-Hermite estimates: the mean over the seeds, within
#    the tolerance of a Gauss-Hermite comparison plus the half-width of the
#    99.9% t interval of that mean (`seed_interval()`).
# 3. The same against Mplus's own Monte Carlo fits (MCSEED 1 to 5): the two
#    means over seeds, within the 99.9% Welch interval of their difference
#    (`welch_interval()`: both spreads, Satterthwaite's degrees of freedom)
#    plus Mplus's printing (0.0005).
# 4. The four-dimensional one-class model against GLMMadaptive, which is
#    deterministic: latents' Gauss-Hermite fit at a fixed tolerance, and the
#    mean of five Monte Carlo fits of 2000 draws within that tolerance plus
#    the half-width of its 99.9% t interval.
#
# Four dimensions, the product rule: the reference is Mplus's rule of 9 points
# a dimension. Mplus's rule of 7 is not converged (its log likelihood is
# -4782.784 at 5 points, -4782.236 at 7 and -4782.217 at 9), and five of its
# eleven estimates differ from latents' by 0.04 to 0.07 of a standard error;
# latents' rule of 7, which the test fits, is (its log likelihood is
# -4782.2622 at 5 points, -4782.2275 at 7 and -4782.2273 at 9, and no estimate
# moves by more than 0.005 of a standard error from 7 to 9: kit,
# product-rule-four-effects.R). The comparison with Mplus's 7 points is
# declared as that known difference.
#
# One Monte Carlo fit in five of example 8.4 (seed 2) ends where the observed
# information is not positive definite and warns so
# (`latents_singular_information`) when its table is read: the correlation of
# intercept and slope is weakly identified in this example (the smallest
# eigenvalue of the unit-diagonal information is 0.006 at the Gauss-Hermite
# estimates), and the Gauss-Hermite information at that fit's estimates is not
# positive definite either. Only estimates are compared here.

reference <- reference_fixture("fixtures/monte-carlo-integration.json")
covers <- c("mixture_regression()", "get_results.latents_growth_integrated()",
            "logLik.latents_growth_integrated()")
monte_carlo_bound <- 4
interval_level <- 0.999
printed <- 0.5e-3
fit_seeds <- 1:5

# Half-width of the two-sided t interval of the mean of `values` (one a seed).
seed_interval <- function(values, level = interval_level) {
  stopifnot("at least two seeds" = length(values) >= 2L)
  stats::qt(1 - (1 - level) / 2, length(values) - 1L) * stats::sd(values) / sqrt(length(values))
}

# Half-width of the two-sided Welch interval of the difference of the means
# of two sets of values, one a seed each (Satterthwaite's degrees of freedom).
welch_interval <- function(ours, theirs, level = interval_level) {
  stopifnot("at least two seeds a side" = length(ours) >= 2L && length(theirs) >= 2L)
  parts <- c(stats::var(ours) / length(ours), stats::var(theirs) / length(theirs))
  if (sum(parts) == 0) return(0)
  df <- sum(parts)^2 / sum(parts^2 / (c(length(ours), length(theirs)) - 1L))
  stats::qt(1 - (1 - level) / 2, df) * sqrt(sum(parts))
}

ex84_data <- function() {
  wide <- utils::read.table(reference_data(file.path("data", "growth-integrated-ex8.4.dat")))
  wide <- wide[, 1:5]
  names(wide) <- c(paste0("u", 1:4), "x")
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long", varying = paste0("u", 1:4), v.names = "u",
                         timevar = "time", times = 0:3, idvar = "id")
  long[order(long$id, long$time), c("id", "time", "x", "u")]
}

fit_model <- function(model, integration_points, n_starts, seed = 1) {
  if (identical(model, "ex84")) {
    return(mixture_regression(
      u ~ time + x + x:time, data = ex84_data(), n_classes = 2, family = "ordinal",
      thresholds = "equal", common = ~ x + x:time, membership = ~ x, random = ~ time,
      random_covariance = "equal", id = "id", class_level = "group",
      integration_points = integration_points, n_starts = n_starts, seed = seed,
      vcov_type = "none"))
  }
  data <- utils::read.csv(reference_data(file.path("data", "monte-carlo-integration-slopes4.csv")))
  mixture_regression(
    u ~ time + a + b, data = data, n_classes = 2, family = "poisson", common = ~ a + b,
    random = ~ time + a + b, random_covariance = "equal", random_diagonal = TRUE, id = "id",
    class_level = "group", integration_points = integration_points, n_starts = n_starts,
    seed = seed, vcov_type = "none")
}

# latents' estimate of every key of the fixture.
latents_rows <- function(fit) {
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  random <- subset(as.data.frame(get_results(fit, "random")),
                   parameter %in% c("Variance", "Covariance"))
  membership <- as.data.frame(get_results(fit, "membership"))
  rows <- rbind(
    data.frame(key = sprintf("coefficients|%s|%s", coefficients$class, coefficients$term),
               estimate = coefficients$estimate),
    data.frame(key = sprintf("random|common|%s|%s", random$term, random$parameter),
               estimate = random$estimate),
    data.frame(key = sprintf("membership|%s|%s", membership$class, membership$term),
               estimate = membership$estimate))
  rows$key <- sub("random|common|time ~ (Intercept)|", "random|common|(Intercept) ~ time|",
                  rows$key, fixed = TRUE)
  rows
}

# The fit's model at its estimates under a Monte Carlo rule with a set of
# draws for each person, nodes placed afresh.
monte_carlo_at <- function(fit, draws, seed) {
  spec <- fit$spec
  spec$rule <- latents:::.agh_rule_monte_carlo(draws, spec$n_random, seed,
                                               n_sets = spec$n_groups)
  evaluation <- latents:::.gi_evaluate(spec, fit$params,
                                       latents:::.gi_locate(spec, fit$params))
  # Only what is compared: an evaluation holds every node's posterior, and
  # ten of them at 2000 draws are more than the test should keep.
  evaluation[c("log_likelihood", "unit_log_likelihood")]
}

compare_model <- function(model, gauss_hermite_points, gauss_hermite_run, n_starts) {
  spread <- reference$spread[reference$spread$model == model, ]
  fits <- reference$fit[reference$fit$model == model, ]
  of_run <- function(run) {
    reference$parameters[reference$parameters$model == model & reference$parameters$run == run, ]
  }
  mplus_product <- of_run(gauss_hermite_run)
  mplus_log_likelihood <- fits$log_likelihood[fits$run == gauss_hermite_run]
  keys <- mplus_product$key

  # Gauss-Hermite against Gauss-Hermite: the model and, for slopes4, the
  # product rule in four dimensions (latents' 7 points against Mplus's 9).
  product <- fit_model(model, gauss_hermite_points, n_starts = n_starts)
  ours <- latents_rows(product)
  expect_reference(length(coef(product)),
                   as.integer(fits$n_parameters[fits$run == gauss_hermite_run]),
                   reference = reference, covers = covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, %s", model))
  expect_reference(as.numeric(logLik(product)), mplus_log_likelihood, reference = reference,
                   covers = covers, tolerance = 0.05,
                   quantity = sprintf("log likelihood, Gauss-Hermite, %s", model),
                   note = "Mplus's adaptive integration moves its value by up to 0.033")
  invisible(lapply(seq_along(keys), function(i) {
    expect_reference(ours$estimate[match(keys[[i]], ours$key)], mplus_product$estimate[[i]],
                     reference = reference, covers = covers,
                     tolerance = printed + 0.02 * mplus_product$se[[i]],
                     quantity = sprintf("estimate %s, Gauss-Hermite, %s", keys[[i]], model))
  }))

  # 1. The Monte Carlo rule at the same parameters.
  invisible(lapply(c(500L, 1000L), function(draws) {
    deviation <- spread$sd[spread$draws == draws]
    error <- spread$rmse[spread$draws == draws]
    found <- lapply(1:10, function(seed) monte_carlo_at(product, draws, seed))
    values <- vapply(found, `[[`, 0, "log_likelihood")
    labels <- sprintf("seed %d", 1:10)
    expect_reference(
      stats::setNames(values, labels),
      stats::setNames(rep(mplus_log_likelihood, 10L), labels), reference = reference,
      covers = covers, tolerance = monte_carlo_bound * error + 0.05,
      quantity = sprintf("log likelihood under a Monte Carlo rule of %d draws, %s", draws, model),
      note = "four root mean squared errors of the log likelihood over 20 other seeds, plus 0.05")
    expect_reference(
      stats::setNames(values, labels),
      stats::setNames(rep(as.numeric(logLik(product)), 10L), labels),
      reference = paste("independent: the Gauss-Hermite rule at the same parameters",
                        "(same package, another rule)"),
      covers = covers, tolerance = monte_carlo_bound * error,
      quantity = sprintf(paste("log likelihood under a Monte Carlo rule of %d draws against",
                               "the Gauss-Hermite rule, %s"), draws, model),
      note = "four root mean squared errors of the log likelihood over 20 other seeds")
    reported <- vapply(1:5, function(pair) {
      latents:::.gi_monte_carlo_se(found[[2L * pair - 1L]], found[[2L * pair]])
    }, numeric(1))
    expect_reference(
      mean(reported), deviation,
      reference = "independent: standard deviation of the log likelihood over 20 seeds",
      covers = covers, tolerance = 0.5, measure = "relative",
      quantity = sprintf("reported Monte Carlo standard error, mean of five pairs of seeds, %d draws, %s",
                         draws, model),
      note = "a standard deviation from 20 values has a relative error of 0.16; three of them")
  }))

  # 2. and 3. Monte Carlo fits against Mplus's Gauss-Hermite and Monte Carlo fits.
  # Of each fit only its estimates and log likelihood are kept.
  sampled <- vapply(fit_seeds, function(seed) {
    fit <- fit_model(model, "montecarlo", n_starts = n_starts, seed = seed)
    rows <- latents_rows(fit)
    c(as.numeric(logLik(fit)), rows$estimate[match(keys, rows$key)])
  }, numeric(length(keys) + 1L))
  estimates <- sampled[-1L, , drop = FALSE]
  log_likelihoods <- sampled[1L, ]
  monte_carlo_runs <- fits$run[!is.na(fits$draws)]
  mplus_estimates <- vapply(monte_carlo_runs, function(run) {
    rows <- of_run(run)
    rows$estimate[match(keys, rows$key)]
  }, numeric(length(keys)))
  mplus_log_likelihoods <- fits$log_likelihood[match(monte_carlo_runs, fits$run)]
  list(model = model, keys = keys, product = ours, of_run = of_run,
       estimates = estimates, log_likelihoods = log_likelihoods,
       mplus_product = mplus_product, mplus_log_likelihood = mplus_log_likelihood,
       mplus_estimates = mplus_estimates, mplus_log_likelihoods = mplus_log_likelihoods)
}

# 2. The mean of the Monte Carlo fits against Mplus's Gauss-Hermite fit.
compare_gauss_hermite <- function(found) {
  expect_reference(
    mean(found$log_likelihoods), found$mplus_log_likelihood, reference = reference,
    covers = covers,
    tolerance = 0.05 + seed_interval(found$log_likelihoods),
    quantity = sprintf("log likelihood, mean of %d Monte Carlo fits of 500 draws, %s",
                       length(fit_seeds), found$model),
    note = "0.05 of a Gauss-Hermite comparison plus the 99.9% t interval of the mean over seeds")
  invisible(lapply(seq_along(found$keys), function(i) {
    expect_reference(
      mean(found$estimates[i, ]), found$mplus_product$estimate[[i]], reference = reference,
      covers = covers,
      tolerance = printed + 0.02 * found$mplus_product$se[[i]] +
        seed_interval(found$estimates[i, ]),
      quantity = sprintf("estimate %s, mean of %d Monte Carlo fits of 500 draws, %s",
                         found$keys[[i]], length(fit_seeds), found$model),
      note = paste("the tolerance of the Gauss-Hermite comparison plus the 99.9% t interval",
                   "of the mean over seeds"))
  }))
}

# 3. The mean of the Monte Carlo fits against the mean of Mplus's Monte Carlo
# fits, each over its seeds (and with its own number of draws: each side's
# error is in its own spread).
compare_monte_carlo <- function(found, log_likelihood = expect_reference, ...) {
  log_likelihood(
    mean(found$log_likelihoods), mean(found$mplus_log_likelihoods), reference = reference,
    covers = covers,
    tolerance = printed + welch_interval(found$log_likelihoods, found$mplus_log_likelihoods),
    quantity = sprintf(paste("log likelihood, mean of %d Monte Carlo fits of 500 draws against",
                             "the mean of Mplus's %d (MONTECARLO (2000)), %s"), length(fit_seeds),
                       length(found$mplus_log_likelihoods), found$model),
    note = "99.9% Welch interval of the difference of the two means over seeds, plus 0.0005",
    ...)
  invisible(lapply(seq_along(found$keys), function(i) {
    expect_reference(
      mean(found$estimates[i, ]), mean(found$mplus_estimates[i, ]), reference = reference,
      covers = covers,
      tolerance = printed + welch_interval(found$estimates[i, ], found$mplus_estimates[i, ]),
      quantity = sprintf(paste("estimate %s, mean of %d Monte Carlo fits of 500 draws against",
                               "the mean of Mplus's %d (MONTECARLO (2000)), %s"), found$keys[[i]],
                         length(fit_seeds), ncol(found$mplus_estimates), found$model),
      note = "99.9% Welch interval of the difference of the two means over seeds, plus 0.0005")
  }))
}

test_that("Monte Carlo integration agrees with Mplus's Gauss-Hermite and Monte Carlo: example 8.4", {
  found <- compare_model("ex84", 25, "gh40", n_starts = 2)
  compare_gauss_hermite(found)
  # Mplus's Monte Carlo log likelihoods (-3464.907, -3464.535, -3464.796,
  # -3464.759, -3464.531) all lie below Mplus's own Gauss-Hermite value
  # (-3463.895), by 0.81 on average, eleven standard errors of their mean.
  compare_monte_carlo(
    found, log_likelihood = expect_known_difference,
    reason = paste(
      "Mplus's Monte Carlo log likelihood of this model is not centred on the integral: its",
      "five values under MCSEED 1 to 5 at 2000 draws are 0.64 to 1.01 below Mplus's own",
      "Gauss-Hermite value (-3463.895), 0.81 on average with a standard error of 0.07.",
      "latents' Monte Carlo log likelihood agrees with both Gauss-Hermite values."),
    agrees_with = "Mplus INTEGRATION = 40 (Gauss-Hermite), compared above")
})

test_that("Gauss-Hermite and Monte Carlo over four random effects agree with Mplus's", {
  found <- compare_model("slopes4", 7, "gh9", n_starts = 2)
  compare_gauss_hermite(found)
  compare_monte_carlo(found)
  # Mplus's rule of 7 points a dimension against latents' of 7: the estimates
  # that differ by more than the tolerance of a Gauss-Hermite comparison.
  coarse <- found$of_run("gh7")
  differing <- c("coefficients|class_2|time", "coefficients|class_1|(Intercept)",
                 "random|common|(Intercept)|Variance", "random|common|time|Variance",
                 "membership|class_2|(Intercept)")
  invisible(lapply(differing, function(key) {
    expect_known_difference(
      found$product$estimate[match(key, found$product$key)],
      coarse$estimate[match(key, coarse$key)], reference = reference, covers = covers,
      tolerance = printed + 0.02 * coarse$se[match(key, coarse$key)],
      quantity = sprintf("estimate %s, 7 Gauss-Hermite points against Mplus's 7, slopes4", key),
      reason = paste(
        "Mplus's product rule of 7 points a dimension is not converged over four random",
        "effects: its log likelihood is -4782.784 at 5 points, -4782.236 at 7 and -4782.217",
        "at 9. latents' is -4782.2622, -4782.2275 and -4782.2273, and none of its estimates",
        "moves by more than 0.005 of a standard error from 7 points to 9."),
      agrees_with = "Mplus INTEGRATION = 9, compared above")
  }))
})

test_that("one class with four random effects is GLMMadaptive's model", {
  skip_without_reference("GLMMadaptive")
  data <- subset(utils::read.csv(reference_data(
    file.path("data", "monte-carlo-integration-slopes4.csv"))), id <= 200)
  glmm <- GLMMadaptive::mixed_model(
    u ~ time + a + b, random = ~ time + a + b || id, data = data, family = stats::poisson(),
    nAGQ = 7, control = list(tol1 = 1e-10, tol2 = 1e-10, tol3 = 1e-12, iter_EM = 200,
                             iter_qN_outer = 50))
  table <- summary(glmm)$coef_table
  expected <- unname(c(table[, "Estimate"], diag(glmm$D)))
  one_class <- function(integration_points, seed = 1, vcov_type = "none") {
    mixture_regression(u ~ time + a + b, data = data, n_classes = 1, family = "poisson",
                       random = ~ time + a + b, random_diagonal = TRUE, id = "id",
                       class_level = "group", integration_points = integration_points,
                       n_starts = 1, seed = seed, tol = 1e-10, vcov_type = vcov_type)
  }
  estimates_of <- function(fit) {
    c(as.data.frame(get_results(fit, "coefficients"))$estimate,
      subset(as.data.frame(get_results(fit, "random")), parameter == "Variance")$estimate)
  }
  labels <- c(rownames(table), paste("variance", rownames(table)))
  # The same rule on both sides: 7 adaptive Gauss-Hermite points a dimension.
  product <- one_class(7, vcov_type = "observed")
  expect_reference(as.numeric(logLik(product)), as.numeric(stats::logLik(glmm)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "log likelihood, four random effects, 7 Gauss-Hermite points (GLMMadaptive)")
  expect_reference(stats::setNames(estimates_of(product), labels),
                   stats::setNames(expected, labels), reference = "GLMMadaptive",
                   covers = covers, tolerance = 2e-4,
                   quantity = "coefficients and random-effect variances, four random effects, Gauss-Hermite (GLMMadaptive)")
  expect_reference(as.data.frame(get_results(product, "coefficients"))$std_error,
                   unname(table[, "Std.Err"]), reference = "GLMMadaptive", covers = covers,
                   tolerance = 1e-4,
                   quantity = "standard errors of the coefficients, four random effects, Gauss-Hermite (GLMMadaptive)")
  # Monte Carlo, 2000 draws, five seeds: the mean within the Gauss-Hermite
  # tolerance plus the 99.9% t interval of the mean over the seeds.
  sampled <- vapply(fit_seeds, function(seed) {
    fit <- one_class(c(montecarlo = 2000), seed = seed)
    c(as.numeric(logLik(fit)), fit$integration_se, estimates_of(fit))
  }, numeric(length(expected) + 2L))
  log_likelihoods <- sampled[1L, ]
  estimates <- sampled[-(1:2), , drop = FALSE]
  expect_reference(mean(log_likelihoods), as.numeric(stats::logLik(glmm)),
                   reference = "GLMMadaptive", covers = covers,
                   tolerance = 1e-4 + seed_interval(log_likelihoods),
                   quantity = "log likelihood, four random effects, mean of five Monte Carlo fits of 2000 draws (GLMMadaptive)",
                   note = "1e-4 plus the 99.9% t interval of the mean over seeds")
  invisible(lapply(seq_along(expected), function(i) {
    expect_reference(mean(estimates[i, ]), expected[[i]], reference = "GLMMadaptive",
                     covers = covers, tolerance = 2e-4 + seed_interval(estimates[i, ]),
                     quantity = sprintf("%s, four random effects, mean of five Monte Carlo fits of 2000 draws (GLMMadaptive)",
                                        labels[[i]]),
                     note = "2e-4 plus the 99.9% t interval of the mean over seeds")
  }))
  # Each fit's own standard error describes its error: within four of them
  # (and the 1e-4 of the two Gauss-Hermite rules).
  reported <- sampled[2L, ]
  expect_true(all(abs(log_likelihoods - as.numeric(stats::logLik(glmm))) <
                    monte_carlo_bound * reported + 1e-4))
})
