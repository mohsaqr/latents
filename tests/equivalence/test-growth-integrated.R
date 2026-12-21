# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Growth mixtures of non-Gaussian outcomes with numerically integrated random
# effects: mixture_regression(random =, family =) (R/growth-integrated.R,
# R/quadrature-multi.R; ledger rows EST-06, GRO-08, GRO-09, GRO-10). References:
#   Mplus 9.1.1        User's Guide examples 8.3 (censored), 8.4 (ordinal) and 8.5
#                      (zero-inflated Poisson, negative binomial): the posted
#                      outputs, the Demo's runs of the posted inputs, the Demo's
#                      runs from those estimates with 40 integration points and
#                      tight convergence (ex8.3fine, ex8.4fine), and example 8.5's
#                      zero-inflated model on its first six occasions (the Demo's
#                      limit), fixtures/growth-integrated-mplus.json.
#   stats              the exact maximum likelihood (nested stats::integrate) of a
#                      logistic and a Poisson GLMM with a correlated random
#                      intercept and slope, one class;
#   ordinal            ordinal::clmm's Laplace fit of an ordinal growth model;
#                      both fixtures/growth-integrated-glmm.json, copied from
#                      JStats (read only, commit f45cb6099).
#   Latent GOLD 6.1    example 8.3's censored model with one residual variance and
#                      example 8.5's zero-inflated model (structural zero per
#                      record), at 10 to 100 non-adaptive Gauss-Hermite nodes,
#                      fixtures/growth-integrated-latentgold.json: latents'
#                      likelihood under Latent GOLD's own rule at its estimates
#                      reproduces its printed value.
#   GLMMadaptive       mixed_model() of a negative binomial and a zero-inflated
#                      Poisson random-intercept model, at 21 quadrature points.
#   lme4, glmmTMB      glmer()'s and glmmTMB()'s Laplace fits.
# One point of the adaptive rule is the Laplace approximation: the Laplace
# references are compared through latents' likelihood under one point at the
# reference's estimates (latents fits with three or more points).
# Tolerances are stated at each comparison (compare_run() for Mplus). Mplus's
# MLR errors against latents' robust errors times sqrt((n - 1) / n) (Mplus's
# sandwich has no CR1 factor).

mplus <- reference_fixture("fixtures/growth-integrated-mplus.json")
glmm <- reference_fixture("fixtures/growth-integrated-glmm.json")
latentgold <- reference_fixture("fixtures/growth-integrated-latentgold.json")
covers <- c("mixture_regression()", "get_results.latents_growth_integrated()",
            "as.data.frame.latents_growth_integrated()", "logLik.latents_growth_integrated()",
            "coef.latents_growth_integrated()", "vcov.latents_growth_integrated()")

# Long data of one example; Mplus reads the first columns its NAMES lists.
ug_long <- function(file, outcome, n_occasions, times) {
  wide <- utils::read.table(reference_data(file.path("data", file)))
  wide <- wide[, seq_len(n_occasions + 1L)]
  names(wide) <- c(paste0(outcome, seq_len(n_occasions)), "x")
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long",
                         varying = paste0(outcome, seq_len(n_occasions)),
                         v.names = outcome, timevar = "time", times = times, idvar = "id")
  long[order(long$id, long$time), c("id", "time", "x", outcome)]
}

# Mplus's model of each example in latents' terms: the growth factors on x
# (common x and x:time), c ON x (membership), the random-effect covariance
# equal across classes, 15 points per random effect.
ug_fit <- function(example, occasions = NULL) {
  data <- switch(example,
    ex8.3 = ug_long("growth-integrated-ex8.3.dat", "y", 4L, 0:3),
    ex8.4 = ug_long("growth-integrated-ex8.4.dat", "u", 4L, 0:3),
    ex8.5zip = ug_long("growth-integrated-ex8.5a.dat", "u", 8L, seq(0, 0.7, by = 0.1)),
    ex8.5nb = ug_long("growth-integrated-ex8.5b.dat", "u", 8L, seq(0, 0.7, by = 0.1)))
  if (!is.null(occasions)) data <- subset(data, round(10 * time) %in% round(10 * occasions))
  common <- list(data = data, n_classes = 2, id = "id", class_level = "group",
                 membership = ~ x, random_covariance = "equal", integration_points = 15,
                 n_starts = 8, seed = 1, vcov_type = "robust")
  model <- switch(example,
    ex8.3 = list(y ~ time + x + x:time, family = "censored_normal", censoring = "below",
                 variance = "occasion", common = ~ x + x:time, random = ~ time),
    ex8.4 = list(u ~ time + x + x:time, family = "ordinal", thresholds = "equal",
                 common = ~ x + x:time, random = ~ time),
    ex8.5zip = list(u ~ time + I(time^2) + x + x:time, family = "zero_inflated_poisson",
                    inflation = "equal", inflation_covariates = ~ time + I(time^2),
                    common = ~ x + x:time, random = ~ 1),
    ex8.5nb = list(u ~ time + I(time^2) + x + x:time, family = "negative_binomial",
                   variance = "occasion", common = ~ x + x:time, random = ~ 1))
  do.call(mixture_regression, c(model, common))
}

# latents' estimate and robust error of every key of the fixture.
latents_rows <- function(fit) {
  scale <- sqrt((fit$spec$n_groups - 1) / fit$spec$n_groups)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  random <- subset(as.data.frame(get_results(fit, "random")),
                   parameter %in% c("Variance", "Covariance"))
  membership <- as.data.frame(get_results(fit, "membership"))
  tables <- list(
    data.frame(key = sprintf("coefficients|%s|%s", coefficients$class, coefficients$term),
               estimate = coefficients$estimate, se = coefficients$std_error),
    data.frame(key = sprintf("random|common|%s|%s", random$term, random$parameter),
               estimate = random$estimate, se = random$std_error),
    data.frame(key = sprintf("membership|%s|%s", membership$class, membership$term),
               estimate = membership$estimate, se = membership$std_error))
  if (identical(fit$spec$variance, "occasion")) {
    occasions <- as.data.frame(get_results(fit, "residual_variances"))
    tables[[4L]] <- data.frame(key = sprintf("occasion|common|%s|%s", vapply(occasions$time, format, ""),
                                             occasions$parameter),
                               estimate = occasions$estimate, se = occasions$std_error)
  }
  rows <- do.call(rbind, tables)
  rows$key <- sub("random|common|time ~ (Intercept)|", "random|common|(Intercept) ~ time|",
                  rows$key, fixed = TRUE)
  rows$se <- scale * rows$se
  rows
}

# latents' parameters at Mplus's printed estimates (`rows`, one run of the
# fixture): the coefficients, class logits, thresholds, occasion variances or
# dispersions and the random-effect covariance as printed.
params_at <- function(fit, rows) {
  value <- function(key) {
    found <- rows$estimate[rows$key == key]
    if (length(found) == 1L) found else NA_real_
  }
  theta <- coef(fit)
  coordinates <- names(theta)
  keys <- rep(NA_character_, length(theta))
  coefficient <- grepl("^coefficient\\.", coordinates)
  keys[coefficient] <- sub("^coefficient\\.([^.]+)\\.", "coefficients|\\1|",
                           coordinates[coefficient])
  membership <- grepl("^membership\\.", coordinates)
  keys[membership] <- sub("^membership\\.([^.]+)\\.", "membership|\\1|",
                          coordinates[membership])
  printed <- vapply(keys, \(key) if (is.na(key)) NA_real_ else value(key), 0)
  theta[!is.na(printed)] <- printed[!is.na(printed)]
  occasion <- grepl("^log_(sigma|dispersion)\\.occasion_", coordinates)
  if (any(occasion)) {
    position <- as.integer(sub("^.*occasion_", "", coordinates[occasion]))
    times <- vapply(fit$spec$occasion_levels[position], format, "")
    normal <- grepl("^log_sigma", coordinates[occasion])
    kind <- ifelse(normal, "variance", "dispersion")
    printed <- vapply(sprintf("occasion|common|%s|%s", times, kind), value, 0)
    theta[occasion] <- ifelse(normal, 0.5 * log(printed), log(printed))
  }
  terms <- colnames(fit$spec$random_design)
  covariance <- diag(vapply(sprintf("random|common|%s|Variance", terms), value, 0),
                     length(terms))
  if (length(terms) == 2L) {
    covariance[1L, 2L] <- covariance[2L, 1L] <-
      value(sprintf("random|common|%s ~ %s|Covariance", terms[1L], terms[2L]))
  }
  factor <- t(chol(covariance))
  theta[grepl("^random\\.log_cholesky\\.", coordinates)] <- log(diag(factor))
  theta[grepl("^random\\.cholesky\\.", coordinates)] <- factor[lower.tri(factor)]
  # Shared ordinal thresholds: the first, then the logs of the gaps.
  first <- grepl("^threshold\\.common\\.", coordinates)
  if (any(first)) {
    gaps <- grepl("^log_threshold_gap\\.common\\.", coordinates)
    steps <- sub("^(threshold|log_threshold_gap)\\.common\\.", "", coordinates[first | gaps])
    printed <- vapply(sprintf("coefficients|common|threshold:%s", steps), value, 0)
    theta[first | gaps] <- c(printed[[1L]], log(diff(printed)))
  }
  latents:::.gi_unpack(fit$spec, theta, fit$params)
}

# latents' log likelihood at given parameters, with the nodes placed there.
log_likelihood_at <- function(fit, params) {
  latents:::.gi_evaluate(fit$spec, params,
                         latents:::.gi_locate(fit$spec, params))$log_likelihood
}

# A copy of `fit` at given parameters, with its nodes, likelihood and robust
# covariance there (the sandwich at Mplus's printed estimates).
fit_at <- function(fit, params) {
  fit$params <- params
  fit$nodes <- latents:::.gi_locate(fit$spec, params)
  fit$evaluation <- latents:::.gi_evaluate(fit$spec, params, fit$nodes)
  fit$log_likelihood <- fit$evaluation$log_likelihood
  fit$inference <- latents:::.gi_inference(fit, "robust")
  fit
}

# Compares a fit with one Mplus run. Mplus integrates with its own adaptive
# rule, whose log likelihood moves with the number of points (its 15- and
# 40-point runs of example 8.3 differ by 0.033), while latents' quadrature has
# converged (quadrature_change below 1e-4): the decisive likelihood check is
# latents' own likelihood at Mplus's printed estimates, which may not exceed
# latents' maximum and lies within 2e-3 of it. An estimate agrees within half
# a printed unit plus 2% of Mplus's standard error: Mplus's convergence
# criterion and integration move it along flat directions (a class logit's
# error is 4.1 in example 8.5). Standard errors are latents' robust errors
# at Mplus's printed estimates, within half a unit plus 3% of Mplus's.
compare_run <- function(fit, which, errors = TRUE, unstable = character()) {
  expected_fit <- mplus$fit[mplus$fit$run == which, ]
  rows <- mplus$parameters[mplus$parameters$run == which, ]
  ours <- latents_rows(fit)
  ours <- ours[match(rows$key, ours$key), ]
  expect_reference(sum(!is.na(ours$key)), nrow(rows), reference = mplus, covers = covers,
                   quantity = sprintf("every Mplus parameter has a latents estimate, %s", which),
                   tolerance = 0)
  expect_reference(length(coef(fit)), as.integer(expected_fit$n_parameters), reference = mplus,
                   covers = covers, quantity = sprintf("number of free parameters, %s", which),
                   tolerance = 0)
  expect_reference(as.numeric(logLik(fit)), expected_fit$log_likelihood, reference = mplus,
                   covers = covers, quantity = sprintf("log likelihood, %s", which),
                   tolerance = 0.05, note = "Mplus's adaptive integration moves its value by up to 0.033")
  at_mplus <- fit_at(fit, params_at(fit, rows))
  expect_reference(fit$log_likelihood - at_mplus$log_likelihood, 1e-3, reference = mplus,
                   covers = "mixture_regression()", tolerance = 1e-3,
                   quantity = sprintf("latents' maximum less its likelihood at Mplus's estimates, %s",
                                      which),
                   note = "within [0, 2e-3]: Mplus's printed point is no higher than latents' maximum")
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(ours$estimate[[i]], rows$estimate[[i]], reference = mplus, covers = covers,
                     tolerance = 0.5e-3 + 0.02 * rows$se[[i]],
                     quantity = sprintf("estimate %s, %s", rows$key[[i]], which))
  }))
  if (!errors) return(invisible())
  errors_at <- latents_rows(at_mplus)
  errors_at <- errors_at[match(rows$key, errors_at$key), ]
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    tolerance <- 0.5e-3 + 0.03 * rows$se[[i]]
    quantity <- sprintf("robust standard error %s at Mplus's estimates, %s", rows$key[[i]], which)
    if (rows$key[[i]] %in% unstable) {
      expect_known_difference(errors_at$se[[i]], rows$se[[i]], reference = mplus, covers = covers,
                              tolerance = tolerance, quantity = quantity,
                              reason = paste("A weakly identified random-intercept variance (0.24,",
                                             "error 0.33): latents' sandwich at Mplus's 15- and",
                                             "40-point estimates, printed to three decimals, is 0.30",
                                             "and 0.41, and Mplus's own two runs differ by 0.007; latents'",
                                             "error is unchanged by re-placing the nodes or the step of",
                                             "its numerical Hessian (equivalence/growth-integrated/README.md)."))
    } else {
      expect_reference(errors_at$se[[i]], rows$se[[i]], reference = mplus, covers = covers,
                       tolerance = tolerance, quantity = quantity)
    }
  }))
}

fits <- list(ex8.3 = ug_fit("ex8.3"), ex8.4 = ug_fit("ex8.4"), ex8.5zip = ug_fit("ex8.5zip"))

test_that("the censored growth mixture is Mplus 9.1.1's (User's Guide example 8.3)", {
  compare_run(fits$ex8.3, "ex8.3")
  compare_run(fits$ex8.3, "ex8.3fine", errors = FALSE)
})

test_that("the ordinal growth mixture is Mplus 9.1.1's (User's Guide example 8.4)", {
  unstable <- c("random|common|(Intercept)|Variance", "random|common|(Intercept) ~ time|Covariance")
  compare_run(fits$ex8.4, "ex8.4", unstable = unstable)
  compare_run(fits$ex8.4, "ex8.4fine", errors = FALSE)
})

test_that("the zero-inflated Poisson growth mixture is Mplus 9.1.1's (example 8.5, part 1)", {
  compare_run(fits$ex8.5zip, "ex8.5zip")
  compare_run(ug_fit("ex8.5zip", occasions = seq(0, 0.5, by = 0.1)), "ex8.5zip6")
})

test_that("Mplus's negative binomial maximum of example 8.5 is a three-person class", {
  fit <- ug_fit("ex8.5nb")
  rows <- subset(mplus$parameters, run == "ex8.5nb")
  expected <- subset(mplus$fit, run == "ex8.5nb")
  # latents' likelihood at Mplus's printed estimates: the class logit of 273
  # with a slope of 114 on x puts three persons in a class of their own.
  value <- log_likelihood_at(fit, params_at(fit, rows))
  expect_reference(value, expected$log_likelihood, reference = mplus, covers = covers,
                   quantity = "latents' log likelihood at Mplus's printed estimates, ex8.5nb",
                   tolerance = 0.05,
                   note = "estimates printed to three decimals; the class logit at 273")
  expect_known_difference(as.numeric(logLik(fit)), expected$log_likelihood, reference = mplus,
                          covers = covers, tolerance = 0.5e-3,
                          quantity = "log likelihood from latents' starts, ex8.5nb",
                          reason = paste("Mplus's best of 400 starts is a degenerate solution:",
                                         "a class of three persons (share 0.006) separated by",
                                         "a class logit of 273 + 114 x; latents' starts find",
                                         "the two-class solution 2.5 below it."))
  expect_reference(length(coef(fit)), as.integer(expected$n_parameters), reference = mplus,
                   covers = covers, tolerance = 0,
                   quantity = "number of free parameters, ex8.5nb")
})

# latents' parameters at Latent GOLD's estimates (`values` in the write file's
# order, `covariance` the factors' covariance), for the two kit models.
latentgold_params <- function(fit, model, values, covariance) {
  params <- fit$params
  if (identical(model, "cens")) {
    params$beta[, 1L] <- values[c(6L, 8L)]
    params$beta[, 2L] <- values[c(7L, 9L)]
    params$common[] <- values[c(10L, 11L)]
    params$gamma[, 2L] <- values[c(1L, 2L)]
    params$sigma2[] <- values[[12L]]
    params$random_factor <- list(t(chol(matrix(covariance[c(1L, 2L, 2L, 3L)], 2L))))
  } else {
    params$beta[, 1L] <- values[c(7L, 9L, 11L)]
    params$beta[, 2L] <- values[c(8L, 10L, 12L)]
    params$common[] <- values[c(13L, 14L)]
    params$gamma[, 2L] <- values[c(1L, 2L)]
    params$inflation[] <- stats::plogis(values[[4L]])
    params$inflation_slopes[] <- values[c(5L, 6L)]
    params$random_factor <- list(matrix(values[[3L]]))
  }
  params
}

# latents' likelihood under a non-adaptive product rule of `points` nodes
# centred at 0 (Latent GOLD's rule).
fixed_rule_log_likelihood <- function(fit, params, points) {
  spec <- fit$spec
  units <- spec$n_groups * spec$n_classes
  identity <- matrix(as.vector(diag(spec$n_random)), units, spec$n_random^2, byrow = TRUE)
  nodes <- latents:::.agh_nodes(matrix(0, units, spec$n_random), identity,
                                latents:::.agh_rule(points, spec$n_random))
  latents:::.gi_evaluate(spec, params, nodes)$log_likelihood
}

test_that("latents under Latent GOLD 6.1's quadrature reproduces its likelihood and estimates", {
  latentgold_fits <- list(
    cens = mixture_regression(
      y ~ time + x + x:time, data = ug_long("growth-integrated-ex8.3.dat", "y", 4L, 0:3),
      n_classes = 2, family = "censored_normal", censoring = "below", variance = "equal",
      common = ~ x + x:time, membership = ~ x, random = ~ time, random_covariance = "equal",
      id = "id", class_level = "group", integration_points = 15, n_starts = 8, seed = 1,
      vcov_type = "none"),
    zip = fits$ex8.5zip)
  runs <- latentgold$runs
  invisible(lapply(seq_len(nrow(runs)), function(i) {
    fit <- latentgold_fits[[runs$model[[i]]]]
    params <- latentgold_params(fit, runs$model[[i]], runs$parameters[[i]], runs$covariance[[i]])
    # Latent GOLD prints its likelihood to four decimals; its write file holds
    # the full value, which latents must reproduce under the same rule.
    expect_reference(fixed_rule_log_likelihood(fit, params, runs$nodes[[i]]),
                     runs$log_likelihood[[i]], reference = latentgold,
                     covers = "mixture_regression()", tolerance = 1e-5,
                     quantity = sprintf("log likelihood under Latent GOLD's %d-node rule at its estimates, %s",
                                        runs$nodes[[i]], runs$run[[i]]))
  }))
  # Estimates: latents' maximum (converged adaptive rule) against Latent GOLD's
  # finest run. Its rule still moves its likelihood (30 nodes: 0.004 from
  # latents' value at the same point; zip: -3879.91, -3881.32 and -3881.19 at
  # 10, 50 and 100 nodes), so within 1e-3 plus 1% of its standard error.
  cens <- subset(runs, run == "cens30")
  fit <- latentgold_fits$cens
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  membership <- as.data.frame(get_results(fit, "membership"))
  random <- as.data.frame(get_results(fit, "random"))
  ours <- c(subset(coefficients, class == "class_1" & term == "(Intercept)")$estimate,
            subset(coefficients, class == "class_2" & term == "(Intercept)")$estimate,
            subset(coefficients, class == "class_1" & term == "time")$estimate,
            subset(coefficients, class == "class_2" & term == "time")$estimate,
            subset(coefficients, term == "x")$estimate,
            subset(coefficients, term == "time:x")$estimate,
            membership$estimate)
  values <- cens$parameters[[1L]]
  errors <- cens$standard_errors[[1L]]
  expected <- values[c(6L, 7L, 8L, 9L, 10L, 11L, 1L, 2L)]
  tolerance <- 1e-3 + 0.01 * max(errors[c(6L, 7L, 8L, 9L, 10L, 11L, 1L, 2L)])
  expect_reference(ours, expected, reference = latentgold, covers = covers, tolerance = tolerance,
                   quantity = "coefficients and class logits, censored growth mixture (30 nodes)")
  expect_reference(c(subset(random, parameter == "Variance" & term == "(Intercept)")$estimate,
                     subset(random, parameter == "Covariance")$estimate,
                     subset(random, parameter == "Variance" & term == "time")$estimate),
                   cens$covariance[[1L]], reference = latentgold, covers = covers,
                   tolerance = 1e-3,
                   quantity = "random-effect covariance, censored growth mixture (30 nodes)")
})

# The log likelihood of a one-class fit's model at given parameters under the
# adaptive rule of one point: the Laplace approximation.
laplace_at <- function(fit, params) {
  spec <- fit$spec
  spec$rule <- latents:::.agh_rule(1L, spec$n_random)
  latents:::.gi_evaluate(spec, params, latents:::.gi_locate(spec, params))$log_likelihood
}

test_that("one class is the exact maximum likelihood GLMM with a random intercept and slope", {
  vector <- glmm$vector
  invisible(lapply(seq_len(nrow(vector)), function(i) {
    data <- vector$data[[i]]
    family <- vector$family[[i]]
    label <- vector$id[[i]]
    fit <- mixture_regression(y ~ x + x2, data = data, n_classes = 1, family = family,
                              id = "g", class_level = "group", random = ~ x,
                              integration_points = 25, n_starts = 1, seed = 1, tol = 1e-10)
    coefficients <- as.data.frame(get_results(fit, "coefficients"))
    random <- as.data.frame(get_results(fit, "random"))
    # The reference's maximum is stats::optim's (BFGS, numerical gradient):
    # latents' likelihood at the reference's estimates is the reference's
    # value (the same model), and latents' maximum is at least as high.
    params <- fit$params
    params$beta[, 1] <- vector$exact$fixef[[i]]
    sd <- sqrt(c(vector$exact$var_intercept[[i]], vector$exact$var_slope[[i]]))
    covariance <- diag(sd) %*% matrix(c(1, vector$exact$corr[[i]], vector$exact$corr[[i]], 1), 2L) %*%
      diag(sd)
    params$random_factor <- list(t(chol(covariance)))
    expect_reference(log_likelihood_at(fit, params), vector$exact$log_likelihood[[i]],
                     reference = "stats", covers = "mixture_regression()", tolerance = 1e-6,
                     quantity = sprintf("log likelihood at the reference's estimates, %s (exact integration)",
                                        label))
    expect_reference(as.numeric(logLik(fit)) - vector$exact$log_likelihood[[i]], 4.95e-5,
                     reference = "stats", covers = covers, tolerance = 5.05e-5,
                     quantity = sprintf("latents' maximum less the reference's, %s (exact integration)",
                                        label),
                     note = "within [-1e-6, 1e-4]: the reference's optimum, to integration and optimizer accuracy, or above it")
    expect_reference(coefficients$estimate, vector$exact$fixef[[i]], reference = "stats",
                     covers = covers, tolerance = 5e-4,
                     quantity = sprintf("fixed effects, %s (exact integration)", label))
    random_values <- c(subset(random, parameter == "Variance")$estimate,
                       subset(random, parameter == "Correlation")$estimate)
    expected <- c(vector$exact$var_intercept[[i]], vector$exact$var_slope[[i]],
                  vector$exact$corr[[i]])
    quantity <- sprintf("random-effect variances and correlation, %s (exact integration)", label)
    if (identical(label, "poisson-slope")) {
      expect_known_difference(random_values, expected, reference = "stats", covers = covers,
                              tolerance = 5e-4, quantity = quantity,
                              reason = paste("The correlation is 0.93, near its bound, where the",
                                             "likelihood is flat: latents' maximum is 3.0e-5 above",
                                             "the reference's optim() stop, with the correlation",
                                             "0.9352 against 0.9336."))
    } else {
      expect_reference(random_values, expected, reference = "stats", covers = covers,
                       tolerance = 5e-4, quantity = quantity)
    }
  }))
})

test_that("one adaptive point is lme4::glmer's Laplace approximation", {
  skip_without_reference("lme4")
  vector <- glmm$vector
  invisible(lapply(seq_len(nrow(vector)), function(i) {
    data <- vector$data[[i]]
    family <- vector$family[[i]]
    reference <- lme4::glmer(y ~ x + x2 + (1 + x | g), data = data, family = family, nAGQ = 1,
                             control = lme4::glmerControl(optimizer = "bobyqa", tolPwrss = 1e-12,
                                                          optCtrl = list(maxfun = 1e5, rhoend = 1e-10)))
    fit <- mixture_regression(y ~ x + x2, data = data, n_classes = 1, family = family,
                              id = "g", class_level = "group", random = ~ x,
                              integration_points = 5, n_starts = 1, seed = 1, vcov_type = "none")
    params <- fit$params
    params$beta[, 1] <- lme4::fixef(reference)
    params$random_factor <- list(t(chol(as.matrix(lme4::VarCorr(reference)$g))))
    expect_reference(laplace_at(fit, params), as.numeric(stats::logLik(reference)),
                     reference = "lme4", covers = "mixture_regression()", tolerance = 1e-8,
                     quantity = sprintf("Laplace log likelihood at glmer's estimates, %s",
                                        vector$id[[i]]))
  }))
})

test_that("one adaptive point is ordinal::clmm's Laplace approximation", {
  reference <- glmm$ordinal
  data <- reference$data
  fit <- mixture_regression(y ~ time + x + time:x, data = data, n_classes = 1,
                            family = "ordinal", id = "id", class_level = "group",
                            random = ~ time, integration_points = 3, n_starts = 1, seed = 1,
                            vcov_type = "none")
  params <- fit$params
  params$beta[, 1] <- reference$beta
  params$thresholds[, 1] <- reference$thresholds
  covariance <- matrix(c(reference$var_intercept, reference$cov, reference$cov,
                         reference$var_slope), 2L)
  params$random_factor <- list(t(chol(covariance)))
  expect_reference(laplace_at(fit, params), reference$log_likelihood, reference = "ordinal",
                   covers = "mixture_regression()", tolerance = 0.5e-3 + 1e-8,
                   quantity = "Laplace log likelihood at clmm's estimates, ordinal growth (printed to 3 decimals)")
  expect_reference(length(coef(fit)), as.integer(reference$n_parameters), reference = "ordinal",
                   covers = covers, tolerance = 0,
                   quantity = "number of free parameters, ordinal growth (ordinal::clmm)")
})

test_that("one class is GLMMadaptive's negative binomial and zero-inflated Poisson models", {
  skip_without_reference("GLMMadaptive")
  control <- list(tol1 = 1e-10, tol2 = 1e-10, tol3 = 1e-12, iter_EM = 200, iter_qN_outer = 50)
  zip_data <- subset(ug_long("growth-integrated-ex8.5a.dat", "u", 8L, seq(0, 0.7, by = 0.1)),
                     id <= 200)
  nb_data <- subset(ug_long("growth-integrated-ex8.5b.dat", "u", 8L, seq(0, 0.7, by = 0.1)),
                    id <= 200)
  zip <- mixture_regression(u ~ time + x, data = zip_data, n_classes = 1,
                            family = "zero_inflated_poisson", id = "id", class_level = "group",
                            random = ~ 1, inflation = "equal", integration_points = 21,
                            n_starts = 1, seed = 1, tol = 1e-10, vcov_type = "observed")
  reference <- GLMMadaptive::mixed_model(u ~ time + x, random = ~ 1 | id, data = zip_data,
                                         family = GLMMadaptive::zi.poisson(), zi_fixed = ~ 1,
                                         nAGQ = 21, control = control)
  table <- rbind(summary(reference)$coef_table, summary(reference)$coef_table_zi)
  coefficients <- as.data.frame(get_results(zip, "coefficients"))
  random <- as.data.frame(get_results(zip, "random"))
  expect_reference(as.numeric(logLik(zip)), as.numeric(stats::logLik(reference)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-5,
                   quantity = "log likelihood, zero-inflated Poisson (GLMMadaptive, 21 points)")
  expect_reference(c(coefficients$estimate, subset(random, parameter == "Variance")$estimate),
                   unname(c(table[, "Estimate"], reference$D)), reference = "GLMMadaptive",
                   covers = covers, tolerance = 1e-4,
                   quantity = "count, zero and random-intercept estimates, zero-inflated Poisson (GLMMadaptive)")
  expect_reference(coefficients$std_error, unname(table[, "Std.Err"]), reference = "GLMMadaptive",
                   covers = covers, tolerance = 1e-4,
                   quantity = "standard errors, zero-inflated Poisson (GLMMadaptive)")
  nb <- mixture_regression(u ~ time + x, data = nb_data, n_classes = 1,
                           family = "negative_binomial", id = "id", class_level = "group",
                           random = ~ 1, integration_points = 21, n_starts = 1, seed = 1,
                           tol = 1e-10, vcov_type = "observed")
  reference_nb <- GLMMadaptive::mixed_model(u ~ time + x, random = ~ 1 | id, data = nb_data,
                                            family = GLMMadaptive::negative.binomial(),
                                            nAGQ = 21, control = control)
  coefficients_nb <- subset(as.data.frame(get_results(nb, "coefficients")), term != "dispersion")
  expect_reference(as.numeric(logLik(nb)), as.numeric(stats::logLik(reference_nb)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-5,
                   quantity = "log likelihood, negative binomial (GLMMadaptive, 21 points)")
  # GLMMadaptive's phi is the size; latents' dispersion is its inverse (Mplus's alpha).
  expect_reference(c(coefficients_nb$estimate, 1 / nb$params$sigma2[[1L]],
                     subset(as.data.frame(get_results(nb, "random")), parameter == "Variance")$estimate),
                   unname(c(GLMMadaptive::fixef(reference_nb), exp(reference_nb$phis), reference_nb$D)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "coefficients, size and random-intercept variance, negative binomial (GLMMadaptive)")
  expect_reference(coefficients_nb$std_error, unname(summary(reference_nb)$coef_table[, "Std.Err"]),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "standard errors, negative binomial (GLMMadaptive)")
  skip_without_reference("glmmTMB")
  reference_tmb <- glmmTMB::glmmTMB(u ~ time + x + (1 | id), data = nb_data,
                                    family = glmmTMB::nbinom2())
  params <- nb$params
  params$beta[, 1] <- glmmTMB::fixef(reference_tmb)$cond
  params$random_factor <- list(matrix(sqrt(as.numeric(glmmTMB::VarCorr(reference_tmb)$cond$id))))
  params$sigma2[] <- 1 / glmmTMB::sigma(reference_tmb)
  expect_reference(laplace_at(nb, params), as.numeric(stats::logLik(reference_tmb)),
                   reference = "glmmTMB", covers = "mixture_regression()", tolerance = 1e-8,
                   quantity = "Laplace log likelihood at glmmTMB's estimates, negative binomial")
})

# Every prediction of a fit from the model's definition, the integrals over the
# random effects by the trapezoidal sums of helper-growth-dense.R: in class k,
# with b normal, a row's outcome has the family's density at the linear
# predictor x'beta_k + z'b, and the class has prior probability softmax(w'gamma).
# The estimates are read from the fit (`params`: the coefficients by class, the
# zero-inflation probability, the Cholesky factor of the random effects'
# covariance and the class logits); the designs are rebuilt with model.matrix().
integrated_dense <- function(fit, data, id, outcome, family, fixed, random, membership = ~ 1) {
  params <- fit$params
  k <- ncol(params$beta)
  classes <- sprintf("class_%d", seq_len(k))
  x <- stats::model.matrix(fixed, data)
  z <- stats::model.matrix(random, data)
  stopifnot("the fixed design is the fit's" = identical(colnames(x), rownames(params$beta)))
  grid <- dense_grid(ncol(z), step = if (ncol(z) == 1L) 0.02 else 0.1)
  rows_of <- split(seq_len(nrow(data)), data[[id]])
  first <- vapply(rows_of, `[[`, integer(1), 1L)
  scores <- stats::model.matrix(membership, data)[first, , drop = FALSE] %*% params$gamma
  prior <- exp(scores - apply(scores, 1L, max))
  prior <- prior / rowSums(prior)
  per_class <- lapply(seq_len(k), function(class) {
    factor <- params$random_factor[[min(class, length(params$random_factor))]]
    inflation <- if (identical(family, "zero_inflated_poisson")) params$inflation[[class]] else 0
    lapply(rows_of, function(rows) {
      y <- data[[outcome]][rows]
      dense_person(
        drop(x[rows, , drop = FALSE] %*% params$beta[, class]), z[rows, , drop = FALSE],
        factor, grid,
        log_density = function(at) {
          switch(family,
            binomial = stats::dbinom(y, 1L, stats::plogis(at), log = TRUE),
            poisson = stats::dpois(y, exp(at), log = TRUE),
            # A zero is structural with probability `inflation`, or a Poisson zero.
            zero_inflated_poisson = ifelse(
              matrix(y == 0, nrow(at), ncol(at)),
              log(inflation + (1 - inflation) * exp(-exp(at))),
              log(1 - inflation) + stats::dpois(y, exp(at), log = TRUE))) |>
            matrix(nrow(at), ncol(at))
        },
        response = function(at) {
          if (identical(family, "binomial")) stats::plogis(at) else (1 - inflation) * exp(at)
        })
    })
  })
  gather <- function(class, what) unlist(lapply(per_class[[class]], `[[`, what), use.names = FALSE)
  rows <- unlist(rows_of, use.names = FALSE)
  person_of_row <- rep(seq_along(rows_of), lengths(rows_of))
  log_marginal <- vapply(per_class, function(of_class) {
    vapply(of_class, `[[`, numeric(1), "log_marginal")
  }, numeric(length(rows_of))) |> matrix(length(rows_of), k)
  posterior <- dense_posterior(log(prior) + log_marginal)
  class_table <- function(what, weight_name, weights) {
    do.call(rbind, lapply(seq_len(k), function(class) {
      out <- data.frame(row = rows, class = classes[[class]],
                        weight = weights[person_of_row, class], fitted = gather(class, what))
      names(out)[3L] <- weight_name
      out
    }))
  }
  mixed <- function(table, weight_name) {
    sums <- rowsum(table[[weight_name]] * table$fitted, table$row)
    data.frame(row = as.integer(rownames(sums)), fitted = sums[, 1L])
  }
  class_response <- class_table("marginal", "prior", prior)
  class_conditional <- class_table("conditional", "posterior", posterior)
  ids <- data[[id]][first]
  named <- function(table) stats::setNames(table, c(id, names(table)[-1L]))
  list(class_response = class_response, response = mixed(class_response, "prior"),
       class_conditional = class_conditional,
       conditional = mixed(class_conditional, "posterior"),
       posterior = named(cbind(data.frame(id = ids, probability = apply(posterior, 1L, max)),
                               stats::setNames(as.data.frame(posterior),
                                               sprintf("posterior_class_%d", seq_len(k))))),
       class = classes[max.col(posterior, ties.method = "first")],
       random_effects = named(do.call(rbind, lapply(seq_len(k), function(class) {
         effects <- vapply(per_class[[class]], `[[`, numeric(ncol(z)), "effects") |>
           matrix(ncol(z), length(rows_of))
         cbind(data.frame(id = ids, class = classes[[class]], posterior = posterior[, class]),
               stats::setNames(as.data.frame(t(effects)), colnames(z)))
       }))))
}

# The six types of predict() against the dense reference. `marginal` is the
# tolerance of the means over the prior of the random effects, `conditioned`
# that of everything given a person's outcomes, which goes through the adaptive
# Gauss-Hermite rule of the fit.
expect_integrated_predictions <- function(fit, expected, id, label, marginal, conditioned) {
  reference <- "independent: trapezoidal integration over the random effects on a fixed grid, base R"
  predict_covers <- c("mixture_regression()", "predict.latents_growth_integrated()")
  compare <- function(type, key, tolerance, quantity) {
    expect_reference(predict(fit, type = type)[names(expected[[type]])], expected[[type]],
                     reference = reference, covers = predict_covers, tolerance = tolerance,
                     key = key, quantity = sprintf("%s, %s", quantity, label))
  }
  compare("class_response", c("row", "class"), marginal,
          "prior and mean outcome over the random effects by class")
  compare("response", "row", marginal,
          "mean outcome over the random effects and the classes' priors")
  compare("posterior", id, conditioned, "posterior class probabilities of the persons")
  expect_reference(predict(fit, type = "posterior")$class, expected$class, reference = reference,
                   covers = predict_covers, tolerance = 0,
                   quantity = sprintf("most likely class of the persons, %s", label))
  compare("class_conditional", c("row", "class"), conditioned,
          "posterior and mean outcome given the person's outcomes by class")
  compare("conditional", "row", conditioned,
          "mean outcome given the person's outcomes over the class posteriors")
  compare("random_effects", c(id, "class"), conditioned,
          "posterior means of the random effects by class")
}

test_that("predictions of one class with a random intercept and slope are the definition's", {
  vector <- glmm$vector
  invisible(lapply(seq_len(nrow(vector)), function(i) {
    data <- vector$data[[i]]
    family <- vector$family[[i]]
    fit <- mixture_regression(y ~ x + x2, data = data, n_classes = 1, family = family,
                              id = "g", class_level = "group", random = ~ x,
                              integration_points = 25, n_starts = 1, seed = 1, tol = 1e-10,
                              vcov_type = "none")
    expected <- integrated_dense(fit, data, id = "g", outcome = "y", family = family,
                                 fixed = ~ x + x2, random = ~ x)
    # The mean count over the random effects is a closed form in latents. The
    # mean probability is latents' 15-point Gauss-Hermite rule per effect at
    # the prior, which is 2.3e-6 from the grid's value (the grid's own value
    # does not move in the ninth decimal when its step is halved).
    expect_integrated_predictions(fit, expected, "g", vector$id[[i]],
                                  marginal = if (identical(family, "binomial")) 5e-6 else 1e-8,
                                  conditioned = 1e-7)
  }))
})

test_that("predictions of two classes of counts with a random intercept are the definition's", {
  # Example 8.5's counts (the first 300 persons, eight occasions), with x on
  # the counts and on the classes: a Poisson and a zero-inflated Poisson model.
  data <- subset(ug_long("growth-integrated-ex8.5a.dat", "u", 8L, seq(0, 0.7, by = 0.1)),
                 id <= 300)
  invisible(lapply(c("poisson", "zero_inflated_poisson"), function(family) {
    arguments <- list(u ~ time + x, data = data, n_classes = 2, family = family, id = "id",
                      class_level = "group", membership = ~ x, random = ~ 1,
                      random_covariance = "equal", integration_points = 15, n_starts = 4,
                      seed = 1, vcov_type = "none")
    if (identical(family, "zero_inflated_poisson")) arguments$inflation <- "equal"
    fit <- do.call(mixture_regression, arguments)
    expected <- integrated_dense(fit, data, id = "id", outcome = "u", family = family,
                                 fixed = ~ time + x, random = ~ 1, membership = ~ x)
    # A person's posterior of the random intercept under zero inflation is a
    # mixture (every zero is structural or a Poisson zero), further from the
    # normal shape the 15 adaptive Gauss-Hermite points of the fit are placed
    # for: latents' conditioned means are 9.6e-7 from the grid's at the worst
    # (the Poisson model's are within 1e-7).
    expect_integrated_predictions(fit, expected, "id",
                                  sprintf("two %s classes, example 8.5's counts", family),
                                  marginal = 1e-8,
                                  conditioned = if (identical(family, "poisson")) 1e-7 else 5e-6)
  }))
})

# ---- Classes divided by a membership covariate ------------------------------
#
# Two classes of example 8.5's counts (the first 300 persons) with a random
# intercept and x on the classes only. In both programs the best solution has
# the classes divided by a value of x: the class logits run off, every person
# has prior and posterior class probabilities of 0 or 1, and the likelihood
# approaches a limit. Mplus 9.1.1 (STARTS = 400 100, 15 integration points;
# kit equivalence/membership-separation-counts,
# fixtures/membership-separation-counts-mplus.json, estimates at eight digits
# from SAVEDATA: RESULTS) names the two logits as fixed "to avoid singularity
# of the information matrix" and reports the other parameters' errors;
# mixture_regression() says so with a `latents_separation` warning, sets
# `params$membership_separation`, and holds the two coefficients in its
# information matrix in the same way. Tolerances are compare_run()'s: the log
# likelihood 0.05 (two adaptive rules), an estimate half a unit of the third
# decimal plus 2% of Mplus's error, a standard error (observed information,
# ESTIMATOR = ML) half a unit plus 3%; counts exactly.
separation_mplus <- reference_fixture("fixtures/membership-separation-counts-mplus.json")
separation_covers <- c("mixture_regression()", "logLik.latents_growth_integrated()",
                       "get_results.latents_growth_integrated()",
                       "vcov.latents_growth_integrated()")
separation_data <- function() {
  subset(ug_long("growth-integrated-ex8.5a.dat", "u", 8L, seq(0, 0.7, by = 0.1)), id <= 300)
}
# The fit with the warnings it raised.
separation_fit <- function(counts, family, n_starts) {
  arguments <- list(counts, data = separation_data(), n_classes = 2, family = family, id = "id",
                    class_level = "group", membership = ~ x, random = ~ 1,
                    random_covariance = "equal", integration_points = 15,
                    n_starts = n_starts, seed = 1, vcov_type = "observed")
  if (identical(family, "zero_inflated_poisson")) arguments$inflation <- "equal"
  raised <- character()
  fit <- withCallingHandlers(do.call(mixture_regression, arguments), warning = function(w) {
    raised <<- c(raised, class(w)[[1L]])
    invokeRestart("muffleWarning")
  })
  list(fit = fit, raised = raised)
}
# latents' rows in the fixture's keys, the classes in Mplus's order (matched
# by the intercept).
separation_rows <- function(fit, rows) {
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = "observed"))
  random <- subset(as.data.frame(get_results(fit, "random", vcov_type = "observed")),
                   parameter == "Variance")
  intercept <- function(class) {
    coefficients$estimate[coefficients$class == class & coefficients$term == "(Intercept)"]
  }
  ours <- c(intercept("class_1"), intercept("class_2"))
  theirs <- rows$estimate[rows$key == "mean_i"][order(rows$class[rows$key == "mean_i"])]
  order <- if (sum(abs(ours - theirs)) <= sum(abs(rev(ours) - theirs))) 1:2 else 2:1
  terms <- c(mean_i = "(Intercept)", mean_s = "time", i_on_x = "x",
             inflation = "inflation:(Intercept)")
  found <- t(vapply(seq_len(nrow(rows)), function(i) {
    if (rows$key[[i]] == "variance_i") {
      return(c(random$estimate[[1L]], random$std_error[[1L]]))
    }
    term <- terms[[rows$key[[i]]]]
    owner <- if (rows$key[[i]] == "inflation") "common" else
      sprintf("class_%d", order[[rows$class[[i]]]])
    at <- coefficients$class == owner & coefficients$term == term
    stopifnot("one row of the coefficient table" = sum(at) == 1L)
    c(coefficients$estimate[at], coefficients$std_error[at])
  }, numeric(2)))
  list(key = sprintf("class %d %s", rows$class, rows$key), estimate = found[, 1L],
       se = found[, 2L], order = order)
}

test_that("classes divided by a membership covariate are Mplus's solution with its logits fixed", {
  invisible(lapply(c("poisson2nox", "zip2nox"), function(run) {
    expected <- separation_mplus$fit[separation_mplus$fit$run == run, ]
    rows <- separation_mplus$parameters[separation_mplus$parameters$run == run, ]
    # The divided solutions are one local maximum per dividing value of x;
    # the zero-inflated model needs more starts to reach Mplus's.
    result <- separation_fit(u ~ time, expected$family,
                             n_starts = if (run == "poisson2nox") 10 else 40)
    fit <- result$fit
    # Mplus names both class logits; latents warns and flags.
    expect_setequal(unlist(expected$named_parameters), c("[ C#1 ]", "C#1 ON X"))
    expect_true("latents_separation" %in% result$raised)
    expect_true(fit$params$membership_separation)
    ours <- separation_rows(fit, rows)
    classes <- as.data.frame(get_results(fit, "classes"))
    expect_reference(as.integer(classes$assigned_persons[ours$order]),
                     as.integer(unlist(expected$most_likely)), reference = separation_mplus,
                     covers = separation_covers, tolerance = 0,
                     quantity = sprintf("persons by most likely class, %s", run))
    expect_reference(length(coef(fit)), as.integer(expected$n_parameters),
                     reference = separation_mplus, covers = separation_covers, tolerance = 0,
                     quantity = sprintf("number of free parameters, %s", run))
    expect_reference(as.numeric(logLik(fit)), expected$log_likelihood,
                     reference = separation_mplus, covers = separation_covers, tolerance = 0.05,
                     quantity = sprintf("log likelihood, %s", run),
                     note = "Mplus's adaptive integration moves its value by up to 0.033")
    expect_reference(ours$estimate, rows$estimate, reference = separation_mplus,
                     covers = separation_covers, key = ours$key,
                     tolerance = 0.5e-3 + 0.02 * max(rows$se),
                     quantity = sprintf("estimates beside the fixed logits, %s", run))
    expect_reference(ours$se, rows$se, reference = separation_mplus,
                     covers = separation_covers, key = ours$key,
                     tolerance = 0.5e-3 + 0.03 * max(rows$se),
                     quantity = sprintf("standard errors with the logits held, observed information, %s", run))
    # The held coefficients have no standard error.
    errors <- sqrt(diag(vcov(fit, type = "observed")))
    expect_true(all(is.na(errors[startsWith(names(errors), "membership.")])))
  }))
})

test_that("with x on the counts too, Mplus's divided classes are above latents' interior maximum", {
  expected <- separation_mplus$fit[separation_mplus$fit$run == "poisson2", ]
  result <- separation_fit(u ~ time + x, "poisson", n_starts = 40)
  expect_false("latents_separation" %in% result$raised)
  expect_false(result$fit$params$membership_separation)
  expect_reference(length(coef(result$fit)), as.integer(expected$n_parameters),
                   reference = separation_mplus, covers = separation_covers, tolerance = 0,
                   quantity = "number of free parameters, poisson2")
  expect_known_difference(as.numeric(logLik(result$fit)), expected$log_likelihood,
                          reference = separation_mplus, covers = separation_covers,
                          tolerance = 0.05,
                          quantity = "log likelihood from latents' starts, poisson2",
                          reason = paste("Mplus's best of 400 starts (11 of its 100 final-stage",
                                         "runs) has the classes divided by a value of x, the class",
                                         "logits at 41989 + 135052 x and fixed by Mplus; latents'",
                                         "starts (40 or 100) end at the maximum with finite class",
                                         "logits (-1.44 + 1.44 x), 1.17 below it. Mplus's other",
                                         "final-stage maxima are at -2836.344 and -2836.741."))
})
