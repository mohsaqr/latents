# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-part (semicontinuous) growth mixtures: mixture_regression(family =
# "two_part") (R/growth-two-part.R, R/growth-two-part-methods.R; ledger row
# GRO-23). References:
#   Mplus 9.1.1    Demo runs of DATA TWOPART growth mixtures (TYPE = MIXTURE,
#                  ALGORITHM = INTEGRATION, MLR) on simulated data,
#                  fixtures/growth-two-part-mplus.json: two classes with a
#                  random intercept in each part and occasion residual
#                  variances (tp2a from Mplus's own starts, tp2a-start from
#                  latents' estimates), and with a random slope of the
#                  continuous part as well (tp3b, three random effects, Mplus's
#                  own starts). And positive = "normal": a one-class run with
#                  TRANSFORM = NONE (tp3-none, the amounts themselves normal
#                  and not truncated at zero),
#                  fixtures/growth-two-part-mplus-normal.json.
#   Latent GOLD 6.1  the model as two dependent variables of a long file (the
#                  indicator with a logit, the log amount, missing where the
#                  indicator is 0, normal), a correlated factor in each, two
#                  classes, 30 non-adaptive Gauss-Hermite nodes a factor,
#                  fixtures/growth-two-part-latentgold.json.
#   GLMMadaptive   mixed_model(family = hurdle.lognormal()) with correlated
#                  random intercepts of the two parts, one class, 15 points.
# The references' log likelihood is that of the binary indicators and the logs
# of the positive amounts; latents' is that of the amounts, lower by the sum of the
# logs of the positive amounts (the Jacobian), which is added back here.
# Mplus's MLR errors against latents' robust errors times sqrt((n - 1) / n)
# (Mplus's sandwich has no CR1 factor). Tolerances are stated at each
# comparison.

mplus <- reference_fixture("fixtures/growth-two-part-mplus.json")
mplus_normal <- reference_fixture("fixtures/growth-two-part-mplus-normal.json")
latentgold <- reference_fixture("fixtures/growth-two-part-latentgold.json")
covers <- c("mixture_regression()", "get_results.latents_growth_integrated()",
            "as.data.frame.latents_growth_integrated()", "logLik.latents_growth_integrated()",
            "coef.latents_growth_integrated()", "vcov.latents_growth_integrated()")

# Long data of one file, as Mplus reads the wide file.
two_part_long <- function(file, times) {
  wide <- utils::read.table(reference_data(file.path("data", file)))
  names(wide) <- paste0("y", seq_along(times))
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long", varying = paste0("y", seq_along(times)),
                         v.names = "y", timevar = "time", times = times, idvar = "id")
  long[order(long$id, long$time), c("id", "time", "y")]
}

# The log likelihood of the binary indicators and the logs of the amounts.
mplus_scale <- function(fit, log_likelihood = fit$log_likelihood) {
  log_likelihood - sum(fit$spec$jacobian)
}

# latents' estimate and robust error of every key of the fixture. Mplus has
# one threshold and the mean of iu in class 1: minus the binary intercept of
# class 2, and the difference of the two classes' binary intercepts.
latents_rows <- function(fit) {
  scale <- sqrt((fit$spec$n_groups - 1) / fit$spec$n_groups)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  growth <- subset(coefficients, parameter == "coefficient")
  random <- subset(as.data.frame(get_results(fit, "random")),
                   parameter %in% c("Variance", "Covariance"))
  membership <- as.data.frame(get_results(fit, "membership"))
  intercepts <- sprintf("coefficient.class_%d.binary:(Intercept)", 1:2)
  covariance <- vcov(fit)[intercepts, intercepts]
  second <- subset(growth, class == "class_2" & part == "binary" & term == "(Intercept)")
  first <- subset(growth, class == "class_1" & part == "binary" & term == "(Intercept)")
  residual <- if (identical(fit$spec$variance, "occasion")) {
    occasions <- as.data.frame(get_results(fit, "residual_variances"))
    data.frame(key = sprintf("residual_variance|%s", vapply(occasions$time, format, "")),
               estimate = occasions$estimate, se = occasions$std_error)
  } else {
    # One residual standard deviation: its variance, with the delta-method error.
    sd <- subset(coefficients, parameter == "residual_sd")
    data.frame(key = "residual_variance|equal", estimate = sd$estimate^2,
               se = 2 * sd$estimate * sd$std_error)
  }
  rows <- rbind(
    data.frame(key = sprintf("coefficients|%s|%s|%s", growth$class, growth$part, growth$term),
               estimate = growth$estimate, se = growth$std_error),
    data.frame(key = sprintf("random|%s|%s|%s", random$part, random$term, random$parameter),
               estimate = random$estimate, se = random$std_error),
    residual,
    data.frame(key = c("threshold", "binary_intercept_difference", "class_logit"),
               estimate = c(-second$estimate, first$estimate - second$estimate,
                            -membership$estimate),
               se = c(second$std_error,
                      sqrt(covariance[1L, 1L] + covariance[2L, 2L] - 2 * covariance[1L, 2L]),
                      membership$std_error)))
  rows$se <- scale * rows$se
  rows
}

# latents' parameters at Mplus's printed estimates (`rows`, one run of the
# fixture).
params_at <- function(fit, rows) {
  value <- function(key) rows$estimate[rows$key == key]
  theta <- coef(fit)
  coordinates <- names(theta)
  coefficient <- grepl("^coefficient\\.", coordinates)
  keys <- sub("^coefficient\\.(class_[0-9]+)\\.(binary|continuous):", "coefficients|\\1|\\2|",
              coordinates[coefficient])
  printed <- lapply(keys, value)
  theta[coefficient][lengths(printed) == 1L] <- unlist(printed)
  theta[["coefficient.class_2.binary:(Intercept)"]] <- -value("threshold")
  theta[["coefficient.class_1.binary:(Intercept)"]] <-
    value("binary_intercept_difference") - value("threshold")
  theta[["membership.class_2.(Intercept)"]] <- -value("class_logit")
  occasion <- grepl("^log_sigma\\.occasion_", coordinates)
  if (any(occasion)) {
    times <- vapply(fit$spec$occasion_levels, format, "")
    theta[occasion] <- 0.5 * log(vapply(sprintf("residual_variance|%s", times), value, 0))
  } else {
    theta[grepl("^log_sigma\\.", coordinates)] <- 0.5 * log(value("residual_variance|equal"))
  }
  terms <- colnames(fit$spec$random_design)
  part <- sub(":.*$", "", terms)
  term <- sub("^[a-z]+:", "", terms)
  covariance <- diag(vapply(sprintf("random|%s|%s|Variance", part, term), value, 0), length(terms))
  pairs <- which(lower.tri(covariance), arr.ind = TRUE)
  covariance[lower.tri(covariance)] <- vapply(seq_len(nrow(pairs)), function(i) {
    low <- pairs[i, 2L]
    high <- pairs[i, 1L]
    parts <- if (identical(part[[low]], part[[high]])) part[[low]] else
      sprintf("%s ~ %s", part[[low]], part[[high]])
    value(sprintf("random|%s|%s ~ %s|Covariance", parts, term[[low]], term[[high]]))
  }, 0)
  covariance[upper.tri(covariance)] <- t(covariance)[upper.tri(covariance)]
  factor <- t(chol(covariance))
  theta[grepl("^random\\.log_cholesky\\.", coordinates)] <- log(diag(factor))
  theta[grepl("^random\\.cholesky\\.", coordinates)] <- factor[lower.tri(factor)]
  latents:::.gi_unpack(fit$spec, theta, fit$params)
}

# latents' log likelihood at given parameters, with the nodes placed there.
log_likelihood_at <- function(fit, params) {
  latents:::.gi_evaluate(fit$spec, params,
                         latents:::.gi_locate(fit$spec, params))$log_likelihood
}

two_part_fit <- function(model) {
  arguments <- switch(model,
    tp2a = list(data = two_part_long("growth-two-part-tp2.dat", 0:2), random = ~ 1,
                variance = "occasion", integration_points = 15, n_starts = 16),
    tp3b = list(data = two_part_long("growth-two-part-tp3.dat", 0:2), random = ~ time,
                variance = "equal", integration_points = 9, n_starts = 4))
  do.call(mixture_regression,
          c(list(y ~ time, n_classes = 2, family = "two_part", id = "id", class_level = "group",
                 random_covariance = "equal", seed = 1, vcov_type = "robust"), arguments))
}

# Compares a fit with one Mplus run at the same maximum. The log likelihood
# within the three printed decimals and the movement of Mplus's own adaptive
# rule; latents' likelihood at Mplus's printed estimates may not exceed
# latents' maximum and lies within 2e-3 of it; an estimate agrees within half
# a printed unit plus 2% of Mplus's standard error (Mplus's convergence
# criterion); latents' robust standard errors within half a unit plus 3% of
# Mplus's.
compare_run <- function(fit, which) {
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
  expect_reference(mplus_scale(fit), expected_fit$log_likelihood, reference = mplus,
                   covers = covers, tolerance = 1e-3,
                   quantity = sprintf("log likelihood of the indicators and the log amounts, %s", which))
  at_mplus <- log_likelihood_at(fit, params_at(fit, rows))
  expect_reference(fit$log_likelihood - at_mplus, 1e-3, reference = mplus,
                   covers = "mixture_regression()", tolerance = 1e-3,
                   quantity = sprintf("latents' maximum less its likelihood at Mplus's estimates, %s",
                                      which),
                   note = "within [0, 2e-3]: Mplus's printed point is no higher than latents' maximum")
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(ours$estimate[[i]], rows$estimate[[i]], reference = mplus, covers = covers,
                     tolerance = 0.5e-3 + 0.02 * rows$se[[i]],
                     quantity = sprintf("estimate %s, %s", rows$key[[i]], which))
  }))
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(ours$se[[i]], rows$se[[i]], reference = mplus, covers = covers,
                     tolerance = 0.5e-3 + 0.03 * rows$se[[i]],
                     quantity = sprintf("robust standard error %s, %s", rows$key[[i]], which))
  }))
}

fits <- list()

test_that("random intercepts of both parts: Mplus started at latents' estimates stays there", {
  fits$tp2a <<- two_part_fit("tp2a")
  expect_true(fits$tp2a$converged)
  compare_run(fits$tp2a, "tp2a-start")
})

test_that("Mplus's own starts stop at a lower maximum of that model, which latents reproduces", {
  fit <- fits$tp2a
  expected <- mplus$fit[mplus$fit$run == "tp2a", ]
  rows <- mplus$parameters[mplus$parameters$run == "tp2a", ]
  at_mplus <- log_likelihood_at(fit, params_at(fit, rows))
  expect_reference(mplus_scale(fit, at_mplus), expected$log_likelihood,
                   reference = mplus, covers = "mixture_regression()", tolerance = 5e-3,
                   quantity = "latents' log likelihood at the estimates of Mplus's own starts, tp2a",
                   note = "estimates printed to three decimals")
  expect_known_difference(mplus_scale(fit), expected$log_likelihood, reference = mplus,
                          covers = covers, tolerance = 1e-3,
                          quantity = "log likelihood from each program's own starts, tp2a",
                          reason = paste("Mplus's best of STARTS = 40 10 is a local maximum 3.93",
                                         "below latents' (a class whose binary slope is -7.8);",
                                         "started at latents' estimates Mplus stays at latents'",
                                         "maximum and prints its log likelihood (run tp2a-start)."))
})

test_that("a random slope of the continuous part as well: the same maximum from each program's starts", {
  fit <- two_part_fit("tp3b")
  expect_true(fit$converged)
  compare_run(fit, "tp3b")
})

test_that("positive = \"normal\" is Mplus's two-part model of the untransformed amounts (TRANSFORM = NONE)", {
  fit <- mixture_regression(y ~ time, data = two_part_long("growth-two-part-tp3.dat", 0:2),
                            n_classes = 1, family = "two_part", positive = "normal", id = "id",
                            class_level = "group", random = ~ 1, variance = "equal",
                            integration_points = 15, n_starts = 0, seed = 1, tol = 1e-10,
                            vcov_type = "robust")
  expect_true(fit$converged)
  rows <- mplus_normal$parameters
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  growth <- subset(coefficients, parameter == "coefficient")
  random <- subset(as.data.frame(get_results(fit, "random")),
                   parameter %in% c("Variance", "Covariance"))
  intercept <- subset(growth, part == "binary" & term == "(Intercept)")
  sd <- subset(coefficients, parameter == "residual_sd")
  # Mplus's threshold is minus the binary intercept; the residual variance has
  # the delta-method error of the squared standard deviation.
  ours <- rbind(
    data.frame(key = sprintf("coefficients|%s|%s", growth$part, growth$term),
               estimate = growth$estimate, se = growth$std_error),
    data.frame(key = sprintf("random|%s|%s", random$part, random$parameter),
               estimate = random$estimate, se = random$std_error),
    data.frame(key = c("threshold", "residual_variance"),
               estimate = c(-intercept$estimate, sd$estimate^2),
               se = c(intercept$std_error, 2 * sd$estimate * sd$std_error)))
  ours$se <- ours$se * sqrt((fit$spec$n_groups - 1) / fit$spec$n_groups)
  ours <- ours[match(rows$key, ours$key), ]
  expect_reference(sum(!is.na(ours$key)), nrow(rows), reference = mplus_normal, covers = covers,
                   quantity = "every Mplus parameter has a latents estimate, tp3-none",
                   tolerance = 0)
  expect_reference(length(coef(fit)), as.integer(mplus_normal$fit$n_parameters),
                   reference = mplus_normal, covers = covers, tolerance = 0,
                   quantity = "number of free parameters, tp3-none")
  # No Jacobian: the normal positive part is a density of the amounts themselves.
  expect_reference(fit$log_likelihood, mplus_normal$fit$log_likelihood, reference = mplus_normal,
                   covers = covers, tolerance = 1e-3,
                   quantity = "log likelihood of the indicators and the amounts, tp3-none")
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(ours$estimate[[i]], rows$estimate[[i]], reference = mplus_normal,
                     covers = covers, tolerance = 0.5e-3 + 0.02 * rows$se[[i]],
                     quantity = sprintf("estimate %s, tp3-none", rows$key[[i]]))
  }))
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(ours$se[[i]], rows$se[[i]], reference = mplus_normal, covers = covers,
                     tolerance = 0.5e-3 + 0.03 * rows$se[[i]],
                     quantity = sprintf("robust standard error %s, tp3-none", rows$key[[i]]))
  }))
})

test_that("random intercepts of both parts: Latent GOLD 6.1's likelihood, estimates and standard errors", {
  fit <- mixture_regression(y ~ time, data = two_part_long("growth-two-part-tp3.dat", 0:2),
                            n_classes = 2, family = "two_part", id = "id", class_level = "group",
                            random = ~ 1, random_covariance = "equal", variance = "equal",
                            integration_points = 15, n_starts = 8, seed = 1,
                            vcov_type = "observed")
  values <- latentgold$parameters
  # Latent GOLD's class c is latents' class `pair[c]`, by the continuous intercepts.
  ours <- fit$params$beta["continuous:(Intercept)", ]
  pair <- if (abs(ours[[1L]] - values[[9L]]) < abs(ours[[2L]] - values[[9L]])) 1:2 else 2:1
  params <- fit$params
  params$beta["binary:(Intercept)", pair] <- values[5:6]
  params$beta["binary:time", pair] <- values[7:8]
  params$beta["continuous:(Intercept)", pair] <- values[9:10]
  params$beta["continuous:time", pair] <- values[11:12]
  params$gamma[, 2L] <- if (identical(pair, 1:2)) values[[1L]] else -values[[1L]]
  params$sigma2[] <- values[[13L]]
  params$random_factor <- list(t(chol(matrix(latentgold$covariance[c(1L, 2L, 2L, 3L)], 2L))))
  # latents' likelihood under Latent GOLD's rule (a product rule centred at 0)
  # at its estimates reproduces its value, to the write file's digits.
  spec <- fit$spec
  units <- spec$n_groups * spec$n_classes
  identity <- matrix(as.vector(diag(spec$n_random)), units, spec$n_random^2, byrow = TRUE)
  nodes <- latents:::.agh_nodes(matrix(0, units, spec$n_random), identity,
                                latents:::.agh_rule(latentgold$nodes, spec$n_random))
  expect_reference(mplus_scale(fit, latents:::.gi_evaluate(spec, params, nodes)$log_likelihood),
                   latentgold$log_likelihood, reference = latentgold,
                   covers = "mixture_regression()", tolerance = 1e-5,
                   quantity = "log likelihood under Latent GOLD's 30-node rule at its estimates")
  expect_reference(mplus_scale(fit), latentgold$log_likelihood, reference = latentgold,
                   covers = covers, tolerance = 1e-5,
                   quantity = "maximum log likelihood of the indicators and the log amounts (Latent GOLD)")
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- paste0("class_", pair)
  pick <- function(part_name, term_name) {
    rows <- subset(coefficients, part == part_name & term == term_name)
    rows[match(classes, rows$class), ]
  }
  growth <- rbind(pick("binary", "(Intercept)"), pick("binary", "time"),
                  pick("continuous", "(Intercept)"), pick("continuous", "time"))
  random <- subset(as.data.frame(get_results(fit, "random")),
                   parameter %in% c("Variance", "Covariance"))
  # Variances of the binary and the continuous factor, then their covariance.
  expect_reference(c(growth$estimate, random$estimate,
                     subset(coefficients, parameter == "residual_sd")$estimate^2,
                     as.data.frame(get_results(fit, "membership"))$estimate),
                   c(values[5:12], latentgold$covariance[c(1L, 3L, 2L)], values[[13L]],
                     params$gamma[1L, 2L]),
                   reference = latentgold, covers = covers, tolerance = 2e-4,
                   quantity = "coefficients, factor (co)variances, residual variance and class logit (Latent GOLD)",
                   note = "Latent GOLD's convergence criterion: its point is 1e-7 below the maximum")
  expect_reference(c(growth$std_error, random$std_error),
                   c(latentgold$standard_errors[5:12], latentgold$covariance_se[c(1L, 3L, 2L)]),
                   reference = latentgold, covers = covers, tolerance = 5e-5,
                   quantity = "standard errors of the coefficients and factor (co)variances (Latent GOLD)")
})

test_that("one class is GLMMadaptive's hurdle lognormal model with correlated random intercepts", {
  skip_without_reference("GLMMadaptive")
  data <- two_part_long("growth-two-part-tp1.dat", 0:3)
  fit <- mixture_regression(y ~ time, data = data, n_classes = 1, family = "two_part", id = "id",
                            class_level = "group", random = ~ 1, integration_points = 15,
                            n_starts = 1, seed = 1, tol = 1e-10, vcov_type = "observed")
  reference <- GLMMadaptive::mixed_model(
    y ~ time, random = ~ 1 | id, data = data, family = GLMMadaptive::hurdle.lognormal(),
    zi_fixed = ~ time, zi_random = ~ 1 | id, nAGQ = 15,
    control = list(tol1 = 1e-10, tol2 = 1e-10, tol3 = 1e-12, iter_EM = 200, iter_qN_outer = 50))
  tables <- summary(reference)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  continuous <- subset(coefficients, part == "continuous" & parameter == "coefficient")
  binary <- subset(coefficients, part == "binary")
  random <- subset(as.data.frame(get_results(fit, "random")), parameter != "Correlation" &
                     parameter != "SD")
  # GLMMadaptive's log likelihood is, like Mplus's, that of the indicators and
  # the logs of the positive amounts.
  expect_reference(mplus_scale(fit), as.numeric(stats::logLik(reference)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-5,
                   quantity = "log likelihood of the indicators and the log amounts, one class (GLMMadaptive, 15 points)")
  # GLMMadaptive's zero part is the logit of a zero: minus latents' binary part.
  expect_reference(c(continuous$estimate, -binary$estimate),
                   unname(c(tables$coef_table[, "Estimate"], tables$coef_table_zi[, "Estimate"])),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "coefficients of the positive and the binary part, one class (GLMMadaptive)")
  expect_reference(c(continuous$std_error, binary$std_error),
                   unname(c(tables$coef_table[, "Std.Err"], tables$coef_table_zi[, "Std.Err"])),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "standard errors of the coefficients, one class (GLMMadaptive)")
  # GLMMadaptive's random effects are (positive part, zero part); the zero
  # part's effect is minus latents' binary one, so the covariance changes sign.
  covariance <- reference$D
  expect_reference(c(subset(random, part == "continuous")$estimate,
                     subset(random, part == "binary")$estimate,
                     -subset(random, parameter == "Covariance")$estimate,
                     subset(coefficients, parameter == "residual_sd")$estimate),
                   unname(c(covariance[1L, 1L], covariance[2L, 2L], covariance[2L, 1L],
                            exp(reference$phis))),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "random-intercept variances, covariance and residual SD, one class (GLMMadaptive)")
})

test_that("a random slope in the binary part: GLMMadaptive's hurdle model with three random effects", {
  skip_without_reference("GLMMadaptive")
  data <- two_part_long("growth-two-part-tp1.dat", 0:3)
  fit <- mixture_regression(y ~ time, data = data, n_classes = 1, family = "two_part", id = "id",
                            class_level = "group", random = ~ 1, binary_random = ~ time,
                            integration_points = 9, n_starts = 1, seed = 1, tol = 1e-10,
                            vcov_type = "observed")
  reference <- GLMMadaptive::mixed_model(
    y ~ time, random = ~ 1 | id, data = data, family = GLMMadaptive::hurdle.lognormal(),
    zi_fixed = ~ time, zi_random = ~ time | id, nAGQ = 9,
    control = list(tol1 = 1e-10, tol2 = 1e-10, tol3 = 1e-12, iter_EM = 200, iter_qN_outer = 80))
  tables <- summary(reference)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  continuous <- subset(coefficients, part == "continuous" & parameter == "coefficient")
  binary <- subset(coefficients, part == "binary")
  expect_reference(mplus_scale(fit), as.numeric(stats::logLik(reference)),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-5,
                   quantity = "log likelihood, binary random intercept and slope (GLMMadaptive, 9 points)")
  expect_reference(c(continuous$estimate, -binary$estimate),
                   unname(c(tables$coef_table[, "Estimate"], tables$coef_table_zi[, "Estimate"])),
                   reference = "GLMMadaptive", covers = covers, tolerance = 2e-4,
                   quantity = "coefficients, binary random intercept and slope (GLMMadaptive)")
  expect_reference(c(continuous$std_error, binary$std_error),
                   unname(c(tables$coef_table[, "Std.Err"], tables$coef_table_zi[, "Std.Err"])),
                   reference = "GLMMadaptive", covers = covers, tolerance = 1e-4,
                   quantity = "standard errors of the coefficients, binary random intercept and slope (GLMMadaptive)")
  # GLMMadaptive's effects are (positive intercept, zero intercept, zero
  # slope), the zero part's with the opposite sign of latents' binary part.
  random <- as.data.frame(get_results(fit, "random"))
  value <- function(part_name, parameter_name, term_name) {
    subset(random, part == part_name & parameter == parameter_name & term == term_name)$estimate
  }
  covariance <- reference$D
  expect_reference(c(value("continuous", "Variance", "(Intercept)"),
                     value("binary", "Variance", "(Intercept)"), value("binary", "Variance", "time"),
                     value("binary", "Covariance", "(Intercept) ~ time"),
                     -value("binary ~ continuous", "Covariance", "(Intercept) ~ (Intercept)"),
                     -value("binary ~ continuous", "Covariance", "time ~ (Intercept)")),
                   c(covariance[1L, 1L], covariance[2L, 2L], covariance[3L, 3L], covariance[3L, 2L],
                     covariance[2L, 1L], covariance[3L, 1L]),
                   reference = "GLMMadaptive", covers = covers, tolerance = 2e-3,
                   quantity = "random-effect variances and covariances, binary random intercept and slope (GLMMadaptive)",
                   note = "GLMMadaptive stops 5e-6 below latents' maximum, along the binary variances (0.9943 against 0.9928)")
})
