# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Confirmatory factor mixtures of continuous indicators, fmm(n_factors =
# list(f1 = ..., f2 = ...)), whose factors are correlated.
#
# References.
# * lavaan 0.6 (fixtures/fmm-correlated-lavaan.json): one profile is the
#   confirmatory factor model, with factors correlated and uncorrelated; its
#   errors from the observed information and from the sandwich.
# * Mplus 9.1.1 (fixtures/fmm-mplus-correlated.json): two profiles, factor
#   variances one, one factor correlation in both classes; ML errors from the
#   observed information, MLR errors from the sandwich.
# * The likelihood written here from the tables (fmr_factor_moments() and
#   fmr_log_normal() of helper-factor-mixture-reference.R) and its numerical
#   derivatives (numDeriv), for the observed and the robust errors.
#
# Tolerances, fixed before the comparison: log likelihood 1e-6 against
# lavaan and 1e-3 against Mplus (eight saved digits); estimates 1e-4 and
# standard errors 1e-3 relative.
#
# Mplus's and lavaan's sandwich errors carry no n / (n - 1) factor and
# latents' do (CR1): theirs are multiplied by sqrt(n / (n - 1)).

cf_lavaan <- reference_fixture("fixtures/fmm-correlated-lavaan.json")
cf_mplus <- reference_fixture("fixtures/fmm-mplus-correlated.json")
cf_vars <- paste0("y", 1:6)
cf_pattern <- list(f1 = cf_vars[1:3], f2 = cf_vars[4:6])
cf_data <- utils::read.csv(reference_data("data/fmm-correlated.csv"))
cf_cr1 <- function(n) sqrt(n / (n - 1))
cf_fit <- function(..., data = cf_data, n_factors = cf_pattern, n_starts = 10) {
  fmm(data, cf_vars, n_factors = n_factors, n_starts = n_starts, seed = 1, tol = 1e-13,
      max_iter = 50000, ...)
}
cf_one <- list(
  correlated = cf_fit(n_profiles = 1, n_starts = 1),
  uncorrelated = cf_fit(n_profiles = 1, n_starts = 1, factor_variances = "uncorrelated"))
cf_two <- list(correlated = cf_fit())

# The free parameters of a fit of the unit-variance model, named
# "<profile> <kind> ...", with one type of standard error.
cf_table <- function(fit, vcov_type = "observed") {
  get <- function(name) as.data.frame(get_results(fit, name, vcov_type = vcov_type))
  loadings <- get("loadings")
  loadings <- loadings[loadings$loading != 0, ]
  unique <- get("unique_variances")
  covariances <- if ("factor_covariances" %in% names(get_results(fit, "all")))
    get("factor_covariances")
  means <- as.data.frame(parameter_inference(fit, vcov_type = vcov_type))
  means <- means[means$parameter == "mean", ]
  rows <- rbind(
    data.frame(key = sprintf("%s loading %s %s", loadings$profile, loadings$factor,
                             loadings$indicator),
               estimate = loadings$loading, se = loadings$standard_error),
    data.frame(key = sprintf("%s unique %s", unique$profile, unique$indicator),
               estimate = unique$unique_variance, se = unique$standard_error),
    data.frame(key = sprintf("%s intercept %s", sub("profile_", "", means$outcome), means$term),
               estimate = means$estimate, se = means$standard_error),
    if (!is.null(covariances)) data.frame(
      key = sprintf("%s covariance %s %s", covariances$profile,
                    pmin(covariances$factor, covariances$with),
                    pmax(covariances$factor, covariances$with)),
      estimate = covariances$covariance, se = covariances$standard_error))
  rows[!duplicated(rows$key), ]
}
# Renumber a table's profiles by the implied mean of y1, lowest first.
cf_ranked <- function(rows, mean_of) {
  profile <- as.integer(sub(" .*$", "", rows$key))
  rows$key <- paste(rank(mean_of)[profile], sub("^[0-9]+ ", "", rows$key))
  rows
}
cf_y1 <- function(fit) {
  profiles <- as.data.frame(get_results(fit, "profiles"))
  profiles <- profiles[profiles$indicator == "y1", ]
  profiles$mean[order(as.integer(profiles$profile))]
}
cf_declare <- function(actual, expected, reference, model, errors, columns = c("estimate", "se"),
                       covers = c("fmm()", "get_results.multilpa()")) {
  at <- match(expected$key, actual$key)
  stopifnot("every reference parameter is in latents' tables" = !anyNA(at))
  actual <- actual[at, ]
  expect_reference(actual[c("key", "estimate")], expected[c("key", "estimate")],
                   reference = reference, covers = covers,
                   quantity = sprintf("estimates, %s", model), tolerance = 1e-4, key = "key")
  if ("se" %in% columns) {
    expect_reference(actual[c("key", "se")], expected[c("key", "se")], reference = reference,
                     covers = covers, quantity = sprintf("%s standard errors, %s", errors, model),
                     tolerance = 1e-3, measure = "relative", key = "key")
  }
}

test_that("one profile is lavaan's confirmatory factor model", {
  n <- nrow(cf_data)
  invisible(lapply(names(cf_one), function(model) {
    fit <- cf_one[[model]]
    reference <- cf_lavaan$models[[model]]
    label <- sprintf("one profile, %s factors", model)
    expect_reference(as.numeric(logLik(fit)), reference$log_likelihood, reference = cf_lavaan,
                     covers = c("fmm()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood, %s", label), tolerance = 1e-6)
    expect_reference(as.integer(fit$n_parameters), as.integer(reference$n_parameters),
                     reference = cf_lavaan, covers = "fmm()",
                     quantity = sprintf("number of parameters, %s", label), tolerance = 0)
    rows <- reference$estimates
    rows$key <- with(rows, ifelse(op == "=~", paste("1 loading", lhs, rhs), ifelse(
      op == "~1", paste("1 intercept", lhs), ifelse(lhs == rhs, paste("1 unique", lhs),
                                                    paste("1 covariance", lhs, rhs)))))
    expected <- data.frame(key = rows$key, estimate = rows$est, se = rows$se)
    cf_declare(cf_table(fit), expected, cf_lavaan, label, "observed-information")
    expected$se <- rows$robust * cf_cr1(n)
    cf_declare(cf_table(fit, "robust"), expected, cf_lavaan, label, "robust")
  }))
})

# Mplus's rows of a run, profiles renumbered by the implied mean of y1.
cf_run <- function(run) {
  rows <- cf_mplus$parameters[cf_mplus$parameters$run == run & cf_mplus$parameters$key != "logit",
                              c("key", "estimate", "se")]
  cf_ranked(rows, rows$estimate[match(c("1 intercept y1", "2 intercept y1"), rows$key)])
}
cf_likelihood <- function(fit, run) {
  reference <- cf_mplus$fit[cf_mplus$fit$run == run, ]
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood, reference = cf_mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = sprintf("log likelihood, %s", run), tolerance = 1e-3)
  expect_reference(as.integer(fit$n_parameters), as.integer(reference$n_parameters),
                   reference = cf_mplus, covers = "fmm()",
                   quantity = sprintf("number of parameters, %s", run), tolerance = 0)
}
# The logit of the class shares, class 1 against class 2 of Mplus: latents
# estimates the shares, so the logit's error is that of the share divided by
# p (1 - p).
cf_logit <- function(fit, run, vcov_type) {
  inference <- as.data.frame(parameter_inference(fit, vcov_type = vcov_type))
  share <- inference[inference$level == "profile" & inference$parameter == "probability" &
                       inference$outcome == "profile_1", ]
  ours <- stats::qlogis(share$estimate)
  rows <- cf_mplus$parameters[cf_mplus$parameters$run == run, ]
  value <- function(key) rows$estimate[rows$key == key]
  same_order <- (value("1 intercept y1") < value("2 intercept y1")) == (diff(cf_y1(fit)) > 0)
  data.frame(estimate = if (same_order) ours else -ours,
             se = share$standard_error / (share$estimate * (1 - share$estimate)),
             expected = value("logit"), expected_se = rows$se[rows$key == "logit"])
}
cf_declare_logit <- function(fit, run, vcov_type, errors, correction = 1) {
  logit <- cf_logit(fit, run, vcov_type)
  expect_reference(logit$estimate, logit$expected, reference = cf_mplus, covers = "fmm()",
                   quantity = sprintf("class logit, %s", run), tolerance = 1e-4)
  expect_reference(logit$se, logit$expected_se * correction, reference = cf_mplus,
                   covers = "parameter_inference.multilpa()",
                   quantity = sprintf("%s standard error of the class logit, %s", errors, run),
                   tolerance = 1e-3, measure = "relative")
}
cf_scaling <- function(fit, run) {
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_reference(attr(robust, "scaling_correction"),
                   cf_mplus$fit$scaling_correction[cf_mplus$fit$run == run],
                   reference = cf_mplus, covers = "parameter_inference.multilpa()",
                   quantity = sprintf("MLR scaling correction, %s", run), tolerance = 1e-4)
}

test_that("two profiles with one factor correlation agree with Mplus, ML and MLR errors", {
  fit <- cf_two$correlated
  invisible(lapply(c("correlated-unit-ml", "correlated-unit-mlr"), cf_likelihood, fit = fit))
  cf_scaling(fit, "correlated-unit-mlr")
  label <- "two profiles, one factor correlation"
  cf_declare(cf_ranked(cf_table(fit), cf_y1(fit)), cf_run("correlated-unit-ml"), cf_mplus,
             label, "ML")
  robust <- cf_run("correlated-unit-mlr")
  robust$se <- robust$se * cf_cr1(nrow(cf_data))
  cf_declare(cf_ranked(cf_table(fit, "robust"), cf_y1(fit)), robust, cf_mplus, label, "robust")
  cf_declare_logit(fit, "correlated-unit-ml", "observed", "ML")
  cf_declare_logit(fit, "correlated-unit-mlr", "robust", "robust", cf_cr1(nrow(cf_data)))
})

# ---- the likelihood written here --------------------------------------------

# The correlated model in its own coordinates: means (2 x 6), six loadings,
# one correlation, six log unique variances, one logit.
cf_dense_rows <- function(point, y) {
  means <- matrix(point[1:12], 2L, byrow = TRUE)
  lambda <- matrix(0, 6L, 2L)
  lambda[cbind(1:6, rep(1:2, each = 3L))] <- point[13:18]
  sigma <- lambda %*% matrix(c(1, point[19L], point[19L], 1), 2L) %*% t(lambda) +
    diag(exp(point[20:25]))
  shares <- c(point[26L], 0)
  shares <- shares - log(sum(exp(shares)))
  fmr_log_sum_exp(cbind(fmr_log_normal(y, means[1L, ], sigma) + shares[1L],
                        fmr_log_normal(y, means[2L, ], sigma) + shares[2L]))
}

test_that("the likelihood and both kinds of error are those of independent code", {
  skip_if_not_installed("numDeriv")
  fit <- cf_two$correlated
  y <- as.matrix(cf_data)
  rows <- cf_table(fit)
  value <- function(keys) rows$estimate[match(keys, rows$key)]
  shares <- as.data.frame(get_results(fit, "profile_probabilities"))$probability
  keys <- c(paste("1 intercept", cf_vars), paste("2 intercept", cf_vars),
            paste("1 loading", rep(c("f1", "f2"), each = 3L), cf_vars), "1 covariance f1 f2",
            paste("1 unique", cf_vars))
  point <- value(keys)
  point[20:25] <- log(point[20:25])
  point <- c(point, log(shares[1L] / shares[2L]))
  expect_reference(as.numeric(logLik(fit)), sum(cf_dense_rows(point, y)), reference = "stats",
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood of the tables' parameters, one factor correlation",
                   tolerance = 1e-10, measure = "relative")
  gradient <- numDeriv::grad(function(at) sum(cf_dense_rows(at, y)), point)
  expect_lt(max(abs(gradient)), 1e-2)
  hessian <- numDeriv::hessian(function(at) sum(cf_dense_rows(at, y)), point)
  scores <- numDeriv::jacobian(function(at) cf_dense_rows(at, y), point)
  bread <- solve(-hessian)
  n <- nrow(y)
  errors <- list(observed = sqrt(diag(bread)),
                 robust = sqrt(diag(bread %*% crossprod(scores) %*% bread)) * cf_cr1(n))
  # From the logarithm of a unique variance to the variance.
  scale <- c(rep(1, 19L), exp(point[20:25]))
  invisible(lapply(names(errors), function(type) {
    ours <- cf_table(fit, type)
    expect_reference(data.frame(key = keys, se = ours$se[match(keys, ours$key)]),
                     data.frame(key = keys, se = errors[[type]][1:25] * scale),
                     reference = "numDeriv", covers = c("fmm()", "get_results.multilpa()"),
                     quantity = sprintf("%s standard errors, one factor correlation", type),
                     tolerance = 1e-4, measure = "relative", key = "key")
  }))
  # Factor scores: E(f | y) by profile, weighted by Bayes' rule.
  lambda <- matrix(0, 6L, 2L)
  lambda[cbind(1:6, rep(1:2, each = 3L))] <- point[13:18]
  phi <- matrix(c(1, point[19L], point[19L], 1), 2L)
  sigma <- lambda %*% phi %*% t(lambda) + diag(exp(point[20:25]))
  terms <- vapply(1:2, function(profile) {
    fmr_log_normal(y, point[(profile - 1L) * 6L + 1:6], sigma) + log(shares[profile])
  }, numeric(n))
  posterior <- exp(terms - fmr_log_sum_exp(terms))
  scores <- Reduce(`+`, lapply(1:2, function(profile) {
    centred <- sweep(y, 2L, point[(profile - 1L) * 6L + 1:6])
    posterior[, profile] * centred %*% solve(sigma, lambda %*% phi)
  }))
  ours <- as.data.frame(get_results(fit, "factor_scores"))
  expect_reference(c(ours$score[ours$factor == "f1"], ours$score[ours$factor == "f2"]),
                   as.vector(scores), reference = "stats", covers = "get_results.multilpa()",
                   quantity = "factor scores, one factor correlation", tolerance = 1e-7)
})

test_that("known parameters are recovered", {
  truth <- list(loadings = c(1, 0.8, 0.7, 0.9, 0.8, 0.6), correlation = 0.6, unique = 0.36)
  draws <- lapply(c(301L, 302L, 303L), function(seed) {
    data <- withr::with_seed(seed, {
      n <- 3000L
      profile <- 1L + (stats::runif(n) > 0.6)
      scores <- matrix(stats::rnorm(2L * n), n) %*%
        chol(matrix(c(1, truth$correlation, truth$correlation, 1), 2L))
      lambda <- matrix(0, 6L, 2L)
      lambda[cbind(1:6, rep(1:2, each = 3L))] <- truth$loadings
      centres <- rbind(rep(0, 6L), c(2.5, 2, 2, -2, -1, 0.5))
      stats::setNames(as.data.frame(
        centres[profile, ] + scores %*% t(lambda) +
          matrix(stats::rnorm(6L * n, sd = sqrt(truth$unique)), n)), cf_vars)
    })
    rows <- cf_table(cf_fit(data = data, n_starts = 4))
    keys <- c(paste("1 loading", rep(c("f1", "f2"), each = 3L), cf_vars), "1 covariance f1 f2",
              paste("1 unique", cf_vars))
    rows <- rows[match(keys, rows$key), ]
    (rows$estimate - c(truth$loadings, truth$correlation, rep(truth$unique, 6L))) / rows$se
  })
  # A two-sided test at about 6e-5 per parameter, as in test-fmm-reference.R.
  expect_lt(max(abs(unlist(draws))), 4)
})
