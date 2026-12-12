# Structural factor mixtures: fmm(profile_covariates =, factor_regressions =,
# direct_effects =), and the factor scores and standardized estimates of
# factor mixtures (R/factor-mixture-structural.R and -methods.R).

fms_rows <- function(n = 400L, seed = 11L) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    y[, 3L] <- y[, 3L] + 0.4 * w
    data <- data.frame(y, x = x, w = w)
    names(data)[1:5] <- paste0("y", 1:5)
    data
  })
}
fms_vars <- paste0("y", 1:5)
fms_data <- fms_rows()
fms_fit <- fmm(fms_data, fms_vars, n_profiles = 2, intercepts = "equal",
               profile_covariates = "x", factor_regressions = "factor_1 ~ w",
               direct_effects = "y3 ~ w", n_starts = 6, seed = 1)

test_that("a structural factor mixture is a converged fit of its own class", {
  expect_s3_class(fms_fit, "latents_fmm_structural")
  expect_true(fms_fit$converged)
  expect_false(fms_fit$boundary)
  expect_lt(fms_fit$score, 1e-8)
  # 5 intercepts, 4 loadings, 5 unique variances, a factor variance and mean,
  # a factor regression, a direct effect and two logits.
  expect_identical(fms_fit$n_parameters, 20L)
  expect_identical(attr(logLik(fms_fit), "df"), 20L)
  expect_identical(nobs(fms_fit), 400L)
  expect_gt(fms_fit$log_likelihood, fms_fit$base_log_likelihood)
  expect_equal(sum(fms_fit$profile_probabilities), 1)
  expect_output(print(fms_fit), "membership covariates, factor regressions, direct effects")
})

test_that("the analytic gradient is the derivative of the log likelihood", {
  skip_if_not_installed("numDeriv")
  theta <- coef(fms_fit) + 0.03
  found <- .fms_evaluate(theta, fms_fit$spec, fms_fit$frame, scores = TRUE)
  numeric <- numDeriv::grad(function(point) {
    .fms_evaluate(point, fms_fit$spec, fms_fit$frame, gradient = FALSE)$log_likelihood
  }, theta)
  expect_equal(found$gradient, numeric, tolerance = 1e-6)
  expect_equal(colSums(found$scores), found$gradient, tolerance = 1e-10)
  expect_equal(sum(found$row_log_likelihood), found$log_likelihood)
})

test_that("the gradient holds with regressions among factors, varying effects and missing values", {
  skip_if_not_installed("numDeriv")
  factor <- .latents_factor_structure("FMM2-2(1,2,3|4,5,6)")
  vars <- paste0("y", 1:6)
  regressions <- .fms_parse_terms(list("b ~ a" = "varying", "a ~ x" = "equal", "b ~ x" = "varying"),
                                  "factor_regressions")
  direct <- .fms_parse_terms(list("y2 ~ x" = "varying"), "direct_effects")
  spec <- .fms_spec(factor, vars, c("a", "b"), 2L, "x", "z", regressions, direct, 1e-6)
  withr::local_seed(5)
  y <- matrix(stats::rnorm(60L * 6L), 60L, 6L)
  y[sample(length(y), 40L)] <- NA
  y[rowSums(!is.na(y)) == 0L, 1L] <- 0
  frame <- .fms_data(y, matrix(stats::rnorm(60L), 60L, 1L), matrix(stats::rnorm(60L), 60L, 1L))
  theta <- stats::setNames(stats::rnorm(spec$n, sd = 0.3), spec$names)
  found <- .fms_evaluate(theta, spec, frame, scores = TRUE)
  numeric <- numDeriv::grad(function(point) {
    .fms_evaluate(point, spec, frame, gradient = FALSE)$log_likelihood
  }, theta)
  expect_equal(unname(found$gradient), numeric, tolerance = 1e-6)
  expect_equal(colSums(found$scores), unname(found$gradient), tolerance = 1e-10)
  # 6 intercepts, 4 loadings, 6 unique variances, 2 factor means, per profile
  # an exogenous variance and a residual variance (4), the regression among
  # factors per profile (2), a ~ x (1), b ~ x (2), y2 ~ x (2), 2 logits.
  expect_identical(spec$n, 31L)
})

test_that("the log likelihood is the integral over the factor, row by row", {
  # An independent evaluation: the factor is integrated out numerically from
  # the product of univariate normal densities of the indicators.
  parts <- .fms_unpack(coef(fms_fit), fms_fit$spec)
  prior <- exp(.fms_log_prior(parts$logit, fms_fit$frame$z1))
  row_likelihood <- function(row) {
    y <- fms_fit$frame$y[row, ]
    w <- fms_fit$frame$x[row, ]
    sum(vapply(1:2, function(profile) {
      part <- parts$profiles[[profile]]
      centre <- part$alpha + drop(part$gamma %*% w)
      prior[row, profile] * stats::integrate(function(f) {
        vapply(f, function(value) {
          prod(stats::dnorm(y, part$nu + part$lambda[, 1L] * value + drop(part$kappa %*% w),
                            sqrt(part$theta))) *
            stats::dnorm(value, centre, sqrt(part$psi[1L, 1L]))
        }, numeric(1))
      }, centre - 12, centre + 12, rel.tol = 1e-12, subdivisions = 400L)$value
    }, numeric(1)))
  }
  rows <- c(1L, 17L, 203L, 399L)
  ours <- .fms_evaluate(coef(fms_fit), fms_fit$spec, fms_fit$frame, gradient = FALSE)
  expect_equal(exp(ours$row_log_likelihood[rows]), vapply(rows, row_likelihood, numeric(1)),
               tolerance = 1e-8)
})

test_that("without structural parts the engine's likelihood is fmm()'s", {
  mfa <- fmm(fms_data, fms_vars, n_profiles = 2, loadings = "varying", n_starts = 4,
             seed = 1)
  clark <- fmm(fms_data, fms_vars, n_profiles = 2, intercepts = "equal",
               factor_variances = "varying", n_starts = 4, seed = 1)
  expect_equal(.fms_view(mfa, inference = FALSE)$log_likelihood, mfa$log_likelihood,
               tolerance = 1e-10)
  expect_equal(.fms_view(clark, inference = FALSE)$log_likelihood, clark$log_likelihood,
               tolerance = 1e-10)
  expect_equal(.fms_view(clark, inference = FALSE)$spec$n, clark$n_parameters)
})

test_that("renumbering the profiles leaves the model as it was", {
  swapped <- .fms_relabel(fms_fit, 2:1)
  again <- .fms_evaluate(swapped$coefficients, swapped$spec, swapped$frame)
  expect_equal(again$log_likelihood, fms_fit$log_likelihood, tolerance = 1e-10)
  expect_equal(again$posterior, fms_fit$posteriors[, 2:1], tolerance = 1e-8)
  expect_lt(max(abs(again$gradient)), 1e-5)
  # The logit changes its sign and keeps its standard error.
  logits <- function(fit) {
    table <- .fms_table(fit, "coefficients")
    table[table$parameter == "logit", ]
  }
  expect_equal(logits(swapped)$estimate, -logits(fms_fit)$estimate, tolerance = 1e-8)
  expect_equal(logits(swapped)$standard_error, logits(fms_fit)$standard_error, tolerance = 1e-5)
  loadings <- function(fit) .fms_table(fit, "loadings")
  expect_equal(loadings(swapped)$standard_error[2:5], loadings(fms_fit)$standard_error[2:5],
               tolerance = 1e-5)
})

test_that("rescaling a covariate rescales its effects and nothing else", {
  rescaled <- fms_data
  rescaled$w <- 10 * rescaled$w + 3
  other <- fmm(rescaled, fms_vars, n_profiles = 2, intercepts = "equal",
               profile_covariates = "x", factor_regressions = "factor_1 ~ w",
               direct_effects = "y3 ~ w", n_starts = 6, seed = 1)
  expect_equal(other$log_likelihood, fms_fit$log_likelihood, tolerance = 1e-8)
  slopes <- function(fit) get_results(fit, "factor_regressions")
  expect_equal(slopes(other)$estimate, slopes(fms_fit)$estimate / 10, tolerance = 1e-5)
  expect_equal(get_results(other, "direct_effects")$estimate,
               get_results(fms_fit, "direct_effects")$estimate / 10, tolerance = 1e-5)
  expect_equal(get_results(other, "loadings")$loading, get_results(fms_fit, "loadings")$loading,
               tolerance = 1e-5)
  # Standardized by the covariate's standard deviation, the slope is unchanged.
  stdyx <- function(fit) {
    subset(get_results(fit, "standardized"),
           parameter == "factor_regression" & standardization == "stdyx")
  }
  expect_equal(stdyx(other)$estimate, stdyx(fms_fit)$estimate, tolerance = 1e-5)
})

test_that("the coefficient table follows lpa()'s covariate table", {
  table <- get_results(fms_fit, "coefficients")
  expect_named(table, c("level", "outcome", "term", "parameter", "estimate", "standard_error",
                        "statistic", "p_value", "conf_low", "conf_high"))
  expect_identical(nrow(table), 20L)
  logit <- subset(table, parameter == "logit")
  expect_identical(logit$level, c("profile", "profile"))
  expect_identical(logit$outcome, c("profile_1", "profile_1"))
  expect_identical(logit$term, c("(Intercept)", "x"))
  expect_equal(table$estimate[table$parameter == "logit"],
               unname(coef(fms_fit)[c("logit[profile_1,(Intercept)]", "logit[profile_1,x]")]))
  expect_equal(logit$standard_error,
               unname(sqrt(diag(vcov(fms_fit)))[c("logit[profile_1,(Intercept)]",
                                                 "logit[profile_1,x]")]), tolerance = 1e-6)
  expect_identical(as.data.frame(fms_fit), table)
  robust <- get_results(fms_fit, "coefficients", vcov_type = "robust")
  expect_false(isTRUE(all.equal(robust$standard_error, table$standard_error)))
  expect_equal(robust$standard_error[19:20],
               unname(sqrt(diag(vcov(fms_fit, type = "robust")))[19:20]), tolerance = 1e-6)
})

test_that("every table is a data frame with its documented columns", {
  tables <- get_results(fms_fit, "all")
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  expect_named(tables$factor_regressions, c("profile", "factor", "predictor", "estimate",
                                            "standard_error", "conf_low", "conf_high"))
  expect_named(tables$direct_effects, c("profile", "indicator", "covariate", "estimate",
                                        "standard_error", "conf_low", "conf_high"))
  expect_named(tables$loadings, c("profile", "indicator", "factor", "loading",
                                  "standard_error", "conf_low", "conf_high"))
  # A reference loading and the first profile's factor mean are fixed.
  expect_true(all(is.na(subset(tables$loadings, indicator == "y1")$standard_error)))
  expect_true(is.na(tables$factor_means$standard_error[1L]))
  expect_identical(nrow(tables$posteriors), 800L)
  expect_identical(nrow(tables$assignments), 400L)
  expect_equal(tables$profile_probabilities$probability, fms_fit$profile_probabilities)
  summarized <- summary(fms_fit)
  expect_s3_class(summarized, "summary_latents_fmm_structural")
  expect_identical(get_results(summarized, "coefficients"), tables$coefficients)
  expect_output(print(summarized), "Log likelihood")
})

test_that("factor scores are the regression scores of each profile and their mixture", {
  by_profile <- get_results(fms_fit, "class_factor_scores")
  combined <- get_results(fms_fit, "factor_scores")
  expect_named(combined, c("row", "factor", "score", "standard_deviation", "profile",
                           "profile_score"))
  expect_named(by_profile, c("row", "profile", "factor", "posterior", "score",
                             "standard_error"))
  # Row 7 by hand, from the fitted matrices.
  parts <- .fms_unpack(coef(fms_fit), fms_fit$spec)$profiles
  row <- 7L
  y <- unlist(fms_data[row, fms_vars])
  w <- fms_data$w[row]
  hand <- vapply(parts, function(part) {
    prior <- part$alpha + part$gamma[1L, 1L] * w
    expected <- part$nu + part$lambda[, 1L] * prior + part$kappa[, 1L] * w
    sigma <- part$psi[1L, 1L] * tcrossprod(part$lambda[, 1L]) + diag(part$theta)
    weights <- part$psi[1L, 1L] * solve(sigma, part$lambda[, 1L])
    c(score = prior + sum(weights * (y - expected)),
      variance = part$psi[1L, 1L] - part$psi[1L, 1L] * sum(weights * part$lambda[, 1L]))
  }, numeric(2))
  mine <- subset(by_profile, row == 7L)
  expect_equal(mine$score, unname(hand["score", ]), tolerance = 1e-10)
  expect_equal(mine$standard_error, unname(sqrt(hand["variance", ])), tolerance = 1e-10)
  posterior <- fms_fit$posteriors[row, ]
  mixture <- sum(posterior * hand["score", ])
  expect_equal(combined$score[row], mixture, tolerance = 1e-10)
  expect_equal(combined$standard_deviation[row],
               sqrt(sum(posterior * (hand["variance", ] + hand["score", ]^2)) - mixture^2),
               tolerance = 1e-10)
  expect_equal(combined$profile_score[row], unname(hand["score", which.max(posterior)]),
               tolerance = 1e-10)
  # The combination holds in every row.
  wide <- matrix(by_profile$posterior * by_profile$score, 400L, 2L)
  expect_equal(combined$score, rowSums(wide), tolerance = 1e-12)
})

test_that("standardized estimates and R-square follow their definitions", {
  standardized <- get_results(fms_fit, "standardized")
  r_squared <- get_results(fms_fit, "r_squared")
  expect_named(standardized, c("profile", "parameter", "outcome", "term", "standardization",
                               "unstandardized", "estimate", "standard_error", "statistic",
                               "p_value", "conf_low", "conf_high"))
  part <- .fms_unpack(coef(fms_fit), fms_fit$spec)$profiles[[2L]]
  s <- fms_fit$covariate_moments$profiles[[2L]][1L, 1L]
  factor_variance <- part$gamma[1L, 1L]^2 * s + part$psi[1L, 1L]
  y_variance <- part$slopes[, 1L]^2 * s + diag(part$sigma)
  pick <- function(parameter, kind) {
    standardized$estimate[standardized$profile == 2L & standardized$parameter == parameter &
                            standardized$standardization == kind]
  }
  expect_equal(pick("loading", "stdyx"), part$lambda[, 1L] * sqrt(factor_variance / y_variance))
  expect_equal(pick("loading", "std"), part$lambda[, 1L] * sqrt(factor_variance))
  expect_equal(pick("factor_regression", "stdyx"), part$gamma[1L, 1L] * sqrt(s / factor_variance))
  expect_equal(pick("factor_regression", "stdy"), part$gamma[1L, 1L] / sqrt(factor_variance))
  expect_equal(pick("direct_effect", "stdyx"), part$kappa[3L, 1L] * sqrt(s / y_variance[3L]))
  expect_equal(pick("direct_effect", "std"), part$kappa[3L, 1L])
  expect_equal(pick("unique_variance", "stdyx"), part$theta / y_variance)
  expect_equal(pick("factor_covariance", "std"), part$psi[1L, 1L] / factor_variance)
  mine <- subset(r_squared, profile == 2L)
  expect_identical(mine$variable, c(fms_vars, "factor_1"))
  expect_equal(mine$r_squared, c(1 - part$theta / y_variance, 1 - part$psi[1L, 1L] / factor_variance))
  expect_true(all(mine$standard_error > 0))
})

test_that("one profile of one factor is factanal(): loadings and regression scores", {
  one <- fmm(fms_data, fms_vars, n_profiles = 1, n_factors = 1, n_starts = 1, seed = 1,
             tol = 1e-13, max_iter = 5000)
  reference <- stats::factanal(fms_data[fms_vars], 1L, scores = "regression")
  standardized <- subset(get_results(one, "standardized"), standardization == "stdyx")
  sign <- sign(sum(reference$loadings[, 1L]))
  expect_equal(subset(standardized, parameter == "loading")$estimate,
               sign * unname(reference$loadings[, 1L]), tolerance = 1e-5)
  expect_equal(subset(standardized, parameter == "unique_variance")$estimate,
               unname(reference$uniquenesses), tolerance = 1e-5)
  expect_equal(get_results(one, "r_squared")$r_squared, unname(1 - reference$uniquenesses),
               tolerance = 1e-5)
  # factanal() standardizes by the n - 1 variances, the model by the n ones.
  scores <- get_results(one, "factor_scores")
  expect_equal(scores$score, sign * unname(reference$scores[, 1L]) * sqrt(400 / 399),
               tolerance = 1e-5)
  expect_equal(scores$profile_score, scores$score)
  expect_true(all(scores$profile == 1L))
})

test_that("the standard errors of a factor mixture's standardized table are its own inference's", {
  plain <- fmm(fms_data, fms_vars, n_profiles = 2, intercepts = "equal",
               factor_variances = "varying", n_starts = 4, seed = 1, tol = 1e-12,
               max_iter = 5000)
  view <- .fms_view(plain)
  expect_null(view$no_inference)
  # The same information in two parameterizations: the loadings are
  # coordinates of both.
  errors <- sqrt(diag(.fms_vcov(view, "observed")))
  own <- get_results(plain, "loadings")
  expect_equal(unname(errors[grepl("^loading", names(errors))]),
               own$standard_error[2:5], tolerance = 1e-4)
  std <- subset(get_results(plain, "standardized"), parameter == "loading" &
                  standardization == "std" & profile == 1L)
  expect_equal(std$unstandardized, own$loading[1:5])
  expect_true(all(is.finite(std$standard_error)))
  # Neither table is part of "all": summaries are what they were.
  expect_false(any(c("standardized", "factor_scores") %in% names(get_results(plain, "all"))))
})

test_that("a seed reproduces the fit and leaves the caller's random numbers alone", {
  set.seed(99)
  before <- .Random.seed
  again <- fmm(fms_data, fms_vars, n_profiles = 2, intercepts = "equal",
               profile_covariates = "x", factor_regressions = "factor_1 ~ w",
               direct_effects = "y3 ~ w", n_starts = 6, seed = 1)
  expect_identical(.Random.seed, before)
  expect_equal(coef(again), coef(fms_fit), tolerance = 1e-10)
})

test_that("one profile with regressions is a single-group structural equation model", {
  single <- fmm(fms_data, fms_vars, n_profiles = 1, intercepts = "equal",
                factor_regressions = "factor_1 ~ w + x", n_starts = 1, seed = 1)
  expect_true(single$converged)
  # 5 intercepts, 4 loadings, 5 unique variances, a residual variance, 2 slopes.
  expect_identical(single$n_parameters, 17L)
  expect_identical(nrow(get_results(single, "coefficients")), 17L)
})

test_that("arguments that define no model are refused by class", {
  call <- function(...) fmm(fms_data, fms_vars, n_profiles = 2, intercepts = "equal", ...,
                            n_starts = 3, seed = 1)
  expect_error(call(profile_covariates = "absent"), class = "latents_bad_data")
  expect_error(call(profile_covariates = "y1"), class = "latents_bad_argument")
  expect_error(call(factor_regressions = "factor_1 w"), class = "latents_bad_argument")
  expect_error(call(factor_regressions = "factor_9 ~ w"), class = "latents_bad_argument")
  expect_error(call(factor_regressions = list("factor_1 ~ w" = "free")),
               class = "latents_bad_argument")
  expect_error(call(factor_regressions = c("factor_1 ~ w", "factor_1 ~ w")),
               class = "latents_bad_argument")
  expect_error(call(direct_effects = "w ~ x"), class = "latents_bad_argument")
  expect_error(call(direct_effects = "y1 ~ factor_1"), class = "latents_bad_argument")
  expect_error(call(profile_covariates = "x", weights = rep(1, 400)),
               class = "latents_bad_argument")
  expect_error(call(factor_regressions = "factor_1 ~ w",
                    direct_effects = paste(fms_vars, "~ w")), class = "latents_unidentified")
  expect_error(fmm(fms_data, fms_vars, n_profiles = 2, n_factors = 2,
                   factor_regressions = "factor_2 ~ factor_1", n_starts = 2),
               class = "latents_unidentified")
  named <- list(a = c("y1", "y2", "y3"), b = c("y4", "y5"))
  expect_error(fmm(fms_data, fms_vars, n_profiles = 2, n_factors = named,
                   factor_regressions = c("b ~ a", "a ~ b"), n_starts = 2),
               class = "latents_unidentified")
  expect_error(fmm(fms_data, fms_vars, n_profiles = 1, profile_covariates = "x"),
               class = "latents_bad_argument")
  incomplete <- fms_data
  incomplete$x[3L] <- NA
  expect_error(fmm(incomplete, fms_vars, n_profiles = 2, profile_covariates = "x"),
               class = "latents_bad_data")
  expect_error(fmm(fms_data, fms_vars, n_profiles = 2, profile_covariates = "x",
                   categorical = fms_vars), class = "latents_bad_argument")
  expect_error(get_results(fms_fit, "nothing"), class = "latents_bad_argument")
})

test_that("a fit at a boundary or short of a maximum has no Wald covariance", {
  bound <- fms_fit
  bound$boundary <- TRUE
  expect_error(vcov(bound), class = "latents_boundary_fit")
  expect_true(all(is.na(get_results(bound, "coefficients")$standard_error)))
  expect_warning(.fms_warn(bound), class = "latents_boundary")
  short <- fms_fit
  short$converged <- FALSE
  expect_error(vcov(short), class = "latents_no_converge")
  expect_warning(.fms_warn(short), class = "latents_unconverged")
  flat <- fms_fit
  flat$information <- NULL
  expect_error(vcov(flat), class = "latents_boundary_fit")
})

test_that("a trial point without a likelihood is refused to the search, not to the caller", {
  expect_error(.fms_chol(matrix(c(1, 2, 2, 1), 2L)), class = "fms_no_likelihood")
  expect_equal(.fms_chol(diag(2)), diag(2))
  # A start from which nothing can be evaluated ends as a failed start with
  # its reason, and the fit goes on from the others.
  overflow <- coef(fms_fit)
  overflow[grepl("^log_uniqueness", names(overflow))] <- 800
  problem <- .fms_problem(fms_fit$spec, fms_fit$frame)
  found <- .fms_search(.fms_phi(overflow, problem), problem, max_iter = 5L)
  expect_identical(found$log_likelihood, -Inf)
  expect_false(found$converged)
  expect_match(found$error, "no finite log likelihood")
})

test_that("missing indicators are integrated out and incomplete rows kept", {
  holed <- fms_data
  holed$y2[c(3L, 50L, 51L)] <- NA
  holed$y5[c(3L, 120L)] <- NA
  expect_error(fmm(holed, fms_vars, n_profiles = 2, intercepts = "equal",
                   profile_covariates = "x", n_starts = 3, seed = 1))
  fit <- fmm(holed, fms_vars, n_profiles = 2, intercepts = "equal",
             profile_covariates = "x", n_starts = 3, seed = 1, missing = "fiml")
  expect_true(fit$converged)
  expect_identical(nobs(fit), 400L)
  expect_identical(length(fit$frame$patterns), 4L)
  expect_identical(nrow(get_results(fit, "factor_scores")), 400L)
})

test_that("the loadings plot is a ggplot", {
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fms_fit), "ggplot")
})
