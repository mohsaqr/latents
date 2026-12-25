# Factor mixtures whose factors and residuals are not normal:
# fmm(distribution = "t", "skew_normal", "skew_t")
# (R/factor-mixture-distribution.R and the structural engine it extends).

fmd_rows <- function(n = 400L, seed = 21L, df = 5, skew = c(1.4, -1.1)) {
  withr::with_seed(seed, {
    class <- stats::rbinom(n, 1L, 0.5) + 1L
    w <- stats::rgamma(n, df / 2, df / 2)
    u <- abs(stats::rnorm(n))
    f <- c(0, 3.2)[class] + (skew[class] * u + stats::rnorm(n)) / sqrt(w)
    y <- outer(f, c(1, 0.8, 0.7, 0.9)) +
      matrix(stats::rnorm(n * 4L, sd = 0.6), n, 4L) / sqrt(w)
    data <- data.frame(y, x = stats::rnorm(n))
    names(data)[1:4] <- paste0("y", 1:4)
    data
  })
}
fmd_vars <- paste0("y", 1:4)
fmd_data <- fmd_rows()
fmd_fit <- quietly(fmm(fmd_data, fmd_vars, n_profiles = 2, intercepts = "equal",
                       distribution = "skew_t", n_starts = 6, seed = 1))

test_that("`distribution` is the last argument and \"normal\" is the fit without it", {
  expect_identical(names(formals(fmm))[[length(formals(fmm))]], "distribution")
  expect_identical(eval(formals(fmm)$distribution), c("normal", "t", "skew_normal", "skew_t"))
  plain <- fmm(fmd_data, fmd_vars, n_profiles = 2, n_starts = 3, seed = 1)
  named <- fmm(fmd_data, fmd_vars, n_profiles = 2, n_starts = 3, seed = 1,
               distribution = "normal")
  expect_identical(class(named), class(plain))
  expect_identical(logLik(named), logLik(plain))
  expect_identical(get_results(named, "loadings"), get_results(plain, "loadings"))
  expect_identical(get_results(named, "unique_variances"), get_results(plain, "unique_variances"))
  expect_identical(named$subject_posteriors, plain$subject_posteriors)
  with_covariate <- fmm(fmd_data, fmd_vars, n_profiles = 2, intercepts = "equal",
                        profile_covariates = "x", n_starts = 3, seed = 1)
  named <- fmm(fmd_data, fmd_vars, n_profiles = 2, intercepts = "equal",
               profile_covariates = "x", n_starts = 3, seed = 1, distribution = "normal")
  expect_identical(coef(named), coef(with_covariate))
  expect_identical(vcov(named), vcov(with_covariate))
  expect_null(with_covariate$distribution)
  expect_null(with_covariate$spec$distribution)
})

test_that("a skew-t factor mixture is a converged fit with its skews and degrees of freedom", {
  expect_s3_class(fmd_fit, "latents_fmm_structural")
  expect_true(fmd_fit$converged)
  expect_identical(fmd_fit$distribution, "skew_t")
  # 4 intercepts, 4 loadings, 4 unique variances, a factor mean, two skews,
  # two degrees of freedom and a logit.
  expect_identical(fmd_fit$n_parameters, 18L)
  expect_identical(attr(logLik(fmd_fit), "df"), 18L)
  expect_identical(nobs(fmd_fit), 400L)
  # The normal model is this one with no skew and infinite degrees of freedom.
  expect_gt(fmd_fit$log_likelihood, fmd_fit$base_log_likelihood)
  expect_length(coef(fmd_fit), 18L)
  expect_identical(dim(vcov(fmd_fit)), c(18L, 18L))
  expect_true(all(c("factor_skew[profile_1,factor_1]", "factor_skew[profile_2,factor_1]",
                    "log_df[profile_1]", "log_df[profile_2]") %in% names(coef(fmd_fit))))
  expect_identical(rownames(vcov(fmd_fit)), names(coef(fmd_fit)))
})

test_that("the tables hold the skews and the degrees of freedom", {
  skews <- get_results(fmd_fit, "skews")
  expect_identical(nrow(skews), 2L)
  expect_true(all(c("profile", "variable", "skew", "standard_error") %in% names(skews)))
  expect_identical(skews$variable, rep("factor_1", 2L))
  expect_true(all(is.finite(skews$skew)))
  expect_true(all(is.finite(skews$standard_error) & skews$standard_error > 0))
  df <- get_results(fmd_fit, "degrees_of_freedom")
  expect_identical(names(df), c("profile", "df", "standard_error", "conf_low", "conf_high",
                                "estimated", "at_bound"))
  expect_true(all(df$estimated))
  expect_true(all(df$df > 1 & df$df < 200))
  expect_true(all(df$conf_low < df$df & df$conf_high > df$df))
  expect_true(all(is.finite(df$standard_error) & df$standard_error > 0))
  coefficients <- get_results(fmd_fit, "coefficients")
  expect_true(all(c("skew", "df") %in% coefficients$parameter))
  expect_identical(coefficients$estimate[coefficients$parameter == "df"], df$df)
  expect_false("factor_scores" %in% .fms_tables(fmd_fit))
  expect_error(get_results(fmd_fit, "standardized"))
  expect_output(print(fmd_fit), "skew-t")
  expect_output(print(fmd_fit), "Degrees of freedom: .* \\(varying\\)")
  expect_output(print(summary(fmd_fit)), "skew")
})

test_that("the analytic gradient is the derivative of the log likelihood", {
  skip_if_not_installed("numDeriv")
  check <- function(fit) {
    theta <- coef(fit) + 0.02
    found <- .fms_evaluate(theta, fit$spec, fit$frame, scores = TRUE)
    numeric <- numDeriv::grad(function(point) {
      .fms_evaluate(point, fit$spec, fit$frame, gradient = FALSE)$log_likelihood
    }, theta)
    expect_equal(found$gradient, numeric, tolerance = 1e-6)
    expect_equal(colSums(found$scores), found$gradient, tolerance = 1e-10)
    expect_equal(sum(found$row_log_likelihood), found$log_likelihood)
  }
  check(fmd_fit)
  # Skews of the residuals, one df, a covariate of the profile and missing
  # values: every other branch of the likelihood.
  holes <- fmd_data
  holes$y2[c(3, 40, 77, 200)] <- NA
  holes$y4[c(5, 40, 150)] <- NA
  check(quietly(fmm(holes, fmd_vars, n_profiles = 2, distribution = "skew_t",
                    skew = "indicators", df = "equal", profile_covariates = "x",
                    missing = "fiml", n_starts = 3, seed = 1)))
  check(quietly(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "skew_normal",
                    n_starts = 3, seed = 1)))
})

test_that("`df` and `skew` choose what is estimated", {
  fixed <- quietly(fmm(fmd_data, fmd_vars, n_profiles = 2, intercepts = "equal",
                       distribution = "t", df = 7, n_starts = 3, seed = 1))
  # No skews, no free degrees of freedom: the parameters of the normal model.
  expect_identical(fixed$n_parameters, 14L)
  df <- get_results(fixed, "degrees_of_freedom")
  expect_identical(df$df, c(7, 7))
  expect_false(any(df$estimated))
  expect_true(all(is.na(df$standard_error)))
  expect_false("skews" %in% .fms_tables(fixed))
  expect_output(print(fixed), "\\(fixed\\)")

  shared <- quietly(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "skew_t",
                        skew = "indicators", df = "equal", n_starts = 3, seed = 1))
  df <- get_results(shared, "degrees_of_freedom")
  expect_identical(df$df[[1L]], df$df[[2L]])
  expect_identical(nrow(get_results(shared, "skews")), 8L)
  expect_identical(unique(get_results(shared, "skews")$variable), fmd_vars)
  # 8 intercepts, 4 loadings, 4 unique variances, 8 skews, one df, a logit.
  expect_identical(shared$n_parameters, 26L)

  normal_tails <- quietly(fmm(fmd_data, fmd_vars, n_profiles = 2, intercepts = "equal",
                              distribution = "skew_normal", n_starts = 3, seed = 1))
  expect_false("degrees_of_freedom" %in% .fms_tables(normal_tails))
  expect_identical(normal_tails$n_parameters, 16L)
})

test_that("simulate() draws from the fitted distribution", {
  drawn <- simulate(fmd_fit, seed = 4, n = 4000)
  expect_identical(simulate(fmd_fit, seed = 4, n = 50), simulate(fmd_fit, seed = 4, n = 50))
  values <- as.matrix(as.data.frame(drawn)[fmd_vars])
  expect_identical(nrow(values), 4000L)
  # Heavy tails: more rows beyond four robust standard deviations than a
  # normal mixture of 4000 rows has (about none).
  centred <- abs(values[, 1L] - stats::median(values[, 1L])) / stats::mad(values[, 1L])
  expect_true(all(is.finite(values)))
  expect_gt(sum(centred > 4), 0L)
})

test_that("what the model does not fit is refused by name", {
  refused <- function(...) {
    expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "skew_t", ...),
                 class = "latents_unsupported_distribution")
  }
  refused(cluster = "x")
  refused(rotation = "geomin", n_factors = 2)
  refused(factor_regressions = "factor_1 ~ x")
  refused(direct_effects = "y3 ~ x")
  refused(strata = "x")
  expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "t",
                   categorical = "y1"), class = "latents_unsupported_distribution")
  expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "t",
                   categorical = "y1"), class = "latents_bad_argument")
  expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "skew_t",
                   variance_model = "isotropic"), class = "latents_bad_argument")
  expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, distribution = "cauchy"),
               class = "latents_bad_argument")
})

test_that("`df` and `skew` are checked", {
  bad <- function(...) {
    expect_error(fmm(fmd_data, fmd_vars, n_profiles = 2, n_starts = 2, seed = 1, ...),
                 class = "latents_bad_argument")
  }
  bad(distribution = "skew_normal", df = 5)
  bad(distribution = "t", skew = "indicators")
  bad(distribution = "t", df = 0)
  bad(distribution = "t", df = "free")
  bad(distribution = "t", df = c(4, 5))
  bad(distribution = "skew_t", skew = "both")
  # A factor without variance has no skew of its own.
  bad(distribution = "skew_t", factor_variances = "zero")
  # `df` and `skew` belong to these distributions only.
  bad(df = 5)
})

test_that("the verbs of a factor mixture read a fit with a distribution", {
  posterior <- predict(fmd_fit, type = "posterior")
  expect_identical(nrow(posterior), 400L)
  again <- predict(fmd_fit, newdata = fmd_data[1:25, ], type = "posterior")
  expect_equal(as.matrix(again[grep("profile", names(again))]),
               as.matrix(posterior[1:25, grep("profile", names(posterior))]),
               tolerance = 1e-8, ignore_attr = TRUE)
  expect_identical(nrow(confint(fmd_fit)), 18L)
  inference <- parameter_inference(fmd_fit)
  expect_true(all(c("skew", "df") %in% inference$parameter))
  expect_identical(as.data.frame(fmd_fit, what = "skews"),
                   as.data.frame(get_results(fmd_fit, "skews")))
  robust <- get_results(fmd_fit, "degrees_of_freedom", vcov_type = "robust")
  expect_true(all(is.finite(robust$standard_error)))
  # The profiles renumbered: the same model, its skews and degrees of freedom
  # with their profiles.
  turned <- .fms_relabel(fmd_fit, 2:1)
  expect_equal(.fms_evaluate(turned$coefficients, turned$spec, turned$frame,
                             gradient = FALSE)$log_likelihood, fmd_fit$log_likelihood,
               tolerance = 1e-10)
  expect_equal(.fms_table(turned, "degrees_of_freedom")$df,
               rev(get_results(fmd_fit, "degrees_of_freedom")$df), tolerance = 1e-8)
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fmd_fit), "ggplot")
})
