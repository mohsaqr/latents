# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The methods of a mixture with normal random effects of the clusters (class
# latents_multilevel_random) that test-multilevel-random.R does not reach:
# nobs(), confint(), summary() and the summary's as.data.frame() and
# get_results(). The estimates themselves are compared there (coef(), vcov(),
# logLik()); here each method's own output is set against a reference.
#
# Data (tests/equivalence/data, written by fixtures/make-multilevel-random.R):
#   multilevel-random-rega.csv   1000 rows in 100 clusters: y, x, w
#   multilevel-random-lpa.csv    800 rows in 80 clusters: y1-y4
#   multilevel-random-ex106.csv  1000 rows in 110 clusters: u1-u6 (User's Guide 10.6)
# References:
#   Mplus 9.1.1 Demo   TYPE = TWOLEVEL MIXTURE, ALGORITHM = INTEGRATION, MLR, the
#                      finer runs (40 integration points): a two-class regression
#                      mixture with a random intercept (reg09_a_fine), a two-profile
#                      LPA (ml04_lpa_fine) and a two-class LCA (ml04_lca2_fine) with
#                      a random class logit. Estimates and standard errors:
#                      fixtures/multilevel-random-mplus.json; the numbers of
#                      observations and clusters, AIC, BIC and the adjusted BIC:
#                      fixtures/methods-fit-mplus.json.
#   lme4               lmer()'s maximum likelihood fit of the one-class random
#                      intercept model: its Wald intervals, group count, AIC, BIC,
#                      coefficient table and variance components.
# Tolerances: against Mplus those of test-multilevel-random.R for its finer runs
# (log likelihood 1.6e-3; an estimate 5e-4 plus 2% of its robust standard error;
# a robust standard error, latents' times sqrt((G - 1) / G), within 1.5% plus
# 5e-4), an information criterion twice the log likelihood's plus the rounding
# of the printed criterion (3.7e-3); against lme4 those shown there (estimates
# 1e-4, standard errors 1e-3 relative).

mplus <- reference_fixture("fixtures/multilevel-random-mplus.json")
mplus_fit <- reference_fixture("fixtures/methods-fit-mplus.json")
nobs_covers <- "nobs.latents_multilevel_random()"
confint_covers <- "confint.latents_multilevel_random()"
summary_covers <- "summary.latents_multilevel_random()"
table_covers <- c("summary.latents_multilevel_random()",
                  "as.data.frame.summary_latents_multilevel_random()")
results_covers <- c("summary.latents_multilevel_random()",
                    "get_results.summary_latents_multilevel_random()")

random_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("multilevel-random-%s.csv", name))))
}
printed_fit <- function(run) mplus_fit$fit[mplus_fit$fit$run == run, ]

# The header of a summary and its information criteria against what Mplus
# prints of the sample and the fit.
expect_mplus_fit <- function(fit, run) {
  printed <- printed_fit(run)
  expect_reference(nobs(fit), as.integer(printed$n_clusters), reference = mplus_fit,
                   covers = nobs_covers, tolerance = 0,
                   quantity = sprintf("number of clusters, %s", run))
  result <- summary(fit)
  expect_reference(c(result$n_observations, result$n_clusters, result$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_clusters, printed$n_parameters)),
                   reference = mplus_fit, covers = summary_covers, tolerance = 0,
                   key = c("observations", "clusters", "free parameters"),
                   quantity = sprintf("sample and free parameters of summary(), %s", run))
  expect_reference(result$log_likelihood, printed$log_likelihood, reference = mplus_fit,
                   covers = summary_covers, tolerance = 1.6e-3,
                   quantity = sprintf("log likelihood of summary(), %s", run))
  expect_reference(c(aic = result$aic, bic = result$bic_individual),
                   c(aic = printed$aic, bic = printed$bic), reference = mplus_fit,
                   covers = summary_covers, tolerance = 3.7e-3,
                   quantity = sprintf("AIC and BIC of summary(), %s", run),
                   note = "Mplus's BIC counts the observations: latents' bic_individual (bic counts the clusters)")
  criteria <- as.data.frame(get_results(result, "information_criteria"))
  expect_reference(c(aic = criteria$aic, bic = criteria$bic_individual,
                     sabic = criteria$sabic_individual),
                   c(aic = printed$aic, bic = printed$bic, sabic = printed$sabic),
                   reference = mplus_fit, covers = results_covers, tolerance = 3.7e-3,
                   quantity = sprintf("AIC, BIC and adjusted BIC of the summary's information criteria, %s",
                                      run))
  table <- as.data.frame(result, what = "fit")
  expect_reference(c(table$n_observations, table$n_clusters, table$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_clusters, printed$n_parameters)),
                   reference = mplus_fit, covers = table_covers, tolerance = 0,
                   key = c("observations", "clusters", "free parameters"),
                   quantity = sprintf("sample and free parameters of the summary's fit table, %s", run))
  expect_reference(table$log_likelihood, printed$log_likelihood, reference = mplus_fit,
                   covers = table_covers, tolerance = 1.6e-3,
                   quantity = sprintf("log likelihood of the summary's fit table, %s", run))
}

test_that("a two-class regression mixture with a random intercept has Mplus's sample, fit and coefficient table", {
  skip_on_cran()
  data <- random_data("rega")
  fit <- mixture_regression(y ~ x + w, data, n_classes = 2, id = "clus", n_starts = 4, seed = 1,
                            common = ~ w, random = "intercept")
  expect_mplus_fit(fit, "reg09_a_fine")
  rows <- mplus$parameters[mplus$parameters$run == "rega_fine", ]
  theirs <- function(level, class, header, name, column) {
    at <- rows$level == level & rows$class == class & rows$header == header & rows$name == name
    stopifnot("one Mplus row" = sum(at) == 1L)
    rows[[column]][at]
  }
  n_clusters <- nobs(fit)
  table <- as.data.frame(summary(fit, vcov_type = "robust"), what = "coefficients")
  ours <- function(term, class) table[table$block == "coefficient" & table$term == term &
                                        (is.na(class) | table$class %in% class), ]
  # Mplus's class of each latents class: the nearer intercept.
  intercepts <- vapply(c("1", "2"), \(class) theirs("Between", class, "Intercepts", "Y", "estimate"),
                       numeric(1))
  mplus_class <- vapply(1:2, \(class) names(which.min(abs(intercepts - ours("(Intercept)", class)$estimate))),
                        character(1))
  expect_setequal(mplus_class, c("1", "2"))
  compared <- list(
    list("intercept, class 1", ours("(Intercept)", 1L), "Between", mplus_class[[1L]], "Intercepts", "Y"),
    list("intercept, class 2", ours("(Intercept)", 2L), "Between", mplus_class[[2L]], "Intercepts", "Y"),
    list("slope of x, class 1", ours("x", 1L), "Within", mplus_class[[1L]], "Y.ON", "X"),
    list("slope of x, class 2", ours("x", 2L), "Within", mplus_class[[2L]], "Y.ON", "X"),
    list("slope of w, all classes", ours("w", NA), "Between", "1", "Y.ON", "W"))
  expect_true(all(vapply(compared, \(one) nrow(one[[2L]]) == 1L, logical(1))))
  key <- vapply(compared, `[[`, character(1), 1L)
  estimate <- vapply(compared, \(one) theirs(one[[3L]], one[[4L]], one[[5L]], one[[6L]], "estimate"), numeric(1))
  error <- vapply(compared, \(one) theirs(one[[3L]], one[[4L]], one[[5L]], one[[6L]], "se"), numeric(1))
  robust <- vapply(compared, \(one) one[[2L]]$standard_error, numeric(1)) * sqrt((n_clusters - 1) / n_clusters)
  invisible(lapply(seq_along(compared), function(i) {
    expect_reference(compared[[i]][[2L]]$estimate, estimate[[i]], reference = mplus,
                     covers = table_covers, tolerance = 5e-4 + 0.02 * robust[[i]],
                     quantity = sprintf("estimate in the summary's coefficient table: %s, rega_fine", key[[i]]))
    expect_reference(robust[[i]], error[[i]], reference = mplus, covers = table_covers,
                     tolerance = 5e-4 + 0.015 * error[[i]],
                     quantity = sprintf("robust standard error in the summary's coefficient table: %s, rega_fine",
                                        key[[i]]),
                     note = "latents' robust error times sqrt((G - 1) / G): Mplus's MLR sandwich has no CR1 factor")
  }))
  # The variance of the random intercept and the residual variances, from the
  # summary's own tables.
  result <- summary(fit, vcov_type = "robust")
  random <- as.data.frame(get_results(result, "random_effects"))
  expect_reference(random$variance, theirs("Between", "1", "Residual.Variances", "Y", "estimate"),
                   reference = mplus, covers = results_covers,
                   tolerance = 5e-4 + 0.02 * theirs("Between", "1", "Residual.Variances", "Y", "se"),
                   quantity = "variance of the random intercept in the summary's random effects, rega_fine")
  residual <- as.data.frame(get_results(result, "residual_variances"))
  expect_reference(residual$variance[order(residual$class)],
                   vapply(mplus_class, \(class) theirs("Within", class, "Residual.Variances", "Y", "estimate"),
                          numeric(1)),
                   reference = mplus, covers = results_covers,
                   tolerance = 5e-4 + 0.02 * max(rows$se[rows$level == "Within" & rows$header == "Residual.Variances"]),
                   key = c("class 1", "class 2"),
                   quantity = "residual variances in the summary's table, rega_fine")
})

test_that("profile and class models with a random class logit have Mplus's sample and fit", {
  skip_on_cran()
  profiles <- multilpa(random_data("lpa"), paste0("y", 1:4), "clus", n_profiles = 2,
                       random_membership = TRUE, variance_model = "varying", n_starts = 4, seed = 1)
  expect_mplus_fit(profiles, "ml04_lpa_fine")
  classes <- multilca(random_data("ex106"), paste0("u", 1:6), "clus", random_membership = TRUE,
                      n_starts = 4, seed = 1, n_profiles = 2)
  expect_mplus_fit(classes, "ml04_lca2_fine")
})

test_that("with one class the methods are lmer's maximum likelihood fit", {
  skip_on_cran()
  skip_without_reference("lme4")
  data <- random_data("rega")
  fit <- mixture_regression(y ~ x + w, data, n_classes = 1, id = "clus", random = "intercept",
                            n_starts = 1, seed = 1)
  mixed <- lme4::lmer(y ~ x + w + (1 | clus), data, REML = FALSE,
                      control = lme4::lmerControl(optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-12)))
  terms <- c("(Intercept)", "x", "w")
  names <- sprintf("coefficient.%s.class_1", terms)
  groups <- as.integer(lme4::ngrps(mixed))
  expect_reference(nobs(fit), groups, reference = "lme4", covers = nobs_covers, tolerance = 0,
                   quantity = "number of clusters (lme4's groups), one class")
  invisible(lapply(c(0.95, 0.90), function(level) {
    ours <- confint(fit, parm = names, level = level)
    theirs <- stats::confint(mixed, parm = "beta_", method = "Wald", level = level)
    expect_reference(c(ours$conf_low, ours$conf_high), unname(as.vector(theirs[terms, ])),
                     reference = "lme4", covers = confint_covers, tolerance = 5e-4,
                     key = c(paste("lower", terms), paste("upper", terms)),
                     quantity = sprintf("Wald limits of the fixed effects, level %g, one class", level))
    expect_reference(ours$estimate, unname(lme4::fixef(mixed)[terms]), reference = "lme4",
                     covers = confint_covers, tolerance = 1e-4, key = terms,
                     quantity = sprintf("estimates beside the limits of confint(), level %g", level))
  }))
  result <- summary(fit)
  likelihood <- stats::logLik(mixed)
  expect_reference(c(result$n_observations, result$n_clusters, result$n_parameters),
                   as.integer(c(stats::nobs(mixed), groups, attr(likelihood, "df"))),
                   reference = "lme4", covers = summary_covers, tolerance = 0,
                   key = c("observations", "clusters", "free parameters"),
                   quantity = "sample and free parameters of summary(), one class")
  expect_reference(c(log_likelihood = result$log_likelihood, aic = result$aic,
                     bic = result$bic_individual),
                   c(log_likelihood = as.numeric(likelihood), aic = stats::AIC(mixed),
                     bic = stats::BIC(mixed)),
                   reference = "lme4", covers = summary_covers, tolerance = 2e-6,
                   quantity = "log likelihood, AIC and BIC of summary(), one class",
                   note = "lme4's BIC counts the observations: latents' bic_individual")
  table <- as.data.frame(result, what = "coefficients")
  table <- table[match(names, table$parameter), ]
  theirs <- stats::coef(summary(mixed))[terms, ]
  expect_reference(table$estimate, unname(theirs[, "Estimate"]), reference = "lme4",
                   covers = table_covers, tolerance = 1e-4, key = terms,
                   quantity = "estimates of the summary's coefficient table, one class")
  expect_reference(table$standard_error, unname(theirs[, "Std. Error"]), reference = "lme4",
                   covers = table_covers, tolerance = 1e-3, measure = "relative", key = terms,
                   quantity = "standard errors of the summary's coefficient table, one class")
  expect_reference(table$statistic, unname(theirs[, "t value"]), reference = "lme4",
                   covers = table_covers, tolerance = 2e-3, measure = "relative", key = terms,
                   quantity = "Wald statistics of the summary's coefficient table, one class")
  spread <- as.data.frame(lme4::VarCorr(mixed))
  random <- as.data.frame(get_results(result, "random_effects"))
  residual <- as.data.frame(get_results(result, "residual_variances"))
  expect_reference(c(random$standard_deviation, residual$sd), spread$sdcor, reference = "lme4",
                   covers = results_covers, tolerance = 1e-4,
                   key = c("random intercept", "residual"),
                   quantity = "standard deviations in the summary's random-effect and residual tables")
  expect_reference(c(random$variance, residual$variance), spread$vcov, reference = "lme4",
                   covers = results_covers, tolerance = 4e-4,
                   key = c("random intercept", "residual"),
                   quantity = "variances in the summary's random-effect and residual tables")
  fit_table <- as.data.frame(get_results(result, "fit"))
  expect_reference(c(fit_table$log_likelihood, fit_table$aic, fit_table$bic_individual),
                   c(as.numeric(likelihood), stats::AIC(mixed), stats::BIC(mixed)),
                   reference = "lme4", covers = results_covers, tolerance = 2e-6,
                   key = c("log likelihood", "AIC", "BIC"),
                   quantity = "log likelihood, AIC and BIC of the summary's fit table, one class")
})
