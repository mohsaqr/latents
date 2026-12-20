# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures with a cluster factor and a random class logit,
# fmm(cluster = ) with one class of clusters, against Mplus 9.1.1 (and, at
# the end of the file, Latent GOLD 6.1) on four
# simulated datasets (test-two-level-factor-mixture.R compares the same model
# on the User's Guide data of ex10.4 alone). The data are drawn in base R by
# fmr_simulate_two_level() from the generating values of
# fmr_two_level_designs()$factor_equal (the between-factor mean by profile)
# and $factor_varying (intercepts and within-factor variance by profile):
# 60 clusters of 8 (seed 201) and 40 clusters of 15 (seed 202) each, stored in
# data/two-level-factor-mixture/cluster-factor-<case>.dat. The stored
# reference and its inputs are written by
# fixtures/make-two-level-factor-mixture-cluster-factor.R.
#
# Mplus integrates the cluster factor and the random class logit by
# Gauss-Hermite sums of 50 points each without adaptation (LEARNINGS: its
# default rule and its adaptive rule carry an integration error in these
# models), and starts from the estimates of fmm() rounded to two decimals
# (STARTS = 0): random starts under this rule do not finish. It iterates
# from there to its own maximum.
#
# Tolerances: Mplus prints three decimals, so 1e-3 for the log likelihood,
# the estimates and the standard errors up to 0.25, and 0.5% for the larger
# standard errors (the class logit and its variance, and intercepts at 40
# clusters); the parameter count and the sizes are equal. These are tighter
# than those of test-two-level-factor-mixture.R (0.01, 5e-3, 5e-3 or 2%),
# whose Mplus runs searched from random starts.

# Standard errors: each case ran twice in Mplus. ESTIMATOR = ML with
# INFORMATION = OBSERVED is compared with vcov(type = "observed"). ESTIMATOR =
# MLR is a sandwich over clusters without a small-sample factor;
# vcov(type = "robust") multiplies the same sandwich by G / (G - 1) for G
# clusters (LEARNINGS, "Mplus MLR is CR0"), and the comparison divides that
# factor out, which matters at 40 clusters (1.3% of a standard error).

cf_mplus <- reference_fixture("fixtures/two-level-factor-mixture-cluster-factor-mplus.json")
cf_designs <- fmr_two_level_designs()
cf_vars <- paste0("y", 1:5)
cf_design <- function(case) if (startsWith(case, "equal")) "factor_equal" else "factor_varying"
cf_data <- lapply(stats::setNames(nm = cf_mplus$fit$design), function(case) {
  utils::read.table(reference_data(file.path(
    "data", "two-level-factor-mixture", sprintf("cluster-factor-%s.dat", case))), header = TRUE)
})
cf_fits <- lapply(stats::setNames(nm = names(cf_data)), function(case) {
  do.call(fmm, c(list(cf_data[[case]], cf_vars, n_profiles = 2, cluster = "cluster", seed = 1),
                 cf_designs[[cf_design(case)]]$arguments))
})
cf_fit_covers <- c("fmm()", "logLik.latents_fmm_two_level()")
cf_table_covers <- c("fmm()", "get_results.latents_fmm_two_level()",
                     "as.data.frame.latents_fmm_two_level()")
# The factor that turns the robust standard error of latents into Mplus's.
cf_mlr <- function(case) {
  n_clusters <- length(unique(cf_data[[case]]$cluster))
  stopifnot("Mplus counted the same clusters" =
              n_clusters == cf_mplus$fit$n_clusters[cf_mplus$fit$design == case])
  sqrt((n_clusters - 1) / n_clusters)
}

test_that("four datasets were compared, two of each model", {
  expect_identical(cf_mplus$fit$design,
                   c("equal_60x8", "equal_40x15", "varying_60x8", "varying_40x15"))
})

test_that("the log likelihoods, parameter counts and sizes match Mplus", {
  frame <- function(column, values) {
    stats::setNames(data.frame(names(cf_fits), unname(values)), c("design", column))
  }
  expect_reference(frame("log_likelihood", vapply(cf_fits, \(fit) as.numeric(logLik(fit)), 1)),
                   cf_mplus$fit[c("design", "log_likelihood")], reference = cf_mplus,
                   covers = cf_fit_covers, tolerance = 1e-3, key = "design",
                   quantity = "log likelihood, simulated two-level factor mixture with a cluster factor")
  expect_reference(frame("log_likelihood_mlr", vapply(cf_fits, \(fit) as.numeric(logLik(fit)), 1)),
                   cf_mplus$fit[c("design", "log_likelihood_mlr")], reference = cf_mplus,
                   covers = cf_fit_covers, tolerance = 1e-3, key = "design",
                   quantity = "log likelihood of Mplus's MLR run, simulated two-level factor mixture with a cluster factor")
  expect_reference(frame("n_parameters",
                         vapply(cf_fits, \(fit) as.numeric(attr(logLik(fit), "df")), 1)),
                   cf_mplus$fit[c("design", "n_parameters")], reference = cf_mplus,
                   covers = cf_fit_covers, tolerance = 0, key = "design",
                   quantity = "number of free parameters, two-level factor mixture with a cluster factor")
  expect_reference(frame("n_observations", vapply(cf_fits, \(fit) as.numeric(nobs(fit)), 1)),
                   cf_mplus$fit[c("design", "n_observations")], reference = cf_mplus,
                   covers = "nobs.latents_fmm_two_level()", tolerance = 0, key = "design",
                   quantity = "number of observations, two-level factor mixture with a cluster factor")
})

# One row per free parameter of a fit: the table of coefficients, keyed by
# block, level, profile and indicator, with both standard errors.
cf_our_rows <- function(case) {
  table <- as.data.frame(cf_fits[[case]], vcov_type = "observed")
  robust <- as.data.frame(cf_fits[[case]], vcov_type = "robust")
  stopifnot("the two tables hold the same rows" = identical(table$estimate, robust$estimate))
  part <- function(value, shown) ifelse(shown & !is.na(value), paste0(" ", value), "")
  data.frame(key = paste0(table$block,
                          part(table$level, table$block %in% c("loading", "factor_variance")),
                          part(table$profile, TRUE), part(table$indicator, TRUE)),
             estimate = table$estimate, se = table$std_error,
             se_mlr = robust$std_error * cf_mlr(case))
}

# The Mplus rows under the same keys. The generating script gave Mplus's
# class 1 the start values of profile 2 and its class 2 (the reference, whose
# factor mean and logit are zero) those of profile 1. A parameter held equal
# across classes is printed once per class: the first is kept.
cf_their_rows <- function(case) {
  rows <- cf_mplus$parameters[cf_mplus$parameters$design == case, ]
  equal <- identical(cf_design(case), "factor_equal")
  item <- tolower(rows$parameter)
  profile <- 3L - suppressWarnings(as.integer(rows$class))
  by_profile <- function(name) if (equal) name else paste(name, profile)
  key <- ifelse(
    rows$section == "FW BY", paste("loading within", item), ifelse(
      rows$section == "FB BY", paste("loading between", item), ifelse(
        rows$section == "Residual Variances", paste("unique_variance", item), ifelse(
          rows$section == "Intercepts", paste(by_profile("intercept"), item), ifelse(
            rows$section == "Means" & rows$parameter == "FB", "factor_mean 2", ifelse(
              rows$section == "Means" & rows$parameter == "C#1", "profile_logit 2", ifelse(
                rows$section == "Variances" & rows$parameter == "FW",
                by_profile("factor_variance within"), ifelse(
                  rows$section == "Variances" & rows$parameter == "FB",
                  "factor_variance between", ifelse(
                    rows$section == "Variances" & rows$parameter == "C#1",
                    "profile_logit_variance 2", NA_character_)))))))))
  stopifnot("every printed row of Mplus has a key" = !anyNA(key))
  table <- data.frame(key = key, estimate = rows$estimate, se = rows$se, se_mlr = rows$se_mlr)
  table[!duplicated(table$key), ]
}

test_that("the estimates and standard errors match Mplus on every dataset", {
  invisible(lapply(names(cf_fits), function(case) {
    ours <- cf_our_rows(case)
    theirs <- cf_their_rows(case)
    expect_setequal(ours$key, theirs$key)
    expect_identical(nrow(theirs), as.integer(attr(logLik(cf_fits[[case]]), "df")))
    theirs <- theirs[match(ours$key, theirs$key), ]
    expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                     reference = cf_mplus, covers = cf_table_covers, tolerance = 1e-3,
                     key = "key",
                     quantity = sprintf("estimates, two-level factor mixture with a cluster factor, %s", case))
    compare_errors <- function(column, what, note) {
      large <- theirs[[column]] > 0.25
      pick <- function(table, rows) stats::setNames(table[rows, c("key", column)], c("key", "se"))
      expect_reference(pick(ours, !large), pick(theirs, !large), reference = cf_mplus,
                       covers = cf_table_covers, tolerance = 1e-3, key = "key", note = note,
                       quantity = sprintf("%s standard errors up to 0.25, two-level factor mixture with a cluster factor, %s", what, case))
      if (any(large)) {
        expect_reference(pick(ours, large), pick(theirs, large), reference = cf_mplus,
                         covers = cf_table_covers, tolerance = 5e-3, measure = "relative",
                         key = "key", note = note,
                         quantity = sprintf("%s standard errors above 0.25, two-level factor mixture with a cluster factor, %s", what, case))
      }
    }
    compare_errors("se", "observed-information", "Mplus ESTIMATOR = ML, INFORMATION = OBSERVED; it prints three decimals.")
    compare_errors("se_mlr", "robust", "Mplus ESTIMATOR = MLR; latents without the factor G / (G - 1).")
  }))
})

test_that("vcov() holds Mplus's standard errors of the parameters it prints as packed", {
  # Loadings, intercepts, the factor mean and the class logit are printed by
  # Mplus on the scale coef() holds them in.
  invisible(lapply(names(cf_fits), function(case) {
    fit <- cf_fits[[case]]
    theirs <- cf_their_rows(case)
    packed <- names(coef(fit))
    key <- sub("^logit ", "profile_logit ", gsub("profile_", "", gsub(".", " ", packed, fixed = TRUE)))
    shown <- grepl("^(loading|intercept|factor_mean|logit)\\.", packed)
    expect_true(all(key[shown] %in% theirs$key))
    theirs <- theirs[match(key[shown], theirs$key), ]
    compare <- function(type, column, factor, what) {
      expect_reference(
        data.frame(key = key[shown], se = sqrt(diag(vcov(fit, type = type)))[shown] * factor),
        stats::setNames(theirs[c("key", column)], c("key", "se")), reference = cf_mplus,
        covers = "vcov.latents_fmm_two_level()", tolerance = 1e-3, key = "key",
        note = "Mplus prints three decimals.",
        quantity = sprintf("%s standard errors of loadings, intercepts, factor mean and class logit, %s", what, case))
    }
    compare("observed", "se", 1, "observed-information")
    compare("robust", "se_mlr", cf_mlr(case), "robust (without G / (G - 1))")
  }))
})

# ---- Latent GOLD ------------------------------------------------------------

# Latent GOLD 6.1 states the model with intercepts by class: two group-level
# continuous factors (the cluster factor; the effect of the class logit) and
# the person's continuous factor, 30 nodes each (27,000 points), from its own
# random starts. The cases: the two `varying` datasets above and the same
# model on the User's Guide data of ex10.4 (means10_4 of
# test-two-level-factor-mixture.R). The model with the between-factor mean by
# class (`equal`) is not linear in Latent GOLD's parameters and is not run.
cf_latentgold <- reference_fixture(
  "fixtures/two-level-factor-mixture-cluster-factor-latentgold.json")
cf_ug <- stats::setNames(utils::read.table(reference_data(
  file.path("data", "two-level-factor-mixture", "ex10.4.dat"))), c(cf_vars, "class", "clus"))
cf_latentgold_fits <- c(
  list(means10_4 = fmm(cf_ug, cf_vars, n_profiles = 2, factor_variances = "varying",
                       cluster = "clus", n_starts = 8, seed = 1)),
  cf_fits[c("varying_60x8", "varying_40x15")])

test_that("fmm(cluster = ) with a cluster factor reaches Latent GOLD's maximum", {
  cases <- names(cf_latentgold_fits)
  expect_setequal(names(cf_latentgold$cases), cases)
  from_fixture <- function(field) {
    vapply(cases, function(case) as.numeric(cf_latentgold$cases[[case]][[field]]), numeric(1))
  }
  # 1e-6 relative (0.003 to 0.005 in these log likelihoods): Latent GOLD's
  # 30-node sums against latents' settled integral.
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      as.numeric(logLik(cf_latentgold_fits[[case]]))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = from_fixture("log_likelihood")),
    reference = cf_latentgold, covers = cf_fit_covers, tolerance = 1e-6, measure = "relative",
    key = "case", quantity = "log likelihood, two-level factor mixtures with a cluster factor")
  expect_reference(
    data.frame(case = cases, n_parameters = vapply(cases, function(case) {
      as.numeric(attr(logLik(cf_latentgold_fits[[case]]), "df"))
    }, numeric(1))),
    data.frame(case = cases, n_parameters = from_fixture("n_parameters")),
    reference = cf_latentgold, covers = cf_fit_covers, tolerance = 0, key = "case",
    quantity = "number of free parameters, two-level factor mixtures with a cluster factor")
})
