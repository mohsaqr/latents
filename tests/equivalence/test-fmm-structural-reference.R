# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Structural factor mixtures, fmm(profile_covariates =, factor_regressions =,
# direct_effects =): the likelihood written from the model's definition, and
# the recovery of known parameters. (test-fmm-structural.R compares the same
# models with Mplus, lavaan, Latent GOLD and the posted User's Guide output.)
#
# Independent code (helper-factor-mixture-reference.R). Every parameter is
# read from the fit's tables by name (as.data.frame(fit, what = )); the
# moments of a profile are built with dense matrices from the definition,
#   E(y | x, k)   = nu + G alpha + (K + G Gamma) x,   G = Lambda (I - B)^-1,
#   Var(y | x, k) = G Psi G' + Theta,
# the class probabilities are the multinomial logit of the membership
# covariates, and the density is the multivariate normal's with solve() and
# determinant() (over a row's observed indicators where some are missing).
# No integral on either side: the log likelihood agrees to 1e-10 relative
# and the posterior probabilities to 1e-8.
#
# Recovery. Data drawn in base R from the definition
# (fmr_simulate_factor_mixture(): independent standard normal covariates),
# three seeds per design, n = 2000. Each row of the coefficients table must
# lie within four of its standard errors (observed information) of the value
# that generated the data: a two-sided test at about 6e-5 per parameter,
# fixed before the first run. The fitted profiles are matched to the
# generating ones by the labelling nearest the truth in standard errors;
# where the model shares the intercepts, the truth is restated with the
# first fitted profile as the reference (fmr_relabel_parts()).

fsr_vars <- paste0("y", 1:6)
fsr_tables <- c("loadings", "intercepts", "unique_variances", "factor_means",
                "factor_covariances", "factor_regressions", "direct_effects")

# ---- the recovery designs ---------------------------------------------------

fsr_lambda <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75)
fsr_nu <- c(0, 0.5, -0.3, 0.2, 1, -0.5)
# One factor, two covariates: f on x1 and x2, y3 on x2, class on x1.
fsr_mimic <- function(alpha, on_x1, direct) {
  fmr_named_part(fsr_vars, "factor_1", c("x1", "x2"), nu = fsr_nu, lambda = fsr_lambda,
                 theta = rep(0.49, 6L), alpha = alpha, psi = 1, gamma = c(on_x1, 0.3),
                 kappa = rbind(0, 0, c(0, direct), 0, 0, 0))
}
# Two factors of three indicators each, f2 on f1.
fsr_sem <- function(alpha, slope) {
  fmr_named_part(fsr_vars, c("f1", "f2"), nu = fsr_nu,
                 lambda = cbind(c(1, 0.8, 0.7, 0, 0, 0), c(0, 0, 0, 1, 0.9, 0.75)),
                 theta = rep(0.3, 6L), alpha = alpha, psi = diag(c(1, 0.8)),
                 beta = rbind(c(0, 0), c(slope, 0)))
}
fsr_logit <- function(intercept, slope = NULL) {
  terms <- c("(Intercept)", if (!is.null(slope)) "x1")
  matrix(c(intercept, 0, slope, if (!is.null(slope)) 0), 2L, length(terms),
         dimnames = list(NULL, terms))
}
fsr_designs <- list(
  mimic = list(
    label = "MIMIC factor mixture with a direct effect and a membership covariate, n = 2000",
    covariates = c("x1", "x2"), membership = "x1", equal_intercepts = TRUE,
    parts = list(fsr_mimic(0, 0.5, 0.4), fsr_mimic(2.5, 0.5, 0.4)),
    logit = fsr_logit(-0.2, 0.9),
    arguments = list(intercepts = "equal", profile_covariates = "x1",
                     factor_regressions = "factor_1 ~ x1 + x2", direct_effects = "y3 ~ x2")),
  mimic_varying = list(
    label = "MIMIC factor mixture, a regression and the direct effect by profile, n = 2000",
    covariates = c("x1", "x2"), membership = "x1", equal_intercepts = TRUE,
    parts = list(fsr_mimic(0, 0.5, 0.4), fsr_mimic(2.5, -0.3, -0.2)),
    logit = fsr_logit(-0.2, 0.9),
    arguments = list(intercepts = "equal", profile_covariates = "x1",
                     factor_regressions = list("factor_1 ~ x1" = "varying",
                                               "factor_1 ~ x2" = "equal"),
                     direct_effects = list("y3 ~ x2" = "varying"))),
  sem = list(
    label = "structural equation mixture, f2 on f1 by profile, n = 2000",
    covariates = character(), membership = character(), equal_intercepts = TRUE,
    parts = list(fsr_sem(c(0, 0), 0.4), fsr_sem(c(-1.5, 2.5), -0.5)),
    logit = fsr_logit(0.3),
    arguments = list(n_factors = list(f1 = fsr_vars[1:3], f2 = fsr_vars[4:6]),
                     intercepts = "equal", factor_regressions = list("f2 ~ f1" = "varying"))))
fsr_seeds <- c(101L, 102L, 103L)
fsr_fit <- function(data, ...) {
  do.call(fmm, c(list(data, fsr_vars, n_profiles = 2, n_starts = 9, seed = 1), list(...)))
}
fsr_simulated <- lapply(fsr_designs, function(design) {
  lapply(stats::setNames(fsr_seeds, fsr_seeds), function(seed) {
    data <- fmr_simulate_factor_mixture(2000L, design$parts, design$logit, design$covariates,
                                        design$membership, seed = seed)
    list(data = data, fit = do.call(fsr_fit, c(list(data), design$arguments)),
         covariates = design$covariates, membership = design$membership)
  })
})

# ---- the fits of test-fmm-structural.R --------------------------------------

fsr_mimic_data <- utils::read.csv(reference_data(file.path("data", "fmm-structural-mimic.csv")))
fsr_missing_data <- utils::read.csv(reference_data(
  file.path("data", "fmm-structural-mimic-missing.csv")))
fsr_sem_data <- utils::read.csv(reference_data(file.path("data", "fmm-structural-ex7.20.csv")))
fsr_both <- c("x1", "x2")
fsr_cases <- c(
  list(
    m1 = list(data = fsr_mimic_data, covariates = fsr_both, membership = fsr_both,
              fit = fsr_fit(fsr_mimic_data, intercepts = "equal",
                            profile_covariates = c("x1", "x2"))),
    m2 = list(data = fsr_mimic_data, covariates = fsr_both, membership = "x1",
              fit = fsr_fit(fsr_mimic_data, intercepts = "equal", profile_covariates = "x1",
                            factor_regressions = "factor_1 ~ x1 + x2",
                            direct_effects = "y3 ~ x2")),
    m3 = list(data = fsr_mimic_data, covariates = fsr_both, membership = "x1",
              fit = fsr_fit(fsr_mimic_data, intercepts = "equal", profile_covariates = "x1",
                            factor_regressions = list("factor_1 ~ x1" = "varying",
                                                      "factor_1 ~ x2" = "equal"),
                            direct_effects = list("y3 ~ x2" = "varying"))),
    m2miss = list(data = fsr_missing_data, covariates = fsr_both, membership = "x1",
                  fit = fsr_fit(fsr_missing_data, intercepts = "equal",
                                profile_covariates = "x1",
                                factor_regressions = "factor_1 ~ x1 + x2",
                                direct_effects = "y3 ~ x2", missing = "fiml")),
    ex720 = list(data = fsr_sem_data, covariates = character(), membership = character(),
                 fit = fsr_fit(fsr_sem_data,
                               n_factors = list(f1 = fsr_vars[1:3], f2 = fsr_vars[4:6]),
                               intercepts = "equal",
                               factor_regressions = list("f2 ~ f1" = "varying")))),
  unlist(lapply(names(fsr_designs), function(design) {
    stats::setNames(fsr_simulated[[design]], sprintf("%s, seed %d", design, fsr_seeds))
  }), recursive = FALSE))

# The class logits of a fit, profiles by terms, the last profile zero.
fsr_fitted_logit <- function(coefficients, membership) {
  terms <- c("(Intercept)", membership)
  rows <- coefficients[coefficients$parameter == "logit", ]
  free <- fmr_matrix(rows, "estimate", "outcome", "term", unique(rows$outcome), terms)
  rbind(free, 0)
}
# The independent likelihood and posteriors of one case at its estimates.
fsr_reference <- function(case) {
  fit <- case$fit
  tables <- lapply(stats::setNames(nm = fsr_tables), function(what) {
    as.data.frame(fit, what = what)
  })
  parts <- fmr_parts_from_tables(tables, fsr_vars, case$covariates)
  x <- if (length(case$covariates) > 0L) as.matrix(case$data[case$covariates])
  prior <- fmr_membership(fsr_fitted_logit(as.data.frame(fit), case$membership),
                          as.matrix(case$data[case$membership]), nrow(case$data))
  fmr_normal_mixture(as.matrix(case$data[fsr_vars]), prior,
                     lapply(parts, fmr_factor_moments, x = x))
}
fsr_references <- lapply(fsr_cases, fsr_reference)
fsr_tabled <- c("fmm()", "get_results.latents_fmm_structural()",
                "as.data.frame.latents_fmm_structural()")

test_that("the log likelihood is the dense normal mixture built from the fit's tables", {
  cases <- names(fsr_cases)
  expect_identical(length(cases), 14L)
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      as.numeric(logLik(fsr_cases[[case]]$fit))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      fsr_references[[case]]$log_likelihood
    }, numeric(1))),
    reference = "independent: likelihood from the model's definition, dense moments from the fit's tables",
    covers = c(fsr_tabled, "logLik.latents_fmm_structural()"), tolerance = 1e-10,
    measure = "relative", key = "case",
    quantity = "log likelihood at the tabled estimates, structural factor mixture")
})

test_that("the posterior probabilities are Bayes' rule on the independent likelihood terms", {
  invisible(lapply(names(fsr_cases), function(case) {
    table <- as.data.frame(fsr_cases[[case]]$fit, what = "posteriors")
    first <- seq_len(25L)
    ours <- vapply(1:2, function(profile) {
      table$posterior[table$profile == profile & table$row %in% first]
    }, numeric(length(first)))
    expect_reference(ours, fsr_references[[case]]$posteriors[first, ],
                     reference = "independent: Bayes' rule on the likelihood from the model's definition",
                     covers = fsr_tabled, tolerance = 1e-8,
                     quantity = sprintf("posterior probabilities of the profiles, first 25 rows, %s", case))
  }))
})

test_that("fmm() recovers the parameters that generated structural factor mixtures", {
  invisible(lapply(names(fsr_designs), function(name) {
    design <- fsr_designs[[name]]
    invisible(lapply(fsr_seeds, function(seed) {
      coefficients <- as.data.frame(fsr_simulated[[name]][[as.character(seed)]]$fit)
      key <- paste(coefficients$parameter, coefficients$outcome, coefficients$term)
      estimates <- stats::setNames(coefficients$estimate, key)
      errors <- stats::setNames(coefficients$standard_error, key)
      truth <- fmr_best_truth(estimates, function(order) {
        logit <- design$logit[order, , drop = FALSE]
        logit <- sweep(logit, 2L, logit[length(order), ])
        stats::setNames(fmr_structural_truth(
          coefficients, fmr_relabel_parts(design$parts, order, design$equal_intercepts), logit),
          key)
      }, fmr_orders(2L), errors)
      fmr_expect_recovered(estimates, errors, truth, fsr_tabled,
                           "a structural factor mixture drawn in base R from its definition",
                           design$label, seed)
    }))
  }))
})
