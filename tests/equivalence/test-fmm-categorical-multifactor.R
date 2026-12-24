# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm() with categorical, ordinal and count indicators and two or three
# factors (multidimensional mixture IRT, the multidimensional mixed Rasch
# model) against stored references from the kit
# equivalence/fmm-categorical-multifactor/ (2026-12-23), written to fixtures/
# by fixtures/make-fmm-categorical-multifactor.R. Nothing here runs a
# reference program. The cases, their fits and the reading of a fit against a
# reference are in helper-fmm-categorical-multifactor.R.
#
# * Mplus 9.1.1 (full licence), TYPE = MIXTURE, ALGORITHM = INTEGRATION,
#   INTEGRATION = GAUSSHERMITE(15) (adaptive), MLR, SAVEDATA: RESULTS and
#   CPROBABILITIES FSCORES: seeded data of eight binary items in two factors
#   (confirmatory with shared loadings and one correlation; loadings and a
#   covariance matrix in each class; exploratory orthogonal, 100 random
#   starts; exploratory by reference indicators; the two-dimensional mixed
#   Rasch model). One case again with ESTIMATOR = ML, for the standard
#   errors from the observed information. Mplus did not finish the cases
#   with three factors and with ordinal, binary and count indicators within
#   the 15 minutes a run was allowed; those have no Mplus reference.
# * Latent GOLD 6.1, Cluster models with two and three continuous factors
#   (CFactors), 30 and 12 Gauss-Hermite nodes a factor at the factors' own
#   distribution.
# * The model's definition: a fixed product Gauss-Hermite rule at each
#   class's factor distribution (helper-factor-mixture-reference.R,
#   fmr_multifactor_likelihood()), which shares no code with the package's
#   adaptive rule.
#
# Tolerances, fixed with the kit (equivalence/fmm-categorical-multifactor/
# comparison.csv holds the differences they were pinned from):
# * The definition's rule (61 nodes a factor with two factors, 25 with
#   three) and the fit's adaptive rule (settled to 1e-9 per observed value)
#   are two integrals of one function: log likelihood 1e-4, posterior
#   probabilities 1e-7, factor scores 1e-5.
# * Mplus prints its log likelihood to three decimals and integrates with a
#   coarser rule: 2e-3 (the largest in the kit is 4.8e-4). The check that the two programs reach the same
#   maximum is latents' integral at Mplus's estimates, equal to latents'
#   maximum to 1e-4; estimates 1e-3 on fmm()'s scale; standard errors 0.5%
#   relative (Mplus's MLR errors carry no n / (n - 1) factor; latents'
#   robust errors are CR1); the saved class probabilities and factor scores
#   have three decimals: 1.5e-3.
# * Latent GOLD stops at 1e-12 on a fixed rule. With 30 nodes a factor (two
#   factors) its log likelihood is fmm()'s to 4.3e-6: 1e-4. With three
#   factors it was given 12 nodes a factor, and its log likelihood is 1.9e-3
#   above fmm()'s, which the definition's 25 nodes confirm to 3e-7: 5e-3.
# The file fits seven models and takes about 50 minutes, 30 of them the
# three-factor model.
TOL_DEFINITION_LL <- 1e-4
TOL_DEFINITION_POSTERIOR <- 1e-7
TOL_DEFINITION_SCORES <- 1e-5
TOL_MPLUS_LL <- 2e-3
TOL_MPLUS_AT <- 1e-4
TOL_MPLUS_ESTIMATES <- 1e-3
TOL_MPLUS_SE <- 5e-3
TOL_MPLUS_POSTERIOR <- 1.5e-3
TOL_MPLUS_SCORES <- 1.5e-3
TOL_LATENTGOLD_LL <- 1e-4
TOL_LATENTGOLD_LL_THREE <- 5e-3

mplus <- reference_fixture("fixtures/fmm-categorical-multifactor-mplus.json")
latentgold <- reference_fixture("fixtures/fmm-categorical-multifactor-latentgold.json")
cases <- fmq_cases()
data_sets <- list(
  cfa2 = utils::read.table(reference_data("data/fmm-categorical-multifactor-cfa2.dat"), header = TRUE),
  cfa3 = utils::read.table(reference_data("data/fmm-categorical-multifactor-cfa3.dat"), header = TRUE),
  mixed2 = utils::read.table(reference_data("data/fmm-categorical-multifactor-mixed2.dat"),
                             header = TRUE))
fits <- lapply(cases, function(case) fmq_fit(case, data_sets[[case$data]]))
n_rows <- vapply(cases, function(case) nrow(data_sets[[case$data]]), integer(1))
mplus_cases <- intersect(names(cases), names(mplus$cases))
# The fit in Mplus's labelling of the classes, robust errors (MLR).
moved <- lapply(stats::setNames(nm = mplus_cases), function(name) {
  fmq_aligned(fits[[name]], mplus$cases[[name]]$estimates, "robust")
})
covers_fit <- c("fmm()", "logLik.latents_fmm_categorical()")
log_likelihoods <- function(names) {
  data.frame(case = names, log_likelihood = vapply(names, function(name) {
    as.numeric(logLik(fits[[name]]))
  }, numeric(1)), row.names = NULL)
}
stack <- function(names, one) do.call(rbind, lapply(names, one))

test_that("every fit converged on a settled integral", {
  invisible(lapply(names(fits), function(name) {
    expect_true(fits[[name]]$converged, label = paste(name, "converged"))
    expect_lte(fits[[name]]$quadrature_error, fits[[name]]$quadrature_accuracy)
  }))
})

# ---- the model's definition -------------------------------------------------

test_that("the log likelihood, class probabilities and factor scores are the definition's", {
  direct <- lapply(stats::setNames(nm = names(cases)), function(name) {
    fmq_independent(fits[[name]], cases[[name]], data_sets[[cases[[name]]$data]],
                    if (length(cases[[name]]$factors) == 2L) 61L else 25L)
  })
  reference <- "independent: marginal likelihood from the model's definition, a fixed product Gauss-Hermite rule in base R"
  expect_reference(log_likelihoods(names(cases)),
                   data.frame(case = names(cases),
                              log_likelihood = vapply(direct, `[[`, numeric(1), "log_likelihood")),
                   reference = reference, covers = covers_fit,
                   quantity = "log likelihood at fmm()'s estimates, two and three factors",
                   tolerance = TOL_DEFINITION_LL, key = "case")
  distinct <- function(name, values) {
    data <- data_sets[[cases[[name]]$data]][cases[[name]]$vars]
    first <- !duplicated(do.call(paste, data))
    data.frame(case = name, pattern = do.call(paste, data)[first],
               as.data.frame(values[first, , drop = FALSE]), row.names = NULL)
  }
  expect_reference(
    stack(names(cases), function(name) distinct(name, unname(fits[[name]]$posteriors[, 1L, drop = FALSE]))),
    stack(names(cases), function(name) distinct(name, direct[[name]]$posteriors[, 1L, drop = FALSE])),
    reference = "independent: Bayes' rule on the marginal likelihood from the model's definition",
    covers = c("fmm()", "get_results.latents_fmm_categorical()"),
    quantity = "posterior probability of the first profile, per response pattern",
    tolerance = TOL_DEFINITION_POSTERIOR, key = c("case", "pattern"))
  scores <- function(name) {
    table <- get_results(fits[[name]], "factor_scores")
    wide <- vapply(fits[[name]]$factor_names, function(factor) {
      table$estimate[table$factor == factor][order(table$row[table$factor == factor])]
    }, numeric(n_rows[[name]]))
    unname(wide)
  }
  two <- names(cases)[vapply(cases, function(case) length(case$factors) == 2L, logical(1))]
  expect_reference(
    stack(two, function(name) distinct(name, scores(name))),
    stack(two, function(name) distinct(name, direct[[name]]$factor_means)),
    reference = "independent: posterior means of the factors from the model's definition",
    covers = c("fmm()", "get_results.latents_fmm_categorical()"),
    quantity = "factor scores (posterior means over the profiles), per response pattern, two factors",
    tolerance = TOL_DEFINITION_SCORES, key = c("case", "pattern"))
})

# ---- Mplus ------------------------------------------------------------------

# latents' integral (29 points a factor) at Mplus's estimates.
at_mplus <- function(names) {
  data.frame(case = names, log_likelihood = vapply(names, function(name) {
    q <- length(cases[[name]]$factors)
    latents:::.fmc_at(moved[[name]]$reference, fits[[name]]$spec, fits[[name]]$design,
                      latents:::.agh_rule(if (q == 2L) 29L else 17L, q),
                      scores = FALSE)$log_likelihood
  }, numeric(1)), row.names = NULL)
}

test_that("fmm() and Mplus reach the same maxima", {
  expected <- data.frame(case = mplus_cases, log_likelihood = vapply(mplus_cases, function(name) {
    mplus$cases[[name]]$log_likelihood
  }, numeric(1)))
  expect_reference(log_likelihoods(mplus_cases), expected, reference = mplus, covers = covers_fit,
                   quantity = "log likelihood, factor mixtures of binary indicators with two factors",
                   tolerance = TOL_MPLUS_LL, key = "case",
                   note = "Mplus prints three decimals and integrates with 15 adaptive Gauss-Hermite points a factor")
  expect_reference(log_likelihoods(mplus_cases), at_mplus(mplus_cases), reference = mplus,
                   covers = covers_fit,
                   quantity = "log likelihood at the maximum against latents' integral at Mplus's estimates",
                   tolerance = TOL_MPLUS_AT, key = "case",
                   note = "both sides are latents' integral; the points are latents' and Mplus's estimates")
  expect_reference(
    data.frame(case = mplus_cases, n_parameters = vapply(mplus_cases, function(name) {
      fits[[name]]$n_parameters
    }, integer(1))),
    data.frame(case = mplus_cases, n_parameters = vapply(mplus_cases, function(name) {
      mplus$cases[[name]]$n_parameters
    }, numeric(1))),
    reference = mplus, covers = "fmm()", quantity = "number of free parameters", tolerance = 0,
    key = "case")
})

test_that("every estimate is Mplus's", {
  actual <- stack(mplus_cases, function(name) {
    data.frame(case = name, parameter = moved[[name]]$table$parameter,
               estimate = moved[[name]]$table$estimate)
  })
  expected <- stack(mplus_cases, function(name) {
    data.frame(case = name, parameter = names(moved[[name]]$reference),
               estimate = unname(moved[[name]]$reference))
  })
  expect_reference(actual, expected, reference = mplus,
                   covers = c("fmm()", "coef.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale: logit, thresholds, loadings, log factor variances, factor covariances",
                   tolerance = TOL_MPLUS_ESTIMATES, key = c("case", "parameter"))
})

test_that("the robust standard errors are Mplus's MLR errors, the observed-information ones its ML errors", {
  errors <- function(name, table, key, scale) {
    data.frame(case = key, parameter = table$parameter,
               standard_error = table$standard_error * scale)
  }
  expected <- function(name, key) {
    values <- fmq_reference_vector(fits[[name]], mplus$cases[[key]]$standard_errors)
    data.frame(case = key, parameter = names(values), standard_error = unname(values))
  }
  expect_reference(
    stack(mplus_cases, function(name) {
      errors(name, moved[[name]]$table, name, sqrt((n_rows[[name]] - 1) / n_rows[[name]]))
    }),
    stack(mplus_cases, function(name) expected(name, name)), reference = mplus,
    covers = c("fmm()", "vcov.latents_fmm_categorical()"),
    quantity = "robust standard errors against Mplus MLR, every parameter",
    tolerance = TOL_MPLUS_SE, measure = "relative", key = c("case", "parameter"),
    note = "latents' robust errors are CR1; Mplus's carry no n / (n - 1) factor, taken out here")
  observed <- fmq_aligned(fits$cfa2_varying, mplus$cases$cfa2_varying_ml$estimates, "observed")
  expect_reference(errors("cfa2_varying", observed$table, "cfa2_varying_ml", 1),
                   expected("cfa2_varying", "cfa2_varying_ml"), reference = mplus,
                   covers = c("fmm()", "vcov.latents_fmm_categorical()"),
                   quantity = "standard errors from the observed information against Mplus ML",
                   tolerance = TOL_MPLUS_SE, measure = "relative", key = c("case", "parameter"))
})

test_that("the class probabilities and factor scores are those Mplus saves", {
  patterns <- lapply(stats::setNames(nm = mplus_cases), function(name) {
    data <- data_sets[[cases[[name]]$data]]
    table <- fmq_by_pattern(fits[[name]], data, names(data)[seq_along(cases[[name]]$vars)],
                            moved[[name]]$order)
    cbind(case = name, table)
  })
  saved <- lapply(stats::setNames(nm = mplus_cases), function(name) {
    cbind(case = name, mplus$cases[[name]]$observations)
  })
  columns <- function(tables, chosen) {
    do.call(rbind, lapply(tables, function(table) table[c("case", "pattern", chosen)]))
  }
  expect_reference(columns(patterns, "profile_1"), columns(saved, "profile_1"), reference = mplus,
                   covers = c("fmm()", "get_results.latents_fmm_categorical()"),
                   quantity = "posterior probability of the first class, per response pattern",
                   tolerance = TOL_MPLUS_POSTERIOR, key = c("case", "pattern"),
                   note = "Mplus saves three decimals")
  two <- mplus_cases[vapply(cases[mplus_cases], function(case) length(case$factors) == 2L, logical(1))]
  expect_reference(columns(patterns[two], c("f1", "f2")), columns(saved[two], c("f1", "f2")),
                   reference = mplus, covers = c("fmm()", "get_results.latents_fmm_categorical()"),
                   quantity = "factor scores (posterior means over the classes), per response pattern, two factors",
                   tolerance = TOL_MPLUS_SCORES, key = c("case", "pattern"),
                   note = "Mplus saves three decimals")
})

# ---- Latent GOLD -------------------------------------------------------------

test_that("fmm() reaches Latent GOLD's maximum with two and three factors", {
  shared <- intersect(names(cases), names(latentgold$cases))
  theirs <- function(names) {
    data.frame(case = names, log_likelihood = vapply(names, function(name) {
      latentgold$cases[[name]]$log_likelihood
    }, numeric(1)))
  }
  two <- shared[vapply(cases[shared], function(case) length(case$factors) == 2L, logical(1))]
  expect_reference(
    log_likelihoods(two), theirs(two), reference = latentgold, covers = covers_fit,
    quantity = "log likelihood, Cluster models with two continuous factors",
    tolerance = TOL_LATENTGOLD_LL, key = "case",
    note = "Latent GOLD integrates at the factors' own distribution, 30 nodes a factor")
  three <- setdiff(shared, two)
  expect_reference(
    log_likelihoods(three), theirs(three), reference = latentgold, covers = covers_fit,
    quantity = "log likelihood, Cluster model with three continuous factors",
    tolerance = TOL_LATENTGOLD_LL_THREE, key = "case",
    note = "Latent GOLD's 12 nodes a factor leave an integration error of 2e-3 in the log likelihood: the definition's 25 nodes a factor agree with fmm() to 3e-7")
  expect_reference(
    data.frame(case = shared, n_parameters = vapply(shared, function(name) {
      fits[[name]]$n_parameters
    }, integer(1))),
    data.frame(case = shared, n_parameters = vapply(shared, function(name) {
      latentgold$cases[[name]]$n_parameters
    }, numeric(1))),
    reference = latentgold, covers = "fmm()", quantity = "number of free parameters",
    tolerance = 0, key = "case")
})
