# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures with several factors of the person and their
# rotation, fmm(cluster = , n_factors = 2, rotation = ). The designs, their
# generator and the independent likelihoods are in
# helper-two-level-factor-mixture-features.R; the data sets have 800 persons in
# 80 clusters and six indicators.
#
#   factors_single   one profile, a cluster factor
#   factors_factor   two profiles, a cluster factor, a direct effect
#   factors_classes  two profiles, classes of clusters, factor variances and
#                    covariances of their own in each profile
#
# What each reference fits.
# * Mplus 9.1.1 fits the model before a rotation: TYPE = TWOLEVEL [MIXTURE],
#   two factors at the within level with the first two indicators as
#   reference indicators (loadings 1 0 and 0 1) and free factor covariances.
#   This is the model fmm() estimates, so log likelihoods, estimates and
#   standard errors are compared as in test-two-level-factor-mixture-direct.R,
#   with the same tolerances. With a cluster factor and two classes Mplus
#   integrates by Gauss-Hermite sums, 69 nodes.
# * One class Mplus fits in closed form, whatever ALGORITHM says (it reports
#   no dimension of integration), and there it holds a variance fixed at zero
#   among clusters at 0.0001 instead. Its log likelihood, -6132.135 against
#   -6132.152, is reproduced by the closed form of the model with that
#   variance; the closed form without it is the log likelihood of fmm() and of
#   lavaan. The estimates move by up to 1.5e-4 with that variance, so for
#   factors_single the tolerance of the estimates and standard errors is 5e-4,
#   and the log likelihood is a declared difference.
# * Mplus does not rotate these models: "The use of EFA factors (ESEM) is not
#   allowed with TYPE=TWOLEVEL", nor with TYPE = MIXTURE. What Mplus can say
#   of a rotation is that the rotated solution is the same model: with the
#   loadings and factor covariances fixed at the rotated values of fmm() (six
#   decimals) and all else free, its log likelihood is that of the model
#   before the rotation.
# * lavaan 0.7.3 fits the one-profile model and rotates it: a two-level model
#   with `efa()` factors at level 1, one factor at level 2 and the residual
#   variances of level 2 fixed at zero. Rotated loadings, the factor
#   correlation and their delta-method standard errors, for geomin, oblimin
#   and varimax without standardized rows. Tolerance 1e-5 for the loadings
#   (lavaan's optimizer; the differences found are 3e-6) and for their
#   standard errors.
# * Mplus's own exploratory two-level analysis (TYPE = TWOLEVEL EFA 2 2 1 1)
#   is another model: the indicators keep a free variance among clusters
#   beside the cluster factor (35 parameters against 29). Its rotated
#   solution is used for the rule alone: put in reference-indicator form and
#   rotated again by fmm()'s rule, with rows standardized as fmm() does by
#   default, it returns Mplus's solution, to the 2e-3 that three printed
#   decimals carried through the reference form allow.
# * The likelihood written from the model's definition, at the estimates, at a
#   random point, and at the rotated loadings and covariances: 1e-7 relative.
# * Recovery: 150 clusters of 12 persons, each estimate within four of its
#   standard errors of the generating value.

rot_designs <- Filter(\(design) design$kit == "rotation", tlf_designs())
rot_mplus <- reference_fixture("fixtures/two-level-factor-mixture-rotation-mplus.json")
rot_lavaan <- reference_fixture("fixtures/two-level-factor-mixture-rotation-lavaan.json")
rot_data <- lapply(stats::setNames(nm = names(rot_designs)), function(name) {
  utils::read.table(reference_data(file.path(
    "data", "two-level-factor-mixture", sprintf("features-%s.dat", name))), header = TRUE)
})
rot_fits <- Map(function(data, design) {
  tlf_fit(data, design, n_starts = 8, seed = 1, rotation = "geomin")
}, rot_data, rot_designs)
rot_covers <- c("fmm()", "logLik.latents_fmm_two_level()")
# Mplus saves a log likelihood to four decimals.
rot_log_likelihood <- 1e-4
rot_tolerance <- function(design, robust = FALSE) {
  if (design$n_group_classes > 1L) 1e-5 else if (robust || design$n_profiles == 1L) 5e-4 else 1e-4
}
# The designs Mplus fits as fmm() does: not the one class in closed form.
rot_same <- names(Filter(\(design) design$n_profiles > 1L, rot_designs))
rot_independent <- "independent: likelihood from the model's definition, Gauss-Hermite"

test_that("the log likelihoods and parameter counts match Mplus", {
  expect_setequal(names(rot_mplus$cases), names(rot_fits))
  invisible(lapply(names(rot_fits), function(name) {
    expect_identical(as.integer(attr(logLik(rot_fits[[name]]), "df")),
                     as.integer(rot_mplus$cases[[name]]$n_parameters))
  }))
  invisible(lapply(rot_same, function(name) {
    expect_reference(as.numeric(logLik(rot_fits[[name]])),
                     as.numeric(rot_mplus$cases[[name]]$log_likelihood),
                     reference = rot_mplus, covers = rot_covers,
                     tolerance = rot_log_likelihood,
                     quantity = sprintf("log likelihood, %s", name))
  }))
})

test_that("the estimates and standard errors before a rotation match Mplus", {
  invisible(lapply(names(rot_fits), function(name) {
    tlf_expect_mplus(rot_fits[[name]], rot_mplus, name,
                     rot_tolerance(rot_designs[[name]]),
                     rot_tolerance(rot_designs[[name]], robust = TRUE),
                     note = "Reference indicators: the loadings of y1 and y2 are 1 0 and 0 1.")
  }))
})

test_that("Mplus at the rotated solution of fmm() has the log likelihood of the model", {
  invisible(lapply(names(rot_fits), function(name) {
    fit <- rot_fits[[name]]
    case <- rot_mplus$cases[[name]]$rotated
    # The values Mplus was given are those this fit reports.
    fixed <- as.data.frame(case$fixed)
    given <- stats::setNames(fixed$value, fixed$name)
    ours <- tlf_rotated_values(fit)
    expect_setequal(names(given), names(ours))
    expect_reference(data.frame(key = names(ours), value = unname(ours)),
                     data.frame(key = names(given), value = unname(given)),
                     reference = rot_mplus, covers = c("fmm()", "get_results.latents_fmm_two_level()"),
                     tolerance = 2e-6, key = "key",
                     quantity = sprintf("rotated loadings and factor covariances, %s", name),
                     note = paste("The values fixed in Mplus's input, six decimals, against the",
                                  "tables of a fit made again."))
    # One class: Mplus's closed form before the rotation, the same other model.
    before <- if (name %in% rot_same) as.numeric(logLik(fit)) else {
      as.numeric(rot_mplus$cases[[name]]$log_likelihood)
    }
    expect_reference(before, as.numeric(case$log_likelihood),
                     reference = rot_mplus, covers = rot_covers,
                     tolerance = rot_log_likelihood,
                     quantity = sprintf("log likelihood at the rotated solution, %s", name),
                     note = paste("Mplus with the loadings and factor covariances fixed at the",
                                  "rotated values and all else free. One profile: against",
                                  "Mplus's own log likelihood before the rotation."))
    expect_identical(
      as.integer(case$n_parameters),
      as.integer(attr(logLik(fit), "df")) - sum(grepl("^(loading|factor_cholesky)\\.within",
                                                        names(coef(fit)))))
  }))
})

test_that("the log likelihood is the model's definition, before and after a rotation", {
  found <- do.call(rbind, lapply(names(rot_fits), function(name) {
    fit <- rot_fits[[name]]
    rbind(tlf_likelihood_rows(fit, rot_data[[name]], rot_designs[[name]], name),
          data.frame(key = paste(name, "rotated"), ours = as.numeric(logLik(fit)),
                     theirs = tlf_log_likelihood(rot_data[[name]], coef(fit), rot_designs[[name]],
                                                 rotated = tlf_rotated(fit))))
  }))
  expect_reference(stats::setNames(found[c("key", "ours")], c("key", "log_likelihood")),
                   stats::setNames(found[c("key", "theirs")], c("key", "log_likelihood")),
                   reference = rot_independent,
                   covers = c(rot_covers, "coef.latents_fmm_two_level()",
                              "get_results.latents_fmm_two_level()"),
                   tolerance = 1e-7, measure = "relative", key = "key",
                   quantity = "log likelihood, two-level factor mixtures with two factors",
                   note = paste("\"rotated\": the likelihood with the loadings, factor variances",
                                "and covariances of the rotated tables in place of the estimates."))
})

test_that("one profile: the closed form, and what Mplus's closed form adds", {
  name <- "factors_single"
  fit <- rot_fits[[name]]
  closed <- function(residual) {
    tlf_dense_log_likelihood(rot_data[[name]], coef(fit), rot_designs[[name]], residual)
  }
  expect_reference(as.numeric(logLik(fit)), closed(0),
                   reference = "independent: the joint normal density of a cluster's indicators",
                   covers = rot_covers, tolerance = 1e-6,
                   quantity = "log likelihood of one profile, closed form")
  # The estimates of fmm() are not the maximum of Mplus's other model; the
  # difference of 0.017 is the variance of 0.0001 to the 1e-3 of the print.
  theirs <- as.numeric(rot_mplus$cases[[name]]$log_likelihood)
  expect_lt(abs(closed(1e-4) - theirs), 1e-3)
  expect_known_difference(
    as.numeric(logLik(fit)), theirs, reference = rot_mplus, covers = rot_covers,
    quantity = "log likelihood of one profile, Mplus's closed form",
    tolerance = 1e-4,
    reason = paste(
      "Mplus fits one class in closed form and holds a variance among clusters that is fixed",
      "at zero at 0.0001 instead. The joint normal density with",
      "that variance, at the estimates of fmm(), is Mplus's -6132.135 to its three decimals;",
      "without it, it is the log likelihood of fmm(), -6132.152."),
    agrees_with = "lavaan, and the joint normal density of the model (the comparisons of this file)")
})

# lavaan's factors in the order and with the signs of fmm()'s: the arrangement
# of two factors that brings its loadings nearest.
rot_arranged <- function(theirs, ours) {
  loadings <- matrix(theirs$loading, ncol = 2L)
  errors <- matrix(theirs$se, ncol = 2L)
  target <- matrix(ours, ncol = 2L)
  orders <- list(1:2, 2:1)
  distance <- vapply(orders, function(order) {
    sum((abs(loadings[, order]) - abs(target))^2)
  }, numeric(1))
  order <- orders[[which.min(distance)]]
  signs <- sign(colSums(loadings[, order] * target))
  list(loading = as.vector(sweep(loadings[, order], 2L, signs, "*")),
       se = as.vector(errors[, order]), sign = prod(signs))
}

test_that("one profile: the rotated loadings and their standard errors are lavaan's", {
  name <- "factors_single"
  requests <- list(geomin = list(method = "geomin", epsilon = 0.001, standardize = "none"),
                   oblimin = list(method = "oblimin", gamma = 0, standardize = "none"),
                   varimax = list(method = "varimax", standardize = "none"))
  expect_setequal(names(rot_lavaan$rotations), names(requests))
  covers <- c("fmm()", "get_results.latents_fmm_two_level()", "vcov.latents_fmm_two_level()")
  invisible(lapply(names(requests), function(rotation) {
    fit <- tlf_fit(rot_data[[name]], rot_designs[[name]], n_starts = 8, seed = 1,
                   rotation = requests[[rotation]])
    theirs <- rot_lavaan$rotations[[rotation]]
    expect_reference(as.numeric(logLik(fit)), as.numeric(theirs$log_likelihood),
                     reference = rot_lavaan, covers = rot_covers, tolerance = 1e-5,
                     quantity = sprintf("log likelihood, one profile (%s)", rotation))
    expect_identical(as.integer(attr(logLik(fit), "df")), as.integer(theirs$n_parameters))
    ours <- get_results(fit, "loadings")
    ours <- ours[ours$level == "within", ]
    arranged <- rot_arranged(as.data.frame(theirs$loadings), ours$loading)
    key <- paste(ours$factor, ours$indicator)
    compare <- function(mine, lavaan, what) {
      expect_reference(data.frame(key = key, value = mine), data.frame(key = key, value = lavaan),
                       reference = rot_lavaan, covers = covers, tolerance = 1e-5, key = "key",
                       quantity = sprintf("%s, %s rotation of the persons' factors", what, rotation),
                       note = "Rows not standardized; lavaan's factors in fmm()'s order and signs.")
    }
    compare(ours$loading, arranged$loading, "rotated loadings")
    compare(ours$std_error, arranged$se, "standard errors of rotated loadings")
    if (!identical(rotation, "varimax")) {
      correlation <- get_results(fit, "factor_correlations")
      expect_reference(
        c(correlation = correlation$correlation, standard_error = correlation$standard_error),
        c(correlation = arranged$sign * as.numeric(theirs$correlation),
          standard_error = as.numeric(theirs$correlation_se)),
        reference = rot_lavaan, covers = covers, tolerance = 1e-5,
        quantity = sprintf("factor correlation and its standard error, %s rotation", rotation))
    }
  }))
})

test_that("Mplus's exploratory two-level solution is a minimum of fmm()'s geomin rule", {
  name <- "factors_single"
  fit <- rot_fits[[name]]
  theirs <- rot_mplus$cases[[name]]$exploratory
  loadings <- matrix(as.numeric(theirs$loadings), ncol = 2L)
  correlation <- matrix(c(1, theirs$correlation, theirs$correlation, 1), 2L)
  reference <- loadings[1:2, ]
  parts <- list(list(lambda = loadings %*% solve(reference),
                     psi = reference %*% correlation %*% t(reference),
                     alpha = c(0, 0), gamma = matrix(0, 2L, 0L), kappa = matrix(0, 6L, 0L),
                     unique = unlist(theirs$residual_variances)))
  model <- latents:::.rotation_model(fit)
  model$parts <- function(theta) parts
  spec <- latents:::.latents_rotation_spec("geomin", rot_designs[[name]]$vars, 2L, 1L)
  again <- latents:::.rotation_model_rotated(
    model, parts, latents:::.rotation_model_solve(model, spec))[[1L]]
  key <- paste(rep(rot_designs[[name]]$vars, times = 2L), rep(1:2, each = 6L))
  note <- paste(
    "Mplus's rotated solution (standardized indicators of the within level) in",
    "reference-indicator form, rotated again by fmm()'s rule: geomin, Mplus's epsilon, rows",
    "standardized by the indicators' variances. Mplus's model is another one, with free",
    "variances among clusters, so its estimates are not compared.")
  expect_reference(data.frame(key = key, value = as.vector(again$loadings)),
                   data.frame(key = key, value = as.vector(loadings)),
                   reference = rot_mplus, covers = "fmm()", tolerance = 2e-3, key = "key",
                   quantity = "geomin loadings of Mplus's two-level exploratory analysis",
                   note = note)
  expect_reference(again$covariance[2L, 1L], as.numeric(theirs$correlation),
                   reference = rot_mplus, covers = "fmm()", tolerance = 2e-3,
                   quantity = "geomin factor correlation of Mplus's two-level exploratory analysis",
                   note = note)
})

test_that("fmm(cluster = , n_factors = 2) recovers the parameters", {
  invisible(lapply(names(rot_designs), function(name) {
    design <- rot_designs[[name]]
    data <- tlf_simulate(design, n_clusters = 150L, cluster_size = 12L, seed = 301L)
    fit <- tlf_fit(data, design, n_starts = 4, seed = 1)
    estimates <- coef(fit)
    fmr_expect_recovered(estimates, sqrt(diag(vcov(fit))), design$truth[names(estimates)],
                         c("fmm()", "coef.latents_fmm_two_level()"),
                         "a two-level factor mixture drawn in base R from its definition",
                         name, 301L)
  }))
})
