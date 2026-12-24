# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures with direct effects of covariates on indicators,
# fmm(cluster = , direct_effects = ). The designs, their generator and the
# independent likelihood are in helper-two-level-factor-mixture-features.R; the
# data sets have 600 persons in 60 clusters.
#
#   direct_factor   a cluster factor; one effect the same in both profiles and
#                   one of its own in each
#   direct_equal    a cluster factor and intercepts equal across profiles; an
#                   effect of its own in each profile, of a covariate that also
#                   predicts the factor and the profile
#   direct_classes  classes of clusters; an effect of a covariate of the
#                   persons, of its own in each profile, and one of a covariate
#                   of the clusters
#
# * Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE with `y ON x` in the classes of the
#   within level, and `y ON w` at the between level for the covariate of the
#   clusters. Started at the estimates of fmm() rounded to two decimals and left
#   to iterate to its own maximum; SAVEDATA RESULTS, eight digits; ESTIMATOR =
#   ML with INFORMATION = OBSERVED, and MLR, a sandwich over clusters without
#   the factor J / (J - 1) of vcov_type = "robust". The inputs, outputs and
#   saved results are in fixtures/two-level-factor-mixture-direct.
# * With a cluster factor Mplus integrates by Gauss-Hermite sums without
#   adaptation, 69 nodes a dimension, the most it takes. (With 40 nodes its
#   log likelihood of direct_equal was -3301.760 against -3301.762, the value
#   of the model's likelihood summed with 40 nodes.)
# * Tolerances, those of the eight-digit comparison of
#   test-two-level-factor-mixture-extended.R, set there from the differences
#   between two runs of Mplus itself: 1e-4 for the log likelihood, the
#   estimates and the standard errors, 5e-4 for the robust standard errors.
#   Without an integral (direct_classes): 1e-5, and 1e-4 for the log
#   likelihood, which Mplus saves to four decimals.
# * The likelihood written from the model's definition, at the estimates and
#   at a random point near them: 1e-7 relative.
# * Recovery: 150 clusters of 12 persons, each estimate within four of its
#   standard errors of the generating value.

dir_designs <- Filter(\(design) design$kit == "direct", tlf_designs())
dir_mplus <- reference_fixture("fixtures/two-level-factor-mixture-direct-mplus.json")
dir_data <- lapply(stats::setNames(nm = names(dir_designs)), function(name) {
  utils::read.table(reference_data(file.path(
    "data", "two-level-factor-mixture", sprintf("features-%s.dat", name))), header = TRUE)
})
dir_fits <- Map(function(data, design) tlf_fit(data, design, n_starts = 8, seed = 1),
                dir_data, dir_designs)
dir_covers <- c("fmm()", "logLik.latents_fmm_two_level()")
# Mplus saves a log likelihood to four decimals.
dir_log_likelihood <- 1e-4
dir_tolerance <- function(design, robust = FALSE) {
  if (design$n_group_classes > 1L) 1e-5 else if (robust) 5e-4 else 1e-4
}

test_that("the log likelihoods and parameter counts match Mplus", {
  expect_setequal(names(dir_mplus$cases), names(dir_fits))
  invisible(lapply(names(dir_fits), function(name) {
    expect_reference(as.numeric(logLik(dir_fits[[name]])),
                     as.numeric(dir_mplus$cases[[name]]$log_likelihood),
                     reference = dir_mplus, covers = dir_covers,
                     tolerance = dir_log_likelihood,
                     quantity = sprintf("log likelihood, %s", name))
    expect_identical(as.integer(attr(logLik(dir_fits[[name]]), "df")),
                     as.integer(dir_mplus$cases[[name]]$n_parameters))
  }))
})

test_that("the estimates and standard errors match Mplus", {
  invisible(lapply(names(dir_fits), function(name) {
    tlf_expect_mplus(dir_fits[[name]], dir_mplus, name,
                     dir_tolerance(dir_designs[[name]]),
                     dir_tolerance(dir_designs[[name]], robust = TRUE))
  }))
})

test_that("the direct effects are those Mplus prints", {
  invisible(lapply(names(dir_fits), function(name) {
    ours <- get_results(dir_fits[[name]], "direct_effects")
    theirs <- as.data.frame(dir_mplus$cases[[name]]$parameters)
    theirs <- theirs[theirs$block == "direct_effect", ]
    key <- function(table, covariate) paste(table$profile, table$indicator, table[[covariate]])
    expect_reference(
      data.frame(key = key(ours, "covariate"), value = ours$estimate),
      data.frame(key = key(theirs, "predictor"), value = theirs$printed_estimate),
      reference = dir_mplus, covers = c("fmm()", "get_results.latents_fmm_two_level()"),
      tolerance = 1e-3, key = "key", quantity = sprintf("direct effects, %s", name),
      note = "The table \"direct_effects\" against the three decimals Mplus prints.")
  }))
})

test_that("the log likelihood is the model's definition, at the estimates and at a random point", {
  found <- do.call(rbind, lapply(names(dir_fits), function(name) {
    tlf_likelihood_rows(dir_fits[[name]], dir_data[[name]], dir_designs[[name]], name)
  }))
  expect_reference(stats::setNames(found[c("key", "ours")], c("key", "log_likelihood")),
                   stats::setNames(found[c("key", "theirs")], c("key", "log_likelihood")),
                   reference = "independent: likelihood from the model's definition, Gauss-Hermite",
                   covers = c(dir_covers, "coef.latents_fmm_two_level()"), tolerance = 1e-7,
                   measure = "relative", key = "key",
                   quantity = "log likelihood, two-level factor mixtures with direct effects")
})

test_that("fmm(cluster = , direct_effects = ) recovers the parameters", {
  invisible(lapply(names(dir_designs), function(name) {
    design <- dir_designs[[name]]
    data <- tlf_simulate(design, n_clusters = 150L, cluster_size = 12L, seed = 301L)
    fit <- tlf_fit(data, design, n_starts = 4, seed = 1)
    estimates <- coef(fit)
    fmr_expect_recovered(estimates, sqrt(diag(vcov(fit))), design$truth[names(estimates)],
                         c("fmm()", "coef.latents_fmm_two_level()"),
                         "a two-level factor mixture drawn in base R from its definition",
                         name, 301L)
  }))
})
