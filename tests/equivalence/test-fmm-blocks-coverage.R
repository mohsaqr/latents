# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The standard errors of fmm() with blocks of repeated items, on two samples
# of the design whose coverage the help page states (ledger row LCA-18; kit
# equivalence/fmm-blocks-coverage/, 2026-12-24): two profiles (0.55, 0.45),
# four blocks of two binary items, Rasch loadings, subject factor variance
# 1.5, block factor variance 0.5; e001 has 2000 subjects (the first sample
# of the simulation) and e8001 has 8000.
#
# The question behind the file: in that design the Wald intervals from the
# observed information cover a little below 0.95 at 2000 subjects. Whether
# that is the covariance fmm() computes or the model at that sample size is
# settled by computing the same two covariances in other ways on the same
# data:
#
# * an independent implementation (helper-fmm-blocks-independent.R: fixed
#   Gauss-Hermite product rules, its own analytic score, the observed
#   information by differences of that score, the sandwich from the
#   patterns' scores), run here, started at fmm()'s estimates;
# * Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE RANDOM on one row per subject and
#   block, ESTIMATOR = ML with INFORMATION = OBSERVED, and ESTIMATOR = MLR
#   (fixtures/fmm-blocks-coverage/mplus.json, inputs and outputs beside it);
# * randomLCA 1.1.5's Hessian at the maximum, e001
#   (fixtures/fmm-blocks-coverage/randomlca.json).
#
# Nothing here runs Mplus or randomLCA. The simulation itself (1000 samples
# at each of four sample sizes, by the independent implementation) is in
# the kit; one fmm() fit of this design takes minutes, so no recovery study
# of it is run here.
#
# Tolerances, fixed before the comparison. Against the independent
# implementation: log likelihood 1e-5, estimates 1e-4 absolute, standard
# errors of both kinds 0.1% relative. Against Mplus and randomLCA, those of
# test-fmm-categorical-blocks.R: the log likelihood Mplus prints (three
# decimals) 2e-3, estimates 0.01 absolute, standard errors 2% relative.
# Mplus's sandwich has no factor n / (n - 1); latents' robust errors are
# multiplied by sqrt((n - 1) / n) for it.
mplus <- reference_fixture("fixtures/fmm-blocks-coverage/mplus.json")
randomlca <- reference_fixture("fixtures/fmm-blocks-coverage/randomlca.json")
independent <- "independent: Gauss-Hermite product rules, analytic score, differenced information and pattern-score sandwich in base R (helper-fmm-blocks-independent.R)"
cases <- names(mplus$cases)
samples <- lapply(stats::setNames(cases, cases), function(case) {
  utils::read.table(reference_data(sprintf("data/fmm-blocks-coverage-%s.dat", case)), header = TRUE)
})
# The search of the simulation studies of this design (two starts of six
# screened).
fits <- lapply(samples, function(data) {
  items <- names(data)
  quietly(fmm(data, unname(split(items, rep(1:4, each = 2L))), n_profiles = 2, categorical = items,
              loadings = "rasch", n_starts = 2, n_screen = 6, seed = 1))
})
own <- lapply(stats::setNames(cases, cases), function(case) {
  fit <- fits[[case]]
  names <- fbi_names(names(samples[[case]]))
  list(names = names, estimates = coef(fit)[names],
       observed = sqrt(diag(vcov(fit, type = "observed")))[names],
       robust = sqrt(diag(vcov(fit, type = "robust")))[names])
})
# The same in a reference's profile order: the profiles change places, the
# logit its sign, the standard errors with their parameters.
aligned <- function(case, reference) {
  ours <- own[[case]]
  swap <- ours$names
  thresholds <- grepl("^threshold", swap)
  swap[thresholds] <- ifelse(grepl("profile_1", swap[thresholds]),
                             sub("profile_1", "profile_2", swap[thresholds]),
                             sub("profile_2", "profile_1", swap[thresholds]))
  swapped <- stats::setNames(ours$estimates[swap], ours$names)
  swapped[["logit.profile_2"]] <- -ours$estimates[["logit.profile_2"]]
  target <- unlist(reference)[ours$names]
  turned <- sum((swapped - target)^2) < sum((ours$estimates - target)^2)
  from <- if (turned) swap else ours$names
  list(estimates = if (turned) swapped else ours$estimates,
       observed = stats::setNames(ours$observed[from], ours$names),
       robust = stats::setNames(ours$robust[from], ours$names))
}
keyed <- function(case, values, name) {
  data.frame(key = paste(case, names(values)), stats::setNames(list(unname(values)), name))
}
bind <- function(pieces) do.call(rbind, pieces)

test_that("both covariances of fmm() with blocks are those of an independent implementation", {
  theirs <- lapply(stats::setNames(cases, cases), function(case) {
    fbi_fit(fbi_patterns(samples[[case]]), own[[case]]$estimates)
  })
  expect_true(all(vapply(fits, function(fit) fit$converged && !isTRUE(fit$boundary), logical(1))))
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(fits, function(fit) as.numeric(logLik(fit)),
                                                     numeric(1))),
    data.frame(case = cases, log_likelihood = vapply(theirs, `[[`, numeric(1), "log_likelihood")),
    reference = independent, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood at the maximum, blocks of repeated items with Rasch loadings",
    tolerance = 1e-5, key = "case")
  part <- function(make) bind(lapply(cases, make))
  expect_reference(
    part(function(case) keyed(case, own[[case]]$estimates, "estimate")),
    part(function(case) keyed(case, theirs[[case]]$estimate, "estimate")),
    reference = independent, covers = c("fmm()", "coef.latents_fmm_categorical()"),
    quantity = "estimates (logit, thresholds, log variances of the subject and block factors)",
    tolerance = 1e-4, key = "key")
  expect_reference(
    part(function(case) keyed(case, own[[case]]$observed, "standard_error")),
    part(function(case) keyed(case, sqrt(diag(theirs[[case]]$observed)), "standard_error")),
    reference = independent, covers = "vcov.latents_fmm_categorical()",
    quantity = "standard errors from the observed information, blocks of repeated items",
    tolerance = 1e-3, measure = "relative", key = "key")
  expect_reference(
    part(function(case) keyed(case, own[[case]]$robust, "standard_error")),
    part(function(case) keyed(case, sqrt(diag(theirs[[case]]$robust)), "standard_error")),
    reference = independent, covers = "vcov.latents_fmm_categorical()",
    quantity = "robust (sandwich) standard errors with the factor n / (n - 1), blocks of repeated items",
    tolerance = 1e-3, measure = "relative", key = "key")
})

test_that("the standard errors of fmm() with blocks are Mplus's on samples of the coverage design", {
  compared <- lapply(stats::setNames(cases, cases), function(case) {
    aligned(case, mplus$cases[[case]]$estimates)
  })
  part <- function(make) bind(lapply(cases, make))
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(fits, function(fit) as.numeric(logLik(fit)),
                                                     numeric(1))),
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      mplus$cases[[case]]$log_likelihood
    }, numeric(1))),
    reference = mplus, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood printed by Mplus (TWOLEVEL MIXTURE, GAUSSHERMITE(20), three decimals), coverage design",
    tolerance = 2e-3, key = "case")
  expect_reference(
    part(function(case) keyed(case, compared[[case]]$estimates, "estimate")),
    part(function(case) keyed(case, unlist(mplus$cases[[case]]$estimates)[own[[case]]$names], "estimate")),
    reference = mplus, covers = c("fmm()", "coef.latents_fmm_categorical()"),
    quantity = "estimates on fmm()'s scale, Mplus TWOLEVEL MIXTURE with ESTIMATOR = ML, coverage design",
    tolerance = 0.01, key = "key")
  expect_reference(
    part(function(case) keyed(case, compared[[case]]$observed, "standard_error")),
    part(function(case) keyed(case, unlist(mplus$cases[[case]]$standard_errors)[own[[case]]$names],
                              "standard_error")),
    reference = mplus, covers = "vcov.latents_fmm_categorical()",
    quantity = "standard errors (observed information), Mplus ESTIMATOR = ML with INFORMATION = OBSERVED, coverage design",
    tolerance = 0.02, measure = "relative", key = "key")
  expect_reference(
    part(function(case) {
      n <- fits[[case]]$n_informative
      keyed(case, compared[[case]]$robust * sqrt((n - 1) / n), "standard_error")
    }),
    part(function(case) keyed(case, unlist(mplus$cases[[case]]$standard_errors_mlr)[own[[case]]$names],
                              "standard_error")),
    reference = mplus, covers = "vcov.latents_fmm_categorical()",
    quantity = "robust standard errors, Mplus ESTIMATOR = MLR, coverage design",
    tolerance = 0.02, measure = "relative", key = "key",
    note = "latents' robust errors times sqrt((n - 1) / n): Mplus's MLR has no n / (n - 1) factor; its units are the subjects (its clusters)")
})

test_that("the standard errors of fmm() with blocks are those of randomLCA's Hessian on the coverage design", {
  case <- names(randomlca$cases)
  reference <- randomlca$cases[[case]]
  ours <- aligned(case, reference$estimates)
  expect_reference(
    keyed(case, ours$estimates, "estimate"),
    keyed(case, unlist(reference$estimates)[own[[case]]$names], "estimate"),
    reference = randomlca, covers = c("fmm()", "coef.latents_fmm_categorical()"),
    quantity = "estimates on fmm()'s scale, randomLCA(level2 = TRUE, constload = TRUE) started at the maximum, coverage design",
    tolerance = 0.01, key = "key")
  expect_reference(
    keyed(case, ours$observed, "standard_error"),
    keyed(case, unlist(reference$standard_errors)[own[[case]]$names], "standard_error"),
    reference = randomlca, covers = "vcov.latents_fmm_categorical()",
    quantity = "standard errors (observed information), randomLCA's Hessian by the delta method, coverage design",
    tolerance = 0.02, measure = "relative", key = "key")
})
