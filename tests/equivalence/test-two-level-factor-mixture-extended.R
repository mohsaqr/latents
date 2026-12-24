# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures, fmm(cluster = ), beyond the User's Guide models of
# test-two-level-factor-mixture.R: unique variances by profile
# (variance_model = "varying"), covariates of the profiles, of the classes of
# clusters and of the factors, and binary, ordinal and count indicators, with
# a cluster factor and with classes of clusters. The designs, their generator
# and the independent likelihood are in
# helper-two-level-factor-mixture-extended.R; the data sets have 400 to 900
# persons in 40 or 60 clusters.
#
# * With a cluster factor and binary, ordinal or count indicators Mplus does not
#   finish within ten minutes under a fine rule. Those designs are compared
#   under one coarse Gauss-Hermite rule of 10 nodes in both programs
#   (tlx_refit()); the fine rule of fmm() is checked against the independent
#   likelihood below. That comparison shows equal computing, not good results.
#   Against the rule of fmm() (29 to 57 nodes, quadrature error at most 1e-6),
#   10 nodes move, at most, in binary_factor, ordinal_factor and count_factor:
#   the log likelihood by 0.08, 0.25 and 0.42; an estimate by 0.07, 0.09 and
#   0.34 standard errors; a standard error by 4%, 7% and 46%; a robust one by
#   11%, 9% and 140%. 30 nodes move the log likelihood by 0.002, an estimate by
#   0.004 standard errors and a standard error by 0.7%.
# * Mplus 9.1.1 (fixtures/make-two-level-factor-mixture-extended.R), started
#   at the rounded estimates of fmm() and left to iterate to its own maximum.
#   It prints three decimals. Tolerances, fixed before the comparison: 2e-3
#   for the log likelihood and the estimates; for the standard errors 2e-3 up
#   to 0.2 and 1% above. MLR is a sandwich over clusters
#   without the factor J / (J - 1) of vcov_type = "robust".
# * The same Mplus runs with convergence criteria a hundred times smaller, and
#   nothing else changed, saved with eight digits (the folder
#   fixtures/two-level-factor-mixture-extended-tight). Between the two runs the
#   numbers of Mplus itself move by more than rounding explains, by 2.4e-4 at
#   least for one robust standard error of binary_factor. Tolerances, set from
#   the differences measured: 1e-4 for the log likelihood, the estimates and
#   the standard errors, 5e-4 for the robust standard errors.
# * The likelihood written from the model's definition, at the estimates and
#   at a random point near them: 1e-7 relative.
# * Recovery: larger samples, each estimate within four of its standard
#   errors of the generating value.

ext_designs <- tlx_designs()
ext_mplus <- reference_fixture("fixtures/two-level-factor-mixture-extended-mplus.json")
ext_data <- lapply(stats::setNames(nm = names(ext_designs)), function(name) {
  utils::read.table(reference_data(file.path(
    "data", "two-level-factor-mixture", sprintf("extended-%s.dat", name))), header = TRUE)
})
ext_fits <- Map(function(data, design) tlx_fit(data, design, n_starts = 8, seed = 1),
                ext_data, ext_designs)
# The fits Mplus is compared with: the same, or under the rule it could run.
ext_shared <- Map(function(fit, design) {
  if (tlx_nested(design)) tlx_refit(fit, tlx_shared_nodes) else fit
}, ext_fits, ext_designs)
ext_covers <- c("fmm()", "coef.latents_fmm_two_level()", "logLik.latents_fmm_two_level()")

test_that("the log likelihoods and parameter counts match Mplus", {
  expect_setequal(names(ext_mplus$cases), names(ext_fits))
  ours <- data.frame(design = names(ext_fits), log_likelihood = unname(vapply(
    ext_shared, \(fit) as.numeric(logLik(fit)), 1)))
  theirs <- data.frame(design = names(ext_fits), log_likelihood = unname(vapply(
    names(ext_fits), \(name) as.numeric(ext_mplus$cases[[name]]$log_likelihood), 1)))
  expect_reference(ours, theirs, reference = ext_mplus, covers = ext_covers, tolerance = 2e-3,
                   key = "design", quantity = "log likelihood, extended two-level factor mixtures")
  tight <- transform(theirs, log_likelihood = unname(vapply(
    names(ext_fits), \(name) as.numeric(ext_mplus$cases[[name]]$log_likelihood_tight), 1)))
  expect_reference(ours, tight, reference = ext_mplus, covers = ext_covers, tolerance = 1e-4,
                   key = "design",
                   quantity = "log likelihood, extended two-level factor mixtures, eight digits")
  expect_identical(vapply(ext_fits, \(fit) as.integer(attr(logLik(fit), "df")), 1L),
                   vapply(names(ext_fits), \(name) {
                     as.integer(ext_mplus$cases[[name]]$n_parameters)
                   }, 1L))
})

test_that("the estimates and standard errors match Mplus", {
  invisible(lapply(names(ext_fits), function(name) {
    fit <- ext_shared[[name]]
    theirs <- as.data.frame(ext_mplus$cases[[name]]$parameters)
    expect_setequal(theirs$parameter, names(coef(fit)))
    at <- match(theirs$parameter, names(coef(fit)))
    estimate <- coef(fit)[at]
    # Mplus prints variances: the square of a standard deviation, or the
    # exponential of a log variance, and their standard errors by the delta
    # method.
    square <- theirs$scale == "square"
    log <- theirs$scale == "exp"
    slope <- ifelse(square, 2 * abs(estimate), ifelse(log, exp(estimate), 1))
    value <- ifelse(square, estimate^2, ifelse(log, exp(estimate), estimate))
    n_clusters <- length(unique(ext_data[[name]]$cluster))
    errors <- function(type, factor) {
      unname(sqrt(diag(vcov(fit, vcov_type = type)))[at] * slope * factor)
    }
    compare <- function(ours, column, what, rows, tolerance, measure = "absolute",
                        note = "Mplus prints three decimals.") {
      if (!any(rows)) return(NULL)
      expect_reference(data.frame(key = theirs$parameter, value = unname(ours))[rows, ],
                       data.frame(key = theirs$parameter, value = theirs[[column]])[rows, ],
                       reference = ext_mplus,
                       covers = c(ext_covers, "vcov.latents_fmm_two_level()"),
                       tolerance = tolerance, measure = measure, key = "key",
                       quantity = sprintf("%s, %s", what, name),
                       note = note)
    }
    compare(value, "estimate", "estimates", rep(TRUE, length(value)), 2e-3)
    compare_errors <- function(ours, column, what) {
      large <- theirs[[column]] > 0.2
      compare(ours, column, paste(what, "up to 0.2"), !large, 2e-3)
      compare(ours, column, paste(what, "above 0.2"), large, 0.01, "relative")
    }
    observed <- errors("observed", 1)
    robust <- errors("robust", sqrt((n_clusters - 1) / n_clusters))
    compare_errors(observed, "se", "observed-information standard errors")
    compare_errors(robust, "se_mlr", "robust standard errors without J / (J - 1)")
    precisely <- function(ours, column, what, tolerance) {
      compare(ours, column, paste(what, "eight digits", sep = ", "), rep(TRUE, length(ours)),
              tolerance, note = "Mplus with convergence criteria a hundred times smaller.")
    }
    precisely(value, "estimate_tight", "estimates", 1e-4)
    precisely(observed, "se_tight", "observed-information standard errors", 1e-4)
    precisely(robust, "se_mlr_tight", "robust standard errors without J / (J - 1)", 5e-4)
  }))
})

test_that("the log likelihood is the model's definition, at the estimates and at a random point", {
  internal <- function(name) utils::getFromNamespace(name, "latents")
  rules <- lapply(c(person = 113, factor = 113, logit = 57), internal(".ftl_rule"))
  found <- do.call(rbind, lapply(names(ext_fits), function(name) {
    fit <- ext_fits[[name]]
    set.seed(3)
    theta <- fit$theta + stats::rnorm(length(fit$theta), sd = 0.15)
    moved <- internal(".ftl_report")(fit$spec, fit$data, theta)$coefficients
    data.frame(
      key = paste(name, c("estimates", "random point")),
      ours = c(as.numeric(logLik(fit)),
               internal(".ftl_evaluate")(fit$spec, theta, fit$data, rules)$value -
                 fit$data$jacobian),
      theirs = c(tlx_log_likelihood(ext_data[[name]], coef(fit), ext_designs[[name]]),
                 tlx_log_likelihood(ext_data[[name]], moved, ext_designs[[name]])))
  }))
  expect_reference(stats::setNames(found[c("key", "ours")], c("key", "log_likelihood")),
                   stats::setNames(found[c("key", "theirs")], c("key", "log_likelihood")),
                   reference = "independent: likelihood from the model's definition, Gauss-Hermite",
                   covers = ext_covers, tolerance = 1e-7, measure = "relative", key = "key",
                   quantity = "log likelihood, extended two-level factor mixtures")
})

test_that("fmm(cluster = ) recovers the parameters of the extended designs", {
  invisible(lapply(names(ext_designs), function(name) {
    design <- ext_designs[[name]]
    # A fit with three nested integrals takes minutes at the full size.
    nested <- tlx_nested(design)
    data <- tlx_simulate(design, n_clusters = if (nested) 80L else 150L, cluster_size = 12L,
                         seed = 301L)
    fit <- tlx_fit(data, design, n_starts = if (nested) 2 else 4, seed = 1)
    estimates <- coef(fit)
    fmr_expect_recovered(estimates, sqrt(diag(vcov(fit))), design$truth[names(estimates)],
                         c("fmm()", "coef.latents_fmm_two_level()"),
                         "a two-level factor mixture drawn in base R from its definition",
                         name, 301L)
  }))
})
