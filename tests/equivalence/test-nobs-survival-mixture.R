# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# nobs() of a survival mixture (class latents_survival_mixture): the number of
# units the likelihood sums over, which is the sample size of the BIC. The
# estimates and the other methods are compared in test-survival-mixture.R.
#
# Data (tests/equivalence/data, written by fixtures/make-survival-mixture-*.R):
#   survival-aft-{exponential,weibull,lognormal,loglogistic}.csv  800 rows each
#   survival-aft-weibull-tied.csv                                 800 rows, tied times
#   survival-discrete.csv                                         1500 persons, 5 periods
# References:
#   survival           survreg() and coxph(): the number of rows of their fits
#   Mplus 9.1.1 Demo   the number of observations it prints, and its BIC, which
#                      is -2 log L + p log(N) at that number, for one Cox class
#                      (cox1), two-class Cox (cox2ml) and exponential
#                      (exponential2) mixtures and a discrete-time mixture
#                      (discrete2): fixtures/methods-fit-mplus.json.
# A count agrees exactly. Mplus's BIC rebuilt from its printed log likelihood
# and number of parameters with latents' nobs() agrees within the rounding of
# the two printed values (three decimals: 0.0015).

mplus_fit <- reference_fixture("fixtures/methods-fit-mplus.json")
covers <- c("mixture_regression()", "nobs.latents_survival_mixture()")
survival_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/survival-%s.csv", name)))
}

test_that("nobs() is the number of rows of survival::survreg() and coxph()", {
  skip_without_reference("survival")
  invisible(lapply(c("exponential", "weibull", "lognormal", "loglogistic"), function(family) {
    data <- survival_data(paste0("aft-", family))
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = family)
    reference <- survival::survreg(survival::Surv(time, event) ~ x + z, data = data, dist = family)
    expect_reference(nobs(fit), length(reference$linear.predictors), reference = "survival",
                     covers = covers, tolerance = 0,
                     quantity = sprintf("number of observations, one %s class", family))
  }))
  invisible(lapply(c("aft-weibull", "aft-weibull-tied"), function(name) {
    data <- survival_data(name)
    fit <- mixture_regression(Surv(time, event) ~ x + z, data, n_classes = 1, family = "cox")
    reference <- survival::coxph(survival::Surv(time, event) ~ x + z, data = data, ties = "breslow")
    expect_reference(nobs(fit), as.integer(reference$n), reference = "survival", covers = covers,
                     tolerance = 0, quantity = sprintf("number of observations, one Cox class, %s", name))
  }))
})

test_that("nobs() is Mplus's number of observations and the sample size of its BIC", {
  two_classes <- function(data, family) {
    mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                       membership = ~z, n_starts = 10, seed = 1, tol = 1e-11, max_iter = 5000)
  }
  fits <- list(
    cox1 = mixture_regression(Surv(time, event) ~ x, survival_data("aft-weibull"), n_classes = 1,
                              family = "cox"),
    cox2ml = two_classes(survival_data("aft-weibull"), "cox"),
    exponential2 = two_classes(survival_data("aft-exponential"), "exponential"),
    discrete2 = mixture_regression(Surv(period, event) ~ x, survival_data("discrete"),
                                   n_classes = 2, family = "discrete_survival", membership = ~z,
                                   common = "x", n_starts = 20, seed = 1, tol = 1e-12,
                                   max_iter = 20000))
  invisible(lapply(names(fits), function(run) {
    printed <- mplus_fit$fit[mplus_fit$fit$run == run, ]
    expect_reference(nobs(fits[[run]]), as.integer(printed$n_observations), reference = mplus_fit,
                     covers = covers, tolerance = 0,
                     quantity = sprintf("number of observations, %s", run))
    expect_reference(-2 * printed$log_likelihood + printed$n_parameters * log(nobs(fits[[run]])),
                     printed$bic, reference = mplus_fit, covers = covers, tolerance = 0.0015,
                     quantity = sprintf("Mplus's BIC rebuilt from its log likelihood and parameters with nobs(), %s",
                                        run))
  }))
})
