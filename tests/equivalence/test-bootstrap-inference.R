# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# parameter_inference(method = "bootstrap") against mclust::MclustBootstrap(type = "bs")
# (Scrucca et al., 2023, The R Journal / mclust book, section 3.5), the
# nonparametric bootstrap of a Gaussian mixture: two profiles, unrestricted
# covariances (VVV), on `faithful`. latents refits every resample from random
# starts and aligns its profiles to the original's; mclust refits each resample
# from the original posteriors of the drawn rows. Both report the standard
# deviation of the replicates.
#
# The comparison is seeded Monte Carlo against an established implementation:
# the two programs draw independent resamples, so their standard errors differ
# by Monte Carlo error only. For a standard deviation from B replicates,
# var(s_hat) / s^2 ~ (kappa - 1) / (4 B), kappa the kurtosis of the replicates.
# With B = 499 (latents) and 4999 (mclust) and kappa = 5 (the largest the kit
# equivalence/mclust-bootstrap measured at B = 1999 was 4.83), four standard
# deviations of the relative difference are
# 4 * sqrt((5 - 1) / 4 * (1 / 499 + 1 / 4999)) = 0.188. The tolerance is that
# bound, fixed here before the run; it is wide because it is Monte Carlo error,
# not a numerical tolerance. The same bound at B = 1999 on both sides (the kit)
# is 0.09-0.12 per quantity, and every quantity agreed there (largest |r| 0.058,
# 0.48 of its bound); with the same resamples the two programs agree in 1993 of
# 1999 replicates to 1e-6 in the log likelihood, and in the other six latents'
# random starts reach a higher maximum than mclust's warm start.
#
# The maximum itself is compared first (mclust with a tight EM tolerance, since
# its default stops at a relative change of 1e-5).

bootstrap_vars <- c("eruptions", "waiting")
bootstrap_data <- datasets::faithful
bootstrap_tolerance <- 0.188

bootstrap_fit <- function() {
  lpa(bootstrap_data, bootstrap_vars, n_profiles = 2, model = "VVV", n_starts = 10, seed = 1,
      tol = 1e-12, max_iter = 10000)
}

# Mclust() evaluates mclustBIC() in its caller's frame, so it is called from
# mclust's namespace (mclust need not be attached).
bootstrap_reference <- function() {
  do.call(mclust::Mclust, list(data = bootstrap_data[bootstrap_vars], G = 2, modelNames = "VVV",
                               control = mclust::emControl(tol = c(1e-12, 1e-12)),
                               verbose = FALSE),
          envir = asNamespace("mclust"))
}

# The profile labels of latents' table for mclust's components, paired by the
# mean of eruptions.
bootstrap_labels <- function(table, reference) {
  means <- table[table$parameter == "mean" & table$term == "eruptions", ]
  latents_profiles <- means$outcome[order(means$estimate)]
  latents_profiles[rank(reference$parameters$mean["eruptions", ])]
}

# A table of mclust quantities in latents' labels: one row per profile and
# parameter, `value` from pro, mean and the lower triangle of sigma.
bootstrap_mclust_table <- function(pro, mean, sigma, profiles) {
  do.call(rbind, lapply(seq_along(profiles), function(k) {
    data.frame(outcome = profiles[k],
               parameter = c("probability", "mean", "mean", rep("covariance", 3L)),
               term = c("group_class_1", bootstrap_vars, "eruptions:eruptions",
                        "waiting:eruptions", "waiting:waiting"),
               value = c(pro[k], mean[, k], sigma[1, 1, k], sigma[2, 1, k], sigma[2, 2, k]),
               stringsAsFactors = FALSE)
  }))
}

# latents' rows of the same quantities (the group-class row has no spread).
bootstrap_latents_table <- function(table, column) {
  rows <- table[table$level %in% c("measurement", "profile"), ]
  data.frame(outcome = rows$outcome, parameter = rows$parameter, term = rows$term,
             value = rows[[column]], stringsAsFactors = FALSE)
}

# mclust's bootstrap standard errors, in latents' labels.
bootstrap_mclust_se <- function(reference, seed, nboot, profiles) {
  tight <- reference
  tight$control <- mclust::emControl(tol = c(1e-10, 1e-10))
  set.seed(seed)
  boot <- mclust::MclustBootstrap(tight, nboot = nboot, type = "bs", verbose = FALSE)
  se <- summary(boot, what = "se")
  bootstrap_mclust_table(se$pro, se$mean, se$variance, profiles)
}

test_that("the maximum bootstrapped is mclust's", {
  skip_without_reference("mclust")
  fit <- bootstrap_fit()
  reference <- bootstrap_reference()
  table <- as.data.frame(parameter_inference(fit))
  profiles <- bootstrap_labels(table, reference)
  expect_reference(as.numeric(logLik(fit)), reference$loglik, reference = "mclust",
                   covers = c("lpa()", "logLik.multilpa()"),
                   quantity = "log likelihood, faithful, two profiles, VVV", tolerance = 1e-8,
                   measure = "absolute")
  # EM stops within about sqrt(1e-12) of the maximum in the parameters.
  expect_reference(bootstrap_latents_table(table, "estimate"),
                   bootstrap_mclust_table(reference$parameters$pro, reference$parameters$mean,
                                          reference$parameters$variance$sigma, profiles),
                   reference = "mclust", covers = c("lpa()", "parameter_inference()"),
                   quantity = "estimates, faithful, two profiles, VVV", tolerance = 1e-5,
                   measure = "scaled", key = c("outcome", "parameter", "term"))
})

test_that("bootstrap standard errors agree with MclustBootstrap within Monte Carlo error", {
  skip_on_cran()
  skip_without_reference("mclust")
  fit <- bootstrap_fit()
  reference <- bootstrap_reference()
  profiles <- bootstrap_labels(as.data.frame(parameter_inference(fit)), reference)
  # Two independent seeds on each side.
  seeds <- data.frame(latents = c(20261210L, 20261212L), mclust = c(20261211L, 20261213L))
  invisible(lapply(seq_len(nrow(seeds)), function(i) {
    boot <- parameter_inference(fit, method = "bootstrap", iter = 499, n_starts = 3,
                                max_iter = 10000, tol = 1e-10, seed = seeds$latents[i])
    expect_reference(bootstrap_latents_table(as.data.frame(boot), "standard_error"),
                     bootstrap_mclust_se(reference, seeds$mclust[i], 4999L, profiles),
                     reference = "mclust",
                     covers = c("parameter_inference()", "as.data.frame.latents_bootstrap()"),
                     quantity = sprintf(
                       "bootstrap standard errors (B = 499 vs 4999, seeds %d / %d), faithful, VVV",
                       seeds$latents[i], seeds$mclust[i]),
                     tolerance = bootstrap_tolerance, measure = "relative",
                     key = c("outcome", "parameter", "term"),
                     note = "Seeded Monte Carlo: four standard deviations of the relative difference of two bootstrap standard errors (kurtosis 5).")
  }))
})
