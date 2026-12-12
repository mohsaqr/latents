# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(random_intercept = TRUE, weights = ): the random-intercept latent
# transition model (Muthen & Asparouhov 2022) under sampling weights, against
# Mplus Demo 9.1.1 (TYPE = MIXTURE, ESTIMATOR = MLR, WEIGHT, ALGORITHM =
# INTEGRATION, INTEGRATION = GAUSSHERMITE(30)); the run is in the kit
# equivalence/ri-lta-weights/ (2026-12-12) and its saved results are written
# to fixtures/ by fixtures/make-lta-random-intercept-weights.R.
#
# Data set e of the ri-lta kit: 10000 persons, two occasions of two binary
# items, a weight per person between 0.5 and 2.5. The Demo admits no larger
# model (four items and two class variables).
#
# Tolerances, fixed before the comparison was run, from the unweighted
# comparison of the same data in the ri-lta kit: Mplus stops at a derivative
# of 1e-8 and saves eight digits, and with the Gauss-Hermite rule its
# likelihood is the one latents integrates; 1e-3 on the log likelihood
# (Mplus prints three decimals of 25201.807 and saves eight digits), 1e-4 on
# estimates, 1e-4 relative on standard errors (the unweighted comparison's
# 5e-5 is latents' finite-sample factor). The standard errors do not meet
# it and are recorded as a known difference whose cause is not established.

mplus <- reference_fixture("fixtures/lta-random-intercept-weights-mplus.json")
panel <- utils::read.table(reference_data("data/lta-random-intercept-weights-e.dat"),
                           header = TRUE)
fit <- lta(panel, c("u1", "u2"), id = "id", time = "time", n_profiles = 2,
           categorical = c("u1", "u2"), random_intercept = TRUE, weights = "w",
           n_starts = 4, seed = 1)

test_that("a weighted random-intercept transition model equals Mplus's", {
  covers <- "lta()"
  estimate <- mplus$estimate
  error <- mplus$standard_error
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c(covers, "logLik.multilpa_ri_lta()"),
                   quantity = "pseudo log likelihood, weights scaled to the sample size",
                   tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = c(covers, "coef.multilpa_ri_lta()"),
                   quantity = "number of free parameters", tolerance = 0)
  # Mplus's class 1 has the positive intercepts (its thresholds are the
  # intercepts with the sign changed); latents' profile with them is `high`.
  intercepts <- fit$intercepts
  high <- which.max(intercepts[, "u1"])
  low <- 3L - high
  errors <- sqrt(diag(vcov(fit)))
  named <- function(pattern) unname(errors[grep(pattern, names(errors))])
  expect_reference(c(intercepts[high, ], intercepts[low, ]),
                   -c(estimate$threshold_c1_u1, estimate$threshold_c1_u2,
                      estimate$threshold_c2_u1, estimate$threshold_c2_u2),
                   reference = "Mplus", covers = c(covers, "coef.multilpa_ri_lta()"),
                   quantity = "logit intercepts of the items by profile",
                   tolerance = 1e-4)
  expect_reference(unname(fit$loadings), c(estimate$loading_u1, estimate$loading_u2),
                   reference = "Mplus", covers = c(covers, "coef.multilpa_ri_lta()"),
                   quantity = "loadings of the random intercept", tolerance = 1e-4)
  expect_reference(unname(fit$initial_probabilities[high]), stats::plogis(estimate$c1_mean),
                   reference = "Mplus", covers = c(covers, "get_results.multilpa_ri_lta()"),
                   quantity = "initial probability of the first class", tolerance = 1e-4)
  transition <- fit$transition_probabilities
  expect_reference(c(transition[high, high], transition[low, high]),
                   stats::plogis(c(estimate$c2_mean + estimate$c2_on_c1, estimate$c2_mean)),
                   reference = "Mplus", covers = c(covers, "get_results.multilpa_ri_lta()"),
                   quantity = "transition probabilities into the first class",
                   tolerance = 1e-4)
  intercept_errors <- matrix(named("^intercept"), 2L, byrow = TRUE)
  expect_known_difference(
    c(named("^loading"), intercept_errors[high, ], intercept_errors[low, ],
      named("^initial")),
    c(error$loading_u1, error$loading_u2, error$threshold_c1_u1, error$threshold_c1_u2,
      error$threshold_c2_u1, error$threshold_c2_u2, error$c1_mean),
    reference = "Mplus", covers = c(covers, "vcov.multilpa_ri_lta()"),
    quantity = "sandwich standard errors of the loadings, intercepts and initial logit",
    tolerance = 1e-4, measure = "relative",
    reason = paste(
      "Mplus's weighted MLR standard errors are smaller than latents' by 2e-4 to",
      "9e-4 of their value (largest absolute difference 1.8e-4). Without weights",
      "the two differ on these data only by latents' factor n / (n - 1) (5e-5,",
      "ri-lta kit), and the estimates agree here to 1.2e-7. latents' sandwich is",
      "checked against one built from each person's weighted score",
      "(tests/testthat/test-lta-random-intercept-weights.R). The cause in Mplus is",
      "not established: centring the weighted scores does not account for it",
      "(equivalence/ri-lta-weights/standard-error-cause.R)."))
})
