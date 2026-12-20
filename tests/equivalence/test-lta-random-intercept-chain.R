# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(random_intercept = TRUE) with transitions per occasion, covariates of
# the initial and transition logits and a stayer class, against Mplus 9.1.1
# (TYPE = MIXTURE, ESTIMATOR = ML, ALGORITHM = INTEGRATION, INTEGRATION =
# GAUSSHERMITE(30)). The runs are in the kit equivalence/ri-lta-chain/
# (2026-12-20); their saved results are written to fixtures/ by
# fixtures/make-lta-random-intercept-chain.py.
#
# Tolerances, fixed before the comparisons were run, are those of the
# comparison of the homogeneous model with the same Mplus settings
# (test-lta-random-intercept-weights.R): Mplus stops at a derivative of 1e-8
# and saves eight digits, and with the Gauss-Hermite rule its likelihood is
# the one latents integrates; 1e-3 on the log likelihood, 1e-4 on estimates,
# 1e-4 relative on standard errors (both from the observed information).
#
# Mplus's class 1 is matched to the profile with the same sign of the first
# indicator's intercept (an intercept is a threshold with the sign changed),
# and its loadings are given latents' sign (a positive sum). Its class
# logits are against the last class: `[c2#1]` is the logit of moving into
# class 1 from class 2, and `[c2#1] + c2#1 ON c1#1` that of staying in class
# 1, which latents holds as the logits of moving against staying.

chain_covers <- c("lta()", "coef.multilpa_ri_lta()")

# The profile that is Mplus's class 1, and the other.
chain_classes <- function(fit, mplus, item, threshold = "threshold_c1_u1",
                          other = "threshold_c2_u1") {
  first <- if (mplus$estimate[[threshold]] < mplus$estimate[[other]]) {
    which.max(fit$intercepts[, item])
  } else which.min(fit$intercepts[, item])
  c(first, 3L - first)
}

# Log likelihood, number of parameters, loadings and intercepts with their
# standard errors, for three binary indicators at two profiles.
expect_chain_measurement <- function(fit, mplus, classes, data_name) {
  estimate <- unlist(mplus$estimate)
  error <- unlist(mplus$standard_error)
  errors <- sqrt(diag(vcov(fit)))
  items <- fit$vars
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood,", data_name), tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = chain_covers,
                   quantity = paste("number of free parameters,", data_name), tolerance = 0)
  loadings <- sprintf("loading_%s", items)
  expect_reference(unname(fit$loadings), unname(sign(sum(estimate[loadings])) * estimate[loadings]),
                   reference = "Mplus", covers = chain_covers,
                   quantity = paste("loadings of the random intercept,", data_name),
                   tolerance = 1e-4)
  thresholds <- c(sprintf("threshold_c1_%s", items), sprintf("threshold_c2_%s", items))
  intercepts <- c(sprintf("intercept.profile_%d.%s", classes[1L], items),
                  sprintf("intercept.profile_%d.%s", classes[2L], items))
  expect_reference(unname(coef(fit)[intercepts]), unname(-estimate[thresholds]),
                   reference = "Mplus", covers = chain_covers,
                   quantity = paste("logit intercepts of the items by profile,", data_name),
                   tolerance = 1e-4)
  expect_reference(unname(errors[c(sprintf("loading.%s", items), intercepts)]),
                   unname(error[c(loadings, thresholds)]), reference = "Mplus",
                   covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of the loadings and intercepts,", data_name),
                   tolerance = 1e-4, measure = "relative")
}

# The logits of one move as Mplus holds them: the mean of the later class
# variable (moving into class 1 from class 2) and its regression on the
# earlier one, with their standard errors from latents' covariance.
chain_move <- function(fit, classes, prefix) {
  leave <- sprintf("%sprofile_%d->profile_%d", prefix, classes[1L], classes[2L])
  enter <- sprintf("%sprofile_%d->profile_%d", prefix, classes[2L], classes[1L])
  covariance <- vcov(fit)
  list(estimate = c(coef(fit)[[enter]], -coef(fit)[[leave]] - coef(fit)[[enter]]),
       error = sqrt(c(covariance[enter, enter],
                      covariance[enter, enter] + covariance[leave, leave] +
                        2 * covariance[enter, leave])))
}

expect_chain_moves <- function(fit, mplus, classes, occasions, means, slopes, data_name) {
  moves <- lapply(occasions, function(occasion) {
    chain_move(fit, classes, sprintf("transition.occasion_%d.", occasion))
  })
  names_of <- as.vector(rbind(means, slopes))
  expect_reference(unlist(lapply(moves, `[[`, "estimate")),
                   unname(unlist(mplus$estimate)[names_of]), reference = "Mplus",
                   covers = c(chain_covers, "get_results.multilpa_ri_lta()"),
                   quantity = paste("transition logits per occasion, as Mplus's class",
                                    "means and regressions,", data_name),
                   tolerance = 1e-4)
  expect_reference(unlist(lapply(moves, `[[`, "error")),
                   unname(unlist(mplus$standard_error)[names_of]), reference = "Mplus",
                   covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of the transition logits,", data_name),
                   tolerance = 1e-4, measure = "relative")
}

chain_sim <- utils::read.csv(reference_data("data/lta-random-intercept-chain-sim.csv"))
chain_sim_items <- c("u1", "u2", "u3")
chain_sim_fit <- function(...) {
  lta(chain_sim, chain_sim_items, id = "id", time = "time", n_profiles = 2,
      categorical = chain_sim_items, random_intercept = TRUE, n_starts = 6, seed = 1, ...)
}

test_that("a random-intercept model with transitions per occasion equals Mplus's", {
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-sim-occasion-mplus.json")
  fit <- chain_sim_fit(transitions = "occasion")
  classes <- chain_classes(fit, mplus, "u1")
  data_name <- "simulated panel, transitions per occasion"
  expect_chain_measurement(fit, mplus, classes, data_name)
  expect_chain_moves(fit, mplus, classes, 2:3, c("c2_mean", "c3_mean"),
                     c("c2_on_c1", "c3_on_c2"), data_name)
  direction <- if (classes[1L] == 1L) 1 else -1
  expect_reference(direction * coef(fit)[["initial.profile_1"]], mplus$estimate$c1_mean,
                   reference = "Mplus", covers = chain_covers,
                   quantity = "initial logit, simulated panel", tolerance = 1e-4)
})

test_that("a random-intercept model with an initial covariate equals Mplus's", {
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-sim-initial-mplus.json")
  fit <- chain_sim_fit(transitions = "occasion", initial_covariates = "x")
  classes <- chain_classes(fit, mplus, "u1")
  data_name <- "simulated panel, initial covariate"
  expect_chain_measurement(fit, mplus, classes, data_name)
  expect_chain_moves(fit, mplus, classes, 2:3, c("c2_mean", "c3_mean"),
                     c("c2_on_c1", "c3_on_c2"), data_name)
  # latents' initial logits are of profile 1 against profile 2.
  direction <- if (classes[1L] == 1L) 1 else -1
  initial <- c("initial.profile_1", "initial.x.profile_1")
  expect_reference(unname(direction * coef(fit)[initial]),
                   c(mplus$estimate$c1_mean, mplus$estimate$c1_on_x), reference = "Mplus",
                   covers = chain_covers,
                   quantity = "initial logit and its slope on the covariate",
                   tolerance = 1e-4)
  expect_reference(unname(sqrt(diag(vcov(fit)))[initial]),
                   c(mplus$standard_error$c1_mean, mplus$standard_error$c1_on_x),
                   reference = "Mplus", covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = "standard errors of the initial logit and its slope",
                   tolerance = 1e-4, measure = "relative")
})

test_that("a random-intercept model with transition covariates equals Mplus's", {
  # Slopes per origin, equal over the two moves: `x` is constant in a person,
  # `z` is read at the occasion moved into.
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-sim-transition-mplus.json")
  fit <- chain_sim_fit(transitions = "occasion", transition_covariates = c("x", "z"))
  classes <- chain_classes(fit, mplus, "u1")
  data_name <- "simulated panel, transition covariates"
  expect_chain_measurement(fit, mplus, classes, data_name)
  expect_chain_moves(fit, mplus, classes, 2:3, c("c2_mean", "c3_mean"),
                     c("c2_on_c1", "c3_on_c2"), data_name)
  # Mplus's slope in its class 1 is that of staying there, the negative of
  # latents' slope of leaving; in its class 2 it is latents' slope of moving
  # into class 1.
  leave <- sprintf("profile_%d->profile_%d", classes[1L], classes[2L])
  enter <- sprintf("profile_%d->profile_%d", classes[2L], classes[1L])
  slopes <- c(sprintf("transition.x.%s", c(leave, enter)),
              sprintf("transition.z.%s", c(leave, enter)))
  reference <- c("c1_x", "c2_x", "c1_z", "c2_z")
  expect_reference(unname(c(-1, 1, -1, 1) * coef(fit)[slopes]),
                   unname(unlist(mplus$estimate)[reference]), reference = "Mplus",
                   covers = chain_covers,
                   quantity = "slopes of the transition logits on the covariates, by origin",
                   tolerance = 1e-4)
  expect_reference(unname(sqrt(diag(vcov(fit)))[slopes]),
                   unname(unlist(mplus$standard_error)[reference]), reference = "Mplus",
                   covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = "standard errors of the slopes of the transition logits",
                   tolerance = 1e-4, measure = "relative")
})
