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

test_that("a random-intercept model with a stayer class equals Mplus's", {
  # Mplus's mover-stayer model in the form of its User's Guide example 8.15
  # (PARAMETERIZATION = PROBABILITY) with the random intercept, on a
  # simulated panel of 2000 persons at 3 occasions, three in ten never
  # moving: class `c#1` are the stayers (transition probabilities fixed at 1
  # and 0), `c#2` the movers with a transition matrix per move. Its class
  # parameters are probabilities, which latents' tables hold: a tolerance of
  # 1e-4 on a logit is at most 2.5e-5 on its probability. In latents:
  # `mover_stayer = TRUE` with `transitions = "occasion"`.
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-stay-probability-mplus.json")
  stay <- utils::read.csv(reference_data("data/lta-random-intercept-chain-stay.csv"))
  fit <- lta(stay, chain_sim_items, id = "id", time = "time", n_profiles = 2,
             categorical = chain_sim_items, random_intercept = TRUE, mover_stayer = TRUE,
             transitions = "occasion", n_starts = 6, seed = 1)
  classes <- chain_classes(fit, mplus, "u1")
  data_name <- "simulated panel with stayers"
  expect_chain_measurement(fit, mplus, classes, data_name)
  shares <- get_results(fit, "group_classes")
  initial <- get_results(fit, "initial")
  moves <- get_results(fit, "transitions")
  # The rows of Mplus's class parameters: the stayers' share, the probability
  # of its class 1 at the first occasion for the stayers and for the movers,
  # and the movers' probabilities of entering class 1 from each class.
  first <- function(class) {
    initial[initial$group_class == class & initial$profile == classes[1L], ]
  }
  into <- function(occasion, from) {
    moves[moves$occasion == occasion & moves$from == classes[from] &
            moves$to == classes[1L], ]
  }
  columns <- c("probability", "standard_error")
  rows <- rbind(shares[shares$group_class == "stayers", columns], first("stayers")[columns],
                first("movers")[columns], into(2L, 1L)[columns], into(2L, 2L)[columns],
                into(3L, 1L)[columns], into(3L, 2L)[columns])
  names_of <- c("stayer_share", "stayer_first", "mover_first", "c2_from_c1", "c2_from_c2",
                "c3_from_c1", "c3_from_c2")
  expect_reference(rows$probability, unname(unlist(mplus$estimate)[names_of]),
                   reference = "Mplus", covers = c("lta()", "get_results.multilpa_ri_lta()"),
                   quantity = paste("share of stayers, initial probabilities of the two",
                                    "classes and the movers' transition probabilities per",
                                    "occasion,", data_name),
                   tolerance = 2.5e-5)
  expect_reference(rows$standard_error, unname(unlist(mplus$standard_error)[names_of]),
                   reference = "Mplus",
                   covers = c("lta()", "get_results.multilpa_ri_lta()",
                              "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of the share of stayers, the initial",
                                    "and the transition probabilities,", data_name),
                   tolerance = 1e-4, measure = "relative")
  # The same model in Mplus's logit form: the movers are `c#1` and the
  # stayers `c#2`, the reference class, whose class means of c2 and c3 are
  # fixed at -20 and regressions on the class before at 40 (leaving with
  # probability 2e-9, below every tolerance here). The movers' class means
  # are that -20 plus the regression on the mover class.
  logit <- reference_fixture("fixtures/lta-random-intercept-chain-stay-logit-mplus.json")
  estimate <- unlist(logit$estimate)
  error <- unlist(logit$standard_error)
  covariance <- vcov(fit)
  # Both Mplus runs number the classes alike.
  expect_identical(chain_classes(fit, logit, "u1"), classes)
  expect_reference(as.numeric(logLik(fit)), logit$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood (Mplus's logit form),", data_name),
                   tolerance = 1e-3)
  by_move <- lapply(2:3, function(occasion) {
    chain_move(fit, classes, sprintf("transition.occasion_%d.", occasion))
  })
  names_of <- c("c2_on_c", "c2_on_c1", "c3_on_c", "c3_on_c2")
  expect_reference(unlist(lapply(by_move, `[[`, "estimate")),
                   unname(estimate[names_of] + c(-20, 0, -20, 0)), reference = "Mplus",
                   covers = chain_covers,
                   quantity = paste("the movers' transition logits per occasion,", data_name),
                   tolerance = 1e-4)
  expect_reference(unlist(lapply(by_move, `[[`, "error")), unname(error[names_of]),
                   reference = "Mplus", covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of the movers' transition logits,",
                                    data_name),
                   tolerance = 1e-4, measure = "relative")
  # The movers' logit against the stayers, the stayers' initial logit (the
  # mean of c1 in the reference class) and the movers' less the stayers'
  # (the regression of c1 on the mover class).
  direction <- if (classes[1L] == 1L) 1 else -1
  mover <- "initial.profile_1"
  stayer <- "stayer.initial.profile_1"
  expect_reference(
    unname(c(-coef(fit)[["stayer.class"]], direction * coef(fit)[[stayer]],
             direction * (coef(fit)[[mover]] - coef(fit)[[stayer]]))),
    unname(estimate[c("c_mean", "c1_mean", "c1_on_c")]), reference = "Mplus",
    covers = chain_covers,
    quantity = paste("logit of the movers against the stayers, the stayers' initial",
                     "logit and the movers' less the stayers',", data_name),
    tolerance = 1e-4)
  expect_reference(
    unname(sqrt(c(covariance["stayer.class", "stayer.class"], covariance[stayer, stayer],
                  covariance[mover, mover] + covariance[stayer, stayer] -
                    2 * covariance[mover, stayer]))),
    unname(error[c("c_mean", "c1_mean", "c1_on_c")]), reference = "Mplus",
    covers = c("lta()", "vcov.multilpa_ri_lta()"),
    quantity = paste("standard errors of the class logit and the initial logits,",
                     data_name),
    tolerance = 1e-4, measure = "relative")
})

# The log likelihood of the life-satisfaction model by its definition, in
# Mplus's parameters: a sum over the 32 paths of classes, the intercept
# integrated on a grid of 0.005 from -10 to 10 (grids of 0.01 to 0.001 give
# the same value to 1e-9: equivalence/ri-lta-chain/life-investigate.R). Uses
# nothing of the package.
life_dense_likelihood <- function(life, parameters) {
  grid <- seq(-10, 10, by = 0.005)
  weight <- stats::dnorm(grid) * 0.005
  responses <- vapply(1:5, function(occasion) {
    part <- life[life$time == occasion, ]
    part$satisf[order(part$id)]
  }, numeric(length(unique(life$id))))
  pattern <- apply(responses, 1L, paste, collapse = "")
  counted <- table(pattern)
  # Grid points by classes: the probability of a response of 1.
  positive <- vapply(parameters$thresholds, function(threshold) {
    stats::plogis(-threshold + parameters$loading * grid)
  }, numeric(length(grid)))
  first <- stats::plogis(parameters$initial)
  # Per move, row `origin`: the probabilities of classes 1 and 2.
  moves <- lapply(1:4, function(move) {
    into_first <- stats::plogis(parameters$means[move] + c(parameters$slopes[move], 0))
    cbind(into_first, 1 - into_first)
  })
  paths <- as.matrix(expand.grid(rep(list(1:2), 5L)))
  prior <- apply(paths, 1L, function(path) {
    c(first, 1 - first)[path[1L]] *
      prod(vapply(1:4, function(move) moves[[move]][path[move], path[move + 1L]],
                  numeric(1)))
  })
  sum(vapply(names(counted), function(key) {
    observed <- as.integer(strsplit(key, "")[[1L]])
    likelihood <- Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
      prior[row] * Reduce(`*`, lapply(1:5, function(occasion) {
        probability <- positive[, paths[row, occasion]]
        if (observed[occasion] == 1L) probability else 1 - probability
      }))
    }))
    counted[[key]] * log(sum(weight * likelihood))
  }, numeric(1)))
}

test_that("the published life-satisfaction model with transitions per occasion: Mplus", {
  # Muthen & Asparouhov (2022), life satisfaction: 5147 persons, one binary
  # item at five occasions, two classes, a transition matrix per move. The
  # authors' input, with the criteria of this kit and Gauss-Hermite
  # integration at 69 points (the most Mplus takes) and at 30.
  #
  # The loading is 2.28 and the likelihood nearly flat (standard errors of
  # 0.4 to 0.9 on the thresholds and class logits), so the integration rule
  # shows in the estimates. What was run (2026-12-21, kit
  # equivalence/ri-lta-chain/, life-investigate.R on ci run
  # 20261221-222920-latents-p2-e3): the maximum of the definition's
  # likelihood itself (Newton steps on numDeriv derivatives of the dense
  # sum) is -15267.386836; latents is within 2.0e-5 of its estimates and
  # 7.6e-5 (relative) of its standard errors; Mplus at 30 points is 1.2e-3
  # and 2.5e-3 away and prints a log likelihood 1.6e-4 below the definition's
  # at its own estimates, at 50 points 6.4e-6 and 1.8e-5, at 15 points 0.064
  # and 0.11.
  # Mplus at 69 points is therefore the reference, at the tolerances of the
  # other comparisons of this file, and its 30-point run a known difference.
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-life-occasion-gh69-mplus.json")
  coarse <- reference_fixture("fixtures/lta-random-intercept-chain-life-occasion-mplus.json")
  life <- utils::read.csv(reference_data("data/lta-random-intercept-chain-life.csv"))
  fit <- lta(life, "satisf", id = "id", time = "time", n_profiles = 2,
             categorical = "satisf", random_intercept = TRUE, transitions = "occasion",
             n_starts = 6, seed = 1)
  classes <- chain_classes(fit, mplus, "satisf", "threshold_c1", "threshold_c2")
  data_name <- "life satisfaction (Muthen & Asparouhov 2022)"
  errors <- sqrt(diag(vcov(fit)))
  measured <- c("loading.satisf", sprintf("intercept.profile_%d.satisf", classes))
  moves <- lapply(2:5, function(occasion) {
    chain_move(fit, classes, sprintf("transition.occasion_%d.", occasion))
  })
  direction <- if (classes[1L] == 1L) 1 else -1
  means <- c("cb_mean", "cc_mean", "cd_mean", "ce_mean")
  slopes <- c("cb_on_ca", "cc_on_cb", "cd_on_cc", "ce_on_cd")
  ours_estimate <- unname(c(coef(fit)[measured], unlist(lapply(moves, `[[`, "estimate")),
                            direction * coef(fit)[["initial.profile_1"]]))
  ours_error <- unname(c(errors[measured], unlist(lapply(moves, `[[`, "error"))))
  # Mplus's values in the same order; its loading with latents' sign.
  theirs_estimate <- function(run) {
    estimate <- unlist(run$estimate)
    unname(c(abs(estimate[["loading"]]), -estimate[c("threshold_c1", "threshold_c2")],
             estimate[as.vector(rbind(means, slopes))], estimate[["ca_mean"]]))
  }
  theirs_error <- function(run) {
    unname(unlist(run$standard_error)[c("loading", "threshold_c1", "threshold_c2",
                                        as.vector(rbind(means, slopes)))])
  }
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood,", data_name), tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = chain_covers,
                   quantity = paste("number of free parameters,", data_name), tolerance = 0)
  expect_reference(ours_estimate, theirs_estimate(mplus), reference = "Mplus",
                   covers = chain_covers,
                   quantity = paste("loading, logit intercepts, transition logits and",
                                    "initial logit (Mplus at 69 points),", data_name),
                   tolerance = 1e-4)
  expect_reference(ours_error, theirs_error(mplus), reference = "Mplus",
                   covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of the loading, intercepts and",
                                    "transition logits (Mplus at 69 points),", data_name),
                   tolerance = 1e-4, measure = "relative")
  # The definition's likelihood at both programs' estimates. latents' own log
  # likelihood is integrated to 1e-9 per observed value (?lta): 25735 values.
  in_mplus <- function(estimate, initial) {
    list(loading = estimate[1L], thresholds = -estimate[2:3], initial = initial,
         means = estimate[c(4L, 6L, 8L, 10L)], slopes = estimate[c(5L, 7L, 9L, 11L)])
  }
  dense_ours <- life_dense_likelihood(life, in_mplus(ours_estimate, ours_estimate[12L]))
  coarse_estimate <- theirs_estimate(coarse)
  dense_coarse <- life_dense_likelihood(life, in_mplus(coarse_estimate, coarse_estimate[12L]))
  expect_reference(as.numeric(logLik(fit)), dense_ours,
                   reference = "independent: sum over the 32 paths on a dense grid, base R",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood at latents' estimates,", data_name),
                   tolerance = 2.6e-5)
  # latents' estimates are the higher point of the likelihood itself.
  expect_gte(dense_ours, dense_coarse)
  reason <- paste(
    "Mplus's 30-point Gauss-Hermite rule does not resolve this likelihood (loading",
    "2.28, nearly flat): its log likelihood is 1.6e-4 below the model's at its own",
    "estimates, and its estimates move to latents' when it integrates on 50 or 69",
    "points.")
  expect_known_difference(
    ours_estimate, coarse_estimate, reference = "Mplus", covers = chain_covers,
    quantity = paste("loading, logit intercepts, transition logits and initial logit",
                     "(Mplus at 30 points),", data_name),
    tolerance = 1e-4, reason = reason,
    agrees_with = "Mplus INTEGRATION = GAUSSHERMITE(69) (this test)")
  expect_known_difference(
    ours_error, theirs_error(coarse), reference = "Mplus",
    covers = c("lta()", "vcov.multilpa_ri_lta()"),
    quantity = paste("standard errors of the loading, intercepts and transition logits",
                     "(Mplus at 30 points),", data_name),
    tolerance = 1e-4, measure = "relative", reason = reason,
    agrees_with = "Mplus INTEGRATION = GAUSSHERMITE(69) (this test)")
})

# The standard errors of a second-order model with two profiles from its
# definition: each response pattern's sum over the paths of states (the first
# move first order, the later ones by the two states before), the intercept
# integrated on a grid of 0.05 from -8 to 8, and the numDeriv Hessian of that
# log likelihood at `theta` (latents' coefficients, by name). Uses nothing
# else of the package. A grid of 0.025 from -9 to 9 gives the same log
# likelihood and standard errors (equivalence/ri-lta-chain/sec-dense.R).
second_dense_errors <- function(data, items, theta) {
  data <- data[order(data$id, data$time), ]
  occasions <- length(unique(data$time))
  wide <- matrix(t(as.matrix(data[items])), ncol = occasions * length(items), byrow = TRUE)
  key <- apply(wide, 1L, paste, collapse = "")
  patterns <- wide[match(unique(key), key), , drop = FALSE]
  counts <- as.vector(table(key)[unique(key)])
  paths <- as.matrix(expand.grid(rep(list(1:2), occasions)))
  grid <- seq(-8, 8, by = 0.05)
  weight <- stats::dnorm(grid) * 0.05
  log_likelihood <- function(theta) {
    emission <- lapply(seq_len(occasions), function(occasion) {
      lapply(1:2, function(state) {
        Reduce(`*`, lapply(seq_along(items), function(item) {
          probability <- stats::plogis(
            theta[[sprintf("intercept.profile_%d.%s", state, items[item])]] +
              theta[[sprintf("loading.%s", items[item])]] * grid)
          response <- patterns[, (occasion - 1L) * length(items) + item]
          outer(response, probability) + outer(1 - response, 1 - probability)
        }))
      })
    })
    move <- function(name, origin, destination) {
      leaving <- stats::plogis(theta[[name]])
      if (origin == destination) 1 - leaving else leaving
    }
    first <- stats::plogis(theta[["initial.profile_1"]])
    prior <- apply(paths, 1L, function(path) {
      c(first, 1 - first)[path[1L]] *
        move(sprintf("transition.profile_%d->profile_%d", path[1L], 3L - path[1L]),
             path[1L], path[2L]) *
        prod(vapply(seq_len(occasions)[-(1:2)], function(occasion) {
          move(sprintf("transition2.profile_%d.profile_%d->profile_%d", path[occasion - 2L],
                       path[occasion - 1L], 3L - path[occasion - 1L]),
               path[occasion - 1L], path[occasion])
        }, numeric(1)))
    })
    likelihood <- Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
      prior[row] * Reduce(`*`, lapply(seq_len(occasions), function(occasion) {
        emission[[occasion]][[paths[row, occasion]]]
      }))
    }))
    sum(counts * log(drop(likelihood %*% weight)))
  }
  list(log_likelihood = log_likelihood(theta),
       errors = stats::setNames(sqrt(diag(solve(-numDeriv::hessian(log_likelihood, theta)))),
                                names(theta)))
}

test_that("a second-order random-intercept model equals Mplus's", {
  # A simulated panel of 2000 persons at 4 occasions whose moves after the
  # first depend on the class before the current one. Mplus: `c2 ON c1`; for
  # the moves into occasions 3 and 4, held equal, the class mean (`a`, the
  # logit of class 1 after two occasions in class 2), its regression on the
  # class two occasions back (`b`) and a regression on the class before that
  # is specific to the class two back (`g1`, `g2`); `ab` is `a + b` (MODEL
  # CONSTRAINT), the logit of class 1 from class 2 when the class before was 1.
  skip_without_reference("numDeriv")
  mplus <- reference_fixture("fixtures/lta-random-intercept-chain-sec-logit-mplus.json")
  sec <- utils::read.csv(reference_data("data/lta-random-intercept-chain-sec.csv"))
  fit <- lta(sec, chain_sim_items, id = "id", time = "time", n_profiles = 2,
             categorical = chain_sim_items, random_intercept = TRUE, order = 2,
             n_starts = 6, seed = 1)
  classes <- chain_classes(fit, mplus, "u1")
  data_name <- "simulated second-order panel"
  estimate <- unlist(mplus$estimate)
  error <- unlist(mplus$standard_error)
  errors <- sqrt(diag(vcov(fit)))
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood,", data_name), tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = chain_covers,
                   quantity = paste("number of free parameters,", data_name), tolerance = 0)
  loadings <- sprintf("loading_%s", chain_sim_items)
  thresholds <- c(sprintf("threshold_c1_%s", chain_sim_items),
                  sprintf("threshold_c2_%s", chain_sim_items))
  measured <- c(sprintf("loading.%s", chain_sim_items),
                sprintf("intercept.profile_%d.%s", classes[1L], chain_sim_items),
                sprintf("intercept.profile_%d.%s", classes[2L], chain_sim_items))
  expect_reference(unname(coef(fit)[measured]),
                   unname(c(sign(sum(estimate[loadings])) * estimate[loadings],
                            -estimate[thresholds])),
                   reference = "Mplus", covers = chain_covers,
                   quantity = paste("loadings of the random intercept and logit intercepts",
                                    "of the items by profile,", data_name),
                   tolerance = 1e-4)
  # The first move, then the later moves after class 2 and after class 1:
  # each as a class mean and a regression on the class before.
  moves <- list(chain_move(fit, classes, "transition."),
                chain_move(fit, classes, sprintf("transition2.profile_%d.", classes[2L])),
                chain_move(fit, classes, sprintf("transition2.profile_%d.", classes[1L])))
  names_of <- c("c2_mean", "c2_on_c1", "a", "g2", "ab", "g1")
  expect_reference(unlist(lapply(moves, `[[`, "estimate")), unname(estimate[names_of]),
                   reference = "Mplus",
                   covers = c(chain_covers, "get_results.multilpa_ri_lta()"),
                   quantity = paste("first-order logits of the first move and second-order",
                                    "logits of the later moves,", data_name),
                   tolerance = 1e-4)
  # Standard errors. Against the Hessian of the definition's log likelihood
  # (numDeriv), which uses nothing of latents' recursion or scores.
  definition <- second_dense_errors(sec, chain_sim_items, coef(fit))
  independent <- "independent: path sum on a dense grid and its numDeriv Hessian, base R"
  expect_reference(as.numeric(logLik(fit)), definition$log_likelihood, reference = independent,
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood at latents' estimates,", data_name),
                   tolerance = 2.4e-5)
  expect_reference(unname(errors), unname(definition$errors[names(errors)]),
                   reference = independent, covers = c("lta()", "vcov.multilpa_ri_lta()"),
                   quantity = paste("standard errors of every coefficient,", data_name),
                   tolerance = 1e-5, measure = "relative")
  # Mplus's standard errors are lower than both: the loadings' by 3.2e-4
  # (relative) at 30 Gauss-Hermite points, 2.7e-4 at 50 and 2.3e-4 at 69, the
  # most it takes, where latents' are within 1.3e-7 of the definition's
  # (equivalence/ri-lta-chain/sec-dense.R, ci run
  # 20261221-225131-latents-p2-e3). The estimates and the log likelihood
  # agree; what in Mplus's standard errors of this model differs is not
  # established.
  reason <- paste(
    "Mplus's standard errors of this model are up to 3.2e-4 (relative) below latents' at",
    "30 Gauss-Hermite points, 2.7e-4 at 50 and 2.3e-4 at 69 (loadings), while latents'",
    "equal those of the numDeriv Hessian of the definition's log likelihood to 1.3e-7;",
    "the cause in Mplus is not established.")
  expect_known_difference(
    unname(errors[measured]), unname(error[c(loadings, thresholds)]), reference = "Mplus",
    covers = c("lta()", "vcov.multilpa_ri_lta()"),
    quantity = paste("standard errors of the loadings and intercepts,", data_name),
    tolerance = 1e-4, measure = "relative", reason = reason, agrees_with = independent)
  expect_known_difference(
    unlist(lapply(moves, `[[`, "error")), unname(error[names_of]), reference = "Mplus",
    covers = c("lta()", "vcov.multilpa_ri_lta()"),
    quantity = paste("standard errors of the first- and second-order logits,", data_name),
    tolerance = 1e-4, measure = "relative", reason = reason, agrees_with = independent)
  direction <- if (classes[1L] == 1L) 1 else -1
  expect_reference(direction * coef(fit)[["initial.profile_1"]], estimate[["c1_mean"]],
                   reference = "Mplus", covers = chain_covers,
                   quantity = paste("initial logit,", data_name), tolerance = 1e-4)
  # The table of the later moves holds the probabilities of those logits.
  later <- get_results(fit, "second_order_transitions")
  entering <- later[later$from == classes[2L] & later$to == classes[1L], ]
  expect_reference(entering$probability[match(classes[2:1], entering$previous)],
                   unname(stats::plogis(estimate[c("a", "ab")])), reference = "Mplus",
                   covers = "get_results.multilpa_ri_lta()",
                   quantity = paste("probabilities of entering class 1 by the class before,",
                                    data_name),
                   tolerance = 1e-5)
})
