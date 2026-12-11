# Latent transition options added in M6: Viterbi decoding and filtered
# probabilities (get_viterbi(), get_filtered()), perfect measurement (manifest
# Markov and mixture Markov chains), group-class covariates, direct effects
# and partial measurement invariance. The comparisons with Mplus, Latent GOLD,
# depmixS4 and seqHMM are in tests/equivalence/test-lta-completion.R.
skip_on_cran()

with_local_seed <- function(seed, code) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  code
}

# A first-order chain of `n_occasions` draws per unit.
draw_chain <- function(n_occasions, initial, transition) {
  state <- integer(n_occasions)
  state[1L] <- sample(length(initial), 1L, prob = initial)
  for (t in seq_len(n_occasions)[-1L]) {  # simulation only: each draw needs the last
    state[t] <- sample(ncol(transition), 1L, prob = transition[state[t - 1L], ])
  }
  state
}

# Gaussian panel of unequal lengths (2 to 5 occasions), two profiles.
gaussian_panel <- with_local_seed(11, do.call(rbind, lapply(seq_len(60), function(i) {
  n_occasions <- sample(2:5, 1L)
  state <- draw_chain(n_occasions, c(0.6, 0.4), matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE))
  data.frame(id = i, time = seq_len(n_occasions),
             y1 = stats::rnorm(n_occasions, c(-1, 1)[state]),
             y2 = stats::rnorm(n_occasions, c(0, 1.5)[state], 0.8),
             x = round(stats::rnorm(1L), 3))
})))

# Observed three-state sequences from two chains; the chain depends on w.
state_panel <- with_local_seed(12, do.call(rbind, lapply(seq_len(250), function(i) {
  w <- stats::rnorm(1L)
  stable <- stats::runif(1L) < stats::plogis(0.2 + 1.2 * w)
  transition <- if (stable) {
    matrix(c(0.85, 0.1, 0.05, 0.1, 0.8, 0.1, 0.05, 0.1, 0.85), 3, byrow = TRUE)
  } else {
    matrix(c(0.4, 0.4, 0.2, 0.3, 0.3, 0.4, 0.35, 0.35, 0.3), 3, byrow = TRUE)
  }
  data.frame(id = i, time = 1:4, state = draw_chain(4L, c(0.4, 0.3, 0.3), transition),
             w = w)
})))

# Every path of every unit, scored on the fit's own chain: the exact maximum.
# The chain holds each occasion's emission (units by states, the unit's
# offset removed) and transition arrays; the sum over paths is written here.
brute_force_paths <- function(fit) {
  chain <- .lta_chain(fit)
  n_states <- length(chain$profile_of_state)
  layout <- chain$layout
  do.call(rbind, lapply(seq_len(nrow(layout$slot)), function(g) {
    steps <- seq_len(layout$span[g])
    observed <- steps[!is.na(layout$slot[g, steps])]
    paths <- as.matrix(expand.grid(rep(list(seq_len(n_states)), length(steps))))
    score <- vapply(seq_along(chain$log_initial), function(h) {
      apply(paths, 1L, function(path) {
        emission <- vapply(steps, function(t) chain$emission[[t]][g, path[t]], numeric(1))
        moves <- vapply(steps[-1L], function(t) {
          chain$log_transition[[h]][[t - 1L]][g, path[t - 1L], path[t]]
        }, numeric(1))
        chain$log_prior[g, h] + chain$log_initial[[h]][g, path[1L]] + sum(emission) +
          sum(moves)
      })
    }, numeric(nrow(paths)))
    score <- matrix(score, nrow(paths))
    best <- which(score == max(score), arr.ind = TRUE)[1L, ]
    data.frame(group = chain$group_values[g], step = observed,
               group_class = unname(best[2L]),
               profile = chain$profile_of_state[paths[best[1L], observed]],
               log_total = max(score) + log(sum(exp(score - max(score)))) + chain$offset[g])
  }))
}

test_that("the Viterbi path is the most probable path, class included", {
  fit <- quietly(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                      n_group_classes = 2, n_starts = 2, seed = 3))
  decoded <- get_viterbi(fit)
  exact <- brute_force_paths(fit)
  expect_s3_class(decoded, "data.frame")
  expect_identical(nrow(decoded), nrow(gaussian_panel))
  expect_identical(names(decoded), c("group", "time", "group_class", "profile",
                                     "local_profile", "path_probability"))
  expect_identical(decoded$profile, exact$profile)
  expect_identical(decoded$group_class, as.integer(exact$group_class))
  # every probability is a proper one and the same on each row of a unit
  expect_true(all(decoded$path_probability > 0 & decoded$path_probability <= 1))
  expect_identical(lengths(tapply(decoded$path_probability, decoded$group, unique)),
                   rep(1L, length(unique(decoded$group))), ignore_attr = TRUE)
})

test_that("filtered probabilities sum to one and end at the smoothed ones", {
  fit <- lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
             n_starts = 2, seed = 3)
  filtered <- get_filtered(fit)
  expect_identical(names(filtered), c("group", "time", "profile", "probability", "modal"))
  expect_identical(nrow(filtered), 2L * nrow(gaussian_panel))
  totals <- tapply(filtered$probability, paste(filtered$group, filtered$time), sum)
  expect_equal(as.vector(totals), rep(1, nrow(gaussian_panel)), tolerance = 1e-12)
  expect_identical(as.vector(tapply(filtered$modal, paste(filtered$group, filtered$time), sum)),
                   rep(1L, nrow(gaussian_panel)))
  # at a unit's last occasion filtering and smoothing condition on the same data
  last <- stats::aggregate(time ~ id, gaussian_panel, max)
  ends <- merge(filtered, data.frame(group = last$id, time = last$time))
  posteriors <- get_results(fit, "posteriors")
  smoothed <- merge(posteriors, data.frame(group = last$id, row = which(
    gaussian_panel$time == ave(gaussian_panel$time, gaussian_panel$id, FUN = max))))
  ends <- ends[order(ends$group, ends$profile), ]
  smoothed <- smoothed[order(smoothed$group, smoothed$profile), ]
  expect_equal(ends$probability, smoothed$posterior, tolerance = 1e-8)
})

test_that("the forward recursion gives the fit's log likelihood", {
  fit <- quietly(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                      n_group_classes = 2, n_starts = 2, seed = 3))
  chain <- .lta_chain(fit)
  forward <- .lta_forward_terms(chain)
  expect_equal(sum(forward$log_likelihood + chain$offset), as.numeric(logLik(fit)),
               tolerance = 1e-8)
  exact <- brute_force_paths(fit)
  expect_equal(sum(unique(exact[c("group", "log_total")])$log_total),
               as.numeric(logLik(fit)), tolerance = 1e-8)
})

test_that("decoding takes the general engine, second order and known classes", {
  general <- quietly(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                          transitions = "occasion", n_starts = 2, seed = 3))
  expect_identical(nrow(get_viterbi(general)), nrow(gaussian_panel))
  expect_identical(get_viterbi(general)$profile, brute_force_paths(general)$profile)
  second <- quietly(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                         order = 2, n_starts = 2, seed = 3))
  expect_true(all(get_viterbi(second)$profile %in% 1:2))
  known <- transform(gaussian_panel, site = ifelse(id %% 2 == 0, "a", "b"))
  known_fit <- lta(known, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   known_class = "site", n_starts = 2, seed = 3)
  decoded <- get_viterbi(known_fit)
  expect_true("known_class" %in% names(decoded))
  expect_setequal(unique(decoded$known_class), c("a", "b"))
})

test_that("a relabelled fit decodes to the relabelled path", {
  fit <- lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
             n_starts = 2, seed = 3)
  swapped <- fit
  swapped$means <- fit$means[2:1, , drop = FALSE]
  swapped$variances <- fit$variances[2:1, , drop = FALSE]
  swapped$initial_probabilities <- fit$initial_probabilities[, 2:1, drop = FALSE]
  swapped$transition_probabilities <- fit$transition_probabilities[2:1, 2:1, , drop = FALSE]
  expect_identical(get_viterbi(swapped)$profile, 3L - get_viterbi(fit)$profile)
  expect_equal(get_viterbi(swapped)$path_probability, get_viterbi(fit)$path_probability,
               tolerance = 1e-12)
  original <- get_filtered(fit)
  relabelled <- get_filtered(swapped)
  expect_equal(relabelled$probability[relabelled$profile == 1],
               original$probability[original$profile == 2], tolerance = 1e-12)
})

test_that("perfect measurement reproduces the observed transition proportions", {
  fit <- lta(state_panel, "state", "id", n_profiles = 3, time = "time",
             measurement = "perfect", n_starts = 1, seed = 1)
  expect_s3_class(fit, "multilpa_lta")
  ordered <- state_panel[order(state_panel$id, state_panel$time), ]
  from <- ordered$state[-nrow(ordered)]
  to <- ordered$state[-1L]
  same_unit <- ordered$id[-nrow(ordered)] == ordered$id[-1L]
  counts <- table(factor(from[same_unit], 1:3), factor(to[same_unit], 1:3))
  proportions <- prop.table(counts, 1L)
  first <- prop.table(table(factor(ordered$state[ordered$time == 1], 1:3)))
  transitions <- get_results(fit, "transitions")
  expect_equal(transitions$probability,
               as.vector(t(proportions))[seq_len(nrow(transitions))], tolerance = 1e-6)
  initial <- get_results(fit, "initial")
  expect_equal(initial$probability, as.vector(first), tolerance = 1e-6)
  closed_form <- sum(counts * log(proportions)) + sum(table(ordered$state[ordered$time == 1]) *
                                                        log(first))
  expect_equal(as.numeric(logLik(fit)), closed_form, tolerance = 1e-8)
  expect_equal(attr(logLik(fit), "df"), 8)
  # the Viterbi path of a perfectly measured chain is the observed sequence
  expect_identical(get_viterbi(fit)$profile, ordered$state)
  filtered <- get_filtered(fit)
  expect_identical(filtered$probability[filtered$modal], rep(1, nrow(ordered)))
})

test_that("group covariates predict the chain a unit follows", {
  fit <- lta(state_panel, "state", "id", n_profiles = 3, time = "time",
             measurement = "perfect", n_group_classes = 2, group_covariates = "w",
             n_starts = 4, seed = 2)
  coefficients <- get_results(fit, "group_coefficients")
  expect_s3_class(coefficients, "data.frame")
  expect_identical(nrow(coefficients), 2L)
  expect_true(all(c("group_class", "reference", "term", "estimate", "standard_error",
                    "p_value") %in% names(coefficients)))
  expect_true(all(is.finite(coefficients$standard_error)))
  slope <- coefficients$estimate[coefficients$term == "w"]
  # the stable chain has the higher probability as w rises, whichever its label
  expect_gt(abs(slope), 0.5)
  base <- quietly(lta(state_panel, "state", "id", n_profiles = 3, time = "time",
                       measurement = "perfect", n_group_classes = 2, n_starts = 4, seed = 2))
  expect_equal(attr(logLik(fit), "df"), attr(logLik(base), "df") + 1, ignore_attr = TRUE)
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(base)))
})

test_that("direct effects and partial invariance add their parameters", {
  binary <- with_local_seed(13, do.call(rbind, lapply(seq_len(200), function(i) {
    state <- draw_chain(3L, c(0.5, 0.5), matrix(c(0.85, 0.15, 0.2, 0.8), 2, byrow = TRUE))
    z <- stats::rnorm(3L)
    data.frame(id = i, time = 1:3,
               u1 = stats::rbinom(3L, 1L, stats::plogis(c(-1.5, 1.5)[state] + c(0, 0.5, 1))),
               u2 = stats::rbinom(3L, 1L, stats::plogis(c(-1.2, 1.8)[state])),
               u3 = stats::rbinom(3L, 1L, stats::plogis(c(-1, 1.4)[state] + 0.9 * z)),
               z = z)
  })))
  items <- c("u1", "u2", "u3")
  base <- lta(binary, items, "id", n_profiles = 2, time = "time", categorical = items,
              n_starts = 2, seed = 1)
  direct <- lta(binary, items, "id", n_profiles = 2, time = "time", categorical = items,
                direct_effects = "u3 ~ z", n_starts = 2, seed = 1)
  effects <- get_results(direct, "direct_effects")
  expect_identical(nrow(effects), 1L)
  expect_gt(effects$estimate, 0.3)
  expect_equal(attr(logLik(direct), "df"), attr(logLik(base), "df") + 1, ignore_attr = TRUE)
  partial <- lta(binary, items, "id", n_profiles = 2, time = "time", categorical = items,
                 measurement = list(occasion = "u1"), n_starts = 2, seed = 1)
  # u1 gains a response probability per profile at each later occasion
  expect_equal(attr(logLik(partial), "df"), attr(logLik(base), "df") + 4)
  responses <- get_results(partial, "responses")
  expect_setequal(unique(responses$indicator), items)
  expect_gte(as.numeric(logLik(partial)), as.numeric(logLik(base)) - 1e-6)
})

# Fisher-identity scores against central differences, away from the optimum.
gradient_gap <- function(fit) {
  theta <- .lta_pack(.lta_parameters(fit), fit$variance_model, fit$extra_data)
  shifted <- theta + 0.02 * cos(seq_along(theta))
  log_likelihood <- function(v) {
    .lta_expectation(fit$x, fit$codes, fit$layout, fit$designs, .lta_unpack(v, fit),
                     fit$occasion_of_row, NULL, fit$extra_data,
                     isTRUE(fit$perfect))$log_likelihood
  }
  numeric_gradient <- vapply(seq_along(shifted), function(j) {
    h <- 1e-5 * max(1, abs(shifted[j]))
    (log_likelihood(replace(shifted, j, shifted[j] + h)) -
       log_likelihood(replace(shifted, j, shifted[j] - h))) / (2 * h)
  }, numeric(1))
  max(abs(unname(colSums(.lta_group_scores(shifted, fit))) - numeric_gradient))
}

test_that("the analytic gradient of each new option matches a numerical one", {
  covariates <- lta(state_panel, "state", "id", n_profiles = 3, time = "time",
                    measurement = "perfect", n_group_classes = 2, group_covariates = "w",
                    n_starts = 2, seed = 2)
  expect_lt(gradient_gap(covariates), 1e-5)
  direct <- lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                direct_effects = "y1 ~ x", n_starts = 2, seed = 2)
  expect_lt(gradient_gap(direct), 1e-5)
  partial <- lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                 measurement = list(occasion = "y2"), n_starts = 2, seed = 2)
  expect_lt(gradient_gap(partial), 1e-5)
})

test_that("the new options refuse what they cannot fit, by class", {
  expect_error(lta(state_panel, "state", "id", n_profiles = 3, time = "time",
                   group_covariates = "w"), class = "latents_bad_argument")
  varying <- transform(state_panel, w = w + time)
  expect_error(lta(varying, "state", "id", n_profiles = 3, time = "time",
                   measurement = "perfect", n_group_classes = 2, group_covariates = "w"),
               class = "latents_bad_data")
  expect_error(lta(state_panel, "state", "id", n_profiles = 2, time = "time",
                   measurement = "perfect"), class = "latents_bad_argument")
  expect_error(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   measurement = "perfect"), class = "latents_bad_argument")
  expect_error(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   measurement = list(occasion = "nope")), class = "latents_bad_argument")
  expect_error(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   measurement = list(free = "y1")), class = "latents_bad_argument")
  expect_error(lta(gaussian_panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   measurement = list(occasion = "y1"), direct_effects = "y2 ~ x"),
               class = "latents_bad_argument")
  expect_error(get_viterbi(lm(y1 ~ y2, gaussian_panel)), class = "latents_not_a_fit")
  expect_error(get_filtered(data.frame()), class = "latents_bad_argument")
})

test_that("measurement options nest as their parameters do", {
  expect_true(.lta_measurement_nested("invariant", list(occasion = "y1")))
  expect_true(.lta_measurement_nested(list(occasion = "y1"), list(occasion = c("y1", "y2"))))
  expect_true(.lta_measurement_nested(list(occasion = "y1"), "occasion"))
  expect_false(.lta_measurement_nested(list(occasion = c("y1", "y2")), list(occasion = "y1")))
  expect_false(.lta_measurement_nested("occasion", list(occasion = "y1")))
  expect_true(.lta_measurement_nested("perfect", "perfect"))
  expect_false(.lta_measurement_nested("invariant", "perfect"))
})

test_that("bootstrap_lrt() takes perfect measurement and refuses what it cannot simulate", {
  one <- lta(state_panel, "state", "id", n_profiles = 3, time = "time",
             measurement = "perfect", n_starts = 1, seed = 1)
  two <- quietly(lta(state_panel, "state", "id", n_profiles = 3, time = "time",
                     measurement = "perfect", n_group_classes = 2, n_starts = 3, seed = 1))
  test <- quietly(bootstrap_lrt(one, two, state_panel, iter = 2, seed = 1))
  expect_identical(test$n_valid + test$n_invalid, 2L)
  covariates <- quietly(lta(state_panel, "state", "id", n_profiles = 3, time = "time",
                            measurement = "perfect", n_group_classes = 2,
                            group_covariates = "w", n_starts = 3, seed = 1))
  expect_error(bootstrap_lrt(two, covariates, state_panel, iter = 2, seed = 1),
               class = "latents_unsupported_bootstrap")
  expect_s3_class(compare_models(two, covariates), "data.frame")
})
