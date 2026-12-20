# Bayesian latent transition analysis by Gibbs sampling, `lta(estimator =
# "bayes")` (R/bayes-gibbs-lta.R): the forward filter, the smoother and the
# sequence draws against an enumeration of every sequence, the counts against
# a hand computation, the relabelling of a transition matrix, the posterior
# against the ML fit, the refusals. Mplus's Bayes estimator, an independent
# sampler and recovery are in equivalence/test-bayes-lta.R.

lta_panel <- function(n = 250, occasions = 3, seed = 4401) {
  withr::with_seed(seed, {
    transition <- rbind(c(0.8, 0.2), c(0.3, 0.7))
    states <- matrix(NA_integer_, n, occasions)
    states[, 1L] <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
    for (occasion in seq_len(occasions)[-1L]) {
      states[, occasion] <- 1L + (stats::runif(n) < transition[states[, occasion - 1L], 2L])
    }
    state <- as.vector(states)
    data.frame(id = rep(seq_len(n), times = occasions), time = rep(seq_len(occasions), each = n),
               u1 = as.integer(stats::runif(length(state)) < c(0.85, 0.15)[state]),
               u2 = as.integer(stats::runif(length(state)) < c(0.8, 0.2)[state]),
               y1 = stats::rnorm(length(state), c(0, 2.5)[state], c(1, 1.3)[state]),
               y2 = stats::rnorm(length(state), c(1, -1.5)[state], c(0.8, 1)[state]))
  })
}

bayes_lta <- function(...) suppressMessages(lta(..., estimator = "bayes"))

panel <- lta_panel()
items <- c("u1", "u2", "y1", "y2")
shared <- bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time",
                    categorical = c("u1", "u2"), n_chains = 4, n_iter = 1200, burn_in = 400,
                    seed = 1)

# A small layout with unequal lengths and a skipped occasion: unit 1 has rows
# 1-3, unit 2 rows 4-5, unit 3 row 6 then a gap then row 7.
small_layout <- function() {
  slot <- rbind(c(1L, 2L, 3L), c(4L, 5L, NA), c(6L, NA, 7L))
  latents:::.latents_gibbs_lta_layout(list(slot = slot, span = c(3L, 2L, 3L), n_occasions = 3L,
                                           n_observations = 7L))
}
small_emission <- function() {
  withr::with_seed(11, matrix(log(stats::runif(21, 0.05, 1)), 7L, 3L))
}
small_initial <- c(0.5, 0.3, 0.2)
small_transition <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.6, 0.3), c(0.25, 0.25, 0.5))
# Every sequence of a unit with its joint probability, by enumeration.
enumerate_unit <- function(rows, emission, initial, transition) {
  occasions <- length(rows)
  sequences <- as.matrix(expand.grid(rep(list(seq_along(initial)), occasions)))
  joint <- apply(sequences, 1L, function(sequence) {
    density <- vapply(seq_len(occasions), function(occasion) {
      if (is.na(rows[occasion])) 1 else exp(emission[rows[occasion], sequence[occasion]])
    }, numeric(1))
    moves <- if (occasions > 1L) {
      prod(transition[cbind(sequence[-occasions], sequence[-1L])])
    } else 1
    initial[sequence[1L]] * moves * prod(density)
  })
  list(sequences = sequences, joint = joint)
}

test_that("the forward filter gives the likelihood of an enumeration of every sequence", {
  layout <- small_layout()
  emission <- small_emission()
  forward <- latents:::.latents_gibbs_lta_forward(emission, layout, small_initial,
                                                  small_transition)
  units <- list(c(1L, 2L, 3L), c(4L, 5L), c(6L, NA, 7L))
  by_hand <- lapply(units, enumerate_unit, emission = emission, initial = small_initial,
                    transition = small_transition)
  expect_equal(forward$log_likelihood,
               sum(log(vapply(by_hand, function(unit) sum(unit$joint), numeric(1)))),
               tolerance = 1e-12)
  # The filtered probabilities at a unit's last occasion are the marginal of
  # its last profile.
  last <- by_hand[[1L]]
  expected <- as.vector(tapply(last$joint, last$sequences[, 3L], sum)) / sum(last$joint)
  expect_equal(forward$filtered[[3L]][1L, ], expected, tolerance = 1e-12)
})

test_that("the smoothed probabilities equal the marginals of the enumeration", {
  layout <- small_layout()
  emission <- small_emission()
  smoothed <- latents:::.latents_gibbs_lta_smoothed(emission, layout, small_initial,
                                                    small_transition)
  expect_equal(rowSums(smoothed), rep(1, 7L), tolerance = 1e-12)
  units <- list(c(1L, 2L, 3L), c(4L, 5L), c(6L, NA, 7L))
  invisible(lapply(units, function(rows) {
    unit <- enumerate_unit(rows, emission, small_initial, small_transition)
    invisible(lapply(which(!is.na(rows)), function(occasion) {
      expected <- as.vector(tapply(unit$joint, unit$sequences[, occasion], sum)) / sum(unit$joint)
      expect_equal(smoothed[rows[occasion], ], expected, tolerance = 1e-12)
    }))
  }))
})

test_that("backward sampling draws sequences with the probabilities of the enumeration", {
  # One unit with a skipped occasion, drawn 30000 times at once: the layout
  # repeats the unit, every copy reading the same two rows.
  copies <- 30000L
  emission <- small_emission()
  slot <- matrix(c(6L, NA, 7L), copies, 3L, byrow = TRUE)
  layout <- latents:::.latents_gibbs_lta_layout(list(slot = slot, span = rep(3L, copies),
                                                     n_occasions = 3L, n_observations = 7L))
  forward <- latents:::.latents_gibbs_lta_forward(emission, layout, small_initial,
                                                  small_transition)
  states <- withr::with_seed(5, latents:::.latents_gibbs_lta_sequences(
    forward$filtered, layout, small_transition))
  unit <- enumerate_unit(c(6L, NA, 7L), emission, small_initial, small_transition)
  expected <- unit$joint / sum(unit$joint)
  key <- function(sequences) {
    sequences[, 1L] + 3L * (sequences[, 2L] - 1L) + 9L * (sequences[, 3L] - 1L)
  }
  observed <- tabulate(key(states), 27L)[key(unit$sequences)] / copies
  # 27 shares of 30000 draws: each within five binomial standard errors.
  expect_true(all(abs(observed - expected) < 5 * sqrt(expected * (1 - expected) / copies)))
})

test_that("the counts of sampled sequences equal the hand computation", {
  layout <- small_layout()
  states <- rbind(c(1L, 1L, 2L), c(3L, 1L, NA), c(2L, 2L, 3L))
  counts <- latents:::.latents_gibbs_lta_counts(states, layout, 3L)
  expect_identical(counts$initial, c(1L, 1L, 1L))
  moves <- matrix(0, 3L, 3L)
  moves[1, 1] <- 1; moves[1, 2] <- 1; moves[3, 1] <- 1; moves[2, 2] <- 1; moves[2, 3] <- 1
  expect_equal(counts$moves, moves)
  # Rows 1-3 are unit 1, 4-5 unit 2, 6 and 7 unit 3's first and third occasions.
  expect_identical(counts$membership, c(1L, 1L, 2L, 3L, 1L, 2L, 3L))
})

test_that("the weighted draw takes each column with its share of the row", {
  weights <- matrix(c(1, 3, 6), 20000L, 3L, byrow = TRUE)
  drawn <- withr::with_seed(3, latents:::.latents_gibbs_lta_draw(weights))
  expect_true(all(drawn %in% 1:3))
  share <- tabulate(drawn, 3L) / length(drawn)
  expect_true(all(abs(share - c(0.1, 0.3, 0.6)) < 5 * sqrt(c(0.09, 0.21, 0.24) / length(drawn))))
  # A column of weight zero is never drawn.
  expect_false(any(latents:::.latents_gibbs_lta_draw(cbind(rep(0, 500), 1, 0)) != 2L))
})

test_that("relabelling permutes the rows and the columns of a transition matrix", {
  # Two chains holding the same draws, the second with its three profiles in
  # the order 2, 3, 1 (a cycle, which an inverted permutation would not undo).
  draws <- withr::with_seed(21, {
    initial <- matrix(stats::rgamma(600, 2), 200L)
    means <- matrix(rep(c(-4, 0, 4), each = 200L), 200L) + stats::rnorm(600, 0, 0.1)
    transition <- array(stats::rgamma(1800, 2), c(200L, 3L, 3L))
    list(initial = initial / rowSums(initial), means = means, transition = transition,
         shared = stats::rnorm(200L))
  })
  pack <- function(order) {
    do.call(rbind, lapply(seq_len(200L), function(draw) {
      c(draws$initial[draw, order], draws$means[draw, order],
        as.vector(draws$transition[draw, order, order]), draws$shared[draw])
    }))
  }
  chains <- list(list(draws = pack(1:3), log_likelihood = rep(0, 200L)),
                 list(draws = pack(c(2L, 3L, 1L)), log_likelihood = rep(0, 200L)))
  labels <- data.frame(parameter = rep(c("initial", "mean", "transition", "variance"), c(3, 3, 9, 1)),
                       class = c(1:3, 1:3, rep(1:3, 3), NA), to = c(rep(NA, 6), rep(1:3, each = 3), NA),
                       indicator = c(rep(NA, 3), rep("y", 3), rep(NA, 9), "y"), category = NA_character_)
  shares <- rbind(draws$initial, draws$initial[, c(2L, 3L, 1L)])
  fit <- latents:::.latents_bayes_result(
    chains, list(n_classes = 3L, n_chains = 2L, n_iter = 200L, burn_in = 0L, thin = 1L, pivot = "ml"),
    log_prior = function(raw) rep(0, nrow(raw)), pivot = matrix(c(-4, 0, 4), 3L), columns = 4:6,
    scale = 1, labels = labels,
    conditional = function(draw) matrix(draw[1:3], 2L, 3L, byrow = TRUE),
    model = "lta", vars = "y", priors = "none", call = NULL, class_columns = 1:6,
    transition_columns = 7:15, shares = shares, draw_names = sprintf("p%d", 1:16))
  relabelled <- as.matrix(fit$draws[sprintf("p%d", 1:16)])
  expect_equal(unname(relabelled[1:200, ]), unname(relabelled[201:400, ]), tolerance = 1e-14)
  expect_equal(unname(relabelled[1:200, ]), pack(1:3), tolerance = 1e-14)
  expect_equal(fit$chains$relabelled, c(0, 1))
  expect_equal(fit$chains$smallest_class, rep(min(colMeans(draws$initial)), 2L), tolerance = 1e-14)
})

test_that("the result holds the posterior of every parameter of the model", {
  expect_s3_class(shared, "latents_bayes")
  parameters <- as.data.frame(shared)
  expect_identical(get_results(shared), parameters)
  expect_identical(summary(shared), parameters)
  expect_setequal(unique(parameters$parameter),
                  c("initial", "transition", "response_probability", "mean", "variance"))
  # 2 initial, 4 transitions, 2 items x 2 categories x 2 profiles, 2 x 2 means
  # and variances.
  expect_identical(nrow(parameters), 2L + 4L + 8L + 4L + 4L)
  expect_true(all(parameters$rhat < 1.05))
  expect_true(all(parameters$lower <= parameters$median & parameters$median <= parameters$upper))
  transitions <- subset(parameters, parameter == "transition")
  expect_equal(as.vector(tapply(transitions$mean, transitions$class, sum)), c(1, 1), tolerance = 1e-12)
  expect_equal(sum(subset(parameters, parameter == "initial")$mean), 1, tolerance = 1e-12)
  expect_output(print(shared), "latent transition analysis")
  expect_output(print(shared), "transition")
})

test_that("every draw is a set of probabilities: the rows of the transition matrix sum to one", {
  draws <- as.data.frame(shared, what = "draws")
  expect_identical(nrow(draws), 4L * 800L)
  expect_equal(draws[["initial[1]"]] + draws[["initial[2]"]], rep(1, nrow(draws)), tolerance = 1e-12)
  invisible(lapply(1:2, function(from) {
    expect_equal(draws[[sprintf("transition[%d,1]", from)]] + draws[[sprintf("transition[%d,2]", from)]],
                 rep(1, nrow(draws)), tolerance = 1e-12)
  }))
  expect_equal(draws[["response_probability[1,u1,0]"]] + draws[["response_probability[1,u1,1]"]],
               rep(1, nrow(draws)), tolerance = 1e-12)
  expect_true(all(draws[["variance[2,y1]"]] > 0))
})

test_that("the posteriors have one row per row of the data, with its unit and occasion", {
  posteriors <- as.data.frame(shared, what = "posteriors")
  expect_identical(nrow(posteriors), nrow(panel))
  expect_identical(names(posteriors), c("row", "id", "time", "class", "probability_1", "probability_2"))
  expect_identical(posteriors$id, panel$id)
  expect_identical(posteriors$time, panel$time)
  expect_equal(posteriors$probability_1 + posteriors$probability_2, rep(1, nrow(panel)),
               tolerance = 1e-12)
  chains <- as.data.frame(shared, what = "chains")
  expect_identical(nrow(chains), 4L)
  expect_true(all(chains$smallest_class > 0.2 & chains$smallest_class < 0.5))
})

test_that("the posterior means are close to the maximum likelihood estimates", {
  ml <- suppressMessages(lta(panel, items, id = "id", n_profiles = 2, time = "time",
                             categorical = c("u1", "u2"), seed = 1))
  parameters <- as.data.frame(shared)
  bayes_transition <- matrix(subset(parameters, parameter == "transition")$mean, 2L)
  ml_transition <- get_results(ml, "transitions")
  ml_matrix <- matrix(NA_real_, 2L, 2L)
  ml_matrix[cbind(ml_transition$from, ml_transition$to)] <- ml_transition$probability
  # 250 units and uniform priors: the posterior mean of a probability is
  # within 0.03 of the maximum likelihood estimate.
  expect_lt(max(abs(bayes_transition - ml_matrix)), 0.03)
  bayes_means <- matrix(subset(parameters, parameter == "mean")$mean, 2L)
  expect_lt(max(abs(bayes_means - unname(as.matrix(ml$means)[, c("y1", "y2")]))), 0.05)
})

test_that("a seed reproduces the draws and leaves the caller's random stream alone", {
  run <- function() {
    bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time", categorical = c("u1", "u2"),
              n_chains = 2, n_iter = 500, burn_in = 100, seed = 7, pivot = "map")
  }
  set.seed(99)
  before <- .Random.seed
  first <- run()
  expect_identical(.Random.seed, before)
  expect_identical(as.data.frame(first, what = "draws"), as.data.frame(run(), what = "draws"))
})

test_that("shared variances are one parameter per indicator", {
  fit <- bayes_lta(panel, c("y1", "y2"), id = "id", n_profiles = 2, time = "time",
                   variance_model = "equal", n_chains = 2, n_iter = 500, burn_in = 100, seed = 2)
  variances <- subset(as.data.frame(fit), parameter == "variance")
  expect_identical(nrow(variances), 2L)
  expect_true(all(is.na(variances$class)))
  expect_identical(variances$indicator, c("y1", "y2"))
  expect_true(all(variances$lower > 0))
  expect_true(all(c("variance[y1]", "variance[y2]") %in% names(as.data.frame(fit, what = "draws"))))
})

test_that("missing values and skipped occasions are left out of the likelihood", {
  holes <- panel
  holes$u1[c(3, 40, 300)] <- NA
  holes$y2[c(5, 41, 600)] <- NA
  holes[7, items] <- NA
  expect_error(bayes_lta(holes, items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2"), n_chains = 1, n_iter = 20, seed = 1),
               class = "latents_bad_data")
  fit <- bayes_lta(holes, items, id = "id", n_profiles = 2, time = "time", missing = "fiml",
                   categorical = c("u1", "u2"), n_chains = 2, n_iter = 500, burn_in = 100, seed = 1)
  posteriors <- as.data.frame(fit, what = "posteriors")
  expect_identical(nrow(posteriors), nrow(holes))
  expect_equal(posteriors$probability_1 + posteriors$probability_2, rep(1, nrow(holes)),
               tolerance = 1e-12)
  # A unit whose middle row is dropped keeps its place on the grid.
  dropped <- panel[!(panel$id == 1L & panel$time == 2L), ]
  grid <- bayes_lta(dropped, items, id = "id", n_profiles = 2, time = "time", occasions = "grid",
                    categorical = c("u1", "u2"), n_chains = 2, n_iter = 500, burn_in = 100, seed = 1)
  expect_identical(nrow(as.data.frame(grid, what = "posteriors")), nrow(dropped))
})

test_that("arguments the sampler does not have are refused by name", {
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2"), mover_stayer = TRUE),
               class = "latents_bad_argument", regexp = "mover_stayer")
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2"), n_starts = 3),
               class = "latents_bad_argument", regexp = "n_starts")
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2"), sweeps = 10),
               class = "latents_bad_argument", regexp = "sweeps")
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = c(2, 2, 2), time = "time",
                         categorical = c("u1", "u2")), class = "latents_bad_argument")
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = 1, time = "time",
                         categorical = c("u1", "u2")), class = "latents_bad_transition")
  expect_error(bayes_lta(panel, items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2"), transition_prior = 0),
               class = "latents_bad_argument", regexp = "transition_prior")
  expect_error(bayes_lta(panel, items, n_profiles = 2, time = "time", categorical = c("u1", "u2")),
               class = "latents_bad_argument", regexp = "id")
  expect_error(bayes_lta(panel[panel$time == 1L, ], items, id = "id", n_profiles = 2, time = "time",
                         categorical = c("u1", "u2")), class = "latents_bad_transition")
})

test_that("the sampler's settings are refused by the maximum likelihood estimator", {
  expect_error(lta(panel, items, id = "id", n_profiles = 2, time = "time",
                   categorical = c("u1", "u2"), n_chains = 2),
               class = "latents_bad_argument", regexp = "n_chains")
  expect_error(lta(panel, items, id = "id", n_profiles = 2, time = "time",
                   categorical = c("u1", "u2"), estimator = "mcmc"), class = "latents_bad_argument")
})
