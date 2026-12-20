# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# simulate() of the fits with membership covariates (multilpa_covariates) and
# of the transition fits (multilpa_transitions, and multilpa_lta, the engine
# of occasion-specific transitions and transition covariates). The draws are
# made inside the function from `seed`, so the evidence is statistical, as in
# test-simulate.R and test-simulate-power.R:
#
#   closed form   the moments the fitted parameters imply, written in base R
#                 from coef(): the class shares given the covariate, the
#                 indicator means and cross moments; the Markov chain's state
#                 margins pi P^(t - 1), the item margins and the joint
#                 probability of an item at two successive occasions
#   nnet          nnet::multinom() of the drawn classes on the covariate
#                 returns the membership coefficients the draw was made from
#   tna           tna::tna() of the drawn state sequences returns the
#                 transition matrix and the initial probabilities
#   stats         stats::glm() of a move on the occasion and the covariate
#                 returns the transition coefficients
#
# Each data set has 40000 units drawn on the fitted design (`n =` resamples
# its units with their covariates), three seeds. A Monte Carlo summary is
# compared at four of its standard errors, computed from the fitted
# parameters; an estimate of a package refitted to the draw at four of that
# package's standard errors. Both rules were fixed before the first run.

sim_seeds <- c(21L, 22L, 23L)
sim_units <- 40000L
sim_closed <- "independent: moments implied by the fitted parameters, base R (Monte Carlo summary)"

seeded <- function(seed, draw) withr::with_seed(seed, draw())
by_seed <- function(compute) do.call(rbind, lapply(sim_seeds, compute))
# One declared comparison per summary, the seeds its rows; the tolerance is
# the largest of the seeds' own (they differ only through the drawn design).
expect_summary <- function(rows, summary, covers, quantity, reference = sim_closed, note = NULL) {
  ours <- rows[rows$summary == summary, ]
  expect_reference(data.frame(seed = ours$seed, value = ours$drawn),
                   data.frame(seed = ours$seed, value = ours$expected), reference = reference,
                   covers = covers, quantity = quantity, tolerance = max(ours$tolerance),
                   key = "seed", note = note)
}

# ---- membership covariates ----------------------------------------------------

covariate_data <- seeded(31L, \() {
  n <- 400L
  x <- stats::rnorm(n)
  profile <- 2L - stats::rbinom(n, 1L, stats::plogis(-0.3 + x))
  data.frame(x = x, y1 = stats::rnorm(n, c(2, 0)[profile]),
             y2 = stats::rnorm(n, c(1.5, 0)[profile], c(1, 0.8)[profile]),
             y3 = stats::rnorm(n, c(1, 0)[profile]))
})
covariate_fits <- list(
  simulated = list(covariate = "x", vars = c("y1", "y2", "y3"),
                   fit = lpa(covariate_data, c("y1", "y2", "y3"), n_profiles = 2,
                             profile_covariates = "x", n_starts = 4, seed = 1)),
  course_engagement = list(covariate = "previous_grade",
                           vars = c("browse", "lectures", "forum_read"),
                           fit = lpa(latents::course_engagement,
                                     c("browse", "lectures", "forum_read"), n_profiles = 2,
                                     profile_covariates = "previous_grade", n_starts = 4,
                                     seed = 1)))

# The fitted parameters of a two-profile fit with one membership covariate.
covariate_parameters <- function(case) {
  theta <- coef(case$fit)
  at <- \(name, ...) theta[[sprintf(name, ...)]]
  list(intercept = at("profile.coefficient.profile_1.(Intercept)"),
       slope = at("profile.coefficient.profile_1.%s", case$covariate),
       means = vapply(case$vars, \(v) c(at("measurement.mean.profile_1.%s", v),
                                        at("measurement.mean.profile_2.%s", v)), numeric(2)),
       variances = vapply(case$vars, \(v) c(at("measurement.variance.profile_1.%s", v),
                                            at("measurement.variance.profile_2.%s", v)),
                          numeric(2)))
}

covariate_draws <- lapply(covariate_fits, \(case) {
  lapply(stats::setNames(sim_seeds, sim_seeds), \(seed) {
    simulate(case$fit, n = sim_units, seed = seed)
  })
})

test_that("draws of a fit with a membership covariate have the moments its parameters imply", {
  covers <- "simulate.multilpa_covariates()"
  invisible(lapply(names(covariate_fits), \(name) {
    case <- covariate_fits[[name]]
    p <- covariate_parameters(case)
    rows <- by_seed(\(seed) {
      drawn <- covariate_draws[[name]][[as.character(seed)]]
      expect_identical(nrow(drawn), sim_units)
      x <- drawn[[case$covariate]]
      share <- stats::plogis(p$intercept + p$slope * x)
      n <- length(x)
      of_indicators <- do.call(rbind, lapply(case$vars, \(v) {
        mean_1 <- p$means[1L, v]
        mean_2 <- p$means[2L, v]
        expected <- share * mean_1 + (1 - share) * mean_2
        variance <- share * p$variances[1L, v] + (1 - share) * p$variances[2L, v] +
          share * (1 - share) * (mean_1 - mean_2)^2
        data.frame(summary = c(paste("mean", v), paste("cross", v)),
                   drawn = c(mean(drawn[[v]]), mean(x * drawn[[v]])),
                   expected = c(mean(expected), mean(x * expected)),
                   tolerance = 4 * c(sqrt(sum(variance)), sqrt(sum(x^2 * variance))) / n)
      }))
      cbind(seed = seed, rbind(
        data.frame(summary = c("share", "share cross"),
                   drawn = c(mean(drawn$true_class == 1L), mean(x * (drawn$true_class == 1L))),
                   expected = c(mean(share), mean(x * share)),
                   tolerance = 4 * c(sqrt(sum(share * (1 - share))),
                                     sqrt(sum(x^2 * share * (1 - share)))) / n),
        of_indicators))
    })
    expect_summary(rows, "share", covers,
                   sprintf("share of profile 1 in %d draws, %s", sim_units, name))
    expect_summary(rows, "share cross", covers,
                   sprintf("mean of the covariate times the indicator of profile 1, %s", name))
    invisible(lapply(case$vars, \(v) {
      expect_summary(rows, paste("mean", v), covers, sprintf("mean of %s, %s", v, name))
      expect_summary(rows, paste("cross", v), covers,
                     sprintf("mean of the covariate times %s, %s", v, name))
    }))
  }))
})

test_that("nnet::multinom() of the drawn classes returns the membership coefficients", {
  skip_without_reference("nnet")
  covers <- "simulate.multilpa_covariates()"
  invisible(lapply(names(covariate_fits), \(name) {
    case <- covariate_fits[[name]]
    p <- covariate_parameters(case)
    rows <- by_seed(\(seed) {
      drawn <- covariate_draws[[name]][[as.character(seed)]]
      frame <- data.frame(class = factor(drawn$true_class, levels = 2:1),
                          x = drawn[[case$covariate]])
      refit <- nnet::multinom(class ~ x, frame, trace = FALSE)
      data.frame(seed = seed, summary = c("intercept", "slope"),
                 drawn = unname(c(p$intercept, p$slope)), expected = unname(stats::coef(refit)),
                 tolerance = 4 * unname(summary(refit)$standard.errors))
    })
    note <- "the fit's coefficient against nnet's estimate from the drawn classes; four of nnet's standard errors"
    expect_summary(rows, "intercept", covers,
                   sprintf("membership intercept behind %d draws, %s", sim_units, name),
                   reference = "nnet", note = note)
    expect_summary(rows, "slope", covers,
                   sprintf("membership slope behind %d draws, %s", sim_units, name),
                   reference = "nnet", note = note)
  }))
})

# ---- transition models --------------------------------------------------------

chain_data <- seeded(32L, \() {
  n <- 300L
  occasions <- 3L
  z <- matrix(stats::rnorm(n * occasions), n)
  states <- do.call(cbind, Reduce(function(previous, t) {
    move <- stats::runif(n) < stats::plogis(c(-1.4, -0.8)[previous] + 0.7 * z[, t])
    ifelse(move, 3L - previous, previous)
  }, seq_len(occasions)[-1L], init = 1L + (stats::runif(n) < 0.4), accumulate = TRUE))
  state <- as.vector(states)
  frame <- data.frame(id = rep(seq_len(n), occasions), time = rep(seq_len(occasions), each = n),
                      z = as.vector(z))
  items <- vapply(1:4, \(item) stats::rbinom(length(state), 1L, c(0.2, 0.8)[state]),
                  integer(length(state)))
  colnames(items) <- paste0("u", 1:4)
  cbind(frame, items)
})
chain_items <- paste0("u", 1:4)
chain_fit <- lta(chain_data, chain_items, id = "id", time = "time", n_profiles = 2,
                 categorical = chain_items, n_starts = 4, seed = 1)
general_fit <- lta(chain_data, chain_items, id = "id", time = "time", n_profiles = 2,
                   categorical = chain_items, transitions = "occasion",
                   transition_covariates = "z", n_starts = 4, seed = 1)

# The states of a draw, persons by occasions, and its items the same way.
wide <- function(drawn, column) {
  ordered <- drawn[order(drawn$id, drawn$time), ]
  matrix(ordered[[column]], ncol = length(unique(ordered$time)), byrow = TRUE)
}

# The homogeneous chain's parameters from coef(): the initial probabilities,
# the transition matrix (rows the origin) and P(item = 1 | state).
chain_parameters <- function(fit, items) {
  theta <- coef(fit)
  states <- 1:2
  initial <- vapply(states, \(k) {
    theta[[sprintf("profile.initial_probability.profile_%d.group_class_1", k)]]
  }, numeric(1))
  cells <- outer(states, states, Vectorize(\(a, b) {
    theta[[sprintf("profile.transition_probability.profile_%d.group_class_1:profile_%d", a, b)]]
  }))
  # coef() names a cell by its two profiles; the rows of a transition matrix
  # sum to one, which tells the origin from the destination.
  by_row <- max(abs(rowSums(cells) - 1)) < 1e-8
  stopifnot("the cells form a transition matrix one way" =
              by_row || max(abs(colSums(cells) - 1)) < 1e-8)
  list(initial = initial, transition = if (by_row) cells else t(cells),
       response = vapply(items, \(item) vapply(states, \(k) {
         theta[[sprintf("measurement.response.profile_%d.%s:1", k, item)]]
       }, numeric(1)), numeric(2)))
}

chain_draws <- lapply(stats::setNames(sim_seeds, sim_seeds), \(seed) {
  simulate(chain_fit, n = sim_units, seed = seed)
})

test_that("draws of a transition fit have the margins and joint moments of its chain", {
  covers <- "simulate.multilpa_transitions()"
  p <- chain_parameters(chain_fit, chain_items)
  margins <- Reduce(\(previous, t) as.vector(previous %*% p$transition), 2:3,
                    init = p$initial, accumulate = TRUE)
  rows <- by_seed(\(seed) {
    drawn <- chain_draws[[as.character(seed)]]
    states <- wide(drawn, "true_class")
    n <- nrow(states)
    expect_identical(n, sim_units)
    of_states <- data.frame(
      summary = sprintf("state 1 at occasion %d", 1:3),
      drawn = colMeans(states == 1L),
      expected = vapply(margins, `[[`, numeric(1), 1L))
    of_items <- do.call(rbind, lapply(chain_items, \(item) {
      values <- wide(drawn, item)
      one <- p$response[, item]
      joint <- vapply(1:2, \(t) sum(outer(margins[[t]] * one, one) * p$transition), numeric(1))
      data.frame(summary = c(sprintf("%s at occasion %d", item, 1:3),
                             sprintf("%s at occasions %d and %d", item, 1:2, 2:3)),
                 drawn = c(colMeans(values == 1L),
                           colMeans(values[, 1:2] == 1L & values[, 2:3] == 1L)),
                 expected = c(vapply(margins, \(m) sum(m * one), numeric(1)), joint))
    }))
    both <- rbind(of_states, of_items)
    cbind(seed = seed, both, tolerance = 4 * sqrt(both$expected * (1 - both$expected) / n))
  })
  invisible(lapply(unique(rows$summary), \(summary) {
    expect_summary(rows, summary, covers,
                   sprintf("proportion in %d drawn persons: %s", sim_units, summary))
  }))
})

test_that("tna::tna() of the drawn state sequences returns the fitted chain", {
  skip_without_reference("tna")
  covers <- "simulate.multilpa_transitions()"
  p <- chain_parameters(chain_fit, chain_items)
  margins <- Reduce(\(previous, t) as.vector(previous %*% p$transition), 2:3,
                    init = p$initial, accumulate = TRUE)
  # The expected number of moves out of each state over the two steps.
  origins <- sim_units * (margins[[1L]] + margins[[2L]])
  labels <- c("profile_1", "profile_2")
  rows <- by_seed(\(seed) {
    states <- wide(chain_draws[[as.character(seed)]], "true_class")
    sequences <- as.data.frame(matrix(labels[states], nrow(states)))
    network <- tna::tna(sequences)
    cells <- expand.grid(from = 1:2, to = 1:2)
    data.frame(seed = seed,
               summary = c(sprintf("transition %d to %d", cells$from, cells$to), "initial 1"),
               drawn = c(p$transition[cbind(cells$from, cells$to)], p$initial[[1L]]),
               expected = c(network$weights[labels, labels][cbind(cells$from, cells$to)],
                            network$inits[["profile_1"]]),
               tolerance = 4 * c(sqrt(p$transition[cbind(cells$from, cells$to)] *
                                        (1 - p$transition[cbind(cells$from, cells$to)]) /
                                        origins[cells$from]),
                                 sqrt(p$initial[[1L]] * (1 - p$initial[[1L]]) / sim_units)))
  })
  note <- "the fit's probability against tna's relative frequency in the drawn sequences; four binomial standard errors"
  invisible(lapply(unique(rows$summary), \(summary) {
    expect_summary(rows, summary, covers, sprintf("%s behind %d drawn sequences", summary, sim_units),
                   reference = "tna", note = note)
  }))
})

general_draws <- lapply(stats::setNames(sim_seeds, sim_seeds), \(seed) {
  simulate(general_fit, n = sim_units, seed = seed)
})

test_that("stats::glm() of the drawn moves returns the transition coefficients", {
  covers <- "simulate.multilpa_lta()"
  theta <- coef(general_fit)
  moves <- list(c(1L, 2L), c(2L, 1L))
  rows <- by_seed(\(seed) {
    drawn <- general_draws[[as.character(seed)]]
    states <- wide(drawn, "true_class")
    z <- wide(drawn, "z")
    expect_identical(nrow(states), sim_units)
    # A move into occasion t is driven by the covariate of occasion t.
    steps <- data.frame(from = as.vector(states[, 1:2]), to = as.vector(states[, 2:3]),
                        occasion = factor(rep(2:3, each = nrow(states))),
                        z = as.vector(z[, 2:3]))
    do.call(rbind, lapply(moves, \(move) {
      of_origin <- steps[steps$from == move[[1L]], ]
      refit <- stats::glm(I(to == move[[2L]]) ~ 0 + occasion + z, stats::binomial(), of_origin)
      name <- sprintf("transition.group_class_1.profile_%d->profile_%d.%s", move[[1L]],
                      move[[2L]], c("occasion_2", "occasion_3", "z"))
      data.frame(seed = seed, summary = name, drawn = unname(theta[name]),
                 expected = unname(stats::coef(refit)),
                 tolerance = 4 * unname(sqrt(diag(stats::vcov(refit)))))
    }))
  })
  note <- "the fit's coefficient against glm's estimate from the drawn states; four of glm's standard errors"
  invisible(lapply(unique(rows$summary), \(summary) {
    expect_summary(rows, summary, covers, sprintf("%s behind %d drawn persons", summary, sim_units),
                   reference = "stats", note = note)
  }))
})

test_that("draws of an occasion-specific transition fit start from its initial and item probabilities", {
  covers <- "simulate.multilpa_lta()"
  theta <- coef(general_fit)
  initial <- stats::plogis(theta[["initial.group_class_1.profile_1.(Intercept)"]])
  # `category_1` is the item's first level, 0, against its last: P(item = 1)
  # is the complement.
  one <- vapply(chain_items, \(item) vapply(1:2, \(k) {
    1 - stats::plogis(theta[[sprintf("logit.all.profile_%d.%s.category_1", k, item)]])
  }, numeric(1)), numeric(2))
  rows <- by_seed(\(seed) {
    drawn <- general_draws[[as.character(seed)]]
    states <- wide(drawn, "true_class")
    n <- nrow(states)
    expected <- c(initial, vapply(chain_items, \(item) {
      initial * one[1L, item] + (1 - initial) * one[2L, item]
    }, numeric(1)))
    # Within a state every item is a Bernoulli draw at every occasion.
    within <- as.vector(vapply(chain_items, \(item) {
      values <- wide(drawn, item)
      c(mean(values[states == 1L] == 1L), mean(values[states == 2L] == 1L))
    }, numeric(2)))
    occupancy <- as.vector(vapply(chain_items, \(item) c(sum(states == 1L), sum(states == 2L)),
                                  numeric(2)))
    data.frame(seed = seed,
               summary = c("state 1 at occasion 1", sprintf("%s at occasion 1", chain_items),
                           sprintf("%s in state %d", rep(chain_items, each = 2L), 1:2)),
               drawn = c(mean(states[, 1L] == 1L),
                         vapply(chain_items, \(item) mean(wide(drawn, item)[, 1L] == 1L), numeric(1)),
                         within),
               expected = c(expected, as.vector(one)),
               tolerance = 4 * c(sqrt(expected * (1 - expected) / n),
                                 sqrt(as.vector(one) * (1 - as.vector(one)) / occupancy)))
  })
  invisible(lapply(unique(rows$summary), \(summary) {
    expect_summary(rows, summary, covers,
                   sprintf("proportion in %d drawn persons: %s", sim_units, summary))
  }))
})
