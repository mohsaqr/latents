# lta(random_intercept = TRUE) with transitions per occasion and with
# covariates of the initial and transition logits. The likelihood is checked
# against a sum over every path of states with the intercept integrated on a
# fine grid, written from the model's definition; the comparisons with Mplus
# are in tests/equivalence/test-lta-random-intercept-chain.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

chain_items <- c("u1", "u2", "u3")
chain_truth <- list(
  intercepts = rbind(c(-1.4, -1.0, -1.8), c(1.2, 1.5, 0.9)),
  loadings = c(0.9, 1.2, 0.6))

# Binary panel data: transitions that differ by occasion and with the
# covariates `x` (constant in a person) and `z` (changing over occasions);
# the initial state depends on `x`.
chain_simulate <- function(n, n_occasions, seed) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  x <- stats::rnorm(n, 50, 10)
  z <- matrix(stats::rnorm(n * n_occasions), n, n_occasions)
  first <- 1L + (stats::runif(n) > stats::plogis(0.2 + 0.08 * (x - 50)))
  leave <- function(state, occasion) {
    stats::plogis(c(-1.4, -0.6)[state] + c(0.6, -0.5, 0.3, 0)[occasion] +
                    0.05 * (x - 50) * c(1, -1)[state] + 0.5 * z[, occasion])
  }
  states <- Reduce(function(previous, occasion) {
    ifelse(stats::runif(n) < leave(previous, occasion), 3L - previous, previous)
  }, seq_len(n_occasions)[-1L], accumulate = TRUE, init = first)
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    logit <- chain_truth$intercepts[states[[occasion]], , drop = FALSE] +
      outer(eta, chain_truth$loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)),
                        n, ncol(logit), dimnames = list(NULL, chain_items))
    data.frame(id = seq_len(n), time = occasion, responses, x = x, z = z[, occasion])
  }))
  long[order(long$id, long$time), ]
}

# The log likelihood of a fit by the model's definition, from its named
# coefficients alone: every person's sum over the paths of states, the
# intercept integrated on a grid of 0.01 from -9 to 9. A logit of a design
# column is named after it (`transition.occasion_3.profile_1->profile_2`,
# `initial.x.profile_1`); the columns are an intercept, or one per occasion
# moved into, and the covariates. With a stayer class (`stayer.class`, its
# logit against the movers, and `stayer.initial.profile_1`) a person is a
# mover with that sum over paths or a stayer who keeps one profile. Uses
# nothing of the package.
chain_brute_force <- function(data, coefficients, items = chain_items,
                              initial_covariates = character(),
                              transition_covariates = character()) {
  n_profiles <- 2L
  grid <- seq(-9, 9, by = 0.01)
  weight <- stats::dnorm(grid) * 0.01
  value <- function(name) unname(coefficients[[name]])
  intercepts <- vapply(items, function(item) {
    c(value(sprintf("intercept.profile_1.%s", item)),
      value(sprintf("intercept.profile_2.%s", item)))
  }, numeric(2))
  loadings <- vapply(items, function(item) value(sprintf("loading.%s", item)), numeric(1))
  per_occasion <- any(grepl("^transition\\.occasion_", names(coefficients)))
  sum(vapply(split(data, data$id), function(person) {
    person <- person[order(person$time), ]
    n_occasions <- nrow(person)
    initial_logit <- value("initial.profile_1") +
      sum(vapply(initial_covariates, function(covariate) {
        value(sprintf("initial.%s.profile_1", covariate)) * person[[covariate]][1L]
      }, numeric(1)))
    initial <- c(stats::plogis(initial_logit), 1 - stats::plogis(initial_logit))
    # Row `origin`: the probabilities of the destinations at the occasion.
    transition <- lapply(seq_len(n_occasions)[-1L], function(occasion) {
      t(vapply(seq_len(n_profiles), function(origin) {
        move <- sprintf("profile_%d->profile_%d", origin, 3L - origin)
        logit <- (if (per_occasion) {
          value(sprintf("transition.occasion_%d.%s", occasion, move))
        } else value(sprintf("transition.%s", move))) +
          sum(vapply(transition_covariates, function(covariate) {
            value(sprintf("transition.%s.%s", covariate, move)) *
              person[[covariate]][occasion]
          }, numeric(1)))
        probabilities <- numeric(n_profiles)
        probabilities[3L - origin] <- stats::plogis(logit)
        probabilities[origin] <- 1 - stats::plogis(logit)
        probabilities
      }, numeric(n_profiles)))
    })
    # Per occasion, grid points by profiles: the probability of the responses.
    emission <- lapply(seq_len(n_occasions), function(occasion) {
      vapply(seq_len(n_profiles), function(profile) {
        Reduce(`*`, lapply(seq_along(items), function(item) {
          response <- person[[items[item]]][occasion]
          probability <- stats::plogis(intercepts[profile, item] + loadings[item] * grid)
          if (is.na(response)) 1 else if (response == 1) probability else 1 - probability
        }), 1)
      }, numeric(length(grid)))
    })
    paths <- as.matrix(expand.grid(rep(list(seq_len(n_profiles)), n_occasions)))
    likelihood <- Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
      path <- paths[row, ]
      prior <- initial[path[1L]] * prod(vapply(seq_len(n_occasions)[-1L], function(occasion) {
        transition[[occasion - 1L]][path[occasion - 1L], path[occasion]]
      }, numeric(1)))
      prior * Reduce(`*`, lapply(seq_len(n_occasions), function(occasion) {
        emission[[occasion]][, path[occasion]]
      }))
    }))
    if ("stayer.class" %in% names(coefficients)) {
      share <- stats::plogis(value("stayer.class"))
      first <- stats::plogis(value("stayer.initial.profile_1"))
      kept <- function(profile) {
        Reduce(`*`, lapply(emission, function(block) block[, profile]))
      }
      likelihood <- (1 - share) * likelihood +
        share * (first * kept(1L) + (1 - first) * kept(2L))
    }
    log(sum(weight * likelihood))
  }, numeric(1)))
}

chain_data <- chain_simulate(300L, 4L, seed = 31)
chain_fit <- function(...) {
  lta(chain_data, vars = chain_items, id = "id", time = "time", n_profiles = 2,
      categorical = chain_items, random_intercept = TRUE, n_starts = 2, seed = 4, ...)
}
homogeneous_fit <- chain_fit()

# The design of a fit, rebuilt from what the fit keeps: its patterns with
# their weights, spans and chain designs.
chain_design <- function(fit, data = chain_data) {
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  codes <- vapply(chain_items, function(item) 1 + as.numeric(data[[item]]),
                  numeric(nrow(data)))
  design <- .lta_ri_design(codes, layout, fit$spec)
  # The fit's patterns also tell the persons apart by their covariates: each
  # is the response pattern of its first person.
  first <- match(seq_len(max(fit$pattern_of_group)), fit$pattern_of_group)
  design <- .lta_ri_take(design, design$pattern_of_group[first])
  design$weights <- fit$pattern_weights
  design$chain <- fit$chain
  design
}

# The analytic score beside central differences of the log likelihood on the
# same nodes, away from the maximum.
expect_score_is_derivative <- function(fit, data = chain_data) {
  design <- chain_design(fit, data)
  theta <- coef(fit) + 0.05 * cos(seq_along(coef(fit)))
  at <- .lta_ri_at(theta, design, .quadrature_rule(61L), fit$n_profiles)
  on_grid <- function(point) {
    sum(design$weights * .lta_ri_evaluate(point, design, at$grid, fit$n_profiles,
                                          moments = FALSE)$log_likelihood)
  }
  scale <- pmax(1, abs(theta))
  numeric_score <- vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-5 * scale[index])
    (on_grid(theta + step) - on_grid(theta - step)) / (2e-5 * scale[index])
  }, numeric(1))
  expect_equal(unname(at$score), numeric_score, tolerance = 1e-6)
}

occasion_fit <- chain_fit(transitions = "occasion")

test_that("transitions per occasion: one set of logits per move, by name", {
  names_of <- names(coef(occasion_fit))
  expect_identical(
    grep("^transition", names_of, value = TRUE),
    as.vector(t(outer(sprintf("transition.occasion_%d.", 2:4),
                      c("profile_1->profile_2", "profile_2->profile_1"), paste0))))
  expect_identical(length(coef(occasion_fit)), length(coef(homogeneous_fit)) + 4L)
  expect_identical(occasion_fit$n_parameters, length(coef(occasion_fit)))
  # The homogeneous model keeps its names.
  expect_identical(grep("^transition", names(coef(homogeneous_fit)), value = TRUE),
                   c("transition.profile_1->profile_2", "transition.profile_2->profile_1"))
})

test_that("transitions per occasion: the likelihood is the sum over paths", {
  expect_true(occasion_fit$converged)
  expect_equal(as.numeric(logLik(occasion_fit)),
               chain_brute_force(chain_data, coef(occasion_fit)), tolerance = 1e-8)
  expect_equal(as.numeric(logLik(homogeneous_fit)),
               chain_brute_force(chain_data, coef(homogeneous_fit)), tolerance = 1e-8)
  # Invariant: the model per occasion contains the homogeneous one.
  expect_gte(as.numeric(logLik(occasion_fit)), as.numeric(logLik(homogeneous_fit)) - 1e-6)
  expect_lt(occasion_fit$max_score, 1e-4)
  expect_score_is_derivative(occasion_fit)
})

test_that("transitions per occasion: the table has a block per occasion", {
  table <- get_results(occasion_fit, "transitions")
  expect_identical(names(table)[1:4], c("occasion", "from", "to", "probability"))
  expect_equal(table$occasion, rep(2:4, each = 4L))
  expect_equal(as.vector(tapply(table$probability, list(table$from, table$occasion), sum)),
               rep(1, 6L), tolerance = 1e-12)
  # Every person makes each move once.
  expect_equal(as.vector(tapply(table$expected_count, table$occasion, sum)),
               rep(300, 3L), tolerance = 1e-6)
  expect_true(all(is.finite(table$standard_error)))
  # The table is the logits of its occasion.
  second <- table[table$occasion == 2L, ]
  expect_equal(second$probability[second$from == 1L & second$to == 2L],
               stats::plogis(coef(occasion_fit)[["transition.occasion_2.profile_1->profile_2"]]),
               tolerance = 1e-12)
  expect_false("occasion" %in% names(get_results(homogeneous_fit, "transitions")))
  expect_output(print(occasion_fit), "transitions per occasion")
  expect_s3_class(summary(occasion_fit), "summary_multilpa_ri_lta")
})

test_that("transitions per occasion: simulate() and get_tna() follow the fit", {
  drawn <- simulate(occasion_fit, seed = 3)
  expect_identical(nrow(drawn), nrow(chain_data))
  skip_if_not_installed("tna")
  network <- get_tna(occasion_fit)
  pooled <- occasion_fit$transition_counts / rowSums(occasion_fit$transition_counts)
  expect_equal(unname(network$weights), unname(pooled), tolerance = 1e-12)
})

test_that("options a random intercept still does not take are refused by class", {
  # Transitions per occasion with a second-order chain are taken now (their
  # tests are in test-lta-random-intercept-cross.R); these are not.
  expect_error(chain_fit(transitions = "occasion", measurement = "perfect"),
               class = "latents_bad_argument")
  expect_error(chain_fit(transitions = "occasion", covariance_model = "full"),
               class = "latents_bad_argument")
})

initial_fit <- chain_fit(initial_covariates = "x")

test_that("initial covariates: the likelihood is the sum over paths at each person's value", {
  expect_true(initial_fit$converged)
  expect_identical(grep("^initial", names(coef(initial_fit)), value = TRUE),
                   c("initial.profile_1", "initial.x.profile_1"))
  expect_equal(as.numeric(logLik(initial_fit)),
               chain_brute_force(chain_data, coef(initial_fit), initial_covariates = "x"),
               tolerance = 1e-8)
  # Invariant: the model contains the one without the covariate.
  expect_gte(as.numeric(logLik(initial_fit)), as.numeric(logLik(homogeneous_fit)) - 1e-6)
  expect_lt(initial_fit$max_score, 1e-4)
  expect_score_is_derivative(initial_fit)
  expect_true(all(is.finite(get_results(initial_fit, "coefficients")$standard_error)))
  # The initial probabilities are averaged over the persons; one transition
  # matrix remains.
  expect_equal(sum(get_results(initial_fit, "initial")$probability), 1, tolerance = 1e-12)
  expect_false("occasion" %in% names(get_results(initial_fit, "transitions")))
  expect_output(print(initial_fit), "initial covariates")
  expect_identical(nrow(simulate(initial_fit, seed = 3)), nrow(chain_data))
})

test_that("initial covariates: the fit does not depend on the covariate's unit", {
  rescaled <- transform(chain_data, x = 1000 + 100 * x)
  refit <- lta(rescaled, vars = chain_items, id = "id", time = "time", n_profiles = 2,
               categorical = chain_items, random_intercept = TRUE, n_starts = 2, seed = 4,
               initial_covariates = "x")
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(initial_fit)), tolerance = 1e-7)
  expect_equal(100 * coef(refit)[["initial.x.profile_1"]],
               coef(initial_fit)[["initial.x.profile_1"]], tolerance = 1e-4)
  # The Newton steps and the information are taken on the centred and scaled
  # covariate: the fit is at a maximum and its standard errors follow the unit.
  expect_true(refit$converged)
  expect_lt(refit$max_score, 1e-4)
  expect_equal(100 * sqrt(diag(vcov(refit)))[["initial.x.profile_1"]],
               sqrt(diag(vcov(initial_fit)))[["initial.x.profile_1"]], tolerance = 1e-3)
})

test_that("initial covariates: a constant or incomplete covariate is refused by class", {
  expect_error(
    lta(transform(chain_data, flat = 1), vars = chain_items, id = "id", time = "time",
        n_profiles = 2, categorical = chain_items, random_intercept = TRUE, n_starts = 1,
        initial_covariates = "flat"), class = "latents_bad_covariate")
  incomplete <- chain_data
  incomplete$x[1L] <- NA
  expect_error(
    lta(incomplete, vars = chain_items, id = "id", time = "time", n_profiles = 2,
        categorical = chain_items, random_intercept = TRUE, n_starts = 1,
        initial_covariates = "x"), class = "latents_bad_data")
})

covariate_fit <- chain_fit(transition_covariates = c("x", "z"))

test_that("transition covariates: the likelihood is the sum over paths at each person's values", {
  expect_true(covariate_fit$converged)
  expect_identical(
    grep("^transition", names(coef(covariate_fit)), value = TRUE),
    c("transition.profile_1->profile_2", "transition.profile_2->profile_1",
      "transition.x.profile_1->profile_2", "transition.x.profile_2->profile_1",
      "transition.z.profile_1->profile_2", "transition.z.profile_2->profile_1"))
  expect_equal(as.numeric(logLik(covariate_fit)),
               chain_brute_force(chain_data, coef(covariate_fit),
                                 transition_covariates = c("x", "z")),
               tolerance = 1e-8)
  # Invariant: the model contains the one without the covariates.
  expect_gte(as.numeric(logLik(covariate_fit)), as.numeric(logLik(homogeneous_fit)) - 1e-6)
  expect_lt(covariate_fit$max_score, 1e-4)
  expect_score_is_derivative(covariate_fit)
  expect_true(all(is.finite(get_results(covariate_fit, "coefficients")$standard_error)))
  # A transition matrix per occasion, averaged over the persons.
  transitions <- get_results(covariate_fit, "transitions")
  expect_equal(transitions$occasion, rep(2:4, each = 4L))
  expect_equal(as.vector(tapply(transitions$probability,
                                list(transitions$from, transitions$occasion), sum)),
               rep(1, 6L), tolerance = 1e-12)
  expect_output(print(covariate_fit), "transition covariates")
  expect_identical(nrow(simulate(covariate_fit, seed = 3)), nrow(chain_data))
})

test_that("transition covariates combine with transitions per occasion and initial covariates", {
  full <- chain_fit(transitions = "occasion", initial_covariates = "x",
                    transition_covariates = c("x", "z"))
  expect_equal(as.numeric(logLik(full)),
               chain_brute_force(chain_data, coef(full), initial_covariates = "x",
                                 transition_covariates = c("x", "z")), tolerance = 1e-8)
  expect_gte(as.numeric(logLik(full)), as.numeric(logLik(covariate_fit)) - 1e-6)
  expect_score_is_derivative(full)
})

test_that("transition covariates: the fit does not depend on a covariate's unit", {
  rescaled <- transform(chain_data, x = 1000 + 100 * x)
  refit <- lta(rescaled, vars = chain_items, id = "id", time = "time", n_profiles = 2,
               categorical = chain_items, random_intercept = TRUE, n_starts = 2, seed = 4,
               transition_covariates = c("x", "z"))
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(covariate_fit)),
               tolerance = 1e-7)
  slopes <- c("transition.x.profile_1->profile_2", "transition.x.profile_2->profile_1")
  expect_equal(100 * coef(refit)[slopes], coef(covariate_fit)[slopes], tolerance = 1e-4)
  expect_true(refit$converged)
  expect_lt(refit$max_score, 1e-4)
  expect_equal(100 * sqrt(diag(vcov(refit)))[slopes],
               sqrt(diag(vcov(covariate_fit)))[slopes], tolerance = 1e-3)
})

test_that("transition covariates: an incomplete covariate is refused by class", {
  incomplete <- chain_data
  incomplete$z[3L] <- NA
  expect_error(
    lta(incomplete, vars = chain_items, id = "id", time = "time", n_profiles = 2,
        categorical = chain_items, random_intercept = TRUE, n_starts = 1,
        transition_covariates = "z"), class = "latents_bad_data")
})

# Binary panel data with a class of stayers: three in ten persons keep their
# first profile; the others move with probabilities that differ by occasion.
stayer_simulate <- function(n, n_occasions, seed) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  stayer <- stats::runif(n) < 0.3
  first <- 1L + (stats::runif(n) > ifelse(stayer, 0.7, 0.45))
  leave <- rbind(c(0.35, 0.30), c(0.20, 0.45), c(0.30, 0.25))
  states <- Reduce(function(previous, occasion) {
    moving <- !stayer & stats::runif(n) < leave[occasion - 1L, previous]
    ifelse(moving, 3L - previous, previous)
  }, seq_len(n_occasions)[-1L], accumulate = TRUE, init = first)
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    logit <- chain_truth$intercepts[states[[occasion]], , drop = FALSE] +
      outer(eta, chain_truth$loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)),
                        n, ncol(logit), dimnames = list(NULL, chain_items))
    data.frame(id = seq_len(n), time = occasion, responses, x = eta + stats::rnorm(n))
  }))
  long[order(long$id, long$time), ]
}

stayer_data <- stayer_simulate(400L, 4L, seed = 12)
stayer_fit_with <- function(...) {
  lta(stayer_data, vars = chain_items, id = "id", time = "time", n_profiles = 2,
      categorical = chain_items, random_intercept = TRUE, n_starts = 3, seed = 4, ...)
}
stayer_fit <- stayer_fit_with(mover_stayer = TRUE)

test_that("a stayer class: the likelihood mixes the movers' paths and the stayers' profiles", {
  expect_true(stayer_fit$converged)
  plain <- stayer_fit_with()
  expect_identical(setdiff(names(coef(stayer_fit)), names(coef(plain))),
                   c("stayer.class", "stayer.initial.profile_1"))
  expect_identical(stayer_fit$n_parameters, plain$n_parameters + 2L)
  expect_equal(as.numeric(logLik(stayer_fit)),
               chain_brute_force(stayer_data, coef(stayer_fit)), tolerance = 1e-8)
  # Invariant: the model contains the one without stayers (a share of zero).
  expect_gte(as.numeric(logLik(stayer_fit)), as.numeric(logLik(plain)) - 1e-6)
  expect_score_is_derivative(stayer_fit, stayer_data)
})

test_that("a stayer class combines with transitions per occasion and their covariates", {
  # Eleven chain parameters on 400 persons: a transition probability of this
  # fit is at zero, which the fit says (`latents_boundary`); the likelihood
  # and the scores are checked all the same.
  full <- quietly(stayer_fit_with(mover_stayer = TRUE, transitions = "occasion",
                                  transition_covariates = "x"), "latents_boundary")
  expect_equal(as.numeric(logLik(full)),
               chain_brute_force(stayer_data, coef(full), transition_covariates = "x"),
               tolerance = 1e-8)
  expect_gte(as.numeric(logLik(full)), as.numeric(logLik(stayer_fit)) - 1e-6)
  expect_score_is_derivative(full, stayer_data)
})

test_that("a stayer class: tables, simulate() and get_tna()", {
  classes <- get_results(stayer_fit, "group_classes")
  expect_identical(classes$group_class, c("movers", "stayers"))
  expect_equal(sum(classes$probability), 1, tolerance = 1e-12)
  expect_equal(classes$probability[2L], stats::plogis(coef(stayer_fit)[["stayer.class"]]),
               tolerance = 1e-12)
  expect_equal(sum(classes$count), 400, tolerance = 1e-8)
  initial <- get_results(stayer_fit, "initial")
  expect_identical(initial$group_class, rep(c("movers", "stayers"), each = 2L))
  expect_equal(as.vector(tapply(initial$probability, initial$group_class, sum)), c(1, 1),
               tolerance = 1e-12)
  expect_true(all(stayer_fit$stayer_posteriors >= 0 & stayer_fit$stayer_posteriors <= 1))
  expect_output(print(stayer_fit), "a stayer class")
  expect_s3_class(summary(stayer_fit), "summary_multilpa_ri_lta")
  expect_identical(nrow(simulate(stayer_fit, seed = 3)), nrow(stayer_data))
  skip_if_not_installed("tna")
  expect_error(get_tna(stayer_fit), class = "latents_unsupported_tna")
})

test_that("a stayer class takes initial covariates, with slopes for the stayers too", {
  # The likelihood, the score and the tables of this model are tested in
  # test-lta-random-intercept-cross.R.
  fit <- quietly(stayer_fit_with(mover_stayer = TRUE, initial_covariates = "x",
                                 max_iter = 3),
                 c("latents_boundary", "latents_unconverged"))
  expect_identical(setdiff(names(coef(fit)), names(coef(stayer_fit))),
                   c("initial.x.profile_1", "stayer.initial.x.profile_1"))
})

# Binary panel data from a second-order chain: after the first move, the
# probability of leaving a profile depends on the profile before it too.
second_simulate <- function(n, n_occasions, seed) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  first <- 1L + (stats::runif(n) > 0.55)
  second <- ifelse(stats::runif(n) < c(0.30, 0.25)[first], 3L - first, first)
  # Rows: the profile before; columns: the current profile.
  leave <- rbind(c(0.15, 0.55), c(0.50, 0.20))
  states <- Reduce(function(history, occasion) {
    current <- history[[occasion - 1L]]
    moving <- stats::runif(n) < leave[cbind(history[[occasion - 2L]], current)]
    c(history, list(ifelse(moving, 3L - current, current)))
  }, seq_len(n_occasions)[-(1:2)], init = list(first, second))
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    logit <- chain_truth$intercepts[states[[occasion]], , drop = FALSE] +
      outer(eta, chain_truth$loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)),
                        n, ncol(logit), dimnames = list(NULL, chain_items))
    data.frame(id = seq_len(n), time = occasion, responses)
  }))
  long[order(long$id, long$time), ]
}

# The log likelihood of a second-order fit by the model's definition, from
# its named coefficients: every person's sum over the paths of states (the
# first move by `transition.<origin>-><destination>`, the later ones by
# `transition2.<before>.<origin>-><destination>`), the intercept integrated
# on a grid of 0.01 from -9 to 9. Uses nothing of the package.
second_brute_force <- function(data, coefficients, items = chain_items) {
  grid <- seq(-9, 9, by = 0.01)
  weight <- stats::dnorm(grid) * 0.01
  value <- function(name) unname(coefficients[[name]])
  first_profile <- stats::plogis(value("initial.profile_1"))
  # The probability of the destination from the origin, given the logit of
  # leaving the origin.
  step <- function(leaving, origin, destination) {
    if (origin == destination) 1 - stats::plogis(leaving) else stats::plogis(leaving)
  }
  first_move <- function(origin, destination) {
    step(value(sprintf("transition.profile_%d->profile_%d", origin, 3L - origin)),
         origin, destination)
  }
  later_move <- function(before, origin, destination) {
    step(value(sprintf("transition2.profile_%d.profile_%d->profile_%d", before, origin,
                       3L - origin)), origin, destination)
  }
  sum(vapply(split(data, data$id), function(person) {
    person <- person[order(person$time), ]
    n_occasions <- nrow(person)
    emission <- lapply(seq_len(n_occasions), function(occasion) {
      vapply(1:2, function(profile) {
        Reduce(`*`, lapply(items, function(item) {
          response <- person[[item]][occasion]
          probability <- stats::plogis(
            value(sprintf("intercept.profile_%d.%s", profile, item)) +
              value(sprintf("loading.%s", item)) * grid)
          if (is.na(response)) 1 else if (response == 1) probability else 1 - probability
        }), 1)
      }, numeric(length(grid)))
    })
    paths <- as.matrix(expand.grid(rep(list(1:2), n_occasions)))
    likelihood <- Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
      path <- paths[row, ]
      prior <- c(first_profile, 1 - first_profile)[path[1L]] *
        first_move(path[1L], path[2L]) *
        prod(vapply(seq_len(n_occasions)[-(1:2)], function(occasion) {
          later_move(path[occasion - 2L], path[occasion - 1L], path[occasion])
        }, numeric(1)))
      prior * Reduce(`*`, lapply(seq_len(n_occasions), function(occasion) {
        emission[[occasion]][, path[occasion]]
      }))
    }))
    log(sum(weight * likelihood))
  }, numeric(1)))
}

second_data <- second_simulate(250L, 4L, seed = 8)
second_fit_with <- function(...) {
  lta(second_data, vars = chain_items, id = "id", time = "time", n_profiles = 2,
      categorical = chain_items, random_intercept = TRUE, n_starts = 2, seed = 4, ...)
}
second_fit <- second_fit_with(order = 2)
second_names <- c("transition2.profile_1.profile_1->profile_2",
                  "transition2.profile_1.profile_2->profile_1",
                  "transition2.profile_2.profile_1->profile_2",
                  "transition2.profile_2.profile_2->profile_1")

test_that("second order: the likelihood is the sum over paths with a logit per pair", {
  expect_true(second_fit$converged)
  plain <- second_fit_with()
  expect_identical(setdiff(names(coef(second_fit)), names(coef(plain))), second_names)
  expect_identical(second_fit$n_parameters, plain$n_parameters + 4L)
  expect_equal(as.numeric(logLik(second_fit)),
               second_brute_force(second_data, coef(second_fit)), tolerance = 1e-8)
  expect_lt(second_fit$max_score, 1e-4)
  expect_score_is_derivative(second_fit, second_data)
  # Invariant: with the later moves given the logits of the first, the model
  # is the first-order one, whose maximum it therefore reaches or passes.
  nested <- c(coef(plain), stats::setNames(
    rep(coef(plain)[c("transition.profile_1->profile_2",
                      "transition.profile_2->profile_1")], times = 2L), second_names))
  design <- chain_design(second_fit, second_data)
  at_nested <- .lta_ri_at(nested[names(coef(second_fit))], design,
                          .quadrature_rule(as.integer(plain$n_nodes)), 2L)
  expect_equal(at_nested$log_likelihood, as.numeric(logLik(plain)), tolerance = 1e-9)
  expect_gte(as.numeric(logLik(second_fit)), as.numeric(logLik(plain)) - 1e-6)
})

test_that("second order: tables, simulate() and get_tna()", {
  table <- get_results(second_fit, "second_order_transitions")
  expect_identical(names(table)[1:4], c("previous", "from", "to", "probability"))
  expect_identical(nrow(table), 8L)
  expect_equal(as.vector(tapply(table$probability, list(table$from, table$previous), sum)),
               rep(1, 4L), tolerance = 1e-12)
  # The table holds the probabilities the coefficients give.
  leaving <- table[table$from != table$to, ]
  expect_equal(leaving$probability, unname(stats::plogis(coef(second_fit)[second_names])),
               tolerance = 1e-12)
  expect_true(all(is.finite(leaving$standard_error)))
  # Every person makes one first move and two later ones.
  expect_equal(sum(get_results(second_fit, "transitions")$expected_count), 250,
               tolerance = 1e-6)
  expect_equal(sum(table$expected_count), 500, tolerance = 1e-6)
  expect_true("transition2" %in% get_results(second_fit, "coefficients")$block)
  expect_output(print(second_fit), "second order")
  expect_s3_class(summary(second_fit), "summary_multilpa_ri_lta")
  expect_identical(nrow(simulate(second_fit, seed = 3)), nrow(second_data))
  skip_if_not_installed("tna")
  expect_error(get_tna(second_fit), class = "latents_unsupported_tna")
})

test_that("second order takes covariates of the moves; a stayer class is refused by class", {
  # The likelihood, the score and the tables of the model with covariates
  # are tested in test-lta-random-intercept-cross.R, with those of the model
  # with a stayer class, which is not offered until it has been compared
  # with another program.
  short <- function(...) {
    quietly(lta(second_data, vars = chain_items, id = "id", time = "time", n_profiles = 2,
                categorical = chain_items, random_intercept = TRUE, order = 2,
                n_starts = 1, max_iter = 3, seed = 4, ...),
            c("latents_boundary", "latents_unconverged"))
  }
  expect_error(short(mover_stayer = TRUE), class = "latents_bad_argument")
  second_data$x <- as.numeric(second_data$id %% 7L)
  expect_identical(
    setdiff(names(coef(short(transition_covariates = "x"))), names(coef(second_fit))),
    c("transition.x.profile_1->profile_2", "transition.x.profile_2->profile_1",
      sub("transition2.", "transition2.x.", second_names, fixed = TRUE)))
  # Two occasions hold no second-order move.
  expect_error(lta(second_data[second_data$time <= 2, ], vars = chain_items, id = "id",
                   time = "time", n_profiles = 2, categorical = chain_items,
                   random_intercept = TRUE, order = 2, n_starts = 1),
               class = "latents_bad_transition")
})
