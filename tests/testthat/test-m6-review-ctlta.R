# Regression tests of the review of lta(time_model = "continuous") and of
# lta(random_intercept = TRUE, weights = ): one or more per finding, each
# failing on the code that was reviewed.

# More than a second under CRAN's settings: skipped there to keep the check
# within its time limit; it runs in CI and locally.
skip_on_cran()

rv_exp <- function(log_intensity, n_profiles, times, derivatives = TRUE) {
  .lta_ct_transition_probabilities(log_intensity, n_profiles, times, derivatives)
}

# exp(Q t) of a two-profile chain with rates a (1 to 2) and b (2 to 1), by
# expm1 so that a tiny interval keeps its digits; column by column.
rv_two_state <- function(a, b, t) {
  moved <- -expm1(-(a + b) * t)
  c(1 - a / (a + b) * moved, b / (a + b) * moved,
    a / (a + b) * moved, 1 - b / (a + b) * moved)
}

rv_row_sums <- function(cells, size) rowSums(matrix(cells, size))

# The log intensities of a three-profile chain given as a matrix of rates.
rv_log_rates <- function(rates) log(rates[.lta_ct_moves(nrow(rates))])

# A panel from a continuous-time hidden Markov chain with Gaussian indicators.
rv_simulate <- function(n, n_obs, seed, gap = function(k) round(stats::rexp(k) + 0.2, 3),
                        slope = 0) {
  .latents_local_seed(seed)
  means <- matrix(c(0, 2.5, 1, -1), 2L)
  units <- lapply(seq_len(n), function(unit) {
    time <- cumsum(c(0.5, gap(n_obs - 1L)))
    g <- stats::rbinom(1L, 1L, 0.5)
    state <- Reduce(function(previous, step) {
      moved <- matrix(rv_two_state(0.5 * exp(slope * g), 0.3 * exp(slope * g),
                                   time[step + 1L] - time[step]), 2L)
      sample.int(2L, 1L, prob = moved[previous, ])
    }, seq_len(n_obs - 1L), accumulate = TRUE, init = sample.int(2L, 1L, prob = c(0.6, 0.4)))
    values <- matrix(stats::rnorm(n_obs * 2L, means[state, ]), n_obs,
                     dimnames = list(NULL, c("y1", "y2")))
    data.frame(id = unit, time = time, g = g, state = state, values)
  })
  do.call(rbind, units)
}

rv_fit <- function(data, vars = c("y1", "y2"), n_starts = 2, ...) {
  lta(data, vars, id = "id", time = "time", n_profiles = 2,
      time_model = "continuous", n_starts = n_starts, seed = 1, ...)
}

rv_panel <- rv_simulate(150L, 5L, seed = 11L, slope = 0.5)

# ---- Finding 1: the exponential is a transition matrix for any Q and gap --

test_that("rates twelve orders apart over a gap of 1e12 give a transition matrix", {
  rates <- matrix(1e-8, 3L, 3L)
  rates[1L, 2L] <- rates[2L, 1L] <- 1e4
  result <- rv_exp(rv_log_rates(rates), 3L, c(1e-3, 1, 1e6, 1e12, Inf))
  sums <- vapply(seq_len(5L), function(t) rv_row_sums(result$probabilities[t, ], 3L),
                 numeric(3))
  expect_equal(as.vector(sums), rep(1, 15L), tolerance = 1e-12)
  # The chain is symmetric, so its limit is uniform; and over a short
  # interval the slow move has probability rate times interval.
  expect_equal(result$probabilities[4L, ], rep(1 / 3, 9L), tolerance = 1e-9)
  expect_equal(result$probabilities[5L, ], rep(1 / 3, 9L), tolerance = 1e-12)
  expect_equal(matrix(result$probabilities[1L, ], 3L)[1L, 3L], 1e-11, tolerance = 1e-6)
  expect_true(all(result$probabilities >= 0 & result$probabilities <= 1))
})

test_that("a defective cycle over a gap of 1e15 has its stationary distribution", {
  rates <- matrix(0, 3L, 3L)
  rates[1L, 2L] <- rates[2L, 3L] <- 1
  rates[3L, 1L] <- 4
  result <- rv_exp(rv_log_rates(rates), 3L, c(1e15, Inf))
  stationary <- rep(c(4, 4, 1) / 9, each = 3L)
  expect_equal(result$probabilities[1L, ], stationary, tolerance = 1e-12)
  expect_equal(result$probabilities[2L, ], stationary, tolerance = 1e-12)
  # The derivative of the limit: its rows sum to zero and it is finite.
  drift <- vapply(seq_len(6L), function(u) {
    max(abs(rv_row_sums(result$derivatives[1L, , u], 3L)))
  }, numeric(1))
  expect_lt(max(drift), 1e-10)
  expect_true(all(is.finite(result$derivatives)))
})

test_that("the exponential and its derivative do not depend on the unit of time", {
  # A defective cycle (the eigenvalue -3 twice): the reviewed code took the
  # eigendecomposition at some units and not at others, with derivatives
  # wrong by 0.1 to 0.6 where it did.
  rates <- matrix(0, 3L, 3L)
  rates[1L, 2L] <- rates[2L, 3L] <- 1
  rates[3L, 1L] <- 4
  moves <- .lta_ct_moves(3L)
  free <- which(is.finite(rv_log_rates(rates)))
  at_unit <- function(unit) rv_exp(rv_log_rates(rates * unit), 3L, c(0.5, 5) / unit)
  reference <- at_unit(1)
  step <- 1e-6
  differences <- vapply(free, function(u) {
    shift <- replace(numeric(6L), u, step)
    (rv_exp(rv_log_rates(rates) + shift, 3L, c(0.5, 5), FALSE)$probabilities -
       rv_exp(rv_log_rates(rates) - shift, 3L, c(0.5, 5), FALSE)$probabilities) /
      (2 * step)
  }, matrix(0, 2L, 9L))
  expect_equal(as.vector(reference$derivatives[, , free]), as.vector(differences),
               tolerance = 1e-7)
  lapply(c(1e-12, 1e-6, 1e-3, 1e6, 1e9), function(unit) {
    scaled <- at_unit(unit)
    expect_equal(scaled$probabilities, reference$probabilities, tolerance = 1e-12)
    expect_equal(scaled$derivatives, reference$derivatives, tolerance = 1e-10)
  })
})

test_that("two profiles equal the closed form at every scale of the gap", {
  times <- c(1e-20, 3e-310, 7e-310, 1e-8, 0.3, 40, 1e3, 1e12, 1e15)
  result <- rv_exp(log(c(0.5, 0.3)), 2L, times)
  expected <- t(vapply(times, function(t) rv_two_state(0.5, 0.3, t), numeric(4)))
  # Relative accuracy of every cell; 1e-12 leaves room for the subnormal gaps.
  expect_equal(result$probabilities / expected, matrix(1, length(times), 4L),
               tolerance = 1e-12)
  # d p12 / d log a in closed form.
  slope <- function(t) {
    0.5 * (0.3 / 0.8^2 * -expm1(-0.8 * t) + 0.5 / 0.8 * t * exp(-0.8 * t))
  }
  expect_equal(result$derivatives[, 3L, 1L] / vapply(times, slope, numeric(1)),
               rep(1, length(times)), tolerance = 1e-12)
  # Rates and a gap that are not representable alone, with a product that is.
  extreme <- rv_exp(log(c(0.5, 0.3)) + 700, 2L, 2 * exp(-700))
  expect_equal(extreme$probabilities[1L, ], rv_two_state(0.5, 0.3, 2), tolerance = 1e-12)
})

test_that("the closed form is that of a high-precision evaluation", {
  skip_if_not_installed("Rmpfr")
  precise <- function(t) {
    a <- Rmpfr::mpfr(0.5, 200)
    b <- Rmpfr::mpfr(0.3, 200)
    as.numeric(a / (a + b) * (1 - exp(-(a + b) * Rmpfr::mpfr(t, 200))))
  }
  times <- c(1e-20, 1e-8, 0.3, 40, 1e12)
  result <- rv_exp(log(c(0.5, 0.3)), 2L, times, FALSE)
  expect_equal(result$probabilities[, 3L] / vapply(times, precise, numeric(1)),
               rep(1, 5L), tolerance = 1e-13)
})

test_that("the exponential equals expm's where expm is accurate", {
  skip_if_not_installed("expm")
  .latents_local_seed(8L)
  log_intensity <- stats::rnorm(20L, sd = 2)
  times <- c(0.01, 0.4, 3, 60)
  result <- rv_exp(log_intensity, 5L, times)
  generator <- .lta_ct_generator(log_intensity, 5L)
  reference <- t(vapply(times, function(t) as.vector(expm::expm(generator * t)),
                        numeric(25)))
  expect_equal(result$probabilities, reference, tolerance = 1e-11)
  # The derivative as the upper right block of the exponential of
  # [[Q t, E t], [0, Q t]] (Van Loan 1978), by expm.
  moves <- .lta_ct_moves(5L)
  block <- function(u, t) {
    direction <- matrix(0, 5L, 5L)
    direction[moves[u, 1L], moves[u, 2L]] <- generator[moves[u, 1L], moves[u, 2L]]
    direction[moves[u, 1L], moves[u, 1L]] <- -generator[moves[u, 1L], moves[u, 2L]]
    zero <- matrix(0, 5L, 5L)
    as.vector(expm::expm(rbind(cbind(generator * t, direction * t),
                               cbind(zero, generator * t)))[1:5, 6:10])
  }
  expect_equal(result$derivatives[2L, , 7L], block(7L, 0.4), tolerance = 1e-10)
  expect_equal(result$derivatives[4L, , 13L], block(13L, 60), tolerance = 1e-9)
})

test_that("a result that is not a transition matrix is refused by class", {
  expect_error(.lta_ct_require(FALSE, "a test"), class = "latents_bad_transition")
  expect_error(rv_exp(c(NA, 0), 2L, 1), "log intensity")
})

# ---- Finding 2: a tiny gap; the score is the derivative of the likelihood --

test_that("a gap of 1e-20 has the probability rate times gap, not zero", {
  result <- rv_exp(log(c(0.5, 0.3)), 2L, 1e-20)
  # As ratios: a comparison of numbers this small is otherwise an absolute one.
  expect_equal(result$probabilities[1L, c(3L, 2L)] / c(5e-21, 3e-21), c(1, 1),
               tolerance = 1e-12)
})

test_that("with a tiny gap the score is the derivative of the log likelihood", {
  # Two profiles sixty standard deviations apart, and one unit seen in both
  # 1e-20 apart: its likelihood is that of a move over that gap.
  .latents_local_seed(4L)
  state <- 1L + (stats::runif(90L) < 0.5)
  panel <- data.frame(id = rep(seq_len(30L), each = 3L), time = rep(c(0, 1, 2), 30L),
                      y1 = stats::rnorm(90L, c(0, 60)[state]),
                      y2 = stats::rnorm(90L, c(0, -60)[state]))
  panel <- rbind(panel, data.frame(id = 31L, time = c(0, 1e-20, 1),
                                   y1 = c(0, 60, 60), y2 = c(0, -60, -60)))
  start <- rv_fit(panel, max_iter = 0, n_starts = 1)
  theta <- stats::setNames(numeric(length(coef(start))), names(coef(start)))
  theta[c("mean.profile_2.y1", "mean.profile_2.y2")] <- c(60, -60)
  theta[c("log_intensity.1->2", "log_intensity.2->1")] <- log(c(0.5, 0.3))
  theta <- unname(theta)
  at <- .lta_ct_evaluate(theta, start$design, start$spec)
  # log(0.5 * 5e-21) and the densities at the means: far above the floor.
  expect_gt(at$unit_log_likelihood[31L], -60)
  step <- 1e-5
  numeric_score <- vapply(seq_along(theta), function(u) {
    shift <- replace(numeric(length(theta)), u, step)
    (.lta_ct_evaluate(theta + shift, start$design, start$spec, FALSE)$log_likelihood -
       .lta_ct_evaluate(theta - shift, start$design, start$spec, FALSE)$log_likelihood) /
      (2 * step)
  }, numeric(1))
  expect_equal(at$score, numeric_score, tolerance = 1e-6)
})

test_that("a probability below the floor is floored in the likelihood and its score alike", {
  logged <- .lta_ct_log_probabilities(matrix(c(0, 1e-310, 0.25, 1), 2L))
  expect_equal(logged$log, matrix(c(log(1e-300), log(1e-300), log(0.25), 0), 2L))
  expect_equal(logged$inverse, matrix(c(0, 0, 4, 1), 2L))
})

# ---- Finding 3: patterns of covariate value and gap ------------------------

test_that("fifty thousand distinct pairs of covariate value and gap keep their own pattern", {
  n <- 50000L
  group_index <- rep(seq_len(n), each = 2L)
  times <- as.vector(rbind(0, seq_len(n) / 1000))
  z <- matrix(rep(seq_len(n) / n, each = 2L), 2L * n, 1L, dimnames = list(NULL, "z"))
  layout <- .multilpa_sequence_layout(group_index, times, n, "observed")
  design <- expect_no_warning(
    .lta_ct_design(matrix(0, 2L * n, 1L), NULL, layout, group_index, times, z))
  expect_identical(nrow(design$patterns), n)
  expect_false(anyNA(design$interval_pattern))
  # Each step's pattern holds the step's own gap and covariate value.
  expect_equal(design$patterns$time[design$interval_pattern[, 1L]], seq_len(n) / 1000)
  expect_equal(design$covariates[design$patterns$z[design$interval_pattern[, 1L]], 1L] +
                 design$centres, seq_len(n) / n)
})

test_that("rows are told apart by their values, not by the text of them", {
  expect_identical(.lta_distinct_rows(list(c(1.2, 1, 1.2), c(3, 2.3, 3))), c(1L, 2L, 1L))
  expect_identical(.lta_distinct_rows(list(c(1, 1 + 1e-15), c(0, 0))), c(1L, 2L))
  expect_identical(.lta_distinct_rows(list(c(NA, 1, NA))), c(1L, 2L, 1L))
  expect_identical(.lta_distinct_rows(list(), n = 3L), c(1L, 1L, 1L))
})

# ---- Finding 4: units with no observed indicator ---------------------------

test_that("wholly unobserved units are left out of the fit, its counts and its gaps", {
  panel <- rv_simulate(70L, 2L, seed = 11L, gap = function(k) rep(1, k))
  alone <- rv_fit(panel, missing = "fiml")
  empty <- data.frame(id = rep(1000L + seq_len(200L), each = 2L), time = rep(c(0, 1e9), 200L),
                      g = 0, state = 1L, y1 = NA_real_, y2 = NA_real_)
  single <- data.frame(id = 2000L + seq_len(100L), time = 0, g = 0, state = 1L,
                       y1 = NA_real_, y2 = NA_real_)
  padded <- rv_fit(rbind(panel, empty, single), missing = "fiml")
  expect_equal(as.numeric(logLik(padded)), as.numeric(logLik(alone)), tolerance = 1e-10)
  expect_equal(coef(padded), coef(alone), tolerance = 1e-8)
  expect_identical(nobs(padded), nobs(alone))
  expect_identical(nobs(padded), 70L)
  expect_equal(get_results(padded, "information_criteria"),
               get_results(alone, "information_criteria"), tolerance = 1e-10)
  expect_equal(get_results(padded, "fit")$median_gap, 1)
  # They are not classified, and the others are as they were.
  assigned <- get_results(padded, "assignments")
  expect_true(all(is.na(assigned$profile[assigned$id >= 1000L])))
  expect_equal(assigned$profile[assigned$id < 1000L],
               get_results(alone, "assignments")$profile)
  expect_equal(get_results(padded, "entropy"), get_results(alone, "entropy"),
               tolerance = 1e-8)
  expect_equal(get_results(padded, "initial")$prevalence,
               get_results(alone, "initial")$prevalence, tolerance = 1e-8)
  expect_equal(get_viterbi(padded), get_viterbi(alone), tolerance = 1e-8)
  expect_equal(nrow(get_filtered(padded)), nrow(get_filtered(alone)))
})

# ---- Finding 5: response patterns of the random-intercept model ------------

test_that("response patterns that print alike are not merged", {
  # First visits (1.2, 3) and (1, 2.3) with the same second visit.
  values <- rbind(c(1.2, 3), c(0.5, 0.1), c(1, 2.3), c(0.5, 0.1))
  layout <- .multilpa_sequence_layout(c(1L, 1L, 2L, 2L), c(1, 2, 1, 2), 2L, "observed")
  spec <- .lta_ri_spec(c("a", "b"), c("continuous", "continuous"),
                       c(NA_integer_, NA_integer_), "varying", 1e-6)
  design <- .lta_ri_design(values, layout, spec, c(0.25, 1.75))
  expect_identical(design$n_units, 2L)
  expect_identical(design$pattern_of_group, c(1L, 2L))
  expect_equal(design$weights, c(0.25, 1.75))
  expect_equal(design$square_weights, c(0.25, 1.75)^2)
  expect_equal(design$scored[[1L]], rbind(c(1.2, 3), c(1, 2.3)))
  # Persons with the same responses still share a pattern.
  repeated <- .lta_ri_design(values[c(1, 2, 1, 2), ], layout, spec, c(0.25, 1.75))
  expect_identical(repeated$n_units, 1L)
  expect_equal(repeated$weights, 2)
})

# ---- Findings 6, 8, 10: the weighted random-intercept model ----------------

rv_items <- c("u1", "u2", "u3")

rv_ri_simulate <- function(n, seed) {
  .latents_local_seed(seed)
  intercepts <- rbind(c(-1.4, -1.0, -1.8), c(1.2, 1.5, 0.9))
  loadings <- c(0.9, 1.4, 0.6)
  transition <- rbind(c(0.8, 0.2), c(0.3, 0.7))
  eta <- stats::rnorm(n)
  first <- 1L + (stats::runif(n) > 0.6)
  states <- Reduce(function(previous, occasion) {
    1L + (stats::runif(n) > transition[previous, 1L])
  }, seq_len(2L), accumulate = TRUE, init = first)
  weight <- sample(1:3, n, replace = TRUE)
  do.call(rbind, lapply(seq_len(3L), function(occasion) {
    logit <- intercepts[states[[occasion]], , drop = FALSE] + outer(eta, loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)), n,
                        dimnames = list(NULL, rv_items))
    data.frame(id = seq_len(n), time = occasion, w = weight, responses)
  }))
}

rv_ri_fit <- function(data, ...) {
  lta(data, rv_items, id = "id", time = "time", n_profiles = 2,
      categorical = rv_items, random_intercept = TRUE, seed = 1, ...)
}

rv_ri_data <- rv_ri_simulate(400L, seed = 31L)

test_that("the starts of a random-intercept fit do not depend on the order of the rows", {
  by_person <- rv_ri_data[order(rv_ri_data$id, rv_ri_data$time), ]
  .latents_local_seed(2L)
  shuffled <- rv_ri_data[sample.int(nrow(rv_ri_data)), ]
  plans <- lapply(list(by_person, rv_ri_data, shuffled), function(data) {
    .lta_setup(data, rv_items, "id", 2, "time", categorical = rv_items,
               random_intercept = TRUE, n_starts = 6, seed = 1, weights = "w",
               call = quote(lta()))
  })
  values <- lapply(plans, function(plan) lapply(plan$initial, `[[`, "values"))
  expect_equal(values[[2L]], values[[1L]], tolerance = 1e-12)
  expect_equal(values[[3L]], values[[1L]], tolerance = 1e-12)
})

test_that("a start whose integral did not settle does not beat one that did", {
  plan <- .lta_setup(rv_ri_data, rv_items, "id", 2, "time", categorical = rv_items,
                     random_intercept = TRUE, n_starts = 2, seed = 1, weights = "w",
                     call = quote(lta()))
  starts <- .latents_run_starts(plan$n_starts, plan$run, plan$select_start,
                                initial = plan$initial, cores = 1L, screen = plan$screen,
                                tie = plan$tie)
  honest <- plan$finalise(starts)
  # The second start is given a log likelihood above the first's, as a sum
  # on too coarse a rule can have, and the integration error that goes with it.
  inflated <- starts
  inflated$attempts[[2L]]$expectation$log_likelihood <- starts$scores[1L] + 5
  inflated$attempts[[2L]]$quadrature_error <- 40
  inflated$attempts[[2L]]$converged <- FALSE
  inflated$scores[2L] <- starts$scores[1L] + 5
  inflated$converged[2L] <- FALSE
  inflated$best_start <- 2L
  fit <- plan$finalise(inflated)
  expect_identical(fit$best_start, 1L)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(honest)), tolerance = 1e-10)
  expect_true(fit$converged)
  expect_equal(get_results(fit, "starts")$quadrature_error[2L], 40)
  # With no settled start the best of them is reported, with its warning.
  inflated$attempts[[1L]]$quadrature_error <- 50
  expect_identical(suppressWarnings(plan$finalise(inflated))$best_start, 2L)
})

test_that("a person of weight zero is not part of a weighted random-intercept fit", {
  zero <- rv_ri_data
  zero$w[zero$id == 5L] <- 0
  # The person holds a third category of a binary item and a missing value.
  zero$u1[zero$id == 5L & zero$time == 1L] <- 2
  zero$u2[zero$id == 5L & zero$time == 2L] <- NA
  kept <- rv_ri_fit(zero, weights = "w", n_starts = 2)
  dropped <- rv_ri_fit(zero[zero$id != 5L, ], weights = "w", n_starts = 2)
  expect_equal(as.numeric(logLik(kept)), as.numeric(logLik(dropped)), tolerance = 1e-8)
  expect_equal(coef(kept), coef(dropped), tolerance = 1e-6)
  expect_equal(get_results(kept, "information_criteria"),
               get_results(dropped, "information_criteria"), tolerance = 1e-8)
  expect_equal(get_results(kept, "initial"), get_results(dropped, "initial"),
               tolerance = 1e-6)
  expect_equal(get_results(kept, "entropy"), get_results(dropped, "entropy"),
               tolerance = 1e-6)
  # Without weights the same rows are refused.
  expect_error(rv_ri_fit(zero, n_starts = 1), class = "latents_bad_data")
})

test_that("a zero-weight person does not set the variance bound", {
  zero <- rv_ri_data
  zero$w[zero$id == 5L] <- 0
  .latents_local_seed(3L)
  zero$y <- stats::rnorm(nrow(zero))
  zero$y[zero$id == 5L] <- 1e6
  bound <- function(data) {
    lta(data, c("u1", "u2", "y"), id = "id", time = "time", n_profiles = 2,
        categorical = c("u1", "u2"), random_intercept = TRUE, n_starts = 1, seed = 1,
        weights = "w", max_iter = 0)$spec$min_variance
  }
  expect_equal(suppressWarnings(bound(zero)),
               suppressWarnings(bound(zero[zero$id != 5L, ])), tolerance = 1e-12)
})

test_that("the prevalence of a weighted fit is weighted", {
  fit <- rv_ri_fit(rv_ri_data, weights = "w", n_starts = 2)
  weight <- rv_ri_data$w
  expected <- colSums(fit$subject_posteriors * weight) / sum(weight)
  expect_equal(get_results(fit, "initial")$prevalence, unname(expected), tolerance = 1e-12)
})

test_that("a covariance type a weighted fit does not offer is refused on every path", {
  unfitted <- rv_ri_fit(rv_ri_data, weights = "w", n_starts = 1, max_iter = 0)
  expect_error(get_results(unfitted, "transitions", vcov_type = "opg"),
               class = "latents_unsupported_weights")
  expect_error(get_results(unfitted, "coefficients", vcov_type = "observed"),
               class = "latents_unsupported_weights")
  expect_error(vcov(unfitted, type = "opg"), class = "latents_unsupported_weights")
  # The default and the sandwich are answered, without standard errors.
  expect_true(all(is.na(get_results(unfitted, "transitions")$standard_error)))
  expect_true(all(is.na(
    get_results(unfitted, "transitions", vcov_type = "robust")$standard_error)))
})

# ---- Finding 7: units of a covariate and of time ---------------------------

test_that("the unit of a transition covariate changes nothing but its coefficient", {
  fits <- lapply(c(1, 1000, 1e-4), function(unit) {
    data <- transform(rv_panel, z = (2 * g - 1) * unit + 3 * unit)
    rv_fit(data, transition_covariates = "z")
  })
  reference <- fits[[1L]]
  effects <- get_results(reference, "covariate_effects")
  lapply(2:3, function(index) {
    unit <- c(1, 1000, 1e-4)[index]
    fit <- fits[[index]]
    expect_true(fit$converged)
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(reference)), tolerance = 1e-9)
    scaled <- get_results(fit, "covariate_effects")
    expect_equal(scaled$estimate * unit, effects$estimate, tolerance = 1e-5)
    expect_equal(scaled$standard_error * unit, effects$standard_error, tolerance = 1e-4)
    expect_equal(get_results(fit, "transitions", interval = 0.7)$probability,
                 get_results(reference, "transitions", interval = 0.7)$probability,
                 tolerance = 1e-6)
    expect_equal(get_results(fit, "transitions", covariates = c(z = 4 * unit))$probability,
                 get_results(reference, "transitions", covariates = c(z = 4))$probability,
                 tolerance = 1e-6)
  })
})

test_that("the unit of time changes nothing but the intensities", {
  reference <- rv_fit(rv_panel)
  lapply(c(1e-200, 1e200), function(unit) {
    fit <- rv_fit(transform(rv_panel, time = time * unit))
    expect_true(fit$converged)
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(reference)), tolerance = 1e-9)
    expect_equal(get_results(fit, "intensities")$intensity * unit,
                 get_results(reference, "intensities")$intensity, tolerance = 1e-6)
    expect_equal(get_results(fit, "transitions", interval = 0.7 * unit)$probability,
                 get_results(reference, "transitions", interval = 0.7)$probability,
                 tolerance = 1e-6)
  })
  # Gaps whose reciprocal is not representable: the rates are not, the
  # likelihood is.
  tiny <- rv_fit(transform(rv_panel, time = time * 1e-310))
  expect_equal(as.numeric(logLik(tiny)), as.numeric(logLik(reference)), tolerance = 1e-8)
})

test_that("two times whose difference overflows are refused by class", {
  panel <- data.frame(id = rep(1:40, each = 2L), time = rep(c(-1e308, 1e308), 40L),
                      y1 = stats::rnorm(80L), y2 = stats::rnorm(80L))
  expect_error(rv_fit(panel), class = "latents_bad_time")
})

# ---- Finding 9: min_probability --------------------------------------------

test_that("no probability is below min_probability after the finish, and the bound warns", {
  .latents_local_seed(6L)
  panel <- rv_panel
  panel$u <- ifelse(panel$state == 1L, sample(3L, nrow(panel), TRUE, c(.9, .05, .05)),
                    sample(3L, nrow(panel), TRUE, c(.05, .05, .9)))
  expect_warning(
    fit <- lta(panel, c("y1", "u"), id = "id", time = "time", n_profiles = 2,
               categorical = "u", time_model = "continuous", n_starts = 2, seed = 1,
               min_probability = 0.2),
    class = "latents_boundary")
  responses <- get_results(fit, "responses")
  expect_gte(min(responses$probability), 0.2 - 1e-12)
  expect_equal(sum(responses$probability), 2, tolerance = 1e-12)
  expect_gte(min(fit$initial_probabilities), 0.2 - 1e-12)
  expect_true(fit$boundary)
  expect_true(fit$probability_boundary)
  expect_true(all(is.na(responses$standard_error)))
  expect_error(rv_fit(panel, min_probability = 0.5), class = "latents_bad_argument")
})

test_that("with a bound on the probabilities the score is still the derivative", {
  .latents_local_seed(6L)
  panel <- rv_panel[rv_panel$id <= 40L, ]
  panel$u <- sample(3L, nrow(panel), TRUE)
  start <- lta(panel, c("y1", "u"), id = "id", time = "time", n_profiles = 2,
               categorical = "u", time_model = "continuous", n_starts = 1, seed = 1,
               min_probability = 0.05, max_iter = 0)
  theta <- unname(coef(start)) + 0.1
  at <- .lta_ct_evaluate(theta, start$design, start$spec)
  probabilities <- .lta_ct_unpack(theta, start$spec)
  expect_gt(min(unlist(probabilities$response_probabilities), probabilities$initial), 0.05)
  expect_equal(.lta_ct_unpack(.lta_ct_pack(probabilities, start$spec), start$spec),
               probabilities, tolerance = 1e-12)
  step <- 1e-5
  numeric_score <- vapply(seq_along(theta), function(u) {
    shift <- replace(numeric(length(theta)), u, step)
    (.lta_ct_evaluate(theta + shift, start$design, start$spec, FALSE)$log_likelihood -
       .lta_ct_evaluate(theta - shift, start$design, start$spec, FALSE)$log_likelihood) /
      (2 * step)
  }, numeric(1))
  expect_equal(at$score, numeric_score, tolerance = 1e-6)
})

# ---- Finding 11: covariates where no gap starts ----------------------------

test_that("a covariate missing at a unit's last observation is not needed", {
  panel <- transform(rv_panel, z = g)
  complete <- rv_fit(panel, transition_covariates = "z")
  last <- !duplicated(panel$id, fromLast = TRUE)
  panel$z[last] <- NA
  fit <- rv_fit(panel, transition_covariates = "z")
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(complete)), tolerance = 1e-10)
  expect_equal(coef(fit), coef(complete), tolerance = 1e-8)
  # Where a gap starts it is.
  panel$z[2L] <- NA
  expect_error(rv_fit(panel, transition_covariates = "z"), class = "latents_bad_data")
})

# ---- Finding 12: acceleration, the search's status, bounds in the score ----

test_that("the acceleration that is not implemented is refused, the others run", {
  panel <- rv_panel[rv_panel$id <= 60L, ]
  default <- rv_fit(panel)
  plain <- rv_fit(panel, acceleration = "none")
  expect_identical(coef(plain), coef(default))
  expect_error(rv_fit(panel, acceleration = "squarem"), class = "latents_bad_argument")
})

test_that("a coordinate on a bound enters the convergence check through the projected score", {
  score <- c(2, -3, 4, -5, 0.5)
  at_lower <- c(TRUE, TRUE, FALSE, FALSE, FALSE)
  at_upper <- c(FALSE, FALSE, TRUE, TRUE, FALSE)
  # On a lower bound a positive derivative asks for a move that is allowed;
  # a negative one is held by the bound. On an upper bound the reverse.
  expect_identical(.lta_ct_projected_score(score, at_lower, at_upper),
                   c(2, 0, 0, -5, 0.5))
  # A move the data never show: its intensity is on the lower bound with the
  # likelihood still falling towards it, and the fit has converged.
  .latents_local_seed(9L)
  absorbed <- do.call(rbind, lapply(seq_len(120L), function(unit) {
    time <- cumsum(c(0, round(stats::rexp(3L) + 0.2, 3)))
    moved <- cumsum(stats::runif(4L) < 0.35) > 0
    data.frame(id = unit, time = time, y1 = stats::rnorm(4L, ifelse(moved, 6, 0), 0.5),
               y2 = stats::rnorm(4L, ifelse(moved, -6, 0), 0.5))
  }))
  expect_warning(fit <- rv_fit(absorbed), class = "latents_boundary")
  expect_true(fit$intensity_boundary)
  expect_true(fit$converged)
  expect_lte(fit$max_score, 1e-3)
})

test_that("a search that stopped on an error has converged only with a zero score", {
  expect_true(.lta_ct_converged(0L, 1e-4))
  expect_false(.lta_ct_converged(0L, 1e-2))
  # Statuses 51 and 52 of L-BFGS-B, and its iteration limit.
  expect_false(.lta_ct_converged(52L, 1e-4))
  expect_false(.lta_ct_converged(51L, 1e-4))
  expect_false(.lta_ct_converged(1L, 1e-4))
  expect_true(.lta_ct_converged(52L, 1e-9))
  expect_false(.lta_ct_converged(NA_integer_, NA_real_))
  fit <- rv_fit(rv_panel)
  expect_true(fit$converged)
  expect_true(fit$search_status == 0L || fit$max_score <= 1e-6)
})
