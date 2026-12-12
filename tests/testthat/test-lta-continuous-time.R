# Continuous-time latent transition analysis: lta(time_model = "continuous").
# The matrix exponential is checked against closed forms, the likelihood
# against a sum over every path of profiles, the score against differences
# of the likelihood; the comparisons with msm, Latent GOLD and depmixS4 are
# in tests/equivalence/test-lta-continuous-time.R.

# More than a second under CRAN's settings: skipped there to keep the check
# within its time limit; it runs in CI and locally.
skip_on_cran()

# Transition probabilities of a two-profile chain in closed form: with rates
# a (1 to 2) and b (2 to 1), p12(t) = a / (a + b) * (1 - exp(-(a + b) t)).
ct_two_state <- function(a, b, t) {
  moved <- 1 - exp(-(a + b) * t)
  matrix(c(1 - a / (a + b) * moved, b / (a + b) * moved,
           a / (a + b) * moved, 1 - b / (a + b) * moved), 2L)
}

# A panel from a continuous-time hidden Markov chain: `n` units, `n_obs`
# occasions at gaps drawn by `gap`, Gaussian indicators with unit variance
# at `means` (profiles by indicators). The chain is drawn exactly, from
# exp(Q d) by the Pade approximant.
ct_simulate <- function(n, n_obs, rates, initial, means, seed,
                        gap = function(k) round(stats::rexp(k) + 0.2, 3),
                        slope = 0) {
  .latents_local_seed(seed)
  n_profiles <- nrow(rates)
  units <- lapply(seq_len(n), function(unit) {
    time <- cumsum(c(0.5, gap(n_obs - 1L)))
    g <- stats::rbinom(1L, 1L, 0.5)
    generator <- rates * exp(slope * g)
    diag(generator) <- 0
    diag(generator) <- -rowSums(generator)
    state <- Reduce(function(previous, step) {
      moved <- .lta_ct_pade(generator * (time[step + 1L] - time[step]))
      sample.int(n_profiles, 1L, prob = pmax(moved[previous, ], 0))
    }, seq_len(n_obs - 1L), accumulate = TRUE,
    init = sample.int(n_profiles, 1L, prob = initial))
    values <- matrix(stats::rnorm(n_obs * ncol(means), means[state, ]), n_obs,
                     dimnames = list(NULL, paste0("y", seq_len(ncol(means)))))
    data.frame(id = unit, time = time, g = g, state = state, values)
  })
  do.call(rbind, units)
}

ct_rates <- matrix(c(0, 0.5, 0.3, 0), 2L, byrow = TRUE)
ct_data <- ct_simulate(150L, 5L, ct_rates, c(0.6, 0.4),
                       means = matrix(c(0, 2.5, 1, -1), 2L), seed = 11L)
ct_fit <- lta(ct_data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
              time_model = "continuous", n_starts = 2, seed = 1)

test_that("the matrix exponential equals the two-profile closed form", {
  times <- c(0.01, 0.7, 3, 25)
  both <- lapply(c("eigen", "pade"), function(method) {
    .lta_ct_transition_probabilities(log(c(0.5, 0.3)), 2L, times, method = method)
  })
  expected <- t(vapply(times, function(t) as.vector(ct_two_state(0.5, 0.3, t)),
                       numeric(4)))
  expect_equal(both[[1L]]$probabilities, expected, tolerance = 1e-13)
  expect_equal(both[[2L]]$probabilities, expected, tolerance = 1e-13)
  # d p12 / d log a = a d p12 / d a, in closed form.
  slope <- function(t) {
    total <- 0.8
    0.5 * (0.3 / total^2 * (1 - exp(-total * t)) + 0.5 / total * t * exp(-total * t))
  }
  expect_equal(both[[1L]]$derivatives[, 3L, 1L], vapply(times, slope, numeric(1)),
               tolerance = 1e-12)
  expect_equal(both[[2L]]$derivatives, both[[1L]]$derivatives, tolerance = 1e-10)
})

test_that("an intensity matrix that is not diagonalisable takes the Pade route", {
  # A chain that only moves 1 -> 2 -> 3 at one rate has the eigenvalue -1
  # twice with one eigenvector: P11 = exp(-t), P12 = t exp(-t).
  log_intensity <- c(0, -700, -700, 0, -700, -700)
  result <- .lta_ct_transition_probabilities(log_intensity, 3L, c(0.5, 2))
  expect_identical(result$method, "pade")
  cells <- matrix(result$probabilities[2L, ], 3L)
  expect_equal(cells[1L, ], c(exp(-2), 2 * exp(-2), 1 - 3 * exp(-2)), tolerance = 1e-12)
  expect_error(.lta_ct_transition_probabilities(log_intensity, 3L, 1, method = "eigen"),
               class = "latents_bad_transition")
})

test_that("eigen and Pade agree, rows sum to one and derivatives match differences", {
  .latents_local_seed(3L)
  log_intensity <- stats::rnorm(12L)
  times <- c(0.05, 1, 6)
  eigen_route <- .lta_ct_transition_probabilities(log_intensity, 4L, times,
                                                  method = "eigen")
  pade_route <- .lta_ct_transition_probabilities(log_intensity, 4L, times,
                                                 method = "pade")
  expect_equal(eigen_route$probabilities, pade_route$probabilities, tolerance = 1e-12)
  expect_equal(eigen_route$derivatives, pade_route$derivatives, tolerance = 1e-9)
  row_sums <- vapply(seq_along(times), function(t) {
    rowSums(matrix(eigen_route$probabilities[t, ], 4L))
  }, numeric(4))
  expect_equal(as.vector(row_sums), rep(1, 12L), tolerance = 1e-12)
  step <- 1e-6
  numeric_slope <- vapply(seq_along(log_intensity), function(u) {
    shift <- replace(numeric(12L), u, step)
    (.lta_ct_transition_probabilities(log_intensity + shift, 4L, times,
                                      derivatives = FALSE)$probabilities -
       .lta_ct_transition_probabilities(log_intensity - shift, 4L, times,
                                        derivatives = FALSE)$probabilities) / (2 * step)
  }, matrix(0, 3L, 16L))
  expect_equal(as.vector(eigen_route$derivatives), as.vector(numeric_slope),
               tolerance = 1e-7)
})

test_that("the log likelihood is the sum over every path of profiles", {
  small <- ct_data[ct_data$id <= 4L, ]
  small <- small[!(small$id == 2L & small$time > 3), ]
  # The likelihood of the starting values: nothing is estimated.
  fit <- lta(small, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
             time_model = "continuous", n_starts = 1, max_iter = 0, seed = 1)
  rate <- fit$intensities
  density <- function(row, profile) {
    prod(stats::dnorm(c(row$y1, row$y2), fit$means[profile, ],
                      sqrt(fit$variances[profile, ])))
  }
  by_unit <- vapply(split(small, small$id), function(unit) {
    paths <- as.matrix(expand.grid(rep(list(1:2), nrow(unit))))
    sum(apply(paths, 1L, function(path) {
      steps <- seq_len(nrow(unit))[-1L]
      moves <- vapply(steps, function(t) {
        ct_two_state(rate[1L, 2L], rate[2L, 1L],
                     unit$time[t] - unit$time[t - 1L])[path[t - 1L], path[t]]
      }, numeric(1))
      emissions <- vapply(seq_len(nrow(unit)), function(t) density(unit[t, ], path[t]),
                          numeric(1))
      fit$initial_probabilities[path[1L]] * prod(moves) * prod(emissions)
    }))
  }, numeric(1))
  expect_equal(as.numeric(logLik(fit)), sum(log(by_unit)), tolerance = 1e-10)
})

test_that("the score is the derivative of the log likelihood", {
  mixed <- ct_simulate(60L, 5L, ct_rates, c(0.5, 0.5),
                       means = matrix(c(0, 2.5), 2L), seed = 5L, slope = 0.5)
  .latents_local_seed(6L)
  mixed$u <- ifelse(mixed$state == 1L, sample(3L, nrow(mixed), TRUE, c(.6, .3, .1)),
                    sample(3L, nrow(mixed), TRUE, c(.1, .3, .6)))
  mixed$y1[c(3L, 40L, 77L)] <- NA
  mixed$u[c(5L, 40L)] <- NA
  fit <- lta(mixed, c("y1", "u"), id = "id", time = "time", n_profiles = 2,
             categorical = "u", transition_covariates = "g", missing = "fiml",
             time_model = "continuous", n_starts = 1, max_iter = 0, seed = 1)
  theta <- unname(coef(fit)) + 0.03
  evaluated <- .lta_ct_evaluate(theta, fit$design, fit$spec)
  value <- function(point) {
    .lta_ct_evaluate(point, fit$design, fit$spec, scores = FALSE)$log_likelihood
  }
  step <- 1e-5
  differenced <- vapply(seq_along(theta), function(j) {
    shift <- replace(numeric(length(theta)), j, step)
    (value(theta + shift) - value(theta - shift)) / (2 * step)
  }, numeric(1))
  expect_equal(evaluated$score, differenced, tolerance = 1e-6)
  expect_equal(colSums(evaluated$unit_scores), evaluated$score)
  expect_identical(dim(evaluated$unit_scores), c(60L, length(theta)))
})

test_that("the fit is at a maximum and recovers the generating intensities", {
  expect_true(ct_fit$converged)
  expect_false(ct_fit$boundary)
  expect_lt(ct_fit$max_score, 1e-6)
  intensities <- get_results(ct_fit, "intensities")
  # Profile labels are arbitrary: the profile with the lower mean of y1 is
  # the generating profile 1 (rate 0.5 of leaving), the other has 0.3.
  low <- which.min(ct_fit$means[, "y1"])
  leaving_low <- intensities$intensity[intensities$from == low]
  leaving_high <- intensities$intensity[intensities$from != low]
  expect_gt(leaving_low, intensities$conf_low[intensities$from == low])
  expect_true(abs(log(leaving_low / 0.5)) < 3 * intensities$standard_error[
    intensities$from == low] / leaving_low)
  expect_true(abs(log(leaving_high / 0.3)) < 3 * intensities$standard_error[
    intensities$from != low] / leaving_high)
})

test_that("tables are functions of the intensities: delta-method identities", {
  intensities <- get_results(ct_fit, "intensities")
  sojourn <- get_results(ct_fit, "sojourn")
  errors <- sqrt(diag(vcov(ct_fit)))
  # With two profiles the sojourn time of a profile is one over its one
  # intensity, and both standard errors come from the log intensity's.
  expect_equal(sojourn$mean_time, 1 / intensities$intensity)
  log_errors <- unname(errors[c("log_intensity.1->2", "log_intensity.2->1")])
  expect_equal(intensities$standard_error, intensities$intensity * log_errors,
               tolerance = 1e-6)
  expect_equal(sojourn$standard_error, sojourn$mean_time * log_errors, tolerance = 1e-6)
  transitions <- get_results(ct_fit, "transitions", interval = 1.7)
  expected <- ct_two_state(intensities$intensity[1L], intensities$intensity[2L], 1.7)
  expect_equal(transitions$probability, as.vector(t(expected)), tolerance = 1e-12)
  expect_identical(transitions$interval, rep(1.7, 4L))
  expect_equal(stats::aggregate(probability ~ from, transitions, sum)$probability,
               c(1, 1))
  expect_identical(as.data.frame(ct_fit), get_results(ct_fit, "transitions"))
})

test_that("row order, time origin and time unit do not change the model", {
  shuffled <- ct_data[rev(seq_len(nrow(ct_data))), ]
  shifted <- transform(ct_data, time = time + 100)
  in_minutes <- transform(ct_data, time = time * 60)
  refit <- function(data) {
    lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        time_model = "continuous", n_starts = 2, seed = 1)
  }
  expect_equal(as.numeric(logLik(refit(shuffled))), as.numeric(logLik(ct_fit)),
               tolerance = 1e-8)
  expect_equal(as.numeric(logLik(refit(shifted))), as.numeric(logLik(ct_fit)),
               tolerance = 1e-8)
  minutes <- refit(in_minutes)
  expect_equal(as.numeric(logLik(minutes)), as.numeric(logLik(ct_fit)), tolerance = 1e-8)
  # Sixty times the unit: a sixtieth of the rate, the same probabilities
  # over the same span of time.
  expect_equal(sort(get_results(minutes, "intensities")$intensity * 60),
               sort(get_results(ct_fit, "intensities")$intensity), tolerance = 1e-5)
  expect_equal(sort(get_results(minutes, "transitions", interval = 60)$probability),
               sort(get_results(ct_fit, "transitions", interval = 1)$probability),
               tolerance = 1e-5)
})

test_that("dates are read in days", {
  dated <- transform(ct_data, time = as.Date("2026-01-01") + round(time * 10))
  numbered <- transform(ct_data, time = round(time * 10))
  refit <- function(data) {
    lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        time_model = "continuous", n_starts = 1, seed = 1)
  }
  expect_equal(as.numeric(logLik(refit(dated))), as.numeric(logLik(refit(numbered))))
})

test_that("with one gap the fit is the discrete-time model's", {
  equal <- ct_simulate(200L, 5L, ct_rates, c(0.6, 0.4),
                       means = matrix(c(0, 2.5, 1, -1), 2L), seed = 21L,
                       gap = function(k) rep(1, k))
  continuous <- lta(equal, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                    time_model = "continuous", n_starts = 2, seed = 1)
  discrete <- lta(equal, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                  n_starts = 2, seed = 1)
  expect_equal(as.numeric(logLik(continuous)), as.numeric(logLik(discrete)),
               tolerance = 1e-7)
  expect_equal(length(coef(continuous)), discrete$n_parameters)
  ours <- get_results(continuous, "transitions")
  theirs <- get_results(discrete, "transitions")
  expect_equal(sort(ours$probability), sort(theirs$probability), tolerance = 1e-5)
})

test_that("decoding: paths, filtered probabilities and their invariants", {
  path <- get_viterbi(ct_fit)
  filtered <- get_filtered(ct_fit)
  expect_identical(nrow(path), nrow(ct_data))
  expect_identical(nrow(filtered), 2L * nrow(ct_data))
  expect_true(all(path$profile %in% 1:2))
  expect_true(all(path$path_probability > 0 & path$path_probability <= 1))
  expect_equal(stats::aggregate(probability ~ group + time, filtered, sum)$probability,
               rep(1, nrow(ct_data)))
  # At a unit's last observation nothing later is left to condition on:
  # the filtered and the smoothed probabilities are the same.
  last <- stats::aggregate(time ~ id, ct_data, max)
  smoothed <- merge(get_results(ct_fit, "assignments"), last)
  final <- merge(subset(filtered, profile == 1L), last,
                 by.x = c("group", "time"), by.y = c("id", "time"))
  expect_equal(final$probability[order(final$group)],
               smoothed$posterior_profile_1[order(smoothed$id)], tolerance = 1e-10)
  # The path follows the generating profiles closely on well separated data.
  aligned <- if (ct_fit$means[1L, "y1"] < ct_fit$means[2L, "y1"]) 1:2 else 2:1
  ordered <- ct_data[order(ct_data$id, ct_data$time), ]
  expect_gt(mean(aligned[path$profile] == ordered$state), 0.9)
})

test_that("a covariate on the intensities: tables at chosen values", {
  with_g <- ct_simulate(200L, 5L, ct_rates, c(0.5, 0.5),
                        means = matrix(c(0, 3), 2L), seed = 8L, slope = 0.7)
  fit <- lta(with_g, "y1", id = "id", time = "time", n_profiles = 2,
             transition_covariates = "g", time_model = "continuous", n_starts = 2,
             seed = 1)
  expect_true(fit$converged)
  effects <- get_results(fit, "covariate_effects")
  expect_identical(nrow(effects), 2L)
  expect_equal(effects$hazard_ratio, exp(effects$estimate))
  at_zero <- get_results(fit, "intensities", covariates = c(g = 0))
  at_one <- get_results(fit, "intensities", covariates = c(g = 1))
  at_mean <- get_results(fit, "intensities")
  expect_equal(at_one$intensity / at_zero$intensity, effects$hazard_ratio,
               tolerance = 1e-10)
  mean_g <- unname(fit$covariate_means[["g"]])
  expect_equal(log(at_mean$intensity),
               log(at_zero$intensity) + mean_g * effects$estimate, tolerance = 1e-10)
  expect_error(get_results(fit, "intensities", covariates = c(h = 1)),
               class = "latents_bad_argument")
  expect_error(get_results(fit, "initial", covariates = c(g = 1)),
               class = "latents_bad_argument")
})

test_that("a move the data never make puts the fit on a boundary", {
  # Profile 2 is absorbing: the intensity of leaving it is zero.
  absorbing <- ct_simulate(150L, 5L, matrix(c(0, 0.6, 0, 0), 2L, byrow = TRUE),
                           c(0.8, 0.2), means = matrix(c(0, 6), 2L), seed = 4L)
  expect_warning(
    fit <- lta(absorbing, "y1", id = "id", time = "time", n_profiles = 2,
               time_model = "continuous", n_starts = 2, seed = 1),
    class = "latents_boundary")
  expect_true(fit$boundary)
  expect_true(fit$intensity_boundary)
  expect_true(all(is.na(get_results(fit, "intensities")$standard_error)))
  expect_lt(min(get_results(fit, "intensities")$intensity), 1e-5)
  expect_error(vcov(fit), class = "latents_boundary_fit")
})

test_that("refusals are classed", {
  call_with <- function(...) {
    lta(ct_data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        time_model = "continuous", n_starts = 1, seed = 1, ...)
  }
  expect_error(call_with(n_group_classes = 2), class = "latents_bad_argument")
  expect_error(call_with(transitions = "occasion"), class = "latents_bad_argument")
  expect_error(call_with(mover_stayer = TRUE), class = "latents_bad_argument")
  expect_error(call_with(order = 2), class = "latents_bad_argument")
  expect_error(call_with(random_intercept = TRUE), class = "latents_bad_argument")
  expect_error(call_with(occasions = "grid"), class = "latents_bad_argument")
  expect_error(call_with(initial_covariates = "g"), class = "latents_bad_argument")
  expect_error(call_with(covariance_model = "full"), class = "latents_bad_argument")
  expect_error(lta(ct_data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                   time_model = "exact"), class = "latents_bad_argument")
  labelled <- transform(ct_data, time = sprintf("t%06.3f", time))
  expect_error(lta(labelled, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                   time_model = "continuous"), class = "latents_bad_time")
  constant <- transform(ct_data, h = 1)
  expect_error(lta(constant, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                   time_model = "continuous", transition_covariates = "h"),
               class = "latents_bad_covariate")
  expect_error(enumerate_classes(ct_data, c("y1", "y2"), id = "id", time = "time",
                                 n_profiles = 2:3, time_model = "continuous"),
               class = "latents_bad_argument")
  expect_error(get_results(ct_fit, "transitions", interval = 0),
               class = "latents_bad_argument")
  expect_error(get_results(ct_fit, "sojourn", interval = 2), class = "latents_bad_argument")
  expect_error(get_results(ct_fit, "nothing"), class = "latents_bad_argument")
  expect_no_warning(unestimated <- call_with(max_iter = 0))
  expect_error(vcov(unestimated), class = "latents_boundary_fit")
  expect_false(unestimated$converged)
})

test_that("the methods of a fit", {
  tables <- get_results(ct_fit, "all")
  expect_identical(names(tables), .lta_ct_tables(ct_fit))
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  expect_s3_class(logLik(ct_fit), "logLik")
  expect_identical(attr(logLik(ct_fit), "df"), 11L)
  expect_identical(nobs(ct_fit), 150L)
  expect_identical(dim(vcov(ct_fit)), c(11L, 11L))
  expect_identical(rownames(vcov(ct_fit)), names(coef(ct_fit)))
  robust <- vcov(ct_fit, type = "robust")
  # Under the model the sandwich estimates the same covariance.
  expect_equal(sqrt(diag(robust)), sqrt(diag(vcov(ct_fit))), tolerance = 0.25)
  expect_s3_class(summary(ct_fit), "summary_multilpa_ct_lta")
  expect_output(print(ct_fit), "Continuous-time latent transition model: 2 profiles")
  expect_output(print(summary(ct_fit, interval = 2)), "intensities")
  expect_identical(get_results(summary(ct_fit, interval = 2), "transitions"),
                   get_results(ct_fit, "transitions", interval = 2))
  expect_error(summary(ct_fit, digits = 3), class = "latents_bad_argument")
  expect_s3_class(plot(ct_fit, interval = 2), "ggplot")
  expect_identical(nrow(get_results(ct_fit, "data")), nrow(ct_data))
})

test_that("a seeded fit leaves the caller's random numbers where they were", {
  set.seed(99)
  before <- .Random.seed
  refit <- lta(ct_data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
               time_model = "continuous", n_starts = 2, seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(coef(refit), coef(ct_fit))
})
