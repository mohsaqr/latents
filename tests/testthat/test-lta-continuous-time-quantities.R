# Quantities derived from the intensity matrix of a continuous-time
# transition fit: the whole intensity matrix, transition probabilities over
# several intervals, mean sojourn times and the stationary distribution.
# Each is checked against an independent function of coef(fit) (the matrix
# built by hand, expm's exponential, the left null vector from eigen()), its
# standard error against numDeriv's Jacobian and vcov(fit). The comparison
# with msm is in equivalence/test-ctlta-quantities.R.

# More than a second under CRAN's settings: skipped there to keep the check
# within its time limit; it runs in CI and locally.
skip_on_cran()

# A panel from a continuous-time hidden Markov chain drawn exactly from
# exp(Q d): `n` units, `n_obs` occasions, Gaussian indicators with unit
# variance at `means` (profiles by indicators).
ctq_simulate <- function(n, n_obs, rates, initial, means, seed) {
  .latents_local_seed(seed)
  n_profiles <- nrow(rates)
  log_rates <- log(rates[.lta_ct_moves(n_profiles)])
  units <- lapply(seq_len(n), function(unit) {
    time <- cumsum(c(0.5, round(stats::rexp(n_obs - 1L) + 0.2, 3)))
    state <- Reduce(function(previous, step) {
      moved <- matrix(.lta_ct_transition_probabilities(
        log_rates, n_profiles, time[step + 1L] - time[step],
        derivatives = FALSE)$probabilities, n_profiles)
      sample.int(n_profiles, 1L, prob = moved[previous, ])
    }, seq_len(n_obs - 1L), accumulate = TRUE,
    init = sample.int(n_profiles, 1L, prob = initial))
    values <- matrix(stats::rnorm(n_obs * ncol(means), means[state, ]), n_obs,
                     dimnames = list(NULL, paste0("y", seq_len(ncol(means)))))
    data.frame(id = unit, time = time, state = state, values)
  })
  do.call(rbind, units)
}

ctq_rates <- matrix(c(0, 0.5, 0.2, 0.3, 0, 0.4, 0.1, 0.6, 0), 3L, byrow = TRUE)
ctq_data <- ctq_simulate(150L, 5L, ctq_rates, c(0.4, 0.3, 0.3),
                         means = matrix(c(0, 3, 6, 0, 3, -3), 3L), seed = 11L)
ctq_fit <- lta(ctq_data, c("y1", "y2"), id = "id", time = "time", n_profiles = 3,
               time_model = "continuous", n_starts = 2, seed = 1)

# The intensity matrix of a named coefficient vector, built cell by cell
# from the coefficients' names.
ctq_generator <- function(theta) {
  cells <- expand.grid(to = 1:3, from = 1:3)
  rates <- ifelse(cells$from == cells$to, 0, exp(theta[
    sprintf("log_intensity.%d->%d", cells$from, cells$to)]))
  generator <- matrix(rates, 3L, byrow = TRUE)
  generator - diag(rowSums(generator))
}

# The stationary distribution as the left eigenvector of the eigenvalue
# nearest zero.
ctq_null_vector <- function(generator) {
  parts <- eigen(t(generator))
  vector <- Re(parts$vectors[, which.min(Mod(parts$values))])
  vector / sum(vector)
}

# numDeriv's delta-method standard errors of `quantity(coef)`.
ctq_delta <- function(quantity) {
  theta <- coef(ctq_fit)
  jacobian <- numDeriv::jacobian(
    function(values) quantity(stats::setNames(values, names(theta))), theta)
  sqrt(diag(jacobian %*% vcov(ctq_fit) %*% t(jacobian)))
}

ctq_critical <- stats::qnorm(0.975)

test_that("the stationary distribution solves the balance equations", {
  two <- matrix(c(-0.5, 0.5, 0.3, -0.3), 2L, byrow = TRUE)
  expect_equal(.lta_ct_stationary(two), c(0.3, 0.5) / 0.8, tolerance = 1e-14)
  generator <- ctq_rates - diag(rowSums(ctq_rates))
  stationary <- .lta_ct_stationary(generator)
  expect_equal(stationary, ctq_null_vector(generator), tolerance = 1e-12)
  expect_equal(drop(stationary %*% generator), numeric(3), tolerance = 1e-14)
  expect_equal(sum(stationary), 1, tolerance = 1e-14)
  # The unit of time changes the intensities and not the distribution.
  expect_equal(.lta_ct_stationary(generator * 1e6), stationary, tolerance = 1e-12)
  expect_equal(.lta_ct_stationary(generator * 1e-6), stationary, tolerance = 1e-12)
  # It is the limit of every row of exp(Q t).
  limit <- .lta_ct_transition_probabilities(
    log(ctq_rates[.lta_ct_moves(3L)]), 3L, Inf, derivatives = FALSE)$probabilities
  expect_equal(matrix(limit, 3L), matrix(stationary, 3L, 3L, byrow = TRUE),
               tolerance = 1e-12)
})

test_that("a chain without a unique stationary distribution has none", {
  # One absorbing profile: all the mass ends there.
  absorbing <- matrix(c(-0.5, 0.3, 0.2, 0.1, -0.5, 0.4, 0, 0, 0), 3L, byrow = TRUE)
  expect_equal(.lta_ct_stationary(absorbing), c(0, 0, 1), tolerance = 1e-14)
  # Two absorbing profiles: where the chain ends depends on where it began.
  split <- matrix(c(0, 0, 0, 0.2, -0.5, 0.3, 0, 0, 0), 3L, byrow = TRUE)
  expect_identical(.lta_ct_stationary(split), rep(NA_real_, 3L))
  expect_identical(.lta_ct_stationary(matrix(0, 2L, 2L)), rep(NA_real_, 2L))
  cells <- data.frame(profile = 1:2, probability = NA_real_, standard_error = NA_real_,
                      conf_low = NA_real_, conf_high = NA_real_)
  expect_warning(table <- .lta_ct_stationary_table(cells),
                 class = "latents_no_stationary")
  expect_identical(table, cells)
})

test_that("the stationary table is the null vector of the fitted matrix", {
  skip_if_not_installed("numDeriv")
  expect_no_warning(table <- get_results(ctq_fit, "stationary"))
  expect_identical(names(table), c("profile", "probability", "standard_error",
                                   "conf_low", "conf_high"))
  expect_identical(table$profile, 1:3)
  reference <- ctq_null_vector(ctq_generator(coef(ctq_fit)))
  expect_equal(table$probability, reference, tolerance = 1e-10)
  expect_equal(sum(table$probability), 1, tolerance = 1e-12)
  expect_equal(table$standard_error,
               ctq_delta(function(theta) ctq_null_vector(ctq_generator(theta))),
               tolerance = 1e-6)
  spread <- ctq_critical * table$standard_error /
    (table$probability * (1 - table$probability))
  expect_equal(table$conf_low, stats::plogis(stats::qlogis(table$probability) - spread),
               tolerance = 1e-8)
  expect_equal(table$conf_high, stats::plogis(stats::qlogis(table$probability) + spread),
               tolerance = 1e-8)
  # The distribution is left where it is by the transitions over any gap.
  moved <- get_results(ctq_fit, "transitions", interval = 3.7)
  after <- vapply(1:3, function(to) {
    sum(table$probability[moved$from[moved$to == to]] *
          moved$probability[moved$to == to])
  }, numeric(1))
  expect_equal(after, table$probability, tolerance = 1e-10)
})

test_that("transition probabilities over several gaps are exp(Q t), delta-method errors", {
  skip_if_not_installed("expm")
  skip_if_not_installed("numDeriv")
  gaps <- c(2.5, 0.5, 1)
  table <- get_results(ctq_fit, "transitions", interval = gaps)
  expect_identical(nrow(table), 27L)
  # One block per gap, in the order asked for; by origin, then destination.
  expect_identical(table$interval, rep(gaps, each = 9L))
  expect_identical(table$from, rep(rep(1:3, each = 3L), times = 3L))
  expect_identical(table$to, rep(1:3, times = 9L))
  by_hand <- function(theta) {
    generator <- ctq_generator(theta)
    unlist(lapply(gaps, function(gap) as.vector(t(expm::expm(generator * gap)))))
  }
  expect_equal(table$probability, by_hand(coef(ctq_fit)), tolerance = 1e-10)
  expect_equal(table$standard_error, ctq_delta(by_hand), tolerance = 1e-6)
  spread <- ctq_critical * table$standard_error /
    (table$probability * (1 - table$probability))
  expect_equal(table$conf_low, stats::plogis(stats::qlogis(table$probability) - spread),
               tolerance = 1e-8)
  expect_equal(stats::aggregate(probability ~ from + interval, table, sum)$probability,
               rep(1, 9L), tolerance = 1e-12)
  # Each block is the table of its gap asked for alone; the default is gap 1.
  alone <- lapply(gaps, function(gap) get_results(ctq_fit, "transitions", interval = gap))
  # The probabilities to rounding. The standard errors come from a central
  # difference of the probabilities by the estimates (a step of 1e-5 of a
  # standard error, about 5e-7 here): several gaps share one series, as long
  # as the longest needs, and one matrix product, so a probability can differ
  # from the gap's own in its last bit (1e-16) under a BLAS whose product
  # depends on the number of rows (OpenBLAS; not R's own), and the difference
  # divides that by the step: 4e-10 of a standard error on GitHub's Ubuntu,
  # none on macOS. 1e-8 is a hundredth of the 1e-6 they are checked to above.
  exact <- c("from", "to", "interval", "probability")
  together <- do.call(rbind, alone)
  expect_identical(names(table), names(together))
  expect_equal(table[exact], together[exact], tolerance = 1e-12)
  expect_equal(table[setdiff(names(table), exact)],
               together[setdiff(names(table), exact)], tolerance = 1e-8)
  expect_identical(get_results(ctq_fit, "transitions"),
                   get_results(ctq_fit, "transitions", interval = 1))
  expect_equal(get_results(ctq_fit, "transitions")$probability,
               as.vector(t(expm::expm(ctq_generator(coef(ctq_fit))))), tolerance = 1e-10)
  whole <- summary(ctq_fit, interval = c(0.5, 2))
  expect_identical(get_results(whole, "transitions"),
                   get_results(ctq_fit, "transitions", interval = c(0.5, 2)))
  expect_identical(get_results(whole, "stationary"), get_results(ctq_fit, "stationary"))
})

test_that("the intensity table with its diagonal is the whole matrix", {
  skip_if_not_installed("numDeriv")
  moves <- get_results(ctq_fit, "intensities")
  whole <- get_results(ctq_fit, "intensities", diagonal = TRUE)
  expect_identical(names(whole), names(moves))
  expect_identical(whole$from, rep(1:3, each = 3L))
  expect_identical(whole$to, rep(1:3, times = 3L))
  # The moves are the rows they were; `diagonal = FALSE` is the default.
  expect_identical(
    data.frame(subset(whole, from != to, select = -expected_steps), row.names = NULL),
    subset(moves, select = -expected_steps))
  expect_identical(subset(whole, from != to)$expected_steps, moves$expected_steps)
  expect_identical(get_results(ctq_fit, "intensities", diagonal = FALSE), moves)
  by_hand <- function(theta) as.vector(t(ctq_generator(theta)))
  expect_equal(whole$intensity, by_hand(coef(ctq_fit)), tolerance = 1e-12)
  expect_equal(stats::aggregate(intensity ~ from, whole, sum)$intensity, numeric(3),
               tolerance = 1e-12)
  expect_equal(whole$standard_error, ctq_delta(by_hand), tolerance = 1e-6)
  # Intervals on the log scale of the cell's size, as msm forms them.
  spread <- ctq_critical * whole$standard_error / abs(whole$intensity)
  bounds <- cbind(whole$intensity * exp(-spread), whole$intensity * exp(spread))
  expect_equal(whole$conf_low, pmin(bounds[, 1L], bounds[, 2L]), tolerance = 1e-8)
  expect_equal(whole$conf_high, pmax(bounds[, 1L], bounds[, 2L]), tolerance = 1e-8)
  expect_true(all(whole$conf_low < whole$intensity & whole$intensity < whole$conf_high))
  # A sojourn time is minus one over the diagonal cell.
  sojourn <- get_results(ctq_fit, "sojourn")
  stays <- subset(whole, from == to)
  expect_equal(sojourn$mean_time, -1 / stays$intensity, tolerance = 1e-12)
  expect_equal(sojourn$standard_error, stays$standard_error * sojourn$mean_time^2,
               tolerance = 1e-6)
  expect_equal(sojourn$standard_error,
               ctq_delta(function(theta) -1 / diag(ctq_generator(theta))),
               tolerance = 1e-6)
})

test_that("the tables of a fit list the stationary distribution", {
  expect_true("stationary" %in% .lta_ct_tables(ctq_fit))
  expect_identical(names(get_results(ctq_fit, "all")), .lta_ct_tables(ctq_fit))
  expect_identical(as.data.frame(ctq_fit, what = "stationary"),
                   get_results(ctq_fit, "stationary"))
  expect_output(print(ctq_fit), "stationary")
})

test_that("refusals of the derived tables are classed", {
  refused <- function(...) {
    expect_error(get_results(ctq_fit, ...), class = "latents_bad_argument")
  }
  refused("transitions", interval = c(1, 1))
  refused("transitions", interval = c(1, -2))
  refused("transitions", interval = c(1, Inf))
  refused("transitions", interval = numeric())
  refused("transitions", interval = "1")
  refused("transitions", diagonal = TRUE)
  refused("intensities", diagonal = NA)
  refused("intensities", diagonal = "yes")
  refused("sojourn", diagonal = TRUE)
  refused("stationary", interval = 2)
  refused("stationary", covariates = c(g = 1))
  expect_error(plot(ctq_fit, interval = c(1, 2)), class = "latents_bad_argument")
})
