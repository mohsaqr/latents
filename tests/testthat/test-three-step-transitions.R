# three_step(level = "transitions"): a distal outcome of the pair (profile at
# occasion t, profile at occasion t + 1) of an lta() fit. The designs and
# tolerances are those of equivalence/three-step-everywhere/README.md.

skip_on_cran()

transition_fixture <- function(n, occasions, separation, n_indicators = 2L, stay = 0.7,
                               seed = 1L) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  state <- matrix(NA_integer_, n, occasions)
  state[, 1L] <- sample(2L, n, replace = TRUE)
  # Sequential by construction: each occasion's state depends on the last.
  for (t in seq_len(occasions)[-1L]) {
    moves <- stats::runif(n) > stay
    state[, t] <- ifelse(moves, 3L - state[, t - 1L], state[, t - 1L])
  }
  previous <- cbind(NA_integer_, state[, -occasions, drop = FALSE])
  data <- data.frame(id = rep(seq_len(n), each = occasions),
                     time = rep(seq_len(occasions), n),
                     state = as.vector(t(state)), previous = as.vector(t(previous)))
  indicators <- vapply(seq_len(n_indicators), function(j) {
    stats::rnorm(nrow(data), c(-separation, separation)[data$state], 1)
  }, numeric(nrow(data)))
  colnames(indicators) <- paste0("y", seq_len(n_indicators))
  data <- cbind(data, indicators)
  # The distal outcome of the pair ending at this row: 0, 1, 2, 3 for the
  # pairs (1,1), (1,2), (2,1), (2,2); the first occasion's value is unused.
  pair <- ifelse(is.na(data$previous), 1L, (data$previous - 1L) * 2L + data$state)
  data$distal <- stats::rnorm(nrow(data), pair - 1, 1)
  data$group <- factor(c("low", "high")[1L + (data$distal > 1.5)])
  data
}

transition_fit <- function(data, ...) {
  lta(data, grep("^y[0-9]$", names(data), value = TRUE), "id", n_profiles = 2,
      time = "time", n_starts = 2, seed = 1, ...)
}

# Which simulated state the fit's profile 1 is, so truth can be aligned.
first_profile_state <- function(fit, data) {
  pieces <- latents:::.lta_pair_pieces(fit, data)
  later <- (pieces$modal - 1L) %% 2L + 1L
  as.integer(names(which.max(table(data$state[pieces$kept][later == 1L]))))
}

test_that("the pair's classification-error matrix is the hand-computed product", {
  d <- matrix(c(0.9, 0.2, 0.1, 0.8), 2L)
  # Rows and columns ordered (1,1), (1,2), (2,1), (2,2); written out by hand.
  by_hand <- matrix(c(
    0.81, 0.09, 0.09, 0.01,
    0.18, 0.72, 0.02, 0.08,
    0.18, 0.02, 0.72, 0.08,
    0.04, 0.16, 0.16, 0.64), 4L, byrow = TRUE)
  pair <- latents:::.lta_pair_errors(d)
  expect_equal(unname(pair), by_hand, tolerance = 1e-12)
  expect_equal(unname(rowSums(pair)), rep(1, 4L), tolerance = 1e-12)
  expect_identical(rownames(pair), c("true_1_1", "true_1_2", "true_2_1", "true_2_2"))
})

test_that("the pieces carry the occasion matrix, its product and the pair assignments", {
  data <- transition_fixture(n = 150L, occasions = 3L, separation = 1.2, seed = 7L)
  fit <- transition_fit(data)
  pieces <- latents:::.lta_pair_pieces(fit, data)
  # The occasion matrix by hand: D[k, j] = sum_i p_ik 1(W_i = j) / sum_i p_ik.
  posteriors <- latents:::.lta_occasion_posteriors(fit)
  assigned <- max.col(posteriors, ties.method = "first")
  occasion <- vapply(1:2, function(j) colSums(posteriors * (assigned == j)), numeric(2)) /
    colSums(posteriors)
  expect_equal(unname(pieces$occasion_errors), occasion, tolerance = 1e-12)
  expect_equal(unname(pieces$errors), kronecker(occasion, occasion), tolerance = 1e-12)
  # One unit per pair of consecutive occasions, the later row kept.
  expect_identical(length(pieces$modal), 150L * 2L)
  expect_true(all(data$time[pieces$kept] == data$time[pieces$first] + 1L))
  expect_true(all(data$id[pieces$kept] == data$id[pieces$first]))
  expect_identical(pieces$modal,
                   (assigned[pieces$first] - 1L) * 2L + assigned[pieces$kept])
  expect_equal(rowSums(pieces$posteriors), rep(1, 300L), tolerance = 1e-10)
})

test_that("the BCH pair means are the inverse-error solution of the assigned-pair moments", {
  data <- transition_fixture(n = 300L, occasions = 2L, separation = 1.2, seed = 11L)
  fit <- transition_fit(data)
  result <- three_step(fit, data, "distal", level = "transitions")
  expect_s3_class(result, "data.frame")
  expect_identical(result$from, c(1L, 1L, 2L, 2L))
  expect_identical(result$to, c(1L, 2L, 1L, 2L))
  expect_false("class" %in% names(result))
  expect_identical(unique(result$level), "transitions")
  # Independent of the weights code: E[y 1(W = ab)] = sum_jk P_jk mu_jk D2[jk, ab],
  # so mu_jk = (D2^-T S)_jk / (D2^-T N)_jk with S and N the assigned-pair
  # sums of the outcome and counts.
  pieces <- latents:::.lta_pair_pieces(fit, data)
  y <- data$distal[pieces$kept]
  sums <- vapply(1:4, function(c) sum(y[pieces$modal == c]), numeric(1))
  counts <- tabulate(pieces$modal, 4L)
  by_hand <- unname(solve(t(pieces$errors), sums) / solve(t(pieces$errors), counts))
  expect_equal(result$estimate, by_hand, tolerance = 1e-10)
  # Invariant: every unit's BCH weights sum to one over the pairs, so the
  # weighted totals sum to the number of pairs.
  weights <- solve(pieces$errors)[pieces$modal, , drop = FALSE]
  expect_equal(unname(rowSums(weights)), rep(1, nrow(weights)), tolerance = 1e-10)
  expect_equal(sum(weights), length(pieces$modal), tolerance = 1e-8)
})

test_that("with perfectly separated profiles the corrected estimates are the naive ones", {
  data <- transition_fixture(n = 150L, occasions = 3L, separation = 10, seed = 101L)
  fit <- transition_fit(data)
  modal <- three_step(fit, data, "distal", level = "transitions", method = "modal")
  bch <- three_step(fit, data, "distal", level = "transitions", method = "bch")
  proportional <- three_step(fit, data, "distal", level = "transitions",
                             method = "proportional")
  ml <- three_step(fit, data, "distal", level = "transitions", method = "ml")
  expect_equal(bch$estimate, modal$estimate, tolerance = 1e-6)
  expect_equal(proportional$estimate, modal$estimate, tolerance = 1e-6)
  expect_equal(ml$estimate, modal$estimate, tolerance = 1e-4)
  # And the naive ones are the means by the simulated pair.
  pieces <- latents:::.lta_pair_pieces(fit, data)
  truth <- as.vector(tapply(data$distal[pieces$kept], pieces$modal, mean))
  expect_equal(modal$estimate, truth, tolerance = 1e-10)
  # A categorical outcome: probabilities, same equality.
  modal_c <- three_step(fit, data, "group", level = "transitions", method = "modal")
  bch_c <- three_step(fit, data, "group", level = "transitions", method = "bch")
  expect_true(all(c("from", "to", "category") %in% names(bch_c)))
  expect_equal(bch_c$estimate, modal_c$estimate, tolerance = 1e-6)
})

test_that("a known distal difference between transitions is recovered", {
  data <- transition_fixture(n = 600L, occasions = 2L, separation = 1.5,
                             n_indicators = 3L, seed = 2026L)
  fit <- transition_fit(data)
  # Truth 0, 1, 2, 3 for the pairs in simulated-state order; aligned to the
  # fit's numbering of the profiles.
  truth <- if (first_profile_state(fit, data) == 1L) c(0, 1, 2, 3) else c(3, 2, 1, 0)
  bch <- three_step(fit, data, "distal", level = "transitions", method = "bch")
  ml <- three_step(fit, data, "distal", level = "transitions", method = "ml")
  modal <- three_step(fit, data, "distal", level = "transitions", method = "modal")
  expect_lt(max(abs(bch$estimate - truth)), 0.35)
  expect_lt(max(abs(ml$estimate - truth)), 0.35)
  expect_lt(sum(abs(bch$estimate - truth)), sum(abs(modal$estimate - truth)))
  expect_lt(sum(abs(ml$estimate - truth)), sum(abs(modal$estimate - truth)))
  # The difference between moving out of the first profile and staying in it.
  pairs <- three_step(fit, data, "distal", level = "transitions", contrast = "pairs")
  expect_true(all(c("from", "to", "reference_from", "reference_to") %in% names(pairs)))
  moved <- pairs$estimate[pairs$from == 1L & pairs$to == 2L &
                            pairs$reference_from == 1L & pairs$reference_to == 1L]
  expect_lt(abs(abs(moved) - 1), 0.35)
  expect_true(all(is.finite(bch$standard_error)) && all(bch$standard_error > 0))
})

test_that("a general transition fit and missing outcomes are taken", {
  data <- transition_fixture(n = 150L, occasions = 3L, separation = 1.5, seed = 5L)
  general <- transition_fit(data, transitions = "occasion")
  expect_s3_class(general, "multilpa_lta")
  result <- three_step(general, data, "distal", level = "transitions")
  expect_identical(nrow(result), 4L)
  expect_true(all(is.finite(result$estimate)))
  # The default homogeneous fit of the same data has the same measurement up
  # to estimation, so its pair means are close; exact equality is not claimed.
  holed <- data
  holed$distal[holed$time == 3L & holed$id <= 20L] <- NA
  expect_error(three_step(general, holed, "distal", level = "transitions"))
  excluded <- three_step(general, holed, "distal", level = "transitions",
                         missing = "exclude")
  expect_identical(nrow(excluded), 4L)
  # The errors describe step one: every classified pair, not the analysed ones.
  expect_true(all(is.finite(excluded$estimate)))
})

test_that("the profile-level result of a transition fit is unchanged", {
  data <- transition_fixture(n = 150L, occasions = 3L, separation = 1.2, seed = 7L)
  fit <- transition_fit(data)
  default <- three_step(fit, data, "distal")
  explicit <- three_step(fit, data, "distal", level = "individuals")
  expect_identical(default, explicit)
  # The released formula, by hand, from the fit's own posteriors.
  pieces <- latents:::.multilpa_level_assignments(fit, "individuals")
  errors <- vapply(1:2, function(j) colSums(pieces$posteriors * (pieces$modal == j)),
                   numeric(2)) / colSums(pieces$posteriors)
  weights <- solve(errors)[pieces$modal, ]
  expect_equal(default$estimate,
               as.vector(crossprod(weights, data$distal)) / unname(colSums(weights)),
               tolerance = 1e-10)
  expect_true("class" %in% names(default))
})

test_that("what a transition outcome does not define is refused by class", {
  data <- transition_fixture(n = 120L, occasions = 3L, separation = 1.5, seed = 3L)
  fit <- transition_fit(data)
  cross <- lpa(data, c("y1", "y2"), n_profiles = 2, n_starts = 2, seed = 1)
  expect_error(three_step(cross, data, "distal", level = "transitions"),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "distal", level = "transitions",
                          covariates = "time"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "distal", level = "transitions",
                          step_one = "estimated"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "y1", level = "transitions"),
               class = "latents_bad_outcome")
  data$z <- stats::rnorm(nrow(data))
  with_covariate <- transition_fit(data, transition_covariates = "z")
  expect_error(three_step(with_covariate, data, "distal", level = "transitions"),
               class = "latents_unsupported_three_step")
  occasion_measurement <- transition_fit(data, measurement = "occasion")
  expect_error(three_step(occasion_measurement, data, "distal", level = "transitions"),
               class = "latents_unsupported_three_step")
})
