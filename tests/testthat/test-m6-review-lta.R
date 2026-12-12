# Regression tests for the review of the lta() options added in M6 (perfect
# measurement, group-class covariates, direct effects, partial measurement
# invariance). Each test failed on the code it was written against.
skip_on_cran()

review_seed <- function(seed, code) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  code
}

# A first-order chain of `n_occasions` draws.
review_chain <- function(n_occasions, initial, transition) {
  state <- integer(n_occasions)
  state[1L] <- sample(length(initial), 1L, prob = initial)
  for (t in seq_len(n_occasions)[-1L]) {  # simulation only: each draw needs the last
    state[t] <- sample(ncol(transition), 1L, prob = transition[state[t - 1L], ])
  }
  state
}

review_states <- function(n_units, n_occasions, initial, transition, seed) {
  review_seed(seed, do.call(rbind, lapply(seq_len(n_units), function(i) {
    data.frame(id = i, time = seq_len(n_occasions),
               state = review_chain(n_occasions, initial, transition))
  })))
}

sticky2 <- matrix(c(0.7, 0.3, 0.3, 0.7), 2L, byrow = TRUE)
sticky3 <- matrix(c(0.6, 0.2, 0.2, 0.2, 0.6, 0.2, 0.2, 0.2, 0.6), 3L, byrow = TRUE)

# Gaussian panel with covariates: z and w change over occasions, x and the
# weight describe the unit; u is a three-category item, c1 a count.
review_panel <- review_seed(11, do.call(rbind, lapply(seq_len(150), function(i) {
  n <- 3L
  s <- review_chain(n, c(0.6, 0.4), matrix(c(0.8, 0.2, 0.3, 0.7), 2L, byrow = TRUE))
  z <- stats::rnorm(n)
  data.frame(id = i, time = seq_len(n),
             y1 = stats::rnorm(n, c(-1, 1)[s]) + 0.6 * z,
             y2 = stats::rnorm(n, c(0, 1.5)[s] + 0.3 * seq_len(n), 0.8),
             y3 = stats::rnorm(n, c(-1, 1)[s]),
             u = c("a", "b", "c")[1L + stats::rbinom(n, 2L, c(0.2, 0.7)[s])],
             c1 = stats::rpois(n, c(1, 4)[s] * exp(0.3 * z)),
             z = z, w = stats::rnorm(n), x = round(stats::rnorm(1L), 3),
             wt = sample(1:3, 1L))
})))

test_that("a stayer class under perfect measurement takes an observed switch (1)", {
  panel <- review_seed(1, do.call(rbind, lapply(seq_len(80), function(i) {
    data.frame(id = i, time = 1:3,
               state = if (i <= 30) rep(sample(2L, 1L), 3L) else
                 review_chain(3L, c(0.5, 0.5), sticky2))
  })))
  panel$state[panel$id == 80] <- c(1L, 2L, 1L)
  fit <- quietly(lta(panel, "state", "id", n_profiles = 2, time = "time",
                     measurement = "perfect", mover_stayer = TRUE, n_starts = 2, seed = 1))
  expect_true(all(is.na(fit$starts$error)))
  expect_true(is.finite(fit$log_likelihood))
  # a unit that switches cannot be a stayer
  expect_identical(unname(fit$group_posteriors["80", "stayers"]), 0)
  expect_equal(sum(fit$group_probabilities), 1, tolerance = 1e-12)
  # the mixture likelihood, written out: stayers contribute only to constant
  # sequences
  shares <- fit$group_probabilities
  transition <- get_results(fit, "transitions")
  initial <- get_results(fit, "initial")
  mover_p <- matrix(transition$probability[transition$group_class == "group_class_1"],
                    2L, byrow = TRUE)
  start <- function(class) initial$probability[initial$group_class == class]
  by_unit <- vapply(split(panel$state, panel$id), function(s) {
    mover <- start("group_class_1")[s[1L]] * mover_p[s[1L], s[2L]] * mover_p[s[2L], s[3L]]
    stayer <- if (length(unique(s)) == 1L) start("stayers")[s[1L]] else 0
    log(shares[["group_class_1"]] * mover + shares[["stayers"]] * stayer)
  }, numeric(1))
  expect_equal(sum(by_unit), as.numeric(logLik(fit)), tolerance = 1e-8)
})

test_that("the identity emissions of perfect measurement are not a boundary (13)", {
  panel <- review_states(300L, 4L, c(0.4, 0.3, 0.3), sticky3, seed = 4)
  homogeneous <- lta(panel, "state", "id", n_profiles = 3, time = "time",
                     measurement = "perfect", n_starts = 1, seed = 1)
  by_occasion <- lta(panel, "state", "id", n_profiles = 3, time = "time",
                     measurement = "perfect", transitions = "occasion", n_starts = 1,
                     seed = 1)
  expect_false(homogeneous$boundary)
  expect_false(.latents_boundary_active(homogeneous))
  expect_no_warning(compared <- compare_models(homogeneous, by_occasion, test = "lrt"))
  expect_identical(as.data.frame(compared)$lr_df, c(NA, 12L))
})

test_that("a constant factor covariate is refused as a covariate (15)", {
  panel <- transform(review_panel, g = factor("a"))
  expect_error(lta(panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   n_group_classes = 2, group_covariates = "g", n_starts = 1, seed = 1),
               class = "latents_bad_covariate")
  expect_error(lta(panel, c("y1", "y2"), "id", n_profiles = 2, time = "time",
                   transition_covariates = "g", n_starts = 1, seed = 1),
               class = "latents_bad_covariate")
})

test_that("direct effects keep dotted indicator and covariate names (16)", {
  panel <- review_panel
  names(panel)[names(panel) == "y1"] <- "y.1"
  names(panel)[names(panel) == "z"] <- "z.raw"
  fit <- lta(panel, c("y.1", "y2"), "id", n_profiles = 2, time = "time",
             direct_effects = "y.1 ~ z.raw", n_starts = 2, seed = 1)
  effects <- get_results(fit, "direct_effects")
  expect_identical(effects$indicator, "y.1")
  expect_identical(effects$covariate, "z.raw")
  expect_identical(effects$profile, "shared")
  expect_equal(effects$estimate, 0.6, tolerance = 0.2)
})

test_that("a state absent before one occasion-specific move has uncounted logits (6)", {
  # nobody starts in state 3, so the first move has no origin 3
  panel <- review_states(200L, 3L, c(0.5, 0.5, 0), sticky3, seed = 2)
  expect_warning(
    fit <- quietly(lta(panel, "state", "id", n_profiles = 3, time = "time",
                       measurement = "perfect", transitions = "occasion", n_starts = 1,
                       seed = 1), setdiff(.multilpa_expected_warnings,
                                          "latents_empty_transition_row")),
    class = "latents_empty_transition_row")
  # 2 initial logits, 2 moves x 3 origins x 2 destinations, less origin 3 at move 1
  expect_identical(fit$n_parameters, 12L)
  expect_false(any(fit$empty_transition_rows))
  moves <- get_results(fit, "transitions")
  flat <- moves$from == "profile_3" & moves$occasion == 2L
  expect_identical(moves$estimated, !flat)
  expect_equal(moves$probability[flat], rep(1 / 3, 3L), tolerance = 1e-12)
  expect_identical(moves$origin_expected_count[flat], rep(0, 3L))
  # the observed proportions of the supported rows
  observed <- prop.table(table(panel$state[panel$time == 2L],
                               panel$state[panel$time == 3L]), 1L)
  later <- moves[moves$occasion == 3L, ]
  expect_equal(later$probability, as.vector(t(observed)), tolerance = 1e-6)
  # the flat intercepts are zero and not estimated
  coefficients <- coef(fit)
  flat_names <- grep("^transition\\..*profile_3->.*occasion_2$", names(coefficients),
                     value = TRUE)
  expect_length(flat_names, 2L)
  expect_identical(unname(coefficients[flat_names]), c(0, 0))
  identified <- stats::setNames(.lta_identified_coordinates(fit), .lta_names(fit))
  expect_identical(names(identified)[!identified], flat_names)
  # the likelihood-ratio test against homogeneous transitions has 12 - 8 df
  homogeneous <- quietly(lta(panel, "state", "id", n_profiles = 3, time = "time",
                             measurement = "perfect", n_starts = 1, seed = 1))
  compared <- as.data.frame(quietly(compare_models(homogeneous, fit, test = "lrt")))
  expect_identical(compared$lr_df, c(NA, 4L))
})

test_that("the uncounted move holds with a covariate and under second order (6)", {
  panel <- review_states(300L, 4L, c(0.5, 0.5, 0), sticky3, seed = 3)
  panel$x <- review_seed(4, stats::rnorm(nrow(panel), 5))
  with_covariate <- quietly(lta(panel, "state", "id", n_profiles = 3, time = "time",
                                measurement = "perfect", transitions = "occasion",
                                transition_covariates = "x", n_starts = 1, seed = 1))
  # 2 + 3 moves x 6 + 6 slopes - 2
  expect_identical(with_covariate$n_parameters, 24L)
  coefficients <- coef(with_covariate)
  flat <- grep("^transition\\..*profile_3->.*occasion_2$", names(coefficients))
  expect_identical(unname(coefficients[flat]), c(0, 0))
  # zeroing the flat intercepts leaves the likelihood where it was
  chain <- .lta_chain(with_covariate)
  expect_equal(sum(.lta_forward_terms(chain)$log_likelihood + chain$offset),
               as.numeric(logLik(with_covariate)), tolerance = 1e-8)
  second <- quietly(lta(panel, "state", "id", n_profiles = 3, time = "time",
                        measurement = "perfect", transitions = "occasion", order = 2,
                        n_starts = 1, seed = 1))
  # The first-order logits govern the first move alone, so origin 3 is empty
  # throughout that block; the pairs (3, .) are empty at the second move only.
  expect_identical(unname(second$empty_transition_rows[, 1L]), c(FALSE, FALSE, TRUE))
  expect_identical(second$empty_transition_moves$block, rep("transition2", 3L))
  expect_false(any(second$empty_second_order_rows))
  # 2 initial, 6 first-order and 2 x 18 second-order logits, less 2 per flat row
  expect_identical(second$n_parameters, 2L + 6L + 36L - 2L - 2L * 3L)
})

test_that("a covariate that separates the group classes is a boundary (4)", {
  # the chain a unit follows is decided by the sign of x, and 25 occasions
  # leave no doubt about the chain
  stable <- matrix(c(0.95, 0.05, 0.05, 0.95), 2L, byrow = TRUE)
  switching <- matrix(c(0.1, 0.9, 0.9, 0.1), 2L, byrow = TRUE)
  panel <- review_seed(3, do.call(rbind, lapply(seq_len(150), function(i) {
    x <- stats::rnorm(1L)
    x <- x + sign(x) * 0.5
    data.frame(id = i, time = 1:25, x = x,
               state = review_chain(25L, c(0.5, 0.5), if (x > 0) stable else switching))
  })))
  expect_warning(
    fit <- lta(panel, "state", "id", n_profiles = 2, time = "time",
               measurement = "perfect", n_group_classes = 2, group_covariates = "x",
               n_starts = 3, seed = 1),
    class = "latents_boundary")
  expect_true(fit$group_separation)
  expect_true(fit$boundary)
  expect_false(fit$probability_boundary)
  expect_gt(abs(fit$group_coefficients["x", 1L]), 20)
  expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  # an interior fit of the same model is not flagged
  interior <- transform(panel, x = review_seed(5, stats::rnorm(150))[id])
  free <- lta(interior, "state", "id", n_profiles = 2, time = "time",
              measurement = "perfect", n_group_classes = 2, group_covariates = "x",
              n_starts = 3, seed = 1)
  expect_false(free$group_separation)
  expect_false(free$boundary)
  wald <- as.data.frame(parameter_inference(free))
  expect_true(all(is.finite(wald$standard_error[wald$block == "group"])))
})

test_that("weighted group-class shares are the weighted average of the logits' (12)", {
  # two chains told apart by five occasions; the weight grows with x, which
  # also predicts the chain
  stable <- matrix(c(0.9, 0.1, 0.1, 0.9), 2L, byrow = TRUE)
  switching <- matrix(c(0.2, 0.8, 0.8, 0.2), 2L, byrow = TRUE)
  panel <- review_seed(21, do.call(rbind, lapply(seq_len(200), function(i) {
    x <- stats::rnorm(1L)
    chain <- if (stats::runif(1L) < stats::plogis(1.2 * x)) stable else switching
    data.frame(id = i, time = 1:5, x = x, wt = if (x > 0) 4 else 1,
               state = review_chain(5L, c(0.5, 0.5), chain))
  })))
  fit <- quietly(lta(panel, "state", "id", n_profiles = 2, time = "time",
                     measurement = "perfect", n_group_classes = 2,
                     group_covariates = "x", weights = "wt", n_starts = 3, seed = 1))
  unit <- exp(.lta_log_prior(fit$designs$group,
                             list(group_coefficients = fit$group_coefficients),
                             fit$n_groups))
  weights <- unname(fit$sampling_weights)
  weighted <- unname(colSums(unit * weights) / sum(weights))
  expect_equal(unname(fit$group_probabilities), weighted, tolerance = 1e-10)
  # the unweighted average is another number here
  expect_gt(max(abs(colMeans(unit) - weighted)), 0.01)
  expect_equal(get_results(fit, "group_classes")$weight, weighted, tolerance = 1e-10)
})

test_that("acceleration derives the group-class shares from the logits (12)", {
  design <- cbind(`(Intercept)` = 1, x = c(-1, 0, 2, 3))
  point <- list(measurement = list(list(means = matrix(0, 2L, 0L),
                                        variances = matrix(1, 2L, 0L))),
                initial = array(0, c(1L, 1L, 2L)),
                transition = array(0, c(1L, 1L, 2L, 2L)),
                group_probabilities = c(0.5, 0.5),
                group_coefficients = matrix(c(0.2, 0.4), 2L, 1L))
  shares <- function(coefficients) .lta_group_shares(design, coefficients, c(1, 1, 2, 4))
  accelerator <- .lta_accelerator("squarem", matrix(0, 4L, 0L), point, general = TRUE,
                                  group_shares = shares)
  flat <- accelerator$flatten(point)
  # the shares are not a coordinate of their own
  expect_length(flat, 2L + 4L + 2L)
  moved <- accelerator$restore(point, replace(flat, length(flat), 1.5))
  expect_identical(moved$group_coefficients[2L, 1L], 1.5)
  expect_equal(moved$group_probabilities, shares(moved$group_coefficients),
               tolerance = 1e-14)
  expect_equal(sum(moved$group_probabilities), 1, tolerance = 1e-14)
})
