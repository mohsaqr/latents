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
  expect_length(flat, 2L + 4L + 2L + 2L)
  # an extrapolated point: the shares given are ignored for the logits' own
  flat[7:8] <- c(0.9, 0.1)
  moved <- accelerator$restore(point, replace(flat, length(flat), 1.5))
  expect_identical(moved$group_coefficients[2L, 1L], 1.5)
  expect_equal(moved$group_probabilities, shares(moved$group_coefficients),
               tolerance = 1e-14)
  expect_equal(sum(moved$group_probabilities), 1, tolerance = 1e-14)
})

# Two chains of observed states; x, z and g describe the unit.
review_mixture <- review_seed(31, do.call(rbind, lapply(seq_len(150), function(i) {
  stable <- matrix(c(0.95, 0.05, 0.05, 0.95), 2L, byrow = TRUE)
  switching <- matrix(c(0.1, 0.9, 0.9, 0.1), 2L, byrow = TRUE)
  x <- stats::rnorm(1L)
  chain <- if (stats::runif(1L) < stats::plogis(0.8 * x)) stable else switching
  data.frame(id = i, time = 1:8, x = x, z = stats::rnorm(1L),
             state = review_chain(8L, c(0.5, 0.5), chain))
})))

mixture_fit <- function(data, covariates) {
  quietly(lta(data, "state", "id", n_profiles = 2, time = "time", measurement = "perfect",
              n_group_classes = 2, group_covariates = covariates, n_starts = 3, seed = 1))
}

test_that("the LRT holds group-class covariates to their values (2)", {
  null <- mixture_fit(review_mixture, "x")
  alternative <- mixture_fit(review_mixture, c("x", "z"))
  nested <- as.data.frame(compare_models(null, alternative, test = "lrt"))
  expect_identical(nested$lr_df, c(NA, 1L))
  expect_gte(nested$lr_statistic[2L], 0)
  # the same names with other values of x: not the null's design
  other <- transform(review_mixture,
                     x = review_seed(32, stats::rnorm(150))[id])
  swapped <- mixture_fit(other, c("x", "z"))
  expect_false(.lta_lrt_designs_nested(null, swapped))
  expect_error(compare_models(null, swapped, test = "lrt"), class = "latents_bad_nesting")
  # a rescaled covariate spans the same space
  rescaled <- mixture_fit(transform(review_mixture, x = 3 * x + 2), c("x", "z"))
  expect_true(.lta_lrt_designs_nested(null, rescaled))
})

direct_fit <- function(data, direct_effects, vars = c("y1", "y2"), ...) {
  quietly(lta(data, vars, "id", n_profiles = 2, time = "time",
              direct_effects = direct_effects, n_starts = 2, seed = 1, ...))
}

test_that("the LRT takes direct-effect restrictions and holds their covariates (2, 8)", {
  none <- direct_fit(review_panel, character())
  one <- direct_fit(review_panel, "y1 ~ z")
  two <- direct_fit(review_panel, "y1 ~ z + w")
  varying <- direct_fit(review_panel, list("y1 ~ z" = "varying"))
  df_of <- function(null, alternative) {
    as.data.frame(compare_models(null, alternative, test = "lrt"))$lr_df[2L]
  }
  expect_identical(df_of(none, one), 1L)
  expect_identical(df_of(one, two), 1L)
  expect_identical(df_of(one, varying), 1L)
  expect_identical(df_of(none, varying), 2L)
  # not nested: another effect, or a varying effect in a shared one
  other <- direct_fit(review_panel, "y1 ~ w")
  expect_error(compare_models(one, other, test = "lrt"), class = "latents_bad_nesting")
  expect_error(compare_models(varying, two, test = "lrt"), class = "latents_bad_nesting")
  # the first direct effect on a categorical or a count indicator
  with_item <- direct_fit(review_panel, "u ~ z", c("y1", "u"), categorical = "u")
  without_item <- direct_fit(review_panel, character(), c("y1", "u"), categorical = "u")
  expect_identical(df_of(without_item, with_item), 2L)
  # the same effect on other values of z is another model
  shuffled <- transform(review_panel, z = rev(z))
  moved <- direct_fit(shuffled, "y1 ~ z + w")
  expect_false(.lta_lrt_designs_nested(one, moved))
  expect_error(compare_models(one, moved, test = "lrt"), class = "latents_bad_nesting")
})

test_that("a refit carries group covariates and direct effects (3)", {
  direct <- direct_fit(review_panel, "c1 ~ z", c("y2", "c1"), count = "c1")
  refit <- quietly(.lta_refit(direct, review_panel, n_starts = 1L))
  expect_true(.lta_has_direct(refit))
  expect_equal(get_results(refit, "direct_effects")$estimate,
               get_results(direct, "direct_effects")$estimate, tolerance = 1e-4)
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(direct)), tolerance = 1e-6)
  # the data check reads the covariate of a count model's direct effect
  expect_error(.lta_check_data(direct, transform(review_panel, z = rev(z))),
               class = "latents_bad_inference_data")
  expect_no_error(.lta_check_data(direct, review_panel))
  mixture <- mixture_fit(review_mixture, "x")
  again <- quietly(.lta_refit(mixture, review_mixture, n_starts = 3L))
  expect_identical(dim(again$group_coefficients), dim(mixture$group_coefficients))
  expect_equal(as.numeric(logLik(again)), as.numeric(logLik(mixture)), tolerance = 1e-6)
})

test_that("group-class logits are rebased when the classes are reordered (3)", {
  estimates <- c("group.group_class_2.group_class_1.(Intercept)" = 0.4,
                 "group.group_class_3.group_class_1.(Intercept)" = -1,
                 "group.group_class_2.group_class_1.x.raw" = 2,
                 "group.group_class_3.group_class_1.x.raw" = 0.5)
  classes <- paste0("group_class_", 1:3)
  expect_identical(.lta_rebase_group_logits(estimates, 1:3, classes)[names(estimates)],
                   estimates)
  # new class 1 is old class 2: every logit is taken against old class 2
  swapped <- .lta_rebase_group_logits(estimates, c(2L, 1L, 3L), classes)
  expect_equal(swapped[names(estimates)], c(-0.4, -1.4, -2, -1.5), ignore_attr = TRUE)
  # the class probabilities are those of the old classes, reordered
  probabilities <- function(logits, x) {
    eta <- c(0, logits[1:2] + logits[3:4] * x)
    exp(eta) / sum(exp(eta))
  }
  expect_equal(probabilities(swapped[names(estimates)], 0.7),
               probabilities(estimates, 0.7)[c(2L, 1L, 3L)], tolerance = 1e-12,
               ignore_attr = TRUE)
})

test_that("the case bootstrap reports the group-class logits (3)", {
  fit <- mixture_fit(review_mixture, "x")
  drawn <- quietly(parameter_inference(fit, data = review_mixture, method = "bootstrap",
                                       iter = 6, n_starts = 2, seed = 1))
  table <- as.data.frame(drawn)
  group <- table[table$block == "group", ]
  expect_identical(group$term, c("(Intercept)", "x"))
  expect_identical(group$to, rep("group_class_2", 2L))
  expect_equal(group$estimate, unname(fit$group_coefficients[, 1L]), tolerance = 1e-12)
  expect_true(all(is.finite(group$standard_error) & group$standard_error > 0))
  # every replicate lies on the original's side of the label swap: the slope
  # keeps the sign of an effect four standard errors from zero only if the
  # swapped replicates were rebased
  wald <- as.data.frame(parameter_inference(fit))
  slope <- wald[wald$block == "group" & wald$term == "x", ]
  replicates <- attr(drawn, "replicates")
  expect_identical(nrow(replicates), 6L)
  expect_lt(max(abs(replicates[, ncol(replicates)] - slope$estimate)),
            8 * slope$standard_error)
})

test_that("inference takes the training frame of every new option (9)", {
  expect_no_error(parameter_inference(direct_fit(review_panel, "y1 ~ z"),
                                      data = review_panel))
  expect_no_error(parameter_inference(
    direct_fit(review_panel, "u ~ z", c("y1", "u"), categorical = "u"),
    data = review_panel))
  mixture <- mixture_fit(review_mixture, "x")
  expect_no_error(parameter_inference(mixture, data = review_mixture))
  # and still refuses a frame with other covariate values
  expect_error(parameter_inference(mixture, data = transform(review_mixture, x = -x)),
               class = "latents_bad_inference_data")
  expect_error(parameter_inference(direct_fit(review_panel, "y1 ~ z"),
                                   data = transform(review_panel, z = rev(z))),
               class = "latents_bad_inference_data")
  # a group covariate that now changes within a unit is not the fit's data
  expect_error(parameter_inference(
    mixture, data = transform(review_mixture, x = x + time)),
    class = "latents_bad_inference_data")
  # nor is one that no longer varies
  expect_error(parameter_inference(mixture, data = transform(review_mixture, x = 1)),
               class = "latents_bad_inference_data")
})

partial_fit <- function(data, vars, items, ...) {
  quietly(lta(data, vars, "id", n_profiles = 2, time = "time",
              measurement = list(occasion = items), n_starts = 2, seed = 1, ...))
}

test_that("a partial-invariance fit presents its own indicators (5)", {
  vars <- c("y1", "y2", "y3")
  invariant <- quietly(lta(review_panel, vars, "id", n_profiles = 2, time = "time",
                           n_starts = 2, seed = 1))
  partial <- partial_fit(review_panel, vars, "y2")
  by_occasion <- quietly(lta(review_panel, vars, "id", n_profiles = 2, time = "time",
                             measurement = "occasion", n_starts = 2, seed = 1))
  compared <- as.data.frame(compare_models(invariant, partial, by_occasion, test = "lrt"))
  # y2 has two means and two variances afresh at each of three occasions;
  # y1 and y3 follow under occasion-specific measurement
  expect_identical(compared$lr_df, c(NA, 8L, 16L))
  expect_true(all(compared$lr_statistic[-1L] > 0))
  expect_identical(.lta_arguments(partial)$missing, "error")
  expect_identical(.lta_arguments(partial)$min_variance,
                   .lta_arguments(invariant)$min_variance)
  wald <- parameter_inference(partial, data = review_panel)
  expect_s3_class(wald, "data.frame")
  expect_error(parameter_inference(partial, data = transform(review_panel, y2 = y2 + 1)),
               class = "latents_bad_inference_data")
  # a categorical item: the saved arguments are the caller's
  item <- partial_fit(review_panel, c("y1", "y3", "u"), "u", categorical = "u")
  expect_identical(item$arguments$vars, c("y1", "y3", "u"))
  expect_identical(item$arguments$categorical, "u")
  refit <- quietly(.lta_refit(item, review_panel, n_starts = 2L))
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(item)), tolerance = 1e-6)
  expect_no_error(parameter_inference(item, data = review_panel))
  item_invariant <- quietly(lta(review_panel, c("y1", "y3", "u"), "id", n_profiles = 2,
                                time = "time", categorical = "u", n_starts = 2, seed = 1))
  with_item <- as.data.frame(compare_models(item_invariant, item, test = "lrt"))
  expect_identical(with_item$lr_df, c(NA, 8L))
  drawn <- quietly(parameter_inference(item, data = review_panel, method = "bootstrap",
                                       iter = 3, n_starts = 1, seed = 1))
  expect_identical(attr(drawn, "n_valid"), 3L)
})

test_that("an occasion-specific item keeps its categories at every occasion (7)", {
  vars <- c("y1", "y3", "u")
  # nobody answers "c" at occasion 2
  sparse <- transform(review_panel, u = ifelse(time == 2L & u == "c", "b", u))
  fit <- partial_fit(sparse, vars, "u", categorical = "u")
  expect_identical(unname(fit$n_categories), rep(3L, 3L))
  expect_identical(unname(fit$categorical_levels), rep(list(c("a", "b", "c")), 3L))
  whole <- partial_fit(review_panel, vars, "u", categorical = "u")
  expect_identical(fit$n_parameters, whole$n_parameters)
  responses <- get_results(fit, "responses")
  absent <- responses[responses$occasion == 2L & responses$category == "c", ]
  expect_identical(nrow(absent), 2L)
  expect_lt(max(absent$probability), 1e-8)
  # a probability at its floor is a boundary, as under measurement = "occasion"
  expect_true(.latents_boundary_active(fit))
  expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  # one category observed at an occasion is fitted, not refused
  single <- transform(review_panel, u = ifelse(time == 2L, "b", u))
  one <- partial_fit(single, vars, "u", categorical = "u")
  expect_identical(unname(one$n_categories), rep(3L, 3L))
  # a value outside declared categories is refused, not read as missing
  expect_error(.latents_declare_levels(c("a", "d"), c("a", "b"), "u"),
               class = "latents_bad_categorical")
  expect_identical(
    as.integer(.latents_declare_levels(c("a", "d"), c("a", "b"), "u", c(TRUE, FALSE))),
    c(1L, NA))
})

test_that("a bootstrap refit keeps the states of a perfect-measurement chain (11)", {
  panel <- review_states(40L, 3L, c(0.5, 0.5), matrix(c(0.8, 0.2, 0.2, 0.8), 2L), seed = 7)
  # a third state, seen twice
  panel$state[panel$id == 5 & panel$time == 2] <- 3L
  panel$state[panel$id == 9 & panel$time == 3] <- 3L
  fit <- function(transitions) {
    quietly(lta(panel, "state", "id", n_profiles = 3, time = "time",
                measurement = "perfect", transitions = transitions, n_starts = 1, seed = 1))
  }
  null <- fit("homogeneous")
  # a panel without the rare state is refitted on all three
  two_states <- transform(panel, state = ifelse(state == 3L, 1L, state))
  refit <- quietly(.lta_refit(null, two_states, n_starts = 1L))
  expect_identical(refit$n_profiles, 3L)
  expect_identical(refit$categorical_levels[[1L]], c("1", "2", "3"))
  test <- quietly(bootstrap_lrt(null, fit("occasion"), data = panel, iter = 12, seed = 1),
                  c(.multilpa_expected_warnings, "latents_failed_replicates"))
  expect_identical(test$n_invalid, 0L)
  expect_true(all(is.na(test$replicates$error)))
})

test_that("an occasion-specific direct effect needs a covariate that varies there (10)", {
  flat <- transform(review_panel, z = ifelse(time == 2L, 0, z))
  # one effect for all occasions is identified by the other two
  shared <- direct_fit(flat, "y1 ~ z")
  expect_identical(nrow(get_results(shared, "direct_effects")), 1L)
  expect_error(direct_fit(flat, "y1 ~ z", measurement = "occasion"),
               class = "latents_not_identified")
  expect_error(direct_fit(flat, "u ~ z", c("y1", "u"), categorical = "u",
                          measurement = "occasion"),
               class = "latents_not_identified")
  expect_error(direct_fit(flat, "c1 ~ z", c("y2", "c1"), count = "c1",
                          measurement = "occasion"),
               class = "latents_not_identified")
  # collinear at one occasion only
  aliased <- transform(review_panel, w = ifelse(time == 3L, 2 * z + 1, w))
  expect_error(direct_fit(aliased, "y1 ~ z + w", measurement = "occasion"),
               class = "latents_not_identified")
  # the regular case: one effect per occasion, each counted
  free <- direct_fit(review_panel, "y1 ~ z", measurement = "occasion")
  effects <- get_results(free, "direct_effects")
  expect_identical(effects$occasion, 1:3)
  expect_equal(effects$estimate, rep(0.6, 3L), tolerance = 0.35)
  without <- direct_fit(review_panel, character(), measurement = "occasion")
  expect_identical(free$n_parameters, without$n_parameters + 3L)
})

test_that("a covariate of the group classes identifies them on two occasions (14)", {
  # Two chains on two occasions; the chain depends on a continuous x.
  # Without x the mixture is one distribution on four cells and not
  # identified; with it the classes are the ends of the logistic curve the
  # membership probabilities trace.
  persistent <- matrix(c(0.9, 0.1, 0.1, 0.9), 2L, byrow = TRUE)
  volatile <- matrix(c(0.3, 0.7, 0.6, 0.4), 2L, byrow = TRUE)
  panel <- review_seed(1, do.call(rbind, lapply(seq_len(8000), function(i) {
    x <- stats::rnorm(1L)
    second <- stats::runif(1L) < stats::plogis(-0.3 + 1.5 * x)
    data.frame(id = i, time = 1:2, x = x,
               state = review_chain(2L, if (second) c(0.3, 0.7) else c(0.7, 0.3),
                                    if (second) volatile else persistent))
  })))
  expect_error(lta(panel, "state", "id", n_profiles = 2, time = "time",
                   measurement = "perfect", n_group_classes = 2, n_starts = 1, seed = 1),
               class = "latents_unidentified")
  # two covariate values cannot place two classes and two logits
  expect_error(lta(transform(panel, x = as.numeric(x > 0)), "state", "id", n_profiles = 2,
                   time = "time", measurement = "perfect", n_group_classes = 2,
                   group_covariates = "x", n_starts = 1, seed = 1),
               class = "latents_unidentified")
  fit <- lta(panel, "state", "id", n_profiles = 2, time = "time",
             measurement = "perfect", n_group_classes = 2, group_covariates = "x",
             n_starts = 2, seed = 1)
  expect_true(fit$converged)
  expect_false(fit$boundary)
  expect_identical(fit$n_best_replicated, 2L)
  # a positive definite information: the parameters are locally identified
  wald <- as.data.frame(parameter_inference(fit))
  expect_true(all(is.finite(wald$standard_error)))
  # the second class is the volatile one (its slope on x is positive)
  truth <- c(log(0.1 / 0.9), log(0.1 / 0.9), log(0.7 / 0.3), log(0.6 / 0.4),
             log(0.7 / 0.3), log(0.3 / 0.7), -0.3, 1.5)
  expect_gt(wald$estimate[wald$term == "x"], 0)
  expect_lt(max(abs(wald$estimate - truth) / wald$standard_error), 3)
  expect_equal(wald$estimate, truth, tolerance = 0.3)
})

test_that("the profile plot of a partial-invariance fit shows each indicator once (16)", {
  skip_if_not_installed("ggplot2")
  fit <- partial_fit(review_panel, c("y1", "y2", "y3"), "y2")
  drawn <- plot(fit, what = "profiles")
  expect_s3_class(drawn, "ggplot")
  expect_identical(levels(drawn$data$indicator), c("y1", "y2", "y3"))
  expect_identical(levels(drawn$data$panel), paste("Occasion", 1:3))
  expect_identical(nrow(drawn$data), 3L * 3L * 2L)
  # the invariant indicators repeat down the panels, the occasion-specific
  # one takes its occasion's means
  profiles <- get_results(fit, "profiles")
  by_panel <- function(indicator) {
    rows <- drawn$data[drawn$data$indicator == indicator, ]
    rows[order(rows$panel, rows$profile), ]
  }
  expect_equal(by_panel("y1")$mean,
               rep(profiles$mean[profiles$indicator == "y1"], 3L), tolerance = 1e-12)
  afresh <- profiles[profiles$indicator == "y2", ]
  afresh <- afresh[order(afresh$occasion, afresh$profile), ]
  expect_equal(by_panel("y2")$mean, afresh$mean, tolerance = 1e-12)
  # profiles are told apart by colour and by marker shape
  built <- ggplot2::ggplot_build(drawn)
  points <- built$data[[2L]]
  expect_identical(length(unique(points$shape)), 2L)
  expect_true(all(unique(points$fill) %in%
                    c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                      "#D55E00", "#CC79A7", "#999999", "#000000")))
  expect_identical(nrow(built$layout$layout), 3L)
  # an occasion-specific categorical item is named once among those not drawn
  item <- partial_fit(review_panel, c("y1", "y3", "u"), "u", categorical = "u")
  item_plot <- plot(item, what = "profiles")
  expect_identical(levels(item_plot$data$indicator), c("y1", "y3"))
  expect_match(item_plot$labels$caption, "categorical u (", fixed = TRUE)
  expect_no_match(item_plot$labels$caption, "occasion_", fixed = TRUE)
})
