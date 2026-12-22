# lta(random_intercept = TRUE) with a stayer class or a second-order chain
# beside the other options: transitions per occasion, covariates of the
# initial and transition logits, measurement per occasion, direct effects,
# group classes and their covariates. The likelihood is checked against the
# model's definition (helper-lta-random-intercept-general.R: a sum over the
# classes of persons and every path of states, read from the names of the
# coefficients); the comparisons with Mplus are in
# tests/equivalence/test-lta-random-intercept-cross.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

cross_items <- c("u1", "u2", "u3")

# A panel of three binary indicators and two states: a share of the persons
# never moves, more of them with `w`; the others are of two kinds that leave
# a state at different rates, and from the third occasion on a person who
# has just moved leaves more readily. `x` moves the first state, `z`
# (changing over occasions) the moves and the first indicator, whose level
# drifts over the occasions.
cross_simulate <- function(n, n_occasions, seed) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  x <- stats::rnorm(n)
  w <- stats::rnorm(n)
  z <- matrix(stats::rnorm(n * n_occasions), n, n_occasions)
  stayer <- stats::runif(n) < stats::plogis(-1 + 0.8 * w)
  kind <- 1L + (stats::runif(n) < 0.5)
  first <- 1L + (stats::runif(n) < stats::plogis(0.6 * x))
  states <- Reduce(function(path, occasion) {
    current <- path[[occasion - 1L]]
    moved <- if (occasion > 2L) path[[occasion - 2L]] != current else FALSE
    leave <- stats::plogis(c(-1.4, 0.2)[kind] + 0.5 * z[, occasion] + 0.9 * moved)
    c(path, list(ifelse(!stayer & stats::runif(n) < leave, 3L - current, current)))
  }, seq_len(n_occasions)[-1L], init = list(first))
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    logit <- rbind(c(1.3, 1.1, 1.5), c(-1.2, -1.4, -1.0))[states[[occasion]], ] +
      outer(eta, c(0.7, 1, 0.8)) +
      cbind(0.5 * z[, occasion] + 0.3 * (occasion - 2), 0, 0)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)), n,
                        dimnames = list(NULL, cross_items))
    data.frame(id = seq_len(n), time = occasion, responses, x = x, w = w, z = z[, occasion])
  }))
  long[order(long$id, long$time), ]
}
cross_data <- cross_simulate(220L, 4L, seed = 31)

# The checks of the likelihood, the score and the tables hold wherever the
# search ends: on 220 persons a share or a probability is often at its
# boundary, which the fit says and no test below is about.
#
# The model holds every pair of these options; lta() offers a pair once it
# has been compared with another program and refuses the others by class
# (`.lta_ri_uncompared()`). The likelihood of every pair is tested here all
# the same: `cross_fit()` fits with that refusal set aside.
cross_fit <- function(..., data = cross_data) {
  testthat::local_mocked_bindings(.lta_ri_uncompared = function(...) logical(),
                                  .package = "latents")
  fit <- quietly(lta(data, vars = cross_items, id = "id", time = "time",
                     n_profiles = 2, categorical = cross_items, random_intercept = TRUE,
                     n_starts = 1, seed = 4, ...),
                 c("latents_boundary", "latents_unconverged", "latents_small_classes"))
  attr(fit, "asked") <- list(...)
  fit
}

# The log likelihood of a fit by the definition, from the fit's coefficients
# and the options it was asked with.
cross_definition <- function(fit) {
  asked <- attr(fit, "asked")
  ri_general_loglik(
    coef(fit), cross_data, cross_items, 2L,
    transitions = asked$transitions %||% "homogeneous",
    initial_covariates = asked$initial_covariates %||% character(),
    transition_covariates = asked$transition_covariates %||% character(),
    group_covariates = asked$group_covariates %||% character(),
    occasion_items = if (identical(asked$measurement, "occasion")) cross_items else character(),
    direct = if (!is.null(asked$direct_effects)) {
      data.frame(indicator = "u1", covariate = "z", varying = FALSE)
    },
    n_group_classes = asked$n_group_classes %||% 1L,
    mover_stayer = isTRUE(asked$mover_stayer), order = asked$order %||% 1L)
}

# The design of a fit, rebuilt from the data and what the fit keeps of its
# patterns, and the analytic score beside central differences of the log
# likelihood on the same nodes, away from the maximum.
expect_cross_score <- function(fit) {
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  codes <- vapply(cross_items, function(item) 1 + cross_data[[item]],
                  numeric(nrow(cross_data)))
  design <- .lta_ri_design(codes, layout, fit$spec)
  first <- match(seq_len(max(fit$pattern_of_group)), fit$pattern_of_group)
  design <- .lta_ri_take(design, design$pattern_of_group[first])
  design$weights <- fit$pattern_weights
  design$chain <- fit$chain
  design$extension <- fit$extension_design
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

# What every fit's tables must hold whatever the options.
expect_cross_tables <- function(fit) {
  tables <- get_results(fit, "all")
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  initial <- tables$initial
  by_class <- if ("group_class" %in% names(initial)) initial$group_class else {
    rep("1", nrow(initial))
  }
  expect_equal(as.vector(tapply(initial$probability, by_class, sum)),
               rep(1, length(unique(by_class))), tolerance = 1e-10)
  if (!is.null(tables$group_classes)) {
    expect_equal(sum(tables$group_classes$probability), 1, tolerance = 1e-10)
    expect_equal(sum(tables$group_classes$count), fit$n_groups, tolerance = 1e-6)
  }
  second <- tables$second_order_transitions
  if (!is.null(second)) {
    rows <- interaction(second[intersect(c("group_class", "occasion", "previous", "from"),
                                         names(second))], drop = TRUE)
    expect_equal(as.vector(tapply(second$probability, rows, sum)), rep(1, nlevels(rows)),
                 tolerance = 1e-10)
  }
  expect_output(print(fit), "random intercept")
  expect_s3_class(summary(fit), "summary_multilpa_ri_lta")
  drawn <- simulate(fit, nsim = 1, seed = 3)
  expect_identical(nrow(drawn), nrow(cross_data))
  expect_true(all(as.matrix(drawn[cross_items]) %in% 0:1))
}

second_plain <- cross_fit(order = 2)

test_that("second order with transitions per occasion: a set of logits per later move", {
  fit <- cross_fit(order = 2, transitions = "occasion")
  pairs <- c("profile_1.profile_1->profile_2", "profile_1.profile_2->profile_1",
             "profile_2.profile_1->profile_2", "profile_2.profile_2->profile_1")
  expect_identical(grep("^transition", names(coef(fit)), value = TRUE),
                   c("transition.occasion_2.profile_1->profile_2",
                     "transition.occasion_2.profile_2->profile_1",
                     paste0("transition2.occasion_3.", pairs),
                     paste0("transition2.occasion_4.", pairs)))
  expect_identical(fit$n_parameters, second_plain$n_parameters + 4L)
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  table <- get_results(fit, "second_order_transitions")
  expect_identical(sort(unique(table$occasion)), 3:4)
  expect_identical(nrow(table), 16L)
  # Every person makes one move into each occasion.
  expect_equal(as.vector(tapply(table$expected_count, table$occasion, sum)), c(220, 220),
               tolerance = 1e-6)
  expect_cross_tables(fit)
  # Invariant: the model contains the one whose later moves are equal.
  skip_if_not(fit$converged && second_plain$converged)
  expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(second_plain)) - 1e-6)
})

test_that("second order with covariates: slopes of the initial logit and of each move", {
  fit <- cross_fit(order = 2, initial_covariates = "x", transition_covariates = "z")
  expect_true(all(c("initial.x.profile_1", "transition.z.profile_1->profile_2",
                    "transition2.z.profile_2.profile_1->profile_2") %in% names(coef(fit))))
  # One slope of the initial logit, one per first move and one per pair.
  expect_identical(fit$n_parameters, second_plain$n_parameters + 1L + 2L + 4L)
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
  # Invariant: the fit does not depend on a covariate's unit.
  skip_if_not(fit$converged)
  rescaled <- cross_fit(order = 2, initial_covariates = "x", transition_covariates = "z",
                        data = transform(cross_data, x = 10 * x + 3))
  expect_equal(as.numeric(logLik(rescaled)), as.numeric(logLik(fit)), tolerance = 1e-6)
  expect_equal(coef(rescaled)[["initial.x.profile_1"]] * 10,
               coef(fit)[["initial.x.profile_1"]], tolerance = 1e-4)
})

test_that("a stayer class with initial covariates: the stayers have slopes of their own", {
  fit <- cross_fit(mover_stayer = TRUE, initial_covariates = "x")
  plain <- cross_fit(mover_stayer = TRUE)
  expect_identical(setdiff(names(coef(fit)), names(coef(plain))),
                   c("initial.x.profile_1", "stayer.initial.x.profile_1"))
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
  expect_identical(get_results(fit, "group_classes")$group_class, c("movers", "stayers"))
  skip_if_not(fit$converged && plain$converged)
  expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(plain)) - 1e-6)
})

test_that("a stayer class with a second-order chain", {
  fit <- cross_fit(mover_stayer = TRUE, order = 2)
  expect_identical(setdiff(names(coef(fit)), names(coef(second_plain))),
                   c("stayer.class", "stayer.initial.profile_1"))
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
})

test_that("a stayer class with measurement per occasion and with a direct effect", {
  occasion <- cross_fit(mover_stayer = TRUE, measurement = "occasion")
  expect_identical(sum(grepl("^intercept\\.occasion_", names(coef(occasion)))), 24L)
  expect_equal(as.numeric(logLik(occasion)), cross_definition(occasion), tolerance = 1e-8)
  expect_cross_score(occasion)
  expect_cross_tables(occasion)
  direct <- cross_fit(mover_stayer = TRUE, direct_effects = "u1 ~ z")
  expect_true("direct.u1.z" %in% names(coef(direct)))
  expect_equal(as.numeric(logLik(direct)), cross_definition(direct), tolerance = 1e-8)
  expect_cross_score(direct)
  expect_cross_tables(direct)
})

test_that("a stayer class beside group classes and with a covariate of the classes", {
  fit <- cross_fit(mover_stayer = TRUE, n_group_classes = 2, group_covariates = "w")
  expect_true(all(c("group.group_class_2", "group.w.group_class_2", "stayer.class",
                    "stayer.w.class", "stayer.initial.profile_1") %in% names(coef(fit))))
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
  classes <- get_results(fit, "group_classes")
  expect_identical(classes$group_class, c("1", "2", "stayers"))
  # The share of each class is the mean of its logits' probabilities.
  logits <- cbind(0, coef(fit)[["group.group_class_2"]] +
                    coef(fit)[["group.w.group_class_2"]] * cross_data$w[cross_data$time == 1],
                  coef(fit)[["stayer.class"]] +
                    coef(fit)[["stayer.w.class"]] * cross_data$w[cross_data$time == 1])
  expect_equal(classes$probability, colMeans(exp(logits) / rowSums(exp(logits))),
               tolerance = 1e-8)
  alone <- cross_fit(mover_stayer = TRUE, group_covariates = "w")
  expect_true("stayer.w.class" %in% names(coef(alone)))
  expect_equal(as.numeric(logLik(alone)), cross_definition(alone), tolerance = 1e-8)
  expect_cross_score(alone)
})

test_that("second order with measurement per occasion, a direct effect and group classes", {
  fit <- cross_fit(order = 2, measurement = "occasion", direct_effects = "u1 ~ z",
                   n_group_classes = 2, group_covariates = "w")
  expect_true(all(c("transition2.group_class_2.profile_1.profile_1->profile_2",
                    "direct.occasion_3.u1.z", "group.w.group_class_2") %in% names(coef(fit))))
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
  table <- get_results(fit, "second_order_transitions")
  expect_identical(sort(unique(as.character(table$group_class))), c("1", "2"))
})

test_that("every option together is the definition's likelihood", {
  fit <- cross_fit(order = 2, mover_stayer = TRUE, n_group_classes = 2,
                   group_covariates = "w", transitions = "occasion",
                   initial_covariates = "x", transition_covariates = "z",
                   direct_effects = "u1 ~ z", measurement = "occasion", max_iter = 5)
  expect_equal(as.numeric(logLik(fit)), cross_definition(fit), tolerance = 1e-8)
  expect_cross_score(fit)
  expect_cross_tables(fit)
})

test_that("what the combinations still do not take is refused by class", {
  # A second-order chain needs three occasions.
  expect_error(lta(cross_data[cross_data$time <= 2, ], vars = cross_items, id = "id",
                   time = "time", n_profiles = 2, categorical = cross_items,
                   random_intercept = TRUE, order = 2, transitions = "occasion", n_starts = 1),
               class = "latents_bad_transition")
  # A covariate of the classes of persons is constant within a person.
  expect_error(lta(cross_data, vars = cross_items, id = "id", time = "time", n_profiles = 2,
                   categorical = cross_items, random_intercept = TRUE, mover_stayer = TRUE,
                   group_covariates = "z", n_starts = 1), class = "latents_bad_data")
  # The pairs not yet compared with another program, each named in its message.
  refused <- function(...) {
    lta(cross_data, vars = cross_items, id = "id", time = "time", n_profiles = 2,
        categorical = cross_items, random_intercept = TRUE, n_starts = 1, ...)
  }
  pairs <- list(
    "`order = 2` with `mover_stayer = TRUE`" = list(order = 2, mover_stayer = TRUE),
    "`order = 2` with `measurement` of a part" =
      list(order = 2, measurement = list(occasion = "u1")),
    "`order = 2` with `direct_effects`" = list(order = 2, direct_effects = "u1 ~ z"),
    "`order = 2` with `n_group_classes` above 1 or `group_covariates`" =
      list(order = 2, n_group_classes = 2),
    "`mover_stayer = TRUE` with `measurement` other than" =
      list(mover_stayer = TRUE, measurement = "occasion"),
    "`mover_stayer = TRUE` with `direct_effects`" =
      list(mover_stayer = TRUE, direct_effects = "u1 ~ z"))
  named <- vapply(names(pairs), \(pair) {
    condition <- expect_error(do.call(refused, pairs[[pair]]), class = "latents_bad_argument")
    grepl(pair, conditionMessage(condition), fixed = TRUE)
  }, logical(1))
  expect_identical(unname(named), rep(TRUE, length(pairs)))
  skip_if_not_installed("tna")
  fit <- cross_fit(mover_stayer = TRUE, n_group_classes = 2, max_iter = 5)
  expect_error(get_tna(fit), class = "latents_unsupported_tna")
  expect_error(get_group_tna(fit), class = "latents_unsupported_tna")
  expect_error(get_tna(second_plain), class = "latents_unsupported_tna")
})
