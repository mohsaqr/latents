# Regression tests for the review of lta() with group classes of clusters
# acting on part of the logits (`cluster`, `n_group_classes`, a `constraints`
# table of logits; R/lta-group-constraints.R). Each test failed on the code
# it was written against.
skip_on_cran()

# A two-level panel: clusters (of the sizes in `n_per`) have a class, persons
# a two-state chain whose logits depend on the class and on `x`.
ltag_panel <- function(n_clusters = 40L, n_per = 6L, n_occasions = 3L, seed = 1L) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  n_per <- rep_len(n_per, n_clusters)
  class <- rep(sample.int(2L, n_clusters, replace = TRUE, prob = c(0.45, 0.55)), n_per)
  n <- length(class)
  x <- stats::rnorm(n)
  w <- rep(stats::rnorm(n_clusters), n_per)
  state <- matrix(NA_integer_, n, n_occasions)
  state[, 1L] <- 2L - (stats::runif(n) < stats::plogis(c(0.2, -1.4)[class] - 0.6 * x))
  # Simulation only: each occasion's state depends on the one before it.
  for (t in seq_len(n_occasions)[-1L]) {
    to_one <- stats::plogis(ifelse(state[, t - 1L] == 1L, c(0.4, 1.6)[class],
                                   c(-0.3, -1.8)[class]) - 0.8 * x)
    state[, t] <- 2L - (stats::runif(n) < to_one)
  }
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(t) {
    items <- matrix(as.integer(stats::runif(n * 3L) < c(0.85, 0.15)[state[, t]]), n, 3L,
                    dimnames = list(NULL, paste0("u", 1:3)))
    data.frame(items, x = x, w = w, clus = rep(seq_len(n_clusters), n_per),
               person = seq_len(n), time = t)
  }))
  long[order(long$person, long$time), ]
}

# States observed without error; state 3 is entered at the last occasion
# only, so no move leaves it in any group class.
ltag_states <- function(n = 300L, n_occasions = 4L, seed = 2L) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  class <- sample.int(2L, n, replace = TRUE)
  state <- matrix(NA_integer_, n, n_occasions)
  state[, 1L] <- 1L + (stats::runif(n) < c(0.3, 0.7)[class])
  # Simulation only: each occasion's state depends on the one before it.
  for (t in seq_len(n_occasions)[-1L]) {
    move <- stats::runif(n) > c(0.9, 0.55)[class]
    state[, t] <- ifelse(move, 3L - state[, t - 1L], state[, t - 1L])
  }
  state[, n_occasions] <- ifelse(stats::runif(n) < 0.25, 3L, state[, n_occasions])
  data.frame(id = rep(seq_len(n), each = n_occasions), time = rep(seq_len(n_occasions), n),
             state = factor(as.vector(t(state)), levels = 1:3))
}

ltag_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"))
}
ltag_items <- paste0("u", 1:3)
ltag_fit <- function(data, ..., n_group_classes = 2L, n_starts = 4L) {
  ltag_quiet(lta(data, ltag_items, "person", 2L, "time", n_group_classes = n_group_classes,
                 categorical = ltag_items, n_starts = n_starts, seed = 1L, ...))
}
ltag_one_class_each <- function(drawn) {
  all(tapply(drawn$true_group_class, drawn$clus, function(v) length(unique(v))) == 1L)
}

panel_40 <- ltag_panel()
clustered <- ltag_fit(panel_40, cluster = "clus")
with_w <- ltag_fit(panel_40, cluster = "clus", group_covariates = "w")

test_that("simulate() of another size draws whole clusters, one class each (H1)", {
  drawn <- simulate(clustered, n = 100L, seed = 4L)
  # 100 clusters, more than the 40 fitted: each with its six persons and
  # three occasions, a person in one cluster, a cluster in one class.
  expect_identical(length(unique(drawn$clus)), 100L)
  expect_identical(nrow(drawn), 100L * 6L * 3L)
  expect_true(ltag_one_class_each(drawn))
  expect_true(all(tapply(drawn$clus, drawn$person, function(v) length(unique(v))) == 1L))
  expect_true(all(table(unique(drawn[c("clus", "person")])$clus) == 6L))
  expect_true(all(table(drawn$person) == 3L))
  expect_gt(length(unique(drawn$true_group_class)), 1L)
  # Fewer clusters than fitted, and several data sets.
  small <- simulate(clustered, nsim = 2L, n = 15L, seed = 5L)
  expect_identical(as.vector(table(small$sim)), rep(15L * 6L * 3L, 2L))
  expect_true(all(vapply(split(small, small$sim), ltag_one_class_each, logical(1))))
  # The draw can be refitted as the clustered model it came from.
  refit <- ltag_fit(drawn, cluster = "clus", n_starts = 2L)
  expect_identical(refit$n_clusters, 100L)
})

test_that("monte_carlo() refits clustered data sets of whole clusters (H1)", {
  study <- ltag_quiet(monte_carlo(clustered, n = 50L, reps = 2L, seed = 1L))
  fits <- get_candidates(study)
  expect_identical(nrow(fits), 2L)
  expect_true(all(fits$fitted))
  expect_true(all(fits$converged))
})

test_that("one table does not mean two models with the number of group classes (H2)", {
  symmetric <- data.frame(parameter = "transition", from = c(1, 2), to = c(2, 1),
                          equal = "sym")
  # One group class: the two moves are equally likely.
  one <- ltag_fit(panel_40, n_group_classes = 1L, constraints = symmetric, n_starts = 2L)
  expect_s3_class(one, "multilpa_transitions")
  moves <- one$transition_probabilities[, , 1L]
  expect_equal(moves[1L, 2L], moves[2L, 1L], tolerance = 1e-8)
  # Group classes: refused, with both ways of stating it.
  expect_error(ltag_fit(panel_40, constraints = symmetric),
               class = "latents_bad_constraints")
  # Each logit equal across the classes, under names of its own: no symmetry.
  across <- ltag_fit(panel_40, constraints = transform(symmetric, equal = c("a", "b")))
  logits <- across$transition_coefficients[1L, 1L, , ]
  expect_equal(logits[, 1L], logits[, 2L], tolerance = 1e-10)
  expect_gt(abs(logits[1L, 1L] - logits[2L, 1L]), 1e-3)
  expect_identical(across$n_parameters, clustered$n_parameters - 2L)
})

test_that("equalities that make two group classes one are refused (M1)", {
  all_tied <- data.frame(parameter = c("initial", "transition"), equal = "classes")
  expect_error(ltag_fit(panel_40, cluster = "clus", constraints = all_tied),
               class = "latents_unidentified")
  expect_error(ltag_fit(panel_40, constraints = all_tied), class = "latents_bad_constraints")
  # Three classes of which two share every logit.
  two_of_three <- data.frame(parameter = rep(c("initial", "transition"), each = 2L),
                             group_class = c(2, 3, 2, 3), equal = rep(c("a", "b"), each = 2L))
  expect_error(ltag_fit(panel_40, n_group_classes = 3L, constraints = two_of_three),
               class = "latents_unidentified")
  # The check itself: classes differ when one logit is left free.
  map <- .lta_tie_map(.lta_logit_constraint_table(
    data.frame(parameter = "transition", equal = "a"), 2L, 2L, "(Intercept)", "(Intercept)"),
    2L, 2L, "(Intercept)", "(Intercept)")
  expect_null(.lta_check_ties_identified(map, 2L, 2L, 1L))
  expect_identical(qr(map)$rank, ncol(map))
})

test_that("a basis that loses a free logit to rounding is refused (L4)", {
  shifted <- transform(panel_40, x = 1e9 + x)
  expect_error(ltag_fit(shifted, transition_covariates = "x", n_starts = 1L,
                        constraints = data.frame(parameter = "transition", term = "x",
                                                 equal = "a")),
               class = "latents_bad_data")
})

test_that("flat logits of empty origins are fixed and not counted under equalities (M2)", {
  states <- ltag_states()
  fit_states <- function(...) {
    ltag_quiet(lta(states, "state", "id", n_profiles = 3L, time = "time",
                   measurement = "perfect", n_group_classes = 2L, n_starts = 3L,
                   seed = 1L, ...))
  }
  untied <- fit_states()
  # Profile 3 is left by no one: 2 logits in each of 2 classes are flat.
  expect_identical(sum(untied$empty_transition_rows), 2L)
  expect_identical(untied$n_parameters, 17L - 4L)
  tied <- fit_states(constraints = data.frame(parameter = "initial", equal = "a"))
  # The initial logits count once (2 fewer); the flat logits as without ties.
  expect_identical(tied$n_parameters, untied$n_parameters - 2L)
  expect_equal(tied$aic, -2 * tied$log_likelihood + 2 * tied$n_parameters)
  expect_identical(unname(tied$empty_transition_rows), unname(untied$empty_transition_rows))
  expect_true(all(tied$transition_coefficients[, , 3L, ] == 0))
  moves <- get_results(tied, "transitions")
  expect_identical(moves$estimated, moves$from != "profile_3")
  expect_warning(
    withCallingHandlers(
      lta(states, "state", "id", n_profiles = 3L, time = "time", measurement = "perfect",
          n_group_classes = 2L, n_starts = 1L, seed = 1L,
          constraints = data.frame(parameter = "initial", equal = "a")),
      warning = function(w) {
        if (!inherits(w, "latents_empty_transition_row")) invokeRestart("muffleWarning")
      }),
    class = "latents_empty_transition_row")
  # Held equal across classes that are both empty: flat, one logit each.
  both <- fit_states(constraints = data.frame(parameter = "transition", from = 3,
                                              equal = "a"))
  expect_identical(both$n_parameters, untied$n_parameters)
  expect_true(all(both$transition_coefficients[, , 3L, ] == 0))
  # The flat logits, and only they, are no coordinates of the inference.
  identified <- .lta_identified_coordinates(tied)
  expect_identical(!identified, grepl("profile_3->", .lta_names(tied), fixed = TRUE))
})

test_that("a logit of an empty origin held equal to an occupied one is estimated (M2)", {
  terms <- "(Intercept)"
  table <- .lta_logit_constraint_table(data.frame(parameter = "transition", equal = "a"),
                                       2L, 2L, terms, terms)
  map <- .lta_tie_map(table, 2L, 2L, terms, terms)
  empty <- matrix(c(FALSE, TRUE, FALSE, FALSE), 2L, 2L)
  # Origin 2 is empty in class 1 only: its logit is class 2's.
  flat <- .lta_ties_flat(map, empty, 2L, 2L, 1L, 1L)
  expect_false(any(flat$columns))
  expect_false(any(flat$origins))
  # Empty in both classes: the one shared logit is flat.
  empty[2L, 2L] <- TRUE
  flat <- .lta_ties_flat(map, empty, 2L, 2L, 1L, 1L)
  expect_identical(sum(flat$columns), 1L)
  expect_identical(sum(flat$logits), 2L)
  expect_identical(unname(flat$origins), unname(empty))
  # Without ties every logit of an empty origin is flat.
  free <- .lta_ties_flat(diag(nrow(map)), empty, 2L, 2L, 1L, 1L)
  expect_identical(sum(free$columns), 2L)
})

test_that("one group class takes `cluster`: clustered robust errors only (M3)", {
  general <- function(...) {
    ltag_fit(panel_40, n_group_classes = 1L, initial_covariates = "x", n_starts = 2L, ...)
  }
  plain <- general()
  by_cluster <- general(cluster = "clus")
  by_person <- general(cluster = "person")
  expect_equal(by_cluster$log_likelihood, plain$log_likelihood, tolerance = 1e-9)
  expect_equal(coef(by_cluster), coef(plain), tolerance = 1e-6)
  expect_identical(by_cluster$n_parameters, plain$n_parameters)
  expect_equal(by_cluster$bic, plain$bic, tolerance = 1e-9)
  expect_equal(vcov(by_cluster, type = "observed"), vcov(plain, type = "observed"),
               tolerance = 1e-5)
  # Clusters of one person are the persons.
  expect_equal(vcov(by_person, type = "robust"), vcov(plain, type = "robust"),
               tolerance = 1e-5)
  # The sandwich of the clusters' summed scores, written out.
  scores <- .lta_inference(plain, "observed")$group_scores
  cluster_of_person <- panel_40$clus[match(plain$group_ids, panel_40$person)]
  bread <- vcov(plain, type = "observed")
  meat <- crossprod(rowsum(scores, cluster_of_person))
  expected <- bread %*% meat %*% bread * 40 / 39
  expect_equal(unname(vcov(by_cluster, type = "robust")), unname(expected), tolerance = 1e-5)
  expect_gt(max(abs(vcov(by_cluster, type = "robust") - vcov(plain, type = "robust"))), 1e-6)
})

test_that("the number of cluster-level classes can be tested and enumerated (M3)", {
  one <- ltag_fit(panel_40, n_group_classes = 1L, cluster = "clus", n_starts = 2L)
  test <- ltag_quiet(bootstrap_lrt(one, clustered, data = panel_40, iter = 3L,
                                   n_starts = 2L, seed = 1L))
  result <- as.data.frame(test)
  expect_identical(c(result$null_group_classes, result$alternative_group_classes), c(1L, 2L))
  expect_equal(result$statistic, 2 * (clustered$log_likelihood - one$log_likelihood),
               tolerance = 1e-8)
  expect_identical(result$n_valid + result$n_invalid, 3L)
  grid <- ltag_quiet(enumerate_classes(panel_40, ltag_items, "person", n_profiles = 2L,
                                       n_group_classes = 1:2, time = "time",
                                       categorical = ltag_items, cluster = "clus",
                                       n_starts = 2L, seed = 1L))
  rows <- as.data.frame(grid)
  expect_true(all(is.na(rows$error)))
  expect_equal(rows$log_likelihood[rows$n_group_classes == 1L], one$log_likelihood,
               tolerance = 1e-6)
})

test_that("one table of logits serves one and several group classes (M3)", {
  table <- data.frame(parameter = c("initial", "destination"), term = "x", equal = "classes")
  with_x <- function(...) {
    ltag_fit(panel_40, cluster = "clus", initial_covariates = "x",
             transition_covariates = "x", ...)
  }
  one <- with_x(n_group_classes = 1L, constraints = table, n_starts = 2L)
  two <- with_x(constraints = table)
  free <- with_x(n_group_classes = 1L, n_starts = 2L)
  # One class: the equality across classes says nothing, the destination
  # effect takes one of the two slopes.
  expect_identical(one$n_parameters, free$n_parameters - 1L)
  slopes <- one$transition_coefficients["x", 1L, , 1L]
  expect_equal(slopes[[1L]], -slopes[[2L]], tolerance = 1e-10)
  expect_true(.lta_nested(one, two))
  # A one-class model with a slope from each origin is not inside the
  # destination effect of the two-class model.
  expect_false(.lta_nested(free, two))
  expect_false(.lta_nested(two, one))
})

test_that("simulate() and bootstrap_lrt() take cluster-level group covariates (M4)", {
  drawn <- simulate(with_w, seed = 2L)
  expect_true(ltag_one_class_each(drawn))
  expect_identical(drawn$w, panel_40$w)
  # The class follows the cluster's own probability: over many draws the
  # share of class 2 rises with w as the fitted logit says.
  many <- simulate(with_w, nsim = 200L, seed = 3L)
  drawn_share <- tapply(many$true_group_class == 2L, many$clus, mean)
  cluster_w <- panel_40$w[match(names(drawn_share), panel_40$clus)]
  fitted_share <- stats::plogis(as.vector(cbind(1, cluster_w) %*% with_w$group_coefficients))
  expect_lt(max(abs(drawn_share - fitted_share)), 4 * 0.5 / sqrt(200))
  test <- ltag_quiet(bootstrap_lrt(clustered, with_w, data = panel_40, iter = 2L,
                                   n_starts = 2L, seed = 1L))
  expect_equal(as.data.frame(test)$statistic,
               2 * (with_w$log_likelihood - clustered$log_likelihood), tolerance = 1e-8)
  # Without clusters the covariates of the class are still not simulated.
  unclustered <- ltag_fit(panel_40, group_covariates = "w")
  expect_error(simulate(unclustered), class = "latents_unsupported_bootstrap")
})

test_that("one cluster of two does not switch off the short-panel check (M6)", {
  short <- ltag_panel(n_clusters = 200L, n_per = c(2L, rep(1L, 199L)), n_occasions = 2L,
                      seed = 3L)
  expect_error(ltag_fit(short, n_starts = 1L), class = "latents_unidentified")
  expect_error(ltag_fit(short, cluster = "clus", n_starts = 1L),
               class = "latents_unidentified")
  # Half of the units in clusters of two: still refused; most of them: fitted.
  half <- ltag_panel(n_clusters = 150L, n_per = rep(c(2L, 1L, 1L), 50L), n_occasions = 2L,
                     seed = 3L)
  expect_error(ltag_fit(half, cluster = "clus", n_starts = 1L),
               class = "latents_unidentified")
  most <- ltag_panel(n_clusters = 60L, n_per = c(1L, rep(6L, 59L)), n_occasions = 2L,
                     seed = 3L)
  expect_s3_class(ltag_fit(most, cluster = "clus", n_starts = 1L), "multilpa_lta")
})

test_that("the tables of group classes count clusters (L3)", {
  unequal <- ltag_panel(n_clusters = 30L, n_per = rep(c(2L, 12L), 15L), seed = 8L)
  fit <- ltag_fit(unequal, cluster = "clus", n_starts = 3L)
  classes <- get_results(fit, "group_classes")
  expect_equal(sum(classes$count), 30)
  expect_equal(classes$count / sum(classes$count), classes$weight, tolerance = 1e-6)
  entropy <- get_results(fit, "entropy")
  groups <- entropy[entropy$level == "groups", ]
  expect_identical(groups$n_units, 30L)
  posteriors <- fit$group_posteriors[match(unique(unequal$clus), unequal$clus[
    match(fit$group_ids, unequal$person)]), ]
  by_hand <- -sum(ifelse(posteriors > 0, posteriors * log(posteriors), 0))
  expect_equal(groups$entropy_sum, by_hand, tolerance = 1e-10)
  expect_equal(groups$relative_entropy, 1 - by_hand / (30 * log(2)), tolerance = 1e-10)
})

test_that("an invalid `n_group_classes` with a table is refused by class (L5)", {
  table <- data.frame(parameter = "initial", equal = "a")
  expect_error(ltag_fit(panel_40, n_group_classes = c(2, 3), constraints = table),
               class = "latents_bad_argument")
  expect_error(ltag_fit(panel_40, n_group_classes = NA, constraints = table),
               class = "latents_bad_argument")
})

test_that("verbs on clustered and tied fits work or refuse by class (L6, L7)", {
  tied <- ltag_fit(panel_40, cluster = "clus", transition_covariates = "x",
                   constraints = data.frame(parameter = "destination", term = "x",
                                            equal = "a"))
  hypothesis <- data.frame(block = "transition",
                           group_class = c("group_class_1", "group_class_2"),
                           from = "profile_1", to = "profile_2", term = "(Intercept)",
                           weight = c(1, -1))
  refusals <- list(
    latents_not_a_fit = function(fit) wald_test(fit, hypothesis),
    latents_unsupported_fit_statistic = function(fit) score_tests(fit),
    latents_unsupported_three_step = function(fit) three_step(fit, panel_40, "w"),
    latents_bad_argument = function(fit) polish(fit),
    latents_unsupported_prediction = function(fit) predict(fit, newdata = panel_40),
    latents_unsupported_decoding = function(fit) get_filtered(fit),
    latents_unsupported_bootstrap = function(fit) {
      parameter_inference(fit, data = panel_40, method = "bootstrap", iter = 2L)
    })
  invisible(lapply(names(refusals), function(class) {
    expect_error(ltag_quiet(refusals[[class]](tied)), class = class)
    expect_error(ltag_quiet(refusals[[class]](clustered)), class = class)
  }))
  # The likelihood-ratio test of nested clustered fits is the unscaled one;
  # the scaled test has no correction for a transition model.
  compared <- as.data.frame(ltag_quiet(compare_models(clustered, with_w, test = "lrt")))
  expect_equal(compared$lr_df[[2L]], 1)
  expect_equal(compared$lr_statistic[[2L]],
               2 * (with_w$log_likelihood - clustered$log_likelihood), tolerance = 1e-8)
  expect_error(ltag_quiet(compare_models(clustered, with_w, test = "scaled_lrt")),
               class = "latents_unsupported_inference")
  one <- ltag_fit(panel_40, n_group_classes = 1L, cluster = "clus", n_starts = 2L)
  expect_error(ltag_quiet(compare_models(one, clustered, test = "lrt")),
               class = "latents_bad_nesting")
})
