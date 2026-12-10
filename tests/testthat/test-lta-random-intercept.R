# Random-intercept latent transition analysis: lta(random_intercept = TRUE).
# The likelihood is checked against a brute-force sum over state paths with
# stats::integrate(); the comparisons with Mplus, Latent GOLD and JStats are
# in equivalence/ri-lta/.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

ri_truth <- list(
  intercepts = rbind(c(-1.4, -1.0, -1.8), c(1.2, 1.5, 0.9)),
  loadings = c(0.9, 1.4, 0.6), initial = c(0.6, 0.4),
  transition = rbind(c(0.8, 0.2), c(0.3, 0.7)))
ri_items <- c("u1", "u2", "u3")

# Binary panel data from the model, long format.
ri_simulate <- function(n, n_occasions, truth, seed) {
  .latents_local_seed(seed)
  n_profiles <- nrow(truth$intercepts)
  eta <- stats::rnorm(n)
  draw <- function(probabilities) {
    1L + rowSums(stats::runif(nrow(probabilities)) >
                   t(apply(probabilities, 1L, cumsum))[, -n_profiles, drop = FALSE])
  }
  first <- draw(matrix(truth$initial, n, n_profiles, byrow = TRUE))
  states <- Reduce(function(previous, occasion) {
    draw(truth$transition[previous, , drop = FALSE])
  }, seq_len(n_occasions - 1L), accumulate = TRUE, init = first)
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    logit <- truth$intercepts[states[[occasion]], , drop = FALSE] +
      outer(eta, truth$loadings)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)),
                        n, ncol(logit), dimnames = list(NULL, ri_items))
    data.frame(id = seq_len(n), time = occasion, responses)
  }))
  long[order(long$id, long$time), ]
}

ri_design <- function(data, missing = "error", occasions = "observed",
                      items = ri_items) {
  measurement <- .multilpa_prepare_indicators(data, items, items, missing, 1e-10)
  groups <- .multilpa_prepare_groups(data$id)
  layout <- .multilpa_sequence_layout(groups$index, data$time, groups$n, occasions)
  .lta_ri_design(matrix(as.integer(measurement$codes), nrow(measurement$codes)), layout)
}

# The packed parameters of a list of true values, written out from the
# model's definition: logit intercepts by profile, loadings, initial logits
# against the last profile, transition logits against staying.
ri_theta <- function(truth, items = ri_items) {
  n_profiles <- nrow(truth$intercepts)
  moves <- unlist(lapply(seq_len(n_profiles), function(origin) {
    log(truth$transition[origin, -origin] / truth$transition[origin, origin])
  }))
  stats::setNames(
    c(as.vector(t(truth$intercepts)), truth$loadings,
      log(truth$initial[-n_profiles] / truth$initial[n_profiles]), moves),
    .lta_ri_names(n_profiles, items))
}

# One person's likelihood as a function of the intercept, times its density,
# by the model's definition: a sum over every path of states. Uses nothing of
# the package.
ri_person_integrand <- function(person, truth) {
  n_profiles <- nrow(truth$intercepts)
  responses <- as.matrix(person[order(person$time), ri_items])
  n_occasions <- nrow(responses)
  paths <- as.matrix(expand.grid(rep(list(seq_len(n_profiles)), n_occasions)))
  prior <- apply(paths, 1L, function(path) {
    truth$initial[path[1L]] *
      prod(truth$transition[cbind(path[-n_occasions], path[-1L])])
  })
  function(eta) {
    vapply(eta, function(value) {
      probability <- stats::plogis(sweep(truth$intercepts, 2L,
                                         truth$loadings * value, "+"))
      emission <- vapply(seq_len(n_occasions), function(occasion) {
        seen <- !is.na(responses[occasion, ])
        apply(probability[, seen, drop = FALSE], 1L, function(row) {
          prod(ifelse(responses[occasion, seen] == 1, row, 1 - row))
        })
      }, numeric(n_profiles))
      sum(prior * apply(paths, 1L, function(path) {
        prod(emission[cbind(path, seq_len(n_occasions))])
      })) * stats::dnorm(value)
    }, numeric(1))
  }
}

# The log likelihood by its definition, the intercept integrated by
# stats::integrate().
ri_brute_force <- function(data, truth) {
  sum(vapply(split(data, data$id), function(person) {
    log(stats::integrate(ri_person_integrand(person, truth), -10, 10,
                         rel.tol = 1e-11, subdivisions = 2000L)$value)
  }, numeric(1)))
}

ri_data <- ri_simulate(150L, 3L, ri_truth, seed = 21)
ri_fit <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
              categorical = ri_items, random_intercept = TRUE, n_starts = 3,
              seed = 4)

test_that("the likelihood equals the sum over paths integrated by integrate()", {
  small <- subset(ri_data, id <= 12)
  at <- .lta_ri_at(ri_theta(ri_truth), ri_design(small), .quadrature_rule(121L), 2L)
  expect_equal(at$log_likelihood, ri_brute_force(small, ri_truth), tolerance = 1e-9)
})

test_that("missing responses and short sequences keep the likelihood exact", {
  small <- subset(ri_data, id <= 12)
  small$u1[c(2L, 9L, 20L)] <- NA
  small$u3[c(5L, 9L)] <- NA
  small <- subset(small, !(id %in% c(3L, 7L) & time == 3L))
  at <- .lta_ri_at(ri_theta(ri_truth), ri_design(small, missing = "fiml"),
                   .quadrature_rule(121L), 2L)
  expect_equal(at$log_likelihood, ri_brute_force(small, ri_truth), tolerance = 1e-9)
  # An occasion with nothing observed is the same as an occasion left out of
  # a regular grid: both take two steps of the chain.
  gap <- subset(small, !(id == 5L & time == 2L))
  empty <- small
  empty[empty$id == 5L & empty$time == 2L, ri_items] <- NA
  expect_equal(
    .lta_ri_at(ri_theta(ri_truth), ri_design(gap, "fiml", "grid"),
               .quadrature_rule(121L), 2L)$log_likelihood,
    .lta_ri_at(ri_theta(ri_truth), ri_design(empty, "fiml"),
               .quadrature_rule(121L), 2L)$log_likelihood, tolerance = 1e-9)
})

test_that("three profiles with missing data: likelihood and score", {
  three <- list(
    intercepts = rbind(c(-1.5, -1.2, 0.4), c(0.3, 1.6, -0.8), c(1.9, -0.2, 1.1)),
    loadings = c(1.3, -0.5, 0.8), initial = c(0.5, 0.2, 0.3),
    transition = rbind(c(0.7, 0.2, 0.1), c(0.15, 0.6, 0.25), c(0.05, 0.3, 0.65)))
  small <- subset(ri_data, id <= 10)
  small$u2[c(1L, 8L, 17L, 26L)] <- NA
  small[small$id == 4L & small$time == 2L, ri_items] <- NA
  small <- subset(small, !(id == 6L & time == 3L))
  design <- ri_design(small, missing = "fiml")
  theta <- ri_theta(three)
  at <- .lta_ri_at(theta, design, .quadrature_rule(121L), 3L)
  expect_equal(at$log_likelihood, ri_brute_force(small, three), tolerance = 1e-9)
  on_grid <- function(point) {
    sum(design$weights *
          .lta_ri_evaluate(point, design, at$grid, 3L, moments = FALSE)$log_likelihood)
  }
  numeric_score <- vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-5)
    (on_grid(theta + step) - on_grid(theta - step)) / 2e-5
  }, numeric(1))
  expect_equal(unname(at$score), numeric_score, tolerance = 1e-6)
})

test_that("with every loading at zero the likelihood is that of lta()", {
  plain <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
               categorical = ri_items, n_starts = 3, seed = 4)
  theta <- .lta_ri_start(plain, ri_items, 2L, 1L)
  theta[.lta_ri_blocks(2L, 3L)$loadings] <- 0
  at <- .lta_ri_at(theta, ri_design(ri_data), .quadrature_rule(31L), 2L)
  expect_equal(at$log_likelihood, plain$log_likelihood, tolerance = 1e-8)
  expect_equal(ri_fit$baseline$log_likelihood, plain$log_likelihood, tolerance = 1e-8)
  # The model nests the one without the intercept.
  expect_gte(ri_fit$log_likelihood, plain$log_likelihood - 1e-8)
})

test_that("the analytic score is the derivative of the quadrature sum", {
  design <- ri_design(ri_data)
  theta <- ri_theta(ri_truth) + 0.1
  at <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  on_grid <- function(point) {
    sum(design$weights *
          .lta_ri_evaluate(point, design, at$grid, 2L, moments = FALSE)$log_likelihood)
  }
  numeric_score <- vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-5)
    (on_grid(theta + step) - on_grid(theta - step)) / 2e-5
  }, numeric(1))
  expect_equal(unname(at$score), numeric_score, tolerance = 1e-6)
  # Posterior state probabilities sum to one; a person makes one move fewer
  # than it has occasions.
  expect_equal(rowSums(at$evaluation$states[[2L]]), rep(1, design$n_units),
               tolerance = 1e-10)
  expect_equal(rowSums(at$evaluation$moves), rowSums(design$within) - 1,
               tolerance = 1e-10)
})

test_that("the likelihood is invariant to the sign of the loadings and to labels", {
  design <- ri_design(ri_data)
  rule <- .quadrature_rule(61L)
  theta <- ri_theta(ri_truth)
  reference <- .lta_ri_at(theta, design, rule, 2L)$log_likelihood
  flipped <- theta
  blocks <- .lta_ri_blocks(2L, 3L)
  flipped[blocks$loadings] <- -theta[blocks$loadings]
  expect_equal(.lta_ri_at(flipped, design, rule, 2L)$log_likelihood, reference,
               tolerance = 1e-9)
  relabelled <- ri_theta(list(
    intercepts = ri_truth$intercepts[2:1, ], loadings = ri_truth$loadings,
    initial = rev(ri_truth$initial), transition = ri_truth$transition[2:1, 2:1]))
  expect_equal(.lta_ri_at(relabelled, design, rule, 2L)$log_likelihood, reference,
               tolerance = 1e-9)
  # The order of the persons does not matter either.
  shuffled <- ri_data[order(-ri_data$id, ri_data$time), ]
  expect_equal(.lta_ri_at(theta, ri_design(shuffled), rule, 2L)$log_likelihood,
               reference, tolerance = 1e-9)
})

test_that("the fit is a maximum with a settled integral", {
  expect_s3_class(ri_fit, "multilpa_ri_lta")
  expect_true(ri_fit$converged)
  expect_lt(ri_fit$max_score, 1e-5)
  expect_lte(ri_fit$quadrature_error, ri_fit$quadrature_accuracy)
  expect_gt(sum(ri_fit$loadings), 0)
  expect_identical(ri_fit$n_parameters, 12L)
  expect_identical(length(coef(ri_fit)), 12L)
  expect_equal(as.numeric(logLik(ri_fit)), ri_fit$log_likelihood, tolerance = 1e-12)
  expect_identical(attr(logLik(ri_fit), "df"), 12L)
  expect_identical(nobs(ri_fit), 150L)
  expect_equal(stats::BIC(ri_fit), -2 * ri_fit$log_likelihood + 12 * log(150),
               tolerance = 1e-10)
  # Among the starts that reached the maximum the earliest is reported.
  starts <- get_results(ri_fit, "starts")
  tied <- abs(starts$log_likelihood - max(starts$log_likelihood)) <=
    1e-7 * 150 * 3 * 3
  expect_identical(ri_fit$best_start, which(tied)[1L])
  expect_identical(ri_fit$n_best_replicated, sum(tied))
  # A second run with the seed is the same fit.
  again <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
               categorical = ri_items, random_intercept = TRUE, n_starts = 3,
               seed = 4)
  expect_identical(coef(again), coef(ri_fit))
})

test_that("the observed information is the curvature of the log likelihood", {
  design <- ri_design(ri_data)
  theta <- coef(ri_fit)
  rule <- .quadrature_rule(ri_fit$n_nodes)
  # Second differences of the log likelihood with the nodes placed again at
  # every point, against the differenced score on fixed nodes.
  value <- function(point) .lta_ri_at(point, design, rule, 2L)$log_likelihood
  centre <- value(theta)
  curvature <- vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-3)
    -(value(theta + step) - 2 * centre + value(theta - step)) / 1e-6
  }, numeric(1))
  expect_equal(unname(diag(ri_fit$information)), curvature, tolerance = 1e-3)
  covariance <- vcov(ri_fit)
  expect_equal(covariance, t(covariance), tolerance = 1e-10)
  expect_true(all(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values > 0))
  # The sandwich and the outer product, from one score row per person.
  at <- .lta_ri_at(theta, design, rule, 2L)
  person_scores <- at$evaluation$unit_scores[design$pattern_of_group, , drop = FALSE]
  expect_identical(nrow(person_scores), 150L)
  meat <- crossprod(person_scores)
  sandwich <- 150 / 149 * covariance %*% meat %*% covariance
  expect_equal(unname(vcov(ri_fit, type = "robust")), unname(sandwich),
               tolerance = 1e-6)
  expect_equal(unname(vcov(ri_fit, type = "opg")), unname(solve(meat)),
               tolerance = 1e-6)
})

test_that("the starts differ in what they give to the intercept", {
  plain <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
               categorical = ri_items, n_starts = 2, seed = 4)
  .latents_local_seed(1)
  starts <- lapply(seq_len(4L), function(index) {
    .lta_ri_start(plain, ri_items, 2L, index)
  })
  loadings <- .lta_ri_blocks(2L, 3L)$loadings
  expect_equal(unname(starts[[1L]][loadings]), rep(1, 3L), tolerance = 1e-12)
  expect_equal(unname(starts[[2L]][loadings]), rep(2, 3L), tolerance = 1e-12)
  expect_true(all(starts[[3L]][loadings] > 0.3 & starts[[3L]][loadings] < 3))
  expect_true(all(starts[[4L]][loadings] > 0.3 & starts[[4L]][loadings] < 5))
  expect_identical(names(starts[[4L]]), .lta_ri_names(2L, ri_items))
  expect_false(isTRUE(all.equal(starts[[3L]], starts[[4L]])))
})

test_that("rows with nothing observed are not classified", {
  holes <- ri_data
  holes[holes$id == 5L, ri_items] <- NA
  holes[holes$id == 8L & holes$time == 2L, ri_items] <- NA
  holes$u1[c(1L, 40L, 77L)] <- NA
  fit <- lta(holes, vars = ri_items, id = "id", time = "time", n_profiles = 2,
             categorical = ri_items, random_intercept = TRUE, n_starts = 2,
             seed = 4, missing = "fiml")
  assignments <- get_results(fit, "assignments")
  empty <- holes$id == 5L | (holes$id == 8L & holes$time == 2L)
  expect_true(all(is.na(assignments$profile[empty])))
  expect_true(all(is.na(assignments$posterior_profile_1[empty])))
  expect_false(anyNA(assignments$profile[!empty]))
  intercepts <- get_results(fit, "random_intercepts")
  expect_identical(is.na(intercepts$estimate), intercepts$id == 5L)
  expect_identical(nobs(fit), 149L)
  expect_identical(get_results(fit, "entropy")$n_units, sum(!empty))
  expect_equal(sum(get_results(fit, "initial")$prevalence), 1, tolerance = 1e-10)
  expect_true(fit$converged)
  expect_lt(fit$max_score, 1e-5)
})

test_that("max_iter = 0 reports the starting values without a covariance", {
  unfitted <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
                  categorical = ri_items, random_intercept = TRUE, n_starts = 1,
                  seed = 4, max_iter = 0)
  expect_false(unfitted$converged)
  expect_identical(unfitted$newton_steps, 0L)
  expect_lte(unfitted$quadrature_error, unfitted$quadrature_accuracy)
  expect_lt(unfitted$log_likelihood, ri_fit$log_likelihood)
  expect_error(vcov(unfitted), class = "latents_boundary_fit")
  # The starting values have no information matrix, whatever its curvature
  # there, so every table shows them without standard errors.
  expect_null(unfitted$information)
  expect_true(all(is.na(get_results(unfitted, "loadings")$standard_error)))
  expect_true(all(is.na(get_results(unfitted, "transitions")$standard_error)))
  expect_s3_class(summary(unfitted), "summary_multilpa_ri_lta")
})

test_that("the tables are tidy and their probabilities sum to one", {
  transitions <- get_results(ri_fit, "transitions")
  expect_identical(as.data.frame(ri_fit), transitions)
  expect_named(transitions, c("from", "to", "probability", "standard_error",
                              "conf_low", "conf_high", "expected_count",
                              "origin_expected_count", "stable"))
  expect_equal(as.vector(tapply(transitions$probability, transitions$from, sum)),
               c(1, 1), tolerance = 1e-12)
  expect_equal(sum(transitions$expected_count), 150 * 2, tolerance = 1e-8)
  expect_true(all(transitions$conf_low < transitions$probability &
                    transitions$probability < transitions$conf_high))
  # With two profiles a transition probability is the logistic of one logit,
  # so its delta-method standard error is p (1 - p) times the logit's.
  coefficients <- get_results(ri_fit, "coefficients")
  move <- subset(transitions, from == 1 & to == 2)
  logit <- subset(coefficients, parameter == "transition.profile_1->profile_2")
  expect_equal(move$probability, stats::plogis(logit$estimate), tolerance = 1e-10)
  expect_equal(move$standard_error,
               move$probability * (1 - move$probability) * logit$standard_error,
               tolerance = 1e-6)
  initial <- get_results(ri_fit, "initial")
  expect_equal(sum(initial$probability), 1, tolerance = 1e-12)
  expect_equal(sum(initial$prevalence), 1, tolerance = 1e-10)
  responses <- get_results(ri_fit, "responses")
  expect_identical(nrow(responses), 12L)
  expect_equal(unname(tapply(responses$probability,
                             list(responses$profile, responses$indicator), sum)),
               matrix(1, 2L, 3L), tolerance = 1e-12)
  loadings <- get_results(ri_fit, "loadings")
  expect_identical(loadings$indicator, ri_items)
  expect_equal(loadings$estimate, unname(ri_fit$loadings), tolerance = 1e-12)
  posteriors <- get_results(ri_fit, "posteriors")
  expect_equal(as.vector(tapply(posteriors$posterior, posteriors$row, sum)),
               rep(1, 450L), tolerance = 1e-10)
  assignments <- get_results(ri_fit, "assignments")
  expect_identical(nrow(assignments), 450L)
  expect_identical(assignments$id, ri_data$id)
  intercepts <- get_results(ri_fit, "random_intercepts")
  expect_named(intercepts, c("id", "estimate", "standard_deviation"))
  expect_identical(nrow(intercepts), 150L)
  expect_true(all(intercepts$standard_deviation > 0 & intercepts$standard_deviation < 1))
  entropy <- get_results(ri_fit, "entropy")
  expect_true(entropy$relative_entropy > 0 && entropy$relative_entropy <= 1)
  starts <- get_results(ri_fit, "starts")
  expect_identical(nrow(starts), 3L)
  expect_identical(sum(starts$selected), 1L)
  expect_named(get_results(ri_fit, "all"), .lta_ri_tables(ri_fit))
  expect_equal(get_results(ri_fit, "fit")$lta_log_likelihood,
               ri_fit$baseline$log_likelihood, tolerance = 1e-12)
})

test_that("a person's random intercept follows the responses", {
  # More second-category responses, a higher intercept: the posterior means
  # rise with the number of them.
  intercepts <- get_results(ri_fit, "random_intercepts")
  totals <- rowsum(rowSums(ri_data[ri_items]), ri_data$id)
  expect_gt(stats::cor(intercepts$estimate, totals[as.character(intercepts$id), 1L],
                       method = "spearman"), 0.8)
})

test_that("print, summary and plot describe the fit", {
  expect_output(print(ri_fit), "random intercept: 2 profiles")
  expect_output(print(ri_fit), "Without the random intercept")
  summarised <- summary(ri_fit)
  expect_s3_class(summarised, "summary_multilpa_ri_lta")
  expect_output(print(summarised), "-- loadings")
  expect_identical(get_results(summarised, "loadings"), get_results(ri_fit, "loadings"))
  expect_identical(as.data.frame(summarised), get_results(ri_fit, "transitions"))
  robust <- summary(ri_fit, vcov_type = "robust")
  expect_false(isTRUE(all.equal(get_results(robust, "loadings")$standard_error,
                                get_results(ri_fit, "loadings")$standard_error)))
  expect_error(summary(ri_fit, nonsense = 1), class = "latents_bad_argument")
  skip_if_not_installed("ggplot2")
  drawn <- plot(ri_fit)
  expect_s3_class(drawn, "ggplot")
  expect_identical(nrow(drawn$data), 4L)
})

test_that("unsupported options and data are refused by class", {
  fit_with <- function(..., data = ri_data, vars = ri_items, categorical = ri_items) {
    lta(data, vars = vars, id = "id", time = "time", n_profiles = 2,
        categorical = categorical, random_intercept = TRUE, n_starts = 1, ...)
  }
  expect_error(fit_with(order = 2), class = "latents_bad_argument")
  expect_error(fit_with(mover_stayer = TRUE), class = "latents_bad_argument")
  expect_error(fit_with(transitions = "occasion"), class = "latents_bad_argument")
  expect_error(fit_with(measurement = "occasion"), class = "latents_bad_argument")
  expect_error(fit_with(n_group_classes = 2), class = "latents_bad_argument")
  expect_error(fit_with(search = "emEM"), class = "latents_bad_argument")
  expect_error(fit_with(acceleration = "none"), class = "latents_bad_argument")
  expect_error(
    enumerate_classes(ri_data, vars = ri_items, id = "id", time = "time",
                      n_profiles = 2:3, categorical = ri_items,
                      random_intercept = TRUE, n_starts = 2, seed = 4),
    class = "latents_bad_argument")
  expect_error(as.data.frame(ri_fit, what = "all"), class = "latents_bad_argument")
  expect_error(lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
                   categorical = ri_items, random_intercept = NA),
               class = "latents_bad_argument")
  expect_error(lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 1,
                   categorical = ri_items, random_intercept = TRUE),
               class = "latents_bad_transition")
  three <- ri_data
  three$u1[seq_len(6L)] <- 2
  expect_error(fit_with(data = three), class = "latents_bad_data")
  # One indicator at two occasions has three free response patterns for six
  # parameters.
  expect_error(fit_with(data = subset(ri_data, time <= 2), vars = "u1",
                        categorical = "u1"), class = "latents_unidentified")
  expect_error(get_results(ri_fit, "nonsense"), class = "latents_bad_argument")
  expect_error(get_results(ri_fit, "transitions", level = 2),
               class = "latents_bad_argument")
  expect_error(parameter_inference(ri_fit), class = "latents_not_a_fit")
  expect_error(plot_transitions(ri_fit), class = "latents_not_a_fit")
  expect_error(fit_with(drop_empty = FALSE), class = "latents_bad_argument")
  expect_error(fit_with(min_probability = 0.1), class = "latents_bad_argument")
})

test_that("the order of `categorical` does not move estimates between indicators", {
  turned <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
                categorical = rev(ri_items), random_intercept = TRUE, n_starts = 3,
                seed = 4)
  expect_identical(names(coef(turned)), names(coef(ri_fit)))
  expect_equal(coef(turned), coef(ri_fit), tolerance = 1e-10)
  expect_equal(get_results(turned, "responses"), get_results(ri_fit, "responses"),
               tolerance = 1e-10)
  # The loadings are those of the indicators they are named for: the item
  # with the steepest true loading (u2) has the largest estimate.
  expect_identical(names(which.max(ri_fit$loadings)), "u2")
})

test_that("a rule's error adds the patterns' errors, which cannot cancel", {
  # Steep loadings on a coarse rule: the patterns' log likelihoods move by
  # different amounts, in both directions, when the nodes are doubled.
  items <- c("u1", "u2")
  patterns <- as.matrix(expand.grid(rep(list(0:1), 6L)))[, 6:1]
  panel <- data.frame(id = rep(seq_len(64L), each = 3L),
                      time = rep(seq_len(3L), times = 64L),
                      matrix(as.vector(t(patterns)), ncol = 2L, byrow = TRUE,
                             dimnames = list(NULL, items)))
  design <- ri_design(panel, items = items)
  theta <- ri_theta(list(intercepts = rbind(c(2.2, 5.95), c(-1.87, -6.84)),
                         loadings = c(2.8, 5), initial = c(0.444, 0.556),
                         transition = rbind(c(0.515, 0.485), c(0.310, 0.690))),
                    items)
  rule <- .quadrature_rule(31L)
  at <- .lta_ri_at(theta, design, rule, 2L)
  doubled <- .lta_ri_evaluate(theta, design,
                              .quadrature_grid(at$location, .quadrature_double(rule)),
                              2L, moments = FALSE)
  change <- doubled$log_likelihood - at$evaluation$log_likelihood
  expect_equal(.lta_ri_quadrature_error(at, theta, design, rule, 2L),
               sum(abs(change)), tolerance = 1e-12)
  # Two patterns that move in opposite directions, in the numbers at which
  # their changes cancel in the total: the error is still that of both.
  up <- which.max(change)
  down <- which.min(change)
  expect_gt(change[up], 1e-6)
  expect_lt(change[down], -1e-6)
  weighted <- design
  weighted$weights <- replace(numeric(64L), c(up, down),
                              c(-change[down], change[up]))
  expect_equal(sum(weighted$weights * change), 0, tolerance = 1e-12)
  expect_equal(.lta_ri_quadrature_error(at, theta, weighted, rule, 2L),
               2 * change[up] * -change[down], tolerance = 1e-10)
})

test_that("each pattern's score is the derivative of its own log likelihood", {
  design <- ri_design(ri_data)
  theta <- ri_theta(ri_truth) + 0.1
  at <- .lta_ri_at(theta, design, .quadrature_rule(61L), 2L)
  on_grid <- function(point) {
    .lta_ri_evaluate(point, design, at$grid, 2L, moments = FALSE)$log_likelihood
  }
  numeric_scores <- vapply(seq_along(theta), function(index) {
    step <- replace(numeric(length(theta)), index, 1e-5)
    (on_grid(theta + step) - on_grid(theta - step)) / 2e-5
  }, numeric(design$n_units))
  expect_equal(unname(at$evaluation$unit_scores), unname(numeric_scores),
               tolerance = 1e-6)
})

test_that("response probabilities are the logistic curve averaged over the intercept", {
  responses <- subset(get_results(ri_fit, "responses"), category == "1")
  covariance <- vcov(ri_fit)
  averaged <- function(profile, item, weight = function(eta) 1) {
    nu <- ri_fit$intercepts[profile, item]
    lambda <- ri_fit$loadings[[item]]
    stats::integrate(function(eta) {
      probability <- stats::plogis(nu + lambda * eta)
      weight(eta, probability) * stats::dnorm(eta)
    }, -Inf, Inf, rel.tol = 1e-11)$value
  }
  expected <- do.call(rbind, lapply(seq_len(nrow(responses)), function(row) {
    profile <- responses$profile[row]
    item <- responses$indicator[row]
    # The derivatives with respect to the intercept and the loading.
    gradient <- c(averaged(profile, item, function(eta, p) p * (1 - p)),
                  averaged(profile, item, function(eta, p) eta * p * (1 - p)))
    names <- c(sprintf("intercept.profile_%d.%s", profile, item),
               sprintf("loading.%s", item))
    data.frame(probability = averaged(profile, item, function(eta, p) p),
               standard_error = sqrt(drop(gradient %*% covariance[names, names] %*%
                                            gradient)))
  }))
  expect_equal(responses$probability, expected$probability, tolerance = 1e-8)
  expect_equal(responses$standard_error, expected$standard_error, tolerance = 1e-5)
  # By indicator, category and profile, as the other fits' table.
  all_rows <- get_results(ri_fit, "responses")
  expect_identical(all_rows$indicator, rep(ri_items, each = 4L))
  expect_identical(all_rows$profile, rep(seq_len(2L), times = 6L))
})

test_that("a person's intercept has the posterior mean and deviation of the definition", {
  fitted <- list(intercepts = ri_fit$intercepts, loadings = ri_fit$loadings,
                 initial = ri_fit$initial_probabilities,
                 transition = ri_fit$transition_probabilities)
  reported <- get_results(ri_fit, "random_intercepts")
  persons <- c(1L, 2L, 3L, 77L, 150L)
  moments <- t(vapply(persons, function(person) {
    integrand <- ri_person_integrand(subset(ri_data, id == person), fitted)
    moment <- function(power) {
      stats::integrate(function(eta) eta^power * integrand(eta), -10, 10,
                       rel.tol = 1e-11, subdivisions = 2000L)$value
    }
    mean <- moment(1) / moment(0)
    c(mean, sqrt(moment(2) / moment(0) - mean^2))
  }, numeric(2)))
  rows <- match(persons, reported$id)
  expect_equal(reported$estimate[rows], moments[, 1L], tolerance = 1e-6)
  expect_equal(reported$standard_deviation[rows], moments[, 2L], tolerance = 1e-6)
})

test_that("get_tna() hands the fitted transitions and starts to tna", {
  skip_if_not_installed("tna")
  network <- get_tna(ri_fit)
  expect_s3_class(network, "tna")
  moves <- get_results(ri_fit, "transitions")
  # The table lists the moves by origin, then destination.
  expect_identical(moves$from, c(1L, 1L, 2L, 2L))
  expect_identical(moves$to, c(1L, 2L, 1L, 2L))
  expect_equal(as.vector(t(unclass(network$weights))), moves$probability,
               tolerance = 1e-12)
  expect_identical(network$labels, c("profile_1", "profile_2"))
  expect_equal(unname(network$inits), get_results(ri_fit, "initial")$probability,
               tolerance = 1e-12)
  expect_equal(unname(rowSums(network$weights)), rep(1, 2), tolerance = 1e-12)
  # A profile nobody is expected to leave has no estimated row.
  empty <- ri_fit
  empty$transition_counts[1L, ] <- 0
  expect_warning(get_tna(empty), class = "latents_empty_transition_row")
})

test_that("random_intercept = FALSE leaves lta() as it was", {
  default <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
                 categorical = ri_items, n_starts = 2, seed = 9)
  explicit <- lta(ri_data, vars = ri_items, id = "id", time = "time", n_profiles = 2,
                  categorical = ri_items, n_starts = 2, seed = 9,
                  random_intercept = FALSE)
  expect_s3_class(default, "multilpa_transitions")
  expect_identical(default$log_likelihood, explicit$log_likelihood)
})
