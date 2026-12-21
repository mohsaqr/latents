# lta(cluster = , random_logits = ): normal random effects of clusters on the
# initial and transition logits (R/lta-random-logits.R).

# Persons in clusters, simulated without the package.
rl_simulate <- function(n_clusters, size, n_occasions, n_states, kind, seed,
                        spread = 0.8, covariate = FALSE) {
  set.seed(seed)
  n <- n_clusters * size
  cluster <- rep(seq_len(n_clusters), each = size)
  z <- rnorm(n_clusters, sd = spread)
  x <- rnorm(n)
  states <- vapply(seq_len(n), function(i) {
    out <- integer(n_occasions)
    out[1L] <- sample.int(n_states, 1L)
    # A chain: each state needs the one before it.
    for (t in seq_len(n_occasions)[-1L]) {
      odds <- exp(ifelse(seq_len(n_states) == out[t - 1L], 1, 0) +
                    ifelse(seq_len(n_states) == 1L, z[cluster[i]] +
                             covariate * 0.6 * x[i], 0))
      out[t] <- sample.int(n_states, 1L, prob = odds)
    }
    out
  }, integer(n_occasions))
  long <- data.frame(person = rep(seq_len(n), each = n_occasions),
                     school = rep(sprintf("s%02d", cluster), each = n_occasions),
                     wave = rep(seq_len(n_occasions), n), x = rep(x, each = n_occasions))
  state <- as.vector(states)
  level <- seq(1.2, -1.2, length.out = n_states)
  items <- vapply(seq_len(3L), function(item) {
    if (identical(kind, "binary")) rbinom(length(state), 1L, plogis(level[state])) else
      rnorm(length(state), 2 * level[state])
  }, numeric(length(state)))
  colnames(items) <- paste0("y", seq_len(3L))
  cbind(long, items)
}

# The specification and a vector with loadings, from the model without random
# effects as lta() prepares and fits it.
rl_engine <- function(data, kinds, n_states, loadings, ...) {
  plan <- .lta_setup(data, paste0("y", 1:3), id = "person", n_profiles = n_states,
                     time = "wave", n_starts = 2, seed = 1, cluster = "school",
                     random_logits = kinds, ...)
  context <- environment(plan$run)$context
  base <- .lta_run_plan(context$base_plan, 1L)
  spec <- .lrl_spec(base, context$clusters$index, context$effects)
  theta <- .lrl_base_theta(spec, base)
  theta[spec$index$loadings] <- loadings
  list(base = base, spec = spec, theta = theta)
}

# A cluster's likelihood written out: every path of profiles of every person,
# the product over the persons integrated over the standard normal effects by
# stats::integrate() on [-9, 9] (the normal mass outside is 2e-19). `model(z)` gives the initial probabilities and the
# transition matrix of a person with covariate x; `density(row, state)` the
# density of one row.
rl_brute <- function(data, model, density, n_states, n_random) {
  persons <- split(seq_len(nrow(data)), data$person)
  cluster_of <- vapply(persons, function(rows) data$school[rows[[1L]]], character(1))
  person_likelihood <- function(rows, z) {
    rows <- rows[order(data$wave[rows])]
    at <- model(z, data$x[rows[[1L]]])
    paths <- as.matrix(expand.grid(rep(list(seq_len(n_states)), length(rows))))
    sum(apply(paths, 1L, function(path) {
      at$initial[path[[1L]]] *
        prod(at$transition[cbind(path[-length(path)], path[-1L])]) *
        prod(vapply(seq_along(rows), function(t) density(rows[[t]], path[[t]]), numeric(1)))
    }))
  }
  vapply(unique(data$school), function(school) {
    members <- persons[cluster_of == school]
    integrand <- function(z) {
      prod(vapply(members, person_likelihood, numeric(1), z = z)) * prod(dnorm(z))
    }
    value <- if (n_random == 1L) {
      stats::integrate(function(v) vapply(v, integrand, numeric(1)), -9, 9,
                       rel.tol = 1e-11, subdivisions = 400L)$value
    } else {
      stats::integrate(function(v) vapply(v, function(first) {
        stats::integrate(function(w) vapply(w, function(second) {
          integrand(c(first, second))
        }, numeric(1)), -9, 9, rel.tol = 1e-10, subdivisions = 400L)$value
      }, numeric(1)), -9, 9, rel.tol = 1e-10, subdivisions = 400L)$value
    }
    log(value)
  }, numeric(1))
}

softmax <- function(logits) exp(logits) / sum(exp(logits))

test_that("the cluster likelihood is the integral of the path sums: two effects, covariate, gaps", {
  data <- rl_simulate(10L, 3L, 3L, 2L, "binary", seed = 3, covariate = TRUE)
  # Unbalanced occasions and item-level gaps.
  data <- data[-c(3L, 12L, 40L), ]
  data$y2[c(5L, 20L)] <- NA
  engine <- rl_engine(
    data, c("initial", "destination"), 2L, c(0.7, -0.5, 0.6),
    categorical = paste0("y", 1:3), missing = "fiml", initial_covariates = "x",
    transition_covariates = "x",
    constraints = data.frame(parameter = "destination", term = "x", equal = "x"))
  theta <- engine$theta
  spec <- engine$spec
  expect_identical(spec$names[spec$index$loadings],
                   c("loading.initial.profile_1.effect_1",
                     "loading.destination.profile_1.effect_1",
                     "loading.destination.profile_1.effect_2"))
  model <- function(z, x) {
    start <- theta[["initial.profile_1.(Intercept)"]] + theta[["initial.profile_1.x"]] * x +
      0.7 * z[[1L]]
    toward <- theta[["destination.profile_1.x"]] * x - 0.5 * z[[1L]] + 0.6 * z[[2L]]
    leave <- theta[["transition.profile_1->profile_2.(Intercept)"]] - toward
    enter <- theta[["transition.profile_2->profile_1.(Intercept)"]] + toward
    list(initial = softmax(c(start, 0)),
         transition = rbind(softmax(c(0, leave)), softmax(c(enter, 0))))
  }
  density <- function(row, state) {
    prod(vapply(paste0("y", 1:3), function(item) {
      if (is.na(data[[item]][row])) return(1)
      p <- plogis(theta[[sprintf("response.%s.profile_%d.1", item, state)]])
      if (data[[item]][row] == 1) p else 1 - p
    }, numeric(1)))
  }
  reference <- rl_brute(data, model, density, 2L, 2L)
  ours <- .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))
  expect_equal(ours$cluster_log_likelihood, unname(reference), tolerance = 1e-8)
  # A rule that genuinely differs: four more whole points per effect.
  finer <- spec
  finer$rule <- .agh_rule(19L, 2L)
  expect_equal(.lrl_evaluate(finer, theta, .lrl_locate(finer, theta))$cluster_log_likelihood,
               unname(reference), tolerance = 1e-9)
})

test_that("the cluster likelihood is the integral of the path sums: three profiles, a loading per move", {
  data <- rl_simulate(14L, 2L, 3L, 3L, "continuous", seed = 5)
  loadings <- c(0.9, -0.4, 0.5, 0.3, -0.6, 0.2)
  engine <- rl_engine(data, "transition", 3L, loadings, variance_model = "equal")
  theta <- engine$theta
  spec <- engine$spec
  moves <- expand.grid(to = 1:3, from = 1:3)
  moves <- moves[moves$from != moves$to, ]
  expect_identical(spec$names[spec$index$loadings],
                   sprintf("loading.transition.profile_%d->profile_%d.effect_1",
                           moves$from, moves$to))
  model <- function(z, x) {
    transition <- matrix(0, 3L, 3L)
    transition[cbind(moves$from, moves$to)] <- theta[sprintf(
      "transition.profile_%d->profile_%d.(Intercept)", moves$from, moves$to)] + loadings * z
    list(initial = softmax(c(theta[sprintf("initial.profile_%d.(Intercept)", 1:2)], 0)),
         transition = t(apply(transition, 1L, softmax)))
  }
  density <- function(row, state) {
    prod(vapply(paste0("y", 1:3), function(item) {
      dnorm(data[[item]][row], theta[[sprintf("mean.%s.profile_%d", item, state)]],
            exp(theta[[sprintf("log_sd.%s", item)]]))
    }, numeric(1)))
  }
  reference <- rl_brute(data, model, density, 3L, 1L)
  ours <- .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))
  expect_equal(ours$cluster_log_likelihood, unname(reference), tolerance = 1e-8)
})

test_that("the scores are the derivatives of the adaptive log likelihood", {
  data <- rl_simulate(12L, 4L, 3L, 2L, "continuous", seed = 8, covariate = TRUE)
  engine <- rl_engine(data, c("initial", "transition"), 2L, c(0.6, 0.3, -0.4, 0.5, 0.7),
                      initial_covariates = "x", transition_covariates = "x")
  spec <- engine$spec
  theta <- engine$theta
  adaptive <- .lrl_adaptive(spec)
  scores <- colSums(adaptive(theta, scores = TRUE)$scores)
  numeric <- vapply(seq_along(theta), function(j) {
    step <- replace(numeric(length(theta)), j, 1e-5)
    (adaptive(theta + step)$log_likelihood - adaptive(theta - step)$log_likelihood) / 2e-5
  }, numeric(1))
  expect_equal(unname(scores), numeric, tolerance = 1e-5)
  # The clusters' scores sum the persons': zero at the maximum of the model
  # without random effects, in every coordinate but the loadings.
  at_base <- .lrl_base_theta(spec, engine$base)
  flat <- colSums(.lrl_evaluate(spec, at_base, .lrl_locate(spec, at_base),
                                scores = TRUE)$scores)
  expect_lt(max(abs(flat[-spec$index$loadings])), 1e-3)
})

test_that("at loadings of zero the model is the one without random effects", {
  data <- rl_simulate(12L, 4L, 3L, 2L, "binary", seed = 2)
  engine <- rl_engine(data, "destination", 2L, 0, categorical = paste0("y", 1:3))
  value <- .lrl_evaluate(engine$spec, engine$theta,
                         .lrl_locate(engine$spec, engine$theta))$log_likelihood
  expect_equal(value, engine$base$log_likelihood, tolerance = 1e-10)
  continuous <- rl_simulate(12L, 4L, 3L, 3L, "continuous", seed = 2)
  engine <- rl_engine(continuous, "initial", 3L, c(0, 0))
  value <- .lrl_evaluate(engine$spec, engine$theta,
                         .lrl_locate(engine$spec, engine$theta))$log_likelihood
  expect_equal(value, engine$base$log_likelihood, tolerance = 1e-10)
})

test_that("the likelihood does not depend on an effect's sign or the clusters' order", {
  data <- rl_simulate(12L, 4L, 3L, 2L, "binary", seed = 4)
  engine <- rl_engine(data, c("initial", "destination"), 2L, c(0.8, 0.4, 0.5),
                      categorical = paste0("y", 1:3))
  spec <- engine$spec
  value <- function(spec, theta) {
    .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$log_likelihood
  }
  reference <- value(spec, engine$theta)
  first <- replace(engine$theta, spec$index$loadings, c(-0.8, -0.4, 0.5))
  second <- replace(engine$theta, spec$index$loadings, c(0.8, 0.4, -0.5))
  expect_equal(value(spec, first), reference, tolerance = 1e-9)
  expect_equal(value(spec, second), reference, tolerance = 1e-9)
  relabelled <- spec
  relabelled$cluster <- (spec$n_clusters + 1L) - spec$cluster
  relabelled$row_cluster <- (spec$n_clusters + 1L) - spec$row_cluster
  expect_equal(value(relabelled, engine$theta), reference, tolerance = 1e-12)
  # A destination effect is a transition effect with opposite loadings.
  moves <- rl_engine(data, c("initial", "transition"), 2L, c(0.8, -0.4, 0.4, -0.5, 0.5),
                     categorical = paste0("y", 1:3))
  expect_equal(value(moves$spec, moves$theta), reference, tolerance = 1e-9)
})

test_that("an integrand with two modes is integrated over both", {
  data <- rl_simulate(6L, 2L, 4L, 2L, "continuous", seed = 6)
  engine <- rl_engine(data, "destination", 2L, 6, variance_model = "equal")
  spec <- engine$spec
  theta <- engine$theta
  model <- function(z, x) {
    toward <- 6 * z
    list(initial = softmax(c(theta[["initial.profile_1.(Intercept)"]], 0)),
         transition = rbind(
           softmax(c(0, theta[["transition.profile_1->profile_2.(Intercept)"]] - toward)),
           softmax(c(theta[["transition.profile_2->profile_1.(Intercept)"]] + toward, 0))))
  }
  density <- function(row, state) {
    prod(vapply(paste0("y", 1:3), function(item) {
      dnorm(data[[item]][row], theta[[sprintf("mean.%s.profile_%d", item, state)]],
            exp(theta[[sprintf("log_sd.%s", item)]]))
    }, numeric(1)))
  }
  reference <- rl_brute(data, model, density, 2L, 1L)
  every <- spec
  every$multimodal <- TRUE
  nodes <- .lrl_locate(every, theta)
  expect_equal(.lrl_evaluate(every, theta, nodes)$cluster_log_likelihood,
               unname(reference), tolerance = 1e-4)
})

test_that("a flat-topped integrand is integrated by the rule at its moments", {
  # Clusters whose persons are about as likely in either profile: the
  # integrand is flat over more than a prior standard deviation.
  data <- rl_simulate(30L, 6L, 3L, 2L, "binary", seed = 21, spread = 1.2)
  engine <- rl_engine(data, "destination", 2L, 2.4, categorical = paste0("y", 1:3))
  spec <- engine$spec
  theta <- replace(engine$theta, seq_len(9L),
                   c(-0.72, 1.48, -0.83, 1.14, -0.68, 1.61, 0.67, -2.41, -2.22))
  parts <- .lrl_unpack(spec, theta)
  context <- .lrl_context(spec, parts)
  # Independently of the rule: the trapezoid sum of each cluster's integrand
  # on a grid of 0.005 over [-9, 9] (stats::integrate() on that interval is
  # 3e-4 off for these flat tops).
  grid <- seq(-9, 9, by = 0.005)
  surface <- vapply(grid, function(u) {
    offset <- matrix(u * parts$shift[, 1L], spec$n_clusters, nrow(parts$shift), byrow = TRUE)
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset)$log_likelihood)) +
      dnorm(u, log = TRUE)
  }, numeric(spec$n_clusters))
  reference <- log(rowSums(exp(surface)) * 0.005)
  error <- function(points, refinements) {
    rule <- spec
    rule$rule <- .agh_rule(points, 1L)
    rule$refinements <- refinements
    max(abs(.lrl_evaluate(rule, theta, .lrl_locate(rule, theta))$cluster_log_likelihood -
              reference))
  }
  # Shown: 8.6e-4 with 15 nodes, 6e-5 with 25, 2e-7 with 61; the rule left at
  # the mode with the curvature there 5e-3 with 15 nodes.
  expect_lt(error(15L, 1L), 2e-3)
  expect_lt(error(25L, 1L), 2e-4)
  expect_lt(error(61L, 1L), 2e-6)
  expect_gt(error(15L, 0L), error(15L, 1L))
})

test_that("a fit moves to a finer rule while the next one changes the log likelihood", {
  skip_on_cran()
  # The flat-topped clusters above: 15 nodes leave an error that moves with
  # the parameters, so the fit is finished under a finer rule.
  data <- rl_simulate(30L, 6L, 3L, 2L, "binary", seed = 21, spread = 1.2)
  fit <- lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
             categorical = paste0("y", 1:3), cluster = "school",
             random_logits = "destination", n_starts = 1, seed = 1)
  expect_true(fit$converged)
  quality <- get_results(fit, "fit")
  expect_gt(quality$integration_points, 15L)
  expect_lt(abs(quality$quadrature_change), 1e-4)
  # The reported log likelihood is the integral: a trapezoid sum per cluster.
  spec <- fit$spec
  parts <- .lrl_unpack(spec, coef(fit))
  context <- .lrl_context(spec, parts)
  grid <- seq(-9, 9, by = 0.005)
  surface <- vapply(grid, function(u) {
    offset <- matrix(u * parts$shift[, 1L], spec$n_clusters, nrow(parts$shift), byrow = TRUE)
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset)$log_likelihood)) +
      dnorm(u, log = TRUE)
  }, numeric(spec$n_clusters))
  # Shown: 6e-7 apart.
  expect_lt(abs(as.numeric(logLik(fit)) - sum(log(rowSums(exp(surface)) * 0.005))), 1e-5)
})

test_that("the positive part of a symmetric matrix keeps its non-negative eigenvalues", {
  matrices <- rbind(c(2, 0.5, 0.5, 1), c(1, 2, 2, 1), c(-1, 0.3, 0.3, -2), c(0, 0, 0, 0))
  expected <- t(apply(matrices, 1L, function(row) {
    decomposition <- eigen(matrix(row, 2L), symmetric = TRUE)
    as.vector(decomposition$vectors %*% (pmax(decomposition$values, 0) *
                                           t(decomposition$vectors)))
  }))
  expect_equal(.lrl_positive_part(matrices, 2L), expected, tolerance = 1e-12)
  expect_identical(.lrl_positive_part(matrix(c(-1, 2), 2L), 1L), matrix(c(0, 2), 2L))
})

test_that("lta() fits the model and returns its tables", {
  skip_on_cran()
  data <- rl_simulate(40L, 8L, 3L, 2L, "binary", seed = 21)
  fit <- lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
             categorical = paste0("y", 1:3), cluster = "school",
             random_logits = "destination", n_starts = 1, seed = 1)
  expect_s3_class(fit, "multilpa_random_lta")
  expect_true(fit$converged)
  expect_gt(as.numeric(logLik(fit)), fit$baseline$log_likelihood)
  expect_identical(nobs(fit), 320L)
  expect_identical(attr(logLik(fit), "df"), length(coef(fit)))
  expect_lt(abs(get_results(fit, "fit")$quadrature_change), 1e-4)
  # The reported maximum is a stationary point of the adaptive likelihood.
  expect_lt(max(abs(colSums(fit$scores))), 1e-2)
  effects <- get_results(fit, "random_effects")
  variances <- get_results(fit, "random_variances")
  expect_identical(nrow(effects), 1L)
  expect_gt(effects$loading, 0)
  expect_equal(variances$estimate, effects$loading^2, tolerance = 1e-10)
  expect_equal(variances$standard_error, 2 * effects$loading * effects$standard_error,
               tolerance = 1e-5)
  coefficients <- as.data.frame(fit)
  loading <- coefficients[coefficients$block == "loading", ]
  expect_true(all(is.na(loading$statistic)) && all(is.na(loading$p_value)))
  expect_true(all(is.finite(coefficients$standard_error)))
  transitions <- get_results(fit, "transitions")
  expect_equal(as.vector(tapply(transitions$probability,
                                paste(transitions$from, transitions$random_effect), sum)),
               rep(1, 4L), tolerance = 1e-10)
  initial <- get_results(fit, "initial")
  # No random effect on the initial logit: its two rows agree.
  expect_equal(initial$probability[initial$random_effect == "mean"],
               initial$probability[initial$random_effect == "marginal"], tolerance = 1e-12)
  clusters <- get_results(fit, "clusters")
  expect_identical(nrow(clusters), 40L)
  expect_identical(clusters$school, unique(data$school))
  expect_equal(sum(clusters$log_likelihood), as.numeric(logLik(fit)), tolerance = 1e-10)
  expect_equal(clusters$destination.profile_1, clusters$effect_1 * effects$loading,
               tolerance = 1e-10)
  assignments <- get_results(fit, "assignments")
  expect_identical(nrow(assignments), nrow(data))
  expect_equal(assignments$posterior_profile_1 + assignments$posterior_profile_2,
               rep(1, nrow(data)), tolerance = 1e-10)
  robust <- vcov(fit, type = "robust")
  expect_true(all(diag(robust) > 0))
  expect_equal(get_results(fit, "coefficients", vcov_type = "robust")$standard_error,
               unname(sqrt(diag(robust))), tolerance = 1e-10)
  expect_identical(names(summary(fit)$tables), names(get_results(fit, "all")))
  expect_s3_class(plot(fit), "ggplot")
  expect_snapshot(print(fit))
  drawn <- simulate(fit, seed = 1)
  expect_named(drawn, c("sim", names(data), "true_class"))
  expect_identical(nrow(drawn), nrow(data))
  # Verbs that do not take the fit refuse it by class.
  expect_error(predict(fit), class = "latents_unsupported_prediction")
  expect_error(get_viterbi(fit), class = "latents_not_a_fit")
  expect_error(parameter_inference(fit), class = "latents_not_a_fit")
  expect_error(get_tna(fit), class = "latents_not_a_fit")
  expect_error(bootstrap_lrt(fit, fit), class = "latents_not_a_fit")
  expect_error(monte_carlo(fit), class = "latents_not_a_fit")
  expect_error(compare_models(fit, fit), class = "latents_bad_argument")
  expect_error(get_results(fit, "transitions", vcov_type = "exact"),
               class = "latents_bad_argument")
})

test_that("an effect the data do not show is reported at its boundary", {
  skip_on_cran()
  data <- rl_simulate(20L, 5L, 3L, 2L, "continuous", seed = 31, spread = 0)
  # Clusters assigned at random: the persons of one do not resemble each other.
  set.seed(2)
  data$school <- rep(sample(rep(sprintf("s%02d", 1:20), 5L)), each = 3L)
  expect_warning(
    fit <- lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
               variance_model = "equal", cluster = "school", random_logits = "initial",
               n_starts = 1, seed = 1),
    class = "latents_random_boundary")
  expect_true(fit$boundary)
  effects <- get_results(fit, "random_effects")
  expect_identical(effects$loading, 0)
  expect_true(is.na(effects$standard_error))
  expect_true(is.na(get_results(fit, "random_variances")$standard_error))
  expect_equal(as.numeric(logLik(fit)), fit$baseline$log_likelihood, tolerance = 1e-6)
  expect_true(all(is.na(vcov(fit)["loading.initial.profile_1.effect_1", ])))
  # The other coordinates keep their standard errors.
  coefficients <- as.data.frame(fit)
  expect_true(all(is.finite(coefficients$standard_error[coefficients$block != "loading"])))
})

test_that("calls the model does not take are refused by class", {
  data <- rl_simulate(8L, 3L, 3L, 2L, "binary", seed = 1)
  fit <- function(...) {
    lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
        categorical = paste0("y", 1:3), n_starts = 1, seed = 1, ...)
  }
  expect_error(fit(random_logits = "destination"), class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "slopes"),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = c("transition", "destination")),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = TRUE), class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial", n_group_classes = 2),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial", random_intercept = TRUE),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial", transitions = "occasion"),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial", mover_stayer = TRUE),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial", ordinal = "y1"),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "school", random_logits = "initial",
                   constraints = data.frame(parameter = "transition", from = 1, to = 2,
                                            value = 0.2)),
               class = "latents_bad_argument")
  expect_error(fit(cluster = "nowhere", random_logits = "initial"),
               class = "latents_bad_data")
  expect_error(fit(cluster = "person", random_logits = "initial"),
               class = "latents_not_identified")
  data$pair <- rep(rep(c("a", "b"), each = 12L), each = 3L)
  expect_error(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
                   categorical = paste0("y", 1:3), cluster = "pair",
                   random_logits = "initial"), class = "latents_too_few_groups")
  changing <- data
  changing$school[1L] <- "elsewhere"
  expect_error(lta(changing, paste0("y", 1:3), id = "person", n_profiles = 2,
                   time = "wave", categorical = paste0("y", 1:3), cluster = "school",
                   random_logits = "initial"), class = "latents_bad_data")
  expect_error(enumerate_classes(data, paste0("y", 1:3), id = "person", time = "wave",
                                 n_profiles = 2:3, categorical = paste0("y", 1:3),
                                 cluster = "school", random_logits = "initial"),
               class = "latents_bad_argument")
})
