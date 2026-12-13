# Logits held equal across group classes and group classes of clusters
# (R/lta-group-constraints.R). The likelihood is checked against a recursion
# written here by enumeration of every state path, the standard errors
# against the numerical Hessian of that likelihood in the free parameters.

# A two-level panel: clusters have a class, persons a two-state chain whose
# initial and transition logits depend on the class and on `x`.
group_panel <- function(n_clusters = 40L, n_per = 6L, n_occasions = 3L, seed = 1L) {
  set.seed(seed)
  class <- rep(sample.int(2L, n_clusters, replace = TRUE, prob = c(0.45, 0.55)),
               each = n_per)
  n <- length(class)
  x <- stats::rnorm(n)
  w <- rep(stats::rnorm(n_clusters), each = n_per)
  state <- matrix(NA_integer_, n, n_occasions)
  state[, 1L] <- 2L - (stats::runif(n) < stats::plogis(c(0.2, -1.4)[class] - 0.6 * x))
  # Each occasion's state depends on the one before it.
  for (t in seq_len(n_occasions)[-1L]) {
    to_one <- stats::plogis(ifelse(state[, t - 1L] == 1L, c(0.4, 1.6)[class],
                                   c(-0.3, -1.8)[class]) - 0.8 * x)
    state[, t] <- 2L - (stats::runif(n) < to_one)
  }
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(t) {
    items <- matrix(as.integer(stats::runif(n * 3L) < c(0.85, 0.15)[state[, t]]), n, 3L,
                    dimnames = list(NULL, paste0("u", 1:3)))
    data.frame(items, x = x, w = w,
               clus = rep(seq_len(n_clusters), each = n_per),
               person = seq_len(n), time = t)
  }))
  long[order(long$person, long$time), ]
}

# The log likelihood of a fit by enumeration: every state path of every
# person, pooled over the persons of a cluster within each group class.
path_log_likelihood <- function(data, items, initial, transition, class_log_prior,
                                response, cluster = NULL,
                                initial_x = NULL, transition_x = NULL) {
  persons <- split(data, data$person)
  n_states <- dim(transition)[3L]
  n_classes <- dim(transition)[4L]
  n_occasions <- nrow(persons[[1L]])
  paths <- as.matrix(expand.grid(rep(list(seq_len(n_states)), n_occasions)))
  person_class <- vapply(persons, function(rows) {
    rows <- rows[order(rows$time), ]
    emission <- vapply(seq_len(n_states), function(k) {
      rowSums(vapply(seq_along(items), function(j) {
        log(response[[j]][k, rows[[items[j]]] + 1L])
      }, numeric(n_occasions)))
    }, numeric(n_occasions))
    vapply(seq_len(n_classes), function(h) {
      start <- c(initial[1L, , h] + if (is.null(initial_x)) 0 else
        initial[2L, , h] * rows[[initial_x]][1L], 0)
      log_start <- start - log(sum(exp(start)))
      log_move <- function(t, from, to) {
        others <- setdiff(seq_len(n_states), from)
        eta <- numeric(n_states)
        eta[others] <- transition[1L, , from, h] + if (is.null(transition_x)) 0 else
          transition[2L, , from, h] * rows[[transition_x]][t]
        eta[to] - log(sum(exp(eta)))
      }
      terms <- apply(paths, 1L, function(path) {
        log_start[path[1L]] + sum(emission[cbind(seq_len(n_occasions), path)]) +
          sum(vapply(seq_len(n_occasions)[-1L], function(t) {
            log_move(t, path[t - 1L], path[t])
          }, numeric(1)))
      })
      max(terms) + log(sum(exp(terms - max(terms))))
    }, numeric(1))
  }, numeric(n_classes))
  person_class <- matrix(person_class, n_classes)
  unit <- if (is.null(cluster)) seq_along(persons) else
    vapply(persons, function(rows) rows[[cluster]][1L], numeric(1))
  pooled <- rowsum(t(person_class), unit) +
    if (is.matrix(class_log_prior)) class_log_prior else
      matrix(class_log_prior, length(unique(unit)), n_classes, byrow = TRUE)
  sum(apply(pooled, 1L, function(v) max(v) + log(sum(exp(v - max(v))))))
}

quiet_lta <- function(...) {
  withCallingHandlers(lta(...), warning = function(w) invokeRestart("muffleWarning"))
}

group_items <- paste0("u", 1:3)

test_that("the likelihood of clustered classes with equal slopes is the enumerated one", {
  panel <- group_panel()
  fit <- quiet_lta(panel, group_items, "person", 2L, "time", n_group_classes = 2L,
                   categorical = group_items, cluster = "clus",
                   transition_covariates = "x", initial_covariates = "x",
                   group_covariates = "w",
                   constraints = data.frame(parameter = c("initial", "destination"),
                                            term = "x", equal = "classes"),
                   n_starts = 3L, seed = 1L)
  expect_s3_class(fit, "multilpa_lta")
  expect_true(fit$converged)
  eta <- cbind(0, fit$designs$group[fit$designs$cluster$first, ] %*% fit$group_coefficients)
  log_prior <- eta - log(rowSums(exp(eta)))
  enumerated <- path_log_likelihood(
    panel, group_items, fit$initial_coefficients, fit$transition_coefficients,
    log_prior, fit$measurement[[1L]]$response_probabilities, cluster = "clus",
    initial_x = "x", transition_x = "x")
  expect_equal(as.numeric(logLik(fit)), enumerated, tolerance = 1e-10)
  # The equalities hold exactly, the destination effect with its sign.
  slopes <- fit$transition_coefficients["x", 1L, , ]
  expect_equal(unname(slopes[1L, ]), unname(-slopes[2L, ]), tolerance = 1e-12)
  expect_equal(unname(slopes[, 1L]), unname(slopes[, 2L]), tolerance = 1e-12)
  expect_equal(unname(fit$initial_coefficients["x", 1L, 1L]),
               unname(fit$initial_coefficients["x", 1L, 2L]), tolerance = 1e-12)
  # 6 item logits, 2 class logits, 2 + 1 initial, 4 + 1 transition.
  expect_identical(fit$n_parameters, 16L)
  expect_equal(fit$aic, -2 * fit$log_likelihood + 2 * 16)
  expect_equal(fit$bic, -2 * fit$log_likelihood + log(240) * 16)
  # A maximum: moving the shared slopes changes the enumerated likelihood
  # only to second order.
  shifted <- function(delta_initial, delta_transition) {
    initial <- fit$initial_coefficients
    transition <- fit$transition_coefficients
    initial["x", , ] <- initial["x", , ] + delta_initial
    transition["x", 1L, 1L, ] <- transition["x", 1L, 1L, ] + delta_transition
    transition["x", 1L, 2L, ] <- transition["x", 1L, 2L, ] - delta_transition
    path_log_likelihood(panel, group_items, initial, transition, log_prior,
                        fit$measurement[[1L]]$response_probabilities, cluster = "clus",
                        initial_x = "x", transition_x = "x")
  }
  step <- 1e-4
  expect_lt(abs(shifted(step, 0) - shifted(-step, 0)) / (2 * step), 1e-4)
  expect_lt(abs(shifted(0, step) - shifted(0, -step)) / (2 * step), 1e-4)
  table <- get_results(fit, "constraints")
  expect_identical(names(table), c("parameter", "from", "to", "term", "group_class",
                                   "set", "estimate"))
  expect_identical(nrow(table), 4L)
  expect_equal(table$estimate[table$parameter == "destination"],
               rep(unname(slopes[2L, 1L]), 2L), tolerance = 1e-12)
  expect_output(print(fit), "group classes of the 40 clusters of clus; 4 logits held equal")
})

test_that("standard errors under equalities are those of the free parameters", {
  panel <- group_panel(n_clusters = 60L, seed = 3L)
  fit <- quiet_lta(panel, group_items, "person", 2L, "time", n_group_classes = 2L,
                   categorical = group_items, cluster = "clus",
                   constraints = data.frame(parameter = "initial", equal = "start"),
                   n_starts = 3L, seed = 1L)
  expect_identical(fit$n_parameters, 12L)
  # The free parameters: item logits (profile-major within item), the class
  # logit, the shared initial logit, the transition logits by class and origin.
  estimates <- coef(fit)
  free <- c(estimates[startsWith(names(estimates), "logit.all")],
            estimates["logit.group_class_2"],
            estimates["initial.group_class_1.profile_1.(Intercept)"],
            estimates[startsWith(names(estimates), "transition.")])
  expect_length(free, 12L)
  log_likelihood <- function(par) {
    response <- lapply(seq_len(3L), function(j) {
      p <- stats::plogis(par[(j - 1L) * 2L + 1:2])
      cbind(p, 1 - p)
    })
    initial <- array(par[8L], c(1L, 1L, 2L))
    transition <- array(par[9:12], c(1L, 1L, 2L, 2L))
    path_log_likelihood(panel, group_items, initial, transition,
                        c(0, par[7L]) - log(1 + exp(par[7L])), response, cluster = "clus")
  }
  expect_equal(log_likelihood(unname(free)), as.numeric(logLik(fit)), tolerance = 1e-10)
  hessian <- stats::optimHess(unname(free), log_likelihood, control = list(ndeps = rep(1e-4, 12L)))
  reference <- sqrt(diag(solve(-hessian)))
  errors <- sqrt(diag(vcov(fit)))
  expect_equal(unname(errors[names(free)]), reference, tolerance = 2e-4)
  # Both members of the equality carry the one standard error.
  expect_equal(unname(errors["initial.group_class_2.profile_1.(Intercept)"]),
               unname(errors["initial.group_class_1.profile_1.(Intercept)"]),
               tolerance = 1e-10)
  inference <- parameter_inference(fit)
  expect_equal(inference$standard_error[inference$block == "initial"],
               rep(reference[8L], 2L), tolerance = 2e-4)
  # The sandwich takes the clusters as the independent units.
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_identical(nrow(attr(robust, "group_scores")), 60L)
  expect_true(all(is.finite(robust$standard_error)))
})

test_that("clusters of one unit are the units, and labels and order do not matter", {
  panel <- group_panel(n_clusters = 30L, seed = 5L)
  arguments <- list(vars = group_items, id = "person", n_profiles = 2L, time = "time",
                    n_group_classes = 2L, categorical = group_items, n_starts = 3L,
                    seed = 2L)
  by_person <- do.call(quiet_lta, c(list(data = panel), arguments))
  singletons <- do.call(quiet_lta, c(list(data = panel, cluster = "person"), arguments))
  # Two engines and a likelihood that is nearly flat in classes of persons
  # seen three times: the maxima agree to the engines' convergence.
  expect_equal(singletons$log_likelihood, by_person$log_likelihood, tolerance = 1e-6)
  expect_identical(singletons$n_parameters, by_person$n_parameters)
  clustered <- do.call(quiet_lta, c(list(data = panel, cluster = "clus"), arguments))
  relabelled <- panel[sample(nrow(panel)), ]
  relabelled$clus <- paste0("school_", 31L - relabelled$clus)
  again <- do.call(quiet_lta, c(list(data = relabelled, cluster = "clus"), arguments))
  expect_equal(again$log_likelihood, clustered$log_likelihood, tolerance = 1e-8)
  # Pooling the persons of a cluster is not the model of independent persons.
  expect_gt(abs(clustered$log_likelihood - by_person$log_likelihood), 1e-3)
  # An equality restricts: the likelihood cannot rise, and a parameter goes.
  tied <- do.call(quiet_lta, c(list(
    data = panel, cluster = "clus",
    constraints = data.frame(parameter = "transition", from = 1, to = 2, equal = "a")),
    arguments))
  expect_lte(tied$log_likelihood, clustered$log_likelihood + 1e-6)
  expect_identical(tied$n_parameters, clustered$n_parameters - 1L)
  comparison <- as.data.frame(compare_models(tied, clustered, test = "lrt"))
  expect_identical(nrow(comparison), 2L)
  # Models that hold different logits equal are not nested.
  other <- do.call(quiet_lta, c(list(
    data = panel, cluster = "clus",
    constraints = data.frame(parameter = "initial", equal = "a")), arguments))
  expect_false(latents:::.lta_ties_nested(tied, other))
  expect_true(latents:::.lta_ties_nested(tied, clustered))
})

test_that("three profiles: a destination effect is g_l - g_k on every move", {
  set.seed(8)
  n <- 300L
  x <- stats::rnorm(n)
  state <- cbind(sample.int(3L, n, replace = TRUE), NA, NA)
  effect <- c(0.9, -0.7, 0)
  for (t in 2:3) { # each state follows the one before it
    eta <- outer(x, effect) + 1.2 * (col(matrix(0, n, 3L)) == state[, t - 1L])
    probability <- exp(eta) / rowSums(exp(eta))
    state[, t] <- 1L + rowSums(stats::runif(n) > t(apply(probability, 1L, cumsum))[, 1:2])
  }
  panel <- do.call(rbind, lapply(1:3, function(t) {
    data.frame(y1 = stats::rnorm(n, c(-2, 0, 2)[state[, t]], 0.6),
               y2 = stats::rnorm(n, c(2, -2, 0)[state[, t]], 0.6),
               x = x, person = seq_len(n), time = t)
  }))
  fit <- quiet_lta(panel, c("y1", "y2"), "person", 3L, "time",
                   transition_covariates = "x", variance_model = "equal",
                   constraints = data.frame(parameter = "destination", equal = "x"),
                   n_starts = 3L, seed = 1L)
  free <- quiet_lta(panel, c("y1", "y2"), "person", 3L, "time",
                    transition_covariates = "x", variance_model = "equal",
                    n_starts = 3L, seed = 1L)
  expect_identical(fit$n_parameters, free$n_parameters - 4L)
  expect_lte(fit$log_likelihood, free$log_likelihood + 1e-6)
  slopes <- fit$transition_coefficients["x", , , 1L]
  g <- c(-slopes[2L, 1L], -slopes[2L, 2L], 0)
  implied <- vapply(1:3, function(k) g[setdiff(1:3, k)] - g[k], numeric(2))
  expect_equal(unname(slopes), implied, tolerance = 1e-10)
  expect_equal(get_results(fit, "constraints")$estimate, g[1:2], tolerance = 1e-10)
  expect_true(all(is.finite(parameter_inference(fit)$standard_error)))
})

test_that("simulation and decoding give a cluster one class", {
  panel <- group_panel(n_clusters = 30L, seed = 6L)
  fit <- quiet_lta(panel, group_items, "person", 2L, "time", n_group_classes = 2L,
                   categorical = group_items, cluster = "clus", n_starts = 3L, seed = 1L)
  drawn <- simulate(fit, seed = 4L)
  per_cluster <- tapply(drawn$true_group_class, drawn$clus, function(v) length(unique(v)))
  expect_true(all(per_cluster == 1L))
  expect_gt(length(unique(drawn$true_group_class)), 1L)
  paths <- merge(get_viterbi(fit), unique(panel[c("person", "clus")]),
                 by.x = "group", by.y = "person")
  expect_true(all(tapply(paths$group_class, paths$clus,
                         function(v) length(unique(v))) == 1L))
  expect_true(all(paths$path_probability > 0 & paths$path_probability <= 1))
  posteriors <- fit$group_posteriors
  expect_equal(unname(posteriors[panel$person[panel$time == 1L] == 1L, ]),
               unname(posteriors[2L, ]))
  expect_equal(sum(fit$group_probabilities), 1)
  expect_error(get_filtered(fit), class = "latents_unsupported_decoding")
  expect_error(parameter_inference(fit, data = panel, method = "bootstrap", iter = 2L),
               class = "latents_unsupported_bootstrap")
  skip_on_cran()
  tied <- quiet_lta(panel, group_items, "person", 2L, "time", n_group_classes = 2L,
                    categorical = group_items, cluster = "clus", n_starts = 3L, seed = 1L,
                    constraints = data.frame(parameter = "initial", equal = "a"))
  test <- withCallingHandlers(
    bootstrap_lrt(tied, fit, data = panel, iter = 3L, n_starts = 2L, seed = 1L),
    warning = function(w) invokeRestart("muffleWarning"))
  expect_equal(as.data.frame(test)$statistic[1L],
               2 * (fit$log_likelihood - tied$log_likelihood), tolerance = 1e-8)
})

test_that("tables of logits and clusters that cannot be met are refused by class", {
  panel <- group_panel(n_clusters = 20L, seed = 7L)
  fit_with <- function(constraints = NULL, ...) {
    arguments <- utils::modifyList(
      list(data = panel, vars = group_items, id = "person", n_profiles = 2L,
           time = "time", n_group_classes = 2L, categorical = group_items,
           n_starts = 1L, seed = 1L, constraints = constraints), list(...))
    do.call(quiet_lta, arguments)
  }
  bad <- list(
    data.frame(parameter = "initial", term = "z", equal = "a"),
    data.frame(parameter = "initial", value = 0.2),
    data.frame(parameter = "initial", equal = "a", value = 0.2),
    data.frame(parameter = "emission", equal = "a"),
    data.frame(parameter = c("initial", "initial"), equal = c("a", "b")),
    data.frame(parameter = "initial", group_class = 1, equal = "a"),
    data.frame(parameter = "initial", to = 2, equal = "a"),
    data.frame(parameter = "transition", from = 1, to = 1, equal = "a"),
    data.frame(parameter = "initial", from = 1, equal = "a"),
    data.frame(parameter = "destination", equal = "a"),
    data.frame(parameter = "initial", group_class = 3, equal = "a"),
    data.frame(parameter = "initial", equal = NA),
    data.frame(parameter = "initial", equal = "a", extra = 1))
  invisible(lapply(bad, function(table) {
    expect_error(fit_with(table), class = "latents_bad_constraints")
  }))
  expect_error(fit_with(data.frame(parameter = c("destination", "transition"),
                                   term = "x", equal = "a"),
                        transition_covariates = "x"),
               class = "latents_bad_constraints")
  expect_error(fit_with(data.frame(parameter = "initial", equal = "a"),
                        transitions = "occasion"), class = "latents_bad_argument")
  expect_error(fit_with(data.frame(parameter = "initial", equal = "a"),
                        mover_stayer = TRUE), class = "latents_bad_argument")
  expect_error(fit_with(data.frame(parameter = "initial", equal = "a"), order = 2L),
               class = "latents_bad_argument")
  expect_error(fit_with(cluster = "clus", n_group_classes = 1L),
               class = "latents_bad_argument")
  expect_error(fit_with(cluster = "clus", mover_stayer = TRUE),
               class = "latents_bad_argument")
  expect_error(fit_with(cluster = "clus", random_intercept = TRUE, n_group_classes = 1L),
               class = "latents_bad_argument")
  expect_error(fit_with(cluster = "nowhere"), class = "latents_bad_data")
  expect_error(fit_with(cluster = c("clus", "person")), class = "latents_bad_argument")
  expect_error(fit_with(cluster = "time"), class = "latents_bad_data")
  expect_error(fit_with(cluster = "clus", group_covariates = "x"),
               class = "latents_bad_data")
  missing_cluster <- panel
  missing_cluster$clus[3L] <- NA
  expect_error(quiet_lta(missing_cluster, group_items, "person", 2L, "time",
                         n_group_classes = 2L, categorical = group_items,
                         cluster = "clus", n_starts = 1L),
               class = "latents_bad_data")
  # A table of probabilities keeps its meaning with one group class.
  one_class <- fit_with(data.frame(parameter = "transition", from = c(1, 2),
                                   to = c(1, 2), equal = "stay"),
                        n_group_classes = 1L)
  expect_s3_class(one_class, "multilpa_transitions")
})
