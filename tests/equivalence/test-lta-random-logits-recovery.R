# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(cluster = , random_logits = ): normal random effects of the clusters on
# the initial and the transition logits. Mplus, Latent GOLD and User's Guide
# example 10.12 are in test-lta-random-logits.R; here are two further layers:
#
#   independent code   the likelihood written from the definition: a
#                      cluster's likelihood is the integral, over its
#                      standard normal effects z, of the product of its
#                      persons' likelihoods, each the sum over every
#                      sequence of profiles; the integral by the trapezoid
#                      rule on a fine equally spaced grid, at the fit's
#                      coef(). The six data sets of test-lta-random-logits.R.
#   recovery           data drawn in base R from known parameters, two
#                      designs of three seeds.
#
# The model, for person i of cluster j with effects z_j:
#   initial logit of profile s against the last:
#       sum over terms of initial.profile_s.<term> * term_i
#       + sum over effects of loading.initial.profile_s.effect_e * z_je
#   logit of the move k -> l against staying:
#       sum over terms of (transition.profile_k->profile_l.<term>
#                          + destination.profile_l.<term> - destination.profile_k.<term>) * term_i
#       + sum over effects of (loading.transition.profile_k->profile_l.effect_e
#                          + loading.destination.profile_l.effect_e
#                          - loading.destination.profile_k.effect_e) * z_je
# with every coefficient that coef() does not name zero. A binary item has
# the logit response.<item>.profile_s.1 of its second category, a continuous
# one the mean mean.<item>.profile_s and the standard deviation
# exp(log_sd.<item>).

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/lta-random-%s.csv", name)))
}
read_ug <- function() {
  wide <- utils::read.table(reference_data("data/lta-random-ex10.12.dat"),
                            col.names = c(paste0("u1", 1:4), paste0("u2", 1:4), "x", "w",
                                          "dum1", "dum2", "cluster"))
  wide$person <- seq_len(nrow(wide))
  do.call(rbind, lapply(1:2, function(time) {
    block <- wide[paste0("u", time, 1:4)]
    names(block) <- paste0("y", 1:4)
    cbind(block, wide[c("x", "w", "cluster", "person")], time = time)
  }))
}
destination <- function(terms) {
  data.frame(parameter = "destination", term = terms, equal = terms)
}
fit_case <- function(data, items, n_profiles = 2L, ...) {
  lta(data, items, id = "person", n_profiles = n_profiles, time = "time",
      cluster = "cluster", n_starts = 2L, seed = 1L, ...)
}
y3 <- paste0("y", 1:3)
y4 <- paste0("y", 1:4)
both <- c("initial", "destination")
panels <- list(ug = read_ug(), a = read_case("a"), b = read_case("b"), c = read_case("c"),
               d = read_case("d"), e = read_case("e"))
# Case b's second variance is on its boundary, which the fit announces.
fits <- list(
  ug = fit_case(panels$ug, y4, categorical = y4, random_logits = both,
                initial_covariates = c("x", "w"), transition_covariates = c("x", "w"),
                constraints = destination(c("x", "w"))),
  a = fit_case(panels$a, y3, categorical = y3, random_logits = "destination"),
  b = quietly(
    fit_case(panels$b, y3, categorical = y3, random_logits = both,
             initial_covariates = c("x", "w"), transition_covariates = c("x", "w"),
             constraints = destination(c("x", "w"))),
    classes = "latents_random_boundary"),
  c = fit_case(panels$c, y3, variance_model = "equal", random_logits = "initial"),
  d = fit_case(panels$d, y3, categorical = y3, random_logits = "transition"),
  e = fit_case(panels$e, y3, n_profiles = 3L, variance_model = "equal",
               random_logits = "destination"))
shapes <- list(
  ug = list(items = y4, binary = TRUE, n_profiles = 2L, terms = c("x", "w")),
  a = list(items = y3, binary = TRUE, n_profiles = 2L, terms = character()),
  b = list(items = y3, binary = TRUE, n_profiles = 2L, terms = c("x", "w")),
  c = list(items = y3, binary = FALSE, n_profiles = 2L, terms = character()),
  d = list(items = y3, binary = TRUE, n_profiles = 2L, terms = character()),
  e = list(items = y3, binary = FALSE, n_profiles = 3L, terms = character()))

# ---- the likelihood from the definition ---------------------------------------

# The initial logits (the last zero) and the logits of the moves (staying
# zero) that the coefficients named by `pick()` give.
chain_logits <- function(pick, n_profiles) {
  states <- seq_len(n_profiles)
  toward <- c(vapply(states[-n_profiles], \(k) pick(sprintf("destination.profile_%d", k)),
                     numeric(1)), 0)
  list(initial = c(vapply(states[-n_profiles], \(k) pick(sprintf("initial.profile_%d", k)),
                          numeric(1)), 0),
       move = outer(states, states, Vectorize(\(from, to) {
         if (from == to) return(0)
         pick(sprintf("transition.profile_%d->profile_%d", from, to)) + toward[[to]] -
           toward[[from]]
       })))
}

#' Log likelihood by integrating the product of the persons' path sums
#' @param data Long data: `person`, `cluster`, `time`, the items and the
#'   covariates (constant within a person).
#' @param theta Named coefficients, as coef() names them.
#' @param shape A list: `items`, `binary` (or continuous), `n_profiles`,
#'   `terms` (the covariates of the logits).
#' @param step Grid step of the trapezoid rule; the grid spans -8 to 8 in
#'   each effect.
#' @return The log likelihood.
random_logit_loglik <- function(data, theta, shape, step) {
  value <- function(name) if (name %in% names(theta)) theta[[name]] else 0
  n_profiles <- shape$n_profiles
  states <- seq_len(n_profiles)
  n_effects <- if (any(endsWith(names(theta), "effect_2"))) 2L else 1L
  terms <- c("(Intercept)", shape$terms)
  fixed <- lapply(terms, \(term) chain_logits(\(name) value(sprintf("%s.%s", name, term)),
                                              n_profiles))
  random <- lapply(seq_len(n_effects), \(effect) {
    chain_logits(\(name) value(sprintf("loading.%s.effect_%d", name, effect)), n_profiles)
  })
  data <- data[order(data$person, data$time), ]
  persons <- unique(data$person)
  occasions <- sort(unique(data$time))
  stopifnot("every person has every occasion" = nrow(data) == length(persons) * length(occasions),
            "the covariates are constant within a person" = all(vapply(shape$terms, \(term) {
              all(tapply(data[[term]], data$person, \(v) max(v) - min(v)) == 0)
            }, logical(1))))
  first <- data[data$time == occasions[1L], ]
  design <- cbind(1, as.matrix(first[shape$terms]))
  # density[person, occasion, state]
  density <- vapply(states, \(state) {
    by_item <- lapply(shape$items, \(item) {
      if (shape$binary) {
        p <- stats::plogis(value(sprintf("response.%s.profile_%d.1", item, state)))
        ifelse(data[[item]] == 1, p, 1 - p)
      } else {
        stats::dnorm(data[[item]], value(sprintf("mean.%s.profile_%d", item, state)),
                     exp(value(sprintf("log_sd.%s", item))))
      }
    })
    matrix(Reduce(`*`, by_item), length(persons), byrow = TRUE)
  }, matrix(0, length(persons), length(occasions)))
  paths <- as.matrix(expand.grid(rep(list(states), length(occasions))))
  path_density <- vapply(seq_len(nrow(paths)), \(row) {
    Reduce(`*`, lapply(seq_along(occasions), \(t) density[, t, paths[row, t]]))
  }, numeric(length(persons)))
  axis <- seq(-8, 8, by = step)
  nodes <- as.matrix(expand.grid(rep(list(axis), n_effects)))
  log_weight <- rowSums(stats::dnorm(nodes, log = TRUE)) + n_effects * log(step)
  # The part of each logit that the effects add, at every node.
  shift <- function(part) Reduce(`+`, lapply(seq_len(n_effects), \(e) part(random[[e]]) * nodes[, e]))
  initial_shift <- vapply(states, \(s) shift(\(r) r$initial[[s]]), numeric(nrow(nodes)))
  move_shift <- lapply(states, \(from) {
    vapply(states, \(to) shift(\(r) r$move[from, to]), numeric(nrow(nodes)))
  })
  softmax_rows <- function(logits) exp(logits - log(rowSums(exp(logits))))
  person_log_likelihood <- function(i) {
    own <- function(part) vapply(fixed, part, numeric(1)) %*% design[i, ]
    initial <- softmax_rows(sweep(initial_shift, 2L,
                                  vapply(states, \(s) own(\(f) f$initial[[s]]), numeric(1)), `+`))
    move <- lapply(states, \(from) {
      softmax_rows(sweep(move_shift[[from]], 2L,
                         vapply(states, \(to) own(\(f) f$move[from, to]), numeric(1)), `+`))
    })
    along <- vapply(seq_len(nrow(paths)), \(row) {
      path <- paths[row, ]
      Reduce(`*`, lapply(seq_along(path)[-1L], \(t) move[[path[t - 1L]]][, path[t]]),
             initial[, path[1L]]) * path_density[i, row]
    }, numeric(nrow(nodes)))
    log(rowSums(matrix(along, nrow(nodes))))
  }
  cluster_of <- first$cluster
  sum(vapply(unique(cluster_of), \(cluster) {
    members <- which(cluster_of == cluster)
    integrand <- Reduce(`+`, lapply(members, person_log_likelihood)) + log_weight
    max(integrand) + log(sum(exp(integrand - max(integrand))))
  }, numeric(1)))
}

test_that("the log likelihood is the integral of the product of the persons' path sums", {
  cases <- names(fits)
  # One effect: a grid step of 0.02 (801 nodes); two effects (ug, b): 0.1
  # (161 x 161 nodes). The integrand of a cluster of 20 persons is smooth on
  # that scale, and the trapezoid rule converges geometrically for it.
  independent <- vapply(cases, \(case) {
    two <- any(endsWith(names(coef(fits[[case]])), "effect_2"))
    random_logit_loglik(panels[[case]], coef(fits[[case]]), shapes[[case]],
                        step = if (two) 0.1 else 0.02)
  }, numeric(1))
  # latents integrates by adaptive Gauss-Hermite quadrature and settles its
  # rule to 1e-5 of the log likelihood; 1e-8 relative is 4e-5 to 1.5e-4 on
  # these log likelihoods.
  expect_reference(
    data.frame(case = cases,
               log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1))),
    data.frame(case = cases, log_likelihood = unname(independent)),
    reference = "independent: trapezoid integral over the cluster effects of the persons' path sums, base R, at coef()",
    covers = c("lta()", "logLik.multilpa_random_lta()", "coef.multilpa_random_lta()"),
    quantity = "log likelihood at the estimates", tolerance = 1e-8, measure = "relative",
    key = "case",
    note = "Cases ug (User's Guide example 10.12) and a to e of test-lta-random-logits.R.")
})

# ---- recovery -----------------------------------------------------------------
# Data drawn here from the model's definition. Each estimate of coef() must
# lie within four of its standard errors (observed information) of the
# parameter that generated the data: a two-sided test at about 6e-5 per
# parameter, fixed before the first run. 150 clusters of 20 persons: the
# standard error of a loading is about 0.15 and of a logit 0.1 to 0.15.
# The labels of the two profiles and the sign of the effect are arbitrary:
# the generating parameters are named for the assignment nearest the
# estimates.
recovery_designs <- list(
  destination = list(
    label = "binary items, 3 occasions, random destination logit, 150 clusters of 20",
    n_clusters = 150L, cluster_size = 20L, n_occasions = 3L, binary = TRUE,
    measurement = rbind(c(-1.4, -1.2, -1.5), c(1.4, 1.5, 1.2)),
    initial = 0.3, move = c(-1.0, -0.8), kind = "destination", loading = 0.8),
  initial = list(
    label = "continuous items, 2 occasions, random initial logit, 150 clusters of 20",
    n_clusters = 150L, cluster_size = 20L, n_occasions = 2L, binary = FALSE,
    measurement = rbind(c(-1, -1.2, -0.8), c(1, 0.8, 1.2)), sd = c(1, 0.9, 1.1),
    initial = 0.2, move = c(-0.9, -1.1), kind = "initial", loading = 0.9))

# `move`: the logits of 1 -> 2 and of 2 -> 1 against staying. A destination
# effect g on profile 1 moves 1 -> 2 by -g z and 2 -> 1 by g z.
draw_cluster_panel <- function(design, seed) {
  set.seed(seed)
  n <- design$n_clusters * design$cluster_size
  cluster <- rep(seq_len(design$n_clusters), each = design$cluster_size)
  z <- stats::rnorm(design$n_clusters)[cluster]
  on_initial <- (design$kind == "initial") * design$loading * z
  on_move <- (design$kind == "destination") * design$loading * z
  first <- 2L - (stats::runif(n) < stats::plogis(design$initial + on_initial))
  leave <- cbind(stats::plogis(design$move[1L] - on_move), stats::plogis(design$move[2L] + on_move))
  states <- Reduce(\(state, occasion) {
    ifelse(stats::runif(n) < leave[cbind(seq_len(n), state)], 3L - state, state)
  }, seq_len(design$n_occasions - 1L), accumulate = TRUE, init = first)
  items <- sprintf("y%d", seq_len(ncol(design$measurement)))
  do.call(rbind, lapply(seq_len(design$n_occasions), \(t) {
    location <- design$measurement[states[[t]], , drop = FALSE]
    values <- if (design$binary) {
      matrix(stats::rbinom(length(location), 1L, stats::plogis(location)), n)
    } else {
      matrix(stats::rnorm(length(location), location, rep(design$sd, each = n)), n)
    }
    data.frame(person = seq_len(n), cluster = cluster, time = t, `colnames<-`(values, items))
  }))
}
# The generating parameters under the names of coef() when fitted profile j
# is generating profile `state_of[j]` and the fitted effect is `sign` times
# the generating one. Exchanging the profiles changes the sign of the
# initial logit and of the loading, and exchanges the two moves.
cluster_truth <- function(design, state_of, sign) {
  items <- sprintf("y%d", seq_len(ncol(design$measurement)))
  exchanged <- state_of[1L] == 2L
  flip <- if (exchanged) -1 else 1
  location <- as.vector(design$measurement[state_of, ])
  c(stats::setNames(location, sprintf(if (design$binary) "response.%s.profile_%d.1" else
    "mean.%s.profile_%d", rep(items, each = 2L), rep(1:2, times = length(items)))),
    if (!design$binary) stats::setNames(log(design$sd), sprintf("log_sd.%s", items)),
    "initial.profile_1.(Intercept)" = flip * design$initial,
    "transition.profile_1->profile_2.(Intercept)" = design$move[state_of[1L]],
    "transition.profile_2->profile_1.(Intercept)" = design$move[state_of[2L]],
    stats::setNames(sign * flip * design$loading,
                    sprintf("loading.%s.profile_1.effect_1", design$kind)))
}

test_that("lta(random_logits = ) recovers the parameters that generated the data", {
  assignments <- expand.grid(first = 1:2, sign = c(1, -1))
  invisible(lapply(names(recovery_designs), \(name) {
    design <- recovery_designs[[name]]
    items <- sprintf("y%d", seq_len(ncol(design$measurement)))
    invisible(lapply(c(401L, 402L, 403L), \(seed) {
      panel <- draw_cluster_panel(design, seed)
      fit <- if (design$binary) {
        fit_case(panel, items, categorical = items, random_logits = design$kind)
      } else {
        fit_case(panel, items, variance_model = "equal", random_logits = design$kind)
      }
      estimates <- coef(fit)
      errors <- sqrt(diag(vcov(fit)))
      candidates <- Map(\(first, sign) cluster_truth(design, c(first, 3L - first), sign),
                        assignments$first, assignments$sign)
      stopifnot("coef() names every generating parameter" =
                  setequal(names(candidates[[1L]]), names(estimates)))
      distance <- vapply(candidates, \(truth) sum((estimates[names(truth)] - truth)^2),
                         numeric(1))
      truth <- candidates[[which.min(distance)]]
      invisible(lapply(names(truth), \(parameter) {
        expect_reference(
          estimates[[parameter]], truth[[parameter]],
          reference = "independent: recovery of the parameters of data drawn in base R from the model",
          covers = c("lta()", "coef.multilpa_random_lta()"),
          quantity = sprintf("%s: %s, seed %d", design$label, parameter, seed),
          tolerance = 4 * errors[[parameter]],
          note = "Four standard errors of the estimate (observed information), fixed before the run.")
      }))
    }))
  }))
})
