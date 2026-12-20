# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(cluster = , random_logits = ): normal random effects of the clusters on
# the initial and the transition logits (R/lta-random-logits.R; ledger row
# LTA-09). References:
#   Mplus 9.1.1        User's Guide example 10.12 (100 clusters of 20, four
#                      binary items at two occasions, a within and a between
#                      covariate, random intercepts of c1#1 and c2#1 with the
#                      second regressed on the first): the posted run (its
#                      default integration, 15 points of the STANDARD rule
#                      per dimension) and the same model under
#                      INTEGRATION = GAUSSHERMITE(15) and (30),
#                      fixtures/lta-random-logits-mplus.json.
#   Mplus 9.1.1 Demo   three items at two occasions (the Demo's six dependent
#                      variables): a (a random intercept of c2#1), b (the
#                      structure of 10.12; the second variance is estimated
#                      at zero), c (continuous items, a random intercept of
#                      c1#1), fixtures/lta-random-logits-mplus-demo.json.
#   Latent GOLD 6.1    a dynamic latent variable with group-level continuous
#                      factors: a, b, c, d (three occasions, a loading per
#                      move) and e (three profiles, three occasions, a
#                      loading per destination),
#                      fixtures/lta-random-logits-latentgold.json.
# Each program prints its own parameters; each is a function of coef() (a
# variance the square of a loading, Mplus's between-level slope a ratio of
# two), so latents' value and its standard error by the delta method (the
# Jacobian by central differences) are compared with the printed ones. The
# labels of the profiles and the signs of the factors are matched to the
# reference's (the assignment with the nearest estimates).
# Tolerances are stated at each comparison: half a unit of the reference's
# last printed place (Mplus three decimals, Latent GOLD four) plus what the
# comparison showed. Mplus's MLR errors are compared with latents' robust
# errors times sqrt((G - 1) / G) for G clusters (latents' sandwich carries
# G / (G - 1), Mplus's does not); Latent GOLD's standard errors with the
# observed information.

mplus_ug <- reference_fixture("fixtures/lta-random-logits-mplus.json")
mplus_demo <- reference_fixture("fixtures/lta-random-logits-mplus-demo.json")
latentgold <- reference_fixture("fixtures/lta-random-logits-latentgold.json")
covers <- c("lta()", "coef.multilpa_random_lta()", "logLik.multilpa_random_lta()")
covers_se <- c("lta()", "vcov.multilpa_random_lta()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/lta-random-%s.csv", name)))
}
# Example 10.12's file has one record per person; lta() takes one per person
# and occasion.
read_ug <- function() {
  wide <- utils::read.table(reference_data("data/lta-random-ex10.12.dat"),
                            col.names = c(paste0("u1", 1:4), paste0("u2", 1:4), "x", "w",
                                          "dum1", "dum2", "cluster"))
  wide$person <- seq_len(nrow(wide))
  occasions <- lapply(1:2, function(time) {
    block <- wide[paste0("u", time, 1:4)]
    names(block) <- paste0("y", 1:4)
    cbind(block, wide[c("x", "w", "cluster", "person")], time = time)
  })
  do.call(rbind, occasions)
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
# Case b's second variance is on its boundary, which the fit announces.
fits <- list(
  ug = fit_case(read_ug(), y4, categorical = y4, random_logits = both,
                initial_covariates = c("x", "w"), transition_covariates = c("x", "w"),
                constraints = destination(c("x", "w"))),
  a = fit_case(read_case("a"), y3, categorical = y3, random_logits = "destination"),
  b = quietly(
    fit_case(read_case("b"), y3, categorical = y3, random_logits = both,
             initial_covariates = c("x", "w"), transition_covariates = c("x", "w"),
             constraints = destination(c("x", "w"))),
    classes = "latents_random_boundary"),
  c = fit_case(read_case("c"), y3, variance_model = "equal", random_logits = "initial"),
  d = fit_case(read_case("d"), y3, categorical = y3, random_logits = "transition"),
  e = fit_case(read_case("e"), y3, n_profiles = 3L, variance_model = "equal",
               random_logits = "destination"))

# --- the programs' parameters as functions of coef() -------------------------

# A coefficient by name, zero when the model has none.
value <- function(theta, name) if (name %in% names(theta)) theta[[name]] else 0
items_of <- function(fit) c(fit$categorical, fit$continuous)

# The logits of a fit as the programs' layouts need them: `initial` (S, the
# last zero) and `move` (S x S, the diagonal zero) for a term, and the
# loadings of an effect on them.
logits <- function(theta, n_profiles, term) {
  states <- seq_len(n_profiles)
  initial <- c(vapply(states[-n_profiles], function(k) {
    value(theta, sprintf("initial.profile_%d.%s", k, term))
  }, numeric(1)), 0)
  toward <- c(vapply(states[-n_profiles], function(k) {
    value(theta, sprintf("destination.profile_%d.%s", k, term))
  }, numeric(1)), 0)
  move <- outer(states, states, Vectorize(function(from, to) {
    if (from == to) return(0)
    value(theta, sprintf("transition.profile_%d->profile_%d.%s", from, to, term)) +
      toward[[to]] - toward[[from]]
  }))
  list(initial = initial, move = move)
}
loadings <- function(theta, n_profiles, effect) {
  states <- seq_len(n_profiles)
  load <- function(name) value(theta, sprintf("loading.%s.effect_%d", name, effect))
  initial <- c(vapply(states[-n_profiles], function(k) {
    load(sprintf("initial.profile_%d", k))
  }, numeric(1)), 0)
  toward <- c(vapply(states[-n_profiles], function(k) {
    load(sprintf("destination.profile_%d", k))
  }, numeric(1)), 0)
  move <- outer(states, states, Vectorize(function(from, to) {
    if (from == to) return(0)
    load(sprintf("transition.profile_%d->profile_%d", from, to)) + toward[[to]] - toward[[from]]
  }))
  list(initial = initial, move = move)
}

# Mplus, two profiles, `profile` the one that is its class 1:
#   logit P(c1 = 1)      = c1_intercept + c1_on_x x + c1_on_w w + u1
#   logit P(c2 = 1 | c1) = c2_intercept + c2_on_c1 [c1 = 1] + c2_on_x x + c2_on_w w + u2
#   u2 = between_c2_on_c1 (u1 + c1_on_w w) + e, var(u1) = variance_c1,
#   var(e) = variance_c2
# (without the regression of u2 on u1 the variance of the one random
# intercept). A threshold is minus the logit of category 1.
mplus_values <- function(fit, profile) {
  other <- 3L - profile
  items <- items_of(fit)
  function(theta) {
    term <- function(name) {
      here <- logits(theta, 2L, name)
      c(here$initial[[profile]] - here$initial[[other]], here$move[other, profile],
        -here$move[profile, other] - here$move[other, profile])
    }
    intercept <- term("(Intercept)")
    first <- loadings(theta, 2L, 1L)
    second <- loadings(theta, 2L, 2L)
    start <- first$initial[[profile]] - first$initial[[other]]
    toward <- c(first$move[other, profile], second$move[other, profile])
    measurement <- unlist(lapply(seq_along(items), function(i) {
      item <- items[[i]]
      classes <- c(profile, other)
      c(stats::setNames(-vapply(classes, function(k) {
          value(theta, sprintf("response.%s.profile_%d.1", item, k))
        }, numeric(1)), sprintf("threshold_item%d_class_%d", i, 1:2)),
        stats::setNames(vapply(classes, function(k) {
          value(theta, sprintf("mean.%s.profile_%d", item, k))
        }, numeric(1)), sprintf("mean_item%d_class_%d", i, 1:2)),
        stats::setNames(exp(2 * value(theta, sprintf("log_sd.%s", item))),
                        sprintf("variance_item%d", i)))
    }))
    both_kinds <- any(startsWith(names(theta), "loading.initial")) &&
      any(startsWith(names(theta), "loading.destination"))
    c(c1_intercept = intercept[[1L]], c2_intercept = intercept[[2L]],
      c2_on_c1 = intercept[[3L]], c1_on_x = term("x")[[1L]], c2_on_x = term("x")[[2L]],
      # The random intercept of c2#1 is regressed on that of c1#1, which
      # carries w: Mplus's slope of w is what is left of the effect.
      c1_on_w = term("w")[[1L]],
      c2_on_w = term("w")[[2L]] -
        (if (both_kinds) toward[[1L]] / start * term("w")[[1L]] else 0),
      variance_c1 = start^2,
      between_c2_on_c1 = if (both_kinds) toward[[1L]] / start else 0,
      variance_c2 = if (both_kinds) toward[[2L]]^2 else toward[[1L]]^2,
      measurement)
  }
}

# Latent GOLD with `parameters=first`, `order` the profiles that are its
# states 1, 2, ... and `signs` the signs of its factors against latents'
# effects: an initial logit is against state 1, a transition logit against
# staying, a term without an origin moves the log odds of a state against
# state 1 from every origin, a term by origin those from that origin.
latentgold_values <- function(fit, order, signs) {
  n_profiles <- length(order)
  items <- items_of(fit)
  states <- seq_len(n_profiles)
  function(theta) {
    block <- function(here, label) {
      pairs <- expand.grid(to = states, from = states)
      pairs <- pairs[pairs$from != pairs$to, ]
      by_origin <- expand.grid(to = states[-1L], from = states)
      contrast <- here$move[cbind(order[by_origin$from], order[by_origin$to])] -
        here$move[cbind(order[by_origin$from], order[[1L]])]
      c(stats::setNames(here$initial[order[-1L]] - here$initial[[order[[1L]]]],
                        sprintf("initial_%ss%d", label, states[-1L])),
        stats::setNames(here$move[cbind(order[pairs$from], order[pairs$to])],
                        sprintf("move_%d%d", pairs$from, pairs$to)),
        # From every origin the same: read from origin 1.
        stats::setNames(here$move[order[[1L]], order[-1L]],
                        sprintf("destination_%ss%d", label, states[-1L])),
        stats::setNames(contrast,
                        sprintf("origin_%sr%d_s%d", label, by_origin$from, by_origin$to)))
    }
    intercept <- block(logits(theta, n_profiles, "(Intercept)"), "")
    covariates <- unlist(lapply(c("x", "w"), function(term) {
      out <- block(logits(theta, n_profiles, term), paste0(term, "_"))
      out[!startsWith(names(out), "move_")]
    }))
    two <- any(endsWith(names(theta), "effect_2"))
    factors <- unlist(lapply(seq_len(1L + two), function(effect) {
      out <- signs[[effect]] * block(loadings(theta, n_profiles, effect),
                                    if (two) sprintf("gcf%d_", effect) else "gcf_")
      out[!startsWith(names(out), "move_")]
    }))
    measurement <- unlist(lapply(items, function(item) {
      c(stats::setNames(vapply(order, function(k) {
          value(theta, sprintf("response.%s.profile_%d.1", item, k))
        }, numeric(1)), sprintf("item_%s_s%d", item, states)),
        stats::setNames(vapply(order, function(k) {
          value(theta, sprintf("mean.%s.profile_%d", item, k))
        }, numeric(1)), sprintf("mean_%s_s%d", item, states)),
        stats::setNames(exp(2 * value(theta, sprintf("log_sd.%s", item))),
                        paste0("variance_", item)))
    }))
    c(intercept[!startsWith(names(intercept), "destination_") &
                  !startsWith(names(intercept), "origin_")],
      covariates, factors, measurement)
  }
}

# The reference's rows as a function of coef(), under the assignment of
# labels and signs that brings latents' values nearest to the printed ones.
permutations <- function(n) {
  if (n == 1L) return(list(1L))
  unlist(lapply(seq_len(n), function(first) {
    lapply(permutations(n - 1L), function(rest) c(first, seq_len(n)[-first][rest]))
  }), recursive = FALSE)
}
reference_function <- function(fit, rows, program) {
  theta <- coef(fit)
  candidates <- if (identical(program, "Mplus")) {
    lapply(1:2, function(profile) mplus_values(fit, profile))
  } else {
    choices <- expand.grid(order = seq_along(permutations(fit$n_profiles)),
                           first = c(1, -1), second = c(1, -1))
    lapply(seq_len(nrow(choices)), function(i) {
      latentgold_values(fit, permutations(fit$n_profiles)[[choices$order[[i]]]],
                        c(choices$first[[i]], choices$second[[i]]))
    })
  }
  stopifnot("every reference row is a function of coef()" =
              all(rows$parameter %in% names(candidates[[1L]](theta))))
  distance <- vapply(candidates, function(f) sum((f(theta)[rows$parameter] - rows$estimate)^2),
                     numeric(1))
  nearest <- candidates[[which.min(distance)]]
  function(theta) nearest(theta)[rows$parameter]
}
jacobian <- function(f, at) {
  vapply(seq_along(at), function(i) {
    step <- 1e-6 * max(1, abs(at[[i]]))
    (f(replace(at, i, at[[i]] + step)) - f(replace(at, i, at[[i]] - step))) / (2 * step)
  }, numeric(length(f(at))))
}

# latents' value and standard error (delta method) of each reference row. A
# variance on its boundary has no standard error in latents.
latents_rows <- function(fit, rows, program, vcov_type, scale = 1) {
  f <- reference_function(fit, rows, program)
  theta <- coef(fit)
  slopes <- jacobian(f, theta)
  covariance <- stats::vcov(fit, type = vcov_type)
  held <- is.na(diag(covariance))
  covariance[held, ] <- 0
  covariance[, held] <- 0
  se <- scale * sqrt(diag(slopes %*% covariance %*% t(slopes)))
  on_boundary <- rowSums(abs(slopes[, held, drop = FALSE])) > 0 |
    (abs(f(theta)) < 1e-12 & grepl("^variance_c", rows$parameter))
  data.frame(estimate = unname(f(theta)), se = ifelse(on_boundary, NA_real_, se))
}

# Mplus's MLR scaling correction factor, trace(A^-1 B) / p for the observed
# information A, the clusters' score products B and p free parameters:
# latents' robust covariance is A^-1 B A^-1 G / (G - 1).
scaling_factor <- function(fit) {
  clusters <- fit$n_clusters
  observed <- stats::vcov(fit, type = "observed")
  sum(diag(stats::vcov(fit, type = "robust") %*% solve(observed))) * (clusters - 1) / clusters /
    nrow(observed)
}

# latents' log likelihood at the reference's printed estimates: the point
# whose reference parameters are the printed ones (Newton steps from the
# estimates on the square system), under latents' own adaptive rule.
likelihood_at_reference <- function(fit, rows, program) {
  f <- reference_function(fit, rows, program)
  point <- Reduce(function(theta, step) {
    theta + qr.solve(jacobian(f, theta), rows$estimate - f(theta))
  }, seq_len(6L), coef(fit))
  stopifnot("the printed estimates are reached" = max(abs(f(point) - rows$estimate)) < 1e-8)
  latents:::.lrl_evaluate(fit$spec, point,
                          latents:::.lrl_locate(fit$spec, point))$log_likelihood
}

half_place <- function(decimals) 0.5 * 10^-decimals
cluster_scale <- function(fit) sqrt((fit$n_clusters - 1) / fit$n_clusters)
rows_of <- function(fixture, case) fixture$parameters[fixture$parameters$case == case, ]
fit_of <- function(fixture, case) fixture$fit[fixture$fit$case == case, ]

compare_program <- function(case, fixture, reference, vcov_type, decimals,
                            estimate_slack, se_slack, likelihood_slack = 1e-4,
                            fit = fits[[case]]) {
  scale <- if (identical(vcov_type, "robust")) cluster_scale(fit) else 1
  fit_row <- fit_of(fixture, case)
  rows <- rows_of(fixture, case)
  expect_reference(fit$log_likelihood, fit_row$log_likelihood, reference, covers,
                   paste(case, "log likelihood"),
                   tolerance = half_place(decimals) + likelihood_slack)
  expect_reference(fit$n_parameters, fit_row$n_parameters, reference, covers,
                   paste(case, "free parameters"), tolerance = 0)
  ours <- latents_rows(fit, rows, reference, vcov_type, scale)
  expect_reference(ours$estimate, rows$estimate, reference, covers,
                   paste(case, "estimates"), tolerance = half_place(decimals) + estimate_slack,
                   key = rows$parameter)
  reported <- !is.na(ours$se)
  expect_reference(ours$se[reported], rows$se[reported], reference, covers_se,
                   paste(case, "standard errors"), tolerance = half_place(decimals) + se_slack,
                   key = rows$parameter[reported])
  invisible(ours)
}

# The variance of a random coefficient as get_results() gives it, with the
# robust error on Mplus's scale.
variance_row <- function(fit, coefficient) {
  table <- get_results(fit, "random_variances", vcov_type = "robust")
  row <- table[table$coefficient == coefficient & table$parameter == "variance", ]
  c(row$estimate, row$standard_error * cluster_scale(fit))
}
mplus_tolerance <- half_place(3L) + 1e-4
integration <- paste(
  "The posted run integrates by Mplus's default rule (INTEGRATION = STANDARD, 15 points per",
  "dimension) at its default convergence criteria; latents integrates by adaptive",
  "Gauss-Hermite quadrature. Two of the eighteen estimates are one unit of the third decimal",
  "away (0.965 against 0.9644, 1.183 against 1.1822); under INTEGRATION = GAUSSHERMITE(15)",
  "and (30) with tight criteria Mplus prints latents' values (0.964, 1.182).")

test_that("User's Guide example 10.12 under Gauss-Hermite integration: Mplus 9.1.1", {
  fit <- fits$ug
  expect_true(fit$converged)
  invisible(lapply(c("ug_gh15", "ug_gh30"), function(case) {
    # Shown: log likelihood 4.4e-4 from the three printed decimals, estimates
    # within 5.1e-4, standard errors within 4.7e-4.
    compare_program(case, mplus_ug, "Mplus", "robust", decimals = 3L, estimate_slack = 1e-4,
                    se_slack = 1e-4, fit = fit)
    fit_row <- fit_of(mplus_ug, case)
    # Shown: 0.97100 against 0.9710.
    expect_reference(scaling_factor(fit), fit_row$scaling, "Mplus", covers_se,
                     paste(case, "MLR scaling correction factor"),
                     tolerance = half_place(4L) + 2e-5)
    # Mplus's criteria count the 2000 persons, as `bic` does.
    expect_reference(c(stats::AIC(fit), stats::BIC(fit)), c(fit_row$aic, fit_row$bic), "Mplus",
                     covers, paste(case, "AIC and BIC"), tolerance = half_place(3L) + 1e-3,
                     key = c("aic", "bic"))
    # latents' own integral at the estimates Mplus prints.
    expect_reference(likelihood_at_reference(fit, rows_of(mplus_ug, case), "Mplus"),
                     fit_row$log_likelihood, "Mplus", covers,
                     paste(case, "log likelihood at Mplus's printed estimates"),
                     tolerance = half_place(3L) + 5e-4)
  }))
  rows <- rows_of(mplus_ug, "ug_gh30")
  expect_reference(variance_row(fit, "initial.profile_1"),
                   unlist(rows[rows$parameter == "variance_c1", c("estimate", "se")]), "Mplus",
                   c("lta()", "get_results.multilpa_random_lta()"),
                   "ug_gh30 variance of the initial logit in random_variances",
                   tolerance = mplus_tolerance, key = c("estimate", "se"))
})

test_that("User's Guide example 10.12 as posted: Mplus 9.1.1, its default integration", {
  fit <- fits$ug
  fit_row <- fit_of(mplus_ug, "ug")
  rows <- rows_of(mplus_ug, "ug")
  expect_reference(fit$log_likelihood, fit_row$log_likelihood, "Mplus", covers,
                   "ug log likelihood", tolerance = half_place(3L) + 1e-4)
  expect_reference(fit$n_parameters, fit_row$n_parameters, "Mplus", covers,
                   "ug free parameters", tolerance = 0)
  ours <- latents_rows(fit, rows, "Mplus", "robust", cluster_scale(fit))
  expect_known_difference(ours$estimate, rows$estimate, "Mplus", covers, "ug estimates",
                          tolerance = mplus_tolerance, key = rows$parameter,
                          reason = integration,
                          agrees_with = "Mplus INTEGRATION = GAUSSHERMITE(15) and (30)")
  # Shown: at most 8.4e-4, 0.003 standard errors.
  expect_lt(max(abs(ours$estimate - rows$estimate)), 1.5e-3)
  expect_lt(max(abs(ours$estimate - rows$estimate) / rows$se), 0.01)
  expect_reference(ours$se, rows$se, "Mplus", covers_se, "ug standard errors",
                   tolerance = mplus_tolerance, key = rows$parameter)
  expect_reference(scaling_factor(fit), fit_row$scaling, "Mplus", covers_se,
                   "ug MLR scaling correction factor", tolerance = half_place(4L) + 2e-5)
})

test_that("random intercepts of the class variables: Mplus 9.1.1 Demo", {
  invisible(lapply(c("a", "c"), function(case) {
    fit <- fits[[case]]
    expect_true(fit$converged)
    # Shown: log likelihoods within 4.1e-4 of the three printed decimals,
    # estimates within 4.6e-4, standard errors within 4.9e-4.
    compare_program(case, mplus_demo, "Mplus", "robust", decimals = 3L, estimate_slack = 1e-4,
                    se_slack = 1e-4)
    fit_row <- fit_of(mplus_demo, case)
    # Shown: 1.05002 against 1.0500, 0.91405 against 0.9140.
    expect_reference(scaling_factor(fit), fit_row$scaling, "Mplus", covers_se,
                     paste(case, "MLR scaling correction factor"),
                     tolerance = half_place(4L) + 6e-5)
    expect_reference(likelihood_at_reference(fit, rows_of(mplus_demo, case), "Mplus"),
                     fit_row$log_likelihood, "Mplus", covers,
                     paste(case, "log likelihood at Mplus's printed estimates"),
                     tolerance = half_place(3L) + 5e-4)
  }))
  rows <- rows_of(mplus_demo, "a")
  expect_reference(variance_row(fits$a, "destination.profile_1"),
                   unlist(rows[rows$parameter == "variance_c2", c("estimate", "se")]), "Mplus",
                   c("lta()", "get_results.multilpa_random_lta()"),
                   "a variance of the destination logit in random_variances",
                   tolerance = mplus_tolerance, key = c("estimate", "se"))
})

test_that("a variance estimated at zero: Mplus 9.1.1 Demo", {
  fit <- fits$b
  expect_true(fit$converged)
  # The second effect is on its boundary: its loading is reported as zero
  # without a standard error; Mplus prints 0.000 (0.000), Latent GOLD 0.0000
  # with an error of 0.3543. The other errors are compared.
  expect_identical(length(fit$held_effects), 1L)
  mplus <- compare_program("b", mplus_demo, "Mplus", "robust", decimals = 3L,
                           estimate_slack = 1e-4, se_slack = 1e-4)
  expect_identical(sum(is.na(mplus$se)), 1L)
})

test_that("a variance estimated at zero: Latent GOLD 6.1", {
  gold <- compare_program("b", latentgold, "Latent GOLD", "observed", decimals = 4L,
                          estimate_slack = 2e-5, se_slack = 2e-5)
  expect_identical(sum(is.na(gold$se)), 1L)
})

test_that("group-level continuous factors on the Markov logits: Latent GOLD 6.1", {
  invisible(lapply(c("a", "c", "d", "e"), function(case) {
    expect_true(fits[[case]]$converged)
    # Shown: log likelihoods within 1.9e-5 of the four printed decimals,
    # estimates within 5.0e-5, standard errors within 4.9e-5.
    compare_program(case, latentgold, "Latent GOLD", "observed", decimals = 4L,
                    estimate_slack = 2e-5, se_slack = 2e-5)
    expect_reference(likelihood_at_reference(fits[[case]], rows_of(latentgold, case),
                                             "Latent GOLD"),
                     fit_of(latentgold, case)$log_likelihood, "Latent GOLD", covers,
                     paste(case, "log likelihood at Latent GOLD's printed estimates"),
                     tolerance = half_place(4L) + 5e-5)
  }))
})

# --- the methods of the fit: summary(), its tables, nobs(), confint() ---------
#
# The same fits and the same printed numbers, read through the methods a user
# calls. A probability of the `responses` table is plogis(-threshold) of
# Mplus's threshold (slope at most 1/4, so a quarter of the threshold's
# tolerance) and plogis() of Latent GOLD's logit; a variance of the
# `profiles` table is the square of its standard deviation. The profiles are
# matched to the program's classes by the nearest values.

# The rows of a program named `<prefix><item>_<class word><class>`, as a matrix
# of items by classes.
printed_matrix <- function(rows, pattern) {
  found <- regmatches(rows$parameter, regexec(pattern, rows$parameter))
  kept <- lengths(found) > 0L
  item <- vapply(found[kept], `[[`, character(1), 2L)
  class <- as.integer(vapply(found[kept], `[[`, character(1), 3L))
  items <- unique(item)
  out <- matrix(NA_real_, length(items), max(class), dimnames = list(items, NULL))
  out[cbind(match(item, items), class)] <- rows$estimate[kept]
  out
}
# A table's column as items by profiles, the profiles in the order nearest
# the program's classes.
table_matrix <- function(table, column, printed) {
  profiles <- sort(unique(table$profile))
  items <- unique(table$indicator)
  ours <- vapply(profiles, function(profile) {
    table[[column]][match(paste(items, profile), paste(table$indicator, table$profile))]
  }, numeric(length(items)))
  orders <- permutations(length(profiles))
  distance <- vapply(orders, function(order) sum((ours[, order, drop = FALSE] - printed)^2),
                     numeric(1))
  unname(ours[, orders[[which.min(distance)]], drop = FALSE])
}
# The number of units Mplus's criteria count: BIC - AIC = p (log n - 2).
implied_units <- function(fit_row) {
  exp((fit_row$bic - fit_row$aic) / fit_row$n_parameters + 2)
}

test_that("summary() and its tables carry Mplus 9.1.1's results of example 10.12", {
  fit <- fits$ug
  fit_row <- fit_of(mplus_ug, "ug_gh30")
  rows <- rows_of(mplus_ug, "ug_gh30")
  summarised <- summary(fit, vcov_type = "robust")
  expect_s3_class(summarised, "summary_multilpa_random_lta")
  expect_reference(c(summarised$log_likelihood, summarised$aic, summarised$bic),
                   c(fit_row$log_likelihood, fit_row$aic, fit_row$bic), "Mplus",
                   c("lta()", "summary.multilpa_random_lta()"),
                   "ug_gh30 log likelihood, AIC and BIC in summary()",
                   tolerance = half_place(3L) + 1e-3, key = c("log_likelihood", "aic", "bic"))
  expect_reference(summarised$n_parameters, fit_row$n_parameters, "Mplus",
                   c("lta()", "summary.multilpa_random_lta()"),
                   "ug_gh30 free parameters in summary()", tolerance = 0)
  # The variance of the initial logit, with the robust error on Mplus's scale.
  variances <- get_results(summarised, "random_variances")
  variance <- variances[variances$coefficient == "initial.profile_1" &
                          variances$parameter == "variance", ]
  expect_reference(c(variance$estimate, variance$standard_error * cluster_scale(fit)),
                   unlist(rows[rows$parameter == "variance_c1", c("estimate", "se")]), "Mplus",
                   c("lta()", "get_results.summary_multilpa_random_lta()"),
                   "ug_gh30 variance of the initial logit in the summary's random_variances",
                   tolerance = mplus_tolerance, key = c("estimate", "se"))
  # P(u = 1 | class) = plogis(-threshold).
  printed <- stats::plogis(-printed_matrix(rows, "^threshold_(item[0-9]+)_class_([0-9]+)$"))
  responses <- get_results(summarised, "responses")
  responses <- responses[responses$category == "1", ]
  expect_reference(table_matrix(responses, "probability", printed), unname(printed), "Mplus",
                   c("lta()", "get_results.summary_multilpa_random_lta()"),
                   "ug_gh30 response probabilities in the summary's responses",
                   tolerance = mplus_tolerance / 4)
  criteria <- as.data.frame(summarised, what = "information_criteria")
  expect_reference(c(criteria$log_likelihood, criteria$aic, criteria$bic),
                   c(fit_row$log_likelihood, fit_row$aic, fit_row$bic), "Mplus",
                   c("lta()", "as.data.frame.summary_multilpa_random_lta()"),
                   "ug_gh30 log likelihood, AIC and BIC in the summary's information_criteria",
                   tolerance = half_place(3L) + 1e-3, key = c("log_likelihood", "aic", "bic"))
  expect_reference(criteria$n_parameters, fit_row$n_parameters, "Mplus",
                   c("lta()", "as.data.frame.summary_multilpa_random_lta()"),
                   "ug_gh30 free parameters in the summary's information_criteria",
                   tolerance = 0)
})

test_that("the summaries of the Demo cases carry Mplus 9.1.1 Demo's results", {
  invisible(lapply(c("a", "c"), function(case) {
    fit <- fits[[case]]
    fit_row <- fit_of(mplus_demo, case)
    summarised <- summary(fit)
    expect_reference(c(summarised$log_likelihood, summarised$aic, summarised$bic),
                     c(fit_row$log_likelihood, fit_row$aic, fit_row$bic), "Mplus",
                     c("lta()", "summary.multilpa_random_lta()"),
                     paste(case, "log likelihood, AIC and BIC in summary()"),
                     tolerance = half_place(3L) + 1e-3, key = c("log_likelihood", "aic", "bic"))
    criteria <- as.data.frame(summarised, what = "information_criteria")
    expect_reference(c(criteria$log_likelihood, criteria$aic, criteria$bic),
                     c(fit_row$log_likelihood, fit_row$aic, fit_row$bic), "Mplus",
                     c("lta()", "as.data.frame.summary_multilpa_random_lta()"),
                     paste(case, "log likelihood, AIC and BIC in the summary's information_criteria"),
                     tolerance = half_place(3L) + 1e-3, key = c("log_likelihood", "aic", "bic"))
  }))
  rows <- rows_of(mplus_demo, "a")
  printed <- stats::plogis(-printed_matrix(rows, "^threshold_(item[0-9]+)_class_([0-9]+)$"))
  responses <- get_results(summary(fits$a), "responses")
  responses <- responses[responses$category == "1", ]
  expect_reference(table_matrix(responses, "probability", printed), unname(printed), "Mplus",
                   c("lta()", "get_results.summary_multilpa_random_lta()"),
                   "a response probabilities in the summary's responses",
                   tolerance = mplus_tolerance / 4)
})

test_that("as.data.frame() carries Latent GOLD 6.1's measurement parameters", {
  covers_table <- c("lta()", "as.data.frame.multilpa_random_lta()")
  # Binary items (a, d): P(y = 1 | state) = plogis(logit).
  invisible(lapply(c("a", "d"), function(case) {
    rows <- rows_of(latentgold, case)
    printed <- stats::plogis(printed_matrix(rows, "^item_(y[0-9]+)_s([0-9]+)$"))
    responses <- as.data.frame(fits[[case]], what = "responses")
    responses <- responses[responses$category == "1", ]
    expect_reference(table_matrix(responses, "probability", printed), unname(printed),
                     "Latent GOLD", covers_table,
                     paste(case, "response probabilities in as.data.frame(what = \"responses\")"),
                     tolerance = (half_place(4L) + 2e-5) / 4)
  }))
  # Continuous items (c two profiles, e three): the means, and the shared
  # variance as the square of the table's standard deviation.
  invisible(lapply(c("c", "e"), function(case) {
    rows <- rows_of(latentgold, case)
    printed <- printed_matrix(rows, "^mean_(y[0-9]+)_s([0-9]+)$")
    profiles <- as.data.frame(fits[[case]], what = "profiles")
    expect_reference(table_matrix(profiles, "mean", printed), unname(printed), "Latent GOLD",
                     covers_table,
                     paste(case, "profile means in as.data.frame(what = \"profiles\")"),
                     tolerance = half_place(4L) + 2e-5)
    variances <- rows[grepl("^variance_y[0-9]+$", rows$parameter), ]
    first <- profiles[profiles$profile == profiles$profile[[1L]], ]
    ours <- first$standard_deviation[match(sub("^variance_", "", variances$parameter),
                                          first$indicator)]^2
    expect_reference(ours, variances$estimate, "Latent GOLD", covers_table,
                     paste(case, "residual variances in as.data.frame(what = \"profiles\")"),
                     tolerance = half_place(4L) + 2e-5, key = variances$parameter)
  }))
  coefficients <- as.data.frame(fits$a)
  expect_reference(coefficients$estimate, unname(coef(fits$a)),
                   "independent: the table's estimates are coef(), whose values Latent GOLD and Mplus print",
                   covers_table, "a estimates of as.data.frame() against coef()",
                   tolerance = 0, key = coefficients$parameter)
})

test_that("nobs() is the number of units the programs count", {
  covers_n <- c("lta()", "nobs.multilpa_random_lta()")
  # Example 10.12: 100 clusters of 20 persons, one record each in Mplus's file.
  records <- nrow(utils::read.table(reference_data("data/lta-random-ex10.12.dat")))
  expect_reference(stats::nobs(fits$ug), records,
                   "published: Mplus User's Guide example 10.12, the records of ex10.12.dat",
                   covers_n, "ug number of units", tolerance = 0)
  # Mplus's AIC and BIC give the count it used: the three printed decimals
  # fix it within n 0.001 / p, under a third of a unit here.
  invisible(lapply(c("ug", "ug_gh30"), function(case) {
    expect_reference(stats::nobs(fits$ug), implied_units(fit_of(mplus_ug, case)), "Mplus",
                     covers_n, paste(case, "number of units implied by Mplus's AIC and BIC"),
                     tolerance = 0.5)
  }))
  invisible(lapply(c("a", "b", "c"), function(case) {
    expect_reference(stats::nobs(fits[[case]]), implied_units(fit_of(mplus_demo, case)), "Mplus",
                     covers_n, paste(case, "number of units implied by Mplus's AIC and BIC"),
                     tolerance = 0.5)
  }))
})

test_that("confint() is Latent GOLD 6.1's Wald interval of the measurement parameters", {
  z <- stats::qnorm(0.975)
  # The interval of a printed estimate and error: both rounded to four
  # decimals, so half a unit for the estimate and z times half a unit for the
  # error, plus what the comparison of the estimates showed.
  tolerance <- (half_place(4L) + 2e-5) * (1 + z)
  invisible(lapply(list(list(case = "a", prefix = "item", name = "response.%s.profile_%d.1"),
                        list(case = "d", prefix = "item", name = "response.%s.profile_%d.1"),
                        list(case = "c", prefix = "mean", name = "mean.%s.profile_%d"),
                        list(case = "e", prefix = "mean", name = "mean.%s.profile_%d")),
                   function(this) {
    fit <- fits[[this$case]]
    rows <- rows_of(latentgold, this$case)
    pattern <- sprintf("^%s_(y[0-9]+)_s([0-9]+)$", this$prefix)
    rows <- rows[grepl(pattern, rows$parameter), ]
    item <- sub(pattern, "\\1", rows$parameter)
    state <- as.integer(sub(pattern, "\\2", rows$parameter))
    # Latent GOLD's state s is the profile whose coefficients are nearest.
    orders <- permutations(fit$n_profiles)
    names_of <- function(order) sprintf(this$name, item, order[state])
    distance <- vapply(orders, function(order) {
      sum((coef(fit)[names_of(order)] - rows$estimate)^2)
    }, numeric(1))
    parameters <- names_of(orders[[which.min(distance)]])
    interval <- stats::confint(fit, parm = parameters)
    expect_identical(interval$parameter, parameters)
    expect_reference(c(interval$conf_low, interval$conf_high),
                     c(rows$estimate - z * rows$se, rows$estimate + z * rows$se), "Latent GOLD",
                     c("lta()", "confint.multilpa_random_lta()"),
                     paste(this$case, "95% Wald intervals of the measurement parameters"),
                     tolerance = tolerance,
                     key = c(paste(rows$parameter, "low"), paste(rows$parameter, "high")))
    narrow <- stats::confint(fit, parm = parameters, level = 0.8)
    z80 <- stats::qnorm(0.9)
    expect_reference(c(narrow$conf_low, narrow$conf_high),
                     c(rows$estimate - z80 * rows$se, rows$estimate + z80 * rows$se),
                     "Latent GOLD", c("lta()", "confint.multilpa_random_lta()"),
                     paste(this$case, "80% Wald intervals of the measurement parameters"),
                     tolerance = (half_place(4L) + 2e-5) * (1 + z80),
                     key = c(paste(rows$parameter, "low"), paste(rows$parameter, "high")))
  }))
})
