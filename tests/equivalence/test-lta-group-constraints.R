# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta() with group classes of clusters (`cluster =`) acting on part of the
# logits, the rest held equal across the group classes by a `constraints`
# table of logits (R/lta-group-constraints.R; ledger row LTA-10). References:
#   Mplus 9.1.1        User's Guide example 10.13 as posted (200 clusters of
#                      20, four binary items at two occasions, a within and a
#                      between covariate): the between-level class moves the
#                      intercepts of the initial and the transition logits,
#                      the effects of x are one for all classes,
#                      fixtures/lta-group-constraints-mplus.json.
#   Mplus 9.1.1 Demo   three items at two occasions (the Demo's six dependent
#                      variables), 150 clusters: a (the structure of 10.13),
#                      b (the class moves the initial logit only), c0 (the
#                      transition intercepts only), d (as b, continuous items),
#                      fixtures/lta-group-constraints-mplus-demo.json.
#   Latent GOLD 6.1    a dynamic latent variable with a group latent class:
#                      a, b, c (as c0 with an effect of x from each origin,
#                      one for both classes) and the data of example 10.13,
#                      fixtures/lta-group-constraints-latentgold.json.
# Both programs print their own parameters; each is a linear function of
# coef() (a variance the exponential of one), so latents' value and its
# standard error by the delta method are compared with the printed ones. The
# labels of the two profiles and the two group classes are matched to the
# reference's (the assignment with the nearest estimates).
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four) plus 1e-4 for a log likelihood and 5e-4 for an
# estimate or a standard error; counts exactly. The full Mplus run of example
# 10.13 stops 0.0003 short of the maximum, which is declared. Mplus's
# MLR errors against latents' robust errors times sqrt((G - 1) / G) for G
# clusters (latents' sandwich carries G / (G - 1), Mplus's does not); Latent
# GOLD's standard errors against the observed information.

mplus_ug <- reference_fixture("fixtures/lta-group-constraints-mplus.json")
mplus_demo <- reference_fixture("fixtures/lta-group-constraints-mplus-demo.json")
latentgold <- reference_fixture("fixtures/lta-group-constraints-latentgold.json")
covers <- c("lta()", "parameter_inference.multilpa_lta()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/lta-group-%s.csv", name)))
}
# Example 10.13's file has one record per person; lta() takes one per person
# and occasion.
read_ug <- function() {
  wide <- utils::read.table(reference_data("data/lta-group-ex10.13.dat"),
                            col.names = c(paste0("u1", 1:4), paste0("u2", 1:4), "x", "w",
                                          "dumb", "dum1", "dum2", "clus"))
  wide$person <- seq_len(nrow(wide))
  occasions <- lapply(1:2, function(time) {
    block <- wide[paste0("u", time, 1:4)]
    names(block) <- paste0("u", 1:4)
    cbind(block, wide[c("x", "w", "clus", "person")], time = time)
  })
  do.call(rbind, occasions)
}

equal <- function(parameter, term = NA) {
  data.frame(parameter = parameter, term = term, equal = "classes")
}
fit_case <- function(data, items, ...) {
  lta(data, items, id = "person", n_profiles = 2L, time = "time", n_group_classes = 2L,
      cluster = "clus", n_starts = 10L, seed = 1L, ...)
}
u3 <- paste0("u", 1:3)
u4 <- paste0("u", 1:4)
y3 <- paste0("y", 1:3)
fits <- list(
  ug = fit_case(read_ug(), u4, categorical = u4, initial_covariates = "x",
                transition_covariates = "x", group_covariates = "w",
                constraints = equal(c("initial", "destination"), "x")),
  a = fit_case(read_case("a"), u3, categorical = u3, initial_covariates = "x",
               transition_covariates = "x", group_covariates = "w",
               constraints = equal(c("initial", "destination"), "x")),
  b = fit_case(read_case("b"), u3, categorical = u3, constraints = equal("transition")),
  c0 = fit_case(read_case("c"), u3, categorical = u3, constraints = equal("initial")),
  c = fit_case(read_case("c"), u3, categorical = u3, transition_covariates = "x",
               constraints = equal(c("initial", "transition"), c(NA, "x"))),
  d = fit_case(read_case("d"), y3, variance_model = "equal",
               constraints = equal("transition")))

# --- the programs' parameters as functions of coef() -------------------------

intercept <- "(Intercept)"
initial_name <- function(class, term) sprintf("initial.group_class_%d.profile_1.%s", class, term)
move_name <- function(class, from, to, term) {
  sprintf("transition.group_class_%d.profile_%d->profile_%d.%s", class, from, to, term)
}
group_name <- function(names_all, term) {
  if (identical(term, intercept) && "logit.group_class_2" %in% names_all) "logit.group_class_2" else
    paste0("group.group_class_2.group_class_1.", term)
}
weights <- function(values, names) stats::setNames(values, names)

# Mplus, with `profile` the profile that is its class 1 of c1 and c2 and
# `class` the group class that is cb#1 (the others are the reference classes):
#   logit P(c1 = 1)       = c1_intercept + c1_on_cb [cb = 1] + c1_on_x x
#   logit P(c2 = 1 | c1)  = c2_intercept + c2_on_cb [cb = 1] + c2_on_x x
#                           + (c2_on_c1 + c2_on_c1_cb [cb = 1]) [c1 = 1]
# The slope Mplus prints for class cb#1 is added to the overall one. lta()'s
# initial logit is profile 1's against profile 2's and its transition logits
# are against staying.
mplus_functions <- function(fit, profile, class) {
  names_all <- names(coef(fit))
  other <- 3L - profile
  reference <- 3L - class
  start <- if (profile == 1L) 1 else -1
  member <- if (class == 2L) 1 else -1
  items <- c(fit$categorical, fit$continuous)
  measurement <- function(prefix, kind) {
    unlist(lapply(items, function(item) {
      rows <- lapply(c(profile, other), function(k) {
        weights(1, if (kind == "threshold") {
          sprintf("logit.all.profile_%d.%s.category_1", k, item)
        } else sprintf("mean.all.profile_%d.%s", k, item))
      })
      stats::setNames(rows, sprintf("%s_%s_class_%d", kind, item, 1:2))
    }), recursive = FALSE)
  }
  c(list(
    c1_intercept = weights(start, initial_name(reference, intercept)),
    c1_on_cb = weights(c(start, -start), initial_name(c(class, reference), intercept)),
    c1_on_x = weights(start, initial_name(reference, "x")),
    c2_intercept = weights(1, move_name(reference, other, profile, intercept)),
    c2_on_cb = weights(c(1, -1), move_name(c(class, reference), other, profile, intercept)),
    c2_on_c1 = weights(c(-1, -1), c(move_name(reference, profile, other, intercept),
                                    move_name(reference, other, profile, intercept))),
    c2_on_c1_cb = weights(c(-1, -1, 1, 1),
                          c(move_name(class, profile, other, intercept),
                            move_name(class, other, profile, intercept),
                            move_name(reference, profile, other, intercept),
                            move_name(reference, other, profile, intercept))),
    c2_on_x = weights(1, move_name(reference, other, profile, "x")),
    cb_intercept = weights(member, group_name(names_all, intercept)),
    cb_on_w = weights(member, group_name(names_all, "w"))),
    measurement(items, "threshold"), measurement(items, "mean"),
    stats::setNames(lapply(fit$continuous, function(item) {
      weights(1, sprintf("log_variance.all.%s", item))
    }), sprintf("variance_%s", fit$continuous)))
}

# Latent GOLD, with `profile` the profile that is its State 1 and `class` the
# group class that is GClass 1: the logits of the second category against the
# first, the Markov logits against staying, an item's of category 1 against 0.
latentgold_functions <- function(fit, profile, class) {
  names_all <- names(coef(fit))
  other <- 3L - profile
  second <- 3L - class
  start <- if (profile == 1L) -1 else 1
  member <- if (class == 1L) 1 else -1
  items <- unlist(lapply(fit$categorical, function(item) {
    rows <- lapply(c(profile, other), function(k) {
      weights(-1, sprintf("logit.all.profile_%d.%s.category_1", k, item))
    })
    stats::setNames(rows, sprintf("item_%s_s%d", item, 1:2))
  }), recursive = FALSE)
  by_class <- function(name, row) {
    stats::setNames(lapply(c(class, second), row), sprintf("%s_g%d", name, 1:2))
  }
  c(list(
    gclass_intercept = weights(member, group_name(names_all, intercept)),
    gclass_w = weights(member, group_name(names_all, "w")),
    initial = weights(start, initial_name(1L, intercept)),
    initial_x = weights(start, initial_name(1L, "x")),
    move_12 = weights(1, move_name(1L, profile, other, intercept)),
    move_21 = weights(1, move_name(1L, other, profile, intercept)),
    x_12 = weights(1, move_name(1L, profile, other, "x")),
    x_21 = weights(1, move_name(1L, other, profile, "x")),
    destination_x = weights(1, move_name(1L, profile, other, "x"))),
    by_class("initial", function(h) weights(start, initial_name(h, intercept))),
    by_class("move_12", function(h) weights(1, move_name(h, profile, other, intercept))),
    by_class("move_21", function(h) weights(1, move_name(h, other, profile, intercept))),
    items)
}

# The reference's parameters as linear functions of coef(), one row each,
# under the labelling of profiles and group classes nearest to its estimates.
reference_map <- function(fit, rows, functions) {
  estimates <- coef(fit)
  map_of <- function(profile, class) {
    available <- functions(fit, profile, class)
    stopifnot("every reference parameter is a function of coef()" =
                all(rows$parameter %in% names(available)),
              "every coefficient a reference parameter reads exists" =
                all(unlist(lapply(available[rows$parameter], names)) %in% names(estimates)))
    t(vapply(available[rows$parameter], function(w) {
      row <- stats::setNames(numeric(length(estimates)), names(estimates))
      row[names(w)] <- w
      row
    }, numeric(length(estimates))))
  }
  labellings <- expand.grid(profile = 1:2, class = 1:2)
  maps <- Map(map_of, labellings$profile, labellings$class)
  variance <- startsWith(rows$parameter, "variance_")
  distance <- vapply(maps, function(map) {
    linear <- as.vector(map %*% estimates)
    sum((ifelse(variance, exp(linear), linear) - rows$estimate)^2)
  }, numeric(1))
  maps[[which.min(distance)]]
}

# latents' value and standard error (delta method) of each reference row.
latents_rows <- function(fit, rows, functions, vcov_type, scale = 1) {
  map <- reference_map(fit, rows, functions)
  linear <- as.vector(map %*% coef(fit))
  se <- scale * sqrt(diag(map %*% stats::vcov(fit, type = vcov_type) %*% t(map)))
  variance <- startsWith(rows$parameter, "variance_")
  data.frame(estimate = ifelse(variance, exp(linear), linear),
             se = ifelse(variance, exp(linear) * se, se))
}

# The directions the coefficients are free to move in under the equalities:
# the range of the observed-information covariance.
free_directions <- function(fit) {
  decomposition <- eigen(stats::vcov(fit, type = "observed"), symmetric = TRUE)
  keep <- decomposition$values > 1e-10 * max(decomposition$values)
  list(vectors = decomposition$vectors[, keep, drop = FALSE], values = decomposition$values[keep])
}

# Mplus's MLR scaling correction factor, trace(A^-1 B) / p for the observed
# information A, the clusters' score products B and p free parameters:
# latents' robust covariance is A^-1 B A^-1 G / (G - 1).
scaling_factor <- function(fit) {
  free <- free_directions(fit)
  inverse <- free$vectors %*% (t(free$vectors) / free$values)
  clusters <- fit$n_clusters
  sum(diag(inverse %*% stats::vcov(fit, type = "robust"))) * (clusters - 1) / clusters /
    length(free$values)
}

# latents' log likelihood at the reference's printed estimates (all binary
# items: coef() is the engine's parameter vector): the admissible point whose
# reference parameters are the printed ones.
likelihood_at_reference <- function(fit, rows, functions) {
  map <- reference_map(fit, rows, functions)
  estimates <- coef(fit)
  basis <- free_directions(fit)$vectors
  point <- estimates + as.vector(basis %*% qr.solve(map %*% basis,
                                                    rows$estimate - as.vector(map %*% estimates)))
  latents:::.lta_expectation(fit$x, fit$codes, fit$layout, fit$designs,
                             latents:::.lta_unpack(point, fit), fit$occasion_of_row)$log_likelihood
}

n_clusters <- function(fit) fit$n_clusters
half_place <- function(decimals) 0.5 * 10^-decimals

compare_program <- function(case, fit, fixture, reference, functions, vcov_type, scale,
                            decimals) {
  fit_row <- fixture$fit[fixture$fit$case == case, ]
  rows <- fixture$parameters[fixture$parameters$case == case, ]
  expect_reference(fit$log_likelihood, fit_row$log_likelihood, reference, covers,
                   paste(case, "log likelihood"), tolerance = half_place(decimals) + 1e-4)
  expect_reference(fit$n_parameters, fit_row$n_parameters, reference, covers,
                   paste(case, "free parameters"), tolerance = 0)
  ours <- latents_rows(fit, rows, functions, vcov_type, scale)
  expect_reference(ours$estimate, rows$estimate, reference, covers,
                   paste(case, "estimates"), tolerance = half_place(decimals) + 5e-4,
                   key = rows$parameter)
  expect_reference(ours$se, rows$se, reference, covers,
                   paste(case, "standard errors"), tolerance = half_place(decimals) + 5e-4,
                   key = rows$parameter)
}
cluster_scale <- function(fit) sqrt((n_clusters(fit) - 1) / n_clusters(fit))

test_that("User's Guide example 10.13 is reproduced: Mplus 9.1.1", {
  fit <- fits$ug
  fit_row <- mplus_ug$fit
  rows <- mplus_ug$parameters
  stopped <- paste(
    "Mplus stops, at the example's default criteria, 0.0003 below the maximum: latents' log",
    "likelihood at Mplus's printed estimates is -20716.3727 (Mplus prints -20716.373), at",
    "its own -20716.3724, which is Latent GOLD's on the same data (compared below).")
  expect_reference(fit$n_parameters, fit_row$n_parameters, "Mplus", covers,
                   "ug free parameters", tolerance = 0)
  at_mplus <- likelihood_at_reference(fit, rows, mplus_functions)
  expect_reference(at_mplus, fit_row$log_likelihood, "Mplus", covers,
                   "ug log likelihood at Mplus's printed estimates",
                   tolerance = half_place(3L) + 1e-4)
  expect_known_difference(fit$log_likelihood, fit_row$log_likelihood, "Mplus", covers,
                          "ug log likelihood", tolerance = half_place(3L) + 1e-4,
                          reason = stopped, agrees_with = "Latent GOLD 6.1")
  # Shown: 0.00032 above the likelihood at Mplus's estimates, 0.0006 above
  # the value Mplus prints.
  expect_gt(fit$log_likelihood, at_mplus)
  expect_lt(fit$log_likelihood - fit_row$log_likelihood, 0.0015)
  # Mplus's criteria are of its unrounded log likelihood: they agree to the
  # printed place (shown: 0.0002 apart, twice the 0.0003 of the two points
  # less rounding).
  expect_reference(c(stats::AIC(fit), stats::BIC(fit)), c(fit_row$aic, fit_row$bic), "Mplus",
                   covers, "ug AIC and BIC", tolerance = half_place(3L) + 2e-4,
                   key = c("aic", "bic"))
  ours <- latents_rows(fit, rows, mplus_functions, "robust", cluster_scale(fit))
  expect_known_difference(ours$estimate, rows$estimate, "Mplus", covers, "ug estimates",
                          tolerance = half_place(3L) + 5e-4, key = rows$parameter,
                          reason = paste(stopped, "Three of the eighteen estimates differ by",
                                         "more than the printed place, the largest by 0.0042",
                                         "(0.011 standard errors)."),
                          agrees_with = "Latent GOLD 6.1")
  # Shown: at most 0.0124 standard errors and 0.0042.
  expect_lt(max(abs(ours$estimate - rows$estimate) / rows$se), 0.02)
  expect_lt(max(abs(ours$estimate - rows$estimate)), 0.006)
  expect_reference(ours$se, rows$se, "Mplus", covers, "ug standard errors",
                   tolerance = half_place(3L) + 5e-4, key = rows$parameter)
  expect_known_difference(scaling_factor(fit), fit_row$scaling, "Mplus",
                          c(covers, "vcov.multilpa_lta()"), "ug MLR scaling correction factor",
                          tolerance = half_place(4L), reason = stopped)
  # Shown: 0.94943 against 0.9495.
  expect_lt(abs(scaling_factor(fit) - fit_row$scaling), 2e-4)
})

test_that("partial equalities across a cluster-level class: Mplus 9.1.1 Demo", {
  invisible(lapply(c("a", "b", "c0", "d"), function(case) {
    fit <- fits[[case]]
    compare_program(case, fit, mplus_demo, "Mplus", mplus_functions, "robust",
                    cluster_scale(fit), decimals = 3L)
    # Shown: within 2e-5 of the four printed decimals.
    expect_reference(scaling_factor(fit), mplus_demo$fit$scaling[mplus_demo$fit$case == case],
                     "Mplus", c(covers, "vcov.multilpa_lta()"),
                     paste(case, "MLR scaling correction factor"),
                     tolerance = half_place(4L) + 2e-5)
  }))
})

test_that("partial equalities across a cluster-level class: Latent GOLD 6.1", {
  invisible(lapply(c("a", "b", "c", "ug"), function(case) {
    compare_program(case, fits[[case]], latentgold, "Latent GOLD", latentgold_functions,
                    "observed", 1, decimals = 4L)
  }))
})
