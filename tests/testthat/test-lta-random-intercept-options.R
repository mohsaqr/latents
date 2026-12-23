# lta(random_intercept = TRUE) with measurement per occasion, direct effects
# of covariates on indicators and several group classes. The likelihood is
# checked against a sum over the group classes and over every path of states
# with the intercept integrated on a fine grid, written from the model's
# definition and the names of the coefficients; the comparisons with Mplus
# are in tests/equivalence/test-lta-random-intercept-options.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

options_binary <- c("u1", "u2", "u3")
options_items <- c(options_binary, "y", "o")

# A panel of three binary indicators, a continuous one and an ordinal one of
# three categories, two states. The first indicator and the continuous one
# drift over the occasions and are shifted by the covariate `z`, which changes
# over occasions; the persons are of two kinds that move at different rates,
# the kind depending on `w`; `leave` holds the two kinds' rates of leaving
# the first state.
options_simulate <- function(n, n_occasions, seed, leave = c(0.1, 0.45)) {
  .latents_local_seed(seed)
  eta <- stats::rnorm(n)
  w <- stats::rnorm(n)
  kind <- 1L + (stats::runif(n) < stats::plogis(-0.2 + 0.9 * w))
  first <- 1L + (stats::runif(n) < 0.45)
  states <- Reduce(function(previous, occasion) {
    rate <- leave[kind] * c(1, 0.8)[previous]
    ifelse(stats::runif(n) < rate, 3L - previous, previous)
  }, seq_len(n_occasions)[-1L], accumulate = TRUE, init = first)
  long <- do.call(rbind, lapply(seq_len(n_occasions), function(occasion) {
    state <- states[[occasion]]
    z <- stats::rnorm(n, 3, 2)
    drift <- 0.4 * (occasion - 1)
    logit <- cbind(c(-1.3, 1.1)[state] + drift + 0.5 * (z - 3) + 0.9 * eta,
                   c(-1.0, 1.4)[state] + 1.1 * eta,
                   c(-1.6, 0.8)[state] + 0.6 * eta)
    responses <- matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)), n, 3L,
                        dimnames = list(NULL, options_binary))
    y <- c(0, 2)[state] - drift + 0.3 * (z - 3) + 0.7 * eta + stats::rnorm(n, sd = 0.8)
    location <- c(1.2, 0)[state] + 0.5 * eta
    weights <- exp(cbind(0, 0.3 + location, -0.2 + 2 * location))
    o <- 1L + (stats::runif(n) > weights[, 1L] / rowSums(weights)) +
      (stats::runif(n) > rowSums(weights[, 1:2]) / rowSums(weights))
    data.frame(id = seq_len(n), time = occasion, responses, y = y, o = o, z = z, w = w)
  }))
  long[order(long$id, long$time), ]
}

# The log likelihood of a fit by the model's definition, from its named
# coefficients alone: every person's sum over the group classes and the paths
# of states, the intercept integrated on a grid of 0.01 from -9 to 9. A
# parameter measured per occasion carries `occasion_<t>` in its name, one of
# a profile `profile_<s>`, one of a group class `group_class_<g>`; a direct
# effect is `direct.[occasion_<t>.][profile_<s>.]<indicator>.<covariate>`.
# Uses nothing of the package.
options_brute_force <- function(data, coefficients, items, family, min_variance = 0,
                                effects = list(), n_classes = 1L,
                                group_covariates = character(), n_profiles = 2L,
                                n_categories = 3L) {
  grid <- seq(-9, 9, by = 0.01)
  weight <- stats::dnorm(grid) * 0.01
  # The first of the names a parameter can have that the fit holds; zero for
  # a parameter that is fixed (an ordinal indicator's last location).
  value <- function(...) {
    held <- intersect(c(...), names(coefficients))
    if (length(held) == 0L) 0 else unname(coefficients[[held[1L]]])
  }
  per_occasion <- function(stem, occasion, tail) {
    c(sprintf("%s.occasion_%d.%s", stem, occasion, tail), sprintf("%s.%s", stem, tail))
  }
  class_stem <- function(class) if (n_classes > 1L) sprintf("group_class_%d.", class) else ""
  occasion_logits <- any(grepl("^transition\\.(group_class_[0-9]+\\.)?occasion_",
                               names(coefficients))) ||
    any(grepl("^transition\\.occasion_", names(coefficients)))
  linear <- function(item, profile, occasion, person) {
    intercept <- value(per_occasion(
      if (family[[item]] == "ordinal") "location" else "intercept", occasion,
      sprintf("profile_%d.%s", profile, item)))
    shift <- sum(vapply(effects, function(effect) {
      if (effect[1L] != item) return(0)
      tails <- c(sprintf("profile_%d.%s.%s", profile, item, effect[2L]),
                 sprintf("%s.%s", item, effect[2L]))
      value(sprintf("direct.occasion_%d.%s", occasion, tails), sprintf("direct.%s", tails)) *
        person[[effect[2L]]][occasion]
    }, numeric(1)))
    intercept + shift + value(sprintf("loading.%s", item)) * grid
  }
  density <- function(item, profile, occasion, person) {
    response <- person[[item]][occasion]
    if (is.na(response)) return(rep(1, length(grid)))
    predictor <- linear(item, profile, occasion, person)
    switch(family[[item]],
      binary = if (response == 1) stats::plogis(predictor) else 1 - stats::plogis(predictor),
      continuous = stats::dnorm(response, predictor, sqrt(min_variance + exp(value(
        per_occasion("log_variance", occasion, sprintf("profile_%d.%s", profile, item)),
        per_occasion("log_variance", occasion, item))))),
      ordinal = {
        scores <- seq_len(n_categories) - 1
        category <- c(0, vapply(seq_len(n_categories)[-1L], function(index) {
          value(per_occasion("category", occasion, sprintf("%s.%d", item, index)))
        }, numeric(1)))
        logits <- outer(predictor, scores) +
          matrix(category, length(grid), n_categories, byrow = TRUE)
        exp(logits[, response]) / rowSums(exp(logits))
      })
  }
  sum(vapply(split(data, data$id), function(person) {
    person <- person[order(person$time), ]
    n_occasions <- nrow(person)
    emission <- lapply(seq_len(n_occasions), function(occasion) {
      vapply(seq_len(n_profiles), function(profile) {
        Reduce(`*`, lapply(items, density, profile = profile, occasion = occasion,
                           person = person))
      }, numeric(length(grid)))
    })
    group_logits <- c(0, vapply(seq_len(n_classes)[-1L], function(class) {
      value(sprintf("group.group_class_%d", class)) +
        sum(vapply(group_covariates, function(covariate) {
          value(sprintf("group.%s.group_class_%d", covariate, class)) *
            person[[covariate]][1L]
        }, numeric(1)))
    }, numeric(1)))
    share <- exp(group_logits - max(group_logits))
    share <- share / sum(share)
    paths <- as.matrix(expand.grid(rep(list(seq_len(n_profiles)), n_occasions)))
    likelihood <- Reduce(`+`, lapply(seq_len(n_classes), function(class) {
      stem <- class_stem(class)
      initial_logit <- value(sprintf("initial.%sprofile_1", stem))
      initial <- c(stats::plogis(initial_logit), 1 - stats::plogis(initial_logit))
      transition <- lapply(seq_len(n_occasions)[-1L], function(occasion) {
        t(vapply(seq_len(n_profiles), function(origin) {
          move <- sprintf("%sprofile_%d->profile_%d", stem, origin, 3L - origin)
          logit <- if (occasion_logits) {
            value(sprintf("transition.%s", sub("profile_", sprintf("occasion_%d.profile_", occasion),
                                               move, fixed = TRUE)),
                  sprintf("transition.occasion_%d.%s", occasion, move))
          } else value(sprintf("transition.%s", move))
          probabilities <- numeric(n_profiles)
          probabilities[3L - origin] <- stats::plogis(logit)
          probabilities[origin] <- 1 - stats::plogis(logit)
          probabilities
        }, numeric(n_profiles)))
      })
      share[class] * Reduce(`+`, lapply(seq_len(nrow(paths)), function(row) {
        path <- paths[row, ]
        prior <- initial[path[1L]] * prod(vapply(seq_len(n_occasions)[-1L], function(occasion) {
          transition[[occasion - 1L]][path[occasion - 1L], path[occasion]]
        }, numeric(1)))
        prior * Reduce(`*`, lapply(seq_len(n_occasions), function(occasion) {
          emission[[occasion]][, path[occasion]]
        }))
      }))
    }))
    log(sum(weight * likelihood))
  }, numeric(1)))
}

options_data <- options_simulate(160L, 3L, seed = 17)
# Group classes need more persons and occasions, and kinds of persons that
# differ much, to be told apart: one kind stays, the other moves at most
# occasions. Their models are fitted to the binary indicators.
class_data <- options_simulate(400L, 4L, seed = 23, leave = c(0.04, 0.7))
options_family <- c(u1 = "binary", u2 = "binary", u3 = "binary", y = "continuous",
                    o = "ordinal")
# The checks of the likelihood, the score and the tables hold wherever the
# search ends: a note that a probability is at its boundary there, or that
# the information is singular, is not what a test below is about.
options_fit <- function(vars = options_items, ..., n_starts = 1, data = options_data) {
  withCallingHandlers(options_fit_noted(vars, ..., n_starts = n_starts, data = data),
                      latents_boundary = function(condition) invokeRestart("muffleWarning"))
}
options_fit_noted <- function(vars, ..., n_starts, data) {
  lta(data, vars = vars, id = "id", time = "time", n_profiles = 2,
      categorical = intersect(vars, options_binary), ordinal = intersect(vars, "o"),
      random_intercept = TRUE, n_starts = n_starts, seed = 4, ...)
}
# The same model without the random intercept.
options_plain <- function(vars = options_items, ..., data = options_data) {
  lta(data, vars = vars, id = "id", time = "time", n_profiles = 2,
      categorical = intersect(vars, options_binary), ordinal = intersect(vars, "o"),
      n_starts = 4, seed = 4, ...)
}
options_brute <- function(fit, ..., data = options_data) {
  options_brute_force(data, coef(fit), fit$vars, options_family[fit$vars],
                      min_variance = fit$spec$min_variance, ...)
}

# The design of a fit, rebuilt from the data and what the fit keeps of its
# patterns: their weights, spans and designs as supplied.
options_design <- function(fit, data = options_data) {
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  codes <- vapply(fit$vars, function(item) {
    column <- data[[item]]
    if (item %in% options_binary) 1 + column else as.numeric(column)
  }, numeric(nrow(data)))
  design <- .lta_ri_design(codes, layout, fit$spec)
  first <- match(seq_len(max(fit$pattern_of_group)), fit$pattern_of_group)
  design <- .lta_ri_take(design, design$pattern_of_group[first])
  design$weights <- fit$pattern_weights
  design$chain <- fit$chain
  design$extension <- fit$extension_design
  design
}

# The analytic score beside central differences of the log likelihood on the
# same nodes, away from the maximum.
expect_options_score <- function(fit, data = options_data) {
  design <- options_design(fit, data)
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

# With every loading at zero the model is the one without the intercept: the
# likelihood at that model's estimates, read through the first start (which
# keeps them, with loadings of one), is its log likelihood.
expect_options_nested <- function(fit, plain, data = options_data) {
  design <- options_design(fit, data)
  chart <- list(initial = list(n_intercepts = 1L, centre = numeric(), scale = numeric()),
                transition = list(
                  n_intercepts = sum(!fit$spec$transition_terms %in% fit$transition_covariates),
                  centre = numeric(), scale = numeric()),
                group = if (fit$n_group_classes > 1L) {
                  list(n_intercepts = 1L,
                       centre = rep(0, length(fit$group_covariates)),
                       scale = rep(1, length(fit$group_covariates)))
                },
                direct = if (length(fit$spec$extension$covariates) > 0L) {
                  list(centre = rep(0, length(fit$spec$extension$covariates)),
                       scale = rep(1, length(fit$spec$extension$covariates)))
                })
  theta <- .lta_ri_start(plain, fit$spec, fit$n_profiles, 1L, chart)
  blocks <- .lta_ri_blocks(fit$n_profiles, fit$spec)
  theta[blocks$loadings] <- 0
  # The start shares a continuous indicator's variance with a loading of
  # one; without the loading the residual keeps all of it.
  theta[blocks$variance] <- log(2 * exp(theta[blocks$variance]) +
                                  fit$spec$min_variance)
  at <- .lta_ri_at(theta, design, .quadrature_rule(31L), fit$n_profiles)
  expect_equal(at$log_likelihood, as.numeric(logLik(plain)), tolerance = 1e-6)
}

occasion_fit <- options_fit(measurement = "occasion")
invariant_fit <- options_fit()

test_that("measurement per occasion: the parameters of each occasion, by name", {
  names_of <- names(coef(occasion_fit))
  expect_true(all(sprintf("intercept.occasion_%d.profile_%d.u1", rep(1:3, each = 2), 1:2) %in%
                    names_of))
  expect_true(all(sprintf("log_variance.occasion_%d.profile_%d.y", rep(1:3, each = 2), 1:2) %in%
                    names_of))
  expect_true(all(sprintf("category.occasion_%d.o.%d", rep(1:3, each = 2), 2:3) %in% names_of))
  expect_true(all(sprintf("location.occasion_%d.profile_1.o", 1:3) %in% names_of))
  # One loading per indicator, whatever the occasion.
  expect_identical(grep("^loading", names_of, value = TRUE),
                   sprintf("loading.%s", options_items))
  # Per occasion: 8 intercepts, 1 location, 2 category intercepts, 2 variances.
  expect_identical(length(names_of), 3L * 13L + 5L + 1L + 2L)
  expect_identical(occasion_fit$n_parameters, length(names_of))
  expect_identical(occasion_fit$measurement, "occasion")
})

test_that("measurement per occasion: the likelihood is the sum over paths", {
  expect_true(occasion_fit$converged)
  expect_equal(as.numeric(logLik(occasion_fit)), options_brute(occasion_fit),
               tolerance = 1e-8)
  expect_lt(occasion_fit$max_score, 1e-4)
  expect_options_score(occasion_fit)
  # Invariant: the model contains the one with invariant measurement, and
  # the one without the intercept.
  expect_gte(as.numeric(logLik(occasion_fit)), as.numeric(logLik(invariant_fit)) - 1e-6)
  expect_gte(as.numeric(logLik(occasion_fit)), occasion_fit$baseline$log_likelihood - 1e-6)
  expect_options_nested(occasion_fit, options_plain(measurement = "occasion"))
})

test_that("measurement per occasion: the tables have a block per occasion", {
  responses <- get_results(occasion_fit, "responses")
  expect_identical(names(responses)[1:4], c("occasion", "profile", "indicator", "category"))
  expect_identical(nrow(responses), 3L * 3L * 2L * 2L)
  expect_equal(as.vector(tapply(responses$probability,
                                list(responses$profile, responses$indicator,
                                     responses$occasion), sum)), rep(1, 18L),
               tolerance = 1e-12)
  ordinal <- get_results(occasion_fit, "ordinal")
  expect_equal(ordinal$occasion, rep(1:3, each = 6L))
  expect_equal(as.vector(tapply(ordinal$probability, list(ordinal$profile, ordinal$occasion),
                                sum)), rep(1, 6L), tolerance = 1e-10)
  profiles <- get_results(occasion_fit, "profiles")
  expect_equal(profiles$mean,
               unname(coef(occasion_fit)[sprintf("intercept.occasion_%d.profile_%d.y",
                                                 rep(1:3, each = 2), 1:2)]))
  expect_true(all(is.finite(profiles$standard_error)))
  expect_true(all(is.finite(get_results(occasion_fit, "coefficients")$standard_error)))
  expect_s3_class(summary(occasion_fit), "summary_multilpa_ri_lta")
  expect_output(print(occasion_fit), "measurement per occasion")
})

test_that("measurement per occasion: simulate() and get_tna() follow the fit", {
  drawn <- simulate(occasion_fit, seed = 3)
  expect_identical(nrow(drawn), nrow(options_data))
  expect_true(all(drawn$o %in% 1:3))
  skip_if_not_installed("tna")
  expect_equal(unname(get_tna(occasion_fit)$weights),
               unname(occasion_fit$transition_probabilities), tolerance = 1e-12)
})

partial_fit <- options_fit(vars = c(options_binary, "y"),
                           measurement = list(occasion = c("u1", "y")))

test_that("partial invariance: the named indicators per occasion, the others once", {
  names_of <- names(coef(partial_fit))
  expect_true(all(sprintf("intercept.occasion_%d.profile_1.u1", 1:3) %in% names_of))
  expect_true(all(sprintf("intercept.profile_%d.u2", 1:2) %in% names_of))
  expect_false(any(grepl("occasion_[0-9]\\.profile_[0-9]\\.u[23]$", names_of)))
  # u1 and y: 3 x 2 intercepts each and 3 x 2 variances; u2 and u3: 2 each.
  expect_identical(length(names_of), 12L + 6L + 4L + 4L + 1L + 2L)
  expect_equal(as.numeric(logLik(partial_fit)), options_brute(partial_fit), tolerance = 1e-8)
  expect_options_score(partial_fit)
  expect_options_nested(partial_fit, options_plain(
    vars = c(options_binary, "y"), measurement = list(occasion = c("u1", "y"))))
  # An invariant indicator is at no occasion in the table.
  responses <- get_results(partial_fit, "responses")
  expect_true(all(is.na(responses$occasion[responses$indicator != "u1"])))
  expect_equal(sort(unique(responses$occasion[responses$indicator == "u1"])), 1:3)
  expect_identical(nrow(simulate(partial_fit, seed = 3)), nrow(options_data))
  # A list that names every indicator is measurement per occasion.
  expect_identical(partial_fit$measurement, "partial")
})

effect_terms <- c("u1 ~ z", "y ~ z", "o ~ z")
effect_list <- list(c("u1", "z"), c("y", "z"), c("o", "z"))
direct_fit <- options_fit(direct_effects = effect_terms)

test_that("direct effects: the likelihood is the sum over paths at each row's covariate", {
  expect_true(direct_fit$converged)
  expect_true(all(c("direct.u1.z", "direct.y.z", "direct.o.z") %in% names(coef(direct_fit))))
  expect_equal(as.numeric(logLik(direct_fit)), options_brute(direct_fit, effects = effect_list),
               tolerance = 1e-8)
  expect_lt(direct_fit$max_score, 1e-4)
  expect_options_score(direct_fit)
  # Invariant: the model contains the one without the effects.
  expect_gte(as.numeric(logLik(direct_fit)), as.numeric(logLik(invariant_fit)) - 1e-6)
  expect_options_nested(direct_fit, options_plain(direct_effects = effect_terms))
  table <- get_results(direct_fit, "direct_effects")
  expect_identical(table$indicator, c("u1", "y", "o"))
  expect_equal(table$estimate, unname(coef(direct_fit)[c("direct.u1.z", "direct.y.z",
                                                         "direct.o.z")]))
  expect_true(all(is.finite(table$standard_error)))
  # The effects of the generating model are 0.5 on u1 and 0.3 on y.
  expect_lt(abs(table$estimate[1L] - 0.5), 4 * table$standard_error[1L])
  expect_lt(abs(table$estimate[2L] - 0.3), 4 * table$standard_error[2L])
  expect_identical(nrow(simulate(direct_fit, seed = 3)), nrow(options_data))
})

test_that("direct effects: the fit does not depend on the covariate's unit", {
  rescaled <- transform(options_data, z = 1000 + 100 * z)
  refit <- lta(rescaled, vars = options_items, id = "id", time = "time", n_profiles = 2,
               categorical = options_binary, ordinal = "o", random_intercept = TRUE,
               n_starts = 1, seed = 4, direct_effects = effect_terms)
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(direct_fit)), tolerance = 1e-6)
  slopes <- c("direct.u1.z", "direct.y.z", "direct.o.z")
  expect_equal(100 * coef(refit)[slopes], coef(direct_fit)[slopes], tolerance = 1e-4)
  expect_lt(refit$max_score, 1e-4)
  expect_equal(100 * sqrt(diag(vcov(refit)))[slopes], sqrt(diag(vcov(direct_fit)))[slopes],
               tolerance = 1e-3)
})

test_that("direct effects that vary by profile, and with measurement per occasion", {
  varying <- options_fit(vars = c(options_binary, "y"),
                         direct_effects = list("u1 ~ z" = "varying", "y ~ z" = "equal"))
  expect_true(all(c("direct.profile_1.u1.z", "direct.profile_2.u1.z", "direct.y.z") %in%
                    names(coef(varying))))
  expect_equal(as.numeric(logLik(varying)),
               options_brute(varying, effects = effect_list[1:2]), tolerance = 1e-8)
  expect_options_score(varying)
  table <- get_results(varying, "direct_effects")
  expect_identical(table$profile, c(1L, 2L, NA))
  # With measurement per occasion an effect is per occasion too, as in the
  # model without the intercept.
  both <- options_fit(vars = c("u1", "u2", "y"), measurement = "occasion",
                      direct_effects = "y ~ z")
  expect_true(all(sprintf("direct.occasion_%d.y.z", 1:3) %in% names(coef(both))))
  expect_equal(as.numeric(logLik(both)), options_brute(both, effects = effect_list[2L]),
               tolerance = 1e-8)
  expect_options_score(both)
  expect_equal(get_results(both, "direct_effects")$occasion, 1:3)
})

class_fit <- options_fit(vars = options_binary, n_group_classes = 2, data = class_data)
class_occasion_fit <- options_fit(vars = options_binary, n_group_classes = 2,
                                  transitions = "occasion", data = class_data)

test_that("group classes: the likelihood is the mixture of the classes' sums over paths", {
  names_of <- names(coef(class_fit))
  expect_true(all(c("initial.group_class_1.profile_1", "initial.group_class_2.profile_1",
                    "transition.group_class_2.profile_1->profile_2", "group.group_class_2") %in%
                    names_of))
  # 6 intercepts, 3 loadings, 2 x (1 + 2) logits of the chains, 1 class logit.
  expect_identical(length(names_of), 16L)
  expect_equal(as.numeric(logLik(class_fit)),
               options_brute(class_fit, n_classes = 2L, data = class_data), tolerance = 1e-8)
  expect_options_score(class_fit, class_data)
  # Invariant: the model contains the one without the intercept, from whose
  # estimates its first start sets out.
  expect_gte(as.numeric(logLik(class_fit)), class_fit$baseline$log_likelihood - 1e-6)
  expect_equal(rowSums(class_fit$group_posteriors), rep(1, 400L), tolerance = 1e-10)
  expect_equal(sum(class_fit$group_probabilities), 1, tolerance = 1e-12)
})

test_that("group classes: the tables are by group class", {
  transitions <- get_results(class_fit, "transitions")
  expect_identical(names(transitions)[1:4], c("group_class", "from", "to", "probability"))
  expect_equal(as.vector(tapply(transitions$probability,
                                list(transitions$from, transitions$group_class), sum)),
               rep(1, 4L), tolerance = 1e-12)
  # Every person makes three moves.
  expect_equal(sum(transitions$expected_count), 1200, tolerance = 1e-6)
  initial <- get_results(class_fit, "initial")
  expect_equal(as.vector(tapply(initial$probability, initial$group_class, sum)), c(1, 1),
               tolerance = 1e-12)
  classes <- get_results(class_fit, "group_classes")
  expect_equal(classes$probability, unname(class_fit$group_probabilities))
  expect_equal(sum(classes$count), 400, tolerance = 1e-8)
  expect_equal(classes$probability[2L],
               stats::plogis(coef(class_fit)[["group.group_class_2"]]), tolerance = 1e-12)
  expect_identical(get_results(class_fit, "group_coefficients")$term, "(Intercept)")
  expect_output(print(class_fit), "2 group classes")
})

test_that("group classes: simulate() and get_tna() follow the fit", {
  drawn <- simulate(class_fit, seed = 3)
  expect_identical(nrow(drawn), nrow(class_data))
  expect_true(all(drawn$true_group_class %in% 1:2))
  # A person keeps one group class.
  expect_true(all(tapply(drawn$true_group_class, drawn$id, function(class) {
    length(unique(class))
  }) == 1L))
  skip_if_not_installed("tna")
  pooled <- class_fit$transition_counts / rowSums(class_fit$transition_counts)
  expect_equal(unname(get_tna(class_fit)$weights), unname(pooled), tolerance = 1e-12)
  networks <- get_group_tna(class_fit)
  expect_length(networks, 2L)
  expect_equal(unname(networks[[2L]]$weights),
               unname(class_fit$class_transition_probabilities[[2L]]), tolerance = 1e-12)
  # A class has no single matrix when its transitions are per occasion.
  expect_error(get_group_tna(class_occasion_fit), class = "latents_unsupported_tna")
})

test_that("group covariates: the class of a person is a logit of the covariate", {
  covariate_fit <- options_fit(vars = options_binary, n_group_classes = 2,
                               group_covariates = "w", data = class_data)
  expect_true("group.w.group_class_2" %in% names(coef(covariate_fit)))
  expect_equal(as.numeric(logLik(covariate_fit)),
               options_brute(covariate_fit, n_classes = 2L, group_covariates = "w",
                             data = class_data), tolerance = 1e-8)
  expect_options_score(covariate_fit, class_data)
  expect_gte(as.numeric(logLik(covariate_fit)), as.numeric(logLik(class_fit)) - 1e-6)
  table <- get_results(covariate_fit, "group_coefficients")
  expect_identical(table$term, c("(Intercept)", "w"))
  expect_equal(table$estimate,
               unname(coef(covariate_fit)[c("group.group_class_2", "group.w.group_class_2")]))
  expect_identical(nrow(simulate(covariate_fit, seed = 3)), nrow(class_data))
  # The fit does not depend on the covariate's unit.
  refit <- options_fit(vars = options_binary, n_group_classes = 2, group_covariates = "w",
                       data = transform(class_data, w = 500 + 100 * w))
  expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(covariate_fit)), tolerance = 1e-6)
  expect_equal(100 * coef(refit)[["group.w.group_class_2"]],
               coef(covariate_fit)[["group.w.group_class_2"]], tolerance = 1e-3)
})

test_that("group classes with transitions per occasion: each class has a matrix per move", {
  names_of <- names(coef(class_occasion_fit))
  expect_true(all(sprintf("transition.occasion_%d.group_class_%d.profile_1->profile_2",
                          2:4, rep(1:2, each = 3)) %in% names_of))
  # 6 intercepts, 3 loadings, 2 x (1 + 3 x 2) logits of the chains, 1 class logit.
  expect_identical(length(names_of), 24L)
  expect_equal(as.numeric(logLik(class_occasion_fit)),
               options_brute(class_occasion_fit, n_classes = 2L, data = class_data),
               tolerance = 1e-8)
  expect_options_score(class_occasion_fit, class_data)
  transitions <- get_results(class_occasion_fit, "transitions")
  expect_identical(names(transitions)[1:3], c("group_class", "occasion", "from"))
  expect_identical(nrow(transitions), 2L * 3L * 4L)
  expect_identical(nrow(simulate(class_occasion_fit, seed = 3)), nrow(class_data))
})

test_that("the options combine: classes, measurement per occasion and a direct effect", {
  full <- options_fit(vars = c("u1", "u2", "y"), n_group_classes = 2,
                      measurement = "occasion", direct_effects = "u1 ~ z")
  expect_equal(as.numeric(logLik(full)),
               options_brute(full, effects = effect_list[1L], n_classes = 2L),
               tolerance = 1e-8)
  expect_options_score(full)
  expect_identical(names(get_results(full, "transitions"))[1:2], c("group_class", "from"))
  expect_identical(nrow(get_results(full, "direct_effects")), 3L)
})

test_that("options a random intercept does not take, or that are ill formed, are refused by class", {
  refused <- function(...) {
    lta(options_data, vars = options_binary, id = "id", time = "time", n_profiles = 2,
        categorical = options_binary, random_intercept = TRUE, n_starts = 1, ...)
  }
  expect_error(refused(measurement = "perfect"), class = "latents_bad_argument")
  expect_error(refused(group_covariates = "w"), class = "latents_bad_argument")
  expect_error(refused(direct_effects = "nothing ~ z"), class = "latents_bad_argument")
  expect_error(refused(direct_effects = "u1 ~ absent"), class = "latents_bad_data")
  expect_error(refused(measurement = list(occasion = "absent")),
               class = "latents_bad_argument")
  # As in the model without the intercept.
  expect_error(refused(measurement = list(occasion = "u1"), direct_effects = "u2 ~ z"),
               class = "latents_bad_argument")
  expect_error(refused(n_group_classes = 2, transitions = "occasion"),
               class = "latents_unidentified")
  flat <- transform(options_data, flat = 1)
  expect_error(lta(flat, vars = options_binary, id = "id", time = "time", n_profiles = 2,
                   categorical = options_binary, random_intercept = TRUE, n_starts = 1,
                   direct_effects = "u1 ~ flat"), class = "latents_bad_covariate")
  changing <- transform(options_data, changing = z)
  expect_error(lta(changing, vars = options_binary, id = "id", time = "time", n_profiles = 2,
                   categorical = options_binary, random_intercept = TRUE, n_starts = 1,
                   n_group_classes = 2, group_covariates = "changing"),
               class = "latents_bad_data")
})

test_that("a stayer class and a second-order chain with each option: taken or refused by class", {
  # The model holds every pair (their likelihoods, scores and tables are
  # tested in test-lta-random-intercept-cross.R); lta() offers the pairs that
  # have been compared with Mplus and refuses the others before anything is
  # fitted, the message naming the pair.
  asked <- function(...) {
    quietly(lta(class_data, vars = options_binary, id = "id", time = "time", n_profiles = 2,
                categorical = options_binary, random_intercept = TRUE, n_starts = 1,
                max_iter = 2, seed = 4, ...),
            c("latents_boundary", "latents_unconverged", "latents_small_classes"))
  }
  taken <- list(
    list(order = 2, measurement = "occasion"),
    list(order = 2, measurement = list(occasion = "u1")),
    list(order = 2, direct_effects = "u1 ~ z"),
    list(order = 2, mover_stayer = TRUE),
    list(mover_stayer = TRUE, n_group_classes = 2),
    list(mover_stayer = TRUE, n_group_classes = 2, group_covariates = "w"),
    list(mover_stayer = TRUE, measurement = "occasion"),
    list(mover_stayer = TRUE, direct_effects = "u1 ~ z"),
    list(mover_stayer = TRUE, measurement = list(occasion = "u1")))
  marks <- list(c("^transition2\\.", "^intercept\\.occasion_4\\.profile_2\\.u3$"),
                c("^transition2\\.", "^intercept\\.occasion_4\\.profile_2\\.u1$",
                  "^intercept\\.profile_2\\.u3$"),
                c("^transition2\\.", "^direct\\.u1\\.z$"),
                c("^transition2\\.", "^stayer\\.class$"),
                c("^stayer\\.class$", "^group\\.group_class_2$"),
                c("^stayer\\.w\\.class$", "^group\\.w\\.group_class_2$"),
                c("^stayer\\.class$", "^intercept\\.occasion_4\\.profile_2\\.u3$"),
                c("^stayer\\.class$", "^direct\\.u1\\.z$"),
                c("^stayer\\.class$", "^intercept\\.occasion_4\\.profile_2\\.u1$",
                  "^intercept\\.profile_2\\.u3$"))
  held <- vapply(seq_along(taken), \(pair) {
    fit <- do.call(asked, taken[[pair]])
    all(vapply(marks[[pair]], \(mark) any(grepl(mark, names(coef(fit)))), logical(1))) &&
      is.finite(as.numeric(logLik(fit)))
  }, logical(1))
  expect_identical(held, rep(TRUE, length(taken)))
  refused <- list(
    "`order = 2` with `n_group_classes` above 1 or `group_covariates`" =
      list(order = 2, n_group_classes = 2),
    "`order = 2` with `n_group_classes` above 1 or `group_covariates`" =
      list(order = 2, n_group_classes = 2, group_covariates = "w"))
  named <- vapply(seq_along(refused), \(pair) {
    condition <- expect_error(do.call(asked, refused[[pair]]), class = "latents_bad_argument")
    grepl(names(refused)[pair], conditionMessage(condition), fixed = TRUE)
  }, logical(1))
  expect_identical(named, rep(TRUE, length(refused)))
  expect_no_error(.lta_ri_check_options(c("`order = 2` with `n_group_classes` above 1" = FALSE)))
})

test_that("get_group_tna() refuses a stayer class and a second-order chain by class", {
  skip_if_not_installed("tna")
  # The method reads these two fields before anything else of the fit.
  fitted_with <- function(...) structure(list(...), class = "multilpa_ri_lta")
  expect_error(get_group_tna(fitted_with(mover_stayer = TRUE, order = 1L)),
               class = "latents_unsupported_tna")
  expect_error(get_group_tna(fitted_with(mover_stayer = FALSE, order = 2L)),
               class = "latents_unsupported_tna")
})
