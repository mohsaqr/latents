# Known classes: lpa() and lca() with `known_class` (R/known-class.R).

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

known_profile_data <- function(n = 300L) {
  withr::with_seed(11, {
    group <- rep(c("north", "south"), times = c(140L, n - 140L))
    profile <- ifelse(stats::runif(n) < ifelse(group == "north", 0.3, 0.7), 1L, 2L)
    data.frame(region = group,
               y1 = stats::rnorm(n, c(0, 2.5)[profile], ifelse(group == "north", 1, 0.7)),
               y2 = stats::rnorm(n, c(0, 2)[profile], ifelse(group == "north", 0.8, 0.6)),
               y3 = stats::rnorm(n, c(1, -1)[profile], 1),
               covariate = stats::rnorm(n))
  })
}

known_class_data <- function(n = 450L) {
  withr::with_seed(12, {
    group <- rep(c("a", "b", "c"), each = n / 3)
    class <- ifelse(stats::runif(n) < c(a = 0.25, b = 0.55, c = 0.8)[group], 1L, 2L)
    items <- vapply(seq_len(4L), function(item) {
      ifelse(stats::runif(n) < c(0.85, 0.2)[class], "yes", "no")
    }, character(n))
    data.frame(school = group, setNames(as.data.frame(items), paste0("u", 1:4)))
  })
}

known_multinomial <- function(groups) {
  counts <- as.vector(table(groups))
  sum(counts * log(counts / sum(counts)))
}

# The log likelihood from its definition, from the fit's own tables:
# sum_i log P(g_i) + log sum_k P(k | g_i) prod_j f(y_ij | k, g_i).
known_lpa_likelihood <- function(fit, data, vars, variable) {
  profiles <- get_results(fit, "profiles")
  sizes <- get_results(fit, "profile_probabilities")
  known <- get_results(fit, "known_classes")
  labels <- as.character(data[[variable]])
  per_row <- vapply(seq_len(nrow(data)), function(i) {
    own <- subset(profiles, known_class == labels[[i]])
    densities <- vapply(seq_len(fit$n_profiles), function(k) {
      rows <- own[own$profile == k, , drop = FALSE]
      y <- unlist(data[i, rows$indicator])
      prod(stats::dnorm(y, rows$mean, sqrt(rows$variance)))
    }, numeric(1))
    weights <- sizes$probability[sizes$known_class == labels[[i]]]
    log(known$proportion[known$known_class == labels[[i]]]) + log(sum(weights * densities))
  }, numeric(1))
  sum(per_row)
}

known_lca_likelihood <- function(fit, data, vars, variable) {
  responses <- get_results(fit, "responses")
  sizes <- get_results(fit, "profile_probabilities")
  known <- get_results(fit, "known_classes")
  labels <- as.character(data[[variable]])
  per_row <- vapply(seq_len(nrow(data)), function(i) {
    own <- subset(responses, known_class == labels[[i]])
    densities <- vapply(seq_len(fit$n_profiles), function(k) {
      prod(vapply(vars, function(item) {
        own$probability[own$profile == k & own$indicator == item &
                          own$category == as.character(data[[item]][[i]])]
      }, numeric(1)))
    }, numeric(1))
    weights <- sizes$probability[sizes$known_class == labels[[i]]]
    log(known$proportion[known$known_class == labels[[i]]]) + log(sum(weights * densities))
  }, numeric(1))
  sum(per_row)
}

test_that("a fit without known_class is the fit it always was", {
  data <- known_profile_data()
  plain <- lpa(data, c("y1", "y2", "y3"), n_profiles = 2, n_starts = 2, seed = 1)
  direct <- .multilpa_quiet_single_level(multilpa(data, c("y1", "y2", "y3"), id = NULL,
                                                   n_profiles = 2, n_starts = 2, seed = 1))
  expect_s3_class(plain, "multilpa")
  expect_identical(get_results(plain, "all"), get_results(direct, "all"))
  expect_error(lpa(data, c("y1", "y2"), 2, invariance = "none"),
               class = "latents_bad_argument")
  expect_error(lca(known_class_data(), paste0("u", 1:4), 2, invariance = "none"),
               class = "latents_bad_argument")
})

test_that("the log likelihood follows the definition at every invariance level", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  invisible(lapply(c("full", "measurement", "means", "none"), function(invariance) {
    fit <- lpa(data, vars, n_profiles = 2, model = "EEI", known_class = "region",
               invariance = invariance, n_starts = 3, seed = 1)
    expect_s3_class(fit, "multilpa_known_class")
    expect_equal(fit$log_likelihood, known_lpa_likelihood(fit, data, vars, "region"),
                 tolerance = 1e-8)
    expect_equal(fit$known_log_likelihood, known_multinomial(data$region),
                 tolerance = 1e-12)
  }))
  classes <- known_class_data()
  items <- paste0("u", 1:4)
  invisible(lapply(c("full", "measurement", "none"), function(invariance) {
    fit <- lca(classes, items, n_classes = 2, known_class = "school",
               invariance = invariance, n_starts = 3, seed = 1)
    expect_equal(fit$log_likelihood, known_lca_likelihood(fit, classes, items, "school"),
                 tolerance = 1e-8)
  }))
})

test_that("free measurement is separate mixtures plus the known classes' own term", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- lpa(data, vars, n_profiles = 2, known_class = "region", invariance = "none",
             n_starts = 5, seed = 2)
  separate <- lapply(split(data, data$region), function(part) {
    lpa(part, vars, n_profiles = 2, n_starts = 10, seed = 9)
  })
  expect_equal(fit$log_likelihood,
               sum(vapply(separate, `[[`, numeric(1), "log_likelihood")) +
                 known_multinomial(data$region), tolerance = 1e-6)
  expect_identical(fit$n_parameters,
                   as.integer(sum(vapply(separate, `[[`, numeric(1), "n_parameters")) + 1L))
  pooled <- lpa(data, vars, n_profiles = 2, n_starts = 5, seed = 2)
  full <- lpa(data, vars, n_profiles = 2, known_class = "region", invariance = "full",
              n_starts = 5, seed = 2)
  expect_equal(full$log_likelihood,
               pooled$log_likelihood + known_multinomial(data$region), tolerance = 1e-8)
  classes <- known_class_data()
  items <- paste0("u", 1:4)
  free <- lca(classes, items, 2, known_class = "school", invariance = "none",
              n_starts = 5, seed = 3)
  parts <- lapply(split(classes, classes$school), function(part) {
    lca(part, items, 2, n_starts = 10, seed = 4)
  })
  expect_equal(free$log_likelihood,
               sum(vapply(parts, `[[`, numeric(1), "log_likelihood")) +
                 known_multinomial(classes$school), tolerance = 1e-6)
})

test_that("parameter counts follow the invariance level", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  counts <- vapply(c("full", "measurement", "means", "none"), function(invariance) {
    lpa(data, vars, n_profiles = 2, model = "VVI", known_class = "region",
        invariance = invariance, n_starts = 2, seed = 1)$n_parameters
  }, integer(1))
  # K = 2 profiles, J = 3 indicators, G = 2 known classes, VVI: means K J,
  # variances K J, class sizes K - 1 per known class, G - 1 known proportions.
  expect_identical(unname(counts), c(1L + 1L + 6L + 6L, 1L + 2L + 6L + 6L,
                                     1L + 2L + 6L + 2L * 6L, 1L + 2L * (1L + 6L + 6L)))
  classes <- known_class_data()
  fit <- lca(classes, paste0("u", 1:4), 2, known_class = "school", n_starts = 2, seed = 1)
  # G = 3: two known proportions, one class logit per known class, 2 x 4 items.
  expect_identical(fit$n_parameters, 2L + 3L + 8L)
})

test_that("the invariance levels are nested and compare_models() tests them", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fits <- lapply(stats::setNames(nm = c("full", "measurement", "means", "none")),
                 function(invariance) {
    lpa(data, vars, n_profiles = 2, model = "EEI", known_class = "region",
        invariance = invariance, n_starts = 5, seed = 3, tol = 1e-10)
  })
  likelihoods <- vapply(fits, `[[`, numeric(1), "log_likelihood")
  expect_true(all(diff(likelihoods) > -1e-6))
  table <- compare_models(full = fits$full, measurement = fits$measurement,
                          means = fits$means, none = fits$none, test = "lrt")
  expect_s3_class(table, "latents_comparison")
  expect_identical(table$lr_df[-1L], as.integer(diff(vapply(fits, `[[`, integer(1),
                                                             "n_parameters"))))
  expect_equal(table$lr_statistic[-1L], pmax(0, 2 * diff(likelihoods)), tolerance = 1e-10)
  expect_equal(table$lr_p_value[[3L]],
               stats::pchisq(table$lr_statistic[[3L]], table$lr_df[[3L]], lower.tail = FALSE))
  expect_error(compare_models(none = fits$none, means = fits$means, test = "lrt"),
               class = "latents_bad_nesting")
  plain <- lpa(data, vars, n_profiles = 2, model = "EEI", n_starts = 2, seed = 1)
  expect_error(compare_models(fits$means, plain), class = "latents_bad_argument")
  other <- lpa(data[-1L, ], vars, n_profiles = 2, model = "EEI", known_class = "region",
               n_starts = 2, seed = 1)
  expect_error(compare_models(fits$measurement, other), class = "latents_incomparable_models")
})

test_that("the fit does not depend on the order of the levels or of the rows", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- lpa(data, vars, n_profiles = 2, known_class = "region", invariance = "means",
             n_starts = 5, seed = 4, tol = 1e-10)
  reversed <- transform(data, region = factor(region, levels = c("south", "north")))
  backwards <- lpa(reversed, vars, n_profiles = 2, known_class = "region",
                   invariance = "means", n_starts = 5, seed = 4, tol = 1e-10)
  expect_equal(backwards$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  expect_identical(get_results(backwards, "known_classes")$known_class, c("south", "north"))
  expect_identical(fit$n_parameters, backwards$n_parameters)
  order <- withr::with_seed(5, sample.int(nrow(data)))
  shuffled <- lpa(data[order, ], vars, n_profiles = 2, known_class = "region",
                  invariance = "means", n_starts = 5, seed = 4, tol = 1e-10)
  expect_equal(shuffled$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  # The same unit keeps its classification wherever its row is.
  posterior <- function(x) {
    assigned <- get_results(x, "assignments")
    apply(assigned[c("posterior_profile_1", "posterior_profile_2")], 1L, max)
  }
  expect_equal(posterior(shuffled), posterior(fit)[order], tolerance = 1e-6)
})

test_that("the tables name the known classes by their values", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- lpa(data, vars, n_profiles = 2, known_class = "region", n_starts = 2, seed = 1)
  expect_identical(as.data.frame(get_results(fit, "known_classes")),
                   data.frame(known_class = c("north", "south"), n = c(140L, 160L),
                              proportion = c(140, 160) / 300))
  profiles <- get_results(fit, "profiles")
  expect_identical(unique(profiles$known_class), c("north", "south"))
  expect_identical(as.data.frame(fit), as.data.frame(profiles))
  sizes <- get_results(fit, "profile_probabilities")
  expect_equal(as.vector(tapply(sizes$probability, sizes$known_class, sum)), c(1, 1))
  assignments <- get_results(fit, "assignments")
  expect_identical(nrow(assignments), nrow(data))
  expect_identical(assignments$known_class, data$region)
  expect_identical(get_results(fit, "data")$region, data$region)
  posteriors <- get_results(fit, "posteriors")
  expect_identical(nrow(posteriors), 2L * nrow(data))
  criteria <- get_results(fit, "information_criteria")
  expect_equal(criteria$bic, -2 * fit$log_likelihood + fit$n_parameters * log(300))
  expect_output(print(fit), "known classes of `region` \\(north, south\\)")
  expect_output(print(summary(fit)), "profile_probabilities")
  expect_identical(stats::nobs(fit), 300L)
  expect_identical(attr(stats::logLik(fit), "df"), fit$n_parameters)
})

test_that("Wald inference covers every invariance level", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  invisible(lapply(c("full", "measurement", "means", "none"), function(invariance) {
    fit <- lpa(data, vars, n_profiles = 2, model = "EEI", known_class = "region",
               invariance = invariance, n_starts = 3, seed = 1, tol = 1e-10)
    table <- parameter_inference(fit)
    expect_true(all(is.finite(table$standard_error)))
    known <- table[table$level == "known_class", ]
    expect_equal(known$standard_error,
                 sqrt(c(140, 160) / 300 * c(160, 140) / 300 / 300))
    means <- table[table$parameter == "mean", ]
    expect_identical(all(is.na(means$known_class)), invariance != "none")
    robust <- parameter_inference(fit, vcov_type = "robust")
    expect_identical(dim(robust), dim(table))
  }))
  fit <- lpa(data, vars, 2, known_class = "region", n_starts = 2, seed = 1)
  expect_error(parameter_inference(fit, method = "bootstrap"),
               class = "latents_unsupported_inference")
  expect_error(parameter_inference(fit, data = data), class = "latents_bad_argument")
  # parameter_inference() carries no covariance of its own.
  expect_null(attr(parameter_inference(fit), "covariance"))
})

test_that("the shared-means information is the finite-difference curvature", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- lpa(data, vars, n_profiles = 2, model = "EEI", known_class = "region",
             invariance = "means", n_starts = 3, seed = 1, tol = 1e-12)
  table <- parameter_inference(fit)
  # The standard error of a shared mean from a central second difference of
  # the profile log likelihood in that mean alone is a lower bound: the full
  # information also accounts for the other parameters.
  shift <- function(delta) {
    parameters <- fit$parameters
    parameters <- lapply(parameters, function(block) {
      block$means[1L, 1L] <- block$means[1L, 1L] + delta
      block
    })
    sum(vapply(seq_along(parameters), function(class) {
      rows <- data$region == fit$known_class$levels[[class]]
      y <- as.matrix(data[rows, vars])
      p <- parameters[[class]]
      densities <- vapply(seq_len(2L), function(k) {
        apply(stats::dnorm(t(y), p$means[k, ], sqrt(p$variances[k, ])), 2L, prod)
      }, numeric(sum(rows)))
      sum(log(densities %*% as.vector(p$profile_probabilities)))
    }, numeric(1)))
  }
  h <- 1e-4
  curvature <- -(shift(h) - 2 * shift(0) + shift(-h)) / h^2
  conditional <- 1 / sqrt(curvature)
  reported <- table$standard_error[table$parameter == "mean" &
                                     table$outcome == "profile_1" & table$term == "y1"]
  expect_gte(reported, conditional * (1 - 1e-6))
  expect_lt(reported, conditional * 2)
})

test_that("predictions use each unit's known class", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  fit <- lpa(data, vars, n_profiles = 2, known_class = "region", invariance = "means",
             n_starts = 2, seed = 1)
  fitted <- predict(fit, type = "posterior")
  assignments <- get_results(fit, "assignments")
  expect_equal(fitted$probability_profile_1, assignments$posterior_profile_1,
               tolerance = 1e-10)
  fresh <- predict(fit, data[c(5, 200, 1), ], type = "posterior")
  expect_identical(fresh$known_class, data$region[c(5, 200, 1)])
  expect_equal(fresh$probability_profile_1, assignments$posterior_profile_1[c(5, 200, 1)],
               tolerance = 1e-10)
  expect_error(predict(fit, data[vars]), class = "latents_bad_data")
  expect_error(predict(fit, transform(data[1:3, ], region = "east")),
               class = "latents_bad_data")
})

test_that("known_class refuses what it cannot fit, by class", {
  data <- known_profile_data()
  vars <- c("y1", "y2", "y3")
  expect_error(lpa(data, vars, 2, known_class = "nowhere"), class = "latents_bad_data")
  expect_error(lpa(data, vars, 2, known_class = "y1"), class = "latents_bad_data")
  expect_error(lpa(transform(data, region = "one"), vars, 2, known_class = "region"),
               class = "latents_bad_data")
  missing_class <- data
  missing_class$region[[4L]] <- NA
  expect_error(lpa(missing_class, vars, 2, known_class = "region"), class = "latents_bad_data")
  expect_error(lpa(data, vars, 2, known_class = c("region", "covariate")),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, known_class = "region", invariance = "loose"),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, known_class = "region", profile_covariates = "covariate"),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, known_class = "region", model = "VVV", invariance = "means"),
               class = "latents_bad_argument")
  expect_error(lca(known_class_data(), paste0("u", 1:4), 2, known_class = "school",
                   invariance = "means"), class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, "EEI", known_class = "region"),
               class = "latents_bad_argument")
  rare <- known_class_data()
  rare$u1[rare$school == "a"] <- "no"
  expect_error(lca(rare, paste0("u", 1:4), 2, known_class = "school"),
               class = "latents_bad_data")
  expect_s3_class(lca(rare, paste0("u", 2:4), 2, known_class = "school", n_starts = 2,
                      seed = 1), "multilpa_known_class")
  expect_error(enumerate_lpa(data, vars, 1:2, known_class = "region"),
               class = "latents_bad_argument")
  fit <- lpa(data, vars, 2, known_class = "region", n_starts = 2, seed = 1)
  # Refused with the reason (R/known-class-methods.R), not as "not a fit".
  # three_step() and r3step() take the fit (test-known-class-three-step.R)
  # except under invariance = "none".
  separate <- lpa(data, vars, 2, known_class = "region", invariance = "none", n_starts = 2,
                  seed = 1)
  expect_error(three_step(separate, data, "covariate"), class = "latents_unsupported_three_step")
  expect_error(r3step(separate, data, "covariate"), class = "latents_unsupported_three_step")
  expect_error(bootstrap_lrt(fit, fit), class = "latents_not_a_fit")
  plain <- lpa(data, vars, 2, n_starts = 2, seed = 1)
  expect_error(bootstrap_lrt(plain, fit), "TECH14")
  expect_error(sensitivity(fit), class = "latents_bad_argument")
})

test_that("plot() draws the measurement in every known class", {
  skip_if_not_installed("ggplot2")
  data <- known_profile_data()
  fit <- lpa(data, c("y1", "y2", "y3"), 2, known_class = "region", n_starts = 2, seed = 1)
  drawn <- plot(fit)
  expect_s3_class(drawn, "ggplot")
  expect_setequal(levels(drawn$data$known_class), c("north", "south"))
  classes <- lca(known_class_data(), paste0("u", 1:4), 2, known_class = "school",
                 n_starts = 2, seed = 1)
  expect_s3_class(plot(classes), "ggplot")
  expect_error(plot(fit, what = "raincloud"), class = "latents_bad_argument")
})
