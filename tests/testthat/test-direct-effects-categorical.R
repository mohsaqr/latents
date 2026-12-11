# Direct effects of covariates on categorical indicators: the covariate moves
# the log odds of each category against the first by the same amount in every
# class (`direct_effects = "u ~ z"` on a categorical `u`). The comparisons
# with Mplus (User's Guide example 7.12) and Latent GOLD are in
# equivalence/direct-effects-categorical/.

skip_on_cran()

# Two classes, binary items a, b, c, a three-category nominal item `nom`
# (categories x, y, zz) moved by z, and a second covariate w.
categorical_direct_data <- function(seed = 11, n = 800) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE)
  z <- round(stats::rnorm(n), 4)
  w <- round(stats::runif(n, -1, 1), 4)
  share <- c(0.2, 0.8)
  frame <- data.frame(z = z, w = w,
                      a = stats::rbinom(n, 1, share[class]),
                      b = stats::rbinom(n, 1, share[class]),
                      c = stats::rbinom(n, 1, 1 - share[class]))
  frame$u <- stats::rbinom(n, 1, stats::plogis(c(-1, 1)[class] + 0.7 * z))
  second <- c(-0.5, 0.7)[class] + 0.8 * z
  third <- c(0.5, -0.4)[class] - 0.6 * z
  odds <- cbind(1, exp(second), exp(third))
  probability <- odds / rowSums(odds)
  frame$nom <- factor(c("x", "y", "zz")[vapply(seq_len(n), function(i) {
    sample.int(3L, 1L, prob = probability[i, ])
  }, integer(1))], levels = c("x", "y", "zz"))
  frame
}

# The observed-data log likelihood of a single-level fit, written from the
# model's definition: sum_i log sum_k pi_ik prod_j P(u_ij | k, z_i), the
# probabilities of an item with direct effects moved by its effects, a
# missing item contributing a factor of one.
definition_log_likelihood <- function(fit, data, items, priors) {
  effects <- fit$extra_data$item_direct$effects
  per_class <- vapply(seq_len(fit$n_profiles), function(k) {
    log_items <- vapply(items, function(item) {
      probabilities <- fit$response_probabilities[[item]]
      categories <- colnames(probabilities)
      logits <- matrix(log(probabilities[k, ]), nrow(data), length(categories),
                       byrow = TRUE)
      mine <- which(effects$indicator == item)
      invisible(lapply(mine, function(row) {
        column <- match(effects$category[[row]], categories)
        logits[, column] <<- logits[, column] +
          unname(fit$categorical_effects[[row]]) * data[[effects$covariate[[row]]]]
      }))
      log_probabilities <- logits - log(rowSums(exp(logits)))
      code <- match(as.character(data[[item]]), categories)
      ifelse(is.na(code), 0, log_probabilities[cbind(seq_len(nrow(data)),
                                                      ifelse(is.na(code), 1L, code))])
    }, numeric(nrow(data)))
    log(priors[, k]) + rowSums(log_items)
  }, numeric(nrow(data)))
  sum(log(rowSums(exp(per_class))))
}

test_that("with one class a binary item's effect is glm's logistic regression", {
  data <- categorical_direct_data()
  fit <- quietly(lca(data, c("a", "b", "u"), 1, tol = 1e-12,
                     direct_effects = "u ~ z + w"))
  reference <- stats::glm(u ~ z + w, family = stats::binomial, data = data)
  table <- get_results(fit, "direct_effects")
  expect_named(table, c("indicator", "covariate", "category", "estimate",
                        "standard_error", "statistic", "p_value", "conf_low",
                        "conf_high"))
  expect_equal(table$estimate, unname(stats::coef(reference)[c("z", "w")]), tolerance = 1e-7)
  expect_equal(table$standard_error,
               unname(summary(reference)$coefficients[c("z", "w"), "Std. Error"]),
               tolerance = 1e-5)
  expect_identical(table$category, c("1", "1"))
  # The class threshold at z = 0 is minus glm's intercept.
  responses <- subset(get_results(fit, "responses"), indicator == "u" & category == "0")
  expect_equal(responses$threshold, -unname(stats::coef(reference)[["(Intercept)"]]),
               tolerance = 1e-7)
  # The other items are independent of u and of each other in one class.
  others <- sum(vapply(c("a", "b"), function(item) {
    share <- mean(data[[item]])
    sum(stats::dbinom(data[[item]], 1, share, log = TRUE))
  }, numeric(1)))
  expect_equal(fit$log_likelihood, as.numeric(stats::logLik(reference)) + others,
               tolerance = 1e-10)
})

test_that("with one class a nominal item's effects are a multinomial logit's", {
  skip_if_not_installed("nnet")
  data <- categorical_direct_data()
  fit <- quietly(lca(data, c("a", "nom"), 1, tol = 1e-12, direct_effects = "nom ~ z"))
  reference <- nnet::multinom(nom ~ z, data = data, trace = FALSE, reltol = 1e-14,
                              maxit = 1000L)
  table <- get_results(fit, "direct_effects")
  expect_identical(table$category, c("y", "zz"))
  expect_equal(table$estimate, unname(stats::coef(reference)[, "z"]), tolerance = 1e-5)
  expect_equal(table$standard_error, unname(summary(reference)$standard.errors[, "z"]),
               tolerance = 1e-4)
})

test_that("the likelihood is the model's, with and without membership covariates", {
  data <- categorical_direct_data()
  items <- c("a", "b", "c", "nom")
  fit <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-10,
                     direct_effects = "nom ~ z"))
  priors <- matrix(fit$profile_probabilities[1L, ], nrow(data), 2L, byrow = TRUE)
  expect_equal(definition_log_likelihood(fit, data, items, priors), fit$log_likelihood,
               tolerance = 1e-10)
  # Parameters: 2 x (1 + 1 + 1 + 2) responses, 2 effects, 1 class share.
  expect_identical(as.integer(fit$n_parameters), 13L)
  with_covariate <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-10,
                                direct_effects = "nom ~ z", profile_covariates = "w"))
  expect_s3_class(with_covariate, "multilpa_covariates")
  coefficients <- with_covariate$profile_coefficients
  logit <- coefficients[1L, 1L] + coefficients[2L, 1L] * data$w
  priors <- cbind(stats::plogis(logit), 1 - stats::plogis(logit))
  expect_equal(definition_log_likelihood(with_covariate, data, items, priors),
               with_covariate$log_likelihood, tolerance = 1e-10)
  expect_identical(as.integer(with_covariate$n_parameters), 14L)
  # Missing items contribute a factor of one.
  gappy <- data
  set.seed(5)
  gappy$nom[sample(nrow(gappy), 60)] <- NA
  gappy$a[sample(nrow(gappy), 40)] <- NA
  missing_fit <- quietly(lca(gappy, items, 2, n_starts = 3, seed = 1, tol = 1e-10,
                             missing = "fiml", direct_effects = "nom ~ z"))
  priors <- matrix(missing_fit$profile_probabilities[1L, ], nrow(data), 2L, byrow = TRUE)
  expect_equal(definition_log_likelihood(missing_fit, gappy, items, priors),
               missing_fit$log_likelihood, tolerance = 1e-10)
})

test_that("effects held at zero give the likelihood of the model without them", {
  data <- categorical_direct_data()
  items <- c("a", "b", "c", "nom")
  plain <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-10))
  direct <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-10,
                        direct_effects = "nom ~ z"))
  point <- plain[c("means", "variances", "profile_probabilities", "group_probabilities",
                   "response_probabilities")]
  point$categorical_effects <- c(0, 0)
  held <- .multilpa_expectation(matrix(numeric(0), nrow(data), 0L), plain$group_index,
                                point, plain$categorical_data, extra = direct$extra_data)
  expect_equal(held$log_likelihood, plain$log_likelihood, tolerance = 1e-10)
  expect_identical(direct$n_parameters, plain$n_parameters + 2L)
  expect_gte(direct$log_likelihood, plain$log_likelihood)
})

test_that("EM never lowers the likelihood and the score vanishes at the estimate", {
  data <- categorical_direct_data()
  fit <- quietly(lca(data, c("a", "b", "c", "nom", "u"), 2, n_starts = 2, seed = 1,
                     tol = 1e-12, acceleration = "none",
                     direct_effects = c("nom ~ z + w", "u ~ z")))
  expect_true(fit$converged)
  expect_gte(min(diff(fit$log_likelihood_history)), -1e-9)
  # The analytic score is the gradient of the likelihood, away from the
  # estimate too.
  theta <- .multilpa_coefficients(fit, "unconstrained")
  codes <- fit$categorical_data
  x <- matrix(numeric(0), nrow(data), 0L)
  objective <- function(values) {
    -.multilpa_expectation(x, fit$group_index, .multilpa_decode(values, fit), codes,
                           extra = fit$extra_data)$log_likelihood
  }
  moved <- unname(theta) + seq_along(theta) %% 3 * 0.05
  numeric_gradient <- vapply(seq_along(moved), function(j) {
    step <- 1e-6
    up <- moved
    up[j] <- up[j] + step
    down <- moved
    down[j] <- down[j] - step
    (objective(up) - objective(down)) / (2 * step)
  }, numeric(1))
  analytic <- .multilpa_score(moved, x, fit, codes)
  expect_equal(analytic, numeric_gradient, tolerance = 1e-6)
  expect_lt(max(abs(.multilpa_score(unname(theta), x, fit, codes))), 1e-3)
})

test_that("reordering the categories or rescaling the covariate reparameterises the effects", {
  data <- categorical_direct_data()
  items <- c("a", "b", "c", "nom")
  base <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-12,
                      direct_effects = "nom ~ z"))
  effects <- get_results(base, "direct_effects")
  reordered_data <- transform(data, nom = factor(as.character(nom), levels = c("zz", "y", "x")))
  reordered <- quietly(lca(reordered_data, items, 2, n_starts = 3, seed = 1, tol = 1e-12,
                           direct_effects = "nom ~ z"))
  expect_equal(reordered$log_likelihood, base$log_likelihood, tolerance = 1e-9)
  # Against zz: y vs zz = b_y - b_zz, x vs zz = -b_zz.
  expect_equal(get_results(reordered, "direct_effects")$estimate,
               c(effects$estimate[[1L]] - effects$estimate[[2L]], -effects$estimate[[2L]]),
               tolerance = 1e-5)
  invisible(lapply(c(1000, 1e-3), function(factor) {
    scaled <- quietly(lca(transform(data, z = z * factor), items, 2, n_starts = 3, seed = 1,
                          tol = 1e-12, direct_effects = "nom ~ z"))
    expect_equal(scaled$log_likelihood, base$log_likelihood, tolerance = 1e-9)
    table <- get_results(scaled, "direct_effects")
    expect_equal(table$estimate * factor, effects$estimate, tolerance = 1e-5)
    expect_equal(table$standard_error * factor, effects$standard_error, tolerance = 1e-4)
  }))
  # A shifted covariate moves the probabilities at zero, not the effects or
  # their errors.
  shifted <- quietly(lca(transform(data, z = z + 25), items, 2, n_starts = 3, seed = 1,
                         tol = 1e-12, direct_effects = "nom ~ z"))
  expect_equal(shifted$log_likelihood, base$log_likelihood, tolerance = 1e-9)
  table <- get_results(shifted, "direct_effects")
  expect_equal(table$estimate, effects$estimate, tolerance = 1e-5)
  expect_equal(table$standard_error, effects$standard_error, tolerance = 1e-4)
})

test_that("integer weights fit as the rows repeated", {
  data <- categorical_direct_data(n = 400)
  set.seed(9)
  data$weight <- sample(1:3, nrow(data), TRUE)
  items <- c("a", "b", "c", "nom")
  weighted <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-12,
                          weights = "weight", direct_effects = "nom ~ z"))
  repeated <- quietly(lca(data[rep(seq_len(nrow(data)), data$weight), ], items, 2,
                          n_starts = 3, seed = 1, tol = 1e-12, direct_effects = "nom ~ z"))
  expect_equal(unname(weighted$categorical_effects), unname(repeated$categorical_effects),
               tolerance = 1e-6)
})

test_that("predict, posteriors, residuals, simulation and refits use the covariates", {
  data <- categorical_direct_data(n = 500)
  items <- c("a", "b", "c", "nom")
  fit <- quietly(lca(data, items, 2, n_starts = 3, seed = 1, tol = 1e-10,
                     direct_effects = "nom ~ z"))
  expect_equal(predict(fit, newdata = data, type = "posterior"),
               predict(fit, type = "posterior"), tolerance = 1e-10)
  expect_error(predict(fit, newdata = subset(data, select = -z)), class = "latents_bad_data")
  # Each row's posterior is its own: rows with the same responses and other
  # covariate values are classified differently.
  posteriors <- predict(fit, type = "posterior")
  expect_equal(posteriors$probability_profile_1, unname(fit$subject_posteriors[, 1L]),
               tolerance = 1e-12)
  residuals <- get_results(fit, "residuals")
  expect_true(all(is.finite(residuals$statistic)))
  set.seed(4)
  drawn <- .multilpa_simulate(fit)
  expect_identical(drawn$z, data$z)
  expect_identical(.multilpa_refit_arguments(fit)$direct_effects, "nom ~ z")
  refit <- quietly(do.call(multilpa, c(list(data = .multilpa_resolve_data(fit, NULL),
                                            n_starts = 3, seed = 1, tol = 1e-10),
                                       .multilpa_refit_arguments(fit))))
  expect_equal(refit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  # Two-level fits take them, with robust standard errors.
  grouped <- transform(data, g = rep(seq_len(50), each = 10))
  two <- quietly(multilca(grouped, items, "g", 2, 1, n_starts = 3, seed = 1, tol = 1e-10,
                          direct_effects = "nom ~ z"))
  robust <- parameter_inference(two, vcov_type = "robust")
  expect_true(all(is.finite(subset(robust, parameter == "direct_effect")$standard_error)))
  expect_output(print(fit), "direct effects on categorical indicators nom ~ z")
})

test_that("a fit with continuous and categorical effects reports both", {
  data <- categorical_direct_data(n = 500)
  set.seed(3)
  data$y <- stats::rnorm(nrow(data), ifelse(data$a == 1, 1, 0)) + 0.5 * data$w
  fit <- quietly(lpa(data, c("y", "a", "b", "c", "nom"), 2, n_starts = 3, seed = 1,
                     tol = 1e-11, categorical = c("a", "b", "c", "nom"),
                     direct_effects = c("y ~ w", "nom ~ z")))
  table <- get_results(fit, "direct_effects")
  expect_identical(table$indicator, c("y", "nom", "nom"))
  expect_identical(table$category, c(NA, "y", "zz"))
  expect_true(all(is.finite(table$standard_error)))
  # A fit with effects on continuous indicators only has the table it had.
  continuous <- quietly(lpa(data, c("y", "a"), 2, n_starts = 2, seed = 1, tol = 1e-12,
                            categorical = "a", direct_effects = "y ~ w"))
  expect_named(get_results(continuous, "direct_effects"),
               c("indicator", "covariate", "estimate", "standard_error", "statistic",
                 "p_value", "conf_low", "conf_high"))
  expect_null(continuous$extra_data$item_direct)
  expect_null(continuous$categorical_effects)
})

test_that("categorical direct effects the model cannot hold are refused by class", {
  data <- transform(categorical_direct_data(n = 300), constant = 1,
                    gappy = replace(stats::rnorm(300), 3, NA), label = "q")
  items <- c("a", "b", "c", "nom")
  fit_with <- function(effects, ...) {
    lca(data, items, 2, n_starts = 1, seed = 1, direct_effects = effects, ...)
  }
  expect_error(fit_with("nom ~ a"), class = "latents_bad_argument")
  expect_error(fit_with("nom ~ absent"), class = "latents_bad_data")
  expect_error(fit_with("nom ~ constant"), class = "latents_bad_data")
  expect_error(fit_with("nom ~ gappy"), class = "latents_bad_data")
  expect_error(fit_with("nom ~ label"), class = "latents_bad_data")
  expect_error(fit_with("nom ~ z", noise = TRUE), class = "latents_bad_argument")
  # An ordinal item takes its direct effect on its location (LCA-08,
  # test-direct-effects-location.R).
  expect_s3_class(quietly(fit_with("nom ~ z", ordinal = "nom")), "multilpa")
  plain <- quietly(lca(data, items, 2, n_starts = 1, seed = 1))
  expect_error(lca(data, items, 2, n_starts = 1, seed = 1, start = starting_values(plain),
                   direct_effects = "nom ~ z"), class = "latents_bad_argument")
  # A covariate that separates an item's categories: the effect runs off, the
  # fit warns, and Wald inference is refused.
  separated <- transform(data, s = as.integer(z > 0))
  expect_warning(
    fit <- quietly(lca(separated, c("a", "b", "c", "s"), 2, n_starts = 2, seed = 1,
                       direct_effects = "s ~ z"),
                   classes = setdiff(.multilpa_expected_warnings,
                                     "latents_extreme_coefficients")),
    class = "latents_extreme_coefficients")
  expect_error(parameter_inference(fit), class = "latents_boundary_fit")
  # Probabilities at a covariate zero far outside the data cannot be held.
  expect_error(lca(transform(data, z = z + 3000), items, 2, n_starts = 1, seed = 1,
                   direct_effects = "nom ~ z"), class = "latents_all_starts_failed")
})
