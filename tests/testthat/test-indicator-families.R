# Indicator families beyond the Poisson count and adjacent-category ordinal:
# censored-normal (Tobit) indicators, zero-inflated Poisson and negative-
# binomial counts, and cumulative logit / probit ordinal indicators.

skip_on_cran()

family_rows <- function(seed = 1, n = 600) {
  set.seed(seed)
  profile <- rbinom(n, 1, 0.5) + 1
  cumulative <- function(location, thresholds) {
    upper <- vapply(c(thresholds, Inf), function(t) plogis(t - location), numeric(n))
    1L + rowSums(runif(n) > upper)
  }
  inflated <- rbinom(n, 1, c(0.3, 0.15)[profile]) == 1
  data.frame(
    x = rnorm(n, c(0, 1.2)[profile]),
    low = pmax(rnorm(n, c(0.2, 1.4)[profile], c(1, 0.7)[profile]), 0.5),
    high = pmin(rnorm(n, c(0.5, -0.4)[profile], 1), 1.2),
    k = ifelse(inflated, 0, rpois(n, c(3, 1)[profile])),
    kn = ifelse(inflated, 0, rnbinom(n, size = 2, mu = c(3, 1)[profile])),
    o = cumulative(c(-0.8, 0.9)[profile], c(-1, 0.2, 1.1)),
    profile = profile)
}

family_fit <- function(data, vars, ...) {
  quietly(lpa(data, vars, 2, n_starts = 3, seed = 1, ...), "latents_single_level")
}

finite_gradient <- function(objective, theta, step = 1e-6) {
  vapply(seq_along(theta), function(index) {
    up <- theta
    down <- theta
    up[index] <- up[index] + step
    down[index] <- down[index] - step
    (objective(up) - objective(down)) / (2 * step)
  }, numeric(1))
}

# Analytic scores against central differences of the log likelihood, at a
# point moved off the maximum so the check is not trivially zero.
expect_scores <- function(fit, data, tolerance = 1e-5) {
  prepared <- .multilpa_inference_matrix(fit, data)
  theta <- unname(.multilpa_coefficients(fit, "unconstrained"))
  continuous <- seq_along(prepared$centers)
  theta[continuous] <- theta[continuous] - prepared$centers
  set.seed(9)
  theta <- theta + rnorm(length(theta), 0, 0.03)
  objective <- function(point) {
    -.multilpa_expectation(prepared$x, fit$group_index, .multilpa_decode(point, fit),
                           prepared$codes, unname(fit$sampling_weights),
                           fit$extra_data)$log_likelihood
  }
  analytic <- unname(.multilpa_score(theta, prepared$x, fit, prepared$codes))
  expect_equal(analytic, finite_gradient(objective, theta), tolerance = tolerance)
  expect_equal(-colSums(.multilpa_group_scores(theta, prepared$x, fit, prepared$codes)),
               analytic, tolerance = 1e-10)
}

test_that("a censored fit's likelihood is the Tobit density by hand", {
  data <- family_rows(2, n = 400)
  fit <- family_fit(data, c("x", "low", "high"), censored = c("low", "high"),
                    censoring = c(low = "below", high = "above"), tol = 1e-10)
  expect_identical(unname(fit$extra_data$censoring), c("below", "above"))
  # x: two means and two variances; each censored outcome the same; one logit.
  expect_equal(fit$n_parameters, 1 + 2 * 2 + 2 * (2 + 2))
  means <- fit$censored_means
  variances <- fit$censored_variances
  density_of <- function(value, side, bound, mean, sd) {
    ifelse(abs(value - bound) < 1e-12,
           pnorm(bound, mean, sd, lower.tail = identical(side, "below"), log.p = TRUE),
           dnorm(value, mean, sd, log = TRUE))
  }
  by_profile <- vapply(seq_len(2L), function(h) {
    log(fit$profile_probabilities[[h]]) +
      dnorm(data$x, fit$means[h, "x"], sqrt(fit$variances[h, "x"]), log = TRUE) +
      density_of(data$low, "below", 0.5, means[h, "low"], sqrt(variances[h, "low"])) +
      density_of(data$high, "above", 1.2, means[h, "high"], sqrt(variances[h, "high"]))
  }, numeric(nrow(data)))
  peak <- apply(by_profile, 1L, max)
  by_hand <- sum(peak + log(rowSums(exp(by_profile - peak))))
  expect_equal(fit$log_likelihood, by_hand, tolerance = 1e-10)
  table <- get_results(fit, "censored")
  expect_identical(nrow(table), 4L)
  expect_true(all(c("censoring", "lower", "upper", "mean", "variance",
                    "standard_error", "variance_standard_error") %in% names(table)))
  expect_true(all(is.finite(table$standard_error)))
})

test_that("censored scores are the gradient, varying and shared variances", {
  data <- family_rows(3, n = 300)
  data$w <- runif(nrow(data), 0.5, 2)
  vapply(c("varying", "equal"), function(variance_model) {
    fit <- family_fit(data, c("x", "low", "high"), censored = c("low", "high"),
                      censoring = c(low = "below", high = "above"),
                      variance_model = variance_model, weights = "w")
    expect_identical(fit$extra_data$censored_variance,
                     if (identical(variance_model, "equal")) "equal" else "varying")
    expect_scores(fit, data)
    TRUE
  }, logical(1))
})

test_that("zero-inflated counts: density, scores and recovery", {
  data <- family_rows(4, n = 1200)
  vapply(c("zero_inflated_poisson", "zero_inflated_negative_binomial"), function(model) {
    column <- if (identical(model, "zero_inflated_poisson")) "k" else "kn"
    count <- data[[column]]
    fit <- family_fit(data, c("x", column), count = column, count_model = model,
                      tol = 1e-10)
    inflation <- fit$count_inflation[, column]
    means <- fit$count_means[, column]
    count_density <- vapply(seq_len(2L), function(h) {
      base <- if (identical(model, "zero_inflated_poisson")) {
        dpois(count, means[[h]])
      } else {
        dnbinom(count, size = 1 / fit$count_dispersion[h, column], mu = means[[h]])
      }
      log(inflation[[h]] * (count == 0) + (1 - inflation[[h]]) * base)
    }, numeric(nrow(data)))
    by_profile <- vapply(seq_len(2L), function(h) {
      log(fit$profile_probabilities[[h]]) +
        dnorm(data$x, fit$means[h, "x"], sqrt(fit$variances[h, "x"]), log = TRUE) +
        count_density[, h]
    }, numeric(nrow(data)))
    peak <- apply(by_profile, 1L, max)
    expect_equal(fit$log_likelihood, sum(peak + log(rowSums(exp(by_profile - peak)))),
                 tolerance = 1e-10)
    order <- order(fit$means[, "x"])
    expect_equal(unname(means[order]), c(3, 1), tolerance = 0.25)
    expect_equal(unname(inflation[order]), c(0.3, 0.15), tolerance = 0.5)
    expect_scores(fit, data, tolerance = 1e-4)
    table <- get_results(fit, "count_means")
    expect_true(all(c("inflation", "inflation_standard_error") %in% names(table)))
    TRUE
  }, logical(1))
})

test_that("cumulative ordinal indicators: one profile is MASS::polr", {
  skip_if_not_installed("MASS")
  data <- family_rows(5, n = 500)
  vapply(c("logit", "probit"), function(link) {
    fit <- quietly(lpa(data, c("x", "o"), 1, ordinal = "o", ordinal_model = "cumulative",
                       link = link, tol = 1e-12), "latents_single_level")
    reference <- MASS::polr(factor(o) ~ 1, data = data, Hess = TRUE,
                            method = if (identical(link, "logit")) "logistic" else "probit")
    gaussian <- sum(dnorm(data$x, mean(data$x), sqrt(mean((data$x - mean(data$x))^2)),
                          log = TRUE))
    expect_equal(fit$log_likelihood, as.numeric(logLik(reference)) + gaussian,
                 tolerance = 1e-8)
    expect_equal(unname(fit$ordinal_intercepts$o), unname(reference$zeta),
                 tolerance = 1e-4)
    TRUE
  }, logical(1))
})

test_that("cumulative ordinal scores are the gradient; tables carry thresholds", {
  data <- family_rows(6, n = 500)
  vapply(c("logit", "probit"), function(link) {
    fit <- family_fit(data, c("x", "o"), ordinal = "o", ordinal_model = "cumulative",
                      link = link)
    expect_identical(fit$extra_data$ordinal_link, link)
    expect_equal(fit$n_parameters, 1 + 4 + 3 + 1)
    expect_scores(fit, data)
    table <- get_results(fit, "ordinal")
    expect_true("threshold" %in% names(table))
    expect_equal(as.vector(tapply(table$probability, table$profile, sum)), c(1, 1))
    inference <- parameter_inference(fit)
    expect_true("ordinal_threshold" %in% inference$parameter)
    expect_output(print(fit), sprintf("cumulative %s", link))
    TRUE
  }, logical(1))
  # The cumulative and the adjacent-category models are different models.
  adjacent <- family_fit(data, c("x", "o"), ordinal = "o")
  expect_false(isTRUE(all.equal(adjacent$log_likelihood,
                                family_fit(data, c("x", "o"), ordinal = "o",
                                           ordinal_model = "cumulative")$log_likelihood)))
})

test_that("relabelling the profiles leaves every family's likelihood unchanged", {
  data <- family_rows(7, n = 400)
  fit <- family_fit(data, c("x", "low", "k", "o"), censored = "low", count = "k",
                    count_model = "zero_inflated_poisson", ordinal = "o",
                    ordinal_model = "cumulative")
  swapped <- .multilpa_permute_profiles(fit, c(2L, 1L))
  parameters <- function(x) {
    list(means = x$means, variances = x$variances,
         profile_probabilities = x$profile_probabilities,
         ordinal_intercepts = x$ordinal_intercepts, ordinal_locations = x$ordinal_locations,
         count_means = x$count_means, count_inflation = x$count_inflation,
         censored_means = x$censored_means, censored_variances = x$censored_variances)
  }
  density <- function(x) {
    .latents_extra_log_density(x$extra_data, parameters(x), nrow(data), 2L)
  }
  expect_equal(density(swapped), density(fit)[, c(2L, 1L)], tolerance = 1e-12)
  expect_equal(swapped$ordinal_locations[2L, "o"], 0)
})

test_that("simulation, prediction and plots carry the new families", {
  data <- family_rows(8, n = 400)
  fit <- family_fit(data, c("x", "low", "high", "k", "o"), censored = c("low", "high"),
                    censoring = c(low = "below", high = "above"), count = "k",
                    count_model = "zero_inflated_negative_binomial", ordinal = "o",
                    ordinal_model = "cumulative", link = "probit")
  set.seed(10)
  drawn <- .latents_draw_extra(fit, rep(1:2, 1000))
  expect_gte(min(drawn$low), 0.5)
  expect_lte(max(drawn$high), 1.2)
  expect_gt(mean(drawn$low == 0.5), 0)
  expect_gt(mean(drawn$k == 0), mean(dpois(0, fit$count_means[, "k"])))
  expect_setequal(as.integer(as.character(drawn$o)), 1:4)
  simulated <- .multilpa_simulate(fit)
  expect_true(all(fit$vars %in% names(simulated)))
  expect_identical(nrow(simulated), nrow(data))
  predicted <- predict(fit, data)
  expect_equal(predicted$profile, unname(fit$subject_profiles))
  expect_s3_class(plot(fit), "ggplot")
})

test_that("bad arguments and data are refused by condition class", {
  data <- family_rows(9, n = 200)
  expect_error(lpa(data, c("x", "low"), 2, censored = "low", censoring = "sideways"),
               class = "latents_bad_argument")
  expect_error(lpa(data, c("x", "low"), 2, censored = "low",
                   censoring = c(other = "below")), class = "latents_bad_argument")
  expect_error(lpa(transform(data, low = 0.5), c("x", "low"), 2, censored = "low"),
               class = "latents_not_identified")
  expect_error(lpa(transform(data, low = ifelse(seq_along(low) == 1L, 2, 0.5)),
                   c("x", "low"), 2, censored = "low"), class = "latents_bad_data")
  expect_error(lpa(transform(data, low = ifelse(seq_along(low) == 1L, Inf, low)),
                   c("x", "low"), 2, censored = "low"), class = "latents_bad_data")
  expect_error(lpa(data, c("x", "o"), 2, ordinal = "o", link = "probit"),
               class = "latents_bad_argument")
  expect_warning(quietly(lpa(data, "x", 2, link = "probit", n_starts = 1),
                         "latents_single_level"),
                 class = "latents_unused_argument")
  fit <- family_fit(data, c("x", "low"), censored = "low")
  expect_error(predict(fit, transform(data, low = low - 10)), class = "latents_bad_data")
  expect_error(lta(data.frame(id = rep(1:50, each = 2), time = rep(1:2, 50),
                              x = rnorm(100), y = pmax(rnorm(100), 0)),
                   c("x", "y"), "id", 2, "time", censored = "y",
                   random_intercept = TRUE),
               class = "latents_bad_argument")
})

test_that("lta() takes censored and zero-inflated indicators", {
  set.seed(11)
  n <- 200
  state <- cbind(rbinom(n, 1, 0.5) + 1, 0)
  state[, 2L] <- ifelse(runif(n) < 0.8, state[, 1L], 3L - state[, 1L])
  long <- data.frame(id = rep(seq_len(n), each = 2), time = rep(1:2, n),
                     profile = as.vector(t(state)))
  long$y <- pmax(rnorm(2 * n, c(0, 1.5)[long$profile]), 0)
  long$k <- ifelse(runif(2 * n) < 0.2, 0, rpois(2 * n, c(1, 4)[long$profile]))
  fit <- quietly(lta(long, c("y", "k"), "id", 2, "time", censored = "y", count = "k",
                     count_model = "zero_inflated_poisson", n_starts = 2, seed = 1),
                 "latents_single_level")
  expect_s3_class(fit, "multilpa_lta")
  censored <- get_results(fit, "censored")
  expect_identical(nrow(censored), 2L)
  expect_true(all(c("mean", "variance") %in% names(censored)))
  expect_true("inflation" %in% names(get_results(fit, "count_means")))
})

test_that("a one-profile censored table reports its variance's standard error", {
  rows <- withr::with_seed(123, data.frame(y1 = pmax(stats::rnorm(300, 0.4, 1), 0),
                                           x = stats::rnorm(300), x2 = stats::rnorm(300)))
  fit <- lpa(rows, vars = c("x", "x2", "y1"), n_profiles = 1, censored = "y1", seed = 1)
  table <- get_results(fit, "censored")
  inference <- as.data.frame(parameter_inference(fit))
  expected <- subset(inference, parameter == "censored_variance")$standard_error
  expect_false(anyNA(table$variance_standard_error))
  expect_equal(table$variance_standard_error, expected)
})
