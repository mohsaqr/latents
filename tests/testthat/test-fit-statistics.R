# Fit statistics and tests: goodness_of_fit(), get_response_patterns(),
# wald_test(), score_tests(), compare_models(test = "vuong"),
# get_indicator_entropy() and get_moment_residuals(). Their comparisons with
# Mplus, Latent GOLD and poLCA are in tests/equivalence/test-fit-statistics.R;
# these tests check the formulas, invariances and refusals.

fit_statistics_data <- function(n = 400, seed = 7) {
  withr::with_seed(seed, {
    class <- stats::rbinom(n, 1, 0.45)
    binary <- vapply(c(0.2, 0.3, 0.25, 0.7), function(p) {
      stats::rbinom(n, 1, ifelse(class == 1, 1 - p, p))
    }, numeric(n))
    continuous <- vapply(c(0, 0.5, -0.5), function(shift) {
      stats::rnorm(n, mean = shift + 2.5 * class)
    }, numeric(n))
    data.frame(u1 = binary[, 1], u2 = binary[, 2], u3 = binary[, 3], u4 = binary[, 4],
               y1 = continuous[, 1], y2 = continuous[, 2], y3 = continuous[, 3])
  })
}
fs_data <- fit_statistics_data()
fs_lca <- suppressMessages(lca(fs_data, vars = c("u1", "u2", "u3", "u4"), n_classes = 2,
                               seed = 1, n_starts = 5, tol = 1e-10))
fs_lpa <- suppressMessages(lpa(fs_data, vars = c("y1", "y2", "y3"), n_profiles = 2,
                               model = "VVI", seed = 1, n_starts = 5, tol = 1e-10))

test_that("goodness_of_fit() follows its formulas from the response patterns", {
  table <- goodness_of_fit(fs_lca)
  expect_s3_class(table, "latents_table")
  result <- as.data.frame(table)
  expect_identical(result$statistic,
                   c("likelihood_ratio", "pearson", "cressie_read", "dissimilarity"))
  patterns <- as.data.frame(get_response_patterns(fs_lca))
  expect_identical(sum(patterns$observed), nrow(fs_data))
  n <- nrow(fs_data)
  observed <- patterns$observed
  expected <- patterns$expected
  # Pearson includes the cells no case occupies: their expected count is
  # n minus the expected counts of the observed patterns.
  value <- function(name) result$value[result$statistic == name]
  expect_equal(value("likelihood_ratio"), 2 * sum(observed * log(observed / expected)))
  expect_equal(value("pearson"), sum((observed - expected)^2 / expected) + (n - sum(expected)))
  # Cressie-Read with lambda = 2/3; an empty cell adds nothing.
  expect_equal(value("cressie_read"), 1.8 * sum(observed * ((observed / expected)^(2 / 3) - 1)))
  expect_equal(value("dissimilarity"),
               (sum(abs(observed - expected)) + n - sum(expected)) / (2 * n))
  # df = min(cells - 1, N) - q, with 2^4 = 16 cells.
  expect_equal(result$df[[1L]], 15 - fs_lca$n_parameters)
  expect_equal(patterns$standardized_residual,
               (observed - expected) / sqrt(expected * (1 - expected / n)))
})

test_that("goodness_of_fit() does not depend on the order of the indicators", {
  reordered <- suppressMessages(lca(fs_data, vars = c("u4", "u2", "u1", "u3"), n_classes = 2,
                                    seed = 1, n_starts = 5, tol = 1e-10))
  expect_equal(as.data.frame(goodness_of_fit(reordered))$value,
               as.data.frame(goodness_of_fit(fs_lca))$value, tolerance = 1e-6)
})

test_that("goodness_of_fit(iter = ) gives a reproducible bootstrap p-value", {
  first <- as.data.frame(goodness_of_fit(fs_lca, iter = 4, seed = 3, n_starts = 2))
  second <- as.data.frame(goodness_of_fit(fs_lca, iter = 4, seed = 3, n_starts = 2))
  expect_identical(first$bootstrap_p, second$bootstrap_p)
  expect_true(all(first$bootstrap_p > 0 & first$bootstrap_p <= 1))
  expect_identical(unique(first$n_valid), 4L)
})

test_that("goodness_of_fit() and get_response_patterns() refuse fits they do not cover", {
  expect_error(goodness_of_fit(fs_lpa), class = "latents_unsupported_fit_statistic")
  expect_error(get_response_patterns(fs_lpa), class = "latents_unsupported_fit_statistic")
  expect_error(goodness_of_fit(fs_data), class = "latents_not_a_fit")
  expect_error(goodness_of_fit(fs_lca, iter = -1), class = "latents_bad_argument")
})

test_that("wald_test() of one contrast is the squared z of the contrast", {
  hypothesis <- data.frame(outcome = c("profile_1", "profile_2"), term = "y1",
                           parameter = "mean", weight = c(1, -1))
  result <- as.data.frame(wald_test(fs_lpa, hypothesis))
  terms <- as.data.frame(parameter_inference(fs_lpa))
  means <- terms$estimate[terms$term == "y1" & terms$parameter == "mean"]
  covariance <- attr(parameter_inference(fs_lpa), "covariance")
  expect_equal(result$estimate, means[[1L]] - means[[2L]])
  expect_equal(result$statistic, (result$estimate / result$standard_error)^2)
  expect_identical(result$df, 1L)
  # Scaling a restriction by a constant leaves its statistic unchanged.
  scaled <- hypothesis
  scaled$weight <- 3 * scaled$weight
  expect_equal(as.data.frame(wald_test(fs_lpa, scaled))$statistic, result$statistic)
  expect_false(is.null(covariance))
})

test_that("wald_test() tests restrictions jointly and several tests at once", {
  hypothesis <- data.frame(outcome = rep(c("profile_1", "profile_2"), 2),
                           term = rep(c("y1", "y2"), each = 2), parameter = "mean",
                           weight = c(1, -1, 1, -1), restriction = rep(c("a", "b"), each = 2))
  joint <- as.data.frame(wald_test(fs_lpa, hypothesis))
  expect_identical(joint$df, 2L)
  expect_true(is.na(joint$estimate))
  hypothesis$test <- hypothesis$restriction
  separate <- as.data.frame(wald_test(fs_lpa, hypothesis, adjust = "holm"))
  expect_identical(nrow(separate), 2L)
  expect_equal(separate$p_adjusted, stats::p.adjust(separate$p_value, "holm"))
})

test_that("wald_test() refuses a malformed or singular hypothesis", {
  expect_error(wald_test(fs_lpa, data.frame(term = "y1", parameter = "nonsense")),
               class = "latents_bad_argument")
  expect_error(wald_test(fs_lpa, data.frame(term = "y1", parameter = "mean", colour = 1)),
               class = "latents_bad_argument")
  twice <- data.frame(outcome = "profile_1", term = "y1", parameter = "mean",
                      restriction = c("a", "b"))
  expect_error(wald_test(fs_lpa, twice), class = "latents_singular_restriction")
})

test_that("score_tests() is invariant to the order of the indicators", {
  first <- as.data.frame(score_tests(fs_lpa))
  expect_s3_class(score_tests(fs_lpa), "latents_table")
  # Three pairs, each in profile 1, profile 2, shared and varying.
  expect_identical(nrow(first), 12L)
  expect_true(all(first$statistic >= 0))
  reordered <- suppressMessages(lpa(fs_data, vars = c("y3", "y1", "y2"), n_profiles = 2,
                                    model = "VVI", seed = 1, n_starts = 5, tol = 1e-10))
  second <- as.data.frame(score_tests(reordered))
  key <- function(table) {
    paste(table$class, pmin(table$indicator_1, table$indicator_2),
          pmax(table$indicator_1, table$indicator_2))
  }
  expect_equal(second$statistic[match(key(first), key(second))], first$statistic,
               tolerance = 1e-4)
})

test_that("score_tests() for a dependence in one class is its profile-likelihood score", {
  # g^2 / c, with g and c the slope and curvature at zero of the profile log
  # likelihood of the omitted parameter (free parameters re-maximized):
  # the definition of the score statistic with the observed information.
  model <- latents:::.latents_score_model(fs_lpa)
  set <- Filter(function(s) identical(s$label, "profile_1") &&
                  identical(s$items, c("y1", "y2")), model$sets)[[1L]]
  profile <- function(value) {
    stats::optim(model$theta, function(t) model$log_likelihood(t, list(set = set, value = value)),
                 method = "BFGS",
                 control = list(fnscale = -1, maxit = 5000, reltol = 1e-15))$value
  }
  steps <- c(-2e-3, 0, 2e-3)
  values <- vapply(steps, profile, numeric(1))
  slope <- (values[[3L]] - values[[1L]]) / (2 * steps[[3L]])
  curvature <- -(values[[3L]] - 2 * values[[2L]] + values[[1L]]) / steps[[3L]]^2
  result <- as.data.frame(score_tests(fs_lpa))
  ours <- result$statistic[result$class == "profile_1" & result$indicator_1 == "y1" &
                             result$indicator_2 == "y2"]
  expect_equal(ours, slope^2 / curvature, tolerance = 1e-3)
})

test_that("score_tests() refuses fits outside its scope", {
  eee <- suppressMessages(lpa(fs_data, vars = c("y1", "y2"), n_profiles = 2, model = "EEE",
                              seed = 1, n_starts = 3))
  expect_error(score_tests(eee), class = "latents_unsupported_fit_statistic")
  expect_error(score_tests(fs_data), class = "latents_not_a_fit")
})

test_that("compare_models(test = \"vuong\") is antisymmetric in the order of the models", {
  eei <- suppressMessages(lpa(fs_data, vars = c("y1", "y2", "y3"), n_profiles = 2,
                              model = "EEI", seed = 1, n_starts = 5, tol = 1e-10))
  forward <- as.data.frame(compare_models(eei, fs_lpa, test = "vuong"))
  backward <- as.data.frame(compare_models(fs_lpa, eei, test = "vuong"))
  expect_true(all(is.na(forward[1L, c("vuong_lr", "omega2", "vuong_z")])))
  expect_equal(forward$vuong_lr[[2L]], -backward$vuong_lr[[2L]])
  expect_equal(forward$vuong_z[[2L]], -backward$vuong_z[[2L]])
  expect_equal(forward$omega2[[2L]], backward$omega2[[2L]])
  expect_equal(forward$vuong_lr[[2L]], 2 * (fs_lpa$log_likelihood - eei$log_likelihood))
  # EEI is nested in VVI: the robust LR test applies, the z test does not.
  expect_identical(forward$vuong_regime[[2L]], "nested")
  expect_true(is.na(forward$vuong_p[[2L]]))
  expect_true(forward$vuong_lr_p[[2L]] >= 0 && forward$vuong_lr_p[[2L]] <= 1)
})

test_that("compare_models(test = \"vuong\") refuses fits to different units", {
  shorter <- suppressMessages(lpa(fs_data[seq_len(300), ], vars = c("y1", "y2", "y3"),
                                  n_profiles = 2, model = "VVI", seed = 1, n_starts = 3))
  expect_error(compare_models(fs_lpa, shorter, test = "vuong"),
               class = "latents_incomparable_models")
})

test_that("get_indicator_entropy() of a single indicator is the model's entropy", {
  one <- suppressMessages(lpa(fs_data, vars = "y1", n_profiles = 2, seed = 1, n_starts = 3))
  indicator <- as.data.frame(get_indicator_entropy(one))
  overall <- as.data.frame(get_entropy(one))
  expect_equal(indicator$relative_entropy,
               overall$relative_entropy[overall$level == "individuals"])
  several <- as.data.frame(get_indicator_entropy(fs_lca))
  expect_identical(several$indicator, c("u1", "u2", "u3", "u4"))
  expect_true(all(several$relative_entropy >= 0 & several$relative_entropy <= 1))
})

test_that("get_moment_residuals() vanish for a model that frees every covariance", {
  vvv <- suppressMessages(lpa(fs_data, vars = c("y1", "y2", "y3"), n_profiles = 2,
                              model = "VVV", seed = 1, n_starts = 5, tol = 1e-12))
  residuals <- as.data.frame(get_moment_residuals(vvv))
  within <- subset(residuals, profile != "overall")
  expect_lt(max(abs(within$residual)), 1e-6)
  # Under VVI the covariance residual is the posterior-weighted covariance.
  diagonal <- as.data.frame(get_moment_residuals(fs_lpa))
  posterior <- fs_lpa$subject_posteriors[, 1L]
  y <- as.matrix(fs_data[c("y1", "y2")])
  centred <- sweep(y, 2L, colSums(posterior * y) / sum(posterior))
  weighted <- sum(posterior * centred[, 1L] * centred[, 2L]) / sum(posterior)
  ours <- diagonal$residual[diagonal$profile == "profile_1" & diagonal$moment == "covariance" &
                              diagonal$indicator_1 == "y1" & diagonal$indicator_2 == "y2"]
  expect_equal(ours, weighted, tolerance = 1e-8)
})

test_that("get_indicator_entropy() and get_moment_residuals() refuse fits they do not cover", {
  expect_error(get_moment_residuals(fs_lca), class = "latents_unsupported_fit_statistic")
  expect_error(get_indicator_entropy(fs_data), class = "latents_not_a_fit")
  expect_error(get_moment_residuals(fs_data), class = "latents_not_a_fit")
})
