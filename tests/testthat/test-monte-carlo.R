# monte_carlo(): the tables, their formulas, the streams, the class matching,
# the likelihood-ratio power, the failure accounting and the refusals.

mc_population <- function(n = 200L, seed = 5L) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6))
  means <- rbind(c(0, 0, 0), c(2.5, 2, 0.3))
  data <- as.data.frame(matrix(stats::rnorm(n * 3L), n) + means[class, ])
  names(data) <- c("y1", "y2", "y3")
  withCallingHandlers(
    lpa(data, c("y1", "y2", "y3"), n_profiles = 2, model = "EEI", n_starts = 3, seed = 1),
    warning = function(condition) invokeRestart("muffleWarning"))
}

test_that("a study returns its tables, one row per what they describe", {
  population <- mc_population()
  study <- monte_carlo(population, n = 150, reps = 4, seed = 1)
  expect_s3_class(study, "latents_monte_carlo")
  parameters <- as.data.frame(study)
  expect_s3_class(parameters, "data.frame")
  expect_true(all(c("model", "population", "average", "sd", "se_average", "se_ratio",
                    "bias", "relative_bias", "mse", "coverage", "power",
                    "n_estimates", "aligned") %in% names(parameters)))
  # Every parameter of the population model has a row and its value.
  reference <- as.data.frame(parameter_inference(population))
  expect_identical(nrow(parameters), nrow(reference))
  expect_equal(parameters$population, reference$estimate)
  candidates <- get_candidates(study)
  expect_identical(nrow(candidates), 4L)
  expect_true(all(candidates$valid))
  best <- get_best(study)
  expect_identical(sort(unique(best$criterion)), c("aic", "bic", "sabic"))
  summary_table <- summary(study)
  expect_s3_class(summary_table, "summary_latents_monte_carlo")
  expect_identical(nrow(as.data.frame(summary_table)), 1L)
  estimates <- get_replication(study)
  expect_identical(nrow(estimates), 4L * nrow(reference))
  expect_output(print(study), "Monte Carlo study: 4 replications of 150 units")
  expect_output(print(summary_table), "analysis models across the replications")
})

test_that("the parameter table is the formula over the replications", {
  population <- mc_population()
  study <- monte_carlo(population, n = 150, reps = 5, seed = 2)
  estimates <- get_replication(study)
  parameters <- as.data.frame(study)
  one <- subset(estimates, outcome == "profile_2" & term == "y1" & parameter == "mean")
  row <- subset(parameters, outcome == "profile_2" & term == "y1" & parameter == "mean")
  truth <- row$population
  expect_equal(row$average, mean(one$estimate))
  expect_equal(row$sd, stats::sd(one$estimate))
  expect_equal(row$se_average, mean(one$standard_error))
  expect_equal(row$se_ratio, mean(one$standard_error) / stats::sd(one$estimate))
  expect_equal(row$bias, mean(one$estimate) - truth)
  expect_equal(row$mse, mean((one$estimate - truth)^2))
  expect_equal(row$coverage, mean(one$conf_low <= truth & truth <= one$conf_high))
  expect_equal(row$power, mean(one$p_value < 0.05))
  # A variance is not tested against zero, so it has no power.
  variance <- subset(parameters, parameter == "variance")
  expect_true(all(is.na(variance$power)))
})

test_that("a seed reproduces the study on one core or several and restores the caller's RNG", {
  population <- mc_population()
  kind <- RNGkind()
  set.seed(42)
  expected <- stats::runif(1)
  set.seed(42)
  first <- monte_carlo(population, n = 120, reps = 3, seed = 9)
  expect_identical(RNGkind(), kind)
  expect_identical(stats::runif(1), expected)
  second <- monte_carlo(population, n = 120, reps = 3, seed = 9)
  expect_identical(as.data.frame(first), as.data.frame(second))
  skip_on_cran()
  skip_on_os("windows")
  parallel <- monte_carlo(population, n = 120, reps = 3, seed = 9, cores = 2)
  expect_identical(as.data.frame(parallel), as.data.frame(first))
  expect_identical(get_candidates(parallel), get_candidates(first))
})

test_that("classes are matched to the true ones whatever labels a refit takes", {
  estimated <- c(2L, 2L, 1L, 1L, 3L, 3L, 3L)
  truth <- c(1L, 1L, 3L, 3L, 2L, 2L, 1L)
  expect_identical(.mc_best_permutation(estimated, truth, 3L), c(3L, 1L, 2L))
  expect_identical(.mc_best_permutation(rep(1L, 4), rep(1L, 4), 1L), 1L)
  # Profile 1 is renamed without touching profile 10 or a group class.
  relabelled <- .mc_relabel(c("profile_1", "profile_10", "group_class_1:profile_2"),
                            "profile_", c(2L, 1L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L))
  expect_identical(relabelled, c("profile_2", "profile_10", "group_class_1:profile_1"))
  population <- mc_population()
  study <- monte_carlo(population, n = 150, reps = 4, seed = 3, starts = "random",
                       n_starts = 2)
  parameters <- as.data.frame(study)
  # With classes matched, the well-separated means stay near their values.
  means <- subset(parameters, parameter == "mean" & term == "y1")
  expect_equal(means$average, means$population, tolerance = 0.2)
})

test_that("n_classes enumerates and the selection proportions add to one", {
  population <- mc_population()
  study <- monte_carlo(population, n = 150, reps = 4, n_classes = 1:3, n_starts = 2,
                       seed = 4)
  best <- get_best(study)
  expect_identical(unique(best$model), c("k1", "k2", "k3"))
  sums <- tapply(best$proportion, best$criterion, sum)
  expect_equal(as.vector(sums), rep(1, 3))
  expect_identical(subset(best, criterion == "bic" & model == "k2")$chosen, 4L)
  parameters <- as.data.frame(study)
  expect_false(any(subset(parameters, model == "k3")$aligned))
  expect_true(all(subset(parameters, model == "k2")$aligned))
})

test_that("lrt gives the power of a likelihood-ratio test of a restriction", {
  population <- mc_population()
  restricted <- withCallingHandlers(
    lpa(population$data, c("y1", "y2", "y3"), n_profiles = 2, model = "EEI",
        n_starts = 3, seed = 1,
        constraints = data.frame(parameter = "mean", class = 1:2, indicator = "y3",
                                 equal = "a")),
    warning = function(condition) invokeRestart("muffleWarning"))
  study <- monte_carlo(population, n = 150, reps = 4, seed = 5,
                       analysis = list(full = population, equal_y3 = restricted),
                       lrt = c("equal_y3", "full"))
  candidates <- subset(get_candidates(study), model == "full")
  expect_identical(candidates$lrt_df, rep(1L, 4))
  expect_equal(candidates$lrt_p_value,
               stats::pchisq(candidates$lrt_statistic, 1, lower.tail = FALSE))
  power <- subset(get_best(study), criterion == "lrt" & model == "full")$proportion
  expect_equal(power, mean(candidates$lrt_p_value < 0.05))
  expect_error(monte_carlo(population, reps = 2, lrt = c("full", "equal_y3"),
                           analysis = list(full = population, equal_y3 = restricted)),
               class = "latents_bad_nesting")
})

test_that("failed replications are counted, reported and left out", {
  population <- mc_population()
  expect_warning(
    study <- monte_carlo(population, n = 150, reps = 3, seed = 6, starts = "random",
                         max_iter = 1, n_starts = 1),
    class = "latents_failed_replicates")
  candidates <- get_candidates(study)
  expect_true(all(!candidates$valid))
  expect_true(all(candidates$error == "the fit did not converge"))
  expect_identical(nrow(as.data.frame(study)), 0L)
  expect_identical(as.data.frame(summary(study))$n_failed, 3L)
})

test_that("monte_carlo() refuses invalid arguments and models it cannot refit", {
  population <- mc_population()
  expect_error(monte_carlo(population, reps = 1), class = "latents_bad_argument")
  expect_error(monte_carlo(population, reps = 2, alpha = 2), class = "latents_bad_argument")
  expect_error(monte_carlo(population, reps = 2, n = 0), class = "latents_bad_argument")
  expect_error(monte_carlo(population, reps = 2, seed = 1.5), class = "latents_bad_argument")
  expect_error(monte_carlo(population$data, reps = 2), class = "latents_not_a_fit")
  expect_error(monte_carlo(population, reps = 2, lrt = c("a", "b")),
               class = "latents_bad_argument")
  data <- population$data
  data$region <- rep(c("a", "b"), length.out = nrow(data))
  known <- withCallingHandlers(
    lpa(data, c("y1", "y2"), 2, known_class = "region", n_starts = 2, seed = 1),
    warning = function(condition) invokeRestart("muffleWarning"))
  expect_error(monte_carlo(known, reps = 2), class = "latents_unsupported_simulation")
})

test_that("a model at given values is the population, and its refits estimate", {
  set.seed(8)
  design <- data.frame(y1 = stats::rnorm(150), y2 = stats::rnorm(150))
  population <- lpa(design, c("y1", "y2"), n_profiles = 2, model = "EEI", max_iter = 0,
                    start = list(means = rbind(c(0, 0), c(2, 1)),
                                 variances = rbind(c(1, 1), c(1, 1)),
                                 profile_probabilities = rbind(c(0.4, 0.6)),
                                 group_probabilities = 1))
  study <- expect_no_warning(monte_carlo(population, n = 200, reps = 3, seed = 1))
  parameters <- as.data.frame(study)
  means <- subset(parameters, parameter == "mean")
  expect_equal(means$population, c(0, 0, 2, 1))
  shares <- subset(parameters, parameter == "probability" & level == "profile")
  expect_equal(shares$population, c(0.4, 0.6))
  expect_true(all(get_candidates(study)$converged))
})
