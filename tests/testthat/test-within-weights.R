# Observation-level weights in two-level mixtures: multilpa(weights_within =,
# weight_scale =, weight_scale_between =), Mplus WTSCALE and BWTSCALE. The
# pseudo log likelihood is
#   sum_j w_j log sum_b pi_b prod_i [sum_k p_{k|b} f_k(y_ij)]^{w_ij};
# design and tolerances are in equivalence/level1-weights-strata/README.md.

level_data <- function(seed = 20261214L) {
  withr::with_seed(seed, {
    n_clusters <- 40L
    sizes <- sample(8:12, n_clusters, replace = TRUE)
    cluster <- rep(seq_len(n_clusters), sizes)
    group_class <- sample(1:2, n_clusters, replace = TRUE)[cluster]
    profile <- ifelse(stats::runif(length(cluster)) < c(0.8, 0.2)[group_class], 1L, 2L)
    data.frame(cluster = cluster,
               y1 = c(0, 3)[profile] + stats::rnorm(length(cluster)),
               y2 = c(0, 3)[profile] + stats::rnorm(length(cluster)),
               within = sample(1:3, length(cluster), replace = TRUE),
               between = sample(1:2, n_clusters, replace = TRUE)[cluster],
               one = 1)
  })
}

level_fit <- function(data, ...) {
  multilpa(data, c("y1", "y2"), id = "cluster", n_profiles = 2, n_group_classes = 2,
           n_starts = 5, seed = 1, tol = 1e-11, ...)
}

# The kit's tolerances are absolute differences, so they are asserted with
# expect_lt() on the difference; expect_equal() compares relatively.

# Label-free comparison of two fits of the same model.
sorted_estimates <- function(fit) sort(unname(coef(fit)))

# Each row repeated `within` times; each cluster repeated `times` times under
# a new identifier.
replicate_rows <- function(data, clusters = FALSE) {
  rows <- data[rep(seq_len(nrow(data)), data$within), ]
  if (!clusters) return(rows)
  copies <- lapply(1:2, \(copy) {
    kept <- subset(rows, between >= copy)
    transform(kept, cluster = cluster + 1000L * copy)
  })
  do.call(rbind, copies)
}

test_that("the scaling of the within weights is the hand formula", {
  weights <- c(1, 2, 3, 4, 1, 1, 5)
  cluster <- c(1, 1, 1, 2, 2, 2, 2)
  expect_equal(.latents_scale_within_weights(weights, cluster, "unscaled"), weights)
  # Cluster: w n_j / sum w. Cluster 1: n = 3, sum = 6; cluster 2: n = 4, sum = 11.
  expect_equal(.latents_scale_within_weights(weights, cluster, "cluster"),
               c(c(1, 2, 3) * 3 / 6, c(4, 1, 1, 5) * 4 / 11), tolerance = 1e-12)
  # Effective: w sum w / sum w^2. Cluster 1: 6 / 14; cluster 2: 11 / 43.
  effective <- .latents_scale_within_weights(weights, cluster, "ecluster")
  expect_equal(effective, c(c(1, 2, 3) * 6 / 14, c(4, 1, 1, 5) * 11 / 43),
               tolerance = 1e-12)
  # Invariants: the sums are the cluster size and the effective sample size,
  # and neither scaling notices a constant factor inside a cluster.
  expect_equal(as.vector(tapply(.latents_scale_within_weights(weights, cluster, "cluster"),
                                cluster, sum)), c(3, 4), tolerance = 1e-12)
  expect_equal(as.vector(tapply(effective, cluster, sum)), c(36 / 14, 121 / 43),
               tolerance = 1e-12)
  rescaled <- weights * c(7, 7, 7, 0.1, 0.1, 0.1, 0.1)
  expect_equal(.latents_scale_within_weights(rescaled, cluster, "cluster"),
               .latents_scale_within_weights(weights, cluster, "cluster"), tolerance = 1e-12)
  expect_equal(.latents_scale_within_weights(rescaled, cluster, "ecluster"), effective,
               tolerance = 1e-12)
  # Clusters in any order of appearance.
  shuffled <- c(4, 2, 7, 1, 6, 3, 5)
  expect_equal(.latents_scale_within_weights(weights[shuffled], cluster[shuffled], "cluster"),
               .latents_scale_within_weights(weights, cluster, "cluster")[shuffled],
               tolerance = 1e-12)
})

test_that("integer within weights, unscaled, are the fit to the rows repeated", {
  data <- level_data()
  weighted <- level_fit(data, weights_within = "within", weight_scale = "unscaled")
  repeated <- level_fit(replicate_rows(data))
  expect_lt(abs(as.numeric(logLik(weighted)) - as.numeric(logLik(repeated))), 1e-6)
  expect_lt(max(abs(sorted_estimates(weighted) - sorted_estimates(repeated))), 1e-4)
  # Every row keeps its output row, and its posterior is a probability.
  expect_identical(nrow(weighted$subject_posteriors), nrow(data))
  expect_equal(unname(rowSums(weighted$subject_posteriors)), rep(1, nrow(data)),
               tolerance = 1e-12)
})

test_that("integer weights at both levels, unscaled, are rows and clusters repeated", {
  data <- level_data()
  weighted <- level_fit(data, weights = "between", weights_within = "within",
                        weight_scale = "unscaled", weight_scale_between = "unscaled")
  repeated <- level_fit(replicate_rows(data, clusters = TRUE))
  expect_lt(abs(as.numeric(logLik(weighted)) - as.numeric(logLik(repeated))), 1e-6)
  expect_lt(max(abs(sorted_estimates(weighted) - sorted_estimates(repeated))), 1e-4)
})

test_that("the log likelihood is the pseudo log likelihood, by hand", {
  data <- level_data()
  fit <- level_fit(data, weights = "between", weights_within = "within",
                   weight_scale = "ecluster")
  scaled <- data$within * ave(data$within, data$cluster, FUN = sum) /
    ave(data$within^2, data$cluster, FUN = sum)
  between <- tapply(data$between, data$cluster, min)
  between <- between * length(between) / sum(between)
  # log f_k(y_ij): independent normals within a profile.
  log_density <- vapply(1:2, \(k) {
    stats::dnorm(data$y1, fit$means[k, 1], sqrt(fit$variances[k, 1]), log = TRUE) +
      stats::dnorm(data$y2, fit$means[k, 2], sqrt(fit$variances[k, 2]), log = TRUE)
  }, numeric(nrow(data)))
  cluster_log <- vapply(1:2, \(b) {
    row <- log(exp(log_density) %*% fit$profile_probabilities[b, ])
    as.vector(tapply(scaled * row, data$cluster, sum)) + log(fit$group_probabilities[b])
  }, numeric(length(between)))
  by_hand <- sum(between * log(rowSums(exp(cluster_log))))
  expect_lt(abs(as.numeric(logLik(fit)) - by_hand), 1e-8)
})

test_that("weights of one are the unweighted fit under every scaling", {
  data <- level_data()
  plain <- level_fit(data)
  scalings <- expand.grid(within = c("cluster", "ecluster", "unscaled"),
                          between = c("sample", "unscaled"), stringsAsFactors = FALSE)
  fits <- Map(\(within, between) level_fit(
    data, weights = "one", weights_within = "one", weight_scale = within,
    weight_scale_between = between), scalings$within, scalings$between)
  log_likelihoods <- vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1))
  expect_lt(max(abs(log_likelihoods - as.numeric(logLik(plain)))), 1e-8)
  differences <- vapply(fits, \(fit) max(abs(coef(fit) - coef(plain))), numeric(1))
  expect_lt(max(differences), 1e-6)
})

test_that("the scale of the cluster weights moves no estimate, and the within scale does", {
  data <- level_data()
  sample_scaled <- level_fit(data, weights = "between", weights_within = "within")
  unscaled <- level_fit(data, weights = "between", weights_within = "within",
                        weight_scale_between = "unscaled")
  expect_equal(coef(unscaled), coef(sample_scaled), tolerance = 1e-5)
  # The between scale multiplies the log likelihood: sum of weights over clusters.
  between <- tapply(data$between, data$cluster, min)
  expect_equal(as.numeric(logLik(unscaled)) / as.numeric(logLik(sample_scaled)),
               sum(between) / length(between), tolerance = 1e-6)
  raw <- level_fit(data, weights = "between", weights_within = "within",
                   weight_scale = "unscaled")
  expect_gt(max(abs(sorted_estimates(raw) - sorted_estimates(sample_scaled))), 1e-4)
})

test_that("sample_size scales the products of the two levels' weights to the rows", {
  data <- level_data()
  sample_size <- level_fit(data, weights = "between", weights_within = "within",
                           weight_scale = "ecluster", weight_scale_between = "sample_size")
  scaled <- data$within * ave(data$within, data$cluster, FUN = sum) /
    ave(data$within^2, data$cluster, FUN = sum)
  between <- as.vector(tapply(data$between, data$cluster, min))
  constant <- nrow(data) / sum(between * tapply(scaled, data$cluster, sum))
  expect_equal(as.vector(sample_size$sampling_weights), between * constant,
               tolerance = 1e-12)
  # Invariant: the products of the cluster and the row weights sum to the rows.
  expect_equal(sum(as.vector(sample_size$sampling_weights)[data$cluster] *
                     attr(sample_size$sampling_weights, "within")), nrow(data),
               tolerance = 1e-12)
  # One constant on the cluster weights: the same estimates and errors as the
  # other two scalings, and a log likelihood in proportion.
  unscaled <- level_fit(data, weights = "between", weights_within = "within",
                        weight_scale = "ecluster", weight_scale_between = "unscaled")
  expect_equal(coef(sample_size), coef(unscaled), tolerance = 1e-5)
  expect_equal(as.numeric(logLik(sample_size)) / as.numeric(logLik(unscaled)), constant,
               tolerance = 1e-6)
  expect_equal(parameter_inference(sample_size)$standard_error,
               parameter_inference(unscaled)$standard_error, tolerance = 1e-4)
  # Cluster weights alone: the weights times the cluster sizes sum to the rows.
  alone <- level_fit(data, weights = "between", weight_scale_between = "sample_size")
  expect_equal(sum(as.vector(alone$sampling_weights) * table(data$cluster)), nrow(data),
               tolerance = 1e-12)
  expect_output(print(sample_size), "scaled to the number of rows")
  expect_error(level_fit(data, weight_scale_between = "sample_size"),
               class = "latents_bad_argument")
  expect_error(level_fit(data, weights = "between", weight_scale_between = "rows"),
               class = "latents_bad_argument")
})

test_that("the sandwich of a within-weighted fit uses the weighted cluster scores", {
  data <- level_data()
  fit <- level_fit(data, weights_within = "within")
  inference <- parameter_inference(fit)
  expect_identical(attr(inference, "vcov_type") %||% "robust", "robust")
  expect_true(all(is.finite(inference$standard_error)))
  # The cluster scores sum to zero at the maximum of the pseudo likelihood.
  scores <- attr(parameter_inference(fit, vcov_type = "robust"), "group_scores")
  expect_lt(max(abs(colSums(scores))), 1e-3)
  expect_identical(nrow(scores), 40L)
})

test_that("the default fit is the same with and without the new arguments' code", {
  data <- level_data()
  plain <- level_fit(data)
  again <- level_fit(data)
  expect_identical(coef(again), coef(plain))
  expect_null(plain$sampling_weights)
  # Cluster weights alone keep their released scaling and carry nothing new.
  weighted <- level_fit(data, weights = "between")
  expect_null(attributes(unname(weighted$sampling_weights)))
  expect_equal(sum(weighted$sampling_weights), 40)
})

test_that("bad level weights and unsupported combinations are refused by class", {
  data <- level_data()
  expect_error(level_fit(data, weight_scale = "cluster"), class = "latents_bad_argument")
  expect_error(level_fit(data, weight_scale_between = "unscaled"),
               class = "latents_bad_argument")
  expect_error(level_fit(data, weights_within = "within", weight_scale = "other"),
               class = "latents_bad_argument")
  expect_error(level_fit(data, weights_within = "absent"), class = "latents_bad_weights")
  expect_error(level_fit(data, weights_within = 3), class = "latents_bad_weights")
  expect_error(level_fit(transform(data, within = within - 1), weights_within = "within"),
               class = "latents_bad_weights")
  expect_error(level_fit(transform(data, within = -within), weights_within = "within"),
               class = "latents_bad_weights")
  expect_error(multilpa(data, c("y1", "y2"), id = "cluster", n_profiles = 2,
                        n_group_classes = 1, weights_within = "within"),
               class = "latents_unsupported_weights")
  expect_error(level_fit(data, weights_within = "within", centering = "grand"),
               class = "latents_unsupported_weights")
  expect_error(level_fit(data, weights_within = "within", profile_covariates = "one"),
               class = "latents_unsupported_weights")
})

test_that("multilca() takes the within weights: integer weights are rows repeated", {
  data <- transform(level_data(), u1 = as.integer(y1 > 1.5), u2 = as.integer(y2 > 1.5),
                    u3 = as.integer(y1 + y2 > 3), u4 = as.integer(y1 - y2 > 0))
  items <- c("u1", "u2", "u3", "u4")
  weighted <- multilca(data, items, id = "cluster", n_profiles = 2, n_group_classes = 2,
                       n_starts = 5, seed = 1, tol = 1e-11, weights_within = "within",
                       weight_scale = "unscaled")
  repeated <- multilca(replicate_rows(data), items, id = "cluster", n_profiles = 2,
                       n_group_classes = 2, n_starts = 5, seed = 1, tol = 1e-11)
  expect_lt(abs(as.numeric(logLik(weighted)) - as.numeric(logLik(repeated))), 1e-6)
})

test_that("the stratified sandwich of a one-class mean is survey::svymean()", {
  skip_if_not_installed("survey")
  design_data <- withr::with_seed(7L, {
    n_clusters <- 36L
    sizes <- sample(4:9, n_clusters, replace = TRUE)
    cluster <- rep(seq_len(n_clusters), sizes)
    stratum <- rep(rep(c("a", "b", "c"), each = 12L), sizes)
    data.frame(cluster = cluster, stratum = stratum,
               population = c(a = 120, b = 40, c = 20)[stratum],
               weight = c(a = 10, b = 3.5, c = 1.5)[stratum] *
                 stats::runif(n_clusters, 0.5, 1.5)[cluster],
               y = stats::rnorm(n_clusters, sd = 0.6)[cluster] + stats::rnorm(length(cluster)) +
                 c(a = 0, b = 1, c = 2)[stratum])
  })
  mean_error <- function(fit) {
    subset(as.data.frame(parameter_inference(fit)), parameter == "mean")$standard_error
  }
  # Clusters as the sampled units (Mplus TYPE = COMPLEX with STRATIFICATION, FINITE).
  clustered <- multilpa(design_data, "y", id = "cluster", n_profiles = 1,
                        n_group_classes = 1, weights = "weight", strata = "stratum",
                        fpc = "population", tol = 1e-12)
  reference <- survey::svymean(~y, survey::svydesign(
    ids = ~cluster, strata = ~stratum, fpc = ~population, weights = ~weight,
    data = design_data))
  expect_equal(unname(clustered$means[1, 1]), unname(coef(reference)), tolerance = 1e-8)
  expect_equal(mean_error(clustered), unname(survey::SE(reference))[1], tolerance = 1e-6)
  # Rows as the sampled units, and strata without a correction.
  rows <- transform(design_data, population = c(a = 2000, b = 800, c = 400)[stratum])
  single <- lpa(rows, "y", 1, weights = "weight", strata = "stratum", fpc = "population",
                tol = 1e-12)
  reference_rows <- survey::svymean(~y, survey::svydesign(
    ids = ~1, strata = ~stratum, fpc = ~population, weights = ~weight, data = rows))
  expect_equal(mean_error(single), unname(survey::SE(reference_rows))[1], tolerance = 1e-6)
  no_correction <- lpa(rows, "y", 1, weights = "weight", strata = "stratum", tol = 1e-12)
  reference_plain <- survey::svymean(~y, survey::svydesign(
    ids = ~1, strata = ~stratum, weights = ~weight, data = rows))
  expect_equal(mean_error(no_correction), unname(survey::SE(reference_plain))[1],
               tolerance = 1e-6)
})
