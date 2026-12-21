# Regression tests of the review of the cluster random-effect mixtures
# (R/multilevel-random.R): one block per finding, named by it. Each fails on
# the code as reviewed (branch m5-multilevel, 1931aefb).

skip_on_cran()

# Classes of units within clusters; the class logit and the outcome's
# intercept each have a normal cluster effect.
review_data <- function(n_clusters = 30L, size = 8L, seed = 11L, logit_sd = 1.2,
                        intercept_sd = 0.8) {
  set.seed(seed)
  cluster <- rep(seq_len(n_clusters), each = size)
  n <- length(cluster)
  w <- stats::rnorm(n_clusters)[cluster]
  x <- stats::rnorm(n)
  class <- 1L + (stats::runif(n) <
                   stats::plogis(-0.2 + logit_sd * stats::rnorm(n_clusters)[cluster]))
  data.frame(
    school = cluster, row_id = seq_len(n), x = x, w = w,
    region = factor(sample(c("a", "b", "c"), n_clusters, TRUE)[cluster]),
    u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
    u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
    u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
    y = c(0, 3)[class] + c(1, -0.5)[class] * x +
      intercept_sd * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n),
    y2 = c(0, 2)[class] - x + stats::rnorm(n))
}
items <- c("u1", "u2", "u3")

# Clusters of one or two units, two classes 6 apart with a residual standard
# deviation of 0.5, and a random intercept of standard deviation 2: the
# integrand of a cluster has a mode per class configuration.
dyads <- function(n_clusters = 60L, seed = 101L) {
  set.seed(seed)
  size <- sample(1:2, n_clusters, TRUE)
  pair <- rep(seq_len(n_clusters), size)
  class <- sample(1:2, length(pair), TRUE)
  data.frame(pair = pair,
             y = c(0, 6)[class] + 2 * stats::rnorm(n_clusters)[pair] +
               stats::rnorm(length(pair), sd = 0.5))
}
dyad_spec <- function(data, points = 15L) {
  n <- nrow(data)
  block <- .mlr_block_regression(data$y, cbind(`(Intercept)` = rep(1, n)), matrix(0, n, 0L),
                                 rep(0, n), 2L, "varying", 1e-6)
  .mlr_spec(list(block), data$pair, 2L, random_intercept = TRUE, integration_points = points)
}
# The clusters' log likelihoods by stats::integrate() over pieces of the
# line, so that no mode is passed over.
integrated <- function(spec, theta) {
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  cuts <- seq(-12, 12, by = 0.5)
  vapply(seq_len(spec$n_clusters), function(j) {
    rows <- which(spec$cluster == j)
    integrand <- Vectorize(function(u) {
      at <- .mlr_units(spec, parts, context, 1L,
                       .mlr_effects(spec, matrix(u, spec$n_clusters, 1L)))
      exp(sum(at$marginal[rows]) + stats::dnorm(u, log = TRUE))
    })
    log(sum(vapply(seq_len(length(cuts) - 1L), function(piece) {
      stats::integrate(integrand, cuts[piece], cuts[piece + 1L], rel.tol = 1e-10,
                       abs.tol = 0)$value
    }, numeric(1))))
  }, numeric(1))
}

test_that("H1: a cluster's integrand with several modes is integrated over all of them", {
  data <- dyads()
  spec <- dyad_spec(data)
  theta <- c(0, 2, 0, 6, log(0.5), log(0.5))
  exact <- integrated(spec, theta)
  # A single unit: sum_k pi_k N(y; mu_k, sigma^2 + tau^2).
  single <- which(tabulate(data$pair) == 1L)
  y <- data$y[match(single, data$pair)]
  expect_equal(exact[single],
               log(0.5 * stats::dnorm(y, 0, sqrt(4.25)) + 0.5 * stats::dnorm(y, 6, sqrt(4.25))),
               tolerance = 1e-10)
  one_mode <- .mlr_evaluate(spec, theta, .mlr_locate(spec, theta))
  # The rule on one mode is wrong here, by more than a tenth in some cluster,
  spec_all <- spec
  spec_all$multimodal <- TRUE
  nodes <- .mlr_locate(spec_all, theta)
  all_modes <- .mlr_evaluate(spec_all, theta, nodes)
  expect_gt(max(abs(one_mode$cluster_log_likelihood - exact)), 0.1)
  # the rule over every mode is right, cluster by cluster,
  expect_equal(all_modes$cluster_log_likelihood, exact, tolerance = 1e-8)
  expect_gt(sum(nodes$n_modes > 1L), 0L)
  # and the check sees the difference wherever the one mode's rule sits.
  check <- .mlr_mode_check(spec, theta, one_mode$log_likelihood)
  expect_equal(check$change, sum(exact) - one_mode$log_likelihood, tolerance = 1e-6)
  # A cluster with one mode keeps the adaptive rule's value exactly.
  unimodal <- nodes$n_modes == 1L
  expect_identical(all_modes$cluster_log_likelihood[unimodal],
                   one_mode$cluster_log_likelihood[unimodal])
  # The scores of the rule over every mode are derivatives of its value.
  adaptive <- .mlr_adaptive(spec_all)
  scores <- colSums(adaptive(theta, scores = TRUE)$scores)
  numeric <- vapply(seq_along(theta), function(p) {
    step <- replace(numeric(length(theta)), p, 1e-5)
    (adaptive(theta + step)$log_likelihood - adaptive(theta - step)$log_likelihood) / 2e-5
  }, numeric(1))
  expect_equal(unname(scores), numeric, tolerance = 1e-5)
})

test_that("H1: a fit of dyads reports the likelihood of its estimates, and says how", {
  data <- dyads()
  expect_warning(
    fit <- mixture_regression(y ~ 1, data, n_classes = 2, id = "pair", random = "intercept",
                              n_starts = 1, seed = 1),
    class = "latents_quadrature_multimodal")
  expect_equal(as.numeric(logLik(fit)), sum(integrated(fit$spec, coef(fit))),
               tolerance = 1e-6)
  expect_gt(get_results(fit, "fit")$multimodal_clusters, 0L)
  expect_lt(abs(get_results(fit, "fit")$quadrature_change), 1e-6)
})

test_that("H1: clusters with one mode are integrated as before", {
  data <- review_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, id = "school", random = "intercept",
                            n_starts = 1, seed = 1)
  expect_identical(get_results(fit, "fit")$multimodal_clusters, 0L)
  expect_false(isTRUE(fit$spec$multimodal))
  check <- .mlr_mode_check(fit$spec, coef(fit), fit$log_likelihood)
  expect_identical(check$n_multimodal, 0L)
})

test_that("H2: several outcomes refuse random_membership", {
  data <- review_data()
  expect_error(
    mixture_regression(list(a = y ~ x, b = y2 ~ x), data, n_classes = 2, id = "school",
                       random_membership = TRUE, n_starts = 1, seed = 1),
    class = "latents_bad_argument")
})

test_that("M1: a random effect with covariates and no residual spread is not identified", {
  set.seed(21)
  cluster <- rep(seq_len(60L), each = 10L)
  n <- length(cluster)
  w <- stats::rnorm(60L)[cluster]
  class <- 1L + (stats::runif(n) < stats::plogis(-0.2 + w))
  data <- data.frame(school = cluster, w = w,
                     u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
                     u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
                     u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
                     u4 = as.integer(stats::runif(n) < c(0.1, 0.8)[class]))
  expect_error(
    withCallingHandlers(
      multilca(data, paste0("u", 1:4), "school", n_profiles = 2, random_membership = TRUE,
               group_covariates = "w", n_starts = 2, seed = 1),
      warning = function(condition) invokeRestart("muffleWarning")),
    class = "latents_not_identified")
})

test_that("M1: the covariates' slopes of the logits are reported with their errors", {
  data <- review_data(n_clusters = 40L)
  fit <- multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                  group_covariates = "w", n_starts = 1, seed = 1)
  membership <- get_results(fit, "membership")
  implied <- subset(membership, effect == "logit_through_random_effect")
  expect_identical(nrow(implied), 1L)
  estimates <- coef(fit)
  expect_equal(implied$estimate,
               estimates[["random.membership.class_1"]] * estimates[["random.membership.w"]])
  # The delta method: gradient (b, lambda) of lambda b.
  covariance <- vcov(fit)[c("random.membership.class_1", "random.membership.w"),
                          c("random.membership.class_1", "random.membership.w")]
  gradient <- c(estimates[["random.membership.w"]], estimates[["random.membership.class_1"]])
  expect_equal(implied$standard_error, sqrt(drop(gradient %*% covariance %*% gradient)),
               tolerance = 1e-4)
})

test_that("M2: the boundary is decided by the likelihood, not by the estimate's size", {
  # Twelve clusters of six and no cluster effect: the variance is at its
  # boundary. A search that stopped at a standard deviation of 0.01, where
  # the log likelihood is within the stopping rule's gain of its value at
  # zero, has not found an interior estimate.
  set.seed(302)
  cluster <- rep(seq_len(12L), each = 6L)
  n <- length(cluster)
  class <- 1L + (stats::runif(n) < 0.45)
  data <- data.frame(school = cluster,
                     u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
                     u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
                     u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]))
  # (Seventy-two rows also leave a response probability at its bound.)
  expect_warning(
    fit <- suppressWarnings(
      multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
               n_starts = 1, seed = 1), classes = "latents_boundary"),
    class = "latents_random_boundary")
  spec <- fit$spec
  value <- function(theta) .mlr_evaluate(spec, theta, .mlr_locate(spec, theta))$log_likelihood
  stopped <- replace(unname(coef(fit)), spec$index$loadings, 0.01)
  threshold <- .gi_gain_tolerance(1e-8, spec$n_units)
  expect_lt(abs(value(stopped) - value(replace(stopped, spec$index$loadings, 0))), threshold)
  found <- list(theta = stopped, converged = TRUE, gain = 0, modes = NULL, multimodal = FALSE,
                starts = fit$starts, n_best_replicated = 1L, replication_tolerance = 1,
                passed_over = NA_real_)
  expect_warning(
    assembled <- suppressWarnings(.mlr_assemble(spec, found, threshold),
                                  classes = "latents_boundary"),
    class = "latents_random_boundary")
  expect_true(assembled$boundary)
  expect_true("random.membership.class_1" %in% assembled$held)
  expect_identical(assembled$theta[["random.membership.class_1"]], 0)
  # The fit itself reports the standard deviation as zero, without an error.
  random <- get_results(fit, "random_effects")
  expect_identical(random$standard_deviation, 0)
  expect_true(is.na(random$standard_deviation_error))
  # A variance the likelihood does need is not a boundary.
  spread <- review_data()
  interior <- multilca(spread, items, "school", n_profiles = 2, random_membership = TRUE,
                       n_starts = 1, seed = 1)
  expect_false(interior$boundary)
  expect_gt(get_results(interior, "random_effects")$standard_deviation, 0.5)
})

test_that("M2: a standard deviation has no Wald test and no interval through zero", {
  data <- review_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, id = "school", random = "intercept",
                            random_membership = TRUE, n_starts = 1, seed = 1)
  coefficients <- get_results(fit, "coefficients")
  random <- subset(coefficients, block == "random")
  expect_identical(nrow(random), 2L)
  expect_true(all(is.na(random$statistic)))
  expect_true(all(is.na(random$p_value)))
  expect_true(all(random$conf_low > 0))
  # On the log scale: estimate * exp(-+ z se / estimate).
  expect_equal(random$conf_low,
               random$estimate * exp(-stats::qnorm(0.975) * random$standard_error /
                                       random$estimate))
  others <- subset(coefficients, block != "random")
  expect_false(anyNA(others$statistic))
  intervals <- confint(fit)
  expect_identical(intervals$parameter, names(coef(fit)))
  expect_identical(intervals$conf_low, coefficients$conf_low)
  expect_identical(confint(fit, "random.intercept")$conf_high,
                   subset(coefficients, parameter == "random.intercept")$conf_high)
})

test_that("M3: the starts leave the basin of the model without random effects", {
  # Classes half a unit apart, clusters two units: without a random
  # intercept the classes split the clusters.
  set.seed(31)
  cluster <- rep(seq_len(60L), each = 10L)
  n <- length(cluster)
  class <- 1L + (stats::runif(n) < 0.5)
  data <- data.frame(school = cluster,
                     y = 0.5 * class + 2 * stats::rnorm(60L)[cluster] +
                       stats::rnorm(n, sd = 0.3))
  fit <- mixture_regression(y ~ 1, data, n_classes = 2, id = "school", random = "intercept",
                            n_starts = 4, seed = 1)
  starts <- get_results(fit, "starts")
  expect_setequal(unique(starts$kind), c("baseline", "perturbed", "wide", "centred"))
  expect_identical(subset(starts, kind %in% c("baseline", "centred"))$stage,
                   c("finished", "finished"))
  truth <- c(0, 2, 0.5, 1, log(0.3), log(0.3))
  from_truth <- .mlr_maximize(fit$spec, truth, tol = 1e-8)
  expect_gte(as.numeric(logLik(fit)), from_truth$log_likelihood - 1e-3)
  # The classes are those the generating values lead to (half a unit apart
  # there), not clusters split into high and low ones.
  estimates <- coef(fit)
  expect_equal(abs(estimates[["coefficient.(Intercept).class_2"]] -
                     estimates[["coefficient.(Intercept).class_1"]]),
               abs(from_truth$theta[[4L]] - from_truth$theta[[3L]]), tolerance = 0.02)
  expect_equal(estimates[["random.intercept"]], abs(from_truth$theta[[2L]]), tolerance = 0.02)
})

test_that("M3: the best start is reported with its convergence; replications are two-sided", {
  runs <- list(
    list(theta = 1, log_likelihood = -2000, converged = TRUE, gain = 0, modes = NULL,
         modes_unconverged = 0L, multimodal = FALSE),
    list(theta = 2, log_likelihood = -1950, converged = FALSE, gain = 1, modes = NULL,
         modes_unconverged = 0L, multimodal = FALSE),
    list(theta = 3, log_likelihood = -1960, converged = FALSE, gain = 1, modes = NULL,
         modes_unconverged = 0L, multimodal = FALSE))
  search <- function(select_start) {
    local_mocked_bindings(.mlr_maximize = function(spec, theta, tol, max_iter, polish = TRUE) {
      run <- runs[[theta]]
      if (!polish) run$converged <- FALSE
      run
    })
    .mlr_search(list(n_units = 100L),
                list(theta = list(1, 2, 3), kind = c("baseline", "perturbed", "perturbed")),
                1e-8, 10L, select_start)
  }
  highest <- search("likelihood")
  expect_identical(highest$log_likelihood, -1950)
  expect_false(highest$converged)
  expect_identical(highest$n_best_replicated, 1L)
  expect_true(is.na(highest$passed_over))
  settled <- search("converged")
  expect_identical(settled$log_likelihood, -2000)
  expect_true(settled$converged)
  # The higher starts are not replications of the reported one.
  expect_identical(settled$n_best_replicated, 1L)
  expect_identical(settled$passed_over, -1950)
  expect_identical(settled$starts$selected, c(TRUE, FALSE, FALSE))
})

test_that("M3: select_start is taken and passed to the search", {
  data <- review_data()
  fit <- multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                  n_starts = 1, seed = 1, select_start = "converged")
  expect_identical(fit$settings$select_start, "converged")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        select_start = "first"), class = "latents_bad_argument")
})

test_that("M4: too few clusters, or clusters of one row, are refused", {
  data <- review_data()
  lapply(1:2, function(n_schools) {
    expect_error(
      multilca(subset(data, school <= n_schools), items, "school", n_profiles = 2,
               random_membership = TRUE, n_starts = 1, seed = 1),
      class = "latents_too_few_groups")
  })
  expect_error(
    mixture_regression(y ~ x, subset(data, school <= 2), n_classes = 2, id = "school",
                       random = "intercept", n_starts = 1, seed = 1),
    class = "latents_too_few_groups")
  expect_error(
    mixture_regression(y ~ x, data, n_classes = 2, id = "row_id", random = "intercept",
                       n_starts = 1, seed = 1),
    class = "latents_not_identified")
  expect_error(
    multilca(data, items, "row_id", n_profiles = 2, random_membership = TRUE,
             n_starts = 1, seed = 1),
    class = "latents_not_identified")
})

test_that("L1: the enumerations refuse the random-effect models before fitting", {
  data <- review_data()
  expect_error(enumerate_classes(data, items, "school", categorical = items, n_profiles = 1:2,
                                 random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(enumerate_classes(data, c("y", "y2"), "school", n_profiles = 1:2,
                                 random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(enumerate_regressions(y ~ x, data, n_classes = 1:2, id = "school",
                                     random = "intercept"),
               class = "latents_bad_argument")
  expect_error(enumerate_regressions(y ~ x, data, n_classes = 1:2, id = "school",
                                     random_membership = TRUE),
               class = "latents_bad_argument")
})

test_that("L2: predict() refuses by class, simulate() draws, and BIC() is the fit's", {
  data <- review_data()
  fit <- multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                  n_starts = 1, seed = 1)
  expect_error(predict(fit), class = "latents_unsupported_prediction")
  drawn <- simulate(fit, seed = 1)
  expect_named(drawn, c("sim", names(data), "true_class"))
  expect_identical(nrow(drawn), nrow(data))
  table <- get_results(fit, "fit")
  expect_equal(stats::BIC(fit), table$bic)
  expect_equal(stats::AIC(fit), table$aic)
  expect_identical(nobs(fit), table$n_clusters)
  # `sabic` counts what `bic` counts.
  expect_equal(table$sabic - table$bic,
               table$n_parameters * (log((table$n_clusters + 2) / 24) - log(table$n_clusters)))
  expect_equal(table$sabic, get_results(fit, "information_criteria")$sabic_groups)
})

test_that("L4: covariates of the random effect are terms, and their names are free", {
  data <- review_data(n_clusters = 40L)
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        group_covariates = "factor(region)", n_starts = 1, seed = 1),
               class = "latents_bad_data")
  incomplete <- transform(data, w = replace(w, school == 3L, NA))
  expect_error(mixture_regression(y ~ x, incomplete, n_classes = 2, id = "school",
                                  random_membership = TRUE, group_membership = ~ w,
                                  n_starts = 1, seed = 1), class = "latents_bad_data")
  # A term that is not a column: its model-matrix column is the covariate.
  squared <- mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                random_membership = TRUE, group_membership = ~ I(w^2),
                                n_starts = 1, seed = 1)
  expect_true("random.membership.I(w^2)" %in% names(coef(squared)))
  # A covariate called `membership` is a covariate, not a loading.
  renamed <- transform(data, membership = w)
  fit <- multilca(renamed, items, "school", n_profiles = 2, random_membership = TRUE,
                  group_covariates = "membership", n_starts = 1, seed = 1)
  expect_identical(nrow(get_results(fit, "random_effects")), 1L)
  expect_identical(subset(get_results(fit, "membership"), effect == "random_effect")$term,
                   "membership")
})

test_that("L5: a response probability at 0 is a declared boundary", {
  set.seed(41)
  cluster <- rep(seq_len(40L), each = 10L)
  n <- length(cluster)
  class <- 1L + (stats::runif(n) < stats::plogis(-0.2 + stats::rnorm(40L)[cluster]))
  data <- data.frame(school = cluster,
                     u1 = as.integer(class == 2L & stats::runif(n) < 0.7),
                     u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
                     u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
                     u4 = as.integer(stats::runif(n) < c(0.1, 0.8)[class]))
  expect_warning(
    fit <- multilca(data, paste0("u", 1:4), "school", n_profiles = 2,
                    random_membership = TRUE, n_starts = 1, seed = 1),
    class = "latents_boundary")
  expect_true(fit$boundary)
  emptied <- subset(get_results(fit, "coefficients"), parameter %in% fit$held)
  expect_gte(nrow(emptied), 1L)
  expect_true(all(is.na(emptied$standard_error)))
  expect_false(anyNA(subset(get_results(fit, "coefficients"),
                            !parameter %in% fit$held)$standard_error))
})

test_that("L6: two random effects are integrated as a fine fixed rule integrates them", {
  set.seed(3)
  cluster <- rep(1:6, c(3, 4, 2, 5, 3, 4))
  n <- length(cluster)
  block <- .mlr_block_regression(stats::rnorm(n), cbind(`(Intercept)` = 1, x1 = stats::rnorm(n)),
                                 matrix(0, n, 0L), rep(0, n), 2L, "varying", 1e-6)
  spec <- .mlr_spec(list(block), cluster, 2L, 1L, cbind(age = stats::rnorm(n)),
                    cbind(w = stats::rnorm(6)[cluster]), random_membership = TRUE,
                    random_intercept = TRUE, integration_points = 25L)
  set.seed(8)
  theta <- stats::rnorm(length(spec$names), sd = 0.6)
  adaptive <- .mlr_evaluate(spec, theta, .mlr_locate(spec, theta))
  # 80 x 80 Gauss-Hermite nodes at the prior, not moved to the clusters.
  fixed <- .agh_nodes(matrix(0, 6L, 2L), matrix(as.vector(diag(2L)), 6L, 4L, byrow = TRUE),
                      .agh_rule(80L, 2L))
  expect_equal(adaptive$cluster_log_likelihood,
               .mlr_evaluate(spec, theta, fixed)$cluster_log_likelihood, tolerance = 1e-8)
  # The scores, with the cross term of the two effects in the mode search.
  rule <- .mlr_adaptive(spec)
  scores <- rule(theta, scores = TRUE)$scores
  numeric <- vapply(seq_along(theta), function(p) {
    step <- replace(numeric(length(theta)), p, 1e-5)
    (rule(theta + step)$cluster_log_likelihood - rule(theta - step)$cluster_log_likelihood) /
      2e-5
  }, numeric(spec$n_clusters))
  expect_equal(unname(scores), numeric, tolerance = 1e-6)
})

test_that("L6: lca() refuses random_membership by class; a regression is invariant to row order", {
  data <- review_data()
  expect_error(lca(data, items, n_classes = 2, random_membership = TRUE),
               class = "latents_bad_argument")
  fit <- function(data) {
    mixture_regression(y ~ x, data, n_classes = 2, id = "school", membership = ~ x,
                       random = "intercept", n_starts = 1, seed = 1)
  }
  reference <- fit(data)
  set.seed(4)
  shuffled <- fit(transform(data, school = sprintf("s%03d", 500L - school))[sample(nrow(data)), ])
  expect_equal(as.numeric(logLik(shuffled)), as.numeric(logLik(reference)), tolerance = 1e-6)
  expect_equal(get_results(shuffled, "random_effects")$variance,
               get_results(reference, "random_effects")$variance, tolerance = 1e-3)
})

test_that("L8: the likelihood-ratio statistic uses the higher null likelihood", {
  data <- review_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, id = "school", random = "intercept",
                            n_starts = 1, seed = 1)
  table <- get_results(fit, "fit")
  null <- max(fit$baseline$log_likelihood, fit$null_log_likelihood)
  expect_equal(table$lr_statistic, 2 * (fit$log_likelihood - null))
  # A baseline search that ended in a worse solution does not inflate it.
  worse <- fit
  worse$baseline$log_likelihood <- fit$baseline$log_likelihood - 50
  expect_equal(get_results(worse, "fit")$lr_statistic,
               2 * (fit$log_likelihood - fit$null_log_likelihood))
})
