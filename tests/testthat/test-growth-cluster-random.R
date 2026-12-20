# Two-level growth mixtures with a continuous cluster random intercept
# (mixture_regression(cluster_random = "intercept"); R/growth-cluster-random.R).
# Kit: equivalence/two-level-fmm-growth/README.md.

# Occasions within persons within clusters, generated from the model.
gcr_simulate <- function(seed, n_clusters, n_persons, intercepts, slopes, shares,
                         random_sd, slope_sd = 0, residual_sd, cluster_sd,
                         times = 0:3, first_cluster = n_persons) {
  set.seed(seed)
  sizes <- c(first_cluster, rep(n_persons, n_clusters - 1L))
  school <- rep(seq_len(n_clusters), sizes)
  n <- length(school)
  class <- sample(seq_along(shares), n, replace = TRUE, prob = shares)
  level <- intercepts[class] + stats::rnorm(n, 0, random_sd) +
    stats::rnorm(n_clusters, 0, cluster_sd)[school]
  slope <- slopes[class] + stats::rnorm(n, 0, slope_sd)
  long <- data.frame(person = rep(seq_len(n), each = length(times)),
                     school = rep(school, each = length(times)),
                     time = rep(times, n), class = rep(class, each = length(times)))
  long$y <- rep(level, each = length(times)) + rep(slope, each = length(times)) * long$time +
    stats::rnorm(nrow(long), 0, residual_sd)
  long
}

# Equality within an absolute tolerance (the kit's tolerances are absolute;
# `expect_equal()` of the third edition compares relative differences).
expect_close <- function(actual, expected, tolerance) {
  expect_identical(length(actual), length(expected))
  expect_lt(max(abs(actual - expected)), tolerance)
}

# The exact log likelihood of one cluster: every assignment of its persons to
# classes, each a multivariate normal with the block covariance
# blockdiag(Z G_k Z' + sigma2_k I) + tau2 11'.
gcr_dense_cluster <- function(y, design, random, person, beta, covariances, sigma2,
                              shares, tau2) {
  persons <- unique(person)
  n_classes <- length(shares)
  assignments <- as.matrix(expand.grid(rep(list(seq_len(n_classes)), length(persons))))
  terms <- apply(assignments, 1L, function(classes) {
    mean <- numeric(length(y))
    covariance <- matrix(tau2, length(y), length(y))
    for (index in seq_along(persons)) { # one block per person of the cluster
      rows <- which(person == persons[index])
      k <- classes[index]
      mean[rows] <- design[rows, , drop = FALSE] %*% beta[, k]
      covariance[rows, rows] <- covariance[rows, rows] +
        random[rows, , drop = FALSE] %*% covariances[[k]] %*% t(random[rows, , drop = FALSE]) +
        diag(sigma2[k], length(rows))
    }
    root <- chol(covariance)
    scaled <- backsolve(root, y - mean, transpose = TRUE)
    sum(log(shares[classes])) -
      0.5 * (length(y) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
  })
  top <- max(terms)
  top + log(sum(exp(terms - top)))
}

gcr_small <- function() {
  gcr_simulate(1601, n_clusters = 12, n_persons = 6, intercepts = c(0, 4),
               slopes = c(1, -0.5), shares = c(0.55, 0.45), random_sd = 0.6,
               slope_sd = 0.3, residual_sd = 0.7, cluster_sd = 0.9, first_cluster = 3)
}

test_that("a cluster's marginal likelihood equals the dense multivariate normal", {
  data <- gcr_small()
  check <- function(n_classes) {
    single <- mixture_regression(y ~ time, data, n_classes = n_classes, id = "person",
                                 class_level = "group", random = ~ 1 + time, seed = 11,
                                 n_starts = 4, vcov_type = "none")
    spec <- single$spec
    stats <- .growth_statistics(spec)
    # Parameters moved off the estimates by hand.
    params <- single$params
    params$beta <- params$beta + 0.2
    params$sigma2 <- params$sigma2 * 1.3
    tau <- 0.8
    cluster_index <- data$school[match(spec$group_levels, data$person)]
    ours <- .gcr_evaluate(spec, stats, params, tau, cluster_index, .gcr_rule(31))
    shares <- .growth_structure_terms(
      spec, params, matrix(0, spec$n_groups, n_classes))$posterior[1L, ]
    rows <- which(data$school == 1L)
    dense <- gcr_dense_cluster(
      data$y[rows], cbind(1, data$time[rows]), cbind(1, data$time[rows]),
      data$person[rows], matrix(params$beta, 2L, n_classes),
      .growth_covariances(spec, params), params$sigma2, shares, tau^2)
    expect_close(ours$cluster_log_likelihood[1L], dense, 1e-8)
    expect_equal(rowSums(ours$posterior), rep(1, spec$n_groups), tolerance = 1e-10)
    # tau = 0 is the single-level growth mixture.
    flat <- .gcr_evaluate(spec, stats, params, 0, cluster_index, .gcr_rule(15))
    expect_close(flat$log_likelihood,
                 .growth_expectation(spec, stats, params)$log_likelihood, 1e-10)
    # Invariant: the names of the clusters carry nothing.
    relabelled <- .gcr_evaluate(spec, stats, params, tau, 13L - cluster_index,
                                .gcr_rule(31))
    expect_close(relabelled$log_likelihood, ours$log_likelihood, 1e-10)
    # Invariant: twice the nodes give the same likelihood.
    finer <- .gcr_evaluate(spec, stats, params, tau, cluster_index, .gcr_rule(61))
    expect_close(finer$log_likelihood, ours$log_likelihood, 1e-8)
  }
  check(1L)
  check(2L)
})

test_that("one class equals lme4's three-level linear mixed model (ML)", {
  skip_if_not_installed("lme4")
  data <- gcr_simulate(1602, n_clusters = 30, n_persons = 6, intercepts = 2,
                       slopes = 0.5, shares = 1, random_sd = sqrt(0.5),
                       slope_sd = sqrt(0.1), residual_sd = sqrt(0.4),
                       cluster_sd = sqrt(0.6))
  fit <- mixture_regression(y ~ time, data, n_classes = 1, id = "person",
                            class_level = "group", random = ~ 1 + time,
                            cluster = "school", cluster_random = "intercept", seed = 3)
  reference <- lme4::lmer(y ~ time + (1 + time | person) + (1 | school), data,
                          REML = FALSE)
  expect_s3_class(fit, "latents_growth_cluster_random")
  expect_true(as.data.frame(fit, what = "fit")$converged)
  expect_close(as.numeric(logLik(fit)), as.numeric(logLik(reference)), 1e-4)
  estimates <- as.data.frame(fit)
  # The arguments are not named as the columns are: inside `subset()` a column
  # hides an argument of the same name.
  pick <- function(kind, name) {
    subset(estimates, parameter == kind & term == name)
  }
  expect_close(c(pick("coefficient", "(Intercept)")$estimate,
                 pick("coefficient", "time")$estimate),
               unname(lme4::fixef(reference)), 1e-3)
  components <- as.data.frame(lme4::VarCorr(reference))
  expect_close(pick("cluster_variance", "(Intercept)")$estimate,
               subset(components, grp == "school")$vcov, 5e-3)
  expect_close(pick("residual_variance", "residual")$estimate,
               subset(components, grp == "Residual")$vcov, 5e-3)
  expect_close(pick("random_variance", "(Intercept)")$estimate,
               subset(components, grp == "person" & var1 == "(Intercept)" &
                        is.na(var2))$vcov, 5e-3)
  expect_close(pick("random_variance", "time")$estimate,
               subset(components, grp == "person" & var1 == "time" & is.na(var2))$vcov, 5e-3)
  # Standard errors of the fixed effects against lme4's.
  expect_equal(c(pick("coefficient", "(Intercept)")$se, pick("coefficient", "time")$se),
               unname(sqrt(diag(as.matrix(stats::vcov(reference))))),
               tolerance = 0.02)
  expect_equal(nrow(as.data.frame(fit, what = "clusters")), 30L)
  expect_close(as.data.frame(fit, what = "clusters")$effect,
               unname(lme4::ranef(reference)$school[["(Intercept)"]]), 5e-3)
})

test_that("two classes and the cluster variance are recovered", {
  data <- gcr_simulate(1603, n_clusters = 40, n_persons = 8, intercepts = c(0, 4),
                       slopes = c(1, -0.5), shares = c(0.55, 0.45),
                       random_sd = sqrt(0.4), residual_sd = sqrt(0.5),
                       cluster_sd = sqrt(0.8))
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "person",
                            class_level = "group", random = "intercept",
                            cluster = "school", cluster_random = "intercept",
                            seed = 5, n_starts = 4)
  summary_row <- as.data.frame(fit, what = "fit")
  expect_true(summary_row$converged)
  expect_gt(summary_row$log_likelihood, summary_row$single_level_log_likelihood)
  expect_lt(summary_row$quadrature_error, 1e-6)
  estimates <- as.data.frame(fit)
  intercepts <- subset(estimates, parameter == "coefficient" & term == "(Intercept)")
  slopes <- subset(estimates, parameter == "coefficient" & term == "time")
  low <- which.min(intercepts$estimate)
  expect_close(intercepts$estimate[c(low, 3L - low)], c(0, 4), 0.3)
  expect_close(slopes$estimate[c(low, 3L - low)], c(1, -0.5), 0.3)
  expect_close(subset(estimates, parameter == "cluster_variance")$estimate, 0.8, 0.4)
  expect_close(subset(estimates, parameter == "class_share")$estimate[low], 0.55, 0.08)
  expect_true(all(is.finite(estimates$se)))
  persons <- as.data.frame(fit, what = "persons")
  expect_equal(nrow(persons), 320L)
  truth <- data$class[match(persons$person, data$person)]
  agreement <- mean(persons$class == truth)
  expect_gt(max(agreement, 1 - agreement), 0.9)
  expect_equal(fit$n_parameters, 10L)
})

test_that("the default is unchanged and bad calls are refused by class", {
  data <- gcr_small()
  fit_single <- function(...) {
    mixture_regression(y ~ time, data, n_classes = 2, id = "person",
                       class_level = "group", random = "intercept", seed = 2,
                       n_starts = 3, vcov_type = "none", ...)
  }
  plain <- fit_single()
  named <- fit_single(cluster_random = "none")
  expect_identical(named$params, plain$params)
  expect_identical(named$log_likelihood, plain$log_likelihood)
  two_level <- function(...) {
    arguments <- utils::modifyList(
      list(formula = y ~ time, data = data, n_classes = 2, id = "person",
           class_level = "group", random = "intercept", cluster = "school",
           cluster_random = "intercept"), list(...))
    do.call(mixture_regression, arguments)
  }
  expect_error(two_level(cluster_random = "slope"), class = "latents_bad_argument")
  expect_error(two_level(cluster = NULL), class = "latents_bad_argument")
  expect_error(two_level(cluster = "person"), class = "latents_bad_argument")
  # Classes of clusters are a model of their own (test-growth-cluster-classes.R);
  # their covariates without them are refused.
  expect_error(two_level(group_membership = ~ time), class = "latents_bad_argument")
  expect_error(two_level(family = "poisson"), class = "latents_bad_argument")
  expect_error(two_level(integration_points = 10), class = "latents_bad_argument")
  expect_error(two_level(weights = "time"), class = "latents_bad_argument")
  crossed <- data
  crossed$school[1L] <- 5L
  expect_error(two_level(data = crossed), class = "latents_bad_data")
})

test_that("the default integration is fine enough for separated classes (Mplus kit D3)", {
  # equivalence/two-level-fmm-growth: with 15 points the D3 fit was 0.016 above
  # Mplus 9.1.1's -1925.510 and reported itself unconverged; 31 points agree.
  expect_identical(.gcr_rule(NULL)$nodes, .gcr_rule(31)$nodes)
  expect_gt(length(.gcr_rule(NULL)$nodes), length(.gcr_rule(15)$nodes))
})

test_that("the search rejects coordinates where the likelihood cannot be computed", {
  stats <- list(pattern_zz = array(c(4, 6, 6, 14), c(2L, 2L, 1L)))
  params <- list(beta = c(1, 2), sigma2 = 0.4, random_scale = 1,
                 random_covariance = list(matrix(c(0.5, 0, 0, 0.1), 2L)))
  expect_true(.gcr_computable(stats, params, 0.7, spread = 2))
  expect_false(.gcr_computable(stats, params, Inf, spread = 2))
  expect_false(.gcr_computable(stats, utils::modifyList(params, list(sigma2 = 0)), 0.7,
                               spread = 2))
  # The coordinates one fit of the data below was stopped at before the search
  # rejected them: a residual variance of 2.6e-17 beside a slope variance of 4172.
  wild <- utils::modifyList(params, list(
    sigma2 = 2.6e-17, random_covariance = list(matrix(c(2e-118, -9e-58, -9e-58, 4172), 2L))))
  expect_false(.gcr_computable(stats, wild, 2.8e-7, spread = 2))
  # The other extreme, where one fit of a simulated dataset ended: a cluster
  # standard deviation of 1.2e23 beside a residual variance of 1.4e34. The
  # integration returned 1.5e19 there, which the search took for a gain.
  expect_false(.gcr_computable(stats, utils::modifyList(params, list(sigma2 = 1.4e34)),
                               1.2e23, spread = 2))
  # The bound is on the scale of the outcome: 1e6 times its variance.
  expect_true(.gcr_computable(stats, params, sqrt(0.9e6 * 2), spread = 2))
  expect_false(.gcr_computable(stats, params, sqrt(1.1e6 * 2), spread = 2))
  expect_false(.gcr_computable(stats, utils::modifyList(params, list(sigma2 = 1.1e6 * 2)),
                               0.7, spread = 2))
})

test_that("a random intercept and slope with a cluster intercept is fitted where the search overshoots", {
  skip_on_cran()
  # Before the search rejected uncomputable coordinates this fit stopped with
  # an error ("`tau` must be a single non-negative number").
  data <- gcr_simulate(221, n_clusters = 50, n_persons = 10, intercepts = c(1, 5),
                       slopes = c(0.8, -0.4), shares = c(0.4, 0.6), random_sd = sqrt(0.5),
                       slope_sd = sqrt(0.1), residual_sd = sqrt(0.4), cluster_sd = sqrt(0.6))
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                            random = ~ 1 + time, cluster = "school", cluster_random = "intercept",
                            variance = "equal", random_covariance = "equal", n_starts = 6, seed = 1)
  found <- as.data.frame(fit, what = "fit")
  expect_true(found$converged)
  expect_gt(found$log_likelihood, found$single_level_log_likelihood)
  # The generating cluster variance is 0.6; with 50 clusters its standard
  # error is about 0.6 * sqrt(2 / 50) = 0.12.
  expect_lt(abs(found$cluster_variance - 0.6), 0.36)
})

test_that("a search that steps to enormous variances returns to the maximum", {
  skip_on_cran()
  # Replicate 31 of the simulation study (equivalence/parity-sim/growth-cluster-random):
  # one step of the search landed at a cluster standard deviation of 1.2e23,
  # where the integration returned a positive "log likelihood" of 1.5e19. The
  # fit ended there, with a residual variance of 9e13 and no standard errors.
  data <- gcr_simulate(1031, n_clusters = 60, n_persons = 8, intercepts = c(0, 4),
                       slopes = c(1, -0.5), shares = c(0.55, 0.45), random_sd = sqrt(0.4),
                       residual_sd = sqrt(0.5), cluster_sd = sqrt(0.8))
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                            random = "intercept", cluster = "school",
                            cluster_random = "intercept", n_starts = 4, seed = 1)
  found <- as.data.frame(fit, what = "fit")
  expect_true(found$converged)
  expect_lt(found$log_likelihood, 0)
  expect_gt(found$log_likelihood, found$single_level_log_likelihood)
  # The generating cluster variance is 0.8; with 60 clusters its standard
  # error is about 0.8 * sqrt(2 / 60) = 0.15.
  expect_lt(abs(found$cluster_variance - 0.8), 0.45)
  expect_true(all(is.finite(as.data.frame(fit)$se)))
})
