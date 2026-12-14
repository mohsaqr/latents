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
    sum(log(shares[classes])) + mvtnorm::dmvnorm(y, mean, covariance, log = TRUE)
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
  skip_if_not_installed("mvtnorm")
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
    expect_equal(ours$cluster_log_likelihood[1L], dense, tolerance = 1e-8, scale = 1)
    expect_equal(rowSums(ours$posterior), rep(1, spec$n_groups), tolerance = 1e-10)
    # tau = 0 is the single-level growth mixture.
    flat <- .gcr_evaluate(spec, stats, params, 0, cluster_index, .gcr_rule(15))
    expect_equal(flat$log_likelihood,
                 .growth_expectation(spec, stats, params)$log_likelihood,
                 tolerance = 1e-10, scale = 1)
    # Invariant: the names of the clusters carry nothing.
    relabelled <- .gcr_evaluate(spec, stats, params, tau, 13L - cluster_index,
                                .gcr_rule(31))
    expect_equal(relabelled$log_likelihood, ours$log_likelihood, tolerance = 1e-10,
                 scale = 1)
    # Invariant: twice the nodes give the same likelihood.
    finer <- .gcr_evaluate(spec, stats, params, tau, cluster_index, .gcr_rule(61))
    expect_equal(finer$log_likelihood, ours$log_likelihood, tolerance = 1e-8, scale = 1)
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
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(reference)),
               tolerance = 1e-4, scale = 1)
  estimates <- as.data.frame(fit)
  pick <- function(parameter, term) {
    subset(estimates, estimates$parameter == parameter & estimates$term == term)
  }
  expect_equal(c(pick("coefficient", "(Intercept)")$estimate,
                 pick("coefficient", "time")$estimate),
               unname(lme4::fixef(reference)), tolerance = 1e-3, scale = 1)
  components <- as.data.frame(lme4::VarCorr(reference))
  expect_equal(pick("cluster_variance", "(Intercept)")$estimate,
               subset(components, grp == "school")$vcov, tolerance = 5e-3, scale = 1)
  expect_equal(pick("residual_variance", "residual")$estimate,
               subset(components, grp == "Residual")$vcov, tolerance = 5e-3, scale = 1)
  expect_equal(pick("random_variance", "(Intercept)")$estimate,
               subset(components, grp == "person" & var1 == "(Intercept)" &
                        is.na(var2))$vcov, tolerance = 5e-3, scale = 1)
  expect_equal(pick("random_variance", "time")$estimate,
               subset(components, grp == "person" & var1 == "time" & is.na(var2))$vcov,
               tolerance = 5e-3, scale = 1)
  # Standard errors of the fixed effects against lme4's.
  expect_equal(c(pick("coefficient", "(Intercept)")$se, pick("coefficient", "time")$se),
               unname(sqrt(diag(as.matrix(stats::vcov(reference))))),
               tolerance = 0.02)
  expect_equal(nrow(as.data.frame(fit, what = "clusters")), 30L)
  expect_equal(as.data.frame(fit, what = "clusters")$effect,
               unname(lme4::ranef(reference)$school[["(Intercept)"]]),
               tolerance = 5e-3, scale = 1)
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
  expect_equal(intercepts$estimate[c(low, 3L - low)], c(0, 4), tolerance = 0.3, scale = 1)
  expect_equal(slopes$estimate[c(low, 3L - low)], c(1, -0.5), tolerance = 0.3, scale = 1)
  expect_equal(subset(estimates, parameter == "cluster_variance")$estimate, 0.8,
               tolerance = 0.4, scale = 1)
  expect_equal(subset(estimates, parameter == "class_share")$estimate[low], 0.55,
               tolerance = 0.08, scale = 1)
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
  expect_error(two_level(n_group_classes = 2), class = "latents_bad_argument")
  expect_error(two_level(family = "poisson"), class = "latents_bad_argument")
  expect_error(two_level(integration_points = 10), class = "latents_bad_argument")
  expect_error(two_level(weights = "time"), class = "latents_bad_argument")
  crossed <- data
  crossed$school[1L] <- 5L
  expect_error(two_level(data = crossed), class = "latents_bad_data")
})
