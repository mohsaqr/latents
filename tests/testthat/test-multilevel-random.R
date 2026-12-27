# Mixtures with normal random effects of the clusters (R/multilevel-random.R):
# multilpa()/multilca() with random_membership, mixture_regression() with rows
# classified within the units of id and random or random_membership.

skip_on_cran()

# Two classes of units in clusters; the class logit and the outcome's
# intercept each have a normal cluster effect.
random_data <- function(n_clusters = 40L, size = 8L, seed = 11L, logit_sd = 1.2,
                        intercept_sd = 0.8) {
  set.seed(seed)
  cluster <- rep(seq_len(n_clusters), each = size)
  n <- length(cluster)
  w <- stats::rnorm(n_clusters)[cluster]
  x <- stats::rnorm(n)
  class <- 1L + (stats::runif(n) < stats::plogis(-0.2 + logit_sd * stats::rnorm(n_clusters)[cluster]))
  data.frame(
    school = cluster, x = x, w = w,
    u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
    u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
    u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
    z = stats::rnorm(n, c(0, 2)[class]),
    y = c(0, 3)[class] + c(1, -0.5)[class] * x +
      intercept_sd * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n))
}

# A tiny specification of every block, with arbitrary parameters.
tiny_spec <- function(case, points = 25L) {
  set.seed(3)
  cluster <- rep(1:6, c(3, 4, 2, 5, 3, 4))
  n <- length(cluster)
  codes <- cbind(a = sample(1:2, n, TRUE), b = sample(1:3, n, TRUE))
  codes[2L, 1L] <- NA
  normal <- cbind(z = stats::rnorm(n))
  normal[5L, 1L] <- NA
  x <- cbind(`(Intercept)` = 1, x1 = stats::rnorm(n))
  shared <- cbind(x2 = stats::rnorm(n))
  y <- stats::rnorm(n)
  covariate <- cbind(age = stats::rnorm(n))
  cluster_covariate <- cbind(w = stats::rnorm(6)[cluster])
  blocks <- function(k) {
    list(.mlr_block_categorical(codes, list(a = c("1", "2"), b = c("1", "2", "3")), k),
         .mlr_block_gaussian(normal, k, "varying", 1e-6),
         .mlr_block_regression(y, x, shared, rep(0, n), k, "varying", 1e-6))
  }
  switch(case,
    logit = .mlr_spec(blocks(3L)[1:2], cluster, 3L, 1L, covariate, cluster_covariate,
                      random_membership = TRUE, integration_points = points, reference = 3L),
    intercept = .mlr_spec(blocks(3L)[3L], cluster, 3L, 1L, random_intercept = TRUE,
                          integration_points = points),
    groups = .mlr_spec(blocks(2L)[c(1L, 3L)], cluster, 2L, 2L, covariate,
                       random_intercept = TRUE, integration_points = points),
    one_class = .mlr_spec(blocks(1L)[3L], cluster, 1L, 1L, random_intercept = TRUE,
                          integration_points = points))
}

# The log likelihood by stats::integrate() over the one random effect,
# cluster by cluster and group class by group class.
brute_log_likelihood <- function(spec, theta) {
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  integrand <- function(j, g) {
    Vectorize(function(u) {
      effects <- .mlr_effects(spec, matrix(u, spec$n_clusters, 1L))
      at <- .mlr_units(spec, parts, context, g, effects)
      exp(sum(at$marginal[spec$cluster == j]) + stats::dnorm(u, log = TRUE))
    })
  }
  sum(vapply(seq_len(spec$n_clusters), function(j) {
    log(sum(exp(parts$log_group) * vapply(seq_len(spec$n_group_classes), function(g) {
      stats::integrate(integrand(j, g), -Inf, Inf, rel.tol = 1e-12, abs.tol = 0)$value
    }, numeric(1))))
  }, numeric(1)))
}

test_that("the adaptive rule reproduces brute-force integration", {
  lapply(c("logit", "intercept", "groups", "one_class"), function(case) {
    spec <- tiny_spec(case)
    set.seed(8)
    theta <- stats::rnorm(length(spec$names), sd = 0.6)
    evaluation <- .mlr_evaluate(spec, theta, .mlr_locate(spec, theta))
    expect_equal(evaluation$log_likelihood, brute_log_likelihood(spec, theta),
                 tolerance = 1e-9, label = case)
  })
})

test_that("the scores are the derivatives of the clusters' log likelihoods", {
  lapply(c("logit", "intercept", "groups"), function(case) {
    spec <- tiny_spec(case, points = 31L)
    set.seed(9)
    theta <- stats::rnorm(length(spec$names), sd = 0.5)
    adaptive <- .mlr_adaptive(spec)
    scores <- adaptive(theta, scores = TRUE)$scores
    numeric <- vapply(seq_along(theta), function(p) {
      step <- replace(numeric(length(theta)), p, 1e-5)
      (adaptive(theta + step)$cluster_log_likelihood -
         adaptive(theta - step)$cluster_log_likelihood) / 2e-5
    }, numeric(spec$n_clusters))
    expect_equal(unname(scores), numeric, tolerance = 1e-6, label = case)
    # Posterior weights are distributions.
    evaluation <- adaptive(theta, scores = TRUE)
    expect_equal(rowSums(evaluation$class_posterior), rep(1, spec$n_units))
    expect_equal(rowSums(evaluation$group_posterior), rep(1, spec$n_clusters))
  })
})

test_that("a one-class random intercept has the closed-form normal likelihood", {
  data <- random_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 1, id = "school",
                            random = "intercept", n_starts = 1, seed = 1)
  theta <- coef(fit)
  tau <- theta[["random.intercept"]]
  sigma <- exp(theta[["log_sd.class_1"]])
  residual <- data$y - theta[["coefficient.(Intercept).class_1"]] -
    theta[["coefficient.x.class_1"]] * data$x
  # log N(r; 0, sigma^2 I + tau^2 11') per cluster, by the matrix determinant
  # and Sherman-Morrison formulas.
  closed <- sum(vapply(split(residual, data$school), function(r) {
    n <- length(r)
    -0.5 * (n * log(2 * pi) + (n - 1) * log(sigma^2) + log(sigma^2 + n * tau^2) +
              sum(r^2) / sigma^2 - tau^2 * sum(r)^2 / (sigma^2 * (sigma^2 + n * tau^2)))
  }, numeric(1)))
  expect_equal(as.numeric(logLik(fit)), closed, tolerance = 1e-9)
  expect_true(fit$converged)
  expect_lt(abs(get_results(fit, "fit")$quadrature_change), 1e-8)
})

test_that("a zero variance is the model without random effects", {
  data <- random_data()
  items <- c("u1", "u2", "u3")
  at_zero <- function(fit) {
    theta <- fit$baseline$theta
    .mlr_evaluate(fit$spec, theta, .mlr_locate(fit$spec, theta))$log_likelihood
  }
  profile <- multilpa(data, c(items, "z"), "school", n_profiles = 2, categorical = items,
                      profile_covariates = "x", random_membership = TRUE,
                      n_starts = 2, seed = 1)
  plain <- multilpa(data, c(items, "z"), "school", n_profiles = 2, categorical = items,
                    profile_covariates = "x", n_group_classes = 1, n_starts = 2, seed = 1)
  expect_equal(at_zero(profile), plain$log_likelihood, tolerance = 1e-10)
  expect_equal(profile$baseline$log_likelihood, plain$log_likelihood)
  expect_gte(as.numeric(logLik(profile)), plain$log_likelihood)

  grouped <- multilca(data, items, "school", n_profiles = 2, n_group_classes = 2,
                      random_membership = TRUE, n_starts = 2, seed = 1)
  nonparametric <- multilca(data, items, "school", n_profiles = 2, n_group_classes = 2,
                            n_starts = 2, seed = 1)
  expect_equal(at_zero(grouped), nonparametric$log_likelihood, tolerance = 1e-10)

  regression <- mixture_regression(y ~ x + w, data, n_classes = 2, id = "school",
                                   common = ~ w, membership = ~ x, n_group_classes = 2,
                                   random = "intercept", n_starts = 2, seed = 1)
  existing <- mixture_regression(y ~ x + w, data, n_classes = 2, id = "school",
                                 common = ~ w, membership = ~ x, n_group_classes = 2,
                                 n_starts = 2, seed = 1)
  expect_equal(at_zero(regression), existing$log_likelihood, tolerance = 1e-10)
  expect_gte(as.numeric(logLik(regression)), existing$log_likelihood)
})

test_that("the fit does not depend on cluster labels or the order of the rows", {
  data <- random_data()
  items <- c("u1", "u2", "u3")
  fit <- function(data) {
    multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
             n_starts = 2, seed = 1)
  }
  reference <- fit(data)
  relabelled <- transform(data, school = sprintf("s%03d", 500L - school))
  set.seed(4)
  shuffled <- data[sample(nrow(data)), ]
  within <- data[order(data$school, -seq_len(nrow(data))), ]
  variance <- function(fit) get_results(fit, "random_effects")$variance
  lapply(list(relabelled, shuffled, within), function(other) {
    refit <- fit(other)
    expect_equal(as.numeric(logLik(refit)), as.numeric(logLik(reference)), tolerance = 1e-7)
    expect_equal(variance(refit), variance(reference), tolerance = 1e-4)
  })
  # The clusters' effects follow their clusters.
  effects <- get_results(reference, "clusters")
  moved <- get_results(fit(relabelled), "clusters")
  expect_equal(moved$membership_effect[match(sprintf("s%03d", 500L - effects$school),
                                             moved$school)],
               effects$membership_effect, tolerance = 1e-4)
})

test_that("the tables of a random membership fit are tidy and consistent", {
  data <- random_data()
  items <- c("u1", "u2", "u3")
  fit <- multilpa(data, c(items, "z"), "school", n_profiles = 2, categorical = items,
                  random_membership = TRUE, group_covariates = "w", n_starts = 2, seed = 1)
  expect_s3_class(fit, "latents_multilevel_random")
  tables <- get_results(fit, "all")
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  expect_setequal(names(tables), c(
    "coefficients", "random_effects", "membership", "classes", "responses", "profiles",
    "clusters", "assignments", "posteriors", "entropy", "information_criteria", "fit",
    "starts", "data"))
  expect_identical(as.data.frame(fit), tables$coefficients)
  expect_identical(tables$coefficients$parameter, names(coef(fit)))
  expect_equal(tables$coefficients$estimate, unname(coef(fit)))
  expect_equal(sum(tables$classes$probability), 1, tolerance = 1e-8)
  expect_equal(sum(tables$classes$expected_size), nrow(data), tolerance = 1e-6)
  expect_equal(nrow(tables$clusters), length(unique(data$school)))
  expect_equal(nrow(tables$assignments), nrow(data))
  expect_true(all(c("school", "profile", "posterior_profile_1") %in%
                    names(tables$assignments)))
  # The variance is the squared standard deviation; its error by the delta method.
  random <- tables$random_effects
  expect_equal(random$variance, random$standard_deviation^2)
  expect_equal(random$standard_error,
               2 * abs(random$standard_deviation) * random$standard_deviation_error,
               tolerance = 1e-5)
  # Category probabilities sum to one within a profile and indicator.
  sums <- stats::aggregate(probability ~ profile + indicator, tables$responses, sum)
  expect_equal(sums$probability, rep(1, nrow(sums)))
  # The clusters are the independent units, as the groups of multilpa().
  expect_identical(nobs(fit), length(unique(data$school)))
  expect_identical(attr(logLik(fit), "df"), length(coef(fit)))
  expect_output(print(fit), "normal random effect of the clusters on the class logits")
  expect_output(print(summary(fit)), "Log likelihood without random effects")
  expect_s3_class(as.data.frame(summary(fit), what = "random_effects"), "data.frame")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fit), "ggplot")
})

test_that("the covariances are the inverse information and its sandwich", {
  data <- random_data()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                            random = "intercept", n_starts = 2, seed = 1)
  observed <- vcov(fit)
  expect_identical(dimnames(observed), list(names(coef(fit)), names(coef(fit))))
  # The information against second differences of the adaptive log likelihood.
  adaptive <- .mlr_adaptive(fit$spec, fit$nodes$mode)
  theta <- unname(coef(fit))
  value <- function(v) adaptive(v)$log_likelihood
  step <- 1e-3
  curvature <- vapply(seq_along(theta), function(p) {
    move <- replace(numeric(length(theta)), p, step)
    -(value(theta + move) - 2 * value(theta) + value(theta - move)) / step^2
  }, numeric(1))
  expect_equal(unname(diag(fit$information)), curvature, tolerance = 1e-3)
  expect_equal(observed, solve(fit$information), tolerance = 1e-8)
  robust <- vcov(fit, type = "robust")
  n_clusters <- nrow(fit$scores)
  meat <- crossprod(fit$scores) * n_clusters / (n_clusters - 1)
  expect_equal(robust, observed %*% meat %*% observed, tolerance = 1e-8)
  expect_equal(vcov(fit, type = "opg"), solve(crossprod(fit$scores)), tolerance = 1e-8,
               ignore_attr = TRUE)
  # The scores sum to zero at the maximum.
  expect_lt(max(abs(colSums(fit$scores))), 1e-2)
  errors <- get_results(fit, "coefficients", vcov_type = "robust")$standard_error
  expect_equal(errors, unname(sqrt(diag(robust))))
})

test_that("a random effect without spread is reported as a boundary fit", {
  data <- random_data(logit_sd = 0, seed = 23L)
  items <- c("u1", "u2", "u3")
  expect_warning(
    fit <- multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                    n_starts = 1, seed = 1),
    class = "latents_random_boundary")
  expect_true(fit$boundary)
  random <- get_results(fit, "random_effects")
  expect_lt(random$variance, 1e-5)
  expect_true(is.na(random$standard_error))
  expect_true(is.na(random$standard_deviation_error))
  # The other parameters keep their standard errors.
  coefficients <- get_results(fit, "coefficients")
  expect_false(anyNA(subset(coefficients, block != "random")$standard_error))
  expect_equal(as.numeric(logLik(fit)), fit$baseline$log_likelihood, tolerance = 1e-6)
})

test_that("unsupported combinations are refused by class before fitting", {
  data <- random_data(n_clusters = 12L)
  items <- c("u1", "u2", "u3")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        weights = "x"), class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = NA),
               class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 1, random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 2, integration_points = 15),
               class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        integration_points = 2), class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        n_group_classes = 2, group_covariates = "w"),
               class = "latents_bad_argument")
  expect_error(multilca(data, items, "school", n_profiles = 2, random_membership = TRUE,
                        group_covariates = "x"), class = "latents_bad_data")
  expect_error(lca(data, items, n_classes = 2, random_membership = TRUE))
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, random = "intercept"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                  random = ~ x), class = "latents_bad_argument")
  expect_error(mixture_regression(u1 ~ x, data, n_classes = 2, id = "school",
                                  family = "binomial", random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                  class_level = "group", random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 1, id = "school",
                                  random_membership = TRUE), class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                  random = "intercept", weights = "w"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                  random = "intercept", group_membership = ~ w),
               class = "latents_bad_argument")
  expect_error(get_results(structure(list(n_group_classes = 1L, kind = "profiles"),
                                     class = "latents_multilevel_random"), "nothing"),
               class = "latents_bad_argument")
})

test_that("the caller's random-number state is restored", {
  data <- random_data(n_clusters = 20L)
  set.seed(99)
  before <- .Random.seed
  fit <- mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                            random = "intercept", n_starts = 1, seed = 5)
  expect_identical(.Random.seed, before)
  again <- mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                              random = "intercept", n_starts = 1, seed = 5)
  expect_identical(coef(fit), coef(again))
})

test_that("a fit the default quadrature does not settle goes on with more points", {
  skip_on_cran()
  # A regression mixture with a random intercept whose clusters' integrands
  # have more than one mode; 15 points move its log likelihood by 0.1.
  set.seed(3017)
  cluster <- rep(1:100, each = 10)
  invisible(stats::rnorm(100))
  class <- 1L + (stats::runif(1000) < stats::plogis(0.2))
  x <- stats::rnorm(1000)
  data <- data.frame(clus = cluster, x = x,
                     y = c(0, 3)[class] + c(1, -0.5)[class] * x +
                       0.8 * stats::rnorm(100)[cluster] + stats::rnorm(1000))
  fit <- function(...) suppressMessages(mixture_regression(
    y ~ x, data, n_classes = 2, id = "clus", random = "intercept", n_starts = 2,
    seed = 1, ...))
  expect_warning(expect_warning(coarse <- fit(integration_points = 15),
                                class = "latents_quadrature_inaccurate"),
                 "Raise `integration_points`", class = "latents_no_converge")
  expect_false(coarse$converged)
  expect_no_warning(settled <- fit())
  expect_true(settled$converged)
  expect_gt(get_results(settled, "fit")$integration_points, 15)
  finest <- fit(integration_points = 61)
  expect_equal(as.numeric(logLik(settled)), as.numeric(logLik(finest)), tolerance = 1e-5)
  expect_equal(coef(settled), coef(finest), tolerance = 1e-2)
})
