# Two-level growth mixtures with a cluster effect on the class logits and with
# classes of clusters (mixture_regression(cluster_random = "intercept",
# random_membership = TRUE, n_group_classes = ); R/growth-cluster-classes.R).

# Occasions within persons within clusters, drawn from the model: a cluster
# has an intercept effect u, a standard normal effect v on the logit of class
# 2 (times `loading`) and a cluster class that shifts the intercept.
gcc_simulate <- function(seed, sizes, intercepts = c(0, 4), slopes = c(1, -0.5), logit = 0,
                         loading = 0, shifts = 0, group_share = 1, random_sd = 0.6,
                         residual_sd = 0.7, cluster_sd = 0.8, times = 0:3) {
  set.seed(seed)
  n_clusters <- length(sizes)
  school <- rep(seq_len(n_clusters), sizes)
  n <- length(school)
  group <- sample(seq_along(shifts), n_clusters, replace = TRUE, prob = group_share)
  effect <- stats::rnorm(n_clusters, 0, cluster_sd) + shifts[group]
  logit_effect <- stats::rnorm(n_clusters)
  class <- 1L + (stats::runif(n) < stats::plogis(logit + loading * logit_effect[school]))
  level <- intercepts[class] + stats::rnorm(n, 0, random_sd) + effect[school]
  long <- data.frame(person = rep(seq_len(n), each = length(times)),
                     school = rep(school, each = length(times)), time = rep(times, n))
  long$y <- rep(level, each = length(times)) + rep(slopes[class], each = length(times)) * long$time +
    stats::rnorm(nrow(long), 0, residual_sd)
  long
}

gcc_fit <- function(data, ...) {
  mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                     random = "intercept", cluster = "school", cluster_random = "intercept",
                     variance = "equal", random_covariance = "equal", seed = 1, n_starts = 4,
                     ...)
}

gcc_estimate <- function(fit, parameter, class = NULL, term = NULL, column = "estimate") {
  table <- as.data.frame(fit)
  at <- table$parameter == parameter &
    (if (is.null(class)) TRUE else table$class == as.character(class)) &
    (if (is.null(term)) TRUE else table$term == term)
  stopifnot("one row of the table of estimates" = sum(at) == 1L)
  table[[column]][at]
}

# The exact likelihood of one cluster given the effect v on the class logits
# and the cluster class: every assignment of its persons to classes, each a
# multivariate normal with covariance blockdiag(omega 11' + sigma2 I) + tau2 11'.
# The effect v is then integrated by stats::integrate() and the cluster
# classes are summed.
gcc_dense_cluster <- function(rows, fit) {
  value <- function(...) gcc_estimate(fit, ...)
  persons <- unique(rows$person)
  assignments <- as.matrix(expand.grid(rep(list(1:2), length(persons))))
  row_person <- match(rows$person, persons)
  covariance <- outer(row_person, row_person, `==`) * value("random_variance", 1, "(Intercept)") +
    diag(value("residual_variance", 1), nrow(rows)) + value("cluster_variance")
  root <- chol(covariance)
  beta <- vapply(1:2, function(k) c(value("coefficient", k, "(Intercept)"),
                                    value("coefficient", k, "time")), numeric(2))
  table <- as.data.frame(fit)
  shifts <- c(0, table$estimate[table$parameter == "cluster_class_shift"])
  shares <- if (length(shifts) > 1L) table$estimate[table$parameter == "cluster_class_share"] else 1
  loading <- if (any(table$parameter == "membership_loading")) value("membership_loading", 2) else 0
  logit <- value("membership", 2, "(Intercept)")
  log_density <- function(shift) {
    apply(assignments, 1L, function(classes) {
      row_class <- classes[row_person]
      mean <- beta[1L, row_class] + beta[2L, row_class] * rows$time + shift
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    })
  }
  n_second <- rowSums(assignments == 2L)
  given <- function(density) function(effects) {
    vapply(effects, function(effect) {
      probability <- stats::plogis(logit + loading * effect)
      sum(exp(density) * probability^n_second * (1 - probability)^(length(persons) - n_second)) *
        stats::dnorm(effect)
    }, numeric(1))
  }
  by_class <- vapply(shifts, function(shift) {
    density <- log_density(shift)
    top <- max(density)
    integral <- if (loading == 0) given(density - top)(0) / stats::dnorm(0) else
      stats::integrate(given(density - top), -Inf, Inf, rel.tol = 1e-12, abs.tol = 0)$value
    top + log(integral)
  }, numeric(1))
  top <- max(by_class)
  top + log(sum(shares * exp(by_class - top)))
}

gcc_dense <- function(fit, data) {
  sum(vapply(split(data, data$school), gcc_dense_cluster, numeric(1), fit = fit))
}

test_that("the likelihood with a cluster effect on the class logits is the exact one", {
  data <- gcc_simulate(1701, rep(c(3L, 4L), 15L), loading = 1.2)
  fit <- gcc_fit(data, random_membership = TRUE, integration_points = 41)
  expect_s3_class(fit, "latents_growth_cluster_random")
  expect_true(fit$converged)
  # 4 coefficients, 2 variances, the class logit, the cluster variance, the loading.
  expect_identical(fit$n_parameters, 9L)
  # The package integrates both effects by quadrature; here the intercept
  # effect is in closed form and the logit effect by stats::integrate().
  expect_lt(abs(as.numeric(logLik(fit)) - gcc_dense(fit, data)), 1e-6)
  expect_lt(fit$quadrature$error, 1e-6)
  table <- as.data.frame(fit)
  expect_true(all(is.finite(table$se)))
  # With two classes the variance of the class logit is the squared loading.
  expect_equal(gcc_estimate(fit, "membership_variance", 2),
               gcc_estimate(fit, "membership_loading", 2)^2, tolerance = 1e-12)
  expect_gt(gcc_estimate(fit, "membership_loading", 2), 0)
  clusters <- as.data.frame(fit, what = "clusters")
  expect_identical(nrow(clusters), 30L)
  expect_true(all(is.finite(clusters$membership_effect)))
  persons <- as.data.frame(fit, what = "persons")
  expect_equal(persons$probability_1 + persons$probability_2, rep(1, nrow(persons)),
               tolerance = 1e-10)
  # The shares integrate the effect out of the class probabilities.
  logit <- gcc_estimate(fit, "membership", 2, "(Intercept)")
  loading <- gcc_estimate(fit, "membership_loading", 2)
  share <- stats::integrate(function(v) stats::plogis(logit + loading * v) * stats::dnorm(v),
                            -Inf, Inf, rel.tol = 1e-10)$value
  expect_equal(gcc_estimate(fit, "class_share", 2), share, tolerance = 1e-6)
})

test_that("the likelihood with classes of clusters is the exact one", {
  data <- gcc_simulate(1702, rep(c(3L, 4L), 20L), shifts = c(0, 3), group_share = c(0.5, 0.5),
                       cluster_sd = 0.5)
  fit <- gcc_fit(data, n_group_classes = 2, integration_points = 41)
  expect_true(fit$converged)
  # The shift and the logit of the second cluster class in place of the loading.
  expect_identical(fit$n_parameters, 10L)
  expect_lt(abs(as.numeric(logLik(fit)) - gcc_dense(fit, data)), 1e-6)
  # The cluster classes are numbered by their shift.
  expect_gt(gcc_estimate(fit, "cluster_class_shift", 2), 0)
  clusters <- as.data.frame(fit, what = "clusters")
  expect_equal(clusters$cluster_class_probability_1 + clusters$cluster_class_probability_2,
               rep(1, nrow(clusters)), tolerance = 1e-10)
  expect_equal(gcc_estimate(fit, "cluster_class_share", 1),
               mean(clusters$cluster_class_probability_1), tolerance = 1e-3)
  # One cluster class more can only raise the likelihood of the model without.
  single <- gcc_fit(data, vcov_type = "none")
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(single)) - 1e-6)
})

test_that("both together are the exact likelihood, with a cluster covariate", {
  data <- gcc_simulate(1703, rep(c(3L, 4L), 20L), loading = 1, shifts = c(0, 3),
                       group_share = c(0.5, 0.5), cluster_sd = 0.5)
  data$z <- (data$school %% 2L) - 0.5
  fit <- gcc_fit(data, random_membership = TRUE, n_group_classes = 2, integration_points = 41,
                 vcov_type = "none")
  expect_lt(abs(as.numeric(logLik(fit)) - gcc_dense(fit, data)), 1e-6)
  with_covariate <- gcc_fit(data, random_membership = TRUE, n_group_classes = 2,
                            group_membership = ~ z, vcov_type = "none")
  expect_identical(with_covariate$n_parameters, fit$n_parameters + 1L)
  expect_gt(as.numeric(logLik(with_covariate)), as.numeric(logLik(fit)) - 1e-4)
})

test_that("the model's arguments are checked", {
  data <- gcc_simulate(1704, rep(3L, 12L))
  expect_error(mixture_regression(y ~ time, data, n_classes = 1, id = "person",
                                  class_level = "group", random = "intercept",
                                  cluster = "school", cluster_random = "intercept",
                                  random_membership = TRUE),
               class = "latents_bad_argument")
  expect_error(gcc_fit(data, random_membership = NA), class = "latents_bad_argument")
  expect_error(gcc_fit(data, random_membership = TRUE, group_membership = ~ z),
               class = "latents_bad_argument")
  expect_error(gcc_fit(data, n_group_classes = 5), class = "latents_bad_argument")
  expect_error(gcc_fit(data, n_group_classes = 2, group_membership = ~ absent),
               class = "latents_bad_argument")
  # A covariate of the cluster classes is constant within a cluster.
  expect_error(gcc_fit(data, n_group_classes = 2, group_membership = ~ time),
               class = "latents_bad_data")
})

test_that("occasion residual variances are fitted with a cluster random intercept", {
  data <- gcc_simulate(1705, rep(4L, 25L))
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "person", class_level = "group",
                            random = "intercept", cluster = "school",
                            cluster_random = "intercept", variance = "occasion",
                            random_covariance = "equal", seed = 1, n_starts = 4)
  table <- as.data.frame(fit)
  residual <- table[table$parameter == "residual_variance", ]
  expect_identical(nrow(residual), 8L)
  expect_identical(residual$term, rep(sprintf("time=%d", 0:3), 2L))
  expect_identical(residual$estimate[1:4], residual$estimate[5:8])
  # Four variances in place of one: three parameters more than `variance = "equal"`.
  equal <- gcc_fit(data, vcov_type = "none")
  expect_identical(fit$n_parameters, equal$n_parameters + 3L)
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(equal)) - 1e-6)
})

test_that("the integration rule is the caller's, or doubled until doubling changes nothing", {
  data <- gcc_simulate(1706, rep(c(3L, 4L), 15L), loading = 1.2)
  given <- gcc_fit(data, random_membership = TRUE, integration_points = 15, vcov_type = "none")
  expect_identical(given$quadrature$points, 15L)
  automatic <- gcc_fit(data, random_membership = TRUE, vcov_type = "none")
  expect_true(automatic$quadrature$points %in% c(31L, 61L, 121L))
  expect_true(automatic$quadrature$error <= 1e-5 || automatic$quadrature$points == 121L)
  expect_lt(abs(as.numeric(logLik(automatic)) - gcc_dense(automatic, data)), 1e-5)
  # The reported estimates are those of the stored coordinates.
  expect_identical(length(automatic$coordinates), automatic$n_parameters)
})

test_that("the cluster sums do not depend on the blocks of persons they are computed in", {
  # 400 persons in 40 clusters on a product rule of 101 by 101 points: blocks
  # of 196 persons; with `detail` all persons are one block.
  set.seed(1707)
  n <- 400L
  cluster_index <- rep(seq_len(40L), each = 10L)
  pieces <- list(a = matrix(stats::rnorm(2L * n, -5), n, 2L),
                 b = matrix(stats::rnorm(2L * n), n, 2L),
                 c = matrix(stats::runif(2L * n, 0.5, 2), n, 2L),
                 log_prior = log(cbind(rep(0.4, n), 0.6)))
  parts <- list(tau = 0.7, loadings = c(0, 1.1))
  grid <- .gcc_grid(.gcc_location(40L), .quadrature_rule(101L), TRUE)
  blocked <- .gcc_conditional(pieces, parts, 0.3, grid, cluster_index)
  whole <- .gcc_conditional(pieces, parts, 0.3, grid, cluster_index, detail = TRUE)
  expect_identical(dim(blocked$cluster), c(40L, 101L * 101L))
  expect_equal(blocked$cluster, whole$cluster, tolerance = 1e-12)
  expect_null(blocked$share)
  # The class terms of a person sum to one at every node that carries weight.
  expect_equal(whole$share[[1L]] + whole$share[[2L]],
               matrix(1, n, 101L * 101L), tolerance = 1e-12)
})

# The model of the engine for a call of gcc_fit(), without fitting.
gcc_model <- function(data, ...) {
  local_mocked_bindings(.gcr_fit = function(arguments, supplied, call) {
    list(arguments = arguments, supplied = supplied)
  })
  captured <- gcc_fit(data, ...)
  .gcc_model(captured$arguments, captured$supplied)
}

test_that("the gradient on held nodes is the numerical one", {
  data <- gcc_simulate(1708, rep(c(3L, 4L), 12L), loading = 1, shifts = c(0, 3),
                       group_share = c(0.5, 0.5), cluster_sd = 0.5)
  data$z <- (data$school %% 2L) - 0.5
  expect_gradient <- function(...) {
    built <- gcc_model(data, integration_points = 15, ...)
    model <- built$model
    # A point away from any maximum: the single-level estimates, a cluster
    # standard deviation of 0.6, loadings of 0.7, shifts of 1.5, logits of 0.3.
    par <- stats::setNames(numeric(model$n_parameters), model$names)
    par[model$index$theta] <- built$theta
    par[model$index$tau] <- log(0.6)
    par[model$index$loadings] <- 0.7
    par[model$index$shifts] <- 1.5
    par[model$index$group] <- 0.3
    location <- .gcc_evaluate(model, par)$location
    score <- .gcc_score(model, par, location)
    held <- function(point) .gcc_evaluate(model, point, location = location)$log_likelihood
    expect_equal(score$log_likelihood, held(par), tolerance = 1e-12)
    numerical <- .gcr_gradient(held, par)
    expect_identical(names(score$gradient), model$names)
    expect_lt(max(abs(unname(score$gradient) - numerical)), 1e-5 * max(1, max(abs(numerical))))
    # Not at a maximum: the comparison is of derivatives that are not zero.
    expect_gt(max(abs(numerical)), 1)
  }
  expect_gradient(random_membership = TRUE)
  expect_gradient(n_group_classes = 2, group_membership = ~ z)
  expect_gradient(random_membership = TRUE, n_group_classes = 2, group_membership = ~ z)
})

test_that("a search that stops short of the maximum is started again", {
  # 30 clusters of 3 and 4 whose maximum has a loading of zero. From the
  # estimates with the loading moved to 0.5, one quasi-Newton search stopped at
  # a loading of 0.37, 0.06 below the maximum (kit ug-two-level-growth,
  # r3/d-probe.log).
  set.seed(1711)
  sizes <- rep(c(3L, 4L), 15L)
  school <- rep(seq_along(sizes), sizes)
  n <- length(school)
  # One cluster class: the draw of the classes is kept for the random stream.
  sample(1L, length(sizes), replace = TRUE)
  effect <- stats::rnorm(length(sizes), 0, 0.5)
  logit_effect <- stats::rnorm(length(sizes))
  class <- 1L + (stats::runif(n) < stats::plogis(1.2 * logit_effect[school]))
  level <- c(0, 4)[class] + stats::rnorm(n, 0, 0.6) + effect[school]
  data <- data.frame(person = rep(seq_len(n), each = 4L), school = rep(school, each = 4L),
                     time = rep(0:3, n))
  data$y <- rep(level, each = 4L) + rep(c(1, -0.5)[class], each = 4L) * data$time +
    stats::rnorm(nrow(data), 0, 0.7)
  expect_warning(fit <- gcc_fit(data, random_membership = TRUE, vcov_type = "none"),
                 class = "latents_random_boundary")
  model <- gcc_model(data, random_membership = TRUE)$model
  start <- replace(fit$coordinates, model$index$loadings, 0.5)
  found <- .gcc_maximize(model, start, 1000L, 1e-8)
  expect_gt(found$value, as.numeric(logLik(fit)) - 1e-4)
  # The nodes returned are those of the point returned.
  expect_equal(.gcc_evaluate(model, found$par, location = found$location)$log_likelihood,
               found$value, tolerance = 1e-8)
})
