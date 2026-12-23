# Two-level growth models with a cluster random intercept and slope, classes
# of clusters and the persons' slope factor regressed on their intercept
# factor (mixture_regression(cluster_random = "slope", slope_on_intercept = );
# R/growth-cluster-slope.R). Kit: equivalence/ug-two-level-growth/README.md.

# Occasions within persons within clusters, generated from the model: the
# cluster classes alternate, a person's slope factor is `regression[class]`
# times their intercept factor (0.8 x + a normal) plus 0.3 x and a normal.
# Every seventh person lacks the last occasion.
gcs_simulate <- function(seed, n_clusters, n_persons, shifts, regression, times = 0:3) {
  set.seed(seed)
  school <- rep(seq_len(n_clusters), each = n_persons)
  n <- length(school)
  class <- rep(seq_len(nrow(shifts)), length.out = n_clusters)[school]
  x <- stats::rnorm(n)
  level_within <- 0.8 * x + stats::rnorm(n, 0, sqrt(0.9))
  slope_within <- regression[class] * level_within + 0.3 * x + stats::rnorm(n, 0, sqrt(0.25))
  level <- 1 + shifts[class, 1L] + stats::rnorm(n_clusters, 0, sqrt(0.3))[school] + level_within
  slope <- 0.5 + shifts[class, 2L] + stats::rnorm(n_clusters, 0, sqrt(0.1))[school] +
    slope_within
  long <- data.frame(person = rep(seq_len(n), each = length(times)),
                     school = rep(school, each = length(times)),
                     time = rep(times, n), x = rep(x, each = length(times)))
  long$y <- rep(level, each = length(times)) + rep(slope, each = length(times)) * long$time +
    stats::rnorm(nrow(long), 0, sqrt(0.36))
  long[!(long$person %% 7L == 0L & long$time == max(times)), ]
}

expect_close <- function(actual, expected, tolerance) {
  expect_identical(length(actual), length(expected))
  expect_lt(max(abs(actual - expected)), tolerance)
}

# The log likelihood from the table of estimates by other code: given its
# class a cluster is one multivariate normal with a dense covariance, the
# persons' blocks Z G Z' + sigma2 I plus Z T Z' over the whole cluster.
gcs_dense <- function(data, estimates) {
  value <- function(kind, name, class = NULL) {
    at <- estimates$parameter == kind & estimates$term == name &
      (if (is.null(class)) TRUE else estimates$class == as.character(class))
    stopifnot("one row of the table of estimates" = sum(at) == 1L)
    estimates$estimate[at]
  }
  has <- function(kind) any(estimates$parameter == kind)
  n_group <- if (has("cluster_class_share")) sum(estimates$parameter == "cluster_class_share") else 1L
  cluster_covariance <- matrix(c(value("cluster_variance", "(Intercept)"),
                                 rep(value("cluster_covariance", "(Intercept):time"), 2L),
                                 value("cluster_variance", "time")), 2L)
  log_sum <- function(values) max(values) + log(sum(exp(values - max(values))))
  sum(vapply(split(data, data$school), function(rows) {
    design <- cbind(1, rows$time)
    by_class <- vapply(seq_len(n_group), function(g) {
      regression <- if (has("slope_on_intercept")) value("slope_on_intercept", "time", g) else 0
      random <- if (has("slope_on_intercept")) {
        first <- value("random_variance", "(Intercept)")
        matrix(c(first, regression * first, regression * first,
                 regression^2 * first + value("random_variance", "time")), 2L)
      } else {
        matrix(c(value("random_variance", "(Intercept)"),
                 rep(value("random_covariance", "(Intercept):time"), 2L),
                 value("random_variance", "time")), 2L)
      }
      means <- if (n_group > 1L) {
        c(value("cluster_class_mean", "(Intercept)", g), value("cluster_class_mean", "time", g))
      } else c(value("coefficient", "(Intercept)"), value("coefficient", "time"))
      mean <- means[[1L]] + means[[2L]] * rows$time + value("coefficient", "x") * rows$x +
        (value("coefficient", "time:x") + regression * value("coefficient", "x")) *
        rows$time * rows$x
      covariance <- design %*% cluster_covariance %*% t(design) +
        outer(rows$person, rows$person, `==`) * (design %*% random %*% t(design)) +
        diag(value("residual_variance", "residual"), nrow(rows))
      root <- chol(covariance)
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      log(if (n_group > 1L) value("cluster_class_share", "share", g) else 1) -
        0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    }, numeric(1))
    log_sum(by_class)
  }, numeric(1)))
}

gcs_fit <- function(data, ...) {
  mixture_regression(y ~ time + x + time:x, data, n_classes = 1, id = "person",
                     class_level = "group", random = ~ 1 + time, cluster = "school",
                     cluster_random = "slope", seed = 1, ...)
}

test_that("the slope on the intercept by cluster class is the dense normal likelihood and recovered", {
  shifts <- rbind(c(0, 0), c(3, 1.5))
  data <- gcs_simulate(1801, n_clusters = 40, n_persons = 8, shifts = shifts,
                       regression = c(0.5, -0.3))
  fit <- gcs_fit(data, n_group_classes = 2, slope_on_intercept = TRUE,
                 vcov_type = "robust", n_starts = 4)
  expect_s3_class(fit, "latents_growth_cluster_random")
  expect_true(fit$converged)
  estimates <- as.data.frame(fit)
  # 4 coefficients, the residual variance, 2 person variances, 2 regression
  # coefficients, 3 of the clusters' covariance, 2 shifts, 1 class logit.
  expect_identical(attr(logLik(fit), "df"), 15L)
  expect_close(as.numeric(logLik(fit)), gcs_dense(data, estimates), 1e-8)
  pick <- function(kind, name, group = NULL) {
    at <- estimates$parameter == kind & estimates$term == name &
      (if (is.null(group)) TRUE else estimates$class == as.character(group))
    estimates[at, ]
  }
  expect_close(c(pick("slope_on_intercept", "time", 1)$estimate,
                 pick("slope_on_intercept", "time", 2)$estimate), c(0.5, -0.3), 0.15)
  expect_close(c(pick("cluster_class_shift", "(Intercept)")$estimate,
                 pick("cluster_class_shift", "time")$estimate), c(3, 1.5), 0.6)
  expect_close(pick("coefficient", "time:x")$estimate, 0.3, 0.1)
  expect_close(pick("residual_variance", "residual")$estimate, 0.36, 0.05)
  expect_true(all(is.finite(estimates$se) & estimates$se > 0))
  clusters <- as.data.frame(fit, what = "clusters")
  expect_identical(nrow(clusters), 40L)
  expect_true(all(c("effect", "sd", "slope_effect", "slope_sd", "cluster_class") %in%
                    names(clusters)))
  # The cluster classes alternate in the generated data.
  expect_gt(mean(clusters$cluster_class == rep(1:2, 20L)), 0.95)
  expect_output(print(fit), "Slope on intercept within clusters")
})

test_that("with one cluster class the regression is the covariance, and both are lme4's model", {
  skip_if_not_installed("lme4")
  data <- gcs_simulate(1802, n_clusters = 30, n_persons = 6, shifts = rbind(c(0, 0)),
                       regression = 0.4)
  covariance <- gcs_fit(data, vcov_type = "none")
  regression <- gcs_fit(data, slope_on_intercept = TRUE, vcov_type = "none")
  reference <- lme4::lmer(y ~ time + x + time:x + (1 + time | person) + (1 + time | school),
                          data, REML = FALSE)
  expect_true(covariance$converged)
  expect_true(regression$converged)
  expect_close(as.numeric(logLik(covariance)), as.numeric(logLik(reference)), 1e-4)
  expect_close(as.numeric(logLik(regression)), as.numeric(logLik(covariance)), 1e-5)
  expect_identical(attr(logLik(regression), "df"), attr(logLik(covariance), "df"))
  expect_close(as.numeric(logLik(covariance)), gcs_dense(data, as.data.frame(covariance)), 1e-8)
  first <- as.data.frame(covariance)
  second <- as.data.frame(regression)
  value <- function(table, kind, name) {
    rows <- table[table$parameter == kind, ]
    rows$estimate[match(name, rows$term)]
  }
  slope <- value(second, "slope_on_intercept", "time")
  expect_close(slope, value(first, "random_covariance", "(Intercept):time") /
                 value(first, "random_variance", "(Intercept)"), 1e-3)
  # The coefficient of time:x is the direct effect: the total less the part
  # through the intercept factor.
  expect_close(value(second, "coefficient", "time:x"),
               value(first, "coefficient", "time:x") - slope * value(first, "coefficient", "x"),
               1e-3)
  expect_close(value(first, "coefficient", c("(Intercept)", "time", "x", "time:x")),
               unname(lme4::fixef(reference)[c("(Intercept)", "time", "x", "time:x")]), 1e-3)
})

test_that("bad calls are refused by class and the new argument is the last", {
  expect_identical(utils::tail(names(formals(mixture_regression)), 1L), "slope_on_intercept")
  expect_identical(eval(formals(mixture_regression)$cluster_random)[[1L]], "none")
  expect_false(formals(mixture_regression)$slope_on_intercept)
  data <- gcs_simulate(1803, n_clusters = 12, n_persons = 4, shifts = rbind(c(0, 0)),
                       regression = 0.4)
  refused <- function(...) {
    arguments <- utils::modifyList(
      list(formula = y ~ time + x, data = data, n_classes = 1, id = "person",
           class_level = "group", random = ~ 1 + time, cluster = "school",
           cluster_random = "slope"), list(...))
    expect_error(do.call(mixture_regression, arguments), class = "latents_bad_argument")
  }
  refused(n_classes = 2)
  refused(integration_points = 31)
  refused(random_membership = TRUE)
  refused(random = "intercept")
  refused(variance = "occasion")
  refused(vcov_type = "opg")
  refused(slope_on_intercept = NA)
  refused(group_membership = ~ x)
  # The regression belongs to the model with a cluster random slope.
  refused(cluster_random = "intercept", slope_on_intercept = TRUE)
  expect_error(mixture_regression(y ~ time + x, data, n_classes = 2, slope_on_intercept = TRUE),
               class = "latents_bad_argument")
})
