# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# One class of mixture_regression() with random effects is a mixed model, and
# nlme and lme4 fit the same model by maximum likelihood:
#
#   nlme::lme(method = "ML")        a random intercept
#   lme4::lmer(REML = FALSE)        a random intercept with covariates; random
#                                   intercepts and slopes of persons and of
#                                   their clusters
#   lme4::glmer(nAGQ = 25)          a binary outcome with a random intercept
#
# These comparisons stood in tests/testthat/ (test-audit-1101-mixture-regression.R,
# test-multilevel-partials.R, test-growth-cluster-slope.R, test-growth-integrated.R)
# with the tolerances they have here. A tolerance looser than 1e-8 is the one
# the comparison had: nlme and lme4 stop at their own criteria.

mixed_covers <- "mixture_regression()"

test_that("one class with a random intercept has nlme::lme()'s maximum likelihood", {
  skip_without_reference("nlme")
  data <- withr::with_seed(3, {
    rows <- data.frame(id = rep(1:40, each = 5), t = rep(0:4, 40))
    rows$y <- 2 + 0.5 * rows$t + rep(stats::rnorm(40, sd = 0.8), each = 5) +
      stats::rnorm(200, sd = 0.6)
    rows
  })
  fit <- mixture_regression(y ~ t, data, 1, id = "id", class_level = "group",
                            random = "intercept", n_starts = 1, seed = 1)
  reference <- nlme::lme(y ~ t, random = ~ 1 | id, data = data, method = "ML")
  expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)), reference = "nlme",
                   covers = mixed_covers, tolerance = 1e-8, measure = "relative",
                   quantity = "log likelihood, one class, random intercept, 40 persons")
})

# Sixty clusters of eight rows, two covariates of the rows and one of the cluster.
mixed_cluster_rows <- function() {
  withr::with_seed(1002, {
    n_clusters <- 60L
    size <- 8L
    clus <- rep(seq_len(n_clusters), each = size)
    n <- length(clus)
    class <- (1L + as.integer(stats::runif(n_clusters) < 0.5))[clus]
    w <- round(stats::rnorm(n_clusters), 4)[clus]
    x1 <- round(stats::rnorm(n), 4)
    x2 <- round(stats::rnorm(n), 4)
    u <- stats::rnorm(n_clusters)[clus]
    y <- c(2.5, 0.8)[class] + c(1, 2)[class] * x1 + c(2, 1)[class] * x2 + 0.7 * w +
      sqrt(0.5) * u + stats::rnorm(n)
    ub <- as.integer(stats::runif(n) < stats::plogis(c(-1, 1)[class] + x1 + 0.8 * u))
    data.frame(clus = clus, y = round(y, 4), ub = ub, x1 = x1, x2 = x2, w = w)
  })
}

test_that("one class with a random intercept and covariates is lme4::lmer()'s mixed model", {
  skip_without_reference("lme4")
  data <- mixed_cluster_rows()
  fit <- mixture_regression(y ~ x1 + x2 + w, data, n_classes = 1, id = "clus",
                            class_level = "group", random = "intercept",
                            n_starts = 1, seed = 1, tol = 1e-12)
  mixed <- lme4::lmer(y ~ x1 + x2 + w + (1 | clus), data, REML = FALSE)
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(mixed)), reference = "lme4",
                   covers = mixed_covers, tolerance = 1e-5,
                   quantity = "log likelihood, one class, random intercept, three covariates")
  expect_reference(unname(fit$params$beta[, 1L]), lme4::fixef(mixed), reference = "lme4",
                   covers = mixed_covers, tolerance = 1e-4,
                   quantity = "fixed effects, one class, random intercept, three covariates")
  spread <- as.data.frame(lme4::VarCorr(mixed))
  # lme4 lists the cluster variance first, the residual variance last.
  expect_reference(c(cluster = fit$params$random_covariance[[1L]][1L, 1L],
                     residual = fit$params$sigma2[[1L]]),
                   c(cluster = spread$vcov[[1L]], residual = spread$vcov[[2L]]),
                   reference = "lme4", covers = mixed_covers, tolerance = 1e-3, measure = "relative",
                   quantity = "variance components, one class, random intercept, three covariates")
})

# Thirty clusters of six persons at four times, the last time missing for
# every seventh person: random intercepts and slopes of persons and clusters.
mixed_cluster_slope_rows <- function(seed = 1802, n_clusters = 30, n_persons = 6, times = 0:3) {
  withr::with_seed(seed, {
    school <- rep(seq_len(n_clusters), each = n_persons)
    n <- length(school)
    x <- stats::rnorm(n)
    level_within <- 0.8 * x + stats::rnorm(n, 0, sqrt(0.9))
    slope_within <- 0.4 * level_within + 0.3 * x + stats::rnorm(n, 0, sqrt(0.25))
    level <- 1 + stats::rnorm(n_clusters, 0, sqrt(0.3))[school] + level_within
    slope <- 0.5 + stats::rnorm(n_clusters, 0, sqrt(0.1))[school] + slope_within
    long <- data.frame(person = rep(seq_len(n), each = length(times)),
                       school = rep(school, each = length(times)),
                       time = rep(times, n), x = rep(x, each = length(times)))
    long$y <- rep(level, each = length(times)) + rep(slope, each = length(times)) * long$time +
      stats::rnorm(nrow(long), 0, sqrt(0.36))
    long[!(long$person %% 7L == 0L & long$time == max(times)), ]
  })
}

test_that("one class with random slopes of persons and clusters is lme4::lmer()'s mixed model", {
  skip_without_reference("lme4")
  data <- mixed_cluster_slope_rows()
  fit <- mixture_regression(y ~ time + x + time:x, data, n_classes = 1, id = "person",
                            class_level = "group", random = ~ 1 + time, cluster = "school",
                            cluster_random = "slope", seed = 1, vcov_type = "none")
  reference <- lme4::lmer(y ~ time + x + time:x + (1 + time | person) + (1 + time | school),
                          data, REML = FALSE)
  expect_true(fit$converged)
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                   reference = "lme4", covers = mixed_covers, tolerance = 1e-4,
                   quantity = "log likelihood, one class, random slopes of persons and clusters")
  estimates <- as.data.frame(fit)
  coefficients <- estimates[estimates$parameter == "coefficient", ]
  terms <- c("(Intercept)", "time", "x", "time:x")
  expect_reference(stats::setNames(coefficients$estimate[match(terms, coefficients$term)], terms),
                   lme4::fixef(reference)[terms], reference = "lme4", covers = mixed_covers,
                   tolerance = 1e-3,
                   quantity = "fixed effects, one class, random slopes of persons and clusters")
})

# A binary outcome of 120 persons at four times with a random intercept.
mixed_binary_rows <- function(n = 120L, seed = 3L) {
  withr::with_seed(seed, {
    times <- 0:3
    class <- sample(seq_len(2L), n, TRUE)
    x <- stats::rnorm(n)
    intercept <- stats::rnorm(n, 0, 0.8)
    out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n),
                      x = rep(x, each = length(times)))
    level <- c(-1, 1, 0)[class]
    trend <- c(0.6, -0.4, 0)[class]
    eta <- level[out$id] + trend[out$id] * out$time + 0.3 * out$x + intercept[out$id]
    out$y <- stats::rbinom(nrow(out), 1L, stats::plogis(eta))
    out
  })
}

test_that("one class of a binary outcome with a random intercept is lme4::glmer()'s model", {
  skip_without_reference("lme4")
  data <- mixed_binary_rows()
  fit <- mixture_regression(y ~ time + x, data = data, n_classes = 1, family = "binomial",
                            id = "id", class_level = "group", random = "intercept",
                            n_starts = 1, seed = 1)
  # Twenty-five adaptive quadrature points: glmer's integral is then exact to
  # the tolerance of the log likelihood.
  glmm <- lme4::glmer(y ~ time + x + (1 | id), data = data, family = stats::binomial,
                      nAGQ = 25)
  expect_reference(fit$log_likelihood, as.numeric(stats::logLik(glmm)), reference = "lme4",
                   covers = mixed_covers, tolerance = 1e-5, measure = "relative",
                   quantity = "log likelihood, one class, binary outcome, random intercept")
  # An absolute difference: the coefficient of time is zero in these data (the
  # two simulated trends cancel in one class), and a number at zero has no
  # relative difference. The tolerance is the one the comparison had, which
  # testthat applied to the three coefficients together.
  expect_reference(unname(fit$params$beta[, 1L]), lme4::fixef(glmm), reference = "lme4",
                   covers = mixed_covers, tolerance = 1e-3,
                   quantity = "fixed effects, one class, binary outcome, random intercept")
})
