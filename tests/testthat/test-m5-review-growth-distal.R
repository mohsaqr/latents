# Review of the distal outcome in the growth likelihood and of the two-level
# latent class growth model (2026-12-13): one test per finding, each failing
# on the code as reviewed.

skip_on_cran()

quietly <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) invokeRestart("muffleWarning"))
}

# Persons in clusters, four binary occasions, a normal effect of the cluster
# on the class logit.
review_lcga <- function(n_clusters, size, logit_sd, seed = 11L) {
  set.seed(seed)
  cluster <- rep(seq_len(n_clusters), each = size)
  n <- length(cluster)
  class <- 1L + (stats::runif(n) < stats::plogis(0.2 + logit_sd * stats::rnorm(n_clusters)[cluster]))
  long <- data.frame(person = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  long$school <- cluster[long$person] + 100L
  k <- class[long$person]
  long$binary <- as.integer(stats::runif(nrow(long)) <
                              stats::plogis(c(-1, 0.5)[k] + c(0.2, 0.6)[k] * long$time))
  long
}

# log of the integral of exp(h) over the line, h a log density with one
# narrow peak: integrated in standard units about its mode.
log_integral <- function(h) {
  centre <- stats::optimize(h, c(-10, 10), maximum = TRUE, tol = 1e-10)
  curvature <- -(h(centre$maximum + 1e-3) + h(centre$maximum - 1e-3) -
                   2 * centre$objective) / 1e-6
  spread <- 1 / sqrt(curvature)
  scaled <- function(t) exp(vapply(centre$maximum + spread * t, h, numeric(1)) - centre$objective)
  centre$objective + log(spread) +
    log(stats::integrate(scaled, -Inf, Inf, rel.tol = 1e-11, subdivisions = 1000L)$value)
}

# The two-level log likelihood at a fit's estimates by stats::integrate().
written_lcga <- function(fit, data) {
  theta <- coef(fit)
  value <- function(name) unname(theta[[paste0("trajectory.", name)]])
  density <- vapply(1:2, function(k) {
    stats::dbinom(data$binary, 1L, stats::plogis(
      value(sprintf("coefficient.class_%d.(Intercept)", k)) +
        value(sprintf("coefficient.class_%d.time", k)) * data$time))
  }, numeric(nrow(data)))
  person_log <- rowsum(log(density), data$person)
  school <- data$school[!duplicated(data$person)]
  one_cluster <- function(rows) {
    log_integral(function(u) {
      eta <- theta[["membership.(Intercept).class_2"]] + theta[["random.membership.class_2"]] * u
      first <- stats::plogis(-eta, log.p = TRUE) + person_log[rows, 1L]
      second <- stats::plogis(eta, log.p = TRUE) + person_log[rows, 2L]
      largest <- pmax(first, second)
      sum(largest + log(exp(first - largest) + exp(second - largest))) +
        stats::dnorm(u, log = TRUE)
    })
  }
  sum(vapply(split(seq_along(school), school), one_cluster, numeric(1)))
}

test_that("H1: an adaptive rule keeps every node, and more points come closer to the integral", {
  expect_identical(nrow(.agh_rule(40L, 1L)$nodes), 40L)
  # Clusters of 12 with a logit standard deviation of 3: integrands with
  # tails far heavier than their normal approximation.
  data <- review_lcga(80L, 12L, 3)
  fit <- quietly(mixture_regression(
    binary ~ time, data, n_classes = 2, family = "binomial", id = "person",
    class_level = "group", cluster = "school", random_membership = TRUE, n_starts = 1,
    seed = 1, integration_points = 40))
  expect_identical(nrow(fit$spec$rule$nodes), 40L)
  error <- abs(as.numeric(logLik(fit)) - written_lcga(fit, data))
  # Shown: 2.0e-3 (0.12 with the rule pruned to 28 nodes).
  expect_lt(error, 6e-3)
  # The fit's own check is of the size of the error (shown: 8.9e-4 against
  # 2.0e-3; pruned, 1.2e-2 against 0.12).
  expect_lt(error, 4 * abs(fit$quadrature_change))
  # The rule of 15 points is 0.14 from the integral here, and says so.
  expect_warning(
    coarse <- mixture_regression(
      binary ~ time, data, n_classes = 2, family = "binomial", id = "person",
      class_level = "group", cluster = "school", random_membership = TRUE, n_starts = 1,
      seed = 1, integration_points = 15),
    class = "latents_quadrature_inaccurate")
  expect_gt(abs(coarse$quadrature_change), 1e-2)
})

test_that("H1: the growth mixture with integrated random effects keeps every node too", {
  set.seed(4)
  n <- 200L
  data <- data.frame(id = rep(seq_len(n), each = 5L), time = rep(0:4, n))
  k <- rep(1L + (stats::runif(n) < 0.5), each = 5L)
  b <- rep(stats::rnorm(n), each = 5L)
  data$y <- stats::rbinom(nrow(data), 1L,
                          stats::plogis(c(-0.5, 1)[k] + c(0.1, 0.3)[k] * data$time + 3 * b))
  fit <- quietly(mixture_regression(
    y ~ time, data, n_classes = 2, family = "binomial", id = "id", class_level = "group",
    random = ~ 1, integration_points = 40, n_starts = 1, seed = 1, vcov_type = "none"))
  expect_identical(nrow(fit$spec$rule$nodes), 40L)
  p <- fit$params
  log_pi <- p$gamma[1L, ] - log(sum(exp(p$gamma[1L, ])))
  person <- function(rows) {
    parts <- vapply(1:2, function(class) {
      log_pi[[class]] + log_integral(function(u) {
        eta <- p$beta[1L, class] + p$beta[2L, class] * data$time[rows] +
          p$random_factor[[class]][1L, 1L] * u
        sum(stats::dbinom(data$y[rows], 1L, stats::plogis(eta), log = TRUE)) +
          stats::dnorm(u, log = TRUE)
      })
    }, numeric(1))
    max(parts) + log(sum(exp(parts - max(parts))))
  }
  written <- sum(vapply(split(seq_len(nrow(data)), data$id), person, numeric(1)))
  # Shown: 1.1e-5 (2.1e-3 with the rule pruned to 28 nodes).
  expect_lt(abs(as.numeric(logLik(fit)) - written), 2e-4)
  two <- mixture_regression(
    y ~ time, subset(data, id <= 60), n_classes = 1, family = "binomial", id = "id",
    class_level = "group", random = ~ time, integration_points = 15, n_starts = 1,
    seed = 1, vcov_type = "none") |> quietly()
  expect_identical(nrow(two$spec$rule$nodes), 225L)
})

# A growth mixture with a three-category distal outcome: the ordinal design
# of the recovery study (equivalence/growth-distal/recovery/recovery.R).
review_distal <- function(replicate) {
  set.seed(20261213L + 2000L + replicate)
  n <- 300L
  probability <- rbind(c(0.60, 0.28, 0.12), c(0.15, 0.30, 0.55))
  class <- 1L + (stats::runif(n) < 0.4)
  effects <- matrix(stats::rnorm(2L * n), n) %*% chol(matrix(c(1, 0.1, 0.1, 0.25), 2L)) +
    rbind(c(0, 0), c(1.5, 0.6))[class, ]
  long <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  long$y <- effects[long$id, 1L] + effects[long$id, 2L] * long$time +
    stats::rnorm(4L * n, sd = c(0.8, 0.7, 0.6, 0.9)[long$time + 1L])
  u <- vapply(class, function(k) sample.int(3L, 1L, prob = probability[k, ]), integer(1))
  long$u <- ifelse(long$time == 0, u[long$id], NA)
  long
}

fit_distal <- function(data, seed) {
  mixture_regression(list(y = y ~ time, u = u ~ 1), data, n_classes = 2, id = "id",
                     class_level = "group", family = c("gaussian", "ordinal"),
                     random = list(y = ~ time), random_covariance = "equal",
                     variance = c(y = "occasion"), missing = "omit", n_starts = 6, seed = seed)
}

test_that("H2, M3: a category emptied in a class is a boundary whatever logit the search stopped at", {
  # Replicate 29: the lowest category of class 2 at a threshold of -15;
  # replicate 55: the highest of class 1 at 22. Neither reaches 30.
  for (replicate in c(29L, 55L)) {
    conditions <- character()
    fit <- withCallingHandlers(
      fit_distal(review_distal(replicate), replicate),
      warning = function(condition) {
        conditions <<- c(conditions, class(condition)[[1L]])
        invokeRestart("muffleWarning")
      })
    expect_true("latents_separation" %in% conditions, label = sprintf("replicate %d warns", replicate))
    expect_true(fit$boundary)
    expect_true(fit$separation)
    probabilities <- as.data.frame(get_results(fit, "probabilities"))
    emptied <- subset(probabilities, estimate < 1e-4)
    expect_identical(nrow(emptied), 1L)
    expect_true(emptied$boundary)
    # The class of the empty category has no Wald inference; the other has.
    of_class <- subset(probabilities, class == emptied$class)
    expect_true(all(of_class$boundary) && all(is.na(of_class$std_error)))
    other <- subset(probabilities, class != emptied$class)
    expect_false(any(other$boundary) || anyNA(other$std_error))
    differences <- as.data.frame(get_results(fit, "probability_differences"))
    expect_true(all(differences$boundary))
    expect_true(all(is.na(differences$std_error)) && all(is.na(differences$odds_ratio)) &&
                  all(is.na(differences$p_value)))
    tests <- as.data.frame(get_results(fit, "probability_tests"))
    expect_true(tests$boundary)
    expect_true(is.na(tests$statistic) && is.na(tests$p_value))
    expect_true(all(is.na(subset(as.data.frame(get_results(fit, "coefficients")),
                                 outcome == "u" & class == emptied$class)$std_error)))
  }
})

test_that("H2: emptiness is what the likelihood could gain, not the size of a logit", {
  fit <- quietly(fit_distal(review_distal(1L), 1L))
  expect_false(fit$boundary)
  expect_false(any(as.data.frame(get_results(fit, "probability_tests"))$boundary))
  outcome <- fit$spec$outcomes$u
  params <- fit$params$outcomes$u
  tau <- fit$expectation$tau
  expect_identical(.mvr_empty_classes(outcome, params, tau), c(FALSE, FALSE))
  # The lowest category of class 2 moved to a probability p, the units seen
  # in it given to class 1: empty when the class expects it less than a
  # hundredth of once, at a logit of -11 as at -40.
  moved <- function(p) {
    params$thresholds[1L, 2L] <- stats::qlogis(p)
    params
  }
  seen <- unique(outcome$unit_index[outcome$y == 1])
  given <- tau
  given[seen, ] <- cbind(rep(1, length(seen)), 0)
  size <- sum(given[unique(outcome$unit_index), 2L])
  expect_identical(.mvr_empty_classes(outcome, moved(0.009 / size), given), c(FALSE, TRUE))
  expect_identical(.mvr_empty_classes(outcome, moved(1e-17), given), c(FALSE, TRUE))
  expect_identical(.mvr_empty_classes(outcome, moved(0.011 / size), given), c(FALSE, FALSE))
  # A small probability the class's own units hold up is an estimate.
  expect_identical(.mvr_empty_classes(outcome, moved(0.009 / size), tau), c(FALSE, FALSE))
  expect_identical(.mvr_empty_gain(), 1e-2)
})

# Persons in clusters whose first class never takes a value: always 0
# (binary, count), never the middle category (ordinal).
review_empty <- function() {
  set.seed(5)
  cluster <- rep(seq_len(40L), each = 8L)
  n <- length(cluster)
  class <- 1L + (stats::runif(n) < stats::plogis(0.2 + 1.1 * stats::rnorm(40L)[cluster]))
  long <- data.frame(person = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  long$school <- cluster[long$person]
  k <- class[long$person]
  long$binary <- ifelse(k == 1L, 0L, as.integer(stats::runif(nrow(long)) <
                                                  stats::plogis(1.5 + 0.5 * long$time)))
  latent <- c(-0.5, 0.6)[k] + c(0.1, 0.6)[k] * long$time + stats::rlogis(nrow(long))
  long$ordinal <- ifelse(k == 1L, 1L + 2L * (latent > 0.6), 1L + (latent > 0) + (latent > 1.2))
  long$count <- ifelse(k == 1L, 0L, stats::rpois(nrow(long), exp(0.5 + 0.2 * long$time)))
  long
}

test_that("H3: the two-level trajectory finds a class with an empty category", {
  data <- review_empty()
  for (case in list(list(binary ~ time, "binomial"), list(ordinal ~ time, "ordinal"),
                    list(count ~ time, "poisson"))) {
    conditions <- character()
    fit <- withCallingHandlers(
      mixture_regression(case[[1L]], data, n_classes = 2, family = case[[2L]], id = "person",
                         class_level = "group", cluster = "school",
                         random_membership = TRUE, n_starts = 2, seed = 1),
      warning = function(condition) {
        conditions <<- c(conditions, class(condition)[[1L]])
        invokeRestart("muffleWarning")
      })
    expect_true("latents_boundary" %in% conditions, label = paste(case[[2L]], "warns"))
    expect_true(fit$boundary, label = paste(case[[2L]], "boundary"))
    # One class's coefficients and thresholds, and nothing else, are held.
    held_class <- unique(sub("^trajectory\\.[a-z_]+\\.(class_[0-9]).*$", "\\1", fit$held))
    expect_length(held_class, 1L)
    expect_true(all(startsWith(fit$held, "trajectory.")))
    table <- as.data.frame(get_results(fit, "coefficients"))
    expect_true(all(is.na(subset(table, parameter %in% fit$held)$standard_error)))
    free <- subset(table, !parameter %in% fit$held)$standard_error
    expect_true(all(is.finite(free)) && all(free < 1), label = paste(case[[2L]], "free errors"))
  }
})

test_that("M1: a distal outcome written on every row of a person is counted once", {
  set.seed(41)
  n <- 300L
  class <- 1L + (stats::runif(n) < 0.5)
  long <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
  long$y <- rep(stats::rnorm(n) + c(0, 2)[class], each = 4L) +
    rep(c(0, 1)[class], each = 4L) * long$time + stats::rnorm(4L * n, sd = 0.7)
  long$u_all <- as.integer(stats::runif(n) < c(0.25, 0.7)[class])[long$id]
  long$u_one <- ifelse(long$time == 0, long$u_all, NA)
  # A repeated measure: it differs within persons.
  long$repeated <- as.integer(stats::runif(4L * n) < c(0.3, 0.6)[class[long$id]])
  fit <- function(name, family = "binomial") {
    quietly(mixture_regression(
      list(y = y ~ time, u = stats::as.formula(paste(name, "~ 1"))), long, n_classes = 2,
      id = "id", class_level = "group", family = c("gaussian", family),
      random = list(y = ~ 1), missing = "omit", n_starts = 4, seed = 1))
  }
  one <- fit("u_one")
  all_rows <- fit("u_all")
  expect_identical(all_rows$spec$outcomes$u$n, n)
  expect_equal(as.numeric(logLik(all_rows)), as.numeric(logLik(one)), tolerance = 1e-10)
  expect_equal(unname(coef(all_rows)), unname(coef(one)), tolerance = 1e-8)
  expect_equal(as.data.frame(get_results(all_rows, "probabilities"))$std_error,
               as.data.frame(get_results(one, "probabilities"))$std_error, tolerance = 1e-6)
  # Rows that differ within a person stay repeated measures, all counted.
  expect_identical(fit("repeated")$spec$outcomes$u$n, 4L * n)
  # A regression on time is never one value per person.
  constant <- quietly(mixture_regression(
    list(y = y ~ time, u = u_all ~ time), long, n_classes = 2, id = "id",
    class_level = "group", family = c("gaussian", "binomial"), random = list(y = ~ 1),
    n_starts = 2, seed = 1))
  expect_identical(constant$spec$outcomes$u$n, 4L * n)
})

test_that("M4, L1, L2: the posteriors of a trajectory fit name persons and clusters", {
  data <- review_lcga(30L, 6L, 1.2)
  # L2: `random = NULL` written out is the default.
  fit <- quietly(mixture_regression(
    binary ~ time, data, n_classes = 2, family = "binomial", id = "person",
    class_level = "group", cluster = "school", random_membership = TRUE, random = NULL,
    n_starts = 1, seed = 1))
  posteriors <- as.data.frame(get_results(fit, "posteriors"))
  assignments <- as.data.frame(get_results(fit, "assignments"))
  expect_identical(names(posteriors), c("person", "school", "class", "posterior", "modal"))
  expect_identical(nrow(posteriors), 2L * 180L)
  first <- subset(posteriors, class == 1)
  expect_identical(first$person, assignments$person)
  expect_identical(first$school, assignments$school)
  expect_identical(first$school, data$school[match(first$person, data$person)])
  expect_equal(stats::aggregate(posterior ~ person, posteriors, sum)$posterior, rep(1, 180L))
  # L1: one person per cluster is refused in the words of this model.
  alone <- transform(data, school = person)
  refusal <- tryCatch(
    mixture_regression(binary ~ time, alone, n_classes = 2, family = "binomial",
                       id = "person", class_level = "group", cluster = "school",
                       random_membership = TRUE, n_starts = 1, seed = 1),
    latents_not_identified = function(condition) condition) |> quietly()
  expect_s3_class(refusal, "latents_not_identified")
  expect_match(conditionMessage(refusal), "`cluster` is a single person", fixed = TRUE)
})

test_that("a quantity that reached its bound exactly is still a boundary estimate", {
  # On Linux the emptied category of replicate 55 has probability exactly zero:
  # its logit is -Inf and flat in the held coordinate, so a rule by slope alone
  # left it unflagged, with a standard error that was not a number.
  inference <- list(theta = c(free = 0.3, held = 40),
                    vcov = matrix(c(0.1, 0, 0, NA), 2L, 2L),
                    held = c(free = FALSE, held = TRUE))
  value <- function(theta) c(theta[[1L]], stats::qlogis(1 - stats::plogis(theta[[2L]])))
  expect_identical(value(inference$theta)[[2L]], -Inf)
  table <- latents:::.mvr_delta(inference, 1:2, value, 0.95)
  expect_identical(table$boundary, c(FALSE, TRUE))
  expect_equal(table$std_error[[1L]], sqrt(0.1), tolerance = 1e-6)
  expect_true(is.na(table$std_error[[2L]]) && !is.nan(table$std_error[[2L]]))
})
