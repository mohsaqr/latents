# simulate() for regressions with known classes, two-part growth mixtures,
# survival mixtures and regressions with several outcomes
# (R/simulate-regressions.R).
#
# Moments: a summary of each simulated data set (a mean, a mean square, a
# cross product, a proportion of events) is computed per draw; the draws are
# independent, so the mean of the summaries over `nsim` draws is compared
# with the value the fitted model implies, written here from coef() in base
# R, within 5 standard errors (the standard deviation of the summaries over
# the square root of `nsim`).
#
# Recovery: the model is refitted to several draws and every estimate is
# compared with the generating one (the fit simulated from) in units of the
# refit's own standard error; the largest |z| over the parameters and the
# refits must stay under 4.5.

skip_on_cran()

simreg_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  })
}

# |mean of the per-draw summaries - implied| in standard errors.
simreg_z <- function(summaries, implied) {
  abs(mean(summaries) - implied) / (stats::sd(summaries) / sqrt(length(summaries)))
}

# z of every estimate of a refit against the generating fit.
simreg_recovery <- function(fit, refit) {
  truth <- coef(fit)
  estimate <- coef(refit)
  error <- sqrt(diag(vcov(refit)))
  shared <- intersect(names(truth), intersect(names(estimate), names(error)))
  z <- (estimate[shared] - truth[shared]) / error[shared]
  z[is.finite(z)]
}

# What every method shares: the seed, the prefix of `nsim`, the caller's
# random stream and the refusals of `nsim` and `seed`.
expect_seeded <- function(fit, first) {
  expect_identical(simulate(fit, nsim = 2, seed = 5), simulate(fit, nsim = 2, seed = 5))
  expect_false(identical(simulate(fit, seed = 6), simulate(fit, seed = 5)))
  expect_equal(first(simulate(fit, nsim = 2, seed = 5)), simulate(fit, seed = 5),
               ignore_attr = TRUE)
  set.seed(99)
  before <- get(".Random.seed", envir = globalenv())
  simulate(fit, seed = 5)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_error(simulate(fit, nsim = 0), class = "latents_bad_argument")
  expect_error(simulate(fit, seed = "a"), class = "latents_bad_argument")
}

first_column <- function(draws) draws["sim_1"]
first_stack <- function(draws) draws[draws$sim == 1L, , drop = FALSE]

# ---------------------------------------------------------------------------
# Known classes.

simreg_known_data <- function(n = 300L, seed = 21L) {
  withr::with_seed(seed, {
    g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
    k <- ifelse(stats::runif(n) < ifelse(g == "a", 0.85, 0.6), 1L, 2L)
    long <- expand.grid(time = 0:3, id = seq_len(n))
    long$g <- g[long$id]
    shift <- ifelse(long$g == "a", 0, 0.6)
    long$y <- c(0, 4)[k[long$id]] + shift + c(1, -0.5)[k[long$id]] * long$time +
      stats::rnorm(nrow(long), sd = 0.8)
    long[c("id", "time", "g", "y")]
  })
}

simreg_known_fit <- function(data, ...) {
  mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group",
                     known_class = "g", n_starts = 4, seed = 1, ...)
}

# Mean and mean square of the outcome of known class `h` at time `t`, from
# the fit's tables: sum_k P(k | h) (mu_hk, mu_hk^2 + sigma_hk^2).
simreg_known_implied <- function(fit, h, t) {
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- as.data.frame(get_results(fit, "classes"))
  parts <- vapply(c("class_1", "class_2"), function(k) {
    b <- coefficients[coefficients$known_class == h & coefficients$class == k, ]
    own <- classes[classes$known_class == h & classes$class == k, ]
    mean <- b$estimate[b$term == "(Intercept)"] + b$estimate[b$term == "time"] * t
    own$prior * c(mean, mean^2 + own$sigma^2)
  }, numeric(2))
  rowSums(parts)
}

test_that("a regression with known classes is drawn within each known class", {
  data <- simreg_known_data()
  fit <- simreg_known_fit(data, invariance = "variances")
  draws <- simulate(fit, nsim = 200, seed = 31)
  expect_identical(dim(draws), c(nrow(data), 200L))
  expect_identical(names(draws)[1:2], c("sim_1", "sim_2"))
  expect_seeded(fit, first_column)
  values <- as.matrix(draws)
  cells <- expand.grid(h = c("a", "b"), t = 0:3, stringsAsFactors = FALSE)
  z <- vapply(seq_len(nrow(cells)), function(cell) {
    rows <- data$g == cells$h[cell] & data$time == cells$t[cell]
    implied <- simreg_known_implied(fit, cells$h[cell], cells$t[cell])
    c(simreg_z(colMeans(values[rows, ]), implied[1L]),
      simreg_z(colMeans(values[rows, ]^2), implied[2L]))
  }, numeric(2))
  expect_lt(max(z), 5)
})

test_that("every invariance level and a growth mixture with known classes are drawn", {
  data <- simreg_known_data(n = 200L)
  invisible(lapply(c("measurement", "full", "none"), function(level) {
    fit <- simreg_known_fit(data, invariance = level)
    draws <- simulate(fit, nsim = 100, seed = 32)
    expect_identical(dim(draws), c(nrow(data), 100L))
    values <- as.matrix(draws)
    z <- vapply(c("a", "b"), function(h) {
      rows <- data$g == h & data$time == 2
      simreg_z(colMeans(values[rows, ]), simreg_known_implied(fit, h, 2)[1L])
    }, numeric(1))
    expect_lt(max(z), 5)
  }))
  growth <- simreg_quiet(simreg_known_fit(data, invariance = "measurement", random = ~ 1))
  expect_true(growth$growth)
  draws <- simulate(growth, nsim = 100, seed = 33)
  expect_identical(dim(draws), c(nrow(data), 100L))
  expect_true(all(is.finite(as.matrix(draws))))
  expect_seeded(growth, first_column)
})

# Under "variances" the classes of one known class are tied to those of
# another only through the variances they share, so with similar variances a
# refit may number them the other way round in a known class; the levels
# whose classes are numbered by the model ("measurement": shared
# trajectories) or within each known class ("none") are refitted here.
test_that("refitting draws of a regression with known classes recovers its parameters", {
  data <- simreg_known_data()
  invisible(lapply(c("measurement", "none"), function(level) {
    fit <- simreg_known_fit(data, invariance = level)
    draws <- simulate(fit, nsim = 4, seed = 34)
    z <- unlist(lapply(draws, function(outcome) {
      simulated <- data
      simulated$y <- outcome
      simreg_recovery(fit, simreg_known_fit(simulated, invariance = level))
    }))
    expect_gt(length(z), 4 * 7)
    expect_lt(max(abs(z)), 4.5)
  }))
})

# ---------------------------------------------------------------------------
# Two-part growth mixture.

simreg_two_part_data <- function(n = 200L, seed = 5L) {
  withr::with_seed(seed, {
    times <- 0:3
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    effects <- matrix(stats::rnorm(n * 2L), n) %*% chol(matrix(c(1, 0.4, 0.4, 0.5), 2L))
    out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
    person <- out$id
    any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(
      c(-0.5, 1.5)[class[person]] + c(0.4, -0.2)[class[person]] * out$time +
        effects[person, 1L]))
    log_amount <- c(0.5, 2.5)[class[person]] + c(0.3, -0.1)[class[person]] * out$time +
      effects[person, 2L] + stats::rnorm(nrow(out), 0, 0.6)
    out$y <- ifelse(any_amount == 1L, exp(log_amount), 0)
    out
  })
}

simreg_two_part_fit <- function(data, ...) {
  mixture_regression(y ~ time, data, n_classes = 2, family = "two_part", id = "id",
                     class_level = "group", random = "intercept",
                     random_covariance = "equal", variance = "equal", n_starts = 2,
                     seed = 1, integration_points = 9, ...)
}

# P(y > 0) and E(y) at time `t`: with b_u = l11 u and b_m = l21 u + l22 v (u, v
# standard normal), P = E plogis(a + l11 u) and
# E(y) = E plogis(a + l11 u) exp(m + l21 u + (l22^2 + sigma^2) / 2), over u.
simreg_two_part_implied <- function(fit, t) {
  estimates <- coef(fit)
  at <- function(name) estimates[[name]]
  l11 <- exp(at("random.log_cholesky.shared.binary:(Intercept):binary:(Intercept)"))
  l22 <- exp(at("random.log_cholesky.shared.continuous:(Intercept):continuous:(Intercept)"))
  l21 <- at("random.cholesky.shared.continuous:(Intercept):binary:(Intercept)")
  sigma <- exp(at("log_sigma.all"))
  second <- stats::plogis(at("membership.class_2.(Intercept)"))
  over <- function(g) {
    stats::integrate(function(u) g(u) * stats::dnorm(u), -12, 12, rel.tol = 1e-10,
                     subdivisions = 400L)$value
  }
  parts <- vapply(1:2, function(k) {
    a <- at(sprintf("coefficient.class_%d.binary:(Intercept)", k)) +
      at(sprintf("coefficient.class_%d.binary:time", k)) * t
    m <- at(sprintf("coefficient.class_%d.continuous:(Intercept)", k)) +
      at(sprintf("coefficient.class_%d.continuous:time", k)) * t
    c(over(function(u) stats::plogis(a + l11 * u)),
      over(function(u) stats::plogis(a + l11 * u) *
             exp(m + l21 * u + (l22^2 + sigma^2) / 2)))
  }, numeric(2))
  drop(parts %*% c(1 - second, second))
}

test_that("a two-part growth mixture draws its zeros and its amounts", {
  data <- simreg_two_part_data()
  fit <- simreg_quiet(simreg_two_part_fit(data))
  expect_s3_class(fit, "latents_growth_two_part")
  draws <- simulate(fit, nsim = 300, seed = 41)
  expect_identical(dim(draws), c(nrow(data), 300L))
  expect_seeded(fit, first_column)
  values <- as.matrix(draws)
  expect_true(all(is.finite(values)) && all(values >= 0))
  z <- vapply(0:3, function(t) {
    rows <- data$time == t
    implied <- simreg_two_part_implied(fit, t)
    c(simreg_z(colMeans(values[rows, ] > 0), implied[1L]),
      simreg_z(colMeans(values[rows, ]), implied[2L]))
  }, numeric(2))
  expect_lt(max(z), 5)
})

test_that("refitting draws of a two-part growth mixture recovers its parameters", {
  data <- simreg_two_part_data()
  fit <- simreg_quiet(simreg_two_part_fit(data))
  draws <- simulate(fit, nsim = 3, seed = 42)
  z <- unlist(lapply(draws, function(outcome) {
    simulated <- data
    simulated$y <- outcome
    simreg_recovery(fit, simreg_quiet(simreg_two_part_fit(simulated)))
  }))
  expect_gt(length(z), 3 * 8)
  expect_lt(max(abs(z)), 4.5)
})

test_that("a normal positive part refuses a draw with an amount that is not positive", {
  data <- simreg_two_part_data(n = 120L)
  fit <- simreg_quiet(simreg_two_part_fit(data, positive = "normal"))
  # The amounts are lognormal with a long tail: a normal model of them puts
  # much of its mass below zero.
  expect_error(simulate(fit, nsim = 5, seed = 1), class = "latents_unsupported_simulation")
})

# ---------------------------------------------------------------------------
# Survival mixture.

simreg_survival_data <- function(n = 500L, seed = 11L) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.9 + 0.9 * z))
    log_time <- c(0.5, 2.5)[class] + c(0.5, -0.4)[class] * x +
      c(0.5, 0.4)[class] * log(stats::rexp(n))
    censor <- stats::rexp(n, 1 / 15)
    data.frame(time = pmin(exp(log_time), censor),
               event = as.numeric(exp(log_time) <= censor), x = x, z = z)
  })
}

simreg_survival_fit <- function(data, family = "weibull") {
  mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                     membership = ~ z, n_starts = 4, seed = 1)
}

# The Weibull mixture's survival function of each row at `times` (one per
# row), from coef() and base R.
simreg_weibull_survival <- function(fit, data, times) {
  estimates <- coef(fit)
  second <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] +
                            estimates[["membership:class_2:z"]] * data$z)
  by_class <- vapply(1:2, function(k) {
    location <- estimates[[sprintf("class_%d:(Intercept)", k)]] +
      estimates[[sprintf("class_%d:x", k)]] * data$x
    stats::pweibull(times, 1 / exp(estimates[[sprintf("class_%d:log_scale", k)]]),
                    exp(location), lower.tail = FALSE)
  }, numeric(nrow(data)))
  (1 - second) * by_class[, 1L] + second * by_class[, 2L]
}

test_that("the censoring distribution is the product-limit estimate of the censored times", {
  skip_if_not_installed("survival")
  data <- simreg_survival_data()
  ours <- .survmix_censoring(data$time, data$event)
  theirs <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = data)
  expect_identical(ours$time, theirs$time)
  # The largest time is an event here: survfit leaves its mass unplaced and
  # the draw places it at that time.
  expect_equal(utils::head(ours$cumulative, -1L), utils::head(1 - theirs$surv, -1L),
               tolerance = 1e-12)
  expect_identical(utils::tail(ours$cumulative, 1L), 1)
  # Tied times: an event comes before a censoring at the same time.
  tied <- .survmix_censoring(c(1, 2, 2, 3, 4), c(1, 1, 0, 0, 1))
  expect_equal(tied$cumulative, c(0, 1 / 3, 1 - 2 / 3 * 1 / 2, 1))
})

test_that("a Weibull mixture draws event times of its model and keeps the censoring", {
  data <- simreg_survival_data()
  fit <- simreg_survival_fit(data)
  nsim <- 200L
  draws <- simulate(fit, nsim = nsim, seed = 51)
  expect_identical(names(draws), c("sim", "row", "time", "status", "true_class"))
  expect_identical(nrow(draws), nrow(data) * nsim)
  expect_identical(draws$sim, rep(seq_len(nsim), each = nrow(data)))
  expect_identical(draws$row, rep(seq_len(nrow(data)), nsim))
  expect_seeded(fit, first_stack)
  time <- matrix(draws$time, nrow(data))
  status <- matrix(draws$status, nrow(data))
  censored <- data$event == 0
  # A row whose fitted time is censored keeps it as its censoring time.
  expect_true(all(time[censored, ] <= data$time[censored]))
  expect_true(all(time[censored, ][status[censored, ] == 0] ==
                    rep(data$time[censored], nsim)[status[censored, ] == 0]))
  # A row with an event is censored later than its own time, if at all.
  expect_true(all(time[!censored, ][status[!censored, ] == 0] >=
                    rep(data$time[!censored], nsim)[status[!censored, ] == 0]))
  expect_true(all(time <= max(data$time) | status == 1))
  # On those rows the event's time is seen up to a known point: the share of
  # events is F(c) and the mean of min(T, c) the integral of S over (0, c).
  at <- data[censored, ]
  implied_events <- mean(1 - simreg_weibull_survival(fit, at, at$time))
  restricted <- vapply(seq_len(nrow(at)), function(row) {
    stats::integrate(function(t) simreg_weibull_survival(fit, at[rep(row, length(t)), ], t),
                     0, at$time[row], rel.tol = 1e-9)$value
  }, numeric(1))
  expect_lt(simreg_z(colMeans(status[censored, ]), implied_events), 5)
  expect_lt(simreg_z(colMeans(time[censored, ]), mean(restricted)), 5)
  # The classes drawn are the membership model's.
  estimates <- coef(fit)
  second <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] +
                            estimates[["membership:class_2:z"]] * data$z)
  expect_lt(simreg_z(colMeans(matrix(draws$true_class, nrow(data)) == 2L), mean(second)), 5)
})

test_that("every survival family is drawn, a Cox mixture at its fitted event times", {
  data <- simreg_survival_data(n = 300L)
  invisible(lapply(c("exponential", "lognormal", "loglogistic"), function(family) {
    fit <- simreg_quiet(simreg_survival_fit(data, family))
    draws <- simulate(fit, nsim = 3, seed = 52)
    expect_identical(nrow(draws), 3L * nrow(data))
    expect_true(all(is.finite(draws$time)) && all(draws$time > 0))
    expect_true(all(draws$status %in% c(0, 1)))
  }))
  cox <- simreg_quiet(simreg_survival_fit(data, "cox"))
  nsim <- 200L
  draws <- simulate(cox, nsim = nsim, seed = 53)
  expect_true(all(is.finite(draws$time)))
  expect_true(all(draws$time[draws$status == 1] %in% data$time[data$event == 1]))
  # P(event by the censoring time) of the rows whose fitted time is censored:
  # 1 - sum_k pi_k exp(-H0(c) exp(alpha_k + x beta_k)), H0 the fitted steps.
  parameters <- cox$params
  censored <- data$event == 0
  at <- data[censored, ]
  events <- sort(unique(data$time[data$event == 1]))
  baseline <- c(0, cumsum(exp(parameters$log_hazard[, 1L])))[findInterval(at$time, events) + 1L]
  second <- stats::plogis(parameters$gamma[2L, 1L] + parameters$gamma[2L, 2L] * at$z)
  survival <- vapply(1:2, function(k) {
    exp(-baseline * exp(parameters$alpha[k] + parameters$beta[1L, k] * at$x))
  }, numeric(nrow(at)))
  implied <- mean(1 - ((1 - second) * survival[, 1L] + second * survival[, 2L]))
  status <- matrix(draws$status, nrow(data))
  expect_lt(simreg_z(colMeans(status[censored, ]), implied), 5)
})

test_that("refitting draws of a Weibull mixture recovers its parameters", {
  data <- simreg_survival_data()
  fit <- simreg_survival_fit(data)
  draws <- simulate(fit, nsim = 4, seed = 54)
  z <- unlist(lapply(split(draws, draws$sim), function(drawn) {
    simulated <- data
    simulated$time <- drawn$time
    simulated$event <- drawn$status
    simreg_recovery(fit, simreg_quiet(simreg_survival_fit(simulated)))
  }))
  expect_gt(length(z), 4 * 7)
  expect_lt(max(abs(z)), 4.5)
})

# ---------------------------------------------------------------------------
# Several outcomes.

simreg_mvr_data <- function(n = 500L, seed = 11L) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    x <- stats::rnorm(n)
    noise <- matrix(stats::rnorm(2L * n), n) %*% chol(matrix(c(0.5, 0.3, 0.3, 0.8), 2L))
    data.frame(
      x = x,
      y = ifelse(class == 1L, 1 + 0.5 * x, -1.5 - 0.5 * x) + noise[, 1L],
      z = ifelse(class == 1L, 0.3 * x, 2.5 + 0.8 * x) + noise[, 2L],
      count = stats::rpois(n, exp(ifelse(class == 1L, 0.2 + 0.3 * x, 1.4 - 0.2 * x))),
      binary = stats::rbinom(n, 1, stats::plogis(ifelse(class == 1L, -1 + x, 1.5 - 0.5 * x))))
  })
}

simreg_mvr_fit <- function(data) {
  mixture_regression(list(y ~ x, count ~ x, binary ~ x), data, n_classes = 2,
                     family = c("gaussian", "poisson", "binomial"), n_starts = 3, seed = 1)
}

simreg_share <- function(fit) stats::plogis(coef(fit)[["membership.class_2.(Intercept)"]])

# The linear predictor of an outcome in class `k` at `x`.
simreg_eta <- function(fit, outcome, k, x, term = "x") {
  estimates <- coef(fit)
  estimates[[sprintf("%s.coefficient.class_%d.(Intercept)", outcome, k)]] +
    estimates[[sprintf("%s.coefficient.class_%d.%s", outcome, k, term)]] * x
}

test_that("several outcomes are drawn in one class per row, each from its family", {
  data <- simreg_mvr_data()
  fit <- simreg_mvr_fit(data)
  nsim <- 200L
  draws <- simulate(fit, nsim = nsim, seed = 61)
  expect_identical(names(draws), c("sim", "row", "y", "count", "binary", "true_class"))
  expect_identical(nrow(draws), nrow(data) * nsim)
  expect_seeded(fit, first_stack)
  share <- c(1 - simreg_share(fit), simreg_share(fit))
  mean_of <- list(y = function(k) simreg_eta(fit, "y", k, data$x),
                  count = function(k) exp(simreg_eta(fit, "count", k, data$x)),
                  binary = function(k) stats::plogis(simreg_eta(fit, "binary", k, data$x)))
  mixed <- function(value) mean(share[1L] * value(1L) + share[2L] * value(2L))
  column <- function(name) matrix(draws[[name]], nrow(data))
  z <- c(
    vapply(names(mean_of), function(name) {
      c(simreg_z(colMeans(column(name)), mixed(mean_of[[name]])),
        simreg_z(colMeans(column(name) * data$x), mixed(function(k) mean_of[[name]](k) * data$x)))
    }, numeric(2)),
    # The outcomes share the class and are independent given it.
    simreg_z(colMeans(column("y") * column("count")),
             mixed(function(k) mean_of$y(k) * mean_of$count(k))),
    simreg_z(colMeans(column("count") * column("binary")),
             mixed(function(k) mean_of$count(k) * mean_of$binary(k))),
    simreg_z(colMeans(column("true_class") == 2L), share[2L]))
  expect_lt(max(z), 5)
})

test_that("Gaussian outcomes with a residual covariance are drawn jointly", {
  data <- simreg_mvr_data()
  fit <- mixture_regression(list(y ~ x, z ~ x), data, n_classes = 2,
                            residual_covariance = "varying", n_starts = 3, seed = 1)
  nsim <- 200L
  draws <- simulate(fit, nsim = nsim, seed = 62)
  share <- c(1 - simreg_share(fit), simreg_share(fit))
  covariance <- fit$params$block$sigma
  y <- matrix(draws$y, nrow(data))
  z <- matrix(draws$z, nrow(data))
  implied <- function(moment) {
    mean(share[1L] * moment(1L) + share[2L] * moment(2L))
  }
  checks <- c(
    simreg_z(colMeans(y * z), implied(function(k) {
      simreg_eta(fit, "y", k, data$x) * simreg_eta(fit, "z", k, data$x) + covariance[[k]][1L, 2L]
    })),
    simreg_z(colMeans(y^2), implied(function(k) {
      simreg_eta(fit, "y", k, data$x)^2 + covariance[[k]][1L, 1L]
    })),
    simreg_z(colMeans(z^2), implied(function(k) {
      simreg_eta(fit, "z", k, data$x)^2 + covariance[[k]][2L, 2L]
    })))
  expect_lt(max(checks), 5)
  # The covariance is not zero in this fit, so the check has something to see.
  expect_gt(abs(covariance[[1L]][1L, 2L]), 0.1)
})

test_that("trajectories with random effects are drawn jointly within the person", {
  data <- withr::with_seed(12, {
    persons <- 200L
    class <- sample(1:2, persons, TRUE, c(0.65, 0.35))
    do.call(rbind, lapply(seq_len(persons), function(i) {
      time <- 0:3
      first <- class[[i]] == 1L
      effect <- stats::rnorm(3, sd = c(0.7, 0.3, 0.6))
      data.frame(
        id = i, time = time,
        a = (if (first) 2 + 0.6 * time else 5 - 0.4 * time) + effect[1] + effect[2] * time +
          stats::rnorm(4, sd = 0.5),
        b = (if (first) 1 + 0.1 * time else -1 + 0.7 * time) + effect[3] +
          stats::rnorm(4, sd = 0.6),
        count = stats::rpois(4, exp(if (first) 0.1 + 0.2 * time else 1 - 0.2 * time)))
    }))
  })
  fit <- simreg_quiet(mixture_regression(
    list(a ~ time, b ~ time, count ~ time), data, n_classes = 2,
    family = c("gaussian", "gaussian", "poisson"), id = "id", class_level = "group",
    random = list(a = ~ time, b = ~ 1), n_starts = 3, seed = 1))
  nsim <- 200L
  draws <- simulate(fit, nsim = nsim, seed = 63)
  expect_identical(nrow(draws), nrow(data) * nsim)
  # One class per person.
  classes <- matrix(draws$true_class, nrow(data))
  expect_true(all(vapply(split(classes[, 1L], data$id), function(own) {
    length(unique(own)) == 1L
  }, logical(1))))
  share <- c(1 - simreg_share(fit), simreg_share(fit))
  block <- fit$params$block
  a <- matrix(draws$a, nrow(data))
  b <- matrix(draws$b, nrow(data))
  count <- matrix(draws$count, nrow(data))
  # The stacked random effects are (a: intercept, a: time, b: intercept).
  z <- vapply(0:3, function(t) {
    rows <- data$time == t
    later <- data$time == 3
    design <- c(1, t)
    moments <- vapply(1:2, function(k) {
      g <- block$g[[k]]
      mean_a <- simreg_eta(fit, "a", k, t, "time")
      mean_b <- simreg_eta(fit, "b", k, t, "time")
      c(mean_a, mean_a^2 + drop(design %*% g[1:2, 1:2] %*% design) + block$sigma[[k]][1L, 1L],
        mean_b^2 + g[3L, 3L] + block$sigma[[k]][2L, 2L],
        mean_a * mean_b + drop(design %*% g[1:2, 3L]),
        # The same person at time 3: the random effects alone covary.
        mean_a * simreg_eta(fit, "a", k, 3, "time") +
          drop(design %*% g[1:2, 1:2] %*% c(1, 3)) + if (t == 3) block$sigma[[k]][1L, 1L] else 0,
        mean_a * exp(simreg_eta(fit, "count", k, t, "time")))
    }, numeric(6))
    implied <- drop(moments %*% share)
    c(simreg_z(colMeans(a[rows, ]), implied[1L]),
      simreg_z(colMeans(a[rows, ]^2), implied[2L]),
      simreg_z(colMeans(b[rows, ]^2), implied[3L]),
      simreg_z(colMeans(a[rows, ] * b[rows, ]), implied[4L]),
      simreg_z(colMeans(a[rows, ] * a[later, ]), implied[5L]),
      simreg_z(colMeans(a[rows, ] * count[rows, ]), implied[6L]))
  }, numeric(6))
  expect_lt(max(z), 5)
})

test_that("a row without an outcome has no draw of it", {
  data <- simreg_mvr_data(n = 300L)
  data$count[c(3, 50)] <- NA
  fit <- simreg_quiet(mixture_regression(
    list(y ~ x, count ~ x), data, n_classes = 2, family = c("gaussian", "poisson"),
    missing = "omit", n_starts = 3, seed = 1))
  draws <- simulate(fit, nsim = 2, seed = 64)
  expect_identical(which(is.na(draws$count[draws$sim == 1L])), c(3L, 50L))
  expect_false(anyNA(draws$y))
})

test_that("an outcome named as a returned column is refused", {
  data <- simreg_mvr_data(n = 300L)
  fit <- mixture_regression(list(row = y ~ x, count ~ x), data, n_classes = 2,
                            family = c("gaussian", "poisson"), n_starts = 3, seed = 1)
  expect_error(simulate(fit), class = "latents_bad_data")
})

test_that("refitting draws of a regression with several outcomes recovers its parameters", {
  data <- simreg_mvr_data()
  fit <- simreg_mvr_fit(data)
  draws <- simulate(fit, nsim = 4, seed = 65)
  z <- unlist(lapply(split(draws, draws$sim), function(drawn) {
    simulated <- data
    simulated[c("y", "count", "binary")] <- drawn[c("y", "count", "binary")]
    simreg_recovery(fit, simreg_quiet(simreg_mvr_fit(simulated)))
  }))
  expect_gt(length(z), 4 * 14)
  expect_lt(max(abs(z)), 4.5)
})

test_that("the families without a draw still refuse by class", {
  invisible(lapply(c("latents_fmm_two_level", "latents_sequential_growth"), function(class) {
    expect_error(simulate(structure(list(), class = class)),
                 class = "latents_unsupported_simulation")
  }))
})
