# simulate() for joint models of a trajectory and a time to an event,
# discrete-time and piecewise exponential survival mixtures, mixtures with a
# class variable per outcome (R/simulate-regressions.R), mixtures with random
# effects of clusters, transition models with random logits and two-level
# factor mixtures (R/simulate-multilevel.R).
#
# Here: the seed, the shape of the draws, what every draw must satisfy and
# the refusals by class. A summary of each draw taken within the classes it
# was drawn from (`true_class`) has the class's fitted parameter as its
# expectation; the mean over `nsim` draws is compared with it within 5
# standard errors (the standard deviation of the summaries over the square
# root of `nsim`). The marginal moments against closed forms and the refits
# of draws are in tests/equivalence/test-simulate-clusters-survival.R.

skip_on_cran()

sim3_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

# |mean of the per-draw summaries - implied| in standard errors.
sim3_z <- function(summaries, implied) {
  abs(mean(summaries) - implied) / (stats::sd(summaries) / sqrt(length(summaries)))
}

# What every method shares: the seed, the prefix of `nsim`, the caller's
# random stream and the refusals of `nsim` and `seed`.
sim3_expect_seeded <- function(fit, first) {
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

sim3_first_column <- function(draws) draws["sim_1"]
sim3_first_stack <- function(draws) draws[draws$sim == 1L, , drop = FALSE]

# One summary per draw of a stacked result.
sim3_by_draw <- function(draws, summary) {
  vapply(split(draws, draws$sim), summary, numeric(1))
}

# ---------------------------------------------------------------------------
# Joint models.

sim3_joint_rows <- function(seed = 3, n = 160) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n)
    slope <- stats::rnorm(n, sd = 0.3)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 12)[class] + intercept + (c(-0.2, -1.2)[class] + slope) * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long <- long[order(long$id, long$visit), , drop = FALSE]
    rownames(long) <- NULL
    long
  })
}

sim3_joint_fit <- function(data, family = "weibull") {
  sim3_quiet(mixture_regression(
    list(score = y ~ visit, event = Surv(years, died) ~ x), data = data, n_classes = 2,
    family = family, id = "id", class_level = "group", random = ~ 1 + visit, n_starts = 2,
    seed = 1))
}

test_that("a joint model draws the trajectory on its fitted rows and a time per person", {
  data <- sim3_joint_rows()
  fit <- sim3_joint_fit(data)
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 60, seed = 2)
  expect_named(draws, c("sim", "row", "score", "time", "status", "true_class"))
  expect_identical(nrow(draws), 60L * nrow(data))
  expect_identical(draws$row, rep(seq_len(nrow(data)), 60L))
  expect_true(all(draws$status %in% c(0, 1)))
  expect_true(all(draws$time > 0 & draws$time <= max(data$years)))
  # One class, time and event indicator per person and draw.
  person <- interaction(draws$sim, data$id[draws$row], drop = TRUE)
  constant <- function(values) all(tapply(values, person, function(v) length(unique(v))) == 1L)
  expect_true(constant(draws$time))
  expect_true(constant(draws$status))
  expect_true(constant(draws$true_class))
  # A person whose fitted time is censored keeps it as the censoring time.
  censored <- data$died[draws$row] == 0
  expect_true(all(draws$time[censored] <= data$years[draws$row][censored]))
  expect_true(all(draws$time[censored & draws$status == 0] ==
                    data$years[draws$row][censored & draws$status == 0]))
  # Within the class drawn, the outcome at the first visit has the class's
  # intercept as its mean and the time the class's Weibull distribution.
  estimates <- coef(fit)
  first_visit <- data$visit[draws$row] == 0
  invisible(lapply(1:2, function(k) {
    in_class <- draws$true_class == k
    intercept <- sim3_by_draw(draws[first_visit & in_class, ], function(d) mean(d$score))
    expect_lt(sim3_z(intercept, estimates[[sprintf("score:class_%d:(Intercept)", k)]]), 5)
    slope <- sim3_by_draw(draws[in_class, ], function(d) {
      stats::coef(stats::lm(d$score ~ data$visit[d$row]))[[2L]]
    })
    expect_lt(sim3_z(slope, estimates[[sprintf("score:class_%d:visit", k)]]), 5)
  }))
})

test_that("a joint Cox model draws fitted event times, or the censoring time", {
  data <- sim3_joint_rows()
  fit <- sim3_joint_fit(data, family = "cox")
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 5, seed = 2)
  expect_true(all(draws$time[draws$status == 1] %in% data$years[data$died == 1]))
  expect_true(all(draws$time %in% data$years))
})

sim3_discrete_rows <- function(seed = 11, n = 240, censored = 0.2) {
  withr::with_seed(seed, {
    class <- 1L + stats::rbinom(n, 1L, 0.45)
    x <- round(stats::rnorm(n), 2)
    intercept <- c(0, 2.5)[class] + stats::rnorm(n, sd = 0.7)
    growth <- c(0.5, 1.5)[class] + stats::rnorm(n, sd = 0.4)
    hazard <- stats::plogis(outer(c(1, 0)[class] + 0.5 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, function(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < censored, sample(3L, n, replace = TRUE), 4L)
    do.call(rbind, lapply(0:2, function(time) {
      data.frame(id = seq_len(n), time = time, x = x, period = pmin(first, last_seen),
                 event = as.integer(first <= last_seen),
                 y = intercept + growth * time +
                   stats::rnorm(n, sd = c(0.6, 0.7, 0.8)[time + 1L]))
    }))
  })
}

sim3_discrete_joint <- function(data, formulas = list(score = y ~ time,
                                                      event = Surv(period, event) ~ x)) {
  sim3_quiet(mixture_regression(
    formulas, data = data, n_classes = 2, family = "discrete_survival", id = "id",
    class_level = "group", random = ~ time, random_covariance = "equal",
    variance = stats::setNames("equal", names(formulas)[[1L]]), n_starts = 2, seed = 1))
}

test_that("a joint model with a discrete-time event draws the period of the event", {
  data <- sim3_discrete_rows()
  fit <- sim3_discrete_joint(data)
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 4)
  expect_identical(nrow(draws), 100L * nrow(data))
  expect_true(all(draws$time %in% 1:4))
  # The first period: every censoring period is at least 1, so its event has
  # the hazard of the class drawn, at the person's predictor.
  estimates <- coef(fit)
  persons <- data$time[draws$row] == 0
  invisible(lapply(1:2, function(k) {
    shift <- if (k == 1L) 0 else estimates[["event:class_2:(Intercept)"]]
    one <- draws[persons & draws$true_class == k, ]
    hazard <- stats::plogis(estimates[["event:period:1"]] + shift +
                              estimates[[sprintf("event:class_%d:x", k)]] * data$x[one$row])
    excess <- sim3_by_draw(cbind(one, hazard = hazard), function(d) {
      mean((d$time == 1 & d$status == 1) - d$hazard)
    })
    expect_lt(sim3_z(excess, 0), 5)
  }))
})

test_that("a joint model whose repeated outcome has a name of the draw's columns is refused", {
  data <- sim3_discrete_rows(n = 120)
  fit <- sim3_discrete_joint(data, list(time = y ~ time, event = Surv(period, event) ~ x))
  expect_error(simulate(fit), class = "latents_bad_data")
})

# ---------------------------------------------------------------------------
# Piecewise exponential and discrete-time survival mixtures.

sim3_piecewise_rows <- function(seed = 11, n = 500) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    second <- stats::rbinom(n, 1L, stats::plogis(-0.3 + z)) == 1L
    breaks <- c(2, 5, 10)
    hazard <- c(0.05, 0.12, 0.08, 0.2)
    target <- stats::rexp(n) / exp(ifelse(second, 1.5 + 0.8 * x, -0.4 * x))
    lower <- c(0, breaks)
    cumulative <- c(0, cumsum(hazard[-4L] * diff(lower)))
    interval <- findInterval(target, cumulative)
    time <- lower[interval] + (target - cumulative[interval]) / hazard[interval]
    censor <- stats::rexp(n, 1 / 25)
    data.frame(time = pmin(time, censor), event = as.numeric(time <= censor), x = x, z = z)
  })
}

test_that("a piecewise exponential mixture draws from its piecewise-linear cumulative hazard", {
  data <- sim3_piecewise_rows()
  breaks <- c(2, 5, 10)
  fit <- sim3_quiet(mixture_regression(
    Surv(time, event) ~ x, data, n_classes = 2, family = "piecewise_exponential",
    breaks = breaks, membership = ~ z, n_starts = 2, seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 3)
  expect_named(draws, c("sim", "row", "time", "status", "true_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  # The times are continuous: an event is not at a fitted event time.
  expect_lt(mean(draws$time[draws$status == 1] %in% data$time), 0.01)
  # Rows whose fitted time is censored have it as their censoring time `c`:
  # within the class drawn, the share of events is 1 - exp(-H0(c) exp(eta)).
  estimates <- coef(fit)
  hazard <- exp(estimates[sprintf("log_baseline:%d", 1:4)])
  cumulative <- function(time) {
    drop(vapply(seq_along(hazard), function(j) {
      pmax(pmin(time, c(breaks, Inf)[[j]]) - c(0, breaks)[[j]], 0)
    }, numeric(length(time))) %*% hazard)
  }
  kept <- draws[data$event[draws$row] == 0, ]
  invisible(lapply(1:2, function(k) {
    one <- kept[kept$true_class == k, ]
    shift <- if (k == 1L) 0 else estimates[["class_2:(Intercept)"]]
    eta <- shift + estimates[[sprintf("class_%d:x", k)]] * data$x[one$row]
    one$implied <- 1 - exp(-cumulative(data$time[one$row]) * exp(eta))
    expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d$status - d$implied)), 0), 5)
  }))
})

sim3_period_rows <- function(seed = 1, n = 500) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.8 * z))
    hazard <- stats::plogis(outer(c(-1.2, 1)[class] + 0.6 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, function(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < 0.2, sample(3L, n, replace = TRUE), 4L)
    data.frame(period = pmin(first, last_seen), event = as.integer(first <= last_seen),
               x = x, z = z)
  })
}

test_that("a discrete-time survival mixture draws a period and an event indicator per person", {
  data <- sim3_period_rows()
  fit <- sim3_quiet(mixture_regression(
    Surv(period, event) ~ x, data, n_classes = 2, family = "discrete_survival",
    membership = ~ z, n_starts = 2, seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 3)
  # One row per person, not per person-period row of the engine's fit.
  expect_named(draws, c("sim", "row", "time", "status", "true_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  expect_true(all(draws$time %in% 1:4))
  expect_true(all(draws$status %in% c(0, 1)))
  censored <- data$event[draws$row] == 0
  expect_true(all(draws$time[censored] <= data$period[draws$row][censored]))
  # Period 1: the hazard of the class drawn at the predictor. Over both classes,
  # since a class's first hazard can be estimated at zero.
  estimates <- coef(fit)
  draws$hazard <- stats::plogis(
    estimates[sprintf("coefficient.class_%d.period1", draws$true_class)] +
      estimates[sprintf("coefficient.class_%d.x", draws$true_class)] * data$x[draws$row])
  excess <- sim3_by_draw(draws, function(d) mean((d$time == 1 & d$status == 1) - d$hazard))
  expect_lt(sim3_z(excess, 0), 5)
  # A single class and a single period are drawn too.
  one_class <- sim3_quiet(mixture_regression(
    Surv(period, event) ~ x, data, n_classes = 1, family = "discrete_survival"))
  expect_identical(unique(simulate(one_class, seed = 1)$true_class), 1L)
  single <- transform(data, event = as.integer(period == 1 & event == 1), period = 1)
  one_period <- sim3_quiet(mixture_regression(
    Surv(period, event) ~ x, single, n_classes = 1, family = "discrete_survival"))
  drawn <- simulate(one_period, nsim = 200, seed = 1)
  expect_true(all(drawn$time == 1))
  expect_lt(sim3_z(sim3_by_draw(drawn, function(d) mean(d$status)), mean(single$event)), 5)
})

# ---------------------------------------------------------------------------
# A class variable per outcome.

test_that("a sequential-process mixture draws the pair of classes and both outcomes", {
  data <- withr::with_seed(3, {
    n <- 250
    a <- stats::rbinom(n, 1, 0.4)
    b <- stats::rbinom(n, 1, ifelse(a == 1, 0.8, 0.2))
    do.call(rbind, lapply(0:3, function(t) data.frame(
      id = seq_len(n), time = t,
      early = 3 * a + (0.2 + 0.8 * a) * t + stats::rnorm(n, sd = 0.7),
      late = -2 * b - 0.7 * b * t + stats::rnorm(n, sd = 0.8))))
  })
  fit <- sim3_quiet(mixture_regression(
    list(early = early ~ time, late = late ~ time), data, n_classes = c(2, 2), id = "id",
    class_level = "group", variance = "equal", n_starts = 4, seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 2)
  expect_named(draws, c("sim", "row", "early", "late", "true_early_class", "true_late_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  # The table of the pairs of classes is the fitted one.
  moves <- as.data.frame(get_results(fit, "transitions"))
  persons <- draws[data$time[draws$row] == 0, ]
  invisible(lapply(seq_len(nrow(moves)), function(r) {
    share <- sim3_by_draw(persons, function(d) {
      mean(d$true_early_class == moves$from[r] & d$true_late_class == moves$to[r])
    })
    expect_lt(sim3_z(share, moves$joint_probability[r]), 5)
  }))
  # Each process has its own class's trajectory.
  coefficients <- as.data.frame(fit)
  invisible(lapply(c("early", "late"), function(name) {
    lapply(1:2, function(k) {
      one <- persons[persons[[sprintf("true_%s_class", name)]] == k, ]
      intercept <- coefficients$estimate[coefficients$outcome == name &
                                           coefficients$class == k][[1L]]
      expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d[[name]])), intercept), 5)
    })
  }))
})

# ---------------------------------------------------------------------------
# Random effects of clusters.

sim3_cluster_rows <- function(n_clusters = 40L, size = 8L, seed = 11L) {
  withr::with_seed(seed, {
    cluster <- rep(seq_len(n_clusters), each = size)
    n <- length(cluster)
    w <- stats::rnorm(n_clusters)[cluster]
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < stats::plogis(-0.2 + 1.2 * stats::rnorm(n_clusters)[cluster]))
    data.frame(
      school = cluster, x = x, w = w,
      u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
      u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
      u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
      z = stats::rnorm(n, c(0, 2)[class]),
      y = c(0, 3)[class] + c(1, -0.5)[class] * x +
        0.8 * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n))
  })
}

test_that("a class model with a random class logit draws the fitted data's indicators", {
  data <- sim3_cluster_rows()
  items <- c("u1", "u2", "u3")
  fit <- sim3_quiet(multilpa(data, c(items, "z"), "school", n_profiles = 2,
                             categorical = items, profile_covariates = "x",
                             group_covariates = "w", random_membership = TRUE, n_starts = 2,
                             seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 2)
  expect_named(draws, c("sim", names(data), "true_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  # The design is kept and the indicators have the types of the data's.
  expect_equal(draws[draws$sim == 3L, c("school", "x", "w", "y")],
               data[c("school", "x", "w", "y")], ignore_attr = TRUE, tolerance = 0)
  expect_type(draws$u1, "integer")
  expect_true(all(draws$u1 %in% 0:1))
  expect_identical(attr(draws, "seed"), structure(2, kind = as.list(RNGkind())))
  # Within the class drawn: the response probabilities and the normal
  # indicator's mean and standard deviation.
  estimates <- coef(fit)
  invisible(lapply(1:2, function(k) {
    one <- draws[draws$true_class == k, ]
    lapply(items, function(item) {
      implied <- stats::plogis(estimates[[sprintf("response.%s.class_%d.1", item, k)]])
      expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d[[item]])), implied), 5)
    })
    expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d$z)),
                     estimates[[sprintf("mean.z.class_%d", k)]]), 5)
    expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d$z^2)),
                     estimates[[sprintf("mean.z.class_%d", k)]]^2 +
                       exp(2 * estimates[[sprintf("log_sd.z.class_%d", k)]])), 5)
  }))
  # The clusters share an effect: the shares of a class in the clusters
  # spread more than those of independent rows would.
  spread <- sim3_by_draw(draws, function(d) stats::var(tapply(d$true_class == 1L, d$school, mean)))
  overall <- mean(draws$true_class == 1L)
  expect_gt(mean(spread), 1.5 * overall * (1 - overall) / 8)
})

test_that("classes of clusters are drawn once per cluster", {
  data <- sim3_cluster_rows()
  fit <- sim3_quiet(multilca(data, c("u1", "u2", "u3"), "school", n_profiles = 2,
                             n_group_classes = 2, random_membership = TRUE, n_starts = 2,
                             seed = 1))
  draws <- simulate(fit, nsim = 3, seed = 2)
  expect_named(draws, c("sim", names(data), "true_class", "true_group_class"))
  per_cluster <- tapply(draws$true_group_class, list(draws$sim, draws$school),
                        function(v) length(unique(v)))
  expect_true(all(per_cluster == 1L))
  expect_true(all(draws$true_group_class %in% 1:2))
})

test_that("a regression with a random intercept of the clusters draws one column per draw", {
  data <- sim3_cluster_rows()
  fit <- sim3_quiet(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                       class_level = "observation", random = "intercept",
                                       n_starts = 2, seed = 1))
  sim3_expect_seeded(fit, sim3_first_column)
  draws <- as.matrix(simulate(fit, nsim = 200, seed = 3))
  expect_identical(dim(draws), c(nrow(data), 200L))
  # The mean of the mixture at each row's predictor; and two rows of a
  # cluster share the cluster's intercept: their covariance has its variance
  # (with the classes independent between rows, nothing else).
  estimates <- coef(fit)
  second <- stats::plogis(estimates[["membership.(Intercept).class_2"]])
  mean_of <- function(k) estimates[[sprintf("coefficient.(Intercept).class_%d", k)]] +
    estimates[[sprintf("coefficient.x.class_%d", k)]] * data$x
  implied <- (1 - second) * mean_of(1L) + second * mean_of(2L)
  expect_lt(sim3_z(colMeans(draws - implied), 0), 5)
  first <- match(unique(data$school), data$school)
  products <- colMeans((draws[first, ] - implied[first]) * (draws[first + 1L, ] - implied[first + 1L]))
  expect_lt(sim3_z(products, estimates[["random.intercept"]]^2), 5)
})

test_that("a latent class growth model with a random class logit draws every fitted row", {
  data <- withr::with_seed(5, {
    n_clusters <- 40L
    n <- n_clusters * 8L
    school <- rep(seq_len(n_clusters), each = 8L)
    class <- 1L + (stats::runif(n) < stats::plogis(-0.3 + 1.1 * stats::rnorm(n_clusters)[school]))
    do.call(rbind, lapply(0:3, function(t) data.frame(
      person = seq_len(n), school = school, time = t,
      binary = as.integer(stats::runif(n) < stats::plogis(c(-1.5, 0.5)[class] +
                                                            c(0.2, 0.7)[class] * t)))))
  })
  fit <- sim3_quiet(mixture_regression(
    binary ~ time, data, n_classes = 2, family = "binomial", id = "person",
    class_level = "group", cluster = "school", random_membership = TRUE, n_starts = 2,
    seed = 1))
  sim3_expect_seeded(fit, sim3_first_column)
  draws <- as.matrix(simulate(fit, nsim = 100, seed = 3))
  expect_identical(dim(draws), c(nrow(data), 100L))
  expect_true(all(draws %in% 0:1))
  # A person's rows share the person's class: with two classes of different
  # levels, the occasions of a person are positively correlated.
  first <- draws[data$time == 0, ]
  last <- draws[data$time == 3, ]
  expect_gt(mean(first * last) - mean(first) * mean(last), 0.01)
})

# ---------------------------------------------------------------------------
# Transition model with random logits.

test_that("a transition model with random logits draws the chains and the indicators", {
  data <- withr::with_seed(2, {
    n_clusters <- 30L
    size <- 8L
    n <- n_clusters * size
    cluster <- rep(seq_len(n_clusters), each = size)
    effect <- stats::rnorm(n_clusters, sd = 0.9)
    states <- matrix(NA_integer_, n, 3L)
    states[, 1L] <- 1L + (stats::runif(n) < 0.5)
    # A chain: each occasion's state needs the one before it.
    for (t in 2:3) {
      stay <- stats::plogis(1 + ifelse(states[, t - 1L] == 1L, 1, -1) * effect[cluster])
      states[, t] <- ifelse(stats::runif(n) < stay, states[, t - 1L], 3L - states[, t - 1L])
    }
    state <- as.vector(t(states))
    long <- data.frame(person = rep(seq_len(n), each = 3L),
                       school = rep(sprintf("s%02d", cluster), each = 3L),
                       wave = rep(1:3, n))
    long[paste0("y", 1:3)] <- lapply(1:3, function(item) {
      stats::rnorm(length(state), c(2.4, -2.4)[state])
    })
    long
  })
  fit <- sim3_quiet(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
                        cluster = "school", random_logits = "transition", n_starts = 2,
                        seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 4)
  expect_named(draws, c("sim", names(data), "true_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  expect_equal(draws[draws$sim == 2L, c("person", "school", "wave")],
               data[c("person", "school", "wave")], ignore_attr = TRUE, tolerance = 0)
  estimates <- coef(fit)
  # The first occasion has the initial probabilities; the indicators of a
  # row have its profile's mean.
  initial <- stats::plogis(estimates[["initial.profile_1.(Intercept)"]])
  expect_lt(sim3_z(sim3_by_draw(draws[draws$wave == 1, ], function(d) mean(d$true_class == 1L)),
                   initial), 5)
  invisible(lapply(1:2, function(k) {
    one <- draws[draws$true_class == k, ]
    expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d$y2)),
                     estimates[[sprintf("mean.y2.profile_%d", k)]]), 5)
  }))
})

# ---------------------------------------------------------------------------
# Two-level factor mixtures.

sim3_two_level_rows <- function(n_clusters = 60, size = 12, seed = 3) {
  withr::with_seed(seed, {
    cluster <- rep(seq_len(n_clusters), each = size)
    kind <- stats::rbinom(n_clusters, 1, 0.5)[cluster]
    share <- stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster]
    profile <- stats::rbinom(length(cluster), 1, share)
    factor <- stats::rnorm(length(cluster))
    level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
    noise <- function() stats::rnorm(length(cluster), sd = 0.5)
    answer <- function(x) stats::rbinom(length(cluster), 1, stats::plogis(x))
    data.frame(
      school = paste0("s", cluster),
      y1 = 3 * profile + level + 0.6 * factor + noise(),
      y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
      y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise(),
      u1 = answer(factor + 3 * profile - 1.5), u2 = answer(factor + 3 * profile - 1.5),
      u3 = answer(factor - 3 * profile + 1.5), u4 = answer(factor + 2 * kind - 1),
      u5 = answer(factor + 2 * kind - 1), u6 = answer(factor - 2 * kind + 1))
  })
}

test_that("a two-level factor mixture with a cluster factor draws its indicators", {
  data <- sim3_two_level_rows()
  y <- c("y1", "y2", "y3")
  fit <- sim3_quiet(fmm(data, y, n_profiles = 2, intercepts = "equal", cluster = "school",
                        n_starts = 4, seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 2)
  expect_named(draws, c("sim", "school", y, "true_class"))
  expect_identical(nrow(draws), 100L * nrow(data))
  expect_identical(draws$school[draws$sim == 1L], data$school)
  # Within the profile drawn, an indicator's mean is nu + lambda_b alpha_c
  # (the cluster factor has mean zero).
  parts <- .ftl_unpack(fit$spec, coef(fit))
  invisible(lapply(1:2, function(k) {
    one <- draws[draws$true_class == k, ]
    lapply(seq_along(y), function(d) {
      implied <- parts$nu[k, 1L, d] + parts$between[[d]] * parts$alpha[[k]]
      expect_lt(sim3_z(sim3_by_draw(one, function(draw) mean(draw[[y[[d]]]])), implied), 5)
    })
  }))
})

test_that("a two-level factor mixture with classes of clusters draws binary indicators as 0 and 1", {
  data <- sim3_two_level_rows()
  u <- paste0("u", 1:6)
  fit <- sim3_quiet(fmm(data, u, n_profiles = 2, categorical = u, cluster = "school",
                        n_group_classes = 2, n_starts = 8, seed = 1))
  sim3_expect_seeded(fit, sim3_first_stack)
  draws <- simulate(fit, nsim = 100, seed = 2)
  expect_named(draws, c("sim", "school", u, "true_class", "true_group_class"))
  expect_true(all(as.matrix(draws[u]) %in% 0:1))
  per_cluster <- tapply(draws$true_group_class, list(draws$sim, draws$school),
                        function(v) length(unique(v)))
  expect_true(all(per_cluster == 1L))
  # Within a profile and a class of clusters, the share of ones of an item
  # is the integral of its response function over the person's factor.
  parts <- .ftl_unpack(fit$spec, coef(fit))
  cells <- expand.grid(profile = 1:2, group = 1:2)
  invisible(lapply(seq_len(nrow(cells)), function(cell) {
    k <- cells$profile[cell]
    g <- cells$group[cell]
    one <- draws[draws$true_class == k & draws$true_group_class == g, ]
    implied <- stats::integrate(function(eta) {
      stats::plogis(parts$within[[4L]] * eta - parts$nu[k, g, 4L]) *
        stats::dnorm(eta, sd = sqrt(parts$psi[[k]]))
    }, -Inf, Inf)$value
    expect_lt(sim3_z(sim3_by_draw(one, function(d) mean(d$u4)), implied), 5)
  }))
})

# ---------------------------------------------------------------------------
# Fits without a generating process.

test_that("fits whose model is not the distribution of any data are refused with the reason", {
  data <- sim3_cluster_rows()
  person <- sim3_quiet(multilpa(data, c("z", "y"), "school", n_profiles = 2,
                                n_group_classes = 1, centering = "person", n_starts = 2,
                                seed = 1))
  refusal <- expect_error(simulate(person), class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "centred or scaled within persons", fixed = TRUE)
  noise <- sim3_quiet(lpa(data, c("z", "y"), n_profiles = 2, noise = TRUE, n_starts = 2,
                          seed = 1))
  refusal <- expect_error(simulate(noise), class = "latents_unsupported_simulation")
  expect_match(conditionMessage(refusal), "noise component is uniform over a region",
               fixed = TRUE)
})
