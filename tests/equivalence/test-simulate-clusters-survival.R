# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# simulate() for joint models of a trajectory and a time to an event, discrete-time and piecewise exponential
# survival mixtures, mixtures with a class variable per outcome, mixtures with random effects of clusters,
# transition models with random logits and two-level factor mixtures.
#
# As in test-simulate-regressions.R the draws are made inside the function with only nsim and seed as arguments,
# so the evidence is statistical. Three kinds:
#
# 1. Moments. Monte Carlo summaries of the simulated data against the moments (or cell probabilities) the fitted
#    model implies, written out here in base R from coef() and the fit's tables (dnorm-family functions and
#    stats::integrate() over the clusters' normal effects only). Tolerances are four standard errors of each
#    summary, from the implied variance (or a bound on it) of one independent unit's contribution and the number
#    of independent units and draws, fixed before any run. The independent unit of a model with effects of
#    clusters is the cluster. Summaries between two persons of a cluster (the product of their outcomes) are what
#    the clusters' effects add to the model: without the effect they would be the product of the means.
# 2. Refits by an established routine. A one-class piecewise exponential fit is a Poisson regression on the rows
#    split at the cut points, with the log of the time spent in an interval as offset (stats::glm()), and a one-class discrete-time fit a logistic
#    regression on the person-period rows (stats::glm()): their mean estimates over 100 draws return the
#    parameters the draws were made from.
# 3. Recovery. The model is refitted to three draws and every estimate is compared with the one the draw was
#    made from, in the refit's standard errors (tolerance 4, fixed before any run). The labels of the classes of
#    a refit are its own, and so is the sign of a cluster's effect: where a model's labels are not fixed by the
#    sizes of its classes, the generating values are written under each labelling and the refit is compared with
#    the nearest one in its standard errors, as test-two-level-factor-mixture-reference.R does.

seeds <- 1:3
simulations <- 200L
mc_reference <- "independent: moments implied by the fitted mixture, base R (Monte Carlo summary)"
recovery_reference <- "independent: recovery of the parameters the data were simulated from"

by_seed <- function(summaries) {
  do.call(rbind, lapply(seeds, \(s) cbind(data.frame(seed = s), summaries(s))))
}

with_seed_kept <- function(seed, code) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  code
}

# The integral of g(u) over a standard normal effect.
over_normal <- \(g) stats::integrate(\(u) g(u) * stats::dnorm(u), -10, 10, rel.tol = 1e-10, subdivisions = 400L)$value

# One declared comparison of Monte Carlo summaries (columns of `ours`, one row per seed) with implied values.
expect_moments <- function(ours, implied, tolerance, covers, label) {
  theirs <- cbind(data.frame(seed = seeds), as.data.frame(as.list(implied))[rep(1L, length(seeds)), , drop = FALSE])
  invisible(lapply(names(implied), \(name) {
    expect_reference(ours[c("seed", name)], theirs[c("seed", name)], reference = mc_reference, covers = covers,
                     quantity = sprintf("Monte Carlo summary: %s", label[[name]]), tolerance = tolerance[[name]],
                     key = "seed")
  }))
}

# The names of `values` with two labels exchanged.
exchange <- function(names, first, second) {
  gsub("\001", first, gsub(first, second, gsub(second, "\001", names, fixed = TRUE), fixed = TRUE), fixed = TRUE)
}

# Generating values under another labelling: `negate` change sign, then `rename` gives every name its new one.
relabel <- function(truth, negate = character(), rename = identity) {
  stopifnot(all(negate %in% names(truth)))
  truth[negate] <- -truth[negate]
  stats::setNames(truth, rename(names(truth)))
}

# The refit of one draw against the fit the draw was made from: (estimate - generating) / standard error, the
# generating values under the labelling of `labellings` (functions of them) nearest the refit.
expect_recovered <- function(fit, refit, seed, covers, label, labellings = list(identity)) {
  estimate <- coef(refit)
  error <- sqrt(diag(vcov(refit)))
  candidates <- lapply(labellings, \(labelling) labelling(coef(fit)))
  shared <- intersect(names(candidates[[1L]]), intersect(names(estimate), names(error)[is.finite(error)]))
  # Every generating parameter is compared: a refit without a standard error for one is a failure.
  expect_setequal(shared, names(candidates[[1L]]))
  distance <- vapply(candidates, \(truth) sum(((estimate[shared] - truth[shared]) / error[shared])^2), numeric(1))
  truth <- candidates[[which.min(distance)]]
  z <- (estimate[shared] - truth[shared]) / error[shared]
  expect_reference(z, stats::setNames(numeric(length(shared)), shared), reference = recovery_reference,
                   covers = covers,
                   quantity = sprintf("%s, draw of seed %d: refit estimate minus generating value, in standard errors",
                                      label, seed),
                   tolerance = 4, measure = "absolute",
                   note = "Four standard errors of the refit's estimate (its observed information), fixed before the run.")
}

# ---- joint model, Weibull ------------------------------------------------------------------------------------

joint_data <- function() {
  with_seed_kept(3, {
    n <- 300
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n)
    slope <- stats::rnorm(n, sd = 0.5)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class], scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, \(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years, died = as.numeric(event_time <= censoring),
                 y = c(10, 12)[class] + intercept + (c(-0.2, -1.2)[class] + slope) * visit + stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long <- long[order(long$id, long$visit), , drop = FALSE]
    rownames(long) <- NULL
    long
  })
}

joint_fit <- function(data) {
  quietly(mixture_regression(list(score = y ~ visit, event = Surv(years, died) ~ x), data = data, n_classes = 2,
                             family = "weibull", id = "id", class_level = "group", random = ~ 1 + visit,
                             random_covariance = "equal", n_starts = 2, seed = 1))
}

test_that("draws of a joint Weibull model have its trajectory moments, its share of events and their product", {
  data <- joint_data()
  fit <- joint_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  share <- c(1, 0) + c(-1, 1) * stats::plogis(at("membership:class_2:(Intercept)"))
  # Per class: the trajectory's mean and variance at a visit, and the Weibull distribution of the time.
  mean_at <- \(k, visit) at(sprintf("score:class_%d:(Intercept)", k)) + at(sprintf("score:class_%d:visit", k)) * visit
  variance_at <- \(k, visit) {
    prefix <- "random_cholesky.all.score:"
    lower <- matrix(c(exp(at(paste0(prefix, "(Intercept).score:(Intercept)"))),
                      at(paste0(prefix, "visit.score:(Intercept)")), 0,
                      exp(at(paste0(prefix, "visit.score:visit")))), 2L)
    design <- cbind(1, visit)
    rowSums((design %*% lower)^2) + exp(2 * at(sprintf("log_sigma.score.class_%d", k)))
  }
  event_by <- \(k, time, x) {
    location <- at(sprintf("event:class_%d:(Intercept)", k)) + at(sprintf("event:class_%d:x", k)) * x
    stats::pweibull(time, 1 / exp(at(sprintf("event:class_%d:log_scale", k))), exp(location))
  }
  visits <- 0:4
  first <- vapply(visits, \(v) sum(share * c(mean_at(1, v), mean_at(2, v))), numeric(1))
  second <- vapply(visits, \(v) sum(share * (c(mean_at(1, v), mean_at(2, v))^2 + c(variance_at(1, v), variance_at(2, v)))),
                   numeric(1))
  n_visit <- vapply(visits, \(v) sum(data$visit == v), numeric(1))
  # Persons whose fitted time is censored: the censoring time of their draws is that time.
  persons <- data[data$visit == 0 & data$died == 0, ]
  by_class <- vapply(1:2, \(k) event_by(k, persons$years, persons$x), numeric(nrow(persons)))
  event <- drop(by_class %*% share)
  product <- drop(by_class %*% (share * c(mean_at(1, 0), mean_at(2, 0))))
  product_second <- drop(by_class %*% (share * (c(mean_at(1, 0), mean_at(2, 0))^2 + c(variance_at(1, 0), variance_at(2, 0)))))
  draws <- nrow(persons) * simulations
  implied <- c(stats::setNames(first, sprintf("mean_visit_%d", visits)), events = mean(event),
               score_events = mean(product))
  tolerance <- c(stats::setNames(4 * sqrt((second - first^2) / (n_visit * simulations)), sprintf("mean_visit_%d", visits)),
                 events = 4 * sqrt(sum(event * (1 - event)) * simulations) / draws,
                 score_events = 4 * sqrt(sum(product_second - product^2) * simulations) / draws)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    visit <- data$visit[drawn$row]
    kept <- drawn[drawn$row %in% as.integer(rownames(persons)), ]
    cbind(as.data.frame(as.list(stats::setNames(as.vector(tapply(drawn$score, visit, mean)),
                                                sprintf("mean_visit_%d", visits)))),
          events = mean(kept$status), score_events = mean(kept$score * kept$status))
  })
  label <- c(stats::setNames(sprintf("mean of the repeated outcome at visit %d", visits), sprintf("mean_visit_%d", visits)),
             events = "share of events before the known censoring time",
             score_events = "mean product of the outcome at the first visit and the event indicator")
  expect_moments(ours, implied, tolerance, "simulate.latents_joint_survival()", label)
})

test_that("a joint Weibull model refitted to its draws returns the parameters they were drawn from", {
  data <- joint_data()
  fit <- joint_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    simulated <- data
    simulated$y[drawn$row] <- drawn$score
    simulated$years[drawn$row] <- drawn$time
    simulated$died[drawn$row] <- drawn$status
    expect_recovered(fit, joint_fit(simulated), s, "simulate.latents_joint_survival()", "joint Weibull model")
  }))
})

# ---- joint model, discrete time ------------------------------------------------------------------------------

discrete_joint_data <- function() {
  with_seed_kept(11, {
    n <- 400
    class <- 1L + stats::rbinom(n, 1L, 0.35)
    x <- round(stats::rnorm(n), 2)
    intercept <- c(0, 2.5)[class] + stats::rnorm(n, sd = 0.7)
    growth <- c(0.5, 1.5)[class] + stats::rnorm(n, sd = 0.4)
    hazard <- stats::plogis(outer(c(1, 0)[class] + 0.5 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, \(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < 0.2, sample(3L, n, replace = TRUE), 4L)
    do.call(rbind, lapply(0:2, \(time) {
      data.frame(id = seq_len(n), time = time, x = x, period = pmin(first, last_seen),
                 event = as.integer(first <= last_seen),
                 y = intercept + growth * time + stats::rnorm(n, sd = c(0.6, 0.7, 0.8)[time + 1L]))
    }))
  })
}

discrete_joint_fit <- function(data) {
  quietly(mixture_regression(list(score = y ~ time, event = Surv(period, event) ~ x), data = data, n_classes = 2,
                             family = "discrete_survival", id = "id", class_level = "group", random = ~ time,
                             random_covariance = "equal", variance = c(score = "equal"), n_starts = 2, seed = 1))
}

test_that("draws of a joint discrete-time model have its trajectory means and its period probabilities", {
  data <- discrete_joint_data()
  fit <- discrete_joint_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  share <- c(1, 0) + c(-1, 1) * stats::plogis(at("membership:class_2:(Intercept)"))
  mean_at <- \(k, time) at(sprintf("score:class_%d:(Intercept)", k)) + at(sprintf("score:class_%d:time", k)) * time
  prefix <- "random_cholesky.all.score:"
  lower <- matrix(c(exp(at(paste0(prefix, "(Intercept).score:(Intercept)"))), at(paste0(prefix, "time.score:(Intercept)")),
                    0, exp(at(paste0(prefix, "time.score:time")))), 2L)
  variance_at <- \(time) rowSums((cbind(1, time) %*% lower)^2) + exp(2 * at("log_sigma.score.all"))
  # The hazard of period j in class k at predictor x: plogis(tau_j + alpha_k + beta_k x), alpha_1 = 0.
  hazard <- \(k, period, x) {
    stats::plogis(unname(estimates[sprintf("event:period:%d", period)]) +
                    (if (k == 2L) at("event:class_2:(Intercept)") else 0) +
                    at(sprintf("event:class_%d:x", k)) * x)
  }
  persons <- data[data$time == 0, ]
  times <- 0:2
  first <- vapply(times, \(t) sum(share * c(mean_at(1, t), mean_at(2, t))), numeric(1))
  second <- vapply(times, \(t) sum(share * (c(mean_at(1, t), mean_at(2, t))^2 + variance_at(t))), numeric(1))
  # Every censoring period is at least 1, so an event in period 1 has the mixture's first hazard for every person.
  first_by <- vapply(1:2, \(k) hazard(k, 1L, persons$x), numeric(nrow(persons)))
  first_event <- drop(first_by %*% share)
  product <- drop(first_by %*% (share * c(mean_at(1, 0), mean_at(2, 0))))
  product_second <- drop(first_by %*% (share * (c(mean_at(1, 0), mean_at(2, 0))^2 + variance_at(0))))
  # Persons whose fitted period is censored at c: an event by c has probability 1 - prod_{j <= c} (1 - h_j).
  censored <- persons[persons$event == 0, ]
  event_by <- vapply(1:2, \(k) {
    1 - vapply(seq_len(nrow(censored)), \(i) {
      prod(1 - hazard(k, seq_len(censored$period[i]), censored$x[i]))
    }, numeric(1))
  }, numeric(nrow(censored)))
  event <- drop(event_by %*% share)
  n <- nrow(persons)
  implied <- c(stats::setNames(first, sprintf("mean_time_%d", times)), first_period = mean(first_event),
               score_first_period = mean(product), events = mean(event))
  tolerance <- c(stats::setNames(4 * sqrt((second - first^2) / (n * simulations)), sprintf("mean_time_%d", times)),
                 first_period = 4 * sqrt(sum(first_event * (1 - first_event)) * simulations) / (n * simulations),
                 score_first_period = 4 * sqrt(sum(product_second - product^2) * simulations) / (n * simulations),
                 events = 4 * sqrt(sum(event * (1 - event)) * simulations) / (nrow(censored) * simulations))
  censored_ids <- censored$id
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    time <- data$time[drawn$row]
    one <- drawn[time == 0, ]
    in_first <- one$time == 1 & one$status == 1
    kept <- one[data$id[one$row] %in% censored_ids, ]
    cbind(as.data.frame(as.list(stats::setNames(as.vector(tapply(drawn$score, time, mean)),
                                                sprintf("mean_time_%d", times)))),
          first_period = mean(in_first), score_first_period = mean(one$score * in_first), events = mean(kept$status))
  })
  label <- c(stats::setNames(sprintf("mean of the repeated outcome at time %d", times), sprintf("mean_time_%d", times)),
             first_period = "share of events in the first period",
             score_first_period = "mean product of the outcome at time 0 and an event in the first period",
             events = "share of events by the known censoring period")
  expect_moments(ours, implied, tolerance, "simulate.latents_joint_survival()", label)
})

test_that("a joint discrete-time model refitted to its draws returns the parameters they were drawn from", {
  data <- discrete_joint_data()
  fit <- discrete_joint_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    simulated <- data
    simulated$y[drawn$row] <- drawn$score
    simulated$period[drawn$row] <- drawn$time
    simulated$event[drawn$row] <- drawn$status
    expect_recovered(fit, discrete_joint_fit(simulated), s, "simulate.latents_joint_survival()",
                     "joint discrete-time model")
  }))
})

# ---- piecewise exponential mixture ---------------------------------------------------------------------------

piecewise_breaks <- c(2, 5, 10)

piecewise_data <- function() {
  with_seed_kept(11, {
    n <- 600
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    second <- stats::rbinom(n, 1L, stats::plogis(-1.2 + z)) == 1L
    hazard <- c(0.05, 0.12, 0.08, 0.2)
    target <- stats::rexp(n) / exp(ifelse(second, 1.5 + 0.8 * x, -0.4 * x))
    lower <- c(0, piecewise_breaks)
    cumulative <- c(0, cumsum(hazard[-4L] * diff(lower)))
    interval <- findInterval(target, cumulative)
    time <- lower[interval] + (target - cumulative[interval]) / hazard[interval]
    censor <- stats::rexp(n, 1 / 25)
    data.frame(time = pmin(time, censor), event = as.numeric(time <= censor), x = x, z = z)
  })
}

piecewise_fit <- function(data, n_classes = 2) {
  quietly(mixture_regression(Surv(time, event) ~ x, data, n_classes = n_classes, family = "piecewise_exponential",
                             breaks = piecewise_breaks, membership = if (n_classes > 1) ~ z else ~ 1, n_starts = 2,
                             seed = 1))
}

test_that("draws of a piecewise exponential mixture have its share of events and its restricted mean time", {
  data <- piecewise_data()
  fit <- piecewise_fit(data)
  estimates <- coef(fit)
  hazard <- exp(estimates[sprintf("log_baseline:%d", 1:4)])
  lower <- c(0, piecewise_breaks)
  upper <- c(piecewise_breaks, Inf)
  # The cumulative baseline hazard: the hazard of each interval times the time spent in it.
  cumulative <- \(times) vapply(times, \(time) sum(hazard * pmax(pmin(time, upper) - lower, 0)), numeric(1))
  at <- data[data$event == 0, ]
  survival <- \(rows, times) {
    second <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] + estimates[["membership:class_2:z"]] * rows$z)
    base <- cumulative(times)
    first_class <- exp(-base * exp(estimates[["class_1:x"]] * rows$x))
    second_class <- exp(-base * exp(estimates[["class_2:(Intercept)"]] + estimates[["class_2:x"]] * rows$x))
    (1 - second) * first_class + second * second_class
  }
  # With W = min(T, c): P(event) = 1 - S(c), E W = integral of S over (0, c), E W^2 = integral of 2 t S(t).
  event <- 1 - survival(at, at$time)
  # The survival function has a kink at every cut point: one integral per interval.
  moment <- \(power) vapply(seq_len(nrow(at)), \(row) {
    ends <- c(0, piecewise_breaks[piecewise_breaks < at$time[row]], at$time[row])
    sum(vapply(seq_len(length(ends) - 1L), \(piece) {
      stats::integrate(\(t) power * t^(power - 1) * survival(at[rep(row, length(t)), ], t), ends[[piece]],
                       ends[[piece + 1L]], rel.tol = 1e-8)$value
    }, numeric(1)))
  }, numeric(1))
  first <- moment(1)
  second <- moment(2)
  draws <- nrow(at) * simulations
  implied <- c(events = mean(event), time = mean(first))
  tolerance <- c(events = 4 * sqrt(sum(event * (1 - event)) * simulations) / draws,
                 time = 4 * sqrt(sum(second - first^2) * simulations) / draws)
  censored <- which(data$event == 0)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    kept <- drawn[drawn$row %in% censored, ]
    data.frame(events = mean(kept$status), time = mean(kept$time))
  })
  expect_moments(ours, implied, tolerance, "simulate.latents_survival_mixture()",
                 c(events = "piecewise exponential: share of events before the known censoring time",
                   time = "piecewise exponential: mean time restricted to the known censoring time"))
})

test_that("a Poisson regression on split rows refitted to draws of a one-class piecewise fit returns its parameters", {
  data <- piecewise_data()
  fit <- piecewise_fit(data, n_classes = 1)
  generating <- coef(fit)[c(sprintf("log_baseline:%d", 1:4), "class_1:x")]
  refits <- 100L
  lower <- c(0, piecewise_breaks)
  upper <- c(piecewise_breaks, Inf)
  drawn <- simulate(fit, nsim = refits, seed = 7)
  estimates <- vapply(split(drawn, drawn$sim), \(one) {
    # One row per person and interval entered: the time spent in it and whether the event fell in it.
    rows <- do.call(rbind, lapply(1:4, \(interval) {
      exposure <- pmin(one$time, upper[[interval]]) - lower[[interval]]
      data.frame(interval = interval, x = data$x, exposure = exposure,
                 event = as.numeric(one$status == 1 & one$time <= upper[[interval]] & exposure > 0))[exposure > 0, ]
    }))
    rows$interval <- factor(rows$interval, levels = 1:4)
    refit <- stats::glm(event ~ 0 + interval + x + offset(log(exposure)), family = stats::poisson(), data = rows)
    c(stats::coef(refit), diag(stats::vcov(refit)))
  }, numeric(10))
  # Four standard errors of the mean of the refits, from glm's own variances.
  tolerance <- 4 * sqrt(rowMeans(estimates[6:10, ]) / refits)
  parameter <- c(sprintf("log hazard of interval %d", 1:4), "x")
  invisible(lapply(seq_along(parameter), \(index) {
    expect_reference(unname(generating[[index]]), mean(estimates[index, ]), reference = "stats",
                     covers = "simulate.latents_survival_mixture()",
                     quantity = sprintf("piecewise exponential: generating %s against the mean glm estimate over 100 simulated data sets",
                                        parameter[[index]]),
                     tolerance = tolerance[[index]])
  }))
})

test_that("a piecewise exponential mixture refitted to its draws returns the parameters they were drawn from", {
  data <- piecewise_data()
  fit <- piecewise_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    simulated <- transform(data, time = drawn$time, event = drawn$status)
    expect_recovered(fit, piecewise_fit(simulated), s, "simulate.latents_survival_mixture()",
                     "piecewise exponential mixture")
  }))
})

# ---- discrete-time survival mixture --------------------------------------------------------------------------

period_data <- function() {
  with_seed_kept(1, {
    n <- 1500
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.9 + 0.8 * z))
    hazard <- stats::plogis(outer(c(-0.8, 1)[class] + 0.4 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, \(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < 0.2, sample(3L, n, replace = TRUE), 4L)
    data.frame(period = pmin(first, last_seen), event = as.integer(first <= last_seen), x = x, z = z)
  })
}

period_fit <- function(data, n_classes = 2) {
  quietly(mixture_regression(Surv(period, event) ~ x, data, n_classes = n_classes, family = "discrete_survival",
                             membership = if (n_classes > 1) ~ z else ~ 1, n_starts = 2, seed = 1))
}

test_that("draws of a discrete-time survival mixture have its period probabilities", {
  data <- period_data()
  fit <- period_fit(data)
  estimates <- coef(fit)
  second <- stats::plogis(estimates[["membership.class_2.(Intercept)"]] + estimates[["membership.class_2.z"]] * data$z)
  hazard <- \(k, period, x) {
    stats::plogis(estimates[[sprintf("coefficient.class_%d.period%d", k, period)]] +
                    estimates[[sprintf("coefficient.class_%d.x", k)]] * x)
  }
  mix <- \(value) (1 - second) * value(1L) + second * value(2L)
  # The period of the event, were there no censoring: P(T = j) = h_j prod_{i < j} (1 - h_i).
  event_in <- \(k, period) {
    survived <- Reduce(`*`, lapply(seq_len(period - 1L), \(j) 1 - hazard(k, j, data$x)), rep(1, nrow(data)))
    survived * hazard(k, period, data$x)
  }
  # Every censoring period is at least 1: an event in period 1 has this probability for every person.
  first_event <- mix(\(k) event_in(k, 1L))
  # Persons whose fitted period is censored at c: an event in period j <= c has probability P(T = j).
  censored <- which(data$event == 0)
  by_period <- vapply(1:4, \(j) mix(\(k) event_in(k, j)) * (data$period >= j), numeric(nrow(data)))[censored, ]
  event <- rowSums(by_period)
  n <- nrow(data)
  implied <- c(first_period = mean(first_event), events = mean(event),
               stats::setNames(colMeans(by_period[, 1:3]), sprintf("event_period_%d", 1:3)))
  tolerance <- c(first_period = 4 * sqrt(sum(first_event * (1 - first_event)) * simulations) / (n * simulations),
                 events = 4 * sqrt(sum(event * (1 - event)) * simulations) / (length(censored) * simulations),
                 stats::setNames(4 * sqrt(colSums(by_period[, 1:3] * (1 - by_period[, 1:3])) * simulations) /
                                   (length(censored) * simulations), sprintf("event_period_%d", 1:3)))
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    kept <- drawn[drawn$row %in% censored, ]
    cbind(data.frame(first_period = mean(drawn$time == 1 & drawn$status == 1), events = mean(kept$status)),
          as.data.frame(as.list(stats::setNames(vapply(1:3, \(j) mean(kept$time == j & kept$status == 1), numeric(1)),
                                                sprintf("event_period_%d", 1:3)))))
  })
  label <- c(first_period = "discrete time: share of events in the first period",
             events = "discrete time: share of events by the known censoring period",
             stats::setNames(sprintf("discrete time: share of events in period %d, censoring period known", 1:3),
                             sprintf("event_period_%d", 1:3)))
  expect_moments(ours, implied, tolerance, "simulate.latents_discrete_survival()", label)
})

test_that("a logistic regression on person-period rows refitted to draws of a one-class discrete-time fit returns its parameters", {
  data <- period_data()
  fit <- period_fit(data, n_classes = 1)
  generating <- coef(fit)[c(sprintf("coefficient.class_1.period%d", 1:4), "coefficient.class_1.x")]
  refits <- 100L
  drawn <- simulate(fit, nsim = refits, seed = 7)
  estimates <- vapply(split(drawn, drawn$sim), \(one) {
    person <- rep(seq_len(nrow(one)), one$time)
    period <- sequence(one$time)
    rows <- data.frame(period = factor(period, levels = 1:4), x = data$x[person],
                       event = as.integer(period == one$time[person] & one$status[person] == 1))
    refit <- stats::glm(event ~ 0 + period + x, family = stats::binomial(), data = rows)
    c(stats::coef(refit), diag(stats::vcov(refit)))
  }, numeric(10))
  tolerance <- 4 * sqrt(rowMeans(estimates[6:10, ]) / refits)
  parameter <- c(sprintf("logit of the hazard of period %d", 1:4), "x")
  invisible(lapply(seq_along(parameter), \(index) {
    expect_reference(unname(generating[[index]]), mean(estimates[index, ]), reference = "stats",
                     covers = "simulate.latents_discrete_survival()",
                     quantity = sprintf("discrete time: generating %s against the mean glm estimate over 100 simulated data sets",
                                        parameter[[index]]),
                     tolerance = tolerance[[index]])
  }))
})

test_that("a discrete-time survival mixture refitted to its draws returns the parameters they were drawn from", {
  data <- period_data()
  fit <- period_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    simulated <- transform(data, period = drawn$time, event = drawn$status)
    expect_recovered(fit, period_fit(simulated), s, "simulate.latents_discrete_survival()",
                     "discrete-time survival mixture")
  }))
})

# ---- a class variable per outcome ----------------------------------------------------------------------------

sequential_data <- function() {
  with_seed_kept(3, {
    n <- 400
    a <- stats::rbinom(n, 1, 0.35)
    b <- stats::rbinom(n, 1, ifelse(a == 1, 0.8, 0.15))
    do.call(rbind, lapply(0:3, \(t) data.frame(
      id = seq_len(n), time = t, early = 3 * a + (0.2 + 0.8 * a) * t + stats::rnorm(n, sd = 0.7),
      late = -2 * b - 0.7 * b * t + stats::rnorm(n, sd = 0.8))))
  })
}

sequential_fit <- function(data) {
  quietly(mixture_regression(list(early = early ~ time, late = late ~ time), data, n_classes = c(2, 2), id = "id",
                             class_level = "group", variance = "equal", n_starts = 4, seed = 1))
}

test_that("draws of a sequential-process mixture have each process's mean and the processes' cross moment", {
  data <- sequential_data()
  fit <- sequential_fit(data)
  coefficients <- as.data.frame(fit)
  residual <- as.data.frame(get_results(fit, "residual"))
  moves <- as.data.frame(get_results(fit, "transitions"))
  mean_of <- \(name, class, time) {
    beta <- coefficients$estimate[coefficients$outcome == name & coefficients$class == class]
    beta[[1L]] + beta[[2L]] * time
  }
  variance_of <- \(name) residual$estimate[residual$outcome == name]^2
  times <- 0:3
  # Over the pairs of classes: the two outcomes are independent given the pair.
  moment <- \(time, value) sum(vapply(seq_len(nrow(moves)), \(r) {
    moves$joint_probability[r] * value(mean_of("early", moves$from[r], time), mean_of("late", moves$to[r], time))
  }, numeric(1)))
  early <- vapply(times, \(t) moment(t, \(e, l) e), numeric(1))
  late <- vapply(times, \(t) moment(t, \(e, l) l), numeric(1))
  cross <- vapply(times, \(t) moment(t, \(e, l) e * l), numeric(1))
  early_second <- vapply(times, \(t) moment(t, \(e, l) e^2 + variance_of("early")), numeric(1))
  late_second <- vapply(times, \(t) moment(t, \(e, l) l^2 + variance_of("late")), numeric(1))
  cross_second <- vapply(times, \(t) moment(t, \(e, l) (e^2 + variance_of("early")) * (l^2 + variance_of("late"))),
                         numeric(1))
  n <- length(unique(data$id))
  names_of <- \(prefix) sprintf("%s_time_%d", prefix, times)
  implied <- c(stats::setNames(early, names_of("early")), stats::setNames(late, names_of("late")),
               stats::setNames(cross, names_of("product")))
  tolerance <- 4 * sqrt(c(stats::setNames(early_second - early^2, names_of("early")),
                          stats::setNames(late_second - late^2, names_of("late")),
                          stats::setNames(cross_second - cross^2, names_of("product"))) / (n * simulations))
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    time <- data$time[drawn$row]
    as.data.frame(as.list(c(stats::setNames(as.vector(tapply(drawn$early, time, mean)), names_of("early")),
                            stats::setNames(as.vector(tapply(drawn$late, time, mean)), names_of("late")),
                            stats::setNames(as.vector(tapply(drawn$early * drawn$late, time, mean)), names_of("product")))))
  })
  label <- c(stats::setNames(sprintf("mean of the first process at time %d", times), names_of("early")),
             stats::setNames(sprintf("mean of the second process at time %d", times), names_of("late")),
             stats::setNames(sprintf("mean product of the two processes at time %d", times), names_of("product")))
  expect_moments(ours, implied, tolerance, "simulate.latents_sequential_growth()", label)
})

test_that("a sequential-process mixture refitted to its draws returns the parameters they were drawn from", {
  data <- sequential_data()
  fit <- sequential_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    simulated <- data
    simulated$early[drawn$row] <- drawn$early
    simulated$late[drawn$row] <- drawn$late
    expect_recovered(fit, sequential_fit(simulated), s, "simulate.latents_sequential_growth()",
                     "sequential-process mixture")
  }))
})

# ---- class model with a random class logit -------------------------------------------------------------------

cluster_data <- function(n_clusters = 80L, size = 10L) {
  with_seed_kept(11, {
    cluster <- rep(seq_len(n_clusters), each = size)
    n <- length(cluster)
    w <- stats::rnorm(n_clusters)[cluster]
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < stats::plogis(-0.9 + 1.2 * stats::rnorm(n_clusters)[cluster]))
    data.frame(school = cluster, x = x, w = w,
               u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
               u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
               u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
               z = stats::rnorm(n, c(0, 2)[class]),
               y = c(0, 3)[class] + c(1, -0.5)[class] * x + 0.8 * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n))
  })
}

profile_fit <- function(data) {
  quietly(multilpa(data, c("u1", "u2", "u3", "z"), "school", n_profiles = 2, categorical = c("u1", "u2", "u3"),
                   profile_covariates = "x", group_covariates = "w", random_membership = TRUE, n_starts = 2, seed = 1))
}

test_that("draws of a class model with a random class logit have its item shares and its within-cluster products", {
  data <- cluster_data()
  fit <- profile_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  # The second class is the reference: P(class 1 | u) = plogis(gamma + a x + lambda (u + b w)).
  first_given <- \(u, row) stats::plogis(at("membership.(Intercept).class_1") + at("membership.x.class_1") * data$x[row] +
                                           at("random.membership.class_1") * (u + at("random.membership.w") * data$w[row]))
  items <- c("u1", "u2", "u3")
  probability <- vapply(items, \(item) stats::plogis(c(at(sprintf("response.%s.class_1.1", item)),
                                                       at(sprintf("response.%s.class_2.1", item)))), numeric(2))
  z_mean <- c(at("mean.z.class_1"), at("mean.z.class_2"))
  z_variance <- exp(2 * c(at("log_sd.z.class_1"), at("log_sd.z.class_2")))
  rows <- seq_len(nrow(data))
  first_share <- vapply(rows, \(row) over_normal(\(u) first_given(u, row)), numeric(1))
  item_share <- vapply(items, \(item) mean(first_share * probability[1L, item] + (1 - first_share) * probability[2L, item]),
                       numeric(1))
  z_first <- mean(first_share * z_mean[[1L]] + (1 - first_share) * z_mean[[2L]])
  z_second <- mean(first_share * (z_mean[[1L]]^2 + z_variance[[1L]]) + (1 - first_share) * (z_mean[[2L]]^2 + z_variance[[2L]]))
  # The first two rows of every cluster: given the cluster's effect they are independent.
  one <- match(unique(data$school), data$school)
  two <- one + 1L
  pair <- \(value) mean(vapply(seq_along(one), \(j) {
    over_normal(\(u) {
      first <- first_given(u, one[[j]])
      second <- first_given(u, two[[j]])
      (first * value[[1L]] + (1 - first) * value[[2L]]) * (second * value[[1L]] + (1 - second) * value[[2L]])
    })
  }, numeric(1)))
  u1_pair <- pair(probability[, "u1"])
  z_pair <- pair(z_mean)
  z_pair_second <- pair(z_mean^2 + z_variance)
  n_clusters <- length(one)
  implied <- c(item_share, z = z_first, u1_pair = u1_pair, z_pair = z_pair)
  # The cluster is the independent unit: a cluster's mean of an item lies in [0, 1] (variance at most 1/4), its
  # mean of z has at most the variance of one z, and a pair's product is one value per cluster.
  tolerance <- c(stats::setNames(rep(4 * sqrt(0.25 / (n_clusters * simulations)), 3L), items),
                 z = 4 * sqrt((z_second - z_first^2) / (n_clusters * simulations)),
                 u1_pair = 4 * sqrt(u1_pair * (1 - u1_pair) / (n_clusters * simulations)),
                 z_pair = 4 * sqrt((z_pair_second - z_pair^2) / (n_clusters * simulations)))
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    first <- drawn[rep(one, simulations) + rep((seq_len(simulations) - 1L) * nrow(data), each = n_clusters), ]
    second <- drawn[rep(two, simulations) + rep((seq_len(simulations) - 1L) * nrow(data), each = n_clusters), ]
    data.frame(u1 = mean(drawn$u1), u2 = mean(drawn$u2), u3 = mean(drawn$u3), z = mean(drawn$z),
               u1_pair = mean(first$u1 * second$u1), z_pair = mean(first$z * second$z))
  })
  label <- c(u1 = "share of the first item", u2 = "share of the second item", u3 = "share of the third item",
             z = "mean of the normal indicator",
             u1_pair = "mean product of the first item between two rows of a cluster",
             z_pair = "mean product of the normal indicator between two rows of a cluster")
  expect_moments(ours, implied, tolerance, "simulate.latents_multilevel_random()", label)
})

# The logit of class 1 is gamma + a x + lambda (u + b w), u a standard normal effect of the cluster: lambda and b
# with both signs changed give the same model, and the classes exchanged give the logit with its sign changed.
profile_labellings <- local({
  logit <- c("membership.(Intercept).class_1", "membership.x.class_1")
  measurement <- \(names) ifelse(grepl("^(membership|random)\\.", names), names, exchange(names, "class_1", "class_2"))
  list(identity,
       \(truth) relabel(truth, c("random.membership.class_1", "random.membership.w")),
       \(truth) relabel(truth, c(logit, "random.membership.class_1"), measurement),
       \(truth) relabel(truth, c(logit, "random.membership.w"), measurement))
})

test_that("a class model with a random class logit refitted to its draws returns its parameters", {
  data <- cluster_data()
  fit <- profile_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    expect_recovered(fit, profile_fit(drawn[names(data)]), s, "simulate.latents_multilevel_random()",
                     "class model with a random class logit", labellings = profile_labellings)
  }))
})

# ---- regression with random effects of the clusters ----------------------------------------------------------

regression_fit <- function(data) {
  quietly(mixture_regression(y ~ x, data, n_classes = 2, id = "school", class_level = "observation",
                             random = "intercept", random_membership = TRUE, n_starts = 2, seed = 1))
}

test_that("draws of a regression with random effects of the clusters have its mean and its within-cluster product", {
  data <- cluster_data(n_clusters = 60L)
  fit <- regression_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  # The first class is the reference: P(class 2 | u) = plogis(gamma + lambda u).
  second_given <- \(u) stats::plogis(at("membership.(Intercept).class_2") + at("random.membership.class_2") * u)
  mean_of <- \(k, row) at(sprintf("coefficient.(Intercept).class_%d", k)) + at(sprintf("coefficient.x.class_%d", k)) * data$x[row]
  tau2 <- at("random.intercept")^2
  variance <- exp(2 * c(at("log_sd.class_1"), at("log_sd.class_2"))) + tau2
  second_share <- over_normal(second_given)
  rows <- seq_len(nrow(data))
  first <- (1 - second_share) * mean_of(1L, rows) + second_share * mean_of(2L, rows)
  moment <- \(power) {
    by_class <- vapply(1:2, \(k) {
      mu <- mean_of(k, rows)
      if (power == 2L) mu^2 + variance[[k]] else mu^4 + 6 * mu^2 * variance[[k]] + 3 * variance[[k]]^2
    }, numeric(nrow(data)))
    (1 - second_share) * by_class[, 1L] + second_share * by_class[, 2L]
  }
  second <- moment(2L)
  fourth <- moment(4L)
  one <- match(unique(data$school), data$school)
  two <- one + 1L
  # Two rows of a cluster share the class logit's effect and the intercept's: the product of their conditional
  # means, integrated over the first, plus the intercept's variance.
  pair <- mean(vapply(seq_along(one), \(j) {
    over_normal(\(u) {
      share <- second_given(u)
      ((1 - share) * mean_of(1L, one[[j]]) + share * mean_of(2L, one[[j]])) *
        ((1 - share) * mean_of(1L, two[[j]]) + share * mean_of(2L, two[[j]]))
    })
  }, numeric(1))) + tau2
  n_clusters <- length(one)
  implied <- c(mean = mean(first), pair = pair)
  # A cluster's mean has at most the variance of one row; a product's second moment is at most the root of the
  # product of the two rows' fourth moments (Cauchy-Schwarz).
  tolerance <- c(mean = 4 * sqrt(mean(second - first^2) / (n_clusters * simulations)),
                 pair = 4 * sqrt(mean(sqrt(fourth[one] * fourth[two])) / (n_clusters * simulations)))
  ours <- by_seed(\(s) {
    outcomes <- as.matrix(simulate(fit, nsim = simulations, seed = s))
    data.frame(mean = mean(outcomes), pair = mean(outcomes[one, ] * outcomes[two, ]))
  })
  expect_moments(ours, implied, tolerance, "simulate.latents_multilevel_random()",
                 c(mean = "regression with cluster effects: mean outcome",
                   pair = "regression with cluster effects: mean product of the outcome between two rows of a cluster"))
})

test_that("a regression with a random intercept of the clusters refitted to its draws returns its parameters", {
  data <- cluster_data(n_clusters = 60L)
  refit <- \(data) quietly(mixture_regression(y ~ x, data, n_classes = 2, id = "school", class_level = "observation",
                                              random = "intercept", n_starts = 2, seed = 1))
  fit <- refit(data)
  invisible(lapply(seeds, \(s) {
    simulated <- transform(data, y = simulate(fit, seed = s)$sim_1)
    expect_recovered(fit, refit(simulated), s, "simulate.latents_multilevel_random()",
                     "regression with a random intercept of the clusters")
  }))
})

# ---- latent class growth model with a random class logit -----------------------------------------------------

growth_cluster_data <- function() {
  with_seed_kept(5, {
    n_clusters <- 60L
    n <- n_clusters * 8L
    school <- rep(seq_len(n_clusters), each = 8L)
    class <- 1L + (stats::runif(n) < stats::plogis(-0.9 + 1.1 * stats::rnorm(n_clusters)[school]))
    do.call(rbind, lapply(0:3, \(t) data.frame(
      person = seq_len(n), school = school, time = t,
      binary = as.integer(stats::runif(n) < stats::plogis(c(-1.5, 0.5)[class] + c(0.2, 0.7)[class] * t)))))
  })
}

growth_cluster_fit <- function(data) {
  quietly(mixture_regression(binary ~ time, data, n_classes = 2, family = "binomial", id = "person",
                             class_level = "group", cluster = "school", random_membership = TRUE, n_starts = 2,
                             seed = 1))
}

test_that("draws of a latent class growth model with a random class logit have its shares and its products", {
  data <- growth_cluster_data()
  fit <- growth_cluster_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  second_given <- \(u) stats::plogis(at("membership.(Intercept).class_2") + at("random.membership.class_2") * u)
  probability <- \(k, time) stats::plogis(at(sprintf("trajectory.coefficient.class_%d.(Intercept)", k)) +
                                            at(sprintf("trajectory.coefficient.class_%d.time", k)) * time)
  second_share <- over_normal(second_given)
  times <- 0:3
  share <- vapply(times, \(t) (1 - second_share) * probability(1L, t) + second_share * probability(2L, t), numeric(1))
  # A person's occasions share the person's class; two persons of a cluster share the cluster's effect.
  within_person <- (1 - second_share) * probability(1L, 0) * probability(1L, 3) +
    second_share * probability(2L, 0) * probability(2L, 3)
  between_persons <- over_normal(\(u) ((1 - second_given(u)) * probability(1L, 0) + second_given(u) * probability(2L, 0))^2)
  n_clusters <- length(unique(data$school))
  implied <- c(stats::setNames(share, sprintf("share_time_%d", times)), within_person = within_person,
               between_persons = between_persons)
  # The cluster is the independent unit, and every summary of a cluster lies in [0, 1].
  tolerance <- stats::setNames(rep(4 * sqrt(0.25 / (n_clusters * simulations)), length(implied)), names(implied))
  start <- data[data$time == 0, ]
  one <- match(unique(start$school), start$school)
  ours <- by_seed(\(s) {
    outcomes <- as.matrix(simulate(fit, nsim = simulations, seed = s))
    first <- outcomes[data$time == 0, ]
    last <- outcomes[data$time == 3, ]
    cbind(as.data.frame(as.list(stats::setNames(vapply(times, \(t) mean(outcomes[data$time == t, ]), numeric(1)),
                                                sprintf("share_time_%d", times)))),
          within_person = mean(first * last), between_persons = mean(first[one, ] * first[one + 1L, ]))
  })
  label <- c(stats::setNames(sprintf("growth with a cluster effect: share of ones at time %d", times),
                             sprintf("share_time_%d", times)),
             within_person = "growth with a cluster effect: mean product of a person's first and last occasion",
             between_persons = "growth with a cluster effect: mean product of the first occasion between two persons of a cluster")
  expect_moments(ours, implied, tolerance, "simulate.latents_multilevel_random()", label)
})

test_that("a latent class growth model with a random class logit refitted to its draws returns its parameters", {
  data <- growth_cluster_data()
  fit <- growth_cluster_fit(data)
  invisible(lapply(seeds, \(s) {
    simulated <- transform(data, binary = simulate(fit, seed = s)$sim_1)
    expect_recovered(fit, growth_cluster_fit(simulated), s, "simulate.latents_multilevel_random()",
                     "latent class growth model with a random class logit")
  }))
})

# ---- transition model with random logits ---------------------------------------------------------------------

transition_data <- function() {
  with_seed_kept(2, {
    n_clusters <- 50L
    size <- 10L
    n <- n_clusters * size
    cluster <- rep(seq_len(n_clusters), each = size)
    effect <- stats::rnorm(n_clusters, sd = 0.9)
    states <- matrix(NA_integer_, n, 3L)
    states[, 1L] <- 1L + (stats::runif(n) < 0.4)
    # A chain: each occasion's state needs the one before it.
    for (t in 2:3) {
      stay <- stats::plogis(1 + ifelse(states[, t - 1L] == 1L, 1, -1) * effect[cluster])
      states[, t] <- ifelse(stats::runif(n) < stay, states[, t - 1L], 3L - states[, t - 1L])
    }
    state <- as.vector(t(states))
    long <- data.frame(person = rep(seq_len(n), each = 3L), school = rep(sprintf("s%02d", cluster), each = 3L),
                       wave = rep(1:3, n))
    long[paste0("y", 1:3)] <- lapply(1:3, \(item) stats::rnorm(length(state), c(2.4, -2.4)[state]))
    long
  })
}

transition_fit <- function(data) {
  quietly(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave", cluster = "school",
              random_logits = "transition", n_starts = 2, seed = 1))
}

test_that("draws of a transition model with random logits have its occasion means and its within-cluster product", {
  data <- transition_data()
  fit <- transition_fit(data)
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  initial <- stats::plogis(at("initial.profile_1.(Intercept)"))
  # Given the cluster's effect z: the probabilities of leaving each profile, and of profile 1 at each occasion.
  leave_first <- \(z) stats::plogis(at("transition.profile_1->profile_2.(Intercept)") +
                                      at("loading.transition.profile_1->profile_2.effect_1") * z)
  leave_second <- \(z) stats::plogis(at("transition.profile_2->profile_1.(Intercept)") +
                                       at("loading.transition.profile_2->profile_1.effect_1") * z)
  step <- \(before, z) before * (1 - leave_first(z)) + (1 - before) * leave_second(z)
  first_at <- \(wave, z) Reduce(\(before, t) step(before, z), seq_len(wave - 1L), rep(initial, length(z)))
  mu <- c(at("mean.y1.profile_1"), at("mean.y1.profile_2"))
  variance <- exp(2 * c(at("log_sd.y1.profile_1"), at("log_sd.y1.profile_2")))
  waves <- 1:3
  moment <- \(wave, value) over_normal(\(z) first_at(wave, z) * value[[1L]] + (1 - first_at(wave, z)) * value[[2L]])
  first <- vapply(waves, \(w) moment(w, mu), numeric(1))
  second <- vapply(waves, \(w) moment(w, mu^2 + variance), numeric(1))
  occupancy <- vapply(waves, \(w) moment(w, c(1, 0)), numeric(1))
  # Two persons of a cluster at the last occasion: independent given the cluster's effect.
  given <- \(z, value) first_at(3L, z) * value[[1L]] + (1 - first_at(3L, z)) * value[[2L]]
  pair <- over_normal(\(z) given(z, mu)^2)
  pair_second <- over_normal(\(z) given(z, mu^2 + variance)^2)
  n_clusters <- length(unique(data$school))
  names_of <- \(prefix) sprintf("%s_wave_%d", prefix, waves)
  implied <- c(stats::setNames(first, names_of("mean")), stats::setNames(occupancy, names_of("profile")), pair = pair)
  tolerance <- c(stats::setNames(4 * sqrt((second - first^2) / (n_clusters * simulations)), names_of("mean")),
                 stats::setNames(rep(4 * sqrt(0.25 / (n_clusters * simulations)), 3L), names_of("profile")),
                 pair = 4 * sqrt((pair_second - pair^2) / (n_clusters * simulations)))
  last <- which(data$wave == 3)
  one <- last[match(unique(data$school[last]), data$school[last])]
  two <- one + 3L
  stopifnot(data$school[one] == data$school[two], data$person[one] != data$person[two], data$wave[two] == 3)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    offset <- rep((seq_len(simulations) - 1L) * nrow(data), each = n_clusters)
    cbind(as.data.frame(as.list(c(stats::setNames(as.vector(tapply(drawn$y1, drawn$wave, mean)), names_of("mean")),
                                  stats::setNames(as.vector(tapply(drawn$true_class == 1L, drawn$wave, mean)),
                                                  names_of("profile"))))),
          pair = mean(drawn$y1[rep(one, simulations) + offset] * drawn$y1[rep(two, simulations) + offset]))
  })
  label <- c(stats::setNames(sprintf("mean of the first indicator at occasion %d", waves), names_of("mean")),
             stats::setNames(sprintf("share of the first profile at occasion %d", waves), names_of("profile")),
             pair = "mean product of the first indicator at the last occasion between two persons of a cluster")
  expect_moments(ours, implied, tolerance, "simulate.multilpa_random_lta()", label)
})

# The cluster's effect with its sign changed changes the sign of both loadings; the profiles exchanged exchange
# the two transitions and change the sign of the initial logit.
transition_labellings <- local({
  loadings <- c("loading.transition.profile_1->profile_2.effect_1", "loading.transition.profile_2->profile_1.effect_1")
  initial <- "initial.profile_1.(Intercept)"
  profiles <- \(names) ifelse(names == initial, names, exchange(names, "profile_1", "profile_2"))
  list(identity, \(truth) relabel(truth, loadings), \(truth) relabel(truth, initial, profiles),
       \(truth) relabel(truth, c(initial, loadings), profiles))
})

test_that("a transition model with random logits refitted to its draws returns its parameters", {
  data <- transition_data()
  fit <- transition_fit(data)
  invisible(lapply(seeds, \(s) {
    drawn <- simulate(fit, seed = s)
    expect_recovered(fit, transition_fit(drawn[names(data)]), s, "simulate.multilpa_random_lta()",
                     "transition model with random logits", labellings = transition_labellings)
  }))
})

# ---- two-level factor mixtures -------------------------------------------------------------------------------

two_level_data <- function() {
  with_seed_kept(3, {
    n_clusters <- 80L
    cluster <- rep(seq_len(n_clusters), each = 12L)
    kind <- stats::rbinom(n_clusters, 1, 0.3)[cluster]
    share <- stats::plogis(stats::rnorm(n_clusters, -0.9, 1.3))[cluster]
    profile <- stats::rbinom(length(cluster), 1, share)
    factor <- stats::rnorm(length(cluster))
    level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
    noise <- \() stats::rnorm(length(cluster), sd = 0.5)
    answer <- \(x) stats::rbinom(length(cluster), 1, stats::plogis(x))
    data.frame(school = paste0("s", cluster),
               y1 = 3 * profile + level + 0.6 * factor + noise(), y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
               y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise(),
               u1 = answer(factor + 3 * profile - 1.5), u2 = answer(factor + 3 * profile - 1.5),
               u3 = answer(factor - 3 * profile + 1.5), u4 = answer(factor + 2 * kind - 1),
               u5 = answer(factor + 2 * kind - 1), u6 = answer(factor - 2 * kind + 1))
  })
}

continuous <- c("y1", "y2", "y3")
binary <- paste0("u", 1:6)
cluster_factor_fit <- function(data) {
  quietly(fmm(data, continuous, n_profiles = 2, intercepts = "equal", cluster = "school", n_starts = 4, seed = 1))
}
cluster_classes_fit <- function(data) {
  quietly(fmm(data, binary, n_profiles = 2, categorical = binary, cluster = "school", n_group_classes = 2,
              n_starts = 8, seed = 1))
}

test_that("draws of a two-level factor mixture with a cluster factor have its means and its products", {
  data <- two_level_data()
  fit <- cluster_factor_fit(data)
  # The parameters by name, read by the reference code of the two-level factor mixture.
  parameters <- fmr_two_level_parameters(coef(fit), continuous, 2L, 1L)
  prior <- \(u) stats::plogis(parameters$logit[[2L]] + parameters$slope[[2L]] * u)
  centre <- vapply(1:2, \(k) parameters$nu[k, 1L, ] + parameters$between * parameters$alpha[[k]], numeric(3))
  second_share <- over_normal(prior)
  share <- c(1 - second_share, second_share)
  tau2 <- parameters$sd^2
  total <- vapply(1:2, \(k) parameters$between^2 * tau2 + parameters$within^2 * parameters$psi[[k]] + parameters$theta,
                  numeric(3))
  first <- drop(centre %*% share)
  second <- drop((centre^2 + total) %*% share)
  fourth <- drop((centre^4 + 6 * centre^2 * total + 3 * total^2) %*% share)
  # Two indicators of a person share the profile, the person's factor and the cluster's.
  within_person <- sum(share * (centre[1L, ] * centre[2L, ] + parameters$within[[1L]] * parameters$within[[2L]] * parameters$psi)) +
    parameters$between[[1L]] * parameters$between[[2L]] * tau2
  # One indicator of two persons of a cluster: the logit effect (through the profiles) and the cluster's factor.
  between_persons <- over_normal(\(u) ((1 - prior(u)) * centre[1L, 1L] + prior(u) * centre[1L, 2L])^2) +
    parameters$between[[1L]]^2 * tau2
  n_clusters <- length(unique(data$school))
  implied <- c(stats::setNames(first, continuous), within_person = within_person, between_persons = between_persons)
  # The cluster is the independent unit; a product's second moment is at most the root of the product of the
  # fourth moments (Cauchy-Schwarz).
  tolerance <- c(stats::setNames(4 * sqrt((second - first^2) / (n_clusters * simulations)), continuous),
                 within_person = 4 * sqrt(sqrt(fourth[[1L]] * fourth[[2L]]) / (n_clusters * simulations)),
                 between_persons = 4 * sqrt(fourth[[1L]] / (n_clusters * simulations)))
  one <- match(unique(data$school), data$school)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    offset <- rep((seq_len(simulations) - 1L) * nrow(data), each = n_clusters)
    data.frame(y1 = mean(drawn$y1), y2 = mean(drawn$y2), y3 = mean(drawn$y3), within_person = mean(drawn$y1 * drawn$y2),
               between_persons = mean(drawn$y1[rep(one, simulations) + offset] * drawn$y1[rep(one + 1L, simulations) + offset]))
  })
  label <- c(y1 = "cluster factor: mean of the first indicator", y2 = "cluster factor: mean of the second indicator",
             y3 = "cluster factor: mean of the third indicator",
             within_person = "cluster factor: mean product of two indicators of a person",
             between_persons = "cluster factor: mean product of the first indicator between two persons of a cluster")
  expect_moments(ours, implied, tolerance, "simulate.latents_fmm_two_level()", label)
})

test_that("draws of a two-level factor mixture with classes of clusters have its item shares and its products", {
  data <- two_level_data()
  fit <- cluster_classes_fit(data)
  parameters <- fmr_two_level_parameters(coef(fit), binary, 2L, 2L)
  profile_share <- c(1, 0) + c(-1, 1) * stats::plogis(parameters$logit[[2L]])
  group_share <- c(1, 0) + c(-1, 1) * stats::plogis(parameters$omega[[2L]])
  # The probability of ones on a set of items in profile k and class of clusters g: the product of the response
  # functions integrated over the person's factor.
  ones <- \(k, g, items) stats::integrate(\(eta) {
    vapply(eta, \(value) prod(stats::plogis(parameters$within[items] * value - parameters$nu[k, g, items])), numeric(1)) *
      stats::dnorm(eta, sd = sqrt(parameters$psi[[k]]))
  }, -Inf, Inf, rel.tol = 1e-10)$value
  cells <- expand.grid(k = 1:2, g = 1:2)
  weight <- profile_share[cells$k] * group_share[cells$g]
  over_cells <- \(items) sum(weight * vapply(seq_len(nrow(cells)), \(cell) ones(cells$k[cell], cells$g[cell], items), numeric(1)))
  item_share <- vapply(seq_along(binary), over_cells, numeric(1))
  within_person <- c(u1_u2 = over_cells(1:2), u4_u5 = over_cells(4:5))
  # Two persons of a cluster share its class: the square of the class's share of ones, over the classes.
  between_persons <- sum(group_share * vapply(1:2, \(g) sum(profile_share * c(ones(1L, g, 4L), ones(2L, g, 4L)))^2,
                                              numeric(1)))
  n_clusters <- length(unique(data$school))
  implied <- c(stats::setNames(item_share, binary), within_person, between_persons = between_persons)
  # The cluster is the independent unit, and every summary of a cluster lies in [0, 1].
  tolerance <- stats::setNames(rep(4 * sqrt(0.25 / (n_clusters * simulations)), length(implied)), names(implied))
  one <- match(unique(data$school), data$school)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    offset <- rep((seq_len(simulations) - 1L) * nrow(data), each = n_clusters)
    cbind(as.data.frame(as.list(colMeans(drawn[binary]))), u1_u2 = mean(drawn$u1 * drawn$u2),
          u4_u5 = mean(drawn$u4 * drawn$u5),
          between_persons = mean(drawn$u4[rep(one, simulations) + offset] * drawn$u4[rep(one + 1L, simulations) + offset]))
  })
  label <- c(stats::setNames(sprintf("classes of clusters: share of ones of item %d", 1:6), binary),
             u1_u2 = "classes of clusters: share of ones on both of the first two items",
             u4_u5 = "classes of clusters: share of ones on both of items 4 and 5",
             between_persons = "classes of clusters: share of ones on item 4 of two persons of a cluster")
  expect_moments(ours, implied, tolerance, "simulate.latents_fmm_two_level()", label)
})

# The generating values of a two-level factor mixture under every labelling of its profiles and of its classes of
# clusters, by the reference code's fmr_two_level_truth() (the first fitted profile is the reference, the largest
# logit effect is positive).
two_level_labellings <- function(vars, model, n_group_classes) {
  orders <- expand.grid(profiles = seq_along(fmr_orders(2L)), groups = seq_along(fmr_orders(n_group_classes)))
  lapply(seq_len(nrow(orders)), \(row) {
    \(truth) fmr_two_level_truth(fmr_two_level_parameters(truth, vars, 2L, n_group_classes), vars, model,
                                 fmr_orders(2L)[[orders$profiles[row]]],
                                 fmr_orders(n_group_classes)[[orders$groups[row]]])
  })
}

test_that("a two-level factor mixture with a cluster factor refitted to its draws returns its parameters", {
  fit <- cluster_factor_fit(two_level_data())
  model <- list(binary = FALSE, equal_intercepts = TRUE, varying_factor_variances = FALSE, cluster_factor = TRUE)
  invisible(lapply(seeds, \(s) {
    expect_recovered(fit, cluster_factor_fit(simulate(fit, seed = s)), s, "simulate.latents_fmm_two_level()",
                     "two-level factor mixture with a cluster factor",
                     labellings = two_level_labellings(continuous, model, 1L))
  }))
})

test_that("a two-level factor mixture with classes of clusters refitted to its draws returns its parameters", {
  # The design of test-two-level-factor-mixture-reference.R with classes of clusters and continuous indicators
  # (150 clusters of 12), which that file shows to be recovered from data drawn in base R.
  design <- fmr_two_level_designs()$classes_continuous
  vars <- paste0("y", seq_along(design$parameters$within))
  data <- fmr_simulate_two_level(design$parameters, design$n_clusters, design$cluster_size, binary = FALSE, seed = 101L)
  stopifnot(all(c(vars, "cluster") %in% names(data)))
  refit <- \(data) quietly(do.call(fmm, c(list(data, vars, n_profiles = 2, cluster = "cluster", seed = 1),
                                          design$arguments)))
  fit <- refit(data)
  invisible(lapply(seeds, \(s) {
    expect_recovered(fit, refit(simulate(fit, seed = s)), s, "simulate.latents_fmm_two_level()",
                     "two-level factor mixture with classes of clusters",
                     labellings = two_level_labellings(vars, design$model, 2L))
  }))
})
