# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# simulate() for regressions with known classes, two-part growth mixtures, survival mixtures and regressions with
# several outcomes. As in test-simulate.R the draws are made inside the function with only nsim and seed as
# arguments, so the evidence is statistical: Monte Carlo summaries of the simulated outcomes against the moments
# the fitted model implies, written out in base R from coef() and the fit's tables (dnorm-family functions and
# stats::integrate() only). Tolerances are four standard errors of each summary, from the implied variance of one
# unit's contribution and the number of independent units and draws, fixed before any run. Summaries are pooled
# only over units that are independent in the model (persons at one time; rows of a regression).
#
# The survival mixture has two further references. Its draws need a censoring distribution, which is the
# product-limit estimate of the censored times: checked through the draws on the rows whose fitted time is
# censored, where the censoring time is known (the share of events is F(c), the mean time the integral of S over
# (0, c)). And survival::survreg() refits draws of a one-class Weibull fit: its mean estimates over the draws
# return the parameters the draws were made from.

seeds <- 1:3
simulations <- 200L
mc_reference <- "independent: moments implied by the fitted mixture, base R (Monte Carlo summary)"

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

# ---- known classes -------------------------------------------------------------------------------------------

known_data <- function() {
  with_seed_kept(21, {
    n <- 300
    g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
    k <- ifelse(stats::runif(n) < ifelse(g == "a", 0.85, 0.6), 1L, 2L)
    long <- expand.grid(time = 0:3, id = seq_len(n))
    long$g <- g[long$id]
    long$y <- c(0, 4)[k[long$id]] + ifelse(long$g == "a", 0, 0.6) + c(1, -0.5)[k[long$id]] * long$time +
      stats::rnorm(nrow(long), sd = 0.8)
    long[c("id", "time", "g", "y")]
  })
}

test_that("draws of a regression with known classes have each known class's mean and second moment per time", {
  data <- known_data()
  fit <- mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group", known_class = "g",
                            invariance = "variances", n_starts = 4, seed = 1)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- as.data.frame(get_results(fit, "classes"))
  cells <- expand.grid(known_class = c("a", "b"), time = 0:3, stringsAsFactors = FALSE)
  # Normal mixture moments of one person's outcome in known class h at time t.
  implied <- do.call(rbind, lapply(seq_len(nrow(cells)), \(cell) {
    h <- cells$known_class[cell]
    parts <- vapply(c("class_1", "class_2"), \(k) {
      b <- coefficients[coefficients$known_class == h & coefficients$class == k, ]
      own <- classes[classes$known_class == h & classes$class == k, ]
      mu <- b$estimate[b$term == "(Intercept)"] + b$estimate[b$term == "time"] * cells$time[cell]
      own$prior * c(mu, mu^2 + own$sigma^2, mu^4 + 6 * mu^2 * own$sigma^2 + 3 * own$sigma^4)
    }, numeric(3))
    data.frame(first = sum(parts[1L, ]), second = sum(parts[2L, ]), fourth = sum(parts[3L, ]),
               persons = sum(data$g == h & data$time == cells$time[cell]))
  }))
  tolerance_mean <- 4 * sqrt(max((implied$second - implied$first^2) / implied$persons) / simulations)
  tolerance_second <- 4 * sqrt(max((implied$fourth - implied$second^2) / implied$persons) / simulations)
  ours <- by_seed(\(s) {
    outcomes <- as.matrix(simulate(fit, nsim = simulations, seed = s))
    cbind(cells, t(vapply(seq_len(nrow(cells)), \(cell) {
      rows <- data$g == cells$known_class[cell] & data$time == cells$time[cell]
      c(mean = mean(outcomes[rows, ]), second = mean(outcomes[rows, ]^2))
    }, numeric(2))))
  })
  theirs <- by_seed(\(s) cbind(cells, mean = implied$first, second = implied$second))
  covers <- "simulate.latents_known_mixture()"
  key <- c("seed", "known_class", "time")
  expect_reference(ours[c(key, "mean")], theirs[c(key, "mean")], reference = mc_reference, covers = covers,
                   quantity = "Monte Carlo summary: mean outcome per known class and time", tolerance = tolerance_mean,
                   key = key)
  expect_reference(ours[c(key, "second")], theirs[c(key, "second")], reference = mc_reference, covers = covers,
                   quantity = "Monte Carlo summary: mean squared outcome per known class and time",
                   tolerance = tolerance_second, key = key)
})

# ---- two-part growth mixture ---------------------------------------------------------------------------------

two_part_data <- function() {
  with_seed_kept(5, {
    n <- 200
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    effects <- matrix(stats::rnorm(n * 2L), n) %*% chol(matrix(c(1, 0.4, 0.4, 0.5), 2L))
    out <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
    person <- out$id
    any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(
      c(-0.5, 1.5)[class[person]] + c(0.4, -0.2)[class[person]] * out$time + effects[person, 1L]))
    log_amount <- c(0.5, 2.5)[class[person]] + c(0.3, -0.1)[class[person]] * out$time + effects[person, 2L] +
      stats::rnorm(nrow(out), 0, 0.6)
    out$y <- ifelse(any_amount == 1L, exp(log_amount), 0)
    out
  })
}

test_that("draws of a two-part growth mixture have its share of positive amounts and its mean amount per time", {
  data <- two_part_data()
  fit <- quietly(
    mixture_regression(y ~ time, data, n_classes = 2, family = "two_part", id = "id", class_level = "group",
                       random = "intercept", random_covariance = "equal", variance = "equal", n_starts = 2, seed = 1,
                       integration_points = 9))
  estimates <- coef(fit)
  at <- \(name) estimates[[name]]
  l11 <- exp(at("random.log_cholesky.shared.binary:(Intercept):binary:(Intercept)"))
  l22 <- exp(at("random.log_cholesky.shared.continuous:(Intercept):continuous:(Intercept)"))
  l21 <- at("random.cholesky.shared.continuous:(Intercept):binary:(Intercept)")
  sigma <- exp(at("log_sigma.all"))
  share <- c(1, 0) + c(-1, 1) * stats::plogis(at("membership.class_2.(Intercept)"))
  over <- \(g) stats::integrate(\(u) g(u) * stats::dnorm(u), -12, 12, rel.tol = 1e-10, subdivisions = 400L)$value
  # With the binary part's random intercept l11 u and the continuous part's l21 u + l22 v (u, v standard normal):
  # P(y > 0) = E plogis(a + l11 u), E y^r = E plogis(a + l11 u) exp(r (m + l21 u) + r^2 (l22^2 + sigma^2) / 2).
  times <- 0:3
  implied <- do.call(rbind, lapply(times, \(t) {
    parts <- vapply(1:2, \(k) {
      a <- at(sprintf("coefficient.class_%d.binary:(Intercept)", k)) + at(sprintf("coefficient.class_%d.binary:time", k)) * t
      m <- at(sprintf("coefficient.class_%d.continuous:(Intercept)", k)) +
        at(sprintf("coefficient.class_%d.continuous:time", k)) * t
      amount <- \(r) over(\(u) stats::plogis(a + l11 * u) * exp(r * (m + l21 * u) + r^2 * (l22^2 + sigma^2) / 2))
      c(over(\(u) stats::plogis(a + l11 * u)), amount(1), amount(2))
    }, numeric(3))
    data.frame(time = t, positive = sum(parts[1L, ] * share), mean = sum(parts[2L, ] * share),
               second = sum(parts[3L, ] * share))
  }))
  persons <- length(unique(data$id))
  tolerance_positive <- 4 * sqrt(max(implied$positive * (1 - implied$positive)) / (persons * simulations))
  tolerance_mean <- 4 * sqrt(max(implied$second - implied$mean^2) / (persons * simulations))
  ours <- by_seed(\(s) {
    outcomes <- as.matrix(simulate(fit, nsim = simulations, seed = s))
    data.frame(time = times, positive = vapply(times, \(t) mean(outcomes[data$time == t, ] > 0), numeric(1)),
               mean = vapply(times, \(t) mean(outcomes[data$time == t, ]), numeric(1)))
  })
  theirs <- by_seed(\(s) implied[c("time", "positive", "mean")])
  covers <- "simulate.latents_growth_two_part()"
  expect_reference(ours[c("seed", "time", "positive")], theirs[c("seed", "time", "positive")], reference = mc_reference,
                   covers = covers, quantity = "Monte Carlo summary: share of positive amounts per time",
                   tolerance = tolerance_positive, key = c("seed", "time"))
  expect_reference(ours[c("seed", "time", "mean")], theirs[c("seed", "time", "mean")], reference = mc_reference,
                   covers = covers, quantity = "Monte Carlo summary: mean amount per time", tolerance = tolerance_mean,
                   key = c("seed", "time"))
})

# ---- survival mixture ----------------------------------------------------------------------------------------

survival_data <- function() {
  with_seed_kept(11, {
    n <- 500
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.9 + 0.9 * z))
    log_time <- c(0.5, 2.5)[class] + c(0.5, -0.4)[class] * x + c(0.5, 0.4)[class] * log(stats::rexp(n))
    censor <- stats::rexp(n, 1 / 15)
    data.frame(time = pmin(exp(log_time), censor), event = as.numeric(exp(log_time) <= censor), x = x, z = z)
  })
}

test_that("draws of a Weibull mixture have its event probability and restricted mean time up to a known censoring time", {
  data <- survival_data()
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "weibull", membership = ~ z,
                            n_starts = 4, seed = 1)
  estimates <- coef(fit)
  at <- data[data$event == 0, ]
  # The mixture's survival function of each of these rows, from pweibull().
  survival <- \(rows, times) {
    second <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] + estimates[["membership:class_2:z"]] * rows$z)
    by_class <- vapply(1:2, \(k) {
      location <- estimates[[sprintf("class_%d:(Intercept)", k)]] + estimates[[sprintf("class_%d:x", k)]] * rows$x
      stats::pweibull(times, 1 / exp(estimates[[sprintf("class_%d:log_scale", k)]]), exp(location), lower.tail = FALSE)
    }, numeric(nrow(rows)))
    (1 - second) * by_class[, 1L] + second * by_class[, 2L]
  }
  # With W = min(T, c): P(event) = 1 - S(c), E W = integral of S over (0, c), E W^2 = integral of 2 t S(t).
  event <- 1 - survival(at, at$time)
  moment <- \(power) vapply(seq_len(nrow(at)), \(row) {
    stats::integrate(\(t) power * t^(power - 1) * survival(at[rep(row, length(t)), ], t), 0, at$time[row],
                     rel.tol = 1e-9)$value
  }, numeric(1))
  first <- moment(1)
  second <- moment(2)
  draws <- nrow(at) * simulations
  tolerance_event <- 4 * sqrt(sum(event * (1 - event)) * simulations) / draws
  tolerance_time <- 4 * sqrt(sum(second - first^2) * simulations) / draws
  censored <- which(data$event == 0)
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    kept <- drawn[drawn$row %in% censored, ]
    data.frame(events = mean(kept$status), time = mean(kept$time))
  })
  theirs <- data.frame(seed = seeds, events = mean(event), time = mean(first))
  covers <- "simulate.latents_survival_mixture()"
  expect_reference(ours[c("seed", "events")], theirs[c("seed", "events")], reference = mc_reference, covers = covers,
                   quantity = "Monte Carlo summary: share of events before the known censoring time",
                   tolerance = tolerance_event, key = "seed")
  expect_reference(ours[c("seed", "time")], theirs[c("seed", "time")], reference = mc_reference, covers = covers,
                   quantity = "Monte Carlo summary: mean time restricted to the known censoring time",
                   tolerance = tolerance_time, key = "seed")
})

test_that("survreg refitted to draws of a one-class Weibull fit returns the parameters they were drawn from", {
  skip_without_reference("survival")
  data <- survival_data()
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = "weibull", n_starts = 1, seed = 1)
  generating <- coef(fit)[c("class_1:(Intercept)", "class_1:x", "class_1:log_scale")]
  refits <- 100L
  drawn <- simulate(fit, nsim = refits, seed = 7)
  estimates <- vapply(split(drawn, drawn$sim), \(one) {
    simulated <- data.frame(time = one$time, event = one$status, x = data$x)
    refit <- survival::survreg(survival::Surv(time, event) ~ x, data = simulated, dist = "weibull")
    c(stats::coef(refit), log(refit$scale), diag(refit$var))
  }, numeric(6))
  # Four standard errors of the mean of the refits, from survreg's own variances (its third is of the log scale).
  tolerance <- 4 * sqrt(rowMeans(estimates[4:6, ]) / refits)
  parameter <- c("(Intercept)", "x", "log_scale")
  invisible(lapply(seq_along(parameter), \(index) {
    expect_reference(unname(generating[[index]]), mean(estimates[index, ]), reference = "survival",
                     covers = "simulate.latents_survival_mixture()",
                     quantity = sprintf("generating %s against the mean survreg estimate over 100 simulated data sets",
                                        parameter[[index]]),
                     tolerance = tolerance[[index]])
  }))
})

# ---- several outcomes ----------------------------------------------------------------------------------------

mvr_data <- function() {
  with_seed_kept(11, {
    n <- 500
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    x <- stats::rnorm(n)
    data.frame(x = x, y = ifelse(class == 1L, 1 + 0.5 * x, -1.5 - 0.5 * x) + stats::rnorm(n, sd = 0.7),
               count = stats::rpois(n, exp(ifelse(class == 1L, 0.2 + 0.3 * x, 1.4 - 0.2 * x))),
               binary = stats::rbinom(n, 1, stats::plogis(ifelse(class == 1L, -1 + x, 1.5 - 0.5 * x))))
  })
}

test_that("draws of a regression with several outcomes have each outcome's mean and the outcomes' cross moments", {
  data <- mvr_data()
  fit <- mixture_regression(list(y ~ x, count ~ x, binary ~ x), data, n_classes = 2,
                            family = c("gaussian", "poisson", "binomial"), n_starts = 3, seed = 1)
  estimates <- coef(fit)
  eta <- \(outcome, k) estimates[[sprintf("%s.coefficient.class_%d.(Intercept)", outcome, k)]] +
    estimates[[sprintf("%s.coefficient.class_%d.x", outcome, k)]] * data$x
  second_share <- stats::plogis(estimates[["membership.class_2.(Intercept)"]])
  mix <- \(value) (1 - second_share) * value(1L) + second_share * value(2L)
  variance_y <- \(k) exp(2 * estimates[[sprintf("y.log_sigma.class_%d", k)]])
  # Row moments: the outcomes are independent given the class, so a product's moment is the product of moments.
  y1 <- \(k) eta("y", k)
  y2 <- \(k) eta("y", k)^2 + variance_y(k)
  c1 <- \(k) exp(eta("count", k))
  c2 <- \(k) exp(eta("count", k)) + exp(2 * eta("count", k))
  b1 <- \(k) stats::plogis(eta("binary", k))
  implied <- list(y = list(mix(y1), mix(y2)), count = list(mix(c1), mix(c2)), binary = list(mix(b1), mix(b1)),
                  y_count = list(mix(\(k) y1(k) * c1(k)), mix(\(k) y2(k) * c2(k))),
                  count_binary = list(mix(\(k) c1(k) * b1(k)), mix(\(k) c2(k) * b1(k))))
  n <- nrow(data)
  tolerance <- vapply(implied, \(moments) 4 * sqrt(sum(moments[[2L]] - moments[[1L]]^2) * simulations) / (n * simulations),
                      numeric(1))
  ours <- by_seed(\(s) {
    drawn <- simulate(fit, nsim = simulations, seed = s)
    data.frame(y = mean(drawn$y), count = mean(drawn$count), binary = mean(drawn$binary),
               y_count = mean(drawn$y * drawn$count), count_binary = mean(drawn$count * drawn$binary))
  })
  theirs <- cbind(data.frame(seed = seeds), lapply(implied, \(moments) mean(moments[[1L]])))
  label <- c(y = "mean of the Gaussian outcome", count = "mean of the count outcome",
             binary = "mean of the binary outcome", y_count = "mean product of the Gaussian and the count outcome",
             count_binary = "mean product of the count and the binary outcome")
  invisible(lapply(names(implied), \(name) {
    expect_reference(ours[c("seed", name)], theirs[c("seed", name)], reference = mc_reference,
                     covers = "simulate.latents_multivariate_regression()",
                     quantity = sprintf("Monte Carlo summary: %s", label[[name]]), tolerance = tolerance[[name]],
                     key = "seed")
  }))
})
