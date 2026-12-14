# simulate() for continuous-time transition models, factor mixtures of
# categorical indicators and structural factor mixtures (R/simulate-families.R).
# The design, the references and the tolerances are those of
# equivalence/simulate-all/README.md, written before the comparisons: a mean
# or a proportion within 5 standard errors of its model-implied value, a
# variance within 5 * sqrt(2 / (N - 1)) relative, a covariance within
# 5 * sqrt((s_ii s_jj + s_ij^2) / N), and the Pearson chi-square of the
# response patterns accepted at p > 1e-4.

# More than a second under CRAN's settings.
skip_on_cran()

sim_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  })
}

# The columns of a data frame as a plain list: what two draws are compared on.
sim_columns <- function(frame) {
  lapply(stats::setNames(names(frame), names(frame)), function(name) {
    as.vector(frame[[name]])
  })
}

# The checks every family shares: the layout, the seed, the prefix of `nsim`,
# the caller's random stream, the arguments' refusals and the refit.
expect_simulates <- function(fit, data, refit) {
  one <- simulate(fit, seed = 5)
  expect_identical(names(one), c("sim", names(data), "true_class"))
  expect_identical(nrow(one), nrow(data))
  expect_identical(vapply(one[names(data)], function(column) class(column)[1L], ""),
                   vapply(data, function(column) class(column)[1L], ""))
  expect_identical(sim_columns(simulate(fit, seed = 5)), sim_columns(one))
  expect_false(identical(sim_columns(simulate(fit, seed = 6)), sim_columns(one)))
  two <- simulate(fit, nsim = 2, seed = 5)
  expect_identical(two$sim, rep(1:2, each = nrow(data)))
  expect_identical(sim_columns(two[two$sim == 1L, ]), sim_columns(one))
  set.seed(99)
  before <- get(".Random.seed", envir = globalenv())
  simulate(fit, seed = 5)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_error(simulate(fit, nsim = 0), class = "latents_bad_argument")
  expect_error(simulate(fit, n = 1.5), class = "latents_bad_argument")
  expect_error(simulate(fit, seed = "a"), class = "latents_bad_argument")
  again <- sim_quiet(refit(one[names(data)]))
  expect_s3_class(again, class(fit)[1L])
  expect_true(is.finite(again$log_likelihood))
  invisible(one)
}

# z of a sample mean (or proportion) against its implied value and variance.
sim_z <- function(observed, expected, variance, n) {
  abs(observed - expected) / sqrt(variance / n)
}

# ---------------------------------------------------------------------------
# Continuous-time transition model.

# p12(t) and p21(t) of a two-state chain with rates a (1 to 2) and b (2 to 1).
sim_two_state <- function(a, b, t) {
  moved <- 1 - exp(-(a + b) * t)
  c(a / (a + b) * moved, b / (a + b) * moved)
}

sim_ct_panel <- function(n = 150L, n_obs = 5L, seed = 11L, labelled = FALSE) {
  withr::with_seed(seed, {
    units <- lapply(seq_len(n), function(unit) {
      gaps <- sample(c(0.5, 1.5), n_obs - 1L, replace = TRUE)
      state <- Reduce(function(previous, gap) {
        move <- sim_two_state(0.5, 0.3, gap)[previous]
        if (stats::runif(1L) < move) 3L - previous else previous
      }, gaps, accumulate = TRUE, init = sample.int(2L, 1L, prob = c(0.6, 0.4)))
      frame <- data.frame(id = unit, time = cumsum(c(0.5, gaps)),
                          y1 = stats::rnorm(n_obs, c(0, 2.5)[state]),
                          y2 = stats::rnorm(n_obs, c(1, -1)[state]))
      if (labelled) {
        frame$u <- ifelse(stats::runif(n_obs) < c(0.2, 0.8)[state], "yes", "no")
      }
      frame
    })
    do.call(rbind, units)
  })
}

test_that("simulate() draws a continuous-time transition model in the data's layout", {
  data <- sim_ct_panel()
  fit <- sim_quiet(lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                       time_model = "continuous", n_starts = 2, seed = 1))
  expect_s3_class(fit, "multilpa_ct_lta")
  one <- expect_simulates(fit, data, function(drawn) {
    lta(drawn, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        time_model = "continuous", n_starts = 2, seed = 1)
  })
  # The design is kept: the persons and their observation times.
  expect_identical(one$id, data$id)
  expect_identical(one$time, data$time)
})

test_that("a continuous-time draw has the fitted chain and measurement moments", {
  data <- sim_ct_panel()
  fit <- sim_quiet(lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                       time_model = "continuous", n_starts = 2, seed = 1))
  drawn <- simulate(fit, seed = 101, n = 3000)
  expect_identical(length(unique(drawn$id)), 3000L)
  first <- drawn[!duplicated(drawn$id), ]
  initial <- unname(fit$initial_probabilities[1L])
  expect_lt(sim_z(mean(first$true_class == 1L), initial, initial * (1 - initial),
                  nrow(first)), 5)
  # Moves by origin and gap, against the closed form of the fitted rates.
  rows <- seq_len(nrow(drawn))[-1L]
  same <- drawn$id[rows] == drawn$id[rows - 1L]
  origin <- drawn$true_class[rows - 1L][same]
  moved <- (drawn$true_class[rows] != drawn$true_class[rows - 1L])[same]
  gap <- (drawn$time[rows] - drawn$time[rows - 1L])[same]
  expect_setequal(unique(gap), c(0.5, 1.5))
  a <- fit$intensities[1L, 2L]
  b <- fit$intensities[2L, 1L]
  z <- vapply(c(0.5, 1.5), function(length) {
    vapply(1:2, function(state) {
      cell <- origin == state & gap == length
      implied <- sim_two_state(a, b, length)[state]
      sim_z(mean(moved[cell]), implied, implied * (1 - implied), sum(cell))
    }, numeric(1))
  }, numeric(2))
  expect_lt(max(z), 5)
  # Means and variances of the indicators by true state.
  checks <- do.call(rbind, lapply(1:2, function(state) {
    do.call(rbind, lapply(c("y1", "y2"), function(name) {
      values <- drawn[[name]][drawn$true_class == state]
      data.frame(
        mean_z = sim_z(mean(values), fit$means[state, name],
                       fit$variances[state, name], length(values)),
        variance_ratio = abs(stats::var(values) / fit$variances[state, name] - 1) /
          sqrt(2 / (length(values) - 1)))
    }))
  }))
  expect_lt(max(checks$mean_z), 5)
  expect_lt(max(checks$variance_ratio), 5)
})

test_that("a continuous-time draw keeps a categorical indicator's labels and an unfitted person", {
  data <- sim_ct_panel(labelled = TRUE)
  # A person none of whose rows observes an indicator is left out of the fit.
  data[data$id == 7L, c("y1", "y2", "u")] <- NA
  fit <- sim_quiet(lta(data, c("y1", "y2", "u"), id = "id", time = "time",
                       n_profiles = 2, time_model = "continuous", categorical = "u",
                       missing = "fiml", n_starts = 2, seed = 1))
  one <- simulate(fit, seed = 3)
  empty <- one$id == 7L
  expect_true(all(is.na(one$true_class[empty])))
  expect_true(all(is.na(one$y1[empty])) && all(is.na(one$u[empty])))
  expect_false(anyNA(one[!empty, c("y1", "y2", "u", "true_class")]))
  expect_type(one$u, "character")
  expect_setequal(unique(one$u[!empty]), c("no", "yes"))
  drawn <- simulate(fit, seed = 105, n = 3000)
  kept <- !is.na(drawn$true_class)
  z <- vapply(1:2, function(state) {
    members <- kept & drawn$true_class == state
    implied <- fit$response_probabilities$u[state, "yes"]
    sim_z(mean(drawn$u[members] == "yes"), implied, implied * (1 - implied),
          sum(members))
  }, numeric(1))
  expect_lt(max(z), 5)
})

# ---------------------------------------------------------------------------
# Factor mixture of categorical indicators.

sim_fmc_sample <- function(n = 600L, seed = 11L) {
  withr::with_seed(seed, {
    profile <- stats::rbinom(n, 1L, 0.45) + 1L
    f <- stats::rnorm(n, 0, c(1, 1.4)[profile])
    thresholds <- rbind(c(-1.5, -1, -1.2, 1.5, 1, 1.2), c(1.5, 1, 1.2, -1.5, -1, -1.2))
    loadings <- rbind(c(1, 1.2, 0.8, 1.4, 1, 0.9), c(1, 0.7, 1.3, 0.8, 1.1, 1.2))
    values <- vapply(1:6, function(item) {
      stats::rbinom(n, 1L, stats::plogis(loadings[profile, item] * f -
                                           thresholds[profile, item]))
    }, integer(n))
    stats::setNames(as.data.frame(values), paste0("u", 1:6))
  })
}

# The integral of `g(f)` over the factor's normal density in one profile.
sim_over_factor <- function(g, mean, variance) {
  spread <- sqrt(variance)
  stats::integrate(function(f) g(f) * stats::dnorm(f, mean, spread),
                   mean - 12 * spread, mean + 12 * spread, rel.tol = 1e-9,
                   subdivisions = 400L)$value
}

test_that("simulate() draws a categorical factor mixture in the data's layout", {
  data <- sim_fmc_sample()
  fit <- sim_quiet(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                       n_starts = 2, n_screen = 6, seed = 3))
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_simulates(fit, data, function(drawn) {
    fmm(drawn, names(drawn), n_profiles = 2, categorical = names(drawn),
        n_starts = 2, n_screen = 6, seed = 3)
  })
})

test_that("the response patterns of a categorical factor mixture draw have their exact probabilities", {
  data <- sim_fmc_sample()
  fit <- sim_quiet(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                       n_starts = 2, n_screen = 6, seed = 3))
  p <- fit$parameters
  shares <- exp(p$log_pi)
  patterns <- as.matrix(expand.grid(rep(list(0:1), 6L)))
  # logit P(u = 1 | f, k) = lambda_jk f - tau_jk, written out here.
  implied <- vapply(seq_len(nrow(patterns)), function(row) {
    sum(vapply(1:2, function(k) {
      shares[k] * sim_over_factor(function(f) {
        Reduce(`*`, lapply(1:6, function(item) {
          positive <- stats::plogis(p$loadings[k, item] * f - p$thresholds[[item]][k, 1L])
          if (patterns[row, item] == 1L) positive else 1 - positive
        }))
      }, p$means[k], p$variances[k])
    }, numeric(1)))
  }, numeric(1))
  expect_equal(sum(implied), 1, tolerance = 1e-8)
  n <- 20000L
  drawn <- simulate(fit, seed = 102, n = n)
  expect_identical(nrow(drawn), n)
  index <- 1L + as.vector(as.matrix(drawn[names(data)]) %*% 2^(0:5))
  observed <- tabulate(index, nbins = 64L)
  expected <- n * implied
  # Patterns with an expected count below 5 are one cell.
  cell <- ifelse(expected < 5, 0L, seq_along(expected))
  observed_cells <- as.vector(rowsum(observed, cell))
  expected_cells <- as.vector(rowsum(expected, cell))
  statistic <- sum((observed_cells - expected_cells)^2 / expected_cells)
  p_value <- stats::pchisq(statistic, length(expected_cells) - 1L, lower.tail = FALSE)
  expect_gt(p_value, 1e-4)
  # The class shares.
  expect_lt(sim_z(mean(drawn$true_class == 1L), shares[1L],
                  shares[1L] * (1 - shares[1L]), n), 5)
})

test_that("ordinal and count indicators of a factor mixture are drawn from their families", {
  n <- 600L
  mixed <- withr::with_seed(12, {
    profile <- stats::rbinom(n, 1L, 0.5) + 1L
    f <- stats::rnorm(n)
    ordinal <- function(loading, cuts) {
      latent <- loading * f + stats::rlogis(n)
      1L + as.integer(rowSums(latent > cuts[profile, , drop = FALSE]))
    }
    data.frame(
      o1 = ordinal(1.2, rbind(c(-1.5, 0, 1.5), c(-0.5, 1, 2.5))),
      o2 = ordinal(0.9, rbind(c(0, 1, 2), c(-2, -1, 0))),
      b1 = stats::rbinom(n, 1L, stats::plogis(f + c(-1, 1)[profile])),
      b2 = stats::rbinom(n, 1L, stats::plogis(0.8 * f + c(1, -1)[profile])),
      c1 = stats::rpois(n, exp(c(0.2, 1)[profile] + 0.4 * f)))
  })
  refit <- function(frame) {
    fmm(frame, names(frame), n_profiles = 2, categorical = c("b1", "b2"),
        ordinal = c("o1", "o2"), count = "c1", ordinal_model = "cumulative", seed = 2)
  }
  fit <- sim_quiet(refit(mixed))
  expect_simulates(fit, mixed, refit)
  p <- fit$parameters
  drawn <- simulate(fit, seed = 103, n = 20000)
  count <- match("c1", names(mixed))
  first <- match("o1", names(mixed))
  z <- do.call(rbind, lapply(1:2, function(k) {
    members <- drawn$true_class == k
    lambda <- p$loadings[k, count]
    # A Poisson count with a normal log mean: the lognormal mean and variance.
    location <- p$thresholds[[count]][k, 1L] + lambda * p$means[k]
    spread <- lambda^2 * p$variances[k]
    mean_count <- exp(location + spread / 2)
    variance_count <- mean_count + (exp(spread) - 1) * exp(2 * location + spread)
    # P(u = c | f) = plogis(lambda f - tau_(c-1)) - plogis(lambda f - tau_c).
    cuts <- c(-Inf, p$thresholds[[first]][k, ], Inf)
    category <- vapply(1:4, function(c) {
      sim_over_factor(function(f) {
        stats::plogis(p$loadings[k, first] * f - cuts[c]) -
          stats::plogis(p$loadings[k, first] * f - cuts[c + 1L])
      }, p$means[k], p$variances[k])
    }, numeric(1))
    expect_equal(sum(category), 1, tolerance = 1e-8)
    data.frame(
      count = sim_z(mean(drawn$c1[members]), mean_count, variance_count, sum(members)),
      ordinal = max(vapply(1:4, function(c) {
        sim_z(mean(drawn$o1[members] == c), category[c], category[c] * (1 - category[c]),
              sum(members))
      }, numeric(1))))
  }))
  expect_lt(max(z$count), 5)
  expect_lt(max(z$ordinal), 5)
})

# ---------------------------------------------------------------------------
# Structural factor mixture.

test_that("simulate() draws a structural factor mixture with its reduced-form moments", {
  n <- 400L
  data <- withr::with_seed(11, {
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    y[, 3L] <- y[, 3L] + 0.4 * w
    stats::setNames(data.frame(y, x = x, w = w), c(paste0("y", 1:5), "x", "w"))
  })
  vars <- paste0("y", 1:5)
  refit <- function(frame) {
    fmm(frame, vars, n_profiles = 2, intercepts = "equal", profile_covariates = "x",
        factor_regressions = "factor_1 ~ w", direct_effects = "y3 ~ w", n_starts = 6,
        seed = 1)
  }
  fit <- sim_quiet(refit(data))
  expect_s3_class(fit, "latents_fmm_structural")
  one <- expect_simulates(fit, data, refit)
  # The model conditions on its covariates: they are kept.
  expect_identical(one$x, data$x)
  expect_identical(one$w, data$w)
  draws <- 20000L
  drawn <- simulate(fit, seed = 104, n = draws)
  # The units of a draw of another size are rows: no field of the fit is
  # taken for an `id` column (the fit's `identified` begins with "id").
  expect_null(.latents_simulate_unit_column(fit))
  expect_false(identical(drawn$y1, as.numeric(seq_len(draws))))
  parts <- .fms_unpack(fit$coefficients, fit$spec)
  # Membership: P(k = 1 | x) = plogis(a + b x), the second profile the reference.
  share <- stats::plogis(parts$logit[1L, 1L] + parts$logit[1L, 2L] * drawn$x)
  expect_lt(abs(mean(drawn$true_class == 1L) - mean(share)) /
              sqrt(mean(share * (1 - share)) / draws), 5)
  # By true profile: y - mu_k - C_k w has mean zero and covariance Sigma_k,
  # mu, C and Sigma the reduced form of the structural equations.
  z <- do.call(rbind, lapply(1:2, function(k) {
    members <- drawn$true_class == k
    part <- parts$profiles[[k]]
    residual <- as.matrix(drawn[members, vars]) -
      matrix(part$mu, sum(members), 5L, byrow = TRUE) -
      outer(drawn$w[members], as.vector(part$slopes))
    covariance <- crossprod(residual) / sum(members)
    spread <- sqrt((outer(diag(part$sigma), diag(part$sigma)) + part$sigma^2) /
                     sum(members))
    data.frame(mean = max(abs(colMeans(residual)) / sqrt(diag(part$sigma) / sum(members))),
               covariance = max(abs(covariance - part$sigma) / spread))
  }))
  expect_lt(max(z$mean), 5)
  expect_lt(max(z$covariance), 5)
})

test_that("the square root of a factor covariance reproduces it, a zero variance included", {
  covariance <- matrix(c(2, 0.6, 0, 0.6, 1, 0, 0, 0, 0), 3L)
  root <- .latents_psd_root(covariance)
  expect_equal(tcrossprod(root), covariance, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Growth mixture with numerically integrated random effects.

sim_growth_data <- function(family, n = 150L, seed = 3L) {
  withr::with_seed(seed, {
    times <- 0:3
    class <- sample(1:2, n, replace = TRUE)
    intercept <- stats::rnorm(n, 0, 0.8)
    out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
    eta <- c(-1, 1)[class][out$id] + c(0.6, -0.4)[class][out$id] * out$time +
      intercept[out$id]
    out$y <- switch(family,
      binomial = stats::rbinom(nrow(out), 1L, stats::plogis(eta)),
      poisson = stats::rpois(nrow(out), exp(eta)))
    out
  })
}

sim_growth_fit <- function(data, family) {
  mixture_regression(y ~ time, data = data, n_classes = 2, family = family, id = "id",
                     class_level = "group", random = "intercept", n_starts = 2, seed = 1)
}

# The classes' shares, coefficients and random-intercept standard deviations.
sim_growth_parameters <- function(fit) {
  list(share = exp(.mixture_log_softmax(fit$spec$w, fit$params$gamma))[1L, ],
       beta = fit$params$beta,
       spread = vapply(.gi_factors(fit$spec, fit$params), function(factor) factor[1L, 1L],
                       numeric(1)))
}

test_that("simulate() draws a binary growth mixture with its random intercept", {
  data <- sim_growth_data("binomial")
  fit <- sim_quiet(sim_growth_fit(data, "binomial"))
  expect_s3_class(fit, "latents_growth_integrated")
  draws <- simulate(fit, nsim = 200, seed = 106)
  expect_identical(dim(draws), c(nrow(data), 200L))
  expect_identical(names(draws)[1:2], c("sim_1", "sim_2"))
  expect_identical(simulate(fit, nsim = 200, seed = 106), draws)
  expect_identical(simulate(fit, nsim = 1, seed = 106)$sim_1, draws$sim_1)
  set.seed(99)
  before <- get(".Random.seed", envir = globalenv())
  simulate(fit, seed = 5)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_error(simulate(fit, nsim = 0), class = "latents_bad_argument")
  expect_error(simulate(fit, seed = "a"), class = "latents_bad_argument")
  simulated <- data
  simulated$y <- draws$sim_1
  again <- sim_quiet(sim_growth_fit(simulated, "binomial"))
  expect_s3_class(again, "latents_growth_integrated")
  expect_true(is.finite(again$log_likelihood))
  p <- sim_growth_parameters(fit)
  time <- data$time[fit$spec$kept_rows]
  values <- as.matrix(draws)
  over_intercept <- function(g) {
    stats::integrate(function(u) g(u) * stats::dnorm(u), -12, 12, rel.tol = 1e-9,
                     subdivisions = 400L)$value
  }
  response <- function(k, t, u) {
    stats::plogis(p$beta[1L, k] + p$beta[2L, k] * t + p$spread[k] * u)
  }
  z <- vapply(0:3, function(t) {
    implied <- sum(vapply(1:2, function(k) {
      p$share[k] * over_intercept(function(u) response(k, t, u))
    }, numeric(1)))
    observed <- values[time == t, ]
    sim_z(mean(observed), implied, implied * (1 - implied), length(observed))
  }, numeric(1))
  expect_lt(max(z), 5)
  # A one at both of the first two occasions: the intercept is the person's.
  both <- sum(vapply(1:2, function(k) {
    p$share[k] * over_intercept(function(u) response(k, 0, u) * response(k, 1, u))
  }, numeric(1)))
  joint <- values[time == 0, ] * values[time == 1, ]
  expect_lt(sim_z(mean(joint), both, both * (1 - both), length(joint)), 5)
})

test_that("simulate() draws a Poisson growth mixture with its lognormal means", {
  data <- sim_growth_data("poisson")
  fit <- sim_quiet(sim_growth_fit(data, "poisson"))
  draws <- simulate(fit, nsim = 200, seed = 107)
  p <- sim_growth_parameters(fit)
  time <- data$time[fit$spec$kept_rows]
  values <- as.matrix(draws)
  z <- vapply(0:3, function(t) {
    class_mean <- exp(p$beta[1L, ] + p$beta[2L, ] * t + p$spread^2 / 2)
    implied <- sum(p$share * class_mean)
    square <- sum(p$share * (class_mean + class_mean^2 * exp(p$spread^2)))
    observed <- values[time == t, ]
    sim_z(mean(observed), implied, square - implied^2, length(observed))
  }, numeric(1))
  expect_lt(max(z), 5)
})

test_that("families without a draw refuse by class", {
  refused <- c("latents_multivariate_regression", "latents_growth_two_part",
               "latents_survival_mixture", "latents_known_mixture")
  invisible(lapply(refused, function(class) {
    expect_error(simulate(structure(list(), class = class)),
                 class = "latents_unsupported_simulation")
  }))
  two_part <- structure(list(), class = c("latents_growth_two_part",
                                          "latents_growth_integrated"))
  expect_error(simulate(two_part), class = "latents_unsupported_simulation")
})
