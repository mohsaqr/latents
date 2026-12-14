# Binomial, beta-binomial and zero-truncated count indicators
# (R/count-families.R): `count_model = "binomial"`, `"beta_binomial"`,
# `"truncated_poisson"` and `"truncated_negative_binomial"`.

skip_on_cran()

count_family_fit <- function(data, vars, n_profiles = 2, ...) {
  quietly(lca(data, vars, n_profiles, count = vars, n_starts = 4, seed = 1, ...),
          "latents_single_level")
}

numeric_gradient <- function(objective, theta) {
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    return(numDeriv::grad(objective, theta))
  }
  vapply(seq_along(theta), function(index) {
    step <- 1e-6 * (1 + abs(theta[index]))
    up <- replace(theta, index, theta[index] + step)
    down <- replace(theta, index, theta[index] - step)
    (objective(up) - objective(down)) / (2 * step)
  }, numeric(1))
}

truncated_draw <- function(n, draw) {
  value <- draw(n)
  # Redraw the zeros until none is left: a sequence, each pass depending on
  # the one before.
  while (any(value == 0)) value[value == 0] <- draw(sum(value == 0))
  value
}

family_cases <- list(
  binomial = list(means = c(0.2, 0.7), dispersion = NULL, trials = c(10, 7, 12, 5, 9, 20)),
  beta_binomial = list(means = c(0.2, 0.7), dispersion = c(0.1, 0.3),
                       trials = c(10, 7, 12, 5, 9, 20)),
  truncated_poisson = list(means = c(0.4, 3.5), dispersion = NULL, trials = NULL),
  truncated_negative_binomial = list(means = c(0.4, 3.5), dispersion = c(0.3, 1.2),
                                     trials = NULL))
family_y <- c(1, 2, 5, 3, 1, 4)

test_that("the densities equal the base R and hand formulas", {
  y <- family_y
  size <- family_cases$binomial$trials
  expect_equal(
    .latents_count_family_log_density(y, "binomial", c(0.2, 0.7), trials = size),
    cbind(dbinom(y, size, 0.2, log = TRUE), dbinom(y, size, 0.7, log = TRUE)),
    tolerance = 1e-10)
  rho <- c(0.1, 0.3)
  p <- c(0.2, 0.7)
  by_hand <- vapply(1:2, function(k) {
    a <- p[k] * (1 - rho[k]) / rho[k]
    b <- (1 - p[k]) * (1 - rho[k]) / rho[k]
    log(choose(size, y) * beta(y + a, size - y + b) / beta(a, b))
  }, numeric(length(y)))
  ours <- .latents_count_family_log_density(y, "beta_binomial", p, rho, size)
  expect_equal(ours, by_hand, tolerance = 1e-10)
  # The beta-binomial sums to one over 0..n.
  expect_equal(sum(exp(.latents_count_family_log_density(0:12, "beta_binomial", 0.35, 0.2,
                                                         rep(12, 13)))), 1,
               tolerance = 1e-10)
  expect_equal(
    .latents_count_family_log_density(y, "truncated_poisson", c(0.4, 3.5)),
    cbind(log(dpois(y, 0.4) / (1 - dpois(0, 0.4))),
          log(dpois(y, 3.5) / (1 - dpois(0, 3.5)))), tolerance = 1e-10)
  nb <- function(value, mu, alpha) dnbinom(value, size = 1 / alpha, mu = mu)
  expect_equal(
    .latents_count_family_log_density(y, "truncated_negative_binomial", c(0.4, 3.5),
                                      c(0.3, 1.2)),
    cbind(log(nb(y, 0.4, 0.3) / (1 - nb(0, 0.4, 0.3))),
          log(nb(y, 3.5, 1.2) / (1 - nb(0, 3.5, 1.2)))), tolerance = 1e-10)
  # Both truncated densities sum to one over the positive counts.
  expect_equal(sum(exp(.latents_count_family_log_density(1:400, "truncated_poisson", 2.2))),
               1, tolerance = 1e-10)
  expect_equal(sum(exp(.latents_count_family_log_density(
    1:5000, "truncated_negative_binomial", 2.2, 0.7))), 1, tolerance = 1e-8)
})

test_that("the beta-binomial density equals VGAM::dbetabinom", {
  skip_if_not_installed("VGAM")
  size <- family_cases$binomial$trials
  expect_equal(
    .latents_count_family_log_density(family_y, "beta_binomial", c(0.2, 0.7),
                                      c(0.1, 0.3), size),
    cbind(VGAM::dbetabinom(family_y, size, prob = 0.2, rho = 0.1, log = TRUE),
          VGAM::dbetabinom(family_y, size, prob = 0.7, rho = 0.3, log = TRUE)),
    tolerance = 1e-10)
})

test_that("the analytic scores are the derivatives of the log densities", {
  invisible(lapply(names(family_cases), function(model) {
    case <- family_cases[[model]]
    scores <- .latents_count_family_scores(family_y, model, case$means, case$dispersion,
                                           case$trials)
    numeric_scores <- function(on_dispersion) {
      vapply(seq_along(case$means), function(k) {
        vapply(seq_along(family_y), function(i) {
          numeric_gradient(function(theta) {
            means <- case$means
            dispersion <- case$dispersion
            if (on_dispersion) dispersion[k] <- exp(theta) else means[k] <- exp(theta)
            .latents_count_family_log_density(family_y[i], model, means, dispersion,
                                              case$trials[i])[1L, k]
          }, log(if (on_dispersion) case$dispersion[k] else case$means[k]))
        }, numeric(1))
      }, numeric(length(family_y)))
    }
    expect_equal(scores$log_mean, numeric_scores(FALSE), tolerance = 1e-6, info = model)
    if (!is.null(case$dispersion)) {
      expect_equal(scores$log_dispersion, numeric_scores(TRUE), tolerance = 1e-6,
                   info = model)
    }
  }))
})

m_step_data <- function(model, n = 300) {
  set.seed(11)
  trials <- if (model %in% c("binomial", "beta_binomial")) sample(6:14, n, TRUE)
  value <- switch(
    model,
    binomial = rbinom(n, trials, 0.4),
    beta_binomial = rbinom(n, trials, rbeta(n, 2, 3)),
    truncated_poisson = truncated_draw(n, function(m) rpois(m, 1.5)),
    truncated_negative_binomial = truncated_draw(n, function(m) rnbinom(m, size = 2, mu = 2)))
  posteriors <- matrix(runif(2 * n), n)
  list(value = value, trials = trials, posteriors = posteriors / rowSums(posteriors))
}

test_that("the M-step returns a point where the expected score is zero", {
  invisible(lapply(names(family_cases), function(model) {
    data <- m_step_data(model)
    case <- family_cases[[model]]
    dispersed <- !is.null(case$dispersion)
    invisible(lapply(if (dispersed) c(FALSE, TRUE) else FALSE, function(shared) {
      solved <- .latents_count_family_maximize(
        data$value, data$trials, data$posteriors, model, case$means, case$dispersion,
        shared)
      expect_true(solved$solved, info = model)
      objective <- function(theta) {
        dispersion <- if (dispersed) rep_len(exp(theta[-(1:2)]), 2L)
        sum(data$posteriors * .latents_count_family_log_density(
          data$value, model, exp(theta[1:2]), dispersion, data$trials))
      }
      at <- log(c(solved$means, if (dispersed) {
        if (shared) solved$dispersion[1L] else solved$dispersion
      }))
      if (shared) expect_equal(solved$dispersion[1L], solved$dispersion[2L])
      expect_lt(max(abs(numeric_gradient(objective, at))) / sum(data$posteriors), 1e-5)
      # No lower than the start.
      start <- log(c(case$means, if (dispersed) {
        if (shared) mean(case$dispersion) else case$dispersion
      }))
      expect_gte(objective(at), objective(start))
    }))
  }))
})

one_class_data <- function(n = 400) {
  set.seed(21)
  trials <- sample(6:14, n, TRUE)
  data.frame(
    trials = trials,
    k = rbinom(n, trials, 0.35),
    kb = rbinom(n, trials, rbeta(n, 2, 3)),
    tp = truncated_draw(n, function(m) rpois(m, 1.4)),
    tn = truncated_draw(n, function(m) rnbinom(m, size = 2.5, mu = 2.2)))
}

direct_fit <- function(negative_log_likelihood, start) {
  fitted <- optim(start, negative_log_likelihood, method = "BFGS",
                  control = list(reltol = 1e-14, maxit = 500))
  list(log_likelihood = -fitted$value, estimate = exp(fitted$par))
}

test_that("a one-class fit is the direct maximum-likelihood fit", {
  data <- one_class_data()
  binomial <- count_family_fit(data, "k", 1, count_model = "binomial",
                               count_trials = "trials")
  p_hat <- sum(data$k) / sum(data$trials)
  expect_equal(unname(binomial$count_means[1L, "k"]), p_hat, tolerance = 1e-8)
  expect_equal(binomial$log_likelihood,
               sum(dbinom(data$k, data$trials, p_hat, log = TRUE)), tolerance = 1e-6)
  expect_equal(binomial$n_parameters, 1L)

  beta_binomial <- count_family_fit(data, "kb", 1, count_model = "beta_binomial",
                                    count_trials = "trials")
  direct <- direct_fit(function(theta) {
    p <- plogis(theta[1L])
    rho <- plogis(theta[2L])
    a <- p * (1 - rho) / rho
    b <- (1 - p) * (1 - rho) / rho
    -sum(lchoose(data$trials, data$kb) + lbeta(data$kb + a, data$trials - data$kb + b) -
           lbeta(a, b))
  }, c(0, -1))
  expect_equal(beta_binomial$log_likelihood, direct$log_likelihood, tolerance = 1e-6)
  expect_equal(unname(beta_binomial$count_means[1L, "kb"]),
               plogis(log(direct$estimate[1L])), tolerance = 1e-4)
  expect_equal(unname(beta_binomial$count_dispersion[1L, "kb"]),
               plogis(log(direct$estimate[2L])), tolerance = 1e-4)
  expect_equal(beta_binomial$n_parameters, 2L)

  poisson <- count_family_fit(data, "tp", 1, count_model = "truncated_poisson")
  direct <- direct_fit(function(theta) {
    -sum(dpois(data$tp, exp(theta), log = TRUE) - log(1 - exp(-exp(theta))))
  }, 0)
  expect_equal(poisson$log_likelihood, direct$log_likelihood, tolerance = 1e-6)
  expect_equal(unname(poisson$count_means[1L, "tp"]), direct$estimate, tolerance = 1e-4)
  # The truncated-Poisson likelihood equation: the mean of the positive counts
  # equals lambda / (1 - exp(-lambda)).
  rate <- unname(poisson$count_means[1L, "tp"])
  expect_equal(rate / (1 - exp(-rate)), mean(data$tp), tolerance = 1e-6)
  expect_equal(poisson$n_parameters, 1L)

  negative_binomial <- count_family_fit(data, "tn", 1,
                                        count_model = "truncated_negative_binomial")
  direct <- direct_fit(function(theta) {
    mu <- exp(theta[1L])
    size <- exp(-theta[2L])
    -sum(dnbinom(data$tn, size = size, mu = mu, log = TRUE) -
           log(1 - dnbinom(0, size = size, mu = mu)))
  }, c(0.5, -1))
  expect_equal(negative_binomial$log_likelihood, direct$log_likelihood, tolerance = 1e-6)
  expect_equal(unname(negative_binomial$count_means[1L, "tn"]), direct$estimate[1L],
               tolerance = 1e-4)
  expect_equal(unname(negative_binomial$count_dispersion[1L, "tn"]), direct$estimate[2L],
               tolerance = 1e-4)
  expect_equal(negative_binomial$n_parameters, 2L)
})

test_that("one-class fits equal VGAM's beta-binomial and positive Poisson", {
  skip_if_not_installed("VGAM")
  data <- one_class_data()
  beta_binomial <- count_family_fit(data, "kb", 1, count_model = "beta_binomial",
                                    count_trials = "trials")
  reference <- VGAM::vglm(cbind(kb, trials - kb) ~ 1, VGAM::betabinomial, data = data)
  expect_equal(beta_binomial$log_likelihood, as.numeric(logLik(reference)),
               tolerance = 1e-6)
  expect_equal(unname(c(beta_binomial$count_means[1L, "kb"],
                        beta_binomial$count_dispersion[1L, "kb"])),
               unname(plogis(coef(reference))), tolerance = 1e-4)
  poisson <- count_family_fit(data, "tp", 1, count_model = "truncated_poisson")
  reference <- VGAM::vglm(tp ~ 1, VGAM::pospoisson, data = data)
  expect_equal(poisson$log_likelihood, as.numeric(logLik(reference)), tolerance = 1e-6)
  expect_equal(unname(poisson$count_means[1L, "tp"]), unname(exp(coef(reference))),
               tolerance = 1e-4)
})

recovery_data <- function(model, n = 600) {
  set.seed(31)
  profile <- rbinom(n, 1, 0.55) + 1
  trials <- sample(8:15, n, TRUE)
  draw <- switch(
    model,
    binomial = function(p) rbinom(n, trials, p[profile]),
    beta_binomial = function(p) {
      rbinom(n, trials, rbeta(n, p[profile] * 0.85 / 0.15, (1 - p[profile]) * 0.85 / 0.15))
    },
    truncated_poisson = function(rate) {
      vapply(rate[profile], function(r) truncated_draw(1L, function(m) rpois(m, r)),
             numeric(1))
    })
  truth <- if (identical(model, "truncated_poisson")) {
    list(a = c(1.2, 4.5), b = c(0.8, 3), c = c(6, 2.5))
  } else list(a = c(0.2, 0.7), b = c(0.3, 0.8), c = c(0.6, 0.25))
  list(data = data.frame(a = draw(truth$a), b = draw(truth$b), c = draw(truth$c),
                         trials = trials),
       profile = profile, truth = truth)
}

test_that("a two-class design is recovered, with the right parameter count", {
  invisible(lapply(c("binomial", "beta_binomial", "truncated_poisson"), function(model) {
    design <- recovery_data(model)
    fit <- count_family_fit(design$data, c("a", "b", "c"), 2, count_model = model,
                            count_trials = if (!identical(model, "truncated_poisson")) "trials")
    expect_true(fit$converged, info = model)
    dispersed <- identical(model, "beta_binomial")
    expect_equal(fit$n_parameters, 1L + 3L * 2L + dispersed * 3L * 2L, info = model)
    table <- get_results(fit, "count_means")
    expect_identical(nrow(table), 6L)
    expect_true(all(is.finite(table$standard_error)), info = model)
    # Profiles are matched to the truth through indicator `a`, whose first
    # class is the lower one.
    first <- which.min(fit$count_means[, "a"])
    estimate <- rbind(fit$count_means[first, ], fit$count_means[-first, ])
    truth <- vapply(design$truth, identity, numeric(2))
    error <- matrix(table$standard_error, 2L)
    error <- rbind(error[first, ], error[-first, ])
    expect_true(all(abs(estimate - truth) < 4 * error), info = model)
    if (dispersed) {
      expect_true(all(abs(fit$count_dispersion - 0.15) <
                        4 * table$dispersion_standard_error), info = model)
    }
    # The reported log likelihood is the mixture of the documented densities.
    by_profile <- Reduce(`+`, lapply(c("a", "b", "c"), function(name) {
      .latents_count_family_log_density(
        design$data[[name]], model, fit$count_means[, name],
        if (dispersed) fit$count_dispersion[, name], design$data$trials)
    }))
    joint <- sweep(exp(by_profile), 2L, as.numeric(fit$profile_probabilities), "*")
    expect_equal(fit$log_likelihood, sum(log(rowSums(joint))), tolerance = 1e-6,
                 info = model)
    # Modal assignment from the fitted parameters (Bayes' rule on `joint`).
    agreement <- mean((max.col(joint) == first) == (design$profile == 1L))
    expect_gte(agreement, 0.85)
    # Invariant: relabelling the rows does not change the fit.
    shuffled <- count_family_fit(design$data[rev(seq_len(nrow(design$data))), ],
                                 c("a", "b", "c"), 2, count_model = model,
                                 count_trials = if (!identical(model, "truncated_poisson")) "trials")
    expect_equal(shuffled$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  }))
})

test_that("a constant and a column of trials agree, and lpa() takes the model beside a continuous indicator", {
  design <- recovery_data("binomial")
  data <- transform(design$data, a = pmin(a, 8), b = pmin(b, 8), c = pmin(c, 8), eight = 8)
  constant <- count_family_fit(data, c("a", "b", "c"), 2, count_model = "binomial",
                               count_trials = 8)
  column <- count_family_fit(data, c("a", "b", "c"), 2, count_model = "binomial",
                             count_trials = "eight")
  expect_equal(constant$log_likelihood, column$log_likelihood, tolerance = 1e-10)
  named <- count_family_fit(data, c("a", "b", "c"), 2, count_model = "binomial",
                            count_trials = c(c = "eight", a = "eight", b = "eight"))
  expect_equal(named$log_likelihood, constant$log_likelihood, tolerance = 1e-10)
  set.seed(41)
  data$x <- rnorm(nrow(data), c(0, 1.5)[design$profile])
  through_lpa <- quietly(lpa(data, c("x", "a", "b", "c"), 2, count = c("a", "b", "c"),
                             count_model = "binomial", count_trials = 8,
                             n_starts = 4, seed = 1), "latents_single_level")
  expect_true(through_lpa$converged)
  expect_equal(through_lpa$n_parameters, 1 + 2 + 2 + 6)
  expect_true(all(through_lpa$count_means > 0 & through_lpa$count_means < 1))
})

test_that("missing counts contribute nothing", {
  design <- recovery_data("binomial")
  data <- design$data
  data$a[c(3, 40, 200)] <- NA
  fit <- count_family_fit(data, c("a", "b", "c"), 2, count_model = "binomial",
                          count_trials = "trials", missing = "fiml")
  by_profile <- Reduce(`+`, lapply(c("a", "b", "c"), function(name) {
    block <- .latents_count_family_log_density(
      ifelse(is.na(data[[name]]), 0, data[[name]]), "binomial", fit$count_means[, name],
      trials = data$trials)
    block[is.na(data[[name]]), ] <- 0
    block
  }))
  expect_equal(fit$log_likelihood,
               sum(log(drop(exp(by_profile) %*% as.numeric(fit$profile_probabilities)))),
               tolerance = 1e-6)
  expect_error(count_family_fit(data, c("a", "b", "c"), 2, count_model = "binomial",
                                count_trials = "trials"), class = "latents_bad_data")
})

test_that("broken contracts raise classed conditions", {
  design <- recovery_data("binomial")
  data <- design$data
  vars <- c("a", "b", "c")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial"),
               class = "latents_bad_argument")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial",
                                count_trials = "absent"), class = "latents_bad_argument")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial",
                                count_trials = c(10, 10)), class = "latents_bad_argument")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial", count_trials = 3),
               class = "latents_bad_data")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial",
                                count_trials = 10.5), class = "latents_bad_data")
  expect_error(count_family_fit(data, vars, 2, count_model = "truncated_poisson"),
               class = "latents_bad_data")
  expect_error(count_family_fit(data, vars, 2, count_model = "binomial",
                                count_trials = "trials", profile_covariates = "trials"),
               class = "latents_unsupported_indicator")
  expect_warning(count_family_fit(data, vars, 2, count_trials = 10),
                 class = "latents_unused_argument")
})

test_that("the default Poisson fit is untouched", {
  design <- recovery_data("truncated_poisson")
  fit <- count_family_fit(design$data, c("a", "b", "c"), 2)
  by_profile <- Reduce(`+`, lapply(c("a", "b", "c"), function(name) {
    vapply(fit$count_means[, name], function(mean) {
      dpois(design$data[[name]], mean, log = TRUE)
    }, numeric(nrow(design$data)))
  }))
  expect_equal(fit$log_likelihood,
               sum(log(drop(exp(by_profile) %*% as.numeric(fit$profile_probabilities)))),
               tolerance = 1e-8)
  expect_null(fit$extra_data$count_trials)
  expect_identical(fit$extra_data$count_model, "poisson")
  expect_equal(fit$n_parameters, 7)
  explicit <- count_family_fit(design$data, c("a", "b", "c"), 2, count_model = "poisson")
  expect_identical(explicit$log_likelihood, fit$log_likelihood)
  expect_identical(explicit$count_means, fit$count_means)
})

test_that("print names the count model and simulate() draws admissible counts", {
  design <- recovery_data("truncated_poisson")
  fit <- count_family_fit(design$data, c("a", "b", "c"), 2,
                          count_model = "truncated_poisson")
  expect_output(print(fit), "zero-truncated Poisson")
  set.seed(5)
  drawn <- .latents_count_family_draw(fit$extra_data, rep(c(0.3, 4), 500))
  expect_true(all(drawn >= 1))
  expect_equal(mean(drawn[seq(2, 1000, 2)]), 4 / (1 - exp(-4)), tolerance = 0.1)
})
