# Dropout models with classes for a growth mixture:
# mixture_regression(random =, dropout = "class" | "trend") (R/growth-dropout.R).
# Design, references and tolerances: equivalence/mnar-dropout/README.md.

skip_on_cran()

dropout_fixture <- function(n = 400L, seed = 20261214L, hazard = c(0.05, 0.30)) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  times <- 0:4
  class <- rep(1:2, length.out = n)
  intercept <- stats::rnorm(n, 0, 0.7)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
  out$class <- class[out$id]
  out$y <- c(0, 4)[out$class] + c(1, -0.5)[out$class] * out$time + intercept[out$id] +
    stats::rnorm(nrow(out), 0, 0.5)
  # Occasions survived after the first: geometric with the class's hazard.
  last <- pmin(1L + stats::rgeom(n, hazard[class]), length(times))
  subset(out, match(time, times) <= last[id])
}

# The truth of the two generated classes in the order the fit numbers them
# (the class with the lower intercept was generated first).
dropout_truth <- function(fit, first, second) {
  growth <- subset(get_results(fit, "dropout_comparison"),
                   startsWith(parameter, "coefficient.") & endsWith(parameter, "(Intercept)"))
  if (growth$estimate_dropout[1L] < growth$estimate_dropout[2L]) c(first, second) else
    c(second, first)
}

dropout_model <- function(data, ...) {
  quietly(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                             class_level = "group", random = ~ 1, n_starts = 4,
                             seed = 1, ...))
}

test_that("the dropout log density is the hand-computed sum of Bernoulli terms", {
  # Persons last seen at occasions 5, 2, 3 of five (time 0..4).
  group_index <- c(rep(1L, 5), rep(2L, 2), 3L, 3L)
  times <- c(0:4, 0:1, 0, 2)
  design <- .dropout_design(group_index, times, 3L, "class")
  expect_equal(design$times, c(2, 3))
  gamma <- matrix(c(-1, 0.5, 0.3, -2), 2L, 2L)
  hazard <- stats::plogis(gamma)
  by_hand <- rbind(
    # Person 1 stays at both estimated occasions (2 and 3).
    colSums(log(1 - hazard)),
    # Person 2 leaves at occasion time 2.
    log(hazard[1L, ]),
    # Person 3 (occasion time 1 missing, MAR) stays at 2 and leaves at 3.
    log(1 - hazard[1L, ]) + log(hazard[2L, ]))
  expect_equal(unname(.dropout_log_density(design, gamma)), unname(by_hand),
               tolerance = 1e-12)
  trend <- .dropout_design(group_index, times, 3L, "trend")
  expect_equal(unname(trend$basis), cbind(1, 1:4))
  coefficients <- matrix(c(-2, 0.4, -1, 0), 2L, 2L)
  h <- stats::plogis(trend$basis %*% coefficients)
  hand_trend <- rbind(colSums(log(1 - h)), log(1 - h[1L, ]) + log(h[2L, ]),
                      colSums(log(1 - h[1:2, ])) + log(h[3L, ]))
  expect_equal(unname(.dropout_log_density(trend, coefficients)), unname(hand_trend),
               tolerance = 1e-12)
})

test_that("a fit that does not name `dropout` is the default fit, unchanged", {
  data <- dropout_fixture(n = 200L)
  plain <- dropout_model(data)
  none <- dropout_model(data, dropout = "none")
  with_dropout <- dropout_model(data, dropout = "class")
  expect_null(plain$dropout)
  expect_identical(plain$params, none$params)
  expect_identical(plain$log_likelihood, none$log_likelihood)
  # The fit beside a dropout model is the missing-at-random fit itself.
  expect_identical(plain$params, with_dropout$params)
  expect_identical(get_results(plain, "coefficients"),
                   get_results(with_dropout, "coefficients"))
  expect_false("dropout" %in% names(get_results(plain, "all")))
  expect_error(get_results(plain, "dropout"), class = "latents_bad_argument")
})

test_that("class-specific hazards and the growth classes are recovered (D1)", {
  data <- dropout_fixture()
  fit <- dropout_model(data, dropout = "class")
  hazards <- get_results(fit, "dropout")
  expect_s3_class(hazards, "data.frame")
  expect_named(hazards, c("class", "time", "at_risk", "dropouts", "hazard", "se",
                          "conf_low", "conf_high"))
  expect_identical(nrow(hazards), 8L)
  truth <- dropout_truth(fit, rep(0.05, 4L), rep(0.30, 4L))
  expect_true(all(is.finite(hazards$se) & hazards$se > 0))
  expect_true(all(abs(hazards$hazard - truth) < 3 * hazards$se))
  expect_true(all(abs(hazards$hazard - truth) < 0.10))
  comparison <- get_results(fit, "dropout_comparison")
  coefficients <- subset(comparison, startsWith(parameter, "coefficient."))
  expect_identical(nrow(coefficients), 4L)
  expect_true(all(abs(coefficients$estimate_dropout -
                        dropout_truth(fit, c(0, 1), c(4, -0.5))) <
                    3 * coefficients$se_dropout))
  summary_row <- get_results(fit, "dropout_fit")
  expect_true(summary_row$converged)
  expect_identical(summary_row$n_parameters, nrow(comparison) + 8L)

  # T2: the joint log likelihood recomputed by hand at the reported estimates.
  theta <- stats::setNames(comparison$estimate_dropout, comparison$parameter)
  beta <- matrix(theta[startsWith(names(theta), "coefficient.")], 2L, 2L)
  sigma <- exp(theta[startsWith(names(theta), "log_sigma")])
  tau <- exp(theta[startsWith(names(theta), "random.log_cholesky")])
  logit <- theta[length(theta)]
  shares <- c(1, exp(logit)) / (1 + exp(logit))
  expect_length(sigma, 2L)
  expect_length(tau, 2L)
  occasions <- 1:4
  person <- function(rows) {
    n_seen <- nrow(rows)
    by_class <- vapply(1:2, function(k) {
      covariance <- tau[k]^2 + diag(sigma[k]^2, n_seen)
      residual <- rows$y - beta[1L, k] - beta[2L, k] * rows$time
      root <- chol(covariance)
      growth <- -0.5 * n_seen * log(2 * pi) - sum(log(diag(root))) -
        0.5 * sum(backsolve(root, residual, transpose = TRUE)^2)
      h <- subset(hazards, class == levels(factor(hazards$class))[k])$hazard
      stayed <- occasions[occasions < n_seen]
      growth + sum(log(1 - h[stayed])) + if (n_seen < 5L) log(h[n_seen]) else 0
    }, numeric(1))
    log(sum(shares * exp(by_class)))
  }
  by_hand <- sum(vapply(split(data, data$id), person, numeric(1)))
  # Absolute, as declared in the kit (testthat's third edition is relative).
  expect_lt(abs(summary_row$log_likelihood - by_hand), 1e-6)
})

test_that("with dropout unrelated to class the growth estimates are the MAR ones (D2)", {
  data <- dropout_fixture(seed = 20261215L, hazard = c(0.15, 0.15))
  fit <- dropout_model(data, dropout = "class")
  comparison <- get_results(fit, "dropout_comparison")
  coefficients <- subset(comparison, startsWith(parameter, "coefficient."))
  expect_true(all(abs(coefficients$difference_in_se) < 0.5))
  # The joint model nests the class-free hazards: its log likelihood is at
  # least the MAR one plus the pooled dropout log likelihood.
  n_seen <- tabulate(data$id)
  at_risk <- vapply(1:4, function(t) sum(n_seen >= t), numeric(1))
  left <- vapply(1:4, function(t) sum(n_seen == t), numeric(1))
  pooled <- sum(stats::dbinom(left, at_risk, left / at_risk, log = TRUE) -
                  lchoose(at_risk, left))
  summary_row <- get_results(fit, "dropout_fit")
  expect_gte(summary_row$log_likelihood,
             summary_row$log_likelihood_mar + pooled - 1e-6)
  expect_equal(summary_row$log_likelihood_mar, as.numeric(logLik(fit)), tolerance = 1e-8)
  # Invariant: the posterior-weighted counts add up to the observed ones.
  hazards <- get_results(fit, "dropout")
  expect_equal(sum(hazards$dropouts), sum(left))
  expect_equal(sum(hazards$at_risk), sum(at_risk))
})

test_that("a hazard with a linear trend has two coefficients per class", {
  data <- dropout_fixture(n = 300L)
  fit <- dropout_model(data, dropout = "trend")
  hazards <- get_results(fit, "dropout")
  expect_identical(nrow(hazards), 8L)
  expect_identical(get_results(fit, "dropout_fit")$n_parameters,
                   nrow(get_results(fit, "dropout_comparison")) + 4L)
  # Linear on the logit scale within each class.
  curvature <- tapply(stats::qlogis(hazards$hazard), hazards$class,
                      function(logits) max(abs(diff(logits, differences = 2L))))
  expect_true(all(curvature < 1e-8))
})

test_that("a dropout model is refused where it is not defined", {
  data <- dropout_fixture(n = 100L)
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, dropout = "class"),
               class = "latents_bad_argument")
  expect_error(dropout_model(data, dropout = "pattern"), class = "latents_bad_argument")
  expect_error(dropout_model(data, dropout = "class", family = "poisson"),
               class = "latents_bad_argument")
  complete <- subset(data, id %in% names(which(table(id) == 5L)))
  expect_error(dropout_model(complete, dropout = "class"), class = "latents_bad_data")
})

# ---- Diggle-Kenward selection with classes (dropout = "selection") ----------

selection_fixture <- function(n = 600L, seed = 20261216L, slope_current = 0.6) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  times <- 0:4
  class <- rep(1:2, length.out = n)
  intercept <- stats::rnorm(n, 0, 0.7)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
  out$class <- class[out$id]
  out$y <- c(0, 4)[out$class] + c(1, -0.5)[out$class] * out$time + intercept[out$id] +
    stats::rnorm(nrow(out), 0, 0.5)
  # A person leaves at the first later occasion whose own outcome draws it.
  leaves <- out$time > 0 & stats::runif(nrow(out)) < stats::plogis(-3 + slope_current * out$y)
  first <- tapply(ifelse(leaves, out$time, Inf), out$id, min)
  subset(out, time < first[id])
}

test_that("the selection density is hazard times normal density, integrated (T5, T6)", {
  # Two persons, three occasions (time 0, 1, 2): person 1 stays throughout,
  # person 2 leaves at time 1. One class, a random intercept.
  basis <- cbind(intercept = 1, time = c(1, 2))
  design <- list(
    kind = "selection", basis = basis, times = c(1, 2),
    event = rbind(c(0, 0), c(1, 0)), at_risk = rbind(c(1, 1), c(1, 0)),
    stay = rbind(c(1, 1), c(0, 0)),
    previous = rbind(c(0.2, 1.1), c(-0.4, 0)), current = rbind(c(1.1, 1.9), c(0, 0)),
    leavers = 2L, leaver_occasion = 1L, leaver_last = -0.4,
    x_new = cbind(1, 1), z_new = matrix(0, 1L, 0L), random_new = cbind(1),
    rule = .agh_hermite(21L))
  params <- list(beta = cbind(c(0.1, 0.9)), common = numeric(0), sigma2 = 0.36)
  growth <- list(means = list(cbind(c(0.05, -0.3))),
                 covariances = list(array(c(0.2, 0.3), c(1L, 1L, 2L))))
  psi <- cbind(c(-1.5, 0.2, 0.4, -0.7))
  terms <- .dropout_selection_terms(design, psi, params, growth, pattern = c(1L, 2L))
  logit <- function(time, previous, current) {
    -1.5 + 0.2 * time + 0.4 * previous - 0.7 * current
  }
  stayer <- log(1 - stats::plogis(logit(1, 0.2, 1.1))) +
    log(1 - stats::plogis(logit(2, 1.1, 1.9)))
  mean_new <- 0.1 + 0.9 * 1 - 0.3
  sd_new <- sqrt(0.3 + 0.36)
  leaver <- log(stats::integrate(function(y) {
    stats::plogis(logit(1, -0.4, y)) * stats::dnorm(y, mean_new, sd_new)
  }, -Inf, Inf, rel.tol = 1e-12)$value)
  expect_equal(as.vector(terms$log_density), c(stayer, leaver), tolerance = 1e-8)
  # T6: without the outcome slopes it is the trend model's density.
  flat <- .dropout_selection_terms(design, cbind(c(-1.5, 0.2, 0, 0)), params, growth,
                                   pattern = c(1L, 2L))
  expect_equal(flat$log_density, .dropout_log_density(design, cbind(c(-1.5, 0.2))),
               tolerance = 1e-12)
})

test_that("the selection log likelihood is the hand-computed one (T7)", {
  data <- subset(selection_fixture(n = 300L), class == 1L)
  fit <- quietly(mixture_regression(y ~ time, data, n_classes = 1, id = "id",
                                    class_level = "group", random = ~ 1,
                                    n_starts = 2, seed = 1, dropout = "selection"))
  comparison <- get_results(fit, "dropout_comparison")
  theta <- stats::setNames(comparison$estimate_dropout, comparison$parameter)
  expect_length(theta, 4L)
  beta <- theta[startsWith(names(theta), "coefficient.")]
  sigma2 <- exp(2 * theta[startsWith(names(theta), "log_sigma")])
  tau2 <- exp(2 * theta[startsWith(names(theta), "random.log_cholesky")])
  psi <- get_results(fit, "dropout_coefficients")$estimate
  logit <- function(time, previous, current) {
    psi[1L] + psi[2L] * time + psi[3L] * previous + psi[4L] * current
  }
  person <- function(rows) {
    n_seen <- nrow(rows)
    covariance <- tau2 + diag(sigma2, n_seen)
    residual <- rows$y - beta[1L] - beta[2L] * rows$time
    root <- chol(covariance)
    growth <- -0.5 * n_seen * log(2 * pi) - sum(log(diag(root))) -
      0.5 * sum(backsolve(root, residual, transpose = TRUE)^2)
    stayed <- if (n_seen > 1L) sum(log(1 - stats::plogis(
      logit(rows$time[-1L], rows$y[-n_seen], rows$y[-1L])))) else 0
    if (n_seen == 5L) return(growth + stayed)
    # The next outcome given the observed ones: normal, by conditioning.
    weight <- solve(covariance, rep(tau2, n_seen))
    mean_next <- beta[1L] + beta[2L] * n_seen + sum(weight * residual)
    sd_next <- sqrt(tau2 + sigma2 - sum(weight * tau2))
    left <- stats::integrate(function(y) {
      stats::plogis(logit(n_seen, rows$y[n_seen], y)) * stats::dnorm(y, mean_next, sd_next)
    }, -Inf, Inf, rel.tol = 1e-10)$value
    growth + stayed + log(left)
  }
  by_hand <- sum(vapply(split(data, data$id), person, numeric(1)))
  # Absolute, as declared in the kit (testthat's third edition is relative).
  expect_lt(abs(get_results(fit, "dropout_fit")$log_likelihood - by_hand), 1e-5)
})

test_that("dropout on the unobserved outcome is recovered with classes (D3, T8)", {
  data <- selection_fixture()
  fit <- dropout_model(data, dropout = "selection")
  coefficients <- get_results(fit, "dropout_coefficients")
  expect_named(coefficients, c("class", "term", "estimate", "se", "conf_low",
                               "conf_high", "p_value"))
  expect_identical(nrow(coefficients), 8L)
  slopes <- subset(coefficients, term %in% c("previous", "current"))
  expect_true(all(is.finite(slopes$se)))
  expect_true(all(abs(slopes$estimate - c(0, 0.6, 0, 0.6)) < 3 * slopes$se))
  growth <- subset(get_results(fit, "dropout_comparison"),
                   startsWith(parameter, "coefficient."))
  expect_true(all(abs(growth$estimate_dropout - dropout_truth(fit, c(0, 1), c(4, -0.5))) <
                    3 * growth$se_dropout))
  hazards <- get_results(fit, "dropout")
  expect_true(all(hazards$hazard > 0 & hazards$hazard < 1))
  expect_true(all(is.na(hazards$se)))
  # At the maximum the dropouts equal the hazards of those at risk, a leaver's
  # hazard averaged over the unseen outcome given that the person left. The
  # table averages it before that is known, E(p) <= E(p^2) / E(p), so its
  # expected dropouts are at most the observed ones, and not far below.
  expected <- sum(hazards$hazard * hazards$at_risk)
  expect_lt(expected, sum(hazards$dropouts) * (1 + 1e-3))
  expect_gt(expected, sum(hazards$dropouts) * 0.75)
})

test_that("the selection model refuses occasions missing in between", {
  data <- subset(selection_fixture(n = 100L), !(id == 1L & time == 1))
  expect_error(dropout_model(data, dropout = "selection"), class = "latents_bad_data")
})
