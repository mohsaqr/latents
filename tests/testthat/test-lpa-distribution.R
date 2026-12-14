# lpa(distribution = "t"): mixtures of multivariate t distributions (LPA-05)
# and the within-profile skewness and kurtosis table (INF-08).
# Kit: equivalence/skew-t-profiles/README.md (design D1, tolerances).

t_design <- function(correlation = 0.3) {
  set.seed(20261214)
  n <- 300L
  p <- 3L
  sigma <- diag(p)
  sigma[1L, 2L] <- sigma[2L, 1L] <- correlation
  normal <- matrix(rnorm(n * p), n, p) %*% chol(sigma)
  heavy <- normal / sqrt(rchisq(n, 5) / 5)
  shift <- rbind(c(0, 0, 0), c(4, 3, -3))
  membership <- rep(1:2, each = n / 2L)
  values <- heavy + shift[membership, ]
  data.frame(a = values[, 1L], b = values[, 2L], c = values[, 3L])
}

# Written from Peel & McLachlan (2000), not from the package code.
hand_t_log_density <- function(y, mean, scale, df) {
  p <- ncol(y)
  inverse <- solve(scale)
  distance <- apply(y, 1L, function(row) drop(t(row - mean) %*% inverse %*% (row - mean)))
  log(gamma((df + p) / 2)) - log(gamma(df / 2)) - (p / 2) * log(pi * df) -
    0.5 * log(det(scale)) - ((df + p) / 2) * log(1 + distance / df)
}

test_that("the t log density equals the hand formula, dt() and mvtnorm", {
  set.seed(1)
  y <- matrix(rnorm(30), 10, 3)
  mean <- c(0.5, -1, 2)
  scale <- crossprod(matrix(rnorm(9), 3, 3)) + diag(3)
  ours <- .lpa_t_log_density(y, mean, scale, 4.5)
  expect_equal(ours$log_density, hand_t_log_density(y, mean, scale, 4.5), tolerance = 1e-10)
  expect_equal(ours$distance, mahalanobis(y, mean, scale), tolerance = 1e-10)
  one <- .lpa_t_log_density(y[, 1L, drop = FALSE], 0.5, matrix(2.25), 7)
  expect_equal(one$log_density, dt((y[, 1L] - 0.5) / 1.5, 7, log = TRUE) - log(1.5),
               tolerance = 1e-10)
  skip_if_not_installed("mvtnorm")
  expect_equal(ours$log_density,
               mvtnorm::dmvt(y, delta = mean, sigma = scale, df = 4.5, log = TRUE),
               tolerance = 1e-10)
  diagonal <- diag(c(1, 2, 3))
  expect_equal(.lpa_t_log_density(y, mean, diagonal, 12)$log_density,
               mvtnorm::dmvt(y, delta = mean, sigma = diagonal, df = 12, log = TRUE),
               tolerance = 1e-10)
})

test_that("one EM step equals the hand computation", {
  y <- as.matrix(t_design())[c(1:40, 151:190), ]
  parameters <- list(
    proportions = c(0.4, 0.6), means = rbind(c(0, 0, 0), c(3, 3, -2)),
    scales = list(diag(3), diag(c(1.5, 1, 2)) + 0.2), df = c(4, 9))
  design <- list(variance_model = "varying", covariance_model = "full",
                 df_model = "varying", df_bounds = c(2, 200), df_fixed = NULL)
  e <- .lpa_t_e_step(y, parameters)
  updated <- .lpa_t_m_step(y, e, parameters$df, design)

  p <- 3
  density <- sapply(1:2, function(k) {
    parameters$proportions[k] *
      exp(hand_t_log_density(y, parameters$means[k, ], parameters$scales[[k]],
                             parameters$df[k]))
  })
  tau <- density / rowSums(density)
  u <- sapply(1:2, function(k) {
    (parameters$df[k] + p) /
      (parameters$df[k] + mahalanobis(y, parameters$means[k, ], parameters$scales[[k]]))
  })
  expect_equal(e$log_likelihood, sum(log(rowSums(density))), tolerance = 1e-10)
  expect_equal(e$posteriors, tau, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(e$weights, u, tolerance = 1e-10, ignore_attr = TRUE)
  hand_mean <- t(sapply(1:2, function(k) colSums(tau[, k] * u[, k] * y) / sum(tau[, k] * u[, k])))
  expect_equal(updated$means, hand_mean, tolerance = 1e-10, ignore_attr = TRUE)
  hand_scale <- lapply(1:2, function(k) {
    centred <- sweep(y, 2L, hand_mean[k, ])
    t(centred) %*% (tau[, k] * u[, k] * centred) / sum(tau[, k])
  })
  expect_equal(updated$scales, hand_scale, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(updated$proportions, colMeans(tau), tolerance = 1e-10)
  # The df equation of Peel & McLachlan (2000, eq. 30) is zero at the update.
  equation <- sapply(1:2, function(k) {
    v <- updated$df[k]
    -digamma(v / 2) + log(v / 2) + 1 +
      sum(tau[, k] * (log(u[, k]) - u[, k])) / sum(tau[, k]) +
      digamma((parameters$df[k] + p) / 2) - log((parameters$df[k] + p) / 2)
  })
  expect_lt(max(abs(equation)), 1e-8)

  diagonal <- .lpa_t_m_step(y, e, parameters$df,
                            utils::modifyList(design, list(covariance_model = "diagonal",
                                                           variance_model = "equal",
                                                           df_model = "equal")))
  pooled <- (hand_scale[[1L]] * sum(tau[, 1L]) + hand_scale[[2L]] * sum(tau[, 2L])) / nrow(y)
  expect_equal(diagonal$scales[[1L]], diag(diag(pooled)), tolerance = 1e-10)
  expect_identical(diagonal$scales[[1L]], diagonal$scales[[2L]])
  expect_equal(diagonal$df[[1L]], diagonal$df[[2L]])
})

test_that("the fitted t model is a maximum with the right parameter count", {
  data <- t_design()
  fit <- lpa(data, c("a", "b", "c"), 2, distribution = "t", covariance_model = "full",
             n_starts = 3, seed = 1, tol = 1e-10)
  expect_s3_class(fit, "latents_lpa_distribution")
  table <- as.data.frame(fit, what = "fit")
  expect_true(table$converged)
  # (K - 1) + K p + K p (p + 1) / 2 + K degrees of freedom
  expect_identical(table$n_parameters, 1L + 6L + 12L + 2L)
  expect_equal(table$bic, -2 * table$log_likelihood + log(300) * 21, tolerance = 1e-12)
  expect_equal(as.numeric(logLik(fit)), table$log_likelihood)
  # The stored log likelihood is the hand formula at the reported estimates.
  y <- as.matrix(data)
  density <- sapply(1:2, function(k) {
    fit$parameters$proportions[k] *
      exp(hand_t_log_density(y, fit$parameters$means[k, ], fit$parameters$scales[[k]],
                             fit$parameters$df[k]))
  })
  expect_equal(table$log_likelihood, sum(log(rowSums(density))), tolerance = 1e-8)
  # One more EM step does not move the estimates: a stationary point.
  e <- .lpa_t_e_step(y, fit$parameters)
  again <- .lpa_t_m_step(y, e, fit$parameters$df, fit$design)
  expect_equal(again$means, fit$parameters$means, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(again$df, fit$parameters$df, tolerance = 1e-3)
  # Heavy tails are found: 5 degrees of freedom generated the data.
  expect_true(all(fit$parameters$df < 15))
  # Counts of the other structures.
  count <- function(...) {
    as.data.frame(lpa(data, c("a", "b", "c"), 2, distribution = "t", n_starts = 1,
                      seed = 1, ...), what = "fit")$n_parameters
  }
  expect_identical(count(), 1L + 6L + 6L + 2L)
  expect_identical(count(variance_model = "equal", df = "equal"), 1L + 6L + 3L + 1L)
  expect_identical(count(covariance_model = "full", variance_model = "equal", df = 8),
                   1L + 6L + 6L + 0L)
})

test_that("the t fit agrees with teigen", {
  skip_if_not_installed("teigen")
  data <- t_design()
  y <- as.matrix(data)
  compare <- function(model, ...) {
    reference <- teigen::teigen(y, Gs = 2, models = model, scale = FALSE,
                                dfupdate = "numeric", init = "kmeans", verbose = FALSE,
                                eps = c(1e-10, 1e-10))
    expect_identical(reference$G, 2L)
    order_reference <- order(reference$parameters$mean[, 1L])
    theirs <- list(
      proportions = reference$parameters$pig[order_reference],
      means = reference$parameters$mean[order_reference, , drop = FALSE],
      scales = lapply(order_reference, function(k) reference$parameters$sigma[, , k]),
      df = reference$parameters$df[order_reference])
    # Row 3: their solution through our density gives their log likelihood.
    expect_equal(.lpa_t_e_step(y, theirs)$log_likelihood, reference$logl, tolerance = 1e-6,
                 scale = 1)
    fit <- lpa(data, c("a", "b", "c"), 2, distribution = "t", n_starts = 3, seed = 1,
               tol = 1e-10, max_iter = 5000, ...)
    ours <- as.data.frame(fit, what = "fit")
    # Row 4: the same maximum.
    expect_gte(ours$log_likelihood, reference$logl - 1e-4)
    expect_equal(ours$log_likelihood, reference$logl, tolerance = 1e-3, scale = 1)
    # Rows 5 and 6.
    expect_equal(fit$parameters$means, theirs$means, tolerance = 1e-3, scale = 1,
                 ignore_attr = TRUE)
    expect_equal(fit$parameters$scales, theirs$scales, tolerance = 1e-3, scale = 1,
                 ignore_attr = TRUE)
    expect_equal(fit$parameters$proportions, theirs$proportions, tolerance = 1e-3, scale = 1)
    expect_equal(fit$parameters$df, theirs$df, tolerance = 1e-2, scale = 1)
    # Row 7: teigen's BIC is 2 logL - m log(n).
    expect_equal((2 * reference$logl - reference$bic) / log(nrow(y)), ours$n_parameters,
                 tolerance = 1e-8)
  }
  compare("UUUU", covariance_model = "full")
  compare("UUUC", covariance_model = "full", df = "equal")
  compare("CCCU", covariance_model = "full", variance_model = "equal")
  compare("UIUU", covariance_model = "diagonal")
})

test_that("the t fit is invariant to row order and equivariant to scale", {
  data <- t_design()
  fit <- lpa(data, c("a", "b", "c"), 2, distribution = "t", n_starts = 2, seed = 1,
             tol = 1e-10)
  shuffled <- lpa(data[rev(seq_len(nrow(data))), ], c("a", "b", "c"), 2, distribution = "t",
                  n_starts = 2, seed = 1, tol = 1e-10)
  expect_equal(as.numeric(logLik(shuffled)), as.numeric(logLik(fit)), tolerance = 1e-6)
  scaled <- lpa(data.frame(a = 10 * data$a, b = 10 * data$b, c = 10 * data$c),
                c("a", "b", "c"), 2, distribution = "t", n_starts = 2, seed = 1, tol = 1e-10)
  expect_equal(as.numeric(logLik(scaled)),
               as.numeric(logLik(fit)) - nrow(data) * 3 * log(10), tolerance = 1e-5)
  expect_equal(scaled$parameters$df, fit$parameters$df, tolerance = 1e-3)
  expect_equal(scaled$parameters$means, 10 * fit$parameters$means, tolerance = 1e-4)
  posteriors <- as.data.frame(fit, what = "posteriors")
  expect_equal(unname(tapply(posteriors$posterior, posteriors$row, sum)), rep(1, 300),
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(sum(posteriors$modal), 300L)
  sizes <- as.data.frame(fit, what = "profile_probabilities")
  expect_equal(sum(sizes$probability), 1)
  expect_named(as.data.frame(fit),
               c("profile", "variable", "mean", "scale", "variance", "df"))
  expect_identical(nrow(as.data.frame(fit, what = "covariances")), 12L)
  expect_identical(nrow(as.data.frame(fit, what = "degrees_of_freedom")), 2L)
  expect_output(print(fit), "multivariate t profiles")
})

test_that("unsupported requests are refused by class", {
  data <- t_design()
  vars <- c("a", "b", "c")
  expect_error(lpa(data, vars, 2, distribution = "skew_normal", df = "equal"),
               class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, distribution = "skew_t"),
               class = "latents_unsupported_distribution")
  expect_error(lpa(data, vars, 2, distribution = "cauchy"), class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, distribution = "t", missing = "fiml"),
               class = "latents_unsupported_distribution")
  expect_error(lpa(data, vars, 2, distribution = "t", known_class = "a"),
               class = "latents_unsupported_distribution")
  expect_error(lpa(data, vars, 2, distribution = "t", df = -1), class = "latents_bad_argument")
  expect_error(lpa(data, vars, 2, distribution = "t", df = "free"),
               class = "latents_bad_argument")
  holed <- data
  holed$a[3L] <- NA
  expect_error(lpa(holed, vars, 2, distribution = "t"),
               class = "latents_unsupported_distribution")
  expect_error(get_results(lpa(data, vars, 1, distribution = "t"), "nothing"),
               class = "latents_bad_argument")
  expect_warning(lpa(data, vars, 2, distribution = "t", n_starts = 1, seed = 1, max_iter = 2),
                 class = "latents_no_converge")
})

test_that("lpa() without `distribution` is what it was", {
  data <- t_design()
  plain <- lpa(data, c("a", "b", "c"), 2, n_starts = 2, seed = 1)
  named <- lpa(data, c("a", "b", "c"), 2, n_starts = 2, seed = 1, distribution = "normal")
  expect_s3_class(plain, "multilpa")
  expect_false("distribution" %in% names(plain$call))
  plain$call <- named$call <- NULL
  expect_identical(plain, named)
  # The new table is asked for by name and is not part of `what = "all"`.
  expect_false("normality" %in% names(get_results(plain, "all")))
})

test_that("Mardia's skewness and kurtosis equal the hand computation", {
  set.seed(3)
  y <- matrix(rexp(120), 40, 3)
  n <- nrow(y)
  p <- ncol(y)
  centred <- sweep(y, 2L, colMeans(y))
  inverse <- solve(crossprod(centred) / n)
  products <- centred %*% inverse %*% t(centred)
  b1 <- sum(products^3) / n^2
  b2 <- sum(diag(products)^2) / n
  table <- .latents_mardia_table(y, matrix(1, n, 1L))
  expect_equal(table$value, c(b1, b2), tolerance = 1e-10)
  expect_equal(table$test, c(n * b1 / 6, (b2 - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)),
               tolerance = 1e-10)
  expect_equal(table$p_value[[1L]], pchisq(n * b1 / 6, 10, lower.tail = FALSE),
               tolerance = 1e-10)
  expect_identical(table$df[[1L]], 10)
  # Hard 0/1 posteriors give each group's own statistics.
  both <- .latents_mardia_table(y, cbind(rep(c(1, 0), each = 20), rep(c(0, 1), each = 20)))
  first <- .latents_mardia_table(y[1:20, ], matrix(1, 20, 1L))
  expect_equal(both$value[1:2], first$value, tolerance = 1e-10)
  if (requireNamespace("psych", quietly = TRUE)) {
    # psych standardises with the n - 1 covariance, Mardia (1970) with the n one:
    # the distances differ by the factor (n - 1) / n, cubed and squared.
    reference <- psych::mardia(y, plot = FALSE)
    expect_equal(table$value * c(((n - 1) / n)^3, ((n - 1) / n)^2),
                 c(reference$b1p, reference$b2p), tolerance = 1e-8)
  }
})

test_that("the normality table is returned for normal and t fits", {
  data <- t_design()
  plain <- lpa(data, c("a", "b", "c"), 2, n_starts = 2, seed = 1)
  table <- get_results(plain, "normality")
  expect_s3_class(table, "latents_table")
  expect_named(table, c("profile", "n", "statistic", "value", "expected", "test", "df",
                        "p_value"))
  expect_identical(nrow(table), 4L)
  # Heavy tails: the kurtosis of t(5) data exceeds the normal value p(p + 2).
  kurtosis <- subset(as.data.frame(table), statistic == "kurtosis")
  expect_true(all(kurtosis$value > kurtosis$expected))
  heavy <- lpa(data, c("a", "b", "c"), 2, distribution = "t", n_starts = 2, seed = 1)
  expect_identical(nrow(get_results(heavy, "normality")), 4L)
  two_level <- data
  two_level$a[2L] <- NA
  holed <- lpa(two_level, c("a", "b", "c"), 2, n_starts = 2, seed = 1, missing = "fiml")
  expect_error(get_results(holed, "normality"), class = "latents_unsupported_view")
})

# ---- skew-normal profiles ---------------------------------------------------

sn_design <- function() {
  set.seed(20261215)
  n <- 300L
  membership <- rep(1:2, each = n / 2L)
  location <- rbind(c(0, 0, 0), c(5, 4, -4))
  skew <- rbind(c(2, 1, 0), c(-1.5, 0, 2))
  values <- location[membership, ] + skew[membership, ] * abs(rnorm(n)) +
    matrix(rnorm(n * 3L, sd = 0.7), n, 3L)
  data.frame(a = values[, 1L], b = values[, 2L], c = values[, 3L])
}

# The definition, integrated numerically: y = location + skew * |u| + e.
hand_sn_density <- function(row, location, skew, scale) {
  inverse <- solve(scale)
  constant <- (2 * pi)^(-length(row) / 2) / sqrt(det(scale))
  integrand <- function(u) {
    vapply(u, function(value) {
      residual <- row - location - skew * value
      2 * dnorm(value) * constant * exp(-0.5 * drop(t(residual) %*% inverse %*% residual))
    }, numeric(1))
  }
  integrate(integrand, 0, Inf, rel.tol = 1e-10, subdivisions = 500L)$value
}

test_that("the skew-normal log density equals its definition and sn::dmsn", {
  set.seed(2)
  y <- matrix(rnorm(24), 8, 3)
  location <- c(0.2, -0.5, 1)
  skew <- c(1.5, -0.7, 0.3)
  scale <- crossprod(matrix(rnorm(9), 3, 3)) / 3 + diag(3)
  ours <- .lpa_sn_log_density(y, location, skew, scale)$log_density
  hand <- apply(y, 1L, hand_sn_density, location = location, skew = skew, scale = scale)
  expect_equal(exp(ours), hand, tolerance = 1e-8)
  # No skew is the normal density.
  normal <- .lpa_sn_log_density(y, location, c(0, 0, 0), scale)$log_density
  expect_equal(normal, -1.5 * log(2 * pi) - 0.5 * log(det(scale)) -
                 0.5 * mahalanobis(y, location, scale), tolerance = 1e-10)
  skip_if_not_installed("sn")
  # Azzalini's (Omega, alpha) from (scale, skew): Omega = scale + skew skew',
  # delta = skew / omega, alpha = Omega_z^-1 delta / sqrt(1 - delta' Omega_z^-1 delta).
  omega_matrix <- scale + tcrossprod(skew)
  omega <- sqrt(diag(omega_matrix))
  delta <- skew / omega
  solved <- solve(cov2cor(omega_matrix), delta)
  alpha <- solved / sqrt(1 - sum(delta * solved))
  expect_equal(ours, sn::dmsn(y, xi = location, Omega = omega_matrix, alpha = alpha,
                              log = TRUE), tolerance = 1e-10)
})

test_that("the skew-normal EM raises the likelihood and reaches a stationary point", {
  y <- as.matrix(sn_design())
  design <- list(distribution = "skew_normal", variance_model = "varying",
                 covariance_model = "full")
  hard <- outer(rep(1:2, each = 150L), 1:2, `==`) + 0
  parameters <- .lpa_sn_start(y, hard, design)
  # A recursion: each step starts from the last one's parameters.
  path <- Reduce(function(state, step) {
    e <- .lpa_sn_e_step(y, state$parameters)
    list(parameters = .lpa_sn_m_step(y, e, state$parameters, design),
         log_likelihood = c(state$log_likelihood, e$log_likelihood))
  }, seq_len(40L), list(parameters = parameters, log_likelihood = numeric()))
  expect_true(all(diff(path$log_likelihood) > -1e-8))

  data <- sn_design()
  fit <- lpa(data, c("a", "b", "c"), 2, distribution = "skew_normal",
             covariance_model = "full", n_starts = 3, seed = 1, tol = 1e-10,
             max_iter = 5000)
  table <- as.data.frame(fit, what = "fit")
  expect_true(table$converged)
  # (K - 1) + K p locations + K p skews + K p (p + 1) / 2
  expect_identical(table$n_parameters, 1L + 6L + 6L + 12L)
  # The stored log likelihood is the density (checked above) at the estimates,
  # and one more EM step does not move them.
  e <- .lpa_sn_e_step(y, fit$parameters)
  expect_equal(table$log_likelihood, e$log_likelihood, tolerance = 1e-10)
  again <- .lpa_sn_m_step(y, e, fit$parameters, fit$design)
  expect_equal(again$skews, fit$parameters$skews, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(again$means, fit$parameters$means, tolerance = 1e-4, ignore_attr = TRUE)
  # The generating skews are recovered in sign and rough size.
  expect_equal(unname(fit$parameters$skews[1L, 1L]), 2, tolerance = 0.3)
  expect_equal(unname(fit$parameters$skews[2L, 3L]), 2, tolerance = 0.3)
  # The normal model is the skew-normal with no skew, so it cannot fit better.
  normal <- lpa(data, c("a", "b", "c"), 2, covariance_model = "full", n_starts = 3, seed = 1)
  expect_gt(table$log_likelihood, as.numeric(logLik(normal)))
  expect_named(as.data.frame(fit),
               c("profile", "variable", "mean", "location", "skew", "scale", "variance"))
  expect_identical(
    as.data.frame(lpa(data, c("a", "b", "c"), 2, distribution = "skew_normal",
                      variance_model = "equal", n_starts = 1, seed = 1),
                  what = "fit")$n_parameters, 1L + 6L + 6L + 3L)
  expect_output(print(fit), "skew-normal profiles")
})

test_that("the skew-normal fit agrees with mixsmsn", {
  skip_if_not_installed("mixsmsn")
  data <- sn_design()
  y <- as.matrix(data)
  set.seed(1)
  reference <- mixsmsn::smsn.mmix(y, g = 2, family = "Skew.normal", get.init = TRUE,
                                  criteria = TRUE, group = FALSE, error = 1e-10,
                                  iter.max = 5000, uni.Gama = FALSE, calc.im = FALSE)
  # mixsmsn's (Sigma, shape) in the package's (skew, scale):
  # skew = Sigma^(1/2) delta, delta = shape / sqrt(1 + shape' shape).
  convert <- function(k) {
    sigma <- reference$Sigma[[k]]
    decomposition <- eigen(sigma, symmetric = TRUE)
    root <- decomposition$vectors %*% diag(sqrt(decomposition$values)) %*%
      t(decomposition$vectors)
    shape <- reference$shape[[k]]
    skew <- drop(root %*% (shape / sqrt(1 + sum(shape^2))))
    list(location = reference$mu[[k]], skew = skew, scale = sigma - tcrossprod(skew))
  }
  theirs <- lapply(1:2, convert)
  their_parameters <- list(
    proportions = reference$pii,
    means = do.call(rbind, lapply(theirs, function(part) part$location)),
    skews = do.call(rbind, lapply(theirs, function(part) part$skew)),
    scales = lapply(theirs, function(part) part$scale))
  their_log_likelihood <- .lpa_sn_e_step(y, their_parameters)$log_likelihood
  # Their solution through our density gives their log likelihood.
  expect_equal(their_log_likelihood, reference$logLik, tolerance = 1e-6, scale = 1)
  fit <- lpa(data, c("a", "b", "c"), 2, distribution = "skew_normal",
             covariance_model = "full", n_starts = 3, seed = 1, tol = 1e-10,
             max_iter = 5000)
  ours <- as.data.frame(fit, what = "fit")
  expect_gte(ours$log_likelihood, reference$logLik - 1e-4)
  expect_equal(ours$log_likelihood, reference$logLik, tolerance = 1e-3, scale = 1)
  order_reference <- order(their_parameters$means[, 1L])
  expect_equal(fit$parameters$means, their_parameters$means[order_reference, ],
               tolerance = 1e-2, scale = 1, ignore_attr = TRUE)
  expect_equal(fit$parameters$skews, their_parameters$skews[order_reference, ],
               tolerance = 1e-2, scale = 1, ignore_attr = TRUE)
})
