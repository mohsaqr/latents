# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-lpa-distribution.R's models with other R packages. They are
# here because those packages are not in Suggests.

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

test_that("the t log density equals the hand formula, dt() and mvtnorm", {
  set.seed(1)
  y <- matrix(rnorm(30), 10, 3)
  mean <- c(0.5, -1, 2)
  scale <- crossprod(matrix(rnorm(9), 3, 3)) + diag(3)
  ours <- latents:::.lpa_t_log_density(y, mean, scale, 4.5)
  expect_equal(ours$log_density, hand_t_log_density(y, mean, scale, 4.5), tolerance = 1e-10)
  expect_equal(ours$distance, mahalanobis(y, mean, scale), tolerance = 1e-10)
  one <- latents:::.lpa_t_log_density(y[, 1L, drop = FALSE], 0.5, matrix(2.25), 7)
  expect_equal(one$log_density, dt((y[, 1L] - 0.5) / 1.5, 7, log = TRUE) - log(1.5),
               tolerance = 1e-10)
  skip_if_not_installed("mvtnorm")
  expect_equal(ours$log_density,
               mvtnorm::dmvt(y, delta = mean, sigma = scale, df = 4.5, log = TRUE),
               tolerance = 1e-10)
  diagonal <- diag(c(1, 2, 3))
  expect_equal(latents:::.lpa_t_log_density(y, mean, diagonal, 12)$log_density,
               mvtnorm::dmvt(y, delta = mean, sigma = diagonal, df = 12, log = TRUE),
               tolerance = 1e-10)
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
    expect_equal(latents:::.lpa_t_e_step(y, theirs)$log_likelihood, reference$logl, tolerance = 1e-6,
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
  table <- latents:::.latents_mardia_table(y, matrix(1, n, 1L))
  expect_equal(table$value, c(b1, b2), tolerance = 1e-10)
  expect_equal(table$test, c(n * b1 / 6, (b2 - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)),
               tolerance = 1e-10)
  expect_equal(table$p_value[[1L]], pchisq(n * b1 / 6, 10, lower.tail = FALSE),
               tolerance = 1e-10)
  expect_identical(table$df[[1L]], 10)
  # Hard 0/1 posteriors give each group's own statistics.
  both <- latents:::.latents_mardia_table(y, cbind(rep(c(1, 0), each = 20), rep(c(0, 1), each = 20)))
  first <- latents:::.latents_mardia_table(y[1:20, ], matrix(1, 20, 1L))
  expect_equal(both$value[1:2], first$value, tolerance = 1e-10)
  if (requireNamespace("psych", quietly = TRUE)) {
    # psych standardises with the n - 1 covariance, Mardia (1970) with the n one:
    # the distances differ by the factor (n - 1) / n, cubed and squared.
    reference <- psych::mardia(y, plot = FALSE)
    expect_equal(table$value * c(((n - 1) / n)^3, ((n - 1) / n)^2),
                 c(reference$b1p, reference$b2p), tolerance = 1e-8)
  }
})

test_that("the skew-normal log density equals its definition and sn::dmsn", {
  set.seed(2)
  y <- matrix(rnorm(24), 8, 3)
  location <- c(0.2, -0.5, 1)
  skew <- c(1.5, -0.7, 0.3)
  scale <- crossprod(matrix(rnorm(9), 3, 3)) / 3 + diag(3)
  ours <- latents:::.lpa_sn_log_density(y, location, skew, scale)$log_density
  hand <- apply(y, 1L, hand_sn_density, location = location, skew = skew, scale = scale)
  expect_equal(exp(ours), hand, tolerance = 1e-8)
  # No skew is the normal density.
  normal <- latents:::.lpa_sn_log_density(y, location, c(0, 0, 0), scale)$log_density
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

test_that("the skew-normal fit agrees with mixsmsn", {
  skip_if_not_installed("mixsmsn")
  data <- sn_design()
  y <- as.matrix(data)
  set.seed(1)
  reference <- mixsmsn::smsn.mmix(y, g = 2, family = "Skew.normal", get.init = TRUE,
                                  criteria = TRUE, group = FALSE, error = 1e-10,
                                  iter.max = 5000, uni.Gama = FALSE, calc.im = FALSE)
  # mixsmsn's (Sigma, shape) in the package's (skew, scale). smsn.mmix() returns
  # the matrix square root of the covariance as `Sigma` (its last step):
  # skew = Sigma^(1/2) delta, delta = shape / sqrt(1 + shape' shape).
  convert <- function(k) {
    sigma <- tcrossprod(reference$Sigma[[k]])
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
  their_log_likelihood <- latents:::.lpa_sn_e_step(y, their_parameters)$log_likelihood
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
