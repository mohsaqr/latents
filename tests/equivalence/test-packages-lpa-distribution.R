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
  rows <- sprintf("row %d", seq_len(nrow(y)))
  note <- "Package side: the internal multivariate t log density (.lpa_t_log_density) of lpa(distribution = \"t\")."
  # One density evaluated twice at the same parameters: rounding only.
  expect_reference(ours$log_density, hand_t_log_density(y, mean, scale, 4.5),
                   reference = "independent: multivariate t log density from Peel and McLachlan (2000), base R",
                   covers = "lpa()", quantity = "t log density, full scale matrix, 4.5 degrees of freedom",
                   tolerance = 1e-10, measure = "relative", key = rows, note = note)
  expect_reference(ours$distance, mahalanobis(y, mean, scale), reference = "stats", covers = "lpa()",
                   quantity = "squared Mahalanobis distance", tolerance = 1e-10, measure = "relative",
                   key = rows, note = note)
  one <- latents:::.lpa_t_log_density(y[, 1L, drop = FALSE], 0.5, matrix(2.25), 7)
  expect_reference(one$log_density, dt((y[, 1L] - 0.5) / 1.5, 7, log = TRUE) - log(1.5),
                   reference = "stats", covers = "lpa()",
                   quantity = "t log density, one indicator, 7 degrees of freedom",
                   tolerance = 1e-10, measure = "relative", key = rows, note = note)
  skip_without_reference("mvtnorm")
  expect_reference(ours$log_density, mvtnorm::dmvt(y, delta = mean, sigma = scale, df = 4.5, log = TRUE),
                   reference = "mvtnorm", covers = "lpa()",
                   quantity = "t log density, full scale matrix, 4.5 degrees of freedom",
                   tolerance = 1e-10, measure = "relative", key = rows, note = note)
  diagonal <- diag(c(1, 2, 3))
  expect_reference(latents:::.lpa_t_log_density(y, mean, diagonal, 12)$log_density,
                   mvtnorm::dmvt(y, delta = mean, sigma = diagonal, df = 12, log = TRUE),
                   reference = "mvtnorm", covers = "lpa()",
                   quantity = "t log density, diagonal scale matrix, 12 degrees of freedom",
                   tolerance = 1e-10, measure = "relative", key = rows, note = note)
})

test_that("the t fit agrees with teigen", {
  skip_without_reference("teigen")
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
    covers <- "lpa()"
    indicators <- colnames(y)
    profiles <- c("profile_1", "profile_2")
    scale_cells <- as.vector(outer(as.vector(outer(indicators, indicators, paste, sep = ":")), profiles,
                                   \(cell, profile) paste(profile, cell)))
    # Row 3: their solution through our density gives their log likelihood.
    # The tolerances of rows 3 to 6 are absolute (the kit's): two programs' EM maxima.
    expect_reference(latents:::.lpa_t_e_step(y, theirs)$log_likelihood, reference$logl, reference = "teigen",
                     covers = covers, quantity = sprintf("log likelihood of teigen's %s solution", model),
                     tolerance = 1e-6, measure = "absolute",
                     note = "Package side: the internal E-step (.lpa_t_e_step) of lpa(distribution = \"t\") at teigen's estimates.")
    fit <- lpa(data, c("a", "b", "c"), 2, distribution = "t", n_starts = 3, seed = 1,
               tol = 1e-10, max_iter = 5000, ...)
    ours <- as.data.frame(fit, what = "fit")
    # Row 4: the same maximum.
    expect_gte(ours$log_likelihood, reference$logl - 1e-4)
    expect_reference(ours$log_likelihood, reference$logl, reference = "teigen",
                     covers = c(covers, "as.data.frame.latents_lpa_distribution()"),
                     quantity = sprintf("maximised log likelihood, %s", model), tolerance = 1e-3,
                     measure = "absolute")
    # Rows 5 and 6.
    cells <- list(profiles, indicators)
    expect_reference(matrix(fit$parameters$means, 2L, dimnames = cells),
                     matrix(theirs$means, 2L, dimnames = cells), reference = "teigen", covers = covers,
                     quantity = sprintf("profile means, %s", model), tolerance = 1e-3, measure = "absolute")
    expect_reference(unlist(fit$parameters$scales, use.names = FALSE), unlist(theirs$scales, use.names = FALSE),
                     reference = "teigen", covers = covers, quantity = sprintf("scale matrices, %s", model),
                     tolerance = 1e-3, measure = "absolute", key = scale_cells)
    expect_reference(as.vector(fit$parameters$proportions), as.vector(theirs$proportions), reference = "teigen",
                     covers = covers, quantity = sprintf("profile proportions, %s", model),
                     tolerance = 1e-3, measure = "absolute", key = profiles)
    expect_reference(as.vector(fit$parameters$df), as.vector(theirs$df), reference = "teigen", covers = covers,
                     quantity = sprintf("degrees of freedom, %s", model), tolerance = 1e-2,
                     measure = "absolute", key = profiles)
    # Row 7: teigen's BIC is 2 logL - m log(n).
    expect_reference(ours$n_parameters, (2 * reference$logl - reference$bic) / log(nrow(y)),
                     reference = "teigen", covers = c(covers, "as.data.frame.latents_lpa_distribution()"),
                     quantity = sprintf("number of parameters, %s", model), tolerance = 1e-8,
                     measure = "relative")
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
  statistics <- c("skewness", "kurtosis")
  mardia <- "independent: Mardia (1970) skewness and kurtosis from their definitions, base R"
  note <- "Package side: the internal table (.latents_mardia_table) behind get_results(fit, \"normality\")."
  # Sums of products of a 40 by 3 matrix computed twice: rounding only.
  expect_reference(table$value, c(b1, b2), reference = mardia, covers = "get_results()",
                   quantity = "Mardia's statistic", tolerance = 1e-10, measure = "relative",
                   key = statistics, note = note)
  expect_reference(table$test, c(n * b1 / 6, (b2 - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)),
                   reference = mardia, covers = "get_results()", quantity = "Mardia's test statistic",
                   tolerance = 1e-10, measure = "relative", key = statistics, note = note)
  expect_reference(table$p_value[[1L]], pchisq(n * b1 / 6, 10, lower.tail = FALSE), reference = mardia,
                   covers = "get_results()", quantity = "p-value of Mardia's skewness test",
                   tolerance = 1e-10, measure = "relative", note = note)
  expect_identical(table$df[[1L]], 10)
  # Hard 0/1 posteriors give each group's own statistics.
  both <- latents:::.latents_mardia_table(y, cbind(rep(c(1, 0), each = 20), rep(c(0, 1), each = 20)))
  first <- latents:::.latents_mardia_table(y[1:20, ], matrix(1, 20, 1L))
  expect_equal(both$value[1:2], first$value, tolerance = 1e-10)
  skip_without_reference("psych")
  # psych standardises with the n - 1 covariance, Mardia (1970) with the n one:
  # the distances differ by the factor (n - 1) / n, cubed and squared.
  reference <- psych::mardia(y, plot = FALSE)
  expect_reference(table$value * c(((n - 1) / n)^3, ((n - 1) / n)^2), c(reference$b1p, reference$b2p),
                   reference = "psych", covers = "get_results()",
                   quantity = "Mardia's statistic, standardised with the n - 1 covariance",
                   tolerance = 1e-8, measure = "relative", key = statistics, note = note)
})

test_that("the skew-normal log density equals its definition and sn::dmsn", {
  set.seed(2)
  y <- matrix(rnorm(24), 8, 3)
  location <- c(0.2, -0.5, 1)
  skew <- c(1.5, -0.7, 0.3)
  scale <- crossprod(matrix(rnorm(9), 3, 3)) / 3 + diag(3)
  ours <- latents:::.lpa_sn_log_density(y, location, skew, scale)$log_density
  hand <- apply(y, 1L, hand_sn_density, location = location, skew = skew, scale = scale)
  rows <- sprintf("row %d", seq_len(nrow(y)))
  note <- "Package side: the internal skew-normal log density (.lpa_sn_log_density) of lpa(distribution = \"skew_normal\")."
  # 1e-8: the reference is a numerical integral (rel.tol = 1e-10).
  expect_reference(exp(ours), hand,
                   reference = "independent: skew-normal density from its definition, stats::integrate()",
                   covers = "lpa()", quantity = "skew-normal density", tolerance = 1e-8, measure = "relative",
                   key = rows, note = note)
  # No skew is the normal density.
  normal <- latents:::.lpa_sn_log_density(y, location, c(0, 0, 0), scale)$log_density
  expect_reference(normal, -1.5 * log(2 * pi) - 0.5 * log(det(scale)) - 0.5 * mahalanobis(y, location, scale),
                   reference = "independent: multivariate normal log density from its formula, base R",
                   covers = "lpa()", quantity = "skew-normal log density without skew", tolerance = 1e-10,
                   measure = "relative", key = rows, note = note)
  skip_without_reference("sn")
  # Azzalini's (Omega, alpha) from (scale, skew): Omega = scale + skew skew',
  # delta = skew / omega, alpha = Omega_z^-1 delta / sqrt(1 - delta' Omega_z^-1 delta).
  omega_matrix <- scale + tcrossprod(skew)
  omega <- sqrt(diag(omega_matrix))
  delta <- skew / omega
  solved <- solve(cov2cor(omega_matrix), delta)
  alpha <- solved / sqrt(1 - sum(delta * solved))
  expect_reference(ours, sn::dmsn(y, xi = location, Omega = omega_matrix, alpha = alpha, log = TRUE),
                   reference = "sn", covers = "lpa()", quantity = "skew-normal log density",
                   tolerance = 1e-10, measure = "relative", key = rows, note = note)
})

test_that("the skew-normal fit agrees with mixsmsn", {
  skip_without_reference("mixsmsn")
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
  # The tolerances of this test are absolute (the kit's): two programs' EM maxima.
  expect_reference(their_log_likelihood, reference$logLik, reference = "mixsmsn", covers = "lpa()",
                   quantity = "log likelihood of mixsmsn's solution", tolerance = 1e-6, measure = "absolute",
                   note = "Package side: the internal E-step (.lpa_sn_e_step) of lpa(distribution = \"skew_normal\") at mixsmsn's estimates.")
  fit <- lpa(data, c("a", "b", "c"), 2, distribution = "skew_normal",
             covariance_model = "full", n_starts = 3, seed = 1, tol = 1e-10,
             max_iter = 5000)
  ours <- as.data.frame(fit, what = "fit")
  expect_gte(ours$log_likelihood, reference$logLik - 1e-4)
  expect_reference(ours$log_likelihood, reference$logLik, reference = "mixsmsn",
                   covers = c("lpa()", "as.data.frame.latents_lpa_distribution()"),
                   quantity = "maximised log likelihood, skew-normal", tolerance = 1e-3, measure = "absolute")
  order_reference <- order(their_parameters$means[, 1L])
  cells <- list(c("profile_1", "profile_2"), colnames(y))
  expect_reference(matrix(fit$parameters$means, 2L, dimnames = cells),
                   matrix(their_parameters$means[order_reference, ], 2L, dimnames = cells),
                   reference = "mixsmsn", covers = "lpa()", quantity = "profile locations, skew-normal",
                   tolerance = 1e-2, measure = "absolute")
  expect_reference(matrix(fit$parameters$skews, 2L, dimnames = cells),
                   matrix(their_parameters$skews[order_reference, ], 2L, dimnames = cells),
                   reference = "mixsmsn", covers = "lpa()", quantity = "profile skews, skew-normal",
                   tolerance = 1e-2, measure = "absolute")
})
