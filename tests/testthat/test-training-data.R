# Training data in mixture_regression() (R/training-data.R; ledger rows KC-02
# and OTH-05): partially known class membership, allowed sets and prior
# weights, and the complier average causal effect mixture built from them.
# Designs and tolerances: equivalence/training-data-cace/README.md.

training_design <- function(n = 300L, seed = 101L) {
  withr::with_seed(seed, {
    class <- sample(rep(1:2, length.out = n))
    x <- stats::rnorm(n)
    y <- c(0, 3)[class] + c(1, -1)[class] * x + stats::rnorm(n)
    data.frame(y = y, x = x, class = class,
               partly = ifelse(stats::runif(n) < 0.3, class, NA))
  })
}

three_class_design <- function(n = 300L, seed = 102L) {
  withr::with_seed(seed, {
    class <- sample(rep(1:3, length.out = n))
    x <- stats::rnorm(n)
    y <- c(-3, 0, 3)[class] + c(1, 0, -1)[class] * x + stats::rnorm(n, sd = 0.7)
    data.frame(y = y, x = x, class = class)
  })
}

cace_design <- function(n = 2000L, seed = 20261214L) {
  withr::with_seed(seed, {
    z <- stats::rbinom(n, 1L, 0.5)
    complier <- stats::rbinom(n, 1L, 0.6)
    d <- z * complier
    y <- ifelse(complier == 1L, 1, -0.5) + z * complier + stats::rnorm(n)
    data.frame(y = y, z = z, d = d,
               known = ifelse(z == 1L, ifelse(d == 1L, 1L, 2L), NA))
  })
}

cace_fit <- function(data = cace_design()) {
  mixture_regression(y ~ z, data, 2L, variance = "equal", training = "known",
                     constraints = data.frame(class = 2, term = "z", value = 0),
                     n_starts = 5L, seed = 1L, tol = 1e-10)
}

# The restricted likelihood by hand: sum_i log sum_k w_ik pi_k f_ik.
hand_parts <- function(fit, weights, data) {
  params <- fit$params
  design <- cbind(1, data$x)
  density <- vapply(seq_len(ncol(weights)), function(class) {
    stats::dnorm(data$y, drop(design %*% params$beta[, class]),
                 sqrt(params$sigma2[[class]]))
  }, numeric(nrow(weights)))
  share <- exp(fit$expectation$log_prior)
  joint <- weights * share * density
  list(tau = unname(joint / rowSums(joint)), log_likelihood = sum(log(rowSums(joint))))
}

test_that("every unit known is the separate regressions of the known classes", {
  data <- training_design()
  fit <- mixture_regression(y ~ x, data, 2L, training = "class", n_starts = 2L,
                            seed = 1L, tol = 1e-10)
  by_class <- lapply(split(data, data$class), function(part) stats::lm(y ~ x, part))
  counts <- tabulate(data$class, 2L)
  hand <- sum(counts * log(counts / sum(counts))) +
    sum(vapply(by_class, function(model) {
      residual <- stats::residuals(model)
      sum(stats::dnorm(residual, 0, sqrt(mean(residual^2)), log = TRUE))
    }, numeric(1)))
  expect_equal(unname(fit$params$beta[, 1L]), unname(stats::coef(by_class[[1L]])),
               tolerance = 1e-6)
  expect_equal(unname(fit$params$beta[, 2L]), unname(stats::coef(by_class[[2L]])),
               tolerance = 1e-6)
  expect_equal(unname(fit$params$sigma2),
               unname(vapply(by_class, function(model) mean(stats::residuals(model)^2),
                             numeric(1))),
               tolerance = 1e-6)
  expect_equal(as.numeric(logLik(fit)), hand, tolerance = 1e-6)
  # The known-class decomposition: one-class fits of each class's rows plus
  # the multinomial likelihood of the classes (KNOWNCLASS, invariance "none").
  separate <- vapply(split(data, data$class), function(part) {
    as.numeric(logLik(mixture_regression(y ~ x, part, 1L, n_starts = 1L, seed = 1L)))
  }, numeric(1))
  expect_equal(as.numeric(logLik(fit)),
               sum(separate) + sum(counts * log(counts / sum(counts))), tolerance = 1e-6)
  expect_equal(unname(fit$expectation$tau), unname(diag(2)[data$class, ]))
})

test_that("no unit known is the ordinary fit", {
  data <- transform(training_design(), nothing = NA_real_)
  ordinary <- mixture_regression(y ~ x, data, 2L, n_starts = 5L, seed = 3L, tol = 1e-10)
  unknown <- mixture_regression(y ~ x, data, 2L, n_starts = 5L, seed = 3L, tol = 1e-10,
                                training = "nothing")
  ones <- mixture_regression(y ~ x, data, 2L, n_starts = 5L, seed = 3L, tol = 1e-10,
                             training = matrix(1, nrow(data), 2L))
  expect_equal(as.numeric(logLik(unknown)), as.numeric(logLik(ordinary)), tolerance = 1e-8)
  sorted <- function(fit) unname(fit$params$beta[, order(fit$params$beta[1L, ])])
  expect_equal(sorted(unknown), sorted(ordinary), tolerance = 1e-8)
  expect_identical(ones$params, unknown$params)
  expect_identical(unknown$n_parameters, ordinary$n_parameters)
})

test_that("the default fit is untouched by the argument", {
  data <- training_design()
  ordinary <- mixture_regression(y ~ x, data, 2L, n_starts = 3L, seed = 3L)
  explicit <- mixture_regression(y ~ x, data, 2L, n_starts = 3L, seed = 3L, training = NULL)
  expect_identical(explicit$params, ordinary$params)
  expect_identical(explicit$log_likelihood, ordinary$log_likelihood)
  expect_null(ordinary$spec$training)
  expect_null(ordinary$spec$training_log_prior)
  expect_error(get_results(ordinary, "training"))
})

test_that("the restricted E-step is the posterior times the allowed set, renormalised", {
  data <- three_class_design()
  # A third of the units known, a third allowed in two classes, a third free.
  kind <- rep(1:3, length.out = nrow(data))
  allowed <- matrix(1, nrow(data), 3L)
  allowed[kind == 1L, ] <- diag(3)[data$class[kind == 1L], ]
  excluded <- ifelse(data$class[kind == 2L] == 1L, 3L, 1L)
  allowed[cbind(which(kind == 2L), excluded)] <- 0
  fit <- mixture_regression(y ~ x, data, 3L, training = allowed, n_starts = 5L,
                            seed = 1L, tol = 1e-10)
  hand <- hand_parts(fit, allowed, data)
  expect_equal(unname(fit$expectation$tau), hand$tau, tolerance = 1e-10)
  expect_equal(as.numeric(logLik(fit)), hand$log_likelihood, tolerance = 1e-10)
  expect_true(all(fit$expectation$tau[allowed == 0] == 0))
  expect_equal(unname(fit$expectation$tau[kind == 1L, ]), diag(3)[data$class[kind == 1L], ])
  table <- as.data.frame(get_results(fit, "training"))
  expect_identical(names(table), c("row", "status", paste0("weight_class_", 1:3)))
  expect_identical(as.vector(table(table$status)[c("known", "restricted", "unknown")]),
                   c(100L, 100L, 100L))
  expect_output(print(fit), "Training data: 100 known, 100 restricted, 0 weighted, 100 unknown")
  # The columns of `data` say the same as the matrix.
  columns <- cbind(data, stats::setNames(as.data.frame(allowed), c("t1", "t2", "t3")))
  named <- mixture_regression(y ~ x, columns, 3L, training = c("t1", "t2", "t3"),
                              n_starts = 5L, seed = 1L, tol = 1e-10)
  expect_identical(named$params, fit$params)
})

test_that("prior weights multiply the posterior, and a row's scale is immaterial", {
  data <- three_class_design()
  prior <- withr::with_seed(7L, {
    raw <- matrix(stats::runif(nrow(data) * 3L, 0.2, 1), nrow(data), 3L)
    raw[cbind(seq_len(nrow(data)), data$class)] <- 2
    raw / rowSums(raw)
  })
  fit <- mixture_regression(y ~ x, data, 3L, training = prior, n_starts = 5L,
                            seed = 1L, tol = 1e-10)
  hand <- hand_parts(fit, prior, data)
  expect_equal(unname(fit$expectation$tau), hand$tau, tolerance = 1e-10)
  expect_equal(as.numeric(logLik(fit)), hand$log_likelihood, tolerance = 1e-10)
  # Invariant: w_i -> c_i w_i moves the log likelihood by sum(log c_i) only.
  scale <- withr::with_seed(8L, stats::runif(nrow(data), 0.5, 3))
  scaled <- mixture_regression(y ~ x, data, 3L, training = prior * scale, n_starts = 5L,
                               seed = 1L, tol = 1e-10)
  expect_equal(scaled$params$beta, fit$params$beta, tolerance = 1e-6)
  expect_equal(as.numeric(logLik(scaled)), as.numeric(logLik(fit)) + sum(log(scale)),
               tolerance = 1e-6)
  expect_true(all(as.data.frame(get_results(fit, "training"))$status == "weighted"))
})

test_that("a partly known fit is the maximum of the restricted likelihood", {
  data <- training_design()
  fit <- mixture_regression(y ~ x, data, 2L, training = "partly", n_starts = 5L,
                            seed = 1L, tol = 1e-12)
  weights <- matrix(1, nrow(data), 2L)
  known <- which(!is.na(data$partly))
  weights[known, ] <- diag(2)[data$partly[known], ]
  negative <- function(theta) {
    share <- stats::plogis(theta[[7L]])
    first <- stats::dnorm(data$y, theta[[1L]] + theta[[2L]] * data$x, exp(theta[[5L]]))
    second <- stats::dnorm(data$y, theta[[3L]] + theta[[4L]] * data$x, exp(theta[[6L]]))
    -sum(log(weights[, 1L] * share * first + weights[, 2L] * (1 - share) * second))
  }
  direct <- stats::optim(c(0, 1, 3, -1, 0, 0, 0), negative, method = "BFGS",
                         control = list(reltol = 1e-14, maxit = 1000L))
  expect_identical(direct$convergence, 0L)
  expect_equal(as.numeric(logLik(fit)), -direct$value, tolerance = 1e-5)
  expect_equal(unname(c(fit$params$beta)), direct$par[1:4], tolerance = 1e-3)
  expect_equal(unname(sqrt(fit$params$sigma2)), exp(direct$par[5:6]), tolerance = 1e-3)
  # Known units sit in their class with certainty.
  expect_equal(unname(fit$expectation$tau[known, ]), diag(2)[data$partly[known], ])
})

test_that("the CACE mixture is the maximum of its likelihood, with its standard error", {
  data <- cace_design()
  fit <- cace_fit(data)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  cace <- subset(coefficients, class == "class_1" & term == "z")
  never <- subset(coefficients, class == "class_2" & term == "z")
  expect_identical(never$estimate, 0)
  expect_true(is.na(never$std_error))
  control <- data$z == 0L
  complier <- !control & data$d == 1L
  never_taker <- !control & data$d == 0L
  # theta: complier intercept, CACE, never-taker intercept, log sd, logit share.
  negative <- function(theta) {
    share <- stats::plogis(theta[[5L]])
    sd <- exp(theta[[4L]])
    -(sum(log(share * stats::dnorm(data$y[control], theta[[1L]], sd) +
                (1 - share) * stats::dnorm(data$y[control], theta[[3L]], sd))) +
        sum(log(share) + stats::dnorm(data$y[complier], theta[[1L]] + theta[[2L]], sd,
                                      log = TRUE)) +
        sum(log1p(-share) + stats::dnorm(data$y[never_taker], theta[[3L]], sd, log = TRUE)))
  }
  direct <- stats::optim(c(1, 1, -0.5, 0, 0.4), negative, method = "BFGS",
                         control = list(reltol = 1e-14, maxit = 1000L))
  expect_identical(direct$convergence, 0L)
  error <- sqrt(diag(solve(stats::optimHess(direct$par, negative))))
  expect_equal(as.numeric(logLik(fit)), -direct$value, tolerance = 1e-6)
  expect_equal(cace$estimate, direct$par[[2L]], tolerance = 1e-3)
  expect_lt(abs(cace$std_error / error[[2L]] - 1), 1e-2)
  expect_identical(fit$n_parameters, 5L)
})

test_that("the CACE mixture agrees with the instrumental-variable estimator", {
  data <- cace_design()
  fit <- cace_fit(data)
  cace <- subset(as.data.frame(get_results(fit, "coefficients")),
                 class == "class_1" & term == "z")
  wald <- stats::cov(data$y, data$z) / stats::cov(data$d, data$z)
  # Two-stage least squares by hand: (Z'X)^-1 Z'y and its classical variance.
  instruments <- cbind(1, data$z)
  regressors <- cbind(1, data$d)
  bread <- solve(crossprod(instruments, regressors))
  two_stage <- drop(bread %*% crossprod(instruments, data$y))
  residual <- data$y - drop(regressors %*% two_stage)
  variance <- sum(residual^2) / (nrow(data) - 2L) *
    bread %*% crossprod(instruments) %*% t(bread)
  iv_error <- sqrt(variance[2L, 2L])
  expect_equal(two_stage[[2L]], wald, tolerance = 1e-8)
  expect_lte(abs(cace$estimate - wald), 2 * iv_error)
  expect_lte(abs(cace$estimate - 1), 3 * cace$std_error)
  expect_lte(abs(wald - 1), 3 * iv_error)
})

test_that("two-stage least squares by hand is ivreg's", {
  package <- if (requireNamespace("ivreg", quietly = TRUE)) "ivreg" else "AER"
  skip_if_not_installed(package)
  data <- cace_design()
  reference <- getExportedValue(package, "ivreg")(y ~ d | z, data = data)
  wald <- stats::cov(data$y, data$z) / stats::cov(data$d, data$z)
  expect_equal(unname(stats::coef(reference)[["d"]]), wald, tolerance = 1e-8)
})

test_that("training data is refused where it is not fitted or cannot hold", {
  data <- transform(training_design(), person = rep(seq_len(100L), 3L),
                    wrong = 3, text = "a")
  expect_error(mixture_regression(y ~ x, data, 2L, training = "partly", id = "person",
                                  class_level = "group"), class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, 2L, training = "partly", id = "person",
                                  random = ~1), class = "latents_bad_argument")
  expect_error(mixture_regression(list(y ~ x, x ~ 1), data, 2L, training = "partly"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, 2L, training = matrix(1, 5L, 2L)),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, 2L, training = 1:2),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, 2L, training = "absent"),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ x, data, 2L, training = "wrong"),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ x, data, 2L, training = "text"),
               class = "latents_bad_data")
  none <- matrix(1, nrow(data), 2L)
  none[1L, ] <- 0
  expect_error(mixture_regression(y ~ x, data, 2L, training = none),
               class = "latents_bad_data")
  empty <- cbind(rep(1, nrow(data)), 0)
  expect_error(mixture_regression(y ~ x, data, 2L, training = empty),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ x, data, 2L, training = -none),
               class = "latents_bad_data")
})
