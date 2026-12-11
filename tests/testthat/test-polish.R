# polish(): the quasi-Newton finish of a fitted model. EM stops a little short
# of the maximum where profiles overlap; the polished fit is at it.

polish_data <- function(seed = 1, n = 600) {
  set.seed(seed)
  truth <- sample(1:3, n, TRUE, c(0.5, 0.3, 0.2))
  data.frame(y1 = stats::rnorm(n, c(0, 1.2, 2.4)[truth]),
             y2 = stats::rnorm(n, c(0, 1, -1)[truth]),
             y3 = stats::rnorm(n, c(1, 0, 1.5)[truth], c(1, 0.7, 1.3)[truth]))
}

# The largest absolute score of the observed log likelihood at a fit's estimates.
largest_score <- function(fit) {
  prepared <- .multilpa_inference_matrix(fit, .multilpa_resolve_data(fit, NULL))
  centered <- fit
  centered$means <- sweep(fit$means, 2L, prepared$centers, "-")
  full <- .multilpa_coefficients(centered, "unconstrained")
  free <- .multilpa_free_index(fit, "unconstrained")
  max(abs(.multilpa_score(unname(full), prepared$x, fit, prepared$codes)[free]))
}

test_that("the polished fit is a stationary point with a log likelihood no lower", {
  data <- polish_data()
  invisible(lapply(c("EEI", "VVI", "VVV"), \(model) {
    fit <- quietly(lpa(data, names(data), n_profiles = 3, model = model, seed = 1))
    polished <- quietly(polish(fit))
    expect_gte(as.numeric(logLik(polished)), as.numeric(logLik(fit)))
    # The scores vanish at a maximum; at EM's stopping point they do not.
    expect_lt(largest_score(polished), 1e-7)
    expect_lt(largest_score(polished), largest_score(fit) / 1000)
    expect_identical(class(polished), class(fit))
    expect_equal(polished$n_parameters, fit$n_parameters)
    expect_identical(polished$call, fit$call)
  }))
})

test_that("the polished fit is the maximum EM reaches at a tight tolerance", {
  data <- polish_data()
  fit <- quietly(lpa(data, names(data), n_profiles = 3, model = "EEI", seed = 1))
  tight <- quietly(lpa(data, names(data), n_profiles = 3, model = "EEI", seed = 1,
                       tol = 1e-14, max_iter = 100000))
  polished <- quietly(polish(fit))
  expect_equal(as.numeric(logLik(polished)), as.numeric(logLik(tight)), tolerance = 1e-12)
  expect_lt(max(abs(polished$means - tight$means)), 1e-5)
  # The default fit is measurably short of it, which is what polish() is for.
  expect_gt(max(abs(fit$means - tight$means)), 10 * max(abs(polished$means - tight$means)))
})

test_that("polishing twice changes nothing more", {
  data <- polish_data()
  once <- quietly(polish(quietly(lpa(data, names(data), n_profiles = 3, model = "VVI", seed = 1))))
  twice <- quietly(polish(once))
  expect_equal(as.numeric(logLik(twice)), as.numeric(logLik(once)), tolerance = 1e-12)
  expect_lt(max(abs(twice$means - once$means)), 1e-6)
})

test_that("a latent class fit is polished", {
  set.seed(3)
  truth <- sample(1:2, 500, TRUE)
  data <- as.data.frame(lapply(seq_len(5), \(item) {
    stats::rbinom(500, 1, c(0.25, 0.7)[truth])
  }))
  names(data) <- paste0("u", seq_len(5))
  fit <- quietly(lca(data, names(data), n_classes = 2, seed = 1))
  polished <- quietly(polish(fit))
  expect_gte(as.numeric(logLik(polished)), as.numeric(logLik(fit)))
  expect_lt(largest_score(polished), 1e-7)
})

test_that("fits polish() cannot take are refused by class", {
  data <- polish_data()
  expect_error(polish(data), class = "latents_bad_argument")
  noisy <- quietly(lpa(data, names(data), n_profiles = 2, model = "VVI", seed = 1, noise = TRUE))
  expect_error(polish(noisy), class = "latents_bad_argument")
  with_prior <- quietly(lpa(data, names(data), n_profiles = 2, model = "VVI", seed = 1,
                            prior = prior_control()))
  expect_error(polish(with_prior), class = "latents_bad_argument")
  counts <- transform(data, y1 = stats::rpois(nrow(data), 3))
  with_count <- quietly(lpa(counts, names(counts), n_profiles = 2, count = "y1", seed = 1))
  expect_error(polish(with_count), class = "latents_bad_argument")
  fit <- quietly(lpa(data, names(data), n_profiles = 2, seed = 1))
  expect_error(polish(fit, tol = -1))
})

test_that("a mixture regression is polished to a stationary point", {
  set.seed(1)
  n <- 500
  truth <- sample(1:2, n, TRUE)
  x <- stats::rnorm(n)
  data <- data.frame(x = x, y = stats::rnorm(n, c(0, 1.5)[truth] + c(1, -0.5)[truth] * x,
                                             c(1, 0.8)[truth]))
  fit <- quietly(mixture_regression(y ~ x, data, n_classes = 2, seed = 1))
  tight <- quietly(mixture_regression(y ~ x, data, n_classes = 2, seed = 1, tol = 1e-14,
                                      max_iter = 100000))
  polished <- quietly(polish(fit))
  expect_gte(as.numeric(logLik(polished)), as.numeric(logLik(fit)))
  expect_equal(as.numeric(logLik(polished)), as.numeric(logLik(tight)), tolerance = 1e-12)
  # The score norm the inference records falls by orders of magnitude.
  expect_lt(polished$inference$score_norm, 1e-6)
  expect_lt(polished$inference$score_norm, fit$inference$score_norm / 1000)
  expect_lt(max(abs(polished$params$beta - tight$params$beta)), 1e-5)
  expect_gt(max(abs(fit$params$beta - tight$params$beta)),
            10 * max(abs(polished$params$beta - tight$params$beta)))
  expect_identical(class(polished), class(fit))
  expect_identical(polished$inference$vcov_type, fit$inference$vcov_type)
})
