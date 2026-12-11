# Zero-inflated Poisson regression mixtures, mixture_regression(family =
# "zero_inflated_poisson"): a structural zero with a class probability,
# otherwise a Poisson count with a log link (Lambert, 1992). Here: a
# likelihood written with dpois() alone and maximised by optim(), numerical
# derivatives of it, recovery of a simulated truth, and the refusals.

skip_on_cran()

zip_rows <- function(seed = 11, n = 1500) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < 0.4)
    mu <- exp(ifelse(class == 1L, 0.3 + 0.5 * x, 1.6 - 0.3 * x))
    data.frame(y = stats::rpois(n, mu) * stats::rbinom(n, 1L, 0.75), x = x)
  })
}

zip_panel <- function(seed = 5, n = 300, occasions = 5L) {
  withr::with_seed(seed, {
    class <- rep(1L + (stats::runif(n) < 0.45), each = occasions)
    time <- rep(seq_len(occasions) - 1, n)
    mu <- exp(ifelse(class == 1L, 0.2 + 0.25 * time, 1.4 - 0.2 * time))
    count <- stats::rpois(n * occasions, mu) *
      stats::rbinom(n * occasions, 1L, 1 - c(0.4, 0.1)[class])
    data.frame(id = rep(seq_len(n), each = occasions), time = time, y = count)
  })
}

zip_log_likelihood <- function(fit) {
  function(theta) {
    .mixture_expectation(fit$spec, .mixture_unpack(fit$spec, theta, fit$params))$log_likelihood
  }
}

test_that("one class reproduces a zero-inflated likelihood maximised directly", {
  data <- zip_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 1,
                            family = "zero_inflated_poisson", tol = 1e-13)
  negative <- function(theta) {
    mu <- exp(theta[1L] + theta[2L] * data$x)
    inflation <- stats::plogis(theta[3L])
    -sum(ifelse(data$y == 0, log(inflation + (1 - inflation) * exp(-mu)),
                log1p(-inflation) + stats::dpois(data$y, mu, log = TRUE)))
  }
  direct <- stats::optim(c(0, 0, 0), negative, method = "BFGS", hessian = TRUE,
                         control = list(reltol = 1e-15))
  expect_equal(as.numeric(logLik(fit)), -direct$value, tolerance = 1e-10)
  expect_equal(unname(coef(fit)), direct$par, tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(vcov(fit, type = "observed")))),
               sqrt(diag(solve(direct$hessian))), tolerance = 1e-3)
  expect_equal(attr(logLik(fit), "df"), 3L)
})

test_that("the analytic scores are the derivatives of the log likelihood", {
  skip_if_not_installed("numDeriv")
  fit <- mixture_regression(y ~ time, zip_panel(), n_classes = 2,
                            family = "zero_inflated_poisson", id = "id",
                            class_level = "group")
  theta <- .mixture_pack(fit$spec, fit$params)
  scores <- .mixture_unit_scores(fit$spec, fit$params, fit$expectation)
  expect_lt(max(abs(colSums(scores) -
                      numDeriv::grad(zip_log_likelihood(fit), theta))), 1e-4)
  shared <- mixture_regression(y ~ x, zip_rows(), n_classes = 2,
                               family = "zero_inflated_poisson",
                               inflation = "equal")
  theta <- .mixture_pack(shared$spec, shared$params)
  scores <- .mixture_unit_scores(shared$spec, shared$params, shared$expectation)
  expect_lt(max(abs(colSums(scores) -
                      numDeriv::grad(zip_log_likelihood(shared), theta))), 1e-4)
})

test_that("a simulated zero-inflated trajectory mixture is recovered", {
  data <- zip_panel()
  fit <- mixture_regression(y ~ time, data, n_classes = 2,
                            family = "zero_inflated_poisson", id = "id",
                            class_level = "group")
  expect_true(fit$converged)
  classes <- get_results(fit, "classes")
  expect_equal(sort(classes$inflation), c(0.1, 0.4), tolerance = 0.25)
  expect_true(all(is.finite(classes$inflation_std_error)))
  expect_equal(sort(classes$share), c(0.45, 0.55), tolerance = 0.15)
  slopes <- sort(subset(get_results(fit, "coefficients"), term == "time")$estimate)
  expect_lt(max(abs(slopes - c(-0.2, 0.25))), 0.1)
  expect_equal(fit$n_parameters, 7L)
  # Invariants: posteriors are probabilities; a class mean is the Poisson
  # mean times the share of counts that are not structural zeros.
  expect_equal(unname(rowSums(fit$expectation$tau)), rep(1, nrow(data)),
               tolerance = 1e-12)
  expect_equal(.mixture_class_means(fit$spec, fit$params),
               sweep(exp(.mixture_linear_predictors(fit$spec, fit$params)), 2L,
                     1 - fit$params$inflation, "*"))
})

test_that("a shared inflation is one parameter and polish() reaches its maximum", {
  data <- zip_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 2,
                            family = "zero_inflated_poisson", inflation = "equal")
  expect_equal(fit$n_parameters, 6L)
  expect_length(coef(fit), 6L)
  classes <- get_results(fit, "classes")
  expect_equal(classes$inflation, c(0.25, 0.25), tolerance = 0.2)
  expect_equal(classes$inflation[1L], classes$inflation[2L])
  polished <- polish(fit)
  expect_gte(as.numeric(logLik(polished)), as.numeric(logLik(fit)))
  scores <- .mixture_unit_scores(polished$spec, polished$params, polished$expectation)
  expect_lt(max(abs(colSums(scores))), 1e-6)
})

test_that("Poisson counts put the inflation on its boundary, with a warning", {
  data <- withr::with_seed(3, data.frame(x = stats::rnorm(600)))
  data$y <- withr::with_seed(4, stats::rpois(600, exp(1 + 0.3 * data$x)))
  expect_warning(
    fit <- mixture_regression(y ~ x, data, n_classes = 1,
                              family = "zero_inflated_poisson"),
    class = "latents_boundary")
  expect_lt(fit$params$inflation, 1e-6)
  poisson <- mixture_regression(y ~ x, data, n_classes = 1, family = "poisson")
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(poisson)), tolerance = 1e-6)
  expect_true(is.na(get_results(fit, "classes")$inflation_std_error))
})

test_that("zero-inflated requests the model cannot take are refused", {
  data <- zip_rows(n = 200)
  expect_error(mixture_regression(y ~ x, data, n_classes = 2,
                                  family = "zero_inflated_poisson"),
               class = "latents_not_identified")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, family = "poisson",
                                  inflation = "equal"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2,
                                  family = "zero_inflated_poisson",
                                  inflation = "equal", variance = "equal"),
               class = "latents_bad_argument")
  data$y[1L] <- 1.5
  expect_error(mixture_regression(y ~ x, data, n_classes = 1,
                                  family = "zero_inflated_poisson"),
               class = "latents_bad_data")
})

# Zero-inflated negative binomial: the same structural zero over NB2 counts
# (Greene, 1994).

zinb_rows <- function(seed = 21, n = 2000) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    data.frame(x = x,
               y = stats::rnbinom(n, size = 2, mu = exp(1 + 0.4 * x)) *
                 stats::rbinom(n, 1L, 0.7))
  })
}

test_that("one zero-inflated NB class reproduces a likelihood maximised directly", {
  skip_if_not_installed("numDeriv")
  data <- zinb_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 1,
                            family = "zero_inflated_negative_binomial")
  negative <- function(theta) {
    mu <- exp(theta[1L] + theta[2L] * data$x)
    inflation <- stats::plogis(theta[4L])
    count <- stats::dnbinom(data$y, size = exp(-theta[3L]), mu = mu)
    -sum(log(ifelse(data$y == 0, inflation + (1 - inflation) * count,
                    (1 - inflation) * count)))
  }
  direct <- stats::optim(unname(coef(fit)), negative, method = "BFGS",
                         hessian = TRUE, control = list(reltol = 1e-15))
  expect_equal(names(coef(fit)),
               c("coefficient.class_1.(Intercept)", "coefficient.class_1.x",
                 "log_dispersion.class_1", "logit_inflation.class_1"))
  # EM stops a little short of the maximum; polish() reaches it.
  expect_equal(as.numeric(logLik(fit)), -direct$value, tolerance = 1e-7)
  polished <- polish(fit)
  expect_equal(as.numeric(logLik(polished)), -direct$value, tolerance = 1e-10)
  expect_lt(max(abs(coef(polished) - direct$par)), 1e-5)
  expect_equal(unname(sqrt(diag(vcov(polished, type = "observed")))),
               sqrt(diag(solve(direct$hessian))), tolerance = 1e-3)
  # The analytic scores are the derivatives of the log likelihood.
  theta <- .mixture_pack(fit$spec, fit$params)
  scores <- .mixture_unit_scores(fit$spec, fit$params, fit$expectation)
  expect_lt(max(abs(colSums(scores) -
                      numDeriv::grad(zip_log_likelihood(fit), theta))), 1e-4)
})

test_that("a zero-inflated NB mixture counts its parameters and keeps its invariants", {
  data <- zinb_rows(n = 800)
  fit <- mixture_regression(y ~ x, data, n_classes = 2,
                            family = "zero_inflated_negative_binomial",
                            inflation = "equal", variance = "equal",
                            n_starts = 4)
  # Two classes of two coefficients, one dispersion, one inflation, one logit.
  expect_equal(fit$n_parameters, 7L)
  expect_length(coef(fit), 7L)
  classes <- get_results(fit, "classes")
  expect_equal(classes$inflation[1L], classes$inflation[2L])
  expect_equal(classes$dispersion[1L], classes$dispersion[2L])
  expect_equal(unname(rowSums(fit$expectation$tau)), rep(1, nrow(data)),
               tolerance = 1e-12)
  simulated <- simulate(fit, seed = 1)
  expect_true(all(simulated[[1L]] >= 0))
  expect_error(mixture_regression(y ~ x, data, n_classes = 2,
                                  family = "zero_inflated_negative_binomial"),
               class = "latents_not_identified")
})
