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

# Covariates on the inflation logit (inflation_covariates): an intercept per
# class or one shared, and slopes shared by the classes (Mplus's u#1 ON x in
# %OVERALL%, User's Guide examples 7.2 and 8.11).

zip_covariate_panel <- function(seed = 9, n = 250, occasions = 4L, size = Inf) {
  withr::with_seed(seed, {
    class <- rep(1L + (stats::runif(n) < 0.45), each = occasions)
    time <- rep(seq_len(occasions) - 1, n)
    mu <- exp(ifelse(class == 1L, 0.4 + 0.1 * time, 1.3 + 0.2 * time))
    structural <- stats::rbinom(n * occasions, 1L,
                                stats::plogis(c(-0.2, -1)[class] - 0.5 * time))
    data.frame(id = rep(seq_len(n), each = occasions), time = time,
               y = (if (is.finite(size)) stats::rnbinom(n * occasions, size = size, mu = mu) else
                 stats::rpois(n * occasions, mu)) * (1L - structural))
  })
}

test_that("with inflation covariates the analytic scores are the derivatives of the log likelihood", {
  skip_if_not_installed("numDeriv")
  panel <- zip_covariate_panel()
  # A probability per class (by group) and one shared (rows): both intercept
  # layouts, with the shared slope.
  fits <- list(
    mixture_regression(y ~ time, panel, n_classes = 2, family = "zero_inflated_poisson",
                       id = "id", class_level = "group", inflation_covariates = ~ time),
    mixture_regression(y ~ time, zip_covariate_panel(size = 2), n_classes = 2,
                       family = "zero_inflated_negative_binomial", inflation = "equal",
                       inflation_covariates = "time"))
  invisible(lapply(fits, function(fit) {
    theta <- .mixture_pack(fit$spec, fit$params)
    expect_true("logit_inflation.common.time" %in% names(theta))
    point <- theta + 0.02
    params <- .mixture_unpack(fit$spec, point, fit$params)
    scores <- .mixture_unit_scores(fit$spec, params, .mixture_expectation(fit$spec, params))
    expect_lt(max(abs(colSums(scores) -
                        numDeriv::grad(zip_log_likelihood(fit), point))), 1e-4)
  }))
})

test_that("inflation covariates keep the fit's invariants", {
  panel <- zip_covariate_panel()
  fit <- mixture_regression(y ~ time, panel, n_classes = 2, family = "zero_inflated_poisson",
                            id = "id", class_level = "group", inflation_covariates = ~ time,
                            n_starts = 4, seed = 2)
  # Two classes of two coefficients, two inflation intercepts, one slope, one logit.
  expect_equal(fit$n_parameters, 8L)
  expect_identical(attr(logLik(fit), "df"), 8L)
  inflation <- as.data.frame(get_results(fit, "inflation"))
  expect_identical(inflation$class, c("class_1", "class_2", "common"))
  expect_identical(inflation$term, c("(Intercept)", "(Intercept)", "time"))
  expect_true(is.na(inflation$odds_ratio[1L]) &&
                isTRUE(all.equal(inflation$odds_ratio[3L], exp(inflation$estimate[3L]))))
  # The classes table gives each class's probability averaged over the rows.
  expect_equal(as.data.frame(get_results(fit, "classes"))$inflation,
               unname(colMeans(.mixture_inflation_probability(fit$spec, fit$params))),
               tolerance = 1e-12)
  # Predicting the fitted rows rebuilds the same inflation design.
  expect_equal(.mixture_new_spec(fit, panel, with_response = TRUE)$inflation_x,
               fit$spec$inflation_x, ignore_attr = TRUE)
  expect_true(all(simulate(fit, seed = 1)[[1L]] >= 0))
  # Every family without zero inflation has an empty inflation table.
  poisson <- mixture_regression(y ~ time, panel, n_classes = 1, family = "poisson")
  expect_identical(nrow(as.data.frame(get_results(poisson, "inflation"))), 0L)
})

test_that("an intercept-only inflation formula is the fit without covariates", {
  data <- zip_rows(n = 600)
  plain <- mixture_regression(y ~ x, data, n_classes = 1, family = "zero_inflated_poisson")
  intercept <- mixture_regression(y ~ x, data, n_classes = 1, family = "zero_inflated_poisson",
                                  inflation_covariates = ~ 1)
  expect_identical(coef(intercept), coef(plain))
  expect_identical(as.numeric(logLik(intercept)), as.numeric(logLik(plain)))
})

test_that("inflation covariates the model cannot take are refused", {
  data <- zip_rows(n = 200)
  data$constant <- 1
  expect_error(mixture_regression(y ~ x, data, n_classes = 1, family = "poisson",
                                  inflation_covariates = ~ x),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 1, family = "zero_inflated_poisson",
                                  inflation_covariates = ~ constant),
               class = "latents_not_identified")
  expect_error(mixture_regression(y ~ x, data, n_classes = 1, family = "zero_inflated_poisson",
                                  inflation_covariates = ~ absent),
               class = "latents_bad_data")
  expect_error(mixture_regression(y ~ x, data, n_classes = 1, family = "zero_inflated_poisson",
                                  inflation_covariates = 3),
               class = "latents_bad_argument")
})

test_that("a zero-inflated class with no positive count is a boundary fit", {
  # Class 1's counts are all zero. Two defects (review 2026-12-11): the
  # inflation M-step read every class's probability of a zero from the first
  # class's column (`ifelse()` on the row test), which put the other class's
  # inflation on its floor and raised latents_em_decrease; and a class with
  # less than one positive count stopped on the flat ridge of its count part
  # and inflation (mean 0.0025, probability 0.36) with standard errors and no
  # warning.
  panel <- function(seed) {
    withr::with_seed(seed, {
      class <- rep(1:2, c(75, 75))
      rows <- data.frame(id = rep(1:150, each = 4), x = stats::rnorm(600))
      own <- class[rows$id]
      rows$y <- ifelse(own == 1L, 0L, ifelse(stats::runif(600) < 0.2, 0L,
                                             stats::rpois(600, exp(1 + 0.3 * rows$x))))
      rows
    })
  }
  invisible(lapply(c(2, 12), function(seed) {
    rows <- panel(seed)
    raised <- character()
    fit <- withCallingHandlers(
      mixture_regression(y ~ x, rows, 2, family = "zero_inflated_poisson", id = "id",
                         class_level = "group", n_starts = 5, seed = seed),
      warning = function(w) {
        raised <<- c(raised, class(w))
        invokeRestart("muffleWarning")
      })
    expect_true("latents_boundary" %in% raised)
    empty <- which(.mixture_inflation_unsupported(fit$spec, fit$params))
    expect_length(empty, 1L)
    errors <- sqrt(diag(vcov(fit)))
    held <- grepl(sprintf("^(coefficient|logit_inflation)\\.class_%d\\.", empty), names(errors)) |
      names(errors) == sprintf("logit_inflation.class_%d", empty)
    expect_identical(sum(held), 3L)
    expect_true(all(is.na(errors[held])))
    expect_true(all(is.finite(errors[!held])))
  }))
  # The update itself, at the fitted point of seed 12, where class 1 is the
  # empty one (count mean near zero): class 2's probability is an EM fixed
  # point, not put on the floor by class 1's probability of a zero.
  rows <- panel(12)
  fit <- withCallingHandlers(
    mixture_regression(y ~ x, rows, 2, family = "zero_inflated_poisson", id = "id",
                       class_level = "group", n_starts = 5, seed = 12),
    warning = function(w) invokeRestart("muffleWarning"))
  expect_identical(which(.mixture_inflation_unsupported(fit$spec, fit$params)), 1L)
  tau <- .mixture_expectation(fit$spec, fit$params)$tau
  updated <- .mixture_update_inflation(fit$spec, fit$params, tau)
  expect_equal(updated$inflation[[2L]], fit$params$inflation[[2L]], tolerance = 1e-3)
})
