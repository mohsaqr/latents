# mixture_regression(family = "censored_normal"): the Tobit family. The
# references (AER::tobit, Mplus) are in tests/equivalence/test-censored-regression.R;
# these are the derivatives, the invariants and the refusals.

censored_rows <- function(seed = 2, n = 300) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) < 0.4)
    latent <- ifelse(class == 1L, 0.5 + x, 3 - 0.5 * x) +
      stats::rnorm(n, sd = ifelse(class == 1L, 1, 0.7))
    data.frame(x = x, y = pmin(pmax(latent, 0), 3.5))
  })
}

censored_panel <- function(seed = 4, persons = 80) {
  withr::with_seed(seed, {
    class <- 1L + (stats::runif(persons) < 0.45)
    panel <- data.frame(id = rep(seq_len(persons), each = 4L), wave = rep(0:3, persons))
    latent <- ifelse(class[panel$id] == 1L, -0.5 + 0.1 * panel$wave, 1 + 0.6 * panel$wave)
    panel$score <- pmax(latent + stats::rnorm(nrow(panel)), 0)
    panel
  })
}

test_that("the censored-normal pieces are the derivatives of its log density", {
  y <- c(0, 0, 0.4, 1.7, 3, 3)
  bounds <- c(lower = 0, upper = 3)
  eta <- matrix(c(-0.5, 1, 0.2, 2, 2.6, 4, 0.3, -1, 1, 1.5, 3.5, 2), 6L, 2L)
  sigma2 <- c(0.8, 2)
  pieces <- latents:::.mixture_censored_pieces(y, eta, sigma2, bounds)
  at <- function(e, s2) latents:::.mixture_censored_pieces(y, e, s2, bounds, derivatives = FALSE)$log_density
  h <- 1e-5
  expect_equal(pieces$gradient, (at(eta + h, sigma2) - at(eta - h, sigma2)) / (2 * h), tolerance = 1e-8)
  expect_equal(pieces$weight, -(at(eta + h, sigma2) - 2 * at(eta, sigma2) + at(eta - h, sigma2)) / h^2,
               tolerance = 1e-4)
  in_log_sigma <- function(step) at(eta, sigma2 * exp(2 * step))
  expect_equal(pieces$score_log_sigma, (in_log_sigma(h) - in_log_sigma(-h)) / (2 * h), tolerance = 1e-8)
  expect_equal(pieces$curvature_log_sigma,
               (in_log_sigma(h) - 2 * in_log_sigma(0) + in_log_sigma(-h)) / h^2, tolerance = 1e-4)
  # The information in the mean is positive at every row: log Phi is concave.
  expect_true(all(pieces$weight > 0))
  # Far in the tail the log density stays finite (the Mills ratio in logs).
  far <- latents:::.mixture_censored_pieces(0, matrix(60), 1, bounds)
  expect_true(all(is.finite(unlist(far))))
})

test_that("the analytic scores of a censored mixture are the numerical gradient", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(c("varying", "equal"), function(variance) {
    fit <- mixture_regression(y ~ x, censored_rows(), n_classes = 2, family = "censored_normal",
                              censoring = "both", variance = variance, n_starts = 2, seed = 1,
                              max_iter = 30, vcov_type = "none")
    # Away from the maximum, where the score is not zero.
    estimate <- latents:::.mixture_pack(fit$spec, fit$params)
    theta <- estimate + withr::with_seed(1, stats::rnorm(length(estimate), sd = 0.1))
    params <- latents:::.mixture_unpack(fit$spec, theta, fit$params)
    log_likelihood <- function(t) {
      latents:::.mixture_expectation(fit$spec, latents:::.mixture_unpack(fit$spec, t, fit$params))$log_likelihood
    }
    analytic <- colSums(latents:::.mixture_unit_scores(fit$spec, params,
                                                       latents:::.mixture_expectation(fit$spec, params)))
    expect_equal(unname(analytic), numDeriv::grad(log_likelihood, theta), tolerance = 1e-6,
                 info = variance)
  }))
})

test_that("a censored fit is a model of the censored outcome", {
  data <- censored_rows()
  fit <- mixture_regression(y ~ x, data, n_classes = 2, family = "censored_normal",
                            censoring = "both", n_starts = 3, seed = 1)
  expect_identical(fit$spec$bounds, c(lower = 0, upper = 3.5))
  expect_identical(as.integer(fit$n_parameters), 7L)
  classes <- get_results(fit, "classes")
  expect_equal(unname(sqrt(fit$params$sigma2)), classes$sigma, tolerance = 1e-12)
  # No exponentiated coefficients: the coefficients are on the outcome's scale.
  expect_false("exp_estimate" %in% names(get_results(fit, "coefficients")))
  # The fitted mean is the latent mean clamped to the bounds, in expectation:
  # inside them, and between the latent mean and the nearer bound.
  means <- latents:::.mixture_class_means(fit$spec, fit$params)
  latent <- latents:::.mixture_linear_predictors(fit$spec, fit$params)
  expect_true(all(means >= 0 & means <= 3.5))
  expect_true(all(abs(means - pmin(pmax(latent, 0), 3.5)) <= abs(latent - pmin(pmax(latent, 0), 3.5)) + 1))
  draws <- simulate(fit, nsim = 2, seed = 1)
  expect_true(all(unlist(draws) >= 0 & unlist(draws) <= 3.5))
  expect_gt(mean(draws$sim_1 == 0), 0)
  predicted <- predict(fit, newdata = head(data, 4))
  expect_identical(nrow(predicted), 4L)
  # A bound only one side: the other side's values are ordinary rows.
  below <- mixture_regression(y ~ x, data, n_classes = 1, family = "censored_normal",
                              n_starts = 1, vcov_type = "none")
  expect_identical(below$spec$bounds, c(lower = 0, upper = Inf))
})

test_that("censored trajectories plot with the latent mean's band", {
  fit <- mixture_regression(score ~ wave, censored_panel(), n_classes = 2, family = "censored_normal",
                            id = "id", class_level = "group", variance = "equal",
                            n_starts = 2, seed = 1)
  expect_s3_class(plot(fit), "ggplot")
  table <- latents:::.growth_trajectory_table(fit, 0.95, latents:::.trajectory_inference(fit), n_points = 4)
  expect_true(all(table$conf_low <= table$estimate & table$estimate <= table$conf_high))
  individual <- latents:::.growth_individual_table(fit)
  expect_true(all(individual$class_mean >= 0))
})

test_that("zero-inflated trajectories plot, their mean exp(eta) (1 - pi)", {
  data <- withr::with_seed(1, {
    panel <- data.frame(id = rep(1:60, each = 4), t = rep(0:3, 60))
    class <- rep(1 + (stats::runif(60) < 0.5), each = 4)
    panel$y <- stats::rpois(240, exp(ifelse(class == 1, 0.2 + 0.1 * panel$t, 1.8 - 0.3 * panel$t))) *
      stats::rbinom(240, 1, stats::plogis(1 - 0.3 * panel$t))
    panel
  })
  fit <- mixture_regression(y ~ t, data, n_classes = 2, family = "zero_inflated_poisson", id = "id",
                            class_level = "group", inflation = "equal", inflation_covariates = ~ t,
                            n_starts = 2, seed = 1)
  expect_s3_class(plot(fit), "ggplot")
  table <- latents:::.growth_trajectory_table(fit, 0.95, latents:::.trajectory_inference(fit), n_points = 4)
  t <- 0:3
  logit <- outer(t * fit$params$inflation_slopes, stats::qlogis(fit$params$inflation), "+")
  by_hand <- as.vector(exp(cbind(1, t) %*% fit$params$beta) * (1 - stats::plogis(logit)))
  expect_equal(table$estimate, by_hand, tolerance = 1e-10)
  expect_true(all(table$conf_low <= table$estimate & table$estimate <= table$conf_high))
})

test_that("censored fits refuse what they cannot estimate", {
  data <- censored_rows(n = 60)
  # `censoring` without the family.
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, censoring = "both"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, family = "censored_normal",
                                  censoring = "sideways"),
               class = "latents_bad_argument")
  # Every value at a bound: no spread to estimate.
  expect_error(mixture_regression(y ~ x, transform(data, y = as.numeric(y > 1)), n_classes = 1,
                                  family = "censored_normal", censoring = "both"),
               class = "latents_not_identified")
  # Random effects were the gaussian family's only before the integrated
  # growth mixture; more than three are still refused.
  expect_error(mixture_regression(score ~ wave, censored_panel(persons = 20), n_classes = 2,
                                  family = "censored_normal", id = "id", class_level = "group",
                                  random = ~ wave + I(wave^2) + I(wave^3)),
               class = "latents_bad_argument")
})
