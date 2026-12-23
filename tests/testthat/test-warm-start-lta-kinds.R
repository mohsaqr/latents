# A refit offered a fit's estimates (replicate weights, the bootstrap,
# monte_carlo(); R/replicate-weights.R) starts from them in the transition
# models in continuous time and with random logits of clusters: one start,
# the fit's maximum again, the profiles in the fit's order.

skip_on_cran()

wsl_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

test_that("a continuous-time transition model starts from a fit's estimates", {
  data <- withr::with_seed(11, {
    do.call(rbind, lapply(seq_len(160L), function(unit) {
      gaps <- sample(c(0.5, 1.5), 4L, replace = TRUE)
      g <- 3 + stats::rbinom(1L, 1L, 0.4)
      state <- Reduce(function(previous, gap) {
        rate <- 0.3 * exp(0.6 * (g - 3))
        if (stats::runif(1L) < 1 - exp(-rate * gap)) 3L - previous else previous
      }, gaps, accumulate = TRUE, sample(1:2, 1L, prob = c(0.65, 0.35)))
      data.frame(id = unit, time = cumsum(c(0, gaps)), g = g,
                 y1 = stats::rnorm(5L, c(0, 3)[state]), y2 = stats::rnorm(5L, c(0, -3)[state]))
    }))
  })
  fit_to <- function(rows) {
    wsl_quiet(lta(rows, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                  time_model = "continuous", transition_covariates = "g", n_starts = 2,
                  seed = 1))
  }
  fit <- fit_to(data)
  expect_s3_class(fit, "multilpa_ct_lta")
  again <- latents:::.latents_bootstrap_refit(fit, function() fit_to(data))
  expect_true(again$warm)
  expect_identical(nrow(again$fit$starts), 1L)
  expect_equal(again$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-4)
  expect_equal(coef(again$fit), coef(fit), tolerance = 1e-3)
  # Other rows have other means and deviations of the covariate: the start
  # is carried to them and ends at the maximum their own starts find.
  part <- data[data$id <= 120L, ]
  cold <- fit_to(part)
  warm <- latents:::.latents_bootstrap_refit(fit, function() fit_to(part))
  expect_true(warm$warm)
  expect_equal(warm$fit$log_likelihood, cold$log_likelihood, tolerance = 1e-4)
  # A model with other parameters has its own starts.
  other <- latents:::.latents_bootstrap_refit(fit, function() {
    wsl_quiet(lta(data, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                  time_model = "continuous", n_starts = 2, seed = 1))
  })
  expect_false(other$warm)
})

test_that("a transition model with random logits starts from a fit's estimates", {
  data <- withr::with_seed(5, {
    n_clusters <- 24L
    size <- 8L
    n <- n_clusters * size
    cluster <- rep(seq_len(n_clusters), each = size)
    z <- stats::rnorm(n_clusters, sd = 0.9)
    do.call(rbind, lapply(seq_len(n), function(person) {
      first <- 1L + stats::rbinom(1L, 1L, stats::plogis(-0.4 + z[cluster[person]]))
      state <- Reduce(function(previous, wave) {
        if (stats::runif(1L) < 0.25) 3L - previous else previous
      }, 2:3, accumulate = TRUE, first)
      data.frame(person = person, school = sprintf("s%02d", cluster[person]), wave = 1:3,
                 y1 = stats::rnorm(3L, c(0, 2.5)[state]),
                 y2 = stats::rnorm(3L, c(0, -2.5)[state]),
                 y3 = stats::rnorm(3L, c(0, 2)[state]))
    }))
  })
  fit_to <- function(rows) {
    wsl_quiet(lta(rows, c("y1", "y2", "y3"), id = "person", time = "wave", n_profiles = 2,
                  variance_model = "equal", cluster = "school", random_logits = "initial",
                  n_starts = 1, seed = 1))
  }
  fit <- fit_to(data)
  expect_s3_class(fit, "multilpa_random_lta")
  again <- latents:::.latents_bootstrap_refit(fit, function() fit_to(data))
  expect_true(again$warm)
  expect_identical(again$fit$starts$kind, "estimates")
  expect_equal(again$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-4)
  expect_equal(again$fit$theta, fit$theta, tolerance = 1e-3)
})
