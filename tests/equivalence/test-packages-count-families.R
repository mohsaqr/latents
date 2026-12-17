# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-count-families.R's models with other R packages. They are
# here because those packages are not in Suggests.

count_family_fit <- function(data, vars, n_profiles = 2, ...) {
  quietly(lca(data, vars, n_profiles, count = vars, n_starts = 4, seed = 1, ...),
          "latents_single_level")
}

truncated_draw <- function(n, draw) {
  value <- draw(n)
  # Redraw the zeros until none is left: a sequence, each pass depending on
  # the one before.
  while (any(value == 0)) value[value == 0] <- draw(sum(value == 0))
  value
}

family_cases <- list(
  binomial = list(means = c(0.2, 0.7), dispersion = NULL, trials = c(10, 7, 12, 5, 9, 20)),
  beta_binomial = list(means = c(0.2, 0.7), dispersion = c(0.1, 0.3),
                       trials = c(10, 7, 12, 5, 9, 20)),
  truncated_poisson = list(means = c(0.4, 3.5), dispersion = NULL, trials = NULL),
  truncated_negative_binomial = list(means = c(0.4, 3.5), dispersion = c(0.3, 1.2),
                                     trials = NULL))

family_y <- c(1, 2, 5, 3, 1, 4)

one_class_data <- function(n = 400) {
  set.seed(21)
  trials <- sample(6:14, n, TRUE)
  data.frame(
    trials = trials,
    k = rbinom(n, trials, 0.35),
    kb = rbinom(n, trials, rbeta(n, 2, 3)),
    tp = truncated_draw(n, function(m) rpois(m, 1.4)),
    tn = truncated_draw(n, function(m) rnbinom(m, size = 2.5, mu = 2.2)))
}

test_that("the beta-binomial density equals VGAM::dbetabinom", {
  skip_if_not_installed("VGAM")
  size <- family_cases$binomial$trials
  expect_equal(
    latents:::.latents_count_family_log_density(family_y, "beta_binomial", c(0.2, 0.7),
                                      c(0.1, 0.3), size),
    cbind(VGAM::dbetabinom(family_y, size, prob = 0.2, rho = 0.1, log = TRUE),
          VGAM::dbetabinom(family_y, size, prob = 0.7, rho = 0.3, log = TRUE)),
    tolerance = 1e-10)
})

test_that("one-class fits equal VGAM's beta-binomial and positive Poisson", {
  skip_if_not_installed("VGAM")
  data <- one_class_data()
  beta_binomial <- count_family_fit(data, "kb", 1, count_model = "beta_binomial",
                                    count_trials = "trials")
  reference <- VGAM::vglm(cbind(kb, trials - kb) ~ 1, VGAM::betabinomial, data = data)
  expect_equal(beta_binomial$log_likelihood, as.numeric(logLik(reference)),
               tolerance = 1e-6)
  expect_equal(unname(c(beta_binomial$count_means[1L, "kb"],
                        beta_binomial$count_dispersion[1L, "kb"])),
               unname(plogis(coef(reference))), tolerance = 1e-4)
  poisson <- count_family_fit(data, "tp", 1, count_model = "truncated_poisson")
  reference <- VGAM::vglm(tp ~ 1, VGAM::pospoisson, data = data)
  expect_equal(poisson$log_likelihood, as.numeric(logLik(reference)), tolerance = 1e-6)
  expect_equal(unname(poisson$count_means[1L, "tp"]), unname(exp(coef(reference))),
               tolerance = 1e-4)
})
