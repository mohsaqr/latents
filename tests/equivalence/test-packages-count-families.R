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
  skip_without_reference("VGAM")
  size <- family_cases$binomial$trials
  cells <- list(sprintf("y = %d of %d", family_y, size), c("class_1", "class_2"))
  # One density evaluated by two programs at the same parameters: rounding only.
  expect_reference(
    matrix(latents:::.latents_count_family_log_density(family_y, "beta_binomial", c(0.2, 0.7),
                                                       c(0.1, 0.3), size), length(family_y), dimnames = cells),
    matrix(c(VGAM::dbetabinom(family_y, size, prob = 0.2, rho = 0.1, log = TRUE),
             VGAM::dbetabinom(family_y, size, prob = 0.7, rho = 0.3, log = TRUE)), length(family_y),
           dimnames = cells),
    reference = "VGAM", covers = "lca()", quantity = "beta-binomial log density", tolerance = 1e-10,
    measure = "relative",
    note = "Package side: the internal count density (.latents_count_family_log_density) of lca(count = , count_model = \"beta_binomial\").")
})

test_that("one-class fits equal VGAM's beta-binomial and positive Poisson", {
  skip_without_reference("VGAM")
  data <- one_class_data()
  beta_binomial <- count_family_fit(data, "kb", 1, count_model = "beta_binomial",
                                    count_trials = "trials")
  reference <- VGAM::vglm(cbind(kb, trials - kb) ~ 1, VGAM::betabinomial, data = data)
  # 1e-6 on the maxima and 1e-4 on the estimates, the original tolerances: two
  # programs' optimisers.
  expect_reference(beta_binomial$log_likelihood, as.numeric(logLik(reference)), reference = "VGAM",
                   covers = "lca()", quantity = "log likelihood, one-class beta-binomial",
                   tolerance = 1e-6, measure = "relative")
  expect_reference(unname(c(beta_binomial$count_means[1L, "kb"], beta_binomial$count_dispersion[1L, "kb"])),
                   unname(plogis(coef(reference))), reference = "VGAM", covers = "lca()",
                   quantity = "one-class beta-binomial estimates", tolerance = 1e-4, measure = "relative",
                   key = c("probability", "dispersion (rho)"))
  poisson <- count_family_fit(data, "tp", 1, count_model = "truncated_poisson")
  reference <- VGAM::vglm(tp ~ 1, VGAM::pospoisson, data = data)
  expect_reference(poisson$log_likelihood, as.numeric(logLik(reference)), reference = "VGAM",
                   covers = "lca()", quantity = "log likelihood, one-class zero-truncated Poisson",
                   tolerance = 1e-6, measure = "relative")
  expect_reference(unname(poisson$count_means[1L, "tp"]), unname(exp(coef(reference))), reference = "VGAM",
                   covers = "lca()", quantity = "one-class zero-truncated Poisson rate", tolerance = 1e-4,
                   measure = "relative")
})
