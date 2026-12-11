# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The Lanza-Tran-Bray distal outcome, three_step(method = "lanza") (ledger row
# STEP-04): the step-one fit has the outcome as a covariate of class
# membership, and the outcome's class means are its posterior-weighted means
# there (Lanza, Tran and Bray 2013; with y^2 as a second covariate, Bakk,
# Oberski and Vermunt 2016). Reference: Latent GOLD 6.1's `profile = LTB`
# output on the same step-one model (kit equivalence/step-three-lanza,
# fixtures/step-three-lanza.json, written by fixtures/make-step-three-lanza.R),
# four decimals. Mplus 9.1.1 has withdrawn AUXILIARY = (DCON) and (DCAT).
# Data: step-three-causal-dif's case c1 (lca(), 2 classes, 6 binary items,
# 1500 rows, y normal).

reference <- reference_fixture("fixtures/step-three-lanza.json")
means <- reference$means
data <- utils::read.csv(reference_data("data/step-three-causal-dif-c1.csv"))
data$y2 <- data$y^2
fit_with <- function(terms) {
  suppressMessages(lca(data, paste0("u", 1:6), n_classes = 2, n_starts = 10, seed = 1,
                       tol = 1e-12, profile_covariates = terms))
}
linear <- fit_with("y")
quadratic <- fit_with(c("y", "y2"))

test_that("the step-one models with the outcome as a covariate match Latent GOLD's", {
  for (model in c("ltb_linear", "ltb_quadratic")) {
    fit <- if (identical(model, "ltb_linear")) linear else quadratic
    expected <- means[means$model == model, , drop = FALSE]
    expect_reference(as.numeric(stats::logLik(fit)), expected$log_likelihood[[1L]],
                     reference = "Latent GOLD", covers = "lca()", key = "log_likelihood",
                     quantity = sprintf("%s: step-one log likelihood", model),
                     tolerance = 5e-5 + 1e-8, measure = "absolute",
                     note = "Latent GOLD's LL, four decimals.")
  }
})

test_that("LTB class means match Latent GOLD's profile = LTB", {
  expected <- means[means$model == "ltb_linear", , drop = FALSE]
  table <- as.data.frame(three_step(linear, data, "y", method = "lanza"))
  expect_reference(table$estimate[match(expected$class, table$class)], expected$estimate,
                   reference = "Latent GOLD", covers = "three_step()",
                   key = paste0("class_", expected$class),
                   quantity = "LTB class means of y (Cluster <- 1 + y)",
                   tolerance = max(expected$tolerance_estimate), measure = "absolute",
                   note = "Posterior-weighted means of the step-one model with y as a membership covariate.")
  # Latent GOLD's standard errors are sqrt(variance / class size), which
  # ignore that the weights are estimated; its manual recommends bootstrap
  # errors for LTB. latents reports the sandwich of the weighted means.
  expect_known_difference(table$standard_error[match(expected$class, table$class)],
                          expected$standard_error, reference = "Latent GOLD",
                          covers = "three_step()", key = paste0("class_", expected$class),
                          quantity = "LTB standard errors of the class means",
                          tolerance = max(expected$tolerance_error), measure = "absolute",
                          reason = "Latent GOLD prints sqrt(variance / class size) for LTB means, which its manual says to replace by bootstrap errors; latents gives the sandwich variance of the posterior-weighted mean.")

  quadratic_expected <- means[means$model == "ltb_quadratic", , drop = FALSE]
  with_square <- as.data.frame(three_step(quadratic, data, "y", method = "lanza"))
  # With two covariates Latent GOLD's LTB means are half the posterior-weighted
  # means (-0.1605 and 0.6511 against -0.3209 and 1.3022 here), and the means
  # of y2 halved likewise are the plausible second moments: its profile
  # appears to divide by the number of covariates.
  expect_known_difference(with_square$estimate[match(quadratic_expected$class, with_square$class)],
                          quadratic_expected$estimate, reference = "Latent GOLD",
                          covers = "three_step()", key = paste0("class_", quadratic_expected$class),
                          quantity = "LTB class means of y (Cluster <- 1 + y + y2)",
                          tolerance = max(quadratic_expected$tolerance_estimate),
                          measure = "absolute",
                          reason = "With two membership covariates Latent GOLD's profile = LTB prints half the posterior-weighted means; latents' are the posterior-weighted means, as with one covariate.",
                          agrees_with = "twice Latent GOLD's printed means")
  expect_reference(with_square$estimate[match(quadratic_expected$class, with_square$class)],
                   2 * quadratic_expected$estimate, reference = "Latent GOLD",
                   covers = "three_step()", key = paste0("class_", quadratic_expected$class),
                   quantity = "LTB class means of y (Cluster <- 1 + y + y2), twice Latent GOLD's",
                   tolerance = 2 * max(quadratic_expected$tolerance_estimate), measure = "absolute",
                   note = "Twice the printed value, so twice its rounding.")
})
