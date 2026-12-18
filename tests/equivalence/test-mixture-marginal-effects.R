# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Average marginal effects and marginal estimated values of
# mixture_regression(): get_marginal_effects() and get_marginal_means()
# (R/mixture-regression-marginal.R; ledger row REG-15). References:
#   Latent GOLD 6.1   output option `marginaleffects` on the same two-class
#                     regressions (`y <- 1 | Cluster + x1 | Cluster +
#                     f | Cluster`) of a gaussian, a Poisson and a binomial
#                     (4 trials) outcome, model-based and robust standard
#                     errors, four decimals (kit
#                     equivalence/mixture-marginal-effects,
#                     fixtures/mixture-marginal-effects.json, written by
#                     fixtures/make-mixture-marginal-effects.R).
#   marginaleffects   avg_slopes() and avg_comparisons() of the glm a
#                     one-class fit equals, delta-method errors from the
#                     glm's covariance.
# Latent GOLD weights a row's contribution to a class by its posterior
# probability and holds the weights fixed in the delta method, as latents
# does. Tolerance: half a unit of the fourth decimal plus 1e-8.

reference <- reference_fixture("fixtures/mixture-marginal-effects.json")
rows <- reference$rows
data <- utils::read.csv(reference_data("data/mixture-marginal-effects.csv"))
data$f <- factor(data$f, levels = c("a", "b", "c"))
formulas <- c(gaussian = y ~ x1 + f, poisson = cnt ~ x1 + f,
              binomial = cbind(bin, misses) ~ x1 + f)
fits <- lapply(stats::setNames(nm = names(formulas)), function(analysis) {
  suppressMessages(mixture_regression(formulas[[analysis]], data, n_classes = 2,
                                      family = analysis, n_starts = 20, seed = 1, tol = 1e-12))
})

test_that("average marginal effects and estimated values match Latent GOLD", {
  for (key in unique(paste(rows$analysis, rows$standard_errors, rows$table))) {
    expected <- rows[paste(rows$analysis, rows$standard_errors, rows$table) == key, ,
                     drop = FALSE]
    analysis <- expected$analysis[[1L]]
    robust <- identical(expected$standard_errors[[1L]], "robust")
    output <- expected$table[[1L]]
    vcov_type <- if (robust) "robust" else "observed"
    table <- if (identical(output, "effects")) {
      get_marginal_effects(fits[[analysis]], vcov_type = vcov_type)
    } else get_marginal_means(fits[[analysis]], vcov_type = vcov_type)
    hit <- match(paste(expected$class, expected$predictor, expected$level),
                 paste(table$class, table$predictor, table$level))
    keys <- paste0("class_", expected$class, ":", expected$predictor,
                   ifelse(is.na(expected$level), "", paste0("(", expected$level, ")")))
    quantity <- sprintf("%s: %s", analysis,
                        if (identical(output, "effects")) "average marginal effects" else
                          "marginal estimated values")
    expect_reference(table$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = if (identical(output, "effects")) c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()") else
                       c("get_marginal_means()", "get_marginal_means.latents_mixture_regression()"),
                     key = keys, quantity = quantity,
                     tolerance = max(expected$tolerance_estimate), measure = "absolute",
                     note = "Latent GOLD's marginaleffects output; posterior-weighted averages over the rows.")
    if (robust) {
      # Latent GOLD's robust coefficient errors equal latents' to the printed
      # four decimals on these fits (binomial x1: 0.1048 and 0.10483), and
      # its model-based marginal-effect errors equal J V J' to the last
      # decimal; its robust marginal-effect errors differ from J V_robust J'
      # by up to 0.4% (binomial, class 1, x1: 0.0131 against 0.01305), by a
      # rule its manual does not state. Hence a relative 1%.
      expect_reference(table$standard_error[hit], expected$standard_error,
                       reference = "Latent GOLD",
                       covers = if (identical(output, "effects")) c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()") else
                         c("get_marginal_means()", "get_marginal_means.latents_mixture_regression()"),
                       key = keys, quantity = sprintf("%s, robust standard errors", quantity),
                       tolerance = 1e-2, measure = "relative",
                       note = "latents' vcov_type = \"robust\" in the delta method; Latent GOLD's robust marginal-effect errors follow an undocumented rule that departs by up to 0.4%.")
      next
    }
    expect_reference(table$standard_error[hit], expected$standard_error,
                     reference = "Latent GOLD",
                     covers = if (identical(output, "effects")) c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()") else
                       c("get_marginal_means()", "get_marginal_means.latents_mixture_regression()"),
                     key = keys,
                     quantity = sprintf("%s, model-based standard errors", quantity),
                     tolerance = max(expected$tolerance_error), measure = "absolute",
                     note = "latents' vcov_type = \"observed\" in the delta method.")
  }
})

test_that("a one-class fit's effects match marginaleffects on the glm", {
  skip_if_not_installed("marginaleffects")
  one <- suppressMessages(mixture_regression(cnt ~ x1 + f, data, n_classes = 1,
                                             family = "poisson", n_starts = 1, seed = 1,
                                             tol = 1e-12))
  glm_fit <- stats::glm(cnt ~ x1 + f, family = stats::poisson(), data = data)
  slopes <- as.data.frame(marginaleffects::avg_slopes(glm_fit))
  ours <- get_marginal_effects(one, vcov_type = "observed")
  hit <- match(ifelse(slopes$term == "x1", "x1 NA", paste("f", sub(" - a$", "", slopes$contrast))),
               paste(ours$predictor, ours$level))
  keys <- paste(slopes$term, slopes$contrast)
  expect_reference(ours$estimate[hit], slopes$estimate, reference = "marginaleffects",
                   covers = c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()"), key = keys,
                   quantity = "one-class Poisson regression: average marginal effects",
                   tolerance = 1e-6, measure = "relative",
                   note = "avg_slopes() of the equivalent glm; the central difference of latents is within 2e-7 of the derivative.")
  expect_reference(ours$standard_error[hit], slopes$std.error, reference = "marginaleffects",
                   covers = c("get_marginal_effects()", "get_marginal_effects.latents_mixture_regression()"), key = keys,
                   quantity = "one-class Poisson regression: delta-method standard errors",
                   tolerance = 1e-4, measure = "relative",
                   note = "Both numerical jacobians; the glm's covariance is the inverse Fisher information, which equals the observed one under the canonical link.")
})
