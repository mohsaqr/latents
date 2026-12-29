# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# One profile with a sampling design is a design-based mean, and
# survey::svymean() computes the same mean and its error:
#
#   a sampled unit that observed nothing, counted in its stratum
#   a stratum of one unit sampled with certainty
#   clusters as the sampled units, rows as the sampled units, and strata
#   without a finite population correction
#
# These comparisons stood in tests/testthat/ (test-m3-review-estimation.R,
# test-within-weights.R) with the tolerances they have here. The errors of the
# weighted designs agree to 1e-6: latents solves the mean by EM to `tol = 1e-12`
# and takes its sandwich at that solution, survey has the closed form.

survey_covers <- c("lpa()", "parameter_inference()")

survey_mean_errors <- function(fit) {
  subset(as.data.frame(parameter_inference(fit)), parameter == "mean")$standard_error
}

survey_two_means <- function(data, ...) {
  lpa(data, c("y", "z"), 1, model = "VVI", n_starts = 1, seed = 1, ...)
}

test_that("a sampled unit without data counts in its stratum, as in survey::svymean()", {
  skip_without_reference("survey")
  # Two strata of four sampled units from populations of eight; unit 3 of
  # stratum `a` was sampled but observed nothing.
  data <- data.frame(h = rep(c("a", "b"), each = 4L), pop = 8,
                     y = c(1, 2, NA, 4, 3, 5, 6, 9), z = c(2, 1, NA, 3, 4, 4, 7, 8))
  fit <- survey_two_means(data, strata = "h", fpc = "pop", missing = "fiml")
  design <- survey::svydesign(ids = ~1, strata = ~h, fpc = ~pop, data = data)
  reference <- c(y = unname(survey::SE(survey::svymean(~y, design, na.rm = TRUE))),
                 z = unname(survey::SE(survey::svymean(~z, design, na.rm = TRUE))))
  expect_reference(stats::setNames(survey_mean_errors(fit), c("y", "z")), reference,
                   reference = "survey", covers = survey_covers, tolerance = 1e-8,
                   measure = "relative",
                   quantity = "standard errors of two means, stratified with a sampled unit without data")
})

test_that("a unit sampled with certainty adds no variance, as in survey::svymean()", {
  skip_without_reference("survey")
  data <- data.frame(h = c("a", "b", "b", "b", "b", "c", "c", "c"),
                     pop = c(1, 8, 8, 8, 8, 6, 6, 6),
                     y = c(1, 2, 3, 4, 6, 3, 5, 9), z = c(2, 1, 5, 3, 4, 4, 7, 8))
  data$w <- data$pop / c(a = 1, b = 4, c = 3)[data$h]
  fit <- survey_two_means(data, strata = "h", fpc = "pop", weights = "w")
  design <- survey::svydesign(ids = ~1, strata = ~h, fpc = ~pop, weights = ~w, data = data)
  expect_reference(stats::setNames(survey_mean_errors(fit), c("y", "z")),
                   stats::setNames(unname(survey::SE(survey::svymean(~y + z, design))), c("y", "z")),
                   reference = "survey", covers = survey_covers, tolerance = 1e-8,
                   measure = "relative",
                   quantity = "standard errors of two means, a stratum of one unit sampled with certainty")
})

test_that("the stratified sandwich of a one-class mean is survey::svymean()'s", {
  skip_without_reference("survey")
  design_data <- withr::with_seed(7L, {
    n_clusters <- 36L
    sizes <- sample(4:9, n_clusters, replace = TRUE)
    cluster <- rep(seq_len(n_clusters), sizes)
    stratum <- rep(rep(c("a", "b", "c"), each = 12L), sizes)
    data.frame(cluster = cluster, stratum = stratum,
               population = c(a = 120, b = 40, c = 20)[stratum],
               weight = c(a = 10, b = 3.5, c = 1.5)[stratum] *
                 stats::runif(n_clusters, 0.5, 1.5)[cluster],
               y = stats::rnorm(n_clusters, sd = 0.6)[cluster] + stats::rnorm(length(cluster)) +
                 c(a = 0, b = 1, c = 2)[stratum])
  })
  # Clusters as the sampled units (Mplus TYPE = COMPLEX with STRATIFICATION, FINITE).
  clustered <- multilpa(design_data, "y", id = "cluster", n_profiles = 1,
                        n_group_classes = 1, weights = "weight", strata = "stratum",
                        fpc = "population", tol = 1e-12)
  reference <- survey::svymean(~y, survey::svydesign(
    ids = ~cluster, strata = ~stratum, fpc = ~population, weights = ~weight,
    data = design_data))
  clustered_covers <- c("multilpa()", "parameter_inference()")
  expect_reference(unname(clustered$means[1, 1]), unname(coef(reference)), reference = "survey",
                   covers = "multilpa()", tolerance = 1e-8, measure = "relative",
                   quantity = "weighted mean, clusters as the sampled units")
  expect_reference(survey_mean_errors(clustered), unname(survey::SE(reference))[1],
                   reference = "survey", covers = clustered_covers, tolerance = 1e-6,
                   measure = "relative",
                   quantity = "standard error of the mean, clusters as the sampled units, strata with a finite population correction")
  # Rows as the sampled units, and strata without a correction.
  rows <- transform(design_data, population = c(a = 2000, b = 800, c = 400)[stratum])
  single <- lpa(rows, "y", 1, weights = "weight", strata = "stratum", fpc = "population",
                tol = 1e-12)
  reference_rows <- survey::svymean(~y, survey::svydesign(
    ids = ~1, strata = ~stratum, fpc = ~population, weights = ~weight, data = rows))
  expect_reference(survey_mean_errors(single), unname(survey::SE(reference_rows))[1],
                   reference = "survey", covers = survey_covers, tolerance = 1e-6,
                   measure = "relative",
                   quantity = "standard error of the mean, rows as the sampled units, strata with a finite population correction")
  no_correction <- lpa(rows, "y", 1, weights = "weight", strata = "stratum", tol = 1e-12)
  reference_plain <- survey::svymean(~y, survey::svydesign(
    ids = ~1, strata = ~stratum, weights = ~weight, data = rows))
  expect_reference(survey_mean_errors(no_correction), unname(survey::SE(reference_plain))[1],
                   reference = "survey", covers = survey_covers, tolerance = 1e-6,
                   measure = "relative",
                   quantity = "standard error of the mean, rows as the sampled units, strata without a correction")
})
