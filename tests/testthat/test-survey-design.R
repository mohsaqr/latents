# Stratified designs and the finite population correction: multilpa(strata =,
# fpc =) and lpa(strata =, fpc =). The design changes the sandwich only; its
# meat is sum_h (1 - f_h) n_h / (n_h - 1) sum_i (u_hi - ubar_h)(u_hi - ubar_h)'.
# The comparisons with Mplus TYPE = COMPLEX and the survey package are in
# tests/equivalence/test-survey-design.R.

survey_data <- function(seed = 11L) {
  withr::with_seed(seed, {
    n_clusters <- 30L
    sizes <- sample(6:14, n_clusters, replace = TRUE)
    cluster <- rep(seq_len(n_clusters), sizes)
    stratum <- rep(rep(c("a", "b", "c"), each = 10L), sizes)
    class <- sample(1:2, length(cluster), replace = TRUE)
    values <- vapply(1:2, \(j) c(0, 2)[class] + stats::rnorm(n_clusters, sd = 0.4)[cluster] +
                       stats::rnorm(length(cluster)), numeric(length(cluster)))
    data.frame(cluster = cluster, stratum = stratum, one = "all",
               fraction = c(a = 0.1, b = 0.25, c = 0.5)[stratum],
               population = c(a = 100, b = 40, c = 20)[stratum],
               y1 = values[, 1L], y2 = values[, 2L])
  })
}

clustered_fit <- function(data, ...) {
  multilpa(data, c("y1", "y2"), id = "cluster", n_profiles = 2, n_group_classes = 1,
           model = "VVI", n_starts = 3, seed = 1, tol = 1e-10, ...)
}

test_that("one stratum without a correction is the cluster sandwich exactly", {
  data <- survey_data()
  plain <- parameter_inference(clustered_fit(data), vcov_type = "robust")
  design <- parameter_inference(clustered_fit(data, strata = "one"))
  expect_equal(design$standard_error, plain$standard_error, tolerance = 1e-10)
  expect_equal(attr(design, "scaling_correction"), attr(plain, "scaling_correction"),
               tolerance = 1e-10)
  # A single-level fit: the rows are the units. The scores sum to zero at the
  # maximum, which the centring within the one stratum relies on, so the fits
  # are converged tightly.
  rows <- subset(data, select = c(one, y1, y2))
  plain_rows <- lpa(rows, c("y1", "y2"), 2, model = "VVI", n_starts = 3, seed = 1,
                    tol = 1e-12)
  design_rows <- lpa(rows, c("y1", "y2"), 2, model = "VVI", n_starts = 3, seed = 1,
                     tol = 1e-12, strata = "one")
  expect_equal(parameter_inference(design_rows)$standard_error,
               parameter_inference(plain_rows, vcov_type = "robust")$standard_error,
               tolerance = 1e-10)
})

test_that("the design leaves the estimates alone and its sandwich is the stratified formula", {
  data <- survey_data()
  plain <- clustered_fit(data)
  stratified <- clustered_fit(data, strata = "stratum", fpc = "fraction")
  expect_identical(coef(stratified), coef(plain))
  observed <- attr(parameter_inference(plain, vcov_type = "observed"),
                   "covariance_unconstrained")
  robust <- parameter_inference(plain, vcov_type = "robust")
  scores <- attr(robust, "group_scores")
  stratum <- tapply(data$stratum, data$cluster, unique)[rownames(scores)]
  fraction <- c(a = 0.1, b = 0.25, c = 0.5)
  # The meat, by hand: within each stratum, the centred cross-product of the
  # cluster scores, times n_h / (n_h - 1) and 1 - f_h.
  meat <- Reduce(`+`, lapply(names(fraction), \(h) {
    block <- scores[stratum == h, , drop = FALSE]
    centred <- sweep(block, 2L, colMeans(block))
    (1 - fraction[[h]]) * nrow(block) / (nrow(block) - 1) * crossprod(centred)
  }))
  expect_equal(unname(attr(parameter_inference(stratified), "covariance_unconstrained")),
               unname(observed %*% meat %*% observed), tolerance = 1e-8)
})

test_that("a common sampling fraction scales the variance by 1 - f, and a population size is a fraction", {
  data <- survey_data()
  data$half <- 0.5
  data$none <- 0
  base <- parameter_inference(clustered_fit(data, strata = "stratum"))
  halved <- parameter_inference(clustered_fit(data, strata = "stratum", fpc = "half"))
  zero <- parameter_inference(clustered_fit(data, strata = "stratum", fpc = "none"))
  expect_equal(halved$standard_error, sqrt(0.5) * base$standard_error, tolerance = 1e-10)
  expect_equal(zero$standard_error, base$standard_error, tolerance = 1e-12)
  # Each stratum has ten clusters, so populations of 100, 40 and 20 clusters
  # are the sampling fractions 0.1, 0.25 and 0.5.
  as_fraction <- clustered_fit(data, strata = "stratum", fpc = "fraction")
  as_population <- clustered_fit(data, strata = "stratum", fpc = "population")
  expect_identical(as_population$design$fraction, as_fraction$design$fraction)
  expect_equal(unname(as_fraction$design$fraction), c(0.1, 0.25, 0.5))
  # Three strata are not one: the errors move with the strata.
  expect_false(isTRUE(all.equal(base$standard_error,
    parameter_inference(clustered_fit(data, strata = "one"))$standard_error)))
})

test_that("the design is reported, kept by update() and defaults the covariance to the sandwich", {
  data <- survey_data()
  fit <- clustered_fit(data, strata = "stratum", fpc = "fraction")
  expect_output(print(fit), "Sampling design: 3 strata \\(`stratum`\\), finite population correction \\(`fraction`\\)")
  expect_identical(update(fit, n_starts = 2)$design, fit$design)
  expect_identical(attr(parameter_inference(fit), "vcov_type"), "robust")
  expect_equal(vcov(fit), attr(parameter_inference(fit, vcov_type = "robust"), "covariance"))
  expect_null(clustered_fit(data)$design)
})

test_that("an enumeration fits every candidate with the design", {
  data <- survey_data()
  grid <- enumerate_classes(data, c("y1", "y2"), id = "cluster", n_profiles = 1:2,
                            n_group_classes = 1, model = "VVI", strata = "stratum",
                            n_starts = 3, seed = 1, tol = 1e-10)
  candidate <- get_candidate(grid, "profiles2_groups1")
  direct <- clustered_fit(data, strata = "stratum")
  expect_identical(candidate$design, direct$design)
  expect_equal(parameter_inference(candidate)$standard_error,
               parameter_inference(direct)$standard_error, tolerance = 1e-6)
  expect_error(get_results(grid, "lmr"), class = "latents_bad_argument")
})

test_that("bad designs and unsupported combinations are refused by class", {
  data <- survey_data()
  expect_error(clustered_fit(data, strata = "absent"), class = "latents_bad_argument")
  expect_error(clustered_fit(data, strata = c("stratum", "one")), class = "latents_bad_argument")
  varying <- transform(data, stratum = ifelse(seq_len(nrow(data)) %% 2 == 0, "a", "b"))
  expect_error(clustered_fit(varying, strata = "stratum"), class = "latents_bad_argument")
  lonely <- transform(data, stratum = ifelse(cluster == 1, "alone", stratum))
  expect_error(clustered_fit(lonely, strata = "stratum"), class = "latents_bad_argument")
  mixed_fraction <- transform(data, fraction = ifelse(cluster == 1, 0.2, fraction))
  expect_error(clustered_fit(mixed_fraction, strata = "stratum", fpc = "fraction"),
               class = "latents_bad_argument")
  small <- transform(data, population = 5)
  expect_error(clustered_fit(small, strata = "stratum", fpc = "population"),
               class = "latents_bad_argument")
  negative <- transform(data, fraction = -0.1)
  expect_error(clustered_fit(negative, fpc = "fraction"), class = "latents_bad_argument")
  expect_error(multilpa(data, c("y1", "y2"), id = "cluster", n_profiles = 2,
                        n_group_classes = 2, strata = "stratum"),
               class = "latents_bad_argument")
  expect_error(clustered_fit(data, strata = "stratum", centering = "person"),
               class = "latents_bad_argument")
  expect_error(enumerate_classes(data, c("y1", "y2"), id = "cluster", n_profiles = 2,
                                 n_group_classes = 1:2, strata = "stratum"),
               class = "latents_bad_argument")
  fit <- clustered_fit(data, strata = "stratum")
  expect_error(parameter_inference(fit, vcov_type = "observed"), class = "latents_bad_argument")
  expect_error(parameter_inference(fit, method = "bootstrap", iter = 2),
               class = "latents_bad_argument")
  data$outcome <- 2 * data$y1
  expect_error(three_step(fit, data, outcome = "outcome"), class = "latents_bad_argument")
})
