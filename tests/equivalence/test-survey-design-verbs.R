# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Complex-survey estimation beyond the profile model (EST-04):
# mixture_regression(), lta() and fmm() with strata =, fpc = and
# subpopulation =, the subpopulation of lpa() and multilpa(), and replicate
# weights (replicate_weights =, replicate_scale =).
# References:
#   survey          svyglm() under svydesign(ids, strata, weights, fpc): a
#                   one-class regression is the design-weighted regression and
#                   its linearization errors are the sandwich's; subset() of
#                   the design is the subpopulation (domain) analysis;
#                   svymean() of a domain for the one-class profile model;
#                   as.svrepdesign() and withReplicates() (mse = TRUE) for the
#                   replicate weights; svytotal() of the unit scores under the
#                   stratified design is the meat itself (a transition model).
# The comparisons with Mplus TYPE = COMPLEX are in
# test-survey-design-verbs-mplus.R.
# Tolerances against survey are algebraic: coefficients 1e-8 (both programs
# iterate to their own tolerance), their errors 1e-7 (latents differentiates
# the score numerically; the largest difference seen is 1.2e-9, the Poisson
# regression), subpopulation means and their errors 1e-10, replicate errors
# 1e-8, the sandwich of the transition model 1e-10 of its scale (seen: 2e-16).

clustered <- utils::read.csv(reference_data("data/strata-clustered.csv"))
clustered$inside <- clustered$y3 > -0.8
rows <- utils::read.csv(reference_data("data/strata-rows.csv"))

test_that("a one-class regression under a design is survey's svyglm(), a subpopulation included", {
  skip_if_not_installed("survey")
  design <- survey::svydesign(ids = ~cluster, strata = ~stratum, weights = ~w, fpc = ~sf,
                              data = clustered, nest = TRUE)
  compare <- function(fit, reference, what, covers = "mixture_regression()") {
    ours <- as.data.frame(get_results(fit, "coefficients"))
    ours <- ours[match(names(stats::coef(reference)), ours$term), ]
    expect_reference(ours$estimate, unname(stats::coef(reference)), reference = "survey",
                     covers = covers, quantity = paste("regression coefficients,", what),
                     tolerance = 1e-8, key = ours$term)
    expect_reference(ours$std_error, unname(survey::SE(reference)), reference = "survey",
                     covers = covers, tolerance = 1e-7, key = ours$term,
                     quantity = paste("design-based errors of regression coefficients,", what))
  }
  whole <- mixture_regression(y1 ~ y2 + y3, clustered, n_classes = 1, id = "cluster",
                              strata = "stratum", fpc = "sf", weights = "w", tol = 1e-12)
  compare(whole, survey::svyglm(y1 ~ y2 + y3, design),
          "strata, clusters, weights and fpc")
  domain <- mixture_regression(y1 ~ y2 + y3, clustered, n_classes = 1, id = "cluster",
                               strata = "stratum", fpc = "sf", weights = "w",
                               subpopulation = "inside", tol = 1e-12)
  compare(domain, survey::svyglm(y1 ~ y2 + y3, subset(design, inside)),
          "a subpopulation of the stratified cluster sample")
  # Rows as the sampled units, population sizes, a count outcome.
  rows$count <- as.integer(round(exp(0.3 + 0.2 * pmax(pmin(rows$y2, 3), -3))))
  rows$w <- rows$npop / as.vector(table(rows$stratum)[as.character(rows$stratum)])
  row_design <- survey::svydesign(ids = ~1, strata = ~stratum, fpc = ~npop, weights = ~w,
                                  data = rows)
  poisson <- mixture_regression(count ~ y1, rows, n_classes = 1, family = "poisson",
                                strata = "stratum", fpc = "npop", weights = "w",
                                tol = 1e-12)
  compare(poisson, survey::svyglm(count ~ y1, row_design, family = stats::quasipoisson()),
          "a weighted Poisson regression of stratified rows with population sizes")
})

test_that("a one-class profile model of a subpopulation is survey's domain mean", {
  skip_if_not_installed("survey")
  # A domain that leaves whole clusters out as well as rows.
  clustered$domain <- clustered$inside & clustered$cluster %% 4L != 0L
  design <- survey::svydesign(ids = ~cluster, strata = ~stratum, weights = ~w, fpc = ~sf,
                              data = clustered, nest = TRUE)
  fit <- multilpa(clustered, c("y1", "y2", "y3"), id = "cluster", n_profiles = 1,
                  n_group_classes = 1, model = "VVI", strata = "stratum", fpc = "sf",
                  weights = "w", subpopulation = "domain", tol = 1e-12)
  ours <- subset(as.data.frame(parameter_inference(fit)), parameter == "mean")
  means <- survey::svymean(~y1 + y2 + y3, subset(design, domain))
  expect_reference(ours$estimate, unname(stats::coef(means)), reference = "survey",
                   covers = "multilpa()", quantity = "one-class means of a subpopulation",
                   tolerance = 1e-10, key = ours$term)
  expect_reference(ours$standard_error, unname(survey::SE(means)), reference = "survey",
                   covers = c("multilpa()", "parameter_inference()"), tolerance = 1e-10,
                   key = ours$term,
                   quantity = "design-based error of a subpopulation mean, svymean(subset())")
})

test_that("replicate weights reproduce survey's replicate variance of means and variances", {
  skip_if_not_installed("survey")
  rows$w <- rows$npop / as.vector(table(rows$stratum)[as.character(rows$stratum)])
  design <- survey::svydesign(ids = ~1, strata = ~stratum, weights = ~w, data = rows)
  jackknife <- survey::as.svrepdesign(design, type = "JKn", compress = FALSE, mse = TRUE)
  weights <- matrix(as.vector(as.matrix(stats::weights(jackknife, type = "analysis"))),
                    nrow = nrow(rows))
  columns <- sprintf("rw%03d", seq_len(ncol(weights)))
  replicated <- cbind(rows, structure(as.data.frame(weights), names = columns))
  fit <- lpa(replicated, c("y1", "y2", "y3"), 1, model = "VVI", weights = "w", tol = 1e-12,
             replicate_weights = columns,
             replicate_scale = jackknife$scale * jackknife$rscales)
  ours <- as.data.frame(parameter_inference(fit))
  moments <- survey::withReplicates(jackknife, function(w, data) {
    values <- as.matrix(data[c("y1", "y2", "y3")])
    centre <- colSums(w * values) / sum(w)
    c(centre, colSums(w * sweep(values, 2L, centre)^2) / sum(w))
  })
  expect_reference(c(subset(ours, parameter == "mean")$standard_error,
                     subset(ours, parameter == "variance")$standard_error),
                   unname(survey::SE(moments)), reference = "survey",
                   covers = c("lpa()", "parameter_inference()"), tolerance = 1e-8,
                   key = c(paste("mean", c("y1", "y2", "y3")),
                           paste("variance", c("y1", "y2", "y3"))),
                   quantity = paste("stratified jackknife (JKn) replicate errors of one-class",
                                    "means and variances, withReplicates(mse = TRUE)"))
})

test_that("a transition model's stratified meat is survey's variance of the total of its unit scores", {
  skip_if_not_installed("survey")
  # Occasions in rows: the clusters of the stratified sample as persons, the
  # first two rows of each as occasions.
  occasion <- stats::ave(seq_len(nrow(clustered)), clustered$cluster, FUN = seq_along)
  long <- clustered[occasion <= 6L, ]
  long$person <- paste(long$cluster, (occasion[occasion <= 6L] - 1L) %/% 2L)
  long$time <- (occasion[occasion <= 6L] - 1L) %% 2L + 1L
  fit <- lta(long, c("y1", "y2"), id = "person", n_profiles = 2, time = "time",
             cluster = "cluster", strata = "stratum", fpc = "sf", n_starts = 10, seed = 1)
  robust <- lta(long, c("y1", "y2"), id = "person", n_profiles = 2, time = "time",
                cluster = "cluster", n_starts = 10, seed = 1)
  inference <- latents:::.lta_inference(robust, "robust")
  # One row per cluster already, or one per person to be summed.
  scores <- inference$group_scores
  if (nrow(scores) != robust$designs$cluster$n) {
    scores <- rowsum(scores, robust$designs$cluster$index)
  }
  first <- match(seq_len(nrow(scores)), robust$designs$cluster$index[robust$group_index])
  units <- data.frame(one = 1, stratum = long$stratum[first], sf = long$sf[first],
                      stats::setNames(as.data.frame(scores), sprintf("s%02d", seq_len(ncol(scores)))))
  design <- survey::svydesign(ids = ~1, strata = ~stratum, fpc = ~sf, weights = ~one,
                              data = units)
  total <- survey::svytotal(stats::reformulate(grep("^s[0-9]", names(units), value = TRUE)),
                            design)
  bread <- solve(inference$information)
  by_survey <- bread %*% unclass(stats::vcov(total)) %*% bread
  ours <- stats::vcov(fit)
  expect_reference(as.vector(ours), as.vector(by_survey), reference = "survey",
                   covers = c("lta()", "parameter_inference()"), tolerance = 1e-10,
                   measure = "scaled",
                   quantity = paste("stratified cluster sandwich of a transition model,",
                                    "bread x svytotal() variance of the unit scores x bread"))
})
