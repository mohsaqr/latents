# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Stratified designs and the finite population correction,
# multilpa(strata =, fpc =) and lpa(strata =, fpc =), whose sandwich has the
# meat sum_h (1 - f_h) n_h / (n_h - 1) sum_i (u_hi - ubar_h)(u_hi - ubar_h)'.
# References:
#   Mplus 9.1.1     TYPE = COMPLEX MIXTURE, ESTIMATOR = MLR, with
#                   STRATIFICATION, CLUSTER, WEIGHT and FINITE (SFRACTION and
#                   POPULATION), four cases (equivalence/mplus-complex-strata,
#                   s01-s04); values from SAVEDATA RESULTS, stored in
#                   fixtures/survey-design-mplus.json by
#                   fixtures/make-survey-design-mplus.R.
#   survey          svymean() under svydesign(ids, strata, weights, fpc): the
#                   one-class model's means and variances are design-weighted
#                   means, and their linearization errors are the sandwich's;
#                   svytotal() of the unit scores under the stratified design
#                   is the meat itself.
# Tolerances: Mplus writes 8 significant digits, so its log likelihood (about
# -2000) carries 5e-5 of rounding. Both programs stop EM on the likelihood: at
# Mplus's and at latents' s01 estimates the log likelihood is the same to
# 1e-10, yet the estimates differ by up to 3e-6 along flat directions; the
# estimates are compared at 1e-5 and the standard errors and scaling
# corrections, which move with them, at 5e-6. Against survey the comparison
# is algebraic: the means at 1e-10, the variances (a numerical Hessian behind
# their errors) at 1e-8, the meat at 1e-12 of its scale.

mplus_strata <- reference_fixture("fixtures/survey-design-mplus.json")
clustered <- utils::read.csv(reference_data("data/strata-clustered.csv"))
rows <- utils::read.csv(reference_data("data/strata-rows.csv"))
indicators <- c("y1", "y2", "y3")

fit_case <- function(case) {
  data <- if (identical(case$data, "strata-rows.csv")) rows else clustered
  arguments <- list(data = data, vars = indicators, n_profiles = case$n_profiles,
                    model = "VVI", strata = "stratum",
                    fpc = if (is.na(case$fpc)) NULL else case$fpc,
                    weights = if (is.na(case$weights)) NULL else case$weights,
                    n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  if (is.na(case$id)) do.call(lpa, arguments) else
    do.call(multilpa, c(arguments, list(id = case$id, n_group_classes = 1L)))
}

# latents' estimates and errors in the fixture's shape, its classes numbered
# as Mplus's by the mean of y1; [c#1] is log(p1 / p2) with its delta-method
# error.
strata_long <- function(fit, mplus) {
  inference <- as.data.frame(parameter_inference(fit))
  moments <- subset(inference, parameter %in% c("mean", "variance"))
  moments$class <- as.integer(sub("profile_", "", moments$outcome))
  mplus_y1 <- subset(mplus, parameter == "mean" & indicator == "y1")
  ours_y1 <- subset(moments, parameter == "mean" & term == "y1")
  order <- vapply(mplus_y1$estimate,
                  \(value) ours_y1$class[which.min(abs(ours_y1$estimate - value))], integer(1))
  expect_false(anyDuplicated(order) > 0L)
  out <- data.frame(parameter = moments$parameter, class = match(moments$class, order),
                    indicator = moments$term, estimate = moments$estimate,
                    standard_error = moments$standard_error)
  if (length(order) == 2L) {
    first <- subset(inference, parameter == "probability" & level == "profile" &
                      outcome == sprintf("profile_%d", order[[1L]]))
    p <- first$estimate
    out <- rbind(out, data.frame(parameter = "logit", class = 1L, indicator = NA_character_,
                                 estimate = stats::qlogis(p),
                                 standard_error = first$standard_error / (p * (1 - p))))
  }
  out
}

test_that("strata, weights and the finite population correction reproduce Mplus TYPE = COMPLEX", {
  cases <- mplus_strata$cases
  invisible(lapply(seq_len(nrow(cases)), \(i) {
    case <- cases[i, ]
    fit <- fit_case(case)
    inference <- parameter_inference(fit)
    mplus <- subset(mplus_strata$values, case == cases$case[[i]])
    ours <- strata_long(fit, mplus)
    key <- \(table) paste(table$parameter, table$class, ifelse(is.na(table$indicator), "", table$indicator))
    ours <- ours[match(key(mplus), key(ours)), ]
    labels <- paste(case$case, key(mplus))
    covers <- if (is.na(case$id)) c("lpa()", "parameter_inference()") else
      c("multilpa()", "parameter_inference()")
    expect_reference(ours$estimate, mplus$estimate, reference = "Mplus", covers = covers,
                     quantity = "estimates under a stratified design", tolerance = 1e-5,
                     key = labels)
    expect_reference(ours$standard_error, mplus$standard_error, reference = "Mplus",
                     covers = covers, tolerance = 5e-6, key = labels,
                     quantity = paste("design-based standard errors: strata,",
                                      "clusters, weights, finite population correction"))
    statistics <- subset(mplus_strata$fit, case == cases$case[[i]])
    expect_reference(fit$log_likelihood, statistics$log_likelihood, reference = "Mplus",
                     covers = covers, quantity = "pseudo log likelihood", tolerance = 5e-5,
                     key = case$case)
    expect_reference(attr(inference, "scaling_correction"), statistics$scaling_correction,
                     reference = "Mplus", covers = covers, tolerance = 5e-6, key = case$case,
                     quantity = "MLR scaling correction under a stratified design")
  }))
})

test_that("a one-class stratified fit is survey's design-based mean and variance", {
  skip_if_not_installed("survey")
  case <- subset(mplus_strata$cases, case == "s04")
  fit <- fit_case(case)
  ours <- as.data.frame(parameter_inference(fit))
  design <- survey::svydesign(ids = ~cluster, strata = ~stratum, weights = ~w, fpc = ~sf,
                              data = clustered, nest = TRUE)
  means <- survey::svymean(~y1 + y2 + y3, design)
  centre <- stats::coef(means)
  squares <- update(design, v1 = (clustered$y1 - centre[["y1"]])^2,
                    v2 = (clustered$y2 - centre[["y2"]])^2,
                    v3 = (clustered$y3 - centre[["y3"]])^2)
  variances <- survey::svymean(~v1 + v2 + v3, squares)
  mean_rows <- subset(ours, parameter == "mean")
  variance_rows <- subset(ours, parameter == "variance")
  expect_reference(mean_rows$estimate, unname(centre), reference = "survey",
                   covers = "multilpa()", quantity = "one-class means, svymean()",
                   tolerance = 1e-10, key = mean_rows$term)
  expect_reference(mean_rows$standard_error, unname(survey::SE(means)), reference = "survey",
                   covers = c("multilpa()", "parameter_inference()"), tolerance = 1e-10,
                   quantity = "stratified, weighted, fpc-corrected error of a mean",
                   key = mean_rows$term)
  expect_reference(variance_rows$estimate, unname(stats::coef(variances)), reference = "survey",
                   covers = "multilpa()", quantity = "one-class variances, svymean()",
                   tolerance = 1e-10, key = variance_rows$term)
  expect_reference(variance_rows$standard_error, unname(survey::SE(variances)),
                   reference = "survey", covers = c("multilpa()", "parameter_inference()"),
                   tolerance = 1e-8, key = variance_rows$term,
                   quantity = "stratified, weighted, fpc-corrected error of a variance")
})

test_that("the stratified meat is survey's variance of the total of the unit scores", {
  skip_if_not_installed("survey")
  fit <- fit_case(subset(mplus_strata$cases, case == "s02"))
  inference <- parameter_inference(fit)
  scores <- attr(inference, "group_scores_conditioned")
  # One row per cluster: its stratum, sampling fraction and score; weight one,
  # as the scores already carry the sampling weights.
  first <- match(as.integer(rownames(scores)), clustered$cluster)
  units <- data.frame(one = 1, stratum = clustered$stratum[first], sf = clustered$sf[first],
                      scores)
  score_names <- setdiff(names(units), c("one", "stratum", "sf"))
  design <- survey::svydesign(ids = ~1, strata = ~stratum, fpc = ~sf, weights = ~one,
                              data = units)
  total <- survey::svytotal(stats::reformulate(score_names), design)
  meat <- latents:::.latents_design_meat(
    scores, list(stratum = as.character(units$stratum), fraction = fit$design$fraction))
  expect_reference(as.vector(meat), as.vector(unclass(stats::vcov(total))),
                   reference = "survey", covers = "parameter_inference()",
                   quantity = "meat of the stratified sandwich, svytotal() of the unit scores",
                   tolerance = 1e-12, measure = "scaled")
})
