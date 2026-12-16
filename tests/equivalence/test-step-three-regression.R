# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Step three with a regression inside each class and count outcomes:
# three_step(covariates =, family =) (R/three-step-regression.R; ledger rows
# STEP-06 and STEP-07). References, from the kit
# equivalence/step-three-regression (fixtures/step-three-regression.json,
# written by fixtures/make-step-three-regression.R):
#   Mplus 9.1.1 Demo   manual three-step on latents' BCH weights (TRAINING,
#                      MLR) and on the modal class with logits fixed at
#                      latents' classification errors (`c ON x`,
#                      `%c#k% y ON x`; ML with the observed information and
#                      MLR); SAVEDATA RESULTS precision where it can be
#                      matched, the printed three decimals otherwise.
#   Latent GOLD 6.1    Step3 on latents' posteriors: `step3 modal bch` and
#                      `step3 modal ml simultaneous`, model-based and robust
#                      standard errors, four decimals.
# Cases: a (lca(), 2 classes, 1200 rows; y normal on x1 and x2, cnt Poisson
# on x1, nbc negative binomial on x1, cnt Poisson without covariates) and b
# (lpa(), 3 profiles, 1500 rows; y normal on x).
# Tolerances: half a unit of the reference's last printed place plus 1e-8
# (1e-6 on the eight-digit saved Mplus values, the programs' own
# convergence). Standard errors: Mplus's MLR has no small-sample factor, so
# latents' vcov_type = "independent" is compared after sqrt((n - 1) / n);
# Latent GOLD's robust errors carry n / (n - 1) as latents' do; model-based
# errors of the ML model against vcov_type = "observed".

reference <- reference_fixture("fixtures/step-three-regression.json")
parameters <- reference$parameters
analyses <- reference$analyses
quiet <- function(expr) suppressMessages(expr)
case_data <- lapply(c(a = "a", b = "b"), function(case) {
  utils::read.csv(reference_data(sprintf("data/step-three-regression-%s.csv", case)))
})
fits <- list(
  a = quiet(lca(case_data$a, paste0("u", 1:6), n_classes = 2, n_starts = 10, seed = 1, tol = 1e-12)),
  b = quiet(lpa(case_data$b, c("i1", "i2"), n_profiles = 3, model = "VVI", n_starts = 10,
                seed = 1, tol = 1e-12)))

ours <- function(analysis, method, vcov_type, contrast = "none") {
  row <- analyses[analyses$name == analysis, ]
  covariates <- strsplit(row$covariates, " ", fixed = TRUE)[[1L]]
  as.data.frame(three_step(fits[[row$case]], case_data[[row$case]], row$outcome,
                           covariates = covariates[nzchar(covariates)], family = row$family,
                           method = method, vcov_type = vcov_type, contrast = contrast))
}

# latents' estimate and standard error on the reference's parameterization.
match_ours <- function(table, expected, analysis) {
  if (!"term" %in% names(table)) {
    # No covariates: class means; the references print log means.
    hit <- match(expected$class, table$class)
    return(list(estimate = log(table$estimate[hit]),
                standard_error = table$standard_error[hit] / table$estimate[hit]))
  }
  hit <- match(paste(expected$class, expected$term), paste(table$class, table$term))
  list(estimate = table$estimate[hit], standard_error = table$standard_error[hit])
}

compare <- function(source, method, errors, vcov_type, error_factor = function(n) 1) {
  rows <- parameters[parameters$reference == source & parameters$method == method &
                       parameters$standard_errors == errors, , drop = FALSE]
  for (analysis in unique(rows$analysis)) {
    expected <- rows[rows$analysis == analysis, , drop = FALSE]
    table <- ours(analysis, method, vcov_type)
    got <- match_ours(table, expected, analysis)
    n <- nrow(case_data[[analyses$case[analyses$name == analysis]]])
    keys <- paste0("class_", expected$class, ":", expected$term)
    note <- sprintf("%s %s %s standard errors; latents vcov_type = \"%s\".", source, method,
                    errors, vcov_type)
    # One declaration per printed precision: the tolerance is one number.
    for (tolerance in unique(expected$tolerance_estimate)) {
      at <- expected$tolerance_estimate == tolerance
      expect_reference(got$estimate[at], expected$estimate[at], reference = source,
                       covers = "three_step()", key = keys[at],
                       quantity = sprintf("%s: %s estimates", analysis, method),
                       tolerance = tolerance, measure = "absolute", note = note)
    }
    for (tolerance in unique(expected$tolerance_error)) {
      at <- expected$tolerance_error == tolerance
      expect_reference(got$standard_error[at] * error_factor(n), expected$standard_error[at],
                       reference = source, covers = "three_step()", key = keys[at],
                       quantity = sprintf("%s: %s %s standard errors", analysis, method, errors),
                       tolerance = tolerance, measure = "absolute", note = note)
    }
  }
}

test_that("BCH class regressions match Mplus's manual BCH (TRAINING)", {
  compare("Mplus", "bch", "robust", "independent", function(n) sqrt((n - 1) / n))
})

test_that("BCH class regressions match Latent GOLD's step3 bch", {
  compare("Latent GOLD", "bch", "robust", "independent")
})

test_that("ML class regressions match Mplus's manual ML step three", {
  compare("Mplus", "ml", "observed", "observed")
  compare("Mplus", "ml", "robust", "independent", function(n) sqrt((n - 1) / n))
})

test_that("ML class regressions match Latent GOLD's step3 ml", {
  compare("Latent GOLD", "ml", "model-based", "observed")
  compare("Latent GOLD", "ml", "robust", "independent")
})

test_that("the per-term Wald test of equal class coefficients matches Latent GOLD's Wald(=)", {
  rows <- parameters[parameters$reference == "Latent GOLD" & parameters$standard_errors == "robust" &
                       !is.na(parameters$wald_equal) & parameters$term != "residual_variance" &
                       parameters$term != "dispersion", , drop = FALSE]
  for (key in unique(paste(rows$analysis, rows$method))) {
    expected <- rows[paste(rows$analysis, rows$method) == key, , drop = FALSE]
    analysis <- expected$analysis[[1L]]
    method <- expected$method[[1L]]
    table <- ours(analysis, method, "independent", contrast = "overall")
    covariate_free <- !"term" %in% names(table)
    got <- if (covariate_free) table$statistic else table$statistic[match(expected$term, table$term)]
    if (covariate_free && identical(method, "bch")) {
      # Without covariates a BCH count outcome takes the weighted-mean path:
      # its test is on the class means, Latent GOLD's on the log means.
      expect_known_difference(got, expected$wald_equal, reference = "Latent GOLD",
                              covers = "three_step()", key = expected$term,
                              quantity = sprintf("%s: %s Wald test of equal classes", analysis, method),
                              tolerance = 5e-5,
                              reason = "latents tests the BCH class means of a covariate-free outcome on their own scale; Latent GOLD tests the log means of a Poisson outcome.")
      next
    }
    # Four printed decimals, and a statistic built from standard errors that
    # agree with Latent GOLD's to their own four printed decimals: a relative
    # 1e-6 in the errors is 2e-6 in the statistic, 2.7e-4 at Wald 134.6
    # (b_y, BCH). So the larger of half a printed unit and a relative 1e-5.
    tolerance <- pmax(5e-5 + 1e-8, 1e-5 * abs(expected$wald_equal))
    for (i in seq_along(got)) { # one scalar tolerance per statistic
      expect_reference(got[[i]], expected$wald_equal[[i]], reference = "Latent GOLD",
                       covers = "three_step()", key = expected$term[[i]],
                       quantity = sprintf("%s: %s Wald test of equal classes", analysis, method),
                       tolerance = tolerance[[i]], measure = "absolute",
                       note = "latents' contrast = \"overall\" with vcov_type = \"independent\"; Latent GOLD's robust Wald(=), four decimals.")
    }
  }
})

test_that("the ML step-three log likelihood matches Mplus", {
  for (analysis in analyses$name) {
    row <- analyses[analyses$name == analysis, ]
    covariates <- strsplit(row$covariates, " ", fixed = TRUE)[[1L]]
    covariates <- covariates[nzchar(covariates)]
    data <- case_data[[row$case]]
    pieces <- latents:::.multilpa_level_assignments(fits[[row$case]], "individuals")
    design <- cbind(`(Intercept)` = 1, as.matrix(data[covariates]))
    fitted <- latents:::.step3_regression_fit(pieces, data[[row$outcome]], design, row$family,
                                              "ml", "varying", "observed")
    mplus <- parameters$log_likelihood[parameters$reference == "Mplus" &
                                         parameters$analysis == analysis &
                                         parameters$method == "ml"][[1L]]
    expect_reference(fitted$log_likelihood, mplus, reference = "Mplus", covers = "three_step()",
                     quantity = sprintf("%s: ML step-three log likelihood", analysis),
                     tolerance = 5e-4 + 1e-8, measure = "absolute",
                     note = "Package side: the internal fit behind three_step(method = 'ml', covariates =).")
  }
})

test_that("the ML step-three log likelihood matches Latent GOLD", {
  for (analysis in analyses$name) {
    row <- analyses[analyses$name == analysis, ]
    covariates <- strsplit(row$covariates, " ", fixed = TRUE)[[1L]]
    covariates <- covariates[nzchar(covariates)]
    data <- case_data[[row$case]]
    pieces <- latents:::.multilpa_level_assignments(fits[[row$case]], "individuals")
    design <- cbind(`(Intercept)` = 1, as.matrix(data[covariates]))
    fitted <- latents:::.step3_regression_fit(pieces, data[[row$outcome]], design, row$family,
                                              "ml", "varying", "observed")
    lg <- parameters$log_likelihood[parameters$reference == "Latent GOLD" &
                                      parameters$analysis == analysis &
                                      parameters$method == "ml"][[1L]]
    expect_reference(fitted$log_likelihood, lg, reference = "Latent GOLD", covers = "three_step()",
                     quantity = sprintf("%s: ML step-three log likelihood", analysis),
                     tolerance = 5e-5 + 1e-8, measure = "absolute",
                     note = "Package side: the internal fit behind three_step(method = 'ml', covariates =).")
  }
})
