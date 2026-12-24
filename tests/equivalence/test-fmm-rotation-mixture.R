# Rotation of exploratory factor mixtures with covariates, of the exploratory
# models of Clark et al. (2013) and under a sampling design
# (R/factor-rotation-models.R): rotated loadings, factor correlations, factor
# covariances and means, regressions of the rotated factors and their
# delta-method standard errors against stored references (written from the
# factor-rotation-mixture kit by fixtures/make-fmm-rotation-mixture.R).
# Nothing here reruns Mplus or Latent GOLD. The mixture of factor analysers
# without covariates is in test-fmm-rotation.R.
#
# What each program can state:
#
# * Mplus 9.1.1, ESEM with one class: `f1-f2 BY y1-y6 (*1); f1-f2 ON x1 x2;
#   y3 ON x1;` (regressions of the rotated factors and a direct effect), and
#   the same model without covariates under TYPE = COMPLEX with
#   STRATIFICATION, WEIGHT and FINITE. RESULTS files, eight digits.
# * Mplus User's Guide example 5.24 (Mplus 8.8), as posted: an EFA with
#   covariates and direct effects, 500 rows, eight indicators, three decimals.
# * Mplus 9.1.1, TYPE = COMPLEX MIXTURE EFA 2 2: two classes under a design,
#   each class's loadings rotated on their own. Printed output, three
#   decimals, correlation metric.
# * Mplus 9.1.1, multiple-group ESEM (GROUPING): loadings equal across two
#   known groups, the factors of the first group with variance one and those
#   of the second free. A mixture with latent classes is another model, so
#   what is compared is the rotation: Mplus's rotated solution is put in
#   reference-indicator form and rotated again by fmm()'s rule, which returns
#   Mplus's solution. Mplus does not standardize the rows in this model
#   (ROWSTANDARDIZATION = COVARIANCE gives the same output), so the rule is
#   compared with `standardize = "none"`.
# * Latent GOLD 6.1, `rotation`: one class with covariates, two classes with
#   a covariate of the classes, class-specific loadings (FMM-4), and survey
#   designs (stratumid, samplingweight, populationsize). Latent GOLD rotates
#   the loadings as they are (`standardize = "none"`).
#
# What no program states, and what is compared instead:
#
# * Mplus refuses ESEM factors in a mixture ("The use of EFA factors (ESEM)
#   is not allowed with TYPE=MIXTURE"), stops with an internal error for TYPE
#   = MIXTURE EFA with a covariate of the classes, and refuses ESEM and
#   mixtures with replicate weights. The kit keeps those outputs.
# * Loadings equal across classes whose factor variances differ (FMM-2 and
#   FMM-3): Latent GOLD has the same model (the log likelihood and the number
#   of parameters agree) and rotates it by another criterion, so its rotated
#   loadings are a declared difference; the rule itself is Mplus's (above).
# * Replicate weights: a replicate loop written here, each replicate's
#   estimates rotated anew.

mplus <- reference_fixture("fixtures/fmm-rotation-mixture-mplus.json")
mplus_efa <- reference_fixture("fixtures/fmm-rotation-mixture-mplus-efa.json")
mplus_ug <- reference_fixture("fixtures/fmm-rotation-mixture-mplus-ug.json")
latentgold <- reference_fixture("fixtures/fmm-rotation-mixture-latentgold.json")

cov_one <- utils::read.csv(reference_data("data/fmm-rotation-cov-one.csv"))
cov_two <- utils::read.csv(reference_data("data/fmm-rotation-cov-two.csv"))
svy_one <- utils::read.csv(reference_data("data/fmm-rotation-svy-one.csv"))
svy_two <- utils::read.csv(reference_data("data/fmm-rotation-svy-two.csv"))
clark_two <- utils::read.csv(reference_data("data/fmm-rotation-clark-two.csv"))
six <- paste0("y", 1:6)
eight <- paste0("y", 1:8)
factors <- paste0("factor_", 1:2)
structural_covers <- c("fmm()", "get_results.latents_fmm_structural()")
profile_covers <- c("fmm()", "get_results.multilpa()")

keyed <- function(key, value, name = "value") {
  stats::setNames(data.frame(key = key, value = value, stringsAsFactors = FALSE),
                  c("key", name))
}
rows_of <- function(fixture, case, quantity, class = NULL) {
  rows <- fixture$results[fixture$results$case == case &
                            fixture$results$quantity == quantity, ]
  if (is.null(class)) rows else rows[!is.na(rows$class) & rows$class == class, ]
}
likelihood_of <- function(fixture, case) rows_of(fixture, case, "log_likelihood")$estimate

# The columns and signs of `theirs` paired with `ours`.
pair_columns <- function(ours, theirs) {
  cross <- crossprod(theirs, ours)
  pick <- apply(abs(cross), 2L, which.max)
  stopifnot("the factors pair one to one" = !anyDuplicated(pick))
  list(pick = pick, sign = sign(cross[cbind(pick, seq_along(pick))]))
}
# A program's loadings of one class as a matrix (indicators by factors) in
# the order of `indicators`.
their_matrix <- function(rows, indicators, column = "estimate") {
  at <- match(paste(rep(indicators, times = 2L), rep(factors, each = length(indicators))),
              paste(rows$indicator, rows$factor))
  stopifnot("every loading is in the fixture" = !anyNA(at))
  matrix(rows[[column]][at], ncol = 2L)
}
# A fit's rotated loadings of one profile as a matrix.
our_matrix <- function(table, profile, column = "loading") {
  matrix(table[[column]][table$profile == profile], ncol = 2L)
}
# The STDYX rows of one parameter. A weighted fit says that its intercepts
# and unique variances have no errors in this table; the rotated rows do.
stdyx <- function(fit, parameter, vcov_type = NULL) {
  table <- withCallingHandlers(
    if (is.null(vcov_type)) get_results(fit, "standardized") else
      get_results(fit, "standardized", vcov_type = vcov_type),
    latents_no_standard_errors = \(notice) invokeRestart("muffleMessage"))
  table[table$standardization == "stdyx" & table$parameter == parameter, ]
}

# ---- One class with covariates: Mplus ESEM ---------------------------------

covariate_fit <- function(rotation, direct = TRUE) {
  fmm(cov_one, six, 1, n_factors = 2,
      factor_regressions = c("factor_1 ~ x1 + x2", "factor_2 ~ x1 + x2"),
      direct_effects = if (direct) "y3 ~ x1" else character(), rotation = rotation,
      seed = 1, tol = 1e-12, max_iter = 20000)
}
esemx_cases <- list(
  "esemx-geomin" = list(rotation = "geomin"),
  "esemx-geomin-mlr" = list(rotation = "geomin", vcov_type = "robust"),
  "esemx-oblimin" = list(rotation = "oblimin"),
  "esemx-geomin-orth" = list(rotation = list(method = "geomin", orthogonal = TRUE)),
  "esemx-geomin-cov" = list(rotation = list(method = "geomin", standardize = "none")),
  "esemx-fonly-geomin" = list(rotation = "geomin", direct = FALSE))

test_that("one class with covariates: the rotated solution and its errors are Mplus's ESEM", {
  n <- nrow(cov_one)
  compared <- lapply(names(esemx_cases), \(case) {
    setting <- esemx_cases[[case]]
    type <- setting$vcov_type %||% "observed"
    fit <- covariate_fit(setting$rotation, setting$direct %||% TRUE)
    # Mplus's MLR errors carry no n / (n - 1).
    scale <- if (identical(type, "robust") && isTRUE(fit$finite_sample)) sqrt((n - 1) / n) else 1
    part <- function(table_name, parameter, ours_key, quantity, their_key) {
      table <- get_results(fit, table_name, vcov_type = type)
      standardized <- stdyx(fit, parameter, type)
      theirs <- rows_of(mplus, case, quantity)
      at <- match(ours_key(table), their_key(theirs))
      stopifnot("every row is in the fixture" = !anyNA(at),
                "the standardized rows are those of the table" =
                  nrow(standardized) == nrow(table))
      value <- setdiff(names(table), c("profile", "indicator", "factor", "predictor",
                                       "covariate", "with", "standard_error", "conf_low",
                                       "conf_high", "boundary"))
      key <- paste(case, quantity, ours_key(table))
      list(ours = data.frame(key = key, estimate = table[[value]],
                             standard_error = table$standard_error * scale,
                             standardized = standardized$estimate,
                             standardized_error = standardized$standard_error * scale),
           theirs = data.frame(key = key, theirs[at, c("estimate", "standard_error",
                                                       "standardized", "standardized_error")]))
    }
    parts <- list(
      loading = part("loadings", "loading", \(t) paste(t$indicator, t$factor), "loading",
                     \(t) paste(t$indicator, t$factor)),
      regression = part("factor_regressions", "factor_regression",
                        \(t) paste(t$factor, t$predictor), "factor_regression",
                        \(t) paste(t$factor, t$term)),
      direct = if (setting$direct %||% TRUE) part(
        "direct_effects", "direct_effect", \(t) paste(t$indicator, t$covariate),
        "direct_effect", \(t) paste(t$indicator, t$term)))
    correlation <- get_results(fit, "factor_correlations", vcov_type = type)
    their_correlation <- rows_of(mplus, case, "factor_correlation")
    oblique <- !fit$rotation$orthogonal
    list(parts = parts,
         correlation = if (oblique) data.frame(
           key = case, estimate = correlation$correlation,
           standard_error = correlation$standard_error * scale),
         their_correlation = if (oblique) data.frame(
           key = case, their_correlation[c("estimate", "standard_error")]),
         likelihood = keyed(case, fit$log_likelihood),
         their_likelihood = keyed(case, likelihood_of(mplus, case)))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  rows <- function(name, side) {
    do.call(rbind, lapply(compared, \(found) found$parts[[name]][[side]]))
  }
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.latents_fmm_structural()"),
                   quantity = "log likelihood, one class, two factors on two covariates",
                   tolerance = 1e-4, key = "key")
  compare <- function(name, label) {
    ours <- rows(name, "ours")
    theirs <- rows(name, "theirs")
    expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                     reference = mplus, covers = structural_covers,
                     quantity = sprintf("%s, six rotation settings", label),
                     tolerance = 1e-5, key = "key")
    expect_reference(ours[c("key", "standard_error")], theirs[c("key", "standard_error")],
                     reference = mplus, covers = structural_covers,
                     quantity = sprintf("standard errors of %s (ML observed, MLR)", label),
                     tolerance = 5e-6, key = "key")
    expect_reference(ours[c("key", "standardized")], theirs[c("key", "standardized")],
                     reference = mplus, covers = structural_covers,
                     quantity = sprintf("%s, standardized (STDYX)", label),
                     tolerance = 1e-5, key = "key")
    # Under MLR the errors of the values standardized by the covariates'
    # variances are compared on their own (below).
    robust <- startsWith(ours$key, "esemx-geomin-mlr ")
    expect_reference(ours[!robust, c("key", "standardized_error")],
                     theirs[!robust, c("key", "standardized_error")], reference = mplus,
                     covers = structural_covers,
                     quantity = sprintf("standard errors of standardized %s (ML)", label),
                     tolerance = 5e-6, key = "key")
    list(ours = ours[robust, c("key", "standardized_error")],
         theirs = theirs[robust, c("key", "standardized_error")])
  }
  robust <- list(
    compare("loading", "rotated loadings of a model with covariates"),
    compare("regression", "regressions of the rotated factors on the covariates"),
    compare("direct", "the direct effect under a rotation"))
  robust_ours <- do.call(rbind, lapply(robust, `[[`, "ours"))
  robust_theirs <- do.call(rbind, lapply(robust, `[[`, "theirs"))
  expect_known_difference(
    robust_ours, robust_theirs, reference = mplus, covers = structural_covers,
    quantity = "standard errors of the standardized values of a model with covariates under MLR",
    tolerance = 5e-6, key = "key",
    reason = paste(
      "Under MLR, Mplus's errors of the STDYX values of a model with covariates differ from",
      "the delta method with normal-theory covariances of the covariates' variances by up to",
      "1.2e-4 (0.3%). The difference is also in the direct effect, which a rotation does not",
      "change, so it is that of the standardized table of every model with covariates and",
      "not of the rotation; under ML the same errors agree to 5e-6 (above)."),
    agrees_with = "Mplus under ML, and Mplus's printed MLR errors to three decimals (test-fmm-structural.R)")
  expect_lt(max(abs(robust_ours$standardized_error - robust_theirs$standardized_error)), 2e-4)
  correlation <- bind("correlation")
  their_correlation <- bind("their_correlation")
  expect_reference(correlation[c("key", "estimate")], their_correlation[c("key", "estimate")],
                   reference = mplus, covers = structural_covers,
                   quantity = "residual correlation of the rotated factors given the covariates",
                   tolerance = 1e-5, key = "key")
  expect_reference(correlation[c("key", "standard_error")],
                   their_correlation[c("key", "standard_error")], reference = mplus,
                   covers = structural_covers,
                   quantity = "standard error of the residual factor correlation",
                   tolerance = 5e-6, key = "key")
})

test_that("Mplus User's Guide example 5.24: an EFA with covariates and direct effects", {
  data <- stats::setNames(utils::read.table(reference_data("data/fmm-ex5.24.dat")),
                          c(eight, "x1", "x2"))
  fit <- fmm(data, eight, 1, n_factors = 2,
             factor_regressions = c("factor_1 ~ x1 + x2", "factor_2 ~ x1 + x2"),
             direct_effects = c("y1 ~ x1", "y8 ~ x2"), rotation = "geomin", seed = 1,
             tol = 1e-12, max_iter = 20000)
  case <- "ex5.24"
  expect_reference(keyed(c("log likelihood", "parameters"),
                         c(fit$log_likelihood, attr(logLik(fit), "df"))),
                   keyed(c("log likelihood", "parameters"),
                         c(likelihood_of(mplus_ug, case),
                           rows_of(mplus_ug, case, "n_parameters")$estimate)),
                   reference = mplus_ug, covers = c("fmm()", "logLik.latents_fmm_structural()"),
                   quantity = "log likelihood and number of parameters of example 5.24",
                   tolerance = 5e-4, key = "key")
  compare <- function(table, value, ours_key, quantity, their_key, label) {
    theirs <- rows_of(mplus_ug, case, quantity)
    at <- match(ours_key(table), their_key(theirs))
    stopifnot("every row is in the fixture" = !anyNA(at))
    key <- ours_key(table)
    expect_reference(keyed(key, table[[value]]), keyed(key, theirs$estimate[at]),
                     reference = mplus_ug, covers = structural_covers,
                     quantity = sprintf("%s of example 5.24", label), tolerance = 6e-4,
                     key = "key")
    expect_reference(keyed(key, table$standard_error), keyed(key, theirs$standard_error[at]),
                     reference = mplus_ug, covers = structural_covers,
                     quantity = sprintf("standard errors of %s of example 5.24", label),
                     tolerance = 6e-4, key = "key")
  }
  compare(get_results(fit, "loadings"), "loading", \(t) paste(t$indicator, t$factor),
          "loading", \(t) paste(t$indicator, t$factor), "rotated loadings")
  compare(get_results(fit, "factor_regressions"), "estimate",
          \(t) paste(t$factor, t$predictor), "factor_regression",
          \(t) paste(t$factor, t$term), "regressions of the rotated factors")
  compare(get_results(fit, "direct_effects"), "estimate",
          \(t) paste(t$indicator, t$covariate), "direct_effect",
          \(t) paste(t$indicator, t$term), "direct effects")
  correlation <- get_results(fit, "factor_correlations")
  their_correlation <- rows_of(mplus_ug, case, "factor_correlation")
  expect_reference(keyed(c("estimate", "standard error"),
                         c(correlation$correlation, correlation$standard_error)),
                   keyed(c("estimate", "standard error"),
                         c(their_correlation$estimate, their_correlation$standard_error)),
                   reference = mplus_ug, covers = structural_covers,
                   quantity = "residual factor correlation of example 5.24 and its standard error",
                   tolerance = 6e-4, key = "key")
})

# ---- One class with covariates: Latent GOLD --------------------------------

test_that("one class with covariates: the rotated solution is Latent GOLD's", {
  case <- "lg-cov-one-geomin"
  fit <- covariate_fit(list(method = "geomin", standardize = "none"))
  table <- get_results(fit, "loadings")
  ours <- our_matrix(table, 1L)
  theirs <- their_matrix(rows_of(latentgold, case, "loading"), six)
  paired <- pair_columns(ours, theirs)
  key <- paste(case, table$indicator, table$factor)
  expect_reference(keyed(case, fit$log_likelihood), keyed(case, likelihood_of(latentgold, case)),
                   reference = latentgold,
                   covers = c("fmm()", "logLik.latents_fmm_structural()"),
                   quantity = "log likelihood, one class with covariates", tolerance = 1e-6,
                   key = "key")
  expect_reference(keyed(key, as.vector(ours)),
                   keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign, "*"))),
                   reference = latentgold, covers = structural_covers,
                   quantity = "rotated loadings of a model with covariates, rows not standardized",
                   tolerance = 1e-6, key = "key")
  regressions <- get_results(fit, "factor_regressions")
  their_regressions <- rows_of(latentgold, case, "factor_regression")
  their_factor <- factors[paired$pick][match(regressions$factor, factors)]
  at <- match(paste(their_factor, regressions$predictor),
              paste(their_regressions$factor, their_regressions$term))
  regression_key <- paste(case, regressions$factor, regressions$predictor)
  expect_reference(keyed(regression_key, regressions$estimate),
                   keyed(regression_key, their_regressions$estimate[at] *
                           paired$sign[match(regressions$factor, factors)]),
                   reference = latentgold, covers = structural_covers,
                   quantity = "regressions of the rotated factors, rows not standardized",
                   tolerance = 1e-6, key = "key")
  expect_reference(keyed(case, get_results(fit, "factor_correlations")$correlation),
                   keyed(case, rows_of(latentgold, case, "factor_correlation")$estimate *
                           prod(paired$sign)),
                   reference = latentgold, covers = structural_covers,
                   quantity = "residual factor correlation, rows not standardized",
                   tolerance = 1e-6, key = "key")
  direct <- get_results(fit, "direct_effects")
  expect_reference(keyed(case, direct$estimate),
                   keyed(case, rows_of(latentgold, case, "direct_effect")$estimate),
                   reference = latentgold, covers = structural_covers,
                   quantity = "direct effect of a covariate under a rotation", tolerance = 1e-6,
                   key = "key")
})

# ---- Two classes: Latent GOLD ----------------------------------------------

# The profiles of a fit paired with a program's classes by the first
# indicator's intercept, then each class's factors paired by their loadings.
class_rows <- function(fixture, case, fit, intercepts, indicators, vcov_type = NULL) {
  table <- if (is.null(vcov_type)) get_results(fit, "loadings") else
    get_results(fit, "loadings", vcov_type = vcov_type)
  correlation <- if (is.null(vcov_type)) get_results(fit, "factor_correlations") else
    get_results(fit, "factor_correlations", vcov_type = vcov_type)
  means <- rows_of(fixture, case, "mean")
  means <- means[means$indicator == indicators[1L], ]
  class_of <- means$class[order(means$estimate)][rank(intercepts)]
  parts <- lapply(1:2, \(profile) {
    ours <- our_matrix(table, profile)
    their_rows <- rows_of(fixture, case, "loading", class_of[profile])
    theirs <- their_matrix(their_rows, indicators)
    paired <- pair_columns(ours, theirs)
    rows <- table[table$profile == profile, ]
    key <- paste(case, profile, rows$indicator, rows$factor)
    their_correlation <- rows_of(fixture, case, "factor_correlation", class_of[profile])
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign, "*"))),
         error = keyed(key, as.vector(our_matrix(table, profile, "standard_error"))),
         their_error = keyed(key, as.vector(
           their_matrix(their_rows, indicators, "standard_error")[, paired$pick])),
         correlation = keyed(paste(case, profile), correlation$correlation[profile]),
         their_correlation = keyed(paste(case, profile),
                                   their_correlation$estimate * prod(paired$sign)),
         correlation_error = keyed(paste(case, profile), correlation$standard_error[profile]),
         their_correlation_error = keyed(paste(case, profile),
                                         their_correlation$standard_error))
  })
  found <- lapply(stats::setNames(nm = names(parts[[1L]])),
                  \(name) do.call(rbind, lapply(parts, `[[`, name)))
  c(found, list(likelihood = keyed(case, fit$log_likelihood),
                their_likelihood = keyed(case, likelihood_of(fixture, case))))
}
bind_cases <- function(compared) {
  \(part) do.call(rbind, lapply(compared, `[[`, part))
}

# Latent GOLD's errors of a rotated solution.
latentgold_errors <- paste(
  "Latent GOLD's standard errors of a rotated solution are not the delta method's from the",
  "observed information: its default uses the expected information and",
  "standarderrors=numerical returns none (the factor-rotation kit), and its robust and",
  "design-based errors are sandwiches around that information. fmm()'s errors are Mplus's",
  "to 5e-6 where Mplus states the model; the two programs' errors differ by a few percent.")

covariate_classes <- function(rotation) {
  fmm(cov_two, six, 2, n_factors = 2, loadings = "varying", variance_model = "varying",
      profile_covariates = "x", rotation = rotation, seed = 1, n_starts = 20, tol = 1e-12,
      max_iter = 20000)
}

test_that("two classes with a covariate of the classes: the rotated solution is Latent GOLD's", {
  compared <- lapply(c("geomin", "oblimin"), \(method) {
    fit <- covariate_classes(list(method = method, standardize = "none"))
    intercepts <- get_results(fit, "intercepts")
    class_rows(latentgold, sprintf("lg-cov-two-%s", method), fit,
               intercepts$intercept[intercepts$indicator == "y1"], six)
  })
  bind <- bind_cases(compared)
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = latentgold,
                   covers = c("fmm()", "logLik.latents_fmm_structural()"),
                   quantity = "log likelihood, two classes with a covariate of the classes",
                   tolerance = 1e-6, key = "key")
  expect_reference(bind("loading"), bind("their_loading"), reference = latentgold,
                   covers = structural_covers,
                   quantity = "rotated loadings by class with a covariate of the classes",
                   tolerance = 1e-6, key = "key")
  expect_reference(bind("correlation"), bind("their_correlation"), reference = latentgold,
                   covers = structural_covers,
                   quantity = "factor correlations by class with a covariate of the classes",
                   tolerance = 1e-6, key = "key")
  expect_known_difference(
    rbind(bind("error"), bind("correlation_error")),
    rbind(bind("their_error"), bind("their_correlation_error")), reference = latentgold,
    covers = structural_covers,
    quantity = "standard errors of rotated loadings and factor correlations by class with a covariate of the classes",
    tolerance = 2e-4, key = "key", reason = latentgold_errors,
    agrees_with = "Mplus's ESEM errors, one class with covariates (the comparison above)")
  expect_lt(max(abs(c(bind("error")$value - bind("their_error")$value,
                      bind("correlation_error")$value - bind("their_correlation_error")$value))),
            1e-3)
  # The robust (sandwich) errors of both programs.
  fit <- covariate_classes(list(method = "geomin", standardize = "none"))
  intercepts <- get_results(fit, "intercepts")
  robust <- class_rows(latentgold, "lg-cov-two-geomin-rob", fit,
                       intercepts$intercept[intercepts$indicator == "y1"], six,
                       vcov_type = "robust")
  expect_known_difference(
    rbind(robust$error, robust$correlation_error),
    rbind(robust$their_error, robust$their_correlation_error), reference = latentgold,
    covers = structural_covers,
    quantity = "robust standard errors of rotated loadings and factor correlations by class",
    tolerance = 2e-4, key = "key", reason = latentgold_errors,
    agrees_with = "Mplus's MLR errors of rotated loadings, one class with covariates (the comparison above)")
  expect_lt(max(abs(c(robust$error$value - robust$their_error$value,
                      robust$correlation_error$value - robust$their_correlation_error$value))),
            1.5e-3)
})

# ---- The exploratory models of Clark et al. --------------------------------

clark_fit <- function(rotation, ...) {
  fmm(clark_two, eight, 2, n_factors = 2, variance_model = "varying", rotation = rotation,
      seed = 1, n_starts = 20, tol = 1e-12, max_iter = 20000, ...)
}

test_that("FMM-4: loadings that vary across classes are rotated class by class, as Latent GOLD's", {
  fit <- clark_fit(list(method = "geomin", standardize = "none"), loadings = "varying",
                   intercepts = "varying", factor_variances = "varying")
  expect_identical(fit$covariance_structure, "FMM4R-2")
  found <- class_rows(latentgold, "lg-clark-fmm4r-geomin", fit,
                      as.matrix(fit$means)[, "y1"], eight)
  expect_reference(found$likelihood, found$their_likelihood, reference = latentgold,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, FMM-4 with two factors", tolerance = 1e-6,
                   key = "key")
  expect_reference(found$loading, found$their_loading, reference = latentgold,
                   covers = profile_covers,
                   quantity = "rotated loadings by class of FMM-4, rows not standardized",
                   tolerance = 1e-6, key = "key")
  expect_reference(found$correlation, found$their_correlation, reference = latentgold,
                   covers = profile_covers, quantity = "factor correlations by class of FMM-4",
                   tolerance = 1e-6, key = "key")
})

# Mplus's rotated solution of two groups in reference-indicator form, as a
# model of R/factor-rotation-models.R: the same loadings space, the factors
# defined by the first two indicators.
group_model <- function(case) {
  loadings <- matrix(case$loadings, 8L, 2L)
  covariance <- function(values) matrix(values[c(1L, 2L, 2L, 3L)], 2L, 2L)
  to_reference <- loadings[1:2, ]
  part <- function(psi, alpha, unique) {
    list(lambda = loadings %*% solve(to_reference),
         psi = to_reference %*% psi %*% t(to_reference),
         alpha = drop(to_reference %*% alpha), gamma = matrix(0, 2L, 0L),
         kappa = matrix(0, 8L, 0L), unique = unique)
  }
  parts <- list(
    part(covariance(c(1, case$covariance_a, 1)), c(0, 0), case$unique_a),
    part(covariance(case$covariance_b), case$means_b, case$unique_b))
  list(k = 2L, d = 8L, q = 2L, vars = eight, factors = factors, covariates = character(),
       loadings_shared = TRUE, has_means = TRUE, covariances_shared = FALSE,
       theta = numeric(), parts = \(theta) parts,
       moments = rep(list(matrix(0, 0L, 0L)), 2L), covariance = \(...) NULL)
}
group_settings <- list(
  "mg-scalar-geomin" = list(method = "geomin"),
  "mg-scalar-oblimin" = list(method = "oblimin"),
  "mg-scalar-geomin-orth" = list(method = "geomin", orthogonal = TRUE),
  "mg-scalar-geomin-cov" = list(method = "geomin"),
  "mg-metric-geomin" = list(method = "geomin"))

test_that("loadings equal across classes are rotated on the first class's scale, as Mplus's groups", {
  # One list per case, each field a vector.
  cases <- lapply(jsonlite::fromJSON("fixtures/fmm-rotation-mixture-mplus.json",
                                     simplifyVector = FALSE)$groups,
                  \(case) lapply(case, unlist))
  compared <- lapply(cases, \(case) {
    name <- case$case
    model <- group_model(case)
    spec <- latents:::.latents_rotation_spec(
      c(group_settings[[name]], list(standardize = "none")), eight, 2L, 1L)
    rotation <- latents:::.rotation_model_solve(model, spec)
    rotated <- latents:::.rotation_model_rotated(model, model$parts(NULL), rotation)
    pairs <- c("variance 1", "covariance", "variance 2")
    list(
      loading = keyed(paste(name, rep(eight, times = 2L), rep(factors, each = 8L)),
                      as.vector(rotated[[1L]]$loadings)),
      their_loading = keyed(paste(name, rep(eight, times = 2L), rep(factors, each = 8L)),
                            case$loadings),
      first = keyed(name, rotated[[1L]]$covariance[2L, 1L]),
      their_first = keyed(name, case$covariance_a),
      second = keyed(paste(name, pairs), rotated[[2L]]$covariance[c(1L, 2L, 4L)]),
      their_second = keyed(paste(name, pairs), case$covariance_b),
      means = keyed(paste(name, factors), rotated[[2L]]$means),
      their_means = keyed(paste(name, factors), case$means_b))
  })
  bind <- bind_cases(compared)
  covers <- "fmm()"
  note <- paste("Mplus's solution of two known groups, put in reference-indicator form and",
                "rotated by fmm()'s rule for loadings equal across profiles")
  expect_reference(bind("loading"), bind("their_loading"), reference = mplus, covers = covers,
                   quantity = "rotated loadings equal across two groups (multiple-group ESEM)",
                   tolerance = 1e-6, key = "key", note = note)
  expect_reference(bind("first"), bind("their_first"), reference = mplus, covers = covers,
                   quantity = "factor correlation of the reference group", tolerance = 1e-6,
                   key = "key", note = note)
  expect_reference(bind("second"), bind("their_second"), reference = mplus, covers = covers,
                   quantity = "factor variances and covariance of the second group",
                   tolerance = 1e-6, key = "key", note = note)
  expect_reference(bind("means"), bind("their_means"), reference = mplus, covers = covers,
                   quantity = "factor means of the second group", tolerance = 1e-6,
                   key = "key", note = note)
})

clark_cases <- list(
  "lg-clark-fmm3r-geomin" = list(intercepts = "varying", factor_variances = "varying"),
  "lg-clark-fmm2r-geomin" = list(intercepts = "equal", factor_variances = "varying"),
  "lg-clark-fmm2er-geomin-b" = list(intercepts = "equal", factor_variances = "equal"))

test_that("FMM-2 and FMM-3: the model is Latent GOLD's and its rotation is another", {
  fits <- lapply(clark_cases, \(setting) {
    do.call(clark_fit, c(list(list(method = "geomin", standardize = "none")), setting))
  })
  cases <- names(clark_cases)
  expect_reference(keyed(cases, vapply(fits, `[[`, numeric(1), "log_likelihood")),
                   keyed(cases, vapply(cases, \(case) likelihood_of(latentgold, case),
                                       numeric(1))),
                   reference = latentgold, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood of FMM-2E, FMM-2 and FMM-3 with two factors",
                   tolerance = 1e-6, key = "key")
  counted <- cases[1:2]
  expect_reference(keyed(counted, vapply(fits[counted], \(fit) as.numeric(attr(logLik(fit), "df")),
                                         numeric(1))),
                   keyed(counted, vapply(counted, \(case) {
                     rows_of(latentgold, case, "n_parameters")$estimate
                   }, numeric(1))),
                   reference = latentgold, covers = "fmm()",
                   quantity = "number of parameters of FMM-2 and FMM-3 under a rotation",
                   tolerance = 0, key = "key")
  # Latent GOLD's first class is the reference of its rotation: the profile
  # whose rotated factors have variance one here is paired with it by the
  # factor covariance of the other class.
  compared <- lapply(counted, \(case) {
    fit <- fits[[case]]
    table <- get_results(fit, "loadings")
    ours <- our_matrix(table, 1L)
    theirs <- their_matrix(rows_of(latentgold, case, "loading"), eight)
    paired <- pair_columns(ours, theirs)
    rows <- table[table$profile == 1L, ]
    key <- paste(case, rows$indicator, rows$factor)
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign, "*"))))
  })
  bind <- bind_cases(compared)
  expect_known_difference(
    bind("loading"), bind("their_loading"), reference = latentgold, covers = profile_covers,
    quantity = "rotated loadings equal across classes whose factor variances differ",
    tolerance = 1e-4, key = "key",
    reason = paste(
      "With loadings equal across classes and factor variances free in the second class,",
      "Latent GOLD minimizes another rotation criterion than the geomin of the loadings on",
      "the first class's scale (its multigroup rotation, De Roover & Vermunt 2019): the",
      "model is the same (log likelihood and number of parameters above) and the rotated",
      "loadings differ by at most 0.02."),
    agrees_with = "Mplus's multiple-group ESEM, which fmm()'s rule reproduces (the comparison above)")
})

# ---- Sampling designs -------------------------------------------------------

design_cases <- list(
  "cesem-strata-w" = list(weights = "w", strata = "stratum"),
  "cesem-strata-w-fpc" = list(weights = "w", strata = "stratum", fpc = "npop"),
  "cesem-strata" = list(strata = "stratum"))

test_that("one class under a design: the rotated loadings and their design-based errors are Mplus's", {
  compared <- lapply(names(design_cases), \(case) {
    fit <- do.call(fmm, c(list(svy_one, six, 1, n_factors = 2, rotation = "geomin", seed = 1,
                               n_starts = 5, tol = 1e-13, max_iter = 20000),
                          design_cases[[case]]))
    table <- get_results(fit, "loadings")
    standardized <- stdyx(fit, "loading")
    theirs <- rows_of(mplus, case, "loading")
    at <- match(paste(table$indicator, table$factor), paste(theirs$indicator, theirs$factor))
    stopifnot("every loading is in the fixture" = !anyNA(at))
    key <- paste(case, table$indicator, table$factor)
    correlation <- get_results(fit, "factor_correlations")
    their_correlation <- rows_of(mplus, case, "factor_correlation")
    list(ours = data.frame(key = key, estimate = table$loading,
                           standard_error = table$standard_error,
                           standardized = standardized$estimate,
                           standardized_error = standardized$standard_error),
         theirs = data.frame(key = key, theirs[at, c("estimate", "standard_error",
                                                     "standardized", "standardized_error")]),
         correlation = data.frame(key = case, estimate = correlation$correlation,
                                  standard_error = correlation$standard_error),
         their_correlation = data.frame(key = case, their_correlation[c("estimate",
                                                                        "standard_error")]),
         likelihood = keyed(case, fit$log_likelihood),
         their_likelihood = keyed(case, likelihood_of(mplus, case)))
  })
  bind <- bind_cases(compared)
  ours <- bind("ours")
  theirs <- bind("theirs")
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "pseudo log likelihood, one class under a design",
                   tolerance = 1e-4, key = "key")
  expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")], reference = mplus,
                   covers = profile_covers,
                   quantity = "rotated loadings under strata, weights and population sizes",
                   tolerance = 1e-5, key = "key")
  expect_reference(ours[c("key", "standard_error")], theirs[c("key", "standard_error")],
                   reference = mplus, covers = profile_covers,
                   quantity = "design-based standard errors of rotated loadings",
                   tolerance = 5e-6, key = "key")
  expect_reference(ours[c("key", "standardized")], theirs[c("key", "standardized")],
                   reference = mplus, covers = profile_covers,
                   quantity = "standardized rotated loadings under a design (STDYX)",
                   tolerance = 1e-5, key = "key")
  expect_reference(ours[c("key", "standardized_error")], theirs[c("key", "standardized_error")],
                   reference = mplus, covers = profile_covers,
                   quantity = "design-based standard errors of standardized rotated loadings",
                   tolerance = 5e-6, key = "key")
  correlation <- bind("correlation")
  their_correlation <- bind("their_correlation")
  expect_reference(correlation[c("key", "estimate")], their_correlation[c("key", "estimate")],
                   reference = mplus, covers = profile_covers,
                   quantity = "factor correlation under a design", tolerance = 1e-5, key = "key")
  expect_reference(correlation[c("key", "standard_error")],
                   their_correlation[c("key", "standard_error")], reference = mplus,
                   covers = profile_covers,
                   quantity = "design-based standard error of the factor correlation",
                   tolerance = 5e-6, key = "key")
})

design_classes <- function(rotation, ...) {
  fmm(svy_two, six, 2, n_factors = 2, loadings = "varying", variance_model = "varying",
      rotation = rotation, seed = 1, n_starts = 20, tol = 1e-12, max_iter = 20000, ...)
}
efa_cases <- list(
  "cmixefa-geomin" = list(rotation = "geomin", weights = "w", strata = "stratum", fpc = "npop"),
  "cmixefa-oblimin" = list(rotation = "oblimin", weights = "w", strata = "stratum",
                           fpc = "npop"),
  "cmixefa-geomin-strata" = list(rotation = "geomin", strata = "stratum"))

test_that("two classes under a design: the rotated solution and its errors are Mplus's", {
  compared <- lapply(names(efa_cases), \(case) {
    fit <- do.call(design_classes, efa_cases[[case]])
    # Mplus prints the loadings of the standardized indicators.
    standardized <- stdyx(fit, "loading")
    table <- data.frame(profile = standardized$profile, indicator = standardized$outcome,
                        factor = standardized$term, loading = standardized$estimate,
                        standard_error = standardized$standard_error)
    correlation <- get_results(fit, "factor_correlations")
    means <- rows_of(mplus_efa, case, "mean")
    means <- means[means$indicator == "y1", ]
    class_of <- means$class[order(means$estimate)][rank(as.matrix(fit$means)[, "y1"])]
    parts <- lapply(1:2, \(profile) {
      ours <- our_matrix(table, profile)
      their_rows <- rows_of(mplus_efa, case, "loading", class_of[profile])
      theirs <- their_matrix(their_rows, six)
      paired <- pair_columns(ours, theirs)
      rows <- table[table$profile == profile, ]
      key <- paste(case, profile, rows$indicator, rows$factor)
      their_correlation <- rows_of(mplus_efa, case, "factor_correlation", class_of[profile])
      list(loading = keyed(key, as.vector(ours)),
           their_loading = keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign,
                                                      "*"))),
           error = keyed(key, as.vector(our_matrix(table, profile, "standard_error"))),
           their_error = keyed(key, as.vector(
             their_matrix(their_rows, six, "standard_error")[, paired$pick])),
           correlation = keyed(paste(case, profile), correlation$correlation[profile]),
           their_correlation = keyed(paste(case, profile),
                                     their_correlation$estimate * prod(paired$sign)),
           correlation_error = keyed(paste(case, profile),
                                     correlation$standard_error[profile]),
           their_correlation_error = keyed(paste(case, profile),
                                           their_correlation$standard_error))
    })
    found <- lapply(stats::setNames(nm = names(parts[[1L]])),
                    \(name) do.call(rbind, lapply(parts, `[[`, name)))
    c(found, list(likelihood = keyed(case, fit$log_likelihood),
                  their_likelihood = keyed(case, likelihood_of(mplus_efa, case))))
  })
  bind <- bind_cases(compared)
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = mplus_efa,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "pseudo log likelihood, two-class mixture EFA under a design",
                   tolerance = 1e-3, key = "key")
  expect_reference(bind("loading"), bind("their_loading"), reference = mplus_efa,
                   covers = profile_covers,
                   quantity = "rotated loadings by class under a design (correlation metric)",
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("error"), bind("their_error"), reference = mplus_efa,
                   covers = profile_covers,
                   quantity = "design-based standard errors of rotated loadings by class",
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("correlation"), bind("their_correlation"), reference = mplus_efa,
                   covers = profile_covers,
                   quantity = "factor correlations by class under a design", tolerance = 6e-4,
                   key = "key")
  expect_reference(bind("correlation_error"), bind("their_correlation_error"),
                   reference = mplus_efa, covers = profile_covers,
                   quantity = "design-based standard errors of the factor correlations by class",
                   tolerance = 6e-4, key = "key")
})

test_that("under a design the rotated solution and its errors are Latent GOLD's", {
  # One class: strata, weights and population sizes.
  case <- "lg-svy-one-geomin"
  fit <- fmm(svy_one, six, 1, n_factors = 2, seed = 1, n_starts = 5, tol = 1e-13,
             max_iter = 20000, rotation = list(method = "geomin", standardize = "none"),
             weights = "w", strata = "stratum", fpc = "npop")
  table <- get_results(fit, "loadings")
  ours <- our_matrix(table, 1L)
  their_rows <- rows_of(latentgold, case, "loading")
  theirs <- their_matrix(their_rows, six)
  paired <- pair_columns(ours, theirs)
  key <- paste(case, table$indicator, table$factor)
  correlation <- get_results(fit, "factor_correlations")
  their_correlation <- rows_of(latentgold, case, "factor_correlation")
  expect_reference(keyed(key, as.vector(ours)),
                   keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign, "*"))),
                   reference = latentgold, covers = profile_covers,
                   quantity = "rotated loadings under a design, rows not standardized",
                   tolerance = 1e-6, key = "key")
  expect_reference(keyed(case, correlation$correlation),
                   keyed(case, their_correlation$estimate * prod(paired$sign)),
                   reference = latentgold, covers = profile_covers,
                   quantity = "factor correlation under a design, rows not standardized",
                   tolerance = 1e-6, key = "key")
  one_errors <- keyed(c(key, case), c(table$standard_error, correlation$standard_error))
  their_one_errors <- keyed(c(key, case), c(
    as.vector(their_matrix(their_rows, six, "standard_error")[, paired$pick]),
    their_correlation$standard_error))
  # Two classes.
  two <- design_classes(list(method = "geomin", standardize = "none"), weights = "w",
                        strata = "stratum", fpc = "npop")
  found <- class_rows(latentgold, "lg-svy-two-geomin", two, as.matrix(two$means)[, "y1"], six)
  expect_reference(found$loading, found$their_loading, reference = latentgold,
                   covers = profile_covers,
                   quantity = "rotated loadings by class under a design, rows not standardized",
                   tolerance = 1e-6, key = "key")
  expect_reference(found$correlation, found$their_correlation, reference = latentgold,
                   covers = profile_covers,
                   quantity = "factor correlations by class under a design, rows not standardized",
                   tolerance = 1e-6, key = "key")
  ours_errors <- rbind(one_errors, found$error, found$correlation_error)
  their_errors <- rbind(their_one_errors, found$their_error, found$their_correlation_error)
  expect_known_difference(
    ours_errors, their_errors, reference = latentgold, covers = profile_covers,
    quantity = "design-based standard errors of rotated loadings and factor correlations, one and two classes",
    tolerance = 2e-4, key = "key", reason = latentgold_errors,
    agrees_with = "Mplus TYPE = COMPLEX (the two comparisons above)")
  expect_lt(max(abs(ours_errors$value - their_errors$value)), 4e-3)
})

# ---- Replicate weights ------------------------------------------------------

independent <- paste("independent: replicate loop written in the test (fmm() refitted under",
                     "each column of weights and its loadings rotated anew)")

test_that("under replicate weights the errors of rotated loadings are a replicate loop's", {
  columns <- sprintf("rw%02d", 1:24)
  scale <- 23 / 24
  refit <- function(weights, ...) {
    fmm(svy_one, six, 1, n_factors = 2, rotation = "geomin", weights = weights, seed = 1,
        n_starts = 5, tol = 1e-13, max_iter = 20000, ...)
  }
  fit <- refit("w", replicate_weights = columns, replicate_scale = scale)
  table <- get_results(fit, "loadings")
  correlation <- get_results(fit, "factor_correlations")
  rotated <- function(fit) {
    c(get_results(fit, "loadings")$loading,
      get_results(fit, "factor_correlations")$correlation)
  }
  full <- rotated(refit("w"))
  expect_identical(c(table$loading, correlation$correlation), full)
  deviations <- vapply(columns, \(column) rotated(refit(column)) - full, numeric(length(full)))
  key <- c(paste(table$indicator, table$factor), "factor correlation")
  # The table's errors are the delta method's from the replicate covariance
  # of the model's coordinates; the loop's are the replicate variance of the
  # rotated values themselves. The two agree to first order in the
  # replicates' deviations.
  expect_reference(keyed(key, c(table$standard_error, correlation$standard_error)),
                   keyed(key, sqrt(scale * rowSums(deviations^2))),
                   reference = independent, covers = profile_covers,
                   quantity = "jackknife replicate errors of rotated loadings and the factor correlation",
                   tolerance = 3e-3, key = "key")
})
