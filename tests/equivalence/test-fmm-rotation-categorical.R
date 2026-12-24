# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm(rotation = ) with binary and ordinal indicators and two exploratory
# factors (R/factor-rotation-categorical.R) against Mplus 9.1.1: the stored
# reference of the kit equivalence/fmm-rotation-categorical/ (2026-12-24),
# written to fixtures/fmm-rotation-categorical/ by
# fixtures/make-fmm-rotation-categorical.R with the Mplus inputs and outputs
# themselves. Nothing here runs Mplus.
#
# What Mplus states. An exploratory factor model of categorical items by
# maximum likelihood is TYPE = MIXTURE EFA 2 2 with CATEGORICAL indicators,
# ESTIMATOR = MLR and ALGORITHM = INTEGRATION: thresholds and loadings in each class, each class's
# loadings rotated on their own, rows standardized by the standard deviation
# of the latent response (ROWSTANDARDIZATION = CORRELATION, the logistic
# residual of variance pi^2 / 3). That is fmm(loadings = "varying",
# rotation = ) here, and with one class the exploratory item factor model.
# Mplus prints the rotated loadings of the standardized latent responses and
# the factor correlations, with MLR standard errors, to three decimals:
# fmm()'s table "standardized" and "factor_correlations" with `vcov_type =
# "robust"`. Mplus refuses exploratory (ESEM) factors with ALGORITHM =
# INTEGRATION outside TYPE = MIXTURE EFA, so a model with loadings equal
# across classes, factor means or a covariance matrix in each class has no
# Mplus reference; the unit tests check its rotation against the model's
# definition. Mplus also refuses ROTATION = VARIMAX for these models; the
# orthogonal rotation compared is CF-VARIMAX (ORTHOGONAL), the same rotation.
# Latent GOLD 6.1 fits the one-class model to the same log likelihood
# (-5650.4537, latentgold/ of the kit) but does not rotate it: with ordinal
# indicators its `rotation geomin` leaves 0 rotation constraints and an
# unidentified solution, so there is no Latent GOLD reference.
#
# The Mplus runs integrate with 40 Gauss-Hermite points a factor and ADAPTIVE
# = OFF, and have their convergence criteria tightened (MCONVERGENCE = 1e-6,
# LOGCRITERION = 1e-8, RLOGCRITERION = 1e-10). Mplus's defaults do not
# determine the three printed decimals. At its default convergence (a log
# likelihood change of 1e-3) the loadings of the first case stopped 3e-3
# from the maximum. With its default rule, 15 adaptive points, the two-class
# model ended at a log likelihood of -25939.926 from three seeds and
# -25940.028 from a fourth, with loadings up to 8e-3 from those of the fixed
# rule, which gives -25939.980 here and in Mplus (adaptive/ of the kit keeps
# those runs). The two-class runs start from the seed of the best of 60
# random starts (OPTSEED).
#
# Tolerances, fixed with the kit. Every difference found is within the
# rounding of Mplus's print:
# * log likelihood, rotated loadings, factor correlations and their standard
#   errors, three printed decimals: 6e-4, the rounding (5e-4) and 1e-4 for
#   the convergence of two programs. Mplus's MLR errors carry no n / (n - 1);
#   latents' robust errors are multiplied by sqrt((n - 1) / n) before the
#   comparison;
# * the rotation criterion and the class proportions, five printed decimals:
#   5e-5.
TOL_LL <- 6e-4
TOL_PRINTED <- 6e-4
TOL_CRITERION <- 5e-5
TOL_PROPORTION <- 5e-5

mplus <- reference_fixture("fixtures/fmm-rotation-categorical/mplus.json")
read_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/fmm-rotation-categorical-%s.csv", name)))
}
data_sets <- list(one = read_data("one"), ord = read_data("ord"), two = read_data("two"))
factors <- paste0("factor_", 1:2)
covers <- c("fmm()", "get_results.latents_fmm_categorical()")

cases <- list(
  "one-geomin" = list(data = "one", rotation = "geomin", kind = "categorical", k = 1L),
  "one-oblimin" = list(data = "one", rotation = "oblimin", kind = "categorical", k = 1L),
  "one-varimax" = list(data = "one", rotation = "varimax", kind = "categorical", k = 1L),
  "ord-geomin" = list(data = "ord", rotation = "geomin", kind = "ordinal", k = 1L),
  "ord-oblimin" = list(data = "ord", rotation = "oblimin", kind = "ordinal", k = 1L),
  "two-geomin" = list(data = "two", rotation = "geomin", kind = "categorical", k = 2L),
  "two-oblimin" = list(data = "two", rotation = "oblimin", kind = "categorical", k = 2L))

# Each data set is fitted once, through fmm(rotation = "geomin"). The other
# criteria rotate that fit again, as fmm() itself rotates a fit it has made:
# a rotation changes no estimate, and fitting the two-class model anew for
# each criterion would repeat its longest step. The two-class model has two
# starts of eight screened: with eight of forty every start ended at the same
# maximum, in three times as long.
fit_data <- function(name) {
  case <- cases[[paste0(name, "-geomin")]]
  data <- data_sets[[name]]
  vars <- names(data)
  arguments <- list(data, vars, n_profiles = case$k, n_factors = 2, loadings = "varying",
                    rotation = "geomin", seed = 20261224,
                    n_starts = if (case$k > 1L) 2 else 8, n_screen = if (case$k > 1L) 8 else 40)
  arguments[[case$kind]] <- vars
  if (identical(case$kind, "ordinal")) arguments$ordinal_model <- "cumulative"
  do.call(fmm, arguments)
}
fitted <- lapply(stats::setNames(nm = names(data_sets)), fit_data)
fits <- lapply(cases, function(case) {
  fit <- fitted[[case$data]]
  if (identical(case$rotation, "geomin")) return(fit)
  latents:::.rotation_categorical_fit(
    fit, latents:::.latents_rotation_spec(case$rotation, fit$vars, 2L, fit$seed))
})

rows_of <- function(case, quantity, class = NULL) {
  rows <- mplus$results[mplus$results$case == case & mplus$results$quantity == quantity, ]
  if (is.null(class)) rows else rows[!is.na(rows$class) & rows$class == class, ]
}
keyed <- function(key, value) data.frame(key = key, value = value, stringsAsFactors = FALSE)
# A program's loadings of one class, indicators by factors.
their_matrix <- function(rows, indicators, column) {
  at <- match(paste(rep(indicators, times = 2L), rep(factors, each = length(indicators))),
              paste(rows$indicator, rows$factor))
  stopifnot("every loading is in the fixture" = !anyNA(at))
  matrix(rows[[column]][at], ncol = 2L)
}
# The columns and signs of `theirs` paired with `ours`.
pair_columns <- function(ours, theirs) {
  cross <- crossprod(theirs, ours)
  pick <- apply(abs(cross), 2L, which.max)
  stopifnot("the factors pair one to one" = !anyDuplicated(pick))
  list(pick = pick, sign = sign(cross[cbind(pick, seq_along(pick))]))
}

# Every compared number of one case, ours beside Mplus's: the classes are
# paired by their loadings, the factors within a class by their loadings too.
compare_case <- function(name) {
  fit <- fits[[name]]
  indicators <- fit$vars
  d <- length(indicators)
  scale <- sqrt((fit$n_informative - 1) / fit$n_informative)
  standardized <- get_results(fit, "standardized", vcov_type = "robust")
  standardized <- standardized[standardized$parameter == "loading", ]
  correlations <- get_results(fit, "factor_correlations", vcov_type = "robust")
  ours_of <- function(profile, column) {
    rows <- standardized[standardized$profile == profile, ]
    at <- match(paste(rep(indicators, times = 2L), rep(factors, each = d)),
                paste(rows$outcome, rows$term))
    matrix(rows[[column]][at], ncol = 2L)
  }
  k <- fit$n_profiles
  search <- get_results(fit, "rotation")
  distance <- vapply(seq_len(k), function(class) {
    theirs <- their_matrix(rows_of(name, "loading", class), indicators, "estimate")
    vapply(seq_len(k), function(profile) {
      ours <- ours_of(profile, "estimate")
      paired <- pair_columns(ours, theirs)
      sum((ours - sweep(theirs[, paired$pick], 2L, paired$sign, "*"))^2)
    }, numeric(1))
  }, numeric(k))
  class_of <- apply(matrix(distance, k, k), 1L, which.min)
  stopifnot("the classes pair one to one" = !anyDuplicated(class_of))
  parts <- lapply(seq_len(k), function(profile) {
    their_rows <- rows_of(name, "loading", class_of[profile])
    theirs <- their_matrix(their_rows, indicators, "estimate")
    ours <- ours_of(profile, "estimate")
    paired <- pair_columns(ours, theirs)
    key <- paste(name, profile, rep(indicators, times = 2L), rep(factors, each = d))
    # An orthogonal rotation has no correlation to print.
    their_correlation <- rows_of(name, "factor_correlation", class_of[profile])
    if (nrow(their_correlation) == 0L) {
      their_correlation <- data.frame(estimate = NA_real_, standard_error = NA_real_)
    }
    at <- paste(name, profile)
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(sweep(theirs[, paired$pick], 2L, paired$sign,
                                                    "*"))),
         error = keyed(key, as.vector(ours_of(profile, "standard_error")) * scale),
         their_error = keyed(key, as.vector(
           their_matrix(their_rows, indicators, "standard_error")[, paired$pick])),
         correlation = keyed(at, correlations$correlation[profile]),
         their_correlation = keyed(at, their_correlation$estimate * prod(paired$sign)),
         correlation_error = keyed(at, correlations$standard_error[profile] * scale),
         their_correlation_error = keyed(at, their_correlation$standard_error),
         criterion = keyed(at, search$criterion[search$profile == profile]),
         their_criterion = keyed(at, rows_of(name, "criterion", class_of[profile])$estimate),
         proportion = keyed(at, unname(fit$profile_probabilities[profile])),
         their_proportion = keyed(at, rows_of(name, "proportion",
                                              class_of[profile])$estimate))
  })
  found <- lapply(stats::setNames(nm = names(parts[[1L]])),
                  function(part) do.call(rbind, lapply(parts, `[[`, part)))
  c(found, list(
    likelihood = keyed(name, fit$log_likelihood),
    their_likelihood = keyed(name, rows_of(name, "log_likelihood")$estimate),
    parameters = keyed(name, fit$n_parameters),
    their_parameters = keyed(name, rows_of(name, "n_parameters")$estimate)))
}
compared <- lapply(stats::setNames(nm = names(cases)), compare_case)
bind <- function(part, chosen = names(cases)) {
  do.call(rbind, lapply(compared[chosen], `[[`, part))
}
oblique <- names(cases)[vapply(cases, function(case) case$rotation != "varimax", logical(1))]
several <- names(cases)[vapply(cases, function(case) case$k > 1L, logical(1))]

test_that("every fit converged on a settled integral, at a minimum of its rotation", {
  invisible(lapply(names(fits), function(name) {
    fit <- fits[[name]]
    expect_true(fit$converged, label = paste(name, "converged"))
    expect_false(fit$boundary, label = paste(name, "at a boundary"))
    expect_lte(fit$quadrature_error, fit$quadrature_accuracy)
    search <- get_results(fit, "rotation")
    expect_true(all(search$converged & search$identified), label = paste(name, "rotated"))
  }))
})

test_that("the model is Mplus's: log likelihood, parameters and class proportions", {
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   quantity = "log likelihood, exploratory factor mixtures of categorical items",
                   tolerance = TOL_LL, key = "key")
  expect_reference(bind("parameters"), bind("their_parameters"), reference = mplus,
                   covers = "fmm()", quantity = "number of free parameters", tolerance = 0,
                   key = "key")
  expect_reference(bind("proportion", several), bind("their_proportion", several),
                   reference = mplus, covers = covers,
                   quantity = "class proportions, two classes", tolerance = TOL_PROPORTION,
                   key = "key")
})

test_that("the rotated loadings and their standard errors are Mplus's", {
  expect_reference(bind("loading"), bind("their_loading"), reference = mplus, covers = covers,
                   quantity = "rotated loadings of the standardized latent responses, by class",
                   tolerance = TOL_PRINTED, key = "key")
  expect_reference(bind("error"), bind("their_error"), reference = mplus, covers = covers,
                   quantity = "MLR standard errors of the rotated loadings, by class",
                   tolerance = TOL_PRINTED, key = "key")
})

test_that("the factor correlations, their standard errors and the criterion are Mplus's", {
  expect_reference(bind("correlation", oblique), bind("their_correlation", oblique),
                   reference = mplus, covers = covers,
                   quantity = "factor correlations of the oblique rotations, by class",
                   tolerance = TOL_PRINTED, key = "key")
  expect_reference(bind("correlation_error", oblique), bind("their_correlation_error", oblique),
                   reference = mplus, covers = covers,
                   quantity = "MLR standard errors of the factor correlations, by class",
                   tolerance = TOL_PRINTED, key = "key")
  # Mplus's varimax is the Crawford-Ferguson function, whose minimum is the
  # same rotation and another number than the varimax criterion here.
  expect_reference(bind("criterion", oblique), bind("their_criterion", oblique),
                   reference = mplus, covers = covers,
                   quantity = "minimum of the rotation criterion, by class",
                   tolerance = TOL_CRITERION, key = "key")
})
