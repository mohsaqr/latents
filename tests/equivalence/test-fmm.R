# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm() and enumerate_fmm() against stored references gathered before latents
# fitted factor mixture models (equivalence/fmm-oracles/, 2026-12-10), written
# to fixtures/ by fixtures/make-fmm-oracles.R. Nothing here refits a reference.
# Two seeded datasets (data/fmm-one_factor.csv: 600 rows, six indicators, one
# factor; data/fmm-two_factor.csv: 800 rows, two factors) and the data of the
# Mplus User's Guide examples 7.17 and 7.26.
#
# * pgmm 1.2.8: the mixtures of factor analysers CCU, CUU, UCU and UUU
#   (McNicholas and Murphy, 2008; fmm(loadings =, variance_model =)): log
#   likelihood, parameter count and BIC, and the implied class proportions,
#   means and covariances (rotation free), classes paired by the implied mean
#   of y1 (lower = 1, as the fixture orders them).
# * OpenMx 2.22.11 (50 starts): log likelihoods of the mixtures of factor
#   analysers and of Clark et al.'s (2013) factor mixture models FMM-1 to
#   FMM-4R (fmm(intercepts =, factor_variances =)) on one_factor.
# * Mplus 9.1.1 Demo: estimates and ML standard errors of the mixtures CCU,
#   CUU, UCU and of FMM-1 to FMM-3, FMM-2's MLR errors and scaling correction,
#   the one-class model; the values of SAVEDATA: RESULTS (eight digits).
# * Mplus User's Guide (Mplus 8), as published: ex7.17 (FMM-2E, two classes)
#   and ex7.26 (FMM-1, three classes), three printed decimals.
# * stats::factanal(): one profile is the factor analysis model, computed here.
#
# Tolerances (set with the oracle kit, before fmm() existed):
# * log likelihood 1e-6 against pgmm and factanal() (both converge to about
#   1e-8 in the log likelihood and keep it in full; latents runs at
#   tol = 1e-12), BIC twice that; against OpenMx 5e-6 and BIC 1e-5 (OpenMx's
#   optimizer stops about 1e-6 short on the flat factor-variance direction).
# * implied moments against pgmm 1e-4: pgmm's EM stops at a relative change
#   of 1e-8 in the log likelihood (its default), which leaves the parameters
#   about sqrt(1e-8) from the maximum.
# * Mplus SAVEDATA values carry eight significant digits and Mplus stops at
#   a log likelihood change of 1e-8: log likelihood 1e-4, estimates 1e-5
#   (mixtures of factor analysers) and 1e-4 (Clark models, whose factor-mean
#   direction is flatter), standard errors 1e-4 (mixtures) and 1e-3 (Clark
#   models) relative.
# * The User's Guide prints three decimals: 5e-4 on the log likelihood, 1e-3
#   on BIC, 6e-4 on estimates and errors (half a unit of the last place plus
#   Mplus's convergence), 6e-5 on the scaling correction (four decimals).
#
# Two conventions are stated where they are applied: Mplus's MLR errors carry
# no n / (n - 1) factor and latents' robust errors do (CR1), so Mplus's are
# multiplied by sqrt(n / (n - 1)); the sign of a mixture-of-factor-analysers
# loading column is arbitrary (the factor is identified up to sign), so those
# loadings are compared in absolute value.

pgmm <- reference_fixture("fixtures/fmm-pgmm.json")
openmx <- reference_fixture("fixtures/fmm-openmx.json")
mplus <- reference_fixture("fixtures/fmm-mplus.json")
mplus_ug <- reference_fixture("fixtures/fmm-mplus-ug.json")

fmm_vars <- paste0("y", seq_len(6L))
fmm_data <- list(
  one_factor = utils::read.csv(reference_data("data/fmm-one_factor.csv")),
  two_factor = utils::read.csv(reference_data("data/fmm-two_factor.csv")))
fmm_controls <- list(n_starts = 10, seed = 1, tol = 1e-12, max_iter = 5000)

# The switches of each mixture of factor analysers: loadings, then unique
# variances, equal (C) or varying (U) across profiles.
mfa_switches <- function(code) {
  letter <- function(position) {
    if (identical(substr(code, position, position), "C")) "equal" else "varying"
  }
  list(loadings = letter(1L), variance_model = letter(2L))
}

# Clark et al.'s models by fmm()'s switches.
clark_switches <- list(
  "FMM-1" = list(intercepts = "equal", factor_variances = "zero"),
  "FMM-2E" = list(intercepts = "equal", factor_variances = "equal"),
  "FMM-2" = list(intercepts = "equal", factor_variances = "varying"),
  "FMM-3" = list(factor_variances = "varying"),
  "FMM-4" = list(loadings = "varying", factor_variances = "varying"),
  "FMM-4R" = list(loadings = "varying", variance_model = "varying",
                  factor_variances = "varying"))

fit_fmm <- function(data, switches, K = 2L, q = 1L, vars = fmm_vars) {
  do.call(fmm, c(list(data, vars, n_profiles = K, n_factors = q), switches, fmm_controls))
}

mfa_cases <- data.frame(
  dataset = c(rep("one_factor", 4L), rep("two_factor", 8L)),
  q = c(rep(1L, 8L), rep(2L, 4L)),
  code = rep(c("CCU", "CUU", "UCU", "UUU"), 3L),
  stringsAsFactors = FALSE)
mfa_cases$case <- sprintf("%s %s-%d", mfa_cases$dataset, mfa_cases$code, mfa_cases$q)

mfa_fits <- stats::setNames(lapply(seq_len(nrow(mfa_cases)), \(index) {
  fit_fmm(fmm_data[[mfa_cases$dataset[index]]], mfa_switches(mfa_cases$code[index]),
          q = mfa_cases$q[index])
}), mfa_cases$case)

# One_factor FMM-4R is fitted from k-means starts. From the default random
# starts fmm() reaches a higher maximum there (-4480.395, a 7.4% class, equal to
# OpenMx's best FMM-5R), and the references below are the regular maximum
# (-4480.898), which the k-means starts reach. FMM-2 is fitted from k-means
# starts too: the random starts reach the same maximum with the profiles in
# the other order, and Mplus's intercepts and factor means are stated against
# its reference class, which has to be latents' profile 1 to be compared.
clark_fits <- stats::setNames(lapply(names(clark_switches), \(model) {
  search <- if (model %in% c("FMM-2", "FMM-4R")) list(search = "kmeans") else list()
  fit_fmm(fmm_data$one_factor, c(clark_switches[[model]], search))
}), names(clark_switches))

# A fit's log likelihood, parameter count and BIC, one row.
fit_row <- function(fit) {
  likelihood <- logLik(fit)
  data.frame(log_likelihood = as.numeric(likelihood),
             n_parameters = as.integer(attr(likelihood, "df")), bic = stats::BIC(fit))
}

# The profiles of a fit ranked by the implied mean of y1 (rank 1 = lowest).
y1_rank <- function(fit) {
  profiles <- get_results(fit, "profiles")
  means <- profiles$mean[profiles$indicator == "y1"]
  stats::setNames(rank(means, ties.method = "first"), profiles$profile[profiles$indicator == "y1"])
}

# pgmm stops at a lower maximum for two_factor CCU at q = 2: its best of 21
# starts is 0.69 below the maximum every one of latents' ten starts reaches
# (equivalence/fmm-oracles/r/README.md, Finding 4). A difference of the
# reference's, not of latents.
pgmm_lower <- "two_factor CCU-2"

test_that("mixtures of factor analysers: log likelihood, parameter count and BIC are pgmm's", {
  rows <- do.call(rbind, lapply(seq_len(nrow(mfa_cases)), \(index) {
    case <- mfa_cases[index, ]
    reference <- subset(pgmm$fit, dataset == case$dataset & model == paste0("MFA-", case$code) &
                          K == 2L & q == case$q)
    stopifnot("one pgmm row per case" = nrow(reference) == 1L)
    cbind(case = case$case, fit_row(mfa_fits[[case$case]]),
          setNames(reference[c("log_likelihood", "n_parameters", "bic")],
                   c("pgmm_log_likelihood", "pgmm_n_parameters", "pgmm_bic")))
  }))
  regular <- rows$case != pgmm_lower
  expect_reference(rows[c("case", "n_parameters")],
                   setNames(rows[c("case", "pgmm_n_parameters")], c("case", "n_parameters")),
                   reference = pgmm, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "number of free parameters, mixtures of factor analysers, K = 2",
                   tolerance = 0, key = "case")
  expect_reference(rows[regular, c("case", "log_likelihood")],
                   setNames(rows[regular, c("case", "pgmm_log_likelihood")], c("case", "log_likelihood")),
                   reference = pgmm, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, mixtures of factor analysers, K = 2",
                   tolerance = 1e-6, key = "case")
  expect_reference(rows[regular, c("case", "bic")],
                   setNames(rows[regular, c("case", "pgmm_bic")], c("case", "bic")),
                   reference = pgmm, covers = "fmm()",
                   quantity = "BIC, mixtures of factor analysers, K = 2", tolerance = 2e-6, key = "case")
  expect_known_difference(rows[!regular, c("case", "log_likelihood")],
                          setNames(rows[!regular, c("case", "pgmm_log_likelihood")],
                                   c("case", "log_likelihood")),
                          reference = pgmm, covers = "fmm()",
                          quantity = "log likelihood, two_factor CCU, q = 2",
                          tolerance = 1e-6, key = "case",
                          reason = paste("pgmm's best of 21 starts stops 0.69 below the maximum that all ten of",
                                         "fmm()'s starts reach; pgmm's start for q = 2 is rank one",
                                         "(equivalence/fmm-oracles/r/README.md)."))
  expect_gt(rows$log_likelihood[!regular] - rows$pgmm_log_likelihood[!regular], 0.5)
})

test_that("mixtures of factor analysers: implied proportions, means and covariances are pgmm's", {
  cases <- mfa_cases[mfa_cases$case != pgmm_lower, ]
  compared <- lapply(seq_len(nrow(cases)), \(index) {
    case <- cases[index, ]
    fit <- mfa_fits[[case$case]]
    rank_of <- y1_rank(fit)
    shares <- get_results(fit, "profile_probabilities")
    profiles <- get_results(fit, "profiles")
    covariances <- get_results(fit, "covariances")
    actual <- rbind(
      data.frame(key = sprintf("%s class %d proportion", case$case, rank_of[as.character(shares$profile)]),
                 estimate = shares$probability),
      data.frame(key = sprintf("%s class %d mean %s", case$case, rank_of[as.character(profiles$profile)],
                               profiles$indicator),
                 estimate = profiles$mean),
      data.frame(key = sprintf("%s class %d covariance %s~~%s", case$case,
                               rank_of[as.character(covariances$profile)],
                               covariances$indicator, covariances$indicator_2),
                 estimate = covariances$covariance))
    rows <- subset(pgmm$moments, dataset == case$dataset & model == paste0("MFA-", case$code) &
                     q == case$q)
    label <- ifelse(rows$parameter_type == "class_proportion", "proportion",
                    ifelse(rows$parameter_type == "implied_mean", paste("mean", rows$indicator),
                           paste("covariance", rows$indicator)))
    expected <- data.frame(key = sprintf("%s class %d %s", case$case, rows$class, label),
                           estimate = rows$estimate)
    stopifnot("2 proportions, 12 means and 42 covariances" = nrow(expected) == 56L)
    # latents lists every covariance both ways round; keep pgmm's half.
    actual <- actual[match(expected$key, actual$key), ]
    stopifnot("every pgmm moment is in latents' tables" = !anyNA(actual$key))
    list(actual = actual, expected = expected)
  })
  expect_reference(do.call(rbind, lapply(compared, `[[`, "actual")),
                   do.call(rbind, lapply(compared, `[[`, "expected")),
                   reference = pgmm, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "implied class proportions, means and covariances, mixtures of factor analysers",
                   tolerance = 1e-4, key = "key")
})

test_that("log likelihoods are OpenMx's: mixtures of factor analysers and FMM-1 to FMM-4R (one_factor)", {
  # OpenMx's best is an improper or spurious small-class maximum for CUU, UUU
  # and FMM-4R; there the best regular solution (every class >= 10%, nothing on
  # a bound) is the reference, which fmm() reports.
  regular <- c("MFA-CUU", "MFA-UUU", "FMM-4R")
  reference_row <- function(name) {
    wanted <- if (name %in% regular) "OpenMx-regular" else "OpenMx"
    row <- subset(openmx$fit, program == wanted & model == name)
    stopifnot("one OpenMx row" = nrow(row) == 1L)
    row
  }
  fits <- c(stats::setNames(mfa_fits[sprintf("one_factor %s-1", c("CCU", "CUU", "UCU", "UUU"))],
                            paste0("MFA-", c("CCU", "CUU", "UCU", "UUU"))),
            clark_fits)
  actual <- do.call(rbind, lapply(names(fits), \(model) cbind(model = model, fit_row(fits[[model]]))))
  expected <- do.call(rbind, lapply(names(fits), \(model) {
    reference_row(model)[c("model", "log_likelihood", "n_parameters", "bic")]
  }))
  expect_reference(actual[c("model", "n_parameters")], expected[c("model", "n_parameters")],
                   reference = openmx, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "number of free parameters, one_factor, K = 2", tolerance = 0, key = "model")
  expect_reference(actual[c("model", "log_likelihood")], expected[c("model", "log_likelihood")],
                   reference = openmx, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, one_factor, K = 2", tolerance = 5e-6, key = "model")
  expect_reference(actual[c("model", "bic")], expected[c("model", "bic")],
                   reference = openmx, covers = "fmm()",
                   quantity = "BIC, one_factor, K = 2", tolerance = 1e-5, key = "model")
})

# Mplus's rows of one run, each class renamed to the latents profile with the
# nearest implied mean of y1 (intercept + loading x factor mean), keyed alike
# with latents' tables. Mplus's reference class (factor mean fixed at 0) must
# be latents' profile 1, latents' reference.
mplus_rows <- function(fit, rows) {
  rows$indicator <- tolower(rows$indicator)
  rows$class <- as.character(rows$class)
  rows <- rows[rows$parameter_type != "class_logit", ]
  classes <- unique(rows$class)
  implied <- vapply(classes, \(k) {
    intercept <- rows$estimate[rows$class == k & rows$parameter_type == "intercept" & rows$indicator == "y1"]
    loading <- rows$estimate[rows$class == k & rows$parameter_type == "loading" & rows$indicator == "y1"]
    factor_mean <- rows$estimate[rows$class == k & rows$parameter_type == "factor_mean"]
    intercept + sum(loading * factor_mean)
  }, numeric(1))
  profiles <- get_results(fit, "profiles")
  latents_y1 <- profiles$mean[profiles$indicator == "y1"]
  profile_of <- vapply(implied, \(value) profiles$profile[profiles$indicator == "y1"][which.min(abs(latents_y1 - value))],
                       numeric(1))
  references <- unique(rows$class[rows$parameter_type == "factor_mean" & is.na(rows$se) &
                                    abs(rows$estimate) < 1e-12])
  stopifnot("Mplus's classes pair one to one with latents' profiles" = !anyDuplicated(profile_of),
            "Mplus's reference class is latents' profile 1" =
              length(references) != 1L || identical(unname(profile_of[references]), 1))
  rows$profile <- unname(profile_of[rows$class])
  rows$key <- with(rows, ifelse(parameter_type %in% c("loading", "intercept", "residual_variance"),
                                sprintf("%d %s %s", profile, parameter_type, indicator),
                                sprintf("%d %s", profile, parameter_type)))
  rows
}

# latents' estimates and errors keyed as mplus_rows() keys Mplus's.
latents_rows <- function(fit, vcov_type = "observed", clark = TRUE) {
  get <- function(table) get_results(fit, table, vcov_type = vcov_type)
  loadings <- get("loadings")
  unique_variances <- get("unique_variances")
  parts <- list(
    data.frame(key = sprintf("%d loading %s", loadings$profile, loadings$indicator),
               estimate = loadings$loading, se = loadings$standard_error),
    data.frame(key = sprintf("%d residual_variance %s", unique_variances$profile, unique_variances$indicator),
               estimate = unique_variances$unique_variance, se = unique_variances$standard_error))
  if (clark) {
    intercepts <- get("intercepts")
    factor_means <- get("factor_means")
    covariances <- get("factor_covariances")
    parts <- c(parts, list(
      data.frame(key = sprintf("%d intercept %s", intercepts$profile, intercepts$indicator),
                 estimate = intercepts$intercept, se = intercepts$standard_error),
      data.frame(key = sprintf("%d factor_mean", factor_means$profile),
                 estimate = factor_means$mean, se = factor_means$standard_error),
      data.frame(key = sprintf("%d factor_variance", covariances$profile),
                 estimate = covariances$covariance, se = covariances$standard_error)))
  } else {
    # The profile means' errors have one type only; this table takes no vcov_type.
    profiles <- get_results(fit, "profiles")
    parts <- c(parts, list(
      data.frame(key = sprintf("%d intercept %s", profiles$profile, profiles$indicator),
                 estimate = profiles$mean, se = profiles$mean_standard_error)))
  }
  do.call(rbind, parts)
}

mplus_run <- function(name) {
  found <- list(fit = subset(mplus$fit, run == name), parameters = subset(mplus$parameters, run == name))
  stopifnot("one Mplus run" = nrow(found$fit) == 1L && nrow(found$parameters) > 0L)
  found
}

test_that("mixtures of factor analysers: estimates and ML errors are Mplus's (one_factor, q = 1)", {
  compared <- lapply(c("CCU", "CUU", "UCU"), \(code) {
    fit <- mfa_fits[[sprintf("one_factor %s-1", code)]]
    run <- mplus_run(sprintf("onefactor-mfa-%s-k2-ml", tolower(code)))
    # The factor of a mixture of factor analysers has mean 0 and variance 1,
    # fixed in both programs: the free parameters are these three kinds.
    rows <- subset(mplus_rows(fit, run$parameters),
                   parameter_type %in% c("loading", "intercept", "residual_variance"))
    ours <- latents_rows(fit, clark = FALSE)
    ours <- ours[match(rows$key, ours$key), ]
    stopifnot("every Mplus parameter is in latents' tables" = !anyNA(ours$key))
    loading <- startsWith(sub("^[0-9]+ ", "", rows$key), "loading")
    list(actual = data.frame(key = paste(code, rows$key),
                             estimate = ifelse(loading, abs(ours$estimate), ours$estimate), se = ours$se),
         expected = data.frame(key = paste(code, rows$key),
                               estimate = ifelse(loading, abs(rows$estimate), rows$estimate), se = rows$se),
         likelihood = data.frame(model = code, log_likelihood = as.numeric(logLik(fit))),
         mplus_likelihood = data.frame(model = code, log_likelihood = run$fit$log_likelihood))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("likelihood"), bind("mplus_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, mixtures of factor analysers CCU, CUU, UCU (one_factor, K = 2)",
                   tolerance = 1e-4, key = "model")
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "loadings (absolute value), unique variances and means, CCU, CUU, UCU",
                   tolerance = 1e-5, key = "key",
                   note = "The sign of a factor's loading column is arbitrary; loadings are compared in absolute value.")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "ML standard errors of loadings, unique variances and means, CCU, CUU, UCU",
                   tolerance = 1e-4, measure = "relative", key = "key")
})

test_that("FMM-1 to FMM-3: estimates and ML errors are Mplus's (one_factor)", {
  grid <- c("FMM-1" = "fmm-1", "FMM-2E" = "fmm-2", "FMM-2" = "fmm-3", "FMM-3" = "fmm-4")
  compared <- lapply(names(grid), \(model) {
    fit <- clark_fits[[model]]
    run <- mplus_run(sprintf("onefactor-%s-k2-ml", grid[[model]]))
    rows <- mplus_rows(fit, run$parameters)
    ours <- latents_rows(fit)
    ours <- ours[match(rows$key, ours$key), ]
    stopifnot("every Mplus parameter is in latents' tables" = !anyNA(ours$key))
    list(actual = data.frame(key = paste(model, rows$key), estimate = ours$estimate, se = ours$se),
         expected = data.frame(key = paste(model, rows$key), estimate = rows$estimate, se = rows$se),
         likelihood = data.frame(model = model, log_likelihood = as.numeric(logLik(fit))),
         mplus_likelihood = data.frame(model = model, log_likelihood = run$fit$log_likelihood))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("likelihood"), bind("mplus_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, FMM-1, FMM-2E, FMM-2, FMM-3 (one_factor, K = 2)",
                   tolerance = 1e-4, key = "model")
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "loadings, intercepts, unique variances, factor means and variances, FMM-1 to FMM-3",
                   tolerance = 1e-4, key = "key")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "ML standard errors, FMM-1 to FMM-3", tolerance = 1e-3, measure = "relative",
                   key = "key")
})

test_that("FMM-2: robust errors and the MLR scaling correction are Mplus's", {
  fit <- clark_fits[["FMM-2"]]
  run <- mplus_run("onefactor-fmm-3-k2-mlr")
  rows <- mplus_rows(fit, run$parameters)
  ours <- latents_rows(fit, vcov_type = "robust")
  ours <- ours[match(rows$key, ours$key), ]
  n <- nrow(fmm_data$one_factor)
  expect_reference(data.frame(key = rows$key, se = ours$se),
                   data.frame(key = rows$key, se = rows$se * sqrt(n / (n - 1))),
                   reference = mplus, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "robust (MLR) standard errors, FMM-2 (one_factor)", tolerance = 1e-3,
                   measure = "relative", key = "key",
                   note = "Mplus's MLR errors carry no n / (n - 1) factor and latents' do (CR1): Mplus's times sqrt(n / (n - 1)).")
  robust <- parameter_inference(fit, vcov_type = "robust")
  expect_reference(attr(robust, "scaling_correction"), run$fit$scaling_correction, reference = mplus,
                   covers = "parameter_inference.multilpa()",
                   quantity = "MLR scaling correction factor, FMM-2 (one_factor)", tolerance = 1e-4)
})

test_that("one profile is the factor analysis model of factanal() and of Mplus", {
  data <- fmm_data$one_factor
  fit <- fmm(data, fmm_vars, n_profiles = 1, n_factors = 1, n_starts = 1, seed = 1, tol = 1e-13,
             max_iter = 20000)
  # factanal() fits the correlation matrix; its maximum, scaled by the ML
  # standard deviations, is the model's, and the log likelihood follows.
  x <- as.matrix(data[fmm_vars])
  n <- nrow(x)
  analysis <- stats::factanal(x, factors = 1)
  scale <- sqrt(diag(stats::cov(x)) * (n - 1) / n)
  correlation <- tcrossprod(analysis$loadings[, 1L]) + diag(analysis$uniquenesses)
  sigma <- correlation * tcrossprod(scale)
  sample_covariance <- stats::cov(x) * (n - 1) / n
  log_likelihood <- -n / 2 * (ncol(x) * log(2 * pi) +
                                as.numeric(determinant(sigma, logarithm = TRUE)$modulus) +
                                sum(diag(solve(sigma, sample_covariance))))
  expect_reference(as.numeric(logLik(fit)), log_likelihood, reference = "stats",
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood of one profile, the one-factor model (one_factor)",
                   tolerance = 1e-6)
  run <- mplus_run("onefactor-cfa-1class-k1-ml")
  expect_reference(cbind(model = "one profile", fit_row(fit)[c("log_likelihood", "n_parameters")]),
                   cbind(model = "one profile", run$fit[c("log_likelihood", "n_parameters")]), reference = mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood and parameter count of one profile (one_factor)", tolerance = 1e-4,
                   key = "model")
})

test_that("fmm() reproduces the User's Guide factor mixtures ex7.17 and ex7.26", {
  cases <- list(ex7.17 = list(model = "FMM-2E", K = 2L), ex7.26 = list(model = "FMM-1", K = 3L))
  ug_vars <- paste0("y", seq_len(5L))
  compared <- lapply(names(cases), \(example) {
    data <- utils::read.table(reference_data(sprintf("data/fmm-%s.dat", example)),
                              col.names = c(ug_vars, "class"))
    case <- cases[[example]]
    fit <- fit_fmm(data, clark_switches[[case$model]], K = case$K, vars = ug_vars)
    n <- nrow(data)
    rows <- mplus_rows(fit, subset(mplus_ug$parameters, run == example))
    ours <- latents_rows(fit, vcov_type = "robust")
    ours <- ours[match(rows$key, ours$key), ]
    stopifnot("every published parameter is in latents' tables" = !anyNA(ours$key))
    robust <- parameter_inference(fit, vcov_type = "robust")
    published <- subset(mplus_ug$fit, run == example)
    list(fit = cbind(example = example, fit_row(fit),
                     scaling_correction = attr(robust, "scaling_correction")),
         published_fit = cbind(example = example,
                               published[c("log_likelihood", "n_parameters", "bic", "scaling_correction")]),
         actual = data.frame(key = paste(example, rows$key), estimate = ours$estimate, se = ours$se),
         expected = data.frame(key = paste(example, rows$key), estimate = rows$estimate,
                               se = rows$se * sqrt(n / (n - 1))))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("fit")[c("example", "n_parameters")], bind("published_fit")[c("example", "n_parameters")],
                   reference = mplus_ug, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "number of free parameters, User's Guide ex7.17 and ex7.26", tolerance = 0,
                   key = "example")
  expect_reference(bind("fit")[c("example", "log_likelihood")], bind("published_fit")[c("example", "log_likelihood")],
                   reference = mplus_ug, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, User's Guide ex7.17 and ex7.26", tolerance = 5e-4, key = "example")
  expect_reference(bind("fit")[c("example", "bic")], bind("published_fit")[c("example", "bic")],
                   reference = mplus_ug, covers = "fmm()",
                   quantity = "BIC, User's Guide ex7.17 and ex7.26", tolerance = 1e-3, key = "example")
  expect_reference(bind("fit")[c("example", "scaling_correction")],
                   bind("published_fit")[c("example", "scaling_correction")],
                   reference = mplus_ug, covers = "parameter_inference.multilpa()",
                   quantity = "MLR scaling correction factor, User's Guide ex7.17 and ex7.26", tolerance = 6e-5,
                   key = "example")
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus_ug, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "estimates, User's Guide ex7.17 and ex7.26", tolerance = 6e-4, key = "key")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus_ug, covers = c("fmm()", "get_results.multilpa()"),
                   quantity = "robust (MLR) standard errors, User's Guide ex7.17 and ex7.26", tolerance = 6e-4,
                   key = "key",
                   note = "Mplus's MLR errors carry no n / (n - 1) factor and latents' do (CR1): Mplus's times sqrt(n / (n - 1)).")
})

test_that("enumerate_fmm() candidates are pgmm's mixtures of factor analysers at one and two profiles", {
  grid <- do.call(enumerate_fmm, c(list(fmm_data$one_factor, fmm_vars, n_profiles = 1:2,
                                        model = c("CCU", "UCU")), fmm_controls))
  candidates <- get_candidates(grid)
  actual <- data.frame(key = sprintf("MFA-%s K = %d", sub("-1$", "", candidates$model), candidates$n_profiles),
                       log_likelihood = candidates$log_likelihood, n_parameters = candidates$n_parameters,
                       bic = candidates$bic_individual)
  rows <- subset(pgmm$fit, dataset == "one_factor" & model %in% c("MFA-CCU", "MFA-UCU") & q == 1L)
  expected <- data.frame(key = sprintf("%s K = %d", rows$model, rows$K), log_likelihood = rows$log_likelihood,
                         n_parameters = rows$n_parameters, bic = rows$bic)
  expect_reference(actual[c("key", "n_parameters")], expected[c("key", "n_parameters")], reference = pgmm,
                   covers = c("enumerate_fmm()", "get_candidates()"),
                   quantity = "number of free parameters, CCU and UCU at one and two profiles (one_factor)",
                   tolerance = 0, key = "key")
  expect_reference(actual[c("key", "log_likelihood", "bic")], expected[c("key", "log_likelihood", "bic")],
                   reference = pgmm, covers = c("enumerate_fmm()", "get_candidates()"),
                   quantity = "log likelihood and BIC, CCU and UCU at one and two profiles (one_factor)",
                   tolerance = 2e-6, key = "key")
})
