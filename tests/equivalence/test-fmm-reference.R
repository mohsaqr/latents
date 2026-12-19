# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm() with continuous indicators (mixtures of factor analysers and Clark et
# al.'s factor mixture models): the likelihood written from the loadings and
# unique variances, and the recovery of known parameters. (test-fmm.R and
# test-fmm-rotation.R compare the same models with pgmm, OpenMx, Mplus,
# factanal() and the User's Guide.)
#
# Independent code (helper-factor-mixture-reference.R). The loadings, unique
# variances, intercepts, factor means and factor variances are read from the
# fit's tables; each profile's mean nu + Lambda alpha and dense covariance
# Lambda Phi Lambda' + Theta are built from them, and the log likelihood is
# the sum over rows of the log of the mixture of multivariate normal
# densities (solve() and determinant()). No integral and no iteration on the
# reference's side. The tables are unrounded, so the reference is the
# likelihood at the same point: 1e-10 relative. The same moments are
# compared with the means and covariances coef() reports (1e-10), and the
# posterior probabilities with Bayes' rule on the same terms (1e-8, the first
# 25 rows of each fit).
#
# Recovery. Data drawn in base R from the definition
# (fmr_simulate_factor_mixture()), three seeds per design, n = 3000. Each
# tabled estimate must lie within four of its standard errors (observed
# information) of the value that generated the data: a two-sided test at
# about 6e-5 per parameter, fixed before the first run. The fitted profiles
# are matched to the generating ones by the labelling nearest the truth in
# standard errors; with shared intercepts the truth is restated with the
# first fitted profile as the reference (fmr_relabel_parts()). The sign of a
# factor of a mixture of factor analysers is free: a fitted column of
# loadings is compared with the sign that makes its sum positive.

fr_vars <- paste0("y", 1:6)
fr_data <- list(
  one_factor = utils::read.csv(reference_data("data/fmm-one_factor.csv")),
  two_factor = utils::read.csv(reference_data("data/fmm-two_factor.csv")),
  ex717 = stats::setNames(utils::read.table(reference_data("data/fmm-ex7.17.dat")),
                          c(paste0("y", 1:5), "c")))
fr_controls <- list(n_starts = 10, seed = 1, tol = 1e-12, max_iter = 5000)
fr_fit <- function(data, vars = fr_vars, ...) {
  do.call(fmm, c(list(data, vars, n_profiles = 2), list(...), fr_controls))
}

# ---- the recovery designs ---------------------------------------------------

fr_part <- function(nu, lambda, theta, alpha = 0, psi = 1) {
  fmr_named_part(fr_vars, "factor_1", nu = nu, lambda = lambda, theta = theta, alpha = alpha,
                 psi = psi)
}
fr_designs <- list(
  mfa = list(
    label = "mixture of factor analysers, loadings and unique variances by profile, n = 3000",
    clark = FALSE, equal_intercepts = FALSE, logit = 0.4,
    arguments = list(loadings = "varying", variance_model = "varying"),
    parts = list(fr_part(c(0, 0.5, -0.3, 0.2, 1, -0.5), c(1, 0.8, 0.7, 0.9, 0.6, 0.75),
                         rep(0.5, 6L)),
                 fr_part(c(2.5, 2, 2.2, 3, 3.5, 1.5), c(0.5, 0.9, 1.1, 0.6, 0.8, 1),
                         c(0.3, 0.4, 0.6, 0.5, 0.7, 0.4)))),
  factor_means = list(
    label = "factor mixture, equal intercepts, factor mean and variance by profile, n = 3000",
    clark = TRUE, equal_intercepts = TRUE, logit = 0.4,
    arguments = list(intercepts = "equal", factor_variances = "varying"),
    parts = list(fr_part(c(0, 0.5, -0.3, 0.2, 1, -0.5), c(1, 0.8, 0.7, 0.9, 0.6, 0.75),
                         rep(0.5, 6L)),
                 fr_part(c(0, 0.5, -0.3, 0.2, 1, -0.5), c(1, 0.8, 0.7, 0.9, 0.6, 0.75),
                         rep(0.5, 6L), alpha = 3, psi = 0.5))),
  intercepts = list(
    label = "factor mixture, intercepts and factor variance by profile, n = 3000",
    clark = TRUE, equal_intercepts = FALSE, logit = -0.4,
    arguments = list(factor_variances = "varying"),
    parts = list(fr_part(c(0, 0.5, -0.3, 0.2, 1, -0.5), c(1, 0.8, 0.7, 0.9, 0.6, 0.75),
                         rep(0.5, 6L)),
                 fr_part(c(2.5, 2, 2.2, 3, 3.5, 1.5), c(1, 0.8, 0.7, 0.9, 0.6, 0.75),
                         rep(0.5, 6L), psi = 2))))
fr_seeds <- c(101L, 102L, 103L)
fr_simulated <- lapply(fr_designs, function(design) {
  lapply(stats::setNames(fr_seeds, fr_seeds), function(seed) {
    data <- fmr_simulate_factor_mixture(3000L, design$parts, rbind(design$logit, 0), seed = seed)
    list(data = data, vars = fr_vars, clark = design$clark,
         fit = do.call(fr_fit, c(list(data), design$arguments)))
  })
})

# ---- fits of test-fmm.R's data ----------------------------------------------

fr_case <- function(data, clark, vars = fr_vars, ...) {
  list(data = data, vars = vars, clark = clark, fit = fr_fit(data, vars, ...))
}
fr_cases <- c(
  list(
    "one_factor CCU-1" = fr_case(fr_data$one_factor, FALSE, loadings = "equal",
                                 variance_model = "equal"),
    "one_factor UUU-1" = fr_case(fr_data$one_factor, FALSE, loadings = "varying",
                                 variance_model = "varying"),
    "two_factor CUU-2" = fr_case(fr_data$two_factor, FALSE, n_factors = 2, loadings = "equal",
                                 variance_model = "varying"),
    "two_factor UCU-2" = fr_case(fr_data$two_factor, FALSE, n_factors = 2,
                                 loadings = "varying", variance_model = "equal"),
    "one_factor FMM-1" = fr_case(fr_data$one_factor, TRUE, intercepts = "equal",
                                 factor_variances = "zero"),
    "one_factor FMM-2" = fr_case(fr_data$one_factor, TRUE, intercepts = "equal",
                                 factor_variances = "varying"),
    "one_factor FMM-3" = fr_case(fr_data$one_factor, TRUE, factor_variances = "varying"),
    "ex7.17 FMM-2E" = fr_case(fr_data$ex717, TRUE, vars = paste0("y", 1:5),
                              intercepts = "equal", factor_variances = "equal")),
  unlist(lapply(names(fr_designs), function(design) {
    stats::setNames(fr_simulated[[design]], sprintf("%s, seed %d", design, fr_seeds))
  }), recursive = FALSE))

# The fit's tables, unrounded. A mixture of factor analysers has standard
# normal factors and no intercept table: its intercepts are the profile means.
fr_tables <- function(case) {
  table <- function(what) as.data.frame(get_results(case$fit, what))
  tables <- list(loadings = table("loadings"), unique_variances = table("unique_variances"))
  if (case$clark) {
    return(c(tables, list(intercepts = table("intercepts"), factor_means = table("factor_means"),
                          factor_covariances = table("factor_covariances"))))
  }
  profiles <- table("profiles")
  factors <- unique(tables$loadings$factor)
  c(tables, list(
    intercepts = data.frame(profile = profiles$profile, indicator = profiles$indicator,
                            intercept = profiles$mean,
                            standard_error = profiles$mean_standard_error),
    factor_covariances = data.frame(
      profile = rep(unique(profiles$profile), each = length(factors)),
      factor = factors, with = factors, covariance = 1, standard_error = NA_real_)))
}
fr_reference <- function(case) {
  coefficients <- coef(case$fit)
  moments <- lapply(fmr_parts_from_tables(fr_tables(case), case$vars), fmr_factor_moments)
  prior <- coefficients[sprintf("profile.probability.profile_%d.group_class_1",
                                seq_along(moments))]
  pairs <- which(lower.tri(diag(length(case$vars)), diag = TRUE), arr.ind = TRUE)
  ours <- unlist(lapply(seq_along(moments), function(profile) {
    c(coefficients[sprintf("measurement.mean.profile_%d.%s", profile, case$vars)],
      coefficients[sprintf("measurement.covariance.profile_%d.%s:%s", profile,
                           case$vars[pairs[, 1L]], case$vars[pairs[, 2L]])])
  }))
  built <- unlist(lapply(moments, function(moment) c(moment$mean, moment$covariance[pairs])))
  c(fmr_normal_mixture(as.matrix(case$data[case$vars]), unname(prior), moments),
    list(moments = data.frame(key = names(ours), ours = unname(ours), built = unname(built))))
}
fr_references <- lapply(fr_cases, fr_reference)
fr_tabled <- c("fmm()", "get_results.multilpa()")

test_that("the log likelihood is the dense normal mixture built from loadings and unique variances", {
  cases <- names(fr_cases)
  expect_identical(length(cases), 17L)
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      as.numeric(logLik(fr_cases[[case]]$fit))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      fr_references[[case]]$log_likelihood
    }, numeric(1))),
    reference = "independent: dense Gaussian mixture likelihood from the tabled loadings and unique variances",
    covers = c(fr_tabled, "logLik.multilpa()"), tolerance = 1e-10, measure = "relative",
    key = "case", quantity = "log likelihood at the tabled estimates, factor mixture")
})

test_that("coef() holds the means and covariances the loadings and unique variances imply", {
  invisible(lapply(names(fr_cases), function(case) {
    moments <- fr_references[[case]]$moments
    expect_reference(data.frame(key = moments$key, value = moments$ours),
                     data.frame(key = moments$key, value = moments$built),
                     reference = "independent: nu + Lambda alpha and Lambda Phi Lambda' + Theta from the fit's tables",
                     covers = c(fr_tabled, "coef.multilpa()"), tolerance = 1e-10, key = "key",
                     quantity = sprintf("implied means and covariances, %s", case))
  }))
})

test_that("the posterior probabilities are Bayes' rule on the independent likelihood terms", {
  invisible(lapply(names(fr_cases), function(case) {
    table <- as.data.frame(get_results(fr_cases[[case]]$fit, "posteriors"))
    first <- seq_len(25L)
    ours <- vapply(1:2, function(profile) {
      table$posterior[table$profile == profile & table$row %in% first]
    }, numeric(length(first)))
    expect_reference(ours, fr_references[[case]]$posteriors[first, ],
                     reference = "independent: Bayes' rule on the dense Gaussian mixture likelihood",
                     covers = fr_tabled, tolerance = 1e-8,
                     quantity = sprintf("posterior probabilities of the profiles, first 25 rows, %s", case))
  }))
})

# Every tabled estimate with a standard error, one row each (a shared
# parameter once), keyed by table, profile and cell.
fr_rows <- function(case) {
  tables <- fr_tables(case)
  long <- function(name, value, cell) {
    table <- tables[[name]]
    estimate <- table[[value]]
    if (identical(name, "loadings") && !case$clark) {
      # The sign that makes each profile's column sum positive.
      estimate <- estimate * ave(estimate, table$profile, table$factor,
                                 FUN = function(column) sign(sum(column)))
    }
    data.frame(table = name, profile = table$profile, cell = cell(table), estimate = estimate,
               standard_error = table$standard_error)
  }
  rows <- rbind(
    long("loadings", "loading", function(table) paste(table$indicator, table$factor)),
    long("unique_variances", "unique_variance", function(table) table$indicator),
    long("intercepts", "intercept", function(table) table$indicator),
    if (case$clark) rbind(
      long("factor_means", "mean", function(table) table$factor),
      long("factor_covariances", "covariance", function(table) paste(table$factor, table$with))))
  rows <- rows[!is.na(rows$standard_error), ]
  # A parameter shared by the profiles is one row (equal to ten digits).
  rows[!duplicated(data.frame(rows$table, rows$cell, signif(rows$estimate, 10))), ]
}
fr_truth <- function(rows, parts, clark) {
  vapply(seq_len(nrow(rows)), function(row) {
    part <- parts[[rows$profile[[row]]]]
    cell <- strsplit(rows$cell[[row]], " ", fixed = TRUE)[[1L]]
    switch(rows$table[[row]],
           loadings = part$lambda[cell[[1L]], cell[[2L]]],
           unique_variances = part$theta[[cell]],
           intercepts = if (clark) part$nu[[cell]] else fmr_factor_moments(part)$mean[[cell]],
           factor_means = part$alpha[[cell]],
           factor_covariances = part$psi[cell[[1L]], cell[[2L]]])
  }, numeric(1))
}

test_that("fmm() recovers the parameters that generated factor mixtures", {
  invisible(lapply(names(fr_designs), function(name) {
    design <- fr_designs[[name]]
    invisible(lapply(fr_seeds, function(seed) {
      rows <- fr_rows(fr_simulated[[name]][[as.character(seed)]])
      key <- paste(rows$table, rows$profile, rows$cell)
      estimates <- stats::setNames(rows$estimate, key)
      errors <- stats::setNames(rows$standard_error, key)
      truth <- fmr_best_truth(estimates, function(order) {
        stats::setNames(fr_truth(rows, fmr_relabel_parts(design$parts, order,
                                                         design$equal_intercepts),
                                 design$clark), key)
      }, fmr_orders(2L), errors)
      fmr_expect_recovered(estimates, errors, truth, fr_tabled,
                           "a factor mixture drawn in base R from its definition",
                           design$label, seed)
    }))
  }))
})
