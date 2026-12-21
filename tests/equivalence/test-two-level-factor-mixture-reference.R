# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures, fmm(cluster =, n_group_classes =): the likelihood
# written from the model's definition, and the recovery of known parameters.
# (test-two-level-factor-mixture.R compares the same model with Mplus.)
#
# Independent code (helper-factor-mixture-reference.R). The parameters are
# read from coef() by name; the normal density has its dense covariance
# matrix psi_c lambda lambda' + Theta (solve() and determinant()), where the
# package works with the diagonal and a rank-one update; the integrals are
# Gauss-Hermite sums (nodes from the eigenvalues of the Jacobi matrix), where
# the package sums equally spaced nodes from -7 to 7.
# * A cluster factor and a random class logit: 160 nodes for the cluster
#   factor and 48 for the logit effect. On the User's Guide data 320 and 96
#   nodes move this sum by 5e-9; the package doubles its own nodes until the
#   log likelihood moves by less than 1e-5, and reports what is left (1.7e-7
#   and 2.7e-7 there). Tolerance 1e-8 relative (5e-5 at a log likelihood of
#   5000), which is that stopping rule for the two rules of the model.
# * Classes of clusters, continuous indicators: no integral on either side.
#   Tolerance 1e-10 relative.
# * Classes of clusters, binary indicators: 121 nodes for the person's factor
#   (241 and 481 nodes move the sum by 2e-11). Tolerance 1e-8 relative, the
#   package's stopping rule as above.
# * Posterior probabilities of the classes of clusters and of the profiles,
#   by Bayes' rule on the same terms: 1e-8 (the first 25 clusters and persons
#   of each fit).
#
# Recovery. The data are drawn in base R from the model's definition
# (fmr_simulate_two_level(); simulab has no two-level factor mixture; the
# package's own simulate() is tested in test-simulate-clusters-survival.R),
# three seeds per design. Each estimate must lie
# within four of its standard errors (observed information, vcov()) of the
# value that generated the data: a two-sided test at about 6e-5 per
# parameter, fixed before the first run. The designs (2000 persons in 200
# clusters, 1800 in 150, 6000 in 300) give standard errors, at seed 101, of
# 0.05 to 0.12 for the intercepts, 0.02 to 0.04 for the loadings and 0.04 to
# 0.13 for the log variances of continuous indicators, 0.09 to 0.19 for
# thresholds, 0.10 to 0.16 for the loadings and 0.22 for the log factor
# variances of binary ones, 0.06 to 0.21 for the logits and 0.13 to 0.24 for
# the logit effect. The fitted labels are matched to the generating
# ones by the labelling nearest the truth in standard errors.

tl_items <- list(y = paste0("y", 1:5), u = paste0("u", 1:8))
tl_read <- function(name, columns) {
  stats::setNames(utils::read.table(reference_data(
    file.path("data", "two-level-factor-mixture", name))), columns)
}
tl_continuous <- tl_read("ex10.4.dat", c(tl_items$y, "class", "clus"))
tl_binary <- tl_read("ex10.5.dat", c(tl_items$u, "dumb", "dum", "clus"))
tl_covers <- c("fmm()", "logLik.latents_fmm_two_level()", "coef.latents_fmm_two_level()")

# ---- the recovery designs ---------------------------------------------------

tl_designs <- fmr_two_level_designs()
tl_seeds <- c(101L, 102L, 103L)

tl_vars <- function(design) {
  sprintf("%s%d", if (design$model$binary) "u" else "y", seq_along(design$parameters$within))
}
tl_simulated <- lapply(tl_designs, function(design) {
  lapply(stats::setNames(tl_seeds, tl_seeds), function(seed) {
    data <- fmr_simulate_two_level(design$parameters, design$n_clusters, design$cluster_size,
                                   binary = design$model$binary, seed = seed)
    vars <- tl_vars(design)
    fit <- do.call(fmm, c(list(data, vars, n_profiles = 2, cluster = "cluster", seed = 1),
                          if (design$model$binary) list(categorical = vars), design$arguments))
    list(data = data, fit = fit)
  })
})

# ---- the fits of the User's Guide data (as in test-two-level-factor-mixture.R)

tl_fits <- list(
  ug10_4 = fmm(tl_continuous, tl_items$y, n_profiles = 2, intercepts = "equal", cluster = "clus",
               n_starts = 8, seed = 1),
  means10_4 = fmm(tl_continuous, tl_items$y, n_profiles = 2, factor_variances = "varying",
                  cluster = "clus", n_starts = 8, seed = 1),
  classes10_4 = fmm(tl_continuous, tl_items$y, n_profiles = 2, cluster = "clus",
                    n_group_classes = 2, seed = 1),
  ug10_5 = fmm(tl_binary, tl_items$u, n_profiles = 2, categorical = tl_items$u,
               factor_variances = "varying", cluster = "clus", n_group_classes = 2, seed = 1))

# Every fit with its data: the four above and the twelve simulated ones.
tl_cases <- c(
  list(ug10_4 = list(fit = tl_fits$ug10_4, data = tl_continuous, cluster = "clus"),
       means10_4 = list(fit = tl_fits$means10_4, data = tl_continuous, cluster = "clus"),
       classes10_4 = list(fit = tl_fits$classes10_4, data = tl_continuous, cluster = "clus"),
       ug10_5 = list(fit = tl_fits$ug10_5, data = tl_binary, cluster = "clus")),
  unlist(lapply(names(tl_designs), function(design) {
    stats::setNames(lapply(tl_simulated[[design]], function(one) c(one, cluster = "cluster")),
                    sprintf("%s, seed %d", design, tl_seeds))
  }), recursive = FALSE))

# The independent likelihood (and posteriors) of one case at its estimates.
tl_reference <- function(case) {
  fit <- case$fit
  values <- as.matrix(case$data[fit$vars])
  parameters <- fmr_two_level_parameters(coef(fit), fit$vars, fit$n_profiles,
                                         fit$n_group_classes)
  if (fit$n_group_classes == 1L) {
    return(list(log_likelihood = fmr_two_level_factor_log_likelihood(
      values, case$data[[case$cluster]], parameters)))
  }
  fmr_two_level_classes(values, case$data[[case$cluster]], parameters,
                        binary = identical(fit$family, "binary"))
}
tl_references <- lapply(tl_cases, tl_reference)
tl_kind <- vapply(tl_cases, function(case) {
  if (case$fit$n_group_classes == 1L) "factor" else case$fit$family
}, "")
tl_log_likelihoods <- function(cases, ours) {
  data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
    if (ours) as.numeric(logLik(tl_cases[[case]]$fit)) else tl_references[[case]]$log_likelihood
  }, numeric(1)))
}

test_that("the log likelihood is the dense-covariance Gauss-Hermite integral at coef(): a cluster factor", {
  cases <- names(tl_cases)[tl_kind == "factor"]
  expect_identical(length(cases), 8L)
  # 1e-8 relative: the package stops doubling its nodes at 1e-5 per rule.
  expect_reference(tl_log_likelihoods(cases, TRUE), tl_log_likelihoods(cases, FALSE),
                   reference = "independent: likelihood from the model's definition, dense normal density, Gauss-Hermite 160 x 48",
                   covers = tl_covers, tolerance = 1e-8, measure = "relative", key = "case",
                   quantity = "log likelihood at coef(), two-level factor mixture with a cluster factor")
})

test_that("the log likelihood is the dense-covariance sum over classes of clusters at coef(): continuous indicators", {
  cases <- names(tl_cases)[tl_kind == "gaussian"]
  expect_identical(length(cases), 4L)
  expect_reference(tl_log_likelihoods(cases, TRUE), tl_log_likelihoods(cases, FALSE),
                   reference = "independent: likelihood from the model's definition, dense normal density",
                   covers = tl_covers, tolerance = 1e-10, measure = "relative", key = "case",
                   quantity = "log likelihood at coef(), two-level factor mixture with classes of clusters")
})

test_that("the log likelihood is the Gauss-Hermite integral over the person's factor at coef(): binary indicators", {
  cases <- names(tl_cases)[tl_kind == "binary"]
  expect_identical(length(cases), 4L)
  # 1e-8 relative: the package stops doubling its nodes at 1e-5.
  expect_reference(tl_log_likelihoods(cases, TRUE), tl_log_likelihoods(cases, FALSE),
                   reference = "independent: likelihood from the model's definition, Gauss-Hermite 121",
                   covers = tl_covers, tolerance = 1e-8, measure = "relative", key = "case",
                   quantity = "log likelihood at coef(), two-level factor mixture of binary indicators")
})

test_that("the posterior probabilities are Bayes' rule on the independent likelihood terms", {
  cases <- names(tl_cases)[tl_kind != "factor"]
  tables <- c("get_results.latents_fmm_two_level()", "as.data.frame.latents_fmm_two_level()")
  invisible(lapply(cases, function(case) {
    fit <- tl_cases[[case]]$fit
    reference <- tl_references[[case]]
    clusters <- as.data.frame(fit, what = "clusters")
    persons <- as.data.frame(fit, what = "assignments")
    ours <- function(table, prefix) unname(as.matrix(table[startsWith(names(table), prefix)]))
    # The first 25 clusters and persons: every one is computed the same way.
    first <- seq_len(25L)
    # 1e-8: the terms are the likelihood's, which agrees to 1e-8 relative.
    expect_reference(ours(clusters, "posterior_group_class_")[first, ],
                     reference$group_posteriors[first, ],
                     reference = "independent: Bayes' rule on the likelihood from the model's definition",
                     covers = c("fmm()", tables), tolerance = 1e-8,
                     quantity = sprintf("posterior probabilities of the classes of clusters, first 25 clusters, %s", case))
    expect_reference(ours(persons, "posterior_profile_")[first, ],
                     reference$profile_posteriors[first, ],
                     reference = "independent: Bayes' rule on the likelihood from the model's definition",
                     covers = c("fmm()", tables), tolerance = 1e-8,
                     quantity = sprintf("posterior probabilities of the profiles, first 25 persons, %s", case))
  }))
})

test_that("fmm(cluster = ) recovers the parameters that generated the data", {
  orders <- function(design) {
    groups <- if (design$model$cluster_factor) list(1L) else fmr_orders(2L)
    do.call(c, lapply(fmr_orders(2L), function(profiles) {
      lapply(groups, function(group) list(profiles = profiles, groups = group))
    }))
  }
  invisible(lapply(names(tl_designs), function(name) {
    design <- tl_designs[[name]]
    invisible(lapply(tl_seeds, function(seed) {
      fit <- tl_simulated[[name]][[as.character(seed)]]$fit
      estimates <- coef(fit)
      errors <- sqrt(diag(vcov(fit)))
      truth <- fmr_best_truth(estimates, function(order) {
        fmr_two_level_truth(design$parameters, tl_vars(design), design$model, order$profiles,
                            order$groups)
      }, orders(design), errors)
      expect_setequal(names(truth), names(estimates))
      fmr_expect_recovered(estimates, errors, truth,
                           c("fmm()", "coef.latents_fmm_two_level()"),
                           "a two-level factor mixture drawn in base R from its definition",
                           design$label, seed)
    }))
  }))
})
