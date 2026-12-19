# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm() with categorical, ordinal and count indicators: the marginal
# likelihood written from the model's definition, and the recovery of known
# parameters, Latent GOLD on simulated datasets and mirt on the User's Guide
# data. (test-fmm-categorical.R compares the models with Mplus, Latent GOLD
# and randomLCA on its data.)
#
# Independent code (helper-factor-mixture-reference.R). The parameters are
# read from coef() by name. The likelihood of a row is
#   sum_k pi_k int N(f; alpha_k, psi_k) prod_j p(u_j | f, k) df,
# the response probabilities by direct arithmetic (a cumulative-logit
# category as the difference of two logistic probabilities, an
# adjacent-category one as a normalized exponential, a count as dpois()), the
# integral a fixed Gauss-Hermite sum of 241 nodes at alpha_k + sqrt(psi_k) x
# node (481 for dentistry, whose loading of 3.6 makes a response curve
# steep: there 121 nodes give -7408.644118118 and 481, 1921 and 3841 nodes
# -7408.644117973; for the other data 121 nodes already give the 3841-node
# value to twelve digits). The package integrates each response pattern
# with equally spaced nodes placed at that pattern's posterior mode and
# reports the error of its integral (quadrature_error, at most 2.1e-5 in
# these fits). Measured before the tolerance was set, one seed: the two
# differ by at most 6.2e-6 in the log likelihood, 5.0e-10 of it, and by
# less than the reported quadrature error in every case. Tolerance 1e-8
# relative.
# Posterior probabilities of the profiles by Bayes' rule on the same terms:
# 1e-7 (the first 25 rows of each fit).
#
# Recovery. Data drawn in base R from the definition
# (fmr_simulate_categorical()), three seeds per design, n = 3000. Each
# estimate must lie within four of its standard errors (observed
# information, vcov()) of the value that generated the data: a two-sided test
# at about 6e-5 per parameter, fixed before the first run. The fitted
# profiles are matched to the generating ones by the labelling nearest the
# truth in standard errors. The designs are those of the kit
# equivalence/fmm-categorical/recovery.R (mixture IRT, the mixed Rasch model,
# mixed families with adjacent-category ordinal indicators) and a
# cumulative-logit variant of the last. The kit's random-effect latent class
# design is left out, as its README records: its maximum is on a boundary in
# 14 of 49 replicates at n = 1000.

fc_data <- list(
  ex727 = utils::read.table(reference_data("data/fmm-categorical-ex727.dat"), header = TRUE),
  dentistry = utils::read.table(reference_data("data/fmm-categorical-dentistry.dat"),
                                header = TRUE),
  mixed = utils::read.table(reference_data("data/fmm-categorical-mixed.dat"), header = TRUE))
fc_items <- paste0("u", 1:8)
fc_teeth <- paste0("V", 1:5)
fc_mixed <- c("o1", "o2", "o3", "b1", "b2", "c1")
fc_search <- list(n_starts = 4, n_screen = 20, seed = 1)
fc_fit <- function(data, vars, ...) {
  quietly(do.call(fmm, c(list(data = data, vars = vars, n_profiles = 2), list(...), fc_search)))
}

# ---- the recovery designs ---------------------------------------------------

fc_designs <- fmr_categorical_designs()
fc_seeds <- c(101L, 102L, 103L)
fc_simulated <- lapply(fc_designs, function(design) {
  lapply(stats::setNames(fc_seeds, fc_seeds), function(seed) {
    data <- fmr_simulate_categorical(3000L, design$parameters, design$vars, design$family,
                                     design$ordinal_model, seed = seed)
    list(data = data, fit = do.call(fc_fit, c(list(data, design$vars), design$arguments)),
         family = design$family, ordinal_model = design$ordinal_model)
  })
})

# ---- the fits of test-fmm-categorical.R -------------------------------------

fc_binary <- function(n) rep("binary", n)
fc_mixed_family <- c("ordinal", "ordinal", "ordinal", "binary", "binary", "count")
fc_cases <- c(
  list(
    ex727_irt = list(data = fc_data$ex727, family = fc_binary(8L), ordinal_model = "adjacent",
                     fit = fc_fit(fc_data$ex727, fc_items, loadings = "varying",
                                  factor_variances = "varying", categorical = fc_items)),
    ex727_rasch = list(data = fc_data$ex727, family = fc_binary(8L), ordinal_model = "adjacent",
                       fit = fc_fit(fc_data$ex727, fc_items, loadings = "rasch",
                                    factor_variances = "varying", categorical = fc_items)),
    ex727_equal = list(data = fc_data$ex727, family = fc_binary(8L), ordinal_model = "adjacent",
                       fit = fc_fit(fc_data$ex727, fc_items, intercepts = "equal",
                                    factor_variances = "varying", categorical = fc_items)),
    dentistry = list(data = fc_data$dentistry, family = fc_binary(5L),
                     ordinal_model = "adjacent", n_nodes = 481L,
                     fit = fc_fit(fc_data$dentistry, fc_teeth, categorical = fc_teeth)),
    mixed = list(data = fc_data$mixed, family = fc_mixed_family, ordinal_model = "cumulative",
                 fit = fc_fit(fc_data$mixed, fc_mixed, categorical = c("b1", "b2"),
                              ordinal = c("o1", "o2", "o3"), count = "c1",
                              ordinal_model = "cumulative")),
    mixed_adjacent = list(data = fc_data$mixed, family = fc_mixed_family,
                          ordinal_model = "adjacent",
                          fit = fc_fit(fc_data$mixed, fc_mixed, categorical = c("b1", "b2"),
                                       ordinal = c("o1", "o2", "o3"), count = "c1"))),
  unlist(lapply(names(fc_designs), function(design) {
    stats::setNames(fc_simulated[[design]], sprintf("%s, seed %d", design, fc_seeds))
  }), recursive = FALSE))

# The independent likelihood and posteriors of one case at its estimates. The
# categories are coded from 1 in the order of their sorted values; a count
# is itself.
fc_reference <- function(case) {
  vars <- case$fit$vars
  codes <- vapply(seq_along(vars), function(item) {
    column <- case$data[[vars[[item]]]]
    as.numeric(if (identical(case$family[[item]], "count")) column else
      match(column, sort(unique(column))))
  }, numeric(nrow(case$data)))
  n_cuts <- vapply(seq_along(vars), function(item) {
    if (identical(case$family[[item]], "count")) 1 else
      length(unique(stats::na.omit(codes[, item]))) - 1
  }, numeric(1))
  parameters <- fmr_categorical_parameters(coef(case$fit), vars, case$family, n_cuts, 2L)
  fmr_categorical_likelihood(codes, parameters, case$family, case$ordinal_model,
                             n_nodes = if (is.null(case$n_nodes)) 241L else case$n_nodes)
}
fc_references <- lapply(fc_cases, fc_reference)
fc_covers <- c("fmm()", "logLik.latents_fmm_categorical()", "coef.latents_fmm_categorical()")

test_that("the log likelihood is the Gauss-Hermite marginal likelihood at coef()", {
  cases <- names(fc_cases)
  expect_identical(length(cases), 18L)
  # 1e-8 relative: the error of the package's integral (see the header).
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      as.numeric(logLik(fc_cases[[case]]$fit))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      fc_references[[case]]$log_likelihood
    }, numeric(1))),
    reference = "independent: marginal likelihood from the model's definition, Gauss-Hermite quadrature in base R",
    covers = fc_covers, tolerance = 1e-8, measure = "relative", key = "case",
    quantity = "log likelihood at coef(), categorical factor mixture")
})

test_that("the posterior probabilities are Bayes' rule on the independent likelihood terms", {
  invisible(lapply(names(fc_cases), function(case) {
    table <- as.data.frame(fc_cases[[case]]$fit, what = "posteriors")
    first <- seq_len(25L)
    ours <- vapply(1:2, function(profile) {
      table$posterior[table$profile == profile & table$row %in% first]
    }, numeric(length(first)))
    # 1e-7: a posterior moves with the integral (largest difference measured 3e-10).
    expect_reference(ours, fc_references[[case]]$posteriors[first, ],
                     reference = "independent: Bayes' rule on the marginal likelihood from the model's definition",
                     covers = c("fmm()", "get_results.latents_fmm_categorical()",
                                "as.data.frame.latents_fmm_categorical()"),
                     tolerance = 1e-7,
                     quantity = sprintf("posterior probabilities of the profiles, first 25 rows, %s", case))
  }))
})

test_that("fmm() recovers the parameters that generated categorical factor mixtures", {
  invisible(lapply(names(fc_designs), function(name) {
    design <- fc_designs[[name]]
    invisible(lapply(fc_seeds, function(seed) {
      fit <- fc_simulated[[name]][[as.character(seed)]]$fit
      estimates <- coef(fit)
      errors <- sqrt(diag(vcov(fit)))
      truth <- fmr_best_truth(estimates, function(order) {
        fmr_categorical_truth(design$parameters, design$vars, design$family, names(estimates),
                              order)
      }, fmr_orders(2L), errors)
      fmr_expect_recovered(estimates, errors, truth,
                           c("fmm()", "coef.latents_fmm_categorical()"),
                           "a categorical factor mixture drawn in base R from its definition",
                           design$label, seed)
    }))
  }))
})

# ---- Latent GOLD on the simulated datasets -----------------------------------
#
# The seed-101 dataset of each design Latent GOLD fits (its ordinal model is
# the adjacent-category one, so not the cumulative design), stored in
# data/fmm-categorical-simulated-<design>.dat and fitted by
# fixtures/make-fmm-categorical-simulated.R with 100 nodes and the syntax of
# the kit. Tolerance as in test-fmm-categorical.R: Latent GOLD integrates
# with 100 nodes and stops at 1e-12, log likelihood 1e-4; parameter count
# equal.

test_that("fmm() reaches Latent GOLD's maximum on the simulated datasets", {
  latentgold <- reference_fixture("fixtures/fmm-categorical-simulated-latentgold.json")
  cases <- names(latentgold$cases)
  expect_identical(length(cases), 3L)
  fits <- lapply(stats::setNames(nm = cases), function(name) {
    stored <- utils::read.table(reference_data(
      sprintf("data/fmm-categorical-simulated-%s.dat", name)), header = TRUE)
    simulated <- fc_simulated[[name]][["101"]]
    stopifnot("the stored dataset is the seed-101 draw" =
                isTRUE(all.equal(unname(as.matrix(stored)), unname(as.matrix(simulated$data)))))
    simulated$fit
  })
  from_fixture <- function(field) {
    vapply(cases, function(case) as.numeric(latentgold$cases[[case]][[field]]), numeric(1))
  }
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(fits, function(fit) {
      as.numeric(logLik(fit))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = from_fixture("log_likelihood")),
    reference = latentgold, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    tolerance = 1e-4, key = "case",
    quantity = "log likelihood, simulated categorical factor mixtures")
  expect_reference(
    data.frame(case = cases, n_parameters = vapply(fits, function(fit) {
      as.numeric(attr(logLik(fit), "df"))
    }, numeric(1))),
    data.frame(case = cases, n_parameters = from_fixture("n_parameters")),
    reference = latentgold, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    tolerance = 0, key = "case",
    quantity = "number of free parameters, simulated categorical factor mixtures")
})

# ---- mirt: the mixture IRT model of the User's Guide ex7.27 data ------------
#
# mirt::multipleGroup(itemtype = "2PL", dentype = "mixture-2") is the model
# of ex727_irt in another parameterization: a standard normal trait in each
# class, slope a1 = lambda sqrt(psi) and intercept d = lambda alpha - tau
# (alpha is zero in this model). The stored fit
# (fixtures/make-fmm-categorical-mirt.R) integrates over 241 fixed points on
# [-8, 8] and is the best of six random starts, all six at the same value.
# Its log likelihood is the Gauss-Hermite value of the independent code
# above to twelve digits, so the tolerance is that of the independent
# comparison, 1e-8 relative (the error of latents' integral). Estimates
# 1e-3: each program stops at its own criterion and maximizes its own
# integral; 1e-3 is a hundredth of the smallest standard error of these
# parameters (0.1). The classes are matched by the nearer labelling.

test_that("the mixture IRT model reaches mirt's maximum and estimates", {
  mirt <- reference_fixture("fixtures/fmm-categorical-mirt.json")
  fit <- fc_cases$ex727_irt$fit
  expect_reference(as.numeric(logLik(fit)), mirt$log_likelihood, reference = mirt,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   tolerance = 1e-8, measure = "relative",
                   quantity = "log likelihood, mixture IRT model of ex7.27")
  expect_reference(as.numeric(attr(logLik(fit), "df")), mirt$n_parameters, reference = mirt,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"), tolerance = 0,
                   quantity = "number of free parameters, mixture IRT model of ex7.27")
  parameters <- fmr_categorical_parameters(coef(fit), fc_items, fc_binary(8L), rep(1, 8L), 2L)
  prior <- exp(parameters$logit) / sum(exp(parameters$logit))
  ours <- function(order) {
    c(prior[order],
      as.vector(t(parameters$loadings[order, ] * sqrt(parameters$variances[order]))),
      as.vector(vapply(seq_along(fc_items), function(item) {
        (parameters$loadings[, item] * parameters$means - parameters$thresholds[[item]][, 1L])[order]
      }, numeric(2))))
  }
  # mirt's rows are class 1's items, then class 2's.
  theirs <- c(mirt$class_proportions, mirt$items$a1,
              as.vector(matrix(mirt$items$d, 2L, 8L, byrow = TRUE)))
  orders <- list(1:2, 2:1)
  distance <- vapply(orders, function(order) max(abs(ours(order) - theirs)), numeric(1))
  key <- c(paste("proportion, class", 1:2), paste("a1", mirt$items$class, mirt$items$item),
           paste("d", rep(1:2, times = 8L), rep(fc_items, each = 2L)))
  expect_reference(ours(orders[[which.min(distance)]]), theirs, reference = mirt,
                   covers = c("fmm()", "coef.latents_fmm_categorical()"), tolerance = 1e-3,
                   key = key,
                   quantity = "class proportions, slopes and intercepts in mirt's parameterization, ex7.27")
})
