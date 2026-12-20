# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Complex-survey estimation beyond the profile model (EST-04) against Mplus
# 9.1.1: mixture_regression(), lta() and fmm() with strata =, fpc = and
# subpopulation =, and the subpopulation of multilpa().
# TYPE = COMPLEX MIXTURE, ESTIMATOR = MLR, with STRATIFICATION, CLUSTER,
# WEIGHT, FINITE and SUBPOPULATION (equivalence/mplus-complex-verbs,
# v01-v06); values from SAVEDATA RESULTS, stored in
# fixtures/survey-design-verbs-mplus.json by
# fixtures/make-survey-design-verbs-mplus.R. The comparisons with the survey
# package are in test-survey-design-verbs.R. Replicate weights have no Mplus
# reference: Mplus 9.1.1 refuses REPWEIGHTS with TYPE = MIXTURE ("Analysis
# with replicate weights is not allowed with TYPE=MIXTURE").
# Tolerances are those of test-survey-design.R: Mplus writes 8 significant
# digits, so a log likelihood near -2000 carries 5e-5 of rounding, and both
# programs stop EM on the likelihood, which leaves the estimates up to 3e-6
# apart along flat directions; estimates are compared at 5e-5 of their
# pairing rule, standard errors at 5e-6.

# Mplus writes its estimates and standard errors in its own parameter order
# and parametrization (TECH1). latents' estimation-scale coordinates are set
# beside them by value: every coordinate is offered as itself, negated (a
# logit against the other class), exponentiated and squared-exponentiated (a
# log standard deviation or log variance as a variance) and, for a transition
# model's centred means, shifted by an indicator's centre, each with its
# delta-method standard error. A Mplus parameter is paired with the one
# offer whose value it has (within 5e-5 of its scale); a parameter two
# different offers could be is left out, and the number paired is pinned per
# case, so the comparison cannot shrink unnoticed. The paired standard
# errors are then the comparison.

mplus_verbs <- reference_fixture("fixtures/survey-design-verbs-mplus.json")

offers <- function(theta, covariance, shifts = numeric()) {
  error <- sqrt(diag(covariance))
  kept <- is.finite(theta) & is.finite(error)
  theta <- theta[kept]
  error <- error[kept]
  label <- names(theta)
  base <- rbind(
    data.frame(label = label, transform = "identity", estimate = theta, standard_error = error),
    data.frame(label = label, transform = "negated", estimate = -theta, standard_error = error),
    data.frame(label = label, transform = "exp", estimate = exp(theta),
               standard_error = exp(theta) * error),
    data.frame(label = label, transform = "exp2", estimate = exp(2 * theta),
               standard_error = 2 * exp(2 * theta) * error))
  shifted <- do.call(rbind, lapply(seq_along(shifts), \(i) data.frame(
    label = label, transform = paste0("shift_", i),
    estimate = theta + shifts[[i]], standard_error = error)))
  rbind(base, shifted, make.row.names = FALSE)
}

pair_with_mplus <- function(case_name, offered) {
  mplus <- subset(mplus_verbs$values, case == case_name)
  near <- lapply(mplus$estimate, \(value) {
    which(abs(offered$estimate - value) <= 5e-5 * max(1, abs(value)))
  })
  # One coordinate under one transformation, or the same number offered
  # twice by the same coordinate.
  single <- vapply(near, \(index) length(unique(offered$label[index])) == 1L &&
                     length(unique(round(offered$standard_error[index], 12))) == 1L,
                   logical(1))
  chosen <- vapply(near[single], `[[`, integer(1), 1L)
  list(mplus = mplus[single, ], ours = offered[chosen, ])
}

expect_mplus_pairs <- function(case_name, offered, n_paired, covers, what) {
  paired <- pair_with_mplus(case_name, offered)
  expect_identical(nrow(paired$ours), as.integer(n_paired))
  key <- paste(case_name, paired$ours$label, paired$ours$transform)
  expect_reference(paired$ours$estimate, paired$mplus$estimate, reference = "Mplus",
                   covers = covers, quantity = paste("estimates,", what), tolerance = 5e-5,
                   key = key)
  expect_reference(paired$ours$standard_error, paired$mplus$standard_error,
                   reference = "Mplus", covers = covers, tolerance = 5e-6, key = key,
                   quantity = paste("design-based standard errors,", what))
}

expect_mplus_likelihood <- function(case_name, log_likelihood, covers) {
  statistics <- subset(mplus_verbs$fit, case == case_name)
  expect_reference(log_likelihood, statistics$log_likelihood, reference = "Mplus",
                   covers = covers, quantity = "pseudo log likelihood", tolerance = 5e-5,
                   key = case_name)
}

profile_offers <- function(fit) {
  table <- as.data.frame(parameter_inference(fit))
  moments <- subset(table, parameter %in% c("mean", "variance"))
  shares <- subset(table, parameter == "probability" & level == "profile")
  rbind(data.frame(label = paste(moments$parameter, moments$outcome, moments$term),
                   transform = "identity", estimate = moments$estimate,
                   standard_error = moments$standard_error),
        data.frame(label = paste("logit", shares$outcome), transform = "logit",
                   estimate = stats::qlogis(shares$estimate),
                   standard_error = shares$standard_error /
                     (shares$estimate * (1 - shares$estimate))))
}

test_that("a regression mixture under a design, and its subpopulation, reproduce Mplus", {
  regression <- utils::read.csv(reference_data("data/complex-regression.csv"))
  regression$inside <- regression$dom == 1
  fit_regression <- function(...) {
    mixture_regression(yr ~ x, regression, n_classes = 2, id = "cluster", strata = "stratum",
                       fpc = "sf", weights = "w", n_starts = 20, seed = 1, tol = 1e-12,
                       max_iter = 5000, ...)
  }
  covers <- "mixture_regression()"
  # The weights are those of the clusters. latents scales them to a mean of
  # one over the clusters, Mplus to a mean of one over the rows; with clusters
  # of unequal size the two pseudo log likelihoods differ by that constant
  # factor, at the same estimates. The comparison is on Mplus's scale.
  on_row_scale <- function(fit, rows) {
    of_cluster <- tapply(rows$w, rows$cluster, \(weight) weight[[1L]])
    as.data.frame(get_results(fit, "fit"))$log_likelihood * mean(of_cluster) / mean(rows$w)
  }
  whole <- fit_regression()
  expect_mplus_likelihood("v01", on_row_scale(whole, regression), covers)
  # Two intercepts, two slopes, two residual variances and the class logit.
  expect_mplus_pairs("v01", offers(stats::coef(whole), stats::vcov(whole)), 7L, covers,
                     "regression mixture: strata, clusters, weights, fpc")
  domain <- fit_regression(subpopulation = "inside")
  expect_mplus_likelihood("v02", on_row_scale(domain, subset(regression, inside)), covers)
  expect_mplus_pairs("v02", offers(stats::coef(domain), stats::vcov(domain)), 7L, covers,
                     "regression mixture of a subpopulation (SUBPOPULATION)")
})

test_that("a profile model of a subpopulation reproduces Mplus SUBPOPULATION", {
  regression <- utils::read.csv(reference_data("data/complex-regression.csv"))
  regression$inside <- regression$dom == 1
  fit <- multilpa(regression, c("y1", "y2"), id = "cluster", n_profiles = 2,
                  n_group_classes = 1, model = "VVI", strata = "stratum", fpc = "sf",
                  weights = "w", subpopulation = "inside", n_starts = 20, seed = 1,
                  tol = 1e-12, max_iter = 5000)
  covers <- c("multilpa()", "parameter_inference()")
  expect_mplus_likelihood("v03", fit$log_likelihood, covers)
  # Four means, four variances and the class logit.
  expect_mplus_pairs("v03", profile_offers(fit), 9L, covers,
                     "profile model of a subpopulation (SUBPOPULATION)")
  expect_reference(attr(parameter_inference(fit), "scaling_correction"),
                   subset(mplus_verbs$fit, case == "v03")$scaling_correction,
                   reference = "Mplus", covers = covers, tolerance = 5e-6, key = "v03",
                   quantity = "MLR scaling correction of a subpopulation")
})

test_that("a transition model under a design reproduces Mplus TYPE = COMPLEX", {
  transition <- utils::read.csv(reference_data("data/complex-transition.csv"))
  fit_transition <- function(...) {
    lta(transition, c("u1", "u2"), id = "id", n_profiles = 2, time = "time",
        strata = "stratum", n_starts = 20, seed = 1, tol = 1e-12, ...)
  }
  covers <- c("lta()", "parameter_inference()")
  transition_offers <- function(fit) {
    covariance <- stats::vcov(fit)
    offers(stats::setNames(latents:::.lta_theta(fit), rownames(covariance)), covariance,
           shifts = unname(fit$centers))
  }
  # Persons in schools: strata, clusters and sampling fractions. Four means,
  # four variances, the initial logit and the logit of the transition out of
  # Mplus's reference class; its `c2#1 ON c1#1` combines two of latents'
  # logits and is not paired.
  schools <- fit_transition(cluster = "school", fpc = "sf")
  expect_mplus_likelihood("v04", schools$log_likelihood, covers)
  expect_mplus_pairs("v04", transition_offers(schools), 10L, covers,
                     "transition model: strata, clusters, fpc")
  # Sampled persons with weights.
  weighted <- fit_transition(weights = "w")
  expect_mplus_likelihood("v05", weighted$log_likelihood, covers)
  expect_mplus_pairs("v05", transition_offers(weighted), 10L, covers,
                     "transition model: strata and weights")
})

test_that("a factor mixture under a design reproduces Mplus TYPE = COMPLEX", {
  factor_data <- utils::read.csv(reference_data("data/complex-factor.csv"))
  fit <- fmm(factor_data, paste0("v", 1:5), 2, strata = "stratum", fpc = "npop",
             weights = "w", n_starts = 30, seed = 1, tol = 1e-12, max_iter = 5000)
  covers <- c("fmm()", "parameter_inference()")
  expect_mplus_likelihood("v06", fit$log_likelihood, covers)
  table <- as.data.frame(parameter_inference(fit))
  intercepts <- subset(table, parameter == "mean")
  shares <- subset(table, parameter == "probability" & level == "profile")
  offered <- rbind(
    data.frame(label = paste("intercept", intercepts$outcome, intercepts$term),
               transform = "identity", estimate = intercepts$estimate,
               standard_error = intercepts$standard_error),
    data.frame(label = paste("logit", shares$outcome), transform = "logit",
               estimate = stats::qlogis(shares$estimate),
               standard_error = shares$standard_error / (shares$estimate * (1 - shares$estimate))))
  # Ten intercepts and the class logit; the loadings and variances are
  # scaled differently by the two programs and are not paired.
  expect_mplus_pairs("v06", offered, 11L, covers,
                     "factor mixture: strata of rows, weights, population sizes")
  expect_reference(attr(parameter_inference(fit), "scaling_correction"),
                   subset(mplus_verbs$fit, case == "v06")$scaling_correction,
                   reference = "Mplus", covers = covers, tolerance = 5e-6, key = "v06",
                   quantity = "MLR scaling correction of a factor mixture under a design")
})
