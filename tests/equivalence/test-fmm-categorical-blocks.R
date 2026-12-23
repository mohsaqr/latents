# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm(vars = <list of blocks>, categorical =), the random-effect latent class model with a
# second level (a block factor for each block of repeated binary items),
# against randomLCA 1.1.5's randomLCA(random = TRUE, level2 = TRUE) (Beath,
# 2017), stored by fixtures/make-fmm-categorical-blocks.R from the kit
# equivalence/lca-level2/ (2026-12-13; the simulated fits run again and the
# data set with missing blocks added 2026-12-21). Nothing here runs randomLCA.
#
# Cases: randomLCA's own two-level example, the symptoms data (4 six-month
# periods of 4 symptoms, missing periods), fitted as on its help page
# (constload = FALSE, penalty = 0.1) with its 21 quadrature points and with
# 41; and two data sets simulated by the kit (n = 1000): 3 blocks of 3 items
# fitted with loadings per position (constload = FALSE), and 4 blocks of 2
# items fitted with one loading (constload = TRUE, fmm()'s loadings =
# "rasch"), with penalty = 0, so that both programs maximize the likelihood
# itself.
#
# What is compared where:
# * The integral (every case): latents' log likelihood and marginal
#   response probabilities at randomLCA's estimates against randomLCA's
#   (its log likelihood is the unpenalized one also when it maximizes a
#   penalized one). randomLCA's integral of the symptoms data is off by more
#   than the tolerance at the help page's 21 points (its Itchyrash loading
#   is 6.7 and its thresholds near 10: the integrand is nearly a step in the
#   factor) and less so at 41; latents' is settled at its 121 nodes (the
#   kit's latents/settled-symptoms.csv: within 3e-8 at 241). Both
#   symptoms cases are recorded as known differences.
# * The maximum (the simulated cases): log likelihood, estimates, standard
#   errors, class and marginal response probabilities of latents' own fit.
#   On design B randomLCA stops at a lower point from its own starts (one
#   item's outcome logits near +-9.2); its fitting routine started at
#   latents' maximum stays there (the simulated_constant case, made by the
#   kit's randomlca/run-from-latents.R). The lower point is kept for the
#   integral and recorded as a known difference for the maximum.
#   On the third simulated data set (simulated-c: design C, n = 1000, whole
#   blocks missing) randomLCA's own starts stop at -4855.307, a point with
#   an outcome logit near -15.6, 1.657 below the maximum Mplus 9.1.1 and
#   Latent GOLD 6.1 report (below); its fitting routine started at that
#   maximum does not move from it (the simulated_missing case: what
#   randomLCA gives there is its integral, its stopping rule and the
#   standard errors of its Hessian; the estimates are the start's). The
#   lower point is kept for the integral and recorded as a known difference
#   for the maximum.
#   The symptoms data are left out of this part: without a penalty their
#   likelihood rises as the Itchyrash loading grows without bound (latents'
#   fit, equivalence/lca-level2/latents/fit-symptoms.log: loading 11, no
#   settled maximum), so randomLCA's example is penalized and fmm() has no
#   penalty.
#
# Tolerances, fixed from the precision of each side before the comparison:
# * randomLCA integrates with 21 adaptive Gauss-Hermite points for each
#   random effect and stops its quasi-Newton runs (nlm) on its own criteria;
#   latents settles its integral to 1e-9 per observed value. Log
#   likelihoods are compared at 1e-3, as the one-level model's is with
#   randomLCA in test-fmm-categorical.R.
# * Estimates on fmm()'s scale (logits, thresholds, loadings, log variances):
#   0.01 absolute; class and response probabilities 1e-3.
# * Standard errors: randomLCA's come from nlm's finite-difference Hessian
#   of its quadrature sum, latents' from central differences of its
#   analytic score; 2% relative.

randomlca <- reference_fixture("fixtures/fmm-categorical-blocks-randomlca.json")
cases <- randomlca$cases
maxima <- c("simulated_free", "simulated_constant", "simulated_missing")
integrals <- c("simulated_free", "simulated_constant", "simulated_constant_own_starts",
               "simulated_missing", "simulated_missing_own_starts")

symptoms <- utils::read.table(reference_data("data/fmm-categorical-blocks-symptoms.dat"),
                              header = TRUE)
simulated_a <- utils::read.table(reference_data("data/fmm-categorical-blocks-simulated-a.dat"),
                                 header = TRUE)
simulated_b <- utils::read.table(reference_data("data/fmm-categorical-blocks-simulated-b.dat"),
                                 header = TRUE)
simulated_c <- utils::read.table(reference_data("data/fmm-categorical-blocks-simulated-c.dat"),
                                 header = TRUE)
blocks_of <- function(items, size) unname(split(items, rep(seq_len(length(items) / size), each = size)))

fit_blocks <- function(data, size, ...) {
  items <- names(data)
  quietly(fmm(data, blocks_of(items, size), n_profiles = 2, categorical = items, seed = 1, ...))
}
# Of the symptoms data only the model and the data are needed: the start,
# not moved (max_iter = 0).
symptoms_model <- fit_blocks(symptoms, 4L, missing = "fiml", max_iter = 0, n_starts = 1,
                             n_screen = 1)
rasch_fit <- fit_blocks(simulated_b, 2L, n_starts = 4, loadings = "rasch")
# Every fit with the same search, fmm()'s default (n_starts = 4, 20
# screened), simulated-c included: before the starts of a model with blocks
# were taken from the latent class model (2026-12-21) that search stopped at
# -4857.384 on simulated-c (mini-ci run 20261220-225115), where the two
# profiles coincide.
missing_fit <- fit_blocks(simulated_c, 3L, n_starts = 4, missing = "fiml")
fits <- list(
  symptoms_q21 = symptoms_model, symptoms_q41 = symptoms_model,
  simulated_free = fit_blocks(simulated_a, 3L, n_starts = 4),
  simulated_constant = rasch_fit, simulated_constant_own_starts = rasch_fit,
  simulated_missing = missing_fit, simulated_missing_own_starts = missing_fit)

# latents' log likelihood (121 nodes a side) and marginal response
# probabilities at randomLCA's estimates.
at_reference <- function(case) {
  fit <- fits[[case]]
  point <- unlist(cases[[case]]$estimates)[names(coef(fit))]
  derived <- latents:::.fmc_derived(fit)
  layout <- derived$layout
  response <- layout$kind == "response" & layout$category == 2L
  list(log_likelihood = latents:::.fmc_at(point, fit$spec, fit$design,
                                          latents:::.quadrature_rule(121L),
                                          scores = FALSE)$log_likelihood,
       responses = stats::setNames(derived$transform(point)[response],
                                   sprintf("profile_%d.%s", layout$profile[response],
                                           fit$vars[layout$item[response]])))
}
references <- lapply(stats::setNames(names(cases), names(cases)), at_reference)

# A fit's estimates and standard errors in the reference's profile order: the
# order nearer the reference (the profiles change places, the logit its
# sign; with thresholds in every profile and a shared loading and
# variances, the swap is a permutation, the errors with it).
aligned <- function(fit, reference) {
  theta <- coef(fit)
  table <- get_results(fit, "coefficients")
  errors <- stats::setNames(table$standard_error, table$parameter)
  swap <- names(theta)
  thresholds <- grepl("^threshold", swap)
  swap[thresholds] <- ifelse(grepl("profile_1", swap[thresholds]),
                             sub("profile_1", "profile_2", swap[thresholds]),
                             sub("profile_2", "profile_1", swap[thresholds]))
  swapped <- stats::setNames(theta[swap], names(theta))
  swapped[["logit.profile_2"]] <- -theta[["logit.profile_2"]]
  target <- unlist(reference$estimates)[names(theta)]
  turned <- sum((swapped - target)^2) < sum((theta - target)^2)
  list(estimates = if (turned) swapped else theta,
       standard_errors = stats::setNames(errors[if (turned) swap else names(theta)], names(theta)),
       turned = turned)
}
keyed <- function(case, values, name) {
  data.frame(key = paste(case, names(values)), stats::setNames(list(unname(values)), name))
}
bind <- function(pieces) do.call(rbind, pieces)

test_that("fmm(blocks =)'s integral at randomLCA's estimates is randomLCA's", {
  log_likelihoods <- function(chosen, side) {
    bind(lapply(chosen, function(case) {
      data.frame(case = case, log_likelihood = if (side == "ours") references[[case]]$log_likelihood else
        cases[[case]]$log_likelihood)
    }))
  }
  expect_reference(
    log_likelihoods(integrals, "ours"), log_likelihoods(integrals, "reference"),
    reference = randomlca, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood at randomLCA's estimates (randomLCA's unpenalized log likelihood)",
    tolerance = 1e-3, key = "case")
  symptoms <- c("symptoms_q21", "symptoms_q41")
  expect_known_difference(
    log_likelihoods(symptoms, "ours"), log_likelihoods(symptoms, "reference"),
    reference = randomlca, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood of the symptoms data at randomLCA's estimates, 21 and 41 quadrature points",
    tolerance = 1e-3, key = "case",
    reason = paste("randomLCA's adaptive Gauss-Hermite rule does not settle the integral at an",
                   "Itchyrash loading near 7: its log likelihood moves from 0.124 below latents'",
                   "(21 points) to 0.0068 below (41 points), toward latents' value, which is",
                   "settled at 121 nodes."),
    agrees_with = "randomLCA(quadpoints) increased")
  responses <- function(chosen, side) {
    bind(lapply(chosen, function(case) {
      ours <- references[[case]]$responses
      if (side == "ours") return(keyed(case, ours, "probability"))
      keyed(case, unlist(cases[[case]]$marginal_probabilities)[names(ours)], "probability")
    }))
  }
  expect_reference(
    # calcMargProb() sums 51 Gauss-Hermite points for each random effect,
    # whatever the fit's quadpoints: every case is compared.
    responses(names(cases), "ours"), responses(names(cases), "reference"),
    reference = randomlca, covers = "get_results.latents_fmm_categorical()",
    quantity = "response probabilities averaged over both random effects at randomLCA's estimates (calcMargProb())",
    tolerance = 1e-3, key = "key")
})

test_that("fmm(blocks =) reaches randomLCA's maximum of the two-level model", {
  expect_reference(
    bind(lapply(maxima, function(case) {
      data.frame(case = case, log_likelihood = as.numeric(logLik(fits[[case]])))
    })),
    bind(lapply(maxima, function(case) {
      data.frame(case = case, log_likelihood = cases[[case]]$log_likelihood)
    })),
    reference = randomlca, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood at the maximum, randomLCA(random = TRUE, level2 = TRUE, penalty = 0)",
    tolerance = 1e-3, key = "case")
  expect_known_difference(
    data.frame(case = "simulated_constant_own_starts",
               log_likelihood = as.numeric(logLik(fits$simulated_constant_own_starts))),
    data.frame(case = "simulated_constant_own_starts",
               log_likelihood = cases$simulated_constant_own_starts$log_likelihood),
    reference = randomlca, covers = "fmm()",
    quantity = "log likelihood at the maximum, randomLCA's own starts (design B, constload = TRUE)",
    tolerance = 1e-3, key = "case",
    reason = paste("From its own starts randomLCA stops at a lower point, one item's outcome",
                   "logits near +-9.2; started at latents' maximum its routine stays there",
                   "(the simulated_constant case)."),
    agrees_with = "randomLCA's fitAdaptRandom2() started at latents' maximum")
  expect_known_difference(
    data.frame(case = "simulated_missing_own_starts",
               log_likelihood = as.numeric(logLik(fits$simulated_missing_own_starts))),
    data.frame(case = "simulated_missing_own_starts",
               log_likelihood = cases$simulated_missing_own_starts$log_likelihood),
    reference = randomlca, covers = "fmm()",
    quantity = "log likelihood at the maximum, randomLCA's own starts (design C with missing blocks, constload = FALSE)",
    tolerance = 1e-3, key = "case",
    reason = paste("From its own starts randomLCA stops at a lower point, an outcome logit near",
                   "-15.6 (Mplus 9.1.1 reaches the same point from one of its four final",
                   "starts); started at the maximum of Mplus and Latent GOLD its routine stays",
                   "there (the simulated_missing case)."),
    agrees_with = "randomLCA's fitAdaptRandom2() started at the maximum of Mplus 9.1.1 and Latent GOLD 6.1")
  expect_reference(
    bind(lapply(names(cases), function(case) {
      data.frame(case = case, n_parameters = fits[[case]]$n_parameters)
    })),
    bind(lapply(names(cases), function(case) {
      data.frame(case = case, n_parameters = cases[[case]]$n_parameters)
    })),
    reference = randomlca, covers = "fmm()", quantity = "number of free parameters",
    tolerance = 0, key = "case")
})

test_that("fmm(blocks =)'s estimates and standard errors agree with randomLCA's", {
  compared <- lapply(maxima, function(case) {
    ours <- aligned(fits[[case]], cases[[case]])
    list(estimates = keyed(case, ours$estimates, "estimate"),
         expected = keyed(case, unlist(cases[[case]]$estimates)[names(ours$estimates)], "estimate"),
         errors = keyed(case, ours$standard_errors, "standard_error"),
         expected_errors = keyed(case, unlist(cases[[case]]$standard_errors)[names(ours$estimates)],
                                 "standard_error"))
  })
  part <- function(name) bind(lapply(compared, `[[`, name))
  expect_reference(part("estimates"), part("expected"), reference = randomlca,
                   covers = c("fmm()", "coef.latents_fmm_categorical()",
                              "get_results.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale (logit, thresholds, loadings, log variances)",
                   tolerance = 0.01, key = "key")
  expect_reference(part("errors"), part("expected_errors"), reference = randomlca,
                   covers = c("get_results.latents_fmm_categorical()",
                              "vcov.latents_fmm_categorical()"),
                   quantity = "standard errors (observed information) on fmm()'s scale",
                   tolerance = 0.02, measure = "relative", key = "key")
})

test_that("the class and marginal response probabilities agree with randomLCA's", {
  probabilities <- lapply(maxima, function(case) {
    fit <- fits[[case]]
    order <- if (aligned(fit, cases[[case]])$turned) 2:1 else 1:2
    classes <- get_results(fit, "profile_probabilities")$probability[order]
    responses <- subset(get_results(fit, "responses"), category == "1")
    responses$profile <- match(responses$profile, order)
    list(classes = keyed(case, stats::setNames(classes, c("class_1", "class_2")), "probability"),
         expected_classes = keyed(case, stats::setNames(unlist(cases[[case]]$class_probabilities),
                                                        c("class_1", "class_2")), "probability"),
         responses = keyed(case, stats::setNames(responses$probability,
                                                 sprintf("profile_%d.%s", responses$profile,
                                                         responses$indicator)), "probability"),
         expected_responses = keyed(case, unlist(cases[[case]]$marginal_probabilities),
                                    "probability"))
  })
  part <- function(name) bind(lapply(probabilities, `[[`, name))
  expect_reference(part("classes"), part("expected_classes"), reference = randomlca,
                   covers = "get_results.latents_fmm_categorical()",
                   quantity = "class probabilities", tolerance = 1e-3, key = "key")
  expect_reference(part("responses"), part("expected_responses"), reference = randomlca,
                   covers = "get_results.latents_fmm_categorical()",
                   quantity = "response probabilities averaged over both random effects (randomLCA's calcMargProb())",
                   tolerance = 1e-3, key = "key")
})

# ---------------------------------------------------------------------------
# An independent sum of the likelihood, written here from the model and not
# from the package's code: for each response pattern and class a trapezoid
# sum over the subject factor (201 points from -10 to 10 standard
# deviations) of the product over blocks of a trapezoid sum over the block
# factor (the same rule), a missing response contributing a factor of one.
# It is given the fit's estimates as the tables report them
# (profile_probabilities, thresholds, loadings, factor_covariances) and
# compared with the fit's log likelihood on the three data sets of the Mplus
# comparison below: simulated_free and simulated_constant (above) and
# simulated_missing, the kit's design C (n = 1000) in which subjects miss
# whole blocks (fmm()'s `missing = "fiml"`).
#
# Tolerance, fixed before the comparison: the trapezoid sum of an analytic
# integrand with Gaussian tails at a spacing of a tenth of a standard
# deviation is exact to rounding, and fmm() settles its integral to 1e-9 per
# observed value: 1e-5 on the log likelihood of about a thousand subjects.
block_data <- list(simulated_free = simulated_a, simulated_constant = simulated_b,
                   simulated_missing = simulated_c)
block_fits <- list(simulated_free = fits$simulated_free, simulated_constant = rasch_fit,
                   simulated_missing = missing_fit)
independent_log_likelihood <- function(fit, data, points = 201L) {
  thresholds <- get_results(fit, "thresholds")
  loadings <- get_results(fit, "loadings")
  variances <- get_results(fit, "factor_covariances")
  shares <- get_results(fit, "profile_probabilities")$probability
  items <- names(data)
  cut <- function(k, item) thresholds$threshold[thresholds$profile == k & thresholds$indicator == item]
  slope <- function(item) loadings$loading[loadings$profile == 1 & loadings$indicator == item]
  psi <- variances$covariance[variances$factor == "factor_1" & variances$profile == 1]
  omega <- variances$covariance[variances$factor == "block" & variances$profile == 1]
  z <- seq(-10, 10, length.out = points)
  weight <- stats::dnorm(z) * (z[2] - z[1])
  total <- outer(sqrt(psi) * z, sqrt(omega) * z, `+`)
  key <- do.call(paste, data)
  patterns <- data[!duplicated(key), , drop = FALSE]
  counts <- as.vector(table(factor(key, levels = unique(key))))
  likelihood <- vapply(seq_len(nrow(patterns)), function(row) {
    u <- unlist(patterns[row, ])
    sum(vapply(seq_along(shares), function(k) {
      per_block <- vapply(fit$blocks, function(block) {
        answered <- block[!is.na(u[block])]
        product <- Reduce(`*`, lapply(answered, function(item) {
          p <- stats::plogis(slope(item) * total - cut(k, item))
          if (u[[item]] == max(data[[item]], na.rm = TRUE)) p else 1 - p
        }), matrix(1, points, points))
        drop(product %*% weight)
      }, numeric(points))
      shares[k] * sum(weight * apply(per_block, 1L, prod))
    }, numeric(1)))
  }, numeric(1))
  sum(counts * log(likelihood))
}

test_that("the log likelihood of fmm() with blocks is an independent nested trapezoid sum's", {
  chosen <- names(block_fits)
  expect_reference(
    data.frame(case = chosen, log_likelihood = vapply(chosen, function(case) {
      as.numeric(logLik(block_fits[[case]]))
    }, numeric(1))),
    data.frame(case = chosen, log_likelihood = vapply(chosen, function(case) {
      independent_log_likelihood(block_fits[[case]], block_data[[case]])
    }, numeric(1))),
    reference = "independent: nested trapezoid sum over the subject and block factors, written in the test from the model",
    covers = c("fmm()", "logLik.latents_fmm_categorical()",
               "get_results.latents_fmm_categorical()"),
    quantity = "log likelihood at the fit's estimates (tables), three data sets, one with missing blocks",
    tolerance = 1e-5, key = "case")
})

# ---------------------------------------------------------------------------
# Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE (fixtures/make-fmm-categorical-blocks-mplus.R,
# kit equivalence/lca-level2/mplus/, 2026-12-20). Nothing here runs Mplus.
#
# The same model on one row per subject and block: the subject is the
# cluster and its class the between-level class variable, the block factor a
# within-level factor and the subject factor a between-level factor with the
# same loadings, an item's thresholds by block through class-specific slopes
# on block dummies (fmm()'s thresholds are NEW parameters of the run, so
# Mplus gives their standard errors). ESTIMATOR = ML (observed information),
# INTEGRATION = GAUSSHERMITE(20), STARTS = 20 4.
#
# Cases: simulated_free and simulated_constant, the data of the randomLCA
# comparison above; simulated_missing, a third data set (the kit's design C,
# n = 1000) in which subjects miss whole blocks, so that Mplus's clusters
# are of unequal size and fmm() integrates the missing blocks out.
#
# Tolerances, fixed before the comparison:
# * The maximum: latents' log likelihood at its own estimates against
#   latents' integral (121 nodes a side) at Mplus's estimates, 1e-3: Mplus's
#   TWOLEVEL runs stop on looser criteria than a single-level run can be
#   given (LEARNINGS, Mplus fixtures), so its point lies a little below.
# * Mplus's printed log likelihood (three decimals, its 20-point adaptive
#   Gauss-Hermite rule for each factor) against latents': 2e-3.
# * Estimates on fmm()'s scale 0.01 absolute; standard errors (both from the
#   observed information) 2% relative; free parameters exactly.
mplus <- reference_fixture("fixtures/fmm-categorical-blocks-mplus.json")
mplus_fits <- block_fits
mplus_cases <- names(mplus$cases)

test_that("fmm() with blocks reaches the maximum of Mplus's TWOLEVEL MIXTURE model", {
  expect_identical(sort(mplus_cases), sort(names(mplus_fits)))
  own <- data.frame(case = mplus_cases, log_likelihood = vapply(mplus_cases, function(case) {
    as.numeric(logLik(mplus_fits[[case]]))
  }, numeric(1)))
  expect_reference(
    own,
    data.frame(case = mplus_cases, log_likelihood = vapply(mplus_cases, function(case) {
      fit <- mplus_fits[[case]]
      point <- unlist(mplus$cases[[case]]$estimates)[names(coef(fit))]
      latents:::.fmc_at(point, fit$spec, fit$design, latents:::.quadrature_rule(121L),
                        scores = FALSE)$log_likelihood
    }, numeric(1))),
    reference = mplus, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood at the maximum against latents' integral at Mplus's estimates (TYPE = TWOLEVEL MIXTURE)",
    tolerance = 1e-3, key = "case",
    note = "both sides are latents' integral; the points are latents' and Mplus's estimates")
  expect_reference(
    own,
    data.frame(case = mplus_cases, log_likelihood = vapply(mplus_cases, function(case) {
      mplus$cases[[case]]$log_likelihood
    }, numeric(1))),
    reference = mplus, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood printed by Mplus (TWOLEVEL MIXTURE, GAUSSHERMITE(20), three decimals)",
    tolerance = 2e-3, key = "case")
  expect_reference(
    data.frame(case = mplus_cases, n_parameters = vapply(mplus_cases, function(case) {
      as.numeric(mplus_fits[[case]]$n_parameters)
    }, numeric(1))),
    data.frame(case = mplus_cases, n_parameters = vapply(mplus_cases, function(case) {
      as.numeric(mplus$cases[[case]]$n_parameters)
    }, numeric(1))),
    reference = mplus, covers = "fmm()", quantity = "number of free parameters",
    tolerance = 0, key = "case")
  expect_reference(
    data.frame(case = mplus_cases, n = vapply(mplus_cases, function(case) {
      as.numeric(mplus_fits[[case]]$n_informative)
    }, numeric(1))),
    data.frame(case = mplus_cases, n = vapply(mplus_cases, function(case) {
      as.numeric(mplus$cases[[case]]$n_clusters)
    }, numeric(1))),
    reference = mplus, covers = "fmm()",
    quantity = "subjects with a response (Mplus's clusters)", tolerance = 0, key = "case")
})

test_that("fmm()'s estimates and standard errors with blocks agree with Mplus's", {
  compared <- lapply(mplus_cases, function(case) {
    ours <- aligned(mplus_fits[[case]], mplus$cases[[case]])
    list(estimates = keyed(case, ours$estimates, "estimate"),
         expected = keyed(case, unlist(mplus$cases[[case]]$estimates)[names(ours$estimates)],
                          "estimate"),
         errors = keyed(case, ours$standard_errors, "standard_error"),
         expected_errors = keyed(case, unlist(mplus$cases[[case]]$standard_errors)[names(ours$estimates)],
                                 "standard_error"))
  })
  part <- function(name) bind(lapply(compared, `[[`, name))
  expect_reference(part("estimates"), part("expected"), reference = mplus,
                   covers = c("fmm()", "coef.latents_fmm_categorical()",
                              "get_results.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale (logit, thresholds by block, loadings, log variances), Mplus TWOLEVEL MIXTURE",
                   tolerance = 0.01, key = "key")
  expect_reference(part("errors"), part("expected_errors"), reference = mplus,
                   covers = c("get_results.latents_fmm_categorical()",
                              "vcov.latents_fmm_categorical()"),
                   quantity = "standard errors (observed information) on fmm()'s scale, Mplus ESTIMATOR = ML",
                   tolerance = 0.02, measure = "relative", key = "key")
})

# ---------------------------------------------------------------------------
# Latent GOLD 6.1 (fixtures/make-fmm-categorical-blocks-latentgold.R, kit
# equivalence/lca-level2/latentgold/, 2026-12-21). Nothing here runs Latent
# GOLD.
#
# The same model on one row per subject and block, in the Syntax module: the
# subject is the group and its class a group-level class, the subject factor
# a group-level continuous factor and the block factor a case-level one,
# their loadings equated by a shared label, an item's intercept and its
# slopes on block dummies by class. Bayes constants zero, 30 Gauss-Hermite
# nodes for each factor, its own 20 start sets. The three cases of the Mplus
# comparison.
#
# Tolerances, fixed as for the other programs of this file: log likelihood
# 1e-3 (Latent GOLD writes it with full digits; its rule is 30 fixed nodes a
# factor), free parameters exactly, estimates on fmm()'s scale 0.01
# absolute, standard errors 2% relative. Latent GOLD's parameters are the
# intercepts and block slopes, so the standard errors compared are those of
# the logit, the thresholds of the first block, the loadings and the log
# variances (delta method); a later block's threshold is a sum of two of its
# parameters, whose covariance it does not write.
latentgold <- reference_fixture("fixtures/fmm-categorical-blocks-latentgold.json")
latentgold_cases <- names(latentgold$cases)

test_that("fmm() with blocks reaches the maximum of Latent GOLD's two-level model", {
  expect_identical(sort(latentgold_cases), sort(names(block_fits)))
  expect_reference(
    data.frame(case = latentgold_cases, log_likelihood = vapply(latentgold_cases, function(case) {
      as.numeric(logLik(block_fits[[case]]))
    }, numeric(1))),
    data.frame(case = latentgold_cases, log_likelihood = vapply(latentgold_cases, function(case) {
      latentgold$cases[[case]]$log_likelihood
    }, numeric(1))),
    reference = latentgold, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood at the maximum, Latent GOLD (group-level class and factor, case-level factor, 30 nodes a factor)",
    tolerance = 1e-3, key = "case")
  expect_reference(
    data.frame(case = latentgold_cases, n_parameters = vapply(latentgold_cases, function(case) {
      as.numeric(block_fits[[case]]$n_parameters)
    }, numeric(1))),
    data.frame(case = latentgold_cases, n_parameters = vapply(latentgold_cases, function(case) {
      as.numeric(latentgold$cases[[case]]$n_parameters)
    }, numeric(1))),
    reference = latentgold, covers = "fmm()", quantity = "number of free parameters (Latent GOLD's Npar)",
    tolerance = 0, key = "case")
})

test_that("fmm()'s estimates and standard errors with blocks agree with Latent GOLD's", {
  compared <- lapply(latentgold_cases, function(case) {
    reference <- latentgold$cases[[case]]
    ours <- aligned(block_fits[[case]], reference)
    with_error <- intersect(names(ours$estimates), names(reference$standard_errors))
    list(estimates = keyed(case, ours$estimates, "estimate"),
         expected = keyed(case, unlist(reference$estimates)[names(ours$estimates)], "estimate"),
         errors = keyed(case, ours$standard_errors[with_error], "standard_error"),
         expected_errors = keyed(case, unlist(reference$standard_errors)[with_error],
                                 "standard_error"))
  })
  part <- function(name) bind(lapply(compared, `[[`, name))
  expect_reference(part("estimates"), part("expected"), reference = latentgold,
                   covers = c("fmm()", "coef.latents_fmm_categorical()",
                              "get_results.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale (logit, thresholds by block, loadings, log variances), Latent GOLD",
                   tolerance = 0.01, key = "key")
  expect_reference(part("errors"), part("expected_errors"), reference = latentgold,
                   covers = c("get_results.latents_fmm_categorical()",
                              "vcov.latents_fmm_categorical()"),
                   quantity = "standard errors on fmm()'s scale of the logit, first-block thresholds, loadings and log variances, Latent GOLD",
                   tolerance = 0.02, measure = "relative", key = "key")
})

# ---------------------------------------------------------------------------
# Mplus 9.1.1 with ESTIMATOR = MLR (fixtures/make-fmm-categorical-blocks-mplus-mlr.R,
# kit equivalence/fmm-inference/blocks-mlr/, 2026-12-23). Nothing here runs
# Mplus.
#
# The two complete data sets of the ML comparison above, the same inputs
# with the estimator changed. Mplus's sandwich has its clusters, the
# subjects, as units and no small-sample factor; vcov(type = "robust") has
# the rows of fmm()'s data (the same subjects) as units and the factor
# n / (n - 1), so latents' errors are multiplied by sqrt((n - 1) / n), as in
# test-fmm-categorical.R.
#
# Tolerances, fixed before the comparison, those of the ML comparison:
# estimates 0.01 absolute, standard errors 2% relative, the log likelihood
# Mplus prints (three decimals) 2e-3.
mplus_mlr <- reference_fixture("fixtures/fmm-categorical-blocks-mplus-mlr.json")
mlr_cases <- names(mplus_mlr$cases)

test_that("the robust errors of fmm() with blocks are Mplus's MLR errors", {
  expect_true(all(mlr_cases %in% names(block_fits)))
  compared <- lapply(mlr_cases, function(case) {
    fit <- block_fits[[case]]
    reference <- mplus_mlr$cases[[case]]
    ours <- aligned(fit, reference)
    n <- fit$n_informative
    robust <- sqrt(diag(vcov(fit, type = "robust"))) * sqrt((n - 1) / n)
    # The profiles in Mplus's order: thresholds change places with them.
    from <- names(ours$estimates)
    if (ours$turned) {
      thresholds <- grepl("^threshold", from)
      from[thresholds] <- ifelse(grepl("profile_1", from[thresholds]),
                                 sub("profile_1", "profile_2", from[thresholds]),
                                 sub("profile_2", "profile_1", from[thresholds]))
    }
    list(estimates = keyed(case, ours$estimates, "estimate"),
         expected = keyed(case, unlist(reference$estimates)[names(ours$estimates)], "estimate"),
         errors = keyed(case, stats::setNames(robust[from], names(ours$estimates)),
                        "standard_error"),
         expected_errors = keyed(case, unlist(reference$standard_errors)[names(ours$estimates)],
                                 "standard_error"))
  })
  part <- function(name) bind(lapply(compared, `[[`, name))
  expect_reference(
    data.frame(case = mlr_cases, log_likelihood = vapply(mlr_cases, function(case) {
      as.numeric(logLik(block_fits[[case]]))
    }, numeric(1))),
    data.frame(case = mlr_cases, log_likelihood = vapply(mlr_cases, function(case) {
      mplus_mlr$cases[[case]]$log_likelihood
    }, numeric(1))),
    reference = mplus_mlr, covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood printed by Mplus's MLR run (TWOLEVEL MIXTURE, GAUSSHERMITE(20), three decimals)",
    tolerance = 2e-3, key = "case")
  expect_reference(part("estimates"), part("expected"), reference = mplus_mlr,
                   covers = c("fmm()", "coef.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale, Mplus TWOLEVEL MIXTURE with ESTIMATOR = MLR",
                   tolerance = 0.01, key = "key")
  expect_reference(part("errors"), part("expected_errors"), reference = mplus_mlr,
                   covers = "vcov.latents_fmm_categorical()",
                   quantity = "robust (MLR) standard errors on fmm()'s scale, blocks of repeated items",
                   tolerance = 0.02, measure = "relative", key = "key",
                   note = "latents' robust errors times sqrt((n - 1) / n): Mplus's MLR has no n / (n - 1) factor; its units are the subjects (its clusters)")
})
