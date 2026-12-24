# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Monte Carlo recovery of fmm(): a pinned subset of the studies of
# equivalence/fmm-recovery/ (200 replicates at two sample sizes per design;
# its README holds the full tables). Here: the first replicates of the
# smaller sample size of nine designs, which between them reach the four
# classes of fit (a mixture of factor analysers and a model of Clark et al.,
# class multilpa; latents_fmm_structural; latents_fmm_categorical;
# latents_fmm_two_level). The ordinal designs are in the studies only: one
# fit of them takes ten times a binary one.
#
# The data are drawn in base R from the model's definition
# (helper-factor-mixture-reference.R), the seeds are the study's
# (10000 + replicate), and the fitted profiles are matched to the generating
# ones by the labelling nearest the truth in standard errors
# (helper-fmm-recovery.R). A parameter stated relative to a reference profile
# (a factor mean under equal intercepts, a class logit) has one generating
# value per labelling, and is summarised for each apart. Declared, with
# tolerances fixed before the run:
#
#   bias       the mean of each parameter's estimates over the replicates
#              against the generating value, within four Monte Carlo standard
#              errors of that mean (sd / sqrt(replicates)), where at least
#              six replicates share the generating value;
#   coverage   the share of the 95% Wald intervals that hold the generating
#              value, pooled over the parameters and the replicates of a
#              design, against 0.95, within 0.05, for the default covariance
#              of the estimates and for the robust one;
#   standard   the ratio of the mean standard error to the standard deviation
#   errors     of the estimates (about their mean for each generating value),
#              its median over a design's parameters, against 1, within 0.25
#              (sixteen replicates fix a standard deviation to about 18%; the
#              median over the parameters is steadier).
#
# Every replicate must fit and converge, and the fitted profiles must hold at
# least the stated share of the rows in their generating profile.
#
# This is evidence about the truth, not about other software: authority
# `independent`.

fvr_replicates <- 16L
# The design, and the smallest share of rows in their generating profile
# that the replicates must reach on average (the studies' values less 0.03).
fvr_floor <- c(mfa_ccu = 0.90, mfa_uuu = 0.90, fmm2 = 0.90, fmm2_two = 0.90, mimic = 0.85,
               sem = 0.90, binary_rasch = 0.80, binary_equal = 0.90,
               cluster_classes = 0.80)
fvr_all <- fmv_designs()
fvr_runs <- lapply(stats::setNames(nm = names(fvr_floor)), function(name) {
  design <- fvr_all[[name]]
  replicates <- lapply(10000L + seq_len(fvr_replicates), function(seed) {
    fmv_replicate(design, design$sizes[[1L]], seed)
  })
  list(design = design, replicates = replicates, summary = fmv_summarise(replicates, design))
})
fvr_reference <- function(design) {
  sprintf("independent: recovery of the parameters of %s, drawn in base R from its definition",
          design$label)
}

test_that("every replicate of the recovery designs fits and converges", {
  invisible(lapply(names(fvr_runs), function(name) {
    run <- fvr_runs[[name]]$summary$design
    expect_identical(c(run$fitted, run$converged), rep(fvr_replicates, 2L), info = name)
  }))
})

test_that("fmm() is unbiased for the generating parameters", {
  invisible(lapply(names(fvr_runs), function(name) {
    run <- fvr_runs[[name]]
    table <- run$summary$parameters
    table <- table[table$replicates >= 6L, ]
    expect_gt(nrow(table), 0L)
    invisible(lapply(seq_len(nrow(table)), function(row) {
      expect_reference(
        table$mean[[row]], table$truth[[row]], reference = fvr_reference(run$design),
        covers = run$design$covers,
        quantity = sprintf("mean of %d estimates, %s, n = %d: %s (generating value %s)",
                           table$replicates[[row]], name, run$design$sizes[[1L]],
                           table$key[[row]], format(table$truth[[row]], digits = 6)),
        tolerance = 4 * table$bias_mcse[[row]], measure = "absolute",
        note = "Four Monte Carlo standard errors of the mean, fixed before the run.")
    }))
  }))
})

test_that("the Wald intervals of fmm() hold the generating parameters at their level", {
  invisible(lapply(names(fvr_runs), function(name) {
    run <- fvr_runs[[name]]
    rows <- do.call(rbind, lapply(run$replicates, `[[`, "rows"))
    invisible(lapply(c("observed", "robust"), function(type) {
      se <- rows[[paste0("se_", type)]]
      expect_true(all(is.finite(se)), info = paste(name, type))
      expect_reference(
        mean(abs(rows$estimate - rows$truth) <= stats::qnorm(0.975) * se), 0.95,
        reference = fvr_reference(run$design), covers = run$design$covers,
        quantity = sprintf("coverage of the 95%% Wald intervals, %s covariance, %s, n = %d, %d intervals",
                           type, name, run$design$sizes[[1L]], nrow(rows)),
        tolerance = 0.05, measure = "absolute",
        note = "Pooled over the parameters and the replicates; fixed before the run.")
    }))
  }))
})

test_that("the standard errors of fmm() are the spread of its estimates", {
  invisible(lapply(names(fvr_runs), function(name) {
    run <- fvr_runs[[name]]
    table <- run$summary$parameters
    table <- table[!duplicated(table$key), ]
    invisible(lapply(c("observed", "robust"), function(type) {
      expect_reference(
        stats::median(table[[paste0("se_ratio_pooled_", type)]]), 1,
        reference = fvr_reference(run$design), covers = run$design$covers,
        quantity = sprintf("mean standard error / sd of the estimates, median over %d parameters, %s covariance, %s, n = %d",
                           nrow(table), type, name, run$design$sizes[[1L]]),
        tolerance = 0.25, measure = "absolute",
        note = "Sixteen replicates; fixed before the run.")
    }))
  }))
})

test_that("the fitted profiles are the generating ones", {
  invisible(lapply(names(fvr_runs), function(name) {
    expect_gte(fvr_runs[[name]]$summary$design$agreement, fvr_floor[[name]], label = name)
  }))
})

test_that("the summary of the replicates is the definition of each measure", {
  # Three replicates of one parameter with known values.
  made <- lapply(c(0.8, 1.0, 1.5), function(estimate) {
    list(meta = data.frame(seed = 1L, n = 10L, fitted = TRUE, converged = TRUE,
                           log_likelihood = 0, adjusted_rand = 1, agreement = 1,
                           smallest_share = 0.5, seconds = 0, warnings = "", error = ""),
         rows = data.frame(key = "a", fitted_key = "a", truth = 1, estimate = estimate,
                           se_observed = 0.2, se_robust = 0.3))
  })
  found <- fmv_summarise(made)$parameters
  expect_equal(found$bias, 0.1)
  expect_equal(found$rmse, sqrt((0.04 + 0 + 0.25) / 3))
  expect_equal(found$se_ratio_observed, 0.2 / stats::sd(c(0.8, 1, 1.5)))
  # |error| 0.2, 0, 0.5 against 1.96 * 0.2 = 0.392 and 1.96 * 0.3 = 0.588.
  expect_equal(c(found$coverage_observed, found$coverage_robust), c(2 / 3, 1))
  expect_identical(fmv_adjusted_rand(c(1, 1, 2, 2), c(2, 2, 1, 1)), 1)
  expect_equal(fmv_adjusted_rand(c(1, 1, 2, 2), c(1, 2, 1, 2)), -0.5)
  expect_equal(fmv_agreement(c(1, 1, 2, 2), c(2, 2, 1, 2)), 0.75)
  # A parameter with two generating values (a reference profile) is two rows.
  split <- fmv_summarise(lapply(c(1, -1, 1, -1), function(truth) {
    list(meta = made[[1L]]$meta,
         rows = data.frame(key = "a", fitted_key = "a", truth = truth, estimate = truth + 0.1,
                           se_observed = 0.2, se_robust = 0.3))
  }))$parameters
  expect_identical(split$truth, c(-1, 1))
  expect_equal(split$bias, c(0.1, 0.1))
  # Pooled over the two generating values: the spread about each one's mean.
  spread <- fmv_summarise(lapply(c(0.8, 1.2, -1.3, -0.7), function(estimate) {
    list(meta = made[[1L]]$meta,
         rows = data.frame(key = "a", fitted_key = "a", truth = sign(estimate),
                           estimate = estimate, se_observed = 0.13, se_robust = 0.5))
  }))$parameters
  expect_equal(spread$se_ratio_pooled_observed, rep(0.13 / sqrt((2 * 0.04 + 2 * 0.09) / 2), 2L))
  # 1.96 * 0.13 covers the two estimates 0.2 from their truth, not those 0.3 away.
  expect_equal(spread$coverage_pooled_observed, c(0.5, 0.5))
  expect_equal(spread$coverage_pooled_robust, c(1, 1))
  expect_identical(spread$intervals_pooled_observed, c(4, 4))
  # Centred estimates -0.2, 0.2, -0.3, 0.3: median absolute deviation 0.25.
  expect_equal(spread$median_se_over_mad_observed, rep(0.13 / (1.4826 * 0.25), 2L))
  turned <- fmv_orient(data.frame(key = c("logit.g1", "logit.g2", "logit_effect.g1", "a.g1"),
                                  truth = c(0.4, 0.4, 1, 2), estimate = c(0.5, 0.5, 1.1, 2.1)),
                       flip = "^logit\\.g1$", rename = "^logit_effect\\.g1$")
  expect_identical(turned$key, c("logit.g2", "logit.g2", "logit_effect.g2", "a.g1"))
  expect_identical(turned$truth, c(-0.4, 0.4, 1, 2))
  expect_identical(turned$estimate, c(-0.5, 0.5, 1.1, 2.1))
  shares <- fmv_orient(data.frame(key = c("proportion g1 share", "proportion g2 share"),
                                  truth = c(0.6, 0.4), estimate = c(0.625, 0.5)),
                       complement = "^proportion g1 share$")
  expect_identical(shares$key, rep("proportion g2 share", 2L))
  expect_equal(shares$truth, c(0.4, 0.4))
  expect_equal(shares$estimate, c(0.375, 0.5))
  expect_identical(fmv_generating_names(c("logit.profile_2", "threshold.profile_1.u1.1", "a.profile_12"),
                                        c(2L, 1L)),
                   c("logit.g1", "threshold.g2.u1.1", "a.profile_12"))
})
