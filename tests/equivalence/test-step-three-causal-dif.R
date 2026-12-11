# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Class membership as a causal exposure, three_step(confounders =, ipw =)
# (ledger row STEP-12), and the membership regression adjusted for
# differential item functioning, r3step(dif =) (STEP-11). Reference: Latent
# GOLD 6.1 Step3 syntax on latents' posteriors, from the kit
# equivalence/step-three-causal-dif (fixtures/step-three-causal-dif.json,
# written by fixtures/make-step-three-causal-dif.R):
#   STEP-12  `propensity = (..)` with latents' propensities and
#            `step3 modal bch` (one inverse propensity weight per class, Le,
#            Clouth and Vermunt 2025) or `step3 modal bch bray` (one weight
#            per unit, Bray et al. 2019); robust standard errors. The
#            propensities are latents' r3step() model on the confounders,
#            so this checks the weighting and the weighted BCH model; the
#            propensity model is r3step()'s, checked against Mplus and Latent
#            GOLD in test-r3step-*.R.
#   STEP-11  `step3 modal ml` with `dif = g`: a classification error matrix
#            for each category of g. Model-based errors against
#            vcov_type = "observed", robust against "robust".
# Cases: c1 (lca(), 2 classes, 1500 rows, confounder z), c2 (lpa(), 3
# profiles, 1800 rows, confounders z1 and z2), d1 (lca() with a direct
# effect of g on u1, 2 classes, 1500 rows), d2 (lpa() with a direct effect
# of a three-valued g on i1, 3 profiles, 1800 rows).
# Tolerance: half a unit of Latent GOLD's fourth decimal plus 1e-8.

reference <- reference_fixture("fixtures/step-three-causal-dif.json")
case_data <- lapply(c(c1 = "c1", c2 = "c2", d1 = "d1", d2 = "d2"), function(case) {
  utils::read.csv(reference_data(sprintf("data/step-three-causal-dif-%s.csv", case)))
})
quiet <- function(expr) suppressMessages(expr)
fits <- list(
  c1 = quiet(lca(case_data$c1, paste0("u", 1:6), n_classes = 2, n_starts = 10, seed = 1,
                 tol = 1e-12)),
  c2 = quiet(lpa(case_data$c2, c("i1", "i2", "i3"), n_profiles = 3, model = "VVI",
                 n_starts = 10, seed = 1, tol = 1e-12)),
  d1 = quiet(lca(case_data$d1, paste0("u", 1:6), n_classes = 2, n_starts = 10, seed = 1,
                 tol = 1e-12, direct_effects = "u1 ~ g")),
  d2 = quiet(lpa(case_data$d2, c("i1", "i2", "i3"), n_profiles = 3, model = "VVI",
                 n_starts = 10, seed = 1, tol = 1e-12, direct_effects = "i1 ~ g")))
confounders <- list(c1 = "z", c2 = c("z1", "z2"))

test_that("inverse propensity weighted class means match Latent GOLD's propensity option", {
  means <- reference$means
  rows <- means[means$standard_errors == "robust", , drop = FALSE]
  for (key in unique(paste(rows$case, rows$ipw))) {
    expected <- rows[paste(rows$case, rows$ipw) == key, , drop = FALSE]
    case <- expected$case[[1L]]
    ipw <- expected$ipw[[1L]]
    table <- as.data.frame(if (identical(ipw, "none")) {
      three_step(fits[[case]], case_data[[case]], "y", vcov_type = "independent")
    } else {
      three_step(fits[[case]], case_data[[case]], "y", confounders = confounders[[case]],
                 ipw = ipw, vcov_type = "independent")
    })
    hit <- match(expected$class, table$class)
    expect_reference(table$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = "three_step()", key = paste0("class_", expected$class),
                     quantity = sprintf("%s: class means of y, ipw = %s", case, ipw),
                     tolerance = max(expected$tolerance_estimate), measure = "absolute",
                     note = "latents' propensities given to Latent GOLD as `propensity =`; step3 modal bch.")
    expect_reference(table$standard_error[hit], expected$standard_error,
                     reference = "Latent GOLD", covers = "three_step()",
                     key = paste0("class_", expected$class),
                     quantity = sprintf("%s: robust standard errors of the class means, ipw = %s",
                                        case, ipw),
                     tolerance = max(expected$tolerance_error), measure = "absolute",
                     note = "latents' vcov_type = \"independent\"; Latent GOLD's robust errors, both with n / (n - 1).")
  }
})

test_that("the membership regression with dif matches Latent GOLD's dif option", {
  membership <- reference$membership
  for (key in unique(paste(membership$case, membership$model, membership$standard_errors))) {
    expected <- membership[paste(membership$case, membership$model,
                                 membership$standard_errors) == key, , drop = FALSE]
    case <- expected$case[[1L]]
    dif <- if (identical(expected$model[[1L]], "dif")) "g" else character()
    robust <- identical(expected$standard_errors[[1L]], "robust")
    table <- as.data.frame(r3step(fits[[case]], case_data[[case]], c("z", "g"), dif = dif,
                                  vcov_type = if (robust) "robust" else "observed"))
    hit <- match(paste0("profile_", expected$class, expected$term),
                 paste0(table$outcome, table$term))
    quantity <- sprintf("%s: membership logits, %s", case, expected$model[[1L]])
    expect_reference(table$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = "r3step()", key = paste(expected$class, expected$term),
                     quantity = quantity, tolerance = max(expected$tolerance_estimate),
                     measure = "absolute",
                     note = "Latent GOLD step3 modal ml on latents' posteriors, logits against the last class.")
    expect_reference(table$standard_error[hit], expected$standard_error,
                     reference = "Latent GOLD", covers = "r3step()",
                     key = paste(expected$class, expected$term),
                     quantity = sprintf("%s, %s standard errors", quantity,
                                        expected$standard_errors[[1L]]),
                     tolerance = max(expected$tolerance_error), measure = "absolute",
                     note = "vcov_type = \"observed\" against the model-based errors, \"robust\" against the robust ones.")
  }
})
