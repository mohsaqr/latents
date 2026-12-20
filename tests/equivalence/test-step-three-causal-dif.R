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

test_that("the rows subset() takes of a step-three table are Latent GOLD's", {
  covers <- "subset.latents_step_three()"
  # Class means (step3 modal bch, no weights): every class but the first.
  means <- reference$means
  means <- means[means$standard_errors == "robust" & means$ipw == "none", , drop = FALSE]
  invisible(lapply(unique(means$case), function(case) {
    expected <- means[means$case == case, , drop = FALSE]
    expected <- expected[expected$class != expected$class[[1L]], , drop = FALSE]
    table <- three_step(fits[[case]], case_data[[case]], "y", vcov_type = "independent")
    others <- expected$class
    rows <- subset(table, class %in% others, select = c(class, estimate, standard_error))
    expect_s3_class(rows, "latents_step_three")
    expect_identical(nrow(rows), nrow(expected))
    hit <- match(expected$class, rows$class)
    expect_reference(rows$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = covers, key = paste0("class_", expected$class),
                     quantity = sprintf("%s: class means of y in the rows subset() keeps", case),
                     tolerance = max(expected$tolerance_estimate), measure = "absolute",
                     note = "three_step() table of the BCH class means, the first class dropped by subset().")
    expect_reference(rows$standard_error[hit], expected$standard_error, reference = "Latent GOLD",
                     covers = covers, key = paste0("class_", expected$class),
                     quantity = sprintf("%s: robust standard errors in the rows subset() keeps", case),
                     tolerance = max(expected$tolerance_error), measure = "absolute",
                     note = "latents' vcov_type = \"independent\"; Latent GOLD's robust errors, both with n / (n - 1).")
  }))
  # Membership logits (step3 modal ml with dif = g): the rows of the covariate z.
  membership <- reference$membership
  membership <- membership[membership$model == "dif" & membership$standard_errors == "robust" &
                             membership$term == "z", , drop = FALSE]
  invisible(lapply(unique(membership$case), function(case) {
    expected <- membership[membership$case == case, , drop = FALSE]
    table <- r3step(fits[[case]], case_data[[case]], c("z", "g"), dif = "g", vcov_type = "robust")
    rows <- subset(table, term == "z")
    expect_s3_class(rows, "latents_step_three")
    expect_identical(unique(as.character(rows$term)), "z")
    hit <- match(paste0("profile_", expected$class), rows$outcome)
    expect_reference(rows$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = covers, key = paste(expected$class, expected$term),
                     quantity = sprintf("%s: membership logits of z in the rows subset() keeps", case),
                     tolerance = max(expected$tolerance_estimate), measure = "absolute",
                     note = "Latent GOLD step3 modal ml with dif = g on latents' posteriors, logits against the last class.")
    expect_reference(rows$standard_error[hit], expected$standard_error, reference = "Latent GOLD",
                     covers = covers, key = paste(expected$class, expected$term),
                     quantity = sprintf("%s: robust standard errors of the logits of z in the rows subset() keeps",
                                        case),
                     tolerance = max(expected$tolerance_error), measure = "absolute",
                     note = "vcov_type = \"robust\" against Latent GOLD's robust errors.")
  }))
})

# as.data.frame() of a step-three table: the plain data frame behind the
# marked table of three_step() and r3step(), every numeric column a reference
# value exists for. Estimates and standard errors are Latent GOLD's printed
# ones; the limits are Latent GOLD's estimate -+ qnorm(0.975) of its standard
# error and the z statistic their ratio, so their tolerances carry the
# rounding of both printed numbers (four decimals: 5.001e-05 each).
test_that("as.data.frame() of the step-three tables holds Latent GOLD's numbers", {
  covers_table <- function(verb) c(verb, "as.data.frame.latents_step_three()")
  z <- stats::qnorm(0.975)
  means <- reference$means
  rows <- means[means$standard_errors == "robust", , drop = FALSE]
  invisible(lapply(unique(paste(rows$case, rows$ipw)), function(key) {
    expected <- rows[paste(rows$case, rows$ipw) == key, , drop = FALSE]
    case <- expected$case[[1L]]
    ipw <- expected$ipw[[1L]]
    marked <- if (identical(ipw, "none")) {
      three_step(fits[[case]], case_data[[case]], "y", vcov_type = "independent")
    } else {
      three_step(fits[[case]], case_data[[case]], "y", confounders = confounders[[case]],
                 ipw = ipw, vcov_type = "independent")
    }
    expect_s3_class(marked, "latents_step_three")
    table <- as.data.frame(marked)
    expect_false(inherits(table, "latents_step_three"))
    expect_null(attr(table, "step_three"))
    hit <- match(expected$class, table$class)
    label <- paste0("class_", expected$class)
    tolerance <- max(expected$tolerance_estimate)
    error_tolerance <- max(expected$tolerance_error)
    expect_reference(table$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = covers_table("three_step()"), key = label,
                     quantity = sprintf("%s: `estimate` of the plain table, class means of y, ipw = %s",
                                        case, ipw),
                     tolerance = tolerance, measure = "absolute")
    expect_reference(table$standard_error[hit], expected$standard_error,
                     reference = "Latent GOLD", covers = covers_table("three_step()"), key = label,
                     quantity = sprintf("%s: `standard_error` of the plain table, ipw = %s", case, ipw),
                     tolerance = error_tolerance, measure = "absolute")
    expect_reference(c(table$conf_low[hit], table$conf_high[hit]),
                     c(expected$estimate - z * expected$standard_error,
                       expected$estimate + z * expected$standard_error),
                     reference = "Latent GOLD", covers = covers_table("three_step()"),
                     key = c(paste(label, "low"), paste(label, "high")),
                     quantity = sprintf("%s: 95%% limits of the plain table, ipw = %s", case, ipw),
                     tolerance = tolerance + z * error_tolerance, measure = "absolute",
                     note = "Latent GOLD's estimate -+ 1.96 of its robust standard error; the rounding of both.")
  }))
  membership <- reference$membership
  invisible(lapply(unique(paste(membership$case, membership$model, membership$standard_errors)),
                   function(key) {
    expected <- membership[paste(membership$case, membership$model,
                                 membership$standard_errors) == key, , drop = FALSE]
    case <- expected$case[[1L]]
    dif <- if (identical(expected$model[[1L]], "dif")) "g" else character()
    robust <- identical(expected$standard_errors[[1L]], "robust")
    marked <- r3step(fits[[case]], case_data[[case]], c("z", "g"), dif = dif,
                     vcov_type = if (robust) "robust" else "observed")
    expect_s3_class(marked, "latents_step_three")
    table <- as.data.frame(marked)
    expect_false(inherits(table, "latents_step_three"))
    hit <- match(paste0("profile_", expected$class, expected$term),
                 paste0(table$outcome, table$term))
    label <- paste(expected$class, expected$term)
    tolerance <- max(expected$tolerance_estimate)
    error_tolerance <- max(expected$tolerance_error)
    what <- sprintf("%s, %s, %s errors", case, expected$model[[1L]], expected$standard_errors[[1L]])
    expect_reference(table$estimate[hit], expected$estimate, reference = "Latent GOLD",
                     covers = covers_table("r3step()"), key = label,
                     quantity = sprintf("`estimate` of the plain membership table: %s", what),
                     tolerance = tolerance, measure = "absolute")
    expect_reference(table$standard_error[hit], expected$standard_error,
                     reference = "Latent GOLD", covers = covers_table("r3step()"), key = label,
                     quantity = sprintf("`standard_error` of the plain membership table: %s", what),
                     tolerance = error_tolerance, measure = "absolute")
    expect_reference(c(table$conf_low[hit], table$conf_high[hit]),
                     c(expected$estimate - z * expected$standard_error,
                       expected$estimate + z * expected$standard_error),
                     reference = "Latent GOLD", covers = covers_table("r3step()"),
                     key = c(paste(label, "low"), paste(label, "high")),
                     quantity = sprintf("95%% limits of the plain membership table: %s", what),
                     tolerance = tolerance + z * error_tolerance, measure = "absolute",
                     note = "Latent GOLD's estimate -+ 1.96 of its standard error; the rounding of both.")
    # z = estimate / standard error: the rounding of the two printed numbers,
    # (5e-5 + |z| 5e-5) / se, is at most 0.01 for these rows (|z| < 14, se > 0.07).
    expect_reference(table$statistic[hit], expected$estimate / expected$standard_error,
                     reference = "Latent GOLD", covers = covers_table("r3step()"), key = label,
                     quantity = sprintf("`statistic` of the plain membership table: %s", what),
                     tolerance = 0.01, measure = "absolute",
                     note = "The ratio of Latent GOLD's printed estimate and standard error.")
  }))
})
