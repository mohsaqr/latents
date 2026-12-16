# Presets of another program's defaults (`defaults =`, R/defaults.R): a
# preset only fills in arguments the call leaves out, so a preset fit is the
# fit of the call with them written out. The comparison with Mplus and Latent
# GOLD themselves is in equivalence/presets/.

skip_on_cran()

preset_vars <- c("cognitive_strategies", "intrinsic_value", "self_efficacy")
preset_items <- c("time_with_friends", "on_social_media", "tv_video_games", "sports")

# A fit without its call and preset record, for comparing two fits' models.
preset_model <- function(fit) {
  fit$call <- NULL
  fit$defaults <- NULL
  fit
}

preset_growth <- function(...) {
  mixture_regression(score ~ wave, growth_scores, n_classes = 2, id = "student",
                     class_level = "group", random = "wave", n_starts = 2, seed = 1, ...)
}

test_that("a fit without `defaults` is the fit 1.4.17 made", {
  # Log likelihoods 1.4.17 printed for these calls (17 significant digits),
  # to 1e-8: the platforms' arithmetic, not the model, can move the last digits.
  plain <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1)
  expect_equal(plain$log_likelihood, -500.6888872382728, tolerance = 1e-8)
  expect_equal(lca(student_esm, preset_items, 2, n_starts = 2, seed = 1)$log_likelihood,
               -4560.2392309659926, tolerance = 1e-8)
  expect_equal(preset_growth()$log_likelihood, -5377.5899779559268, tolerance = 1e-8)
  expect_null(plain$defaults)
  expect_false("defaults" %in% names(get_results(plain, "all")))
  expect_error(get_results(plain, "defaults"), class = "latents_bad_argument")
})

test_that("`defaults = \"latents\"` changes nothing", {
  plain <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1)
  named <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "latents")
  expect_identical(preset_model(named), preset_model(plain))
  expect_null(named$defaults)
  expect_identical(capture.output(print(named)), capture.output(print(plain)))
  growth <- preset_growth(defaults = "latents")
  expect_null(growth$defaults)
  expect_identical(coef(growth), coef(preset_growth()))
})

test_that("a preset fit is the call with the preset's arguments written out", {
  mplus <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "mplus")
  written <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, variance_model = "equal",
                 missing = "fiml")
  expect_identical(preset_model(mplus), preset_model(written))
  expect_identical(mplus$covariance_structure, "EEI")
  classes <- lca(student_esm, preset_items, 2, n_starts = 2, seed = 1, defaults = "mplus")
  expect_identical(preset_model(classes),
                   preset_model(lca(student_esm, preset_items, 2, n_starts = 2, seed = 1,
                                    missing = "fiml")))
  growth <- preset_growth(defaults = "mplus")
  expect_identical(coef(growth), coef(preset_growth(variance = "occasion",
                                                     random_covariance = "equal",
                                                     missing = "omit")))
  expect_identical(growth$spec$variance, "occasion")
  expect_identical(growth$spec$random_covariance, "equal")
  # Latent GOLD has no preset.
  expect_error(lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "latentgold"),
               class = "latents_bad_argument")
})

test_that("the preset's equal-variance model has the likelihood of its estimates", {
  # Independent computation from the reported tables: a two-profile mixture of
  # independent normals with one variance per indicator, and, with missing
  # values, each row's density over its observed indicators only (FIML).
  data <- srl[seq_len(120L), preset_vars[1:2]]
  data[c(3L, 10L, 50L), 1L] <- NA
  data[c(7L, 90L), 2L] <- NA
  fit <- lpa(data, preset_vars[1:2], 2, n_starts = 2, seed = 1, defaults = "mplus")
  profiles <- get_results(fit, "profiles")
  shares <- get_results(fit, "profile_probabilities")$probability
  expect_equal(profiles$variance[profiles$profile == 1L],
               profiles$variance[profiles$profile == 2L])
  density <- vapply(1:2, function(k) {
    rows <- profiles[profiles$profile == k, ]
    log_terms <- vapply(seq_len(nrow(rows)), function(j) {
      value <- data[[rows$indicator[[j]]]]
      ifelse(is.na(value), 0, stats::dnorm(value, rows$mean[[j]], sqrt(rows$variance[[j]]),
                                           log = TRUE))
    }, numeric(nrow(data)))
    shares[[k]] * exp(rowSums(log_terms))
  }, numeric(nrow(data)))
  expect_equal(fit$log_likelihood, sum(log(rowSums(density))), tolerance = 1e-8)
  # The equal-variance count: two means per profile, two shared variances,
  # one share.
  expect_equal(fit$n_parameters, 7)
  # On complete data, full information is the complete-case likelihood.
  complete <- srl[seq_len(120L), preset_vars[1:2]]
  expect_equal(lpa(complete, preset_vars[1:2], 2, n_starts = 2, seed = 1,
                   defaults = "mplus")$log_likelihood,
               lpa(complete, preset_vars[1:2], 2, n_starts = 2, seed = 1,
                   model = "EEI")$log_likelihood, tolerance = 1e-12)
})

test_that("an argument the call gives wins over the preset", {
  varying <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "mplus",
                 variance_model = "varying")
  expect_identical(varying$variance_model, "varying")
  expect_identical(varying$missing, "fiml")
  settings <- get_results(varying, "defaults")
  expect_identical(settings$applied, c(FALSE, TRUE))
  # A structure named as `model` replaces the preset's variances.
  structured <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "mplus",
                    model = "VVI")
  expect_identical(structured$covariance_structure, "VVI")
  expect_identical(get_results(structured, "defaults")$applied, c(FALSE, TRUE))
  explicit_missing <- lca(student_esm, preset_items, 2, n_starts = 2, seed = 1,
                          defaults = "mplus", missing = "error")
  expect_identical(explicit_missing$missing, "error")
  expect_output(print(explicit_missing), "every argument it sets was given in the call")
  growth <- preset_growth(defaults = "mplus", variance = "varying")
  expect_identical(growth$spec$variance, "varying")
  expect_identical(growth$spec$random_covariance, "equal")
  expect_identical(get_results(growth, "defaults")$applied, c(FALSE, TRUE, TRUE))
})

test_that("the fit records the preset and prints it", {
  mplus <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "mplus")
  expect_identical(as.data.frame(get_results(mplus, "defaults")), data.frame(
    preset = "mplus", program = "Mplus 9.1", argument = c("variance_model", "missing"),
    value = c("equal", "fiml"), applied = TRUE, stringsAsFactors = FALSE))
  expect_true("defaults" %in% names(get_results(mplus, "all")))
  expect_output(print(mplus), "Defaults of Mplus 9.1 \\(`defaults = \"mplus\"`\\): variance_model")
  growth <- preset_growth(defaults = "mplus")
  expect_identical(get_results(growth, "defaults")$argument,
                   c("variance", "random_covariance", "missing"))
  expect_true("defaults" %in% names(get_results(growth, "all")))
  expect_true("defaults" %in% names(summary(growth)))
  expect_output(print(growth), "Defaults of Mplus 9.1")
  # Known classes keep the record too.
  halves <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
  known <- lpa(halves, preset_vars, 2, known_class = "half", n_starts = 2, seed = 1,
               defaults = "mplus")
  expect_identical(known$covariance_structure, "EEI")
  expect_identical(get_results(known, "defaults")$value, c("equal", "fiml"))
  expect_output(print(known), "Defaults of Mplus 9.1")
})

test_that("refits keep the preset", {
  mplus <- lpa(srl, preset_vars, 2, n_starts = 2, seed = 1, defaults = "mplus")
  again <- update(mplus, n_starts = 3)
  expect_identical(again$defaults, mplus$defaults)
  expect_identical(again$covariance_structure, "EEI")
  expect_identical(again$missing, "fiml")
  # The bootstrap, bootstrap_lrt() and sensitivity() refit from these.
  refit <- latents:::.multilpa_refit_arguments(mplus)
  structure <- latents:::.multilpa_structure_arguments("EEI")
  expect_identical(refit[names(structure)], structure)
  expect_identical(refit$missing, "fiml")
  boot <- parameter_inference(mplus, method = "bootstrap", iter = 4L, n_starts = 2L,
                              seed = 1)
  expect_setequal(boot$parameter, parameter_inference(mplus)$parameter)
  grid <- enumerate_lpa(srl, preset_vars, 1:2, n_starts = 2, seed = 1, defaults = "mplus")
  candidate <- get_candidate(grid, n_profiles = 2)
  expect_identical(candidate$defaults, mplus$defaults)
  expect_identical(candidate$covariance_structure, "EEI")
  expect_equal(candidate$log_likelihood, mplus$log_likelihood, tolerance = 1e-8)
  classes <- enumerate_lca(student_esm, preset_items, 1:2, n_starts = 2, seed = 1,
                           defaults = "mplus")
  expect_identical(get_candidate(classes, n_profiles = 2)$missing, "fiml")
  growth <- preset_growth(defaults = "mplus")
  expect_identical(update(growth, n_starts = 3)$defaults, growth$defaults)
})

test_that("an unknown or unaudited preset is refused by class", {
  expect_error(lpa(srl, preset_vars, 2, defaults = "spss"), class = "latents_bad_argument")
  expect_error(lca(student_esm, preset_items, 2, defaults = "spss"),
               class = "latents_bad_argument")
  expect_error(enumerate_lpa(srl, preset_vars, 1:2, defaults = "spss"),
               class = "latents_bad_argument")
  expect_error(preset_growth(defaults = "spss"), class = "latents_bad_argument")
  # No audited default: Mplus without random effects, Latent GOLD's growth.
  expect_error(mixture_regression(score ~ hours, study_hours, 2, defaults = "mplus"),
               class = "latents_bad_argument")
})
