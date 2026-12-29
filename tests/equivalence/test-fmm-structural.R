# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Structural factor mixtures, fmm(profile_covariates =, factor_regressions =,
# direct_effects =), and the factor scores and standardized estimates of
# factor mixtures, against Mplus 9.1.1 (fixtures/fmm-structural-mplus.json,
# written by fixtures/make-fmm-structural-mplus.R from the runs of the
# m5-structural-fmm kit), and against Latent GOLD 6.1 for m1, m2, m3 and
# ex720 (fixtures/fmm-structural-latentgold.json, written by
# fixtures/make-fmm-structural-latentgold.R; see the end of this file):
#
#   m0     mixture CFA, no covariate: factor scores, standardized estimates
#   m1     c ON x1 x2 (membership covariates)
#   m2     f ON x1 x2, y3 ON x2, c ON x1 (MIMIC, a direct effect)
#   m3     m2 with f ON x1 and y3 ON x2 free in each class
#   m2miss m2 with 12% of the indicator values missing (missing = "fiml")
#   m4     three classes, f ON x2 and c ON x1
#   ex720  User's Guide example 7.20: f2 ON f1 by class (SEM mixture)
#
# Mplus prints three decimals: an estimate or an error agrees when it is
# within 5e-4 of the printed number. The saved factor scores and class
# probabilities have ten decimals. Mplus's last class is the reference of its factor means
# and class logits; a latents fit is renumbered to it by the model's own
# reparameterization (`.fms_relabel()`), which leaves the likelihood, every
# profile's moments and the membership probabilities unchanged.

fs_fixture <- reference_fixture(file.path("fixtures", "fmm-structural-mplus.json"))
fs_models <- jsonlite::fromJSON(file.path("fixtures", "fmm-structural-mplus.json"))$models
fs_vars <- paste0("y", 1:6)
fs_mimic <- utils::read.csv(reference_data(file.path("data", "fmm-structural-mimic.csv")))
fs_missing <- utils::read.csv(reference_data(file.path("data", "fmm-structural-mimic-missing.csv")))
fs_three <- utils::read.csv(reference_data(file.path("data", "fmm-structural-three.csv")))
fs_sem <- utils::read.csv(reference_data(file.path("data", "fmm-structural-ex7.20.csv")))
fs_covers <- c("fmm()", "get_results.latents_fmm_structural()")

# One fit per model, shared by the tests below. Nine starts of the factor
# mixture and three of the structural model: every one reaches Mplus's
# log likelihood here.
fs_fits <- local({
  controls <- list(n_profiles = 2, n_starts = 9, seed = 1)
  fit <- function(data, ...) do.call(fmm, c(list(data, fs_vars), controls, list(...)))
  list(
    # fmm()'s EM stops short of the maximum in the factor scores: by 8e-5 at
    # its default tolerance, 4e-6 at 1e-12 and 3e-8 at 1e-14 (a Newton step
    # from there is within 2e-10 of Mplus's saved scores).
    m0 = fit(fs_mimic, intercepts = "equal", tol = 1e-14, max_iter = 20000),
    m1 = fit(fs_mimic, intercepts = "equal", profile_covariates = c("x1", "x2")),
    m2 = fit(fs_mimic, intercepts = "equal", profile_covariates = "x1",
             factor_regressions = "factor_1 ~ x1 + x2", direct_effects = "y3 ~ x2"),
    m3 = fit(fs_mimic, intercepts = "equal", profile_covariates = "x1",
             factor_regressions = list("factor_1 ~ x1" = "varying", "factor_1 ~ x2" = "equal"),
             direct_effects = list("y3 ~ x2" = "varying")),
    m2miss = fit(fs_missing, intercepts = "equal", profile_covariates = "x1",
                 factor_regressions = "factor_1 ~ x1 + x2", direct_effects = "y3 ~ x2",
                 missing = "fiml"),
    m4 = do.call(fmm, list(fs_three, fs_vars, n_profiles = 3, n_starts = 30, seed = 1,
                           intercepts = "equal", profile_covariates = "x1",
                           factor_regressions = "factor_1 ~ x2")),
    ex720 = fit(fs_sem, n_factors = list(f1 = fs_vars[1:3], f2 = fs_vars[4:6]),
                intercepts = "equal", factor_regressions = list("f2 ~ f1" = "varying")))
})
fs_factors <- list(m0 = c(factor_1 = "F"), m1 = c(factor_1 = "F"), m2 = c(factor_1 = "F"),
                   m3 = c(factor_1 = "F"), m2miss = c(factor_1 = "F"), m4 = c(factor_1 = "F"),
                   ex720 = c(f1 = "F1", f2 = "F2"))

# The fit as the structural engine reads it (a view of the `multilpa` fit of
# m0), renumbered so that its first profile is Mplus's last class: the
# profiles are paired by their posterior probabilities on the saved rows.
fs_aligned <- function(model, saved = fs_models[[model]]$scores) {
  fit <- fs_fits[[model]]
  structural <- inherits(fit, "latents_fmm_structural")
  engine <- if (structural) fit else latents:::.fms_view(fit)
  # Mplus's MLR sandwich has no finite-sample factor. The tables of a plain
  # fmm() fit carry n / (n - 1), as its other robust errors do
  # (parameter_inference()); the comparison with Mplus is of the sandwich
  # without it, which is that table's error times sqrt((n - 1) / n).
  if (!structural) engine$finite_sample <- FALSE
  posterior <- latents:::.fms_evaluate(engine$coefficients, engine$spec, engine$frame,
                                       gradient = FALSE)$posterior
  mplus <- as.matrix(saved[grep("^(CPROB|Cluster#)", names(saved))])
  paired <- max.col(stats::cor(mplus, posterior[seq_len(nrow(mplus)), ]))
  latents:::.fms_relabel(engine, rev(paired))
}

# Mplus's printed rows of a renumbered fit: profile i is Mplus's class
# K + 1 - i; the class logit is Mplus's with the sign of the other reference.
fs_rows <- function(model, section) {
  engine <- fs_aligned(model)
  spec <- engine$spec
  name <- function(x) {
    mapped <- fs_factors[[model]][x]
    toupper(ifelse(is.na(mapped), x, mapped))
  }
  predicted <- unique(spec$regressions$outcome)
  if (identical(section, "unstandardized")) {
    layout <- latents:::.fms_layout(spec)
    wald <- latents:::.fms_wald(function(theta) latents:::.fms_values(theta, spec), engine,
                                latents:::.fms_covariance(engine, "robust"), 0.95, layout$free)
    table <- data.frame(profile = layout$profile, table = layout$table,
                        outcome = layout$first, term = layout$second,
                        estimate = wald$estimate, se = wald$standard_error)
  } else {
    found <- latents:::.fms_standardized_table(engine, 0.95, "robust")
    found <- found[found$standardization == section, ]
    table <- data.frame(
      profile = found$profile,
      table = c(intercept = "intercepts", loading = "loadings",
                unique_variance = "unique_variances", factor_mean = "factor_means",
                factor_covariance = "factor_covariances",
                factor_regression = "factor_regressions",
                direct_effect = "direct_effects")[found$parameter],
      outcome = found$outcome, term = found$term, estimate = found$estimate,
      se = found$standard_error)
  }
  table <- table[table$table != "membership", ]
  is_predicted <- table$outcome %in% predicted
  header <- ifelse(
    table$table == "loadings", paste0(name(table$term), ".BY"), ifelse(
    table$table %in% c("factor_regressions", "direct_effects"),
    paste0(name(table$outcome), ".ON"), ifelse(
    table$table == "intercepts", "Intercepts", ifelse(
    table$table == "unique_variances", "Residual.Variances", ifelse(
    table$table == "factor_means", ifelse(is_predicted, "Intercepts", "Means"),
    ifelse(is_predicted, "Residual.Variances", "Variances"))))))
  row_name <- ifelse(table$table %in% c("factor_regressions", "direct_effects"),
                     name(table$term), name(table$outcome))
  rows <- data.frame(class = as.character(spec$k + 1L - table$profile), header = header,
                     name = row_name, estimate = table$estimate, se = table$se,
                     stringsAsFactors = FALSE)
  if (!identical(section, "unstandardized")) return(rows)
  # Mplus's logit of class j against its last class, which is profile 1 here:
  # the difference of latents' logits of profile K + 1 - j and profile 1
  # (latents' own reference is its last profile).
  terms <- c("(Intercept)", spec$membership)
  classes <- seq_len(spec$k - 1L)
  logits <- latents:::.fms_wald(function(theta) {
    logit <- latents:::.fms_unpack(theta, spec)$logit
    as.vector(t(logit[spec$k + 1L - classes, , drop = FALSE] -
                  logit[rep(1L, length(classes)), , drop = FALSE]))
  }, engine, latents:::.fms_covariance(engine, "robust"), 0.95)
  rbind(rows, data.frame(
    class = "Categorical.Latent.Variables",
    header = rep(c(if (length(spec$membership) > 0L) "Intercepts" else "Means",
                   rep("ON", length(spec$membership))), times = length(classes)),
    name = rep(toupper(terms), times = length(classes)),
    estimate = logits$estimate, se = logits$standard_error,
    stringsAsFactors = FALSE) |>
      within({
        mplus_class <- rep(classes, each = length(terms))
        header <- ifelse(header == "ON", sprintf("C#%d.ON", mplus_class), header)
        name <- ifelse(name == "(INTERCEPT)", sprintf("C#%d", mplus_class), name)
        rm(mplus_class)
      }))
}

# The free printed rows of a section beside latents' values.
fs_compare <- function(model, section) {
  printed <- fs_models[[model]]$parameters
  printed <- printed[printed$section == section & !printed$fixed, ]
  ours <- fs_rows(model, section)
  key <- function(rows) paste(rows$class, rows$header, rows$name, sep = " | ")
  at <- match(key(printed), key(ours))
  stopifnot("every free Mplus row has a latents value" = !anyNA(at))
  list(key = key(printed), mplus = printed, latents = ours[at, ])
}

test_that("fit statistics of the structural factor mixtures are Mplus's", {
  for (model in names(fs_fits)) {
    fit <- fs_fits[[model]]
    printed <- fs_models[[model]]$fit
    covers <- if (identical(model, "m0")) c("fmm()", "logLik.multilpa()") else
      c("fmm()", "logLik.latents_fmm_structural()")
    expect_reference(as.numeric(logLik(fit)), printed$log_likelihood, reference = "Mplus",
                     covers = covers, tolerance = 5e-4,
                     quantity = sprintf("log likelihood, %s", model))
    expect_reference(attr(logLik(fit), "df"), printed$n_parameters, reference = "Mplus",
                     covers = covers, tolerance = 0,
                     quantity = sprintf("number of free parameters, %s", model))
  }
})

test_that("estimates and MLR errors of the structural factor mixtures are Mplus's", {
  for (model in setdiff(names(fs_fits), "m0")) {
    rows <- fs_compare(model, "unstandardized")
    expect_reference(rows$latents$estimate, rows$mplus$estimate, reference = "Mplus",
                     covers = fs_covers, tolerance = 5e-4, key = rows$key,
                     quantity = sprintf("estimates, %s", model))
    expect_reference(rows$latents$se, rows$mplus$se, reference = "Mplus",
                     covers = fs_covers, tolerance = 5e-4, key = rows$key,
                     quantity = sprintf("robust (MLR) standard errors, %s", model))
  }
})

test_that("standardized estimates and their errors are Mplus's", {
  for (model in names(fs_fits)) {
    covers <- if (identical(model, "m0")) c("fmm()", "get_results.multilpa()") else fs_covers
    for (section in c("stdyx", "stdy", "std")) {
      rows <- fs_compare(model, section)
      expect_reference(rows$latents$estimate, rows$mplus$estimate, reference = "Mplus",
                       covers = covers, tolerance = 5e-4, key = rows$key,
                       quantity = sprintf("%s standardized estimates, %s", section, model))
      expect_reference(rows$latents$se, rows$mplus$se, reference = "Mplus",
                       covers = covers, tolerance = 5e-4, key = rows$key,
                       quantity = sprintf("%s standardized errors (MLR, delta method), %s",
                                          section, model))
    }
  }
})

test_that("R-square by class is Mplus's", {
  for (model in names(fs_fits)) {
    covers <- if (identical(model, "m0")) c("fmm()", "get_results.multilpa()") else fs_covers
    engine <- fs_aligned(model)
    ours <- latents:::.fms_standardized_table(engine, 0.95, "robust", r_squared = TRUE)
    printed <- fs_models[[model]]$r_squared
    mapped <- fs_factors[[model]][ours$variable]
    variable <- toupper(ifelse(is.na(mapped), ours$variable, mapped))
    key <- paste(printed$class, printed$variable)
    at <- match(key, paste(engine$spec$k + 1L - ours$profile, variable))
    expect_reference(ours$r_squared[at], printed$estimate, reference = "Mplus",
                     covers = covers, tolerance = 5e-4, key = key,
                     quantity = sprintf("R-square, %s", model))
    expect_reference(ours$standard_error[at], printed$se, reference = "Mplus",
                     covers = covers, tolerance = 5e-4, key = key,
                     quantity = sprintf("errors of R-square, %s", model))
  }
})

test_that("factor scores are Mplus's saved FSCORES", {
  for (model in names(fs_fits)) {
    covers <- if (identical(model, "m0")) c("fmm()", "get_results.multilpa()") else fs_covers
    saved <- fs_models[[model]]$scores
    rows <- seq_len(nrow(saved))
    # The origin of a factor is its mean in the reference class, so the
    # scores are read from the fit renumbered to Mplus's reference.
    scores <- latents:::.fms_score_table(fs_aligned(model), combined = TRUE)
    for (factor in names(fs_factors[[model]])) {
      ours <- scores[scores$factor == factor & scores$row %in% rows, ]
      mplus_name <- fs_factors[[model]][[factor]]
      # The data have six decimals and both programs stop within 1e-8 of the
      # maximum: 1e-6 absolute, fixed before the first run.
      expect_reference(ours$score, saved[[mplus_name]], reference = "Mplus",
                       covers = covers, tolerance = 1e-6,
                       quantity = sprintf("factor score %s (posterior-weighted over classes), %s",
                                          mplus_name, model))
      expect_reference(ours$profile_score, saved[[paste0("C_", mplus_name)]],
                       reference = "Mplus", covers = covers, tolerance = 1e-6,
                       quantity = sprintf("factor score %s in the most likely class, %s",
                                          mplus_name, model))
    }
  }
})

# ---------------------------------------------------------------------------
# Latent GOLD 6.1: the same models on the same data, from its own search
# (100 start sets), with its last class as the reference. Its listing has
# four decimals (an estimate or an error agrees within 5e-5), its written log
# likelihood full precision and its classification file six significant
# digits.

fs_lg_fixture <- reference_fixture(file.path("fixtures", "fmm-structural-latentgold.json"))
fs_lg <- jsonlite::fromJSON(file.path("fixtures", "fmm-structural-latentgold.json"),
                            simplifyVector = TRUE)$models
fs_lg_factors <- list(m1 = c(factor_1 = "F1"), m2 = c(factor_1 = "F1"), m3 = c(factor_1 = "F1"),
                      ex720 = c(f1 = "F1", f2 = "F2"))

# latents' free parameters under Latent GOLD's terms, the fit renumbered so
# that its first profile is Latent GOLD's last class.
fs_lg_rows <- function(model, vcov_type) {
  engine <- fs_aligned(model, fs_lg[[model]]$scores)
  spec <- engine$spec
  stopifnot("the logit contrast below is that of two classes" = spec$k == 2L)
  layout <- latents:::.fms_layout(spec)
  wald <- latents:::.fms_wald(function(theta) latents:::.fms_values(theta, spec), engine,
                              latents:::.fms_covariance(engine, vcov_type), 0.95, layout$free)
  name <- function(x) {
    mapped <- fs_lg_factors[[model]][x]
    unname(ifelse(is.na(mapped), x, mapped))
  }
  membership <- layout$table == "membership"
  key <- with(layout, ifelse(
    table == "intercepts", paste(first, "<- 1"), ifelse(
    table == "loadings", paste(first, "<-", name(second)), ifelse(
    table %in% c("unique_variances", "factor_covariances"), paste("variance", name(first)),
    ifelse(table == "factor_means", paste(name(first), "<- Cluster"), ifelse(
    table == "membership", paste("Cluster <-", ifelse(second == "(Intercept)", "1", second)),
    paste(name(first), "<-", name(second))))))))
  # latents' logit is of profile 1 (Latent GOLD's class 2) against profile 2:
  # Latent GOLD's logit of class 1 against class 2 with the other sign.
  data.frame(key = key, class = ifelse(membership, 1L, spec$k + 1L - layout$profile),
             estimate = ifelse(membership, -1, 1) * wald$estimate, se = wald$standard_error,
             stringsAsFactors = FALSE)[layout$free & !(layout$table == "factor_covariances" &
                                                         layout$first != layout$second), ]
}

# Latent GOLD's rows beside latents' values: a term without a class is
# matched in any class (one coordinate).
fs_lg_compare <- function(model, vcov_type) {
  printed <- fs_lg[[model]]$parameters
  ours <- fs_lg_rows(model, vcov_type)
  at <- vapply(seq_len(nrow(printed)), function(row) {
    found <- which(ours$key == printed$key[row] &
                     (is.na(printed$class[row]) | ours$class == printed$class[row]))
    if (length(found)) found[[1L]] else NA_integer_
  }, integer(1))
  stopifnot("every Latent GOLD row has a latents value" = !anyNA(at))
  list(key = paste(printed$key, ifelse(is.na(printed$class), "", printed$class)),
       latentgold = printed, latents = ours[at, ])
}

# Latent GOLD's class effect on a factor that is regressed on another factor
# (ex720's `F2 <- Cluster + F1 | Cluster`) is not the intercept of that
# regression, which is what latents and Mplus report: it is the intercept
# minus the class mean of the predicting factor, compared as that below.
fs_lg_other <- "F2 <- Cluster 1"
fs_lg_reason <- paste(
  "Latent GOLD's class effect on a factor regressed on another factor is the intercept of",
  "the regression minus the class mean of the predicting factor; the model is the same",
  "(log likelihood and the other 22 parameters agree). Mplus prints the intercept, which",
  "is latents' value.")

test_that("the structural factor mixtures have Latent GOLD's maximum and estimates", {
  for (model in names(fs_lg)) {
    fit <- fs_fits[[model]]
    expect_reference(as.numeric(logLik(fit)), fs_lg[[model]]$log_likelihood,
                     reference = "Latent GOLD",
                     covers = c("fmm()", "logLik.latents_fmm_structural()"), tolerance = 1e-6,
                     quantity = sprintf("log likelihood, %s", model))
    expect_reference(attr(logLik(fit), "df"), fs_lg[[model]]$n_parameters,
                     reference = "Latent GOLD",
                     covers = c("fmm()", "logLik.latents_fmm_structural()"), tolerance = 0,
                     quantity = sprintf("number of free parameters, %s", model))
    rows <- fs_lg_compare(model, "observed")
    same <- rows$key != fs_lg_other
    expect_reference(rows$latents$estimate[same], rows$latentgold$estimate[same],
                     reference = "Latent GOLD", covers = fs_covers, tolerance = 5e-5,
                     key = rows$key[same], quantity = sprintf("estimates, %s", model))
  }
})

test_that("standard errors of the structural factor mixtures are Latent GOLD's", {
  for (model in names(fs_lg)) {
    rows <- fs_lg_compare(model, "observed")
    same <- rows$key != fs_lg_other
    # Latent GOLD differences its gradient for these errors.
    expect_reference(rows$latents$se[same], rows$latentgold$se_numerical[same],
                     reference = "Latent GOLD", covers = fs_covers, tolerance = 5e-5,
                     key = rows$key[same],
                     quantity = sprintf("standard errors (observed information), %s", model))
  }
})

test_that("Latent GOLD's class effect on a regressed factor is another parameter", {
  rows <- fs_lg_compare("ex720", "observed")
  other <- rows$key == fs_lg_other
  expect_known_difference(rows$latents$estimate[other], rows$latentgold$estimate[other],
                          reference = "Latent GOLD", covers = fs_covers, tolerance = 5e-5,
                          key = rows$key[other], reason = fs_lg_reason,
                          agrees_with = "the intercept of f2 minus the class mean of f1",
                          quantity = "intercept of the regressed factor, ex720")
  # The same fit under Latent GOLD's definition: profile 2 of the renumbered
  # fit is Latent GOLD's class 1.
  engine <- fs_aligned("ex720", fs_lg$ex720$scores)
  contrast <- latents:::.fms_wald(function(theta) {
    alpha <- latents:::.fms_unpack(theta, engine$spec)$profiles[[2L]]$alpha
    alpha[[2L]] - alpha[[1L]]
  }, engine, latents:::.fms_covariance(engine, "observed"), 0.95)
  expect_reference(c(contrast$estimate, contrast$standard_error),
                   c(rows$latentgold$estimate[other], rows$latentgold$se_numerical[other]),
                   reference = "Latent GOLD", covers = fs_covers, tolerance = 5e-5,
                   key = c("estimate", "standard error"),
                   quantity = "intercept of f2 minus the class mean of f1, ex720")
})

# Latent GOLD's saved score of a factor is the posterior mean of the factor
# where no effect on a factor differs between the classes (m1, m2, and f1 of
# ex720). With a class-specific regression of the factor it is another
# quantity, which differs from the posterior mean by a function of the class
# probability and the predictor alone: on the 200 stored rows,
#   m3     0.9257 P(class 1) - 0.4706 x1 + 0.0155 P(class 1) x1
#          (0.4706 and 0.4706 - 0.4551 are the class slopes of x1)
#   ex720  1.3153 P(class 1) for f2 (= -(1 + 0.3941) x -0.9435, the slope
#          and the class mean of f1 in class 1)
# each with R-squared above 1 - 1e-10 (equivalence/m5-structural-fmm/
# README.md). Mplus's saved scores are the posterior means (compared above).
fs_lg_score_reason <- paste(
  "Latent GOLD's saved score of a factor with a class-specific regression is not the",
  "posterior mean of the factor: it differs from it by a function of the class",
  "probability and the predictor alone (R-squared above 1 - 1e-10 on the stored rows).",
  "Mplus's saved score is the posterior mean, which is latents' value.")
fs_lg_score_other <- list(m3 = "factor_1", ex720 = "f2")

test_that("posterior-weighted factor scores are Latent GOLD's", {
  for (model in names(fs_lg)) {
    saved <- fs_lg[[model]]$scores
    engine <- fs_aligned(model, saved)
    scores <- latents:::.fms_score_table(engine, combined = TRUE)
    for (factor in names(fs_lg_factors[[model]])) {
      ours <- scores[scores$factor == factor & scores$row %in% saved$id, ]
      name <- fs_lg_factors[[model]][[factor]]
      quantity <- sprintf("factor score %s (posterior mean), %s", name, model)
      if (identical(fs_lg_score_other[[model]], factor)) {
        expect_known_difference(ours$score, saved[[name]], reference = "Latent GOLD",
                                covers = fs_covers, tolerance = 5e-5,
                                reason = fs_lg_score_reason, quantity = quantity)
      } else {
        # Six significant digits of scores below 10 in absolute value.
        expect_reference(ours$score, saved[[name]], reference = "Latent GOLD",
                         covers = fs_covers, tolerance = 5e-5, quantity = quantity)
      }
    }
  }
})

# The public accessors on the rows that do not depend on the numbering of the
# profiles (m2's loadings and its effects of covariates, equal across the
# classes): coef() and vcov() hold them as coordinates, as.data.frame() as
# rows of the coefficient table.
# Rows of model m2 that both programs report, by latents' coefficient names.
fs_coordinates <- c(sprintf("loading[shared,y%d,factor_1]", 2:6),
                    "factor_regression[shared,factor_1,x1]",
                    "factor_regression[shared,factor_1,x2]", "direct_effect[shared,y3,x2]")

test_that("coef() and vcov() carry Mplus's estimates and errors", {
  fit <- fs_fits$m2
  mplus <- fs_models$m2$parameters
  mplus <- mplus[mplus$section == "unstandardized" & mplus$class == "1", ]
  mplus_key <- c(paste("F.BY", paste0("Y", 2:6)), "F.ON X1", "F.ON X2", "Y3.ON X2")
  mplus <- mplus[match(mplus_key, paste(mplus$header, mplus$name)), ]
  stopifnot("every row is in the reference" = !anyNA(mplus$estimate))
  expect_reference(unname(coef(fit)[fs_coordinates]), mplus$estimate, reference = "Mplus",
                   covers = c("fmm()", "coef.latents_fmm_structural()"), tolerance = 5e-4,
                   key = mplus_key, quantity = "coef(): loadings and covariate effects, m2")
  expect_reference(unname(sqrt(diag(vcov(fit, type = "robust")))[fs_coordinates]), mplus$se,
                   reference = "Mplus",
                   covers = c("fmm()", "vcov.latents_fmm_structural()"), tolerance = 5e-4,
                   key = mplus_key,
                   quantity = "vcov(type = \"robust\"): MLR errors of the same rows, m2")
})

test_that("vcov() and as.data.frame() carry Latent GOLD's estimates and errors", {
  fit <- fs_fits$m2
  latentgold <- fs_lg$m2$parameters
  latentgold_key <- c(paste0("y", 2:6, " <- F1"), "F1 <- x1", "F1 <- x2", "y3 <- x2")
  latentgold <- latentgold[match(latentgold_key, latentgold$key), ]
  stopifnot("every row is in the reference" = !anyNA(latentgold$estimate))
  expect_reference(unname(sqrt(diag(vcov(fit)))[fs_coordinates]), latentgold$se_numerical,
                   reference = "Latent GOLD",
                   covers = c("fmm()", "vcov.latents_fmm_structural()"), tolerance = 5e-5,
                   key = latentgold_key,
                   quantity = "vcov(): errors from the observed information, m2")
  table <- as.data.frame(fit)
  rows <- table[table$parameter %in% c("loading", "factor_regression", "direct_effect"), ]
  expect_reference(rows$estimate, latentgold$estimate, reference = "Latent GOLD",
                   covers = c("fmm()", "as.data.frame.latents_fmm_structural()"),
                   tolerance = 5e-5, key = latentgold_key,
                   quantity = "as.data.frame(): estimates of the same rows, m2")
  expect_reference(rows$standard_error, latentgold$se_numerical, reference = "Latent GOLD",
                   covers = c("fmm()", "as.data.frame.latents_fmm_structural()"),
                   tolerance = 5e-5, key = latentgold_key,
                   quantity = "as.data.frame(): standard errors of the same rows, m2")
})

# ---------------------------------------------------------------------------
# lavaan: with one profile the model is a single-group structural equation
# model. Two of them, fitted by lavaan::sem() with the covariates fixed
# (`fixed.x = TRUE`, the likelihood of the indicators given the covariates):
#
#   mimic  one factor of y1-y6, f ON x1 x2, y3 ON x2 (the kit's MIMIC data)
#   sem    f1 BY y1-y3, f2 BY y4-y6, f2 ON f1 (the data of example 7.20)
#
# Two optimizers, each stopped by its own criterion: an estimate, an error or
# a score agrees within 1e-4, the log likelihood within 1e-6 (fixed before
# the first run).

fs_single <- local({
  list(
    mimic = list(
      fit = fmm(fs_mimic, fs_vars, n_profiles = 1, n_starts = 1, seed = 1,
                intercepts = "equal", factor_regressions = "factor_1 ~ x1 + x2",
                direct_effects = "y3 ~ x2"),
      data = fs_mimic, factors = c(factor_1 = "f"),
      model = "f =~ y1 + y2 + y3 + y4 + y5 + y6\n f ~ x1 + x2\n y3 ~ x2"),
    sem = list(
      fit = fmm(fs_sem, fs_vars, n_profiles = 1, n_starts = 1, seed = 1,
                n_factors = list(f1 = fs_vars[1:3], f2 = fs_vars[4:6]), intercepts = "equal",
                factor_regressions = "f2 ~ f1"),
      data = fs_sem, factors = c(f1 = "f1", f2 = "f2"),
      model = "f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6\n f2 ~ f1"))
})

# latents' coefficient rows under lavaan's lhs, op and rhs.
fs_lavaan_rows <- function(case, vcov_type) {
  table <- get_results(case$fit, "coefficients", vcov_type = vcov_type)
  name <- function(x) {
    mapped <- case$factors[x]
    unname(ifelse(is.na(mapped), x, mapped))
  }
  first <- name(sub(":.*$", "", table$term))
  second <- name(sub("^.*:", "", table$term))
  key <- ifelse(
    table$parameter == "intercept", paste(first, "~1"), ifelse(
    table$parameter == "loading", paste(second, "=~", first), ifelse(
    table$parameter %in% c("unique_variance", "factor_covariance"), paste(first, "~~", second),
    paste(first, "~", second))))
  data.frame(key = key, estimate = table$estimate, se = table$standard_error,
             stringsAsFactors = FALSE)
}
fs_lavaan_fit <- function(case, estimator) {
  lavaan::sem(case$model, case$data, meanstructure = TRUE, fixed.x = TRUE,
              estimator = estimator, information = "observed")
}
fs_lavaan_covers <- c("fmm()", "get_results.latents_fmm_structural()")

test_that("one profile with regressions is lavaan's structural equation model", {
  skip_without_reference("lavaan")
  for (name in names(fs_single)) {
    case <- fs_single[[name]]
    expect_true(case$fit$converged)
    for (estimator in c("ML", "MLR")) {
      reference <- fs_lavaan_fit(case, estimator)
      printed <- lavaan::parameterEstimates(reference)
      printed <- printed[printed$se > 0, ]
      printed_key <- ifelse(printed$op == "~1", paste(printed$lhs, "~1"),
                            paste(printed$lhs, printed$op, printed$rhs))
      vcov_type <- if (identical(estimator, "ML")) "observed" else "robust"
      ours <- fs_lavaan_rows(case, vcov_type)
      at <- match(printed_key, ours$key)
      stopifnot("every free lavaan row has a latents value" = !anyNA(at),
                "and the reverse" = nrow(ours) == length(at))
      if (identical(estimator, "ML")) {
        expect_reference(as.numeric(logLik(case$fit)),
                         unname(lavaan::fitMeasures(reference, "logl")),
                         reference = "lavaan", authority = "open-source",
                         covers = c("fmm()", "logLik.latents_fmm_structural()"),
                         tolerance = 1e-6, quantity = sprintf("log likelihood, one profile, %s", name))
        expect_reference(ours$estimate[at], printed$est, reference = "lavaan",
                         authority = "open-source", covers = fs_lavaan_covers,
                         tolerance = 1e-4, key = printed_key,
                         quantity = sprintf("estimates, one profile, %s", name))
      }
      expect_reference(ours$se[at], printed$se, reference = "lavaan",
                       authority = "open-source", covers = fs_lavaan_covers,
                       tolerance = 1e-4, key = printed_key,
                       quantity = sprintf("%s standard errors, one profile, %s", vcov_type, name))
    }
  }
})

test_that("standardized estimates, R-square and factor scores of one profile are lavaan's", {
  skip_without_reference("lavaan")
  for (name in names(fs_single)) {
    case <- fs_single[[name]]
    reference <- fs_lavaan_fit(case, "ML")
    mapped <- function(x) {
      found <- case$factors[x]
      unname(ifelse(is.na(found), x, found))
    }
    ours <- get_results(case$fit, "standardized")
    ours$key <- with(ours, ifelse(
      parameter == "intercept", paste(outcome, "~1"), ifelse(
      parameter == "loading", paste(mapped(term), "=~", outcome), ifelse(
      parameter == "unique_variance", paste(outcome, "~~", outcome), ifelse(
      parameter == "factor_covariance", paste(mapped(outcome), "~~", mapped(term)),
      paste(mapped(outcome), "~", mapped(term)))))))
    kinds <- c(stdyx = "std.all", stdy = "std.nox", std = "std.lv")
    for (kind in names(kinds)) {
      # Without a covariate lavaan's std.nox is its std.all (and it says so
      # in a warning when asked for the former).
      type <- if (identical(name, "sem") && identical(kind, "stdy")) "std.all" else kinds[[kind]]
      printed <- lavaan::standardizedSolution(reference, type = type)
      printed <- printed[!(printed$lhs %in% c("x1", "x2")) &
                           !(printed$op == "~1" & printed$lhs %in% case$factors), ]
      printed_key <- ifelse(printed$op == "~1", paste(printed$lhs, "~1"),
                            paste(printed$lhs, printed$op, printed$rhs))
      mine <- ours[ours$standardization == kind, ]
      at <- match(printed_key, mine$key)
      stopifnot("every lavaan row has a latents value" = !anyNA(at))
      expect_reference(mine$estimate[at], printed$est.std, reference = "lavaan",
                       authority = "open-source", covers = fs_lavaan_covers,
                       tolerance = 1e-4, key = printed_key,
                       quantity = sprintf("%s standardized estimates, one profile, %s", kind, name))
      if (identical(name, "sem")) {
        # No covariate: the delta-method errors have one definition. A
        # standardized constant (a variance of one) has no error here and an
        # error of zero in lavaan.
        constant <- is.na(mine$standard_error[at])
        expect_equal(printed$se[constant], rep(0, sum(constant)))
        expect_reference(mine$standard_error[at][!constant], printed$se[!constant],
                         reference = "lavaan",
                         authority = "open-source", covers = fs_lavaan_covers,
                         tolerance = 1e-4, key = printed_key[!constant],
                         quantity = sprintf("%s standardized errors, one profile, %s", kind, name))
      }
    }
    explained <- lavaan::lavInspect(reference, "rsquare")
    r_squared <- get_results(case$fit, "r_squared")
    expect_reference(r_squared$r_squared[match(names(explained), mapped(r_squared$variable))],
                     unname(explained), reference = "lavaan", authority = "open-source",
                     covers = fs_lavaan_covers, tolerance = 1e-4, key = names(explained),
                     quantity = sprintf("R-square, one profile, %s", name))
    predicted <- lavaan::lavPredict(reference, method = "regression")
    scores <- get_results(case$fit, "factor_scores")
    for (factor in names(case$factors)) {
      expect_reference(scores$score[scores$factor == factor],
                       unname(predicted[, case$factors[[factor]]]), reference = "lavaan",
                       authority = "open-source", covers = fs_lavaan_covers, tolerance = 1e-4,
                       quantity = sprintf("factor score %s (regression method), one profile, %s",
                                          factor, name))
    }
  }
})

# The output Muthen & Muthen post with the User's Guide for example 7.20
# (Mplus 8, default starts and convergence; fixtures/fmm-structural-mplus-ug.json,
# written by fixtures/make-fmm-structural-ug.R). Its classes are in the order
# of the Mplus 9.1.1 run above, so the rows of `fs_rows()` are the posted
# ones. Three printed decimals and Mplus's default convergence: 6e-4 on the
# log likelihood, the estimates and the errors (as for ex7.17 and ex7.26 in
# test-fmm.R), 1e-3 on AIC and BIC, 5e-6 on the class proportions (five
# decimals).
test_that("fmm() reproduces the posted User's Guide output of example 7.20", {
  posted <- reference_fixture(file.path("fixtures", "fmm-structural-mplus-ug.json"))
  published <- "published: Mplus User's Guide (8th ed.) example 7.20, posted output (Mplus 8)"
  fit <- fs_fits$ex720
  likelihood <- c("fmm()", "logLik.latents_fmm_structural()")
  expect_reference(as.numeric(logLik(fit)), posted$fit$log_likelihood, reference = published,
                   covers = likelihood, tolerance = 6e-4,
                   quantity = "log likelihood, posted ex7.20")
  expect_reference(attr(logLik(fit), "df"), posted$fit$n_parameters, reference = published,
                   covers = likelihood, tolerance = 0,
                   quantity = "number of free parameters, posted ex7.20")
  expect_reference(c(stats::AIC(fit), stats::BIC(fit)), c(posted$fit$aic, posted$fit$bic),
                   reference = published, covers = likelihood, tolerance = 1e-3,
                   key = c("AIC", "BIC"), quantity = "AIC and BIC, posted ex7.20")
  # Profile i of the renumbered fit is Mplus's class K + 1 - i.
  engine <- fs_aligned("ex720")
  posterior <- latents:::.fms_evaluate(engine$coefficients, engine$spec, engine$frame,
                                       gradient = FALSE)$posterior
  expect_reference(rev(colMeans(posterior)), posted$class_proportions$proportion,
                   reference = published, covers = fs_covers, tolerance = 5e-6,
                   key = paste("class", posted$class_proportions$class),
                   quantity = "class proportions of the estimated model, posted ex7.20")
  printed <- posted$parameters[!posted$parameters$fixed, ]
  ours <- fs_rows("ex720", "unstandardized")
  key <- function(rows) paste(rows$class, rows$header, rows$name, sep = " | ")
  at <- match(key(printed), key(ours))
  stopifnot("every free posted row has a latents value" = !anyNA(at))
  expect_reference(ours$estimate[at], printed$estimate, reference = published,
                   covers = fs_covers, tolerance = 6e-4, key = key(printed),
                   quantity = "estimates, posted ex7.20")
  expect_reference(ours$se[at], printed$se, reference = published, covers = fs_covers,
                   tolerance = 6e-4, key = key(printed),
                   quantity = "robust (MLR) standard errors, posted ex7.20")
})

# ---------------------------------------------------------------------------
# summary(), the tables of a summary and nobs() on the same fits. The fit
# statistics do not depend on the numbering of the profiles; of the tables,
# the rows that do not are compared (the loadings, equal across the classes
# in every model, and m2's effects of covariates), and the class proportions
# in increasing order. Mplus's count of observations is read from its
# criteria: BIC - AIC = p (log n - 2), which the three printed decimals fix
# within n 0.001 / p (under a tenth of an observation here).

fs_structural <- setdiff(names(fs_fits), "m0")

test_that("summary() carries Mplus's fit statistics", {
  covers <- c("fmm()", "summary.latents_fmm_structural()")
  for (model in fs_structural) {
    summarised <- summary(fs_fits[[model]], vcov_type = "robust")
    expect_s3_class(summarised, "summary_latents_fmm_structural")
    printed <- fs_models[[model]]$fit
    expect_reference(summarised$log_likelihood, printed$log_likelihood, reference = "Mplus",
                     covers = covers, tolerance = 5e-4,
                     quantity = sprintf("log likelihood in summary(), %s", model))
    expect_reference(c(summarised$aic, summarised$bic), c(printed$aic, printed$bic),
                     reference = "Mplus", covers = covers, tolerance = 1e-3,
                     key = c("AIC", "BIC"), quantity = sprintf("AIC and BIC in summary(), %s", model))
    expect_reference(summarised$n_parameters, printed$n_parameters, reference = "Mplus",
                     covers = covers, tolerance = 0,
                     quantity = sprintf("number of free parameters in summary(), %s", model))
    expect_reference(summarised$n_observations,
                     exp((printed$bic - printed$aic) / printed$n_parameters + 2),
                     reference = "Mplus", covers = covers, tolerance = 0.5,
                     quantity = sprintf("observations in summary() against the count implied by Mplus's AIC and BIC, %s", model))
  }
})

test_that("the tables of a summary carry Mplus's rows", {
  covers <- c("fmm()", "get_results.summary_latents_fmm_structural()")
  for (model in fs_structural) {
    summarised <- summary(fs_fits[[model]], vcov_type = "robust")
    mplus <- fs_models[[model]]$parameters
    mplus <- mplus[mplus$section == "unstandardized" & mplus$class == "1" & !mplus$fixed &
                     grepl("\\.BY$", mplus$header), ]
    loadings <- get_results(summarised, "loadings")
    loadings <- loadings[loadings$profile == 1L, ]
    ours <- loadings[match(paste(mplus$header, mplus$name),
                           paste0(toupper(fs_factors[[model]][loadings$factor]), ".BY ",
                                  toupper(loadings$indicator))), ]
    stopifnot("every free Mplus loading has a row of the table" = !anyNA(ours$loading))
    key <- paste(mplus$header, mplus$name)
    expect_reference(ours$loading, mplus$estimate, reference = "Mplus", covers = covers,
                     tolerance = 5e-4, key = key,
                     quantity = sprintf("loadings in the summary's table, %s", model))
    expect_reference(ours$standard_error, mplus$se, reference = "Mplus", covers = covers,
                     tolerance = 5e-4, key = key,
                     quantity = sprintf("robust (MLR) errors of the loadings in the summary's table, %s", model))
  }
  # m2 and m2miss: f ON x1 x2 and y3 ON x2, equal across the classes.
  for (model in c("m2", "m2miss")) {
    summarised <- summary(fs_fits[[model]], vcov_type = "robust")
    mplus <- fs_models[[model]]$parameters
    mplus <- mplus[mplus$section == "unstandardized" & mplus$class == "1", ]
    mplus_key <- c("F.ON X1", "F.ON X2", "Y3.ON X2")
    mplus <- mplus[match(mplus_key, paste(mplus$header, mplus$name)), ]
    regressions <- get_results(summarised, "factor_regressions")
    regressions <- regressions[regressions$profile == 1L, ]
    direct <- get_results(summarised, "direct_effects")
    direct <- direct[direct$profile == 1L, ]
    expect_identical(c(regressions$predictor, direct$covariate), c("x1", "x2", "x2"))
    expect_reference(c(regressions$estimate, direct$estimate), mplus$estimate,
                     reference = "Mplus", covers = covers, tolerance = 5e-4, key = mplus_key,
                     quantity = sprintf("effects of covariates in the summary's tables, %s", model))
    expect_reference(c(regressions$standard_error, direct$standard_error), mplus$se,
                     reference = "Mplus", covers = covers, tolerance = 5e-4, key = mplus_key,
                     quantity = sprintf("robust (MLR) errors of the effects of covariates in the summary's tables, %s", model))
  }
})

test_that("as.data.frame() of a summary carries Mplus's and Latent GOLD's rows", {
  covers <- c("fmm()", "as.data.frame.summary_latents_fmm_structural()")
  fit <- fs_fits$m2
  pick <- function(table) {
    table[table$parameter %in% c("loading", "factor_regression", "direct_effect"), ]
  }
  mplus <- fs_models$m2$parameters
  mplus <- mplus[mplus$section == "unstandardized" & mplus$class == "1", ]
  mplus_key <- c(paste("F.BY", paste0("Y", 2:6)), "F.ON X1", "F.ON X2", "Y3.ON X2")
  mplus <- mplus[match(mplus_key, paste(mplus$header, mplus$name)), ]
  robust <- pick(as.data.frame(summary(fit, vcov_type = "robust")))
  expect_reference(robust$estimate, mplus$estimate, reference = "Mplus", covers = covers,
                   tolerance = 5e-4, key = mplus_key,
                   quantity = "as.data.frame(summary()): loadings and covariate effects, m2")
  expect_reference(robust$standard_error, mplus$se, reference = "Mplus", covers = covers,
                   tolerance = 5e-4, key = mplus_key,
                   quantity = "as.data.frame(summary(vcov_type = \"robust\")): MLR errors of the same rows, m2")
  latentgold <- fs_lg$m2$parameters
  latentgold_key <- c(paste0("y", 2:6, " <- F1"), "F1 <- x1", "F1 <- x2", "y3 <- x2")
  latentgold <- latentgold[match(latentgold_key, latentgold$key), ]
  observed <- pick(as.data.frame(summary(fit)))
  expect_reference(observed$estimate, latentgold$estimate, reference = "Latent GOLD",
                   covers = covers, tolerance = 5e-5, key = latentgold_key,
                   quantity = "as.data.frame(summary()): estimates of the same rows, m2")
  expect_reference(observed$standard_error, latentgold$se_numerical, reference = "Latent GOLD",
                   covers = covers, tolerance = 5e-5, key = latentgold_key,
                   quantity = "as.data.frame(summary()): errors from the observed information, m2")
})

test_that("nobs() is the number of observations Mplus counts", {
  covers <- c("fmm()", "nobs.latents_fmm_structural()")
  data <- list(m1 = fs_mimic, m2 = fs_mimic, m3 = fs_mimic, m2miss = fs_missing, m4 = fs_three,
               ex720 = fs_sem)
  for (model in fs_structural) {
    printed <- fs_models[[model]]$fit
    expect_reference(stats::nobs(fs_fits[[model]]),
                     exp((printed$bic - printed$aic) / printed$n_parameters + 2),
                     reference = "Mplus", covers = covers, tolerance = 0.5,
                     quantity = sprintf("observations against the count implied by Mplus's AIC and BIC, %s", model))
    # Every row of these files has an observed indicator (m2miss: 12% of the
    # values are missing, no row wholly).
    with_indicator <- sum(rowSums(!is.na(data[[model]][fs_vars])) > 0L)
    expect_reference(stats::nobs(fs_fits[[model]]), with_indicator,
                     reference = "independent: rows of the data file with an observed indicator, base R",
                     covers = covers, tolerance = 0,
                     quantity = sprintf("observations against the rows with an observed indicator, %s", model))
  }
})

# ---- Data given as a data.table ----------------------------------------------
# The same call on the same rows, once as a data.table and once as the plain
# data frame of `fs_fits$m1`: fmm() with covariates turns the table into a data
# frame before it reads a column. The test names a package that DESCRIPTION
# does not declare, so it stands here, outside the built package.

test_that("a data.table is read as the plain data frame of the same rows", {
  skip_without_reference("data.table")
  covers <- "fmm()"
  same_call <- "independent: the same call on the plain data frame (self-consistency)"
  fit <- fmm(data.table::as.data.table(fs_mimic), fs_vars, n_profiles = 2, n_starts = 9,
             seed = 1, intercepts = "equal", profile_covariates = c("x1", "x2"))
  expect_s3_class(fit, "latents_fmm_structural")
  expect_reference(as.numeric(logLik(fit)), as.numeric(logLik(fs_fits$m1)),
                   reference = same_call, covers = covers, tolerance = 1e-10,
                   quantity = "log likelihood, data given as a data.table, m1")
  expect_reference(coef(fit), coef(fs_fits$m1), reference = same_call, covers = covers,
                   tolerance = 1e-10,
                   quantity = "estimates, data given as a data.table, m1")
})
