# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm(rotation = ): rotated exploratory loadings, factor correlations and their
# delta-method standard errors against stored and live references
# (equivalence/factor-rotation/, 2026-12-12; fixtures written by
# fixtures/make-fmm-rotation.R). Nothing here reruns Mplus or Latent GOLD.
#
# Data: data/fmm-rotation-one.csv (600 rows, one class, six indicators, two
# correlated factors with cross-loadings), data/fmm-rotation-two.csv (1000
# rows, two classes with their own loadings) and the data of the Mplus User's
# Guide example 4.4 (2000 rows, eight indicators, two classes).
#
# * Mplus 9.1.1 Demo, ESEM with one class under eleven rotation settings
#   (geomin oblique and orthogonal, a set epsilon, Kaiser and covariance row
#   standardization, quartimin, oblimin 0.25, CF-varimax, oblique and
#   orthogonal target; ML with the observed information, and MLR): SAVEDATA
#   RESULTS, eight digits. Mplus offers VARIMAX in TYPE = EFA only, without
#   standard errors; orthogonal CF-varimax has the same minimizer.
# * Mplus 9.1.1 Demo, TYPE = MIXTURE EFA 2 2, and the Mplus User's Guide
#   example 4.4 as posted (Mplus 8.8): the printed output, three decimals, in
#   the correlation metric with MLR errors.
# * Latent GOLD 6.1, `rotation` option, one class and a two-class mixture:
#   the write= files, full precision. Latent GOLD rotates the loadings as they
#   are (fmm()'s `standardize = "none"`).
# * GPArotation and lavaan, computed here.
#
# Tolerances:
# * Mplus RESULTS carries eight significant digits and Mplus stops its own
#   optimizer and rotation at its criteria: 1e-5 on estimates (the largest
#   difference seen is 3.6e-6), 5e-6 on standard errors (1.7e-6), 1e-4 on the
#   log likelihood.
# * Printed Mplus output: 6e-4 on three decimals (half a unit of the last
#   place and Mplus's convergence), 5e-4 on the log likelihood, 5e-5 on the
#   rotation criterion (five decimals; Mplus's estimates stop at its EM
#   criteria).
# * Latent GOLD's written estimates, one class: 1e-7 on loadings and the
#   factor correlation (2.2e-8 and 2.6e-8 seen: Latent GOLD's own convergence,
#   fixed in the stored files, so the margin of four covers only latents'
#   arithmetic on another platform); two classes: 1e-6 (3.1e-7 seen).
# * GPArotation on the same unrotated loadings, stopped at eps = 1e-10 on its
#   projected gradient: 1e-9 on the loadings (6.0e-12 seen; the bound is what
#   its stopping rule guarantees, since it runs here and its iterations may
#   differ with the BLAS) and 1e-12 on the criterion (2.3e-15 seen; its error
#   is of second order in the gradient, leaving rounding).
# * lavaan runs here and stops at its optimizer's tolerance: 1e-6 on the
#   estimates (3.0e-7 seen), 2e-7 on the standard errors (1.6e-8 seen; a
#   margin of twelve for another version's or platform's optimizer path).
# * A known difference is declared with expect_known_difference(), which
#   requires only that it is still there. Each is also bounded from above, at
#   about one and a half times its recorded size: the two sides are
#   reproducible to 5e-6, so a change of the errors beyond the bound is a
#   regression, not the convention.
#
# Conventions stated where they are applied: Mplus's MLR errors carry no
# n / (n - 1) factor and latents' robust errors do, so latents' are multiplied
# by sqrt((n - 1) / n); Latent GOLD and GPArotation neither order nor sign the
# factors, so their columns are paired with latents' by the largest absolute
# cross-product and take its sign.

mplus <- reference_fixture("fixtures/fmm-rotation-mplus.json")
mplus_mixture <- reference_fixture("fixtures/fmm-rotation-mplus-mixture.json")
mplus_ug <- reference_fixture("fixtures/fmm-rotation-mplus-ug.json")
latentgold <- reference_fixture("fixtures/fmm-rotation-latentgold.json")

rotation_one <- utils::read.csv(reference_data("data/fmm-rotation-one.csv"))
rotation_two <- utils::read.csv(reference_data("data/fmm-rotation-two.csv"))
rotation_ug <- stats::setNames(utils::read.table(reference_data("data/fmm-ex4.4.dat"))[1:8],
                               paste0("y", 1:8))
rotation_covers <- c("fmm()", "get_results.multilpa()")

one_class <- function(rotation) {
  fmm(rotation_one, names(rotation_one), n_profiles = 1, n_factors = 2, seed = 1,
      n_starts = 5, tol = 1e-13, max_iter = 20000, rotation = rotation)
}
two_class <- function(data, rotation, n_starts = 20) {
  fmm(data, names(data), n_profiles = 2, n_factors = 2, loadings = "varying",
      variance_model = "varying", seed = 1, n_starts = n_starts, tol = 1e-12,
      max_iter = 20000, rotation = rotation)
}
target_zeros <- cbind(c(NA, NA, NA, 0, NA, 0), c(0, NA, 0, NA, NA, NA))

# The rotated tables of a fit as rows keyed by profile, indicator and factor.
rotated_rows <- function(fit, vcov_type = "observed", scale = 1) {
  loadings <- get_results(fit, "loadings", vcov_type = vcov_type)
  standardized <- get_results(fit, "standardized", vcov_type = vcov_type)
  standardized <- standardized[standardized$standardization == "stdyx" &
                                 standardized$parameter == "loading", ]
  correlation <- get_results(fit, "factor_correlations", vcov_type = vcov_type)
  unique_variance <- get_results(fit, "standardized", vcov_type = vcov_type)
  unique_variance <- unique_variance[unique_variance$standardization == "stdyx" &
                                       unique_variance$parameter == "unique_variance", ]
  list(
    loading = data.frame(
      profile = loadings$profile, indicator = loadings$indicator, factor = loadings$factor,
      estimate = loadings$loading, standard_error = loadings$standard_error * scale,
      standardized = standardized$estimate,
      standardized_error = standardized$standard_error * scale),
    correlation = data.frame(profile = correlation$profile,
                             estimate = correlation$correlation,
                             standard_error = correlation$standard_error * scale),
    unique = data.frame(profile = unique_variance$profile,
                        indicator = unique_variance$outcome,
                        estimate = unique_variance$estimate,
                        standard_error = unique_variance$standard_error * scale))
}

# A two-column frame for expect_reference(): a key and one value.
keyed <- function(key, value, name = "value") {
  stats::setNames(data.frame(key = key, value = value, stringsAsFactors = FALSE),
                  c("key", name))
}

# The columns and signs of `theirs` paired with `ours`.
pair_columns <- function(ours, theirs) {
  cross <- crossprod(theirs, ours)
  pick <- apply(abs(cross), 2L, which.max)
  stopifnot("the factors pair one to one" = !anyDuplicated(pick))
  list(pick = pick, sign = sign(cross[cbind(pick, seq_along(pick))]))
}

esem_cases <- list(
  "esem-geomin" = list(rotation = "geomin"),
  "esem-geomin-mlr" = list(rotation = "geomin", vcov_type = "robust"),
  "esem-geomin-orth" = list(rotation = list(method = "geomin", orthogonal = TRUE)),
  "esem-geomin-eps" = list(rotation = list(method = "geomin", epsilon = 0.01)),
  "esem-geomin-kaiser" = list(rotation = list(method = "geomin", standardize = "kaiser")),
  "esem-geomin-cov" = list(rotation = list(method = "geomin", standardize = "none")),
  "esem-oblimin" = list(rotation = "oblimin"),
  "esem-oblimin-g" = list(rotation = list(method = "oblimin", gamma = 0.25)),
  "esem-cfvarimax-orth" = list(rotation = "varimax"),
  "esem-target" = list(rotation = list(method = "target", target = target_zeros)),
  "esem-target-orth" = list(rotation = list(method = "target", target = target_zeros,
                                            orthogonal = TRUE)))

test_that("one class: rotated loadings, factor correlations and errors are Mplus's ESEM", {
  n <- nrow(rotation_one)
  compared <- lapply(names(esem_cases), \(case) {
    type <- esem_cases[[case]]$vcov_type %||% "observed"
    fit <- one_class(esem_cases[[case]]$rotation)
    # Mplus's MLR errors carry no n / (n - 1).
    rows <- rotated_rows(fit, type, if (identical(type, "robust")) sqrt((n - 1) / n) else 1)
    theirs <- mplus$results[mplus$results$case == case, ]
    their_loadings <- theirs[theirs$quantity == "loading", ]
    at <- match(paste(rows$loading$indicator, rows$loading$factor),
                paste(their_loadings$indicator, their_loadings$factor))
    stopifnot("every loading is in the fixture" = !anyNA(at))
    key <- paste(case, rows$loading$indicator, rows$loading$factor)
    their_correlation <- theirs[theirs$quantity == "factor_correlation", ]
    oblique <- !fit$rotation$orthogonal
    list(
      ours = cbind(key = key, rows$loading[c("estimate", "standard_error", "standardized",
                                             "standardized_error")]),
      theirs = cbind(key = key, their_loadings[at, c("estimate", "standard_error",
                                                     "standardized", "standardized_error")]),
      correlation = if (oblique) cbind(key = case, rows$correlation[c("estimate",
                                                                     "standard_error")]),
      their_correlation = if (oblique) cbind(key = case, their_correlation[c(
        "estimate", "standard_error")]),
      likelihood = keyed(case, fit$log_likelihood),
      their_likelihood = keyed(case, theirs$estimate[theirs$quantity == "log_likelihood"]))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  ours <- bind("ours")
  theirs <- bind("theirs")
  kaiser <- startsWith(ours$key, "esem-geomin-kaiser ")
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = mplus,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, one class, two factors", tolerance = 1e-4,
                   key = "key")
  expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                   reference = mplus, covers = rotation_covers,
                   quantity = "rotated loadings, eleven rotation settings", tolerance = 1e-5,
                   key = "key")
  expect_reference(ours[c("key", "standardized")], theirs[c("key", "standardized")],
                   reference = mplus, covers = rotation_covers,
                   quantity = "standardized rotated loadings (STDYX)", tolerance = 1e-5,
                   key = "key")
  expect_reference(ours[!kaiser, c("key", "standard_error")],
                   theirs[!kaiser, c("key", "standard_error")], reference = mplus,
                   covers = rotation_covers,
                   quantity = "standard errors of rotated loadings (ML observed, MLR)",
                   tolerance = 5e-6, key = "key")
  expect_reference(ours[!kaiser, c("key", "standardized_error")],
                   theirs[!kaiser, c("key", "standardized_error")], reference = mplus,
                   covers = rotation_covers,
                   quantity = "standard errors of standardized rotated loadings",
                   tolerance = 5e-6, key = "key")
  correlation <- bind("correlation")
  their_correlation <- bind("their_correlation")
  kaiser_correlation <- correlation$key == "esem-geomin-kaiser"
  expect_reference(correlation[c("key", "estimate")], their_correlation[c("key", "estimate")],
                   reference = mplus, covers = rotation_covers,
                   quantity = "factor correlation, oblique rotations", tolerance = 1e-5,
                   key = "key")
  expect_reference(correlation[!kaiser_correlation, c("key", "standard_error")],
                   their_correlation[!kaiser_correlation, c("key", "standard_error")],
                   reference = mplus, covers = rotation_covers,
                   quantity = "standard error of the factor correlation", tolerance = 5e-6,
                   key = "key")
  # Under ROWSTANDARDIZATION = KAISER with an oblique rotation Mplus's errors
  # are those of the stationarity conditions with each row scaled by the
  # length of its ROTATED loadings, sqrt(sum_j L_ij^2), where the rotation it
  # computed scales by the communality (for correlated factors the two differ,
  # and Mplus's conditions do not hold at its own estimate). Reproduced to
  # 1e-6 in equivalence/factor-rotation/mplus/kaiser-known-difference.R;
  # latents differentiates the rotation it computed, and its Jacobian equals
  # a numerical one.
  kaiser_reason <- paste(
    "Mplus differentiates the rotation conditions with rows scaled by the length of",
    "the rotated loadings instead of the communality its rotation used; with",
    "correlated factors the two differ. latents' Jacobian is that of the rotation",
    "computed and equals a numerical one (kit: mplus/kaiser-known-difference.R).")
  expect_known_difference(ours[kaiser, c("key", "standard_error")],
                          theirs[kaiser, c("key", "standard_error")], reference = mplus,
                          covers = rotation_covers,
                          quantity = "standard errors of rotated loadings, Kaiser rows, oblique",
                          tolerance = 5e-6, key = "key", reason = kaiser_reason)
  expect_known_difference(correlation[kaiser_correlation, c("key", "standard_error")],
                          their_correlation[kaiser_correlation, c("key", "standard_error")],
                          reference = mplus, covers = rotation_covers,
                          quantity = "standard error of the factor correlation, Kaiser rows",
                          tolerance = 5e-6, key = "key", reason = kaiser_reason)
  # The size of the known difference: 6.9e-4 on the loading errors and 1.2e-3
  # on the error of the correlation when recorded (errors of 0.03 to 0.09).
  expect_lt(max(abs(ours$standard_error[kaiser] - theirs$standard_error[kaiser])), 1e-3)
  expect_lt(max(abs(correlation$standard_error[kaiser_correlation] -
                      their_correlation$standard_error[kaiser_correlation])), 1.8e-3)
})

# A two-class mixture EFA against a printed Mplus output: Mplus's class with
# the lower mean of y1 is paired with latents'; loadings, correlations and
# unique variances in the correlation metric, MLR errors.
mixture_compare <- function(fit, theirs, case) {
  n <- fit$n_observations
  rows <- rotated_rows(fit, "robust", sqrt((n - 1) / n))
  profiles <- get_results(fit, "profiles")
  ours_low <- which.min(profiles$mean[profiles$indicator == "y1"])
  means <- theirs[theirs$quantity == "mean" & theirs$indicator == "y1", ]
  their_low <- means$class[which.min(means$estimate)]
  class_of <- if (ours_low == 1L) c(their_low, 3L - their_low) else
    c(3L - their_low, their_low)
  their_part <- function(quantity) theirs[theirs$quantity == quantity, ]
  find <- function(part, profile, indicator = NA, factor = NA) {
    match(paste(class_of[profile], indicator, factor),
          paste(part$class, part$indicator, part$factor))
  }
  loadings <- their_part("loading")
  at <- find(loadings, rows$loading$profile, rows$loading$indicator, rows$loading$factor)
  unique_part <- their_part("unique_variance")
  unique_at <- find(unique_part, rows$unique$profile, rows$unique$indicator)
  correlation <- their_part("factor_correlation")
  correlation_at <- find(correlation, rows$correlation$profile)
  criterion <- their_part("rotation_criterion")
  record <- get_results(fit, "rotation")
  stopifnot("every value is in the fixture" = !anyNA(c(at, unique_at, correlation_at)))
  loading_key <- paste(case, rows$loading$profile, rows$loading$indicator, rows$loading$factor)
  unique_key <- paste(case, rows$unique$profile, rows$unique$indicator)
  profile_key <- paste(case, rows$correlation$profile)
  list(
    loading = keyed(loading_key, rows$loading$standardized),
    their_loading = keyed(loading_key, loadings$estimate[at]),
    loading_error = keyed(loading_key, rows$loading$standardized_error),
    their_loading_error = keyed(loading_key, loadings$standard_error[at]),
    unique = keyed(unique_key, rows$unique$estimate),
    their_unique = keyed(unique_key, unique_part$estimate[unique_at]),
    unique_error = keyed(unique_key, rows$unique$standard_error),
    their_unique_error = keyed(unique_key, unique_part$standard_error[unique_at]),
    correlation = keyed(profile_key, rows$correlation$estimate),
    their_correlation = keyed(profile_key, correlation$estimate[correlation_at]),
    correlation_error = keyed(profile_key, rows$correlation$standard_error),
    their_correlation_error = keyed(profile_key, correlation$standard_error[correlation_at]),
    criterion = keyed(profile_key, record$criterion),
    their_criterion = keyed(profile_key,
                            criterion$estimate[match(class_of[record$profile], criterion$class)]),
    likelihood = keyed(case, fit$log_likelihood),
    parameters = keyed(case, as.integer(attr(logLik(fit), "df"))))
}

expect_mixture <- function(compared, reference, label, oblique) {
  bind <- function(part, rows = TRUE) {
    bound <- do.call(rbind, lapply(compared, `[[`, part))
    bound[rows, , drop = FALSE]
  }
  expect_reference(bind("loading"), bind("their_loading"), reference = reference,
                   covers = rotation_covers,
                   quantity = sprintf("rotated loadings by class, correlation metric, %s", label),
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("loading_error"), bind("their_loading_error"), reference = reference,
                   covers = rotation_covers,
                   quantity = sprintf("MLR standard errors of rotated loadings, %s", label),
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("unique"), bind("their_unique"), reference = reference,
                   covers = rotation_covers,
                   quantity = sprintf("residual variances, correlation metric, %s", label),
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("unique_error"), bind("their_unique_error"), reference = reference,
                   covers = rotation_covers,
                   quantity = sprintf("MLR standard errors of residual variances, %s", label),
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("criterion"), bind("their_criterion"), reference = reference,
                   covers = rotation_covers,
                   quantity = sprintf("minimum of the rotation criterion by class, %s", label),
                   tolerance = 5e-5, key = "key")
  expect_reference(bind("correlation", oblique), bind("their_correlation", oblique),
                   reference = reference, covers = rotation_covers,
                   quantity = sprintf("factor correlations by class, %s", label),
                   tolerance = 6e-4, key = "key")
  expect_reference(bind("correlation_error", oblique), bind("their_correlation_error", oblique),
                   reference = reference, covers = rotation_covers,
                   quantity = sprintf("MLR standard errors of factor correlations, %s", label),
                   tolerance = 6e-4, key = "key")
}

test_that("two classes: the mixture EFA of Mplus under geomin and oblimin rotations", {
  cases <- list("mixefa-geomin" = "geomin", "mixefa-oblimin" = "oblimin",
                "mixefa-geomin-orth" = list(method = "geomin", orthogonal = TRUE))
  compared <- lapply(names(cases), \(case) {
    mixture_compare(two_class(rotation_two, cases[[case]]),
                    mplus_mixture$results[mplus_mixture$results$case == case, ], case)
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("likelihood"),
                   keyed(mplus_mixture$fit$case, mplus_mixture$fit$log_likelihood),
                   reference = mplus_mixture, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, two-class mixture EFA", tolerance = 5e-4,
                   key = "key")
  expect_reference(bind("parameters"),
                   keyed(mplus_mixture$fit$case, mplus_mixture$fit$n_parameters),
                   reference = mplus_mixture, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "number of free parameters, two-class mixture EFA",
                   tolerance = 0, key = "key")
  oblique <- !startsWith(bind("correlation")$key, "mixefa-geomin-orth")
  expect_mixture(compared, mplus_mixture, "Mplus Demo TYPE = MIXTURE EFA", oblique)
})

test_that("Mplus User's Guide example 4.4: exploratory factor mixture analysis", {
  fit <- two_class(rotation_ug, "geomin", n_starts = 10)
  compared <- list(mixture_compare(fit, mplus_ug$results, "ex4.4"))
  expect_reference(fit$log_likelihood, mplus_ug$fit$log_likelihood, reference = mplus_ug,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, UG ex4.4, two factors", tolerance = 5e-4)
  expect_reference(as.integer(attr(logLik(fit), "df")), mplus_ug$fit$n_parameters,
                   reference = mplus_ug, covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "number of free parameters, UG ex4.4", tolerance = 0)
  expect_reference(stats::BIC(fit), mplus_ug$fit$bic, reference = mplus_ug, covers = "fmm()",
                   quantity = "BIC, UG ex4.4", tolerance = 1e-3)
  expect_mixture(compared, mplus_ug, "UG ex4.4", TRUE)
})

# Latent GOLD's loadings (indicator by factor) of one case and class, paired
# with latents' columns.
latentgold_block <- function(case, class, ours) {
  rows <- latentgold$results[latentgold$results$case == case &
                               latentgold$results$class %in% class, ]
  loadings <- rows[rows$quantity == "loading", ]
  theirs <- matrix(loadings$estimate, ncol = 2L)
  errors <- matrix(loadings$standard_error, ncol = 2L)
  pair <- pair_columns(ours, theirs)
  correlation <- rows[rows$quantity == "factor_correlation", ]
  list(loadings = sweep(theirs[, pair$pick], 2L, pair$sign, "*"),
       errors = errors[, pair$pick],
       correlation = correlation$estimate * prod(pair$sign),
       correlation_error = correlation$standard_error)
}

test_that("one class: rotated loadings and factor correlations are Latent GOLD's", {
  cases <- list("lg-one-geomin" = list(method = "geomin"),
                "lg-one-oblimin" = list(method = "oblimin"),
                "lg-one-varimax" = list(method = "varimax"),
                "lg-one-geomin-orth" = list(method = "geomin", orthogonal = TRUE))
  compared <- lapply(names(cases), \(case) {
    # Latent GOLD rotates the loadings as they are.
    fit <- one_class(c(cases[[case]], list(standardize = "none")))
    table <- get_results(fit, "loadings")
    ours <- matrix(table$loading, ncol = 2L)
    theirs <- latentgold_block(case, 1L, ours)
    key <- paste(case, table$indicator, table$factor)
    oblique <- !fit$rotation$orthogonal
    correlation <- get_results(fit, "factor_correlations")
    # Latent GOLD's default errors are from the expected information: the
    # delta method with latents' Jacobian and the expected information of the
    # one-class model, 0.5 n J' (Sigma^-1 x Sigma^-1) J in the fit's chart.
    encoded <- latents:::.latents_factor_chart_encode(fit)
    mapped <- latents:::.latents_factor_chart_map(unname(encoded$values), encoded$chart,
                                                  derivatives = TRUE)
    precision <- solve(mapped$sigma[[1L]])
    by_chart <- mapped$jacobian[[1L]]
    jacobian <- latents:::.latents_rotation_errors(fit, NULL, jacobian = TRUE)[[1L]]
    expected <- solve(0.5 * nrow(rotation_one) *
                        crossprod(by_chart, kronecker(precision, precision) %*% by_chart))
    delta <- function(rows) sqrt(rowSums((rows %*% expected) * rows))
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(theirs$loadings)),
         observed_error = keyed(key, table$standard_error),
         expected_error = keyed(key, delta(jacobian$loadings)),
         their_error = keyed(key, as.vector(theirs$errors)),
         correlation = if (oblique) keyed(case, correlation$correlation),
         their_correlation = if (oblique) keyed(case, theirs$correlation),
         expected_correlation_error = if (oblique)
           keyed(case, delta(jacobian$correlations)[2L]),
         their_correlation_error = if (oblique) keyed(case, theirs$correlation_error),
         likelihood = keyed(case, fit$log_likelihood),
         their_likelihood = keyed(case, latentgold$results$estimate[
           latentgold$results$case == case & latentgold$results$quantity == "log_likelihood"]))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = latentgold,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, one class, two factors", tolerance = 1e-6,
                   key = "key")
  expect_reference(bind("loading"), bind("their_loading"), reference = latentgold,
                   covers = rotation_covers,
                   quantity = "rotated loadings, rows not standardized (geomin, oblimin, varimax)",
                   tolerance = 1e-7, key = "key")
  expect_reference(bind("correlation"), bind("their_correlation"), reference = latentgold,
                   covers = rotation_covers, quantity = "factor correlation, one class",
                   tolerance = 1e-7, key = "key")
  expect_reference(bind("expected_error"), bind("their_error"), reference = latentgold,
                   covers = "fmm()",
                   quantity = "delta-method errors of rotated loadings from the expected information",
                   tolerance = 5e-6, key = "key",
                   note = paste("latents' rotation Jacobian with the expected information of",
                                "the one-class model, which is what Latent GOLD's default",
                                "errors use."))
  expect_reference(bind("expected_correlation_error"), bind("their_correlation_error"),
                   reference = latentgold, covers = "fmm()",
                   quantity = "delta-method error of the factor correlation from the expected information",
                   tolerance = 5e-6, key = "key")
  expect_known_difference(
    bind("observed_error"), bind("their_error"), reference = latentgold,
    covers = rotation_covers, quantity = "standard errors of rotated loadings, one class",
    tolerance = 5e-6, key = "key",
    reason = paste(
      "Latent GOLD's default standard errors are from the expected information and",
      "latents' from the observed; with standarderrors=numerical Latent GOLD returns",
      "no errors for a rotated model (1000, not identified)."),
    agrees_with = "the delta method with the expected information (the comparison above)")
  # The size of the known difference: 3.7e-4 when recorded.
  expect_lt(max(abs(bind("observed_error")$value - bind("their_error")$value)), 5.5e-4)
})

test_that("two classes: rotated loadings and factor correlations are Latent GOLD's", {
  compared <- lapply(c("geomin", "oblimin"), \(method) {
    case <- sprintf("lg-two-%s", method)
    fit <- two_class(rotation_two, list(method = method, standardize = "none"))
    profiles <- get_results(fit, "profiles")
    ours_low <- which.min(profiles$mean[profiles$indicator == "y1"])
    means <- latentgold$results[latentgold$results$case == case &
                                  latentgold$results$quantity == "mean_y1", ]
    their_low <- means$class[which.min(means$estimate)]
    class_of <- if (ours_low == 1L) c(their_low, 3L - their_low) else
      c(3L - their_low, their_low)
    table <- get_results(fit, "loadings")
    correlation <- get_results(fit, "factor_correlations")
    parts <- lapply(1:2, \(profile) {
      ours <- matrix(table$loading[table$profile == profile], ncol = 2L)
      theirs <- latentgold_block(case, class_of[profile], ours)
      rows <- table[table$profile == profile, ]
      key <- paste(case, profile, rows$indicator, rows$factor)
      list(loading = keyed(key, as.vector(ours)),
           their_loading = keyed(key, as.vector(theirs$loadings)),
           correlation = keyed(paste(case, profile), correlation$correlation[profile]),
           their_correlation = keyed(paste(case, profile), theirs$correlation))
    })
    bind <- function(part) do.call(rbind, lapply(parts, `[[`, part))
    list(loading = bind("loading"), their_loading = bind("their_loading"),
         correlation = bind("correlation"), their_correlation = bind("their_correlation"),
         likelihood = keyed(case, fit$log_likelihood),
         their_likelihood = keyed(case, latentgold$results$estimate[
           latentgold$results$case == case & latentgold$results$quantity == "log_likelihood"]))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("likelihood"), bind("their_likelihood"), reference = latentgold,
                   covers = c("fmm()", "logLik.multilpa()"),
                   quantity = "log likelihood, two-class mixture EFA", tolerance = 1e-6,
                   key = "key")
  expect_reference(bind("loading"), bind("their_loading"), reference = latentgold,
                   covers = rotation_covers,
                   quantity = "rotated loadings by class, rows not standardized",
                   tolerance = 1e-6, key = "key")
  expect_reference(bind("correlation"), bind("their_correlation"), reference = latentgold,
                   covers = rotation_covers, quantity = "factor correlations by class",
                   tolerance = 1e-6, key = "key")
})

test_that("criterion values and rotated loadings are GPArotation's", {
  skip_without_reference("GPArotation")
  cases <- list(
    geomin = list(rotation = "geomin", run = \(unrotated) GPArotation::geominQ(
      unrotated, delta = 1e-4, eps = 1e-10, maxit = 1e5, randomStarts = 30)),
    "geomin orthogonal" = list(
      rotation = list(method = "geomin", orthogonal = TRUE),
      run = \(unrotated) GPArotation::geominT(unrotated, delta = 1e-4, eps = 1e-10,
                                             maxit = 1e5, randomStarts = 30)),
    quartimin = list(rotation = "oblimin", run = \(unrotated) GPArotation::oblimin(
      unrotated, gam = 0, eps = 1e-10, maxit = 1e5)),
    "oblimin 0.25" = list(
      rotation = list(method = "oblimin", gamma = 0.25),
      run = \(unrotated) GPArotation::oblimin(unrotated, gam = 0.25, eps = 1e-10, maxit = 1e5)),
    varimax = list(rotation = "varimax", run = \(unrotated) GPArotation::Varimax(
      unrotated, eps = 1e-10, maxit = 1e5)),
    "target oblique" = list(
      rotation = list(method = "target", target = target_zeros),
      run = \(unrotated) GPArotation::pstQ(unrotated, W = !is.na(target_zeros),
                                          Target = ifelse(is.na(target_zeros), 0, target_zeros),
                                          eps = 1e-10, maxit = 1e5)),
    "target orthogonal" = list(
      rotation = list(method = "target", target = target_zeros, orthogonal = TRUE),
      run = \(unrotated) GPArotation::pstT(unrotated, W = !is.na(target_zeros),
                                          Target = ifelse(is.na(target_zeros), 0, target_zeros),
                                          eps = 1e-10, maxit = 1e5)))
  # GPArotation's random starts are drawn here, under a seed of this test.
  withr::local_seed(1)
  compared <- lapply(names(cases), \(case) {
    fit <- one_class(cases[[case]]$rotation)
    # The matrix fmm() hands its criterion: the canonical loadings over the
    # model standard deviations.
    canonical <- latents:::.latents_factor_loadings(fit)[[1L]]
    deviation <- sqrt(get_results(fit, "profiles")$variance)
    reference <- cases[[case]]$run(canonical / deviation)
    table <- rotated_rows(fit)$loading
    ours <- matrix(table$standardized, ncol = 2L)
    theirs <- unclass(reference$loadings)
    pair <- pair_columns(ours, theirs)
    key <- paste(case, table$indicator, table$factor)
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(sweep(theirs[, pair$pick], 2L, pair$sign, "*"))),
         criterion = keyed(case, get_results(fit, "rotation")$criterion),
         their_criterion = keyed(case, min(reference$Table[, 2L])))
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("criterion"), bind("their_criterion"), reference = "GPArotation", covers = rotation_covers,
                   quantity = "minimum of the rotation criterion (geomin, oblimin, varimax, target)",
                   tolerance = 1e-12, key = "key")
  expect_reference(bind("loading"), bind("their_loading"), reference = "GPArotation", covers = rotation_covers,
                   quantity = "rotated loadings from the same unrotated loadings",
                   tolerance = 1e-9, key = "key")
})

test_that("Kaiser-normalized varimax is that of stats::varimax() on factanal()'s loadings", {
  fit <- one_class(list(method = "varimax", standardize = "kaiser"))
  table <- rotated_rows(fit)$loading
  ours <- matrix(table$standardized, ncol = 2L)
  unrotated <- stats::factanal(rotation_one, 2, rotation = "none",
                               control = list(opt = list(factr = 10)))
  theirs <- unclass(stats::varimax(unclass(unrotated$loadings), normalize = TRUE,
                                   eps = 1e-12)$loadings)
  pair <- pair_columns(ours, theirs)
  key <- paste(table$indicator, table$factor)
  expect_reference(keyed(key, as.vector(ours)),
                   keyed(key, as.vector(sweep(theirs[, pair$pick], 2L, pair$sign, "*"))),
                   reference = "stats", covers = rotation_covers,
                   quantity = "varimax loadings, Kaiser rows, correlation metric",
                   tolerance = 1e-5, key = "key",
                   note = "factanal() stops at its optimizer's tolerance")
})

test_that("rotated loadings, factor correlations and delta-method errors are lavaan's", {
  skip_without_reference("lavaan")
  cases <- list(
    geomin = list(rotation = "geomin", lavaan = "geomin",
                  args = list(geomin.epsilon = 1e-4, row.weights = "none")),
    quartimin = list(rotation = "oblimin", lavaan = "oblimin",
                     args = list(oblimin.gamma = 0, row.weights = "none")),
    varimax = list(rotation = "varimax", lavaan = "varimax", args = list(row.weights = "none")),
    "geomin, Kaiser rows" = list(
      rotation = list(method = "geomin", standardize = "kaiser"), lavaan = "geomin",
      args = list(geomin.epsilon = 1e-4, row.weights = "kaiser")))
  compared <- lapply(names(cases), \(case) {
    fit <- one_class(cases[[case]]$rotation)
    # lavaan's rotation in the correlation metric (std.ov), its errors from
    # the observed information; its random starts under a seed of this test.
    withr::local_seed(1)
    settings <- c(cases[[case]]$args, list(std.ov = TRUE, rstarts = 30, tol = 1e-10))
    # lavaan 0.7 takes the settings in `rotation` itself and deprecates
    # `rotation.args`, which earlier versions need. Run here with lavaan
    # 0.7.3, where the two forms give the same solution; the earlier branch
    # has not been run.
    how <- if (utils::packageVersion("lavaan") >= "0.7") {
      list(rotation = c(list(cases[[case]]$lavaan), settings))
    } else {
      list(rotation = cases[[case]]$lavaan, rotation.args = settings)
    }
    reference <- do.call(lavaan::efa, c(
      list(rotation_one, nfactors = 2, information = "observed", output = "lavaan",
           control = list(rel.tol = 1e-14, x.tol = 1e-12)), how))
    estimates <- lavaan::standardizedSolution(reference)
    loading_rows <- estimates$op == "=~"
    theirs <- matrix(estimates$est.std[loading_rows], ncol = 2L)
    their_errors <- matrix(estimates$se[loading_rows], ncol = 2L)
    table <- rotated_rows(fit)
    ours <- matrix(table$loading$standardized, ncol = 2L)
    pair <- pair_columns(ours, theirs)
    key <- paste(case, table$loading$indicator, table$loading$factor)
    oblique <- !fit$rotation$orthogonal
    between <- estimates[estimates$op == "~~" & estimates$lhs != estimates$rhs &
                           estimates$lhs %in% c("f1", "f2"), ]
    list(loading = keyed(key, as.vector(ours)),
         their_loading = keyed(key, as.vector(sweep(theirs[, pair$pick], 2L, pair$sign, "*"))),
         error = keyed(key, table$loading$standardized_error),
         their_error = keyed(key, as.vector(their_errors[, pair$pick])),
         correlation = if (oblique) keyed(case, table$correlation$estimate),
         their_correlation = if (oblique) keyed(case, prod(pair$sign) * between$est.std),
         correlation_error = if (oblique) keyed(case, table$correlation$standard_error),
         their_correlation_error = if (oblique) keyed(case, between$se))
  })
  bind <- function(part, rows = TRUE) {
    do.call(rbind, lapply(compared, `[[`, part))[rows, , drop = FALSE]
  }
  kaiser <- startsWith(bind("loading")$key, "geomin, Kaiser rows")
  kaiser_correlation <- bind("correlation")$key == "geomin, Kaiser rows"
  expect_reference(bind("loading"), bind("their_loading"), reference = "lavaan",
                   authority = "open-source", covers = rotation_covers,
                   quantity = "standardized rotated loadings (geomin, quartimin, varimax)",
                   tolerance = 1e-6, key = "key")
  expect_reference(bind("error", !kaiser), bind("their_error", !kaiser), reference = "lavaan",
                   authority = "open-source", covers = rotation_covers,
                   quantity = "standard errors of standardized rotated loadings",
                   tolerance = 2e-7, key = "key")
  expect_reference(bind("correlation"), bind("their_correlation"), reference = "lavaan",
                   authority = "open-source", covers = rotation_covers,
                   quantity = "factor correlation", tolerance = 1e-6, key = "key")
  expect_reference(bind("correlation_error", !kaiser_correlation),
                   bind("their_correlation_error", !kaiser_correlation), reference = "lavaan",
                   authority = "open-source", covers = rotation_covers,
                   quantity = "standard error of the factor correlation", tolerance = 2e-7,
                   key = "key")
  # lavaan computes the Kaiser weights of its rotation constraints from the
  # rotated loadings (lav_model_efa_rotate_border_x(): the weights of `a`, the
  # rotated LAMBDA), as Mplus does; see the Mplus comparison above.
  expect_known_difference(
    bind("error", kaiser), bind("their_error", kaiser), reference = "lavaan",
    authority = "open-source", covers = rotation_covers,
    quantity = "standard errors of standardized rotated loadings, Kaiser rows, oblique",
    tolerance = 1e-6, key = "key",
    reason = paste(
      "lavaan's rotation constraints take the Kaiser weights from the rotated loadings'",
      "row lengths, where its rotation scaled by the communalities; with correlated",
      "factors the two differ. latents' Jacobian is that of the rotation computed."))
  # The size of the known difference: 7.0e-4 when recorded.
  expect_lt(max(abs(bind("error", kaiser)$value - bind("their_error", kaiser)$value)), 1e-3)
})
