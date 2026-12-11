# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Fixed and equal parameters with a membership covariate (ledger LCA-11):
# lpa() and lca() with `constraints` and `profile_covariates`. References:
#   Mplus 9.1.1 Demo   the two models of the kit equivalence/constraints-covariates
#                      (`c ON x`; `@` and equality labels on means, variances
#                      and thresholds), under MLR and under ML with the
#                      observed information, fixtures/constraints-covariates-mplus.json.
#   Latent GOLD 6.1    the same two (`Cluster <- 1 + x` and its fixed and
#                      equality restrictions), fixtures/constraints-covariates-latentgold.json.
#   stats::optimHess() the constrained likelihood written from its definition
#                      (tests/testthat/test-parameter-constraints.R).
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four) plus 1e-6 of the value; counts exactly. Mplus's
# MLR errors against latents' robust errors times sqrt((n - 1) / n); ML and
# Latent GOLD errors against the observed information. A threshold's (logit's)
# error is the delta method from the probability's, se(p) / (p (1 - p)). Mplus's
# class coefficients are class 1 against the last, as latents'; Latent GOLD's
# are class 2 against the first (parameters=first), the same numbers with the
# sign reversed.

mplus <- reference_fixture("fixtures/constraints-covariates-mplus.json")
latentgold <- reference_fixture("fixtures/constraints-covariates-latentgold.json")
covers <- c("lpa()", "lca()", "parameter_inference.multilpa_covariates()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/constraints-%s.csv", name)))
}

# EM run to tol = 1e-15: covlca's likelihood is flat along the equality of u2
# in class 1 and u4 in class 2, and at tol = 1e-12 EM stops 3e-8 below the
# maximum with estimates up to 1e-4 from it (stats::nlminb() on the
# definition reaches the same maximum as the tighter run, within 2e-6).
fits <- list(
  covlpa = lpa(read_case("covlpa"), c("y1", "y2", "y3"), 2L, profile_covariates = "x",
               constraints = data.frame(
                 class = c(1, 2, 1, 2), parameter = c("variance", "mean", "mean", "mean"),
                 indicator = c("y1", "y2", "y3", "y3"), value = c(1, 2.5, NA, NA),
                 equal = c(NA, NA, "m", "m")),
               n_starts = 20L, seed = 1L, tol = 1e-15, max_iter = 20000L),
  # P(u1 = 1 | 1) = 0.2 is Mplus's u1$1 = qlogis(0.8) and Latent GOLD's
  # a[1,1] = qlogis(0.2); u3 equal across the classes; u4 in class 2 equal
  # to u2 in class 1.
  covlca = lca(read_case("covlca"), c("u1", "u2", "u3", "u4"), 2L, profile_covariates = "x",
               constraints = data.frame(
                 class = c(1, 1, 2, 1, 2), indicator = c("u1", "u3", "u3", "u2", "u4"),
                 category = "1", value = c(0.2, NA, NA, NA, NA),
                 equal = c(NA, "t", "t", "q", "q")),
               n_starts = 20L, seed = 1L, tol = 1e-15, max_iter = 20000L))

# latents' value and error of each reference row.
latents_rows <- function(fit, rows, vcov_type, scale = 1) {
  inference <- parameter_inference(fit, vcov_type = vcov_type)
  find <- function(parameter, outcome, term) {
    inference[inference$parameter == parameter & inference$outcome == outcome &
                inference$term == term, c("estimate", "standard_error")]
  }
  values <- lapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    profile <- paste0("profile_", row$class)
    switch(row$kind,
      mean = , variance = find(row$kind, profile, row$name),
      coefficient = {
        found <- find("coefficient", "profile_1", row$name)
        # Latent GOLD's class 2 against class 1.
        if (row$class == 2L) found$estimate <- -found$estimate
        found
      },
      threshold = , logit = {
        found <- find("response", profile, paste0(row$name, ":1"))
        p <- found$estimate
        data.frame(estimate = if (row$kind == "logit") stats::qlogis(p) else -stats::qlogis(p),
                   standard_error = found$standard_error / (p * (1 - p)))
      })
  })
  data.frame(key = sprintf("%s class %d %s", rows$kind, rows$class, rows$name),
             estimate = vapply(values, function(v) v$estimate, 1),
             se = vapply(values, function(v) v$standard_error, 1) * scale)
}

compare_case <- function(fixture, program, case, estimator, digits) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case & fixture$fit$estimator == estimator, ]
  rows <- fixture$parameters[fixture$parameters$case == case &
                               fixture$parameters$estimator == estimator, ]
  label <- sprintf("%s %s (%s)", program, case, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  n <- fit$n_observations
  robust <- identical(estimator, "MLR")
  ours <- latents_rows(fit, rows, if (robust) "robust" else "observed",
                       if (robust) sqrt((n - 1) / n) else 1)
  expect_reference(ours[c("key", "estimate")],
                   data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers,
                   quantity = sprintf("estimates, %s", label),
                   tolerance = max(0.5 * 10^-digits + 1e-6 * abs(rows$estimate)), key = "key")
  free <- !is.na(rows$se)
  expect_reference(ours[free, c("key", "se")],
                   data.frame(key = ours$key[free], se = rows$se[free]),
                   reference = fixture, covers = covers,
                   quantity = sprintf("standard errors, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6, key = "key")
  # A parameter the reference holds fixed has no standard error in latents.
  expect_reference(as.numeric(is.na(ours$se[!free])), rep(1, sum(!free)),
                   reference = fixture, covers = covers, tolerance = 0,
                   quantity = sprintf("parameters held fixed carry no standard error, %s", label))
}

test_that("constraints with a membership covariate are Mplus 9.1.1's (ML)", {
  invisible(lapply(names(fits), function(case) {
    compare_case(mplus, "Mplus", case, "ML", digits = 3L)
  }))
})

test_that("constraints with a membership covariate are Mplus 9.1.1's (MLR)", {
  invisible(lapply(names(fits), function(case) {
    compare_case(mplus, "Mplus", case, "MLR", digits = 3L)
  }))
})

test_that("constraints with a membership covariate are Latent GOLD 6.1's", {
  invisible(lapply(names(fits), function(case) {
    compare_case(latentgold, "Latent GOLD", case, "ML", digits = 4L)
  }))
})
