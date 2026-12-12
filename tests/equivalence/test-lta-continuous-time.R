# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(time_model = "continuous"): the continuous-time latent transition
# (hidden Markov) model for irregularly spaced observations, against stored
# references from the kit equivalence/continuous-time-lta/ (2026-12-12),
# written to fixtures/ by fixtures/make-lta-continuous-time.R, and against
# depmixS4 run here on equally spaced data.
#
# * msm 1.8.2, msm(hmodel = ), BFGS at reltol 1e-14 and refitted from its own
#   estimates: `gaussian` (two states, two Gaussian indicators, 300 units of
#   six irregular occasions) and `mixed` (three states, a Gaussian, a
#   three-category and a binary indicator with values missing, a binary
#   covariate on the six intensities; 400 units of four to nine occasions).
# * Latent GOLD 6.1 syntax, `timeinterval`, the same two data sets.
# * depmixS4 on `equal` (two states, four binary items, five occasions one
#   unit of time apart): with one gap the continuous-time model is the
#   discrete-time one wherever the transition matrix is the exponential of
#   an intensity matrix, as this one is.
#
# Tolerances, fixed with the kit before this file was written:
# * msm's log likelihood, 1e-6 (both are at a maximum of the same function;
#   msm's value at latents' estimates equals latents' to 1e-9, kit README).
# * msm's estimates come from BFGS on finite-difference gradients: 1e-4 on
#   log intensities, slopes, means, probabilities and transition
#   probabilities; its standard errors from a finite-difference Hessian of
#   the likelihood, 1e-3 relative (latents differences its analytic score).
# * Latent GOLD prints four decimals: 1e-4 on the log likelihood, 1e-4 on the
#   estimates.
# * depmixS4 stops EM at a relative change of 1e-8: log likelihood 1e-4,
#   transition probabilities 1e-3.

msm_reference <- reference_fixture("fixtures/lta-continuous-time-msm.json")
latentgold <- reference_fixture("fixtures/lta-continuous-time-latentgold.json")
gaussian <- utils::read.table(reference_data("data/continuous-time-lta-gaussian.dat"),
                              header = TRUE)
mixed <- utils::read.table(reference_data("data/continuous-time-lta-mixed.dat"),
                           header = TRUE)
equal <- utils::read.table(reference_data("data/continuous-time-lta-equal.dat"),
                           header = TRUE)

fit_gaussian <- lta(gaussian, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                    time_model = "continuous", n_starts = 4, seed = 1)
fit_mixed <- lta(mixed, c("y1", "u1", "u2"), id = "id", time = "time", n_profiles = 3,
                 categorical = c("u1", "u2"), transition_covariates = "g",
                 missing = "fiml", time_model = "continuous", n_starts = 4, seed = 1)

# The reference's states in latents' labels: both are told apart by their
# mean of y1.
profile_of <- function(fit, reference_means) {
  table <- get_results(fit, "profiles")
  ours <- table$mean[table$indicator == "y1"]
  vapply(reference_means, function(value) which.min(abs(ours - value)), integer(1))
}
# One column of a from-to table as a matrix in the reference's state order.
as_matrix <- function(table, column, order) {
  cells <- matrix(NA_real_, length(order), length(order))
  cells[cbind(table$from, table$to)] <- table[[column]]
  cells[order, order]
}
off_diagonal <- function(matrix) t(matrix)[t(row(matrix) != col(matrix))]

test_that("two Gaussian indicators: msm's maximum, intensities and standard errors", {
  reference <- msm_reference$gaussian
  # msm's states were started at means of y1 of 0 and 2.
  order <- profile_of(fit_gaussian, c(0, 2))
  covers <- "lta()"
  expect_true(fit_gaussian$converged)
  expect_reference(as.numeric(logLik(fit_gaussian)), reference$log_likelihood,
                   reference = "msm", covers = c(covers, "logLik.multilpa_ct_lta()"),
                   quantity = "log likelihood, two Gaussian indicators",
                   tolerance = 1e-6)
  expect_reference(length(coef(fit_gaussian)), reference$n_parameters,
                   reference = "msm", covers = c(covers, "coef.multilpa_ct_lta()"),
                   quantity = "number of free parameters", tolerance = 0)
  intensities <- get_results(fit_gaussian, "intensities")
  expect_reference(off_diagonal(as_matrix(intensities, "intensity", order)),
                   off_diagonal(reference$intensity), reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "transition intensities", tolerance = 1e-4)
  expect_reference(off_diagonal(as_matrix(intensities, "standard_error", order)),
                   off_diagonal(reference$intensity_se), reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "standard errors of the intensities (delta method)",
                   tolerance = 1e-3, measure = "relative")
  errors <- sqrt(diag(vcov(fit_gaussian)))
  log_names <- sprintf("log_intensity.%d->%d", order, rev(order))
  expect_reference(unname(coef(fit_gaussian)[log_names]),
                   reference$log_intensity$estimate, reference = "msm",
                   covers = c(covers, "coef.multilpa_ct_lta()"),
                   quantity = "log intensities", tolerance = 1e-4)
  expect_reference(unname(errors[log_names]), reference$log_intensity$standard_error,
                   reference = "msm", covers = c(covers, "vcov.multilpa_ct_lta()"),
                   quantity = "standard errors of the log intensities",
                   tolerance = 1e-3, measure = "relative")
  expect_reference(as_matrix(get_results(fit_gaussian, "transitions"), "probability", order),
                   reference$transition_1, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "transition probabilities over one unit of time",
                   tolerance = 1e-4)
  expect_reference(as_matrix(get_results(fit_gaussian, "transitions", interval = 2.5),
                             "probability", order),
                   reference$transition_2_5, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "transition probabilities over 2.5 units of time",
                   tolerance = 1e-4)
  sojourn <- get_results(fit_gaussian, "sojourn")
  expect_reference(sojourn$mean_time[order], reference$sojourn$estimate,
                   reference = "msm", covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "mean sojourn times", tolerance = 1e-3)
  expect_reference(sojourn$standard_error[order], reference$sojourn$standard_error,
                   reference = "msm", covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "standard errors of the mean sojourn times",
                   tolerance = 1e-3, measure = "relative")
  expect_reference(get_results(fit_gaussian, "initial")$probability[order],
                   reference$initial, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "initial probabilities", tolerance = 1e-4)
  profiles <- get_results(fit_gaussian, "profiles")
  # msm's natural parameters after the two intensities: mean and standard
  # deviation of y1 and y2 in state 1, then in state 2.
  ours <- unlist(lapply(order, function(profile) {
    rows <- profiles[profiles$profile == profile, ]
    as.vector(rbind(rows$mean, sqrt(rows$variance)))
  }))
  expect_reference(ours, reference$natural[3:10], reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "means and standard deviations of the indicators",
                   tolerance = 1e-4)
})

test_that("two Gaussian indicators: msm's decoding", {
  reference <- msm_reference$gaussian$decoding
  order <- profile_of(fit_gaussian, c(0, 2))
  path <- get_viterbi(fit_gaussian)
  expect_reference(match(path$profile, order), reference$fitted, reference = "msm",
                   covers = "get_viterbi()",
                   quantity = "Viterbi path, 1800 observations", tolerance = 0)
  posterior <- get_results(fit_gaussian, "assignments")
  expect_reference(
    unname(as.matrix(posterior[paste0("posterior_profile_", order)])),
    reference$posterior, reference = "msm",
    covers = c("lta()", "get_results.multilpa_ct_lta()"),
    quantity = "posterior state probabilities of every observation", tolerance = 1e-5)
})

test_that("mixed indicators with a covariate on the intensities: msm", {
  reference <- msm_reference$mixed
  order <- profile_of(fit_mixed, c(-2, 0, 2))
  covers <- "lta()"
  expect_true(fit_mixed$converged)
  expect_reference(as.numeric(logLik(fit_mixed)), reference$log_likelihood,
                   reference = "msm", covers = c(covers, "logLik.multilpa_ct_lta()"),
                   quantity = "log likelihood, mixed indicators, missing values, covariate",
                   tolerance = 1e-6)
  at <- function(value) {
    as_matrix(get_results(fit_mixed, "intensities", covariates = c(g = value)),
              "intensity", order)
  }
  expect_reference(off_diagonal(at(0)), off_diagonal(reference$intensity_g0),
                   reference = "msm", covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "intensities at g = 0", tolerance = 1e-4)
  expect_reference(off_diagonal(at(1)), off_diagonal(reference$intensity_g1),
                   reference = "msm", covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "intensities at g = 1", tolerance = 1e-4)
  effects <- get_results(fit_mixed, "covariate_effects")
  expect_reference(off_diagonal(as_matrix(effects, "estimate", order)),
                   reference$slope$estimate, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "effects of g on the log intensities", tolerance = 1e-4)
  expect_reference(off_diagonal(as_matrix(effects, "standard_error", order)),
                   reference$slope$standard_error, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "standard errors of the effects of g",
                   tolerance = 1e-3, measure = "relative")
  expect_reference(get_results(fit_mixed, "initial")$probability[order],
                   reference$initial, reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "initial probabilities", tolerance = 1e-4)
  natural <- stats::setNames(reference$natural, reference$natural_names)
  profiles <- get_results(fit_mixed, "profiles")
  expect_reference(c(profiles$mean[order], sqrt(profiles$variance[order])),
                   unname(c(natural[names(natural) == "mean"],
                            natural[names(natural) == "sd"])),
                   reference = "msm", covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "means and standard deviations of y1", tolerance = 1e-4)
  responses <- get_results(fit_mixed, "responses")
  second <- responses[responses$indicator == "u2" & responses$category == "2", ]
  expect_reference(second$probability[match(order, second$profile)],
                   unname(natural[names(natural) == "prob"]), reference = "msm",
                   covers = c(covers, "get_results.multilpa_ct_lta()"),
                   quantity = "probability of the second category of u2",
                   tolerance = 1e-4)
  path <- get_viterbi(fit_mixed)
  expect_reference(match(path$profile, order), reference$decoding$fitted,
                   reference = "msm", covers = "get_viterbi()",
                   quantity = "Viterbi path with missing indicators", tolerance = 0)
  posterior <- get_results(fit_mixed, "assignments")
  expect_reference(
    unname(as.matrix(posterior[paste0("posterior_profile_", order)])),
    reference$decoding$posterior, reference = "msm",
    covers = c(covers, "get_results.multilpa_ct_lta()"),
    quantity = "posterior state probabilities, mixed indicators", tolerance = 1e-5)
})

test_that("Latent GOLD's continuous-time Markov models reach the same fits", {
  cases <- list(gaussian = fit_gaussian, mixed = fit_mixed)
  invisible(lapply(names(cases), function(case) {
    fit <- cases[[case]]
    stored <- latentgold$fit[latentgold$fit$case == case, ]
    expect_reference(as.numeric(logLik(fit)), stored$log_likelihood,
                     reference = "Latent GOLD",
                     covers = c("lta()", "logLik.multilpa_ct_lta()"),
                     quantity = sprintf("log likelihood (%s)", case), tolerance = 1e-4)
    expect_reference(length(coef(fit)), stored$n_parameters, reference = "Latent GOLD",
                     covers = c("lta()", "coef.multilpa_ct_lta()"),
                     quantity = sprintf("number of free parameters (%s)", case),
                     tolerance = 0)
    states <- latentgold$means[latentgold$means$case == case, ]
    order <- profile_of(fit, states$y1)
    terms <- latentgold$transition[latentgold$transition$case == case, ]
    base <- terms[terms$term == "1", ]
    # Latent GOLD's intercepts are the log intensities at g = 0.
    at_zero <- if (identical(case, "mixed")) {
      get_results(fit, "intensities", covariates = c(g = 0))
    } else get_results(fit, "intensities")
    ours <- log(as_matrix(at_zero, "intensity", order))[cbind(base$from, base$to)]
    expect_reference(ours, base$estimate, reference = "Latent GOLD",
                     covers = c("lta()", "get_results.multilpa_ct_lta()"),
                     quantity = sprintf("log intensities (%s)", case), tolerance = 1e-4)
  }))
  slopes <- latentgold$transition[latentgold$transition$case == "mixed" &
                                    latentgold$transition$term == "g", ]
  order <- profile_of(fit_mixed, latentgold$means$y1[latentgold$means$case == "mixed"])
  effects <- get_results(fit_mixed, "covariate_effects")
  expect_reference(as_matrix(effects, "estimate", order)[cbind(slopes$from, slopes$to)],
                   slopes$estimate, reference = "Latent GOLD",
                   covers = c("lta()", "get_results.multilpa_ct_lta()"),
                   quantity = "effects of g on the log intensities", tolerance = 1e-4)
  # Latent GOLD's standard errors of the transition parameters are those of
  # an information matrix without the second derivative of exp(Q d): adding
  # sum(N P'' / P) to latents' information gives Latent GOLD's 0.1023 and
  # 0.1173 for the two log intensities of `gaussian`, where latents and msm
  # (a finite-difference Hessian of the likelihood) both give 0.0988 and
  # 0.1197 (kit, latentgold/standard-error-cause.R). Every other standard
  # error of the listing equals latents' to its four decimals.
  expect_known_difference(
    as_matrix(effects, "standard_error", order)[cbind(slopes$from, slopes$to)],
    slopes$se, reference = "Latent GOLD",
    covers = c("lta()", "get_results.multilpa_ct_lta()"),
    quantity = "standard errors of the effects of g", tolerance = 1e-4,
    reason = paste(
      "Latent GOLD's information matrix for the intensity parameters leaves out",
      "the second derivative of the matrix exponential; latents differences its",
      "exact score, and agrees with msm's finite-difference Hessian to 1e-3",
      "relative. The two differ by up to 2% here."))
})

test_that("with one gap the model is depmixS4's discrete-time hidden Markov model", {
  skip_without_reference("depmixS4")
  items <- paste0("u", 1:4)
  fit <- lta(equal, items, id = "id", time = "time", n_profiles = 2,
             categorical = items, time_model = "continuous", n_starts = 4, seed = 1)
  # depmixS4's binomial family reads the items as 0 and 1.
  recoded <- equal
  recoded[items] <- lapply(equal[items], function(value) value - 1L)
  model <- depmixS4::depmix(
    lapply(items, function(item) stats::as.formula(paste(item, "~ 1"))),
    data = recoded, nstates = 2, ntimes = rep(5L, 500L),
    family = rep(list(stats::binomial()), 4L))
  # depmixS4's M step is a glm() weighted by posterior probabilities, which
  # warns of non-integer counts at every iteration, and its EM reports a
  # fall of 1e-11 at this tolerance; neither concerns the comparison.
  fitted <- withCallingHandlers(
    withr::with_seed(20261212, depmixS4::fit(
      model, verbose = FALSE,
      emcontrol = depmixS4::em.control(tol = 1e-12, crit = "absolute"))),
    warning = function(condition) {
      if (grepl("non-integer #successes|Log likelihood decreased",
                conditionMessage(condition))) invokeRestart("muffleWarning")
    })
  expect_reference(as.numeric(logLik(fit)), as.numeric(depmixS4::logLik(fitted)),
                   reference = "depmixS4",
                   covers = c("lta()", "logLik.multilpa_ct_lta()"),
                   quantity = "log likelihood on equally spaced occasions",
                   tolerance = 1e-4)
  theirs <- t(vapply(fitted@transition, function(row) row@parameters$coefficients,
                     numeric(2)))
  # depmixS4's states in latents' labels, by the probability of the first
  # item's second category.
  their_item <- vapply(fitted@response, function(state) {
    stats::plogis(state[[1L]]@parameters$coefficients[[1L]])
  }, numeric(1))
  responses <- get_results(fit, "responses")
  ours_item <- responses$probability[responses$indicator == "u1" &
                                       responses$category == "2"]
  order <- vapply(their_item, function(value) which.min(abs(ours_item - value)),
                  integer(1))
  expect_reference(as_matrix(get_results(fit, "transitions"), "probability", order),
                   theirs, reference = "depmixS4",
                   covers = c("lta()", "get_results.multilpa_ct_lta()"),
                   quantity = "transition probabilities over the one gap",
                   tolerance = 1e-3)
})
