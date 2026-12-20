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

# --- as.data.frame() of the fit, summary() and the summary's tables ---------
# The same stored msm and Latent GOLD fits, read through the other methods of
# the class, and three quantities derived here from msm's stored values by
# code that shares nothing with latents':
# * exp(Q t) of msm's intensity matrix by scaling and squaring of its Taylor
#   series (msm's pmatrix.msm() was stored at t = 1 and 2.5 only);
# * the stationary distribution of msm's Q, the solution of pi Q = 0 that
#   sums to one;
# * the relative entropy of msm's posterior state probabilities.
# Tolerances are those fixed at the head of the file (1e-4 on estimates and
# probabilities, 1e-3 relative on standard errors, 1e-6 on msm's log
# likelihood, 1e-4 on Latent GOLD's); the information criteria are 2 x the
# log likelihood's tolerance. Wald limits and statistics are formed from
# msm's estimate and standard error: the limit's tolerance is the
# estimate's plus 1.96 x 1e-3 x the largest standard error (0.4), 1e-3; a
# statistic's relative tolerance is the sum of the two relative ones, 2e-3.

# exp(matrix), base R: Taylor series of matrix / 2^10 to order 12, squared
# ten times.
matrix_exponential <- function(matrix) {
  scaled <- matrix / 2^10
  terms <- Reduce(function(term, order) term %*% scaled / order, seq_len(12L),
                  accumulate = TRUE, init = diag(nrow(matrix)))
  Reduce(function(power, step) power %*% power, seq_len(10L), Reduce(`+`, terms))
}
# The distribution pi with pi Q = 0 and sum(pi) = 1.
stationary_of <- function(intensity) {
  k <- nrow(intensity)
  qr.solve(rbind(t(intensity), rep(1, k)), c(rep(0, k), 1))
}
# One minus the entropy of the rows' posteriors over its largest value.
relative_entropy_of <- function(posterior) {
  1 + sum(ifelse(posterior > 0, posterior * log(posterior), 0)) /
    (nrow(posterior) * log(ncol(posterior)))
}
frame_covers <- c("lta()", "as.data.frame.multilpa_ct_lta()")
summary_covers <- c("lta()", "summary.multilpa_ct_lta()",
                    "get_results.summary_multilpa_ct_lta()")
summary_frame_covers <- c("lta()", "summary.multilpa_ct_lta()",
                          "as.data.frame.summary_multilpa_ct_lta()")

test_that("two Gaussian indicators: the tables of as.data.frame() are msm's", {
  reference <- msm_reference$gaussian
  order <- profile_of(fit_gaussian, c(0, 2))
  expect_reference(as_matrix(as.data.frame(fit_gaussian), "probability", order),
                   reference$transition_1, reference = "msm", covers = frame_covers,
                   quantity = "transition probabilities over one unit of time (the default table)",
                   tolerance = 1e-4)
  expect_reference(as_matrix(as.data.frame(fit_gaussian, what = "transitions", interval = 2.5),
                             "probability", order),
                   reference$transition_2_5, reference = "msm", covers = frame_covers,
                   quantity = "transition probabilities over 2.5 units of time",
                   tolerance = 1e-4)
  several <- as.data.frame(fit_gaussian, what = "transitions", interval = c(0.3, 7))
  invisible(lapply(c(0.3, 7), function(gap) {
    expect_reference(as_matrix(several[several$interval == gap, ], "probability", order),
                     matrix_exponential(reference$intensity * gap), reference = "msm",
                     covers = frame_covers, tolerance = 1e-4,
                     quantity = sprintf(paste("transition probabilities over %s units of time,",
                                              "the exponential of msm's intensity matrix"), gap))
  }))
  intensities <- as.data.frame(fit_gaussian, what = "intensities", diagonal = TRUE)
  expect_reference(as_matrix(intensities, "intensity", order), reference$intensity,
                   reference = "msm", covers = frame_covers, tolerance = 1e-4,
                   quantity = "intensity matrix with its diagonal")
  expect_reference(as_matrix(intensities, "standard_error", order), reference$intensity_se,
                   reference = "msm", covers = frame_covers, tolerance = 1e-3,
                   measure = "relative",
                   quantity = "standard errors of the intensity matrix with its diagonal")
  sojourn <- as.data.frame(fit_gaussian, what = "sojourn")
  expect_reference(sojourn$mean_time[order], reference$sojourn$estimate, reference = "msm",
                   covers = frame_covers, quantity = "mean sojourn times", tolerance = 1e-3)
  expect_reference(sojourn$standard_error[order], reference$sojourn$standard_error,
                   reference = "msm", covers = frame_covers, tolerance = 1e-3,
                   measure = "relative", quantity = "standard errors of the mean sojourn times")
  expect_reference(as.data.frame(fit_gaussian, what = "initial")$probability[order],
                   reference$initial, reference = "msm", covers = frame_covers,
                   quantity = "initial probabilities", tolerance = 1e-4)
  expect_reference(as.data.frame(fit_gaussian, what = "stationary")$probability[order],
                   stationary_of(reference$intensity), reference = "msm",
                   covers = frame_covers, tolerance = 1e-4,
                   quantity = "stationary distribution of msm's intensity matrix")
  coefficients <- as.data.frame(fit_gaussian, what = "coefficients")
  rows <- coefficients[match(sprintf("log_intensity.%d->%d", order, rev(order)),
                             coefficients$parameter), ]
  theirs <- reference$log_intensity
  expect_reference(rows$estimate, theirs$estimate, reference = "msm", covers = frame_covers,
                   quantity = "log intensities (coefficient table)", tolerance = 1e-4)
  expect_reference(rows$standard_error, theirs$standard_error, reference = "msm",
                   covers = frame_covers, tolerance = 1e-3, measure = "relative",
                   quantity = "standard errors of the log intensities (coefficient table)")
  expect_reference(rows$statistic, theirs$estimate / theirs$standard_error, reference = "msm",
                   covers = frame_covers, tolerance = 2e-3, measure = "relative",
                   quantity = "Wald statistics of the log intensities")
  expect_reference(c(rows$conf_low, rows$conf_high),
                   c(theirs$estimate - stats::qnorm(0.975) * theirs$standard_error,
                     theirs$estimate + stats::qnorm(0.975) * theirs$standard_error),
                   reference = "msm", covers = frame_covers, tolerance = 1e-3,
                   quantity = "95% Wald limits of the log intensities")
  posteriors <- as.data.frame(fit_gaussian, what = "posteriors")
  expect_reference(
    vapply(order, function(profile) posteriors$posterior[posteriors$profile == profile],
           numeric(nrow(gaussian))) |> unname(),
    reference$decoding$posterior, reference = "msm", covers = frame_covers,
    quantity = "posterior state probabilities, long table", tolerance = 1e-5)
  # The entropy of 1800 posteriors each within 1e-5 of msm's: 1e-4.
  expect_reference(as.data.frame(fit_gaussian, what = "entropy")$relative_entropy,
                   relative_entropy_of(reference$decoding$posterior), reference = "msm",
                   covers = frame_covers, tolerance = 1e-4,
                   quantity = "relative entropy of msm's posterior state probabilities")
})

test_that("two Gaussian indicators: summary() and its tables are msm's and Latent GOLD's", {
  reference <- msm_reference$gaussian
  order <- profile_of(fit_gaussian, c(0, 2))
  result <- summary(fit_gaussian, interval = 2.5)
  expect_reference(as_matrix(as.data.frame(result), "probability", order),
                   reference$transition_2_5, reference = "msm", covers = summary_frame_covers,
                   quantity = "transition probabilities over 2.5 units of time (summary)",
                   tolerance = 1e-4)
  expect_reference(as_matrix(get_results(result, "transitions"), "probability", order),
                   reference$transition_2_5, reference = "msm", covers = summary_covers,
                   quantity = "transition probabilities over 2.5 units of time (summary table)",
                   tolerance = 1e-4)
  intensities <- get_results(result, "intensities")
  expect_reference(off_diagonal(as_matrix(intensities, "intensity", order)),
                   off_diagonal(reference$intensity), reference = "msm",
                   covers = summary_covers, quantity = "transition intensities (summary)",
                   tolerance = 1e-4)
  expect_reference(off_diagonal(as_matrix(intensities, "standard_error", order)),
                   off_diagonal(reference$intensity_se), reference = "msm",
                   covers = summary_covers, tolerance = 1e-3, measure = "relative",
                   quantity = "standard errors of the intensities (summary)")
  sojourn <- get_results(result, "sojourn")
  expect_reference(sojourn$mean_time[order], reference$sojourn$estimate, reference = "msm",
                   covers = summary_covers, quantity = "mean sojourn times (summary)",
                   tolerance = 1e-3)
  expect_reference(sojourn$standard_error[order], reference$sojourn$standard_error,
                   reference = "msm", covers = summary_covers, tolerance = 1e-3,
                   measure = "relative",
                   quantity = "standard errors of the mean sojourn times (summary)")
  expect_reference(get_results(result, "initial")$probability[order], reference$initial,
                   reference = "msm", covers = summary_covers,
                   quantity = "initial probabilities (summary)", tolerance = 1e-4)
  expect_reference(get_results(result, "stationary")$probability[order],
                   stationary_of(reference$intensity), reference = "msm",
                   covers = summary_covers, tolerance = 1e-4,
                   quantity = "stationary distribution of msm's intensity matrix (summary)")
  profiles <- get_results(result, "profiles")
  ours <- unlist(lapply(order, function(profile) {
    rows <- profiles[profiles$profile == profile, ]
    as.vector(rbind(rows$mean, sqrt(rows$variance)))
  }))
  expect_reference(ours, reference$natural[3:10], reference = "msm", covers = summary_covers,
                   quantity = "means and standard deviations of the indicators (summary)",
                   tolerance = 1e-4)
  expect_reference(get_results(result, "entropy")$relative_entropy,
                   relative_entropy_of(reference$decoding$posterior), reference = "msm",
                   covers = summary_covers, tolerance = 1e-4,
                   quantity = "relative entropy of msm's posterior state probabilities (summary)")
  # The fit statistics: the summary's own fields and its two tables. The
  # criteria are formed from msm's log likelihood and parameter count with
  # the 300 units (BIC of the groups) and the 1800 observations.
  n_units <- length(unique(gaussian$id))
  theirs <- c(log_likelihood = reference$log_likelihood,
              aic = -2 * reference$log_likelihood + 2 * reference$n_parameters,
              bic = -2 * reference$log_likelihood + reference$n_parameters * log(n_units),
              bic_individual = -2 * reference$log_likelihood +
                reference$n_parameters * log(nrow(gaussian)))
  statistics <- c("log_likelihood", "aic", "bic", "bic_individual")
  fit_table <- get_results(result, "fit")
  criteria <- get_results(result, "information_criteria")
  expect_reference(unlist(result[statistics]), theirs, reference = "msm",
                   covers = c("lta()", "summary.multilpa_ct_lta()"), tolerance = 2e-6,
                   key = statistics,
                   quantity = "log likelihood and information criteria (summary's fields)")
  expect_reference(unlist(fit_table[statistics]), theirs, reference = "msm",
                   covers = summary_covers, tolerance = 2e-6, key = statistics,
                   quantity = "log likelihood and information criteria (summary's fit table)")
  expect_reference(unlist(criteria[c("log_likelihood", "aic", "bic_groups", "bic_individual")]),
                   theirs, reference = "msm", covers = summary_covers, tolerance = 2e-6,
                   key = statistics,
                   quantity = "log likelihood and information criteria (summary's criteria table)")
  expect_reference(c(result$n_parameters, fit_table$n_parameters, criteria$n_parameters),
                   rep(reference$n_parameters, 3L), reference = "msm", covers = summary_covers,
                   quantity = "number of free parameters (summary)", tolerance = 0)
  stored <- latentgold$fit[latentgold$fit$case == "gaussian", ]
  expect_reference(c(fit_table$log_likelihood, fit_table$n_parameters),
                   c(stored$log_likelihood, stored$n_parameters), reference = "Latent GOLD",
                   covers = summary_covers, tolerance = 1e-4,
                   key = c("log likelihood", "free parameters"),
                   quantity = "log likelihood and number of parameters (summary, gaussian)")
})

test_that("mixed indicators with a covariate: summary() and as.data.frame() are msm's and Latent GOLD's", {
  reference <- msm_reference$mixed
  order <- profile_of(fit_mixed, c(-2, 0, 2))
  natural <- stats::setNames(reference$natural, reference$natural_names)
  errors <- stats::setNames(reference$standard_errors, reference$estimate_names)
  at_one <- summary(fit_mixed, covariates = c(g = 1))
  expect_reference(off_diagonal(as_matrix(get_results(at_one, "intensities"), "intensity", order)),
                   off_diagonal(reference$intensity_g1), reference = "msm",
                   covers = summary_covers, quantity = "intensities at g = 1 (summary)",
                   tolerance = 1e-4)
  expect_reference(off_diagonal(as_matrix(
                     as.data.frame(fit_mixed, what = "intensities", covariates = c(g = 0)),
                     "intensity", order)),
                   off_diagonal(reference$intensity_g0), reference = "msm",
                   covers = frame_covers, quantity = "intensities at g = 0 (as.data.frame)",
                   tolerance = 1e-4)
  expect_reference(as_matrix(as.data.frame(at_one), "probability", order),
                   matrix_exponential(reference$intensity_g1), reference = "msm",
                   covers = summary_frame_covers, tolerance = 1e-4,
                   quantity = paste("transition probabilities over one unit of time at g = 1,",
                                    "the exponential of msm's intensity matrix"))
  expect_reference(as_matrix(as.data.frame(fit_mixed, what = "transitions", interval = 3,
                                           covariates = c(g = 0)), "probability", order),
                   matrix_exponential(reference$intensity_g0 * 3), reference = "msm",
                   covers = frame_covers, tolerance = 1e-4,
                   quantity = paste("transition probabilities over three units of time at g = 0,",
                                    "the exponential of msm's intensity matrix"))
  # A sojourn time is one over the rate of leaving, 1.1 to 1.7 here: 1e-3,
  # as for the Gaussian fit.
  expect_reference(get_results(at_one, "sojourn")$mean_time[order],
                   -1 / diag(reference$intensity_g1), reference = "msm",
                   covers = summary_covers, tolerance = 1e-3,
                   quantity = "mean sojourn times at g = 1, from msm's intensity matrix")
  expect_reference(get_results(at_one, "stationary")$probability[order],
                   stationary_of(reference$intensity_g1), reference = "msm",
                   covers = summary_covers, tolerance = 1e-4,
                   quantity = "stationary distribution at g = 1, of msm's intensity matrix")
  expect_reference(get_results(at_one, "initial")$probability[order], reference$initial,
                   reference = "msm", covers = summary_covers,
                   quantity = "initial probabilities (summary, mixed)", tolerance = 1e-4)
  effects <- get_results(at_one, "covariate_effects")
  slope <- reference$slope
  cells <- function(column) off_diagonal(as_matrix(effects, column, order))
  expect_reference(cells("estimate"), slope$estimate, reference = "msm",
                   covers = summary_covers, tolerance = 1e-4,
                   quantity = "effects of g on the log intensities (summary)")
  expect_reference(cells("standard_error"), slope$standard_error, reference = "msm",
                   covers = summary_covers, tolerance = 1e-3, measure = "relative",
                   quantity = "standard errors of the effects of g (summary)")
  expect_reference(cells("hazard_ratio"), exp(slope$estimate), reference = "msm",
                   covers = summary_covers, tolerance = 2e-4,
                   quantity = "hazard ratios of g (summary)")
  expect_reference(c(cells("conf_low"), cells("conf_high")),
                   c(slope$estimate - stats::qnorm(0.975) * slope$standard_error,
                     slope$estimate + stats::qnorm(0.975) * slope$standard_error),
                   reference = "msm", covers = summary_covers, tolerance = 1e-3,
                   quantity = "95% Wald limits of the effects of g (summary)")
  expect_reference(cells("p_value"),
                   2 * stats::pnorm(-abs(slope$estimate / slope$standard_error)),
                   reference = "msm", covers = summary_covers, tolerance = 1e-3,
                   quantity = "p-values of the effects of g (summary)")
  slopes <- latentgold$transition[latentgold$transition$case == "mixed" &
                                    latentgold$transition$term == "g", ]
  lg_order <- profile_of(fit_mixed, latentgold$means$y1[latentgold$means$case == "mixed"])
  expect_reference(as_matrix(effects, "estimate", lg_order)[cbind(slopes$from, slopes$to)],
                   slopes$estimate, reference = "Latent GOLD", covers = summary_covers,
                   quantity = "effects of g on the log intensities (summary)", tolerance = 1e-4)
  base <- latentgold$transition[latentgold$transition$case == "mixed" &
                                  latentgold$transition$term == "1", ]
  at_zero <- as.data.frame(fit_mixed, what = "intensities", covariates = c(g = 0))
  expect_reference(log(as_matrix(at_zero, "intensity", lg_order))[cbind(base$from, base$to)],
                   base$estimate, reference = "Latent GOLD", covers = frame_covers,
                   quantity = "log intensities at g = 0 (as.data.frame)", tolerance = 1e-4)
  profiles <- get_results(at_one, "profiles")
  expect_reference(c(profiles$mean[order], sqrt(profiles$variance[order])),
                   unname(c(natural[names(natural) == "mean"], natural[names(natural) == "sd"])),
                   reference = "msm", covers = summary_covers, tolerance = 1e-4,
                   quantity = "means and standard deviations of y1 (summary)")
  expect_reference(profiles$standard_error[order], unname(errors[names(errors) == "mean"]),
                   reference = "msm", covers = summary_covers, tolerance = 1e-3,
                   measure = "relative", quantity = "standard errors of the means of y1 (summary)")
  responses <- get_results(at_one, "responses")
  # msm's three probabilities of u1 in each state, in category order (the
  # baseline category's among them), then the next state's.
  first <- responses[responses$indicator == "u1", ]
  ours <- unlist(lapply(order, function(profile) {
    rows <- first[first$profile == profile, ]
    rows$probability[order(rows$category)]
  }))
  expect_reference(ours, unname(natural[names(natural) %in% c("pbase", "p")]),
                   reference = "msm", covers = summary_covers, tolerance = 1e-4,
                   quantity = "probabilities of the three categories of u1 (summary)")
  second <- responses[responses$indicator == "u2" & responses$category == "2", ]
  expect_reference(second$probability[match(order, second$profile)],
                   unname(natural[names(natural) == "prob"]), reference = "msm",
                   covers = summary_covers, tolerance = 1e-4,
                   quantity = "probability of the second category of u2 (summary)")
  fit_table <- get_results(at_one, "fit")
  expect_reference(c(at_one$log_likelihood, fit_table$log_likelihood),
                   rep(reference$log_likelihood, 2L), reference = "msm",
                   covers = summary_covers, tolerance = 1e-6,
                   quantity = "log likelihood (summary's field and fit table, mixed)")
  stored <- latentgold$fit[latentgold$fit$case == "mixed", ]
  expect_reference(c(fit_table$log_likelihood, fit_table$n_parameters),
                   c(stored$log_likelihood, stored$n_parameters), reference = "Latent GOLD",
                   covers = summary_covers, tolerance = 1e-4,
                   key = c("log likelihood", "free parameters"),
                   quantity = "log likelihood and number of parameters (summary, mixed)")
  posteriors <- as.data.frame(fit_mixed, what = "posteriors")
  expect_reference(
    vapply(order, function(profile) posteriors$posterior[posteriors$profile == profile],
           numeric(nrow(mixed))) |> unname(),
    reference$decoding$posterior, reference = "msm", covers = frame_covers,
    quantity = "posterior state probabilities, long table (mixed)", tolerance = 1e-5)
})
