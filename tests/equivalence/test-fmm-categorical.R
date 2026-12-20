# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# fmm() with categorical, ordinal and count indicators (factor mixture models
# by numerical integration over one factor: mixture IRT, the mixed Rasch
# model, the random-effect latent class model) against stored references
# from the kit equivalence/fmm-categorical/ (2026-12-12), written to fixtures/
# by fixtures/make-fmm-categorical.R. Nothing here runs a reference program.
#
# * Mplus 9.1.1 (full licence), INTEGRATION = 100, MLR, SAVEDATA: RESULTS:
#   ex7.27 mixture IRT (the User's Guide data), mixed Rasch and equal
#   thresholds on the same data, the dentistry random-effect latent class
#   model, and the seeded mixed data with cumulative-logit ordinal, binary
#   and Poisson indicators.
# * Latent GOLD 6.1, 100 nodes: the same three ex7.27 models, dentistry, and
#   the mixed data with adjacent-category ordinal indicators.
# * randomLCA 1.1.5 (constload = FALSE, 61 nodes, no penalty): dentistry.
# * JStats f45cb6099 (read, not run): ex7.27's converged-integral maximum.
# * The posted User's Guide outputs of ex7.27 (15-point rule), recorded as
#   known differences.
#
# Tolerances, fixed with the kit before this file was written:
# * Latent GOLD integrates with 100 nodes and stops at 1e-12; latents settles
#   its integral to 1e-9 per observed value. Log likelihood 1e-4.
# * randomLCA uses 61 adaptive nodes: 1e-3. JStats: 1e-5 (it states
#   -8193.987979 to six decimals; its 41- and 81-node integrals agree to 1e-6).
# * Mplus maximizes its own 100-point rectangular rule, whose error at these
#   models is up to 0.004 (ex7.27) and 0.08 (dentistry, a loading of 3.6):
#   its log likelihood is a known difference. The check that the two
#   programs reach the same maximum is latents' integral at Mplus's
#   estimates (641 nodes), equal to latents' maximum to 1e-4 (ex7.27, mixed)
#   and 1e-3 (dentistry); estimates 0.01 on fmm()'s scale (logits,
#   thresholds, loadings, log factor variances; Mplus's rule moves them),
#   MLR standard errors 2% relative, Mplus's MLR errors carrying no
#   n / (n - 1) factor (latents' robust errors are CR1).

latentgold <- reference_fixture("fixtures/fmm-categorical-latentgold.json")
mplus <- reference_fixture("fixtures/fmm-categorical-mplus.json")
randomlca <- reference_fixture("fixtures/fmm-categorical-randomlca.json")

ex727 <- utils::read.table(reference_data("data/fmm-categorical-ex727.dat"), header = TRUE)
dentistry <- utils::read.table(reference_data("data/fmm-categorical-dentistry.dat"), header = TRUE)
mixed <- utils::read.table(reference_data("data/fmm-categorical-mixed.dat"), header = TRUE)
items <- paste0("u", 1:8)
teeth <- paste0("V", 1:5)
search <- list(n_starts = 4, n_screen = 20, seed = 1)

fit_cat <- function(data, vars, ...) {
  quietly(do.call(fmm, c(list(data = data, vars = vars, n_profiles = 2), list(...), search)))
}
fits <- list(
  ex727_irt = fit_cat(ex727, items, loadings = "varying", factor_variances = "varying",
                      categorical = items),
  ex727_rasch = fit_cat(ex727, items, loadings = "rasch", factor_variances = "varying",
                        categorical = items),
  ex727_equal = fit_cat(ex727, items, intercepts = "equal", factor_variances = "varying",
                        categorical = items),
  dentistry = fit_cat(dentistry, teeth, categorical = teeth),
  mixed = fit_cat(mixed, c("o1", "o2", "o3", "b1", "b2", "c1"), categorical = c("b1", "b2"),
                  ordinal = c("o1", "o2", "o3"), count = "c1", ordinal_model = "cumulative"),
  mixed_adjacent = fit_cat(mixed, c("o1", "o2", "o3", "b1", "b2", "c1"),
                           categorical = c("b1", "b2"), ordinal = c("o1", "o2", "o3"),
                           count = "c1"))
log_likelihoods <- function(cases) {
  data.frame(case = cases,
             log_likelihood = vapply(cases, function(case) as.numeric(logLik(fits[[case]])),
                                     numeric(1)))
}
# The fit's values in the profile order of a reference vector: the order
# nearer the reference. The other order is a function of the parameters (the
# profiles change places; with shared thresholds the second profile's factor
# becomes the reference, f' = f - alpha_2, so every threshold moves by its
# loading times alpha_2, a count's intercept the other way, and the free
# factor mean becomes -alpha_2), so its standard errors are the delta
# method's, from the fit's covariance and the Jacobian of that function.
aligned <- function(fit, reference, vcov_type = "observed") {
  spec <- fit$spec
  theta <- coef(fit)
  swap <- function(point) {
    parameters <- latents:::.fmc_unpack(point, spec)
    shift <- parameters$means[2]
    latents:::.fmc_pack(spec, list(
      pi = rev(exp(parameters$log_pi)),
      thresholds = lapply(seq_along(parameters$thresholds), function(item) {
        block <- parameters$thresholds[[item]]
        if (identical(spec$intercepts, "equal")) {
          sign <- if (identical(spec$family[item], "count")) 1 else -1
          return(block + sign * parameters$loadings[1, item] * shift)
        }
        block[2:1, , drop = FALSE]
      }),
      loadings = parameters$loadings[2:1, , drop = FALSE],
      means = rev(parameters$means) - shift, variances = rev(parameters$variances)))
  }
  covariance <- vcov(fit, type = vcov_type)
  swapped <- swap(theta)
  if (sum((swapped - reference)^2) < sum((theta - reference)^2)) {
    jacobian <- latents:::.inference_numeric_jacobian(swap, theta,
                                                      scale = sqrt(diag(covariance)))
    covariance <- jacobian %*% covariance %*% t(jacobian)
    theta <- swapped
  }
  data.frame(parameter = names(theta), estimate = unname(theta),
             standard_error = sqrt(diag(covariance)))
}

# The swap's Jacobian is checked where it is known: the logit changes sign,
# the profiles' own parameters change places with their errors, and with
# shared thresholds the errors are not a permutation of the old ones.
test_that("the aligned order carries the delta method's standard errors", {
  errors <- function(fit, vcov_type = "observed") {
    table <- get_results(fit, "coefficients", vcov_type = vcov_type)
    stats::setNames(table$standard_error, table$parameter)
  }
  reversed <- function(fit) {
    reference <- coef(fit)
    counterpart <- sub("profile_0", "profile_2", sub("profile_2", "profile_1",
                                                      sub("profile_1", "profile_0", names(reference))))
    counterpart[names(reference) == "logit.profile_2"] <- "logit.profile_2"
    list(reference = stats::setNames(reference[counterpart] *
                                       ifelse(names(reference) == "logit.profile_2", -1, 1),
                                     names(reference)), counterpart = counterpart)
  }
  # Profile-specific parameters: the swap is a permutation, errors with it.
  target <- reversed(fits$dentistry)
  moved <- aligned(fits$dentistry, target$reference)
  expect_equal(moved$estimate, unname(target$reference), tolerance = 1e-10)
  expect_equal(moved$standard_error, unname(errors(fits$dentistry)[target$counterpart]),
               tolerance = 1e-6)
  # Shared thresholds: the new free mean is minus the old one, with its
  # error; a re-anchored threshold's error is that of tau - lambda alpha_2.
  fit <- fits$ex727_equal
  theta <- coef(fit)
  alpha <- theta[["factor_mean.profile_2"]]
  parameters <- latents:::.fmc_unpack(theta, fit$spec)
  target <- theta
  target["factor_mean.profile_2"] <- -alpha
  target["logit.profile_2"] <- -theta[["logit.profile_2"]]
  cut <- "threshold.shared.u2.1"
  target[grepl("^threshold", names(theta))] <- theta[grepl("^threshold", names(theta))] -
    parameters$loadings[1, ] * alpha
  variances <- grepl("^log_factor_variance", names(theta))
  target[variances] <- rev(theta[variances])
  moved <- aligned(fit, target)
  expect_equal(moved$estimate, unname(target), tolerance = 1e-10)
  covariance <- vcov(fit)
  gradient <- stats::setNames(numeric(length(theta)), names(theta))
  gradient[cut] <- 1
  gradient["loading.shared.u2"] <- -alpha
  gradient["factor_mean.profile_2"] <- -parameters$loadings[1, 2]
  by_name <- stats::setNames(moved$standard_error, moved$parameter)
  expect_equal(by_name[[cut]], sqrt(drop(gradient %*% covariance %*% gradient)),
               tolerance = 1e-6)
  expect_equal(by_name[["factor_mean.profile_2"]], errors(fit)[["factor_mean.profile_2"]],
               tolerance = 1e-6)
  expect_false(anyNA(moved$standard_error))
})

test_that("fmm() reaches Latent GOLD's maximum on every categorical factor mixture", {
  cases <- c("ex727_irt", "ex727_rasch", "ex727_equal", "dentistry", "mixed_adjacent")
  expected <- data.frame(case = cases,
                         log_likelihood = unlist(latentgold$log_likelihood[cases]))
  expect_reference(log_likelihoods(cases), expected, reference = latentgold,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   quantity = "log likelihood, five categorical factor mixtures", tolerance = 1e-4,
                   key = "case")
})

test_that("the random-effect latent class model reaches randomLCA's maximum", {
  expect_reference(log_likelihoods("dentistry"),
                   data.frame(case = "dentistry", log_likelihood = randomlca$log_likelihood),
                   reference = randomlca,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   quantity = "log likelihood, dentistry, randomLCA(random = TRUE, constload = FALSE)",
                   tolerance = 1e-3, key = "case")
})

test_that("ex7.27 reaches the converged-integral maximum JStats states", {
  expect_reference(log_likelihoods("ex727_irt"),
                   data.frame(case = "ex727_irt", log_likelihood = -8193.987979),
                   reference = "independent:JStats f45cb6099",
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   quantity = "log likelihood, Mplus UG ex7.27 mixture IRT", tolerance = 1e-5,
                   key = "case",
                   note = "tests/stats/latent/latent-kernel-factor-numerical-equivalence.test.ts, lines 62-66")
})

# latents' integral (641 nodes) at Mplus's estimates.
at_mplus <- function(cases) {
  data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
    reference <- unlist(mplus$cases[[case]]$estimates)
    latents:::.fmc_at(reference, fits[[case]]$spec, fits[[case]]$design,
                      latents:::.quadrature_rule(641), scores = FALSE)$log_likelihood
  }, numeric(1)))
}
# Dentistry's steepest loading (3.6, item V4) is not resolved by Mplus's
# 100-point rectangular rule: Mplus maximizes a likelihood 0.08 away from the
# integral, and its estimates move by up to 0.077 (Latent GOLD's agree with
# latents' to 1.2e-5). It is compared as a known difference.
close_cases <- c("ex727_irt", "ex727_rasch", "ex727_equal", "mixed")

test_that("fmm() and Mplus reach the same maxima; Mplus's log likelihood carries its rule's error", {
  cases <- names(mplus$cases)
  expect_reference(log_likelihoods(close_cases), at_mplus(close_cases), reference = mplus,
                   covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                   quantity = "log likelihood at the maximum against latents' integral at Mplus's estimates",
                   tolerance = 1e-4, key = "case",
                   note = "both sides are latents' integral (641 nodes); the points are latents' and Mplus's estimates")
  expect_known_difference(log_likelihoods("dentistry"), at_mplus("dentistry"), reference = mplus,
                          covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                          quantity = "log likelihood at the maximum against latents' integral at Mplus's estimates, dentistry",
                          tolerance = 1e-4, key = "case",
                          reason = paste("Mplus's 100-point rectangular rule does not resolve the loading",
                                         "of 3.6; its maximum is 0.003 below the integral's (Latent GOLD",
                                         "and randomLCA reach latents' maximum)."))
  expect_reference(data.frame(case = cases, n_parameters = vapply(cases, function(case) {
    fits[[case]]$n_parameters
  }, numeric(1))), data.frame(case = cases, n_parameters = vapply(cases, function(case) {
    as.numeric(mplus$cases[[case]]$n_parameters)
  }, numeric(1))), reference = mplus, covers = "fmm()",
  quantity = "number of free parameters", tolerance = 0, key = "case")
  expect_known_difference(log_likelihoods(cases),
                          data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
                            mplus$cases[[case]]$log_likelihood
                          }, numeric(1))), reference = mplus,
                          covers = c("fmm()", "logLik.latents_fmm_categorical()"),
                          quantity = "log likelihood printed by Mplus (INTEGRATION = 100)",
                          tolerance = 1e-4, key = "case",
                          reason = paste("Mplus maximizes its 100-point rectangular rule, whose error",
                                         "here reaches 0.08 (dentistry); latents settles the integral."))
})

test_that("fmm()'s estimates and robust errors agree with Mplus", {
  compared <- lapply(close_cases, function(case) {
    reference <- unlist(mplus$cases[[case]]$estimates)
    ours <- aligned(fits[[case]], reference, "robust")
    n <- fits[[case]]$n_observations
    list(estimates = data.frame(key = paste(case, ours$parameter), estimate = ours$estimate),
         expected = data.frame(key = paste(case, names(reference)), estimate = unname(reference)),
         errors = if (!is.null(mplus$cases[[case]]$standard_errors)) {
           data.frame(key = paste(case, ours$parameter),
                      se = ours$standard_error * sqrt((n - 1) / n))
         },
         expected_errors = if (!is.null(mplus$cases[[case]]$standard_errors)) {
           se <- unlist(mplus$cases[[case]]$standard_errors)
           data.frame(key = paste(case, names(se)), se = unname(se))
         })
  })
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  expect_reference(bind("estimates"), bind("expected"), reference = mplus,
                   covers = c("fmm()", "get_results.latents_fmm_categorical()",
                              "coef.latents_fmm_categorical()",
                              "as.data.frame.latents_fmm_categorical()"),
                   quantity = "estimates on fmm()'s scale", tolerance = 0.01, key = "key")
  expect_reference(bind("errors"), bind("expected_errors"), reference = mplus,
                   covers = c("get_results.latents_fmm_categorical()",
                              "vcov.latents_fmm_categorical()"),
                   quantity = "robust (MLR) standard errors", tolerance = 0.02,
                   measure = "relative", key = "key",
                   note = "latents' robust errors times sqrt((n - 1) / n): Mplus's MLR has no CR1 factor")
})

test_that("Mplus's posted ex7.27 log likelihoods are those of its 15-point rule", {
  expect_known_difference(
    data.frame(output = c("Mplus 8, STARTS = 50 5", "Mplus 9.1.1, STARTS = 400 100"),
               log_likelihood = as.numeric(logLik(fits$ex727_irt))),
    data.frame(output = c("Mplus 8, STARTS = 50 5", "Mplus 9.1.1, STARTS = 400 100"),
               log_likelihood = c(mplus$posted$mplus8, mplus$posted$mplus911)),
    reference = "published:Mplus User's Guide ex7.27",
    covers = c("fmm()", "logLik.latents_fmm_categorical()"),
    quantity = "log likelihood, posted User's Guide outputs", tolerance = 1e-4, key = "output",
    reason = paste("Both outputs integrate with Mplus's default 15-point rule. Mplus 8's maximum is",
                   "the rule's error (0.001) below the integral's; Mplus 9.1.1's search found a",
                   "point where the rule overstates the integral by 1.45 (latents' integral there",
                   "is -8194.2504, below the maximum)."))
})

# ---- summary(), its tables and nobs() ---------------------------------------
#
# The same fits through the methods of the fit. Latent GOLD's listing states
# the number of cases, Npar, LL and the criteria based on LL (four decimals;
# fixtures/fmm-categorical-latentgold-statistics.json); Mplus's output the
# number of observations (fixtures/fmm-categorical-mplus-observations.json).
# Both were read from the listings of the kit equivalence/fmm-categorical.
# The criteria are -2 LL + penalty: twice the log likelihood's tolerance
# (1e-4) plus half a unit of the fourth decimal.

latentgold_statistics <- reference_fixture("fixtures/fmm-categorical-latentgold-statistics.json")
mplus_observations <- reference_fixture("fixtures/fmm-categorical-mplus-observations.json")

test_that("summary() carries Latent GOLD's statistics", {
  covers <- c("fmm()", "summary.latents_fmm_categorical()")
  printed <- latentgold_statistics$statistics
  summaries <- lapply(stats::setNames(nm = printed$case), function(case) summary(fits[[case]]))
  of <- function(field) vapply(summaries, function(s) as.numeric(s[[field]]), numeric(1))
  expect_s3_class(summaries[[1L]], "summary_latents_fmm_categorical")
  expect_reference(data.frame(case = printed$case, log_likelihood = of("log_likelihood")),
                   printed[c("case", "log_likelihood")], reference = latentgold_statistics,
                   covers = covers, quantity = "log likelihood in summary()",
                   tolerance = 1e-4 + 5e-5, key = "case")
  expect_reference(data.frame(case = printed$case, aic = of("aic"), bic = of("bic"),
                              sabic = of("sabic")),
                   printed[c("case", "aic", "bic", "sabic")], reference = latentgold_statistics,
                   covers = covers, quantity = "AIC, BIC and SABIC in summary()",
                   tolerance = 2e-4 + 5e-5, key = "case")
  expect_reference(data.frame(case = printed$case, n_parameters = of("n_parameters"),
                              n_observations = of("n_observations")),
                   data.frame(case = printed$case, n_parameters = printed$n_parameters,
                              n_observations = printed$n_cases),
                   reference = latentgold_statistics, covers = covers,
                   quantity = "free parameters and cases in summary()", tolerance = 0, key = "case")
})

test_that("the tables of a summary carry Mplus's class shares and Latent GOLD's fit", {
  covers <- c("fmm()", "get_results.summary_latents_fmm_categorical()")
  # The shares in increasing order do not depend on the numbering of the
  # classes: plogis() of Mplus's class logit and its complement. The slope of
  # plogis() is at most 1/4: a quarter of the estimates' tolerance.
  shares <- lapply(close_cases, function(case) {
    logit <- mplus$cases[[case]]$estimates[["logit.profile_2"]]
    table <- get_results(summary(fits[[case]]), "profile_probabilities")
    list(ours = data.frame(key = paste(case, c("smaller", "larger")),
                           share = sort(table$probability)),
         theirs = data.frame(key = paste(case, c("smaller", "larger")),
                             share = sort(c(stats::plogis(logit), 1 - stats::plogis(logit)))))
  })
  expect_reference(do.call(rbind, lapply(shares, `[[`, "ours")),
                   do.call(rbind, lapply(shares, `[[`, "theirs")), reference = mplus,
                   covers = covers, quantity = "class shares in the summary's profile_probabilities",
                   tolerance = 0.01 / 4, key = "key")
  printed <- latentgold_statistics$statistics
  tables <- lapply(stats::setNames(nm = printed$case), function(case) {
    get_results(summary(fits[[case]]), "fit")
  })
  expect_reference(data.frame(case = printed$case,
                              log_likelihood = vapply(tables, function(t) t$log_likelihood, numeric(1))),
                   printed[c("case", "log_likelihood")], reference = latentgold_statistics,
                   covers = covers, quantity = "log likelihood in the summary's fit table",
                   tolerance = 1e-4 + 5e-5, key = "case")
  expect_reference(data.frame(case = printed$case,
                              n_parameters = vapply(tables, function(t) as.numeric(t$n_parameters), numeric(1))),
                   data.frame(case = printed$case, n_parameters = printed$n_parameters),
                   reference = latentgold_statistics, covers = covers,
                   quantity = "free parameters in the summary's fit table", tolerance = 0,
                   key = "case")
})

test_that("as.data.frame() of a summary carries Mplus's estimates and robust errors", {
  covers <- c("fmm()", "as.data.frame.summary_latents_fmm_categorical()")
  # The coefficient table is in the fit's own numbering of the profiles.
  # Where every parameter belongs to one profile, the other numbering is the
  # same rows under the other profile's names with the class logit's sign
  # changed: Mplus's values are put under the fit's names that way. A case is
  # compared when that renaming is the whole of aligned()'s change of order
  # (not with shared thresholds, whose values move with the factor mean).
  renamed <- function(names) {
    sub("profile_0", "profile_2", sub("profile_2", "profile_1",
                                      sub("profile_1", "profile_0", names)))
  }
  in_fit_order <- function(case, values) {
    theta <- coef(fits[[case]])
    reference <- unlist(mplus$cases[[case]]$estimates)
    moved <- aligned(fits[[case]], reference)$estimate
    if (isTRUE(all.equal(moved, unname(theta), tolerance = 1e-12))) return(values[names(theta)])
    counterpart <- renamed(names(theta))
    counterpart[names(theta) == "logit.profile_2"] <- "logit.profile_2"
    sign <- ifelse(names(theta) == "logit.profile_2", -1, 1)
    if (!all(counterpart %in% names(theta)) ||
        !isTRUE(all.equal(moved, unname(sign * theta[counterpart]), tolerance = 1e-8))) {
      return(NULL)
    }
    # Mplus's value of the fit's parameter `name` is its value of the
    # counterpart: reference[name'] with name the counterpart of name'.
    at <- match(names(theta), counterpart)
    stats::setNames(values[names(theta)[at]], names(theta))
  }
  compared <- Filter(function(case) {
    !is.null(in_fit_order(case, unlist(mplus$cases[[case]]$estimates)))
  }, close_cases)
  expect_gt(length(compared), 0L)
  invisible(lapply(compared, function(case) {
    theta <- coef(fits[[case]])
    sign <- ifelse(names(theta) == "logit.profile_2" &
                     !isTRUE(all.equal(aligned(fits[[case]],
                                               unlist(mplus$cases[[case]]$estimates))$estimate,
                                       unname(theta), tolerance = 1e-12)), -1, 1)
    reference <- sign * in_fit_order(case, unlist(mplus$cases[[case]]$estimates))
    table <- as.data.frame(summary(fits[[case]], vcov_type = "robust"))
    stopifnot("the table's rows are the fit's parameters" =
                identical(table$parameter, names(theta)))
    expect_reference(table$estimate, unname(reference), reference = mplus, covers = covers,
                     quantity = sprintf("estimates in as.data.frame(summary()), %s", case),
                     tolerance = 0.01, key = table$parameter)
    errors <- mplus$cases[[case]]$standard_errors
    if (!is.null(errors)) {
      n <- fits[[case]]$n_observations
      expect_reference(table$standard_error * sqrt((n - 1) / n),
                       unname(in_fit_order(case, unlist(errors))),
                       reference = mplus, covers = covers,
                       quantity = sprintf("robust (MLR) standard errors in as.data.frame(summary(vcov_type = \"robust\")), %s", case),
                       tolerance = 0.02, measure = "relative", key = table$parameter,
                       note = "latents' robust errors times sqrt((n - 1) / n): Mplus's MLR has no CR1 factor")
    }
  }))
})

test_that("nobs() is the number of cases Latent GOLD and Mplus count", {
  covers <- c("fmm()", "nobs.latents_fmm_categorical()")
  printed <- latentgold_statistics$statistics
  expect_reference(data.frame(case = printed$case,
                              n = vapply(printed$case, function(case) as.numeric(stats::nobs(fits[[case]])), numeric(1))),
                   data.frame(case = printed$case, n = printed$n_cases),
                   reference = latentgold_statistics, covers = covers,
                   quantity = "number of cases", tolerance = 0, key = "case")
  counted <- mplus_observations$observations
  expect_reference(data.frame(case = counted$case,
                              n = vapply(counted$case, function(case) as.numeric(stats::nobs(fits[[case]])), numeric(1))),
                   data.frame(case = counted$case, n = counted$n_observations),
                   reference = mplus_observations, covers = covers,
                   quantity = "number of observations", tolerance = 0, key = "case")
})
