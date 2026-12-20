# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The methods of a joint model of trajectories and a time to an event (class
# latents_joint_survival) that test-joint-survival.R does not reach: nobs(),
# summary() and the summary's as.data.frame() and get_results(). The estimates
# themselves are compared there (coef(), vcov(), logLik(), get_results());
# here each method's own output is set against a reference.
#
# Data (tests/equivalence/data, written by fixtures/make-joint-survival-mplus.R):
#   joint-survival.csv        500 persons, 2204 visits: y, visit, years, event, x
#   joint-survival-short.csv  600 persons at visits 0-3 (the Mplus Demo's limit)
# References:
#   lcmm               Jointlcmm() with one class and a Weibull hazard: its
#                      number of subjects, log likelihood, AIC, BIC, fixed
#                      effects, log hazard ratio and residual standard deviation
#                      with their standard errors.
#   Mplus 9.1.1 Demo   the two-class growth mixture with a Cox time to an event
#                      (jointcox2): estimates in fixtures/joint-survival-mplus.json;
#                      the number of observations, AIC, BIC, the adjusted BIC and
#                      the entropy in fixtures/methods-fit-mplus.json.
# Tolerances are those of test-joint-survival.R: lcmm's log likelihood 1e-9 (an
# information criterion twice that), its estimates 1e-5, its standard errors
# 2e-3 relative (lcmm differentiates its log likelihood twice numerically);
# a value Mplus prints within 0.0006, its log likelihood within 0.0005 and an
# information criterion within 0.0015.

mplus <- reference_fixture("fixtures/joint-survival-mplus.json")
mplus_fit <- reference_fixture("fixtures/methods-fit-mplus.json")
nobs_covers <- c("mixture_regression()", "nobs.latents_joint_survival()")
summary_covers <- c("mixture_regression()", "summary.latents_joint_survival()")
table_covers <- c("summary.latents_joint_survival()",
                  "as.data.frame.summary_latents_joint_survival()")
results_covers <- c("summary.latents_joint_survival()",
                    "get_results.summary_latents_joint_survival()")

joint_data <- function(name) utils::read.csv(reference_data(sprintf("data/%s.csv", name)))
joint_fit <- function(data, ...) {
  suppressMessages(mixture_regression(list(score = y ~ visit, event = Surv(years, event) ~ x),
                                      data = data, id = "id", class_level = "group",
                                      n_starts = 6, seed = 1, tol = 1e-10, ...))
}

test_that("with one class the methods are lcmm::Jointlcmm()'s", {
  skip_without_reference("lcmm")
  skip_without_reference("survival")
  data <- joint_data("joint-survival")
  fit <- joint_fit(data, n_classes = 1, family = "weibull", random = ~ 1 + visit,
                   random_covariance = "equal", variance = "equal")
  environment <- environment()
  # lcmm evaluates `survival` with survival::Surv().
  Surv <- survival::Surv
  model <- do.call(lcmm::Jointlcmm, list(
    fixed = y ~ visit, subject = "id", data = data, hazard = "Weibull", random = ~ visit, ng = 1,
    survival = Surv(years, event) ~ x, logscale = TRUE, convB = 1e-9, convL = 1e-9,
    convG = 1e-9, maxiter = 500, verbose = FALSE), envir = environment)
  n <- length(model$best)
  covariance <- matrix(0, n, n)
  covariance[upper.tri(covariance, diag = TRUE)] <- model$V
  error <- stats::setNames(sqrt(diag(covariance)), names(model$best))
  # lcmm's Fortran takes log(2 pi) from a single-precision literal: its log
  # likelihood is lower by this constant of the number of observations.
  constant <- -nrow(data) / 2 * (log(6.28318548202515) - log(2 * pi))

  expect_reference(nobs(fit), as.integer(model$ns), reference = "lcmm", covers = nobs_covers,
                   tolerance = 0, quantity = "number of persons (lcmm's subjects), one class")
  result <- summary(fit)
  fit_table <- as.data.frame(get_results(result, "fit"))
  expect_reference(c(fit_table$n_persons, fit_table$n_parameters),
                   as.integer(c(model$ns, n)), reference = "lcmm", covers = results_covers,
                   tolerance = 0, key = c("persons", "free parameters"),
                   quantity = "persons and free parameters of the summary's fit table, one class")
  expect_reference(fit_table$log_likelihood + constant, model$loglik, reference = "lcmm",
                   covers = results_covers, tolerance = 1e-9,
                   quantity = "log likelihood of the summary's fit table in lcmm's normal constant")
  expect_reference(c(aic = fit_table$aic, bic = fit_table$bic) - 2 * constant,
                   c(aic = model$AIC, bic = model$BIC), reference = "lcmm",
                   covers = results_covers, tolerance = 2e-9,
                   quantity = "AIC and BIC of the summary's fit table in lcmm's normal constant",
                   note = "both count the persons in the BIC")
  table <- as.data.frame(result)
  score <- table[table$outcome == "score", ]
  score <- score[match(c("(Intercept)", "visit"), score$term), ]
  theirs <- c("intercept", "visit")
  key <- c("intercept", "slope of visit")
  expect_reference(score$estimate, unname(model$best[theirs]), reference = "lcmm",
                   covers = table_covers, tolerance = 1e-5, key = key,
                   quantity = "trajectory coefficients of as.data.frame(summary()), one class")
  expect_reference(score$std_error, unname(error[theirs]), reference = "lcmm",
                   covers = table_covers, tolerance = 2e-3, measure = "relative", key = key,
                   quantity = "standard errors of the trajectory coefficients of as.data.frame(summary())")
  z <- stats::qnorm(0.975)
  expect_reference(c(score$conf_low, score$conf_high),
                   unname(c(model$best[theirs] - z * error[theirs],
                            model$best[theirs] + z * error[theirs])),
                   reference = "lcmm", covers = table_covers, tolerance = 5e-4,
                   key = c(paste("lower", key), paste("upper", key)),
                   quantity = "95% Wald limits of the trajectory coefficients of as.data.frame(summary())")
  # lcmm's survival coefficient is the log hazard ratio of its proportional
  # hazards Weibull model.
  hazard <- as.data.frame(get_results(result, "hazard_ratios"))
  expect_reference(c(hazard$log_hazard_ratio, hazard$hazard_ratio),
                   unname(c(model$best[["x"]], exp(model$best[["x"]]))), reference = "lcmm",
                   covers = results_covers, tolerance = 2e-5,
                   key = c("log hazard ratio", "hazard ratio"),
                   quantity = "hazard ratio of x in the summary's table, one class")
  expect_reference(hazard$std_error, error[["x"]], reference = "lcmm", covers = results_covers,
                   tolerance = 2e-3, measure = "relative",
                   quantity = "standard error of the log hazard ratio in the summary's table")
  residual <- as.data.frame(get_results(result, "residual"))
  expect_reference(residual$estimate, abs(model$best[["stderr"]]), reference = "lcmm",
                   covers = results_covers, tolerance = 1e-5,
                   quantity = "residual standard deviation in the summary's table, one class")
})

test_that("a growth mixture with a Cox time to an event has Mplus's sample, fit and tables", {
  data <- joint_data("joint-survival-short")
  fit <- joint_fit(data, n_classes = 2, family = "cox", random = ~ 1 + visit,
                   random_covariance = "equal", variance = "equal")
  printed <- mplus_fit$fit[mplus_fit$fit$run == "jointcox2", ]
  expect_reference(nobs(fit), as.integer(printed$n_observations), reference = mplus_fit,
                   covers = nobs_covers, tolerance = 0,
                   quantity = "number of observations (persons), Cox joint model")
  # Mplus reports the baseline as a hazard rate, each jump over the time
  # since the previous distinct observed time: a constant of the data.
  persons <- data[!duplicated(data$id), ]
  events <- persons$years[persons$event == 1]
  knots <- sort(unique(persons$years))
  constant <- -sum(log(diff(c(0, knots))[match(events, knots)]))
  result <- summary(fit)
  fit_table <- as.data.frame(get_results(result, "fit"))
  expect_reference(c(fit_table$n_persons, fit_table$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_parameters)),
                   reference = mplus_fit, covers = c(summary_covers, results_covers), tolerance = 0,
                   key = c("persons", "free parameters"),
                   quantity = "persons and free parameters of the summary's fit table, Cox joint model")
  expect_reference(fit_table$log_likelihood + constant, printed$log_likelihood,
                   reference = mplus_fit, covers = c(summary_covers, results_covers),
                   tolerance = 0.0005,
                   quantity = "log likelihood of the summary's fit table with Mplus's baseline constant")
  expect_reference(c(aic = fit_table$aic, bic = fit_table$bic, sabic = fit_table$sabic) - 2 * constant,
                   c(aic = printed$aic, bic = printed$bic, sabic = printed$sabic),
                   reference = mplus_fit, covers = c(summary_covers, results_covers),
                   tolerance = 0.0015,
                   quantity = "AIC, BIC and adjusted BIC of the summary's fit table with Mplus's baseline constant")
  expect_reference(fit_table$entropy, printed$entropy, reference = mplus_fit,
                   covers = c(summary_covers, results_covers), tolerance = 0.0006,
                   quantity = "entropy of the summary's fit table, Cox joint model")

  theirs <- function(block, section, name) {
    rows <- mplus$parameters
    at <- rows$run == "jointcox2" & rows$block == block & rows$section == section & rows$name == name
    stopifnot("one Mplus row" = sum(at) == 1L)
    rows$estimate[at]
  }
  table <- as.data.frame(result)
  # Mplus's class 1 is the steeper class.
  slopes <- table[table$outcome == "score" & table$term == "visit", ]
  steep <- slopes$class[which.min(slopes$estimate)]
  block <- function(class) if (identical(class, steep)) "Latent Class 1" else "Latent Class 2"
  classes <- sort(unique(slopes$class))
  flat <- setdiff(classes, steep)
  row <- function(outcome, class, term) {
    table$estimate[table$outcome == outcome & table$class == class & table$term == term]
  }
  ours <- c(vapply(classes, \(class) row("score", class, "(Intercept)"), numeric(1)),
            vapply(classes, \(class) row("score", class, "visit"), numeric(1)),
            vapply(classes, \(class) row("event", class, "x"), numeric(1)))
  expected <- c(vapply(classes, \(class) theirs(block(class), "Means", "I"), numeric(1)),
                vapply(classes, \(class) theirs(block(class), "Means", "S"), numeric(1)),
                vapply(classes, \(class) theirs(block(class), "T ON", "X"), numeric(1)))
  expect_reference(unname(ours), unname(expected), reference = mplus, covers = table_covers,
                   tolerance = 0.0006,
                   key = paste(rep(c("mean of i", "mean of s", "t ON x"), each = 2L), classes),
                   quantity = "coefficients of as.data.frame(summary()), Cox joint model")
  random <- as.data.frame(get_results(result, "random"))
  random <- random[random$parameter != "correlation", ]
  expect_reference(random$estimate,
                   c(theirs("Latent Class 1", "Variances", "I"), theirs("Latent Class 1", "I WITH", "S"),
                     theirs("Latent Class 1", "Variances", "S")),
                   reference = mplus, covers = results_covers, tolerance = 0.0006,
                   key = c("variance of i", "covariance of i and s", "variance of s"),
                   quantity = "random-effect covariance in the summary's table, Cox joint model")
  residual <- as.data.frame(get_results(result, "residual"))
  expect_reference(residual$estimate^2, theirs("Latent Class 1", "Residual Variances", "Y0"),
                   reference = mplus, covers = results_covers, tolerance = 0.0006,
                   quantity = "residual variance from the summary's table, Cox joint model")
  hazard <- as.data.frame(get_results(result, "hazard_ratios"))
  hazard <- hazard[hazard$term == "x", ]
  expect_reference(hazard$log_hazard_ratio[match(classes, hazard$class)],
                   unname(vapply(classes, \(class) theirs(block(class), "T ON", "X"), numeric(1))),
                   reference = mplus, covers = results_covers, tolerance = 0.0006,
                   key = paste("class", classes),
                   quantity = "log hazard ratios of x in the summary's table, Cox joint model")
  shares <- as.data.frame(get_results(result, "classes"))
  logit <- theirs("Categorical Latent Variables", "Means", "C#1")
  expect_reference(shares$share[shares$class == steep], stats::plogis(logit), reference = mplus,
                   covers = results_covers, tolerance = 0.0006 * 0.25,
                   quantity = "share of the steep class in the summary's class table, Cox joint model",
                   note = "the logistic of Mplus's printed class logit; its slope is at most a quarter")
})
