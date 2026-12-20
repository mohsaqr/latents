# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The methods of a mixture regression with several outcomes
# (mixture_regression(list(...)), class latents_multivariate_regression) that
# test-multivariate-outcomes.R does not reach: confint(), nobs() and summary().
# The estimates themselves are compared there; here each method's own output is
# set against a reference.
#
# Data (tests/equivalence/data, written by fixtures/make-multivariate-outcomes.R):
#   multivariate-outcomes-mvreg.csv     800 rows: x, w, y1, y2, count, binary
#   multivariate-outcomes-parallel.csv  400 persons at 3 occasions: a, b
# References:
#   Mplus 9.1.1 Demo   the two-class model of the four outcomes of mvreg with one
#                      residual covariance (mvreg-equal) and the two parallel
#                      processes with one random-effect covariance matrix
#                      (parallel-equal). Estimates and standard errors (three
#                      decimals): fixtures/multivariate-outcomes-mplus.json; the
#                      number of observations, AIC, BIC, the adjusted BIC and the
#                      entropy: fixtures/methods-fit-mplus.json.
#   Latent GOLD 6.1    the log likelihood and number of parameters of mvreg-equal,
#                      fixtures/multivariate-outcomes-latentgold.json.
#   nlme               one class of the two processes: lme() on the stacked
#                      outcomes; its fixed effects, their covariance, its
#                      likelihood, AIC and BIC, and its number of groups.
# Tolerances: a value Mplus prints agrees within half a unit of its third
# decimal plus 1e-4 (6e-4, the tolerance of test-multivariate-outcomes.R); a
# Wald limit built from a printed estimate and a printed standard error within
# 6e-4 * (1 + z); an information criterion within twice the tolerance of the
# log likelihood plus the rounding of the printed criterion (1.7e-3); nlme
# within the agreement of its estimates shown in test-multivariate-outcomes.R.

mplus <- reference_fixture("fixtures/multivariate-outcomes-mplus.json")
mplus_fit <- reference_fixture("fixtures/methods-fit-mplus.json")
latentgold <- reference_fixture("fixtures/multivariate-outcomes-latentgold.json")
confint_covers <- c("mixture_regression()", "confint.latents_multivariate_regression()")
nobs_covers <- c("mixture_regression()", "nobs.latents_multivariate_regression()")
summary_covers <- c("mixture_regression()", "summary.latents_multivariate_regression()")

mvreg <- utils::read.csv(reference_data(file.path("data", "multivariate-outcomes-mvreg.csv")))
parallel <- utils::read.csv(reference_data(file.path("data",
                                                     "multivariate-outcomes-parallel.csv")))
printed_fit <- function(run) mplus_fit$fit[mplus_fit$fit$run == run, ]
summary_table <- function(fit, what, ...) as.data.frame(get_results(summary(fit, ...), what))

# The four outcomes of three families in two classes, as test-multivariate-outcomes.R
# fits them.
mvreg_equal <- mixture_regression(
  list(y1 ~ x, y2 ~ x, count ~ x, binary ~ x), mvreg, n_classes = 2,
  family = c("gaussian", "gaussian", "poisson", "binomial"), membership = ~ w,
  residual_covariance = "equal", n_starts = 10, seed = 1, tol = 1e-12)

# Mplus's coefficients of mvreg-equal: outcome, term, Mplus's class, the sign
# that carries Mplus's value to latents' (a threshold is minus an intercept).
mplus_coefficients <- local({
  rows <- mplus$parameters[mplus$parameters$model == "mvreg-equal", ]
  slope <- grepl("[.]ON$", rows$header) & rows$class %in% c("1", "2")
  level <- rows$header %in% c("Intercepts", "Thresholds") & rows$class %in% c("1", "2")
  kept <- rows[slope | level, ]
  threshold <- kept$header == "Thresholds"
  data.frame(
    outcome = tolower(ifelse(grepl("[.]ON$", kept$header), sub("[.]ON$", "", kept$header),
                             sub("[$]1$", "", kept$parameter))),
    term = ifelse(grepl("[.]ON$", kept$header), "x", "(Intercept)"),
    class = as.integer(kept$class), sign = ifelse(threshold, -1, 1),
    estimate = kept$estimate, se = kept$se)
})
# latents' class of each Mplus class: the one whose intercept of y1 is nearer.
class_of_mplus <- local({
  ours <- summary_table(mvreg_equal, "coefficients")
  ours <- ours[ours$outcome == "y1" & ours$term == "(Intercept)", ]
  theirs <- mplus_coefficients[mplus_coefficients$outcome == "y1" &
                                 mplus_coefficients$term == "(Intercept)", ]
  vapply(theirs$estimate[order(theirs$class)],
         \(value) as.integer(sub("class_", "", ours$class[which.min(abs(ours$estimate - value))])),
         integer(1))
})

test_that("the classes of the two programs pair one to one", {
  expect_setequal(class_of_mplus, 1:2)
})

test_that("confint() gives the Wald limits of Mplus's estimates and standard errors", {
  rows <- mplus_coefficients
  key <- sprintf("%s %s, Mplus class %d", rows$outcome, rows$term, rows$class)
  names <- sprintf("%s.coefficient.class_%d.%s", rows$outcome, class_of_mplus[rows$class],
                   rows$term)
  invisible(lapply(c(0.95, 0.80), function(level) {
    limits <- confint(mvreg_equal, level = level)
    z <- stats::qnorm(1 - (1 - level) / 2)
    expect_reference(sum(names %in% rownames(limits)), nrow(rows), reference = mplus,
                     covers = confint_covers, tolerance = 0,
                     quantity = sprintf("coefficients of Mplus with a row of confint(), level %g",
                                        level))
    ours <- limits[names, , drop = FALSE]
    # A threshold is minus the intercept: its limits change places.
    lower <- ifelse(rows$sign > 0, ours[, 1L], -ours[, 2L])
    upper <- ifelse(rows$sign > 0, ours[, 2L], -ours[, 1L])
    expect_reference(unname(lower), rows$estimate - z * rows$se, reference = mplus,
                     covers = confint_covers, tolerance = 6e-4 * (1 + z), key = key,
                     quantity = sprintf("lower Wald limits of the coefficients, level %g, mvreg-equal",
                                        level))
    expect_reference(unname(upper), rows$estimate + z * rows$se, reference = mplus,
                     covers = confint_covers, tolerance = 6e-4 * (1 + z), key = key,
                     quantity = sprintf("upper Wald limits of the coefficients, level %g, mvreg-equal",
                                        level))
  }))
})

test_that("nobs() is Mplus's number of observations: rows, and persons of a growth model", {
  expect_reference(nobs(mvreg_equal), as.integer(printed_fit("mvreg-equal")$n_observations),
                   reference = mplus_fit, covers = nobs_covers, tolerance = 0,
                   quantity = "number of observations, mvreg-equal (800 rows)")
  growth <- mixture_regression(list(a ~ time, b ~ time), parallel, n_classes = 2, id = "id",
                               class_level = "group", random = ~ 1 + time,
                               random_cross_covariance = TRUE, random_covariance = "equal",
                               variance = "equal", n_starts = 10, seed = 1, tol = 1e-12)
  printed <- printed_fit("parallel-equal")
  expect_reference(nobs(growth), as.integer(printed$n_observations), reference = mplus_fit,
                   covers = nobs_covers, tolerance = 0,
                   quantity = "number of observations, parallel-equal (400 persons, 2400 rows)")
  table <- summary_table(growth, "fit")
  expect_reference(c(log_likelihood = table$log_likelihood, aic = table$aic, bic = table$bic,
                     sabic = table$sabic, entropy = table$entropy),
                   c(log_likelihood = printed$log_likelihood, aic = printed$aic,
                     bic = printed$bic, sabic = printed$sabic, entropy = printed$entropy),
                   reference = mplus_fit, covers = summary_covers, tolerance = 1.7e-3,
                   quantity = "fit table of summary(): log likelihood, AIC, BIC, adjusted BIC and entropy, parallel-equal",
                   note = "BIC with the number of persons, as Mplus counts a growth model's sample")
  expect_reference(c(table$n_units, table$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_parameters)),
                   reference = mplus_fit, covers = summary_covers, tolerance = 0,
                   quantity = "fit table of summary(): persons and free parameters, parallel-equal")
})

test_that("summary() gives Mplus's fit statistics and coefficient table", {
  printed <- printed_fit("mvreg-equal")
  table <- summary_table(mvreg_equal, "fit")
  expect_reference(c(table$n_units, table$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_parameters)),
                   reference = mplus_fit, covers = summary_covers, tolerance = 0,
                   quantity = "fit table of summary(): observations and free parameters, mvreg-equal")
  expect_reference(c(log_likelihood = table$log_likelihood, entropy = table$entropy),
                   c(log_likelihood = printed$log_likelihood, entropy = printed$entropy),
                   reference = mplus_fit, covers = summary_covers, tolerance = 6e-4,
                   quantity = "fit table of summary(): log likelihood and entropy, mvreg-equal")
  expect_reference(c(aic = table$aic, bic = table$bic, sabic = table$sabic),
                   c(aic = printed$aic, bic = printed$bic, sabic = printed$sabic),
                   reference = mplus_fit, covers = summary_covers, tolerance = 1.7e-3,
                   quantity = "fit table of summary(): AIC, BIC and adjusted BIC, mvreg-equal")
  theirs <- latentgold$fit[latentgold$fit$model == "mvreg-equal", ]
  expect_reference(table$log_likelihood, theirs$log_likelihood, reference = latentgold,
                   covers = summary_covers, tolerance = 1.5e-4,
                   quantity = "fit table of summary(): log likelihood, mvreg-equal")
  expect_reference(table$n_parameters, as.integer(theirs$n_parameters), reference = latentgold,
                   covers = summary_covers, tolerance = 0,
                   quantity = "fit table of summary(): free parameters, mvreg-equal")

  rows <- mplus_coefficients
  key <- sprintf("%s %s, Mplus class %d", rows$outcome, rows$term, rows$class)
  coefficients <- summary_table(mvreg_equal, "coefficients")
  found <- match(paste(rows$outcome, sprintf("class_%d", class_of_mplus[rows$class]), rows$term),
                 paste(coefficients$outcome, coefficients$class, coefficients$term))
  expect_reference(sum(!is.na(found)), nrow(rows), reference = mplus, covers = summary_covers,
                   tolerance = 0,
                   quantity = "coefficients of Mplus with a row in summary()'s table, mvreg-equal")
  ours <- coefficients[found, ]
  expect_reference(rows$sign * ours$estimate, rows$estimate, reference = mplus,
                   covers = summary_covers, tolerance = 6e-4, key = key,
                   quantity = "coefficient table of summary(): estimates, mvreg-equal")
  expect_reference(ours$std_error, rows$se, reference = mplus, covers = summary_covers,
                   tolerance = 6e-4, key = key,
                   quantity = "coefficient table of summary(): standard errors, mvreg-equal")
  # Mplus's logit is its class 1 against its class 2; latents' its class 2
  # against its class 1.
  logits <- mplus$parameters[mplus$parameters$model == "mvreg-equal" &
                               mplus$parameters$class == "Categorical.Latent.Variables", ]
  logits <- logits[match(c("Intercepts", "C#1.ON"), logits$header), ]
  membership <- summary_table(mvreg_equal, "membership")
  membership <- membership[match(c("(Intercept)", "w"), membership$term), ]
  sign <- if (class_of_mplus[[1L]] == 2L) 1 else -1
  expect_reference(sign * membership$estimate, logits$estimate, reference = mplus,
                   covers = summary_covers, tolerance = 6e-4,
                   key = c("intercept", "slope of w"),
                   quantity = "membership table of summary(): logit of Mplus's class 1, mvreg-equal")
  expect_reference(membership$std_error, logits$se, reference = mplus, covers = summary_covers,
                   tolerance = 6e-4, key = c("intercept", "slope of w"),
                   quantity = "membership table of summary(): standard errors, mvreg-equal")
})

test_that("with one class the three methods are nlme's bivariate growth model", {
  skip_without_reference("nlme")
  stacked <- rbind(data.frame(id = parallel$id, time = parallel$time, y = parallel$a, o = "a"),
                   data.frame(id = parallel$id, time = parallel$time, y = parallel$b, o = "b"))
  stacked$da <- as.numeric(stacked$o == "a")
  stacked$db <- 1 - stacked$da
  reference <- nlme::lme(
    y ~ 0 + da + da:time + db + db:time, random = ~ 0 + da + da:time + db + db:time | id,
    weights = nlme::varIdent(form = ~ 1 | o), data = stacked, method = "ML",
    control = nlme::lmeControl(msMaxIter = 500, opt = "optim", msTol = 1e-12,
                               tolerance = 1e-10))
  fit <- mixture_regression(list(a ~ time, b ~ time), parallel, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1 + time,
                            random_cross_covariance = TRUE, tol = 1e-12)
  order <- c("da", "da:time", "db", "time:db")
  key <- c("a intercept", "a time", "b intercept", "b time")
  estimate <- unname(nlme::fixef(reference)[order])
  # nlme's errors are conditional on the covariance parameters; with a
  # balanced design the fixed effects are orthogonal to them.
  error <- unname(sqrt(diag(stats::vcov(reference)))[order])
  names <- c("a.coefficient.class_1.(Intercept)", "a.coefficient.class_1.time",
             "b.coefficient.class_1.(Intercept)", "b.coefficient.class_1.time")
  invisible(lapply(c(0.95, 0.99), function(level) {
    z <- stats::qnorm(1 - (1 - level) / 2)
    limits <- confint(fit, parm = names, level = level)
    expect_reference(unname(limits[, 1L]), estimate - z * error, reference = "nlme",
                     covers = confint_covers, tolerance = 5e-5, key = key,
                     quantity = sprintf("lower Wald limits of the fixed effects, level %g", level))
    expect_reference(unname(limits[, 2L]), estimate + z * error, reference = "nlme",
                     covers = confint_covers, tolerance = 5e-5, key = key,
                     quantity = sprintf("upper Wald limits of the fixed effects, level %g", level))
  }))
  groups <- as.integer(reference$dims$ngrps[["id"]])
  expect_reference(nobs(fit), groups, reference = "nlme", covers = nobs_covers, tolerance = 0,
                   quantity = "number of persons (nlme's groups), one class of two processes")
  table <- summary_table(fit, "fit")
  likelihood <- stats::logLik(reference)
  expect_reference(c(table$n_units, table$n_observations, table$n_parameters),
                   as.integer(c(groups, reference$dims$N, attr(likelihood, "df"))),
                   reference = "nlme", covers = summary_covers, tolerance = 0,
                   quantity = "fit table of summary(): persons, rows and free parameters")
  expect_reference(c(log_likelihood = table$log_likelihood, aic = table$aic, bic = table$bic),
                   c(log_likelihood = as.numeric(likelihood), aic = stats::AIC(reference),
                     bic = -2 * as.numeric(likelihood) + attr(likelihood, "df") * log(groups)),
                   reference = "nlme", covers = summary_covers, tolerance = 2e-6,
                   quantity = "fit table of summary(): log likelihood, AIC and BIC with the number of persons",
                   note = paste("the BIC from nlme's log likelihood, parameter count and number of groups;",
                                "nlme's own BIC counts the 2400 outcome values, latents' bic the 400",
                                "persons and its bic_rows the 1200 rows of the data"))
  coefficients <- summary_table(fit, "coefficients")
  expect_reference(coefficients$estimate, estimate, reference = "nlme", covers = summary_covers,
                   tolerance = 1e-5, key = key,
                   quantity = "coefficient table of summary(): estimates")
  expect_reference(coefficients$std_error, error, reference = "nlme", covers = summary_covers,
                   tolerance = 1e-5, key = key,
                   quantity = "coefficient table of summary(): standard errors")
  expect_reference(coefficients$statistic, estimate / error, reference = "nlme",
                   covers = summary_covers, tolerance = 1e-3, measure = "relative", key = key,
                   quantity = "coefficient table of summary(): Wald statistics")
  ratio <- stats::coef(reference$modelStruct$varStruct, unconstrained = FALSE)
  expect_reference(summary_table(fit, "residual")$estimate,
                   unname(stats::sigma(reference) * c(1, ratio)), reference = "nlme",
                   covers = summary_covers, tolerance = 1e-5,
                   quantity = "residual table of summary(): standard deviation of each process")
})
