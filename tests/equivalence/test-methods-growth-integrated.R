# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The methods of a growth mixture with numerically integrated random effects
# (class latents_growth_integrated) that test-growth-integrated.R does not
# reach: confint(), nobs() and summary(). The estimates themselves are compared
# there; here each method's own output is set against a reference.
#
# Data: Mplus User's Guide examples 8.3 (censored), 8.4 (ordinal) and 8.5
# (zero-inflated Poisson), tests/equivalence/data/growth-integrated-ex8.*.dat.
# References:
#   Mplus 9.1.1 Demo   examples 8.3 and 8.4 run from the posted estimates with 40
#                      integration points (ex8.3fine, ex8.4fine), MLR. Estimates
#                      and standard errors: fixtures/growth-integrated-mplus.json;
#                      the number of observations, AIC, BIC and the adjusted BIC:
#                      fixtures/methods-fit-mplus.json.
#   GLMMadaptive       mixed_model() of a one-class zero-inflated Poisson
#                      random-intercept model at 21 quadrature points: its
#                      coefficient table, likelihood, AIC and number of groups.
# Tolerances are those of test-growth-integrated.R: Mplus's log likelihood
# within 0.05 (its adaptive integration moves its value by up to 0.033), an
# information criterion within twice that; an estimate within half a printed
# unit plus 2% of Mplus's standard error; GLMMadaptive's likelihood within
# 1e-5, its estimates and standard errors within 1e-4.

mplus <- reference_fixture("fixtures/growth-integrated-mplus.json")
mplus_fit <- reference_fixture("fixtures/methods-fit-mplus.json")
confint_covers <- c("mixture_regression()", "confint.latents_growth_integrated()")
nobs_covers <- c("mixture_regression()", "nobs.latents_growth_integrated()")
summary_covers <- c("mixture_regression()", "summary.latents_growth_integrated()")
summary_table <- function(fit, what) as.data.frame(get_results(summary(fit), what))

# Long data of one example; Mplus reads the first columns its NAMES lists.
ug_long <- function(file, outcome, n_occasions, times) {
  wide <- utils::read.table(reference_data(file.path("data", file)))
  wide <- wide[, seq_len(n_occasions + 1L)]
  names(wide) <- c(paste0(outcome, seq_len(n_occasions)), "x")
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide, direction = "long",
                         varying = paste0(outcome, seq_len(n_occasions)),
                         v.names = outcome, timevar = "time", times = times, idvar = "id")
  long[order(long$id, long$time), c("id", "time", "x", outcome)]
}
# Mplus's model of each example in latents' terms, as test-growth-integrated.R fits it.
ug_fit <- function(example) {
  data <- switch(example,
    ex8.3 = ug_long("growth-integrated-ex8.3.dat", "y", 4L, 0:3),
    ex8.4 = ug_long("growth-integrated-ex8.4.dat", "u", 4L, 0:3))
  common <- list(data = data, n_classes = 2, id = "id", class_level = "group",
                 membership = ~ x, random_covariance = "equal", integration_points = 15,
                 n_starts = 8, seed = 1, vcov_type = "robust")
  model <- switch(example,
    ex8.3 = list(y ~ time + x + x:time, family = "censored_normal", censoring = "below",
                 variance = "occasion", common = ~ x + x:time, random = ~ time),
    ex8.4 = list(u ~ time + x + x:time, family = "ordinal", thresholds = "equal",
                 common = ~ x + x:time, random = ~ time))
  do.call(mixture_regression, c(model, common))
}

expect_mplus_fit <- function(fit, run) {
  printed <- mplus_fit$fit[mplus_fit$fit$run == run, ]
  expect_reference(nobs(fit), as.integer(printed$n_observations), reference = mplus_fit,
                   covers = nobs_covers, tolerance = 0,
                   quantity = sprintf("number of observations (persons), %s", run))
  table <- summary_table(fit, "fit")
  expect_reference(c(table$n_persons, table$n_parameters),
                   as.integer(c(printed$n_observations, printed$n_parameters)),
                   reference = mplus_fit, covers = summary_covers, tolerance = 0,
                   key = c("persons", "free parameters"),
                   quantity = sprintf("fit table of summary(): persons and free parameters, %s", run))
  expect_reference(table$log_likelihood, printed$log_likelihood, reference = mplus_fit,
                   covers = summary_covers, tolerance = 0.05,
                   quantity = sprintf("fit table of summary(): log likelihood, %s", run),
                   note = "Mplus's adaptive integration moves its value by up to 0.033")
  expect_reference(c(aic = table$aic, bic = table$bic, sabic = table$sabic),
                   c(aic = printed$aic, bic = printed$bic, sabic = printed$sabic),
                   reference = mplus_fit, covers = summary_covers, tolerance = 0.1,
                   quantity = sprintf("fit table of summary(): AIC, BIC and adjusted BIC, %s", run),
                   note = "twice the tolerance of the log likelihood; the BIC counts the persons, as Mplus's")
}

test_that("the censored growth mixture has Mplus's sample and fit (User's Guide example 8.3)", {
  expect_mplus_fit(ug_fit("ex8.3"), "ex8.3fine")
})

test_that("the ordinal growth mixture has Mplus's sample, fit, coefficient table and Wald limits (example 8.4)", {
  fit <- ug_fit("ex8.4")
  expect_mplus_fit(fit, "ex8.4fine")
  rows <- mplus$parameters[mplus$parameters$run == "ex8.4fine" &
                             grepl("^coefficients[|]", mplus$parameters$key) &
                             !grepl("threshold", mplus$parameters$key), ]
  table <- summary_table(fit, "coefficients")
  found <- match(rows$key, sprintf("coefficients|%s|%s", table$class, table$term))
  expect_reference(sum(!is.na(found)), nrow(rows), reference = mplus, covers = summary_covers,
                   tolerance = 0,
                   quantity = "coefficients of Mplus with a row in summary()'s table, ex8.4fine")
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(table$estimate[[found[[i]]]], rows$estimate[[i]], reference = mplus,
                     covers = summary_covers, tolerance = 0.5e-3 + 0.02 * rows$se[[i]],
                     quantity = sprintf("coefficient table of summary(): estimate %s, ex8.4fine",
                                        rows$key[[i]]))
  }))
  # Mplus's MLR sandwich has no CR1 factor and is evaluated at its own
  # estimates: a limit agrees within the estimate's tolerance plus z times
  # half a printed unit and 4% of Mplus's standard error.
  limits <- confint(fit)
  names <- sub("^coefficients[|]([^|]+)[|]", "coefficient.\\1.", rows$key)
  at <- match(names, limits$parameter)
  expect_reference(sum(!is.na(at)), nrow(rows), reference = mplus, covers = confint_covers,
                   tolerance = 0, quantity = "coefficients of Mplus with a row of confint(), ex8.4fine")
  z <- stats::qnorm(0.975)
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    tolerance <- 0.5e-3 + 0.02 * rows$se[[i]] + z * (0.5e-3 + 0.04 * rows$se[[i]])
    expect_reference(c(lower = limits$conf_low[[at[[i]]]], upper = limits$conf_high[[at[[i]]]]),
                     c(lower = rows$estimate[[i]] - z * rows$se[[i]],
                       upper = rows$estimate[[i]] + z * rows$se[[i]]),
                     reference = mplus, covers = confint_covers, tolerance = tolerance,
                     quantity = sprintf("95%% Wald limits of %s, ex8.4fine", rows$key[[i]]))
  }))
})

test_that("with one class the three methods are GLMMadaptive's zero-inflated Poisson model", {
  skip_without_reference("GLMMadaptive")
  data <- subset(ug_long("growth-integrated-ex8.5a.dat", "u", 8L, seq(0, 0.7, by = 0.1)),
                 id <= 200)
  fit <- mixture_regression(u ~ time + x, data = data, n_classes = 1,
                            family = "zero_inflated_poisson", id = "id", class_level = "group",
                            random = ~ 1, inflation = "equal", integration_points = 21,
                            n_starts = 1, seed = 1, tol = 1e-10, vcov_type = "observed")
  reference <- GLMMadaptive::mixed_model(
    u ~ time + x, random = ~ 1 | id, data = data, family = GLMMadaptive::zi.poisson(),
    zi_fixed = ~ 1, nAGQ = 21,
    control = list(tol1 = 1e-10, tol2 = 1e-10, tol3 = 1e-12, iter_EM = 200, iter_qN_outer = 50))
  theirs <- rbind(summary(reference)$coef_table, summary(reference)$coef_table_zi)
  key <- c("intercept", "time", "x", "inflation logit")
  groups <- nrow(GLMMadaptive::ranef(reference))
  expect_reference(nobs(fit), groups, reference = "GLMMadaptive", covers = nobs_covers,
                   tolerance = 0, quantity = "number of persons (GLMMadaptive's groups), one class")
  names <- c("coefficient.class_1.(Intercept)", "coefficient.class_1.time",
             "coefficient.class_1.x", "logit_inflation.all")
  invisible(lapply(c(0.95, 0.90), function(level) {
    z <- stats::qnorm(1 - (1 - level) / 2)
    limits <- confint(fit, parm = names, level = level)
    expect_reference(c(limits$conf_low, limits$conf_high),
                     unname(c(theirs[, "Estimate"] - z * theirs[, "Std.Err"],
                              theirs[, "Estimate"] + z * theirs[, "Std.Err"])),
                     reference = "GLMMadaptive", covers = confint_covers,
                     tolerance = 1e-4 * (1 + z), key = c(paste("lower", key), paste("upper", key)),
                     quantity = sprintf("Wald limits of the coefficients, level %g, one class", level))
  }))
  table <- summary_table(fit, "fit")
  likelihood <- stats::logLik(reference)
  expect_reference(c(table$n_persons, table$n_observations, table$n_parameters),
                   as.integer(c(groups, nrow(data), attr(likelihood, "df"))),
                   reference = "GLMMadaptive", covers = summary_covers, tolerance = 0,
                   key = c("persons", "rows", "free parameters"),
                   quantity = "fit table of summary(): sample and free parameters, one class")
  expect_reference(c(log_likelihood = table$log_likelihood, aic = table$aic, bic = table$bic),
                   c(log_likelihood = as.numeric(likelihood), aic = stats::AIC(reference),
                     bic = -2 * as.numeric(likelihood) + attr(likelihood, "df") * log(groups)),
                   reference = "GLMMadaptive", covers = summary_covers, tolerance = 2e-5,
                   quantity = "fit table of summary(): log likelihood, AIC and BIC with the number of persons",
                   note = "the BIC from GLMMadaptive's log likelihood, parameter count and number of groups")
  coefficients <- summary_table(fit, "coefficients")
  expect_reference(coefficients$estimate, unname(theirs[, "Estimate"]), reference = "GLMMadaptive",
                   covers = summary_covers, tolerance = 1e-4, key = key,
                   quantity = "coefficient table of summary(): estimates, one class")
  expect_reference(coefficients$std_error, unname(theirs[, "Std.Err"]), reference = "GLMMadaptive",
                   covers = summary_covers, tolerance = 1e-4, key = key,
                   quantity = "coefficient table of summary(): standard errors, one class")
  expect_reference(coefficients$statistic, unname(theirs[, "z-value"]), reference = "GLMMadaptive",
                   covers = summary_covers, tolerance = 2e-3, measure = "relative", key = key,
                   quantity = "coefficient table of summary(): Wald statistics, one class")
  random <- summary_table(fit, "random")
  expect_reference(random$estimate[random$parameter == "Variance"], as.numeric(reference$D),
                   reference = "GLMMadaptive", covers = summary_covers, tolerance = 1e-4,
                   quantity = "random table of summary(): variance of the random intercept")
})
