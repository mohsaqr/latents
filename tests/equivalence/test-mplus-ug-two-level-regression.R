# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Mplus User's Guide examples 10.2 and 10.3 (ledger row REG-10): two-level
# regression mixtures with classes of the clusters, on the posted data
# (data/mplus-ug-ex10.2.dat and data/mplus-ug-ex10.3.dat, 1000 rows in 110
# clusters each).
#
#   10.2  y on x1 and x2 with slopes and intercept of each cluster class, a
#         common slope of the cluster covariate w, a random intercept of the
#         clusters and the class logit on w: mixture_regression(id =,
#         class_level = "group", random = "intercept"), 11 parameters.
#   10.3  y on x1, x2 and w with common slopes, an intercept of each cluster
#         class and a random intercept, and six binary indicators u1-u6 of
#         the cluster class measured on the clusters; the class logit on w.
#         In latents the seven outcomes are one model (a list of formulas):
#         the indicators are kept on the first row of each cluster and
#         missing on the others, so that a cluster contributes each of them
#         once (`missing = "omit"` leaves a row out of the outcomes it
#         lacks). 21 parameters.
#
# Reference: Mplus 9.1.1, the posted MODEL commands with ANALYSIS tightened
# (40 starts, criteria of 1e-8 and smaller, INTEGRATION = 200 with
# ADAPTIVE = OFF), fixtures/mplus-ug-two-level-regression.json
# (fixtures/make-mplus-ug-two-level.R): runs `-ml` (ESTIMATOR = ML, standard
# errors from the observed information, as latents reports them) and `-mlr`
# (the default sandwich). The posted inputs' own integration (15 adaptive
# points) is 0.013 and 0.009 below these maxima (-1574.798 and -1944.215 in
# the User's Guide outputs): the error is the adaptive rule's (LEARNINGS,
# 2026-12-15), which is why the reference is not the posted output. Mplus
# prints three decimals.
#
# Tolerances, stated before the comparison: log likelihood 1e-3 (half a unit
# of the last printed decimal and Mplus's 200-point rule), number of
# parameters exact, BIC 2e-3, estimates 1e-3, standard errors 1e-3.

ug_regression <- reference_fixture("fixtures/mplus-ug-two-level-regression.json")

ug_regression_value <- function(run, level, block, section, name, column) {
  rows <- ug_regression$parameters
  at <- rows$run == run & rows$level == level & rows$block == block &
    rows$section == section & rows$name == name
  stopifnot("one Mplus row" = sum(at) == 1L)
  rows[[column]][at]
}

# One value of a table of get_results(): the row where every named column
# has the given value.
ug_row <- function(table, column, ...) {
  conditions <- list(...)
  at <- Reduce(`&`, Map(\(name, value) table[[name]] == value, names(conditions), conditions))
  stopifnot("one row of the table" = sum(at) == 1L)
  table[[column]][at]
}

# Mplus's classes in latents' numbering, by a class-specific coefficient.
ug_match_classes <- function(ours, theirs) {
  ours_of <- vapply(theirs, \(value) which.min(abs(ours - value)), integer(1))
  stopifnot("the classes are matched one to one" = !anyDuplicated(ours_of))
  ours_of
}

# The variance of a standard deviation and its delta-method standard error.
ug_variance <- function(sd, se, column) if (column == "estimate") sd^2 else 2 * sd * se

expect_ug_regression <- function(fit, run, pairs, covers, label, errors = "standard errors") {
  stored <- ug_regression$fit[ug_regression$fit$run == run, ]
  fit_table <- as.data.frame(get_results(fit, "fit"))
  expect_reference(as.numeric(logLik(fit)), stored$log_likelihood, reference = ug_regression,
                   covers = covers, tolerance = 1e-3,
                   quantity = sprintf("log likelihood, %s", label))
  expect_reference(attr(logLik(fit), "df"), stored$n_parameters, reference = ug_regression,
                   covers = covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  expect_reference(fit_table$bic_rows, stored$bic, reference = ug_regression, covers = covers,
                   tolerance = 2e-3, quantity = sprintf("BIC (sample size: the rows), %s", label))
  estimates <- pairs("estimate")
  expect_reference(stats::setNames(estimates$ours, estimates$quantity),
                   stats::setNames(estimates$theirs, estimates$quantity),
                   reference = ug_regression, covers = covers, tolerance = 1e-3,
                   quantity = sprintf("estimates, %s", label))
  standard_errors <- pairs("std_error")
  expect_reference(stats::setNames(standard_errors$ours, standard_errors$quantity),
                   stats::setNames(standard_errors$theirs, standard_errors$quantity),
                   reference = ug_regression, covers = covers, tolerance = 1e-3,
                   quantity = sprintf("%s, %s", errors, label))
}

ug_pair <- function(quantity, ours, theirs) {
  data.frame(quantity = quantity, ours = ours, theirs = theirs)
}

# ---- example 10.2 --------------------------------------------------------------

ug_102_covers <- c("mixture_regression()", "logLik.latents_growth_mixture()",
                   "get_results.latents_growth_mixture()")

ug_102_fit <- function(...) {
  data <- utils::read.table(reference_data("data/mplus-ug-ex10.2.dat"),
                            col.names = c("y", "x1", "x2", "w", "class", "clus"))
  mixture_regression(y ~ x1 + x2 + w, data, n_classes = 2, id = "clus", class_level = "group",
                     common = ~ w, membership = ~ w, random = "intercept",
                     random_covariance = "equal", variance = "equal", n_starts = 10, seed = 1,
                     tol = 1e-10, ...)
}

# `scale` multiplies latents' standard errors (1, or the factor that removes
# the cluster correction Mplus's sandwich does not make).
ug_102_pairs <- function(fit, run, column, scale = 1) {
  mplus_column <- if (column == "estimate") "estimate" else "se"
  theirs <- function(level, block, section, name) {
    ug_regression_value(run, level, block, section, name, mplus_column)
  }
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  classes <- as.data.frame(get_results(fit, "classes"))
  random <- as.data.frame(get_results(fit, "random"))
  membership <- as.data.frame(get_results(fit, "membership"))
  ours_of <- ug_match_classes(
    vapply(1:2, \(k) ug_row(coefficients, "estimate", class = sprintf("class_%d", k), term = "x1"),
           numeric(1)),
    vapply(1:2, \(k) ug_regression_value(run, "Between Level", sprintf("Latent Class %d", k),
                                         "Means", "S1", "estimate"), numeric(1)))
  # Mplus's logit is its class 1 against its class 2, latents' its class 2
  # against its class 1.
  logit_sign <- if (column != "estimate" || ours_of[[1L]] == 2L) 1 else -1
  by_class <- do.call(rbind, lapply(1:2, \(k) {
    block <- sprintf("Latent Class %d", k)
    mine <- sprintf("class_%d", ours_of[[k]])
    ours <- function(term) ug_row(coefficients, column, class = mine, term = term)
    rbind(ug_pair(sprintf("class %d intercept", k), ours("(Intercept)"),
                  theirs("Between Level", block, "Intercepts", "Y")),
          ug_pair(sprintf("class %d slope of x1", k), ours("x1"),
                  theirs("Between Level", block, "Means", "S1")),
          ug_pair(sprintf("class %d slope of x2", k), ours("x2"),
                  theirs("Between Level", block, "Means", "S2")))
  }))
  first <- "Latent Class 1"
  categorical <- "Categorical Latent Variables"
  out <- rbind(
    by_class,
    ug_pair("slope of w", ug_row(coefficients, column, class = "common", term = "w"),
            theirs("Between Level", first, "Y ON", "W")),
    ug_pair("residual variance",
            ug_variance(classes$residual_sd[[1L]], classes$residual_sd_std_error[[1L]], column),
            theirs("Within Level", first, "Residual Variances", "Y")),
    ug_pair("random intercept variance", ug_row(random, column, parameter = "variance"),
            theirs("Between Level", first, "Residual Variances", "Y")),
    ug_pair("class logit, intercept",
            logit_sign * ug_row(membership, column, class = "class_2", term = "(Intercept)"),
            theirs("Between Level", categorical, "Intercepts", "CB#1")),
    ug_pair("class logit on w", logit_sign * ug_row(membership, column, class = "class_2", term = "w"),
            theirs("Between Level", categorical, "CB#1 ON", "W")))
  if (column != "estimate") out$ours <- out$ours * scale
  out
}

test_that("User's Guide example 10.2 is Mplus's two-level regression mixture", {
  fit <- ug_102_fit()
  expect_ug_regression(fit, "ex10.2-ml", \(column) ug_102_pairs(fit, "ex10.2-ml", column),
                       ug_102_covers, "User's Guide example 10.2")
})

test_that("the sandwich errors of example 10.2 are Mplus's MLR errors", {
  fit <- ug_102_fit(vcov_type = "robust")
  # latents' cluster-robust covariance carries the factor G / (G - 1) of the
  # 110 clusters, Mplus's MLR does not (test-multilevel-random.R).
  clusters <- 110
  errors <- ug_102_pairs(fit, "ex10.2-mlr", "std_error", scale = sqrt((clusters - 1) / clusters))
  # The residual standard deviation's error is the observed-information one
  # in the table of classes; only the rows with a sandwich error are compared.
  errors <- errors[errors$quantity != "residual variance", ]
  expect_reference(stats::setNames(errors$ours, errors$quantity),
                   stats::setNames(errors$theirs, errors$quantity), reference = ug_regression,
                   covers = ug_102_covers, tolerance = 1e-3,
                   quantity = "sandwich standard errors without the cluster factor, User's Guide example 10.2")
})

# ---- example 10.3 --------------------------------------------------------------

ug_103_covers <- c("mixture_regression()", "logLik.latents_multivariate_regression()",
                   "get_results.latents_multivariate_regression()")
ug_103_items <- paste0("u", 1:6)

ug_103_fit <- function() {
  data <- utils::read.table(reference_data("data/mplus-ug-ex10.3.dat"),
                            col.names = c(ug_103_items, "y", "x1", "x2", "w", "class", "clus"))
  constant <- vapply(ug_103_items, \(item) {
    all(tapply(data[[item]], data$clus, \(values) length(unique(values))) == 1L)
  }, logical(1))
  stopifnot("the indicators are measured on the clusters" = all(constant))
  # One measurement of each indicator a cluster: its first row.
  data[duplicated(data$clus), ug_103_items] <- NA
  none <- rep(list(NULL), length(ug_103_items))
  # The 890 other rows lack the indicators: the warning says so.
  expect_warning(
    fit <- mixture_regression(
      c(list(y ~ x1 + x2 + w), lapply(ug_103_items, \(item) stats::reformulate("1", item))),
      data, n_classes = 2, id = "clus", class_level = "group",
      family = c("gaussian", rep("binomial", length(ug_103_items))),
      common = c(list(~ x1 + x2 + w), none), membership = ~ w, random = c(list(~ 1), none),
      random_covariance = "equal", variance = "equal", n_starts = 10, seed = 1, tol = 1e-10,
      missing = "omit"),
    class = "latents_rows_dropped")
  fit
}

ug_103_pairs <- function(fit, run, column) {
  mplus_column <- if (column == "estimate") "estimate" else "se"
  theirs <- function(level, block, section, name) {
    ug_regression_value(run, level, block, section, name, mplus_column)
  }
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  residual <- as.data.frame(get_results(fit, "residual"))
  random <- as.data.frame(get_results(fit, "random"))
  membership <- as.data.frame(get_results(fit, "membership"))
  ours <- function(outcome, class, term) {
    ug_row(coefficients, column, outcome = outcome, class = class, term = term)
  }
  ours_of <- ug_match_classes(
    vapply(1:2, \(k) ug_row(coefficients, "estimate", outcome = "y",
                            class = sprintf("class_%d", k), term = "(Intercept)"), numeric(1)),
    vapply(1:2, \(k) ug_regression_value(run, "Between Level", sprintf("Latent Class %d", k),
                                         "Intercepts", "Y", "estimate"), numeric(1)))
  logit_sign <- if (column != "estimate" || ours_of[[1L]] == 2L) 1 else -1
  # An Mplus threshold is minus the logit intercept.
  threshold_sign <- if (column == "estimate") -1 else 1
  by_class <- do.call(rbind, lapply(1:2, \(k) {
    block <- sprintf("Latent Class %d", k)
    mine <- sprintf("class_%d", ours_of[[k]])
    rbind(ug_pair(sprintf("class %d intercept of y", k), ours("y", mine, "(Intercept)"),
                  theirs("Between Level", block, "Intercepts", "Y")),
          do.call(rbind, lapply(ug_103_items, \(item) {
            ug_pair(sprintf("class %d threshold of %s", k, item),
                    threshold_sign * ours(item, mine, "(Intercept)"),
                    theirs("Between Level", block, "Thresholds", sprintf("%s$1", toupper(item))))
          })))
  }))
  first <- "Latent Class 1"
  categorical <- "Categorical Latent Variables"
  rbind(
    by_class,
    ug_pair("slope of x1", ours("y", "common", "x1"), theirs("Within Level", first, "Y ON", "X1")),
    ug_pair("slope of x2", ours("y", "common", "x2"), theirs("Within Level", first, "Y ON", "X2")),
    ug_pair("slope of w", ours("y", "common", "w"), theirs("Between Level", first, "Y ON", "W")),
    ug_pair("residual variance",
            ug_variance(ug_row(residual, "estimate", outcome = "y", parameter = "sd"),
                        ug_row(residual, "std_error", outcome = "y", parameter = "sd"), column),
            theirs("Within Level", first, "Residual Variances", "Y")),
    ug_pair("random intercept variance", ug_row(random, column, parameter = "variance"),
            theirs("Between Level", first, "Residual Variances", "Y")),
    ug_pair("class logit, intercept",
            logit_sign * ug_row(membership, column, class = "class_2", term = "(Intercept)"),
            theirs("Between Level", categorical, "Intercepts", "CB#1")),
    ug_pair("class logit on w", logit_sign * ug_row(membership, column, class = "class_2", term = "w"),
            theirs("Between Level", categorical, "CB#1 ON", "W")))
}

test_that("User's Guide example 10.3 is Mplus's mixture with cluster-level indicators", {
  fit <- ug_103_fit()
  expect_ug_regression(fit, "ex10.3-ml", \(column) ug_103_pairs(fit, "ex10.3-ml", column),
                       ug_103_covers, "User's Guide example 10.3")
})
