# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Discrete-time survival predicted by growth trajectory classes (GRO-19;
# Muthen & Masyn, 2005): mixture_regression() with a list of a repeated
# Gaussian outcome and a Surv(period, event) outcome,
# family = "discrete_survival". References:
#
#   Mplus 9.1.1   User's Guide example 8.16 (`i s | y1@0 y2@1 y3@2;
#                 f BY u1-u4@1;`, CATEGORICAL = u1-u4 missing after the
#                 event), the input as posted and at tight convergence, ML
#                 and MLR, on four simulated data sets (the example's data
#                 file is not posted): two classes (a, b), three classes (c),
#                 a covariate of the hazard (d). Stored in
#                 fixtures/discrete-survival-growth-mplus.json by
#                 fixtures/make-discrete-survival-growth-mplus.R.
#   stats::glm, lme4   with one class the model factorizes: a logistic
#                 regression of the person-period rows and a linear mixed
#                 model, run here.
#
# Data, inputs and outputs: the kit equivalence/discrete-survival-growth.
#
# Mplus's parameters from latents': with latents' class c(m) shown as Mplus's
# class m and K Mplus's last class, the threshold of period j is
# -(tau_j + alpha_c(K)), the mean of f in class m alpha_c(m) - alpha_c(K) and
# the class logit gamma_c(m) - gamma_c(K) (alpha and gamma zero in latents'
# class 1). Mplus's MLR errors are latents' robust errors times
# sqrt((n - 1) / n). Tolerances are half a unit of Mplus's last printed place.

growth_data <- function(set) {
  utils::read.csv(reference_data(sprintf("data/discrete-survival-growth-%s.csv", set)))
}
fit_covers <- c("mixture_regression()", "logLik.latents_joint_survival()")
estimate_covers <- c("mixture_regression()", "coef.latents_joint_survival()",
                     "get_results.latents_joint_survival()")
error_covers <- c("mixture_regression()", "vcov.latents_joint_survival()",
                  "get_results.latents_joint_survival()")

growth_fit <- function(data, n_classes, covariate = FALSE, ...) {
  suppressMessages(mixture_regression(
    list(y = y ~ time,
         event = if (covariate) Surv(period, event) ~ x else Surv(period, event) ~ 1),
    data = data, n_classes = n_classes, family = "discrete_survival", id = "person",
    class_level = "group", random = ~ time, random_covariance = "equal",
    variance = c(y = "occasion"), common = if (covariate) list(event = ~ x),
    n_starts = 12, seed = 1, tol = 1e-12, ...))
}

mplus <- reference_fixture("fixtures/discrete-survival-growth-mplus.json")

# All orderings of k classes.
orderings <- function(k) {
  if (k == 1L) return(list(1L))
  unlist(lapply(seq_len(k), function(first) lapply(orderings(k - 1L), function(rest) {
    c(first, setdiff(seq_len(k), first)[rest])
  })), recursive = FALSE)
}

# latents' value and standard error of every row Mplus prints for `run`.
# `scale` turns latents' errors into Mplus's (MLR).
mapped <- function(fit, run, vcov_type, scale) {
  printed <- mplus$parameters[mplus$parameters$run == run, , drop = FALSE]
  theta <- coef(fit)
  covariance <- vcov(fit, type = vcov_type)
  k <- fit$spec$n_classes
  at <- function(name) match(name, names(theta))
  unit <- function(positions, signs) {
    row <- numeric(length(theta))
    kept <- !is.na(positions)
    row[positions[kept]] <- signs[kept]
    row
  }
  # Positions of alpha and gamma of a class (none for class 1, whose value is zero).
  level <- function(class) if (class == 1L) NA else at(sprintf("event:class_%d:(Intercept)", class))
  logit <- function(class) {
    if (class == 1L) NA else at(sprintf("membership:class_%d:(Intercept)", class))
  }
  random <- as.data.frame(get_results(fit, "random", vcov_type = vcov_type))
  residual <- as.data.frame(get_results(fit, "residual", vcov_type = vcov_type))
  # Classes are paired on the trajectories: the ordering nearest Mplus's
  # printed means of i and s.
  mean_of <- function(perm, name) {
    unname(theta[sprintf("y:class_%d:%s", perm, if (name == "I") "(Intercept)" else "time")])
  }
  means <- printed[printed$section == "Means" & printed$name %in% c("I", "S") &
                     grepl("^Latent Class", printed$block), ]
  class_of <- as.integer(sub("Latent Class ", "", means$block))
  gaps <- vapply(orderings(k), function(perm) {
    max(abs(mapply(function(m, name) mean_of(perm[[m]], name), class_of, means$name) -
              means$estimate))
  }, numeric(1))
  perm <- orderings(k)[[which.min(gaps)]]
  last <- perm[[k]]
  one <- function(index) {
    row <- printed[index, ]
    m <- if (grepl("^Latent Class", row$block)) as.integer(sub("Latent Class ", "", row$block))
    linear <- function(jacobian, constant = 0) {
      c(sum(jacobian * theta) + constant, sqrt(drop(jacobian %*% covariance %*% jacobian)))
    }
    table_row <- function(found, square = FALSE) {
      stopifnot("one row of latents' table" = nrow(found) == 1L)
      if (square) c(found$estimate^2, 2 * found$estimate * found$std_error) else
        c(found$estimate, found$std_error)
    }
    value <- if (row$section == "Means" && row$name %in% c("I", "S")) {
      linear(unit(at(sprintf("y:class_%d:%s", perm[[m]],
                             if (row$name == "I") "(Intercept)" else "time")), 1))
    } else if (row$section == "Means" && row$name == "F") {
      linear(unit(c(level(perm[[m]]), level(last)), c(1, -1)))
    } else if (row$section == "Thresholds") {
      period <- as.integer(sub("^U([0-9]+)\\$1$", "\\1", row$name))
      linear(unit(c(at(sprintf("event:period:%d", period)), level(last)), c(-1, -1)))
    } else if (grepl("^U[0-9]+ ON$", row$section)) {
      linear(unit(at("event:common:x"), 1))
    } else if (row$section == "Variances") {
      term <- if (row$name == "I") "(Intercept)" else "time"
      table_row(random[random$parameter == "variance" & random$term == term, ])
    } else if (row$section == "S WITH") {
      table_row(random[random$parameter == "covariance", ])
    } else if (row$section == "Residual Variances") {
      occasion <- as.integer(sub("^Y", "", row$name))
      table_row(residual[order(residual$occasion), ][occasion, ], square = TRUE)
    } else if (row$block == "Categorical Latent Variables") {
      shown <- as.integer(sub("^C#", "", row$name))
      linear(unit(c(logit(perm[[shown]]), logit(last)), c(1, -1)))
    } else stop("a Mplus row without a latents quantity: ", row$section, " ", row$name)
    data.frame(label = sprintf("%s, %s %s", row$block, row$section, row$name),
               mplus = row$estimate, mplus_se = row$se, latents = value[[1L]],
               latents_se = value[[2L]] * scale, stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(seq_len(nrow(printed)), one))
}

compare_run <- function(fit, run, n, vcov_type, label) {
  printed <- mplus$fit[mplus$fit$run == run, ]
  expect_reference(as.numeric(logLik(fit)), printed$log_likelihood, reference = mplus,
                   covers = fit_covers, tolerance = 0.0005,
                   quantity = sprintf("log likelihood, %s", label))
  expect_reference(attr(logLik(fit), "df"), printed$n_parameters, reference = mplus,
                   covers = fit_covers, tolerance = 0,
                   quantity = sprintf("free parameters, %s", label))
  expect_reference(-2 * as.numeric(logLik(fit)) + log(n) * attr(logLik(fit), "df"),
                   printed$bic, reference = mplus, covers = fit_covers, tolerance = 0.001,
                   quantity = sprintf("BIC, %s", label))
  rows <- mapped(fit, run, vcov_type,
                 if (identical(vcov_type, "robust")) sqrt((n - 1) / n) else 1)
  expect_reference(stats::setNames(rows$latents, rows$label),
                   stats::setNames(rows$mplus, rows$label), reference = mplus,
                   covers = estimate_covers, tolerance = 0.0005,
                   quantity = sprintf("estimates in Mplus's parameters, %s", label))
  expect_reference(stats::setNames(rows$latents_se, rows$label),
                   stats::setNames(rows$mplus_se, rows$label), reference = mplus,
                   covers = error_covers, tolerance = 0.0005,
                   quantity = sprintf("standard errors (%s), %s",
                                      if (identical(vcov_type, "robust")) "MLR" else "ML",
                                      label))
}

sets <- list(
  list(set = "a", classes = 2L, covariate = FALSE, ml = "dtsaml", mlr = "dtsamlr",
       label = "example 8.16's model, data a"),
  list(set = "b", classes = 2L, covariate = FALSE, ml = "dtsbml", mlr = "dtsbmlr",
       label = "example 8.16's model, data b"),
  list(set = "c", classes = 3L, covariate = FALSE, ml = "dtscml", mlr = "dtscmlr",
       label = "three classes, data c"),
  list(set = "d", classes = 2L, covariate = TRUE, ml = "dtsdml", mlr = "dtsdmlr",
       label = "a covariate of the hazard, data d"))

invisible(lapply(sets, function(one) {
  test_that(sprintf("growth classes with a discrete-time event are Mplus 9.1.1's: %s",
                    one$label), {
    data <- growth_data(one$set)
    n <- length(unique(data$person))
    fit <- growth_fit(data, one$classes, one$covariate)
    expect_true(fit$converged)
    compare_run(fit, one$ml, n, "observed", sprintf("%s, ML", one$label))
    compare_run(fit, one$mlr, n, "robust", sprintf("%s, MLR", one$label))
  })
}))

test_that("example 8.16's input as posted is reproduced at its default convergence", {
  data <- growth_data("a")
  n <- length(unique(data$person))
  fit <- growth_fit(data, 2L)
  printed <- mplus$fit[mplus$fit$run == "ex8.16a", ]
  # Mplus at its default convergence criteria: the printed log likelihood is
  # compared at its three decimals, the estimates within two units of the last
  # printed place (the tight runs above are compared at half a unit).
  expect_reference(as.numeric(logLik(fit)), printed$log_likelihood, reference = mplus,
                   covers = fit_covers, tolerance = 0.001,
                   quantity = "log likelihood, example 8.16 as posted, data a")
  expect_reference(attr(logLik(fit), "df"), printed$n_parameters, reference = mplus,
                   covers = fit_covers, tolerance = 0,
                   quantity = "free parameters, example 8.16 as posted, data a")
  rows <- mapped(fit, "ex8.16a", "robust", sqrt((n - 1) / n))
  expect_reference(stats::setNames(rows$latents, rows$label),
                   stats::setNames(rows$mplus, rows$label), reference = mplus,
                   covers = estimate_covers, tolerance = 0.002,
                   quantity = "estimates in Mplus's parameters, example 8.16 as posted, data a")
  expect_reference(stats::setNames(rows$latents_se, rows$label),
                   stats::setNames(rows$mplus_se, rows$label), reference = mplus,
                   covers = error_covers, tolerance = 0.002,
                   quantity = "standard errors (MLR), example 8.16 as posted, data a")
})

test_that("with one class the model is a logistic regression and a mixed model", {
  skip_without_reference("lme4")
  data <- growth_data("d")
  fit <- suppressMessages(mixture_regression(
    list(y = y ~ time, event = Surv(period, event) ~ x), data = data, n_classes = 1,
    family = "discrete_survival", id = "person", class_level = "group", random = ~ time,
    n_starts = 1, seed = 1, tol = 1e-12))
  persons <- data[data$time == 0, ]
  rows <- persons[rep(seq_len(nrow(persons)), persons$period), ]
  rows$at <- sequence(persons$period)
  rows$occurred <- as.numeric(rows$at == rows$period & rows$event == 1)
  hazard <- stats::glm(occurred ~ 0 + factor(at) + x, family = stats::binomial(), data = rows,
                       control = stats::glm.control(epsilon = 1e-13, maxit = 100))
  growth <- lme4::lmer(y ~ time + (time | person), data = data, REML = FALSE)
  theta <- coef(fit)
  names_ours <- c(sprintf("event:period:%d", 1:4), "event:class_1:x")
  labels <- c(sprintf("logit hazard of period %d", 1:4), "log odds ratio of x")
  # The joint search stops when the largest score per person is under 1e-5
  # (the help topic joint-survival, Estimation), which leaves a logit within
  # about 1e-6 of the maximum (1.05e-6 on these data against glm at its
  # default criterion); the tolerance is ten times that.
  expect_reference(stats::setNames(unname(theta[names_ours]), labels),
                   stats::setNames(unname(stats::coef(hazard)), labels), reference = "stats",
                   covers = estimate_covers[1:2], tolerance = 1e-5,
                   quantity = "hazard coefficients, one class, data d")
  expect_reference(stats::setNames(unname(sqrt(diag(vcov(fit)))[names_ours]), labels),
                   stats::setNames(unname(sqrt(diag(stats::vcov(hazard)))), labels),
                   reference = "stats", covers = error_covers[1:2], tolerance = 1e-5,
                   quantity = "standard errors of the hazard coefficients, one class, data d")
  expect_reference(as.numeric(logLik(fit)) - as.numeric(stats::logLik(hazard)),
                   as.numeric(stats::logLik(growth)), reference = "lme4",
                   covers = fit_covers, tolerance = 1e-5,
                   quantity = "log likelihood less the logistic regression's, one class, data d")
  growth_names <- c("y:class_1:(Intercept)", "y:class_1:time")
  expect_reference(stats::setNames(unname(theta[growth_names]), c("intercept", "time")),
                   stats::setNames(unname(lme4::fixef(growth)), c("intercept", "time")),
                   reference = "lme4", covers = estimate_covers[1:2], tolerance = 1e-5,
                   quantity = "trajectory coefficients, one class, data d")
})
