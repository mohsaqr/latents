# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# A growth mixture with a categorical distal outcome in its likelihood (one
# step): mixture_regression(list(y = y ~ time, u = u ~ 1), random = list(y = ~
# time), variance = c(y = "occasion")), Gaussian trajectories with a random
# intercept and slope, a residual variance per occasion, and an outcome
# measured once per person whose distribution differs by class. Tables:
# get_results(fit, "probabilities"), "probability_differences" and
# "probability_tests".
#
# Data:
#   data/multivariate-outcomes-ex8.6.dat    Mplus User's Guide example 8.6 (500
#                                           persons, four occasions, binary u, x)
#   data/growth-distal-distal3-long.csv     600 persons simulated in the kit
#                                           equivalence/growth-distal (make-data.R,
#                                           seed 20261213): four occasions, x, a
#                                           three-category distal u3 and ub = u3 > 1
# References:
#   Mplus 9.1.1 Demo   STARTS = 100 20, tight convergence. Example 8.6 as posted
#                      (MLR) and with ML standard errors; the three-category distal
#                      outcome as ordinal (CATEGORICAL) and as nominal (NOMINAL), ML;
#                      the binary distal outcome with the residual variances and the
#                      growth-factor covariances class-specific, MLR. Three decimals:
#                      fixtures/growth-distal-mplus.json.
#   Mplus User's Guide the posted output of example 8.6: log likelihood -3693.340,
#                      17 parameters.
#   Latent GOLD 6.1    example 8.6 in syntax, the two growth factors as continuous
#                      latent variables integrated by a Gauss-Hermite rule of 10
#                      nodes each, which is not accurate enough for this model: a
#                      declared difference, shown by evaluating the same rule here.
#                      fixtures/growth-distal-latentgold.json.
#   independent        the likelihood written out with the growth factors integrated
#                      numerically (a Gauss-Hermite product rule built here by the
#                      Golub-Welsch algorithm), which shares no code with the fit.
# lcmm has no categorical outcome measured once per person beside a trajectory
# (its joint models take a time to an event), so it is no reference here.
# Tolerances are stated at each comparison: half a unit of the last printed
# decimal plus 1e-4 for a printed value (6e-4 at three decimals).

mplus <- reference_fixture("fixtures/growth-distal-mplus.json")
latentgold <- reference_fixture("fixtures/growth-distal-latentgold.json")
covers <- c("mixture_regression()", "get_results.latents_multivariate_regression()",
            "as.data.frame.latents_multivariate_regression()",
            "logLik.latents_multivariate_regression()",
            "coef.latents_multivariate_regression()",
            "vcov.latents_multivariate_regression()")

ex86 <- local({
  wide <- utils::read.table(reference_data(file.path("data", "multivariate-outcomes-ex8.6.dat")),
                            col.names = c("u", paste0("y", 1:4), "x", "c"))
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide[c("id", "x", "u", paste0("y", 1:4))], direction = "long",
                         varying = paste0("y", 1:4), v.names = "y", timevar = "time",
                         times = 0:3, idvar = "id")
  # The distal outcome is one value per person: kept on the first occasion.
  long$u[long$time != 0] <- NA
  long
})
distal3 <- utils::read.csv(reference_data(file.path("data", "growth-distal-distal3-long.csv")))
distal3$u3n <- factor(distal3$u3)

fit_distal <- function(formulas, data, family, ...) {
  withCallingHandlers(
    mixture_regression(formulas, data, n_classes = 2, id = "id", class_level = "group",
                       family = c("gaussian", family), random = list(y = ~ time),
                       membership = ~ x, missing = "omit", n_starts = 10, seed = 1,
                       tol = 1e-12, ...),
    latents_rows_dropped = function(condition) invokeRestart("muffleWarning"))
}
fits <- list(
  ex86 = fit_distal(list(y = y ~ time + x + x:time, u = u ~ 1), ex86, "binomial",
                    common = list(y = ~ x + x:time), random_covariance = "equal",
                    variance = c(y = "occasion")),
  ordinal = fit_distal(list(y = y ~ time, u = u3 ~ 1), distal3, "ordinal",
                       random_covariance = "equal", variance = c(y = "occasion")),
  nominal = fit_distal(list(y = y ~ time, u = u3n ~ 1), distal3, "nominal",
                       random_covariance = "equal", variance = c(y = "occasion")),
  byclass = fit_distal(list(y = y ~ time, u = ub ~ 1), distal3, "binomial",
                       random_covariance = "varying",
                       variance = c(y = "occasion_by_class")))

# Every estimate of a fit with its standard error under one kind of covariance,
# one row per class and parameter, in Mplus's terms: growth-factor means and
# regressions, their (co)variances, the residual variance of each occasion (the
# delta method from its standard deviation), and the distal outcome's thresholds
# (binary: minus the intercept; ordinal: as they are) or, for a nominal outcome,
# its logits against the last category (linear combinations of latents' logits
# against the first, with their covariance).
ours_rows <- function(fit, vcov_type) {
  classes <- paste0("class_", 1:2)
  per_class <- function(rows) {
    shared <- which(rows$class %in% c("all", "common"))
    repeated <- rows[rep(shared, times = 2L), ]
    repeated$class <- rep(classes, each = length(shared))
    rbind(rows[setdiff(seq_len(nrow(rows)), shared), ], repeated)
  }
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = vcov_type))
  growth <- subset(coefficients, outcome == "y")
  rows <- data.frame(
    class = growth$class,
    name = c("(Intercept)" = "mean I", time = "mean S", x = "I on X",
             "time:x" = "S on X")[growth$term],
    estimate = growth$estimate, se = growth$std_error)
  residual <- as.data.frame(get_results(fit, "residual", vcov_type = vcov_type))
  rows <- rbind(rows, data.frame(
    class = residual$class,
    name = paste0("residual variance Y", match(residual$occasion, sprintf("time=%d", 0:3))),
    estimate = residual$estimate^2, se = 2 * residual$estimate * residual$std_error))
  random <- subset(as.data.frame(get_results(fit, "random", vcov_type = vcov_type)),
                   parameter != "correlation")
  rows <- rbind(rows, data.frame(
    class = random$class,
    name = ifelse(random$parameter == "covariance", "S with I",
                  ifelse(random$term == "time", "variance S", "variance I")),
    estimate = random$estimate, se = random$std_error))
  distal <- subset(coefficients, outcome == "u")
  family <- distal$family[[1L]]
  if (identical(family, "nominal")) {
    covariance <- vcov(fit, type = vcov_type)
    combine <- function(class, weights) {
      names <- sprintf("u.coefficient.%s.%s:(Intercept)", class, c("2", "3"))
      c(sum(weights * coef(fit)[names]),
        sqrt(drop(weights %*% covariance[names, names] %*% weights)))
    }
    logits <- do.call(rbind, lapply(classes, function(class) {
      first <- combine(class, c(0, -1))
      second <- combine(class, c(1, -1))
      data.frame(class = class, name = c("logit U#1", "logit U#2"),
                 estimate = c(first[[1L]], second[[1L]]), se = c(first[[2L]], second[[2L]]))
    }))
    rows <- rbind(rows, logits)
  } else {
    sign <- if (identical(family, "binomial")) -1 else 1
    rows <- rbind(rows, data.frame(
      class = distal$class,
      name = paste0("threshold U$", if (identical(family, "binomial")) 1L else
        match(distal$term, c("threshold:1|2", "threshold:2|3"))),
      estimate = sign * distal$estimate, se = distal$std_error))
  }
  rows <- per_class(rows)
  membership <- as.data.frame(get_results(fit, "membership", vcov_type = vcov_type))
  rbind(rows, data.frame(class = NA_character_,
                         name = ifelse(membership$term == "x", "C on X", "C intercept"),
                         estimate = membership$estimate, se = membership$std_error))
}

# Mplus's free parameters of MODEL RESULTS in the same terms.
mplus_rows <- function(model) {
  rows <- mplus$parameters[mplus$parameters$model == model, ]
  header <- rows$header
  parameter <- rows$parameter
  is_class <- rows$class == "Categorical.Latent.Variables"
  name <- ifelse(is_class, ifelse(header == "C#1.ON", "C on X", "C intercept"),
          ifelse(header %in% c("I.ON", "S.ON"), paste(sub("[.]ON$", "", header), "on X"),
          ifelse(header == "S.WITH", "S with I",
          ifelse(header == "Thresholds", paste0("threshold U$", sub("^.*[$]", "", parameter)),
          ifelse(grepl("#", parameter), paste0("logit U#", sub("^.*#", "", parameter)),
          ifelse(parameter %in% c("I", "S"),
                 paste(ifelse(header %in% c("Means", "Intercepts"), "mean", "variance"),
                       parameter),
                 paste("residual variance", parameter)))))))
  data.frame(class = ifelse(is_class, NA_integer_, suppressWarnings(as.integer(rows$class))),
             name = name, estimate = rows$estimate, se = rows$se)
}

# The class of latents that each class of Mplus is: by the mean of the
# intercept factor.
mplus_classes <- function(fit, model) {
  theirs <- mplus_rows(model)
  theirs <- theirs[theirs$name == "mean I", ]
  ours <- subset(as.data.frame(get_results(fit, "coefficients")),
                 outcome == "y" & term == "(Intercept)")
  vapply(theirs$estimate[order(theirs$class)], function(value) {
    which.min(abs(ours$estimate - value))
  }, integer(1))
}

# Mplus's MLR covariance is the sandwich itself; latents' `"robust"` carries the
# factor n / (n - 1) over the n independent units (stated in
# ?mixture_regression). Its standard errors are compared with Mplus's MLR after
# taking the factor out, and one comparison below records the difference as it
# is.
mlr_scale <- function(fit, vcov_type) {
  if (identical(vcov_type, "robust")) sqrt((nobs(fit) - 1) / nobs(fit)) else 1
}

compare_model <- function(fit, model, vcov_type, which) {
  scale <- mlr_scale(fit, vcov_type)
  expected <- mplus$fit[mplus$fit$model == model, ]
  expect_reference(as.numeric(logLik(fit)), expected$log_likelihood, reference = mplus,
                   covers = covers, tolerance = 6e-4,
                   quantity = sprintf("log likelihood, %s", which))
  expect_reference(length(coef(fit)), as.integer(expected$n_parameters), reference = mplus,
                   covers = covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, %s", which))
  labels <- mplus_classes(fit, model)
  expect_identical(sort(labels), 1:2)
  theirs <- mplus_rows(model)
  ours <- ours_rows(fit, vcov_type)
  # Mplus's logit is its class 1 against its class 2; latents' its class 2
  # against its class 1.
  sign <- ifelse(is.na(theirs$class) & labels[[1L]] == 1L, -1, 1)
  key <- paste(ifelse(is.na(theirs$class), NA, paste0("class_", labels[theirs$class])),
               theirs$name)
  found <- match(key, paste(ours$class, ours$name))
  expect_false(anyNA(found))
  label <- sprintf("%s%s", theirs$name,
                   ifelse(is.na(theirs$class), "", sprintf(" class %d", theirs$class)))
  invisible(lapply(seq_len(nrow(theirs)), function(i) {
    expect_reference(sign[[i]] * ours$estimate[found[[i]]], theirs$estimate[[i]],
                     reference = mplus, covers = covers, tolerance = 6e-4,
                     quantity = sprintf("estimate %s, %s", label[[i]], which))
    expect_reference(scale * ours$se[found[[i]]], theirs$se[[i]], reference = mplus,
                     covers = covers, tolerance = 6e-4,
                     quantity = sprintf("%s standard error %s, %s", vcov_type, label[[i]],
                                        which))
  }))
  labels
}

# The tables of the distal outcome against Mplus's RESULTS IN PROBABILITY SCALE,
# LATENT CLASS INDICATOR ODDS RATIOS (its class 1 compared with its class 2)
# and equality test.
compare_distal <- function(fit, model, vcov_type, labels, which) {
  scale <- mlr_scale(fit, vcov_type)
  theirs <- mplus$probabilities[mplus$probabilities$model == model, ]
  ours <- as.data.frame(get_results(fit, "probabilities", vcov_type = vcov_type))
  categories <- unique(ours$category)
  found <- match(paste(paste0("class_", labels[theirs$class]), categories[theirs$category]),
                 paste(ours$class, ours$category))
  expect_false(anyNA(found))
  label <- sprintf("class %d category %d, %s", theirs$class, theirs$category, which)
  expect_reference(stats::setNames(ours$estimate[found], label),
                   stats::setNames(theirs$estimate, label), reference = mplus,
                   covers = covers, tolerance = 6e-4,
                   quantity = sprintf("probability of the distal outcome, %s", which))
  expect_reference(stats::setNames(scale * ours$std_error[found], label),
                   stats::setNames(theirs$se, label), reference = mplus, covers = covers,
                   tolerance = 6e-4,
                   quantity = sprintf("%s standard error of the probability, %s", vcov_type,
                                      which))
  ratios <- mplus$odds_ratios[mplus$odds_ratios$model == model, ]
  pairs <- as.data.frame(get_results(fit, "probability_differences", vcov_type = vcov_type))
  # "Category > c" is the odds of category c + 1 or higher.
  category <- categories[ratios$category + (ratios$odds == "above the category")]
  row <- match(category, pairs$category)
  expect_false(anyNA(row))
  # latents' ratio is its class 2 over its class 1; Mplus's its class 1 over
  # its class 2.
  inverted <- labels[[1L]] == 1L
  estimate <- if (inverted) 1 / pairs$odds_ratio[row] else pairs$odds_ratio[row]
  relative <- scale * pairs$odds_ratio_std_error[row] / pairs$odds_ratio[row]
  if (identical(vcov_type, "robust")) {
    # The limits with the factor taken out of the standard error.
    lower <- estimate * exp(-stats::qnorm(0.975) * relative)
    upper <- estimate * exp(stats::qnorm(0.975) * relative)
  } else {
    lower <- if (inverted) 1 / pairs$odds_ratio_high[row] else pairs$odds_ratio_low[row]
    upper <- if (inverted) 1 / pairs$odds_ratio_low[row] else pairs$odds_ratio_high[row]
  }
  label <- sprintf("%s %d, %s", ratios$odds, ratios$category, which)
  compare <- function(values, reference_values, quantity) {
    expect_reference(stats::setNames(values, label), stats::setNames(reference_values, label),
                     reference = mplus, covers = covers, tolerance = 6e-4,
                     quantity = sprintf("%s, %s", quantity, which))
  }
  compare(estimate, ratios$estimate, "odds ratio of the classes")
  compare(estimate * relative, ratios$se,
          sprintf("%s standard error of the odds ratio", vcov_type))
  compare(lower, ratios$lower, "lower limit of the odds ratio")
  compare(upper, ratios$upper, "upper limit of the odds ratio")
  # The difference of the probabilities is that of the two printed ones.
  difference <- theirs$estimate[theirs$class == which(labels == 2L)] -
    theirs$estimate[theirs$class == which(labels == 1L)]
  expect_reference(stats::setNames(pairs$estimate, pairs$category),
                   stats::setNames(difference, pairs$category), reference = mplus,
                   covers = covers, tolerance = 1.1e-3,
                   quantity = sprintf("difference of the probabilities, %s", which),
                   note = "the difference of two values printed to three decimals")
  test <- mplus$tests[mplus$tests$model == model, ]
  if (nrow(test) == 0L) return(invisible())
  ours_test <- as.data.frame(get_results(fit, "probability_tests", vcov_type = vcov_type))
  expect_reference(ours_test$statistic / scale^2, test$statistic, reference = mplus,
                   covers = covers, tolerance = 6e-4,
                   quantity = sprintf("Wald chi-square of equal probabilities, %s", which))
  expect_reference(ours_test$df, test$df, reference = mplus, covers = covers, tolerance = 0,
                   quantity = sprintf("degrees of freedom of that test, %s", which))
}

test_that("User's Guide example 8.6 agrees with Mplus, ML and MLR", {
  fit <- fits$ex86
  expect_true(fit$converged)
  expect_reference(as.numeric(logLik(fit)), -3693.340,
                   reference = "published: Mplus User's Guide example 8.6, posted output",
                   covers = covers, tolerance = 6e-4, quantity = "log likelihood, example 8.6")
  expect_reference(length(coef(fit)), 17L,
                   reference = "published: Mplus User's Guide example 8.6, posted output",
                   covers = covers, tolerance = 0,
                   quantity = "number of free parameters, example 8.6")
  labels <- compare_model(fit, "ex8.6-ml", "observed", "example 8.6, ML")
  compare_distal(fit, "ex8.6-ml", "observed", labels, "example 8.6, ML")
  labels <- compare_model(fit, "ex8.6-mlr", "robust", "example 8.6, MLR")
  compare_distal(fit, "ex8.6-mlr", "robust", labels, "example 8.6, MLR")
})

test_that("a three-category distal outcome agrees with Mplus, ordinal and nominal", {
  labels <- compare_model(fits$ordinal, "distal3-ordinal", "observed", "ordinal distal")
  compare_distal(fits$ordinal, "distal3-ordinal", "observed", labels, "ordinal distal")
  labels <- compare_model(fits$nominal, "distal3-nominal", "observed", "nominal distal")
  compare_distal(fits$nominal, "distal3-nominal", "observed", labels, "nominal distal")
})

test_that("class-specific occasion variances and growth covariances agree with Mplus", {
  labels <- compare_model(fits$byclass, "distal3-binary-byclass", "robust",
                          "binary distal, class-specific variances")
  compare_distal(fits$byclass, "distal3-binary-byclass", "robust", labels,
                 "binary distal, class-specific variances")
})

test_that("latents' robust covariance is Mplus's MLR with the factor n / (n - 1)", {
  fit <- fits$ex86
  n <- nobs(fit)
  ours <- as.data.frame(get_results(fit, "probability_tests", vcov_type = "robust"))$statistic
  theirs <- mplus$tests$statistic[mplus$tests$model == "ex8.6-mlr"]
  expect_known_difference(
    ours, theirs, reference = mplus, covers = covers, tolerance = 6e-4,
    quantity = "Wald chi-square of equal probabilities, example 8.6, MLR, as reported",
    reason = paste(
      "latents' robust covariance is the sandwich times n / (n - 1), n the number of",
      "independent units (500 persons), and Mplus's MLR the sandwich itself: latents'",
      "chi-square is Mplus's times (n - 1) / n, its standard errors Mplus's times",
      "sqrt(n / (n - 1)) (0.1% larger). With the factor taken out every standard error,",
      "odds ratio limit and chi-square agrees with the printed value."),
    agrees_with = "the robust covariance times (n - 1) / n")
  # Shown: 54.035 against 54.143, the ratio (n - 1) / n = 0.998.
  expect_lt(ours, theirs)
  expect_lt(abs(ours / theirs - (n - 1) / n), 2e-5)
})

# Nodes and weights of the Gauss-Hermite rule for a standard normal variable
# (Golub and Welsch, 1969): the eigenvalues of the Jacobi matrix of the
# Hermite polynomials and the squared first components of its eigenvectors.
normal_rule <- function(n) {
  jacobi <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  jacobi[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- off
  jacobi[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- off
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = decomposition$values, weights = decomposition$vectors[1L, ]^2)
}

# The log likelihood of example 8.6 with the growth factors integrated
# numerically: for each person and class, the sum over the nodes of the product
# of the four normal densities given the growth factors, times the probability
# of u. `centred`: the rule is moved to each person's posterior mode of the
# growth factors (so few nodes suffice); otherwise it stays at the factors'
# prior, as Latent GOLD's does.
integrated_likelihood <- function(data, parameters, n_nodes, centred) {
  rule <- normal_rule(n_nodes)
  grid <- as.matrix(expand.grid(a = seq_len(n_nodes), b = seq_len(n_nodes)))
  nodes <- cbind(rule$nodes[grid[, 1L]], rule$nodes[grid[, 2L]])
  log_weights <- log(rule$weights[grid[, 1L]]) + log(rule$weights[grid[, 2L]])
  factor <- t(chol(parameters$covariance))
  design <- cbind(1, 0:3)
  sum(vapply(split(data, data$id), function(person) {
    person <- person[order(person$time), ]
    class_terms <- vapply(1:2, function(k) {
      mean <- drop(design %*% (parameters$means[, k] + parameters$slopes * person$x[[1L]]))
      residual <- person$y - mean
      if (centred) {
        precision <- solve(parameters$covariance) +
          crossprod(design / parameters$sd)
        centre <- drop(solve(precision, crossprod(design / parameters$sd^2, residual)))
        spread <- t(chol(solve(precision)))
        effects <- sweep(nodes %*% t(spread), 2L, centre, "+")
        standard <- t(solve(factor, t(effects)))
        adjust <- log(prod(diag(spread)) / prod(diag(factor))) -
          rowSums(standard^2) / 2 + rowSums(nodes^2) / 2
      } else {
        effects <- nodes %*% t(factor)
        adjust <- 0
      }
      conditional <- vapply(seq_len(nrow(effects)), function(node) {
        sum(stats::dnorm(residual, drop(design %*% effects[node, ]), parameters$sd,
                         log = TRUE))
      }, numeric(1))
      terms <- log_weights + conditional + adjust
      probability <- stats::plogis(parameters$distal[[k]])
      u <- person$u[!is.na(person$u)]
      log(parameters$share(person$x[[1L]])[[k]]) + max(terms) +
        log(sum(exp(terms - max(terms)))) + log(if (u == 1) probability else 1 - probability)
    }, numeric(1))
    max(class_terms) + log(sum(exp(class_terms - max(class_terms))))
  }, numeric(1)))
}

test_that("the likelihood is that of the growth factors integrated numerically", {
  fit <- fits$ex86
  estimates <- coef(fit)
  random <- as.data.frame(get_results(fit, "random"))
  variance <- subset(random, parameter == "variance")$estimate
  covariance <- subset(random, parameter == "covariance")$estimate
  parameters <- list(
    means = matrix(estimates[sprintf("y.coefficient.class_%d.%s", rep(1:2, each = 2L),
                                     c("(Intercept)", "time"))], 2L),
    slopes = estimates[c("y.coefficient.common.x", "y.coefficient.common.time:x")],
    sd = as.data.frame(get_results(fit, "residual"))$estimate,
    covariance = matrix(c(variance[[1L]], covariance, covariance, variance[[2L]]), 2L),
    distal = estimates[sprintf("u.coefficient.class_%d.(Intercept)", 1:2)],
    share = function(x) {
      logit <- estimates[["membership.class_2.(Intercept)"]] +
        estimates[["membership.class_2.x"]] * x
      c(1 - stats::plogis(logit), stats::plogis(logit))
    })
  expect_reference(
    as.numeric(logLik(fit)), integrated_likelihood(ex86, parameters, 12L, centred = TRUE),
    reference = paste("independent: the likelihood with the growth factors integrated by a",
                      "Gauss-Hermite product rule centred at each person's mode"),
    covers = covers, tolerance = 1e-8,
    quantity = "log likelihood of example 8.6 at latents' estimates")
})

test_that("Latent GOLD's 10-node rule is reproduced, and differs from the model's value", {
  rows <- latentgold$parameters
  value <- function(term) rows$estimate[rows$term == term]
  # Latent GOLD's second class is its reference in the class model.
  parameters <- list(
    means = rbind(c(value("y <- 1 | Class(1)"), value("y <- 1 | Class(2)")),
                  c(value("y <- time | Class(1)"), value("y <- time | Class(2)"))),
    slopes = c(value("y <- x"), value("y <- time x")),
    sd = sqrt(vapply(1:4, function(t) value(sprintf("y | occ(%d)", t)), numeric(1))),
    covariance = matrix(c(value("F0"), value("F0 <-> F1"), value("F0 <-> F1"), value("F1")),
                        2L),
    distal = c(value("u(2) <- 1 | Class(1)"), value("u(2) <- 1 | Class(2)")),
    share = function(x) {
      logit <- value("Class(2) <- 1") + value("Class(2) <- x") * x
      c(1 - stats::plogis(logit), stats::plogis(logit))
    })
  expect_reference(length(coef(fits$ex86)), as.integer(latentgold$fit$n_parameters),
                   reference = latentgold, covers = covers, tolerance = 0,
                   quantity = "number of free parameters, example 8.6")
  # Its own rule at its own estimates (printed to four decimals).
  own_rule <- integrated_likelihood(ex86, parameters, 10L, centred = FALSE)
  expect_reference(
    own_rule, latentgold$fit$log_likelihood, reference = latentgold, covers = covers,
    tolerance = 5e-3,
    quantity = paste("log likelihood of Latent GOLD's 10-node rule at its printed estimates,",
                     "evaluated by the independent integration"),
    note = "its estimates are printed to four decimals")
  # The model's likelihood at those estimates is lower than latents' maximum.
  exact <- integrated_likelihood(ex86, parameters, 12L, centred = TRUE)
  expect_lt(exact, as.numeric(logLik(fits$ex86)))
  difference <- as.numeric(logLik(fits$ex86)) - latentgold$fit$log_likelihood
  expect_known_difference(
    as.numeric(logLik(fits$ex86)), latentgold$fit$log_likelihood, reference = latentgold,
    covers = covers, tolerance = 5e-4, quantity = "log likelihood, example 8.6",
    reason = paste(
      "Latent GOLD integrates the two growth factors by a Gauss-Hermite rule of 10 nodes",
      "each, placed at the factors' prior distribution, which is too coarse for four",
      "normal outcomes per person: the rule's value at Latent GOLD's own estimates is",
      "reproduced here by an independent integration, and the model's likelihood at those",
      "estimates is below latents' maximum. latents integrates the factors in closed form",
      "and agrees with Mplus."))
  # Shown: latents 0.54 below the 10-node value.
  expect_lt(difference, 0)
  expect_gt(difference, -0.7)
})
