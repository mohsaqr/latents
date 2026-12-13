# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The joint latent class model of a trajectory and a time to an event,
# mixture_regression() with a list of a Gaussian outcome and a Surv() outcome
# (GRO-18). References:
#
#   lcmm::Jointlcmm()  Weibull hazards, class-specific and proportional
#                      between the classes, in lcmm's two parametrizations
#                      (logscale = TRUE and its default squares), one and two
#                      classes, run here on data/joint-survival.csv
#   Mplus 9.1.1 Demo   a growth mixture with a Cox time to an event
#                      (SURVIVAL = t (ALL)), fixtures/joint-survival-mplus.json
#                      written by fixtures/make-joint-survival-mplus.R
#
# Data, inputs and outputs: the kit equivalence/joint-survival.

joint_data <- function(name) utils::read.csv(reference_data(sprintf("data/%s.csv", name)))
fit_covers <- c("mixture_regression()", "logLik.latents_joint_survival()")
estimate_covers <- c("mixture_regression()", "coef.latents_joint_survival()")
error_covers <- c("mixture_regression()", "vcov.latents_joint_survival()")
formulas <- list(score = y ~ visit, event = Surv(years, event) ~ x)

joint_fit <- function(data, ...) {
  suppressMessages(mixture_regression(formulas, data = data, id = "id",
                                      class_level = "group", n_starts = 6, seed = 1,
                                      tol = 1e-10, ...))
}

lcmm_fit <- function(data, ...) {
  tight <- list(convB = 1e-9, convL = 1e-9, convG = 1e-9, maxiter = 500, verbose = FALSE)
  environment <- environment()
  # lcmm evaluates `survival` with survival::Surv().
  Surv <- survival::Surv
  do.call(lcmm::Jointlcmm, c(list(fixed = y ~ visit, subject = "id", data = data,
                                  hazard = "Weibull"), list(...), tight),
          envir = environment)
}
lcmm_errors <- function(model) {
  # lcmm stores the upper triangle of the covariance of its estimates.
  n <- length(model$best)
  covariance <- matrix(0, n, n)
  covariance[upper.tri(covariance, diag = TRUE)] <- model$V
  sqrt(diag(covariance))
}

# latents' packed estimates in lcmm's order and metric. `classes` gives, for
# each of lcmm's classes, latents' class; lcmm's last class is the reference
# of its membership logits and of its proportional hazards.
#   hazard = "specific": per class log(Weibull1) = -b0 / s, log(Weibull2) =
#     -log s, then the class's log hazard ratio of x, -b / s
#   hazard = "squares": lcmm's default, the square roots of exp(-b0) and 1 / s
#   hazard = "ph": log(Weibull1) and log(Weibull2) of lcmm's last class, the
#     log hazard of each other class against it, one log hazard ratio of x
#   cholesky = TRUE: the Cholesky factor of the random effects' covariance in
#     place of the covariance. lcmm estimates the factor and reports the
#     covariance in `best`, with the standard errors (`V`) of the factor.
to_lcmm <- function(theta, classes, hazard, membership = "(Intercept)", diagonal = FALSE,
                    cholesky = FALSE) {
  value <- function(name) theta[[name]]
  k <- length(classes)
  last <- classes[[k]]
  logit <- function(class, term) {
    if (class == 1L) 0 else value(sprintf("membership:class_%d:%s", class, term))
  }
  member <- if (k == 1L) numeric() else unlist(lapply(membership, function(term) {
    vapply(classes[-k], function(class) logit(class, term) - logit(last, term), numeric(1))
  }))
  scale <- function(class) {
    exp(if ("event:log_scale" %in% names(theta)) value("event:log_scale") else
      value(sprintf("event:class_%d:log_scale", class)))
  }
  location <- function(class) value(sprintf("event:class_%d:(Intercept)", class))
  slope <- function(class) {
    if ("event:common:x" %in% names(theta)) value("event:common:x") else
      value(sprintf("event:class_%d:x", class))
  }
  weibull <- switch(hazard,
    specific = c(unlist(lapply(classes, function(class) {
      c(-location(class) / scale(class), -log(scale(class)))
    })), vapply(classes, function(class) -slope(class) / scale(class), numeric(1))),
    squares = c(unlist(lapply(classes, function(class) {
      c(sqrt(exp(-location(class))), sqrt(1 / scale(class)))
    })), vapply(classes, function(class) -slope(class) / scale(class), numeric(1))),
    ph = c(-location(last) / scale(last), -log(scale(last)),
           vapply(classes[-k], function(class) {
             -(location(class) - location(last)) / scale(last)
           }, numeric(1)), -slope(last) / scale(last)))
  trajectory <- c(vapply(classes, function(class) {
    value(sprintf("score:class_%d:(Intercept)", class))
  }, numeric(1)), vapply(classes, function(class) {
    value(sprintf("score:class_%d:visit", class))
  }, numeric(1)))
  prefix <- "random_cholesky.all.score:"
  a <- exp(value(paste0(prefix, "(Intercept).score:(Intercept)")))
  c_ <- exp(value(paste0(prefix, "visit.score:visit")))
  covariance <- if (diagonal) {
    if (cholesky) c(a, c_) else c(a^2, c_^2)
  } else {
    b <- value(paste0(prefix, "visit.score:(Intercept)"))
    if (cholesky) c(a, b, c_) else c(a^2, a * b, b^2 + c_^2)
  }
  unname(c(member, weibull, trajectory, covariance, exp(value("log_sigma.score.all"))))
}

# Standard errors of the mapped estimates by the delta method, the Jacobian
# of `to_lcmm()` by central differences.
mapped_errors <- function(fit, ...) {
  theta <- coef(fit)
  jacobian <- vapply(seq_along(theta), function(j) {
    step <- 1e-6 * (1 + abs(theta[[j]]))
    up <- theta
    down <- theta
    up[[j]] <- up[[j]] + step
    down[[j]] <- down[[j]] - step
    (to_lcmm(up, ..., cholesky = TRUE) - to_lcmm(down, ..., cholesky = TRUE)) / (2 * step)
  }, numeric(length(to_lcmm(theta, ...))))
  sqrt(diag(jacobian %*% vcov(fit) %*% t(jacobian)))
}

# latents' class of each of lcmm's classes, by the trajectory intercepts.
match_classes <- function(fit, model, k) {
  ours <- coef(fit)[sprintf("score:class_%d:(Intercept)", seq_len(k))]
  theirs <- model$best[names(model$best) %in% sprintf("intercept class%d", seq_len(k))]
  theirs <- utils::tail(theirs, k)
  vapply(theirs, function(one) which.min(abs(ours - one)), integer(1))
}

# lcmm's Fortran writes the normal constant as log(2 * 3.14159265) with a
# single-precision literal, 6.28318548202515: its log likelihood is lower by
# half the number of observations times the log of that over 2 pi (3.07e-5
# with the 2204 observations here). The comparison is in lcmm's constant.
lcmm_constant <- function(n_observations) {
  -n_observations / 2 * (log(6.28318548202515) - log(2 * pi))
}

compare_lcmm <- function(fit, model, label, n_observations, ...) {
  key <- make.unique(names(model$best))
  expect_reference(as.numeric(logLik(fit)) + lcmm_constant(n_observations), model$loglik,
                   reference = "lcmm", covers = fit_covers, tolerance = 1e-6,
                   quantity = sprintf("log likelihood in lcmm's normal constant, %s", label),
                   note = "lcmm takes log(2 pi) from a single-precision literal")
  expect_reference(length(coef(fit)), length(model$best), reference = "lcmm",
                   covers = fit_covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  # lcmm stops at its own criteria (1e-9 here): 1e-4 on an estimate.
  expect_reference(to_lcmm(coef(fit), ...), unname(model$best), reference = "lcmm",
                   covers = estimate_covers, tolerance = 1e-4, key = key,
                   quantity = sprintf("estimates in lcmm's parametrization, %s", label))
  # Both invert the observed information; lcmm's by numerical second
  # derivatives of the log likelihood. lcmm's errors of the random effects
  # are those of the Cholesky factor it estimates.
  expect_reference(mapped_errors(fit, ...), lcmm_errors(model), reference = "lcmm",
                   covers = error_covers, tolerance = 2e-3, measure = "relative", key = key,
                   quantity = sprintf("standard errors in lcmm's parametrization, %s",
                                      label))
}

test_that("one class is lcmm::Jointlcmm()'s", {
  skip_without_reference("lcmm")
  skip_without_reference("survival")
  data <- joint_data("joint-survival")
  fit <- joint_fit(data, n_classes = 1, family = "weibull", random = ~ 1 + visit,
                   random_covariance = "equal", variance = "equal")
  model <- lcmm_fit(data, random = ~ visit, ng = 1,
                    survival = Surv(years, event) ~ x, logscale = TRUE)
  compare_lcmm(fit, model, "one class, Weibull", nrow(data), classes = 1L,
               hazard = "specific")
})

test_that("two classes with class-specific Weibull hazards are lcmm::Jointlcmm()'s", {
  skip_without_reference("lcmm")
  skip_without_reference("survival")
  data <- joint_data("joint-survival")
  fit <- joint_fit(data, n_classes = 2, family = "weibull", random = ~ 1 + visit,
                   membership = ~ x, random_covariance = "equal",
                   variance = c(score = "equal", event = "varying"))
  start <- lcmm_fit(data, random = ~ visit, ng = 1, survival = Surv(years, event) ~ x,
                    logscale = TRUE)
  model <- lcmm_fit(data, mixture = ~ visit, random = ~ visit, classmb = ~ x, ng = 2,
                    survival = Surv(years, event) ~ mixture(x), hazardtype = "Specific",
                    logscale = TRUE, B = start)
  classes <- match_classes(fit, model, 2L)
  compare_lcmm(fit, model, "two classes, class-specific Weibull hazards", nrow(data),
               classes = classes,
               hazard = "specific", membership = c("(Intercept)", "x"))
  # lcmm's default parameters are square roots: the same model, mapped again.
  start <- lcmm_fit(data, random = ~ visit, ng = 1, survival = Surv(years, event) ~ x)
  squares <- lcmm_fit(data, mixture = ~ visit, random = ~ visit, classmb = ~ x, ng = 2,
                      survival = Surv(years, event) ~ mixture(x), hazardtype = "Specific",
                      B = start)
  at <- grepl("Weibull", names(squares$best))
  expect_reference(to_lcmm(coef(fit), match_classes(fit, squares, 2L), "squares",
                           c("(Intercept)", "x"))[at], abs(unname(squares$best[at])),
                   reference = "lcmm", covers = estimate_covers, tolerance = 1e-4,
                   key = names(squares$best)[at],
                   quantity = "Weibull parameters in lcmm's default (square-root) metric")
  # The posterior class probabilities of the persons.
  theirs <- as.matrix(model$pprob[grepl("^prob", names(model$pprob))])[, order(classes)]
  expect_reference(as.vector(fit$posterior), as.vector(theirs), reference = "lcmm",
                   covers = "mixture_regression()", tolerance = 1e-5,
                   quantity = "posterior class probabilities, two classes")
  # The class survival curves at the mean of x, from lcmm's parameters.
  times <- c(1, 2, 4, 6)
  ours <- as.data.frame(get_results(fit, "survival", times = times))
  hazard <- matrix(model$best[grepl("log\\(Weibull", names(model$best))], 2L)
  effect <- utils::tail(model$best[names(model$best) %in% c("x class1", "x class2")], 2L)
  mean_x <- mean(data$x[!duplicated(data$id)])
  expected <- unlist(lapply(order(classes), function(g) {
    exp(-exp(hazard[1L, g]) * times^exp(hazard[2L, g]) * exp(effect[[g]] * mean_x))
  }))
  expect_reference(ours$survival, unname(expected), reference = "lcmm",
                   covers = c("mixture_regression()", "get_results.latents_joint_survival()",
                              "as.data.frame.latents_joint_survival()"),
                   tolerance = 1e-5, key = paste(ours$class, "t =", ours$time),
                   quantity = "class survival functions at the mean of x")
  ratios <- as.data.frame(get_results(fit, "hazard_ratios"))
  expect_reference(ratios$log_hazard_ratio, unname(effect[order(classes)]),
                   reference = "lcmm",
                   covers = c("mixture_regression()", "get_results.latents_joint_survival()"),
                   tolerance = 1e-4, key = ratios$class,
                   quantity = "log hazard ratios of x by class")
  limits <- confint(fit)
  slope <- limits$parameter == sprintf("score:class_%d:visit", classes[[1L]])
  at <- which(names(model$best) == "visit class1")
  expect_reference(c(limits$conf_low[slope], limits$conf_high[slope]),
                   unname(model$best[[at]] + c(-1, 1) * stats::qnorm(0.975) *
                            lcmm_errors(model)[[at]]), reference = "lcmm",
                   covers = c("mixture_regression()", "confint.latents_joint_survival()"),
                   tolerance = 1e-4,
                   quantity = "95% Wald limits of a class's trajectory slope")
})

test_that("Weibull hazards proportional between the classes are lcmm's hazardtype PH", {
  skip_without_reference("lcmm")
  skip_without_reference("survival")
  data <- joint_data("joint-survival")
  fit <- joint_fit(data, n_classes = 2, family = "weibull", random = ~ 1 + visit,
                   random_covariance = "equal", random_diagonal = TRUE, variance = "equal",
                   common = list(event = ~ x))
  start <- lcmm_fit(data, random = ~ visit, ng = 1, idiag = TRUE,
                    survival = Surv(years, event) ~ x, logscale = TRUE)
  model <- lcmm_fit(data, mixture = ~ visit, random = ~ visit, idiag = TRUE, ng = 2,
                    survival = Surv(years, event) ~ x, hazardtype = "PH", logscale = TRUE,
                    B = start)
  compare_lcmm(fit, model, "two classes, proportional Weibull hazards", nrow(data),
               classes = match_classes(fit, model, 2L), hazard = "ph", diagonal = TRUE)
})

mplus <- reference_fixture("fixtures/joint-survival-mplus.json")
mplus_value <- function(run, block, section, name, column = "estimate") {
  rows <- mplus$parameters
  at <- rows$run == run & rows$block == block & rows$section == section & rows$name == name
  stopifnot("one Mplus row" = sum(at) == 1L)
  rows[[column]][at]
}

test_that("a growth mixture with a Cox time to an event is Mplus 9.1.1's", {
  data <- joint_data("joint-survival-short")
  fit <- joint_fit(data, n_classes = 2, family = "cox", random = ~ 1 + visit,
                   random_covariance = "equal", variance = "equal")
  persons <- data[!duplicated(data$id), ]
  # Mplus reports the baseline as a hazard rate, each jump over the time
  # since the previous distinct observed time: a constant of the data.
  events <- persons$years[persons$event == 1]
  knots <- sort(unique(persons$years))
  constant <- -sum(log(diff(c(0, knots))[match(events, knots)]))
  run <- mplus$fit[mplus$fit$run == "jointcox2", ]
  expect_reference(as.numeric(logLik(fit)) + constant, run$log_likelihood, reference = mplus,
                   covers = fit_covers, tolerance = 0.0005,
                   quantity = "log likelihood with Mplus's baseline constant, Cox joint model")
  expect_reference(attr(logLik(fit), "df"), run$n_parameters, reference = mplus,
                   covers = fit_covers, tolerance = 0,
                   quantity = "free parameters, Cox joint model")
  bic <- -2 * (as.numeric(logLik(fit)) + constant) + log(nrow(persons)) * run$n_parameters
  expect_reference(bic, run$bic, reference = mplus, covers = fit_covers, tolerance = 0.001,
                   quantity = "BIC with Mplus's baseline constant, Cox joint model")
  # Mplus's class 1 is the steeper class, latents' class 2.
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  random <- as.data.frame(get_results(fit, "random"))
  residual <- as.data.frame(get_results(fit, "residual"))
  membership <- as.data.frame(get_results(fit, "membership"))
  steep <- which.min(subset(coefficients, outcome == "score" & term == "visit")$estimate)
  stopifnot("Mplus's reference class of the hazard is latents' class 1" = steep == 2L)
  block <- function(class) if (class == steep) "Latent Class 1" else "Latent Class 2"
  row <- function(outcome, class, term) {
    coefficients[coefficients$outcome == outcome & coefficients$class == class &
                   coefficients$term == term, ]
  }
  compared <- list(
    list("mean of i, flat class", row("score", "class_1", "(Intercept)"), block(1L), "Means", "I", 1),
    list("mean of s, flat class", row("score", "class_1", "visit"), block(1L), "Means", "S", 1),
    list("mean of i, steep class", row("score", "class_2", "(Intercept)"), block(2L), "Means", "I", 1),
    list("mean of s, steep class", row("score", "class_2", "visit"), block(2L), "Means", "S", 1),
    list("t ON x, flat class", row("event", "class_1", "x"), block(1L), "T ON", "X", 1),
    list("t ON x, steep class", row("event", "class_2", "x"), block(2L), "T ON", "X", 1),
    # latents' intercept is the steep class against the flat one; Mplus's
    # [t] is the flat class against the steep one.
    list("[t], flat against steep class", row("event", "class_2", "(Intercept)"), block(1L),
         "Intercepts", "T", -1),
    list("variance of i", random[1L, ], "Latent Class 1", "Variances", "I", 1),
    list("covariance of i and s", random[2L, ], "Latent Class 1", "I WITH", "S", 1),
    list("variance of s", random[3L, ], "Latent Class 1", "Variances", "S", 1),
    list("logit of the steep class", membership, "Categorical Latent Variables",
         "Means", "C#1", 1))
  key <- vapply(compared, `[[`, character(1), 1L)
  ours <- vapply(compared, function(one) one[[6L]] * one[[2L]]$estimate, numeric(1))
  errors <- vapply(compared, function(one) one[[2L]]$std_error, numeric(1))
  theirs <- function(column, run = "jointcox2") {
    vapply(compared, function(one) {
      mplus_value(run, one[[3L]], one[[4L]], one[[5L]], column)
    }, numeric(1))
  }
  estimate_covers <- c("mixture_regression()", "get_results.latents_joint_survival()")
  # Mplus prints three decimals (half a unit, 0.0005) and stops at its own
  # criterion: 0.0006.
  expect_reference(ours, theirs("estimate"), reference = mplus, covers = estimate_covers,
                   tolerance = 0.0006, key = key,
                   quantity = "estimates, Cox joint model")
  expect_reference(residual$estimate^2,
                   mplus_value("jointcox2", "Latent Class 1", "Residual Variances", "Y0"),
                   reference = mplus, covers = estimate_covers, tolerance = 0.0006,
                   quantity = "residual variance, Cox joint model")
  # The residual variance does not depend on the classes or the baseline:
  # its error agrees (delta method from the standard deviation's).
  expect_reference(2 * residual$estimate * residual$std_error,
                   mplus_value("jointcox2", "Latent Class 1", "Residual Variances", "Y0",
                               "se"),
                   reference = mplus, covers = estimate_covers, tolerance = 0.0005,
                   quantity = "standard error of the residual variance, Cox joint model")
  reason <- paste(
    "Mplus treats the non-parametric baseline as auxiliary and does not document how",
    "its uncertainty enters the standard errors: its errors are 0 to 17 percent below",
    "latents', which inverts the full observed information, baseline jumps included",
    "(the same difference as for the Cox mixtures, test-survival-mixture.R). latents'",
    "errors equal, to six digits, those of a numerical Hessian of the profile log",
    "likelihood written without latents' likelihood code or score",
    "(equivalence/joint-survival/profile-check.R), and their coverage in the kit's",
    "simulation (cox design, 100 replicates) is 0.90 to 0.99.")
  expect_known_difference(
    errors, theirs("se"), reference = mplus, covers = error_covers, tolerance = 0.0005,
    key = key, quantity = "standard errors (ML), Cox joint model", reason = reason,
    agrees_with = "a numerical Hessian of the profile log likelihood (numDeriv)")
  robust <- as.data.frame(get_results(fit, "coefficients", vcov_type = "robust"))
  robust_rows <- list(c("score", "class_1", "(Intercept)", block(1L), "Means", "I"),
                      c("score", "class_1", "visit", block(1L), "Means", "S"),
                      c("score", "class_2", "(Intercept)", block(2L), "Means", "I"),
                      c("score", "class_2", "visit", block(2L), "Means", "S"),
                      c("event", "class_1", "x", block(1L), "T ON", "X"),
                      c("event", "class_2", "x", block(2L), "T ON", "X"))
  expect_known_difference(
    vapply(robust_rows, function(one) {
      robust$std_error[robust$outcome == one[[1L]] & robust$class == one[[2L]] &
                         robust$term == one[[3L]]]
    }, numeric(1)),
    vapply(robust_rows, function(one) {
      mplus_value("jointcox2mlr", one[[4L]], one[[5L]], one[[6L]], "se")
    }, numeric(1)),
    reference = mplus, covers = error_covers, tolerance = 0.0005,
    key = key[1:6], quantity = "standard errors (MLR / robust), Cox joint model",
    reason = reason,
    agrees_with = "a numerical Hessian of the profile log likelihood (numDeriv), for the bread")
})
