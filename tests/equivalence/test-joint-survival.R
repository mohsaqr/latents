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

# Tolerances against lcmm are the agreement shown on the three models (R
# 4.6.2, lcmm 2.2.2, in the kit's README) with a margin of 12 to 28 times for
# other platforms, 100 times for the log likelihood: log likelihood 1.0e-11,
# estimates 4.1e-7, square-root metric 3.6e-8, posteriors 4.2e-7, survival
# functions 6.3e-8, log hazard ratios 1.2e-7, Wald limits 7.5e-7. The
# standard errors agree to 8.8e-4 relative (lcmm differentiates its log
# likelihood twice numerically), under 2e-3.
compare_lcmm <- function(fit, model, label, n_observations, ...) {
  key <- make.unique(names(model$best))
  expect_reference(as.numeric(logLik(fit)) + lcmm_constant(n_observations), model$loglik,
                   reference = "lcmm", covers = fit_covers, tolerance = 1e-9,
                   quantity = sprintf("log likelihood in lcmm's normal constant, %s", label),
                   note = "lcmm takes log(2 pi) from a single-precision literal")
  expect_reference(length(coef(fit)), length(model$best), reference = "lcmm",
                   covers = fit_covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  # lcmm stops at its own criteria (1e-9 here).
  expect_reference(to_lcmm(coef(fit), ...), unname(model$best), reference = "lcmm",
                   covers = estimate_covers, tolerance = 1e-5, key = key,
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
                   reference = "lcmm", covers = estimate_covers, tolerance = 1e-6,
                   key = names(squares$best)[at],
                   quantity = "Weibull parameters in lcmm's default (square-root) metric")
  # The posterior class probabilities of the persons.
  theirs <- as.matrix(model$pprob[grepl("^prob", names(model$pprob))])[, order(classes)]
  expect_reference(as.vector(fit$posterior), as.vector(theirs), reference = "lcmm",
                   covers = "mixture_regression()", tolerance = 5e-6,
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
                   tolerance = 1e-6, key = paste(ours$class, "t =", ours$time),
                   quantity = "class survival functions at the mean of x")
  ratios <- as.data.frame(get_results(fit, "hazard_ratios"))
  expect_reference(ratios$log_hazard_ratio, unname(effect[order(classes)]),
                   reference = "lcmm",
                   covers = c("mixture_regression()", "get_results.latents_joint_survival()"),
                   tolerance = 2e-6, key = ratios$class,
                   quantity = "log hazard ratios of x by class")
  limits <- confint(fit)
  slope <- limits$parameter == sprintf("score:class_%d:visit", classes[[1L]])
  at <- which(names(model$best) == "visit class1")
  expect_reference(c(limits$conf_low[slope], limits$conf_high[slope]),
                   unname(model$best[[at]] + c(-1, 1) * stats::qnorm(0.975) *
                            lcmm_errors(model)[[at]]), reference = "lcmm",
                   covers = c("mixture_regression()", "confint.latents_joint_survival()"),
                   tolerance = 1e-5,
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
})

# The Cox joint likelihood of the fixture's model written out, with no use of
# latents' likelihood code or score: a multivariate normal density per person
# and class by solve() and determinant(), and the Breslow step-function
# hazard. `theta` holds, in this order, the means of the intercept and slope
# of class 1 and of class 2, the residual variance, the variance of the
# intercept, the covariance and the variance of the slope, the log hazard
# ratios of x in class 1 and class 2, the class intercept of the hazard and
# the logit of class 2: Mplus's parameters (its [t] and its logit with the
# other sign). Two baselines are profiled at `theta`:
#
#   profile     the jumps that maximize the log likelihood at `theta`, the
#               fixed point of the Breslow update (posteriors recomputed)
#   convention  the Breslow jumps with the posterior class probabilities
#               held at their values at the estimate, so that the baseline
#               moves with `theta` through exp(x'b) only: the baseline of
#               the M-step, not the profile likelihood
#
# Each is returned per person, for a Hessian of the sum and for the scores.
cox_joint_written_out <- function(data, packed) {
  data <- data[order(data$id, data$visit), ]
  persons <- data[!duplicated(data$id), ]
  n <- nrow(persons)
  pattern <- vapply(split(data$visit, data$id), paste, character(1), collapse = " ")
  # Persons with the same visits share a covariance matrix.
  blocks <- lapply(split(seq_len(n), pattern), function(members) {
    rows <- data[data$id %in% persons$id[members], ]
    visits <- rows$visit[rows$id == persons$id[[members[[1L]]]]]
    list(members = members, design = cbind(1, visits),
         y = matrix(rows$y, length(members), length(visits), byrow = TRUE))
  })
  event_times <- sort(unique(persons$years[persons$event == 1]))
  n_events <- as.vector(table(persons$years[persons$event == 1]))
  last <- findInterval(persons$years, event_times)
  own <- match(persons$years, event_times)
  own[is.na(own)] <- 1L
  at_risk <- outer(last, seq_along(event_times), ">=") * 1
  # latents' packed vector (log residual standard deviation, Cholesky factor
  # of the random effects' covariance with log diagonal) in `theta`'s terms.
  natural <- function(p) {
    c(p[1:4], exp(2 * p[[5L]]), exp(2 * p[[6L]]), exp(p[[6L]]) * p[[7L]],
      p[[7L]]^2 + exp(2 * p[[8L]]), p[9:12])
  }
  growth_terms <- function(theta) {
    covariance <- matrix(c(theta[[6L]], theta[[7L]], theta[[7L]], theta[[8L]]), 2L)
    by_block <- lapply(blocks, function(block) {
      v <- block$design %*% covariance %*% t(block$design) +
        diag(theta[[5L]], nrow(block$design))
      inverse <- solve(v)
      constant <- nrow(v) * log(2 * pi) + as.numeric(determinant(v)$modulus)
      vapply(1:2, function(k) {
        mean_k <- as.vector(block$design %*% theta[c(2L * k - 1L, 2L * k)])
        r <- sweep(block$y, 2L, mean_k)
        -0.5 * (constant + rowSums((r %*% inverse) * r))
      }, numeric(length(block$members)))
    })
    out <- matrix(0, n, 2L)
    out[unlist(lapply(blocks, `[[`, "members")), ] <- do.call(rbind, by_block)
    out
  }
  class_terms <- function(theta, jump, growth) {
    eta <- cbind(theta[[9L]] * persons$x, theta[[11L]] + theta[[10L]] * persons$x)
    prior_2 <- stats::plogis(theta[[12L]])
    log_joint <- persons$event * (log(jump[own]) + eta) -
      c(0, cumsum(jump))[last + 1L] * exp(eta) + growth +
      matrix(log(c(1 - prior_2, prior_2)), n, 2L, byrow = TRUE)
    list(log_joint = log_joint, relative = exp(eta))
  }
  total <- function(log_joint) {
    top <- apply(log_joint, 1L, max)
    top + log(rowSums(exp(log_joint - top)))
  }
  breslow <- function(weights) n_events / as.vector(crossprod(at_risk, weights))
  profile_jumps <- function(theta, growth, jump) {
    # Sequential: each Breslow update starts from the last (EM in the jumps).
    for (iteration in seq_len(20000L)) {
      terms <- class_terms(theta, jump, growth)
      posterior <- exp(terms$log_joint - total(terms$log_joint))
      updated <- breslow(rowSums(posterior * terms$relative))
      moved <- max(abs(updated - jump) / jump)
      jump <- updated
      if (moved < 1e-14) break
    }
    stopifnot("the baseline's fixed point was reached" = moved < 1e-14)
    jump
  }
  at <- natural(packed)
  growth_at <- growth_terms(at)
  jump_at <- profile_jumps(at, growth_at, n_events / colSums(at_risk))
  terms_at <- class_terms(at, jump_at, growth_at)
  posterior_at <- exp(terms_at$log_joint - total(terms_at$log_joint))
  profile <- function(theta) {
    growth <- growth_terms(theta)
    total(class_terms(theta, profile_jumps(theta, growth, jump_at), growth)$log_joint)
  }
  convention <- function(theta) {
    growth <- growth_terms(theta)
    relative <- class_terms(theta, jump_at, growth)$relative
    total(class_terms(theta, breslow(rowSums(posterior_at * relative)), growth)$log_joint)
  }
  list(natural = natural, theta = at, n = n, profile = profile, convention = convention)
}

test_that("the Cox joint model's standard errors are those of the profile likelihood, and Mplus's those of its baseline convention", {
  skip_without_reference("numDeriv")
  data <- joint_data("joint-survival-short")
  fit <- joint_fit(data, n_classes = 2, family = "cox", random = ~ 1 + visit,
                   random_covariance = "equal", variance = "equal")
  stopifnot("the packed vector is the one `cox_joint_written_out()` reads" = identical(
    names(coef(fit)),
    c("score:class_1:(Intercept)", "score:class_1:visit", "score:class_2:(Intercept)",
      "score:class_2:visit", "log_sigma.score.all",
      "random_cholesky.all.score:(Intercept).score:(Intercept)",
      "random_cholesky.all.score:visit.score:(Intercept)",
      "random_cholesky.all.score:visit.score:visit", "event:class_1:x", "event:class_2:x",
      "event:class_2:(Intercept)", "membership:class_2:(Intercept)")))
  packed <- unname(coef(fit))
  written <- cox_joint_written_out(data, packed)
  independent <- "independent: Cox joint likelihood written out, baseline profiled by its fixed point, numDeriv"
  expect_reference(as.numeric(logLik(fit)), sum(written$profile(written$theta)),
                   reference = independent, covers = fit_covers, tolerance = 1e-8,
                   quantity = "log likelihood at latents' estimates, Cox joint model")
  # (i) latents' errors are those of the profile likelihood. The inverse of
  # minus the Hessian of the profile log likelihood is the covariance of the
  # structural parameters under the full information, baseline jumps
  # included. Agreement shown: 8.4e-8 (the two numerical differentiations).
  packed_profile <- function(p) written$profile(written$natural(p))
  hessian <- numDeriv::hessian(function(p) sum(packed_profile(p)), packed)
  bread <- solve(-hessian)
  expect_reference(unname(sqrt(diag(vcov(fit)))), sqrt(diag(bread)), reference = independent,
                   covers = error_covers, tolerance = 1e-6, key = names(coef(fit)),
                   quantity = "standard errors (observed information), Cox joint model")
  # The robust errors are the sandwich of the persons' efficient scores, the
  # derivatives of each person's profile log likelihood, with latents'
  # factor n / (n - 1).
  scores <- numDeriv::jacobian(packed_profile, packed)
  sandwich <- bread %*% crossprod(scores) %*% bread * written$n / (written$n - 1)
  expect_reference(unname(sqrt(diag(vcov(fit, type = "robust")))), sqrt(diag(sandwich)),
                   reference = independent, covers = error_covers, tolerance = 1e-6,
                   key = names(coef(fit)),
                   quantity = "standard errors (robust), Cox joint model")

  # (ii) Mplus's printed errors are those of its convention, computed here
  # from latents' estimates: the Hessian of the log likelihood whose Breslow
  # baseline holds the posterior class probabilities at the estimate. In
  # Mplus's parameters and order of `theta`.
  rows <- list(c("Latent Class 2", "Means", "I"), c("Latent Class 2", "Means", "S"),
               c("Latent Class 1", "Means", "I"), c("Latent Class 1", "Means", "S"),
               c("Latent Class 1", "Residual Variances", "Y0"),
               c("Latent Class 1", "Variances", "I"), c("Latent Class 1", "I WITH", "S"),
               c("Latent Class 1", "Variances", "S"), c("Latent Class 2", "T ON", "X"),
               c("Latent Class 1", "T ON", "X"), c("Latent Class 2", "Intercepts", "T"),
               c("Categorical Latent Variables", "Means", "C#1"))
  key <- c("mean of i, flat class", "mean of s, flat class", "mean of i, steep class",
           "mean of s, steep class", "residual variance", "variance of i",
           "covariance of i and s", "variance of s", "t ON x, flat class",
           "t ON x, steep class", "[t], flat against steep class",
           "logit of the steep class")
  printed <- function(run, column) {
    vapply(rows, function(one) mplus_value(run, one[[1L]], one[[2L]], one[[3L]], column),
           numeric(1))
  }
  # Mplus's [t] is the flat class against the steep one; its C#1 is the steep class.
  signs <- c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 1)
  stopifnot("Mplus's rows are in the order of `theta`" =
              max(abs(signs * written$theta - printed("jointcox2", "estimate"))) < 0.0006)
  convention_hessian <- numDeriv::hessian(function(theta) sum(written$convention(theta)),
                                          written$theta)
  convention_bread <- solve(-convention_hessian)
  convention_covers <- c("mixture_regression()", "coef.latents_joint_survival()")
  # Mplus prints three decimals: half a unit, 0.0005. Agreement shown: 0.00046.
  expect_reference(
    sqrt(diag(convention_bread)), printed("jointcox2", "se"), reference = mplus,
    covers = convention_covers, tolerance = 0.0005, key = key,
    quantity = "Mplus's standard errors (ML) by its baseline convention, at latents' estimates",
    note = paste("not latents' standard errors: the Hessian of the log likelihood whose",
                 "Breslow baseline holds the posterior class probabilities fixed"))
  # MLR: the sandwich of that Hessian with the persons' scores of the same
  # function, without a small-sample factor. Agreement shown: 0.00038.
  convention_scores <- numDeriv::jacobian(written$convention, written$theta)
  convention_sandwich <- convention_bread %*% crossprod(convention_scores) %*% convention_bread
  expect_reference(
    sqrt(diag(convention_sandwich)), printed("jointcox2mlr", "se"), reference = mplus,
    covers = convention_covers, tolerance = 0.0005, key = key,
    quantity = "Mplus's standard errors (MLR) by its baseline convention, at latents' estimates",
    note = paste("not latents' standard errors: the sandwich of the convention's Hessian",
                 "and of the persons' scores of the same function"))

  # (iii) What remains between latents and Mplus is the convention. latents'
  # errors in Mplus's parameters, by the delta method from its tables.
  in_theta <- function(vcov_type) {
    coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = vcov_type))
    random <- as.data.frame(get_results(fit, "random", vcov_type = vcov_type))
    residual <- as.data.frame(get_results(fit, "residual", vcov_type = vcov_type))
    membership <- as.data.frame(get_results(fit, "membership", vcov_type = vcov_type))
    error <- function(outcome, class, term) {
      coefficients$std_error[coefficients$outcome == outcome & coefficients$class == class &
                               coefficients$term == term]
    }
    c(error("score", "class_1", "(Intercept)"), error("score", "class_1", "visit"),
      error("score", "class_2", "(Intercept)"), error("score", "class_2", "visit"),
      2 * residual$estimate * residual$std_error, random$std_error[1:3],
      error("event", "class_1", "x"), error("event", "class_2", "x"),
      error("event", "class_2", "(Intercept)"), membership$std_error)
  }
  reason <- function(shown) paste(
    "Mplus's errors are those of the log likelihood whose Breslow baseline is recomputed",
    "with the posterior class probabilities held at the estimate, so that the baseline",
    "moves with the parameters through the relative hazards only (the baseline of the",
    "M-step). That is not the profile likelihood: it leaves out the part of the",
    "baseline's uncertainty that comes through the class memberships, and understates.",
    "The convention computed from latents' estimates reproduces every printed Mplus",
    "error to its three decimals (the comparison above). latents inverts the full",
    "observed information, baseline jumps included, which is the profile likelihood's",
    "(the comparison with the written-out Hessian above).", shown)
  ours <- in_theta("observed")
  theirs <- printed("jointcox2", "se")
  expect_known_difference(
    ours, theirs, reference = mplus, covers = error_covers, tolerance = 0.0005, key = key,
    quantity = "standard errors (ML), Cox joint model",
    reason = reason(paste(
      "Mplus's errors are below latents' by 0 to 17.0 percent of latents' (the class",
      "logit, 0.1531 against 0.127); the test bounds the shortfall at 18 percent.")),
    agrees_with = "the Hessian of the log likelihood with Mplus's baseline convention")
  # The upper bound of the declared difference: Mplus never above latents by
  # more than its rounding, and never more than 18 percent below.
  expect_gte(min(ours - theirs), -0.0005)
  expect_lte(max(1 - theirs / ours), 0.18)
  ours_robust <- in_theta("robust")
  theirs_robust <- printed("jointcox2mlr", "se")
  expect_known_difference(
    ours_robust, theirs_robust, reference = mplus, covers = error_covers,
    tolerance = 0.0005, key = key,
    quantity = "standard errors (MLR / robust), Cox joint model",
    reason = reason(paste(
      "Mplus's MLR errors are below latents' robust errors by 0.2 to 21.3 percent of",
      "latents' (the slope of the flat class, 0.0508 against 0.040); the test bounds",
      "the shortfall at 22 percent.")),
    agrees_with = paste("the sandwich of the Hessian and the persons' scores of the log",
                        "likelihood with Mplus's baseline convention"))
  expect_gte(min(ours_robust - theirs_robust), -0.0005)
  expect_lte(max(1 - theirs_robust / ours_robust), 0.22)
})
