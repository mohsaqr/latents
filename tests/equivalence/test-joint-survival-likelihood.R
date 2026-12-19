# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The joint latent class model of a trajectory and a time to an event,
# mixture_regression() with a list of a Gaussian outcome and a Surv() outcome:
# the layers that test-joint-survival.R (lcmm, Mplus) does not hold.
#
#   independent   the log likelihood written here in base R,
#                   L = prod_i sum_k pi_ik N(y_i; X_i beta_k, Z_i G_k Z_i' + s2_k I)
#                                    h_k(t_i | x_i)^d_i S_k(t_i | x_i),
#                 from the fit's tables of natural parameters (coefficients,
#                 residual standard deviations, random-effect covariances,
#                 scales, baseline jumps, membership logits); the class
#                 posteriors by Bayes' rule
#   recovery      data drawn here in base R from known parameters, three seeds
#                 for a Weibull and three for a Cox time to the event

joint_independent <- "independent: joint likelihood from the normal density and the hazard and survivor functions, base R"
joint_fit_covers <- c("mixture_regression()", "logLik.latents_joint_survival()")
joint_table_covers <- c("mixture_regression()", "get_results.latents_joint_survival()",
                        "as.data.frame.latents_joint_survival()")
joint_formulas <- list(score = y ~ visit, event = Surv(years, event) ~ x)

joint_fit <- function(data, ...) {
  suppressMessages(mixture_regression(joint_formulas, data = data, id = "id",
                                      class_level = "group", seed = 1, ...))
}
joint_table <- function(fit, what) as.data.frame(get_results(fit, what))

# One value of a table: the rows where every named column has the given value.
joint_value <- function(table, ..., column = "estimate") {
  conditions <- list(...)
  at <- Reduce(`&`, lapply(names(conditions), \(name) table[[name]] == conditions[[name]]))
  stopifnot("one row of the table" = sum(at) == 1L)
  table[[column]][at]
}
# A parameter of class k, or the one shared by the classes (`class` "all").
joint_class_value <- function(table, class, ...) {
  shared <- "all" %in% table$class
  joint_value(table, class = if (shared) "all" else sprintf("class_%d", class), ...)
}

# log h(t) and log S(t) of an accelerated failure time family, log T =
# eta + scale * e.
joint_aft_terms <- function(family, time, eta, scale) {
  z <- (log(time) - eta) / scale
  switch(family,
    exponential = , weibull = list(log_hazard = z - log(scale) - log(time), log_survivor = -exp(z)),
    lognormal = {
      log_survivor <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
      list(log_hazard = stats::dnorm(z, log = TRUE) - log(scale) - log(time) - log_survivor,
           log_survivor = log_survivor)
    },
    loglogistic = list(log_hazard = z - log(scale) - log(time) - log1p(exp(z)),
                       log_survivor = -log1p(exp(z))))
}

joint_reference <- function(fit, data, family, n_classes = 2L, membership = "(Intercept)") {
  coefficients <- joint_table(fit, "coefficients")
  residual <- joint_table(fit, "residual")
  random <- joint_table(fit, "random")
  persons <- split(data, data$id)
  first <- data[!duplicated(data$id), ]
  baseline <- if (identical(family, "cox")) joint_table(fit, "baseline")
  scales <- if (!family %in% c("cox", "exponential")) joint_table(fit, "scales")
  cumulative <- if (identical(family, "cox")) {
    vapply(first$years, \(time) sum(baseline$hazard[baseline$time <= time]), numeric(1))
  }
  log_density <- vapply(seq_len(n_classes), \(class) {
    label <- sprintf("class_%d", class)
    coefficient <- function(outcome, term) {
      joint_value(coefficients, outcome = outcome, class = label, term = term)
    }
    covariance <- matrix(c(
      joint_class_value(random, class, parameter = "variance", term = "(Intercept)"),
      rep(joint_class_value(random, class, parameter = "covariance", term = "visit"), 2L),
      joint_class_value(random, class, parameter = "variance", term = "visit")), 2L)
    sigma <- joint_class_value(residual, class, parameter = "sd")
    growth <- vapply(persons, \(rows) {
      design <- cbind(1, rows$visit)
      root <- chol(design %*% covariance %*% t(design) + diag(sigma^2, nrow(rows)))
      mean <- coefficient("score", "(Intercept)") + coefficient("score", "visit") * rows$visit
      scaled <- backsolve(root, rows$y - mean, transpose = TRUE)
      -0.5 * (nrow(rows) * log(2 * pi) + sum(scaled^2)) - sum(log(diag(root)))
    }, numeric(1))
    survival <- if (identical(family, "cox")) {
      # Hazard h0(t) exp(alpha_k + beta_k x), alpha_1 = 0, the cumulative
      # baseline a step function with the jumps of the baseline table.
      risk <- (if (class == 1L) 0 else coefficient("event", "(Intercept)")) +
        coefficient("event", "x") * first$x
      jump <- baseline$hazard[match(first$years, baseline$time)]
      ifelse(first$event == 1, log(jump) + risk, 0) - cumulative * exp(risk)
    } else {
      scale <- if (identical(family, "exponential")) 1 else
        joint_class_value(scales, class, parameter = "scale")
      terms <- joint_aft_terms(family, first$years, coefficient("event", "(Intercept)") +
                                 coefficient("event", "x") * first$x, scale)
      first$event * terms$log_hazard + terms$log_survivor
    }
    unname(growth) + survival
  }, numeric(nrow(first)))
  logits <- joint_table(fit, "membership")
  z <- cbind("(Intercept)" = 1, x = first$x)[, membership, drop = FALSE]
  linear <- if (n_classes == 1L) matrix(0, nrow(first), 1L) else
    cbind(0, vapply(seq_len(n_classes)[-1L], \(class) {
      as.vector(z %*% vapply(membership, \(term) {
        joint_value(logits, class = sprintf("class_%d", class), term = term)
      }, numeric(1)))
    }, numeric(nrow(first))))
  joint <- linear - log(rowSums(exp(linear))) + log_density
  top <- apply(joint, 1L, max)
  row_log <- top + log(rowSums(exp(joint - top)))
  list(log_likelihood = sum(row_log), posterior = exp(joint - row_log), id = first$id)
}

expect_joint <- function(fit, data, family, label, ...) {
  reference <- joint_reference(fit, data, family, ...)
  expect_reference(as.numeric(logLik(fit)), reference$log_likelihood,
                   reference = joint_independent, covers = joint_fit_covers,
                   tolerance = 1e-10, measure = "relative",
                   quantity = sprintf("log likelihood at the estimates, %s", label))
  assignments <- joint_table(fit, "assignments")
  columns <- grep("^probability_class_", names(assignments), value = TRUE)
  ours <- as.matrix(assignments[match(reference$id, assignments$id), columns])
  expect_reference(unname(ours), unname(reference$posterior), reference = joint_independent,
                   covers = joint_table_covers, tolerance = 1e-9,
                   quantity = sprintf("class posteriors of the persons, %s", label))
}

joint_stored <- function(name) utils::read.csv(reference_data(sprintf("data/%s.csv", name)))

# ---- independent code ---------------------------------------------------------

test_that("the joint likelihood with accelerated failure times is the definition's", {
  data <- joint_stored("joint-survival")
  weibull <- joint_fit(data, n_classes = 2, family = "weibull", random = ~ 1 + visit,
                       membership = ~ x, random_covariance = "equal",
                       variance = c(score = "equal", event = "varying"), n_starts = 6, tol = 1e-10)
  expect_joint(weibull, data, "weibull", "two classes, class-specific Weibull hazards",
               membership = c("(Intercept)", "x"))
  lognormal <- joint_fit(data, n_classes = 2, family = "lognormal", random = ~ 1 + visit,
                         random_covariance = "varying", variance = "varying", n_starts = 6,
                         tol = 1e-10)
  expect_joint(lognormal, data, "lognormal",
               "two classes, log-normal times, covariances of each class")
  short <- joint_stored("joint-survival-short")
  loglogistic <- joint_fit(short, n_classes = 2, family = "loglogistic", random = ~ 1 + visit,
                           random_covariance = "equal",
                           variance = c(score = "equal", event = "varying"), n_starts = 6,
                           tol = 1e-10)
  expect_joint(loglogistic, short, "loglogistic", "two classes, log-logistic times, short data")
  one <- joint_fit(data, n_classes = 1, family = "weibull", random = ~ 1 + visit, tol = 1e-10)
  expect_joint(one, data, "weibull", "one class, Weibull hazard", n_classes = 1L)
})

test_that("the joint likelihood with a Cox time to the event is the definition's", {
  data <- joint_stored("joint-survival")
  cox <- joint_fit(data, n_classes = 2, family = "cox", random = ~ 1 + visit,
                   random_covariance = "varying", variance = "varying", n_starts = 6, tol = 1e-10)
  expect_joint(cox, data, "cox", "two classes, Cox, covariances of each class")
  short <- joint_stored("joint-survival-short")
  shared <- joint_fit(short, n_classes = 2, family = "cox", random = ~ 1 + visit,
                      random_covariance = "equal", variance = "equal", n_starts = 6, tol = 1e-10)
  expect_joint(shared, short, "cox", "two classes, Cox, one covariance matrix, short data")
})

# ---- recovery -----------------------------------------------------------------

# A linear growth mixture with a random intercept and slope and a Weibull
# time to the event with H_k(t | x) = (t / exp(mu_k))^a_k exp(delta_k x); a
# person is measured at visits 0 to 5 until the event or the censoring.
joint_draw <- function(seed, n, shape) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  x <- stats::rnorm(n)
  class <- 1L + stats::rbinom(n, 1L, 0.4)
  intercept <- stats::rnorm(n)
  # Random slope with variance 0.09 and covariance 0.06 with the intercept.
  slope <- 0.06 * intercept + sqrt(0.09 - 0.06^2) * stats::rnorm(n)
  event_time <- exp(c(2.2, 1.2)[class]) *
    (stats::rexp(n) / exp(0.5 * x))^(1 / shape[class])
  censoring <- pmin(stats::runif(n, 4, 12), 8)
  years <- pmin(event_time, censoring)
  long <- data.frame(id = rep(seq_len(n), each = 6L), visit = rep(0:5, n))
  long$y <- c(10, 12)[class][long$id] + intercept[long$id] +
    (c(-0.2, -1.2)[class][long$id] + slope[long$id]) * long$visit + stats::rnorm(nrow(long))
  long$x <- x[long$id]
  long$years <- years[long$id]
  long$event <- as.numeric(event_time <= censoring)[long$id]
  long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
}

# Each estimate of coef() within four of its standard errors (vcov(), the
# observed information, compared with lcmm in test-joint-survival.R) of the
# generating parameter: a two-sided test at about 6e-5 per parameter, fixed
# before the first run. The generating class 1 has the flatter trajectory;
# `truth` is named for that labelling, and when the fit's class 1 is the
# steeper one the class labels are exchanged and the membership logit and the
# Cox class intercept (class 2 against class 1) change sign.
expect_joint_recovered <- function(fit, truth, design, seed) {
  estimates <- coef(fit)
  errors <- stats::setNames(sqrt(diag(vcov(fit))), names(estimates))
  swap <- estimates[["score:class_1:visit"]] < estimates[["score:class_2:visit"]]
  # A Cox model has no time-to-event location of class 1.
  cox <- !"event:class_1:(Intercept)" %in% names(estimates)
  contrast <- grepl("^membership", names(truth)) |
    (cox & names(truth) == "event:class_2:(Intercept)")
  exchanged <- gsub("class_1", "class_#", names(truth), fixed = TRUE)
  exchanged <- gsub("class_2", "class_1", exchanged, fixed = TRUE)
  exchanged <- gsub("class_#", "class_2", exchanged, fixed = TRUE)
  fitted <- if (swap) ifelse(contrast, names(truth), exchanged) else names(truth)
  sign <- ifelse(swap & contrast, -1, 1)
  stopifnot("every generating parameter is in coef()" = all(fitted %in% names(estimates)),
            "every compared parameter has a standard error" = all(is.finite(errors[fitted])))
  invisible(lapply(seq_along(truth), \(index) {
    expect_reference(sign[[index]] * estimates[[fitted[[index]]]], truth[[index]],
                     reference = "independent: recovery of the parameters of data drawn in base R from the model",
                     covers = c("mixture_regression()", "coef.latents_joint_survival()",
                                "vcov.latents_joint_survival()"),
                     tolerance = 4 * errors[[fitted[[index]]]],
                     quantity = sprintf("%s, %s, seed %d", design, names(truth)[[index]], seed),
                     note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
  }))
}

# The growth part's parameters as coef() holds them: the logarithm of the
# residual standard deviation, and the Cholesky factor of the random effects'
# covariance with the logarithms of its diagonal.
joint_growth_truth <- c(
  "score:class_1:(Intercept)" = 10, "score:class_1:visit" = -0.2,
  "score:class_2:(Intercept)" = 12, "score:class_2:visit" = -1.2,
  "log_sigma.score.all" = 0,
  "random_cholesky.all.score:(Intercept).score:(Intercept)" = 0,
  "random_cholesky.all.score:visit.score:(Intercept)" = 0.06,
  "random_cholesky.all.score:visit.score:visit" = log(sqrt(0.09 - 0.06^2)),
  "membership:class_2:(Intercept)" = log(0.4 / 0.6))
joint_seeds <- c(401L, 402L, 403L)

test_that("the joint model with Weibull hazards recovers its parameters", {
  # n = 800 persons, about 60% events: a trajectory intercept has a standard
  # error near 0.07 to 0.11, a time-to-event location near 0.05.
  shape <- c(2, 1.5)
  truth <- c(joint_growth_truth,
             "event:class_1:(Intercept)" = 2.2, "event:class_1:x" = -0.5 / shape[[1L]],
             "event:class_2:(Intercept)" = 1.2, "event:class_2:x" = -0.5 / shape[[2L]],
             "event:class_1:log_scale" = -log(shape[[1L]]),
             "event:class_2:log_scale" = -log(shape[[2L]]))
  invisible(lapply(joint_seeds, \(seed) {
    data <- joint_draw(seed, 800L, shape)
    fit <- joint_fit(data, n_classes = 2, family = "weibull", random = ~ 1 + visit,
                     random_covariance = "equal",
                     variance = c(score = "equal", event = "varying"), n_starts = 3)
    expect_joint_recovered(fit, truth, "joint model, Weibull hazards, n = 800", seed)
  }))
})

test_that("the joint model with a Cox time to the event recovers its parameters", {
  # Weibull hazards of one shape (1.8) are proportional between the classes:
  # the log hazard of class 2 against class 1 is 1.8 * (2.2 - 1.2). n = 800:
  # the log hazard ratios of x have a standard error near 0.08, the class
  # intercept near 0.15.
  truth <- c(joint_growth_truth, "event:class_1:x" = 0.5, "event:class_2:x" = 0.5,
             "event:class_2:(Intercept)" = 1.8)
  invisible(lapply(joint_seeds, \(seed) {
    data <- joint_draw(seed, 800L, c(1.8, 1.8))
    fit <- joint_fit(data, n_classes = 2, family = "cox", random = ~ 1 + visit,
                     random_covariance = "equal", variance = "equal", n_starts = 3)
    expect_joint_recovered(fit, truth, "joint model, Cox, n = 800", seed)
  }))
})
