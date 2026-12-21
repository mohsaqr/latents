# Regression tests of the review of the survival mixtures (2026-12-12): one
# or more per finding, each failing on the code as reviewed, and the areas the
# review left out (times at or below zero, the information matrix with
# hundreds of baseline jumps, parameter counts and criteria, refusals).

review_rows <- function(seed = 1, n = 60) {
  withr::with_seed(seed, {
    data.frame(t = stats::rexp(n), e = stats::rbinom(n, 1L, 0.8), x = stats::rnorm(n))
  })
}

review_two_class <- function(seed = 9, n = 300) {
  withr::with_seed(seed, {
    class <- stats::rbinom(n, 1L, 0.5)
    z <- stats::rnorm(n)
    data.frame(t = stats::rweibull(n, 2, exp(1 + 2 * class)), e = 1, x = stats::rnorm(n),
               z = z + class)
  })
}

quietly <- function(expr) suppressMessages(expr)

# ---- Finding 1 ---------------------------------------------------------------
test_that("`.` leaves the variables of Surv() out of the predictors (finding 1)", {
  data <- review_rows()
  dotted <- mixture_regression(Surv(t, e) ~ ., data, n_classes = 1, family = "cox")
  named <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox")
  expect_named(coef(dotted), "class_1:x")
  expect_equal(coef(dotted), coef(named), tolerance = 1e-10)
  periods <- transform(data, t = pmin(ceiling(3 * t), 3))
  discrete <- mixture_regression(Surv(t, e) ~ ., periods, n_classes = 1,
                                 family = "discrete_survival")
  expect_false(any(grepl("\\.(t|e)$", names(coef(discrete)))))
})

# ---- Findings 2, 3, 8: origin and unit of a predictor -------------------------
test_that("an AFT fit does not depend on the origin or unit of a predictor (finding 2)", {
  skip_if_not_installed("survival")
  data <- review_rows()
  codings <- list(shifted = transform(data, x = x + 2000),
                  small = transform(data, x = x * 1e-8),
                  large = transform(data, x = x * 1e6))
  families <- c(exponential = "exponential", weibull = "weibull",
                lognormal = "lognormal", loglogistic = "loglogistic")
  invisible(lapply(names(families), function(family) {
    base <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = family)
    invisible(lapply(names(codings), function(coding) {
      recoded <- codings[[coding]]
      fit <- mixture_regression(Surv(t, e) ~ x, recoded, n_classes = 1, family = family)
      reference <- survival::survreg(survival::Surv(t, e) ~ x, recoded,
                                     dist = families[[family]])
      label <- paste(family, coding)
      expect_true(fit$converged, label = label)
      expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(base)), tolerance = 1e-9,
                   label = label)
      expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(reference)),
                   tolerance = 1e-9, label = label)
      expect_equal(unname(coef(fit)[1:2]), unname(coef(reference)), tolerance = 1e-5,
                   label = label)
      expect_equal(unname(sqrt(diag(vcov(fit)))[1:2]),
                   unname(sqrt(diag(stats::vcov(reference)))[1:2]), tolerance = 1e-4,
                   label = label)
      expect_equal(as.data.frame(get_results(fit, "survival", times = c(0.5, 1, 2)))$survival,
                   as.data.frame(get_results(base, "survival", times = c(0.5, 1, 2)))$survival,
                   tolerance = 1e-6, label = label)
    }))
  }))
})

test_that("a two-class fit is unchanged by shifting and rescaling its predictors (finding 2)", {
  data <- review_two_class()
  recoded <- transform(data, x = 1000 + 50 * x, z = 2000 + z)
  fit <- function(rows) {
    mixture_regression(Surv(t, e) ~ x, rows, n_classes = 2, family = "weibull",
                       membership = ~z, n_starts = 3, seed = 1)
  }
  base <- fit(data)
  moved <- fit(recoded)
  expect_true(base$converged && moved$converged)
  expect_equal(as.numeric(logLik(moved)), as.numeric(logLik(base)), tolerance = 1e-8)
  slopes <- c("class_1:x", "class_2:x")
  expect_equal(unname(coef(moved)[slopes]) * 50, unname(coef(base)[slopes]),
               tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(moved)))[slopes]) * 50,
               unname(sqrt(diag(vcov(base)))[slopes]), tolerance = 1e-4)
  shared <- c("class_1:log_scale", "class_2:log_scale", "membership:class_2:z")
  expect_equal(coef(moved)[shared], coef(base)[shared], tolerance = 1e-5)
  expect_equal(sqrt(diag(vcov(moved)))[shared], sqrt(diag(vcov(base)))[shared],
               tolerance = 1e-4)
  expect_equal(as.data.frame(get_results(moved, "survival", times = c(2, 8)))[
    c("survival", "conf_low", "conf_high")],
    as.data.frame(get_results(base, "survival", times = c(2, 8)))[
      c("survival", "conf_low", "conf_high")], tolerance = 1e-5)
})

test_that("a Cox standard error does not move with the predictor's origin (finding 3)", {
  skip_if_not_installed("survival")
  data <- review_rows()
  invisible(lapply(c(0, 4000, 5000), function(shift) {
    recoded <- transform(data, x = x + shift)
    fit <- mixture_regression(Surv(t, e) ~ x, recoded, n_classes = 1, family = "cox")
    reference <- survival::coxph(survival::Surv(t, e) ~ x, recoded, ties = "breslow")
    expect_equal(unname(coef(fit)), unname(coef(reference)), tolerance = 1e-6)
    expect_equal(unname(sqrt(diag(vcov(fit)))), unname(sqrt(diag(stats::vcov(reference)))),
                 tolerance = 1e-5)
  }))
})

test_that("a two-class Cox fit is unchanged by a shifted predictor (finding 3)", {
  data <- review_two_class()
  fit <- function(rows) {
    mixture_regression(Surv(t, e) ~ x, rows, n_classes = 2, family = "cox",
                       membership = ~z, n_starts = 3, seed = 1)
  }
  base <- fit(data)
  moved <- fit(transform(data, x = x + 4000))
  expect_equal(as.numeric(logLik(moved)), as.numeric(logLik(base)), tolerance = 1e-8)
  kept <- c("class_1:x", "class_2:x", "membership:class_2:z")
  expect_equal(coef(moved)[kept], coef(base)[kept], tolerance = 1e-5)
  expect_equal(sqrt(diag(vcov(moved)))[kept], sqrt(diag(vcov(base)))[kept],
               tolerance = 1e-4)
})

test_that("scores stay finite at extreme values (finding 8)", {
  expect_equal(.survmix_inverse_mills(1e9), 1e9, tolerance = 1e-12)
  expect_equal(as.vector(.survmix_error("lognormal", matrix(1e9), 0)$slope), -1e9,
               tolerance = 1e-12)
  # The series joins the log-space form where it takes over, and the ratio
  # is the base R one where that is exact.
  expect_equal(.survmix_inverse_mills(100 + 1e-9), .survmix_inverse_mills(100),
               tolerance = 1e-10)
  expect_equal(.survmix_inverse_mills(c(-3, 0, 2)),
               stats::dnorm(c(-3, 0, 2)) / stats::pnorm(c(-3, 0, 2), lower.tail = FALSE),
               tolerance = 1e-12)
  expect_identical(.survmix_weighted(c(0, 1), c(Inf, 2)), c(0, 2))
  expect_identical(.survmix_weighted(c(0, 1), matrix(c(Inf, 2, -Inf, 3), 2L)),
                   matrix(c(0, 2, 0, 3), 2L))
  # A class whose density underflows for a row has posterior zero there and
  # an overflowed derivative: the gradient stays finite.
  data <- review_two_class()
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "weibull",
                            n_starts = 2, seed = 1, vcov_type = "none")
  params <- fit$working$params
  params$beta[1L, 2L] <- -800
  gradient <- .survmix_evaluate(fit$working$spec, fit$layout, params, "gradient")$gradient
  expect_true(all(is.finite(gradient)))
})

test_that("a large constant offset is fitted, not an abort (findings 8, 11)", {
  data <- review_rows()
  plain <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "exponential")
  low <- mixture_regression(Surv(t, e) ~ x + offset(o), transform(data, o = -1000),
                            n_classes = 1, family = "exponential")
  expect_equal(unname(coef(low)), unname(coef(plain)) + c(1000, 0), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(low)), as.numeric(logLik(plain)), tolerance = 1e-9)
  cox <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox")
  high <- mixture_regression(Surv(t, e) ~ x + offset(o), transform(data, o = 1000),
                             n_classes = 1, family = "cox")
  expect_equal(coef(high), coef(cox), tolerance = 1e-6)
  expect_equal(sqrt(diag(vcov(high))), sqrt(diag(vcov(cox))), tolerance = 1e-5)
})

# ---- Finding 4 ---------------------------------------------------------------
test_that("the robust covariance of a Cox fit counts structural parameters (finding 4)", {
  skip_if_not_installed("survival")
  data <- withr::with_seed(2, data.frame(t = stats::rexp(400), e = 1, x = stats::rnorm(400)))
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox")
  expect_identical(fit$spec$n_event_times, 400L)
  reference <- survival::coxph(survival::Surv(t, e) ~ x, data, ties = "breslow",
                               robust = TRUE)
  # coxph's robust variance has no n / (n - 1) factor; latents' has.
  expect_equal(unname(sqrt(diag(vcov(fit, type = "robust")) * 399 / 400)),
               unname(sqrt(diag(stats::vcov(reference)))), tolerance = 1e-5)
})

# ---- Finding 5 ---------------------------------------------------------------
test_that("the quasi-Newton finish cannot return a collapsed class (finding 5)", {
  data <- withr::with_seed(1, data.frame(t = c(rep(2, 8), stats::rlnorm(22, 1, 1)), e = 1))
  fit <- suppressWarnings(quietly(
    mixture_regression(Surv(t, e) ~ 1, data, n_classes = 2, family = "lognormal",
                       max_iter = 1, n_starts = 4, seed = 1, vcov_type = "none")))
  expect_true(all(fit$params$log_scale >= fit$spec$min_log_scale))
  expect_true(min(colMeans(fit$posterior)) >= 1e-6)
})

# ---- Finding 6 ---------------------------------------------------------------
test_that("the membership M-step is a weighted multinomial fit for any design (finding 6)", {
  data <- withr::with_seed(4, {
    z <- stats::rnorm(400)
    class <- stats::rbinom(400, 1L, stats::plogis(1.5 * z))
    data.frame(t = stats::rexp(400, exp(-1 - 2 * class)), e = 1, x = stats::rnorm(400), z = z)
  })
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "exponential",
                            membership = ~ 0 + z, n_starts = 3, seed = 1,
                            vcov_type = "none")
  spec <- fit$working$spec
  at <- .survmix_evaluate(spec, fit$layout, fit$working$params)
  stepped <- .survmix_m_step(spec, fit$layout, fit$working$params, at$posterior)
  after <- sum(.survmix_evaluate(spec, fit$layout, stepped)$log_likelihood)
  expect_gte(after, sum(at$log_likelihood) - 1e-8)
  # From a point away from the maximum too: an EM step never lowers it.
  away <- fit$working$params
  away$gamma[2L, 1L] <- 0
  before <- .survmix_evaluate(spec, fit$layout, away)
  moved <- .survmix_m_step(spec, fit$layout, away, before$posterior)
  expect_gte(sum(.survmix_evaluate(spec, fit$layout, moved)$log_likelihood),
             sum(before$log_likelihood) - 1e-8)
  expect_equal(abs(coef(fit)[["membership:class_2:z"]]), 1.5, tolerance = 0.35)
})

# ---- Finding 7 ---------------------------------------------------------------
test_that("a monotone Cox likelihood is a boundary fit without Wald inference (finding 7)", {
  data <- data.frame(t = c(1:10, 1:10 + 0.5), e = rep(c(1, 0), each = 10),
                     x = rep(c(0, 1), each = 10))
  expect_warning(
    fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox"),
    class = "latents_boundary_fit")
  expect_identical(fit$boundary, "class_1:x")
  expect_true(is.na(vcov(fit)))
  table <- as.data.frame(get_results(fit, "coefficients"))
  expect_true(is.na(table$std_error) && is.na(table$p_value))
  expect_true(as.data.frame(get_results(fit, "fit"))$boundary)
})

test_that("a class without events is a boundary fit, the other class keeps its errors (finding 7)", {
  data <- withr::with_seed(5, {
    cured <- stats::rbinom(300, 1L, 0.4)
    time <- ifelse(cured == 1, 1e6, stats::rexp(300))
    data.frame(t = pmin(time, 5), e = as.numeric(time <= 5))
  })
  # The likelihood keeps rising as the class's location runs off, so the
  # search also reports that it had not stopped.
  expect_warning(
    fit <- withCallingHandlers(
      mixture_regression(Surv(t, e) ~ 1, data, n_classes = 2, family = "exponential",
                         n_starts = 3, seed = 1),
      latents_unconverged = function(w) invokeRestart("muffleWarning")),
    class = "latents_boundary_fit")
  eventless <- which(colSums(fit$posterior * fit$spec$status) < 1)
  expect_length(eventless, 1L)
  held <- sprintf("class_%d:(Intercept)", eventless)
  expect_identical(fit$boundary, held)
  errors <- sqrt(diag(vcov(fit)))
  expect_true(is.na(errors[[held]]))
  expect_true(all(is.finite(errors[setdiff(names(errors), held)])))
})

test_that("a discrete-time hazard of one is a boundary fit (finding 7)", {
  data <- withr::with_seed(6, data.frame(p = pmin(stats::rgeom(200, 0.3) + 1, 4), e = 1,
                                         x = stats::rnorm(200)))
  expect_warning(
    fit <- mixture_regression(Surv(p, e) ~ x, data, n_classes = 1,
                              family = "discrete_survival"),
    class = "latents_boundary_fit")
  held <- "coefficient.class_1.period4"
  expect_identical(fit$survival$boundary, held)
  expect_true(is.na(vcov(fit)[held, held]))
  expect_true(is.finite(vcov(fit)["coefficient.class_1.x", "coefficient.class_1.x"]))
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_identical(is.na(coefficients$std_error), coefficients$term == "period4")
  robust <- as.data.frame(get_results(fit, "coefficients", vcov_type = "robust"))
  expect_identical(is.na(robust$std_error), robust$term == "period4")
  hazards <- as.data.frame(get_results(fit, "hazards"))
  expect_identical(is.na(hazards$std_error), hazards$period == 4L)
})

# ---- Finding 9 ---------------------------------------------------------------
test_that("one-class fits summarize and list every table (finding 9)", {
  fit <- mixture_regression(Surv(t, e) ~ x, review_rows(), n_classes = 1,
                            family = "weibull")
  expect_s3_class(summary(fit), "summary_latents_survival_mixture")
  expect_identical(nrow(get_results(fit, "membership")), 0L)
  expect_true(all(c("estimate", "std_error", "odds_ratio") %in%
                    names(get_results(fit, "membership"))))
  expect_setequal(names(get_results(fit, "all")), .survmix_tables(fit))
})

# ---- Finding 10 --------------------------------------------------------------
test_that("Cox predictors aliased with the baseline are refused (finding 10)", {
  data <- transform(review_rows(), f = factor(rep(c("a", "b"), 30)), k = 3)
  expect_error(mixture_regression(Surv(t, e) ~ 0 + f, data, n_classes = 1, family = "cox"),
               class = "latents_bad_data")
  expect_error(mixture_regression(Surv(t, e) ~ k, data, n_classes = 2, family = "cox"),
               class = "latents_bad_data")
  kept <- mixture_regression(Surv(t, e) ~ f, data, n_classes = 1, family = "cox")
  expect_named(coef(kept), "class_1:fb")
})

# ---- Finding 11 --------------------------------------------------------------
test_that("offsets enter the survival table and the class logits (finding 11)", {
  data <- transform(review_rows(), o = 2, z = withr::with_seed(3, stats::rnorm(60)))
  fit <- mixture_regression(Surv(t, e) ~ x + offset(o), data, n_classes = 1,
                            family = "exponential")
  by_hand <- exp(-exp(-(coef(fit)[[1L]] + coef(fit)[[2L]] * mean(data$x) + 2)))
  expect_equal(as.data.frame(get_results(fit, "survival", times = 1))$survival, by_hand,
               tolerance = 1e-10)
  two <- review_two_class()
  with_offset <- mixture_regression(Surv(t, e) ~ x, two, n_classes = 2, family = "weibull",
                                    membership = ~ offset(1.5 * z), n_starts = 2, seed = 1)
  without <- mixture_regression(Surv(t, e) ~ x, two, n_classes = 2, family = "weibull",
                                n_starts = 2, seed = 1)
  expect_gt(abs(as.numeric(logLik(with_offset)) - as.numeric(logLik(without))), 0.1)
  expect_equal(unname(with_offset$prior[, 2L]),
               stats::plogis(coef(with_offset)[["membership:class_2:(Intercept)"]] +
                               1.5 * two$z), tolerance = 1e-8)
})

# ---- Finding 12 --------------------------------------------------------------
test_that("select_start = \"converged\" is applied before the finalists are cut (finding 12)", {
  expect_identical(.survmix_finalists(c(-10, -11, -12, -13, -20), c(FALSE, FALSE, FALSE,
                                                                     FALSE, TRUE),
                                      "converged"), c(5L, 1L, 2L))
  expect_identical(.survmix_finalists(c(-10, -11, -12, -13, -20), c(FALSE, FALSE, FALSE,
                                                                     FALSE, TRUE),
                                      "likelihood"), c(1L, 2L, 3L))
  expect_identical(.survmix_finalists(c(-Inf, -11, -Inf), c(FALSE, FALSE, FALSE),
                                      "likelihood"), 2L)
  # Two-sided: a start above the selected one is not a replicate of it.
  expect_identical(.survmix_replicated(c(-10, -12, -12, -12 - 1e-9), 2L,
                                       c(TRUE, TRUE, TRUE, TRUE), 100),
                   c(FALSE, TRUE, TRUE, TRUE))
  data <- withr::with_seed(208, {
    class <- sample(0:2, 120, replace = TRUE)
    data.frame(t = stats::rweibull(120, 1.5, exp(0.6 * class)),
               e = stats::rbinom(120, 1L, 0.9), x = stats::rnorm(120))
  })
  fit <- suppressWarnings(quietly(
    mixture_regression(Surv(t, e) ~ x, data, n_classes = 3, family = "weibull",
                       n_starts = 12, seed = 8, max_iter = 52, tol = 1e-4,
                       select_start = "converged", vcov_type = "none")))
  starts <- as.data.frame(get_results(fit, "starts"))
  expect_true(!any(starts$converged) || starts$converged[starts$selected])
})

# ---- Finding 13 --------------------------------------------------------------
test_that("the Cox survival plot drops at the event times (finding 13)", {
  skip_if_not_installed("ggplot2")
  data <- data.frame(t = c(0.01, 0.02, 0.03, 50, 100, 60, 70, 80),
                     e = c(1, 1, 1, 0, 0, 0, 0, 0), x = c(1, 2, 0, 1, 3, 2, 1, 0.5))
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "cox")
  drawn <- ggplot2::layer_data(plot(fit), 2L)
  drops <- drawn$x[which(diff(drawn$y) < 0) + 1L]
  expect_equal(drops, c(0.01, 0.02, 0.03))
  expect_equal(max(drawn$x), 100)
  stairs <- .survmix_stairs(data.frame(class = "class_1", time = c(0, 1, 2),
                                       survival = c(1, 0.5, 0.2)))
  expect_identical(stairs$time, c(0, 1, 1, 2, 2))
  expect_identical(stairs$survival, c(1, 1, 0.5, 0.5, 0.2))
})

# ---- Findings 14, 15, 16, 18, 19: discrete time ------------------------------
test_that("a one-period discrete fit is the logistic regression (finding 14)", {
  data <- withr::with_seed(14, data.frame(p = 1, e = stats::rbinom(80, 1L, 0.5),
                                          x = stats::rnorm(80)))
  fit <- mixture_regression(Surv(p, e) ~ x, data, n_classes = 1,
                            family = "discrete_survival")
  reference <- stats::glm(e ~ x, stats::binomial(), data)
  expect_equal(unname(coef(fit)), unname(stats::coef(reference)), tolerance = 1e-5)
  expect_named(coef(fit), c("coefficient.class_1.period1", "coefficient.class_1.x"))
  expect_identical(nrow(get_results(fit, "hazards")), 1L)
  expect_error(mixture_regression(Surv(p, e) ~ x, data, n_classes = 2,
                                  family = "discrete_survival"),
               class = "latents_not_identified")
})

test_that("discrete missing = \"omit\" sees values a transformation makes missing (finding 15)", {
  data <- withr::with_seed(7, data.frame(p = sample(1:3, 80, replace = TRUE),
                                         e = stats::rbinom(80, 1L, 0.7),
                                         x = c(-1, stats::runif(79, 0.5, 2))))
  fit <- suppressWarnings(quietly(
    mixture_regression(Surv(p, e) ~ log(x), data, n_classes = 1,
                       family = "discrete_survival", missing = "omit")))
  expect_identical(fit$survival$n_persons, 79L)
  expect_error(suppressWarnings(
    mixture_regression(Surv(p, e) ~ log(x), data, n_classes = 1,
                       family = "discrete_survival")), class = "latents_missing_data")
})

test_that("discrete assignment tables keep the rows of the data (finding 16)", {
  data <- withr::with_seed(16, data.frame(p = rep(1:3, 10), e = stats::rbinom(30, 1L, 0.7),
                                          x = stats::rnorm(30)))
  data$x[[5L]] <- NA
  fit <- suppressWarnings(quietly(
    mixture_regression(Surv(p, e) ~ x, data, n_classes = 1, family = "discrete_survival",
                       missing = "omit")))
  expect_identical(as.integer(as.data.frame(get_results(fit, "groups"))$person),
                   setdiff(1:30, 5L))
})

test_that("discrete accessors agree and `times` chooses periods (finding 18)", {
  data <- withr::with_seed(18, data.frame(p = sample(1:3, 150, replace = TRUE),
                                          e = stats::rbinom(150, 1L, 0.7),
                                          x = stats::rnorm(150)))
  fit <- mixture_regression(Surv(p, e) ~ x, data, n_classes = 1,
                            family = "discrete_survival")
  expect_identical(as.data.frame(fit, what = "hazards"), get_results(fit, "hazards"))
  expect_identical(as.data.frame(fit, what = "survival"), get_results(fit, "survival"))
  second <- as.data.frame(get_results(fit, "survival", times = 2))
  expect_identical(second$period, 2L)
  expect_equal(second$survival,
               subset(as.data.frame(get_results(fit, "survival")), period == 2)$survival)
  expect_error(get_results(fit, "survival", times = 9), class = "latents_bad_argument")
  expect_error(get_results(fit, "survival", times = 1.5), class = "latents_bad_argument")
  expect_error(get_results(fit, "coefficients", times = 2), class = "latents_bad_argument")
})

test_that("invalid input is refused by class (finding 19)", {
  data <- review_rows()
  expect_error(mixture_regression(Surv(absent, e) ~ x, data, n_classes = 1,
                                  family = "weibull"), class = "latents_bad_data")
  expect_error(mixture_regression(Surv(t, e) ~ absent, data, n_classes = 1,
                                  family = "weibull"), class = "latents_bad_data")
  expect_error(mixture_regression(Surv(p, e) ~ x, data.frame(p = c(2^31, 1, 2), e = 1,
                                                             x = 1:3),
                                  n_classes = 1, family = "discrete_survival"),
               class = "latents_bad_data")
})

# ---- Finding 17 --------------------------------------------------------------
test_that("classes are numbered by size whatever the seed, and take labels (finding 17)", {
  data <- withr::with_seed(9, {
    class <- stats::rbinom(300, 1L, 0.35)
    data.frame(t = stats::rweibull(300, 2, exp(1 + 2 * class)), e = 1, x = stats::rnorm(300))
  })
  fits <- lapply(1:4, function(seed) {
    mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "weibull",
                       n_starts = 3, seed = seed, search = "random", vcov_type = "none")
  })
  intercepts <- vapply(fits, function(fit) coef(fit)[["class_1:(Intercept)"]], numeric(1))
  expect_equal(intercepts, rep(intercepts[[1L]], 4L), tolerance = 1e-4)
  shares <- vapply(fits, function(fit) colMeans(fit$posterior), numeric(2))
  expect_true(all(shares[1L, ] >= shares[2L, ]))
  cox <- lapply(1:3, function(seed) {
    mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "cox",
                       n_starts = 3, seed = seed, search = "random", vcov_type = "none")
  })
  expect_true(all(vapply(cox, function(fit) {
    diff(colMeans(fit$posterior)) <= 0
  }, logical(1))))
  named <- label_profiles(fits[[1L]], c("Early", "Late"))
  expect_identical(as.character(as.data.frame(get_results(named, "classes"))$class),
                   c("Early", "Late"))
})

# ---- Finding 20 --------------------------------------------------------------
test_that("every abbreviation of an earlier family still names it (finding 20)", {
  choices <- eval(formals(mixture_regression)$family)
  # "beta" came after the survival families and is no earlier family:
  # "b" still names "binomial".
  earlier <- setdiff(choices, c(.survmix_families(), "beta"))
  expect_identical(earlier, c("gaussian", "binomial", "poisson", "negative_binomial",
                              "zero_inflated_poisson", "zero_inflated_negative_binomial",
                              "ordinal", "censored_normal", "nominal", "two_part"))
  prefixes <- unique(unlist(lapply(earlier, function(family) {
    substring(family, 1L, seq_len(nchar(family)))
  })))
  # One prefix at a time: pmatch() on a vector uses each family once.
  matched <- vapply(prefixes, function(prefix) pmatch(prefix, earlier), integer(1))
  unique_before <- prefixes[!is.na(matched)]
  expect_true("c" %in% unique_before)
  expect_identical(vapply(unique_before, .survmix_match_family, character(1),
                          choices = choices, USE.NAMES = FALSE),
                   earlier[matched[!is.na(matched)]])
  expect_identical(.survmix_match_family("cox", choices), "cox")
  expect_identical(.survmix_match_family("wei", choices), "weibull")
  expect_error(.survmix_match_family("zzz", choices), class = "latents_bad_argument")
  data <- withr::with_seed(20, data.frame(y = pmax(stats::rnorm(100), 0),
                                          x = stats::rnorm(100)))
  fit <- mixture_regression(y ~ x, data, n_classes = 1, family = "c", censoring = "below")
  expect_identical(fit$spec$family, "censored_normal")
})

# ---- predict() and the named plot verbs --------------------------------------
test_that("predict() gives classes, posteriors and survival probabilities", {
  data <- review_two_class()
  fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "weibull",
                            membership = ~z, n_starts = 3, seed = 1)
  posterior <- predict(fit, type = "posterior")
  expect_named(posterior, c("row", "probability_class_1", "probability_class_2"))
  expect_equal(unname(as.matrix(posterior[-1L])), unname(fit$posterior), tolerance = 1e-12)
  expect_equal(predict(fit, newdata = data, type = "posterior"), posterior,
               tolerance = 1e-8)
  classes <- predict(fit)
  expect_identical(classes$class, max.col(fit$posterior, ties.method = "first"))
  expect_equal(predict(fit, newdata = data), classes, tolerance = 1e-8)
  new <- data.frame(x = c(-1, 0.5), z = c(0, 1))
  survival <- predict(fit, newdata = new, type = "survival", times = c(2, 8))
  expect_identical(survival$row, c(1L, 2L, 1L, 2L))
  estimates <- coef(fit)
  by_hand <- function(row, time) {
    prior_2 <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] +
                               estimates[["membership:class_2:z"]] * new$z[[row]])
    class_survival <- vapply(1:2, function(class) {
      stats::pweibull(time, exp(-estimates[[sprintf("class_%d:log_scale", class)]]),
                      exp(estimates[[sprintf("class_%d:(Intercept)", class)]] +
                            estimates[[sprintf("class_%d:x", class)]] * new$x[[row]]),
                      lower.tail = FALSE)
    }, numeric(1))
    sum(c(1 - prior_2, prior_2) * class_survival)
  }
  expect_equal(survival$survival, mapply(by_hand, survival$row, survival$time),
               tolerance = 1e-10)
  expect_error(predict(fit, newdata = new), class = "latents_bad_data")
  expect_error(predict(fit, newdata = data.frame(x = 1)), class = "latents_bad_data")
  expect_error(predict(fit, type = "survival"), class = "latents_bad_argument")
  cox <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "cox",
                            membership = ~z, n_starts = 3, seed = 1, vcov_type = "none")
  expect_equal(predict(cox, newdata = data, type = "posterior"),
               predict(cox, type = "posterior"), tolerance = 1e-8)
  at_means <- predict(cox, newdata = data.frame(x = mean(data$x), z = 0),
                      type = "survival", times = c(2, 8))
  table <- as.data.frame(get_results(cox, "survival", times = c(2, 8),
                                     vcov_type = "observed"))
  expect_equal(c(at_means$survival_class_1, at_means$survival_class_2), table$survival,
               tolerance = 1e-10)
})

test_that("the named plot verbs draw a survival mixture", {
  skip_if_not_installed("ggplot2")
  fit <- mixture_regression(Surv(t, e) ~ x, review_two_class(), n_classes = 2,
                            family = "weibull", n_starts = 2, seed = 1)
  expect_s3_class(plot_trajectories(fit), "ggplot")
  expect_s3_class(plot_coefficients(fit), "ggplot")
  expect_s3_class(plot(fit, what = "coefficients"), "ggplot")
  expect_error(plot(fit, what = "nothing"), class = "latents_bad_argument")
})

# ---- Areas the review did not cover ------------------------------------------
test_that("times at or below zero, and infinite ones, are refused by class", {
  data <- review_rows()
  refused <- function(rows, family) {
    expect_error(mixture_regression(Surv(t, e) ~ x, rows, n_classes = 1, family = family),
                 class = "latents_bad_data")
  }
  invisible(lapply(c("weibull", "cox"), function(family) {
    refused(transform(data, t = replace(t, 1L, 0)), family)
    refused(transform(data, t = replace(t, 1L, -1)), family)
    refused(transform(data, t = replace(t, 1L, Inf)), family)
  }))
  expect_error(mixture_regression(Surv(t, e) ~ x, transform(data, t = pmin(ceiling(t), 2) - 1),
                                  n_classes = 1, family = "discrete_survival"),
               class = "latents_bad_data")
  expect_error(mixture_regression(Surv(t, e) ~ x, transform(data, e = 0), n_classes = 1,
                                  family = "weibull"), class = "latents_bad_data")
})

test_that("the information of a Cox mixture with hundreds of jumps is well conditioned", {
  skip_if_not_installed("survival")
  data <- withr::with_seed(31, {
    class <- stats::rbinom(500, 1L, 0.5)
    z <- stats::rnorm(500) + class
    x <- stats::rnorm(500)
    time <- stats::rweibull(500, 2, exp(1 + 1.5 * class - 0.4 * x))
    data.frame(t = time, e = 1, x = x, z = z)
  })
  one <- mixture_regression(Surv(t, e) ~ x + z, data, n_classes = 1, family = "cox")
  reference <- survival::coxph(survival::Surv(t, e) ~ x + z, data, ties = "breslow")
  expect_identical(one$spec$n_event_times, 500L)
  expect_equal(unname(sqrt(diag(vcov(one)))), unname(sqrt(diag(stats::vcov(reference)))),
               tolerance = 1e-5)
  two <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = "cox",
                            membership = ~z, n_starts = 3, seed = 1)
  full <- .survmix_resolve_inference(two)$working$vcov
  expect_identical(dim(full), c(505L, 505L))
  expect_true(all(is.finite(full)))
  eigenvalues <- eigen(full, symmetric = TRUE, only.values = TRUE)$values
  expect_gt(min(eigenvalues), 0)
  errors <- sqrt(diag(vcov(two)))
  expect_true(all(is.finite(errors)) && all(errors > 0.01) && all(errors < 2))
  # The same errors from the information differenced with half the step.
  information <- .inference_score_information(function(point) {
    .survmix_evaluate(two$working$spec, two$layout,
                      .survmix_unpack(two$layout, point), "gradient")$gradient
  }, .survmix_pack(two$layout, two$working$params), 5e-6, scheme = "central",
  h_rule = "plus1")
  halved <- two$working$map %*% solve(information) %*% t(two$working$map)
  expect_equal(unname(sqrt(diag(halved))[seq_len(5L)]), unname(errors), tolerance = 1e-4)
})

test_that("parameter counts and criteria are those of the structural parameters", {
  data <- review_two_class()
  count <- function(family, ...) {
    fit <- mixture_regression(Surv(t, e) ~ x, data, n_classes = 2, family = family,
                              n_starts = 1, seed = 1, vcov_type = "none", ...)
    row <- as.data.frame(get_results(fit, "fit"))
    deviance <- -2 * row$log_likelihood
    expect_equal(row$aic, deviance + 2 * row$n_parameters)
    expect_equal(row$bic, deviance + log(300) * row$n_parameters)
    expect_equal(row$sabic, deviance + log(302 / 24) * row$n_parameters)
    expect_identical(row$n_parameters, length(coef(fit)))
    expect_identical(attr(logLik(fit), "df"), row$n_parameters)
    row$n_parameters
  }
  # Two intercepts, two slopes, one class logit; a scale per class or one.
  expect_identical(count("exponential"), 5L)
  expect_identical(count("weibull"), 7L)
  expect_identical(count("lognormal", variance = "equal"), 6L)
  expect_identical(count("loglogistic", common = "x"), 6L)
  expect_identical(count("weibull", membership = ~z), 8L)
  # Cox: two slopes, a class intercept, a class logit; no baseline jump.
  expect_identical(count("cox"), 4L)
  expect_identical(count("cox", common = "x", membership = ~z), 4L)
})

test_that("unsupported arguments and designs are refused by class", {
  data <- transform(review_two_class(), w = 1, id = rep(1:150, 2), start = 0)
  refused <- function(..., class = "latents_bad_argument") {
    expect_error(mixture_regression(..., data = data, n_classes = 2), class = class)
  }
  invisible(lapply(c("weibull", "cox", "discrete_survival"), function(family) {
    refused(Surv(t, e) ~ x, family = family, weights = "w")
    refused(Surv(t, e) ~ x, family = family, id = "id")
    refused(Surv(t, e) ~ x, family = family, random = ~1)
    refused(Surv(t, e) ~ x, family = family, known_class = "id")
    refused(Surv(start, t, e) ~ x, family = family)
    refused(Surv(t, e, type = "interval") ~ x, family = family)
  }))
  refused(Surv(t, e) ~ x, family = "cox", vcov_type = "opg",
          class = "latents_unsupported_inference")
  refused(Surv(t, e) ~ x, family = "exponential", variance = "equal")
  expect_error(mixture_regression(Surv(t, e) ~ x, data, n_classes = 1, family = "weibull",
                                  membership = ~z), class = "latents_bad_argument")
})
