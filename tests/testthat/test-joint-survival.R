# The joint latent class model of a trajectory and a time to an event
# (GRO-18): the likelihood against brute-force and hand-coded values, the
# one-class factorization, invariants, tables and refusals.

joint_rows <- function(seed = 3, n = 160, slope_sd = 0.3, intercept_sd = 1) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n, sd = intercept_sd)
    slope <- stats::rnorm(n, sd = slope_sd)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 12)[class] + intercept + (c(-0.2, -1.2)[class] + slope) * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long[order(long$id, long$visit), , drop = FALSE]
  })
}

joint_fit <- function(data = joint_rows(), family = "weibull", random = ~ 1 + visit,
                      n_classes = 2, ...) {
  suppressMessages(mixture_regression(
    list(score = y ~ visit, event = Surv(years, died) ~ x), data = data,
    n_classes = n_classes, family = family, id = "id", class_level = "group",
    random = random, n_starts = 2, seed = 1, ...))
}

# The mixture log likelihood from person-by-class log densities of the two
# parts and the class shares, written out.
mixture_log_likelihood <- function(log_density, shares) {
  sum(log(as.vector(exp(log_density) %*% shares)))
}

# The Weibull log density of a possibly censored time in latents' metric.
weibull_log_density <- function(time, died, eta, scale) {
  z <- (log(time) - eta) / scale
  died * (z - log(scale) - log(time)) - exp(z)
}

test_that("the log likelihood is the integral over the random intercept (brute force)", {
  data <- joint_rows(n = 60, slope_sd = 0)
  fit <- joint_fit(data, random = "intercept", variance = "equal",
                   random_covariance = "equal")
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  value <- function(outcome, class, term) {
    coefficients$estimate[coefficients$outcome == outcome & coefficients$class == class &
                            coefficients$term == term]
  }
  sigma <- as.data.frame(get_results(fit, "residual"))$estimate
  tau2 <- as.data.frame(get_results(fit, "random"))$estimate
  scale <- subset(as.data.frame(get_results(fit, "scales")), parameter == "scale")$estimate
  shares <- as.data.frame(get_results(fit, "classes"))$share
  persons <- split(data, data$id)
  log_density <- t(vapply(persons, function(person) {
    vapply(1:2, function(k) {
      class <- paste0("class_", k)
      mean_k <- value("score", class, "(Intercept)") + value("score", class, "visit") *
        person$visit
      integrand <- function(b) {
        vapply(b, function(one) {
          prod(stats::dnorm(person$y, mean_k + one, sigma)) * stats::dnorm(one, 0, sqrt(tau2))
        }, numeric(1))
      }
      marginal <- stats::integrate(integrand, -Inf, Inf, rel.tol = 1e-10,
                                   abs.tol = 0)$value
      eta <- value("event", class, "(Intercept)") + value("event", class, "x") * person$x[1]
      log(marginal) + weibull_log_density(person$years[1], person$died[1], eta, scale)
    }, numeric(1))
  }, numeric(2)))
  expect_equal(mixture_log_likelihood(log_density, shares), as.numeric(logLik(fit)),
               tolerance = 1e-7)
})

test_that("the log likelihood is the hand-coded multivariate normal times the hazard", {
  data <- joint_rows(n = 120)
  weibull <- joint_fit(data)
  cox <- joint_fit(data, family = "cox", variance = "equal")
  hand <- function(fit) {
    coefficients <- as.data.frame(get_results(fit, "coefficients"))
    value <- function(outcome, class, term) {
      found <- coefficients$estimate[coefficients$outcome == outcome &
                                       coefficients$class == class &
                                       coefficients$term == term]
      if (length(found) == 0L) 0 else found
    }
    residual <- as.data.frame(get_results(fit, "residual"))
    random <- as.data.frame(get_results(fit, "random"))
    shares <- as.data.frame(get_results(fit, "classes"))$share
    is_cox <- identical(fit$spec$family, "cox")
    scales <- if (!is_cox) subset(as.data.frame(get_results(fit, "scales")),
                                  parameter == "scale")
    baseline <- if (is_cox) as.data.frame(get_results(fit, "baseline"))
    log_density <- t(vapply(split(data, data$id), function(person) {
      vapply(1:2, function(k) {
        class <- paste0("class_", k)
        of_class <- function(table) {
          if (all(table$class == "all")) table else table[table$class == class, , drop = FALSE]
        }
        g <- of_class(random)
        covariance <- matrix(c(g$estimate[g$parameter == "variance"][1],
                               g$estimate[g$parameter == "covariance"],
                               g$estimate[g$parameter == "covariance"],
                               g$estimate[g$parameter == "variance"][2]), 2L)
        design <- cbind(1, person$visit)
        v <- design %*% covariance %*% t(design) +
          diag(of_class(residual)$estimate^2, nrow(person))
        r <- person$y - value("score", class, "(Intercept)") -
          value("score", class, "visit") * person$visit
        normal <- -0.5 * (nrow(person) * log(2 * pi) + as.numeric(determinant(v)$modulus) +
                            sum(r * solve(v, r)))
        time <- person$years[1]
        died <- person$died[1]
        survival <- if (is_cox) {
          eta <- value("event", class, "(Intercept)") + value("event", class, "x") *
            person$x[1]
          jump <- baseline$hazard[match(time, baseline$time)]
          cumulative <- sum(baseline$hazard[baseline$time <= time])
          (if (died == 1) log(jump) + eta else 0) - cumulative * exp(eta)
        } else {
          weibull_log_density(time, died, value("event", class, "(Intercept)") +
                                value("event", class, "x") * person$x[1],
                              of_class(scales)$estimate)
        }
        normal + survival
      }, numeric(1))
    }, numeric(2)))
    mixture_log_likelihood(log_density, shares)
  }
  expect_equal(hand(weibull), as.numeric(logLik(weibull)), tolerance = 1e-8)
  expect_equal(hand(cox), as.numeric(logLik(cox)), tolerance = 1e-8)
})

test_that("with one class the model is the mixed model and the survival regression", {
  skip_if_not_installed("survival")
  skip_if_not_installed("nlme")
  data <- joint_rows(n = 120)
  fit <- joint_fit(data, n_classes = 1)
  persons <- data[!duplicated(data$id), ]
  survreg <- survival::survreg(survival::Surv(years, died) ~ x, persons, dist = "weibull")
  mixed <- nlme::lme(y ~ visit, random = ~ 1 + visit | id, data = data, method = "ML")
  expect_equal(as.numeric(logLik(fit)),
               as.numeric(logLik(survreg)) + as.numeric(logLik(mixed)), tolerance = 1e-6)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_equal(subset(coefficients, outcome == "event")$estimate, unname(coef(survreg)),
               tolerance = 1e-5)
  expect_equal(subset(coefficients, outcome == "event")$std_error,
               unname(sqrt(diag(vcov(survreg)))[1:2]), tolerance = 1e-4)
  expect_equal(subset(coefficients, outcome == "score")$estimate,
               unname(nlme::fixef(mixed)), tolerance = 1e-5)
  expect_equal(as.data.frame(get_results(fit, "residual"))$estimate, mixed$sigma,
               tolerance = 1e-4)
  expect_identical(nrow(as.data.frame(get_results(fit, "membership"))), 0L)
})

test_that("the analytic gradient is the derivative of the log likelihood", {
  data <- joint_rows(n = 80)
  families <- c("weibull", "lognormal", "loglogistic", "exponential", "cox")
  invisible(lapply(families, function(family) {
    fit <- suppressWarnings(joint_fit(data, family = family, vcov_type = "none",
                                      max_iter = 3))
    spec <- fit$working$spec
    layout <- fit$layout
    theta <- .jsurv_pack(spec, layout, fit$working$params)
    theta <- theta + withr::with_seed(1, stats::rnorm(length(theta), sd = 0.02))
    total <- function(point) {
      sum(.jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, point))$log_likelihood)
    }
    at <- .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, theta), "gradient")
    numeric <- vapply(seq_along(theta), function(j) {
      up <- theta
      down <- theta
      up[j] <- up[j] + 1e-6
      down[j] <- down[j] - 1e-6
      (total(up) - total(down)) / 2e-6
    }, numeric(1))
    expect_equal(at$gradient, numeric, tolerance = 1e-5, label = family)
    scores <- .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, theta),
                              "scores")$scores
    expect_equal(colSums(scores), at$gradient, tolerance = 1e-10, label = family)
    expect_equal(unname(rowSums(at$posterior)), rep(1, spec$n_units), tolerance = 1e-12)
  }))
})

test_that("the fit does not depend on the order of the rows, the unit of time or of y", {
  data <- joint_rows(n = 120)
  fit <- joint_fit(data)
  shuffled <- joint_fit(data[withr::with_seed(2, sample(nrow(data))), ])
  expect_equal(as.numeric(logLik(shuffled)), as.numeric(logLik(fit)), tolerance = 1e-7)
  expect_equal(coef(shuffled), coef(fit), tolerance = 1e-4)
  # Years to months: the intercepts of log time move by log(12), the log
  # likelihood by minus the number of events times log(12).
  months <- joint_fit(transform(data, years = years * 12))
  events <- sum(data$died[!duplicated(data$id)])
  expect_equal(as.numeric(logLik(months)), as.numeric(logLik(fit)) - events * log(12),
               tolerance = 1e-6)
  intercepts <- grepl("^event:class_[12]:\\(Intercept\\)$", names(coef(fit)))
  expect_equal(coef(months)[intercepts], coef(fit)[intercepts] + log(12), tolerance = 1e-4)
  expect_equal(as.data.frame(get_results(months, "hazard_ratios"))$hazard_ratio,
               as.data.frame(get_results(fit, "hazard_ratios"))$hazard_ratio,
               tolerance = 1e-4)
  # y in other units: the log likelihood moves by minus the number of
  # measurements times the log of the factor.
  scaled <- joint_fit(transform(data, y = y * 100))
  expect_equal(as.numeric(logLik(scaled)), as.numeric(logLik(fit)) - nrow(data) * log(100),
               tolerance = 1e-6)
  trajectory <- grepl("^score:class", names(coef(fit)))
  expect_equal(coef(scaled)[trajectory], 100 * coef(fit)[trajectory], tolerance = 1e-4)
  expect_equal(fit$posterior, scaled$posterior, tolerance = 1e-4)
})

test_that("classes are numbered by size and the tables have their columns", {
  fit <- joint_fit()
  classes <- as.data.frame(get_results(fit, "classes"))
  expect_true(all(diff(classes$share) <= 0))
  expect_equal(sum(classes$share), 1, tolerance = 1e-12)
  expect_true(fit$converged)
  expect_identical(nobs(fit), 160L)
  expect_identical(attr(logLik(fit), "df"), length(coef(fit)))
  tables <- get_results(fit, "all")
  expect_named(tables, c("coefficients", "residual", "random", "scales", "hazard_ratios",
                         "time_ratios", "survival", "trajectories", "classes",
                         "membership", "fit", "assignments", "starts"))
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  expect_named(as.data.frame(tables$coefficients),
               c("outcome", "class", "term", "estimate", "std_error", "statistic",
                 "p_value", "conf_low", "conf_high"))
  expect_identical(nrow(tables$assignments), 160L)
  survival <- as.data.frame(get_results(fit, "survival", times = c(1, 2, 4)))
  expect_true(all(survival$survival > 0 & survival$survival < 1))
  expect_true(all(survival$conf_low <= survival$survival &
                    survival$survival <= survival$conf_high))
  # A class's survival function decreases in time.
  expect_true(all(tapply(survival$survival, survival$class, function(s) all(diff(s) < 0))))
  trajectories <- as.data.frame(get_results(fit, "trajectories"))
  expect_named(trajectories, c("outcome", "class", "visit", "estimate", "std_error",
                               "conf_low", "conf_high"))
  expect_identical(as.data.frame(fit), tables$coefficients)
  expect_s3_class(summary(fit), "summary_latents_joint_survival")
  expect_identical(dim(vcov(fit, type = "robust")), dim(vcov(fit)))
  expect_identical(nrow(confint(fit)), length(coef(fit)))
  named <- label_profiles(fit, c("Stable", "Declining"))
  expect_identical(as.data.frame(get_results(named, "classes"))$class,
                   c("Stable", "Declining"))
})

test_that("membership covariates, shared coefficients and no random effects are fitted", {
  data <- joint_rows(n = 140)
  fit <- suppressMessages(mixture_regression(
    list(score = y ~ visit, event = Surv(years, died) ~ x), data = data, n_classes = 2,
    family = c(score = "gaussian", event = "weibull"), id = "id", class_level = "group",
    membership = ~ x, common = list(event = ~ x), n_starts = 2, seed = 1))
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_identical(sum(coefficients$class == "common"), 1L)
  expect_identical(nrow(as.data.frame(get_results(fit, "membership"))), 2L)
  expect_false("random" %in% names(get_results(fit, "all")))
  # Two hazard ratios from one shared coefficient: one per class's scale.
  expect_identical(nrow(as.data.frame(get_results(fit, "hazard_ratios"))), 2L)
})

test_that("a variance of the random effects at zero is reported as a boundary", {
  data <- joint_rows(seed = 5, n = 100, slope_sd = 0, intercept_sd = 0)
  expect_warning(
    fit <- joint_fit(data, random = "intercept", variance = "equal"),
    class = "latents_random_boundary")
  random <- as.data.frame(get_results(fit, "random"))
  on_bound <- random$estimate < 1e-3
  expect_true(any(on_bound))
  expect_true(all(is.na(random$std_error[on_bound])))
  expect_false(anyNA(random$std_error[!on_bound]))
  expect_true(as.data.frame(get_results(fit, "fit"))$boundary)
  expect_false(anyNA(subset(as.data.frame(get_results(fit, "coefficients")),
                            outcome == "score")$std_error))
})

test_that("the plot has a trajectory and a survival panel", {
  skip_if_not_installed("ggplot2")
  fit <- joint_fit(family = "cox", variance = "equal")
  plot <- plot(fit)
  expect_s3_class(plot, "ggplot")
  built <- ggplot2::ggplot_build(plot)
  expect_identical(nlevels(plot$data$panel), 2L)
  expect_true(all(c("linetype", "colour") %in% names(built$data[[2L]])))
})

test_that("what the joint model does not define is refused by class", {
  data <- joint_rows(n = 60)
  formulas <- list(score = y ~ visit, event = Surv(years, died) ~ x)
  fit_with <- function(...) {
    mixture_regression(formulas, data = data, n_classes = 2, id = "id",
                       class_level = "group", n_starts = 1, seed = 1, ...)
  }
  expect_error(mixture_regression(formulas, data = data, n_classes = 2, id = "id"),
               class = "latents_bad_argument")
  expect_error(fit_with(weights = "x"), class = "latents_bad_argument")
  expect_error(fit_with(cluster = "x"), class = "latents_bad_argument")
  # A discrete-time family needs whole periods (the joint model takes it
  # since GRO-19: tests/testthat/test-joint-discrete-survival.R).
  expect_error(fit_with(family = "discrete_survival"), class = "latents_bad_data")
  expect_error(fit_with(family = c(score = "poisson", event = "weibull")),
               class = "latents_bad_argument")
  expect_error(fit_with(family = "cox", vcov_type = "opg"),
               class = "latents_unsupported_inference")
  expect_error(fit_with(random = "intercept", random_covariance = "proportional"),
               class = "latents_bad_argument")
  expect_error(fit_with(random = list(event = ~ 1)), class = "latents_bad_argument")
  expect_error(fit_with(family = "cox", variance = c(event = "equal")),
               class = "latents_bad_argument")
  expect_error(
    mixture_regression(c(formulas, list(other = y ~ 1)), data = data, n_classes = 2,
                       id = "id", class_level = "group"),
    class = "latents_bad_argument")
  expect_error(
    mixture_regression(list(score = y ~ visit, event = Surv(years, died) ~ .),
                       data = data, n_classes = 2, id = "id", class_level = "group"),
    class = "latents_bad_argument")
  moving <- transform(data, years = years + visit / 100)
  expect_error(mixture_regression(formulas, data = moving, n_classes = 2, id = "id",
                                  class_level = "group"), class = "latents_bad_data")
  holed <- data
  holed$y[3] <- NA
  expect_error(mixture_regression(formulas, data = holed, n_classes = 2, id = "id",
                                  class_level = "group"), class = "latents_missing_data")
  expect_message(
    omitted <- mixture_regression(formulas, data = holed, n_classes = 1, id = "id",
                                  class_level = "group", missing = "omit"),
    class = "latents_rows_dropped")
  expect_identical(as.data.frame(get_results(omitted, "fit"))$n_observations,
                   nrow(data) - 1L)
  fit <- joint_fit(data, n_classes = 1)
  expect_error(get_results(fit, "baseline"), class = "latents_bad_argument")
  expect_error(get_results(fit, "trajectories", time = "x"), class = "latents_bad_argument")
})

test_that("a list of formulas without a time to an event is the model it was", {
  data <- joint_rows(n = 60)
  data$z <- data$y + withr::with_seed(1, stats::rnorm(nrow(data)))
  fit <- suppressMessages(mixture_regression(
    list(a = y ~ visit, b = z ~ visit), data = data, n_classes = 2, id = "id",
    class_level = "group", n_starts = 1, seed = 1))
  expect_s3_class(fit, "latents_multivariate_regression")
})
