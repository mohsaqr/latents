# The two-stage joint estimator of a time to an event (STEP-10):
# three_step(event = , method = "two_stage"), against survival::survreg() with
# separated classes, the stage-two likelihood written out here, and
# lcmm::externVar(method = "twoStageJoint"). Design and tolerances:
# equivalence/survival-leftovers/README.md.

skip_on_cran()

two_stage_data <- function(seed = 41, n = 300) {
  withr::with_seed(seed, {
    truth <- 1L + stats::rbinom(n, 1L, 0.55)
    time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
    censoring <- stats::runif(n, 2, 12)
    person <- data.frame(id = seq_len(n), years = pmin(time, censoring),
                         died = as.numeric(time <= censoring), truth = truth)
    long <- merge(person, data.frame(visit = 0:4))
    long <- long[order(long$id, long$visit), ]
    long$y <- c(0, 0.5)[long$truth] + c(0.2, 0.45)[long$truth] * long$visit +
      stats::rnorm(nrow(long), 0, 1)
    rownames(long) <- NULL
    long
  })
}

two_stage_fit <- function(data) {
  mixture_regression(y ~ visit, data, n_classes = 2, id = "id", class_level = "group",
                     variance = "equal", n_starts = 4, seed = 1)
}

persons_of <- function(data) data[data$visit == 0, ]

# Hard assignments: every posterior is zero or one.
hard_pieces <- function(modal) {
  list(posteriors = cbind(modal == 1, modal == 2) * 1, modal = modal, n_classes = 2L,
       group_index = seq_along(modal))
}

two_stage_table <- function(pieces, persons, family = "weibull", variance = "varying",
                            vcov_type = "observed") {
  as.data.frame(.step3_survival(pieces, persons$years, persons$died, family, "two_stage",
                                "individuals", 0.95, "none", "BH", vcov_type, variance))
}

weibull_log_density <- function(time, died, location, scale) {
  z <- (log(time) - location) / scale
  died * (z - log(scale) - log(time)) - exp(z)
}

test_that("with separated classes the two-stage estimate is survreg in each true class", {
  skip_if_not_installed("survival")
  persons <- persons_of(two_stage_data())
  pieces <- hard_pieces(persons$truth)
  invisible(lapply(c("weibull", "exponential", "lognormal", "loglogistic"), function(family) {
    references <- lapply(1:2, function(class) {
      survival::survreg(survival::Surv(years, died) ~ 1, persons[persons$truth == class, ],
                        dist = family)
    })
    table <- two_stage_table(pieces, persons, family)
    expect_equal(subset(table, parameter == "location")$estimate,
                 unname(vapply(references, stats::coef, numeric(1))), tolerance = 1e-5,
                 label = family)
    if (!identical(family, "exponential")) {
      expect_equal(subset(table, parameter == "scale")$estimate,
                   vapply(references, `[[`, numeric(1), "scale"), tolerance = 1e-5,
                   label = family)
    }
    expect_equal(subset(table, parameter == "location")$standard_error,
                 unname(vapply(references, function(fit) sqrt(stats::vcov(fit)[1L, 1L]),
                               numeric(1))), tolerance = 1e-4, label = family)
  }))
})

test_that("a shared Weibull scale is the proportional hazards model of the true classes", {
  skip_if_not_installed("survival")
  persons <- persons_of(two_stage_data())
  reference <- survival::survreg(survival::Surv(years, died) ~ factor(truth), persons,
                                 dist = "weibull")
  table <- two_stage_table(hard_pieces(persons$truth), persons, variance = "equal")
  location <- subset(table, parameter == "location")$estimate
  scale <- subset(table, parameter == "scale")$estimate
  expect_equal(location, unname(c(stats::coef(reference)[[1L]], sum(stats::coef(reference)))),
               tolerance = 1e-5)
  expect_equal(scale, rep(reference$scale, 2L), tolerance = 1e-5)
  # The log hazard ratio of class 2 against class 1, and coxph's partial
  # likelihood estimate of it next to it (a different estimator: close, not
  # equal).
  log_hazard_ratio <- -(location[[2L]] - location[[1L]]) / scale[[1L]]
  expect_equal(log_hazard_ratio, -stats::coef(reference)[[2L]] / reference$scale,
               tolerance = 1e-5, ignore_attr = TRUE)
  cox <- survival::coxph(survival::Surv(years, died) ~ factor(truth), persons)
  expect_lt(abs(log_hazard_ratio - stats::coef(cox)[[1L]]),
            2 * sqrt(stats::vcov(cox)[1L, 1L]))
})

test_that("the two-stage estimate maximizes the stage-two likelihood written out", {
  data <- two_stage_data()
  persons <- persons_of(data)
  fit <- two_stage_fit(data)
  posteriors <- .trajectory_three_step_inputs(fit, data, "years")$pieces$posteriors
  # The posteriors are not hard: the correction has something to do.
  expect_gt(mean(apply(posteriors, 1L, max) < 0.99), 0.05)
  objective <- function(theta) {
    -sum(log(
      posteriors[, 1L] * exp(weibull_log_density(persons$years, persons$died, theta[[1L]],
                                                 exp(theta[[3L]]))) +
        posteriors[, 2L] * exp(weibull_log_density(persons$years, persons$died,
                                                   theta[[2L]], exp(theta[[4L]])))))
  }
  table <- as.data.frame(three_step(fit, data, "years", event = "died",
                                    method = "two_stage"))
  ours <- c(subset(table, parameter == "location")$estimate,
            log(subset(table, parameter == "scale")$estimate))
  independent <- stats::optim(ours + c(0.2, -0.2, 0.1, -0.1), objective, method = "BFGS",
                              control = list(reltol = 1e-14, maxit = 1000L))
  expect_equal(ours, independent$par, tolerance = 1e-5)
  expect_equal(attr(three_step(fit, data, "years", event = "died", method = "two_stage"),
                    "log_likelihood"), -independent$value, tolerance = 1e-8)
  expect_identical(unique(table$method), "two_stage")
  expect_setequal(table$parameter, c("location", "scale", "median"))
  # The observed information is the Hessian of that likelihood.
  observed <- as.data.frame(three_step(fit, data, "years", event = "died",
                                       method = "two_stage", vcov_type = "observed"))
  hessian <- stats::optimHess(ours, objective)
  expect_equal(subset(observed, parameter == "location")$standard_error,
               sqrt(diag(solve(hessian)))[1:2], tolerance = 1e-3)
})

test_that("a change of the time unit shifts the locations and nothing else", {
  data <- two_stage_data()
  fit <- two_stage_fit(data)
  table <- as.data.frame(three_step(fit, data, "years", event = "died",
                                    method = "two_stage"))
  months <- transform(data, months = years * 12)
  rescaled <- as.data.frame(three_step(fit, months, "months", event = "died",
                                       method = "two_stage"))
  expect_equal(subset(rescaled, parameter == "location")$estimate,
               subset(table, parameter == "location")$estimate + log(12), tolerance = 1e-6)
  expect_equal(subset(rescaled, parameter == "scale")$estimate,
               subset(table, parameter == "scale")$estimate, tolerance = 1e-6)
  expect_equal(subset(rescaled, parameter == "median")$estimate,
               12 * subset(table, parameter == "median")$estimate, tolerance = 1e-6)
})

test_that("the two-stage estimates recover the class locations over five seeds", {
  estimates <- vapply(41:45, function(seed) {
    data <- two_stage_data(seed)
    fit <- two_stage_fit(data)
    table <- as.data.frame(three_step(fit, data, "years", event = "died",
                                      method = "two_stage"))
    # The classes are ordered by their median time, longest first, as the
    # truth is.
    sort(subset(table, parameter == "location")$estimate, decreasing = TRUE)
  }, numeric(2))
  expect_lt(max(abs(rowMeans(estimates) - c(2, 0.8))), 0.15)
})

test_that("two_stage is refused without an event, and the other methods do not move", {
  data <- two_stage_data()
  fit <- two_stage_fit(data)
  expect_error(three_step(fit, data, "years", method = "two_stage"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "years", event = "died", method = "two_stage",
                          family = "cox"), class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "years", event = "died", method = "two_stage",
                          family = "exponential", variance = "equal"),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "years", event = "died", method = "two_step"),
               class = "latents_bad_argument")
  # `variance` and the observed information stay refused for the weights.
  expect_error(three_step(fit, data, "years", event = "died", method = "bch",
                          variance = "equal"), class = "latents_bad_argument")
  expect_error(three_step(fit, data, "years", event = "died", method = "bch",
                          vcov_type = "observed"), class = "latents_bad_argument")
  # The default method is still BCH, and "m" still the modal method.
  default <- as.data.frame(three_step(fit, data, "years", event = "died"))
  expect_identical(unique(default$method), "bch")
  expect_identical(default, as.data.frame(three_step(fit, data, "years", event = "died",
                                                     method = "bch")))
  expect_identical(unique(as.data.frame(three_step(fit, data, "years", event = "died",
                                                   method = "m"))$method), "modal")
})
