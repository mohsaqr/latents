# Step three for a time to an event (STEP-10): three_step(event = ), the
# weighted (BCH, proportional, modal) and ML estimators against closed forms,
# survival::survreg() and likelihoods written out here.

skip_on_cran()

survival_step_data <- function(seed = 21, n = 600, separation = 1.5) {
  withr::with_seed(seed, {
    truth <- 1L + stats::rbinom(n, 1L, 0.45)
    time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
    censoring <- stats::runif(n, 2, 12)
    data.frame(y1 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y2 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y3 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               years = pmin(time, censoring), died = as.numeric(time <= censoring),
               truth = truth)
  })
}

survival_step_fit <- function(data) {
  suppressMessages(lpa(data, c("y1", "y2", "y3"), n_profiles = 2, n_starts = 3, seed = 1))
}

# Hard assignments: the classification errors are the identity.
hard_pieces <- function(modal) {
  list(posteriors = cbind(modal == 1, modal == 2) * 1, modal = modal, n_classes = 2L,
       group_index = seq_along(modal))
}

log_density <- function(family, time, died, location, scale) {
  z <- (log(time) - location) / scale
  switch(family,
    weibull = , exponential = died * (z - log(scale) - log(time)) - exp(z),
    lognormal = died * (stats::dnorm(z, log = TRUE) - log(scale) - log(time)) +
      (1 - died) * stats::pnorm(z, lower.tail = FALSE, log.p = TRUE),
    loglogistic = died * (stats::dlogis(z, log = TRUE) - log(scale) - log(time)) +
      (1 - died) * stats::plogis(z, lower.tail = FALSE, log.p = TRUE))
}

test_that("without classification error every method is the survival regression per class", {
  skip_if_not_installed("survival")
  data <- survival_step_data(n = 300)
  pieces <- hard_pieces(data$truth)
  invisible(lapply(c("weibull", "exponential", "lognormal", "loglogistic"), function(family) {
    references <- lapply(1:2, function(class) {
      survival::survreg(survival::Surv(years, died) ~ 1, data[data$truth == class, ],
                        dist = family)
    })
    invisible(lapply(c("bch", "proportional", "modal", "ml"), function(method) {
      table <- as.data.frame(.step3_survival(
        pieces, data$years, data$died, family, method, "individuals", 0.95, "none", "BH",
        if (identical(method, "ml")) "observed" else "independent", "varying"))
      label <- paste(family, method)
      expect_equal(subset(table, parameter == "location")$estimate,
                   unname(vapply(references, stats::coef, numeric(1))), tolerance = 1e-5,
                   label = label)
      if (!identical(family, "exponential")) {
        expect_equal(subset(table, parameter == "scale")$estimate,
                     vapply(references, `[[`, numeric(1), "scale"), tolerance = 1e-5,
                     label = label)
      }
      # The observed information of the ML model is survreg's.
      if (identical(method, "ml")) {
        expect_equal(subset(table, parameter == "location")$standard_error,
                     unname(vapply(references, function(fit) sqrt(stats::vcov(fit)[1L, 1L]),
                                   numeric(1))), tolerance = 1e-4, label = label)
      }
      expect_equal(table$events[table$parameter == "location"],
                   as.vector(tapply(data$died, data$truth, sum)), tolerance = 1e-10)
    }))
  }))
})

test_that("the weighted exponential estimate is the closed form, negative weights included", {
  data <- survival_step_data()
  fit <- survival_step_fit(data)
  invisible(lapply(c("bch", "proportional", "modal"), function(method) {
    table <- as.data.frame(three_step(fit, data, "years", event = "died",
                                      family = "exponential", method = method))
    weights <- .multilpa_step_weights(.multilpa_level_assignments(fit, "individuals"),
                                      method)
    if (identical(method, "bch")) expect_lt(min(weights), 0)
    # The exponential rate is events over exposure: its log time location is
    # log(sum w T / sum w d).
    closed <- log(colSums(weights * data$years) / colSums(weights * data$died))
    expect_equal(subset(table, parameter == "location")$estimate, unname(closed),
                 tolerance = 1e-6, label = method)
    expect_equal(subset(table, parameter == "median")$estimate, unname(exp(closed) * log(2)),
                 tolerance = 1e-6, label = method)
    # The sandwich of the closed form: influence w (T - d exp(mu)) / sum(w T).
    influence <- weights * (outer(data$years, exp(-closed)) - data$died) /
      matrix(colSums(weights * data$died), nrow(data), 2L, byrow = TRUE)
    n <- nrow(data)
    expect_equal(subset(table, parameter == "location")$standard_error,
                 unname(sqrt(colSums(influence^2) * n / (n - 1))), tolerance = 1e-4,
                 label = method)
  }))
})

test_that("the ML estimate maximizes the step-three likelihood written out", {
  data <- survival_step_data()
  fit <- survival_step_fit(data)
  pieces <- .multilpa_level_assignments(fit, "individuals")
  errors <- .multilpa_error_matrix(pieces)
  sizes <- colMeans(pieces$posteriors)
  invisible(lapply(c("weibull", "lognormal", "loglogistic"), function(family) {
    table <- three_step(fit, data, "years", event = "died", family = family, method = "ml",
                        vcov_type = "observed")
    negative <- function(theta) {
      mixture <- vapply(1:2, function(class) {
        sizes[[class]] * errors[class, pieces$modal] *
          exp(log_density(family, data$years, data$died, theta[[class]],
                          exp(theta[[2L + class]])))
      }, numeric(nrow(data)))
      -sum(log(rowSums(mixture)))
    }
    frame <- as.data.frame(table)
    ours <- c(subset(frame, parameter == "location")$estimate,
              log(subset(frame, parameter == "scale")$estimate))
    expect_equal(-negative(ours), attr(table, "log_likelihood"), tolerance = 1e-8,
                 label = family)
    independent <- stats::optim(ours + 0.2, negative, method = "BFGS",
                                control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(-independent$value, attr(table, "log_likelihood"), tolerance = 1e-7,
                 label = family)
    expect_equal(independent$par, ours, tolerance = 1e-3, label = family)
    skip_if_not_installed("numDeriv")
    hessian <- numDeriv::hessian(negative, ours)
    expected <- sqrt(diag(solve(hessian)))
    expect_equal(subset(frame, parameter == "location")$standard_error, expected[1:2],
                 tolerance = 1e-3, label = family)
    expect_equal(subset(frame, parameter == "scale")$standard_error,
                 expected[3:4] * exp(ours[3:4]), tolerance = 1e-3, label = family)
  }))
})

test_that("the corrections recover what the uncorrected assignment attenuates", {
  data <- survival_step_data(seed = 5, n = 3000, separation = 1.2)
  fit <- survival_step_fit(data)
  location <- function(method) {
    table <- as.data.frame(three_step(fit, data, "years", event = "died", method = method))
    values <- subset(table, parameter == "location")$estimate
    sort(values, decreasing = TRUE)
  }
  truth <- c(2, 0.8)
  modal <- location("modal")
  # Modal assignment mixes the classes: its locations lie between the truth.
  expect_lt(modal[[1L]], truth[[1L]] - 0.05)
  expect_gt(modal[[2L]], truth[[2L]] + 0.05)
  expect_equal(location("bch"), truth, tolerance = 0.08)
  expect_equal(location("ml"), truth, tolerance = 0.08)
})

test_that("the estimates follow the unit of time and the order of the rows", {
  data <- survival_step_data()
  fit <- survival_step_fit(data)
  invisible(lapply(c("bch", "ml"), function(method) {
    years <- as.data.frame(three_step(fit, data, "years", event = "died", method = method))
    months <- as.data.frame(three_step(fit, transform(data, years = years * 12), "years",
                                       event = "died", method = method))
    part <- function(table, name) subset(table, parameter == name)
    expect_equal(part(months, "location")$estimate,
                 part(years, "location")$estimate + log(12), tolerance = 1e-5)
    expect_equal(part(months, "scale")$estimate, part(years, "scale")$estimate,
                 tolerance = 1e-5)
    expect_equal(part(months, "median")$estimate, 12 * part(years, "median")$estimate,
                 tolerance = 1e-5)
    expect_equal(part(months, "location")$standard_error,
                 part(years, "location")$standard_error, tolerance = 1e-3)
    expect_true(all(years$conf_low < years$estimate & years$estimate < years$conf_high))
  }))
  logical <- three_step(fit, transform(data, died = died == 1), "years", event = "died")
  expect_equal(as.data.frame(logical)$estimate,
               as.data.frame(three_step(fit, data, "years", event = "died"))$estimate)
})

test_that("contrasts, a shared scale and missing times", {
  data <- survival_step_data()
  fit <- survival_step_fit(data)
  pairs <- as.data.frame(three_step(fit, data, "years", event = "died", method = "bch",
                                    contrast = "pairs"))
  plain <- as.data.frame(three_step(fit, data, "years", event = "died", method = "bch"))
  locations <- subset(plain, parameter == "location")$estimate
  expect_equal(pairs$estimate, locations[[2L]] - locations[[1L]], tolerance = 1e-10)
  expect_true(pairs$p_value < 0.001)
  overall <- three_step(fit, data, "years", event = "died", method = "ml",
                        contrast = "overall")
  expect_s3_class(overall, "data.frame")
  shared <- as.data.frame(three_step(fit, data, "years", event = "died", method = "ml",
                                     variance = "equal"))
  expect_equal(diff(subset(shared, parameter == "scale")$estimate), 0, tolerance = 1e-12)
  holed <- data
  holed$died[1:5] <- NA
  expect_error(three_step(fit, holed, "years", event = "died"), class = "latents_bad_data")
  excluded <- as.data.frame(three_step(fit, holed, "years", event = "died",
                                       missing = "exclude", method = "modal"))
  expect_equal(sum(subset(excluded, parameter == "location")$events),
               sum(data$died[-(1:5)]), tolerance = 1e-10)
})

test_that("BCH weights that give a class no survival model are refused", {
  # Classes that are hardly separated and few events: the weighted events of
  # a class are not positive, or its weighted likelihood has no maximum.
  pieces <- list(posteriors = cbind(rep(c(0.52, 0.48), 20), rep(c(0.48, 0.52), 20)),
                 modal = rep(1:2, 20), n_classes = 2L, group_index = seq_len(40))
  time <- withr::with_seed(1, stats::rexp(40))
  status <- rep(c(1, 0, 0, 0), 10)
  expect_error(.step3_survival(pieces, time, status, "weibull", "bch", "individuals", 0.95,
                               "none", "BH", "independent", "varying"),
               class = "latents_inseparable_classes")
  # The ML model keeps every class a distribution on the same units.
  ml <- suppressWarnings(.step3_survival(pieces, time, status, "weibull", "ml", "individuals",
                                         0.95, "none", "BH", "independent", "varying"))
  expect_true(all(is.finite(as.data.frame(ml)$estimate)))
})

test_that("what step three does not define for a time to an event is refused", {
  data <- survival_step_data(n = 200)
  fit <- survival_step_fit(data)
  expect_error(three_step(fit, data, "years", event = "dead"), class = "latents_bad_data")
  expect_error(three_step(fit, data, "years", event = "years"),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "years", event = "died", family = "cox"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "years", event = "died", family = "poisson"),
               class = "latents_bad_argument")
  expect_error(three_step(fit, data, "years", event = "died", covariates = "truth"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, data, "years", event = "died", step_one = "estimated"),
               class = "latents_unsupported_three_step")
  expect_error(three_step(fit, transform(data, died = died + 1), "years", event = "died"),
               class = "latents_bad_data")
  expect_error(three_step(fit, transform(data, years = years - 5), "years", event = "died"),
               class = "latents_bad_outcome")
  expect_error(three_step(fit, transform(data, died = 0), "years", event = "died"),
               class = "latents_bad_outcome")
  # Without `event` the outcome is what it was: a mean per class.
  plain <- as.data.frame(three_step(fit, data, "years"))
  expect_false("parameter" %in% names(plain))
})

test_that("a trajectory fit takes a time to an event measured once per person", {
  n <- 200
  long <- withr::with_seed(8, {
    fast <- stats::rbinom(n, 1L, 0.5)
    time <- stats::rexp(n, rate = exp(-2 + 1.2 * fast))
    visit <- rep(0:3, n)
    quick <- rep(fast, each = 4)
    data.frame(id = rep(seq_len(n), each = 4), visit = visit,
               y = 10 + 2 * quick - (0.2 + quick) * visit + stats::rnorm(4 * n),
               years = rep(pmin(time, 10), each = 4),
               died = rep(as.numeric(time <= 10), each = 4))
  })
  fit <- suppressMessages(mixture_regression(y ~ visit, long, n_classes = 2, id = "id",
                                             class_level = "group", n_starts = 3, seed = 1))
  table <- as.data.frame(three_step(fit, long, "years", event = "died",
                                    family = "exponential", method = "bch"))
  pieces <- .trajectory_three_step_inputs(fit, long, "years")$pieces
  weights <- .multilpa_step_weights(pieces, "bch")
  person <- !duplicated(long$id)
  closed <- log(colSums(weights * long$years[person]) / colSums(weights * long$died[person]))
  expect_equal(table$estimate[table$parameter == "location"], unname(closed),
               tolerance = 1e-6)
  ml <- as.data.frame(three_step(fit, long, "years", event = "died", method = "ml"))
  expect_true(all(is.finite(ml$estimate)) && all(ml$standard_error > 0))
  # A time that varies within a person is not a distal outcome.
  expect_error(three_step(fit, transform(long, died = visit %% 2), "years", event = "died"),
               class = "latents_bad_outcome")
})
