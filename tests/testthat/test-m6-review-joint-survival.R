# Regressions for the review of the joint latent class model (GRO-18) and of
# three_step(event = ) (STEP-10): a class without events in step three, the
# verbs a joint fit meets (enumerate_regressions(), compare_models(),
# predict(), simulate()), persons left out with their time, and the checks of
# `variance` and `event`.

skip_on_cran()

review_step_data <- function(seed = 21, n = 300, separation = 12, censored_class = 2L) {
  withr::with_seed(seed, {
    truth <- 1L + stats::rbinom(n, 1L, 0.45)
    time <- stats::rweibull(n, shape = c(2, 1.3)[truth], scale = exp(c(2, 0.8)[truth]))
    censoring <- stats::runif(n, 2, 12)
    died <- as.numeric(time <= censoring)
    died[truth %in% censored_class] <- 0
    data.frame(y1 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y2 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               y3 = stats::rnorm(n, c(-1, 1)[truth] * separation / 2),
               years = pmin(time, censoring), died = died, truth = truth)
  })
}

review_step_fit <- function(data) {
  suppressMessages(lpa(data, c("y1", "y2", "y3"), n_profiles = 2, n_starts = 3, seed = 1))
}

# Classified without error: the posteriors are the classes.
review_hard_pieces <- function(modal) {
  list(posteriors = cbind(modal == 1, modal == 2) * 1, modal = modal, n_classes = 2L,
       group_index = seq_along(modal))
}

review_step_three <- function(pieces, data, family, method, vcov_type = "independent") {
  .step3_survival(pieces, data$years, data$died, family, method, "individuals", 0.95,
                  "none", "BH", vcov_type, "varying")
}

review_joint_rows <- function(seed = 3, n = 160) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 12)[class] + intercept + c(-0.2, -1.2)[class] * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long[order(long$id, long$visit), , drop = FALSE]
  })
}
review_formulas <- list(score = y ~ visit, event = Surv(years, died) ~ x)
review_joint_fit <- function(data, n_classes = 2, ...) {
  suppressMessages(mixture_regression(
    review_formulas, data = data, n_classes = n_classes, family = "weibull", id = "id",
    class_level = "group", random = "intercept", n_starts = 2, seed = 1, ...))
}

test_that("step-three ML refuses a class without events, and never reports its runaway location", {
  # Every time of one class is censored. With classes that overlap a little
  # the class has a sliver of the other's events (1e-88 here): the search
  # stopped far out on a flat likelihood and reported it, standard errors
  # and all, without a warning (review M3).
  data <- review_step_data(separation = 12)
  fit <- review_step_fit(data)
  expect_error(three_step(fit, data, "years", event = "died", method = "ml"),
               "no event of its own", class = "latents_boundary_fit")
  invisible(lapply(c("weibull", "exponential", "lognormal", "loglogistic"), function(family) {
    expect_error(three_step(fit, data, "years", event = "died", method = "ml",
                            family = family), class = "latents_boundary_fit", label = family)
  }))
  # Without classification error the class has exactly no event: ML was
  # refused through its starting values with the advice to use `method = "ml"`.
  pieces <- review_hard_pieces(data$truth)
  refusal <- expect_error(review_step_three(pieces, data, "weibull", "ml", "observed"),
                          class = "latents_boundary_fit")
  expect_no_match(conditionMessage(refusal), "Use `method = \"ml\"`", fixed = TRUE)
  expect_match(conditionMessage(refusal), "Class 2", fixed = TRUE)
})

test_that("the weighted methods refuse a class without events for the same reason", {
  data <- review_step_data(separation = 12)
  fit <- review_step_fit(data)
  invisible(lapply(c("proportional", "modal"), function(method) {
    refusal <- expect_error(three_step(fit, data, "years", event = "died", method = method),
                            class = "latents_boundary_fit", label = method)
    expect_no_match(conditionMessage(refusal), "Use `method = \"ml\"`", fixed = TRUE)
  }))
  # BCH weights can be negative, so its refusal stays that of the correction.
  expect_error(three_step(fit, data, "years", event = "died", method = "bch"),
               class = "latents_inseparable_classes")
})

test_that("classes with events of their own are estimated as before", {
  data <- review_step_data(separation = 3, censored_class = integer())
  fit <- review_step_fit(data)
  invisible(lapply(c("ml", "bch", "proportional", "modal"), function(method) {
    table <- as.data.frame(three_step(fit, data, "years", event = "died", method = method))
    expect_true(all(is.finite(table$estimate)) && all(is.finite(table$standard_error)),
                label = method)
  }))
})

test_that("a singular information of the ML step-three model leaves the errors missing", {
  # `chol()` met the all-NA matrix `.mixture_invert()` returns for a singular
  # information: a base error without a class (review M3).
  data <- review_step_data(separation = 3, censored_class = integer())
  pieces <- review_hard_pieces(data$truth)
  local_mocked_bindings(.mixture_invert = function(information) {
    matrix(NA_real_, nrow(information), ncol(information))
  })
  table <- as.data.frame(review_step_three(pieces, data, "weibull", "ml", "observed"))
  expect_true(all(is.na(table$standard_error)))
  expect_true(all(is.finite(table$estimate)))
})

test_that("`variance = \"equal\"` is refused for the exponential model, which has no scale", {
  data <- review_step_data(separation = 3, censored_class = integer())
  fit <- review_step_fit(data)
  expect_error(three_step(fit, data, "years", event = "died", method = "ml",
                          family = "exponential", variance = "equal"),
               "exponential", class = "latents_bad_argument")
  shared <- as.data.frame(three_step(fit, data, "years", event = "died", method = "ml",
                                     variance = "equal"))
  expect_equal(diff(subset(shared, parameter == "scale")$estimate), 0)
})

test_that("an event indicator that defined the classes is refused", {
  data <- withr::with_seed(5, {
    class <- 1L + stats::rbinom(400, 1L, 0.5)
    data.frame(u1 = stats::rbinom(400, 1L, c(0.9, 0.2)[class]),
               u2 = stats::rbinom(400, 1L, c(0.8, 0.1)[class]),
               u3 = stats::rbinom(400, 1L, c(0.85, 0.15)[class]),
               u4 = stats::rbinom(400, 1L, c(0.9, 0.3)[class]),
               years = stats::rexp(400, c(0.2, 0.6)[class]))
  })
  fit <- suppressMessages(lca(data, c("u1", "u2", "u3", "u4"), n_classes = 2, n_starts = 3,
                              seed = 1))
  expect_error(three_step(fit, data, "years", event = "u1", method = "proportional"),
               class = "multilpa_indicator_reused")
  expect_error(three_step(fit, data, "years", event = "u1", method = "proportional"),
               class = "latents_bad_outcome")
})

test_that("a transition fit takes a time to an event of each occasion's row", {
  # The path the review did not trace: lta() classifies the rows of every
  # occasion, and step three is the weighted survival model of those rows.
  data <- withr::with_seed(9, {
    n <- 150
    class <- 1L + stats::rbinom(n, 1L, 0.5)
    do.call(rbind, lapply(1:3, function(time) {
      data.frame(id = seq_len(n), time = time, a = stats::rnorm(n, c(-1.5, 1.5)[class]),
                 b = stats::rnorm(n, c(-1.5, 1.5)[class]),
                 years = stats::rexp(n, c(0.2, 0.6)[class]),
                 died = stats::rbinom(n, 1L, 0.8))
    }))
  })
  fit <- suppressWarnings(suppressMessages(
    lta(data, c("a", "b"), "id", time = "time", n_profiles = 2, n_starts = 2, seed = 1)),
    classes = "latents_boundary")
  table <- as.data.frame(three_step(fit, data, "years", event = "died",
                                    method = "proportional", family = "exponential"))
  pieces <- .multilpa_level_assignments(fit, "individuals")
  weights <- pieces$posteriors
  expect_identical(nrow(weights), nrow(data))
  # The exponential estimate in closed form: log of the weighted time at
  # risk over the weighted events.
  expect_equal(subset(table, parameter == "location")$estimate,
               unname(log(colSums(weights * data$years) / colSums(weights * data$died))),
               tolerance = 1e-6)
  expect_equal(subset(table, parameter == "location")$events,
               unname(colSums(weights * data$died)), tolerance = 1e-10)
  ml <- as.data.frame(three_step(fit, data, "years", event = "died", method = "ml",
                                 family = "exponential"))
  expect_true(all(is.finite(ml$standard_error)))
  expect_error(three_step(fit, data, "years", event = "a"),
               class = "multilpa_indicator_reused")
})

joint_data <- review_joint_rows()
joint_two <- review_joint_fit(joint_data)

test_that("enumerate_regressions() refuses a joint model for its own reason", {
  # It passed `n_group_classes` to every cell, and the joint model answered
  # that `n_group_classes` is not available: an argument the caller had not
  # given (review M4).
  refusal <- expect_error(
    enumerate_regressions(review_formulas, joint_data, n_classes = 1:2, id = "id",
                          class_level = "group", family = "weibull", random = "intercept",
                          n_starts = 2, seed = 1), class = "latents_bad_argument")
  expect_match(conditionMessage(refusal), "does not enumerate joint models", fixed = TRUE)
  expect_no_match(conditionMessage(refusal), "n_group_classes", fixed = TRUE)
})

test_that("a joint model takes `n_group_classes = 1` and refuses group classes by name", {
  same <- review_joint_fit(joint_data, n_group_classes = 1)
  expect_identical(coef(same), coef(joint_two))
  refusal <- expect_error(review_joint_fit(joint_data, n_group_classes = 2),
                          class = "latents_bad_argument")
  expect_match(conditionMessage(refusal), "one class variable", fixed = TRUE)
})

test_that("predict() and compare_models() refuse a joint fit by class; simulate() draws", {
  expect_error(predict(joint_two), class = "latents_unsupported_prediction")
  expect_error(predict(joint_two, newdata = joint_data),
               class = "latents_unsupported_prediction")
  drawn <- simulate(joint_two, seed = 1)
  expect_identical(nrow(drawn), nrow(joint_two$spec$growth$x))
  expect_true(all(c("sim", "row", "time", "status", "true_class") %in% names(drawn)))
  joint_one <- review_joint_fit(joint_data, n_classes = 1)
  refusal <- expect_error(compare_models(joint_one, joint_two),
                          class = "latents_bad_argument")
  expect_match(conditionMessage(refusal), "does not take a joint model", fixed = TRUE)
})

test_that("persons left out for lack of a repeated measure are counted in a warning", {
  # Three persons have no measure at all, one has lost one of several: the
  # notice counted nine rows and no person (review L2).
  holed <- joint_data
  holed$y[holed$id %in% c(3, 7, 11)] <- NA
  holed$y[which(holed$id == 20)[[1L]]] <- NA
  holed$years[holed$id == 30] <- NA
  conditions <- list()
  fit <- withCallingHandlers(
    review_joint_fit(holed, missing = "omit", vcov_type = "none"),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    })
  dropped <- Filter(function(condition) inherits(condition, "latents_rows_dropped"),
                    conditions)
  expect_length(dropped, 1L)
  expect_match(conditionMessage(dropped[[1L]]), "4 of 160 persons", fixed = TRUE)
  expect_match(conditionMessage(dropped[[1L]]), "3 have no complete row of score",
               fixed = TRUE)
  expect_match(conditionMessage(dropped[[1L]]), "and 1 lack", fixed = TRUE)
  expect_identical(nobs(fit), 156L)
  # A person who keeps a measure stays, and nothing is warned of.
  one_row <- joint_data
  one_row$y[which(one_row$id == 20)[[1L]]] <- NA
  expect_no_warning(review_joint_fit(one_row, n_classes = 1, missing = "omit",
                                     vcov_type = "none"))
})

test_that("the trajectories table prints its classes as the other tables do", {
  table <- get_results(joint_two, "trajectories")
  expect_identical(unique(as.data.frame(table)$class), c("class_1", "class_2"))
  printed <- paste(utils::capture.output(print(table)), collapse = "\n")
  expect_match(printed, "Class 1", fixed = TRUE)
  expect_no_match(printed, "class_1", fixed = TRUE)
  expect_match(printed, "visit", fixed = TRUE)
  coefficients <- paste(utils::capture.output(print(get_results(joint_two, "coefficients"))),
                        collapse = "\n")
  expect_match(coefficients, "Class 1", fixed = TRUE)
})

test_that("the help page says that Cox and parametric criteria are not comparable", {
  page <- test_path("..", "..", "man", "joint-survival.Rd")
  skip_if_not(file.exists(page), "the help pages are not beside the tests")
  text <- paste(readLines(page), collapse = " ")
  expect_match(text, "not comparable with those of a parametric", fixed = TRUE)
})
