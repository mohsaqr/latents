# Regression tests for the review of 2026-12-11 of the probit link and the
# nominal family of mixture_regression() (and the older paths they reach).
# Every test failed on ea2270bb.

review_quiet_fit <- function(...) {
  mixture_regression(..., n_starts = 1, seed = 1, vcov_type = "none")
}

test_that("probit curvature keeps its sign far in the tails (finding 1)", {
  eta <- matrix(c(-1e5, 1e5), 2, 1)
  pieces <- latents:::.mixture_probit_pieces(c(1, 0), c(1, 1), eta)
  expect_equal(drop(pieces$weight), c(1, 1), tolerance = 1e-8)
  ordinal <- latents:::.ordinal_probit_derivatives(
    list(upper = matrix(c(-1e5, Inf)), lower = matrix(c(-Inf, 1e5))))
  expect_equal(drop(ordinal$upper_upper), c(-1, 0), tolerance = 1e-8)
  expect_equal(drop(ordinal$lower_lower), c(0, -1), tolerance = 1e-8)
  # Invariant: the curvature is minus the second derivative of the log
  # probability wherever finite differences can see it.
  log_probability <- function(a, b) {
    drop(latents:::.ordinal_probit_log_probability(matrix(a), matrix(b)))
  }
  points <- list(c(0.3, -0.4), c(-6, -6.5), c(9, 8.7), c(-9, -12), c(12, 9), c(-5, -5.05))
  h <- 1e-4
  vapply(points, function(point) {
    a <- point[1L]
    b <- point[2L]
    derivatives <- latents:::.ordinal_probit_derivatives(list(upper = matrix(a), lower = matrix(b)))
    second_a <- (log_probability(a + h, b) - 2 * log_probability(a, b) +
                   log_probability(a - h, b)) / h^2
    second_b <- (log_probability(a, b + h) - 2 * log_probability(a, b) +
                   log_probability(a, b - h)) / h^2
    expect_equal(drop(derivatives$upper_upper), second_a, tolerance = 1e-5)
    expect_equal(drop(derivatives$lower_lower), second_b, tolerance = 1e-5)
    TRUE
  }, logical(1))
  binomial_log_density <- function(e, y, trials) {
    drop(latents:::.mixture_probit_pieces(y, trials, matrix(e), derivatives = FALSE)$log_density)
  }
  vapply(c(-9, -3, 0.2, 4, 9), function(e) {
    weight <- drop(latents:::.mixture_probit_pieces(c(1, 0, 2), c(1, 1, 5),
                                                    matrix(e, 3L, 1L))$weight)
    numeric_weight <- vapply(1:3, function(i) {
      -numDeriv::hessian(function(z) binomial_log_density(z, c(1, 0, 2)[i], c(1, 1, 5)[i]), e)
    }, numeric(1))
    expect_equal(weight, numeric_weight, tolerance = 1e-6)
    TRUE
  }, logical(1))
})

test_that("an ordered-probit interval of a tiny width keeps its probability (finding 2)", {
  value <- latents:::.ordinal_probit_log_probability(matrix(1e-16), matrix(0))
  expect_equal(drop(value), log(1e-16) + stats::dnorm(0, log = TRUE), tolerance = 1e-12)
  derivatives <- latents:::.ordinal_probit_derivatives(list(upper = matrix(1e-16),
                                                            lower = matrix(0)))
  expect_true(all(vapply(derivatives, function(d) all(is.finite(d)), logical(1))))
  # Short intervals agree with the direct difference where that is exact.
  expect_equal(drop(latents:::.ordinal_probit_log_probability(matrix(0.01), matrix(0))),
               log(stats::pnorm(0.01) - 0.5), tolerance = 1e-12)
  expect_equal(drop(latents:::.ordinal_probit_log_probability(matrix(-5), matrix(-5.05))),
               log(stats::pnorm(-5) - stats::pnorm(-5.05)), tolerance = 1e-10)
})

test_that("the nominal softmax keeps its normalizer for huge logits (finding 3)", {
  probabilities <- exp(latents:::.nominal_log_probabilities(matrix(c(1e16, 1e16), 1L)))
  expect_equal(drop(probabilities), c(0, 0.5, 0.5))
  rows <- exp(latents:::.nominal_log_probabilities(matrix(c(1e16, -3, 2, 1e16, 0, 5), 3L)))
  expect_equal(rowSums(rows), rep(1, 3L))
})

test_that("a nominal fit does not depend on a predictor's origin (finding 4)", {
  data <- withr::with_seed(3, data.frame(y = factor(sample(c("a", "b", "c"), 200, TRUE)),
                                         x = stats::rbinom(200, 1, 0.5)))
  data$shifted <- data$x + 1e10
  plain <- review_quiet_fit(y ~ x, data, 1, family = "nominal")
  shifted <- review_quiet_fit(y ~ shifted, data, 1, family = "nominal")
  expect_equal(as.numeric(logLik(shifted)), as.numeric(logLik(plain)), tolerance = 1e-8)
  slopes <- function(fit) unname(coef(fit)[grepl("x$|shifted$", names(coef(fit)))])
  expect_equal(slopes(shifted), slopes(plain), tolerance = 1e-6)
})

test_that("nominal categories with the name separator are refused (finding 5)", {
  data <- withr::with_seed(4, data.frame(x = stats::rnorm(150), z = stats::rnorm(150)))
  data$y <- factor(withr::with_seed(4, sample(c("ref", "A", "A:x"), 150, TRUE)),
                   levels = c("ref", "A", "A:x"))
  expect_error(review_quiet_fit(y ~ x * z, data, 1, family = "nominal"),
               class = "latents_bad_data")
  data$y <- factor(sub(":", "_", as.character(data$y)), levels = c("ref", "A", "A_x"))
  fit <- review_quiet_fit(y ~ x * z, data, 1, family = "nominal")
  expect_false(anyDuplicated(names(coef(fit))) > 0L)
})

test_that("singleton groups are rows for the two-category refusal (finding 6)", {
  data <- withr::with_seed(5, data.frame(y = factor(sample(c("a", "b"), 120, TRUE)),
                                         x = stats::rnorm(120), id = seq_len(120)))
  vapply(c("nominal", "ordinal"), function(family) {
    expect_error(review_quiet_fit(y ~ x, data, 2, family = family, id = "id",
                                  class_level = "group"),
                 class = "latents_not_identified")
    TRUE
  }, logical(1))
  data$u <- as.integer(data$y == "b")
  expect_error(review_quiet_fit(u ~ x, data, 2, family = "binomial", id = "id",
                                class_level = "group"),
               class = "latents_not_identified")
})

test_that("two repeats of a categorical outcome without predictors are refused (finding 7)", {
  persons <- 150
  data <- withr::with_seed(6, data.frame(id = rep(seq_len(persons), each = 2L),
                                         y = factor(sample(c("a", "b", "c"), 2 * persons, TRUE))))
  vapply(c("nominal", "ordinal"), function(family) {
    expect_error(review_quiet_fit(y ~ 1, data, 2, family = family, id = "id",
                                  class_level = "group"),
                 class = "latents_not_identified")
    TRUE
  }, logical(1))
  three <- withr::with_seed(6, data.frame(id = rep(seq_len(persons), each = 3L),
                                          y = factor(sample(c("a", "b", "c"), 3 * persons, TRUE))))
  expect_s3_class(review_quiet_fit(y ~ 1, three, 2, family = "nominal", id = "id",
                                   class_level = "group"),
                  "latents_mixture_regression")
})

test_that("rows of weight zero add no covariate pattern (finding 8)", {
  data <- withr::with_seed(7, data.frame(y = factor(sample(c("a", "b", "c"), 200, TRUE)),
                                         x = stats::rbinom(200, 1, 0.5), weight = 1))
  extra <- withr::with_seed(8, data.frame(y = factor(sample(c("a", "b", "c"), 20, TRUE)),
                                          x = stats::rnorm(20), weight = 0))
  expect_error(review_quiet_fit(y ~ x, rbind(data, extra), 2, family = "nominal",
                                weights = "weight"),
               class = "latents_not_identified")
})

test_that("whole-number categories keep every digit (finding 9)", {
  response <- latents:::.nominal_response(1e15 + c(0, 2, 4, 2))
  expect_identical(response$levels, c("1000000000000000", "1000000000000002",
                                      "1000000000000004"))
  expect_identical(response$y, c(1, 2, 3, 2))
  ordinal <- latents:::.ordinal_response(1e15 + c(4, 0, 2))
  expect_identical(ordinal$y, c(3, 1, 2))
  data <- withr::with_seed(9, data.frame(x = stats::rnorm(300)))
  data$y <- 1e15 + 2 * (findInterval(data$x + stats::rnorm(300, sd = 0.5), c(-0.5, 0.5)))
  fit <- review_quiet_fit(y ~ x, data, 1, family = "ordinal", link = "probit")
  expect_identical(fit$spec$n_categories, 3L)
})

test_that("an offset in a nominal formula is refused even when it is zero (finding 10)", {
  data <- withr::with_seed(10, data.frame(y = factor(sample(c("a", "b", "c"), 100, TRUE)),
                                          x = stats::rnorm(100), o = 0))
  expect_error(review_quiet_fit(y ~ x + offset(o), data, 1, family = "nominal"),
               class = "latents_bad_argument")
})

test_that("a grouped nominal coefficient plot names the category (finding 11)", {
  skip_if_not_installed("ggplot2")
  panel <- withr::with_seed(12, {
    persons <- 80
    class <- 1L + (stats::runif(persons) < 0.45)
    out <- data.frame(id = rep(seq_len(persons), each = 4L), wave = rep(0:3, persons))
    k <- class[out$id]
    eta_b <- ifelse(k == 1L, 1 - 0.6 * out$wave, -1 + 0.8 * out$wave)
    eta_c <- ifelse(k == 1L, -0.5 + 0.2 * out$wave, 0.5 - 0.5 * out$wave)
    probability <- cbind(1, exp(eta_b), exp(eta_c))
    probability <- probability / rowSums(probability)
    out$y <- c("home", "school", "work")[vapply(seq_len(nrow(out)), function(i) {
      sample.int(3L, 1L, prob = probability[i, ])
    }, integer(1))]
    out
  })
  fit <- mixture_regression(y ~ wave, panel, 2, family = "nominal", id = "id",
                            class_level = "group", n_starts = 2, seed = 1)
  drawn <- plot(fit, what = "coefficients")
  panels <- unique(as.character(drawn$data$term))
  expect_setequal(panels, c("(Intercept) [school]", "wave [school]",
                            "(Intercept) [work]", "wave [work]"))
})

test_that("a variable inside a count response is part of the trajectory model (finding 12)", {
  data <- withr::with_seed(13, {
    persons <- 60
    out <- data.frame(id = rep(seq_len(persons), each = 4L), t = rep(0:3, persons))
    class <- stats::rbinom(persons, 1, 0.5)[out$id]
    out$s <- stats::rbinom(nrow(out), 8, stats::plogis(ifelse(class == 1, -1 + 0.5 * out$t,
                                                              1 - 0.5 * out$t)))
    out$f <- 8 - out$s
    out
  })
  fit <- mixture_regression(cbind(s, f) ~ t, data, 2, family = "binomial", id = "id",
                            class_level = "group", n_starts = 2, seed = 1)
  expect_true(latents:::.trajectory_uses(fit$spec, "s"))
  expect_true(latents:::.trajectory_uses(fit$spec, "f"))
  expect_false(latents:::.trajectory_uses(fit$spec, "id"))
  expect_error(three_step(fit, data, outcome = "s"), class = "multilpa_indicator_reused")
})

test_that("probit separation is reported (finding 13)", {
  data <- data.frame(x = rep(c(-1, 1), each = 20))
  data$y <- as.integer(data$x == 1)
  expect_warning(mixture_regression(y ~ x, data, 1, family = "binomial", link = "probit"),
                 class = "latents_separation")
  data$ordered <- factor(ifelse(data$y == 1, "hi", "lo"), levels = c("lo", "hi"),
                         ordered = TRUE)
  expect_warning(mixture_regression(ordered ~ x, data, 1, family = "ordinal", link = "probit"),
                 class = "latents_separation")
  # Overlap: no warning, whatever the predictor's units.
  overlap <- withr::with_seed(14, data.frame(x = stats::rnorm(200)))
  overlap$y <- as.integer(overlap$x + stats::rnorm(200) > 0)
  overlap$wide <- overlap$x * 1e4
  expect_no_warning(mixture_regression(y ~ wide, overlap, 1, family = "binomial",
                                       link = "probit"))
})

test_that("binomial posterior prediction reads the fitted levels (finding 14)", {
  data <- withr::with_seed(6, {
    persons <- 100
    out <- data.frame(id = rep(seq_len(persons), each = 4L), t = rep(0:3, persons))
    class <- stats::rbinom(persons, 1, 0.5)[out$id]
    success <- stats::rbinom(nrow(out), 1, stats::plogis(ifelse(class == 1, -1.5 + 0.8 * out$t,
                                                                1.5 - 0.8 * out$t)))
    out$u <- factor(ifelse(success == 1, "yes", "no"), levels = c("no", "yes"))
    out
  })
  fit <- mixture_regression(u ~ t, data, 2, family = "binomial", id = "id",
                            class_level = "group", n_starts = 2, seed = 1)
  rows <- data[1:8, ]
  reversed <- rows
  reversed$u <- factor(as.character(rows$u), levels = c("yes", "no"))
  expect_equal(predict(fit, newdata = reversed, type = "posterior"),
               predict(fit, newdata = rows, type = "posterior"))
  only_yes <- data[data$u == "yes", ][1:4, ]
  only_yes$u <- factor("yes")
  expect_s3_class(predict(fit, newdata = only_yes, type = "posterior"), "data.frame")
  unseen <- rows
  unseen$u <- factor(ifelse(rows$u == "yes", "maybe", "no"))
  expect_error(predict(fit, newdata = unseen, type = "posterior"), class = "latents_bad_data")
})

test_that("rows of zero trials do not hide one-trial outcomes (finding 15)", {
  data <- withr::with_seed(7, data.frame(s = stats::rbinom(120, 1, 0.4)))
  data$f <- 1 - data$s
  data$s[101:120] <- 0
  data$f[101:120] <- 0
  expect_error(review_quiet_fit(cbind(s, f) ~ 1, data, 2, family = "binomial", link = "probit"),
               class = "latents_not_identified")
})

test_that("the bootstrap test keeps the trials of a matrix response column (finding 16)", {
  data <- withr::with_seed(8, data.frame(x = stats::rnorm(150)))
  class <- withr::with_seed(9, stats::rbinom(150, 1, 0.5))
  successes <- withr::with_seed(10, stats::rbinom(150, 8, stats::plogis(
    ifelse(class == 1, -1 + data$x, 1 - data$x))))
  data$Y <- I(cbind(successes, 8 - successes))
  table <- as.data.frame(enumerate_regressions(Y ~ x, data, n_classes = 1:2,
                                               family = "binomial", bootstrap = 2,
                                               bootstrap_starts = 2, seed = 1))
  expect_identical(table$blrt_n_invalid[table$n_classes == 2L], 0L)
  expect_false(is.na(table$blrt_p_value[table$n_classes == 2L]))
})
