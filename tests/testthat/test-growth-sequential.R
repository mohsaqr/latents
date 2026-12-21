# mixture_regression(n_classes = c(a, b)): a class variable per outcome
# (R/growth-sequential.R).

sequential_data <- function(n = 250, seed = 3) withr::with_seed(seed, {
  a <- stats::rbinom(n, 1, 0.4)
  b <- stats::rbinom(n, 1, ifelse(a == 1, 0.8, 0.2))
  do.call(rbind, lapply(0:3, \(t) data.frame(
    id = seq_len(n), time = t,
    early = 3 * a + (0.2 + 0.8 * a) * t + stats::rnorm(n, sd = 0.7),
    late = -2 * b - 0.7 * b * t + stats::rnorm(n, sd = 0.8))))
})
frame <- sequential_data()
fit_classes <- function(data = frame, n_classes = c(2, 2), ...) {
  mixture_regression(list(early = early ~ time, late = late ~ time), data,
                     n_classes = n_classes, id = "id", class_level = "group",
                     n_starts = 4, seed = 1, ...)
}
fit <- fit_classes(variance = "equal")

test_that("the likelihood sums over the pairs of classes", {
  b <- as.data.frame(fit)
  s <- as.data.frame(get_results(fit, "residual"))
  moves <- as.data.frame(get_results(fit, "transitions"))
  log_density <- function(name, class) {
    beta <- b$estimate[b$outcome == name & b$class == class]
    rowsum(stats::dnorm(frame[[name]], beta[1] + beta[2] * frame$time,
                        s$estimate[s$outcome == name], log = TRUE), frame$id)[, 1]
  }
  likelihood <- Reduce(`+`, Map(\(from, to, joint) {
    joint * exp(log_density("early", from) + log_density("late", to))
  }, moves$from, moves$to, moves$joint_probability))
  expect_equal(as.numeric(logLik(fit)), sum(log(likelihood)), tolerance = 1e-10)
  # 2 x 2 coefficients and one variance per process, 3 for the pairs.
  expect_identical(attr(logLik(fit), "df"), 13L)
  expect_equal(as.vector(tapply(moves$probability, moves$from, sum)), c(1, 1))
})

test_that("the estimates are a stationary point and the scores its derivative", {
  objective <- .gsq_objective(fit$joint$spec, fit$joint$params, fit$ties)
  expect_lt(max(abs(colSums(objective$scores(coef(fit))))), 1e-5)
  away <- coef(fit) + 0.05
  numeric_scores <- vapply(seq_along(away), \(j) {
    step <- replace(numeric(length(away)), j, 1e-5)
    (objective$value(away + step) - objective$value(away - step)) / 2e-5
  }, numeric(1))
  expect_equal(unname(colSums(objective$scores(away))), numeric_scores, tolerance = 1e-6)
})

test_that("independent class variables give the product of two separate mixtures", {
  # With the processes drawn independently the pairs' gain is small, and the
  # model contains the two separate fits: its likelihood is at least theirs.
  apart <- frame
  apart$late <- withr::with_seed(4, {
    shuffle <- sample.int(250)
    frame$late[order(frame$time, frame$id)][as.vector(outer(shuffle, 250 * (0:3), `+`))]
  })
  joint <- fit_classes(apart, variance = "equal")
  single <- \(formula) as.numeric(logLik(mixture_regression(
    formula, apart, n_classes = 2, id = "id", class_level = "group", variance = "equal",
    n_starts = 4, seed = 1)))
  gain <- as.numeric(logLik(joint)) - single(early ~ time) - single(late ~ time)
  expect_gt(gain, -1e-6)
  expect_lt(gain, 6)
})

test_that("the tables, the methods and the comparison work", {
  expect_identical(as.vector(table(as.data.frame(fit)$outcome)), c(4L, 4L))
  shares <- get_results(fit, "classes")
  expect_equal(as.vector(tapply(shares$share, shares$outcome, sum)), c(1, 1))
  expect_identical(sum(shares$n_assigned), 500L)
  expect_identical(nrow(get_results(fit, "assignments")), 250L)
  expect_identical(names(get_results(fit, "all")), .gsq_tables(fit))
  expect_identical(dim(vcov(fit)), rep(length(coef(fit)), 2))
  expect_true(all(is.finite(vcov(fit, type = "robust"))))
  expect_output(print(fit), "2 classes of early, then 2 classes of late")
  expect_output(print(summary(fit)), "transitions")
  expect_s3_class(plot(fit), "ggplot")
  larger <- fit_classes(n_classes = c(3, 2), variance = "equal")
  table <- compare_models(two = fit, three = larger)
  expect_identical(table$n_classes, c("2, 2", "3, 2"))
  expect_identical(table$model[which.min(table$bic)], "two")
  drawn <- simulate(fit, seed = 1)
  expect_named(drawn, c("sim", "row", "early", "late", "true_early_class", "true_late_class"))
  expect_identical(nrow(drawn), nrow(frame))
})

test_that("random effects and class-specific residual variances are tied to their process", {
  spread <- fit_classes(variance = "varying")
  # One more variance per process.
  expect_identical(attr(logLik(spread), "df"), 15L)
  expect_gte(as.numeric(logLik(spread)), as.numeric(logLik(fit)) - 1e-6)
  grown <- sequential_data()
  grown$early <- grown$early + withr::with_seed(6, stats::rnorm(250))[grown$id]
  random <- fit_classes(grown, random = list(early = ~ 1), variance = "varying")
  # And the variance of the random intercept.
  expect_identical(attr(logLik(random), "df"), 16L)
  expect_true(random$converged)
  expect_identical(get_results(random, "residual")$class, as.character(c(1, 2, 1, 2)))
})

test_that("what the model does not take is refused", {
  bad <- function(...) expect_error(fit_classes(...), class = "latents_bad_argument")
  bad(n_classes = c(2, 2, 2))
  bad(family = c("gaussian", "poisson"))
  bad(residual_covariance = "equal")
  bad(random = ~ 1, random_covariance = "varying")
  bad(membership = ~ time)
  expect_error(mixture_regression(early ~ time, frame, n_classes = c(2, 2)),
               class = "latents_bad_argument")
})
