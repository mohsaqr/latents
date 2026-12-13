# A growth mixture with a categorical distal outcome in its likelihood
# (Mplus User's Guide example 8.6): mixture_regression(list(y ~ time, u ~ 1),
# random = list(y = ~ time), variance = c(y = "occasion")), the residual
# variance of the trajectory free per occasion, and the tables of the distal
# outcome's class-specific probabilities.

skip_on_cran()

distal_panel <- function(persons = 240, seed = 11) {
  withr::with_seed(seed, {
    class <- 1L + (stats::runif(persons) < 0.5)
    intercept <- c(0, 2.5)[class] + stats::rnorm(persons, sd = 0.8)
    slope <- c(-0.2, 0.9)[class] + stats::rnorm(persons, sd = 0.4)
    sigma <- c(0.9, 0.6, 0.5, 0.8)
    category <- vapply(class, function(k) {
      sample.int(3L, 1L, prob = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6))[k, ])
    }, integer(1))
    long <- data.frame(id = rep(seq_len(persons), each = 4L), time = rep(0:3, persons))
    long$y <- intercept[long$id] + slope[long$id] * long$time +
      stats::rnorm(nrow(long), sd = sigma[long$time + 1L])
    first <- long$time == 0
    long$ordered <- ifelse(first, category[long$id], NA)
    long$named <- factor(ifelse(first, c("low", "mid", "high")[category[long$id]], NA),
                         levels = c("low", "mid", "high"))
    long$binary <- ifelse(first, as.integer(category[long$id] > 1L), NA)
    long
  })
}

distal_fit <- function(data, distal, family, variance = "occasion", ...) {
  withCallingHandlers(
    mixture_regression(list(y = y ~ time, u = stats::reformulate("1", distal)), data,
                       n_classes = 2, id = "id", class_level = "group",
                       family = c("gaussian", family), random = list(y = ~ time),
                       random_covariance = "equal", variance = c(y = variance),
                       missing = "omit", n_starts = 3, seed = 1, tol = 1e-10, ...),
    latents_rows_dropped = function(condition) invokeRestart("muffleWarning"))
}

# The log likelihood written out: for every person and class the normal
# density of the four outcomes with covariance Z G Z' + diag(sigma_t^2), by
# solve() and determinant(), times the probability of the distal category.
distal_likelihood <- function(fit, data, distal, categories) {
  probability <- t(matrix(as.data.frame(get_results(fit, "probabilities"))$estimate,
                          length(categories), 2L))
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  residual <- as.data.frame(get_results(fit, "residual"))
  random <- as.data.frame(get_results(fit, "random"))
  shares <- as.data.frame(get_results(fit, "classes"))$share
  g <- matrix(c(random$estimate[random$parameter == "variance"][1L],
                rep(random$estimate[random$parameter == "covariance"], 2L),
                random$estimate[random$parameter == "variance"][2L]), 2L)
  z <- cbind(1, 0:3)
  persons <- split(data, data$id)
  sum(vapply(persons, function(person) {
    class_terms <- vapply(1:2, function(k) {
      class <- paste0("class_", k)
      beta <- coefficients$estimate[coefficients$outcome == "y" & coefficients$class == class]
      rows <- match(person$time, 0:3)
      sd <- vapply(rows, function(t) {
        of_occasion <- residual[residual$occasion == sprintf("time=%d", t - 1L), ]
        of_occasion$estimate[of_occasion$class %in% c("all", class)]
      }, numeric(1))
      covariance <- z[rows, ] %*% g %*% t(z[rows, ]) + diag(sd^2, length(rows))
      deviation <- person$y - drop(z[rows, ] %*% beta)
      density <- -0.5 * (length(rows) * log(2 * pi) +
                           as.numeric(determinant(covariance)$modulus) +
                           sum(deviation * solve(covariance, deviation)))
      observed <- person[[distal]][!is.na(person[[distal]])]
      log(shares[[k]]) + density +
        if (length(observed) == 0L) 0 else log(probability[k, match(observed, categories)])
    }, numeric(1))
    max(class_terms) + log(sum(exp(class_terms - max(class_terms))))
  }, numeric(1)))
}

panel <- distal_panel()

test_that("the log likelihood is that of the model written out (ordinal distal)", {
  fit <- distal_fit(panel, "ordered", "ordinal")
  expect_true(fit$converged)
  expect_equal(distal_likelihood(fit, panel, "ordered", 1:3),
               as.numeric(logLik(fit)), tolerance = 1e-9)
  # 2 x 2 trajectory means, 4 occasion variances, 3 random-effect
  # (co)variances, 2 x 2 thresholds and a class logit.
  expect_identical(length(coef(fit)), 16L)
})

test_that("the residual variance is one per occasion, or per occasion and class", {
  shared <- distal_fit(panel, "binary", "binomial")
  by_class <- distal_fit(panel, "binary", "binomial", variance = "occasion_by_class")
  equal <- distal_fit(panel, "binary", "binomial", variance = "equal")
  table <- as.data.frame(get_results(shared, "residual"))
  expect_identical(table$occasion, sprintf("time=%d", 0:3))
  expect_identical(unique(table$class), "all")
  expect_identical(nrow(as.data.frame(get_results(by_class, "residual"))), 8L)
  expect_identical(length(coef(by_class)) - length(coef(shared)), 4L)
  expect_identical(length(coef(shared)) - length(coef(equal)), 3L)
  # Nested models: the likelihood cannot fall.
  expect_gte(as.numeric(logLik(shared)), as.numeric(logLik(equal)) - 1e-6)
  expect_gte(as.numeric(logLik(by_class)), as.numeric(logLik(shared)) - 1e-6)
  expect_false("occasion" %in% names(as.data.frame(get_results(equal, "residual"))))
  expect_equal(distal_likelihood(by_class, panel, "binary", 0:1),
               as.numeric(logLik(by_class)), tolerance = 1e-9)
})

test_that("the probabilities, differences and odds ratios follow from the coefficients", {
  fit <- distal_fit(panel, "binary", "binomial")
  coefficients <- subset(as.data.frame(get_results(fit, "coefficients")), outcome == "u")
  probabilities <- as.data.frame(get_results(fit, "probabilities"))
  expect_identical(names(probabilities),
                   c("outcome", "family", "class", "category", "estimate", "std_error",
                     "conf_low", "conf_high", "boundary"))
  expect_identical(probabilities$class, rep(c("class_1", "class_2"), each = 2L))
  expect_identical(probabilities$category, rep(c("0", "1"), 2L))
  success <- stats::plogis(coefficients$estimate)
  expect_equal(subset(probabilities, category == "1")$estimate, success, tolerance = 1e-10)
  expect_equal(subset(probabilities, category == "1")$std_error,
               success * (1 - success) * coefficients$std_error, tolerance = 1e-6)
  expect_equal(subset(probabilities, category == "1")$conf_low,
               stats::plogis(coefficients$conf_low), tolerance = 1e-6)
  sums <- stats::aggregate(estimate ~ class, probabilities, sum)
  expect_equal(sums$estimate, c(1, 1), tolerance = 1e-12)
  differences <- as.data.frame(get_results(fit, "probability_differences"))
  one <- subset(differences, category == "1")
  expect_identical(one$class, "class_2")
  expect_identical(one$reference_class, "class_1")
  expect_equal(one$estimate, success[[2L]] - success[[1L]], tolerance = 1e-10)
  expect_equal(one$odds_ratio, exp(coefficients$estimate[[2L]] - coefficients$estimate[[1L]]),
               tolerance = 1e-8)
  covariance <- vcov(fit)[c("u.coefficient.class_1.(Intercept)",
                            "u.coefficient.class_2.(Intercept)"),
                          c("u.coefficient.class_1.(Intercept)",
                            "u.coefficient.class_2.(Intercept)")]
  log_error <- sqrt(sum(covariance * tcrossprod(c(-1, 1))))
  expect_equal(one$odds_ratio_std_error, one$odds_ratio * log_error, tolerance = 1e-6)
  expect_equal(one$odds_ratio_low, exp(log(one$odds_ratio) - stats::qnorm(0.975) * log_error),
               tolerance = 1e-6)
  gradient <- c(-success[[1L]] * (1 - success[[1L]]), success[[2L]] * (1 - success[[2L]]))
  expect_equal(one$std_error, sqrt(drop(gradient %*% covariance %*% gradient)),
               tolerance = 1e-6)
  tests <- as.data.frame(get_results(fit, "probability_tests"))
  expect_equal(tests$statistic, (diff(coefficients$estimate) / log_error)^2, tolerance = 1e-6)
  expect_identical(tests$df, 1L)
  expect_equal(tests$p_value, stats::pchisq(tests$statistic, 1, lower.tail = FALSE))
})

test_that("an ordinal distal has cumulative odds and a nominal one its category's", {
  ordinal <- distal_fit(panel, "ordered", "ordinal")
  nominal <- distal_fit(panel, "named", "nominal")
  # Three categories free in each class under both: one model.
  expect_equal(as.numeric(logLik(ordinal)), as.numeric(logLik(nominal)), tolerance = 1e-7)
  of_ordinal <- as.data.frame(get_results(ordinal, "probabilities"))
  of_nominal <- as.data.frame(get_results(nominal, "probabilities"))
  expect_equal(of_ordinal$estimate, of_nominal$estimate, tolerance = 1e-5)
  expect_equal(of_ordinal$std_error, of_nominal$std_error, tolerance = 1e-4)
  expect_identical(of_nominal$category, rep(c("low", "mid", "high"), 2L))
  p <- t(matrix(of_ordinal$estimate, 3L, 2L))
  odds <- function(q) q / (1 - q)
  ordinal_pairs <- as.data.frame(get_results(ordinal, "probability_differences"))
  expect_identical(unique(ordinal_pairs$odds), "category or higher")
  expect_true(is.na(ordinal_pairs$odds_ratio[[1L]]))
  expect_equal(ordinal_pairs$odds_ratio[2:3],
               c(odds(p[2, 2] + p[2, 3]) / odds(p[1, 2] + p[1, 3]), odds(p[2, 3]) / odds(p[1, 3])),
               tolerance = 1e-8)
  nominal_pairs <- as.data.frame(get_results(nominal, "probability_differences"))
  expect_identical(unique(nominal_pairs$odds), "category")
  expect_equal(nominal_pairs$odds_ratio, odds(p[2, ]) / odds(p[1, ]), tolerance = 1e-4)
  expect_equal(ordinal_pairs$estimate, p[2, ] - p[1, ], tolerance = 1e-10)
  expect_identical(as.data.frame(get_results(ordinal, "probability_tests"))$df, 2L)
  # The Wald test is of the model's own parameters, so the two differ.
  expect_true(all(is.finite(as.data.frame(get_results(nominal, "probability_tests"))$statistic)))
})

test_that("the fit does not depend on the units of the trajectory or of time", {
  reference <- distal_fit(panel, "binary", "binomial")
  rescaled <- distal_fit(transform(panel, y = 100 * y), "binary", "binomial")
  expect_equal(as.numeric(logLik(rescaled)) + sum(!is.na(panel$y)) * log(100),
               as.numeric(logLik(reference)), tolerance = 1e-6)
  expect_equal(as.data.frame(get_results(rescaled, "probabilities"))$estimate,
               as.data.frame(get_results(reference, "probabilities"))$estimate,
               tolerance = 1e-5)
  expect_equal(as.data.frame(get_results(rescaled, "residual"))$estimate / 100,
               as.data.frame(get_results(reference, "residual"))$estimate, tolerance = 1e-5)
  months <- distal_fit(transform(panel, time = 6 * time), "binary", "binomial")
  expect_equal(as.numeric(logLik(months)), as.numeric(logLik(reference)), tolerance = 1e-6)
  expect_identical(as.data.frame(get_results(months, "residual"))$occasion,
                   sprintf("time=%d", 6L * 0:3))
})

test_that("the classes' order follows the estimates, not the start", {
  first <- distal_fit(panel, "binary", "binomial")
  second <- withCallingHandlers(
    mixture_regression(list(y = y ~ time, u = binary ~ 1), panel, n_classes = 2, id = "id",
                       class_level = "group", family = c("gaussian", "binomial"),
                       random = list(y = ~ time), random_covariance = "equal",
                       variance = c(y = "occasion"), missing = "omit", n_starts = 5,
                       seed = 77, tol = 1e-10),
    latents_rows_dropped = function(condition) invokeRestart("muffleWarning"))
  expect_equal(as.numeric(logLik(second)), as.numeric(logLik(first)), tolerance = 1e-7)
  expect_equal(as.data.frame(get_results(second, "probabilities"))$estimate,
               as.data.frame(get_results(first, "probabilities"))$estimate, tolerance = 1e-4)
})

test_that("persons with an occasion missing keep the occasions they have", {
  thinned <- panel[!(panel$id %% 5L == 0L & panel$time == 3L) &
                     !(panel$id %% 7L == 0L & panel$time == 1L), ]
  fit <- distal_fit(thinned, "binary", "binomial")
  expect_equal(distal_likelihood(fit, thinned, "binary", 0:1), as.numeric(logLik(fit)),
               tolerance = 1e-9)
  posterior <- predict(fit, type = "posterior")
  again <- predict(fit, newdata = thinned, type = "posterior")
  expect_equal(again$probability_class_1, posterior$probability_class_1, tolerance = 1e-10)
})

test_that("the tables exist only for an outcome with one distribution per class", {
  with_distal <- distal_fit(panel, "binary", "binomial")
  expect_true(all(c("probabilities", "probability_differences", "probability_tests") %in%
                    names(get_results(with_distal, "all"))))
  without <- mixture_regression(list(score ~ week, questions ~ week), data = study_hours,
                                n_classes = 2, family = c("gaussian", "poisson"),
                                id = "student", class_level = "group", n_starts = 2, seed = 1)
  expect_false("probabilities" %in% names(get_results(without, "all")))
  expect_error(get_results(without, "probabilities"), class = "latents_bad_argument")
  # A binary outcome with a predictor has a probability per row, not per class.
  varying <- withCallingHandlers(
    mixture_regression(list(y = y ~ time, u = binary ~ time), transform(
      panel, binary = as.integer(y > stats::median(y))), n_classes = 2, id = "id",
      class_level = "group", family = c("gaussian", "binomial"), n_starts = 2, seed = 1),
    warning = function(condition) invokeRestart("muffleWarning"))
  expect_false("probabilities" %in% names(get_results(varying, "all")))
})

test_that("occasion variances are refused where the model has no place for them", {
  refuse <- function(...) {
    withCallingHandlers(
      mixture_regression(..., data = panel, n_classes = 2, id = "id", class_level = "group",
                         missing = "omit", n_starts = 1, seed = 1),
      latents_rows_dropped = function(condition) invokeRestart("muffleWarning"))
  }
  # Without random effects.
  expect_error(refuse(list(y = y ~ time, u = binary ~ 1), family = c("gaussian", "binomial"),
                      variance = c(y = "occasion")), class = "latents_bad_argument")
  # For an outcome that is not Gaussian.
  expect_error(refuse(list(y = y ~ time, u = binary ~ 1), family = c("gaussian", "binomial"),
                      random = list(y = ~ time), variance = c(u = "occasion")),
               class = "latents_bad_argument")
  # With a residual covariance between outcomes.
  expect_error(refuse(list(y = y ~ time, w = I(y + time) ~ time), random = ~ time,
                      residual_covariance = "equal", variance = "occasion"),
               class = "latents_bad_argument")
  # A time column that is not a set of occasions.
  expect_error(refuse(list(y = y ~ time, u = binary ~ 1), family = c("gaussian", "binomial"),
                      random = list(y = ~ time), variance = c(y = "occasion"),
                      residual_time = "y"), class = "latents_bad_data")
  expect_error(refuse(list(y = y ~ time, u = binary ~ 1), family = c("gaussian", "binomial"),
                      random = list(y = ~ time), variance = c(y = "occasion"),
                      residual_time = "nowhere"), class = "latents_bad_argument")
  # `residual_time` without occasion variances stays refused.
  expect_error(refuse(list(y = y ~ time, u = binary ~ 1), family = c("gaussian", "binomial"),
                      random = list(y = ~ time), residual_time = "time"),
               class = "latents_bad_argument")
  fit <- distal_fit(panel, "binary", "binomial")
  expect_error(predict(fit, newdata = transform(panel[panel$id < 4, ], time = time + 0.5),
                       type = "posterior"), class = "latents_bad_data")
})
