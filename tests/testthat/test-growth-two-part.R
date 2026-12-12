# Two-part (semicontinuous) growth mixtures: mixture_regression(family =
# "two_part") (R/growth-two-part.R, R/growth-two-part-methods.R).

skip_on_cran()

# Amounts that are zero or positive: two classes of persons, a random
# intercept in each part (correlated), four occasions.
two_part_data <- function(n = 120L, seed = 5L, n_classes = 2L) {
  set.seed(seed)
  times <- 0:3
  class <- sample(seq_len(n_classes), n, TRUE)
  effects <- matrix(stats::rnorm(n * 2L), n) %*% chol(matrix(c(1, 0.4, 0.4, 0.5), 2L))
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
  person <- out$id
  any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(
    c(-0.5, 1.2)[class[person]] + c(0.4, -0.2)[class[person]] * out$time + effects[person, 1L]))
  log_amount <- c(0.5, 2)[class[person]] + c(0.3, -0.1)[class[person]] * out$time +
    effects[person, 2L] + stats::rnorm(nrow(out), 0, 0.6)
  out$y <- ifelse(any_amount == 1L, exp(log_amount), 0)
  out
}

two_part_fit <- function(data, n_classes = 2, ...) {
  arguments <- utils::modifyList(
    list(formula = y ~ time, data = data, n_classes = n_classes, family = "two_part", id = "id",
         class_level = "group", random = "intercept", random_covariance = "equal",
         variance = "equal", n_starts = 2, seed = 1, integration_points = 9),
    list(...))
  do.call(mixture_regression, arguments)
}

# The log likelihood of a fit by an independent route: the continuous part is
# normal given the binary part's random intercept b, so each person's class
# likelihood is a one-dimensional integral over b of the Bernoulli terms times
# the closed-form multivariate normal density of the log amounts given b
# (mean shifted by G21 / G11 b, exchangeable covariance (G22 - G21^2 / G11) 11'
# + sigma^2 I), by stats::integrate(); the classes are then mixed.
independent_log_likelihood <- function(fit, data) {
  natural <- as.data.frame(get_results(fit, "coefficients"))
  value <- function(class, part, term) {
    natural$estimate[natural$class == class & natural$part == part & natural$term == term]
  }
  random <- as.data.frame(get_results(fit, "random"))
  g11 <- random$estimate[random$parameter == "Variance" & random$part == "binary"]
  g22 <- random$estimate[random$parameter == "Variance" & random$part == "continuous"]
  g21 <- random$estimate[random$parameter == "Covariance"]
  sigma2 <- value("common", "continuous", "residual_sd")^2
  shares <- as.data.frame(get_results(fit, "classes"))$share
  classes <- paste0("class_", seq_along(shares))
  slope <- g21 / g11
  conditional <- g22 - g21^2 / g11
  person <- function(rows) {
    amounts <- rows$y[rows$y > 0]
    times <- rows$time[rows$y > 0]
    count <- length(amounts)
    class_likelihood <- function(class) {
      integrand <- function(b) {
        vapply(b, function(one) {
          eta <- value(class, "binary", "(Intercept)") + value(class, "binary", "time") *
            rows$time + one
          binary <- sum(stats::dbinom(as.integer(rows$y > 0), 1L, stats::plogis(eta), log = TRUE))
          continuous <- if (count == 0L) 0 else {
            residual <- log(amounts) - value(class, "continuous", "(Intercept)") -
              value(class, "continuous", "time") * times - slope * one
            quadratic <- (sum(residual^2) - conditional * sum(residual)^2 /
                            (sigma2 + count * conditional)) / sigma2
            -0.5 * (count * log(2 * pi) + count * log(sigma2) +
                      log1p(count * conditional / sigma2) + quadratic) - sum(log(amounts))
          }
          exp(binary + continuous) * stats::dnorm(one, 0, sqrt(g11))
        }, numeric(1))
      }
      stats::integrate(integrand, -Inf, Inf, rel.tol = 1e-10, subdivisions = 400L)$value
    }
    log(sum(shares * vapply(classes, class_likelihood, numeric(1))))
  }
  sum(vapply(split(data, data$id), person, numeric(1)))
}

test_that("the stacked specification has one binary row per observation and one continuous row per positive amount", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data, vcov_type = "none")
  spec <- fit$spec
  expect_s3_class(fit, c("latents_growth_two_part", "latents_growth_integrated"), exact = TRUE)
  expect_identical(sum(spec$part_binary), nrow(data))
  expect_identical(sum(!spec$part_binary), sum(data$y > 0))
  expect_identical(spec$y[spec$part_binary], as.numeric(data$y > 0))
  expect_equal(spec$y[!spec$part_binary], log(data$y[data$y > 0]))
  expect_equal(spec$jacobian[!spec$part_binary], -log(data$y[data$y > 0]))
  expect_identical(colnames(spec$x), c("binary:(Intercept)", "binary:time",
                                       "continuous:(Intercept)", "continuous:time"))
  expect_identical(colnames(spec$random_design),
                   c("binary:(Intercept)", "continuous:(Intercept)"))
  # A design column of one part is zero on the other part's rows.
  expect_true(all(spec$x[!spec$part_binary, 1:2] == 0))
  expect_true(all(spec$x[spec$part_binary, 3:4] == 0))
  expect_true(all(spec$random_design[spec$part_binary, 2L] == 0))
})

test_that("the log likelihood is the one-dimensional integral of the two parts, classes mixed", {
  data <- two_part_data(60L)
  fit <- two_part_fit(data, integration_points = 15, vcov_type = "none")
  expect_true(fit$converged)
  expect_equal(fit$log_likelihood, independent_log_likelihood(fit, data), tolerance = 1e-7)
  expect_lt(abs(fit$quadrature_change), 1e-6)
})

test_that("with uncorrelated parts the fit is a logistic and a Gaussian random-intercept model", {
  # One class, no covariance between the parts: the likelihood is the product
  # of the binary model of any amount and the Gaussian model of the log
  # amounts, each fitted by its own engine.
  data <- two_part_data(100L, n_classes = 1L)
  fit <- two_part_fit(data, n_classes = 1, random_diagonal = TRUE, integration_points = 15)
  binary <- mixture_regression(any_amount ~ time, data = transform(data, any_amount = as.integer(y > 0)),
                               n_classes = 1, family = "binomial", id = "id",
                               class_level = "group", random = "intercept", n_starts = 1,
                               seed = 1, integration_points = 15, vcov_type = "none")
  amounts <- transform(subset(data, y > 0), log_amount = log(y))
  gaussian <- mixture_regression(log_amount ~ time, data = amounts, n_classes = 1, id = "id",
                                 class_level = "group", random = "intercept", n_starts = 1,
                                 seed = 1, vcov_type = "none")
  expect_equal(fit$log_likelihood,
               binary$log_likelihood + gaussian$log_likelihood - sum(amounts$log_amount),
               tolerance = 1e-6)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  expect_equal(subset(coefficients, part == "binary")$estimate,
               as.data.frame(get_results(binary, "coefficients"))$estimate, tolerance = 2e-4)
  expect_equal(subset(coefficients, part == "continuous" & parameter == "coefficient")$estimate,
               as.data.frame(get_results(gaussian, "coefficients"))$estimate, tolerance = 2e-4)
  random <- subset(as.data.frame(get_results(fit, "random")), parameter == "Variance")
  expect_identical(random$part, c("binary", "continuous"))
  expect_equal(random$estimate[1L],
               subset(as.data.frame(get_results(binary, "random")), parameter == "Variance")$estimate,
               tolerance = 1e-3)
  expect_equal(random$estimate[2L],
               subset(as.data.frame(get_results(gaussian, "random")), parameter == "variance")$estimate,
               tolerance = 1e-3)
})

test_that("rescaling the amounts shifts the continuous intercepts and nothing else", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data, vcov_type = "none")
  scaled <- two_part_fit(transform(data, y = 100 * y), vcov_type = "none")
  n_positive <- sum(data$y > 0)
  expect_equal(scaled$log_likelihood, fit$log_likelihood - n_positive * log(100), tolerance = 1e-6)
  shift <- coef(scaled) - coef(fit)
  intercepts <- grepl("continuous:(Intercept)", names(shift), fixed = TRUE) &
    startsWith(names(shift), "coefficient.")
  expect_equal(unname(shift[intercepts]), rep(log(100), sum(intercepts)), tolerance = 1e-4)
  expect_equal(unname(shift[!intercepts]), rep(0, sum(!intercepts)), tolerance = 1e-4)
})

test_that("the normal positive part of amounts a is the lognormal one of exp(a)", {
  data <- two_part_data(80L)
  # Amounts whose logs are the lognormal fit's data: a = log(y) + 5 > 0.
  shifted <- transform(data, y = ifelse(y > 0, log(y) + 5, 0))
  expect_true(all(shifted$y >= 0))
  normal <- two_part_fit(shifted, positive = "normal", vcov_type = "none")
  lognormal <- two_part_fit(transform(shifted, y = ifelse(y > 0, exp(y), 0)), vcov_type = "none")
  expect_equal(normal$log_likelihood,
               lognormal$log_likelihood + sum(shifted$y[shifted$y > 0]), tolerance = 1e-6)
  expect_equal(coef(normal), coef(lognormal), tolerance = 1e-5)
  expect_identical(as.data.frame(get_results(normal, "fit"))$positive, "normal")
})

test_that("the order of the persons and of the rows does not change the fit", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data, vcov_type = "none")
  set.seed(2)
  shuffled <- two_part_fit(data[sample(nrow(data)), ], vcov_type = "none")
  expect_equal(shuffled$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  # The search stops within 0.014 standard errors of the maximum.
  expect_equal(coef(shuffled), coef(fit), tolerance = 1e-3)
})

test_that("the scores sum to the gradient of the adaptive log likelihood", {
  data <- two_part_data(60L)
  fit <- two_part_fit(data, variance = "occasion", vcov_type = "none")
  spec <- fit$spec
  theta <- coef(fit)
  adaptive <- latents:::.gi_adaptive(spec, fit$params)
  moved <- theta + 0.05 * seq(-1, 1, length.out = length(theta))
  analytic <- colSums(adaptive(moved, scores = TRUE)$scores)
  numeric <- latents:::.gi_adaptive_gradient(adaptive, moved, rep(1, length(theta)))
  expect_equal(unname(analytic), numeric, tolerance = 1e-4)
  expect_true(any(startsWith(names(theta), "log_sigma.occasion_")))
})

test_that("tables carry the part, and the means multiply", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data)
  coefficients <- as.data.frame(fit)
  expect_identical(names(coefficients)[1:4], c("class", "part", "term", "parameter"))
  expect_setequal(coefficients$part, c("binary", "continuous"))
  expect_identical(subset(coefficients, parameter == "residual_sd")$part, "continuous")
  random <- as.data.frame(get_results(fit, "random"))
  expect_identical(subset(random, parameter == "Covariance")$part, "binary ~ continuous")
  expect_true(all(is.finite(coefficients$std_error)))
  trajectories <- as.data.frame(get_results(fit, "trajectories"))
  expect_setequal(trajectories$part, c("binary", "continuous", "overall"))
  by_part <- split(trajectories, trajectories$part)
  expect_equal(by_part$overall$response, by_part$binary$response * by_part$continuous$response)
  expect_equal(by_part$binary$response, stats::plogis(by_part$binary$linear_predictor))
  residual_sd <- subset(coefficients, parameter == "residual_sd")$estimate
  expect_equal(by_part$continuous$response,
               exp(by_part$continuous$linear_predictor + residual_sd^2 / 2))
  expect_true(all(is.na(by_part$overall$linear_predictor)))
  # The mean amount over the random effects is the product of the two
  # marginal means.
  expect_equal(by_part$overall$marginal_response,
               by_part$binary$marginal_response * by_part$continuous$marginal_response)
  fit_table <- as.data.frame(get_results(fit, "fit"))
  expect_identical(fit_table$n_observations, nrow(data))
  expect_identical(fit_table$n_positive, sum(data$y > 0))
  expect_identical(nobs(fit), 80L)
  expect_identical(attr(logLik(fit), "df"), length(coef(fit)))
  expect_output(print(fit), "Two-part growth mixture model \\(lognormal positive part, logit link\\)")
  expect_named(summary(fit), c("fit", "classes", "coefficients", "random", "membership"))
  expect_identical(dim(vcov(fit)), rep(length(coef(fit)), 2L))
  expect_s3_class(plot(fit), "ggplot")
  expect_s3_class(plot(fit, what = "coefficients"), "ggplot")
})

test_that("predictions are the means of the amount, for fitted and new persons", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data, vcov_type = "none")
  response <- predict(fit)
  expect_named(response, c("row", "probability", "positive_mean", "fitted"))
  expect_identical(nrow(response), nrow(data))
  expect_equal(response$fitted, response$probability * response$positive_mean)
  by_class <- predict(fit, type = "class_response")
  expect_identical(nrow(by_class), 2L * nrow(data))
  mixed <- stats::aggregate(cbind(fitted = prior * fitted) ~ row, by_class, sum)
  expect_equal(mixed$fitted, response$fitted)
  # The class means of a row are the marginal trajectories at its time.
  trajectories <- as.data.frame(get_results(fit, "trajectories"))
  first <- subset(by_class, row == 1L)
  start <- subset(trajectories, time == 0 & part == "overall")
  expect_equal(first$fitted, start$marginal_response, tolerance = 1e-8)
  posterior <- predict(fit, type = "posterior")
  expect_equal(posterior, as.data.frame(get_results(fit, "assignments")), ignore_attr = TRUE)
  conditional <- predict(fit, type = "conditional")
  expect_identical(nrow(conditional), nrow(data))
  expect_true(all(conditional$probability > 0 & conditional$probability < 1))
  # A person's own means follow their amounts more closely than the class means.
  expect_lt(mean((conditional$fitted - data$y)^2), mean((response$fitted - data$y)^2))
  effects <- predict(fit, type = "random_effects")
  expect_named(effects, c("id", "class", "posterior", "binary:(Intercept)",
                          "continuous:(Intercept)"))
  # New persons with the fitted persons' rows are predicted as they were.
  new <- transform(subset(data, id <= 5L), id = id + 1000L)
  expect_equal(predict(fit, newdata = new, type = "conditional")$fitted,
               conditional$fitted[seq_len(nrow(new))], tolerance = 1e-8)
  expect_equal(predict(fit, newdata = new[c("id", "time")])$fitted,
               response$fitted[seq_len(nrow(new))], tolerance = 1e-10)
  expect_error(predict(fit, newdata = transform(new, y = -1), type = "posterior"),
               class = "latents_bad_data")
})

test_that("the binary part takes its own random effects and the probit link", {
  data <- two_part_data(80L)
  fit <- two_part_fit(data, binary_random = ~ 0, random = ~ time, link = "probit",
                      vcov_type = "none")
  expect_identical(colnames(fit$spec$random_design),
                   c("continuous:(Intercept)", "continuous:time"))
  expect_output(print(fit), "probit link")
  trajectories <- subset(as.data.frame(get_results(fit, "trajectories")), part == "binary")
  expect_equal(trajectories$response, stats::pnorm(trajectories$linear_predictor))
  # Without a random effect in the binary part its mean needs no integration.
  expect_equal(trajectories$marginal_response, trajectories$response, tolerance = 1e-10)
})

test_that("what a two-part model cannot take is refused by class", {
  data <- two_part_data(40L)
  expect_error(two_part_fit(transform(data, y = y - 1)), class = "latents_bad_data")
  expect_error(two_part_fit(transform(data, y = y + 1)), class = "latents_bad_data")
  expect_error(two_part_fit(transform(data, y = 0)), class = "latents_bad_data")
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, family = "two_part",
                                  id = "id", class_level = "group"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, family = "gaussian",
                                  id = "id", class_level = "group", random = "intercept",
                                  positive = "normal"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data = data, n_classes = 2, id = "id",
                                  class_level = "group", random = "intercept",
                                  binary_random = ~ 1),
               class = "latents_bad_argument")
  expect_error(two_part_fit(data, formula = y ~ time + offset(time)),
               class = "latents_bad_argument")
  expect_error(two_part_fit(data, random = ~ time + I(time^2), binary_random = ~ time),
               class = "latents_bad_argument")
  expect_error(two_part_fit(transform(data, w = 1), weights = "w"),
               class = "latents_unsupported_weights")
  expect_error(two_part_fit(data, binary_random = ~ absent), class = "latents_bad_data")
  # One positive amount per person at most: the continuous random intercept
  # cannot be told from the residual.
  single <- do.call(rbind, lapply(split(data, data$id), function(rows) {
    keep <- which(rows$y > 0)[-1L]
    rows$y[keep] <- 0
    rows
  }))
  expect_error(two_part_fit(single), class = "latents_not_identified")
})
