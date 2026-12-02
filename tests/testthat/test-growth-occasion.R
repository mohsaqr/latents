# Growth mixtures with occasion-specific residual variances:
# mixture_regression(random =, variance = "occasion" | "occasion_by_class").
# The Mplus comparisons (User's Guide 8.1, 8.2 and Mplus Demo runs) are in
# equivalence/test-mplus-ug-growth.R and the declared nlme comparison in
# tests/equivalence/test-growth-occasion.R; here, the default left unchanged,
# the one-class model against nlme, the parameter count, the tables, the
# follow-up verbs, an invariant and the refusals.

# More than 2 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

occasion_fixture <- function(n = 160L, seed = 5L, drop = 0.1) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  times <- c(0, 1, 2, 4)
  class <- sample(1:2, n, TRUE, prob = c(0.55, 0.45))
  out <- data.frame(id = rep(seq_len(n), each = length(times)),
                    time = rep(times, n), x = rep(stats::rnorm(n), each = length(times)),
                    z = rep(stats::rnorm(n), each = length(times)))
  intercept <- stats::rnorm(n, 0, 0.9)
  slope <- stats::rnorm(n, 0, 0.5)
  sds <- c(0.4, 0.7, 1.0, 0.6)
  out$y <- c(1, 4)[class[out$id]] + c(0.6, -0.2)[class[out$id]] * out$time +
    0.4 * out$x + intercept[out$id] + slope[out$id] * out$time +
    stats::rnorm(nrow(out), 0, sds[match(out$time, times)])
  kept <- stats::runif(nrow(out)) > drop
  out[kept, ]
}

occasion_fit <- function(data, variance = "occasion", n_classes = 2, ...) {
  quietly(mixture_regression(y ~ time + x, data, n_classes = n_classes, id = "id",
                             class_level = "group", common = ~ x, random = ~ 1 + time,
                             random_covariance = "equal", variance = variance,
                             n_starts = 3, seed = 1, ...))
}

test_that("a fit that does not name `variance` is the default fit, unchanged", {
  data <- occasion_fixture()
  omitted <- quietly(mixture_regression(y ~ time + x, data, n_classes = 2, id = "id",
                                        class_level = "group", common = ~ x,
                                        random = ~ 1 + time, random_covariance = "equal",
                                        n_starts = 3, seed = 1))
  named <- occasion_fit(data, "varying")
  expect_identical(coef(omitted), coef(named))
  expect_identical(vcov(omitted), vcov(named))
  expect_identical(get_results(omitted, "all"), get_results(named, "all"))
  expect_identical(omitted$spec$variance, "varying")
  expect_null(omitted$params$occasion_variance)
  expect_false("residual_variances" %in% names(get_results(omitted, "all")))
  expect_identical(length(coef(omitted)), omitted$n_parameters)
})

test_that("one class is a linear mixed model with a variance per occasion (nlme)", {
  skip_if_not_installed("nlme")
  data <- occasion_fixture(n = 150L, seed = 11L, drop = 0.15)
  fit <- mixture_regression(y ~ time + x, data, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1 + time,
                            variance = "occasion")
  data$occasion <- factor(data$time)
  reference <- nlme::lme(y ~ time + x, random = ~ 1 + time | id, data = data,
                         weights = nlme::varIdent(form = ~ 1 | occasion), method = "ML",
                         control = nlme::lmeControl(msMaxIter = 500, tolerance = 1e-10,
                                                    msTol = 1e-12, niterEM = 100))
  expect_equal(fit$log_likelihood, as.numeric(stats::logLik(reference)), tolerance = 1e-8)
  expect_identical(fit$n_parameters, as.integer(attr(stats::logLik(reference), "df")))
  coefficients <- get_results(fit, "coefficients")
  expect_equal(stats::setNames(coefficients$estimate, coefficients$term),
               nlme::fixef(reference), tolerance = 1e-5)
  ratios <- stats::coef(reference$modelStruct$varStruct, unconstrained = FALSE,
                        allCoef = TRUE)
  expected <- (reference$sigma * ratios[c("0", "1", "2", "4")])^2
  variances <- get_results(fit, "residual_variances")
  expect_equal(stats::setNames(variances$estimate, format(variances$time)),
               stats::setNames(unname(expected), c("0", "1", "2", "4")), tolerance = 1e-5)
  random <- subset(get_results(fit, "random"), parameter == "variance")
  expect_equal(random$estimate, unname(diag(as.matrix(nlme::getVarCov(reference)))),
               tolerance = 1e-5)
})

test_that("the parameter count adds one variance per occasion, or per occasion and class", {
  data <- occasion_fixture()
  shared <- occasion_fit(data, "occasion")
  by_class <- occasion_fit(data, "occasion_by_class")
  equal <- occasion_fit(data, "equal")
  # 4 class coefficients, 1 common, 3 random covariance entries, 1 logit.
  expect_identical(equal$n_parameters, 4L + 1L + 3L + 1L + 1L)
  expect_identical(shared$n_parameters, equal$n_parameters - 1L + 4L)
  expect_identical(by_class$n_parameters, equal$n_parameters - 1L + 8L)
  expect_identical(length(coef(shared)), shared$n_parameters)
  expect_identical(length(coef(by_class)), by_class$n_parameters)
  expect_identical(attr(logLik(by_class), "df"), by_class$n_parameters)
  fit_row <- get_results(shared, "fit")
  expect_equal(fit_row$bic, -2 * shared$log_likelihood + log(160) * shared$n_parameters)
  expect_identical(fit_row$residual_variance, "occasion")
  # Nested models: freeing the variances by occasion cannot lower the maximum.
  expect_gte(shared$log_likelihood, equal$log_likelihood - 1e-6)
  expect_gte(by_class$log_likelihood, shared$log_likelihood - 1e-6)
})

test_that("relabelling the occasions leaves the fit unchanged", {
  data <- occasion_fixture()
  # The same occasions under other, unordered labels.
  data$code <- c(7, 3, 11, 5)[match(data$time, c(0, 1, 2, 4))]
  by_time <- occasion_fit(data, "occasion")
  by_code <- occasion_fit(data, "occasion", residual_time = "code")
  expect_equal(by_code$log_likelihood, by_time$log_likelihood, tolerance = 1e-9)
  expect_equal(coef(by_code)[startsWith(names(coef(by_code)), "coefficient.")],
               coef(by_time)[startsWith(names(coef(by_time)), "coefficient.")],
               tolerance = 1e-6)
  codes <- get_results(by_code, "residual_variances")
  times <- get_results(by_time, "residual_variances")
  expect_equal(codes$estimate[match(c(7, 3, 11, 5), codes$code)], times$estimate,
               tolerance = 1e-6)
})

test_that("the analytic scores are the gradient of the log likelihood", {
  skip_if_not_installed("numDeriv")
  data <- occasion_fixture(n = 60L)
  fit <- occasion_fit(data, "occasion_by_class", vcov_type = "none")
  view <- .growth_standard_view(fit)
  # Away from the maximum, where the score is not zero.
  theta <- .growth_pack(view$spec, view$params) + 0.05
  value <- function(v) {
    .growth_expectation(view$spec, view$stats,
                        .growth_unpack(view$spec, v, view$params))$log_likelihood
  }
  scores <- colSums(.growth_scores(view$spec, view$stats,
                                   .growth_unpack(view$spec, theta, view$params)))
  expect_equal(unname(scores), numDeriv::grad(value, theta), tolerance = 1e-6)
})

test_that("the residual variances are a table, one row per occasion (and class)", {
  data <- occasion_fixture()
  shared <- occasion_fit(data, "occasion")
  by_class <- occasion_fit(data, "occasion_by_class")
  table <- get_results(shared, "residual_variances")
  expect_s3_class(table, "data.frame")
  expect_identical(nrow(table), 4L)
  expect_identical(table$class, rep("all", 4L))
  expect_equal(table$time, c(0, 1, 2, 4))
  expect_identical(table$n_observations,
                   as.integer(tabulate(match(data$time, c(0, 1, 2, 4)), 4L)))
  expect_true(all(table$conf_low < table$estimate & table$estimate < table$conf_high))
  expect_true(all(table$std_error > 0))
  expect_identical(nrow(get_results(by_class, "residual_variances")), 8L)
  expect_identical(unique(get_results(by_class, "residual_variances")$class),
                   c("class_1", "class_2"))
  # No single residual SD per class.
  expect_true(all(is.na(get_results(shared, "classes")$residual_sd)))
  expect_true("residual_variances" %in% names(get_results(shared, "all")))
  expect_true("residual_variances" %in% names(summary(shared)))
  expect_output(print(shared), "residual variance by occasion of `time` \\(4\\)")
  expect_output(print(table), "Residual variances by occasion")
  # Exact from the parameters, and the Wald table of parameter_inference().
  expect_equal(table$estimate, shared$params$occasion_variance[, 1L])
  inference <- parameter_inference(shared)
  residual <- subset(inference, block == "residual_sd")
  expect_identical(residual$term, sprintf("time=%s", c(0, 1, 2, 4)))
  expect_equal(residual$estimate^2, table$estimate)
})

test_that("predict(), simulate() and the three-step verbs work with occasion variances", {
  data <- occasion_fixture()
  fit <- occasion_fit(data, "occasion")
  posterior <- predict(fit, newdata = data, type = "posterior")
  fitted <- get_results(fit, "assignments")
  expect_equal(posterior$posterior_class_1, fitted$posterior_class_1, tolerance = 1e-8)
  own <- predict(fit, newdata = data, type = "conditional")
  expect_equal(own$fitted, predict(fit, type = "conditional")$fitted, tolerance = 1e-8)
  draws <- simulate(fit, nsim = 2, seed = 3)
  expect_identical(dim(draws), c(nrow(data), 2L))
  expect_true(all(is.finite(as.matrix(draws))))
  expect_identical(simulate(fit, nsim = 2, seed = 3), draws)
  # A person-level covariate outside the model.
  stepped <- quietly(r3step(fit, data, "z"))
  expect_s3_class(as.data.frame(stepped), "data.frame")
  expect_true(nrow(as.data.frame(stepped)) > 0L)
})

test_that("an occasion the fit does not have is refused in newdata", {
  data <- occasion_fixture()
  fit <- occasion_fit(data, "occasion")
  expect_error(predict(fit, newdata = transform(data, time = time + 0.5), type = "posterior"),
               class = "latents_bad_data")
})

test_that("occasion variances are refused where they are not defined", {
  data <- occasion_fixture()
  growth <- function(...) {
    mixture_regression(y ~ time, data, n_classes = 2, id = "id", class_level = "group",
                       n_starts = 1, seed = 1, ...)
  }
  # Not a growth mixture.
  expect_error(growth(variance = "occasion"), class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, variance = "occasion"),
               class = "latents_bad_argument")
  # Not combined with a residual process.
  expect_error(growth(random = "intercept", variance = "occasion",
                      residual_correlation = "ar"), class = "latents_bad_argument")
  # A time that is not numeric, or not a column.
  data$label <- as.character(data$time)
  expect_error(growth(random = "intercept", variance = "occasion", residual_time = "label"),
               class = "latents_bad_argument")
  expect_error(growth(random = "intercept", variance = "occasion", residual_time = "absent"),
               class = "latents_bad_argument")
  # A continuous time: almost every value seen on one person.
  data$jittered <- data$time + stats::runif(nrow(data), 0, 0.5)
  expect_error(growth(random = "intercept", variance = "occasion",
                      residual_time = "jittered"), class = "latents_bad_data")
  # Two occasions cannot separate a random intercept and slope from two
  # occasion variances.
  two <- subset(data, time <= 1)
  expect_error(mixture_regression(y ~ time, two, n_classes = 2, id = "id",
                                  class_level = "group", random = ~ 1 + time,
                                  variance = "occasion", n_starts = 1, seed = 1),
               class = "latents_not_identified")
})
