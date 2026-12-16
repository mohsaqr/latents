# Mixture regression with several outcomes (REG-07) and parallel-process /
# multi-trajectory mixtures (GRO-14): mixture_regression(list(...)).

skip_on_cran()

mvr_rows <- function(seed = 11, n = 400) {
  withr::with_seed(seed, {
    class <- sample(1:2, n, TRUE, c(0.6, 0.4))
    x <- stats::rnorm(n)
    data.frame(
      x = x,
      y = ifelse(class == 1L, 1 + 0.5 * x, -1 - 0.5 * x) + stats::rnorm(n, sd = 0.7),
      z = ifelse(class == 1L, 0.3 * x, 2 + 0.8 * x) + stats::rnorm(n, sd = 0.9),
      count = stats::rpois(n, exp(ifelse(class == 1L, 0.2 + 0.3 * x, 1.2 - 0.2 * x))),
      binary = stats::rbinom(n, 1, stats::plogis(ifelse(class == 1L, -1 + x, 1 - 0.5 * x))))
  })
}

mvr_panel <- function(seed = 12, persons = 150, occasions = 4) {
  withr::with_seed(seed, {
    class <- sample(1:2, persons, TRUE, c(0.55, 0.45))
    rows <- lapply(seq_len(persons), function(i) {
      time <- seq_len(occasions) - 1
      first <- class[[i]] == 1L
      effect <- stats::rnorm(3, sd = c(0.7, 0.3, 0.6))
      data.frame(
        id = i, time = time,
        a = (if (first) 2 + 0.6 * time else 4 - 0.4 * time) + effect[1] + effect[2] * time +
          stats::rnorm(occasions, sd = 0.5),
        b = (if (first) 1 + 0.1 * time else -1 + 0.7 * time) + effect[3] +
          stats::rnorm(occasions, sd = 0.6),
        count = stats::rpois(occasions, exp(if (first) 0.1 + 0.2 * time else 1 - 0.2 * time)))
    })
    do.call(rbind, rows)
  })
}

mvr_mixed <- function(data = mvr_rows(), ...) {
  mixture_regression(list(y ~ x, count ~ x, binary ~ x), data, n_classes = 2,
                     family = c("gaussian", "poisson", "binomial"), n_starts = 3, seed = 1,
                     ...)
}

# Log-sum-exp over the columns, written without the package.
mvr_log_sum <- function(joint) {
  top <- apply(joint, 1L, max)
  top + log(rowSums(exp(joint - top)))
}

test_that("the joint log likelihood is the product of the outcomes' densities", {
  data <- mvr_rows()
  fit <- mvr_mixed(data)
  estimates <- coef(fit)
  joint <- vapply(1:2, function(k) {
    at <- function(outcome, term) {
      estimates[[sprintf("%s.coefficient.class_%d.%s", outcome, k, term)]]
    }
    eta <- function(outcome) at(outcome, "(Intercept)") + at(outcome, "x") * data$x
    prior <- if (k == 1L) 0 else estimates[["membership.class_2.(Intercept)"]]
    prior - log1p(exp(estimates[["membership.class_2.(Intercept)"]])) +
      stats::dnorm(data$y, eta("y"), exp(estimates[[sprintf("y.log_sigma.class_%d", k)]]),
                   log = TRUE) +
      stats::dpois(data$count, exp(eta("count")), log = TRUE) +
      stats::dbinom(data$binary, 1, stats::plogis(eta("binary")), log = TRUE)
  }, numeric(nrow(data)))
  expect_equal(as.numeric(logLik(fit)), sum(mvr_log_sum(joint)), tolerance = 1e-10)
  expect_identical(attr(logLik(fit), "df"), 15L)
  expect_identical(nobs(fit), 400L)
})

test_that("one class is the outcomes' separate regressions", {
  data <- mvr_rows()
  fit <- mixture_regression(list(y ~ x, count ~ x, binary ~ x), data, n_classes = 1,
                            family = c("gaussian", "poisson", "binomial"), tol = 1e-12)
  normal <- stats::lm(y ~ x, data)
  poisson <- stats::glm(count ~ x, stats::poisson(), data)
  logit <- stats::glm(binary ~ x, stats::binomial(), data)
  expect_equal(as.numeric(logLik(fit)),
               as.numeric(logLik(normal)) + as.numeric(logLik(poisson)) +
                 as.numeric(logLik(logit)), tolerance = 1e-9)
  table <- as.data.frame(fit)
  expect_equal(table$estimate, unname(c(coef(normal), coef(poisson), coef(logit))),
               tolerance = 1e-6)
  expect_equal(subset(table, outcome != "y")$std_error,
               unname(c(sqrt(diag(vcov(poisson))), sqrt(diag(vcov(logit))))),
               tolerance = 1e-5)
})

test_that("one class with a residual covariance is the multivariate regression", {
  data <- mvr_rows()
  fit <- mixture_regression(list(y ~ x, z ~ x), data, n_classes = 1,
                            residual_covariance = "equal", tol = 1e-12)
  # Seemingly unrelated regressions with one design are least squares, and
  # the maximum-likelihood covariance is the residual cross-product over n.
  least_squares <- stats::lm(cbind(y, z) ~ x, data)
  covariance <- crossprod(stats::residuals(least_squares)) / nrow(data)
  expect_equal(as.data.frame(fit)$estimate, as.vector(coef(least_squares)),
               tolerance = 1e-6)
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_equal(subset(residual, parameter == "sd")$estimate, sqrt(diag(covariance)),
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(subset(residual, parameter == "covariance")$estimate, covariance[2, 1],
               tolerance = 1e-6)
  expect_equal(subset(residual, parameter == "correlation")$estimate,
               stats::cov2cor(covariance)[2, 1], tolerance = 1e-6)
  n <- nrow(data)
  expect_equal(as.numeric(logLik(fit)),
               -0.5 * n * (2 * log(2 * pi) + as.numeric(determinant(covariance)$modulus) + 2),
               tolerance = 1e-9)
})

test_that("the Gaussian block's density is the multivariate normal density of each person", {
  panel <- mvr_panel(persons = 40)
  panel$b[c(3, 17, 80)] <- NA
  expect_warning(
    fit <- mixture_regression(list(a ~ time, b ~ time), panel, n_classes = 2, id = "id",
                              class_level = "group",
                              random = list(a = ~ 1 + time, b = ~ 1),
                              random_cross_covariance = TRUE,
                              residual_covariance = "equal", missing = "omit",
                              n_starts = 1, seed = 1, vcov_type = "none"),
    class = "latents_rows_dropped")
  params <- fit$params
  ids <- sort(unique(panel$id))
  joint <- vapply(1:2, function(k) {
    g <- params$block$g[[k]]
    sigma <- params$block$sigma[[k]]
    prior <- .mixture_log_softmax(matrix(1, 1, 1), params$gamma)[1L, k]
    vapply(ids, function(id) {
      rows <- panel[panel$id == id, ]
      has_b <- !is.na(rows$b)
      y <- c(rows$a, rows$b[has_b])
      time <- c(rows$time, rows$time[has_b])
      is_b <- rep(c(FALSE, TRUE), c(nrow(rows), sum(has_b)))
      beta_a <- params$outcomes$a$beta[, k]
      beta_b <- params$outcomes$b$beta[, k]
      mean <- ifelse(is_b, beta_b[[1L]] + beta_b[[2L]] * time,
                     beta_a[[1L]] + beta_a[[2L]] * time)
      design <- cbind(!is_b, (!is_b) * time, is_b) * 1
      member <- 1L + is_b
      same <- outer(time, time, "==")
      covariance <- design %*% g %*% t(design) + sigma[member, member] * same
      prior - 0.5 * (length(y) * log(2 * pi) +
                       as.numeric(determinant(covariance)$modulus) +
                       drop(crossprod(y - mean, solve(covariance, y - mean))))
    }, numeric(1))
  }, numeric(length(ids)))
  expect_equal(as.numeric(logLik(fit)), sum(mvr_log_sum(joint)), tolerance = 1e-10)
})

test_that("the analytic scores are the derivatives of the log likelihood", {
  panel <- mvr_panel(persons = 60)
  fit <- mixture_regression(list(a ~ time, b ~ time, count ~ time), panel, n_classes = 2,
                            family = c("gaussian", "gaussian", "poisson"), id = "id",
                            class_level = "group", random = list(a = ~ 1 + time, b = ~ 1),
                            random_cross_covariance = TRUE, residual_covariance = "varying",
                            n_starts = 1, seed = 1, vcov_type = "none")
  spec <- fit$spec
  point <- coef(fit) + 0.02
  value <- function(theta) {
    .mvr_expectation(spec, .mvr_unpack(spec, theta, fit$params))$log_likelihood
  }
  params <- .mvr_unpack(spec, point, fit$params)
  analytic <- colSums(.mvr_unit_scores(spec, params, .mvr_expectation(spec, params, TRUE)))
  numeric <- vapply(seq_along(point), function(j) {
    step <- replace(numeric(length(point)), j, 1e-5)
    (value(point + step) - value(point - step)) / 2e-5
  }, numeric(1))
  expect_equal(unname(analytic), numeric, tolerance = 1e-6)
  # The packed vector and the parameter list are one another's inverse.
  expect_equal(.mvr_pack(spec, params), point)
})

test_that("the fit does not depend on the order of outcomes, rows or the outcome's units", {
  data <- mvr_rows()
  fit <- mvr_mixed(data)
  reordered <- mixture_regression(list(binary ~ x, y ~ x, count ~ x), data, n_classes = 2,
                                  family = c("binomial", "gaussian", "poisson"),
                                  n_starts = 3, seed = 1)
  expect_equal(as.numeric(logLik(reordered)), as.numeric(logLik(fit)), tolerance = 1e-8)
  shuffled <- mvr_mixed(data[withr::with_seed(3, sample(nrow(data))), ])
  expect_equal(as.numeric(logLik(shuffled)), as.numeric(logLik(fit)), tolerance = 1e-8)
  scaled <- mvr_mixed(transform(data, y = 10 * y))
  expect_equal(as.numeric(logLik(scaled)), as.numeric(logLik(fit)) - nrow(data) * log(10),
               tolerance = 1e-8)
  expect_equal(subset(as.data.frame(scaled), outcome == "y")$estimate,
               10 * subset(as.data.frame(fit), outcome == "y")$estimate, tolerance = 1e-5)
  # Classes are numbered by decreasing size.
  expect_identical(order(-as.data.frame(get_results(fit, "classes"))$share), 1:2)
})

test_that("a row without an outcome is left out of that outcome only", {
  data <- mvr_rows()
  data$count[1:50] <- NA
  expect_error(mvr_mixed(data), class = "latents_missing_data")
  expect_warning(fit <- mvr_mixed(data, missing = "omit"), class = "latents_rows_dropped")
  expect_identical(nobs(fit), 400L)
  expect_identical(as.data.frame(get_results(fit, "fit"))$n_observations, 1150L)
  # The count's coefficients are those of the rows that have it, under the
  # posteriors of every row.
  estimates <- coef(fit)
  joint <- vapply(1:2, function(k) {
    at <- function(outcome, term) {
      estimates[[sprintf("%s.coefficient.class_%d.%s", outcome, k, term)]]
    }
    eta <- function(outcome) at(outcome, "(Intercept)") + at(outcome, "x") * data$x
    count <- stats::dpois(data$count, exp(eta("count")), log = TRUE)
    (if (k == 1L) 0 else estimates[["membership.class_2.(Intercept)"]]) -
      log1p(exp(estimates[["membership.class_2.(Intercept)"]])) +
      stats::dnorm(data$y, eta("y"), exp(estimates[[sprintf("y.log_sigma.class_%d", k)]]),
                   log = TRUE) + ifelse(is.na(count), 0, count) +
      stats::dbinom(data$binary, 1, stats::plogis(eta("binary")), log = TRUE)
  }, numeric(nrow(data)))
  expect_equal(as.numeric(logLik(fit)), sum(mvr_log_sum(joint)), tolerance = 1e-10)
})

test_that("class-invariant coefficients, membership covariates and other families fit", {
  data <- mvr_rows()
  data$w <- withr::with_seed(5, stats::rnorm(nrow(data)))
  data$grade <- cut(data$z, c(-Inf, 0, 1.5, Inf), labels = c("low", "mid", "high"),
                    ordered_result = TRUE)
  fit <- mixture_regression(list(y ~ x, count ~ x, grade ~ x), data, n_classes = 2,
                            family = c("gaussian", "negative_binomial", "ordinal"),
                            common = list(count = ~ x), membership = ~ w,
                            variance = "equal", n_starts = 3, seed = 1)
  table <- as.data.frame(fit)
  expect_identical(unique(table$outcome), c("y", "count", "grade"))
  expect_identical(subset(table, outcome == "count" & term == "x")$class, "common")
  expect_true(all(c("threshold:low|mid", "threshold:mid|high") %in% table$term))
  expect_false(anyNA(subset(table, family != "negative_binomial")$std_error))
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_identical(residual$parameter, c("sd", "dispersion"))
  expect_identical(residual$class, c("all", "all"))
  membership <- as.data.frame(get_results(fit, "membership"))
  expect_identical(membership$term, c("(Intercept)", "w"))
  # One family of tests over the slopes of every outcome.
  slopes <- !is.na(table$p_adjusted)
  expect_equal(table$p_adjusted[slopes], stats::p.adjust(table$p_value[slopes], "BH"))
})

test_that("every table, the methods and the plots of a multi-trajectory fit", {
  skip_if_not_installed("ggplot2")
  panel <- mvr_panel()
  fit <- mixture_regression(list(maths = a ~ time, reading = b ~ time, count ~ time), panel,
                            n_classes = 2, family = c("gaussian", "gaussian", "poisson"),
                            id = "id", class_level = "group",
                            random = list(maths = ~ 1 + time, reading = "intercept"),
                            random_covariance = "equal", n_starts = 2, seed = 1)
  expect_s3_class(fit, "latents_multivariate_regression")
  tables <- get_results(fit, "all")
  expect_identical(names(tables), c("coefficients", "classes", "residual", "random",
                                    "membership", "fit", "assignments", "trajectories",
                                    "starts"))
  expect_true(all(vapply(tables, is.data.frame, logical(1))))
  random <- as.data.frame(tables$random)
  # No covariance between the processes unless it is asked for.
  expect_true(all(random$outcome == random$with_outcome))
  expect_identical(sum(random$parameter == "variance"), 3L)
  expect_identical(nrow(tables$assignments), 150L)
  expect_identical(names(tables$assignments)[1:3], c("id", "class", "posterior"))
  trajectories <- as.data.frame(tables$trajectories)
  expect_identical(unique(trajectories$outcome), c("maths", "reading", "count"))
  expect_equal(subset(trajectories, outcome == "count")$response,
               exp(subset(trajectories, outcome == "count")$linear_predictor))
  expect_identical(dim(vcov(fit)), rep(length(coef(fit)), 2L))
  expect_identical(rownames(confint(fit)), names(coef(fit)))
  expect_named(summary(fit), c("fit", "classes", "coefficients", "residual", "random",
                               "membership"))
  expect_output(print(fit), "Mixture regression with 3 outcomes: 2 classes")
  expect_output(print(summary(fit)), "Random effects")
  expect_s3_class(plot(fit), "ggplot")
  expect_s3_class(plot_trajectories(fit), "ggplot")
  expect_s3_class(plot_coefficients(fit), "ggplot")
  expect_error(plot_individuals(fit), class = "latents_nothing_to_plot")
  expect_identical(as.data.frame(get_results(fit, "coefficients", vcov_type = "robust"))$estimate,
                   as.data.frame(fit)$estimate)
  expect_error(get_results(fit, "inflation"), class = "latents_bad_argument")
  expect_error(get_results(fit, "trajectories", time = "x"), class = "latents_bad_argument")
})

test_that("a seed gives the same fit and leaves the caller's random numbers alone", {
  data <- mvr_rows()
  set.seed(99)
  before <- .Random.seed
  first <- mvr_mixed(data)
  expect_identical(.Random.seed, before)
  expect_identical(coef(mvr_mixed(data)), coef(first))
})

test_that("a random effect without variance is a boundary estimate, reported as one", {
  expect_warning(
    fit <- mixture_regression(list(score ~ week, questions ~ week), study_hours,
                              n_classes = 2, family = c("gaussian", "poisson"),
                              id = "student", class_level = "group",
                              random = list(score = "intercept"), n_starts = 1, seed = 1),
    class = "latents_random_boundary")
  random <- as.data.frame(get_results(fit, "random"))
  expect_true(any(random$boundary))
  expect_true(all(is.na(random$std_error[random$boundary])))
  expect_true(as.data.frame(get_results(fit, "fit"))$boundary)
})

test_that("what the joint model does not cover is refused by class", {
  data <- mvr_rows()
  data$id <- rep(seq_len(100), each = 4L)
  data$weight <- 1
  formulas <- list(y ~ x, count ~ x)
  families <- c("gaussian", "poisson")
  refused <- function(..., class = "latents_bad_argument") {
    expect_error(mixture_regression(formulas, data, n_classes = 2, family = families, ...),
                 class = class)
  }
  refused(weights = "weight", class = "latents_unsupported_weights")
  refused(n_group_classes = 2, id = "id")
  refused(known_class = "binary", id = "id", class_level = "group")
  refused(constraints = data.frame(class = 1, term = "x", value = 0))
  refused(residual_correlation = "ar")
  refused(defaults = "mplus")
  refused(random = "intercept")
  refused(random = list(count = "intercept"), id = "id", class_level = "group")
  refused(random_covariance = "proportional", random = list(y = "intercept"), id = "id",
          class_level = "group")
  refused(random_cross_covariance = TRUE)
  refused(residual_covariance = "equal")
  refused(class_level = "group")
  refused(variance = "occasion")
  refused(common = list(nothing = ~ x))
  expect_error(mixture_regression(formulas, data, n_classes = 2, family = "gaussian",
                                  membership = ~ 0 + x), class = "latents_bad_argument")
  expect_error(mixture_regression(formulas, data, n_classes = 2,
                                  family = c("gaussian", "poisson", "binomial")),
               class = "latents_bad_argument")
  expect_error(mixture_regression(list(y ~ x), data, n_classes = 2),
               class = "latents_bad_argument")
  expect_error(mixture_regression(list(y ~ x, y ~ 1), data, n_classes = 2),
               class = "latents_bad_argument")
  expect_error(mixture_regression(list(y ~ x, z ~ x), data, n_classes = 2,
                                  residual_covariance = "equal", variance = "varying"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(list(y ~ x, absent ~ x), data, n_classes = 2),
               class = "latents_bad_data")
  expect_error(mixture_regression(list(y ~ x, z ~ x), data[1:2, ], n_classes = 2),
               class = "latents_bad_data")
  # The arguments of several outcomes mean nothing for one.
  expect_error(mixture_regression(y ~ x, data, n_classes = 2, residual_covariance = "equal"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x, data, n_classes = 2,
                                  random_cross_covariance = TRUE),
               class = "latents_bad_argument")
})

test_that("a call with one formula is unchanged by the new arguments", {
  one <- mixture_regression(score ~ hours, study_hours, n_classes = 2, n_starts = 2, seed = 1)
  expect_s3_class(one, "latents_mixture_regression")
  expect_identical(
    coef(mixture_regression(score ~ hours, study_hours, n_classes = 2, n_starts = 2,
                            seed = 1, residual_covariance = "none",
                            random_cross_covariance = FALSE)), coef(one))
})

# --- enumerate_regressions() over several outcomes ---

mvr_grid <- function(...) {
  quietly(enumerate_regressions(
    list(y ~ x, count ~ x), mvr_rows(), n_classes = 1:2,
    family = c("gaussian", "poisson"), n_starts = 3, seed = 1, ...))
}

test_that("enumerate_regressions() tabulates regressions with several outcomes", {
  grid <- mvr_grid()
  table <- as.data.frame(grid)
  expect_true(all(is.na(table$note)))
  k <- table$n_parameters
  expect_equal(table$bic, -2 * table$log_likelihood + log(400) * k)
  # A class per row: the rows are the units, not the 800 values.
  expect_equal(table$bic_rows, table$bic)
  # The data have two classes.
  expect_identical(which(table$best_bic), 2L)
  alone <- quietly(mixture_regression(
    list(y ~ x, count ~ x), mvr_rows(), n_classes = 1, family = c("gaussian", "poisson"),
    n_starts = 3, seed = 1))
  taken <- get_results(grid, "model", n_classes = 1)
  expect_s3_class(taken, "latents_multivariate_regression")
  expect_equal(coef(taken), coef(alone), tolerance = 1e-6)
  expect_identical(taken$inference$vcov_type, "observed")
  expect_equal(vcov(taken), vcov(alone), tolerance = 1e-5)
  expect_output(print(grid), "Lowest BIC")
})

test_that("a grid of several outcomes has its tree and classification quality", {
  skip_if_not_installed("ggplot2")
  grid <- mvr_grid()
  expect_gt(nrow(get_results(grid, "tree")), 0L)
  expect_s3_class(plot(grid), "ggplot")
  quality <- .latents_grid_quality_table(grid)
  classes <- get_results(get_results(grid, "model", n_classes = 2), "classes")
  expect_equal(quality$avepp_min[[2L]], min(classes$mean_posterior), tolerance = 1e-12)
})

test_that("persons' classes count persons in `bic` and data rows in `bic_rows`", {
  panel <- mvr_panel()
  # One outcome unobserved on some rows, both on others: 600 rows, 590 used.
  panel$a[1:30] <- NA
  panel$count[21:30] <- NA
  table <- as.data.frame(quietly(enumerate_regressions(
    list(a ~ time, count ~ time), panel, n_classes = 1:2, id = "id", class_level = "group",
    family = c("gaussian", "poisson"), missing = "omit", n_starts = 2, seed = 1),
    classes = c(.multilpa_expected_warnings, "latents_rows_dropped")))
  persons <- length(unique(panel$id[-(21:30)]))
  expect_equal(table$bic, -2 * table$log_likelihood + log(persons) * table$n_parameters)
  expect_equal(table$bic_rows, -2 * table$log_likelihood + log(590) * table$n_parameters)
})

test_that("the bootstrap test of several outcomes is refused before any fit", {
  local_mocked_bindings(.mixture_try_fit = function(...) stop("fitted"))
  expect_error(mvr_grid(bootstrap = 2), "several outcomes", class = "latents_bad_argument")
})
