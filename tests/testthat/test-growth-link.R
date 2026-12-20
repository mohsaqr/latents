# Growth mixtures of a transformed outcome:
# mixture_regression(random =, link = "beta" | "splines") (R/growth-link.R).
# The comparison with lcmm is tests/equivalence/test-growth-link.R.

skip_on_cran()

# A curvilinear outcome with a ceiling: two classes of linear latent
# trajectories with a random intercept, seen through a concave transformation.
link_fixture <- function(n = 120L, seed = 20261220L) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  times <- 0:4
  class <- rep(1:2, length.out = n)
  out <- data.frame(id = rep(seq_len(n), each = length(times)), time = rep(times, n))
  out$class <- class[out$id]
  latent <- c(0.5, 2.5)[out$class] + c(0.6, -0.3)[out$class] * out$time +
    stats::rnorm(n, 0, 0.6)[out$id] + stats::rnorm(nrow(out), 0, 0.5)
  out$y <- 30 * stats::pbeta(stats::plogis(latent - 1.5), 2.5, 0.8)
  out
}

link_model <- function(data, link, n_classes = 2, ...) {
  mixture_regression(y ~ time, data, n_classes = n_classes, id = "id",
                     class_level = "group", random = ~ 1, variance = "equal",
                     random_covariance = "equal", n_starts = 2, seed = 1,
                     link = link, ...)
}

test_that("the link names are read as lcmm writes them", {
  expect_null(.glink_parse(c("logit", "probit", "beta", "splines"), FALSE))
  expect_null(.glink_parse("probit", TRUE))
  expect_identical(.glink_parse("beta", TRUE)$type, "beta")
  expect_identical(.glink_parse("splines", TRUE)[c("n_knots", "placement")],
                   list(n_knots = 5L, placement = "equi"))
  expect_identical(.glink_parse("4-quant-splines", TRUE)[c("n_knots", "placement")],
                   list(n_knots = 4L, placement = "quant"))
  expect_error(.glink_parse("1-equi-splines", TRUE), class = "latents_bad_argument")
})

test_that("a transformation is refused where the model does not define it", {
  data <- link_fixture(40L)
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, link = "beta"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                  class_level = "group", random = ~ 1,
                                  family = "poisson", link = "splines"),
               class = "latents_bad_argument")
  expect_error(link_model(data, "splines", residual_correlation = "ar"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                                  class_level = "group", random = ~ 1 + time,
                                  variance = "occasion", link = "5-quant-splines"),
               class = "latents_bad_argument")
  # An unknown link is still named with the links there are.
  expect_error(link_model(data, "cubic"), class = "latents_bad_argument")
  # A constant outcome has no transformation.
  flat <- transform(data, y = 1)
  expect_error(link_model(flat, "beta"), class = "latents_bad_data")
  # Quantile knots that coincide: half the values are the same.
  tied <- transform(data, y = ifelse(y > stats::median(y), stats::median(y), y))
  expect_error(link_model(tied, "6-quant-splines"), class = "latents_bad_data")
})

test_that("the spline basis is the integrated quadratic M-splines", {
  link <- .glink_basis(.glink_parse("5-equi-splines", TRUE), c(0, 3, 7, 10))
  expect_equal(link$knots, c(0, 2.5, 5, 7.5, 10))
  grid <- seq(0, 10, length.out = 201L)
  designs <- .glink_designs(link, grid)
  expect_identical(dim(designs$value), c(201L, 6L))
  # Each I-spline rises from 0 to 1, and its slope integrates to it.
  expect_equal(designs$value[1L, ], rep(0, 6))
  expect_equal(designs$value[201L, ], rep(1, 6))
  expect_true(all(apply(designs$value, 2L, diff) >= -1e-12))
  trapezoid <- apply(designs$slope, 2L, function(m) {
    sum((m[-1L] + m[-201L]) / 2) * (grid[[2L]] - grid[[1L]])
  })
  expect_equal(trapezoid, rep(1, 6), tolerance = 1e-3)
  # A quadratic M-spline by hand: the first is 3 (1 - y / 2.5)^2 / 2.5 on the
  # first interval and zero after it.
  first <- ifelse(grid <= 2.5, 3 * (1 - grid / 2.5)^2 / 2.5, 0)
  expect_equal(designs$slope[, 1L], first, tolerance = 1e-12)
})

test_that("the starting transformation is linear and the derivatives are right", {
  y <- c(2, 3, 5, 8, 9.5, 11)
  invisible(lapply(c("beta", "5-equi-splines", "4-quant-splines"), function(name) {
    link <- .glink_basis(.glink_parse(name, TRUE), y)
    start <- .glink_linear_start(link)
    at <- .glink_transform(link, start, y)
    if (identical(link$type, "splines")) {
      expect_equal(at$value, (y - 2) / 9, tolerance = 1e-12)
      expect_equal(at$slope, rep(1 / 9, 6), tolerance = 1e-12)
    } else {
      expect_equal(at$value, (y - link$lower) / (link$upper - link$lower))
    }
    eta <- start + seq(-0.4, 0.5, length.out = length(start))
    at <- .glink_transform(link, eta, y)
    numeric_slope <- (.glink_transform(link, eta, pmin(y + 1e-6, 11))$value -
                        .glink_transform(link, eta, pmax(y - 1e-6, 2))$value) /
      (pmin(y + 1e-6, 11) - pmax(y - 1e-6, 2))
    expect_equal(at$slope, numeric_slope, tolerance = 1e-5)
    by_parameter <- function(field) {
      vapply(seq_along(eta), function(p) {
        up <- replace(eta, p, eta[[p]] + 1e-6)
        down <- replace(eta, p, eta[[p]] - 1e-6)
        (field(.glink_transform(link, up, y)) - field(.glink_transform(link, down, y))) / 2e-6
      }, numeric(length(y)))
    }
    expect_equal(unname(at$d_value), unname(by_parameter(function(t) t$value)),
                 tolerance = 1e-6)
    expect_equal(unname(at$d_log_slope), unname(by_parameter(function(t) log(t$slope))),
                 tolerance = 1e-6)
    # The inverse returns the outcome.
    link$eta <- eta
    expect_equal(.glink_inverse(link, at$value), y, tolerance = 1e-8)
  }))
})

test_that("the likelihood is the transformed growth mixture's times the Jacobian", {
  data <- link_fixture()
  invisible(lapply(c("beta", "splines"), function(name) {
    fit <- link_model(data, name)
    expect_s3_class(fit, c("latents_growth_link", "latents_growth_mixture"),
                    exact = TRUE)
    expect_true(fit$converged)
    link <- fit$link
    at <- .glink_transform(link, link$eta, data$y)
    # Invariant: the transformation runs from 0 to 1 and rises.
    expect_true(all(at$value >= 0 & at$value <= 1) && all(at$slope > 0))
    expect_equal(fit$spec$y, at$value)
    # An independent likelihood: each person's marginal normal density of the
    # transformed outcome, written densely, plus the log Jacobian.
    params <- fit$params
    dense <- sum(vapply(split(seq_len(nrow(data)), data$id), function(rows) {
      prior <- exp(.mixture_log_softmax(matrix(1, 1L, 1L), params$gamma))
      densities <- vapply(seq_len(2L), function(k) {
        v <- params$random_covariance[[1L]][1L, 1L] + diag(params$sigma2[k], length(rows))
        mu <- params$beta[1L, k] + params$beta[2L, k] * data$time[rows]
        upper <- chol(v)
        r <- backsolve(upper, at$value[rows] - mu, transpose = TRUE)
        -0.5 * (length(rows) * log(2 * pi) + 2 * sum(log(diag(upper))) + sum(r^2))
      }, numeric(1))
      log(sum(prior * exp(densities)))
    }, numeric(1))) + sum(log(at$slope))
    expect_equal(fit$log_likelihood, dense, tolerance = 1e-9)
    expect_equal(as.numeric(logLik(fit)), dense, tolerance = 1e-9)
    expect_identical(attr(logLik(fit), "df"),
                     .growth_count_parameters(fit$spec) + link$n_parameters)
    # A transformation cannot fit worse than the linear one it starts from.
    expect_gte(fit$log_likelihood, link$linear_log_likelihood)
    # The total score is zero at the estimates and equals numerical
    # derivatives of the likelihood away from them.
    core <- .glink_core(fit)
    problem <- .glink_problem(core, fit$params)
    theta <- c(.growth_pack(fit$spec, fit$params), link$eta)
    free <- !problem$held(theta)
    expect_lt(max(abs(colSums(problem$scores(theta))[free])), 1e-3)
    moved <- theta + seq(-0.05, 0.05, length.out = length(theta))
    numeric_gradient <- vapply(seq_along(moved), function(p) {
      (problem$value(replace(moved, p, moved[[p]] + 1e-6)) -
         problem$value(replace(moved, p, moved[[p]] - 1e-6))) / 2e-6
    }, numeric(1))
    expect_equal(unname(colSums(problem$scores(moved))), numeric_gradient,
                 tolerance = 1e-5)
  }))
})

test_that("the linear transformation gives the linear growth mixture", {
  data <- link_fixture()
  linear <- mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                               class_level = "group", random = ~ 1, variance = "equal",
                               random_covariance = "equal", n_starts = 2, seed = 1)
  fit <- link_model(data, "splines", vcov_type = "none")
  # The likelihood of the outcome under the linear transformation the search
  # starts from is the released linear fit's.
  expect_equal(fit$link$linear_log_likelihood, linear$log_likelihood, tolerance = 1e-6)
})

test_that("tables, inference, prediction and simulation follow the transformation", {
  data <- link_fixture()
  fit <- link_model(data, "splines")
  table <- get_results(fit, "link")
  expect_named(table, c("outcome", "estimate", "std_error", "conf_low", "conf_high"))
  expect_equal(range(table$estimate), c(0, 1))
  expect_false(is.unsorted(table$estimate))
  expect_true(all(is.finite(table$std_error)))
  expect_true("link" %in% names(get_results(fit, "all")))
  # The growth parameters' covariance carries the link: larger than with the
  # transformation taken as known.
  known <- fit
  known$link <- NULL
  known$inference <- NULL
  conditional <- .growth_inference(known, "observed")
  joint <- vcov(fit)
  expect_identical(dimnames(joint), dimnames(conditional$vcov))
  expect_true(all(diag(joint) >= diag(conditional$vcov) * (1 - 1e-6)))
  expect_true(all(is.finite(sqrt(diag(vcov(fit, type = "robust"))))))
  expect_output(print(fit), "Outcome transformed: I-splines on 5 knots")
  # New persons are classified through the fitted transformation.
  posterior <- predict(fit, newdata = data, type = "posterior")
  expect_equal(posterior, get_results(fit, "assignments") |> as.data.frame(),
               tolerance = 1e-8, ignore_attr = TRUE)
  outside <- transform(data, y = y + 100)
  expect_error(predict(fit, newdata = outside, type = "posterior"),
               class = "latents_bad_data")
  # Simulated outcomes are on the outcome's scale, within its range.
  drawn <- simulate(fit, nsim = 2, seed = 3)
  expect_identical(dim(drawn), c(nrow(data), 2L))
  expect_true(all(drawn >= min(data$y) & drawn <= max(data$y)))
  expect_identical(drawn, simulate(fit, nsim = 2, seed = 3))
  # Without a link nothing changed: no link table.
  expect_false("link" %in% .growth_tables(known))
})

test_that("the generating transformation and classes are recovered", {
  data <- link_fixture(n = 300L, seed = 7L)
  fit <- link_model(data, "5-quant-splines", vcov_type = "none")
  # The outcome was 30 pbeta(plogis(latent - 1.5), 2.5, 0.8): its inverse is
  # linear in the estimated transformation.
  table <- get_results(fit, "link")
  inner <- subset(table, outcome > 1 & outcome < 29)
  latent <- stats::qlogis(stats::qbeta(inner$outcome / 30, 2.5, 0.8))
  expect_gt(stats::cor(latent, inner$estimate), 0.995)
  assigned <- get_results(fit, "assignments")
  truth <- data$class[match(assigned$id, data$id)]
  agreement <- mean(assigned$class == paste0("class_", truth))
  expect_gt(max(agreement, 1 - agreement), 0.9)
})

test_that("a transformed fit compares with the linear fit; cross-validation is refused", {
  data <- link_fixture()
  linear <- mixture_regression(y ~ time, data, n_classes = 2, id = "id",
                               class_level = "group", random = ~ 1, variance = "equal",
                               random_covariance = "equal", n_starts = 2, seed = 1,
                               vcov_type = "none")
  fit <- link_model(data, "beta", vcov_type = "none")
  # The same outcome: the criteria are on one scale.
  comparison <- as.data.frame(compare_models(linear = linear, beta = fit))
  expect_identical(nrow(comparison), 2L)
  expect_error(.mixture_holdout_scores(fit, data), class = "latents_bad_argument")
})
