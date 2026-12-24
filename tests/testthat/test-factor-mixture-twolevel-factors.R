# fmm(cluster =) with several factors of the person, direct effects and a
# rotation (R/factor-mixture-twolevel-factors.R).

wide_data <- function(n_clusters = 50, size = 8, seed = 4) withr::with_seed(seed, {
  n <- n_clusters * size
  cluster <- rep(seq_len(n_clusters), each = size)
  x <- stats::rnorm(n, 0.5)
  # The share of the second profile differs between the clusters.
  profile <- stats::rbinom(n, 1, stats::plogis(stats::rnorm(n_clusters, -0.4, 1.3))[cluster])
  eta <- matrix(stats::rnorm(n * 2), n, 2) %*% chol(matrix(c(1, 0.3, 0.3, 0.8), 2))
  loadings <- rbind(diag(2), c(0.8, 0.1), c(0.2, 0.9), c(0.6, 0.5), c(0.1, 0.7))
  level <- stats::rnorm(n_clusters, sd = 0.6)[cluster]
  y <- 2 * profile + eta %*% t(loadings) + outer(level, c(1, 0.8, 0.9, 1.1, 0.7, 1)) +
    matrix(stats::rnorm(n * 6, sd = 0.6), n, 6)
  y[, 3] <- y[, 3] + 0.5 * x
  y[, 5] <- y[, 5] + ifelse(profile == 1, 0.6, -0.2) * x
  stats::setNames(data.frame(paste0("s", cluster), x, y), c("school", "x", paste0("y", 1:6)))
})
wide_frame <- wide_data()
six <- paste0("y", 1:6)
effects <- list("y3 ~ x" = "equal", "y5 ~ x" = "varying")
wide_fit <- function(data = wide_frame, ...) {
  fmm(data, six, n_profiles = 2, n_factors = 2, cluster = "school", direct_effects = effects,
      n_starts = 2, seed = 1, ...)
}
plain <- wide_fit()
turned <- wide_fit(rotation = "geomin")

test_that("the scores are the derivative of the likelihood with several factors and direct effects", {
  terms <- .fms_parse_terms(effects, "direct_effects")
  school <- match(wide_frame$school, unique(wide_frame$school))
  check <- function(k, g, intercepts, factor_variances, unique_variances, n_factors, direct) {
    spec <- .ftl_spec(six, "gaussian", k, g, intercepts, factor_variances, unique_variances,
                      covariates = if (direct) list(direct = "x") else list(),
                      direct = if (direct) terms, n_factors = n_factors)
    values <- as.matrix(wide_frame[six])
    values[cbind(1:10, rep(1:2, 5))] <- NA
    data <- .ftl_data(values, school, spec,
                      if (direct) list(direct = as.matrix(wide_frame["x"])) else list())
    rules <- lapply(c(person = 21, factor = 21, logit = 11), .ftl_rule)
    theta <- withr::with_seed(5, .ftl_start(spec, data) + stats::rnorm(spec$n, sd = 0.1))
    exact <- colSums(.ftl_evaluate(spec, theta, data, rules, scores = TRUE)$scores)
    numeric <- vapply(seq_len(spec$n), \(j) {
      step <- replace(numeric(spec$n), j, 1e-5)
      (.ftl_evaluate(spec, theta + step, data, rules)$value -
         .ftl_evaluate(spec, theta - step, data, rules)$value) / 2e-5
    }, numeric(1))
    expect_equal(unname(exact), numeric, tolerance = 1e-6)
    # The reported estimates lead back to the search's.
    reported <- .ftl_report(spec, data, theta)$coefficients
    expect_equal(.ftl_unreport(spec, data, reported), theta, tolerance = 1e-10)
  }
  check(2, 1, "equal", "equal", "equal", 1L, TRUE)
  check(2, 1, "varying", "varying", "varying", 2L, FALSE)
  check(2, 1, "equal", "equal", "equal", 2L, TRUE)
  check(3, 1, "varying", "varying", "equal", 2L, TRUE)
  check(2, 2, "varying", "varying", "varying", 2L, TRUE)
  check(1, 1, "varying", "equal", "equal", 3L, FALSE)
})

test_that("the likelihood of several factors is the normal density of the model's covariance", {
  spec <- .ftl_spec(six, "gaussian", 1L, 2L, "varying", "equal", n_factors = 2L)
  school <- match(wide_frame$school, unique(wide_frame$school))
  data <- .ftl_data(as.matrix(wide_frame[six]), school, spec)
  theta <- withr::with_seed(2, .ftl_start(spec, data))
  rules <- lapply(c(person = 21, factor = 21, logit = 11), .ftl_rule)
  parts <- .ftl_unpack(spec, theta)
  psi <- .ftl_wide_factor(parts$chol[1, ], 2L)$psi
  covariance <- parts$within %*% psi %*% t(parts$within) + diag(parts$theta[1, ])
  density <- function(group) {
    apart <- sweep(data$y, 2, parts$nu[1, group, ])
    -0.5 * (rowSums((apart %*% solve(covariance)) * apart) + log(det(2 * pi * covariance)))
  }
  share <- exp(parts$omega) / sum(exp(parts$omega))
  by_cluster <- vapply(1:2, \(group) rowsum(density(group), school)[, 1] + log(share[group]),
                       numeric(max(school)))
  expect_equal(.ftl_evaluate(spec, theta, data, rules)$value,
               sum(log(rowSums(exp(by_cluster)))), tolerance = 1e-10)
})

test_that("a model with several factors and direct effects is fitted and tabled", {
  expect_true(plain$converged)
  expect_s3_class(plain, "latents_fmm_two_level")
  # 4 x 2 loadings, 3 factor covariances, 5 + 1 of the cluster factor,
  # 12 intercepts, 6 unique variances, 3 direct effects, logit and its effect.
  expect_identical(attr(logLik(plain), "df"), 40L)
  expect_true(all(c("factor_covariances", "direct_effects") %in% names(get_results(plain, "all"))))
  loadings <- get_results(plain, "loadings")
  expect_identical(names(loadings)[1:4], c("level", "factor", "indicator", "loading"))
  within <- loadings[loadings$level == "within", ]
  expect_equal(matrix(within$loading, 6)[1:2, ], diag(2))
  expect_true(all(is.na(within$std_error[within$indicator %in% c("y1", "y2")])))
  direct <- get_results(plain, "direct_effects")
  expect_identical(names(direct)[1:4], c("profile", "indicator", "covariate", "estimate"))
  expect_identical(direct$indicator, c("y3", "y5", "y5"))
  expect_identical(direct$profile, c(NA, 1L, 2L))
  expect_true(all(is.finite(direct$standard_error)))
  # The data were drawn with 0.5 on y3, and -0.2 and 0.6 on y5.
  expect_lt(abs(direct$estimate[[1]] - 0.5), 4 * direct$standard_error[[1]])
  expect_lt(max(abs(sort(direct$estimate[2:3]) - c(-0.2, 0.6))), 0.3)
  variances <- get_results(plain, "factor_variances")
  expect_identical(variances$factor, c("factor_1", "factor_2", NA))
  expect_true(all(variances$variance > 0))
  drawn <- simulate(plain, nsim = 2, seed = 3)
  expect_identical(nrow(drawn), 2L * nrow(wide_frame))
  expect_true(all(c("x", six, "true_class") %in% names(drawn)))
})

test_that("the estimates follow the units of the indicators and of the covariate", {
  scaled <- wide_frame
  scaled[six] <- Map(`*`, wide_frame[six], c(10, 2, 1, 5, 3, 1))
  scaled$x <- 4 * wide_frame$x
  other <- wide_fit(scaled)
  expect_equal(as.numeric(logLik(other)),
               as.numeric(logLik(plain)) - nrow(scaled) * sum(log(c(10, 2, 1, 5, 3, 1))),
               tolerance = 1e-6)
  direct <- function(fit) get_results(fit, "direct_effects")$estimate
  expect_equal(direct(other), direct(plain) * c(1, 3, 3) / 4, tolerance = 1e-4)
  loading <- function(fit) {
    table <- get_results(fit, "loadings")
    matrix(table$loading[table$level == "within"], 6)
  }
  expect_equal(loading(other), loading(plain) * outer(c(10, 2, 1, 5, 3, 1), 1 / c(10, 2)),
               tolerance = 1e-4)
  covariance <- function(fit) get_results(fit, "factor_covariances")$covariance
  expect_equal(covariance(other), covariance(plain) * 20, tolerance = 1e-4)
})

test_that("a rotation changes the loadings and nothing of the fit", {
  expect_equal(as.numeric(logLik(turned)), as.numeric(logLik(plain)))
  expect_equal(coef(turned), coef(plain))
  expect_equal(get_results(turned, "coefficients"), get_results(plain, "coefficients"))
  expect_true(all(c("factor_correlations", "rotation") %in% names(get_results(turned, "all"))))
  within <- function(fit) {
    table <- get_results(fit, "loadings")
    matrix(table$loading[table$level == "within"], 6)
  }
  covariance <- function(fit) {
    variance <- get_results(fit, "factor_variances")
    found <- diag(variance$variance[variance$level == "within"])
    found[2, 1] <- found[1, 2] <- get_results(fit, "factor_covariances")$covariance
    found
  }
  # The same covariance of the indicators among people of a profile and cluster.
  expect_equal(within(turned) %*% covariance(turned) %*% t(within(turned)),
               within(plain) %*% covariance(plain) %*% t(within(plain)), tolerance = 1e-8)
  expect_equal(diag(covariance(turned)), c(1, 1))
  correlation <- get_results(turned, "factor_correlations")
  expect_equal(correlation$correlation, covariance(turned)[2, 1])
  expect_true(is.finite(correlation$standard_error))
  record <- get_results(turned, "rotation")
  expect_true(all(record$converged) && all(record$rotation == "geomin"))
  between <- function(fit) subset(get_results(fit, "loadings"), level == "between")
  expect_equal(between(turned), between(plain), ignore_attr = TRUE)
  expect_output(print(turned), "geomin rotation, oblique")
  straight <- wide_fit(rotation = "varimax")
  expect_identical(get_results(straight, "factor_covariances")$covariance, 0)
})

test_that("the standard errors of rotated loadings are those of a rotation found again", {
  model <- .rotation_model(turned)
  # The request alone, and a minimum fine enough to be differentiated.
  request <- utils::modifyList(
    turned$rotation[setdiff(names(turned$rotation), c("blocks", "block_of", "reference"))],
    list(tol = 1e-11, n_starts = 4L))
  rotated <- function(theta) {
    moved <- model
    moved$theta <- theta
    found <- .rotation_model_solve(moved, request)
    solution <- .rotation_model_rotated(moved, moved$parts(theta), found)[[1L]]
    c(as.vector(solution$loadings), solution$covariance[2, 1])
  }
  at <- unname(coef(turned))
  centre <- rotated(at)
  table <- get_results(turned, "loadings")
  expect_equal(centre[1:12], table$loading[table$level == "within"], tolerance = 1e-6)
  covariance <- vcov(turned)
  step <- 1e-3 * pmax(sqrt(diag(covariance)), 1e-3)
  jacobian <- vapply(seq_along(at), function(j) {
    (rotated(replace(at, j, at[[j]] + step[[j]])) -
       rotated(replace(at, j, at[[j]] - step[[j]]))) / (2 * step[[j]])
  }, numeric(13))
  errors <- sqrt(rowSums((jacobian %*% covariance) * jacobian))
  expect_equal(errors[1:12], table$std_error[table$level == "within"], tolerance = 1e-4)
  expect_equal(errors[[13]], get_results(turned, "factor_correlations")$standard_error,
               tolerance = 1e-4)
})

test_that("a model with factor covariances of each profile has a reference profile", {
  fit <- fmm(wide_frame, six, n_profiles = 2, n_factors = 2, cluster = "school",
             factor_variances = "varying",
             rotation = list(method = "oblimin", reference = 2), n_starts = 2, seed = 1)
  variances <- subset(get_results(fit, "factor_variances"), level == "within")
  expect_identical(variances$profile, c(1L, 1L, 2L, 2L))
  expect_equal(variances$variance[3:4], c(1, 1))
  expect_true(all(is.na(variances$std_error[3:4])) && all(is.finite(variances$std_error[1:2])))
  expect_identical(nrow(get_results(fit, "factor_covariances")), 2L)
  expect_identical(nrow(subset(get_results(fit, "loadings"), level == "within")), 12L)
  plain_table <- get_results(fit, "coefficients")
  expect_identical(sum(plain_table$block == "factor_covariance"), 2L)
})

test_that("what several factors, direct effects and a rotation do not go with is refused", {
  refused <- function(..., class = "latents_bad_argument") {
    expect_error(fmm(wide_frame, six, cluster = "school", n_starts = 1, seed = 1, ...),
                 class = class)
  }
  refused(n_factors = list(a = six[1:3], b = six[4:6]))
  # Six indicators determine three exploratory factors at most.
  refused(n_factors = 4)
  refused(n_factors = 2, factor_regressions = "factor_1 ~ x")
  refused(n_factors = 2, rotation = list(method = "geomin", reference = 2))
  refused(rotation = "geomin")
  refused(direct_effects = "x ~ y1")
  refused(direct_effects = "y1 ~ nothing", class = "latents_bad_data")
  refused(factor_regressions = "factor_1 ~ x", direct_effects = sprintf("%s ~ x", six),
          class = "latents_unidentified")
  binary <- wide_frame
  binary[six] <- lapply(wide_frame[six], \(column) as.integer(column > stats::median(column)))
  expect_error(fmm(binary, six, categorical = six, cluster = "school", n_factors = 2),
               class = "latents_bad_argument")
  expect_error(fmm(binary, six, categorical = six, cluster = "school", direct_effects = "y1 ~ x"),
               class = "latents_bad_argument")
})
