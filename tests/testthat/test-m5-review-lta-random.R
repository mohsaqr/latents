# Regression tests of the review of lta(cluster = , random_logits = )
# (review of 2026-12-13): the rule of one-mode clusters (M1), the boundary of
# the first kind's variance with two effects (M2), the node ladder (M3), the
# methods the verification registry cites (M4) and the marginal
# probabilities at large loadings (L1). Helpers rl_simulate() and
# rl_engine() are those of test-lta-random-logits.R, repeated here so the
# file runs alone.

rr_simulate <- function(n_clusters, size, n_occasions, kind, seed, spread = 0.8) {
  set.seed(seed)
  n <- n_clusters * size
  cluster <- rep(seq_len(n_clusters), each = size)
  z <- rnorm(n_clusters, sd = spread)
  states <- vapply(seq_len(n), function(i) {
    Reduce(function(path, t) {
      odds <- exp(ifelse(1:2 == path[[t - 1L]], 1, 0) + ifelse(1:2 == 1L, z[cluster[i]], 0))
      c(path, sample.int(2L, 1L, prob = odds))
    }, seq_len(n_occasions)[-1L], sample.int(2L, 1L))
  }, integer(n_occasions))
  state <- as.vector(states)
  level <- c(1.2, -1.2)
  items <- vapply(seq_len(3L), function(item) {
    if (identical(kind, "binary")) rbinom(length(state), 1L, plogis(level[state])) else
      rnorm(length(state), 2 * level[state])
  }, numeric(length(state)))
  colnames(items) <- paste0("y", seq_len(3L))
  data.frame(person = rep(seq_len(n), each = n_occasions),
             school = rep(sprintf("s%02d", cluster), each = n_occasions),
             wave = rep(seq_len(n_occasions), n), items)
}

rr_engine <- function(data, kinds, loadings, ...) {
  plan <- .lta_setup(data, paste0("y", 1:3), id = "person", n_profiles = 2L,
                     time = "wave", n_starts = 2, seed = 1, cluster = "school",
                     random_logits = kinds, ...)
  context <- environment(plan$run)$context
  base <- .lta_run_plan(context$base_plan, 1L)
  spec <- .lrl_spec(base, context$clusters$index, context$effects)
  theta <- .lrl_base_theta(spec, base)
  theta[spec$index$loadings] <- loadings
  list(spec = spec, theta = theta)
}

test_that("M1: a cluster with one mode takes the same rule whether or not the fit is multimodal", {
  # Flat-topped clusters, where the rule at the mode and the rule at the
  # moments differ (5e-3 against 8.6e-4 at 15 nodes).
  data <- rr_simulate(30L, 6L, 3L, "binary", seed = 21, spread = 1.2)
  engine <- rr_engine(data, "destination", 2.4, categorical = paste0("y", 1:3))
  spec <- engine$spec
  theta <- engine$theta
  single <- .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$cluster_log_likelihood
  every <- spec
  every$multimodal <- TRUE
  nodes <- .lrl_locate(every, theta)
  one_mode <- nodes$n_modes == 1L
  expect_gt(sum(one_mode), 0L)
  expect_equal(.lrl_evaluate(every, theta, nodes)$cluster_log_likelihood[one_mode],
               single[one_mode], tolerance = 1e-12)
  # The check compares only the clusters with several modes: with none, no change.
  check <- .lrl_mode_check(spec, theta, single)
  expect_identical(check$n_multimodal, sum(!one_mode))
  if (check$n_multimodal == 0L) expect_identical(check$change, 0)
})

test_that("M2: with two effects a zero variance of the first kind is held, and the rotation fixed", {
  data <- rr_simulate(12L, 4L, 3L, "binary", seed = 5, spread = 1)
  # Initial loading zero; the destination's (b, c) = (0.4, 0.6), variance 0.52.
  engine <- rr_engine(data, c("initial", "destination"), c(0, 0.4, 0.6),
                      categorical = paste0("y", 1:3))
  spec <- engine$spec
  theta <- engine$theta
  value <- function(theta) .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$log_likelihood
  rotated <- .lrl_rotate_second(spec, theta)
  expect_equal(unname(rotated[spec$index$loadings]), c(0, 0, sqrt(0.52)), tolerance = 1e-12)
  # The effects are standard normal and independent: the likelihood does not move.
  expect_equal(value(rotated), value(theta), tolerance = 1e-8)
})

test_that("M2: the first kind's boundary is held and keeps the other parameters' standard errors", {
  skip_on_cran()
  data <- rr_simulate(30L, 6L, 3L, "binary", seed = 8, spread = 1.2)
  engine <- rr_engine(data, c("initial", "destination"), c(0, 0.4, 0.6),
                      categorical = paste0("y", 1:3))
  spec <- engine$spec
  # The maximum of the model with the initial loading at zero, written with
  # (b, c) = (0.8, 0.6) times the one-effect loading: the direction (-c, b) is
  # flat there, which the boundary rule must remove.
  fit <- suppressWarnings(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2,
                              time = "wave", categorical = paste0("y", 1:3),
                              cluster = "school", random_logits = "destination",
                              n_starts = 1, seed = 1))
  theta <- engine$theta
  shared <- intersect(names(coef(fit)), spec$names)
  theta[shared] <- coef(fit)[shared]
  theta[spec$index$loadings] <- c(0, 0.8, 0.6) * unname(coef(fit)[["loading.destination.profile_1.effect_1"]])
  found <- list(theta = theta, multimodal = FALSE, modes = matrix(0, spec$n_clusters, 2L),
                converged = TRUE, gain = 0, starts = NULL, n_best_replicated = 1L,
                replication_tolerance = 1e-4, passed_over = NA_real_)
  expect_warning(assembled <- .lrl_assemble(spec, found, threshold = 1e-6),
                 class = "latents_random_boundary")
  expect_setequal(assembled$held, c("loading.initial.profile_1.effect_1",
                                    "loading.destination.profile_1.effect_1"))
  loading <- unname(coef(fit)[["loading.destination.profile_1.effect_1"]])
  expect_equal(unname(assembled$theta[spec$index$loadings]), c(0, 0, abs(loading)),
               tolerance = 1e-10)
  assembled$information <- .lrl_information(assembled)
  free <- !names(assembled$theta) %in% assembled$held
  spectrum <- eigen(assembled$information[free, free], symmetric = TRUE, only.values = TRUE)$values
  expect_gt(min(spectrum), 1e-8 * max(spectrum))
  expect_equal(.lrl_evaluate(spec, assembled$theta, .lrl_locate(spec, assembled$theta))$log_likelihood,
               as.numeric(logLik(fit)), tolerance = 1e-6)
})

test_that("M3: the ladder judges clusters in absolute value and warns when it ends unsettled", {
  skip_on_cran()
  data <- rr_simulate(20L, 5L, 3L, "binary", seed = 3)
  # A ladder that cannot settle: two rules a node apart and no tolerance.
  local_mocked_bindings(.lrl_point_ladder = function(n_random) c(15L, 16L),
                        .lrl_rule_tolerance = function() 0)
  raised <- character()
  fit <- withCallingHandlers(
    lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
        categorical = paste0("y", 1:3), cluster = "school",
        random_logits = "destination", n_starts = 1, seed = 1),
    warning = function(condition) {
      raised <<- c(raised, class(condition)[[1L]])
      invokeRestart("muffleWarning")
    })
  expect_true("latents_quadrature_inaccurate" %in% raised)
  quality <- get_results(fit, "fit")
  expect_false(quality$rule_settled)
  expect_gt(quality$rule_change, 0)
  expect_gte(quality$quadrature_change, 0)
})

test_that("M3: the two-effect rules converge to the integral on flat-topped clusters", {
  skip_on_cran()
  data <- rr_simulate(8L, 4L, 3L, "binary", seed = 21, spread = 1.2)
  engine <- rr_engine(data, c("initial", "destination"), c(1.5, -1.2, 2.0),
                      categorical = paste0("y", 1:3))
  spec <- engine$spec
  theta <- engine$theta
  parts <- .lrl_unpack(spec, theta)
  context <- .lrl_context(spec, parts)
  # Independently of the rule: a trapezoid sum on a grid of 0.1 over
  # [-7, 7]^2; the integrand is analytic, so its error is far below the rules'.
  grid <- seq(-70, 70) / 10
  points <- as.matrix(expand.grid(first = grid, second = grid))
  surface <- vapply(seq_len(nrow(points)), function(r) {
    offset <- matrix(drop(parts$shift %*% points[r, ]), spec$n_clusters, nrow(parts$shift),
                     byrow = TRUE)
    drop(.lrl_cluster_sum(spec, .lrl_units(spec, context, offset)$log_likelihood)) +
      sum(dnorm(points[r, ], log = TRUE))
  }, numeric(spec$n_clusters))
  reference <- log(rowSums(exp(surface)) * 0.01)
  error <- function(n_points) {
    rule <- spec
    rule$rule <- .agh_rule(n_points, 2L)
    sum(abs(.lrl_evaluate(rule, theta, .lrl_locate(rule, theta))$cluster_log_likelihood -
              reference))
  }
  errors <- vapply(c(15L, 21L, 29L, 37L), error, numeric(1))
  expect_lt(errors[[4L]], errors[[1L]])
  # Shown: 3.0e-6, 1.0e-7, 2.1e-9 and 5.4e-11 summed over the 8 clusters.
  expect_true(all(diff(errors) < 0))
  expect_lt(errors[[3L]], 1e-7)
})

test_that("L1: the marginal probabilities are the integral at a large loading", {
  data <- rr_simulate(10L, 4L, 3L, "binary", seed = 2)
  engine <- rr_engine(data, "initial", 6, categorical = paste0("y", 1:3))
  spec <- engine$spec
  parts <- .lrl_unpack(spec, engine$theta)
  fixed <- drop(spec$initial %*% parts$initial)
  reference <- mean(vapply(fixed, function(f) {
    stats::integrate(function(z) plogis(f + 6 * z) * dnorm(z), -Inf, Inf,
                     rel.tol = 1e-12)$value
  }, numeric(1)))
  ours <- .lrl_probabilities(spec, parts, marginal = TRUE)[[1L]]
  expect_equal(ours, reference, tolerance = 1e-7)
})

test_that("M4: the accessors the registry cites return the fit's own tables", {
  skip_on_cran()
  data <- rr_simulate(30L, 6L, 3L, "binary", seed = 21)
  fit <- lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
             categorical = paste0("y", 1:3), cluster = "school",
             random_logits = "destination", n_starts = 1, seed = 1)
  coefficients <- get_results(fit, "coefficients")
  intervals <- confint(fit)
  expect_identical(names(intervals), c("parameter", "estimate", "conf_low", "conf_high"))
  expect_equal(intervals$conf_low, coefficients$conf_low, tolerance = 1e-12)
  expect_identical(nrow(confint(fit, "loading.destination.profile_1.effect_1")), 1L)
  wide <- confint(fit, level = 0.99)
  expect_true(all(wide$conf_high - wide$conf_low >= intervals$conf_high - intervals$conf_low,
                  na.rm = TRUE))
  digest <- summary(fit)
  expect_s3_class(digest, "summary_multilpa_random_lta")
  expect_equal(as.data.frame(digest, what = "coefficients"), coefficients)
  expect_equal(get_results(digest, "random_variances"), get_results(fit, "random_variances"))
  expect_error(as.data.frame(digest, what = "all"), class = "latents_bad_argument")
  expect_output(print(digest), "Log likelihood")
  criteria <- get_results(fit, "information_criteria")
  ll <- as.numeric(logLik(fit))
  p <- length(coef(fit))
  expect_equal(criteria$sabic, -2 * ll + log((nobs(fit) + 2) / 24) * p, tolerance = 1e-12)
  expect_equal(criteria$bic_clusters, -2 * ll + log(30) * p, tolerance = 1e-12)
  quality <- get_results(fit, "fit")
  statistic <- 2 * (ll - fit$baseline$log_likelihood)
  expect_equal(quality$lr_statistic, statistic, tolerance = 1e-8)
  expect_equal(quality$lr_p_value, stats::pchisq(statistic, 1, lower.tail = FALSE) / 2,
               tolerance = 1e-10)
  expect_true(quality$rule_settled)
  opg <- vcov(fit, type = "opg")
  expect_equal(opg, solve(crossprod(fit$scores)), tolerance = 1e-8, ignore_attr = TRUE)
  # The options the model does not take, each refused by class.
  refuse <- function(...) {
    expect_error(lta(data, paste0("y", 1:3), id = "person", n_profiles = 2, time = "wave",
                     cluster = "school", random_logits = "initial", n_starts = 1, seed = 1, ...),
                 class = "latents_bad_argument")
  }
  data$w <- 1
  data$k <- rep(rep(1:2, length.out = nrow(data) / 3), each = 3)
  data$g <- as.numeric(factor(data$school))
  refuse(categorical = paste0("y", 1:3), weights = "w")
  refuse(categorical = paste0("y", 1:3), known_class = "k")
  refuse(count = "y1", categorical = c("y2", "y3"))
  refuse(covariance_model = "full")
  refuse(model = "VVI")
  refuse(categorical = paste0("y", 1:3), group_covariates = "g")
  refuse(categorical = paste0("y", 1:3), time_model = "continuous")
  refuse(categorical = paste0("y", 1:3), order = 2)
})
