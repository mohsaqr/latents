# Factor mixture models of categorical indicators: the faults a review of the
# engines found (2026-12-24), each with the smallest case that showed it.

# Six binary items in two factors of three, two profiles.
fmr_sample <- function(n = 200, seed = 21) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  profile <- rbinom(n, 1, 0.5) + 1L
  first <- rnorm(n)
  f <- cbind(first, 0.4 * first + sqrt(1 - 0.16) * rnorm(n))
  thresholds <- rbind(c(-1.2, -0.8, -1, 1.1, 0.9, 1.3), c(1.2, 0.8, 1, -1.1, -0.9, -1.3))
  loadings <- c(1.2, 1, 1.4, 1.1, 1.3, 0.9)
  values <- vapply(1:6, function(item) {
    rbinom(n, 1, plogis(loadings[item] * f[, (item > 3) + 1L] - thresholds[profile, item]))
  }, numeric(n))
  frame <- as.data.frame(values)
  names(frame) <- paste0("u", 1:6)
  frame
}
fmr_sets <- list(verbal = c("u1", "u2", "u3"), spatial = c("u4", "u5", "u6"))
# A specification of binary items.
fmr_spec <- function(vars, n_factors, loadings = "equal", intercepts = "varying",
                     factor_variances = "equal", n_profiles = 2L) {
  .fmq_spec(vars, rep("binary", length(vars)), rep(2L, length(vars)), n_profiles, loadings,
            intercepts, factor_variances, "adjacent", .latents_fmm_factors(n_factors, vars))
}
# A point of a specification with no two values alike.
fmr_point <- function(spec) {
  wave <- function(size, shift) sin(seq_len(size) + shift)
  q <- spec$n_factors
  k <- spec$n_profiles
  lower <- .fmq_lower_cells(q)
  .fmq_pack(spec, list(
    pi = (2 + wave(k, 0.5)) / sum(2 + wave(k, 0.5)),
    thresholds = lapply(seq_len(spec$n_items), function(item) {
      matrix(0.7 * wave(k, 3 * item), k, 1L)
    }),
    loadings = array(1 + 0.4 * wave(k * spec$n_items * q, 11), c(k, spec$n_items, q)),
    means = rbind(0, matrix(0.8 * wave((k - 1L) * q, 17), k - 1L, q)),
    covariances = lapply(seq_len(k), function(profile) {
      correlation <- diag(q)
      values <- 0.3 * wave(nrow(lower), 29 + 5 * profile)
      correlation[lower] <- values
      correlation[lower[, 2:1, drop = FALSE]] <- values
      correlation
    })))
}
# A fit that is evaluated at its start: what the verbs read is all there.
fmr_fit <- function(data = fmr_sample(), n_factors = fmr_sets, ...) {
  suppressWarnings(fmm(data, names(data), n_profiles = 2, n_factors = n_factors,
                       categorical = names(data), n_starts = 1, n_screen = 1, seed = 5,
                       max_iter = 0, ...))
}

test_that("names that paste to the same text are still two loadings", {
  # Indicator "a.b" on factor "c" and indicator "a" on factor "b.c" are both
  # "loading.shared.a.b.c".
  vars <- c("a.b", "u2", "u3", "a", "u5", "u6")
  spec <- fmr_spec(vars, list(c = c("a.b", "u2", "u3"), b.c = c("a", "u5", "u6")))
  plain <- fmr_spec(paste0("u", 1:6), fmr_sets)
  expect_identical(spec$n, plain$n)
  expect_identical(sum(spec$block == "loading"), 6L)
  expect_identical(length(unique(stats::na.omit(as.vector(spec$loading_index)))), 6L)
  expect_false(anyDuplicated(spec$names) > 0L)
  # Names without a clash are what they were.
  expect_true(all(c("loading.shared.u5.spatial", "factor_covariance.shared.spatial.verbal") %in%
                    plain$names))
  expect_identical(plain$names[plain$block == "loading"],
                   sprintf("loading.shared.u%d.%s", 1:6, rep(c("verbal", "spatial"), each = 3)))
})

test_that("predict() classifies new rows under several factors as it did the fitted ones", {
  data <- fmr_sample()
  # A product Gauss-Hermite rule.
  fit <- fmr_fit(data)
  fitted <- predict(fit, type = "posterior")
  expect_equal(predict(fit, newdata = data, type = "posterior"), fitted, tolerance = 1e-8)
  some <- c(7L, 3L, 150L)
  expect_equal(predict(fit, newdata = data[some, ], type = "posterior")[, -1L],
               fitted[some, -1L], tolerance = 1e-8, ignore_attr = TRUE)
  expect_identical(predict(fit, newdata = data)$profile, predict(fit)$profile)
  # Monte Carlo draws: the same rows have the same response patterns, and so
  # the same draws.
  drawn <- fmr_fit(data, integration_points = c(montecarlo = 200))
  expect_identical(drawn$integration, "montecarlo")
  expect_equal(predict(drawn, newdata = data, type = "posterior"),
               predict(drawn, type = "posterior"), tolerance = 1e-8)
  # A list of one factor is fitted by the same engine.
  listed <- fmr_fit(data, n_factors = list(f = names(data)))
  expect_equal(predict(listed, newdata = data, type = "posterior"),
               predict(listed, type = "posterior"), tolerance = 1e-8)
})

test_that("simulate() draws from a model whose factors are a list of one", {
  data <- fmr_sample()
  listed <- fmr_fit(data, n_factors = list(f = names(data)))
  drawn <- simulate(listed, seed = 4, n = 60)
  expect_identical(names(drawn), c("sim", names(data), "true_class"))
  expect_identical(nrow(drawn), 60L)
  expect_false(anyNA(drawn[names(data)]))
  expect_identical(simulate(listed, seed = 4, n = 60), drawn)
  # Two factors draw what they drew.
  expect_identical(nrow(simulate(fmr_fit(data), seed = 4, n = 60)), 60L)
})

# The error of a rule at a generic point of the two-factor model, on 60 rows.
fmr_error <- function(rule_of) {
  data <- fmr_sample(60)
  design <- .fmc_design(as.matrix(data) + 1)
  spec <- fmr_spec(names(data), fmr_sets)
  theta <- fmr_point(spec)
  rule <- rule_of(design)
  at <- .fmc_at(theta, spec, design, rule, scores = FALSE)
  .fmc_quadrature_error(at, theta, spec, design, rule)
}

test_that("the error of a product rule is read on a rule that exists, from 67 points on", {
  # `integration_points = 45` is refined to 67 points, whose next step on the
  # ladder (101) is past the 100 a rule has.
  expect_identical(.fmq_finer_size(.agh_rule(45L, 1L)), 67L)
  error <- fmr_error(function(design) .agh_rule(67L, 2L))
  expect_true(is.finite(error) && error >= 0)
  expect_identical(.fmq_check_points(list(n_points = 67L, n_random = 2L)), 100L)
  expect_identical(.fmq_check_points(list(n_points = 97L, n_random = 2L)), 100L)
  # Below that, the next step of the ladder as before.
  expect_identical(vapply(c(3L, 5L, 13L, 19L, 29L, 43L, 65L), function(points) {
    .fmq_check_points(list(n_points = points, n_random = 2L))
  }, integer(1)), c(5L, 7L, 19L, 29L, 43L, 65L, 97L))
  # The finest rule is read against a coarser one, not against itself.
  expect_identical(.fmq_check_points(list(n_points = 100L, n_random = 2L)), 67L)
})

test_that("the largest seed has a Monte Carlo standard error too", {
  monte_carlo <- function(seed) {
    function(design) {
      .fmq_rule(list(method = "montecarlo", points = 100L), 2L, seed, design$n_patterns)
    }
  }
  # As an integer the next seed overflows; as a double it is one set.seed()
  # does not take.
  largest <- fmr_error(monte_carlo(.Machine$integer.max))
  expect_true(is.finite(largest) && largest > 0)
  expect_true(is.finite(fmr_error(monte_carlo(as.numeric(.Machine$integer.max)))))
  # Any other seed is checked against the next one, as before.
  expect_identical(fmr_error(monte_carlo(7L)), fmr_error(monte_carlo(7L)))
})

test_that("the rule an integration error is read against stays within its budget of nodes", {
  # What `.fmq_quadrature_error()` asks `.agh_rule()` for, for the rule a fit
  # of `q` factors starts from and for every finer one it may reach.
  asked <- function(points, q) {
    seen <- NULL
    testthat::local_mocked_bindings(.agh_rule = function(n_points, n_random, ...) {
      seen <<- c(n_points, n_random)
      stop("asked")
    })
    try(.fmq_quadrature_error(list(), numeric(), list(), list(),
                              list(n_points = points, n_random = q)), silent = TRUE)
    seen
  }
  nodes <- vapply(2:9, function(q) {
    rule <- asked(.fmq_integration(NULL, q)$points, q)
    expect_identical(rule[2L], q)
    rule[1L]^q
  }, numeric(1))
  # Nine factors of three points were read against five points a factor,
  # 1,953,125 nodes.
  expect_true(all(nodes <= .fmq_check_budget()))
  expect_identical(.fmq_check_budget(), 200000L)
  # Two to seven factors are read against the next step of the ladder, as
  # before; eight and nine against one point a factor.
  expect_identical(vapply(2:9, function(q) {
    asked(.fmq_integration(NULL, q)$points, q)[1L]
  }, integer(1)), c(19L, 17L, 7L, 7L, 7L, 5L, 1L, 1L))
  # The finest rules of three factors keep theirs (37 points, 50,653 nodes).
  expect_identical(asked(25L, 3L), c(37L, 3L))
})

test_that("a model of four factors is judged by its response table, and one not judged says so", {
  u <- paste0("u", 1:8)
  pairs <- list(a = u[1:2], b = u[3:4], c = u[5:6], d = u[7:8])
  # Four uncorrelated factors of two binary items in one profile: each pair
  # of items has a table of three free cells for its two thresholds and two
  # loadings, so 12 of the 16 parameters are identified.
  loose <- fmr_spec(u, pairs, factor_variances = "uncorrelated", n_profiles = 1L)
  expect_identical(loose$n, 16L)
  expect_identical(.fmq_jacobian_rank(loose), 12L)
  expect_error(.fmc_check_identified(loose), class = "latents_not_identified")
  set.seed(4)
  data <- as.data.frame(matrix(rbinom(8 * 120, 1, 0.5), 120, 8, dimnames = list(NULL, u)))
  expect_error(fmm(data, u, n_profiles = 1, n_factors = pairs, categorical = u,
                   factor_variances = "uncorrelated"), class = "latents_not_identified")
  # With their correlations free the loadings are found across the factors.
  tied <- fmr_spec(u, pairs, n_profiles = 1L)
  expect_identical(.fmq_jacobian_rank(tied), tied$n)
  expect_true(.fmc_check_identified(tied))
  # Five factors and models with a count are not judged: the answer is that
  # there is none, and the fit carries it.
  ten <- paste0("u", 1:10)
  five <- fmr_spec(ten, c(pairs, list(e = ten[9:10])), n_profiles = 1L)
  expect_true(is.na(.fmq_jacobian_rank(five)))
  expect_false(.fmc_check_identified(five))
  expect_true(fmr_fit()$identification_checked)
  counted <- fmr_sample()
  counted$u6 <- rpois(nrow(counted), 2)
  fit <- suppressWarnings(fmm(counted, names(counted), n_profiles = 2, n_factors = fmr_sets,
                              categorical = paste0("u", 1:5), count = "u6", n_starts = 1,
                              n_screen = 1, seed = 5, max_iter = 0))
  expect_false(fit$identification_checked)
})

# Two profiles of six binary items in two factors with the same thresholds,
# loadings and factor means, and the covariance matrices given.
fmr_twins <- function(first, second, loadings = NULL) {
  shared <- matrix(c(1.2, 1, 1.4, 0, 0, 0, 0, 0, 0, 1.1, 1.3, 0.9), 6, 2)
  loadings <- loadings %||% aperm(array(shared, c(6, 2, 2)), c(3, 1, 2))
  list(thresholds = lapply(1:6, function(item) matrix(0.3 * item, 2, 1)),
       loadings = loadings, means = matrix(0, 2, 2), covariances = list(first, second))
}

test_that("profiles of several factors coincide by log variances and correlations, as with one", {
  # Variances of 0.001 and 0.0019 are 0.64 apart in logs: not the same.
  expect_identical(nrow(.fmc_coincident(fmr_twins(diag(0.001, 2), diag(0.0019, 2)))), 0L)
  # Variances of 1000 and 1000.5 are 0.0005 apart in logs: the same.
  expect_identical(.fmc_coincident(fmr_twins(diag(1000, 2), diag(1000.5, 2))),
                   matrix(1:2, 1, 2))
  correlated <- function(r) matrix(c(1, r, r, 1), 2, 2)
  expect_identical(nrow(.fmc_coincident(fmr_twins(correlated(0.4), correlated(0.4)))), 1L)
  expect_identical(nrow(.fmc_coincident(fmr_twins(correlated(0.4), correlated(0.41)))), 0L)
  # One factor is compared as it was.
  one <- list(thresholds = lapply(1:3, function(item) matrix(0.3 * item, 2, 1)),
              loadings = matrix(1, 2, 3), means = c(0, 0), variances = c(0.001, 0.0019))
  expect_identical(nrow(.fmc_coincident(one)), 0L)
  one$variances <- c(1000, 1000.5)
  expect_identical(nrow(.fmc_coincident(one)), 1L)
})

test_that("a profile that is another with its factors turned round coincides with it", {
  correlated <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  base <- fmr_twins(correlated, correlated)
  expect_identical(nrow(.fmc_coincident(base)), 1L)
  # Every loading of the second profile with the opposite sign, the means
  # zero and the correlation shared: the same distribution of responses.
  reflected <- base
  reflected$loadings[2, , ] <- -reflected$loadings[2, , ]
  expect_identical(.fmc_coincident(reflected), matrix(1:2, 1, 2))
  # One factor turned alone changes the sign of its correlation with the
  # other: the same profile only where that is turned too.
  half <- base
  half$loadings[2, , 2] <- -half$loadings[2, , 2]
  expect_identical(nrow(.fmc_coincident(half)), 0L)
  half$covariances[[2]] <- matrix(c(1, -0.4, -0.4, 1), 2, 2)
  expect_identical(nrow(.fmc_coincident(half)), 1L)
  # A factor mean turns with its factor.
  shifted <- reflected
  shifted$means <- rbind(c(0.5, -0.2), c(-0.5, 0.2))
  expect_identical(nrow(.fmc_coincident(shifted)), 1L)
  shifted$means <- rbind(c(0.5, -0.2), c(0.5, -0.2))
  expect_identical(nrow(.fmc_coincident(shifted)), 0L)
  # Profiles that differ are not brought together by a turn.
  other <- base
  other$loadings[2, 1, 1] <- 0.2
  expect_identical(nrow(.fmc_coincident(other)), 0L)
})

test_that("factors correlated at exactly one are reported as a fit at the edge, not an error (S5)", {
  data <- fmr_sample()
  # The start's correlation where its hyperbolic tangent is one in doubles.
  draw <- .fmc_start
  testthat::local_mocked_bindings(.fmc_start = function(spec, design) {
    theta <- draw(spec, design)
    theta[spec$covariance[[1L]]$covariance] <- 20
    theta
  })
  fit <- suppressWarnings(fmm(data, names(data), n_profiles = 2, n_factors = fmr_sets,
                              categorical = names(data), n_starts = 1, n_screen = 1, seed = 5,
                              max_iter = 0))
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_equal(unname(fit$parameters$covariances[[1L]][1, 2]), 1, tolerance = 1e-8)
  expect_true(fit$boundary)
})

test_that("the replications counted are those of the reported start (finding 13a)", {
  data <- fmr_sample()
  # Two starts that did not converge, ten above the one that is reported.
  search <- .fmc_search
  testthat::local_mocked_bindings(.fmc_search = function(context) {
    found <- search(context)
    others <- which(!found$table$selected & !is.na(found$table$log_likelihood))
    stopifnot(length(others) == 2L)
    found$table$log_likelihood[others] <-
      found$table$log_likelihood[found$table$selected] + 10
    found$table$converged[others] <- FALSE
    found
  })
  fit <- suppressWarnings(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                              n_starts = 3, n_screen = 3, seed = 3))
  expect_identical(sum(fit$starts$selected), 1L)
  expect_identical(fit$n_best_replicated, 1L)
})
