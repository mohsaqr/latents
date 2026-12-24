# Factor mixture models of categorical indicators with several factors
# (FMM-04): fmm(categorical =, ordinal =, count =, n_factors = 2 | list(...)),
# R/factor-mixture-categorical-multi.R.

# A two-profile sample of six binary items in two factors of three: the
# thresholds in each profile, the loadings and the factors' correlation
# (0.4) shared. 1500 rows: with 500 a loading runs off (11.1 at this seed),
# the maximum is at a boundary and no rule settles the integral.
fmq_sample <- function(n = 1500, seed = 21) {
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
# 1000 rows of eight binary items, four a factor, from the same model.
fmq_wide <- function(n = 1000, seed = 21) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  profile <- rbinom(n, 1, 0.5) + 1L
  first <- rnorm(n)
  f <- cbind(first, 0.4 * first + sqrt(1 - 0.16) * rnorm(n))
  cuts <- c(-1.2, -0.8, -1, -0.9, 1.1, 0.9, 1.3, 1)
  thresholds <- rbind(cuts, -cuts)
  loadings <- c(1.2, 1, 1.4, 1.1, 1.1, 1.3, 0.9, 1.2)
  values <- vapply(1:8, function(item) {
    rbinom(n, 1, plogis(loadings[item] * f[, (item > 4) + 1L] - thresholds[profile, item]))
  }, numeric(n))
  frame <- as.data.frame(values)
  names(frame) <- paste0("u", 1:8)
  frame
}
fmq_sets <- list(verbal = c("u1", "u2", "u3"), spatial = c("u4", "u5", "u6"))
fmq_fit <- function(data = fmq_sample(), n_factors = fmq_sets, ...) {
  quietly(fmm(data, names(data), n_profiles = 2, n_factors = n_factors,
              categorical = names(data), n_starts = 2, n_screen = 4, seed = 5, ...))
}
fmq_factors <- function(n_factors, vars) .latents_fmm_factors(n_factors, vars)

# The sample's confirmatory fit (shared loadings, unit variances and one
# correlation), fitted once for the tests that read it.
fmq_base <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) fit <<- fmq_fit()
    fit
  }
})

# The first free covariance matrix of a working vector.
fmq_covariance_of <- function(theta, spec) {
  holder <- .fmq_holders(spec)[[1L]]
  tcrossprod(.fmq_chart(unname(theta[holder$positions]), holder$kind, spec$n_factors))
}

# A generic point of a specification: no two values alike.
fmq_point <- function(spec, seed = 4) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  q <- spec$n_factors
  k <- spec$n_profiles
  .fmq_pack(spec, list(
    pi = c(0.4, 0.6)[seq_len(k)] / sum(c(0.4, 0.6)[seq_len(k)]),
    thresholds = lapply(seq_len(spec$n_items), function(item) {
      cuts <- spec$n_thresholds[item]
      matrix(rep(sort(rnorm(cuts, sd = 0.8)), each = k) + rnorm(k, sd = 0.3), k, cuts)
    }),
    loadings = array(runif(k * spec$n_items * q, 0.5, 1.5), c(k, spec$n_items, q)),
    means = rbind(0, matrix(rnorm((k - 1L) * q, sd = 0.5), k - 1L, q)),
    covariances = lapply(seq_len(k), function(profile) {
      root <- matrix(rnorm(q * q, sd = 0.4), q, q) + diag(q)
      covariance <- tcrossprod(root)
      if (identical(spec$covariance[[profile]]$kind, "free")) covariance else
        stats::cov2cor(covariance)
    })))
}

# ---- the two scales of a covariance matrix ---------------------------------

test_that("a chart's values give back the covariance matrix they were read from", {
  set.seed(1)
  invisible(lapply(2:4, function(q) {
    covariance <- tcrossprod(matrix(rnorm(q * q), q, q)) + diag(q)
    free <- .fmq_chart(.fmq_chart_inverse(covariance, "free", q), "free", q)
    expect_equal(tcrossprod(free), covariance, tolerance = 1e-12)
    expect_true(all(free[upper.tri(free)] == 0))
    correlation <- stats::cov2cor(covariance)
    unit <- .fmq_chart(.fmq_chart_inverse(correlation, "correlation", q), "correlation", q)
    expect_equal(tcrossprod(unit), correlation, tolerance = 1e-12)
    expect_equal(rowSums(unit^2), rep(1, q), tolerance = 1e-14)
    # The reported values and the matrix they stand for.
    expect_equal(.fmq_covariance(.fmq_reported(free, "free", q), "free", q), covariance,
                 tolerance = 1e-12)
    expect_equal(.fmq_covariance(.fmq_reported(unit, "correlation", q), "correlation", q),
                 correlation, tolerance = 1e-12)
  }))
  expect_identical(.fmq_chart(numeric(), "identity", 3L), diag(3))
  expect_identical(.fmq_chart_inverse(diag(3), "identity", 3L), numeric())
})

test_that("any chart value is a positive definite matrix, a correlation one with unit diagonal", {
  set.seed(2)
  invisible(lapply(2:4, function(q) {
    n_cells <- q * (q - 1L) / 2L
    wild <- .fmq_chart(rnorm(n_cells, sd = 3), "correlation", q)
    expect_equal(diag(tcrossprod(wild)), rep(1, q), tolerance = 1e-12)
    expect_gt(min(eigen(tcrossprod(wild), symmetric = TRUE, only.values = TRUE)$values), 0)
    free <- .fmq_chart(rnorm(q + n_cells, sd = 2), "free", q)
    expect_gt(min(eigen(tcrossprod(free), symmetric = TRUE, only.values = TRUE)$values), 0)
  }))
})

test_that("a matrix that is not positive definite is charted as the nearest one that is", {
  singular <- matrix(1, 2, 2)
  values <- .fmq_chart_inverse(singular, "free", 2L)
  expect_true(all(is.finite(values)))
  expect_equal(tcrossprod(.fmq_chart(values, "free", 2L)), singular, tolerance = 1e-6)
  expect_true(all(is.finite(.fmq_chart_inverse(singular, "correlation", 2L))))
})

test_that("the complex-step derivatives are the difference quotients", {
  set.seed(3)
  invisible(lapply(c("free", "correlation"), function(kind) {
    q <- 3L
    values <- rnorm(if (kind == "free") 6L else 3L, sd = 0.5)
    fun <- function(point) .fmq_reported(.fmq_chart(point, kind, q), kind, q)
    exact <- .fmq_complex_jacobian(fun, values)
    quotient <- vapply(seq_along(values), function(j) {
      step <- replace(numeric(length(values)), j, 1e-6)
      (fun(values + step) - fun(values - step)) / 2e-6
    }, numeric(length(fun(values))))
    expect_equal(exact, quotient, tolerance = 1e-8)
  }))
})

# ---- the parameters --------------------------------------------------------

test_that("each structure frees the parameters its definition names", {
  vars <- paste0("u", 1:6)
  spec_of <- function(n_factors, loadings, intercepts, factor_variances, k = 2L) {
    .fmq_spec(vars, rep("binary", 6), rep(2L, 6), k, loadings, intercepts,
              factor_variances, "adjacent", fmq_factors(n_factors, vars))
  }
  count <- function(spec) table(factor(spec$block, c("logit", "threshold", "loading",
                                                     "factor_mean", "factor_variance",
                                                     "factor_covariance")))
  # Confirmatory, a covariance matrix in each profile: references at one.
  spec <- spec_of(fmq_sets, "varying", "varying", "varying")
  expect_identical(as.vector(count(spec)), c(1L, 12L, 8L, 0L, 4L, 2L))
  expect_identical(unname(spec$loading_fixed[c("u1", "u4"), ]), diag(2))
  # Confirmatory, unit variances and one correlation; loadings shared.
  spec <- spec_of(fmq_sets, "equal", "varying", "equal")
  expect_identical(as.vector(count(spec)), c(1L, 12L, 6L, 0L, 0L, 1L))
  expect_true("factor_covariance.shared.spatial.verbal" %in% spec$names)
  expect_true("loading.shared.u5.spatial" %in% spec$names)
  # Equal thresholds free the factor means of the second profile.
  spec <- spec_of(fmq_sets, "equal", "equal", "varying")
  expect_identical(as.vector(count(spec)), c(1L, 6L, 4L, 2L, 4L, 2L))
  expect_true("factor_mean.profile_2.verbal" %in% spec$names)
  # Rasch: no loading, one covariance matrix or one in each profile.
  expect_identical(as.vector(count(spec_of(fmq_sets, "rasch", "varying", "equal"))),
                   c(1L, 12L, 0L, 0L, 2L, 1L))
  expect_identical(as.vector(count(spec_of(fmq_sets, "rasch", "varying", "varying"))),
                   c(1L, 12L, 0L, 0L, 4L, 2L))
  # Exploratory, orthogonal unit factors: u1 does not load on the second.
  spec <- spec_of(2, "equal", "varying", "equal")
  expect_identical(as.vector(count(spec)), c(1L, 12L, 11L, 0L, 0L, 0L))
  expect_identical(unname(spec$loading_fixed["u1", ]), c(NA, 0))
  # Exploratory by reference indicators: the first two an identity block.
  spec <- spec_of(2, "varying", "varying", "varying")
  expect_identical(as.vector(count(spec)), c(1L, 12L, 16L, 0L, 4L, 2L))
  expect_identical(unname(spec$loading_fixed[1:2, ]), diag(2))
  # Three exploratory factors: three zeros above the diagonal.
  spec <- spec_of(3, "equal", "varying", "equal")
  expect_identical(sum(spec$block == "loading"), 15L)
  # An indicator named by two factors loads on both.
  cross <- spec_of(list(a = c("u1", "u2", "u3", "u6"), b = c("u4", "u5", "u6")),
                   "equal", "varying", "equal")
  expect_true(all(c("loading.shared.u6.a", "loading.shared.u6.b") %in% cross$names))
})

test_that("packing, unpacking and the working scale return the same parameters", {
  vars <- c("a", "b", "c", "d", "e")
  family <- c("binary", "ordinal", "count", "binary", "ordinal")
  categories <- c(2L, 4L, NA, 2L, 3L)
  sets <- list(f = c("a", "b", "c"), g = c("d", "e", "c"))
  switches <- list(c("varying", "varying", "varying"), c("equal", "equal", "varying"),
                   c("equal", "varying", "equal"), c("rasch", "varying", "equal"))
  invisible(lapply(c("adjacent", "cumulative"), function(model) {
    lapply(switches, function(switch) {
      spec <- .fmq_spec(vars, family, categories, 2L, switch[1], switch[2], switch[3], model,
                        fmq_factors(sets, vars))
      theta <- fmq_point(spec)
      working <- .fmc_working(spec)
      moved <- .fmc_to_working(theta, working)
      expect_equal(.fmc_natural(moved, working), theta, tolerance = 1e-10)
      natural <- .fmc_unpack(theta, spec)
      chart <- .fmc_unpack(moved, working)
      expect_equal(chart$loadings, natural$loadings, tolerance = 1e-10)
      expect_equal(chart$covariances, natural$covariances, tolerance = 1e-10)
      expect_equal(chart$means, natural$means, tolerance = 1e-10)
      expect_equal(chart$thresholds, natural$thresholds, tolerance = 1e-10)
      # The Jacobian between the scales, against difference quotients.
      quotient <- vapply(seq_along(moved), function(j) {
        step <- replace(numeric(length(moved)), j, 1e-6)
        (.fmc_natural(moved + step, working) - .fmc_natural(moved - step, working)) / 2e-6
      }, numeric(length(moved)))
      expect_equal(unname(.fmc_jacobian(moved, working)), unname(quotient), tolerance = 1e-7)
    })
  }))
})

test_that("the lower bounds hold the Cholesky diagonal of a free covariance matrix", {
  vars <- paste0("u", 1:6)
  spec <- .fmc_working(.fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "varying", "varying",
                                 "varying", "adjacent", fmq_factors(fmq_sets, vars)))
  lower <- .fmc_lower(spec, 1e-4)
  expect_identical(which(is.finite(lower)), which(spec$block == "factor_variance"))
  expect_equal(unique(lower[is.finite(lower)]), log(1e-4) / 2)
  unit <- .fmc_working(.fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "equal", "varying",
                                 "equal", "adjacent", fmq_factors(fmq_sets, vars)))
  expect_true(all(!is.finite(.fmc_lower(unit, 1e-4))))
})

# ---- the likelihood and its scores -----------------------------------------

test_that("the scores are the gradient of the sum on the nodes, every family and structure", {
  set.seed(6)
  n <- 120
  f <- matrix(rnorm(2 * n), n, 2)
  values <- cbind(rbinom(n, 1, plogis(f[, 1])) + 1, sample(1:4, n, TRUE),
                  rpois(n, exp(0.3 + 0.4 * f[, 1])), rbinom(n, 1, plogis(f[, 2])) + 1,
                  sample(1:3, n, TRUE))
  values[sample(length(values), 20)] <- NA
  design <- .fmc_design(values)
  vars <- c("a", "b", "c", "d", "e")
  family <- c("binary", "ordinal", "count", "binary", "ordinal")
  categories <- c(2L, 4L, NA, 2L, 3L)
  structures <- list(
    list(list(f = c("a", "b", "c"), g = c("d", "e", "c")), "varying", "varying", "varying"),
    list(list(f = c("a", "b", "c"), g = c("d", "e", "c")), "equal", "equal", "varying"),
    list(list(f = c("a", "b", "c"), g = c("d", "e", "c")), "varying", "varying", "equal"),
    list(list(f = c("a", "b", "c"), g = c("d", "e")), "rasch", "equal", "equal"),
    list(2, "equal", "varying", "equal"), list(2, "equal", "equal", "varying"),
    list(3, "equal", "varying", "varying"))
  invisible(lapply(c("adjacent", "cumulative"), function(model) {
    lapply(structures, function(structure) {
      spec <- .fmq_spec(vars, family, categories, 2L, structure[[2]], structure[[3]],
                        structure[[4]], model, fmq_factors(structure[[1]], vars))
      rule <- .agh_rule(5L, spec$n_factors)
      check <- function(spec, theta) {
        grid <- .fmc_place(theta, spec, design, rule)
        score <- colSums(design$weights * .fmc_evaluate(theta, spec, design, grid)$scores)
        total <- function(point) {
          sum(design$weights * .fmc_evaluate(point, spec, design, grid, FALSE)$log_likelihood)
        }
        quotient <- vapply(seq_along(theta), function(j) {
          step <- replace(numeric(length(theta)), j, 1e-5)
          (total(theta + step) - total(theta - step)) / 2e-5
        }, numeric(1))
        expect_equal(unname(score), quotient, tolerance = 1e-6)
      }
      theta <- fmq_point(spec)
      # On the reported scale and on the working one.
      check(spec, theta)
      working <- .fmc_working(spec)
      check(working, .fmc_to_working(theta, working))
    })
  }))
})

test_that("the adaptive rule converges to the product rule at the prior", {
  data <- fmq_sample(200)
  vars <- names(data)
  design <- .fmc_design(as.matrix(data) + 1)
  spec <- .fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "varying", "varying", "varying",
                    "adjacent", fmq_factors(fmq_sets, vars))
  theta <- fmq_point(spec)
  parameters <- .fmc_unpack(theta, spec)
  # From the definition: 80 Gauss-Hermite points a factor at alpha + L u.
  rule <- .agh_hermite(80L)
  nodes <- as.matrix(expand.grid(rule$nodes, rule$nodes))
  log_weight <- rowSums(log(as.matrix(expand.grid(rule$weights, rule$weights))))
  by_profile <- vapply(1:2, function(profile) {
    f <- nodes %*% t(parameters$chol[[profile]])
    linear <- f %*% t(parameters$loadings[profile, , ])
    logit <- sweep(linear, 2, vapply(parameters$thresholds, function(cuts) cuts[profile, 1],
                                     numeric(1)))
    vapply(seq_len(design$n_patterns), function(pattern) {
      response <- design$values[pattern, ] - 1
      terms <- log_weight + drop(logit %*% response) - rowSums(log1p(exp(logit)))
      parameters$log_pi[profile] + max(terms) + log(sum(exp(terms - max(terms))))
    }, numeric(1))
  }, numeric(design$n_patterns))
  direct <- sum(design$weights * log(rowSums(exp(by_profile))))
  adaptive <- .fmc_at(theta, spec, design, .agh_rule(29L, 2L), scores = FALSE)
  expect_equal(adaptive$log_likelihood, direct, tolerance = 1e-10)
  # A coarse rule is close, and its error estimate says how close.
  coarse <- .fmc_at(theta, spec, design, .agh_rule(9L, 2L), scores = FALSE)
  error <- .fmc_quadrature_error(coarse, theta, spec, design, .agh_rule(9L, 2L))
  expect_lt(abs(coarse$log_likelihood - direct), 2 * error + 1e-8)
  expect_lt(error, 0.05)
})

test_that("a Monte Carlo rule integrates to within its reported standard error", {
  data <- fmq_sample(200)
  vars <- names(data)
  design <- .fmc_design(as.matrix(data) + 1)
  spec <- .fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "equal", "varying", "equal",
                    "adjacent", fmq_factors(fmq_sets, vars))
  theta <- fmq_point(spec)
  exact <- .fmc_at(theta, spec, design, .agh_rule(29L, 2L), scores = FALSE)$log_likelihood
  rule <- .fmq_rule(list(method = "montecarlo", points = 400L), 2L, 7L, design$n_patterns)
  at <- .fmc_at(theta, spec, design, rule)
  error <- .fmc_quadrature_error(at, theta, spec, design, rule)
  expect_gt(error, 0)
  expect_lt(abs(at$log_likelihood - exact), 5 * error)
  expect_lt(abs(at$log_likelihood - exact), 0.05)
  # The same seed, the same draws.
  again <- .fmc_at(theta, spec, design,
                   .fmq_rule(list(method = "montecarlo", points = 400L), 2L, 7L,
                             design$n_patterns), scores = FALSE)
  expect_identical(again$log_likelihood, at$log_likelihood)
})

test_that("the ladder of product rules rises by odd numbers and ends", {
  sizes <- Reduce(function(points, step) c(points, .fmq_finer_size(.agh_rule(points[step], 1L))),
                  1:5, 13L)
  expect_identical(sizes, c(13L, 19L, 29L, 43L, 65L, 97L))
  expect_identical(.fmq_finer_size(.agh_rule(97L, 1L)), .Machine$integer.max)
  expect_identical(.fmq_finer_size(list(method = "montecarlo")), .Machine$integer.max)
  expect_identical(.fmq_points_within(2L, 20000L), 100L)
  expect_identical(.fmq_points_within(3L, 20000L), 27L)
  expect_identical(.fmc_rule_size(.quadrature_rule(41L)), 41L)
  expect_identical(.fmc_finer_size(.quadrature_rule(41L)), 81L)
  expect_identical(.fmc_rule_size(.agh_rule(7L, 3L)), 7L)
})

# ---- fits ------------------------------------------------------------------

test_that("a confirmatory fit converges and reports every table in its layout", {
  data <- fmq_sample()
  fit <- fmq_base()
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_true(fit$converged)
  expect_identical(fit$n_factors, 2L)
  expect_identical(fit$integration, "gauss_hermite")
  expect_lte(fit$quadrature_error, fit$quadrature_accuracy)
  # 1 logit, 12 thresholds, 6 shared loadings, 1 correlation.
  expect_identical(fit$n_parameters, 20L)
  expect_identical(length(coef(fit)), 20L)
  expect_true("factor_covariance.shared.spatial.verbal" %in% names(coef(fit)))
  covariance <- vcov(fit)
  expect_identical(dimnames(covariance), list(names(coef(fit)), names(coef(fit))))
  expect_gt(min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values), 0)
  robust <- vcov(fit, type = "robust")
  expect_gt(min(eigen(robust, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_equal(as.numeric(logLik(fit)), fit$log_likelihood)
  expect_identical(attr(logLik(fit), "df"), 20L)
  expect_identical(nobs(fit), nrow(data))
  tables <- get_results(fit, "all")
  loadings <- tables$loadings
  expect_identical(names(loadings), c("profile", "indicator", "factor", "loading",
                                      "standard_error", "conf_low", "conf_high", "boundary"))
  expect_false(any(loadings$boundary))
  expect_identical(nrow(loadings), 12L)
  expect_identical(unique(loadings$factor[loadings$indicator == "u5"]), "spatial")
  expect_false(anyNA(loadings$standard_error))
  covariances <- tables$factor_covariances
  expect_identical(nrow(covariances), 6L)
  # The unit variances are the squared length of a row of the Cholesky factor
  # of the correlation matrix, r^2 + (1 - r^2): one to the last bit or next
  # to it, as the correlation falls.
  expect_equal(covariances$covariance[covariances$factor == covariances$with], rep(1, 4),
               tolerance = 1e-14)
  expect_true(all(is.na(covariances$standard_error[covariances$factor == covariances$with])))
  correlation <- covariances[covariances$factor != covariances$with, ]
  expect_identical(correlation$covariance[1], correlation$covariance[2])
  expect_lt(abs(correlation$covariance[1]), 1)
  expect_identical(nrow(tables$factor_means), 4L)
  expect_identical(tables$factor_means$mean, rep(0, 4))
  expect_equal(rowSums(fit$posteriors), rep(1, nrow(data)), tolerance = 1e-12)
  scores <- tables$factor_scores
  expect_identical(names(scores), c("row", "profile", "factor", "estimate",
                                    "standard_deviation"))
  expect_identical(nrow(scores), 2L * nrow(data))
  expect_true(all(scores$standard_deviation > 0))
  expect_true(all(c("factor_score_verbal", "factor_score_spatial") %in%
                    names(tables$assignments)))
  expect_identical(tables$fit$n_factors, 2L)
  expect_identical(tables$coefficients$factor[tables$coefficients$block == "factor_covariance"],
                   "spatial")
  # The response probabilities of a profile average over both factors. They
  # are compared with the proportions among the rows weighted by their
  # posterior probability of the profile, the sample's estimate of the same
  # quantity; the rows assigned to a profile are a selected group, with
  # proportions further from the middle than the profile's.
  responses <- tables$responses
  fitted <- vapply(1:2, function(profile) {
    responses$probability[responses$profile == profile & responses$category == "1"]
  }, numeric(6))
  weighted <- crossprod(as.matrix(data), fit$posteriors) /
    rep(colSums(fit$posteriors), each = 6)
  expect_lt(max(abs(fitted - weighted)), 0.03)
  # And the mixture of the profiles with the proportions of the whole sample.
  expect_lt(max(abs(drop(fitted %*% fit$profile_probabilities) - colMeans(data))), 0.02)
  expect_output(print(fit), "2 factors \\(confirmatory\\)")
  # The loadings plot has a panel for each factor.
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    drawn <- plot(fit)
    expect_s3_class(drawn, "ggplot")
    expect_s3_class(drawn$facet, "FacetWrap")
    expect_identical(levels(drawn$data$factor), c("verbal", "spatial"))
  }
  expect_identical(nrow(as.data.frame(fit)), 20L)
  expect_error(as.data.frame(fit, what = "all"), class = "latents_bad_argument")
  expect_output(print(fit), "Gauss-Hermite points per factor")
  expect_output(print(summary(fit)), "Gauss-Hermite points per factor")
})

test_that("a list of one factor is the one-factor model on the other engine", {
  data <- fmq_sample()
  vars <- names(data)
  one <- quietly(fmm(data, vars, n_profiles = 2, categorical = vars, n_starts = 2,
                     n_screen = 6, seed = 3))
  listed <- quietly(fmm(data, vars, n_profiles = 2, n_factors = list(f = vars),
                        categorical = vars, n_starts = 2, n_screen = 6, seed = 3))
  expect_true(one$converged && listed$converged)
  expect_identical(listed$n_parameters, one$n_parameters)
  expect_equal(listed$log_likelihood, one$log_likelihood, tolerance = 1e-8)
  # The same maximum up to the order of the profiles.
  order <- if (abs(listed$profile_probabilities[1] - one$profile_probabilities[1]) <
               abs(listed$profile_probabilities[2] - one$profile_probabilities[1])) 1:2 else 2:1
  expect_equal(unname(listed$profile_probabilities[order]), unname(one$profile_probabilities),
               tolerance = 1e-4)
  expect_equal(get_results(listed, "loadings")$loading[1:6],
               get_results(one, "loadings")$loading[1:6], tolerance = 1e-4)
  expect_equal(unname(listed$posteriors[, order]), unname(one$posteriors), tolerance = 1e-4)
})

test_that("the one-factor fit is what it was before several factors were taken", {
  # R/factor-mixture-categorical.R at 8efaa29b (1.8.13), this sample and
  # seed: values recorded there on the test machine.
  fit <- quietly(fmm(fmq_sample(400), paste0("u", 1:6), n_profiles = 2,
                     categorical = paste0("u", 1:6), n_starts = 2, n_screen = 6, seed = 3))
  expect_null(fit$n_factors)
  expect_null(fit$spec$multi)
  expect_identical(names(fit$factor_scores), c("estimate", "standard_deviation"))
  expect_identical(names(get_results(fit, "fit")),
                   c("n_profiles", "loadings", "intercepts", "factor_variances",
                     "log_likelihood", "n_parameters", "aic", "bic", "sabic",
                     "n_observations", "converged", "boundary", "n_best_replicated",
                     "n_nodes", "quadrature_error", "max_score", "coincident_profiles"))
  expect_output(print(fit), "one factor")
  expect_output(print(fit), "quadrature nodes")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(fit)$facet, "FacetNull")
  }
})

test_that("freeing the covariance matrix in each profile cannot lower the likelihood", {
  # Eight items, four a factor: with three a factor and a covariance matrix
  # in each profile this model has no interior maximum at 1500 rows (a factor
  # variance of exp(5.7) in one profile, exp(-6.9) in the other).
  data <- fmq_wide()
  sets <- list(verbal = paste0("u", 1:4), spatial = paste0("u", 5:8))
  equal <- fmq_fit(data, sets)
  varying <- fmq_fit(data, sets, factor_variances = "varying")
  expect_true(equal$converged && varying$converged)
  # Shared loadings: unit variances with one correlation matrix is the model
  # of one covariance matrix, which a matrix in each profile contains.
  expect_identical(varying$n_parameters, equal$n_parameters + 3L)
  expect_gte(varying$log_likelihood, equal$log_likelihood - 1e-6)
  covariances <- get_results(varying, "factor_covariances")
  expect_identical(nrow(covariances), 6L)
  variances <- covariances[covariances$factor == covariances$with, ]
  expect_true(all(variances$conf_low < variances$covariance &
                    variances$covariance < variances$conf_high))
  # Reference loadings are one and have no standard error.
  loadings <- get_results(varying, "loadings")
  reference <- loadings$indicator %in% c("u1", "u5")
  expect_identical(loadings$loading[reference], rep(1, 4))
  expect_true(all(is.na(loadings$standard_error[reference])))
})

test_that("the order of the factors and the exploratory form do not change the likelihood", {
  data <- fmq_sample()
  fit <- fmq_base()
  # Both orders end at one maximum (their log likelihoods 5.9e-6 apart), each
  # from both of its starts. Before half of the starts came from a latent
  # class solution, one start of the second order stopped short of a maximum
  # above the reported one, and the fit warned of it.
  expect_no_warning(swapped <- fmq_fit(data, n_factors = fmq_sets[2:1]),
                    message = "ended at a higher log likelihood")
  expect_equal(swapped$log_likelihood, fit$log_likelihood, tolerance = 1e-7)
  expect_identical(c(fit$n_best_replicated, swapped$n_best_replicated), c(2L, 2L))
  # Two exploratory factors contain the confirmatory model with a free
  # correlation (a rotation of it), and one factor.
  exploratory <- fmq_fit(data, n_factors = 2)
  expect_true(is.null(exploratory$factor_indicators))
  expect_gte(exploratory$log_likelihood, fit$log_likelihood - 1e-5)
  loadings <- get_results(exploratory, "loadings")
  expect_false(any(loadings$indicator == "u1" & loadings$factor == "factor_2"))
  expect_output(print(exploratory), "2 factors \\(exploratory\\)")
})

test_that("ordinal and count indicators, missing responses and equal thresholds are fitted", {
  set.seed(8)
  n <- 1500
  profile <- rbinom(n, 1, 0.5)
  f <- cbind(rnorm(n, 1.5 * profile), rnorm(n, -1.2 * profile))
  cut <- function(x, at) rowSums(outer(x, at, ">"))
  data <- data.frame(
    o1 = cut(f[, 1] + rlogis(n), c(-1, 0.5, 2)), b1 = cut(1.2 * f[, 1] + rlogis(n), 0.3),
    c1 = rpois(n, exp(0.2 + 0.4 * f[, 1])), o2 = cut(f[, 2] + rlogis(n), c(-1.5, 0)),
    b2 = cut(0.9 * f[, 2] + rlogis(n), -0.4), c2 = rpois(n, exp(0.5 + 0.3 * f[, 2])))
  data$b1[sample(n, 100)] <- NA
  data$c2[sample(n, 100)] <- NA
  mixed <- function(...) {
    fmm(data, names(data), n_profiles = 2,
        n_factors = list(f = c("o1", "b1", "c1"), g = c("o2", "b2", "c2")),
        intercepts = "equal", categorical = c("b1", "b2"), ordinal = c("o1", "o2"),
        count = c("c1", "c2"), ordinal_model = "cumulative", missing = "fiml",
        n_starts = 2, n_screen = 4, seed = 2, ...)
  }
  # A covariance matrix in each profile: in this sample the second profile's
  # factors end correlated at -1 (covariance -0.582, variances 0.302 and
  # 1.122). The covariance is held there, and the others have their errors.
  expect_warning(singular <- mixed(factor_variances = "varying"), class = "latents_boundary")
  expect_true(singular$boundary)
  held <- singular$parameters$covariances[[2]]
  expect_lt(abs(abs(stats::cov2cor(held)[1, 2]) - 1), 1e-3)
  coefficients <- get_results(singular, "coefficients")
  expect_identical(coefficients$parameter[coefficients$boundary],
                   "factor_covariance.profile_2.g.f")
  expect_identical(is.na(coefficients$standard_error), coefficients$boundary)
  expect_identical(unname(is.na(diag(vcov(singular)))), coefficients$boundary)
  # Unit variances and one correlation: an interior maximum.
  fit <- quietly(mixed())
  expect_true(fit$converged)
  expect_false(fit$boundary)
  means <- get_results(fit, "factor_means")
  expect_identical(means$mean[means$profile == 1], c(0, 0))
  expect_false(anyNA(means$standard_error[means$profile == 2]))
  expect_identical(nrow(get_results(fit, "intercepts")), 4L)
  expect_identical(nrow(get_results(fit, "count_means")), 4L)
  thresholds <- get_results(fit, "thresholds")
  ordered <- thresholds$threshold[thresholds$indicator == "o1" & thresholds$profile == 1]
  expect_true(all(diff(ordered) > 0))
  # A count's mean in a profile: exp(nu + lambda' alpha + lambda' Psi lambda / 2).
  parameters <- fit$parameters
  expected <- exp(parameters$thresholds[[3]][2, 1] +
                    sum(parameters$loadings[2, 3, ] * parameters$means[2, ]) +
                    drop(parameters$loadings[2, 3, ] %*% parameters$covariances[[2]] %*%
                           parameters$loadings[2, 3, ]) / 2)
  count_means <- get_results(fit, "count_means")
  expect_equal(count_means$mean[count_means$indicator == "c1" & count_means$profile == 2],
               expected, tolerance = 1e-10)
})

test_that("simulate() draws the fitted model, with the fit's columns and levels", {
  data <- fmq_sample()
  fit <- fmq_base()
  drawn <- simulate(fit, seed = 4, n = 4000)
  expect_identical(names(drawn), c("sim", names(data), "true_class"))
  expect_identical(nrow(drawn), 4000L)
  numbers <- vapply(drawn[names(data)], function(column) as.numeric(as.character(column)),
                    numeric(4000))
  # The marginal proportions of the draws are the model's.
  responses <- get_results(fit, "responses")
  model <- vapply(names(data), function(item) {
    rows <- responses[responses$indicator == item & responses$category == "1", ]
    sum(rows$probability * fit$profile_probabilities[rows$profile])
  }, numeric(1))
  expect_lt(max(abs(colMeans(numbers) - model)), 0.03)
  # And so is the association the two factors leave within a set of items.
  expect_gt(stats::cor(numbers[, 1], numbers[, 2]), stats::cor(numbers[, 1], numbers[, 4]))
  expect_identical(simulate(fit, seed = 4, n = 50), simulate(fit, seed = 4, n = 50))
})

test_that("Monte Carlo integration reaches the product rule's fit", {
  data <- fmq_sample()
  fit <- fmq_base()
  drawn <- fmq_fit(data, integration_points = c(montecarlo = 600))
  expect_identical(drawn$integration, "montecarlo")
  expect_identical(drawn$n_nodes, 600L)
  # 600 draws a response pattern: the two maxima were 0.56 apart on these
  # 1500 rows (mini-ci 20261223-234823).
  expect_lt(abs(drawn$log_likelihood - fit$log_likelihood), 1)
  expect_lt(max(abs(coef(drawn) - coef(fit))), 0.1)
  expect_gt(drawn$quadrature_error, 0)
  expect_identical(get_results(drawn, "fit")$integration, "montecarlo")
  expect_output(print(drawn), "Monte Carlo draws")
})

test_that("a loading that runs off ends as an unsettled boundary fit, not a silent one", {
  # 500 rows of the same model: one loading grows without bound, the item's
  # response curve becomes a step, and each finer rule moves the likelihood.
  data <- fmq_sample(500)
  conditions <- character()
  fit <- withCallingHandlers(
    fmm(data, names(data), n_profiles = 2, n_factors = fmq_sets, categorical = names(data),
        n_starts = 2, n_screen = 4, seed = 5),
    warning = function(condition) {
      conditions <<- c(conditions, class(condition)[1L])
      invokeRestart("muffleWarning")
    })
  expect_false(fit$converged)
  expect_gt(fit$quadrature_error, fit$quadrature_accuracy)
  expect_true("latents_unconverged" %in% conditions)
  expect_gt(max(abs(get_results(fit, "loadings")$loading)), 5)
  # The ladder stopped where a finer rule no longer halved the error.
  expect_lt(fit$n_nodes, 65L)
  expect_true(.fmq_stalled(fit$spec, 0.3, 0.5))
  expect_false(.fmq_stalled(fit$spec, 0.2, 0.5))
  expect_false(.fmq_stalled(fit$spec, 0.3, Inf))
  expect_false(.fmq_stalled(list(multi = NULL), 0.3, 0.5))
})

test_that("a start is evaluated and nothing is moved with max_iter = 0", {
  # Every start as it was drawn.
  drawn <- list()
  draw <- .fmc_start
  testthat::local_mocked_bindings(.fmc_start = function(spec, design) {
    theta <- draw(spec, design)
    drawn[[length(drawn) + 1L]] <<- list(theta = theta, spec = spec)
    theta
  })
  fit <- fmq_fit(fmq_sample(200), max_iter = 0)
  expect_identical(length(drawn), 4L)
  # The reported parameters are one of the starts, on the reported scale and
  # with the signs of its factors settled; no other start is as near.
  distance <- vapply(drawn, function(start) {
    reported <- .fmc_natural(.fmc_canonical_sign(start$theta, start$spec), start$spec)
    max(abs(unname(reported) - unname(coef(fit))))
  }, numeric(1))
  expect_lt(min(distance), 1e-12)
  expect_gt(sort(distance)[2L], 1e-3)
  expect_identical(fit$newton_steps, 0L)
  expect_true(all(fit$starts$iterations %in% c(0L, NA)))
  expect_true(all(fit$starts$newton_steps %in% c(0L, NA)))
  expect_false(fit$converged)
  expect_error(vcov(fit), class = "latents_boundary_fit")
  expect_true(all(is.na(get_results(fit, "coefficients")$standard_error)))
})

# ---- refusals --------------------------------------------------------------

test_that("models of several factors that cannot be fitted are refused by class", {
  data <- fmq_sample(100)
  vars <- names(data)
  refuse <- function(..., class = "latents_bad_argument") {
    expect_error(fmm(data, vars, n_profiles = 2, categorical = vars, ...), class = class)
  }
  # No count, and no more factors than a model has indicators for.
  refuse(n_factors = 0)
  refuse(n_factors = 1.5)
  refuse(n_factors = 6)
  refuse(n_factors = "two")
  # Rasch loadings need each factor's indicators.
  refuse(n_factors = 2, loadings = "rasch")
  # Sets that identify no model.
  refuse(n_factors = list(a = "u1", b = c("u2", "u3")), class = "latents_unidentified")
  refuse(n_factors = list(a = c("u1", "u2"), b = c("u1", "u3")), class = "latents_unidentified")
  refuse(n_factors = list(a = c("u1", "nope")))
  refuse(n_factors = list(a = c("u1", "u2"), a = c("u3", "u4")))
  # The switches the one-factor model refuses.
  refuse(n_factors = fmq_sets, factor_variances = "zero")
  refuse(n_factors = fmq_sets, variance_model = "varying")
  refuse(n_factors = fmq_sets, intercepts = "equal", loadings = "varying")
  # The integration rule.
  refuse(n_factors = fmq_sets, integration_points = 2)
  refuse(n_factors = fmq_sets, integration_points = "simpson")
  refuse(n_factors = fmq_sets, integration_points = c(montecarlo = 11))
  refuse(n_factors = fmq_sets, integration_points = 150)
  # One factor has its own rule and no such control.
  expect_error(fmm(data, vars, n_profiles = 2, categorical = vars, integration_points = 15),
               "one factor", class = "latents_bad_argument")
  # Blocks of repeated items take one factor.
  expect_error(fmm(data, list(a = vars[1:3], b = vars[4:6]), n_profiles = 2,
                   categorical = vars, n_factors = 2), class = "latents_bad_argument")
})

test_that("too many dimensions for a product rule are refused, with the rule that takes them", {
  set.seed(1)
  wide <- as.data.frame(matrix(rbinom(60 * 22, 1, 0.5), 60, 22))
  vars <- names(wide)
  sets <- stats::setNames(lapply(0:10, function(a) vars[2 * a + 1:2]), paste0("f", 1:11))
  expect_error(fmm(wide, vars, n_profiles = 2, categorical = vars, n_factors = sets),
               "montecarlo", class = "latents_bad_argument")
  expect_error(fmm(wide, vars, n_profiles = 2, categorical = vars, n_factors = sets[1:4],
                   integration_points = 15), "50,625 nodes", class = "latents_bad_argument")
  expect_identical(.fmq_integration(NULL, 9L), list(method = "gauss_hermite", points = 3L))
  expect_identical(.fmq_integration(NULL, 4L), list(method = "gauss_hermite", points = 5L))
  expect_identical(.fmq_integration("montecarlo", 11L)$method, "montecarlo")
  expect_error(.fmq_integration(NULL, 10L), class = "latents_bad_argument")
})

test_that("a model the response table cannot identify is refused", {
  # Four binary items in two factors, loadings and a correlation in each of
  # two profiles: 19 parameters for 15 free cells.
  data <- fmq_sample(100)[1:4]
  expect_error(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                   n_factors = list(a = c("u1", "u2"), b = c("u3", "u4")),
                   loadings = "varying", factor_variances = "varying"),
               class = "latents_unidentified")
  # Five items in two exploratory factors, a covariance matrix in each of
  # two profiles: parameters the table moves in fewer directions.
  five <- fmq_sample(100)[1:5]
  spec <- .fmq_spec(names(five), rep("binary", 5), rep(2L, 5), 2L, "varying", "varying",
                    "varying", "adjacent", fmq_factors(2, names(five)))
  expect_identical(spec$n, 29L)
  expect_true(is.na(.fmq_jacobian_rank(
    .fmq_spec(c("a", "b", "c"), c("binary", "count", "binary"), c(2L, NA, 2L), 2L, "equal",
              "varying", "equal", "adjacent", fmq_factors(2, c("a", "b", "c"))))))
  identified <- .fmq_spec(paste0("u", 1:6), rep("binary", 6), rep(2L, 6), 2L, "equal",
                          "varying", "equal", "adjacent", fmq_factors(fmq_sets, paste0("u", 1:6)))
  expect_identical(.fmq_jacobian_rank(identified), identified$n)
})

test_that("a free covariance matrix is at the edge by its factors' own variances and their correlation, in either order", {
  vars <- paste0("u", 1:6)
  natural <- .fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "equal", "varying",
                       "varying", "adjacent", fmq_factors(fmq_sets, vars))
  spec <- .fmc_working(natural)
  theta <- .fmc_to_working(fmq_point(natural), spec)
  holder <- .fmq_holders(spec)[[1L]]
  lower <- .fmc_lower(spec, 1e-4)[holder$positions]
  # The bounded coordinates are the two standard deviations.
  expect_identical(lower, c(log(1e-4) / 2, log(1e-4) / 2, -Inf))
  expect_identical(holder$positions[1:2], .fmq_scale_positions(spec)[1:2])
  edge_of <- function(covariance) {
    point <- theta
    point[holder$positions] <- .fmq_chart_inverse(covariance, "free", 2L)
    edge <- .fmq_edge(point, spec, 1e-4)
    rows <- do.call(rbind, edge$rows)
    list(held = match(edge$held, holder$positions), named = match(edge$named, holder$positions),
         parameter = rows$parameter, factor = rows$factor, estimate = rows$estimate,
         bound = .fmq_correlation_bound(point, spec, 1e-4)[holder$positions])
  }
  matrix_of <- function(first, second, correlation) {
    covariance <- correlation * sqrt(first * second)
    matrix(c(first, covariance, covariance, second), 2, 2)
  }
  turned <- function(covariance) covariance[2:1, 2:1]
  # Away from the edge nothing is held, in either order.
  inside <- matrix_of(1, 0.001, 0.96)
  invisible(lapply(list(edge_of(fmq_covariance_of(theta, spec)), edge_of(inside),
                        edge_of(turned(inside))), function(found) {
    expect_identical(found$held, integer())
    expect_identical(found$named, integer())
    expect_null(found$parameter)
  }))
  # A correlation beyond 0.9 is tried where it leaves a share of
  # `min_variance`, whichever factor is small.
  expect_equal(edge_of(inside)$bound, c(NA, NA, atanh(sqrt(1 - 1e-4))))
  expect_equal(edge_of(turned(inside))$bound, c(NA, NA, atanh(sqrt(1 - 1e-4))))
  expect_equal(edge_of(matrix_of(1, 0.001, -0.96))$bound, c(NA, NA, -atanh(sqrt(1 - 1e-4))))
  expect_identical(edge_of(matrix_of(1, 0.001, 0.5))$bound, rep(NA_real_, 3))
  # A correlation of one: the correlation is held, both variances stay free.
  one <- matrix_of(4, 0.09, 0.99999)
  invisible(lapply(list(edge_of(one), edge_of(turned(one))), function(found) {
    expect_identical(found$held, 3L)
    expect_identical(found$named, 3L)
    expect_identical(found$parameter, "correlation")
    expect_identical(found$factor, "verbal and spatial")
    expect_equal(found$estimate, 0.99999, tolerance = 1e-9)
  }))
  # A factor without variance: its standard deviation and its correlation
  # are held, the other factor's variance stays free.
  none <- matrix_of(1, 1e-4, 0.5)
  second <- edge_of(none)
  expect_identical(sort(second$held), c(2L, 3L))
  expect_identical(sort(second$named), c(2L, 3L))
  expect_identical(second$parameter, "factor variance")
  expect_identical(second$factor, "spatial")
  expect_equal(second$estimate, 1e-4, tolerance = 1e-9)
  first <- edge_of(turned(none))
  expect_identical(sort(first$held), c(1L, 3L))
  expect_identical(sort(first$named), c(1L, 3L))
  expect_identical(first$parameter, "factor variance")
  expect_identical(first$factor, "verbal")
  expect_equal(first$estimate, 1e-4, tolerance = 1e-9)
})

test_that("three factors: a factor without variance, and a factor the other two explain", {
  vars <- paste0("u", 1:9)
  sets <- list(a = vars[1:3], b = vars[4:6], c = vars[7:9])
  natural <- .fmq_spec(vars, rep("binary", 9), rep(2L, 9), 2L, "equal", "varying",
                       "varying", "adjacent", fmq_factors(sets, vars))
  spec <- .fmc_working(natural)
  theta <- .fmc_to_working(fmq_point(natural), spec)
  holder <- .fmq_holders(spec)[[1L]]
  edge_of <- function(covariance) {
    point <- theta
    point[holder$positions] <- .fmq_chart_inverse(covariance, "free", 3L)
    edge <- .fmq_edge(point, spec, 1e-4)
    rows <- do.call(rbind, edge$rows)
    list(held = sort(match(edge$held, holder$positions)),
         named = sort(match(edge$named, holder$positions)),
         parameter = rows$parameter, factor = rows$factor)
  }
  correlation <- matrix(c(1, 0.3, 0.5, 0.3, 1, 0.2, 0.5, 0.2, 1), 3, 3)
  # The positions: three standard deviations, then the cells (2,1), (3,1),
  # (3,2). Whichever factor is without variance, what is held is its standard
  # deviation and its correlations with the other two.
  invisible(lapply(1:3, function(a) {
    sizes <- replace(c(1.5, 0.7, 1.1), a, 0.01)
    found <- edge_of(sizes * correlation * rep(sizes, each = 3))
    cells <- .fmq_lower_cells(3L)
    with_a <- 3L + which(cells[, 1L] == a | cells[, 2L] == a)
    expect_identical(found$held, sort(c(a, with_a)))
    expect_identical(found$named, sort(c(a, with_a)))
    expect_identical(found$parameter, "factor variance")
    expect_identical(found$factor, names(sets)[a])
  }))
  # The third factor is the sum of the first two, which are not correlated at
  # one with it: its last partial correlation is held, the variances are free.
  joint <- tcrossprod(rbind(c(1, 0), c(0, 1), c(0.8, 0.6))) * tcrossprod(c(1.5, 0.7, 1.1))
  found <- edge_of(joint)
  expect_identical(found$held, 6L)
  expect_identical(found$parameter, "variance beyond the other factors'")
  expect_identical(found$factor, "c")
})

test_that("a factor of two indicators is identified through its correlation, or refused", {
  rank_of <- function(vars, sets, loadings, variances) {
    spec <- .fmq_spec(vars, rep("binary", length(vars)), rep(2L, length(vars)), 2L, loadings,
                      "varying", variances, "adjacent", fmq_factors(sets, vars))
    list(spec = spec, rank = .fmq_jacobian_rank(spec))
  }
  u <- paste0("u", 1:6)
  # Two indicators beside a correlated factor of four, or of three: the
  # second loading is found from the associations across the factors.
  invisible(lapply(list(c("equal", "equal"), c("equal", "varying"), c("varying", "equal"),
                        c("varying", "varying"), c("rasch", "varying")), function(switch) {
    wide <- rank_of(u, list(a = u[1:2], b = u[3:6]), switch[1], switch[2])
    expect_identical(wide$rank, wide$spec$n)
    expect_silent(.fmc_check_identified(wide$spec))
  }))
  three_pairs <- rank_of(u, list(a = u[1:2], b = u[3:4], c = u[5:6]), "equal", "equal")
  expect_identical(three_pairs$rank, three_pairs$spec$n)
  # Two factors of two indicators with a covariance matrix in each profile:
  # 17 parameters, 15 directions.
  pairs <- rank_of(u[1:4], list(a = u[1:2], b = u[3:4]), "equal", "varying")
  expect_identical(pairs$spec$n, 17L)
  expect_identical(pairs$rank, 15L)
  expect_error(.fmc_check_identified(pairs$spec), class = "latents_not_identified")
  data <- fmq_sample(100)[1:4]
  expect_error(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                   n_factors = list(a = c("u1", "u2"), b = c("u3", "u4")),
                   factor_variances = "varying"),
               class = "latents_unidentified")
  # A factor of one indicator is refused before any count.
  expect_error(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                   n_factors = list(a = "u1", b = c("u2", "u3", "u4"))),
               class = "latents_unidentified")
})

test_that("the factor covariances are counted once where they are shared", {
  vars <- paste0("u", 1:9)
  sets <- list(a = vars[1:3], b = vars[4:6], c = vars[7:9])
  count <- function(loadings, variances, block, k = 3L) {
    spec <- .fmq_spec(vars, rep("binary", 9), rep(2L, 9), k, loadings, "varying", variances,
                      "adjacent", fmq_factors(sets, vars))
    sum(spec$block %in% block)
  }
  # Unit variances and one correlation matrix: q (q - 1) / 2, whatever the
  # number of profiles.
  expect_identical(count("equal", "equal", "factor_covariance"), 3L)
  expect_identical(count("equal", "equal", "factor_variance"), 0L)
  expect_identical(count("equal", "equal", "loading"), 9L)
  expect_identical(count("varying", "equal", "loading"), 27L)
  # A covariance matrix in each profile: q variances and q (q - 1) / 2
  # covariances a profile, a reference loading fixed for each factor.
  expect_identical(count("equal", "varying", "factor_covariance"), 9L)
  expect_identical(count("equal", "varying", "factor_variance"), 9L)
  expect_identical(count("equal", "varying", "loading"), 6L)
  expect_identical(count("varying", "varying", "loading"), 18L)
  # Rasch loadings: one covariance matrix, or one a profile.
  expect_identical(count("rasch", "equal", c("factor_variance", "factor_covariance")), 6L)
  expect_identical(count("rasch", "varying", c("factor_variance", "factor_covariance")), 18L)
})

test_that("factor_variances sets the correlations of a confirmatory model", {
  vars <- paste0("u", 1:6)
  count <- function(value, block, loadings = "equal") {
    spec <- .fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, loadings, "varying", value,
                      "adjacent", fmq_factors(fmq_sets, vars))
    c(total = spec$n, block = sum(spec$block %in% block))
  }
  free <- c("factor_variance", "factor_covariance")
  # "equal": one correlation for each pair of factors, shared by the profiles.
  expect_identical(count("equal", free), c(total = 20L, block = 1L))
  # "uncorrelated": none, and the same loadings.
  expect_identical(count("uncorrelated", free), c(total = 19L, block = 0L))
  expect_identical(count("uncorrelated", "loading"), count("equal", "loading") - c(1L, 0L))
  expect_identical(count("uncorrelated", free, "varying"), c(total = 25L, block = 0L))
  # "varying": two variances and a covariance in each profile, a reference
  # loading fixed for each factor.
  expect_identical(count("varying", free), c(total = 23L, block = 6L))
  expect_identical(count("varying", "loading")[["block"]], 4L)

  correlated <- fmq_base()
  orthogonal <- fmq_fit(factor_variances = "uncorrelated")
  expect_true(orthogonal$converged)
  expect_identical(orthogonal$factor_variances, "uncorrelated")
  expect_identical(attr(logLik(orthogonal), "df"), attr(logLik(correlated), "df") - 1L)
  # Nested in the correlated model, whose data have a correlation of 0.4.
  expect_lt(as.numeric(logLik(orthogonal)), as.numeric(logLik(correlated)) - 1)
  expect_identical(unname(orthogonal$parameters$covariances[[1]]), diag(2))
  expect_identical(unname(orthogonal$parameters$covariances[[2]]), diag(2))
  expect_false(any(startsWith(names(coef(orthogonal)), "factor_covariance")))
  expect_false(anyNA(sqrt(diag(vcov(orthogonal)))))
  expect_output(print(orthogonal))
  # The loadings of each factor are positive in sum: the sign is settled.
  loadings <- get_results(orthogonal, "loadings")
  expect_true(all(tapply(loadings$loading, loadings$factor, sum) > 0))

  data <- fmq_sample(100)
  refused <- function(...) {
    expect_error(fmm(data, names(data), n_profiles = 2, categorical = names(data),
                     factor_variances = "uncorrelated", ...), class = "latents_bad_argument")
  }
  refused(n_factors = 2)
  refused(n_factors = 1)
  refused(n_factors = list(f = names(data)))
  refused(n_factors = fmq_sets, loadings = "rasch")
})

test_that("continuous and categorical indicators count the factor correlations alike", {
  # The continuous route takes "uncorrelated" from the change that made its
  # confirmatory factors correlated; without it there is nothing to compare.
  skip_if_not(exists(".latents_check_uncorrelated", asNamespace("latents"), inherits = FALSE),
              "the continuous route has no `factor_variances = \"uncorrelated\"` here")
  set.seed(3)
  n <- 400
  profile <- rbinom(n, 1, 0.5)
  first <- rnorm(n)
  f <- cbind(first, 0.5 * first + sqrt(0.75) * rnorm(n))
  y <- vapply(1:6, function(item) {
    f[, (item > 3) + 1L] + 1.5 * profile * (-1)^item + rnorm(n)
  }, numeric(n))
  continuous <- as.data.frame(y)
  names(continuous) <- paste0("u", 1:6)
  binary <- as.data.frame(1 * (y > 0))
  names(binary) <- names(continuous)
  df <- function(data, value, ...) {
    fit <- quietly(fmm(data, names(data), n_profiles = 2, n_factors = fmq_sets,
                       factor_variances = value, n_starts = 2, seed = 1, ...))
    attr(logLik(fit), "df")
  }
  pairs <- 1  # two factors; the degrees of freedom are doubles
  gain <- c(continuous = df(continuous, "equal") - df(continuous, "uncorrelated"),
            categorical = df(binary, "equal", categorical = names(binary), n_screen = 4) -
              df(binary, "uncorrelated", categorical = names(binary), n_screen = 4))
  expect_identical(gain, c(continuous = pairs, categorical = pairs))
})

test_that("half of the starts take their profiles from a latent class solution", {
  set.seed(31)
  n <- 600
  group <- rbinom(n, 1, 0.4)
  values <- cbind(vapply(1:4, function(item) rbinom(n, 1, ifelse(group == 1, 0.85, 0.15)) + 1,
                         numeric(n)),
                  rpois(n, ifelse(group == 1, 4, 0.5)))
  values[sample(n, 40), 2] <- NA
  design <- .fmc_design(values)
  vars <- paste0("y", 1:5)
  spec <- .fmq_spec(vars, c(rep("binary", 4), "count"), c(rep(2L, 4), NA), 2L, "equal",
                    "varying", "equal", "adjacent",
                    fmq_factors(list(a = vars[1:3], b = vars[4:5]), vars))
  random <- matrix(stats::rexp(design$n_patterns * 2)^2, design$n_patterns, 2)
  random <- random / rowSums(random)
  shares <- .fmq_class_shares(spec, design, random)
  expect_identical(dim(shares), dim(random))
  expect_equal(rowSums(shares), rep(1, design$n_patterns), tolerance = 1e-12)
  expect_true(all(shares >= 0))
  # The two groups are far apart: every pattern is given to one profile,
  # and the profiles have the groups' sizes.
  expect_gt(mean(pmax(shares[, 1], shares[, 2]) > 0.9), 0.8)
  sizes <- colSums(design$weights * shares) / sum(design$weights)
  expect_equal(sort(sizes), c(0.4, 0.6), tolerance = 0.06)
  # No step: the shares given.
  expect_identical(.fmq_class_shares(spec, design, random, iterations = 0L), random)
  # The starts differ in their thresholds across the profiles when the
  # shares are a latent class solution, and both kinds are drawn.
  working <- .fmc_working(spec)
  set.seed(5)
  gaps <- vapply(1:40, function(start) {
    theta <- .fmc_natural(.fmq_start(working, design), working)
    abs(theta[["threshold.profile_1.y1.1"]] - theta[["threshold.profile_2.y1.1"]])
  }, numeric(1))
  expect_gt(sum(gaps > 2), 8)
  expect_gt(sum(gaps < 1), 8)
})

test_that("with shared thresholds no start is taken from a latent class solution", {
  # The shares of a start set the thresholds of each profile. With thresholds
  # shared by the profiles (`intercepts = "equal"`) they set the profile
  # sizes only, and a latent class solution says nothing the start uses
  # about the factor means: such starts lost the maximum of a model whose
  # profiles differ in their factor means (test-fmm-rotation-categorical.R).
  set.seed(32)
  n <- 400
  group <- rbinom(n, 1, 0.45)
  values <- vapply(1:6, function(item) {
    rbinom(n, 1, plogis(rnorm(n) + ifelse(group == 1, 1.5, -1) * c(1, -1)[item %% 2 + 1])) + 1
  }, numeric(n))
  design <- .fmc_design(values)
  vars <- paste0("u", 1:6)
  spec_of <- function(intercepts) {
    .fmc_working(.fmq_spec(vars, rep("binary", 6), rep(2L, 6), 2L, "equal", intercepts,
                           "equal", "adjacent", .latents_fmm_factors(2, vars)))
  }
  used <- 0L
  local_mocked_bindings(.fmq_class_shares = function(spec, design, shares, ...) {
    used <<- used + 1L
    shares
  })
  set.seed(5)
  shared <- lapply(1:30, function(start) .fmq_start(spec_of("equal"), design))
  expect_identical(used, 0L)
  expect_false(anyNA(unlist(shared)))
  # Thresholds in each profile: about half of the starts are.
  for (start in 1:30) .fmq_start(spec_of("varying"), design)
  expect_gt(used, 5L)
  expect_lt(used, 25L)
})
