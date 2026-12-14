# fmm(variance_model = ): the isotropic, proportional and equal-volume unique
# variances of the parsimonious Gaussian mixture family
# (R/factor-mixture-pgmm.R). The counts, the M-step, the likelihood identity
# and the standard errors are checked here; equivalence with the pgmm package
# is in equivalence/test-fmm-leftovers.R.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

pgmm_data <- function(n = 300L, seed = 11L) {
  set.seed(seed)
  profile <- sample.int(2L, n, replace = TRUE, prob = c(0.45, 0.55))
  factor_score <- stats::rnorm(n)
  loadings <- c(0.9, 0.8, 0.7, 0.6, 0.8, 0.5)
  centres <- rbind(rep(0, 6L), c(1.6, 1.2, 1.4, 0.8, 1.0, 1.2))
  spread <- rbind(rep(0.5, 6L), c(0.9, 0.6, 0.8, 0.7, 0.6, 0.8))
  values <- centres[profile, ] + outer(factor_score, loadings) +
    matrix(stats::rnorm(n * 6L), n, 6L) * spread[profile, ]
  frame <- as.data.frame(values)
  names(frame) <- paste0("y", seq_len(6L))
  frame
}

pgmm_vars <- paste0("y", seq_len(6L))
pgmm_models <- c("isotropic", "isotropic_varying", "proportional", "equal_volume")

# The mixture log likelihood from shares, means and covariance matrices,
# written without the engine.
pgmm_log_likelihood <- function(frame, shares, means, sigmas) {
  x <- as.matrix(frame)
  dense <- vapply(seq_along(shares), function(k) {
    root <- chol(sigmas[[k]])
    z <- backsolve(root, t(sweep(x, 2L, means[k, ])), transpose = TRUE)
    log(shares[k]) - sum(log(diag(root))) - ncol(x) / 2 * log(2 * pi) - colSums(z^2) / 2
  }, numeric(nrow(x)))
  top <- apply(dense, 1L, max)
  sum(top + log(rowSums(exp(dense - top))))
}

# Shares, means and the covariances rebuilt from the loadings and
# unique-variance tables of a fit.
pgmm_parts <- function(fit) {
  loadings <- get_results(fit, "loadings")
  unique_variances <- get_results(fit, "unique_variances")
  k <- fit$n_profiles
  q <- length(unique(loadings$factor))
  # `index` is not a column of the tables, so subset() reads it from here.
  psi <- t(vapply(seq_len(k), function(index) {
    subset(unique_variances, profile == index)$unique_variance
  }, numeric(6L)))
  list(shares = colMeans(matrix(fit$profile_probabilities, ncol = k)),
       means = unname(as.matrix(fit$means)), psi = psi,
       sigmas = lapply(seq_len(k), function(index) {
         block <- matrix(subset(loadings, profile == index)$loading, 6L, q)
         tcrossprod(block) + diag(psi[index, ])
       }))
}

pgmm_fits <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      frame <- pgmm_data()
      grid <- expand.grid(variance_model = c("equal", "varying", pgmm_models),
                          loadings = c("equal", "varying"), stringsAsFactors = FALSE)
      fits <- Map(function(loadings, variance_model) {
        fmm(frame, pgmm_vars, loadings = loadings, variance_model = variance_model,
            n_starts = 6, seed = 5, tol = 1e-11, max_iter = 20000)
      }, grid$loadings, grid$variance_model)
      # Named before the cache is stored: Map() names its result by the
      # loadings alone, and a name set after `<<-` would stay on a local copy.
      names(fits) <- paste(grid$loadings, grid$variance_model)
      cache <<- list(frame = frame, grid = grid, fits = fits)
    }
    cache
  }
})

test_that("the codes and the counts are McNicholas and Murphy's", {
  expect_identical(.latents_factor_code("equal", "isotropic", 1), "CCC-1")
  expect_identical(.latents_factor_code("equal", "isotropic_varying", 1), "CUC-1")
  expect_identical(.latents_factor_code("varying", "isotropic", 2), "UCC-2")
  expect_identical(.latents_factor_code("varying", "isotropic_varying", 2), "UUC-2")
  expect_identical(.latents_factor_code("equal", "proportional", 1), "CCUU-1")
  expect_identical(.latents_factor_code("varying", "proportional", 1), "UCUU-1")
  expect_identical(.latents_factor_code("equal", "equal_volume", 1), "CUCU-1")
  expect_identical(.latents_factor_code("varying", "equal_volume", 1), "UUCU-1")
  # The four diagonal structures keep their codes and what is read from them.
  expect_identical(.latents_factor_code("equal", "varying", 2), "CUU-2")
  expect_identical(.latents_factor_code("varying", "equal", 2), "UCU-2")
  expect_identical(.latents_factor_structure("CUU-2")[c("code", "loadings_shared",
                                                        "uniqueness_shared", "n_factors")],
                   list(code = "CUU", loadings_shared = TRUE, uniqueness_shared = FALSE,
                        n_factors = 2L))
  expect_identical(.latents_factor_structure("UCU-1")$variance_model, "equal")
  expect_null(.latents_factor_structure("CCCU-1"))
  expect_null(.latents_factor_structure("CUUU-1"))
  # Covariance parameters by hand, k = 2 profiles, d = 6 indicators:
  # loadings dq - q(q - 1)/2 = 6 (q = 1) or 11 (q = 2), once or per profile;
  # Psi: 1, k, k + d - 1 = 7, 1 + k(d - 1) = 11 (2008, Table 1; 2010, Table 1).
  hand <- c("CCC-1" = 6 + 1, "CUC-1" = 6 + 2, "UCC-1" = 12 + 1, "UUC-1" = 12 + 2,
            "CCUU-1" = 6 + 7, "UCUU-1" = 12 + 7, "CUCU-1" = 6 + 11, "UUCU-1" = 12 + 11,
            "CCC-2" = 11 + 1, "CUC-2" = 11 + 2, "UCC-2" = 22 + 1, "UUC-2" = 22 + 2,
            "CCUU-2" = 11 + 7, "UCUU-2" = 22 + 7, "CUCU-2" = 11 + 11, "UUCU-2" = 22 + 11)
  counted <- vapply(names(hand), .latents_factor_parameters, integer(1), k = 2L, d = 6L)
  expect_identical(unname(counted), as.integer(hand))
  # The chart has one coordinate per counted parameter.
  widths <- vapply(names(hand), function(code) .latents_factor_chart(code, 2L, 6L)$width,
                   integer(1))
  expect_identical(unname(widths), as.integer(hand))
})

test_that("the unique-variance update is the constrained maximum", {
  set.seed(8)
  d <- 5L
  k <- 3L
  residual <- matrix(stats::rexp(d * k, rate = 2) + 0.1, d, k)
  shares <- c(0.2, 0.5, 0.3)
  # Minus twice the expected complete-data log likelihood over n, in Psi.
  objective <- function(psi) sum(shares * colSums(log(t(psi)) + residual / t(psi)))
  current <- matrix(stats::runif(k * d, 0.5, 2), k, d)
  updated <- lapply(stats::setNames(pgmm_models, pgmm_models), function(model) {
    .latents_factor_unique_update(residual, shares, model, current, 1e-10, sweeps = 500L)
  })
  # Closed forms by hand.
  expect_equal(updated$isotropic, matrix(sum(shares * colMeans(residual)), k, d))
  expect_equal(updated$isotropic_varying, matrix(colMeans(residual), k, d))
  expect_equal(apply(updated$equal_volume, 1L, prod)^(1 / d),
               rep(sum(shares * apply(residual, 2L, prod)^(1 / d)), k))
  # Every structure: no feasible point nearby does better. A feasible move
  # is a step along the structure's own coordinates.
  invisible(lapply(pgmm_models, function(model) {
    design <- .latents_factor_unique_design(model, k, d)
    stacked <- do.call(rbind, design$design)
    at <- qr.solve(stacked, as.vector(t(log(updated[[model]]))))
    expect_equal(as.vector(stacked %*% at), as.vector(t(log(updated[[model]]))),
                 tolerance = 1e-9)
    value <- function(eta) objective(matrix(exp(stacked %*% eta), k, d, byrow = TRUE))
    moved <- vapply(seq_len(40L), function(draw) {
      value(at + stats::rnorm(length(at), sd = 0.05))
    }, numeric(1))
    expect_true(all(moved >= value(at) - 1e-10))
    skip_if_not_installed("numDeriv")
    expect_lt(max(abs(numDeriv::grad(value, at))), 1e-6)
  }))
})

test_that("the chart reproduces the covariances and its Jacobian", {
  skip_if_not_installed("numDeriv")
  invisible(lapply(c("CCC-2", "UUC-1", "CCUU-1", "UCUU-2", "CUCU-1", "UUCU-2"), function(code) {
    chart <- .latents_factor_chart(code, 2L, 4L)
    set.seed(3)
    phi <- stats::rnorm(chart$width, sd = 0.4)
    mapped <- .latents_factor_chart_map(phi, chart, derivatives = TRUE)
    numeric_jacobian <- lapply(1:2, function(profile) {
      numDeriv::jacobian(function(value) {
        as.vector(.latents_factor_chart_map(value, chart)$sigma[[profile]])
      }, phi)
    })
    expect_equal(mapped$jacobian[[1L]], numeric_jacobian[[1L]], tolerance = 1e-7)
    expect_equal(mapped$jacobian[[2L]], numeric_jacobian[[2L]], tolerance = 1e-7)
  }))
})

test_that("each structure's likelihood is the general one at its parameters", {
  built <- pgmm_fits()
  invisible(lapply(names(built$fits), function(name) {
    fit <- built$fits[[name]]
    parts <- pgmm_parts(fit)
    expect_equal(fit$log_likelihood,
                 pgmm_log_likelihood(built$frame, parts$shares, parts$means, parts$sigmas),
                 tolerance = 1e-6 / abs(fit$log_likelihood), label = name)
    expect_equal(fit$bic, -2 * fit$log_likelihood + log(300) * fit$n_parameters,
                 tolerance = 1e-12)
    expect_true(fit$converged, label = name)
  }))
  counts <- vapply(built$fits, function(fit) as.integer(fit$n_parameters), integer(1))
  # Covariance count + 12 means + 1 share, q = 1.
  expect_identical(unname(counts[paste("equal", pgmm_models)]), c(7L, 8L, 13L, 17L) + 13L)
  expect_identical(unname(counts[paste("varying", pgmm_models)]), c(13L, 14L, 19L, 23L) + 13L)
})

test_that("the fitted unique variances satisfy their structure", {
  built <- pgmm_fits()
  psi <- lapply(built$fits, function(fit) pgmm_parts(fit)$psi)
  invisible(lapply(c("equal", "varying"), function(loadings) {
    isotropic <- psi[[paste(loadings, "isotropic")]]
    expect_equal(as.vector(isotropic), rep(isotropic[1L, 1L], 12L), tolerance = 1e-8)
    by_profile <- psi[[paste(loadings, "isotropic_varying")]]
    expect_equal(by_profile, matrix(by_profile[, 1L], 2L, 6L), tolerance = 1e-8)
    expect_gt(abs(by_profile[1L, 1L] - by_profile[2L, 1L]), 1e-3)
    proportional <- psi[[paste(loadings, "proportional")]]
    expect_equal(proportional[1L, ] / proportional[2L, ],
                 rep(proportional[1L, 1L] / proportional[2L, 1L], 6L), tolerance = 1e-8)
    equal_volume <- psi[[paste(loadings, "equal_volume")]]
    expect_equal(prod(equal_volume[1L, ]), prod(equal_volume[2L, ]), tolerance = 1e-8)
  }))
})

test_that("nested structures are ordered in log likelihood", {
  built <- pgmm_fits()
  ll <- vapply(built$fits, function(fit) fit$log_likelihood, numeric(1))
  slack <- 1e-3
  below <- function(smaller, larger) {
    expect_lte(ll[[smaller]], ll[[larger]] + slack, label = smaller, expected.label = larger)
  }
  invisible(lapply(c("equal", "varying"), function(loadings) {
    name <- function(model) paste(loadings, model)
    below(name("isotropic"), name("isotropic_varying"))
    below(name("isotropic"), name("equal"))
    below(name("equal"), name("proportional"))
    below(name("isotropic_varying"), name("proportional"))
    below(name("proportional"), name("varying"))
    below(name("isotropic"), name("equal_volume"))
    below(name("equal_volume"), name("varying"))
  }))
  invisible(lapply(c("equal", "varying", pgmm_models), function(model) {
    below(paste("equal", model), paste("varying", model))
  }))
})

test_that("the standard errors are the observed information's", {
  skip_if_not_installed("numDeriv")
  built <- pgmm_fits()
  frame <- built$frame
  # Equal loadings, psi_k I: theta = (logit share, means, loadings, log psi_k).
  fit <- built$fits[["equal isotropic_varying"]]
  parts <- pgmm_parts(fit)
  loadings <- subset(get_results(fit, "loadings"), profile == 1)
  log_likelihood <- function(theta) {
    share <- stats::plogis(theta[1L])
    lambda <- theta[14:19]
    pgmm_log_likelihood(frame, c(share, 1 - share), rbind(theta[2:7], theta[8:13]),
                        list(tcrossprod(lambda) + diag(exp(theta[20L]), 6L),
                             tcrossprod(lambda) + diag(exp(theta[21L]), 6L)))
  }
  theta <- c(stats::qlogis(parts$shares[1L]), parts$means[1L, ], parts$means[2L, ],
             loadings$loading, log(parts$psi[, 1L]))
  expect_equal(log_likelihood(theta), fit$log_likelihood, tolerance = 1e-9)
  covariance <- solve(-numDeriv::hessian(log_likelihood, theta))
  errors <- sqrt(diag(covariance))
  expect_equal(loadings$standard_error, errors[14:19], tolerance = 1e-3)
  unique_variances <- get_results(fit, "unique_variances")
  # Delta method: se(psi_k) = psi_k se(log psi_k), the same for every indicator.
  expect_equal(unique_variances$standard_error,
               rep(parts$psi[, 1L] * errors[20:21], each = 6L), tolerance = 1e-3)

  # Equal loadings, omega_k Delta: psi_ik = exp(log omega_k + log delta_i),
  # log delta_6 = -sum of the others.
  fit <- built$fits[["equal proportional"]]
  parts <- pgmm_parts(fit)
  loadings <- subset(get_results(fit, "loadings"), profile == 1)
  psi_of <- function(theta) {
    log_delta <- c(theta[22:26], -sum(theta[22:26]))
    rbind(exp(theta[20L] + log_delta), exp(theta[21L] + log_delta))
  }
  log_likelihood <- function(theta) {
    share <- stats::plogis(theta[1L])
    lambda <- theta[14:19]
    psi <- psi_of(theta)
    pgmm_log_likelihood(frame, c(share, 1 - share), rbind(theta[2:7], theta[8:13]),
                        list(tcrossprod(lambda) + diag(psi[1L, ]),
                             tcrossprod(lambda) + diag(psi[2L, ])))
  }
  log_omega <- rowMeans(log(parts$psi))
  theta <- c(stats::qlogis(parts$shares[1L]), parts$means[1L, ], parts$means[2L, ],
             loadings$loading, log_omega, (log(parts$psi[1L, ]) - log_omega[1L])[1:5])
  expect_equal(log_likelihood(theta), fit$log_likelihood, tolerance = 1e-9)
  covariance <- solve(-numDeriv::hessian(log_likelihood, theta))
  jacobian <- numDeriv::jacobian(function(value) as.vector(t(psi_of(value))), theta)
  delta_errors <- sqrt(diag(jacobian %*% covariance %*% t(jacobian)))
  unique_variances <- get_results(fit, "unique_variances")
  expect_equal(unique_variances$unique_variance, as.vector(t(parts$psi)))
  expect_equal(unique_variances$standard_error, delta_errors, tolerance = 1e-3)
  expect_equal(loadings$standard_error, sqrt(diag(covariance))[14:19], tolerance = 1e-3)
})

test_that("the default and the diagonal structures are what they were", {
  frame <- pgmm_data()
  default <- fmm(frame, pgmm_vars, n_starts = 2, seed = 1)
  named <- fmm(frame, pgmm_vars, variance_model = "equal", n_starts = 2, seed = 1)
  expect_identical(default$covariance_structure, "CCU-1")
  expect_identical(default$log_likelihood, named$log_likelihood)
  expect_identical(.latents_fmm_refit_arguments(default)$variance_model, "equal")
  expect_null(.latents_factor_chart("CUU-1", 2L, 6L)$uniqueness_design)
  expect_identical(.latents_factor_chart("CUU-1", 2L, 6L)$widths,
                   c(loadings = 6L, uniquenesses = 12L))
})

test_that("a constrained fit prints, refits and reports as itself", {
  built <- pgmm_fits()
  fit <- built$fits[["equal proportional"]]
  expect_identical(fit$covariance_structure, "CCUU-1")
  expect_output(print(fit), "unique variances proportional across profiles (CCUU-1)",
                fixed = TRUE)
  expect_identical(.latents_fmm_refit_arguments(fit)$variance_model, "proportional")
  # The standardized table has its estimates; its errors are for the two
  # diagonal structures, and it says so.
  expect_condition(standardized <- get_results(fit, "standardized"),
                   class = "latents_no_standard_errors")
  expect_true(is.data.frame(standardized) && nrow(standardized) > 0L)
})

test_that("fmm() refuses a constrained Psi where it is not fitted, by class", {
  frame <- pgmm_data()
  frame$x <- stats::rnorm(nrow(frame))
  frame$item <- as.integer(frame$y1 > 0)
  expect_error(fmm(frame, pgmm_vars, variance_model = "spherical"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, pgmm_vars, variance_model = "isotropic", intercepts = "equal"),
               class = "latents_bad_argument")
  expect_error(fmm(frame, pgmm_vars, variance_model = "proportional",
                   factor_variances = "varying"), class = "latents_bad_argument")
  expect_error(fmm(frame, pgmm_vars, variance_model = "equal_volume",
                   profile_covariates = "x"), class = "latents_bad_argument")
  expect_error(fmm(frame, c(pgmm_vars, "item"), variance_model = "isotropic",
                   categorical = "item"), class = "latents_bad_argument")
  expect_error(fmm(frame, pgmm_vars, n_factors = 2, variance_model = "isotropic",
                   rotation = "geomin"), class = "latents_bad_argument")
})
