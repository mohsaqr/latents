# Rotation of exploratory factor loadings: fmm(rotation = ) and its engine
# (R/factor-rotation.R). Comparisons with other programs are in
# tests/equivalence/test-fmm-rotation.R.

rotation_spec <- function(method, ...) {
  utils::modifyList(list(method = method, orthogonal = identical(method, "varimax"),
                         epsilon = 0.01, gamma = 0, n_starts = 10L, max_iter = 10000L,
                         tol = 1e-5), list(...))
}

rotation_data <- function(n = 400, seed = 11) {
  set.seed(seed)
  scores <- matrix(rnorm(n * 2), n, 2) %*% chol(matrix(c(1, 0.3, 0.3, 1), 2))
  loadings <- rbind(c(0.8, 0), c(0.7, 0.2), c(0.6, 0), c(0, 0.7), c(0.2, 0.8), c(0, 0.6))
  frame <- as.data.frame(scores %*% t(loadings) + matrix(rnorm(n * 6, sd = 0.6), n, 6))
  names(frame) <- paste0("y", seq_len(6))
  frame
}

rotation_fit <- function(rotation = "none", ...) {
  fmm(rotation_data(), paste0("y", seq_len(6)), n_profiles = 1, n_factors = 2,
      n_starts = 3, seed = 1, tol = 1e-12, rotation = rotation, ...)
}

central <- function(f, at, step = 1e-6) {
  vapply(seq_along(at), function(index) {
    shift <- replace(numeric(length(at)), index, step)
    (f(at + shift) - f(at - shift)) / (2 * step)
  }, numeric(length(f(at))))
}

test_that("the criteria equal their hand-computed values", {
  loadings <- rbind(c(0.8, 0.1), c(0.2, 0.7), c(0.5, 0.5))
  value <- function(spec) .rotation_criterion(spec)$evaluate(loadings)$value
  # Quartimin: half the sum over rows of the product of the squared loadings,
  # 0.5 * (0.0064 + 0.0196 + 0.0625).
  expect_equal(value(rotation_spec("oblimin")), 0.04425, tolerance = 1e-14)
  # Geomin, epsilon 0.01: sqrt(0.65 * 0.02) + sqrt(0.05 * 0.5) + 0.26.
  expect_equal(value(rotation_spec("geomin")), sqrt(0.013) + sqrt(0.025) + 0.26,
               tolerance = 1e-14)
  # Varimax: squared deviations of the squared loadings from their column
  # means (0.31, 0.25) sum to 0.1854 + 0.1152; minus a quarter of it.
  expect_equal(value(rotation_spec("varimax")), -0.07515, tolerance = 1e-14)
  # Target zeros at (1, 1) and (2, 2): 0.8^2 + 0.7^2.
  target <- rbind(c(0, NA), c(NA, 0), c(NA, NA))
  expect_equal(value(rotation_spec("target", target = target)), 1.13, tolerance = 1e-14)
  # Oblimin with gamma: the row weights are I - (gamma / d) 11'.
  squared <- loadings^2
  rows <- diag(3) - 0.5 / 3
  expect_equal(value(rotation_spec("oblimin", gamma = 0.5)),
               sum(squared * (rows %*% squared %*% (1 - diag(2)))) / 4, tolerance = 1e-14)
})

test_that("each criterion's gradient and second derivative are its derivatives", {
  set.seed(2)
  loadings <- matrix(runif(15, -0.8, 0.9), 5, 3)
  target <- matrix(c(0, NA, 0.5, NA, 0, NA, NA, 0, NA, 0, 0.2, NA, NA, 0, 0), 5, 3)
  specs <- list(rotation_spec("varimax"), rotation_spec("oblimin"),
                rotation_spec("oblimin", gamma = 0.4), rotation_spec("geomin"),
                rotation_spec("target", target = target))
  invisible(lapply(specs, \(spec) {
    criterion <- .rotation_criterion(spec)
    shaped <- function(flat) matrix(flat, 5, 3)
    gradient <- central(function(flat) criterion$evaluate(shaped(flat))$value,
                        as.vector(loadings))
    expect_equal(as.vector(criterion$evaluate(loadings)$gradient), as.vector(gradient),
                 tolerance = 1e-7, info = spec$method)
    hessian <- central(function(flat) as.vector(criterion$evaluate(shaped(flat))$gradient),
                       as.vector(loadings))
    expect_equal(criterion$hessian(loadings), hessian, tolerance = 1e-7,
                 info = spec$method, ignore_attr = TRUE)
    expect_equal(criterion$hessian(loadings), t(criterion$hessian(loadings)),
                 info = spec$method)
  }))
})

test_that("a perfect simple structure is recovered", {
  simple <- rbind(c(0.8, 0), c(0.7, 0), c(0.6, 0), c(0, 0.9), c(0, 0.5), c(0, 0.7))
  angle <- 0.7
  turn <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2)
  set.seed(1)
  # Orthogonal: any rotation of the simple structure rotates back to it.
  found <- .rotation_search(simple %*% turn, rotation_spec("varimax"))
  rotated <- (simple %*% turn) %*% t(solve(found$rotation)) %*% found$arrange
  expect_equal(rotated, simple, tolerance = 1e-8)
  # Oblique: factors correlating 0.4, hidden in orthogonal factors.
  phi <- matrix(c(1, 0.4, 0.4, 1), 2)
  unrotated <- simple %*% t(chol(phi))
  invisible(lapply(c("oblimin", "geomin"), \(method) {
    found <- .rotation_search(unrotated, rotation_spec(method, epsilon = 1e-8))
    move <- found$rotation %*% found$arrange
    expect_equal(unrotated %*% t(solve(move)), simple, tolerance = 1e-4, info = method)
    expect_equal(crossprod(move), phi, tolerance = 1e-4, info = method)
    expect_true(found$converged)
  }))
  # A target of the true zeros gives the structure back exactly.
  target <- ifelse(simple == 0, 0, NA)
  found <- .rotation_search(unrotated, rotation_spec("target", target = target))
  move <- found$rotation %*% found$arrange
  expect_equal(unrotated %*% t(solve(move)), simple, tolerance = 1e-8)
  expect_equal(found$criterion, 0, tolerance = 1e-12)
})

test_that("a rotation keeps the common covariance and is a rotation", {
  set.seed(3)
  unrotated <- matrix(runif(24, -0.5, 0.9), 8, 3)
  invisible(lapply(list(rotation_spec("varimax"), rotation_spec("oblimin"),
                    rotation_spec("geomin"), rotation_spec("geomin", orthogonal = TRUE)), \(spec) {
    found <- .rotation_search(unrotated, spec)
    move <- found$rotation %*% found$arrange
    rotated <- unrotated %*% t(solve(move))
    phi <- crossprod(move)
    expect_equal(rotated %*% phi %*% t(rotated), tcrossprod(unrotated), tolerance = 1e-10)
    expect_equal(diag(phi), rep(1, 3), tolerance = 1e-12)
    if (spec$orthogonal) expect_equal(phi, diag(3), tolerance = 1e-10)
    # The stationarity conditions hold after the Newton polish.
    expect_lt(found$residual, 1e-10)
    # Signed so that every factor's loadings sum to a positive number.
    expect_true(all(colSums(rotated) > 0))
  }))
})

test_that("permuting the indicators permutes the rotated loadings", {
  set.seed(4)
  unrotated <- matrix(runif(16, -0.4, 0.9), 8, 2)
  shuffle <- c(3, 1, 8, 5, 2, 7, 4, 6)
  spec <- rotation_spec("oblimin")
  rotate <- function(loadings) {
    found <- .rotation_search(loadings, spec)
    list(loadings = loadings %*% t(solve(found$rotation)), criterion = found$criterion)
  }
  first <- rotate(unrotated)
  second <- rotate(unrotated[shuffle, ])
  expect_equal(second$criterion, first$criterion, tolerance = 1e-10)
  # Up to the order and signs of the factors, which follow the indicators.
  cross <- crossprod(first$loadings[shuffle, ], second$loadings)
  pick <- apply(abs(cross), 2L, which.max)
  aligned <- sweep(first$loadings[shuffle, pick], 2L,
                   sign(cross[cbind(pick, seq_along(pick))]), "*")
  expect_equal(second$loadings, aligned, tolerance = 1e-7)
})

test_that("the derivative of the rotation is that of its implicit function", {
  set.seed(5)
  unrotated <- matrix(runif(12, -0.4, 0.9), 6, 2)
  invisible(lapply(list(rotation_spec("varimax"), rotation_spec("oblimin"),
                    rotation_spec("geomin"), rotation_spec("geomin", orthogonal = TRUE)), \(spec) {
    criterion <- .rotation_criterion(spec)
    found <- .rotation_search(unrotated, spec)
    analytic <- .rotation_jacobian(unrotated, found$rotation, criterion, spec$orthogonal)
    numeric <- central(function(flat) {
      as.vector(.rotation_polish(matrix(flat, 6, 2), found$rotation, criterion,
                                 spec$orthogonal)$rotation)
    }, as.vector(unrotated), step = 1e-5)
    expect_equal(analytic, numeric, tolerance = 1e-6, info = spec$method,
                 ignore_attr = TRUE)
  }))
})

test_that("the order and signs of the factors are deterministic", {
  loadings <- rbind(c(0.1, -0.8), c(0, -0.7), c(-0.6, 0.1), c(-0.7, 0))
  arrange <- .rotation_arrange(loadings, rotation_spec("geomin"))
  # The factor of the first indicators comes first, and both are made positive.
  expect_equal(loadings %*% arrange,
               rbind(c(0.8, -0.1), c(0.7, 0), c(-0.1, 0.6), c(0, 0.7)))
  # A target keeps its columns; only a factor with zero targets is signed.
  target <- rbind(c(NA, 0.8), c(0, NA), c(NA, NA), c(NA, NA))
  expect_equal(.rotation_arrange(loadings, rotation_spec("target", target = target)),
               diag(c(-1, 1)))
})

test_that("the default is the fit without a rotation", {
  plain <- fmm(rotation_data(), paste0("y", seq_len(6)), n_profiles = 1, n_factors = 2,
               n_starts = 3, seed = 1, tol = 1e-12)
  none <- rotation_fit("none")
  listed <- rotation_fit(list(method = "none"))
  same <- function(other) {
    expect_identical(other[setdiff(names(other), "call")], plain[setdiff(names(plain), "call")])
  }
  same(none)
  same(listed)
  expect_null(plain$rotation)
  expect_false(any(c("rotation", "factor_correlations") %in% names(get_results(plain, "all"))))
  expect_error(get_results(plain, "rotation"), class = "latents_bad_argument")
})

test_that("a rotated fit has the unrotated fit's likelihood, criteria and profiles", {
  plain <- rotation_fit()
  invisible(lapply(list("geomin", "oblimin", "varimax",
                        list(method = "geomin", orthogonal = TRUE, standardize = "kaiser")), \(rotation) {
    rotated <- rotation_fit(rotation)
    keep <- setdiff(names(plain), "call")
    expect_identical(rotated[keep], plain[keep])
    expect_identical(logLik(rotated), logLik(plain))
    expect_identical(get_results(rotated, "information_criteria"),
                     get_results(plain, "information_criteria"))
    expect_identical(get_results(rotated, "unique_variances"),
                     get_results(plain, "unique_variances"))
    expect_identical(coef(rotated), coef(plain))
    # Communalities and the common covariance are those of the canonical form.
    found <- .latents_rotated(rotated)[[1L]]
    canonical <- .latents_factor_loadings(plain)[[1L]]
    expect_equal(found$loadings %*% found$correlations %*% t(found$loadings),
                 tcrossprod(canonical), tolerance = 1e-10)
    if (rotated$rotation$orthogonal) {
      table <- get_results(rotated, "factor_correlations")
      expect_identical(table$correlation, 0)
      expect_true(is.na(table$standard_error))
    }
  }))
})

test_that("the rotated tables are tidy and consistent with one another", {
  fit <- rotation_fit("geomin")
  loadings <- get_results(fit, "loadings")
  expect_identical(names(loadings),
                   c("profile", "indicator", "factor", "loading", "standard_error", "boundary"))
  expect_identical(nrow(loadings), 12L)
  expect_true(all(is.finite(loadings$standard_error) & loadings$standard_error > 0))
  correlation <- get_results(fit, "factor_correlations")
  expect_identical(names(correlation),
                   c("profile", "factor", "with", "correlation", "standard_error"))
  expect_identical(nrow(correlation), 1L)
  expect_true(abs(correlation$correlation) < 1 && correlation$standard_error > 0)
  record <- get_results(fit, "rotation")
  expect_identical(record$rotation, "geomin")
  expect_identical(record$type, "oblique")
  expect_true(record$converged && record$identified)
  expect_identical(record$n_starts, 30L)
  expect_true(record$n_best >= 1L && record$n_best <= 30L)
  # The standardized table carries the rotated loadings over the model
  # standard deviations, and the correlation.
  standardized <- get_results(fit, "standardized")
  stdyx <- standardized[standardized$standardization == "stdyx", ]
  deviation <- sqrt(get_results(fit, "profiles")$variance)
  expect_equal(stdyx$estimate[stdyx$parameter == "loading"],
               loadings$loading / rep(deviation, 2), tolerance = 1e-8)
  expect_equal(stdyx$unstandardized[stdyx$parameter == "loading"], loadings$loading)
  std <- standardized[standardized$standardization == "std", ]
  expect_equal(std$estimate[std$parameter == "loading"], loadings$loading)
  expect_equal(std$standard_error[std$parameter == "loading"], loadings$standard_error)
  off <- stdyx[stdyx$parameter == "factor_covariance" & stdyx$outcome != stdyx$term, ]
  expect_equal(off$estimate, correlation$correlation)
  expect_equal(off$standard_error, correlation$standard_error)
  # Intercepts and unique variances do not depend on the rotation.
  plain <- get_results(rotation_fit(), "standardized")
  invariant <- c("intercept", "unique_variance")
  expect_equal(standardized[standardized$parameter %in% invariant, ],
               plain[plain$parameter %in% invariant, ], ignore_attr = TRUE)
  expect_output(print(fit), "geomin rotation, oblique", fixed = TRUE)
  expect_s3_class(summary(fit), "summary_multilpa")
})

test_that("the factor scores are those of the rotated factors", {
  fit <- rotation_fit("oblimin")
  found <- .latents_rotated(fit)[[1L]]
  data <- rotation_data()
  centred <- sweep(as.matrix(data), 2L, as.numeric(fit$means))
  sigma <- matrix(fit$covariances[, , 1L], 6, 6)
  # Regression scores: Phi L' Sigma^-1 (y - mu), with conditional covariance
  # Phi - Phi L' Sigma^-1 L Phi.
  weights <- found$correlations %*% t(found$loadings) %*% solve(sigma)
  expected <- centred %*% t(weights)
  conditional <- found$correlations - weights %*% found$loadings %*% found$correlations
  scores <- get_results(fit, "class_factor_scores")
  expect_equal(scores$score, as.vector(expected), tolerance = 1e-8)
  expect_equal(scores$standard_error, rep(sqrt(diag(conditional)), each = nrow(data)),
               tolerance = 1e-8)
  expect_equal(get_results(fit, "factor_scores")$score, as.vector(expected),
               tolerance = 1e-8)
})

test_that("the delta-method Jacobian is the derivative of the rotated solution", {
  invisible(lapply(c("correlation", "kaiser", "none"), \(standardize) {
    fit <- rotation_fit(list(method = "geomin", standardize = standardize))
    analytic <- .latents_rotation_errors(fit, NULL, jacobian = TRUE)[[1L]]
    block <- fit$rotation$blocks[[1L]]
    criterion <- .rotation_criterion(fit$rotation)
    canonical <- .latents_factor_loadings(fit)[[1L]]
    unique_variance <- get_results(fit, "unique_variances")$unique_variance
    free <- lower.tri(canonical, diag = TRUE)
    # The rotated solution as a function of the free loadings and the log
    # unique variances, the rotation solved again at each point.
    solution <- function(theta) {
      loadings <- matrix(0, 6, 2)
      loadings[free] <- theta[seq_len(11)]
      unique_at <- exp(theta[12:17])
      scale <- .latents_rotation_scale(loadings, matrix(unique_at, 1), standardize)
      turn <- .rotation_polish(loadings / sqrt(scale), block$rotation, criterion,
                               FALSE)$rotation %*% block$arrange
      rotated <- loadings %*% t(solve(turn))
      c(rotated, crossprod(turn), rotated / sqrt(rowSums(loadings^2) + unique_at))
    }
    numeric <- central(solution, c(canonical[free], log(unique_variance)), step = 1e-5)
    expect_equal(rbind(analytic$loadings, analytic$correlations, analytic$standardized),
                 numeric, tolerance = 1e-6, info = standardize, ignore_attr = TRUE)
  }))
})

test_that("loadings that vary across profiles are rotated profile by profile", {
  set.seed(21)
  draw <- function(n, loadings, means) {
    sweep(matrix(rnorm(n * 2), n, 2) %*% t(loadings) + matrix(rnorm(n * 6, sd = 0.5), n, 6),
          2L, means, "+")
  }
  first <- rbind(c(0.9, 0), c(0.8, 0.2), c(0.7, 0), c(0, 0.8), c(0.2, 0.7), c(0, 0.9))
  second <- rbind(c(0.5, 0), c(0.6, 0), c(0.5, 0.3), c(0, 1), c(0, 0.9), c(0.3, 0.8))
  data <- as.data.frame(rbind(draw(300, first, rep(c(-1.5, 1.5), each = 3)),
                              draw(300, second, rep(c(1.5, -1.5), each = 3))))
  names(data) <- paste0("y", seq_len(6))
  fit_with <- function(loadings, rotation) {
    fmm(data, names(data), n_profiles = 2, n_factors = 2, loadings = loadings,
        variance_model = "varying", n_starts = 4, seed = 1, tol = 1e-10,
        rotation = rotation)
  }
  plain <- fit_with("varying", "none")
  rotated <- fit_with("varying", "geomin")
  keep <- setdiff(names(plain), "call")
  expect_identical(rotated[keep], plain[keep])
  expect_identical(get_results(rotated, "assignments"), get_results(plain, "assignments"))
  record <- get_results(rotated, "rotation")
  expect_identical(record$profile, 1:2)
  expect_false(isTRUE(all.equal(record$criterion[1L], record$criterion[2L])))
  loadings <- get_results(rotated, "loadings")
  expect_identical(nrow(loadings), 24L)
  expect_true(all(is.finite(loadings$standard_error)))
  expect_identical(nrow(get_results(rotated, "factor_correlations")), 2L)
  # Equal loadings are rotated once: both profiles report the same loadings.
  shared <- fit_with("equal", "oblimin")
  shared_loadings <- get_results(shared, "loadings")
  expect_identical(shared_loadings$loading[shared_loadings$profile == 1L],
                   shared_loadings$loading[shared_loadings$profile == 2L])
  shared_record <- get_results(shared, "rotation")
  expect_identical(shared_record$criterion[1L], shared_record$criterion[2L])
  # Unique variances differ, so the standardized loadings do.
  standardized <- get_results(shared, "standardized")
  stdyx <- standardized[standardized$standardization == "stdyx" &
                          standardized$parameter == "loading", ]
  expect_false(isTRUE(all.equal(stdyx$estimate[stdyx$profile == 1L],
                                stdyx$estimate[stdyx$profile == 2L])))
})

test_that("the rotation's random starts leave the caller's stream alone", {
  plain <- rotation_fit()
  spec <- .latents_rotation_spec(list(method = "geomin", seed = 3), paste0("y", 1:6), 2L)
  set.seed(8)
  before <- get(".Random.seed", envir = globalenv())
  first <- .latents_rotate_fit(plain, spec)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  second <- .latents_rotate_fit(plain, spec)
  expect_identical(first$rotation, second$rotation)
})

test_that("a rotation the model or the request does not allow is refused by class", {
  data <- rotation_data()
  vars <- names(data)
  refused <- function(...) {
    expect_error(fmm(data, vars, n_profiles = 1, n_starts = 2, seed = 1, ...),
                 class = "latents_bad_argument")
  }
  refused(n_factors = 2, rotation = "promax")
  refused(n_factors = 2, rotation = list("geomin"))
  refused(n_factors = 2, rotation = list(method = "geomin", delta = 0.01))
  refused(n_factors = 2, rotation = list(method = "varimax", orthogonal = FALSE))
  refused(n_factors = 2, rotation = list(method = "oblimin", epsilon = 0.01))
  refused(n_factors = 2, rotation = list(method = "geomin", gamma = 0.2))
  refused(n_factors = 2, rotation = list(method = "geomin", epsilon = -1))
  refused(n_factors = 2, rotation = list(method = "geomin", n_starts = 0))
  refused(n_factors = 2, rotation = list(method = "geomin", standardize = "rows"))
  refused(n_factors = 2, rotation = list(method = "geomin", target = matrix(0, 6, 2)))
  # A target of the wrong shape, absent, or with too few specified loadings.
  refused(n_factors = 2, rotation = "target")
  refused(n_factors = 2, rotation = list(method = "target", target = matrix(0, 5, 2)))
  refused(n_factors = 2, rotation = list(method = "target", target = matrix(0, 6, 3)))
  refused(n_factors = 2,
          rotation = list(method = "target", target = rbind(c(0, NA), matrix(NA, 5, 2))))
  # One factor, a confirmatory model, factors without variance (a model with
  # factor means and factor variances, and one with covariates, is rotated:
  # test-fmm-rotation-models.R).
  refused(n_factors = 1, rotation = "geomin")
  refused(n_factors = list(a = vars[1:3], b = vars[4:6]), rotation = "geomin")
  expect_error(fmm(data, c("y1", "y4", "y2", "y3", "y5", "y6"), n_profiles = 3,
                   n_factors = 2, intercepts = "equal", factor_variances = "zero",
                   n_starts = 2, seed = 1, rotation = "geomin"),
               class = "latents_bad_argument")
  # Categorical indicators.
  expect_error(fmm(data.frame(a = c(0, 1, 1, 0), b = c(1, 1, 0, 0), c = c(0, 0, 1, 1)),
                   c("a", "b", "c"), categorical = c("a", "b", "c"), rotation = "geomin"),
               class = "latents_bad_argument")
})

test_that("a target that does not determine the rotation is said to be unidentified", {
  # Three orthogonal factors, three zeros on the first: the other two factors
  # are free to turn in their plane.
  set.seed(31)
  n <- 500
  loadings <- rbind(diag(3) %x% matrix(c(0.8, 0.7, 0.6), 3, 1))
  data <- as.data.frame(matrix(rnorm(n * 3), n, 3) %*% t(loadings) +
                          matrix(rnorm(n * 9, sd = 0.6), n, 9))
  names(data) <- paste0("y", seq_len(9))
  target <- matrix(NA_real_, 9, 3)
  target[4:6, 1] <- 0
  expect_warning(
    fit <- fmm(data, names(data), n_profiles = 1, n_factors = 3, n_starts = 3, seed = 1,
               rotation = list(method = "target", target = target, orthogonal = TRUE)),
    class = "latents_unidentified")
  expect_false(get_results(fit, "rotation")$identified)
  expect_true(all(is.na(get_results(fit, "loadings")$standard_error)))
  # With zeros that pin every factor the same rotation is identified.
  target[c(1, 7), 2] <- 0
  target[1:2, 3] <- 0
  pinned <- fmm(data, names(data), n_profiles = 1, n_factors = 3, n_starts = 3, seed = 1,
                rotation = list(method = "target", target = target, orthogonal = TRUE))
  expect_true(get_results(pinned, "rotation")$identified)
  expect_true(all(is.finite(get_results(pinned, "loadings")$standard_error)))
})

test_that("a rotation stopped short of its minimum says so and gives no errors", {
  expect_warning(
    fit <- rotation_fit(list(method = "geomin", max_iter = 1, n_starts = 1)),
    class = "latents_unconverged")
  record <- get_results(fit, "rotation")
  expect_false(record$converged)
  expect_identical(record$iterations, 1L)
  expect_true(all(is.na(get_results(fit, "loadings")$standard_error)))
  expect_true(is.na(get_results(fit, "factor_correlations")$standard_error))
  # The iterations are bounded, and more of them reach a lower criterion.
  expect_gt(record$criterion, get_results(rotation_fit("geomin"), "rotation")$criterion)
})

test_that("the loadings plot names the rotation", {
  skip_if_not_installed("ggplot2")
  fit <- rotation_fit("geomin")
  drawn <- plot(fit, what = "loadings")
  expect_s3_class(drawn, "ggplot")
  expect_match(drawn$labels$subtitle, "geomin rotation, oblique", fixed = TRUE)
  expect_no_match(plot(rotation_fit(), what = "loadings")$labels$subtitle, "rotation")
})
