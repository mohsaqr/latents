# Regression tests of the review of fmm(rotation = ) (2026-12-12): one or
# more tests per finding, each failing before its fix. The numbering is the
# review's. Comparisons with other programs are in
# tests/equivalence/test-fmm-rotation.R.

review_spec <- function(rotation, vars = letters[1:6], q = 2L) {
  .latents_rotation_spec(rotation, vars, q)
}

review_data <- function(n = 400, seed = 11) {
  set.seed(seed)
  scores <- matrix(rnorm(n * 2), n, 2) %*% chol(matrix(c(1, 0.3, 0.3, 1), 2))
  loadings <- rbind(c(0.8, 0), c(0.7, 0.2), c(0.6, 0), c(0, 0.7), c(0.2, 0.8), c(0, 0.6))
  frame <- as.data.frame(scores %*% t(loadings) + matrix(rnorm(n * 6, sd = 0.6), n, 6))
  names(frame) <- paste0("y", seq_len(6))
  frame
}

review_fit <- function(rotation = "none", data = review_data(), ...) {
  fmm(data, paste0("y", seq_len(6)), n_profiles = 1, n_factors = 2, n_starts = 3, seed = 1,
      tol = 1e-12, rotation = rotation, ...)
}

# Two profiles with their own loadings, well separated.
review_two <- function() {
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
  data
}

review_two_fit <- function(loadings, rotation) {
  data <- review_two()
  fmm(data, names(data), n_profiles = 2, n_factors = 2, loadings = loadings,
      variance_model = "varying", n_starts = 4, seed = 1, tol = 1e-10, rotation = rotation)
}

review_central <- function(f, at, step = 1e-5) {
  vapply(seq_along(at), function(index) {
    shift <- replace(numeric(length(at)), index, step)
    (f(at + shift) - f(at - shift)) / (2 * step)
  }, numeric(length(f(at))))
}

# The rows of one profile of a table, without the profile column.
review_profile <- function(table, profile) {
  data.frame(table[table$profile == profile, setdiff(names(table), "profile"), drop = FALSE],
             row.names = NULL)
}

# ---- 1. A rotation moves with its profile -------------------------------

test_that("review 1: reordering the profiles reorders their rotations", {
  fit <- review_two_fit("varying", "geomin")
  swapped <- align_labels(fit, .multilpa_permute_profiles(fit, 2:1))
  before <- get_results(fit, "rotation")
  after <- get_results(swapped, "rotation")
  expect_false(isTRUE(all.equal(before$criterion[1L], before$criterion[2L])))
  expect_identical(after$criterion, rev(before$criterion))
  expect_identical(after$iterations, rev(before$iterations))
  # Every rotated table of the reordered fit is the original's, profile by
  # profile: estimates exactly, errors to the accuracy of the information.
  invisible(lapply(c("loadings", "factor_correlations", "standardized"), \(what) {
    ours <- get_results(swapped, what)
    theirs <- get_results(fit, what)
    invisible(lapply(1:2, \(profile) {
      expect_equal(review_profile(ours, profile), review_profile(theirs, 3L - profile),
                   tolerance = 1e-6, info = what)
    }))
  }))
  scores <- get_results(swapped, "class_factor_scores")
  original <- get_results(fit, "class_factor_scores")
  invisible(lapply(1:2, \(profile) {
    expect_equal(review_profile(scores, profile)$score,
                 review_profile(original, 3L - profile)$score, tolerance = 1e-10)
  }))
  # The reordered rotation is the rotation of the reordered loadings: each
  # profile's reported loadings minimize its own criterion.
  rotated <- .latents_rotated(swapped)
  canonical <- .latents_factor_loadings(swapped)
  invisible(lapply(1:2, \(profile) {
    found <- rotated[[profile]]
    expect_equal(found$loadings %*% found$correlations %*% t(found$loadings),
                 tcrossprod(canonical[[profile]]), tolerance = 1e-10)
    deviation <- sqrt(rowSums(canonical[[profile]]^2) +
                        .latents_rotation_blocks(swapped)$uniquenesses[profile, ])
    value <- .rotation_criterion(swapped$rotation)$evaluate(found$loadings / deviation)$value
    expect_equal(value, after$criterion[profile], tolerance = 1e-10)
  }))
})

test_that("review 1: equal loadings keep their one rotation, and names follow", {
  shared <- review_two_fit("equal", "oblimin")
  swapped <- .multilpa_permute_profiles(shared, 2:1)
  expect_identical(swapped$rotation, shared$rotation)
  expect_identical(review_profile(get_results(swapped, "loadings"), 1L)$loading,
                   review_profile(get_results(shared, "loadings"), 2L)$loading)
  # Unique variances vary: the standardized loadings move with the profiles.
  standardized <- function(fit, profile) {
    table <- review_profile(get_results(fit, "standardized"), profile)
    table$estimate[table$parameter == "loading" & table$standardization == "stdyx"]
  }
  expect_equal(standardized(swapped, 1L), standardized(shared, 2L), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(standardized(shared, 1L), standardized(shared, 2L))))
  named <- label_profiles(review_two_fit("varying", "geomin"), c("low", "high"))
  expect_identical(nrow(get_results(named, "rotation")), 2L)
  expect_true(all(is.finite(get_results(named, "loadings")$standard_error)))
})

# ---- 2. Both sides of the orthogonal group ------------------------------

test_that("review 2: random starts have determinants of both signs", {
  spec <- review_spec(list(method = "geomin", n_starts = 200), letters[1:9], 3L)
  invisible(lapply(2:4, \(q) {
    set.seed(1)
    starts <- .rotation_starts(q, spec)
    expect_length(starts, 200L)
    signs <- vapply(starts, \(start) sign(det(start)), numeric(1))
    # Uniform on the orthogonal group: half of each sign, 3.5 standard
    # deviations of a fair coin allowed.
    expect_lt(abs(sum(signs[-1L] > 0) - 99.5), 3.5 * sqrt(199) / 2)
    expect_equal(crossprod(starts[[7L]]), diag(q), tolerance = 1e-12)
  }))
})

test_that("review 2: a target on the other side of the rotations is reached", {
  unrotated <- rbind(diag(c(.5, .75, 1)), diag(c(.5, .75, 1)), diag(c(.5, .75, 1)))
  # The target is the loadings with every factor reversed: T = -I, of
  # determinant minus one, attains it exactly.
  invisible(lapply(list(c(TRUE, 30), c(TRUE, 1), c(FALSE, 30), c(FALSE, 1)), \(case) {
    spec <- review_spec(list(method = "target", target = -unrotated,
                             orthogonal = as.logical(case[1L]), standardize = "none",
                             n_starts = case[2L]), letters[1:9], 3L)
    set.seed(1)
    found <- .rotation_search(unrotated, spec)
    expect_equal(found$criterion, 0, tolerance = 1e-20)
    expect_lt(det(found$rotation), 0)
    expect_true(found$converged && found$identified)
    expect_equal(unrotated %*% t(solve(found$rotation %*% found$arrange)), -unrotated,
                 tolerance = 1e-10)
    # One start asked for: the identity and its reflection.
    expect_identical(found$n_starts, as.integer(max(case[2L], 2)))
  }))
  # A target that does not sign a factor needs no reflected start.
  free <- matrix(NA_real_, 9, 3)
  free[4:9, 1] <- 0
  free[c(1:3, 7:9), 2] <- 0
  free[1:6, 3] <- 0
  spec <- review_spec(list(method = "target", target = free, n_starts = 1,
                           standardize = "none"), letters[1:9], 3L)
  expect_length(.rotation_starts(3L, spec), 1L)
})

# ---- 3. A stationary point is a minimum ---------------------------------

test_that("review 3: the second derivative on the rotations is the criterion's", {
  # The review's example: varimax at the identity has the second derivative
  # -14 in the angle, a direction of squared length two: -7 per unit length.
  unrotated <- rbind(diag(2), c(1, 1), c(1, -1), c(1, 1), c(1, -1))
  spec <- review_spec(list(method = "varimax", standardize = "none"))
  bend <- .rotation_curvature(unrotated, diag(2), .rotation_criterion(spec), TRUE)
  expect_equal(bend$least, -7, tolerance = 1e-12)
  # Against second differences along the tangent basis, at minima of every
  # criterion with three factors.
  set.seed(3)
  loadings <- matrix(runif(24, -0.5, 0.9), 8, 3)
  target <- matrix(NA_real_, 8, 3)
  target[1:3, 1] <- 0
  target[4:6, 2] <- c(0, 0.3, 0)
  target[c(7, 8, 1), 3] <- 0
  specs <- list(list(method = "varimax"), list(method = "oblimin"),
                list(method = "oblimin", gamma = -0.5), list(method = "geomin"),
                list(method = "geomin", orthogonal = TRUE),
                list(method = "target", target = target),
                list(method = "target", target = target, orthogonal = TRUE))
  invisible(lapply(specs, \(rotation) {
    spec <- review_spec(c(rotation, list(standardize = "none")), letters[1:8], 3L)
    found <- .rotation_search(loadings, spec)
    problem <- .rotation_problem(loadings, spec)
    basis <- .rotation_tangent(found$rotation, spec$orthogonal)
    value <- function(move) {
      .rotation_evaluate(problem$loadings, .rotation_retract(
        found$rotation + Reduce(`+`, Map(`*`, basis, move)), spec$orthogonal),
        problem$criterion)$value
    }
    size <- length(basis)
    step <- 1e-4
    second <- outer(seq_len(size), seq_len(size), Vectorize(\(row, column) {
      first <- replace(numeric(size), row, step)
      other <- replace(numeric(size), column, step)
      (value(first + other) - value(first - other) - value(other - first) +
         value(-first - other)) / (4 * step^2)
    }))
    bend <- .rotation_curvature(problem$loadings, found$rotation, problem$criterion,
                                spec$orthogonal)
    expect_equal(bend$least, min(eigen((second + t(second)) / 2)$values),
                 tolerance = 1e-5, info = rotation$method)
    # A minimum, not only a stationary point: the criterion does not fall in
    # any direction, and no nearby rotation is lower.
    expect_gt(bend$least, 0)
    set.seed(9)
    nearby <- vapply(seq_len(50L), \(draw) value(rnorm(size, sd = 0.05)), numeric(1))
    expect_true(all(nearby >= value(numeric(size))), info = rotation$method)
  }))
})

test_that("review 3: a maximum at the identity is left, not reported", {
  unrotated <- rbind(diag(2), c(1, 1), c(1, -1), c(1, 1), c(1, -1))
  spec <- review_spec(list(method = "varimax", n_starts = 1, standardize = "none"))
  found <- .rotation_search(unrotated, spec)
  # The identity is stationary with the criterion -5/12; the minimum, at 45
  # degrees, is -13/6.
  expect_equal(.rotation_evaluate(unrotated, diag(2), .rotation_criterion(spec))$value, -5 / 12)
  expect_equal(found$criterion, -13 / 6, tolerance = 1e-12)
  expect_true(found$converged && found$identified)
  expect_gt(found$iterations, 0L)
  expect_identical(c(found$n_converged, found$n_best, found$n_minima), c(1L, 1L, 1L))
  # With thirty starts the identity is no second "minimum".
  set.seed(1)
  many <- .rotation_search(unrotated, review_spec(list(method = "varimax", standardize = "none")))
  expect_identical(c(many$n_best, many$n_minima), c(30L, 1L))
})

test_that("review 3: a stationary point that is not a minimum gives no errors", {
  fit <- review_fit("geomin")
  expect_true(all(is.finite(get_results(fit, "loadings")$standard_error)))
  held <- fit
  held$rotation$blocks[[1L]]$converged <- FALSE
  held$rotation$blocks[[1L]]$status <- "saddle"
  expect_warning(.latents_rotation_warn(held$rotation), class = "latents_unconverged")
  expect_true(all(is.na(get_results(held, "loadings")$standard_error)))
  expect_true(is.na(get_results(held, "factor_correlations")$standard_error))
  # A run that keeps its stationary maximum says so: no escape is possible
  # when the iterations are spent.
  unrotated <- rbind(diag(2), c(1, 1), c(1, -1), c(1, 1), c(1, -1))
  spec <- review_spec(list(method = "varimax", n_starts = 1, standardize = "none"))
  problem <- .rotation_problem(unrotated, spec)
  stuck <- .rotation_run(problem, diag(2), utils::modifyList(spec, list(max_iter = 0L)))
  expect_identical(stuck$status, "saddle")
  expect_true(stuck$stationary)
  expect_false(stuck$minimum)
})

# ---- 4. A singular trial is stepped back from ---------------------------

test_that("review 4: a trial with dependent columns does not stop the search", {
  unrotated <- .5 * rbind(diag(2), diag(2), diag(2))
  target <- unrotated
  target[1, 2] <- target[2, 1] <- -.5
  spec <- review_spec(list(method = "target", target = target, standardize = "none"))
  criterion <- .rotation_criterion(spec)
  # The first trial from the identity, at step two, has opposite columns.
  first <- .rotation_evaluate(unrotated, diag(2), criterion)
  trial <- .rotation_retract(diag(2) - 2 * .rotation_project(diag(2), first$gradient, FALSE),
                             FALSE)
  expect_equal(abs(sum(trial[, 1L] * trial[, 2L])), 1)
  expect_identical(.rotation_evaluate(unrotated, trial, criterion)$value, Inf)
  set.seed(1)
  found <- .rotation_search(unrotated, spec)
  expect_true(found$converged && found$identified)
  # The minimum, by a general optimizer over the two angles of the columns.
  by_angles <- function(angles) {
    .rotation_evaluate(unrotated, rbind(cos(angles), sin(angles)), criterion)$value
  }
  reference <- min(vapply(list(c(0, 1.5), c(0.3, 2), c(-0.5, 1), c(3, 4.6)), \(start) {
    stats::optim(start, by_angles, control = list(reltol = 1e-14, maxit = 5000))$value
  }, numeric(1)))
  expect_equal(found$criterion, reference, tolerance = 1e-7)
  expect_identical(.rotation_evaluate(unrotated, matrix(c(1, NaN, 0, 1), 2), criterion)$value, Inf)
  expect_identical(.rotation_polish(unrotated, trial, criterion, FALSE)$residual, Inf)
})

# ---- 5. The units of the loadings ---------------------------------------

test_that("review 5: the search does not depend on the size of the loadings", {
  unrotated <- rbind(diag(2), diag(2), c(2, 1), c(2, 2))
  invisible(lapply(list(list(method = "varimax"), list(method = "oblimin"),
                        list(method = "oblimin", gamma = 0.3, orthogonal = TRUE)), \(rotation) {
    spec <- review_spec(c(rotation, list(n_starts = 1, standardize = "none")))
    found <- lapply(c(1, 1e-4, 100, 1e30), \(size) {
      result <- .rotation_search(size * unrotated, spec)
      c(result, list(reported = (size * unrotated) %*% t(solve(result$rotation)) / size,
                     scaled = result$criterion / size^4,
                     derivative = .rotation_derivative(size * unrotated, result$rotation,
                                                       spec) * size))
    })
    invisible(lapply(found[-1L], \(other) {
      expect_true(other$converged && other$identified, info = rotation$method)
      expect_identical(other$iterations, found[[1L]]$iterations)
      expect_equal(other$rotation, found[[1L]]$rotation, tolerance = 1e-12)
      expect_equal(other$reported, found[[1L]]$reported, tolerance = 1e-12)
      expect_equal(other$scaled, found[[1L]]$scaled, tolerance = 1e-12)
      expect_equal(other$residual, found[[1L]]$residual, tolerance = 1e-10)
      # dT/dA scales with 1 / size.
      expect_equal(other$derivative, found[[1L]]$derivative, tolerance = 1e-8)
    }))
    expect_gt(found[[1L]]$iterations, 0L)
  }))
  # Geomin and a target are of degree two once epsilon and the target scale.
  size <- 1e-3
  set.seed(4)
  loadings <- matrix(runif(16, -0.4, 0.9), 8, 2)
  target <- matrix(NA_real_, 8, 2)
  target[1:2, 2] <- 0
  target[7:8, 1] <- 0.1
  pairs <- list(
    list(list(method = "geomin", epsilon = 0.01), list(method = "geomin", epsilon = 0.01 * size^2)),
    list(list(method = "target", target = target), list(method = "target", target = size * target)))
  invisible(lapply(pairs, \(pair) {
    set.seed(2)
    large <- .rotation_search(loadings, review_spec(c(pair[[1L]], list(standardize = "none")),
                                                    letters[1:8]))
    set.seed(2)
    small <- .rotation_search(size * loadings,
                              review_spec(c(pair[[2L]], list(standardize = "none")), letters[1:8]))
    expect_equal(small$rotation, large$rotation, tolerance = 1e-10)
    expect_equal(small$criterion / size^2, large$criterion, tolerance = 1e-10)
    expect_identical(small$iterations, large$iterations)
  }))
})

# ---- 6. Small units -----------------------------------------------------

test_that("review 6: a scale is judged against the indicator's own variance", {
  loadings <- 1e-5 * rbind(diag(2), diag(2), diag(2))
  unique_variance <- matrix(1e-10, 1, 6)
  expect_equal(.latents_rotation_scale(loadings, unique_variance, "correlation"),
               rep(2e-10, 6), tolerance = 1e-12)
  expect_equal(.latents_rotation_scale(loadings, unique_variance, "kaiser"), rep(1e-10, 6),
               tolerance = 1e-12)
  expect_identical(.latents_rotation_scale(loadings, unique_variance, "none"), rep(1, 6))
  # No communality: Kaiser's scale is refused, the correlation scale is not.
  empty <- loadings
  empty[3, ] <- 0
  expect_error(.latents_rotation_scale(empty, unique_variance, "kaiser"),
               class = "latents_bad_argument")
  expect_equal(.latents_rotation_scale(empty, unique_variance, "correlation")[3L], 1e-10)
  # No variance at all: nothing to standardize by.
  expect_error(.latents_rotation_scale(empty, matrix(0, 1, 6), "correlation"),
               class = "latents_bad_argument")
  # A fit of indicators in small units is the fit of the indicators, in
  # their units.
  size <- 1e-5
  usual <- review_fit("geomin")
  small <- review_fit("geomin", data = review_data() * size)
  expect_true(get_results(small, "rotation")$converged)
  expect_equal(get_results(small, "rotation")$criterion, get_results(usual, "rotation")$criterion,
               tolerance = 1e-8)
  expect_equal(get_results(small, "loadings")$loading / size,
               get_results(usual, "loadings")$loading, tolerance = 1e-8)
  expect_equal(get_results(small, "loadings")$standard_error / size,
               get_results(usual, "loadings")$standard_error, tolerance = 1e-6)
  expect_equal(get_results(small, "factor_correlations"),
               get_results(usual, "factor_correlations"), tolerance = 1e-6)
})

# ---- 7. An oblimin criterion without a minimum --------------------------

test_that("review 7: a criterion that falls without bound is reported as such", {
  unrotated <- cbind(rep(1, 6), c(0, 1, -1, 1, -1, 0))
  falls <- review_spec(list(method = "oblimin", gamma = 2, standardize = "none"))
  # Along T(a) = [a, -a; b, b] the criterion falls as -1 / a^4.
  along <- vapply(c(.1, .01), \(a) {
    b <- sqrt(1 - a^2)
    .rotation_evaluate(unrotated, matrix(c(a, b, -a, b), 2), .rotation_criterion(falls))$value
  }, numeric(1))
  expect_lt(along[2L], 1e3 * along[1L])
  set.seed(1)
  found <- .rotation_search(unrotated, falls)
  expect_false(found$converged)
  expect_false(found$identified)
  expect_identical(found$status, "stalled")
  expect_identical(c(found$n_converged, found$n_best, found$n_minima, found$n_solutions),
                   c(0L, 0L, 0L, 0L))
  # gamma <= 0 has a minimum for every loading matrix (Jennrich, 1979), and
  # so has every gamma over the orthogonal rotations.
  invisible(lapply(list(list(gamma = 0), list(gamma = -1), list(gamma = -5),
                        list(gamma = 2, orthogonal = TRUE)), \(setting) {
    set.seed(1)
    bounded <- .rotation_search(unrotated, review_spec(c(
      list(method = "oblimin", standardize = "none"), setting)))
    expect_true(bounded$converged, info = setting$gamma)
    expect_identical(bounded$status, "minimum")
  }))
  expect_warning(fit <- review_fit(list(method = "oblimin", gamma = 2)),
                 class = "latents_unconverged")
  record <- get_results(fit, "rotation")
  expect_false(record$converged)
  expect_identical(record$n_best, 0L)
  expect_true(all(is.na(get_results(fit, "loadings")$standard_error)))
})

# ---- 8. Starts that did not finish --------------------------------------

test_that("review 8: unfinished starts are not counted as minima", {
  expect_warning(one <- review_fit(list(method = "geomin", max_iter = 1, n_starts = 1)),
                 class = "latents_unconverged")
  expect_warning(five <- review_fit(list(method = "geomin", max_iter = 1, n_starts = 5)),
                 class = "latents_unconverged")
  invisible(lapply(list(one, five), \(fit) {
    record <- get_results(fit, "rotation")
    expect_false(record$converged)
    expect_false(record$identified)
    expect_identical(c(record$n_converged, record$n_best, record$n_minima, record$n_solutions),
                     c(0L, 0L, 0L, 0L))
    expect_output(print(fit), "the rotation did not reach a minimum of its criterion",
                  fixed = TRUE)
    printed <- utils::capture.output(print(fit))
    expect_false(any(grepl("reached the minimum", printed, fixed = TRUE)))
  }))
  expect_identical(get_results(five, "rotation")$n_starts, 5L)
  # Every start of a regular rotation reaches the one minimum, and is counted.
  done <- review_fit("oblimin")
  record <- get_results(done, "rotation")
  expect_identical(c(record$n_starts, record$n_converged, record$n_best, record$n_minima,
                     record$n_solutions), c(30L, 30L, 30L, 1L, 1L))
  expect_output(print(done), "every one of 30 rotation starts reached the minimum", fixed = TRUE)
  expect_identical(names(record), c(
    "profile", "rotation", "type", "standardize", "criterion", "converged", "identified",
    "iterations", "n_starts", "n_converged", "n_best", "n_minima", "n_solutions"))
})

test_that("review 8: an unfinished start below every minimum is what is reported", {
  # Two local minima of an orthogonal geomin; with the iterations cut the
  # counts are those of the starts that finished.
  set.seed(3)
  unrotated <- matrix(runif(24, -0.5, 0.9), 8, 3)
  spec <- review_spec(list(method = "geomin", orthogonal = TRUE, standardize = "none",
                           n_starts = 12), letters[1:8], 3L)
  set.seed(5)
  full <- .rotation_search(unrotated, spec)
  set.seed(5)
  cut <- .rotation_search(unrotated, utils::modifyList(spec, list(max_iter = 6L)))
  expect_identical(full$n_converged, 12L)
  expect_lt(cut$n_converged, 12L)
  expect_lte(cut$n_best, cut$n_converged)
  if (cut$converged) {
    expect_gte(cut$criterion, full$criterion - 1e-10)
    expect_gte(cut$n_best, 1L)
  } else {
    expect_identical(c(cut$n_best, cut$n_minima), c(0L, 0L))
  }
})

# ---- 9. Minima that tie -------------------------------------------------

test_that("review 9: tied rotations that are not one solution are not identified", {
  unrotated <- .5 * rbind(diag(2), diag(2), diag(2))
  target <- matrix(NA_real_, 6, 2)
  target[1, 1] <- .25
  spec <- review_spec(list(method = "target", target = target, orthogonal = TRUE,
                           standardize = "none"))
  # (0.5 cos(angle) - 0.25)^2 is zero at +60 and -60 degrees.
  found <- lapply(1:4, \(seed) {
    set.seed(seed)
    result <- .rotation_search(unrotated, spec)
    c(result, list(reported = unrotated %*% t(solve(result$rotation)) %*% result$arrange))
  })
  invisible(lapply(found, \(result) {
    expect_true(result$converged)
    expect_false(result$identified)
    expect_identical(c(result$n_solutions, result$n_minima, result$n_best), c(2L, 1L, 30L))
    expect_equal(result$criterion, 0, tolerance = 1e-20)
    # The same one of the two, whatever the starts.
    expect_equal(result$reported, found[[1L]]$reported, tolerance = 1e-8)
  }))
  expect_equal(found[[1L]]$reported[1L, ], c(0.25, sqrt(3) / 4), tolerance = 1e-10)
  # The two orientations are not one solution; a sign of the free factor is,
  # and without a target so is any order and sign of the factors.
  turn <- function(angle) matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2)
  one <- unrotated %*% turn(pi / 3)
  other <- unrotated %*% turn(-pi / 3)
  expect_false(.rotation_same(one, other, spec))
  expect_true(.rotation_same(one, one %*% diag(c(1, -1)), spec))
  expect_false(.rotation_same(one, one %*% diag(c(-1, 1)), spec))
  unsigned <- review_spec("geomin")
  expect_true(.rotation_same(one, one[, 2:1] %*% diag(c(-1, 1)), unsigned))
  expect_false(.rotation_same(one, other, unsigned))
  # In a fit: a warning by class, and no errors.
  expect_warning(fit <- review_fit(list(method = "target", target = target, orthogonal = TRUE)),
                 class = "latents_unidentified")
  record <- get_results(fit, "rotation")
  expect_identical(record$n_solutions, 2L)
  expect_true(record$converged)
  expect_false(record$identified)
  expect_true(all(is.na(get_results(fit, "loadings")$standard_error)))
  expect_output(print(fit), "the criterion does not determine the rotation", fixed = TRUE)
})

# ---- 10. A loading the rotation holds -----------------------------------

test_that("review 10: a loading a target pins has no error and no test", {
  target <- matrix(NA_real_, 6, 2)
  target[1, 2] <- 0
  fit <- review_fit(list(method = "target", target = target, orthogonal = TRUE, n_starts = 1))
  loadings <- get_results(fit, "loadings")
  pinned <- loadings$indicator == "y1" & loadings$factor == "factor_2"
  expect_equal(loadings$loading[pinned], 0, tolerance = 1e-12)
  expect_true(is.na(loadings$standard_error[pinned]))
  expect_true(all(is.finite(loadings$standard_error[!pinned]) &
                    loadings$standard_error[!pinned] > 0))
  standardized <- get_results(fit, "standardized")
  rows <- standardized[standardized$parameter == "loading", ]
  held <- rows$outcome == "y1" & rows$term == "factor_2"
  expect_identical(sum(held), 3L)
  expect_true(all(is.na(rows$standard_error[held]) & is.na(rows$statistic[held]) &
                    is.na(rows$p_value[held]) & is.na(rows$conf_low[held]) &
                    is.na(rows$conf_high[held])))
  expect_false(any(is.nan(rows$statistic)))
  free <- rows[!held, ]
  expect_true(all(is.finite(free$statistic) & free$p_value >= 0 & free$p_value <= 1))
  expect_equal(free$statistic, free$estimate / free$standard_error)
  expect_equal(free$conf_high - free$conf_low, 2 * stats::qnorm(0.975) * free$standard_error)
})

# ---- 11. Weighted fits --------------------------------------------------

test_that("review 11: a weighted fit's standardized rotated rows have robust errors", {
  data <- review_data()
  data$w <- rep(c(1, 2), length.out = nrow(data))
  fit <- fmm(data, paste0("y", seq_len(6)), n_profiles = 1, n_factors = 2, weights = "w",
             n_starts = 3, seed = 1, tol = 1e-12, rotation = "geomin")
  loadings <- get_results(fit, "loadings")
  expect_true(all(is.finite(loadings$standard_error)))
  expect_identical(loadings, get_results(fit, "loadings", vcov_type = "robust"))
  # The intercepts and unique variances of the table keep no errors, and the
  # notice says which rows.
  expect_message(standardized <- get_results(fit, "standardized"),
                 "for the intercepts and unique variances", fixed = TRUE,
                 class = "latents_no_standard_errors")
  rotated <- standardized$parameter == "loading"
  std <- standardized[rotated & standardized$standardization == "std", ]
  expect_equal(std$standard_error, loadings$standard_error)
  expect_true(all(is.finite(standardized$standard_error[rotated])))
  expect_true(all(is.na(standardized$standard_error[
    standardized$parameter %in% c("intercept", "unique_variance")])))
  correlation <- get_results(fit, "factor_correlations")
  off <- standardized[standardized$parameter == "factor_covariance" &
                        standardized$outcome != standardized$term &
                        standardized$standardization == "stdyx", ]
  expect_equal(off$standard_error, correlation$standard_error)
  expect_message(robust <- get_results(fit, "standardized", vcov_type = "robust"),
                 class = "latents_no_standard_errors")
  expect_identical(robust, standardized)
  # An unweighted fit is as before: observed by default, no notice.
  plain <- review_fit("geomin")
  expect_no_message(table <- get_results(plain, "standardized"))
  expect_identical(table, get_results(plain, "standardized", vcov_type = "observed"))
})

# ---- 12. The request ----------------------------------------------------

test_that("review 12: every rotation request is checked, by class", {
  data <- review_data()
  refused <- function(rotation) {
    expect_error(fmm(data, names(data), n_profiles = 1, n_factors = 2, n_starts = 2, seed = 1,
                     rotation = rotation), class = "latents_bad_argument")
  }
  refused(list(method = "none", typo = 1))
  refused(list(method = "none", epsilon = -1))
  refused(list(methods = "none"))
  refused(list(methods = "geomin"))
  refused(list(meth = "none"))
  refused(list(method = "geomin", seed = 1.9))
  refused(list(method = "geomin", seed = NA))
  refused(list(method = "geomin", seed = "a"))
  refused(list(method = "geomin", seed = 1:2))
  refused(list(method = "geomin", n_starts = 2^31))
  refused(list(method = "geomin", max_iter = 2^31))
  refused(list(method = "geomin", n_starts = 1.5))
  refused(list(method = "target", target = cbind(c(NA, NA, NA, 0, NaN, 0), c(0, NA, 0, NA, NA, NA))))
  refused(list(method = "target", target = cbind(c(NA, NA, NA, 0, Inf, 0), c(0, NA, 0, NA, NA, NA))))
  refused(1)
  refused(TRUE)
  # No rotation, three ways; an invalid request with a model that takes none
  # is still an invalid request.
  expect_false(.latents_rotation_requested("none"))
  expect_false(.latents_rotation_requested(NULL))
  expect_false(.latents_rotation_requested(list(method = "none")))
  expect_true(.latents_rotation_requested("geo"))
  expect_error(fmm(data, names(data), n_profiles = 1, n_factors = 1, n_starts = 2, seed = 1,
                   rotation = list(method = "none", gamma = 1)), class = "latents_bad_argument")
  # The largest counts and seeds an integer holds are taken.
  spec <- review_spec(list(method = "geomin", n_starts = 7, max_iter = .Machine$integer.max,
                           seed = -.Machine$integer.max))
  expect_identical(spec$max_iter, .Machine$integer.max)
  expect_identical(spec$n_starts, 7L)
  # The fit's own seed, refused before any fitting.
  expect_error(fmm(data, names(data), n_profiles = 1, n_factors = 2, n_starts = 2, seed = 2.5,
                   rotation = "geomin"), class = "latents_bad_argument")
})

# ---- 13. Order and signs ------------------------------------------------

test_that("review 13: the arrangement does not depend on how the factors arrive", {
  spec <- review_spec("geomin", letters[1:6], 3L)
  arranged <- function(loadings) loadings %*% .rotation_arrange(loadings, spec)
  # The review's tie: both factors centre on 3.5.
  tied <- cbind(c(1, 0, 0, 0, 0, 1), c(0, 1, 1, 1, 1, 0))
  expect_identical(arranged(tied), arranged(tied[, 2:1]))
  # The larger factor first.
  expect_identical(arranged(tied), tied[, 2:1])
  # Every signed permutation of three factors, two of them tied in position
  # and in size, gives one arrangement.
  loadings <- cbind(c(0.8, 0.1, 0, 0, 0.1, 0.8), c(0.1, 0.8, 0, 0, 0.8, 0.1),
                    c(0, -0.1, 0.9, 0.7, 0.1, 0))
  orders <- list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  signs <- as.matrix(expand.grid(c(1, -1), c(1, -1), c(1, -1)))
  reference <- arranged(loadings)
  invisible(lapply(orders, \(order) {
    invisible(lapply(seq_len(nrow(signs)), \(row) {
      moved <- sweep(loadings[, order], 2L, signs[row, ], "*")
      expect_identical(arranged(moved), reference)
    }))
  }))
  expect_true(all(colSums(reference) > 0))
  # A factor whose loadings sum to zero is signed by its largest loading.
  balanced <- cbind(c(0.9, 0.5, -0.7, -0.7), c(0.1, 0.2, 0.6, 0.7))
  expect_identical(arranged(balanced), arranged(-balanced))
  expect_gt(arranged(balanced)[1L, 1L], 0)
  # A target keeps its columns and signs only the factors it does not sign.
  target <- cbind(c(0.5, NA, NA, NA), c(NA, 0, NA, NA))
  aimed <- review_spec(list(method = "target", target = target), letters[1:4])
  expect_identical(.rotation_arrange(-balanced, aimed), diag(c(1, -1)))
})

test_that("review 13: the unit of an indicator decides neither order nor sign", {
  usual <- review_fit("geomin")
  data <- review_data()
  data$y5 <- 100 * data$y5
  rescaled <- review_fit("geomin", data = data)
  loadings <- function(fit) {
    table <- get_results(fit, "standardized")
    table$estimate[table$parameter == "loading" & table$standardization == "stdyx"]
  }
  expect_equal(loadings(rescaled), loadings(usual), tolerance = 1e-6)
  expect_equal(get_results(rescaled, "factor_correlations")$correlation,
               get_results(usual, "factor_correlations")$correlation, tolerance = 1e-6)
})

# ---- 14. The loadings plot ----------------------------------------------

test_that("review 14: the plot says why a rotated loading has no interval", {
  skip_if_not_installed("ggplot2")
  expect_warning(stopped <- review_fit(list(method = "geomin", max_iter = 1, n_starts = 1)),
                 class = "latents_unconverged")
  drawn <- plot(stopped, what = "loadings")
  expect_no_match(drawn$labels$caption, "Reference loadings")
  expect_match(drawn$labels$caption, "no standard errors", fixed = TRUE)
  expect_no_match(drawn$labels$subtitle, "Wald intervals")
  expect_identical(length(drawn$layers), 2L)
  # A full rotation: the points are the rotated loadings and the intervals
  # their Wald intervals; no caption.
  fit <- review_fit("geomin")
  full <- plot(fit, what = "loadings")
  table <- get_results(fit, "loadings")
  expect_null(full$labels$caption)
  expect_match(full$labels$subtitle, "geomin rotation, oblique, 95% Wald intervals", fixed = TRUE)
  expect_equal(full$data$loading, table$loading)
  ranges <- ggplot2::layer_data(full, 2L)
  ranges <- ranges[order(ranges$PANEL, -ranges$y), ]
  expect_equal(ranges$xmin, table$loading - stats::qnorm(0.975) * table$standard_error)
  expect_equal(ranges$xmax, table$loading + stats::qnorm(0.975) * table$standard_error)
  # One pinned loading: the others keep their intervals.
  target <- matrix(NA_real_, 6, 2)
  target[1, 2] <- 0
  pinned <- plot(review_fit(list(method = "target", target = target, orthogonal = TRUE)),
                 what = "loadings")
  expect_identical(nrow(ggplot2::layer_data(pinned, 2L)), 11L)
  expect_match(pinned$labels$caption, "without a standard error", fixed = TRUE)
  expect_match(pinned$labels$subtitle, "95% Wald intervals", fixed = TRUE)
  # An unrotated fit keeps its caption.
  expect_match(plot(review_fit(), what = "loadings")$labels$caption, "Reference loadings",
               fixed = TRUE)
})

# ---- 15. Arguments of the orthogonal correlations -----------------------

test_that("review 15: orthogonal factor correlations read their arguments", {
  fit <- review_fit("varimax")
  expect_error(get_results(fit, "factor_correlations", vcov_type = "misspelled"),
               class = "latents_bad_argument")
  expect_error(get_results(fit, "factor_correlations", data = 123), class = "latents_bad_data")
  # As the oblique table refuses them.
  oblique <- review_fit("geomin")
  expect_error(get_results(oblique, "factor_correlations", vcov_type = "misspelled"),
               class = "latents_bad_argument")
  expect_error(get_results(oblique, "factor_correlations", data = 123),
               class = "latents_bad_data")
  table <- get_results(fit, "factor_correlations", vcov_type = "robust", data = review_data())
  expect_identical(table$correlation, 0)
  expect_true(is.na(table$standard_error))
})

# ---- 17. What the earlier tests left open -------------------------------

test_that("review 17: the default fit is the fit before the rotation was added", {
  # Computed on b7a52623, the commit before fmm() had `rotation`, with
  # review_fit()'s call less the argument (2026-12-12; R 4.5.2, macOS arm64).
  # The EM stops at 1e-12; 1e-8 leaves room for another platform's arithmetic.
  fit <- review_fit()
  expect_null(fit$rotation)
  expect_equal(fit$log_likelihood, -2799.58758465038, tolerance = 1e-12)
  loadings <- get_results(fit, "loadings")
  expect_equal(loadings$loading, c(
    0.734940932144, 0.718279266040, 0.671390996423, 0.203972291375, 0.454262264026,
    0.144857930491, 0, 0.221106440304, -0.012700475120, 0.670077219231, 0.804942845376,
    0.599845612914), tolerance = 1e-8)
  expect_equal(loadings$standard_error, c(
    0.046683861902, 0.047619649534, 0.041489322636, 0.056207177542, 0.066995634116,
    0.054139136045, NA, 0.050597987094, 0.046718652967, 0.044444298297, 0.053991473623,
    0.043145288139), tolerance = 1e-7)
  expect_equal(get_results(fit, "unique_variances")$unique_variance, c(
    0.382889741741, 0.386046295382, 0.272942629342, 0.325413577858, 0.346371445843,
    0.370763133664), tolerance = 1e-8)
  expect_equal(head(get_results(fit, "class_factor_scores")$score, 4L), c(
    -0.965096476160, 0.101013030250, -0.792777035359, -1.250643943288), tolerance = 1e-8)
  expect_false("rotation" %in% names(fit))
})

# The rotated solution of one block as a function of its coordinates (free
# loadings, then each owner's log unique variances), the rotation solved
# again at every point, against the analytic Jacobian.
review_jacobian <- function(fit, block = 1L) {
  spec <- fit$rotation
  blocks <- .latents_rotation_blocks(fit)
  profiles <- blocks$profiles[[block]]
  owners <- if (blocks$uniqueness_shared) 1L else profiles
  canonical <- blocks$loadings[[block]]
  d <- nrow(canonical)
  q <- ncol(canonical)
  free <- lower.tri(canonical, diag = TRUE)
  solved <- spec$blocks[[block]]
  criterion <- .rotation_criterion(spec)
  solution <- function(theta) {
    loadings <- matrix(0, d, q)
    loadings[free] <- theta[seq_len(sum(free))]
    unique_at <- matrix(exp(theta[-seq_len(sum(free))]), length(owners), d, byrow = TRUE)
    scale <- .latents_rotation_scale(loadings, unique_at, spec$standardize)
    turn <- .rotation_polish(loadings / sqrt(scale), solved$rotation, criterion,
                             spec$orthogonal)$rotation %*% solved$arrange
    rotated <- loadings %*% t(solve(turn))
    standardized <- lapply(seq_along(profiles), \(index) {
      own <- unique_at[if (blocks$uniqueness_shared) 1L else index, ]
      rotated / sqrt(rowSums(loadings^2) + own)
    })
    c(rotated, crossprod(turn), unlist(standardized))
  }
  at <- c(canonical[free], log(as.vector(t(blocks$uniquenesses[owners, , drop = FALSE]))))
  analytic <- .latents_rotation_errors(fit, NULL, jacobian = TRUE)[profiles]
  list(numeric = review_central(solution, at),
       analytic = rbind(analytic[[1L]]$loadings, analytic[[1L]]$correlations,
                        do.call(rbind, lapply(analytic, `[[`, "standardized"))))
}

test_that("review 17: the Jacobian with three factors, under every criterion", {
  set.seed(31)
  n <- 500
  loadings <- cbind(c(0.8, 0.7, 0.6, 0.2, 0, 0, 0, 0.1, 0), c(0, 0.2, 0, 0.8, 0.7, 0.6, 0, 0, 0.2),
                    c(0.1, 0, 0, 0, 0, 0.2, 0.8, 0.7, 0.6))
  scores <- matrix(rnorm(n * 3), n, 3) %*% chol(matrix(c(1, .3, .2, .3, 1, .4, .2, .4, 1), 3))
  data <- as.data.frame(scores %*% t(loadings) + matrix(rnorm(n * 9, sd = 0.6), n, 9))
  names(data) <- paste0("y", seq_len(9))
  target <- ifelse(loadings == 0, 0, NA)
  target[1, 1] <- 0.7
  rotations <- list(list(method = "geomin"), list(method = "oblimin"),
                    list(method = "oblimin", gamma = -0.5, standardize = "kaiser"),
                    list(method = "varimax", standardize = "none"),
                    list(method = "geomin", orthogonal = TRUE, standardize = "kaiser"),
                    list(method = "target", target = target),
                    list(method = "target", target = target, orthogonal = TRUE))
  invisible(lapply(rotations, \(rotation) {
    fit <- fmm(data, names(data), n_profiles = 1, n_factors = 3, n_starts = 3, seed = 1,
               tol = 1e-12, rotation = c(rotation, list(n_starts = 10)))
    record <- get_results(fit, "rotation")
    expect_true(record$converged && record$identified, info = rotation$method)
    found <- review_jacobian(fit)
    expect_identical(dim(found$analytic), c(27L + 9L + 27L, 24L + 9L))
    expect_equal(found$analytic, found$numeric, tolerance = 1e-6, info = rotation$method,
                 ignore_attr = TRUE)
  }))
})

test_that("review 17: the Jacobian with two profiles, loadings varying or equal", {
  # Loadings and unique variances of each profile: two blocks.
  varying <- review_two_fit("varying", "geomin")
  invisible(lapply(1:2, \(block) {
    found <- review_jacobian(varying, block)
    expect_identical(ncol(found$analytic), 11L + 6L)
    expect_equal(found$analytic, found$numeric, tolerance = 1e-6, ignore_attr = TRUE)
  }))
  # Equal loadings, unique variances of each profile: one block that both
  # profiles' log unique variances move, through the mean of the two in the
  # row scales and through each profile's own standard deviations.
  invisible(lapply(list("oblimin", list(method = "geomin", standardize = "kaiser"),
                        list(method = "varimax", standardize = "none")), \(rotation) {
    shared <- review_two_fit("equal", rotation)
    found <- review_jacobian(shared)
    expect_identical(dim(found$analytic), c(12L + 4L + 24L, 11L + 12L))
    expect_equal(found$analytic, found$numeric, tolerance = 1e-6, ignore_attr = TRUE)
    # Under the correlation scale the rotated loadings do depend on each
    # profile's unique variances; under the others they do not.
    by_unique <- found$analytic[seq_len(12L), 11L + seq_len(12L)]
    if (identical(shared$rotation$standardize, "correlation")) {
      expect_gt(max(abs(by_unique)), 1e-4)
    } else {
      expect_equal(max(abs(by_unique)), 0)
    }
    # The covariance is propagated: the errors are sqrt(diag(J V J')).
    covariance <- .latents_factor_covariance(shared, NULL, "observed")
    jacobian <- .latents_rotation_errors(shared, NULL, jacobian = TRUE)
    errors <- .latents_rotation_errors(shared, covariance)
    invisible(lapply(1:2, \(profile) {
      rows <- jacobian[[profile]]$standardized
      own <- covariance[colnames(rows), colnames(rows)]
      expect_equal(as.vector(errors[[profile]]$standardized),
                   sqrt(rowSums((rows %*% own) * rows)), tolerance = 1e-12)
    }))
    expect_false(isTRUE(all.equal(errors[[1L]]$standardized, errors[[2L]]$standardized)))
  }))
  # Loadings varying with unique variances equal across profiles.
  data <- review_two()
  mixed <- fmm(data, names(data), n_profiles = 2, n_factors = 2, loadings = "varying",
               variance_model = "equal", n_starts = 4, seed = 1, tol = 1e-10, rotation = "geomin")
  invisible(lapply(1:2, \(block) {
    found <- review_jacobian(mixed, block)
    expect_equal(found$analytic, found$numeric, tolerance = 1e-6, ignore_attr = TRUE)
  }))
})
