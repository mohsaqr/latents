# Rotation of exploratory factor loadings: the engine.
#
# An exploratory loading matrix A (d by q, factors of variance one) is
# identified up to a rotation. A rotation is a q by q matrix T with
# L = A T^-T the rotated loadings and Phi = T'T the factor correlations: T is
# orthogonal for an orthogonal rotation (L = A T, Phi = I) and has columns of
# length one for an oblique one. T minimizes a criterion Q(L) by the gradient
# projection algorithm of Jennrich (2001, 2002) as Bernaards and Jennrich
# (2005) state it, from several random starts, and is then polished by Newton
# steps on its stationarity conditions. The search works on loadings scaled
# to a mean squared row length of one (`.rotation_problem()`), so that its
# steps and tolerances do not depend on the indicators' units, and a
# stationary point is accepted only when the criterion's second derivative
# on the rotations is not negative there (`.rotation_curvature()`).
#
# The standard errors are the delta method's: T is an implicit function of A
# through the stationarity conditions (Jennrich, 1973; Asparouhov & Muthen,
# 2009), whose derivative `.rotation_jacobian()` solves exactly, with the
# analytic second derivative of each criterion.
#
# Asparouhov, T., & Muthen, B. (2009). Exploratory structural equation
# modeling. Structural Equation Modeling, 16, 397-438.
# Bernaards, C. A., & Jennrich, R. I. (2005). Gradient projection algorithms
# and software for arbitrary rotation criteria in factor analysis.
# Educational and Psychological Measurement, 65, 676-696.
# Browne, M. W. (2001). An overview of analytic rotation in exploratory
# factor analysis. Multivariate Behavioral Research, 36, 111-150.
# Jennrich, R. I. (1973). Standard errors for obliquely rotated factor
# loadings. Psychometrika, 38, 593-604.
# Jennrich, R. I. (1979). Admissible values of gamma in direct oblimin
# rotation. Psychometrika, 44, 173-177.
# Jennrich, R. I. (2002). A simple general method for oblique rotation.
# Psychometrika, 67, 7-19.
# Kaiser, H. F. (1958). The varimax criterion for analytic rotation in factor
# analysis. Psychometrika, 23, 187-200.
# Yates, A. (1987). Multivariate exploratory data analysis. SUNY Press.

#' The geomin epsilon Mplus uses for a number of factors
#'
#' Mplus's default "varies": 0.0001 with two factors, 0.001 with three and
#' 0.01 with four or more (Mplus User's Guide, ROTATION).
#' @param q The number of factors.
#' @return A single number.
#' @noRd
.rotation_geomin_epsilon <- function(q) {
  if (q <= 2L) 1e-4 else if (q == 3L) 1e-3 else 1e-2
}

#' A rotation criterion: its value, gradient and second derivative
#'
#' * `"varimax"` (Kaiser, 1958): `-sum((L^2 - colMeans(L^2))^2) / 4`.
#' * `"oblimin"` (the direct oblimin family; `gamma = 0` is quartimin):
#'   `sum(L^2 * (C L^2 N)) / 4`, `N` ones off the diagonal and
#'   `C = I - (gamma / d) 11'`.
#' * `"geomin"` (Yates, 1987; Browne, 2001):
#'   `sum_i prod_j (L_ij^2 + epsilon)^(1 / q)`.
#' * `"target"` (Browne, 2001, a partially specified target):
#'   `sum((L - B)^2)` over the specified entries of the target `B`.
#'
#' @param spec A rotation specification (`.latents_rotation_spec()`).
#' @return A list of two functions of a loading matrix: `evaluate()`, a list
#'   with `value` and `gradient` (d by q), and `hessian()`, the dq by dq
#'   derivative of the vectorized gradient with respect to the vectorized
#'   loadings.
#' @noRd
.rotation_criterion <- function(spec) {
  switch(
    spec$method,
    varimax = list(
      evaluate = function(loadings) {
        centred <- sweep(loadings^2, 2L, colMeans(loadings^2))
        list(value = -sum(centred^2) / 4, gradient = -loadings * centred)
      },
      hessian = function(loadings) {
        d <- nrow(loadings)
        centred <- sweep(loadings^2, 2L, colMeans(loadings^2))
        centring <- diag(d) - matrix(1 / d, d, d)
        flat <- as.vector(loadings)
        -diag(as.vector(centred), length(flat)) -
          2 * (flat * kronecker(diag(ncol(loadings)), centring)) %*%
          diag(flat, length(flat))
      }),
    oblimin = {
      weights <- function(d, q) {
        list(rows = diag(d) - matrix(spec$gamma / d, d, d),
             columns = matrix(1, q, q) - diag(q))
      }
      list(
        evaluate = function(loadings) {
          weight <- weights(nrow(loadings), ncol(loadings))
          cross <- weight$rows %*% loadings^2 %*% weight$columns
          list(value = sum(loadings^2 * cross) / 4, gradient = loadings * cross)
        },
        hessian = function(loadings) {
          weight <- weights(nrow(loadings), ncol(loadings))
          cross <- weight$rows %*% loadings^2 %*% weight$columns
          flat <- as.vector(loadings)
          diag(as.vector(cross), length(flat)) +
            2 * (flat * kronecker(weight$columns, weight$rows)) %*%
            diag(flat, length(flat))
        })
    },
    geomin = list(
      evaluate = function(loadings) {
        shifted <- loadings^2 + spec$epsilon
        product <- exp(rowSums(log(shifted)) / ncol(loadings))
        list(value = sum(product),
             gradient = (2 / ncol(loadings)) * (loadings / shifted) * product)
      },
      hessian = function(loadings) {
        d <- nrow(loadings)
        q <- ncol(loadings)
        shifted <- loadings^2 + spec$epsilon
        product <- exp(rowSums(log(shifted)) / q)
        ratio <- loadings / shifted
        own <- (2 / q) * product * (spec$epsilon - loadings^2) / shifted^2
        # Within a row, each pair of factors: (4 / q^2) product * ratio * ratio.
        cells <- expand.grid(row = seq_len(d), first = seq_len(q), second = seq_len(q))
        position <- function(row, column) row + (column - 1L) * d
        hessian <- matrix(0, d * q, d * q)
        hessian[cbind(position(cells$row, cells$first),
                      position(cells$row, cells$second))] <-
          (4 / q^2) * product[cells$row] * ratio[cbind(cells$row, cells$first)] *
          ratio[cbind(cells$row, cells$second)]
        hessian + diag(as.vector(own), d * q)
      }),
    target = {
      specified <- !is.na(spec$target)
      aim <- ifelse(specified, spec$target, 0)
      list(
        evaluate = function(loadings) {
          gap <- specified * (loadings - aim)
          list(value = sum(gap^2), gradient = 2 * gap)
        },
        hessian = function(loadings) diag(2 * as.vector(specified), length(loadings)))
    })
}

#' Rotated loadings, criterion and gradient with respect to the rotation
#' @param loadings The unrotated d by q matrix.
#' @param rotation The q by q matrix T.
#' @param criterion From `.rotation_criterion()`.
#' @return A list with `loadings` (`A T^-T`), `value` and `gradient` (the
#'   derivative of the criterion with respect to T). A matrix that is not a
#'   usable rotation (`.rotation_usable()`), or one at which the criterion is
#'   not finite, has the value `Inf` and no loadings or gradient, so a line
#'   search steps back from it.
#' @noRd
.rotation_evaluate <- function(loadings, rotation, criterion) {
  outside <- list(loadings = NULL, value = Inf, gradient = NULL)
  if (!.rotation_usable(rotation)) return(outside)
  inverse <- solve(rotation)
  rotated <- loadings %*% t(inverse)
  found <- criterion$evaluate(rotated)
  if (!is.finite(found$value) || !all(is.finite(found$gradient))) return(outside)
  list(loadings = rotated, value = found$value,
       gradient = -t(crossprod(rotated, found$gradient) %*% inverse))
}

#' Whether a matrix can serve as a rotation
#'
#' Its entries are finite and its columns far enough from linear dependence
#' for `T^-1` and the factorization of `T'T`: a reciprocal condition number
#' above `1e-7`, which two factors correlating `1 - 1e-13` still pass.
#' @param rotation A q by q matrix.
#' @return A single logical.
#' @noRd
.rotation_usable <- function(rotation) {
  all(is.finite(rotation)) && rcond(rotation) > 1e-7
}

#' The rotation problem in units of the loadings' size
#'
#' The loadings are divided by the root of their mean squared row length, and
#' the criterion is the one whose value at the scaled loadings is the
#' original's over `measure`: varimax and oblimin are homogeneous of degree
#' four, and geomin and a target of degree two once `epsilon` and the target
#' are scaled with the loadings. The minimizing rotation is the same, and the
#' steps, the convergence tolerance and the conditioning checks of the search
#' no longer depend on the units of the indicators.
#' @param loadings The d by q matrix handed to the criterion.
#' @param spec The rotation specification.
#' @return A list with `loadings` (scaled), `criterion` (for the scaled
#'   loadings), `unit` (the divisor) and `measure` (the factor that returns a
#'   criterion value to the loadings' units).
#' @noRd
.rotation_problem <- function(loadings, spec) {
  unit <- sqrt(sum(loadings^2) / nrow(loadings))
  if (!is.finite(unit) || unit <= 0) unit <- 1
  scaled <- spec
  if (identical(spec$method, "geomin")) scaled$epsilon <- spec$epsilon / unit^2
  if (identical(spec$method, "target")) scaled$target <- spec$target / unit
  list(loadings = loadings / unit, criterion = .rotation_criterion(scaled), unit = unit,
       measure = unit^(if (spec$method %in% c("varimax", "oblimin")) 4 else 2))
}

#' Bring a matrix back to the rotations
#' @param candidate A q by q matrix.
#' @param orthogonal Whether the rotation is orthogonal.
#' @return The nearest orthogonal matrix, or the matrix with its columns
#'   scaled to length one; a matrix with entries that are not finite is
#'   returned as it is.
#' @noRd
.rotation_retract <- function(candidate, orthogonal) {
  # Not a matrix to bring back: `.rotation_evaluate()` gives it the value Inf.
  if (!all(is.finite(candidate))) return(candidate)
  if (orthogonal) {
    decomposition <- svd(candidate)
    return(tcrossprod(decomposition$u, decomposition$v))
  }
  sweep(candidate, 2L, sqrt(colSums(candidate^2)), "/")
}

#' The gradient projected on the tangent space of the rotations
#' @param rotation The rotation T.
#' @param gradient The derivative of the criterion with respect to T.
#' @param orthogonal Whether the rotation is orthogonal.
#' @return A q by q matrix, zero at a stationary point.
#' @noRd
.rotation_project <- function(rotation, gradient, orthogonal) {
  if (orthogonal) {
    inner <- crossprod(rotation, gradient)
    return(gradient - rotation %*% ((inner + t(inner)) / 2))
  }
  gradient - sweep(rotation, 2L, colSums(rotation * gradient), "*")
}

#' Gradient projection from one start (Bernaards & Jennrich, 2005)
#'
#' Each step moves against the projected gradient, retracts to the rotations
#' and halves the step until the criterion falls by at least half the step
#' times the squared gradient.
#' @param loadings The unrotated d by q matrix.
#' @param start The starting rotation.
#' @param criterion From `.rotation_criterion()`.
#' @param orthogonal Whether the rotation is orthogonal.
#' @param max_iter,tol The bound on the iterations and the largest Frobenius
#'   norm of the projected gradient at convergence.
#' @return A list with `rotation`, `value`, `gradient_norm`, `iterations` and
#'   `converged`. A trial outside the rotations (linearly dependent columns)
#'   has the value `Inf` and is stepped back from; a start at which the
#'   criterion is not finite is returned unconverged.
#' @noRd
.rotation_descend <- function(loadings, start, criterion, orthogonal, max_iter, tol) {
  rotation <- start
  current <- .rotation_evaluate(loadings, rotation, criterion)
  if (!is.finite(current$value)) {
    return(list(rotation = rotation, value = Inf, gradient_norm = Inf, iterations = 0L,
                converged = FALSE))
  }
  step <- 1
  iterations <- 0L
  projected <- .rotation_project(rotation, current$gradient, orthogonal)
  size <- sqrt(sum(projected^2))
  # A descent iteration: each step starts where the last one ended, which no
  # apply function expresses. Bounded by `max_iter`.
  while (size >= tol && iterations < max_iter) {
    iterations <- iterations + 1L
    step <- 2 * step
    # Step halving, at most eleven trials as in Bernaards and Jennrich.
    for (trial in seq_len(11L)) {
      candidate <- .rotation_retract(rotation - step * projected, orthogonal)
      proposed <- .rotation_evaluate(loadings, candidate, criterion)
      if (current$value - proposed$value > 0.5 * size^2 * step) break
      step <- step / 2
    }
    if (!(proposed$value <= current$value)) break
    rotation <- candidate
    current <- proposed
    projected <- .rotation_project(rotation, current$gradient, orthogonal)
    size <- sqrt(sum(projected^2))
  }
  list(rotation = rotation, value = current$value, gradient_norm = size,
       iterations = iterations, converged = size < tol)
}

#' The stationarity conditions of a rotation and their derivatives
#'
#' With `L = A T^-T`, `G` the criterion's gradient at `L` and `Phi = T'T`, a
#' rotation is stationary when `L'G Phi^-1` is diagonal (oblique; Jennrich,
#' 2002) or `L'G` symmetric (orthogonal; Jennrich, 2001), and it is a rotation
#' when `Phi` has a unit diagonal, or is the identity. The q^2 conditions are
#' held in a q by q matrix: the off-diagonal of `L'G Phi^-1` with
#' `diag(Phi) - 1` on the diagonal, or the antisymmetric part of `L'G` below
#' the diagonal with `Phi - I` on and above it. Their differential in the
#' unrotated loadings and in T is exact, from the criterion's second
#' derivative.
#' @param loadings The unrotated d by q matrix A.
#' @param rotation The rotation T.
#' @param criterion From `.rotation_criterion()`.
#' @param orthogonal Whether the rotation is orthogonal.
#' @param by_loadings Whether to differentiate in the loadings too.
#' @return A list with `residual` (the q^2 conditions), `by_rotation` (q^2 by
#'   q^2, their derivative in vec T) and `by_loadings` (q^2 by dq, in vec A;
#'   `NULL` when not asked for).
#' @noRd
.rotation_conditions <- function(loadings, rotation, criterion, orthogonal,
                                 by_loadings = TRUE) {
  d <- nrow(loadings)
  q <- ncol(loadings)
  inverse_t <- t(solve(rotation))
  rotated <- loadings %*% inverse_t
  gradient <- criterion$evaluate(rotated)$gradient
  hessian <- criterion$hessian(rotated)
  phi <- crossprod(rotation)
  phi_inverse <- chol2inv(chol(phi))
  inner <- crossprod(rotated, gradient)
  scaled <- inner %*% phi_inverse
  below <- lower.tri(phi)
  residual <- if (orthogonal) {
    held <- phi - diag(q)
    held[below] <- (inner - t(inner))[below]
    held
  } else {
    held <- scaled
    diag(held) <- diag(phi) - 1
    held
  }
  differential <- function(change_loadings, change_rotation) {
    change_rotated <- change_loadings %*% inverse_t -
      rotated %*% t(change_rotation) %*% inverse_t
    change_gradient <- matrix(hessian %*% as.vector(change_rotated), d, q)
    change_phi <- crossprod(change_rotation, rotation) + crossprod(rotation, change_rotation)
    change_inner <- crossprod(change_rotated, gradient) + crossprod(rotated, change_gradient)
    if (orthogonal) {
      held <- change_phi
      held[below] <- (change_inner - t(change_inner))[below]
      return(as.vector(held))
    }
    held <- (change_inner - scaled %*% change_phi) %*% phi_inverse
    diag(held) <- diag(change_phi)
    as.vector(held)
  }
  unit <- function(rows, columns, index) {
    change <- matrix(0, rows, columns)
    change[index] <- 1
    change
  }
  none_loadings <- matrix(0, d, q)
  none_rotation <- matrix(0, q, q)
  list(residual = as.vector(residual),
       by_rotation = vapply(seq_len(q * q), function(index) {
         differential(none_loadings, unit(q, q, index))
       }, numeric(q * q)),
       by_loadings = if (by_loadings) vapply(seq_len(d * q), function(index) {
         differential(unit(d, q, index), none_rotation)
       }, numeric(q * q)))
}

#' Whether a matrix can be inverted to working precision
#' @param matrix A square matrix.
#' @return A single logical.
#' @noRd
.rotation_invertible <- function(matrix) {
  all(is.finite(matrix)) && rcond(matrix) > 1e-10
}

#' Polish a rotation by Newton steps on its stationarity conditions
#'
#' Gradient projection converges linearly; the delta method assumes the
#' conditions hold. A Newton step is kept while it shrinks the conditions and
#' does not raise the criterion, so the rotation stays at the minimum found.
#' @inheritParams .rotation_conditions
#' @param steps The largest number of steps.
#' @return A list with `rotation`, `value` and `residual` (the largest
#'   absolute condition; `Inf` for a matrix that is not a usable rotation).
#' @noRd
.rotation_polish <- function(loadings, rotation, criterion, orthogonal, steps = 25L) {
  value <- .rotation_evaluate(loadings, rotation, criterion)$value
  if (!is.finite(value)) return(list(rotation = rotation, value = value, residual = Inf))
  conditions <- .rotation_conditions(loadings, rotation, criterion, orthogonal,
                                     by_loadings = FALSE)
  slack <- 1e-10 * max(1, abs(value))
  # Newton's iteration: each step starts from the last. Bounded by `steps`.
  for (step in seq_len(steps)) {
    if (max(abs(conditions$residual)) < 1e-13 ||
        !.rotation_invertible(conditions$by_rotation)) break
    move <- matrix(solve(conditions$by_rotation, conditions$residual), nrow(rotation))
    candidate <- .rotation_retract(rotation - move, orthogonal)
    proposed_value <- .rotation_evaluate(loadings, candidate, criterion)$value
    # A step outside the rotations, or to a criterion that is not finite.
    if (!is.finite(proposed_value)) break
    proposed <- .rotation_conditions(loadings, candidate, criterion, orthogonal,
                                     by_loadings = FALSE)
    improved <- max(abs(proposed$residual)) < max(abs(conditions$residual)) &&
      proposed_value <= value + slack
    if (!isTRUE(improved)) break
    rotation <- candidate
    conditions <- proposed
    value <- proposed_value
  }
  list(rotation = rotation, value = value, residual = max(abs(conditions$residual)))
}

#' The derivative of a rotation with respect to the unrotated loadings
#'
#' The implicit function theorem on the stationarity conditions
#' (`.rotation_conditions()`): `dT/dA = -(dF/dT)^-1 dF/dA`.
#' @inheritParams .rotation_conditions
#' @return A q^2 by dq matrix (vec T by vec A), or `NULL` when the conditions
#'   do not determine the rotation locally (a criterion flat in some direction
#'   of the rotations, as a target with too few specified loadings).
#' @noRd
.rotation_jacobian <- function(loadings, rotation, criterion, orthogonal) {
  conditions <- .rotation_conditions(loadings, rotation, criterion, orthogonal)
  if (!.rotation_invertible(conditions$by_rotation)) return(NULL)
  -solve(conditions$by_rotation, conditions$by_loadings)
}

#' An orthonormal basis of the tangent space of the rotations
#' @param rotation The rotation T.
#' @param orthogonal Whether the rotation is orthogonal.
#' @return A list of q by q matrices: `T S` for the q(q - 1)/2 unit skew
#'   matrices `S` (orthogonal), or, for each column of T, the q - 1 directions
#'   orthogonal to it placed in that column (oblique).
#' @noRd
.rotation_tangent <- function(rotation, orthogonal) {
  q <- ncol(rotation)
  if (orthogonal) {
    pairs <- which(lower.tri(diag(q)), arr.ind = TRUE)
    return(lapply(seq_len(nrow(pairs)), function(index) {
      skew <- matrix(0, q, q)
      skew[pairs[index, 1L], pairs[index, 2L]] <- 1 / sqrt(2)
      skew[pairs[index, 2L], pairs[index, 1L]] <- -1 / sqrt(2)
      rotation %*% skew
    }))
  }
  unlist(lapply(seq_len(q), function(column) {
    complement <- qr.Q(qr(rotation[, column, drop = FALSE]), complete = TRUE)
    lapply(seq_len(q - 1L), function(index) {
      direction <- matrix(0, q, q)
      direction[, column] <- complement[, index + 1L]
      direction
    })
  }), recursive = FALSE)
}

#' The second derivative of the criterion on the rotations
#'
#' A stationary rotation is a minimum only if the criterion does not fall in
#' any direction of the rotations. The second derivative there is the
#' projection on the tangent space of the derivative of the projected
#' gradient (the Hessian of a function on an embedded manifold), computed
#' exactly from the criterion's second derivative, in an orthonormal basis of
#' the tangent space.
#' @inheritParams .rotation_conditions
#' @return A list with `least` (the smallest eigenvalue; `NA` when the
#'   derivative is not finite), `floor` (the size below which an eigenvalue
#'   counts as zero: `1e-8` of the largest, or of one) and `direction` (the
#'   q by q tangent direction of the smallest eigenvalue, of length one).
#' @noRd
.rotation_curvature <- function(loadings, rotation, criterion, orthogonal) {
  d <- nrow(loadings)
  q <- ncol(loadings)
  inverse <- solve(rotation)
  inverse_t <- t(inverse)
  rotated <- loadings %*% inverse_t
  gradient <- criterion$evaluate(rotated)$gradient
  hessian <- criterion$hessian(rotated)
  inner <- crossprod(rotated, gradient)
  # The derivative of the criterion in T, and that of its projection.
  slope <- -t(inner %*% inverse)
  symmetric <- function(matrix) (matrix + t(matrix)) / 2
  change_projected <- function(change, change_slope) {
    if (orthogonal) {
      return(change_slope - change %*% symmetric(crossprod(rotation, slope)) -
               rotation %*% symmetric(crossprod(change, slope) +
                                        crossprod(rotation, change_slope)))
    }
    change_slope - sweep(change, 2L, colSums(rotation * slope), "*") -
      sweep(rotation, 2L, colSums(change * slope + rotation * change_slope), "*")
  }
  basis <- .rotation_tangent(rotation, orthogonal)
  images <- lapply(basis, function(change) {
    change_rotated <- -rotated %*% t(change) %*% inverse_t
    change_gradient <- matrix(hessian %*% as.vector(change_rotated), d, q)
    change_inner <- crossprod(change_rotated, gradient) + crossprod(rotated, change_gradient)
    change_slope <- -t(change_inner %*% inverse - inner %*% inverse %*% change %*% inverse)
    change_projected(change, change_slope)
  })
  second <- vapply(images, function(image) {
    vapply(basis, function(direction) sum(direction * image), numeric(1))
  }, numeric(length(basis)))
  second <- symmetric(matrix(second, length(basis)))
  if (!all(is.finite(second))) return(list(least = NA_real_, floor = 0, direction = NULL))
  spectrum <- eigen(second, symmetric = TRUE)
  last <- length(spectrum$values)
  list(least = spectrum$values[last], floor = 1e-8 * max(1, abs(spectrum$values)),
       direction = Reduce(`+`, Map(`*`, basis, spectrum$vectors[, last])))
}

#' Leave a stationary point that is not a minimum
#'
#' Along a direction of negative second derivative the criterion falls on
#' both sides; the lower of the two is taken, with a step halved until the
#' criterion is below the stationary value.
#' @inheritParams .rotation_conditions
#' @param direction A tangent direction of negative second derivative.
#' @param value The criterion at `rotation`.
#' @return A rotation with a lower criterion, or `NULL` when none is found.
#' @noRd
.rotation_escape <- function(loadings, rotation, criterion, orthogonal, direction, value) {
  # Step halving from 0.1: bounded, and each trial depends on the last.
  for (step in 0.1 * 2^-(0:20)) {
    sides <- lapply(c(1, -1), function(side) {
      .rotation_retract(rotation + side * step * direction, orthogonal)
    })
    values <- vapply(sides, function(side) {
      .rotation_evaluate(loadings, side, criterion)$value
    }, numeric(1))
    if (min(values) < value - 1e-12 * max(1, abs(value))) return(sides[[which.min(values)]])
  }
  NULL
}

#' Rotate from one start to a minimum
#'
#' Gradient projection; a stationary point where the criterion's second
#' derivative is negative in some direction (a saddle or a maximum, as the
#' identity can be for a symmetric loading matrix) is left along that
#' direction and the descent resumed; then the Newton polish.
#' @param problem From `.rotation_problem()`.
#' @param start The starting rotation.
#' @param spec The rotation specification.
#' @return A list with `rotation`, `value`, `residual`, `iterations`,
#'   `stationary` (the stationarity conditions hold), `minimum` (and the
#'   second derivative is not negative), `definite` (it is positive: the
#'   minimum is isolated) and `status`: `"minimum"`, `"iterations"` (stopped
#'   by `max_iter`), `"stalled"` (no step lowered the criterion) or
#'   `"saddle"` (a stationary point that is not a minimum and was not left).
#' @noRd
.rotation_run <- function(problem, start, spec) {
  descend <- function(from, used) {
    found <- .rotation_descend(problem$loadings, from, problem$criterion, spec$orthogonal,
                               spec$max_iter - used, spec$tol)
    found$iterations <- found$iterations + used
    found
  }
  curvature <- function(rotation) {
    .rotation_curvature(problem$loadings, rotation, problem$criterion, spec$orthogonal)
  }
  run <- descend(start, 0L)
  # Each escape lowers the criterion, and the descent resumes where the last
  # ended: sequential by nature. Bounded by ten escapes and by `max_iter`.
  for (escape in seq_len(10L)) {
    if (!run$converged || run$iterations >= spec$max_iter) break
    bend <- curvature(run$rotation)
    if (is.na(bend$least) || bend$least >= -bend$floor) break
    away <- .rotation_escape(problem$loadings, run$rotation, problem$criterion,
                             spec$orthogonal, bend$direction, run$value)
    if (is.null(away)) break
    run <- descend(away, run$iterations)
  }
  polished <- .rotation_polish(problem$loadings, run$rotation, problem$criterion,
                               spec$orthogonal)
  stationary <- run$converged || polished$residual < spec$tol
  bend <- if (stationary) curvature(polished$rotation) else list(least = NA_real_, floor = 0)
  minimum <- stationary && !is.na(bend$least) && bend$least >= -bend$floor
  list(rotation = polished$rotation, value = polished$value, residual = polished$residual,
       iterations = run$iterations, stationary = stationary, minimum = minimum,
       definite = minimum && bend$least > bend$floor,
       status = if (minimum) "minimum" else if (stationary) "saddle" else
         if (run$iterations >= spec$max_iter) "iterations" else "stalled")
}

#' Which columns of a rotated solution the criterion does not sign
#' @param spec The rotation specification.
#' @param q The number of factors.
#' @return A logical vector: every factor, or under a target the factors
#'   whose specified targets are all zero.
#' @noRd
.rotation_free_signs <- function(spec, q) {
  if (!identical(spec$method, "target")) return(rep(TRUE, q))
  colSums(!is.na(spec$target) & spec$target != 0) == 0L
}

#' The order and signs of rotated factors
#'
#' A criterion does not order the factors or sign them. Each is signed so
#' that its loadings sum to a positive number (a sum that is zero to eight
#' decimals of the sum of their absolute values: so that its largest loading
#' is positive). They are ordered by the indicators that load on them: by the
#' mean position of the indicators weighted by their squared loadings, so
#' that the factor of the first indicators comes first; factors whose
#' positions agree to eight decimals by their sums of squared loadings, the
#' larger first, and then by their signed loadings from the first indicator
#' on, the larger first. Every rule reads a factor's own loadings, so the
#' result does not depend on the order the factors arrive in. A target names
#' its factors by its columns: their order is kept, and only a factor whose
#' specified targets are all zero is signed.
#' @param rotated The rotated d by q loadings, in the metric of the criterion.
#' @param spec The rotation specification.
#' @return A q by q signed permutation matrix P: the reported loadings are
#'   `rotated %*% P` and the reported correlations `P' Phi P`.
#' @noRd
.rotation_arrange <- function(rotated, spec) {
  q <- ncol(rotated)
  d <- nrow(rotated)
  total <- colSums(rotated)
  largest <- rotated[cbind(apply(abs(rotated), 2L, which.max), seq_len(q))]
  decisive <- ifelse(abs(total) > 1e-8 * colSums(abs(rotated)), total, largest)
  signs <- ifelse(.rotation_free_signs(spec, q) & decisive < 0, -1, 1)
  place <- if (identical(spec$method, "target")) seq_len(q) else {
    weight <- rotated^2
    centre <- colSums(weight * seq_len(d)) / colSums(weight)
    signed <- sweep(rotated, 2L, signs, "*") / max(sqrt(max(weight)), .Machine$double.xmin)
    keys <- c(list(round(centre, 8L), -round(colSums(weight) / sum(weight), 8L)),
              lapply(seq_len(d), function(row) -round(signed[row, ], 8L)))
    do.call(order, keys)
  }
  arrange <- matrix(0, q, q)
  arrange[cbind(place, seq_len(q))] <- signs[place]
  arrange
}

#' Whether two rotated solutions are one solution
#'
#' Up to what the criterion leaves open: the order and signs of the factors,
#' or under a target the signs of the factors it does not sign.
#' @param first,second Rotated d by q loadings (scaled, arranged).
#' @param spec The rotation specification.
#' @return A single logical: the loadings agree to five decimals of their
#'   largest.
#' @noRd
.rotation_same <- function(first, second, spec) {
  q <- ncol(first)
  free <- .rotation_free_signs(spec, q)
  close <- 1e-5 * max(1, abs(first))
  gap <- function(column, other) {
    straight <- max(abs(first[, column] - second[, other]))
    if (free[column]) min(straight, max(abs(first[, column] + second[, other]))) else straight
  }
  if (identical(spec$method, "target")) {
    return(all(vapply(seq_len(q), function(column) gap(column, column), numeric(1)) < close))
  }
  gaps <- vapply(seq_len(q), function(other) {
    vapply(seq_len(q), function(column) gap(column, other), numeric(1))
  }, numeric(q))
  pick <- apply(gaps, 1L, which.min)
  !anyDuplicated(pick) && all(gaps[cbind(seq_len(q), pick)] < close)
}

#' The starting rotations of a search
#'
#' The identity, then orthogonal matrices drawn uniformly: the Q of a normal
#' matrix with the signs of the diagonal of its R (without them the
#' determinant of every draw has one sign). A descent does not cross from the
#' rotations of determinant one to those of determinant minus one. Changing
#' the sign of a factor does, and leaves a criterion that does not sign that
#' factor as it was, so only a target with a nonzero entry in every column
#' has to be searched on both sides: its second start is the identity with
#' the first factor reflected.
#' @param q The number of factors.
#' @param spec The rotation specification.
#' @return A list of q by q orthogonal matrices: `n_starts` of them, or two
#'   when one start is asked for and both sides have to be searched.
#' @noRd
.rotation_starts <- function(q, spec) {
  fixed <- c(list(diag(q)),
             if (!any(.rotation_free_signs(spec, q))) list(diag(c(-1, rep(1, q - 1L)))))
  drawn <- lapply(seq_len(max(spec$n_starts - length(fixed), 0L)), function(start) {
    decomposition <- qr(matrix(stats::rnorm(q * q), q, q))
    sweep(qr.Q(decomposition), 2L, ifelse(diag(qr.R(decomposition)) < 0, -1, 1), "*")
  })
  c(fixed, drawn)
}

#' Rotate one loading matrix from several starts
#'
#' Every start is run to a minimum and polished (`.rotation_run()`), on the
#' scaled problem (`.rotation_problem()`). The reported rotation is the
#' lowest minimum; two minima are one when their criteria differ by less than
#' `1e-8` relative to one plus the criterion. Starts that did not finish
#' count for nothing, and when one of them ended below every minimum found,
#' it is reported, unconverged. Minima that tie but differ by more than the
#' order and signs of the factors (`.rotation_same()`) are counted in
#' `n_solutions`; the one reported is then the first by its arranged
#' loadings, the larger first, whatever the order of the starts.
#' @param loadings The d by q matrix handed to the criterion (standardized).
#' @param spec The rotation specification.
#' @return A list with `rotation` (T), `arrange` (the signed permutation),
#'   `criterion` (in the units of `loadings`), `residual` (the largest
#'   stationarity condition of the scaled problem), `converged` (a minimum
#'   was reached), `identified` (it is isolated and no other rotation ties
#'   with it), `status` (of the reported start, see `.rotation_run()`),
#'   `iterations`, `n_starts`, `n_converged` (starts that reached a minimum),
#'   `n_best` (starts at the best minimum), `n_minima` (distinct minima
#'   found) and `n_solutions` (rotations at the best minimum that differ by
#'   more than the order and signs of the factors).
#' @noRd
.rotation_search <- function(loadings, spec) {
  q <- ncol(loadings)
  problem <- .rotation_problem(loadings, spec)
  runs <- lapply(.rotation_starts(q, spec), function(start) .rotation_run(problem, start, spec))
  values <- vapply(runs, `[[`, numeric(1), "value")
  finished <- vapply(runs, `[[`, logical(1), "minimum")
  near <- function(value, other) abs(value - other) < 1e-8 * (1 + abs(other))
  arranged <- function(run) {
    rotated <- problem$loadings %*% t(solve(run$rotation))
    arrange <- .rotation_arrange(rotated, spec)
    list(arrange = arrange, loadings = rotated %*% arrange)
  }
  lowest <- which.min(values)
  best <- if (any(finished)) min(values[finished]) else Inf
  # A start that did not finish and ended below every minimum found: the
  # criterion may have none, and the lowest point is reported as unfinished.
  settled <- any(finished) && (finished[lowest] || near(best, values[lowest]))
  if (!settled) {
    chosen <- runs[[lowest]]
    return(list(rotation = chosen$rotation,
                arrange = if (is.finite(chosen$value)) arranged(chosen)$arrange else diag(q),
                criterion = chosen$value * problem$measure, residual = chosen$residual,
                converged = FALSE, identified = FALSE, status = chosen$status,
                iterations = chosen$iterations, n_starts = length(runs),
                n_converged = sum(finished), n_best = 0L, n_minima = 0L, n_solutions = 0L))
  }
  tied <- which(finished & near(values, best))
  reported <- lapply(runs[tied], arranged)
  # The tied minima that are not one solution: each start joins the first
  # solution it equals.
  solutions <- Reduce(function(found, index) {
    known <- vapply(found, function(other) {
      .rotation_same(reported[[other]]$loadings, reported[[index]]$loadings, spec)
    }, logical(1))
    if (any(known)) found else c(found, index)
  }, seq_along(tied), integer())
  first <- if (length(solutions) == 1L) solutions else {
    flat <- vapply(solutions, function(index) round(as.vector(reported[[index]]$loadings), 5L),
                   numeric(length(loadings)))
    solutions[do.call(order, c(asplit(-flat, 1L), list(decreasing = FALSE)))[1L]]
  }
  chosen <- runs[[tied[first]]]
  sorted <- sort(values[finished])
  list(rotation = chosen$rotation, arrange = reported[[first]]$arrange,
       criterion = chosen$value * problem$measure, residual = chosen$residual,
       converged = TRUE, identified = chosen$definite && length(solutions) == 1L,
       status = "minimum", iterations = chosen$iterations, n_starts = length(runs),
       n_converged = sum(finished), n_best = length(tied),
       n_minima = 1L + sum(!near(sorted[-1L], sorted[-length(sorted)])),
       n_solutions = length(solutions))
}

#' The derivative of a rotation with respect to the loadings it rotates
#'
#' `.rotation_jacobian()` on the scaled problem, so that whether the
#' conditions determine the rotation is judged in units of the loadings.
#' @param loadings The d by q matrix handed to the criterion.
#' @param rotation The rotation T.
#' @param spec The rotation specification.
#' @return A q^2 by dq matrix (vec T by vec of `loadings`), or `NULL`.
#' @noRd
.rotation_derivative <- function(loadings, rotation, spec) {
  problem <- .rotation_problem(loadings, spec)
  scaled <- .rotation_jacobian(problem$loadings, rotation, problem$criterion, spec$orthogonal)
  if (is.null(scaled)) NULL else scaled / problem$unit
}

# ---------------------------------------------------------------------------
# The rotation of a fitted factor mixture.

#' The methods `fmm(rotation = )` takes
#' @return A character vector, `"none"` first.
#' @noRd
.latents_rotation_methods <- function() c("none", "geomin", "oblimin", "varimax", "target")

#' The settings `fmm(rotation = )` takes in a list
#' @return A character vector, `"method"` first.
#' @noRd
.latents_rotation_settings <- function() {
  c("method", "orthogonal", "epsilon", "gamma", "target", "standardize", "n_starts",
    "max_iter", "tol", "seed", "reference")
}

#' Read a rotation request: its form, its names and its method
#'
#' Every request is checked, whether or not it asks for a rotation: a list
#' is named in full (`method` spelled out, since `$` would match a prefix),
#' holds no unknown setting, and `"none"` takes no settings.
#' @param rotation `fmm()`'s `rotation`.
#' @return `NULL` for no rotation (`NULL`, `"none"` or `list(method =
#'   "none")`); otherwise the request as a list with its `method` matched.
#'   Raises `latents_bad_argument`.
#' @noRd
.latents_rotation_request <- function(rotation) {
  if (is.null(rotation)) return(NULL)
  given <- if (is.list(rotation)) rotation else list(method = rotation)
  .latents_require(
    "`rotation` must be a method name, or a named list with `method` and its settings" =
      !is.null(names(given)) && all(nzchar(names(given))) && !anyDuplicated(names(given)) &&
      "method" %in% names(given))
  unknown <- setdiff(names(given), .latents_rotation_settings())
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "`rotation` does not take %s. Its settings are %s.",
      paste(sprintf("`%s`", unknown), collapse = ", "),
      paste(sprintf("`%s`", .latents_rotation_settings()), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  given$method <- .latents_match_arg(given[["method"]], .latents_rotation_methods(), "rotation")
  if (!identical(given$method, "none")) return(given)
  .latents_require(
    "`rotation` with the method \"none\" takes no settings: there is no rotation for them to set" =
      length(given) == 1L)
  NULL
}

#' Whether a rotation is asked for
#' @param rotation `fmm()`'s `rotation`.
#' @return `FALSE` for `"none"`, `NULL` or a list whose method is `"none"`.
#'   Raises `latents_bad_argument` for a request `.latents_rotation_request()`
#'   refuses.
#' @noRd
.latents_rotation_requested <- function(rotation) {
  !is.null(.latents_rotation_request(rotation))
}

#' Read and check a rotation request
#'
#' @param rotation A method name, or a list of `method` and its settings:
#'   `orthogonal`, `epsilon` (geomin), `gamma` (oblimin), `target` (a d by q
#'   matrix, `NA` where unspecified), `standardize`, `n_starts`, `max_iter`,
#'   `tol` and `seed`.
#' @param vars The indicators.
#' @param q The number of factors.
#' @param seed The fit's `seed` control, the default of the rotation's own.
#' @return `NULL` for no rotation; otherwise the completed specification.
#'   Raises `latents_bad_argument`.
#' @noRd
.latents_rotation_spec <- function(rotation, vars, q, seed = NULL) {
  given <- .latents_rotation_request(rotation)
  if (is.null(given)) return(NULL)
  method <- given$method
  # A count that is whole and that an integer holds.
  whole <- function(value, least) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value >= least &&
      value <= .Machine$integer.max && value == floor(value)
  }
  spec <- list(
    method = method,
    orthogonal = given$orthogonal %||% identical(method, "varimax"),
    epsilon = given$epsilon %||% .rotation_geomin_epsilon(q),
    gamma = given$gamma %||% 0,
    target = given$target,
    standardize = .latents_match_arg(given$standardize, c("correlation", "kaiser", "none"),
                                     "rotation$standardize"),
    n_starts = given$n_starts %||% 30L, max_iter = given$max_iter %||% 10000L,
    tol = given$tol %||% 1e-5, seed = given$seed %||% seed)
  number <- function(value) is.numeric(value) && length(value) == 1L && is.finite(value)
  .latents_require(
    "`rotation$orthogonal` must be TRUE or FALSE" =
      isTRUE(spec$orthogonal) || isFALSE(spec$orthogonal),
    "A varimax rotation is orthogonal: the criterion has no minimum over oblique rotations. Use \"oblimin\" or \"geomin\" for correlated factors." =
      !identical(method, "varimax") || spec$orthogonal,
    "`rotation$epsilon` belongs to the geomin rotation" =
      is.null(given$epsilon) || identical(method, "geomin"),
    "`rotation$epsilon` must be a single positive number" =
      number(spec$epsilon) && spec$epsilon > 0,
    "`rotation$gamma` belongs to the oblimin rotation" =
      is.null(given$gamma) || identical(method, "oblimin"),
    "`rotation$gamma` must be a single finite number" = number(spec$gamma),
    "`rotation$target` belongs to the target rotation" =
      is.null(given$target) || identical(method, "target"),
    "`rotation$n_starts` must be a positive whole number" = whole(spec$n_starts, 1),
    "`rotation$max_iter` must be a positive whole number" = whole(spec$max_iter, 1),
    "`rotation$tol` must be a single positive number" = number(spec$tol) && spec$tol > 0,
    "`rotation$reference` must be the number of one profile" =
      is.null(given$reference) || whole(given$reference, 1))
  # The reference profile of loadings equal across profiles whose factor
  # covariances differ (R/factor-rotation-models.R); kept only when given.
  if (!is.null(given$reference)) spec$reference <- as.integer(given$reference)
  # The seed set.seed() takes exactly, as every seed of the package.
  .multilpa_check_seed(spec$seed)
  spec$n_starts <- as.integer(spec$n_starts)
  spec$max_iter <- as.integer(spec$max_iter)
  if (identical(method, "target")) spec$target <- .latents_rotation_target(spec, vars, q)
  spec
}

#' Check the target of a target rotation
#'
#' An oblique rotation has q(q - 1) free directions and an orthogonal one
#' q(q - 1)/2, so a target needs at least as many specified loadings.
#' @param spec The specification, with the caller's `target`.
#' @param vars The indicators.
#' @param q The number of factors.
#' @return The target, a d by q matrix in the order of `vars`.
#' @noRd
.latents_rotation_target <- function(spec, vars, q) {
  target <- spec$target
  d <- length(vars)
  .latents_require(
    "A target rotation needs `rotation$target`, a matrix with one row per indicator and one column per factor, NA where the loading is not specified" =
      is.matrix(target) && (is.numeric(target) || all(is.na(target))),
    "`rotation$target` must have one row per indicator and one column per factor" =
      identical(dim(target), c(d, as.integer(q))),
    "`rotation$target` must hold finite numbers, or NA where a loading is not specified (NaN is neither)" =
      all(is.finite(target) | is.na(target)) && !any(is.nan(target)),
    "The row names of `rotation$target` must be the indicators in `vars`" =
      is.null(rownames(target)) || setequal(rownames(target), vars))
  if (!is.null(rownames(target))) target <- target[vars, , drop = FALSE]
  needed <- as.integer(if (spec$orthogonal) q * (q - 1L) / 2L else q * (q - 1L))
  if (sum(!is.na(target)) < needed) {
    stop(errorCondition(sprintf(paste(
      "`rotation$target` specifies %d loadings; %s rotation of %d factors needs",
      "at least %d to be determined."), sum(!is.na(target)),
      if (spec$orthogonal) "an orthogonal" else "an oblique", as.integer(q), needed),
      class = "latents_bad_argument", call = NULL))
  }
  storage.mode(target) <- "double"
  unname(target)
}

#' Refuse a rotation the model does not have
#' @param structure The structure code of the model.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_rotation_check_model <- function(structure) {
  factor <- .latents_factor_structure(structure)
  reason <- if (!is.null(factor$sets)) {
    paste("a confirmatory model (`n_factors` a list) has no rotation: its zero",
          "loadings identify the factors.")
  } else if (factor$n_factors < 2L) {
    "one factor has no rotation."
  } else if (identical(factor$factor_variances, "zero")) {
    paste("latent class factor analysis (`factor_variances = \"zero\"`) has",
          "factors without variance, so there is no factor scale to rotate on;",
          "its loadings are reported with their reference indicators.")
  }
  if (is.null(reason)) return(invisible(NULL))
  stop(errorCondition(sprintf("`rotation` cannot be applied: %s", reason),
                      class = "latents_bad_argument", call = NULL))
}

#' Refuse a reference profile the model does not have
#'
#' A reference profile is chosen only where the profiles share their loadings
#' and differ in the covariances of their factors: otherwise every profile's
#' factors have variance one.
#' @param spec From `.latents_rotation_spec()`, or `NULL`.
#' @param structure The structure code of the model.
#' @param k The number of profiles.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_rotation_check_reference <- function(spec, structure, k) {
  if (is.null(spec$reference)) return(invisible(NULL))
  factor <- .latents_factor_structure(structure)
  chosen <- factor$loadings_shared && identical(factor$factor_variances, "varying")
  reason <- if (!chosen) {
    paste("belongs to a model with `loadings = \"equal\"` and",
          "`factor_variances = \"varying\"`; in this model the factors of every",
          "profile have variance one.")
  } else if (spec$reference > k) {
    sprintf("must be one of the %d profiles.", as.integer(k))
  }
  if (is.null(reason)) return(invisible(NULL))
  stop(errorCondition(sprintf("`rotation$reference` %s", reason),
                      class = "latents_bad_argument", call = NULL))
}

#' The loading matrices of a fit that are rotated, and whose they are
#' @param x A mixture of factor analysers.
#' @return A list with `profiles` (for each block, the profiles that share
#'   its loadings), `block_of` (each profile's block), `loadings` (the
#'   canonical matrices, one per block) and `uniquenesses` (k by d).
#' @noRd
.latents_rotation_blocks <- function(x) {
  factor <- .latents_factor_structure(x$covariance_structure)
  k <- x$n_profiles
  canonical <- .latents_factor_loadings(x)
  d <- nrow(canonical[[1L]])
  q <- ncol(canonical[[1L]])
  uniquenesses <- .latents_factor_uniquenesses(
    array(unlist(.multilpa_fitted_blocks(x), use.names = FALSE), c(d, d, k)),
    array(unlist(canonical, use.names = FALSE), c(d, q, k)))
  profiles <- if (factor$loadings_shared) list(seq_len(k)) else as.list(seq_len(k))
  list(profiles = profiles,
       block_of = if (factor$loadings_shared) rep(1L, k) else seq_len(k),
       loadings = canonical[vapply(profiles, `[[`, integer(1), 1L)],
       uniquenesses = uniquenesses, loadings_shared = factor$loadings_shared,
       uniqueness_shared = factor$uniqueness_shared)
}

#' The row scales a rotation standardizes the loadings by
#'
#' `"correlation"` (Mplus's default): the model's standard deviation of each
#' indicator, the square root of its communality plus its unique variance;
#' with loadings equal and unique variances varying across profiles, the
#' unique variance is the mean of the profiles'. `"kaiser"` (Kaiser, 1958):
#' the square root of the communality. `"none"`: one. A scale is judged
#' against the indicator's own variance, not against a fixed number, so
#' indicators in small units are scaled like any other.
#' @param loadings A d by q matrix with factors of variance one.
#' @param uniquenesses The unique variances of the block's profiles, one row
#'   per profile.
#' @param standardize The rule.
#' @return A vector of d squared scales. Raises `latents_bad_argument` for an
#'   indicator without model variance, or under `"kaiser"` one whose
#'   communality is zero to working precision of its variance.
#' @noRd
.latents_rotation_scale <- function(loadings, uniquenesses, standardize) {
  if (identical(standardize, "none")) return(rep(1, nrow(loadings)))
  communality <- rowSums(loadings^2)
  variance <- communality + colMeans(uniquenesses)
  refuse <- function(text) {
    stop(errorCondition(text, class = "latents_bad_argument", call = NULL))
  }
  if (!all(is.finite(variance) & variance > 0)) {
    refuse(paste(
      "An indicator has no model variance (no communality and no unique variance),",
      "so its row of loadings cannot be standardized; use `standardize = \"none\"`."))
  }
  if (identical(standardize, "kaiser") &&
      any(communality <= sqrt(.Machine$double.eps) * variance)) {
    refuse(paste(
      "An indicator has no communality, so its row of loadings cannot be",
      "standardized by it; use `standardize = \"correlation\"` or \"none\"."))
  }
  if (identical(standardize, "kaiser")) communality else variance
}

#' Rotate the loadings of a fitted mixture of factor analysers
#'
#' Each loading matrix (one, or one per profile) is rotated on its own, from
#' the canonical form the fit is estimated in. The rotation's random starts
#' are drawn under the rotation's seed, and the caller's stream is restored.
#' @param fit A fitted mixture of factor analysers.
#' @param spec From `.latents_rotation_spec()`, or `NULL`.
#' @return The fit with `rotation`: the specification and `blocks`, one
#'   `.rotation_search()` result per loading matrix. Warns
#'   `latents_unconverged` for a block that is not at a minimum and
#'   `latents_unidentified` for a minimum that does not determine the
#'   rotation.
#' @noRd
.latents_rotate_fit <- function(fit, spec) {
  if (is.null(spec)) return(fit)
  # The models of Clark et al. (R/factor-rotation-models.R).
  if (.rotation_is_model(fit)) return(.latents_rotate_model(fit, spec))
  .latents_local_seed(spec$seed)
  blocks <- .latents_rotation_blocks(fit)
  solved <- lapply(seq_along(blocks$profiles), function(block) {
    loadings <- blocks$loadings[[block]]
    scale <- .latents_rotation_scale(
      loadings, blocks$uniquenesses[blocks$profiles[[block]], , drop = FALSE],
      spec$standardize)
    standardized <- loadings / sqrt(scale)
    found <- .rotation_search(standardized, spec)
    # A minimum whose stationarity conditions cannot be differentiated has no
    # delta method either.
    found$identified <- found$identified &&
      !is.null(.rotation_derivative(standardized, found$rotation, spec))
    found
  })
  fit$rotation <- c(spec, list(blocks = solved))
  .latents_rotation_warn(fit$rotation)
  fit
}

#' Say what a rotation did not reach
#' @param rotation A fit's `rotation`: the specification and its `blocks`.
#' @return `NULL`, invisibly. Warns `latents_unconverged` (one warning for
#'   each way a block stopped short of a minimum) and `latents_unidentified`.
#' @noRd
.latents_rotation_warn <- function(rotation) {
  blocks <- rotation$blocks
  field <- function(name, type) vapply(blocks, `[[`, type, name)
  converged <- field("converged", logical(1))
  status <- field("status", character(1))
  residual <- field("residual", numeric(1))
  stopped <- function(how) !converged & status == how
  unconverged <- function(text) {
    warning(warningCondition(text, class = "latents_unconverged", call = NULL))
  }
  if (any(stopped("iterations"))) {
    unconverged(sprintf(paste(
      "The %s rotation did not converge in %d iterations (largest stationarity",
      "condition %.2g), so the rotated loadings are not at a minimum of the",
      "criterion and have no standard errors; raise `max_iter` in `rotation`."),
      rotation$method, rotation$max_iter, max(residual[stopped("iterations")])))
  }
  if (any(stopped("stalled"))) {
    correlation <- max(vapply(blocks[stopped("stalled")], function(block) {
      max(abs(crossprod(block$rotation) - diag(ncol(block$rotation))))
    }, numeric(1)))
    unconverged(sprintf(paste(
      "The %s rotation stopped short of a minimum: no step lowered the criterion",
      "further (largest stationarity condition %.2g, largest factor correlation",
      "%.6f). The criterion may have no minimum over these rotations, as an",
      "oblique oblimin criterion with a positive `gamma` has none for some",
      "loadings. The rotated loadings have no standard errors."),
      rotation$method, max(residual[stopped("stalled")]), correlation))
  }
  if (any(stopped("saddle"))) {
    unconverged(sprintf(paste(
      "The %s rotation ended at a stationary point that is not a minimum of the",
      "criterion (a saddle or a maximum) and found no way down from it, so the",
      "rotated loadings have no standard errors; raise `n_starts` in `rotation`."),
      rotation$method))
  }
  unidentified <- function(text) {
    warning(warningCondition(text, class = "latents_unidentified", call = NULL))
  }
  several <- field("n_solutions", integer(1)) > 1L
  if (any(converged & several)) {
    unidentified(sprintf(paste(
      "%d rotations that differ by more than the order and signs of the factors",
      "reach the same minimum of the %s criterion, so the reported loadings are",
      "one of several equally good solutions and have no standard errors."),
      max(field("n_solutions", integer(1))), rotation$method))
  }
  if (any(converged & !several & !field("identified", logical(1)))) {
    unidentified(paste(
      "The rotation criterion does not determine the rotation at its minimum",
      "(it is flat in some direction), so the rotated loadings are one of many",
      "equally good solutions and have no standard errors."))
  }
  invisible(NULL)
}

#' Which rotated values have no error because nothing moves them
#'
#' An error of zero, up to rounding, against the largest of the errors, each
#' in units of its own: a loading in standard deviations of its indicator, a
#' regression in standard deviations of the factor per standard deviation of
#' its covariate. Without the units a covariate or an indicator recorded in
#' large units has a large error, and the errors of the other values, small
#' beside it, were taken for zero.
#' @param errors The standard errors of the values.
#' @param unit The unit of each value, a positive number.
#' @return One logical per value.
#' @noRd
.rotation_held <- function(errors, unit = rep(1, length(errors))) {
  relative <- errors / unit
  relative <= 1e-8 * max(relative)
}

#' Move the rotations of a fit with its profiles
#'
#' Loadings that vary across profiles have one rotation per profile, which
#' belongs to the profile's loading matrix and is reordered with it; equal
#' loadings have one rotation, which stays.
#' @param x A fitted model.
#' @param order An integer permutation of the profiles: new profile `j` is
#'   old profile `order[j]`.
#' @return The fit, the blocks of its `rotation` in the new order.
#' @noRd
.latents_rotation_permute <- function(x, order) {
  blocks <- x$rotation$blocks
  # The reference profile of loadings equal across profiles (a model of Clark
  # et al.) keeps its factors of variance one under its new number.
  if (!is.null(blocks) && !is.null(x$rotation$reference)) {
    x$rotation$reference <- match(x$rotation$reference, order)
  }
  if (is.null(blocks) || length(blocks) == 1L) return(x)
  stopifnot("a rotation has one block, or one for each profile" =
              length(blocks) == length(order))
  x$rotation$blocks <- blocks[order]
  x
}

#' The rotated loadings and factor correlations of a fit
#' @param x A rotated fit.
#' @return A list with one element per profile: `loadings` (d by q, in the
#'   indicators' units), `correlations` (q by q), `standardized` (the
#'   loadings divided by the profile's model standard deviations) and
#'   `transform` (q by q, the rotated factors as combinations of the
#'   canonical ones: `eta* = transform %*% eta`).
#' @noRd
.latents_rotated <- function(x) {
  if (.rotation_is_model(x)) return(.rotation_model_summary(x))
  blocks <- .latents_rotation_blocks(x)
  lapply(seq_len(x$n_profiles), function(profile) {
    block <- blocks$block_of[profile]
    solved <- x$rotation$blocks[[block]]
    move <- solved$rotation %*% solved$arrange
    loadings <- blocks$loadings[[block]] %*% t(solve(move))
    deviation <- sqrt(rowSums(blocks$loadings[[block]]^2) + blocks$uniquenesses[profile, ])
    correlations <- crossprod(move)
    # The diagonal is one by construction; off it an orthogonal rotation has
    # exact zeros.
    if (x$rotation$orthogonal) correlations <- diag(ncol(move))
    list(loadings = loadings, correlations = correlations,
         standardized = loadings / deviation, transform = t(move))
  })
}

#' Delta-method standard errors of a rotated solution
#'
#' The rotated loadings, factor correlations and standardized loadings are
#' functions of the fit's free coordinates (the canonical loadings on and
#' below the diagonal and the log unique variances): through the row scales,
#' the rotation (`.rotation_jacobian()`) and `L = A T^-T`. Their covariance is
#' `J V J'`, `V` the covariance of the coordinates.
#' @param x A rotated fit.
#' @param covariance The covariance of the fit's unconstrained coordinates,
#'   named as [coef()] names them, or `NULL`.
#' @return A list with one element per profile: `loadings`, `correlations`
#'   and `standardized`, matrices of standard errors (`NA` without a
#'   covariance or a converged and identified rotation, and for a value the
#'   rotation holds fixed); with `jacobian`, the same lists hold the
#'   Jacobians instead (rows by the block's coordinates).
#' @noRd
.latents_rotation_errors <- function(x, covariance, jacobian = FALSE) {
  spec <- x$rotation
  blocks <- .latents_rotation_blocks(x)
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  q <- ncol(blocks$loadings[[1L]])
  factors <- .latents_factor_names(q)
  free <- which(lower.tri(matrix(0, d, q), diag = TRUE), arr.ind = TRUE)
  key <- function(parameter, outcome, term) {
    .multilpa_parameter_names(data.frame(level = "measurement", parameter = parameter,
                                         outcome = outcome, term = term))
  }
  by_block <- lapply(seq_along(blocks$profiles), function(block) {
    profiles <- blocks$profiles[[block]]
    solved <- spec$blocks[[block]]
    loadings <- blocks$loadings[[block]]
    # The unique variances the block's profiles have: one shared set, or one
    # per profile.
    owners <- if (blocks$uniqueness_shared) 1L else profiles
    owner_of <- if (blocks$uniqueness_shared) rep(1L, length(profiles)) else
      seq_along(profiles)
    unique_values <- blocks$uniquenesses[owners, , drop = FALSE]
    names <- c(
      key("loading", if (blocks$loadings_shared) "shared" else paste0("profile_", block),
          .latents_term(vars[free[, 1L]], factors[free[, 2L]])),
      unlist(lapply(owners, function(owner) {
        key("log_uniqueness",
            if (blocks$uniqueness_shared) "shared" else paste0("profile_", owner), vars)
      }), use.names = FALSE))
    communality <- rowSums(loadings^2)
    scale <- .latents_rotation_scale(loadings, unique_values, spec$standardize)
    weight <- 1 / sqrt(scale)
    standardized <- loadings * weight
    by_loadings <- .rotation_derivative(standardized, solved$rotation, spec)
    empty <- lapply(profiles, function(profile) {
      list(loadings = matrix(NA_real_, d, q), correlations = matrix(NA_real_, q, q),
           standardized = matrix(NA_real_, d, q))
    })
    # The implicit function is that of an isolated minimum: a rotation stopped
    # short of one, or one of several equally good ones, has no derivative to
    # give.
    if (is.null(by_loadings) || !isTRUE(solved$converged) || !isTRUE(solved$identified) ||
        (is.null(covariance) && !jacobian)) return(empty)
    inverse_t <- t(solve(solved$rotation))
    rotated <- loadings %*% inverse_t
    reported <- rotated %*% solved$arrange
    deviations <- lapply(seq_along(profiles), function(index) {
      1 / sqrt(communality + unique_values[owner_of[index], ])
    })
    n_free <- nrow(free)
    columns <- vapply(seq_along(names), function(coordinate) {
      change <- matrix(0, d, q)
      change_unique <- matrix(0, length(owners), d)
      if (coordinate <= n_free) {
        change[free[coordinate, , drop = FALSE]] <- 1
      } else {
        # A log unique variance: d psi = psi d eta.
        at <- coordinate - n_free
        owner <- (at - 1L) %/% d + 1L
        indicator <- (at - 1L) %% d + 1L
        change_unique[owner, indicator] <- unique_values[owner, indicator]
      }
      change_communality <- 2 * rowSums(loadings * change)
      change_scale <- switch(spec$standardize,
                             correlation = change_communality + colMeans(change_unique),
                             kaiser = change_communality, none = rep(0, d))
      change_standardized <- change * weight - 0.5 * weight^3 * change_scale * loadings
      change_rotation <- matrix(by_loadings %*% as.vector(change_standardized), q, q)
      change_rotated <- (change %*% inverse_t -
                           rotated %*% t(change_rotation) %*% inverse_t) %*% solved$arrange
      change_phi <- t(solved$arrange) %*%
        (crossprod(change_rotation, solved$rotation) +
           crossprod(solved$rotation, change_rotation)) %*% solved$arrange
      per_profile <- lapply(seq_along(profiles), function(index) {
        deviation <- deviations[[index]]
        change_variance <- change_communality + change_unique[owner_of[index], ]
        change_rotated * deviation - 0.5 * deviation^3 * change_variance * reported
      })
      c(as.vector(change_rotated), as.vector(change_phi), unlist(per_profile))
    }, numeric(d * q + q * q + length(profiles) * d * q))
    colnames(columns) <- names
    pieces <- function(values, shape) {
      lapply(seq_along(profiles), function(index) {
        list(loadings = shape(values[seq_len(d * q)], d),
             correlations = shape(values[d * q + seq_len(q * q)], q),
             standardized = shape(values[d * q + q * q + (index - 1L) * d * q +
                                           seq_len(d * q)], d))
      })
    }
    if (jacobian) {
      return(lapply(seq_along(profiles), function(index) {
        rows <- function(at) columns[at, , drop = FALSE]
        list(loadings = rows(seq_len(d * q)), correlations = rows(d * q + seq_len(q * q)),
             standardized = rows(d * q + q * q + (index - 1L) * d * q + seq_len(d * q)))
      }))
    }
    stopifnot("the covariance must name the rotated block's coordinates" =
                all(names %in% rownames(covariance)))
    block_covariance <- covariance[names, names, drop = FALSE]
    errors <- sqrt(pmax(rowSums((columns %*% block_covariance) * columns), 0))
    # A value the rotation holds (a loading a target pins exactly) moves with
    # no coordinate: it is not an estimate and has no error, as in the
    # unrotated tables. Judged against the block's largest error, a loading's
    # error in standard deviations of its indicator: an indicator in large
    # units does not make the errors of the others look like zero.
    spread <- 1 / deviations[[1L]]
    errors[.rotation_held(errors, c(rep(spread, times = q), rep(1, q * q),
                                    rep(1, length(profiles) * d * q)))] <- NA_real_
    found <- pieces(errors, function(values, rows) matrix(values, rows, q))
    lapply(found, function(profile) {
      # A factor's correlation with itself is one, and orthogonal factors
      # correlate zero, by construction: no error.
      profile$correlations[] <- if (spec$orthogonal) NA_real_ else
        ifelse(diag(q) == 1, NA_real_, profile$correlations)
      profile
    })
  })
  ordered <- vector("list", x$n_profiles)
  ordered[unlist(blocks$profiles)] <- unlist(by_block, recursive = FALSE)
  ordered
}

#' The rotated loadings table
#' @param x A rotated fit.
#' @param data,vcov_type As `.latents_loadings_frame()`.
#' @return One row per profile, indicator and factor.
#' @noRd
.latents_rotated_loadings_frame <- function(x, data = NULL, vcov_type = NULL) {
  if (.rotation_is_model(x)) return(.rotation_model_loadings_frame(x, data, vcov_type))
  rotated <- .latents_rotated(x)
  errors <- .latents_rotation_errors(x, .latents_factor_covariance(x, data, vcov_type))
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  q <- ncol(rotated[[1L]]$loadings)
  flat <- function(found, name) {
    unlist(lapply(found, function(profile) as.vector(profile[[name]])), use.names = FALSE)
  }
  data.frame(
    profile = rep(seq_len(x$n_profiles), each = d * q),
    indicator = rep(rep(vars, times = q), times = x$n_profiles),
    factor = .latents_display_factor(
      rep(rep(.latents_factor_names(q), each = d), times = x$n_profiles), x),
    loading = flat(rotated, "loadings"), standard_error = flat(errors, "loadings"),
    boundary = FALSE,
    stringsAsFactors = FALSE)
}

#' The factor correlations of a rotated fit
#' @inheritParams .latents_rotated_loadings_frame
#' @return One row per profile and pair of factors: `profile`, `factor`,
#'   `with`, `correlation`, `standard_error`.
#' @noRd
.latents_factor_correlation_frame <- function(x, data = NULL, vcov_type = NULL) {
  if (.rotation_is_model(x)) return(.rotation_model_correlation_frame(x, data, vcov_type))
  rotated <- .latents_rotated(x)
  # Orthogonal factors correlate zero by construction: no errors to compute,
  # but the arguments are read as the oblique table reads them.
  covariance <- if (!x$rotation$orthogonal) .latents_factor_covariance(x, data, vcov_type) else {
    if (!is.null(vcov_type)) .latents_match_arg(vcov_type, c("observed", "robust"), "vcov_type")
    if (!is.null(data)) .latents_check_data_frame(data, substitute(data))
    NULL
  }
  errors <- .latents_rotation_errors(x, covariance)
  q <- ncol(rotated[[1L]]$correlations)
  pairs <- which(lower.tri(diag(q)), arr.ind = TRUE)
  names <- .latents_display_factor(.latents_factor_names(q), x)
  at <- function(found) {
    unlist(lapply(found, function(profile) profile$correlations[pairs]), use.names = FALSE)
  }
  data.frame(profile = rep(seq_len(x$n_profiles), each = nrow(pairs)),
             factor = rep(names[pairs[, 2L]], times = x$n_profiles),
             with = rep(names[pairs[, 1L]], times = x$n_profiles),
             correlation = at(rotated), standard_error = at(errors),
             stringsAsFactors = FALSE)
}

#' How a fit's loadings were rotated
#' @param x A rotated fit.
#' @return One row per profile: `profile`, `rotation`, `type`, `standardize`,
#'   `criterion`, `converged`, `identified`, `iterations`, `n_starts`,
#'   `n_converged`, `n_best`, `n_minima` and `n_solutions`.
#' @noRd
.latents_rotation_frame <- function(x) {
  spec <- x$rotation
  block_of <- spec$block_of %||% .latents_rotation_blocks(x)$block_of
  field <- function(name, type) {
    vapply(spec$blocks[block_of], function(block) block[[name]], type)
  }
  data.frame(profile = seq_len(x$n_profiles), rotation = spec$method,
             type = if (spec$orthogonal) "orthogonal" else "oblique",
             standardize = spec$standardize, criterion = field("criterion", numeric(1)),
             converged = field("converged", logical(1)),
             identified = field("identified", logical(1)),
             iterations = field("iterations", integer(1)),
             n_starts = field("n_starts", integer(1)),
             n_converged = field("n_converged", integer(1)),
             n_best = field("n_best", integer(1)), n_minima = field("n_minima", integer(1)),
             n_solutions = field("n_solutions", integer(1)), stringsAsFactors = FALSE)
}

#' The standardized table of a rotated fit
#'
#' The loadings and factor covariances of the canonical form are replaced by
#' the rotated ones: a loading standardized by its indicator (`"stdyx"`,
#' `"stdy"`) is the rotated loading over the profile's model standard
#' deviation, and by the factors alone (`"std"`) the rotated loading itself,
#' the factors having variance one; a covariance of two factors is their
#' correlation. Intercepts and unique variances do not depend on the rotation.
#'
#' The rotated rows take their errors from the covariance of the fit's own
#' coordinates, as the `"loadings"` table does: the type asked for, the
#' table's default (`"observed"`), or for a fit with sampling weights the
#' robust one. The canonical table gives a weighted fit no errors; its
#' notice is then restated for the rows it still applies to.
#' @param x A rotated fit.
#' @param data,level,vcov_type As the standardized table's.
#' @return The standardized table of the canonical form, its loading and
#'   factor-covariance rows rotated.
#' @noRd
.latents_rotated_standardized <- function(x, data, level, vcov_type) {
  if (.rotation_is_model(x)) return(.rotation_clark_standardized(x, data, level, vcov_type))
  withheld <- NULL
  table <- withCallingHandlers(
    .fms_view_table(x, "standardized", data, level, vcov_type),
    latents_no_standard_errors = function(notice) {
      withheld <<- conditionMessage(notice)
      invokeRestart("muffleMessage")
    })
  rotated <- .latents_rotated(x)
  # A weighted fit and a fit under a sampling design have the covariance
  # their own inference chooses (the robust one, or the replicates').
  covariance <- .latents_factor_covariance(
    x, data, vcov_type %||% if (!.latents_is_weighted(x) && !.latents_has_design(x)) "observed")
  if (!is.null(withheld) && !is.null(covariance)) {
    .multilpa_notice(sub("No standard errors in this table",
                         "No standard errors for the intercepts and unique variances in this table",
                         trimws(withheld), fixed = TRUE),
                     class = "latents_no_standard_errors")
  }
  errors <- .latents_rotation_errors(x, covariance)
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  q <- ncol(rotated[[1L]]$loadings)
  factors <- .latents_display_factor(.latents_factor_names(q), x)
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  # A value without an error (one the rotation holds fixed) has no test.
  wald <- function(estimate, error) {
    found <- .inference_wald(estimate, error, level)
    data.frame(estimate = found$estimate, standard_error = found$std_error,
               statistic = found$statistic, p_value = found$p_value,
               conf_low = found$conf_low, conf_high = found$conf_high,
               # A rotated value is a function of several estimates.
               boundary = FALSE)
  }
  rows <- function(kind, profile) {
    found <- rotated[[profile]]
    error <- errors[[profile]]
    by_indicator <- !identical(kind, "std")
    rbind(
      data.frame(profile = profile, parameter = "loading",
                 outcome = rep(vars, times = q), term = rep(factors, each = d),
                 standardization = kind, unstandardized = as.vector(found$loadings),
                 wald(as.vector(if (by_indicator) found$standardized else found$loadings),
                      as.vector(if (by_indicator) error$standardized else error$loadings)),
                 stringsAsFactors = FALSE),
      data.frame(profile = profile, parameter = "factor_covariance",
                 outcome = factors[pairs[, 2L]], term = factors[pairs[, 1L]],
                 standardization = kind, unstandardized = found$correlations[pairs],
                 wald(found$correlations[pairs], error$correlations[pairs]),
                 stringsAsFactors = FALSE))
  }
  kinds <- unique(table$standardization)
  kept <- table[!table$parameter %in% c("loading", "factor_covariance"), , drop = FALSE]
  stopifnot("a mixture of factor analysers standardizes intercepts, loadings, unique variances and factor covariances" =
              all(kept$parameter %in% c("intercept", "unique_variance")))
  pieces <- lapply(kinds, function(kind) {
    own <- kept[kept$standardization == kind, , drop = FALSE]
    rbind(own, do.call(rbind, lapply(seq_len(x$n_profiles), function(profile) {
      rows(kind, profile)
    })))
  })
  result <- do.call(rbind, pieces)
  parameters <- c("intercept", "loading", "unique_variance", "factor_covariance")
  data.frame(result[order(match(result$standardization, kinds), result$profile,
                          match(result$parameter, parameters)), , drop = FALSE],
             row.names = NULL)
}

#' A phrase naming a fit's rotation
#' @param x A rotated fit.
#' @return One string, such as "geomin rotation, oblique".
#' @noRd
.latents_rotation_label <- function(x) {
  sprintf("%s rotation, %s", x$rotation$method,
          if (x$rotation$orthogonal) "orthogonal" else "oblique")
}

#' Print the rotation line of a rotated fit
#' @param x A fitted model.
#' @return `NULL`, invisibly; a fit without a rotation prints nothing.
#' @noRd
.latents_print_rotation <- function(x) {
  if (is.null(x$rotation)) return(invisible(NULL))
  blocks <- x$rotation$blocks
  flag <- function(name) vapply(blocks, function(block) isTRUE(block[[name]]), logical(1))
  agree <- vapply(blocks, function(block) block$n_best == block$n_starts, logical(1))
  outcome <- if (!all(flag("converged"))) {
    "the rotation did not reach a minimum of its criterion"
  } else if (!all(flag("identified"))) {
    "the criterion does not determine the rotation"
  } else if (all(agree)) {
    sprintf("every one of %d rotation starts reached the minimum", blocks[[1L]]$n_starts)
  } else {
    "the rotation starts reached more than one minimum"
  }
  cat(sprintf("Loadings: %s (rows standardized: %s); %s. get_results(x, \"rotation\").\n",
              .latents_rotation_label(x), x$rotation$standardize, outcome))
  invisible(NULL)
}

#' @title Rotate the factor loadings of an exploratory factor mixture model
#' @description
#' The `rotation` argument of [fmm()] reports the loadings of an exploratory
#' model with two or more factors under a geomin, oblimin, varimax or target
#' rotation, with standard errors for the rotated loadings and the factor
#' correlations.
#'
#' An exploratory model lets every indicator load on every factor, and the
#' data then determine the loadings only up to a rotation of the factors:
#' many sets of loadings give the same likelihood. The form in which the
#' model is estimated is chosen for computing, not for reading. A rotation
#' picks, among the equivalent sets, the one in which each indicator loads
#' on as few factors as possible, which is the one a researcher interprets.
#'
#' A rotation changes how the same model is written, not the model. The log
#' likelihood, the information criteria, the unique variances, the implied
#' means and covariances, the profiles and the posterior probabilities are
#' those of the unrotated fit, so a rotation gives no evidence for or
#' against the number of factors or profiles.
#'
#' @section The form a model is estimated in:
#' Without `rotation`, the loadings are reported in the form in which they
#' are estimated.
#'
#' - A mixture of factor analysers (the default structure) has factors of
#'   variance one and loadings of zero above the diagonal: the first
#'   indicator loads on the first factor only, the second on the first two,
#'   and so on. Each factor is signed so that its loadings sum to a positive
#'   number.
#' - A model of Clark et al. (2013) has one reference indicator per factor
#'   and estimated factor variances, as in Mplus: with `q` factors,
#'   indicator `j` of the first `q` loads one on factor `j` and zero on the
#'   other factors, and the factors are correlated.
#' - A model with binary, ordinal or count indicators has one of these two
#'   forms: uncorrelated factors of variance one and loadings of zero above
#'   the diagonal with `factor_variances = "equal"`, and one reference
#'   indicator per factor with `"varying"`.
#'
#' In all of them, the order of `vars` decides the form when there are two or more
#' factors. The fit does not depend on that order, but the speed of
#' estimation of a model of Clark et al. does: when the first `q` indicators
#' measure the same factor, the factors are nearly collinear and the
#' algorithm is very slow, and `fmm()` warns. Put an indicator of each
#' factor first.
#'
#' A confirmatory model (`n_factors` a list that names the indicators of
#' each factor) has no rotation, because its loadings of zero already fix
#' the form. [fmm()] describes what a confirmatory model needs to be
#' identified.
#'
#' @section Criteria:
#' `rotation` takes the name of a method, or a list with the `method` and
#' its settings. Each method minimizes a criterion of the rotated loadings
#' `L`, with one row per indicator and one column per factor.
#'
#' - `"geomin"` (oblique by default): the sum over indicators of the
#'   geometric mean of their squared loadings,
#'   `sum_i prod_j (L_ij^2 + epsilon)^(1/q)` (Yates, 1987). It is small
#'   when each indicator has a loading near zero on some factor. It is the
#'   default rotation of Mplus and suits indicators that load on more than
#'   one factor. It has local minima; see the section on the search.
#' - `"oblimin"` (oblique by default): the products of the squared loadings
#'   of each indicator on different factors, so that an indicator loading on
#'   two factors is penalized. With `gamma = 0`, the default, this is
#'   quartimin.
#' - `"varimax"` (orthogonal only): minus the variance of the squared
#'   loadings of each factor (Kaiser, 1958), so that each factor has a few
#'   large loadings and many small ones. Its criterion has no minimum over
#'   oblique rotations, so an oblique varimax is refused.
#' - `"target"` (oblique by default): the squared distance
#'   `sum((L - B)^2)` between the loadings and the specified entries of a
#'   target matrix `B` (Browne, 2001). Choose it when theory says which
#'   loadings should be near zero.
#'
#' An oblique rotation lets the factors correlate and reports their
#' correlations; an orthogonal rotation keeps them uncorrelated. Choose
#' oblique unless there is a reason to hold the factors uncorrelated: when
#' the factors do correlate, an orthogonal rotation spreads that correlation
#' over the loadings.
#'
#' @section Settings:
#' All settings are optional, except `target` for a target rotation.
#'
#' - `orthogonal`: `TRUE` for uncorrelated factors, `FALSE` for correlated
#'   ones (the default of every method but varimax).
#' - `epsilon`, for geomin: a small constant that keeps the criterion
#'   smooth at a loading of zero. The default is that of Mplus and Latent
#'   GOLD: 0.0001 with two factors, 0.001 with three and 0.01 with four or
#'   more.
#' - `gamma`, for oblimin: default 0 (quartimin). With `gamma` at or below
#'   zero the criterion has a minimum for every loading matrix. With a
#'   positive `gamma` an oblique rotation may have none (Jennrich, 1979):
#'   the factors are driven toward a correlation of one, and the rotation
#'   is reported as not converged.
#' - `target`: a matrix with one row per indicator (in the order of `vars`,
#'   or named by them) and one column per factor. Give the value a loading
#'   should be close to, usually 0, and `NA` where it is free. An oblique
#'   rotation of `q` factors needs at least `q (q - 1)` specified loadings
#'   and an orthogonal one `q (q - 1) / 2`. The target is on the scale that
#'   `standardize` sets.
#' - `standardize`: how each row of loadings is scaled while the criterion
#'   is minimized, so that an indicator with a large variance does not
#'   dominate it. The loadings are reported in the units of the indicators
#'   whichever is chosen.
#'     - `"correlation"` (default): each row is divided by the standard
#'       deviation the model gives the indicator, so that the criterion
#'       reads standardized loadings. This is `ROWSTANDARDIZATION =
#'       CORRELATION` in Mplus. When the loadings are equal across profiles
#'       and the unique variances are not, the mean of the profiles' unique
#'       variances is used.
#'     - `"kaiser"`: each row is divided by the square root of its
#'       communality, so that every indicator has the same weight (Kaiser's
#'       normalization, the default of [stats::varimax()]).
#'     - `"none"`: the loadings as they are. This is `ROWSTANDARDIZATION =
#'       COVARIANCE` in Mplus and what Latent GOLD rotates.
#' - `reference`: the number of the profile whose rotated factors have
#'   variance one (default 1), for a model with loadings equal across
#'   profiles and `factor_variances = "varying"`. The section on factor
#'   means, factor variances and covariates explains it. It is refused for a
#'   model in which the factors of every profile have variance one.
#' - `n_starts` (default 30, as in Mplus), `max_iter` (default 10000), `tol`
#'   (default `1e-5`) and `seed` (default the `seed` of the fit): the number
#'   of starting rotations, the largest number of iterations from each, the
#'   convergence tolerance and the seed of the random starts. The section
#'   on the search describes them.
#'
#' @section Order and sign of the factors:
#' A criterion does not say which factor is first or which direction is
#' positive, so two rules do:
#'
#' - each factor is signed so that its loadings sum to a positive number;
#' - the factors are ordered by the position of the indicators that load on
#'   them, so that the factor of the first indicators in `vars` comes first.
#'   The position of a factor is the mean position of the indicators,
#'   weighted by their squared loadings.
#'
#' Both rules read the loadings on the scale that `standardize` sets, so
#' the unit of an indicator decides neither. Near a tie (a sum of loadings
#' close to zero, or two factors at the same position) a small change of
#' the data can change the sign or the order; this changes the labels of
#' the factors, not the solution.
#'
#' A target rotation keeps the factors in the order of the target's
#' columns, and the target signs every factor that has a nonzero entry. A
#' factor whose specified targets are all zero is signed by the rule above.
#'
#' Loadings that vary across profiles are rotated profile by profile, so
#' "factor 1" of one profile is matched with "factor 1" of another only by
#' these two rules, not by a joint criterion. Loadings equal across profiles
#' are rotated once. A rotation stays with its profile when [align_labels()]
#' reorders the profiles.
#'
#' @section Factor means, factor variances and covariates:
#' A rotation is defined for factors of variance one. A model of Clark et
#' al. is estimated with free factor variances, so the rotation also has to
#' say in which profile the factors have variance one.
#'
#' - Loadings that vary across profiles (FMM-4, and `TYPE = MIXTURE EFA`
#'   in Mplus, which is `loadings = "varying", variance_model = "varying"`
#'   here): each profile's loadings are rotated on their own, and the
#'   rotated factors of every profile have variance one.
#' - Loadings equal across profiles with `factor_variances = "equal"`
#'   (FMM-2E): one rotation. The rotated factors have variance one and the
#'   same correlations in every profile, and the profiles differ in their
#'   factor means (table `"factor_means"`).
#' - Loadings equal across profiles with `factor_variances = "varying"`
#'   (FMM-2 and FMM-3): one rotation, on the scale of the reference profile
#'   (`reference`, default the first), whose rotated factors have variance
#'   one. The factor variances and covariances of the other profiles are
#'   estimates (table `"factor_covariances"`), so a factor variance of 1.5
#'   in the second profile means half as much variance again as in the
#'   reference profile. This is the rule of the multiple-group exploratory
#'   structural equation model of Mplus, whose first group is the reference
#'   (Asparouhov & Muthen, 2009). Mplus rotates the loadings of that model
#'   as they are, which is `standardize = "none"` here. Latent GOLD rotates
#'   this model by another criterion (De Roover & Vermunt, 2019), and its
#'   rotated loadings differ from these in the second decimal.
#'
#' With `factor_regressions`, the regressions reported are those of the
#' rotated factors on the covariates (table `"factor_regressions"`). The
#' variance of one is then the residual variance of a factor given the
#' covariates, and `"factor_correlations"` holds the residual correlations
#' (in Mplus, `f1-f2 BY y1-y6 (*1); f1-f2 ON x1 x2;`). A rotation mixes
#' the factors, so every factor has to be regressed on the same covariates;
#' a model that regresses the factors on different covariates, or one
#' factor on another, is not rotated. `direct_effects` and
#' `profile_covariates` do not depend on the rotation.
#'
#' In these models `"correlation"` scales each row by the standard deviation
#' the model gives the indicator in the reference profile, given the
#' covariates.
#'
#' @section Binary, ordinal and count indicators:
#' An exploratory model with `categorical`, `ordinal` or `count` indicators
#' and two or more factors ([fmm-categorical]) is rotated like a model of
#' continuous indicators, with the same criteria and settings. The rotation
#' changes the loadings, the factor means and the factor covariances
#' together, so the probability of every response in every profile stays
#' the same, and with it the log likelihood and the posterior probabilities.
#' Loadings that vary across profiles are rotated profile by profile, and
#' loadings equal across profiles once; with `factor_variances = "varying"`
#' the rotated factors have variance one in the profile that `reference`
#' names, as the section on factor means, factor variances and covariates
#' explains.
#'
#' These indicators have no unique variance, so `standardize =
#' "correlation"` scales each row by the standard deviation of the latent
#' response behind the indicator. For a binary or ordinal indicator the
#' variance of that response is the variance the factors give its linear
#' predictor plus `pi^2 / 3`, the variance of the logistic distribution. A
#' count has no such residual, and its variance is the one the factors give
#' the log of its mean.
#' This is the row standardization of Mplus in `TYPE = MIXTURE EFA` with
#' categorical or count indicators.
#'
#' The table `"loadings"` holds the rotated loadings on the scale of the
#' model, which is the logit of a response or the log of a count's mean.
#' The table `"standardized"` holds the same loadings divided by the
#' standard deviation of the latent response, which are the loadings Mplus
#' prints for these models. It also holds the factor means divided by the standard
#' deviations of the factors, and the factor correlations. The factor scores
#' are those of the rotated factors.
#'
#' @section Complex samples:
#' With `strata`, `fpc`, `subpopulation` or `replicate_weights`, the
#' rotated loadings are those of the fit, which the design does not change
#' beyond its `weights`. Their standard errors are design-based: the delta
#' method of the next section starts from the design-based covariance of
#' the model's parameters, which is the sandwich of the design or, with
#' replicate weights, the spread of the replicate refits. This corresponds
#' to `TYPE = COMPLEX` with an exploratory model in Mplus.
#'
#' @section Standard errors:
#' The rotated loadings and factor correlations are functions of the
#' parameters the model is estimated in, so their standard errors follow
#' from the covariance of those parameters by the delta method (Jennrich,
#' 1973; Asparouhov & Muthen, 2009). The covariance is the one `vcov_type`
#' names: `"observed"`, or `"robust"`, which corresponds to the MLR
#' estimator of Mplus. In a model of Clark et al. or with covariates, the
#' rotated factor means, factor variances and covariances, and regressions
#' have standard errors in the same way.
#'
#' Some values have no standard error, test or interval, because they are
#' not estimates:
#'
#' - a value the rotation sets, such as a factor variance of one, the
#'   factor means of zero in the reference profile, or a loading that a
#'   target fixes exactly;
#' - the correlations of an orthogonal rotation, which are zero;
#' - every rotated value, when the rotation did not converge or is not
#'   identified (see the section on the search).
#'
#' The delta method assumes that the rotated values change smoothly with
#' the data. The geomin criterion has a kink where a loading is zero, so a
#' loading that is exactly zero in the population is estimated with a bias
#' that shrinks slowly as the sample grows, and its interval covers less
#' often than its level. In simulations of one profile with 300 to 1000
#' rows, such loadings were biased by 0.01 to 0.02 and their 95 percent
#' intervals covered 72 to 85 percent of the time, and the factor
#' correlation was biased by 0.02 to 0.05. The other loadings and the
#' regressions covered 93 to 96 percent, and under oblimin, whose criterion
#' is smooth, the loadings of zero did too. Mplus computes the same standard
#' errors, so this is a property of geomin and not of the program: read a
#' geomin interval of a loading near zero as approximate.
#'
#' Two differences from other programs are known. With
#' `standardize = "kaiser"` and an oblique rotation, the standard errors
#' differ in the third or fourth decimal from those of Mplus and lavaan,
#' which scale the rows by the length of the rotated loadings instead of the
#' communalities when they differentiate the criterion. The default
#' standard errors of Latent GOLD come from the expected information, and
#' differ from these by a few percent.
#'
#' @section The search:
#' The criterion is minimized by the gradient projection algorithm
#' (Jennrich, 2002; Bernaards & Jennrich, 2005) from `n_starts` starting
#' rotations: the form the model is estimated in, and random rotations
#' drawn with `seed`. The random-number stream of the session is restored
#' afterwards. `tol` is the largest gradient at which a start counts as
#' converged; it means the same whatever the units of the indicators.
#'
#' A criterion can have several local minima, and geomin often does, so the
#' solution reported is the lowest minimum found. The table `"rotation"`
#' shows how far to trust it:
#'
#' - `n_converged`: how many starts reached a minimum;
#' - `n_best`: how many of them reached the lowest one. When few do, raise
#'   `n_starts`, since a lower minimum may still be missed;
#' - `n_minima`: how many different minima were found. More than one means
#'   that the data support more than one simple pattern of loadings, and
#'   the others may deserve a look with a target rotation;
#' - `n_solutions`: how many rotations that differ by more than the order
#'   and the signs of the factors reach the lowest minimum.
#'
#' `fmm()` warns in two situations, and in both the rotated values are
#' reported without standard errors.
#'
#' - The rotation did not converge: no minimum was reached within
#'   `max_iter` iterations, or the criterion has no minimum (as oblimin
#'   with a positive `gamma` may not). Raise `max_iter` or `n_starts`, or
#'   choose another criterion.
#' - The rotation is not identified: the criterion is flat in some
#'   direction at its minimum, or several rotations reach the same minimum
#'   (`n_solutions` above one), as under a target that leaves two
#'   orientations equally close. The criterion then does not choose between
#'   them, and the one reported is only the first in a fixed order. Specify
#'   more loadings in the target, or choose another criterion.
#'
#' @section What a rotated fit reports:
#' [get_results()] gives these tables for a rotated fit.
#'
#' - `"loadings"`: the rotated loadings, one row per profile, indicator and
#'   factor (`profile`, `indicator`, `factor`, `loading`, `standard_error`,
#'   `boundary`),
#'   in the units of the indicators.
#' - `"factor_correlations"`: one row per profile and pair of factors
#'   (`profile`, `factor`, `with`, `correlation`, `standard_error`).
#' - `"rotation"`: one row per profile; profiles that share one rotation
#'   repeat it. `rotation`, `type` and `standardize`
#'   repeat the request, `criterion` is the value at the minimum,
#'   `converged` says that a minimum was reached and `identified` that it is
#'   the only rotation at that minimum; `iterations`, `n_starts`,
#'   `n_converged`, `n_best`, `n_minima` and `n_solutions` describe the
#'   search.
#' - `"standardized"`, `"factor_scores"` and `"class_factor_scores"`: as
#'   without a rotation, for the rotated factors. A standardized loading is
#'   the rotated loading times the standard deviation of its rotated factor
#'   in the profile, divided by the standard deviation the model gives the
#'   indicator. The factor's standard deviation is one in a mixture of
#'   factor analysers and in the reference profile; in a model of Clark et
#'   al. or with covariates it is the profile's own.
#' - `"factor_means"`, `"factor_covariances"`, `"factor_regressions"` and
#'   the factors' rows of `"r_squared"`, for a model of Clark et al. or with
#'   covariates: as without a rotation, for the rotated factors.
#' - For a model with binary, ordinal or count indicators: `"loadings"`,
#'   `"factor_means"` and `"factor_covariances"` with standard errors and
#'   intervals, `"factor_scores"`, and `"standardized"`, which the section
#'   on these indicators describes.
#'
#' [plot()] draws the rotated loadings, with intervals where they have
#' standard errors. [coef()], [vcov()] and [parameter_inference()] keep the
#' parameters the model is estimated in, which a rotation does not change.
#'
#' @section Models that are not rotated:
#' `rotation` needs an exploratory model with two or more factors whose
#' factors have variance. It is refused, with a message that says why, for:
#'
#' - one factor, which has nothing to rotate;
#' - a confirmatory model, whose form is already fixed;
#' - latent class factor analysis (`factor_variances = "zero"`, FMM-1),
#'   whose factors have no variance within a profile to set the scale of a
#'   rotation.
#'
#' In a two-level model (`cluster`) the factors of the person are rotated, and
#' the factor of the cluster, a single factor, is not ([fmm-two-level]).
#'
#' @references
#' Asparouhov, T., & Muthen, B. (2009). Exploratory structural equation
#' modeling. *Structural Equation Modeling, 16*, 397-438.
#'
#' Bernaards, C. A., & Jennrich, R. I. (2005). Gradient projection algorithms
#' and software for arbitrary rotation criteria in factor analysis.
#' *Educational and Psychological Measurement, 65*, 676-696.
#'
#' Browne, M. W. (2001). An overview of analytic rotation in exploratory
#' factor analysis. *Multivariate Behavioral Research, 36*, 111-150.
#'
#' Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An
#' example concerning the structure underlying psychological disorders.
#' *Structural Equation Modeling, 20*, 681-703.
#'
#' De Roover, K., & Vermunt, J. K. (2019). On the exploratory road to
#' unraveling factor loading non-invariance: A new multigroup rotation
#' approach. *Structural Equation Modeling, 26*, 905-923.
#'
#' Jennrich, R. I. (1973). Standard errors for obliquely rotated factor
#' loadings. *Psychometrika, 38*, 593-604.
#'
#' Jennrich, R. I. (1979). Admissible values of gamma in direct oblimin
#' rotation. *Psychometrika, 44*, 173-177.
#'
#' Jennrich, R. I. (2002). A simple general method for oblique rotation.
#' *Psychometrika, 67*, 7-19.
#'
#' Kaiser, H. F. (1958). The varimax criterion for analytic rotation in
#' factor analysis. *Psychometrika, 23*, 187-200.
#'
#' Yates, A. (1987). *Multivariate exploratory data analysis: A perspective
#' on exploratory factor analysis*. State University of New York Press.
#' @seealso [fmm()] to fit the model; [get_results()] for the tables of a
#'   rotated fit; [align_labels()] to reorder the profiles.
#' @examples
#' \donttest{
#' set.seed(1)
#' rows <- 400
#' verbal <- rnorm(rows)
#' spatial <- 0.4 * verbal + rnorm(rows)
#' tests <- data.frame(
#'   reading = 0.8 * verbal + rnorm(rows, sd = 0.6),
#'   writing = 0.7 * verbal + rnorm(rows, sd = 0.6),
#'   spelling = 0.6 * verbal + 0.2 * spatial + rnorm(rows, sd = 0.6),
#'   rotation = 0.8 * spatial + rnorm(rows, sd = 0.6),
#'   folding = 0.7 * spatial + rnorm(rows, sd = 0.6),
#'   mazes = 0.6 * spatial + 0.2 * verbal + rnorm(rows, sd = 0.6))
#' # Exploratory factor analysis (one profile) with a geomin rotation
#' fit <- fmm(tests, names(tests), n_profiles = 1, n_factors = 2,
#'            rotation = "geomin", seed = 1)
#' fit
#' get_results(fit, "loadings")
#' get_results(fit, "factor_correlations")
#' get_results(fit, "rotation")
#'
#' # An orthogonal rotation toward a target of zero loadings
#' zeros <- cbind(c(NA, NA, NA, 0, 0, NA), c(0, 0, NA, NA, NA, NA))
#' aimed <- fmm(tests, names(tests), n_profiles = 1, n_factors = 2, seed = 1,
#'              rotation = list(method = "target", target = zeros,
#'                              orthogonal = TRUE))
#' get_results(aimed, "loadings")
#'
#' # Factors regressed on a covariate: the regressions are those of the
#' # rotated factors
#' tests <- transform(tests, age = rnorm(rows))
#' tests <- transform(tests, reading = reading + 0.3 * age,
#'                    writing = writing + 0.3 * age)
#' explained <- fmm(tests, setdiff(names(tests), "age"), n_profiles = 1,
#'                  n_factors = 2,
#'                  factor_regressions = c("factor_1 ~ age", "factor_2 ~ age"),
#'                  rotation = "geomin", seed = 1)
#' get_results(explained, "factor_regressions")
#' }
#' @name fmm-rotation
#' @aliases fmm_rotation
NULL
