# Confirmatory factor mixtures whose factors have unit variances and are
# correlated.
#
# Within profile k the indicators have covariance Lambda_k R Lambda_k' + Psi_k:
# Lambda_k is free where the pattern of `fmm(n_factors = list(...))` names a
# loading and zero elsewhere, R is one correlation matrix, the same in every
# profile, and Psi_k is one of the six unique-variance structures of
# R/factor-mixture-pgmm.R. This is what a list of two or more factors gives
# under `intercepts = "varying"` and `factor_variances = "equal"`. With equal
# loadings it is the usual confirmatory model (equal loadings, free
# intercepts, one free factor covariance matrix) with the scale of each factor
# set by its variance instead of a reference loading: the same likelihood and
# the same number of parameters. An exploratory model needs no R, because a
# rotation of its loadings takes it up. A list with one factor has no
# correlation, and `factor_variances = "uncorrelated"` fixes R at the
# identity; both are the models of R/factor-mixture.R.
#
# The structure code carries "cor" after the letters: "CCUcor-2(1,2,3|4,5,6)".
# The code without it is the uncorrelated model, as in fits saved before the
# two were told apart.
#
# The M-step is that of the factor analysers with a factor covariance. R has
# no closed-form maximum, so the parameters are expanded (Liu, Rubin & Wu,
# 1998): the factor covariance is maximized as a free matrix Phi, the pooled
# expected second moment of the factors, and Phi = D R D is then carried into
# the loadings as Lambda_k D. The likelihood does not change under that
# rescaling, so every cycle raises it.
#
# Liu, C., Rubin, D. B., & Wu, Y. N. (1998). Parameter expansion to accelerate
# EM: The PX-EM algorithm. Biometrika, 85, 755-770.

#' Does a structure have correlated factors of unit variance?
#' @param structure A structure code, or anything else.
#' @return A single logical.
#' @noRd
.latents_is_correlated_structure <- function(structure) {
  isTRUE(.latents_factor_structure(structure)$correlated)
}

#' Bring a free factor covariance to a correlation matrix
#'
#' The common covariance `Lambda_k Phi Lambda_k'` is bounded in every profile
#' (`.latents_clark_bound()`; raising an eigenvalue adds a positive
#' semidefinite matrix, so a later profile's bound keeps the earlier ones),
#' and the factors' standard deviations move into the loadings.
#' @param loadings A list of d by q loading matrices, one per profile.
#' @param phi A q by q covariance matrix.
#' @param min_variance The variance lower bound.
#' @return A list with `loadings` and `phi`, a correlation matrix.
#' @noRd
.latents_correlated_scale <- function(loadings, phi, min_variance) {
  distinct <- loadings[!duplicated(loadings)]
  phi <- Reduce(function(block, own) .latents_clark_bound(block, own, min_variance),
                distinct, phi)
  spread <- sqrt(diag(phi))
  correlation <- phi / tcrossprod(spread)
  diag(correlation) <- 1
  list(loadings = lapply(loadings, function(block) sweep(block, 2L, spread, "*")),
       phi = (correlation + t(correlation)) / 2)
}

#' Starting values of a correlated confirmatory structure
#'
#' The loadings and unique variances are those of the uncorrelated pattern
#' (`.latents_factor_initial()`), and the correlations the least-squares fit
#' of the common part of the profiles' pooled covariance, shrunk to at most
#' 0.9 in absolute value so that a start is inside the parameter space.
#' @inheritParams .latents_factor_initial
#' @return A state: `loadings` (d by q by k), `uniquenesses` (k by d) and
#'   `phi` (q by q).
#' @noRd
.latents_correlated_initial <- function(blocks, weights, factor, min_variance) {
  state <- .latents_factor_initial(blocks, weights, factor, min_variance)
  d <- nrow(blocks[[1L]])
  q <- factor$n_factors
  shares <- weights / sum(weights)
  pieces <- lapply(seq_along(blocks), function(profile) {
    loadings <- matrix(state$loadings[, , profile], d, q)
    common <- blocks[[profile]] - diag(state$uniquenesses[profile, ], d)
    inverse <- .latents_hold_inverse(crossprod(loadings)) %*% t(loadings)
    inverse %*% common %*% t(inverse)
  })
  phi <- Reduce(`+`, Map(`*`, pieces, shares))
  phi <- .multilpa_bound_covariance((phi + t(phi)) / 2, 0.05)
  correlation <- stats::cov2cor(phi)
  largest <- max(abs(correlation[upper.tri(correlation)]))
  if (largest > 0.9) {
    correlation <- correlation * 0.9 / largest
    diag(correlation) <- 1
  }
  state$phi <- correlation
  state
}

#' The inverse of a cross product, by its eigenvalues above rounding
#' @param block A symmetric positive semidefinite matrix.
#' @return Its inverse, or its generalized inverse when it is singular.
#' @noRd
.latents_hold_inverse <- function(block) {
  decomposition <- eigen(block, symmetric = TRUE)
  kept <- decomposition$values > sqrt(.Machine$double.eps) * max(decomposition$values)
  vectors <- decomposition$vectors[, kept, drop = FALSE]
  vectors %*% (t(vectors) / decomposition$values[kept])
}

#' Maximize a correlated confirmatory structure given the profiles' scatter
#'
#' `.latents_factor_maximize()` with a factor correlation matrix.
#' @inheritParams .latents_factor_maximize
#' @return `.latents_factor_maximize()`'s list with `factor_covariances` (the
#'   correlation matrix, q by q by k) and `factor_variances_one`, `TRUE`.
#' @noRd
.latents_correlated_maximize <- function(scatter, weights, structure, min_variance,
                                         previous = NULL,
                                         steps = .latents_factor_steps()) {
  factor <- .latents_factor_structure(structure)
  stopifnot("`structure` must have correlated factors" = isTRUE(factor$correlated))
  d <- nrow(scatter[[1L]])
  k <- length(weights)
  q <- factor$n_factors
  samples <- lapply(seq_len(k), function(profile) {
    block <- scatter[[profile]] / weights[profile]
    (block + t(block)) / 2
  })
  usable <- !is.null(previous$loadings) && !is.null(previous$factor_covariances) &&
    !is.null(previous$covariances) && identical(dim(previous$loadings), c(d, q, k)) &&
    identical(dim(previous$factor_covariances), c(q, q, k)) &&
    all(is.finite(previous$loadings)) && all(is.finite(previous$factor_covariances))
  state <- if (usable) {
    # An extrapolated correlation matrix (R/acceleration.R) is bounded back
    # into the parameter space.
    scaled <- .latents_correlated_scale(
      lapply(seq_len(k), function(profile) matrix(previous$loadings[, , profile], d, q)),
      matrix(previous$factor_covariances[, , 1L], q, q), min_variance)
    loadings <- array(unlist(scaled$loadings, use.names = FALSE), c(d, q, k))
    list(loadings = loadings, phi = scaled$phi,
         uniquenesses = pmax(.latents_factor_uniquenesses(
           previous$covariances, loadings, array(scaled$phi, c(q, q, k))), min_variance))
  } else {
    .latents_correlated_initial(samples, weights, factor, min_variance)
  }
  # Each cycle starts from the last one's loadings: a fixed-point iteration,
  # which no apply function expresses. Bounded by `steps`.
  for (cycle in seq_len(steps)) {
    state <- .latents_correlated_cycle(state, samples, weights, factor, min_variance)
  }
  covariances <- vapply(seq_len(k), function(profile) {
    block <- matrix(state$loadings[, , profile], d, q)
    sigma <- block %*% state$phi %*% t(block) + diag(state$uniquenesses[profile, ], d)
    (sigma + t(sigma)) / 2
  }, matrix(0, d, d))
  list(covariances = array(covariances, c(d, d, k)), loadings = state$loadings,
       uniquenesses = state$uniquenesses,
       factor_covariances = array(state$phi, c(q, q, k)), factor_variances_one = TRUE)
}

#' One cycle of the M-step with correlated factors
#'
#' With `beta_k = Phi Lambda_k' Sigma_k^-1` and
#' `Theta_k = Phi - beta_k Lambda_k Phi + beta_k S_k beta_k'`, the loadings
#' and unique variances are updated as in `.latents_factor_cycle()`, `Phi` is
#' the average of the `Theta_k` weighted by the profiles' shares, and its
#' scale moves into the loadings (`.latents_correlated_scale()`).
#' @param state From `.latents_correlated_initial()`.
#' @inheritParams .latents_factor_cycle
#' @return The updated state.
#' @noRd
.latents_correlated_cycle <- function(state, samples, weights, factor, min_variance) {
  d <- nrow(samples[[1L]])
  k <- length(samples)
  q <- factor$n_factors
  shares <- weights / sum(weights)
  phi <- state$phi
  pieces <- lapply(seq_len(k), function(profile) {
    loadings <- matrix(state$loadings[, , profile], d, q)
    product <- loadings %*% phi
    sigma <- product %*% t(loadings) + diag(state$uniquenesses[profile, ], d)
    beta <- t(chol2inv(chol((sigma + t(sigma)) / 2)) %*% product)
    cross <- samples[[profile]] %*% t(beta)
    theta <- phi - beta %*% product + beta %*% cross
    list(cross = cross, theta = (theta + t(theta)) / 2)
  })
  new_loadings <- .latents_pattern_loadings(
    lapply(pieces, `[[`, "cross"), lapply(pieces, `[[`, "theta"), weights,
    state$uniquenesses, factor$loadings_shared, .latents_factor_layout(factor, d))
  residual <- matrix(vapply(seq_len(k), function(profile) {
    piece <- pieces[[profile]]
    loadings <- new_loadings[[profile]]
    diag(samples[[profile]]) - 2 * rowSums(loadings * piece$cross) +
      rowSums((loadings %*% piece$theta) * loadings)
  }, numeric(d)), d, k)
  uniquenesses <- if (!.latents_factor_diagonal_model(factor$variance_model)) {
    .latents_factor_unique_update(residual, shares, factor$variance_model,
                                  state$uniquenesses, min_variance)
  } else if (factor$uniqueness_shared) {
    matrix(as.vector(residual %*% shares), k, d, byrow = TRUE)
  } else t(residual)
  pooled <- Reduce(`+`, Map(function(piece, share) share * piece$theta, pieces, shares))
  scaled <- .latents_correlated_scale(new_loadings, pooled, min_variance)
  list(loadings = array(unlist(scaled$loadings, use.names = FALSE), c(d, q, k)),
       uniquenesses = pmax(uniquenesses, min_variance), phi = scaled$phi)
}

#' Give correlated factors their sign
#'
#' A factor of unit variance is identified up to its sign, which is one sign
#' for every profile because the profiles share the factor correlations. The
#' sign that makes the factor's loadings, summed over the indicators and
#' profiles, positive is taken, and the correlations follow.
#' @param fit A fit with a factor-analyser structure.
#' @return The fit; unchanged unless its factors are correlated.
#' @noRd
.latents_correlated_orient <- function(fit) {
  if (!.latents_is_correlated_structure(fit$covariance_structure)) return(fit)
  signs <- ifelse(apply(fit$loadings, 2L, sum) < 0, -1, 1)
  if (all(signs > 0)) return(fit)
  fit$loadings <- sweep(fit$loadings, 2L, signs, "*")
  fit$factor_covariances <- sweep(sweep(fit$factor_covariances, 1L, signs, "*"),
                                  2L, signs, "*")
  fit
}

# ---------------------------------------------------------------------------
# Inference: the chart.
#
# The coordinates are those of the uncorrelated structure (the loadings the
# pattern names, one set or one per profile) with the correlations below the
# diagonal of R between them and the unique variances' coordinates:
#   d Sigma_k / d lambda_ij = E_ij R Lambda' + Lambda R E_ji,
#   d Sigma_k / d r_ij = l_i l_j' + l_j l_i'.

#' Describe the free coordinates of a correlated confirmatory structure
#' @param structure A correlated structure code.
#' @param k,d Profiles and indicators.
#' @return `.latents_factor_chart()`'s list with `form = "correlated"`, the
#'   block `factor_covariances` and its cells, `phi_positions`.
#' @noRd
.latents_correlated_chart <- function(structure, k, d) {
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  map <- function(shared) if (shared) rep(1L, k) else seq_len(k)
  positions <- which(.latents_factor_layout(factor, d)$free, arr.ind = TRUE)
  phi_positions <- which(lower.tri(diag(q)), arr.ind = TRUE)
  loading_rows <- if (factor$loadings_shared) 1L else k
  uniqueness_rows <- if (factor$uniqueness_shared) 1L else k
  design <- .latents_factor_unique_design(factor$variance_model, k, d)
  widths <- c(loadings = loading_rows * nrow(positions),
              factor_covariances = nrow(phi_positions),
              uniquenesses = if (is.null(design)) uniqueness_rows * d else
                length(design$term))
  list(structure = structure, form = "correlated", k = k, d = d, q = q,
       uniqueness_design = design,
       loadings_shared = factor$loadings_shared,
       uniqueness_shared = factor$uniqueness_shared,
       loadings_of = map(factor$loadings_shared),
       uniqueness_of = map(factor$uniqueness_shared),
       loading_rows = loading_rows, uniqueness_rows = uniqueness_rows,
       positions = positions, per_loadings = nrow(positions),
       phi_positions = phi_positions, per_phi = nrow(phi_positions),
       widths = widths,
       offsets = stats::setNames(cumsum(c(0L, widths))[seq_along(widths)], names(widths)),
       width = as.integer(sum(widths)))
}

#' The chart coordinates of a fit's factor correlations
#' @param object A fit with correlated factors.
#' @param chart From `.latents_correlated_chart()`.
#' @param factors The factors' names, escaped for a coordinate label.
#' @return A list with `values`, `names` and `scale`.
#' @noRd
.latents_correlated_encode <- function(object, chart, factors) {
  positions <- chart$phi_positions
  phi <- unname(matrix(object$factor_covariances[, , 1L], chart$q, chart$q))
  list(values = phi[positions],
       names = sprintf("factor_covariance[shared,%s,%s]", factors[positions[, 2L]],
                       factors[positions[, 1L]]),
       scale = rep(1, nrow(positions)))
}

#' Map the coordinates of correlated factors to covariance matrices
#' @param phi The chart coordinates.
#' @param chart From `.latents_correlated_chart()`.
#' @param derivatives Whether to return the Jacobian as well.
#' @return `.latents_factor_chart_map()`'s list, with `parts`: each profile's
#'   `loadings`, `factor_covariances` and `uniquenesses`.
#' @noRd
.latents_correlated_chart_map <- function(phi, chart, derivatives = FALSE) {
  stopifnot("`phi` must carry one value per chart coordinate" =
              is.numeric(phi) && length(phi) == chart$width)
  phi <- unname(phi)
  d <- chart$d
  q <- chart$q
  at <- function(block) chart$offsets[[block]] + seq_len(chart$widths[[block]])
  loading_index <- function(row) (row - 1L) * chart$per_loadings + seq_len(chart$per_loadings)
  unique_index <- function(row) chart$offsets[["uniquenesses"]] + (row - 1L) * d + seq_len(d)
  loadings <- lapply(seq_len(chart$loading_rows), function(row) {
    block <- matrix(0, d, q)
    block[chart$positions] <- phi[loading_index(row)]
    block
  })[chart$loadings_of]
  correlation <- diag(q)
  correlation[chart$phi_positions] <- phi[at("factor_covariances")]
  correlation[chart$phi_positions[, c(2L, 1L), drop = FALSE]] <- phi[at("factor_covariances")]
  design <- chart$uniqueness_design$design
  uniquenesses <- lapply(seq_len(chart$k), function(profile) {
    if (is.null(design)) exp(phi[unique_index(chart$uniqueness_of[profile])]) else
      exp(as.vector(design[[profile]] %*% phi[at("uniquenesses")]))
  })
  sigma <- Map(function(block, unique) {
    block %*% correlation %*% t(block) + diag(unique, d)
  }, loadings, uniquenesses)
  parts <- list(loadings = loadings, factor_covariances = rep(list(correlation), chart$k),
                uniquenesses = uniquenesses)
  if (!derivatives) return(list(sigma = sigma, parts = parts))
  jacobian <- lapply(seq_len(chart$k), function(profile) {
    columns <- matrix(0, d * d, chart$width)
    block <- loadings[[profile]]
    product <- block %*% correlation
    columns[, loading_index(chart$loadings_of[profile])] <- vapply(
      seq_len(chart$per_loadings), function(position) {
        half <- matrix(0, d, d)
        half[chart$positions[position, 1L], ] <- product[, chart$positions[position, 2L]]
        as.vector(half + t(half))
      }, numeric(d * d))
    columns[, at("factor_covariances")] <- vapply(seq_len(chart$per_phi), function(position) {
      half <- outer(block[, chart$phi_positions[position, 1L]],
                    block[, chart$phi_positions[position, 2L]])
      as.vector(half + t(half))
    }, numeric(d * d))
    unique <- uniquenesses[[profile]]
    unit <- function(values) as.vector(diag(values, d))
    if (is.null(design)) {
      columns[, unique_index(chart$uniqueness_of[profile])] <- vapply(
        seq_len(d), function(indicator) unit(unique * (seq_len(d) == indicator)),
        numeric(d * d))
    } else {
      # d Psi_k / d eta_j = diag(psi_k * A_k[, j]).
      columns[, at("uniquenesses")] <- vapply(
        seq_len(chart$widths[["uniquenesses"]]),
        function(coordinate) unit(unique * design[[profile]][, coordinate]), numeric(d * d))
    }
    columns
  })
  list(sigma = sigma, jacobian = jacobian, parts = parts)
}
