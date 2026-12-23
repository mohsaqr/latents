# Mixtures of factor analysers: the covariance structure.
#
# Within profile k the indicators are x | k ~ N(mu_k, Lambda_k Lambda_k' +
# Psi_k), with q factors of variance one and mean zero, Lambda_k a d by q
# matrix of loadings and Psi_k a diagonal matrix of unique variances. The
# loadings are equal across profiles or free in each, and so are the unique
# variances: McNicholas and Murphy's (2008) CCU, CUU, UCU and UUU, in pgmm's
# letters (loadings, unique variances, then U for a diagonal rather than an
# isotropic Psi).
#
# The structure is one more covariance structure of the profile engine, so the
# E-step, the posteriors, the criteria, the starts and the inference are the
# engine's own. It is recorded as pgmm's code and the number of factors, as in
# "CUU-2". The M-step is given each profile's posterior-weighted scatter and
# takes alternating expectation-conditional maximization cycles of Rubin and
# Thayer's (1982) factor-analysis EM, warm-started from the previous
# iteration's loadings (McNicholas & Murphy, 2008): each cycle raises the
# expected complete-data log likelihood, so every EM iteration is a
# generalized EM step.
#
# Ghahramani, Z., & Hinton, G. E. (1997). The EM algorithm for mixtures of
# factor analyzers. Technical Report CRG-TR-96-1, University of Toronto.
# McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
# models. Statistics and Computing, 18, 285-296.
# Rubin, D. B., & Thayer, D. T. (1982). EM algorithms for ML factor analysis.
# Psychometrika, 47, 69-76.

#' Read a factor-analyser structure code
#'
#' @param structure A structure code, such as `"CUU-2"`, or anything else.
#' A mixture of factor analysers is coded by pgmm's three letters and the
#' number of factors (`"CUU-2"`); one of Clark et al.'s (2013) factor mixture
#' models by its number (`1`, `2E`, `2`, `3`, `4`), `R` when the unique
#' variances vary, and the number of factors (`"FMM2-1"`, `"FMM4R-2"`;
#' R/factor-mixture-clark.R).
#'
#' @param structure A structure code, such as `"CUU-2"`, or anything else.
#' @return `NULL` when `structure` is not a factor-analyser code; otherwise a
#'   list with `code` (pgmm's three letters, or `FMM` and the model),
#'   `family` (`"mfa"` or `"clark"`), `loadings_shared`, `uniqueness_shared`,
#'   `n_factors`, `factor_variances` (`"one"` for the mixtures of factor
#'   analysers, else `"zero"`, `"equal"` or `"varying"`),
#'   `intercepts_shared` and `sets` (`NULL`, or the confirmatory pattern of
#'   `.latents_factor_sets()`).
#' @noRd
.latents_factor_structure <- function(structure) {
  if (!is.character(structure) || length(structure) != 1L || is.na(structure) ||
      !grepl("^([CU][CU][CU]|[CU]CUU|[CU]UCU|FMM(1|2E|2|3|4)R?)-[0-9]+(\\([0-9]+(,[0-9]+)*(\\|[0-9]+(,[0-9]+)*)*\\))?$",
             structure)) {
    return(NULL)
  }
  # A confirmatory pattern follows the factor count in parentheses
  # (R/factor-mixture-pattern.R).
  sets <- .latents_factor_sets(structure)
  structure <- sub("\\(.*$", "", structure)
  n_factors <- as.integer(sub("^.*-", "", structure))
  if (!.latents_factor_sets_valid(sets, n_factors)) return(NULL)
  if (!startsWith(structure, "FMM")) {
    code <- sub("-[0-9]+$", "", structure)
    # The letters after the loadings' name the unique variances
    # (R/factor-mixture-pgmm.R); the four diagonal structures keep the fields
    # they had.
    variance_model <- .latents_factor_variance_model(substring(code, 2L))
    return(list(code = code, family = "mfa",
                loadings_shared = startsWith(code, "C"),
                uniqueness_shared = variance_model %in% c("equal", "isotropic"),
                n_factors = n_factors, factor_variances = "one",
                intercepts_shared = FALSE, sets = sets,
                variance_model = variance_model))
  }
  models <- .latents_clark_models()
  row <- models[models$model == sub("^FMM(1|2E|2|3|4)R?-.*$", "\\1", structure), ]
  list(code = sub("-[0-9]+$", "", structure), family = "clark", model = row$model,
       loadings_shared = row$loadings_shared,
       uniqueness_shared = !grepl("R-", structure, fixed = TRUE),
       n_factors = n_factors, factor_variances = row$factor_variances,
       intercepts_shared = row$intercepts_shared, sets = sets)
}

#' Is a structure code a mixture of factor analysers?
#' @param structure A structure code.
#' @return A single logical.
#' @noRd
.latents_is_factor_structure <- function(structure) {
  !is.null(.latents_factor_structure(structure))
}

#' Is a structure code one the profile engine can fit?
#'
#' One of mclust's fourteen codes, or a factor-analyser code.
#' @param structure A structure code.
#' @return A single logical.
#' @noRd
.multilpa_known_structure <- function(structure) {
  length(structure) == 1L && !is.na(structure) &&
    (structure %in% .multilpa_structures() || .latents_is_factor_structure(structure))
}

#' The structure code for a set of `fmm()` arguments
#' @param loadings,variance_model `"equal"` or `"varying"`.
#' @param n_factors The number of factors.
#' @return A single code, such as `"CUU-2"`.
#' @noRd
.latents_factor_code <- function(loadings, variance_model, n_factors) {
  letter <- function(value) if (identical(value, "equal")) "C" else "U"
  sprintf("%s%s-%d", letter(loadings),
          .latents_factor_variance_letters()[[variance_model]], as.integer(n_factors))
}

#' The free loadings of one loading matrix
#'
#' A d by q loading matrix is identified up to an orthogonal rotation of its
#' columns, which has q(q - 1)/2 free parameters.
#' @param d,q Indicators and factors.
#' @return A single integer.
#' @noRd
.latents_factor_free_loadings <- function(d, q) {
  as.integer(d * q - q * (q - 1L) / 2L)
}

#' How many free parameters a factor-analyser covariance structure has
#'
#' McNicholas and Murphy's (2008) count: one or `k` loading matrices of
#' `dq - q(q - 1)/2` free values (the loadings a pattern names, with one),
#' and one or `k` sets of `d` unique variances.
#' @param structure A factor-analyser code.
#' @param k,d Profiles and indicators.
#' @return A single integer.
#' @noRd
.latents_factor_parameters <- function(structure, k, d) {
  factor <- .latents_factor_structure(structure)
  stopifnot("`structure` must be a factor-analyser code" = !is.null(factor))
  if (identical(factor$family, "clark")) return(.latents_clark_parameters(factor, k, d))
  # A pattern frees the loadings it names and leaves no rotation to remove.
  per_matrix <- if (is.null(factor$sets)) .latents_factor_free_loadings(d, factor$n_factors) else
    sum(.latents_factor_layout(factor, d)$free)
  loadings <- per_matrix * if (factor$loadings_shared) 1L else k
  uniquenesses <- .latents_factor_unique_count(factor$variance_model, k, d)
  as.integer(loadings + uniquenesses)
}

#' The unique variances of a set of covariance matrices and loadings
#' @param covariances A d by d by k array.
#' @param loadings A d by q by k array.
#' @param factor_covariances `NULL` for factors of variance one, or a q by q
#'   by k array.
#' @return A k by d matrix.
#' @noRd
.latents_factor_uniquenesses <- function(covariances, loadings,
                                         factor_covariances = NULL) {
  d <- dim(covariances)[1L]
  k <- dim(covariances)[3L]
  q <- dim(loadings)[2L]
  matrix(vapply(seq_len(k), function(profile) {
    block <- matrix(loadings[, , profile], d, q)
    common <- if (is.null(factor_covariances)) block else
      block %*% matrix(factor_covariances[, , profile], q, q)
    diag(matrix(covariances[, , profile], d, d)) - rowSums(common * block)
  }, numeric(d)), k, d, byrow = TRUE)
}

#' Starting loadings and unique variances from covariance matrices
#'
#' The leading `q` principal axes of each matrix, scaled by the square roots
#' of their eigenvalues in excess of the mean of the remaining ones, as in
#' probabilistic principal components (Tipping & Bishop, 1999); the unique
#' variances are what the loadings leave of the diagonal, at least a tenth of
#' it. A shared block starts from the weighted average of the matrices.
#'
#' @param blocks A list of d by d covariance matrices, one per profile.
#' @param weights The effective membership of each profile.
#' @param factor From `.latents_factor_structure()`.
#' @param min_variance The unique-variance lower bound.
#' @return A list with `loadings` (d by q by k) and `uniquenesses` (k by d).
#' @noRd
.latents_factor_initial <- function(blocks, weights, factor, min_variance) {
  d <- nrow(blocks[[1L]])
  k <- length(blocks)
  q <- factor$n_factors
  pooled <- Reduce(`+`, Map(`*`, blocks, weights)) / sum(weights)
  layout <- .latents_factor_layout(factor, d)
  axes <- if (!is.null(layout)) {
    # A pattern starts from each factor's own indicators.
    function(block) .latents_pattern_axes(block, layout, min_variance)
  } else function(block) {
    decomposition <- eigen((block + t(block)) / 2, symmetric = TRUE)
    rest <- if (q < d) mean(decomposition$values[-seq_len(q)]) else 0
    excess <- pmax(decomposition$values[seq_len(q)] - rest,
                   0.01 * decomposition$values[seq_len(q)])
    loadings <- sweep(decomposition$vectors[, seq_len(q), drop = FALSE], 2L,
                      sqrt(excess), "*")
    list(loadings = loadings,
         uniquenesses = pmax(diag(block) - rowSums(loadings^2), 0.1 * diag(block),
                             min_variance))
  }
  shared <- axes(pooled)
  own <- lapply(blocks, axes)
  loadings <- lapply(seq_len(k), function(profile) {
    if (factor$loadings_shared) shared$loadings else own[[profile]]$loadings
  })
  uniquenesses <- lapply(seq_len(k), function(profile) {
    if (factor$uniqueness_shared) shared$uniquenesses else own[[profile]]$uniquenesses
  })
  list(loadings = array(unlist(loadings, use.names = FALSE), c(d, q, k)),
       uniquenesses = matrix(unlist(uniquenesses, use.names = FALSE), k, d,
                             byrow = TRUE))
}

#' Maximize the factor-analyser covariances given the profiles' scatter
#'
#' Alternating expectation-conditional maximization (McNicholas & Murphy,
#' 2008): with `beta_k = Lambda_k' Sigma_k^-1` and
#' `Theta_k = I - beta_k Lambda_k + beta_k S_k beta_k'`, the loadings are
#' `S_k beta_k' Theta_k^-1` (pooled row by row over the profiles when they are
#' shared) and the unique variances `diag(S_k - 2 Lambda_k beta_k S_k +
#' Lambda_k Theta_k Lambda_k')` (averaged over the profiles when shared). Each
#' cycle raises the expected complete-data log likelihood of the factor model,
#' so it raises the M-step objective. The unique variances are held at or
#' above `min_variance`; for each one the bounded conditional maximum is the
#' larger of the unbounded one and the bound.
#'
#' @param scatter A list of per-profile posterior-weighted scatter matrices.
#' @param weights The effective membership of each profile.
#' @param structure A factor-analyser code.
#' @param min_variance The unique-variance lower bound.
#' @param previous `NULL`, or the previous parameter list, whose `loadings`
#'   and `covariances` the cycles start from.
#' @param steps The number of cycles.
#' @return A list with `covariances` (d by d by k), `loadings` (d by q by k)
#'   and `uniquenesses` (k by d).
#' @noRd
.latents_factor_maximize <- function(scatter, weights, structure, min_variance,
                                     previous = NULL,
                                     steps = .latents_factor_steps()) {
  factor <- .latents_factor_structure(structure)
  stopifnot(
    "`structure` must be a factor-analyser code" = !is.null(factor),
    "`scatter` must be one matrix per profile" =
      is.list(scatter) && length(scatter) == length(weights),
    "`steps` must be a positive whole number" = length(steps) == 1L && steps >= 1)
  d <- nrow(scatter[[1L]])
  k <- length(weights)
  q <- factor$n_factors
  n <- sum(weights)
  samples <- lapply(seq_len(k), function(profile) {
    block <- scatter[[profile]] / weights[profile]
    (block + t(block)) / 2
  })
  usable <- !is.null(previous$loadings) &&
    identical(dim(previous$loadings), c(d, q, k)) && !is.null(previous$covariances) &&
    all(is.finite(previous$loadings))
  state <- if (usable) {
    list(loadings = previous$loadings,
         uniquenesses = pmax(.latents_factor_uniquenesses(previous$covariances,
                                                          previous$loadings),
                             min_variance))
  } else {
    .latents_factor_initial(samples, weights, factor, min_variance)
  }
  # Each cycle starts from the last one's loadings: a fixed-point iteration,
  # which no apply function expresses. Bounded by `steps`.
  for (cycle in seq_len(steps)) {
    state <- .latents_factor_cycle(state, samples, weights, factor, min_variance)
  }
  covariances <- vapply(seq_len(k), function(profile) {
    block <- matrix(state$loadings[, , profile], d, q)
    tcrossprod(block) + diag(state$uniquenesses[profile, ], d)
  }, matrix(0, d, d))
  list(covariances = array(covariances, c(d, d, k)), loadings = state$loadings,
       uniquenesses = state$uniquenesses)
}

#' Alternating cycles per EM iteration
#'
#' One cycle is McNicholas and Murphy's (2008) AECM; a few warm-started cycles
#' move further per E-step at little cost, since the E-step over the rows is
#' the expensive part.
#' @return A single positive integer.
#' @noRd
.latents_factor_steps <- function() 5L

#' One alternating cycle of the factor-analyser M-step
#' @param state A list with `loadings` (d by q by k) and `uniquenesses`
#'   (k by d).
#' @param samples The per-profile weighted covariance matrices `S_k`.
#' @param weights The effective membership of each profile.
#' @param factor From `.latents_factor_structure()`.
#' @param min_variance The unique-variance lower bound.
#' @return The updated state.
#' @noRd
.latents_factor_cycle <- function(state, samples, weights, factor, min_variance) {
  d <- nrow(samples[[1L]])
  k <- length(samples)
  q <- factor$n_factors
  shares <- weights / sum(weights)
  identity <- diag(q)
  pieces <- lapply(seq_len(k), function(profile) {
    loadings <- matrix(state$loadings[, , profile], d, q)
    uniquenesses <- state$uniquenesses[profile, ]
    sigma <- tcrossprod(loadings) + diag(uniquenesses, d)
    beta <- t(chol2inv(chol(sigma)) %*% loadings)
    cross <- samples[[profile]] %*% t(beta)
    theta <- identity - beta %*% loadings + beta %*% cross
    list(beta = beta, cross = cross, theta = (theta + t(theta)) / 2,
         uniquenesses = uniquenesses)
  })
  # Without factors there are no loadings, and the unique variances are the
  # diagonal model's.
  layout <- if (q == 0L) NULL else .latents_factor_layout(factor, d)
  new_loadings <- if (q == 0L) {
    rep(list(matrix(0, d, 0L)), k)
  } else if (!is.null(layout)) {
    # A pattern: each row is the conditional maximum in its free loadings,
    # the others held at zero.
    .latents_pattern_loadings(lapply(pieces, `[[`, "cross"),
                              lapply(pieces, `[[`, "theta"), weights,
                              state$uniquenesses, factor$loadings_shared, layout)
  } else if (factor$loadings_shared) {
    # Shared loadings with profile-specific unique variances: each row is a
    # weighted least-squares solve over the profiles (McNicholas & Murphy,
    # 2008, model CUU); with a shared Psi it is the pooled factor analysis.
    rows <- vapply(seq_len(d), function(row) {
      weight <- vapply(pieces, function(piece) 1 / piece$uniquenesses[row],
                       numeric(1)) * weights
      left <- Reduce(`+`, Map(function(piece, w) w * piece$cross[row, ],
                              pieces, weight))
      right <- Reduce(`+`, Map(function(piece, w) w * piece$theta, pieces, weight))
      as.vector(solve(right, left))
    }, numeric(q))
    shared <- matrix(t(rows), d, q)
    rep(list(shared), k)
  } else {
    lapply(pieces, function(piece) piece$cross %*% solve(piece$theta))
  }
  residual <- vapply(seq_len(k), function(profile) {
    piece <- pieces[[profile]]
    loadings <- new_loadings[[profile]]
    diag(samples[[profile]]) - 2 * rowSums(loadings * piece$cross) +
      rowSums((loadings %*% piece$theta) * loadings)
  }, numeric(d))
  residual <- matrix(residual, d, k)
  uniquenesses <- if (!.latents_factor_diagonal_model(factor$variance_model)) {
    # Isotropic, proportional or equal-volume unique variances
    # (R/factor-mixture-pgmm.R).
    .latents_factor_unique_update(residual, shares, factor$variance_model,
                                  state$uniquenesses, min_variance)
  } else if (factor$uniqueness_shared) {
    matrix(as.vector(residual %*% shares), k, d, byrow = TRUE)
  } else t(residual)
  list(loadings = array(unlist(new_loadings, use.names = FALSE), c(d, q, k)),
       uniquenesses = pmax(uniquenesses, min_variance))
}

#' Put starting values inside the factor-analyser family
#'
#' The start's covariance matrices (or variances) are treated as the scatter
#' of profiles weighted by their prevalence, and the M-step is solved from
#' principal-axis loadings, so every EM iteration, the first included, is a
#' step inside the family.
#'
#' @param parameters A starting parameter list.
#' @param structure A factor-analyser code.
#' @param weights The expected membership of each profile.
#' @param min_variance The unique-variance lower bound.
#' @return The parameter list with `covariances`, `variances` and `loadings`.
#' @noRd
.latents_factor_project <- function(parameters, structure, weights, min_variance) {
  if (.latents_is_clark_structure(structure)) {
    return(.latents_clark_project(parameters, structure, weights, min_variance))
  }
  variances <- parameters$variances
  d <- ncol(variances)
  blocks <- lapply(seq_along(weights), function(profile) {
    block <- if (is.null(parameters$covariances)) {
      diag(variances[profile, ], d)
    } else matrix(parameters$covariances[, , profile], d, d)
    block * weights[profile]
  })
  previous <- if (is.null(parameters$loadings) || is.null(parameters$covariances)) {
    NULL
  } else parameters
  solved <- .latents_factor_maximize(blocks, weights, structure, min_variance,
                                     previous = previous, steps = 50L)
  parameters$covariances <- solved$covariances
  parameters$loadings <- solved$loadings
  parameters$variances <- t(vapply(seq_along(weights), function(profile) {
    diag(matrix(solved$covariances[, , profile], d, d))
  }, numeric(d)))
  parameters$variances <- matrix(parameters$variances, length(weights), d)
  parameters
}

#' Rotate a loading matrix to its canonical form
#'
#' Loadings are identified up to an orthogonal rotation. The canonical form
#' has zeros above the diagonal (indicator 1 loads on factor 1 only, indicator
#' 2 on factors 1 and 2, and so on), found from the QR decomposition of the
#' transposed first `q` rows, and each factor's sign makes its loadings sum
#' to a positive number. The decomposition is unpivoted (`tol = 0`): LINPACK
#' moves a column it finds nearly dependent to the end, which would put the
#' zeros elsewhere and, once they are written as exact zeros, change
#' `Lambda Lambda'`.
#'
#' @param loadings A d by q matrix.
#' @return The rotated d by q matrix, with exact zeros above the diagonal.
#' @noRd
.latents_factor_canonical <- function(loadings) {
  q <- ncol(loadings)
  rotated <- if (q == 1L) loadings else {
    decomposition <- qr(t(loadings[seq_len(q), , drop = FALSE]), tol = 0)
    stopifnot("the canonical rotation must not pivot" =
                identical(decomposition$pivot, seq_len(q)))
    loadings %*% qr.Q(decomposition)
  }
  stopifnot("the canonical rotation must keep Lambda Lambda'" = isTRUE(all.equal(
    tcrossprod(rotated - rotated * upper.tri(rotated)), tcrossprod(loadings),
    tolerance = sqrt(.Machine$double.eps))))
  rotated[upper.tri(rotated)] <- 0
  signs <- ifelse(colSums(rotated) < 0, -1, 1)
  sweep(rotated, 2L, signs, "*")
}

#' A fit's loadings in canonical form, one matrix per profile
#' @param object A fitted model with a factor-analyser structure.
#' @return A list of d by q matrices.
#' @noRd
.latents_factor_loadings <- function(object) {
  loadings <- object$loadings
  d <- dim(loadings)[1L]
  q <- dim(loadings)[2L]
  # Clark's models are identified by their reference indicators already; a
  # pattern leaves only each factor's sign, which makes its loadings sum to a
  # positive number.
  factor <- .latents_factor_structure(object$covariance_structure)
  clark <- identical(factor$family, "clark")
  lapply(seq_len(dim(loadings)[3L]), function(profile) {
    block <- unname(matrix(loadings[, , profile], d, q))
    if (clark) block else if (!is.null(factor$sets)) {
      sweep(block, 2L, ifelse(colSums(block) < 0, -1, 1), "*")
    } else .latents_factor_canonical(block)
  })
}

# ---------------------------------------------------------------------------
# Inference: the chart.
#
# The free coordinates of a factor-analyser structure are the loadings in
# canonical form below and on the diagonal (the entries above it are the
# rotation, held at zero) and the log unique variances, one set per profile
# or one shared. Sigma_k = Lambda_k Lambda_k' + diag(exp(eta_k)), so
# d Sigma_k / d lambda_ij = E_ij Lambda_k' + Lambda_k E_ji and
# d Sigma_k / d eta_ki = exp(eta_ki) e_i e_i'. The chart is global: it needs no
# anchor, and it has one coordinate per parameter the structure counts.

#' Describe the free coordinates of a factor-analyser structure
#' @param structure A factor-analyser code.
#' @param k,d Profiles and indicators.
#' @return A chart list, `form = "factor"`, in the shape `.multilpa_chart()`
#'   returns.
#' @noRd
.latents_factor_chart <- function(structure, k, d) {
  if (.latents_is_clark_structure(structure)) return(.latents_clark_chart(structure, k, d))
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  map <- function(shared) if (shared) rep(1L, k) else seq_len(k)
  # Without a pattern, the canonical form's loadings on and below the
  # diagonal; with one, the loadings it names.
  free <- if (is.null(factor$sets)) lower.tri(matrix(0, d, q), diag = TRUE) else
    .latents_factor_layout(factor, d)$free
  positions <- which(free, arr.ind = TRUE)
  loading_rows <- if (factor$loadings_shared) 1L else k
  uniqueness_rows <- if (factor$uniqueness_shared) 1L else k
  # NULL for the four diagonal structures, whose coordinates are the log
  # unique variances themselves; otherwise log Psi_k = design_k %*% eta
  # (R/factor-mixture-pgmm.R).
  design <- .latents_factor_unique_design(factor$variance_model, k, d)
  widths <- c(loadings = loading_rows * nrow(positions),
              uniquenesses = if (is.null(design)) uniqueness_rows * d else
                length(design$term))
  list(structure = structure, form = "factor", k = k, d = d, q = q,
       uniqueness_design = design,
       loadings_shared = factor$loadings_shared,
       uniqueness_shared = factor$uniqueness_shared,
       loadings_of = map(factor$loadings_shared),
       uniqueness_of = map(factor$uniqueness_shared),
       loading_rows = loading_rows, uniqueness_rows = uniqueness_rows,
       positions = positions, per_loadings = nrow(positions),
       widths = widths,
       offsets = stats::setNames(c(0L, widths[["loadings"]]), names(widths)),
       width = as.integer(sum(widths)))
}

#' Encode a fit's factor-analyser covariances in their chart
#' @param object A fitted model with a factor-analyser structure.
#' @return A list with `values`, `scale`, `chart` and `anchor` (`NULL`), as
#'   `.multilpa_chart_encode()` returns.
#' @noRd
.latents_factor_chart_encode <- function(object) {
  if (.latents_is_clark_structure(object$covariance_structure)) {
    return(.latents_clark_chart_encode(object))
  }
  continuous <- .latents_parameter_component(.multilpa_continuous_names(object))
  k <- object$n_profiles
  d <- length(continuous)
  chart <- .latents_factor_chart(object$covariance_structure, k, d)
  factors <- .latents_parameter_component(.latents_factor_names(chart$q))
  loadings <- .latents_factor_loadings(object)
  covariances <- array(unlist(.multilpa_fitted_blocks(object), use.names = FALSE),
                       c(d, d, k))
  uniquenesses <- .latents_factor_uniquenesses(
    covariances, array(unlist(loadings, use.names = FALSE), c(d, chart$q, k)))
  label <- function(shared, row) if (shared) "shared" else as.character(row)
  positions <- chart$positions
  loading_part <- lapply(seq_len(chart$loading_rows), function(row) {
    list(values = loadings[[row]][positions],
         names = sprintf("loading[%s,%s,%s]", label(chart$loadings_shared, row),
                         continuous[positions[, 1L]], factors[positions[, 2L]]),
         scale = sqrt(diag(covariances[, , row]))[positions[, 1L]])
  })
  uniqueness_part <- if (!is.null(chart$uniqueness_design)) {
    list(.latents_factor_unique_encode(uniquenesses, chart$uniqueness_design, continuous))
  } else lapply(seq_len(chart$uniqueness_rows), function(row) {
    list(values = log(uniquenesses[row, ]),
         names = sprintf("log_uniqueness[%s,%s]", label(chart$uniqueness_shared, row),
                         continuous),
         scale = rep(1, d))
  })
  parts <- c(loading_part, uniqueness_part)
  values <- unlist(lapply(parts, `[[`, "values"), use.names = FALSE)
  names(values) <- unlist(lapply(parts, `[[`, "names"), use.names = FALSE)
  stopifnot("the chart must have one coordinate per structure parameter" =
              length(values) == chart$width &&
              chart$width == .latents_factor_parameters(chart$structure, k, d))
  list(values = values, scale = unlist(lapply(parts, `[[`, "scale"), use.names = FALSE),
       chart = chart, anchor = NULL)
}

#' Map factor-analyser chart coordinates to covariance matrices
#' @param phi The chart coordinates.
#' @param chart From `.latents_factor_chart()`.
#' @param derivatives Whether to return the Jacobian as well.
#' @return A list with `sigma` and, when asked, `jacobian`, as
#'   `.multilpa_chart_map()` returns.
#' @noRd
.latents_factor_chart_map <- function(phi, chart, derivatives = FALSE) {
  stopifnot("`phi` must carry one value per chart coordinate" =
              is.numeric(phi) && length(phi) == chart$width)
  phi <- unname(phi)
  d <- chart$d
  q <- chart$q
  if (!is.null(chart$uniqueness_design)) {
    return(.latents_factor_design_map(phi, chart, derivatives))
  }
  positions <- chart$positions
  loading_index <- function(row) (row - 1L) * chart$per_loadings + seq_len(chart$per_loadings)
  uniqueness_index <- function(row) chart$offsets[["uniquenesses"]] + (row - 1L) * d + seq_len(d)
  loading_matrix <- function(row) {
    block <- matrix(0, d, q)
    block[positions] <- phi[loading_index(row)]
    block
  }
  loadings <- lapply(seq_len(chart$loading_rows), loading_matrix)
  uniquenesses <- lapply(seq_len(chart$uniqueness_rows), function(row) {
    exp(phi[uniqueness_index(row)])
  })
  sigma <- lapply(seq_len(chart$k), function(profile) {
    tcrossprod(loadings[[chart$loadings_of[profile]]]) +
      diag(uniquenesses[[chart$uniqueness_of[profile]]], d)
  })
  if (!derivatives) return(list(sigma = sigma))
  jacobian <- lapply(seq_len(chart$k), function(profile) {
    columns <- matrix(0, d * d, chart$width)
    row <- chart$loadings_of[profile]
    block <- loadings[[row]]
    columns[, loading_index(row)] <- vapply(seq_len(nrow(positions)), function(position) {
      change <- matrix(0, d, q)
      change[positions[position, 1L], positions[position, 2L]] <- 1
      half <- change %*% t(block)
      as.vector(half + t(half))
    }, numeric(d * d))
    unique_row <- chart$uniqueness_of[profile]
    values <- uniquenesses[[unique_row]]
    columns[, uniqueness_index(unique_row)] <- vapply(seq_len(d), function(indicator) {
      change <- matrix(0, d, d)
      change[indicator, indicator] <- values[indicator]
      as.vector(change)
    }, numeric(d * d))
    columns
  })
  list(sigma = sigma, jacobian = jacobian)
}

#' The names of q factors
#' @param q The number of factors.
#' @return A character vector, `"factor_1"`, `"factor_2"`, ...
#' @noRd
.latents_factor_names <- function(q) paste0("factor_", seq_len(q))

# ---------------------------------------------------------------------------
# The verb.

#' Fit a factor mixture model, a latent profile model whose indicators share
#' common factors within each profile
#'
#' @description
#' `fmm()` fits a factor mixture model for continuous indicators: a latent
#' profile model in which, within each profile, the indicators are explained
#' by a small number of common factors and their own unique variances. Each
#' profile has its own indicator means; the factor loadings and the unique
#' variances are either equal across the profiles or free in each, the four
#' mixtures of factor analysers of McNicholas and Murphy (2008). The fitted
#' model gives profile means, proportions and posterior membership, the
#' loadings and unique variances, and the covariance they imply in every
#' profile. With `intercepts = "equal"` the profiles share their intercepts
#' and differ in their factor means, and `factor_variances` sets the factor
#' variances to zero, equal or varying across profiles: the factor mixture
#' models (Lubke & Muthen, 2005) FMM-1 to FMM-4 of Clark et al. (2013), and
#' FMM-2E, their FMM-2 with factor covariances equal across profiles.
#'
#' Within profile `k` the indicators are normal with mean `mu_k` and covariance
#' `Lambda_k Lambda_k' + Psi_k`, with `n_factors` factors of mean zero and
#' variance one, `Lambda_k` the loadings and `Psi_k` the diagonal matrix of
#' unique variances. With no factors this is the latent profile model of
#' [lpa()] with a diagonal covariance; with one profile it is the maximum
#' likelihood factor analysis of [stats::factanal()]. In the models of Clark
#' et al. the factors have mean `alpha_k` and covariance `Phi_k`, so that
#' `mu_k = nu_k + Lambda_k alpha_k` and the covariance is
#' `Lambda_k Phi_k Lambda_k' + Psi_k`, with `nu_k` the intercepts.
#'
#' With `categorical`, `ordinal` or `count` indicators, `fmm()` fits the same
#' family for categorical responses, with one factor integrated out
#' numerically: mixture IRT, the mixed Rasch model and the random-effect
#' latent class model (see *Categorical indicators*).
#'
#' `profile_covariates`, `factor_regressions` and `direct_effects` add
#' membership covariates, regressions of the factors (MIMIC and structural
#' equation mixtures) and direct effects on indicators (see *Covariates and
#' structural regressions*).
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns: numeric, or categorical ones
#'   named in `categorical`, `ordinal` or `count`. A list of character
#'   vectors of one length, one per block, gives repeated blocks of binary
#'   items (the same items on several occasions or by several raters) and a
#'   second-level random effect: see [fmm-categorical].
#' @param n_profiles Number of profiles; a positive integer.
#' @param n_factors Number of factors within each profile; a positive integer
#'   below the number of indicators small enough for the factor model to be
#'   identified (the Ledermann bound, `(d - q)^2 >= d + q` for `d` indicators
#'   and `q` factors; latent class factor analysis, FMM-1, is identified by
#'   the differences between the profile means instead, and needs more
#'   profiles than factors). Or a confirmatory model: a list with one element per
#'   factor, the names of its indicators, named by the factor
#'   (`list(cognition = c("a", "b", "c"), motivation = c("d", "e", "f"))`);
#'   an indicator may load on more than one factor. See *Rotation*.
#' @param loadings `"equal"` (default), the same loadings in every profile, or
#'   `"varying"`, each profile its own. With categorical indicators also
#'   `"rasch"`: every loading one, a Rasch model in each profile.
#' @param variance_model `"equal"` (default), the same unique variances in
#'   every profile, or `"varying"`, each profile its own. For a mixture of
#'   factor analysers of continuous indicators (`intercepts = "varying"`,
#'   `factor_variances = "equal"`) also the other unique-variance structures
#'   of the parsimonious Gaussian mixture family (McNicholas & Murphy, 2008,
#'   2010): `"isotropic"`, one unique variance for every indicator and
#'   profile; `"isotropic_varying"`, one for every indicator of a profile;
#'   `"proportional"`, each profile's unique variances a multiple of a common
#'   set; and `"equal_volume"`, each profile its own unique variances with
#'   the same product in every profile. With `loadings`, these are pgmm's
#'   twelve structures (`"equal"` loadings: CCU, CUU, CCC, CUC, CCUU, CUCU;
#'   `"varying"`: UCU, UUU, UCC, UUC, UCUU, UUCU).
#' @param intercepts `"varying"` (default), each profile its own indicator
#'   means and factor means of zero, or `"equal"`, the same intercepts in
#'   every profile and the profiles' factor means free, the first profile's
#'   zero. Equal intercepts need equal loadings.
#' @param factor_variances `"equal"` (default), `"varying"` or `"zero"`: the
#'   factor variances and covariances are the same in every profile, free in
#'   each, or zero (latent class factor analysis, which needs
#'   `intercepts = "equal"`). See *Models*.
#' @param ... Fitting controls shared with [lpa()] and documented in
#'   [multilpa()]: `n_starts` (default 30), `seed`, `max_iter`, `tol`,
#'   `min_variance` (the lower bound on every unique and factor variance),
#'   `missing`, `weights`, `search` (default `"emEM"`), `n_screen`,
#'   `screen_iter`, `select_start` (default `"converged"`), `boundary`
#'   (default `"exclude"`), `acceleration` and `cores`. Other arguments are
#'   refused. The reported start is the best among the converged starts with
#'   no variance at its bound: with variances that differ across profiles the
#'   likelihood is unbounded at degenerate solutions (a profile of a few
#'   rows), which random starts reach and which are not estimates. Factor
#'   mixture likelihoods have many local maxima; the default search found the
#'   best regular maximum in most but not all comparisons with Latent GOLD, so
#'   refit a model that will be reported with `n_starts = 100` and check that
#'   the best log likelihood is replicated (`get_results(fit, "starts")`).
#'   With categorical indicators the controls are those *Categorical
#'   indicators* lists.
#' @param categorical,ordinal,count Indicators that are binary (two
#'   categories, any type), ordinal (an ordered factor or whole numbers) or
#'   counts. Giving any of them fits a factor mixture model of categorical
#'   indicators, and every indicator must then be in one of them.
#' @param profile_covariates Names of complete numeric columns that predict
#'   profile membership by a multinomial logit estimated jointly with the
#'   factor mixture (Mplus's `c ON x`), the last profile the reference, as in
#'   [lpa()]. For continuous indicators.
#' @param factor_regressions Regressions of the factors, each term written
#'   `"factor ~ predictor + predictor"`. A predictor is a complete numeric
#'   column of `data` (a MIMIC model, Mplus's `f ON x`) or another factor (a
#'   structural equation mixture, `f2 ON f1`). A character vector gives
#'   effects equal across profiles; a list named by the terms, with values
#'   `"equal"` or `"varying"`, frees the `"varying"` ones in each profile
#'   (`list("f2 ~ f1" = "varying")`). Factors have the names given in
#'   `n_factors`, or `factor_1`, `factor_2`, ... for a count.
#' @param direct_effects Direct effects of covariates on indicators, each
#'   term `"indicator ~ covariate"` (Mplus's `y ON x`), equal across profiles
#'   or, in a list, `"varying"`, as `factor_regressions`.
#' @param rotation The rotation of an exploratory solution with two or more
#'   factors: `"none"` (default, the form the model is estimated in),
#'   `"geomin"`, `"oblimin"`, `"varimax"` or `"target"`, or a list of `method`
#'   and its settings. The loadings are then reported rotated, with
#'   delta-method standard errors, and the fit has the tables
#'   `"factor_correlations"` and `"rotation"`. See [fmm-rotation].
#' @param cluster `NULL` (default), or the column of `data` naming the cluster
#'   of every person, for a two-level factor mixture: see [fmm-two-level].
#' @param n_group_classes With `cluster`, the number of classes of clusters;
#'   1 (default) gives the clusters a continuous factor instead.
#' @param strata,fpc,subpopulation A complex sampling design, as in [multilpa()]: `strata` names the column of each unit's stratum, `fpc` the column of each stratum's finite population correction (sampling fractions when all are at most 1, else population sizes, as `survey::svydesign()` reads them) and `subpopulation` the column marking the rows of the analysed subpopulation (`TRUE` or 1); the model is then estimated from those rows while every sampled unit stays in the design (Mplus `TYPE = COMPLEX` with `STRATIFICATION`, `FINITE` and `SUBPOPULATION`). The sampled units are the rows. The estimates are those of the fit without the design; the standard errors are design-based (the sandwich, unit scores centred within strata), the only `vcov_type` being `"robust"`. `cluster` (the two-level model), `rotation` and the bootstrap are refused (`latents_bad_argument`).
#' @param replicate_weights,replicate_scale Replicate weights of a complex sample, as in [multilpa()], which documents `replicate_scale` for each replication method: `replicate_weights` names the columns holding one set of sampling weights per replicate, beside the full-sample `weights`, which is then required. The model is fitted again under each set from the fit's estimates as its one start (with the fit's own starts where that start does not converge), each refit's profiles are matched to the fit's, and the covariance of the estimates is `sum_r scale_r (theta_r - theta) t(theta_r - theta)`, which [vcov()], [confint()] and [parameter_inference()] then report (`vcov_type` `"replicate"`). For continuous indicators, the factor mixture that takes `weights`; `strata` and `fpc` are not given with them (`subpopulation` is), and `categorical`, `ordinal` or `count` indicators, covariates, `cluster` and `rotation` are refused (`latents_bad_argument`). A replicate whose fit does not converge or cannot be matched raises `latents_replicate_failed`; replicates whose posterior class probabilities overlap the fit's by less than 0.85 on average (a label switch or another maximum) are counted in a `latents_replicate_far` warning and stay in the covariance. Mplus does not take replicate weights with a mixture model.
#' @return A fitted model of class `multilpa`, which every verb for an
#'   [lpa()] fit takes. Printing it shows the log likelihood, convergence,
#'   profile sizes and profile means. [get_results()] returns the tables by
#'   name, those of an [lpa()] fit with a full covariance and more:
#'   * `"loadings"`: one row per profile, indicator and factor (`profile`,
#'     `indicator`, `factor`, `loading`, `standard_error`), in the form
#'     *Rotation* describes;
#'   * `"unique_variances"`: one row per profile and indicator (`profile`,
#'     `indicator`, `unique_variance`, `standard_error`);
#'   * for the models of Clark et al. (all but the four mixtures of factor
#'     analysers), `"intercepts"`, one row per profile and indicator
#'     (`profile`, `indicator`, `intercept`, `standard_error`);
#'     `"factor_means"`, one row per profile and factor (`profile`, `factor`,
#'     `mean`, `standard_error`); and `"factor_covariances"`, one row per
#'     profile and pair of factors (`profile`, `factor`, `with`, `covariance`,
#'     `standard_error`), a variance where `factor` and `with` are the same;
#'   * `"profiles"` and `"covariances"`: the profile means and the covariances
#'     the model implies;
#'   * `"factor_scores"`: one row per row of the data and factor (`row`,
#'     `factor`, `score`, `standard_deviation`, `profile`, `profile_score`);
#'     `"class_factor_scores"`: one row per row, profile and factor (`row`,
#'     `profile`, `factor`, `posterior`, `score`, `standard_error`);
#'   * `"standardized"`: one row per profile, parameter and standardization
#'     (`profile`, `parameter`, `outcome`, `term`, `standardization`,
#'     `unstandardized`, `estimate`, `standard_error`, `statistic`,
#'     `p_value`, `conf_low`, `conf_high`); `"r_squared"`: one row per
#'     profile and variable (`profile`, `variable`, `kind`, `r_squared`,
#'     `standard_error`, `conf_low`, `conf_high`); both take `level` and
#'     `vcov_type` (see *Factor scores and standardized estimates*);
#'   * `"profile_probabilities"`, `"assignments"`, `"classification"`,
#'     `"information_criteria"` and `"starts"`, as for [lpa()].
#'
#'   With `profile_covariates`, `factor_regressions` or `direct_effects` the
#'   fit has class `latents_fmm_structural`, with [print()], [summary()],
#'   [coef()], [vcov()], [logLik()], [nobs()], [plot()] (the loadings) and
#'   [as.data.frame()]. Its [get_results()] tables are `"coefficients"` (the
#'   primary one: every free parameter by `level`, `outcome`, `term` and
#'   `parameter`, with `estimate`, `standard_error`, `statistic`, `p_value`,
#'   `conf_low`, `conf_high`; the membership logits have `parameter =
#'   "logit"`, labelled as for [lpa()]), the factor tables above,
#'   `"factor_regressions"` (`profile`, `factor`, `predictor`, `estimate`)
#'   and `"direct_effects"` (`profile`, `indicator`, `covariate`,
#'   `estimate`), each with `standard_error`, `conf_low` and `conf_high`,
#'   `"profile_probabilities"`, `"assignments"`, `"posteriors"`, `"entropy"`,
#'   `"information_criteria"`, `"fit"` and `"starts"`; they take `level` and
#'   `vcov_type` (`"observed"`, the default, or `"robust"`, Mplus's MLR).
#'
#'   The factor tables take `vcov_type`, `"observed"` or `"robust"` for
#'   sandwich (MLR) standard errors; omitted, it is [parameter_inference()]'s
#'   default (robust for a fit with `weights`). A fixed value (a
#'   reference loading, the first profile's factor means) has none.
#'
#'   The covariance structure is recorded as a code followed by the number of
#'   factors. A mixture of factor analysers has pgmm's code for the loadings
#'   and unique variances (`C` equal, `U` varying, then `U` for a diagonal
#'   `Psi`): `"CUU-2"` is equal loadings, unique variances varying across
#'   profiles and two factors. A model of Clark et al. has its number, with
#'   `R` when the unique variances vary: `"FMM2-1"`, `"FMM2E-1"`, `"FMM4R-2"`. The number
#'   of parameters of a mixture of factor analysers is McNicholas and
#'   Murphy's: `d q - q (q - 1) / 2` per loading matrix and `d` per set of
#'   unique variances, besides the means and the profile proportions; a model
#'   of Clark et al. counts its free loadings, intercepts, factor means and
#'   factor covariances as Mplus does.
#' @section Models:
#'   Clark et al.'s (2013) four models, from latent class factor analysis to
#'   measurement non-invariance, with unique variances equal (`variance_model`
#'   `"varying"` gives each with profile-specific unique variances, the code
#'   suffixed `R`), and FMM-2E, Clark et al.'s FMM-2 with the factor
#'   covariances equal across profiles, a restriction they do not number:
#'
#'   | Model | `intercepts` | `factor_variances` | `loadings` | Factor means |
#'   |---|---|---|---|---|
#'   | FMM-1 | `"equal"` | `"zero"` | `"equal"` | free |
#'   | FMM-2 | `"equal"` | `"varying"` | `"equal"` | free |
#'   | FMM-3 | `"varying"` | `"varying"` | `"equal"` | zero |
#'   | FMM-4 | `"varying"` | `"varying"` | `"varying"` | zero |
#'   | FMM-2E | `"equal"` | `"equal"` | `"equal"` | free |
#'
#'   With intercepts varying and factor variances equal (the defaults) the
#'   model is a mixture of factor analysers. With loadings varying each
#'   profile's loadings carry the scale of its factors, so factor variances
#'   `"equal"` and `"varying"` are the same model (FMM-4 is the mixture of
#'   factor analysers UCU), reported in the two parameterizations *Rotation*
#'   describes. Combinations that define no model are refused: equal
#'   intercepts with varying loadings (the factor means would not be on one
#'   scale), and factor variances of zero with varying intercepts (the
#'   factors would explain nothing; that is [lpa()]). Latent class factor
#'   analysis needs at least one more profile than factors.
#' @section Rotation:
#'   Loadings are identified only up to a rotation of the factors. An
#'   exploratory model is estimated, and by default reported, in one
#'   identified form: zeros above the diagonal of the loadings for a mixture
#'   of factor analysers, reference indicators for the models of Clark et
#'   al., so that the order of `vars` decides the form. `rotation` reports a
#'   mixture of factor analysers with two or more factors under a geomin,
#'   oblimin, varimax or target rotation instead, with standard errors. A
#'   confirmatory model (`n_factors` a list) has no rotation. The forms, the
#'   criteria, their settings and the conventions are in [fmm-rotation].
#' @section Estimation:
#'   The EM algorithm of the profile models, accelerated by SQUAREM. For a
#'   mixture of factor analysers the M-step takes alternating conditional
#'   maximization cycles for the loadings and unique variances (Ghahramani &
#'   Hinton, 1997; McNicholas & Murphy, 2008). For the models of Clark et al.
#'   it is an expectation-conditional maximization (Meng & Rubin, 1993): the
#'   intercepts and factor means by generalized least squares, then the
#'   loadings, unique variances and factor variances from the expected factor
#'   scores; every cycle raises the likelihood. Unique variances, and the
#'   eigenvalues of the factor covariances, are bounded below by
#'   `min_variance`; a variance on its bound (a Heywood case) is reported by a
#'   `latents_boundary` warning. Mixtures with profile-specific unique
#'   variances or loadings have spurious maxima with a small profile of
#'   nearly collinear rows; check `get_results(fit, "profile_probabilities")`
#'   and the starts. With two or more starts and profiles, the last start
#'   begins from the profiles of [lpa()] with a full covariance (`"EEE"`, or
#'   `"VVV"` when the model's covariances differ across profiles), which
#'   reaches maxima the k-means starts can miss; the starts table names it
#'   `"lpa"` under the emEM search.
#'
#'   Standard errors are Wald errors from the observed information
#'   ([parameter_inference()], `vcov_type = "robust"` for sandwich errors and
#'   the MLR scaling correction) in the free loadings, log unique variances,
#'   intercepts, factor means and factor covariances. The bootstrap
#'   (`parameter_inference(fit, method = "bootstrap")`), [bootstrap_lrt()]
#'   and [sensitivity()] refit the model by `fmm()` with its own arguments.
#'   [plot()] draws the profile means and the loadings; [enumerate_fmm()]
#'   compares numbers of profiles and factor structures.
#' @section Covariates and structural regressions:
#'   Within profile `k` the factors follow `eta = alpha_k + B_k eta + Gamma_k
#'   x + zeta` and the indicators `y = nu_k + Lambda_k eta + K_k x + epsilon`,
#'   and the profile is drawn with probability `exp(a_k + b_k' z) / sum_j
#'   exp(a_j + b_j' z)`: `Gamma` holds the regressions of factors on
#'   covariates and `B` those among factors (`factor_regressions`), `K` the
#'   direct effects (`direct_effects`) and `b` the membership slopes
#'   (`profile_covariates`). The measurement part is the model the switches
#'   name: `loadings`, `intercepts`, `variance_model` and `factor_variances`
#'   mean what they mean without covariates, and `alpha_k` are the factor
#'   means of *Models* (intercepts, once a factor is regressed). A factor
#'   regressed on another factor has a residual variance, uncorrelated with the
#'   other factors. The others covary as without regressions: freely in a model
#'   of Clark et al. (as in Mplus), not in a mixture of factor analysers (the
#'   default switches). Mplus's default with covariates is
#'   `intercepts = "equal"`; User's Guide example 7.20 is that with
#'   `n_factors = list(f1 = ..., f2 = ...)`, `factor_regressions = list("f2 ~ f1" = "varying")`.
#'
#'   Regressions among factors need factors named by their indicators
#'   (`n_factors` a list) and must be recursive. A model whose parameters no
#'   data can recover from the profiles' means, slopes, covariances and
#'   membership logits is refused: a covariate's effect on a factor beside
#'   direct effects on every indicator the factor reaches, or a regression among
#'   factors that the factor means absorb. Covariates must be complete and not
#'   collinear; the search does not depend on their units. Intercepts and factor
#'   means are values at covariate zero: with equal intercepts and a direct
#'   effect varying across profiles the equality holds there, and the model
#'   changes with the covariate's origin (centre it to state it at the mean).
#'   `missing = "fiml"` integrates missing indicators out. No `weights`.
#'
#'   The factor mixture without the structural part is searched first, as
#'   `fmm()` searches it (`n_starts`, default 30). The full model has
#'   `ceiling(n_starts / 3)` starts (column `kind` of `"starts"`): that
#'   solution, the same with the slopes its factor scores give, then partitions
#'   of the rows by a mixture of regressions of the pooled scores, random slopes
#'   of either sign and perturbations. Each is searched by a bounded
#'   quasi-Newton method (`max_iter`, default 2000); the best are finished by
#'   Newton steps until one is at a maximum. `tol` (default `1e-8`) bounds
#'   `sqrt(g' I^-1 g / N)`, the gradient `g` in the metric of the information
#'   `I` per `N` observed values. A warning, and no standard errors, for a
#'   variance on `min_variance` (`latents_boundary`), a membership logit heading
#'   to infinity (`latents_extreme_coefficients`) and an information that does
#'   not identify the parameters at the estimate (`latents_unidentified`;
#'   `identified` in `"fit"`); a fit short of a maximum warns
#'   `latents_unconverged`. Standard errors are from the observed information
#'   or, with `vcov_type = "robust"`, the sandwich with the rows as units
#'   (Mplus's MLR). The verbs that refit or compare [lpa()] fits do not take a
#'   fit of this class.
#' @section Factor scores and standardized estimates:
#'   Factor scores are the regression method's within each profile (Thomson,
#'   1951): the mean of the factors given the row's indicators and
#'   covariates, with its conditional standard deviation. `"factor_scores"`
#'   weights them by the row's posterior probabilities (`score`, Mplus's
#'   saved `F`, with the standard deviation of that mixture) and gives the
#'   score in the most likely profile (`profile_score`, Mplus's `C_F`), from a
#'   factor's mean in the reference profile; a row without indicators has none.
#'
#'   `"standardized"` gives Mplus's three standardizations by profile:
#'   `"stdyx"` (by the model's standard deviations of factors, indicators and
#'   covariates), `"stdy"` (not the covariates') and `"std"` (the factors'
#'   only); a variance becomes its share of the variable's variance, a
#'   covariance of factors their correlation. `"r_squared"` is the explained
#'   share of each indicator and regressed factor. Standard errors are the
#'   delta method's; the covariates' covariance within a profile is the
#'   posterior-weighted one, with the sampling variability of a normal sample
#'   covariance of all rows independent of the estimates (Mplus; both `vcov_type`).
#' @section Categorical indicators:
#' Models with `categorical`, `ordinal` or `count` indicators are described
#' in [fmm-categorical].
#' @section Conditions:
#'   Errors: `latents_bad_argument` for an argument outside its range, a
#'   non-numeric indicator, an indicator named twice in `vars`, `n_factors`
#'   not below the number of indicators,
#'   a control `fmm()` does not take, or a combination of `intercepts`,
#'   `loadings` and `factor_variances` that defines no model (see *Models*);
#'   `latents_unidentified` for a number of factors above the Ledermann bound,
#'   latent class factor analysis with too few profiles, or a list in
#'   `n_factors` that identifies no model (see *Rotation*);
#'   `latents_bad_argument` also for a list naming a column not in `vars` or
#'   one factor twice, or a `rotation` the model does not have or whose
#'   settings are invalid ([fmm-rotation]). Warnings:
#'   `latents_collinear_references` when the
#'   reference indicators of an exploratory model of Clark et al. define
#'   factors that correlate beyond 0.95. The fitting conditions are those of
#'   [lpa()]. With covariates or structural regressions:
#'   `latents_bad_argument` for a term that is not `"outcome ~ predictor"`,
#'   names an unknown factor or indicator or an effect twice, a control the
#'   model does not take or is given twice, or covariates with categorical
#'   indicators; `latents_bad_data` for a covariate that is absent, not
#'   numeric, incomplete or constant, or a row without an observed indicator;
#'   `latents_bad_covariate` for collinear covariates; `latents_unidentified`
#'   for regressions among factors not named by their indicators or not
#'   recursive, or a model no data identify; `latents_all_starts_failed`; the
#'   warnings of that section; [vcov()] raises
#'   `latents_boundary_fit` and `latents_no_converge`. With categorical
#'   indicators: `latents_bad_argument` for a
#'   switch or control the model does not take, or a control given twice;
#'   `latents_bad_data` for an indicator in `categorical` with more than two
#'   categories; `latents_unidentified` for more parameters than response
#'   patterns and `latents_not_identified` for a response table whose
#'   probabilities the parameters move in fewer directions than there are
#'   parameters; `latents_memory_required` for more distinct response
#'   patterns than the working memory allowed (option
#'   `latents.fmm_memory_limit`, in bytes, default 16 GiB) holds;
#'   `latents_failed_starts` when every start fails (an error) or some do (a
#'   warning); warnings `latents_unconverged` (a score not zero, or an
#'   integral not settled) and `latents_boundary` (an empty profile, a factor
#'   variance at its bound, a response probability of zero in a profile,
#'   ordinal thresholds that meet, or a singular
#'   information, which withhold the standard errors). [vcov()] raises
#'   `latents_boundary_fit` for a fit at a boundary and `latents_no_converge`
#'   for one that has not converged.
#' @references
#' Arminger, G., Stein, P., & Wittenberg, J. (1999). Mixtures of conditional
#' mean- and covariance-structure models. *Psychometrika, 64*, 475-494.
#'
#' Beath, K. J. (2017). randomLCA: An R package for latent class with random
#' effects analysis. *Journal of Statistical Software, 81*(13), 1-25.
#'
#' Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation
#' of item parameters: Application of an EM algorithm. *Psychometrika, 46*,
#' 443-459.
#'
#' Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An example
#' concerning the structure underlying psychological disorders. *Structural
#' Equation Modeling, 20*, 681-703.
#'
#' Ghahramani, Z., & Hinton, G. E. (1997). *The EM algorithm for mixtures of
#' factor analyzers* (Technical Report CRG-TR-96-1). University of Toronto.
#'
#' Jedidi, K., Jagpal, H. S., & DeSarbo, W. S. (1997). Finite-mixture
#' structural equation models for response-based segmentation and unobserved
#' heterogeneity. *Marketing Science, 16*, 39-59.
#'
#' Joreskog, K. G., & Goldberger, A. S. (1975). Estimation of a model with
#' multiple indicators and multiple causes of a single latent variable.
#' *Journal of the American Statistical Association, 70*, 631-639.
#'
#' Lubke, G. H., & Muthen, B. (2005). Investigating population heterogeneity
#' with factor mixture models. *Psychological Methods, 10*, 21-39.
#'
#' Lubke, G. H., & Muthen, B. O. (2007). Performance of factor mixture models
#' as a function of model size, covariate effects, and class-specific
#' parameters. *Structural Equation Modeling, 14*, 26-47.
#'
#' McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. *Statistics and Computing, 18*, 285-296.
#'
#' McNicholas, P. D., & Murphy, T. B. (2010). Model-based clustering of
#' microarray expression data via latent Gaussian mixture models.
#' *Bioinformatics, 26*, 2705-2712.
#'
#' Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
#' ECM algorithm: A general framework. *Biometrika, 80*, 267-278.
#'
#' Mislevy, R. J., & Verhelst, N. (1990). Modeling item responses when
#' different subjects employ different solution strategies. *Psychometrika,
#' 55*, 195-215.
#'
#' Naylor, J. C., & Smith, A. F. M. (1982). Applications of a method for the
#' efficient computation of posterior distributions. *Applied Statistics,
#' 31*, 214-225.
#'
#' Qu, Y., Tan, M., & Kutner, M. H. (1996). Random effects models in latent
#' class analysis for evaluating accuracy of diagnostic tests. *Biometrics,
#' 52*, 797-810.
#'
#' Rost, J. (1990). Rasch models in latent classes: An integration of two
#' approaches to item analysis. *Applied Psychological Measurement, 14*,
#' 271-282.
#'
#' Thomson, G. H. (1951). *The factorial analysis of human ability* (5th
#' ed.). University of London Press.
#'
#' Trefethen, L. N., & Weideman, J. A. C. (2014). The exponentially
#' convergent trapezoidal rule. *SIAM Review, 56*, 385-458.
#' @seealso [lpa()] for profiles without factors; [enumerate_fmm()] to
#'   compare numbers of profiles and factor structures.
#' @examples
#' set.seed(1)
#' srl_vars <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
#'               "self_regulation", "test_anxiety")
#' # Five starts keep the example short; the default is 30.
#' fit <- fmm(srl, srl_vars, n_profiles = 2, n_factors = 1,
#'            variance_model = "varying", n_starts = 5)
#' fit
#' get_results(fit, "loadings")
#' get_results(fit, "unique_variances")
#'
#' \donttest{
#' # FMM-2: equal intercepts, profiles differing in factor mean and variance
#' fmm2 <- fmm(srl, srl_vars, n_profiles = 2, n_factors = 1,
#'             intercepts = "equal", factor_variances = "varying", n_starts = 5)
#' fmm2
#' get_results(fmm2, "factor_means")
#' get_results(fmm2, "factor_covariances")
#' get_results(fmm2, "standardized")
#' head(get_results(fmm2, "factor_scores"))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(fmm2)
#'
#' # Membership predicted by a covariate, the factor regressed on another
#' set.seed(2)
#' rows <- 500
#' age <- rnorm(rows)
#' support <- rnorm(rows)
#' high <- rbinom(rows, 1, plogis(0.8 * age))
#' ability <- 2 * high + 0.5 * support + rnorm(rows)
#' scales <- data.frame(
#'   s1 = ability + rnorm(rows, sd = 0.7), s2 = 0.8 * ability + rnorm(rows, sd = 0.7),
#'   s3 = 0.7 * ability + rnorm(rows, sd = 0.7), s4 = 0.9 * ability + rnorm(rows, sd = 0.7),
#'   age = age, support = support)
#' mimic <- fmm(scales, c("s1", "s2", "s3", "s4"), n_profiles = 2,
#'              intercepts = "equal", profile_covariates = "age",
#'              factor_regressions = "factor_1 ~ support", n_starts = 6, seed = 1)
#' mimic
#' get_results(mimic, "coefficients")
#' get_results(mimic, "factor_regressions")
#'
#' # Random-effect latent class model (Qu, Tan and Kutner, 1996) of six binary
#' # answers: thresholds in each profile, one factor with shared loadings
#' set.seed(1)
#' n <- 600
#' profile <- rbinom(n, 1, 0.4)
#' ability <- rnorm(n)
#' answers <- data.frame(
#'   q1 = rbinom(n, 1, plogis(1.2 * ability - 1 + 2.5 * profile)),
#'   q2 = rbinom(n, 1, plogis(1.0 * ability - 0.5 + 2 * profile)),
#'   q3 = rbinom(n, 1, plogis(0.8 * ability + 1 - 2.5 * profile)),
#'   q4 = rbinom(n, 1, plogis(1.4 * ability + 0.5 - 2 * profile)),
#'   q5 = rbinom(n, 1, plogis(1.0 * ability - 1.5 + 2 * profile)),
#'   q6 = rbinom(n, 1, plogis(0.9 * ability + 1.5 - 2 * profile)))
#' questions <- names(answers)
#' irt <- fmm(answers, questions, n_profiles = 2, loadings = "equal",
#'            categorical = questions, seed = 1)
#' irt
#' get_results(irt, "loadings")
#' get_results(irt, "responses")
#' }
#' @export
fmm <- function(data, vars, n_profiles = 2, n_factors = 1,
                loadings = c("equal", "varying", "rasch"),
                variance_model = c("equal", "varying", "isotropic",
                                   "isotropic_varying", "proportional",
                                   "equal_volume"),
                intercepts = c("varying", "equal"),
                factor_variances = c("equal", "varying", "zero"), ...,
                categorical = character(), ordinal = character(),
                count = character(), profile_covariates = character(),
                factor_regressions = character(), direct_effects = character(),
                rotation = "none", cluster = NULL, n_group_classes = 1,
                strata = NULL, fpc = NULL, subpopulation = NULL,
                replicate_weights = NULL, replicate_scale = NULL) {
  # A sampling design (R/survey-design.R) changes the variance only: the
  # model is fitted without it, to the rows of the subpopulation when one is
  # named, and its sandwich is then the design's. Under replicate weights
  # (R/replicate-weights.R) the variance is that of the refits.
  if (!is.null(strata) || !is.null(fpc) || !is.null(subpopulation) ||
      !is.null(replicate_weights) || !is.null(replicate_scale)) {
    .latents_check_data_frame(data, substitute(data))
    return(.fmm_design_fit(match.call(), parent.frame(), data, strata, fpc,
                           subpopulation, replicate_weights, replicate_scale))
  }
  call <- match.call()
  # Read before `variance_model` is matched, which makes it supplied.
  variance_given <- !missing(variance_model)
  .latents_check_data_frame(data, substitute(data))
  # A list of blocks of repeated binary items: the indicators are its
  # elements in order, and the blocks go to the categorical engine.
  blocks <- if (is.list(vars)) vars
  if (!is.null(blocks)) {
    .latents_require(
      "`vars` as a list must hold character vectors of column names, one per block" =
        length(blocks) >= 1L &&
        all(vapply(blocks, \(block) is.character(block) && length(block) >= 1L &&
                     !anyNA(block), logical(1))))
    vars <- unlist(blocks, use.names = FALSE)
  }
  loadings <- .latents_match_arg(loadings, c("equal", "varying", "rasch"), "loadings")
  variance_model <- .latents_match_arg(variance_model,
                                       names(.latents_factor_variance_letters()),
                                       "variance_model")
  intercepts <- .latents_match_arg(intercepts, c("varying", "equal"), "intercepts")
  factor_variances <- .latents_match_arg(factor_variances,
                                         c("equal", "varying", "zero"),
                                         "factor_variances")
  .latents_require(
    "`vars` must be a character vector of column names" =
      is.character(vars) && length(vars) >= 1L && !anyNA(vars),
    "`vars` must name each indicator once" = !anyDuplicated(vars),
    "Every column in `vars` must be in `data`" = all(vars %in% names(data)),
    "`vars` must name numeric columns, or name categorical ones in `categorical`, `ordinal` or `count`" =
      length(c(categorical, ordinal, count)) > 0L ||
      all(vapply(data[vars], is.numeric, logical(1))),
    "`n_profiles` must be a positive integer" =
      is.numeric(n_profiles) && length(n_profiles) == 1L && is.finite(n_profiles) &&
      n_profiles >= 1 && n_profiles == floor(n_profiles))
  controls <- list(...)
  structural <- length(profile_covariates) > 0L || length(factor_regressions) > 0L ||
    length(direct_effects) > 0L
  if (is.null(cluster) && !identical(as.numeric(n_group_classes), 1)) {
    stop(errorCondition(paste(
      "`n_group_classes` are classes of the clusters of `cluster`; name their column."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(blocks) && (!is.null(cluster) || structural ||
                           length(c(categorical, ordinal, count)) == 0L)) {
    stop(errorCondition(paste(
      "`vars` as a list gives blocks of repeated binary items, a model of",
      "`categorical` indicators without `cluster` and without covariates; name",
      "the indicators in `categorical`, or give `vars` as a character vector."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(cluster)) {
    return(.ftl_entry(
      data, vars, n_profiles, n_factors,
      list(loadings = loadings, intercepts = intercepts, factor_variances = factor_variances),
      categorical, cluster, n_group_classes,
      c("`ordinal` or `count` indicators" = length(c(ordinal, count)) > 0L,
        "`variance_model` other than \"equal\"" =
          variance_given && !identical(variance_model, "equal"),
        "`profile_covariates`, `factor_regressions` or `direct_effects`" = structural,
        "`rotation`" = .latents_rotation_requested(rotation)), controls, call))
  }
  .latents_factor_check_variance_model(
    variance_model,
    c("`categorical`, `ordinal` or `count` indicators" =
        length(c(categorical, ordinal, count)) > 0L,
      "`profile_covariates`, `factor_regressions` or `direct_effects`" = structural,
      "`intercepts = \"equal\"`" = identical(intercepts, "equal"),
      "`factor_variances` other than \"equal\"" = !identical(factor_variances, "equal"),
      "`rotation`" = .latents_rotation_requested(rotation)))
  if (.latents_rotation_requested(rotation) &&
      (structural || length(c(categorical, ordinal, count)) > 0L)) {
    stop(errorCondition(paste(
      "`rotation` belongs to an exploratory factor mixture of continuous",
      "indicators without covariates; with `categorical`, `ordinal` or `count`",
      "indicators, `profile_covariates`, `factor_regressions` or",
      "`direct_effects` the loadings are reported as estimated."),
      class = "latents_bad_argument", call = NULL))
  }
  if (structural && length(c(categorical, ordinal, count)) > 0L) {
    stop(errorCondition(paste(
      "`profile_covariates`, `factor_regressions` and `direct_effects` belong to",
      "a factor mixture of continuous indicators; with `categorical`, `ordinal`",
      "or `count` indicators they are not fitted."),
      class = "latents_bad_argument", call = NULL))
  }
  if (length(c(categorical, ordinal, count)) > 0L) {
    return(.fmc_entry(data, vars, n_profiles, n_factors,
                      list(loadings = loadings, intercepts = intercepts,
                           factor_variances = factor_variances),
                      variance_given, categorical, ordinal, count,
                      controls, call, blocks = blocks))
  }
  if (identical(loadings, "rasch")) {
    stop(errorCondition(paste(
      "`loadings = \"rasch\"` is a model of categorical indicators; name them",
      "in `categorical` or `ordinal`."), class = "latents_bad_argument", call = NULL))
  }
  if (structural) {
    return(.fms_entry(data, vars, n_profiles, n_factors,
                      list(loadings = loadings, variance_model = variance_model,
                           intercepts = intercepts, factor_variances = factor_variances),
                      profile_covariates, factor_regressions, direct_effects,
                      controls, call))
  }
  allowed <- .latents_factor_controls()
  if (length(controls) > 0L &&
      (is.null(names(controls)) || any(!nzchar(names(controls))))) {
    stop(errorCondition("Every argument in `...` must be named.",
                        class = "latents_bad_argument", call = NULL))
  }
  refused <- setdiff(names(controls), allowed)
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`fmm()` does not take %s. It fits continuous indicators with the",
      "controls %s."), paste(sprintf("`%s`", refused), collapse = ", "),
      paste(sprintf("`%s`", allowed), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  # Factor mixture likelihoods have many regular local maxima, and k-means
  # starts lie close to one another: they replicated a lower maximum in every
  # start where Latent GOLD's random sets found a higher one (the
  # latentgold-fmm kit, 2026-12-10). The screened emEM search draws its pool
  # at random and reaches those maxima.
  controls$search <- controls$search %||% "emEM"
  controls$n_starts <- controls$n_starts %||% 30L
  # Random starts also reach the degenerate solutions of a mixture whose
  # variances differ across profiles: a profile of a few rows with a variance
  # at its bound, where the likelihood has no finite maximum. The estimate is
  # the best maximum inside the parameter space, so the reported start is
  # chosen among the converged starts with no variance at the bound.
  controls$boundary <- controls$boundary %||% "exclude"
  controls$select_start <- controls$select_start %||% "converged"
  model <- .latents_fmm_structure(data, vars, n_profiles, n_factors,
                                  list(loadings = loadings, variance_model = variance_model,
                                       intercepts = intercepts,
                                       factor_variances = factor_variances))
  # Read once the model is known to be one: the defaults depend on the number
  # of factors. `NULL` is no rotation.
  rotation <- if (.latents_rotation_requested(rotation)) {
    .latents_rotation_check_model(model$structure)
    .latents_rotation_spec(rotation, vars, length(model$names), controls$seed)
  }
  arguments <- c(list(data = data, vars = vars, id = NULL,
                      n_profiles = n_profiles), controls,
                 list(.call = call, .factor_structure = model$structure))
  plan <- .multilpa_quiet_single_level(do.call(.multilpa_setup, arguments, quote = TRUE))
  fit <- .latents_fmm_label(.multilpa_run_plan(plan, plan$cores), model$names)
  .latents_warn_unspanned_factors(fit)
  fit <- .latents_rotate_fit(fit, rotation)
  fit$call <- call
  .latents_keep_data(fit, data)
}

#' The structure code of a factor mixture model, checked
#'
#' A count of factors is an exploratory model and a list names each factor's
#' indicators (R/factor-mixture-pattern.R). An exploratory model whose factors
#' have a covariance must be identified by its indicators (the Ledermann
#' bound). Latent class factor analysis (FMM-1, factor variances zero) is not
#' a factor model of the covariance: `Lambda` is identified by the profile
#' mean differences `Lambda alpha_k`, which needs more profiles than factors
#' (`.latents_fmm_code()`), not by the Ledermann bound. The reference
#' indicators of an exploratory model are checked for collinearity.
#' @param data,vars The data and indicators.
#' @param n_profiles The number of profiles.
#' @param n_factors A count, or a named list of indicator sets.
#' @param switches `loadings`, `variance_model`, `intercepts` and
#'   `factor_variances`, matched.
#' @return A list of `structure` (the code) and `names` (the factor names).
#' @noRd
.latents_fmm_structure <- function(data, vars, n_profiles, n_factors, switches) {
  factors <- .latents_fmm_factors(n_factors, vars)
  q <- factors$n_factors
  d <- length(vars)
  covariance_model <- !identical(switches$factor_variances, "zero")
  if (is.null(factors$sets) && covariance_model && (d - q)^2 < d + q) {
    stop(errorCondition(sprintf(paste(
      "%d factors are not identified by %d indicators: a factor model needs",
      "(d - q)^2 >= d + q (the Ledermann bound), which allows at most %d."),
      as.integer(q), d, .latents_factor_ledermann(d)),
      class = "latents_unidentified", call = NULL))
  }
  structure <- .latents_factor_pattern_code(
    do.call(.latents_fmm_code, c(switches, list(n_factors = q, n_profiles = n_profiles))),
    factors$sets)
  if (is.null(factors$sets)) .latents_warn_collinear_references(data, vars, structure)
  list(structure = structure, names = factors$names)
}

#' Name the factors and profiles of a factor-analyser fit's arrays
#' @param fit A fit with a factor-analyser structure.
#' @param factor_names The factor names.
#' @return The fit, its `loadings` and `factor_covariances` labelled.
#' @noRd
.latents_fmm_label <- function(fit, factor_names) {
  profile_names <- paste0("profile_", seq_len(fit$n_profiles))
  dimnames(fit$loadings) <- list(fit$continuous, factor_names, profile_names)
  if (!is.null(fit$factor_covariances)) {
    dimnames(fit$factor_covariances) <- list(factor_names, factor_names, profile_names)
  }
  fit
}

#' Warn when latent class factor analysis leaves loadings unidentified
#'
#' In FMM-1 the factors have no variance, so the loadings are identified only
#' by the profile mean differences `Lambda alpha_k`: along a direction of the
#' factors that no `alpha_k` reaches, the likelihood does not depend on the
#' loadings, and the M-step holds them where they were
#' (`.latents_hold_solve()`). The check reads the profile-weighted second
#' moment of the fitted factor means and warns when an eigenvalue is at or
#' below `sqrt(.Machine$double.eps)` times the reference indicators' total
#' variance, the M-step's yardstick.
#' @param fit A fit with a factor-analyser structure.
#' @return `NULL`, invisibly; raises a `latents_unidentified` warning.
#' @noRd
.latents_warn_unspanned_factors <- function(fit) {
  factor <- .latents_factor_structure(fit$covariance_structure)
  if (!identical(factor$factor_variances, "zero")) return(invisible(NULL))
  parts <- .latents_clark_parts(fit)
  shares <- colSums(matrix(fit$profile_probabilities, ncol = fit$n_profiles))
  shares <- shares / sum(shares)
  d <- length(.multilpa_continuous_names(fit))
  references <- .latents_factor_layout(factor, d)$references
  means <- unname(as.matrix(fit$means))
  blocks <- .multilpa_fitted_blocks(fit)
  total <- Reduce(`+`, Map(`*`, blocks, shares)) +
    crossprod(sweep(means, 2L, colSums(means * shares)) * sqrt(shares))
  moment <- crossprod(parts$factor_means * sqrt(shares))
  smallest <- min(eigen(moment, symmetric = TRUE, only.values = TRUE)$values)
  if (smallest > sqrt(.Machine$double.eps) * mean(diag(total)[references])) {
    return(invisible(NULL))
  }
  warning(warningCondition(paste(
    "The profiles' factor means span fewer dimensions than there are factors,",
    "so some loadings of this latent class factor analysis are not identified:",
    "the likelihood does not depend on them, and they are the values EM",
    "started from. Fit fewer factors."),
    class = "latents_unidentified", call = NULL))
  invisible(NULL)
}

#' Warn when the reference indicators of an exploratory model are collinear
#'
#' Without a pattern, a Clark model with two or more factors takes the first
#' `n_factors` indicators as references, loading one on their own factor and
#' zero on the others. When two of them measure one factor, the factors this
#' rotation defines are nearly the same factor: the likelihood is unchanged,
#' but the factor correlation runs to one, the factor covariances blow up and
#' EM crawls (Mplus fails in every start; mplus/README.md, Finding 7). The
#' check reads the leading `n_factors` principal axes of the indicators'
#' covariance, rotated to the references, and warns when two of the factors
#' they define correlate beyond 0.95 in absolute value.
#' @param data,vars The data and indicators.
#' @param structure The structure code.
#' @return `NULL`, invisibly; raises a `latents_collinear_references`
#'   warning.
#' @noRd
.latents_warn_collinear_references <- function(data, vars, structure) {
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  if (!identical(factor$family, "clark") || q < 2L) return(invisible(NULL))
  complete <- stats::complete.cases(data[vars])
  if (sum(complete) <= length(vars)) return(invisible(NULL))
  axes <- .latents_clark_axes(stats::cov(data[complete, vars, drop = FALSE]), q)
  correlation <- if (is.null(axes)) matrix(1, q, q) else stats::cov2cor(axes$phi)
  worst <- max(abs(correlation[upper.tri(correlation)]))
  if (worst <= 0.95) return(invisible(NULL))
  warning(warningCondition(sprintf(paste(
    "The reference indicators %s, the first %d of `vars`, nearly measure one",
    "factor (the factors they define correlate %.3f), so the factor",
    "covariances are nearly singular and EM may not converge. Put an",
    "indicator of each factor first in `vars`, or name the indicators of each",
    "factor with `n_factors = list(...)`."),
    paste(sprintf("`%s`", vars[seq_len(q)]), collapse = ", "), q, worst),
    class = "latents_collinear_references", call = NULL))
  invisible(NULL)
}

#' A start from the latent profile model of the same data
#'
#' The profiles of [lpa()] with as many profiles and a full covariance, one
#' shared by every profile (`"EEE"`) when the factor structure implies the
#' same covariance in every profile and one per profile (`"VVV"`) otherwise.
#' The engine then fits the factor structure to its moments
#' (`.multilpa_project_start()`). Its search reaches profiles the k-means
#' starts can miss: on the oracle data set two_factor no k-means start of a
#' confirmatory mixture of factor analysers with equal loadings and unique
#' variances reached the maximum Mplus and OpenMx report, and this start did.
#' The auxiliary fit's own warnings and messages concern that latent profile
#' model, not the factor mixture reported, so they are not passed on; an
#' error makes the start fail, as any start can, with its message in the
#' starts table.
#' @param data,vars,n_profiles The fit's data, indicators and profiles.
#' @param structure The factor-analyser structure code.
#' @param centers The translation the engine's starts are drawn on.
#' @param controls `n_starts`, `seed`, `missing`, `weights` and
#'   `min_variance`, passed to [lpa()].
#' @return A starting parameter list on the engine's centred scale.
#' @noRd
.latents_fmm_lpa_start <- function(data, vars, n_profiles, structure, centers, controls) {
  factor <- .latents_factor_structure(structure)
  shared <- factor$loadings_shared && factor$uniqueness_shared &&
    !identical(factor$factor_variances, "varying")
  fit <- withCallingHandlers(
    do.call(lpa, c(list(data = data, vars = vars, n_profiles = n_profiles,
                        model = if (shared) "EEE" else "VVV"),
                   Filter(Negate(is.null), controls))),
    warning = function(condition) invokeRestart("muffleWarning"),
    message = function(condition) invokeRestart("muffleMessage"))
  d <- length(vars)
  list(means = sweep(unname(as.matrix(fit$means)), 2L, centers),
       variances = unname(as.matrix(fit$variances)),
       covariances = array(unname(fit$covariances), c(d, d, n_profiles)),
       profile_probabilities = matrix(unname(fit$profile_probabilities[1L, ]), 1L),
       group_probabilities = 1)
}

#' The fitting controls `fmm()` passes on
#' @return A character vector of argument names.
#' @noRd
.latents_factor_controls <- function() {
  c("n_starts", "seed", "max_iter", "tol", "min_variance", "missing", "weights",
    "search", "n_screen", "screen_iter", "select_start", "boundary",
    "acceleration", "cores")
}

#' The largest number of factors d indicators identify
#' @param d The number of indicators.
#' @return A single integer, possibly zero.
#' @noRd
.latents_factor_ledermann <- function(d) {
  q <- seq_len(d) - 1L
  as.integer(max(q[(d - q)^2 >= d + q]))
}

#' The loadings table of a mixture of factor analysers
#' @param x A fitted model with a factor-analyser structure.
#' @param data `NULL`, or the data for the standard errors.
#' @return One row per profile, indicator and factor.
#' @noRd
.latents_loadings_frame <- function(x, data = NULL, vcov_type = NULL) {
  .latents_require_factor_fit(x)
  # A rotated fit reports its rotated loadings (R/factor-rotation.R).
  if (!is.null(x$rotation)) return(.latents_rotated_loadings_frame(x, data, vcov_type))
  loadings <- .latents_factor_loadings(x)
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  q <- ncol(loadings[[1L]])
  factors <- .latents_factor_names(q)
  frame <- data.frame(
    profile = rep(seq_len(x$n_profiles), each = d * q),
    indicator = rep(rep(vars, times = q), times = x$n_profiles),
    factor = rep(rep(factors, each = d), times = x$n_profiles),
    loading = unlist(lapply(loadings, as.vector), use.names = FALSE),
    stringsAsFactors = FALSE)
  errors <- .latents_factor_errors(x, data, vcov_type)
  shared <- .latents_factor_structure(x$covariance_structure)$loadings_shared
  key <- .multilpa_parameter_names(data.frame(
    level = "measurement", parameter = "loading",
    outcome = if (shared) "shared" else paste0("profile_", frame$profile),
    term = .latents_term(frame$indicator, frame$factor)))
  frame$standard_error <- if (is.null(errors)) NA_real_ else unname(errors[key])
  frame$factor <- .latents_display_factor(frame$factor, x)
  frame
}

#' The unique-variance table of a mixture of factor analysers
#' @param x A fitted model with a factor-analyser structure.
#' @param data `NULL`, or the data for the standard errors.
#' @return One row per profile and indicator.
#' @noRd
.latents_unique_variance_frame <- function(x, data = NULL, vcov_type = NULL) {
  .latents_require_factor_fit(x)
  vars <- .multilpa_continuous_names(x)
  loadings <- .latents_factor_loadings(x)
  d <- length(vars)
  uniquenesses <- .latents_factor_uniquenesses(
    array(unlist(.multilpa_fitted_blocks(x), use.names = FALSE), c(d, d, x$n_profiles)),
    array(unlist(loadings, use.names = FALSE), c(d, ncol(loadings[[1L]]), x$n_profiles)),
    x$factor_covariances)
  frame <- data.frame(profile = rep(seq_len(x$n_profiles), each = d),
                      indicator = rep(vars, times = x$n_profiles),
                      unique_variance = as.vector(t(uniquenesses)),
                      stringsAsFactors = FALSE)
  factor <- .latents_factor_structure(x$covariance_structure)
  if (!.latents_factor_diagonal_model(factor$variance_model)) {
    # The unique variances are functions of fewer coordinates
    # (R/factor-mixture-pgmm.R).
    frame$standard_error <- .latents_factor_unique_errors(
      x, frame, .latents_factor_covariance(x, data, vcov_type))
    return(frame)
  }
  errors <- .latents_factor_errors(x, data, vcov_type)
  shared <- factor$uniqueness_shared
  key <- .multilpa_parameter_names(data.frame(
    level = "measurement", parameter = "log_uniqueness",
    outcome = if (shared) "shared" else paste0("profile_", frame$profile),
    term = frame$indicator))
  # The chart is in log unique variances; the delta method gives psi * SE.
  frame$standard_error <- if (is.null(errors)) NA_real_ else
    frame$unique_variance * unname(errors[key])
  frame
}

#' Standard errors of the chart coordinates of a factor-analyser fit
#'
#' The loadings and log unique variances are the fit's own free coordinates,
#' so their errors are the square roots of the diagonal of the unconstrained
#' covariance of the Wald inference. A fit that cannot supply them gives
#' `NULL` with the classed notice the other measurement tables give.
#' @param x A fitted model with a factor-analyser structure.
#' @param data `NULL`, or the caller's data.
#' @param vcov_type `NULL` for [parameter_inference()]'s default (robust for
#'   a weighted fit, observed otherwise), `"observed"` or `"robust"`.
#' @return A named numeric vector, or `NULL`.
#' @noRd
.latents_factor_errors <- function(x, data, vcov_type = NULL) {
  covariance <- .latents_factor_covariance(x, data, vcov_type)
  if (is.null(covariance)) return(NULL)
  sqrt(pmax(diag(covariance), 0))
}

#' Covariance of the chart coordinates of a factor-analyser fit
#' @inheritParams .latents_factor_errors
#' @return The covariance of the fit's unconstrained coordinates, named as
#'   [coef()] names them, or `NULL` with the notice of
#'   `.latents_factor_errors()`.
#' @noRd
.latents_factor_covariance <- function(x, data, vcov_type = NULL) {
  # An omitted `vcov_type` stays omitted, so parameter_inference() chooses.
  chosen <- if (is.null(vcov_type)) list() else
    list(vcov_type = .latents_match_arg(vcov_type, c("observed", "robust"), "vcov_type"))
  infer <- function(data) do.call(.latents_inference, c(list(x, data), chosen))
  inference <- if (!is.null(data)) infer(data) else {
    refusals <- c("latents_boundary_fit", "latents_no_converge",
                  "latents_singular_information", "latents_unsupported_inference",
                  "latents_incomplete_fit", "latents_bad_inference_data")
    tryCatch(infer(NULL), error = function(condition) {
      if (!inherits(condition, refusals)) stop(condition)
      .multilpa_notice(sprintf(
        "No standard errors in this table: %s", conditionMessage(condition)),
        class = "latents_no_standard_errors")
      NULL
    })
  }
  if (is.null(inference)) return(NULL)
  attr(inference, "covariance_unconstrained")
}

#' Refuse a factor table for a fit without factors
#' @param x A fitted model.
#' @return `NULL`, invisibly.
#' @noRd
.latents_require_factor_fit <- function(x) {
  if (!.latents_is_factor_structure(x$covariance_structure)) {
    stop(errorCondition(paste(
      "This fit has no factors; the loadings and unique variances belong to",
      "a mixture of factor analysers, fitted with fmm()."),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' The `fmm()` arguments that refit a factor mixture model as it was fitted
#'
#' Read from the structure code, which carries the switches, the number of
#' factors and any pattern, and from the fit's factor names, so that the
#' bootstrap, [bootstrap_lrt()] and [sensitivity()] refit the same model by
#' [fmm()]; the search is the one the fit recorded.
#' @param x A fitted model with a factor-analyser structure.
#' @return A named list of [fmm()] arguments, without `data` and the start
#'   and stopping controls.
#' @noRd
.latents_fmm_refit_arguments <- function(x) {
  factor <- .latents_factor_structure(x$covariance_structure)
  vars <- .multilpa_continuous_names(x)
  sharing <- function(shared) if (shared) "equal" else "varying"
  n_factors <- if (is.null(factor$sets)) factor$n_factors else
    stats::setNames(lapply(factor$sets, function(set) vars[set]),
                    .latents_fit_factor_names(x))
  list(vars = vars, n_profiles = x$n_profiles, n_factors = n_factors,
       loadings = sharing(factor$loadings_shared),
       variance_model = factor$variance_model %||% sharing(factor$uniqueness_shared),
       intercepts = sharing(factor$intercepts_shared),
       factor_variances = if (identical(factor$family, "mfa")) "equal" else
         factor$factor_variances,
       min_variance = x$min_variance, missing = x$missing %||% "error",
       weights = x$weights, search = x$search %||% "kmeans",
       select_start = x$select_start %||% "likelihood",
       boundary = x$boundary_policy %||% "allow",
       acceleration = x$acceleration %||% "squarem")
}

#' The verb that refits a profile model
#'
#' A factor mixture model is refitted by [fmm()], which fits one level: the
#' unit column the engine gave the observations (`x$id`), which resampled and
#' simulated data carry, is left out.
#' @param x A fitted `multilpa` model.
#' @return A function of `data` and further arguments: [fmm()] for a factor
#'   mixture model, else [multilpa()].
#' @noRd
.latents_refit_estimator <- function(x) {
  if (!.latents_is_factor_structure(x$covariance_structure)) return(multilpa)
  id <- x$id
  function(data, ...) fmm(data[setdiff(names(data), id)], ...)
}

#' Factor mixtures of binary, ordinal and count indicators
#'
#' @description
#' Factor mixture models with `categorical`, `ordinal` or `count` indicators
#' in `fmm()`: the model, its estimation and what is refused.
#'
#' @section Categorical indicators:
#'   Within profile `k` one factor `f` is normal with mean `alpha_k` and
#'   variance `psi_k`, and an indicator responds to `lambda_kj f` through its
#'   thresholds `tau_kjc`: a binary one with `logit P(u = 2) = lambda f -
#'   tau`, an ordinal one with `logit P(u > c) = lambda f - tau_c` under
#'   `ordinal_model = "cumulative"` (the graded response model, Mplus's
#'   thresholds) or `log P(u = c + 1) / P(u = c) = lambda f - tau_c` under
#'   the default `"adjacent"` (the generalized partial credit model), a count
#'   as Poisson with log mean `nu + lambda f`. The arguments set:
#'
#'   | Argument | Value | Model |
#'   |---|---|---|
#'   | `intercepts` | `"varying"` | thresholds in every profile, factor means zero |
#'   | | `"equal"` | thresholds shared, factor means free (the first zero) |
#'   | `loadings` | `"equal"`, `"varying"` | loadings shared, or in every profile |
#'   | | `"rasch"` | every loading one |
#'   | `factor_variances` | `"equal"` | variance one (Rasch: one free variance) |
#'   | | `"varying"` | a variance in every profile; the first indicator's loading one |
#'
#'   Mixture IRT as in Mplus (User's Guide ex7.27) is `loadings = "varying",
#'   factor_variances = "varying"`; the mixed Rasch model (Rost, 1990) by
#'   marginal likelihood is `loadings = "rasch"`; the random-effect latent
#'   class model of Qu, Tan and Kutner (1996) is `loadings = "equal"` (and
#'   `"varying"` for randomLCA's `byclass = TRUE`; its `constload = TRUE` is
#'   `loadings = "rasch"`). `n_factors` must be one, and `variance_model`
#'   and `factor_variances = "zero"` are refused.
#'
#'   Repeated blocks of binary items (the same items on several occasions,
#'   or by several raters) are given as `vars`, a list of character vectors
#'   of one length, one per block, the same item at each position. Each
#'   subject then has, beside `f`, a normal block factor `g_b` for each block,
#'   of one free variance `omega` (`"block"` in `"factor_covariances"`), and
#'   item `j` at position `l` of block `b` has
#'   `logit P(u = 2) = lambda_l (f + g_b) - tau_kj`:
#'   a loading per position, shared by blocks and profiles,
#'   and thresholds in every profile. This is the latent class model with a
#'   random effect at a second level, randomLCA's `level2 = TRUE` (Beath,
#'   2017; its `constload = TRUE` is `loadings = "rasch"`) and, on one row
#'   per block, Mplus's `TYPE = TWOLEVEL MIXTURE` with a between-level class
#'   variable and one factor at each level with equal loadings. It takes
#'   `loadings = "equal"` or `"rasch"`, `intercepts = "varying"` and
#'   `factor_variances = "equal"`; a block a subject did not answer is
#'   missing (`missing = "fiml"`). The block factors are integrated by an
#'   inner equally spaced rule within the subject factor's adaptive one, and
#'   quasi-Newton runs on the marginal likelihood take the place of EM. Each
#'   random start is first improved by a few EM iterations of the latent
#'   class model of the items, with both factors weak, as randomLCA starts
#'   from the latent class model: from profiles that are nearly the same the
#'   subject factor takes up their difference and the climb ends where the
#'   profiles coincide.
#'
#'   The factor is integrated out of each response pattern in each profile by
#'   adaptive quadrature, equally spaced nodes at the pattern's posterior
#'   mean and spread (Naylor & Smith, 1982), doubled until two further
#'   doublings no longer move the log likelihood and the nodes lie closer
#'   together than the steepest indicator's response curve is wide (Trefethen
#'   & Weideman, 2014). Estimation is EM over the profiles and the factor
#'   (Bock & Aitkin, 1981), each step halved where it would lower the
#'   likelihood, then Newton steps on the marginal likelihood, whose observed
#'   information gives the standard errors (`vcov_type = "robust"` for the
#'   sandwich). Cumulative thresholds are searched as the first one and the
#'   logs of the gaps between them, so they stay in order. A gap that closes
#'   or a response probability below `1e-6` (a category with no probability
#'   in a profile) and a factor variance on `min_variance` are boundaries:
#'   the fit says so (`latents_boundary`) and gives no Wald inference there,
#'   and none when it has not converged. A
#'   model of categorical and ordinal indicators whose parameters the
#'   response table cannot tell apart is refused (`latents_not_identified`;
#'   tables of up to 4096 cells are judged, by the rank of the Jacobian of
#'   their probabilities). The controls in `...` are `n_starts` (default 4)
#'   and `n_screen` (default `5 * n_starts`) random starts screened by
#'   `screen_iter` (default 10) EM iterations, Mplus's `STARTS = 20 4` and
#'   `STITERATIONS = 10` (raise them for a model that will be reported, and
#'   check that the best log likelihood is replicated in
#'   `get_results(fit, "starts")`); `seed`, `max_iter` (the EM iterations of a
#'   start, default 1000; `0` evaluates the starts and moves nothing), `tol`
#'   (the largest score per observed value at a maximum, default `1e-8`: the
#'   Newton steps stop below it), `min_variance`
#'   (the factor variance's lower bound, default `1e-4`), `missing`
#'   (`"fiml"` integrates missing responses out), `ordinal_model` and
#'   `select_start`. The fit, of class `latents_fmm_categorical`, has
#'   [print()], [summary()], [coef()], [vcov()], [logLik()], [plot()] (the
#'   loadings) and [as.data.frame()]; [get_results()] returns the tables
#'   `"coefficients"` (the primary table: every free parameter with its
#'   standard error, interval and test), `"thresholds"`, `"intercepts"`
#'   (counts), `"loadings"`, `"factor_means"`, `"factor_covariances"`,
#'   `"profile_probabilities"`, `"responses"`, `"ordinal"` and
#'   `"count_means"` (each profile's response distribution averaged over its
#'   factor), `"assignments"`, `"posteriors"`, `"factor_scores"` (the
#'   factor's posterior mean and standard deviation per row), `"entropy"`,
#'   `"information_criteria"`, `"fit"` and `"starts"`.
#' @return Nothing; this page documents [fmm()].
#' @seealso [fmm()]
#' @name fmm-categorical
NULL
