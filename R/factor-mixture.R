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
#'   `.latents_factor_sets()`). A mixture of factor analysers also has
#'   `variance_model` and `correlated`: whether the factors of its pattern
#'   share a free correlation matrix, coded `cor` (`"CUUcor-2(1,2,3|4,5,6)"`;
#'   R/factor-mixture-correlated.R).
#' @noRd
.latents_factor_structure <- function(structure) {
  if (!is.character(structure) || length(structure) != 1L || is.na(structure) ||
      !grepl("^(([CU][CU][CU]|[CU]CUU|[CU]UCU)(cor)?|FMM(1|2E|2|3|4)R?)-[0-9]+(\\([0-9]+(,[0-9]+)*(\\|[0-9]+(,[0-9]+)*)*\\))?$",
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
    correlated <- endsWith(code, "cor")
    # Correlations belong to a pattern of two or more factors.
    if (correlated && (is.null(sets) || n_factors < 2L)) return(NULL)
    code <- sub("cor$", "", code)
    # The letters after the loadings' name the unique variances
    # (R/factor-mixture-pgmm.R); the four diagonal structures keep the fields
    # they had.
    variance_model <- .latents_factor_variance_model(substring(code, 2L))
    return(list(code = code, family = "mfa",
                loadings_shared = startsWith(code, "C"),
                uniqueness_shared = variance_model %in% c("equal", "isotropic"),
                n_factors = n_factors, factor_variances = "one",
                intercepts_shared = FALSE, sets = sets,
                variance_model = variance_model, correlated = correlated))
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
#' @param correlated Whether the factors share a free correlation matrix.
#' @return A single code, such as `"CUU-2"`.
#' @noRd
.latents_factor_code <- function(loadings, variance_model, n_factors, correlated = FALSE) {
  letter <- function(value) if (identical(value, "equal")) "C" else "U"
  sprintf("%s%s%s-%d", letter(loadings),
          .latents_factor_variance_letters()[[variance_model]],
          if (correlated) "cor" else "", as.integer(n_factors))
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
#' one or `k` sets of `d` unique variances and, when the factors of a pattern
#' are correlated, `q(q - 1)/2` correlations.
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
  correlations <- if (factor$correlated) factor$n_factors * (factor$n_factors - 1L) / 2L else 0L
  as.integer(loadings + uniquenesses + correlations)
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
  if (factor$correlated) {
    return(.latents_correlated_maximize(scatter, weights, structure, min_variance,
                                        previous, steps))
  }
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
  # `NULL`, so absent, unless the factors are correlated.
  parameters$factor_covariances <- solved$factor_covariances
  parameters$factor_variances_one <- solved$factor_variances_one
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
  # Correlated factors have one sign for every profile, which the fit already
  # has (`.latents_correlated_orient()`).
  kept <- identical(factor$family, "clark") || factor$correlated
  lapply(seq_len(dim(loadings)[3L]), function(profile) {
    block <- unname(matrix(loadings[, , profile], d, q))
    if (kept) block else if (!is.null(factor$sets)) {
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
  if (factor$correlated) return(.latents_correlated_chart(structure, k, d))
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
    covariances, array(unlist(loadings, use.names = FALSE), c(d, chart$q, k)),
    object$factor_covariances)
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
  correlation_part <- if (identical(chart$form, "correlated"))
    list(.latents_correlated_encode(object, chart, factors))
  parts <- c(loading_part, correlation_part, uniqueness_part)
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
#'   `.multilpa_chart_map()` returns, and `parts`: each profile's `loadings`
#'   (d by q) and `uniquenesses`.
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
  # The loadings and unique variances of each profile, for a caller that
  # needs the factor model itself (R/factor-mixture-finish.R).
  parts <- list(loadings = loadings[chart$loadings_of],
                uniquenesses = uniquenesses[chart$uniqueness_of])
  if (!derivatives) return(list(sigma = sigma, parts = parts))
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
  list(sigma = sigma, jacobian = jacobian, parts = parts)
}

#' The names of q factors
#' @param q The number of factors.
#' @return A character vector, `"factor_1"`, `"factor_2"`, ...
#' @noRd
.latents_factor_names <- function(q) paste0("factor_", seq_len(q))

# ---------------------------------------------------------------------------
# The verb.

#' Fit a factor mixture model: latent profiles whose indicators share common
#' factors within each profile
#'
#' @description
#' `fmm()` fits a factor mixture model to continuous indicators. It is a latent
#' profile model in which, within each profile, the indicators are explained
#' by a few continuous common factors and a unique variance for each
#' indicator. The profiles describe differences in kind between people, and
#' the factors differences in degree within a profile. The model lies between
#' latent profile analysis ([lpa()]), which has profiles and no factors, and
#' factor analysis, which has factors and a single profile (Lubke and Muthén,
#' 2005).
#'
#' Two families of models are fitted, both described under *Models*. In a
#' mixture of factor analysers (McNicholas and Murphy, 2008), the default,
#' each profile has its own means and the factors describe how the indicators
#' correlate within it; this models correlated indicators within profiles
#' with few parameters. In the factor mixture models of Clark et al. (2013),
#' the profiles differ in the means and variances of the factors; in the more
#' restricted of them the profiles share one measurement model, so they can be
#' compared on the factor scale.
#'
#' A better fit with more profiles does not show that distinct groups exist.
#' Profiles can also reproduce a factor whose distribution is skewed or
#' otherwise not normal (Bauer and Curran, 2004). Compare the model with
#' factor analysis (one profile) and with latent profile models, as
#' [enumerate_fmm()] and [enumerate_lpa()] do.
#'
#' The same function fits factor mixtures of binary, ordinal and count
#' indicators ([fmm-categorical]), two-level models of people in clusters
#' ([fmm-two-level]), and models with covariates (*Covariates and structural
#' regressions*). With `distribution`, the factors and residuals of continuous
#' indicators have heavy tails, a skew or both instead of being normal
#' (*Distributions that are not normal*).
#'
#' @param data A data frame with one row per observation, holding the
#'   indicators and any covariate, cluster, weight or design columns.
#' @param vars Names of the indicator columns. Continuous indicators are
#'   numeric; binary, ordinal and count indicators are also named in
#'   `categorical`, `ordinal` or `count`. A list of character vectors of equal
#'   length gives repeated blocks of binary items, such as the same items on
#'   several occasions or rated by several raters, with a random effect for
#'   each block ([fmm-categorical]).
#' @param n_profiles Number of profiles (default 2). One profile gives the
#'   factor analysis model, as [stats::factanal()] fits it.
#' @param n_factors Number of factors within each profile (default 1). A
#'   number gives an exploratory model, in which every indicator loads on
#'   every factor; `d` indicators identify `q` such factors when
#'   `(d - q)^2 >= d + q`. Latent class
#'   factor analysis (FMM-1) is identified by the differences between the
#'   profiles instead, and needs at least `q + 1` profiles in an exploratory
#'   model; factors named by their indicators need two profiles when each
#'   indicator has one factor. A named list gives
#'   a confirmatory model: each element names the indicators of one factor, as
#'   in `list(cognition = c("a", "b", "c"), motivation = c("d", "e", "f"))`,
#'   and the other loadings are zero. The factors of a list are correlated
#'   (`factor_variances`). An indicator may belong to more than one factor. In
#'   an exploratory model of Clark et al. with two or more factors,
#'   the first indicators in `vars` set the scale of the factors, so put an
#'   indicator of each factor first; when they measure the same factor, the
#'   factors are nearly identical and the fit may not converge. Binary,
#'   ordinal and count indicators take both forms ([fmm-categorical]).
#' @param loadings Whether the loadings differ across profiles:
#'   * `"equal"` (default): the same loadings in every profile, so a factor
#'     measures the same thing in each;
#'   * `"varying"`: each profile has its own loadings;
#'   * `"rasch"`: for binary and ordinal indicators only, every loading is
#'     one, which gives a Rasch model in each profile.
#' @param variance_model Whether the unique variances differ across profiles:
#'   `"equal"` (default), the same in every profile, or `"varying"`, each
#'   profile its own. A mixture of factor analysers (the default
#'   `intercepts`, `factor_variances` `"equal"` or `"uncorrelated"`,
#'   continuous indicators, no covariates and no rotation) also takes four
#'   more restricted structures
#'   (McNicholas and Murphy, 2010), useful with many indicators:
#'   * `"isotropic"`: one unique variance for every indicator and profile;
#'   * `"isotropic_varying"`: one unique variance per profile, shared by its
#'     indicators;
#'   * `"proportional"`: each profile's unique variances are a multiple of
#'     one common set;
#'   * `"equal_volume"`: each profile has its own unique variances, with the
#'     same product in every profile.
#'
#'   Crossed with `loadings`, these are the twelve structures of the pgmm
#'   package: CCU, CUU, CCC, CUC, CCUU and CUCU with equal loadings, and UCU,
#'   UUU, UCC, UUC, UCUU and UUCU with varying loadings.
#' @param intercepts Whether the profiles differ in their indicator means or
#'   in their factor means:
#'   * `"varying"` (default): each profile has its own indicator means, and
#'     its factors have mean zero, as in a mixture of factor analysers;
#'   * `"equal"`: the profiles share the intercepts and differ in their factor
#'     means, the first profile's being zero. This needs `loadings =
#'     "equal"`, because factor means can be compared only on one scale.
#' @param factor_variances Whether the variances and covariances of the
#'   factors differ across profiles:
#'   * `"equal"` (default): the same in every profile. The factors of a list
#'     in `n_factors` are correlated, with the same correlations in every
#'     profile;
#'   * `"varying"`: each profile has its own variances and covariances;
#'   * `"zero"`: the factors have no variance within a profile, so the
#'     profiles are points on the factors (latent class factor analysis).
#'     This needs `intercepts = "equal"`;
#'   * `"uncorrelated"`: factors with variance one and correlations of zero in
#'     every profile. This needs a list of two or more factors in `n_factors`
#'     and `intercepts = "varying"`. A factor of two indicators is then
#'     refused when each indicator has its own unique variance: its two
#'     loadings are told apart from the unique variances only through its
#'     correlation with another factor. Give such a factor a third indicator.
#'
#'   With `intercepts = "varying"`, `"equal"` fixes the factor variances at
#'   one and estimates every loading; `"varying"` fixes the first loading of
#'   each factor at one and estimates the variances. When `loadings =
#'   "varying"` as well, each profile's loadings carry the scale of its
#'   factors, so for one factor, or for exploratory factors, the two give the
#'   same model in two parameterizations. For a list of two or more factors
#'   they do not: `"equal"` keeps one set of correlations for all profiles,
#'   and `"varying"` gives each profile its own.
#' @param ... Controls of the search, shared with [lpa()] and described in
#'   [multilpa()]: `n_starts` (default 30), `seed`, `max_iter`, `tol`,
#'   `min_variance` (the lower bound of every unique and factor variance),
#'   `missing` (`"fiml"` uses the rows with missing indicators), `weights`,
#'   `search` (default `"emEM"`), `n_screen`, `screen_iter`, `select_start`
#'   (default `"converged"`), `boundary` (default `"exclude"`),
#'   `acceleration`, `cores` and `finish` (default `TRUE`). The likelihood of
#'   a factor mixture model has many local maxima, and when variances differ
#'   across profiles it grows without bound as a profile of a few rows
#'   shrinks a variance to zero. EM stops a little short of a maximum, so
#'   with `finish = TRUE` each start that is run to the end is carried on to
#'   its maximum by a quasi-Newton search on the likelihood, and the
#'   reported start by Newton steps until the scores vanish; `converged` is
#'   that search's verdict, and `finish = FALSE` reports where EM stopped.
#'   A variance the search leaves all but on its bound, where the likelihood
#'   no longer changes, is put on the bound (a Heywood case: a unique or
#'   factor variance of zero), and EM is continued from there. A start that
#'   EM takes from the bound to a higher maximum away from it is reported at
#'   that maximum. A start that stays on the bound is set aside under the
#'   default `boundary = "exclude"`: in these models such maxima are usually
#'   a profile of a few rows whose variance has shrunk to zero, not a
#'   solution to interpret. With `boundary = "allow"` it remains a candidate,
#'   as in Mplus, and a fit that reports it names the variance (*Estimates at
#'   the edge of their range*). When every start ends on a bound, the best of
#'   them is reported with a warning.
#'   With three or more profiles, and neither `n_starts` nor `n_screen`
#'   given, a second pool of 350 random starts is screened and its best 20
#'   are run to the end beside the first 30. A start is a division of the
#'   rows into profiles, from which its loadings and variances follow; so
#'   that starts with the same division are not the same start, every
#'   other start of the second pool, and with one profile every start after
#'   the first, also moves the loadings and variances at random. The
#'   reported solution is the
#'   best converged start with no variance at its lower bound. Before
#'   reporting a model, refit it with more starts, such as `n_starts = 100`,
#'   and check in `get_results(fit, "starts")` that several starts reach the
#'   best log likelihood. Binary, ordinal and count indicators take the
#'   controls listed in [fmm-categorical]. A `distribution` other than
#'   `"normal"` also takes `df` and `skew` (*Distributions that are not
#'   normal*) and, of the controls above, `n_starts`, `seed`, `max_iter`,
#'   `tol`, `min_variance`, `missing`, `search`, `n_screen`, `screen_iter`,
#'   `select_start`, `boundary`, `acceleration` and `cores`.
#' @param categorical,ordinal,count Indicators that are binary (two
#'   categories, of any type), ordinal (an ordered factor or whole numbers) or
#'   counts. Naming any of them fits a factor mixture of such indicators
#'   ([fmm-categorical]), and every indicator must then be named in one of
#'   them.
#' @param profile_covariates Names of numeric columns, without missing
#'   values, that predict profile membership through a multinomial logit
#'   estimated together with the model, the last profile being the reference,
#'   as in [lpa()]. Continuous indicators only.
#' @param factor_regressions Regressions of the factors, each written
#'   `"factor ~ predictor + predictor"`. A predictor is a numeric column of
#'   `data` without missing values (a MIMIC model) or another factor (a
#'   structural regression among factors). A character vector gives effects
#'   equal across profiles. A list named by the terms, with values `"equal"`
#'   or `"varying"`, lets the `"varying"` ones differ across profiles, as in
#'   `list("f2 ~ f1" = "varying")`. Factors are called by the names in
#'   `n_factors`, or `factor_1`, `factor_2`, ... when `n_factors` is a
#'   number.
#' @param direct_effects Effects of covariates on indicators that do not pass
#'   through a factor, each written `"indicator ~ covariate"`, equal across
#'   profiles or, in a list, `"varying"`, as in `factor_regressions`.
#' @param rotation The rotation of an exploratory solution with two or more
#'   factors: `"none"` (default, the form in which the model is estimated),
#'   `"geomin"`, `"oblimin"`, `"varimax"` or `"target"`, or a list with the
#'   `method` and its settings. The loadings are then reported rotated, with
#'   standard errors, and the fit gains the tables `"factor_correlations"`
#'   and `"rotation"`. A model with binary, ordinal or count indicators is
#'   rotated in the same way and also gains the table `"standardized"`.
#'   [fmm-rotation] describes the forms and criteria. With `cluster` the
#'   factors of the person are rotated ([fmm-two-level]). Not available for
#'   latent class factor analysis (`factor_variances = "zero"`).
#' @param cluster `NULL` (default), or the column of `data` that names the
#'   cluster of every observation, such as the school of each student, for a
#'   two-level factor mixture ([fmm-two-level]). This is a model of the
#'   differences between clusters, with parameters of its own; it does not add
#'   cluster-robust standard errors to the one-level model.
#' @param n_group_classes With `cluster`, the number of classes of clusters.
#'   The default, 1, gives the clusters a continuous factor instead.
#' @param strata,fpc,subpopulation A complex sampling design, as in
#'   [multilpa()]. `strata` names the column of each row's stratum, `fpc` the
#'   column of each stratum's finite population correction (sampling
#'   fractions when all are at most 1, otherwise population sizes) and
#'   `subpopulation` the column marking the rows of the subpopulation to
#'   analyse (`TRUE` or 1). The model is estimated from those rows while every
#'   sampled row stays in the design. The estimates are those of the fit
#'   without the design, and the standard errors are design-based (robust
#'   only). Not available with `cluster` or the bootstrap. The standard
#'   errors of a `rotation` are design-based too.
#' @param replicate_weights,replicate_scale Replicate weights of a complex
#'   sample. `replicate_weights` names the columns holding one set of
#'   sampling weights per replicate, beside the full-sample `weights`, which
#'   are then required; [multilpa()] describes `replicate_scale` for each
#'   replication method. The model is refitted under each set of weights,
#'   starting from the estimates, and the standard errors come from the
#'   spread of the refits (`vcov_type = "replicate"` in [vcov()], [confint()]
#'   and [parameter_inference()]). Continuous indicators only, without
#'   covariates or `cluster`, and without `strata` or `fpc`
#'   (`subpopulation` is allowed). The standard errors of a `rotation` come
#'   from the replicate refits. A refit that fails stops the fit. Refits
#'   whose profiles overlap the fit's by less than 0.85 on average, because
#'   they reached another maximum or switched the profiles, are counted in a
#'   warning and kept.
#' @param group_covariates With `cluster` and `n_group_classes` of 2 or more,
#'   the names of numeric columns that predict the class of each cluster
#'   through a multinomial logit, such as the size of a school. Each must have
#'   one value per cluster, because it describes the cluster.
#' @param distribution The distribution of the factors and residuals within a
#'   profile, with the names [lpa()] uses:
#'   * `"normal"` (default): the models described above;
#'   * `"t"`: heavy tails. Each profile has degrees of freedom, and rows far
#'     from its centre count less in its estimates. Choose it when a few
#'     extreme rows would otherwise be given a small profile of their own;
#'   * `"skew_normal"`: a skew, a longer tail on one side, with tails as
#'     light as the normal ones;
#'   * `"skew_t"`: a skew and heavy tails.
#'
#'   A profile that is skewed or has heavy tails is often fitted by two or
#'   more normal profiles, so these distributions can give fewer profiles;
#'   compare the BIC of the fits (`get_results(fit, "information_criteria")`).
#'   The fit needs continuous indicators of one level and takes
#'   `profile_covariates`; it takes no other covariates, `rotation`, sampling
#'   design or restricted `variance_model`. *Distributions that are not
#'   normal* describes the model, the two controls `df` and `skew`, and how to
#'   read the estimates.
#'
#' @return A fitted model. For continuous indicators without covariates it
#'   has class `multilpa`, which every verb for an [lpa()] fit takes. Printing it shows the log likelihood, convergence, profile
#'   sizes and profile means. [get_results()] returns the tables of an
#'   [lpa()] fit and these:
#'   * `"loadings"`: one row per profile, indicator and factor, with the
#'     `loading` and its `standard_error`, in the form *Rotation* describes;
#'   * `"unique_variances"`: one row per profile and indicator, with the
#'     `unique_variance` and its `standard_error`;
#'   * for the models of Clark et al., `"intercepts"` (one row per profile and
#'     indicator) and `"factor_means"` (one row per profile and factor), each
#'     with its standard error;
#'   * for those models and for correlated factors, `"factor_covariances"`
#'     (one row per profile and pair of factors, a variance where `factor` and
#'     `with` are the same), with its standard error. Where the factor
#'     variances are fixed at one, the covariances are correlations;
#'   * `"profiles"` and `"covariances"`: the profile means and the
#'     covariances the model implies;
#'   * `"factor_scores"` and `"class_factor_scores"`: the factor scores of
#'     every row, described under *Factor scores and standardized estimates*;
#'   * `"standardized"` and `"r_squared"`: the standardized estimates and the
#'     explained variance of each indicator and regressed factor, by profile,
#'     with standard errors and confidence intervals.
#'
#'   A value that is fixed, such as a reference loading or the first
#'   profile's factor means, has no standard error. The factor tables take
#'   `vcov_type`: `"observed"` for standard errors from the observed
#'   information, or `"robust"` for sandwich errors (Mplus's MLR); a fit with
#'   `weights` uses `"robust"` by default.
#'
#'   With `profile_covariates`, `factor_regressions` or `direct_effects`, the
#'   fit has class `latents_fmm_structural`, with [print()], [summary()],
#'   [coef()], [vcov()], [logLik()], [nobs()], [plot()] (the loadings) and
#'   [as.data.frame()]. Its main table is `"coefficients"`: every free
#'   parameter with its estimate, standard error, test and confidence
#'   interval, the membership logits as for [lpa()]. It also has the factor
#'   tables above, `"factor_regressions"`, `"direct_effects"`,
#'   `"profile_probabilities"`, `"assignments"`, `"posteriors"`,
#'   `"entropy"`, `"information_criteria"`, `"fit"` and `"starts"`.
#'
#'   A fit with a `distribution` other than `"normal"` is of this kind, with
#'   or without covariates. Its `"coefficients"` include the skews and degrees
#'   of freedom, and it has two more tables: `"skews"`, one row per profile
#'   and skewed factor or indicator (`variable`) with the `skew` and its
#'   standard error, and `"degrees_of_freedom"`, one row per profile with
#'   `df`, its standard error, `estimated` (`FALSE` for a fixed value) and
#'   `at_bound` (`TRUE` when the estimate is 1 or 200, the ends of its range).
#'   It has no factor scores and no standardized estimates.
#'
#'   Fits of binary, ordinal or count indicators have class
#'   `latents_fmm_categorical` ([fmm-categorical]), and two-level fits class
#'   `latents_fmm_two_level` ([fmm-two-level]). These and the structural fits
#'   take [predict()] (posterior probabilities and the most likely profile of
#'   each row, for new data too except in two-level fits), [confint()] and
#'   [parameter_inference()] (Wald intervals from the observed or robust
#'   standard errors), and [compare_models()], which compares two fits of one
#'   class on their information criteria. The bootstrap and the verbs that
#'   refit [lpa()] fits do not take them.
#'
#'   The fit records its structure as a code followed by the number of
#'   factors. A mixture of factor analysers has the pgmm code of its loadings
#'   and unique variances, so `"CUU-2"` has equal loadings, unique variances
#'   that differ across profiles, and two factors. `cor` follows the letters
#'   when the factors of a list are correlated, and the indicators of each
#'   factor follow in parentheses, by their position in `vars`:
#'   `"CCUcor-2(1,2,3|4,5,6)"`. A model of Clark et al. has
#'   its number, with `R` when the unique variances differ across profiles,
#'   as in `"FMM2-1"`, `"FMM2E-1"` and `"FMM4R-2"`. A mixture of factor
#'   analysers counts its parameters as McNicholas and Murphy (2008) do: each
#'   loading matrix has `d q - q (q - 1) / 2` free values, because the
#'   factors can be rotated. A model of Clark et al. counts its free
#'   loadings, intercepts, factor means and factor covariances as Mplus does.
#'
#' @section Models:
#' Within profile `k`, the indicators are normal with mean `mu_k` and
#' covariance `Lambda_k Phi_k Lambda_k' + Psi_k`, where `Lambda_k` holds the
#' loadings, `Phi_k` the factor covariances and `Psi_k` the unique variances
#' on its diagonal. In a mixture of factor analysers the factors have mean
#' zero and variance one, and every profile has its own means `mu_k`. The
#' factors of a confirmatory model (a list in `n_factors`) are correlated:
#' `Phi_k` is one correlation matrix, the same in every profile. With equal
#' loadings this is the usual confirmatory model, one factor covariance matrix
#' for all profiles, with the scale of each factor set by its variance and not
#' by a reference loading. `factor_variances = "uncorrelated"` sets the
#' correlations to zero. Exploratory factors need no correlations, because a
#' rotation of the loadings gives the same covariances. With no
#' factors this is the latent profile model of [lpa()] with a diagonal
#' covariance.
#'
#' In the models of Clark et al. (2013), the means are
#' `mu_k = nu_k + Lambda_k alpha_k`, with intercepts `nu_k` and factor means
#' `alpha_k`. Their four models run from latent class factor analysis to
#' measurement that differs across profiles. FMM-2E is their FMM-2 with
#' factor covariances equal across profiles, a model they describe without
#' numbering it. Each model has unique variances equal across profiles;
#' `variance_model = "varying"` lets them differ and adds `R` to the code.
#'
#' | Model  | `intercepts` | `factor_variances` | `loadings`  | Factor means |
#' |--------|--------------|--------------------|-------------|--------------|
#' | FMM-1  | `"equal"`    | `"zero"`           | `"equal"`   | differ       |
#' | FMM-2  | `"equal"`    | `"varying"`        | `"equal"`   | differ       |
#' | FMM-2E | `"equal"`    | `"equal"`          | `"equal"`   | differ       |
#' | FMM-3  | `"varying"`  | `"varying"`        | `"equal"`   | zero         |
#' | FMM-4  | `"varying"`  | `"varying"`        | `"varying"` | zero         |
#'
#' FMM-1 asks whether the profiles are points on a continuum; FMM-2 and
#' FMM-2E whether people also vary around those points; FMM-3 and FMM-4
#' whether the indicators themselves work differently in each profile. With
#' the default intercepts and factor variances the model is a mixture of
#' factor analysers. FMM-4 with one factor or exploratory factors is the
#' mixture of factor analysers UCU; with a list of two or more factors it also
#' lets the factor correlations differ across profiles.
#'
#' @section Rotation:
#' Loadings are identified only up to a rotation of the factors. An
#' exploratory model is estimated, and by default reported, in one identified
#' form: loadings of zero above the diagonal for a mixture of factor
#' analysers, and one reference indicator per factor for the models of Clark
#' et al., so the order of `vars` decides the form. `rotation` reports an
#' exploratory model with two or more factors under a geomin, oblimin,
#' varimax or target rotation instead, with standard errors: a mixture of
#' factor analysers or a model of Clark et al. whose factors have variance,
#' with or without covariates or a sampling design, and a factor mixture of
#' binary, ordinal or count indicators. A
#' confirmatory model has no rotation. [fmm-rotation] describes the forms,
#' the criteria and their settings.
#'
#' @section Estimation and standard errors:
#' The model is estimated by the EM algorithm of the profile models,
#' accelerated by SQUAREM. For a mixture of factor analysers each M-step
#' alternates between the loadings and the unique variances (Ghahramani and
#' Hinton, 1997; McNicholas and Murphy, 2008), and with the correlations of
#' confirmatory factors, which are estimated as a free covariance matrix whose
#' scale is then moved into the loadings (parameter expansion; Liu et al.,
#' 1998). For the models of Clark et al.
#' it is an expectation-conditional maximization (Meng and Rubin, 1993) that
#' raises the likelihood in every cycle. Unique variances, and the variance
#' the factors give the indicators in each of its directions (the nonzero
#' eigenvalues of `Lambda Phi Lambda'`, the loadings times the factor
#' covariance times the loadings), are kept above `min_variance`; a
#' variance at that bound (a Heywood case) is held there, as *Estimates at the
#' edge of their range* describes. Mixtures
#' whose loadings or unique variances differ across profiles have spurious
#' maxima with a small profile of nearly collinear rows, so check the
#' profile sizes (`get_results(fit, "profile_probabilities")`) and the
#' starts. With two or more starts and profiles, the last start begins from
#' the profiles of [lpa()] with a full covariance matrix, which reaches maxima
#' that the other starts can miss; the starts table calls it `"lpa"`.
#'
#' Standard errors come from the observed information, or from the sandwich
#' with `vcov_type = "robust"` ([parameter_inference()]). The bootstrap
#' (`parameter_inference(fit, method = "bootstrap")`), [bootstrap_lrt()] and
#' [sensitivity()] refit the model with its own arguments. [plot()] plots the
#' profile means and the loadings.
#'
#' @section Estimates at the edge of their range:
#' Some estimates have no maximum inside their range: a unique variance or
#' a factor variance that goes to zero, a threshold or logit that goes to
#' infinity because a profile never (or always) gives an answer, a count
#' that is zero throughout a profile, a correlation of one between two
#' factors, and a profile without members. Every
#' kind of `fmm()` fit treats them alike.
#'
#' * The estimate stays where it is and has no standard error. The standard
#'   errors of the other parameters are computed with it fixed there, as
#'   Mplus computes them after it fixes such a parameter. They are too
#'   small if the estimate is at the edge only by chance.
#' * Two thresholds of a cumulative model meet when nobody in a profile gives
#'   the answer between them. It is their distance that is at its least value.
#'   The upper threshold is marked for it, but it is a finite number with a
#'   standard error, the one of the lower threshold.
#' * A warning names it, by indicator and profile, and so does the printed fit.
#'   The tables of estimates have a column `boundary`, which is `TRUE` in its
#'   row.
#' * Parameters that lose their meaning with it, such as the means of a
#'   profile without members, are held as well.
#' * With `intercepts = "equal"` a factor mean can go to infinity, when a
#'   profile always gives the same answers. Then the fit has no standard errors
#'   at all, and a warning says so.
#' * `converged` says only whether the maximum was reached; a fit can be
#'   converged and have an estimate at the edge.
#'
#' Such an estimate often means that the model asks for more than the data
#' hold: fewer profiles or factors, or a constraint across profiles
#' (`variance_model`, `loadings`), may remove it.
#'
#' A warning also says when a start that did not converge ended at a higher
#' log likelihood than the reported one. The reported fit is then perhaps not
#' the best one: fit the model again with a larger `max_iter`.
#'
#' @section Covariates and structural regressions:
#' Covariates enter in three places. `profile_covariates` predict which
#' profile a person belongs to. `factor_regressions` regress a factor on
#' covariates, a MIMIC model (Jöreskog and Goldberger, 1975), or on another
#' factor, a structural regression within each profile (Jedidi et al., 1997;
#' Arminger et al., 1999). `direct_effects` let a covariate affect an
#' indicator directly, beside its effect through the factor. The measurement
#' part is the model `loadings`, `intercepts`, `variance_model` and
#' `factor_variances` describe, and they mean what they mean without
#' covariates. Once a factor is regressed, its factor means become
#' intercepts.
#'
#' A factor regressed on another factor has a residual, uncorrelated with the
#' other factors. Its variance is estimated in a model of Clark et al. and
#' fixed at one with the default `intercepts` and `factor_variances`, where the
#' loadings carry the scale. The other factors covary freely, as in Mplus,
#' unless `factor_variances = "uncorrelated"`. Mplus uses equal intercepts by
#' default with covariates; User's Guide example 7.20 is
#' `n_factors = list(f1 = ..., f2 = ...)` with
#' `factor_regressions = list("f2 ~ f1" = "varying")`.
#'
#' Regressions among factors need factors named by their indicators
#' (`n_factors` a list) and may not form a loop. A model that no data could
#' identify is refused, such as a covariate's effect on a factor together
#' with direct effects on every indicator of that factor. Covariates must be
#' complete and not collinear. Intercepts and factor means are values at
#' covariate zero, so with equal intercepts and a direct effect that differs
#' across profiles, the equality holds at zero and the model changes with
#' the covariate's origin; centre the covariate to state it at the mean.
#' Missing indicators are handled with `missing = "fiml"`. `weights` are not
#' taken.
#'
#' The model without covariates is searched first, with `n_starts` starts
#' (default 30). The full model then has `ceiling(n_starts / 3)` starts,
#' each improved by a quasi-Newton method (`max_iter`, default 2000) and the
#' best finished by Newton steps (`tol`, default `1e-8`). A variance at
#' `min_variance` and a membership logit heading to infinity are held where
#' they are, and a warning names them (*Estimates at the
#' edge of their range*). An information matrix that does not identify the
#' parameters raises a warning and withholds the standard errors. Standard errors come from the observed
#' information or, with `vcov_type = "robust"`, the sandwich with the rows as
#' units. This sandwich is Mplus's MLR exactly; that of the other kinds of fit
#' is multiplied by `n / (n - 1)`.
#'
#' @section Distributions that are not normal:
#' With `distribution = "t"`, `"skew_normal"` or `"skew_t"` the factors and
#' residuals of a profile follow one multivariate skew-t distribution
#' (Azzalini and Capitanio, 2003, in the restricted form of Lee and McLachlan,
#' 2013), the model of Asparouhov and Muthén (2016) that Mplus fits with
#' `DISTRIBUTION = TDISTRIBUTION`, `SKEWNORMAL` and `SKEWT`. A row's factors
#' and residuals are normal variables plus `skew * |u|`, with `u` one standard
#' normal variable shared by them all, and the sum is divided by the square
#' root of one gamma variable with mean one that depends on the degrees of
#' freedom. Without skews this is the multivariate t distribution; without the
#' gamma variable it is the skew-normal.
#'
#' **Skew.** A skew of zero gives a symmetric distribution. A positive skew
#' gives a longer upper tail and a negative one a longer lower tail, in the
#' units of the factor or indicator; its size is read against the standard
#' deviation the variance parameter gives. `skew` in `...` says which part of
#' the model is skewed:
#' * `"factor"` (default, as in Mplus): each factor has a skew in each
#'   profile, and the indicators are skewed through their loadings. Choose it
#'   when the trait itself is skewed, as a symptom count is;
#' * `"indicators"`: each residual has a skew in each profile and the factors
#'   are symmetric. Choose it when single indicators are skewed, by a floor
#'   or ceiling for example.
#'
#' The indicators cannot tell a model with both apart from one with fewer
#' skews, so only one of the two is fitted. With `factor_variances = "zero"`
#' the factors do not vary and only `"indicators"` is available.
#'
#' **Degrees of freedom.** Small degrees of freedom give heavy tails; as they
#' grow the distribution approaches the normal (or skew-normal) one, and above
#' about 30 the two are hard to tell apart. `df` in `...` is `"varying"`
#' (default, as in Mplus: each profile has its own), `"equal"` (one value for
#' all profiles) or a number at which they are fixed. They are estimated
#' between 1 and 200. An estimate of 200 means that the profile has no heavy
#' tails: it is held there, a warning names it, and `distribution = "normal"`
#' or `"skew_normal"` fits as well with fewer parameters.
#'
#' **Reading the estimates.** The intercepts and factor means are locations
#' and the variances are scale parameters. They are the means and variances
#' only when the skew is zero and the degrees of freedom are large: a skewed
#' factor has its mean above (positive skew) or below its location, and heavy
#' tails make the variance larger than the scale parameter (by `df / (df - 2)`
#' without skew; the variance does not exist with 2 degrees of freedom or
#' fewer, nor the mean with 1). Loadings mean what they mean in a normal
#' model.
#'
#' **Estimation.** The log likelihood is maximized directly, as for models
#' with covariates. The normal model is fitted first with `n_starts` starts
#' (default 30), and the model itself has `ceiling(n_starts / 3)` starts from
#' it: the skews in the direction of the skewness of each profile, the same
#' with the skews of some profiles reversed, and random perturbations. The
#' likelihood of these models has more local maxima than the normal one, so
#' check in `get_results(fit, "starts")` that several starts reach the best log
#' likelihood, and raise `n_starts` when they do not. Rows with missing
#' indicators are used with `missing = "fiml"`. Standard errors come from the
#' observed information or, with `vcov_type = "robust"`, the sandwich.
#' [simulate()] draws data from the fitted model.
#'
#' @section Factor scores and standardized estimates:
#' A factor score is the expected value of a factor given the row's
#' indicators and covariates within a profile, the regression method
#' (Thomson, 1951), with its conditional standard deviation.
#' `"factor_scores"` gives one row per observation and factor: `score`
#' weights the scores of the profiles by the row's posterior probabilities,
#' as Mplus saves them, and `profile_score` is the score in the row's most
#' likely profile. `"class_factor_scores"` gives the score in every profile,
#' with the posterior probability of that profile. A row without observed
#' indicators has no score.
#'
#' `"standardized"` gives Mplus's three standardizations by profile:
#' `"stdyx"` divides by the model's standard deviations of the factors,
#' indicators and covariates, `"stdy"` by those of the factors and
#' indicators, and `"std"` by those of the factors only. A variance becomes
#' its share of the variable's variance, and a covariance of factors their
#' correlation. `"r_squared"` is the share of each indicator's and each
#' regressed factor's variance that the model explains. Their standard errors
#' come from the delta method.
#'
#' @references
#' Arminger, G., Stein, P., & Wittenberg, J. (1999). Mixtures of conditional
#' mean- and covariance-structure models. *Psychometrika, 64*, 475-494.
#'
#' Asparouhov, T., & Muthén, B. (2016). Structural equation models and mixture
#' models with continuous nonnormal skewed distributions. *Structural Equation
#' Modeling, 23*(1), 1-19. \doi{10.1080/10705511.2014.947375}
#'
#' Azzalini, A., & Capitanio, A. (2003). Distributions generated by
#' perturbation of symmetry with emphasis on a multivariate skew t
#' distribution. *Journal of the Royal Statistical Society: Series B, 65*(2),
#' 367-389. \doi{10.1111/1467-9868.00391}
#'
#' Bauer, D. J., & Curran, P. J. (2004). The integration of continuous and
#' discrete latent variable models: Potential problems and promising
#' opportunities. *Psychological Methods, 9*(1), 3-29.
#' \doi{10.1037/1082-989X.9.1.3}
#'
#' Clark, S. L., Muthén, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
#' R. J. (2013). Models and strategies for factor mixture analysis: An example
#' concerning the structure underlying psychological disorders. *Structural
#' Equation Modeling, 20*(4), 681-703. \doi{10.1080/10705511.2013.824786}
#'
#' Ghahramani, Z., & Hinton, G. E. (1997). *The EM algorithm for mixtures of
#' factor analyzers* (Technical Report CRG-TR-96-1). University of Toronto.
#'
#' Jedidi, K., Jagpal, H. S., & DeSarbo, W. S. (1997). Finite-mixture
#' structural equation models for response-based segmentation and unobserved
#' heterogeneity. *Marketing Science, 16*, 39-59.
#'
#' Jöreskog, K. G., & Goldberger, A. S. (1975). Estimation of a model with
#' multiple indicators and multiple causes of a single latent variable.
#' *Journal of the American Statistical Association, 70*, 631-639.
#'
#' Lee, S. X., & McLachlan, G. J. (2013). On mixtures of skew normal and skew
#' t-distributions. *Advances in Data Analysis and Classification, 7*(3),
#' 241-266. \doi{10.1007/s11634-013-0132-8}
#'
#' Liu, C., Rubin, D. B., & Wu, Y. N. (1998). Parameter expansion to
#' accelerate EM: The PX-EM algorithm. *Biometrika, 85*(4), 755-770.
#' \doi{10.1093/biomet/85.4.755}
#'
#' Lubke, G. H., & Muthén, B. (2005). Investigating population heterogeneity
#' with factor mixture models. *Psychological Methods, 10*(1), 21-39.
#' \doi{10.1037/1082-989X.10.1.21}
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. *Statistics and Computing, 18*(3), 285-296.
#' \doi{10.1007/s11222-008-9056-0}
#'
#' McNicholas, P. D., & Murphy, T. B. (2010). Model-based clustering of
#' microarray expression data via latent Gaussian mixture models.
#' *Bioinformatics, 26*, 2705-2712.
#'
#' Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
#' ECM algorithm: A general framework. *Biometrika, 80*, 267-278.
#'
#' Thomson, G. H. (1951). *The factorial analysis of human ability* (5th
#' ed.). University of London Press.
#' @seealso [enumerate_fmm()] to compare numbers of profiles, numbers of
#'   factors and structures; [lpa()] for profiles without factors;
#'   [fmm-categorical], [fmm-two-level] and [fmm-rotation] for the models and
#'   options those pages describe.
#' @examples
#' scores <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
#'             "self_regulation", "test_anxiety")
#' # A mixture of two factor analysers with one factor, the unique variances
#' # differing across profiles. Two starts keep the example short; an
#' # analysis needs the default 30 or more.
#' fit <- fmm(srl, scores, n_profiles = 2, variance_model = "varying",
#'            n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "loadings")
#'
#' # FMM-2: the profiles share the measurement model and differ in the mean
#' # and variance of the factor.
#' fmm2 <- fmm(srl, scores, n_profiles = 2, intercepts = "equal",
#'             factor_variances = "varying", n_starts = 2, seed = 1)
#' get_results(fmm2, "factor_means")
#' get_results(fmm2, "factor_covariances")
#' \donttest{
#' get_results(fmm2, "standardized")
#' head(get_results(fmm2, "factor_scores"))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(fmm2)
#'
#' # Membership predicted by a covariate, and the factor regressed on another
#' # covariate (simulated data).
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
#' get_results(mimic, "coefficients")
#'
#' # A skewed factor with heavy tails in each profile (simulated data). Six
#' # starts keep the example short.
#' set.seed(3)
#' group <- rbinom(rows, 1, 0.5)
#' trait <- 3 * group + (1.5 * abs(rnorm(rows)) + rnorm(rows)) /
#'   sqrt(rgamma(rows, 3, 3))
#' skewed <- data.frame(
#'   s1 = trait + rnorm(rows, sd = 0.7), s2 = 0.8 * trait + rnorm(rows, sd = 0.7),
#'   s3 = 0.7 * trait + rnorm(rows, sd = 0.7), s4 = 0.9 * trait + rnorm(rows, sd = 0.7))
#' heavy <- fmm(skewed, c("s1", "s2", "s3", "s4"), n_profiles = 2,
#'              intercepts = "equal", distribution = "skew_t", n_starts = 6, seed = 1)
#' get_results(heavy, "skews")
#' get_results(heavy, "degrees_of_freedom")
#' }
#' @export
fmm <- function(data, vars, n_profiles = 2, n_factors = 1,
                loadings = c("equal", "varying", "rasch"),
                variance_model = c("equal", "varying", "isotropic",
                                   "isotropic_varying", "proportional",
                                   "equal_volume"),
                intercepts = c("varying", "equal"),
                factor_variances = c("equal", "varying", "zero", "uncorrelated"), ...,
                categorical = character(), ordinal = character(),
                count = character(), profile_covariates = character(),
                factor_regressions = character(), direct_effects = character(),
                rotation = "none", cluster = NULL, n_group_classes = 1,
                strata = NULL, fpc = NULL, subpopulation = NULL,
                replicate_weights = NULL, replicate_scale = NULL,
                group_covariates = character(),
                distribution = c("normal", "t", "skew_normal", "skew_t")) {
  # R's own "argument is missing, with no default" names no verb and has no
  # class a caller can catch.
  .latents_require(
    "`fmm()` needs `data`, the data frame of the observations" = !missing(data),
    "`fmm()` needs `vars`, the names of the indicator columns" = !missing(vars))
  # Factors and residuals that are not normal (R/factor-mixture-distribution.R):
  # a model of continuous indicators of one level, refused beside the rest
  # before any of it is read.
  distribution <- .latents_match_arg(distribution, .lpa_distribution_choices(), "distribution")
  if (!identical(distribution, "normal")) {
    .fmd_refuse(distribution, c(
      "a sampling design (`strata`, `fpc`, `subpopulation`, `replicate_weights` or `replicate_scale`)" =
        !is.null(strata) || !is.null(fpc) || !is.null(subpopulation) ||
        !is.null(replicate_weights) || !is.null(replicate_scale),
      "`cluster` (a two-level factor mixture)" = !is.null(cluster),
      "`categorical`, `ordinal` or `count` indicators" =
        length(c(categorical, ordinal, count)) > 0L || is.list(vars),
      "`factor_regressions` or `direct_effects`" =
        length(factor_regressions) > 0L || length(direct_effects) > 0L,
      "`rotation`" = .latents_rotation_requested(rotation)))
  }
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
                                         c("equal", "varying", "zero", "uncorrelated"),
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
  # Without unique variances the thresholds, not the intercepts, are shared.
  .latents_check_uncorrelated(
    factor_variances, n_factors,
    if (length(c(categorical, ordinal, count)) > 0L) "varying" else intercepts)
  controls <- list(...)
  structural <- length(profile_covariates) > 0L || length(factor_regressions) > 0L ||
    length(direct_effects) > 0L
  if (is.null(cluster) && !identical(as.numeric(n_group_classes), 1)) {
    stop(errorCondition(paste(
      "`n_group_classes` are classes of the clusters of `cluster`; name their column."),
      class = "latents_bad_argument", call = NULL))
  }
  if (is.null(cluster) && length(group_covariates) > 0L) {
    stop(errorCondition(paste(
      "`group_covariates` predict the classes of the clusters of `cluster`; name their",
      "column, and give `n_group_classes` of 2 or more."),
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
      list(loadings = loadings, intercepts = intercepts, factor_variances = factor_variances,
           variance_model = variance_model),
      list(categorical = categorical, ordinal = ordinal, count = count),
      list(profile_covariates = profile_covariates, group_covariates = group_covariates,
           factor_regressions = factor_regressions, direct_effects = direct_effects),
      cluster, n_group_classes, logical(), controls, call, rotation = rotation))
  }
  .latents_factor_check_variance_model(
    variance_model,
    c("`categorical`, `ordinal` or `count` indicators" =
        length(c(categorical, ordinal, count)) > 0L,
      "`profile_covariates`, `factor_regressions` or `direct_effects`" = structural,
      "a `distribution` other than \"normal\"" = !identical(distribution, "normal"),
      "`intercepts = \"equal\"`" = identical(intercepts, "equal"),
      "`factor_variances` other than \"equal\" or \"uncorrelated\"" =
        !factor_variances %in% c("equal", "uncorrelated"),
      "`rotation`" = .latents_rotation_requested(rotation)))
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
                      controls, call, blocks = blocks, rotation = rotation))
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
                      controls, call, rotation = rotation, distribution = distribution))
  }
  if (!identical(distribution, "normal")) {
    return(.fms_entry(data, vars, n_profiles, n_factors,
                      list(loadings = loadings, variance_model = variance_model,
                           intercepts = intercepts, factor_variances = factor_variances),
                      character(), character(), character(), controls, call,
                      distribution = distribution))
  }
  allowed <- .latents_factor_controls()
  if (length(controls) > 0L &&
      (is.null(names(controls)) || any(!nzchar(names(controls))))) {
    stop(errorCondition("Every argument in `...` must be named.",
                        class = "latents_bad_argument", call = NULL))
  }
  # Whether each start is finished from its EM point by the quasi-Newton
  # search and the reported one by Newton steps (R/factor-mixture-finish.R).
  finish <- if ("finish" %in% names(controls)) controls[["finish"]] else TRUE
  if (!isTRUE(finish) && !isFALSE(finish)) {
    stop(errorCondition("`finish` must be TRUE or FALSE.",
                        class = "latents_bad_argument", call = NULL))
  }
  controls[["finish"]] <- NULL
  # A refit of a fit whose default search screened a second pool
  # (`.latents_fmm_refit_arguments()`) names that fit's `n_starts` and first
  # pool; it is the default search again while both are still those.
  replayed <- controls[[".second_pool"]]
  controls[[".second_pool"]] <- NULL
  replayed <- is.list(replayed) && !is.null(controls$n_starts) && !is.null(controls$n_screen) &&
    isTRUE(controls$n_starts == replayed$n_starts) &&
    isTRUE(controls$n_screen == replayed$n_screen)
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
  # The default search screens a second pool with three or more profiles
  # (`.latents_fmm_second_pool()`); a search that is given is run as given.
  second_pool <- replayed || (is.null(controls$n_starts) && is.null(controls$n_screen))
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
  .latents_rotation_check_reference(rotation, model$structure, n_profiles)
  arguments <- c(list(data = data, vars = vars, id = NULL,
                      n_profiles = n_profiles), controls,
                 list(.call = call, .factor_structure = model$structure,
                      .factor_finish = finish, .factor_second_pool = second_pool))
  plan <- .multilpa_quiet_single_level(do.call(.multilpa_setup, arguments, quote = TRUE))
  fit <- .latents_fmm_label(.multilpa_run_plan(plan, plan$cores), model$names)
  # Read by the refits of the bootstrap, bootstrap_lrt() and sensitivity().
  if (isFALSE(finish)) fit$factor_finish <- FALSE
  .latents_warn_unspanned_factors(fit)
  .fmm_warn_few_observations(fit$n_parameters, fit$n_informative %||% fit$n_observations)
  .latents_bound_warning(.latents_factor_bounds(fit), isTRUE(fit$converged))
  fit$passed_over <- .latents_plain_passed_over(fit)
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
#' (`.latents_fmm_code()`) unless a pattern identifies it from fewer
#' (`.latents_lcfa_pattern_identified()`), not by the Ledermann bound. The reference
#' indicators of an exploratory model are checked for collinearity.
#' @param data,vars The data and indicators.
#' @param n_profiles The number of profiles.
#' @param n_factors A count, or a named list of indicator sets.
#' @param switches `loadings`, `variance_model`, `intercepts` and
#'   `factor_variances`, matched.
#' @param check_profiles Whether a latent class factor analysis with too few
#'   profiles is refused; `FALSE` for enumerate_fmm(), whose candidates are
#'   each checked where they are fitted.
#' @return A list of `structure` (the code) and `names` (the factor names).
#' @noRd
.latents_fmm_structure <- function(data, vars, n_profiles, n_factors, switches,
                                   check_profiles = TRUE) {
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
    do.call(.latents_fmm_code, c(switches, list(
      n_factors = q, n_profiles = n_profiles, confirmatory = !is.null(factors$sets),
      check_profiles = check_profiles))),
    factors$sets)
  # A latent class factor analysis of factors named by their indicators is
  # checked with its pattern, here as where the model is fitted.
  if (check_profiles) .latents_require_lcfa_profiles(structure, n_profiles)
  if (is.null(factors$sets)) .latents_warn_collinear_references(data, vars, structure)
  list(structure = structure, names = factors$names)
}

#' The largest number of factors d indicators identify
#' @param d The number of indicators.
#' @return A single integer, possibly zero.
#' @noRd
.latents_factor_ledermann <- function(d) {
  q <- seq_len(d) - 1L
  as.integer(max(q[(d - q)^2 >= d + q]))
}

#' Refuse uncorrelated factors where they define no model of their own
#'
#' `factor_variances = "uncorrelated"` fixes the correlations of the factors
#' of a list at zero, their variances at one. An exploratory model has no
#' correlations to fix (a rotation of its loadings takes them up), a single
#' factor has none, and with equal intercepts the reference indicators set
#' the scale of the factors.
#' @param factor_variances,n_factors,intercepts As in [fmm()], matched.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_check_uncorrelated <- function(factor_variances, n_factors, intercepts) {
  if (!identical(factor_variances, "uncorrelated")) return(invisible(NULL))
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!is.list(n_factors) || length(n_factors) < 2L) {
    refuse(paste(
      "`factor_variances = \"uncorrelated\"` belongs to a confirmatory model with two",
      "or more factors: name the indicators of each in `n_factors`, a list. A",
      "single factor has no correlations, and those of an exploratory model",
      "depend on its rotation."))
  }
  if (!identical(intercepts, "varying")) {
    refuse(paste(
      "`factor_variances = \"uncorrelated\"` is fitted with `intercepts = \"varying\"`.",
      "With equal intercepts use \"equal\" or \"varying\"."))
  }
  invisible(NULL)
}

#' Name the factors and profiles of a factor-analyser fit's arrays
#' @param fit A fit with a factor-analyser structure.
#' @param factor_names The factor names.
#' @return The fit, its `loadings` and `factor_covariances` labelled.
#' @noRd
.latents_fmm_label <- function(fit, factor_names) {
  fit <- .latents_correlated_orient(fit)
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
  # Factors named by their indicators: a pattern can identify the loadings
  # where the factor means span fewer dimensions than there are factors
  # (`.latents_lcfa_pattern_identified()`), so the fitted mean differences
  # are asked directly whether they determine every loading and factor mean.
  if (!is.null(factor$sets)) {
    layout <- .latents_factor_layout(factor, d)
    loadings <- matrix(fit$loadings[, , 1L], d)
    centred <- sweep(parts$factor_means, 2L, parts$factor_means[1L, ])
    jacobian <- .latents_lcfa_jacobian(layout, loadings, t(centred[-1L, , drop = FALSE]))
    size <- sqrt(colSums(jacobian^2))
    spanned <- all(size > 0) && min(svd(sweep(jacobian, 2L, size, "/"), nu = 0L,
                                        nv = 0L)$d) > 1e-6
    if (spanned) return(invisible(NULL))
    warning(warningCondition(paste(
      "The profiles' factor means do not determine every loading of this latent",
      "class factor analysis (a factor with the same mean in every profile, or",
      "too few profiles for an indicator of several factors): the likelihood",
      "does not depend on those loadings, and they are the values EM started",
      "from. Fit fewer factors or more profiles."),
      class = "latents_unidentified", call = NULL))
    return(invisible(NULL))
  }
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
  frame$boundary <- key %in% .latents_edge_names(x, .latents_factor_edge(x))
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
  edge <- .latents_factor_edge(x)
  at_edge <- .latents_at_edge(edge$rows %||% .latents_bound_rows(), "unique variance",
                              frame$profile, frame$indicator)
  if (!.latents_factor_diagonal_model(factor$variance_model)) {
    # The unique variances are functions of fewer coordinates
    # (R/factor-mixture-pgmm.R).
    frame$standard_error <- .latents_factor_unique_errors(
      x, frame, .latents_factor_covariance(x, data, vcov_type))
    frame$standard_error[at_edge] <- NA_real_
    frame$boundary <- at_edge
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
  frame$boundary <- at_edge | key %in% .latents_edge_names(x, edge)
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
  errors <- .latents_errors_of(diag(covariance))
  # A parameter held at the edge of its range has no standard error.
  errors[.latents_edge_names(x, .latents_factor_edge(x))] <- NA_real_
  errors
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
  # With parameters at the edge, every coordinate: zero for the held ones
  # (R/factor-mixture-bounds.R).
  attr(inference, "covariance_full") %||% attr(inference, "covariance_unconstrained")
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
  c(list(vars = vars, n_profiles = x$n_profiles, n_factors = n_factors,
       loadings = sharing(factor$loadings_shared),
       variance_model = factor$variance_model %||% sharing(factor$uniqueness_shared),
       intercepts = sharing(factor$intercepts_shared),
       factor_variances = if (!identical(factor$family, "mfa")) factor$factor_variances else
         if (!is.null(factor$sets) && factor$n_factors > 1L && !factor$correlated)
           "uncorrelated" else "equal",
       min_variance = x$min_variance, missing = x$missing %||% "error",
       weights = x$weights, search = x$search %||% "kmeans",
       select_start = x$select_start %||% "likelihood",
       boundary = x$boundary_policy %||% "allow",
       acceleration = x$acceleration %||% "squarem",
       finish = !isFALSE(x$factor_finish)),
    # The second pool of the default search, which fmm() screens again when
    # the refit has the fit's own `n_starts` and first pool.
    if (!is.null(x$second_pool)) {
      list(.second_pool = list(n_starts = as.integer(x$n_starts),
                               n_screen = as.integer(x$second_pool$after)))
    })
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
#'   `loadings = "rasch"`). `variance_model` and `factor_variances = "zero"`
#'   are refused.
#'
#'   Several factors. `n_factors = 2` (or more) fits an exploratory model,
#'   in which every indicator loads on every factor. A list fits a
#'   confirmatory model, in which each indicator loads only on the factors
#'   that name it: `n_factors = list(f1 = c("u1", "u2", "u3"), f2 = c("u4",
#'   "u5", "u6"))`. The other arguments keep their meaning. With
#'   `factor_variances = "equal"` the factors have unit variances; in a
#'   confirmatory model they share one correlation matrix across profiles,
#'   and in an exploratory model they are uncorrelated. With `"varying"` each
#'   profile has its own factor covariance matrix, and the first indicator of
#'   each factor has a loading of one. `"uncorrelated"` fixes the correlations
#'   of a confirmatory model at zero. `loadings = "rasch"` needs the list.
#'   `intercepts = "equal"` frees the factor means in every profile but the
#'   first. [get_results()] gives the factor variances and covariances as
#'   `"factor_covariances"`, and the loadings, factor means and factor scores
#'   have a row for each factor.
#'
#'   The loadings of an exploratory model are reported in the form in which
#'   they are estimated, which is chosen for computing and not for reading.
#'   `rotation` reports them under a geomin, oblimin, varimax or target
#'   rotation instead, with standard errors, together with the factor means,
#'   factor covariances and factor scores of the rotated factors
#'   ([fmm-rotation]).
#'
#'   The factors are integrated out by adaptive Gauss-Hermite quadrature (Liu
#'   & Pierce, 1994), and the number of points is raised until the log
#'   likelihood no longer changes; `"fit"` reports the points used per
#'   factor. The search does not run EM here: from each start it runs
#'   quasi-Newton steps on the marginal likelihood, within the bound of
#'   `min_variance`, and Newton steps finish it as with one factor; the
#'   iterations that `screen_iter` and `max_iter` count are those
#'   quasi-Newton steps, as they are with blocks of repeated items. A fit
#'   takes longer than with one factor: minutes for a few
#'   thousand rows. From ten factors on, or by choice, `integration_points =
#'   "montecarlo"` integrates by simulation instead. If a loading grows
#'   without bound, which happens in small samples with few indicators per
#'   factor, the integral cannot be settled: the fit warns and is reported as
#'   not converged. With several factors the response table is asked whether
#'   it can tell the parameters apart when it has up to 4096 cells (two
#'   factors) or 1024 (three or four); it is not asked with five or more
#'   factors, nor with a count indicator. A model that was not asked is
#'   fitted, and `identification_checked` in the fit is `FALSE`. Such a
#'   model can have parameters that the data cannot determine (a factor of
#'   two indicators that is uncorrelated with the others has one): missing or
#'   very large standard errors, and starts that reach the same log
#'   likelihood with different estimates, are its signs. Blocks of repeated
#'   items take one factor only.
#'
#'   With few indicators per factor the likelihood has two kinds of maxima.
#'   In one the profiles are the groups of respondents. In the other the
#'   factors take up the differences between the groups, and the factor
#'   correlation comes out with the wrong sign. Half of the starts therefore
#'   begin from a latent class solution, which leads the search to the first
#'   kind; with `intercepts = "equal"` the profiles differ in their factor
#'   means instead, and every start is random. In samples of a thousand or two the second kind is now and then
#'   the slightly higher maximum, and the default search does not report it:
#'   a fit with more starts (`n_starts`, `n_screen`) shows whether there is
#'   one.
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
#'   Where two profiles have the same parameters the model is the one with a
#'   profile fewer, and the likelihood does not change with how people are
#'   split between the two, so a search can stop there. A search that ends
#'   with every threshold, loading, factor mean and log factor variance of two
#'   profiles within `1e-3` of each other (with several factors, their factor
#'   correlations too) is reported with a warning: the fit
#'   is a boundary fit, marked `coincident_profiles` in its `"fit"` table, and
#'   has no Wald standard errors. Fit fewer profiles, or search from more
#'   starts.
#'
#'   The intervals are Wald intervals, and with blocks the data can say
#'   little about a threshold or a variance, so in samples of moderate size
#'   the standard errors from the observed information are somewhat too
#'   small. In 1000 samples at each of four sizes (four blocks of two items,
#'   Rasch loadings) they averaged 0.94 of the standard deviation of the
#'   estimates with 2000 subjects, 0.96 with 4000, 0.97 with 8000 and 0.99
#'   with 32000, and the 95% intervals covered the generating values in
#'   0.935, 0.944, 0.946 and 0.948 of the samples on average; for single
#'   parameters, in 0.90 to 0.96 with 2000 subjects and in 0.94 to 0.96 with
#'   32000. The intervals of the sandwich (`vcov_type = "robust"`) covered in
#'   0.95 on average at every size (0.92 to 0.97 for single parameters with
#'   2000 subjects), and the likelihood ratio test of the generating values
#'   rejected in 0.055 of the samples of 2000 subjects at the 5% level. The
#'   shortfall belongs to the sample size and not to the computation: Mplus
#'   and randomLCA give the same standard errors on the same data. With 2000
#'   subjects a threshold ran off without bound in 7 of the 1000 samples,
#'   where a profile is estimated to answer an item in one way only; such a
#'   fit is reported as a boundary fit, that threshold without a Wald
#'   standard error, and these samples are left out of the figures above.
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
#'   in a profile) and a factor variance on `min_variance`
#' are at the edge of their range: they are held there without a standard
#' error, and the other parameters have theirs conditional on that ([fmm()],
#' section Estimates at the edge of their range). A count mean of zero in a
#' profile is treated in the same way. With several factors that have their
#' own variances, `min_variance` is the least variance of each factor on its
#' own, in whichever order the factors are given. Two factors correlated at
#' one are at the edge as well: a factor counts as explained by the others
#' when they leave it less than the share `min_variance` of its variance. The
#' correlation is then held, and the variances of the factors keep their
#' standard errors.
#' A
#'   model of categorical and ordinal indicators whose parameters the
#'   response table cannot tell apart is refused with an error
#'   (tables of up to 4096 cells are judged, by the rank of the Jacobian of
#'   their probabilities). The controls in `...` are `n_starts` (default 4)
#'   and `n_screen` (default `5 * n_starts`) random starts screened by
#'   `screen_iter` (default 10) EM iterations, Mplus's `STARTS = 20 4` and
#'   `STITERATIONS = 10` (raise them for a model that will be reported, and
#'   check that the best log likelihood is replicated in
#'   `get_results(fit, "starts")`); `seed`, `max_iter` (the most iterations of a
#'   start, default 1000: EM iterations with one factor, quasi-Newton steps
#'   with several factors and with blocks; `0` evaluates the starts and moves
#'   nothing), `tol`
#'   (the largest score per observed value at a maximum, default `1e-8`: the
#'   Newton steps stop below it), `min_variance`
#'   (the lower bound of each factor's variance, default `1e-4`), `missing`
#'   (`"fiml"` integrates missing responses out), `ordinal_model` and
#'   `select_start`; with several factors also `integration_points`. The
#'   fit, of class `latents_fmm_categorical`, has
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
#' @references
#' Beath, K. J. (2017). randomLCA: An R package for latent class with random
#' effects analysis. *Journal of Statistical Software, 81*(13), 1-25.
#'
#' Bock, R. D., & Aitkin, M. (1981). Marginal maximum likelihood estimation
#' of item parameters: Application of an EM algorithm. *Psychometrika, 46*,
#' 443-459.
#'
#' Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#' *Biometrika, 81*(3), 624-629. \doi{10.1093/biomet/81.3.624}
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
#' Trefethen, L. N., & Weideman, J. A. C. (2014). The exponentially
#' convergent trapezoidal rule. *SIAM Review, 56*, 385-458.
#' @examples
#' \donttest{
#' # A random-effect latent class model (Qu, Tan and Kutner, 1996) of six
#' # simulated binary answers: thresholds in each profile, and one factor with
#' # loadings shared across profiles.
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
#' @return Nothing; this page documents [fmm()].
#' @seealso [fmm()]
#' @name fmm-categorical
NULL
