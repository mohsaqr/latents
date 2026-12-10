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
#' @return `NULL` when `structure` is not a factor-analyser code; otherwise a
#'   list with `code` (pgmm's three letters), `loadings_shared`,
#'   `uniqueness_shared` and `n_factors`.
#' @noRd
.latents_factor_structure <- function(structure) {
  if (!is.character(structure) || length(structure) != 1L || is.na(structure) ||
      !grepl("^[CU][CU]U-[0-9]+$", structure)) {
    return(NULL)
  }
  code <- substr(structure, 1L, 3L)
  list(code = code,
       loadings_shared = startsWith(code, "C"),
       uniqueness_shared = substr(code, 2L, 2L) == "C",
       n_factors = as.integer(sub("^[CU][CU]U-", "", structure)))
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
  sprintf("%s%sU-%d", letter(loadings), letter(variance_model), as.integer(n_factors))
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
#' `dq - q(q - 1)/2` free values, and one or `k` sets of `d` unique variances.
#' @param structure A factor-analyser code.
#' @param k,d Profiles and indicators.
#' @return A single integer.
#' @noRd
.latents_factor_parameters <- function(structure, k, d) {
  factor <- .latents_factor_structure(structure)
  stopifnot("`structure` must be a factor-analyser code" = !is.null(factor))
  loadings <- .latents_factor_free_loadings(d, factor$n_factors) *
    if (factor$loadings_shared) 1L else k
  uniquenesses <- d * if (factor$uniqueness_shared) 1L else k
  as.integer(loadings + uniquenesses)
}

#' The unique variances of a set of covariance matrices and loadings
#' @param covariances A d by d by k array.
#' @param loadings A d by q by k array.
#' @return A k by d matrix.
#' @noRd
.latents_factor_uniquenesses <- function(covariances, loadings) {
  d <- dim(covariances)[1L]
  k <- dim(covariances)[3L]
  q <- dim(loadings)[2L]
  matrix(vapply(seq_len(k), function(profile) {
    block <- matrix(loadings[, , profile], d, q)
    diag(matrix(covariances[, , profile], d, d)) - rowSums(block^2)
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
  axes <- function(block) {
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
  new_loadings <- if (q == 0L) {
    rep(list(matrix(0, d, 0L)), k)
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
  uniquenesses <- if (factor$uniqueness_shared) {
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
#' to a positive number.
#'
#' @param loadings A d by q matrix.
#' @return The rotated d by q matrix, with exact zeros above the diagonal.
#' @noRd
.latents_factor_canonical <- function(loadings) {
  q <- ncol(loadings)
  rotated <- if (q == 1L) loadings else {
    decomposition <- qr(t(loadings[seq_len(q), , drop = FALSE]))
    loadings %*% qr.Q(decomposition)
  }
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
  lapply(seq_len(dim(loadings)[3L]), function(profile) {
    .latents_factor_canonical(matrix(loadings[, , profile], d, q))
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
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  map <- function(shared) if (shared) rep(1L, k) else seq_len(k)
  positions <- which(lower.tri(matrix(0, d, q), diag = TRUE), arr.ind = TRUE)
  loading_rows <- if (factor$loadings_shared) 1L else k
  uniqueness_rows <- if (factor$uniqueness_shared) 1L else k
  widths <- c(loadings = loading_rows * nrow(positions),
              uniquenesses = uniqueness_rows * d)
  list(structure = structure, form = "factor", k = k, d = d, q = q,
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
  uniqueness_part <- lapply(seq_len(chart$uniqueness_rows), function(row) {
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

#' Fit a mixture of factor analysers, a latent profile model whose indicators
#' share common factors within each profile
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
#' profile.
#'
#' Within profile `k` the indicators are normal with mean `mu_k` and covariance
#' `Lambda_k Lambda_k' + Psi_k`, with `n_factors` factors of mean zero and
#' variance one, `Lambda_k` the loadings and `Psi_k` the diagonal matrix of
#' unique variances. With no factors this is the latent profile model of
#' [lpa()] with a diagonal covariance; with one profile it is the maximum
#' likelihood factor analysis of [stats::factanal()].
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns, all numeric.
#' @param n_profiles Number of profiles; a positive integer.
#' @param n_factors Number of factors within each profile; a positive integer
#'   below the number of indicators small enough for the factor model to be
#'   identified (the Ledermann bound, `(d - q)^2 >= d + q` for `d` indicators
#'   and `q` factors).
#' @param loadings `"equal"` (default), the same loadings in every profile, or
#'   `"varying"`, each profile its own.
#' @param variance_model `"equal"` (default), the same unique variances in
#'   every profile, or `"varying"`, each profile its own.
#' @param ... Fitting controls shared with [lpa()] and documented in
#'   [multilpa()]: `n_starts` (default 10), `seed`, `max_iter`, `tol`,
#'   `min_variance` (the lower bound on every unique variance), `missing`,
#'   `weights`, `search`, `n_screen`, `screen_iter`, `select_start`,
#'   `boundary`, `acceleration` and `cores`. Other arguments are refused.
#' @return A fitted model of class `multilpa`, which every verb for an
#'   [lpa()] fit takes. Printing it shows the log likelihood, convergence,
#'   profile sizes and profile means. [get_results()] returns the tables by
#'   name, those of an [lpa()] fit with a full covariance and two more:
#'   * `"loadings"`: one row per profile, indicator and factor (`profile`,
#'     `indicator`, `factor`, `loading`, `standard_error`), the loadings in
#'     canonical form (see *Rotation*);
#'   * `"unique_variances"`: one row per profile and indicator (`profile`,
#'     `indicator`, `unique_variance`, `standard_error`);
#'   * `"profiles"` and `"covariances"`: the profile means and the covariances
#'     the loadings and unique variances imply;
#'   * `"profile_probabilities"`, `"assignments"`, `"classification"`,
#'     `"information_criteria"` and `"starts"`, as for [lpa()].
#'
#'   The covariance structure is recorded as pgmm's code for the loadings and
#'   unique variances (`C` equal, `U` varying, then `U` for a diagonal `Psi`)
#'   followed by the number of factors: `"CUU-2"` is equal loadings, unique
#'   variances varying across profiles and two factors. The number of
#'   parameters is McNicholas and Murphy's: `d q - q (q - 1) / 2` per loading
#'   matrix and `d` per set of unique variances, besides the means and the
#'   profile proportions.
#' @section Rotation:
#'   Loadings are identified only up to a rotation of the factors. They are
#'   reported, and their standard errors computed, in one canonical form: the
#'   first indicator loads on the first factor only, the second on the first
#'   two, and so on (zeros above the diagonal), and each factor's sign makes
#'   its loadings sum to a positive number. The order of `vars` therefore
#'   decides the rotation when there are two or more factors. Equal loadings
#'   share one canonical form. The implied covariances, the likelihood and the
#'   profiles do not depend on the rotation.
#' @section Estimation:
#'   The EM algorithm of the profile models, with an M-step of alternating
#'   conditional maximization cycles for the loadings and unique variances
#'   (Ghahramani & Hinton, 1997; McNicholas & Murphy, 2008), accelerated by
#'   SQUAREM. Unique variances are bounded below by `min_variance`; a unique
#'   variance on its bound (a Heywood case) is reported by a `latents_boundary`
#'   warning. Mixtures with profile-specific unique variances have spurious
#'   maxima with a small profile of nearly collinear rows; check
#'   `get_results(fit, "profile_probabilities")` and the starts.
#'
#'   Standard errors are Wald errors from the observed information
#'   ([parameter_inference()], `vcov_type = "robust"` for sandwich errors) in
#'   the canonical loadings and log unique variances. The bootstrap,
#'   [bootstrap_lrt()] and [sensitivity()], which refit the model, are not yet
#'   available for these fits.
#' @section Conditions:
#'   Errors: `latents_bad_argument` for an argument outside its range, a
#'   non-numeric indicator, `n_factors` not below the number of indicators,
#'   or a control `fmm()` does not take; `latents_unidentified` for a number
#'   of factors above the Ledermann bound. The fitting conditions are those of
#'   [lpa()].
#' @references
#' Ghahramani, Z., & Hinton, G. E. (1997). *The EM algorithm for mixtures of
#' factor analyzers* (Technical Report CRG-TR-96-1). University of Toronto.
#'
#' Lubke, G. H., & Muthen, B. (2005). Investigating population heterogeneity
#' with factor mixture models. *Psychological Methods, 10*, 21-39.
#'
#' McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.
#'
#' McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
#' models. *Statistics and Computing, 18*, 285-296.
#' @seealso [lpa()] for profiles without factors.
#' @examples
#' set.seed(1)
#' fit <- fmm(srl, c("cognitive_strategies", "intrinsic_value",
#'                   "self_efficacy", "self_regulation", "test_anxiety"),
#'            n_profiles = 2, n_factors = 1, variance_model = "varying")
#' fit
#' get_results(fit, "loadings")
#' get_results(fit, "unique_variances")
#' @export
fmm <- function(data, vars, n_profiles = 2, n_factors = 1,
                loadings = c("equal", "varying"),
                variance_model = c("equal", "varying"), ...) {
  call <- match.call()
  .latents_check_data_frame(data, substitute(data))
  loadings <- .latents_match_arg(loadings, c("equal", "varying"), "loadings")
  variance_model <- .latents_match_arg(variance_model, c("equal", "varying"),
                                       "variance_model")
  .latents_require(
    "`vars` must be a character vector of column names" =
      is.character(vars) && length(vars) >= 1L && !anyNA(vars),
    "Every column in `vars` must be in `data`" = all(vars %in% names(data)),
    "`vars` must name numeric columns: fmm() fits continuous indicators" =
      all(vapply(data[vars], is.numeric, logical(1))),
    "`n_profiles` must be a positive integer" =
      is.numeric(n_profiles) && length(n_profiles) == 1L && is.finite(n_profiles) &&
      n_profiles >= 1 && n_profiles == floor(n_profiles),
    "`n_factors` must be a positive integer" =
      is.numeric(n_factors) && length(n_factors) == 1L && is.finite(n_factors) &&
      n_factors >= 1 && n_factors == floor(n_factors),
    "`n_factors` must be below the number of indicators" =
      n_factors < length(vars))
  d <- length(vars)
  if ((d - n_factors)^2 < d + n_factors) {
    stop(errorCondition(sprintf(paste(
      "%d factors are not identified by %d indicators: a factor model needs",
      "(d - q)^2 >= d + q (the Ledermann bound), which allows at most %d."),
      as.integer(n_factors), d, .latents_factor_ledermann(d)),
      class = "latents_unidentified", call = NULL))
  }
  controls <- list(...)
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
  structure <- .latents_factor_code(loadings, variance_model, n_factors)
  arguments <- c(list(data = data, vars = vars, id = NULL,
                      n_profiles = n_profiles), controls,
                 list(.call = call, .factor_structure = structure))
  plan <- .multilpa_quiet_single_level(do.call(.multilpa_setup, arguments, quote = TRUE))
  fit <- .multilpa_run_plan(plan, plan$cores)
  dimnames(fit$loadings) <- list(fit$continuous, .latents_factor_names(n_factors),
                                 paste0("profile_", seq_len(fit$n_profiles)))
  fit$call <- call
  .latents_keep_data(fit, data)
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
.latents_loadings_frame <- function(x, data = NULL) {
  .latents_require_factor_fit(x)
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
  errors <- .latents_factor_errors(x, data)
  shared <- .latents_factor_structure(x$covariance_structure)$loadings_shared
  key <- .multilpa_parameter_names(data.frame(
    level = "measurement", parameter = "loading",
    outcome = if (shared) "shared" else paste0("profile_", frame$profile),
    term = .latents_term(frame$indicator, frame$factor)))
  frame$standard_error <- if (is.null(errors)) NA_real_ else unname(errors[key])
  frame
}

#' The unique-variance table of a mixture of factor analysers
#' @param x A fitted model with a factor-analyser structure.
#' @param data `NULL`, or the data for the standard errors.
#' @return One row per profile and indicator.
#' @noRd
.latents_unique_variance_frame <- function(x, data = NULL) {
  .latents_require_factor_fit(x)
  vars <- .multilpa_continuous_names(x)
  loadings <- .latents_factor_loadings(x)
  d <- length(vars)
  uniquenesses <- .latents_factor_uniquenesses(
    array(unlist(.multilpa_fitted_blocks(x), use.names = FALSE), c(d, d, x$n_profiles)),
    array(unlist(loadings, use.names = FALSE), c(d, ncol(loadings[[1L]]), x$n_profiles)))
  frame <- data.frame(profile = rep(seq_len(x$n_profiles), each = d),
                      indicator = rep(vars, times = x$n_profiles),
                      unique_variance = as.vector(t(uniquenesses)),
                      stringsAsFactors = FALSE)
  errors <- .latents_factor_errors(x, data)
  shared <- .latents_factor_structure(x$covariance_structure)$uniqueness_shared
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
#' @return A named numeric vector, or `NULL`.
#' @noRd
.latents_factor_errors <- function(x, data) {
  inference <- if (!is.null(data)) .latents_inference(x, data) else {
    refusals <- c("latents_boundary_fit", "latents_no_converge",
                  "latents_singular_information", "latents_unsupported_inference",
                  "latents_incomplete_fit", "latents_bad_inference_data")
    tryCatch(.latents_inference(x, NULL), error = function(condition) {
      if (!inherits(condition, refusals)) stop(condition)
      .multilpa_notice(sprintf(
        "No standard errors in this table: %s", conditionMessage(condition)),
        class = "latents_no_standard_errors")
      NULL
    })
  }
  if (is.null(inference)) return(NULL)
  covariance <- attr(inference, "covariance_unconstrained")
  sqrt(pmax(diag(covariance), 0))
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
