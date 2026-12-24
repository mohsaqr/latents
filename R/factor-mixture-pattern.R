# Confirmatory factor patterns for fmm(): which indicators load on which
# factor.
#
# `fmm(n_factors = list(...))` names, for every factor, the indicators that
# load on it; every other loading is zero. The first indicator of each factor
# is its reference: in Clark et al.'s (2013) models its loading is one and the
# factors have a free covariance matrix (correlated factors), as in Mplus's
# `F BY y1@1 y2 y3`; in a mixture of factor analysers the factors have
# variance one and every loading in the pattern is free. Two or more such
# factors share one correlation matrix (R/factor-mixture-correlated.R), unless
# `factor_variances = "uncorrelated"` fixes the correlations at zero
# (McNicholas & Murphy, 2008).
#
# The pattern travels inside the structure code, so that every function keyed
# on the code (the parameter count, the M-step, the chart of the Wald
# inference, the refits) reads it without a new field: the indicators of each
# factor by their position among the continuous indicators, the reference
# first, factors separated by "|", as in "FMM2-2(1,2,3|4,5,6)". A code without
# the parenthesis is the exploratory model of R/factor-mixture.R and
# R/factor-mixture-clark.R, unchanged.

#' The indicator sets of a factor-analyser structure code
#' @param structure A structure code.
#' @return `NULL` for an exploratory code; otherwise a list of integer vectors,
#'   one per factor, the reference first.
#' @noRd
.latents_factor_sets <- function(structure) {
  if (!grepl("(", structure, fixed = TRUE)) return(NULL)
  inside <- sub("^[^(]*\\((.*)\\)$", "\\1", structure)
  lapply(strsplit(inside, "|", fixed = TRUE)[[1L]], function(set) {
    as.integer(strsplit(set, ",", fixed = TRUE)[[1L]])
  })
}

#' Is a parsed indicator pattern well formed?
#' @param sets From `.latents_factor_sets()`.
#' @param n_factors The factor count of the code.
#' @return A single logical.
#' @noRd
.latents_factor_sets_valid <- function(sets, n_factors) {
  is.null(sets) ||
    (length(sets) == n_factors &&
       all(vapply(sets, function(set) {
         length(set) >= 1L && !anyNA(set) && all(set >= 1L) && !anyDuplicated(set)
       }, logical(1))))
}

#' Write a pattern into a structure code
#' @param code An exploratory structure code, such as `"FMM2-2"`.
#' @param sets `NULL`, or a list of integer vectors, one per factor.
#' @return The code, with the pattern appended when there is one.
#' @noRd
.latents_factor_pattern_code <- function(code, sets) {
  if (is.null(sets)) return(code)
  sprintf("%s(%s)", code, paste(vapply(sets, paste, character(1), collapse = ","),
                                collapse = "|"))
}

#' Which loadings of a structure are free and what the others are held at
#'
#' A mixture of factor analysers without a pattern has no layout: its loadings
#' are free up to a rotation (R/factor-mixture.R). With a pattern, the
#' loadings in it are free and the others zero. A Clark model holds each
#' factor's reference loading at one: without a pattern the first
#' `n_factors` indicators are the references, each loading on its own factor
#' only, and every other loading is free.
#' @param factor From `.latents_factor_structure()`.
#' @param d The number of indicators.
#' @return `NULL`, or a list with `free` (a d by q logical matrix), `fixed`
#'   (a d by q matrix of the values of the loadings that are not free) and
#'   `references` (the reference indicator of each factor, or `NULL`).
#' @noRd
.latents_factor_layout <- function(factor, d) {
  q <- factor$n_factors
  sets <- factor$sets
  if (is.null(sets)) {
    if (identical(factor$family, "mfa")) return(NULL)
    references <- seq_len(q)
    fixed <- rbind(diag(q), matrix(0, d - q, q))
    return(list(free = matrix(seq_len(d) > q, d, q), fixed = fixed,
                references = references))
  }
  stopifnot("the pattern must name indicators the fit has" =
              max(unlist(sets, use.names = FALSE)) <= d)
  member <- matrix(FALSE, d, q)
  member[cbind(unlist(sets, use.names = FALSE),
               rep(seq_len(q), lengths(sets)))] <- TRUE
  fixed <- matrix(0, d, q)
  if (identical(factor$family, "mfa")) {
    return(list(free = member, fixed = fixed, references = NULL))
  }
  references <- vapply(sets, `[`, integer(1), 1L)
  fixed[cbind(references, seq_len(q))] <- 1
  member[references, ] <- FALSE
  list(free = member, fixed = fixed, references = references)
}

#' Read `n_factors` as a count or as a pattern
#'
#' A positive integer is an exploratory model. A list names the indicators of
#' each factor; its names, when given, name the factors.
#' @param n_factors `fmm()`'s `n_factors`.
#' @param vars The indicators.
#' @return A list with `n_factors`, `sets` (`NULL`, or a list of positions in
#'   `vars`, the reference first) and `names` (the factor names).
#' @noRd
.latents_fmm_factors <- function(n_factors, vars) {
  if (!is.list(n_factors)) {
    .latents_require(
      "`n_factors` must be a positive integer, or a list naming each factor's indicators" =
        is.numeric(n_factors) && length(n_factors) == 1L && is.finite(n_factors) &&
        n_factors >= 1 && n_factors == floor(n_factors),
      "`n_factors` must be below the number of indicators" = n_factors < length(vars))
    q <- as.integer(n_factors)
    return(list(n_factors = q, sets = NULL, names = .latents_factor_names(q)))
  }
  given <- names(n_factors)
  .latents_require(
    "`n_factors` as a list needs at least one factor" = length(n_factors) >= 1L,
    "Each element of `n_factors` must name indicators: a character vector" =
      all(vapply(n_factors, function(set) {
        is.character(set) && length(set) >= 1L && !anyNA(set)
      }, logical(1))),
    "`n_factors` names indicators that are not in `vars`" =
      all(unlist(n_factors, use.names = FALSE) %in% vars),
    "An indicator is named twice for one factor in `n_factors`" =
      !any(vapply(n_factors, anyDuplicated, integer(1)) > 0L),
    "The factors in `n_factors` must have distinct, non-empty names" =
      is.null(given) || (all(nzchar(given)) && !anyNA(given) && !anyDuplicated(given)))
  q <- length(n_factors)
  sets <- lapply(n_factors, function(set) match(set, vars))
  references <- vapply(sets, `[`, integer(1), 1L)
  shared <- unlist(lapply(sets, `[`, -1L), use.names = FALSE)
  unidentified <- function(message) {
    stop(errorCondition(message, class = "latents_unidentified", call = NULL))
  }
  if (any(lengths(sets) < 2L)) {
    unidentified(paste(
      "Every factor in `n_factors` needs at least two indicators: with one,",
      "its variance and the indicator's unique variance cannot be told apart."))
  }
  if (anyDuplicated(references) || any(references %in% shared)) {
    unidentified(paste(
      "The first indicator of each factor in `n_factors` is its reference and",
      "must load on that factor only: name a different indicator first."))
  }
  if (q >= 2L && any(length(vars) - lengths(sets) < q - 1L)) {
    unidentified(sprintf(paste(
      "With %d factors each factor needs at least %d indicator%s that do%s not",
      "load on it, or the factors can be rotated into one another."), q, q - 1L,
      if (q == 2L) "" else "s", if (q == 2L) "es" else ""))
  }
  names <- if (is.null(given)) .latents_factor_names(q) else given
  list(n_factors = q, sets = unname(sets), names = names)
}

#' The factors of a pattern that the indicators' covariances do not identify
#'
#' A mixture of factor analysers has free means in every profile, so its
#' factor part is identified by the profiles' covariance matrices alone:
#' `Sigma_k = Lambda_k R Lambda_k' + Psi_k`. The model is locally identified
#' where the Jacobian of the `Sigma_k` in the structure's coordinates (the
#' chart of the Wald inference, `.multilpa_chart()`) has full column rank, and
#' the rank at a generic point is the rank almost everywhere. A factor of two
#' indicators with free unique variances has four parameters for the two
#' variances and one covariance of its indicators; it is identified by its
#' correlation with another factor and not without one (`factor_variances =
#' "uncorrelated"`), whatever the number of profiles. One unique variance for
#' all indicators, or unique variances in one proportion across two or more
#' profiles, is identified by the other indicators, and the pair then is too:
#' the rank says so, where a count of indicators would not.
#'
#' Clark et al.'s models are not judged here: with equal intercepts their
#' profile means carry the loadings too, and their factor covariances are
#' free.
#' @param structure A covariance structure code, factor or not.
#' @param n_profiles The number of profiles.
#' @param d The number of continuous indicators.
#' @return `NULL` when the structure is not a mixture of factor analysers with
#'   a pattern, or is identified; otherwise a list of the indicator sets (as
#'   positions) of the factors whose loadings move along a direction that
#'   changes no covariance.
#' @noRd
.latents_pattern_free_directions <- function(structure, n_profiles, d) {
  factor <- .latents_factor_structure(structure)
  if (is.null(factor) || !identical(factor$family, "mfa") || is.null(factor$sets)) {
    return(NULL)
  }
  chart <- .multilpa_chart(structure, n_profiles, d)
  # A generic point without the random stream: fractional parts of multiples
  # of the golden ratio. Loadings and log unique variances in (0.5, 1.5),
  # correlations in (0.1, 0.4).
  point <- 0.5 + (seq_len(chart$width) * 0.6180339887498949) %% 1
  if (identical(chart$form, "correlated")) {
    at <- chart$offsets[["factor_covariances"]] + seq_len(chart$widths[["factor_covariances"]])
    point[at] <- 0.1 + 0.3 * (point[at] - 0.5)
  }
  jacobian <- do.call(rbind, .multilpa_chart_map(point, chart, NULL, derivatives = TRUE)$jacobian)
  decomposition <- svd(jacobian, nu = 0L)
  free <- decomposition$d <= 1e-8 * decomposition$d[1L]
  if (!any(free)) return(NULL)
  # The loadings that move along the free directions, and so their factors.
  moving <- rowSums(abs(decomposition$v[, free, drop = FALSE])) > 1e-6
  loadings <- seq_len(chart$widths[["loadings"]])
  factors <- rep(chart$positions[, 2L], times = chart$loading_rows)[moving[loadings]]
  factor$sets[sort(unique(factors))]
}

#' Refuse a pattern whose factors the indicators' covariances do not identify
#' @param structure A covariance structure code, factor or not.
#' @param n_profiles The number of profiles.
#' @param indicators The names of the continuous indicators.
#' @return `NULL`, invisibly; raises `latents_unidentified`.
#' @noRd
.latents_require_pattern_rank <- function(structure, n_profiles, indicators) {
  sets <- .latents_pattern_free_directions(structure, n_profiles, length(indicators))
  if (is.null(sets)) return(invisible(NULL))
  named <- vapply(sets, function(set) {
    names <- sprintf("`%s`", indicators[set])
    if (length(names) == 2L) paste(names, collapse = " and ") else
      paste(names, collapse = ", ")
  }, character(1))
  pairs <- all(lengths(sets) == 2L)
  stop(errorCondition(sprintf(paste(
    "The factor model is not identified: the loadings and unique variances of",
    "the factor%s of %s can change together and leave every variance and",
    "covariance of the indicators as it is.%s"),
    if (length(named) == 1L) "" else "s", paste(named, collapse = "; "),
    if (pairs) paste(
      " A factor of two indicators is identified through its correlation with",
      "another factor: leave `factor_variances` at \"equal\", or give the factor",
      "a third indicator.") else ""),
    class = "latents_unidentified", call = NULL))
}

#' A fit's factor names
#' @param x A fitted model with a factor-analyser structure.
#' @return A character vector, the names given in `n_factors` or `"factor_1"`,
#'   `"factor_2"`, ...
#' @noRd
.latents_fit_factor_names <- function(x) {
  q <- .latents_factor_structure(x$covariance_structure)$n_factors
  given <- dimnames(x$loadings)[[2L]]
  if (length(given) == q) given else .latents_factor_names(q)
}

#' Relabel a table's internal factor names with the fit's own
#' @param values A character vector of `"factor_1"`-style names.
#' @param x The fit.
#' @return `values`, each replaced by the fit's name of that factor.
#' @noRd
.latents_display_factor <- function(values, x) {
  display <- .latents_fit_factor_names(x)
  display[match(values, .latents_factor_names(length(display)))]
}

#' Starting loadings of a pattern from one covariance matrix
#'
#' Each factor's loadings start as the first principal axis of its own
#' indicators' covariance, scaled by the square root of its eigenvalue's
#' excess over the mean of the rest; a Clark pattern divides them by the
#' reference's loading, which makes the factor variance its square. The
#' factor covariance of a Clark pattern is the least-squares fit of the
#' common part, `S - Psi`, by `Lambda Phi Lambda'`, bounded to be positive
#' definite.
#' @param block A d by d covariance matrix.
#' @param layout From `.latents_factor_layout()`.
#' @param min_variance The variance lower bound.
#' @return A list with `loadings` (d by q), `phi` (q by q, the identity for a
#'   mixture of factor analysers) and `uniquenesses`.
#' @noRd
.latents_pattern_axes <- function(block, layout, min_variance) {
  d <- nrow(block)
  q <- ncol(layout$free)
  member <- layout$free
  if (!is.null(layout$references)) member[cbind(layout$references, seq_len(q))] <- TRUE
  columns <- lapply(seq_len(q), function(factor) {
    rows <- which(member[, factor])
    part <- block[rows, rows, drop = FALSE]
    decomposition <- eigen((part + t(part)) / 2, symmetric = TRUE)
    rest <- if (length(rows) > 1L) mean(decomposition$values[-1L]) else 0
    excess <- max(decomposition$values[1L] - rest, 0.01 * decomposition$values[1L])
    axis <- decomposition$vectors[, 1L] * sqrt(excess)
    if (sum(axis) < 0) axis <- -axis
    column <- numeric(d)
    column[rows] <- axis
    column
  })
  loadings <- matrix(unlist(columns, use.names = FALSE), d, q)
  communality <- apply(loadings^2, 1L, max)
  uniquenesses <- pmax(diag(block) - communality, 0.1 * diag(block), min_variance)
  if (is.null(layout$references)) {
    return(list(loadings = loadings, phi = diag(q), uniquenesses = uniquenesses))
  }
  scale <- loadings[cbind(layout$references, seq_len(q))]
  loadings <- sweep(loadings, 2L, scale, "/")
  loadings[!member] <- 0
  loadings[cbind(layout$references, seq_len(q))] <- 1
  common <- block - diag(uniquenesses, d)
  inverse <- solve(crossprod(loadings), t(loadings))
  phi <- inverse %*% common %*% t(inverse)
  phi <- .multilpa_bound_covariance((phi + t(phi)) / 2, max(min_variance, 1e-3 * min(scale^2)))
  list(loadings = loadings, phi = phi, uniquenesses = uniquenesses)
}

#' Solve one row of loadings, holding the fixed ones
#'
#' The conditional maximum of the expected complete-data likelihood in the
#' free loadings of one row: `left` and `right` are the row's cross moment
#' with the factors and the factors' second moment, and the fixed loadings'
#' share of the cross moment is taken out first. With every loading free this
#' is `solve(right, left)` itself.
#' @param right A q by q matrix.
#' @param left A length-q vector.
#' @param free A length-q logical vector.
#' @param fixed A length-q vector of the values of the loadings not free.
#' @return The row of loadings.
#' @noRd
.latents_solve_loading_row <- function(right, left, free, fixed, current = fixed,
                                       floor = 0) {
  if (all(free)) return(.latents_hold_solve(right, left, current, floor))
  row <- fixed
  if (any(free)) {
    held <- !free
    target <- left[free] - as.vector(right[free, held, drop = FALSE] %*% fixed[held])
    row[free] <- .latents_hold_solve(right[free, free, drop = FALSE], target,
                                     current[free], floor)
  }
  row
}

#' The loadings of a pattern given the expected factor moments
#'
#' Each row's conditional maximum in its free loadings
#' (`.latents_solve_loading_row()`). Equal loadings pool the profiles' moments
#' row by row, each weighted by its membership over its unique variance, as
#' the unrestricted update does (McNicholas & Murphy, 2008).
#' @param cross One d by q matrix per profile: the indicators' expected cross
#'   moment with the factors.
#' @param second One q by q matrix per profile: the factors' expected second
#'   moment.
#' @param weights The effective membership of each profile.
#' @param uniquenesses The current unique variances, k by d.
#' @param shared Whether the loadings are equal across profiles.
#' @param layout From `.latents_factor_layout()`.
#' @return A list of d by q loading matrices, one per profile.
#' @noRd
.latents_pattern_loadings <- function(cross, second, weights, uniquenesses, shared,
                                      layout, current = NULL, floor = 0) {
  d <- nrow(layout$free)
  q <- ncol(layout$free)
  k <- length(weights)
  current <- current %||% rep(list(layout$fixed), k)
  solve_rows <- function(left_of, right_of, now, scale) {
    rows <- vapply(seq_len(d), function(row) {
      .latents_solve_loading_row(right_of(row), left_of(row), layout$free[row, ],
                                 layout$fixed[row, ], now[row, ], floor * scale(row))
    }, numeric(q))
    matrix(t(rows), d, q)
  }
  if (shared) {
    precision <- function(row) weights / uniquenesses[, row]
    pooled <- solve_rows(
      function(row) Reduce(`+`, Map(function(block, w) w * block[row, ], cross,
                                    precision(row))),
      function(row) Reduce(`+`, Map(function(block, w) w * block, second, precision(row))),
      current[[1L]], function(row) sum(precision(row)))
    return(rep(list(pooled), k))
  }
  lapply(seq_len(k), function(profile) {
    solve_rows(function(row) cross[[profile]][row, ], function(row) second[[profile]],
               current[[profile]], function(row) 1)
  })
}
