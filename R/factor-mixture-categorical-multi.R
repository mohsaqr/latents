# Factor mixture models of categorical indicators with several factors.
#
# Within profile k the q factors f are normal with mean alpha_k and covariance
# Psi_k, and indicator j responds to the linear predictor lambda_kj' f through
# the response models of R/factor-mixture-categorical.R (binary, cumulative
# or adjacent-category ordinal, Poisson count). With Psi_k = L_k L_k' (L_k
# lower triangular) and u standard normal, f = alpha_k + L_k u and
#
#   L_i = sum_k pi_k integral phi_q(u) prod_j p(u_ij | lambda_kj' (alpha_k +
#         L_k u), k) du:
#
# every parameter of the factors' distribution sits in the linear predictor,
# and the integral is over standard normal effects, the form the adaptive
# rules of R/quadrature-multi.R (a product of Gauss-Hermite rules at each
# response pattern's posterior mode; Liu & Pierce, 1994) and of
# R/quadrature-monte-carlo.R (Laplace importance sampling) integrate. Every
# response model here is log-concave in its linear predictor, so the
# posterior of u given a pattern and a profile has one mode.
#
# This file supplies what the one-factor engine dispatches on
# (`spec$multi`): the parameters and their two scales, the placement of the
# nodes, the marginal likelihood with its scores (Fisher's identity on the
# nodes), the error of the rule, the starts, and the pieces of the tables
# that differ. The search, the Newton finish, the settling of the integral
# and the assembly of the fit are those of the one-factor model, with
# quasi-Newton runs on the marginal likelihood (`.fmb_ascent()`) in place of
# EM.
#
# The two scales of a factor covariance matrix. The fit reports log
# variances and covariances (`log_factor_variance.*`, `factor_covariance.*`);
# with unit variances the covariances are the correlations. The search runs
# on a chart that cannot leave the positive definite matrices: the Cholesky
# factor with the logs of its diagonal for a free matrix, and the canonical
# partial correlations (their inverse hyperbolic tangents; Lewandowski,
# Kurowicka & Joe, 2009) for a correlation matrix. The derivatives between
# the scales are taken by complex steps (Squire & Trapp, 1998), which are
# exact to rounding.
#
# Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
# correlation matrices based on vines and extended onion method. Journal of
# Multivariate Analysis, 100, 1989-2001.
# Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
# Biometrika, 81, 624-629.
# Squire, W., & Trapp, G. (1998). Using complex variables to estimate
# derivatives of real functions. SIAM Review, 40, 110-112.

# ---------------------------------------------------------------------------
# The parameters.

#' The cells below the diagonal of a q by q matrix, by row
#' @param q The dimension.
#' @return A two-column matrix of (row, column), `q (q - 1) / 2` rows.
#' @noRd
.fmq_lower_cells <- function(q) {
  cells <- which(lower.tri(diag(q)), arr.ind = TRUE)
  cells <- cells[order(cells[, 1L], cells[, 2L]), , drop = FALSE]
  matrix(as.integer(cells), ncol = 2L)
}

#' The cells of a lower triangular q by q matrix, diagonal included, by row
#' @param q The dimension.
#' @return A two-column matrix of (row, column), `q (q + 1) / 2` rows.
#' @noRd
.fmq_factor_cells <- function(q) {
  cells <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  cells <- cells[order(cells[, 1L], cells[, 2L]), , drop = FALSE]
  matrix(as.integer(cells), ncol = 2L)
}

#' The parameters of a categorical factor mixture with several factors
#'
#' The packed vector holds the profile logits and the thresholds as
#' `.fmc_spec()` packs them, then the free loadings (by factor, indicator and
#' profile), the free factor means (by profile and factor) and each free
#' factor covariance matrix: its log variances, then its covariances below
#' the diagonal by row.
#'
#' What is free:
#' * a confirmatory model (`factors$sets`) loads each indicator on the
#'   factors that name it; an exploratory one on every factor;
#' * `loadings = "rasch"` (confirmatory only) fixes every such loading at
#'   one and frees the covariance matrix, one for all profiles under
#'   `factor_variances = "equal"`, one in each under `"varying"`;
#' * `factor_variances = "varying"` frees a covariance matrix in every
#'   profile and fixes the scale by reference indicators: the first of each
#'   factor's set at one (confirmatory), or the first q indicators, each
#'   loading one on its own factor and zero on the others (exploratory);
#' * `factor_variances = "uncorrelated"` (confirmatory, free loadings) gives
#'   every profile unit variances and correlations of zero;
#' * `factor_variances = "equal"` gives every profile the same covariance
#'   matrix with unit variances: a free correlation matrix (confirmatory), or
#'   the identity with the loading of indicator j on factor a zero for a > j
#'   (exploratory).
#' @param items,family,n_categories,n_profiles,loadings,intercepts,factor_variances,ordinal_model
#'   As for `.fmc_spec()`.
#' @param factors Result of `.latents_fmm_factors()`.
#' @return The list of `.fmc_spec()` with `multi = TRUE`, `n_factors`,
#'   `factor_names`, `sets`, `loading_index` (profiles by indicators by
#'   factors, `NA` where fixed), `loading_fixed` (indicators by factors: the
#'   value of a fixed loading, `NA` where free), `mean_index` (profiles by
#'   factors), `covariance` (per profile: `kind`, `"free"`, `"correlation"`
#'   or `"identity"`, and the positions `variance` and `covariance`) and no
#'   `variance_index`.
#' @noRd
.fmq_spec <- function(items, family, n_categories, n_profiles, loadings, intercepts,
                      factor_variances, ordinal_model, factors) {
  uncorrelated <- identical(factor_variances, "uncorrelated")
  # The thresholds and logits of uncorrelated factors are those of "equal".
  base <- .fmc_spec(items, family, n_categories, n_profiles, loadings = loadings,
                    intercepts = intercepts,
                    factor_variances = if (uncorrelated) "equal" else factor_variances,
                    ordinal_model = ordinal_model)
  head <- base$block %in% c("logit", "threshold")
  stopifnot("the logits and thresholds must be packed first" =
              identical(which(head), seq_len(sum(head))))
  q <- factors$n_factors
  n_items <- length(items)
  n_profiles <- base$n_profiles
  profiles <- paste0("profile_", seq_len(n_profiles))
  rasch <- base$rasch
  varying <- identical(factor_variances, "varying")
  confirmatory <- !is.null(factors$sets)
  stopifnot(
    "Rasch loadings need the indicators of each factor" = !rasch || confirmatory,
    "uncorrelated factors are those of a confirmatory model with free loadings" =
      !uncorrelated || (confirmatory && !rasch && q > 1L))
  # Indicators by factors: the value of a fixed loading, `NA` where free.
  fixed <- if (confirmatory) {
    pattern <- vapply(factors$sets, function(set) seq_len(n_items) %in% set, logical(n_items))
    reference <- vapply(factors$sets, function(set) seq_len(n_items) == set[1L],
                        logical(n_items))
    ifelse(!pattern, 0, ifelse(rasch | (varying & reference), 1, NA_real_))
  } else if (varying) {
    rbind(diag(q), matrix(NA_real_, n_items - q, q))
  } else {
    ifelse(col(matrix(0, n_items, q)) > row(matrix(0, n_items, q)), 0, NA_real_)
  }
  fixed <- matrix(fixed, n_items, q, dimnames = list(items, factors$names))
  owner <- function(shared) if (shared) rep("shared", n_profiles) else profiles
  # Each label is written twice from one template: with the names of the
  # indicator and the factors, which is the parameter's name, and with their
  # positions, which is its key. A parameter is told from another by its key:
  # names with a dot in them can paste to the same text for two parameters
  # (indicator "a.b" on factor "c", indicator "a" on factor "b.c").
  both <- function(template, who, ..., positions) {
    list(label = do.call(sprintf, c(list(template, who), list(...))),
         key = do.call(sprintf, c(list(template, who), lapply(positions, as.character))))
  }
  loading_labels <- loading_keys <- array(NA_character_, c(n_profiles, n_items, q))
  free <- which(is.na(fixed), arr.ind = TRUE)
  who <- owner(identical(loadings, "equal"))
  free_item <- rep(free[, 1L], each = n_profiles)
  free_factor <- rep(free[, 2L], each = n_profiles)
  free_cells <- cbind(rep(seq_len(n_profiles), times = nrow(free)), free_item, free_factor)
  written <- both("loading.%s.%s.%s", rep(who, times = nrow(free)), items[free_item],
                  factors$names[free_factor], positions = list(free_item, free_factor))
  loading_labels[free_cells] <- written$label
  loading_keys[free_cells] <- written$key
  mean_labels <- mean_keys <- matrix(NA_character_, n_profiles, q)
  if (identical(intercepts, "equal") && n_profiles > 1L) {
    mean_factor <- rep(seq_len(q), each = n_profiles - 1L)
    written <- both("factor_mean.%s.%s", rep(profiles[-1L], times = q),
                    factors$names[mean_factor], positions = list(mean_factor))
    mean_labels[-1L, ] <- written$label
    mean_keys[-1L, ] <- written$key
  }
  kind <- if (rasch || varying) "free" else
    if (confirmatory && q > 1L && !uncorrelated) "correlation" else "identity"
  holder <- owner(!varying)
  cells <- .fmq_lower_cells(q)
  variances <- lapply(holder, function(name) {
    if (identical(kind, "free")) {
      both("log_factor_variance.%s.%s", name, factors$names, positions = list(seq_len(q)))
    }
  })
  covariances <- lapply(holder, function(name) {
    if (!identical(kind, "identity") && nrow(cells) > 0L) {
      both("factor_covariance.%s.%s.%s", name, factors$names[cells[, 1L]],
           factors$names[cells[, 2L]], positions = list(cells[, 1L], cells[, 2L]))
    }
  })
  variance_keys <- lapply(variances, `[[`, "key")
  covariance_keys <- lapply(covariances, `[[`, "key")
  ordered <- c(as.vector(loading_labels), as.vector(t(mean_labels)),
               unlist(lapply(variances, `[[`, "label")),
               unlist(lapply(covariances, `[[`, "label")))
  keys <- c(as.vector(loading_keys), as.vector(t(mean_keys)), unlist(variance_keys),
            unlist(covariance_keys))
  first <- !is.na(keys) & !duplicated(keys)
  added_keys <- keys[first]
  # Two parameters whose names paste to the same text: the later ones are
  # numbered.
  names <- make.unique(c(base$names[head], ordered[first]), sep = ".")
  added <- names[-seq_len(sum(head))]
  stopifnot("every parameter must have its own name" = !anyDuplicated(names))
  position <- function(keys) {
    index <- sum(head) + match(keys, added_keys)
    if (is.null(dim(keys))) index else array(index, dim(keys))
  }
  block <- c(loading = "loading", factor_mean = "factor_mean",
             log_factor_variance = "factor_variance",
             factor_covariance = "factor_covariance")[sub("\\..*$", "", added_keys)]
  stopifnot("every parameter belongs to one block" = !anyNA(block))
  spec <- base
  spec$factor_variances <- factor_variances
  spec$names <- names
  spec$n <- length(names)
  spec$block <- c(base$block[head], unname(block))
  spec$loading_index <- position(loading_keys)
  spec$loading_fixed <- fixed
  spec$mean_index <- position(mean_keys)
  spec$variance_index <- NULL
  spec$reference <- varying && !rasch
  spec$multi <- TRUE
  spec$n_factors <- q
  spec$factor_names <- factors$names
  spec$sets <- factors$sets
  spec$covariance <- lapply(seq_len(n_profiles), function(profile) {
    list(kind = kind, variance = position(variance_keys[[profile]]),
         covariance = position(covariance_keys[[profile]]))
  })
  spec
}

#' The positions of each distinct free factor covariance matrix
#' @param spec Result of `.fmq_spec()`.
#' @return A list, one entry per matrix: `kind`, `positions` (the log
#'   variances, then the covariances; the same positions hold the chart's
#'   values on the working scale) and `profiles` (the profiles it serves).
#' @noRd
.fmq_holders <- function(spec) {
  positions <- lapply(spec$covariance, function(entry) c(entry$variance, entry$covariance))
  key <- vapply(positions, paste, character(1), collapse = " ")
  distinct <- which(!duplicated(key) & lengths(positions) > 0L)
  lapply(distinct, function(profile) {
    list(kind = spec$covariance[[profile]]$kind, positions = positions[[profile]],
         profiles = which(key == key[profile]))
  })
}

#' The Cholesky factor of a covariance matrix from its chart
#'
#' Written so that complex values pass through it (for the complex-step
#' derivatives).
#' @param values The chart's values: for `"free"`, the logs of the diagonal
#'   of the factor, then its cells below the diagonal by row; for
#'   `"correlation"`, the inverse hyperbolic tangents of the canonical
#'   partial correlations, by row.
#' @param kind `"free"`, `"correlation"` or `"identity"`.
#' @param q The dimension.
#' @return The lower triangular factor `L`, `L L'` the covariance matrix.
#' @noRd
.fmq_chart <- function(values, kind, q) {
  if (identical(kind, "identity")) return(diag(q))
  cells <- .fmq_lower_cells(q)
  zero <- values[1L] * 0
  if (identical(kind, "free")) {
    factor <- matrix(zero, q, q)
    factor[cells] <- values[q + seq_len(nrow(cells))]
    diag(factor) <- exp(values[seq_len(q)])
    return(factor)
  }
  partial <- matrix(zero, q, q)
  partial[cells] <- tanh(values)
  rows <- lapply(seq_len(q), function(a) {
    own <- partial[a, seq_len(a - 1L)]
    # What the earlier coordinates leave of the row's unit length.
    left <- c(zero + 1, cumprod(sqrt(1 - own^2)))
    c(own * left[seq_len(a - 1L)], left[a], rep(zero, q - a))
  })
  matrix(unlist(rows), q, q, byrow = TRUE)
}

#' The chart's values of a covariance matrix
#' @param covariance A symmetric matrix; one that is not positive definite
#'   has its eigenvalues raised to `1e-10` of the largest first.
#' @param kind,q As for `.fmq_chart()`.
#' @return The values `.fmq_chart()` reads.
#' @noRd
.fmq_chart_inverse <- function(covariance, kind, q) {
  if (identical(kind, "identity")) return(numeric())
  factor <- tryCatch(t(chol(covariance)), error = function(condition) {
    spectrum <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
    floor <- 1e-10 * max(spectrum$values, 1e-300)
    t(chol(spectrum$vectors %*% (pmax(spectrum$values, floor) * t(spectrum$vectors))))
  })
  cells <- .fmq_lower_cells(q)
  if (identical(kind, "free")) return(c(log(diag(factor)), factor[cells]))
  factor <- factor / sqrt(rowSums(factor^2))
  partial <- vapply(seq_len(nrow(cells)), function(cell) {
    a <- cells[cell, 1L]
    b <- cells[cell, 2L]
    factor[a, b] / sqrt(1 - sum(factor[a, seq_len(b - 1L)]^2))
  }, numeric(1))
  atanh(pmin(pmax(partial, -1 + 1e-12), 1 - 1e-12))
}

#' The reported values of a covariance matrix from its Cholesky factor
#' @param factor The lower triangular factor (complex values pass).
#' @param kind,q As for `.fmq_chart()`.
#' @return The log variances and the covariances below the diagonal by row
#'   (`"free"`), or those covariances (`"correlation"`).
#' @noRd
.fmq_reported <- function(factor, kind, q) {
  covariance <- factor %*% t(factor)
  cells <- .fmq_lower_cells(q)
  if (identical(kind, "free")) return(c(log(diag(covariance)), covariance[cells]))
  covariance[cells]
}

#' A covariance matrix from its reported values
#' @param values As `.fmq_reported()` returns.
#' @param kind,q As for `.fmq_chart()`.
#' @return The q by q symmetric matrix.
#' @noRd
.fmq_covariance <- function(values, kind, q) {
  if (identical(kind, "identity")) return(diag(q))
  cells <- .fmq_lower_cells(q)
  free <- identical(kind, "free")
  covariance <- diag(if (free) exp(values[seq_len(q)]) else 1, q)
  off <- values[(if (free) q else 0L) + seq_len(nrow(cells))]
  covariance[cells] <- off
  covariance[cells[, 2:1, drop = FALSE]] <- off
  covariance
}

#' The Jacobian of a function by complex steps
#' @param fun A function of a numeric vector that passes complex values.
#' @param at The point.
#' @return The matrix of derivatives, one row per value of `fun`, one column
#'   per coordinate of `at`.
#' @references Squire, W., & Trapp, G. (1998). Using complex variables to
#'   estimate derivatives of real functions. SIAM Review, 40, 110-112.
#' @noRd
.fmq_complex_jacobian <- function(fun, at) {
  step <- 1e-30
  n_values <- length(fun(at))
  columns <- vapply(seq_along(at), function(coordinate) {
    moved <- as.complex(at)
    moved[coordinate] <- moved[coordinate] + complex(real = 0, imaginary = step)
    Im(fun(moved)) / step
  }, numeric(n_values))
  matrix(columns, n_values, length(at))
}

#' The same specification without its several factors
#'
#' The thresholds' two scales are those of the one-factor model: its
#' functions serve them when the specification is read as one of theirs.
#' @noRd
.fmq_plain <- function(spec) {
  spec$multi <- NULL
  spec
}

#' A working vector on the reported scale
#' @param theta,spec As for `.fmc_natural()`.
#' @return The packed vector of thresholds, log variances and covariances.
#' @noRd
.fmq_natural <- function(theta, spec) {
  if (!isTRUE(spec$working)) return(theta)
  theta <- .fmc_natural(theta, .fmq_plain(spec))
  Reduce(function(current, holder) {
    current[holder$positions] <- .fmq_reported(
      .fmq_chart(unname(theta[holder$positions]), holder$kind, spec$n_factors),
      holder$kind, spec$n_factors)
    current
  }, .fmq_holders(spec), theta)
}

#' A reported vector on the working scale
#' @param theta,spec As for `.fmc_to_working()`.
#' @return The vector on the working scale.
#' @noRd
.fmq_to_working <- function(theta, spec) {
  working <- .fmc_to_working(theta, .fmq_plain(spec))
  Reduce(function(current, holder) {
    covariance <- .fmq_covariance(unname(theta[holder$positions]), holder$kind,
                                  spec$n_factors)
    current[holder$positions] <- .fmq_chart_inverse(covariance, holder$kind, spec$n_factors)
    current
  }, .fmq_holders(spec), working)
}

#' Derivatives of the reported vector in the working one
#' @param theta,spec As for `.fmc_jacobian()`.
#' @return The square matrix of `d reported / d working`.
#' @noRd
.fmq_jacobian <- function(theta, spec) {
  jacobian <- .fmc_jacobian(theta, .fmq_plain(spec))
  if (!isTRUE(spec$working)) return(jacobian)
  q <- spec$n_factors
  Reduce(function(current, holder) {
    current[holder$positions, holder$positions] <- .fmq_complex_jacobian(
      function(values) .fmq_reported(.fmq_chart(values, holder$kind, q), holder$kind, q),
      unname(theta[holder$positions]))
    current
  }, .fmq_holders(spec), jacobian)
}

#' Positions of the logs of the Cholesky diagonals on the working scale
#' @param spec Result of `.fmq_spec()`.
#' @return An integer vector: the positions of the free log variances.
#' @noRd
.fmq_scale_positions <- function(spec) {
  as.integer(unlist(lapply(.fmq_holders(spec), function(holder) {
    if (identical(holder$kind, "free")) holder$positions[seq_len(spec$n_factors)]
  })))
}

#' Unpack a parameter vector
#' @param theta,spec As for `.fmc_unpack()`.
#' @return A list with `log_pi`, `thresholds` (as `.fmc_unpack()`),
#'   `loadings` (profiles by indicators by factors), `means` (profiles by
#'   factors), `chol` (per profile, a lower triangular factor of the factor
#'   covariance matrix) and `covariances` (per profile).
#' @noRd
.fmq_unpack <- function(theta, spec) {
  stopifnot("`theta` must hold one value per parameter" =
              is.numeric(theta) && length(theta) == spec$n)
  natural <- unname(.fmq_natural(theta, spec))
  q <- spec$n_factors
  take <- function(index, fixed) {
    values <- natural[index]
    values[is.na(index)] <- fixed[is.na(index)]
    array(values, dim(index) %||% length(index))
  }
  logits <- as.vector(take(spec$logit_index, rep(0, spec$n_profiles)))
  thresholds <- lapply(spec$threshold_index, function(index) {
    matrix(natural[index], nrow(index), ncol(index))
  })
  fixed_loadings <- array(rep(spec$loading_fixed, each = spec$n_profiles),
                          dim(spec$loading_index))
  factors <- lapply(seq_len(spec$n_profiles), function(profile) {
    entry <- spec$covariance[[profile]]
    positions <- c(entry$variance, entry$covariance)
    if (isTRUE(spec$working)) {
      return(.fmq_chart(unname(theta[positions]), entry$kind, q))
    }
    covariance <- .fmq_covariance(natural[positions], entry$kind, q)
    tryCatch(t(chol(covariance)), error = function(condition) .latents_psd_root(covariance))
  })
  list(log_pi = logits - .fmc_log_sum(logits), thresholds = thresholds,
       loadings = take(spec$loading_index, fixed_loadings),
       means = matrix(take(spec$mean_index, matrix(0, spec$n_profiles, q)),
                      spec$n_profiles, q),
       chol = factors, covariances = lapply(seq_along(factors), function(profile) {
         factor <- factors[[profile]]
         entry <- spec$covariance[[profile]]
         positions <- c(entry$variance, entry$covariance)
         # A matrix just outside the positive definite ones, where a derivative
         # at a singular one is taken, is what its values say.
         if (isTRUE(spec$working) || all(factor[upper.tri(factor)] == 0)) return(tcrossprod(factor))
         .fmq_covariance(natural[positions], entry$kind, q)
       }))
}

#' Pack parameter blocks into one named vector
#' @param spec Result of `.fmq_spec()`.
#' @param parameters A list with `pi`, `thresholds`, `loadings` (profiles by
#'   indicators by factors), `means` (profiles by factors) and `covariances`
#'   (per profile).
#' @return The named packed vector; a shared parameter takes the first
#'   profile's value, a fixed one is left out.
#' @noRd
.fmq_pack <- function(spec, parameters) {
  q <- spec$n_factors
  cells <- .fmq_lower_cells(q)
  pieces <- c(
    list(list(index = spec$logit_index, value = log(parameters$pi / parameters$pi[1L]))),
    Map(function(index, values) list(index = as.vector(index), value = as.vector(values)),
        spec$threshold_index, parameters$thresholds),
    list(list(index = as.vector(spec$loading_index), value = as.vector(parameters$loadings)),
         list(index = as.vector(spec$mean_index), value = as.vector(parameters$means))),
    lapply(seq_len(spec$n_profiles), function(profile) {
      entry <- spec$covariance[[profile]]
      covariance <- parameters$covariances[[profile]]
      list(index = c(entry$variance, entry$covariance),
           value = c(if (length(entry$variance)) log(diag(covariance)),
                     if (length(entry$covariance)) covariance[cells]))
    }))
  index <- unlist(lapply(pieces, `[[`, "index"))
  value <- unlist(lapply(pieces, `[[`, "value"))
  keep <- !is.na(index) & !duplicated(index)
  stopifnot("every parameter must be given a value" =
              setequal(index[keep], seq_len(spec$n)) && !anyNA(value[keep]))
  theta <- numeric(spec$n)
  theta[index[keep]] <- value[keep]
  theta <- stats::setNames(theta, spec$names)
  if (isTRUE(spec$working)) .fmq_to_working(theta, spec) else theta
}

# ---------------------------------------------------------------------------
# The integration rule.

#' Most nodes of a product rule while starts are searched, and when settled
#' @noRd
.fmq_search_budget <- function() 5000L

#' Iterations of one quasi-Newton run on the nodes of the last placement
#'
#' Two hundred, with the runs stopped once one gains less than a thousandth
#' of a log-likelihood unit (`em_tolerance` in `.fmc_fit()`). The Newton
#' steps that follow difference the score once per parameter and step, so
#' they should start near the maximum: from runs of 50 iterations stopped at
#' a gain of 0.05 (the settings of the model with blocks) a start of 35
#' parameters was 0.55 below its maximum with a largest score of 7 after
#' eleven Newton steps (kit fmm-categorical-multifactor, 2026-12-23).
#' @noRd
.fmq_cycle <- 200L

#' Whether refining a product rule has stopped paying
#'
#' Each step of the ladder has about half as many points again a factor, and
#' where the integrand is smooth the rule's error falls by orders of
#' magnitude a step (4e-3, 4e-5, 1e-7 from 9 to 13 to 19 points on 2000 rows
#' of eight binary items in two factors). An error that a finer rule has not
#' halved marks an integrand the rules do not resolve, as where a loading
#' runs off and an item's response curve becomes a step (errors of 0.3, 2.8,
#' 3.8 at 13, 19, 29 points, the maximizer following the rule's error): the
#' ladder stops there, and the fit warns that its integral is not settled,
#' rather than spending minutes a step to the 20,000 nodes it is allowed.
#' One factor has its own doubling and is not judged here.
#' @param spec The fit's specification.
#' @param error The current rule's error.
#' @param previous The error of the rule before it (`Inf` at the first).
#' @return `TRUE` or `FALSE`.
#' @noRd
.fmq_stalled <- function(spec, error, previous) {
  isTRUE(spec$multi) && is.finite(previous) && error > previous / 2
}

#' Gauss-Hermite points per factor a fit starts from
#'
#' Thirteen for two factors, eleven for three, and the most of five or three
#' whose product rule stays within `.gi_product_nodes()` beyond. With nine
#' points a factor the rule's error (4e-3 on 2000 rows of eight binary items
#' in two factors) was above what the search accepts, and every start went
#' on to a finer rule; with thirteen it was 4e-5.
#' @param q Number of factors.
#' @return The points, or `NA` where no product rule of three points fits.
#' @noRd
.fmq_default_points <- function(q) {
  if (q <= 3L) return(c(15L, 13L, 11L)[q])
  fits <- c(5L, 3L)[c(5, 3)^q <= .gi_product_nodes()]
  if (length(fits) == 0L) NA_integer_ else fits[1L]
}

#' Check `integration_points` for a model of several factors
#' @param integration_points The control, or `NULL`.
#' @param q Number of factors.
#' @return A list with `method` and `points`. Raises `latents_bad_argument`
#'   for a value `.gi_integration()` refuses and for a product rule of more
#'   than `.gi_product_nodes()` nodes.
#' @noRd
.fmq_integration <- function(integration_points, q) {
  integration <- .gi_integration(integration_points)
  if (identical(integration$method, "montecarlo")) return(integration)
  points <- integration$points %||% .fmq_default_points(q)
  if (is.na(points) || points^q > .gi_product_nodes()) {
    stop(errorCondition(sprintf(paste(
      "%d factors are too many dimensions for a product Gauss-Hermite rule here:",
      "%s points per factor are %s nodes, above the %d a product rule is taken to.",
      "Set `integration_points = \"montecarlo\"` (or `c(montecarlo = n)` for n",
      "draws)%s."), q, if (is.na(points)) "three" else as.character(points),
      format(if (is.na(points)) 3^q else points^q, big.mark = ",", scientific = FALSE),
      .gi_product_nodes(),
      if (is.null(integration$points)) "" else ", or fewer points"),
      class = "latents_bad_argument", call = NULL))
  }
  list(method = "gauss_hermite", points = as.integer(points))
}

#' The rule a fit starts from
#' @param integration Result of `.fmq_integration()`.
#' @param q Number of factors.
#' @param seed The fit's seed, or `NULL`.
#' @param n_patterns Number of response patterns: a Monte Carlo rule has a
#'   set of draws for each.
#' @return A rule of `.agh_rule()` or `.agh_rule_monte_carlo()`.
#' @noRd
.fmq_rule <- function(integration, q, seed, n_patterns) {
  if (identical(integration$method, "montecarlo")) {
    return(.agh_rule_monte_carlo(integration$points, q, seed %||% .gi_monte_carlo_seed(),
                                 n_sets = n_patterns))
  }
  .agh_rule(integration$points, q)
}

#' Points per factor of the next finer product rule
#'
#' About half as many again, an odd number (so the mode is a node): 11, 17,
#' 25; 13, 19, 29, 43, 65, 97. A Monte Carlo rule has no finer
#' one.
#' @param rule A rule.
#' @return The points, or `.Machine$integer.max` where there is none.
#' @noRd
.fmq_finer_size <- function(rule) {
  if (identical(rule$method, "montecarlo")) return(.Machine$integer.max)
  finer <- 2L * as.integer(floor(0.75 * rule$n_points)) + 1L
  if (finer > 100L) .Machine$integer.max else finer
}

#' The next finer product rule
#' @param rule A product rule.
#' @return The rule of `.fmq_finer_size()` points per factor.
#' @noRd
.fmq_finer <- function(rule) .agh_rule(.fmq_finer_size(rule), rule$n_random)

#' Points per factor of the rule a product rule's error is read against
#'
#' The next finer rule of the ladder, and 100 points, the most a rule has,
#' where that would be more: from 67 points on (reached from
#' `integration_points = 45`) the ladder's next step is past 100. A rule of
#' 100 points is read against the next coarser one, which overstates its
#' error.
#'
#' The finer rule is summed once, without scores, and is allowed
#' `.fmq_check_budget()` nodes, ten times what a rule the likelihood is
#' maximized on may have. With eight or nine factors the default rule of
#' three points a factor has no finer rule within that (five points are
#' 390,625 and 1,953,125 nodes): it is read against one point a factor, the
#' Laplace approximation, which again overstates the error. Such a fit is
#' reported with an integral that is not settled, as it was when the finer
#' rule was built whatever its size.
#' @param rule A product rule (`n_points`, `n_random`).
#' @return A whole number that is not the rule's own.
#' @noRd
.fmq_check_points <- function(rule) {
  points <- rule$n_points
  finer <- min(2L * as.integer(floor(0.75 * points)) + 1L, 100L)
  if (finer > points && finer^rule$n_random <= .fmq_check_budget()) return(finer)
  2L * as.integer(ceiling(points / 3)) - 1L
}

#' Most nodes of the product rule an integration error is read against
#' @noRd
.fmq_check_budget <- function() 10L * .gi_product_nodes()

#' Most points per factor of a product rule within a budget of nodes
#' @param q Number of factors.
#' @param budget Most nodes.
#' @return A whole number, at most 100.
#' @noRd
.fmq_points_within <- function(q, budget) {
  as.integer(min(100, floor(budget^(1 / q) + 1e-9)))
}

# ---------------------------------------------------------------------------
# The placement of the nodes and the marginal likelihood.

#' Each profile's linear predictors as functions of the standard effects
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmq_spec()`.
#' @return Per profile, a list with `slopes` (indicators by factors: the
#'   derivative of each linear predictor in `u`, `Lambda_k L_k`) and
#'   `offsets` (one per indicator, `Lambda_k alpha_k`).
#' @noRd
.fmq_predictors <- function(parameters, spec) {
  q <- spec$n_factors
  lapply(seq_len(spec$n_profiles), function(profile) {
    lambda <- matrix(parameters$loadings[profile, , ], spec$n_items, q)
    list(slopes = lambda %*% parameters$chol[[profile]],
         offsets = drop(lambda %*% parameters$means[profile, ]))
  })
}

#' Place each pattern's nodes in each profile
#'
#' The posterior mode of the standard effects `u` of every (pattern, profile)
#' pair and the Cholesky factor of the curvature there (`.agh_mode()`), from
#' the derivatives of the indicators' log densities in their linear
#' predictors: with `B = Lambda_k L_k` the gradient is `B' d` and the
#' information `B' diag(-d2) B`, which is positive semidefinite for every
#' response model here.
#' @param theta,spec,design,rule,start As for `.fmc_place()`; `start` an
#'   earlier location.
#' @return A list with `location` (`mode`, `factor`, `spread`, the inverse
#'   transpose of the factor in the same layout, and `log_det`, the log
#'   determinant of the spread; patterns stacked by profile), `rule` and
#'   `n_nodes`.
#' @noRd
.fmq_place <- function(theta, spec, design, rule, start = NULL) {
  parameters <- .fmq_unpack(theta, spec)
  q <- spec$n_factors
  n_patterns <- design$n_patterns
  profiles <- seq_len(spec$n_profiles)
  predictors <- .fmq_predictors(parameters, spec)
  rows_of <- function(profile) (profile - 1L) * n_patterns + seq_len(n_patterns)
  first_factor <- rep(seq_len(q), times = q)
  second_factor <- rep(seq_len(q), each = q)
  derivatives <- function(u) {
    parts <- lapply(profiles, function(profile) {
      slopes <- predictors[[profile]]$slopes
      linear <- sweep(u[rows_of(profile), , drop = FALSE] %*% t(slopes), 2L,
                      predictors[[profile]]$offsets, `+`)
      pieces <- lapply(seq_len(spec$n_items), function(item) {
        density <- .fmc_density(spec$family[item], spec$ordinal_model, design$values[, item],
                                matrix(linear[, item], ncol = 1L),
                                parameters$thresholds[[item]][profile, ], order = 2L)
        cbind(density$log_density[, 1L], density$first[[1L]][, 1L],
              -density$second[[1L]][[1L]][, 1L])
      })
      column <- function(which) {
        matrix(vapply(pieces, function(piece) piece[, which], numeric(n_patterns)),
               n_patterns, spec$n_items)
      }
      list(value = rowSums(column(1L)), gradient = column(2L) %*% slopes,
           information = column(3L) %*% (slopes[, first_factor, drop = FALSE] *
                                           slopes[, second_factor, drop = FALSE]))
    })
    list(value = unlist(lapply(parts, `[[`, "value")),
         gradient = do.call(rbind, lapply(parts, `[[`, "gradient")),
         information = do.call(rbind, lapply(parts, `[[`, "information")))
  }
  n_units <- n_patterns * spec$n_profiles
  usable <- !is.null(start$mode) && identical(dim(start$mode), c(n_units, q)) &&
    all(is.finite(start$mode))
  located <- .agh_mode(derivatives, if (usable) start$mode else matrix(0, n_units, q))
  factor <- located$factor
  attr(factor, "failed") <- NULL
  at <- function(a, b) a + (b - 1L) * q
  # The spread C = R^-T, column by column: R' x = e_b.
  spread <- do.call(cbind, lapply(seq_len(q), function(b) {
    unit <- matrix(0, n_units, q)
    unit[, b] <- 1
    .agh_batch_solve(factor, unit, q, transpose = TRUE)
  }))
  list(location = list(mode = located$mode, factor = factor, spread = spread,
                       log_det = -rowSums(log(factor[, at(seq_len(q), seq_len(q)),
                                                     drop = FALSE]))),
       rule = rule, n_nodes = nrow(rule$nodes))
}

#' The nodes of some (pattern, profile) pairs and their log weights
#'
#' Unit i's nodes are `u_im = mode_i + C_i t_m` and their log weights `log
#' |C_i| + log w_m - log phi_q(t_m) + log phi_q(u_im)`, as `.agh_nodes()`
#' gives them, summed over the factors and not over the nodes.
#' @param location From `.fmq_place()`.
#' @param rule A rule.
#' @param units The rows of the location.
#' @param sets The patterns of those rows: a Monte Carlo rule has a set of
#'   draws for each pattern, the same in every profile.
#' @return A list with `u` (per factor, units by nodes) and `log_weight`.
#' @noRd
.fmq_nodes <- function(location, rule, units, sets) {
  q <- ncol(location$mode)
  n_nodes <- nrow(rule$nodes)
  own <- !is.null(rule$unit_nodes)
  standard <- lapply(seq_len(q), function(b) {
    if (own) rule$unit_nodes[[b]][sets, , drop = FALSE] else
      matrix(rule$nodes[, b], length(units), n_nodes, byrow = TRUE)
  })
  u <- lapply(seq_len(q), function(a) {
    location$mode[units, a] + Reduce(`+`, lapply(seq_len(q), function(b) {
      location$spread[units, a + (b - 1L) * q] * standard[[b]]
    }))
  })
  rule_weight <- if (own) rule$log_weight[sets, , drop = FALSE] else
    matrix(rule$log_weight, length(units), n_nodes, byrow = TRUE)
  list(u = u, log_weight = location$log_det[units] +
         Reduce(`+`, lapply(u, stats::dnorm, log = TRUE)) + rule_weight)
}

#' The marginal likelihood of some patterns on their nodes
#' @param parameters Unpacked parameters.
#' @param spec,design,grid As for `.fmq_evaluate()`.
#' @param rows The patterns.
#' @param scores Whether to compute the scores.
#' @param transforms `NULL`, or one q by q matrix per profile: the factors
#'   whose posterior moments are returned are then `W_k f`, the rotated
#'   factors of profile k (R/factor-rotation-categorical.R).
#' @return A list with `log_likelihood` and `profile_posterior` and, with
#'   `scores`, `scores` (patterns by `spec$n` columns for the parameters that
#'   enter directly, then one column for each cell of each profile's Cholesky
#'   factor); with `scores` or `transforms`, `factor_mean` and
#'   `factor_square` (patterns by factors: the posterior means of the factors
#'   and of their squares).
#' @noRd
.fmq_evaluate_rows <- function(parameters, spec, design, grid, rows, scores,
                               transforms = NULL) {
  q <- spec$n_factors
  profiles <- seq_len(spec$n_profiles)
  items <- seq_len(spec$n_items)
  n_rows <- length(rows)
  cells <- .fmq_factor_cells(q)
  order <- if (scores) 1L else 0L
  per_profile <- lapply(profiles, function(profile) {
    nodes <- .fmq_nodes(grid$location, grid$rule,
                        (profile - 1L) * design$n_patterns + rows, rows)
    factor <- parameters$chol[[profile]]
    f <- lapply(seq_len(q), function(a) {
      parameters$means[profile, a] + Reduce(`+`, lapply(seq_len(a), function(b) {
        factor[a, b] * nodes$u[[b]]
      }))
    })
    densities <- lapply(items, function(item) {
      loading <- parameters$loadings[profile, item, ]
      linear <- Reduce(`+`, lapply(which(loading != 0), function(a) loading[a] * f[[a]])) %||%
        matrix(0, n_rows, grid$n_nodes)
      .fmc_density(spec$family[item], spec$ordinal_model, design$values[rows, item],
                   linear, parameters$thresholds[[item]][profile, ], order = order)
    })
    list(u = nodes$u, f = f, densities = densities,
         joint = parameters$log_pi[profile] + nodes$log_weight +
           Reduce(`+`, lapply(densities, `[[`, "log_density")))
  })
  joint <- lapply(per_profile, `[[`, "joint")
  broken <- vapply(joint, function(block) anyNA(block) || any(block == Inf), logical(1))
  if (any(broken)) {
    stop(errorCondition(
      "The conditional likelihood is not finite at a quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  log_likelihood <- .latents_log_sum_exp(do.call(cbind, joint))
  if (any(!is.finite(log_likelihood))) {
    stop(errorCondition(
      "A response pattern has no density at any quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  posterior <- lapply(joint, function(block) exp(block - log_likelihood))
  profile_posterior <- matrix(vapply(posterior, rowSums, numeric(n_rows)), n_rows,
                              spec$n_profiles)
  result <- list(log_likelihood = log_likelihood, profile_posterior = profile_posterior)
  if (!scores && is.null(transforms)) return(result)
  # A profile's factors as they are reported: its own, or their rotation.
  reported <- lapply(profiles, function(profile) {
    f <- per_profile[[profile]]$f
    if (is.null(transforms)) return(f)
    lapply(seq_len(q), function(a) {
      Reduce(`+`, lapply(seq_len(q), function(b) transforms[[profile]][a, b] * f[[b]]))
    })
  })
  moment <- function(power) {
    matrix(vapply(seq_len(q), function(a) {
      Reduce(`+`, lapply(profiles, function(profile) {
        rowSums(posterior[[profile]] * reported[[profile]][[a]]^power)
      }))
    }, numeric(n_rows)), n_rows, q)
  }
  result$factor_mean <- moment(1L)
  result$factor_square <- moment(2L)
  if (!scores) return(result)
  pi <- exp(parameters$log_pi)
  n_cells <- nrow(cells)
  # Fisher's identity on the nodes: every parameter but the logits enters
  # through the linear predictors lambda_kj' (alpha_k + L_k u), whose
  # derivative is f_a in lambda_kja, lambda_kja in alpha_ka and lambda_kja u_b
  # in the cell (a, b) of L_k.
  contributions <- unlist(lapply(profiles, function(profile) {
    piece <- per_profile[[profile]]
    weight <- posterior[[profile]]
    loadings <- matrix(parameters$loadings[profile, , ], spec$n_items, q)
    slopes <- lapply(piece$densities, function(density) weight * density$first[[1L]])
    force <- lapply(seq_len(q), function(a) {
      Reduce(`+`, lapply(which(loadings[, a] != 0), function(item) {
        loadings[item, a] * slopes[[item]]
      })) %||% matrix(0, n_rows, grid$n_nodes)
    })
    item_part <- unlist(lapply(items, function(item) {
      c(lapply(which(!is.na(spec$loading_index[profile, item, ])), function(a) {
        list(index = spec$loading_index[profile, item, a],
             value = rowSums(slopes[[item]] * piece$f[[a]]))
      }),
      Map(function(index, slope) list(index = index, value = rowSums(weight * slope)),
          spec$threshold_index[[item]][profile, ], piece$densities[[item]]$first[-1L]))
    }), recursive = FALSE)
    factor_part <- c(
      list(list(index = spec$logit_index[profile],
                value = profile_posterior[, profile] - pi[profile])),
      lapply(seq_len(q), function(a) {
        list(index = spec$mean_index[profile, a], value = rowSums(force[[a]]))
      }),
      lapply(seq_len(n_cells), function(cell) {
        list(index = spec$n + (profile - 1L) * n_cells + cell,
             value = rowSums(force[[cells[cell, 1L]]] * piece$u[[cells[cell, 2L]]]))
      }))
    c(factor_part, item_part)
  }), recursive = FALSE)
  contributions <- Filter(function(piece) !is.na(piece$index), contributions)
  index <- vapply(contributions, `[[`, numeric(1), "index")
  values <- matrix(vapply(contributions, `[[`, numeric(n_rows), "value"), n_rows,
                   length(contributions))
  result$scores <- values %*% (outer(index, seq_len(spec$n + spec$n_profiles * n_cells),
                                     `==`) + 0)
  result
}

#' Derivatives of the profiles' Cholesky factors in the packed vector
#' @param theta,spec As for `.fmq_evaluate()`.
#' @return A matrix with a row for each cell of each profile's factor
#'   (`.fmq_factor_cells()`, profile by profile) and a column per parameter,
#'   in the vector's own scale.
#' @noRd
.fmq_factor_jacobian <- function(theta, spec) {
  q <- spec$n_factors
  cells <- .fmq_factor_cells(q)
  n_cells <- nrow(cells)
  jacobian <- matrix(0, spec$n_profiles * n_cells, spec$n)
  Reduce(function(current, holder) {
    values <- unname(theta[holder$positions])
    working <- if (isTRUE(spec$working)) values else {
      .fmq_chart_inverse(.fmq_covariance(values, holder$kind, q), holder$kind, q)
    }
    block <- .fmq_complex_jacobian(function(point) {
      .fmq_chart(point, holder$kind, q)[cells]
    }, working)
    if (!isTRUE(spec$working)) {
      block <- block %*% solve(.fmq_complex_jacobian(function(point) {
        .fmq_reported(.fmq_chart(point, holder$kind, q), holder$kind, q)
      }, working))
    }
    rows <- as.vector(outer(seq_len(n_cells), (holder$profiles - 1L) * n_cells, `+`))
    current[rows, holder$positions] <- block[rep(seq_len(n_cells),
                                                 times = length(holder$profiles)), ,
                                             drop = FALSE]
    current
  }, .fmq_holders(spec), jacobian)
}

#' Cells of a patterns-by-nodes block of every profile and indicator at once
#' @noRd
.fmq_block_cells <- 4e6L

#' The marginal likelihood on placed nodes, with its scores
#'
#' The counterpart of `.fmc_evaluate()`, on blocks of patterns: the nodes of
#' a block are laid out from the location when the block is evaluated, so
#' the memory in use does not grow with the number of patterns or (beyond a
#' block of one pattern) with the nodes.
#' @param theta,spec,design,scores As for `.fmc_evaluate()`.
#' @param grid From `.fmq_place()`.
#' @param transforms As for `.fmq_evaluate_rows()`.
#' @return A list with `log_likelihood` (per pattern), `profile_posterior`
#'   and, with `scores`, `scores` (patterns by parameters, in the vector's
#'   own scale); with `scores` or `transforms`, `factor_mean` and
#'   `factor_square`.
#' @noRd
.fmq_evaluate <- function(theta, spec, design, grid, scores = TRUE, transforms = NULL) {
  parameters <- .fmq_unpack(theta, spec)
  n_patterns <- design$n_patterns
  kept <- spec$n_profiles * (if (scores) sum(spec$n_thresholds) + spec$n_items else 1L) +
    spec$n_profiles * (2L * spec$n_factors + 3L)
  size <- max(1L, .fmq_block_cells %/% (grid$n_nodes * kept))
  chunks <- split(seq_len(n_patterns), (seq_len(n_patterns) - 1L) %/% size)
  parts <- lapply(chunks, function(rows) {
    .fmq_evaluate_rows(parameters, spec, design, grid, rows, scores, transforms)
  })
  stack <- function(name) do.call(rbind, lapply(parts, `[[`, name))
  result <- list(
    log_likelihood = unlist(lapply(parts, `[[`, "log_likelihood"), use.names = FALSE),
    profile_posterior = stack("profile_posterior"))
  if (scores || !is.null(transforms)) {
    result$factor_mean <- stack("factor_mean")
    result$factor_square <- stack("factor_square")
  }
  if (!scores) return(result)
  raw <- stack("scores")
  direct <- seq_len(spec$n)
  result$scores <- raw[, direct, drop = FALSE] +
    raw[, -direct, drop = FALSE] %*% .fmq_factor_jacobian(theta, spec)
  # The chain rule to the working scale of the ordered thresholds.
  if (isTRUE(spec$working) && length(spec$ordered_groups) > 0L) {
    result$scores <- result$scores %*% .fmc_jacobian(theta, .fmq_plain(spec))
  }
  colnames(result$scores) <- spec$names
  result
}

#' The integration error of a rule at a point
#'
#' A product rule: the same placement is summed on the next finer rule
#' (`.fmq_check_points()`), and the changes of the patterns' log likelihoods
#' are added. A Monte Carlo rule: the Monte Carlo standard error of the log
#' likelihood, from an independent rule of the same number of draws (the
#' next seed; the one before for the largest seed) at the same placement; a pattern's draws serve every row that
#' gave it, so its squared difference is weighted by the square of their
#' number (`.gi_monte_carlo_se()`).
#' @param at,theta,spec,design,rule As for `.fmc_quadrature_error()`.
#' @return A single non-negative number, with the attributes `refinement`
#'   and `spacing` (zero: a Gauss-Hermite rule has no spacing).
#' @noRd
.fmq_quadrature_error <- function(at, theta, spec, design, rule) {
  monte_carlo <- identical(rule$method, "montecarlo")
  other <- if (monte_carlo) {
    # The next seed; the largest whole number a seed can be has none, and
    # takes the one before it.
    last <- rule$seed >= .Machine$integer.max
    .agh_rule_monte_carlo(rule$n_points, rule$n_random,
                          if (last) rule$seed - 1L else rule$seed + 1L,
                          n_sets = design$n_patterns, sequence = rule$sequence)
  } else .agh_rule(.fmq_check_points(rule), rule$n_random)
  grid <- list(location = at$grid$location, rule = other, n_nodes = nrow(other$nodes))
  change <- at$evaluation$log_likelihood -
    .fmq_evaluate(theta, spec, design, grid, scores = FALSE)$log_likelihood
  error <- if (monte_carlo) sqrt(sum(design$weights^2 * change^2) / 2) else
    sum(design$weights * abs(change))
  structure(error, refinement = error, spacing = 0)
}

# ---------------------------------------------------------------------------
# Starts, signs, identification.

#' Starting values for one start
#'
#' The thresholds of `.fmc_start()`. A confirmatory model starts with free
#' loadings between 0.5 and 1.5; an exploratory one with those on the first
#' factor and loadings between -1 and 1.5 on the others, so the factors do
#' not start as one. Free covariance matrices start with variances between
#' 0.5 and 2 and correlations between -0.2 and 0.5; free factor means are
#' standard normal. With two or more profiles whose thresholds differ, half
#' of the starts read the thresholds off a latent class solution in place of
#' the random partition (`.fmq_class_shares()`).
#' @param spec,design As for `.fmc_start()`.
#' @return A named packed vector.
#' @noRd
.fmq_start <- function(spec, design) {
  n_profiles <- spec$n_profiles
  q <- spec$n_factors
  shares <- matrix(stats::rexp(design$n_patterns * n_profiles)^2,
                   design$n_patterns, n_profiles)
  shares <- shares / rowSums(shares)
  # Half of the starts take their profiles from a latent class solution
  # (`.fmq_class_shares()`), the other half from the random shares: with
  # every start from the classes the search no longer reaches the maxima of
  # the other kind, which are now and then the higher ones. Not with
  # thresholds shared by the profiles (`intercepts = "equal"`): the shares
  # then set the profile sizes only, the classes tell the start nothing
  # about the factor means, and no number is drawn for the choice, so those
  # starts are the random ones.
  if (n_profiles > 1L && !identical(spec$intercepts, "equal") && stats::runif(1L) < 0.5) {
    shares <- .fmq_class_shares(spec, design, shares)
  }
  weighted <- design$weights * shares
  sizes <- colSums(weighted)
  cells_per_factor <- n_profiles * spec$n_items
  first <- stats::runif(cells_per_factor, 0.5, 1.5)
  others <- if (is.null(spec$sets)) stats::runif(cells_per_factor * (q - 1L), -1, 1.5) else
    stats::runif(cells_per_factor * (q - 1L), 0.5, 1.5)
  covariances <- lapply(seq_len(n_profiles), function(profile) {
    if (identical(spec$covariance[[profile]]$kind, "identity")) return(diag(q))
    spread <- if (identical(spec$covariance[[profile]]$kind, "free")) {
      sqrt(stats::runif(q, 0.5, 2))
    } else rep(1, q)
    correlation <- diag(q)
    cells <- .fmq_lower_cells(q)
    draws <- stats::runif(nrow(cells), -0.2, 0.5)
    correlation[cells] <- draws
    correlation[cells[, 2:1, drop = FALSE]] <- draws
    spread * correlation * rep(spread, each = q)
  })
  .fmq_pack(spec, list(
    pi = sizes / sum(sizes),
    thresholds = .fmc_start_thresholds(spec, design, weighted),
    loadings = array(c(first, others), c(n_profiles, spec$n_items, q)),
    means = rbind(0, matrix(stats::rnorm((n_profiles - 1L) * q), n_profiles - 1L, q)),
    covariances = covariances))
}

#' Profile shares from a latent class solution
#'
#' A factor mixture has two kinds of maxima where the profiles differ in
#' their thresholds: one in which the profiles carry the differences between
#' groups of respondents and the factors what is left within them, and one
#' in which the factors carry those differences (two groups high on
#' different sets of items are also a negative factor correlation). Random
#' shares give profiles that start alike, so the factors take the
#' differences first and the search often ends at the second kind where
#' the first is higher: with two factors of three binary items it missed the
#' highest known log likelihood in 5 to 7 of 20 simulated samples, the factor
#' correlation then negative where the true one is 0.4. EM steps of the
#' latent class model, the indicators independent within a profile, move the
#' shares to the first kind before any factor is fitted. With half of the
#' starts from them the search reached the highest known log likelihood in
#' all 20 samples of 5000 rows, and in 17 of 20 of 1500 rows, less than 1.5
#' below it in the other three.
#' @param spec,design As for `.fmq_start()`.
#' @param shares Patterns by profiles: the shares to start from.
#' @param iterations Number of EM steps.
#' @return Patterns by profiles: the posterior shares.
#' @noRd
.fmq_class_shares <- function(spec, design, shares, iterations = 50L) {
  values <- design$values
  profiles <- seq_len(spec$n_profiles)
  step <- function(shares) {
    weighted <- design$weights * shares
    per_item <- lapply(seq_len(spec$n_items), function(item) {
      response <- values[, item]
      observed <- !is.na(response)
      seen <- response[observed]
      vapply(profiles, function(profile) {
        weight <- weighted[observed, profile]
        density <- numeric(length(response))
        density[observed] <- if (identical(spec$family[item], "count")) {
          stats::dpois(seen, max(sum(weight * seen) / max(sum(weight), 1e-8), 0.05), log = TRUE)
        } else {
          counts <- vapply(seq_len(spec$n_categories[item]), function(category) {
            sum(weight[seen == category])
          }, numeric(1)) + 0.5
          log(counts / sum(counts))[seen]
        }
        density
      }, numeric(nrow(values)))
    })
    sizes <- colSums(weighted) + 1e-8
    joint <- sweep(Reduce(`+`, per_item), 2L, log(sizes / sum(sizes)), `+`)
    exp(joint - .latents_log_sum_exp(joint))
  }
  Reduce(function(current, index) step(current), seq_len(iterations), shares)
}

#' Turn each factor's free sign so that its loadings sum to a positive number
#'
#' A reference loading or Rasch loadings leave no sign free. With unit
#' variances the likelihood is the same when a factor's loadings, its means
#' and its covariances with the other factors all change sign: in every
#' profile at once where the loadings, the means or the correlations are
#' shared by the profiles, and in one profile alone otherwise.
#' @param theta The packed vector, on the working scale.
#' @param spec Result of `.fmq_spec()`, working.
#' @return `theta`, with each free sign turned positive.
#' @noRd
.fmq_canonical_sign <- function(theta, spec) {
  if (spec$rasch || spec$reference) return(theta)
  q <- spec$n_factors
  profiles <- seq_len(spec$n_profiles)
  joint <- !identical(spec$loadings, "varying") ||
    identical(spec$covariance[[1L]]$kind, "correlation")
  groups <- if (joint) list(profiles) else as.list(profiles)
  natural <- .fmq_natural(theta, spec)
  cells <- .fmq_lower_cells(q)
  turned <- Reduce(function(current, turn) {
    group <- groups[[turn[1L]]]
    a <- turn[2L]
    loadings <- unique(stats::na.omit(as.vector(spec$loading_index[group, , a])))
    if (length(loadings) == 0L || sum(current[loadings]) >= 0) return(current)
    with_a <- cells[, 1L] == a | cells[, 2L] == a
    covariances <- unique(unlist(lapply(spec$covariance[group], function(entry) {
      if (length(entry$covariance)) entry$covariance[with_a]
    })))
    positions <- c(loadings, stats::na.omit(as.vector(spec$mean_index[group, a])),
                   covariances)
    current[positions] <- -current[positions]
    current
  }, asplit(as.matrix(expand.grid(seq_along(groups), seq_len(q))), 1L), natural)
  if (identical(turned, natural)) return(theta)
  stats::setNames(.fmq_to_working(turned, spec), names(theta))
}

#' Rank of the Jacobian of the response table's probabilities
#'
#' As `.fmc_jacobian_rank()`, at a fixed generic point, the table summed on
#' an adaptive product rule of 21 points a factor (two factors), 13 (three)
#' or 9 (four). Tables of more than 4096 cells (1024 from three factors on),
#' models with a count and models of more than four factors are not judged.
#'
#' A direction the table does not move is zero in the integral and only
#' nearly so in a sum on nodes. Among uncorrelated factors of two binary
#' items, where each factor has one such direction, all but one were below
#' 1e-12 of the largest singular value and that one was 4e-8 with three
#' factors on 13 points, and 4e-5, 1e-5, 2e-6 and 4e-7 with four on 5, 7, 9
#' and 11 points; the smallest singular values of identified models of four
#' factors were 1e-4 and above. Four factors are therefore read on nine
#' points with a threshold of 1e-5 in place of 1e-7. Five factors of two
#' items on seven points took 20 seconds and left no such margin (review
#' 2026-12-24).
#' @param spec Result of `.fmq_spec()`.
#' @return The rank, or `NA` where it is not judged.
#' @noRd
.fmq_jacobian_rank <- function(spec) {
  q <- spec$n_factors
  max_cells <- if (q <= 2L) 4096L else 1024L
  if (q > 4L || any(spec$family == "count") ||
      sum(log2(spec$n_categories)) > log2(max_cells)) {
    return(NA_integer_)
  }
  points <- c(21L, 21L, 13L, 9L)[q]
  cells <- as.matrix(expand.grid(lapply(spec$n_categories, seq_len)))
  design <- .fmc_design(matrix(as.numeric(cells), nrow(cells), spec$n_items))
  wave <- function(size, shift) sin(seq_len(size) + shift)
  n_profiles <- spec$n_profiles
  lower <- .fmq_lower_cells(q)
  theta <- .fmq_pack(spec, list(
    pi = (2 + wave(n_profiles, 0.5)) / sum(2 + wave(n_profiles, 0.5)),
    thresholds = lapply(seq_len(spec$n_items), function(item) {
      cuts <- spec$n_thresholds[item]
      rows <- lapply(seq_len(n_profiles), function(profile) {
        0.7 * wave(1L, 3 * item + 7 * profile) +
          cumsum(c(0, 0.6 + 0.3 * wave(cuts - 1L, item + 5 * profile)))
      })
      matrix(unlist(rows), n_profiles, cuts, byrow = TRUE)
    }),
    loadings = array(1 + 0.4 * wave(n_profiles * spec$n_items * q, 11),
                     c(n_profiles, spec$n_items, q)),
    means = rbind(0, matrix(0.8 * wave((n_profiles - 1L) * q, 17), n_profiles - 1L, q)),
    covariances = lapply(seq_len(n_profiles), function(profile) {
      spread <- if (identical(spec$covariance[[profile]]$kind, "free")) {
        sqrt(1 + 0.5 * wave(q, 23 + 3 * profile))
      } else rep(1, q)
      correlation <- diag(q)
      values <- 0.3 * wave(nrow(lower), 29 + 5 * profile)
      correlation[lower] <- values
      correlation[lower[, 2:1, drop = FALSE]] <- values
      spread * correlation * rep(spread, each = q)
    })))
  at <- .fmc_at(theta, spec, design, .agh_rule(points, q))
  jacobian <- exp(at$evaluation$log_likelihood) * at$evaluation$scores
  singular <- svd(jacobian, nu = 0L, nv = 0L)$d
  sum(singular > (if (q <= 3L) 1e-7 else 1e-5) * singular[1L])
}

# ---------------------------------------------------------------------------
# The pieces of the fit and its tables.

#' Whether a free factor covariance matrix has met the edge of its space
#' @param parameters Unpacked parameters.
#' @param spec Result of `.fmq_spec()`.
#' @param min_factor_variance The lower bound of a variance.
#' @return `TRUE` when a free covariance or correlation matrix has a
#'   conditional variance (a squared diagonal entry of its Cholesky factor)
#'   within one percent of the bound.
#' @noRd
.fmq_variance_boundary <- function(parameters, spec, min_factor_variance) {
  any(vapply(seq_len(spec$n_profiles), function(profile) {
    !identical(spec$covariance[[profile]]$kind, "identity") &&
      min(diag(parameters$chol[[profile]]))^2 <= 1.01 * min_factor_variance
  }, logical(1)))
}

#' The pairs of profiles of several factors whose parameters are the same
#'
#' As `.fmc_coincident()`, the two covariance matrices compared as the one
#' variance is: by the logs of their variances and by their correlations,
#' neither of which changes with the scale of a factor. Compared entry by
#' entry, variances of 0.001 and 0.0019 are within a tolerance of 0.001 and
#' variances of 1000 and 1000.5 are not.
#'
#' A factor turned round (its loadings, its mean and its correlations with
#' the other factors with the opposite sign) is the same factor. Where each
#' profile has its own loadings and the profiles share the correlations, the
#' sign of a factor is settled for the profiles together
#' (`.fmq_canonical_sign()`), and a profile can be another with every
#' factor turned: the same responses under parameters that differ. Two
#' profiles are therefore compared after each factor of the second is
#' turned the way that brings it nearest the first.
#' @param parameters Result of `.fmq_unpack()`.
#' @param tolerance The largest absolute difference of a threshold, a
#'   loading, a factor mean, a log variance or a correlation between two
#'   profiles that are the same.
#' @return A two-column integer matrix, as `.fmc_coincident()`.
#' @noRd
.fmq_coincident <- function(parameters, tolerance) {
  n_profiles <- nrow(parameters$thresholds[[1L]])
  none <- matrix(integer(), 0L, 2L)
  if (n_profiles < 2L) return(none)
  q <- ncol(parameters$means)
  cells <- .fmq_lower_cells(q)
  thresholds <- do.call(cbind, parameters$thresholds)
  loadings <- array(parameters$loadings,
                    c(n_profiles, length(parameters$loadings) %/% (n_profiles * q), q))
  of <- function(profile) {
    covariance <- parameters$covariances[[profile]]
    spread <- sqrt(diag(covariance))
    list(thresholds = thresholds[profile, ], loadings = loadings[profile, , ],
         means = parameters$means[profile, ], log_variance = 2 * log(spread),
         correlation = (covariance / tcrossprod(spread))[cells])
  }
  apart <- function(first, second) {
    max(abs(unlist(first) - unlist(second)))
  }
  # The second profile with each factor turned the way that brings its
  # loadings and its mean nearest the first's.
  turned <- function(first, second) {
    sign <- vapply(seq_len(q), function(a) {
      column <- function(profile, by) c(by * matrix(profile$loadings, ncol = q)[, a],
                                         by * profile$means[a])
      if (apart(column(first, 1), column(second, -1)) <
          apart(column(first, 1), column(second, 1))) -1 else 1
    }, numeric(1))
    second$loadings <- sweep(matrix(second$loadings, ncol = q), 2L, sign, `*`)
    second$means <- sign * second$means
    second$correlation <- sign[cells[, 1L]] * sign[cells[, 2L]] * second$correlation
    second
  }
  pairs <- t(utils::combn(n_profiles, 2L))
  same <- vapply(seq_len(nrow(pairs)), function(row) {
    first <- of(pairs[row, 1L])
    isTRUE(apart(first, turned(first, of(pairs[row, 2L]))) <= tolerance)
  }, logical(1))
  pairs[same, , drop = FALSE]
}

#' The mean and variance of each indicator's linear predictor in each profile
#' @param parameters Unpacked parameters of a model of several factors.
#' @param spec Result of `.fmq_spec()`.
#' @return `parameters` with `predictor_mean` and `predictor_variance`
#'   (profiles by indicators): `lambda_kj' alpha_k` and `lambda_kj' Psi_k
#'   lambda_kj`.
#' @noRd
.fmq_predictor_moments <- function(parameters, spec) {
  per_profile <- lapply(seq_len(spec$n_profiles), function(profile) {
    lambda <- matrix(parameters$loadings[profile, , ], spec$n_items, spec$n_factors)
    list(mean = drop(lambda %*% parameters$means[profile, ]),
         variance = rowSums((lambda %*% parameters$covariances[[profile]]) * lambda))
  })
  bind <- function(name) {
    matrix(unlist(lapply(per_profile, `[[`, name)), spec$n_profiles, spec$n_items,
           byrow = TRUE)
  }
  parameters$predictor_mean <- bind("mean")
  parameters$predictor_variance <- bind("variance")
  parameters$variances <- rep(1, spec$n_profiles)
  parameters$means <- rep(0, spec$n_profiles)
  parameters
}

#' The factor scores of a fit of several factors
#' @param evaluation From `.fmq_evaluate()` with scores.
#' @param spec Result of `.fmq_spec()`.
#' @param rows The informative rows.
#' @param pattern Each informative row's pattern.
#' @param n_rows Rows of the data.
#' @return A data frame with one row per row of the data and factor:
#'   `factor`, `estimate` (the posterior mean over the profiles and the
#'   factor) and `standard_deviation`; `row` first.
#' @noRd
.fmq_factor_scores <- function(evaluation, spec, rows, pattern, n_rows) {
  q <- spec$n_factors
  spread <- sqrt(pmax(evaluation$factor_square - evaluation$factor_mean^2, 0))
  full <- function(block) {
    values <- matrix(NA_real_, n_rows, q)
    values[rows, ] <- block[pattern, , drop = FALSE]
    as.vector(values)
  }
  data.frame(row = rep(seq_len(n_rows), times = q),
             factor = rep(spec$factor_names, each = n_rows),
             estimate = full(evaluation$factor_mean),
             standard_deviation = full(spread), stringsAsFactors = FALSE)
}

#' Where each packed parameter sits
#' @param spec Result of `.fmq_spec()`.
#' @return As `.fmc_parameter_layout()`, with `factor` and `with` (the two
#'   factors of a covariance; `factor` alone for a loading, a mean or a
#'   variance).
#' @noRd
.fmq_parameter_layout <- function(spec) {
  q <- spec$n_factors
  n_profiles <- spec$n_profiles
  lower <- .fmq_lower_cells(q)
  frame <- function(index, profile, item = NA_integer_, cut = NA_integer_,
                    factor = NA_integer_, with = NA_integer_) {
    data.frame(index = as.vector(index), profile = profile, item = item, cut = cut,
               factor = factor, with = with)
  }
  loading <- spec$loading_index
  cells <- rbind(
    frame(spec$logit_index, seq_len(n_profiles)),
    do.call(rbind, lapply(seq_len(spec$n_items), function(item) {
      index <- spec$threshold_index[[item]]
      frame(index, as.vector(row(index)), item = item, cut = as.vector(col(index)))
    })),
    frame(loading, as.vector(slice.index(loading, 1L)),
          item = as.vector(slice.index(loading, 2L)),
          factor = as.vector(slice.index(loading, 3L))),
    frame(spec$mean_index, as.vector(row(spec$mean_index)),
          factor = as.vector(col(spec$mean_index))),
    do.call(rbind, lapply(seq_len(n_profiles), function(profile) {
      entry <- spec$covariance[[profile]]
      rbind(if (length(entry$variance)) frame(entry$variance, profile,
                                              factor = seq_len(q), with = seq_len(q)),
            if (length(entry$covariance)) frame(entry$covariance, profile,
                                                factor = lower[, 1L], with = lower[, 2L]))
    })))
  cells <- cells[!is.na(cells$index), , drop = FALSE]
  shared <- tapply(cells$profile, cells$index, function(values) length(unique(values)) > 1L)
  first <- cells[!duplicated(cells$index), , drop = FALSE]
  first <- first[match(seq_len(spec$n), first$index), , drop = FALSE]
  data.frame(parameter = spec$names, block = spec$block,
             profile = ifelse(shared[as.character(first$index)], NA_integer_, first$profile),
             indicator = spec$items[first$item], cut = first$cut,
             factor = spec$factor_names[first$factor], with = spec$factor_names[first$with],
             row.names = NULL, stringsAsFactors = FALSE)
}

#' The loadings, factor means and factor covariances of a fit of several
#' factors
#' @param fit The fit.
#' @param what `"loadings"`, `"factor_means"` or `"factor_covariances"`.
#' @param coefficients The coefficient table (layout and inference).
#' @return A data frame: a row for every loading that is free or fixed at
#'   one, every factor mean and every variance and covariance in every
#'   profile, a fixed value without a standard error. A variance's standard
#'   error and interval are those of its logarithm, by the delta method and
#'   by exponentiating the bounds.
#' @noRd
.fmq_table <- function(fit, what, coefficients) {
  spec <- fit$spec
  q <- spec$n_factors
  n_profiles <- spec$n_profiles
  parameters <- fit$parameters
  measured <- c("standard_error", "conf_low", "conf_high", "boundary")
  inference <- function(index) {
    found <- coefficients[match(index, seq_len(spec$n)), measured, drop = FALSE]
    # A fixed value is not at a bound.
    found$boundary <- found$boundary %in% TRUE
    found
  }
  if (identical(what, "loadings")) {
    index <- spec$loading_index
    shown <- which(!is.na(index) | parameters$loadings != 0, arr.ind = TRUE)
    shown <- shown[order(shown[, 1L], shown[, 2L], shown[, 3L]), , drop = FALSE]
    return(data.frame(profile = shown[, 1L], indicator = spec$items[shown[, 2L]],
                      factor = spec$factor_names[shown[, 3L]],
                      loading = parameters$loadings[shown], inference(index[shown]),
                      row.names = NULL, stringsAsFactors = FALSE))
  }
  if (identical(what, "factor_means")) {
    return(data.frame(profile = rep(seq_len(n_profiles), each = q),
                      factor = rep(spec$factor_names, times = n_profiles),
                      mean = as.vector(t(parameters$means)),
                      inference(as.vector(t(spec$mean_index))),
                      row.names = NULL, stringsAsFactors = FALSE))
  }
  cells <- .fmq_factor_cells(q)
  lower <- .fmq_lower_cells(q)
  do.call(rbind, lapply(seq_len(n_profiles), function(profile) {
    entry <- spec$covariance[[profile]]
    covariance <- parameters$covariances[[profile]]
    diagonal <- cells[, 1L] == cells[, 2L]
    index <- rep(NA_integer_, nrow(cells))
    if (length(entry$variance)) index[diagonal] <- entry$variance
    if (length(entry$covariance)) {
      index[!diagonal] <- entry$covariance[match(
        paste(cells[!diagonal, 1L], cells[!diagonal, 2L]), paste(lower[, 1L], lower[, 2L]))]
    }
    frame <- data.frame(profile = profile, factor = spec$factor_names[cells[, 1L]],
                        with = spec$factor_names[cells[, 2L]], covariance = covariance[cells],
                        inference(index), row.names = NULL, stringsAsFactors = FALSE)
    logged <- diagonal & !is.na(index)
    frame$standard_error[logged] <- frame$standard_error[logged] * frame$covariance[logged]
    frame$conf_low[logged] <- exp(frame$conf_low[logged])
    frame$conf_high[logged] <- exp(frame$conf_high[logged])
    frame
  }))
}
