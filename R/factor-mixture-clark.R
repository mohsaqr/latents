# Factor mixture models with a mean structure: Clark et al.'s (2013) sequence.
#
# Within profile k the indicators are x | k ~ N(mu_k, Sigma_k) with
#
#   mu_k    = nu_k + Lambda_k alpha_k,
#   Sigma_k = Lambda_k Phi_k Lambda_k' + Theta_k,
#
# q factors of mean alpha_k and covariance Phi_k, Lambda_k a d by q loading
# matrix and Theta_k a diagonal matrix of unique variances. The loadings are
# identified by fixing the first q rows of Lambda at the identity (the first
# loading of each factor is one, the reference-indicator parameterization of
# Clark et al. and of Mplus; for one factor, the first indicator's loading).
# The models are
#
#   FMM1   intercepts equal, factor means varying, factor variance zero
#          (latent class factor analysis), loadings equal;
#   FMM2   as FMM1 with the factor covariance free in each profile;
#   FMM3   intercepts free in each profile, factor means zero, factor
#          covariance free in each profile, loadings equal;
#   FMM4   as FMM3 with the loadings free in each profile;
#   FMM2E  as FMM2 with the factor covariance free and equal across profiles
#          (a restriction of FMM2 that Clark et al. do not number);
#
# and, suffixed R, the same with unique variances free in each profile. With
# equal intercepts the first profile's factor means are zero.
#
# The structure is one more covariance structure of the profile engine; with
# equal intercepts it also structures the means. Given the posteriors, the
# M-step maximizes the profile-weighted normal likelihood of the profiles'
# weighted means and scatter by expectation-conditional maximization (Meng &
# Rubin, 1993): the intercepts and factor means in closed form by generalized
# least squares, which is an exact conditional maximum of that likelihood, and
# then the loadings, unique variances and factor covariances by one
# expectation step over the factors followed by conditional maximization of
# the expected complete-data likelihood, x = nu + Lambda eta + e (Rubin &
# Thayer, 1982). Every step raises the M-step objective, so each EM iteration
# is a generalized EM step. A unique variance, and every nonzero eigenvalue of
# the common covariance Lambda Phi Lambda' the factors imply, is held at or
# above `min_variance`; the bounded conditional maximum clips it there. The
# bound is on Lambda Phi Lambda', not on Phi, because Phi is in the units of
# the reference indicators: a bound on Phi would change the model with the
# order of `vars`. Mplus has no such bound.
#
# Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., & Rose,
# R. J. (2013). Models and strategies for factor mixture analysis: An example
# concerning the structure underlying psychological disorders. Structural
# Equation Modeling, 20, 681-703.
# Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
# ECM algorithm: A general framework. Biometrika, 80, 267-278.

#' Is a structure code one of Clark et al.'s factor mixture models?
#' @param structure A structure code.
#' @return A single logical.
#' @noRd
.latents_is_clark_structure <- function(structure) {
  identical(.latents_factor_structure(structure)$family, "clark")
}

#' Does a fit's structure tie its profile means together?
#'
#' Equal intercepts make every profile mean `nu + Lambda alpha_k`, so the
#' means are coordinates of the structure rather than free parameters.
#' @param object A fitted model.
#' @return A single logical.
#' @noRd
.latents_structured_means <- function(object) {
  isTRUE(.latents_factor_structure(object$covariance_structure)$intercepts_shared)
}

#' The free mean parameters outside a covariance structure
#'
#' One mean per profile and indicator, except for a structure that ties the
#' means together, whose mean parameters it counts itself.
#' @param structure A structure code, or `NULL`.
#' @param k,d Profiles and indicators.
#' @return A single integer.
#' @noRd
.latents_structure_mean_parameters <- function(structure, k, d) {
  if (isTRUE(.latents_factor_structure(structure)$intercepts_shared)) 0L else
    as.integer(k * d)
}

#' How many free parameters a Clark structure has
#'
#' `d q - q^2` loadings per loading matrix (the first `q` rows are fixed;
#' with a pattern, the loadings it names besides the references),
#' `q (q + 1) / 2` factor variances and covariances per free factor
#' covariance, `d` unique variances per set and, with equal intercepts, `d`
#' intercepts and `q` factor means for every profile but the first.
#' @param factor From `.latents_factor_structure()`.
#' @param k,d Profiles and indicators.
#' @return A single integer.
#' @noRd
.latents_clark_parameters <- function(factor, k, d) {
  q <- factor$n_factors
  per_matrix <- if (is.null(factor$sets)) d * q - q * q else
    sum(.latents_factor_layout(factor, d)$free)
  loadings <- per_matrix * if (factor$loadings_shared) 1L else k
  covariances <- q * (q + 1L) / 2L *
    switch(factor$factor_variances, zero = 0L, equal = 1L, varying = k)
  uniquenesses <- d * if (factor$uniqueness_shared) 1L else k
  means <- if (factor$intercepts_shared) d + (k - 1L) * q else 0L
  as.integer(loadings + covariances + uniquenesses + means)
}

#' The model a set of `fmm()` switches names
#'
#' Intercepts varying and factor variances equal are the mixtures of factor
#' analysers (pgmm's codes, with `cor` when two or more factors named by
#' their indicators are correlated; R/factor-mixture-correlated.R); every
#' other identified combination is one of Clark et al.'s models, coded
#' `FMM<model>[R]-<q>` with `<model>` one of `1`, `2E`, `2`, `3` and `4`
#' (`.latents_clark_models()`).
#' @param loadings,variance_model,intercepts,factor_variances The switches.
#' @param n_factors,n_profiles The numbers of factors and profiles.
#' @param confirmatory Whether the factors are named by their indicators.
#' @param check_profiles Whether a latent class factor analysis with too few
#'   profiles is refused here; `FALSE` for a caller that fits several numbers
#'   of profiles and checks each where it is fitted.
#' @return A single code; raises `latents_bad_argument` for a combination that
#'   defines no model and `latents_unidentified` for a latent class factor
#'   analysis with too few profiles.
#' @noRd
.latents_fmm_code <- function(loadings, variance_model, intercepts,
                              factor_variances, n_factors, n_profiles,
                              confirmatory = FALSE, check_profiles = TRUE) {
  if (identical(intercepts, "varying") &&
      factor_variances %in% c("equal", "uncorrelated")) {
    correlated <- confirmatory && n_factors > 1L && identical(factor_variances, "equal")
    return(.latents_factor_code(loadings, variance_model, n_factors, correlated))
  }
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (identical(factor_variances, "zero") && identical(intercepts, "varying")) {
    bad(paste(
      "With `factor_variances = \"zero\"` and intercepts varying across profiles",
      "the factors have neither variance nor a mean, so they explain nothing:",
      "that is lpa(model = \"EEI\") or \"VVI\". Give `intercepts = \"equal\"` for",
      "latent class factor analysis (Clark et al.'s FMM-1)."))
  }
  if (identical(intercepts, "equal") && identical(loadings, "varying")) {
    bad(paste(
      "Equal intercepts compare the profiles' factor means on one scale, which",
      "needs equal loadings (Clark et al.'s FMM-1 and FMM-2). With loadings",
      "varying, the intercepts vary too: `intercepts = \"varying\"` (FMM-4)."))
  }
  # Factors named by their indicators are checked with their pattern
  # (`.latents_require_lcfa_profiles()`), which this function does not see.
  if (identical(factor_variances, "zero") && !confirmatory && check_profiles) {
    .latents_lcfa_refuse(n_factors, n_profiles)
  }
  models <- .latents_clark_models()
  model <- models$model[models$intercepts_shared == identical(intercepts, "equal") &
                          models$loadings_shared == identical(loadings, "equal") &
                          models$factor_variances == factor_variances]
  stopifnot("the switches name one model" = length(model) == 1L)
  sprintf("FMM%s%s-%d", model, if (identical(variance_model, "varying")) "R" else "",
          as.integer(n_factors))
}

#' Refuse latent class factor analysis with too few profiles
#'
#' In FMM-1 the factors have no variance within a profile, so `q` factors are
#' identified only by the differences between at least `q + 1` profiles.
#' @param n_factors,n_profiles The counts.
#' @return `NULL`, invisibly; raises `latents_unidentified` when
#'   `n_profiles - 1 < n_factors`.
#' @noRd
.latents_lcfa_refuse <- function(n_factors, n_profiles) {
  if (n_profiles - 1L >= n_factors) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "Latent class factor analysis (`factor_variances = \"zero\"`, FMM-1) identifies",
    "%d factor%s only from the differences between at least %d profiles;",
    "`n_profiles` is %d."), as.integer(n_factors), if (n_factors == 1) "" else "s",
    as.integer(n_factors) + 1L, as.integer(n_profiles)),
    class = "latents_unidentified", call = NULL))
}

#' The mean differences of a latent class factor analysis by its parameters
#' @param layout From `.latents_factor_layout()`.
#' @param loadings The d by q loadings.
#' @param means The q by K - 1 factor means of the profiles after the first.
#' @return The Jacobian of `loadings %*% means` (as a vector) in the free
#'   loadings and then the factor means.
#' @noRd
.latents_lcfa_jacobian <- function(layout, loadings, means) {
  d <- nrow(loadings)
  q <- ncol(loadings)
  columns <- ncol(means)
  free <- which(layout$free, arr.ind = TRUE)
  by_loading <- vapply(seq_len(nrow(free)), function(index) {
    change <- matrix(0, d, columns)
    change[free[index, 1L], ] <- means[free[index, 2L], ]
    as.vector(change)
  }, numeric(d * columns))
  by_mean <- vapply(seq_len(q * columns), function(index) {
    change <- matrix(0, d, columns)
    change[, (index - 1L) %/% q + 1L] <- loadings[, (index - 1L) %% q + 1L]
    as.vector(change)
  }, numeric(d * columns))
  cbind(matrix(by_loading, d * columns), by_mean)
}

#' Whether the profiles identify a latent class factor analysis with a pattern
#'
#' FMM-1 has `mu_k = nu + Lambda alpha_k` with `alpha_1 = 0` and one diagonal
#' covariance, so the profile means of an unrestricted profile model with
#' equal variances are identified, and the factor part is identified when
#' `Lambda` and `A = (alpha_2, ..., alpha_K)` are functions of the d by K - 1
#' matrix of mean differences `M = Lambda A`. Without a pattern that needs
#' `K - 1 >= q`: fewer columns leave `M` of rank below `q`, and any `Lambda`
#' whose columns span it will do. A pattern holds loadings at zero and can
#' identify `Lambda` from fewer profiles: with each indicator on one factor,
#' the rows of factor `j` are `lambda_j alpha_j'`, a matrix of rank one whose
#' first row (the reference loading of one) is `alpha_j'`, whatever `K >= 2`.
#' The rule used is the general one: the Jacobian of `M` in the free loadings
#' and the factor means has full column rank at a generic point, which is
#' local identification wherever no factor has the same mean in every
#' profile.
#' @param factor A parsed Clark structure with `sets`.
#' @param n_profiles The number of profiles.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_lcfa_pattern_identified <- function(factor, n_profiles) {
  if (n_profiles < 2L) return(FALSE)
  q <- factor$n_factors
  if (n_profiles - 1L >= q) return(TRUE)
  factor$sets <- lapply(factor$sets, as.integer)
  d <- max(unlist(factor$sets, use.names = FALSE))
  layout <- .latents_factor_layout(factor, d)
  columns <- n_profiles - 1L
  # A generic point without the random stream: fractional parts of multiples
  # of the golden ratio, away from zero.
  generic <- function(n, from) 0.5 + ((from + seq_len(n)) * 0.6180339887498949) %% 1
  free <- which(layout$free, arr.ind = TRUE)
  loadings <- layout$fixed
  loadings[layout$free] <- generic(nrow(free), 0L)
  means <- matrix(generic(q * columns, nrow(free)), q, columns)
  jacobian <- .latents_lcfa_jacobian(layout, loadings, means)
  qr(jacobian, tol = 1e-8)$rank == ncol(jacobian)
}

#' Refuse a latent class factor analysis structure with too few profiles
#' @param structure A covariance structure code, factor or not.
#' @param n_profiles The number of profiles.
#' @return `NULL`, invisibly; see `.latents_lcfa_refuse()`. Factors named by
#'   their indicators are refused where their pattern does not identify them
#'   from the profiles (`.latents_lcfa_pattern_identified()`).
#' @noRd
.latents_require_lcfa_profiles <- function(structure, n_profiles) {
  factor <- .latents_factor_structure(structure)
  if (!identical(factor$factor_variances, "zero")) return(invisible(NULL))
  if (is.null(factor$sets)) return(.latents_lcfa_refuse(factor$n_factors, n_profiles))
  if (.latents_lcfa_pattern_identified(factor, n_profiles)) return(invisible(NULL))
  if (n_profiles < 2L) return(.latents_lcfa_refuse(1L, n_profiles))
  stop(errorCondition(sprintf(paste(
    "Latent class factor analysis (`factor_variances = \"zero\"`, FMM-1) does not",
    "identify these %d factors from the differences between %d profiles: an",
    "indicator that loads on several factors needs more profiles. Fit at least",
    "%d profiles, or give each indicator one factor."),
    as.integer(factor$n_factors), as.integer(n_profiles),
    as.integer(factor$n_factors) + 1L),
    class = "latents_unidentified", call = NULL))
}

#' The name of a Clark model, with its source
#' @param factor A parsed Clark structure (`.latents_factor_structure()`).
#' @return A single string, such as `"FMM-2 (Clark et al., 2013)"`.
#' @noRd
.latents_clark_title <- function(factor) {
  if (identical(factor$model, "2E")) {
    return("FMM-2E (Clark et al.'s FMM-2 with factor covariances equal across profiles)")
  }
  sprintf("FMM-%s (Clark et al., 2013)", factor$model)
}

#' The factor mixture models of Clark et al. (2013), and FMM-2E
#'
#' Clark et al. define four models. FMM-1, latent class factor analysis:
#' intercepts and loadings equal across profiles, factor variances zero.
#' FMM-2: as FMM-1 with the factor covariances free in each profile. FMM-3:
#' loadings equal, intercepts and factor covariances free in each profile.
#' FMM-4: intercepts, loadings and factor covariances free in each profile.
#' FMM-2E is FMM-2 with the factor covariances equal across profiles, a
#' restriction of FMM-2 that Clark et al. do not number. Each has an `R` form
#' with unique variances free in each profile.
#' @return A data frame, one row per model: `model` (the code's label),
#'   `intercepts_shared`, `loadings_shared` and `factor_variances`.
#' @noRd
.latents_clark_models <- function() {
  data.frame(model = c("1", "2E", "2", "3", "4"),
             intercepts_shared = c(TRUE, TRUE, TRUE, FALSE, FALSE),
             loadings_shared = c(TRUE, TRUE, TRUE, TRUE, FALSE),
             factor_variances = c("zero", "equal", "varying", "varying", "varying"),
             stringsAsFactors = FALSE)
}

#' The nonzero eigenvalues of the common covariance the factors imply
#'
#' Those of `Lambda Phi Lambda'`, computed as the eigenvalues of `R Phi R'`
#' with `R' R = Lambda' Lambda`. They do not depend on the order of the
#' indicators or on which indicators scale the factors. The reference rows of
#' a Clark structure make `Lambda' Lambda` at least the identity, so `R` exists.
#' @param phi A q by q factor covariance.
#' @param loadings The d by q loadings.
#' @return A list with `root` (`R`), `inner` (`R Phi R'`) and `values`.
#' @noRd
.latents_factor_common <- function(phi, loadings) {
  root <- chol(crossprod(loadings))
  inner <- root %*% ((phi + t(phi)) / 2) %*% t(root)
  inner <- (inner + t(inner)) / 2
  list(root = root, inner = inner,
       values = eigen(inner, symmetric = TRUE, only.values = TRUE)$values)
}

#' Bound a free factor covariance by the common variance it implies
#'
#' Every nonzero eigenvalue of `Lambda Phi Lambda'` is held at or above
#' `min_variance` (`.latents_factor_common()`). In `R Phi R'` the expected
#' complete-data likelihood keeps its form (`log |Phi|` and
#' `tr(Phi^-1 S)` change by a constant), so clipping the eigenvalues of
#' `R S R'` and mapping back is the conditional maximum under the bound.
#' A factor covariance the structure fixes at zero is not bounded; callers
#' handle it by the structure's flag.
#' @param block A q by q matrix, the unbounded conditional maximum.
#' @param loadings The d by q loadings it goes with.
#' @param min_variance The lower bound.
#' @return The bounded symmetric matrix; `block`, symmetrized, when no
#'   eigenvalue is below the bound.
#' @noRd
.latents_clark_bound <- function(block, loadings, min_variance) {
  block <- (block + t(block)) / 2
  common <- .latents_factor_common(block, loadings)
  if (min(common$values) >= min_variance) return(block)
  bounded <- .multilpa_bound_covariance(common$inner, min_variance)
  phi <- backsolve(common$root, t(backsolve(common$root, bounded)))
  (phi + t(phi)) / 2
}

#' The covariance and mean of one profile under a Clark state
#' @param state A Clark state (see `.latents_clark_maximize()`).
#' @param profile The profile.
#' @return A list with `loadings`, `phi`, `sigma` and `mean`.
#' @noRd
.latents_clark_profile <- function(state, profile) {
  d <- dim(state$loadings)[1L]
  q <- dim(state$loadings)[2L]
  loadings <- matrix(state$loadings[, , profile], d, q)
  phi <- matrix(state$factor_covariances[, , profile], q, q)
  sigma <- loadings %*% phi %*% t(loadings) + diag(state$uniquenesses[profile, ], d)
  list(loadings = loadings, phi = phi, sigma = (sigma + t(sigma)) / 2,
       mean = as.vector(state$intercepts[profile, ] +
                          loadings %*% state$factor_means[profile, ]))
}

#' Maximize a Clark structure given the profiles' weighted moments
#'
#' The state carries `loadings` (d by q by k, the first q rows the identity),
#' `factor_covariances` (q by q by k), `uniquenesses` (k by d), `intercepts`
#' (k by d) and `factor_means` (k by q, the first row zero); a shared block is
#' repeated in every profile.
#'
#' @param means The profiles' weighted means, k by d.
#' @param scatter A list of per-profile weighted scatter matrices about them.
#' @param weights The effective membership of each profile.
#' @param structure A Clark code.
#' @param min_variance The variance lower bound.
#' @param previous `NULL`, or the previous parameter list to start from.
#' @param steps The number of conditional maximization cycles.
#' @return A list with `means` (k by d), `covariances` (d by d by k),
#'   `loadings`, `factor_covariances`, `factor_variances_zero` (whether the
#'   structure fixes them at zero) and `factor_references` (`NULL` without a
#'   pattern).
#' @noRd
.latents_clark_maximize <- function(means, scatter, weights, structure, min_variance,
                                    previous = NULL,
                                    steps = .latents_factor_steps()) {
  factor <- .latents_factor_structure(structure)
  stopifnot(
    "`structure` must be a Clark code" = identical(factor$family, "clark"),
    "`means` must have one row per profile" =
      is.matrix(means) && nrow(means) == length(weights),
    "`scatter` must be one matrix per profile" =
      is.list(scatter) && length(scatter) == length(weights),
    "`steps` must be a positive whole number" = length(steps) == 1L && steps >= 1)
  k <- length(weights)
  samples <- lapply(seq_len(k), function(profile) {
    block <- scatter[[profile]] / weights[profile]
    (block + t(block)) / 2
  })
  state <- .latents_clark_warm(previous, factor, ncol(means), k, min_variance) %||%
    .latents_clark_initial(means, samples, weights, factor, min_variance)
  # Each cycle continues from the last one: a fixed-point iteration, which no
  # apply function expresses. Bounded by `steps`.
  for (cycle in seq_len(steps)) {
    state <- .latents_clark_cycle(state, means, samples, weights, factor, min_variance)
  }
  profiles <- lapply(seq_len(k), function(profile) .latents_clark_profile(state, profile))
  d <- ncol(means)
  list(means = t(matrix(vapply(profiles, `[[`, numeric(d), "mean"), d, k)),
       covariances = array(unlist(lapply(profiles, `[[`, "sigma"), use.names = FALSE),
                           c(d, d, k)),
       loadings = state$loadings, factor_covariances = state$factor_covariances,
       # FMM-1 fixes the factor covariances at zero: they carry no bound.
       factor_variances_zero = identical(factor$factor_variances, "zero"),
       # A pattern's references, which SQUAREM's chart reads (R/acceleration.R);
       # without one they are the first q indicators.
       factor_references = if (!is.null(factor$sets)) {
         .latents_factor_layout(factor, d)$references
       })
}

#' Principal-axis loadings of a covariance matrix in reference form
#'
#' The leading `q` principal axes scaled as in `.latents_factor_initial()`,
#' turned so that the first `q` rows are the identity: `Lambda T^-1` with
#' factor covariance `T T'`, `T` the first `q` rows.
#' @param block A d by d matrix.
#' @param q The number of factors.
#' @return A list with `loadings` (d by q) and `phi` (q by q), or `NULL` when
#'   the first rows are singular.
#' @noRd
.latents_clark_axes <- function(block, q) {
  d <- nrow(block)
  decomposition <- eigen((block + t(block)) / 2, symmetric = TRUE)
  rest <- if (q < d) mean(decomposition$values[-seq_len(q)]) else 0
  excess <- pmax(decomposition$values[seq_len(q)] - rest,
                 0.01 * abs(decomposition$values[seq_len(q)]), .Machine$double.eps)
  axes <- sweep(decomposition$vectors[, seq_len(q), drop = FALSE], 2L, sqrt(excess), "*")
  top <- axes[seq_len(q), , drop = FALSE]
  if (!is.finite(rcond(top)) || rcond(top) < 1e-8) return(NULL)
  list(loadings = axes %*% solve(top), phi = tcrossprod(top))
}

#' Starting values of a Clark structure from the profiles' moments
#'
#' The loadings are principal axes of the matrix the factors must explain:
#' the within-profile covariance when the intercepts vary, the total
#' covariance when they are equal, and the covariance of the profile means
#' when the factors have no variance. Varying loadings start from each
#' profile's own covariance.
#' @inheritParams .latents_clark_maximize
#' @param samples The per-profile weighted covariance matrices.
#' @param factor From `.latents_factor_structure()`.
#' @return A Clark state.
#' @noRd
.latents_clark_initial <- function(means, samples, weights, factor, min_variance) {
  d <- ncol(means)
  k <- nrow(means)
  q <- factor$n_factors
  shares <- weights / sum(weights)
  within <- Reduce(`+`, Map(`*`, samples, shares))
  grand <- colSums(means * shares)
  between <- crossprod(sweep(means, 2L, grand) * sqrt(shares))
  target <- switch(factor$factor_variances,
                   zero = between,
                   if (factor$intercepts_shared) within + between else within)
  # A pattern starts from each factor's own indicators
  # (R/factor-mixture-pattern.R).
  axes <- if (is.null(factor$sets)) function(block) .latents_clark_axes(block, q) else {
    layout <- .latents_factor_layout(factor, d)
    function(block) {
      start <- .latents_pattern_axes(block, layout, min_variance)
      if (all(is.finite(start$loadings)) && all(is.finite(start$phi))) start
    }
  }
  fallback <- if (is.null(factor$sets)) {
    list(loadings = rbind(diag(q), matrix(1, d - q, q)),
         phi = diag(sqrt(diag(within))[seq_len(q)]^2 / 2, q))
  } else {
    layout <- .latents_factor_layout(factor, d)
    list(loadings = layout$fixed + layout$free,
         phi = diag(diag(within)[layout$references] / 2, q))
  }
  shared <- axes(target) %||% fallback
  own <- lapply(samples, function(block) axes(block) %||% shared)
  pick <- function(profile) if (factor$loadings_shared) shared else own[[profile]]
  loadings <- lapply(seq_len(k), function(profile) pick(profile)$loadings)
  phis <- lapply(seq_len(k), function(profile) {
    if (identical(factor$factor_variances, "zero")) matrix(0, q, q) else pick(profile)$phi
  })
  uniqueness <- function(block, loadings, phi) {
    pmax(diag(block) - rowSums((loadings %*% phi) * loadings), 0.1 * diag(block),
         min_variance)
  }
  uniquenesses <- lapply(seq_len(k), function(profile) {
    block <- if (factor$uniqueness_shared) within else samples[[profile]]
    uniqueness(block, loadings[[profile]], phis[[profile]])
  })
  list(loadings = array(unlist(loadings, use.names = FALSE), c(d, q, k)),
       factor_covariances = array(unlist(phis, use.names = FALSE), c(q, q, k)),
       uniquenesses = matrix(unlist(uniquenesses, use.names = FALSE), k, d, byrow = TRUE),
       intercepts = means, factor_means = matrix(0, k, q))
}

#' A Clark state from the previous iteration's parameters
#'
#' The loadings and factor covariances are carried over (an extrapolated
#' factor covariance is bounded back to the constraint set) and the unique
#' variances are what they leave of the covariance diagonals. The intercepts
#' and factor means are solved again by the first conditional step.
#' @param previous `NULL`, or a parameter list.
#' @param factor From `.latents_factor_structure()`.
#' @param d,k Indicators and profiles.
#' @param min_variance The variance lower bound.
#' @return A Clark state, or `NULL` when `previous` cannot supply one.
#' @noRd
.latents_clark_warm <- function(previous, factor, d, k, min_variance) {
  q <- factor$n_factors
  usable <- !is.null(previous$loadings) && !is.null(previous$factor_covariances) &&
    !is.null(previous$covariances) && !is.null(previous$means) &&
    identical(dim(previous$loadings), as.integer(c(d, q, k))) &&
    identical(dim(previous$factor_covariances), as.integer(c(q, q, k))) &&
    all(is.finite(previous$loadings)) && all(is.finite(previous$factor_covariances)) &&
    all(is.finite(previous$covariances))
  if (!usable) return(NULL)
  phis <- lapply(seq_len(k), function(profile) {
    if (identical(factor$factor_variances, "zero")) return(matrix(0, q, q))
    block <- matrix(previous$factor_covariances[, , profile], q, q)
    .latents_clark_bound(block, matrix(previous$loadings[, , profile], d, q), min_variance)
  })
  uniquenesses <- t(vapply(seq_len(k), function(profile) {
    loadings <- matrix(previous$loadings[, , profile], d, q)
    diag(matrix(previous$covariances[, , profile], d, d)) -
      rowSums((loadings %*% phis[[profile]]) * loadings)
  }, numeric(d)))
  uniquenesses <- matrix(uniquenesses, k, d)
  if (factor$uniqueness_shared) {
    uniquenesses <- matrix(colMeans(uniquenesses), k, d, byrow = TRUE)
  }
  list(loadings = previous$loadings,
       factor_covariances = array(unlist(phis, use.names = FALSE), c(q, q, k)),
       uniquenesses = pmax(uniquenesses, min_variance),
       intercepts = unname(as.matrix(previous$means)), factor_means = matrix(0, k, q))
}

#' The intercepts and factor means maximizing the M-step objective
#'
#' Given the covariances, the profile-weighted normal likelihood of the
#' profile means is a weighted least-squares problem in the intercepts and
#' factor means, solved exactly: with intercepts varying they are the
#' profile means themselves; with equal intercepts `nu` and `alpha_2 ...
#' alpha_k` solve the normal equations of `sum_k n_k r_k' Sigma_k^-1 r_k`,
#' `r_k = m_k - nu - Lambda alpha_k`.
#' @param state A Clark state.
#' @param means The profiles' weighted means.
#' @param weights The effective membership of each profile.
#' @param factor From `.latents_factor_structure()`.
#' @return The state with new `intercepts` and `factor_means`.
#' @noRd
.latents_clark_means <- function(state, means, weights, factor) {
  k <- nrow(means)
  d <- ncol(means)
  q <- factor$n_factors
  if (!factor$intercepts_shared) {
    state$intercepts <- means
    state$factor_means <- matrix(0, k, q)
    return(state)
  }
  loadings <- matrix(state$loadings[, , 1L], d, q)
  size <- d + (k - 1L) * q
  designs <- lapply(seq_len(k), function(profile) {
    design <- matrix(0, d, size)
    design[, seq_len(d)] <- diag(d)
    if (profile > 1L) design[, d + (profile - 2L) * q + seq_len(q)] <- loadings
    design
  })
  precisions <- lapply(seq_len(k), function(profile) {
    chol2inv(chol(.latents_clark_profile(state, profile)$sigma))
  })
  normal <- Reduce(`+`, lapply(seq_len(k), function(profile) {
    weights[profile] * crossprod(designs[[profile]],
                                 precisions[[profile]] %*% designs[[profile]])
  }))
  right <- Reduce(`+`, lapply(seq_len(k), function(profile) {
    weights[profile] * crossprod(designs[[profile]], precisions[[profile]] %*% means[profile, ])
  }))
  solution <- as.vector(solve((normal + t(normal)) / 2, right))
  state$intercepts <- matrix(solution[seq_len(d)], k, d, byrow = TRUE)
  state$factor_means <- rbind(numeric(q), matrix(solution[-seq_len(d)], k - 1L, q,
                                                 byrow = TRUE))
  state
}

#' One conditional maximization cycle of a Clark structure
#'
#' The intercepts and factor means by `.latents_clark_means()`; then one
#' expectation over the factors, with `B_k = Phi_k Lambda_k' Sigma_k^-1`, the
#' expected factor scores' mean `m_k = alpha_k + B_k (xbar_k - mu_k)`, second
#' moment `M_k = Phi_k - B_k Lambda_k Phi_k + m_k m_k' + B_k S_k B_k'` and the
#' cross moment with the indicators `C_k = (xbar_k - nu_k) m_k' + S_k B_k'`,
#' and conditional maxima of the expected complete-data likelihood: each free
#' row of the loadings a weighted regression (pooled over the profiles when
#' the loadings are equal, weighted by the unique variances), the unique
#' variances its residual, and the factor covariances the expected covariance
#' of the factors about their means.
#' @param state A Clark state.
#' @param means,samples The profiles' weighted means and covariances.
#' @param weights The effective membership of each profile.
#' @param factor From `.latents_factor_structure()`.
#' @param min_variance The variance lower bound.
#' @return The updated state.
#' @noRd
.latents_clark_cycle <- function(state, means, samples, weights, factor, min_variance) {
  state <- .latents_clark_means(state, means, weights, factor)
  k <- nrow(means)
  d <- ncol(means)
  q <- factor$n_factors
  pieces <- lapply(seq_len(k), function(profile) {
    current <- .latents_clark_profile(state, profile)
    beta <- if (identical(factor$factor_variances, "zero")) matrix(0, q, d) else
      current$phi %*% t(current$loadings) %*% chol2inv(chol(current$sigma))
    centred <- means[profile, ] - current$mean
    first <- as.vector(state$factor_means[profile, ] + beta %*% centred)
    spread <- beta %*% samples[[profile]]
    second <- current$phi - beta %*% current$loadings %*% current$phi +
      tcrossprod(first) + spread %*% t(beta)
    list(first = first, second = (second + t(second)) / 2,
         cross = outer(means[profile, ] - state$intercepts[profile, ], first) + t(spread))
  })
  free_rows <- seq_len(d)[-seq_len(q)]
  fixed_rows <- diag(q)
  current <- lapply(seq_len(k), function(profile) matrix(state$loadings[, , profile], d, q))
  # A direction of the factors' second moment below `floor` carries no
  # information on the loadings: latent class factor analysis whose factor
  # means do not yet span every factor. The loadings keep their values there
  # (`.latents_hold_solve()`). The yardstick is the reference indicators'
  # total variance, the factors' unit.
  shares <- weights / sum(weights)
  references <- if (is.null(factor$sets)) seq_len(q) else
    .latents_factor_layout(factor, d)$references
  spread <- Reduce(`+`, Map(`*`, samples, shares)) +
    crossprod(sweep(means, 2L, colSums(means * shares)) * sqrt(shares))
  floor <- sqrt(.Machine$double.eps) * mean(diag(spread)[references])
  new_loadings <- if (!is.null(factor$sets)) {
    # A pattern: each row's conditional maximum in its free loadings, the
    # references and zeros held (R/factor-mixture-pattern.R).
    .latents_pattern_loadings(lapply(pieces, `[[`, "cross"), lapply(pieces, `[[`, "second"),
                              weights, state$uniquenesses, factor$loadings_shared,
                              .latents_factor_layout(factor, d), current = current,
                              floor = floor)
  } else if (factor$loadings_shared) {
    rows <- vapply(free_rows, function(row) {
      precision <- weights / state$uniquenesses[, row]
      left <- Reduce(`+`, Map(function(piece, w) w * piece$cross[row, ], pieces, precision))
      right <- Reduce(`+`, Map(function(piece, w) w * piece$second, pieces, precision))
      .latents_hold_solve(right, left, current[[1L]][row, ], floor * sum(precision))
    }, numeric(q))
    rep(list(rbind(fixed_rows, matrix(t(rows), length(free_rows), q))), k)
  } else {
    lapply(seq_len(k), function(profile) {
      piece <- pieces[[profile]]
      second <- (piece$second + t(piece$second)) / 2
      spans <- all(eigen(second, symmetric = TRUE, only.values = TRUE)$values > floor)
      if (spans) {
        return(rbind(fixed_rows, piece$cross[free_rows, , drop = FALSE] %*% solve(piece$second)))
      }
      rows <- vapply(free_rows, function(row) {
        .latents_hold_solve(second, piece$cross[row, ], current[[profile]][row, ], floor)
      }, numeric(q))
      rbind(fixed_rows, matrix(t(rows), length(free_rows), q))
    })
  }
  residual <- vapply(seq_len(k), function(profile) {
    piece <- pieces[[profile]]
    loadings <- new_loadings[[profile]]
    diag(samples[[profile]]) + (means[profile, ] - state$intercepts[profile, ])^2 -
      2 * rowSums(loadings * piece$cross) + rowSums((loadings %*% piece$second) * loadings)
  }, numeric(d))
  residual <- matrix(residual, d, k)
  uniquenesses <- if (factor$uniqueness_shared) {
    matrix(as.vector(residual %*% shares), k, d, byrow = TRUE)
  } else t(residual)
  scatters <- lapply(seq_len(k), function(profile) {
    piece <- pieces[[profile]]
    alpha <- state$factor_means[profile, ]
    block <- piece$second - outer(alpha, piece$first) - outer(piece$first, alpha) +
      tcrossprod(alpha)
    (block + t(block)) / 2
  })
  phis <- switch(factor$factor_variances,
    zero = rep(list(matrix(0, q, q)), k),
    equal = rep(list(.latents_clark_bound(Reduce(`+`, Map(`*`, scatters, shares)),
                                          new_loadings[[1L]], min_variance)), k),
    Map(.latents_clark_bound, scatters, new_loadings,
        MoreArgs = list(min_variance = min_variance)))
  state$loadings <- array(unlist(new_loadings, use.names = FALSE), c(d, q, k))
  state$uniquenesses <- pmax(uniquenesses, min_variance)
  state$factor_covariances <- array(unlist(phis, use.names = FALSE), c(q, q, k))
  state
}

#' Solve the normal equations of a loading row, holding what they leave open
#'
#' The conditional maximum of `l' left - l' right l / 2` in the row `l`. In
#' the eigen-directions of `right` at or below `floor` the objective carries
#' no information (and `left`, a moment in the same factors, none either), so
#' the row keeps its current value there and is solved in the others. With
#' every direction above `floor` this is `solve(right, left)`.
#' @param right A q by q second moment.
#' @param left The row's cross moment, length q.
#' @param current The row's current loadings, length q.
#' @param floor The eigenvalue at or below which a direction is held.
#' @return The new row, length q.
#' @noRd
.latents_hold_solve <- function(right, left, current, floor) {
  right <- (right + t(right)) / 2
  decomposition <- eigen(right, symmetric = TRUE)
  identified <- decomposition$values > floor
  if (all(identified)) return(as.vector(solve(right, left)))
  vectors <- decomposition$vectors[, identified, drop = FALSE]
  gap <- left - as.vector(right %*% current)
  as.vector(current + vectors %*% (crossprod(vectors, gap) /
                                     decomposition$values[identified]))
}

#' Put starting values inside a Clark structure
#'
#' The start's means and covariances are treated as the moments of profiles
#' weighted by their prevalence and the structure is fitted to them, so every
#' EM iteration, the first included, is a step inside the family.
#' @param parameters A starting parameter list.
#' @param structure A Clark code.
#' @param weights The expected membership of each profile.
#' @param min_variance The variance lower bound.
#' @return The parameter list with `means`, `covariances`, `variances`,
#'   `loadings` and `factor_covariances`.
#' @noRd
.latents_clark_project <- function(parameters, structure, weights, min_variance) {
  variances <- parameters$variances
  d <- ncol(variances)
  blocks <- lapply(seq_along(weights), function(profile) {
    block <- if (is.null(parameters$covariances)) diag(variances[profile, ], d) else
      matrix(parameters$covariances[, , profile], d, d)
    block * weights[profile]
  })
  previous <- if (is.null(parameters$loadings) || is.null(parameters$factor_covariances)) {
    NULL
  } else parameters
  solved <- .latents_clark_maximize(unname(as.matrix(parameters$means)), blocks, weights,
                                    structure, min_variance, previous = previous,
                                    steps = 50L)
  parameters$means[] <- solved$means
  parameters$covariances <- solved$covariances
  parameters$loadings <- solved$loadings
  parameters$factor_covariances <- solved$factor_covariances
  parameters$factor_references <- solved$factor_references
  parameters$factor_variances_zero <- solved$factor_variances_zero
  parameters$variances <- matrix(t(vapply(seq_along(weights), function(profile) {
    diag(matrix(solved$covariances[, , profile], d, d))
  }, numeric(d))), length(weights), d)
  parameters
}

# ---------------------------------------------------------------------------
# Inference: the chart.
#
# The free coordinates are, in order: with equal intercepts, the intercepts nu
# and the factor means alpha_2 ... alpha_k; the free loadings (rows q + 1 to
# d), one set or one per profile; the factor covariances, one set or one per
# profile, as log variances on the diagonal and covariances off it; and the
# log unique variances, one set or one per profile. Then
#   d mu_k / d nu = I, d mu_k / d alpha_k = Lambda, d mu_k / d lambda_ij =
#   e_i alpha_kj; d Sigma_k / d lambda_ij = E_ij Phi_k Lambda' + Lambda Phi_k
#   E_ji; d Sigma_k / d log phi_jj = phi_jj l_j l_j'; d Sigma_k / d phi_ij =
#   l_i l_j' + l_j l_i'; d Sigma_k / d log theta_i = theta_i e_i e_i'.
# With equal intercepts the profile means are functions of the chart, which
# then carries them; the first profile's factor means are zero, so the
# intercepts are its mean and alpha_k - alpha_1 are the first q entries of
# mu_k - mu_1, read from the fit whatever its profile order.

#' Describe the free coordinates of a Clark structure
#' @param structure A Clark code.
#' @param k,d Profiles and indicators.
#' @return A chart list, `form = "clark"`.
#' @noRd
.latents_clark_chart <- function(structure, k, d) {
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  map <- function(shared) if (shared) rep(1L, k) else seq_len(k)
  layout <- .latents_factor_layout(factor, d)
  positions <- if (is.null(factor$sets)) {
    as.matrix(expand.grid(row = seq_len(d)[-seq_len(q)], column = seq_len(q)))
  } else which(layout$free, arr.ind = TRUE)
  phi_positions <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  loading_rows <- if (factor$loadings_shared) 1L else k
  phi_rows <- switch(factor$factor_variances, zero = 0L, equal = 1L, varying = k)
  uniqueness_rows <- if (factor$uniqueness_shared) 1L else k
  widths <- c(intercepts = if (factor$intercepts_shared) d else 0L,
              factor_means = if (factor$intercepts_shared) (k - 1L) * q else 0L,
              loadings = loading_rows * nrow(positions),
              factor_covariances = phi_rows * nrow(phi_positions),
              uniquenesses = uniqueness_rows * d)
  widths <- stats::setNames(as.integer(widths), names(widths))
  list(structure = structure, form = "clark", k = k, d = d, q = q,
       intercepts_shared = factor$intercepts_shared,
       loadings_shared = factor$loadings_shared,
       uniqueness_shared = factor$uniqueness_shared,
       factor_variances = factor$factor_variances,
       loadings_of = map(factor$loadings_shared),
       phi_of = if (phi_rows == 0L) rep(0L, k) else map(phi_rows == 1L),
       uniqueness_of = map(factor$uniqueness_shared),
       loading_rows = loading_rows, phi_rows = phi_rows,
       uniqueness_rows = uniqueness_rows,
       positions = positions, per_loadings = nrow(positions),
       fixed_loadings = layout$fixed, references = layout$references,
       phi_positions = phi_positions, per_phi = nrow(phi_positions),
       widths = widths,
       offsets = stats::setNames(cumsum(c(0L, widths))[seq_along(widths)], names(widths)),
       width = as.integer(sum(widths)))
}

#' Encode a Clark fit in its chart
#' @param object A fitted model with a Clark structure.
#' @return A list with `values`, `scale`, `chart` and `anchor` (`NULL`).
#' @noRd
.latents_clark_chart_encode <- function(object) {
  continuous <- .latents_parameter_component(.multilpa_continuous_names(object))
  k <- object$n_profiles
  d <- length(continuous)
  chart <- .latents_clark_chart(object$covariance_structure, k, d)
  q <- chart$q
  factors <- .latents_parameter_component(.latents_factor_names(q))
  blocks <- .multilpa_fitted_blocks(object)
  loadings <- lapply(seq_len(k), function(profile) {
    unname(matrix(object$loadings[, , profile], d, q))
  })
  phis <- lapply(seq_len(k), function(profile) {
    unname(matrix(object$factor_covariances[, , profile], q, q))
  })
  uniquenesses <- lapply(seq_len(k), function(profile) {
    diag(blocks[[profile]]) - rowSums((loadings[[profile]] %*% phis[[profile]]) *
                                        loadings[[profile]])
  })
  spread <- sqrt(diag(blocks[[1L]]))
  label <- function(shared, row) if (shared) "shared" else as.character(row)
  means <- unname(as.matrix(object$means))
  # Each factor's reference loads on it alone with loading one, so the
  # profiles' factor means differ as the references' means do.
  references <- chart$references
  mean_part <- if (!chart$intercepts_shared) list() else list(
    list(values = means[1L, ],
         names = sprintf("intercept[shared,%s]", continuous), scale = spread),
    list(values = as.vector(t(sweep(means[-1L, references, drop = FALSE], 2L,
                                    means[1L, references]))),
         names = as.vector(t(outer(seq_len(k)[-1L], factors, function(profile, name) {
           sprintf("factor_mean[%s,%s]", profile, name)
         }))),
         scale = rep(spread[references], k - 1L)))
  positions <- chart$positions
  loading_part <- lapply(seq_len(chart$loading_rows), function(row) {
    list(values = loadings[[row]][positions],
         names = sprintf("loading[%s,%s,%s]", label(chart$loadings_shared, row),
                         continuous[positions[, 1L]], factors[positions[, 2L]]),
         scale = spread[positions[, 1L]] / spread[references[positions[, 2L]]])
  })
  phi_positions <- chart$phi_positions
  phi_part <- lapply(seq_len(chart$phi_rows), function(row) {
    phi <- phis[[row]]
    on_diagonal <- phi_positions[, 1L] == phi_positions[, 2L]
    values <- phi[phi_positions]
    values[on_diagonal] <- log(values[on_diagonal])
    # Named by the structure's equality switch, as the factor-covariance
    # table looks them up: one profile's own covariance is not "shared".
    shared <- identical(chart$factor_variances, "equal")
    list(values = values,
         names = ifelse(on_diagonal,
                        sprintf("log_factor_variance[%s,%s]", label(shared, row),
                                factors[phi_positions[, 1L]]),
                        sprintf("factor_covariance[%s,%s,%s]", label(shared, row),
                                factors[phi_positions[, 2L]],
                                factors[phi_positions[, 1L]])),
         scale = ifelse(on_diagonal, 1,
                        sqrt(diag(phi)[phi_positions[, 1L]] *
                               diag(phi)[phi_positions[, 2L]])))
  })
  uniqueness_part <- lapply(seq_len(chart$uniqueness_rows), function(row) {
    list(values = log(uniquenesses[[row]]),
         names = sprintf("log_uniqueness[%s,%s]", label(chart$uniqueness_shared, row),
                         continuous),
         scale = rep(1, d))
  })
  parts <- c(mean_part, loading_part, phi_part, uniqueness_part)
  values <- unlist(lapply(parts, `[[`, "values"), use.names = FALSE)
  names(values) <- unlist(lapply(parts, `[[`, "names"), use.names = FALSE)
  stopifnot("the chart must have one coordinate per structure parameter" =
              length(values) == chart$width &&
              chart$width == .latents_factor_parameters(chart$structure, k, d))
  list(values = values, scale = unlist(lapply(parts, `[[`, "scale"), use.names = FALSE),
       chart = chart, anchor = NULL)
}

#' Map Clark chart coordinates to profile means and covariances
#' @param phi The chart coordinates.
#' @param chart From `.latents_clark_chart()`.
#' @param derivatives Whether to return the Jacobians as well.
#' @return A list with `sigma` (one matrix per profile), `means` (`NULL`
#'   unless the intercepts are equal, then k by d) and, when asked,
#'   `jacobian` (one d^2 by width matrix per profile) and `mean_jacobian`
#'   (one d by width matrix per profile, or `NULL`); and `parts`, each
#'   profile's `loadings`, `factor_covariances` and `uniquenesses`.
#' @noRd
.latents_clark_chart_map <- function(phi, chart, derivatives = FALSE) {
  stopifnot("`phi` must carry one value per chart coordinate" =
              is.numeric(phi) && length(phi) == chart$width)
  phi <- unname(phi)
  d <- chart$d
  q <- chart$q
  k <- chart$k
  at <- function(block, row, size) chart$offsets[[block]] + (row - 1L) * size + seq_len(size)
  loading_index <- function(row) at("loadings", row, chart$per_loadings)
  phi_index <- function(row) at("factor_covariances", row, chart$per_phi)
  uniqueness_index <- function(row) at("uniquenesses", row, d)
  loadings <- lapply(seq_len(chart$loading_rows), function(row) {
    block <- chart$fixed_loadings
    block[chart$positions] <- phi[loading_index(row)]
    block
  })
  phis <- lapply(seq_len(chart$phi_rows), function(row) {
    values <- phi[phi_index(row)]
    on_diagonal <- chart$phi_positions[, 1L] == chart$phi_positions[, 2L]
    values[on_diagonal] <- exp(values[on_diagonal])
    block <- matrix(0, q, q)
    block[chart$phi_positions] <- values
    block[chart$phi_positions[, c(2L, 1L), drop = FALSE]] <- values
    block
  })
  zero <- matrix(0, q, q)
  phi_of <- function(profile) if (chart$phi_rows == 0L) zero else phis[[chart$phi_of[profile]]]
  uniquenesses <- lapply(seq_len(chart$uniqueness_rows), function(row) {
    exp(phi[uniqueness_index(row)])
  })
  intercepts <- if (chart$intercepts_shared) phi[chart$offsets[["intercepts"]] + seq_len(d)]
  alphas <- if (chart$intercepts_shared) {
    rbind(numeric(q), matrix(phi[chart$offsets[["factor_means"]] +
                                   seq_len(chart$widths[["factor_means"]])],
                             k - 1L, q, byrow = TRUE))
  }
  sigma <- lapply(seq_len(k), function(profile) {
    block <- loadings[[chart$loadings_of[profile]]]
    block %*% phi_of(profile) %*% t(block) +
      diag(uniquenesses[[chart$uniqueness_of[profile]]], d)
  })
  means <- if (chart$intercepts_shared) {
    t(vapply(seq_len(k), function(profile) {
      intercepts + as.vector(loadings[[chart$loadings_of[profile]]] %*% alphas[profile, ])
    }, numeric(d)))
  }
  if (!is.null(means)) means <- matrix(means, k, d)
  # Each profile's loadings, factor covariance and unique variances, for a
  # caller that needs the factor model itself (R/factor-mixture-finish.R).
  parts <- list(loadings = loadings[chart$loadings_of],
                factor_covariances = lapply(seq_len(k), phi_of),
                uniquenesses = uniquenesses[chart$uniqueness_of])
  if (!derivatives) return(list(sigma = sigma, means = means, parts = parts))
  width <- chart$width
  jacobian <- lapply(seq_len(k), function(profile) {
    columns <- matrix(0, d * d, width)
    row <- chart$loadings_of[profile]
    block <- loadings[[row]]
    covariance <- phi_of(profile)
    product <- block %*% covariance
    columns[, loading_index(row)] <- vapply(seq_len(chart$per_loadings), function(position) {
      half <- matrix(0, d, d)
      half[chart$positions[position, 1L], ] <- product[, chart$positions[position, 2L]]
      as.vector(half + t(half))
    }, numeric(d * d))
    if (chart$phi_rows > 0L) {
      columns[, phi_index(chart$phi_of[profile])] <- vapply(
        seq_len(chart$per_phi), function(position) {
          first <- chart$phi_positions[position, 1L]
          second <- chart$phi_positions[position, 2L]
          if (first == second) {
            as.vector(covariance[first, first] * tcrossprod(block[, first]))
          } else {
            half <- outer(block[, first], block[, second])
            as.vector(half + t(half))
          }
        }, numeric(d * d))
    }
    unique_row <- chart$uniqueness_of[profile]
    values <- uniquenesses[[unique_row]]
    columns[, uniqueness_index(unique_row)] <- vapply(seq_len(d), function(indicator) {
      change <- matrix(0, d, d)
      change[indicator, indicator] <- values[indicator]
      as.vector(change)
    }, numeric(d * d))
    columns
  })
  mean_jacobian <- if (chart$intercepts_shared) lapply(seq_len(k), function(profile) {
    columns <- matrix(0, d, width)
    columns[, chart$offsets[["intercepts"]] + seq_len(d)] <- diag(d)
    row <- chart$loadings_of[profile]
    if (profile > 1L) {
      columns[, at("factor_means", profile - 1L, q)] <- loadings[[row]]
      columns[, loading_index(row)] <- vapply(seq_len(chart$per_loadings), function(position) {
        change <- numeric(d)
        change[chart$positions[position, 1L]] <- alphas[profile, chart$positions[position, 2L]]
        change
      }, numeric(d))
    }
    columns
  })
  list(sigma = sigma, means = means, jacobian = jacobian, mean_jacobian = mean_jacobian,
       parts = parts)
}

# ---------------------------------------------------------------------------
# Tables.

#' The unique variances, intercepts and factor moments of a Clark fit
#' @param x A fitted model with a Clark structure.
#' @return A list with `loadings` (a list of d by q matrices),
#'   `factor_covariances` (a list of q by q matrices), `uniquenesses`
#'   (k by d), `intercepts` (k by d) and `factor_means` (k by q).
#' @noRd
.latents_clark_parts <- function(x) {
  k <- x$n_profiles
  d <- length(.multilpa_continuous_names(x))
  factor <- .latents_factor_structure(x$covariance_structure)
  q <- factor$n_factors
  blocks <- .multilpa_fitted_blocks(x)
  loadings <- lapply(seq_len(k), function(profile) unname(matrix(x$loadings[, , profile], d, q)))
  phis <- lapply(seq_len(k), function(profile) {
    unname(matrix(x$factor_covariances[, , profile], q, q))
  })
  uniquenesses <- t(vapply(seq_len(k), function(profile) {
    diag(blocks[[profile]]) - rowSums((loadings[[profile]] %*% phis[[profile]]) *
                                        loadings[[profile]])
  }, numeric(d)))
  means <- unname(as.matrix(x$means))
  intercepts <- if (factor$intercepts_shared) {
    matrix(means[1L, ], k, d, byrow = TRUE)
  } else means
  references <- .latents_factor_layout(factor, d)$references
  factor_means <- if (factor$intercepts_shared) {
    sweep(means[, references, drop = FALSE], 2L, means[1L, references])
  } else matrix(0, k, q)
  list(loadings = loadings, factor_covariances = phis,
       uniquenesses = matrix(uniquenesses, k, d), intercepts = intercepts,
       factor_means = matrix(factor_means, k, q))
}

#' Refuse a Clark table for a fit that has none
#' @param x A fitted model.
#' @return `NULL`, invisibly.
#' @noRd
.latents_require_clark_fit <- function(x) {
  if (!.latents_is_clark_structure(x$covariance_structure)) {
    stop(errorCondition(paste(
      "This table belongs to a factor mixture model with factor means or",
      "variances (fmm() with `intercepts = \"equal\"` or `factor_variances`",
      "\"varying\" or \"zero\")."),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Look up chart standard errors by tidy key
#' @param errors Named standard errors, or `NULL`.
#' @param parameter,outcome,term The tidy label columns.
#' @return A numeric vector, `NA` where there is no coordinate.
#' @noRd
.latents_clark_error <- function(errors, parameter, outcome, term) {
  if (is.null(errors)) return(rep(NA_real_, length(term)))
  key <- .multilpa_parameter_names(data.frame(level = "measurement", parameter = parameter,
                                              outcome = outcome, term = term))
  unname(errors[key])
}

#' Which chart coordinates of a Clark fit are held, by tidy key
#' @param x The fit.
#' @param parameter,outcome,term The tidy label columns.
#' @return One logical per key.
#' @noRd
.latents_clark_held <- function(x, parameter, outcome, term) {
  .multilpa_parameter_names(data.frame(level = "measurement", parameter = parameter,
                                       outcome = outcome, term = term)) %in%
    .latents_edge_names(x, .latents_factor_edge(x))
}

#' The intercept table of a Clark fit
#' @param x A fitted model with a Clark structure.
#' @param data `NULL`, or the data for the standard errors.
#' @param vcov_type `NULL` (parameter_inference()'s default), `"observed"` or
#'   `"robust"`.
#' @return One row per profile and indicator.
#' @noRd
.latents_intercept_frame <- function(x, data = NULL, vcov_type = NULL) {
  .latents_require_clark_fit(x)
  parts <- .latents_clark_parts(x)
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  frame <- data.frame(profile = rep(seq_len(x$n_profiles), each = d),
                      indicator = rep(vars, times = x$n_profiles),
                      intercept = as.vector(t(parts$intercepts)),
                      stringsAsFactors = FALSE)
  errors <- .latents_factor_errors(x, data, vcov_type)
  frame$standard_error <- if (.latents_structured_means(x)) {
    .latents_clark_error(errors, "intercept", "shared", frame$indicator)
  } else .latents_clark_error(errors, "mean", paste0("profile_", frame$profile),
                              frame$indicator)
  frame$boundary <- if (.latents_structured_means(x)) {
    .latents_clark_held(x, "intercept", "shared", frame$indicator)
  } else .latents_clark_held(x, "mean", paste0("profile_", frame$profile), frame$indicator)
  frame
}

#' The factor-mean table of a Clark fit
#' @inheritParams .latents_intercept_frame
#' @return One row per profile and factor.
#' @noRd
.latents_factor_mean_frame <- function(x, data = NULL, vcov_type = NULL) {
  .latents_require_clark_fit(x)
  # A rotated fit reports the means of its rotated factors
  # (R/factor-rotation-models.R).
  if (!is.null(x$rotation)) return(.rotation_model_mean_frame(x, data, vcov_type))
  parts <- .latents_clark_parts(x)
  q <- ncol(parts$factor_means)
  frame <- data.frame(profile = rep(seq_len(x$n_profiles), each = q),
                      factor = rep(.latents_factor_names(q), times = x$n_profiles),
                      mean = as.vector(t(parts$factor_means)),
                      stringsAsFactors = FALSE)
  errors <- if (.latents_structured_means(x)) .latents_factor_errors(x, data, vcov_type)
  frame$standard_error <- .latents_clark_error(errors, "factor_mean",
                                               paste0("profile_", frame$profile),
                                               frame$factor)
  frame$boundary <- .latents_clark_held(x, "factor_mean", paste0("profile_", frame$profile),
                                        frame$factor)
  frame$factor <- .latents_display_factor(frame$factor, x)
  frame
}

#' The factor-covariance table of a Clark fit
#' @inheritParams .latents_intercept_frame
#' @return One row per profile and pair of factors (a variance when `factor`
#'   and `with` are the same).
#' @noRd
.latents_factor_covariance_frame <- function(x, data = NULL, vcov_type = NULL) {
  factor <- .latents_factor_structure(x$covariance_structure)
  correlated <- isTRUE(factor$correlated)
  if (!correlated) .latents_require_clark_fit(x)
  if (!is.null(x$rotation)) return(.rotation_model_covariance_frame(x, data, vcov_type))
  q <- factor$n_factors
  phis <- if (!correlated) .latents_clark_parts(x)$factor_covariances else
    rep(list(unname(matrix(x$factor_covariances[, , 1L], q, q))), x$n_profiles)
  names <- .latents_factor_names(q)
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  frame <- data.frame(
    profile = rep(seq_len(x$n_profiles), each = nrow(pairs)),
    factor = rep(names[pairs[, 2L]], times = x$n_profiles),
    with = rep(names[pairs[, 1L]], times = x$n_profiles),
    covariance = unlist(lapply(phis, function(phi) phi[pairs]), use.names = FALSE),
    stringsAsFactors = FALSE)
  if (identical(factor$factor_variances, "zero")) {
    frame$standard_error <- NA_real_
    # Fixed at zero by the model, which is no bound.
    frame$boundary <- FALSE
    frame$factor <- .latents_display_factor(frame$factor, x)
    frame$with <- .latents_display_factor(frame$with, x)
    return(frame)
  }
  errors <- .latents_factor_errors(x, data, vcov_type)
  # The unit variances of correlated factors are fixed: no coordinate, no
  # standard error.
  outcome <- if (correlated || identical(factor$factor_variances, "equal")) "shared" else
    paste0("profile_", frame$profile)
  variance <- frame$factor == frame$with
  log_error <- .latents_clark_error(errors, "log_factor_variance", outcome, frame$factor)
  pair_error <- .latents_clark_error(errors, "factor_covariance", outcome,
                                     .latents_term(frame$factor, frame$with))
  # The variances are charted as logarithms; the delta method gives phi * SE.
  frame$standard_error <- ifelse(variance, frame$covariance * log_error, pair_error)
  rows <- .latents_factor_edge(x)$rows %||% .latents_bound_rows()
  shown <- .latents_display_factor(frame$factor, x)
  other <- .latents_display_factor(frame$with, x)
  beyond <- c("factor variance", "variance beyond the other factors'")
  frame$boundary <-
    .latents_clark_held(x, ifelse(variance, "log_factor_variance", "factor_covariance"),
                        outcome, ifelse(variance, frame$factor,
                                        .latents_term(frame$factor, frame$with))) |
    (variance & .latents_at_edge(rows, beyond, frame$profile, factor = shown)) |
    .latents_at_edge(rows, "correlation", frame$profile,
                     factor = paste(shown, "and", other))
  frame$standard_error[frame$boundary] <- NA_real_
  frame$factor <- .latents_display_factor(frame$factor, x)
  frame$with <- .latents_display_factor(frame$with, x)
  frame
}

#' The profile means differentiated with respect to a Clark chart
#' @param object A fitted model whose structure ties its means together.
#' @return A matrix with one row per profile mean, profile by profile, and one
#'   column per chart coordinate.
#' @noRd
.latents_chart_mean_jacobian <- function(object) {
  encoded <- .multilpa_chart_encode(object)
  mapped <- .multilpa_chart_map(encoded$values, encoded$chart, encoded$anchor,
                                derivatives = TRUE)
  do.call(rbind, mapped$mean_jacobian)
}
