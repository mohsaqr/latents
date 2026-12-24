# Rotation of the exploratory factor mixtures of binary, ordinal and count
# indicators with several factors (R/factor-mixture-categorical-multi.R).
#
# In profile k indicator j responds to the linear predictor lambda_kj' eta,
# eta normal with mean alpha_k and covariance Psi_k. The model is the same
# under any nonsingular transformation of its factors, eta* = W eta with
# loadings Lambda W^-1, means W alpha and covariance W Psi W': the linear
# predictors, and with them the response probabilities and the likelihood, do
# not change. The rotation is that of R/factor-rotation-models.R, which reads
# a fit through `.rotation_model()`: this file states the model for it, and
# what the tables of a rotated fit hold.
#
# The rows are standardized as Mplus standardizes them (ROWSTANDARDIZATION =
# CORRELATION in TYPE = MIXTURE EFA with categorical indicators and numerical
# integration): by the standard deviation of the indicator's latent response,
# the linear predictor plus a logistic residual of variance pi^2 / 3 for a
# binary or ordinal indicator, and the linear predictor alone for a count,
# which has no residual.

#' The residual variance of each indicator's latent response
#' @param family The indicators' kinds.
#' @return One value per indicator: `pi^2 / 3` (the logistic distribution's)
#'   for a binary or ordinal indicator, zero for a count.
#' @noRd
.rotation_categorical_residual <- function(family) {
  ifelse(family == "count", 0, pi^2 / 3)
}

#' A categorical factor mixture as the rotation reads it
#' @param x A `latents_fmm_categorical` fit of several factors.
#' @return The list of `.rotation_model()`.
#' @noRd
.rotation_categorical_model <- function(x) {
  spec <- x$spec
  d <- spec$n_items
  q <- spec$n_factors
  k <- spec$n_profiles
  residual <- .rotation_categorical_residual(spec$family)
  list(
    k = k, d = d, q = q, vars = x$vars, factors = spec$factor_names,
    covariates = character(),
    loadings_shared = !identical(spec$loadings, "varying"),
    has_means = identical(spec$intercepts, "equal") && k > 1L,
    covariances_shared = !identical(spec$factor_variances, "varying"),
    theta = x$coefficients,
    parts = function(theta) {
      parameters <- .fmq_unpack(theta, spec)
      lapply(seq_len(k), function(profile) {
        list(lambda = matrix(parameters$loadings[profile, , ], d, q),
             psi = parameters$covariances[[profile]], alpha = parameters$means[profile, ],
             gamma = matrix(0, q, 0L), kappa = matrix(0, d, 0L), unique = residual)
      })
    },
    moments = rep(list(matrix(0, 0L, 0L)), k),
    covariance = function(data = NULL, vcov_type = NULL) {
      available <- !isTRUE(x$boundary) && !is.null(x$information) && x$max_iter > 0L &&
        isTRUE(x$converged)
      if (available) .fmc_vcov(x, vcov_type %||% "observed")
    })
}

#' Read a rotation request for a categorical factor mixture
#' @param rotation `fmm()`'s `rotation`.
#' @param vars The indicators.
#' @param factors `NULL` for one factor, or the result of
#'   `.latents_fmm_factors()`.
#' @param switches `loadings`, `intercepts` and `factor_variances`, matched.
#' @param n_profiles The number of profiles.
#' @param seed The fit's `seed` control.
#' @return `NULL` for no rotation, or the specification of
#'   `.latents_rotation_spec()`. Raises `latents_bad_argument` for a model
#'   without a rotation and for a reference profile the model does not have.
#' @noRd
.rotation_categorical_spec <- function(rotation, vars, factors, switches, n_profiles,
                                       seed = NULL) {
  if (!.latents_rotation_requested(rotation)) return(NULL)
  refuse <- function(text) {
    stop(errorCondition(text, class = "latents_bad_argument", call = NULL))
  }
  if (is.null(factors)) refuse("`rotation` cannot be applied: one factor has no rotation.")
  if (!is.null(factors$sets)) {
    refuse(paste("`rotation` cannot be applied: a confirmatory model (`n_factors` a list)",
                 "has no rotation: its zero loadings identify the factors."))
  }
  spec <- .latents_rotation_spec(rotation, vars, factors$n_factors, seed)
  if (is.null(spec$reference)) return(spec)
  chosen <- identical(switches$loadings, "equal") &&
    identical(switches$factor_variances, "varying")
  if (!chosen) {
    refuse(paste("`rotation$reference` belongs to a model with `loadings = \"equal\"` and",
                 "`factor_variances = \"varying\"`; in this model the factors of every",
                 "profile have variance one."))
  }
  if (spec$reference > n_profiles) {
    refuse(sprintf("`rotation$reference` must be one of the %d profiles.",
                   as.integer(n_profiles)))
  }
  spec
}

#' Rotate a fitted categorical factor mixture
#'
#' The rotation is found as for a model of Clark et al.
#' (`.latents_rotate_model()`), and the factor scores become those of the
#' rotated factors.
#' @param fit A `latents_fmm_categorical` fit of several factors.
#' @param spec From `.rotation_categorical_spec()`, or `NULL`.
#' @return The fit with `rotation`, and with `factor_scores` of the rotated
#'   factors.
#' @noRd
.rotation_categorical_fit <- function(fit, spec) {
  if (is.null(spec)) return(fit)
  fit <- .latents_rotate_model(fit, spec)
  transforms <- lapply(.latents_rotated(fit), `[[`, "transform")
  fit$factor_scores <- .rotation_categorical_scores(fit, transforms)
  fit
}

#' The factor scores of transformed factors
#'
#' The posterior mean and standard deviation of `W_k eta` over the profiles
#' and the factors, on the rule the fit's integral settled on.
#' @param fit A `latents_fmm_categorical` fit of several factors.
#' @param transforms One q by q matrix per profile.
#' @return The data frame of `.fmq_factor_scores()`.
#' @noRd
.rotation_categorical_scores <- function(fit, transforms) {
  spec <- fit$spec
  design <- fit$design
  rule <- .fmq_rule(list(method = fit$integration, points = fit$n_nodes), spec$n_factors,
                    fit$seed, design$n_patterns)
  grid <- .fmq_place(fit$coefficients, spec, design, rule)
  evaluation <- .fmq_evaluate(fit$coefficients, spec, design, grid, scores = FALSE,
                              transforms = transforms)
  .fmq_factor_scores(evaluation, spec, which(fit$informative), design$pattern_of_row,
                     fit$n_observations)
}

#' One table of a rotated categorical factor mixture
#'
#' The loadings, factor means, factor covariances and factor correlations
#' are those of the rotated factors, with delta-method standard errors
#' (`.rotation_model_table()`) and Wald intervals. `"standardized"` holds the
#' rotated loadings over the standard deviation of each indicator's latent
#' response (`.rotation_categorical_residual()`), the factor means over the
#' factors' standard deviations and the factors' correlations: what Mplus
#' prints for an exploratory factor analysis of categorical indicators.
#' @param fit A rotated `latents_fmm_categorical` fit.
#' @param what The table.
#' @param level,vcov_type The interval's level and the covariance.
#' @return A data frame.
#' @noRd
.rotation_categorical_table <- function(fit, what, level, vcov_type) {
  if (!identical(what, "standardized")) {
    return(.rotation_structural_table(fit, what, level, vcov_type))
  }
  .rotation_model_standardized_rows(.rotation_model_table(fit, NULL, vcov_type), "stdyx",
                                    level, .rotation_model(fit))
}

#' The tables a rotation changes or adds to a categorical factor mixture
#' @return A character vector.
#' @noRd
.rotation_categorical_tables <- function() {
  c("loadings", "factor_means", "factor_covariances", "factor_correlations",
    "standardized", "rotation")
}
