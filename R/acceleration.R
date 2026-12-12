# What SQUAREM needs from the profile models' parameter lists: which blocks
# it may extrapolate, how to flatten and refill them, and whether an
# extrapolated point is valid. The cycle itself is the kernel's
# (`.latents_squarem_cycle()` in kernel-em.R), shared by every engine that
# accelerates.
#
# Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods
# for accelerating the convergence of any EM algorithm. Scandinavian Journal
# of Statistics, 35, 335-353.

#' The parameter blocks EM updates and SQUAREM may extrapolate
#' @noRd
.multilpa_accelerated_blocks <- function() {
  c("means", "variances", "covariances", "profile_probabilities",
    "group_probabilities", "initial_probabilities", "transition_probabilities",
    "response_probabilities", "ordinal_intercepts",
    "ordinal_locations", "count_means", "count_dispersion", "count_inflation",
    "censored_means", "censored_variances", "direct_effects",
    "categorical_effects", "location_effects", "loadings", "factor_covariances")
}

#' Flatten the updatable blocks of a parameter list
#' @param parameters A parameter list.
#' @param blocks Names of the blocks to flatten.
#' @return A numeric vector, blocks in `.multilpa_accelerated_blocks()` order.
#' @noRd
.multilpa_flatten_parameters <- function(parameters,
                                         blocks = .multilpa_accelerated_blocks()) {
  blocks <- parameters[intersect(blocks, names(parameters))]
  unlist(blocks, use.names = FALSE)
}

#' SQUAREM coordinates in reference standard-deviation units
#'
#' Only the acceleration chart changes: the E-step, M-step and covariance
#' constraints still operate in the supplied units. Non-Gaussian blocks keep
#' their existing coordinates. The reference spread is fixed across starts
#' and resumed cycles, using observed rows of positive sampling weight.
#' @param x Centred continuous indicators.
#' @param parameters A parameter list defining the block shapes.
#' @param row_weights Optional sampling weights in row order.
#' @param extra Optional extra-indicator and direct-effect carrier.
#' @param min_variance,min_probability The M-step's floors on the variances
#'   and the response probabilities; an extrapolated point below one is not
#'   valid (`.multilpa_acceleration_floors()`). Zero for none.
#' @return The flatten, restore and valid functions for the EM kernel.
#' @noRd
.multilpa_accelerator <- function(x, parameters, row_weights = NULL, extra = NULL,
                                  min_variance = 0, min_probability = 0) {
  scales <- .latents_reference_scales(x, row_weights, parameters$variances)
  chart <- .multilpa_restore_parameters(
    parameters, rep(1, length(.multilpa_flatten_parameters(parameters))))
  units <- .multilpa_flatten_parameters(.latents_scale_chart(chart, scales, extra))
  floors <- .multilpa_acceleration_floors(parameters, extra, min_variance, min_probability)
  list(flatten = function(point) .multilpa_flatten_parameters(point) / units,
       restore = function(point, values) {
         .multilpa_restore_parameters(point, values * units)
       },
       valid = function(point) {
         .multilpa_valid_parameters(point) && .multilpa_above_floors(point, floors)
       })
}

#' The floors an extrapolated point must keep
#'
#' The M-step never returns a variance below `min_variance` (diagonal models)
#' or a response probability below `min_probability`, so a SQUAREM proposal
#' below one is outside the space EM moves in, and the E-step is not taken
#' there. A value the start holds below its floor (a held block is returned
#' as supplied) keeps its own value as floor; the probabilities of an item
#' with direct effects come from logits and have none.
#' @param parameters The starting parameters, defining the block shapes.
#' @param extra Optional extra-indicator and direct-effect carrier.
#' @param min_variance,min_probability The floors; zero for none.
#' @return A list of `variances` (a matrix, or `NULL`) and
#'   `response_probabilities` (a list of matrices, or `NULL`).
#' @noRd
.multilpa_acceleration_floors <- function(parameters, extra, min_variance, min_probability) {
  # The relative slack lets a point exactly on the floor through rounding.
  slack <- 1 - 1e-12
  variances <- if (min_variance > 0 && is.null(parameters$covariances) &&
                   length(parameters$variances) > 0L) {
    pmin(min_variance, parameters$variances) * slack
  }
  blocks <- parameters$response_probabilities
  responses <- if (min_probability > 0 && length(blocks) > 0L) {
    direct <- .latents_categorical_direct_columns(extra)
    lapply(seq_along(blocks), function(item) {
      if (item %in% direct) return(blocks[[item]] * 0)
      pmin(min_probability, blocks[[item]]) * slack
    })
  }
  list(variances = variances, response_probabilities = responses)
}

#' Does a point keep the floors of `.multilpa_acceleration_floors()`?
#' @param point A parameter list.
#' @param floors From `.multilpa_acceleration_floors()`.
#' @return A single logical.
#' @noRd
.multilpa_above_floors <- function(point, floors) {
  variances <- is.null(floors$variances) || all(point$variances >= floors$variances)
  responses <- is.null(floors$response_probabilities) ||
    all(vapply(seq_along(floors$response_probabilities), function(item) {
      all(point$response_probabilities[[item]] >= floors$response_probabilities[[item]])
    }, logical(1)))
  variances && responses
}

#' Reference standard deviations of the continuous indicators
#'
#' Observed values in rows of positive sampling weight. A constant or singly
#' observed column has no empirical unit; its variance block supplies a
#' positive reference instead.
#' @param x Continuous indicators (rows by columns).
#' @param row_weights Optional sampling weights in row order.
#' @param variances A profiles-by-columns variance matrix for the fallback.
#' @return One positive scale per column of `x`.
#' @noRd
.latents_reference_scales <- function(x, row_weights = NULL, variances = NULL) {
  rows <- if (is.null(row_weights)) rep(TRUE, nrow(x)) else row_weights > 0
  scales <- vapply(seq_len(ncol(x)), function(column) {
    stats::sd(x[rows, column], na.rm = TRUE)
  }, numeric(1))
  unusable <- !is.finite(scales) | scales <= 0
  if (any(unusable)) {
    scales[unusable] <- sqrt(colMeans(as.matrix(variances))[unusable])
  }
  scales
}

#' Put the Gaussian blocks of a unit-valued parameter list in data units
#'
#' Means carry one standard deviation, variances its square, covariances the
#' product of two, and direct effects outcome over predictor units; every
#' other block keeps 1.
#' @param chart A parameter list whose updatable values are all 1.
#' @param scales From `.latents_reference_scales()`.
#' @param extra Optional extra-indicator and direct-effect carrier.
#' @return `chart` with those blocks rescaled.
#' @noRd
.latents_scale_chart <- function(chart, scales, extra = NULL) {
  if (!is.null(chart$means)) chart$means <- sweep(chart$means, 2L, scales, "*")
  if (!is.null(chart$variances)) {
    chart$variances <- sweep(chart$variances, 2L, scales^2, "*")
  }
  if (!is.null(chart$covariances)) {
    chart$covariances <- sweep(chart$covariances, c(1L, 2L), outer(scales, scales), "*")
  }
  # Factor loadings are in the units of their indicator; with a reference
  # indicator per factor (R/factor-mixture-clark.R) in its units per the
  # reference's, and the factor covariances in the references' units. The
  # references are the first q indicators unless a pattern names others.
  if (!is.null(chart$factor_covariances)) {
    references <- scales[chart$factor_references %||%
                           seq_len(dim(chart$factor_covariances)[1L])]
    chart$loadings <- sweep(sweep(chart$loadings, 1L, scales, "*"), 2L, references, "/")
    chart$factor_covariances <- sweep(chart$factor_covariances, c(1L, 2L),
                                      outer(references, references), "*")
  } else if (!is.null(chart$loadings)) {
    chart$loadings <- sweep(chart$loadings, 1L, scales, "*")
  }
  if (!is.null(chart$direct_effects)) {
    chart$direct_effects[] <- scales[extra$direct$effects$column] /
      extra$direct$scales
  }
  # Logits per covariate unit.
  if (!is.null(chart$categorical_effects)) {
    chart$categorical_effects[] <- 1 / extra$item_direct$scales
  }
  # Logits or log means per covariate unit.
  if (!is.null(chart$location_effects)) {
    chart$location_effects[] <- 1 / extra$location_direct$scales
  }
  chart
}

#' Refill a parameter list's updatable blocks from a flat vector
#'
#' The inverse of `.multilpa_flatten_parameters()`: every array, matrix and
#' nested list keeps its shape and names; only the numbers change. Blocks
#' outside the updatable set (a noise density) are carried over unchanged.
#'
#' @param template A parameter list with the target shapes.
#' @param values A numeric vector of the flattened length.
#' @param blocks Names of the blocks to restore.
#' @return A parameter list.
#' @noRd
.multilpa_restore_parameters <- function(template, values,
                                         blocks = .multilpa_accelerated_blocks()) {
  position <- 0L
  fill <- function(block) {
    if (is.list(block)) return(lapply(block, fill))
    size <- length(block)
    block[] <- values[position + seq_len(size)]
    position <<- position + size
    block
  }
  names_present <- intersect(blocks, names(template))
  template[names_present] <- lapply(template[names_present], fill)
  stopifnot("the flat vector must match the template's size" =
              position == length(values))
  template
}

#' Can the E-step be evaluated at this extrapolated point?
#'
#' Probabilities must be positive and variances positive, and every covariance
#' matrix positive definite. The extrapolation preserves the probabilities'
#' row sums, because the differences it combines sum to zero.
#'
#' @param parameters A parameter list.
#' @return A single logical.
#' @noRd
.multilpa_valid_parameters <- function(parameters) {
  probabilities <- unlist(parameters[c("profile_probabilities",
                                       "group_probabilities",
                                       "initial_probabilities",
                                       "transition_probabilities",
                                       "response_probabilities")],
                          use.names = FALSE)
  if (any(!is.finite(probabilities)) || any(probabilities <= 0) ||
      any(probabilities > 1 + 1e-12)) {
    return(FALSE)
  }
  normalized <- function(totals) all(is.finite(totals) & abs(totals - 1) <= 1e-8)
  if (!is.null(parameters$profile_probabilities) &&
      !normalized(rowSums(parameters$profile_probabilities))) return(FALSE)
  if (!is.null(parameters$response_probabilities) &&
      !all(vapply(parameters$response_probabilities, function(block) {
        normalized(rowSums(block))
      }, logical(1)))) return(FALSE)
  if (!is.null(parameters$initial_probabilities) &&
      !normalized(rowSums(parameters$initial_probabilities))) return(FALSE)
  if (!is.null(parameters$transition_probabilities) &&
      !normalized(apply(parameters$transition_probabilities, c(1L, 3L), sum))) {
    return(FALSE)
  }
  if (!is.null(parameters$group_probabilities) &&
      !normalized(sum(parameters$group_probabilities))) return(FALSE)
  if (length(c(parameters$count_means, parameters$count_dispersion)) > 0L &&
      (any(!is.finite(c(parameters$count_means, parameters$count_dispersion))) ||
       any(c(parameters$count_means, parameters$count_dispersion) <= 0))) {
    return(FALSE)
  }
  if (length(parameters$variances) > 0L &&
      (any(!is.finite(parameters$variances)) || any(parameters$variances <= 0))) {
    return(FALSE)
  }
  if (length(parameters$count_inflation) > 0L &&
      !all(is.finite(parameters$count_inflation) & parameters$count_inflation > 0 &
             parameters$count_inflation < 1)) {
    return(FALSE)
  }
  if (length(parameters$censored_variances) > 0L &&
      (!all(is.finite(c(parameters$censored_means, parameters$censored_variances))) ||
         any(parameters$censored_variances <= 0))) {
    return(FALSE)
  }
  covariances <- parameters$covariances
  if (is.null(covariances)) return(TRUE)
  all(vapply(seq_len(dim(covariances)[3L]), function(profile) {
    block <- matrix(covariances[, , profile], dim(covariances)[1L])
    all(is.finite(block)) &&
      !inherits(tryCatch(chol(block), error = function(error) error), "error")
  }, logical(1)))
}


#' SQUAREM maps for homogeneous probabilities or general transition logits
#'
#' General states carry one measurement block per measurement occasion and
#' unconstrained initial/transition logits. The fixed stayer mask is retained
#' by restore and never extrapolated. As in `.multilpa_accelerator()`, the
#' Gaussian blocks are extrapolated in reference standard deviations, so the
#' path does not depend on the units of the indicators; the logits are already
#' fitted on centred and scaled covariates (`.lta_chart_designs()`).
#' @param acceleration SQUAREM or plain EM.
#' @param x Continuous indicators (rows by columns).
#' @param parameters The starting state, defining the block shapes.
#' @param general Whether the state uses logits and nested measurement blocks.
#' @param row_weights Optional sampling weights in row order.
#' @param min_variance,min_probability The M-step's floors, which an
#'   extrapolated point must keep (`.multilpa_acceleration_floors()`).
#' @param extra The extra carrier of the general engine (its direct effects
#'   are scaled by their covariates), or `NULL`.
#' @param group_shares `NULL`, or with group-class covariates the function
#'   giving the group-class shares of a matrix of group-class logits. The
#'   shares are then a function of the logits: a restored point takes them
#'   from its extrapolated logits, where extrapolating both as independent
#'   fields gave shares no logit implies. They stay in the flattened vector,
#'   so the step length, and with it the path of every fit, is unchanged.
#' @return NULL or the flatten, restore and valid functions for the EM kernel.
#' @noRd
.lta_accelerator <- function(acceleration, x, parameters, general = FALSE,
                             row_weights = NULL, min_variance = 0, min_probability = 0,
                             extra = NULL, group_shares = NULL) {
  if (identical(acceleration, "none")) return(NULL)
  # The reference spread is over rows of positive weight in both branches; the
  # homogeneous branch dropped `row_weights` (audit 2026-11-01).
  if (!general) {
    return(.multilpa_accelerator(x, parameters, row_weights, min_variance = min_variance,
                                 min_probability = min_probability))
  }
  stopifnot("`group_shares` must be NULL or a function" =
              is.null(group_shares) || is.function(group_shares))
  derived <- !is.null(group_shares) && !is.null(parameters$group_coefficients)
  blocks <- c("measurement", "initial", "transition", "transition2",
              "group_probabilities", "group_coefficients")
  flatten <- function(point) .multilpa_flatten_parameters(point, blocks)
  scales <- .latents_reference_scales(x, row_weights,
                                      parameters$measurement[[1L]]$variances)
  chart <- .multilpa_restore_parameters(parameters, rep(1, length(flatten(parameters))),
                                        blocks)
  # Direct effects are scaled by their covariates' spread (the extra carrier).
  chart$measurement <- lapply(chart$measurement, .latents_scale_chart, scales = scales,
                              extra = extra)
  units <- flatten(chart)
  floors <- lapply(parameters$measurement, .multilpa_acceleration_floors, extra = extra,
                   min_variance = min_variance, min_probability = min_probability)
  list(flatten = function(point) flatten(point) / units,
       restore = function(point, values) {
         restored <- .multilpa_restore_parameters(point, values * units, blocks)
         if (derived) {
           restored$group_probabilities <- group_shares(restored$group_coefficients)
         }
         restored
       },
       valid = function(point) {
         all(is.finite(flatten(point))) &&
           .multilpa_valid_parameters(list(group_probabilities = point$group_probabilities)) &&
           all(vapply(point$measurement, .multilpa_valid_parameters, logical(1))) &&
           all(vapply(seq_along(floors), function(block) {
             .multilpa_above_floors(point$measurement[[block]], floors[[block]])
           }, logical(1)))
       })
}
