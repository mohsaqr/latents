# The finish of a factor mixture start: from where EM stops to the maximum.
#
# EM stops on a small gain in the log likelihood over one step
# (`.latents_em()`), and with factors its rate is slow: a start stops 1e-5 to
# 1e-3 short of its maximum in the log likelihood (more in the estimates), or
# reaches `max_iter` still climbing. Two starts in one basin then report
# different log likelihoods, and a start that has not yet reached its maximum
# is compared with one that has. Each start run to the end is therefore
# finished from its EM point by a quasi-Newton search (L-BFGS-B) on the
# likelihood in the structure's chart (the coordinates of the Wald
# inference, R/factor-mixture.R and R/factor-mixture-clark.R) with the
# analytic scores, and the reported start by Newton steps until the scores
# vanish. The finish never lowers the log likelihood, and it keeps the
# bounds: a unique variance is held at `min_variance` by the search's own
# lower bound, and a search that leaves a bound it cannot express (the common
# covariance of Clark's models, a constrained unique-variance structure) is
# discarded and EM continued instead, which carries the start to that bound.
# A search that ends with a variance all but on its bound is settled on the
# bound (`.latents_fmm_settle()`), so that `boundary` sees it.
# A start at a bound is finished with the parameters there held.

#' Whether a start of this fit is finished by the quasi-Newton search
#'
#' Factor mixtures of continuous indicators alone, estimated without a prior,
#' held blocks, constraints or a noise component, and iterated (`max_iter =
#' 0` evaluates a start and moves nothing).
#' @param context The start's context (`.multilpa_run_start()`).
#' @param parameters The start's parameter list.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_fmm_finishes <- function(context, parameters) {
  isTRUE(context$factor_finish) &&
    !is.null(context$structure) && .latents_is_factor_structure(context$structure) &&
    context$max_iter > 0L && is.null(context$codes) &&
    is.null(context$fitting_extra) && is.null(context$prior_parameters) &&
    is.null(context$held) && is.null(context$covariance_pattern) &&
    is.null(context$response_constraints) && is.null(context$parameter_constraints) &&
    is.null(parameters$noise_log_density) && !is.null(parameters$loadings) &&
    !is.null(parameters$covariances) && ncol(context$x) > 0L
}

#' The likelihood of a factor mixture in its chart, at a start's point
#'
#' The start's parameters are dressed as the fit they would be, so that the
#' coordinates, their free positions, the likelihood and its scores are those
#' of the Wald inference (`.multilpa_coefficients_raw()`,
#' `.multilpa_free_index()`, `.multilpa_decode()`, `.multilpa_score()`).
#' @param parameters The start's parameter list, means on the centred scale.
#' @param context The start's context.
#' @return A list: `object` (the dressed fit), `point` (the free
#'   coordinates), `restore` (free to full coordinates), `value` and
#'   `gradient` (of the negative log likelihood, functions of a free point),
#'   `lower` (the search's lower bounds), `parameters` (a function of a free
#'   point returning the parameter list there) and `observed` (the observed
#'   values).
#' @noRd
.latents_fmm_chart_problem <- function(parameters, context) {
  x <- context$x
  d <- ncol(x)
  k <- nrow(parameters$means)
  names <- colnames(x) %||% paste0("V", seq_len(d))
  object <- structure(c(
    parameters[intersect(c("means", "variances", "covariances", "loadings",
                           "factor_covariances", "profile_probabilities",
                           "group_probabilities"), names(parameters))],
    list(n_profiles = k, n_group_classes = nrow(parameters$profile_probabilities),
         continuous = names, vars = names, covariance_model = context$covariance_model,
         variance_model = context$variance_model, covariance_structure = context$structure,
         group_index = context$group_index, sampling_weights = context$sampling_weights,
         n_groups = max(context$group_index))), class = "multilpa")
  full <- .multilpa_coefficients_raw(object, "unconstrained")
  free <- .multilpa_free_index(object, "unconstrained")
  restore <- .multilpa_restore_held(full, free)
  chart <- .multilpa_chart(context$structure, k, d)
  n_means <- k * d
  weights <- if (is.null(context$sampling_weights)) NULL else unname(context$sampling_weights)
  decode <- function(point) .multilpa_decode(restore(point), object)
  likelihood <- function(decoded) {
    .multilpa_expectation(x, context$group_index, decoded, NULL, weights, NULL)
  }
  # A unique variance has its own coordinate, and so a box, unless the
  # structure ties the unique variances together (R/factor-mixture-pgmm.R).
  boxed <- is.null(chart$uniqueness_design) & grepl("^log_uniqueness\\[", names(full)[free])
  list(
    object = object, point = unname(full[free]), restore = restore, chart = chart,
    value = function(point) {
      reached <- tryCatch(-likelihood(decode(point))$log_likelihood,
                          error = function(condition) Inf)
      # L-BFGS-B needs a finite value at every point it tries.
      if (is.finite(reached)) reached else .Machine$double.xmax^0.5
    },
    gradient = function(point) .multilpa_score(restore(point), x, object, NULL)[free],
    lower = ifelse(boxed, log(context$min_variance), -Inf),
    parameters = function(point) {
      values <- restore(point)
      decoded <- .multilpa_decode(values, object)
      parts <- .multilpa_chart_map(values[n_means + seq_len(chart$width)], chart, NULL)$parts
      q <- dim(parameters$loadings)[2L]
      moved <- parameters
      moved$means <- decoded$means
      moved$variances <- decoded$variances
      moved$covariances <- decoded$covariances
      moved$loadings <- array(unlist(parts$loadings, use.names = FALSE), c(d, q, k))
      if (!is.null(parameters$factor_covariances)) {
        moved$factor_covariances <- array(unlist(parts$factor_covariances, use.names = FALSE),
                                          c(q, q, k))
      }
      moved$profile_probabilities <- decoded$profile_probabilities
      moved$group_probabilities <- decoded$group_probabilities
      list(parameters = moved, uniquenesses = parts$uniquenesses)
    },
    expectation = function(moved) likelihood(moved),
    observed = .latents_observed_values(
      x, NULL, NULL, row_weights = if (is.null(context$sampling_weights)) NULL else
        context$sampling_weights[context$group_index]))
}

#' Whether a point of the search has left the parameter space
#'
#' The search holds a unique variance with its own coordinate at
#' `min_variance`; the other bounds it cannot express: the nonzero
#' eigenvalues of the common covariance of Clark's models
#' (`.latents_clark_bound()`) and the unique variances of a structure that
#' ties them together.
#' @param moved From the problem's `parameters()`.
#' @param min_variance The variance lower bound.
#' @return `TRUE` when a variance is below its bound.
#' @noRd
.latents_fmm_outside <- function(moved, min_variance) {
  parameters <- moved$parameters
  below <- min_variance * (1 - 1e-8)
  if (any(unlist(moved$uniquenesses, use.names = FALSE) < below)) return(TRUE)
  factors <- parameters$factor_covariances
  if (is.null(factors) || isTRUE(parameters$factor_variances_zero)) return(FALSE)
  d <- dim(parameters$loadings)[1L]
  q <- dim(factors)[1L]
  any(vapply(seq_len(dim(factors)[3L]), function(profile) {
    common <- .latents_factor_common(matrix(factors[, , profile], q, q),
                                     matrix(parameters$loadings[, , profile], d, q))
    min(common$values) < below
  }, logical(1)))
}

#' The gradient a search uses
#'
#' A step towards two perfectly correlated factors can pass the points where
#' the profile covariances are positive definite: there the search sees no
#' likelihood (`value`), and needs a gradient all the same. Newton's steps use
#' `problem$gradient` itself, whose error ends them.
#' @param problem From `.latents_fmm_chart_problem()`.
#' @return A function of a free point: the gradient, zero where the scores do
#'   not exist.
#' @noRd
.latents_fmm_search_gradient <- function(problem) {
  function(point) {
    tryCatch(problem$gradient(point), error = function(condition) numeric(length(point)))
  }
}

#' Finish one start of a factor mixture from its EM point
#'
#' @param attempt A complete EM attempt (`.multilpa_em()`).
#' @param context The start's context.
#' @return The attempt at the point the search reached, with `converged` the
#'   search's own verdict and `finish`, a list of `status` (`"maximum"`: the
#'   search's point is kept; `"bound"`: it left the parameter space, and EM
#'   was continued; `"boundary"`: EM had left it at a bound; `"kept"`: it did
#'   not raise the log likelihood) and `gain`
#'   (in the log likelihood over the EM point). An attempt the finish does not
#'   apply to is returned as it is. Where the chart does not exist (a singular
#'   factor covariance at the EM point: collinear reference indicators) or the
#'   scores cannot be computed, the EM attempt is returned with status
#'   `"unavailable"` and the reason in `finish$message`: EM's point and EM's
#'   verdict stand, as they did before the finish existed.
#' @noRd
.latents_fmm_finish <- function(attempt, context) {
  if (!is.null(attempt$error) || is.null(attempt$parameters) ||
      !is.finite(attempt$expectation$log_likelihood %||% NA_real_) ||
      !.latents_fmm_finishes(context, attempt$parameters)) {
    return(attempt)
  }
  tryCatch(.latents_fmm_finish_search(attempt, context), error = function(condition) {
    attempt$finish <- list(status = "unavailable", gain = 0,
                           em_converged = isTRUE(attempt$converged),
                           message = conditionMessage(condition))
    attempt
  })
}

#' The search of `.latents_fmm_finish()`
#' @inheritParams .latents_fmm_finish
#' @return The finished attempt.
#' @noRd
.latents_fmm_finish_search <- function(attempt, context) {
  # A start already at a bound has no interior maximum to be finished at; it
  # is finished with the parameters at the bound held.
  if (.multilpa_covariance_boundary(attempt$parameters, context$min_variance)) {
    return(.latents_fmm_finish_bound(attempt, context, "boundary"))
  }
  problem <- .latents_fmm_chart_problem(attempt$parameters, context)
  before <- attempt$expectation$log_likelihood
  # Wherever the search leaves the start, a variance all but on its bound is
  # settled there.
  .latents_fmm_settle(.latents_fmm_finish_move(attempt, context, problem), context, before,
                      problem$expectation)
}

#' The quasi-Newton search of `.latents_fmm_finish_search()`
#' @inheritParams .latents_fmm_finish
#' @param problem The start's chart problem (`.latents_fmm_chart_problem()`).
#' @return The attempt where the search left it, with `finish`.
#' @noRd
.latents_fmm_finish_move <- function(attempt, context, problem) {
  before <- attempt$expectation$log_likelihood
  search <- .latents_quasi_newton(
    problem$point, problem$lower, problem$value, .latents_fmm_search_gradient(problem),
    context$tol,
    control = list(maxit = 500L, factr = 10, pgtol = 0), scale = problem$observed)
  if (!search$improved) {
    attempt$finish <- list(status = "kept", gain = 0, em_converged = isTRUE(attempt$converged))
    return(attempt)
  }
  moved <- problem$parameters(search$par)
  if (.latents_fmm_outside(moved, context$min_variance)) {
    return(.latents_fmm_continue(attempt, context))
  }
  expectation <- problem$expectation(moved$parameters)
  rounding <- 1e-12 * (1 + abs(before))
  if (!is.finite(expectation$log_likelihood) ||
      expectation$log_likelihood < before - rounding) {
    attempt$finish <- list(status = "kept", gain = 0, em_converged = isTRUE(attempt$converged))
    return(attempt)
  }
  attempt$parameters <- moved$parameters
  attempt$expectation <- expectation
  attempt$history <- c(attempt$history, expectation$log_likelihood)
  attempt$finish <- list(status = "maximum", gain = expectation$log_likelihood - before,
                         em_converged = isTRUE(attempt$converged))
  attempt$converged <- isTRUE(search$converged)
  attempt
}

#' A finished start with a variance all but on its bound, put on the bound
#'
#' A unique variance and a factor variance are coordinates of the search on
#' the log scale, where the score of a variance going to zero vanishes with
#' the variance: the search stops a little above the bound and calls it a
#' maximum, or is still creeping towards it when its iterations end. Neither
#' is on the bound as `boundary` tests it, so one basin gave starts set aside
#' and starts kept. Each small variance (`.latents_fmm_near_bound()`) is
#' therefore tried on its bound: those that lose no likelihood there are put
#' on it together, and EM, which holds the bounds, is continued from that
#' point (`.latents_fmm_continue()`). The start becomes the higher of two
#' points, provided it is not below the search's point: where EM ends, and the
#' point on the bound itself (unconverged). EM can end on the bound, a
#' boundary solution, or leave the bound again for a maximum inside the
#' parameter space, which is then the start's maximum when EM converged
#' there. Where EM left the bound and did not converge, its point is a place
#' on the way and no estimate, and the point on the bound stands. A small
#' variance that is a maximum of its own loses likelihood on the bound and
#' stays where it is.
#' @inheritParams .latents_fmm_finish
#' @param before The log likelihood where EM stopped.
#' @param expectation The E-step as a function of a parameter list.
#' @return The attempt; or the boundary solution, with `finish$status`
#'   `"bound"`; or the maximum EM reached inside from the bound, with
#'   `finish$status` `"maximum"`.
#' @noRd
.latents_fmm_settle <- function(attempt, context, before, expectation) {
  near <- .latents_fmm_near_bound(attempt$parameters, context$min_variance)
  # Where the structure ties the unique variances together, one put on its
  # bound alone breaks it; there EM's own step holds the bound
  # (R/factor-mixture-pgmm.R).
  tied <- !is.null(context$structure) &&
    !is.null(.multilpa_chart(context$structure, dim(attempt$parameters$loadings)[3L],
                             dim(attempt$parameters$loadings)[1L])$uniqueness_design)
  if (tied) near <- Filter(function(mask) !any(mask$unique), near)
  if (!length(near)) return(attempt)
  at_search <- attempt$expectation$log_likelihood
  # A move to the bound that changes the log likelihood by less than this is
  # no loss: ten digits of it.
  floor <- at_search - 1e-10 * (1 + abs(at_search))
  lowered <- function(masks) {
    .latents_fmm_on_bound(attempt$parameters, context$min_variance,
                          Reduce(`|`, lapply(masks, `[[`, "unique")),
                          Reduce(`|`, lapply(masks, `[[`, "common")))
  }
  free <- vapply(near, function(mask) {
    reached <- expectation(lowered(list(mask)))$log_likelihood
    is.finite(reached) && reached >= floor
  }, logical(1))
  if (!any(free)) return(attempt)
  held <- attempt
  held$parameters <- lowered(near[free])
  held$expectation <- expectation(held$parameters)
  held$converged <- FALSE
  candidates <- list(.latents_fmm_continue(held, context), held)
  on_bound <- vapply(candidates, function(candidate) {
    .multilpa_covariance_boundary(candidate$parameters, context$min_variance)
  }, logical(1))
  # A point inside the parameter space is an estimate only where EM converged.
  value <- vapply(seq_along(candidates), function(index) {
    candidate <- candidates[[index]]
    reached <- candidate$expectation$log_likelihood
    usable <- is.finite(reached) && reached >= floor &&
      (on_bound[index] || isTRUE(candidate$converged))
    if (usable) reached else -Inf
  }, numeric(1))
  if (!any(is.finite(value))) return(attempt)
  chosen <- which.max(value)
  settled <- candidates[[chosen]]
  settled$history <- c(attempt$history, max(value))
  settled$finish <- list(status = if (on_bound[chosen]) "bound" else "maximum",
                         gain = max(value) - before,
                         em_converged = attempt$finish$em_converged)
  settled
}

#' The spectrum of each profile's common covariance
#' @param parameters A start's parameter list.
#' @return `NULL` when the factor covariances are not free; otherwise one
#'   list per profile with `root` and the eigen decomposition of
#'   `.latents_factor_common()`'s `inner`.
#' @noRd
.latents_fmm_common_spectra <- function(parameters) {
  factors <- parameters$factor_covariances
  if (is.null(factors) || isTRUE(parameters$factor_variances_zero)) return(NULL)
  d <- dim(parameters$loadings)[1L]
  q <- dim(parameters$loadings)[2L]
  lapply(seq_len(dim(factors)[3L]), function(profile) {
    common <- .latents_factor_common(matrix(factors[, , profile], q, q),
                                     matrix(parameters$loadings[, , profile], d, q))
    c(list(root = common$root), eigen(common$inner, symmetric = TRUE))
  })
}

#' The small variances of a start, as masks
#'
#' The unique variances, and the nonzero eigenvalues of the common covariance
#' of a structure with free factor covariances, that are below `near` and not
#' yet on the bound. Variances the profiles share (equal to eight digits, for
#' one indicator or one position of the spectrum) are one mask.
#' @param parameters A start's parameter list.
#' @param min_variance The variance lower bound.
#' @param near What counts as small: ten thousand bounds (with the default
#'   bound, a hundredth of the smallest indicator variance).
#' @return A list of masks, each a list of `unique` (profiles by indicators,
#'   logical) and `common` (profiles by factors, logical); empty when no
#'   variance is small.
#' @noRd
.latents_fmm_near_bound <- function(parameters, min_variance, near = 1e4 * min_variance) {
  loadings <- parameters$loadings
  d <- dim(loadings)[1L]
  q <- dim(loadings)[2L]
  k <- dim(loadings)[3L]
  spectra <- .latents_fmm_common_spectra(parameters)
  values <- list(
    unique = .latents_factor_uniquenesses(parameters$covariances, loadings,
                                          parameters$factor_covariances),
    common = if (is.null(spectra)) matrix(Inf, k, q) else
      t(matrix(vapply(spectra, `[[`, numeric(q), "values"), q, k)))
  empty <- list(unique = matrix(FALSE, k, d), common = matrix(FALSE, k, q))
  masks_of <- function(part) {
    small <- values[[part]] < near & values[[part]] > min_variance * (1 + 1e-8)
    unlist(lapply(which(colSums(small) > 0L), function(column) {
      profiles <- which(small[, column])
      lapply(unname(split(profiles, signif(values[[part]][profiles, column], 8L))),
             function(together) {
               mask <- empty
               mask[[part]][together, column] <- TRUE
               mask
             })
    }), recursive = FALSE)
  }
  c(masks_of("unique"), masks_of("common"))
}

#' The parameters with chosen variances put on their bound
#' @param parameters A start's parameter list.
#' @param min_variance The variance lower bound.
#' @param unique,common Logical matrices, profiles by indicators and profiles
#'   by factors (the spectrum of the common covariance, largest first): the
#'   variances to put on the bound.
#' @return The parameter list.
#' @noRd
.latents_fmm_on_bound <- function(parameters, min_variance, unique, common) {
  loadings <- parameters$loadings
  factors <- parameters$factor_covariances
  d <- dim(loadings)[1L]
  q <- dim(loadings)[2L]
  k <- dim(loadings)[3L]
  spectra <- .latents_fmm_common_spectra(parameters)
  uniquenesses <- .latents_factor_uniquenesses(parameters$covariances, loadings, factors)
  uniquenesses[unique] <- min_variance
  profiles <- lapply(seq_len(k), function(profile) {
    block <- matrix(loadings[, , profile], d, q)
    phi <- if (is.null(factors)) diag(q) else matrix(factors[, , profile], q, q)
    if (!is.null(spectra) && any(common[profile, ])) {
      spectrum <- spectra[[profile]]
      inner <- spectrum$vectors %*%
        (ifelse(common[profile, ], min_variance, spectrum$values) * t(spectrum$vectors))
      phi <- backsolve(spectrum$root, t(backsolve(spectrum$root, inner)))
      phi <- (phi + t(phi)) / 2
    }
    list(phi = phi, loadings = block,
         covariance = block %*% phi %*% t(block) + diag(uniquenesses[profile, ], d))
  })
  if (isTRUE(parameters$factor_variances_one) && any(common)) {
    # Factors of unit variance, with one correlation matrix for every profile:
    # the scale goes into the loadings.
    phi <- profiles[[which(rowSums(common) > 0L)[1L]]]$phi
    spread <- sqrt(diag(phi))
    phi <- phi / tcrossprod(spread)
    diag(phi) <- 1
    profiles <- lapply(seq_len(k), function(profile) {
      block <- sweep(profiles[[profile]]$loadings, 2L, spread, "*")
      list(phi = phi, loadings = block,
           covariance = block %*% phi %*% t(block) + diag(uniquenesses[profile, ], d))
    })
    parameters$loadings[] <- unlist(lapply(profiles, `[[`, "loadings"), use.names = FALSE)
  }
  bind <- function(part, size) {
    array(unlist(lapply(profiles, `[[`, part), use.names = FALSE), c(size, size, k))
  }
  parameters$covariances[] <- bind("covariance", d)
  if (!is.null(parameters$variances)) {
    parameters$variances[] <- t(vapply(profiles, function(part) diag(part$covariance),
                                       numeric(d)))
  }
  if (!is.null(spectra)) parameters$factor_covariances[] <- bind("phi", q)
  parameters
}

#' Continue the EM of a start whose finish left the parameter space
#'
#' The likelihood still rises towards a bound the search cannot hold. EM
#' holds every bound, so the start is carried on by EM at a tolerance ten
#' thousand times tighter, for the iterations it has left: it ends on the
#' bound, where `boundary = "exclude"` sets it aside, or at `max_iter`
#' unconverged.
#' @inheritParams .latents_fmm_finish
#' @return The continued attempt, `finish$status` `"bound"`.
#' @noRd
.latents_fmm_continue <- function(attempt, context) {
  before <- attempt$expectation$log_likelihood
  left <- as.integer(context$max_iter - attempt$iterations)
  if (left < 1L) {
    attempt$finish <- list(status = "bound", gain = 0,
                           em_converged = isTRUE(attempt$converged))
    attempt$converged <- FALSE
    return(attempt)
  }
  continued <- with(context, .multilpa_em(
    x, group_index, attempt$parameters, variance_model, min_variance, left,
    tol * 1e-4, covariance_model, codes, n_categories, min_probability, held,
    structure, prior_parameters, accelerate_em = identical(acceleration, "squarem"),
    sampling_weights = sampling_weights, extra = fitting_extra,
    covariance_pattern = covariance_pattern, constraints = response_constraints,
    parameter_constraints = parameter_constraints))
  continued$iterations <- attempt$iterations + continued$iterations
  continued$history <- c(attempt$history, continued$history[-1L])
  continued$finish <- list(status = "bound",
                           gain = continued$expectation$log_likelihood - before,
                           em_converged = isTRUE(attempt$converged))
  if (.multilpa_covariance_boundary(continued$parameters, context$min_variance)) {
    return(.latents_fmm_finish_bound(continued, context, "bound"))
  }
  continued
}

#' Among starts finished at one maximum, report the one EM alone reported
#'
#' Finished starts of one basin have one log likelihood, and the selection
#' then takes the earliest (`.multilpa_select_start()`). Where EM stopped,
#' their log likelihoods differed in the sixth digit, and latents 1.8.13 and
#' earlier reported whichever stopped highest. The two can be different
#' starts with the profiles in a different order. So that a fit keeps the
#' profile order it had, the start the EM points select is reported whenever
#' its finished log likelihood ties the best (within `tie`, the fit's EM
#' threshold) and it is itself converged and off the bounds.
#' @param starts The selection (`.latents_run_starts()`).
#' @param context The fit's context, with `interior`, `select_start`, `tie`.
#' @return `starts`, `best_start` possibly moved to a tied start.
#' @noRd
.latents_fmm_released_start <- function(starts, context) {
  attempts <- starts$attempts
  final <- if (is.null(starts$stage)) starts$valid else starts$valid & starts$stage == "final"
  finished <- vapply(attempts, function(attempt) !is.null(attempt$finish), logical(1))
  if (!any(final & finished)) return(starts)
  gain <- vapply(attempts, function(attempt) attempt$finish$gain %||% 0, numeric(1))
  em_converged <- vapply(attempts, function(attempt) {
    isTRUE(attempt$finish$em_converged %||% attempt$converged)
  }, logical(1))
  flags <- if (is.null(context$interior)) rep(TRUE, length(attempts)) else {
    vapply(seq_along(attempts), function(index) {
      final[index] && isTRUE(context$interior(attempts[[index]]))
    }, logical(1))
  }
  eligible <- final & flags & is.finite(starts$scores)
  # With every start on a bound the selection has already said so.
  if (!any(eligible)) return(starts)
  released <- .multilpa_select_start(
    ifelse(eligible, starts$scores - gain, -Inf), em_converged & eligible,
    context$select_start %||% "likelihood", tie = context$tie)
  best <- starts$best_start
  if (identical(released, best) || !eligible[best]) return(starts)
  same_maximum <- starts$scores[released] >= starts$scores[best] - context$tie &&
    (starts$converged[released] || !starts$converged[best])
  if (same_maximum) starts$best_start <- released
  starts
}

#' Newton steps for the reported start of a factor mixture
#'
#' The quasi-Newton search stops on the change in the log likelihood, where
#' the scores are near 1e-5; Newton's method on the analytic scores takes the
#' reported start to where they vanish (`.polish_newton()`), so that its
#' estimates, not only its log likelihood, are those of the maximum. A step
#' that lowers the log likelihood (a saddle) is not taken.
#' @param starts The selection (`.latents_run_starts()`).
#' @param context The fit's context.
#' @return `starts`, the reported attempt and its score at the Newton point.
#' @noRd
.latents_fmm_finish_best <- function(starts, context) {
  starts <- .latents_fmm_released_start(starts, context)
  best <- starts$best_start
  attempt <- starts$attempts[[best]]
  if (!is.null(attempt$finish) &&
      .multilpa_covariance_boundary(attempt$parameters, context$min_variance)) {
    return(tryCatch(.latents_fmm_newton_bound(starts, context),
                    error = function(condition) starts))
  }
  if (!identical(attempt$finish$status, "maximum")) return(starts)
  # Newton's steps need the chart and a Hessian that can be solved; where
  # they fail the search's point, already a finished start, is reported.
  tryCatch(.latents_fmm_newton_best(starts, context), error = function(condition) starts)
}

#' The Newton steps of `.latents_fmm_finish_best()`
#' @inheritParams .latents_fmm_finish_best
#' @return `starts`.
#' @noRd
.latents_fmm_newton_best <- function(starts, context) {
  best <- starts$best_start
  attempt <- starts$attempts[[best]]
  problem <- .latents_fmm_chart_problem(attempt$parameters, context)
  scale <- .multilpa_coordinate_scale(problem$object)
  free <- .multilpa_free_index(problem$object, "unconstrained")
  # A coordinate on the search's bound stays there.
  inside <- problem$point > problem$lower + 1e-8
  if (!all(inside)) return(starts)
  point <- .polish_newton(problem$point, problem$gradient, 1e-5 * scale[free])
  moved <- problem$parameters(point)
  before <- attempt$expectation$log_likelihood
  if (.latents_fmm_outside(moved, context$min_variance) ||
      .multilpa_covariance_boundary(moved$parameters, context$min_variance)) {
    return(starts)
  }
  expectation <- problem$expectation(moved$parameters)
  if (!is.finite(expectation$log_likelihood) ||
      expectation$log_likelihood < before - 1e-10 * (1 + abs(before))) {
    return(starts)
  }
  score <- max(abs(problem$gradient(point)) * scale[free]) / max(1, problem$observed)
  attempt$parameters <- moved$parameters
  attempt$expectation <- expectation
  attempt$history <- c(attempt$history, expectation$log_likelihood)
  attempt$finish$score <- score
  # At the maximum when the largest scaled score per observed value is below
  # the fit's tolerance, whatever stopped the search before.
  attempt$converged <- isTRUE(attempt$converged) || score <= context$tol
  starts$attempts[[best]] <- attempt
  starts$scores[best] <- expectation$log_likelihood
  starts$converged[best] <- attempt$converged
  starts
}

# ---------------------------------------------------------------------------
# A start at a bound.
#
# EM hardly moves a start whose unique variance is at `min_variance`: its
# factor is then almost observed, and the share of the information a step
# uses is of the order of that variance. The other parameters are therefore
# taken to their maximum with the ones at the bound held
# (R/factor-mixture-bounds.R), which is the maximum of the bounded problem and
# the point the conditional standard errors belong to.

#' The likelihood of a start with the parameters at the edge held
#' @param parameters,context As in `.latents_fmm_chart_problem()`.
#' @param release Whether a unique variance with its own coordinate is left
#'   to the search's lower bound, from which it can move away.
#' @return As `.latents_fmm_chart_problem()` returns, in the coordinates that
#'   are free with the edge held, with `scale` (one per coordinate); `NULL`
#'   when no parameter is at the edge.
#' @noRd
.latents_fmm_edge_problem <- function(parameters, context, release = FALSE) {
  problem <- .latents_fmm_chart_problem(parameters, context)
  object <- problem$object
  edge <- .latents_factor_edge(object, context$min_variance)
  if (is.null(edge)) return(NULL)
  free <- .multilpa_free_index(object, "unconstrained")
  full <- .multilpa_coefficients_raw(object, "unconstrained")
  lower <- rep(-Inf, length(full))
  lower[free] <- problem$lower
  if (release) edge$held <- edge$held[!is.finite(lower[edge$held])]
  map <- .latents_edge_map(edge, free, full)
  within <- function(point) map$restore(point)[free]
  n_full <- length(full)
  list(
    object = object, point = unname(full[map$free]), lower = lower[map$free],
    scale = .multilpa_coordinate_scale(object)[map$free], observed = problem$observed,
    value = function(point) problem$value(within(point)),
    gradient = function(point) {
      score <- numeric(n_full)
      score[free] <- problem$gradient(within(point))
      map$pull(score, map$restore(point))
    },
    parameters = function(point) problem$parameters(within(point)),
    expectation = problem$expectation)
}

#' Take a point of an edge problem as the attempt's
#' @param attempt An attempt.
#' @param problem From `.latents_fmm_edge_problem()`.
#' @param point A point of it.
#' @param context The start's context.
#' @return The attempt there, or `NULL` where the point is outside the
#'   parameter space or has a lower log likelihood.
#' @noRd
.latents_fmm_take <- function(attempt, problem, point, context) {
  moved <- problem$parameters(point)
  # The variance held is that of a factor given the others. The bound is on
  # the common covariance, which changes with the loadings too: a hair off
  # the bound after the steps, it is put back on it.
  spectra <- .latents_fmm_common_spectra(moved$parameters)
  if (!is.null(spectra)) {
    common <- do.call(rbind, lapply(spectra, function(spectrum) {
      abs(spectrum$values / context$min_variance - 1) < 0.01
    }))
    if (any(common)) {
      moved$parameters <- .latents_fmm_on_bound(
        moved$parameters, context$min_variance,
        matrix(FALSE, nrow(common), dim(moved$parameters$loadings)[1L]), common)
    }
  }
  if (.latents_fmm_outside(moved, context$min_variance)) return(NULL)
  expectation <- problem$expectation(moved$parameters)
  before <- attempt$expectation$log_likelihood
  if (!is.finite(expectation$log_likelihood) ||
      expectation$log_likelihood < before - 1e-10 * (1 + abs(before))) {
    return(NULL)
  }
  attempt$parameters <- moved$parameters
  attempt$expectation <- expectation
  attempt$history <- c(attempt$history, expectation$log_likelihood)
  attempt
}

#' Finish a start that is at a bound
#' @param attempt A complete EM attempt at a bound.
#' @param context The start's context.
#' @param status The status recorded in `finish`.
#' @return The attempt at the maximum given what is at the bound, `converged`
#'   the search's verdict; the EM attempt where the search does not apply or
#'   does not raise the log likelihood.
#' @noRd
.latents_fmm_finish_bound <- function(attempt, context, status) {
  before <- attempt$expectation$log_likelihood
  em_converged <- isTRUE(attempt$finish$em_converged %||% attempt$converged)
  gained <- attempt$finish$gain %||% 0
  attempt$finish <- list(status = status, gain = gained, em_converged = em_converged)
  problem <- .latents_fmm_edge_problem(attempt$parameters, context, release = TRUE)
  if (is.null(problem) || length(problem$point) == 0L) return(attempt)
  search <- .latents_quasi_newton(
    problem$point, problem$lower, problem$value, .latents_fmm_search_gradient(problem),
    context$tol,
    control = list(maxit = 500L, factr = 10, pgtol = 0), scale = problem$observed)
  finished <- if (search$improved) .latents_fmm_take(attempt, problem, search$par, context)
  if (is.null(finished)) return(attempt)
  finished$finish$gain <- gained + finished$expectation$log_likelihood - before
  finished$converged <- isTRUE(search$converged)
  finished
}

#' Newton steps for a reported start at a bound
#' @inheritParams .latents_fmm_finish_best
#' @return `starts`, the reported attempt where the scores of the parameters
#'   that are not held vanish; `converged` when they do.
#' @noRd
.latents_fmm_newton_bound <- function(starts, context) {
  best <- starts$best_start
  attempt <- starts$attempts[[best]]
  problem <- .latents_fmm_edge_problem(attempt$parameters, context)
  if (is.null(problem) || length(problem$point) == 0L) return(starts)
  score_at <- function(point) {
    max(abs(problem$gradient(point)) * problem$scale) / max(1, problem$observed)
  }
  point <- .polish_newton(problem$point, problem$gradient, 1e-5 * problem$scale)
  moved <- .latents_fmm_take(attempt, problem, point, context)
  if (is.null(moved)) {
    moved <- attempt
    point <- problem$point
  }
  moved$finish$score <- score_at(point)
  moved$converged <- isTRUE(attempt$converged) || moved$finish$score <= context$tol
  starts$attempts[[best]] <- moved
  starts$scores[best] <- moved$expectation$log_likelihood
  starts$converged[best] <- moved$converged
  starts
}
