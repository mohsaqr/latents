# Order restrictions on the regression effects of mixture_regression()
# (`restrict`): signs of coefficients and monotone effects across the levels
# of a factor predictor, as in Latent GOLD's ascending / descending and sign
# restrictions (Vermunt & Magidson, Latent GOLD technical guide, p. 42-43).
#
# The packed parameter vector theta (R/mixture-regression-inference.R) is
# written as theta = T phi with T linear and invertible, chosen so that every
# restriction is a bound on one coordinate of phi. A sign-restricted
# coefficient is its own coordinate. The coefficients b of a factor are
# replaced by the increments between the effects of adjacent levels,
# delta = D C b, with C the level-by-column contrast matrix read from the
# design and D first differences, so a monotone effect is delta >= 0 (or
# <= 0). T is the identity elsewhere.
#
# The unrestricted model is fitted first. When its estimate satisfies every
# restriction it is the restricted maximum and is returned unchanged.
# Otherwise the observed-data log likelihood is maximised under the bounds by
# L-BFGS-B with the analytic score, from every distinct start solution
# projected onto the bounds. Coordinates on a bound are held in the inference:
# a coefficient fixed at its bound has no standard error, the others are
# conditional on the active set.

#' The restrictions `restrict` offers
#' @noRd
.restrict_kinds <- function() c("positive", "negative", "increasing", "decreasing")

#' Refuse `restrict` with what it is not combined with
#'
#' Called before any other engine is chosen, so no branch of
#' `mixture_regression()` receives a restriction it would ignore.
#'
#' @param restrict The caller's `restrict`.
#' @param formula,family,random,known_class,constraints,weights,cluster,n_group_classes,random_membership
#'   The caller's arguments, as given.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.restrict_check_scope <- function(restrict, formula, family, random, known_class,
                                  constraints, weights, cluster, n_group_classes,
                                  random_membership) {
  if (is.null(restrict)) return(invisible(NULL))
  # "beta" came after the three: an abbreviation that named one of them
  # ("b") still does, so the two are matched apart.
  supported <- c("gaussian", "binomial", "poisson")
  family <- if (length(family) > 1L) "gaussian" else family
  given <- c(
    "several outcomes (a list of formulas)" = !inherits(formula, "formula"),
    "a family other than \"gaussian\", \"binomial\", \"poisson\" or \"beta\"" =
      !(is.character(family) && length(family) == 1L && !is.na(family) &&
          nzchar(family) && (!is.na(pmatch(family, supported)) ||
                               !is.na(pmatch(family, "beta")))),
    "`random` (a growth mixture)" = !is.null(random),
    "`known_class`" = !is.null(known_class),
    "`constraints`" = !is.null(constraints),
    "`weights`" = !is.null(weights),
    "`cluster`" = !is.null(cluster),
    "`n_group_classes` above 1" = !identical(as.numeric(n_group_classes), 1),
    "`random_membership`" = !identical(random_membership, FALSE))
  if (!any(given)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`restrict` sets the signs and the order of the regression effects of a",
    "Gaussian, binomial, Poisson or beta mixture regression; it is not combined",
    "with %s."), paste(names(given)[given], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Compile `restrict` against the fitted design
#'
#' @param restrict A named list or character vector: design column or factor
#'   predictor = `"positive"`, `"negative"`, `"increasing"` or `"decreasing"`.
#' @param spec The model specification.
#' @param data The caller's data (the factor predictors' levels).
#' @return A list of blocks, one per restricted term and place (a class or
#'   `common`): `variable`, `restriction`, `place`, `columns` (design
#'   columns), `to_coefficients` (b = G delta), `direction` (+1: delta >= 0,
#'   -1: delta <= 0) and `contrast` (a label per bounded coordinate). Raises
#'   `latents_bad_argument`.
#' @noRd
.restrict_compile <- function(restrict, spec, data) {
  .latents_require(
    "`restrict` must be a named list or character vector, e.g. list(x1 = \"positive\")" =
      (is.list(restrict) || is.character(restrict)) && length(restrict) > 0L &&
      !is.null(names(restrict)) && all(nzchar(names(restrict))) &&
      !anyNA(names(restrict)),
    "`restrict` names each term once" = !anyDuplicated(names(restrict)),
    "every element of `restrict` must be \"positive\", \"negative\", \"increasing\" or \"decreasing\"" =
      all(vapply(restrict, function(kind) {
        is.character(kind) && length(kind) == 1L && !is.na(kind) &&
          kind %in% .restrict_kinds()
      }, logical(1))))
  varying <- colnames(spec$x)
  shared <- colnames(spec$z)
  frame <- spec$model_data %||% data[spec$kept_rows, , drop = FALSE]
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  blocks <- lapply(names(restrict), function(variable) {
    kind <- restrict[[variable]]
    if (kind %in% c("positive", "negative")) {
      if (!(variable %in% c(varying, shared)) || identical(variable, "(Intercept)")) {
        refuse(sprintf(paste(
          "`restrict` gives a sign to `%s`, which is not a slope of the",
          "regression. The design columns are: %s."), variable,
          paste(setdiff(c(varying, shared), "(Intercept)"), collapse = ", ")))
      }
      return(list(variable = variable, restriction = kind, columns = variable,
                  to_coefficients = matrix(1, 1L, 1L),
                  direction = if (identical(kind, "positive")) 1 else -1,
                  contrast = variable))
    }
    values <- frame[[variable]]
    if (is.null(values) || !(is.factor(values) || is.character(values) ||
                               is.logical(values))) {
      refuse(sprintf(paste(
        "`restrict` orders the effect of `%s`, which is not a factor predictor",
        "of the data: \"increasing\" and \"decreasing\" compare the levels of a",
        "factor, in the order of its levels."), variable))
    }
    values <- droplevels(as.factor(values))
    levels <- levels(values)
    design <- cbind(spec$x, spec$z)
    main <- startsWith(colnames(design), variable) & !grepl(":", colnames(design), fixed = TRUE)
    # A column of the factor's main effect is constant within every level.
    constant <- vapply(which(main), function(column) {
      all(tapply(design[, column], values, function(v) diff(range(v))) < 1e-12)
    }, logical(1))
    columns <- colnames(design)[which(main)[constant]]
    interacting <- any(startsWith(colnames(design), variable) &
                         grepl(":", colnames(design), fixed = TRUE)) ||
      any(grepl(paste0(":", variable), colnames(design), fixed = TRUE))
    in_varying <- all(columns %in% varying)
    in_shared <- all(columns %in% shared)
    if (length(columns) != length(levels) - 1L || length(levels) < 2L ||
        !(in_varying || in_shared) || interacting) {
      refuse(sprintf(paste(
        "`restrict` cannot order the effect of `%s`: it needs the factor's",
        "main effect in a regression with an intercept (one column per level",
        "but one), without interactions, wholly class-specific or wholly `common`."),
        variable))
    }
    at_level <- match(levels, values)
    contrasts <- design[at_level, columns, drop = FALSE]
    steps <- diff(diag(length(levels))) %*% contrasts
    if (qr(steps)$rank < ncol(steps)) {
      refuse(sprintf("The coding of `%s` does not identify the steps between its levels.",
                     variable))
    }
    list(variable = variable, restriction = kind, columns = columns,
         to_coefficients = solve(steps),
         direction = if (identical(kind, "increasing")) 1 else -1,
         contrast = paste(levels[-length(levels)], levels[-1L], sep = " -> "))
  })
  # A class-specific term is restricted in every class, a common one once.
  places <- lapply(blocks, function(block) {
    place <- if (all(block$columns %in% varying)) {
      paste0("class_", seq_len(spec$n_classes))
    } else "common"
    lapply(place, function(one) c(block, list(place = one)))
  })
  unlist(places, recursive = FALSE)
}

#' The map theta = T phi and the bounds of phi
#'
#' @param blocks The compiled restrictions.
#' @param spec The model specification.
#' @param names_theta Names of the packed vector.
#' @return A list of `to_theta` (T), `to_phi` (its inverse), `lower`, `upper`
#'   (bounds of phi; the residual log standard deviations keep the variance
#'   floor) and `bounded`, a data frame with one row per bounded coordinate:
#'   `coordinate` (index into phi), `class`, `term`, `restriction`, `contrast`
#'   and `direction`.
#' @noRd
.restrict_map <- function(blocks, spec, names_theta) {
  size <- length(names_theta)
  to_theta <- diag(size)
  lower <- rep(-Inf, size)
  upper <- rep(Inf, size)
  located <- lapply(blocks, function(block) {
    at <- match(paste0("coefficient.", block$place, ".", block$columns), names_theta)
    stopifnot("every restricted coefficient is a packed coordinate" = !anyNA(at))
    at
  })
  # Blocks are disjoint, so T is filled block by block.
  to_theta <- Reduce(function(map, index) {
    map[located[[index]], located[[index]]] <- blocks[[index]]$to_coefficients
    map
  }, seq_along(blocks), to_theta)
  positive <- unlist(located[vapply(blocks, function(b) b$direction > 0, logical(1))])
  negative <- unlist(located[vapply(blocks, function(b) b$direction < 0, logical(1))])
  lower[positive] <- 0
  upper[negative] <- 0
  if (.mixture_normal(spec$family)) {
    lower[startsWith(names_theta, "log_sigma.")] <- 0.5 * log(spec$min_variance)
  }
  # A beta precision keeps its ceiling (`.latents_beta_precision_ceiling()`).
  if (.mixture_beta(spec$family)) {
    upper[startsWith(names_theta, "log_precision.")] <- log(spec$precision_ceiling)
  }
  bounded <- do.call(rbind, Map(function(block, at) {
    data.frame(coordinate = at, class = block$place, term = block$variable,
               restriction = block$restriction, contrast = block$contrast,
               direction = block$direction)
  }, blocks, located))
  list(to_theta = to_theta, to_phi = solve(to_theta), lower = lower, upper = upper,
       bounded = bounded)
}

#' Which bounded coordinates sit on their bound
#'
#' L-BFGS-B places a coordinate exactly on its bound, so the comparison only
#' allows for the rounding of T.
#' @param map The result of `.restrict_map()`.
#' @param theta The packed estimates.
#' @return A logical vector over phi.
#' @noRd
.restrict_active <- function(map, theta) {
  phi <- drop(map$to_phi %*% theta)
  active <- rep(FALSE, length(phi))
  at <- map$bounded$coordinate
  active[at] <- map$bounded$direction * phi[at] <= 1e-10 * (1 + max(abs(theta)))
  active
}

#' Maximise the likelihood under the restrictions
#'
#' @param fit The selected unrestricted fit.
#' @param results Every start's result (`.mixture_run_starts()`).
#' @param max_iter The caller's iteration bound.
#' @param n_starts The caller's number of random starts.
#' @param search The caller's `search` (`"informed"` or `"random"`).
#' @return The fit: unchanged when it satisfies the restrictions, else at the
#'   restricted maximum. Warns `latents_unconverged` when the optimiser
#'   stopped on its iteration bound.
#' @noRd
.restrict_fit <- function(fit, results, max_iter, n_starts = 0L, search = "informed") {
  spec <- fit$spec
  template <- fit$params
  theta <- .mixture_pack(spec, template)
  map <- .restrict_map(spec$restrictions, spec, names(theta))
  phi <- drop(map$to_phi %*% theta)
  # The unrestricted maximum inside the feasible set is the restricted one.
  if (all(phi >= map$lower) && all(phi <= map$upper)) return(fit)
  value <- function(point) {
    params <- .mixture_unpack(spec, drop(map$to_theta %*% point), template)
    log_likelihood <- .mixture_expectation(spec, params)$log_likelihood
    # L-BFGS-B needs a finite objective everywhere it steps.
    if (is.finite(log_likelihood)) -log_likelihood else sqrt(.Machine$double.xmax)
  }
  gradient <- function(point) {
    score <- .mixture_total_score(spec, drop(map$to_theta %*% point), template)
    score[!is.finite(score)] <- 0
    -drop(crossprod(map$to_theta, score))
  }
  # Each coordinate is stepped on its own standard-error scale.
  scores <- .mixture_unit_scores(spec, template, .mixture_expectation(spec, template))
  spread <- sqrt(colSums((scores %*% map$to_theta)^2))
  scale <- ifelse(is.finite(spread) & spread > 0, 1 / spread, 1)
  iterations <- max(1000L, max_iter)
  climb <- function(start) {
    start <- pmin(pmax(start, map$lower), map$upper)
    # L-BFGS-B can stop early on a flat stretch; it is restarted from where it
    # stopped, twice.
    Reduce(function(state, round) {
      stats::optim(state$par, value, gradient, method = "L-BFGS-B",
                   lower = map$lower, upper = map$upper,
                   control = list(parscale = scale, factr = 10, pgtol = 0,
                                  maxit = iterations))
    }, seq_len(3L), list(par = start))
  }
  # Every distinct start solution is a candidate: the restricted maximum need
  # not lie in the basin of the unrestricted one. The classes of another
  # start may be numbered differently, which the restrictions do not see.
  usable <- Filter(function(result) {
    !isTRUE(result$degenerate) && is.finite(result$expectation$log_likelihood)
  }, results)
  reached <- vapply(usable, function(result) result$expectation$log_likelihood, numeric(1))
  distinct <- usable[!duplicated(signif(reached, 8L))]
  starts <- c(list(phi), lapply(distinct, function(result) {
    drop(map$to_phi %*% .mixture_pack(spec, result$params))
  }))
  # Projecting a converged unrestricted solution can leave a class far from
  # every observation (a slope set to zero under an intercept fitted with
  # it), where the likelihood is flat and the climb goes nowhere. Two further
  # sets of candidates start inside the feasible set with every class on the
  # data: the M-step under the bounds at each start solution's posterior, and
  # the same step from the label launches of the unrestricted search. The
  # launches are screened by a short climb, and the best three are climbed.
  repaired <- lapply(distinct, function(result) {
    .restrict_bounded_step(spec, map, result$params, result$expectation)
  })
  launched <- lapply(.restrict_launches(spec, n_starts, search), function(launch) {
    .restrict_bounded_step(spec, map, .mixture_null_params(spec), launch)
  })
  screened <- lapply(launched, function(start) {
    stats::optim(start, value, gradient, method = "L-BFGS-B", lower = map$lower,
                 upper = map$upper, control = list(parscale = scale, maxit = 100L))
  })
  reached_screened <- vapply(screened, `[[`, numeric(1), "value")
  kept <- utils::head(order(reached_screened)[!duplicated(signif(sort(reached_screened), 6L))], 3L)
  climbs <- lapply(c(starts, repaired, lapply(screened[kept], `[[`, "par")), climb)
  best <- climbs[[which.min(vapply(climbs, `[[`, numeric(1), "value"))]]
  # Coordinates on a bound are set exactly on it.
  solution <- pmin(pmax(best$par, map$lower), map$upper)
  # Convergence is judged on the Karush-Kuhn-Tucker conditions, not on the
  # optimiser's code (at this precision L-BFGS-B often ends in its line
  # search): the score, on each coordinate's standard-error scale, vanishes
  # except where it pushes a coordinate against its bound.
  slope <- gradient(solution)
  blocked <- (solution <= map$lower & slope > 0) | (solution >= map$upper & slope < 0)
  stationarity <- max(abs(slope * scale)[!blocked], 0)
  converged <- is.finite(stationarity) && stationarity <= 1e-4
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The restricted maximisation did not converge (scaled score %.2g; %s);",
      "the estimates are not a restricted maximum. Raise `max_iter`."),
      stationarity, best$message %||% "iteration bound"),
      class = "latents_unconverged", call = NULL))
  }
  params <- .mixture_unpack(spec, drop(map$to_theta %*% solution), template)
  # The winning candidate may number the classes as another start did.
  fit$params <- .mixture_order_classes(spec, params, .mixture_expectation(spec, params))
  fit$expectation <- .mixture_expectation(spec, fit$params, weighted = FALSE)
  fit$log_likelihood <- .mixture_expectation(spec, fit$params)$log_likelihood
  fit$converged <- isTRUE(fit$converged) && converged
  fit
}

#' The M-step under the bounds at given posteriors
#'
#' The class sizes take their M-step values. When the unrestricted M-step of
#' the regressions breaks a bound, the posterior-weighted complete-data log
#' likelihood of the regression block is maximised under the bounds instead
#' (L-BFGS-B with its analytic gradient, the posteriors held).
#'
#' @param spec The model specification.
#' @param map The result of `.restrict_map()`.
#' @param template A parameter list the M-step starts from.
#' @param expectation An E-step result, or the pseudo E-step of a label launch
#'   (`.mixture_seed_expectation()`).
#' @return A point of phi inside the bounds.
#' @noRd
.restrict_bounded_step <- function(spec, map, template, expectation) {
  params <- .mixture_maximization(spec, template, expectation)
  theta <- .mixture_pack(spec, params)
  phi <- drop(map$to_phi %*% theta)
  if (all(phi >= map$lower) && all(phi <= map$upper)) return(phi)
  # The class sizes do not enter the regression block's objective.
  held <- !(startsWith(names(theta), "coefficient.") | startsWith(names(theta), "log_sigma.") |
              startsWith(names(theta), "log_precision."))
  value <- function(point) {
    objective <- .mixture_regression_objective(
      spec, .mixture_unpack(spec, drop(map$to_theta %*% point), params), expectation$tau)
    # L-BFGS-B needs a finite objective everywhere it steps.
    if (is.finite(objective)) -objective else sqrt(.Machine$double.xmax)
  }
  gradient <- function(point) {
    current <- .mixture_unpack(spec, drop(map$to_theta %*% point), params)
    # The E-step's shape at this point, with the posteriors that are held: the
    # regression block's scores are then the gradient of the objective.
    shaped <- utils::modifyList(.mixture_expectation(spec, current), list(tau = expectation$tau))
    score <- colSums(.mixture_unit_scores(spec, current, shaped))
    score[held | !is.finite(score)] <- 0
    -drop(crossprod(map$to_theta, score))
  }
  stats::optim(pmin(pmax(phi, map$lower), map$upper), value, gradient, method = "L-BFGS-B",
               lower = map$lower, upper = map$upper, control = list(maxit = 200L))$par
}

#' Label launches of the restricted search
#'
#' The launches of `.mixture_run_starts()` (residual labels, random labels and
#' the informed ones), drawn on a side stream so that the caller's random
#' numbers are those of a fit without restrictions.
#'
#' @param spec The model specification.
#' @param n_starts Number of random launches.
#' @param search `"informed"` or `"random"`.
#' @return A list of pseudo E-steps (`.mixture_seed_expectation()`); empty
#'   for one class, whose regression has a single maximum.
#' @noRd
.restrict_launches <- function(spec, n_starts, search) {
  if (spec$n_classes < 2L || n_starts < 1L) return(list())
  units <- if (identical(spec$nesting, "observation")) spec$n else spec$n_groups
  .mixture_side_stream({
    random <- lapply(seq_len(n_starts), function(start) {
      sample(rep_len(seq_len(spec$n_classes), units))
    })
    informed <- if (identical(search, "informed")) {
      features <- .mixture_informed_features(spec)
      lapply(seq_len(.mixture_informed_count(n_starts)), function(start) {
        .mixture_informed_labels(features, spec$n_classes)
      })
    }
    lapply(c(list(.mixture_residual_labels(spec)), random, informed), function(labels) {
      .mixture_seed_expectation(spec, labels)
    })
  })
}

#' The restrictions of a fit as a tidy table
#'
#' @param x A `latents_mixture_regression` fit made with `restrict`.
#' @return One row per bound: `class` (`"class_k"` or `"common"`), `term`,
#'   `restriction`, `contrast` (the coefficient, or the two adjacent levels of
#'   a factor), `estimate` (the coefficient, or the step between the levels),
#'   `active` (the estimate is on the bound) and `multiplier` (the derivative
#'   of the log likelihood towards the outside of the bound: positive on an
#'   active bound, about zero otherwise).
#' @noRd
.restrict_frame <- function(x) {
  spec <- .mixture_carrying_spec(x$spec)
  theta <- .mixture_pack(spec, x$params)
  map <- .restrict_map(spec$restrictions, spec, names(theta))
  phi <- drop(map$to_phi %*% theta)
  score <- drop(crossprod(map$to_theta, .mixture_total_score(spec, theta, x$params)))
  at <- map$bounded$coordinate
  data.frame(class = map$bounded$class, term = map$bounded$term,
             restriction = map$bounded$restriction, contrast = map$bounded$contrast,
             estimate = phi[at], active = .restrict_active(map, theta)[at],
             multiplier = -map$bounded$direction * score[at],
             row.names = NULL)
}

#' One line of the print method on the restrictions
#' @param x A `latents_mixture_regression` fit.
#' @return `x`, invisibly.
#' @noRd
.restrict_print <- function(x) {
  if (is.null(x$spec$restrictions)) return(invisible(x))
  table <- .restrict_frame(x)
  cat(sprintf(paste("Order restrictions: %d bound%s, %d active (estimates on",
                    "the bound); get_results(x, \"restrictions\")\n"),
              nrow(table), if (nrow(table) == 1L) "" else "s", sum(table$active)))
  invisible(x)
}

#' Covariance of the packed estimates with restrictions on their bounds
#'
#' The active bounds are held: the estimates move in the free coordinates of
#' phi only, theta = T_free phi_free + constant. The information and the
#' scores are taken along the directions B = A T_free those coordinates move
#' the centred chart in (`.mixture_chart()`), and the covariance is mapped back
#' as T_free V T_free'. A coefficient that only held coordinates move is on
#' its bound: no error (`held`). Coefficients tied by an active monotone bound
#' share theirs.
#'
#' @param spec,params,theta,chart,scores As in `.mixture_inference()`; `scores`
#'   are the unit scores in the chart.
#' @param chart_params The parameters in the chart.
#' @param active Logical over phi: the coordinates on a bound.
#' @param map The result of `.restrict_map()`.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return The list `.mixture_inference()` returns, with `held`.
#' @noRd
.restrict_inference <- function(spec, params, theta, chart, chart_params, scores,
                                active, map, vcov_type) {
  free <- map$to_theta[, !active, drop = FALSE]
  directions <- chart$to_chart %*% free
  grouped <- identical(spec$nesting, "observation") && !is.null(spec$id)
  clustered_on <- if (grouped || !identical(spec$nesting, "observation")) spec$id else "row"
  free_scores <- scores %*% directions
  scores_for_meat <- if (grouped) rowsum(free_scores, spec$group_index, reorder = TRUE) else
    free_scores
  n_units <- nrow(scores_for_meat)
  chart_information <- if (identical(vcov_type, "opg")) NULL else
    .mixture_observed_information(chart$spec, chart_params, scores)
  information <- if (identical(vcov_type, "opg")) crossprod(free_scores) else {
    # With phi = A theta the raw information is A' I_chart A, so along
    # theta = T_free psi it is (A T_free)' I_chart (A T_free).
    crossprod(directions, chart_information %*% directions)
  }
  information <- (information + t(information)) / 2
  if (identical(vcov_type, "robust")) {
    .multilpa_require_clusters(n_units, ncol(free), "A robust regression covariance",
                               unit = "independent units")
    .inference_require_rank(scores_for_meat,
                            "The unit scores are rank deficient; robust inference is unavailable.")
  }
  inverse <- .mixture_invert(information)
  free_vcov <- if (identical(vcov_type, "robust")) {
    .inference_sandwich(inverse, crossprod(scores_for_meat), n_units)
  } else inverse
  vcov <- free %*% free_vcov %*% t(free)
  vcov <- (vcov + t(vcov)) / 2
  dimnames(vcov) <- list(names(theta), names(theta))
  list(theta = theta, vcov = vcov, vcov_type = vcov_type,
       clustered_on = if (identical(vcov_type, "robust")) clustered_on else NA,
       information = information,
       held = stats::setNames(rowSums(abs(free)) == 0, names(theta)),
       score_norm = max(abs(colSums(free_scores))))
}
