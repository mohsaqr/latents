# Inference outputs of a plain lpa() or lca() fit: the identification check,
# the per-unit log likelihoods and influence statistics, and the jackknife
# and expected-information standard errors.
#
# Everything here works in the fit's free unconstrained coordinates, with the
# unit scores of R/robust.R and an observed information differenced from
# them, so the same three pieces (log likelihood, unit scores, information)
# serve every table.

#' Refuse a fit that is not a plain lpa() or lca() fit
#'
#' The identification, influence and jackknife outputs are defined for one
#' level, one row per unit, and maximum likelihood without weights, priors,
#' constraints or transformed indicators.
#'
#' @param x Any object.
#' @param what The table or argument asked for, for the message.
#' @return `NULL`, invisibly; `latents_bad_argument` otherwise.
#' @noRd
.io_require_plain <- function(x, what) {
  reason <- .io_plain_reason(x)
  if (is.null(reason)) return(invisible(NULL))
  stop(errorCondition(sprintf(
    "%s is available for a plain lpa() or lca() fit; this object is refused because %s.",
    what, reason), class = "latents_bad_argument", call = NULL))
}

#' Why a fit is not a plain lpa() or lca() fit
#' @param x Any object.
#' @return `NULL` for a plain fit, otherwise the reason as a clause.
#' @noRd
.io_plain_reason <- function(x) {
  other <- c("multilpa_covariates", "multilpa_transitions", "multilpa_known_class")
  if (!inherits(x, "multilpa") || inherits(x, other) ||
                !isTRUE(x$single_level) || !identical(as.integer(x$n_group_classes), 1L)) {
    "it is not a single-level fit without covariates"
  } else if (isTRUE(x$noise)) {
    "it has a noise component"
  } else if (!is.null(x$sampling_weights) || .latents_has_design(x)) {
    "it has sampling weights or a design"
  } else if (!is.null(x$prior)) {
    "it was fitted with a prior"
  } else if (.latents_has_constraints(x) || length(x$fixed %||% character()) > 0L) {
    "it has fixed or constrained parameters"
  } else if (!is.null(x$extra_data)) {
    "it has ordinal, count or censored indicators or direct effects"
  } else if (!identical(x$centering %||% "none", "none") ||
             !identical(x$scaling %||% "none", "none")) {
    "its indicators were centred or scaled"
  } else if (.latents_is_factor_structure(x$covariance_structure)) {
    "it is a factor mixture"
  } else NULL
}

#' The likelihood of a plain fit as functions of its free coordinates
#'
#' @param x A plain lpa() or lca() fit.
#' @param data The fitting data, or `NULL` for the stored data.
#' @return A list: `theta` (the named free unconstrained estimate),
#'   `unit_log_likelihood(theta)` (one value per unit), `scores(theta)` (units
#'   by coordinates), `natural(theta)` (the free natural parameters at
#'   `theta`), `n` and the prepared `codes`, `object` and `free` index.
#' @noRd
.io_model <- function(x, data = NULL) {
  data <- .multilpa_resolve_data(x, data)
  prepared <- .multilpa_inference_matrix(x, data)
  stopifnot("a single-level fit has one row per unit" =
              identical(as.integer(x$group_index), seq_len(nrow(prepared$x))))
  object <- x
  centers <- prepared$centers
  object$means <- sweep(x$means, 2L, centers, "-")
  full <- .multilpa_coefficients(object, "unconstrained")
  free <- .multilpa_free_index(x, "unconstrained")
  free_natural <- .multilpa_free_index(x, "natural")
  fill <- function(theta) {
    stopifnot("`theta` must be one finite number per free coordinate" =
                is.numeric(theta) && length(theta) == length(free))
    full[free] <- theta
    full
  }
  expectation <- function(theta) {
    .multilpa_expectation(prepared$x, x$group_index, .multilpa_decode(fill(theta), object),
                          prepared$codes, NULL, NULL)
  }
  fields <- c("means", "variances", "covariances", "profile_probabilities",
              "group_probabilities", "response_probabilities")
  natural <- function(theta) {
    decoded <- .multilpa_decode(fill(theta), object)
    moved <- x
    present <- intersect(fields, intersect(names(decoded), names(x)))
    moved[present] <- lapply(present, function(field) {
      value <- decoded[[field]]
      # The fit's own names label the coefficients.
      if (identical(dim(value), dim(x[[field]]))) dimnames(value) <- dimnames(x[[field]])
      if (is.null(dim(value)) && length(value) == length(x[[field]])) {
        names(value) <- names(x[[field]])
      }
      if (is.list(value) && is.list(x[[field]])) {
        value <- Map(function(new, old) {
          dimnames(new) <- dimnames(old)
          new
        }, value, x[[field]])
        names(value) <- names(x[[field]])
      }
      value
    })
    moved$means <- sweep(moved$means, 2L, centers, "+")
    .multilpa_coefficients(moved, "natural")[free_natural]
  }
  list(theta = full[free], n = nrow(prepared$x), codes = prepared$codes, object = object,
       free = free, free_natural = free_natural, fill = fill,
       log_likelihood = function(theta) expectation(theta)$log_likelihood,
       unit_log_likelihood = function(theta) as.numeric(expectation(theta)$group_log_likelihood),
       scores = function(theta) {
         .multilpa_group_scores(fill(theta), prepared$x, object, prepared$codes)[
           , free, drop = FALSE]
       },
       natural = natural)
}

#' Observed information of a plain fit at a point, from its unit scores
#' @param model The list of `.io_model()`.
#' @param theta The point.
#' @param step Relative step of the five-point difference.
#' @return A symmetric matrix named by the coordinates.
#' @noRd
.io_information <- function(model, theta, step = 1e-4) {
  .inference_score_information(function(point) colSums(model$scores(point)),
                               theta, step, scheme = "five_point", h_rule = "plus1")
}

#' Solve the score equations near a point by Newton steps with a held matrix
#'
#' `theta <- theta + I^{-1} g(theta)` with the information `I` held (a chord
#' iteration), which converges linearly at the rate of the change in the
#' information, small for the deletion of one unit. The number of steps is
#' bounded and a run that does not settle is flagged.
#'
#' @param gradient A function of the coordinates returning the score.
#' @param theta The starting point.
#' @param inverse The inverse of the held information.
#' @param tol Largest absolute step at which the iteration stops.
#' @param max_iter The bound on the number of steps.
#' @return A list of `theta`, `converged` and `iterations`.
#' @noRd
.io_solve_scores <- function(gradient, theta, inverse, tol = 1e-10, max_iter = 100L) {
  state <- list(theta = theta, converged = FALSE, iterations = 0L)
  # A bounded fixed-point iteration: each step needs the previous one.
  while (!state$converged && state$iterations < max_iter) {
    move <- as.vector(inverse %*% gradient(state$theta))
    if (any(!is.finite(move))) break
    state$theta <- state$theta + move
    state$iterations <- state$iterations + 1L
    state$converged <- max(abs(move)) < tol
  }
  state
}

#' The estimate, its information and unit scores, for the deletion statistics
#'
#' The reported estimate is where EM stopped, which is not exactly the
#' stationary point; the deletion statistics compare maxima, so the estimate
#' is first settled by Newton steps (a move far below the reported digits).
#'
#' @param x A plain fit.
#' @param data The fitting data or `NULL`.
#' @param what The caller, for messages.
#' @return The list of `.io_model()` with `theta` settled, `information`,
#'   `inverse`, `unit_scores` and `unit_log_likelihood_at` (the values at the
#'   settled estimate).
#' @noRd
.io_settled <- function(x, data, what) {
  .io_require_plain(x, what)
  .multilpa_check_regularity(x, "observed", "error")
  model <- .io_model(x, data)
  information <- .io_information(model, model$theta)
  .inference_positive_definite(information, "min_le_eps_max", paste(
    "The observed information is singular,",
    "so no deletion statistic or jackknife can be formed;",
    "get_results(x, \"identification\") reports the rank."))
  inverse <- chol2inv(chol(information))
  settled <- .io_solve_scores(function(theta) colSums(model$scores(theta)),
                              model$theta, inverse)
  if (!settled$converged) {
    warning(warningCondition(sprintf(paste(
      "%s: the score equations did not settle in %d Newton steps from the",
      "reported estimate; refit with a tighter `tol`."), what, settled$iterations),
      class = "latents_unconverged", call = NULL))
  }
  names(settled$theta) <- names(model$theta)
  model$theta <- settled$theta
  model$information <- .io_information(model, model$theta)
  model$inverse <- chol2inv(chol(model$information))
  model$unit_scores <- model$scores(model$theta)
  model
}

#' Solve the score equations by Newton steps with the information recomputed
#'
#' The fallback of [.io_solve_scores()] for a deleted unit whose leave-one-out
#' information differs too much from the held one for the chord iteration to
#' settle (an influential unit). Each step uses the information at the current
#' point, with eigenvalues below `1e-8` of the largest raised to that floor,
#' and is halved until the objective does not fall. The run has converged
#' when the step is below `tol` or the Newton decrement `g' I^-1 g` is below
#' `1e-14` (a maximum on a boundary, where a logit keeps growing while the
#' probabilities no longer move).
#'
#' @param gradient A function of the coordinates returning the score.
#' @param objective A function of the coordinates returning the log
#'   likelihood whose score `gradient` is.
#' @param theta The starting point.
#' @param tol Largest absolute step at which the iteration stops.
#' @param max_iter The bound on the number of steps.
#' @return A list of `theta`, `converged` and `iterations`.
#' @noRd
.io_solve_newton <- function(gradient, objective, theta, tol = 1e-10, max_iter = 100L) {
  state <- list(theta = theta, converged = FALSE, iterations = 0L, value = objective(theta))
  halvings <- 0.5^(0:30)
  # A bounded Newton iteration: each step needs the previous one.
  while (!state$converged && state$iterations < max_iter) {
    score <- gradient(state$theta)
    # The information is differenced from scores around the point, which can
    # fail beside a boundary; the run then stops unsettled and is reported.
    information <- tryCatch(
      .inference_score_information(gradient, state$theta, 1e-4,
                                   scheme = "five_point", h_rule = "plus1"),
      error = function(condition) NULL)
    if (is.null(information) || any(!is.finite(score)) || any(!is.finite(information))) break
    spectrum <- eigen(information, symmetric = TRUE)
    curvature <- pmax(spectrum$values, 1e-8 * max(abs(spectrum$values)))
    rotated <- as.vector(crossprod(spectrum$vectors, score))
    move <- as.vector(spectrum$vectors %*% (rotated / curvature))
    decrement <- sum(rotated^2 / curvature)
    values <- vapply(halvings, function(fraction) {
      # A long step can leave the region where the likelihood is finite.
      tryCatch(objective(state$theta + fraction * move), error = function(condition) NA_real_)
    }, numeric(1))
    accepted <- which(is.finite(values) & values >= state$value - 1e-12 * (1 + abs(state$value)))
    if (length(accepted) == 0L) break
    fraction <- halvings[[accepted[[1L]]]]
    state$theta <- state$theta + fraction * move
    state$value <- values[[accepted[[1L]]]]
    state$iterations <- state$iterations + 1L
    state$converged <- max(abs(fraction * move)) < tol || decrement < 1e-14
  }
  state[c("theta", "converged", "iterations")]
}

#' Leave-one-out estimates of a plain fit
#'
#' Each unit's deleted estimate solves the score equations of the other
#' units, started from the full estimate, so every deleted estimate is the
#' same labelled solution as the fit. The chord iteration with the full
#' data's information is tried first; a unit it does not settle for is solved
#' by Newton steps with the deleted data's own information.
#'
#' @param model The list of `.io_settled()`.
#' @return A units-by-coordinates matrix of deleted estimates, with attribute
#'   `converged` (one logical per unit).
#' @noRd
.io_leave_one_out <- function(model) {
  runs <- lapply(seq_len(model$n), function(unit) {
    gradient <- function(theta) colSums(model$scores(theta)[-unit, , drop = FALSE])
    # A chord step that leaves the region where the likelihood is finite
    # raises an error in the scores; the unit then goes to the Newton solver.
    chord <- tryCatch(.io_solve_scores(gradient, model$theta, model$inverse),
                      error = function(condition) list(converged = FALSE))
    if (chord$converged) return(chord)
    .io_solve_newton(gradient,
                     function(theta) sum(model$unit_log_likelihood(theta)[-unit]),
                     model$theta)
  })
  estimates <- do.call(rbind, lapply(runs, `[[`, "theta"))
  colnames(estimates) <- names(model$theta)
  attr(estimates, "converged") <- vapply(runs, `[[`, logical(1), "converged")
  estimates
}

#' Warn about leave-one-out estimates that did not settle
#' @param estimates The matrix of `.io_leave_one_out()`.
#' @param what The caller, for the message.
#' @return `NULL`, invisibly.
#' @noRd
.io_warn_unsettled <- function(estimates, what) {
  failed <- sum(!attr(estimates, "converged"))
  if (failed > 0L) {
    warning(warningCondition(sprintf(
      "%s: %d of %d leave-one-out estimates did not settle; their rows are approximate.",
      what, failed, nrow(estimates)), class = "latents_unconverged", call = NULL))
  }
  invisible(NULL)
}

#' Per-unit log-likelihood contributions
#' @param x A plain lpa() or lca() fit.
#' @param data The fitting data, or `NULL` for the stored data.
#' @return A data frame, one row per unit: `unit` (row of the data) and
#'   `log_likelihood`, summing to the fit's log likelihood.
#' @noRd
.io_unit_log_likelihood <- function(x, data = NULL) {
  .io_require_plain(x, "`what = \"unit_log_likelihood\"`")
  model <- .io_model(x, data)
  data.frame(unit = seq_len(model$n),
             log_likelihood = model$unit_log_likelihood(model$theta),
             stringsAsFactors = FALSE)
}

#' Influence of each unit: likelihood displacement and Cook's distance
#'
#' With `d_i` the change of the estimate when unit `i` is deleted and `I` the
#' observed information of the full data, Cook's distance is `d_i' I d_i`
#' (Cook, 1977, in the generalized form Mplus saves, without a division by
#' the number of parameters) and the likelihood displacement is
#' `2 (l(theta) - l(theta_(i)))` on the full data (Cook and Weisberg, 1982).
#' `d_i` is in the free coordinates (means, log variances, baseline-category
#' logits). Mplus's OUTCOOK moves a variance on the variance scale and a
#' polytomous item in cumulative logits, so the two agree exactly only for
#' binary items; in Mplus's coordinates the exact statistic is Mplus's
#' (tests/equivalence/test-influence.R).
#' The one-step approximation takes `d_i = -I^{-1} s_i` from the unit's score
#' `s_i`; `"exact"` solves each leave-one-out likelihood.
#'
#' @param x A plain lpa() or lca() fit.
#' @param data The fitting data, or `NULL` for the stored data.
#' @param method `"one_step"` or `"exact"`.
#' @return A data frame, one row per unit: `unit`, `log_likelihood`,
#'   `likelihood_displacement`, `cooks_distance` and `method`.
#' @noRd
.io_influence <- function(x, data = NULL, method = c("one_step", "exact")) {
  method <- .latents_match_arg(method, c("one_step", "exact"), "method")
  model <- .io_settled(x, data, "`what = \"influence\"`")
  deleted <- if (identical(method, "exact")) {
    estimates <- .io_leave_one_out(model)
    .io_warn_unsettled(estimates, "`what = \"influence\"`")
    estimates
  } else {
    sweep(-model$unit_scores %*% model$inverse, 2L, model$theta, "+")
  }
  moves <- sweep(deleted, 2L, model$theta, "-")
  full <- model$log_likelihood(model$theta)
  displaced <- vapply(seq_len(model$n), function(unit) {
    # A one-step move can leave the region where the likelihood is finite.
    tryCatch(model$log_likelihood(deleted[unit, ]),
             error = function(condition) NA_real_)
  }, numeric(1))
  result <- data.frame(
    unit = seq_len(model$n),
    log_likelihood = model$unit_log_likelihood(model$theta),
    likelihood_displacement = 2 * (full - displaced),
    cooks_distance = rowSums((moves %*% model$information) * moves),
    method = method, stringsAsFactors = FALSE)
  if (anyNA(result$likelihood_displacement)) {
    warning(warningCondition(sprintf(paste(
      "The likelihood is not finite at the one-step deleted estimate of %d",
      "unit(s); their likelihood displacement is NA. Use `method = \"exact\"`."),
      sum(is.na(result$likelihood_displacement))),
      class = "latents_influence_not_finite", call = NULL))
  }
  result
}

#' Every response pattern of a latent class fit, as a code matrix
#' @param model The list of `.io_model()` of an lca() fit.
#' @return An integer matrix, one row per pattern, with the attributes of the
#'   fit's own code matrix.
#' @noRd
.io_patterns <- function(model) {
  blocks <- model$object$response_probabilities
  grid <- as.matrix(expand.grid(lapply(blocks, function(block) seq_len(ncol(block))),
                                KEEP.OUT.ATTRS = FALSE))
  storage.mode(grid) <- "integer"
  colnames(grid) <- colnames(model$codes)
  kept <- attributes(model$codes)
  kept <- kept[setdiff(names(kept), c("dim", "dimnames"))]
  attributes(grid) <- c(attributes(grid), kept)
  grid
}

#' Pattern probabilities and their scores for a latent class fit
#'
#' The fit's own unit scores are evaluated on an artificial sample holding
#' each response pattern once, which gives `d log(pi_y) / d theta` for every
#' cell of the table without a second implementation of the model.
#'
#' @param model The list of `.io_model()` of an lca() fit.
#' @param theta The free coordinates at which to evaluate.
#' @return A list of `probability` (one per pattern) and `scores` (patterns by
#'   coordinates).
#' @noRd
.io_pattern_scores <- function(model, theta) {
  patterns <- .io_patterns(model)
  n_patterns <- nrow(patterns)
  object <- model$object
  object$group_index <- seq_len(n_patterns)
  object$group_ids <- as.character(seq_len(n_patterns))
  object$n_groups <- n_patterns
  object$n_observations <- n_patterns
  empty <- matrix(numeric(0), n_patterns, 0L)
  full <- model$fill(theta)
  expectation <- .multilpa_expectation(empty, object$group_index,
                                       .multilpa_decode(full, object), patterns, NULL, NULL)
  list(probability = exp(as.numeric(expectation$group_log_likelihood)),
       scores = .multilpa_group_scores(full, empty, object, patterns)[
         , model$free, drop = FALSE])
}

#' Identification check by the rank of a Jacobian
#'
#' For a latent class fit the Jacobian of the response-pattern probabilities
#' with respect to the free parameters (Goodman, 1974); for a profile fit,
#' whose implied quantities are a density, the unit scores on the fit's own
#' data, whose cross-product is the outer-product information. A model is
#' locally identified at a point when the matrix has full column rank. It is
#' evaluated at the estimate and at random parameter values, since a rank
#' lost at the estimate alone (a boundary, an empty class) is a property of
#' the solution and not of the model.
#'
#' @param x A plain lpa() or lca() fit.
#' @param data The fitting data, or `NULL` for the stored data.
#' @param n_points Number of random parameter values.
#' @param seed Seed of the random values, or `NULL`.
#' @param tol A singular value at most `tol` times the largest counts as zero.
#' @return A data frame, one row per evaluation point: `point`,
#'   `n_parameters`, `rank`, `deficiency`, `identified`, `singular_1` to
#'   `singular_3` (the three smallest singular values, smallest first),
#'   `singular_max` and `null_parameters` (the coordinates with a loading
#'   above 0.1 in absolute value on a null direction, comma separated).
#' @noRd
.io_identification <- function(x, data = NULL, n_points = 5L, seed = NULL, tol = 1e-8) {
  .io_require_plain(x, "`what = \"identification\"`")
  .latents_require(
    "`n_points` must be a single non-negative integer" =
      is.numeric(n_points) && length(n_points) == 1L && is.finite(n_points) &&
      n_points >= 0 && n_points == floor(n_points),
    "`tol` must be a single number in (0, 1)" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0 && tol < 1)
  .multilpa_check_seed(seed)
  .latents_local_seed(seed, after = FALSE)
  model <- .io_model(x, data)
  theta <- model$theta
  categorical_only <- ncol(x$means) == 0L
  # Latent class logits are drawn afresh; a profile model's coordinates carry
  # the data's units, so they are moved around the estimate instead.
  draws <- lapply(seq_len(n_points), function(point) {
    noise <- stats::rnorm(length(theta))
    stats::setNames(if (categorical_only) noise else
      theta + 0.5 * noise * pmax(1, abs(theta)), names(theta))
  })
  points <- c(list(theta), draws)
  labels <- c("estimate", sprintf("random_%d", seq_len(n_points)))
  jacobian_at <- function(point) {
    if (!categorical_only) return(model$scores(point) / sqrt(model$n))
    cells <- .io_pattern_scores(model, point)
    cells$scores * cells$probability
  }
  rows <- Map(function(point, label) {
    jacobian <- jacobian_at(point)
    stopifnot("the Jacobian must be finite" = all(is.finite(jacobian)))
    decomposition <- svd(jacobian, nu = 0L, nv = ncol(jacobian))
    # Fewer rows than parameters leaves the missing singular values at zero.
    values <- c(decomposition$d, numeric(max(0L, ncol(jacobian) - length(decomposition$d))))
    null <- values <= tol * max(values)
    loading <- decomposition$v[, null, drop = FALSE]
    involved <- names(theta)[rowSums(abs(loading) > 0.1) > 0L]
    smallest <- sort(values)[seq_len(3L)]
    data.frame(point = label, n_parameters = length(theta),
               rank = sum(!null), deficiency = sum(null), identified = !any(null),
               singular_1 = smallest[[1L]], singular_2 = smallest[[2L]],
               singular_3 = smallest[[3L]], singular_max = max(values),
               null_parameters = paste(involved, collapse = ", "),
               stringsAsFactors = FALSE)
  }, points, labels)
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

#' Expected information of a latent class fit, in closed form
#'
#' `n sum_y pi_y s_y s_y'` over every response pattern `y`, with `s_y` the
#' score of the pattern's log probability.
#'
#' @param model The list of `.io_model()` of an lca() fit.
#' @return A symmetric matrix named by the free coordinates.
#' @noRd
.io_expected_information <- function(model) {
  cells <- .io_pattern_scores(model, model$theta)
  information <- model$n * crossprod(cells$scores * sqrt(cells$probability))
  dimnames(information) <- list(names(model$theta), names(model$theta))
  information
}

#' Jackknife and expected-information inference for a plain fit
#'
#' The table is [parameter_inference()]'s Wald table with the standard
#' errors, tests and intervals replaced. The delete-one jackknife covariance
#' of the natural parameters is `(n - 1) / n` times the cross-product of the
#' deleted estimates around their mean (Efron, 1982). The expected
#' information is inverted in the free coordinates and carried to the natural
#' parameters by the delta method.
#'
#' @param x A fit.
#' @param data The fitting data or `NULL`.
#' @param level Interval level.
#' @param adjust Multiplicity correction of the tests.
#' @param method `"jackknife"` or `"wald"` (with `vcov_type = "expected"`).
#' @return A data frame with the columns of the Wald table.
#' @noRd
.io_parameter_inference <- function(x, data, level, adjust, method) {
  jackknife <- identical(method, "jackknife")
  what <- if (jackknife) "`method = \"jackknife\"`" else "`vcov_type = \"expected\"`"
  .io_require_plain(x, what)
  if (!jackknife && ncol(x$means) > 0L) {
    stop(errorCondition(paste(
      "`vcov_type = \"expected\"` is the closed-form expected information of a",
      "latent class model, summed over its response patterns; a fit with",
      "continuous indicators has none. Use \"observed\", \"robust\" or \"opg\"."),
      class = "latents_unsupported_inference", call = NULL))
  }
  wald <- .latents_inference(x, data = data, level = level, vcov_type = "observed",
                             adjust = "none")
  covariance <- if (jackknife) {
    model <- .io_settled(x, data, what)
    reported <- .multilpa_coefficients(x, "natural")[model$free_natural]
    if (!isTRUE(all.equal(unname(model$natural(model$theta)), unname(reported),
                          tolerance = 1e-6))) {
      stop(errorCondition(paste(
        "`method = \"jackknife\"` cannot map this fit's coordinates back to its",
        "reported parameters; use `method = \"bootstrap\"`."),
        class = "latents_unsupported_inference", call = NULL))
    }
    deleted <- .io_leave_one_out(model)
    .io_warn_unsettled(deleted, what)
    natural <- t(vapply(seq_len(model$n), function(unit) model$natural(deleted[unit, ]),
                        numeric(length(model$free_natural))))
    centred <- sweep(natural, 2L, colMeans(natural), "-")
    (model$n - 1) / model$n * crossprod(centred)
  } else {
    .multilpa_check_regularity(x, "observed", "error")
    model <- .io_model(x, data)
    information <- .io_expected_information(model)
    .inference_positive_definite(information, "min_le_eps_max", paste(
      "The expected information is singular;",
      "get_results(x, \"identification\") reports the rank."))
    jacobian <- .multilpa_inference_jacobian(x)[model$free_natural, model$free, drop = FALSE]
    .inference_delta_covariance(jacobian, chol2inv(chol(information)))
  }
  stopifnot("the replaced errors must match the Wald table's rows" =
              nrow(covariance) == nrow(wald))
  result <- wald[setdiff(names(wald), "p_adjusted")]
  attributes(result) <- attributes(result)[c("names", "row.names", "class")]
  critical <- .inference_critical(level, "upper")
  result$standard_error <- sqrt(pmax(diag(covariance), 0))
  tested <- !is.na(wald$statistic) & is.finite(result$standard_error) &
    result$standard_error > 0
  result$statistic <- ifelse(tested, result$estimate / result$standard_error, NA_real_)
  result$p_value <- 2 * stats::pnorm(-abs(result$statistic))
  bounds <- .multilpa_wald_bounds(
    result$estimate, result$standard_error,
    .multilpa_interval_kind(result$parameter, result$term, .multilpa_continuous_names(x)),
    critical)
  result$conf_low <- bounds$low
  result$conf_high <- bounds$high
  result <- .multilpa_adjust_p(result, adjust)
  dimnames(covariance) <- dimnames(attr(wald, "covariance"))
  attributes(result) <- c(attributes(result), list(
    covariance = covariance, level = level, method = method,
    vcov_type = if (jackknife) "jackknife" else "expected"))
  result
}

#' The catalogue entries of the inference outputs
#'
#' Built when asked for, never by `what = "all"` or `summary()`. Only a plain
#' lpa() or lca() fit has them, so every other fit's catalogue is what it was.
#' @param x A fitted model.
#' @return A named list of catalogue entries, empty for another fit.
#' @noRd
.io_catalogue <- function(x) {
  if (!is.null(.io_plain_reason(x))) return(list())
  list(
    identification = .multilpa_table(
      function(x, data = NULL, n_points = 5L, seed = NULL, tol = 1e-8)
        .io_identification(x, data, n_points, seed, tol),
      c("data", "n_points", "seed", "tol"), in_all = FALSE),
    unit_log_likelihood = .multilpa_table(
      function(x, data = NULL) .io_unit_log_likelihood(x, data), "data", in_all = FALSE),
    influence = .multilpa_table(
      function(x, data = NULL, method = c("one_step", "exact"))
        .io_influence(x, data, method),
      c("data", "method"), in_all = FALSE))
}
