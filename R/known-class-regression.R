# Known classes in mixture_regression(): an observed grouping of the persons
# (gender, cohort, treatment arm) beside the latent trajectory classes, Mplus's
# KNOWNCLASS for growth mixtures (User's Guide example 8.8).
#
# The persons are the units (`id`, `class_level = "group"`). Each person has
# a known class h and a latent class k, and the likelihood is
#
#   L = prod_i P(h_i) sum_k P(k | h_i, w_i) f(y_i | k, h_i),
#
# with P(h) the observed proportions, whose multinomial term Mplus includes in
# its log likelihood and whose H - 1 logits it counts, as does
# .latents_known_log_likelihood(). The invariance levels say what the known
# classes share:
#
#   "full"         everything: the plain fit, plus the multinomial term;
#   "measurement"  everything but the class shares: P(k | h) free in every
#                  known class (Mplus `c ON cg`), the trajectories shared;
#   "variances"    the variances, random-effect covariances and `common`
#                  coefficients: the class shares and the class-specific
#                  coefficients of `formula` are free in every known class
#                  (Mplus example 8.8, growth-factor means per known and
#                  latent class);
#   "none"         nothing: a separate mixture in every known class.
#
# "measurement" and "variances" are mixtures of the existing engine with a
# reparameterised design, not a parallel estimator. A person of known class h
# has membership logits a_k + d_hk + w'g_k (the known class's indicator
# columns join the membership design after its intercept) and, under
# "variances", class-specific design x * 1[h_i = h] for every h (the design
# crossed with the known classes), so class k of known class h has its own
# coefficients while the random effects, residual variances and `common`
# coefficients are shared. The likelihood, scores and information of the
# engine are those of this model, so its estimates and standard errors are
# the known-class model's.
#
# The fit is a `latents_known_mixture`: the estimating fit (`estimation`) and
# one ordinary fit per known class (`views`) evaluated at the joint
# estimates, whose parameters are linear in the joint ones. A view's
# covariance of the estimates is the joint covariance carried by that linear
# map, so every table the view reads (trajectories with their bands
# included) has the joint model's standard errors.

#' The invariance levels of a known-class mixture regression
#' @return A character vector, the default first, then from the most
#'   restricted to the most general.
#' @noRd
.mixture_known_levels <- function() c("measurement", "full", "variances", "none")

#' The class-specific design names crossed with known class `h`
#' @param h The known class's number.
#' @param columns The class-specific design's column names.
#' @return A character vector.
#' @noRd
.mixture_known_terms <- function(h, columns) sprintf(".known_%d:%s", h, columns)

#' Validate `known_class` for mixture_regression() and index the known classes
#'
#' @param data The caller's data.
#' @param known_class The known-class column.
#' @param invariance The matched invariance level.
#' @param model The fit's settings that decide whether known classes apply:
#'   `id`, `class_level`, `cluster`, `n_group_classes`, `weights`,
#'   `residual_correlation`, `group_membership`, `family` and `formulas` (the
#'   model's formulas, whose variables the column must not be).
#' @return The known classes, as `.latents_known_classes()` returns them,
#'   with `invariance`; raises `latents_bad_argument` or `latents_bad_data`.
#' @noRd
.mixture_known_check <- function(data, known_class, invariance, model) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (is.null(model$id) || !identical(model$class_level, "group")) {
    refuse(paste(
      "`known_class` is an observed class of the persons, so it needs the",
      "persons as the classified units: give `id` and `class_level = \"group\"`."))
  }
  unsupported <- c(
    "`cluster`" = !is.null(model$cluster),
    "`n_group_classes` above 1" = model$n_group_classes > 1L,
    "`weights`" = !is.null(model$weights),
    "`residual_correlation`" = !identical(model$residual_correlation, "none"),
    "`group_membership`" = length(all.vars(model$group_membership)) > 0L)
  if (any(unsupported)) {
    refuse(sprintf("`known_class` is not combined with %s.",
                   paste(names(unsupported)[unsupported], collapse = ", ")))
  }
  if (identical(invariance, "variances") && identical(model$family, "ordinal")) {
    refuse(paste(
      "An ordinal outcome's class levels are its thresholds, which",
      "`invariance = \"variances\"` does not cross with the known classes; use",
      "\"measurement\" or \"none\"."))
  }
  known <- .latents_known_classes(data, character(), known_class)
  used <- unique(c(model$id, unlist(lapply(model$formulas, all.vars))))
  if (known_class %in% used) {
    stop(errorCondition(sprintf(paste(
      "`known_class` (`%s`) is also a variable of the model or its `id`; a",
      "column is one or the other. The known classes already set the class",
      "shares (and, under \"variances\", the trajectories)."), known_class),
      class = "latents_bad_data", call = NULL))
  }
  persons <- data[[model$id]]
  first <- !duplicated(persons)
  per_person <- known$index[first][match(persons, persons[first])]
  varying <- per_person != known$index
  if (any(varying)) {
    stop(errorCondition(sprintf(paste(
      "`known_class` column `%s` varies within %d persons of `%s` (for example",
      "%s); a person's known class must be the same on every row."), known_class,
      length(unique(persons[varying])), model$id,
      format(utils::head(unique(persons[varying]), 1L))),
      class = "latents_bad_data", call = NULL))
  }
  known$invariance <- invariance
  known
}

#' Index the known class of every fitted person and cross the design
#'
#' Called once the specification is built, so the persons are those the fit
#' keeps (after `missing = "omit"`).
#' @param known The known classes from `.mixture_known_check()`, or `NULL`.
#' @param spec The model specification (data units, uncrossed).
#' @return `NULL` when `known` is, otherwise `known` with `unit_index` (one
#'   known class per person), `row_index`, `counts`, `proportions`, the
#'   uncrossed `base_spec` and the estimating `spec`.
#' @noRd
.mixture_known_attach <- function(known, spec) {
  if (is.null(known)) return(NULL)
  rows <- known$index[spec$kept_rows]
  first <- match(seq_len(spec$n_groups), spec$group_index)
  units <- rows[first]
  counts <- tabulate(units, length(known$levels))
  short <- counts <= spec$n_classes
  if (any(short)) {
    stop(errorCondition(sprintf(paste(
      "Known class %s of `%s` has %s fitted %s, too few for %d latent classes;",
      "a known class needs more persons than classes. Merge it with another,",
      "or fit fewer classes."), paste(sprintf("`%s`", known$levels[short]), collapse = ", "),
      known$variable, paste(counts[short], collapse = ", "),
      if (sum(counts[short]) == 1L) "person" else "persons", spec$n_classes),
      class = "latents_bad_data", call = NULL))
  }
  known$unit_index <- units
  known$row_index <- rows
  known$unit_values <- known$values[spec$kept_rows][first]
  known$counts <- stats::setNames(counts, known$levels)
  known$proportions <- stats::setNames(counts / sum(counts), known$levels)
  known$base_spec <- spec
  known$spec <- .mixture_known_cross(spec, known)
  known
}

#' The estimating specification: the known classes in the membership design
#' and, under `"variances"`, crossed with the class-specific design
#'
#' The known class's indicators (all but the first known class) follow the
#' membership intercept, so the membership logits of a person of known class
#' `h` are those of known class 1 shifted by `h`'s column: Mplus's `c ON cg`.
#' The class-specific design `x` becomes `[x * 1(h = 1), ..., x * 1(h = H)]`.
#' The uncrossed design is kept as `known_seed_x` for the starts, which
#' cluster persons by their own trajectories (`.mixture_informed_features()`,
#' `.growth_trajectory_seed()`), and the indicator columns as
#' `known_columns`, which the starts leave out of their covariates.
#' @param spec The uncrossed specification.
#' @param known The known classes, with `unit_index` and `row_index`.
#' @return The estimating specification.
#' @noRd
.mixture_known_cross <- function(spec, known) {
  if (identical(known$invariance, "full")) return(spec)
  n_known <- length(known$levels)
  columns <- sprintf(".known_%d", seq_len(n_known)[-1L])
  indicators <- matrix(as.numeric(outer(known$unit_index, seq_len(n_known)[-1L], `==`)),
                       spec$n_groups, n_known - 1L, dimnames = list(NULL, columns))
  w <- spec$w
  intercept <- colnames(w) == "(Intercept)"
  stopifnot("the membership design has its intercept first" = isTRUE(intercept[[1L]]))
  spec$w <- cbind(w[, intercept, drop = FALSE], indicators, w[, !intercept, drop = FALSE])
  spec$intercept_only <- FALSE
  spec$known_columns <- columns
  if (identical(known$invariance, "variances")) {
    x <- spec$x
    crossed <- lapply(seq_len(n_known), function(h) {
      block <- x * as.numeric(known$row_index == h)
      colnames(block) <- .mixture_known_terms(h, colnames(x))
      block
    })
    spec$x <- do.call(cbind, crossed)
    spec$known_seed_x <- x
  }
  spec
}

#' Restrict a specification to some of its units
#'
#' The units are the `id` groups when there are groups, otherwise the rows.
#' Every per-row and per-unit field is subset; the sampling weights, when
#' there are any, follow their units.
#' @param spec A regression or growth specification.
#' @param used One logical per unit.
#' @return The specification of those units.
#' @noRd
.mixture_unit_subset <- function(spec, used) {
  grouped <- !is.null(spec$group_index)
  rows <- if (grouped) used[spec$group_index] else used
  stopifnot("one flag per unit" = length(used) == (if (grouped) spec$n_groups else spec$n),
            "some unit is kept" = any(used))
  out <- spec
  row_vectors <- c("y", "trials", "log_normalizer", "offset", "row_weights",
                   "kept_rows", "residual_times", "occasion_index")
  invisible(lapply(intersect(row_vectors, names(out)), function(name) {
    out[[name]] <<- out[[name]][rows]
  }))
  row_matrices <- c("x", "z", "random_design", "model_data", "inflation_x",
                    "known_seed_x")
  invisible(lapply(intersect(row_matrices, names(out)), function(name) {
    out[[name]] <<- out[[name]][rows, , drop = FALSE]
  }))
  # Membership designs are per group under `class_level = "group"`, per row
  # otherwise; the second level's design is always per group.
  out$w <- if (identical(spec$nesting, "group")) spec$w[used, , drop = FALSE] else
    spec$w[rows, , drop = FALSE]
  if (grouped) {
    out$v <- spec$v[used, , drop = FALSE]
    out$group_levels <- spec$group_levels[used]
    out$group_index <- match(spec$group_index[rows], which(used))
    out$n_groups <- sum(used)
  }
  if (!is.null(spec$sampling_weights)) out$sampling_weights <- spec$sampling_weights[used]
  out$n <- sum(rows)
  out
}

#' The parameters of known class `h`, in the uncrossed model
#' @param params The joint estimates.
#' @param known The known classes.
#' @param h The known class's number.
#' @return A parameter list for the uncrossed specification.
#' @noRd
.mixture_known_view_params <- function(params, known, h) {
  if (identical(known$invariance, "full")) return(params)
  base <- known$base_spec
  joint <- known$spec
  out <- params
  if (identical(known$invariance, "variances")) {
    columns <- colnames(base$x)
    rows <- match(.mixture_coefficient_rows(joint, .mixture_known_terms(h, columns)),
                  .mixture_coefficient_rows(joint, colnames(joint$x)))
    stopifnot("every coefficient of the known class is estimated" = !anyNA(rows))
    out$beta <- params$beta[rows, , drop = FALSE]
    rownames(out$beta) <- if (!is.null(rownames(params$beta)))
      .mixture_coefficient_rows(base, columns)
  }
  # The membership logits: known class 1's, shifted by known class h's column.
  n_known <- length(known$levels)
  gamma <- params$gamma
  out$gamma <- gamma[-(1L + seq_len(n_known - 1L)), , drop = FALSE]
  if (h > 1L) out$gamma[1L, ] <- out$gamma[1L, ] + gamma[h, ]
  out
}

#' The linear map from the joint estimates to one known class's view
#'
#' Every coordinate of a view is a joint coordinate of the same name, except
#' under `"variances"` a class-specific coefficient, which is its crossed
#' coefficient, and a membership intercept of known class `h > 1`, which adds
#' the known class's column. The map is checked on the estimates themselves.
#' @param view_theta,joint_theta The packed estimates of the view and of the
#'   joint fit.
#' @param known The known classes.
#' @param h The known class's number.
#' @return A matrix, view coordinates by joint coordinates.
#' @noRd
.mixture_known_jacobian <- function(view_theta, joint_theta, known, h) {
  target <- names(view_theta)
  classes <- paste0("class_", seq_len(known$base_spec$n_classes))
  if (identical(known$invariance, "variances")) {
    columns <- colnames(known$base_spec$x)
    view_rows <- .mixture_coefficient_rows(known$base_spec, columns)
    joint_rows <- .mixture_coefficient_rows(known$spec, .mixture_known_terms(h, columns))
    from <- paste0("coefficient.", rep(classes, each = length(view_rows)), ".",
                   rep(view_rows, length(classes)))
    to <- paste0("coefficient.", rep(classes, each = length(joint_rows)), ".",
                 rep(joint_rows, length(classes)))
    at <- match(from, target)
    target[at[!is.na(at)]] <- to[!is.na(at)]
  }
  columns <- match(target, names(joint_theta))
  stopifnot("every view coordinate has its joint coordinate" = !anyNA(columns))
  jacobian <- matrix(0, length(view_theta), length(joint_theta),
                     dimnames = list(names(view_theta), names(joint_theta)))
  jacobian[cbind(seq_along(target), columns)] <- 1
  if (!identical(known$invariance, "full") && h > 1L) {
    intercepts <- match(paste0("membership.", classes[-1L], ".(Intercept)"),
                        names(view_theta))
    shifts <- match(paste0("membership.", classes[-1L], ".", known$spec$known_columns[h - 1L]),
                    names(joint_theta))
    stopifnot("the membership intercepts and shifts are estimated" =
                !anyNA(intercepts) && !anyNA(shifts))
    jacobian[cbind(intercepts, shifts)] <- 1
  }
  mapped <- drop(jacobian %*% joint_theta)
  stopifnot("the view's estimates are the mapped joint estimates" =
              all(abs(mapped - view_theta) <= 1e-8 * (1 + abs(view_theta))))
  jacobian
}

#' A view's covariance of the estimates, carried from the joint fit
#'
#' A joint coordinate without a variance (held on its bound) leaves the view
#' coordinates that depend on it without one too.
#' @param jacobian From `.mixture_known_jacobian()`.
#' @param inference The joint inference: `theta`, `vcov`, `vcov_type`.
#' @param view_theta The view's packed estimates.
#' @return An inference list for the view.
#' @noRd
.mixture_known_carry <- function(jacobian, inference, view_theta) {
  vcov <- inference$vcov[colnames(jacobian), colnames(jacobian), drop = FALSE]
  unknown <- is.na(diag(vcov))
  vcov[is.na(vcov)] <- 0
  carried <- jacobian %*% vcov %*% t(jacobian)
  lost <- rowSums(jacobian[, unknown, drop = FALSE] != 0) > 0
  carried[lost, ] <- NA_real_
  carried[, lost] <- NA_real_
  carried <- (carried + t(carried)) / 2
  dimnames(carried) <- list(names(view_theta), names(view_theta))
  list(theta = view_theta, vcov = carried, vcov_type = inference$vcov_type)
}

#' One known class's view of the joint fit
#'
#' An ordinary fit of the uncrossed model on the persons of known class `h`,
#' at the joint estimates: its tables, trajectories and plots are those of
#' the known class.
#' @param joint The estimating fit (data units).
#' @param known The known classes.
#' @param h The known class's number.
#' @return A `latents_growth_mixture` or `latents_mixture_regression` fit,
#'   with `known_jacobian`.
#' @noRd
.mixture_known_view <- function(joint, known, h) {
  growth <- inherits(joint, "latents_growth_mixture")
  spec <- .mixture_unit_subset(known$base_spec, known$unit_index == h)
  params <- .mixture_known_view_params(joint$params, known, h)
  view <- joint
  view[c("standard", "inference")] <- list(NULL)
  view$spec <- spec
  view$params <- params
  if (growth) {
    view$stats <- .growth_statistics(spec)
    view$expectation <- .growth_expectation(spec, view$stats, params)
    view$log_likelihood <- view$expectation$log_likelihood
    view$n_parameters <- .growth_count_parameters(spec)
    theta <- .growth_pack(spec, params)
    joint_theta <- .growth_pack(joint$spec, joint$params)
  } else {
    view$expectation <- .mixture_expectation(spec, params, weighted = FALSE)
    view$log_likelihood <- .mixture_expectation(spec, params)$log_likelihood
    view$n_parameters <- .mixture_count_parameters(spec)
    theta <- .mixture_pack(spec, params)
    joint_theta <- .mixture_pack(joint$spec, joint$params)
  }
  view$known_jacobian <- .mixture_known_jacobian(theta, joint_theta, known, h)
  view
}

#' The views with the joint covariance of a given type
#' @param x A `latents_known_mixture` fit.
#' @param vcov_type `NULL` (the stored type) or a type.
#' @return The views, each with its `inference`.
#' @noRd
.mixture_known_inferred_views <- function(x, vcov_type = NULL) {
  if (identical(x$invariance, "none")) return(x$views)
  joint <- x$estimation[[1L]]
  inference <- if (inherits(joint, "latents_growth_mixture")) {
    .growth_resolve_inference(joint, vcov_type)
  } else .mixture_resolve_inference(joint, vcov_type)
  lapply(x$views, function(view) {
    if (!is.null(view$inference) && identical(view$inference$vcov_type, inference$vcov_type)) {
      return(view)
    }
    theta <- if (inherits(view, "latents_growth_mixture")) .growth_pack(view$spec, view$params) else
      .mixture_pack(view$spec, view$params)
    view$inference <- .mixture_known_carry(view$known_jacobian, inference, theta)
    view
  })
}

#' Assemble a known-class mixture regression from its estimating fit
#'
#' @param fit The estimating fit (data units), or `NULL` with `separate`.
#' @param known The known classes from `.mixture_known_attach()`, or `NULL`
#'   (then `fit` is returned unchanged).
#' @param call The caller's call.
#' @return A `latents_known_mixture` fit.
#' @noRd
.mixture_known_wrap <- function(fit, known, call) {
  if (is.null(known)) return(fit)
  views <- stats::setNames(lapply(seq_along(known$levels), function(h) {
    .mixture_known_view(fit, known, h)
  }), known$levels)
  parts <- sum(vapply(views, `[[`, numeric(1), "log_likelihood"))
  stopifnot("the views reproduce the joint log likelihood" =
              abs(parts - fit$log_likelihood) <= 1e-6 * (1 + abs(fit$log_likelihood)))
  # The starts' log likelihoods include the known classes' own term, as the
  # fit's does.
  starts <- fit$starts
  starts$log_likelihood <- starts$log_likelihood + .latents_known_log_likelihood(known$counts)
  object <- .mixture_known_object(
    views, known, fit$log_likelihood, fit$n_parameters, list(fit), starts,
    fit$converged, fit$iterations, fit$n_best_replicated, call)
  if (!is.null(fit$inference)) {
    object$views <- .mixture_known_inferred_views(object)
  }
  object
}

#' `invariance = "none"`: a separate mixture regression in every known class
#'
#' @param call The caller's call; it is refitted on each known class's rows
#'   without `known_class`.
#' @param envir The caller's frame, where the call's arguments are evaluated.
#' @param data The caller's data.
#' @param known The known classes from `.mixture_known_check()`.
#' @return A `latents_known_mixture` fit.
#' @noRd
.mixture_known_separate <- function(call, envir, data, known) {
  call[[1L]] <- mixture_regression
  call[c("known_class", "invariance")] <- NULL
  call$data <- quote(.latents_known_rows)
  fits <- stats::setNames(lapply(seq_along(known$levels), function(h) {
    eval(call, list(.latents_known_rows = data[known$index == h, , drop = FALSE]), envir)
  }), known$levels)
  counts <- vapply(fits, function(fit) as.integer(fit$spec$n_groups), integer(1))
  short <- counts <= vapply(fits, function(fit) fit$spec$n_classes, integer(1))
  if (any(short)) {
    stop(errorCondition(sprintf(paste(
      "Known class %s of `%s` has too few fitted persons for its latent classes;",
      "a known class needs more persons than classes."),
      paste(sprintf("`%s`", known$levels[short]), collapse = ", "), known$variable),
      class = "latents_bad_data", call = NULL))
  }
  known$counts <- stats::setNames(counts, known$levels)
  known$proportions <- known$counts / sum(counts)
  known$unit_index <- rep(seq_along(known$levels), counts)
  starts <- do.call(rbind, lapply(seq_along(fits), function(h) {
    cbind(data.frame(known_class = known$levels[[h]], stringsAsFactors = FALSE),
          fits[[h]]$starts)
  }))
  .mixture_known_object(
    fits, known, sum(vapply(fits, `[[`, numeric(1), "log_likelihood")),
    sum(vapply(fits, `[[`, numeric(1), "n_parameters")), fits, starts,
    all(vapply(fits, function(fit) isTRUE(fit$converged), logical(1))),
    sum(vapply(fits, function(fit) as.numeric(fit$iterations), numeric(1))),
    min(vapply(fits, function(fit) as.numeric(fit$n_best_replicated), numeric(1))), call)
}

#' The fields of every known-class mixture regression
#' @param views One fit per known class.
#' @param known The known classes.
#' @param log_likelihood,n_parameters The model's, without the known classes'
#'   own term and logits.
#' @param estimation The estimating fit or fits.
#' @param starts,converged,iterations,n_best_replicated The search record.
#' @param call The caller's call.
#' @return A `latents_known_mixture` object.
#' @noRd
.mixture_known_object <- function(views, known, log_likelihood, n_parameters, estimation,
                                  starts, converged, iterations, n_best_replicated, call) {
  known_log_likelihood <- .latents_known_log_likelihood(known$counts)
  first <- views[[1L]]
  structure(list(
    views = views, estimation = estimation,
    known_class = known[c("variable", "levels", "counts", "proportions", "unit_index")],
    invariance = known$invariance, growth = inherits(first, "latents_growth_mixture"),
    n_classes = first$spec$n_classes, id = first$spec$id, family = first$spec$family,
    log_likelihood = log_likelihood + known_log_likelihood,
    known_log_likelihood = known_log_likelihood,
    n_parameters = as.integer(n_parameters + length(known$levels) - 1L),
    n_persons = as.integer(sum(known$counts)),
    n_observations = as.integer(sum(vapply(views, function(view) view$spec$n, numeric(1)))),
    starts = starts, converged = isTRUE(converged), iterations = iterations,
    n_best_replicated = as.integer(n_best_replicated), call = call),
    class = "latents_known_mixture")
}
