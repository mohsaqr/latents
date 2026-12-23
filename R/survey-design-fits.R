# Sampling designs of the verbs that fit through their own engines:
# mixture_regression(), lta() and fmm() with `strata`, `fpc` and
# `subpopulation`, the arguments of multilpa(), lpa() and lca()
# (R/survey-design.R holds the design and its meat). Each verb fits the model
# without the design -- to the rows of the subpopulation when one is named --
# and the fit then carries the design, which its sandwich reads.

#' Check the design columns of a call
#' @param data The data frame.
#' @param strata,fpc,subpopulation The arguments as given.
#' @return The rows of the subpopulation (`NULL` without one), invisibly
#'   checked; raises `latents_bad_argument`.
#' @noRd
.latents_design_columns <- function(data, strata, fpc, subpopulation) {
  column <- function(value, what) {
    if (is.null(value)) return(invisible(NULL))
    if (!is.character(value) || length(value) != 1L || is.na(value) ||
        !value %in% names(data)) {
      stop(errorCondition(sprintf("`%s` must name one column of `data`.", what),
                          class = "latents_bad_argument", call = NULL))
    }
  }
  column(strata, "strata")
  column(fpc, "fpc")
  if (is.null(subpopulation)) NULL else
    which(.latents_subpopulation_rows(data, subpopulation))
}

#' The covariance type of a call with a sampling design
#' @param vcov_type The caller's `vcov_type`, `NULL` when left out.
#' @param allowed The types the design leaves: `"robust"` and, for a verb
#'   that can skip the covariance, `"none"`.
#' @return `"robust"`, or `"none"`.
#' @noRd
.latents_design_requested_vcov <- function(vcov_type, allowed = "robust") {
  if (is.null(vcov_type)) return("robust")
  if (!is.character(vcov_type) || length(vcov_type) != 1L || !vcov_type %in% allowed) {
    .latents_refuse_design(sprintf(
      "`vcov_type = %s`; use `vcov_type = \"robust\"`",
      paste(deparse(vcov_type), collapse = " ")))
  }
  vcov_type
}

#' Fit a design's model without the design
#'
#' Re-evaluates the verb's call without its design arguments, on the sampled
#' data or, with a subpopulation, on its rows.
#' @param call The verb's matched call.
#' @param caller The frame the verb was called from.
#' @param data The sampled data, evaluated.
#' @param domain The rows of the subpopulation, or `NULL`.
#' @param changes Named arguments to set in the inner call.
#' @return The fit of the inner call.
#' @noRd
.latents_design_inner_fit <- function(call, caller, data, domain, changes = list()) {
  parts <- as.list(call)
  parts[c("strata", "fpc", "subpopulation", "replicate_weights",
          "replicate_scale")] <- NULL
  parts[names(changes)] <- changes
  frame <- new.env(parent = caller)
  frame$.latents_design_data <- if (is.null(domain)) data else data[domain, , drop = FALSE]
  parts$data <- quote(.latents_design_data)
  eval(as.call(parts), frame)
}

#' The arguments of a call that a sampling design refuses
#' @param call The verb's matched call.
#' @param refused Named character vector: argument names and how to name
#'   them in the refusal.
#' @return `NULL`, invisibly; raises `latents_bad_argument` for the first
#'   refused argument given a value other than `NULL`, `FALSE` or `"none"`.
#' @noRd
.latents_design_refuse_arguments <- function(call, refused) {
  given <- Filter(\(name) {
    value <- call[[name]]
    !is.null(value) && !identical(value, FALSE) && !identical(value, "none")
  }, names(refused))
  if (length(given) > 0L) .latents_refuse_design(refused[[given[[1L]]]])
  invisible(NULL)
}

#' mixture_regression() under a sampling design
#'
#' A regression mixture or a growth mixture with normal random effects,
#' without known classes, constraints, order restrictions, training data or
#' a second level: the models whose sandwich sums the scores of the rows or
#' of the `id` groups.
#' @param call,caller The verb's matched call and its caller's frame.
#' @param data The sampled data.
#' @param strata,fpc,subpopulation The design arguments.
#' @param vcov_type The caller's `vcov_type`, `NULL` when left out.
#' @param replicate_weights,replicate_scale The replicate-weight arguments.
#' @return The fit, with `design` and the design-based `inference`: the
#'   sandwich of the design, or the replicate covariance under replicate
#'   weights (`vcov_type` `"replicate"`).
#' @noRd
.mixture_design_fit <- function(call, caller, data, strata, fpc, subpopulation,
                                vcov_type, replicate_weights = NULL,
                                replicate_scale = NULL) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
  replicated <- !is.null(replicate_weights) || !is.null(replicate_scale)
  if (replicated) {
    .latents_check_replicate_call(replicate_weights, replicate_scale, data, strata, fpc,
                                  eval(call$weights, caller))
    if (identical(vcov_type, "none")) {
      stop(errorCondition(paste(
        "`replicate_weights` are given for the covariance of the estimates;",
        "`vcov_type = \"none\"` asks for none. Leave one of them out."),
        class = "latents_bad_argument", call = NULL))
    }
  }
  vcov_type <- .latents_design_requested_vcov(vcov_type, c("robust", "none"))
  .latents_design_refuse_arguments(call, c(
    known_class = "`known_class`", constraints = "`constraints`",
    restrict = "`restrict`", training = "`training`", cluster = "`cluster`",
    cluster_random = "`cluster_random`", random_membership = "`random_membership`",
    dropout = "`dropout`", binary_random = "`binary_random`"))
  fit <- .latents_design_inner_fit(call, caller, data, domain,
                                   list(vcov_type = "none"))
  growth <- identical(class(fit), "latents_growth_mixture")
  if (!growth && !identical(class(fit), "latents_mixture_regression")) {
    .latents_refuse_design(paste(
      "this model (several outcomes, a survival or two-part family, or random",
      "effects of a family other than \"gaussian\")"))
  }
  if (fit$spec$n_group_classes > 1L) {
    .latents_refuse_design(
      "more than one group class (the design is that of `n_group_classes = 1`)")
  }
  spec <- fit$spec
  grouped <- !is.null(spec$group_index)
  fit[["design"]] <- .latents_survey_design(
    data, fit, strata, fpc, subpopulation = subpopulation,
    units = if (grouped) spec$group_index else seq_len(spec$n),
    n_units = if (grouped) spec$n_groups else spec$n,
    rows = (domain %||% seq_len(nrow(data)))[spec$kept_rows],
    id = spec$id, weights = fit$weights)
  fit$call <- call
  if (replicated) {
    # The model is fitted again under every set of replicate weights
    # (R/replicate-weights.R), and their spread is the covariance.
    fit[["design"]] <- .latents_replicate_design(
      fit, replicate_weights, replicate_scale,
      refit = \(column) .latents_replicate_quietly(.latents_design_inner_fit(
        call, caller, data, domain, list(vcov_type = "none", weights = column))),
      estimates = .mixture_replicate_estimates)
    fit$inference <- .mixture_replicate_inference(fit)
    return(fit)
  }
  if (!identical(vcov_type, "none")) {
    fit$inference <- if (growth) .growth_inference(fit, "robust") else
      .mixture_inference(fit, "robust")
  }
  fit
}

#' The estimates of a regression or growth mixture's replicate
#'
#' The packed estimates [coef()] reports, the classes of the replicate
#' matched to the fit's by their posterior memberships of the same units.
#' @param replicate The fit under one set of replicate weights.
#' @param fit The full-sample fit.
#' @return A named numeric vector.
#' @noRd
.mixture_replicate_estimates <- function(replicate, fit) {
  if (inherits(fit, "latents_growth_mixture")) {
    matched <- .growth_match_classes(fit, replicate)
    return(structure(
      .growth_pack(replicate$spec,
                   .growth_permute_params(replicate$spec, replicate$params, matched$order)),
      agreement = .latents_posterior_overlap(
        fit$expectation$posterior, matched$posterior[, matched$order, drop = FALSE])))
  }
  posterior <- function(x) {
    if (identical(x$spec$nesting, "group")) x$expectation$group_tau else x$expectation$tau
  }
  ours <- posterior(fit)
  theirs <- posterior(replicate)
  # The replicate classifies the rows the fit classifies: its data are the
  # fit's, under other weights.
  stopifnot("a replicate classifies the units of the fit" =
              identical(dim(ours), dim(theirs)))
  order <- .multilpa_match_order(t(ours), t(theirs))
  structure(
    .mixture_pack(replicate$spec, .mixture_permute(replicate$spec, replicate$params, order)),
    agreement = .latents_posterior_overlap(ours, theirs[, order, drop = FALSE]))
}

#' The stored inference of a regression or growth mixture with replicate weights
#' @param fit The fit, its design holding the replicates.
#' @return A list as `.mixture_inference()` returns: `theta`, `vcov` (the
#'   replicate covariance), `vcov_type` (`"replicate"`) and `clustered_on`
#'   (`NA`); no information matrix is formed.
#' @noRd
.mixture_replicate_inference <- function(fit) {
  design <- .latents_fit_design(fit)
  theta <- stats::coef(fit)[colnames(design$replicates)]
  list(theta = theta,
       vcov = .latents_replicate_cross(design$replicates, theta, design$replicate_scale),
       vcov_type = "replicate", clustered_on = NA, information = NULL,
       score_norm = NA_real_)
}

#' Refuse the bootstrap of a fit with a sampling design
#' @param x A fit.
#' @return `NULL`, invisibly; raises `latents_bad_argument` for a design fit.
#' @noRd
.latents_refuse_design_bootstrap <- function(x) {
  if (!.latents_has_design(x)) return(invisible(NULL))
  .latents_refuse_design(paste(
    "`method = \"bootstrap\"`, which resamples the units without regard to",
    "their strata; use the Wald sandwich"))
}

#' lta() under a sampling design
#'
#' The transition model of persons classified at each occasion, with one
#' group class: the persons are the sampled units, or their clusters when
#' `cluster` is named (Mplus `TYPE = COMPLEX` with `CLUSTER`).
#' @param call,caller The verb's matched call and its caller's frame.
#' @param data The sampled data.
#' @param strata,fpc,subpopulation The design arguments.
#' @param replicate_weights,replicate_scale The replicate-weight arguments.
#' @return The fit, with `design`.
#' @noRd
.lta_design_fit <- function(call, caller, data, strata, fpc, subpopulation,
                            replicate_weights = NULL, replicate_scale = NULL) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
  replicated <- !is.null(replicate_weights) || !is.null(replicate_scale)
  if (replicated) {
    .latents_check_replicate_call(replicate_weights, replicate_scale, data, strata, fpc,
                                  eval(call$weights, caller))
    .latents_replicate_refuse_arguments(call, caller, c(
      cluster = "`cluster` (the replicate weights carry the clusters)",
      group_covariates = "`group_covariates`", mover_stayer = "`mover_stayer`",
      constraints = "`constraints`"))
  }
  .latents_design_refuse_arguments(call, c(
    random_intercept = "`random_intercept`", random_logits = "`random_logits`",
    known_class = "`known_class`"))
  fit <- .lta_attach_design(.latents_design_inner_fit(call, caller, data, domain), data,
                            strata, fpc, subpopulation, domain,
                            eval(call$cluster, caller))
  fit$call <- call
  if (replicated) {
    # Weights take the general engine (R/lta-engine.R), whose coefficients
    # the replicates are read in.
    stopifnot("a weighted transition fit is a general one" = inherits(fit, "multilpa_lta"))
    # A replicate's profiles are matched to the fit's and its coefficients
    # renamed (.lta_replicate_estimates()), which is defined for means, log
    # variances, category logits and the initial and transition logits: an
    # ordinal location is a contrast with the last profile, and a covariance
    # matrix, a count or a direct effect has its own coordinates.
    kinds <- unique(sub("\\..*$", "", .lta_names(fit)))
    other <- setdiff(kinds, c("mean", "log_variance", "logit", "initial", "transition",
                              "transition2"))
    if (length(other) > 0L || .lta_uses_covariance_chart(fit)) {
      .latents_refuse_replicates(paste(
        "this transition model (`ordinal`, `count` or `censored` indicators,",
        "`direct_effects`, or a covariance matrix other than a diagonal one)"))
    }
    fit[["design"]] <- .latents_replicate_design(
      fit, replicate_weights, replicate_scale,
      refit = \(column) .latents_replicate_quietly(.latents_design_inner_fit(
        call, caller, data, domain, list(weights = column))),
      estimates = .lta_replicate_estimates)
  }
  fit
}

#' Give a transition fit its sampling design
#'
#' @param fit The fit made without the design, from the rows of `domain`.
#' @param data The sampled data, every row.
#' @param strata,fpc,subpopulation The design arguments.
#' @param domain The rows of the subpopulation, or `NULL`.
#' @param cluster_column The fit's `cluster` argument, or `NULL`.
#' @return The fit with `design`; raises `latents_bad_argument` for a
#'   transition model or a number of group classes the design does not take.
#' @noRd
.lta_attach_design <- function(fit, data, strata, fpc, subpopulation, domain,
                               cluster_column = NULL) {
  if (!class(fit)[[1L]] %in% c("multilpa_lta", "multilpa_transitions")) {
    .latents_refuse_design(paste(
      "this transition model (a number of profiles per occasion, or",
      "`time_model = \"continuous\"`)"))
  }
  if (!identical(as.integer(fit$n_group_classes), 1L)) {
    .latents_refuse_design(
      "more than one group class (the design is that of `n_group_classes = 1`)")
  }
  # The sampled units: the clusters of the persons when the robust covariance
  # sums over them, the persons otherwise.
  cluster <- if (inherits(fit, "multilpa_lta")) fit$designs$cluster
  clustered <- !is.null(cluster)
  fit[["design"]] <- .latents_survey_design(
    data, fit, strata, fpc, subpopulation = subpopulation,
    units = if (clustered) cluster$index[fit$group_index] else fit$group_index,
    n_units = if (clustered) cluster$n else fit$n_groups, rows = domain,
    id = if (clustered) cluster_column else fit$id, weights = fit$weights)
  fit
}

#' The coefficients of a transition fit's replicate, in the fit's labels
#'
#' The coefficients [coef()] reports. The replicate's profiles are matched to
#' the fit's on the measurement, as the bootstrap matches them
#' (R/lta-bootstrap.R): a mean, a log variance or a category logit of a
#' profile takes that profile's new name, and the initial and transition
#' logits are renamed and rebased by `.lta_relabel_profiles()`. A chain with
#' perfect measurement has its states for profiles, which no fit reorders.
#' @param replicate The fit under one set of replicate weights.
#' @param fit The full-sample fit, with one group class.
#' @return A named numeric vector.
#' @noRd
.lta_replicate_estimates <- function(replicate, fit) {
  stopifnot("a general transition fit with one group class" =
              inherits(replicate, "multilpa_lta") && inherits(fit, "multilpa_lta") &&
              identical(as.integer(fit$n_group_classes), 1L))
  order <- if (isTRUE(fit$perfect)) seq_len(fit$n_profiles) else
    .multilpa_match_order(.lta_profile_signature(fit, fit),
                          .lta_profile_signature(replicate, fit))
  theirs <- replicate$expectation$subject_posteriors
  structure(.lta_reorder_coefficients(stats::coef(replicate), order),
            agreement = .latents_posterior_overlap(
              fit$expectation$subject_posteriors,
              if (!is.null(theirs) && ncol(theirs) == length(order)) theirs[, order, drop = FALSE]))
}

#' A general transition fit's coefficients with its profiles reordered
#'
#' The coefficients of the same model with the profiles relabelled: the
#' likelihood is unchanged. A mean, a log variance or a category logit of a
#' profile takes that profile's new name; the initial and transition logits
#' are renamed and rebased by `.lta_relabel_profiles()`.
#' @param estimates Named coefficients of a fit with one group class, its
#'   measurement in means, log variances and category logits.
#' @param order Integer permutation: new profile `j` is old profile
#'   `order[j]`.
#' @return The coefficients, named in the new labels.
#' @noRd
.lta_reorder_coefficients <- function(estimates, order) {
  n_profiles <- length(order)
  stopifnot("`order` must permute the profiles" =
              identical(sort(as.integer(order)), seq_len(n_profiles)))
  if (identical(as.integer(order), seq_len(n_profiles))) return(estimates)
  pieces <- .lta_name_pieces(names(estimates))
  kind <- vapply(pieces, `[`, character(1), 1L)
  logit <- kind %in% c("initial", "transition", "transition2")
  measurement <- kind %in% c("mean", "log_variance", "logit")
  stopifnot("every coefficient is one whose profiles can be renamed" =
              all(logit | measurement))
  new_of_old <- match(seq_len(n_profiles), order)
  # kind.block.profile.indicator[.category]; a variance shared by the
  # profiles names no profile in that place.
  renamed <- vapply(pieces[measurement], \(piece) {
    if (length(piece) >= 4L && grepl("^profile_[0-9]+$", piece[[3L]])) {
      piece[[3L]] <- paste0("profile_", new_of_old[[as.integer(sub("^profile_", "", piece[[3L]]))]])
    }
    paste(piece, collapse = ".")
  }, character(1))
  c(stats::setNames(unname(estimates[measurement]), renamed),
    .lta_relabel_profiles(estimates[logit], order))
}

#' The replicate inference of a transition fit
#' @param fit A general transition fit with replicate estimates.
#' @param theta Its estimates in the engine's coordinates, named.
#' @param identified Which of them the likelihood identifies.
#' @return A list as `.lta_inference()` returns, `vcov` the replicate
#'   covariance of the identified coefficients (the others `NA`),
#'   `vcov_type` `"replicate"`; no information or scores are formed.
#' @noRd
.lta_replicate_inference <- function(fit, theta, identified) {
  design <- .latents_fit_design(fit)
  point <- stats::coef(fit)
  stopifnot("the replicates are those of the fit's coefficients" =
              setequal(names(point), colnames(design$replicates)) &&
              identical(names(point), names(theta)))
  covariance <- .latents_replicate_cross(design$replicates[, names(point), drop = FALSE],
                                         point, design$replicate_scale)
  covariance[!identified, ] <- NA_real_
  covariance[, !identified] <- NA_real_
  list(theta = theta, vcov = covariance,
       information = matrix(NA_real_, length(theta), length(theta),
                            dimnames = dimnames(covariance)),
       group_scores = NULL, gradient = NULL, vcov_type = "replicate",
       identified = stats::setNames(identified, names(theta)))
}

#' The design-based sandwich of a transition fit
#' @param fit A transition fit with a sampling design.
#' @param inverse The inverse information.
#' @param scores The unit scores: one row per person, or per cluster.
#' @param cluster The fit's cluster design when the rows are clusters.
#' @return The sandwich.
#' @noRd
.lta_design_sandwich <- function(fit, inverse, scores, cluster = NULL) {
  positive <- .latents_design_units(fit)
  scored <- if (is.null(cluster)) positive else
    seq_len(cluster$n) %in% cluster$index[positive]
  .latents_design_sandwich(.latents_fit_design(fit), inverse,
                           scores[scored, , drop = FALSE], scored = scored)
}

#' fmm() under a sampling design
#'
#' A factor mixture of rows: continuous indicators (with `weights`),
#' categorical, ordinal or count indicators, or covariates of the profiles
#' and the factors. The rows are the sampled units.
#' @param call,caller The verb's matched call and its caller's frame.
#' @param data The sampled data.
#' @param strata,fpc,subpopulation The design arguments.
#' @param replicate_weights,replicate_scale The replicate-weight arguments:
#'   for continuous indicators, the factor mixture that takes `weights`.
#' @return The fit, with its design.
#' @noRd
.fmm_design_fit <- function(call, caller, data, strata, fpc, subpopulation,
                            replicate_weights = NULL, replicate_scale = NULL) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
  replicated <- !is.null(replicate_weights) || !is.null(replicate_scale)
  if (replicated) {
    .latents_check_replicate_call(replicate_weights, replicate_scale, data, strata, fpc,
                                  eval(call$weights, caller))
  }
  .latents_design_refuse_arguments(call, c(
    cluster = "`cluster` (a two-level factor mixture)"))
  fit <- .latents_design_inner_fit(call, caller, data, domain)
  n_rows <- if (is.null(domain)) nrow(data) else length(domain)
  design <- .latents_survey_design(
    data, fit, strata, fpc, subpopulation = subpopulation, units = seq_len(n_rows),
    n_units = n_rows, rows = domain, id = NULL,
    weights = if (inherits(fit, "multilpa")) fit$weights)
  # A categorical factor mixture's `design` is its response patterns.
  slot <- if (inherits(fit, "latents_fmm_categorical")) "survey_design" else "design"
  fit[[slot]] <- design
  fit$call <- call
  if (replicated) {
    # Replicate weights are sampling weights, which the factor mixture of
    # continuous indicators takes (a profile model with a factor structure).
    if (!inherits(fit, "multilpa")) {
      .latents_refuse_replicates(paste(
        "this factor mixture (`categorical`, `ordinal` or `count` indicators,",
        "or covariates), which takes no sampling `weights`"))
    }
    fit[["design"]] <- .latents_replicate_design(
      fit, replicate_weights, replicate_scale,
      # A replicate gives its estimates; the rotation is the full sample's.
      refit = \(column) .latents_replicate_quietly(.latents_design_inner_fit(
        call, caller, data, domain, list(weights = column, rotation = "none"))))
  }
  fit
}

#' A regression mixture's replicate start: EM from the full-sample estimates
#' @param spec The replicate's specification (its units of positive weight).
#' @param max_iter,tol The EM controls of the fit.
#' @return One start's result as `.mixture_run_starts()` gives them, or
#'   `NULL`: outside a replicate's fit, for a model with order restrictions,
#'   and for a specification whose parameters are not the fit's.
#' @noRd
.mixture_replicate_start <- function(spec, max_iter, tol) {
  # A discrete-time survival mixture is this model of its person-period rows.
  fit <- .latents_replicate_warm(c("latents_mixture_regression",
                                   "latents_discrete_survival"))
  if (is.null(fit) || !is.null(spec$restrictions) || is.null(fit$params)) return(NULL)
  same <- tryCatch(identical(names(.mixture_pack(spec, fit$params)),
                             names(.mixture_pack(fit$spec, fit$params))),
                   error = \(condition) FALSE)
  if (!same) return(NULL)
  result <- .mixture_em(spec, fit$params, max_iter, tol)
  result$stage <- "completed"
  result$kind <- "residuals"
  result$from_estimates <- TRUE
  .latents_replicate_taken()
  result
}

#' A growth mixture's replicate start: the full-sample estimates
#' @param spec The replicate's specification, in the data's units.
#' @param standard Its standard coordinates (`.growth_standardize()`).
#' @return The fit's parameters in the replicate's standard coordinates, or
#'   `NULL`: outside a replicate's fit, and for a specification whose
#'   parameters are not the fit's.
#' @noRd
.growth_replicate_start <- function(spec, standard) {
  fit <- .latents_replicate_warm("latents_growth_mixture")
  if (is.null(fit) || is.null(fit$params)) return(NULL)
  start <- tryCatch({
    stopifnot(identical(names(.growth_pack(spec, fit$params)),
                        names(.growth_pack(fit$spec, fit$params))))
    .growth_standardize_params(fit$params, standard, spec)
  }, error = \(condition) NULL)
  if (!is.null(start)) .latents_replicate_taken()
  start
}

#' A transition model's replicate start: the full-sample estimates
#'
#' The fit's parameters are moved to the replicate's coordinates (its own
#' centres of the indicators, its own chart of the covariates) and placed in
#' the form of one of its starts.
#' @param fresh A function of a start index giving one of the replicate's
#'   own starts, the form a start has.
#' @param centers The replicate's centres of the continuous indicators.
#' @param chart The replicate's chart of the designs.
#' @return The start, or `NULL`: outside a replicate's fit, and where the
#'   fit's parameters do not have the form of the replicate's starts.
#' @noRd
.lta_replicate_start <- function(fresh, centers, chart) {
  fit <- .latents_replicate_warm("multilpa_lta")
  if (is.null(fit)) return(NULL)
  start <- tryCatch({
    parameters <- .lta_parameters(fit)
    if (length(fit$continuous) > 0L) {
      parameters$measurement <- lapply(parameters$measurement, \(block) {
        block$means <- sweep(block$means, 2L, fit$centers - centers, "+")
        block
      })
    }
    .latents_fill_start(fresh(1L), .lta_map_coefficients(parameters, chart, "to_chart"))
  }, error = \(condition) NULL)
  if (!is.null(start)) .latents_replicate_taken()
  start
}

#' Values placed in the form of a start
#' @param template A start: a numeric array, or a list of them (nested).
#' @param values The same structure holding the values to start from; it may
#'   hold more.
#' @return `template` with every number taken from `values`; an error when a
#'   part is absent from `values` or has another size.
#' @noRd
.latents_fill_start <- function(template, values) {
  if (is.null(template)) return(NULL)
  if (is.list(template)) {
    keys <- if (is.null(names(template))) seq_along(template) else names(template)
    stopifnot("a start and the estimates have the same parts" =
                is.list(values) && (is.character(keys) || length(values) == length(template)))
    filled <- lapply(keys, \(key) {
      stopifnot("the estimates hold every part of a start" =
                  is.null(template[[key]]) || !is.null(values[[key]]))
      .latents_fill_start(template[[key]], values[[key]])
    })
    attributes(filled) <- attributes(template)
    return(filled)
  }
  if (!is.numeric(template)) return(template)
  stopifnot("a start and the estimates have the same sizes" =
              is.numeric(values) && length(values) == length(template) &&
              identical(as.integer(dim(values) %||% length(values)),
                        as.integer(dim(template) %||% length(template))),
            "the estimates to start from are finite" = all(is.finite(values)))
  template[] <- values
  template
}
