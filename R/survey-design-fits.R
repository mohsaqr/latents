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
  parts[c("strata", "fpc", "subpopulation")] <- NULL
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
#' @return The fit, with `design` and the design-based `inference`.
#' @noRd
.mixture_design_fit <- function(call, caller, data, strata, fpc, subpopulation,
                                vcov_type) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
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
  if (!identical(vcov_type, "none")) {
    fit$inference <- if (growth) .growth_inference(fit, "robust") else
      .mixture_inference(fit, "robust")
  }
  fit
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
#' @return The fit, with `design`.
#' @noRd
.lta_design_fit <- function(call, caller, data, strata, fpc, subpopulation) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
  .latents_design_refuse_arguments(call, c(
    random_intercept = "`random_intercept`", random_logits = "`random_logits`",
    known_class = "`known_class`"))
  fit <- .latents_design_inner_fit(call, caller, data, domain)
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
    id = if (clustered) eval(call$cluster, caller) else fit$id, weights = fit$weights)
  fit$call <- call
  fit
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
#' @return The fit, with its design.
#' @noRd
.fmm_design_fit <- function(call, caller, data, strata, fpc, subpopulation) {
  domain <- .latents_design_columns(data, strata, fpc, subpopulation)
  .latents_design_refuse_arguments(call, c(
    cluster = "`cluster` (a two-level factor mixture)", rotation = "`rotation`"))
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
  fit
}
