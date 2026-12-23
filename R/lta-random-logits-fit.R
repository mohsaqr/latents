# Entry, search and assembly of a transition model with random logits of
# clusters (`lta(cluster = , random_logits = )`, engine R/lta-random-logits.R).

#' The kinds of random coefficient a call asks for
#' @param random_logits The caller's value.
#' @return The kinds, `"initial"` first. Raises `latents_bad_argument`.
#' @noRd
.lrl_kinds <- function(random_logits) {
  known <- c("initial", "transition", "destination")
  if (!is.character(random_logits) || length(random_logits) == 0L ||
      anyNA(random_logits) || anyDuplicated(random_logits) ||
      !all(random_logits %in% known) ||
      all(c("transition", "destination") %in% random_logits)) {
    stop(errorCondition(paste(
      "`random_logits` names the logits the clusters move by a normal random",
      "effect: \"initial\", and one of \"transition\" (a loading per move) and",
      "\"destination\" (a loading per destination, the same from every",
      "origin); one or two of them."),
      class = "latents_bad_argument", call = NULL))
  }
  known[known %in% random_logits]
}

#' Refuse options a transition model with random logits does not take
#' @param unsupported Named logical: which such options the call uses.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.lrl_check_options <- function(unsupported) {
  if (!any(unsupported)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`random_logits` fits one group class with homogeneous first-order",
    "transitions and invariant measurement of categorical and continuous",
    "indicators, with `initial_covariates`, `transition_covariates` and",
    "\"destination\" rows of `constraints`; it does not combine with %s."),
    paste(names(unsupported)[unsupported], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Prepare a transition model with random logits
#'
#' The model without random effects is prepared by the general engine, which
#' checks the data and the designs; the clusters are checked here. Both
#' searches run when the plan does.
#' @param base_arguments The arguments of `.lta_setup_general()` for the
#'   model without random effects.
#' @param data,id,cluster The data and the names of the person and cluster
#'   columns.
#' @param random_logits The caller's kinds.
#' @param tol,max_iter,n_starts,seed,select_start The search's settings.
#' @param call The fitting call.
#' @return A start plan of one task, as `.lta_run_plan()` takes.
#' @noRd
.lrl_setup <- function(base_arguments, data, id, cluster, random_logits, tol, max_iter,
                       n_starts, seed, select_start, call) {
  kinds <- .lrl_kinds(random_logits)
  if (is.null(cluster)) {
    stop(errorCondition(paste(
      "`random_logits` are random effects of clusters of units: name the",
      "cluster column in `cluster`."), class = "latents_bad_argument", call = NULL))
  }
  if (base_arguments$n_profiles < 2L) {
    stop(errorCondition(
      "`n_profiles` must be at least two; a single profile has nothing to move between.",
      class = "latents_bad_transition", call = NULL))
  }
  base_plan <- do.call(.lta_setup_general, base_arguments, quote = TRUE)
  groups <- .multilpa_prepare_groups(data[[id]])
  clusters <- .lta_clusters(data, cluster, groups)
  effects <- .lrl_effects(kinds, as.integer(base_arguments$n_profiles))
  if (all(clusters$sizes < 2L)) {
    stop(errorCondition(paste(
      "Every cluster holds one unit, so a random effect of the clusters is not",
      "told from the units' own variation."),
      class = "latents_not_identified", call = NULL))
  }
  .multilpa_require_clusters(clusters$n, sum(effects$pattern) + nrow(effects$labels),
                             "A random effect of the clusters", unit = "clusters")
  context <- list(base_plan = base_plan, clusters = clusters, effects = effects,
                  kinds = kinds, tol = tol, max_iter = as.integer(max_iter),
                  n_starts = as.integer(n_starts), seed = seed,
                  select_start = select_start, call = call, id = id,
                  cluster = cluster)
  list(initial = list(list(values = NULL)), n_starts = 1L, screen = NULL,
       select_start = select_start, tie = NULL,
       run = function(start_index, initial, ...) .lrl_run(context),
       finalise = function(starts) .lrl_finalise(starts, context),
       structure_log = list(capped = 0L), report_structure = FALSE)
}

#' The numbers of nodes per effect a fit may move up to
#' @param n_random Number of effects.
#' @return Increasing numbers of nodes, the first the starting rule's.
#' @noRd
.lrl_point_ladder <- function(n_random) {
  if (n_random == 1L) c(15L, 25L, 41L, 61L) else c(15L, 21L, 29L)
}

#' The change in log likelihood under the next rule that a fit accepts
#' @noRd
.lrl_rule_tolerance <- function() 1e-5

#' Raise the number of nodes until the log likelihood stops moving
#'
#' At the estimates the clusters' log likelihoods under the next rule of the
#' ladder are compared with the current ones. While they differ by more than
#' `.lrl_rule_tolerance()`, summed over the clusters in absolute value (so
#' errors of opposite sign cannot cancel), the model is maximized again under
#' the finer rule from where it stands: a cluster whose persons are about as
#' likely in either profile has a flat-topped integrand, which few nodes
#' integrate with an error that moves with the parameters. A ladder that
#' ends unsettled compares its last rule with one as far above it as its
#' last step; if that still moves the clusters by more than the tolerance,
#' the fit is marked unsettled.
#' @param spec The specification.
#' @param found From `.lrl_search()`.
#' @param tol,max_iter The search's settings.
#' @return A list with the `spec` and `found` of the rule kept; `found`
#'   carries `rule_settled` and `rule_change` (the last comparison).
#' @noRd
.lrl_settle_rule <- function(spec, found, tol, max_iter) {
  with_points <- function(n_points) {
    finer <- spec
    finer$integration_points <- n_points
    finer$rule <- .agh_rule(n_points, spec$n_random)
    finer$multimodal <- isTRUE(found$multimodal)
    finer
  }
  clusters <- function(spec, theta) {
    .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$cluster_log_likelihood
  }
  moved <- function(finer, at, theta) {
    at$multimodal <- finer$multimodal
    sum(abs(clusters(finer, theta) - clusters(at, theta)))
  }
  record <- found[c("starts", "n_best_replicated", "replication_tolerance", "passed_over")]
  ladder <- .lrl_point_ladder(spec$n_random)
  # Up the ladder: each rule is judged at the estimates of the one before.
  state <- Reduce(function(state, n_points) {
    if (state$settled) return(state)
    finer <- with_points(n_points)
    change <- moved(finer, state$spec, state$found$theta)
    if (change <= .lrl_rule_tolerance()) {
      return(utils::modifyList(state, list(settled = TRUE, change = change)))
    }
    again <- .lrl_maximize(finer, state$found$theta, tol, max_iter)
    list(spec = finer, found = c(again, record), settled = FALSE, change = change)
  }, ladder[-1L], list(spec = spec, found = found, settled = FALSE, change = NA_real_))
  if (!state$settled) {
    top <- ladder[[length(ladder)]]
    beyond <- with_points(2L * top - ladder[[length(ladder) - 1L]])
    state$change <- moved(beyond, state$spec, state$found$theta)
    state$settled <- state$change <= .lrl_rule_tolerance()
  }
  state$found$rule_settled <- state$settled
  state$found$rule_change <- state$change
  state[c("spec", "found")]
}

#' A transition model with random logits' replicate start: the fit's estimates
#'
#' The packed vector is in the data's own units (indicators uncentred, the
#' logit designs in the covariates' units), so the fit's is a start of the
#' replicate as it is. The profiles then keep the fit's order: this model's
#' profiles are numbered as its start's, which is otherwise the model
#' without random effects.
#' @param spec The replicate's specification.
#' @return The packed starting vector, or `NULL`: outside a replicate's fit,
#'   for a model whose parameters are not the fit's, and where the
#'   likelihood at the estimates is not finite; the replicate then has the
#'   starts of the fit.
#' @noRd
.lrl_replicate_start <- function(spec) {
  fit <- .latents_replicate_warm("multilpa_random_lta")
  if (is.null(fit)) return(NULL)
  start <- tryCatch({
    stopifnot(identical(names(fit$theta), spec$names),
              identical(fit$spec$effects, spec$effects),
              identical(fit$spec$map, spec$map))
    theta <- pmax(fit$theta, spec$lower)
    stopifnot(all(is.finite(theta)), is.finite(
      .lrl_evaluate(spec, theta, .lrl_locate(spec, theta))$log_likelihood))
    theta
  }, error = \(condition) NULL)
  if (!is.null(start)) .latents_replicate_taken()
  start
}

#' Both searches of a transition model with random logits
#'
#' The model without random effects by the general engine's own search, then
#' this model from that maximum (`.lrl_starts()`, `.lrl_search()`).
#' @param context From `.lrl_setup()`.
#' @return A list with `base`, `spec`, `found` and, as the start selection
#'   reads them, `expectation$log_likelihood` and `converged`.
#' @noRd
.lrl_run <- function(context) {
  # The model without random effects is fitted with one core: its warnings
  # are said to be its own, since the fit reported is the other model.
  base <- withCallingHandlers(.lta_run_plan(context$base_plan, 1L), warning = function(condition) {
    condition$message <- paste("In the model without random effects:", conditionMessage(condition))
    warning(condition)
    invokeRestart("muffleWarning")
  })
  spec <- .lrl_spec(base, context$clusters$index, context$effects)
  .latents_local_seed(context$seed)
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .lrl_replicate_start(spec)
  starts <- if (!is.null(warm)) list(theta = list(warm), kind = "estimates") else
    .lrl_starts(spec, .lrl_base_theta(spec, base), 0.5, context$n_starts)
  found <- .lrl_search(spec, starts, context$tol, context$max_iter, context$select_start)
  settled <- .lrl_settle_rule(spec, found, context$tol, context$max_iter)
  spec <- settled$spec
  found <- settled$found
  list(base = base, spec = spec, found = found, converged = found$converged,
       expectation = list(log_likelihood = found$log_likelihood))
}

#' Assemble the fitted transition model with random logits
#' @param starts The start selection over the plan's one task.
#' @param context From `.lrl_setup()`.
#' @return A `multilpa_random_lta` fit.
#' @noRd
.lrl_finalise <- function(starts, context) {
  run <- starts$attempts[[starts$best_start]]
  base <- run$base
  spec <- run$spec
  threshold <- .gi_gain_tolerance(context$tol, spec$n_units)
  fit <- .lrl_assemble(spec, run$found, threshold)
  fit$rule_settled <- isTRUE(run$found$rule_settled)
  fit$rule_change <- run$found$rule_change %||% NA_real_
  if (!fit$rule_settled) {
    warning(warningCondition(sprintf(paste(
      "The integration did not settle: at %d nodes per random effect, a finer",
      "rule still moves the clusters' log likelihoods by %.3g in all (accepted:",
      "%.0e). The estimates are those of the rule more than of the model; see",
      "`rule_change` in get_results(fit, \"fit\")."),
      spec$integration_points, fit$rule_change, .lrl_rule_tolerance()),
      class = "latents_quadrature_inaccurate", call = NULL))
  }
  fit$information <- if (isTRUE(fit$converged)) .lrl_information(fit)
  log_likelihood <- fit$log_likelihood
  n_parameters <- fit$n_parameters
  n_units <- spec$n_units
  profile_names <- paste0("profile_", seq_len(spec$n_profiles))
  posterior <- fit$row_posterior
  dimnames(posterior) <- list(NULL, profile_names)
  classified <- base$informative %||% rep(TRUE, spec$n_rows)
  posterior[!classified, ] <- NA_real_
  profile <- rep(NA_integer_, spec$n_rows)
  profile[classified] <- max.col(posterior[classified, , drop = FALSE], ties.method = "first")
  result <- structure(c(fit, list(
    call = context$call, vars = base$vars, continuous = base$continuous,
    categorical = base$categorical, categorical_levels = base$categorical_levels,
    id = context$id, time = base$time, cluster = context$cluster,
    random_logits = context$kinds, n_profiles = spec$n_profiles,
    n_groups = n_units, n_clusters = spec$n_clusters, n_observations = spec$n_rows,
    n_informative = sum(classified), informative = classified,
    n_occasions = spec$n_occasions, group_ids = base$group_ids,
    group_index = base$group_index, time_values = base$time_values,
    cluster_ids = context$clusters$ids, cluster_sizes = context$clusters$sizes,
    transition_covariates = base$transition_covariates,
    initial_covariates = base$initial_covariates, variance_model = base$variance_model,
    missing = base$missing, subject_posteriors = posterior, subject_profiles = profile,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(n_units) * n_parameters,
    sabic = -2 * log_likelihood + log((n_units + 2) / 24) * n_parameters,
    bic_clusters = -2 * log_likelihood + log(spec$n_clusters) * n_parameters,
    baseline = list(log_likelihood = base$log_likelihood,
                    n_parameters = base$n_parameters, converged = base$converged),
    n_starts = context$n_starts, select_start = context$select_start,
    max_iter = context$max_iter, tol = context$tol)),
    class = "multilpa_random_lta")
  if (!isTRUE(result$converged)) {
    warning(warningCondition(sprintf(paste(
      "The reported start did not converge (a Newton step would still gain %.3g",
      "in log likelihood; %d cluster modes not located). Raise `max_iter` or",
      "`n_starts`."), fit$gain, fit$modes_unconverged),
      class = "latents_no_converge", call = NULL))
  }
  if (!is.na(fit$passed_over)) {
    warning(warningCondition(sprintf(paste(
      "A start that was not chosen ended at a higher log likelihood (%.4f) than",
      "the one reported (%.4f); see get_results(fit, \"starts\")."),
      fit$passed_over, log_likelihood), class = "latents_no_converge", call = NULL))
  }
  if (log_likelihood < base$log_likelihood - fit$replication_tolerance) {
    warning(warningCondition(sprintf(paste(
      "The log likelihood (%.4f) is below that of the model without random",
      "effects (%.4f), which this model contains: no start reached the maximum.",
      "Increase `n_starts`."), log_likelihood, base$log_likelihood),
      class = "latents_no_converge", call = NULL))
  }
  if (isTRUE(result$converged) && !is.null(result$information)) {
    free <- !names(result$theta) %in% result$held
    spectrum <- eigen(result$information[free, free, drop = FALSE], symmetric = TRUE,
                      only.values = TRUE)$values
    if (min(spectrum) <= 1e-10 * max(abs(spectrum))) {
      result$information <- NULL
      warning(warningCondition(paste(
        "The observed information is not positive definite: a parameter is not",
        "determined by these data, and standard errors are withheld."),
        class = "latents_singular_information", call = NULL))
    }
  }
  result
}
