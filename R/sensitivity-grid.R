#' How often each criterion picks each candidate of a grid over resamples
#'
#' The grid counterpart of `.sensitivity_bootstrap()`: every resample draws
#' the units with replacement and keeps each drawn unit once, every fitted
#' candidate of the grid is refitted to it with its own controls, and each
#' information criterion picks its minimum among the candidates whose refit
#' is usable, the rule `summary()` applies to the grid itself
#' (`.multilpa_enumeration_minima()`). Every resample and every refit seed
#' is drawn before the first refit, so the table does not depend on `cores`.
#'
#' @param x A `multilpa_enumeration` grid of profile or class models.
#' @param data The fitting data, or `NULL` for the grid's own.
#' @param iter Number of resamples.
#' @param n_starts,max_iter,tol Refit controls, `NULL` for each candidate's
#'   own.
#' @param cores Workers for the resamples.
#' @param draws Optional list of drawn unit indices, one vector per resample
#'   (with repeats, as drawn), in place of drawing them: a comparison on
#'   given resamples. Its length replaces `iter`.
#' @return A `latents_table`, one row per criterion and fitted candidate.
#'   Raises `latents_unsupported_sensitivity` for a grid it cannot resample
#'   and `latents_bootstrap_failed` below two usable resamples; warns
#'   `latents_sensitivity_dropped` for any resample left out and, once,
#'   `latents_unconverged` when refits of a candidate did not converge.
#' @noRd
.sensitivity_bootstrap_grid <- function(x, data, iter, n_starts, max_iter, tol,
                                        cores, draws = NULL) {
  refuse <- function(what) {
    stop(errorCondition(sprintf(paste(
      "Bootstrap selection frequencies are implemented for grids of profile",
      "and class models, from enumerate_lpa() or enumerate_lca(); %s."), what),
      class = "latents_unsupported_sensitivity", call = NULL))
  }
  if (!inherits(x, "multilpa_enumeration")) {
    refuse("a transition, family or regression grid is not refitted on resamples here")
  }
  grid <- .latents_named_table(x)
  if (any(grid$n_group_classes != 1L)) {
    refuse("a grid over the number of group classes is not refitted on resamples here")
  }
  fitted <- which(!vapply(.subset2(x, "fits"), is.null, logical(1)))
  if (length(fitted) < 2L) {
    refuse("this grid holds fewer than two fitted candidates, so nothing is selected")
  }
  candidates <- lapply(fitted, function(at) .latents_candidate_at(x, at))
  # The refusals of the class-stability bootstrap, for the same reasons.
  if (any(vapply(candidates, function(fit) isTRUE(fit$staged), logical(1)))) {
    refuse("a fit_staged() candidate, whose measurement is held, is not")
  }
  if (any(vapply(candidates, .latents_is_weighted, logical(1)))) {
    refuse("a sampling-weighted grid is not, because equal-probability resamples ignore its design")
  }
  if (any(vapply(candidates, function(fit) isTRUE(fit$noise), logical(1)))) {
    refuse("a grid with a noise component is not")
  }
  families <- lapply(candidates, .sensitivity_profiles, data = data,
                     n_starts = n_starts, max_iter = max_iter, tol = tol)
  first <- candidates[[1L]]
  frame <- families[[1L]]$frame
  rows_by_group <- split(seq_len(nrow(frame)), first$group_index)
  stopifnot(
    "each unit of the grid has rows in the data" =
      length(rows_by_group) == first$n_groups,
    "the candidates of a grid describe the same units" =
      all(vapply(candidates, function(fit) identical(fit$n_groups, first$n_groups),
                 logical(1))))
  if (is.null(draws)) {
    draws <- lapply(seq_len(iter), function(i) {
      sample.int(first$n_groups, first$n_groups, replace = TRUE)
    })
  }
  # One seed per resample and candidate, by row: resample i, candidate j.
  refit_seeds <- matrix(sample.int(.Machine$integer.max,
                                   length(draws) * length(candidates)),
                        nrow = length(draws), byrow = TRUE)
  described <- grid[fitted, c("candidate", "n_profiles", "n_group_classes", "model"),
                    drop = FALSE]
  outcomes <- .latents_map_candidates(seq_along(draws), function(i) {
    resampled <- .multilpa_resample_groups(frame, rows_by_group, first$id,
                                           unique(draws[[i]]))
    refits <- lapply(seq_along(candidates), function(j) {
      .sensitivity_grid_refit(families[[j]], candidates[[j]], resampled,
                              refit_seeds[i, j])
    })
    cbind(described, do.call(rbind, refits))
  }, cores, on_lost = function(task, message) message)

  lost <- vapply(outcomes, is.character, logical(1))
  usable <- !lost
  usable[!lost] <- vapply(outcomes[!lost], function(table) any(table$converged),
                          logical(1))
  reasons <- vapply(seq_along(outcomes), function(i) {
    if (lost[[i]]) outcomes[[i]] else
      if (usable[[i]]) NA_character_ else outcomes[[i]]$reason[[1L]]
  }, character(1))
  if (sum(usable) < 2L) {
    stop(errorCondition(sprintf(
      "Only %d of %d resamples produced a usable refit; the first reason was: %s",
      sum(usable), length(draws), reasons[[which(!usable)[1L]]]),
      class = "latents_bootstrap_failed", call = NULL))
  }
  if (any(!usable)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d resamples gave no usable refit of any candidate and are left",
      "out of the shares. First reason: %s"),
      sum(!usable), length(draws), reasons[[which(!usable)[1L]]]),
      class = "latents_sensitivity_dropped", call = NULL))
  }
  tables <- outcomes[usable]
  # Non-convergence of the refits, reported once: which candidates, how often.
  unconverged <- rowSums(do.call(cbind, lapply(outcomes[!lost], function(table) {
    table$reason %in% "the refit did not converge"
  })))
  if (any(unconverged > 0L)) {
    warning(warningCondition(sprintf(paste(
      "Refits that did not converge are not eligible in their resample: %s",
      "(of %d resamples). A candidate that often fails to converge is picked",
      "less often for that reason alone; see `refit_rate`, or raise `max_iter`."),
      paste(sprintf("%s in %d", described$candidate[unconverged > 0L],
                    unconverged[unconverged > 0L]), collapse = ", "),
      sum(!lost)),
      class = "latents_unconverged", call = NULL))
  }
  # Each resample's picks, one row per criterion, in the criteria's order.
  picks <- lapply(tables, .multilpa_enumeration_minima)
  picked <- do.call(cbind, lapply(picks, `[[`, "candidate"))
  own <- .multilpa_enumeration_minima(grid)
  refit_rate <- rowMeans(do.call(cbind, lapply(tables, `[[`, "converged")))
  rows <- lapply(seq_len(nrow(own)), function(criterion) {
    selected <- vapply(described$candidate, function(candidate) {
      sum(picked[criterion, ] %in% candidate)
    }, integer(1), USE.NAMES = FALSE)
    data.frame(
      criterion = own$criterion[[criterion]],
      convention = own$convention[[criterion]],
      candidate = described$candidate,
      n_profiles = as.integer(described$n_profiles),
      model = as.character(described$model),
      selected = selected,
      selection_rate = selected / length(tables),
      reference = described$candidate %in% own$candidate[[criterion]],
      refit_rate = refit_rate,
      n_resamples = length(tables),
      n_dropped = length(draws) - length(tables),
      row.names = NULL, stringsAsFactors = FALSE)
  })
  column <- .latents_column
  .latents_table(
    do.call(rbind, rows),
    title = sprintf(paste(
      "How often each criterion picks each candidate over %d bootstrap",
      "resamples"), length(draws)),
    display = list(
      column("Criterion", "criterion", "text"),
      column("Convention", "convention", "text"),
      column("Candidate", "candidate", "text"),
      column("Profiles", "n_profiles", "integer"),
      column("Picked", "selected", "integer"),
      column("Share", "selection_rate", "percent"),
      column("Grid's pick", "reference", "logical"),
      column("Refitted", "refit_rate", "percent"),
      column("Resamples", "n_resamples", "integer"),
      column("Dropped", "n_dropped", "integer")))
}

#' One candidate's refit on one resample, as a row of criteria
#'
#' A refit counts (`converged`) when it was fitted, met its convergence
#' criterion and kept every category of every categorical indicator: a
#' resample that misses a rare category refits another model (the rule of the
#' class-stability bootstrap). Any other refit keeps its reason and `NA`
#' criteria, so it is never picked, as a failed candidate of a grid is not.
#'
#' @param family The candidate's `.sensitivity_profiles()` list.
#' @param candidate The candidate's fit on the full data.
#' @param resampled The resampled data.
#' @param seed The refit's seed.
#' @return A one-row data frame: the grid's criteria, `converged`, `reason`.
#' @noRd
.sensitivity_grid_refit <- function(family, candidate, resampled, seed) {
  # A refit's own non-convergence warning is not passed on once per refit:
  # it becomes this row's `reason`, the table's `refit_rate` and one
  # `latents_unconverged` warning for the whole run.
  fit <- tryCatch(
    withCallingHandlers(
      family$refit_data(resampled, seed),
      latents_unconverged = function(condition) invokeRestart("muffleWarning")),
    error = function(condition) condition)
  reason <- if (inherits(fit, "condition")) {
    conditionMessage(fit)
  } else if (!isTRUE(fit$converged)) {
    "the refit did not converge"
  } else {
    levels <- candidate$categorical_levels
    missed <- names(levels)[!vapply(names(levels), function(item) {
      identical(fit$categorical_levels[[item]], levels[[item]])
    }, logical(1))]
    if (length(missed) > 0L) {
      sprintf("the resample does not contain every category of %s",
              paste(sprintf("\"%s\"", missed), collapse = ", "))
    } else NA_character_
  }
  cbind(.multilpa_enumeration_indices(if (is.na(reason)) fit else NULL),
        data.frame(converged = is.na(reason), reason = reason,
                   stringsAsFactors = FALSE))
}
