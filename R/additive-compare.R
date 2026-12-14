# Comparing group-class families: enumeration over families and numbers of
# group classes, and the parametric bootstrap likelihood-ratio test.

utils::globalVariables(c("criterion", "series", "value", "n_group_classes"))

#' Model code of a group-class fit: the family, with `_equal` when its
#' between-group variances are shared and the family also allows them to vary
#' @noRd
.additive_model_code <- function(family, between_variance) {
  ifelse(family != "dispersion" & between_variance == "equal",
         paste0(family, "_equal"), family)
}

#' Simulate raw ratings from a fitted group-class model
#'
#' Same groups, sizes and identifiers as the fitted data; each group's class is
#' drawn from the class weights, its intercepts from the class's between
#' distribution, and its ratings from the class's within distribution. A
#' `missing = "fiml"` fit's draw loses the ratings the fitted data lack, cell
#' for cell, so a bootstrap refits replicates with the information the data
#' had (see `.multilpa_carry_missingness()`).
#' @param x A `multilpa_additive` fit.
#' @return A data frame with the fit's `id` column and indicators.
#' @noRd
.additive_simulate <- function(x) {
  simulated <- .additive_simulate_truth(x)$data
  observed <- x$sufficient_statistics$observed
  if (!is.null(observed)) {
    simulated[x$vars] <- Map(function(values, kept) {
      values[!kept] <- NA
      values
    }, simulated[x$vars], split(observed, col(observed)))
  }
  simulated
}

#' The draw of `.additive_simulate()`, with each row's group class
#' @inheritParams .additive_simulate
#' @return A list with `data` (as `.additive_simulate()`) and `group_class`
#'   (one per row).
#' @noRd
.additive_simulate_truth <- function(x) {
  stats <- x$sufficient_statistics
  n_classes <- length(x$group_probabilities)
  d <- length(x$vars)
  classes <- sample.int(n_classes, stats$n_groups, replace = TRUE,
                        prob = x$group_probabilities)
  intercepts <- matrix(stats::rnorm(stats$n_groups * d,
                                    x$means[classes, , drop = FALSE],
                                    sqrt(x$between_variances[classes, , drop = FALSE])),
                       stats$n_groups, d)
  row_class <- classes[stats$index]
  noise <- matrix(stats::rnorm(stats$n_obs * d), stats$n_obs, d) *
    sqrt(x$within_variances[row_class, , drop = FALSE])
  ratings <- intercepts[stats$index, , drop = FALSE] + noise
  colnames(ratings) <- x$vars
  list(data = cbind(stats::setNames(data.frame(stats$ids[stats$index],
                                               stringsAsFactors = FALSE), x$id),
                    as.data.frame(ratings)),
       group_class = row_class)
}

#' Is one group-class model nested in another?
#'
#' Nested when the alternative has at least as many classes and each block
#' (means, between and within variances) is at least as free: a block shared
#' by every class is a special case of a class-specific one. One class nests
#' in every family, since all families coincide there.
#' @noRd
.additive_nested <- function(null_model, alternative_model) {
  if ((alternative_model$min_variance %||% 1e-6) >
      (null_model$min_variance %||% 1e-6)) return(FALSE)
  if (length(null_model$group_probabilities) == 1L) return(TRUE)
  rank <- c(equal = 0L, varying = 1L)
  blocks <- c("means", "between", "within")
  length(alternative_model$group_probabilities) >=
    length(null_model$group_probabilities) &&
    all(rank[unlist(alternative_model$structure[blocks])] >=
          rank[unlist(null_model$structure[blocks])])
}

#' Parametric bootstrap likelihood-ratio test for group-class fits
#' @noRd
.additive_bootstrap_lrt <- function(null_model, alternative_model, data, iter,
                                    n_starts, max_iter, tol, seed, call) {
  if (!inherits(null_model, "multilpa_additive") ||
      !inherits(alternative_model, "multilpa_additive")) {
    stop(errorCondition(paste(
      "bootstrap_lrt() compares two group-class fits (multilpa(family = ...))",
      "or two profile fits, not one of each."),
      class = "latents_bad_argument", call = NULL))
  }
  # The sufficient statistics do not depend on the order of a group's rows,
  # but their floating-point sums do, by a few ulps; an exact comparison
  # refused the same data with rows reordered within groups (ADD-A2,
  # 2026-10-26). A changed or swapped value moves a mean by far more.
  same_statistics <- function(left, right) {
    identical(left$ids, right$ids) && identical(left$sizes, right$sizes) &&
      identical(unname(.additive_counts(left)), unname(.additive_counts(right))) &&
      isTRUE(all.equal(left$averages, right$averages,
                       tolerance = .additive_identity_tolerance)) &&
      isTRUE(all.equal(left$scatter, right$scatter,
                       tolerance = .additive_identity_tolerance))
  }
  same_data <- identical(null_model$vars, alternative_model$vars) &&
    identical(null_model$id, alternative_model$id) &&
    same_statistics(null_model$sufficient_statistics,
                     alternative_model$sufficient_statistics)
  if (!same_data) {
    stop(errorCondition("The two fits were not made from the same data and indicators.",
                        class = "latents_bad_inference_data", call = NULL))
  }
  if (!is.null(data)) {
    supplied <- .additive_prepare(data, null_model$vars, null_model$id,
                                  missing = null_model$missing %||% "error")
    if (!same_statistics(supplied, null_model$sufficient_statistics)) {
      stop(errorCondition("`data` does not reproduce the data these fits were made from.",
                          class = "latents_bad_inference_data", call = NULL))
    }
  }
  equivalent_one_class <- length(null_model$group_probabilities) == 1L &&
    length(alternative_model$group_probabilities) == 1L
  if (!.additive_nested(null_model, alternative_model) || equivalent_one_class ||
      identical(c(length(null_model$group_probabilities), null_model$structure),
                c(length(alternative_model$group_probabilities),
                  alternative_model$structure))) {
    stop(errorCondition(paste(
      "The null model must be nested in, and differ from, the alternative: at",
      "most as many group classes, and every block (means, between and within",
      "variances) shared wherever the alternative shares it."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!isTRUE(null_model$converged) || !isTRUE(alternative_model$converged)) {
    stop(errorCondition("Both fits must have converged.",
                        class = "latents_no_converge", call = NULL))
  }
  # At least two replicates, as bootstrap_lrt() documents and the profile
  # models require (review 2026-10-26 round 2, ADD2-7).
  .latents_require("`iter` must be a single integer of at least 2" =
              is.numeric(iter) && length(iter) == 1L && is.finite(iter) && iter >= 2 &&
              iter == floor(iter) && iter <= .Machine$integer.max,
            "`n_starts` must be a single positive integer" = is.null(n_starts) ||
              (is.numeric(n_starts) && length(n_starts) == 1L && is.finite(n_starts) &&
              n_starts >= 1 && n_starts == floor(n_starts) &&
              n_starts <= .Machine$integer.max),
            "`max_iter` must be a single positive integer" = is.null(max_iter) ||
              (is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
              max_iter >= 1 && max_iter == floor(max_iter) &&
              max_iter <= .Machine$integer.max),
            "`tol` must be finite and positive" = is.null(tol) ||
              (is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0))
  # Each model is refitted as it was fitted (see `.latents_refit_controls()`).
  controls <- lapply(list(null_model, alternative_model), .latents_refit_controls,
                     n_starts = n_starts, max_iter = max_iter, tol = tol)
  tol <- max(controls[[1L]]$tol, controls[[2L]]$tol)
  .multilpa_check_seed(seed)
  .latents_local_seed(seed)
  # Convergence noise allowed below zero, as in the profile models.
  reversal_window <- 100 * tol * (1 + abs(null_model$log_likelihood))
  observed <- 2 * (alternative_model$log_likelihood - null_model$log_likelihood)
  if (observed < -reversal_window) {
    stop(errorCondition(sprintf(paste(
      "Alternative has lower likelihood by %.3g, beyond the %.3g that",
      "`tol = %.3g` can explain; improve its optimization first."),
      -observed, reversal_window, tol),
      class = "latents_reversed_likelihood", call = NULL))
  }
  observed <- max(0, observed)
  refit <- function(model, control, simulated) {
    multilpa(simulated, model$vars, model$id,
             n_group_classes = length(model$group_probabilities),
             family = model$family, between_variance = model$between_variance,
             n_starts = control$n_starts, max_iter = control$max_iter,
             tol = control$tol, min_variance = model$min_variance,
             search = control$search, n_screen = control$n_screen,
             screen_iter = control$screen_iter, missing = model$missing %||% "error")
  }
  replicates <- .latents_blrt_replicates(iter, function(i) {
    simulated <- .additive_simulate(null_model)
    models <- Map(refit, list(null_model, alternative_model), controls,
                  list(simulated))
    statistic <- 2 * (models[[2L]]$log_likelihood - models[[1L]]$log_likelihood)
    list(statistic = statistic,
         valid = all(vapply(models, function(m) isTRUE(m$converged), logical(1))) &&
           statistic >= -reversal_window,
         boundary = any(vapply(models, function(m) {
           any(m$between_zero) || any(m$within_floor)
         }, logical(1))),
         logits_settled = NA,
         null_replications = models[[1L]]$n_best_replicated,
         alternative_replications = models[[2L]]$n_best_replicated)
  }, muffle_warnings = TRUE)
  tally <- .latents_blrt_p_value(replicates, observed, iter)
  result <- list(statistic = observed, p_value = tally$p_value,
       monte_carlo_se = tally$monte_carlo_se,
       iter = iter, n_valid = tally$n_valid, n_invalid = tally$n_invalid,
       replicates = replicates,
       fixed = character(),
       null_profiles = NA_integer_,
       null_group_classes = length(null_model$group_probabilities),
       alternative_profiles = NA_integer_,
       alternative_group_classes = length(alternative_model$group_probabilities),
       null_family = .additive_model_code(null_model$family, null_model$between_variance),
       alternative_family = .additive_model_code(alternative_model$family,
                                                 alternative_model$between_variance),
       call = call)
  class(result) <- "multilpa_bootstrap_lrt"
  result
}

#' Enumerate group-class families and numbers of group classes
#' @noRd
.additive_enumerate <- function(data, vars, id, family, n_group_classes,
                                between_variance, seed, extra, call, cores = 1L) {
  # Socket workers must receive values rather than promises naming arguments
  # in enumerate_classes()'s calling frame.
  force(data)
  force(vars)
  force(id)
  force(seed)
  force(extra)
  force(call)
  families <- c("additive", "dispersion", "additive_dispersion")
  if (!is.character(family) || length(family) < 1L || anyNA(family) ||
      !all(family %in% families)) {
    stop(errorCondition(sprintf(
      "`family` must name group-class families from %s, or be \"profiles\" alone.",
      paste(sprintf("\"%s\"", families), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  # The profile grid's check: a count of zero, a fraction or NA used to become
  # a grid of failed candidates instead of a refusal.
  .latents_require(
    "`n_group_classes` must be one or more positive whole numbers" =
      is.numeric(n_group_classes) && length(n_group_classes) > 0L &&
      all(is.finite(n_group_classes)) && all(n_group_classes >= 1) &&
      all(n_group_classes == as.integer(n_group_classes)))
  if (!is.character(between_variance) || length(between_variance) < 1L ||
      anyNA(between_variance) ||
      !all(between_variance %in% c("varying", "equal"))) {
    stop(errorCondition("`between_variance` must be \"varying\", \"equal\" or both.",
                        class = "latents_bad_argument", call = NULL))
  }
  unknown <- setdiff(names(extra), c("n_starts", "max_iter", "tol", "min_variance",
                                     "weights", "search", "n_screen",
                                     "screen_iter", "missing"))
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "%s cannot be used when enumerating group-class families.",
      paste(sprintf("`%s`", unknown), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  grid <- unique(do.call(rbind, lapply(unique(family), function(f) {
    expand.grid(family = f, n_group_classes = unique(n_group_classes),
                between_variance = if (f == "dispersion") "equal" else
                  unique(between_variance),
                stringsAsFactors = FALSE)
  })))
  grid <- grid[order(grid$n_group_classes, match(grid$family, families),
                     grid$between_variance != "varying"), , drop = FALSE]
  fit_one <- function(i, loss = NULL) {
    warnings <- character()
    error_text <- loss %||% NA_character_
    fit <- if (!is.null(loss)) NULL else tryCatch(withCallingHandlers(do.call(multilpa, c(
      list(data = data, vars = vars, id = id,
           n_group_classes = grid$n_group_classes[i], family = grid$family[i],
           between_variance = grid$between_variance[i], seed = seed), extra)),
      warning = function(warning) {
        # Recorded per candidate and passed on, as the profile grid does.
        warnings <<- c(warnings, conditionMessage(warning))
      }), error = function(error) {
        error_text <<- conditionMessage(error)
        NULL
      })
    if (!is.null(fit)) {
      # The grid keeps the data once (R/fit-data.R).
      fit[["data"]] <- NULL
      fit$call <- .latents_candidate_call("multilpa", call$data, c(
        list(vars = vars, id = id, n_group_classes = grid$n_group_classes[i],
             family = grid$family[i],
             between_variance = grid$between_variance[i], seed = seed),
        extra))
    }
    fit_row <- if (is.null(fit)) NULL else get_results(fit, "fit")
    row <- data.frame(
      model = .additive_model_code(grid$family[i], grid$between_variance[i]),
      family = grid$family[i], between_variance = grid$between_variance[i],
      n_group_classes = grid$n_group_classes[i],
      log_likelihood = fit_row$log_likelihood %||% NA_real_,
      n_parameters = fit_row$n_parameters %||% NA_integer_,
      aic = fit_row$aic %||% NA_real_, bic = fit_row$bic %||% NA_real_,
      bic_individual = fit_row$bic_individual %||% NA_real_,
      entropy = fit_row$entropy %||% NA_real_,
      smallest_class = fit_row$smallest_class %||% NA_real_,
      min_effective_groups = fit_row$min_effective_groups %||% NA_real_,
      converged = fit_row$converged %||% FALSE,
      boundary = fit_row$boundary %||% NA,
      n_best_replicated = fit_row$n_best_replicated %||% NA_integer_,
      warnings = paste(unique(warnings), collapse = "; "), error = error_text,
      stringsAsFactors = FALSE)
    list(fit = fit, row = row)
  }
  runs <- .latents_map_candidates(seq_len(nrow(grid)), fit_one, cores,
    on_lost = function(i, message) fit_one(i, loss = message))
  table <- do.call(rbind, lapply(runs, `[[`, "row"))
  rownames(table) <- NULL
  result <- structure(list(table = table, fits = lapply(runs, `[[`, "fit"),
                           call = call), class = "latents_family_enumeration")
  names(result$fits) <- .latents_candidate_names(result)
  result
}

#' @noRd
#' @export
get_results.latents_family_enumeration <- function(x, what = c("candidates", "best", "all",
                                                            "tree"),
                                                   criterion = c("bic", "aic",
                                                                 "bic_individual"),
                                                   ...) {
  # Classed refusals (`latents_bad_argument`), as the transition grid and
  # every fit's tables refuse an unknown name, not match.arg()'s plain error.
  what <- .latents_match_formal(what)
  if (identical(what, "tree")) return(.latents_tree_results(x, list(...)))
  criterion <- .latents_match_formal(criterion)
  .latents_warn_unused_arguments(list(...), "get_results()",
                                 "An enumeration's tables take only `what` and `criterion`.")
  table <- .latents_named_table(x)
  .latents_grid_result_tables(table, what, criterion)
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.latents_family_enumeration <- function(x, row.names = NULL,
                                                     optional = FALSE, ...) {
  .latents_named_table(x)
}

#' @noRd
#' @export
print.latents_family_enumeration <- function(x, ...) {
  table <- .latents_named_table(x)
  cat(sprintf("Group-class family enumeration: %d candidates%s\n", nrow(table),
              .latents_enumeration_type_label(x)))
  print(table[, c("candidate", "model", "n_group_classes", "log_likelihood",
                  "n_parameters", "bic", "aic", "entropy", "min_effective_groups",
                  "converged", "boundary")], digits = 4, row.names = FALSE)
  cat("Pick one by its name: get_candidate(x, \"<candidate>\").\n")
  invisible(x)
}

#' @noRd
#' @param object A `latents_family_enumeration` result.
#' @export
summary.latents_family_enumeration <- function(object, ...) {
  # A dropped argument used to vanish without a word (review 2026-10-27, API-4).
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  .latents_named_table(object)
}

#' @noRd
#' @export
plot.latents_family_enumeration <-function(x, criterion = c("bic", "aic",
                                                             "bic_individual"),
                                            main = NULL, subtitle = NULL,
                                            ..., what = NULL) {
  stopifnot("`x` must be a `latents_family_enumeration` grid" =
              inherits(x, "latents_family_enumeration"))
  .latents_plot_former_grid(x, what, !is.null(what),
                            # Released position two; without it (or `what`) the
                            # grid summary is drawn, every criterion a panel.
                            if (missing(criterion)) NULL else criterion,
                            main, subtitle,
                            list(...))
}
