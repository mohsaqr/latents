# Absolute fit of categorical class models beyond a plain lca(): the response
# pattern table, and through it L2, X2, CR2, the dissimilarity index and their
# parametric bootstrap (R/goodness-of-fit.R), for a fit with membership
# covariates, a two-level fit and a latent transition fit. The statistics are
# those of lca(); what changes is what a cell is and what the model expects
# in it (poLCA's `predcell` for covariates; Mplus TECH10 for sequences;
# Langeheine, Pannekoek and van de Pol 1996 for the bootstrap).

#' Which response-pattern table a fit has
#'
#' @param x A fitted class model.
#' @return One of `"single"` (a single-level fit without covariates: the
#'   table of R/goodness-of-fit.R), `"covariates"` (membership covariates:
#'   the table collapsed over them), `"two_level"` (groups of several rows:
#'   the rows' table, marginal over the group classes) and `"sequences"`
#'   (a transition fit: the units' responses at all occasions).
#' @noRd
.latents_pattern_kind <- function(x) {
  if (inherits(x, "multilpa_transitions")) return("sequences")
  if (inherits(x, "multilpa_covariates")) return("covariates")
  one_row_groups <- isTRUE(x$single_level) ||
    identical(as.integer(x$n_groups), as.integer(x$n_observations))
  if (one_row_groups) "single" else "two_level"
}

#' Is the chi-square reference of the pattern statistics defined for a fit?
#'
#' It needs independent cases with one probability per cell: a table
#' collapsed over covariates and the rows of a two-level fit have neither.
#' @param x A fitted class model.
#' @return A single logical.
#' @noRd
.latents_pattern_reference <- function(x) {
  .latents_pattern_kind(x) %in% c("single", "sequences")
}

#' Tabulate response patterns and their expected counts
#'
#' The tabulation of `.latents_response_patterns()`, with the expected count
#' of a pattern supplied by the caller.
#'
#' @param values A data frame of the cases' discrete responses, one column
#'   per cell dimension.
#' @param levels A list of the fitted categories, one per column of `values`.
#' @param expected_of A function of `first` (one row index per pattern) and
#'   `multinomial` (each case's missing-data pattern) returning the patterns'
#'   expected counts.
#' @param n_parameters The model's free parameters.
#' @param vars The indicators' names, for titles.
#' @return The list `.latents_response_patterns()` returns.
#' @noRd
.latents_tabulate_patterns <- function(values, levels, expected_of, n_parameters, vars) {
  stopifnot("one set of categories per column" = length(levels) == ncol(values))
  n <- nrow(values)
  cells <- Map(.latents_pattern_cells, values, levels)
  code_of <- matrix(vapply(cells, `[[`, integer(n), "code"), nrow = n)
  status_of <- matrix(vapply(cells, `[[`, integer(n), "status"), nrow = n)
  size_of <- matrix(vapply(cells, `[[`, numeric(n), "size"), nrow = n)
  text <- matrix(vapply(values, function(column) {
    ifelse(is.na(column), ".", as.character(column))
  }, character(n)), nrow = n)
  pattern <- apply(text, 1L, paste, collapse = " ")
  key <- apply(code_of, 1L, paste, collapse = ",")
  multinomial <- apply(status_of, 1L, paste, collapse = ",")
  multinomial_n <- as.vector(table(multinomial)[multinomial])
  first <- which(!duplicated(key))
  distinct <- !duplicated(multinomial)
  cells_per <- apply(size_of[distinct, , drop = FALSE], 1L, prod)
  expected <- as.vector(expected_of(first, multinomial))
  stopifnot("one expected count per pattern" = length(expected) == length(first),
            "expected counts are positive and finite" =
              all(is.finite(expected)) && all(expected > 0))
  patterns <- data.frame(
    pattern = pattern[first],
    observed_indicators = rowSums(status_of[first, , drop = FALSE] > 0L),
    observed = as.vector(table(key)[key[first]]),
    expected = expected,
    multinomial_n = multinomial_n[first],
    stringsAsFactors = FALSE)
  codes <- code_of[first, , drop = FALSE]
  ordering <- do.call(order, c(lapply(seq_len(ncol(codes)), \(j) codes[, j]),
                               list(patterns$pattern, key[first])))
  patterns <- patterns[ordering, , drop = FALSE]
  row.names(patterns) <- NULL
  list(patterns = patterns, n = n,
       independent_cells = sum(cells_per - 1), cells = sum(cells_per),
       n_parameters = n_parameters, vars = vars)
}

#' Each row's prior class probabilities, marginal over the group classes
#'
#' With membership covariates a row's probabilities are its own: its group's
#' group-class probabilities times its class probabilities in each group
#' class. Without them every row has the group classes' average.
#' @param x A fitted `multilpa` model.
#' @return A rows-by-classes matrix whose rows sum to one.
#' @noRd
.latents_row_priors <- function(x) {
  if (!inherits(x, "multilpa_covariates")) {
    shares <- drop(x$group_probabilities %*% x$profile_probabilities)
    return(matrix(shares, nrow = x$n_observations, ncol = length(shares), byrow = TRUE))
  }
  group_prior <- .multilpa_softmax(x$group_design, x$group_coefficients)[
    x$group_index, , drop = FALSE]
  priors <- lapply(x$profile_design, \(design) .multilpa_softmax(design, x$profile_coefficients))
  Reduce(`+`, lapply(seq_along(priors), \(class) priors[[class]] * group_prior[, class]))
}

#' The pattern table of a fit with covariates or with groups of several rows
#'
#' The cells are the rows' response patterns. A pattern's expected count is
#' the sum, over the rows of its missing-data multinomial, of the probability
#' each row's own class prior gives it: `sum_i sum_k pi_ik P(pattern | k)`.
#' Without covariates this is `N_u P(pattern)`, the lca() definition.
#' @param x The fit.
#' @return The list `.latents_response_patterns()` returns.
#' @noRd
.latents_row_patterns <- function(x) {
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  frame <- .multilpa_model_frame(x)
  kept <- which(x$informative %||% rep(TRUE, nrow(frame)))
  prior <- .latents_row_priors(x)
  # Every indicator is discrete (`.latents_require_pattern_fit()`), so the
  # Gaussian block is empty: no columns, and no means to subtract.
  parameters <- unclass(x)
  parameters$means <- matrix(0, x$n_profiles, 0L)
  parameters$variances <- matrix(1, x$n_profiles, 0L)
  parameters$covariances <- NULL
  log_density <- .latents_measurement_log_density(
    matrix(0, nrow(frame), 0L), parameters, x$categorical_data, extra = x$extra_data,
    offset = FALSE, n_profiles = x$n_profiles)$log_density
  stopifnot("one prior and one density per row" =
              nrow(prior) == nrow(frame) && nrow(log_density) == nrow(frame),
            "priors sum to one" = all(abs(rowSums(prior) - 1) < 1e-8))
  prior <- prior[kept, , drop = FALSE]
  density <- exp(log_density[kept, , drop = FALSE])
  expected_of <- function(first, multinomial) {
    weight <- rowsum(prior, multinomial)
    rowSums(weight[multinomial[first], , drop = FALSE] * density[first, , drop = FALSE])
  }
  .latents_tabulate_patterns(frame[kept, x$vars, drop = FALSE], levels[x$vars],
                             expected_of, x$n_parameters, x$vars)
}

#' The pattern table of a latent transition fit
#'
#' A cell is a unit's responses to every indicator at every occasion, as in
#' Mplus TECH10. Its expected count is the size of its missing-data
#' multinomial times the unit's own likelihood contribution.
#' @param x A transition fit.
#' @param verb The calling verb's name.
#' @return The list `.latents_response_patterns()` returns; `vars` names the
#'   columns as `indicator@occasion`.
#' @noRd
.latents_sequence_patterns <- function(x, verb) {
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  frame <- .multilpa_model_frame(x)
  unit <- match(frame[[x$id]], x$group_values)
  occasions <- sort(unique(frame[[x$time]]))
  occasion <- match(frame[[x$time]], occasions)
  stopifnot("every row belongs to a fitted unit" = !anyNA(unit),
            "one row per unit and occasion" = !anyDuplicated(cbind(unit, occasion)))
  columns <- expand.grid(var = x$vars, occasion = seq_along(occasions),
                         stringsAsFactors = FALSE)
  wide <- Map(function(var, o) {
    value <- rep(NA_character_, length(x$group_values))
    rows <- occasion == o
    value[unit[rows]] <- as.character(frame[[var]][rows])
    value
  }, columns$var, columns$occasion)
  names(wide) <- sprintf("%s@%s", columns$var, occasions[columns$occasion])
  wide <- as.data.frame(wide, stringsAsFactors = FALSE, check.names = FALSE)
  log_likelihood <- unname(x$group_log_likelihood)
  stopifnot("one likelihood contribution per unit" = length(log_likelihood) == nrow(wide))
  kept <- which(rowSums(!is.na(wide)) > 0L)
  log_likelihood <- log_likelihood[kept]
  expected_of <- function(first, multinomial) {
    # Units with the same responses share one likelihood contribution, or the
    # sequences are not cells of one table.
    responses <- do.call(paste, c(unname(as.list(wide[kept, , drop = FALSE])), sep = "\r"))
    spread <- tapply(log_likelihood, responses, \(v) diff(range(v)))
    if (any(spread > 1e-8)) {
      stop(errorCondition(sprintf(paste(
        "%s() is not available for this fit: units with the same responses have",
        "different probabilities, so the sequences are not cells of one table."), verb),
        class = "latents_unsupported_fit_statistic", call = NULL))
    }
    as.vector(table(multinomial)[multinomial[first]]) * exp(log_likelihood[first])
  }
  .latents_tabulate_patterns(wide[kept, , drop = FALSE], levels[columns$var],
                             expected_of, x$n_parameters, names(wide))
}

#' Refuse a transition fit whose sequences are not cells of one table
#'
#' Covariates, known classes and clusters give units their own sequence
#' probabilities or make them dependent.
#' @param x A transition fit.
#' @param verb The calling verb's name.
#' @return `NULL`, invisibly; raises `latents_unsupported_fit_statistic`.
#' @noRd
.latents_require_sequence_fit <- function(x, verb) {
  a <- .lta_arguments(x)
  options <- c(
    "transition covariates" = length(a$transition_covariates %||% character()) > 0L,
    "initial covariates" = length(a$initial_covariates %||% character()) > 0L,
    "group covariates" = length(a$group_covariates %||% character()) > 0L,
    "direct effects" = length(a$direct_effects %||% character()) > 0L,
    "known classes" = !is.null(a$known_class) ||
      inherits(x, "multilpa_known_transitions"),
    "clusters" = !is.null(a$cluster))
  if (any(options)) {
    stop(errorCondition(sprintf(paste(
      "%s() is not available for this fit: with %s the units' sequences are not",
      "cells of one table."), verb, paste(names(options)[options], collapse = " and ")),
      class = "latents_unsupported_fit_statistic", call = NULL))
  }
  invisible(NULL)
}

#' The pattern table of a fit that is not a plain single-level one
#' @param x The fit.
#' @param verb The calling verb's name.
#' @return The list `.latents_response_patterns()` returns.
#' @noRd
.latents_calibrated_patterns <- function(x, verb) {
  if (identical(.latents_pattern_kind(x), "sequences")) {
    .latents_require_sequence_fit(x, verb)
    return(.latents_sequence_patterns(x, verb))
  }
  .latents_row_patterns(x)
}

#' How a bootstrap replicate of the pattern statistics is drawn and refitted
#'
#' A fit with membership covariates keeps them as observed and is refitted
#' with them; a transition fit keeps its units and occasions. Both refit from
#' the fit's own search. Other fits are drawn and refitted as
#' `.latents_fit_bootstrap()` always did.
#' @param x The fit.
#' @param data Its model frame.
#' @param arguments The `multilpa()` arguments of a fit without covariates.
#' @param controls From `.latents_refit_controls()`.
#' @return A list of two functions: `draw()` returns simulated data with the
#'   observed missing values, `refit(simulated)` the fit to them.
#' @noRd
.latents_fit_replicator <- function(x, data, arguments, controls) {
  kind <- .latents_pattern_kind(x)
  if (identical(kind, "sequences")) {
    return(list(
      draw = function() .lta_simulate(x, data),
      refit = function(simulated) {
        .lta_refit(x, simulated, n_starts = controls$n_starts,
                   max_iter = controls$max_iter, tol = controls$tol)
      }))
  }
  if (identical(kind, "covariates")) {
    membership <- .multilpa_membership_covariate_frame(x)
    needed <- c(x$profile_covariates, x$group_covariates)
    if (!all(needed %in% c(names(data), names(membership)))) {
      stop(errorCondition(paste(
        "goodness_of_fit(iter = ) cannot rebuild this fit's covariates (a factor",
        "or transformed covariate); the statistics are available with `iter = 0`."),
        class = c("latents_unsupported_bootstrap", "latents_bad_argument"), call = NULL))
    }
    frame <- cbind(data, membership[setdiff(names(membership), names(data))])
    refit_arguments <- c(
      .multilpa_simulation_refit_arguments(x, TRUE),
      controls[c("n_starts", "max_iter", "tol", "search", "n_screen", "screen_iter",
                 "acceleration", "select_start", "boundary")])
    return(list(
      draw = function() {
        .multilpa_carry_missingness(.multilpa_cov_simulate(x, frame), frame, x$vars)
      },
      refit = function(simulated) do.call(multilpa, c(list(data = simulated), refit_arguments))))
  }
  list(draw = function() .multilpa_carry_missingness(.multilpa_simulate(x), data, x$vars),
       refit = function(simulated) do.call(multilpa, c(list(data = simulated), arguments)))
}
