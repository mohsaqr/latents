# Known classes in lta(): an observed grouping of the units (gender, cohort,
# treatment arm) with its own initial and transition probabilities, Mplus's
# KNOWNCLASS in a latent transition model (User's Guide example 8.13).
#
# A unit i of known class h has the likelihood
#
#   P(h) sum over paths s of P(s_1 | h) prod_t P(s_t | s_(t-1), h)
#     prod_t f(y_it | s_t),
#
# the measurement f shared by every known class and occasion, the initial and
# transition probabilities free in every known class, and P(h) the observed
# proportion, whose multinomial term Mplus includes in its log likelihood and
# whose H - 1 logits it counts. This is lta()'s model with group classes whose
# membership is observed: a group-level log density of 0 for the unit's own
# known class and -Inf for the others (as R/known-class.R does for lpa() and
# lca()) fixes every unit's group class, the group-class shares settle at the
# observed proportions, and the homogeneous engine's E-step, M-step, scores
# and information fit and describe the model without a parallel estimator.
#
# The fit is a `multilpa_known_transitions`, a `multilpa_transitions` whose
# group classes are the known classes: every table that speaks of a group
# class says `known_class` (holding the column's values) instead, and the
# group-level classification tables, which describe an observed class, are
# left out.

#' Validate `known_class` for lta()
#'
#' @param known_class `NULL`, or the known-class column.
#' @param data The caller's data.
#' @param vars,id,time The indicator, unit and occasion columns.
#' @param options Named flags of the options a known-class fit does not take.
#' @return `NULL`, invisibly; raises `latents_bad_argument` or
#'   `latents_bad_data`.
#' @noRd
.lta_known_check <- function(known_class, data, vars, id, time, options) {
  if (is.null(known_class)) return(invisible(NULL))
  if (any(options)) {
    stop(errorCondition(sprintf(paste(
      "`known_class` is fitted with the homogeneous first-order transition model",
      "and is not combined with %s."), paste(names(options)[options], collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  known <- .latents_known_classes(data, vars, known_class)
  if (known_class %in% c(id, time)) {
    stop(errorCondition(sprintf(paste(
      "`known_class` (`%s`) is also the `id` or `time` column; a column is one",
      "or the other."), known_class), class = "latents_bad_data", call = NULL))
  }
  units <- data[[id]]
  first <- !duplicated(units)
  varying <- known$index[first][match(units, units[first])] != known$index
  if (any(varying)) {
    stop(errorCondition(sprintf(paste(
      "`known_class` column `%s` varies within %d units of `%s` (for example",
      "%s); a unit's known class must be the same at every occasion."), known_class,
      length(unique(units[varying])), id, format(utils::head(unique(units[varying]), 1L))),
      class = "latents_bad_data", call = NULL))
  }
  invisible(NULL)
}

#' The known class of every unit, in the order of the fit's groups
#'
#' @param known_class `NULL`, or the known-class column (already validated
#'   by `.lta_known_check()`).
#' @param data The caller's data.
#' @param groups The units, as `.multilpa_prepare_groups()` returns them.
#' @param n_profiles The number of profiles.
#' @param informative One logical per row of `data`: whether the row has an
#'   observed indicator.
#' @return `NULL` without known classes; otherwise a list: `variable`,
#'   `levels`, `index` (one known class per unit), `counts`, `proportions`.
#'   Raises `latents_bad_data` for a known class with no more units with an
#'   observed indicator than profiles (a unit with none, kept under
#'   `missing = "fiml"`, says nothing about its known class's probabilities).
#' @noRd
.lta_known_attach <- function(known_class, data, groups, n_profiles, informative) {
  if (is.null(known_class)) return(NULL)
  known <- .latents_known_classes(data, character(), known_class)
  index <- known$index[match(seq_len(groups$n), groups$index)]
  counts <- tabulate(index, length(known$levels))
  observed <- seq_len(groups$n) %in% groups$index[informative]
  informed <- tabulate(index[observed], length(known$levels))
  short <- informed <= n_profiles
  if (any(short)) {
    stop(errorCondition(sprintf(paste(
      "Known class %s of `%s` has %s %s with an observed indicator, too few for its",
      "own initial and transition probabilities over %d profiles; a known class",
      "needs more such units than profiles. Merge it with another."),
      paste(sprintf("`%s`", known$levels[short]), collapse = ", "), known_class,
      paste(informed[short], collapse = ", "),
      if (sum(informed[short]) == 1L) "unit" else "units",
      n_profiles), class = "latents_bad_data", call = NULL))
  }
  list(variable = known_class, levels = known$levels, index = index,
       counts = stats::setNames(counts, known$levels),
       proportions = stats::setNames(counts / sum(counts), known$levels))
}

#' A known-class start from a one-group-class start
#'
#' Every known class starts from the same initial and transition
#' probabilities; the group-class shares are the observed proportions, and
#' the group-level log density fixes each unit's known class.
#' @param initial Starting values with one group class.
#' @param known The known classes from `.lta_known_attach()`.
#' @return The starting values with one group class per known class.
#' @noRd
.lta_known_start <- function(initial, known) {
  n_known <- length(known$levels)
  n_profiles <- ncol(initial$initial_probabilities)
  initial$initial_probabilities <- matrix(initial$initial_probabilities[1L, ], n_known,
                                          n_profiles, byrow = TRUE)
  initial$transition_probabilities <- array(initial$transition_probabilities[, , 1L],
                                            c(n_profiles, n_profiles, n_known))
  initial$group_probabilities <- unname(known$proportions)
  initial$group_log_density <- .latents_known_mask(known$index, n_known)
  initial
}

#' Mark a fitted transition model as one with known classes
#'
#' @param fit The `multilpa_transitions` fit.
#' @param data The caller's data.
#' @param known_class The known-class column.
#' @return The fit, of class `multilpa_known_transitions`, with `known_class`
#'   and its group classes named after the known classes for the plots.
#' @noRd
.lta_known_finish <- function(fit, data, known_class) {
  groups <- .multilpa_prepare_groups(data[[fit$id]])
  known <- .lta_known_attach(known_class, data, groups, fit$n_profiles, fit$informative)
  stopifnot("the groups are the fit's" = identical(groups$ids, fit$group_ids),
            "every unit is in its own known class" =
              identical(as.integer(fit$group_classes), as.integer(known$index)))
  fit$known_class <- known
  fit$known_log_likelihood <- .latents_known_log_likelihood(known$counts)
  class(fit) <- c("multilpa_known_transitions", class(fit))
  fit$labelling$groups <- sprintf("%s = %s", known_class, known$levels)
  fit
}

#' A table of a known-class transition fit as the caller reads it
#'
#' The group-class column becomes `known_class`, holding the known classes'
#' values; `group_class_probability` becomes `known_class_proportion`; rows
#' describing the classification of the group classes (an observed class)
#' are left out.
#' @param table A data frame from the `multilpa_transitions` method.
#' @param x The fit.
#' @return The data frame.
#' @noRd
.lta_known_table <- function(table, x) {
  if (!is.data.frame(table)) return(table)
  levels <- x$known_class$levels
  labels <- x$labelling$groups
  if ("level" %in% names(table) && any(table$level %in% c("groups", "group"))) {
    kept <- !table$level %in% c("groups", "group")
    table <- table[kept, , drop = FALSE]
    row.names(table) <- NULL
  }
  if ("group_class" %in% names(table)) {
    values <- table$group_class
    number <- if (is.numeric(values)) as.integer(values) else
      match(as.character(values), c(labels, sprintf("group_class_%d", seq_along(levels))))
    number <- ((number - 1L) %% length(levels)) + 1L
    stopifnot("every group class is a known class" = !anyNA(number[!is.na(values)]))
    # A unit without an observed indicator has no reported group class, but
    # its known class is observed: it is read from the unit.
    unit <- if (x$id %in% names(table))
      match(as.character(table[[x$id]]), as.character(x$group_ids)) else NULL
    if (!is.null(unit)) number[is.na(number)] <- x$known_class$index[unit[is.na(number)]]
    table$group_class <- levels[number]
    names(table)[names(table) == "group_class"] <- "known_class"
  }
  names(table)[names(table) == "group_class_probability"] <- "known_class_proportion"
  table
}

#' `"known_classes"`: the known classes and their units
#' @param x A known-class transition fit.
#' @return A data frame.
#' @noRd
.lta_known_classes_table <- function(x) {
  data.frame(known_class = x$known_class$levels, n = unname(x$known_class$counts),
             proportion = unname(x$known_class$proportions), stringsAsFactors = FALSE)
}

#' @noRd
#' @export
get_results.multilpa_known_transitions <- function(x, what = NULL, ...) {
  if (identical(what, "known_classes")) return(.lta_known_classes_table(x))
  result <- NextMethod()
  # `"data"` is the caller's data as given: a column of theirs named
  # `group_class` (the known class itself, say) is theirs, not the fit's.
  if (identical(what, "data")) return(result)
  if (is.data.frame(result)) return(.lta_known_table(result, x))
  tables <- lapply(result, .lta_known_table, x = x)
  if ("data" %in% names(result)) tables["data"] <- result["data"]
  if (identical(what, "all")) tables <- c(tables, list(known_classes = .lta_known_classes_table(x)))
  tables
}

#' @noRd
#' @export
as.data.frame.multilpa_known_transitions <- function(x, row.names = NULL, optional = FALSE,
                                                     ...) {
  .lta_known_table(NextMethod(), x)
}

#' @noRd
#' @export
print.multilpa_known_transitions <- function(x, rows = 20L, ...) {
  cat(sprintf(paste("Latent transition model with known classes: %d profiles, %d known",
                    "classes of `%s` (%s)\n"), x$n_profiles, length(x$known_class$levels),
              x$known_class$variable, paste(x$known_class$levels, collapse = ", ")))
  cat(sprintf("%d observations in %d units, up to %d occasions (%s)\n",
              x$n_observations, x$n_groups, x$n_occasions,
              if (isTRUE(x$balanced)) "balanced" else
                sprintf("unbalanced, %s grid", x$occasions)))
  cat(paste("Initial and transition probabilities free in every known class;",
            "measurement shared\n"))
  cat(sprintf(paste("Log likelihood: %.6f (known classes' own term %.3f included);",
                    "%d parameters; BIC: %.4f\n"), x$log_likelihood, x$known_log_likelihood,
              x$n_parameters, x$bic_groups))
  cat(sprintf("Converged: %s after %d iterations; best of %d starts\n",
              x$converged, x$iterations, nrow(x$starts)))
  cat("\n")
  print(utils::head(get_results(x, "transitions"), rows), row.names = FALSE)
  cat("\nEvery table: get_results(x, what = ), or get_results(x, \"all\"); plot(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.multilpa_known_transitions <- function(object, ...) {
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  structure(list(fit = object, tables = get_results(object, "all")),
            class = "summary_multilpa_known_transitions")
}

#' @noRd
#' @export
print.summary_multilpa_known_transitions <- function(x, rows = 10L, ...) {
  print(x$fit, rows = rows)
  shown <- intersect(c("known_classes", "initial", "transitions", "responses", "profiles",
                       "information_criteria"), names(x$tables))
  invisible(lapply(shown, function(name) {
    cat(sprintf("\n%s\n", name))
    print(utils::head(x$tables[[name]], rows), row.names = FALSE)
  }))
  invisible(x)
}
