# three_step() and r3step() on a fit with known classes (R/known-class.R).
#
# The classification errors are pooled over the known classes: one matrix
# D[t, s] = sum_i p_it 1(W_i = s) / sum_i p_it over every classified unit of
# every known class, with p_it the unit's posterior under its own known class
# and W_i its most likely profile. That is the matrix whose inverse Mplus's
# BCH weights use under KNOWNCLASS (SAVEDATA: SAVE = BCHWEIGHTS; Mplus 9.1.1
# refuses its automatic BCH, DU3STEP, DE3STEP and R3STEP with more than one
# class variable), and the matrix whose logits a manual three-step model fixes
# (Asparouhov & Muthen, 2014). The errors of the separate known classes
# differ, so weights conditioned on the known class would differ; no
# reference program computes those, and they are not offered.
#
# With the errors pooled, the known-class fit enters the existing step three
# as one set of units: the views' posteriors stacked in the data's row order.
# The estimates by known class are the same step three on the units of one
# known class, with the pooled errors held as those of step one, exactly as
# units without the outcome are handled (`pieces$step_one`).
#
# Asparouhov, T., & Muthen, B. (2014). Auxiliary variables in mixture
# modeling: Using the BCH method in Mplus to estimate a distal outcome model
# and an arbitrary secondary model. Mplus Web Notes, 21.

#' Refuse what a known-class three-step analysis does not take
#'
#' @param level The matched `level`.
#' @param step_one The matched `step_one`.
#' @param by_group_class The caller's `by_group_class` ([r3step()] only).
#' @return `NULL`, invisibly; `latents_bad_argument` for `level = "groups"`
#'   or `by_group_class = TRUE`, `latents_unsupported_three_step` for
#'   `step_one = "estimated"`.
#' @noRd
.latents_known_three_step_check <- function(level, step_one, by_group_class = FALSE) {
  if (!identical(level, "individuals")) {
    stop(errorCondition(paste(
      "A fit with known classes has no group classes: its known classes are",
      "observed, so `level = \"groups\"` does not apply. The outcome is related",
      "to the profiles, and the result also gives them in every known class."),
      class = "latents_bad_argument", call = NULL))
  }
  if (isTRUE(by_group_class)) {
    stop(errorCondition(paste(
      "`by_group_class = TRUE` gives the group classes of a two-level fit their",
      "own intercepts, and the known classes are observed, not group classes.",
      "Add an indicator of the known class to `covariates` to let membership",
      "differ between the known classes."),
      class = "latents_bad_argument", call = NULL))
  }
  if (identical(step_one, "estimated")) {
    stop(errorCondition(paste(
      "`step_one = \"estimated\"` is not available for a fit with known classes:",
      "it would differentiate the pooled classification errors with respect to",
      "the joint model's parameters, which is not implemented. Use",
      "`step_one = \"fixed\"`."),
      class = "latents_unsupported_three_step", call = NULL))
  }
  invisible(NULL)
}

#' Refuse an outcome that helped define the classes or is the known class
#' @param x A known-class fit.
#' @param outcome The outcome's name.
#' @return `NULL`, invisibly, or `latents_bad_outcome`.
#' @noRd
.latents_known_check_outcome <- function(x, outcome) {
  if (outcome %in% .multilpa_measured_items(x)) {
    stop(errorCondition(sprintf(
      "`%s` helped define the fitted classes, so it is not a distal outcome.",
      outcome), class = c("multilpa_indicator_reused", "latents_bad_outcome"),
      call = NULL))
  }
  if (identical(outcome, x$known_class$variable)) {
    stop(errorCondition(sprintf(paste(
      "`%s` is the known class of the fit, a class variable of the model, not a",
      "distal outcome; its relation to the profiles is",
      "get_results(x, \"profile_probabilities\")."), outcome),
      class = "latents_bad_outcome", call = NULL))
  }
  invisible(NULL)
}

#' Refuse a covariate that helped define the classes
#' @param x A known-class fit.
#' @param covariates The covariate names.
#' @return `NULL`, invisibly, or `latents_bad_covariate`.
#' @noRd
.latents_known_check_covariates <- function(x, covariates) {
  reused <- intersect(covariates, .multilpa_measured_items(x))
  if (length(reused) > 0L) {
    stop(errorCondition(sprintf(
      "Measurement indicator(s) %s already helped define the fitted classes and cannot be used as external predictors.",
      paste(sprintf("`%s`", reused), collapse = ", ")),
      class = c("multilpa_indicator_reused", "latents_bad_covariate"), call = NULL))
  }
  invisible(NULL)
}

#' The classified units of every known class, as step three takes them
#'
#' Each known class's view gives its units' posteriors under that known
#' class; stacked in the data's row order they are the units of one pooled
#' step three. A known-class fit has no `id`, so every unit is its own
#' independent unit.
#' @param x A known-class fit with shared profiles.
#' @return A list as `.multilpa_level_assignments()` returns, plus `known`,
#'   the known class of each unit (its number).
#' @noRd
.latents_known_three_step_pieces <- function(x) {
  stopifnot("`x` must be a known-class fit with shared profiles" =
              inherits(x, "multilpa_known_class") && !identical(x$invariance, "none"))
  rows <- split(seq_along(x$known_class$index), x$known_class$index)
  parts <- lapply(seq_along(x$views), function(class) {
    own <- .multilpa_level_assignments(x$views[[class]], "individuals")
    list(posteriors = unname(own$posteriors), modal = own$modal,
         kept = rows[[class]][own$kept], known = rep(class, length(own$kept)))
  })
  kept <- unlist(lapply(parts, `[[`, "kept"), use.names = FALSE)
  in_order <- order(kept)
  kept <- kept[in_order]
  stopifnot("every classified unit enters once" = !anyDuplicated(kept))
  list(posteriors = do.call(rbind, lapply(parts, `[[`, "posteriors"))[in_order, , drop = FALSE],
       modal = unlist(lapply(parts, `[[`, "modal"), use.names = FALSE)[in_order],
       units = kept, group_index = seq_along(kept), n_classes = x$n_profiles,
       kept = kept, weights = NULL,
       known = unlist(lapply(parts, `[[`, "known"), use.names = FALSE)[in_order])
}

#' Check that `data` is the known-class fit's data, row by row
#'
#' The known-class column, when `data` has it, must be the fit's; each known
#' class's rows are checked against its view as an ordinary fit's are. Where
#' the columns cannot establish the order, one warning is raised, not one per
#' known class.
#' @param x A known-class fit.
#' @param data The caller's data.
#' @return `NULL`, invisibly; `latents_bad_inference_data` otherwise.
#' @noRd
.latents_known_check_data <- function(x, data) {
  .multilpa_check_row_count(x, data)
  variable <- x$known_class$variable
  if (variable %in% names(data) &&
      !identical(as.character(data[[variable]]), as.character(x$known_class$values))) {
    stop(errorCondition(sprintf(paste(
      "`data` is not in the order the model was fitted in: `%s` disagrees with",
      "the fit's known classes row by row."), variable),
      class = "latents_bad_inference_data", call = NULL))
  }
  rows <- split(seq_along(x$known_class$index), x$known_class$index)
  unverified <- list()
  lapply(seq_along(x$views), function(class) {
    withCallingHandlers(
      .multilpa_check_alignment(x$views[[class]], data[rows[[class]], , drop = FALSE]),
      latents_unverified_alignment = function(condition) {
        unverified[[length(unverified) + 1L]] <<- condition
        invokeRestart("muffleWarning")
      })
  })
  if (length(unverified) > 0L) warning(unverified[[1L]])
  invisible(NULL)
}

#' Raise a step-three condition with the known class it arose in
#' @param label The known class's label.
#' @param code The step three of that known class.
#' @return The value of `code`.
#' @noRd
.latents_known_within <- function(label, code) {
  prefix <- function(condition) {
    condition$message <- sprintf("Known class `%s`: %s", label, conditionMessage(condition))
    condition$call <- NULL
    condition
  }
  withCallingHandlers(code,
    warning = function(condition) {
      warning(prefix(condition))
      invokeRestart("muffleWarning")
    },
    error = function(condition) stop(prefix(condition)))
}

#' three_step() on a known-class fit: pooled, then in every known class
#'
#' The first rows (`known_class` `NA`) relate the outcome to the profiles
#' over every unit; the next ones repeat step three on the units of each known
#' class, with the classification errors pooled over the known classes as
#' those of step one. The ML model has rows over every unit only: within a
#' known class it would also need that class's sizes, the model's or the
#' average posteriors there, a choice not made here.
#' @param x A known-class fit.
#' @param pieces,values The analysed units and their outcome.
#' @param categories The category labels, or `NULL`.
#' @param method The matched method.
#' @param outcome The outcome's name, for messages.
#' @param estimate A function of units, outcome and categories returning the
#'   step-three table.
#' @return One `latents_table` with a leading `known_class` column.
#' @noRd
.latents_known_three_step <- function(x, pieces, values, categories, method, outcome,
                                      estimate) {
  pooled <- estimate(pieces, values, categories)
  levels <- x$known_class$levels
  step_one <- pieces$step_one %||%
    pieces[intersect(c("posteriors", "modal", "weights", "kept"), names(pieces))]
  blocks <- if (identical(method, "ml")) list() else lapply(seq_along(levels), function(class) {
    inside <- pieces$known == class
    label <- levels[[class]]
    if (!any(inside)) {
      stop(errorCondition(sprintf(paste(
        "Known class `%s` has no classified unit with the outcome, so its",
        "profiles cannot be compared on `%s`."), label, outcome),
        class = "latents_bad_outcome", call = NULL))
    }
    own <- pieces
    own$step_one <- step_one
    own <- .multilpa_subset_pieces(own, inside)
    own_values <- values[inside]
    own_categories <- categories
    if (!is.null(categories)) {
      analysed <- .multilpa_step_categories(own_values, categories, outcome,
                                            sprintf(" of known class `%s`", label))
      own_values <- analysed$values
      own_categories <- analysed$categories
    }
    .latents_known_within(label, estimate(own, own_values, own_categories))
  })
  tables <- c(list(pooled), blocks)
  labels <- c(NA_character_, levels[seq_along(blocks)])
  rows <- do.call(rbind, lapply(seq_along(tables), function(index) {
    frame <- as.data.frame(tables[[index]])
    cbind(data.frame(known_class = rep(labels[[index]], nrow(frame)),
                     stringsAsFactors = FALSE), frame)
  }))
  kept <- setdiff(names(attributes(pooled)),
                  c("names", "row.names", "class", "level", "title", "display"))
  attributes(rows)[kept] <- attributes(pooled)[kept]
  title <- paste0(attr(pooled, "title"),
                  "\nClassification errors pooled over the known classes",
                  if (length(blocks) > 0L) "; a blank known class is every unit" else "")
  .latents_table(rows, attr(pooled, "level"), title,
                 c(list(.latents_column("Known class", "known_class", "text")),
                   attr(pooled, "display")))
}
