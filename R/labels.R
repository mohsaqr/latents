# Names and colours for the classes of a fitted model.
#
# A fit numbers its profiles (classes, states) and its group classes, and the
# numbers are their identity: every computation, every stored field and every
# internal table uses them. A name is a display property kept beside the
# numbers in `x$labelling` and put in where a result leaves the package: the
# tables of `get_results()` and of the verbs built on it, the printed
# summaries, and the legends, axes and colours of the plots. Nothing inside
# the package reads a name back.

#' Name the profiles or the group classes of a fitted model, and give them colours
#'
#' @description
#' `label_profiles()` gives names to the profiles of a fitted model (called
#' classes in a latent class, regression, or growth model), and
#' [label_groups()] gives names to the group classes of a two-level model. Both
#' functions also attach display colours so that tables, printed summaries, and
#' plots show names and colours instead of raw numbers. The underlying fit, its
#' estimates, and the order of its latent categories do not change.
#'
#' @details
#' Check the unlabelled fit first, for example with `get_results(x)` or
#' `plot_profiles(x)`, to see which number matches each profile. You can supply
#' `labels` in numeric order or as a named vector such as
#' `c("2" = "Engaged", "1" = "Disengaged")`. The names `profile_2`, `class_2`,
#' and `group_class_2` are also read as `2`.
#'
#' ## Output changes
#'
#' * Columns that identify a profile or group class (such as `profile`,
#'   `group_class`, `class`, `assigned_class`, `true_class`, `from`, `to`)
#'   store the assigned names as character strings.
#' * Comparisons that used integers on an unlabelled fit become character
#'   comparisons, such as `profile == "Engaged"`.
#' * Coefficient tables replace `profile_2` or `group_class_1` inside
#'   `outcome`, `term`, or `reference` with the assigned name.
#' * Profile-specific columns change their headers, so `posterior_profile_1`
#'   becomes `posterior_Engaged`.
#' * Parameter identifiers returned by `coef()`, `vcov()`, and `confint()` stay
#'   numbered, such as `profile_1`, while printing the fit lists the mapping.
#' * A noise component numbered `0` reads `"noise"`.
#' * Any unlabelled level keeps its numeric label.
#'
#' ## Colours and updates
#'
#' Without `colours`, plots select colours from the Okabe-Ito palette according
#' to profile size. With `colours`, each profile keeps its chosen colour in
#' every plot regardless of size.
#'
#' [align_labels()] reorders the stored names to match reordered profiles.
#' `summary()` and [diagnostics()] reflect stored labels on a labelled fit. New
#' fits from `update()`, enumeration, or bootstrap do not inherit labels
#' because their numbering is independent.
#'
#' For a model with `known_class` in [lpa()] or [lca()], naming profiles
#' applies to every known class at once, and known classes keep their column
#' values as names. Under `invariance = "none"`, each known class is a separate
#' mixture with its own numbering, so its profiles are not named.
#'
#' @param x A fitted model from this package, such as [lpa()], [lca()],
#'   [multilpa()], [multilca()], [lta()], [mixture_regression()], or a growth
#'   mixture. An additive model has no profiles to name, and a single-level model
#'   has no group classes to name. [label_groups()] does not accept a model with
#'   known classes.
#' @param labels A character vector with one name per profile or group class,
#'   ordered by their numbers or named by those numbers. The default is `NULL`,
#'   which keeps the existing names so you can update `colours` on its own.
#'   Supplying names changes how labels appear in outputs, and names must be
#'   distinct, not empty, and not formatted as numbers or `profile_1`. The words
#'   `"noise"`, `"stayers"`, `"common"`, `"all"`, `"shared"`, and `"overall"` are
#'   reserved.
#' @param colours A character vector with one colour per profile or group
#'   class, accepted by `grDevices::col2rgb()` and ordered or named in the same
#'   way as `labels`. The default is `NULL`, which keeps the current colours.
#'   Setting `colours` assigns a fixed colour to each profile or group class
#'   across plots. At least one of `labels` and `colours` must be given.
#' @return
#' The function returns `x` with the requested names and colours stored inside
#' it. The object class and the fitted estimates stay unchanged.
#' @seealso
#' [get_results()], [plot_profiles()], [align_labels()], `summary()`,
#' [diagnostics()]
#' @examples
#' set.seed(1)
#' scores <- data.frame(effort = c(rnorm(60, 0), rnorm(60, 3)),
#'                      interest = c(rnorm(60, 0), rnorm(60, 3)))
#' fit <- lpa(scores, c("effort", "interest"), n_profiles = 2, n_starts = 2)
#' get_results(fit)
#' named <- label_profiles(fit, c("Low", "High"),
#'                         colours = c("#D55E00", "#009E73"))
#' get_results(named)
#' @export
label_profiles <- function(x, labels = NULL, colours = NULL) {
  .latents_set_labelling(x, "profiles", labels, colours)
}

#' @rdname label_profiles
#' @export
label_groups <- function(x, labels = NULL, colours = NULL) {
  .latents_set_labelling(x, "groups", labels, colours)
}

#' How many profiles and group classes a fit has
#' @param x A fitted model.
#' @return A named integer vector: `profiles`, `groups`.
#' @noRd
.latents_label_counts <- function(x) {
  counts <- if (inherits(x, "multilpa_known_class")) {
    # The known classes are observed, not group classes of the model.
    c(x$n_profiles, 1L)
  } else if (inherits(x, "latents_growth_mixture")) {
    c(x$spec$n_classes, x$spec$n_cluster_classes %||% 1L)
  } else if (inherits(x, "latents_mixture_regression")) {
    c(x$spec$n_classes, x$spec$n_group_classes %||% 1L)
  } else if (inherits(x, c("latents_survival_mixture", "latents_joint_survival"))) {
    c(x$spec$n_classes, 1L)
  } else if (inherits(x, "multilpa_additive")) {
    c(0L, length(x$group_probabilities))
  } else if (inherits(x, "multilpa_cross_level")) {
    c(nrow(x$profile_means), length(x$group_probabilities))
  } else {
    c(x$n_profiles, x$n_group_classes)
  }
  stats::setNames(as.integer(counts), c("profiles", "groups"))
}

#' The one body of `label_profiles()` and `label_groups()`
#' @param x The fit.
#' @param level `"profiles"` or `"groups"`.
#' @param labels,colours The caller's values.
#' @return `x` with `x$labelling` updated.
#' @noRd
.latents_set_labelling <- function(x, level, labels, colours) {
  verb <- if (identical(level, "profiles")) "label_profiles()" else "label_groups()"
  what <- if (identical(level, "profiles")) "profile" else "group class"
  .latents_require(
    "`x` must be a fitted model of this package" =
      inherits(x, c(.latents_model_classes, "multilpa_known_class",
                    "latents_survival_mixture", "latents_joint_survival",
                    "multilpa_three_level")))
  if (inherits(x, "multilpa_known_class")) .latents_known_labelling(x, level)
  if (inherits(x, "multilpa_known_transitions") && identical(level, "groups")) {
    stop(errorCondition(paste(
      "`label_groups()` does not name known classes: they keep the values of",
      "their column."), class = "latents_bad_argument", call = NULL))
  }
  n <- .latents_label_counts(x)[[level]]
  if (identical(level, "profiles") && n < 1L) {
    stop(errorCondition(paste0(
      "`label_profiles()` needs a model with profiles; this model has group ",
      "classes only. Use `label_groups()`."),
      class = "latents_bad_argument", call = NULL))
  }
  if (identical(level, "groups") && n < 2L) {
    stop(errorCondition(paste0(
      "`label_groups()` needs a model with group classes; this model has ",
      "none. Use `label_profiles()`."),
      class = "latents_bad_argument", call = NULL))
  }
  if (is.null(labels) && is.null(colours)) {
    stop(errorCondition(sprintf("`%s` needs `labels`, `colours` or both.", verb),
                        class = "latents_bad_argument", call = NULL))
  }
  labelling <- x$labelling %||% list()
  if (!is.null(labels)) {
    labels <- .latents_by_number(labels, n, "labels", what)
    if (anyDuplicated(labels) || any(!nzchar(trimws(labels)))) {
      stop(errorCondition(sprintf(
        "`labels` must hold %d different, non-empty names.", n),
        class = "latents_bad_argument", call = NULL))
    }
    reserved <- grepl("^((group_)?class|profile)_[0-9]+$|^[0-9]+$", labels) |
      labels %in% c("noise", "stayers", "common", "all", "shared", "overall")
    if (any(reserved)) {
      stop(errorCondition(sprintf(
        "`labels` cannot use %s: the tables use it for something else.",
        paste(sprintf("\"%s\"", labels[reserved]), collapse = ", ")),
        class = "latents_bad_argument", call = NULL))
    }
    labelling[[level]] <- labels
  }
  if (!is.null(colours)) {
    colours <- .latents_by_number(colours, n, "colours", what)
    known <- vapply(colours, function(colour) {
      tryCatch({
        grDevices::col2rgb(colour)
        TRUE
      }, error = function(e) FALSE)
    }, logical(1))
    if (!all(known)) {
      stop(errorCondition(sprintf(
        "`colours` holds %s, which R does not read as a colour.",
        paste(sprintf("\"%s\"", colours[!known]), collapse = ", ")),
        class = "latents_bad_argument", call = NULL))
    }
    labelling[[paste0(level, "_colours")]] <- colours
  }
  x$labelling <- labelling
  x
}

#' Refuse what cannot be named on a fit with known classes
#'
#' The known classes are named by the values of their column. The profiles
#' can be named when they are the same profiles in every known class, which
#' they are unless `invariance = "none"`: there each known class is a mixture
#' of its own, and profile 1 of one known class has nothing to do with
#' profile 1 of another, so one name per number would name different
#' profiles alike.
#' @param x A `multilpa_known_class` fit.
#' @param level `"profiles"` or `"groups"`.
#' @return `NULL`, invisibly, or `latents_bad_argument`.
#' @noRd
.latents_known_labelling <- function(x, level) {
  if (identical(level, "groups")) {
    stop(errorCondition(sprintf(paste0(
      "`label_groups()` names group classes, and a fit with known classes has ",
      "none: its known classes are named by the values of `%s`. Recode that ",
      "column to rename them, or use `label_profiles()` for the profiles."),
      x$known_class$variable), class = "latents_bad_argument", call = NULL))
  }
  if (identical(x$invariance, "none")) {
    stop(errorCondition(paste0(
      "Under `invariance = \"none\"` every known class is a separate mixture, ",
      "numbered on its own: profile 1 of one known class is not profile 1 of ",
      "another, so a name per profile number would give different profiles ",
      "one name. Fit each known class with lpa() or lca() and name its ",
      "profiles there, or name the profiles of a fit with shared profiles ",
      "(\"full\", \"measurement\" or \"means\")."),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' A vector with one value per class, in the order of the class numbers
#'
#' @param values The caller's vector, unnamed (then in order) or named by the
#'   class numbers (`"2"`, `"profile_2"`, `"class_2"`, `"group_class_2"`).
#' @param n Number of classes.
#' @param argument The argument's name, for messages.
#' @param what `"profile"` or `"group class"`, for messages.
#' @return An unnamed character vector of length `n`.
#' @noRd
.latents_by_number <- function(values, n, argument, what) {
  refuse <- function(text) stop(errorCondition(text, class = "latents_bad_argument",
                                               call = NULL))
  if (!is.character(values) || anyNA(values) || length(values) != n) {
    refuse(sprintf(
      "`%s` must be a character vector with one value per %s: this model has %d, and %s was given.",
      argument, what, n,
      if (is.character(values)) sprintf("a vector of %d", length(values)) else
        sprintf("an object of class `%s`", class(values)[[1L]])))
  }
  given <- names(values)
  if (is.null(given)) return(unname(values))
  readable <- grepl("^(((group_)?class|profile)_)?[0-9]+$", given)
  number <- rep(NA_integer_, length(given))
  number[readable] <- as.integer(sub("^((group_)?class|profile)_", "", given[readable]))
  if (!all(readable) || !setequal(number, seq_len(n))) {
    refuse(sprintf(
      "The names of `%s` must be the numbers 1 to %d, each once (as \"1\" or \"profile_1\"); they are %s.",
      argument, n, paste(sprintf("\"%s\"", given), collapse = ", ")))
  }
  unname(values[order(number)])
}

#' The names and colours stored for an object, or `NULL`
#'
#' A fit holds its own; a diagnostics result speaks for the fit it holds.
#' @param x Any object of the package.
#' @return The `labelling` list (`profiles`, `groups`, `profiles_colours`,
#'   `groups_colours`, each possibly absent), or `NULL`.
#' @noRd
.latents_labelling <- function(x) {
  if (!is.list(x)) return(NULL)
  labelling <- x$labelling %||% (if (is.list(x$fit)) x$fit$labelling)
  if (length(labelling) == 0L) NULL else labelling
}

#' The same object without its names: what internal code reads tables from
#' @noRd
.latents_unlabelled <- function(x) {
  if (!is.null(x$labelling)) x$labelling <- NULL
  x
}

#' The display names of a level's classes
#'
#' @param x The fit.
#' @param level `"profiles"` or `"groups"`.
#' @param default The names of an unlabelled fit, one per class.
#' @return The given names if the level is labelled and they are as many as
#'   `default`; `default` otherwise.
#' @noRd
.latents_names <- function(x, level, default) {
  given <- .latents_labelling(x)[[level]]
  if (is.null(given) || length(given) != length(default)) default else given
}

#' The colours of a level's classes
#' @param x The fit.
#' @param level `"profiles"` or `"groups"`.
#' @param default The colours of an unlabelled fit, one per class.
#' @return The given colours if the level has them and they are as many as
#'   `default`; `default` otherwise.
#' @noRd
.latents_colours <- function(x, level, default) {
  given <- .latents_labelling(x)[[paste0(level, "_colours")]]
  if (is.null(given) || length(given) != length(default)) default else given
}

#' Reorder the names with the classes
#'
#' @param x The fit.
#' @param level `"profiles"` or `"groups"`.
#' @param order The permutation applied to the classes: new class `k` is old
#'   class `order[k]`.
#' @return `x` with that level's names and colours permuted.
#' @noRd
.latents_permute_labelling <- function(x, level, order) {
  fields <- intersect(c(level, paste0(level, "_colours")), names(x$labelling))
  x$labelling[fields] <- lapply(x$labelling[fields], function(values) {
    if (length(values) == length(order)) values[order] else values
  })
  x
}

# Columns that identify a class. `profiles` and `groups` name their level;
# what `either` holds is said by the row's `level` or `assignment`; `text`
# holds parameter names with a class name inside.
.latents_id_columns <- list(
  profiles = c("profile", "from", "to", "previous"),
  groups = "group_class",
  either = c("class", "assigned_class", "true_class", "reference_class", "assigned"),
  text = c("outcome", "term", "reference"))

#' Put the names into a result on its way out of the package
#'
#' @param result A data frame, or a list of them (as `what = "all"` returns);
#'   anything else is returned as it is.
#' @param x The object the result describes.
#' @param what The table's name; the caller's `data` and the `assignments`
#'   beside them stay plain data frames. A list is named by its tables.
#' @return `result`, its class-identifying columns holding the names. An
#'   object without names returns `result` untouched.
#' @noRd
.latents_relabel <- function(result, x, what = NULL) {
  labelling <- .latents_labelling(x)
  if (is.null(labelling$profiles) && is.null(labelling$groups)) {
    return(.latents_unmark_data(.latents_result(result, what)))
  }
  labelling$stayer <- match("stayers", names(x$group_probabilities %||%
                                                x$fit$group_probabilities))
  .latents_unmark_data(.latents_result(.latents_relabel_with(result, labelling), what))
}

#' @noRd
.latents_relabel_with <- function(result, labelling) {
  if (is.data.frame(result)) return(.latents_relabel_frame(result, labelling))
  if (is.list(result) && !is.object(result)) {
    return(lapply(result, .latents_relabel_with, labelling = labelling))
  }
  result
}

#' @noRd
.latents_relabel_frame <- function(frame, labelling) {
  ids <- .latents_id_columns
  # The caller's own columns keep their names and values, whatever they are
  # called.
  own <- names(frame) %in% attr(frame, "latents_data_columns", exact = TRUE)
  described <- names(frame)[!own]
  # Which rows speak of group classes, for the columns that can hold either.
  said <- intersect(c("level", "assignment"), described)
  said <- if (length(said) > 0L) frame[[said[[1L]]]]
  group_rows <- if (is.null(said)) rep(FALSE, nrow(frame)) else
    as.character(said) %in% c("groups", "group", "group_class")
  present <- intersect(unlist(ids, use.names = FALSE), described)
  # A wide column of one class, "posterior_profile_2", is headed by the name.
  names(frame)[!own] <- .latents_wide_names(described, labelling)
  frame[present] <- lapply(present, function(name) {
    values <- frame[[name]]
    if (is.character(values)) return(.latents_swap_tokens(values, labelling))
    if (!is.numeric(values) || name %in% ids$text) return(values)
    is_group <- if (name %in% ids$groups) rep(TRUE, length(values)) else
      if (name %in% ids$either) group_rows else rep(FALSE, length(values))
    # A column no row of which has a labelled level keeps its numbers.
    labelled <- (any(is_group) && !is.null(labelling$groups)) ||
      (any(!is_group) && !is.null(labelling$profiles))
    if (!labelled) return(values)
    .latents_number_names(values, is_group, labelling)
  })
  frame
}

#' The names of wide class columns, with the class's name for its number
#' @param columns Column names.
#' @param labelling The names.
#' @return `columns`, where `posterior_profile_2`, `probability_class_2` or
#'   `posterior_group_class_2` reads `posterior_<name>` for a labelled level.
#' @noRd
.latents_wide_names <- function(columns, labelling) {
  swap <- function(columns, pattern, names) {
    if (is.null(names)) return(columns)
    wide <- grepl(pattern, columns)
    # The pattern ends in digits, so every matched column has a number.
    number <- as.integer(sub("^.*_", "", columns[wide]))
    known <- number >= 1L & number <= length(names)
    columns[wide][known] <- paste0(sub(pattern, "\\1", columns[wide][known]),
                                   names[number[known]])
    columns
  }
  columns <- swap(columns, "^(posterior_|probability_)group_class_[0-9]+$", labelling$groups)
  swap(columns, "^(posterior_|probability_)(profile|class)_[0-9]+$", labelling$profiles)
}

#' Class numbers as names
#' @param values Integer class numbers; 0 is a noise component.
#' @param is_group Whether each value is a group class.
#' @param labelling The names.
#' @return A character vector: the name where the level is labelled and has
#'   that number, the number as text otherwise.
#' @noRd
.latents_number_names <- function(values, is_group, labelling) {
  named <- as.character(values)
  named[!is.na(values) & values == 0 & !is_group] <- "noise"
  swap <- function(rows, names) {
    if (is.null(names)) return(named)
    hit <- rows & !is.na(values) & values >= 1 & values <= length(names) &
      values == round(values)
    named[hit] <- names[values[hit]]
    named
  }
  named <- swap(!is_group, labelling$profiles)
  swap(is_group, labelling$groups)
}

#' Replace `profile_k`, `class_k` and `group_class_k` inside text by names
#' @param values A character vector.
#' @param labelling The names.
#' @return `values` with every such name of a labelled level replaced.
#' @noRd
.latents_swap_tokens <- function(values, labelling) {
  swap <- function(values, pattern, names) {
    if (is.null(names)) return(values)
    known <- !is.na(values)
    hits <- gregexpr(pattern, values[known], perl = TRUE)
    regmatches(values[known], hits) <- lapply(regmatches(values[known], hits), function(found) {
      number <- as.integer(sub("^.*_", "", found))
      ifelse(number >= 1L & number <= length(names), names[pmin(pmax(number, 1L), length(names))],
             found)
    })
    values
  }
  # Group classes first: "group_class_2" also ends in "class_2".
  values <- swap(values, "(?<![A-Za-z0-9_.])group_class_[0-9]+(?![A-Za-z0-9_])", labelling$groups)
  values <- swap(values, "(?<![A-Za-z0-9_.])(?:profile|class)_[0-9]+(?![A-Za-z0-9_])",
                 labelling$profiles)
  if (!is.null(labelling$groups) && isTRUE(labelling$stayer >= 1L)) {
    values[!is.na(values) & values == "stayers"] <- labelling$groups[[labelling$stayer]]
  }
  values
}
