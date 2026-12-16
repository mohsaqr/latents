# Names and colours for the classes of a fitted model.
#
# A fit numbers its profiles (classes, states) and its group classes, and the
# numbers are their identity: every computation, every stored field and every
# internal table uses them. A name is a display property kept beside the
# numbers in `x$labelling` and put in where a result leaves the package: the
# tables of `get_results()` and of the verbs built on it, the printed
# summaries, and the legends, axes and colours of the plots. Nothing inside
# the package reads a name back.

#' Name the profiles or the group classes of a fitted model, and give them
#' colours
#'
#' @description
#' A fitted model numbers its latent categories: `profile` 1, 2, ... (called
#' classes in a latent class, regression or growth model) and, in a two-level
#' model, `group_class` 1, 2, .... `label_profiles()` gives the profiles
#' names and `label_groups()` gives the group classes names. Every table,
#' printed summary and plot of the returned fit then shows the names in place
#' of the numbers, and each plot draws a profile in the colour given to it.
#'
#' The names are for display. The fit itself is unchanged: the same
#' estimates, the same order of the profiles, the same numbers behind the
#' names.
#'
#' @details
#' Which number is which profile is read from the unlabelled fit, for example
#' from `get_results(x)` or `plot_profiles(x)`. `labels` is then given in
#' that order, or as a named vector whose names are the numbers, which does
#' not depend on the order it is written in:
#' `c("2" = "Engaged", "1" = "Disengaged")`. The names `profile_2`, `class_2`
#' and `group_class_2` are read as the number 2.
#'
#' On a labelled fit:
#' * a column that identifies a profile or a group class (`profile`,
#'   `group_class`, `class`, `assigned_class`, `true_class`, `from`, `to`,
#'   ...) holds the names, as character. Where such a column held integers
#'   it is character on a labelled fit, so a comparison such as
#'   `profile == 1` is written `profile == "Engaged"`;
#' * a name such as `profile_2` or `group_class_1` inside the `outcome`,
#'   `term` or `reference` of a coefficient table is replaced by the name;
#' * a column of one profile is headed by its name: `posterior_profile_1`
#'   becomes `posterior_Engaged`;
#' * `coef()`, `vcov()` and `confint()` keep the numbered parameter names
#'   (`profile_1`), which are identifiers; printing the fit lists which
#'   number has which name;
#' * a noise component, which the tables number 0, reads `"noise"`;
#' * a level that was not labelled keeps its numbers.
#'
#' Without `colours`, plots choose colours as they do for an unlabelled fit,
#' from the Okabe-Ito palette by size of the profile. With `colours`, a
#' profile has its colour in every plot whatever its size.
#'
#' [align_labels()] reorders the names with the profiles. `summary()` and
#' [diagnostics()] of a labelled fit are labelled. A new fit (from
#' `update()`, an enumeration or a bootstrap) is not: the numbering of a new
#' fit is its own.
#'
#' A fit with known classes (`lpa()` or `lca()` with `known_class`) names its
#' profiles in every known class at once, since they are the same profiles
#' there; its known classes keep the values of their column as names. Under
#' `invariance = "none"` each known class is a mixture of its own, numbered on
#' its own, so its profiles are not named.
#'
#' @param x A fitted model of this package: from [lpa()], [lca()],
#'   [multilpa()], [multilca()], [lta()], [mixture_regression()] or a growth
#'   mixture.
#' @param labels A character vector with one name per profile (per group
#'   class for `label_groups()`), in the order of their numbers, or named by
#'   the numbers. The names must differ from each other. `NULL` (default)
#'   keeps the current names, to set `colours` alone.
#' @param colours A character vector with one colour per profile (per group
#'   class), in the same order or named in the same way: any colour
#'   [grDevices::col2rgb()] reads. `NULL` (default) keeps the current
#'   colours.
#'
#' @return `x`, with the names and colours stored in it. Its class and its
#'   estimates are unchanged.
#'
#'   Conditions raised, all of class `latents_bad_argument`: `x` is not a
#'   fitted model; the model has no profiles (an additive model) or no group
#'   classes (a single-level model); `labels` or `colours` has the wrong
#'   length, a missing, empty or repeated value, names that are not the
#'   numbers 1 to the number of profiles, a name that reads as a number or
#'   as `profile_1`, or a colour that R does not know; both are `NULL`; a fit
#'   with known classes given to `label_groups()`, or fitted with
#'   `invariance = "none"`.
#'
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
                    "latents_survival_mixture", "latents_joint_survival")))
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
