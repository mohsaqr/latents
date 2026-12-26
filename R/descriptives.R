#' Describe each variable of a data frame or a fitted model, with its variation within and between groups
#'
#' @description
#' `descriptives()` summarizes each variable in a data frame or each indicator
#' in a fitted latent model. It helps researchers inspect ranges, variability,
#' and missing data before fitting a model, and inspect the rows assigned to
#' each class afterward.
#'
#' For every variable, the table reports the number of observed and missing
#' values and the number of distinct values. Numeric variables also get the
#' mean, standard deviation, minimum, and maximum. When rows are nested in
#' groups, the table adds the group count, within-group and between-group
#' standard deviations, and the intraclass correlation (the share of variance
#' between groups). The summary can cover the whole data frame, each level of a
#' grouping column, or each assigned profile or group class from a fitted
#' model.
#'
#' @details
#' For a fitted model, `descriptives()` uses the model's own indicators and
#' group identifier, so `vars` and `id` are not supplied. A single-level fit
#' has no groups, so its table omits `n_groups`, `sd_within`, `sd_between`,
#' `icc`, `icc2`, `design_effect`, and `effective_n`. When `by` is `"profile"`
#' or `"group_class"`, the assignment acts as the stratifier without replacing
#' an indicator that shares that name.
#'
#' Summaries by fitted class rely on assigned membership and do not propagate
#' classification uncertainty. They describe the rows placed in each class
#' rather than the model's estimated class parameters. Rows excluded from
#' classification remain in a separate stratum with a missing class label,
#' matching the fit's `drop_empty` setting.
#'
#' All summaries are unweighted over the recorded rows, including rows with a
#' sampling weight of zero. Summarizing a weighted fit emits a warning, and the
#' intraclass correlation remains an unweighted one-way analysis-of-variance
#' quantity rather than a survey-weighted estimate.
#'
#' A near-zero intraclass correlation means little between-group variation in
#' that variable's mean. It does not rule out group classes that differ in
#' other indicators, in profile prevalence, or in distributional shape.
#'
#' @param x The data frame or fitted model to summarize. It accepts a data
#'   frame (with `vars`, `id`, and `by` naming columns), a profile or class fit
#'   from [lpa()], [lca()], [multilpa()], or [multilca()] with or without
#'   membership covariates, or an [lta()] fit with homogeneous first-order
#'   transitions, invariant measurement, and continuous or categorical
#'   indicators. Other model families (additive, dispersion, and cross-level
#'   [multilpa()] models; [lta()] fits with ordinal or count indicators,
#'   covariates, occasion-specific or second-order transitions, occasion-specific
#'   measurement, stayer classes, or weights; and [mixture_regression()] fits)
#'   are not accepted; summarize their underlying data frame instead.
#' @param ... Extra arguments that are not used. For a data frame, extra
#'   arguments trigger a warning naming `vars`, `id`, and `by` as the accepted
#'   arguments. For a fitted model, they are refused.
#' @param vars Character vector of column names in `x` to summarize when `x` is
#'   a data frame; duplicate names are kept once. The default `NULL` selects all
#'   numeric columns except `id` and `by`. Columns must be vectors rather than
#'   matrices.
#' @param id Optional name of a single column in `x` that identifies the groups
#'   containing the rows, such as a student identifier in repeated measures.
#'   Supplying `id` adds `n_groups`, `sd_within`, `sd_between`, `icc`, `icc2`,
#'   `design_effect`, and `effective_n` to the table.
#' @param by Optional stratifier that computes a separate summary for each
#'   level; the default `NULL` summarizes all rows together. For a data frame,
#'   supply one column name of `x`, which must not be the name of a column of the
#'   summary itself, such as `mean`. For a fitted model, supply `"profile"` for
#'   the assigned profile or `"group_class"` for the assigned group class (a
#'   single-level fit has one group class, so one stratum). Rows with `NA` on
#'   `by` form a stratum labeled `NA` and appear last, so every input row lands
#'   in one stratum.
#' @param row.names,optional Arguments kept for compatibility with the generic
#'   `as.data.frame()` method; neither is used.
#' @param main,subtitle Optional title and subtitle for the plot returned by
#'   `plot()`. Both default to `NULL`, which keeps the default plot text.
#' @return
#' A data frame, printed as a readable table, with one row per variable or per
#' variable and `by` stratum. Calling `as.data.frame()` returns the plain data
#' frame.
#'
#' Calling `plot()` returns a ggplot object. With groups, it shows
#' between-group and within-group standard deviations alongside the intraclass
#' correlation, as [plot_icc()] does, with one panel per stratum when `by` is
#' used. Every variable then needs an intraclass correlation. Without groups,
#' or when no variable has an intraclass correlation, it plots each variable's
#' mean as a point and its range from `min` to `max` as a grey line, with one
#' panel per variable and one line per stratum.
#'
#' When `by` is supplied, the first column has the name of the stratifier and
#' records each stratum's value (with `NA` for missing values). Across all
#' strata for a given variable, `n + n_missing` sums to the number of input
#' rows.
#'
#' * `variable`: Character column name being summarized.
#' * `n`: Integer count of observed values.
#' * `n_missing`: Integer count of missing values.
#' * `mean`, `sd`, `min`, `max`: Numeric mean, standard deviation, minimum, and
#'   maximum of observed values; `NA_real_` for non-numeric variables such as
#'   categorical indicators.
#' * `n_distinct`: Integer count of distinct observed values.
#' * `n_groups`: Integer count of groups with at least one observed value of
#'   the variable; present only when `id` is known.
#' * `sd_within`: Numeric pooled within-group standard deviation (square root
#'   of the within-group mean square), showing spread around each group's mean;
#'   `NA` for non-numeric variables or when no group has more than one observed
#'   value. Present only when `id` is known.
#' * `sd_between`: Numeric standard deviation of the group means, counting each
#'   group once; `NA` for non-numeric variables or with fewer than two groups.
#'   Present only when `id` is known.
#' * `icc`: Numeric one-way random-effects intraclass correlation,
#'   `(MSB - MSW) / (MSB + (n0 - 1) * MSW)`, computed from the between-group
#'   and within-group mean squares of a one-way analysis of variance with `n0`
#'   as the unequal-size adjustment to mean group size. It can be negative when
#'   `MSB` is smaller than `MSW`, which does not indicate a negative population
#'   variance. It is `NA` for non-numeric variables, with fewer than two
#'   groups, when no group has more than one observed value, or when the
#'   variable is constant across all rows. Rows with a missing `id` contribute
#'   to neither mean square. Present only when `id` is known.
#' * `icc2`: Numeric reliability of the group means, `(MSB - MSW) / MSB`
#'   (Bliese, 2000), interpreted like a reliability coefficient; `NA` where
#'   `icc` is `NA`. Present only when `id` is known.
#' * `design_effect`: Numeric `1 + (m - 1) * icc`, where `m` is the mean group
#'   size (Kish, 1965; Muthen and Satorra, 1995), giving the factor by which
#'   the sampling variance of a mean exceeds simple random sampling; `NA` where
#'   `icc` is `NA`. Present only when `id` is known.
#' * `effective_n`: Numeric count of observed values with a known `id`, divided
#'   by `design_effect`, giving the number of independent observations that
#'   carry the same information; `NA` where `icc` is `NA` or `design_effect` is
#'   not positive. Present only when `id` is known.
#' @references
#' Bliese, P. D. (2000). Within-group agreement, non-independence, and
#' reliability. In K. J. Klein & S. W. J. Kozlowski (Eds.), _Multilevel theory,
#' research, and methods in organizations_ (pp. 349-381). Jossey-Bass.
#'
#' Kish, L. (1965). _Survey sampling_. Wiley.
#'
#' Muthen, B. O., & Satorra, A. (1995). Complex sample data in structural
#' equation modeling. _Sociological Methodology_, 25, 267-316.
#' \doi{10.2307/271070}
#'
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
#' assessing rater reliability. _Psychological Bulletin_, 86(2), 420-428.
#' \doi{10.1037/0033-2909.86.2.420}
#' @seealso
#' [multilpa()] for model estimation and [diagnostics()] for diagnostics of a
#' fitted model; [plot_icc()], [plot_group_means()], [plot_group_series()], and
#' [plot_raincloud()] for plots of the data.
#' @examples
#' descriptives(
#'   course_engagement,
#'   vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'   id = "student"
#' )
#'
#' # Missing stratification values form a separate stratum.
#' descriptives(data.frame(cohort = c("A", "A", "B", NA), score = 1:4),
#'              vars = "score", by = "cohort")
#'
#' fit <- multilpa(
#'   course_engagement,
#'   vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'   id = "student", n_profiles = 2, n_group_classes = 2, n_starts = 4,
#'   seed = 1
#' )
#' descriptives(fit)
#' descriptives(fit, by = "profile")
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(descriptives(course_engagement, vars = c("browse", "lectures"),
#'                     id = "student"))
#' }
#' @export
descriptives <- function(x, ...) {
  UseMethod("descriptives")
}

#' @noRd
#' @export
descriptives.default <- function(x, ...) {
  # Any other object reached UseMethod()'s unclassed "no applicable method";
  # a fit of a family without indicators to describe is told what to pass.
  .latents_require_fit(x, substitute(x), expected = paste(
    "a data frame, or", .latents_profile_fit_text),
    hint = "Describe the data frame it was fitted to: descriptives(data, vars = ).")
}

#' @rdname descriptives
#' @export
descriptives.data.frame <- function(x, vars = NULL, id = NULL, by = NULL, ...) {
  absent <- if (is.character(vars)) setdiff(vars, names(x)) else character()
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`vars` names %s, which `x` does not have.%s",
                                .latents_name_list(absent),
                                .latents_did_you_mean(absent, names(x))),
                        class = "latents_bad_data", call = NULL))
  }
  .latents_require("`vars` must be column names of `x`" =
              is.null(vars) || (is.character(vars) && all(vars %in% names(x))),
            "`id` must be a single column name of `x`" =
              is.null(id) || (is.character(id) && length(id) == 1L && id %in% names(x)),
            "`by` must be a single column name of `x`" =
              is.null(by) || (is.character(by) && length(by) == 1L && by %in% names(x)))
  # Released versions dropped anything else without a word; it still describes
  # as before, but says what it did not use.
  .latents_warn_unused_arguments(list(...), "descriptives()",
                                 "It takes `vars`, `id` and `by`.")
  if (is.null(vars)) {
    numeric_columns <- names(x)[vapply(x, is.numeric, logical(1))]
    vars <- setdiff(numeric_columns, c(id, by))
  }
  vars <- unique(vars)
  if (length(vars) == 0L) {
    stop(errorCondition("There are no variables to describe.",
                        class = "latents_nothing_to_describe", call = NULL))
  }
  .multilpa_check_descriptive_columns(x, unique(c(vars, id, by)))
  if (is.null(by)) return(.latents_as_descriptives(.multilpa_describe(x, vars, id)))
  .latents_as_descriptives(.multilpa_describe_by(x, vars, id, x[[by]], by))
}

#' Mark a summary table as a descriptives() result
#'
#' The class adds a plot() method and stands before the package's result
#' class, which prints the table.
#' @noRd
.latents_as_descriptives <- function(table) {
  table <- .latents_result(table)
  class(table) <- union("latents_descriptives", class(table))
  table
}

#' @rdname descriptives
#' @export
as.data.frame.latents_descriptives <- function(x, row.names = NULL, optional = FALSE, ...) {
  class(x) <- "data.frame"
  x
}

#' @noRd
#' @export
descriptives.multilpa <-function(x, by = NULL, ...) {
  if (!(is.null(by) || (is.character(by) && length(by) == 1L &&
                        by %in% c("profile", "group_class")))) {
    # A column name here is the usual slip: the fit's indicators are already
    # its own, and only the grouping is chosen.
    stop(errorCondition(sprintf(paste(
      "For a fitted model, `by` must be \"profile\" or \"group_class\", not %s.",
      "The fit describes its own indicators; to describe chosen columns, pass the",
      "data frame: descriptives(data, vars = ...)."),
      if (is.character(by)) sprintf("\"%s\"", paste(by, collapse = "\", \"")) else
        .latents_describe(by)),
      class = "latents_bad_argument", call = NULL))
  }
  # `vars` and `id` are the fit's own, so there is nothing further to pass on;
  # a supplied one would otherwise collide with them or be dropped unread.
  .multilpa_reject_extra_arguments(
    list(...), "descriptives()",
    "A fit supplies its own `vars` and `id`; describe a data frame to choose them.")
  frame <- .multilpa_model_frame(x)
  if (.latents_is_weighted(x)) {
    warning(warningCondition(paste(
      "descriptives() summarizes the recorded rows without sampling weights,",
      "including zero-weight rows; its ICC is also unweighted. Describe the",
      "data frame directly when that unweighted summary is intended."),
      class = "latents_unweighted_descriptives", call = NULL))
  }
  # A single-level fit numbers its rows as one-row groups of its own making.
  # Its grouping summaries would describe that numbering, not the data.
  id <- if (isTRUE(x$single_level)) NULL else x$id
  if (is.null(by)) {
    return(descriptives.data.frame(frame, vars = x$vars, id = id))
  }
  # The assignment is metadata, not a measurement: it is carried beside the
  # frame rather than written into it, so an indicator the caller named
  # `profile` or `group_class` keeps its own values.
  .latents_as_descriptives(
    .latents_relabel(.multilpa_describe_by(frame, x$vars, id,
                                           .multilpa_assignment_values(x, by), by), x))
}

#' @noRd
#' @export
descriptives.multilpa_transitions <-descriptives.multilpa

#' @noRd
#' @export
descriptives.multilpa_covariates <-descriptives.multilpa

#' The class a fit assigned to each of its observations
#'
#' Read from the fit rather than written into the frame it describes, so that
#' the assignment can never displace a column of the caller's own.
#'
#' @param x A fitted model of this package.
#' @param by `"profile"` or `"group_class"`.
#' @return A vector with one element per observation of the fit.
#' @noRd
.multilpa_assignment_values <- function(x, by) {
  values <- if (identical(by, "profile")) x$subject_profiles else
    x$group_classes[x$group_index]
  if (is.null(values) || length(values) != x$n_observations) {
    stop(errorCondition(sprintf(
      "This fit carries no `%s` assignment for each of its observations.", by),
      class = "latents_incomplete_fit", call = NULL))
  }
  included <- if (identical(by, "profile")) .multilpa_informative_rows(x) else
    .multilpa_informative_groups(x)[x$group_index]
  values[!included] <- NA_integer_
  values
}

#' Describe each variable once per stratum
#'
#' The stratifier arrives as a vector beside the frame, not as a column of it,
#' so describing by a class the model assigned cannot overwrite an indicator of
#' the same name.
#'
#' Rows are keyed to their stratum with `match()`, which returns `NA` for a
#' missing stratifier. Selecting with `which()` on that key therefore drops the
#' missing rows from every observed stratum instead of turning each selector
#' into a vector of `NA`s, which is what `x[[by]] == level` did: `NA` selectors
#' fabricate rows that are missing on every variable and lose the observed
#' values of the rows that carry them.
#'
#' @param data A data frame.
#' @param vars Column names to describe.
#' @param id Optional grouping column name.
#' @param by_values One stratifier value per row of `data`.
#' @param by_label The name the stratum column takes in the result.
#' @return A base `data.frame`, one row per stratum and variable, the stratum of
#'   rows with a missing stratifier last.
#' @noRd
.multilpa_describe_by <- function(data, vars, id, by_values, by_label) {
  summary_columns <- c("variable", "n", "n_missing", "mean", "sd", "min", "max",
                       "n_distinct", "n_groups", "sd_within", "sd_between",
                       "icc", "icc2", "design_effect", "effective_n")
  stopifnot(
    "`vars` must be column names of the frame being described" =
      all(vars %in% names(data)),
    "`by` must have one value for each row described" =
      length(by_values) == nrow(data))
  if (by_label %in% summary_columns) {
    stop(errorCondition(sprintf(
      "`by` names the column `%s`, which the summary itself uses, so the two could not be told apart in the result.",
      by_label), class = "latents_bad_data", call = NULL))
  }
  # Strata in a fixed order -- a factor's own level order, otherwise sorted --
  # so the table reads class 1, 2, ... whatever order the rows came in.
  present <- by_values[!is.na(by_values)]
  observed_levels <- if (is.factor(by_values)) {
    factor(intersect(levels(by_values), as.character(present)),
           levels = levels(by_values))
  } else sort(unique(present))
  keys <- match(by_values, observed_levels)
  missing_stratum <- anyNA(keys)
  strata <- c(lapply(seq_along(observed_levels), \(index) which(keys == index)),
              if (missing_stratum) list(which(is.na(keys))))
  # A length-one vector of the stratifier's own type, so a factor keeps its
  # levels and a numeric stratifier is not coerced to character by its label.
  labels <- c(observed_levels, if (missing_stratum) by_values[NA_integer_])
  if (length(strata) == 0L) {
    empty <- cbind(stats::setNames(data.frame(by_values[NA_integer_]), by_label),
                   .multilpa_describe(data, vars, id))
    return(empty[0L, , drop = FALSE])
  }
  described <- lapply(seq_along(strata), function(index) {
    cbind(stats::setNames(data.frame(labels[index], stringsAsFactors = FALSE),
                          by_label),
          .multilpa_describe(data[strata[[index]], , drop = FALSE], vars, id))
  })
  result <- do.call(rbind, described)
  row.names(result) <- NULL
  accounted <- vapply(split(result$n + result$n_missing, result$variable),
                      sum, integer(1))
  stopifnot(
    "Every described row must fall in exactly one stratum" =
      identical(sum(lengths(strata)), nrow(data)),
    "Each variable must be counted once for every described row" =
      all(accounted == nrow(data)))
  result
}

#' Describe each variable of one frame
#' @param data A data frame.
#' @param vars Column names to describe.
#' @param id Optional grouping column name.
#' @return A base `data.frame`, one row per variable.
#' @noRd
.multilpa_describe <- function(data, vars, id) {
  .multilpa_check_descriptive_columns(data, unique(c(vars, id)))
  described <- lapply(vars, function(name) {
    values <- data[[name]]
    observed <- values[!is.na(values)]
    row <- data.frame(
      variable = name,
      n = length(observed),
      n_missing = sum(is.na(values)),
      mean = if (is.numeric(values)) mean(observed) else NA_real_,
      sd = if (is.numeric(values) && length(observed) > 1L) stats::sd(observed) else NA_real_,
      min = if (is.numeric(values) && length(observed) > 0L) min(observed) else NA_real_,
      max = if (is.numeric(values) && length(observed) > 0L) max(observed) else NA_real_,
      n_distinct = length(unique(observed)),
      stringsAsFactors = FALSE)
    if (is.null(id)) return(row)
    grouped <- !is.na(values) & !is.na(data[[id]])
    groups <- data[[id]][grouped]
    row$n_groups <- length(unique(groups))
    spread <- if (is.numeric(values)) .multilpa_level_sds(values[grouped], groups) else
      c(within = NA_real_, between = NA_real_)
    row$sd_within <- spread[["within"]]
    row$sd_between <- spread[["between"]]
    reliability <- if (is.numeric(values)) .multilpa_group_reliability(values[grouped], groups) else
      c(icc = NA_real_, icc2 = NA_real_, design_effect = NA_real_, effective_n = NA_real_)
    row$icc <- reliability[["icc"]]
    row$icc2 <- reliability[["icc2"]]
    row$design_effect <- reliability[["design_effect"]]
    row$effective_n <- reliability[["effective_n"]]
    row
  })
  result <- do.call(rbind, described)
  row.names(result) <- NULL
  result
}

#' Require one descriptive value per data-frame row
#' @param data A data frame.
#' @param columns The variables, identifier and stratifier to be used.
#' @return `NULL`, invisibly; raises `latents_bad_data` for matrix/array columns.
#' @noRd
.multilpa_check_descriptive_columns <- function(data, columns) {
  stopifnot(is.data.frame(data), is.character(columns),
            all(columns %in% names(data)))
  invalid <- vapply(data[columns], function(value) {
    !is.null(dim(value)) || length(value) != nrow(data)
  }, logical(1))
  if (any(invalid)) {
    stop(errorCondition(sprintf(
      "Descriptive columns must be vectors with one value per row: %s.",
      paste(sprintf("`%s`", columns[invalid]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  invisible(NULL)
}

#' Within-group and between-group standard deviations
#'
#' The within-group SD is the square root of the pooled within-group
#' variance, the within-group mean square of a one-way analysis of variance:
#' each value's deviation from its own group's mean, summed over groups and
#' divided by n - k. The between-group SD is the standard deviation of the
#' group means, each group counted once whatever its size.
#' @param values Numeric values, none missing.
#' @param groups The group of each value, none missing.
#' @return A named numeric vector, `within` and `between`; `NA` where
#'   undefined (no group with two values for `within`, fewer than two groups
#'   for `between`).
#' @noRd
.multilpa_level_sds <- function(values, groups) {
  stopifnot("one group per value" = length(values) == length(groups),
            "no missing values or groups" = !anyNA(values) && !anyNA(groups))
  index <- match(groups, unique(groups))
  k <- max(c(0L, index))
  n <- length(values)
  if (k == 0L) return(c(within = NA_real_, between = NA_real_))
  group_means <- vapply(split(values, index), mean, numeric(1))
  within <- if (n > k) sqrt(sum((values - group_means[index])^2) / (n - k)) else NA_real_
  between <- if (k >= 2L) stats::sd(group_means) else NA_real_
  c(within = within, between = between)
}

#' One-way random-effects intraclass correlation
#'
#' The share of variance lying between groups, from the one-way ANOVA mean
#' squares. `n0` is the size-corrected average group size, which equals the
#' common size when the groups are balanced and is smaller when they are not, so
#' a few large groups cannot inflate the estimate.
#'
#' The estimate is returned as computed. It can fall slightly below zero when
#' the between-group mean square is smaller than the within-group one, which is
#' the estimator saying there is no group structure; truncating it at zero would
#' hide that rather than report it.
#'
#' @param values Numeric observations, already complete.
#' @param groups The group each observation belongs to.
#' @return A single number, or `NA_real_` where the design cannot support one.
#' @noRd
.multilpa_icc <- function(values, groups) {
  .multilpa_group_reliability(values, groups)[["icc"]]
}

#' Intraclass correlations and design effect of one variable
#'
#' `icc` is ICC(1) as documented for [descriptives()]. `icc2` is the
#' reliability of the group means, `(MSB - MSW) / MSB` (Bliese 2000).
#' `design_effect` is `1 + (m - 1) * icc` with `m` the mean group size
#' (Kish 1965; Muthen and Satorra 1995), and `effective_n` the number of
#' observations divided by it.
#'
#' @param values Numeric observations, already complete.
#' @param groups The group each observation belongs to.
#' @return A named numeric vector `icc`, `icc2`, `design_effect`,
#'   `effective_n`, each `NA_real_` where the design cannot support it.
#' @noRd
.multilpa_group_reliability <- function(values, groups) {
  none <- c(icc = NA_real_, icc2 = NA_real_, design_effect = NA_real_,
            effective_n = NA_real_)
  index <- match(groups, unique(groups))
  sizes <- tabulate(index)
  k <- length(sizes)
  n <- length(values)
  if (k < 2L || n <= k) return(none)
  grand_mean <- mean(values)
  # Integer indices preserve native identifiers that have identical printed
  # labels (for example 0.3 and 0.1 + 0.2).
  group_means <- vapply(split(values, index), mean, numeric(1))
  between <- sum(sizes * (group_means - grand_mean)^2) / (k - 1L)
  within <- sum((values - group_means[index])^2) / (n - k)
  if (!is.finite(between) || !is.finite(within)) return(none)
  n0 <- (n - sum(sizes^2) / n) / (k - 1L)
  denominator <- between + (n0 - 1) * within
  # Zero within-group variance is not a degenerate case: every observation
  # equals its group's own value, so all of the variance is between groups and
  # the ratio is exactly one. Only a variable that is constant everywhere has
  # no ratio to report.
  if (!is.finite(denominator) || denominator <= 0) return(none)
  icc <- (between - within) / denominator
  design_effect <- 1 + (n / k - 1) * icc
  # A design effect at or below zero (possible only when the groups are more
  # alike than chance allows and very unequal in size) implies no sample size.
  c(icc = icc, icc2 = (between - within) / between,
    design_effect = design_effect,
    effective_n = if (design_effect > 0) n / design_effect else NA_real_)
}
