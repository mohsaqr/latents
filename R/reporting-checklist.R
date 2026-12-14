# Reporting-guideline tables: `get_checks(fit, guideline = )`.
#
# One row per item of a published reporting guideline, with what the fitted
# object answers of it. Every value is read from a table an existing verb
# returns (the diagnostics tables, `get_results()`), never recomputed here, so
# the checklist cannot disagree with the tables the user reports.

#' The guidelines `get_checks(guideline = )` knows
#' @noRd
.latents_guidelines <- "grolts"

#' The items of a reporting guideline
#'
#' GRoLTS: the 16 items (21 rows with the sub-items 3a-3c, 6a-6b, 14a-14c) of
#' van de Schoot et al. (2017), in the checklist's wording. The list of
#' Weller, Bowen and Faubert (2020) is not held: its published items have not
#' been supplied, and no reconstruction of them is shown to a user.
#' @param guideline `"grolts"`.
#' @return A data frame with the columns `item` and `guideline`.
#' @noRd
.latents_guideline_items <- function(guideline) {
  items <- switch(guideline,
    grolts = c(
      "1" = "Is the metric of time used in the statistical model reported?",
      "2" = "Is information presented about the mean and variance of time within a wave?",
      "3a" = "Is the missing data mechanism reported?",
      "3b" = "Is a description provided of what variables are related to attrition/missing data?",
      "3c" = "Is a description provided of how missing data in the analyses were dealt with?",
      "4" = "Is information about the distribution of the observed variables included?",
      "5" = "Is the software mentioned?",
      "6a" = paste(
        "Are alternative specifications of within-class heterogeneity considered",
        "(e.g., LGCA vs. LGMM) and clearly documented? If not, was sufficient",
        "justification provided as to eliminate certain specifications from consideration?"),
      "6b" = paste(
        "Are alternative specifications of the between-class differences in",
        "variance-covariance matrix structure considered and clearly documented? If not,",
        "was sufficient justification provided as to eliminate certain specifications",
        "from consideration?"),
      "7" = "Are alternative shape/functional forms of the trajectories described?",
      "8" = "If covariates have been used, can analyses still be replicated?",
      "9" = paste("Is information reported about the number of random start values",
                  "and final iterations included?"),
      "10" = paste("Are the model comparison (and selection) tools described from a",
                   "statistical perspective?"),
      "11" = "Are the total number of fitted models reported, including a one-class solution?",
      "12" = paste("Are the number of cases per class reported for each model",
                   "(absolute sample size, or proportion)?"),
      "13" = "If classification of cases in a trajectory is the goal, is entropy reported?",
      "14a" = "Is a plot included with the estimated mean trajectories of the final solution?",
      "14b" = "Are plots included with the estimated mean trajectories for each model?",
      "14c" = paste(
        "Is a plot included of the combination of estimated means of the final model",
        "and the observed individual trajectories split out for each latent class?"),
      "15" = paste("Are characteristics of the final class solution numerically described",
                   "(i.e., means, SD/SE, n, CI, etc.)?"),
      "16" = paste("Are the syntax files available (either in the appendix, supplementary",
                   "materials, or from the authors)?")))
  data.frame(item = names(items), guideline = unname(items), stringsAsFactors = FALSE)
}

#' One answer of a reporting-guideline table
#' @param answered `"yes"`, `"no"` or `"not determinable"`.
#' @param value What the fit holds of the answer, as text.
#' @param source The call that returns it.
#' @return A one-row data frame.
#' @noRd
.latents_guideline_answer <- function(answered, value, source = "") {
  stopifnot(
    "`answered` must be yes, no or not determinable" =
      length(answered) == 1L && answered %in% c("yes", "no", "not determinable"),
    "`value` and `source` must be single strings" =
      is.character(value) && length(value) == 1L && !is.na(value) &&
      is.character(source) && length(source) == 1L && !is.na(source))
  data.frame(answered = answered, value = value, source = source,
             stringsAsFactors = FALSE)
}

#' An answer only the author of the report can give
#' @param part What the fit holds that belongs to the answer; empty for none.
#' @param source The call that returns that part.
#' @noRd
.latents_guideline_author <- function(part = "", source = "") {
  .latents_guideline_answer(
    "not determinable",
    if (nzchar(part)) sprintf("author to supply; %s", part) else "author to supply",
    source)
}

#' An answer that needs the set of fitted models, which one fit does not hold
#' @param part What this fit holds of the answer; empty for none.
#' @param source The call that returns the answer for the set.
#' @noRd
.latents_guideline_models <- function(part = "", source = "") {
  .latents_guideline_answer(
    "not determinable",
    if (nzchar(part)) sprintf("needs every fitted model; %s", part) else
      "needs every fitted model",
    source)
}

#' The tables of a fit that the guideline answers are read from
#'
#' One `diagnostics()` call, with its defaults: the tables `get_checks()`,
#' `get_replication()`, `get_entropy()` and `get_classification()` return.
#' @param x A fitted model.
#' @return A list with `checks`, `entropy` and `classification` (data frames,
#'   `NULL` when the family has none) and `fit`, the one-row fit table.
#' @noRd
.latents_guideline_tables <- function(x) {
  quality <- diagnostics(x, plots = FALSE)
  read <- function(table) if (is.null(quality[[table]])) NULL else get_results(quality, table)
  list(checks = read("checks"), entropy = read("entropy"),
       classification = read("classification"), fit = get_results(x, "fit"))
}

#' The text of the default checks of a domain, as "check: result; ..."
#' @param checks The default `get_checks()` table.
#' @param names The checks to read, in order.
#' @return One string; empty when the table has none of them.
#' @noRd
.latents_guideline_checks <- function(checks, names) {
  rows <- checks[checks$check %in% names, , drop = FALSE]
  rows <- rows[order(match(rows$check, names)), , drop = FALSE]
  several_levels <- length(unique(rows$level)) > 1L
  paste(sprintf("%s%s: %s", rows$check,
                if (several_levels) sprintf(" (%s)", rows$level) else "", rows$display),
        collapse = "; ")
}

#' Software answer: the package and R versions of this session
#' @noRd
.latents_guideline_software <- function() {
  .latents_guideline_answer(
    "yes", sprintf("latents %s; %s", as.character(utils::packageVersion("latents")),
                   R.version.string),
    "packageVersion(\"latents\")")
}

#' Starts answer: the estimation checks of the fit
#' @noRd
.latents_guideline_starts <- function(tables) {
  text <- .latents_guideline_checks(
    tables$checks, c("best log likelihood reached by", "starts failed or unfinished",
                     "best start converged"))
  if (!nzchar(text)) {
    return(.latents_guideline_answer("no", "the fit keeps no record of its starts",
                                     "get_replication(fit)"))
  }
  .latents_guideline_answer("yes", text, "get_replication(fit)")
}

#' Entropy answer: the relative entropy of each classification level
#' @noRd
.latents_guideline_entropy <- function(tables) {
  entropy <- tables$entropy
  known <- !is.null(entropy) && nrow(entropy) > 0L && all(is.finite(entropy$relative_entropy))
  if (!known) {
    return(.latents_guideline_answer(
      "no", "no relative entropy: one class, or a classification the fit cannot summarise",
      "get_entropy(fit)"))
  }
  text <- sprintf("relative entropy %.3f", entropy$relative_entropy)
  if (nrow(entropy) > 1L) text <- sprintf("%s (%s)", text, entropy$level)
  .latents_guideline_answer("yes", paste(text, collapse = "; "), "get_entropy(fit)")
}

#' Class-size answer: assigned units and estimated share of each class
#' @noRd
.latents_guideline_sizes <- function(tables) {
  sizes <- tables$classification
  if (is.null(sizes) || nrow(sizes) == 0L) {
    return(.latents_guideline_answer("no", "the fit has no classification table",
                                     "get_classification(fit)"))
  }
  several_levels <- length(unique(sizes$level)) > 1L
  text <- sprintf("%sclass %s: %s assigned (%.1f%%), estimated share %.1f%%",
                  if (several_levels) sprintf("%s ", sizes$level) else "",
                  sizes$class, format(sizes$n_modal, trim = TRUE),
                  100 * sizes$proportion_modal,
                  100 * sizes$estimated_proportion)
  .latents_guideline_answer("yes", paste(text, collapse = "; "), "get_classification(fit)")
}

#' A setting of a fit that is one string, or `NA` when the fit does not carry it
#' @param x A fitted model.
#' @param name The setting's name.
#' @noRd
.latents_guideline_setting <- function(x, name) {
  value <- x[[name]] %||% x$spec[[name]]
  if (is.character(value) && length(value) == 1L && !is.na(value)) value else NA_character_
}

#' The call that made a fit, as one line of text; empty when the fit keeps none
#' @noRd
.latents_guideline_call <- function(x) {
  if (!is.call(x$call)) return("")
  paste(trimws(deparse(x$call, width.cutoff = 500L)), collapse = " ")
}

#' The GRoLTS answers of a trajectory fit
#' @param x A growth mixture or a mixture regression of repeated measures.
#' @return A named list of one-row answers, one per GRoLTS item.
#' @noRd
.latents_guideline_grolts <- function(x) {
  tables <- .latents_guideline_tables(x)
  fit <- tables$fit
  growth <- inherits(x, "latents_growth_mixture")
  call_text <- .latents_guideline_call(x)
  formula_text <- if (is.null(x$spec$formula)) "" else
    sprintf("the model of this fit: %s",
            paste(trimws(deparse(x$spec$formula, width.cutoff = 500L)), collapse = " "))
  random <- if (growth) fit$random else "none"
  heterogeneity <- if (identical(random, "none")) {
    "this fit: no random effects (latent class growth analysis)"
  } else sprintf("this fit: random %s (growth mixture model)", random)
  structure <- paste(c(
    if (growth && !identical(random, "none")) {
      sprintf("random-effect covariance %s%s", fit$random_covariance,
              if (isTRUE(fit$random_diagonal)) ", diagonal" else "")
    },
    if (growth) sprintf("residual variance %s", fit$residual_variance)), collapse = "; ")
  missing <- .latents_guideline_setting(x, "missing")
  membership <- x$spec$membership
  covariates <- if (inherits(membership, "formula")) all.vars(membership) else character()
  list(
    "1" = .latents_guideline_author(formula_text, "get_results(fit, \"coefficients\")"),
    "2" = .latents_guideline_author("computed from the data, not the fit",
                                    "descriptives(data, vars)"),
    "3a" = .latents_guideline_author(
      "maximum likelihood on the observed occasions assumes missing at random"),
    "3b" = .latents_guideline_author(),
    "3c" = if (is.na(missing)) {
      .latents_guideline_answer(
        "no", sprintf("the fit does not record its `missing` setting; %s observations used",
                      format(fit$n_observations)), "get_results(fit, \"fit\")")
    } else {
      .latents_guideline_answer(
        "yes", sprintf("missing = \"%s\"; %s observations used", missing,
                       format(fit$n_observations)), "get_results(fit, \"fit\")")
    },
    "4" = .latents_guideline_author("computed from the data, not the fit",
                                    "descriptives(data, vars)"),
    "5" = .latents_guideline_software(),
    "6a" = .latents_guideline_models(heterogeneity, "compare_models(...)"),
    "6b" = .latents_guideline_models(
      if (nzchar(structure)) sprintf("this fit: %s", structure) else "",
      "get_results(fit, \"fit\")"),
    "7" = .latents_guideline_models(formula_text, "compare_models(...)"),
    "8" = if (length(covariates) == 0L) {
      .latents_guideline_answer("no", "no covariates of class membership in this fit")
    } else {
      .latents_guideline_answer(
        "yes", sprintf("class membership on %s, estimated with the classes in one step",
                       paste(covariates, collapse = ", ")),
        "get_results(fit, \"membership\")")
    },
    "9" = .latents_guideline_starts(tables),
    "10" = .latents_guideline_author(
      .latents_guideline_checks(tables$checks, "log likelihood, parameters, BIC"),
      "get_results(fit, \"fit\")"),
    "11" = .latents_guideline_models(
      sprintf("this fit has %s classes", format(fit$n_classes)),
      "enumerate_regressions(...)"),
    "12" = .latents_guideline_sizes(tables),
    "13" = .latents_guideline_entropy(tables),
    "14a" = .latents_guideline_answer("yes", "a plot of the class mean trajectories",
                                      "plot_trajectories(fit)"),
    "14b" = .latents_guideline_models("one plot per fitted model",
                                      "plot_trajectories(fit)"),
    "14c" = if (growth) {
      .latents_guideline_answer(
        "yes", "a plot of persons' observations beside the trajectory of their class",
        "plot_individuals(fit)")
    } else {
      .latents_guideline_answer(
        "no", "plot_individuals() draws a fit with random effects only")
    },
    "15" = .latents_guideline_answer(
      "yes", "estimates, standard errors and confidence intervals of every class",
      "get_results(fit, \"coefficients\"); get_results(fit, \"classes\")"),
    "16" = .latents_guideline_author(
      if (nzchar(call_text)) sprintf("the call of this fit: %s", call_text) else ""))
}

#' Refuse a fit a guideline does not cover
#' @param x The object.
#' @param guideline The guideline asked for.
#' @param expression The caller's expression for `x`.
#' @return `NULL`, invisibly; raises `latents_not_a_fit` for an object that is
#'   no fitted model and `latents_unsupported_guideline` for a fit of another
#'   family.
#' @noRd
.latents_guideline_require <- function(x, guideline, expression) {
  label <- .latents_argument_label(expression, "x")
  if (!inherits(x, .latents_model_classes)) {
    stop(errorCondition(sprintf(
      "get_checks(guideline = \"%s\") takes one fitted model, but `%s` is %s.",
      guideline, label, .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  trajectory <- inherits(x, "latents_growth_mixture") ||
    (inherits(x, "latents_mixture_regression") && !is.null(x$spec$id))
  if (!trajectory) {
    stop(errorCondition(sprintf(paste(
      "get_checks(guideline = \"%s\") is for a trajectory model, a",
      "mixture_regression() fit with `id`, but `%s` is %s."),
      guideline, label, .latents_describe(x)),
      class = c("latents_unsupported_guideline", "latents_bad_argument"), call = NULL))
  }
  invisible(NULL)
}

#' The reporting-guideline table of a fit
#' @param x A fitted model.
#' @param guideline `"grolts"`. `"weller"` is refused with
#'   `latents_guideline_unavailable`: the published items of Weller, Bowen and
#'   Faubert (2020) are not in the package yet.
#' @param expression The caller's expression for `x`.
#' @return A data frame with one row per item and the columns `item`,
#'   `guideline`, `answered`, `value` and `source`.
#' @noRd
.latents_guideline_table <- function(x, guideline, expression) {
  if (!(is.character(guideline) && length(guideline) == 1L && !is.na(guideline))) {
    stop(errorCondition(sprintf(
      "`guideline` must be NULL or \"grolts\", not %s.", .latents_describe(guideline)),
      class = "latents_bad_argument", call = NULL))
  }
  if (identical(guideline, "weller")) {
    stop(errorCondition(paste(
      "get_checks(guideline = \"weller\") is not available yet: the items of",
      "Weller, Bowen and Faubert (2020) have not been entered from the published",
      "list. For a trajectory model use guideline = \"grolts\"."),
      class = c("latents_guideline_unavailable", "latents_bad_argument"), call = NULL))
  }
  guideline <- .latents_match_arg(guideline, .latents_guidelines, "guideline")
  .latents_guideline_require(x, guideline, expression)
  items <- .latents_guideline_items(guideline)
  answers <- .latents_guideline_grolts(x)
  stopifnot("every item of the guideline has one answer" =
              identical(names(answers), items$item))
  result <- cbind(items, do.call(rbind, answers))
  row.names(result) <- NULL
  result
}
