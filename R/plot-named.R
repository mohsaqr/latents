#' Draw one view of a fit through its own plot method
#'
#' The named plot functions list their arguments so an editor completes them;
#' the drawing stays in the fit's `plot()` method, so a named function and
#' `plot(fit, what = )` cannot draw different things. Only the arguments the
#' caller supplied are passed on, so each method's own defaults apply. An
#' argument the fit's method does not take is refused by name rather than
#' dropped.
#'
#' @param x A fitted model.
#' @param view The `what =` value to draw, or `NA` for a method that draws a
#'   single view and takes no `what`.
#' @param arguments Named list of the arguments the caller supplied.
#' @param verb The calling function's name, for messages.
#' @param what The named function's own `what` (`""` for a function without
#'   one), for messages.
#' @return The method's ggplot object.
#' @noRd
.multilpa_plot_named_view <- function(x, view, arguments, verb, what = "") {
  method <- .multilpa_plot_method(x)
  if (!is.na(view) && !view %in% .latents_plot_offered_views(x)) {
    .latents_refuse_named_plot(x, verb, what)
  }
  unused <- setdiff(names(arguments), names(formals(method)))
  if (length(unused) > 0L) {
    stop(errorCondition(sprintf(
      "A `%s` fit's %s() does not use %s.", class(x)[1L], verb,
      paste(sprintf("`%s`", unused), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  do.call(method, c(list(x), if (!is.na(view)) list(what = view), arguments))
}

#' The kind of fitted model, for the named plot functions
#'
#' Profile, class and transition models share one set of views. The other
#' fitted models each have views of their own; a mixture regression that
#' classifies persons (`class_level = "group"`) draws trajectories, as a
#' growth mixture does, so it is a kind of its own.
#' @param x Any object.
#' @return One string: `"profile_model"`, `"growth_mixture"`,
#'   `"growth_integrated"` (a growth mixture whose random effects are
#'   integrated numerically), `"survival_mixture"` (a continuous-time survival
#'   mixture), `"trajectory_regression"`, `"mixture_regression"`,
#'   `"group_class_family"`, `"cross_level"`, `"pooled"` or
#'   `"general_transitions"`; `NA` for an object that is not a fitted model.
#' @noRd
.latents_plot_kind <- function(x) {
  if (.multilpa_any_fit(x)) return("profile_model")
  if (inherits(x, "latents_growth_mixture")) return("growth_mixture")
  if (inherits(x, "latents_growth_integrated")) return("growth_integrated")
  if (inherits(x, "latents_multivariate_regression")) return("multivariate_regression")
  if (inherits(x, "latents_survival_mixture")) return("survival_mixture")
  if (inherits(x, "latents_mixture_regression")) {
    return(if (identical(x$spec$nesting, "group")) "trajectory_regression" else
      "mixture_regression")
  }
  kinds <- c(multilpa_additive = "group_class_family",
             multilpa_cross_level = "cross_level", latents_pooled = "pooled",
             multilpa_lta = "general_transitions")
  matched <- kinds[intersect(class(x), names(kinds))]
  if (length(matched) == 0L) NA_character_ else unname(matched[1L])
}

#' Which view of a fit's own plot() each named plot function draws
#'
#' The one table behind the named fit plot functions. Each row says that the
#' named function `verb`, given `what`, draws `plot(x, what = view)` for a
#' fit of that `kind` (see `.latents_plot_kind()`). A function, kind and
#' `what` with no row are refused with `.latents_refuse_named_plot()`; a
#' mapping is listed only where the view shows the same quantity, so most
#' kinds map few functions. Profile, class and transition models draw
#' `plot_diagnostics()` from their posteriors at both levels in that function
#' itself, so they have no `plot_diagnostics` rows.
#' @return A `data.frame`, one row per mapped function, kind and `what`:
#'   `kind`, `verb`, `what` (`""` for a function without `what`) and `view`
#'   (the plot() view; `NA` when that plot() draws a single view and takes no
#'   `what`).
#' @noRd
.latents_named_plot_registry <- function() {
  rows <- function(kind, verb, what, view) {
    data.frame(kind = kind, verb = verb, what = what, view = view,
               stringsAsFactors = FALSE)
  }
  regressions <- c("growth_mixture", "trajectory_regression",
                   "mixture_regression")
  rbind(
    rows("profile_model", "plot_profiles",
         c("lines", "bars", "heatmap", "raincloud", "parallel", "pairs"),
         c("profiles", "bars", "heatmap", "raincloud", "parallel", "pairs")),
    rows("profile_model", c("plot_responses", "plot_sequences",
                            "plot_prevalence", "plot_transitions"), "",
         c("responses", "sequences", "probabilities", "transitions")),
    # The class's curve of the outcome: over time for trajectories, over the
    # first numeric predictor for a regression of observations.
    rows(regressions, "plot_profiles", "lines",
         c("trajectories", "trajectories", "fitted")),
    # Each unit's posterior probability of its most likely class.
    rows(regressions, "plot_diagnostics", "posteriors", "posteriors"),
    rows("group_class_family", "plot_profiles", "lines", "means"),
    rows("cross_level", c("plot_profiles", "plot_prevalence"), c("lines", ""),
         c("profiles", "composition")),
    # The pooled profile means and variances ("measurement"), and the pooled
    # probability of each profile within each group class ("profile"): the
    # prevalence that plot_prevalence() draws for a profile model.
    rows("pooled", c("plot_profiles", "plot_prevalence"), c("lines", ""),
         c("measurement", "profile")),
    rows("general_transitions",
         c("plot_transitions", "plot_profiles", "plot_sequences"),
         c("", "lines", ""), c("transitions", "profiles", "sequences")))
}

#' The view a named plot function draws for a fit, or `NULL`
#' @param x A fitted model.
#' @param verb The named function.
#' @param what Its `what` (`""` for a function without one).
#' @return The plot() view (a string, `NA` for a single-view method), or
#'   `NULL` when the table maps none.
#' @noRd
.latents_named_plot_lookup <- function(x, verb, what = "") {
  registry <- .latents_named_plot_registry()
  row <- which(registry$kind %in% .latents_plot_kind(x) &
                 registry$verb == verb & registry$what == what)
  if (length(row) == 0L) NULL else registry$view[row[1L]]
}

#' The views a fit's own plot() offers
#' @param x A fitted model.
#' @return A character vector of `what` values; empty for a method that
#'   draws a single view.
#' @noRd
.latents_plot_offered_views <- function(x) {
  if (inherits(x, "latents_mixture_regression")) return(.mixture_plot_views(x))
  method <- .multilpa_plot_method(x)
  arguments <- if (is.null(method)) list() else formals(method)
  choices <- arguments$what
  # Methods that keep their 0.9.21 argument order hold the views in the
  # released argument (`level` for pooled fits, `criterion` for family and
  # transition grids) and default `what` to NULL.
  if ("what" %in% names(arguments) && is.null(choices)) {
    choices <- arguments$level %||% arguments$criterion
  }
  if (is.null(choices)) character() else setdiff(eval(choices), "all")
}

#' Refuse a named plot function a fit has no view for, naming its views
#'
#' The message lists the views of the fit's own plot() and, for the model
#' kinds other than profile, class and transition models, which named
#' functions draw them.
#' @param x A fitted model.
#' @param verb The named function.
#' @param what Its `what` (`""` for a function without one, `"all"` when no
#'   view of the function is mapped).
#' @return Does not return; raises `latents_nothing_to_plot` (also of class
#'   `latents_bad_argument`, which these refusals had before).
#' @noRd
.latents_refuse_named_plot <- function(x, verb, what = "") {
  asked <- function(verb, what) {
    ifelse(nzchar(what), sprintf("%s(what = \"%s\")", verb, what),
           sprintf("%s()", verb))
  }
  offered <- .latents_plot_offered_views(x)
  offered_text <- if (length(offered) == 0L) "its plot() draws a single view" else
    sprintf("its plot() offers %s",
            paste(sprintf("\"%s\"", offered), collapse = ", "))
  kind <- .latents_plot_kind(x)
  registry <- .latents_named_plot_registry()
  mapped <- if (identical(kind, "profile_model")) registry[0L, ] else
    registry[registry$kind %in% kind, , drop = FALSE]
  named_text <- if (nrow(mapped) == 0L) "" else
    sprintf("; of the named plot functions, %s", paste(
      sprintf("%s draws %s", asked(mapped$verb, mapped$what),
              ifelse(is.na(mapped$view), "it", sprintf("\"%s\"", mapped$view))),
      collapse = " and "))
  stop(errorCondition(sprintf(
    "%s has no view of a `%s` fit: %s%s.", asked(verb, what), class(x)[1L],
    offered_text, named_text),
    class = c("latents_nothing_to_plot", "latents_bad_argument"), call = NULL))
}

#' Draw the view a named plot function maps to, refusing an unmapped one
#'
#' Profile, class and transition models pass each view only the arguments
#' that view uses (`uses`), as the grouped functions always have. The other
#' kinds pass every supplied argument, so the fit's plot() refuses by name
#' any it does not take.
#' @param x A fitted model.
#' @param verb The named function.
#' @param what Its `what` (`""` for a function without one).
#' @param arguments Named list of the arguments the caller supplied.
#' @param uses The arguments this view uses, or `NULL` for all.
#' @param warn_unused `TRUE` warns (`latents_unused_argument`) about supplied
#'   arguments outside `uses`.
#' @return The method's ggplot object.
#' @noRd
.latents_draw_named <- function(x, verb, what, arguments, uses = NULL,
                                warn_unused = FALSE) {
  view <- .latents_named_plot_lookup(x, verb, what)
  if (is.null(view)) .latents_refuse_named_plot(x, verb, what)
  if (identical(.latents_plot_kind(x), "profile_model") && !is.null(uses)) {
    # A view asked for by name says which supplied arguments it leaves unused;
    # under what = "all" each view takes its share without a word.
    if (isTRUE(warn_unused)) {
      .latents_warn_unused_arguments(
        arguments[setdiff(names(arguments), uses)],
        sprintf("%s(what = \"%s\")", verb, what),
        "Those arguments belong to the function's other views.")
    }
    arguments <- arguments[intersect(names(arguments), uses)]
  }
  .multilpa_plot_named_view(x, view, arguments, verb, what)
}

#' The registered plot method selected by an object's S3 class chain
#' @param x An object to plot.
#' @return A function, or `NULL` when no class has a plot method.
#' @noRd
.multilpa_plot_method <- function(x) {
  methods <- lapply(class(x), function(class_name) {
    utils::getS3method("plot", class_name, optional = TRUE)
  })
  methods <- Filter(Negate(is.null), methods)
  if (length(methods) == 0L) NULL else methods[[1L]]
}

#' The arguments a named plot function's caller supplied
#'
#' @param call The function's `match.call()`.
#' @param env The function's environment, holding the matched values.
#' @return A named list of the supplied arguments other than `x`.
#' @noRd
.multilpa_supplied_arguments <- function(call, env) {
  supplied <- setdiff(names(call)[-1L], "x")
  mget(supplied, envir = env)
}

#' Refuse an object that is not a fitted model, with a classed error
#'
#' The named fit plot functions take every fitted model of the package (see
#' `.latents_plot_kind()`); which of them draws a view of which fit is in
#' `.latents_named_plot_registry()`. Grids, comparisons, bootstrap tests and
#' diagnostics have views of their own, so the refusal says where to go.
#' @param x The object passed to the named plot function.
#' @param verb The calling function's name, for the message.
#' @return `NULL`, invisibly, when `x` is a fitted model.
#' @noRd
.gg_require_fit <- function(x, verb, expression = NULL) {
  if (!is.na(.latents_plot_kind(x))) return(invisible(NULL))
  label <- .latents_argument_label(expression, "x")
  advice <- if (inherits(x, .latents_enumeration_classes)) {
    " Plot a grid with plot_enumeration(), plot_selection() or plot_tree()."
  } else if (inherits(x, "latents_sensitivity")) {
    sprintf(" Draw it with plot(%s).", label)
  } else if (is.data.frame(x)) {
    sprintf(paste(" The plot is drawn from the fitted model itself, not from its data",
                  "or a table taken from it: pass the fit, as in %s(fit)."), verb)
  } else if (any(grepl("^(latents|multilpa)_", class(x)))) {
    " Use plot() for this result's own views."
  } else ""
  stop(errorCondition(sprintf("%s() needs a fitted model, but `%s` is %s.%s",
                              verb, label, .latents_describe(x), advice),
                      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
}

#' Draw several views of a fit, naming the views that do not apply
#'
#' A grouped plot function's `what = "all"` draws each of its views that
#' `.latents_named_plot_registry()` maps for the fit, with the arguments that
#' view takes. A view the table does not map, that the fit has no ingredients
#' for (`.multilpa_supported_views()`), or that refuses with a classed
#' condition, is left out and named in one message, as
#' `plot(x, what = "all")` does. A fit for which the table maps none of the
#' function's views is refused, naming the views its plot() offers.
#' @param x A fitted model.
#' @param uses Named list, one element per `what` of the function: the
#'   arguments that view takes.
#' @param arguments Named list of the arguments the caller supplied.
#' @param verb The calling function's name, for messages.
#' @return A `latents_plots` list named by view.
#' @noRd
.multilpa_plot_named_views <- function(x, uses, arguments, verb) {
  views <- lapply(names(uses), \(what) .latents_named_plot_lookup(x, verb, what))
  names(views) <- names(uses)
  if (all(vapply(views, is.null, logical(1)))) {
    .latents_refuse_named_plot(x, verb, "all")
  }
  refused <- \(condition) NULL
  profile_model <- identical(.latents_plot_kind(x), "profile_model")
  supported <- if (profile_model) .multilpa_supported_views(x) else
    .latents_plot_offered_views(x)
  plots <- lapply(names(uses), \(what) {
    view <- views[[what]]
    if (is.null(view) || !view %in% supported) return(NULL)
    tryCatch(.latents_draw_named(x, verb, what, arguments, uses[[what]]),
      latents_no_plot = refused, latents_nothing_to_plot = refused,
      latents_no_time = refused, latents_no_categorical = refused,
      latents_no_continuous = refused, latents_no_indicator_data = refused)
  })
  names(plots) <- names(uses)
  drawn <- !vapply(plots, is.null, logical(1))
  if (!any(drawn)) {
    stop(errorCondition(sprintf("%s() has no view this model can draw.", verb),
                        class = "latents_nothing_to_plot", call = NULL))
  }
  if (!all(drawn)) {
    message(sprintf("Not drawn for this model: %s.",
                    paste(names(uses)[!drawn], collapse = ", ")))
  }
  .gg_plots(plots[drawn])
}

#' Draw one view of a grouped plot function, or all of them
#' @param x A fitted model.
#' @param what The caller's `what`, already matched.
#' @param uses As in `.multilpa_plot_named_views()`.
#' @param arguments Named list of the arguments the caller supplied.
#' @param verb The calling function's name, for messages.
#' @return A ggplot object, or a `latents_plots` list for `"all"`.
#' @noRd
.multilpa_plot_grouped <- function(x, what, uses, arguments, verb) {
  arguments$what <- NULL
  if (identical(what, "all")) {
    return(.multilpa_plot_named_views(x, uses, arguments, verb))
  }
  .latents_draw_named(x, verb, what, arguments, uses[[what]], warn_unused = TRUE)
}

#' Plot latent profiles across indicators
#'
#' @description
#' `plot_profiles()` draws how the profiles or classes of a fitted latent model
#' differ across its indicators. By default, it connects each profile's mean on
#' every indicator with a line and adds 95% intervals. The `what` argument
#' selects another view of those profiles.
#'
#' @param x A fitted model object, or pooled imputations. Profile and class
#'   fits ([lpa()], [lca()], [multilpa()], [multilca()]) can draw every view for
#'   which they have the required indicators. An [lta()] fit can draw `"lines"`,
#'   and a basic one (continuous or categorical indicators and one transition
#'   matrix for all occasions) can also draw `"bars"`, `"heatmap"`,
#'   `"raincloud"`, `"parallel"`, and `"pairs"` for continuous indicators with
#'   each answered occasion treated as a case, though it draws nothing with only
#'   count indicators or `measurement = "occasion"`. Growth mixture and mixture
#'   regression fits, additive and cross-level fits, and [pool_imputations()]
#'   draw `"lines"` only, showing trajectories, fitted lines, or pooled means and
#'   variances alongside each imputation's estimates. Fits with known classes,
#'   growth mixtures with numerically integrated random effects, regressions of
#'   several outcomes, and [lta()] fits with a random intercept or in continuous
#'   time are not drawn.
#' @param statistic The summary that `"lines"` joins across categories. It
#'   matters only for a profile, class, or extended [lta()] fit that has only
#'   categorical or ordinal indicators, whose category labels must be numbers.
#'   `"mean"` (the default) uses the probability-weighted category score,
#'   `"median"` uses the first category where cumulative probability reaches 0.5,
#'   and `"mode"` uses the most probable category.
#' @param scale The units used on the indicator axis. `"raw"` (the default)
#'   keeps each indicator's original units, while `"standardized"` expresses
#'   continuous indicators in observed standard deviations from the observed
#'   mean. This applies to `"lines"`, `"bars"`, and `"raincloud"` for profile,
#'   class, and basic [lta()] fits.
#' @param intervals Whether to draw 95% intervals from [parameter_inference()]
#'   on `"lines"` and `"bars"` for continuous indicators. The default is `TRUE`,
#'   and `FALSE` omits them; when a fit has no intervals, the subtitle explains
#'   why.
#' @param labels Whether to print each profile's name at the end of its line in
#'   `"lines"` plots. The default is `TRUE`, and `FALSE` draws a legend instead.
#' @param data The data frame used to fit the model, consulted only when
#'   computing intervals. The default is `NULL`, which uses the data stored
#'   inside `x`.
#' @param main Plot title as a single string. The default is `NULL`, which
#'   keeps the view's own title.
#' @param subtitle Plot subtitle as a single string. The default is `NULL`,
#'   which keeps the view's own subtitle.
#' @param what The view to draw, as documented on the linked view pages.
#'   * `"lines"` (default): Joins each profile's mean across every indicator.
#'   * `"bars"`: Displays the same means as bars ([plot_bars()]).
#'   * `"heatmap"`: Displays the means in standard deviations, or the response
#'     probabilities of a fit without continuous indicators ([plot_heatmap()]).
#'   * `"raincloud"`: Shows each indicator's distribution ([plot_raincloud()]).
#'   * `"parallel"`: Draws every case as a line grouped by profile
#'     ([plot_parallel()]).
#'   * `"pairs"`: Plots cases across every pair of indicators ([plot_pairs()]).
#'   * `"all"`: Returns every view supported by the fit as a list.
#' @return
#' A ggplot object. When `what = "all"`, it returns a named list of the views
#' the fit can draw, and a message names the views that were skipped. An
#' argument that belongs to another view is ignored with a warning. For a
#' growth mixture, a regression, an additive or cross-level fit or pooled
#' imputations, give only the arguments that the fit's own plot takes.
#' @seealso
#' [plot_responses()] for categorical indicators; [plot_all()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_profiles(fit)
#' plot_profiles(fit, scale = "standardized")
#' plot_profiles(fit, what = "bars")
#' @export
plot_profiles <- function(x, statistic = c("mean", "median", "mode"),
                          scale = c("raw", "standardized"), intervals = TRUE,
                          labels = TRUE, data = NULL, main = NULL,
                          subtitle = NULL,
                          what = c("lines", "bars", "heatmap", "raincloud",
                                   "parallel", "pairs", "all")) {
  .gg_require_fit(x, "plot_profiles", substitute(x))
  what <- .latents_match_arg(what, eval(formals(plot_profiles)$what), "what")
  statistic <- .latents_match_arg(statistic, eval(formals(plot_profiles)$statistic),
                                  "statistic")
  scale <- .latents_match_arg(scale, eval(formals(plot_profiles)$scale), "scale")
  titles <- c("main", "subtitle")
  # The arguments each view takes; which plot() view each one draws is in
  # .latents_named_plot_registry().
  .multilpa_plot_grouped(x, what, list(
    lines = c("statistic", "scale", "intervals", "labels", "data", titles),
    bars = c("scale", "intervals", "data", titles),
    heatmap = titles,
    raincloud = c("scale", titles),
    parallel = titles,
    pairs = titles),
    .multilpa_supplied_arguments(match.call(), environment()), "plot_profiles")
}

#' Plot each profile's probability of one response category on every categorical or ordinal indicator
#'
#' @description
#' `plot_responses()` shows how likely each profile or class is to select one
#' response category across categorical or ordinal indicators. It draws one
#' line per profile on a `0` to `1` scale, connecting the probability of the
#' chosen category on each indicator. When the fit has standard errors,
#' categorical indicators display 95% intervals calculated on the logit scale.
#'
#' @details
#' Use `plot_responses()` after fitting a latent class or profile model when
#' you want a quick side-by-side comparison of one category across indicators.
#' Passing `category = "last"` is convenient for binary items coded so the last
#' category represents endorsement. Check the subtitle when `intervals = TRUE`
#' to confirm whether uncertainty bands were actually plotted.
#'
#' @param x A fitted profile, class, or transition model that includes
#'   categorical or ordinal indicators. It accepts output from [lca()],
#'   [multilca()], [lpa()], or [multilpa()] with or without membership
#'   covariates, as well as [lta()] with categorical indicators. An [lta()] fit
#'   with ordinal or count indicators, covariates, weights, a stayer class,
#'   second-order or occasion-specific transitions, or occasion-specific
#'   measurement is not drawn; inspect those probabilities with
#'   `get_results(x, "responses")` or `get_results(x, "ordinal")`. A fit with
#'   `known_class` or with a `distribution` other than the normal one is not
#'   accepted.
#' @param category The response category whose probability is plotted, which
#'   must exist on every indicator. The default `"last"` uses the final category
#'   of each indicator, such as `"yes"` for a no/yes indicator. You can also pass
#'   `"first"`, a category label such as `"yes"`, or a whole-number index such as
#'   `2`.
#' @param intervals Controls whether 95% intervals from [parameter_inference()]
#'   are drawn on the plot. The default `TRUE` adds them when standard errors are
#'   available; if standard errors are absent, the plot omits them and explains
#'   why in the subtitle. Probabilities estimated at `0` or `1` have no interval,
#'   and `FALSE` skips both calculation and drawing.
#' @param labels Controls how profiles are identified on the chart. The default
#'   `TRUE` prints each profile name at the end of its line, while `FALSE`
#'   displays a legend instead.
#' @param data The data frame used to fit the model, supplied only to compute
#'   intervals. The default `NULL` reuses the data stored inside `x`.
#' @param main Title text for the plot as a single string. The default `NULL`
#'   keeps the default title for this view.
#' @param subtitle Subtitle text for the plot as a single string. The default
#'   `NULL` keeps the default subtitle for this view.
#' @return
#' A ggplot object that renders the figure when printed. The function stops
#' with an informative message if `x` is not a fitted model, lacks categorical
#' or ordinal indicators, belongs to a model family without a response view, or
#' uses a `category` value missing from any indicator.
#' @seealso
#' [plot_profiles()] for continuous indicators; [plot_heatmap()] for every
#' category at once.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media", "sports"),
#'            n_classes = 2, n_starts = 2, seed = 1)
#' plot_responses(fit)
#' plot_responses(fit, category = "no")
#' @export
plot_responses <- function(x, category = "last", intervals = TRUE,
                           labels = TRUE, data = NULL, main = NULL,
                           subtitle = NULL) {
  .gg_require_fit(x, "plot_responses", substitute(x))
  .latents_draw_named(x, "plot_responses", "",
                      .multilpa_supplied_arguments(match.call(), environment()))
}

#' Plot sequences of assigned profiles
#'
#' @description
#' `plot_sequences()` draws each group's sequence of assigned profiles as a row
#' of coloured cells. Each row represents one group, and each cell represents
#' one occasion coloured by the most likely profile for that observation. Rows
#' inside a block are ordered by each group's most frequent profile so similar
#' sequences appear together. An occasion without an observation appears in
#' grey, and an occasion absent from the data is left blank.
#'
#' @param x A fitted model with ordered occasions. It accepts a transition fit
#'   from [lta()] (except one with `measurement = "occasion"`, whose profiles
#'   vary by occasion) or a profile or class fit from [lpa()], [lca()],
#'   [multilpa()], or [multilca()] created with `time`, with or without
#'   membership covariates.
#' @param labels Controls whether rows are grouped into labelled strips. When
#'   `TRUE` (the default), the plot uses one block per group class if the fit has
#'   two or more group classes, and otherwise one block per most frequent
#'   profile. When `FALSE`, all rows appear in one block without strips in the
#'   same order.
#' @param cell_labels Controls whether profile numbers are printed inside
#'   cells. When `TRUE` (the default), numbers appear on grids with at most 60
#'   rows and 40 occasions; larger grids rely on colour, with a dash still
#'   marking an unobserved occasion when noise or absent occasions are present.
#'   When `FALSE`, numbers are never printed.
#' @param main Optional plot title as a single string. The default `NULL` keeps
#'   the view's own title.
#' @param subtitle Optional plot subtitle as a single string. The default
#'   `NULL` keeps the view's own subtitle.
#' @param time Column name in the fitted data used to order each group's
#'   observations when a profile or class fit was created without `time`, such as
#'   experience-sampling timestamps. Observations are placed at positions 1, 2,
#'   3, and so on within each group, so groups need not share occasions; a
#'   missing value is allowed only on a row with no observation, which is
#'   omitted. The values must not repeat within a group, and numbers must not be
#'   stored as text. A fit that already has `time` does not take the argument.
#'   The default `NULL` uses the fit's existing `time` values shared across
#'   groups.
#' @return
#' A ggplot object that renders the sequence plot when printed.
#' @seealso
#' [plot_transitions()] for the transition matrix. For tabular sequences, use
#' `get_results(x, "sequences")` for profile, class, or basic transition fits,
#' and `get_results(x, "assignments")`, with one row per observation and its
#' profile, for a general transition fit (the extensions listed in [lta()]).
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lta(course_engagement, c("browse", "lectures", "forum_read"),
#'            id = "student", n_profiles = 2, time = "sequence",
#'            n_starts = 2, seed = 1)
#' plot_sequences(fit)
#' @export
plot_sequences <- function(x, labels = TRUE, cell_labels = TRUE, main = NULL,
                           subtitle = NULL, time = NULL) {
  .gg_require_fit(x, "plot_sequences", substitute(x))
  if (!is.null(time)) x <- .multilpa_order_within_groups(x, time)
  call <- match.call()
  call$time <- NULL
  .latents_draw_named(x, "plot_sequences", "",
                      .multilpa_supplied_arguments(call, environment()))
}

#' Give a fit made without `time` each group's order by one of its columns
#'
#' @param x A profile or class fit made without `time`, carrying its data.
#' @param time A column name of `x$data`.
#' @return `x` with `time_values` set to each row's position within its group
#'   in the order of `time` (`NA` on an unobserved row without a value) and
#'   `time` set to the axis title.
#' @noRd
.multilpa_order_within_groups <- function(x, time) {
  .latents_require(
    "`time` must be NULL or a single column name" =
      is.character(time) && length(time) == 1L && !is.na(time))
  if (!is.null(x$time_values)) {
    stop(errorCondition(sprintf(paste(
      "This fit was made with `time = \"%s\"`, which already orders its",
      "sequences. Leave `time` out of plot_sequences()."), x$time %||% "time"),
      class = c("latents_bad_time", "latents_bad_argument"), call = NULL))
  }
  data <- x$data
  if (!is.data.frame(data) || nrow(data) != length(x$group_index) ||
      !time %in% names(data)) {
    stop(errorCondition(sprintf(
      "`time` names `%s`, which the data of this fit does not have.%s", time,
      .latents_did_you_mean(time, names(data))),
      class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  values <- data[[time]]
  observed <- .multilpa_informative_rows(x)
  if (anyNA(values[observed])) {
    stop(errorCondition(sprintf(
      "`%s` is missing on rows that observed something, so they cannot be ordered.",
      time), class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  known <- !is.na(values)
  if (any(vapply(split(values[known], x$group_index[known]),
                 function(v) anyDuplicated(v) > 0L, logical(1)))) {
    stop(errorCondition(sprintf(
      "`%s` repeats within a group, so the order of those rows is not defined.",
      time), class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  .lta_check_time_order(values[known], time)
  positions <- rep(NA_integer_, length(values))
  positions[known] <- unsplit(
    lapply(split(values[known], x$group_index[known]),
           function(v) as.integer(rank(v, ties.method = "first"))),
    x$group_index[known])
  x$time_values <- positions
  x$time <- sprintf("Position within group, in order of %s", time)
  x
}

#' Plot how common each profile is within each group class of a two-level model
#'
#' @description
#' `plot_prevalence()` draws how common each latent profile is within each
#' group class of a fitted model. This comparison shows what a two-level model
#' adds beyond a one-level model. The plot draws one line per group class,
#' labelled with that class's share of the groups, connecting the probability
#' of each profile inside that class.
#'
#' @details
#' Use `plot_prevalence()` after fitting a model when you want to see whether
#' group classes differ in which profiles they contain. For a model with
#' membership covariates, prevalence depends on each unit's covariates, so no
#' single prevalence view is drawn. Transition fits from [lta()], growth
#' mixture models, mixture regressions, and additive fits also have no
#' prevalence view.
#'
#' @param x The fitted object to plot. It accepts a profile or class fit from
#'   [lpa()], [lca()], [multilpa()], or [multilca()] without membership
#'   covariates, which draws profile probabilities within each group class (or a
#'   single line of overall shares when there is one group class or none). It
#'   also accepts a cross-level fit, which draws stacked bars of profile shares
#'   inside each group class, or pooled imputations from [pool_imputations()],
#'   which show pooled profile-level parameters and intervals beside each
#'   imputation's values. These parameters are the profile probabilities within
#'   each group class, or the membership coefficients of a model with profile
#'   covariates. A fit with `known_class` or with a `distribution` other than the
#'   normal one is not accepted.
#' @param labels Controls where group-class names appear on a profile or class
#'   fit. The default is `TRUE`, which writes each group class's name at the end
#'   of its line, while `FALSE` uses a legend instead. Supplying `labels` for a
#'   cross-level fit or pooled imputations is not supported.
#' @param main Sets the main plot title as a single character string. The
#'   default is `NULL`, which keeps the view's own title.
#' @param subtitle Sets the plot subtitle as a single character string. The
#'   default is `NULL`, which keeps the view's own subtitle.
#' @return
#' A `ggplot` object that draws the plot when printed.
#' @seealso
#' [plot_sizes()] for the class sizes at each level, and
#' `get_results(x, "profile_probabilities")` for the table.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- multilpa(course_engagement, c("browse", "lectures", "forum_read"),
#'                 "student", n_profiles = 2, n_group_classes = 2,
#'                 n_starts = 2, seed = 1)
#' plot_prevalence(fit)
#' @export
plot_prevalence <- function(x, labels = TRUE, main = NULL, subtitle = NULL) {
  .gg_require_fit(x, "plot_prevalence", substitute(x))
  .latents_draw_named(x, "plot_prevalence", "",
                      .multilpa_supplied_arguments(match.call(), environment()))
}

#' Plot class separation diagnostics
#'
#' @description
#' `plot_diagnostics()` draws plots that show how clearly a fitted latent model
#' separates its classes. Each of the four diagnostic views is also available
#' as its own function: [plot_sizes()], [plot_posteriors()], [plot_entropy()],
#' and [plot_avepp()].
#'
#' @details
#' When `what = "all"`, the function omits views that do not apply to the fit.
#' For a fit with one profile, `"posteriors"` and `"entropy"` are omitted,
#' while `"sizes"` and `"avepp"` remain. For a fit with a noise component, only
#' `"sizes"` is drawn, and group views are omitted. Group views are also
#' omitted when a fit has fewer than two group classes.
#'
#' Models outside the supported sets, such as general transition fits (the
#' extensions listed in [lta()]), additive or cross-level fits, and pooled
#' imputations, do not draw through `plot_diagnostics()`. The standalone
#' functions [plot_sizes()], [plot_posteriors()], [plot_entropy()], and
#' [plot_avepp()] handle those fits, except for pooled imputations.
#'
#' @param x A fitted model object. Profile, class, and transition fits from
#'   [lpa()], [lca()], [multilpa()], or [multilca()] (with or without membership
#'   covariates), as well as basic transition fits from [lta()], support every
#'   diagnostic view. Growth mixture and mixture regression fits support only
#'   `"posteriors"`, each unit's posterior probability of its most likely class,
#'   so `"all"` returns that single view.
#' @param what The diagnostic view to draw, defaulting to `"all"`. `"sizes"`
#'   shows the effective number of observations in each profile (the sum of their
#'   posterior probabilities) as bars labelled with the count and its share.
#'   `"posteriors"` plots each observation's posterior probability for its
#'   assigned profile, with chance marked at `1 / k` for `k` profiles.
#'   `"entropy"` plots each observation's relative entropy, where `0` means
#'   certain and `1` means flat. `"avepp"` shows the average posterior
#'   probability matrix, with the profiles the observations are assigned to in
#'   rows, their mean posterior probability of every profile in columns, and
#'   classification accuracy on the diagonal. `"group_sizes"`,
#'   `"group_posteriors"`, `"group_entropy"`, and `"group_avepp"` draw the same
#'   four views for group classes.
#' @param main A character string for the plot title. The default is `NULL`,
#'   which keeps the view's own title. Changing it replaces the title across the
#'   drawn plots.
#' @param subtitle A character string for the plot subtitle. The default is
#'   `NULL`, which keeps the view's own subtitle. Changing it replaces the
#'   subtitle across the drawn plots.
#' @return
#' A single plot object when one view is requested, or a named list of plot
#' objects when `what = "all"`. Printing the returned object renders the plot
#' or plots.
#' @seealso
#' [diagnostics()] and [get_checks()] for the tables behind the views.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_diagnostics(fit, what = "avepp")
#' plot_diagnostics(fit, what = "sizes")
#' @export
plot_diagnostics <- function(x, what = c("all", "sizes", "posteriors",
                                         "entropy", "avepp", "group_sizes",
                                         "group_posteriors", "group_entropy",
                                         "group_avepp"),
                             main = NULL, subtitle = NULL) {
  .gg_require_fit(x, "plot_diagnostics", substitute(x))
  what <- .latents_match_arg(what, eval(formals(plot_diagnostics)$what), "what")
  .gg_require()
  # The other fitted models draw their posteriors in their own plot(), as
  # .latents_named_plot_registry() maps them.
  if (!identical(.latents_plot_kind(x), "profile_model")) {
    individual <- c("sizes", "posteriors", "entropy", "avepp")
    return(.multilpa_plot_grouped(
      x, what, stats::setNames(rep(list(c("main", "subtitle")), 4L), individual),
      .multilpa_supplied_arguments(match.call(), environment()),
      "plot_diagnostics"))
  }
  # Profile, class and transition fits carry posteriors and effective counts;
  # a fit with two or more group classes carries them for its groups too, and
  # each view draws either level from the same code.
  views <- list(sizes = .gg_view_sizes, posteriors = .gg_view_posteriors,
                entropy = .gg_view_entropy, avepp = .gg_view_avepp)
  group_views <- lapply(views, \(view) \(x, main, subtitle)
                        view(x, main, subtitle, level = "groups"))
  names(group_views) <- paste0("group_", names(views))
  if (!identical(what, "all")) {
    if (what %in% names(group_views)) {
      .multilpa_require_case_posteriors(x, what, level = "groups")
      return(group_views[[what]](x, main, subtitle))
    }
    if (!identical(what, "sizes")) {
      .multilpa_refuse_noise(x, sprintf("plot_diagnostics(what = \"%s\")", what))
    }
    return(views[[what]](x, main, subtitle))
  }
  if (isTRUE(x$noise)) views <- views["sizes"] else
    if (ncol(x$subject_posteriors) < 2L) views <- views[c("sizes", "avepp")]
  if (.gg_has_group_classes(x) && !isTRUE(x$noise)) {
    views <- c(views, group_views)
  }
  .gg_plots(lapply(views, \(view) view(x, main, subtitle)))
}

#' Plot the estimated probability of moving from each profile to each profile between occasions
#'
#' @description
#' `plot_transitions()` plots the estimated transition matrix of a latent
#' transition model as a grid of tiles. Rows represent the profile at one
#' occasion, columns represent the profile at the next occasion, and each tile
#' shows the transition probability. Each row sums to one, with one panel per
#' group class.
#'
#' @param x A transition fit returned by [lta()]. For a basic transition fit
#'   with continuous or categorical indicators and one first-order matrix across
#'   occasions, panels show each class's estimated matrix and its share of
#'   groups; rows with no expected moves out of their profile are not estimated
#'   from data and have parenthesised labels. For extended fits (ordinal or count
#'   indicators, covariates, weights, a stayer class, second-order or
#'   occasion-specific transitions, or occasion-specific measurement), panels
#'   show model-implied probabilities averaged over observed groups, split by
#'   occasion when the transitions differ by occasion. For second-order
#'   transitions only the move into the second occasion is drawn. A profile or
#'   class fit has no transitions, even when it was made with `time`. An [lta()]
#'   fit with a random intercept or in continuous time is drawn by `plot()`
#'   instead.
#' @param main A character string giving the plot title. The default is `NULL`,
#'   which keeps the view's own title. Changing it replaces the title text.
#' @param subtitle A character string giving the plot subtitle. The default is
#'   `NULL`, which keeps the view's own subtitle. Changing it replaces the
#'   subtitle text.
#' @return
#' A ggplot object that draws the plot when printed.
#' @seealso
#' [plot_sequences()] for the assigned profiles over time;
#' `get_results(x, "transitions")` for the probabilities as a table;
#' [get_tna()] hands the transitions to the `tna` package.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lta(course_engagement, c("browse", "lectures", "forum_read"),
#'            id = "student", n_profiles = 2, time = "sequence",
#'            n_starts = 2, seed = 1)
#' plot_transitions(fit)
#' @export
plot_transitions <- function(x, main = NULL, subtitle = NULL) {
  .gg_require_fit(x, "plot_transitions", substitute(x))
  .latents_draw_named(x, "plot_transitions", "",
                      .multilpa_supplied_arguments(match.call(), environment()))
}

#' Plot how classes split or rearrange across solutions
#'
#' @description
#' `plot_tree()` draws a clustering tree from an enumeration grid. The tree
#' shows whether adding one class splits an existing class or rearranges the
#' classes. Each row represents one solution, and each bar shows a class's
#' share of the units. A band between two rows shows where the units of a class
#' go in the next solution, and is as wide as the share of all units the two
#' classes have in common. Colours track classes across rows, and a new colour
#' marks a class that split off.
#'
#' @param x An enumeration grid returned by [enumerate_classes()],
#'   [enumerate_lpa()], [enumerate_lca()], or [enumerate_regressions()]. A family
#'   grid from `enumerate_classes(family = )` contains group classes only, so its
#'   trees display groups. A grid over distributions is not accepted.
#' @param main,subtitle The plot title and subtitle, each one string. The
#'   default `NULL` keeps the view's own title or subtitle.
#' @param n_group_classes,n_profiles,model Select which trees and rows to draw,
#'   with `NULL` keeping every converged candidate. At the individual level,
#'   `n_group_classes` and `model` choose the trees and `n_profiles` chooses the
#'   rows. At the group level, `n_profiles` and `model` choose the trees and
#'   `n_group_classes` chooses the rows. Passing one count for the rows compares
#'   that solution across trees as one tree, as in
#'   `plot_tree(x, n_profiles = 4, n_group_classes = c(2, 5))`.
#' @param candidates Two or more candidate names drawn as rows of one tree in
#'   the given order. This argument cannot be used with `n_group_classes`,
#'   `n_profiles`, or `model`.
#' @param from,to Two solutions compared as a two-row tree. Each can be given
#'   as `c(n_profiles, n_group_classes)` with one count meaning one group class,
#'   or as a candidate name, such as
#'   `plot_tree(x, from = c(3, 3), to = c(4, 3))`. Supply both together, and do
#'   not combine them with `candidates`.
#' @param level The unit level divided by the tree:
#'   * `"individuals"` (default): Divides observations into profiles along
#'     numbers of profiles for one group-class count and covariance structure.
#'   * `"groups"`: Divides groups into group classes along numbers of group
#'     classes for one profile count, requiring at least two counts. This is the
#'     default for a family grid.
#' @param combine Controls layout across trees. `FALSE` (default) returns one
#'   plot per tree, and `TRUE` places all trees in one combined plot.
#' @return
#' When there is one tree or `combine = TRUE`, the function returns a ggplot
#' object. Otherwise it returns a named list of ggplot objects for the trees.
#' @seealso
#' [get_tree()] for the flows as a table, and [plot_enumeration()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_tree(grid)
#' plot_tree(grid, from = 2, to = 3)
#' @export
plot_tree <- function(x, main = NULL, subtitle = NULL, n_group_classes = NULL,
                      n_profiles = NULL, model = NULL, candidates = NULL,
                      from = NULL, to = NULL,
                      level = c("individuals", "groups"), combine = FALSE) {
  .latents_require_grid_views(x, "tree", "plot_tree")
  # A family grid's candidates have group classes only, so its tree is theirs.
  if (identical(level, eval(formals(plot_tree)$level)) &&
      identical(.latents_grid_kind(x), "families")) level <- "groups"
  level <- .latents_check_tree_arguments(level, n_profiles, n_group_classes,
                                         model, combine)
  candidates <- .latents_tree_candidates(x, candidates, from, to, model)
  if (!is.null(from)) model <- NULL
  .gg_require()
  .gg_view_tree(x, level = level, n_profiles = n_profiles,
                n_group_classes = n_group_classes, model = model,
                candidates = candidates, combine = combine, main = main,
                subtitle = subtitle)
}

#' Plot the evidence for choosing the number of classes from an enumeration grid
#'
#' @description
#' `plot_selection()` draws five views of an enumeration grid to help
#' researchers weigh candidate class counts. The views show how much a
#' criterion improves with each added class, how the criterion behaves across
#' the grid, the size of the smallest class, whether estimates can be trusted,
#' and how sharply candidates classify cases. None of these views selects a
#' model. Each view is also available as its own plotting function.
#'
#' @param x An enumeration grid returned by [enumerate_classes()],
#'   [enumerate_lpa()], [enumerate_lca()], or [enumerate_regressions()]. A family
#'   grid from `enumerate_classes(family = )` has no profile counts to lay out
#'   the other views, so it draws `"diagnostics"` only and does not accept the
#'   default `"all"`. A grid over distributions,
#'   `enumerate_lpa(distribution = )`, is not accepted.
#' @param what Which view to draw, with `"all"` as the default:
#'   * `"all"`: Returns all five views below as a list.
#'   * `"deltas"`: Plots the decrease in `using` with each added class and group
#'     class ([plot_deltas()]).
#'   * `"heatmap"`: Plots `using` across class and group-class counts relative to
#'     its lowest value ([plot_heatmap()]).
#'   * `"smallest"`: Plots the smallest class share for each candidate, with a
#'     dashed line at `5%` ([plot_sizes()]).
#'   * `"trust"`: Plots convergence, bound estimates, and how many starts reached
#'     the best log likelihood ([plot_trust()]).
#'   * `"diagnostics"`: Plots relative entropy and the lowest average posterior
#'     probability for each candidate, with `cutoff` drawn as a dashed line
#'     ([plot_entropy()], [plot_avepp()]).
#' @param using Criterion column from the grid used by `"deltas"` and
#'   `"heatmap"`. When omitted, it defaults to `"bic_groups"` on profile or class
#'   grids and `"bic"` on transition or regression grids.
#' @param cutoff Average posterior probability threshold drawn as a dashed line
#'   by `"diagnostics"`. It must be a single number greater than `0` and at most
#'   `1`, defaulting to `0.8`.
#' @param main Plot title as a single string, or `NULL` (default) to keep each
#'   view's own title.
#' @param subtitle Plot subtitle as a single string, or `NULL` (default) to
#'   keep each view's own subtitle.
#' @return
#' For a single view, a `ggplot` object that draws the plot when printed. For
#' `what = "all"`, a named list of the five `ggplot` objects (`"deltas"`,
#' `"heatmap"`, `"smallest"`, `"trust"`, and `"diagnostics"`), which draws
#' every plot when printed.
#' @seealso
#' [get_deltas()], [get_knees()] and [get_best()] for the tables;
#' [plot_enumeration()] for the information criteria; [plot_views()] lists the
#' views a grid offers.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_selection(grid, what = "deltas")
#' plot_selection(grid, what = "trust")
#' @export
plot_selection <- function(x, what = c("all", "deltas", "heatmap", "smallest",
                                       "trust", "diagnostics"),
                           using = "bic_groups", cutoff = 0.8, main = NULL,
                           subtitle = NULL) {
  views <- .latents_grid_views(x, "plot_selection")
  what <- .latents_match_arg(what, eval(formals(plot_selection)$what), "what")
  view <- if (identical(what, "all")) "selection" else what
  .latents_require_grid_views(x, view, "plot_selection")
  # Each kind of grid reads its own criterion unless `using` names one.
  plot_enumeration(x, what = view,
                   using = if (missing(using)) views$using else using,
                   cutoff = cutoff, main = main, subtitle = subtitle)
}
