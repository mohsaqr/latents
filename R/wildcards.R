# Wild-card verbs: one function per picture or table, each taking any object
# the package returns. The function's name is the choice; there is no `what`.
# They read the object and call the existing method that draws or computes
# that view, so a view looks and computes exactly as it does through plot(),
# plot_diagnostics(), plot_enumeration(), diagnostics() and get_results().

#' The kind of object a wild-card verb was given
#'
#' @param x Any object.
#' @return One string: a fit kind of `.latents_plot_kind()`, `"grid"`,
#'   `"comparison"`, `"bootstrap_lrt"`, `"bootstrap"`, `"sensitivity"`, or
#'   `NA` for an object of no kind the package returns.
#' @noRd
.latents_wild_kind <- function(x) {
  if (inherits(x, .latents_enumeration_classes)) return("grid")
  results <- c(latents_comparison = "comparison",
               multilpa_bootstrap_lrt = "bootstrap_lrt",
               latents_bootstrap = "bootstrap",
               latents_sensitivity = "sensitivity")
  matched <- results[intersect(class(x), names(results))]
  if (length(matched) > 0L) return(unname(matched[1L]))
  .latents_plot_kind(x)
}

#' Which existing view each wild-card plot verb draws, per kind of object
#'
#' Fits of profiles, classes and transitions (`profile_model`) draw through
#' `plot(x, what = )`, or through `plot_diagnostics()` for the four
#' classification views, which then add the group level of a fit with group
#' classes. Regression and growth fits draw through `plot(x, what = )`, grids
#' through `plot_enumeration(x, what = )`, and comparisons through `plot(x)`.
#' @return A named list, one element per verb: a named character vector,
#'   kind -> view.
#' @noRd
.latents_wild_views <- function() {
  regression <- c("growth_mixture", "trajectory_regression", "mixture_regression")
  # Every fitted family classifies units; those whose own plot() has no
  # classification view draw it from their posteriors (.latents_wild_classes()).
  classified <- c("profile_model", regression, "group_class_family",
                  "cross_level", "general_transitions")
  each <- function(kinds, view) stats::setNames(rep(view, length(kinds)), kinds)
  list(
    plot_bars = c(profile_model = "bars"),
    plot_heatmap = c(profile_model = "heatmap", grid = "heatmap"),
    plot_raincloud = c(profile_model = "raincloud"),
    plot_parallel = c(profile_model = "parallel"),
    plot_pairs = c(profile_model = "pairs"),
    plot_sizes = c(each(classified, "sizes"), grid = "smallest"),
    plot_entropy = c(each(classified, "entropy"), grid = "entropy"),
    plot_posteriors = each(classified, "posteriors"),
    plot_avepp = c(each(classified, "avepp"), grid = "avepp"),
    plot_trajectories = c(growth_mixture = "trajectories",
                          growth_integrated = "trajectories",
                          multivariate_regression = "trajectories",
                          survival_mixture = "survival",
                          trajectory_regression = "trajectories",
                          mixture_regression = "fitted"),
    plot_individuals = each(regression[1:2], "individuals"),
    plot_classification = each(regression[1:2], "classification"),
    plot_coefficients = each(c(regression, "growth_integrated", "multivariate_regression",
                                    "survival_mixture"),
                             "coefficients"),
    plot_criteria = c(grid = "all", comparison = NA_character_),
    plot_deltas = c(grid = "deltas"),
    plot_trust = c(grid = "trust"))
}

#' Draw one wild-card view of any object
#'
#' @param x Any object; a diagnostics result is drawn from its fit.
#' @param verb The calling verb, the key of `.latents_wild_views()`.
#' @param expression The caller's `substitute(x)`, for messages.
#' @param main,subtitle Titles, passed to the drawing method.
#' @param ... Further arguments of a view the fit's own plot() draws, such as
#'   `persons` for the individuals view; passed only to that plot() call.
#' @return A ggplot object, or a `latents_plots` list of the individual and
#'   group levels for a classification view of a fit with group classes.
#' @noRd
.latents_wild_plot <- function(x, verb, expression, main, subtitle, ...) {
  if (inherits(x, "multilpa_diagnostics")) x <- x$fit
  kind <- .latents_wild_kind(x)
  if (is.na(kind)) .latents_wild_refuse_object(x, verb, expression)
  views <- .latents_wild_views()[[verb]]
  if (!kind %in% names(views)) .latents_wild_refuse_view(x, kind, verb)
  view <- views[[kind]]
  # Every refusal is this verb's own, naming the verbs that do draw this
  # object; an existing method's refusal would advise a `what =` instead.
  if (!.latents_wild_applies(x, kind, view)) .latents_wild_refuse_view(x, kind, verb)
  .gg_require()
  if (identical(kind, "grid")) {
    return(plot_enumeration(x, what = view, main = main, subtitle = subtitle))
  }
  if (is.na(view)) return(plot(x, main = main, subtitle = subtitle))
  classification <- c("sizes", "posteriors", "entropy", "avepp")
  if (identical(kind, "profile_model") && view %in% classification) {
    individuals <- plot_diagnostics(x, what = view, main = main, subtitle = subtitle)
    # The group level is a second classification only when there are two or
    # more group classes; a noise fit draws the sizes alone, as
    # plot_diagnostics(what = "all") does.
    groups_too <- .gg_has_group_classes(x) &&
      (identical(view, "sizes") || !isTRUE(x$noise))
    if (!groups_too) return(individuals)
    groups <- plot_diagnostics(x, what = paste0("group_", view), main = main,
                               subtitle = subtitle)
    return(.gg_plots(list(individuals = individuals, groups = groups)))
  }
  # The other families' own "posteriors" views are not this view: regressions
  # draw every row's raw posterior (zero-weight rows included, groups left
  # out), and trajectory and growth fits alias it to the stacked membership
  # chart of plot_classification(). Every classification view of these
  # families is drawn from the eligible, weighted posteriors instead.
  if (view %in% classification) {
    return(.latents_wild_classes(x, view, verb, main, subtitle))
  }
  # A view the fit's own plot() does not offer (the case-level views of a
  # transition fit) is refused here, by class, rather than by match.arg().
  if (!view %in% .latents_plot_offered_views(x)) .latents_wild_refuse_view(x, kind, verb)
  plot(x, what = view, main = main, subtitle = subtitle, ...)
}

#' A classification view drawn from any fit's posteriors
#'
#' For the families whose own plot() has no such view. Each classifying level
#' with two or more classes is drawn (sizes also with one); two levels give a
#' `latents_plots` list with `individuals` and `groups`.
#' @param x A fitted model of a family other than profiles, classes and
#'   homogeneous transitions.
#' @param view `"sizes"`, `"posteriors"`, `"entropy"` or `"avepp"`.
#' @param verb The calling verb, for messages.
#' @param main,subtitle Titles.
#' @return A ggplot object or a `latents_plots` list.
#' @noRd
.latents_wild_classes <- function(x, view, verb, main, subtitle) {
  levels <- .latents_wild_class_levels(x, view)
  units <- lapply(stats::setNames(names(levels), names(levels)),
                  \(level) .latents_wild_unit(x, level))
  units <- Filter(Negate(is.null), units)
  if (length(units) == 0L) {
    stop(errorCondition(sprintf(
      "%s(): %s has no classified units to draw.", verb, .latents_describe(x)),
      class = "latents_nothing_to_plot", call = NULL))
  }
  draw <- switch(view,
    sizes = .latents_wild_sizes,
    avepp = .latents_wild_avepp,
    posteriors = \(unit, main, subtitle) .latents_wild_strip(unit, "certainty", main, subtitle),
    entropy = \(unit, main, subtitle) .latents_wild_strip(unit, "entropy", main, subtitle))
  plots <- lapply(units, draw, main = main, subtitle = subtitle)
  if (length(plots) == 1L) plots[[1L]] else .gg_plots(plots)
}

#' One classifying level of any fit, in the form the drawers read
#' @param x A fitted model.
#' @param level `"individuals"` or `"groups"`.
#' @return A list: `posteriors` (eligible rows), `weights` (`NULL` when
#'   unweighted), `key` (one row per class: `class`, `rank`, `share`,
#'   `count`, `label`, `colour`, `shape`), `class_word`, `unit_word`, `total`;
#'   `NULL` when the level has no posteriors.
#' @noRd
.latents_wild_unit <- function(x, level) {
  pieces <- .latents_classification_inputs(x, level)
  posteriors <- pieces$posteriors
  if (is.null(posteriors) || identical(pieces$weights, NA) || nrow(posteriors) == 0L) {
    return(NULL)
  }
  weights <- pieces$weights %||% rep(1, nrow(posteriors))
  counts <- colSums(posteriors * weights)
  n_classes <- length(counts)
  share <- counts / sum(counts)
  ordering <- order(-share, seq_len(n_classes))
  rank <- integer(n_classes)
  rank[ordering] <- seq_len(n_classes)
  groups <- identical(level, "groups")
  class_word <- if (groups) "group class" else "class"
  level_key <- if (groups) "groups" else "profiles"
  class_names <- .latents_names(x, level_key, sprintf(
    "%s %d", .gg_capitalize(class_word), seq_len(n_classes)))
  label <- sprintf("%s (%s)", class_names, .gg_percent(share))
  key <- data.frame(class = seq_len(n_classes), rank = rank, share = share,
                    count = unname(counts),
                    label = factor(label, levels = label[ordering]),
                    colour = .latents_colours(x, level_key, rep_len(
                      if (groups) .gg_group_palette else .gg_okabe_ito, n_classes)[rank]),
                    shape = rep_len(.gg_shapes, n_classes)[rank],
                    stringsAsFactors = FALSE)
  list(posteriors = posteriors, weights = pieces$weights, key = key,
       class_names = class_names,
       assigned_names = .latents_names(x, level_key, as.character(seq_len(n_classes))),
       class_word = class_word, unit_word = if (groups) "group" else "unit",
       level = level, total = sum(counts))
}

#' Effective class sizes of one level, largest first
#' @noRd
.latents_wild_sizes <- function(unit, main, subtitle) {
  key <- unit$key
  key$class_label <- factor(as.character(key$label), levels = rev(levels(key$label)))
  key$bar_label <- sprintf("%.1f  (%.1f%%)", key$count, 100 * key$share)
  ggplot2::ggplot(key, ggplot2::aes(count, class_label, fill = label)) +
    ggplot2::geom_col(width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = bar_label), hjust = -0.08,
                       size = 3.4, colour = "grey20") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.24))) +
    .gg_scales(key, "fill") +
    .gg_titles(main, subtitle, sprintf("%s sizes", .gg_capitalize(unit$class_word)),
               sprintf(paste("Effective number of %ss (sum of posterior",
                             "probabilities); %s in total"), unit$unit_word,
                       format(round(unit$total), big.mark = ","))) +
    ggplot2::labs(x = sprintf("Effective %ss", unit$unit_word), y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Each unit's certainty or relative entropy by assigned class, with means
#' @noRd
.latents_wild_strip <- function(unit, value, main, subtitle) {
  posteriors <- unit$posteriors
  key <- unit$key
  k <- ncol(posteriors)
  assigned <- max.col(posteriors, ties.method = "first")
  # -sum p log p relative to log(K): 0 is certain, 1 is a flat posterior.
  entropy <- -rowSums(posteriors * log(pmax(posteriors, .Machine$double.xmin)))
  values <- if (identical(value, "certainty")) {
    pmin(posteriors[cbind(seq_len(nrow(posteriors)), assigned)], 1)
  } else pmax(entropy / log(k), 0)
  weights <- unit$weights %||% rep(1, length(values))
  y0 <- k + 1L - key$rank
  cases <- data.frame(value = values, class = assigned, y0 = y0[assigned],
                      class_label = key$label[assigned])
  # A deterministic spread within each class's band, so points do not overlap
  # in one line and the plot is identical on every draw.
  within <- stats::ave(cases$value, cases$class, FUN = \(v) rank(v, ties.method = "first"))
  cases$y <- cases$y0 + 0.5 * ((within * 0.618) %% 1 - 0.5)
  means <- data.frame(class = seq_len(k), y0 = y0,
                      value = vapply(seq_len(k), \(j) {
                        chosen <- assigned == j
                        if (!any(chosen)) NA_real_ else
                          sum(values[chosen] * weights[chosen]) / sum(weights[chosen])
                      }, numeric(1)))
  means <- means[!is.na(means$value), , drop = FALSE]
  means$label <- sprintf("mean %.2f", means$value)
  certainty <- identical(value, "certainty")
  reference <- if (certainty) 1 / k else 1
  ggplot2::ggplot(cases, ggplot2::aes(value, y, colour = class_label)) +
    ggplot2::geom_vline(xintercept = reference, linetype = "22",
                        colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_point(size = 1.1, alpha = 0.55) +
    ggplot2::geom_segment(data = means,
                          ggplot2::aes(x = value, xend = value,
                                       y = y0 - 0.32, yend = y0 + 0.32),
                          colour = "grey10", linewidth = 0.8, inherit.aes = FALSE) +
    ggplot2::geom_text(data = means,
                       ggplot2::aes(x = value, y = y0 + 0.34, label = label),
                       colour = "grey10", size = 3, vjust = 0,
                       hjust = if (certainty) 1.05 else -0.05, inherit.aes = FALSE) +
    ggplot2::scale_x_continuous(limits = if (certainty) c(1 / k, 1) else c(0, 1),
                                expand = ggplot2::expansion(mult = 0.02)) +
    ggplot2::scale_y_continuous(breaks = y0, labels = as.character(key$label),
                                limits = c(0.5, k + 0.5),
                                expand = ggplot2::expansion(0)) +
    .gg_scales(key, "colour") +
    ggplot2::coord_cartesian(clip = "off") +
    .gg_titles(main, subtitle,
               if (certainty) "Classification certainty" else "Classification uncertainty",
               if (certainty) {
                 sprintf("Posterior probability of each %s's assigned %s; dashed line: chance",
                         unit$unit_word, unit$class_word)
               } else {
                 sprintf(paste("Each %s's entropy relative to a flat posterior",
                               "(0 = certain, 1 = flat); relative entropy = %.3f"),
                         unit$unit_word,
                         .multilpa_relative_entropy(posteriors, unit$weights))
               }) +
    ggplot2::labs(x = if (certainty) sprintf("Posterior probability of the assigned %s",
                                             unit$class_word) else
                    sprintf("Relative %s entropy", unit$unit_word), y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Average posterior matrix of one level: assigned class by posterior class
#' @noRd
.latents_wild_avepp <- function(unit, main, subtitle) {
  posteriors <- unit$posteriors
  key <- unit$key
  averages <- .multilpa_average_posterior_matrix(posteriors, unit$weights)
  k <- ncol(averages)
  assigned <- tabulate(max.col(posteriors, ties.method = "first"), k)
  display <- order(key$rank)
  cells <- expand.grid(column = seq_len(k), row = seq_len(k))
  cells$average_posterior <- averages[cbind(cells$row, cells$column)]
  assigned_levels <- sprintf("Assigned %s (n = %d)", unit$assigned_names, assigned)
  cells$assigned_label <- factor(assigned_levels[cells$row],
                                 levels = rev(assigned_levels[display]))
  cells$posterior_label <- factor(unit$class_names[cells$column],
                                  levels = unit$class_names[display])
  cells$text_colour <- .gg_ink(.gg_probability_fill(cells$average_posterior))
  cells$label <- ifelse(is.na(cells$average_posterior), "",
                        sprintf("%.2f", cells$average_posterior))
  diagonal <- cells[cells$row == cells$column, , drop = FALSE]
  ggplot2::ggplot(cells, ggplot2::aes(posterior_label, assigned_label,
                                      fill = average_posterior)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
    ggplot2::geom_tile(data = diagonal, fill = NA, colour = "grey15", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = text_colour), size = 3.4) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Average\nposterior") +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle,
               sprintf("Average posterior probability of the %ss", unit$class_word),
               sprintf(paste("Mean posterior the %ss assigned to each %s place on",
                             "each %s; the outlined diagonal is classification",
                             "accuracy"), unit$unit_word, unit$class_word,
                       unit$class_word)) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    .gg_tile_theme()
}

#' The wild-card plot verbs that apply to this object
#' @param x The object (a diagnostics result already replaced by its fit).
#' @param kind Its kind of `.latents_wild_kind()`.
#' @return A character vector of verb names, ending with `plot_all`.
#' @noRd
.latents_wild_verbs_for <- function(x, kind) {
  views <- .latents_wild_views()
  mapped <- names(views)[vapply(views, \(v) kind %in% names(v), logical(1))]
  applies <- vapply(mapped, \(verb) .latents_wild_applies(x, kind, views[[verb]][[kind]]),
                    logical(1))
  c(.latents_wild_named_verbs(x, kind), mapped[applies], "plot_all")
}

#' Can this object draw this view?
#' @param x The object.
#' @param kind Its kind.
#' @param view The view a wild-card verb maps to for this kind.
#' @return A single logical.
#' @noRd
.latents_wild_applies <- function(x, kind, view) {
  if (is.na(view)) return(TRUE)
  if (identical(kind, "grid")) {
    views <- plot_views(x)
    return(view %in% views$type[views$supported %in% TRUE])
  }
  classification <- view %in% c("sizes", "posteriors", "entropy", "avepp")
  if (identical(kind, "profile_model")) {
    # A noise component leaves the profile posteriors short of one, so only
    # the sizes are drawn for it (as plot_diagnostics(what = "all") does).
    if (classification && isTRUE(x$noise)) return(identical(view, "sizes"))
    return(view %in% .multilpa_supported_views(x))
  }
  if (classification) return(length(.latents_wild_class_levels(x, view)) > 0L)
  view %in% .latents_plot_offered_views(x)
}

#' The classifying levels a classification view of a non-profile fit draws
#'
#' One class has sizes and a one-by-one AvePP matrix; its certainty and
#' entropy are constant by construction and are not drawn.
#' @param x A fitted model.
#' @param view The classification view.
#' @return A named integer vector (level -> number of classes).
#' @noRd
.latents_wild_class_levels <- function(x, view) {
  if (!inherits(x, .latents_model_classes)) return(integer())
  levels <- .latents_classifying_levels(x)
  levels[!is.na(levels) & (levels > 1L | view %in% c("sizes", "avepp"))]
}

#' The existing named plot functions that draw this fit
#'
#' [plot_profiles()], [plot_responses()], [plot_sequences()],
#' [plot_prevalence()] and [plot_transitions()] take any fit too; a refusal
#' names the ones whose view this fit has.
#' @param x The object.
#' @param kind Its kind.
#' @return A character vector of function names.
#' @noRd
.latents_wild_named_verbs <- function(x, kind) {
  if (!inherits(x, .latents_model_classes) && !identical(kind, "pooled")) {
    return(character())
  }
  registry <- .latents_named_plot_registry()
  rows <- registry[registry$kind %in% .latents_plot_kind(x) &
                     registry$what %in% c("", "lines") &
                     registry$verb != "plot_diagnostics", , drop = FALSE]
  available <- if (identical(kind, "profile_model")) .multilpa_supported_views(x) else
    .latents_plot_offered_views(x)
  unique(rows$verb[is.na(rows$view) | rows$view %in% available])
}

#' Refuse a view the object has no counterpart of
#' @noRd
.latents_wild_refuse_view <- function(x, kind, verb) {
  stop(errorCondition(sprintf(
    "%s() has nothing to draw for %s%s. For this object: %s.", verb,
    .latents_describe(x),
    if (isTRUE(x$noise)) " with a noise component" else "",
    paste(sprintf("%s()", .latents_wild_verbs_for(x, kind)), collapse = ", ")),
    class = c("latents_nothing_to_plot", "latents_bad_argument"), call = NULL))
}

#' Refuse an object the package did not return
#' @noRd
.latents_wild_refuse_object <- function(x, verb, expression) {
  label <- .latents_argument_label(expression, "x")
  stop(errorCondition(sprintf(paste(
    "%s() takes a fitted model, an enumeration grid, a comparison, a bootstrap",
    "test, a sensitivity analysis or diagnostics, but `%s` is %s."),
    verb, label, .latents_describe(x)),
    class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
}

#' Plot how many units each class holds, or the size of the smallest class of every candidate in a grid
#'
#' @description
#' `plot_sizes()` shows how many units belong to each class in a fitted latent
#' model, or how large the smallest class is across candidate models in an
#' enumeration grid. It helps researchers spot tiny classes before interpreting
#' profiles, classes, or transitions.
#'
#' @details
#' ## Fitted models
#'
#' When you pass a fitted model, `plot_sizes()` draws one horizontal bar per
#' class, ordered from largest at the top to smallest at the bottom. Each bar
#' shows the effective number of units in that class, calculated as the sum of
#' posterior probabilities across units. Each bar carries a label with that
#' count and its share of the total, and each class uses its own colour.
#'
#' Models can classify units at one level or two levels:
#'
#' * Individual-level classification assigns rows to profiles or classes.
#' * Group-level classification assigns higher-order units, such as students,
#'   to group classes.
#' * Models with two or more group classes alongside profiles produce two
#'   plots, one for each level.
#' * Additive models and mixture regressions with `class_level = "group"`
#'   classify groups only and return one plot.
#' * Models with a noise component plot the profile bars and omit noise cases
#'   from the bars, noting that exclusion in the caption.
#'
#' Supported model families include:
#'
#' * [lpa()]
#' * [lca()]
#' * [multilpa()]
#' * [multilca()]
#' * [lta()]
#' * [mixture_regression()]
#'
#' This coverage includes fits with covariates, growth mixtures, and the
#' additive and cross-level families of [multilpa()]. Some extensions have no
#' such plot: fits with known classes, growth mixtures with numerically
#' integrated random effects, regressions of several outcomes, continuous-time
#' survival mixtures, and [lta()] fits with a random intercept or in continuous
#' time. A [diagnostics()] result uses the same view as the fit it checked.
#'
#' ## Enumeration grids
#'
#' When you pass an enumeration grid, the horizontal axis shows the number of
#' classes and the vertical axis shows the estimated share of the smallest
#' class for each candidate. Separate lines distinguish numbers of group
#' classes and, when present, covariance structures. A dashed reference line
#' marks 5%. Grids that include group classes add a second panel for the
#' smallest group class, except grids from [enumerate_regressions()]. A
#' candidate with one class has no point.
#'
#' Supported grid sources include:
#'
#' * [enumerate_lpa()]
#' * [enumerate_lca()]
#' * [enumerate_classes()]
#' * [enumerate_regressions()]
#'
#' Grids from group-class families using `enumerate_classes(family = )` do not
#' have this view and are not accepted.
#'
#' @param x The object to plot, which controls whether the function draws class
#'   sizes or a grid summary. Passing a fitted model draws class counts, passing
#'   an enumeration grid draws smallest-class shares, and passing a diagnostics
#'   result draws the plot for the fit it checked.
#' @param main The main title displayed above the plot. The default is `NULL`,
#'   which keeps the text generated by the view. When two plots are returned,
#'   both receive the same title.
#' @param subtitle The subtitle displayed below the plot title. The default is
#'   `NULL`, which keeps the text generated by the view. When two plots are
#'   returned, both receive the same subtitle.
#' @return
#' A ggplot object for single-view inputs. A fit that classifies at both levels
#' returns a list of two ggplot objects named `individuals` and `groups`, and
#' printing that list draws both plots.
#' @seealso
#' [get_classification()] for class sizes in tabular form; [plot_posteriors()],
#' [plot_entropy()], and [plot_avepp()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_sizes(fit)
#'
#' # Two levels: profiles of the rows and group classes of the students
#' two_level <- multilpa(course_engagement, c("browse", "lectures", "forum_read"),
#'                       "student", n_profiles = 2, n_group_classes = 2,
#'                       n_starts = 2, seed = 1)
#' plot_sizes(two_level)
#'
#' # A grid: the smallest class of every candidate
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_sizes(grid)
#' @export
plot_sizes <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_sizes", substitute(x), main, subtitle)
}

#' Plot classification entropy
#'
#' @description
#' `plot_entropy()` shows how uncertain a latent classification is. For a
#' fitted model, it plots the entropy of each unit within its assigned class.
#' For an enumeration grid, it plots the relative entropy of every candidate
#' model. Researchers use it to compare class separation across models and to
#' spot units that sit between classes.
#'
#' @details
#' ## Fitted models
#'
#' Each point represents one classified unit, either an individual case or a
#' group. The horizontal axis shows the unit's entropy relative to a flat
#' posterior. A value of `0` means the unit belongs to one class with
#' certainty. A value of `1` means all classes are equally likely, marked by a
#' dashed line.
#'
#' Rows correspond to the most likely assigned classes, ordered with the
#' largest class at the top and colored separately. Points are spread within
#' each row so they do not overlap, and a short vertical bar marks the class
#' mean. The subtitle reports the relative entropy of the whole classification,
#' equal to `1` minus the mean of the points, so higher values indicate sharper
#' separation.
#'
#' A fit with two or more group classes alongside profiles produces two plots,
#' one at each level. A level with one class is not drawn. Models with only one
#' profile or class, or with a noise component, cannot be plotted.
#'
#' ## Enumeration grids
#'
#' The horizontal axis shows the number of classes, or the number of group
#' classes for grids of group-class families. The vertical axis shows the
#' relative entropy of each candidate, where higher values mean sharper
#' separation.
#'
#' Separate lines distinguish each number of group classes and, when present,
#' each covariance structure or model family. Grids with group classes show one
#' panel for individuals and one for groups. Candidates with a single class are
#' omitted.
#'
#' @param x The object to plot. It can be a fitted model from [lpa()], [lca()],
#'   [multilpa()], [multilca()], [lta()], or [mixture_regression()], including
#'   fits with covariates, growth mixtures, and the additive and cross-level
#'   families of [multilpa()]. It can also be an enumeration grid from
#'   [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()], or a [diagnostics()] result, which is drawn from
#'   the fit it checked. Some extensions have no such plot: fits with known
#'   classes, growth mixtures with numerically integrated random effects,
#'   regressions of several outcomes, continuous-time survival mixtures, and
#'   [lta()] fits with a random intercept or in continuous time.
#' @param main The title of the plot. The default is `NULL`, which keeps the
#'   view's own title. When two plots are returned, both receive the same title.
#' @param subtitle The subtitle of the plot. The default is `NULL`, which keeps
#'   the view's own subtitle. When two plots are returned, both receive the same
#'   subtitle.
#' @return
#' A `ggplot2` plot object. A model that classifies at both levels returns a
#' named list of two plot objects, `individuals` and `groups`, and printing the
#' list draws both.
#' @seealso
#' [get_entropy()] for relative entropy as a table; [plot_posteriors()] and
#' [plot_avepp()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_entropy(fit)
#'
#' # A grid: the relative entropy of every candidate
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_entropy(grid)
#' @export
plot_entropy <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_entropy", substitute(x), main, subtitle)
}

#' Plot the posterior probability of each unit's assigned class, by class
#'
#' @description
#' `plot_posteriors()` plots how certain each unit's classification is by
#' showing the posterior probability of its assigned class, grouped by class.
#'
#' @details
#' The plot displays one point per classified unit, whether a case or a group.
#' The horizontal axis shows the posterior probability of the unit's most
#' likely class, running from chance (`1 / k`, where `k` is the number of
#' classes, marked by a dashed line) to `1` (certainty).
#'
#' Rows represent assigned classes, ordered with the largest class at the top
#' and colored separately. Points are spread within each row to avoid overlap,
#' and a short vertical bar marks each class's mean posterior probability.
#'
#' A model with two or more group classes in addition to its profiles produces
#' two plots, one at each level. A level with only one class cannot be plotted,
#' so a single-class or single-profile fit is not accepted. Fits with a noise
#' component are also not accepted, and enumeration grids have no posterior
#' plot; use [plot_avepp()] or [plot_entropy()] for grids. Pooled imputations,
#' comparisons, bootstrap results and sensitivity analyses have no such plot
#' either.
#'
#' @param x Either a fitted model or a [diagnostics()] result created from a
#'   fit. Supported model families are [lpa()], [lca()], [multilpa()],
#'   [multilca()], [lta()], and [mixture_regression()], including fits with
#'   covariates, growth mixtures, and additive or cross-level [multilpa()]
#'   models. A fit with `known_class` or with a `distribution` other than the
#'   normal one is not accepted.
#' @param main Plot title. The default `NULL` keeps the view's own text, and
#'   when two plots are returned both receive the same title.
#' @param subtitle Plot subtitle. The default `NULL` keeps the view's own text,
#'   and when two plots are returned both receive the same subtitle.
#' @return
#' A `ggplot` object. When a model classifies units at both levels, the
#' function returns a list of two `ggplot` objects named `individuals` and
#' `groups`; printing the list draws both plots.
#' @seealso
#' [get_classification()] for the average posterior probability of each class
#' as a table; [plot_entropy()], [plot_avepp()]; [plot_classification()] for
#' every class probability of each person of a growth model.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_posteriors(fit)
#' @export
plot_posteriors <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_posteriors", substitute(x), main, subtitle)
}

#' Plot the average posterior probability matrix of a fit, or the lowest average posterior probability of every candidate
#'
#' @description
#' `plot_avepp()` plots the average posterior probability matrix of a fitted
#' model, showing how much probability units assigned to each class place on
#' every class. For an enumeration grid, it plots the lowest average posterior
#' probability of every candidate so you can judge class separation before
#' choosing a model.
#'
#' @details
#' For a fitted model, the function draws a square grid of tiles. Each row
#' represents the class to which units are assigned as their most likely class,
#' and its label shows how many units were assigned there. Each column
#' represents a class, and each tile displays the mean posterior probability
#' for that column's class among the units in that row, shaded darker for
#' higher values. The outlined diagonal holds the average posterior probability
#' of each class among its own assigned units, where values near `1` indicate
#' clear separation; a one-class model produces a single tile. When a fit
#' includes two or more group classes in addition to profiles, the function
#' draws two plots, one for each level.
#'
#' For an enumeration grid, the horizontal axis shows the number of classes, or
#' the number of group classes for grids of group-class models. The vertical
#' axis shows the lowest average posterior probability for each candidate,
#' taken as the smallest diagonal value. Separate lines distinguish numbers of
#' group classes and, when present, covariance structures or model families,
#' with a dashed reference line at `0.8`. Grids with group classes display
#' separate panels for individuals and groups, and
#' `plot_enumeration(x, what = "avepp", cutoff = )` draws the same view with a
#' different cutoff.
#'
#' @param x The object to plot, which controls which view is drawn. It accepts
#'   a fitted model from [lpa()], [lca()], [multilpa()], [multilca()], [lta()],
#'   or [mixture_regression()] (including fits with covariates, growth mixtures,
#'   and the additive and cross-level families of [multilpa()]), an enumeration
#'   grid from [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()], or a [diagnostics()] result, which is drawn from
#'   the fit it checked. A fit with a noise component has no such plot. Some
#'   extensions have no such plot: fits with known classes, growth mixtures with
#'   numerically integrated random effects, regressions of several outcomes,
#'   continuous-time survival mixtures, and [lta()] fits with a random intercept
#'   or in continuous time.
#' @param main The main title of the plot. The default is `NULL`, which keeps
#'   the text built into the view. When two plots are returned, both receive the
#'   same title.
#' @param subtitle The subtitle of the plot. The default is `NULL`, which keeps
#'   the text built into the view. When two plots are returned, both receive the
#'   same subtitle.
#' @return
#' A `ggplot2` plot object. When a model classifies units at both levels, the
#' function returns a list of two plot objects named `individuals` and
#' `groups`, and printing that list draws both.
#' @seealso
#' [get_avepp()] for the matrix as a table; [plot_entropy()],
#' [plot_posteriors()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_avepp(fit)
#'
#' # A grid: the lowest average posterior probability of every candidate
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_avepp(grid)
#' @export
plot_avepp <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_avepp", substitute(x), main, subtitle)
}

#' Plot profile means as tiles of profiles by indicators, or a grid's criterion as tiles of candidates
#'
#' @description
#' `plot_heatmap()` draws a grid of tiles to summarize latent-variable models
#' or enumeration grids at a glance. For a profile, class, or transition fit,
#' the rows show profiles or classes and the columns show indicators. For an
#' enumeration grid, each tile represents one candidate model and shows how far
#' its information criterion sits above the lowest value in the grid.
#'
#' @details
#' ## Continuous indicators
#'
#' For a fit with continuous indicators, each tile shows the profile mean minus
#' the observed mean, expressed in observed standard deviations. When the fit
#' uses sampling weights, weighted means and standard deviations are used. The
#' numerical value is printed inside the tile, with red below the mean, blue
#' above it, and white at the mean. Categorical, ordinal, count, and censored
#' indicators are omitted from these tiles and named in a caption.
#'
#' ## Categorical or ordinal indicators
#'
#' For a fit with only categorical or ordinal indicators, tiles display
#' response probabilities, with darker shading for higher probabilities. When
#' every indicator has two categories, each tile shows the probability of the
#' last category. When any indicator has more than two categories, the plot
#' creates one panel per profile, placing indicators in rows and categories in
#' columns. An indicator with two categories still shows only its last one
#' there.
#'
#' ## Enumeration grids
#'
#' For an enumeration grid, the horizontal axis shows the number of classes and
#' the vertical axis shows the number of group classes. Each tile labels how
#' far the candidate's criterion sits above the lowest value, such as `+12`,
#' marks the lowest candidate as `lowest`, and marks unfitted or non-converged
#' candidates with `x`. Darker shading indicates values closer to the lowest.
#' Profile or class grids use `bic_groups` (BIC with the number of groups as
#' the sample size), while transition or regression grids use `bic`. Grids with
#' multiple covariance structures split into one panel per structure, and
#' `plot_selection(x, what = "heatmap", using = )` draws the same layout with
#' another criterion.
#'
#' @param x Supply a fitted model or grid object from the package. Accepted
#'   inputs are a profile or class fit from [lpa()], [lca()], [multilpa()], or
#'   [multilca()] (with or without covariates), a transition fit from [lta()]
#'   that uses none of the extensions listed in [lta()], an enumeration grid from
#'   [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()] (excluding grids of group-class families and grids
#'   over distributions), or a [diagnostics()] result drawn from its underlying
#'   fit. You can check which kind of transition object [lta()] returned by
#'   inspecting its class. A fit with only count or censored indicators has no
#'   heat map.
#' @param main Sets the main title of the plot. The default is `NULL`, which
#'   keeps the view's own title text. Changing it replaces that default heading.
#' @param subtitle Sets the subtitle of the plot. The default is `NULL`, which
#'   keeps the view's own subtitle text. Changing it replaces that default
#'   subheading.
#' @return
#' A `ggplot` object.
#' @seealso
#' [plot_profiles()], [plot_bars()], and [plot_responses()] for other views of
#' the same means and probabilities; [plot_selection()] and
#' [plot_enumeration()] for the other views of a grid.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_heatmap(fit)
#'
#' # Categorical indicators: response probabilities
#' classes <- lca(student_esm, c("time_with_friends", "on_social_media", "sports"),
#'                n_classes = 2, n_starts = 2, seed = 1)
#' plot_heatmap(classes)
#'
#' # A grid: BIC of every candidate above the lowest
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_heatmap(grid)
#' @export
plot_heatmap <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_heatmap", substitute(x), main, subtitle)
}

#' Plot the mean of each continuous indicator in each profile as bars
#'
#' @description
#' `plot_bars()` draws a bar chart of the estimated mean of each continuous
#' indicator within each latent profile, starting every bar at zero.
#' Researchers use it to compare profile means side by side in the indicators'
#' original units without reading tables.
#'
#' @details
#' Continuous indicators appear along the horizontal axis, and their estimated
#' means in each indicator's own units appear on the vertical axis. Within each
#' indicator, bars for the profiles sit side by side. Each profile receives its
#' own fill colour and a matching marker at the end of the bar, both shown in
#' the legend.
#'
#' When the fitted model includes standard errors, each bar displays a 95%
#' interval. When standard errors are absent, the subtitle notes why intervals
#' are omitted. Categorical, ordinal, and count indicators are excluded from
#' the bars and named in the caption.
#'
#' To compare profiles on a common standard-deviation scale instead of raw
#' units, call `plot_profiles(x, what = "bars", scale = "standardized")`.
#' Setting `intervals = FALSE` in that call removes the intervals.
#'
#' @param x The model or diagnostics object to plot. It accepts a profile fit
#'   from [lpa()] or [multilpa()], with or without covariates, when at least one
#'   continuous indicator is present. It also accepts a transition fit from
#'   [lta()] with one first-order transition matrix for all occasions and at
#'   least one continuous indicator, or a [diagnostics()] result from such a fit.
#'   General transition fits (for example with covariates, weights or transitions
#'   that differ by occasion) are not accepted. Latent class fits, additive and
#'   cross-level fits, mixture regressions, growth mixtures and enumeration grids
#'   have no such plot. A fit with `known_class` or with a `distribution` other
#'   than the normal one is not accepted.
#' @param main The title shown at the top of the chart. The default `NULL`
#'   keeps the text built into the view. Changing it replaces the title with your
#'   own label.
#' @param subtitle The subtitle shown beneath the chart title. The default
#'   `NULL` keeps the text built into the view, which explains missing intervals
#'   when a fit lacks standard errors. Changing it replaces that subtitle.
#' @return
#' A `ggplot` object.
#' @seealso
#' [plot_profiles()] for line displays of the same means and additional view
#' options; [plot_heatmap()]; [plot_raincloud()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_bars(fit)
#' @export
plot_bars <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_bars", substitute(x), main, subtitle)
}

#' Plot raincloud distributions
#'
#' @description
#' `plot_raincloud()` shows the observed distribution of each continuous
#' indicator in a model or data frame. For each profile of a model, or each
#' variable of a data frame, the plot combines a density curve, the
#' interquartile range with the median, and individual points for the cases.
#'
#' @details
#' Use a model fit when you want to compare indicator distributions across
#' latent profiles or states. A profile fit must include at least one
#' continuous indicator and must have been estimated without centering or
#' scaling. A transition fit must use homogeneous transitions and include at
#' least one continuous indicator.
#'
#' In a model plot, each continuous indicator gets its own panel with an x-axis
#' in that indicator's units. Rows represent profiles or states, ordered with
#' the largest group at the top and colored separately. Each row shows a filled
#' density curve, a thick line for the interquartile range with a white point
#' at the median, and small points below for the cases. Each case is assigned
#' to its most likely profile, and for a transition fit each answered occasion
#' of a unit is one case.
#'
#' Centered or scaled fits are not plotted because their stored values are no
#' longer on the scale of the model.
#'
#' ## Data frames
#'
#' When `x` is a data frame, the plot summarizes the columns rather than a
#' model. Each variable in `vars` forms one row with its density curve,
#' interquartile range, median, and plotted values. Up to `1,500` evenly spaced
#' points are drawn from the sorted values of each variable, and missing values
#' are omitted variable by variable. Because all rows share one x-axis, the
#' selected columns should already be on a common scale.
#'
#' @param x Supplies the object to plot, which can be a data frame, a profile
#'   fit from [lpa()] or [multilpa()] (with or without covariates), a homogeneous
#'   transition fit from [lta()], or a [diagnostics()] result from such a fit.
#'   There is no default. Changing `x` switches between a descriptive plot of raw
#'   columns and a model-based plot of indicator distributions by profile or
#'   state.
#' @param main Sets the main title of the plot. The default is `NULL`, which
#'   keeps the text supplied by the view. Providing a character value replaces
#'   that title.
#' @param subtitle Sets the subtitle of the plot. The default is `NULL`, which
#'   keeps the text supplied by the view. Providing a character value replaces
#'   that subtitle.
#' @param vars Selects which numeric columns of a data frame to draw. The
#'   default is `NULL`, which plots every numeric column in a data frame. When
#'   `x` is a model fit, `vars` is not accepted because the fit already defines
#'   its indicators.
#' @return
#' Returns a `ggplot` object.
#' @seealso
#' [plot_parallel()] and [plot_pairs()] show other views of individual cases.
#' [plot_profiles()] displays profile means, and
#' `plot_profiles(x, what = "raincloud", scale = "standardized")` draws a
#' raincloud view in standard deviations. [plot_icc()] and [plot_group_means()]
#' provide other descriptive plots for a data frame.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_raincloud(fit)
#' plot_raincloud(course_engagement, vars = c("browse", "lectures", "forum_read"))
#' @export
plot_raincloud <- function(x, main = NULL, subtitle = NULL, vars = NULL) {
  if (is.data.frame(x)) {
    source <- .latents_descriptive_source(x, vars, NULL, "plot_raincloud",
                                          substitute(x), need_id = FALSE)
    .gg_require()
    return(.gg_data_raincloud(source, main, subtitle))
  }
  if (!is.null(vars)) {
    stop(errorCondition(paste(
      "plot_raincloud() draws a fit's own indicators, so `vars` is not given",
      "with it; pass the data frame to choose the columns."),
      class = "latents_bad_argument", call = NULL))
  }
  .latents_wild_plot(x, "plot_raincloud", substitute(x), main, subtitle)
}

#' Plot every case as a line across the continuous indicators, one panel per profile
#'
#' @description
#' `plot_parallel()` draws a parallel-coordinates plot of the cases in a fitted
#' latent model, showing one panel per profile. It helps researchers inspect
#' how individual response patterns sit inside each profile rather than relying
#' only on averages.
#'
#' @details
#' The horizontal axis lists the continuous indicators, and the vertical axis
#' shows standardized values (`z`) so indicators on different scales share one
#' axis. Each panel displays the cases assigned to that profile as their most
#' likely membership, coloured by the profile. Less certain assignments draw
#' fainter lines.
#'
#' When a case has a missing value, its line breaks across the gap. A value
#' with no answered neighbour appears as a single point. Cases from other
#' profiles stay in the background in grey, and a dark line with markers marks
#' the profile mean.
#'
#' The plot reads the data stored inside the fit and requires at least two
#' continuous indicators. Fits with person centering, grand centering, or
#' scaling are not accepted because their stored data are not on the model
#' scale. For a transition fit, each answered occasion of a unit counts as a
#' case in its most likely state.
#'
#' @param x The fitted model or diagnostic result to plot. It accepts a profile
#'   fit from [lpa()] or [multilpa()], with or without covariates, when the model
#'   uses at least two continuous indicators and was fitted without centering or
#'   scaling. It also accepts a transition fit from [lta()] with homogeneous
#'   transitions and none of the extensions listed in [lta()] that uses at least
#'   two continuous indicators, or a [diagnostics()] result created from such a
#'   fit.
#' @param main The main title shown above the plot. The default is `NULL`,
#'   which keeps the text supplied by the view. Changing it replaces that title.
#' @param subtitle The subtitle shown beneath the plot title. The default is
#'   `NULL`, which keeps the text supplied by the view. Changing it replaces that
#'   subtitle.
#' @return
#' A ggplot object.
#' @seealso
#' [plot_raincloud()] and [plot_pairs()] show other views of the cases, and
#' [plot_profiles()] shows the profile means.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_parallel(fit)
#' @export
plot_parallel <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_parallel", substitute(x), main, subtitle)
}

#' Plot every pair of continuous indicators against each other, with the cases and an ellipse for each profile
#'
#' @description
#' `plot_pairs()` plots every pair of continuous indicators against each other,
#' displaying the cases marked by profile and an ellipse for each profile.
#'
#' @details
#' The plot arranges panels in a matrix with one row and one column for each
#' continuous indicator. Panels off the diagonal are scatter plots of two
#' indicators. Each case appears as a point using the colour and marker of its
#' most likely profile, drawn larger when its assignment is less certain. Each
#' profile also has an ellipse covering 95% of its fitted distribution, drawn
#' around its marked mean. A case missing either indicator in a panel does not
#' appear in that panel.
#'
#' Panels on the diagonal show the density of that indicator among the cases of
#' each profile that answered it. The density is scaled by the profile size and
#' marked at its peak. If a profile has fewer than three answers on that
#' indicator, or all answers are identical, no density is drawn for it.
#'
#' The view requires at least two continuous indicators and uses the data
#' stored in the fit. Fits with person centering, grand centering, or scaling
#' are not plotted because their stored data are not on the model scale. For a
#' transition fit, each answered occasion of a unit counts as a case for its
#' most likely state.
#'
#' @param x Model or diagnostic object to plot. It accepts a profile fit from
#'   [lpa()] or [multilpa()] with or without covariates when the fit has at least
#'   two continuous indicators and no centering or scaling. It also accepts a
#'   homogeneous transition fit from [lta()] with at least two continuous
#'   indicators, or a [diagnostics()] result drawn from such a fit.
#' @param main Plot title. The default `NULL` keeps the view's own title.
#' @param subtitle Plot subtitle. The default `NULL` keeps the view's own
#'   subtitle.
#' @return
#' A ggplot object.
#' @seealso
#' [plot_raincloud()] and [plot_parallel()] for other views of the cases;
#' [plot_profiles()] for profile means.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_pairs(fit)
#' @export
plot_pairs <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_pairs", substitute(x), main, subtitle)
}

#' Plot the curve of the outcome in each class of a mixture regression model
#'
#' @description
#' `plot_trajectories()` plots the outcome curve for each class in a mixture
#' regression model. It shows the curve over time when classes represent
#' persons, and over a predictor otherwise.
#'
#' @details
#' ## Classes of persons
#'
#' This view applies to growth mixtures that include `random`, and to models
#' with `class_level = "group"`. The horizontal axis shows the time variable,
#' which is the first numeric variable among the random-effect terms and then
#' the predictors. The vertical axis shows the outcome. A nominal outcome has
#' no mean trajectory, so it is drawn only by `plot(x, what = "fitted")`.
#'
#' Each class displays these elements:
#'
#' * A thick line showing the class mean trajectory, labelled with the class
#'   name at its right end.
#' * A dark band showing the 95% confidence band for that mean.
#' * A light band for growth mixtures covering 80% of the trajectories of
#'   persons in the class.
#' * Points with a range showing the observed class mean and interval at each
#'   time, drawn when there are at most 30 distinct times.
#' * Thin lines showing observed trajectories for up to 120 persons, coloured
#'   by most likely class.
#'
#' `plot(x, what = "trajectories")` draws the same view and accepts `time`,
#' `facet = TRUE`, `max_persons`, `level`, and `spread` for growth mixtures.
#'
#' ## Classes of observations
#'
#' For other mixture regressions, the horizontal axis is the first numeric
#' predictor in the formula and the vertical axis is the outcome. Each data row
#' appears as a point coloured and marked by its most likely class. Each class
#' has one fitted line, with other predictors held at their means and factors
#' at their first level. `plot(x, what = "fitted", predictor = )` draws this
#' view for another numeric predictor. A nominal outcome is drawn as each
#' class's probability of each category, with one panel per category and no
#' points.
#'
#' ## Other models
#'
#' A growth mixture with numerically integrated random effects shows only the
#' line of each class, at the mean of the random effects. A regression of
#' several outcomes shows the same lines in one panel per outcome. A
#' continuous-time survival mixture shows the survival curve of each class with
#' its 95% confidence band.
#'
#' @param x Supply a fitted model from [mixture_regression()], including growth
#'   mixtures, or a [diagnostics()] result. When you pass a [diagnostics()]
#'   result, the function plots the model that the diagnostics checked.
#' @param main Sets the main title of the plot. The default is `NULL`, which
#'   keeps the view's own title text.
#' @param subtitle Sets the subtitle of the plot. The default is `NULL`, which
#'   keeps the view's own subtitle text.
#' @return
#' A ggplot object.
#' @seealso
#' [plot_individuals()] for single persons, [plot_coefficients()] for the
#' underlying coefficients, and [plot_classification()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- mixture_regression(score ~ wave, subset(growth_scores, student <= 60),
#'                           n_classes = 2, id = "student", class_level = "group",
#'                           random = "wave", n_starts = 2, seed = 1)
#' plot_trajectories(fit)
#'
#' # Classes of observations: the outcome against the first numeric predictor
#' regression <- mixture_regression(score ~ hours, data = study_hours,
#'                                  n_classes = 2, n_starts = 2, seed = 1)
#' plot_trajectories(regression)
#' @export
plot_trajectories <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_trajectories", substitute(x), main, subtitle)
}

#' Plot individual persons' observations and predicted curves beside the trajectory of their class
#'
#' @description
#' `plot_individuals()` draws a multi-panel plot showing each selected person's
#' observed scores alongside their predicted curve and class trajectory.
#' Researchers use it to check how well a growth model represents individual
#' participants within their assigned classes.
#'
#' @details
#' Each panel puts the time variable on the horizontal axis and the outcome on
#' the vertical axis, matching [plot_trajectories()]. Points show the person's
#' observations, a solid line shows the person's predicted curve, and a dashed
#' line shows the mean trajectory of the person's most likely class. All three
#' elements share the colour of that class, and the panel title lists the
#' identifier column, identifier, class, and posterior probability.
#'
#' @param x The fitted model or diagnostics object to plot. It accepts a growth
#'   mixture from [mixture_regression()] with `random`, a [mixture_regression()]
#'   fit with `class_level = "group"`, or a [diagnostics()] result from such a
#'   fit. A mixture regression that classifies observations is refused, also with
#'   `n_group_classes` of two or more.
#' @param persons Which persons to include in the panels, defaulting to `12L`.
#'   A single number selects that many persons, taken from the classes in turn
#'   and spread within each class from its most to its least certain member,
#'   whereas multiple values or character IDs select specific identifiers; pass a
#'   single numeric ID as text such as `"1001"`. A number below 1, a missing
#'   value, or identifiers of which none is in the fitted data are refused.
#' @param main The main plot title, defaulting to `NULL`. Leaving it as `NULL`
#'   keeps the view's own title.
#' @param subtitle The plot subtitle, defaulting to `NULL`. Leaving it as
#'   `NULL` keeps the view's own subtitle.
#' @return
#' A `ggplot` object with one panel per selected person.
#' @seealso
#' [plot_trajectories()] shows the class trajectories, and
#' [plot_classification()] shows class probabilities for every person.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- mixture_regression(score ~ wave, subset(growth_scores, student <= 60),
#'                           n_classes = 2, id = "student", class_level = "group",
#'                           random = "wave", n_starts = 2, seed = 1)
#' plot_individuals(fit)
#' plot_individuals(fit, persons = 4)
#' plot_individuals(fit, persons = c(3, 17, 42))
#' @export
plot_individuals <- function(x, persons = 12L, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_individuals", substitute(x), main, subtitle,
                     persons = persons)
}

#' Plot each person's posterior probability of every class in a growth model as a stacked bar
#'
#' @description
#' `plot_classification()` draws one stacked bar per person from a growth
#' model, divided by that person's posterior probability for each class. It
#' helps you see how cleanly people separate across classes rather than only
#' reading their top assignment.
#'
#' @details
#' The horizontal axis lists people and the vertical axis shows posterior
#' probability from `0` to `1`. Each bar represents one person and splits into
#' class-coloured segments, so a single-colour bar means certainty.
#'
#' Panels group people by their most likely class, largest panel first. Within
#' each panel, people run from most to least certain. On the least certain
#' person's bar in each panel, wide enough segments carry class labels. The
#' subtitle reports each class's mean probability among people assigned to it.
#'
#' [plot_posteriors()] shows only the assigned class's probability and accepts
#' fits from every family.
#'
#' @param x The model or summary object to plot. It accepts a growth mixture
#'   fit from [mixture_regression()] with `random`, a [mixture_regression()] fit
#'   with `class_level = "group"` that classifies people, or a [diagnostics()]
#'   result from such a fit. A mixture regression that classifies observations is
#'   refused, also with `n_group_classes` of two or more, and so are fits of any
#'   other family and enumeration grids.
#' @param main Title of the plot. The default `NULL` keeps the view's own text.
#' @param subtitle Subtitle of the plot. The default `NULL` keeps the view's
#'   own text.
#' @return
#' A `ggplot2` plot object.
#' @seealso
#' [plot_posteriors()] for certainty of the assigned class alone,
#' [plot_individuals()], and [get_classification()] for the table.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- mixture_regression(score ~ wave, subset(growth_scores, student <= 60),
#'                           n_classes = 2, id = "student", class_level = "group",
#'                           random = "wave", n_starts = 2, seed = 1)
#' plot_classification(fit)
#' @export
plot_classification <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_classification", substitute(x), main, subtitle)
}

#' Plot mixture regression coefficients
#'
#' @description
#' `plot_coefficients()` plots the regression coefficients for each class of a
#' model fitted with [mixture_regression()], together with each coefficient's
#' 95% confidence interval. It helps researchers compare class-specific slopes
#' and intercepts visually across a fitted mixture model.
#'
#' @details
#' How the layout is organized depends on whether the model defines classes of
#' persons or classes of observations.
#'
#' ## Classes of persons
#'
#' For a growth mixture or a fit with `class_level = "group"`, the plot creates
#' one panel per model term, each with its own horizontal axis. Within a panel,
#' rows represent classes, and a row `Shared by all classes` holds any term
#' common to them. Points show estimates, horizontal bars show confidence
#' intervals, and each class uses its own colour and marker. Printed text
#' beside each row shows the estimate, interval, and Wald p-value, with a
#' dashed line at zero.
#'
#' ## Classes of observations
#'
#' For other mixture regressions, the plot uses a single panel whose rows are
#' the model terms. Within each term, classes appear stacked one under another,
#' each with its own colour and marker. Points show estimates, horizontal lines
#' show intervals, and a dotted line marks zero.
#'
#' `plot(x, what = "coefficients", level = )` draws the same view with another
#' confidence level.
#'
#' @param x Supplies the model output to draw, accepting a fit from
#'   [mixture_regression()] (including growth mixtures) or a [diagnostics()]
#'   result computed from that fit. Profile, class, transition, additive and
#'   cross-level fits and enumeration grids have no such plot.
#' @param main Sets the main plot title. The default `NULL` keeps the view's
#'   own title text, and supplying a string replaces it.
#' @param subtitle Sets the plot subtitle. The default `NULL` keeps the view's
#'   own subtitle text, and supplying a string replaces it.
#' @return
#' A `ggplot2` plot object.
#' @seealso
#' [plot_trajectories()] shows the curves implied by the coefficients, and
#' [get_results()] returns the coefficients as a table.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- mixture_regression(score ~ wave, subset(growth_scores, student <= 60),
#'                           n_classes = 2, id = "student", class_level = "group",
#'                           random = "wave", n_starts = 2, seed = 1)
#' plot_coefficients(fit)
#' @export
plot_coefficients <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_coefficients", substitute(x), main, subtitle)
}

#' Plot every information criterion of a grid, or of a model comparison, against the number of classes
#'
#' @description
#' `plot_criteria()` draws a chart of every information criterion for a
#' candidate grid or a model comparison. Researchers use it to inspect how fit
#' indices change across class counts or competing models before choosing a
#' final specification.
#'
#' @details
#' ## Enumeration grids
#'
#' For an enumeration grid, the plot creates one panel for each information
#' criterion. Each panel uses its own y-axis, and lower values are preferred.
#'
#' The horizontal axis shows the number of classes. For a grid of group-class
#' families, or a grid with one profile count and several group-class counts,
#' the horizontal axis shows the number of group classes.
#'
#' Lines separate the candidate series:
#'
#' * One line per number of group classes.
#' * One line per covariance structure, or per model family, when the grid
#'   includes several.
#'
#' In every panel, a circle marks the lowest value among the converged
#' candidates. A cross at the bottom of the panel marks a candidate that did
#' not converge. The circle only highlights the minimum value and does not
#' select a model.
#'
#' Which criteria appear depends on the grid type:
#'
#' * Profile or class grids: `AIC`, `KIC`, `AIC3`, `BIC`, `SABIC`, `CAIC`,
#'   `AWE`, `ICL`, and `CLC`. `BIC`, `SABIC`, `CAIC`, `AWE`, and `ICL` have two
#'   versions using either the group count or the individual count as sample
#'   size. They appear in separate panels when they differ, and in one panel
#'   when they match. When no candidate has two or more group classes, `AWE`
#'   and `ICL` are drawn once, with the individuals as the sample size.
#' * Transition grids or grids of group-class families: `AIC`, `BIC`, and `BIC`
#'   with individuals as the sample size.
#' * Regression grids: `AIC`, `BIC`, `BIC` with rows as the sample size,
#'   `SABIC`, and `ICL`.
#'
#' On transition, family and regression grids, a criterion is omitted if its
#' values repeat one already drawn. [plot_enumeration()] lets you pick specific
#' criteria and supports `labels`, `mark_minimum`, and `combine`.
#'
#' ## Model comparisons
#'
#' For a comparison from [compare_models()], the horizontal axis lists the
#' compared models and the vertical axis shows criterion values. Lower values
#' are better. `AIC`, `BIC`, and `SABIC` each appear as a line with its own
#' colour and marker.
#'
#' @param x Supply either an enumeration grid or a model comparison object.
#'   Accepted grids come from [enumerate_lpa()], [enumerate_lca()],
#'   [enumerate_classes()], or [enumerate_regressions()]. Accepted comparisons
#'   come from [compare_models()].
#' @param main Sets the main title of the plot. The default is `NULL`, which
#'   keeps the view's own title text.
#' @param subtitle Sets the subtitle of the plot. The default is `NULL`, which
#'   keeps the view's own subtitle text.
#' @return
#' A ggplot object.
#' @seealso
#' [plot_enumeration()] to choose criteria, [get_candidates()] and [get_best()]
#' for tabular values, and [plot_deltas()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_criteria(grid)
#'
#' # A comparison of two fitted models
#' one <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 1,
#'            n_starts = 2, seed = 1)
#' two <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_criteria(compare_models(one, two))
#' @export
plot_criteria <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_criteria", substitute(x), main, subtitle)
}

#' Plot how much the information criterion falls each time a class or a group class is added
#'
#' @description
#' `plot_deltas()` shows how much an information criterion drops as you add one
#' class or one group class across an enumeration grid. It helps researchers
#' spot where adding more classes brings little further improvement.
#'
#' @details
#' The figure contains up to two panels. In the left panel, the horizontal axis
#' shows the number of classes after the step, and each point gives the drop in
#' the criterion relative to the candidate with one fewer class, the same
#' group-class count, and the same covariance structure. Each line represents
#' one group-class count, and one structure when the grid has several, and
#' carries its label at the right end.
#'
#' In the right panel, the horizontal axis shows the number of group classes
#' after the step, and each point gives the drop relative to the candidate with
#' one fewer group class and the same class count. Grids with only one
#' group-class count omit this panel. A candidate has a point only when it and
#' its smaller neighbour both converged. Points above zero indicate that the
#' larger model has the lower criterion, and a small drop after a large one
#' signals diminishing returns.
#'
#' Profile and class grids use `bic_groups` (BIC with the number of groups as
#' the sample size). Transition and regression grids use `bic`. Calling
#' `plot_selection(x, what = "deltas", using = )` draws the same view with a
#' different criterion.
#'
#' @param x An enumeration grid produced by [enumerate_lpa()],
#'   [enumerate_lca()], [enumerate_classes()], or [enumerate_regressions()].
#'   Grids of group-class families from `enumerate_classes(family = )` are not
#'   accepted because they have no delta view. A grid over distributions,
#'   `enumerate_lpa(distribution = )`, is not accepted.
#' @param main The main title shown above the plot. The default is `NULL`,
#'   which keeps the text supplied by the view. Changing it replaces that title.
#' @param subtitle The subtitle shown beneath the plot title. The default is
#'   `NULL`, which keeps the view's own text. Changing it replaces that subtitle.
#' @return
#' A ggplot object.
#' @seealso
#' [get_deltas()] and [get_knees()] return the numeric values for a profile or
#' class grid, and [plot_selection()] provides the other selection views.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_deltas(grid)
#' @export
plot_deltas <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_deltas", substitute(x), main, subtitle)
}

#' Plot whether each candidate of a grid converged, lies on a boundary and replicated its best log likelihood
#'
#' @description
#' `plot_trust()` shows whether each candidate in an enumeration grid can be
#' trusted. It displays convergence status, boundary estimates, and whether
#' multiple starts reached the best log likelihood. Researchers use it to
#' screen candidate models before choosing a final specification.
#'
#' @details
#' The horizontal axis shows the number of classes and the vertical axis shows
#' the number of group classes, so each tile represents one candidate. Grids
#' with multiple covariance structures display one panel per structure. Tile
#' fill and text report the candidate's status:
#'
#' * `replicated`: The fit converged and at least two starts reached the best
#'   log likelihood.
#' * `once`: The fit converged, but only one start reached the best log
#'   likelihood, so a higher maximum may exist.
#' * `n/a`: The fit converged, and no replication count was stored.
#' * `boundary`: The fit converged with an estimate on the boundary of the
#'   parameter space. A regression grid does not record this.
#' * `not conv.`: The best start did not converge.
#' * `not fitted`: The candidate has no log likelihood.
#'
#' Below the status label, each tile prints the number of starts that reached
#' the best log likelihood, such as `2x`, when that number is stored.
#' Replication does not prove that the global maximum was found.
#'
#' @param x An enumeration grid produced by [enumerate_lpa()],
#'   [enumerate_lca()], [enumerate_classes()], or [enumerate_regressions()].
#'   Grids of group-class families from `enumerate_classes(family = )` do not
#'   have this view and are not accepted. A grid over distributions,
#'   `enumerate_lpa(distribution = )`, is not accepted.
#' @param main Title of the plot. The default is `NULL`, which keeps the view's
#'   own text. Supplying a character value replaces that title.
#' @param subtitle Subtitle of the plot. The default is `NULL`, which keeps the
#'   view's own text. Supplying a character value replaces that subtitle.
#' @return
#' A `ggplot` object.
#' @seealso
#' [get_replication()] for the counts of starts as a table. [get_candidates()]
#' for `converged` and `boundary`. [plot_selection()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' plot_trust(grid)
#' @export
plot_trust <- function(x, main = NULL, subtitle = NULL) {
  .latents_wild_plot(x, "plot_trust", substitute(x), main, subtitle)
}

#' Plot every view an object has and return the plots as one list
#'
#' @description
#' `plot_all()` draws every view that an object from this package supports and
#' returns those plots as one list. Researchers use it to inspect a fitted
#' model or result across all available visual checks at once, rather than
#' calling each plotting function by hand.
#'
#' @details
#' The returned list holds one entry per drawable view, named by that view.
#' When a view returns multiple plots, such as several trees, those entries are
#' flattened with the view name as a prefix. Only the views that the object can
#' draw are returned, and a view that was tried and refused is named in a
#' message under `Not drawn for this object:`.
#'
#' ## Profile, class, and transition fits
#'
#' * Fits from [lpa()], [lca()], [multilpa()], [multilca()], or [lta()]
#'   (transition fits) include whichever views their data allow among
#'   `profiles`, `bars`, `heatmap`, `raincloud`, `parallel`, `pairs`,
#'   `responses`, `probabilities`, `sequences`, `transitions`, `sizes`,
#'   `entropy`, `posteriors`, and `avepp`. A factor mixture of [fmm()] adds
#'   `loadings`.
#' * Fits with two or more group classes also include `group_sizes`,
#'   `group_posteriors`, `group_entropy`, and `group_avepp`.
#'
#' ## Other model families and objects
#'
#' * Other model fits include their own `plot()` views followed by `sizes`,
#'   `posteriors`, `entropy`, and `avepp`. A growth mixture with numerically
#'   integrated random effects and a regression of several outcomes have
#'   `trajectories` and `coefficients` only, and a continuous-time survival
#'   mixture has `survival` and `coefficients` only.
#' * Mixture regression fits add `fitted` and `coefficients`, and
#'   person-classifying versions add `trajectories`, `individuals`, and
#'   `classification`.
#' * Growth mixture fits add `trajectories`, `individuals`, `classification`,
#'   `coefficients`, and `random`.
#' * General transition fits add `transitions`, `profiles`, and `sequences`;
#'   additive fits add `means`, `variances`, and `intercepts`; cross-level fits
#'   add `profiles`, `group_means`, and `composition`.
#' * Two-level classification fits repeat each classification view with
#'   `_individuals` and `_groups` suffixes.
#' * Pooled imputations return views for each level present in the pooled table
#'   among `profile`, `group`, and `measurement`.
#' * Enumeration grids return `criteria` (every criterion, as in
#'   [plot_criteria()]), `entropy`, `avepp`, `deltas`, `heatmap`, `smallest`,
#'   `trust`, and `tree`; grids of group-class families return `criteria`,
#'   `entropy`, `avepp`, and `tree`, with one `tree_` entry per tree when
#'   several exist.
#' * Comparisons, bootstrap tests, bootstrap tables from
#'   [parameter_inference()], and sensitivity analyses return one plot named
#'   `plot`.
#' * Diagnostics results return the plots for the fit that was checked.
#'
#' @param x Supplies the object whose views you want to draw. It accepts a
#'   result returned by the package, including a fitted model, pooled
#'   imputations, an enumeration grid, a comparison, a bootstrap result, a
#'   sensitivity analysis, or a diagnostics object. Changing `x` changes which
#'   views are available, and if `x` is a diagnostics object, the function
#'   unwraps its underlying fit first.
#' @return
#' A list of ggplot objects, named by view. Printing the list draws each plot
#' in turn, and in an interactive session R waits for a key press between
#' plots.
#' @seealso
#' [overview()] prints the summary and checks together, and single-view
#' functions such as [plot_profiles()], [plot_sizes()], and [plot_criteria()]
#' draw one view at a time.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' plot_all(fit)
#' @export
plot_all <- function(x) {
  if (inherits(x, "multilpa_diagnostics")) x <- x$fit
  kind <- .latents_wild_kind(x)
  if (is.na(kind)) .latents_wild_refuse_object(x, "plot_all", substitute(x))
  .gg_require()
  draws <- .latents_wild_all_draws(x, kind)
  # A view can still refuse for a reason only its method knows (a panel with
  # nothing in it); the others are drawn and the refused ones named, as
  # report() and plot(what = "all") do.
  refused <- \(condition) NULL
  plots <- lapply(draws, \(draw) tryCatch(draw(),
    latents_no_plot = refused, latents_nothing_to_plot = refused,
    latents_no_time = refused, latents_no_categorical = refused,
    latents_no_continuous = refused, latents_no_indicator_data = refused,
    latents_unsupported_view = refused, latents_no_group_classes = refused))
  drawn <- !vapply(plots, is.null, logical(1))
  if (!all(drawn)) {
    message(sprintf("Not drawn for this object: %s.",
                    paste(names(draws)[!drawn], collapse = ", ")))
  }
  if (!any(drawn)) {
    stop(errorCondition("plot_all() has no view this object can draw.",
                        class = "latents_nothing_to_plot", call = NULL))
  }
  # A view that is itself a list of plots (a tree per group-class count)
  # contributes each of its plots, named after the view.
  plots <- plots[drawn]
  flat <- lapply(names(plots), \(name) {
    p <- plots[[name]]
    if (!inherits(p, "latents_plots")) return(stats::setNames(list(p), name))
    stats::setNames(unclass(p), paste(name, names(p) %||% seq_along(p), sep = "_"))
  })
  .gg_plots(do.call(c, flat))
}

#' Every view of an object, each as a function that draws it
#' @param x Any object of a known kind.
#' @param kind Its kind.
#' @return A named list of functions of no arguments.
#' @noRd
.latents_wild_all_draws <- function(x, kind) {
  if (identical(kind, "grid")) {
    views <- plot_views(x)
    # Every criterion is one panel plot ("all"); "diagnostics" repeats the
    # entropy and AvePP views and "selection" repeats the rest.
    keep <- views$supported %in% TRUE & (!views$group %in% "criteria" |
                                           views$type %in% "all") &
      !views$type %in% c("diagnostics", "selection")
    types <- views$type[keep]
    names(types) <- ifelse(types == "all", "criteria", types)
    return(lapply(types, \(view) {
      \() if (identical(view, "tree")) plot_tree(x) else plot_enumeration(x, what = view)
    }))
  }
  if (kind %in% c("comparison", "bootstrap_lrt", "bootstrap", "sensitivity")) {
    return(list(plot = \() plot(x)))
  }
  if (identical(kind, "profile_model")) {
    views <- .multilpa_supported_views(x)
    draws <- lapply(stats::setNames(views, views), \(view) {
      \() plot(x, what = view)
    })
    if (.gg_has_group_classes(x) && !isTRUE(x$noise)) {
      group <- paste0("group_", c("sizes", "posteriors", "entropy", "avepp"))
      draws <- c(draws, lapply(stats::setNames(group, group), \(view) {
          \() plot_diagnostics(x, what = view)
      }))
    }
    return(draws)
  }
  views <- .latents_plot_offered_views(x)
  # A pooled fit draws only the levels its pooled table has (no group view
  # with one group class), so no view is tried that is bound to refuse.
  if (identical(kind, "pooled")) views <- intersect(views, unique(get_results(x)$level))
  classification <- c("sizes", "posteriors", "entropy", "avepp")
  # The family's own "posteriors" view is not the certainty view (see
  # .latents_wild_plot()); the classification views come from the posteriors.
  if (inherits(x, .latents_model_classes)) views <- setdiff(views, classification)
  draws <- if (length(views) == 0L) list(plot = \() plot(x)) else
    lapply(stats::setNames(views, views), \(view) \() plot(x, what = view))
  if (!inherits(x, .latents_model_classes)) return(draws)
  c(draws, lapply(stats::setNames(classification, classification), \(view)
    \() .latents_wild_classes(x, view, "plot_all", NULL, NULL)))
}

#' Read one diagnostic table from any fit, grid or diagnostics result
#' @param x The object.
#' @param table The table's name in a diagnostics result.
#' @param verb The calling verb, for messages.
#' @param expression The caller's `substitute(x)`.
#' @return A data frame.
#' @noRd
.latents_wild_table <- function(x, table, verb, expression) {
  if (inherits(x, "multilpa_diagnostics")) {
    if (is.null(x[[table]])) .latents_wild_refuse_table(x$fit, table, verb)
    return(get_results(x, table))
  }
  if (inherits(x, .latents_model_classes)) {
    quality <- diagnostics(x, plots = FALSE)
    if (is.null(quality[[table]])) .latents_wild_refuse_table(x, table, verb)
    return(get_results(quality, table))
  }
  if (!inherits(x, .latents_enumeration_classes)) {
    label <- .latents_argument_label(expression, "x")
    stop(errorCondition(sprintf(paste(
      "%s() takes a fitted model, an enumeration grid or a diagnostics result,",
      "but `%s` is %s."), verb, label, .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  fits <- x$fits
  names(fits) <- .latents_wild_candidate_names(x)
  # A failed candidate is stored as NULL (profile grids) or as the condition
  # that stopped it (regression grids); only fitted models have tables.
  fits <- Filter(\(fit) inherits(fit, .latents_model_classes), fits)
  tables <- lapply(names(fits), \(candidate) {
    quality <- diagnostics(fits[[candidate]], plots = FALSE)
    # Read the table only where this candidate's family defines it, so a
    # grid mixing candidates with and without it stacks the ones that have it.
    if (is.null(quality[[table]])) return(NULL)
    rows <- get_results(quality, table)
    if (nrow(rows) == 0L) return(NULL)
    cbind(data.frame(candidate = candidate, stringsAsFactors = FALSE), rows)
  })
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0L) {
    stop(errorCondition(sprintf(
      "%s(): no candidate of this grid has a `%s` table.", verb, table),
      class = "latents_bad_argument", call = NULL))
  }
  result <- do.call(rbind, tables)
  row.names(result) <- NULL
  .latents_result(result)
}

#' Refuse a table a fit's family does not define, naming the ones it has
#' @param x A fitted model.
#' @param table The table's name in a diagnostics result.
#' @param verb The calling verb.
#' @return Does not return. A fit with a noise component raises
#'   `latents_unsupported_noise`, any other `latents_bad_argument`.
#' @noRd
.latents_wild_refuse_table <- function(x, table, verb) {
  getters <- c(checks = "get_checks", entropy = "get_entropy",
               classification = "get_classification",
               average_posteriors = "get_avepp", residuals = "get_residuals",
               replication = "get_replication")
  quality <- diagnostics(x, plots = FALSE)
  has <- getters[vapply(names(getters), \(name) !is.null(quality[[name]]), logical(1))]
  noise <- isTRUE(x$noise)
  stop(errorCondition(sprintf(
    "%s() has no table for %s%s. For this object: %s.", verb, .latents_describe(x),
    if (noise) " with a noise component" else "",
    paste(sprintf("%s()", has), collapse = ", ")),
    class = c(if (noise) "latents_unsupported_noise", "latents_bad_argument"),
    call = NULL))
}

#' Candidate names of a grid, in the order of its stored fits
#' @param x An enumeration grid.
#' @return A character vector, one name per element of `x$fits`.
#' @noRd
.latents_wild_candidate_names <- function(x) {
  if (!is.null(names(x$fits))) return(names(x$fits))
  # A grid of mixture regressions stores its fits unnamed, one per row of its
  # table, and names them by their class counts.
  grid <- x$table
  groups <- grid$n_group_classes %||% rep(1L, nrow(grid))
  sprintf("classes%d_groups%d", as.integer(grid$n_classes), as.integer(groups))
}

#' Get every diagnostic check of a fitted model, with its value, rule and status
#'
#' @description
#' `get_checks()` collects the diagnostic checks from [diagnostics()] into one
#' table so a researcher can review model quality in a single place. Each row
#' reports a check, its numeric and formatted values, the rule used to judge
#' it, and its status. The checks cover estimation stability, class sizes,
#' classification quality, local independence, and information criteria.
#'
#' @details
#' Use `get_checks()` with `guideline = NULL` after fitting a model when you
#' want a compact audit of estimation health and fit quality. The estimation
#' checks cover convergence, replication of the best log likelihood, failed
#' starts, and estimates at a bound. Classification checks cover relative
#' entropy, average posterior probability, and odds of correct classification,
#' while local independence checks inspect bivariate residuals.
#'
#' When `x` is an enumeration grid, `get_checks()` stacks the candidate tables
#' and adds a leading `candidate` column naming each candidate. Any candidate
#' whose estimation failed contributes no rows to that stacked table.
#'
#' When reporting results for publication, set `guideline` to `"grolts"` for
#' trajectory models or `"weller"` for latent class and profile models. In the
#' guideline table, `answered` is `"yes"` when the fit supplies the item,
#' `"no"` when a fit of that kind could supply it but this one does not, and
#' `"not determinable"` when the information lives outside one fitted model:
#' with the author, in the data, or in the set of models that were compared. An
#' item is answered `"no"`, for example, when the fit has no covariates, or no
#' entropy because it has one class.
#'
#' @param x Supply the fitted model or diagnostic object whose checks you want
#'   to inspect. For a fitted model, the table is the one [diagnostics()]
#'   computes with its defaults. Passing an enumeration grid stacks the check
#'   tables of its fitted candidates, whereas passing a [diagnostics()] result
#'   reuses its stored table.
#'   * A fitted model from [lpa()], [lca()], [multilpa()], [multilca()], [lta()],
#'     or [mixture_regression()].
#'   * An enumeration grid from [enumerate_lpa()], [enumerate_lca()],
#'     [enumerate_classes()], or [enumerate_regressions()].
#'   * The result returned by [diagnostics()].
#' @param guideline Choose whether to return the diagnostic checks table or a
#'   reporting-guideline checklist. The default is `NULL`, which returns the
#'   diagnostic checks table. Changing it to a supported guideline name switches
#'   the output to a checklist table for that standard.
#'   * `NULL`: Returns the diagnostic checks table.
#'   * `"grolts"`: Returns a table with one row per item of the Guidelines for
#'     Reporting on Latent Trajectory Studies (van de Schoot et al., 2017; 16
#'     items in 21 rows). `x` must be one trajectory model, a
#'     [mixture_regression()] fit with `id`, with or without random effects.
#'   * `"weller"`: Returns the nine entries from Table 1 of Weller et al. (2020),
#'     numbered in table order. `x` must be one latent class or profile model, a
#'     maximum-likelihood fit of [lca()], [lpa()], [multilca()], or [multilpa()]
#'     without membership covariates.
#' @return
#' When `guideline` is `NULL`, a data frame with one row per check, or per
#' candidate and check for a grid, containing these columns:
#'
#' * `domain`: Group of the check, one of `"Estimation"`, `"Class size"`,
#'   `"Classification"`, `"Local independence"`, or `"Information"`.
#' * `check`: Name of what is checked.
#' * `level`: Scope of the check, `"model"` for the whole fit or
#'   `"individuals"` or `"groups"` for one classification level.
#' * `value`: Numeric result of the check.
#' * `display`: Result formatted as text.
#' * `criterion`: Rule used to judge the status, or empty when none applies.
#' * `status`: Outcome of the check, one of `"ok"` (passed), `"info"`
#'   (reported, not judged), `"check"` (look at it), `"fail"` (failed), or
#'   `"n/a"` (not available for this fit).
#' * `detail`: Supporting note, such as the indicator pair with the smallest
#'   adjusted p-value.
#' * `reference`: Source citation for the check.
#'
#' When `guideline` is supplied, a data frame with one row per guideline item
#' containing these columns:
#'
#' * `item`: Item number in the guideline.
#' * `guideline`: Description of what the guideline requires to be reported.
#' * `answered`: Whether the fit provides the answer (`"yes"`, `"no"`, or
#'   `"not determinable"`).
#' * `value`: Text answer read from the fit tables, or for non-determinable
#'   items who supplies it and what the fit holds.
#' * `source`: Function call that returns the table or plot behind `value`.
#' @references
#' van de Schoot, R., Sijbrandij, M., Winter, S. D., Depaoli, S., & Vermunt, J.
#' K. (2017). The GRoLTS-Checklist: Guidelines for Reporting on Latent
#' Trajectory Studies. _Structural Equation Modeling_, 24(3), 451-467.
#' \doi{10.1080/10705511.2016.1247646}
#'
#' Weller, B. E., Bowen, N. K., & Faubert, S. J. (2020). Latent class analysis:
#' A guide to best practice. _Journal of Black Psychology_, 46(4), 287-311.
#' \doi{10.1177/0095798420930932}
#' @seealso
#' [diagnostics()] for the checks and their rules; [get_entropy()],
#' [get_classification()], [get_avepp()], [get_replication()], and
#' [get_residuals()] for the underlying tables; and [overview()].
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' get_checks(fit)
#' @export
get_checks <- function(x, guideline = NULL) {
  if (!is.null(guideline)) return(.latents_guideline_table(x, guideline, substitute(x)))
  .latents_wild_table(x, "checks", "get_checks", substitute(x))
}

#' Get the relative entropy, from 0 to 1, of how sharply a model separates its classes
#'
#' @description
#' `get_entropy()` returns one number per classification level that shows how
#' sharply a model separates its classes. That number is the relative entropy,
#' running from `0` (every unit is equally likely to be in every class) to `1`
#' (every unit belongs to one class with certainty).
#'
#' @param x A fitted model, an enumeration grid, or the result of
#'   [diagnostics()]. Accepted model fits come from [lpa()], [lca()],
#'   [multilpa()], [multilca()], [lta()], or [mixture_regression()], and the
#'   table is the one [diagnostics()] computes with its defaults. Accepted grids
#'   come from [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()], where the tables of fitted candidates are stacked
#'   with a first column `candidate` naming each row's candidate, and a candidate
#'   whose estimation failed has no rows. A [diagnostics()] result returns the
#'   table it already holds. A fit with `known_class` or with a `distribution`
#'   other than the normal one, and a grid over distributions, are not accepted.
#' @return
#' A data frame with one row per classification level, and per candidate and
#' level for a grid:
#'
#' * `level`: `"individuals"` (the cases sorted into profiles or classes) or
#'   `"groups"` (the groups sorted into group classes).
#' * `n_classes`: the number of classes at that level, with the noise component
#'   counted as one.
#' * `n_units`: the number of classified units.
#' * `entropy_sum`: the sum of the units' entropies.
#' * `relative_entropy`: one minus the mean entropy of a unit divided by its
#'   largest possible value, the logarithm of `n_classes`, or `NA` for a level
#'   with one class.
#'
#' A profile or class fit, and a transition fit with one first-order transition
#' matrix for all occasions, always has both rows, and without group classes
#' its `"groups"` row has one class and `NA`. Any other fit has a row for each
#' level it classifies.
#' @seealso
#' [plot_entropy()] draws the entropy of each unit. [get_classification()],
#' [get_avepp()].
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' get_entropy(fit)
#' @export
get_entropy <- function(x) {
  .latents_wild_table(x, "entropy", "get_entropy", substitute(x))
}

#' Get how many units each class holds and how certain their assignment is
#'
#' @description
#' `get_classification()` returns a table showing how many units belong to each
#' class and how certain those assignments are. It reports class sizes in two
#' ways, by modal assignment and by posterior probabilities, alongside
#' assignment certainty summaries.
#'
#' @details
#' A fit without group classes returns rows for individuals only, and a fit
#' that classifies groups only returns rows for groups only. Objects such as a
#' comparison, pooled imputations, or a plain data frame are not accepted.
#'
#' @param x The object from which to build the classification table. It accepts
#'   a fitted model from [lpa()], [lca()], [multilpa()], [multilca()], [lta()],
#'   or [mixture_regression()], and returns the table [diagnostics()] computes
#'   with its defaults. It also accepts an enumeration grid from
#'   [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()], stacking candidate tables with a leading
#'   `candidate` column and omitting candidates whose estimation failed, or the
#'   result returned by [diagnostics()]. A fit with `known_class` or with a
#'   `distribution` other than the normal one, and a grid over distributions, are
#'   not accepted.
#' @return
#' A data frame with one row per level and class, or per candidate, level, and
#' class for an enumeration grid, containing these columns:
#'
#' * `level`: Identifies `"individuals"` or `"groups"`.
#' * `class`: Gives the class number, where `0` marks the noise component if
#'   one is present.
#' * `n_modal`: Counts how many units have this class as their most likely
#'   class.
#' * `proportion_modal`: Gives `n_modal` as a share of the units.
#' * `estimated_n`: Sums the units' posterior probabilities for the class.
#' * `estimated_proportion`: Gives `estimated_n` as a share of the units.
#' * `average_posterior`: Gives the mean posterior probability of the class
#'   among units assigned to it.
#' * `odds_correct_classification`: Gives the odds of `average_posterior`
#'   divided by the odds of `estimated_proportion`.
#' @seealso
#' [plot_sizes()] and [plot_posteriors()] draw it, and [get_avepp()] returns
#' the full matrix of average posterior probabilities.
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' get_classification(fit)
#' @export
get_classification <- function(x) {
  .latents_wild_table(x, "classification", "get_classification", substitute(x))
}

#' Get the average posterior probability of every class among the units assigned to each class
#'
#' @description
#' `get_avepp()` returns the average posterior probability (AvePP) matrix in
#' long form. Among the units assigned to each class, it reports their mean
#' posterior probability for every class.
#'
#' @param x The object from which to extract average posterior probabilities.
#'   It accepts three kinds of input:
#'   * A fitted model from [lpa()], [lca()], [multilpa()], [multilca()], [lta()],
#'     or [mixture_regression()], returning the table [diagnostics()] computes
#'     with its defaults.
#'   * An enumeration grid from [enumerate_lpa()], [enumerate_lca()],
#'     [enumerate_classes()], or [enumerate_regressions()], stacking candidate
#'     tables with a leading `candidate` column and omitting candidates whose
#'     estimation failed.
#'   * A [diagnostics()] result, returning the table stored in that object.
#'
#'   A fit with `known_class` or with a `distribution` other than the normal one,
#'   and a grid over distributions, are not accepted.
#' @return
#' A data frame with one row per level, assigned class, and class (plus
#' candidate for an enumeration grid):
#'
#' * `level`: `"individuals"` or `"groups"`.
#' * `assigned_class`: The class to which the units are assigned (their most
#'   likely class).
#' * `class`: The class whose posterior probability is averaged. In both
#'   columns `0` is the noise component of a fit that has one.
#' * `n_assigned`: Number of units assigned to `assigned_class`.
#' * `average_posterior`: Mean posterior probability of `class` among those
#'   units.
#'
#' Rows where `assigned_class` equals `class` form the diagonal of the matrix.
#' Values near `1` indicate that the class is well separated.
#' @seealso
#' [plot_avepp()] draws the matrix; [get_classification()], [get_entropy()].
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' get_avepp(fit)
#' @export
get_avepp <- function(x) {
  .latents_wild_table(x, "average_posteriors", "get_avepp", substitute(x))
}

#' Get the bivariate residuals: the association between pairs of indicators that each class leaves unexplained
#'
#' @description
#' `get_residuals()` returns bivariate residuals to check local independence
#' within each class. For every pair of indicators, it reports the association
#' that remains after accounting for the latent classes.
#'
#' @details
#' Bivariate residuals are available only for profile, class, and transition
#' fits from [lpa()], [lca()], [multilpa()], and [multilca()] (with or without
#' covariates), plus the basic transition fits from [lta()]. A fit with a noise
#' component has none, and neither has an [lta()] fit with ordinal or count
#' indicators, covariates, weights, a stayer class, or second-order or
#' occasion-specific parts.
#'
#' ## Pair types and tests
#'
#' * `gaussian`: Two continuous indicators, giving the residual correlation and
#'   a normal test.
#' * `categorical`: Two categorical or ordinal indicators, giving a chi-square
#'   test comparing observed and model-implied two-way tables.
#' * `mixed` or `count`: A continuous paired with a categorical or ordinal
#'   indicator, a pair involving a censored indicator, or any pair involving a
#'   count indicator, giving a correlation without a p-value.
#'
#' P-values are adjusted across all pairs and classes of a fit with the
#' Benjamini-Hochberg method. Fits with sampling weights report associations
#' without tests, and `?get_results` documents the statistics in full.
#'
#' @param x Supplies the object from which bivariate residuals are extracted.
#'   It accepts a profile, class, or transition fit (matching the default
#'   per-class table from [diagnostics()]), an enumeration grid of such fits
#'   (stacked with a leading `candidate` column), or a [diagnostics()] result
#'   (keeping its table, so `diagnostics(fit, by = "overall")` yields pooled
#'   residuals).
#' @return
#' A data frame with one row per class and indicator pair (and per candidate
#' for a grid, in the column `candidate`), containing these columns:
#'
#' * `profile`: Class label such as `profile_1` or `profile_2`, or `overall`
#'   when pooled across classes.
#' * `indicator_1`: First indicator in the pair.
#' * `indicator_2`: Second indicator in the pair.
#' * `kind`: Pair type as listed above.
#' * `observed`: Observed association, a correlation or, for a `categorical`
#'   pair, Cramer's V.
#' * `expected`: Association implied by the model.
#' * `residual`: Residual association.
#' * `effective_n`: Effective number of units supporting the entry.
#' * `statistic`: Test statistic, or `NA` when none is computed.
#' * `df`: Degrees of freedom of the statistic, or `NA` when there are none, as
#'   for the normal test of a `gaussian` pair.
#' * `p_value`: Unadjusted p-value, or `NA` when no test is computed.
#' * `p_adjusted`: P-value adjusted across pairs and classes.
#'
#' The rows of a fit are sorted by the size of `residual`, the largest first.
#' @seealso
#' [get_results()] for the model statistics, and [diagnostics()] and
#' [get_checks()] for the checks that read this table.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media", "sports"),
#'            n_classes = 2, n_starts = 2, seed = 1)
#' get_residuals(fit)
#' @export
get_residuals <- function(x) {
  .latents_wild_table(x, "residuals", "get_residuals", substitute(x))
}

#' Get random-start replication counts
#'
#' @description
#' `get_replication()` reports how many random starts ran, converged, and
#' failed when fitting a latent model, and how many reached the best log
#' likelihood. Use it to check whether a model's best solution was found
#' repeatedly across starts or only once. A solution reached by only one start
#' may not be the global maximum.
#'
#' @details
#' For a single fitted model, the returned table matches the replication
#' summary that [diagnostics()] computes with its defaults. For an enumeration
#' grid, the function stacks the candidate tables and adds a leading
#' `candidate` column that identifies each row. Candidates whose estimation
#' failed do not appear in the table.
#'
#' For a Monte Carlo study, the function returns the estimates across all
#' replications rather than start-level counts.
#'
#' @param x Supplies the fitted object whose random-start counts you want to
#'   inspect. It accepts a fitted model from [lpa()], [lca()], [multilpa()],
#'   [multilca()], [lta()], or [mixture_regression()]; an enumeration grid from
#'   [enumerate_lpa()], [enumerate_lca()], [enumerate_classes()], or
#'   [enumerate_regressions()]; the output of [diagnostics()]; or a Monte Carlo
#'   study from [monte_carlo()]. Changing `x` changes which fits are summarized,
#'   and passing an unsupported object stops the call. A fit with `known_class`
#'   or with a `distribution` other than the normal one, and a grid over
#'   distributions, are not accepted.
#' @return
#' A data frame with one row per fit, or one row per candidate when `x` is an
#' enumeration grid. Any count that the fit did not record is `NA`. The columns
#' are:
#'
#' * `n_starts`: Number of starts that ran to completion.
#' * `n_screened`: Number of starts used only in a short screening run, or `0`
#'   when no screening occurred.
#' * `n_converged`: Number of starts that converged.
#' * `n_failed`: Number of starts that failed or produced no log likelihood.
#' * `n_best_replicated`: Number of starts whose log likelihood lies within
#'   `tolerance` of the best value.
#' * `share`: Ratio of `n_best_replicated` to `n_starts`.
#' * `tolerance`: Log-likelihood difference threshold within which two starts
#'   count as the same solution.
#' * `best_start`: Index of the start that produced the reported fit.
#' * `log_likelihood`: Log likelihood of the reported fit.
#'
#' When `x` is a Monte Carlo study, the data frame instead has one row per
#' replication, analysis model, and parameter, with columns `replication`,
#' `model`, the parameter label columns, `estimate`, `standard_error`,
#' `p_value`, `conf_low`, `conf_high`, and `aligned` (whether the classes were
#' matched to the population's).
#' @seealso
#' [plot_trust()] draws the replication counts for every candidate in a grid,
#' [get_checks()] retrieves model checks, and [sensitivity()] refits a model
#' from other seeds.
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' get_replication(fit)
#'
#' # One row per candidate of a grid
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_replication(grid)
#' @export
get_replication <- function(x) {
  if (inherits(x, "latents_monte_carlo")) return(.mc_table(x, "estimates"))
  .latents_wild_table(x, "replication", "get_replication", substitute(x))
}

#' Print and plot everything about any object of the package: its summary, its checks and every plot
#'
#' @description
#' `overview()` prints the textual summary and diagnostic checks of an object
#' returned by the package and draws its available plots. It gives a researcher
#' a single entry point to inspect results before choosing targeted summaries
#' or figures.
#'
#' @details
#' What `overview()` prints and draws depends on the kind of object supplied:
#'
#' * Profile or class fits from [lpa()], [lca()], [multilpa()] or [multilca()],
#'   and transition fits from [lta()] with one first-order transition matrix
#'   for all occasions, show the full [report()] output: summary, descriptives,
#'   checks, and every plot view.
#' * Other model families, including mixture regressions, growth mixtures,
#'   general transition fits, additive fits, and cross-level fits, show their
#'   summary, the checks from [diagnostics()], and the plots from [plot_all()].
#' * Pooled imputations show their summary and the plots from [plot_all()].
#' * Enumeration grids show their summary and the plots from [plot_all()],
#'   covering criteria, entropy, average posterior probabilities, criterion
#'   changes, heat map, smallest class, trust, and tree.
#' * Comparisons, bootstrap tests, bootstrap tables from
#'   [parameter_inference()], and sensitivity analyses print the object or its
#'   summary together with its plot.
#' * Results from [diagnostics()] print the diagnostic result and draw the
#'   plots for the underlying fit.
#'
#' @param x Any object returned by the package to inspect. Accepted inputs
#'   include a fitted model, pooled imputations, an enumeration grid, a
#'   comparison, a bootstrap result, a sensitivity analysis, or a [diagnostics()]
#'   result. A fit with `known_class` or with a `distribution` other than the
#'   normal one, and a grid over distributions, are not accepted.
#' @param plots Controls whether plots are drawn after the printed output. The
#'   default is `TRUE`, which prints first and then draws every available plot
#'   when `ggplot2` is installed; without `ggplot2`, only the printed output
#'   appears. Setting `plots = FALSE` prints the text output only.
#' @return
#' `x`, returned invisibly. The function is called for its printed tables and
#' drawn plots.
#' @seealso
#' [report()] for the model families it covers; [plot_all()] for plots without
#' printed summaries; [get_checks()] for diagnostic checks as a table.
#' @examples
#' fit <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
#'                           n_starts = 2, seed = 1)
#' overview(fit, plots = FALSE)
#' @export
overview <- function(x, plots = TRUE) {
  .latents_require("`plots` must be TRUE or FALSE" = isTRUE(plots) || isFALSE(plots))
  if (.multilpa_any_fit(x)) {
    report(x, plots = plots)
    return(invisible(x))
  }
  kind <- if (inherits(x, "multilpa_diagnostics")) "diagnostics" else .latents_wild_kind(x)
  if (is.na(kind)) .latents_wild_refuse_object(x, "overview", substitute(x))
  if (identical(kind, "diagnostics")) {
    print(x)
    if (isTRUE(plots) && .gg_available()) print(plot_all(x$fit))
    return(invisible(x))
  }
  .latents_wild_print_summary(x)
  if (inherits(x, .latents_model_classes)) {
    cat("\n")
    print(diagnostics(x, plots = FALSE))
  }
  if (isTRUE(plots) && .gg_available()) print(plot_all(x))
  invisible(x)
}

#' Print an object's summary, or the object when its summary has no printer
#' @param x Any object of a known kind.
#' @return `NULL`, invisibly.
#' @noRd
.latents_wild_print_summary <- function(x) {
  if (is.data.frame(x)) {
    print(x)
    return(invisible(NULL))
  }
  summarised <- summary(x)
  # A summary returned as a bare list would print as a dump of its parts;
  # the object's own print method reads it instead.
  if (identical(class(summarised), "list")) print(x) else print(summarised)
  invisible(NULL)
}

#' Read one table of any grid, refusing a grid without it
#' @param x The object.
#' @param table The table's name in `get_results()`.
#' @param verb The calling verb.
#' @param expression The caller's `substitute(x)`.
#' @return A data frame.
#' @noRd
.latents_wild_grid_table <- function(x, table, verb, expression) {
  if (!inherits(x, .latents_enumeration_classes)) {
    label <- .latents_argument_label(expression, "x")
    stop(errorCondition(sprintf(
      "%s() takes an enumeration grid, but `%s` is %s.", verb, label,
      .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  getters <- c(candidates = "get_candidates", fit = "get_candidates",
               best = "get_best", deltas = "get_deltas", knees = "get_knees",
               tree = "get_tree")
  # The grid's catalogue of tables, read without building them: get_results(x,
  # "all") builds every table, and a tree that cannot be built (one usable
  # candidate) would refuse the candidates table with it.
  available <- if (inherits(x, "multilpa_enumeration")) {
    names(.multilpa_catalogue(x))
  } else if (inherits(x, "latents_regression_enumeration")) {
    c("fit", "tree")
  } else {
    method <- utils::getS3method("get_results", intersect(
      class(x), c("latents_family_enumeration", "latents_transition_enumeration"))[1L])
    setdiff(eval(formals(method)$what), "all")
  }
  # A regression grid calls its candidates table "fit".
  if (identical(table, "candidates") && !"candidates" %in% available) table <- "fit"
  if (!table %in% available) {
    has <- unique(getters[intersect(names(getters), available)])
    stop(errorCondition(sprintf(
      "%s() has no table for %s. For this grid: %s.", verb, .latents_describe(x),
      paste(sprintf("%s()", has), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  get_results(x, table)
}

#' Get the table of every candidate model in an enumeration grid, with its criteria and diagnostics
#'
#' @description
#' `get_candidates()` returns the main table of an enumeration grid or a Monte
#' Carlo study. Each row represents one candidate model, or one replication and
#' analysis model in a Monte Carlo study. Researchers use it to compare class
#' counts, fit statistics, classification quality, and estimation checks in one
#' view.
#'
#' @details
#' For most enumeration grids, `get_candidates()` starts from the candidates
#' table and removes columns that are empty in every row. On a class grid, this
#' drops columns such as the covariance structure `model` and Gaussian
#' indicator checks when they contain no data. The columns `warnings` and
#' `error` appear only when a candidate has a warning or failed. For a
#' distribution enumeration grid (`enumerate_lpa(distribution = )`), the
#' function returns the stored table with every column kept.
#'
#' @param x The enumeration grid or Monte Carlo object whose candidate table
#'   you want to inspect. It accepts output from [enumerate_lpa()],
#'   [enumerate_lca()], [enumerate_classes()], [enumerate_regressions()], or
#'   [monte_carlo()]. Changing `x` changes which columns are present because the
#'   table adapts to the model family.
#' @return
#' A data frame containing one row per candidate, or per replication and
#' analysis model in a Monte Carlo study. The columns depend on the input
#' object:
#'
#' * Monte Carlo study: `replication`, `model`, `n_classes`, `log_likelihood`,
#'   `n_parameters`, `aic`, `bic`, `sabic`, `converged`, `valid`,
#'   `permutation`, `error`, `warnings`, `lrt_statistic`, `lrt_df`, and
#'   `lrt_p_value` (see [monte_carlo()]).
#' * Profile or class grid: `candidate` (its name), `n_profiles`,
#'   `n_group_classes`, `model`, `log_likelihood`, `n_parameters`, criteria
#'   (`aic`, `kic`, `aic3`, plus `bic`, `sabic`, `caic`, `awe`, `icl`, and
#'   `clc` with `_groups` or `_individual` suffixes for the sample size they
#'   use), `profile_entropy` and `group_entropy` (relative entropy at each
#'   level), `avepp_min`, `avepp_max`, `avepp_mean`, `avepp_below` (the average
#'   posterior probabilities of the classes and how many fall below the
#'   cutoff 0.8, with `group_` prefixes for group classes), `converged`,
#'   `boundary`, `min_standardized_eigenvalue`, `min_gaussian_mass`, and
#'   `n_best_replicated` (the number of starts that reached the best log
#'   likelihood).
#' * Transition grid: `candidate`, `n_profiles`, `n_group_classes`,
#'   `log_likelihood`, `n_parameters`, `aic`, `bic`, `bic_individual`,
#'   `entropy`, `converged`, `boundary`, and `n_best_replicated`.
#' * Group-class family grid: `candidate`, `model`, `family`,
#'   `between_variance`, `n_group_classes`, `log_likelihood`, `n_parameters`,
#'   `aic`, `bic`, `bic_individual`, `entropy`, `smallest_class`,
#'   `min_effective_groups`, `converged`, `boundary`, and `n_best_replicated`.
#' * Distribution profile grid: `candidate`, `n_profiles`, `distribution`,
#'   `model`, `log_likelihood`, `n_parameters`, `aic`, `bic`, `sabic`,
#'   `entropy`, `smallest_profile`, `min_df`, `converged`, `boundary`,
#'   `n_best_replicated`, and `error`.
#' * Regression grid: `n_classes`, `n_group_classes`, `log_likelihood`,
#'   `n_parameters`, `aic`, `bic`, `bic_rows`, `sabic`, `icl`, `entropy`,
#'   `smallest_share`, `converged`, `n_best_replicated`, and `best_bic` (`TRUE`
#'   for the lowest BIC). It has no `candidate` or `boundary` column.
#' @seealso
#' [get_best()], [get_deltas()], and [get_knees()] summarize the criteria.
#' [plot_criteria()] plots them, and [get_results()] returns the full table.
#' @examples
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_candidates(grid)
#' @export
get_candidates <- function(x) {
  if (inherits(x, "latents_monte_carlo")) return(.mc_table(x, "candidates"))
  if (inherits(x, "latents_monte_carlo_sizes")) return(x$candidates)
  if (inherits(x, "latents_distribution_enumeration")) return(.latents_result(x$table))
  table <- .latents_wild_grid_table(x, "candidates", "get_candidates", substitute(x))
  # A column empty in every row says nothing about these candidates: the
  # covariance structure and Gaussian checks of a class grid, the error of a
  # grid where every candidate fitted. get_results() keeps them for 1.1.9 code.
  empty <- vapply(table, \(column) all(is.na(column) |
    (is.character(column) & !nzchar(trimws(column)))), logical(1))
  table[, !empty, drop = FALSE]
}

#' Get the converged candidate with the lowest value of each information criterion
#'
#' @description
#' `get_best()` returns the converged candidate model with the lowest value on
#' each information criterion from an enumeration grid. For a Monte Carlo
#' study, it returns how often each criterion chose each model. Several
#' criteria can point to the same candidate, and no single criterion chooses a
#' model on its own.
#'
#' @details
#' How `get_best()` summarizes `x` depends on the type of grid or study you
#' supply. On profile or class grids, criteria can be evaluated under different
#' sample-size conventions, and only converged candidates are eligible. On a
#' Monte Carlo study, selection counts summarize how often each criterion picks
#' a model across valid replications.
#'
#' @param x The fitted object to summarize. It can be an enumeration grid from
#'   [enumerate_lpa()], [enumerate_lca()], or [enumerate_classes()], a
#'   distribution enumeration grid, a transition grid, a grid of group-class
#'   families, or a Monte Carlo study from [monte_carlo()]. A regression grid
#'   from [enumerate_regressions()] has no such table, so `get_best()` rejects
#'   it; its [get_candidates()] table marks the lowest BIC in `best_bic`.
#' @return
#' A data frame whose layout matches the input:
#'
#' * Profile or class grid: one row per criterion and sample size, with
#'   `criterion` (`aic`, `kic`, `aic3`, `bic`, `sabic`, `caic`, `awe`, `icl`,
#'   or `clc`), `convention` (the sample size the criterion uses, `"groups"` or
#'   `"individuals"`, or `NA` for AIC, KIC, and AIC3, which use none),
#'   `candidate` (lowest-value converged candidate), `n_profiles`,
#'   `n_group_classes`, `model` (covariance structure), and `value` (its value
#'   of the criterion).
#' * Profile grid over distributions: one row per criterion (`aic`, `bic`,
#'   `sabic`) and scope (`among` as `"all"` or a distribution), with
#'   `candidate`, `n_profiles`, `distribution`, `model`, and `value` of the
#'   converged candidate with the lowest value in that scope.
#'   `unfinished_below` names the lowest candidate that did not converge but
#'   has a lower value still, and is `NA` when there is none.
#' * Transition or group-class family grid: one row, taken from the converged
#'   candidate with the lowest BIC in `get_results(x, "candidates")`.
#' * Monte Carlo study: one row per criterion (`aic`, `bic`, `sabic`, and `lrt`
#'   with an `lrt` pair) and analysis model, with `model`, `n_classes`,
#'   `chosen` (the number of replications in which the criterion chose the
#'   model), `proportion` (its share of the valid replications), `n_valid`, and
#'   `n_invalid`. A replication is valid when every compared model was fitted
#'   and converged or, for `lrt`, gave a test. The `lrt` proportion of the
#'   unrestricted model is the power of the test. A study over several sample
#'   sizes has these rows for each size, with a first column `n`, the
#'   confidence limits `conf_low` and `conf_high` of the proportion, and
#'   `correct`, which marks the population's number of classes.
#' @seealso
#' [get_candidates()] for every candidate and criterion; [get_deltas()],
#' [get_knees()]; [plot_criteria()].
#' @examples
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_best(grid)
#' @export
get_best <- function(x) {
  if (inherits(x, "latents_monte_carlo")) return(.mc_table(x, "selection"))
  if (inherits(x, "latents_monte_carlo_sizes")) return(x$selection)
  if (inherits(x, "latents_distribution_enumeration")) {
    return(.latents_result(.lpa_distribution_best(x)))
  }
  .latents_wild_grid_table(x, "best", "get_best", substitute(x))
}

#' Get how much each information criterion improves as a class or a group class is added
#'
#' @description
#' `get_deltas()` compares each candidate model in a profile or class grid
#' against smaller models that drop one profile or one group class. It reports
#' how much the information criterion drops when you add a class, which helps
#' you judge whether extra classes improve fit. The criterion used is
#' `bic_groups`, which computes the Bayesian information criterion using the
#' number of groups as the sample size.
#'
#' @param x A profile or class grid created by [enumerate_lpa()],
#'   [enumerate_lca()], or [enumerate_classes()]. Transition grids, grids of
#'   group-class families, regression grids, and grids over distributions do not
#'   provide this table and are not accepted.
#' @return
#' A data frame with one row per candidate and these columns:
#'
#' * `candidate`: Name of the candidate model.
#' * `n_profiles`: Number of profiles or classes in the candidate.
#' * `n_group_classes`: Number of group classes in the candidate.
#' * `model`: Covariance structure of the candidate.
#' * `criterion`: Name of the criterion, always `bic_groups`.
#' * `value`: Candidate value of `bic_groups`, or `NA` when the candidate did
#'   not converge.
#' * `delta_profile`: Value of `bic_groups` for the candidate with one fewer
#'   profile (same group classes and covariance structure) minus `value`, so a
#'   positive number means that this candidate is lower.
#' * `from_profile`: Name of the smaller profile candidate used for
#'   `delta_profile`.
#' * `delta_group_class`: Value of `bic_groups` for the candidate with one
#'   fewer group class (same profiles and covariance structure) minus `value`.
#' * `from_group_class`: Name of the smaller group-class candidate used for
#'   `delta_group_class`.
#'
#' A delta is `NA` when no smaller candidate exists or when either candidate
#' did not converge.
#' @seealso
#' [plot_deltas()] draws the changes, alongside [get_knees()] and [get_best()].
#' @examples
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_deltas(grid)
#' @export
get_deltas <- function(x) {
  .latents_wild_grid_table(x, "deltas", "get_deltas", substitute(x))
}

#' Get the candidate after which adding classes improves each information criterion much less
#'
#' @description
#' `get_knees()` finds the knee along each line of a profile or class grid. The
#' knee is the candidate model after which adding more classes lowers the
#' information criterion much less than before. The function also checks
#' whether that knee stays the same when the largest candidate is removed.
#'
#' @details
#' The function evaluates each line using `bic_groups`, which is the Bayesian
#' information criterion calculated with the number of groups as the sample
#' size. Both axes of a line are rescaled to run from `0` to `1` before the
#' knee is located. The knee is the candidate that sits furthest below the
#' straight line connecting the first candidate to the last.
#'
#' A line needs at least three candidates to have a knee. It needs at least
#' four candidates for knee stability to be assessed. A line whose criterion
#' does not fall from the first candidate to the last has no knee, and neither
#' has one whose criterion never lies below the straight line.
#'
#' @param x Supplies the enumeration grid from [enumerate_lpa()],
#'   [enumerate_lca()], or [enumerate_classes()]. There is no default value.
#'   Transition grids, grids of group-class families, regression grids, and grids
#'   over distributions do not provide this table and are not accepted.
#' @return
#' A data frame with one row per line and the following columns:
#'
#' * `direction`: Identifies `"profiles"` along the number of profiles at a
#'   fixed number of group classes, `"group_classes"` along the number of group
#'   classes at a fixed number of profiles, or `"parameters"` for every
#'   candidate of one covariance structure, ordered by parameter count.
#' * `line`: Records which quantity is held fixed along the line.
#' * `criterion`: Records the criterion name, which is `bic_groups`.
#' * `from`: Gives the first candidate on the line.
#' * `to`: Gives the last candidate on the line.
#' * `n_points`: Gives the number of candidates on the line. Candidates that
#'   did not converge are left out.
#' * `knee_candidate`: Gives the candidate at the knee, or `NA` when no knee
#'   exists.
#' * `distance`: Gives how far the knee sits below the straight line in
#'   rescaled units.
#' * `knee_without_largest`: Gives the knee found after leaving out the largest
#'   candidate.
#' * `stable`: Reports `TRUE` when both knees match, or `NA` when the line has
#'   no knee or fewer than four candidates.
#' * `note`: Explains why a knee or its stability is missing, or says that the
#'   knee moves when the largest candidate is left out.
#' @seealso
#' [get_deltas()] for the changes behind the lines, [get_best()], and
#' [plot_deltas()].
#' @examples
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_knees(grid)
#' @export
get_knees <- function(x) {
  .latents_wild_grid_table(x, "knees", "get_knees", substitute(x))
}

#' Get how the classes of each candidate split into the classes of the next, as a table
#'
#' @description
#' `get_tree()` returns the class-splitting flows plotted by [plot_tree()] as a
#' table. For each pair of consecutive candidates in a tree, it shows how much
#' of each class in the smaller candidate moves into each class in the larger
#' candidate.
#'
#' @param x An enumeration grid from [enumerate_lpa()], [enumerate_lca()],
#'   [enumerate_classes()], or [enumerate_regressions()]. It needs at least two
#'   candidates that can form a tree. A grid over distributions is not accepted.
#' @return
#' A data frame with one row per flow between a class of one candidate and a
#' class of the next, with these columns:
#'
#' * `tree`: Name of the tree, since a grid can hold several trees such as one
#'   per covariance structure.
#' * `level`: `"individuals"` when cases split into profiles or classes, or
#'   `"groups"` when groups split into group classes, which is the case for a
#'   grid of group-class families.
#' * `from_candidate`: Name of the smaller candidate.
#' * `from_class`: Class label in the smaller candidate.
#' * `from_share`: Share of all units in `from_class`.
#' * `to_candidate`: Name of the next, larger candidate.
#' * `to_class`: Class label in the next candidate.
#' * `to_share`: Share of all units in `to_class`.
#' * `mass`: Share of all units that goes from `from_class` to `to_class`.
#' * `share_of_from`: `mass` expressed as a share of `from_class`.
#' * `share_of_to`: `mass` expressed as a share of `to_class`.
#' @seealso
#' [plot_tree()] draws the flows and chooses the trees.
#' @examples
#' grid <- enumerate_lpa(faithful, c("eruptions", "waiting"),
#'                       n_profiles = 1:3, model = "EEI",
#'                       n_starts = 2, seed = 1)
#' get_tree(grid)
#' @export
get_tree <- function(x) {
  .latents_wild_grid_table(x, "tree", "get_tree", substitute(x))
}
