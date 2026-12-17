# Descriptive plots of the data a model is fitted to: the distribution of each
# indicator, how its variance splits between and within groups, and how far
# the group means spread. They draw a data frame, or the data a fit carries.

utils::globalVariables(c("base", "top", "lower", "upper", "middle", "variable",
                         "sd_between", "sd_within", "part", "icc_label",
                         "group_mean", "low", "high", "rank", "grand", "mean_of_means",
                         "occasion", "value", "group", "xmin", "xmax", "y", "tag", "average", "standing", "set", "n", "square",
                         "from", "to", "label", "orange_label", "grey_label",
                         "orange_side", "grey_side", "orange_y", "grey_y", "count",
                         "stratum"))

#' The data, indicators and group identifier a descriptive plot draws
#'
#' A data frame gives them through `vars` and `id`; a fit gives its own stored
#' data, continuous indicators and group identifier, and refuses `vars` and
#' `id`.
#' @param x A data frame or a fit [descriptives()] accepts.
#' @param vars,id As supplied to the plot function.
#' @param verb The plot function's name, for messages.
#' @param expression The caller's expression for `x`.
#' @param need_id Whether the plot needs groups.
#' @return A list with `data`, `vars` (numeric columns) and `id` (`NULL` when
#'   not needed and not given).
#' @noRd
.latents_descriptive_source <- function(x, vars, id, verb, expression,
                                        need_id = TRUE) {
  label <- .latents_argument_label(expression, "x")
  if (inherits(x, c("multilpa", "multilpa_covariates", "multilpa_transitions"))) {
    if (!is.null(vars) || !is.null(id)) {
      stop(errorCondition(sprintf(paste(
        "%s() draws a fit's own indicators and groups, so `vars` and `id` are",
        "not given with it; pass the data frame to choose them."), verb),
        class = "latents_bad_argument", call = NULL))
    }
    if (need_id && isTRUE(x$single_level)) {
      stop(errorCondition(sprintf(
        "%s() needs groups, and `%s` is a single-level fit.", verb, label),
        class = "latents_nothing_to_plot", call = NULL))
    }
    vars <- .multilpa_continuous_names(x)
    if (length(vars) == 0L) {
      stop(errorCondition(sprintf(
        "%s() draws continuous indicators, and `%s` has none.", verb, label),
        class = "latents_nothing_to_plot", call = NULL))
    }
    return(list(data = .multilpa_model_frame(x), vars = vars,
                id = if (isTRUE(x$single_level)) NULL else x$id))
  }
  if (!is.data.frame(x)) {
    stop(errorCondition(sprintf(paste(
      "%s() takes a data frame or a profile fit from lpa(), multilpa() or",
      "lta(), but `%s` is %s."), verb, label, .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  if (!(is.null(id) || (is.character(id) && length(id) == 1L && !is.na(id)))) {
    stop(errorCondition("`id` must be one column name.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(id) && !id %in% names(x)) {
    stop(errorCondition(sprintf("`id` names `%s`, which `%s` does not have.%s",
                                id, label, .latents_did_you_mean(id, names(x))),
                        class = "latents_bad_data", call = NULL))
  }
  if (need_id && is.null(id)) {
    stop(errorCondition(sprintf(
      "%s() compares groups: name the group column with `id`.", verb),
      class = "latents_bad_argument", call = NULL))
  }
  if (!(is.null(vars) || (is.character(vars) && length(vars) > 0L && !anyNA(vars)))) {
    stop(errorCondition("`vars` must be column names.",
                        class = "latents_bad_argument", call = NULL))
  }
  absent <- setdiff(vars, names(x))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`vars` names %s, which `%s` does not have.%s",
                                .latents_name_list(absent), label,
                                .latents_did_you_mean(absent, names(x))),
                        class = "latents_bad_data", call = NULL))
  }
  numeric_columns <- names(x)[vapply(x, is.numeric, logical(1))]
  vars <- unique(vars %||% setdiff(numeric_columns, id))
  not_numeric <- setdiff(vars, numeric_columns)
  if (length(not_numeric) > 0L) {
    stop(errorCondition(sprintf("%s() draws numeric columns; %s %s not numeric.",
                                verb, .latents_name_list(not_numeric),
                                if (length(not_numeric) == 1L) "is" else "are"),
                        class = "latents_bad_data", call = NULL))
  }
  if (length(vars) == 0L) {
    stop(errorCondition(sprintf("`%s` has no numeric column to draw.", label),
                        class = "latents_nothing_to_plot", call = NULL))
  }
  empty <- vars[vapply(vars, function(v) !any(is.finite(x[[v]])), logical(1))]
  if (length(empty) > 0L) {
    stop(errorCondition(sprintf("%s %s no observed value.",
                                .latents_name_list(empty),
                                if (length(empty) == 1L) "has" else "have"),
                        class = "latents_bad_data", call = NULL))
  }
  list(data = x, vars = vars, id = id)
}

#' The raincloud of a data frame: one row per variable
#'
#' Each row holds the variable's density above its baseline, a box from the
#' first to the third quartile with the median, and the observed values as
#' points below. Values are drawn on one shared axis, so the variables should
#' share a scale. Above 1,500 values a variable shows 1,500 of them, evenly
#' spaced over its sorted values, so the points keep the distribution's shape
#' and the plot needs no random numbers.
#' @noRd
.gg_data_raincloud <- function(source, main, subtitle) {
  vars <- source$vars
  shown_limit <- 1500L
  position <- stats::setNames(rev(seq_along(vars)), vars)
  pieces <- lapply(vars, function(v) {
    values <- source$data[[v]]
    values <- sort(values[is.finite(values)])
    n <- length(values)
    quartiles <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
    cloud <- if (length(unique(values)) > 1L) {
      density <- stats::density(values, n = 256L, cut = 0)
      data.frame(variable = v, x = density$x, base = position[[v]],
                 top = position[[v]] + 0.55 * density$y / max(density$y))
    }
    kept <- if (n > shown_limit) values[unique(round(seq(1, n, length.out = shown_limit)))] else values
    ordering <- seq_along(kept)
    list(cloud = cloud,
         box = data.frame(variable = v, y = position[[v]], lower = quartiles[1L],
                          middle = quartiles[2L], upper = quartiles[3L]),
         rain = data.frame(variable = v, value = kept,
                           y = position[[v]] - 0.22 +
                             0.2 * ((ordering * 0.618034) %% 1 - 0.5)),
         thinned = n > shown_limit)
  })
  cloud <- do.call(rbind, lapply(pieces, `[[`, "cloud"))
  box <- do.call(rbind, lapply(pieces, `[[`, "box"))
  rain <- do.call(rbind, lapply(pieces, `[[`, "rain"))
  thinned <- any(vapply(pieces, `[[`, logical(1), "thinned"))
  ink <- "#0072B2"
  plot <- ggplot2::ggplot()
  if (!is.null(cloud)) {
    plot <- plot + ggplot2::geom_ribbon(
      data = cloud, ggplot2::aes(x = x, ymin = base, ymax = top, group = variable),
      fill = "#56B4E9", alpha = 0.7, colour = NA)
  }
  plot +
    ggplot2::geom_point(data = rain, ggplot2::aes(x = value, y = y),
                        colour = ink, alpha = 0.3, size = 0.6, stroke = 0) +
    ggplot2::geom_rect(data = box,
                       ggplot2::aes(xmin = lower, xmax = upper,
                                    ymin = y - 0.07, ymax = y - 0.01),
                       fill = "white", colour = "grey20", linewidth = 0.35) +
    ggplot2::geom_segment(data = box,
                          ggplot2::aes(x = middle, xend = middle,
                                       y = y - 0.07, yend = y - 0.01),
                          colour = "grey10", linewidth = 0.9) +
    ggplot2::scale_y_continuous(breaks = position, labels = names(position),
                                expand = ggplot2::expansion(add = c(0.4, 0.15))) +
    .gg_titles(main, subtitle, "Distribution of each variable",
               paste0("Density above; box from the first to the third quartile ",
                      "with the median, and the values as points",
                      if (thinned) sprintf(" (%s per variable at most)",
                                           format(shown_limit, big.mark = ","))
                      else "", ", below")) +
    ggplot2::labs(x = "Value", y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey92",
                                                              linewidth = 0.3),
                   axis.text.y = ggplot2::element_text(size = ggplot2::rel(1.05),
                                                       colour = "grey15"))
}

#' Plot how each variable's spread divides between and within groups
#'
#' `plot_icc()` plots, for each variable, the standard deviation of the group
#' means and the standard deviation of the values around their own group's
#' mean, joined by a bar, and labels each variable with its intraclass
#' correlation.
#'
#' @details
#' One row per variable, ordered by the intraclass correlation, the highest at
#' the top. The circle is the standard deviation between groups, the triangle
#' the standard deviation within groups; the two also differ in colour. The
#' label on the right is the intraclass correlation, the share of the
#' variance that lies between groups. Every number is the one
#' [descriptives()] reports for the same data, which also documents how each
#' is estimated; missing values are left out variable by variable.
#'
#' A multilevel profile analysis needs variance between groups: an ICC(1)
#' near zero leaves the groups nothing to differ in.
#'
#' @param x A data frame, with `vars` and `id` naming its columns; a
#'   two-level profile fit that [descriptives()] accepts (from [multilpa()] or
#'   [lta()]), which is drawn on its own indicators and groups; or a
#'   [descriptives()] result computed with `id`, which is drawn as it stands
#'   (one panel per stratum when it was computed with `by`).
#' @param vars For a data frame: the numeric columns to draw; `NULL`
#'   (default) draws every numeric column except `id`.
#' @param id For a data frame: the column that identifies the groups.
#' @param main,subtitle Title and subtitle of the plot. `NULL` (default)
#'   keeps the plot's own text.
#' @return A ggplot object.
#'
#'   Errors: `latents_bad_argument` for a data frame without `id`, or a fit
#'   given `vars` or `id`; `latents_bad_data` for a column `x` does not have,
#'   a non-numeric column, or a variable with no observed value;
#'   `latents_nothing_to_plot` for a single-level fit or one without
#'   continuous indicators; `latents_not_a_fit` for any other object;
#'   `latents_missing_package` when ggplot2 is not installed.
#' @references
#' Bliese, P. D. (2000). Within-group agreement, non-independence, and
#' reliability: Implications for data aggregation and analysis. In K. J.
#' Klein & S. W. J. Kozlowski (Eds.), *Multilevel theory, research, and
#' methods in organizations* (pp. 349-381). Jossey-Bass.
#' @seealso [descriptives()] for the same numbers as a table;
#'   [plot_group_means()] and [plot_raincloud()].
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot_icc(course_engagement, vars = c("browse", "lectures", "forum_read"),
#'          id = "student")
#' @export
plot_icc <- function(x, vars = NULL, id = NULL, main = NULL, subtitle = NULL) {
  if (inherits(x, "latents_descriptives")) {
    if (!is.null(vars) || !is.null(id)) {
      stop(errorCondition(paste(
        "A descriptives() result carries its own variables and groups;",
        "drop `vars` and `id`."), class = "latents_bad_argument", call = NULL))
    }
    if (!"icc" %in% names(x)) {
      stop(errorCondition(paste(
        "This description has no groups, so no intraclass correlation:",
        "describe the data with `id`, as in descriptives(data, vars, id = )."),
        class = "latents_nothing_to_plot", call = NULL))
    }
    .gg_require()
    return(.plot_icc_table(as.data.frame(x), main, subtitle, .descriptives_stratum(x)))
  }
  source <- .latents_descriptive_source(x, vars, id, "plot_icc", substitute(x))
  .gg_require()
  table <- as.data.frame(descriptives(source$data, vars = source$vars, id = source$id))
  .plot_icc_table(table, main, subtitle, NULL)
}

#' Draw the between- and within-group spread from a descriptives() table
#' @param table A plain descriptives() table with `sd_between`, `sd_within`
#'   and `icc`.
#' @param stratum Name of the stratifier column, or `NULL`; each stratum gets
#'   its own panel.
#' @return A ggplot object.
#' @noRd
.plot_icc_table <- function(table, main, subtitle, stratum) {
  if (anyNA(table$icc)) {
    stop(errorCondition(sprintf(paste(
      "No intraclass correlation for %s: each needs at least two groups and",
      "values that vary."), .latents_name_list(table$variable[is.na(table$icc)])),
      class = "latents_nothing_to_plot", call = NULL))
  }
  # Variables are ordered by their ICC, averaged over the strata when there
  # are strata, so every panel lists them in the same order.
  average_icc <- tapply(table$icc, table$variable, mean)
  levels <- names(average_icc)[order(average_icc, names(average_icc))]
  table$variable <- factor(table$variable, levels = levels)
  table$stratum <- if (is.null(stratum)) "all" else table[[stratum]]
  ends <- rbind(
    data.frame(variable = table$variable, stratum = table$stratum,
               part = "Between groups", value = table$sd_between),
    data.frame(variable = table$variable, stratum = table$stratum,
               part = "Within groups", value = table$sd_within))
  right <- max(ends$value) * 1.06
  table$icc_label <- sprintf("ICC %.2f", table$icc)
  colours <- c("Between groups" = "#D55E00", "Within groups" = "#56B4E9")
  ggplot2::ggplot(ends, ggplot2::aes(x = value, y = variable)) +
    ggplot2::geom_segment(data = table,
                          ggplot2::aes(x = sd_between, xend = sd_within,
                                       y = variable, yend = variable),
                          colour = "grey78", linewidth = 2.2, lineend = "round") +
    ggplot2::geom_point(ggplot2::aes(fill = part, shape = part), size = 4,
                        colour = "white", stroke = 0.8) +
    ggplot2::geom_text(data = table,
                       ggplot2::aes(x = right, y = variable, label = icc_label),
                       hjust = 0, size = 3.6, colour = "grey15") +
    ggplot2::scale_fill_manual(values = colours, name = NULL) +
    ggplot2::scale_shape_manual(values = c("Between groups" = 21, "Within groups" = 24),
                                name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, right * 1.25),
                                breaks = pretty(c(0, max(ends$value)))) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::coord_cartesian(clip = "off") +
    (if (!is.null(stratum)) ggplot2::facet_wrap(ggplot2::vars(stratum))) +
    .gg_titles(main, subtitle, "How much of each variable lies between groups",
               "Standard deviation of the group means, and of the values around each group's mean") +
    ggplot2::labs(x = "Standard deviation", y = NULL) +
    .gg_theme() +
    .gg_top_legend() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey92",
                                                              linewidth = 0.3),
                   axis.text.y = ggplot2::element_text(size = ggplot2::rel(1.05),
                                                       colour = "grey15"))
}

#' Plot each group's mean of each variable, ranked, with its spread and the
#' distribution of the group means
#'
#' `plot_group_means()` plots, in one panel per variable, every group's mean
#' as a point, the groups ranked up the vertical axis from the lowest mean to
#' the highest, with a line over the middle 80% of the group's values, from
#' its 10th to its 90th percentile. Below the groups sits the density of the
#' group means.
#'
#' @details
#' The panel separates the two parts of a variable's spread. Each group's line
#' is its spread around its own mean: the variation within groups. The
#' density along the bottom is the distribution of the group means: the
#' variation between groups. A narrow density under long lines is a variable
#' that differs little between groups; a wide density under short lines
#' differs mostly between them.
#'
#' Two vertical lines mark two means, which differ when the groups have
#' different numbers of values. The orange dashed line, which also crosses the
#' density, is the mean of the group means, each group counted once: the
#' centre of the between-group distribution. The grey line is the grand
#' mean, the mean of all the values, each value counted once, which is the
#' group means weighted by their sizes. Both values are printed in the panel,
#' in their lines' colours and named in words; `mean_labels` chooses where,
#' and `digits` how many decimals.
#'
#' The line is a percentile range, not a standard deviation either side of
#' the mean, so it stays within the observed values and shows their skew: on
#' ratings piled up at zero it runs from the floor into the tail, where a
#' standard deviation would run below zero.
#'
#' The density is a Gaussian kernel density of the group means
#' ([stats::bw.nrd0()] bandwidth), reflected at the smallest and largest
#' observed value (Silverman, 1986) so that means piled up at a bound peak
#' there; it is drawn over the range of the group means.
#'
#' A group's mean and percentiles use its observed values of the variable; a
#' group with one value has no line, and a group with none is left out of
#' that panel. The density needs at least two distinct group means and is
#' left out of a panel that has fewer.
#'
#' @param x A data frame, with `vars` and `id` naming its columns, or a
#'   two-level profile fit that [descriptives()] accepts (from [multilpa()] or
#'   [lta()]), which is drawn on its own indicators and groups.
#' @inheritParams plot_icc
#' @param mean_labels Where the two means are printed: `"corner"` (default)
#'   writes both in each panel's top-left corner, `"line"` beside their own
#'   lines at the top of the panel, `"title"` in the panel title, `"below"`
#'   under the density where the lines end, and `"none"` leaves them out.
#' @param digits Decimal places of the printed means. `NULL` (default)
#'   chooses them per variable from its standard deviation, three significant
#'   digits of it: one decimal for ratings on 0 to 100.
#' @return A ggplot object.
#'
#'   Errors: as [plot_icc()], except that a variable needs only one group;
#'   `latents_bad_argument` for a `mean_labels` or `digits` it cannot use.
#' @references
#' Silverman, B. W. (1986). *Density estimation for statistics and data
#' analysis*. Chapman and Hall.
#' @seealso [plot_icc()] for the same spread summarised by variable;
#'   [plot_group_series()] for the groups' values in order;
#'   [descriptives()] for the numbers.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot_group_means(course_engagement, vars = c("browse", "lectures"),
#'                  id = "student")
#' @export
plot_group_means <- function(x, vars = NULL, id = NULL, main = NULL,
                             subtitle = NULL,
                             mean_labels = c("corner", "line", "title", "below", "none"),
                             digits = NULL) {
  source <- .latents_descriptive_source(x, vars, id, "plot_group_means",
                                        substitute(x))
  mean_labels <- .latents_match_formal(mean_labels)
  if (!is.null(digits) && !(is.numeric(digits) && length(digits) == 1L &&
                             is.finite(digits) && digits >= 0 &&
                             isTRUE(all.equal(digits, round(digits))))) {
    stop(errorCondition("`digits` must be NULL or a single whole number of at least 0.",
                        class = "latents_bad_argument", call = NULL))
  }
  .gg_require()
  groups <- source$data[[source$id]]
  pieces <- lapply(source$vars, function(v) {
    values <- source$data[[v]]
    kept <- is.finite(values) & !is.na(groups)
    by_group <- split(values[kept], groups[kept], drop = TRUE)
    means <- vapply(by_group, mean, numeric(1))
    # Each group's spread is the range of its middle 80%, its own 10th to
    # 90th percentile: unlike the mean plus or minus a standard deviation it
    # stays inside the values the variable can take and shows their skew.
    spreads <- vapply(by_group, function(g) {
      if (length(g) > 1L) stats::quantile(g, c(0.1, 0.9), names = FALSE) else c(NA_real_, NA_real_)
    }, numeric(2))
    ordering <- order(means, names(means))
    count <- length(means)
    mean_of_means <- mean(means)
    # The density sits below the ranked groups, its base at -0.24 J and its
    # peak 0.2 J above the base, in the units of the rank axis.
    base <- -0.24 * count
    curve <- if (length(unique(means)) > 1L) {
      d <- .reflected_density(means, min(values[kept]), max(values[kept]))
      data.frame(variable = v, x = d$x, base = base,
                 top = base + 0.2 * count * d$y / max(d$y))
    }
    stroke <- if (!is.null(curve)) {
      data.frame(variable = v, x = mean_of_means, base = base,
                 top = stats::approx(curve$x, curve$top, xout = mean_of_means,
                                     rule = 2)$y)
    }
    list(
      groups = data.frame(variable = v, group = names(means)[ordering],
                          group_mean = unname(means[ordering]),
                          low = unname(spreads[1L, ordering]),
                          high = unname(spreads[2L, ordering]),
                          rank = seq_along(ordering)),
      curve = curve, stroke = stroke,
      means = data.frame(variable = v, grand = mean(values[kept]),
                         mean_of_means = mean_of_means, base = base,
                         count = count,
                         decimals = digits %||% .decimals_for(values[kept])))
  })
  bind <- function(part) {
    frame <- do.call(rbind, lapply(pieces, `[[`, part))
    if (is.null(frame)) {
      frame <- data.frame(variable = character(), x = numeric(), base = numeric(),
                          top = numeric())
    }
    frame$variable <- factor(frame$variable, levels = source$vars)
    frame
  }
  cells <- bind("groups")
  curve <- bind("curve")
  stroke <- bind("stroke")
  means <- bind("means")
  # Adding zero turns a rounded -0 into 0, so a mean of -0.0001 prints "0.00".
  shown <- function(value, decimals = means$decimals) {
    sprintf("%.*f", as.integer(decimals), round(value, decimals) + 0)
  }
  plot <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = curve, ggplot2::aes(x = x, ymin = base, ymax = top),
                         fill = "#D55E00", alpha = 0.15) +
    ggplot2::geom_line(data = curve, ggplot2::aes(x = x, y = top),
                       colour = "#D55E00", linewidth = 0.6) +
    ggplot2::geom_linerange(data = cells,
                            ggplot2::aes(y = rank, xmin = low, xmax = high),
                            colour = "#56B4E9", alpha = 0.45, linewidth = 0.4,
                            na.rm = TRUE) +
    ggplot2::geom_vline(data = means, ggplot2::aes(xintercept = grand),
                        colour = "grey40", linewidth = 0.45) +
    ggplot2::geom_vline(data = means, ggplot2::aes(xintercept = mean_of_means),
                        colour = "#D55E00", linetype = "dashed", linewidth = 0.5) +
    ggplot2::geom_segment(data = stroke,
                          ggplot2::aes(x = x, xend = x, y = base, yend = top),
                          colour = "#D55E00", linewidth = 0.8) +
    ggplot2::geom_point(data = cells, ggplot2::aes(x = group_mean, y = rank),
                        colour = "#0072B2", size = 0.9)
  panel_titles <- if (identical(mean_labels, "title")) {
    ggplot2::as_labeller(stats::setNames(
      sprintf("%s\nmean of means %s \u00b7 grand mean %s", means$variable,
              shown(means$mean_of_means), shown(means$grand)),
      as.character(means$variable)))
  } else {
    "label_value"
  }
  plot <- plot + .group_mean_labels(means, mean_labels, shown) +
    ggplot2::facet_wrap(ggplot2::vars(variable),
                        nrow = if (length(source$vars) > 4L) 2L else 1L,
                        labeller = panel_titles) +
    .gg_titles(main, subtitle, "Each group's mean, ranked, with its spread",
               paste("Point: the group's mean; blue line: its middle 80% of values",
                     "(10th to 90th percentile). Below: the density of the group means"),
               caption = paste(
                 "Orange dashed line: the mean of the group means (each group once).",
                 "Grey line: the grand mean, the mean of all values (each value once).")) +
    ggplot2::labs(x = NULL, y = "Groups, from the lowest mean to the highest") +
    .gg_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
  if (identical(mean_labels, "title")) {
    plot <- plot + ggplot2::theme(strip.text = ggplot2::element_text(
      hjust = 0, lineheight = 1.1, size = ggplot2::rel(0.85)))
  }
  plot
}

#' @rdname descriptives
#' @param main,subtitle Title and subtitle of the plot. `NULL` (default)
#'   keeps the plot's own text.
#' @export
plot.latents_descriptives <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "plot()", "It takes `main` and `subtitle`.")
  .gg_require()
  table <- as.data.frame(x)
  stratum <- .descriptives_stratum(x)
  if ("icc" %in% names(table) && !all(is.na(table$icc))) {
    return(.plot_icc_table(table, main, subtitle, stratum))
  }
  table$stratum <- if (is.null(stratum)) "All values" else
    ifelse(is.na(table[[stratum]]), "(missing)", as.character(table[[stratum]]))
  table$variable <- factor(table$variable, levels = unique(table$variable))
  ggplot2::ggplot(table, ggplot2::aes(y = stratum)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = min, xmax = max), colour = "grey60",
                            linewidth = 1.6, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = mean), shape = 21, size = 3.4,
                        fill = "#0072B2", colour = "white", na.rm = TRUE) +
    ggplot2::facet_wrap(ggplot2::vars(variable), scales = "free_x", ncol = 1L) +
    .gg_titles(main, subtitle, "Each variable's mean and range",
               "Point: the mean; grey line: from the smallest to the largest value") +
    ggplot2::labs(x = NULL, y = if (is.null(stratum)) NULL else stratum) +
    .gg_theme() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   axis.text.y = if (is.null(stratum)) ggplot2::element_blank() else
                     ggplot2::element_text())
}

#' The stratifier column of a descriptives() table, or NULL
#' @noRd
.descriptives_stratum <- function(x) {
  columns <- c("variable", "n", "n_missing", "mean", "sd", "min", "max",
               "n_distinct", "n_groups", "sd_within", "sd_between", "icc")
  extra <- setdiff(names(x), columns)
  if (length(extra) == 0L) NULL else extra[[1L]]
}

#' Decimal places that give three significant digits of a variable's spread
#'
#' One decimal for a standard deviation from 10 to 100 (ratings on 0 to 100),
#' two for one from 1 to 10, and so on; two for a constant variable.
#' @return A single non-negative integer.
#' @noRd
.decimals_for <- function(values) {
  spread <- if (length(values) > 1L) stats::sd(values) else NA_real_
  if (!is.finite(spread) || spread <= 0) return(2L)
  as.integer(max(0, 2 - floor(log10(spread))))
}

#' Layers that print the mean of the group means and the grand mean
#'
#' `"corner"` writes both in each panel's top-left corner, `"line"` writes
#' each beside its own line at the top of the panel, `"below"` writes them
#' under the density where the lines end; `"title"` and `"none"` add no layer
#' (the panel title carries the values, or nothing does). Each value is in
#' its line's colour, and its text names it, so colour is never the only cue.
#' @param means One row per variable: `variable`, `grand`, `mean_of_means`,
#'   `base` and `count`.
#' @param placement One of the five placements.
#' @param shown Function formatting a value.
#' @return A list of ggplot components, possibly empty.
#' @noRd
.group_mean_labels <- function(means, placement, shown) {
  orange <- "#D55E00"
  grey <- "grey30"
  if (placement %in% c("title", "none") || nrow(means) == 0L) return(list())
  if (identical(placement, "corner")) {
    return(list(
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.14))),
      ggplot2::geom_text(data = transform(means, label = paste("Mean of means",
                                                               shown(mean_of_means))),
                         ggplot2::aes(x = -Inf, y = Inf, label = label),
                         hjust = -0.05, vjust = 1.3, colour = orange, size = 3.2),
      ggplot2::geom_text(data = transform(means, label = paste("Grand mean",
                                                               shown(grand))),
                         ggplot2::aes(x = -Inf, y = Inf, label = label),
                         hjust = -0.05, vjust = 2.9, colour = grey, size = 3.2)))
  }
  if (identical(placement, "line")) {
    # Rotated text reads upward, so a negative vjust sets it left of its line
    # and one above 1 sets it right: the larger mean is labelled on the right.
    sides <- transform(means,
                       orange_side = ifelse(mean_of_means >= grand, 1.4, -0.4),
                       grey_side = ifelse(mean_of_means >= grand, -0.4, 1.4),
                       orange_label = shown(mean_of_means), grey_label = shown(grand))
    return(list(
      ggplot2::geom_text(data = sides,
                         ggplot2::aes(x = mean_of_means, y = Inf, label = orange_label,
                                      vjust = orange_side),
                         angle = 90, hjust = 1.1, colour = orange, size = 3.2),
      ggplot2::geom_text(data = sides,
                         ggplot2::aes(x = grand, y = Inf, label = grey_label,
                                      vjust = grey_side),
                         angle = 90, hjust = 1.1, colour = grey, size = 3.2)))
  }
  under <- transform(means, orange_y = base - 0.05 * count, grey_y = base - 0.12 * count,
                     orange_label = shown(mean_of_means), grey_label = shown(grand))
  list(
    ggplot2::geom_text(data = under,
                       ggplot2::aes(x = mean_of_means, y = orange_y, label = orange_label),
                       colour = orange, size = 3.2, fontface = "bold"),
    ggplot2::geom_text(data = under,
                       ggplot2::aes(x = grand, y = grey_y, label = grey_label),
                       colour = grey, size = 3.2))
}

#' Kernel density of `x` reflected at `lower` and `upper`
#'
#' The sample is mirrored at both bounds and the density of the three copies,
#' with the bandwidth of `x` alone, is evaluated from `from` to `to` and
#' multiplied by three, which removes the kernel's boundary bias at a bound
#' the values reach.
#' @param from,to Where the density is evaluated: by default the range of `x`;
#'   `lower` and `upper` let the tails fall off inside the bounds.
#' @return A data frame with columns `x` and `y`, 512 rows.
#' @noRd
.reflected_density <- function(x, lower, upper, from = min(x), to = max(x)) {
  stopifnot("`x` must have at least two distinct values" = length(unique(x)) > 1L,
            "`lower` and `upper` must bound `x`" = lower <= min(x) && upper >= max(x),
            "`from` and `to` must lie within the bounds" = from >= lower && to <= upper)
  d <- stats::density(c(x, 2 * lower - x, 2 * upper - x), bw = stats::bw.nrd0(x),
                      from = from, to = to, n = 512L)
  data.frame(x = d$x, y = 3 * d$y)
}

#' Plot every group's series of values as a moving average, with the values
#' and the group means as dots in the margins
#'
#' `plot_group_series()` draws, for each variable in its own panel, every
#' group's values in order as one line, smoothed by a moving average, with
#' one dot per value in the left margin and one dot per group, at its mean,
#' in the right margin.
#'
#' @details
#' Each line is the centred moving average of one group's values, taken in
#' their order; the window shrinks at the two ends of a series. A line's
#' colour is where its group's mean stands among the group means of that
#' variable, from blue (lowest) through green to orange (highest), and the
#' lines are lighter the more groups there are. A panel ends at the occasion
#' where 95% of the groups have ended; the margins hold all the values.
#'
#' The left margin has one dot per value, in its group's colour, spread
#' sideways in the shape of the values' density; it holds the variation
#' within and between groups. The right margin has one dot per group at its
#' mean, stacked over 50 bins of the value axis; it holds the variation
#' between groups alone.
#'
#' Each panel has its own value axis and its variable's name inside it.
#' Without `time`, a group's values are taken in the order of its rows.
#'
#' @param x A data frame, with `vars` and `id` naming its columns, or a
#'   two-level profile fit that [descriptives()] accepts (from [multilpa()] or
#'   [lta()]), which is drawn on its own indicators and groups.
#' @inheritParams plot_icc
#' @param time Optional name of a numeric column that orders each group's
#'   values and places them on the x-axis. `NULL` (the default) uses the
#'   order of each group's rows, numbered from one. A fitted model is always
#'   drawn in row order.
#' @param smooth Number of values in the centred moving average: an odd whole
#'   number (default 7). `1` draws the values themselves.
#' @param representative The representative lines of each variable: a number
#'   of sets (default `0`, none), `"mean"` or `"mean_sd"`. With a
#'   number, the groups are split by their mean into that many sets of equal
#'   size, and each set's bold line is the average of its groups' lines at
#'   each occasion. `"mean"` draws the mean of all the values at each
#'   occasion; `"mean_sd"` adds a dashed line one standard deviation either
#'   side, kept within the range of the values. A line stops where fewer than
#'   a fifth of its groups (or fewer than three) have a value.
#' @return A ggplot object.
#'
#'   Errors: as [plot_icc()]; `latents_bad_argument` for a `time` column that
#'   is missing or not numeric, for `smooth` that is not an odd whole
#'   number, or for `representative` that is none of these.
#' @seealso [plot_group_means()] for every group's mean and spread, ranked.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot_group_series(course_engagement, vars = c("browse", "lectures"),
#'                   id = "student")
#' @export
plot_group_series <- function(x, vars = NULL, id = NULL, time = NULL, smooth = 7,
                              representative = 0, main = NULL, subtitle = NULL) {
  source <- .latents_descriptive_source(x, vars, id, "plot_group_series",
                                        substitute(x))
  if (!(is.numeric(smooth) && length(smooth) == 1L && is.finite(smooth) &&
        smooth >= 1 && smooth %% 2 == 1)) {
    stop(errorCondition("`smooth` must be one odd whole number, 1 or more.",
                        class = "latents_bad_argument", call = NULL))
  }
  # `representative`: a number of sets, or the mean line by name.
  mean_line <- is.character(representative) && length(representative) == 1L &&
    representative %in% c("mean", "mean_sd")
  if (!mean_line && !(is.numeric(representative) && length(representative) == 1L &&
                      is.finite(representative) && representative >= 0 &&
                      representative <= 8 &&
                      representative == as.integer(representative))) {
    stop(errorCondition(
      "`representative` must be one whole number from 0 to 8, \"mean\" or \"mean_sd\".",
      class = "latents_bad_argument", call = NULL))
  }
  with_sd <- identical(representative, "mean_sd")
  sets <- if (mean_line) 0L else as.integer(representative)
  half <- (as.integer(smooth) - 1L) %/% 2L
  if (!is.null(time) && !(is.character(time) && length(time) == 1L &&
                          time %in% names(source$data) &&
                          is.numeric(source$data[[time]]))) {
    stop(errorCondition("`time` must name one numeric column of the data.",
                        class = "latents_bad_argument", call = NULL))
  }
  .gg_require()
  groups <- source$data[[source$id]]
  # Each group's values in order: by `time`, else by row.
  ordering <- order(groups, if (is.null(time)) seq_along(groups) else source$data[[time]],
                    seq_along(groups))
  occasion <- if (is.null(time)) {
    stats::ave(seq_along(groups), groups, FUN = seq_along)
  } else {
    source$data[[time]]
  }
  panels <- lapply(source$vars, function(v) {
    values <- source$data[[v]]
    kept <- ordering[is.finite(values[ordering]) & !is.na(groups[ordering])]
    series <- data.frame(variable = v, group = as.character(groups[kept]),
                         occasion = occasion[kept], value = values[kept])
    # Centred moving average of each group's values, in their order; the
    # window shrinks at the two ends, so the line runs the whole series.
    series$average <- stats::ave(series$value, series$group, FUN = function(own) {
      at <- seq_along(own)
      from <- pmax(1L, at - half)
      to <- pmin(length(own), at + half)
      total <- c(0, cumsum(own))
      (total[to + 1L] - total[from]) / (to - from + 1L)
    })
    means <- tapply(series$value, series$group, mean)
    # Where the group's mean stands among the group means, 0 (lowest) to 1:
    # the colour of its line.
    standing <- (rank(means, ties.method = "average") - 1) / max(length(means) - 1L, 1L)
    series$standing <- unname(standing[series$group])
    # Representative lines: the groups in equal-sized sets by their mean, and
    # at each occasion the average of a set's lines.
    typical <- if (sets > 0L) {
      set <- pmin(sets, floor(series$standing * sets) + 1L)
      cells <- stats::aggregate(
        cbind(average, standing, n = 1) ~ occasion + set,
        data = data.frame(series[c("occasion", "average", "standing")], set = set),
        FUN = sum)
      # A set's line stops where fewer than a fifth of its groups remain.
      cells <- subset(cells, n >= max(3, 0.2 * length(means) / sets))
      data.frame(variable = v, occasion = cells$occasion, set = cells$set,
                 average = cells$average / cells$n,
                 standing = (cells$set - 1) / max(sets - 1L, 1L))
    }
    bounds <- range(series$value)
    # The mean line: at each occasion the mean of the values of all the
    # groups and one standard deviation either side (kept within the range of
    # the values), as long as a fifth of the groups have a value there.
    overall <- if (mean_line) {
      everyone <- stats::aggregate(cbind(value, square = value^2, n = 1) ~ occasion,
                                   data = series, FUN = sum)
      everyone <- subset(everyone, n >= max(3, 0.2 * length(means)))
      centre <- everyone$value / everyone$n
      spread <- sqrt(pmax(everyone$square - everyone$n * centre^2, 0) / (everyone$n - 1))
      data.frame(variable = v, occasion = everyone$occasion, average = centre,
                 lower = pmax(centre - spread, bounds[1L]),
                 upper = pmin(centre + spread, bounds[2L]))
    }
    # The panel ends where 95% of the groups have ended; the few longer
    # series are not drawn past it (the margins hold all the values).
    last <- tapply(series$occasion, series$group, max)
    span <- c(min(series$occasion), unname(stats::quantile(last, 0.95, type = 1)))
    width <- diff(span)
    right <- span[2L] + 0.04 * width
    left <- span[1L] - 0.04 * width
    # A margin as stacked dots, one per element of the sample: the value axis
    # in bins, the dots of a bin side by side away from the panel, the
    # fullest bin filling the margin.
    margin <- function(sample, side, n_bins, standing = NA_real_) {
      bin <- pmin(n_bins, floor(n_bins * (sample - bounds[1L]) / diff(bounds)) + 1L)
      place <- stats::ave(seq_along(bin), bin, FUN = seq_along) - 0.5
      reach <- 0.16 * width * place / max(place + 0.5)
      data.frame(variable = v, y = bounds[1L] + (bin - 0.5) * diff(bounds) / n_bins,
                 x = if (side == "left") left - reach else right + reach,
                 standing = standing)
    }
    # Left margin: one dot per value at its own value, inside the outline of
    # the values' density. A dot's distance from the panel is a share of the
    # density's width at its value (a golden-ratio sequence: evenly spread,
    # no random draw).
    density <- .reflected_density(series$value, bounds[1L], bounds[2L],
                                  from = bounds[1L], to = bounds[2L])
    reach <- 0.16 * width * density$y / max(density$y)
    pool <- data.frame(
      variable = v, y = series$value,
      x = left - stats::approx(density$x, reach, xout = series$value)$y *
        ((seq_along(series$value) * 0.6180339887498949) %% 1),
      standing = series$standing)
    list(series = subset(series, occasion <= span[2L]),
         typical = if (!is.null(typical)) subset(typical, occasion <= span[2L]),
         overall = if (!is.null(overall)) subset(overall, occasion <= span[2L]),
         pool = pool,
         between = margin(as.numeric(means), "right", 50L, as.numeric(standing)))
  })
  bind <- function(part) {
    frame <- do.call(rbind, lapply(panels, `[[`, part))
    if (is.null(frame)) return(NULL)
    frame$variable <- factor(frame$variable, levels = source$vars)
    frame
  }
  series <- bind("series")
  # Lighter lines the more groups there are, so their overlap stays readable.
  faint <- min(0.6, max(0.05, 25 / length(unique(series$group))))
  typical <- bind("typical")
  overall <- bind("overall")
  # Axis labels only where there are occasions: the margins are not occasions.
  occasions <- range(series$occasion)
  ggplot2::ggplot() +
    ggplot2::geom_line(data = series,
                       ggplot2::aes(x = occasion, y = average, group = group,
                                    colour = standing),
                       alpha = faint, linewidth = 0.3) +
    ggplot2::scale_colour_gradientn(colours = c("#0072B2", "#009E73", "#D55E00"),
                                    limits = c(0, 1), guide = "none") +
    # Each representative line over a white one, so it reads on the others.
    (if (!is.null(typical)) ggplot2::geom_line(
      data = typical, ggplot2::aes(x = occasion, y = average, group = set),
      colour = "white", linewidth = 0.9)) +
    (if (!is.null(typical)) ggplot2::geom_line(
      data = typical, ggplot2::aes(x = occasion, y = average, group = set,
                                   colour = standing), linewidth = 0.45)) +
    ggplot2::geom_point(data = bind("pool"),
                        ggplot2::aes(x = x, y = y, colour = standing),
                        size = 0.35, stroke = 0, alpha = 0.4) +
    ggplot2::geom_point(data = bind("between"),
                        ggplot2::aes(x = x, y = y, colour = standing),
                        size = 0.8, stroke = 0) +
    # The mean of all the values, and one standard deviation either side.
    (if (with_sd) ggplot2::geom_line(
      data = overall, ggplot2::aes(x = occasion, y = lower),
      colour = "black", linewidth = 0.35, linetype = "dashed")) +
    (if (with_sd) ggplot2::geom_line(
      data = overall, ggplot2::aes(x = occasion, y = upper),
      colour = "black", linewidth = 0.35, linetype = "dashed")) +
    (if (!is.null(overall)) ggplot2::geom_line(
      data = overall, ggplot2::aes(x = occasion, y = average),
      colour = "white", linewidth = 1.1)) +
    (if (!is.null(overall)) ggplot2::geom_line(
      data = overall, ggplot2::aes(x = occasion, y = average),
      colour = "black", linewidth = 0.55)) +
    # The variable's name inside its panel, over the middle of the lines.
    .gg_borderless_label(
      data = data.frame(variable = factor(source$vars, levels = source$vars),
                        x = mean(occasions), label = source$vars),
      ggplot2::aes(x = x, y = Inf, label = label), vjust = 1.15, size = 3.6,
      fontface = "bold", colour = "grey15", fill = "white", alpha = 0.75,
      label.padding = ggplot2::unit(0.12, "lines")) +
    ggplot2::scale_x_continuous(
      breaks = function(limits) {
        ticks <- pretty(occasions)
        subset(ticks, ticks >= occasions[1L] & ticks <= occasions[2L])
      },
      expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    ggplot2::facet_wrap(ggplot2::vars(variable), scales = "free_y",
                        ncol = if (length(source$vars) > 4L) 2L else 1L) +
    .gg_titles(main, subtitle, "Each group's values in order",
               paste0(if (half > 0L) {
                 sprintf("One line per group: the moving average of %d of its values",
                         2L * half + 1L)
               } else "One line per group",
               ", coloured by the group's mean (blue: low; green: middle; orange: high)",
               if (sets > 0L) {
                 sprintf("\nBold: the average line of each of %d equal sets of groups, by mean",
                         sets)
               } else if (mean_line) {
                 paste0("\nBlack: the mean of all the values at each occasion",
                        if (with_sd) "; dashed: one standard deviation either side")
               }),
               caption = paste0(
                 "Left margin: one dot per value, in its group's colour, in the shape of the values' density. Right margin: one dot per group, at its ",
                 "mean, in its line's colour.\n",
                 "The right margin is the variation between groups; the left holds the ",
                 "variation within groups as well.")) +
    ggplot2::labs(x = if (is.null(time)) "Occasion" else time, y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(0.15, "lines"))
}

#' A label without a border, under either name ggplot2 gives its width
#'
#' ggplot2 4.0.0 renamed `label.size` to `linewidth`; each name warns in the
#' versions that use the other.
#' @param ... Arguments of [ggplot2::geom_label()].
#' @return A ggplot2 layer.
#' @noRd
.gg_borderless_label <- function(...) {
  if ("linewidth" %in% ggplot2::GeomLabel$aesthetics()) {
    ggplot2::geom_label(..., linewidth = 0)
  } else ggplot2::geom_label(..., label.size = 0)
}
