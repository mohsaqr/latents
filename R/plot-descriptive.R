# Descriptive plots of the data a model is fitted to: the distribution of each
# indicator, how its variance splits between and within groups, and how far
# the group means spread. They draw a data frame, or the data a fit carries.

utils::globalVariables(c("base", "top", "lower", "upper", "middle", "variable",
                         "sd_between", "sd_within", "part", "icc_label",
                         "group_mean", "low", "high", "rank", "grand", "chance"))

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
#' @param x A data frame, with `vars` and `id` naming its columns, or a
#'   two-level profile fit that [descriptives()] accepts (from [multilpa()] or
#'   [lta()]), which is drawn on its own indicators and groups.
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
  source <- .latents_descriptive_source(x, vars, id, "plot_icc", substitute(x))
  .gg_require()
  table <- descriptives(source$data, vars = source$vars, id = source$id)
  if (anyNA(table$icc)) {
    stop(errorCondition(sprintf(paste(
      "No intraclass correlation for %s: each needs at least two groups and",
      "values that vary."), .latents_name_list(table$variable[is.na(table$icc)])),
      class = "latents_nothing_to_plot", call = NULL))
  }
  levels <- table$variable[order(table$icc, table$variable)]
  table$variable <- factor(table$variable, levels = levels)
  ends <- rbind(
    data.frame(variable = table$variable, part = "Between groups", value = table$sd_between),
    data.frame(variable = table$variable, part = "Within groups", value = table$sd_within))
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

#' Plot each group's mean of each variable, ranked, with its spread
#'
#' `plot_group_means()` plots, in one panel per variable, every group's mean
#' as a point, the groups ranked from the lowest mean to the highest, with a
#' line from one standard deviation below the mean to one above it.
#'
#' @details
#' The points show how far the groups differ in their average; the lines show
#' how much each group varies around its own average. A flat run of points
#' with long lines is a variable that differs little between groups; a steep
#' run with short lines differs mostly between them. The grey horizontal line
#' is the mean of all the values.
#'
#' The dashed curve is where the ranked means would fall if every group had
#' the same mean and differed only by sampling error: group \eqn{j}'s mean is
#' then normal around the mean of all values with standard deviation
#' \eqn{s_w / \sqrt{n_j}}, where \eqn{s_w} is the within-group standard
#' deviation of [descriptives()] and \eqn{n_j} the group's number of values,
#' and the curve is the quantiles of that mixture at the plotting positions
#' \eqn{(i - 0.5) / J}. The orange area between the curve and the points is
#' how far the groups differ beyond chance: it vanishes when the intraclass
#' correlation is zero. A group's mean and standard deviation use
#' its observed values of the variable; a group with one value has no line,
#' and a group with none is left out of that panel.
#'
#' @inheritParams plot_icc
#' @return A ggplot object.
#'
#'   Errors: as [plot_icc()], except that a variable needs only one group.
#' @seealso [plot_icc()] for the same spread summarised by variable;
#'   [descriptives()] for the numbers.
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' plot_group_means(course_engagement, vars = c("browse", "lectures"),
#'                  id = "student")
#' @export
plot_group_means <- function(x, vars = NULL, id = NULL, main = NULL,
                             subtitle = NULL) {
  source <- .latents_descriptive_source(x, vars, id, "plot_group_means",
                                        substitute(x))
  .gg_require()
  groups <- source$data[[source$id]]
  table <- descriptives(source$data, vars = source$vars, id = source$id)
  pieces <- lapply(source$vars, function(v) {
    values <- source$data[[v]]
    kept <- is.finite(values) & !is.na(groups)
    by_group <- split(values[kept], groups[kept], drop = TRUE)
    means <- vapply(by_group, mean, numeric(1))
    spreads <- vapply(by_group, function(g) if (length(g) > 1L) stats::sd(g) else NA_real_,
                      numeric(1))
    ordering <- order(means, names(means))
    grand <- mean(values[kept])
    chance <- .group_means_by_chance(grand, table$sd_within[table$variable == v],
                                     lengths(by_group))
    data.frame(variable = v, group = names(means)[ordering],
               group_mean = unname(means[ordering]),
               low = unname(means[ordering] - spreads[ordering]),
               high = unname(means[ordering] + spreads[ordering]),
               rank = seq_along(ordering), grand = grand, chance = chance)
  })
  cells <- do.call(rbind, pieces)
  cells$variable <- factor(cells$variable, levels = source$vars)
  grand <- unique(cells[c("variable", "grand")])
  ggplot2::ggplot(cells, ggplot2::aes(x = rank, y = group_mean)) +
    ggplot2::geom_hline(data = grand, ggplot2::aes(yintercept = grand),
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmin(chance, group_mean),
                                      ymax = pmax(chance, group_mean)),
                         fill = "#E69F00", alpha = 0.7, na.rm = TRUE) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = low, ymax = high),
                            colour = "#56B4E9", alpha = 0.35, linewidth = 0.4,
                            na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = chance), colour = "grey15",
                       linetype = "dashed", linewidth = 0.55, na.rm = TRUE) +
    ggplot2::geom_point(colour = "#0072B2", size = 0.9) +
    ggplot2::facet_wrap(ggplot2::vars(variable),
                        nrow = if (length(source$vars) > 4L) 2L else 1L) +
    .gg_titles(main, subtitle, "Each group's mean, ranked, with its spread",
               "Point: the group's mean; line: one standard deviation either side",
               caption = paste0(
                 "Grey line: the mean of all values. Dashed curve: where the ranked means would ",
                 "fall if the groups differed by chance alone.\nOrange: how far the groups ",
                 "differ beyond chance.")) +
    ggplot2::labs(x = "Groups, from the lowest mean to the highest", y = NULL) +
    .gg_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank())
}

# Where the ranked group means fall when the groups share one mean and differ
# by sampling error alone: group j's mean is then normal around `grand` with
# standard deviation `sd_within / sqrt(n_j)`, so the ranked means follow the
# quantiles of that mixture at the plotting positions (i - 0.5) / J.
.group_means_by_chance <- function(grand, sd_within, sizes) {
  count <- length(sizes)
  if (!is.finite(sd_within) || sd_within <= 0) return(rep(grand, count))
  spread <- sd_within / sqrt(sizes)
  grid <- seq(grand - 8 * max(spread), grand + 8 * max(spread), length.out = 4001L)
  mixture <- vapply(grid, function(g) mean(stats::pnorm(g, grand, spread)), numeric(1))
  keep <- !duplicated(mixture)
  stats::approx(mixture[keep], grid[keep], xout = (seq_len(count) - 0.5) / count,
                rule = 2)$y
}
