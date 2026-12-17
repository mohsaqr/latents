# plot() for the tables of three_step() and r3step(): a forest plot whose
# numbers stand beside it in columns, under rules, as a journal prints them.
#
# The tables stay data frames. A mark (the class `latents_step_three` and the
# attribute `step_three`) carries what a table cannot say of itself: what was
# estimated, the classes' names and colours, and the interval level.

utils::globalVariables(c("estimate", "position", "conf_low", "conf_high", "key",
                         "at", "at_low", "at_high", "fill"))

#' Mark a step-three table so that plot() can draw it
#'
#' @param result The table, its classes already named (`.latents_relabel()`).
#' @param x The fit.
#' @param kind `"membership"` ([r3step()] with `covariates`), `"distal"` (an
#'   outcome by class), `"pairs"` (its class differences) or the reason, as
#'   text, why the table has no plot.
#' @param level The classes the table is about, as in its `level` column.
#' @param n_classes Number of classes.
#' @param ... Further entries of the mark: `outcome`, `covariates`,
#'   `categorical`, `ci_level`, `method`.
#' @return `result`, with the class `latents_step_three` first.
#' @noRd
.step3_mark <- function(result, x, kind, level, n_classes, ...) {
  groups <- identical(level, "groups")
  word <- switch(level, groups = "group class", persons = "class", "profile")
  # One naming rule for labelled and unlabelled fits: "Profile 2" or the name.
  default <- .latents_label(paste0(gsub(" ", "_", word), "_", seq_len(n_classes)))
  palette <- if (groups) .gg_group_palette else .gg_class_palette
  side <- if (groups) "groups" else "profiles"
  attr(result, "step_three") <- list(
    kind = kind, word = word, classes = .latents_names(x, side, default),
    colours = .latents_colours(x, side, rep_len(palette, n_classes)), ...)
  class(result) <- c("latents_step_three", setdiff(class(result), "latents_step_three"))
  result
}

#' Rows of a step-three table, still drawable
#'
#' subset() drops a data frame's attributes, so the mark is put back.
#' @param x A `latents_step_three` table.
#' @param ... The `subset` and `select` arguments of [subset()].
#' @return The rows of `x`, as a table plot() draws.
#' @noRd
#' @export
subset.latents_step_three <- function(x, ...) {
  kept <- attributes(x)[c("step_three", "adjust", "vcov_type")]
  rows <- NextMethod()
  attributes(rows)[names(kept)] <- kept
  rows
}

#' @noRd
#' @export
as.data.frame.latents_step_three <- function(x, row.names = NULL, optional = FALSE, ...) {
  attr(x, "step_three") <- NULL
  class(x) <- setdiff(class(x), "latents_step_three")
  as.data.frame(x, row.names = row.names, optional = optional, ...)
}

#' Forest plot of a step-three table
#'
#' @param x The table returned by [r3step()] with `covariates`, or by
#'   [three_step()] with `contrast` `"none"` or `"pairs"` for a numeric or
#'   categorical outcome.
#' @param main,subtitle Title and subtitle; `NULL` keeps the view's own.
#' @param ... Unused.
#' @return A ggplot object: one row per estimate with its interval, and the
#'   estimate, interval and p-value in columns beside it. Odds ratios on a
#'   log axis for [r3step()]; means, probabilities or their differences for
#'   [three_step()]. `latents_nothing_to_plot` for any other table.
#' @noRd
#' @export
plot.latents_step_three <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  mark <- attr(x, "step_three", exact = TRUE)
  refuse <- function(...) {
    stop(errorCondition(paste(...), class = c("latents_nothing_to_plot", "latents_bad_argument"),
                        call = NULL))
  }
  if (is.null(mark) || !all(c("estimate", "conf_low", "conf_high") %in% names(x))) {
    refuse("This table no longer has the columns or attributes its plot needs;",
           "plot the table as three_step() or r3step() returned it.")
  }
  if (!mark$kind %in% c("membership", "distal", "pairs")) refuse(mark$kind)
  table <- as.data.frame(x)
  plan <- switch(mark$kind,
                 membership = .step3_plan_membership(table, mark, attr(x, "adjust")),
                 distal = .step3_plan_distal(table, mark),
                 pairs = .step3_plan_pairs(table, mark, attr(x, "adjust")))
  if (nrow(plan$rows) == 0L || !any(is.finite(plan$rows$estimate))) {
    refuse("The table has no estimate to draw.")
  }
  # One block per heading: the tables list a class's headings together.
  plan$rows <- plan$rows[order(match(plan$rows$heading, unique(plan$rows$heading))), ]
  # Tested rows below the level that matches the interval are highlighted.
  alpha <- 1 - mark$ci_level
  tested <- "p" %in% names(plan$rows)
  plan$rows$highlight <- if (tested) !is.na(plan$rows$p) & plan$rows$p < alpha else NA
  errors <- switch(attr(x, "vcov_type") %||% "",
                   robust = , cluster = "Robust standard errors, clustered on the independent units",
                   independent = "Robust standard errors, observations taken as independent",
                   observed = "Model-based standard errors")
  adjustment <- .step3_adjustment(attr(x, "adjust"))
  notes <- c(plan$note, errors, if (tested) adjustment,
             if (tested) sprintf("Shaded rows with filled points: %sp < %s",
                                 if (is.null(adjustment)) "" else "adjusted ",
                                 sub("^0", "", format(alpha, digits = 3))),
             if (anyNA(plan$rows$conf_low)) "A row without an interval has none reported")
  .gg_forest(plan$rows, axis = plan$axis, header = plan$header, reference = plan$reference,
             log_scale = identical(mark$kind, "membership"),
             p_header = if (is.null(adjustment)) "p" else "Adj. p",
             ci_header = sprintf("%s%% CI", format(100 * mark$ci_level)),
             colours = stats::setNames(c(mark$colours, "#0072B2"), c(mark$classes, "")),
             ends = plan$ends) +
    .gg_titles(main, subtitle, plan$title, plan$subtitle, paste(notes, collapse = ".\n"))
}

#' The multiplicity correction of a table, in words; `NULL` without one
#' @param adjust A [stats::p.adjust()] method, or `NULL`.
#' @noRd
.step3_adjustment <- function(adjust) {
  if (is.null(adjust) || identical(adjust, "none")) return(NULL)
  sprintf("p-values adjusted with the %s method", switch(
    adjust, BH = "Benjamini-Hochberg", BY = "Benjamini-Yekutieli", holm = "Holm",
    hochberg = "Hochberg", hommel = "Hommel", bonferroni = "Bonferroni", adjust))
}

#' How step three treated classification error, in words
#' @param method The table's `method`.
#' @noRd
.step3_method_words <- function(method) {
  switch(method,
         bch = "three-step, BCH", ml = "three-step, maximum likelihood",
         proportional = "posterior weights, no correction for classification error",
         modal = "modal assignment, no correction for classification error",
         pseudo_class = "pseudo-class draws, no correction for classification error",
         lanza = "Lanza-Tran-Bray approach", method)
}

#' The classes' names in a column of a step-three table
#'
#' The column holds numbers, `profile_2`, or the names of a labelled fit.
#' @noRd
.step3_class_names <- function(values, mark) {
  if (is.numeric(values)) return(mark$classes[values])
  values <- as.character(values)
  number <- grepl("^[0-9]+$", values)
  values[number] <- mark$classes[as.integer(values[number])]
  .latents_label(values, class_alias = FALSE)
}

#' The class, or the move between two profiles, of every row
#' @param suffix `""` or `"reference_"`.
#' @noRd
.step3_row_classes <- function(table, mark, prefix = "") {
  if (!"from" %in% names(table)) {
    return(.step3_class_names(table[[paste0(prefix, "class")]], mark))
  }
  sprintf("%s to %s", .step3_class_names(table[[paste0(prefix, "from")]], mark),
          .step3_class_names(table[[paste0(prefix, "to")]], mark))
}

#' Headings of the rows: the known class and the category, where there are any
#' @noRd
.step3_headings <- function(table) {
  known <- if ("known_class" %in% names(table)) {
    ifelse(is.na(table$known_class), "All units", as.character(table$known_class))
  }
  parts <- c(if (!is.null(known)) list(known),
             if ("category" %in% names(table)) list(as.character(table$category)))
  if (length(parts) == 0L) return(rep(NA_character_, nrow(table)))
  do.call(paste, c(parts, sep = ", "))
}

#' Rows and wording of the membership regression's odds ratios
#' @noRd
.step3_plan_membership <- function(table, mark, adjust) {
  table <- table[table$term %in% mark$covariates, , drop = FALSE]
  classes <- .step3_class_names(table$outcome, mark)
  reference <- mark$classes[[length(mark$classes)]]
  p <- if (is.null(.step3_adjustment(adjust))) table$p_value else table$p_adjusted
  list(
    rows = data.frame(heading = table$term, label = classes, key = classes,
                      estimate = exp(table$estimate), conf_low = exp(table$conf_low),
                      conf_high = exp(table$conf_high), p = p, stringsAsFactors = FALSE),
    axis = "Odds ratio (log scale)", header = "OR", reference = 1,
    ends = c("lower odds", "higher odds"),
    title = sprintf("Predictors of %s membership", mark$word),
    subtitle = sprintf("Multinomial regression; %s", .step3_method_words(mark$method)),
    note = sprintf("Odds of each %s against %s, per unit of the predictor", mark$word,
                   reference))
}

#' Rows and wording of an outcome by class
#' @noRd
.step3_plan_distal <- function(table, mark) {
  classes <- .step3_row_classes(table, mark)
  moves <- "from" %in% names(table)
  quantity <- if (mark$categorical) "Probability" else "Mean"
  list(
    rows = data.frame(heading = .step3_headings(table), label = classes,
                      key = if (moves) "" else classes, estimate = table$estimate,
                      conf_low = table$conf_low, conf_high = table$conf_high,
                      stringsAsFactors = FALSE),
    axis = if (mark$categorical) "Probability" else sprintf("Mean of %s", mark$outcome),
    header = if (mark$categorical) "Prob." else "Mean", reference = NULL,
    title = sprintf("%s by %s", mark$outcome, if (moves) "transition" else mark$word),
    subtitle = sprintf("%s; %s",
                       if (mark$categorical) "Estimated probability of each category" else
                         "Estimated means", .step3_method_words(mark$method)),
    note = NULL)
}

#' Rows and wording of the class differences of an outcome
#' @noRd
.step3_plan_pairs <- function(table, mark, adjust) {
  quantity <- if (mark$categorical) "probability" else "means"
  p <- if (is.null(.step3_adjustment(adjust))) table$p_value else table$p_adjusted
  list(
    rows = data.frame(
      heading = .step3_headings(table),
      label = sprintf("%s - %s", .step3_row_classes(table, mark),
                      .step3_row_classes(table, mark, "reference_")),
      key = "", estimate = table$estimate, conf_low = table$conf_low,
      conf_high = table$conf_high, p = p, stringsAsFactors = FALSE),
    axis = sprintf("Difference in %s", quantity), header = "Diff.", reference = 0,
    title = sprintf("Differences in %s between %s", mark$outcome,
                    if ("from" %in% names(table)) "transitions" else
                      if (identical(mark$word, "profile")) "profiles" else
                        paste0(mark$word, "es")),
    subtitle = sprintf("Pairwise differences; %s", .step3_method_words(mark$method)),
    note = NULL)
}

#' Draw a forest plot with its numbers in columns
#'
#' The panel holds the points and intervals on an ordinary x scale. The row
#' labels and the number columns stand in the plot's margins, placed in inches
#' from the panel's edges, so they keep their place at any plot size.
#' @param rows A data frame in drawing order: `heading` (`NA` for none; a run
#'   of equal headings is one block), `label`, `key` (a name of `colours`),
#'   `estimate`, `conf_low`, `conf_high`, `highlight` (`TRUE` shades the row,
#'   fills its point and sets its numbers in bold; `NA` for rows without a
#'   test, banded instead) and, optionally, `p`.
#' @param axis,header,ci_header,p_header The x-axis title and the headers of
#'   the number columns.
#' @param reference The value of no difference, or `NULL`.
#' @param log_scale Whether the axis is logarithmic.
#' @param colours Named colours, one per key; the unnamed-string key is drawn
#'   as a square.
#' @param ends `NULL`, or what lies left and right of `reference`.
#' @return A ggplot object without titles.
#' @noRd
.gg_forest <- function(rows, axis, header, ci_header, p_header, reference = NULL,
                       log_scale = FALSE, colours, ends = NULL) {
  stopifnot("`rows` must have at least one row" = nrow(rows) > 0L)
  ## One line per row, and one per heading above its block.
  starts <- !is.na(rows$heading) & c(TRUE, rows$heading[-1L] != rows$heading[-nrow(rows)])
  line <- seq_len(nrow(rows)) + cumsum(starts)
  n_lines <- max(line)
  rows$position <- n_lines + 1 - line
  heads <- data.frame(label = rows$heading[starts], position = rows$position[starts] + 1)
  top <- n_lines + 0.5
  limits <- .gg_forest_limits(rows, reference, log_scale)
  breaks <- if (log_scale) grDevices::axisTicks(log10(limits), log = TRUE, nint = 5) else
    pretty(limits, 5)
  breaks <- breaks[breaks >= limits[1L] & breaks <= limits[2L]]
  ## The panel is linear in `at`, the logarithm for a ratio: grobs placed by
  ## annotation_custom() need a linear scale.
  forward <- if (log_scale) log else identity
  rows[c("at", "at_low", "at_high")] <- lapply(rows[c("estimate", "conf_low", "conf_high")],
                                               forward)

  ## The text columns, as characters, and their widths in inches.
  decimals <- .latents_column_decimals(rows$estimate)
  number <- function(values) {
    text <- formatC(values, format = "f", digits = decimals)
    sub("^-(0[.]?0*)$", "\\1", text)
  }
  estimate <- ifelse(is.finite(rows$estimate), number(rows$estimate), "")
  interval <- ifelse(is.na(rows$conf_low), "",
                     sprintf("[%s, %s]", number(rows$conf_low), number(rows$conf_high)))
  has_p <- "p" %in% names(rows)
  p <- if (has_p) .latents_format_p(rows[["p"]])
  ## Widths from the number of characters, so that no graphics device is
  ## opened to measure them; 10-point text, letters wider than digits.
  letters_wide <- function(text) 0.083 * max(nchar(text, type = "width"), 0L)
  digits_wide <- function(text) 0.077 * max(nchar(text, type = "width"), 0L)
  indent <- if (nrow(heads) > 0L) 0.18 else 0.06
  left <- min(max(indent + letters_wide(rows$label), letters_wide(heads$label), 0.8), 3.2) + 0.15
  at_estimate <- 0.2 + digits_wide(c(estimate, header))
  at_interval <- at_estimate + 0.15 + digits_wide(c(interval, ci_header)) / 2
  right <- at_interval + digits_wide(c(interval, ci_header)) / 2 + 0.08
  at_p <- if (has_p) right + 0.12 + digits_wide(c(p, p_header))
  right <- if (has_p) at_p + 0.06 else right

  ## Text and rules in the plot's own coordinates: inches from the panel's
  ## left or right edge across, the rows' positions up.
  up <- function(position) grid::unit((position - 0.5) / (n_lines + 1), "npc")
  from_left <- function(inches) grid::unit(-left + inches, "inches")
  from_right <- function(inches) grid::unit(1, "npc") + grid::unit(inches, "inches")
  layer <- function(grob) ggplot2::annotation_custom(grob)
  text <- function(label, x, position, hjust = 0, face = "plain", colour = "grey15", size = 10) {
    layer(grid::textGrob(label, x = x, y = up(position), hjust = hjust,
                         gp = grid::gpar(fontsize = size, fontface = face, col = colour)))
  }
  rule <- function(position, width) {
    layer(grid::segmentsGrob(from_left(0), up(position), from_right(right), up(position),
                             gp = grid::gpar(col = "grey20", lwd = width, lineend = "butt")))
  }
  ## Rows with a test are shaded when highlighted; rows without one alternate.
  untested <- is.na(rows$highlight)
  marked <- !untested & rows$highlight
  shaded <- rows$position[marked | (untested & seq_len(nrow(rows)) %% 2L == 1L)]
  face <- ifelse(marked | untested, "bold", "plain")
  ink <- ifelse(marked | untested, "grey15", "grey45")
  band <- if (length(shaded) > 0L) layer(grid::rectGrob(
    x = from_left(0), y = up(shaded), hjust = 0, height = grid::unit(1 / (n_lines + 1), "npc"),
    width = grid::unit(1, "npc") + grid::unit(left + right, "inches"),
    gp = grid::gpar(fill = if (any(marked)) "#FFF3D1" else "grey96", col = NA)))

  rows$key <- factor(rows$key, levels = unique(names(colours)))
  ## A square for the single key of unnamed classes (""). The shapes take a
  ## fill: the class's colour, or white for a tested row not highlighted.
  shapes <- stats::setNames(c(rep_len(.gg_shapes, length(colours) - 1L), 22L), names(colours))
  rows$fill <- ifelse(marked | untested, unname(colours)[as.integer(rows$key)], "white")
  x_scale <- ggplot2::scale_x_continuous(
    breaks = forward(breaks), expand = c(0, 0),
    labels = format(breaks, drop0trailing = log_scale, trim = TRUE, scientific = FALSE))
  drawn <- rows[is.finite(rows$estimate), , drop = FALSE]
  spans <- rows[is.finite(rows$conf_low) & is.finite(rows$conf_high), , drop = FALSE]
  lines_up <- function(at, colour, width) {
    ggplot2::annotate("segment", x = at, xend = at, y = 0.5, yend = top, colour = colour,
                      linewidth = width)
  }
  ggplot2::ggplot(drawn, ggplot2::aes(at, position, colour = key, shape = key)) +
    band +
    lines_up(forward(breaks), "grey87", 0.3) +
    (if (!is.null(reference)) lines_up(forward(reference), "grey35", 0.5)) +
    ggplot2::geom_segment(data = spans, linewidth = 1, na.rm = TRUE,
                          ggplot2::aes(x = at_low, xend = at_high, yend = position)) +
    ggplot2::geom_point(ggplot2::aes(fill = fill), size = 2.8, stroke = 0.9) +
    ggplot2::scale_fill_identity() +
    text(rows$label, from_left(indent), rows$position, colour = ink) +
    (if (nrow(heads) > 0L) text(heads$label, from_left(0.06), heads$position, face = "bold")) +
    text(c(estimate, header), from_right(at_estimate), c(rows$position, n_lines + 1), 1,
         c(face, "bold"), c(ink, "grey15")) +
    text(interval, from_right(at_interval), rows$position, 0.5, colour = ink) +
    text(ci_header, from_right(at_interval), n_lines + 1, 0.5, "bold") +
    (if (has_p) list(text(p, from_right(at_p), rows$position, 1, face, ink),
                     text(p_header, from_right(at_p), n_lines + 1, 1, "bold"))) +
    (if (!is.null(ends)) text(ends, grid::unit(c(0, 1), "npc"), n_lines + 1, c(0, 1), "italic",
                              "grey45", 8.5)) +
    rule(n_lines + 1.5, 2) + rule(top, 1) + rule(0.5, 2) +
    x_scale +
    ggplot2::scale_y_continuous(limits = c(0.5, n_lines + 1.5), expand = c(0, 0)) +
    ggplot2::scale_colour_manual(values = colours, drop = FALSE) +
    ggplot2::scale_shape_manual(values = shapes, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = forward(limits), clip = "off") +
    ggplot2::labs(x = axis, y = NULL) +
    .gg_theme() + .gg_forest_theme(left, right)
}

#' The x-limits of a forest plot: every interval and the reference, which keeps
#' a quarter of the axis on either side when the axis is a ratio's
#' @noRd
.gg_forest_limits <- function(rows, reference, log_scale) {
  forward <- if (log_scale) log else identity
  values <- forward(c(rows$estimate, rows$conf_low, rows$conf_high, reference))
  span <- range(values[is.finite(values)])
  if (diff(span) <= 0) span <- span + c(-0.5, 0.5) * max(abs(span[1L]), 1)
  span <- span + c(-0.04, 0.04) * diff(span)
  if (log_scale) {
    at <- forward(reference)
    span <- range(span, at - diff(span) / 4, at + diff(span) / 4)
    return(exp(span))
  }
  span
}

#' The house theme with room in inches for the columns beside the panel
#'
#' The titles start at the table's left edge, not the panel's.
#' @param left,right Inches left and right of the panel.
#' @noRd
.gg_forest_theme <- function(left, right) {
  shift <- -72.27 * left
  el <- ggplot2::element_text
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_line(colour = "grey35", linewidth = 0.35),
    plot.title = el(margin = ggplot2::margin(b = 3, l = shift)),
    plot.subtitle = el(margin = ggplot2::margin(b = 10, l = shift)),
    plot.caption = el(margin = ggplot2::margin(t = 8, l = shift), lineheight = 1.15),
    plot.margin = ggplot2::margin(12, 72.27 * right + 12, 10, 72.27 * left + 12))
}
