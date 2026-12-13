# The drawing engine behind every plot() method of the fitted families.
#
# Each view returns a ggplot object. Views read the same internal helpers the
# tables use -- .multilpa_standardization(), .multilpa_mean_error_matrix(),
# .multilpa_plot_observations(), the fit's own posteriors and effective counts
# -- so a picture can never disagree with the numbers a user prints.
# Shared rules, applied by every view:
#   * one profile share: the posterior (effective) proportion;
#   * one display order: largest profile first, profile number breaking ties;
#   * one colour and one shape per profile, in that order (Okabe-Ito);
#   * direct labels where a legend would make the reader match colours.

utils::globalVariables(c(
  "x", "y", "ymin", "ymax", "xmin", "xmax", "xend", "yend", "lower", "upper",
  "mean", "value", "label", "profile_label", "indicator", "fill_value",
  "text_colour", "position", "group", "height", "criterion", "series",
  "n_profiles", "assigned_label", "posterior_label", "average_posterior",
  "q1", "q3", "median", "count", "bar_label", "case", "certainty", "panel",
  "uncertainty", "xvar", "yvar", "cases", "share", "fill", "y0", "row_label",
  "column_label", "class_label", "time_position", "cell_text", "column",
  "probability", "failed_y", "title", "block", "category_label",
  "classes_label", "run"))

.gg_okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00",
                   "#CC79A7", "#999999", "#000000", "#F0E442")
# The palette's grey marks a category that is not a class (noise, a block
# shared by every class); classes then cycle through the other colours.
.gg_reserved_grey <- "#999999"
# The fill of an occasion that observes nothing on a dense sequence grid.
.gg_empty_fill <- "#EBEBEB"
.gg_class_palette <- setdiff(.gg_okabe_ito, .gg_reserved_grey)
# Group classes have a palette of their own, so a group class is never drawn
# in the colour of a profile: Tol's "muted" scheme (colour-blind safe), its
# darker and earthier colours first, which are the furthest from Okabe-Ito.
.gg_group_palette <- c("#332288", "#882255", "#999933", "#DDCC77", "#117733",
                       "#CC6677", "#AA4499", "#44AA99", "#88CCEE")
.gg_shapes <- c(21L, 22L, 24L, 23L, 25L)

#' Stop unless ggplot2 is installed
#' @noRd
.gg_require <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(errorCondition(
      "Plots need the ggplot2 package: install.packages(\"ggplot2\").",
      class = "latents_missing_package", call = NULL))
  }
  invisible(TRUE)
}

#' Draw a plot while preserving the side effect of a former base method
#' @param plot A ggplot object.
#' @return The same plot, invisibly, so an interactive call draws it once.
#' @noRd
.gg_draw_on_call <- function(plot) {
  print(plot)
  invisible(plot)
}

#' Whether plots can be drawn, telling the caller once when they cannot
#'
#' diagnostics() and report() draw by default; without ggplot2 they still
#' print everything else and say why nothing was drawn.
#' @noRd
.gg_available <- function() {
  if (requireNamespace("ggplot2", quietly = TRUE)) return(TRUE)
  .multilpa_notice(
    "Plots need the ggplot2 package; install it, or pass `plots = FALSE`.",
    class = "latents_missing_package")
  FALSE
}

#' The house theme: white field, horizontal guides only, left-aligned titles
#' @noRd
.gg_theme <- function(base_size = 11) {
  el <- ggplot2::element_text
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = el(face = "bold", size = ggplot2::rel(1.15),
                      margin = ggplot2::margin(b = 3)),
      plot.subtitle = el(colour = "grey35", size = ggplot2::rel(0.88),
                         margin = ggplot2::margin(b = 10)),
      plot.caption = el(colour = "grey45", size = ggplot2::rel(0.78),
                        hjust = 0, margin = ggplot2::margin(t = 8)),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90",
                                                 linewidth = 0.35),
      axis.title = el(colour = "grey30", size = ggplot2::rel(0.88)),
      axis.text = el(colour = "grey25"),
      strip.text = el(face = "bold", hjust = 0, size = ggplot2::rel(0.95),
                      margin = ggplot2::margin(b = 4)),
      legend.position = "none",
      plot.margin = ggplot2::margin(12, 16, 10, 12)
    )
}

#' Legend across the top, left-aligned, without a title
#' @noRd
.gg_top_legend <- function() {
  ggplot2::theme(legend.position = "top", legend.justification = "left",
                 legend.title = ggplot2::element_blank(),
                 legend.margin = ggplot2::margin(0, 0, 0, 0),
                 legend.key.size = ggplot2::unit(0.9, "lines"))
}

#' A percentage for a label, never rounded down to a misleading zero
#' @noRd
.gg_percent <- function(proportion) {
  percent <- 100 * proportion
  ifelse(percent < 1, "<1%", sprintf("%.0f%%", percent))
}

#' One row per profile, indexed by profile number: share, display rank,
#' label, colour and shape
#'
#' The share is the profile's effective count over all effective counts, as
#' every table reports it. A noise component's mass stays in the denominator,
#' so the shares of the real profiles are what they are in the fit.
#' @noRd
.gg_profile_key <- function(x) {
  n_profiles <- x$n_profiles
  counts <- x$effective_profile_counts
  total <- sum(counts) + if (isTRUE(x$noise))
    sum(x$noise_posteriors[.multilpa_informative_rows(x)]) else 0
  share <- (counts / total)[seq_len(n_profiles)]
  # Shares equal up to rounding (3 and 3 + 4e-16 effective members) are a
  # tie, broken by profile number, so colours, shapes and the order of rows
  # and blocks do not hinge on the last bit of a sum.
  ordering <- order(-round(share, 12), seq_len(n_profiles))
  rank <- integer(n_profiles)
  rank[ordering] <- seq_len(n_profiles)
  label <- sprintf("%s (%s)",
                   .latents_names(x, "profiles", sprintf("Profile %d", seq_len(n_profiles))),
                   .gg_percent(share))
  data.frame(
    profile = seq_len(n_profiles),
    rank = rank,
    share = share,
    count = counts[seq_len(n_profiles)],
    label = factor(label, levels = label[ordering]),
    # With a noise component, the palette's grey is kept for noise alone.
    # A colour given with label_profiles() stays with its profile; without
    # one, colours follow the size rank.
    colour = .latents_colours(x, "profiles", rep_len(
      if (isTRUE(x$noise)) .gg_class_palette else .gg_okabe_ito, n_profiles)[rank]),
    shape = rep_len(.gg_shapes, n_profiles)[rank],
    stringsAsFactors = FALSE
  )
}

#' Manual profile scales for the aesthetics a view maps
#' @noRd
.gg_scales <- function(key, aesthetics = c("colour", "fill", "shape"),
                       legend = FALSE) {
  levels <- levels(key$label)
  at <- match(levels, as.character(key$label))
  colours <- stats::setNames(key$colour[at], levels)
  shapes <- stats::setNames(key$shape[at], levels)
  # A top legend of more than four keys wraps into rows of four rather than
  # running off the right edge; one guide object for every aesthetic keeps
  # them merged into a single legend.
  guide <- if (!isTRUE(legend)) "none" else if (length(levels) > 4L)
    ggplot2::guide_legend(nrow = ceiling(length(levels) / 4), byrow = TRUE) else "legend"
  scales <- list(
    colour = ggplot2::scale_colour_manual(values = colours, guide = guide),
    fill = ggplot2::scale_fill_manual(values = colours, guide = guide),
    shape = ggplot2::scale_shape_manual(values = shapes, guide = guide)
  )
  scales[aesthetics]
}

#' A subtitle line for views that draw cases of a fit with direct effects
#' @param x A fitted model.
#' @return `""` without direct effects; otherwise a line naming them.
#' @noRd
.gg_adjusted_note <- function(x) {
  effects <- x$extra_data$direct$effects
  if (is.null(effects)) return("")
  sprintf("\nCases at a covariate value of zero: direct effects %s removed",
          paste(.latents_direct_terms(effects), collapse = ", "))
}

#' Title and subtitle: the caller's when given, the view's default otherwise
#' @noRd
.gg_titles <- function(main, subtitle, default_main, default_subtitle,
                       caption = NULL) {
  ggplot2::labs(title = main %||% default_main,
                subtitle = subtitle %||% default_subtitle,
                caption = caption)
}

#' Push labels apart so no two are closer than `gap`, keeping their order
#'
#' Subtracting `gap * rank` turns "at least `gap` apart" into "non-decreasing",
#' which a cumulative maximum enforces; adding it back and re-centring on the
#' original mean keeps the block where the data are.
#' @noRd
.gg_spread <- function(y, gap) {
  if (length(y) < 2L) return(y)
  ordering <- order(y)
  steps <- gap * (seq_along(y) - 1)
  spread <- cummax(y[ordering] - steps) + steps
  spread <- spread - mean(spread) + mean(y)
  out <- numeric(length(y))
  out[ordering] <- spread
  out
}

#' Ink for text on a fill: dark on light fills, white on dark ones
#' @noRd
.gg_ink <- function(fills) {
  if (length(fills) == 0L) return(character())
  rgb <- grDevices::col2rgb(fills)
  luminance <- 0.299 * rgb[1L, ] + 0.587 * rgb[2L, ] + 0.114 * rgb[3L, ]
  ifelse(luminance > 150, "grey10", "white")
}

#' The white-to-blue ramp for a probability, as a colour string
#' @noRd
.gg_probability_fill <- function(values) {
  ramp <- grDevices::colorRamp(c("#FFFFFF", "#0072B2"))
  inside <- pmin(pmax(values, 0), 1)
  inside[is.na(inside)] <- 0
  grDevices::rgb(ramp(inside), maxColorValue = 255)
}

#' A shared probability fill scale from 0 to 1, with its key
#' @noRd
.gg_probability_scale <- function(name) {
  ggplot2::scale_fill_gradient(
    low = "#FFFFFF", high = "#0072B2", limits = c(0, 1), name = name,
    na.value = "#FFFFFF",
    guide = ggplot2::guide_colourbar(barheight = ggplot2::unit(7, "lines"),
                                     barwidth = ggplot2::unit(0.7, "lines")))
}

#' Theme adjustments shared by the tile views
#' @noRd
.gg_tile_theme <- function() {
  ggplot2::theme(panel.grid = ggplot2::element_blank(),
                 legend.position = "right",
                 legend.title = ggplot2::element_text(size = ggplot2::rel(0.8),
                                                      colour = "grey30"),
                 axis.text.y = ggplot2::element_text(hjust = 1))
}

#' "2 group classes" when there are several, nothing when there is one
#' @noRd
.gg_group_class_text <- function(x) {
  if (isTRUE(x$n_group_classes > 1L)) {
    sprintf(", %d group classes", x$n_group_classes)
  } else ""
}

# -- measurement --------------------------------------------------------------

#' Profile means (and 95% intervals) in long form, on the requested scale
#'
#' @param errors A profiles-by-indicators matrix of standard errors, a string
#'   saying why there are none, or `NULL` when intervals were not asked for.
#' @return A list: `frame` (one row per profile and indicator), `vars`,
#'   `note` (the subtitle fragment about intervals) and `has_errors`.
#' @noRd
.gg_mean_frame <- function(x, key, scale, errors) {
  vars <- .multilpa_continuous_names(x)
  if (length(vars) == 0L) {
    stop(errorCondition(
      paste("This model has no continuous indicators; draw its category",
            "probabilities with plot_responses(), or read them with",
            "get_results(fit, \"responses\"), \"ordinal\", \"count_means\" or",
            "\"censored\"."),
      class = "latents_no_continuous", call = NULL))
  }
  reason <- if (is.character(errors)) errors else NULL
  if (is.character(errors)) errors <- NULL
  means <- x$means
  if (identical(scale, "standardized")) {
    basis <- .multilpa_standardization(x, vars)
    means <- sweep(sweep(means, 2L, basis$centre, "-"), 2L, basis$spread, "/")
    if (!is.null(errors)) errors <- sweep(errors, 2L, basis$spread, "/")
  }
  n_profiles <- x$n_profiles
  cells <- expand.grid(position = seq_along(vars), profile = seq_len(n_profiles))
  z <- stats::qnorm(0.975)
  frame <- data.frame(
    profile = cells$profile,
    position = cells$position,
    indicator = factor(vars[cells$position], levels = vars),
    mean = means[cbind(cells$profile, cells$position)])
  spread <- if (is.null(errors)) NA_real_ else
    errors[cbind(cells$profile, cells$position)]
  frame$lower <- frame$mean - z * spread
  frame$upper <- frame$mean + z * spread
  frame$profile_label <- key$label[frame$profile]
  frame$rank <- key$rank[frame$profile]
  note <- if (!is.null(errors) && any(is.finite(spread))) {
    "; whiskers are 95% intervals"
  } else if (!is.null(reason)) paste0("; ", reason) else ""
  list(frame = frame, vars = vars, note = note,
       has_errors = !is.null(errors) && any(is.finite(spread)))
}

#' Lines across indicators with direct labels at the right edge
#'
#' Shared by the profile means and the categorical response curves: both are
#' one series per profile across indicators, optionally with intervals.
#' @noRd
.gg_series_plot <- function(frame, key, labels_on, has_errors, y_label,
                            x_labels, ylim = NULL, reference = NULL) {
  n_x <- length(x_labels)
  k <- nrow(key)
  width <- if (has_errors) min(0.3, 0.08 * k) else 0
  frame$x <- frame$position +
    (frame$rank - (k + 1) / 2) * width / max(k - 1, 1)
  # Labels are kept apart on the axis as drawn: a fixed `ylim` (0 to 1 for
  # probabilities) is wider than the data, and a gap read off the data alone
  # let labels of lines ending close together overlap.
  span <- range(c(frame$mean, frame$lower, frame$upper, ylim), na.rm = TRUE)
  last <- frame[frame$position == n_x, , drop = FALSE]
  # A frame with a `panel` column is drawn one panel per level by its caller
  # (`facet_wrap(~panel)`): the labels are kept apart within each panel.
  spread <- function(values) .gg_spread(values, gap = 0.075 * max(diff(span), 1e-8))
  last$y <- if (is.null(last$panel)) spread(last$mean) else
    stats::ave(last$mean, last$panel, FUN = spread)
  last$x <- n_x + 0.2 + width / 2
  plot <- ggplot2::ggplot(frame, ggplot2::aes(x, mean, colour = profile_label,
                                              group = profile_label))
  if (!is.null(reference)) {
    plot <- plot + ggplot2::geom_hline(yintercept = reference,
                                       colour = "grey55", linewidth = 0.4,
                                       linetype = "22")
  }
  if (has_errors) {
    plot <- plot + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper), width = 0.06,
      linewidth = 0.45, na.rm = TRUE)
  }
  plot <- plot +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(shape = profile_label,
                                     fill = profile_label),
                        size = 2.6, colour = "white", stroke = 0.6)
  if (isTRUE(labels_on)) {
    plot <- plot + ggplot2::geom_text(
      data = last, ggplot2::aes(x = x, y = y, label = profile_label),
      hjust = 0, size = 3.5, fontface = "bold")
  }
  # The profile labels are drawn past the last indicator, outside the panel
  # (clip = "off"), so the right margin is sized to the longest label rather
  # than reserving axis units, which shrink as indicators are added.
  label_margin <- if (isTRUE(labels_on)) {
    5.5 + 7 * max(nchar(as.character(last$profile_label)))
  } else 5.5
  # Indicator names that cannot sit side by side are turned, so they never
  # run together.
  crowded <- n_x * max(nchar(x_labels)) > 70
  plot +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n_x), labels = x_labels,
      limits = c(0.7, n_x + 0.3 + width / 2),
      expand = ggplot2::expansion(0)) +
    .gg_scales(key, legend = !isTRUE(labels_on)) +
    ggplot2::coord_cartesian(ylim = ylim, clip = "off") +
    ggplot2::labs(x = NULL, y = y_label) +
    .gg_theme() +
    ggplot2::theme(plot.margin = ggplot2::margin(5.5, label_margin, 5.5, 5.5),
                   axis.text.x = if (crowded) {
                     ggplot2::element_text(angle = 35, hjust = 1, vjust = 1)
                   } else ggplot2::element_text()) +
    (if (!isTRUE(labels_on)) .gg_top_legend())
}

#' Numeric category scores for a categorical profile plot
#' @noRd
.gg_category_scores <- function(blocks) {
  stopifnot(is.list(blocks))
  lapply(names(blocks), function(indicator) {
    scores <- .gg_label_scores(blocks[[indicator]])
    if (is.null(scores)) {
      stop(errorCondition(sprintf(
        paste("Categorical profile summaries need distinct finite numeric category",
              "labels; `%s` does not have them. Draw its category probabilities",
              "with plot_responses(), or read them with get_results(fit,",
              "\"responses\") or get_results(fit, \"ordinal\")."),
        indicator), class = "latents_bad_argument", call = NULL))
    }
    scores
  })
}

#' One categorical block's labels as scores, or `NULL` when they are not
#' @param block A profiles-by-categories probability matrix.
#' @return The numeric labels when they are distinct and finite; else `NULL`.
#' @noRd
.gg_label_scores <- function(block) {
  # A label such as "yes" is not a number; that is the answer sought here,
  # not an anomaly, so the coercion warning is muffled and the NA tested.
  scores <- withCallingHandlers(as.numeric(colnames(block)), warning = function(w) {
    invokeRestart("muffleWarning")
  })
  if (length(scores) != ncol(block) || any(!is.finite(scores)) ||
      anyDuplicated(scores)) {
    return(NULL)
  }
  scores
}

#' Do every categorical block's labels score as numbers?
#' @param blocks The fit's `response_probabilities`.
#' @return A single logical.
#' @noRd
.gg_scorable_categories <- function(blocks) {
  all(vapply(blocks, function(block) !is.null(.gg_label_scores(block)), logical(1)))
}

#' Summarize the fitted categorical distributions on their score scale
#' @noRd
.gg_categorical_summary_frame <- function(x, key, statistic) {
  stopifnot(statistic %in% c("mean", "median", "mode"))
  blocks <- .gg_response_blocks(x)
  scores <- .gg_category_scores(blocks)
  values <- lapply(seq_along(blocks), function(index) {
    ordered <- order(scores[[index]])
    score <- scores[[index]][ordered]
    probability <- blocks[[index]][, ordered, drop = FALSE]
    if (statistic == "mean") return(drop(probability %*% score))
    apply(probability, 1L, function(p) {
      if (statistic == "median") score[which(cumsum(p) >= 0.5)[1L]] else
        score[which.max(p)]
    })
  })
  vars <- names(blocks)
  cells <- expand.grid(profile = seq_len(x$n_profiles), position = seq_along(vars))
  frame <- data.frame(
    profile = cells$profile, position = cells$position,
    indicator = factor(vars[cells$position], levels = vars),
    mean = unlist(values, use.names = FALSE), lower = NA_real_, upper = NA_real_)
  frame$profile_label <- key$label[frame$profile]
  frame$rank <- key$rank[frame$profile]
  list(frame = frame, vars = vars, range = range(unlist(scores)))
}

#' @noRd
.gg_view_profiles <- function(x, scale, labels, errors, main, subtitle,
                              statistic = "mean", intervals = TRUE) {
  key <- .gg_profile_key(x)
  if (length(.multilpa_continuous_names(x)) == 0L &&
      length(.gg_response_blocks(x)) > 0L) {
    if (scale != "raw") {
      stop(errorCondition(
        "Categorical profile summaries require `scale = \"raw\"`.",
        class = "latents_bad_argument", call = NULL))
    }
    summaries <- .gg_categorical_summary_frame(x, key, statistic)
    kind <- .gg_indicator_kind(x)
    return(.gg_series_plot(
      summaries$frame, key, labels, FALSE,
      y_label = paste("Estimated", statistic, "(category score)"),
      x_labels = summaries$vars, ylim = summaries$range) +
      .gg_titles(main, subtitle, sprintf("Profile %ss across %d %s indicator%s",
                                        statistic, length(summaries$vars), kind,
                                        if (length(summaries$vars) == 1L) "" else "s"),
        sprintf("%d profiles%s; original category scale%s", x$n_profiles,
                .gg_group_class_text(x),
                if (intervals) sprintf("; intervals unavailable for %s summaries", kind) else ""),
        caption = .gg_undrawn_caption(x, summaries$vars)))
  }
  means <- .gg_mean_frame(x, key, scale, errors)
  standardized <- identical(scale, "standardized")
  .gg_series_plot(means$frame, key, labels, means$has_errors,
                  y_label = paste(if (standardized) "Standardized" else "Estimated",
                                  statistic),
                  x_labels = means$vars,
                  reference = if (standardized) 0) +
    .gg_titles(main, subtitle,
               sprintf("Profile %ss across %d indicator%s",
                       statistic, length(means$vars),
                       if (length(means$vars) == 1L) "" else "s"),
               sprintf("%d profiles%s; %s scale%s", x$n_profiles,
                       .gg_group_class_text(x),
                       if (standardized) "standardized" else "input",
                       means$note),
               caption = .gg_undrawn_caption(x, means$vars))
}

#' @noRd
.gg_view_bars <- function(x, scale, errors, main, subtitle) {
  key <- .gg_profile_key(x)
  means <- .gg_mean_frame(x, key, scale, errors)
  dodge <- ggplot2::position_dodge(width = 0.82)
  plot <- ggplot2::ggplot(means$frame,
                          ggplot2::aes(indicator, mean, fill = profile_label)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
    ggplot2::geom_col(position = dodge, width = 0.78)
  if (means$has_errors) {
    plot <- plot + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper, group = profile_label),
      position = dodge, width = 0.22, linewidth = 0.4, colour = "grey20",
      na.rm = TRUE)
  }
  # Each bar ends in its profile's marker, the shape the other profile views
  # use, so the profiles are told apart without the fill colour alone.
  plot <- plot + ggplot2::geom_point(
    ggplot2::aes(shape = profile_label, group = profile_label),
    position = dodge, size = 2.4, colour = "grey15", stroke = 0.5)
  plot +
    .gg_scales(key, c("fill", "shape"), legend = TRUE) +
    .gg_titles(main, subtitle, "Profile means",
               sprintf("%d profiles; %s scale; bars start at zero%s",
                       x$n_profiles,
                       if (identical(scale, "standardized")) "standardized" else
                         "input", means$note),
               caption = .gg_undrawn_caption(x, means$vars)) +
    ggplot2::labs(x = NULL, y = if (identical(scale, "standardized"))
      "Standardized mean" else "Estimated mean") +
    .gg_theme() +
    .gg_top_legend()
}

#' Profile means in observed standard deviations, with a colour key
#'
#' The observed centre and spread of each indicator come from
#' .multilpa_standardization(), the same map as
#' `as.data.frame(scale = "standardized")`, so the tiles and the table agree.
#' @noRd
.gg_view_heatmap <- function(x, main, subtitle) {
  if (length(.multilpa_continuous_names(x)) == 0L) {
    return(.gg_view_response_heatmap(x, main, subtitle))
  }
  key <- .gg_profile_key(x)
  means <- .gg_mean_frame(x, key, "standardized", NULL)$frame
  limit <- max(abs(means$mean), 1e-8)
  means$text_colour <- ifelse(abs(means$mean) > 0.55 * limit, "white",
                              "grey15")
  means$profile_label <- factor(means$profile_label,
                                levels = rev(levels(key$label)))
  # With sampling weights the reference moments are weighted; say so.
  moments <- if (.latents_is_weighted(x)) "weighted" else "observed"
  ggplot2::ggplot(means, ggplot2::aes(indicator, profile_label, fill = mean)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", mean),
                                    colour = text_colour), size = 3.4) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient2(
      low = "#D33F6A", mid = "white", high = "#4A6FE3", midpoint = 0,
      limits = c(-limit, limit), name = sprintf("SDs from\n%s mean", moments),
      guide = ggplot2::guide_colourbar(barheight = ggplot2::unit(7, "lines"),
                                       barwidth = ggplot2::unit(0.7, "lines"))) +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle, "Profile means in standard deviations",
               sprintf(paste("Each profile mean minus the indicator's %s mean,",
                             "in %s standard deviations"), moments, moments),
               caption = .gg_undrawn_caption(
                 x, .multilpa_continuous_names(x))) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    .gg_tile_theme()
}

#' Every response probability as tiles, one block per indicator
#' @noRd
.gg_view_response_heatmap <- function(x, main, subtitle) {
  blocks <- .gg_response_blocks(x)
  if (is.null(blocks) || length(blocks) == 0L) {
    stop(errorCondition("This model has no indicators to draw.",
                        class = "latents_nothing_to_plot", call = NULL))
  }
  key <- .gg_profile_key(x)
  binary <- all(vapply(blocks, ncol, integer(1)) == 2L)
  # A binary indicator shows its last category, since the other is its
  # complement; a polytomous one shows every category, so a profile's whole
  # response distribution reads across its row.
  cells <- do.call(rbind, lapply(names(blocks), \(indicator) {
    block <- blocks[[indicator]]
    kept <- if (ncol(block) == 2L) ncol(block) else seq_len(ncol(block))
    do.call(rbind, lapply(kept, \(index) {
      data.frame(indicator = indicator, category_label = colnames(block)[index],
                 profile = seq_len(nrow(block)),
                 probability = block[, index], stringsAsFactors = FALSE)
    }))
  }))
  cells$indicator <- factor(cells$indicator, levels = names(blocks))
  cells$profile_label <- factor(as.character(key$label[cells$profile]),
                                levels = rev(levels(key$label)))
  cells$text_colour <- .gg_ink(.gg_probability_fill(cells$probability))
  shown <- if (binary) sprintf(" (category %s shown)",
                               paste(unique(cells$category_label),
                                     collapse = "/")) else ""
  if (!binary) {
    return(.gg_view_polytomous_heatmap(cells, key, shown = "", main, subtitle,
                                       caption = .gg_undrawn_caption(
                                         x, names(blocks))))
  }
  cells$column_label <- cells$indicator
  plot <- ggplot2::ggplot(cells, ggplot2::aes(column_label, profile_label,
                                              fill = probability)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 3.1) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle, "Response probabilities",
               sprintf("Probability of each response in each profile%s",
                       shown),
               caption = .gg_undrawn_caption(x, names(blocks))) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    .gg_tile_theme()
  plot + ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

#' Polytomous response probabilities: one panel per profile
#'
#' Indicators run down the rows and categories across, so a row is that
#' profile's response distribution on one indicator. Indicator names sit
#' horizontally and each panel has only as many columns as categories, which
#' keeps the numbers legible however many indicators there are; a block of
#' columns per indicator ran to indicators x categories columns and overlapped.
#' @param cells One row per indicator, category and profile.
#' @param key The profile key from .gg_profile_key().
#' @noRd
.gg_view_polytomous_heatmap <- function(cells, key, shown, main, subtitle,
                                        caption) {
  cells$indicator <- factor(cells$indicator,
                            levels = rev(levels(cells$indicator)))
  cells$category_label <- factor(cells$category_label,
                                 levels = unique(cells$category_label))
  cells$profile_label <- factor(as.character(cells$profile_label),
                                levels = levels(key$label))
  n_profiles <- nlevels(cells$profile_label)
  ggplot2::ggplot(cells, ggplot2::aes(category_label, indicator,
                                      fill = probability)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 2.9) +
    ggplot2::facet_wrap(ggplot2::vars(profile_label),
                        ncol = min(n_profiles, 3L)) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle, "Response probabilities",
               sprintf(paste("Probability of each response category (columns)",
                             "on each indicator (rows), by profile%s"), shown),
               caption = caption) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    .gg_tile_theme() +
    ggplot2::theme(panel.spacing = ggplot2::unit(1, "lines"),
                   strip.text = ggplot2::element_text(face = "bold",
                                                      hjust = 0.5))
}

#' Each indicator's distribution per profile: density, quartiles, cases
#' @noRd
.gg_view_raincloud <- function(x, scale, main, subtitle) {
  vars <- .multilpa_continuous_names(x)
  if (length(vars) == 0L) {
    stop(errorCondition(
      "This model has no continuous indicators; plot `what = \"heatmap\"` instead.",
      class = "latents_no_continuous", call = NULL))
  }
  key <- .gg_profile_key(x)
  observed <- .multilpa_plot_observations(x, vars)
  values <- observed$values
  if (identical(scale, "standardized")) {
    basis <- .multilpa_standardization(x, vars)
    values <- sweep(sweep(values, 2L, basis$centre, "-"), 2L, basis$spread,
                    "/")
  }
  k <- nrow(key)
  y0 <- (k + 1L - key$rank)
  pieces <- lapply(seq_along(vars), \(index) {
    by_profile <- lapply(seq_len(k), \(profile) {
      own <- values[observed$profile == profile, index]
      own <- own[is.finite(own)]
      if (length(own) == 0L) return(NULL)
      label <- as.character(key$label[profile])
      density <- if (length(unique(own)) > 1L) {
        d <- stats::density(own, n = 256L, cut = 3)
        data.frame(x = d$x, height = d$y, y0 = y0[profile],
                   profile_label = label, indicator = vars[index])
      }
      quartiles <- stats::quantile(own, c(0.25, 0.5, 0.75), names = FALSE)
      ordering <- rank(own, ties.method = "first")
      list(
        density = density,
        box = data.frame(q1 = quartiles[1L], median = quartiles[2L],
                         q3 = quartiles[3L], y0 = y0[profile],
                         profile_label = label, indicator = vars[index]),
        points = data.frame(
          x = own,
          y = y0[profile] - 0.2 + 0.07 * ((ordering * 0.618) %% 1 - 0.5),
          profile_label = label, indicator = vars[index]))
    })
    by_profile <- Filter(Negate(is.null), by_profile)
    density <- do.call(rbind, lapply(by_profile, `[[`, "density"))
    # One height scale per indicator, so the ridges within a panel compare.
    if (!is.null(density)) {
      density$height <- 0.62 * density$height / max(density$height)
    }
    list(density = density,
         box = do.call(rbind, lapply(by_profile, `[[`, "box")),
         points = do.call(rbind, lapply(by_profile, `[[`, "points")))
  })
  bind <- \(part) {
    out <- do.call(rbind, lapply(pieces, `[[`, part))
    if (is.null(out)) return(NULL)
    out$indicator <- factor(out$indicator, levels = vars)
    out$profile_label <- factor(out$profile_label, levels = levels(key$label))
    out
  }
  density <- bind("density")
  box <- bind("box")
  points <- bind("points")
  plot <- ggplot2::ggplot()
  if (!is.null(density)) {
    plot <- plot +
      ggplot2::geom_ribbon(data = density,
                           ggplot2::aes(x = x, ymin = y0, ymax = y0 + height,
                                        fill = profile_label,
                                        group = profile_label),
                           alpha = 0.55, colour = NA) +
      ggplot2::geom_line(data = density,
                         ggplot2::aes(x = x, y = y0 + height,
                                      colour = profile_label,
                                      group = profile_label),
                         linewidth = 0.45)
  }
  plot +
    ggplot2::geom_segment(data = box,
                          ggplot2::aes(x = q1, xend = q3, y = y0 - 0.07,
                                       yend = y0 - 0.07,
                                       colour = profile_label),
                          linewidth = 1.6) +
    ggplot2::geom_point(data = box, ggplot2::aes(x = median, y = y0 - 0.07),
                        shape = 21, fill = "white", colour = "grey15",
                        size = 1.6, stroke = 0.5) +
    ggplot2::geom_point(data = points,
                        ggplot2::aes(x = x, y = y, colour = profile_label),
                        size = 0.7, alpha = 0.55) +
    ggplot2::facet_wrap(ggplot2::vars(indicator), scales = "free_x") +
    ggplot2::scale_y_continuous(breaks = y0, labels = as.character(key$label),
                                expand = ggplot2::expansion(add = c(0.35, 0.1))) +
    .gg_scales(key, c("colour", "fill")) +
    .gg_titles(main, subtitle, "Indicator distributions by profile",
               paste0("Density, interquartile range with median, and each ",
                      "case, grouped by its most likely profile",
                      .gg_adjusted_note(x))) +
    ggplot2::labs(x = if (identical(scale, "standardized"))
      "Standardized value" else NULL, y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey92",
                                                              linewidth = 0.3),
                   panel.spacing = ggplot2::unit(1.2, "lines"))
}

#' The kind of the categorical and ordinal indicators, for titles
#' @param x A fitted model.
#' @return `"categorical"`, `"ordinal"` or `"categorical and ordinal"`.
#' @noRd
.gg_indicator_kind <- function(x) {
  kinds <- c(categorical = length(x$response_probabilities) > 0L,
             ordinal = !is.null(x$extra_data$ordinal))
  if (!any(kinds)) return("categorical")
  paste(names(kinds)[kinds], collapse = " and ")
}

#' Response probabilities of the categorical and ordinal indicators
#'
#' @param x A fitted model.
#' @return A named list with one profiles-by-categories matrix per indicator:
#'   the categorical indicators, then the ordinal ones, each in the order the
#'   fit was given. Empty when the fit has neither.
#' @noRd
.gg_response_blocks <- function(x) {
  categorical <- x$response_probabilities %||% list()
  extra <- x$extra_data
  if (is.null(extra$ordinal)) return(categorical)
  ordinal <- lapply(seq_len(ncol(extra$ordinal)), function(j) {
    probability <- exp(.latents_ordinal_log_probabilities(
      x$ordinal_intercepts[[j]], x$ordinal_locations[, j], extra))
    matrix(probability, nrow = x$n_profiles,
           dimnames = list(sprintf("profile_%d", seq_len(x$n_profiles)),
                           extra$ordinal_levels[[j]]))
  })
  names(ordinal) <- colnames(extra$ordinal)
  c(categorical, ordinal)
}

#' Categorical response probabilities, one line per profile
#' @noRd
.gg_view_responses <- function(x, category, labels, errors, main, subtitle) {
  blocks <- .gg_response_blocks(x)
  if (length(blocks) == 0L) {
    stop(errorCondition("This model has no categorical or ordinal indicators.",
                        class = "latents_no_categorical", call = NULL))
  }
  key <- .gg_profile_key(x)
  vars <- names(blocks)
  n_profiles <- x$n_profiles
  chosen <- vapply(blocks, \(block) {
    index <- if (identical(category, "last")) ncol(block) else
      if (identical(category, "first")) 1L else
        # A fractional index names no category; it is refused, not truncated.
        if (is.numeric(category)) {
          if (isTRUE(all.equal(category, round(category)))) {
            as.integer(round(category))
          } else NA_integer_
        } else match(as.character(category), colnames(block))
    if (is.na(index) || index < 1L || index > ncol(block)) {
      stop(errorCondition(sprintf(
        "`category` does not match a category of an indicator with categories %s.",
        paste(colnames(block), collapse = ", ")),
        class = "latents_unknown_category", call = NULL))
    }
    index
  }, integer(1))
  category_labels <- vapply(seq_along(blocks), \(index) {
    colnames(blocks[[index]])[chosen[[index]]]
  }, character(1))
  reason <- if (is.character(errors)) errors else NULL
  if (is.character(errors)) errors <- NULL
  cells <- expand.grid(position = seq_along(vars), profile = seq_len(n_profiles))
  frame <- data.frame(
    profile = cells$profile, position = cells$position,
    mean = vapply(seq_len(nrow(cells)), \(row) {
      blocks[[cells$position[row]]][cells$profile[row],
                                    chosen[[cells$position[row]]]]
    }, numeric(1)))
  # The whiskers are the inference table's own bounds, which a probability
  # takes on the logit scale, so the plot and parameter_inference() agree.
  bounds <- .gg_match_bounds(errors, "response", frame$profile,
    .latents_term(vars[frame$position], category_labels[frame$position]))
  frame$lower <- bounds$lower
  frame$upper <- bounds$upper
  frame$profile_label <- key$label[frame$profile]
  frame$rank <- key$rank[frame$profile]
  has_errors <- any(is.finite(frame$lower) & is.finite(frame$upper))
  held <- isTRUE(attr(errors, "held"))
  note <- if (has_errors) {
    if (held) "; whiskers: 95% intervals where estimable" else
      "; whiskers: 95% intervals"
  } else if (!is.null(reason)) paste0("; ", reason) else ""
  # The axis names each indicator with its category when they differ, so a
  # mixed set cannot be misread as one shared category.
  shared <- length(unique(category_labels)) == 1L
  axis_labels <- if (shared) vars else sprintf("%s=%s", vars, category_labels)
  .gg_series_plot(frame, key, labels, has_errors,
                  y_label = if (shared)
                    sprintf("P(response = %s)", category_labels[[1L]]) else
                      "Response probability",
                  x_labels = axis_labels, ylim = c(0, 1)) +
    .gg_titles(main, subtitle, "Response probabilities by profile",
               sprintf("%d profiles%s, %d %s indicator%s%s",
                       n_profiles, .gg_group_class_text(x), length(vars),
                       .gg_indicator_kind(x), if (length(vars) == 1L) "" else "s",
                       note))
}

#' The confidence bounds an inference table reports for the requested cells
#'
#' @param errors Measurement rows of [parameter_inference()], or `NULL`.
#' @param parameter Which kind of parameter to take.
#' @param profile Integer profile indices wanted, one per output row.
#' @param term Term labels wanted, one per output row.
#' @return A data frame with `lower` and `upper`, one row per requested cell,
#'   `NA` where the table reports no interval.
#' @noRd
.gg_match_bounds <- function(errors, parameter, profile, term) {
  stopifnot(length(profile) == length(term))
  if (is.null(errors)) {
    return(data.frame(lower = rep(NA_real_, length(profile)),
                      upper = rep(NA_real_, length(profile))))
  }
  wanted <- errors[errors$parameter == parameter, , drop = FALSE]
  at <- vapply(seq_along(profile), function(i) {
    found <- which(sub("^profile_", "", wanted$outcome) == as.character(profile[i]) &
                     wanted$term == term[i])
    if (length(found)) found[1L] else NA_integer_
  }, integer(1))
  data.frame(lower = wanted$conf_low[at], upper = wanted$conf_high[at])
}

#' A caption naming the indicators a view leaves out, and where they are
#'
#' The profile views draw continuous means (or categorical summaries); an
#' indicator of another kind is not on them, which the caption says rather
#' than letting the indicator count in the title pass for every indicator.
#' @param x A fitted model.
#' @param drawn The indicators the view draws.
#' @return A single string, or `NULL` when every indicator is drawn.
#' @noRd
.gg_undrawn_caption <- function(x, drawn) {
  stopifnot(is.character(drawn))
  kinds <- list(
    list(vars = x$categorical, text = "categorical %s (what = \"responses\")"),
    list(vars = x$ordinal, text = "ordinal %s (get_results(fit, \"ordinal\"))"),
    list(vars = x$count, text = "count %s (get_results(fit, \"count_means\"))"),
    list(vars = x$censored, text = "censored %s (get_results(fit, \"censored\"))"))
  parts <- vapply(kinds, \(kind) {
    missing_vars <- setdiff(as.character(kind$vars), drawn)
    if (length(missing_vars) == 0L) return(NA_character_)
    sprintf(kind$text, paste(missing_vars, collapse = ", "))
  }, character(1))
  parts <- parts[!is.na(parts)]
  if (length(parts) == 0L) return(NULL)
  sprintf("Not drawn: %s.", paste(parts, collapse = "; "))
}

# -- structure ----------------------------------------------------------------

#' Profile prevalence within each group class, one line per class
#' @noRd
.gg_view_probabilities <- function(x, labels, main, subtitle) {
  probabilities <- x$profile_probabilities
  if (is.null(probabilities)) {
    stop(errorCondition("This model has no profile prevalence to draw.",
                        class = "latents_nothing_to_plot", call = NULL))
  }
  key <- .gg_profile_key(x)
  n_classes <- nrow(probabilities)
  profile_order <- order(key$rank)
  cells <- expand.grid(position = seq_len(x$n_profiles),
                       class = seq_len(n_classes))
  frame <- data.frame(
    position = cells$position,
    mean = probabilities[cbind(cells$class, profile_order[cells$position])],
    class = cells$class)
  class_labels <- sprintf(
    "%s (%s)", .latents_names(x, "groups", sprintf("Group class %d", seq_len(n_classes))),
    .gg_percent(x$group_probabilities))
  frame$profile_label <- factor(class_labels[frame$class],
                                levels = class_labels)
  frame$rank <- frame$class
  class_key <- data.frame(
    label = factor(class_labels, levels = class_labels),
    colour = .latents_colours(x, "groups", rep_len(.gg_group_palette, n_classes)),
    shape = rep_len(.gg_shapes, n_classes), rank = seq_len(n_classes))
  frame$lower <- NA_real_
  frame$upper <- NA_real_
  .gg_series_plot(frame, class_key, labels, FALSE,
                  y_label = "Probability within group class",
                  x_labels = as.character(key$label[profile_order]),
                  ylim = c(0, 1)) +
    .gg_titles(main, subtitle, "Profile prevalence by group class",
               sprintf("%d group class%s over %d observed groups", n_classes,
                       if (n_classes == 1L) "" else "es", x$n_groups),
               # The Gaussian profiles' shares sum to one minus the noise
               # share, so the caption accounts for the rest.
               caption = if (isTRUE(x$noise)) sprintf(
                 "The noise component takes the remaining %s.",
                 .gg_percent(x$noise_probability)))
}

#' Each group's most frequent profile and the share of its sequence it holds
#'
#' @param codes Groups by positions matrix of assigned profiles (`NA` where
#'   nothing is assigned).
#' @param key The profile key from `.gg_profile_key()`.
#' @return A data.frame, one row per group: `rank` (the display rank of the
#'   most frequent profile; ties go to the more prevalent profile, `NA` for a
#'   group with nothing assigned) and `share` (its share of the assigned
#'   positions).
#' @noRd
.gg_sequence_dominant <- function(codes, key) {
  ranks <- matrix(key$rank[match(codes, key$profile)], nrow(codes))
  summary <- apply(ranks, 1L, function(row) {
    row <- row[!is.na(row)]
    if (length(row) == 0L) return(c(NA_real_, NA_real_))
    counts <- tabulate(row, nbins = nrow(key))
    c(which.max(counts), max(counts) / length(row))
  })
  data.frame(rank = summary[1L, ], share = summary[2L, ])
}

#' Each group's assigned profile at each position, blocked by group class
#' @noRd
.gg_view_sequences <- function(x, labels, cell_labels, main, subtitle) {
  layout <- .multilpa_sequences(x, format = "wide")
  key <- .gg_profile_key(x)
  # The cells sit on the grid of every occasion in the data, so an occasion
  # that no group answered keeps its column instead of shifting the later
  # ones left (the sequence table leaves such an occasion out).
  long <- .multilpa_sequences(x, format = "long")
  time_values <- sort(unique(x$time_values))
  all_codes <- matrix(NA_integer_, nrow(layout), length(time_values))
  all_codes[cbind(match(long$group, layout$group),
                  match(long$time, time_values))] <- long$profile
  if (isTRUE(x$noise)) {
    levels <- c(levels(key$label), "Noise")
    key$label <- as.character(key$label)
    key <- rbind(key, data.frame(profile = 0L, rank = nrow(key) + 1L,
                                 share = sum(x$noise_posteriors[.multilpa_informative_rows(x)]) /
                                   sum(.multilpa_informative_rows(x)),
                                 count = sum(x$noise_posteriors[.multilpa_informative_rows(x)]),
                                 label = "Noise",
                                 colour = .gg_reserved_grey, shape = 4L))
    key$label <- factor(key$label, levels = levels)
  }
  # Within a class, rows are sorted by the group's most frequent profile and
  # then by how much of its sequence that profile holds, so runs of one
  # colour sit together instead of in identifier order. Noise counts as a
  # state of its own here, so a group that is mostly noise is said to be.
  dominant <- .gg_sequence_dominant(all_codes, key)
  ordering <- order(layout$group_class, dominant$rank, -dominant$share,
                    layout$group)
  codes <- all_codes[ordering, , drop = FALSE]
  classes <- layout$group_class[ordering]
  dominant <- dominant[ordering, , drop = FALSE]
  # With one group class there are no class strips; the rows are blocked by
  # their most frequent profile instead.
  one_class <- length(unique(classes)) == 1L
  n_groups <- nrow(codes)
  # An occasion the data holds but that observes nothing is not classified
  # (its posterior is the prior), so it has no profile; it is drawn as a grey
  # "Nothing observed" cell with a dash, which also tells it from the grey
  # noise cells when both occur. An occasion absent from the data stays blank.
  unobserved <- !.multilpa_informative_rows(x)
  empty <- cbind(row = match(x$group_values[x$group_index[unobserved]],
                             layout$group[ordering]),
                 column = match(x$time_values[unobserved], time_values))
  empty <- empty[stats::complete.cases(empty), , drop = FALSE]
  empty_label <- "Nothing observed"
  # A digit fits a cell only while the grid stays sparse enough to hold one.
  stamp <- isTRUE(cell_labels) && n_groups <= 60L && ncol(codes) <= 40L
  # Positions a group has no row for are left blank.
  absent <- length(codes) - sum(!is.na(codes)) - nrow(empty) > 0L
  # The dash marks an empty occasion apart from a noise cell and from a
  # blank (absent) one. Without either on the grid, and with no digits to
  # match, hundreds of dashes would bury the colours: the empty cells are
  # then drawn pale and unmarked, and no other cell can be mistaken for them.
  dash <- stamp || isTRUE(x$noise) || absent
  if (nrow(empty) > 0L) {
    key$label <- as.character(key$label)
    key <- rbind(key, data.frame(profile = NA_integer_, rank = nrow(key) + 1L,
                                 share = NA_real_, count = NA_real_,
                                 label = empty_label,
                                 colour = if (dash) .gg_reserved_grey else .gg_empty_fill,
                                 shape = 3L))
    key$label <- factor(key$label, levels = key$label)
  }
  cells <- expand.grid(row = seq_len(n_groups), column = seq_len(ncol(codes)))
  cells$profile <- codes[cbind(cells$row, cells$column)]
  cells$empty <- FALSE
  cells$empty[match(paste(empty[, "row"], empty[, "column"]),
                    paste(cells$row, cells$column))] <- TRUE
  cells <- cells[!is.na(cells$profile) | cells$empty, , drop = FALSE]
  cells$class_label <- if (one_class) {
    ranks <- unique(dominant$rank)
    blocks <- c(sort(ranks), if (anyNA(ranks)) NA_real_)
    block_profiles <- key$profile[match(blocks, key$rank)]
    profile_names <- .latents_names(x, "profiles", as.character(seq_len(x$n_profiles)))
    names_of <- ifelse(is.na(blocks), "Unclassified",
                       ifelse(block_profiles %in% 0L, "Mostly noise",
                              sprintf("Mostly %s", profile_names[pmax(block_profiles, 1L)])))
    factor(names_of[match(dominant$rank[cells$row], blocks)], levels = names_of)
  } else {
    # A fit may name its classes (a mover-stayer fit calls one "Stayers").
    n_named <- max(classes, x$n_group_classes %||% 0L)
    class_names <- .latents_names(x, "groups", x$group_class_labels %||%
                                    sprintf("Group class %d", seq_len(n_named)))
    factor(class_names[classes[cells$row]],
           levels = class_names[sort(unique(classes))])
  }
  profile_at <- match(cells$profile, key$profile)
  cells$profile_label <- factor(
    ifelse(cells$empty, empty_label, as.character(key$label[profile_at])),
    levels = levels(key$label))
  cells$cell_text <- ifelse(cells$empty, "\u2013", as.character(cells$profile))
  cells$text_colour <- ifelse(cells$empty, .gg_ink(.gg_reserved_grey),
                              .gg_ink(key$colour[profile_at]))
  plot <- ggplot2::ggplot(cells, ggplot2::aes(column, row,
                                              fill = profile_label)) +
    # Cell borders only while rows are tall enough for a border to separate
    # them; on a dense grid they would cover the colour.
    ggplot2::geom_tile(colour = if (n_groups <= 40L) "white" else NA,
                       linewidth = 0.3)
  if (stamp) {
    plot <- plot + ggplot2::geom_text(
      ggplot2::aes(label = cell_text, colour = text_colour), size = 2.6) +
      ggplot2::scale_colour_identity()
  } else if (dash && any(cells$empty)) {
    # The dash is the mark that tells an empty occasion from a noise cell,
    # so it stays when the profile digits are not drawn.
    plot <- plot + ggplot2::geom_text(
      data = cells[cells$empty, , drop = FALSE],
      ggplot2::aes(label = cell_text), colour = .gg_ink(.gg_reserved_grey),
      size = 2.6)
  }
  if (isTRUE(labels) && length(unique(cells$class_label)) > 1L) {
    plot <- plot + ggplot2::facet_grid(rows = ggplot2::vars(class_label),
                                       scales = "free_y", space = "free_y",
                                       switch = "y")
  }
  # Every occasion is labelled while they fit; a longer grid labels about
  # ten of them, so the labels never run into one another.
  breaks <- if (ncol(codes) <= 40L) seq_len(ncol(codes)) else
    unique(pmax(1L, as.integer(pretty(c(1L, ncol(codes)), n = 10L))))
  breaks <- breaks[breaks <= ncol(codes)]
  plot +
    ggplot2::scale_x_continuous(breaks = breaks,
                                labels = as.character(time_values[breaks]),
                                expand = c(0, 0)) +
    ggplot2::scale_y_reverse(expand = c(0, 0)) +
    .gg_scales(key, "fill", legend = TRUE) +
    .gg_titles(main, subtitle, "Assigned profile in sequence order",
               sprintf("%d groups %s; %d profiles across %d positions",
                       n_groups,
                       if (one_class) "sorted by their most frequent profile" else
                         sprintf("in %d classes", length(unique(classes))),
                       x$n_profiles, ncol(codes))) +
    ggplot2::labs(x = x$time, y = sprintf("Groups (%d)", n_groups)) +
    .gg_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   strip.placement = "outside",
                   strip.text.y.left = ggplot2::element_text(angle = 0,
                                                             face = "bold"),
                   panel.spacing = ggplot2::unit(0.4, "lines"),
                   legend.position = "bottom",
                   legend.title = ggplot2::element_blank())
}

#' The estimated transition matrix, one panel per group class
#'
#' A row with no data support is labelled in parentheses: it is uniform by
#' construction rather than estimated.
#' @noRd
.gg_view_transitions <- function(x, main, subtitle) {
  probabilities <- x$transition_probabilities
  n_profiles <- x$n_profiles
  n_classes <- x$n_group_classes
  empty <- x$empty_transition_rows
  cells <- expand.grid(to = seq_len(n_profiles), from = seq_len(n_profiles),
                       class = seq_len(n_classes))
  cells$probability <- probabilities[cbind(cells$from, cells$to, cells$class)]
  unestimated <- if (is.null(empty)) rep(FALSE, nrow(cells)) else
    as.logical(empty[cbind(cells$from, cells$class)])
  # Rows read "Profile 2" and columns "2"; a named fit shows the name in both.
  from_names <- .latents_names(x, "profiles", sprintf("Profile %d", seq_len(n_profiles)))
  to_names <- .latents_names(x, "profiles", sprintf("%d", seq_len(n_profiles)))
  cells$row_label <- ifelse(unestimated,
                            sprintf("(%s)", from_names[cells$from]),
                            from_names[cells$from])
  row_levels <- unique(cells$row_label[order(-cells$from)])
  cells$row_label <- factor(cells$row_label, levels = row_levels)
  cells$column_label <- factor(to_names[cells$to], levels = to_names)
  panel_names <- sprintf(
    "%s (%s of groups)",
    .latents_names(x, "groups", sprintf("Group class %d", seq_len(n_classes))),
    .gg_percent(x$group_probabilities))
  cells$class_label <- factor(panel_names[cells$class], levels = panel_names)
  cells$text_colour <- .gg_ink(.gg_probability_fill(cells$probability))
  ggplot2::ggplot(cells, ggplot2::aes(column_label, row_label,
                                      fill = probability)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 3.4) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    ggplot2::facet_wrap(ggplot2::vars(class_label), scales = "free_y") +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle, "Estimated transitions",
               paste("Row: current profile; column: next profile;",
                     "each row sums to one")) +
    ggplot2::labs(x = "Next profile", y = NULL) +
    .gg_theme() +
    .gg_tile_theme()
}

# -- classification -----------------------------------------------------------

#' The posteriors, counts and words of one level of classification
#'
#' The diagnostic views draw the same things at both levels of a two-level
#' fit: the individuals (cases) in their profiles, and the groups in their
#' group classes. This is the one place that says what each level is, so a
#' view is written once and drawn at either.
#'
#' @param x A fitted model.
#' @param level `"individuals"` or `"groups"`.
#' @return A list: `posteriors` (units by classes, or `NULL`), `weights`
#'   (the sampling weight of each posterior row, as the classification tables
#'   use it; `NULL` for an unweighted fit), `key` (as `.gg_profile_key()`, one
#'   row per class), `class_word` and `unit_word` (singular, lower case),
#'   `total` (units the sizes are shares of) and `noise` (whether a noise
#'   component is excluded).
#' @noRd
.gg_level <- function(x, level = c("individuals", "groups")) {
  level <- match.arg(level)
  # The weights the "classification", "average_posteriors" and "entropy"
  # tables give each posterior row, so a view's means and entropy are theirs.
  row_weights <- function(posteriors) {
    if (is.null(posteriors) || !.multilpa_any_fit(x)) return(NULL)
    .multilpa_level_weights(x, level, nrow(posteriors))
  }
  if (identical(level, "individuals")) {
    noise <- isTRUE(x$noise)
    # Rows with no observed indicator were not classified; the certainty,
    # entropy and AvePP views describe the rows that were.
    posteriors <- if (is.null(x$subject_posteriors)) NULL else
      x$subject_posteriors[.multilpa_informative_rows(x), , drop = FALSE]
    return(list(
      posteriors = posteriors,
      weights = row_weights(posteriors),
      counts = x$effective_profile_counts,
      key = if (length(x$effective_profile_counts)) .gg_profile_key(x),
      class_word = "profile", unit_word = "case", level = level,
      total = sum(x$effective_profile_counts) +
        if (noise) sum(x$noise_posteriors[.multilpa_informative_rows(x)]) else 0,
      noise = noise))
  }
  counts <- x$effective_group_counts
  n_classes <- length(counts)
  share <- counts / sum(counts)
  ordering <- order(-share, seq_len(n_classes))
  rank <- integer(n_classes)
  rank[ordering] <- seq_len(n_classes)
  label <- sprintf("%s (%s)",
                   .latents_names(x, "groups", sprintf("Group class %d", seq_len(n_classes))),
                   .gg_percent(share))
  key <- if (n_classes) data.frame(
    profile = seq_len(n_classes), rank = rank, share = share,
    count = unname(counts),
    label = factor(label, levels = label[ordering]),
    colour = .latents_colours(x, "groups", rep_len(.gg_group_palette, n_classes)[rank]),
    shape = rep_len(.gg_shapes, n_classes)[rank],
    stringsAsFactors = FALSE)
  posteriors <- .multilpa_classified_group_posteriors(x)
  list(posteriors = posteriors, weights = row_weights(posteriors),
       counts = counts, key = key,
       class_word = "group class", unit_word = "group", level = level,
       total = sum(counts), noise = FALSE)
}

#' Does a fit classify its groups into two or more group classes?
#' @param x A fitted model.
#' @return A single logical.
#' @noRd
.gg_has_group_classes <- function(x) {
  is.matrix(x$group_posteriors) && ncol(x$group_posteriors) >= 2L
}

#' Effective class sizes, largest first, labelled with count and share
#' @noRd
.gg_view_sizes <- function(x, main, subtitle, level = "individuals") {
  unit <- .gg_level(x, level)
  if (is.null(unit$counts) || length(unit$counts) == 0L) {
    stop(errorCondition(sprintf(
      "This model carries no effective %s counts to draw.", unit$class_word),
      class = "latents_nothing_to_plot", call = NULL))
  }
  key <- unit$key
  key$profile_label <- factor(as.character(key$label),
                              levels = rev(levels(key$label)))
  key$bar_label <- sprintf("%.1f  (%.1f%%)", key$count, 100 * key$share)
  ggplot2::ggplot(key, ggplot2::aes(count, profile_label, fill = label)) +
    ggplot2::geom_col(width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = bar_label), hjust = -0.08,
                       size = 3.4, colour = "grey20") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.24))) +
    .gg_scales(key, "fill") +
    .gg_titles(main, subtitle,
               sprintf("%s sizes", .gg_capitalize(unit$class_word)),
               sprintf(paste("Effective number of %ss (sum of posterior",
                             "probabilities); %s in total"),
                       unit$unit_word, format(round(unit$total), big.mark = ",")),
               caption = if (unit$noise) "Noise cases are excluded from the bars.") +
    ggplot2::labs(x = sprintf("Effective %ss", unit$unit_word), y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey90",
                                                              linewidth = 0.35))
}

#' The first letter of a phrase in upper case
#' @noRd
.gg_capitalize <- function(text) {
  paste0(toupper(substr(text, 1L, 1L)), substr(text, 2L, nchar(text)))
}

#' Per-unit certainty and relative entropy from the fit's own posteriors
#' @param x A fitted model.
#' @param level `"individuals"` or `"groups"`.
#' @return A `data.frame`, one row per classified unit: `profile` (assigned
#'   class), `certainty`, `entropy` and `weight` (its sampling weight; 1 for
#'   an unweighted fit).
#' @noRd
.gg_case_values <- function(x, level = "individuals") {
  unit <- .gg_level(x, level)
  posteriors <- unit$posteriors
  k <- ncol(posteriors)
  assigned <- max.col(posteriors, ties.method = "first")
  # -sum p log p per unit, relative to its maximum log(K): 0 is certain,
  # 1 is a flat posterior.
  entropy <- -rowSums(posteriors * log(pmax(posteriors, .Machine$double.xmin)))
  # Posteriors can round a hair past 1, which would put a unit outside the
  # [0, 1] axis and drop it from the plot with a warning.
  data.frame(profile = assigned,
             certainty = pmin(posteriors[cbind(seq_len(nrow(posteriors)), assigned)], 1),
             entropy = if (k > 1L) pmax(entropy / log(k), 0) else 0,
             weight = unit$weights %||% 1)
}

#' Strip plot of one per-unit value by class, with each class's mean
#' @noRd
.gg_case_strip <- function(x, value, limits, reference, reference_label,
                           default_main, default_subtitle, x_label, main,
                           subtitle, level = "individuals") {
  unit <- .gg_level(x, level)
  key <- unit$key
  cases <- .gg_case_values(x, level)
  k <- nrow(key)
  y0 <- k + 1L - key$rank
  cases$value <- cases[[value]]
  cases$y0 <- y0[cases$profile]
  cases$profile_label <- key$label[cases$profile]
  within <- stats::ave(cases$value, cases$profile,
                       FUN = \(v) rank(v, ties.method = "first"))
  cases$y <- cases$y0 + 0.5 * ((within * 0.618) %% 1 - 0.5)
  # Under sampling weights each class's mean is weighted, as the
  # "classification" table's average posterior is; unweighted, a plain mean.
  means <- if (is.null(unit$weights)) {
    stats::aggregate(value ~ profile + y0, data = cases, FUN = mean)
  } else {
    sums <- stats::aggregate(cbind(weighted = value * weight, weight) ~
                               profile + y0, data = cases, FUN = sum)
    data.frame(profile = sums$profile, y0 = sums$y0,
               value = sums$weighted / sums$weight)
  }
  means$label <- sprintf("mean %.2f", means$value)
  at_right <- isTRUE(all.equal(reference, limits[2L]))
  ggplot2::ggplot(cases, ggplot2::aes(value, y, colour = profile_label)) +
    ggplot2::geom_vline(xintercept = reference, linetype = "22",
                        colour = "grey55", linewidth = 0.4) +
    ggplot2::annotate("text", x = reference, y = k + 0.45,
                      label = reference_label, vjust = 1,
                      hjust = if (at_right) 1.08 else -0.08,
                      size = 3, colour = "grey45") +
    ggplot2::geom_point(size = 1.1, alpha = 0.55) +
    ggplot2::geom_segment(data = means,
                          ggplot2::aes(x = value, xend = value,
                                       y = y0 - 0.32, yend = y0 + 0.32),
                          colour = "grey10", linewidth = 0.8,
                          inherit.aes = FALSE) +
    ggplot2::geom_text(data = means,
                       ggplot2::aes(x = value, y = y0 + 0.34, label = label),
                       colour = "grey10", size = 3, vjust = 0,
                       hjust = if (identical(value, "certainty")) 1.05 else
                         -0.05,
                       inherit.aes = FALSE) +
    ggplot2::scale_x_continuous(limits = limits,
                                expand = ggplot2::expansion(mult = 0.02)) +
    ggplot2::scale_y_continuous(breaks = y0, labels = as.character(key$label),
                                limits = c(0.5, k + 0.5),
                                expand = ggplot2::expansion(0)) +
    .gg_scales(key, "colour") +
    ggplot2::coord_cartesian(clip = "off") +
    .gg_titles(main, subtitle, default_main, default_subtitle) +
    ggplot2::labs(x = x_label, y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(colour = "grey92",
                                                              linewidth = 0.3))
}

#' @noRd
.gg_view_posteriors <- function(x, main, subtitle, level = "individuals") {
  unit <- .gg_level(x, level)
  view <- if (identical(level, "groups")) "group_posteriors" else "posteriors"
  .multilpa_require_case_posteriors(x, view, level)
  k <- ncol(unit$posteriors)
  .gg_case_strip(
    x, value = "certainty", limits = c(1 / k, 1),
    reference = 1 / k, reference_label = "chance",
    default_main = if (identical(level, "groups"))
      "Group classification certainty" else "Classification certainty",
    default_subtitle = sprintf(paste(
      "Posterior probability of each %s's assigned %s; the %s mean is its",
      "average posterior probability"),
      unit$unit_word, unit$class_word, unit$class_word),
    x_label = sprintf("Posterior probability of the assigned %s",
                      unit$class_word),
    main = main, subtitle = subtitle, level = level)
}

#' @noRd
.gg_view_entropy <- function(x, main, subtitle, level = "individuals") {
  unit <- .gg_level(x, level)
  view <- if (identical(level, "groups")) "group_entropy" else "entropy"
  .multilpa_require_case_posteriors(x, view, level)
  .gg_case_strip(
    x, value = "entropy", limits = c(0, 1),
    reference = 1, reference_label = "flat",
    default_main = if (identical(level, "groups"))
      "Group classification uncertainty" else "Classification uncertainty",
    default_subtitle = sprintf(paste(
      "Each %s's entropy relative to a flat posterior (0 = certain,",
      "1 = flat); relative entropy = 1 - mean = %.3f"),
      unit$unit_word,
      # The "entropy" table's value, weighted as that table is.
      .multilpa_relative_entropy(unit$posteriors, unit$weights)),
    x_label = sprintf("Relative %s entropy", unit$unit_word),
    main = main, subtitle = subtitle, level = level)
}

#' Average posterior probability matrix, assigned by posterior class
#' @noRd
.gg_view_avepp <- function(x, main, subtitle, level = "individuals") {
  unit <- .gg_level(x, level)
  posteriors <- unit$posteriors
  if (is.null(posteriors) || ncol(posteriors) < 1L) {
    stop(errorCondition(sprintf(
      "This model carries no %s posteriors to average.",
      if (identical(level, "groups")) "group" else "individual"),
      class = "latents_nothing_to_plot", call = NULL))
  }
  key <- unit$key
  class_title <- .gg_capitalize(unit$class_word)
  # Weighted as the "average_posteriors" table is: under sampling weights the
  # population's average posterior; the assigned counts stay counts.
  averages <- .multilpa_average_posterior_matrix(posteriors, unit$weights)
  k <- ncol(averages)
  assigned <- tabulate(max.col(posteriors, ties.method = "first"), k)
  display <- order(key$rank)
  cells <- expand.grid(column = seq_len(k), row = seq_len(k))
  cells$average_posterior <- averages[cbind(cells$row, cells$column)]
  level_key <- if (identical(level, "groups")) "groups" else "profiles"
  assigned_levels <- sprintf(
    "Assigned %s (n = %d)", .latents_names(x, level_key, as.character(seq_len(k))), assigned)
  cells$assigned_label <- factor(assigned_levels[cells$row],
                                 levels = rev(assigned_levels[display]))
  posterior_levels <- .latents_names(x, level_key, sprintf("%s %d", class_title, seq_len(k)))
  cells$posterior_label <- factor(posterior_levels[cells$column],
                                  levels = posterior_levels[display])
  cells$text_colour <- .gg_ink(.gg_probability_fill(cells$average_posterior))
  cells$label <- ifelse(is.na(cells$average_posterior), "",
                        sprintf("%.2f", cells$average_posterior))
  diagonal <- cells[cells$row == cells$column, , drop = FALSE]
  ggplot2::ggplot(cells, ggplot2::aes(posterior_label, assigned_label,
                                      fill = average_posterior)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
    ggplot2::geom_tile(data = diagonal, fill = NA, colour = "grey15",
                       linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = text_colour),
                       size = 3.4) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Average\nposterior") +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    .gg_titles(main, subtitle,
               if (identical(level, "groups"))
                 "Average posterior probability of the group classes" else
                 "Average posterior probability",
               if (identical(level, "groups"))
                 paste("Mean posterior the groups assigned to each group class",
                       "place on each group class; the outlined diagonal is",
                       "classification accuracy") else
                 paste("Mean posterior each assigned group places on each",
                       "profile; the outlined diagonal is classification",
                       "accuracy")) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    .gg_tile_theme()
}

# -- cases --------------------------------------------------------------------

#' The observations with their profile and assignment certainty
#' @noRd
.gg_observed_cases <- function(x, vars) {
  observed <- .multilpa_plot_observations(x, vars)
  kept <- x$subject_profiles >= 1L & x$subject_profiles <= x$n_profiles
  posteriors <- x$subject_posteriors[kept, , drop = FALSE]
  list(values = observed$values, profile = observed$profile,
       certainty = pmin(posteriors[cbind(seq_len(nrow(posteriors)),
                                         observed$profile)], 1))
}

#' Every case as a line across indicators, one panel per profile
#'
#' Indicators are put on one scale, the observed z-score of each, so lines
#' across them mean something whatever the units.
#' @noRd
.gg_view_parallel <- function(x, main, subtitle) {
  vars <- .multilpa_continuous_names(x)
  if (length(vars) < 2L) {
    stop(errorCondition(
      "Parallel coordinates need at least two continuous indicators.",
      class = "latents_no_continuous", call = NULL))
  }
  key <- .gg_profile_key(x)
  cases <- .gg_observed_cases(x, vars)
  basis <- .multilpa_standardization(x, vars)
  z <- sweep(sweep(cases$values, 2L, basis$centre, "-"), 2L, basis$spread, "/")
  long <- data.frame(
    case = rep(seq_len(nrow(z)), times = length(vars)),
    position = rep(seq_along(vars), each = nrow(z)),
    value = as.vector(z),
    profile = rep(cases$profile, times = length(vars)),
    certainty = rep(cases$certainty, times = length(vars)))
  # A case with a missing value (FIML, or an occasion of a transition fit
  # that answered only some indicators) is drawn in runs of consecutive
  # answered indicators: the line breaks at the gap instead of bridging it,
  # and a value with no answered neighbour is a point, so every answered
  # value is drawn.
  answered <- is.finite(z)
  run_start <- answered & cbind(TRUE, !answered[, -ncol(z), drop = FALSE])
  run <- t(apply(run_start, 1L, cumsum))
  dim(run) <- dim(z)
  long$run <- paste(long$case, as.vector(run))
  long <- long[as.vector(answered), , drop = FALSE]
  run_size <- table(long$run)
  long$alone <- as.vector(run_size[long$run]) == 1L
  long$panel <- key$label[long$profile]
  context <- do.call(rbind, lapply(levels(key$label), \(panel) {
    cbind(long[c("case", "run", "alone", "position", "value")],
          panel = panel)
  }))
  context$panel <- factor(context$panel, levels = levels(key$label))
  means <- .gg_mean_frame(x, key, "standardized", NULL)$frame
  means$panel <- means$profile_label
  alone <- long[long$alone, , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_line(data = context[!context$alone, , drop = FALSE],
                       ggplot2::aes(position, value, group = run),
                       colour = "grey88", linewidth = 0.25) +
    ggplot2::geom_point(data = context[context$alone, , drop = FALSE],
                        ggplot2::aes(position, value),
                        colour = "grey88", size = 0.5) +
    ggplot2::geom_line(data = long[!long$alone, , drop = FALSE],
                       ggplot2::aes(position, value, group = run,
                                    colour = panel, alpha = certainty),
                       linewidth = 0.35) +
    ggplot2::geom_point(data = alone,
                        ggplot2::aes(position, value, colour = panel,
                                     alpha = certainty),
                        size = 0.7, show.legend = FALSE) +
    ggplot2::geom_line(data = means,
                       ggplot2::aes(position, mean, group = panel),
                       colour = "grey10", linewidth = 1.1) +
    ggplot2::geom_point(data = means,
                        ggplot2::aes(position, mean, fill = panel,
                                     shape = panel),
                        colour = "grey10", size = 2.4, stroke = 0.6) +
    ggplot2::facet_wrap(ggplot2::vars(panel)) +
    ggplot2::scale_x_continuous(breaks = seq_along(vars), labels = vars,
                                expand = ggplot2::expansion(add = 0.15)) +
    ggplot2::scale_alpha_continuous(range = c(0.12, 0.7), limits = c(0, 1),
                                    guide = "none") +
    .gg_scales(key) +
    .gg_titles(main, subtitle, "Cases across indicators",
               paste0("Each line is a case, faded by the certainty of its ",
                      "assignment and broken where a value is missing; the ",
                      "dark line is the profile mean; other cases in grey",
                      .gg_adjusted_note(x))) +
    ggplot2::labs(x = NULL, y = "Standardized value (z)") +
    .gg_theme() +
    ggplot2::theme(panel.spacing = ggplot2::unit(1.2, "lines"),
                   axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

#' Points of a 95% ellipse of a bivariate normal
#' @noRd
.gg_ellipse <- function(centre, covariance, level = 0.95, n = 90L) {
  decomposition <- eigen(covariance, symmetric = TRUE)
  radius <- sqrt(stats::qchisq(level, df = 2L))
  angle <- seq(0, 2 * pi, length.out = n)
  axes <- decomposition$vectors %*%
    diag(sqrt(pmax(decomposition$values, 0)), 2L)
  circle <- rbind(cos(angle), sin(angle)) * radius
  points <- t(axes %*% circle) + rep(centre, each = n)
  data.frame(x = points[, 1L], y = points[, 2L])
}

#' One profile's covariance for a pair of indicators
#'
#' A diagonal structure stores variances only, so the pair's covariance is
#' zero there.
#' @noRd
.gg_pair_covariance <- function(x, profile, i, j) {
  if (!is.null(x$covariances)) {
    return(x$covariances[c(i, j), c(i, j), profile])
  }
  diag(x$variances[profile, c(i, j)], 2L)
}

#' Scatter-plot matrix: cases by profile with each profile's 95% ellipse
#' @noRd
.gg_view_pairs <- function(x, main, subtitle) {
  vars <- .multilpa_continuous_names(x)
  d <- length(vars)
  if (d < 2L) {
    stop(errorCondition(
      "A scatter-plot matrix needs at least two continuous indicators.",
      class = "latents_no_continuous", call = NULL))
  }
  key <- .gg_profile_key(x)
  cases <- .gg_observed_cases(x, vars)
  labels <- as.character(key$label[cases$profile])
  pairs <- expand.grid(i = seq_len(d), j = seq_len(d))
  pairs <- pairs[pairs$i < pairs$j, , drop = FALSE]
  scatter <- do.call(rbind, Map(\(i, j) {
    data.frame(x = cases$values[, i], y = cases$values[, j],
               uncertainty = 1 - cases$certainty, profile_label = labels,
               xvar = vars[i], yvar = vars[j])
  }, pairs$i, pairs$j))
  scatter <- scatter[is.finite(scatter$x) & is.finite(scatter$y), ,
                     drop = FALSE]
  ellipses <- do.call(rbind, Map(\(i, j) {
    do.call(rbind, lapply(seq_len(x$n_profiles), \(profile) {
      ellipse <- .gg_ellipse(x$means[profile, c(i, j)],
                             .gg_pair_covariance(x, profile, i, j))
      cbind(ellipse, profile_label = as.character(key$label[profile]),
            xvar = vars[i], yvar = vars[j])
    }))
  }, pairs$i, pairs$j))
  # Each ellipse's centre, the profile's mean, carries the profile's marker,
  # so an ellipse is told from the others by shape as well as by colour.
  centres <- do.call(rbind, Map(\(i, j) {
    data.frame(x = x$means[seq_len(x$n_profiles), i],
               y = x$means[seq_len(x$n_profiles), j],
               profile_label = as.character(key$label), xvar = vars[i],
               yvar = vars[j])
  }, pairs$i, pairs$j))
  diagonal <- do.call(rbind, lapply(seq_len(d), \(index) {
    values <- cases$values[, index]
    range_v <- range(values, na.rm = TRUE)
    curves <- do.call(rbind, lapply(seq_len(x$n_profiles), \(profile) {
      own <- values[cases$profile == profile & is.finite(values)]
      if (length(own) < 3L || !(stats::sd(own) > 0)) return(NULL)
      dens <- stats::density(own, n = 200L, from = range_v[1L],
                             to = range_v[2L])
      data.frame(x = dens$x, height = dens$y * key$share[profile],
                 profile_label = as.character(key$label[profile]))
    }))
    if (is.null(curves)) return(NULL)
    # Size-weighted densities, drawn into the indicator's own range.
    curves$y <- range_v[1L] + 0.92 * diff(range_v) *
      curves$height / max(curves$height)
    curves$ymin <- range_v[1L]
    cbind(curves, xvar = vars[index], yvar = vars[index])
  }))
  as_levels <- \(frame) {
    if (is.null(frame)) return(NULL)
    frame$xvar <- factor(frame$xvar, levels = vars)
    frame$yvar <- factor(frame$yvar, levels = vars)
    if ("profile_label" %in% names(frame)) {
      frame$profile_label <- factor(frame$profile_label,
                                    levels = levels(key$label))
    }
    frame
  }
  scatter <- as_levels(scatter)
  ellipses <- as_levels(ellipses)
  centres <- as_levels(centres)
  diagonal <- as_levels(diagonal)
  peaks <- if (is.null(diagonal)) NULL else
    do.call(rbind, lapply(split(diagonal, list(diagonal$xvar,
                                               diagonal$profile_label),
                                drop = TRUE),
                          \(curve) curve[which.max(curve$y), , drop = FALSE]))
  panels <- as_levels(unique(rbind(
    scatter[c("xvar", "yvar")],
    data.frame(xvar = vars, yvar = vars))))
  plot <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = panels, xmin = -Inf, xmax = Inf, ymin = -Inf,
                       ymax = Inf, fill = "grey97", colour = NA)
  if (!is.null(diagonal)) {
    plot <- plot +
      ggplot2::geom_ribbon(data = diagonal,
                           ggplot2::aes(x = x, ymin = ymin, ymax = y,
                                        fill = profile_label,
                                        group = profile_label),
                           alpha = 0.35, colour = NA) +
      ggplot2::geom_line(data = diagonal,
                         ggplot2::aes(x = x, y = y, colour = profile_label,
                                      group = profile_label),
                         linewidth = 0.5) +
      # Each density carries its profile's marker at its peak, so the
      # curves are told apart by shape as well as by colour.
      ggplot2::geom_point(data = peaks,
                          ggplot2::aes(x = x, y = y, fill = profile_label,
                                       shape = profile_label),
                          colour = "grey10", size = 2.2, stroke = 0.5)
  }
  plot +
    ggplot2::geom_point(data = scatter,
                        ggplot2::aes(x = x, y = y, colour = profile_label,
                                     fill = profile_label,
                                     shape = profile_label,
                                     size = uncertainty),
                        alpha = 0.7, stroke = 0) +
    ggplot2::geom_path(data = ellipses,
                       ggplot2::aes(x = x, y = y, colour = profile_label,
                                    group = profile_label),
                       linewidth = 0.7) +
    ggplot2::geom_point(data = centres,
                        ggplot2::aes(x = x, y = y, fill = profile_label,
                                     shape = profile_label),
                        colour = "grey10", size = 2.6, stroke = 0.6) +
    ggplot2::facet_grid(rows = ggplot2::vars(yvar), cols = ggplot2::vars(xvar),
                        scales = "free", switch = "both") +
    ggplot2::scale_size_continuous(range = c(0.9, 3.4), limits = c(0, 1),
                                   guide = "none") +
    .gg_scales(key, legend = TRUE) +
    .gg_titles(main, subtitle, "Profiles in each pair of indicators",
               paste0("Cases coloured and shaped by profile, larger when less ",
                      "certain; 95% ellipses of the fitted covariances around ",
                      "each profile's mean\n",
                      "Diagonal: each profile's density, weighted by its ",
                      "size, marked at its peak",
                      .gg_adjusted_note(x))) +
    ggplot2::labs(x = NULL, y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank(),
                   strip.placement = "outside",
                   strip.text = ggplot2::element_text(face = "bold",
                                                      size = ggplot2::rel(0.85)),
                   strip.text.y.left = ggplot2::element_text(angle = 90),
                   panel.spacing = ggplot2::unit(0.5, "lines"),
                   legend.position = "bottom",
                   legend.title = ggplot2::element_blank())
}

# -- candidate grids ----------------------------------------------------------

#' One information criterion's series across the grid, as a long frame
#'
#' A series is one covariance model at one number of group classes; its label
#' names only what tells the series apart.
#' @noRd
.gg_enumeration_frame <- function(grid, criteria, by_classes = FALSE) {
  model <- grid$model
  known <- unique(stats::na.omit(model))
  if (length(known) == 1L) model[is.na(model)] <- known
  model[is.na(model)] <- "-"
  classes_text <- sprintf("%d group class%s", grid$n_group_classes,
                          ifelse(grid$n_group_classes == 1L, "", "es"))
  several_models <- length(unique(model)) > 1L
  # With the group classes on the x-axis they are no longer a series.
  several_groups <- !by_classes && length(unique(grid$n_group_classes)) > 1L
  series <- if (several_models && several_groups) {
    paste(model, classes_text, sep = ", ")
  } else if (several_models) model else if (several_groups) classes_text else
    rep("", nrow(grid))
  do.call(rbind, Map(\(column, title) {
    values <- grid[[column]]
    eligible <- grid$converged %in% TRUE & is.finite(values)
    data.frame(title = title, series = series,
               n_profiles = if (by_classes) grid$n_group_classes else
                 grid$n_profiles,
               value = values, eligible = eligible)
  }, criteria, names(criteria)))
}

#' Information criteria against the number of profiles
#' @noRd
.gg_view_enumeration <- function(x, criteria, labels, mark_minimum, main,
                                 subtitle) {
  grid <- .latents_grid_table(x)
  views <- .latents_grid_views(x)
  # A grid over group classes at one number of profiles would stack every
  # candidate in one column; the group classes then go on the x-axis, as they
  # always do for a family grid, whose candidates have no profiles.
  on_group_axis <- identical(views$axis, "n_group_classes")
  by_classes <- on_group_axis || (length(unique(grid$n_profiles)) == 1L &&
    length(unique(grid$n_group_classes)) > 1L)
  # A profile or class grid keeps the axis words it has always had.
  count_word <- if (identical(views$kind, "profiles")) "profiles" else views$word
  long <- .gg_enumeration_frame(grid, criteria, by_classes)
  long$title <- factor(long$title, levels = names(criteria))
  series_levels <- unique(long$series[order(grid$n_group_classes, grid$model)])
  long$series <- factor(long$series, levels = series_levels)
  ok <- long[long$eligible, , drop = FALSE]
  # A failed candidate is marked on its panel's floor, so a gap in a line reads
  # as a failure and not as a candidate that was never fitted.
  floors <- tapply(ok$value, ok$title, \(v) min(v) - 0.08 * max(diff(range(v)),
                                                                1e-8))
  failed <- long[!long$eligible, , drop = FALSE]
  failed$failed_y <- floors[as.character(failed$title)]
  minimum <- do.call(rbind, lapply(split(ok, ok$title, drop = TRUE),
                                   \(panel) panel[which.min(panel$value), ]))
  ends <- do.call(rbind, lapply(split(ok, list(ok$title, ok$series),
                                      drop = TRUE),
                                \(s) s[which.max(s$n_profiles), ]))
  ends <- do.call(rbind, lapply(split(ends, ends$title, drop = TRUE), \(p) {
    span <- diff(range(ok$value[ok$title == p$title[1L]]))
    p$y <- .gg_spread(p$value, gap = 0.1 * max(span, 1e-8))
    p
  }))
  ends$x <- max(ok$n_profiles) + 0.28
  n_series <- nlevels(long$series)
  colours <- stats::setNames(rep_len(.gg_okabe_ito, n_series), series_levels)
  shapes <- stats::setNames(rep_len(.gg_shapes, n_series), series_levels)
  # Direct labels while they fit beside the lines; past five series they
  # collide, and a legend keeps every series identifiable. They sit past the
  # end of each line, which only a single panel has room for: beside a second
  # panel they run off the edge and repeat in every panel, so several panels
  # share one legend, keyed by colour and shape.
  labelled <- isTRUE(labels) && n_series > 1L && n_series <= 5L &&
    length(criteria) == 1L
  legend <- n_series > 1L && !labelled
  guide <- if (legend) "legend" else "none"
  failures <- sum(!grid$converged)
  plot <- ggplot2::ggplot(ok, ggplot2::aes(n_profiles, value, colour = series,
                                           group = series)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(shape = series, fill = series),
                        size = 2.3, colour = "white", stroke = 0.6)
  if (nrow(failed) > 0L) {
    plot <- plot + ggplot2::geom_point(
      data = failed, ggplot2::aes(x = n_profiles, y = failed_y,
                                  colour = series),
      shape = 4, size = 2.6, stroke = 1.1, inherit.aes = FALSE)
  }
  if (isTRUE(mark_minimum)) {
    plot <- plot + ggplot2::geom_point(
      data = minimum, ggplot2::aes(x = n_profiles, y = value), shape = 21,
      size = 5.2, stroke = 0.8, colour = "grey10", fill = NA,
      inherit.aes = FALSE)
  }
  if (labelled) {
    plot <- plot + ggplot2::geom_text(
      data = ends, ggplot2::aes(x = x, y = y, label = series, colour = series),
      hjust = 0, size = 3.2, fontface = "bold", inherit.aes = FALSE)
  }
  several <- length(criteria) > 1L
  plot +
    ggplot2::facet_wrap(ggplot2::vars(title), scales = "free_y",
                        nrow = if (length(criteria) <= 3L) 1L else NULL,
                        ncol = if (length(criteria) > 3L) 2L else NULL) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(long$n_profiles)),
      expand = ggplot2::expansion(add = c(0.3, if (labelled) 1.1 else 0.3))) +
    ggplot2::scale_colour_manual(values = colours, guide = guide) +
    ggplot2::scale_fill_manual(values = colours, guide = guide) +
    ggplot2::scale_shape_manual(values = shapes, guide = guide) +
    ggplot2::coord_cartesian(clip = "off") +
    .gg_titles(main, subtitle,
               if (several) "Information criteria by candidate model" else
                 sprintf("%s by candidate model", names(criteria)),
               sprintf(paste("%d candidates%s; lower is preferred%s;",
                             "no candidate is selected automatically"),
                       nrow(grid),
                       if (failures == 0L) "" else
                         sprintf(", %d did not converge (x)", failures),
                       if (isTRUE(mark_minimum)) ", ring = lowest" else "")) +
    ggplot2::labs(x = if (on_group_axis) "Number of group classes" else
                    if (by_classes) {
                      sprintf("Number of group classes (%d %s)",
                              grid$n_profiles[[1L]], count_word)
                    } else sprintf("Number of %s", count_word),
                  y = if (several) NULL else names(criteria)) +
    .gg_theme() +
    ggplot2::theme(panel.spacing = ggplot2::unit(1.6, "lines"),
                   strip.text = if (several) ggplot2::element_text(
                     face = "bold", hjust = 0, size = ggplot2::rel(0.95)) else
                     ggplot2::element_blank(),
                   legend.position = if (legend) "bottom" else "none",
                   legend.title = ggplot2::element_blank())
}

#' Band between two x-intervals at two heights, eased so it leaves and
#' arrives vertically
#' @noRd
.gg_flow_band <- function(top_left, top_right, bottom_left, bottom_right,
                          y_top, y_bottom, n = 32L) {
  t <- seq(0, 1, length.out = n)
  ease <- t * t * (3 - 2 * t)
  y <- y_top + (y_bottom - y_top) * t
  left <- top_left + (bottom_left - top_left) * ease
  right <- top_right + (bottom_right - top_right) * ease
  data.frame(x = c(left, rev(right)), y = c(y, rev(y)))
}

# -- several plots ------------------------------------------------------------

#' A list of ggplot objects that draws every one when printed
#' @noRd
.gg_plots <- function(plots) {
  structure(plots, class = "latents_plots")
}

#' @noRd
#' @export
print.latents_plots <- function(x, ...) {
  # One plot at a time on a screen device, as plot.lm() does; a file device or
  # a knitted document receives every plot without pausing.
  if (length(x) > 1L && interactive() && grDevices::dev.interactive(orNone = TRUE)) {
    asking <- grDevices::devAskNewPage(TRUE)
    on.exit(grDevices::devAskNewPage(asking), add = TRUE)
  }
  invisible(lapply(x, print))
  invisible(x)
}

#' Entropy and lowest AvePP of every candidate, across the grid
#'
#' The classification-quality view of an enumeration: relative entropy and
#' the lowest average posterior probability (AvePP) of each candidate, at each
#' level, against the number of classes, one line per group-class count (and
#' structure). Higher is sharper. A dashed line marks the AvePP cutoff. A
#' level with one class has neither number, so its panel is left out.
#'
#' @param x A `multilpa_enumeration`.
#' @param measures `"entropy"`, `"avepp"` or both.
#' @param labels `TRUE` labels each series directly while they fit.
#' @param main,subtitle Titles; `NULL` uses the view's own.
#' @param cutoff The AvePP cutoff drawn on the AvePP panels.
#' @return A ggplot object.
#' @noRd
.gg_view_enumeration_quality <- function(x, measures, labels, main, subtitle,
                                         cutoff) {
  grid <- .latents_grid_quality_table(x, cutoff)
  views <- .latents_grid_views(x)
  # A family grid's candidates differ in group classes only, so they go on
  # the x-axis.
  by_classes <- identical(views$axis, "n_group_classes")
  columns <- c(
    if ("entropy" %in% measures) c("Entropy, individuals" = "profile_entropy",
                                   "Entropy, groups" = "group_entropy"),
    if ("avepp" %in% measures) c("Lowest AvePP, individuals" = "avepp_min",
                                 "Lowest AvePP, groups" = "group_avepp_min"))
  present <- columns[vapply(columns, function(column) {
    any(grid$converged %in% TRUE & is.finite(grid[[column]]))
  }, logical(1))]
  if (length(present) == 0L) {
    stop(errorCondition(paste(
      "No converged candidate has two or more classes, so there is no entropy",
      "or AvePP to plot."), class = "latents_nothing_to_plot", call = NULL))
  }
  # With no group level the panels are simply "Entropy" and "Lowest AvePP".
  if (!any(grepl("groups$", names(present)))) {
    names(present) <- sub(", individuals$", "", names(present))
  }
  long <- .gg_enumeration_frame(grid, present, by_classes)
  long$title <- factor(long$title, levels = names(present))
  series_levels <- unique(long$series[order(grid$n_group_classes, grid$model)])
  long$series <- factor(long$series, levels = series_levels)
  ok <- long[long$eligible, , drop = FALSE]
  n_series <- nlevels(long$series)
  colours <- stats::setNames(rep_len(.gg_okabe_ito, n_series), series_levels)
  shapes <- stats::setNames(rep_len(.gg_shapes, n_series), series_levels)
  # As in the criteria view: direct labels fit beside a single panel only.
  labelled <- isTRUE(labels) && n_series > 1L && n_series <= 5L &&
    length(present) == 1L
  legend <- n_series > 1L && !labelled
  guide <- if (legend) "legend" else "none"
  avepp_panels <- grep("AvePP", names(present), value = TRUE)
  reference <- data.frame(title = factor(avepp_panels, levels = names(present)),
                          y = rep(cutoff, length(avepp_panels)))
  plot <- ggplot2::ggplot(ok, ggplot2::aes(n_profiles, value, colour = series,
                                           group = series)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(shape = series, fill = series),
                        size = 2.3, colour = "white", stroke = 0.6)
  if (nrow(reference) > 0L) {
    plot <- plot + ggplot2::geom_hline(
      data = reference, ggplot2::aes(yintercept = y), linetype = "dashed",
      colour = "grey35", linewidth = 0.5)
  }
  if (labelled) {
    ends <- do.call(rbind, lapply(split(ok, list(ok$title, ok$series),
                                        drop = TRUE),
                                  \(s) s[which.max(s$n_profiles), ]))
    ends <- do.call(rbind, lapply(split(ends, ends$title, drop = TRUE), \(p) {
      span <- diff(range(ok$value[ok$title == p$title[1L]], cutoff))
      p$y <- .gg_spread(p$value, gap = 0.1 * max(span, 1e-8))
      p
    }))
    ends$x <- max(ok$n_profiles) + 0.28
    plot <- plot + ggplot2::geom_text(
      data = ends, ggplot2::aes(x = x, y = y, label = series, colour = series),
      hjust = 0, size = 3.2, fontface = "bold", inherit.aes = FALSE)
  }
  failures <- sum(!grid$converged)
  plot +
    ggplot2::facet_wrap(ggplot2::vars(title), scales = "free_y",
                        ncol = if (length(present) > 2L) 2L else NULL) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(grid[[views$axis]])),
      expand = ggplot2::expansion(add = c(0.3, if (labelled) 1.1 else 0.3))) +
    ggplot2::scale_colour_manual(values = colours, guide = guide) +
    ggplot2::scale_fill_manual(values = colours, guide = guide) +
    ggplot2::scale_shape_manual(values = shapes, guide = guide) +
    ggplot2::coord_cartesian(clip = "off") +
    .gg_titles(main, subtitle, "Classification quality by candidate model",
               sprintf("%d candidates%s; higher is sharper%s", nrow(grid),
                       if (failures == 0L) "" else
                         sprintf(", %d did not converge", failures),
                       if (nrow(reference) == 0L) "" else
                         sprintf("; dashed line: AvePP %s", format(cutoff)))) +
    ggplot2::labs(x = sprintf("Number of %s", views$word), y = NULL) +
    .gg_theme() +
    ggplot2::theme(panel.spacing = ggplot2::unit(1.6, "lines"),
                   strip.text = ggplot2::element_text(
                     face = "bold", hjust = 0, size = ggplot2::rel(0.95)),
                   legend.position = if (legend) "bottom" else "none",
                   legend.title = ggplot2::element_blank())
}
