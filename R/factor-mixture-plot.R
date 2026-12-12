utils::globalVariables(c("loading", "low", "high"))

#' Draw the loadings of a factor mixture model
#'
#' One panel per factor, one row per indicator, the loading on the horizontal
#' axis with its 95% Wald interval. Loadings equal across profiles are one
#' series; loadings that vary are one series per profile, each in its profile's
#' colour and shape (the shape keeps them apart without colour), dodged
#' vertically. A reference loading, fixed at one, has no interval.
#' @param x A fitted model with a factor-analyser structure.
#' @param data `NULL`, or the data for the standard errors.
#' @param intervals Whether to draw the intervals.
#' @param main,subtitle The caller's titles, or `NULL`.
#' @return A ggplot object.
#' @noRd
.gg_view_loadings <- function(x, data, intervals, main, subtitle) {
  if (!.latents_is_factor_structure(x$covariance_structure)) {
    stop(errorCondition(paste(
      "Only a factor mixture model has loadings to draw; this fit has no",
      "factors. Fit one with fmm()."),
      class = "latents_nothing_to_plot", call = NULL))
  }
  frame <- .latents_loadings_frame(x, data)
  vars <- .multilpa_continuous_names(x)
  factor <- .latents_factor_structure(x$covariance_structure)
  if (factor$loadings_shared) {
    frame <- frame[frame$profile == 1L, , drop = FALSE]
    key <- data.frame(label = factor("All profiles"), colour = "#000000",
                      shape = .gg_shapes[1L])
    frame$label <- key$label
  } else {
    key <- .gg_profile_key(x)
    frame$label <- key$label[match(frame$profile, key$profile)]
  }
  frame$indicator <- factor(frame$indicator, levels = rev(vars))
  frame$factor <- factor(frame$factor, levels = unique(frame$factor))
  critical <- stats::qnorm(0.975)
  frame$low <- frame$loading - critical * frame$standard_error
  frame$high <- frame$loading + critical * frame$standard_error
  dodge <- ggplot2::position_dodge(width = if (factor$loadings_shared) 0 else 0.55)
  fixed <- is.na(frame$standard_error)
  # An exploratory rotated solution has no reference loadings: a loading
  # without an error is one the rotation holds, or the rotation gave none.
  rotated <- !is.null(x$rotation)
  drawn <- isTRUE(intervals) && any(!fixed)
  promised <- if (rotated) drawn else isTRUE(intervals)
  plot <- ggplot2::ggplot(frame, ggplot2::aes(loading, indicator, colour = label,
                                              fill = label, shape = label)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed",
                        linewidth = 0.4)
  if (drawn) {
    plot <- plot + ggplot2::geom_linerange(
      data = frame[!fixed, , drop = FALSE],
      ggplot2::aes(xmin = low, xmax = high), linewidth = 0.55, position = dodge)
  }
  plot +
    ggplot2::geom_point(size = 2.6, stroke = 0.6, colour = "grey15", position = dodge) +
    ggplot2::facet_wrap(ggplot2::vars(factor), nrow = 1L) +
    .gg_scales(key, c("colour", "fill", "shape"), legend = !factor$loadings_shared) +
    .gg_titles(main, subtitle, "Factor loadings",
               sprintf("%s; %s%s%s", x$covariance_structure,
                       if (factor$loadings_shared) "loadings equal across profiles" else
                         "loadings by profile",
                       if (is.null(x$rotation)) "" else
                         sprintf("; %s", .latents_rotation_label(x)),
                       if (promised) ", 95% Wald intervals" else ""),
               caption = if (!any(fixed)) NULL else if (!rotated) {
                 "Reference loadings are fixed at 1 and have no interval."
               } else if (all(fixed)) {
                 "The rotated loadings have no standard errors, so no interval is drawn."
               } else {
                 "A rotated loading without a standard error has no interval."
               }) +
    ggplot2::labs(x = "Loading", y = NULL) +
    .gg_theme()
}
