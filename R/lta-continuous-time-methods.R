# Tables and methods of a continuous-time transition fit.

#' Names of the tables a continuous-time transition fit offers
#' @param fit A `multilpa_ct_lta` fit, or `NULL` for the tables of any fit.
#' @return A character vector; the first is the primary table. A fit has
#'   `"profiles"` when it holds continuous indicators, `"responses"` when it
#'   holds categorical ones and `"covariate_effects"` when its intensities
#'   depend on covariates.
#' @noRd
.lta_ct_tables <- function(fit = NULL) {
  any_fit <- is.null(fit)
  c("transitions", "intensities", "sojourn", "stationary", "initial",
    if (any_fit || length(fit$spec$continuous) > 0L) "profiles",
    if (any_fit || length(fit$spec$categorical) > 0L) "responses",
    if (any_fit || length(fit$spec$covariates) > 0L) "covariate_effects",
    "coefficients", "assignments", "posteriors", "entropy",
    "information_criteria", "fit", "starts",
    if (!is.null(fit[["data"]])) "data")
}

#' Covariance of the packed parameters of a continuous-time fit
#'
#' @param fit A `multilpa_ct_lta` fit.
#' @param type `"observed"` (inverse observed information), `"robust"` (the
#'   sandwich with the units as clusters) or `"opg"` (inverse outer product
#'   of the units' scores).
#' @return A named covariance matrix. Raises `latents_boundary_fit` when the
#'   fit is at a boundary, was not estimated, or its information is not
#'   positive definite.
#' @noRd
.lta_ct_vcov <- function(fit, type = c("observed", "robust", "opg")) {
  type <- match.arg(type)
  if (identical(fit$max_iter, 0L)) {
    stop(errorCondition(paste(
      "This fit was not estimated (`max_iter = 0`), so it has no covariance",
      "of its parameters."), class = "latents_boundary_fit", call = NULL))
  }
  if (isTRUE(fit$boundary) || is.null(fit$information)) {
    stop(errorCondition(paste(
      "This fit is at a boundary, or its observed information is not positive",
      "definite, so it has no Wald covariance."),
      class = "latents_boundary_fit", call = NULL))
  }
  bread <- .inference_invert(fit$information)
  if (!identical(type, "observed")) {
    .inference_require_rank(fit$unit_scores, paste(
      "%d units give scores of rank %d for %d parameters; the robust and",
      "outer-product covariances need at least as many units as parameters.",
      "Use the observed information."), formatted = TRUE)
  }
  meat <- crossprod(fit$unit_scores)
  covariance <- switch(type,
    observed = bread,
    robust = .inference_sandwich(bread, meat, fit$group_sample_size),
    opg = .inference_invert(meat))
  dimnames(covariance) <- list(names(fit$coefficients), names(fit$coefficients))
  covariance
}

#' Check the interval a transition table is asked for
#' @param interval The caller's value.
#' @return The interval; raises `latents_bad_argument` unless it is a single
#'   positive finite number.
#' @noRd
.lta_ct_check_interval <- function(interval) {
  .latents_require("`interval` must be a single positive finite number of time units" =
    is.numeric(interval) && length(interval) == 1L && is.finite(interval) &&
    interval > 0)
  interval
}

#' Where the intensities of a table are evaluated, from the covariates' means
#'
#' @param fit A `multilpa_ct_lta` fit.
#' @param covariates `NULL` (the covariates' means), or a named numeric
#'   vector of values of the columns of the covariate design
#'   (`names(fit$covariate_means)`); a column that is not named stays at its
#'   mean.
#' @return One number per design column: the value less the column's mean.
#'   Raises `latents_bad_argument` for a name the design does not have or a
#'   value that is not a finite number.
#' @noRd
.lta_ct_covariate_offset <- function(fit, covariates = NULL) {
  columns <- fit$spec$covariates
  offset <- stats::setNames(numeric(length(columns)), columns)
  if (is.null(covariates)) return(offset)
  values <- unlist(covariates)
  .latents_require(
    "`covariates` must be a named vector or list of finite numbers, one per covariate column" =
      is.numeric(values) && !is.null(names(values)) && all(nzchar(names(values))) &&
      all(is.finite(values)) && anyDuplicated(names(values)) == 0L)
  unknown <- setdiff(names(values), columns)
  if (length(unknown) > 0L) {
    stop(errorCondition(sprintf(
      "`covariates` names %s; the intensities of this fit depend on %s.",
      paste(sprintf("`%s`", unknown), collapse = ", "),
      if (length(columns) > 0L) paste(sprintf("`%s`", columns), collapse = ", ") else
        "no covariate"), class = "latents_bad_argument", call = NULL))
  }
  offset[names(values)] <- values - fit$covariate_means[names(values)]
  offset
}

#' The reported quantities that are functions of the packed parameters
#'
#' Transition probabilities over each `interval`, intensities, rates of
#' leaving, mean sojourn times and the stationary distribution (at the
#' covariates' means, or at `covariates`), initial probabilities, response
#' probabilities, means and variances.
#'
#' @param fit A `multilpa_ct_lta` fit.
#' @param interval Lengths of the intervals of the transition probabilities;
#'   the `"transition"` rows are by interval, then destination, then origin.
#' @param covariates As for `.lta_ct_covariate_offset()`.
#' @return A list with `layout`, a data frame with one row per quantity
#'   (`kind`, `profile`, `item` and `category` as positions, and `scale`, the
#'   scale its interval is formed on), and `transform`, a function of a
#'   packed vector returning the quantities in that order.
#' @noRd
.lta_ct_derived <- function(fit, interval = 1, covariates = NULL) {
  spec <- fit$spec
  offset <- .lta_ct_covariate_offset(fit, covariates)
  n_profiles <- spec$n_profiles
  profiles <- seq_len(n_profiles)
  d <- length(spec$continuous)
  rows <- function(kind, profile, item = NA_integer_, category = NA_integer_,
                   scale = "probability") {
    n_rows <- length(profile)
    data.frame(kind = rep(kind, n_rows), profile = profile,
               item = rep_len(item, n_rows), category = rep_len(category, n_rows),
               scale = rep(scale, n_rows))
  }
  layout <- do.call(rbind, c(
    list(rows("transition", rep(profiles, times = n_profiles * length(interval)),
              category = rep(rep(profiles, each = n_profiles),
                             times = length(interval))),
         rows("intensity", spec$moves[, 1L], category = spec$moves[, 2L],
              scale = "positive"),
         rows("leaving", profiles, scale = "positive"),
         rows("sojourn", profiles, scale = "positive"),
         rows("stationary", profiles),
         rows("initial", profiles)),
    lapply(seq_along(spec$categorical), function(item) {
      categories <- seq_len(spec$n_categories[item])
      rows("response", rep(profiles, times = length(categories)), item,
           rep(categories, each = n_profiles))
    }),
    list(rows("mean", rep(profiles, times = d), rep(seq_len(d), each = n_profiles),
              scale = "real"),
         rows("variance", rep(profiles, times = d), rep(seq_len(d), each = n_profiles),
              scale = "positive"))))
  transform <- function(theta) {
    parameters <- .lta_ct_unpack(theta, spec)
    log_rate <- parameters$intensity[, 1L] +
      drop(parameters$intensity[, -1L, drop = FALSE] %*% offset)
    rate <- exp(log_rate)
    leaving <- as.vector(rowsum(rate, spec$moves[, 1L], reorder = TRUE))
    # One row of the probabilities per interval, so the transpose is by
    # interval and then by cell.
    c(as.vector(t(.lta_ct_transition_probabilities(
        log_rate, n_profiles, interval, derivatives = FALSE)$probabilities)),
      rate, leaving, 1 / leaving,
      .lta_ct_stationary(.lta_ct_generator(log_rate, n_profiles)),
      parameters$initial,
      unlist(lapply(parameters$response_probabilities, as.vector)),
      as.vector(parameters$means), as.vector(parameters$variances))
  }
  list(layout = layout, transform = transform)
}

#' Estimates, standard errors and intervals of the reported quantities
#'
#' @param fit A `multilpa_ct_lta` fit.
#' @param level Confidence level.
#' @param vcov_type Covariance type, as for `.lta_ct_vcov()`.
#' @param interval Length of the interval of the transition probabilities.
#' @param covariates As for `.lta_ct_covariate_offset()`.
#' @return A list with `coefficients` (the packed parameters) and `derived`
#'   (the quantities of `.lta_ct_derived()`, delta method, beside their
#'   layout), each a data frame with `estimate`, `standard_error`,
#'   `statistic`, `p_value`, `conf_low` and `conf_high`. Standard errors are
#'   `NA` when the fit has no Wald covariance.
#' @noRd
.lta_ct_inference <- function(fit, level, vcov_type, interval = 1,
                              covariates = NULL) {
  derived <- .lta_ct_derived(fit, interval, covariates)
  theta <- fit$coefficients
  values <- derived$transform(unname(theta))
  available <- !isTRUE(fit$boundary) && !is.null(fit$information)
  covariance <- if (available) .lta_ct_vcov(fit, vcov_type)
  standard_error <- if (available) sqrt(diag(covariance)) else rep(NA_real_, length(theta))
  derived_error <- if (available) {
    .inference_delta_se(
      .inference_numeric_jacobian(derived$transform, unname(theta),
                                  scale = standard_error),
      covariance)
  } else rep(NA_real_, length(values))
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  list(coefficients = wald(theta, standard_error, rep("real", length(theta))),
       derived = cbind(derived$layout,
                       wald(values, derived_error, derived$layout$scale)))
}

#' Build one table of a continuous-time transition fit
#' @param fit A `multilpa_ct_lta` fit.
#' @param what Table name.
#' @param level,vcov_type Confidence level and covariance type of the tables
#'   that carry standard errors.
#' @param interval Lengths of the intervals of `"transitions"`.
#' @param covariates Where `"transitions"`, `"intensities"`, `"sojourn"` and
#'   `"stationary"` are evaluated, as for `.lta_ct_covariate_offset()`.
#' @param diagonal Whether `"intensities"` also has the diagonal of the
#'   intensity matrix.
#' @return A data frame.
#' @noRd
.lta_ct_table <- function(fit, what, level = 0.95, vcov_type = "observed",
                          interval = 1, covariates = NULL, diagonal = FALSE) {
  spec <- fit$spec
  n_profiles <- spec$n_profiles
  profiles <- seq_len(n_profiles)
  inference <- if (what %in% c("transitions", "intensities", "sojourn",
                               "stationary", "initial",
                               "responses", "profiles", "covariate_effects",
                               "coefficients")) {
    .lta_ct_inference(fit, level, vcov_type, interval, covariates)
  }
  measured <- c("standard_error", "conf_low", "conf_high")
  # The rows of one kind of derived quantity, the estimate under its name.
  derived <- function(kind, name) {
    cells <- inference$derived[inference$derived$kind == kind, , drop = FALSE]
    names(cells)[match("estimate", names(cells))] <- name
    cells
  }
  blocks <- .lta_ct_blocks(spec)
  n_moves <- nrow(spec$moves)
  switch(what,
    transitions = {
      # One row per move, by origin and then destination, as in the table of
      # the other transition fits; the cells are stored column by column.
      cells <- derived("transition", "probability")
      names(cells)[match(c("profile", "category"), names(cells))] <- c("from", "to")
      # The intervals stay in the order they were asked for.
      asked <- rep(seq_along(interval), each = n_profiles^2)
      cells <- cells[order(asked, cells$from, cells$to), ]
      data.frame(cells[c("from", "to")], interval = rep(interval, each = n_profiles^2),
                 cells[c("probability", measured)],
                 stable = cells$from == cells$to, row.names = NULL)
    },
    intensities = {
      cells <- derived("intensity", "intensity")
      names(cells)[match(c("profile", "category"), names(cells))] <- c("from", "to")
      cells <- cells[c("from", "to", "intensity", measured)]
      if (diagonal) {
        cells <- .lta_ct_with_diagonal(cells, derived("leaving", "intensity"))
      }
      data.frame(cells,
                 expected_steps = fit$transition_counts[cbind(cells$from, cells$to)],
                 row.names = NULL)
    },
    sojourn = data.frame(
      derived("sojourn", "mean_time")[c("profile", "mean_time", measured)],
      row.names = NULL),
    stationary = .lta_ct_stationary_table(
      derived("stationary", "probability")[c("profile", "probability", measured)]),
    initial = data.frame(
      derived("initial", "probability")[c("profile", "probability", measured)],
      prevalence = unname(colMeans(
        fit$subject_posteriors[fit$informative, , drop = FALSE])), row.names = NULL),
    responses = {
      table <- derived("response", "probability")
      table <- table[order(table$item, table$category, table$profile), ]
      data.frame(profile = table$profile, indicator = spec$categorical[table$item],
                 category = vapply(seq_len(nrow(table)), function(row) {
                   fit$categorical_levels[[table$item[row]]][table$category[row]]
                 }, character(1)),
                 table[c("probability", measured)], row.names = NULL)
    },
    profiles = {
      table <- derived("mean", "mean")
      spread <- derived("variance", "variance")
      data.frame(profile = table$profile, indicator = spec$continuous[table$item],
                 table[c("mean", measured)], variance = spread$variance,
                 variance_standard_error = spread$standard_error, row.names = NULL)
    },
    covariate_effects = {
      slopes <- blocks$intensity[-seq_len(n_moves)]
      cells <- inference$coefficients[slopes, , drop = FALSE]
      data.frame(from = rep(spec$moves[, 1L], times = length(spec$covariates)),
                 to = rep(spec$moves[, 2L], times = length(spec$covariates)),
                 covariate = rep(spec$covariates, each = n_moves),
                 cells, hazard_ratio = exp(cells$estimate),
                 hazard_ratio_low = exp(cells$conf_low),
                 hazard_ratio_high = exp(cells$conf_high), row.names = NULL)
    },
    coefficients = data.frame(
      parameter = names(fit$coefficients),
      block = rep(c("mean", "variance", "response", "initial", "intensity"),
                  c(length(blocks$means), length(blocks$variances),
                    length(unlist(blocks$responses)), length(blocks$initial),
                    length(blocks$intensity))),
      inference$coefficients, row.names = NULL),
    assignments = {
      modal <- cbind(seq_len(fit$n_observations), fit$subject_profiles)
      added <- stats::setNames(
        data.frame(fit$subject_profiles, 1 - fit$subject_posteriors[modal],
                   unname(fit$subject_posteriors), row.names = NULL),
        c("profile", "uncertainty", paste0("posterior_profile_", profiles)))
      frame <- .latents_joinable_data(fit, names(added)) %||% stats::setNames(
        data.frame(fit$group_values[fit$group_index], fit$time_values),
        c(fit$id, fit$time))
      .latents_unmark_data(cbind(frame, added))
    },
    posteriors = data.frame(
      row = rep(seq_len(fit$n_observations), times = n_profiles),
      group = rep(fit$group_index, times = n_profiles),
      profile = rep(profiles, each = fit$n_observations),
      posterior = as.vector(fit$subject_posteriors),
      modal = rep(fit$subject_profiles, times = n_profiles) ==
        rep(profiles, each = fit$n_observations)),
    entropy = {
      # The rows that observe an indicator, as the fit counts them.
      classified <- fit$subject_posteriors[fit$informative, , drop = FALSE]
      entropy_sum <- -sum(ifelse(classified > 0, classified * log(classified), 0))
      data.frame(level = "individuals", n_classes = n_profiles,
                 n_units = nrow(classified), entropy_sum = entropy_sum,
                 relative_entropy = 1 - entropy_sum / (nrow(classified) * log(n_profiles)))
    },
    information_criteria = data.frame(
      log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
      aic = fit$aic, bic_groups = fit$bic, bic_individual = fit$bic_individual),
    fit = data.frame(
      n_profiles = n_profiles, log_likelihood = fit$log_likelihood,
      n_parameters = fit$n_parameters, aic = fit$aic, bic = fit$bic,
      bic_individual = fit$bic_individual, n_groups = fit$group_sample_size,
      n_observations = fit$n_informative, n_occasions = fit$n_occasions,
      median_gap = fit$median_gap, converged = fit$converged,
      boundary = fit$boundary, n_best_replicated = fit$n_best_replicated,
      max_score = fit$max_score),
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' @noRd
#' @export
get_results.multilpa_ct_lta <- function(x, what = "transitions", level = 0.95,
                                        vcov_type = c("observed", "robust", "opg"),
                                        ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .lta_ct_tables(x))
  extra <- list(...)
  .multilpa_check_table_arguments(what, c(
    if (what %in% c("transitions", "all")) "interval",
    if (what %in% c("transitions", "intensities", "sojourn", "stationary", "all")) {
      "covariates"
    },
    if (identical(what, "intensities")) "diagonal"),
    extra)
  interval <- .lta_ct_check_intervals(extra$interval %||% 1)
  diagonal <- extra$diagonal %||% FALSE
  .latents_require("`diagonal` must be `TRUE` or `FALSE`" =
                     isTRUE(diagonal) || isFALSE(diagonal))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.lta_ct_tables(x), function(name) {
      .lta_ct_table(x, name, level, vcov_type, interval, extra$covariates)
    }), .lta_ct_tables(x)))
  }
  .lta_ct_table(x, what, level, vcov_type, interval, extra$covariates, diagonal)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.multilpa_ct_lta <- function(x, row.names = NULL, optional = FALSE,
                                          what = "transitions", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.multilpa_ct_lta(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
print.multilpa_ct_lta <- function(x, ...) {
  gaps <- x$design$gaps
  cat(sprintf(paste0(
    "Continuous-time latent transition model: %d profiles%s\n",
    "%d groups, %d observations, gaps from %.4g to %.4g (median %.4g); ",
    "log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s\n"),
    x$n_profiles,
    if (length(x$spec$covariates) > 0L) " (intensities on covariates)" else "",
    x$group_sample_size, x$n_informative, min(gaps, na.rm = TRUE), max(gaps, na.rm = TRUE),
    x$median_gap, x$log_likelihood, x$n_parameters, x$bic,
    if (x$converged) "yes" else "no"))
  cat(paste("Tables: get_results(x, what = ), e.g. \"transitions\" (with",
            "`interval = `), \"intensities\", \"sojourn\", \"stationary\";",
            "summary(x).\n"))
  invisible(x)
}

#' Summary of a continuous-time transition fit
#'
#' @param object A `multilpa_ct_lta` fit.
#' @param ... `level` and `vcov_type`, for the tables with standard errors,
#'   `interval`, for the transition probabilities, and `covariates`, for the
#'   values the intensities are evaluated at; anything else raises
#'   `latents_bad_argument`.
#' @return A `summary_multilpa_ct_lta` object holding every table of the fit.
#' @noRd
#' @export
summary.multilpa_ct_lta <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type", "interval", "covariates")))],
    "summary()", paste("A continuous-time transition fit's summary takes `level`,",
                       "`vcov_type`, `interval` and `covariates`."))
  structure(list(
    n_profiles = object$n_profiles, n_groups = object$group_sample_size,
    n_observations = object$n_informative, n_occasions = object$n_occasions,
    n_parameters = object$n_parameters, log_likelihood = object$log_likelihood,
    aic = object$aic, bic = object$bic, bic_individual = object$bic_individual,
    converged = object$converged, boundary = object$boundary,
    median_gap = object$median_gap,
    tables = do.call(get_results.multilpa_ct_lta, c(list(object, "all"), extra))),
    class = "summary_multilpa_ct_lta")
}

#' @noRd
#' @export
print.summary_multilpa_ct_lta <- function(x, digits = NULL, rows = 10L, ...) {
  .latents_require("`x` must be a `summary_multilpa_ct_lta` object" =
                     inherits(x, "summary_multilpa_ct_lta"))
  .multilpa_check_print_arguments(digits, rows)
  cat(sprintf("Continuous-time latent transition model: %d profiles\n", x$n_profiles))
  cat(sprintf("Observations: %d; groups: %d; up to %d occasions; median gap %.4g\n",
              x$n_observations, x$n_groups, x$n_occasions, x$median_gap))
  cat(sprintf("Parameters: %d; converged: %s\n", x$n_parameters, x$converged))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f\nBIC (groups): %.3f; BIC (individuals): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  if (!isTRUE(x$converged)) cat("WARNING: the fit did not converge.\n")
  if (isTRUE(x$boundary)) cat("WARNING: the fit is at a boundary.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_multilpa_ct_lta <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_multilpa_ct_lta <- function(x, row.names = NULL,
                                                  optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.multilpa_ct_lta <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.multilpa_ct_lta <- function(object, type = c("observed", "robust", "opg"), ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .lta_ct_vcov(object, .latents_match_formal(type))
}

#' @noRd
#' @export
logLik.multilpa_ct_lta <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$group_sample_size, class = "logLik")
}

#' @noRd
#' @export
nobs.multilpa_ct_lta <- function(object, ...) object$group_sample_size

#' @noRd
#' @param interval Length of the interval of the transition probabilities.
#' @param covariates Covariate values the intensities are evaluated at.
#' @export
plot.multilpa_ct_lta <- function(x, main = NULL, subtitle = NULL, interval = 1,
                                 covariates = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  frame <- .lta_ct_table(x, "transitions", interval = .lta_ct_check_interval(interval),
                         covariates = covariates)
  frame$from <- factor(frame$from)
  frame$to <- factor(frame$to)
  # The same white-to-blue probability ramp and legible ink as the other
  # transition fits' view; every cell carries its probability as text.
  frame$text_colour <- .gg_ink(.gg_probability_fill(frame$probability))
  ggplot2::ggplot(frame, ggplot2::aes(x = to, y = from, fill = probability)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", probability),
                                    colour = text_colour), size = 3.2) +
    ggplot2::scale_colour_identity() +
    .gg_probability_scale("Probability") +
    .gg_theme() +
    ggplot2::labs(x = "To", y = "From") +
    .gg_titles(main, subtitle, "Transition probabilities",
               sprintf("Over an interval of %s time units", format(interval)), NULL)
}
