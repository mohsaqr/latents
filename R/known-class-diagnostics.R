# diagnostics() of a fit with known classes (R/known-class.R).
#
# A unit's posterior over the profiles given its indicators and its known
# class, P(k | y_i, g_i), is the posterior of the single-level view of its
# known class at the joint estimates (the fit's `views`): the view has that
# class's profile sizes and the joint measurement. Classification quality and
# local independence are therefore read from the views, one known class at a
# time, and the overall rows (`known_class` NA) pool the units' posteriors.
# Under `invariance = "none"` profile k of one known class is not profile k of
# another, so the class-by-class tables are not pooled there; the entropy,
# a property of each unit's posterior, is.

#' `diagnostics()` of a known-class fit
#' @param x A `multilpa_known_class` fit.
#' @param data,plots,by The caller's arguments.
#' @param extra `list(...)` as `diagnostics()` received it.
#' @return A `multilpa_diagnostics` object.
#' @noRd
.latents_known_diagnostics_verb <- function(x, data, plots, by, extra) {
  .latents_require("`plots` must be TRUE or FALSE" = isTRUE(plots) || isFALSE(plots))
  .multilpa_reject_extra_arguments(
    extra, "diagnostics()",
    paste("The only argument of a gathered table it forwards is `by`;",
          "call get_results() for that table directly for anything else."))
  if (!is.null(data)) {
    stop(errorCondition(paste(
      "A fit with known classes carries its data; call diagnostics(x) without",
      "`data`."), class = "latents_bad_argument", call = NULL))
  }
  by <- .latents_match_arg(by, c("profile", "overall"), "by")
  result <- .latents_known_diagnostics(x, by)
  result$fit <- x
  class(result) <- "multilpa_diagnostics"
  if (isTRUE(plots)) {
    message(paste("A fit with known classes has no classification plots;",
                  "plot() of the fit draws its profiles in every known class."))
  }
  result
}

#' The diagnostics of a known-class fit
#'
#' @param x A `multilpa_known_class` fit.
#' @param by `"profile"` or `"overall"`, for the bivariate residuals.
#' @return The fields of a `multilpa_diagnostics` object (without its class),
#'   every table with a leading `known_class` column.
#' @noRd
.latents_known_diagnostics <- function(x, by) {
  levels <- x$known_class$levels
  views <- x$views
  tagged <- function(table, label) {
    if (is.null(table)) return(NULL)
    cbind(data.frame(known_class = rep(label, nrow(table)), stringsAsFactors = FALSE),
          table)
  }
  stacked <- function(build) {
    do.call(rbind, lapply(seq_along(views), function(class) {
      tagged(build(views[[class]]), levels[[class]])
    }))
  }
  posteriors <- lapply(views, function(view) {
    .multilpa_posterior_levels(view, "individuals")$individuals
  })
  pooled <- do.call(rbind, posteriors)
  shared <- !identical(x$invariance, "none")
  overall_entropy <- data.frame(
    level = "individuals", n_classes = ncol(pooled), n_units = nrow(pooled),
    entropy_sum = .multilpa_entropy_sum(pooled, NULL),
    relative_entropy = .multilpa_relative_entropy(pooled, NULL))
  stopifnot("the pooled entropy is the fit's" =
              isTRUE(all.equal(overall_entropy$entropy_sum, x$entropy_sum,
                               tolerance = 1e-10)))
  entropy <- rbind(tagged(overall_entropy, NA_character_), stacked(function(view) {
    table <- .multilpa_entropy_table(view)
    table[table$level == "individuals", , drop = FALSE]
  }))
  classification <- rbind(
    if (shared) tagged(.multilpa_classification_summary(pooled, "individuals"),
                       NA_character_),
    stacked(function(view) .multilpa_classification_table(view, "individuals")))
  average_posteriors <- rbind(
    if (shared) tagged(.multilpa_average_posterior_rows(pooled, "individuals"),
                       NA_character_),
    stacked(function(view) .multilpa_average_posteriors(view, "individuals")))
  residuals <- .latents_known_residuals(x, by)
  replication <- .latents_known_replication(x)
  row.names(entropy) <- row.names(classification) <- NULL
  row.names(average_posteriors) <- NULL
  list(entropy = entropy, classification = classification,
       average_posteriors = average_posteriors, residuals = residuals,
       replication = replication,
       checks = .latents_known_checks(x, entropy, residuals))
}

#' The bivariate residuals in every known class
#'
#' Each known class's residuals are its view's: the pairs observed in that
#' class against those its profiles imply. The tests of all known classes
#' are one family, so the Benjamini-Hochberg adjustment runs over all of them.
#' @param x A known-class fit.
#' @param by `"profile"` or `"overall"`.
#' @return The residual table with a leading `known_class` column, worst pair
#'   first.
#' @noRd
.latents_known_residuals <- function(x, by) {
  levels <- x$known_class$levels
  table <- do.call(rbind, lapply(seq_along(x$views), function(class) {
    rows <- .multilpa_bivariate_residuals(x$views[[class]], by = by, adjust = "none")
    cbind(data.frame(known_class = rep(levels[[class]], nrow(rows)),
                     stringsAsFactors = FALSE), rows)
  }))
  table <- table[order(-abs(table$residual), match(table$known_class, levels),
                       table$indicator_1, table$indicator_2, table$profile), , drop = FALSE]
  table$p_adjusted <- stats::p.adjust(table$p_value, method = "BH")
  row.names(table) <- NULL
  table
}

#' The estimation record that the checks read, per estimating fit
#'
#' `"full"` and `"measurement"` are estimated as one fit, whose starts and
#' convergence are the model's; `"none"` as a separate fit per known class;
#' `"means"` by its own algorithm, whose record the fit carries. Bounds are
#' read from the views, which hold every known class's parameters.
#' @param x A known-class fit.
#' @return A named list of fits or fit-like lists, named by known class, or
#'   with one unnamed element for the joint estimation.
#' @noRd
.latents_known_estimation_records <- function(x) {
  switch(x$invariance,
    none = stats::setNames(x$estimation, x$known_class$levels),
    means = list(list(
      converged = x$converged, starts = x$starts, n_best_replicated = x$n_best_replicated,
      log_likelihood = x$log_likelihood,
      boundary = any(vapply(x$views, .latents_boundary_active, logical(1))),
      small_classes = any(vapply(x$views, function(view) isTRUE(view$small_classes),
                                 logical(1))))),
    list(x$estimation[[1L]]))
}

#' The replication of the best log likelihood
#' @param x A known-class fit.
#' @return The replication table with a leading `known_class` column: one row
#'   per known class under `"none"`, one row (`known_class` NA) otherwise,
#'   whose log likelihood is the model's.
#' @noRd
.latents_known_replication <- function(x) {
  records <- .latents_known_estimation_records(x)
  labels <- names(records) %||% NA_character_
  table <- do.call(rbind, lapply(seq_along(records), function(index) {
    cbind(data.frame(known_class = labels[[index]], stringsAsFactors = FALSE),
          .multilpa_replication_table(records[[index]]))
  }))
  if (!identical(x$invariance, "none")) table$log_likelihood <- x$log_likelihood
  table
}

#' The checks of a known-class fit
#'
#' Estimation (per separate fit under `"none"`), class sizes and
#' classification per known class with the pooled relative entropy, local
#' independence per known class from the jointly adjusted residuals, and the
#' model's log likelihood.
#' @param x A known-class fit.
#' @param entropy The entropy table of `.latents_known_diagnostics()`.
#' @param residuals Its residual table.
#' @return The checks table with a leading `known_class` column.
#' @noRd
.latents_known_checks <- function(x, entropy, residuals) {
  levels <- x$known_class$levels
  tagged <- function(table, label) {
    cbind(data.frame(known_class = rep(label, nrow(table)), stringsAsFactors = FALSE),
          table)
  }
  records <- .latents_known_estimation_records(x)
  labels <- names(records) %||% NA_character_
  estimation <- do.call(rbind, lapply(seq_along(records), function(index) {
    tagged(.latents_estimation_checks(records[[index]]), labels[[index]])
  }))
  pooled <- entropy[is.na(entropy$known_class), , drop = FALSE]
  overall <- tagged(.latents_check_row(
    "Classification", "relative entropy", "individuals",
    value = pooled$relative_entropy, display = sprintf("%.3f", pooled$relative_entropy),
    status = "info", detail = "all units, each given its known class",
    reference = .latents_check_references[["entropy"]]), NA_character_)
  per_class <- do.call(rbind, lapply(seq_along(x$views), function(class) {
    view <- x$views[[class]]
    own <- entropy$relative_entropy[entropy$known_class %in% levels[[class]]]
    residual_rows <- residuals[residuals$known_class == levels[[class]], -1L, drop = FALSE]
    tagged(rbind(
      .latents_level_checks(view, "individuals", x$n_profiles, own),
      .latents_residual_checks(residual_rows, "no indicator pairs")), levels[[class]])
  }))
  criteria <- .latents_known_criteria(x)
  information <- tagged(.latents_check_row(
    "Information", "log likelihood, parameters, BIC", value = x$log_likelihood,
    display = sprintf("%.2f, %d, %.2f", x$log_likelihood, x$n_parameters, criteria$bic),
    status = "info",
    detail = "meaningful only against other models: compare_models()"), NA_character_)
  checks <- rbind(estimation, overall, per_class, information)
  domains <- c("Estimation", "Class size", "Classification", "Local independence",
               "Information")
  checks <- checks[order(match(checks$domain, domains), seq_len(nrow(checks))), ,
                   drop = FALSE]
  row.names(checks) <- NULL
  checks
}
