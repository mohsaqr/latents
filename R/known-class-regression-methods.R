# Methods of a known-class mixture regression (R/known-class-regression.R):
# tables, printing, plots and comparison.
#
# Every table of a known class's view is stacked over the known classes with
# a leading `known_class` column; under `invariance = "none"` each known
# class is a separate mixture, so class 1 of one known class is not class 1
# of another. The views carry the joint model's covariance of the estimates,
# so their standard errors are the known-class model's.

#' Known classes in mixture regressions and growth mixtures
#'
#' @name known-classes-mixture
#' @description
#' `mixture_regression(known_class = )` fits a mixture regression or a
#' growth mixture in several observed groups at once, the multiple-group
#' mixture of Mplus's `KNOWNCLASS` option (User's Guide example 8.8): every
#' unit of `id` belongs to one known class `h`, taken from a column of the
#' data, and to one of the latent classes `k`, which are crossed with the
#' known classes.
#'
#' The likelihood of unit `i` of known class `h` with membership covariates
#' `w_i` is
#'
#' \deqn{L_i = P(h) \sum_k P(k \mid h, w_i) f(y_i \mid k, h),}
#'
#' where `P(h)` is the known class's observed proportion and
#' `P(k | h, w)` a multinomial logit with a known-class intercept (Mplus's
#' `c ON cg`). As in Mplus, the reported log likelihood includes the known
#' classes' own term \eqn{\sum_h n_h \log(n_h / n)} and the parameter count
#' their `H - 1` logits, so it is Mplus's; without that term it is the
#' likelihood of a model with the known class as a covariate of the latent
#' classes (Latent GOLD's, for example).
#'
#' @details
#' `invariance` says what the known classes share:
#'
#' * `"measurement"` (default): the class-specific regressions (the
#'   trajectories of a growth mixture), residual variances and random-effect
#'   covariances are the same in every known class; the class sizes differ.
#' * `"full"`: the class sizes are the same too; the model is the plain fit
#'   plus the known classes' term.
#' * `"variances"`: the class-specific coefficients (trajectories) are free
#'   in every known-by-latent class pattern; the coefficients named in
#'   `common`, the residual variances and the random-effect covariance stay
#'   shared. With `random_covariance = "equal"` and `variance = "occasion"`
#'   this is Mplus example 8.8.
#' * `"none"`: a separate mixture in every known class, fitted one known
#'   class at a time to that class's part of the model built on all the
#'   data (the same design, spline knots included, outcome categories,
#'   censoring bounds and seed as every other level).
#'
#' The levels are nested in this order, from `"full"` to `"none"`.
#'
#' Classes are ordered by size: under `"none"` within each known class, so
#' class 1 of one known class is not class 1 of another (the plot says so);
#' otherwise over all units, and class `k` of every known class is one class
#' only through what the known classes share. Under `"variances"` with no
#' class-specific shared parameter (residual variances, random-effect
#' covariance and membership effects all equal across classes) the classes
#' of each known class can be permuted without changing the likelihood, so
#' read their numbers within a known class. `smallest_share` in `"fit"` is
#' the smallest class of any known class.
#'
#' Every unit's known class must be the same at all its rows, and every
#' known class needs more units than latent classes. `known_class` needs `id`
#' with `class_level = "group"`, and is not combined with `cluster`,
#' `n_group_classes` above 1, `weights`, `residual_correlation` or
#' `group_membership`; `"variances"` is not available for the ordinal
#' family. Under `"variances"` and `"none"` every known class must observe
#' every column of the class-specific design (and, under `"none"`, of
#' `common` and `membership`), every outcome category and every occasion of
#' occasion-specific variances. The known-class column may not appear in
#' the model's formulas.
#'
#' The result, a `latents_known_mixture`, is read with [get_results()]:
#' `"fit"` (log likelihood with the known classes' term, parameters, AIC,
#' BIC with the number of units, entropy), `"known_classes"` (units and
#' proportion of each known class) and every table of the fit without known
#' classes, stacked over the known classes with a leading `known_class`
#' column: for a growth mixture `"coefficients"`, `"classes"`, `"random"`,
#' `"membership"`, `"trajectories"`, `"random_effects"`, `"individual"` and
#' `"assignments"`, whose `row` is the row of `data`. Each known class's
#' table is read at the joint estimates and carries the joint model's
#' standard errors. Under `"none"`, `"known_classes"` also has each known
#' class's `n_best_replicated`, the starts of its own search that reached
#' its best log likelihood (`"fit"` has the fewest). `print()`, `summary()`,
#' `logLik()`, `nobs()` (units), `as.data.frame()` (the coefficients) and
#' `plot()` (the trajectories, one panel per known class) complete it.
#' `coef()` and `vcov()` (`type =`) give the fitted model's estimates: the
#' crossed model's, or under `"none"` each known class's (`known_<level>.`
#' names, block-diagonal covariance); the known classes' `H - 1` logits are
#' their observed proportions. [compare_models()] compares fits of the same
#' persons, in the same known classes, with the same outcomes
#' (`latents_incomparable_models` otherwise) on their information criteria,
#' and with `test = "lrt"` each invariance level against the more restricted
#' one listed before it, when the two differ only in `invariance`: the same
#' number of classes, settings and designs in every known class
#' (`latents_bad_nesting` otherwise). [enumerate_regressions()] does not
#' take `known_class`; fit each number of classes and compare them.
#'
#' Refusals: `known_class` without `id` and `class_level = "group"`, with an
#' option above, or an unknown `invariance` (`latents_bad_argument`); a
#' known class that varies within a unit, has too few fitted units, misses
#' a design column, category or occasion as above, or a column used in the
#' formulas (`latents_bad_data`).
#'
#' @references
#' Clogg, C. C., & Goodman, L. A. (1985). Simultaneous latent structure
#' analysis in several groups. Sociological Methodology, 15, 81-110.
#'
#' Muthén, L. K., & Muthén, B. O. (1998-2017). Mplus User's Guide (8th ed.),
#' example 8.8. Muthén & Muthén.
#'
#' @seealso [mixture_regression()]; [lpa()] and [lca()] for known classes in
#'   latent profile and class models; [lta()] for them in latent transition
#'   models.
#'
#' @examples
#' set.seed(2)
#' persons <- 120
#' long <- expand.grid(time = 0:3, id = seq_len(persons))
#' school <- sample(c("north", "south"), persons, replace = TRUE)
#' rising <- stats::runif(persons) < ifelse(school == "north", 0.7, 0.3)
#' long$school <- school[long$id]
#' long$score <- ifelse(rising[long$id], 1 + 0.8 * long$time, 3 - 0.3 * long$time) +
#'   stats::rnorm(nrow(long), sd = 0.6)
#' fit <- mixture_regression(score ~ time, long, n_classes = 2, id = "id",
#'                           class_level = "group", known_class = "school",
#'                           n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "classes")
#' get_results(fit, "known_classes")
NULL

#' The tables of a view that a known-class fit stacks
#' @param x A `latents_known_mixture` fit.
#' @return A character vector.
#' @noRd
.mixture_known_view_tables <- function(x) {
  view <- x$views[[1L]]
  if (isTRUE(x$growth)) {
    return(setdiff(.growth_tables(view), c("fit", "starts", "defaults")))
  }
  c("coefficients", "classes", "membership",
    if (.mixture_zero_inflated(x$family)) "inflation",
    "assignments", "groups", "fitted", "classification")
}

#' Every table of a known-class fit
#' @param x A `latents_known_mixture` fit.
#' @return A character vector.
#' @noRd
.mixture_known_tables <- function(x) {
  c("fit", "known_classes", .mixture_known_view_tables(x), "starts")
}

#' Stack one view table over the known classes
#'
#' @param x A `latents_known_mixture` fit.
#' @param views The views to read (with their inference).
#' @param build A function of a view returning a result table.
#' @return The stacked result table, with a leading `known_class` column and
#'   unit-level rows in the order of the persons.
#' @noRd
.mixture_known_stack <- function(x, views, build) {
  tables <- lapply(views, build)
  first <- tables[[1L]]
  pieces <- lapply(seq_along(tables), function(h) {
    table <- tables[[h]]
    class(table) <- setdiff(class(table), "latents_table")
    attributes(table)[c("level", "title", "display", "card")] <- NULL
    cbind(data.frame(known_class = rep(x$known_class$levels[[h]], nrow(table)),
                     stringsAsFactors = FALSE), table)
  })
  result <- do.call(rbind, pieces)
  identifier <- .mixture_output_identifiers(views[[1L]]$spec)$id
  if (!is.null(identifier) && identifier %in% names(result)) {
    persons <- sort(unlist(lapply(views, function(view) view$spec$group_levels)))
    result <- result[order(match(result[[identifier]], persons), seq_len(nrow(result))), ,
                     drop = FALSE]
  }
  display <- attr(first, "display")
  if (!is.null(display)) {
    display <- c(list(.latents_column("Known class", "known_class", "label")), display)
  }
  .latents_table(result, attr(first, "level"), attr(first, "title"), display)
}

#' `"fit"`: one row for the known-class model
#' @param x A `latents_known_mixture` fit.
#' @return A result table.
#' @noRd
.mixture_known_fit_table <- function(x) {
  posteriors <- lapply(x$views, function(view) .trajectory_view(view)$posterior)
  posterior <- do.call(rbind, posteriors)
  entropy_sum <- -sum(posterior * log(pmax(posterior, .Machine$double.xmin)))
  n <- x$n_persons
  q <- x$n_parameters
  log_likelihood <- x$log_likelihood
  # The smallest latent class of any known class: pooled shares would hide a
  # class that is small in one known class only.
  shares <- unlist(lapply(posteriors, function(part) colSums(part) / nrow(part)))
  table <- data.frame(
    n_classes = x$n_classes, known_class = x$known_class$variable,
    n_known_classes = length(x$known_class$levels), invariance = x$invariance,
    n_persons = n, n_observations = x$n_observations, n_parameters = q,
    log_likelihood = log_likelihood, known_log_likelihood = x$known_log_likelihood,
    aic = -2 * log_likelihood + 2 * q,
    bic = -2 * log_likelihood + log(n) * q,
    sabic = -2 * log_likelihood + log((n + 2) / 24) * q,
    icl = -2 * log_likelihood + log(n) * q + 2 * entropy_sum,
    entropy = if (ncol(posterior) > 1L) 1 - entropy_sum / (n * log(ncol(posterior))) else
      NA_real_,
    smallest_share = min(shares), converged = isTRUE(x$converged),
    n_best_replicated = x$n_best_replicated, stringsAsFactors = FALSE)
  column <- .latents_column
  result <- .latents_table(table, title = "Model fit, known classes", display = list(
    column("Classes", "n_classes", "integer"), column("Known class", "known_class", "text"),
    column("Known classes", "n_known_classes", "integer"),
    column("Invariance", "invariance", "text"), column("Persons", "n_persons", "integer"),
    column("Observations", "n_observations", "integer"),
    column("Parameters", "n_parameters", "integer"),
    column("Log likelihood", "log_likelihood"),
    column("Known classes' term", "known_log_likelihood"), column("AIC", "aic"),
    column("BIC", "bic"), column("SABIC", "sabic"), column("ICL", "icl"),
    column("Entropy", "entropy", "share"),
    column("Smallest class", "smallest_share", "percent"),
    column("Converged", "converged", "logical")))
  attr(result, "card") <- TRUE
  result
}

#' `"known_classes"`: the known classes and their persons
#' @param x A `latents_known_mixture` fit.
#' @return A result table.
#' @noRd
.mixture_known_class_table <- function(x) {
  column <- .latents_column
  table <- data.frame(known_class = x$known_class$levels,
                      n_persons = unname(x$known_class$counts),
                      proportion = unname(x$known_class$proportions),
                      stringsAsFactors = FALSE)
  display <- list(column("Known class", "known_class", "label"),
                  column("Persons", "n_persons", "integer"),
                  column("Proportion", "proportion", "share"))
  # Separate fits (invariance "none") each have their own search.
  replicated <- x$known_class$n_best_replicated
  if (!is.null(replicated)) {
    table$n_best_replicated <- unname(replicated)
    display <- c(display, list(column("Best LL starts", "n_best_replicated", "integer")))
  }
  .latents_table(table, title = sprintf("Known classes of `%s`", x$known_class$variable),
                 display = display)
}

#' Build one table of a known-class fit by name
#' @param x A `latents_known_mixture` fit.
#' @param what The table's name.
#' @param level Confidence level.
#' @param vcov_type `NULL` or the covariance type.
#' @param time The time variable of the trajectory tables, or `NULL`.
#' @return A result table.
#' @noRd
.mixture_known_table <- function(x, what, level = 0.95, vcov_type = NULL, time = NULL) {
  switch(what,
    fit = .mixture_known_fit_table(x),
    known_classes = .mixture_known_class_table(x),
    starts = .latents_table(x$starts, title = "Starts"),
    {
      separate <- identical(x$invariance, "none")
      views <- .mixture_known_inferred_views(x, if (separate) NULL else vcov_type)
      # A separate fit's own covariance is the model's; it takes `vcov_type`.
      passed <- if (separate) vcov_type else NULL
      .mixture_known_stack(x, views, function(view) {
        if (isTRUE(x$growth)) .growth_table(view, what, level, passed, time) else
          .mixture_table(view, what, level, passed)
      })
    })
}

#' @noRd
#' @export
get_results.latents_known_mixture <- function(x, what = "coefficients", level = 0.95,
                                              vcov_type = NULL, time = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A known-class mixture regression's tables take `level`, `vcov_type` and,",
    "for the trajectory tables, `time`."))
  tables <- .mixture_known_tables(x)
  what <- .multilpa_match_table(what, tables)
  .mixture_require_level(level)
  if (identical(what, "all")) {
    return(stats::setNames(lapply(tables, function(name) {
      .mixture_known_table(x, name, level, vcov_type, time)
    }), tables))
  }
  .mixture_known_table(x, what, level, vcov_type, time)
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.latents_known_mixture <- function(x, row.names = NULL, optional = FALSE,
                                                what = "coefficients", level = 0.95,
                                                vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "as.data.frame()", paste(
    "It takes `what`, `level` and `vcov_type`; get_results(x, what = ) has",
    "every table and its arguments."))
  get_results.latents_known_mixture(x, what = what, level = level, vcov_type = vcov_type)
}

#' @noRd
#' @export
logLik.latents_known_mixture <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_persons,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_known_mixture <- function(object, ...) object$n_persons

#' What each invariance level holds equal across the known classes
#' @param invariance The level.
#' @return A phrase.
#' @noRd
.mixture_known_phrase <- function(invariance) {
  switch(invariance,
    full = "class shares and trajectories equal across known classes",
    measurement = "trajectories equal across known classes, class shares free",
    variances = paste("variances and common coefficients equal across known classes;",
                      "class shares and class coefficients free"),
    none = "nothing equal: a separate mixture in each known class")
}

#' @noRd
#' @export
print.latents_known_mixture <- function(x, digits = 4L, ...) {
  kind <- if (isTRUE(x$growth)) "Growth mixture" else "Mixture regression"
  cat(sprintf("%s with known classes: %d classes, %d known classes of `%s` (%s)\n",
              kind, x$n_classes, length(x$known_class$levels), x$known_class$variable,
              paste(x$known_class$levels, collapse = ", ")))
  cat(sprintf("%d persons, %d observations; invariance \"%s\": %s\n", x$n_persons,
              x$n_observations, x$invariance, .mixture_known_phrase(x$invariance)))
  fit <- .mixture_known_fit_table(x)
  cat(sprintf(paste("Log likelihood: %.3f (known classes' own term %.3f included) |",
                    "parameters: %d\n"), fit$log_likelihood, fit$known_log_likelihood,
              fit$n_parameters))
  replicated <- x$known_class$n_best_replicated
  starts <- if (is.null(replicated)) sprintf("%d start(s)", fit$n_best_replicated) else
    sprintf("%s start(s) in each known class (%s)", paste(replicated, collapse = ", "),
            paste(names(replicated), collapse = ", "))
  cat(sprintf("AIC: %.3f | BIC: %.3f | entropy %.3f | %s | best log likelihood reached by %s\n",
              fit$aic, fit$bic, fit$entropy,
              if (fit$converged) "converged" else "NOT converged", starts))
  if (identical(x$invariance, "none")) {
    cat("Classes are numbered by size within each known class; class k of one known class is not class k of another.\n")
  }
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nEvery table: get_results(x, what = ), or get_results(x, \"all\"); plot(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_known_mixture <- function(object, level = 0.95, vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- intersect(c("fit", "known_classes", "classes", "coefficients", "random",
                        "residual_variances", "membership", "inflation"),
                      .mixture_known_tables(object))
  structure(stats::setNames(lapply(tables, function(name) {
    .mixture_known_table(object, name, level, vcov_type)
  }), tables), class = "summary_latents_known_mixture")
}

#' @noRd
#' @export
print.summary_latents_known_mixture <- function(x, ...) {
  invisible(lapply(x, function(table) {
    print(table)
    cat("\n")
  }))
  invisible(x)
}

#' @noRd
#' @export
plot.latents_known_mixture <- function(x, time = NULL, level = 0.95, main = NULL,
                                       subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  .mixture_require_level(level)
  if (identical(x$family, "nominal")) .trajectory_refuse_nominal()
  views <- .mixture_known_inferred_views(x)
  bands <- .mixture_known_stack(x, views, function(view) {
    .growth_trajectory_table(view, level, .trajectory_inference(view), time)
  })
  time <- names(bands)[3L]
  bands$trajectory_time <- bands[[time]]
  bands$known_class <- factor(bands$known_class, levels = x$known_class$levels)
  n_classes <- length(unique(bands$class))
  bands$class_label <- factor(sub("^class_", "Class ", bands$class),
                              levels = sprintf("Class %d", seq_len(n_classes)))
  palette <- rep_len(.gg_class_palette, n_classes)
  linetypes <- rep_len(c("solid", "dashed", "dotdash", "longdash", "twodash", "dotted"),
                       n_classes)
  ggplot2::ggplot(bands, ggplot2::aes(trajectory_time, estimate, group = class_label)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = conf_low, ymax = conf_high, fill = class_label),
                         alpha = 0.2, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(colour = class_label, linetype = class_label),
                       linewidth = 0.9) +
    ggplot2::facet_wrap(~ known_class,
                        labeller = ggplot2::labeller(known_class = function(value) {
                          sprintf("%s = %s", x$known_class$variable, value)
                        })) +
    ggplot2::scale_colour_manual(values = palette, name = NULL) +
    ggplot2::scale_fill_manual(values = palette, name = NULL) +
    ggplot2::scale_linetype_manual(values = linetypes, name = NULL) +
    ggplot2::labs(x = time, y = x$views[[1L]]$spec$response_name,
                  title = main %||% "Class trajectories in each known class",
                  subtitle = subtitle %||% sprintf(
                    "Invariance \"%s\"; bands are %s%% confidence intervals%s",
                    x$invariance, format(100 * level),
                    if (identical(x$invariance, "none"))
                      "; classes numbered within each known class" else "")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

#' Coefficients and covariance of a known-class mixture regression
#'
#' The estimates of the model that was fitted: the crossed model's packed
#' parameters under `"full"`, `"measurement"` and `"variances"`, and each
#' known class's own mixture under `"none"` (named `known_<level>.<name>`,
#' with a block-diagonal covariance, the separate fits being independent).
#' The known classes' `H - 1` logits, which the parameter count includes, are
#' their observed proportions: `get_results(x, "known_classes")`.
#' @param object A `latents_known_mixture` fit.
#' @param type `NULL` (the stored covariance) or `"observed"`, `"robust"` or
#'   `"opg"`.
#' @param ... Not used.
#' @return `coef()`: a named numeric vector; `vcov()`: a square matrix with
#'   the same names.
#' @noRd
.mixture_known_estimates <- function(object, extract) {
  fits <- object$estimation
  if (length(fits) == 1L) return(list(extract(fits[[1L]])))
  stats::setNames(lapply(fits, extract), paste0("known_", object$known_class$levels))
}

#' @noRd
#' @export
coef.latents_known_mixture <- function(object, ...) {
  .multilpa_reject_extra_arguments(list(...), "coef()",
                                   "It gives the estimates of the fit as they are.")
  pieces <- .mixture_known_estimates(object, stats::coef)
  if (length(pieces) == 1L) return(pieces[[1L]])
  labels <- unlist(Map(function(values, prefix) paste(prefix, names(values), sep = "."),
                       pieces, names(pieces)), use.names = FALSE)
  stats::setNames(unlist(pieces, use.names = FALSE), labels)
}

#' @noRd
#' @export
vcov.latents_known_mixture <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  pieces <- .mixture_known_estimates(object, function(fit) stats::vcov(fit, type = type))
  if (length(pieces) == 1L) return(pieces[[1L]])
  labels <- unlist(Map(function(block, prefix) paste(prefix, rownames(block), sep = "."),
                       pieces, names(pieces)), use.names = FALSE)
  sizes <- vapply(pieces, nrow, integer(1))
  out <- matrix(0, sum(sizes), sum(sizes), dimnames = list(labels, labels))
  ends <- cumsum(sizes)
  starts <- ends - sizes + 1L
  invisible(Map(function(block, from, to) {
    out[from:to, from:to] <<- block
  }, pieces, starts, ends))
  out
}

#' @noRd
#' @export
get_results.summary_latents_known_mixture <- function(x, what = "coefficients", ...) {
  .mixture_summary_results(x, what, list(...))
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_known_mixture <- function(x, row.names = NULL,
                                                        optional = FALSE, ...) {
  .mixture_summary_results(x, "coefficients", list(...), "as.data.frame()")
}

#' The data a known-class mixture was fitted to, as compare_models() checks it
#'
#' Every fitted observation with its unit, the unit's known class and its
#' outcome, units in order of their identifiers and each unit's rows in
#' fitted order: two fits are on the same data when the same persons, in the
#' same known classes, have the same outcomes.
#' @param fit A `latents_known_mixture` fit.
#' @return A list.
#' @noRd
.mixture_known_signature <- function(fit) {
  rows <- do.call(rbind, lapply(seq_along(fit$views), function(h) {
    spec <- fit$views[[h]]$spec
    data.frame(id = spec$group_levels[spec$group_index],
               known_class = fit$known_class$levels[[h]], y = spec$y,
               trials = spec$trials %||% rep(1, spec$n), row = spec$kept_rows,
               stringsAsFactors = FALSE)
  }))
  ordered <- order(match(rows$id, sort(unique(rows$id))), rows$row)
  rows <- rows[ordered, c("id", "known_class", "y", "trials"), drop = FALSE]
  row.names(rows) <- NULL
  list(variable = fit$known_class$variable, levels = fit$known_class$levels,
       categories = fit$views[[1L]]$spec$category_levels, rows = rows)
}

#' What, besides `invariance`, differs between two known-class mixtures
#'
#' Compared in every known class: the model's settings (family, link,
#' variance structure, random-effect covariance, thresholds, inflation,
#' censoring bounds, outcome categories, occasions, classes) and its designs
#' (class-specific, `common`, membership, random effects, inflation,
#' offset, trials). Every invariance level, `"none"` included, builds them
#' from all the data, so two fits that differ only in `invariance` have the
#' same ones.
#' @param a,b `latents_known_mixture` fits on the same data.
#' @return The names of the settings and designs that differ.
#' @noRd
.mixture_known_model_differences <- function(a, b) {
  settings <- c("family", "nesting", "variance", "link", "thresholds", "random_covariance",
                "random_diagonal", "inflation", "censoring", "bounds", "category_levels",
                "n_classes", "response_name", "occasion_time", "occasion_levels")
  designs <- c("x", "z", "w", "random_design", "inflation_x", "offset", "trials")
  record <- function(fit) {
    lapply(fit$views, function(view) {
      spec <- view$spec
      lapply(stats::setNames(nm = c(settings, designs)), function(name) {
        value <- spec[[name]]
        if (is.matrix(value)) rownames(value) <- NULL
        value
      })
    })
  }
  first <- record(a)
  second <- record(b)
  differ <- vapply(c(settings, designs), function(name) {
    !all(vapply(seq_along(first), function(h) {
      isTRUE(all.equal(first[[h]][[name]], second[[h]][[name]], tolerance = 0))
    }, logical(1)))
  }, logical(1))
  names(differ)[differ]
}

#' Compare known-class mixture regressions
#'
#' Fits with the same outcome and the same known classes are compared on
#' their information criteria; with `test = "lrt"`, each fit is tested
#' against the one listed before it, which must be a more restricted
#' invariance level (`"full"`, `"measurement"`, `"variances"`, `"none"`, in
#' that order) with the same number of classes and otherwise the same model
#' (`.mixture_known_model_differences()`).
#' @param fits The fits, all `latents_known_mixture`.
#' @param labels Their names.
#' @param test `"none"` or `"lrt"`.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.mixture_known_compare <- function(fits, labels, test) {
  if (length(fits) < 2L) {
    stop(errorCondition("`compare_models()` needs two or more fits.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (!test %in% c("none", "lrt")) {
    stop(errorCondition(paste(
      "Known-class mixture regressions take `test = \"none\"` or",
      "`test = \"lrt\"` (between invariance levels)."),
      class = "latents_unsupported_inference", call = NULL))
  }
  signature <- .mixture_known_signature
  reference <- signature(fits[[1L]])
  same <- vapply(fits, function(fit) {
    isTRUE(all.equal(signature(fit), reference, tolerance = 0))
  }, logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data or known classes from %s: models are",
      "compared only on the same observations and the same known classes."),
      paste(labels[!same], collapse = ", "), if (sum(!same) > 1L) "are" else "is",
      labels[1L]), class = "latents_incomparable_models", call = NULL))
  }
  table <- do.call(rbind, lapply(seq_along(fits), function(i) {
    row <- .mixture_known_fit_table(fits[[i]])
    data.frame(model = labels[[i]], n_classes = as.integer(row$n_classes),
               invariance = row$invariance, n_parameters = as.integer(row$n_parameters),
               log_likelihood = row$log_likelihood, aic = row$aic, bic = row$bic,
               sabic = row$sabic, icl = row$icl, entropy = row$entropy,
               smallest_share = row$smallest_share, converged = isTRUE(row$converged),
               stringsAsFactors = FALSE)
  }))
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  column <- .latents_column
  display <- list(
    column("Model", "model", "text"), column("Classes", "n_classes", "integer"),
    column("Invariance", "invariance", "text"), column("k", "n_parameters", "integer"),
    column("LogLik", "log_likelihood"), column("BIC", "bic"),
    column(if (isTRUE(l10n_info()$`UTF-8`)) "ΔBIC" else "dBIC", "delta_bic"),
    column("Weight", "bic_weight", "share"), column("Entropy", "entropy"))
  if (identical(test, "lrt")) {
    order <- c("full", "measurement", "variances", "none")
    tests <- lapply(seq_along(fits)[-1L], function(i) {
      null <- fits[[i - 1L]]
      alternative <- fits[[i]]
      refuse <- function(reason, class = "latents_bad_nesting") {
        stop(errorCondition(sprintf(paste(
          "%s is not nested in %s for a likelihood-ratio test: %s. List the",
          "models from the most restricted invariance level to the freest."),
          labels[[i - 1L]], labels[[i]], reason), class = class, call = NULL))
      }
      if (!identical(null$n_classes, alternative$n_classes)) {
        refuse("their numbers of classes differ (a test across class numbers is not chi-square)")
      }
      if (match(null$invariance, order) >= match(alternative$invariance, order)) {
        refuse(sprintf("invariance \"%s\" is not more restricted than \"%s\"",
                       null$invariance, alternative$invariance))
      }
      differing <- .mixture_known_model_differences(null, alternative)
      if (length(differing) > 0L) {
        refuse(sprintf(paste(
          "they differ in more than `invariance` (%s); a likelihood-ratio test",
          "between invariance levels needs the same model otherwise"),
          paste(differing, collapse = ", ")))
      }
      if (!isTRUE(null$converged) || !isTRUE(alternative$converged)) {
        refuse("both fits must have converged", "latents_no_converge")
      }
      statistic <- 2 * (alternative$log_likelihood - null$log_likelihood)
      if (statistic < -1e-6 * (1 + abs(null$log_likelihood))) {
        refuse("the freer model has the lower likelihood (a local maximum; refit it with more starts)",
               "latents_reversed_likelihood")
      }
      list(statistic = max(statistic, 0),
           df = as.integer(alternative$n_parameters - null$n_parameters))
    })
    table$lr_statistic <- c(NA_real_, vapply(tests, `[[`, numeric(1), "statistic"))
    table$lr_df <- c(NA_integer_, vapply(tests, `[[`, integer(1), "df"))
    table$lr_p_value <- stats::pchisq(table$lr_statistic, table$lr_df, lower.tail = FALSE)
    display <- c(display, list(column("LR", "lr_statistic"), column("df", "lr_df", "integer"),
                               column("p", "lr_p_value", "p")))
  }
  table <- .latents_table(table, title = "Model comparison, known classes",
                          display = display)
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}
