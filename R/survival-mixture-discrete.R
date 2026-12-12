# Discrete-time survival mixture (Muthen & Masyn, 2005), fitted through
# mixture_regression(family = "discrete_survival").
#
# A person observed for `t` periods contributes one binary event indicator
# per period at risk: 0 for each period survived and, in the last one, 1 for
# an event or 0 for a censored time. Within class k the hazard of period j is
#   logit h_kj(x) = tau_kj + x'beta_k,
# one free logit per class and period and a proportional-odds effect of the
# predictors (shared by the classes when named in `common`). Given the class
# the indicators are independent, so the model is a binary latent class
# model with structured missingness, or equally a mixture of binomial
# regressions on the person-period rows with one class per person: the fit
# builds those rows from (time, event) and runs that engine.

#' Fit a discrete-time survival mixture
#'
#' @param formula `Surv(period, event) ~ predictors`; the period is a whole
#'   number counting from 1.
#' @param data,n_classes As given to [mixture_regression()].
#' @param arguments,given,call As in `.survmix_entry()`.
#' @return The binomial mixture regression of the person-period rows, with
#'   class `latents_discrete_survival` in front and the element `survival`
#'   (how the rows were built, and the risk set of every period).
#' @noRd
.survmix_discrete <- function(formula, data, n_classes, arguments, given, call) {
  refuse <- function(message, class = "latents_bad_data") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  allowed <- c("common", "membership", "n_starts", "max_iter", "tol", "seed", "missing",
               "select_start", "vcov_type", "search", "acceleration")
  .survmix_refuse_arguments(given, allowed, "discrete_survival")
  missing <- if ("missing" %in% given) {
    .latents_match_arg(arguments$missing, c("error", "omit"), "missing")
  } else {
    "error"
  }
  response <- .survmix_response(formula, data)
  predictors <- formula
  predictors[[2L]] <- NULL
  membership <- .mixture_as_formula(arguments$membership, "membership")
  .latents_require("`membership` must be variable names or a one-sided formula" =
                     inherits(membership, "formula") && length(membership) == 2L)
  model_terms <- stats::terms(predictors, data = data)
  if (!is.null(attr(model_terms, "offset"))) {
    refuse("`offset()` is not supported by the discrete-time survival family.",
           "latents_bad_argument")
  }
  if (.mixture_is_count(n_classes) && n_classes > 1L &&
      length(attr(model_terms, "term.labels")) == 0L &&
      length(attr(stats::terms(membership), "term.labels")) == 0L) {
    refuse(paste(
      "A discrete-time survival mixture without a predictor or a membership",
      "covariate is not identified: the data give one hazard per period, and",
      "the classes would each have one. Add predictors or membership covariates."),
      "latents_not_identified")
  }
  used <- unique(c(all.vars(predictors), all.vars(membership)))
  absent <- setdiff(used, names(data))
  if (length(absent) > 0L) {
    refuse(sprintf("`data` has no column %s.",
                   paste(sprintf("`%s`", absent), collapse = ", ")))
  }
  complete <- !is.na(response$time) & !is.na(response$status) &
    stats::complete.cases(data[used])
  if (!all(complete)) {
    if (identical(missing, "error")) {
      refuse(sprintf(paste(
        "%d rows have a missing value in the period, the event indicator or a",
        "predictor. Use `missing = \"omit\"` to fit the complete rows."), sum(!complete)),
        "latents_missing_data")
    }
    message(messageCondition(sprintf(
      "%d incomplete rows were left out; %d persons are fitted.", sum(!complete),
      sum(complete)), class = "latents_rows_dropped", call = NULL))
  }
  kept <- which(complete)
  period <- response$time[kept]
  status <- response$status[kept]
  if (length(kept) < 2L) refuse("Fewer than two complete rows.")
  whole <- all(is.finite(period)) && all(period >= 1) &&
    all(abs(period - round(period)) < sqrt(.Machine$double.eps))
  if (!whole) {
    refuse(paste(
      "A discrete-time survival model needs the time as the number of the",
      "period (1, 2, ...) in which the event or the censoring happened."))
  }
  period <- as.integer(round(period))
  n_periods <- max(period)
  events <- tabulate(period[status > 0], n_periods)
  if (any(events == 0L)) {
    refuse(sprintf(paste(
      "No event is observed in period %s, so its hazard is not estimable;",
      "merge periods or end the observation window earlier."),
      paste(which(events == 0L), collapse = ", ")))
  }
  # Names of the three built columns; a name the model's formulas use is kept
  # for the caller's variable.
  fresh <- function(name) {
    utils::tail(make.unique(c(used, name)), 1L)
  }
  names_built <- list(period = fresh("period"), event = fresh("event"),
                      person = fresh("person"))
  persons <- data[kept, , drop = FALSE]
  rows <- rep(seq_along(kept), period)
  at <- sequence(period)
  expanded <- persons[rows, , drop = FALSE]
  expanded[[names_built$period]] <- factor(at, levels = seq_len(n_periods))
  expanded[[names_built$event]] <- as.numeric(at == period[rows] & status[rows] > 0)
  expanded[[names_built$person]] <- rows
  rownames(expanded) <- NULL
  labels <- attr(model_terms, "term.labels")
  hazard_formula <- stats::reformulate(c("0", names_built$period, labels),
                                       response = names_built$event,
                                       env = environment(formula) %||% baseenv())
  passed <- arguments[setdiff(intersect(given, allowed), "missing")]
  fit <- do.call(mixture_regression, c(
    list(formula = hazard_formula, data = expanded, n_classes = n_classes,
         family = "binomial", id = names_built$person, class_level = "group"), passed))
  fit$call <- call
  fit$survival <- list(
    formula = formula, time_name = response$time_name, event_name = response$event_name,
    columns = names_built, n_periods = n_periods, n_persons = length(kept),
    n_events = sum(status), kept_rows = kept, persons = persons,
    risk = data.frame(period = seq_len(n_periods),
                      at_risk = rev(cumsum(rev(tabulate(period, n_periods)))),
                      events = events))
  class(fit) <- c("latents_discrete_survival", class(fit))
  fit
}

#' Logit hazards of every class and period as a linear map of the estimates
#'
#' The hazard of period `j` in class `k` is evaluated at the mean of the
#' design over every fitted person, each placed in period `j`, so predictors
#' sit at their person-level means.
#' @param x A `latents_discrete_survival` fit.
#' @return A list: `map` (class-periods by packed parameters, periods within
#'   classes) and `logit`, the map applied to the estimates.
#' @noRd
.survmix_discrete_map <- function(x) {
  spec <- x$spec
  survival <- x$survival
  k <- spec$n_classes
  n_periods <- survival$n_periods
  theta <- stats::coef(x)
  terms <- stats::delete.response(spec$terms)
  mean_design <- function(at) {
    persons <- survival$persons
    persons[[survival$columns$period]] <- factor(rep(at, nrow(persons)),
                                                 levels = seq_len(n_periods))
    frame <- stats::model.frame(terms, persons, xlev = spec$xlevels,
                                na.action = stats::na.fail)
    colMeans(stats::model.matrix(terms, frame, contrasts.arg = spec$contrasts))
  }
  # model.matrix() orders the columns as the formula does; the engine splits
  # them into class-specific and shared columns, found here by name.
  full <- mean_design(1L)
  designs <- vapply(seq_len(n_periods), mean_design, numeric(length(full)))
  rownames(designs) <- names(full)
  own <- designs[colnames(spec$x), , drop = FALSE]
  shared <- designs[colnames(spec$z), , drop = FALSE]
  p <- nrow(own)
  map <- do.call(rbind, lapply(seq_len(k), function(class) {
    block <- matrix(0, n_periods, length(theta))
    block[, (class - 1L) * p + seq_len(p)] <- t(own)
    block[, k * p + seq_len(nrow(shared))] <- t(shared)
    block
  }))
  list(map = map, logit = as.vector(map %*% theta))
}

#' Hazard of every class in every period
#' @return A data frame: `class`, `period`, `at_risk`, `events`, `hazard`,
#'   `conf_low`, `conf_high` (interval taken on the logit), `logit`,
#'   `std_error` (of the logit).
#' @noRd
.survmix_discrete_hazards <- function(x, level, vcov_type) {
  mapped <- .survmix_discrete_map(x)
  covariance <- stats::vcov(x, type = vcov_type)
  std_error <- if (anyNA(covariance)) rep(NA_real_, length(mapped$logit)) else
    .inference_delta_se(mapped$map, covariance)
  critical <- stats::qnorm(1 - (1 - level) / 2)
  k <- x$spec$n_classes
  risk <- x$survival$risk
  data.frame(class = rep(paste0("class_", seq_len(k)), each = nrow(risk)),
             period = rep(risk$period, k), at_risk = rep(risk$at_risk, k),
             events = rep(risk$events, k), hazard = stats::plogis(mapped$logit),
             conf_low = stats::plogis(mapped$logit - critical * std_error),
             conf_high = stats::plogis(mapped$logit + critical * std_error),
             logit = mapped$logit, std_error = std_error, stringsAsFactors = FALSE)
}

#' Survival function of every class after every period
#'
#' `S_k(j)` is the product of `1 - h_kl` over the periods up to `j`. The
#' interval is taken on `log(-log S)` by the delta method and mapped back.
#' @return A data frame: `class`, `period`, `survival`, `conf_low`,
#'   `conf_high`.
#' @noRd
.survmix_discrete_survival <- function(x, level, vcov_type) {
  mapped <- .survmix_discrete_map(x)
  covariance <- stats::vcov(x, type = vcov_type)
  k <- x$spec$n_classes
  n_periods <- x$survival$n_periods
  logit <- matrix(mapped$logit, n_periods, k)
  # -log S = cumulated log(1 + exp(logit)); its derivative in a logit is the hazard.
  cumulative <- matrix(apply(-stats::plogis(-logit, log.p = TRUE), 2L, cumsum), n_periods)
  hazard <- stats::plogis(logit)
  through <- outer(seq_len(n_periods), seq_len(n_periods), ">=")
  jacobian <- do.call(rbind, lapply(seq_len(k), function(class) {
    rows <- (class - 1L) * n_periods + seq_len(n_periods)
    weights <- through * matrix(hazard[, class], n_periods, n_periods, byrow = TRUE) /
      cumulative[, class]
    weights %*% mapped$map[rows, , drop = FALSE]
  }))
  estimate <- log(as.vector(cumulative))
  std_error <- if (anyNA(covariance)) rep(NA_real_, length(estimate)) else
    .inference_delta_se(jacobian, covariance)
  critical <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(class = rep(paste0("class_", seq_len(k)), each = n_periods),
             period = rep(seq_len(n_periods), k), survival = exp(-exp(estimate)),
             conf_low = exp(-exp(estimate + critical * std_error)),
             conf_high = exp(-exp(estimate - critical * std_error)),
             stringsAsFactors = FALSE)
}

#' Tables of a discrete-time survival mixture
#'
#' `"hazards"` and `"survival"`, besides every table of the mixture
#' regression of the person-period rows.
#' @param x A `latents_discrete_survival` fit.
#' @param what The table.
#' @param level Confidence level.
#' @param vcov_type `NULL` for the stored covariance, or its type.
#' @param ... Passed to the mixture regression's tables.
#' @return A data frame (a list of them for `"all"`).
#' @noRd
#' @export
get_results.latents_discrete_survival <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = NULL, ...) {
  own <- c("hazards", "survival")
  build <- function(table) {
    .mixture_require_level(level)
    result <- switch(table,
      hazards = .latents_table(
        .survmix_discrete_hazards(x, level, vcov_type), level,
        sprintf("Hazard of each period (%s%% CI)", format(100 * level))),
      survival = .latents_table(
        .survmix_discrete_survival(x, level, vcov_type), level,
        sprintf("Survival after each period (%s%% CI)", format(100 * level))))
    .latents_relabel(result, x)
  }
  if (is.character(what) && length(what) == 1L && what %in% own) return(build(what))
  if (identical(what, "all")) {
    return(c(NextMethod(), stats::setNames(lapply(own, build), own)))
  }
  if (is.character(what) && length(what) == 1L && !is.na(what) &&
      !what %in% .mixture_tables(x)) {
    .multilpa_match_table(what, c(.mixture_tables(x), own))
  }
  NextMethod()
}

#' @noRd
#' @export
print.latents_discrete_survival <- function(x, ...) {
  survival <- x$survival
  cat(sprintf("Discrete-time survival mixture: %d class%s, %d periods\n", x$spec$n_classes,
              if (x$spec$n_classes == 1L) "" else "es", survival$n_periods))
  cat(paste(deparse(survival$formula), collapse = " "), "\n")
  cat(sprintf("%d persons, %d events, %d person-period rows\n\n", survival$n_persons,
              survival$n_events, x$spec$n))
  NextMethod()
  cat("Survival tables: get_results(x, \"hazards\"), get_results(x, \"survival\")\n")
  invisible(x)
}

#' Survival curves of the classes of a discrete-time survival mixture
#'
#' @param x A `latents_discrete_survival` fit.
#' @param what `NULL` (default) for the survival curves; a view of the
#'   mixture regression of the person-period rows otherwise.
#' @param level Confidence level of the intervals.
#' @param main,subtitle Titles; defaults describe the view.
#' @param ... Passed to the mixture regression's plot when `what` is given.
#' @return A ggplot object.
#' @noRd
#' @export
plot.latents_discrete_survival <- function(x, what = NULL, level = 0.95, main = NULL,
                                           subtitle = NULL, ...) {
  if (!is.null(what)) return(NextMethod())
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  .mixture_require_level(level)
  table <- .survmix_discrete_survival(x, level, NULL)
  k <- x$spec$n_classes
  # Every class starts at 1 before the first period.
  origin <- data.frame(class = paste0("class_", seq_len(k)), period = 0L, survival = 1,
                       conf_low = NA_real_, conf_high = NA_real_,
                       stringsAsFactors = FALSE)
  table <- rbind(origin, table)
  key <- .survmix_discrete_key(x)
  table$class_label <- key$label[match(table$class, key$class)]
  ranged <- table[!is.na(table$conf_low) & !is.na(table$conf_high), , drop = FALSE]
  ggplot2::ggplot(table, ggplot2::aes(period, survival, colour = class_label,
                                      linetype = class_label, shape = class_label)) +
    ggplot2::geom_errorbar(data = ranged,
                           ggplot2::aes(ymin = conf_low, ymax = conf_high), width = 0.12,
                           linetype = "solid") +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(fill = class_label), colour = "white", size = 2.8) +
    .growth_scales(key, legend = TRUE) +
    ggplot2::scale_x_continuous(breaks = seq(0L, x$survival$n_periods)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = sprintf("Period (%s)", x$survival$time_name),
                  y = "Survival probability", colour = "Class", linetype = "Class",
                  shape = "Class", fill = "Class") +
    .gg_titles(main, subtitle, "Class survival curves",
               sprintf("Probability of no event through each period, %s%% interval",
                       format(100 * level))) +
    ggplot2::theme_minimal(base_size = 12)
}

#' One row per class of a discrete-time fit, for the plot's scales
#' @noRd
.survmix_discrete_key <- function(x) {
  classes <- as.data.frame(get_results(.latents_unlabelled(x), "classes"))
  .survmix_class_key(list(posterior = matrix(classes$share, 1L),
                          labelling = x$labelling))
}
