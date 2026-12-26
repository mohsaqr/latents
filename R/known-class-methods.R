# Methods of a known-class fit (R/known-class.R): tables, printing,
# inference, prediction, plots and comparison.
#
# Every table carries a `known_class` column holding the class's value of the
# known-class variable. Profiles are numbered within the fit; under
# `invariance = "none"` each known class is a separate mixture, so profile 1
# of one known class is not profile 1 of another.

utils::globalVariables(c("indicator", "mean", "profile", "known_class", "item",
                         "probability"))

#' The label of one known class
#' @param x A known-class fit.
#' @param class The known class's number.
#' @return The class's label.
#' @noRd
.latents_known_label <- function(x, class) x$known_class$levels[[class]]

#' Stack one table over the known classes
#'
#' @param x A known-class fit.
#' @param build A function of a view (and the class number) returning a data
#'   frame.
#' @return The tables with a leading `known_class` column.
#' @noRd
.latents_known_stack <- function(x, build) {
  pieces <- lapply(seq_along(x$views), function(class) {
    table <- as.data.frame(build(x$views[[class]], class))
    cbind(data.frame(known_class = rep(.latents_known_label(x, class), nrow(table)),
                     stringsAsFactors = FALSE), table)
  })
  result <- do.call(rbind, pieces)
  row.names(result) <- NULL
  result
}

#' Put rows of the views back in the order of the data
#' @param x A known-class fit.
#' @param table Rows stacked class by class, a view's rows in its own order.
#' @return `table` in the data's row order.
#' @noRd
.latents_known_reorder <- function(x, table) {
  original <- unlist(split(seq_along(x$known_class$index), x$known_class$index),
                     use.names = FALSE)
  stopifnot("one stacked row per unit" = nrow(table) == length(original))
  table <- table[order(original), , drop = FALSE]
  row.names(table) <- NULL
  table
}

#' Standard errors for the measurement tables, or the reason there are none
#' @param x A known-class fit.
#' @return The inference table, or `NULL` with a classed message.
#' @noRd
.latents_known_table_errors <- function(x) {
  refusals <- c("latents_boundary_fit", "latents_no_converge",
                "latents_singular_information", "latents_unsupported_inference",
                "latents_too_few_groups")
  tryCatch(.latents_known_inference(x, boundary = "fix"),
           error = function(condition) {
             if (!inherits(condition, refusals)) stop(condition)
             .multilpa_notice(sprintf(
               "No standard errors in this table: %s", conditionMessage(condition)),
               class = "latents_no_standard_errors")
             NULL
           })
}

#' The standard error of a parameter of one known class
#' @param errors The inference table, or `NULL`.
#' @param label The known class's label.
#' @param parameter,outcome,term The parameter's labels, one per wanted row.
#' @return A numeric vector; `NA` where there is none.
#' @noRd
.latents_known_error <- function(errors, label, parameter, outcome, term) {
  if (is.null(errors)) return(rep(NA_real_, length(outcome)))
  own <- errors$known_class == label | is.na(errors$known_class)
  wanted <- errors[own & errors$parameter == parameter, , drop = FALSE]
  key <- paste(wanted$outcome, wanted$term, sep = "\r")
  wanted$standard_error[match(paste(outcome, term, sep = "\r"), key)]
}

#' `"profiles"`: means and variances in every known class
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_profiles <- function(x) {
  if (length(x$continuous) == 0L) {
    stop(errorCondition("This model has no continuous indicators; see \"responses\".",
                        class = "latents_no_continuous", call = NULL))
  }
  errors <- .latents_known_table_errors(x)
  shared_variance <- .multilpa_spread_shared(x$views[[1L]])
  .latents_known_stack(x, function(view, class) {
    parameters <- x$parameters[[class]]
    profiles <- rep(seq_len(x$n_profiles), times = length(x$continuous))
    indicators <- rep(x$continuous, each = x$n_profiles)
    label <- .latents_known_label(x, class)
    table <- data.frame(
      profile = profiles, indicator = indicators,
      mean = as.vector(parameters$means),
      variance = as.vector(parameters$variances),
      standard_deviation = sqrt(as.vector(parameters$variances)),
      mean_standard_error = .latents_known_error(errors, label, "mean",
                                                 paste0("profile_", profiles), indicators),
      variance_standard_error = .latents_known_error(
        errors, label, "variance",
        if (shared_variance) rep("shared", length(profiles)) else paste0("profile_", profiles),
        indicators),
      stringsAsFactors = FALSE)
    table[order(table$profile, match(table$indicator, x$continuous)), , drop = FALSE]
  })
}

#' `"responses"`: response probabilities in every known class
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_responses <- function(x) {
  if (length(x$categorical) == 0L) {
    stop(errorCondition("This model has no categorical indicators; see \"profiles\".",
                        class = "latents_no_categorical", call = NULL))
  }
  errors <- .latents_known_table_errors(x)
  .latents_known_stack(x, function(view, class) {
    label <- .latents_known_label(x, class)
    table <- .multilpa_response_frame(view, standard_errors = FALSE)
    # The standard errors are the joint model's, not the view's.
    table$probability_standard_error <- .latents_known_error(
      errors, label, "response", paste0("profile_", table$profile),
      .latents_term(table$indicator, table$category))
    table
  })
}

#' `"profile_probabilities"`: the class sizes in every known class
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_sizes <- function(x) {
  .latents_known_stack(x, function(view, class) {
    data.frame(profile = seq_len(x$n_profiles),
               probability = as.vector(x$parameters[[class]]$profile_probabilities),
               known_class_probability = unname(x$known_class$proportions[[class]]))
  })
}

#' `"known_classes"`: the known classes themselves
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_class_table <- function(x) {
  data.frame(known_class = x$known_class$levels, n = unname(x$known_class$counts),
             proportion = unname(x$known_class$proportions), stringsAsFactors = FALSE)
}

#' A unit-level table of the views, in the data's order
#' @param x A known-class fit.
#' @param what The view's table.
#' @param ... Its arguments.
#' @return The stacked table, with `row` the unit's row in the data where the
#'   view's table numbers rows.
#' @noRd
.latents_known_units <- function(x, what, ...) {
  arguments <- list(...)
  rows <- split(seq_along(x$known_class$index), x$known_class$index)
  stacked <- .latents_known_stack(x, function(view, class) {
    table <- .multilpa_dispatch_table(view, what, arguments)
    if ("row" %in% names(table)) table$row <- rows[[class]][table$row]
    table$group <- NULL
    table
  })
  if ("row" %in% names(stacked)) {
    stacked <- stacked[order(stacked$row, seq_len(nrow(stacked))), , drop = FALSE]
    row.names(stacked) <- NULL
    return(stacked)
  }
  .latents_known_reorder(x, stacked)
}

#' `"assignments"`: every observation with its known and latent class
#' @param x A known-class fit.
#' @return `known_class`, the data the fit keeps, then the class columns, in
#'   the data's row order.
#' @noRd
.latents_known_assignments <- function(x) {
  table <- .latents_known_units(x, "assignments")
  if (is.null(x[["data"]])) return(table)
  # The views rebuild the indicators; the class columns follow them.
  classes <- table[seq(match("profile", names(table)), ncol(table))]
  frame <- .latents_joinable_data(x, c("known_class", names(classes)))
  result <- cbind(table["known_class"], frame, classes)
  .latents_mark_data(result, names(frame))
}

#' `"information_criteria"`: one row
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_criteria <- function(x) {
  log_likelihood <- x$log_likelihood
  q <- x$n_parameters
  n <- x$n_informative
  entropy <- x$entropy_sum
  data.frame(
    log_likelihood = log_likelihood, known_log_likelihood = x$known_log_likelihood,
    n_parameters = q, n_observations = n,
    aic = -2 * log_likelihood + 2 * q,
    kic = -2 * log_likelihood + 3 * (q + 1),
    aic3 = -2 * log_likelihood + 3 * q,
    bic = -2 * log_likelihood + q * log(n),
    sabic = -2 * log_likelihood + q * log((n + 2) / 24),
    caic = -2 * log_likelihood + q * (log(n) + 1),
    awe = -2 * (log_likelihood - entropy) + 2 * q * (1.5 + log(n)),
    icl = -2 * log_likelihood + q * log(n) + 2 * entropy,
    clc = -2 * log_likelihood + 2 * entropy,
    relative_entropy = if (x$n_profiles > 1L)
      1 - entropy / (n * log(x$n_profiles)) else NA_real_)
}

#' `"model"`: one row describing the fit
#' @param x A known-class fit.
#' @return A data frame.
#' @noRd
.latents_known_model <- function(x) {
  criteria <- .latents_known_criteria(x)
  data.frame(
    n_observations = x$n_observations, n_informative = x$n_informative,
    n_profiles = x$n_profiles, known_class = x$known_class$variable,
    n_known_classes = length(x$known_class$levels), invariance = x$invariance,
    covariance_structure = x$covariance_structure, n_parameters = x$n_parameters,
    log_likelihood = x$log_likelihood, aic = criteria$aic, bic = criteria$bic,
    converged = isTRUE(x$converged), iterations = as.integer(x$iterations),
    n_best_replicated = as.integer(x$n_best_replicated), stringsAsFactors = FALSE)
}

#' The tables of a known-class fit
#' @param x A known-class fit.
#' @return A catalogue, as `.multilpa_catalogue()` returns.
#' @noRd
.latents_known_catalogue <- function(x) {
  table <- .multilpa_table
  measurement <- list(
    profiles = table(.latents_known_profiles),
    responses = table(.latents_known_responses))
  if (length(x$continuous) == 0L) measurement <- measurement[c("responses", "profiles")]
  c(measurement, list(
    covariances = table(function(x) .latents_known_stack(x, function(view, class) {
      .multilpa_dispatch_table(view, "covariances", list())
    })),
    profile_probabilities = table(.latents_known_sizes),
    known_classes = table(.latents_known_class_table),
    posteriors = table(function(x, format = "long") {
      .latents_known_units(x, "posteriors", format = format)
    }, "format"),
    assignments = table(.latents_known_assignments),
    classification = table(function(x) .latents_known_stack(x, function(view, class) {
      .multilpa_dispatch_table(view, "classification", list(level = "individuals"))
    })),
    average_posteriors = table(function(x) .latents_known_stack(x, function(view, class) {
      .multilpa_dispatch_table(view, "average_posteriors", list(level = "individuals"))
    })),
    entropy = table(function(x) .latents_known_stack(x, function(view, class) {
      entropy <- .multilpa_dispatch_table(view, "entropy", list())
      entropy[entropy$level == "individuals", , drop = FALSE]
    })),
    gaussian_diagnostics = table(function(x) {
      if (length(x$continuous) == 0L) {
        stop(errorCondition("This model has no continuous indicators.",
                            class = "latents_no_continuous", call = NULL))
      }
      .latents_known_stack(x, function(view, class) {
        .multilpa_dispatch_table(view, "gaussian_diagnostics", list())
      })
    }),
    information_criteria = table(.latents_known_criteria),
    model = table(.latents_known_model),
    starts = table(function(x) x$starts),
    data = table(function(x) {
      if (!is.null(x[["data"]])) return(.latents_fit_data(x))
      frame <- .latents_known_reorder(x, .latents_known_stack(x, function(view, class) {
        .multilpa_dispatch_table(view, "data", list())
      }))
      names(frame)[names(frame) == "known_class"] <- x$known_class$variable
      # The column as the caller gave it, not its text.
      frame[[x$known_class$variable]] <- x$known_class$values
      frame[[x$known_class$variable]] <- x$known_class$values
      frame
    })),
    # Only a fit made with a preset of another program's defaults has it.
    if (!is.null(x$defaults)) list(defaults = table(.latents_defaults_frame)))
}

#' @noRd
#' @export
get_results.multilpa_known_class <- function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
as.data.frame.multilpa_known_class <- function(x, row.names = NULL, optional = FALSE,
                                               ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
logLik.multilpa_known_class <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_informative, class = "logLik")
}

#' @noRd
#' @export
nobs.multilpa_known_class <- function(object, ...) object$n_informative

#' What each invariance level holds equal across the known classes
#' @param invariance The level.
#' @return A phrase.
#' @noRd
.latents_known_phrase <- function(invariance) {
  switch(invariance,
    full = "class sizes and measurement equal across known classes",
    measurement = "measurement equal across known classes, class sizes free",
    means = "means equal across known classes; variances and class sizes free",
    none = "nothing equal: a separate mixture in each known class")
}

#' @noRd
#' @export
print.multilpa_known_class <- function(x, ...) {
  unit <- if (length(x$continuous) == 0L) "class" else "profile"
  kind <- if (identical(x$verb, "lca")) "Latent class analysis" else
    "Latent profile analysis"
  cat(sprintf("%s with known classes: %d %s, %d known classes of `%s` (%s)\n",
              kind, x$n_profiles,
              if (identical(unit, "class")) "classes" else "profiles",
              length(x$known_class$levels),
              x$known_class$variable, paste(x$known_class$levels, collapse = ", ")))
  cat(sprintf("%d observations; invariance \"%s\": %s%s\n", x$n_observations,
              x$invariance, .latents_known_phrase(x$invariance),
              if (is.na(x$covariance_structure)) "" else
                sprintf("; %s within a known class", x$covariance_structure)))
  .latents_print_defaults(x)
  criteria <- .latents_known_criteria(x)
  cat(sprintf("Log likelihood: %.6f (known classes' own term %.3f included) | parameters: %d\n",
              x$log_likelihood, x$known_log_likelihood, x$n_parameters))
  cat(sprintf("AIC: %.3f | BIC: %.3f | converged: %s | best log likelihood reached by %s\n",
              criteria$aic, criteria$bic, isTRUE(x$converged),
              .latents_n(x$n_best_replicated, "start")))
  sizes <- .latents_known_sizes(x)
  wide <- stats::reshape(sizes[c("known_class", "profile", "probability")],
                         idvar = "known_class", timevar = "profile", direction = "wide")
  # A profile's column is headed by its name on a labelled fit.
  headings <- .latents_names(x, "profiles", paste0(unit, "_", seq_len(x$n_profiles)))
  names(wide) <- c("known_class", headings)
  cat(sprintf("\nClass sizes within each known class (%s)\n",
              if (identical(x$invariance, "none"))
                "profiles are numbered separately in each known class" else
                  "profiles are the same in every known class"))
  print(format(wide, digits = 3L), row.names = FALSE)
  if (length(x$continuous) > 0L) {
    means <- do.call(rbind, lapply(seq_along(x$views), function(class) {
      block <- x$parameters[[class]]$means
      data.frame(known_class = .latents_known_label(x, class), indicator = x$continuous,
                 stats::setNames(as.data.frame(t(block)), headings),
                 stringsAsFactors = FALSE, check.names = FALSE)
    }))
    cat("\nMeans\n")
    print(format(means, digits = 3L), row.names = FALSE)
  }
  given <- .latents_labelling(x)$profiles
  if (!is.null(given)) {
    # The numbers behind the names, which coef() and vcov() still use.
    cat(sprintf("\nNames: %s\n", paste(sprintf("profile_%d = %s", seq_along(given), given),
                                        collapse = ", ")))
  }
  cat("\nEvery table: get_results(x, what = ), or get_results(x, \"all\").\n")
  invisible(x)
}

#' @noRd
#' @export
summary.multilpa_known_class <- function(object, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It summarises the fit as it is.")
  structure(list(fit = object, tables = get_results(object, "all")),
            class = "summary_multilpa_known_class")
}

#' @noRd
#' @export
print.summary_multilpa_known_class <- function(x, ...) {
  print(x$fit)
  shown <- intersect(c("profiles", "responses", "profile_probabilities",
                       "known_classes", "classification", "entropy",
                       "information_criteria"), names(x$tables))
  invisible(lapply(shown, function(name) {
    cat(sprintf("\n%s\n", name))
    print(x$tables[[name]], row.names = FALSE)
  }))
  invisible(x)
}

#' The estimates of a known-class fit, in the rows of its inference table
#'
#' What [parameter_inference()] estimates, without the information: the
#' natural parameters of the estimating fit (`"full"`, `"measurement"`), of
#' each separate fit (`"none"`), or the shared means once and each known
#' class's other parameters (`"means"`), then the known-class proportions.
#' @param x A known-class fit.
#' @return A data frame: `known_class`, `level`, `outcome`, `term`,
#'   `parameter`, `estimate`.
#' @noRd
.latents_known_estimates <- function(x) {
  levels <- x$known_class$levels
  natural <- function(fit, label) {
    labels <- .multilpa_coefficient_labels(fit, "natural")
    labels$estimate <- unname(.multilpa_coefficients(fit, "natural"))
    labels <- labels[labels$level != "group", , drop = FALSE]
    cbind(data.frame(known_class = rep(label, nrow(labels)), stringsAsFactors = FALSE),
          labels)
  }
  rows <- switch(x$invariance,
    full = natural(x$estimation[[1L]], NA_character_),
    measurement = {
      table <- natural(x$estimation[[1L]], NA_character_)
      class <- match(sub("^group_class_", "", table$term), seq_along(levels))
      table$known_class <- ifelse(table$level == "profile", levels[class], NA_character_)
      table
    },
    none = do.call(rbind, lapply(seq_along(levels), function(class) {
      natural(x$views[[class]], levels[[class]])
    })),
    means = do.call(rbind, lapply(seq_along(levels), function(class) {
      table <- natural(x$views[[class]], levels[[class]])
      shared <- table$parameter == "mean"
      table$known_class[shared] <- NA_character_
      # The shared means once, with the first known class.
      table[class == 1L | !shared, , drop = FALSE]
    })))
  rows$term[rows$level == "profile"] <- NA_character_
  proportions <- unname(x$known_class$proportions)
  known <- data.frame(known_class = levels, level = "known_class", outcome = levels,
                      term = NA_character_, parameter = "probability",
                      estimate = proportions, stringsAsFactors = FALSE)
  result <- rbind(rows[names(known)], known)
  row.names(result) <- NULL
  result
}

#' Coefficients, covariance and intervals of a fit with known classes
#'
#' @description
#' The methods `coef()`, `vcov()`, and `confint()` extract parameter estimates,
#' Wald covariance matrices, and confidence intervals from a model fitted by
#' [lpa()] or [lca()] with `known_class`. Each method returns its results in
#' the same parameter order used by [parameter_inference()].
#'
#' Parameter names follow the `level.parameter.outcome.term` structure used
#' across the package. For a parameter of one known class,
#' `known_class_<value>.` appears at the front. That is a class size when the
#' sizes differ between the known classes, a variance or response probability
#' under `invariance = "means"`, and every parameter under
#' `invariance = "none"`. For example, `measurement.mean.profile_1.y1` is a
#' mean shared by every known class,
#' `known_class_north.profile.probability.profile_1` is the size of profile 1
#' among `north`, and `known_class.probability.north` is the proportion of
#' `north` itself. Profile numbers stay intact when a fit is labelled by
#' [label_profiles()].
#'
#' @param object A model fit produced by [lpa()] or [lca()] with `known_class`.
#'   It supplies the estimates and structure needed for extraction.
#' @param ... Unused extra arguments. Passing any extra argument stops the
#'   call.
#' @param vcov_type,step Covariance estimator choice and finite-difference step
#'   size, matching [parameter_inference()].
#' @param parm Coefficients to include in `confint()`, selected by name or
#'   position. By default, all coefficients are returned.
#' @param level Confidence level for `confint()`, defaulting to `0.95`.
#'   Changing it adjusts the lower and upper interval bounds.
#' @return
#' * `coef()`: A named numeric vector with one entry per row of
#'   `parameter_inference(object)`.
#' * `vcov()`: A symmetric matrix with the parameter names on both margins. Its
#'   diagonal square roots match the `standard_error` column from
#'   `parameter_inference(object, vcov_type = vcov_type)`. Separate fits under
#'   `invariance = "none"` are independent, so their off-diagonal blocks are
#'   zero. Known-class proportions have the multinomial covariance
#'   `(diag(p) - tcrossprod(p)) / n` and zero covariance with other parameters.
#' * `confint()`: A matrix with one row per requested coefficient in `parm` and
#'   columns for the lower and upper limits (`conf_low` and `conf_high` in
#'   [parameter_inference()]). A `parm` that is not a coefficient is refused.
#'
#' `vcov()` and `confint()` stop where [parameter_inference()] stops: for an
#' estimate at a bound, a fit that did not converge, or a singular information
#' matrix.
#' @seealso
#' [parameter_inference()], [label_profiles()], [lpa()], [lca()].
#' @examples
#' scores <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
#' fit <- lpa(scores, c("cognitive_strategies", "self_efficacy"),
#'            n_profiles = 2, model = "EEI", known_class = "half",
#'            n_starts = 2, seed = 1)
#' coef(fit)
#' confint(fit, "measurement.mean.profile_1.self_efficacy")
#' @name known-class-coefficients
NULL

#' @rdname known-class-coefficients
#' @export
coef.multilpa_known_class <- function(object, ...) {
  .multilpa_reject_extra_arguments(list(...), "coef()",
                                   "It gives the estimates of the fit as they are.")
  estimates <- .latents_known_estimates(object)
  stats::setNames(estimates$estimate, .latents_known_coefficient_names(estimates))
}

#' @rdname known-class-coefficients
#' @export
vcov.multilpa_known_class <- function(object, vcov_type = c("observed", "robust", "opg"),
                                      step = 1e-4, ...) {
  .multilpa_reject_extra_arguments(list(...), "vcov()",
                                   "Choose the covariance with `vcov_type =`.")
  .latents_known_check_step(step)
  table <- .latents_known_inference(
    object, step = step,
    vcov_type = .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type"),
    covariance = TRUE)
  attr(table, "covariance")
}

#' @rdname known-class-coefficients
#' @export
confint.multilpa_known_class <- function(object, parm, level = 0.95,
                                         vcov_type = c("observed", "robust", "opg"),
                                         step = 1e-4, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()",
                                   "Choose the covariance with `vcov_type =`.")
  .mixture_require_level(level)
  .latents_known_check_step(step)
  table <- .latents_known_inference(
    object, level = level, step = step,
    vcov_type = .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type"))
  bounds <- cbind(table$conf_low, table$conf_high)
  percent <- paste(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                          trim = TRUE, scientific = FALSE, digits = 3), "%")
  dimnames(bounds) <- list(.latents_known_coefficient_names(table), percent)
  if (!missing(parm)) {
    bounds <- bounds[.mixture_confint_rows(parm, rownames(bounds)), , drop = FALSE]
  }
  bounds
}

#' Refuse a step that is not a single positive number
#' @param step The caller's `step`.
#' @return `NULL`, invisibly.
#' @noRd
.latents_known_check_step <- function(step) {
  .latents_require("`step` must be a single positive number" =
                     is.numeric(step) && length(step) == 1L && is.finite(step) && step > 0)
}

#' Refuse a verb that does not take a fit with known classes, with the reason
#'
#' [three_step()] and [r3step()] take a fit whose profiles are shared by the
#' known classes (R/known-class-three-step.R); under `invariance = "none"`
#' every known class numbers its own profiles, so one error matrix pooled
#' over the known classes would add up unrelated classes.
#'
#' @param x The verb's fit argument.
#' @param verb `"three_step"`, `"r3step"`, `"bootstrap_lrt"` or
#'   `"sensitivity"`.
#' @return `NULL`, invisibly, when `x` has no known classes or is a
#'   three-step fit with shared profiles; otherwise
#'   `latents_unsupported_three_step` for the three-step verbs and
#'   `latents_not_a_fit` (a `latents_bad_argument`) for the others.
#' @noRd
.latents_known_unsupported <- function(x, verb) {
  if (!inherits(x, "multilpa_known_class")) return(invisible(NULL))
  if (verb %in% c("three_step", "r3step")) {
    if (!identical(x$invariance, "none")) return(invisible(NULL))
    stop(errorCondition(sprintf(paste(
      "%s() does not take a fit with known classes under `invariance = \"none\"`:",
      "each known class is a separate mixture with its own numbering of the",
      "profiles, so profile 1 of one known class is not profile 1 of another,",
      "and the classification errors the correction pools over the known",
      "classes would add up unrelated classes. Fit the model with shared",
      "profiles (`invariance = \"means\"`, \"measurement\" or \"full\"), or",
      "analyse each known class on its own rows with lpa() or lca()."), verb),
      class = "latents_unsupported_three_step", call = NULL))
  }
  reason <- switch(verb,
    bootstrap_lrt = paste(
      "the parametric bootstrap would have to draw the known classes and refit",
      "both models with them, which is not implemented (Mplus offers no TECH11",
      "or TECH14 with KNOWNCLASS either). Compare the numbers of profiles on",
      "their information criteria with compare_models()"),
    sensitivity = paste(
      "refitting it from other seeds is not implemented. Its starts are",
      "get_results(x, \"starts\"), and diagnostics(x) reports how many reached",
      "the best log likelihood"))
  stop(errorCondition(sprintf("%s() does not take a fit with known classes: %s.",
                              verb, reason),
                      class = c("latents_not_a_fit", "latents_bad_argument"),
                      call = NULL))
}

#' @noRd
#' @export
parameter_inference.multilpa_known_class <- function(
    x, data = NULL, level = 0.95, step = 1e-4,
    vcov_type = c("observed", "robust", "opg"),
    adjust = .multilpa_p_adjust_methods, method = c("wald", "bootstrap"),
    iter = 199L, n_starts = 10L, max_iter = 1000L, tol = 1e-8, seed = NULL,
    boundary = c("error", "fix")) {
  if (!is.null(data)) {
    stop(errorCondition(paste(
      "A fit with known classes carries its data; call parameter_inference(x)",
      "without `data`."), class = "latents_bad_argument", call = NULL))
  }
  method <- .latents_match_arg(method, c("wald", "bootstrap"), "method")
  if (identical(method, "bootstrap")) {
    stop(errorCondition(paste(
      "The bootstrap is not available for a fit with known classes; its Wald",
      "inference is."), class = "latents_unsupported_inference", call = NULL))
  }
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1,
    "`step` must be a single positive number" =
      is.numeric(step) && length(step) == 1L && is.finite(step) && step > 0)
  .latents_known_inference(
    x, level = level, step = step,
    vcov_type = .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type"),
    adjust = .latents_match_arg(adjust, .multilpa_p_adjust_methods, "adjust"),
    boundary = .latents_match_arg(boundary, c("error", "fix"), "boundary"))
}

#' Wald inference of a known-class fit
#'
#' `"full"` and `"measurement"` read the estimating fit's own inference, whose
#' measurement is common to the known classes (`known_class` `NA`); `"none"`
#' stacks the separate fits', whose information is block diagonal; `"means"`
#' differentiates the joint likelihood (`.latents_known_means_inference()`).
#' The known-class proportions are multinomial, with information
#' `n / (p (1 - p))` on the proportion and no covariance with the rest.
#'
#' With `covariance = TRUE` the table also carries the covariance matrix of
#' its estimates (attribute `"covariance"`, one row and column per row of the
#' table, named as [coef()] names them; `NA` for a parameter held at a
#' bound), from the same information as the standard errors, so
#' `sqrt(diag())` of it is the `standard_error` column. The separate fits of
#' `"none"` are independent, so their blocks are; the known-class proportions
#' have the multinomial covariance `(diag(p) - p p') / n`.
#'
#' @param x A known-class fit.
#' @param level,step,vcov_type,adjust,boundary As in [parameter_inference()].
#' @param covariance Whether to attach the covariance matrix.
#' @return The inference table with a leading `known_class` column.
#' @noRd
.latents_known_inference <- function(x, level = 0.95, step = 1e-4,
                                     vcov_type = "observed", adjust = "none",
                                     boundary = "error", covariance = FALSE) {
  levels <- x$known_class$levels
  # The engine's table with its covariance aligned to its rows; the covariance
  # is read by name, so a parameter held at a bound (`boundary = "fix"`),
  # which has no row in it, gets NA.
  engine <- function(fit) {
    table <- .latents_inference(fit, level = level, step = step, vcov_type = vcov_type,
                                adjust = "none", boundary = boundary)
    estimated <- attr(table, "covariance")
    table <- table[table$level != "group", , drop = FALSE]
    found <- match(.multilpa_parameter_names(table), rownames(estimated))
    stopifnot("every estimate of the engine has its covariance" =
                identical(boundary, "fix") || !anyNA(found))
    aligned <- matrix(NA_real_, nrow(table), nrow(table))
    present <- !is.na(found)
    aligned[present, present] <- estimated[found[present], found[present]]
    list(table = table, covariance = aligned)
  }
  tagged <- function(table, label) {
    cbind(data.frame(known_class = rep(label, nrow(table)), stringsAsFactors = FALSE),
          table)
  }
  parts <- switch(x$invariance,
    full = {
      part <- engine(x$estimation[[1L]])
      part$table$term[part$table$level == "profile"] <- NA_character_
      list(rows = tagged(part$table, NA_character_), covariance = part$covariance)
    },
    measurement = {
      part <- engine(x$estimation[[1L]])
      table <- part$table
      class <- match(sub("^group_class_", "", table$term), seq_along(levels))
      label <- ifelse(table$level == "profile", levels[class], NA_character_)
      table$term[table$level == "profile"] <- NA_character_
      list(rows = cbind(data.frame(known_class = label, stringsAsFactors = FALSE), table),
           covariance = part$covariance)
    },
    none = {
      blocks <- lapply(seq_along(levels), function(class) {
        part <- engine(x$views[[class]])
        table <- part$table
        # A separate fit's sandwich carries its own n_h / (n_h - 1); the joint
        # model's, over all n units, carries n / (n - 1).
        if (identical(vcov_type, "robust")) {
          ratio <- sqrt(.inference_cluster_factor(x$n_observations) /
                          .inference_cluster_factor(x$known_class$counts[[class]]))
          table <- .latents_known_rescale(table, ratio, level, x$continuous)
          part$covariance <- part$covariance * ratio^2
        }
        table$term[table$level == "profile"] <- NA_character_
        list(rows = tagged(table, levels[[class]]), covariance = part$covariance)
      })
      list(rows = do.call(rbind, lapply(blocks, `[[`, "rows")),
           covariance = .latents_block_diagonal(lapply(blocks, `[[`, "covariance")))
    },
    means = {
      table <- .latents_known_means_inference(x, level, step, vcov_type)
      list(rows = structure(table, covariance = NULL),
           covariance = attr(table, "covariance"))
    })
  rows <- parts$rows
  proportions <- unname(x$known_class$proportions)
  standard_error <- sqrt(proportions * (1 - proportions) / x$n_observations)
  critical <- .inference_critical(level, "upper")
  bounds <- .multilpa_wald_bounds(proportions, standard_error,
                                  rep("probability", length(levels)), critical)
  known_rows <- data.frame(
    known_class = levels, level = "known_class", outcome = levels,
    term = NA_character_, parameter = "probability", estimate = proportions,
    standard_error = standard_error, statistic = NA_real_, p_value = NA_real_,
    p_adjusted = NA_real_, conf_low = bounds$low, conf_high = bounds$high,
    stringsAsFactors = FALSE)
  result <- rbind(rows[names(known_rows)], known_rows)
  result$p_adjusted <- stats::p.adjust(result$p_value, method = adjust)
  row.names(result) <- NULL
  attr(result, "adjust") <- adjust
  attr(result, "vcov_type") <- vcov_type
  attr(result, "level") <- level
  if (isTRUE(covariance)) {
    multinomial <- (diag(proportions, length(proportions)) - tcrossprod(proportions)) /
      x$n_observations
    joint <- .latents_block_diagonal(list(parts$covariance, multinomial))
    stopifnot("one covariance row per estimate" = nrow(joint) == nrow(result))
    names <- .latents_known_coefficient_names(result)
    dimnames(joint) <- list(names, names)
    attr(result, "covariance") <- joint
  }
  result
}

#' A block-diagonal matrix
#' @param blocks A list of square matrices.
#' @return The matrix with `blocks` on its diagonal and zeros elsewhere.
#' @noRd
.latents_block_diagonal <- function(blocks) {
  sizes <- vapply(blocks, nrow, integer(1))
  ends <- cumsum(sizes)
  total <- sum(sizes)
  do.call(rbind, lapply(seq_along(blocks), function(index) {
    size <- sizes[[index]]
    cbind(matrix(0, size, ends[[index]] - size), unname(blocks[[index]]),
          matrix(0, size, total - ends[[index]]))
  }))
}

#' The names of a known-class fit's coefficients
#'
#' The decomposition `level.parameter.outcome.term` every fit of the package
#' uses ([coef()]), with `known_class_<value>.` in front of a parameter of one
#' known class; a parameter shared by every known class has no prefix, and a
#' known class's own proportion is `known_class.probability.<value>`.
#' @param table The inference table of a known-class fit.
#' @return One unique name per row.
#' @noRd
.latents_known_coefficient_names <- function(table) {
  stem <- .multilpa_parameter_names(table)
  own <- !is.na(table$known_class) & table$level != "known_class"
  names <- ifelse(own, paste0("known_class_", table$known_class, ".", stem), stem)
  stopifnot("coefficient names are unique" = !anyDuplicated(names))
  names
}

#' Multiply the standard errors of an inference table by a constant
#' @param table An inference table.
#' @param ratio The factor.
#' @param level The confidence level.
#' @param continuous The continuous indicators.
#' @return `table` with standard errors, tests and intervals recomputed.
#' @noRd
.latents_known_rescale <- function(table, ratio, level, continuous) {
  table$standard_error <- table$standard_error * ratio
  tested <- !is.na(table$statistic)
  table$statistic[tested] <- table$estimate[tested] / table$standard_error[tested]
  table$p_value[tested] <- 2 * stats::pnorm(-abs(table$statistic[tested]))
  bounds <- .multilpa_wald_bounds(table$estimate, table$standard_error,
                                  .multilpa_interval_kind(table$parameter, table$term,
                                                          continuous),
                                  .inference_critical(level, "upper"))
  table$conf_low <- bounds$low
  table$conf_high <- bounds$high
  table
}

#' Wald inference of the shared-means model
#'
#' The model's coordinates are the shared means and, for every known class,
#' the rest of that class's single-level coordinates (spread, response logits,
#' class-size logits). Its log likelihood is the sum of the classes' views at
#' those coordinates, so its gradient is the classes' engine scores with the
#' mean blocks added, and its observed information the finite-difference
#' Jacobian of that gradient, as for every other profile model. The natural
#' parameters follow by the delta method through each view's own Jacobian.
#'
#' @param x A known-class fit with `invariance = "means"`.
#' @param level,step,vcov_type As in [parameter_inference()].
#' @return The inference table, `known_class` `NA` for the shared means.
#' @noRd
.latents_known_means_inference <- function(x, level, step, vcov_type) {
  if (!isTRUE(x$converged)) {
    stop(errorCondition("Inference requires a converged fit.",
                        class = "latents_no_converge", call = NULL))
  }
  views <- x$views
  bound <- vapply(views, function(view) {
    isTRUE(view$boundary) || any(unlist(view$response_probabilities) <=
                                   .multilpa_probability_floor(view)) ||
      any(view$profile_probabilities <= 0)
  }, logical(1))
  if (any(bound)) {
    stop(errorCondition("Wald inference is unavailable for a bound-active fit.",
                        class = "latents_boundary_fit", call = NULL))
  }
  centers <- colMeans(do.call(rbind, lapply(views, function(view) {
    matrix(colMeans(view$indicator_data, na.rm = TRUE), 1L)
  })))
  prepared <- lapply(views, function(view) {
    centred <- view
    centred$means <- sweep(view$means, 2L, centers, "-")
    list(view = view, centred = centred,
         x = sweep(view$indicator_data, 2L, centers, "-"),
         codes = view$categorical_data,
         theta = unname(.multilpa_coefficients(centred, "unconstrained")),
         scale = .multilpa_coordinate_scale(view))
  })
  n_means <- length(views[[1L]]$means)
  widths <- vapply(prepared, function(part) length(part$theta) - n_means, numeric(1))
  offsets <- n_means + c(0, cumsum(widths))[seq_along(widths)]
  pieces <- function(phi) {
    lapply(seq_along(prepared), function(class) {
      c(phi[seq_len(n_means)], phi[offsets[[class]] + seq_len(widths[[class]])])
    })
  }
  phi <- c(prepared[[1L]]$theta[seq_len(n_means)],
           unlist(lapply(prepared, function(part) part$theta[-seq_len(n_means)])))
  scale <- c(prepared[[1L]]$scale[seq_len(n_means)],
             unlist(lapply(prepared, function(part) part$scale[-seq_len(n_means)])))
  objective <- function(values) {
    thetas <- pieces(values)
    -sum(vapply(seq_along(prepared), function(class) {
      part <- prepared[[class]]
      .multilpa_expectation(part$x, part$view$group_index,
                            .multilpa_decode(thetas[[class]], part$view),
                            part$codes)$log_likelihood
    }, numeric(1)))
  }
  gradient <- function(values) {
    thetas <- pieces(values)
    scores <- lapply(seq_along(prepared), function(class) {
      part <- prepared[[class]]
      .multilpa_score(thetas[[class]], part$x, part$centred, part$codes)
    })
    c(Reduce(`+`, lapply(scores, function(score) score[seq_len(n_means)])),
      unlist(lapply(scores, function(score) score[-seq_len(n_means)])))
  }
  fitted <- -objective(phi) + x$known_log_likelihood
  stopifnot("the coordinates reproduce the fitted log likelihood" =
              abs(fitted - x$log_likelihood) <= 1e-8 * (1 + abs(x$log_likelihood)))
  information <- .multilpa_observed_hessian(
    function(displacement) objective(phi + displacement * scale),
    function(displacement) gradient(phi + displacement * scale) * scale,
    scale, step)
  scaled_inverse <- information$inverse
  if (vcov_type %in% c("robust", "opg")) {
    if (x$n_observations <= length(phi)) {
      stop(errorCondition(sprintf(paste(
        "Robust and OPG inference need more units than parameters; this fit has",
        "%d units and %d parameters."), x$n_observations, length(phi)),
        class = "latents_too_few_groups", call = NULL))
    }
    unit_scores <- do.call(rbind, lapply(seq_along(prepared), function(class) {
      part <- prepared[[class]]
      scores <- .multilpa_group_scores(part$theta, part$x, part$centred, part$codes)
      full <- matrix(0, nrow(scores), length(phi))
      full[, seq_len(n_means)] <- scores[, seq_len(n_means), drop = FALSE]
      full[, offsets[[class]] + seq_len(widths[[class]])] <-
        scores[, -seq_len(n_means), drop = FALSE]
      full
    }))
    cross <- .multilpa_cross_product(sweep(unit_scores, 2L, scale, "*"))
    scaled_inverse <- if (identical(vcov_type, "opg")) .multilpa_opg_inverse(cross) else
      .inference_sandwich(scaled_inverse, cross, nrow(unit_scores))
  }
  covariance <- scaled_inverse * tcrossprod(scale)
  # The natural parameters: the shared means once, then each class's own.
  blocks <- lapply(seq_along(prepared), function(class) {
    view <- prepared[[class]]$view
    labels <- .multilpa_coefficient_labels(view, "natural")
    estimates <- unname(.multilpa_coefficients(view, "natural"))
    jacobian <- .multilpa_inference_jacobian(view)
    keep <- labels$level != "group" & (class == 1L | labels$parameter != "mean")
    placed <- matrix(0, sum(keep), length(phi))
    placed[, seq_len(n_means)] <- jacobian[keep, seq_len(n_means), drop = FALSE]
    placed[, offsets[[class]] + seq_len(widths[[class]])] <-
      jacobian[keep, n_means + seq_len(widths[[class]]), drop = FALSE]
    shared <- labels$parameter[keep] == "mean"
    list(labels = labels[keep, , drop = FALSE], estimates = estimates[keep],
         jacobian = placed,
         known_class = ifelse(shared, NA_character_, .latents_known_label(x, class)))
  })
  jacobian <- do.call(rbind, lapply(blocks, `[[`, "jacobian"))
  natural <- .inference_delta_covariance(jacobian, covariance)
  standard_errors <- sqrt(pmax(diag(natural), 0))
  labels <- do.call(rbind, lapply(blocks, `[[`, "labels"))
  estimates <- unlist(lapply(blocks, `[[`, "estimates"))
  critical <- .inference_critical(level, "upper")
  statistic <- ifelse(is.finite(standard_errors) & standard_errors > 0,
                      estimates / standard_errors, NA_real_)
  bounded <- labels$parameter %in% c("variance", "probability", "response")
  statistic[bounded] <- NA_real_
  bounds <- .multilpa_wald_bounds(estimates, standard_errors,
                                  .multilpa_interval_kind(labels$parameter, labels$term,
                                                          x$continuous), critical)
  labels$term[labels$level == "profile"] <- NA_character_
  table <- data.frame(known_class = unlist(lapply(blocks, `[[`, "known_class")),
                      labels, estimate = estimates, standard_error = standard_errors,
                      statistic = statistic, p_value = 2 * stats::pnorm(-abs(statistic)),
                      p_adjusted = NA_real_, conf_low = bounds$low, conf_high = bounds$high,
                      row.names = NULL, stringsAsFactors = FALSE)
  # The covariance of these rows, for vcov(); .latents_known_inference()
  # drops it from what parameter_inference() returns.
  attr(table, "covariance") <- unname(natural)
  table
}

#' Classify rows into the known classes from their indicators
#'
#' The model's probability of each known class given a row's indicators,
#'
#'   P(h | y) = P(h) f_h(y) / sum_g P(g) f_g(y),
#'
#' with P(h) the known class's proportion in the fitted data and f_h the
#' density of the indicators in known class h, a mixture over its profiles:
#' the discriminant rule of a mixture fitted within each class (Hastie and
#' Tibshirani, 1996; `mclust::MclustDA()` under `invariance = "none"`, Fraley
#' and Raftery, 2002). The known-class column is not read, so rows whose
#' class is unknown are classified.
#' @param object A `multilpa_known_class` fit.
#' @param newdata `NULL` for the fitted rows, or a data frame with the
#'   indicators.
#' @return A data frame, one row per row: `row`, `known_class` (the most
#'   probable known class), `posterior` (its probability) and one
#'   `probability_<known class>` column per known class.
#' @references Hastie, T., & Tibshirani, R. (1996). Discriminant analysis by
#'   Gaussian mixtures. Journal of the Royal Statistical Society B, 58,
#'   155-176. Fraley, C., & Raftery, A. E. (2002). Model-based clustering,
#'   discriminant analysis, and density estimation. Journal of the American
#'   Statistical Association, 97, 611-631.
#' @noRd
.latents_known_classify <- function(object, newdata) {
  known <- object$known_class
  if (is.null(newdata)) {
    # The fitted rows, from the views that hold them, in the data's order.
    held <- lapply(object$views, function(view) .latents_simulate_design(view)[object$vars])
    rows <- unlist(lapply(seq_along(object$views), function(class) {
      which(known$index == class)
    }), use.names = FALSE)
    newdata <- do.call(rbind, unname(held))[order(rows), , drop = FALSE]
    row.names(newdata) <- NULL
  } else {
    .latents_check_data_frame(newdata, substitute(newdata))
  }
  n <- nrow(newdata)
  log_density <- vapply(object$views, function(view) {
    predicted <- stats::predict(view, newdata, type = "density")
    out <- rep(NA_real_, n)
    out[predicted$row] <- predicted$log_density
    out
  }, numeric(n))
  joint <- sweep(matrix(log_density, n, length(known$levels)), 2L,
                 log(as.numeric(known$proportions)), "+")
  top <- apply(joint, 1L, max)
  posterior <- exp(joint - (top + log(rowSums(exp(joint - top)))))
  modal <- max.col(posterior, ties.method = "first")
  probabilities <- stats::setNames(as.data.frame(posterior),
                                   paste0("probability_", known$levels))
  cbind(data.frame(row = seq_len(n), known_class = known$levels[modal],
                   posterior = posterior[cbind(seq_len(n), modal)],
                   stringsAsFactors = FALSE),
        probabilities)
}

#' @noRd
#' @export
predict.multilpa_known_class <- function(object, newdata = NULL,
                                         type = c("class", "posterior", "density",
                                                  "known_class"), ...) {
  type <- .latents_match_arg(type, c("class", "posterior", "density", "known_class"),
                             "type")
  .latents_warn_unused_arguments(list(...), "predict()",
                                 "It takes `newdata` and `type`.")
  if (identical(type, "known_class")) return(.latents_known_classify(object, newdata))
  variable <- object$known_class$variable
  if (is.null(newdata)) {
    index <- object$known_class$index
  } else {
    .latents_check_data_frame(newdata, substitute(newdata))
    if (!variable %in% names(newdata)) {
      stop(errorCondition(sprintf(
        "`newdata` needs the known-class column `%s`.", variable),
        class = "latents_bad_data", call = NULL))
    }
    value <- as.character(newdata[[variable]])
    index <- match(value, object$known_class$levels)
    if (anyNA(index)) {
      stop(errorCondition(sprintf(paste(
        "`newdata` has known classes the fit does not (%s); it was fitted to %s."),
        paste(unique(value[is.na(index)]), collapse = ", "),
        paste(object$known_class$levels, collapse = ", ")),
        class = "latents_bad_data", call = NULL))
    }
  }
  rows <- split(seq_along(index), factor(index, levels = seq_along(object$views)))
  pieces <- lapply(seq_along(object$views), function(class) {
    if (length(rows[[class]]) == 0L) return(NULL)
    predicted <- stats::predict(
      object$views[[class]],
      if (is.null(newdata)) NULL else newdata[rows[[class]], , drop = FALSE],
      type = type)
    predicted$row <- rows[[class]][predicted$row]
    cbind(data.frame(known_class = rep(.latents_known_label(object, class),
                                       nrow(predicted)), stringsAsFactors = FALSE),
          predicted)
  })
  result <- do.call(rbind, Filter(Negate(is.null), pieces))
  result <- result[order(result$row), c("row", setdiff(names(result), "row")), drop = FALSE]
  row.names(result) <- NULL
  # The views carry no names; the fit's go in on the way out.
  .latents_relabel(result, object)
}

#' @noRd
#' @export
plot.multilpa_known_class <- function(x, main = NULL, subtitle = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "plot()",
    "It draws the measurement model in every known class; style it with ggplot2.")
  .gg_require()
  unit <- if (length(x$continuous) == 0L) "Class" else "Profile"
  if (length(x$continuous) > 0L) {
    table <- .latents_known_stack(x, function(view, class) {
      means <- x$parameters[[class]]$means
      data.frame(profile = rep(seq_len(x$n_profiles), times = length(x$continuous)),
                 item = factor(rep(x$continuous, each = x$n_profiles),
                               levels = x$continuous),
                 value = as.vector(means))
    })
    y_label <- "Mean"
  } else {
    table <- .latents_known_stack(x, function(view, class) {
      responses <- .multilpa_response_frame(view, standard_errors = FALSE)
      data.frame(profile = responses$profile,
                 item = paste0(responses$indicator, ": ", responses$category),
                 value = responses$probability)
    })
    table$item <- factor(table$item, levels = unique(table$item))
    y_label <- "Response probability"
  }
  # A labelled fit shows its names and colours; otherwise the profiles are
  # numbered and coloured in the order of their numbers.
  names <- .latents_names(x, "profiles", paste(unit, seq_len(x$n_profiles)))
  table$profile <- factor(names[table$profile], levels = names)
  table$known_class <- factor(table$known_class, levels = x$known_class$levels)
  colours <- .latents_colours(x, "profiles", rep(.gg_class_palette,
                                                 length.out = x$n_profiles))
  ggplot2::ggplot(table, ggplot2::aes(item, value, group = profile, colour = profile,
                                      shape = profile, linetype = profile)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::facet_wrap(~known_class, labeller = ggplot2::label_both) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_shape_manual(values = rep(c(16L, 17L, 15L, 18L, 8L, 3L),
                                             length.out = x$n_profiles)) +
    ggplot2::labs(x = NULL, y = y_label) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)) +
    .gg_titles(main, subtitle,
               sprintf("%s in each known class of %s", if (unit == "Class")
                 "Response probabilities" else "Profile means", x$known_class$variable),
               sprintf("Invariance \"%s\": %s", x$invariance,
                       .latents_known_phrase(x$invariance)))
}
