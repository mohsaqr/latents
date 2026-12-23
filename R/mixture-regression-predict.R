utils::globalVariables(c("predictor_value", "outcome", "class_label",
                         "position", "certainty", "category_label"))

# predict(), simulate() and plot() for mixture_regression() fits.

#' The zero-inflation design of new rows, in the fitted columns
#'
#' @param spec A fitted specification with inflation covariates.
#' @param rows A data frame holding the inflation covariates.
#' @return A rows-by-slopes matrix.
#' @noRd
.mixture_inflation_rows <- function(spec, rows) {
  blueprint <- spec$inflation_design
  frame <- stats::model.frame(blueprint$terms, rows, xlev = blueprint$xlevels,
                              na.action = stats::na.fail)
  design <- stats::model.matrix(blueprint$terms, frame,
                                contrasts.arg = blueprint$contrasts)
  if (any(!is.finite(design))) {
    stop(errorCondition("The evaluated zero-inflation design must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  design[, colnames(spec$inflation_x), drop = FALSE]
}

#' Rebuild a specification on new data with the fitted design
#'
#' Uses the fit's terms and factor levels, so a new data frame yields columns
#' in the fitted order. The outcome is resolved only when `with_response`.
#'
#' @param object A `latents_mixture_regression` fit.
#' @param newdata A data frame.
#' @param with_response Whether the outcome must be present.
#' @return A specification list usable by the engine.
#' @noRd
.mixture_new_spec <- function(object, newdata, with_response) {
  spec <- object$spec
  new <- .mixture_prediction_regression(spec, newdata, with_response)
  membership_matrix <- function(name) {
    blueprint <- spec[[paste0(name, "_design")]] %||%
      .mixture_membership_design(spec[[name]], spec$model_data)
    frame <- stats::model.frame(blueprint$terms, newdata,
                                xlev = blueprint$xlevels,
                                na.action = stats::na.fail)
    design <- stats::model.matrix(blueprint$terms, frame,
                                   contrasts.arg = blueprint$contrasts)
    if (any(!is.finite(design))) {
      stop(errorCondition("The evaluated membership design must be finite.",
                          class = "latents_bad_data", call = NULL))
    }
    design
  }
  row_membership <- membership_matrix("membership")
  if (.mixture_inflation_regressed(spec)) {
    new$inflation_x <- .mixture_inflation_rows(spec, newdata)
  }
  if (!is.null(spec$id) && (!identical(spec$nesting, "observation") ||
                            with_response || spec$id %in% names(newdata))) {
    if (!spec$id %in% names(newdata)) {
      stop(errorCondition(sprintf(
        "`newdata` needs the grouping column `%s` for this model.", spec$id),
        class = "latents_bad_data", call = NULL))
    }
    if (anyNA(newdata[[spec$id]])) {
      stop(errorCondition("The grouping column in `newdata` has missing values.",
                          class = "latents_bad_data", call = NULL))
    }
    new$group_levels <- sort(unique(newdata[[spec$id]]))
    new$group_index <- match(newdata[[spec$id]], new$group_levels)
    new$n_groups <- length(new$group_levels)
  }
  new$w <- switch(spec$nesting,
    observation = row_membership,
    group = .mixture_group_design(row_membership, new$group_index,
                                 "membership"),
    "two-level" = row_membership[, colnames(spec$w), drop = FALSE])
  if (identical(spec$nesting, "two-level")) {
    new$v <- .mixture_group_design(
      membership_matrix("group_membership"),
      new$group_index, "group_membership")
  }
  new
}

#' Evaluate the regression part without constructing membership groups
#' @param spec A fitted specification.
#' @param newdata Data frame of predictor rows.
#' @param with_response Whether to evaluate the response too.
#' @return The specification with its regression design and response replaced.
#' @noRd
.mixture_prediction_regression <- function(spec, newdata, with_response) {
  stopifnot("`newdata` must be a data frame" = is.data.frame(newdata))
  model_terms <- if (with_response) spec$terms else
    stats::delete.response(spec$terms)
  frame <- stats::model.frame(model_terms, newdata, xlev = spec$xlevels,
                              na.action = stats::na.fail)
  full_design <- stats::model.matrix(model_terms, frame,
                                     contrasts.arg = spec$contrasts)
  new <- spec
  new$n <- nrow(newdata)
  new$x <- full_design[, colnames(spec$x), drop = FALSE]
  new$z <- full_design[, colnames(spec$z), drop = FALSE]
  new$offset <- as.numeric(stats::model.offset(frame) %||% rep(0, new$n))
  if (any(!is.finite(full_design)) || any(!is.finite(new$offset))) {
    stop(errorCondition("The evaluated regression design and offsets must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  new$kept_rows <- seq_len(new$n)
  if (with_response) {
    response <- .mixture_response(stats::model.response(frame), spec$family,
                                  spec$category_levels %||% spec$binary_levels)
    new$y <- response$y
    new$trials <- response$trials
    if (identical(spec$family, "censored_normal") &&
        any(new$y < spec$bounds[["lower"]] | new$y > spec$bounds[["upper"]])) {
      stop(errorCondition(sprintf(paste(
        "The censored outcome must lie within the fitted censoring points",
        "[%s, %s]; a value beyond them cannot be observed under the model."),
        format(spec$bounds[["lower"]]), format(spec$bounds[["upper"]])),
        class = "latents_bad_data", call = NULL))
    }
    new$log_normalizer <- switch(spec$family,
      gaussian = ,
      censored_normal = rep(0, new$n),
      binomial = lchoose(response$trials, response$y),
      poisson = ,
      zero_inflated_poisson = ,
      zero_inflated_negative_binomial = ,
      negative_binomial = -lgamma(response$y + 1),
      beta = ,
      ordinal = ,
      nominal = rep(0, new$n))
  } else {
    new$y <- rep(0, new$n)
    new$trials <- rep(1, new$n)
    new$log_normalizer <- rep(0, new$n)
  }
  new
}

#' Prior class probabilities of every row, before seeing its outcome
#' @noRd
.mixture_row_priors <- function(spec, params) {
  switch(spec$nesting,
    observation = exp(.mixture_log_softmax(spec$w, params$gamma)),
    group = exp(.mixture_log_softmax(spec$w, params$gamma))[
      spec$group_index, , drop = FALSE],
    "two-level" = {
      eta <- exp(.mixture_log_softmax(spec$v, params$delta))
      Reduce(`+`, lapply(seq_len(spec$n_group_classes), function(h) {
        eta[spec$group_index, h] * exp(.mixture_log_softmax(
          .mixture_two_level_design(spec, h), params$class_logits))
      }))
    })
}

#' @rdname latents-predict
#' @importFrom stats predict
#' @export
predict.latents_mixture_regression <- function(object, newdata = NULL,
                                   type = c("response", "class_response",
                                            "posterior", "probabilities"), ...,
                                   trials = NULL) {
  type <- .latents_match_formal(type)
  categorical <- object$spec$family %in% c("ordinal", "nominal")
  if (identical(type, "probabilities") && !categorical) {
    stop(errorCondition(paste(
      "`type = \"probabilities\"` gives category probabilities of an ordinal",
      "or nominal outcome; use \"response\" or \"class_response\" for this family."),
      class = "latents_bad_argument", call = NULL))
  }
  spec <- if (is.null(newdata)) object$spec else
    .mixture_prediction_data(.mixture_new_spec(
      object, newdata, identical(type, "posterior")))
  if (identical(spec$family, "binomial")) {
    resolved <- .mixture_prediction_trials(object, newdata, spec, trials,
                                            identical(type, "posterior"))
    spec$trials <- resolved
  } else if (!is.null(trials)) {
    stop(errorCondition("`trials` applies only to binomial predictions.",
                        class = "latents_bad_argument", call = NULL))
  }
  params <- object$params
  if (identical(type, "posterior")) {
    refit <- object
    refit$spec <- spec
    refit$expectation <- .mixture_expectation(spec, params, weighted = FALSE)
    return(.mixture_assignment_table(refit))
  }
  priors <- .mixture_row_priors(spec, params)
  if (identical(spec$family, "nominal")) {
    # An unordered outcome has no mean: "response" is each row's category
    # probabilities under its class mixture, and "class_response" those of
    # every class (the "probabilities" table).
    if (identical(type, "response")) return(.nominal_response_table(spec, params, priors))
    return(.nominal_probability_table(spec, params, priors))
  }
  if (identical(type, "probabilities")) {
    return(.ordinal_probability_table(spec, params, priors))
  }
  means <- .mixture_class_means(spec, params)
  if (identical(type, "response")) {
    return(data.frame(row = spec$kept_rows, fitted = rowSums(priors * means)))
  }
  data.frame(row = rep(spec$kept_rows, spec$n_classes),
             class = rep(paste0("class_", seq_len(spec$n_classes)),
                         each = spec$n),
             prior = as.vector(priors), fitted = as.vector(means))
}

#' Translate evaluated prediction-data failures into the public condition
#' @param expression A prediction specification or response expression.
#' @return Its value, or an error of class `latents_bad_data`.
#' @noRd
.mixture_prediction_data <- function(expression) {
  tryCatch(expression, error = function(condition) {
    stop(errorCondition(conditionMessage(condition), class = "latents_bad_data",
                        call = NULL))
  })
}

#' Resolve binomial exposure without changing the units of a prediction
#'
#' The training response gives the fitted trial counts. New counts can come
#' from an explicit vector/column, or the evaluated response when supplied.
#' Without either, an aggregated fit cannot assume one trial per new row.
#' @param object A fitted mixture regression.
#' @param newdata `NULL` or the new data frame.
#' @param spec The specification prepared for prediction.
#' @param trials `NULL`, a numeric vector, or a column name.
#' @param posterior Whether the outcome is being used to classify rows.
#' @return A numeric trial-count vector of length `spec$n`.
#' @noRd
.mixture_prediction_trials <- function(object, newdata, spec, trials, posterior) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!is.null(trials)) {
    if (is.character(trials) && length(trials) == 1L && !is.na(trials)) {
      frame <- newdata %||% object$spec$model_data
      if (!trials %in% names(frame)) bad_data("`trials` names no column of the prediction data.")
      trials <- frame[[trials]]
    }
    if (!is.numeric(trials) || !is.null(dim(trials)) ||
        !length(trials) %in% c(1L, spec$n) || any(!is.finite(trials)) ||
        any(trials < 0) ||
        any(abs(trials - round(trials)) > sqrt(.Machine$double.eps))) {
      bad_data("`trials` must be finite, non-negative whole numbers: one value or one per prediction row.")
    }
    if (length(trials) == 1L) trials <- rep(trials, spec$n)
    trials <- as.numeric(trials)
    if (posterior && !isTRUE(all.equal(trials, as.numeric(spec$trials)))) {
      bad_data("For posterior prediction, `trials` must agree with the observed binomial response.")
    }
    return(trials)
  }
  if (is.null(newdata) || posterior) return(spec$trials)
  response <- attr(object$spec$terms, "variables")[[2L]]
  counts <- any(object$spec$trials != 1) || is.matrix(.mixture_prediction_data(
    eval(response, object$spec$model_data, environment(object$spec$terms))))
  if (!counts) return(rep(1, spec$n))
  if (all(all.vars(response) %in% names(newdata))) {
    return(.mixture_prediction_data(.mixture_response(
      eval(response, newdata, environment(object$spec$terms)), "binomial"))$trials)
  }
  bad_data(paste("Binomial count predictions need `trials` or the response",
                 "columns in `newdata`; trial counts cannot be inferred from predictors alone."))
}

#' @rdname latents-predict
#' @importFrom stats simulate
#' @export
simulate.latents_mixture_regression <- function(object, nsim = 1, seed = NULL, ...) {
  .latents_require("`nsim` must be a single positive integer" = .mixture_is_count(nsim))
  .mixture_with_seed(seed, {
    draws <- lapply(seq_len(nsim), function(i) .mixture_draw(object))
    stats::setNames(as.data.frame(draws), paste0("sim_", seq_len(nsim)))
  })
}

#' One simulated outcome vector
#' @param object A `latents_mixture_regression` fit.
#' @param with_class Whether to return the classes the rows were drawn from
#'   beside the outcome (a Monte Carlo study matches a refit's classes to
#'   them).
#' @return One value per fitted row; with `with_class`, a list with that
#'   vector (`outcome`) and each fitted row's class (`class`).
#' @noRd
.mixture_draw <- function(object, with_class = FALSE) {
  spec <- object$spec
  params <- object$params
  classes <- switch(spec$nesting,
    observation = .latents_draw_rows(exp(.mixture_log_softmax(spec$w,
                                                              params$gamma))),
    group = .latents_draw_rows(exp(.mixture_log_softmax(
      spec$w, params$gamma)))[spec$group_index],
    "two-level" = {
      group_class <- .latents_draw_rows(exp(.mixture_log_softmax(
        spec$v, params$delta)))[spec$group_index]
      by_group_class <- lapply(seq_len(spec$n_group_classes), function(h) {
        exp(.mixture_log_softmax(.mixture_two_level_design(spec, h),
                                params$class_logits))
      })
      probabilities <- Reduce(`+`, lapply(seq_len(spec$n_group_classes),
                                          function(h) {
        by_group_class[[h]] * (group_class == h)
      }))
      .latents_draw_rows(probabilities)
    })
  classes <- pmin(classes, spec$n_classes)
  outcome <- .mixture_draw_outcome(spec, params, classes)
  if (with_class) list(outcome = outcome, class = classes) else outcome
}

#' One simulated outcome vector given each row's class
#'
#' The outcome's part of `.mixture_draw()`, which a model with several
#' outcomes (R/simulate-regressions.R) calls once per outcome with the
#' classes of the units.
#' @param spec The model specification.
#' @param params The parameter list.
#' @param classes Each row's class.
#' @return One value per row: a number, or a category as
#'   `.ordinal_categories()` gives it.
#' @noRd
.mixture_draw_outcome <- function(spec, params, classes) {
  if (identical(spec$family, "ordinal")) return(.ordinal_draw(spec, params, classes))
  if (identical(spec$family, "nominal")) return(.nominal_draw(spec, params, classes))
  eta <- .mixture_linear_predictors(spec, params)[cbind(seq_len(spec$n),
                                                      classes)]
  inflation <- if (.mixture_zero_inflated(spec$family)) {
    .mixture_inflation_probability(spec, params)[cbind(seq_len(spec$n), classes)]
  }
  switch(spec$family,
    gaussian = stats::rnorm(spec$n, eta, sqrt(params$sigma2[classes])),
    censored_normal = pmin(pmax(stats::rnorm(spec$n, eta, sqrt(params$sigma2[classes])),
                                spec$bounds[["lower"]]), spec$bounds[["upper"]]),
    binomial = stats::rbinom(spec$n, spec$trials,
                             .mixture_inverse_link(eta, .mixture_link(spec))),
    poisson = stats::rpois(spec$n, exp(eta)),
    zero_inflated_poisson = stats::rpois(spec$n, exp(eta)) *
      stats::rbinom(spec$n, 1L, 1 - inflation),
    zero_inflated_negative_binomial = stats::rnbinom(
      spec$n, size = 1 / params$sigma2[classes], mu = exp(eta)) *
      stats::rbinom(spec$n, 1L, 1 - inflation),
    negative_binomial = stats::rnbinom(spec$n, size = 1 / params$sigma2[classes],
                                       mu = exp(eta)),
    beta = stats::rbeta(spec$n, stats::plogis(eta) * params$sigma2[classes],
                        stats::plogis(-eta) * params$sigma2[classes]))
}

#' @noRd
#' @export
plot.latents_mixture_regression <-function(x, what = NULL, predictor = NULL,
                                            level = 0.95, main = NULL, subtitle = NULL,
                                            time = NULL, facet = FALSE, persons = 12L,
                                            max_persons = 120L, ...) {
  stopifnot("`x` must be a `latents_mixture_regression` fit" =
              inherits(x, "latents_mixture_regression"))
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  trajectory <- identical(x$spec$nesting, "group")
  trajectory_views <- .mixture_trajectory_views()
  # Naming a `predictor` asks for the fitted-values view, as before. A
  # nominal outcome has no mean trajectory: its default is the category
  # probabilities along a predictor.
  nominal <- identical(x$spec$family, "nominal")
  what <- .latents_match_arg(
    what %||% if (trajectory && is.null(predictor) && !nominal) "trajectories" else "fitted",
    union(.mixture_plot_views(x), trajectory_views), "what")
  if (nominal && what %in% c("trajectories", "individuals")) {
    stop(errorCondition(sprintf(paste(
      "`what = \"%s\"` draws mean trajectories, which a nominal outcome does",
      "not have; draw its category probabilities with `what = \"fitted\"`."), what),
      class = "latents_bad_argument", call = NULL))
  }
  if (what %in% trajectory_views && !trajectory) {
    stop(errorCondition(sprintf(paste(
      "`what = \"%s\"` draws trajectories of persons: fit with `id` and",
      "`class_level = \"group\"`."), what), class = "latents_bad_argument", call = NULL))
  }
  if (trajectory && !identical(what, "fitted")) {
    .gg_require()
    key <- .growth_class_key(x)
    return(switch(what,
      trajectories = .growth_plot_trajectories(x, key, time, facet, max_persons, 0,
                                               level, main, subtitle),
      individuals = .growth_plot_individuals(x, key, time, persons, main, subtitle),
      coefficients = .growth_plot_coefficients(x, key, level, main, subtitle),
      classification = ,
      posteriors = .growth_plot_classification(x, key, main, subtitle)))
  }
  .gg_require()
  drawn <- switch(what,
    fitted = .mixture_plot_fitted(x, predictor, main, subtitle),
    coefficients = .mixture_plot_coefficients(x, level, main, subtitle),
    posteriors = .mixture_plot_posteriors(x, main, subtitle))
  .gg_draw_on_call(drawn)
}

#' The views of a mixture regression that classifies persons
#' @return A character vector of `what` values.
#' @noRd
.mixture_trajectory_views <- function() {
  c("trajectories", "individuals", "classification")
}

#' The views a mixture regression's plot() draws
#'
#' Every fit draws the fitted values, coefficients and posteriors; a fit that
#' classifies persons (`class_level = "group"`) also draws trajectories.
#' @param x A `latents_mixture_regression` fit.
#' @return A character vector of `what` values.
#' @noRd
.mixture_plot_views <- function(x) {
  c("fitted", "coefficients", "posteriors",
    if (identical(x$spec$nesting, "group")) .mixture_trajectory_views())
}

#' @noRd
.mixture_plot_fitted <- function(x, predictor, main, subtitle) {
  if (identical(x$spec$family, "nominal")) {
    return(.nominal_plot_fitted(x, predictor, main, subtitle))
  }
  spec <- x$spec
  frame <- .mixture_model_data(x)
  predictors <- all.vars(stats::delete.response(spec$terms))
  numeric_columns <- predictors[vapply(frame[predictors], is.numeric, logical(1))]
  predictor <- predictor %||% numeric_columns[1L]
  if (is.na(predictor) || !predictor %in% numeric_columns) {
    stop(errorCondition(paste(
      "`what = \"fitted\"` needs a numeric predictor in the formula; name",
      "one with `predictor`."), class = "latents_bad_argument", call = NULL))
  }
  k <- spec$n_classes
  classes <- .latents_names(x, "profiles", paste("class", seq_len(k)))
  modal <- max.col(x$expectation$tau, ties.method = "first")
  observed <- if (identical(spec$family, "binomial") && any(spec$trials > 1)) {
    spec$y / spec$trials
  } else spec$y
  grid_values <- seq(min(frame[[predictor]]), max(frame[[predictor]]),
                     length.out = 100L)
  typical <- .mixture_typical_rows(frame, predictor, grid_values)
  # Class curves need no membership groups: a grid varying a person-level
  # predictor is not one person whose membership covariate changes.
  new_spec <- .mixture_prediction_regression(spec, typical, with_response = FALSE)
  if (.mixture_inflation_regressed(spec)) {
    new_spec$inflation_x <- .mixture_inflation_rows(spec, typical)
  }
  means <- .mixture_class_means(new_spec, x$params)
  if (identical(spec$family, "binomial")) means <- .mixture_inverse_link(
    .mixture_linear_predictors(new_spec, x$params), .mixture_link(spec))
  points <- data.frame(predictor_value = frame[[predictor]], outcome = observed,
                       class_label = factor(classes[modal], levels = classes))
  curves <- data.frame(predictor_value = rep(grid_values, times = k),
                       outcome = as.vector(means),
                       class_label = factor(rep(classes, each = length(grid_values)),
                                            levels = classes))
  ggplot2::ggplot(points, ggplot2::aes(predictor_value, outcome, colour = class_label,
                                       fill = class_label, shape = class_label)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.45) +
    ggplot2::geom_line(data = curves, ggplot2::aes(linetype = class_label),
                       linewidth = 1) +
    .mixture_class_scales(classes, x = x) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = predictor, y = spec$response_name) +
    .gg_titles(main, subtitle, sprintf("%d-class mixture regression", k),
               "Rows marked by their most likely class; a line per class")
}

#' Category probabilities of a nominal fit along one numeric predictor
#'
#' One panel per category; in each, a line per class (its probability of the
#' category, the other predictors at their mean or first level), told apart
#' by colour and line type.
#' @noRd
.nominal_plot_fitted <- function(x, predictor, main, subtitle) {
  spec <- x$spec
  frame <- .mixture_model_data(x)
  predictors <- all.vars(stats::delete.response(spec$terms))
  numeric_columns <- predictors[vapply(frame[predictors], is.numeric, logical(1))]
  predictor <- predictor %||% numeric_columns[1L]
  if (is.na(predictor) || !predictor %in% numeric_columns) {
    stop(errorCondition(paste(
      "`what = \"fitted\"` needs a numeric predictor in the formula; name",
      "one with `predictor`."), class = "latents_bad_argument", call = NULL))
  }
  k <- spec$n_classes
  classes <- .latents_names(x, "profiles", paste("class", seq_len(k)))
  grid_values <- seq(min(frame[[predictor]]), max(frame[[predictor]]), length.out = 100L)
  typical <- .mixture_typical_rows(frame, predictor, grid_values)
  new_spec <- .mixture_prediction_regression(spec, typical, with_response = FALSE)
  table <- .nominal_probability_table(new_spec, x$params,
                                      matrix(1 / k, new_spec$n, k))
  curves <- data.frame(
    predictor_value = grid_values[table$row],
    outcome = table$probability,
    class_label = factor(classes[match(table$class, paste0("class_", seq_len(k)))],
                         levels = classes),
    category_label = factor(table$category, levels = spec$category_levels))
  ggplot2::ggplot(curves, ggplot2::aes(predictor_value, outcome, colour = class_label,
                                       linetype = class_label)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::facet_wrap(ggplot2::vars(category_label)) +
    # Lines only: the colour and line-type scales of the classes.
    Filter(function(scale) any(c("colour", "linetype") %in% scale$aesthetics),
           .mixture_class_scales(classes, x = x)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = predictor, y = sprintf("Probability of %s", spec$response_name)) +
    .gg_titles(main, subtitle, sprintf("%d-class nominal mixture regression", k),
               "Each class's probability of each category; a panel per category")
}

#' The data columns the model used, in fitted row order
#' @noRd
.mixture_model_data <- function(x) {
  x$spec$model_data %||% stop(errorCondition(
    "This fit does not carry its data; refit it with this version of latents.",
    class = "latents_bad_argument", call = NULL))
}

#' Rows varying one predictor, others held at mean or reference level
#' @noRd
.mixture_typical_rows <- function(predictors, predictor, grid_values) {
  typical <- lapply(predictors, function(column) {
    if (is.numeric(column)) mean(column) else if (is.factor(column)) {
      value <- factor(levels(column)[1L], levels = levels(column),
                        ordered = is.ordered(column))
      attr(value, "contrasts") <- attr(column, "contrasts")
      value
    } else column[1L]
  })
  # A model without other predictors (`y ~ 1`) still needs one row per grid
  # value.
  rows <- if (length(typical) == 0L) data.frame(row.names = seq_along(grid_values)) else
    stats::setNames(as.data.frame(lapply(typical, rep, length(grid_values)),
                                  stringsAsFactors = FALSE), names(predictors))
  rows[[predictor]] <- grid_values
  rows
}

#' @noRd
.mixture_plot_coefficients <- function(x, level, main, subtitle) {
  table <- .mixture_table(x, "coefficients", level)
  # A nominal term is one per category but the first: label it with both.
  if (!is.null(table$category)) table$term <- sprintf("%s [%s]", table$term, table$category)
  terms <- unique(table$term)
  classes <- unique(table$class)
  # Classes side by side within each term, the first term at the top.
  offset <- (match(table$class, classes) - (length(classes) + 1) / 2) * 0.18
  table$position <- length(terms) + 1L - match(table$term, terms) + offset
  # "class_2" reads "class 2", or the name given with label_profiles(); a
  # term shared by the classes ("common") keeps its word.
  class_rows <- grepl("^class_[0-9]+$", classes)
  number <- rep(NA_integer_, length(classes))
  number[class_rows] <- as.integer(sub("^class_", "", classes[class_rows]))
  shown <- sub("_", " ", classes)
  shown[class_rows] <- .latents_names(x, "profiles", paste(
    "class", seq_len(x$spec$n_classes)))[number[class_rows]]
  table$class_label <- factor(shown[match(table$class, classes)], levels = shown)
  ggplot2::ggplot(table, ggplot2::aes(estimate, position, colour = class_label,
                                      fill = class_label, shape = class_label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "#999999") +
    ggplot2::geom_segment(ggplot2::aes(x = conf_low, xend = conf_high,
                                       yend = position), linewidth = 0.8,
                         show.legend = FALSE) +
    ggplot2::geom_point(size = 2.8, colour = "grey20") +
    .mixture_class_scales(levels(table$class_label), lines = FALSE, x = x,
                          number = number) +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(terms)), labels = terms) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = sprintf("Estimate with %g%% interval", 100 * level), y = NULL) +
    .gg_titles(main, subtitle, "Class regression coefficients", NULL)
}

#' @noRd
.mixture_plot_posteriors <- function(x, main, subtitle) {
  spec <- x$spec
  posterior <- if (identical(spec$nesting, "group")) x$expectation$group_tau else
    x$expectation$tau
  k <- spec$n_classes
  classes <- .latents_names(x, "profiles", paste("class", seq_len(k)))
  modal <- max.col(posterior, ties.method = "first")
  certainty <- posterior[cbind(seq_len(nrow(posterior)), modal)]
  # A deterministic spread (golden-ratio offsets of each unit's rank within its
  # class), as the fits' own case strips use: no random jitter, no RNG drawn.
  within <- stats::ave(certainty, modal, FUN = \(v) rank(v, ties.method = "first"))
  cases <- data.frame(class_label = factor(classes[modal], levels = classes),
                      position = modal + 0.5 * ((within * 0.618) %% 1 - 0.5),
                      certainty = certainty)
  ggplot2::ggplot(cases, ggplot2::aes(position, certainty, colour = class_label,
                                      fill = class_label, shape = class_label)) +
    ggplot2::geom_hline(yintercept = 1 / k, linetype = "dotted", colour = "#999999") +
    ggplot2::geom_point(size = 1.6, alpha = 0.6) +
    .mixture_class_scales(classes, lines = FALSE, x = x) +
    ggplot2::scale_x_continuous(breaks = seq_len(k), labels = classes) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = NULL, y = "Largest posterior probability") +
    .gg_titles(main, subtitle, "Classification certainty",
               "Each unit's largest posterior probability; dotted line: chance")
}

#' Colour, fill, shape and line-type scales for mixture classes
#' @param classes Class labels, in order.
#' @param lines Whether to add the line-type scale.
#' @param x The fit, whose colours from `label_profiles()` are used.
#' @param number The class number behind each label (`NA` for a label that is
#'   not a class); by default the labels are classes 1, 2, ... in order.
#' @return A list of ggplot2 scales.
#' @noRd
.mixture_class_scales <- function(classes, lines = TRUE, x = NULL,
                                  number = seq_along(classes)) {
  colours <- rep_len(.gg_okabe_ito, length(classes))
  given <- .latents_labelling(x)$profiles_colours
  if (!is.null(given)) {
    known <- !is.na(number) & number <= length(given)
    colours[known] <- given[number[known]]
  }
  colours <- stats::setNames(colours, classes)
  scales <- list(
    ggplot2::scale_colour_manual(values = colours),
    ggplot2::scale_fill_manual(values = colours),
    ggplot2::scale_shape_manual(values = stats::setNames(
      rep_len(.gg_shapes, length(classes)), classes)))
  if (!lines) return(scales)
  c(scales, list(ggplot2::scale_linetype_manual(values = stats::setNames(
    rep_len(c("solid", "dashed", "dotdash", "dotted", "longdash"),
            length(classes)), classes))))
}
