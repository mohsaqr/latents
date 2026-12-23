# Monte Carlo studies of the families fitted by their own engines: mixture
# regressions and growth mixtures, survival and joint models, regressions
# with several outcomes, mixtures with random effects of clusters, two-level,
# categorical and structural factor mixtures, continuous-time transition
# models and transition models with random logits.
#
# The design is that of R/monte-carlo.R (Mplus MONTECARLO): the population is
# the fit, a data set is one draw of simulate(), and the analysis model is
# refitted to it. What differs is how each step is reached:
#
#   * the refit is the fit's own call, its arguments evaluated once where
#     monte_carlo() is called and its `data` replaced by each data set;
#   * the parameters are the coefficients coef() names, their standard errors
#     the square roots of the diagonal of vcov(), their tests and intervals
#     normal on the scale coef() reports;
#   * the classes of a refit are matched to the classes the rows were drawn
#     from, as for the profile models. When the match renames classes, a
#     coefficient is renamed with its class only when the model has that
#     coefficient for every class (`.mc_family_reference_coded()`); every
#     other coefficient is left out of that replication and counted
#     (`n_excluded`).

# The frame monte_carlo() was called from, while a study runs: where the
# arguments of a fit's call are evaluated again.
.mc_state <- new.env(parent = emptyenv())

#' The classes of the fits a study refits by their own call
#' @return A character vector.
#' @noRd
.mc_family_classes <- function() {
  c("latents_known_mixture", "latents_sequential_growth", "latents_occasion_profiles",
    "latents_growth_two_part", "latents_growth_integrated", "latents_growth_mixture",
    "latents_discrete_survival", "latents_survival_mixture", "latents_joint_survival",
    "latents_multivariate_regression", "latents_mixture_regression",
    "latents_multilevel_random", "multilpa_random_lta", "latents_fmm_two_level",
    "multilpa_ct_lta", "latents_fmm_categorical", "latents_fmm_structural")
}

#' Whether a fit is refitted by its own call
#' @param fit A fitted model.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mc_is_family <- function(fit) inherits(fit, .mc_family_classes())

#' Every class monte_carlo() takes
#' @return A character vector.
#' @noRd
.mc_accepted_classes <- function() c(.latents_simulation_classes(), .mc_family_classes())

#' Whether a fit of these families is a transition model
#' @noRd
.mc_family_transition <- function(fit) inherits(fit, c("multilpa_ct_lta", "multilpa_random_lta"))

#' How a draw of a fit becomes a data set
#' @param fit A fit of `.mc_family_classes()`.
#' @return `"units"` (simulate() redraws the fitted data and takes `n`),
#'   `"frame"` (simulate() returns the fitted data with the indicators
#'   drawn), `"rows"` (simulate() returns the outcomes of the fitted rows,
#'   which are placed in the data) or `"column"` (the draw is one outcome
#'   column, placed in the data).
#' @noRd
.mc_family_kind <- function(fit) {
  if (inherits(fit, c("multilpa_ct_lta", "latents_fmm_categorical",
                      "latents_fmm_structural"))) return("units")
  if (inherits(fit, c("multilpa_random_lta", "latents_fmm_two_level"))) return("frame")
  if (inherits(fit, "latents_multilevel_random")) {
    return(if (identical(fit$kind, "profiles")) "frame" else "column")
  }
  if (inherits(fit, c("latents_survival_mixture", "latents_discrete_survival",
                      "latents_joint_survival", "latents_multivariate_regression"))) {
    return("rows")
  }
  "column"
}

#' What a fit of these families is, for a message
#' @noRd
.mc_family_describe <- function(fit) {
  described <- .latents_describe(fit)
  if (startsWith(described, "an object of class")) {
    sprintf("a fit of class \"%s\"", class(fit)[[1L]])
  } else described
}

#' Refuse a fit of these families that a study cannot refit or match
#' @param fit A fit of `.mc_family_classes()`.
#' @return `NULL`, invisibly; raises `latents_unsupported_simulation`.
#' @noRd
.mc_family_refuse <- function(fit) {
  arguments <- if (is.call(fit$call)) names(as.list(fit$call))[-1L] else character()
  reason <- if (inherits(fit, "latents_known_mixture")) {
    paste("its classes are numbered within each known class, and matching them",
          "to the classes the data were drawn from is not implemented")
  } else if (inherits(fit, "latents_sequential_growth")) {
    paste("it has a class variable per outcome, and matching both to the",
          "classes the data were drawn from is not implemented")
  } else if (inherits(fit, "latents_occasion_profiles")) {
    paste("it has its own number of profiles at each occasion, and matching",
          "them to the profiles the data were drawn from is not implemented")
  } else if (inherits(fit, "latents_multilevel_random") &&
             !fit$kind %in% c("profiles", "regression")) {
    paste("a latent class growth model with a random class logit does not keep",
          "the rows a draw is placed in")
  } else if (.mc_n_group_classes(fit) > 1L) {
    paste("matching the group classes of this family to the group classes the",
          "data were drawn from is not implemented")
  } else if (!is.call(fit$call)) {
    "the fit does not carry the call it was made with"
  } else if (any(c("strata", "fpc", "subpopulation", "replicate_weights") %in% arguments)) {
    paste("its sampling design describes the sample it was fitted to, which a",
          "simulated data set is not drawn by")
  }
  if (is.null(reason)) return(invisible(NULL))
  .mc_family_stop(fit, reason)
}

#' Raise the refusal of a fit of these families
#' @noRd
.mc_family_stop <- function(fit, reason) {
  stop(errorCondition(sprintf(
    "monte_carlo() cannot run a study of %s: %s.", .mc_family_describe(fit), reason),
    class = "latents_unsupported_simulation", call = NULL))
}

#' The numbers of classes of a fit of these families
#' @noRd
.mc_family_n_classes <- function(fit) {
  classes <- fit[["n_profiles"]] %||% fit$spec$n_classes %||% fit[["n_classes"]]
  if (length(classes) != 1L) return(NA_integer_)
  as.integer(classes)
}

#' @noRd
.mc_family_n_group_classes <- function(fit) {
  as.integer(fit[["n_group_classes"]] %||% fit$spec$n_group_classes %||% 1L)[[1L]]
}

#' The verb and the arguments of a fit's call, evaluated again
#'
#' The arguments are evaluated once, in the frame monte_carlo() was called
#' from: the fit keeps its call, not the values of the objects the call
#' names, so the study is run where they are still defined.
#' @param fit A fit of `.mc_family_classes()`.
#' @return A list: `name` and `verb` (the fitting function), `arguments`
#'   (the values of every argument but `data`) and `data` (a function of no
#'   argument returning the data the call names).
#' @noRd
.mc_family_call <- function(fit) {
  call <- fit$call
  head <- call[[1L]]
  name <- if (is.symbol(head)) as.character(head) else if (
    is.call(head) && length(head) == 3L && as.character(head[[1L]]) %in% c("::", ":::")) {
    as.character(head[[3L]])
  }
  verbs <- c("mixture_regression", "lta", "fmm", "multilpa", "multilca", "lpa", "lca")
  if (is.null(name) || !name %in% verbs) {
    .mc_family_stop(fit, "its call is not a call of one of the package's fitting functions")
  }
  verb <- get(name, envir = environment(monte_carlo), mode = "function")
  parts <- as.list(call)[-1L]
  if (is.null(names(parts)) || !all(nzchar(names(parts)))) {
    .mc_family_stop(fit, "its call has arguments without a name")
  }
  frame <- .mc_state$frame %||% globalenv()
  value <- function(argument) {
    tryCatch(eval(parts[[argument]], frame), error = function(condition) {
      .mc_family_stop(fit, sprintf(paste(
        "the argument `%s` of its call (`%s`) cannot be evaluated where",
        "monte_carlo() is called (%s). Call monte_carlo() where the objects the",
        "fit was made from are defined"), argument,
        paste(deparse(parts[[argument]], width.cutoff = 60L), collapse = " "),
        conditionMessage(condition)))
    })
  }
  others <- setdiff(names(parts), "data")
  list(name = name, verb = verb,
       arguments = stats::setNames(lapply(others, value), others),
       data = function() if ("data" %in% names(parts)) value("data"))
}

#' The refit of a fit of these families, as a function of a data set
#'
#' The fit's own call with `data` replaced. `seed` is left out, so the
#' starts of a refit are drawn from the replication's stream. The fit is
#' offered the population values where the model is the population's
#' (`.latents_replicate_refit()`): its engine then makes them its one start
#' and keeps the order of their classes. A refit whose engine does not take
#' them (the model on that data set is not the population's: a category or
#' a period without an observation) or whose one start does not converge
#' has the starts of the call.
#' @inheritParams .mc_refitter
#' @return A function of `data` returning a fit.
#' @noRd
.mc_family_refitter <- function(fit, n_classes, population_start, n_starts, max_iter, tol) {
  .mc_family_refuse(fit)
  parts <- .mc_family_call(fit)
  arguments <- parts$arguments
  taken <- names(formals(parts$verb))
  arguments$seed <- NULL
  if (!identical(n_classes, .mc_n_classes(fit))) {
    arguments[[intersect(c("n_profiles", "n_classes"), taken)[[1L]]]] <- n_classes
  }
  # A model at given values (fitted with `max_iter = 0`) is a population:
  # its refits estimate, with its estimator's default number of iterations.
  if (identical(tryCatch(as.integer(arguments$max_iter), error = function(e) NULL), 0L)) {
    arguments$max_iter <- NULL
  }
  controls <- Filter(Negate(is.null), list(n_starts = n_starts, max_iter = max_iter, tol = tol))
  controls <- controls[names(controls) %in% taken]
  arguments[names(controls)] <- controls
  # The call is made of names bound in its own frame, so that a fit's `call`
  # holds neither the data nor the body of the fitting function.
  frame <- new.env(parent = baseenv())
  assign(parts$name, parts$verb, envir = frame)
  slots <- stats::setNames(paste0(".mc_", names(arguments)), names(arguments))
  invisible(Map(function(slot, value) assign(slot, value, envir = frame), slots, arguments))
  call <- as.call(c(list(as.name(parts$name), data = quote(.mc_data)), lapply(slots, as.name)))
  function(data) {
    run <- function(column) {
      local <- new.env(parent = frame)
      local$.mc_data <- data
      eval(call, local)
    }
    if (!population_start) return(run(NULL))
    .latents_replicate_refit(fit, run, NULL)$fit
  }
}

#' Whether the engine of a fit of these families takes the population values
#' as its start
#' @noRd
.mc_family_takes_start <- function(fit) {
  class(fit)[1L] %in% c("latents_mixture_regression", "latents_growth_mixture",
                        "latents_survival_mixture", "latents_discrete_survival",
                        "latents_joint_survival", "latents_growth_integrated",
                        "latents_growth_two_part", "latents_multivariate_regression",
                        "latents_multilevel_random", "multilpa_ct_lta",
                        "multilpa_random_lta", "latents_fmm_categorical",
                        "latents_fmm_structural", "latents_fmm_two_level")
}

#' The data columns a draw of a fit replaces
#' @param fit A fit of `.mc_family_classes()`.
#' @return A character vector of data columns; for a fit whose draw has
#'   columns under other names, named by the draw's columns.
#' @noRd
.mc_family_targets <- function(fit) {
  spec <- fit$spec
  surv_names <- function(formula) {
    response <- formula[[2L]]
    if (!is.call(response) || length(response) != 3L) return(c(NA_character_, NA_character_))
    vapply(as.list(response)[2:3], deparse1, character(1))
  }
  if (inherits(fit, "latents_discrete_survival")) {
    return(stats::setNames(surv_names(fit$survival$formula), c("time", "status")))
  }
  if (inherits(fit, "latents_survival_mixture")) {
    return(c(time = spec$time_name, status = spec$event_name))
  }
  if (inherits(fit, "latents_joint_survival")) {
    return(stats::setNames(
      c(spec$growth$response_name %||% NA_character_,
        spec$survival$time_name %||% NA_character_,
        spec$survival$event_name %||% NA_character_),
      c(spec$growth_name, "time", "status")))
  }
  if (inherits(fit, "latents_multivariate_regression")) {
    return(stats::setNames(vapply(spec$outcome_names, function(name) {
      spec$outcomes[[name]]$response_name %||% NA_character_
    }, character(1)), spec$outcome_names))
  }
  if (identical(.mc_family_kind(fit), "column")) {
    return(if (inherits(fit, "latents_multilevel_random")) fit$response else
      spec$response_name)
  }
  fit$vars
}

#' The fitted rows of a fit of these families and the unit of each
#' @param fit A fit of `.mc_family_classes()`.
#' @param n_rows The number of rows of the data.
#' @return A list: `rows` (the rows of the data the fit used) and `unit`
#'   (for each, the row of the fit's posterior matrix that classifies it;
#'   `NULL` when the fit records none).
#' @noRd
.mc_family_rows <- function(fit, n_rows) {
  spec <- fit$spec
  if (inherits(fit, "latents_growth_two_part")) {
    return(list(rows = spec$base$kept_rows, unit = spec$base$group_index))
  }
  if (inherits(fit, "latents_discrete_survival")) {
    return(list(rows = fit$survival$kept_rows, unit = NULL))
  }
  if (inherits(fit, "latents_joint_survival")) {
    return(list(rows = spec$growth$kept_rows, unit = spec$growth$unit_index))
  }
  if (inherits(fit, "latents_multivariate_regression")) {
    return(list(rows = spec$kept_rows, unit = spec$unit_of_row))
  }
  if (inherits(fit, "latents_multilevel_random")) {
    return(list(rows = fit[["kept_rows"]] %||% seq_len(n_rows), unit = NULL))
  }
  if (!is.null(spec$kept_rows)) return(list(rows = spec$kept_rows, unit = spec$group_index))
  list(rows = seq_len(n_rows), unit = NULL)
}

#' The posterior class probabilities of the units a fit classifies
#' @param fit A fit of `.mc_family_classes()`.
#' @return A units-by-classes matrix, or `NULL`.
#' @noRd
.mc_family_posterior <- function(fit) {
  fit[["subject_posteriors"]] %||% fit[["posteriors"]] %||% fit[["class_posterior"]] %||%
    fit[["posterior"]] %||% .latents_regression_posteriors(fit, "individuals")
}

#' The modal class of every row of the data in a fit of these families
#' @param fit A refit.
#' @param n_rows The number of rows of the data set it was fitted to.
#' @return One class per row, `NA` for a row the fit did not use.
#' @noRd
.mc_family_modal <- function(fit, n_rows) {
  posterior <- .mc_family_posterior(fit)
  map <- .mc_family_rows(fit, n_rows)
  unit <- if (is.matrix(posterior) && nrow(posterior) == length(map$rows)) {
    seq_along(map$rows)
  } else map$unit
  if (!is.matrix(posterior) || is.null(unit) || length(unit) != length(map$rows) ||
      length(unit) == 0L || max(unit) > nrow(posterior) || max(map$rows) > n_rows) {
    stop("the refit does not classify the rows that were drawn", call. = FALSE)
  }
  classified <- rowSums(is.finite(posterior)) == ncol(posterior)
  modal <- rep(NA_integer_, nrow(posterior))
  modal[classified] <- max.col(posterior[classified, , drop = FALSE], ties.method = "first")
  estimated <- rep(NA_integer_, n_rows)
  estimated[map$rows] <- modal[unit]
  estimated
}

#' The data the draws of a fit of these families are placed in
#' @param fit The population model.
#' @param n The `n` of the study.
#' @return The fitted data; `NULL` for a fit whose draw is the whole data
#'   set. Raises `latents_unsupported_simulation` when the data cannot be
#'   found or do not hold the columns a draw replaces.
#' @noRd
.mc_family_design <- function(fit, n) {
  .mc_family_refuse(fit)
  kind <- .mc_family_kind(fit)
  if (identical(kind, "units")) return(.latents_simulate_design(fit))
  if (!is.null(n)) {
    .mc_family_stop(fit, paste(
      "its draws are made on the fitted design (rows, persons, clusters and",
      "covariates as fitted), so `n` must be NULL"))
  }
  if (identical(kind, "frame")) return(NULL)
  data <- .latents_fit_data(fit) %||% .mc_family_call(fit)$data()
  targets <- .mc_family_targets(fit)
  rows <- .mc_family_rows(fit, if (is.data.frame(data)) nrow(data) else 0L)$rows
  if (!is.data.frame(data) || length(rows) == 0L || max(rows) > nrow(data)) {
    .mc_family_stop(fit, paste(
      "the `data` of its call, where monte_carlo() is called, are not the data",
      "it was fitted to"))
  }
  if (anyNA(targets) || !all(targets %in% names(data))) {
    .mc_family_stop(fit, sprintf(paste(
      "a draw replaces the outcome in the data, and %s is not a column of the",
      "data (a transformed outcome, or two columns of counts). Compute the",
      "outcome as a column and refit"),
      paste(sprintf("`%s`", targets[is.na(targets) | !targets %in% names(data)]),
            collapse = ", ")))
  }
  as.data.frame(data)
}

#' One outcome column of a fit of these families, with the rows' classes
#' @param fit The population model, of kind `"column"`.
#' @return A list: `outcome` and `class`, one per fitted row.
#' @noRd
.mc_family_column <- function(fit) {
  if (inherits(fit, "latents_growth_two_part")) return(.tp_draw(fit, with_class = TRUE))
  if (inherits(fit, "latents_growth_integrated")) return(.gi_draw(fit, with_class = TRUE))
  if (inherits(fit, "latents_growth_mixture")) return(.growth_draw(fit, with_class = TRUE))
  if (inherits(fit, "latents_multilevel_random")) {
    drawn <- .mlr_draw(fit)
    return(list(outcome = drawn$data$outcome, class = drawn$class))
  }
  .mixture_draw(fit, with_class = TRUE)
}

#' Values of the fitted rows as a column of the data
#' @param values One value per fitted row.
#' @param rows The fitted rows.
#' @param n_rows The number of rows of the data.
#' @return A vector of the type of `values`, `NA` on the other rows.
#' @noRd
.mc_family_place <- function(values, rows, n_rows) {
  column <- values[rep(NA_integer_, n_rows)]
  column[rows] <- values
  column
}

#' One data set of a fit of these families
#' @param population The population model.
#' @param design The data from `.mc_family_design()`.
#' @param n The `n` of the study.
#' @return A list as `.latents_simulate_units()` gives: `data`, `class` (the
#'   class each row was drawn from, `NA` for a row the model does not use)
#'   and `group_class`.
#' @noRd
.mc_family_draw <- function(population, design, n) {
  kind <- .mc_family_kind(population)
  if (identical(kind, "units")) return(.latents_simulate_units(population, design, n))
  if (identical(kind, "frame")) {
    drawn <- stats::simulate(population, nsim = 1L)
    data <- drawn[setdiff(names(drawn), c("sim", "true_class", "true_group_class"))]
    attr(data, "seed") <- NULL
    return(list(data = data, class = drawn$true_class,
                group_class = drawn[["true_group_class"]]))
  }
  n_rows <- nrow(design)
  targets <- .mc_family_targets(population)
  if (identical(kind, "rows")) {
    drawn <- stats::simulate(population, nsim = 1L)
    design[unname(targets)] <- lapply(names(targets), function(column) {
      .mc_family_place(drawn[[column]], drawn$row, n_rows)
    })
    return(list(data = design, class = .mc_family_place(drawn$true_class, drawn$row, n_rows),
                group_class = NULL))
  }
  drawn <- .mc_family_column(population)
  rows <- .mc_family_rows(population, n_rows)$rows
  stopifnot("one drawn value per fitted row" = length(drawn$outcome) == length(rows),
            "one class per fitted row" = length(drawn$class) == length(rows))
  design[[targets]] <- .mc_family_place(drawn$outcome, rows, n_rows)
  list(data = design, class = .mc_family_place(as.integer(drawn$class), rows, n_rows),
       group_class = NULL)
}

#' The coefficients of a fit of these families as a parameter table
#'
#' The coefficients [coef()] names with the standard errors of [vcov()];
#' the test of each against zero and its interval are normal, on the scale
#' the coefficient is reported on (a log standard deviation, a logit).
#' @param fit A fit of `.mc_family_classes()`.
#' @param level Confidence level; `NULL` for the estimates alone.
#' @return A data frame: `coefficient`, `estimate` and, with `level`,
#'   `standard_error`, `p_value`, `conf_low` and `conf_high`.
#' @noRd
.mc_family_table <- function(fit, level = NULL) {
  estimate <- stats::coef(fit)
  stopifnot("the coefficients of a fit have distinct names" =
              is.numeric(estimate) && !is.null(names(estimate)) &&
              anyDuplicated(names(estimate)) == 0L)
  table <- data.frame(coefficient = names(estimate), estimate = unname(estimate),
                      stringsAsFactors = FALSE)
  if (is.null(level)) return(table)
  covariance <- stats::vcov(fit)
  error <- rep(NA_real_, length(estimate))
  if (is.matrix(covariance) && !is.null(rownames(covariance))) {
    at <- match(names(estimate), rownames(covariance))
    error <- sqrt(pmax(diag(covariance), 0))[at]
  }
  error <- unname(error)
  usable <- is.finite(error) & error > 0
  critical <- stats::qnorm((1 + level) / 2)
  table$standard_error <- error
  table$p_value <- ifelse(usable, 2 * stats::pnorm(-abs(table$estimate / error)), NA_real_)
  table$conf_low <- table$estimate - critical * error
  table$conf_high <- table$estimate + critical * error
  table
}

#' The information criteria of a refit of these families
#' @param fit A refit.
#' @return A list: `aic`, `bic`, `sabic` and `icl`. The fit's own where it
#'   stores them; otherwise from its log likelihood, its number of
#'   parameters and `nobs()`. ICL is BIC plus twice the entropy of the
#'   classification (Biernacki, Celeux & Govaert, 2000).
#' @noRd
.mc_family_criteria <- function(fit) {
  log_likelihood <- fit$log_likelihood
  parameters <- fit$n_parameters
  n <- tryCatch(as.numeric(stats::nobs(fit)), error = function(condition) NA_real_)
  stored <- function(name, computed) {
    value <- fit[[name]]
    if (is.numeric(value) && length(value) == 1L && is.finite(value)) value else computed
  }
  bic <- stored("bic", -2 * log_likelihood + parameters * log(n))
  posterior <- .mc_family_posterior(fit)
  entropy <- if (is.matrix(posterior)) {
    -sum(posterior[is.finite(posterior) & posterior > 0] *
           log(posterior[is.finite(posterior) & posterior > 0]))
  } else NA_real_
  list(aic = stored("aic", -2 * log_likelihood + 2 * parameters), bic = bic,
       sabic = stored("sabic", -2 * log_likelihood + parameters * log((n + 2) / 24)),
       icl = bic + 2 * entropy)
}

#' The number of units a fit of these families classifies
#' @noRd
.mc_family_n_units <- function(fit) {
  posterior <- .mc_family_posterior(fit)
  if (is.matrix(posterior)) nrow(posterior) else
    as.integer(tryCatch(stats::nobs(fit), error = function(condition) NA_integer_))
}

#' Which coefficients of a fit of these families are not a class's own
#'
#' A coefficient named with a class (`class_<j>` or `profile_<j>`) is a
#' class's own when the model has the same coefficient for every class: its
#' name with the classes exchanged in any way is the name of another
#' coefficient (a class's regression coefficient, residual variance, response
#' logit or transition logit against staying). A coefficient the model has
#' for some classes only is coded against a reference class (a membership
#' logit, an intercept or factor mean against the first class), and one
#' without a class in its name can depend on that reference (a baseline
#' hazard, a shared intercept): renaming the classes makes them other
#' parameters, so they are never compared under a renamed label.
#' @param names The names of the coefficients.
#' @param k The number of classes.
#' @return One logical per name: `TRUE` for a coefficient that is left out
#'   of a replication whose classes were renamed.
#' @noRd
.mc_family_reference_coded <- function(names, k) {
  if (is.na(k) || k < 2L) return(rep(FALSE, length(names)))
  own <- grepl("(?<![a-z_])(class|profile)_[0-9]+(?![0-9])", names, perl = TRUE)
  swaps <- utils::combn(k, 2L, simplify = FALSE)
  exchanged <- function(name, pair) {
    order <- seq_len(k)
    order[pair] <- rev(pair)
    .mc_relabel(.mc_relabel(name, "profile_", order), "class_", order)
  }
  # The largest set of names that every exchange of two classes maps into
  # itself: a name leaves it when one of its images is not in it.
  repeat {
    kept <- names[own]
    closed <- vapply(kept, function(name) {
      all(vapply(swaps, function(pair) exchanged(name, pair) %in% kept, logical(1)))
    }, logical(1), USE.NAMES = FALSE)
    if (all(closed)) break
    own[own] <- closed
  }
  !own
}
