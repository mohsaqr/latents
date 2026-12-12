# Monte Carlo studies: simulate many data sets from a population model, fit
# the analysis models to each, and summarise what the estimates, the standard
# errors, the tests and the information criteria do across the replications.
#
# The design follows Mplus MONTECARLO (User's Guide, chapter 12) and Latent
# GOLD's MCstudy and power options (Syntax Guide 6.1, section 7.4): a
# population is a fitted model (its estimates are the population values), the
# data sets are drawn by simulate(), and the analysis models are refitted by
# the same refit rules as the parametric bootstrap. The parameter table has
# Mplus's columns (average, standard deviation, average standard error, mean
# squared error, coverage, proportion significant); the selection table
# counts how often each analysis model has the lowest AIC, BIC and SABIC, and
# how often a likelihood-ratio test rejects a restricted model (Latent GOLD's
# power).
#
# Every replication has its own L'Ecuyer-CMRG stream (parallel::nextRNGStream()
# from one seed), assigned before the replication draws anything: a
# replication is the same whatever replications ran before it, and the study
# is the same on one core or many.

utils::globalVariables(c("population", "average", "parameter_label", "low", "high"))

#' Run a Monte Carlo study: simulate from a population model and refit
#'
#' `monte_carlo()` draws `reps` data sets of `n` units from a fitted model,
#' the population, and fits one or more analysis models to each. It reports,
#' per parameter, how the estimates are distributed around their population
#' values (bias, standard deviation, mean squared error), whether the
#' standard errors are right (their average against that standard deviation),
#' how often the intervals cover the population value, and how often each
#' parameter is significant (power, or the type I error rate of a parameter
#' whose population value is zero). Across the analysis models it reports how
#' often each has the lowest information criterion, and with `lrt`, how often
#' a likelihood-ratio test rejects a restricted model: the power of that test.
#'
#' The population values are the population model's estimates. To study
#' values of your own, as Mplus's MODEL POPULATION does, fit the model at
#' them: pass them as `start` (the list [starting_values()] describes) with
#' `max_iter = 0`. Such a model at given values is not an estimate: its
#' values are taken as the population, and its refits estimate with the
#' default number of iterations. The analysis models are given as fits too: each is refitted, as it was fitted,
#' to every data set, so a model with fewer or more classes, a restricted
#' model or a different covariance structure is studied by fitting it once
#' and passing it. Classes are matched to the population's by the true
#' classes of each data set (the permutation of the estimated classes that
#' agrees best with them), so label switching does not mix the classes.
#'
#' As in Mplus, the analysis model that is the population model starts from
#' the population values (`starts = "population"`), one start per data set;
#' every other analysis model starts from random starts. A replication whose
#' fit fails, does not converge, or whose standard errors cannot be computed
#' is counted, reported in [get_candidates()] with its reason, and left out
#' of the summaries; a warning names how many there were.
#'
#' @param population A fitted model to draw the data sets from: from [lpa()],
#'   [lca()], [multilpa()], [multilca()], [fmm()] or [lta()] (see
#'   [latents-simulate] for what is drawn).
#' @param n `NULL` (the population's own sample) or the number of units of
#'   each data set: rows, groups of a multilevel model, persons of a
#'   transition model. See [latents-simulate].
#' @param reps Number of data sets (replications), at least 2.
#' @param analysis `NULL` (the population model itself), a fitted model, or a
#'   named list of fitted models: the specifications fitted to every data set.
#'   Profile, class, factor mixture and transition models with or without
#'   covariates are supported.
#' @param n_classes `NULL`, or numbers of classes: the analysis model (the
#'   population model when `analysis` is `NULL`) is fitted with each, and the
#'   models are named `k1`, `k2`, and so on. With several numbers this is a
#'   class enumeration study.
#' @param lrt `NULL`, or the names of two analysis models with the same number
#'   of classes, the restricted model first: the likelihood-ratio test of the
#'   first against the second is computed in every replication, with degrees
#'   of freedom equal to the difference in their numbers of parameters.
#' @param alpha Significance level of the parameter tests and of `lrt`.
#' @param level Confidence level of the intervals whose coverage is counted.
#' @param starts `"population"`: the analysis model that is the population
#'   model starts from the population values; `"random"`: every model uses
#'   its own random starts.
#' @param n_starts,max_iter,tol `NULL` (each analysis model's own controls;
#'   one start from the population values) or values for every refit.
#' @param seed `NULL` or a whole number. With a seed the study is
#'   reproducible and the caller's random stream is restored afterwards.
#' @param cores Number of processes to spread the replications over. The
#'   result does not depend on it.
#' @return An object of class `latents_monte_carlo`. Its tables:
#'   * `as.data.frame()`: one row per analysis model and parameter: `model`,
#'     the parameter's label columns (as in [parameter_inference()]),
#'     `population` (the population value; `NA` for a parameter the
#'     population model does not have), `average` (mean estimate), `sd`
#'     (standard deviation of the estimates), `se_average` (mean standard
#'     error), `se_ratio` (`se_average / sd`), `bias` (`average -
#'     population`), `relative_bias` (`bias / population`), `mse` (mean of
#'     `(estimate - population)^2`), `coverage` (share of intervals at
#'     `level` that contain the population value), `power` (share of
#'     replications with `p_value < alpha`; `NA` for a parameter that
#'     [parameter_inference()] does not test, such as a variance or a
#'     probability), `n_estimates` and `aligned` (whether the classes were
#'     matched to the population's; `FALSE` for a model with another number
#'     of classes, whose class labels are arbitrary);
#'   * [get_candidates()]: one row per replication and analysis model: its
#'     fit (`log_likelihood`, `n_parameters`, `aic`, `bic`, `sabic`),
#'     `converged`, `valid`, `permutation` (the matched classes), the
#'     likelihood-ratio test (`lrt_statistic`, `lrt_df`, `lrt_p_value`, on the
#'     unrestricted model's row), `error` and `warnings`;
#'   * [get_best()]: one row per criterion (`aic`, `bic`, `sabic`, `lrt`) and
#'     analysis model: `chosen` (in how many replications it was chosen),
#'     `proportion` (of the replications in which every model compared was
#'     valid) and `n_valid`. For `lrt`, the unrestricted model's proportion is
#'     the power of the test;
#'   * [get_replication()]: one row per replication, analysis model and
#'     parameter: the estimate, its standard error, p-value and interval;
#'   * `summary()`: one row per analysis model, the means and standard
#'     deviations of its log likelihood and criteria, and its selection rates.
#'
#'   Errors: `latents_bad_argument` for an invalid argument;
#'   `latents_not_a_fit` when `population` or an analysis model is not a
#'   fitted model; `latents_unsupported_simulation` for a population
#'   [simulate()] cannot draw from or an analysis model that cannot be
#'   refitted; `latents_bad_nesting` for an `lrt` pair that is not a
#'   restriction with the same number of classes. Warnings:
#'   `latents_failed_replicates` when replications failed;
#'   `latents_no_population_values` when the population model's own
#'   parameter table cannot be computed (its values are then `NA`).
#' @references
#' Muthen, L. K., & Muthen, B. O. (2002). How to use a Monte Carlo study to
#' decide on sample size and determine power. Structural Equation Modeling,
#' 9, 599-620. \doi{10.1207/S15328007SEM0904_8}
#'
#' Muthen, L. K., & Muthen, B. O. (1998-2017). Mplus User's Guide (8th ed.),
#' chapter 12. Muthen & Muthen.
#'
#' Vermunt, J. K., & Magidson, J. (2021). Upgrade Manual for Latent GOLD
#' Basic, Advanced, Syntax, and Choice Version 6.0. Statistical Innovations.
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the
#' number of classes in latent class analysis and growth mixture modeling: A
#' Monte Carlo simulation study. Structural Equation Modeling, 14, 535-569.
#' \doi{10.1080/10705510701575396}
#' @seealso [latents-simulate] for one draw; [bootstrap_lrt()] for the
#'   bootstrap likelihood-ratio test of a fitted pair.
#' @examples
#' # A population at given values: two profiles of 40% and 60%, unit
#' # variances, and means 0 and 1.5.
#' design <- data.frame(y1 = stats::rnorm(200), y2 = stats::rnorm(200))
#' population <- lpa(design, c("y1", "y2"), n_profiles = 2, model = "EEI",
#'   max_iter = 0,
#'   start = list(means = rbind(c(0, 0), c(1.5, 1.5)),
#'                variances = rbind(c(1, 1), c(1, 1)),
#'                profile_probabilities = rbind(c(0.4, 0.6)),
#'                group_probabilities = 1))
#' study <- monte_carlo(population, n = 200, reps = 5, seed = 1)
#' study
#'
#' # A population estimated from data.
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' study <- monte_carlo(fit, n = 100, reps = 5, seed = 1)
#' study
#' get_best(study)
#' \donttest{
#' enumeration <- monte_carlo(fit, n = 150, reps = 10, n_classes = 1:3,
#'                            n_starts = 3, seed = 2)
#' get_best(enumeration)
#' }
#' @export
monte_carlo <- function(population, n = NULL, reps = 100L, analysis = NULL,
                        n_classes = NULL, lrt = NULL, alpha = 0.05, level = 0.95,
                        starts = c("population", "random"), n_starts = NULL,
                        max_iter = NULL, tol = NULL, seed = NULL, cores = 1L) {
  .latents_require_fit(population, substitute(population), .latents_simulation_classes(),
                       "a fitted profile, class, factor mixture or transition model")
  .latents_simulate_refuse(population)
  starts <- .latents_match_arg(starts, c("population", "random"), "starts")
  .latents_require(
    "`reps` must be a single whole number of at least 2" =
      .mixture_is_count(reps) && reps >= 2,
    "`n` must be NULL or a single positive whole number" =
      is.null(n) || .mixture_is_count(n),
    "`alpha` must be a single number between 0 and 1" =
      is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
        alpha > 0 && alpha < 1,
    "`level` must be a single number between 0 and 1" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
        level > 0 && level < 1,
    "`n_classes` must be NULL or distinct positive whole numbers" =
      is.null(n_classes) || (is.numeric(n_classes) && length(n_classes) >= 1L &&
        all(vapply(n_classes, .mixture_is_count, logical(1))) &&
        anyDuplicated(n_classes) == 0L),
    "`n_starts` must be NULL or a single positive whole number" =
      is.null(n_starts) || .mixture_is_count(n_starts),
    "`max_iter` must be NULL or a single positive whole number" =
      is.null(max_iter) || .mixture_is_count(max_iter),
    "`tol` must be NULL or a single positive number" =
      is.null(tol) || (is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0),
    "`lrt` must be NULL or the names of two analysis models" =
      is.null(lrt) || (is.character(lrt) && length(lrt) == 2L && !anyNA(lrt) &&
                         !identical(lrt[[1L]], lrt[[2L]])))
  .multilpa_check_seed(seed)
  cores <- .latents_check_cores(cores)
  models <- .mc_models(population, analysis, substitute(analysis), n_classes,
                       starts, n_starts, max_iter, tol)
  .mc_check_lrt(lrt, models)
  design <- .latents_simulate_design(population)
  truth_classes <- .mc_population_classes(population)
  reference <- .mc_population_table(population, level, .mc_n_units(population, design, n))

  streams <- .mc_streams(as.integer(reps), seed)
  replications <- .latents_map_candidates(seq_len(reps), function(replication) {
    .mc_replicate(replication, streams[[replication]], population, design, n,
                  models, truth_classes, level)
  }, cores)
  candidates <- do.call(rbind, lapply(replications, `[[`, "fits"))
  row.names(candidates) <- NULL
  candidates <- .mc_lrt(candidates, lrt, alpha)
  estimates <- do.call(rbind, lapply(replications, `[[`, "estimates"))
  if (!is.null(estimates)) row.names(estimates) <- NULL
  .mc_warn_failures(candidates, as.integer(reps))
  result <- list(
    parameters = .mc_parameters(estimates, reference, models, alpha),
    candidates = candidates,
    selection = .mc_selection(candidates, models, lrt),
    estimates = estimates %||% data.frame(),
    models = data.frame(model = names(models),
                        n_classes = vapply(models, `[[`, integer(1), "n_classes"),
                        population_start = vapply(models, `[[`, logical(1), "population_start"),
                        row.names = NULL, stringsAsFactors = FALSE),
    settings = list(reps = as.integer(reps), n = n,
                    n_units = .mc_n_units(population, design, n), alpha = alpha,
                    level = level, seed = seed, lrt = lrt, starts = starts,
                    population = .latents_describe(population)))
  class(result) <- "latents_monte_carlo"
  result
}

#' The model classes simulate() draws from
#' @return A character vector.
#' @noRd
.latents_simulation_classes <- function() {
  c("multilpa", "multilpa_covariates", "multilpa_transitions", "multilpa_lta",
    "multilpa_ri_lta", "multilpa_additive", "multilpa_known_class",
    "multilpa_cross_level")
}

#' The analysis models of a study, each with its refit
#'
#' @return A named list; each element has `name`, `fit` (the specification),
#'   `n_classes`, `population_start` and `refit`, a function of a data set.
#' @noRd
.mc_models <- function(population, analysis, expression, n_classes, starts,
                       n_starts, max_iter, tol) {
  own <- is.null(analysis)
  fits <- if (own) list(population = population) else if (is.list(analysis) &&
    !inherits(analysis, .latents_simulation_classes()) && !is.data.frame(analysis)) {
    analysis
  } else list(analysis = analysis)
  .latents_require("`analysis` must hold at least one fitted model" = length(fits) >= 1L)
  if (is.null(names(fits))) names(fits) <- paste0("model_", seq_along(fits))
  .latents_require(
    "the analysis models must have distinct, non-empty names" =
      all(nzchar(names(fits))) && !anyNA(names(fits)) && anyDuplicated(names(fits)) == 0L)
  invisible(lapply(fits, function(fit) {
    .latents_require_fit(fit, expression, .latents_simulation_classes(),
                         "a fitted profile, class, factor mixture or transition model")
  }))
  if (!is.null(n_classes)) {
    .latents_require(
      "`n_classes` varies one analysis model; give `analysis` as one model" =
        length(fits) == 1L)
    base <- fits[[1L]]
    from_population <- own
    fits <- stats::setNames(rep(list(base), length(n_classes)), paste0("k", n_classes))
    classes <- as.integer(n_classes)
  } else {
    from_population <- own
    classes <- vapply(fits, .mc_n_classes, integer(1))
  }
  models <- Map(function(name, fit, k) {
    population_start <- identical(starts, "population") && from_population &&
      identical(k, .mc_n_classes(population)) && .mc_takes_start(fit)
    list(name = name, fit = fit, n_classes = k, population_start = population_start,
         refit = .mc_refitter(fit, k, population_start, n_starts, max_iter, tol))
  }, names(fits), fits, classes)
  stats::setNames(models, names(fits))
}

#' The number of classes of a model's individual level
#' @param fit A fitted model.
#' @return An integer.
#' @noRd
.mc_n_classes <- function(fit) {
  if (inherits(fit, "multilpa_additive")) return(length(fit$group_probabilities))
  as.integer(fit$n_profiles)
}

#' Whether a fit's refit takes the population values as its start
#'
#' The profile and class models of [multilpa()] with normal and categorical
#' indicators take `start`; a factor mixture, a covariate or transition
#' model, ordinal, count and censored indicators, direct effects and joined
#' pairs do not.
#' @noRd
.mc_takes_start <- function(fit) {
  identical(class(fit), "multilpa") &&
    !.latents_is_factor_structure(fit$covariance_structure) &&
    !isTRUE(fit$staged) && length(fit$fixed %||% character()) == 0L &&
    is.null(fit$extra_data) && is.null(fit$local_dependence)
}

#' The refit of one analysis model, as a function of a data set
#'
#' @param fit The analysis model's specification.
#' @param n_classes Its number of classes in this study.
#' @param population_start Whether it starts from its own estimates (the
#'   population values).
#' @param n_starts,max_iter,tol The caller's controls, `NULL` for the fit's.
#' @return A function of `data` returning a fit.
#' @noRd
.mc_refitter <- function(fit, n_classes, population_start, n_starts, max_iter, tol) {
  # A model at given values (fitted with max_iter = 0) records no iterations
  # to copy: its refits estimate with the default number.
  max_iter <- max_iter %||% (if (.mc_given_values(fit)) 1000L)
  refuse <- function(what) {
    stop(errorCondition(sprintf(paste(
      "monte_carlo() cannot refit %s: %s. Simulate from it with simulate() and",
      "pass an analysis model of another family."), .latents_describe(fit), what),
      class = "latents_unsupported_simulation", call = NULL))
  }
  if (inherits(fit, c("multilpa_ri_lta", "multilpa_additive", "multilpa_known_class",
                      "multilpa_cross_level"))) {
    refuse("refitting this family to simulated data is not implemented")
  }
  if (inherits(fit, c("multilpa_transitions", "multilpa_lta"))) {
    return(function(data) {
      .lta_refit(fit, data, n_starts, max_iter, tol, seed = NULL, n_profiles = n_classes)
    })
  }
  controls <- .latents_refit_controls(fit, n_starts = n_starts %||%
                                        (if (population_start) 1L),
                                      max_iter = max_iter, tol = tol)
  covariates <- inherits(fit, "multilpa_covariates")
  if (covariates) {
    arguments <- c(.multilpa_simulation_refit_arguments(fit, TRUE),
                   list(search = controls$search, acceleration = controls$acceleration,
                        select_start = controls$select_start,
                        boundary = controls$boundary))
    estimator <- multilpa
  } else {
    if (isTRUE(fit$noise)) refuse("a noise component is not refitted")
    arguments <- .multilpa_refit_arguments(fit)
    estimator <- .latents_refit_estimator(fit)
  }
  arguments$n_profiles <- n_classes
  arguments <- c(arguments, list(n_starts = controls$n_starts,
                                 max_iter = controls$max_iter, tol = controls$tol,
                                 n_screen = controls$n_screen,
                                 screen_iter = controls$screen_iter))
  if (population_start) arguments$start <- starting_values(fit)
  id <- fit$id
  single_level <- isTRUE(fit$single_level) || covariates && identical(id, ".observation")
  pairs <- fit$local_dependence
  function(data) {
    # A single-level fit numbers its rows itself.
    if (single_level && !id %in% names(data)) data[[id]] <- seq_len(nrow(data))
    # Two categorical items with a local dependence are refitted as the one
    # joined item the fit was estimated on, as the bootstrap refits them.
    if (!is.null(pairs)) data <- .latents_join_pairs(data, pairs, rebuild_existing = TRUE)
    do.call(estimator, c(list(data = data), arguments))
  }
}

#' Check the `lrt` pair against the analysis models
#' @return `NULL`, invisibly.
#' @noRd
.mc_check_lrt <- function(lrt, models) {
  if (is.null(lrt)) return(invisible(NULL))
  .latents_require("`lrt` must name two analysis models" = all(lrt %in% names(models)))
  restricted <- models[[lrt[[1L]]]]
  full <- models[[lrt[[2L]]]]
  if (!identical(restricted$n_classes, full$n_classes) ||
      restricted$fit$n_parameters >= full$fit$n_parameters) {
    stop(errorCondition(paste(
      "`lrt` compares a restricted model with a larger one of the same number of",
      "classes, whose likelihood-ratio statistic is chi-square: the first model",
      "must have the same number of classes and fewer parameters than the",
      "second. Models with different numbers of classes are compared by",
      "get_best() or with bootstrap_lrt()."),
      class = "latents_bad_nesting", call = NULL))
  }
  invisible(NULL)
}

#' The population's classes in the order simulate() numbers them
#' @return The number of classes and of group classes.
#' @noRd
.mc_population_classes <- function(population) {
  list(n_classes = .mc_n_classes(population),
       n_group_classes = as.integer(population$n_group_classes %||% 1L))
}

#' The population values: the population model's own parameter table
#'
#' Only the estimates of the table are read. A model at given values is the
#' truth by definition, not an estimate that failed to converge, and the data
#' it was fitted on only name the design's columns, so its information there
#' need not be that of a model. Its table is read from the same model at the
#' same values (`max_iter = 0`) on a sample of ten times the study's units
#' drawn from it, with a fixed seed and the caller's stream untouched; the
#' warning that the score is not zero at those values does not apply.
#' @param population The population model.
#' @param level Confidence level.
#' @param n_units Units of each data set of the study.
#' @return A data frame (label columns and `estimate`), or `NULL` with a
#'   `latents_no_population_values` warning.
#' @noRd
.mc_population_table <- function(population, level, n_units) {
  given <- .mc_given_values(population)
  if (given) {
    population <- tryCatch({
      sample <- simulate(population, n = 10L * n_units, seed = 1L)
      sample <- sample[setdiff(names(sample), c("sim", "true_class", "true_group_class"))]
      at_values <- .mc_refitter(population, .mc_n_classes(population), population_start = TRUE,
                                n_starts = 1L, max_iter = 0L, tol = NULL)(sample)
      at_values$converged <- TRUE
      at_values
    }, error = function(condition) condition)
  }
  table <- if (inherits(population, "condition")) population else tryCatch(withCallingHandlers(
    .latents_inference(population, level = level),
    latents_unconverged = function(condition) {
      if (given) invokeRestart("muffleWarning")
    }), error = function(condition) condition)
  if (inherits(table, "condition")) {
    warning(warningCondition(sprintf(paste(
      "The population model's parameter table cannot be computed (%s), so the",
      "population values are NA: bias, mean squared error and coverage are",
      "not available."), conditionMessage(table)),
      class = "latents_no_population_values", call = NULL))
    return(NULL)
  }
  .mc_label_frame(as.data.frame(table))
}

#' Whether a fit is a model at given values
#'
#' A model fitted from `start` with `max_iter = 0` holds the values it was
#' given, as Mplus's MODEL POPULATION does: it is a population model, not an
#' estimate that stopped early.
#' @param fit A fitted model.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mc_given_values <- function(fit) {
  identical(as.integer(fit[["max_iter", exact = TRUE]]), 0L)
}

#' A parameter table as label columns (text) and the numbers a study reads
#' @param table A table from [parameter_inference()].
#' @return A data frame: the label columns as text, `estimate`,
#'   `standard_error`, `p_value`, `conf_low`, `conf_high` and `key`.
#' @noRd
.mc_label_frame <- function(table) {
  labels <- names(table)[seq_len(match("estimate", names(table)) - 1L)]
  frame <- data.frame(lapply(table[labels], as.character), stringsAsFactors = FALSE)
  numbers <- c("estimate", "standard_error", "p_value", "conf_low", "conf_high")
  frame[numbers] <- lapply(numbers, function(name) {
    if (name %in% names(table)) as.numeric(table[[name]]) else NA_real_
  })
  frame$key <- .mc_key(frame[labels])
  attr(frame, "labels") <- labels
  frame
}

#' One key per row of label columns
#' @noRd
.mc_key <- function(labels) {
  if (ncol(labels) == 0L) return(rep("", nrow(labels)))
  do.call(paste, c(lapply(labels, function(column) ifelse(is.na(column), "<NA>", column)),
                   sep = "\r"))
}

#' One L'Ecuyer-CMRG stream per replication
#'
#' The streams follow from one seed: the caller's, or one drawn from the
#' caller's stream when `seed` is `NULL`. The caller's generator and state
#' are restored when the calling function exits (with a `seed`, the state as
#' it was; without one, as it was after that one draw).
#' @param reps Number of replications.
#' @param seed `NULL` or a whole number.
#' @param frame The calling function's frame.
#' @return A list of `.Random.seed` vectors.
#' @noRd
.mc_streams <- function(reps, seed, frame = parent.frame()) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  old_kind <- RNGkind()
  restore <- function() {
    RNGkind(old_kind[[1L]], old_kind[[2L]], old_kind[[3L]])
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  do.call(base::on.exit, list(as.call(list(restore)), add = TRUE, after = FALSE),
          envir = frame)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  first <- get(".Random.seed", envir = globalenv())
  Reduce(function(stream, index) parallel::nextRNGStream(stream), seq_len(reps - 1L),
         first, accumulate = TRUE)
}

#' One replication: draw a data set and fit every analysis model to it
#' @return A list with `fits` (one row per model) and `estimates` (one row per
#'   model and parameter, `NULL` when none).
#' @noRd
.mc_replicate <- function(replication, stream, population, design, n, models,
                          truth_classes, level) {
  assign(".Random.seed", stream, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
  drawn <- .latents_simulate_units(population, design, n)
  results <- lapply(models, function(model) {
    .mc_fit_one(model, drawn, truth_classes, level, replication)
  })
  estimates <- Filter(Negate(is.null), lapply(results, `[[`, "estimates"))
  list(fits = do.call(rbind, lapply(results, `[[`, "row")),
       estimates = if (length(estimates) > 0L) do.call(rbind, estimates))
}

#' Fit one analysis model to one data set and read its estimates
#' @return A list with `row` (the fit's record) and `estimates`.
#' @noRd
.mc_fit_one <- function(model, drawn, truth_classes, level, replication) {
  warning_text <- character()
  fit <- tryCatch(withCallingHandlers(model$refit(drawn$data), warning = function(warning) {
    warning_text <<- c(warning_text, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }), error = function(error) error)
  failed <- inherits(fit, "condition")
  row <- data.frame(replication = replication, model = model$name,
                    n_classes = model$n_classes, log_likelihood = NA_real_,
                    n_parameters = NA_integer_, aic = NA_real_, bic = NA_real_,
                    sabic = NA_real_, converged = FALSE, valid = FALSE,
                    permutation = NA_character_, error = NA_character_,
                    warnings = NA_character_, stringsAsFactors = FALSE)
  if (failed) {
    row$error <- conditionMessage(fit)
    return(list(row = .mc_warnings(row, warning_text), estimates = NULL))
  }
  criteria <- .multilpa_criteria_table(fit, format = "long")
  pick <- function(name, convention) {
    at <- criteria$criterion == name &
      (if (is.na(convention)) is.na(criteria$convention) else
         criteria$convention %in% convention)
    if (any(at)) criteria$value[which(at)[1L]] else NA_real_
  }
  row$log_likelihood <- fit$log_likelihood
  row$n_parameters <- as.integer(fit$n_parameters)
  row$aic <- pick("aic", NA)
  row$bic <- pick("bic", "groups")
  row$sabic <- pick("sabic", "groups")
  row$converged <- isTRUE(fit$converged)
  if (!row$converged) {
    row$error <- "the fit did not converge"
    return(list(row = .mc_warnings(row, warning_text), estimates = NULL))
  }
  row$valid <- TRUE
  permutation <- .mc_permutation(fit, drawn, model$n_classes, truth_classes)
  if (!is.null(permutation)) {
    row$permutation <- paste(permutation$class, collapse = " ")
  }
  table <- tryCatch(withCallingHandlers(.latents_inference(fit, level = level),
                                        warning = function(warning) {
    warning_text <<- c(warning_text, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }), error = function(error) error)
  if (inherits(table, "condition")) {
    row$error <- paste("no standard errors:", conditionMessage(table))
    return(list(row = .mc_warnings(row, warning_text), estimates = NULL))
  }
  frame <- .mc_label_frame(as.data.frame(table))
  labels <- attr(frame, "labels")
  if (!is.null(permutation)) {
    frame[labels] <- lapply(frame[labels], function(column) {
      .mc_relabel(.mc_relabel(column, "profile_", permutation$class),
                  "group_class_", permutation$group_class)
    })
    frame$key <- .mc_key(frame[labels])
  }
  frame$aligned <- !is.null(permutation)
  estimates <- cbind(data.frame(replication = rep(replication, nrow(frame)),
                                model = rep(model$name, nrow(frame)),
                                stringsAsFactors = FALSE), frame)
  attr(estimates, "labels") <- labels
  list(row = .mc_warnings(row, warning_text), estimates = estimates)
}

#' Record a replication's warnings on its row
#' @noRd
.mc_warnings <- function(row, warning_text) {
  if (length(warning_text) > 0L) row$warnings <- paste(unique(warning_text), collapse = "; ")
  row
}

#' The permutation of a refit's classes that agrees best with the true ones
#'
#' The estimated class of each row (its modal class) is set against the
#' class it was drawn from, and the permutation with the largest agreement
#' is taken: exhaustively for up to seven classes, greedily from the largest
#' cell above that. Group classes are matched the same way.
#' @param fit The refit.
#' @param drawn The draw it was fitted to, with its true classes.
#' @param n_classes The refit's number of classes.
#' @param truth_classes The population's numbers of classes.
#' @return `NULL` when the refit's classes cannot be matched (another number
#'   of classes, or no true classes), else a list with `class` (the true
#'   class of each estimated class) and `group_class`.
#' @noRd
.mc_permutation <- function(fit, drawn, n_classes, truth_classes) {
  if (!identical(n_classes, truth_classes$n_classes) || is.null(drawn$class)) return(NULL)
  estimated <- .mc_modal_classes(fit)
  if (length(estimated) != length(drawn$class)) return(NULL)
  class <- .mc_best_permutation(estimated, drawn$class, n_classes)
  group_class <- NULL
  n_group_classes <- as.integer(fit$n_group_classes %||% 1L)
  if (n_group_classes > 1L && !is.null(drawn$group_class) &&
      identical(n_group_classes, truth_classes$n_group_classes) &&
      !is.null(fit$group_posteriors) && !is.null(fit$group_index)) {
    group_modal <- max.col(fit$group_posteriors, ties.method = "first")[fit$group_index]
    if (length(group_modal) == length(drawn$group_class)) {
      group_class <- .mc_best_permutation(group_modal, drawn$group_class, n_group_classes)
    }
  }
  list(class = class, group_class = group_class)
}

#' Each row's modal class in a fit
#' @noRd
.mc_modal_classes <- function(fit) {
  if (!is.null(fit$subject_profiles)) return(as.integer(fit$subject_profiles))
  posteriors <- fit$subject_posteriors %||% fit$expectation$subject_posteriors
  max.col(posteriors, ties.method = "first")
}

#' The permutation of `k` estimated classes agreeing best with the true ones
#' @return An integer vector: the true class of each estimated class.
#' @noRd
.mc_best_permutation <- function(estimated, truth, k) {
  if (k == 1L) return(1L)
  agreement <- matrix(tabulate((estimated - 1L) * k + truth, nbins = k * k), k, k,
                      byrow = TRUE)
  if (k <= 7L) {
    candidates <- .mc_permutations(k)
    scores <- vapply(seq_len(nrow(candidates)), function(row) {
      sum(agreement[cbind(seq_len(k), candidates[row, ])])
    }, numeric(1))
    return(as.integer(candidates[which.max(scores), ]))
  }
  # Greedy above seven classes: the largest remaining cell fixes one pair.
  assigned <- rep(NA_integer_, k)
  Reduce(function(table, step) {
    at <- arrayInd(which.max(table), dim(table))
    assigned[at[1L]] <<- at[2L]
    table[at[1L], ] <- -1
    table[, at[2L]] <- -1
    table
  }, seq_len(k), agreement)
  assigned
}

#' Every permutation of `1..k`, one per row
#' @noRd
.mc_permutations <- function(k) {
  if (k == 1L) return(matrix(1L, 1L, 1L))
  smaller <- .mc_permutations(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(first) {
    rest <- setdiff(seq_len(k), first)
    cbind(first, matrix(rest[smaller], nrow(smaller)))
  }))
}

#' Rename numbered classes in labels by a permutation
#' @param text Label text.
#' @param prefix `"profile_"` or `"group_class_"`.
#' @param permutation The new number of each class, or `NULL` (no change).
#' @return `text` with every `prefix<j>` replaced by `prefix<permutation[j]>`.
#' @noRd
.mc_relabel <- function(text, prefix, permutation) {
  if (is.null(permutation) || identical(permutation, seq_along(permutation))) return(text)
  marked <- Reduce(function(current, j) {
    gsub(sprintf("(?<![a-z_])%s%d(?![0-9])", prefix, j),
         sprintf("\001%d\002", permutation[[j]]), current, perl = TRUE)
  }, seq_along(permutation), text)
  gsub("\001([0-9]+)\002", paste0(prefix, "\\1"), marked)
}

#' Add the likelihood-ratio test of the `lrt` pair to the replication rows
#' @return `candidates` with `lrt_statistic`, `lrt_df` and `lrt_p_value`,
#'   filled on the unrestricted model's rows.
#' @noRd
.mc_lrt <- function(candidates, lrt, alpha) {
  candidates$lrt_statistic <- NA_real_
  candidates$lrt_df <- NA_integer_
  candidates$lrt_p_value <- NA_real_
  if (is.null(lrt)) return(candidates)
  restricted <- candidates[candidates$model == lrt[[1L]], , drop = FALSE]
  full_rows <- which(candidates$model == lrt[[2L]])
  at <- match(candidates$replication[full_rows], restricted$replication)
  both <- candidates$valid[full_rows] & restricted$valid[at]
  statistic <- 2 * (candidates$log_likelihood[full_rows] - restricted$log_likelihood[at])
  df <- candidates$n_parameters[full_rows] - restricted$n_parameters[at]
  candidates$lrt_statistic[full_rows] <- ifelse(both, pmax(statistic, 0), NA_real_)
  candidates$lrt_df[full_rows] <- ifelse(both, df, NA_integer_)
  candidates$lrt_p_value[full_rows] <- ifelse(
    both, stats::pchisq(pmax(statistic, 0), df, lower.tail = FALSE), NA_real_)
  attr(candidates, "alpha") <- alpha
  candidates
}

#' Warn when replications failed, naming how many per model
#' @noRd
.mc_warn_failures <- function(candidates, reps) {
  failed <- tapply(!candidates$valid, factor(candidates$model, unique(candidates$model)), sum)
  if (sum(failed) == 0L) return(invisible(NULL))
  shown <- failed[failed > 0L]
  warning(warningCondition(sprintf(paste(
    "%s of %d replications failed or did not converge; they are left out of",
    "the summaries and listed with their reasons by get_candidates()."),
    paste(sprintf("%d (%s)", shown, names(shown)), collapse = ", "), reps),
    class = "latents_failed_replicates", call = NULL))
}

#' One table of a study, for get_best(), get_candidates() and get_replication()
#' @param x A `latents_monte_carlo` result.
#' @param table `"selection"`, `"candidates"` or `"estimates"`.
#' @return A base data frame.
#' @noRd
.mc_table <- function(x, table) {
  result <- x[[table]]
  if (identical(table, "estimates") && nrow(result) > 0L) {
    result <- result[setdiff(names(result), "key")]
  }
  attr(result, "labels") <- NULL
  attr(result, "alpha") <- NULL
  row.names(result) <- NULL
  result
}

#' The number of units of each data set
#' @noRd
.mc_n_units <- function(population, design, n) {
  if (!is.null(n)) return(as.integer(n))
  column <- .latents_simulate_unit_column(population)
  if (is.null(column)) nrow(design) else length(unique(design[[column]]))
}

#' The parameter table of a study
#' @return A data frame, one row per analysis model and parameter.
#' @noRd
.mc_parameters <- function(estimates, reference, models, alpha) {
  if (is.null(estimates) || nrow(estimates) == 0L) return(data.frame())
  labels <- unique(c(attr(reference, "labels"),
                     setdiff(names(estimates), c("replication", "model", "estimate",
                                                 "standard_error", "p_value", "conf_low",
                                                 "conf_high", "key", "aligned"))))
  labels <- intersect(labels, names(estimates))
  # An aligned model's rows that the population does not have are classes
  # renamed under a reference coding the permutation does not preserve (a
  # logit against the last class); they are not the population's parameter.
  population <- if (is.null(reference)) rep(NA_real_, nrow(estimates)) else
    reference$estimate[match(estimates$key, reference$key)]
  kept <- !(estimates$aligned & is.na(population) & !is.null(reference))
  estimates <- estimates[kept, , drop = FALSE]
  population <- population[kept]
  cell <- paste(estimates$model, estimates$key, sep = "\n")
  order_of <- unique(cell)
  groups <- split(seq_len(nrow(estimates)), factor(cell, levels = order_of))
  rows <- lapply(groups, function(index) {
    estimate <- estimates$estimate[index]
    error <- estimates$standard_error[index]
    truth <- population[index[1L]]
    average <- mean(estimate)
    spread <- if (length(estimate) > 1L) stats::sd(estimate) else NA_real_
    with_error <- is.finite(error)
    se_average <- if (any(with_error)) mean(error[with_error]) else NA_real_
    covered <- estimates$conf_low[index] <= truth & truth <= estimates$conf_high[index]
    tested <- is.finite(estimates$p_value[index])
    data.frame(
      population = truth, average = average, sd = spread, se_average = se_average,
      se_ratio = if (isTRUE(spread > 0)) se_average / spread else NA_real_,
      bias = average - truth,
      relative_bias = if (isTRUE(abs(truth) > sqrt(.Machine$double.eps)))
        (average - truth) / truth else NA_real_,
      mse = mean((estimate - truth)^2),
      coverage = if (is.na(truth) || !any(is.finite(covered))) NA_real_ else
        mean(covered[is.finite(covered)]),
      power = if (any(tested)) mean(estimates$p_value[index][tested] < alpha) else NA_real_,
      n_estimates = length(index), aligned = estimates$aligned[index[1L]])
  })
  first <- vapply(groups, `[[`, integer(1), 1L)
  result <- cbind(estimates[first, c("model", labels), drop = FALSE], do.call(rbind, rows))
  row.names(result) <- NULL
  result
}

#' How often each analysis model is chosen by each criterion and by `lrt`
#' @return A data frame, one row per criterion and model.
#' @noRd
.mc_selection <- function(candidates, models, lrt) {
  names_of <- names(models)
  replications <- split(candidates, candidates$replication)
  criterion_rows <- lapply(c("aic", "bic", "sabic"), function(criterion) {
    chosen <- vapply(replications, function(rows) {
      if (!all(rows$valid) || nrow(rows) != length(names_of) ||
          anyNA(rows[[criterion]])) return(NA_character_)
      rows$model[which.min(rows[[criterion]])]
    }, character(1))
    .mc_choice_rows(criterion, chosen, names_of)
  })
  lrt_rows <- if (!is.null(lrt)) {
    full <- candidates[candidates$model == lrt[[2L]], , drop = FALSE]
    alpha <- attr(candidates, "alpha")
    chosen <- ifelse(is.na(full$lrt_p_value), NA_character_,
                     ifelse(full$lrt_p_value < alpha, lrt[[2L]], lrt[[1L]]))
    .mc_choice_rows("lrt", chosen, lrt)
  }
  result <- do.call(rbind, c(criterion_rows, list(lrt_rows)))
  result$n_classes <- vapply(result$model, function(name) models[[name]]$n_classes,
                             integer(1))
  result <- result[c("criterion", "model", "n_classes", "chosen", "proportion", "n_valid")]
  row.names(result) <- NULL
  result
}

#' Count the choices of one criterion
#' @noRd
.mc_choice_rows <- function(criterion, chosen, names_of) {
  valid <- !is.na(chosen)
  counts <- vapply(names_of, function(name) sum(chosen[valid] == name), integer(1))
  data.frame(criterion = criterion, model = names_of, chosen = unname(counts),
             proportion = if (any(valid)) unname(counts) / sum(valid) else NA_real_,
             n_valid = sum(valid), stringsAsFactors = FALSE)
}

#' One row per analysis model: its fit across the replications
#' @noRd
.mc_model_summary <- function(x) {
  candidates <- x$candidates
  selection <- x$selection
  rows <- lapply(x$models$model, function(name) {
    rows <- candidates[candidates$model == name, , drop = FALSE]
    valid <- rows$valid
    moment <- function(column, f) if (any(valid)) f(rows[[column]][valid]) else NA_real_
    spread <- function(values) if (length(values) > 1L) stats::sd(values) else NA_real_
    rate <- function(criterion) {
      at <- selection$criterion == criterion & selection$model == name
      if (any(at)) selection$proportion[at] else NA_real_
    }
    data.frame(model = name, n_classes = rows$n_classes[1L],
               n_parameters = suppressWarnings(max(rows$n_parameters, na.rm = TRUE)), # nolint: undesirable_function_linter. A model that never fitted has no count: -Inf becomes NA below.
               n_valid = sum(valid), n_failed = sum(!valid),
               log_likelihood_mean = moment("log_likelihood", mean),
               log_likelihood_sd = moment("log_likelihood", spread),
               aic_mean = moment("aic", mean), bic_mean = moment("bic", mean),
               sabic_mean = moment("sabic", mean),
               chosen_aic = rate("aic"), chosen_bic = rate("bic"),
               chosen_sabic = rate("sabic"), lrt_power = rate("lrt"),
               stringsAsFactors = FALSE)
  })
  result <- do.call(rbind, rows)
  result$n_parameters[!is.finite(result$n_parameters)] <- NA_integer_
  if (is.null(x$settings$lrt)) result$lrt_power <- NULL else
    result$lrt_power[result$model != x$settings$lrt[[2L]]] <- NA_real_
  row.names(result) <- NULL
  result
}

#' @rdname monte_carlo
#' @param x,object A `latents_monte_carlo` result.
#' @param row.names,optional Ignored.
#' @param ... Not used.
#' @export
as.data.frame.latents_monte_carlo <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be a `latents_monte_carlo` result" = inherits(x, "latents_monte_carlo"))
  .latents_warn_unused_arguments(list(...), "as.data.frame()",
                                 "It returns the parameter table.")
  x$parameters
}

#' @rdname monte_carlo
#' @export
summary.latents_monte_carlo <- function(object, ...) {
  stopifnot("`object` must be a `latents_monte_carlo` result" =
              inherits(object, "latents_monte_carlo"))
  .latents_warn_unused_arguments(list(...), "summary()",
                                 "It returns one row per analysis model.")
  result <- .mc_model_summary(object)
  class(result) <- c("summary_latents_monte_carlo", "data.frame")
  result
}

#' @rdname monte_carlo
#' @export
as.data.frame.summary_latents_monte_carlo <- function(x, row.names = NULL,
                                                      optional = FALSE, ...) {
  class(x) <- "data.frame"
  x
}

#' @rdname monte_carlo
#' @param digits Significant digits printed.
#' @export
print.summary_latents_monte_carlo <- function(x, digits = 4L, ...) {
  cat("Monte Carlo study: the analysis models across the replications\n\n")
  print(as.data.frame(x), digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname monte_carlo
#' @export
print.latents_monte_carlo <- function(x, digits = 3L, ...) {
  settings <- x$settings
  failed <- sum(!x$candidates$valid)
  cat(sprintf("Monte Carlo study: %d replications of %d units from %s\n",
              settings$reps, settings$n_units, settings$population))
  cat(sprintf("Analysis models: %s%s\n", paste(x$models$model, collapse = ", "),
              if (failed > 0L) sprintf("; %d fits failed or did not converge", failed) else ""))
  cat(sprintf("Coverage of %g%% intervals; power at alpha = %g\n\n",
              100 * settings$level, settings$alpha))
  table <- x$parameters
  if (nrow(table) > 0L) {
    shown <- table[setdiff(names(table), c("n_estimates", "aligned"))]
    print(shown, digits = digits, row.names = FALSE)
  }
  cat("\nget_best() for the models each criterion chooses; get_candidates() for",
      "every fit;\nsummary() for each model's fit across the replications.\n")
  invisible(x)
}

#' @rdname monte_carlo
#' @param y Ignored.
#' @export
plot.latents_monte_carlo <- function(x, y, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  table <- x$parameters
  table <- table[is.finite(table$population), , drop = FALSE]
  if (nrow(table) == 0L) {
    stop(errorCondition(
      "No parameter of this study has a population value to plot.",
      class = c("latents_nothing_to_plot", "latents_bad_argument"), call = NULL))
  }
  .gg_require()
  labels <- setdiff(names(table), c("model", "population", "average", "sd", "se_average",
                                    "se_ratio", "bias", "relative_bias", "mse",
                                    "coverage", "power", "n_estimates", "aligned"))
  table$parameter_label <- trimws(do.call(paste, c(lapply(table[labels], function(column) {
    ifelse(is.na(column), "", column)
  }), sep = " ")))
  table$parameter_label <- factor(table$parameter_label,
                                  levels = rev(unique(table$parameter_label)))
  table$low <- table$average - table$sd
  table$high <- table$average + table$sd
  # Estimate and population are told apart by shape as well as colour.
  ggplot2::ggplot(table, ggplot2::aes(y = parameter_label)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = low, xmax = high), width = 0,
                           colour = "#0072B2", orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(x = average, shape = "Average estimate",
                                     colour = "Average estimate"), size = 2) +
    ggplot2::geom_point(ggplot2::aes(x = population, shape = "Population value",
                                     colour = "Population value"), size = 2.5) +
    ggplot2::scale_shape_manual(values = c("Average estimate" = 16,
                                           "Population value" = 4), name = NULL) +
    ggplot2::scale_colour_manual(values = c("Average estimate" = "#0072B2",
                                            "Population value" = "#D55E00"), name = NULL) +
    ggplot2::facet_wrap(~model, scales = "free_x") +
    ggplot2::labs(x = "Average estimate, plus and minus one standard deviation", y = NULL,
                  title = "Monte Carlo recovery of the population values",
                  subtitle = sprintf("%d replications of %d units", x$settings$reps,
                                     x$settings$n_units)) +
    .gg_theme() +
    ggplot2::theme(legend.position = "bottom")
}
