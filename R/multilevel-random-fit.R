# Entry points of the cluster random-effect mixtures (R/multilevel-random.R):
# multilpa() and multilca() with `random_membership = TRUE`, and
# mixture_regression() with rows classified within clusters and `random` or
# `random_membership`.
#
# Each fit starts from the model without random effects, fitted by the
# entry point's own engine with the caller's starts: that model is the
# random-effect model at a variance of zero, so its maximum is a point of
# the larger model, and its log likelihood is kept beside the fit's.

#' Quadrature points of a cluster random-effect mixture
#' @param integration_points `NULL` or the caller's value.
#' @return The points per random effect: 15 unless given (with two effects
#'   11 points leave an error of 6e-3 in the log likelihood of the kit's
#'   regression, 15 points 5e-4).
#' @noRd
.mlr_points <- function(integration_points) {
  .latents_require(
    "`integration_points` must be NULL or a single whole number from 3 to 100" =
      is.null(integration_points) ||
      (is.numeric(integration_points) && length(integration_points) == 1L &&
         is.finite(integration_points) && integration_points == round(integration_points) &&
         integration_points >= 3 && integration_points <= 100))
  as.integer(integration_points %||% 15L)
}

#' Refuse the options a cluster random-effect mixture does not take
#' @param supplied Names of the arguments the caller gave.
#' @param accepted Names the model takes.
#' @param what The model, for the message.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.mlr_check_supplied <- function(supplied, accepted, what) {
  refused <- setdiff(supplied, accepted)
  if (length(refused) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(
    "%s takes %s. Not applicable: %s.", what,
    paste(sprintf("`%s`", accepted), collapse = ", "),
    paste(sprintf("`%s`", refused), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Cluster-level covariates as a units-by-terms matrix
#' @param values Units-by-terms numeric matrix with named columns (the
#'   columns named in `group_covariates`, or the model matrix of
#'   `group_membership` without its intercept), or `NULL`.
#' @param cluster Each unit's cluster index.
#' @param argument The argument, for the messages.
#' @return The matrix, constant within clusters, or `NULL` without columns;
#'   raises `latents_bad_data` for a missing value (the rows would have to
#'   be dropped before the fit: the model without the random effect, which
#'   starts it, does not read these columns) or a term that varies within
#'   a cluster.
#' @noRd
.mlr_cluster_covariates <- function(values, cluster, argument) {
  if (is.null(values) || ncol(values) == 0L) return(NULL)
  columns <- colnames(values)
  incomplete <- columns[colSums(is.na(values)) > 0L]
  if (length(incomplete)) {
    stop(errorCondition(sprintf(paste(
      "`%s` holds covariates of the clusters' random effect, which must be",
      "complete; %s has missing values. Drop those clusters or fill the",
      "values in before fitting (`missing` covers the model's other variables)."),
      argument, paste(sprintf("`%s`", incomplete), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  varies <- vapply(columns, function(column) {
    any(tapply(values[, column], cluster, function(v) max(v) - min(v)) > 0)
  }, logical(1))
  if (any(varies)) {
    stop(errorCondition(sprintf(paste(
      "`%s` holds covariates of the clusters' random effect, constant within",
      "a cluster; %s varies within clusters."), argument,
      paste(sprintf("`%s`", columns[varies]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  values
}

#' The columns of `group_covariates` as a matrix
#' @param data The data frame, rows as the units.
#' @param columns Column names.
#' @return A numeric matrix, or `NULL`; raises `latents_bad_data` for a name
#'   that is not a numeric column.
#' @noRd
.mlr_covariate_columns <- function(data, columns) {
  if (length(columns) == 0L) return(NULL)
  unusable <- columns[!vapply(columns, function(column) is.numeric(data[[column]]),
                              logical(1))]
  if (length(unusable)) {
    stop(errorCondition(sprintf(paste(
      "`group_covariates` names numeric columns of `data`; %s %s not. Code a",
      "factor or a transformed variable as columns of `data` first."),
      paste(sprintf("`%s`", unusable), collapse = ", "),
      if (length(unusable) == 1L) "is" else "are"),
      class = "latents_bad_data", call = NULL))
  }
  vapply(columns, function(column) as.numeric(data[[column]]), numeric(nrow(data))) |>
    matrix(nrow = nrow(data), dimnames = list(NULL, columns))
}

#' The terms of `group_membership` as a model matrix without intercept
#' @param formula One-sided formula.
#' @param data The rows the fit kept.
#' @return A numeric matrix (factors, transformations and interactions
#'   expanded), or `NULL` without terms.
#' @noRd
.mlr_covariate_terms <- function(formula, data) {
  if (length(attr(stats::terms(formula), "term.labels")) == 0L) return(NULL)
  absent <- setdiff(all.vars(formula), names(data))
  if (length(absent)) {
    stop(errorCondition(sprintf(
      "`group_membership` uses %s, not %s of `data`.",
      paste(sprintf("`%s`", absent), collapse = ", "),
      if (length(absent) == 1L) "a column" else "columns"),
      class = "latents_bad_data", call = NULL))
  }
  frame <- stats::model.frame(formula, data, na.action = stats::na.pass)
  design <- stats::model.matrix(formula, frame)
  design[, colnames(design) != "(Intercept)", drop = FALSE]
}

#' Refuse clusters that cannot carry a random effect
#'
#' A random effect is a distribution over the clusters: its standard
#' deviations, the slopes of its covariates, and the means they vary about
#' (the class logits' intercepts, the outcome's intercept, the group-class
#' logits) are estimated from the clusters, which must outnumber them. When
#' every cluster is one unit the effect is not identified at all: a random
#' intercept's variance adds to the residual's, and a random effect on the
#' logits only changes how the class proportions are written.
#' @param cluster Each unit's cluster: an index, or the values of `id`.
#' @param n_cluster_parameters The cluster-level parameters.
#' @param argument,units The argument that names the clusters and what its
#'   units are, for the message (`cluster` and persons for a trajectory).
#' @return `NULL`, invisibly; raises `latents_not_identified` or
#'   `latents_too_few_groups`.
#' @noRd
.mlr_check_clusters <- function(cluster, n_cluster_parameters, argument = "id",
                                units = "row") {
  sizes <- tabulate(match(cluster, unique(cluster[!is.na(cluster)])))
  if (all(sizes <= 1L)) {
    stop(errorCondition(sprintf(paste(
      "Every cluster of `%s` is a single %s. A random effect of the clusters",
      "is then not identified: a random intercept's variance cannot be told",
      "from the residual variance, and a random effect on the class logits",
      "only rewrites the class proportions. Clusters of several %ss are",
      "needed."), argument, units, units), class = "latents_not_identified", call = NULL))
  }
  .multilpa_require_clusters(
    length(sizes), n_cluster_parameters,
    "A random effect of the clusters (its standard deviations and the cluster-level means and slopes)",
    unit = "clusters")
  invisible(NULL)
}

#' The number of cluster-level parameters of a cluster random-effect mixture
#' @param n_classes,n_group_classes Numbers of classes and group classes.
#' @param random_membership,random_intercept Which random effects there are.
#' @param n_covariates Covariates of the random effect on the logits.
#' @return The count: the group-class logits; with group classes or a random
#'   membership effect the class logits' intercepts; that effect's loadings
#'   and its covariates' slopes; the outcome's intercept and the standard
#'   deviation about it.
#' @noRd
.mlr_cluster_parameters <- function(n_classes, n_group_classes, random_membership,
                                    random_intercept, n_covariates) {
  as.integer(
    (n_group_classes - 1L) +
      (random_membership || n_group_classes > 1L) * n_group_classes * (n_classes - 1L) +
      random_membership * (n_classes - 1L + n_covariates) + 2L * random_intercept)
}

#' Check the clusters of `id` before anything is fitted
#'
#' `.mlr_check_clusters()` on the column as given; the fit checks again on
#' the rows it keeps.
#' @param data,id The data and the column of the clusters.
#' @param n_cluster_parameters The cluster-level parameters.
#' @return `NULL`, invisibly.
#' @noRd
.mlr_check_id <- function(data, id, n_cluster_parameters) {
  if (is.character(id) && length(id) == 1L && id %in% names(data)) {
    .mlr_check_clusters(data[[id]], n_cluster_parameters)
  }
  invisible(NULL)
}

#' A cluster random-effect mixture's replicate search: from the full-sample
#' estimates
#'
#' The model is fitted in the data's own coordinates and its classes are
#' numbered by the packed vector, so the fit's vector is a point of the
#' replicate's model as it is, and the replicate's classes are the fit's.
#' A fit with a random effect held at zero gives no start: the likelihood is
#' stationary there in that effect's standard deviation.
#' @param spec The replicate's specification.
#' @param settings The fit's settings (`tol`, `max_iter`, `select_start`).
#' @return The result of `.mlr_search()` from that one start, or `NULL`:
#'   outside a replicate's fit, for a specification whose parameters are not
#'   the fit's, and where the search from the estimates fails; the replicate
#'   then has the starts of the fit.
#' @noRd
.mlr_replicate_search <- function(spec, settings) {
  fit <- .latents_replicate_warm("latents_multilevel_random")
  if (is.null(fit) || is.null(fit$theta)) return(NULL)
  found <- tryCatch({
    theta <- unname(fit$theta)
    stopifnot(identical(names(fit$theta), spec$names), all(is.finite(theta)),
              all(theta[.mlr_random_positions(spec)] != 0))
    .mlr_search(spec, list(theta = list(pmax(theta, spec$lower)), kind = "estimates"),
                settings$tol, settings$max_iter, settings$select_start)
  }, error = \(condition) NULL)
  if (is.null(found)) return(NULL)
  .latents_replicate_taken()
  found
}

#' Assemble the fit, with more quadrature points where the default is too few
#'
#' Without `integration_points` the rule has 15 points per random effect.
#' Where that is too coarse (a finer rule moves the log likelihood, or the
#' search does not settle because the coarse rule is not smooth), the search
#' goes on from its estimates with 31 points and, for one random effect, 61.
#' A fit that settled with 15 points is returned as it is.
#' @param spec The specification.
#' @param found Result of `.mlr_search()`.
#' @param settings The fit's settings.
#' @return The result of `.mlr_assemble()`; its warnings are those of the
#'   rule the fit is reported with.
#' @noRd
.mlr_refined <- function(spec, found, settings) {
  threshold <- .gi_gain_tolerance(settings$tol, spec$n_units)
  attempt <- function(spec, found) {
    raised <- list()
    fit <- withCallingHandlers(
      .mlr_assemble(spec, found, threshold),
      warning = function(condition) {
        raised <<- c(raised, list(condition))
        invokeRestart("muffleWarning")
      })
    list(fit = fit, raised = raised, found = found, settled = isTRUE(fit$converged) &&
           abs(fit$quadrature_change) <= .gi_quadrature_tolerance())
  }
  run <- attempt(spec, found)
  finer <- if (isTRUE(settings$refine) && spec$n_random > 0L) {
    if (spec$n_random == 1L) c(31L, 61L) else 31L
  }
  for (points in finer) {
    if (run$settled) break
    spec$integration_points <- points
    spec$rule <- .agh_rule(points, spec$n_random)
    again <- tryCatch(
      .mlr_search(spec, list(theta = list(run$found$theta), kind = "estimates"),
                  settings$tol, settings$max_iter, settings$select_start),
      latents_no_converge = function(condition) NULL)
    if (is.null(again)) break
    # The table of starts stays that of the search; the last row is this step.
    table <- run$found$starts
    table$selected <- FALSE
    again$starts$start <- max(table$start) + 1L
    again$starts$kind <- sprintf("%d points", points)
    again$starts <- rbind(table, again$starts)
    again[c("n_best_replicated", "passed_over")] <-
      run$found[c("n_best_replicated", "passed_over")]
    run <- attempt(spec, again)
  }
  invisible(lapply(run$raised, warning))
  run$fit
}

#' Run the search of a cluster random-effect mixture and finish the fit
#' @param spec The specification.
#' @param base Packed vector of the model without random effects.
#' @param spread Starting standard deviations of the random effects.
#' @param settings A list with `n_starts`, `max_iter`, `tol`, `seed`,
#'   `select_start`, `integration_points` and `refine` (whether the number of
#'   points is the fit's own choice).
#' @param baseline A list with the `log_likelihood` and `n_parameters` of the
#'   model without random effects and `theta`, its estimates in this model's
#'   coordinates (the random effects' standard deviations zero).
#' @param fields Further fields of the fit.
#' @param alternatives A named list of further starting vectors
#'   (`.mlr_starts()`).
#' @return A `latents_multilevel_random` fit.
#' @noRd
.mlr_finish <- function(spec, base, spread, settings, baseline, fields,
                        alternatives = list()) {
  .mlr_check_clusters(spec$cluster, .mlr_cluster_parameters(
    spec$n_classes, spec$n_group_classes, spec$random_membership, spec$random_intercept,
    ncol(spec$factor_covariates)))
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  found <- .mlr_replicate_search(spec, settings) %||% .mixture_with_seed(settings$seed, {
    starts <- .mlr_starts(spec, base, spread, settings$n_starts, alternatives)
    .mlr_search(spec, starts, settings$tol, settings$max_iter, settings$select_start)
  })
  fit <- .mlr_refined(spec, found, settings)
  spec <- fit$spec
  settings$integration_points <- spec$integration_points
  if (!fit$converged) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: a Newton step would still gain %.3g in log",
      "likelihood%s. Raise `integration_points`, `max_iter` or `n_starts`."), fit$gain,
      if (fit$modes_unconverged > 0L) sprintf(
        ", and the integrand's mode was not found in %d clusters",
        fit$modes_unconverged) else ""),
      class = "latents_no_converge", call = NULL))
  }
  if (!is.na(fit$passed_over)) {
    warning(warningCondition(sprintf(paste(
      "A start that did not converge ended at a higher log likelihood (%.4f)",
      "than the reported one (%.4f), which `select_start = \"converged\"`",
      "prefers. Raise `max_iter`, or report it with `select_start = \"likelihood\"`."),
      fit$passed_over, fit$log_likelihood),
      class = "latents_no_converge", call = NULL))
  }
  fit$information <- if (fit$converged) .mlr_information(fit)
  n <- fields$n_informative
  q <- fit$n_parameters
  deviance <- -2 * fit$log_likelihood
  posterior <- fit$class_posterior[fields$informative, , drop = FALSE]
  entropy_sum <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
  # The clusters are the independent units: `bic` and `sabic` count them, as
  # stats::BIC() does through nobs(); `bic_individual` counts the units.
  fit <- c(fit, fields, list(
    settings = settings, baseline = baseline,
    aic = deviance + 2 * q, bic = deviance + q * log(spec$n_clusters),
    bic_individual = deviance + q * log(n),
    sabic = deviance + q * log((spec$n_clusters + 2) / 24),
    entropy_sum = entropy_sum,
    relative_entropy = if (spec$n_classes > 1L) {
      1 - entropy_sum / (n * log(spec$n_classes))
    } else NA_real_,
    classes = max.col(fit$class_posterior, ties.method = "first")))
  class(fit) <- "latents_multilevel_random"
  fit
}

#' Fit a latent class or profile model with a random effect on the class logits
#'
#' [multilpa()] and [multilca()] under `random_membership = TRUE`.
#' @inheritParams multilpa
#' @param call The caller's call.
#' @return A `latents_multilevel_random` fit of kind `"profiles"`.
#' @noRd
.mlr_profiles_fit <- function(data, vars, id, n_profiles, n_group_classes,
                              profile_covariates, group_covariates, variance_model,
                              n_starts, max_iter, tol, min_variance, seed, missing,
                              categorical, integration_points, select_start, call) {
  .latents_require(
    "`random_membership = TRUE` needs `id`, the column of the clusters" =
      is.character(id) && length(id) == 1L && !is.na(id),
    "`random_membership = TRUE` needs at least two profiles" =
      is.numeric(n_profiles) && length(n_profiles) == 1L && is.finite(n_profiles) &&
      n_profiles >= 2,
    "`group_covariates` are covariates of the clusters' random effect here and need `n_group_classes = 1`" =
      length(group_covariates) == 0L || n_group_classes == 1L)
  points <- .mlr_points(integration_points)
  .mlr_check_id(data, id, .mlr_cluster_parameters(
    as.integer(n_profiles), as.integer(n_group_classes), TRUE, FALSE,
    length(group_covariates)))
  # The model without the random effect, by the profile engine's own search.
  baseline <- multilpa(
    data = data, vars = vars, id = id, n_profiles = n_profiles,
    n_group_classes = n_group_classes, profile_covariates = profile_covariates,
    variance_model = variance_model, n_starts = n_starts, max_iter = max_iter, tol = tol,
    min_variance = min_variance, seed = seed, missing = missing,
    categorical = categorical, select_start = select_start)
  n_classes <- baseline$n_profiles
  n_groups <- baseline$n_group_classes
  cluster <- baseline$group_index
  classes <- seq_len(n_classes)
  blocks <- list()
  pieces <- list()
  if (length(baseline$categorical)) {
    blocks$categorical <- .mlr_block_categorical(
      baseline$categorical_data, baseline$categorical_levels, n_classes)
    pieces$categorical <- unlist(lapply(baseline$categorical, function(item) {
      probability <- baseline$response_probabilities[[item]]
      logit <- log(probability[, -1L, drop = FALSE]) - log(probability[, 1L])
      as.vector(pmin(pmax(logit, -25), 25))
    }))
  }
  if (length(baseline$continuous)) {
    values <- baseline$indicator_data[, baseline$continuous, drop = FALSE]
    blocks$gaussian <- .mlr_block_gaussian(values, n_classes, baseline$variance_model,
                                           baseline$min_variance)
    spread <- log(baseline$variances) / 2
    pieces$gaussian <- c(as.vector(baseline$means),
                         if (identical(baseline$variance_model, "varying")) {
                           as.vector(spread)
                         } else spread[1L, ])
  }
  covariates <- if (length(profile_covariates)) {
    baseline$profile_design[[1L]][, -seq_len(n_groups), drop = FALSE]
  }
  if (!is.null(covariates)) dimnames(covariates) <- list(NULL, profile_covariates)
  spec <- .mlr_spec(
    unname(blocks), cluster, n_classes, n_groups, covariates = covariates,
    factor_covariates = .mlr_cluster_covariates(
      .mlr_covariate_columns(data, group_covariates), cluster, "group_covariates"),
    random_membership = TRUE, integration_points = points, reference = n_classes)
  # The baseline's membership model in this model's coordinates: logits
  # against the last profile, group classes against the first.
  free <- spec$free
  if (length(profile_covariates)) {
    coefficients <- baseline$profile_coefficients
    intercepts <- coefficients[seq_len(n_groups), , drop = FALSE]
    slopes <- coefficients[-seq_len(n_groups), , drop = FALSE]
    group_logit <- c(drop(baseline$group_coefficients), 0)
  } else {
    probability <- matrix(baseline$profile_probabilities, n_groups)
    intercepts <- log(probability[, free, drop = FALSE]) - log(probability[, n_classes])
    slopes <- NULL
    group_logit <- log(baseline$group_probabilities)
  }
  base <- rep(0, length(spec$names))
  base[spec$index$group] <- (group_logit - group_logit[1L])[-1L]
  base[spec$index$intercepts] <- pmin(pmax(as.vector(intercepts), -25), 25)
  base[spec$index$slopes] <- as.vector(slopes)
  base[unlist(spec$index$blocks)] <- unlist(pieces[names(blocks)])
  .mlr_finish(
    spec, base, spread = rep(1, n_classes - 1L),
    settings = list(n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
                    tol = tol, seed = seed, integration_points = points,
                    refine = is.null(integration_points),
                    select_start = select_start),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    theta = stats::setNames(base, spec$names)),
    fields = list(
      kind = "profiles", class_noun = "profile", call = call, id = id,
      vars = vars, categorical = baseline$categorical, continuous = baseline$continuous,
      categorical_levels = baseline$categorical_levels,
      cluster_values = baseline$group_values, n_observations = baseline$n_observations,
      informative = baseline$informative, n_informative = baseline$n_informative,
      n_clusters = spec$n_clusters, n_classes = n_classes, n_group_classes = n_groups,
      profile_covariates = profile_covariates, group_covariates = group_covariates,
      variance_model = baseline$variance_model, missing = baseline$missing))
}

#' The arguments of multilpa() a random membership effect takes
#' @noRd
.mlr_profile_arguments <- function() {
  c("data", "vars", "id", "n_profiles", "n_group_classes", "profile_covariates",
    "group_covariates", "variance_model", "n_starts", "max_iter", "tol", "min_variance",
    "seed", "missing", "categorical", "random_membership", "integration_points",
    "select_start")
}

#' Whether a regression call asks for a cluster random-effect mixture
#'
#' Rows classified within the units of `id` (`class_level = "observation"`)
#' with a random intercept of the units (`random`) or a random effect on the
#' class logits (`random_membership`).
#' @param random The caller's `random`, as a formula or `NULL`.
#' @param class_level The matched `class_level`.
#' @param random_membership The caller's value.
#' @param cluster The caller's `cluster`.
#' @return `TRUE` or `FALSE`; raises `latents_bad_argument` for a
#'   `random_membership` that is not `TRUE` or `FALSE`.
#' @noRd
.mlr_regression_requested <- function(random, class_level, random_membership, cluster) {
  .latents_require("`random_membership` must be TRUE or FALSE" =
                     isTRUE(random_membership) || isFALSE(random_membership))
  if (random_membership) return(TRUE)
  !is.null(random) && identical(class_level, "observation") && is.null(cluster)
}

#' Fit a two-level latent class growth model with a random class logit
#'
#' [mixture_regression()] with `id` (the persons), `class_level = "group"`,
#' `cluster` (the clusters of the persons) and `random_membership = TRUE`:
#' occasions within persons within clusters. A person's repeated measures
#' follow the trajectory of its class, without random effects within the
#' class, and the class logits of the persons of a cluster share a normal
#' random effect (Mplus User's Guide example 10.11).
#' @inheritParams mixture_regression
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_multilevel_random` fit of kind `"trajectory"`.
#' @noRd
.mlr_trajectory_fit <- function(formula, data, n_classes, family, id, cluster,
                                n_group_classes, common, membership, group_membership,
                                variance, thresholds, link, n_starts, max_iter, tol,
                                min_variance, seed, missing, random, integration_points,
                                select_start, supplied, call) {
  # `random = NULL` written out is the default, not a random effect asked for.
  .mlr_check_supplied(
    if (is.null(random)) setdiff(supplied, "random") else supplied,
    c("formula", "data", "n_classes", "family", "id", "class_level", "cluster",
      "n_group_classes", "common", "membership", "group_membership", "variance", "thresholds", "link", "n_starts",
      "max_iter", "tol", "min_variance", "seed", "missing", "random_membership",
      "integration_points", "select_start"),
    "A latent class growth model with a random class logit of the clusters")
  families <- c("binomial", "ordinal", "gaussian", "poisson")
  .latents_require(
    "A random class logit of the clusters of persons needs `id` (the persons) and `cluster` (their clusters)" =
      !is.null(id) && !is.null(cluster),
    "`random_membership = TRUE` with `class_level = \"group\"` is the latent class growth model of persons within clusters, for `family` \"binomial\", \"ordinal\", \"gaussian\" or \"poisson\"" =
      family %in% families,
    "`random_membership = TRUE` needs at least two classes" = n_classes >= 2L,
    "A random class logit of the clusters of persons is fitted with `n_group_classes = 1`: group classes of the clusters are the model without `random_membership`" =
      n_group_classes == 1L,
    "`variance` must be \"varying\" or \"equal\" with a random class logit" =
      variance %in% c("varying", "equal"),
    "`cluster` must name a column of `data` other than `id`" =
      cluster %in% names(data) && !identical(cluster, id))
  points <- .mlr_points(integration_points)
  # The model without the random effect: the single-level latent class
  # growth model, by the regression engine's own search.
  baseline <- mixture_regression(
    formula = formula, data = data, n_classes = n_classes, family = family, id = id,
    class_level = "group", common = common, membership = membership, variance = variance,
    thresholds = thresholds, link = link, n_starts = n_starts, max_iter = max_iter,
    tol = tol, min_variance = min_variance, seed = seed, missing = missing,
    select_start = select_start, vcov_type = "none")
  base_spec <- baseline$spec
  kept <- data[base_spec$kept_rows, , drop = FALSE]
  person <- base_spec$group_index
  n_units <- base_spec$n_groups
  first_row <- match(seq_len(n_units), person)
  values <- kept[[cluster]]
  if (anyNA(values)) {
    stop(errorCondition(sprintf(
      "`cluster` (`%s`) has missing values on rows of the fit.", cluster),
      class = "latents_bad_data", call = NULL))
  }
  varies <- vapply(split(values, person), function(one) length(unique(one)) > 1L,
                   logical(1))
  if (any(varies)) {
    stop(errorCondition(sprintf(paste(
      "The persons of `%s` are nested in the clusters of `%s`: every row of a",
      "person must have one cluster, and %d persons have several."), id, cluster,
      sum(varies)), class = "latents_bad_data", call = NULL))
  }
  cluster_levels <- sort(unique(values))
  cluster_index <- match(values[first_row], cluster_levels)
  .mlr_check_clusters(cluster_index, .mlr_cluster_parameters(
    n_classes, 1L, TRUE, FALSE,
    length(attr(stats::terms(group_membership), "term.labels"))),
    argument = "cluster", units = "person")
  # The outcome on its rows, as one of several outcomes is built: the
  # classes belong to the persons, so its own membership is never free.
  no_formula <- stats::as.formula("~ 1", env = baseenv())
  outcome <- .mixture_spec(
    formula, kept, 1L, family, NULL, "observation", 1L, common, no_formula, no_formula,
    variance, min_variance, "error", thresholds = thresholds, link = link, joint = TRUE)
  stopifnot("the outcome's rows must be those of the baseline fit" =
              outcome$n == base_spec$n)
  outcome$n_classes <- n_classes
  outcome$w <- matrix(1, outcome$n, 1L, dimnames = list(NULL, "(Intercept)"))
  outcome$intercept_only <- TRUE
  outcome$unit_index <- person
  outcome$acceleration <- "none"
  template <- baseline$params
  template$gamma <- matrix(0, 1L, n_classes)
  block <- .mlr_block_trajectory(outcome, template)
  covariates <- base_spec$w[, colnames(base_spec$w) != "(Intercept)", drop = FALSE]
  spec <- .mlr_spec(
    list(block), cluster_index, n_classes, 1L,
    covariates = if (ncol(covariates)) covariates,
    factor_covariates = .mlr_cluster_covariates(
      .mlr_covariate_terms(group_membership, kept[first_row, , drop = FALSE]),
      cluster_index, "group_membership"),
    random_membership = TRUE, integration_points = points, reference = 1L)
  full <- .mixture_pack(outcome, template)
  base <- rep(0, length(spec$names))
  base[spec$index$intercepts] <- baseline$params$gamma[1L, spec$free]
  base[spec$index$slopes] <- as.vector(baseline$params$gamma[-1L, spec$free, drop = FALSE])
  base[spec$index$blocks[[1L]]] <- full[.mvr_own(outcome, names(full))]
  .mlr_finish(
    spec, base, spread = rep(1, n_classes - 1L),
    settings = list(n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
                    tol = tol, seed = seed, integration_points = points,
                    refine = is.null(integration_points),
                    select_start = select_start),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    theta = stats::setNames(base, spec$names)),
    fields = list(
      kind = "trajectory", class_noun = "class", call = call, id = cluster, person = id,
      formula = formula, family = family, response = base_spec$response_name,
      cluster_values = cluster_levels, person_values = base_spec$group_levels,
      n_observations = n_units, n_rows = base_spec$n,
      informative = rep(TRUE, n_units), n_informative = n_units,
      n_clusters = spec$n_clusters, n_classes = n_classes, n_group_classes = 1L,
      variance = variance, random_intercept = FALSE))
}

#' Fit a two-level regression mixture with cluster random effects
#'
#' [mixture_regression()] with `id`, `class_level = "observation"` and
#' `random = "intercept"` and/or `random_membership = TRUE`.
#' @inheritParams mixture_regression
#' @param random One-sided formula or `NULL`.
#' @param random_membership Whether the class logits have a random effect.
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_multilevel_random` fit of kind `"regression"`.
#' @noRd
.mlr_regression_fit <- function(formula, data, n_classes, family, id, class_level,
                                n_group_classes, common, membership, group_membership,
                                variance, n_starts, max_iter, tol, min_variance, seed,
                                missing, random, random_membership, integration_points,
                                select_start, supplied, call) {
  .mlr_check_supplied(
    supplied,
    c("formula", "data", "n_classes", "family", "id", "class_level", "n_group_classes",
      "common", "membership", "group_membership", "variance", "n_starts", "max_iter",
      "tol", "min_variance", "seed", "missing", "random", "random_membership",
      "integration_points", "select_start"),
    "A regression mixture with random effects of the units of `id`")
  random_intercept <- !is.null(random)
  group_terms <- attr(stats::terms(group_membership), "term.labels")
  .latents_require(
    "Random effects of the units need `id`, the column of the units (clusters)" =
      !is.null(id),
    "Random effects of the units need `class_level = \"observation\"`: rows classified within the units. For classes of the units themselves, `random` with `class_level = \"group\"` is the growth mixture" =
      identical(class_level, "observation"),
    "Random effects of the units are fitted for `family = \"gaussian\"`" =
      identical(family, "gaussian"),
    "`random` must be \"intercept\" (`~ 1`): the units' random intercept" =
      !random_intercept || (length(attr(stats::terms(random), "term.labels")) == 0L &&
                              attr(stats::terms(random), "intercept") == 1L),
    "`random_membership = TRUE` needs at least two classes" =
      !random_membership || n_classes >= 2L,
    "`variance` must be \"varying\" or \"equal\" with random effects of the units" =
      variance %in% c("varying", "equal"),
    "`group_membership` holds covariates of the units' random membership effect here: it needs `random_membership = TRUE` and `n_group_classes = 1`" =
      length(group_terms) == 0L || (random_membership && n_group_classes == 1L))
  points <- .mlr_points(integration_points)
  .mlr_check_id(data, id, .mlr_cluster_parameters(
    n_classes, n_group_classes, random_membership, random_intercept, length(group_terms)))
  # The model without random effects, by the regression engine's own search.
  baseline <- mixture_regression(
    formula = formula, data = data, n_classes = n_classes, family = family, id = id,
    class_level = class_level, n_group_classes = n_group_classes, common = common,
    membership = membership, variance = variance, n_starts = n_starts,
    max_iter = max_iter, tol = tol, min_variance = min_variance, seed = seed,
    missing = missing, select_start = select_start, vcov_type = "none")
  base_spec <- baseline$spec
  params <- baseline$params
  cluster <- base_spec$group_index
  n_units <- base_spec$n
  block <- .mlr_block_regression(base_spec$y, base_spec$x, base_spec$z, base_spec$offset,
                                 n_classes, variance, base_spec$min_variance)
  # The membership design carries its intercept column except in the
  # two-level engine, where the group classes' indicators replace it.
  two_level <- !is.null(params$class_logits)
  covariates <- if (two_level) base_spec$w else base_spec$w[, -1L, drop = FALSE]
  kept <- data[base_spec$kept_rows, , drop = FALSE]
  spec <- .mlr_spec(
    list(block), cluster, n_classes, n_group_classes,
    covariates = if (ncol(covariates)) covariates,
    factor_covariates = .mlr_cluster_covariates(
      .mlr_covariate_terms(group_membership, kept), cluster, "group_membership"),
    random_membership = random_membership, random_intercept = random_intercept,
    integration_points = points, reference = 1L)
  # A regression's parameters in this model's coordinates.
  n_intercepts <- if (two_level) n_group_classes else 1L
  packed <- function(params) {
    logits <- params$class_logits %||% params$gamma
    base <- rep(0, length(spec$names))
    if (n_group_classes > 1L) base[spec$index$group] <- drop(params$delta)[-1L]
    base[spec$index$intercepts] <-
      as.vector(logits[seq_len(n_intercepts), spec$free, drop = FALSE])
    base[spec$index$slopes] <-
      as.vector(logits[-seq_len(n_intercepts), spec$free, drop = FALSE])
    sigma <- log(params$sigma2) / 2
    base[spec$index$blocks[[1L]]] <- c(
      as.vector(params$beta), params$common,
      if (identical(variance, "varying")) sigma else sigma[[1L]])
    base
  }
  # The spread between the units of the residuals of a regression, the units'
  # rows weighted by their class posteriors: a random intercept's start.
  between <- function(base, posterior) {
    residual <- rowSums(block$residual(base[spec$index$blocks[[1L]]], NULL) * posterior)
    stats::sd(tapply(residual, cluster, mean))
  }
  base <- packed(params)
  smallest <- 0.1 * sqrt(min(params$sigma2))
  spread <- c(if (random_membership) rep(1, n_classes - 1L),
              if (random_intercept) max(between(base, baseline$expectation$tau), smallest,
                                        na.rm = TRUE))
  # The classes of the outcome centred within its units: what separates the
  # units from each other is then left to the random intercept, where the
  # model without it gives it to the classes.
  alternatives <- list()
  if (random_intercept && n_starts > 0L) {
    centred <- base_spec
    centred$y <- base_spec$y - stats::ave(base_spec$y, cluster) + mean(base_spec$y)
    seeds <- .mixture_with_seed(seed, .mixture_run_starts(
      centred, 1L, min(max_iter, 200L), 1e-6, "random"))
    usable <- Filter(function(run) {
      !isTRUE(run$degenerate) && is.finite(run$expectation$log_likelihood)
    }, seeds)
    if (length(usable)) {
      best <- usable[[which.max(vapply(usable, function(run) {
        run$expectation$log_likelihood
      }, numeric(1)))]]
      start <- packed(best$params)
      start[.mlr_random_positions(spec)] <- c(
        if (random_membership) rep(1, n_classes - 1L),
        max(between(start, best$expectation$tau), smallest, na.rm = TRUE))
      alternatives$centred <- start
    }
  }
  .mlr_finish(
    spec, base, spread, alternatives = alternatives,
    settings = list(n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
                    tol = tol, seed = seed, integration_points = points,
                    refine = is.null(integration_points),
                    select_start = select_start),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    theta = stats::setNames(base, spec$names)),
    fields = list(
      kind = "regression", class_noun = "class", call = call, id = id,
      formula = formula, response = base_spec$response_name,
      cluster_values = base_spec$group_levels, n_observations = n_units,
      informative = rep(TRUE, n_units), n_informative = n_units,
      kept_rows = base_spec$kept_rows,
      n_clusters = spec$n_clusters, n_classes = n_classes,
      n_group_classes = n_group_classes, variance = variance,
      random_intercept = random_intercept)) |>
    .latents_keep_data(data)
}
