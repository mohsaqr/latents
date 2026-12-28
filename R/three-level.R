# Three-level profile and latent class models of multilpa(cluster = ) and
# multilca(cluster = ): rows (level 1) in groups (level 2, `id`) in clusters
# (level 3, `cluster`), with a class variable at every level (Vermunt 2003,
# 2008). A cluster belongs to one cluster class, each of its groups to one
# group class with probabilities that depend on the cluster class, and each
# row to one profile with probabilities that depend on its group's class:
#
#   L_c = sum_m omega_m prod_{j in c} sum_h tau_{h|m}
#           prod_{i in j} sum_k pi_{k|h} f_k(y_i)
#
# One cluster class is the two-level model of multilpa(): the clusters then
# carry no information. The likelihood factorizes level by level, so the E-step
# is one pass up the levels and one pass down.

utils::globalVariables(c("cluster_class", "probability"))

#' Arguments `multilpa()` accepts with a third level
#' @return A character vector of argument names.
#' @noRd
.three_level_arguments <- function() {
  c("data", "vars", "id", "cluster", "n_profiles", "n_group_classes",
    "n_cluster_classes", "variance_model", "n_starts", "max_iter", "tol",
    "min_variance", "seed", "missing", "categorical", "min_probability",
    "search", "n_screen", "screen_iter")
}

#' Refuse the arguments a three-level fit does not take
#' @param supplied Names of the arguments given in the call.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.three_level_check_supplied <- function(supplied) {
  other <- setdiff(supplied, c(.three_level_arguments(), ""))
  if (length(other) == 0L && all(c("id", "cluster", "n_profiles") %in% supplied)) {
    return(invisible(NULL))
  }
  stop(errorCondition(sprintf(paste(
    "A model with three levels (`cluster`) needs `id`, `cluster` and",
    "`n_profiles`; it takes %s.%s"),
    paste(sprintf("`%s`", .three_level_arguments()), collapse = ", "),
    if (length(other) > 0L) sprintf(" Not applicable: %s.",
      paste(sprintf("`%s`", other), collapse = ", ")) else ""),
    class = "latents_bad_argument", call = NULL))
}

#' Index the rows' groups and the groups' clusters
#'
#' A group is a value of `id` within a value of `cluster`, so groups may be
#' numbered from one in every cluster.
#'
#' @param data The data frame of the fit.
#' @param id,cluster Names of the group and the cluster column.
#' @return A list with `group_index` (group of each row), `cluster_of_group`
#'   (cluster of each group), `cluster_index` (cluster of each row),
#'   `n_groups`, `n_clusters`, `group_ids`, `cluster_ids`, `group_values`,
#'   `cluster_values`, `group_sizes`, `cluster_sizes` (groups in each cluster)
#'   and `nested_ids` (the number of `id` values found in several clusters).
#' @noRd
.three_level_levels <- function(data, id, cluster) {
  raw_groups <- data[[id]]
  usable <- function(values) {
    (is.character(values) || is.factor(values) || is.numeric(values)) &&
      is.null(dim(values)) && !anyNA(values) &&
      !(is.numeric(values) && any(!is.finite(values)))
  }
  unusable <- c(id, cluster)[!c(usable(raw_groups), usable(data[[cluster]]))]
  if (length(unusable) > 0L) {
    stop(errorCondition(sprintf(
      "%s must contain nonmissing, finite numeric, factor, or character identifiers.",
      paste(sprintf("`%s`", unusable), collapse = " and ")),
      class = "latents_bad_data", call = NULL))
  }
  clusters <- .multilpa_prepare_groups(data[[cluster]])
  # Match the native keys of both columns: pasted keys can collapse numeric
  # identifiers that print alike.
  id_index <- match(raw_groups, unique(raw_groups))
  pair <- (clusters$index - 1) * max(id_index) + id_index
  first <- !duplicated(pair)
  group_index <- match(pair, pair[first])
  cluster_of_group <- clusters$index[first]
  id_of_group <- id_index[first]
  repeated <- unique(id_of_group[duplicated(id_of_group)])
  id_labels <- as.character(unique(raw_groups))[id_of_group]
  group_ids <- if (length(repeated) == 0L) make.unique(id_labels) else
    make.unique(paste(clusters$ids[cluster_of_group], id_labels, sep = ":"))
  list(group_index = group_index, cluster_of_group = cluster_of_group,
       cluster_index = clusters$index, n_groups = length(cluster_of_group),
       n_clusters = clusters$n, group_ids = group_ids, cluster_ids = clusters$ids,
       group_values = raw_groups[first], cluster_values = clusters$values,
       group_sizes = tabulate(group_index, nbins = length(cluster_of_group)),
       cluster_sizes = tabulate(cluster_of_group, nbins = clusters$n),
       nested_ids = length(repeated))
}

#' Posterior probabilities at the three levels
#'
#' @param log_density Rows-by-profiles log densities, offset removed.
#' @param density_offset The per-row offset that was removed.
#' @param levels From `.three_level_levels()`.
#' @param parameters A list with `profile_probabilities` (group classes by
#'   profiles), `group_class_probabilities` (cluster classes by group classes)
#'   and `cluster_probabilities`.
#' @return A list with `log_likelihood`, `cluster_log_likelihood`,
#'   `cluster_posteriors`, `group_posteriors`, `group_joint` (one
#'   groups-by-group-classes matrix per cluster class: the group's class joint
#'   with its cluster's class), `subject_posteriors` and `joint` (one
#'   rows-by-profiles matrix per group class).
#' @noRd
.three_level_structure <- function(log_density, density_offset, levels, parameters) {
  group_index <- levels$group_index
  cluster_index <- levels$cluster_of_group
  n_group_classes <- nrow(parameters$profile_probabilities)
  n_cluster_classes <- length(parameters$cluster_probabilities)
  # One pass up: a row's likelihood under each group class, a group's under
  # each cluster class, a cluster's under its own class.
  marginalize <- function(scores) {
    top <- .multilpa_row_max(scores)
    weights <- exp(scores - top)
    total <- rowSums(weights)
    list(log_marginal = top + log(total), posterior = weights / total)
  }
  conditional <- lapply(seq_len(n_group_classes), function(h) {
    marginalize(sweep(log_density, 2L, log(parameters$profile_probabilities[h, ]), "+"))
  })
  group_evidence <- matrix(vapply(conditional, function(part) {
    as.numeric(rowsum(part$log_marginal, group_index, reorder = TRUE))
  }, numeric(levels$n_groups)), levels$n_groups, n_group_classes)
  group_top <- .multilpa_row_max(group_evidence)
  centred <- group_evidence - group_top
  within <- lapply(seq_len(n_cluster_classes), function(m) {
    marginalize(sweep(centred, 2L, log(parameters$group_class_probabilities[m, ]), "+"))
  })
  group_offset <- group_top +
    as.numeric(rowsum(density_offset, group_index, reorder = TRUE))
  cluster_evidence <- matrix(vapply(within, function(part) {
    as.numeric(rowsum(part$log_marginal, cluster_index, reorder = TRUE))
  }, numeric(levels$n_clusters)), levels$n_clusters, n_cluster_classes)
  top_level <- marginalize(sweep(cluster_evidence, 2L,
                                 log(parameters$cluster_probabilities), "+"))
  cluster_log_likelihood <- top_level$log_marginal +
    as.numeric(rowsum(group_offset, cluster_index, reorder = TRUE))
  # One pass down: each level's posterior is its conditional one weighted by
  # the posterior of the level above.
  cluster_posteriors <- top_level$posterior
  group_joint <- lapply(seq_len(n_cluster_classes), function(m) {
    within[[m]]$posterior * cluster_posteriors[cluster_index, m]
  })
  group_posteriors <- Reduce(`+`, group_joint)
  joint <- lapply(seq_len(n_group_classes), function(h) {
    conditional[[h]]$posterior * group_posteriors[group_index, h]
  })
  subject_posteriors <- Reduce(`+`, joint)
  log_likelihood <- sum(cluster_log_likelihood)
  if (!is.finite(log_likelihood) || any(!is.finite(subject_posteriors))) {
    stop("Non-finite likelihood or posterior probabilities.")
  }
  list(log_likelihood = log_likelihood,
       cluster_log_likelihood = cluster_log_likelihood,
       cluster_posteriors = cluster_posteriors, group_posteriors = group_posteriors,
       group_joint = group_joint, subject_posteriors = subject_posteriors,
       joint = joint)
}

#' E-step of the three-level model
#' @param x Rows-by-indicators matrix of the continuous indicators.
#' @param codes Integer codes of the categorical indicators, or `NULL`.
#' @param levels From `.three_level_levels()`.
#' @param parameters The model parameters.
#' @return As `.three_level_structure()`, plus `gaussian_moments`.
#' @noRd
.three_level_expectation <- function(x, codes, levels, parameters) {
  measurement <- .latents_measurement_log_density(x, parameters, codes)
  c(.three_level_structure(measurement$log_density, measurement$offset, levels,
                           parameters),
    list(gaussian_moments = measurement$moments))
}

#' M-step of the three-level model
#'
#' The measurement parameters and the profile probabilities are those of the
#' two-level model given the posteriors; the group-class probabilities of
#' each cluster class and the cluster-class probabilities are the expected
#' shares.
#'
#' @param x,codes The indicators.
#' @param expectation From `.three_level_expectation()`.
#' @param spec The model: `variance_model`, `min_variance`, `n_categories`,
#'   `min_probability`.
#' @param previous The parameters the expectation was taken at.
#' @return The updated parameters.
#' @noRd
.three_level_maximization <- function(x, codes, expectation, spec, previous) {
  cluster_counts <- colSums(expectation$cluster_posteriors)
  if (any(cluster_counts <= 0)) stop("A cluster class has zero effective membership.")
  updated <- .multilpa_maximization(
    x, expectation, spec$variance_model, spec$min_variance, codes = codes,
    n_categories = spec$n_categories, min_probability = spec$min_probability,
    previous = previous)
  group_counts <- t(matrix(vapply(expectation$group_joint, colSums,
                                  numeric(ncol(expectation$group_posteriors))),
                           ncol = length(expectation$group_joint)))
  updated$group_probabilities <- NULL
  updated$group_class_probabilities <- group_counts / rowSums(group_counts)
  updated$cluster_probabilities <- cluster_counts / sum(cluster_counts)
  if (any(!is.finite(unlist(updated, use.names = FALSE)))) {
    stop("Non-finite parameters in the M-step; check indicator scales.")
  }
  updated
}

#' Starting values of the three-level model
#'
#' The profiles and group classes start as those of the two-level model. The
#' clusters are then described by the group-class composition of their groups
#' under that start, and divided into the cluster classes: by Ward's method in
#' the first start, around randomly chosen clusters or at random in the others.
#'
#' @param x,codes The indicators.
#' @param levels From `.three_level_levels()`.
#' @param spec The model.
#' @param start_index Number of the start.
#' @param kind `"kmeans"`, `"partition"` or `"centres"`.
#' @return Strictly positive starting parameters.
#' @noRd
.three_level_initialize <- function(x, codes, levels, spec, start_index, kind) {
  initial <- .multilpa_initialize(
    x, levels$group_index, spec$n_profiles, spec$n_group_classes,
    spec$variance_model, spec$min_variance, start_index, codes = codes,
    n_categories = spec$n_categories, min_probability = spec$min_probability,
    hierarchical = start_index == 1L, kind = kind)
  n_classes <- spec$n_cluster_classes
  if (n_classes == 1L) {
    composition <- matrix(initial$group_probabilities, 1L)
    weights <- 1
  } else {
    two_level <- .multilpa_expectation(x, levels$group_index, initial, codes)
    composition <- rowsum(two_level$group_posteriors, levels$cluster_of_group,
                          reorder = TRUE) / levels$cluster_sizes
    hard <- if (start_index == 1L) {
      .multilpa_ward_assignments(composition, n_classes)
    } else if (identical(kind, "partition")) {
      sample(rep_len(seq_len(n_classes), nrow(composition)))
    } else {
      centres <- composition[sample.int(nrow(composition), n_classes), , drop = FALSE]
      distance <- matrix(vapply(seq_len(n_classes), function(m) {
        colSums((t(composition) - centres[m, ])^2)
      }, numeric(nrow(composition))), nrow(composition))
      max.col(-distance, ties.method = "first")
    }
    member <- 0.9 * outer(hard, seq_len(n_classes), "==") + 0.1 / n_classes
    # Weighted by the clusters' numbers of groups, as the M-step counts them.
    composition <- crossprod(member * levels$cluster_sizes, composition) +
      0.1 / spec$n_group_classes
    composition <- composition / rowSums(composition)
    weights <- colMeans(member)
  }
  initial$group_probabilities <- NULL
  c(initial, list(group_class_probabilities = unname(composition),
                  cluster_probabilities = weights))
}

#' EM for the three-level model from one start
#'
#' `pause` and `resume` are as for `.latents_em()`.
#' @return Final parameters, expectation and convergence record.
#' @noRd
.three_level_em <- function(x, codes, levels, parameters, spec, max_iter, tol,
                            stop_scale, pause = Inf, resume = NULL) {
  fit <- .latents_em(
    parameters,
    evaluate = function(point) .three_level_expectation(x, codes, levels, point),
    maximize = function(point, expectation) {
      .three_level_maximization(x, codes, expectation, spec, point)
    },
    max_iter = max_iter, tol = tol,
    settings = .latents_em_settings(
      stop_scale = stop_scale, accelerate = .three_level_accelerator(x, parameters)),
    pause = pause, resume = resume)
  result <- list(parameters = fit$state, expectation = fit$expectation,
                 converged = fit$converged, iterations = fit$iterations,
                 history = fit$history)
  if (!is.null(fit$checkpoint)) result$checkpoint <- fit$checkpoint
  result
}

#' Free parameters of a three-level model
#' @return A single integer.
#' @noRd
.three_level_count <- function(spec) {
  gaussian <- spec$n_profiles * spec$n_continuous +
    (if (identical(spec$variance_model, "equal")) 1L else spec$n_profiles) *
    spec$n_continuous
  categorical <- if (is.null(spec$n_categories)) 0L else
    .multilpa_categorical_parameters(spec$n_profiles, spec$n_categories)
  as.integer((spec$n_cluster_classes - 1L) +
               spec$n_cluster_classes * (spec$n_group_classes - 1L) +
               spec$n_group_classes * (spec$n_profiles - 1L) + gaussian + categorical)
}

#' Fit a model with three levels
#'
#' Called by `multilpa(cluster = )`.
#' @return An object of class `multilpa_three_level`.
#' @noRd
.three_level_fit <- function(data, vars, id, cluster, n_profiles, n_group_classes,
                             n_cluster_classes, variance_model, n_starts, max_iter,
                             tol, min_variance, seed, missing, categorical,
                             min_probability, search, n_screen, screen_iter, call) {
  .latents_check_data_frame(data, call[["data"]])
  if (is.null(id)) {
    stop(errorCondition(paste(
      "`cluster` names a third level above the `id` groups, and this call has no",
      "`id`. For rows in groups alone, name the groups in `id` of `multilpa()` or",
      "`multilca()`."), class = "latents_bad_argument", call = NULL))
  }
  .latents_require(
    "`vars` must be a character vector of column names" = is.character(vars),
    "`id` must be a single column name" = is.character(id) && length(id) == 1L,
    "`cluster` must be a single column name" =
      is.character(cluster) && length(cluster) == 1L && !is.na(cluster),
    "`categorical` must be a character vector of indicator names" =
      is.character(categorical) && !anyNA(categorical),
    "`min_probability` must be a single number in (0, 1)" =
      is.numeric(min_probability) && length(min_probability) == 1L &&
      is.finite(min_probability) && min_probability > 0 && min_probability < 1)
  if (!is.numeric(n_cluster_classes) || length(n_cluster_classes) != 1L ||
      !is.finite(n_cluster_classes) || n_cluster_classes < 1 ||
      n_cluster_classes != floor(n_cluster_classes) ||
      n_cluster_classes > .Machine$integer.max) {
    stop(errorCondition("n_cluster_classes must be a positive integer.",
                        class = "latents_bad_argument", call = NULL))
  }
  .multilpa_check_arguments(data, vars, id, n_profiles, n_group_classes, n_starts,
                            max_iter, tol, min_variance, min_probability, seed,
                            categorical)
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!cluster %in% names(data)) {
    refuse(sprintf("`cluster` names `%s`, which `data` does not have.%s", cluster,
                   .latents_did_you_mean(cluster, names(data))))
  }
  if (cluster %in% c(vars, id)) {
    refuse(sprintf("`cluster` (`%s`) is also %s; the cluster column must be its own.",
                   cluster, if (identical(cluster, id)) "`id`" else "listed in `vars`"))
  }
  spec <- list(n_profiles = as.integer(n_profiles),
               n_group_classes = as.integer(n_group_classes),
               n_cluster_classes = as.integer(n_cluster_classes),
               variance_model = variance_model, min_probability = min_probability)
  levels <- .three_level_levels(data, id, cluster)
  if (spec$n_cluster_classes > levels$n_clusters) {
    stop(errorCondition(sprintf("%d cluster classes cannot be estimated from %d clusters.",
                                spec$n_cluster_classes, levels$n_clusters),
                        class = "latents_unidentified", call = NULL))
  }
  if (spec$n_group_classes > levels$n_groups) {
    stop(errorCondition(sprintf("%d group classes cannot be estimated from %d groups.",
                                spec$n_group_classes, levels$n_groups),
                        class = "latents_unidentified", call = NULL))
  }
  # With one group class every group has the same class, so the clusters
  # cannot differ in their groups' classes.
  if (spec$n_cluster_classes > 1L && spec$n_group_classes == 1L) {
    stop(errorCondition(paste(
      "Cluster classes differ in the classes of their groups, so more than one",
      "cluster class needs more than one group class (`n_group_classes`)."),
      class = "latents_unidentified", call = NULL))
  }
  # As in the two-level model: group classes differ in the profiles of their
  # rows, so they need two profiles and a group of more than one row; and
  # cluster classes differ in the classes of their groups, so they need a
  # cluster of more than one group.
  if (spec$n_group_classes > 1L &&
      (spec$n_profiles == 1L || all(levels$group_sizes == 1L))) {
    stop(errorCondition(
      "Multiple group classes are not identifiable with one profile or only singleton groups.",
      class = "latents_unidentified", call = NULL))
  }
  if (spec$n_cluster_classes > 1L && all(levels$cluster_sizes == 1L)) {
    stop(errorCondition(paste(
      "Multiple cluster classes are not identifiable when every cluster has one",
      "group: the groups are then the clusters (leave `cluster` out)."),
      class = "latents_unidentified", call = NULL))
  }
  prepared <- .multilpa_prepare_indicators(data, vars, categorical, missing,
                                           min_probability)
  x <- prepared$x
  # Without continuous indicators the matrix has no columns and no type.
  storage.mode(x) <- "double"
  prepared$x <- x
  codes <- prepared$codes
  spec$n_continuous <- ncol(x)
  spec$n_categories <- prepared$n_categories
  spec$min_variance <- .latents_resolve_min_variance(min_variance, x)
  n_observed <- .latents_observed_values(x, codes)
  .latents_local_seed(seed)
  screen <- .latents_search_screen(search, n_starts, n_screen, max_iter,
                                   screen_iter = screen_iter)
  # Every start is prepared before any is run; EM draws no random numbers.
  best <- .cross_level_select(.latents_run_starts(n_starts, prepare = function(start_index) {
    .three_level_initialize(x, codes, levels, spec, start_index,
                            kind = .latents_start_kind(start_index, n_starts))
  }, run = function(start_index, start, pause = Inf, resume = NULL) {
    .three_level_em(x, codes, levels, start %||% resume$state, spec, max_iter, tol,
                    n_observed, pause = pause, resume = resume)
  }, select_start = "likelihood", screen = screen, tie = tol * max(1, n_observed)),
  n_starts, n_observed)
  best <- .three_level_finish(best, prepared, levels, spec, vars)
  result <- .three_level_result(best, data, prepared, levels, spec, vars, id, cluster,
                                missing, max_iter, tol, call)
  record <- .latents_search_record(search, n_starts, screen, "likelihood", "allow")
  result[names(record)] <- record
  result
}

#' Take the best start to its stationary point
#'
#' EM stops on the change in the log likelihood. Where the likelihood is flat,
#' as it is between group classes that are hard to tell apart, the estimates
#' are then still some 1e-5 from the maximum although the log likelihood has
#' all its digits. Newton steps on the exact scores of the free parameters
#' (`.three_level_scores()`, `.polish_newton()`) finish the climb. The start is
#' left as EM returned it when it did not converge, when an estimate is on a
#' bound (the free coordinates have no stationary point there), and when the
#' steps do not end at a log likelihood at least as high.
#'
#' @param best The selected start: `parameters`, `expectation`, `converged`.
#' @param prepared The indicators, from `.multilpa_prepare_indicators()`.
#' @param levels From `.three_level_levels()`.
#' @param spec The model's specification.
#' @param vars The indicators' names.
#' @return `best`, its `parameters` and `expectation` at the stationary point
#'   when one was reached.
#' @noRd
.three_level_finish <- function(best, prepared, levels, spec, vars) {
  parameters <- best$parameters
  probabilities <- c(unlist(parameters$response_probabilities, use.names = FALSE),
                     parameters$profile_probabilities,
                     parameters$group_class_probabilities, parameters$cluster_probabilities)
  on_bound <- any(probabilities < 1e-6) ||
    any(parameters$variances <= spec$min_variance * (1 + 1e-8))
  if (!isTRUE(best$converged) || on_bound) return(best)
  # What the packing and the scores read of a fit.
  carrier <- list(spec = spec, levels = levels, indicator_data = prepared$x,
                  categorical_data = prepared$codes, continuous = prepared$continuous,
                  categorical = setdiff(vars, prepared$continuous),
                  categorical_levels = prepared$encoded$levels)
  theta <- .three_level_pack(parameters, carrier)
  if (length(theta) == 0L) return(best)
  descent <- function(point) -colSums(.three_level_scores(point, carrier))
  point <- tryCatch(.polish_newton(unname(theta), descent, rep(1e-5, length(theta))),
                    error = function(condition) NULL)
  if (is.null(point) || !all(is.finite(point))) return(best)
  finished <- .three_level_unpack(point, carrier)
  expectation <- .three_level_expectation(prepared$x, prepared$codes, levels, finished)
  before <- best$expectation$log_likelihood
  if (!is.finite(expectation$log_likelihood) ||
      expectation$log_likelihood < before - 1e-10 * (1 + abs(before)) ||
      any(finished$variances < spec$min_variance)) {
    return(best)
  }
  best$parameters <- finished
  best$expectation <- expectation
  best
}

#' Names of the classes at the three levels
#' @return A list with `profiles`, `groups` and `clusters`.
#' @noRd
.three_level_names <- function(spec) {
  list(profiles = paste0("profile_", seq_len(spec$n_profiles)),
       groups = paste0("group_class_", seq_len(spec$n_group_classes)),
       clusters = paste0("cluster_class_", seq_len(spec$n_cluster_classes)))
}

#' Relative entropy of a posterior classification
#' @param posteriors Units-by-classes posterior probabilities.
#' @return One number in (0, 1], or `NA` with one class.
#' @noRd
.three_level_entropy <- function(posteriors) {
  if (ncol(posteriors) < 2L) return(NA_real_)
  terms <- ifelse(posteriors > 0, posteriors * log(posteriors), 0)
  1 + sum(terms) / (nrow(posteriors) * log(ncol(posteriors)))
}

#' Assemble the three-level result object
#' @return An object of class `multilpa_three_level`.
#' @noRd
.three_level_result <- function(fitted, data, prepared, levels, spec, vars, id,
                                cluster, missing, max_iter, tol, call) {
  names <- .three_level_names(spec)
  p <- .multilpa_label_parameters(fitted$parameters, names$profiles,
                                  prepared$continuous, setdiff(vars, prepared$continuous),
                                  prepared$encoded$levels)
  dimnames(p$profile_probabilities) <- list(names$groups, names$profiles)
  dimnames(p$group_class_probabilities) <- list(names$clusters, names$groups)
  names(p$cluster_probabilities) <- names$clusters
  expectation <- fitted$expectation
  subject_posteriors <- matrix(expectation$subject_posteriors, nrow(data),
                               dimnames = list(rownames(data), names$profiles))
  group_posteriors <- matrix(expectation$group_posteriors, levels$n_groups,
                             dimnames = list(levels$group_ids, names$groups))
  cluster_posteriors <- matrix(expectation$cluster_posteriors, levels$n_clusters,
                               dimnames = list(levels$cluster_ids, names$clusters))
  n_parameters <- .three_level_count(spec)
  log_likelihood <- expectation$log_likelihood
  observed_per_row <- rowSums(!is.na(prepared$x)) +
    .multilpa_categorical_observed(prepared$codes)
  n_informative <- sum(observed_per_row > 0L)
  boundary <- spec$n_continuous > 0L &&
    any(p$variances <= spec$min_variance * (1 + 1e-8))
  effective <- list(profiles = colSums(subject_posteriors),
                    groups = colSums(group_posteriors),
                    clusters = colSums(cluster_posteriors))
  small_classes <- any(unlist(effective, use.names = FALSE) < 1)
  result <- c(p, list(
    call = call, vars = vars, continuous = prepared$continuous,
    categorical = setdiff(vars, prepared$continuous),
    categorical_levels = prepared$encoded$levels, categorical_data = prepared$codes,
    indicator_data = prepared$x, min_probability = spec$min_probability,
    id = id, cluster = cluster, levels = levels,
    group_ids = levels$group_ids, cluster_ids = levels$cluster_ids,
    n_profiles = spec$n_profiles, n_group_classes = spec$n_group_classes,
    n_cluster_classes = spec$n_cluster_classes, variance_model = spec$variance_model,
    missing = missing, max_iter = max_iter, tol = tol, min_variance = spec$min_variance,
    spec = spec,
    subject_posteriors = subject_posteriors, group_posteriors = group_posteriors,
    cluster_posteriors = cluster_posteriors,
    subject_profiles = max.col(subject_posteriors, ties.method = "first"),
    group_classes = max.col(group_posteriors, ties.method = "first"),
    cluster_classes = max.col(cluster_posteriors, ties.method = "first"),
    profile_prevalences = stats::setNames(colMeans(subject_posteriors), names$profiles),
    group_class_prevalences = stats::setNames(colMeans(group_posteriors), names$groups),
    log_likelihood = log_likelihood,
    cluster_log_likelihood = stats::setNames(expectation$cluster_log_likelihood,
                                             levels$cluster_ids),
    n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(levels$n_clusters) * n_parameters,
    bic_clusters = -2 * log_likelihood + log(levels$n_clusters) * n_parameters,
    bic_groups = -2 * log_likelihood + log(levels$n_groups) * n_parameters,
    bic_individual = -2 * log_likelihood + log(n_informative) * n_parameters,
    entropy = c(profiles = .three_level_entropy(subject_posteriors),
                groups = .three_level_entropy(group_posteriors),
                clusters = .three_level_entropy(cluster_posteriors)),
    n_observations = nrow(data), n_informative = n_informative,
    n_groups = levels$n_groups, n_clusters = levels$n_clusters,
    converged = isTRUE(fitted$converged), iterations = fitted$iterations,
    log_likelihood_history = fitted$history, starts = fitted$starts,
    n_best_replicated = fitted$n_best_replicated,
    replication_tolerance = fitted$replication_tolerance,
    boundary = boundary, small_classes = small_classes,
    effective_counts = effective))
  class(result) <- "multilpa_three_level"
  if (!result$converged && max_iter > 0L) {
    warning(warningCondition(
      "The best start did not converge; increase max_iter and see get_results(fit, \"starts\").",
      class = "latents_unconverged", call = NULL))
  }
  if (boundary) {
    warning(warningCondition(
      "A variance reached min_variance; this is a bound-active constrained fit.",
      class = "latents_boundary", call = NULL))
  }
  if (small_classes) {
    warning(warningCondition(
      "A profile, group class or cluster class has effective membership below one.",
      class = "latents_small_classes", call = NULL))
  }
  result
}

#' Names of the tables of a three-level fit
#' @param fit Unused; the names do not depend on the fit.
#' @return A character vector of the names `get_results()` takes.
#' @noRd
.three_level_tables <- function(fit = NULL) {
  c("profiles", "responses", "profile_probabilities", "group_class_probabilities",
    "cluster_classes", "clusters", "groups", "assignments", "fit", "starts",
    if (!is.null(fit[["data"]])) "data")
}

#' @noRd
#' @param x A `multilpa_three_level` fit.
#' @param what The name of one table, or `"all"`.
#' @return A data frame, or a named list of every table for `"all"`.
#' @export
get_results.multilpa_three_level <- function(x, what = "profiles", ...) {
  .latents_warn_unused_arguments(
    list(...), "get_results()",
    "The tables of a three-level model take no further arguments.")
  what <- .latents_match_arg(what, c(.three_level_tables(x), "all"))
  if (identical(what, "all")) {
    return(.latents_relabel(stats::setNames(lapply(.three_level_tables(x), function(name) {
      .three_level_table(x, name)
    }), .three_level_tables(x)), x))
  }
  .latents_relabel(.three_level_table(x, what), x, what)
}

#' Build one table of a three-level fit
#' @param x A `multilpa_three_level` fit.
#' @param what Name of the table.
#' @return A data frame.
#' @noRd
.three_level_table <- function(x, what) {
  profile_names <- colnames(x$subject_posteriors)
  group_names <- colnames(x$group_posteriors)
  cluster_names <- colnames(x$cluster_posteriors)
  long <- function(matrix, row_name, column_name, value_name) {
    cells <- expand.grid(row = seq_len(nrow(matrix)), column = seq_len(ncol(matrix)))
    stats::setNames(data.frame(rownames(matrix)[cells$row],
                               colnames(matrix)[cells$column], as.vector(matrix),
                               stringsAsFactors = FALSE),
                    c(row_name, column_name, value_name))
  }
  modal <- function(posteriors) max.col(posteriors, ties.method = "first")
  group_class <- modal(x$group_posteriors)
  cluster_class <- modal(x$cluster_posteriors)
  switch(what,
    profiles = if (length(x$continuous) == 0L) {
      data.frame(profile = character(), indicator = character(), mean = numeric(),
                 variance = numeric(), prevalence = numeric(), stringsAsFactors = FALSE)
    } else {
      cells <- expand.grid(indicator = seq_along(x$continuous),
                           profile = seq_along(profile_names))
      data.frame(profile = profile_names[cells$profile],
                 indicator = x$continuous[cells$indicator],
                 mean = x$means[cbind(cells$profile, cells$indicator)],
                 variance = x$variances[cbind(cells$profile, cells$indicator)],
                 prevalence = unname(x$profile_prevalences)[cells$profile],
                 stringsAsFactors = FALSE)
    },
    responses = if (length(x$categorical) == 0L) {
      data.frame(profile = character(), indicator = character(),
                 category = character(), probability = numeric(),
                 stringsAsFactors = FALSE)
    } else {
      do.call(rbind, lapply(x$categorical, function(indicator) {
        block <- x$response_probabilities[[indicator]]
        table <- long(t(block), "category", "profile", "probability")
        data.frame(profile = table$profile, indicator = indicator,
                   category = table$category, probability = table$probability,
                   stringsAsFactors = FALSE)
      }))
    },
    profile_probabilities = {
      table <- long(t(x$profile_probabilities), "profile", "group_class", "probability")
      table[c("group_class", "profile", "probability")]
    },
    group_class_probabilities = {
      table <- long(t(x$group_class_probabilities), "group_class", "cluster_class",
                    "probability")
      table[c("cluster_class", "group_class", "probability")]
    },
    cluster_classes = data.frame(
      cluster_class = cluster_names, probability = unname(x$cluster_probabilities),
      count = unname(colSums(x$cluster_posteriors)),
      n_assigned = tabulate(cluster_class, length(cluster_names)),
      stringsAsFactors = FALSE),
    clusters = cbind(
      stats::setNames(data.frame(x$cluster_ids, stringsAsFactors = FALSE), x$cluster),
      data.frame(n_groups = x$levels$cluster_sizes,
                 log_likelihood = unname(x$cluster_log_likelihood),
                 cluster_class = cluster_names[cluster_class],
                 posterior = x$cluster_posteriors[cbind(seq_along(cluster_class),
                                                        cluster_class)],
                 stats::setNames(as.data.frame(unname(x$cluster_posteriors)),
                                 paste0("probability_", cluster_names)),
                 stringsAsFactors = FALSE)),
    groups = cbind(
      stats::setNames(data.frame(x$cluster_ids[x$levels$cluster_of_group],
                                 as.character(x$levels$group_values),
                                 stringsAsFactors = FALSE),
                      c(x$cluster, x$id)),
      data.frame(n = x$levels$group_sizes,
                 group_class = group_names[group_class],
                 posterior = x$group_posteriors[cbind(seq_along(group_class),
                                                      group_class)],
                 stats::setNames(as.data.frame(unname(x$group_posteriors)),
                                 paste0("probability_", group_names)),
                 stringsAsFactors = FALSE)),
    assignments = {
      profile <- modal(x$subject_posteriors)
      group <- x$levels$group_index
      cbind(data.frame(row = seq_along(group)),
            stats::setNames(data.frame(x$cluster_ids[x$levels$cluster_index],
                                       as.character(x$levels$group_values)[group],
                                       stringsAsFactors = FALSE),
                            c(x$cluster, x$id)),
            data.frame(profile = profile_names[profile],
                       posterior = x$subject_posteriors[cbind(seq_along(profile), profile)],
                       group_class = group_names[group_class[group]],
                       cluster_class = cluster_names[cluster_class[x$levels$cluster_index]],
                       stringsAsFactors = FALSE))
    },
    fit = data.frame(
      n_profiles = x$n_profiles, n_group_classes = x$n_group_classes,
      n_cluster_classes = x$n_cluster_classes, log_likelihood = x$log_likelihood,
      n_parameters = x$n_parameters, aic = x$aic, bic_clusters = x$bic_clusters,
      bic_groups = x$bic_groups, bic_individual = x$bic_individual,
      entropy_profiles = x$entropy[["profiles"]], entropy_groups = x$entropy[["groups"]],
      entropy_clusters = x$entropy[["clusters"]],
      n_clusters = x$n_clusters, n_groups = x$n_groups, n_obs = x$n_informative,
      converged = x$converged, boundary = x$boundary, stringsAsFactors = FALSE),
    starts = x$starts,
    data = .latents_fit_data(x))
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @return A data frame: the table named by `what`.
#' @export
as.data.frame.multilpa_three_level <- function(x, row.names = NULL, optional = FALSE,
                                               what = "profiles", ...) {
  .latents_unrounded(get_results.multilpa_three_level(x, what = what, ...))
}

#' One line of class shares for print()
#' @param label The line's heading.
#' @param shares,counts Named class shares and the numbers assigned.
#' @param width Width the heading is padded to.
#' @return One character string.
#' @noRd
.three_level_share_line <- function(label, shares, counts, width) {
  cat(sprintf("%s %s\n", formatC(label, width = -width),
              paste(sprintf("%s %.1f%% (%s)", names(shares), 100 * shares,
                            format(round(counts), big.mark = ",")),
                    collapse = "   ")))
}

#' @noRd
#' @return `x`, invisibly.
#' @export
print.multilpa_three_level <- function(x, ...) {
  kind <- if (length(x$continuous) == 0L) "latent class analysis" else
    "latent profile analysis"
  counted <- function(n, noun) sprintf("%d %s", n, if (n == 1L) noun else paste0(noun, "s"))
  cat(sprintf("Three-level %s: %s, %s, %s\n", kind,
              counted(x$n_profiles, "profile"),
              sub("classs$", "classes", counted(x$n_group_classes, "group class")),
              sub("classs$", "classes", counted(x$n_cluster_classes, "cluster class"))))
  cat(sprintf("%s individuals in %s groups in %s clusters\n",
              format(x$n_informative, big.mark = ","),
              format(x$n_groups, big.mark = ","), format(x$n_clusters, big.mark = ",")))
  cat(sprintf("Log likelihood: %.6f | AIC: %.3f | BIC (clusters): %.3f\n",
              x$log_likelihood, x$aic, x$bic_clusters))
  cat(sprintf("Converged: %s | iterations: %s | best log likelihood reached by %d of %d starts\n",
              if (x$converged) "TRUE" else "FALSE", format(x$iterations),
              x$n_best_replicated, nrow(x$starts)))
  cat("\n")
  relabelled <- .latents_relabel(list(
    profiles = data.frame(profile = names(x$profile_prevalences), stringsAsFactors = FALSE),
    groups = data.frame(group_class = names(x$group_class_prevalences),
                        stringsAsFactors = FALSE)), x)
  profile_shares <- stats::setNames(x$profile_prevalences, relabelled$profiles$profile)
  group_shares <- stats::setNames(x$group_class_prevalences,
                                  relabelled$groups$group_class)
  .three_level_share_line("Class sizes", profile_shares, x$effective_counts$profiles, 15L)
  .three_level_share_line("Group classes", group_shares, x$effective_counts$groups, 15L)
  .three_level_share_line("Cluster classes", x$cluster_probabilities,
                          x$effective_counts$clusters, 15L)
  if (length(x$continuous) > 0L) {
    cat("\nMeans\n")
    means <- t(x$means)
    colnames(means) <- relabelled$profiles$profile
    print(data.frame(indicator = rownames(means), round(means, 3), check.names = FALSE),
          row.names = FALSE)
  }
  cat(paste0("\nEvery table by its name: get_results(x, \"<name>\"), e.g. \"profiles\",",
             " \"profile_probabilities\",\n\"group_class_probabilities\", \"clusters\";",
             " standard errors: parameter_inference(x).\n"))
  invisible(x)
}

#' @noRd
#' @param object A `multilpa_three_level` fit.
#' @return A named list of every table of the fit.
#' @export
summary.multilpa_three_level <- function(object, ...) {
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  get_results.multilpa_three_level(object, "all")
}

#' @noRd
#' @return A `logLik` object: `df` the free parameters, `nobs` the clusters.
#' @export
logLik.multilpa_three_level <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_clusters, class = "logLik")
}

#' @noRd
#' @return The number of clusters, the independent units.
#' @export
nobs.multilpa_three_level <- function(object, ...) object$n_clusters
