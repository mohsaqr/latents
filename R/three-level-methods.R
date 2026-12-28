# Inference, prediction, simulation and plots of the three-level models of
# multilpa(cluster = ) (R/three-level.R).
#
# Standard errors come from the cluster scores, which are exact: by Fisher's
# identity the score of the observed data is the expected score of the complete
# data, so each block is a difference between a posterior count and its
# expectation under the parameters. The clusters are the independent units.

#' Profiles and classes with three levels
#'
#' @description
#' `multilpa()` and `multilca()` with `cluster` fit a model for rows nested in
#' groups that are themselves nested in clusters, such as moments within days
#' within students, or students within classrooms within schools. The model
#' has a class at every level: each row has a profile, each group a group
#' class and each cluster a cluster class.
#'
#' @section When to use it:
#' The two-level model of [multilpa()] describes groups by how often their
#' rows are in each profile. With a third level, the groups of one cluster are
#' not independent: clusters differ in which kinds of groups they hold. A
#' cluster class says how likely each group class is for the groups of a
#' cluster, in the same way as a group class says how likely each profile is
#' for the rows of a group.
#'
#' With `n_cluster_classes = 1` the clusters do not differ, and the model is
#' the two-level model of [multilpa()] with the groups as its units.
#'
#' @section How to ask for it:
#' Name the group column in `id` and the cluster column in `cluster`:
#'
#' ```
#' multilpa(student_esm, c("happy", "relaxed", "worried"), id = "day",
#'          cluster = "student", n_profiles = 2, n_group_classes = 2,
#'          n_cluster_classes = 2)
#' ```
#'
#' * `n_profiles`, `n_group_classes` (default `2`) and `n_cluster_classes`
#'   (default `2`) give the number of classes at the three levels.
#' * `categorical` names the indicators that are categories. [multilca()]
#'   treats every indicator as categorical.
#' * `variance_model = "equal"` gives each continuous indicator one variance
#'   for all profiles; the default, `"varying"`, gives each profile its own.
#' * `missing = "fiml"` uses every observed value of a row with missing
#'   indicators. Without it, missing indicators are refused.
#' * `n_starts`, `seed`, `max_iter`, `tol`, `min_variance`,
#'   `min_probability`, `search`, `n_screen` and `screen_iter` work as in
#'   [multilpa()].
#'
#' No other argument of [multilpa()] applies: covariates, weights, survey
#' designs, `family`, `constraints`, `random_membership` and
#' `estimator = "bayes"` are refused with `cluster`.
#'
#' @section Reading the result:
#' [get_results()] returns one table by name, or all of them with `"all"`:
#'
#' * `"profiles"`: the mean and variance of each continuous indicator in each
#'   profile, with the profile's share of the rows. `"responses"`: the
#'   probability of each category of each categorical indicator in each
#'   profile.
#' * `"profile_probabilities"`: for each group class, the probability that a
#'   row of such a group is in each profile.
#' * `"group_class_probabilities"`: for each cluster class, the probability
#'   that a group of such a cluster is in each group class.
#' * `"cluster_classes"`: the share of the clusters in each cluster class.
#' * `"clusters"` and `"groups"`: one row for each cluster and group, with
#'   its most likely class and the probabilities of all classes given the
#'   data. `"assignments"`: one row for each row of the data, with its most
#'   likely profile, the probability of that profile, and the classes of its
#'   group and cluster.
#' * `"fit"`: the log likelihood, the number of parameters, AIC, three BICs
#'   and one entropy for each level. `"starts"`: the log likelihood of every
#'   start.
#'
#' [parameter_inference()] gives every estimate with its standard error and
#' interval. `coef()`, `vcov()` and `confint()` return the same parameters by
#' name; `scale = "unconstrained"` in `coef()` and `vcov()` gives means, log
#' variances and logits against the last class or category.
#'
#' [compare_models()] sets several three-level fits of the same data side by
#' side. [label_profiles()] and [label_groups()] name the profiles and the
#' group classes in every table.
#'
#' @section Requirements:
#' `id` and `cluster` are two different columns without missing values. A
#' group is one value of `id` within one value of `cluster`, so the same `id`
#' value in two clusters names two groups.
#'
#' There must be at least as many clusters as cluster classes and as many
#' groups as group classes. More than one cluster class needs more than one
#' group class, since cluster classes differ only in the classes of their
#' groups, and a cluster with more than one group. More than one group class
#' needs more than one profile and a group with more than one row.
#'
#' @section Technical details:
#' ## The model
#'
#' For cluster `c` with groups `j` and rows `i`, with cluster class
#' probabilities `omega_m`, group class probabilities `tau_hm` given the
#' cluster class, profile probabilities `pi_kh` given the group class and the
#' density `f_k` of a row's indicators in profile `k`, the likelihood is
#'
#' ```
#' L_c = sum_m omega_m prod_j sum_h tau_hm prod_i sum_k pi_kh f_k(y_i)
#' ```
#'
#' The indicators are independent within a profile: a continuous indicator is
#' normal and a categorical one has a probability for each category. A
#' missing value contributes no factor. This is the nonparametric multilevel
#' latent class model of Vermunt (2003, 2008) with one more level. With `K`
#' profiles, `G` group classes and `H` cluster classes there are
#' `(H - 1) + H (G - 1) + G (K - 1)` class probabilities besides the means,
#' variances and response probabilities.
#'
#' ## Estimation
#'
#' Each start runs the EM algorithm, whose expectation step passes once up
#' and once down the levels, with SQUAREM acceleration. The best start is
#' finished with Newton steps on the exact scores, unless an estimate is on a
#' bound. `tol` is the tolerance for each observed indicator value, as in
#' [multilpa()].
#'
#' ## Fit statistics
#'
#' `bic_clusters` counts the clusters, `bic_groups` the groups and
#' `bic_individual` the rows. `nobs()` returns the number of clusters, the
#' independent units, so `stats::BIC()` is `bic_clusters`. Each entropy is
#' one minus the mean uncertainty of the classification at its level,
#' relative to its maximum.
#'
#' ## Standard errors
#'
#' Standard errors come from the observed information: central differences
#' of the exact score. `vcov_type = "robust"` in [parameter_inference()],
#' `vcov()` and `confint()` gives the sandwich covariance with clusters as
#' the independent units, and `"opg"` the outer product of the clusters'
#' scores. Intervals of probabilities are formed on the logit scale and
#' those of variances on the log scale. A fit that did not converge has no
#' standard errors.
#'
#' ## Methods and simulation
#'
#' `print()`, `summary()`, `plot()`, `coef()`, `vcov()`, `confint()`,
#' `logLik()`, `nobs()`, `predict()`, `simulate()`, `update()` and
#' `as.data.frame()` are supported. `predict()` returns the classification of
#' the fitted rows, or of `newdata` with the indicators, `id` and `cluster`
#' columns; `type = "posterior"` adds the probability of each profile.
#' `simulate()` draws new classes and indicators for the fitted clusters, or
#' for `n` clusters sampled from them with their numbers of groups and rows.
#' The classes are in `true_class`, `true_group_class` and
#' `true_cluster_class`, and `nsim` draws are stacked under `sim`.
#'
#' Likelihood-ratio tests between three-level models, class enumeration,
#' three-step analysis and the diagnostics of the two-level model are not
#' available for this model.
#'
#' @return
#' The fitting functions return a list with the estimates (`means`,
#' `variances`, `response_probabilities`, `profile_probabilities`,
#' `group_class_probabilities`, `cluster_probabilities`), the log likelihood
#' and the fit statistics, and the probabilities of the classes for every
#' row, group and cluster (`subject_posteriors`, `group_posteriors`,
#' `cluster_posteriors`). The tables above are read with [get_results()].
#' @references
#' Vermunt, J. K. (2003). Multilevel latent class models. Sociological
#' Methodology, 33(1), 213-239.
#'
#' Vermunt, J. K. (2008). Latent class and finite mixture models for
#' multilevel data sets. Statistical Methods in Medical Research, 17(1),
#' 33-51.
#'
#' Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods
#' for accelerating the convergence of any EM algorithm. Scandinavian Journal
#' of Statistics, 35(2), 335-353.
#' @seealso
#' [multilpa()] and [multilca()] for two levels; multilevel-random for groups
#' that differ by a continuous random effect in place of classes.
#' @examples
#' \donttest{
#' # Moments within days within students: two moods of a moment, two kinds of
#' # day that differ in how often each mood occurs, and two kinds of student
#' # that differ in how often they have each kind of day.
#' fit <- multilpa(student_esm, c("happy", "relaxed", "worried"), id = "day",
#'                 cluster = "student", n_profiles = 2, n_group_classes = 2,
#'                 n_cluster_classes = 2, variance_model = "equal",
#'                 n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "profile_probabilities")
#' get_results(fit, "group_class_probabilities")
#' head(get_results(fit, "clusters"))
#' parameter_inference(fit)
#' }
#' @name three-level
#' @aliases multilpa_three_level
NULL

utils::globalVariables(c("indicator", "value", "profile"))

#' The parameter blocks EM updates in a three-level model
#' @return A character vector of block names.
#' @noRd
.three_level_blocks <- function() {
  c("means", "variances", "response_probabilities", "profile_probabilities",
    "group_class_probabilities", "cluster_probabilities")
}

#' SQUAREM coordinates of the three-level model
#'
#' As `.multilpa_accelerator()`: the Gaussian blocks in reference
#' standard-deviation units, the probabilities as they are.
#' @param x Continuous indicators.
#' @param parameters A parameter list defining the block shapes.
#' @return The flatten, restore and valid functions for the EM kernel.
#' @noRd
.three_level_accelerator <- function(x, parameters) {
  blocks <- .three_level_blocks()
  size <- length(.multilpa_flatten_parameters(parameters, blocks))
  units <- if (ncol(x) == 0L) rep(1, size) else {
    chart <- .multilpa_restore_parameters(parameters, rep(1, size), blocks)
    .multilpa_flatten_parameters(
      .latents_scale_chart(chart, .latents_reference_scales(x, NULL, parameters$variances)),
      blocks)
  }
  simplex <- function(rows) {
    all(is.finite(rows)) && all(rows > 0) && all(abs(rowSums(rows) - 1) <= 1e-8)
  }
  list(flatten = function(point) .multilpa_flatten_parameters(point, blocks) / units,
       restore = function(point, values) {
         .multilpa_restore_parameters(point, values * units, blocks)
       },
       valid = function(parameters) {
         .multilpa_valid_parameters(parameters) &&
           simplex(parameters$group_class_probabilities) &&
           simplex(matrix(parameters$cluster_probabilities, 1L))
       })
}

#' Pack the free parameters of a three-level fit
#'
#' Means as they are, log variances, and multinomial logits against the last
#' category or class: of the response probabilities and of the class
#' probabilities of every level. The names are those of `coef.multilpa()`:
#' level, parameter, the class the value belongs to, and what it is
#' conditional on.
#'
#' @param parameters A list with `means`, `variances`,
#'   `response_probabilities`, `profile_probabilities`,
#'   `group_class_probabilities` and `cluster_probabilities`.
#' @param x The fit, for the indicators' names and the variance model.
#' @return A named numeric vector.
#' @noRd
.three_level_pack <- function(parameters, x) {
  spec <- x$spec
  names <- .three_level_names(spec)
  continuous <- x$continuous
  dotted <- function(...) paste(..., sep = ".")
  means <- stats::setNames(
    as.vector(t(parameters$means)),
    if (length(continuous) == 0L) character() else
      dotted("measurement.mean", rep(names$profiles, each = length(continuous)), continuous))
  variances <- if (length(continuous) == 0L) numeric() else
    if (identical(spec$variance_model, "equal")) {
      stats::setNames(log(parameters$variances[1L, ]),
                      dotted("measurement.log_variance.shared", continuous))
    } else {
      stats::setNames(as.vector(t(log(parameters$variances))),
                      dotted("measurement.log_variance",
                             rep(names$profiles, each = length(continuous)), continuous))
    }
  # The logits of each row of a table of probabilities against its last column.
  logits <- function(rows, labels) {
    last <- ncol(rows)
    if (last < 2L) return(numeric())
    values <- log(rows[, -last, drop = FALSE]) - log(rows[, last])
    stats::setNames(as.vector(t(values)), labels)
  }
  free <- function(labels) labels[-length(labels)]
  responses <- unlist(lapply(seq_along(x$categorical), function(item) {
    indicator <- x$categorical[[item]]
    categories <- free(x$categorical_levels[[indicator]])
    logits(parameters$response_probabilities[[item]],
           dotted("measurement.response_logit",
                  rep(names$profiles, each = length(categories)),
                  paste(indicator, categories, sep = ":")))
  }))
  c(means, variances, responses,
    logits(parameters$profile_probabilities,
           dotted("profile.logit", free(names$profiles),
                  rep(names$groups, each = spec$n_profiles - 1L))),
    logits(parameters$group_class_probabilities,
           dotted("group.logit", free(names$groups),
                  rep(names$clusters, each = spec$n_group_classes - 1L))),
    logits(matrix(parameters$cluster_probabilities, 1L),
           dotted("cluster.logit", free(names$clusters))))
}

#' Unpack the free parameters of a three-level fit
#' @param theta From `.three_level_pack()`.
#' @param x The fit.
#' @return The parameter list.
#' @noRd
.three_level_unpack <- function(theta, x) {
  spec <- x$spec
  n_continuous <- length(x$continuous)
  position <- 0L
  take <- function(size) {
    values <- theta[position + seq_len(size)]
    position <<- position + size
    unname(values)
  }
  # Rows of probabilities from their logits against the last column.
  softmax <- function(n_rows, n_classes) {
    if (n_classes < 2L) return(matrix(1, n_rows, 1L))
    scores <- cbind(matrix(take(n_rows * (n_classes - 1L)), n_rows, n_classes - 1L,
                           byrow = TRUE), 0)
    weights <- exp(scores - .multilpa_row_max(scores))
    weights / rowSums(weights)
  }
  means <- matrix(take(spec$n_profiles * n_continuous), spec$n_profiles, n_continuous,
                  byrow = TRUE)
  variances <- if (identical(spec$variance_model, "equal")) {
    matrix(exp(take(n_continuous)), spec$n_profiles, n_continuous, byrow = TRUE)
  } else {
    matrix(exp(take(spec$n_profiles * n_continuous)), spec$n_profiles, n_continuous,
           byrow = TRUE)
  }
  responses <- if (length(x$categorical) == 0L) NULL else {
    lapply(spec$n_categories, function(size) softmax(spec$n_profiles, size))
  }
  parameters <- list(
    means = means, variances = variances,
    profile_probabilities = softmax(spec$n_group_classes, spec$n_profiles),
    group_class_probabilities = softmax(spec$n_cluster_classes, spec$n_group_classes),
    cluster_probabilities = as.vector(softmax(1L, spec$n_cluster_classes)))
  stopifnot("the free vector must match the model's size" = position == length(theta))
  if (!is.null(responses)) parameters$response_probabilities <- responses
  parameters
}

#' The estimated parameters of a three-level fit, without names
#' @param x The fit.
#' @return The parameter list the engine works with.
#' @noRd
.three_level_parameters <- function(x) {
  parameters <- list(
    means = unname(x$means), variances = unname(x$variances),
    profile_probabilities = unname(x$profile_probabilities),
    group_class_probabilities = unname(x$group_class_probabilities),
    cluster_probabilities = unname(x$cluster_probabilities))
  if (length(x$categorical) > 0L) {
    parameters$response_probabilities <- lapply(unname(x$response_probabilities), unname)
  }
  parameters
}

#' Natural parameters and their Jacobian with respect to the free ones
#' @param theta From `.three_level_pack()`.
#' @param x The fit.
#' @return A list with `estimate` (named natural vector), `jacobian` (natural by
#'   free) and `labels` (a data frame of `level`, `outcome`, `term` and
#'   `parameter`, one row per natural parameter).
#' @noRd
.three_level_natural <- function(theta, x) {
  spec <- x$spec
  parameters <- .three_level_unpack(theta, x)
  names <- .three_level_names(spec)
  continuous <- x$continuous
  shared <- identical(spec$variance_model, "equal")
  label <- function(level, outcome, term, parameter) {
    data.frame(level = level, outcome = outcome, term = term, parameter = parameter,
               stringsAsFactors = FALSE)
  }
  # Each piece: its natural values, their labels and the Jacobian block.
  pieces <- list()
  add <- function(values, labels, block) {
    pieces[[length(pieces) + 1L]] <<- list(values = values, labels = labels, block = block)
  }
  if (length(continuous) > 0L) {
    add(as.vector(t(parameters$means)),
        label("measurement", rep(names$profiles, each = length(continuous)),
              rep(continuous, spec$n_profiles), "mean"),
        diag(spec$n_profiles * length(continuous)))
    values <- if (shared) parameters$variances[1L, ] else as.vector(t(parameters$variances))
    add(values,
        label("measurement",
              if (shared) rep("shared", length(continuous)) else
                rep(names$profiles, each = length(continuous)),
              rep(continuous, if (shared) 1L else spec$n_profiles), "variance"),
        diag(values, length(values)))
  }
  simplex <- function(rows) {
    .three_level_block_diagonal(lapply(seq_len(nrow(rows)), function(row) {
      .inference_simplex_jacobian(rows[row, ], "last")
    }))
  }
  invisible(lapply(seq_along(x$categorical), function(item) {
    block <- parameters$response_probabilities[[item]]
    indicator <- x$categorical[[item]]
    categories <- x$categorical_levels[[indicator]]
    add(as.vector(t(block)),
        label("measurement", rep(names$profiles, each = ncol(block)),
              paste(indicator, rep(categories, spec$n_profiles), sep = ":"), "response"),
        simplex(block))
  }))
  add(as.vector(t(parameters$profile_probabilities)),
      label("profile", rep(names$profiles, spec$n_group_classes),
            rep(names$groups, each = spec$n_profiles), "probability"),
      simplex(parameters$profile_probabilities))
  add(as.vector(t(parameters$group_class_probabilities)),
      label("group", rep(names$groups, spec$n_cluster_classes),
            rep(names$clusters, each = spec$n_group_classes), "probability"),
      simplex(parameters$group_class_probabilities))
  add(parameters$cluster_probabilities,
      label("cluster", names$clusters, NA_character_, "probability"),
      simplex(matrix(parameters$cluster_probabilities, 1L)))
  labels <- do.call(rbind, lapply(pieces, `[[`, "labels"))
  jacobian <- .three_level_block_diagonal(lapply(pieces, `[[`, "block"))
  # Named as coef.multilpa() names them: level, parameter, outcome and term.
  estimate <- stats::setNames(
    unlist(lapply(pieces, `[[`, "values")),
    ifelse(is.na(labels$term),
           paste(labels$level, labels$parameter, labels$outcome, sep = "."),
           paste(labels$level, labels$parameter, labels$outcome, labels$term, sep = ".")))
  stopifnot("one Jacobian column per free parameter" = ncol(jacobian) == length(theta))
  dimnames(jacobian) <- list(names(estimate), names(theta))
  list(estimate = estimate, jacobian = jacobian, labels = labels)
}

#' A block-diagonal matrix from its blocks
#' @param blocks A list of matrices; a block may have no columns.
#' @return One matrix.
#' @noRd
.three_level_block_diagonal <- function(blocks) {
  rows <- vapply(blocks, nrow, integer(1))
  columns <- vapply(blocks, ncol, integer(1))
  result <- matrix(0, sum(rows), sum(columns))
  row_start <- cumsum(c(0L, rows))
  column_start <- cumsum(c(0L, columns))
  filled <- Reduce(function(matrix, index) {
    if (rows[[index]] > 0L && columns[[index]] > 0L) {
      matrix[row_start[[index]] + seq_len(rows[[index]]),
             column_start[[index]] + seq_len(columns[[index]])] <- blocks[[index]]
    }
    matrix
  }, seq_along(blocks), result)
  filled
}

#' Scores of the clusters at a free parameter vector
#'
#' @param theta From `.three_level_pack()`.
#' @param x The fit; its indicators and levels are the data.
#' @return A clusters-by-parameters matrix: the gradient of each cluster's log
#'   likelihood, columns in the order of `theta`.
#' @noRd
.three_level_scores <- function(theta, x) {
  spec <- x$spec
  levels <- x$levels
  parameters <- .three_level_unpack(theta, x)
  data <- x$indicator_data
  codes <- x$categorical_data
  expectation <- .three_level_expectation(data, codes, levels, parameters)
  posterior <- expectation$subject_posteriors
  profiles <- seq_len(spec$n_profiles)
  empty <- function(n) matrix(numeric(0), n, 0L)
  bind <- function(blocks, n) if (length(blocks) == 0L) empty(n) else do.call(cbind, blocks)
  gaussian <- if (ncol(data) == 0L) empty(nrow(data)) else {
    parts <- lapply(profiles, function(k) {
      residual <- sweep(data, 2L, parameters$means[k, ], "-")
      observed <- !is.na(residual)
      residual[!observed] <- 0
      scaled <- sweep(residual, 2L, parameters$variances[k, ], "/")
      list(mean = posterior[, k] * scaled,
           variance = posterior[, k] * 0.5 * (residual * scaled - observed))
    })
    variance <- lapply(parts, `[[`, "variance")
    cbind(bind(lapply(parts, `[[`, "mean"), nrow(data)),
          if (identical(spec$variance_model, "equal")) Reduce(`+`, variance) else
            bind(variance, nrow(data)))
  }
  responses <- bind(lapply(seq_along(x$categorical), function(item) {
    block <- parameters$response_probabilities[[item]]
    value <- codes[, item]
    free <- seq_len(ncol(block) - 1L)
    bind(lapply(profiles, function(k) {
      matrix(vapply(free, function(category) {
        ifelse(is.na(value), 0, posterior[, k] * ((value == category) - block[k, category]))
      }, numeric(nrow(codes))), nrow(codes))
    }), nrow(codes))
  }), nrow(data))
  # A class's score: its posterior count less the count its probability
  # expects of the units it could have held.
  # (the last class of each level is the reference of its logits).
  profile_logits <- bind(lapply(seq_len(spec$n_group_classes), function(h) {
    held <- expectation$group_posteriors[levels$group_index, h]
    expectation$joint[[h]][, -spec$n_profiles, drop = FALSE] -
      outer(held, parameters$profile_probabilities[h, -spec$n_profiles])
  }), nrow(data))
  group_logits <- bind(lapply(seq_len(spec$n_cluster_classes), function(m) {
    held <- expectation$cluster_posteriors[levels$cluster_of_group, m]
    expectation$group_joint[[m]][, -spec$n_group_classes, drop = FALSE] -
      outer(held, parameters$group_class_probabilities[m, -spec$n_group_classes])
  }), levels$n_groups)
  cluster_logits <- if (spec$n_cluster_classes == 1L) empty(levels$n_clusters) else
    sweep(expectation$cluster_posteriors[, -spec$n_cluster_classes, drop = FALSE], 2L,
          parameters$cluster_probabilities[-spec$n_cluster_classes], "-")
  by_cluster <- function(values, index) {
    if (ncol(values) == 0L) return(empty(levels$n_clusters))
    unname(rowsum(values, index, reorder = TRUE))
  }
  scores <- cbind(by_cluster(cbind(gaussian, responses, profile_logits),
                             levels$cluster_index),
                  by_cluster(group_logits, levels$cluster_of_group), cluster_logits)
  stopifnot("one score column per free parameter" = ncol(scores) == length(theta))
  colnames(scores) <- names(theta)
  scores
}

#' Estimation-scale covariance of a three-level fit, or a classed refusal
#'
#' @param x A `multilpa_three_level` fit.
#' @param vcov_type `"observed"` (inverse observed information), `"robust"`
#'   (the cluster-score sandwich with the factor `C / (C - 1)`) or `"opg"`
#'   (inverse outer product of the cluster scores).
#' @param step Finite-difference step for the information, as a fraction of
#'   each parameter's standard-error scale.
#' @return A list with `theta`, `vcov`, `information`, `gradient`,
#'   `cluster_scores`, `scaled_score`, `condition_ratio` and `vcov_type`.
#' @noRd
.three_level_inference <- function(x, vcov_type = c("observed", "robust", "opg"),
                                   step = 1e-4) {
  vcov_type <- .latents_match_formal(vcov_type)
  .latents_require("`step` must be a single finite positive number" =
                     is.numeric(step) && length(step) == 1L && is.finite(step) && step > 0)
  if (!isTRUE(x$converged)) {
    stop(errorCondition("Inference requires a converged fit.",
                        class = "latents_no_converge", call = NULL))
  }
  parameters <- .three_level_parameters(x)
  probabilities <- unlist(parameters[c("response_probabilities", "profile_probabilities",
                                       "group_class_probabilities",
                                       "cluster_probabilities")], use.names = FALSE)
  if (isTRUE(x$boundary) || any(probabilities <= 1e-8)) {
    stop(errorCondition(paste(
      "A variance sits at `min_variance` or a probability is estimated at zero;",
      "the parameter is on the edge of its space and Wald inference does not apply."),
      class = "latents_boundary_fit", call = NULL))
  }
  theta <- .three_level_pack(parameters, x)
  scores <- .three_level_scores(theta, x)
  # A standard-error scale for the steps: that of the outer product of the
  # scores, which needs no differencing.
  scale <- 1 / sqrt(colSums(scores^2))
  information <- .inference_score_information(
    function(point) colSums(.three_level_scores(point, x)), theta, step,
    scheme = "five_point", h_rule = "scaled", scale = scale)
  parameter_scale <- 1 / sqrt(pmax(abs(diag(information)), .Machine$double.xmin))
  conditioned <- information * tcrossprod(parameter_scale)
  inverse <- .inference_invert(conditioned, "ratio_le_eps") * tcrossprod(parameter_scale)
  eigenvalues <- eigen(conditioned, symmetric = TRUE, only.values = TRUE)$values
  dimnames(inverse) <- dimnames(information)
  gradient <- colSums(scores)
  scaled_score <- sqrt(max(0, drop(crossprod(gradient, inverse %*% gradient))))
  if (scaled_score > 1e-2) {
    warning(warningCondition(sprintf(paste(
      "The score at the estimate is not near zero (scaled %.3g); the fit may",
      "not be at a maximum. Refit with a smaller `tol`."), scaled_score),
      class = "latents_unconverged", call = NULL))
  }
  if (vcov_type != "observed") {
    .multilpa_require_clusters(nrow(scores), ncol(scores),
                               "A robust or OPG covariance of a three-level model",
                               unit = "clusters")
    .inference_require_rank(sweep(scores, 2L, parameter_scale, "*"), paste(
      "The %d cluster scores span %d of %d dimensions, too few to form a",
      "%s covariance."), formatted = TRUE, extra = list(vcov_type))
  }
  meat <- crossprod(scores)
  covariance <- switch(vcov_type,
    observed = inverse,
    robust = .inference_sandwich(inverse, meat, nrow(scores)),
    opg = chol2inv(chol(meat * tcrossprod(parameter_scale))) * tcrossprod(parameter_scale))
  dimnames(covariance) <- dimnames(information)
  list(theta = theta, vcov = covariance, information = information, gradient = gradient,
       cluster_scores = scores, scaled_score = scaled_score,
       condition_ratio = min(eigenvalues) / max(eigenvalues), vcov_type = vcov_type)
}

#' The parameter table of a three-level fit
#' @param x The fit.
#' @param inference From `.three_level_inference()`.
#' @param level Confidence level.
#' @param adjust p-value adjustment across the tested rows (the means).
#' @return A data frame, one row per natural parameter.
#' @noRd
.three_level_parameter_table <- function(x, inference, level = 0.95, adjust = "none") {
  natural <- .three_level_natural(inference$theta, x)
  table <- natural$labels
  table$estimate <- unname(natural$estimate)
  table$standard_error <- unname(.inference_delta_se(natural$jacobian, inference$vcov,
                                                     "quadratic"))
  tested <- table$parameter == "mean"
  table$statistic <- ifelse(tested, table$estimate / table$standard_error, NA_real_)
  table$p_value <- 2 * stats::pnorm(-abs(table$statistic))
  table$p_adjusted <- stats::p.adjust(table$p_value, method = adjust)
  kind <- ifelse(table$parameter %in% c("probability", "response"), "probability",
                 ifelse(table$parameter == "variance", "positive", "real"))
  bounds <- .multilpa_wald_bounds(table$estimate, table$standard_error, kind,
                                  .inference_critical(level, "one_minus"))
  table$conf_low <- bounds$low
  table$conf_high <- bounds$high
  rownames(table) <- NULL
  table
}

#' @noRd
#' @param object A `multilpa_three_level` fit.
#' @param scale `"natural"` (means, variances, probabilities) or
#'   `"unconstrained"` (means, log variances, logits). The names of `coef()`
#'   and the rows of `vcov()` agree on either scale.
#' @return A named numeric vector.
#' @export
coef.multilpa_three_level <- function(object, scale = c("natural", "unconstrained"), ...) {
  scale <- .latents_match_formal(scale)
  theta <- .three_level_pack(.three_level_parameters(object), object)
  if (identical(scale, "unconstrained")) return(theta)
  .three_level_natural(theta, object)$estimate
}

#' @noRd
#' @param vcov_type `"observed"` (the default), `"robust"` (clusters as the
#'   independent units) or `"opg"`.
#' @return A covariance matrix named as `coef()` on the same scale.
#' @export
vcov.multilpa_three_level <- function(object, scale = c("natural", "unconstrained"),
                                      vcov_type = c("observed", "robust", "opg"), ...) {
  .multilpa_reject_extra_arguments(list(...), "vcov()",
                                   "Choose the covariance with `vcov_type =`.")
  scale <- .latents_match_arg(scale, c("natural", "unconstrained"), "scale")
  inference <- .three_level_inference(
    object, .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type"))
  if (identical(scale, "unconstrained")) return(inference$vcov)
  .inference_delta_covariance(.three_level_natural(inference$theta, object)$jacobian,
                              inference$vcov)
}

#' @noRd
#' @param parm Natural parameter names or positions; all by default.
#' @return A matrix with one row a parameter and the two bounds as columns.
#' @export
confint.multilpa_three_level <- function(object, parm, level = 0.95,
                                         vcov_type = c("observed", "robust", "opg"), ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()",
                                   "Choose the covariance with `vcov_type =`.")
  .mixture_require_level(level)
  table <- .three_level_parameter_table(object, .three_level_inference(
    object, .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")),
    level)
  bounds <- cbind(table$conf_low, table$conf_high)
  percent <- paste(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                          trim = TRUE, scientific = FALSE, digits = 3), "%")
  dimnames(bounds) <- list(names(coef(object)), percent)
  if (!missing(parm)) {
    bounds <- bounds[.mixture_confint_rows(parm, rownames(bounds)), , drop = FALSE]
  }
  bounds
}

#' @noRd
#' @return A data frame with one row a natural parameter: its estimate,
#'   standard error, interval and, for a mean, its statistic and p-value.
#' @export
parameter_inference.multilpa_three_level <- function(
    x, level = 0.95, step = 1e-4, vcov_type = c("observed", "robust", "opg"),
    adjust = .multilpa_p_adjust_methods, ...) {
  .multilpa_reject_extra_arguments(
    list(...), "parameter_inference()",
    "A three-level model takes `level`, `step`, `vcov_type` and `adjust`.")
  .mixture_require_level(level)
  vcov_type <- .latents_match_formal(vcov_type)
  adjust <- .latents_match_formal(adjust)
  inference <- .three_level_inference(x, vcov_type, step)
  table <- .three_level_parameter_table(x, inference, level, adjust)
  jacobian <- .three_level_natural(inference$theta, x)$jacobian
  structure(table,
            covariance = .inference_delta_covariance(jacobian, inference$vcov),
            covariance_unconstrained = inference$vcov,
            hessian = -inference$information, gradient = inference$gradient,
            scaled_score = inference$scaled_score,
            condition_ratio = inference$condition_ratio, level = level, step = step,
            method = "wald", vcov_type = vcov_type, adjust = adjust,
            cluster_scores = if (vcov_type == "observed") NULL else
              inference$cluster_scores)
}

#' Compare three-level fits of the same data
#'
#' Called by `compare_models()` when every fit is a three-level model.
#' @param fits A list of `multilpa_three_level` fits.
#' @param labels Their names.
#' @param test The `test` of `compare_models()`; only `"none"` applies.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.three_level_compare <- function(fits, labels, test) {
  if (length(fits) < 2L) {
    stop(errorCondition("`compare_models()` needs two or more fits.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (anyDuplicated(labels)) {
    stop(errorCondition("Every model needs a distinct name.",
                        class = "latents_bad_argument", call = NULL))
  }
  if (!identical(test, "none")) {
    stop(errorCondition(paste(
      "Three-level models that differ in a number of classes are not compared by",
      "a likelihood-ratio test: the smaller model is on the edge of the larger",
      "one, where the statistic is not chi-square. Compare their criteria",
      "(`test = \"none\"`)."), class = "latents_unsupported_inference", call = NULL))
  }
  signature <- function(fit) {
    list(fit$indicator_data, fit$categorical_data, fit$levels$group_index,
         fit$levels$cluster_index)
  }
  reference <- signature(fits[[1L]])
  same <- vapply(fits, function(fit) {
    isTRUE(all.equal(signature(fit), reference, tolerance = 0))
  }, logical(1))
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "%s %s fitted to different data from %s: models are compared only on the",
      "same observations, groups and clusters."),
      paste(labels[!same], collapse = ", "), if (sum(!same) > 1L) "are" else "is",
      labels[1L]), class = "latents_incomparable_models", call = NULL))
  }
  table <- do.call(rbind, lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    data.frame(model = labels[[i]], n_profiles = fit$n_profiles,
               n_group_classes = fit$n_group_classes,
               n_cluster_classes = fit$n_cluster_classes,
               n_parameters = fit$n_parameters, log_likelihood = fit$log_likelihood,
               aic = fit$aic, bic = fit$bic_clusters, bic_groups = fit$bic_groups,
               bic_individual = fit$bic_individual,
               entropy_profiles = fit$entropy[["profiles"]],
               entropy_groups = fit$entropy[["groups"]],
               entropy_clusters = fit$entropy[["clusters"]],
               converged = isTRUE(fit$converged), stringsAsFactors = FALSE)
  }))
  table$delta_bic <- table$bic - min(table$bic)
  relative <- exp(-table$delta_bic / 2)
  table$bic_weight <- relative / sum(relative)
  column <- .latents_column
  table <- .latents_table(
    table, title = "Model comparison, three levels",
    display = list(
      column("Model", "model", "text"), column("Profiles", "n_profiles", "integer"),
      column("Group classes", "n_group_classes", "integer"),
      column("Cluster classes", "n_cluster_classes", "integer"),
      column("k", "n_parameters", "integer"), column("LogLik", "log_likelihood"),
      column("AIC", "aic"), column("BIC (clusters)", "bic"),
      column(if (isTRUE(l10n_info()$`UTF-8`)) "\u0394BIC" else "dBIC", "delta_bic"),
      column("Weight", "bic_weight", "share")))
  attr(table, "models") <- stats::setNames(fits, labels)
  class(table) <- c("latents_comparison", class(table))
  table
}

#' Draw one class per row of a matrix of probabilities
#' @param probabilities A units-by-classes matrix whose rows sum to one.
#' @return An integer class per unit.
#' @noRd
.three_level_draw_classes <- function(probabilities) {
  if (ncol(probabilities) == 1L) return(rep(1L, nrow(probabilities)))
  cumulative <- t(apply(probabilities, 1L, cumsum))
  bounds <- matrix(cumulative[, -ncol(probabilities)], nrow(probabilities))
  1L + as.integer(rowSums(stats::runif(nrow(probabilities)) > bounds))
}

#' Draw one data set from a three-level fit
#'
#' The clusters keep their numbers of groups and the groups their sizes; with
#' `n`, that many clusters are drawn from the fitted ones with replacement.
#' @param object The fit.
#' @param n `NULL`, or the number of clusters.
#' @return A data frame of the cluster, the group, the indicators and the
#'   three true classes.
#' @noRd
.three_level_draw <- function(object, n) {
  levels <- object$levels
  parameters <- .three_level_parameters(object)
  drawn <- if (is.null(n)) seq_len(levels$n_clusters) else
    sample.int(levels$n_clusters, n, replace = TRUE)
  groups_of <- split(seq_len(levels$n_groups), levels$cluster_of_group)
  groups <- unlist(groups_of[drawn], use.names = FALSE)
  cluster_position <- rep(seq_along(drawn), lengths(groups_of[drawn]))
  cluster_class <- .three_level_draw_classes(
    matrix(parameters$cluster_probabilities, length(drawn),
           length(parameters$cluster_probabilities), byrow = TRUE))
  group_class <- .three_level_draw_classes(
    parameters$group_class_probabilities[cluster_class[cluster_position], , drop = FALSE])
  sizes <- levels$group_sizes[groups]
  group_position <- rep(seq_along(groups), sizes)
  profile <- .three_level_draw_classes(
    parameters$profile_probabilities[group_class[group_position], , drop = FALSE])
  n_rows <- length(profile)
  continuous <- lapply(stats::setNames(seq_along(object$continuous), object$continuous),
                       function(column) {
    stats::rnorm(n_rows, parameters$means[profile, column],
                 sqrt(parameters$variances[profile, column]))
  })
  categorical <- lapply(stats::setNames(seq_along(object$categorical), object$categorical),
                        function(item) {
    code <- .three_level_draw_classes(
      parameters$response_probabilities[[item]][profile, , drop = FALSE])
    utils::type.convert(object$categorical_levels[[object$categorical[[item]]]][code],
                        as.is = TRUE)
  })
  cluster_values <- if (is.null(n)) levels$cluster_values[drawn] else seq_along(drawn)
  frame <- stats::setNames(
    data.frame(cluster_values[cluster_position[group_position]],
               levels$group_values[groups][group_position], stringsAsFactors = FALSE),
    c(object$cluster, object$id))
  frame <- cbind(frame, as.data.frame(c(continuous, categorical),
                                      stringsAsFactors = FALSE)[object$vars])
  frame$true_class <- profile
  frame$true_group_class <- group_class[group_position]
  frame$true_cluster_class <- cluster_class[cluster_position[group_position]]
  frame
}

#' @noRd
#' @param nsim Number of datasets, stacked under `sim`.
#' @param seed `NULL`, or a seed for the draws.
#' @param n `NULL` for the fitted clusters, or the number of clusters to
#'   sample from them, with their numbers of groups and rows.
#' @return A data frame: `sim`, the cluster and group columns, the indicators
#'   and the drawn classes at the three levels.
#' @export
simulate.multilpa_three_level <- function(object, nsim = 1, seed = NULL, n = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "simulate()",
                                 "It takes `nsim`, `seed` and `n`.")
  .latents_require(
    "`nsim` must be a single positive whole number" = .mixture_is_count(nsim),
    "`n` must be NULL or a single positive whole number" =
      is.null(n) || .mixture_is_count(n))
  .multilpa_check_seed(seed)
  if (is.null(seed)) {
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1L)
    state <- get(".Random.seed", envir = globalenv())
  } else {
    state <- structure(seed, kind = as.list(RNGkind()))
  }
  .latents_local_seed(seed)
  result <- do.call(rbind, lapply(seq_len(nsim), function(sim) {
    drawn <- .three_level_draw(object, n)
    cbind(data.frame(sim = rep(sim, nrow(drawn))), drawn)
  }))
  row.names(result) <- NULL
  attr(result, "seed") <- state
  result
}

#' The indicators and levels of new data for a three-level fit
#' @param object The fit.
#' @param newdata A data frame with the fit's indicators, group and cluster
#'   columns.
#' @return A list with `x`, `codes` and `levels`.
#' @noRd
.three_level_new_rows <- function(object, newdata) {
  .latents_check_data_frame(newdata, quote(newdata))
  needed <- c(object$vars, object$id, object$cluster)
  absent <- setdiff(needed, names(newdata))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`newdata` lacks %s.%s", .latents_name_list(absent),
                                .latents_did_you_mean(absent, names(newdata))),
                        class = "latents_bad_data", call = NULL))
  }
  x <- matrix(as.numeric(as.matrix(newdata[, object$continuous, drop = FALSE])),
              nrow(newdata), length(object$continuous),
              dimnames = list(NULL, object$continuous))
  codes <- if (length(object$categorical) == 0L) NULL else {
    matrix(vapply(object$categorical, function(indicator) {
      known <- object$categorical_levels[[indicator]]
      value <- as.character(newdata[[indicator]])
      code <- match(value, known)
      unknown <- unique(value[!is.na(value) & is.na(code)])
      if (length(unknown) > 0L) {
        stop(errorCondition(sprintf(
          "`newdata` has %s of `%s` that the fit did not see: %s.",
          if (length(unknown) == 1L) "a category" else "categories", indicator,
          paste(unknown, collapse = ", ")), class = "latents_bad_data", call = NULL))
      }
      code
    }, integer(nrow(newdata))), nrow(newdata),
    dimnames = list(NULL, object$categorical))
  }
  if (identical(object$missing, "error") && (anyNA(x) || anyNA(codes))) {
    stop(errorCondition(paste(
      "`newdata` has missing indicator values, and the fit was made without them",
      "(`missing = \"fiml\"` takes them)."), class = "latents_bad_data",
      call = NULL))
  }
  list(x = x, codes = codes, levels = .three_level_levels(newdata, object$id,
                                                          object$cluster))
}

#' @noRd
#' @param newdata `NULL` for the fitted rows, or a data frame with the fit's
#'   indicators, group and cluster columns.
#' @param type `"class"` for the most likely classes, `"posterior"` to add the
#'   profile probabilities of every row.
#' @return A data frame with one row for each row of the data.
#' @export
predict.multilpa_three_level <- function(object, newdata = NULL,
                                         type = c("class", "posterior"), ...) {
  type <- .latents_match_arg(type, c("class", "posterior"), "type")
  .latents_warn_unused_arguments(list(...), "predict()",
                                 "It takes `newdata` and `type`.")
  scored <- object
  if (!is.null(newdata)) {
    rows <- .three_level_new_rows(object, newdata)
    expectation <- .three_level_expectation(rows$x, rows$codes, rows$levels,
                                            .three_level_parameters(object))
    names <- .three_level_names(object$spec)
    scored$levels <- rows$levels
    scored$group_ids <- rows$levels$group_ids
    scored$cluster_ids <- rows$levels$cluster_ids
    scored$subject_posteriors <- matrix(expectation$subject_posteriors, nrow(newdata),
                                        dimnames = list(NULL, names$profiles))
    scored$group_posteriors <- matrix(expectation$group_posteriors, rows$levels$n_groups,
                                      dimnames = list(NULL, names$groups))
    scored$cluster_posteriors <- matrix(expectation$cluster_posteriors,
                                        rows$levels$n_clusters,
                                        dimnames = list(NULL, names$clusters))
  }
  table <- .three_level_table(scored, "assignments")
  if (identical(type, "posterior")) {
    table <- cbind(table, stats::setNames(
      as.data.frame(unname(scored$subject_posteriors)),
      paste0("probability_", colnames(scored$subject_posteriors))))
  }
  .latents_relabel(table, object, "assignments")
}

#' @noRd
#' @param main,subtitle Title and subtitle; `NULL` for the defaults.
#' @return A `ggplot` object.
#' @export
plot.multilpa_three_level <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  continuous <- length(x$continuous) > 0L
  frame <- .latents_relabel(.three_level_table(x, if (continuous) "profiles" else
    "responses"), x)
  frame$profile <- factor(frame$profile, levels = unique(frame$profile))
  if (continuous) {
    frame$indicator <- factor(frame$indicator, levels = x$continuous)
    frame$value <- frame$mean
  } else {
    # The last category of every indicator, the one a binary item is read by.
    last <- vapply(x$categorical_levels[x$categorical], function(categories) {
      categories[[length(categories)]]
    }, character(1))
    frame <- frame[frame$category == last[frame$indicator], , drop = FALSE]
    frame$indicator <- factor(paste(frame$indicator, frame$category, sep = " = "),
                              levels = paste(x$categorical, last, sep = " = "))
    frame$value <- frame$probability
  }
  series <- levels(frame$profile)
  colours <- stats::setNames(.latents_colours(
    x, "profiles", rep_len(.gg_okabe_ito, length(series))), series)
  shapes <- stats::setNames(rep_len(.gg_shapes, length(series)), series)
  ggplot2::ggplot(frame, ggplot2::aes(x = indicator, y = value, colour = profile,
                                      fill = profile, shape = profile,
                                      group = profile)) +
    ggplot2::geom_line(linewidth = 0.6, alpha = 0.7) +
    ggplot2::geom_point(size = 3, colour = "grey20") +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::scale_shape_manual(values = shapes) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = NULL, y = if (continuous) "Mean" else "Probability") +
    .gg_titles(main, subtitle, "Profiles of a three-level model", NULL, NULL)
}

#' @noRd
#' @return `NULL`, invisibly; prints the structure of the fit.
#' @exportS3Method utils::str
str.multilpa_three_level <- function(object, ...) .latents_str(object, ...)
