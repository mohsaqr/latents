# Inference, prediction, simulation and plots of the three-level models of
# multilpa(cluster = ) (R/three-level.R).
#
# Standard errors come from the cluster scores, which are exact: by Fisher's
# identity the score of the observed data is the expected score of the complete
# data, so each block is a difference between a posterior count and its
# expectation under the parameters. The clusters are the independent units.

#' Fit profiles or latent classes of rows nested in groups nested in clusters
#'
#' @description
#' `multilpa()` and `multilca()` with `cluster` fit a mixture model to data
#' with three levels, such as moments within days within students. Each row
#' belongs to a profile, each group to a group class and each cluster to a
#' cluster class. A group class gives the probability of each profile for the
#' rows of a group, and a cluster class gives the probability of each group
#' class for the groups of a cluster.
#'
#' The two-level model of [multilpa()] treats all groups as independent. With
#' a third level they are not: the days of one student resemble each other
#' more than the days of different students. The cluster classes carry that
#' resemblance, so the class of a group is estimated from its own rows and
#' from the other groups of its cluster.
#'
#' The classes describe how clusters and groups differ. They do not show that
#' distinct types of cluster or group exist, because a few classes can also
#' stand for differences of degree. The numbers of classes are set in the
#' call and are not tested by the fit.
#'
#' @usage
#' \special{multilpa(data, vars, id, n_profiles, n_group_classes = 2,
#'          cluster, n_cluster_classes = 2, categorical = character(),
#'          variance_model = c("varying", "equal"),
#'          missing = c("error", "fiml"), n_starts = 10, seed = NULL, ...)}
#'
#' \special{multilca(data, vars, id, n_profiles, n_group_classes = 2,
#'          cluster, n_cluster_classes = 2, ...)}
#'
#' @param data A data frame with one row for each observation of the lowest
#'   level, holding the indicators and the `id` and `cluster` columns.
#' @param vars Names of the indicator columns, as a character vector.
#' @param id Name of the group column, the second level. A group is one value
#'   of `id` within one value of `cluster`, so the same value in two clusters
#'   names two groups, and groups may be numbered from one in every cluster.
#'   It is required: for rows in clusters alone, fit the two-level model with
#'   the clusters in `id`.
#' @param n_profiles Number of profiles of rows. It has no default.
#' @param n_group_classes Number of classes of groups (default `2`). With `1`,
#'   every group has the same profile probabilities.
#' @param cluster Name of the cluster column, the third level. Give it by
#'   name, as in `cluster = "student"`, because it is not the next argument of
#'   `multilpa()` after `n_group_classes`. The `id` and `cluster` columns may
#'   be character, factor or numeric, and a missing value in either is
#'   refused.
#' @param n_cluster_classes Number of classes of clusters (default `2`). With
#'   `1`, clusters do not differ and the model is the two-level model of
#'   [multilpa()] with the groups as its units, at the same log likelihood.
#' @param categorical Names of the indicators in `vars` that are categories
#'   (default none). The other indicators are continuous. [multilca()] treats
#'   every indicator as categorical.
#' @param variance_model How the variances of the continuous indicators
#'   differ between profiles.
#'
#'   * `"varying"` (default): Each profile has its own variance of each
#'     indicator. A profile can then narrow onto rows with one repeated value
#'     until a variance reaches `min_variance`; the fit warns and has no
#'     standard errors.
#'   * `"equal"`: All profiles share one variance of each indicator. Choose
#'     it when a variance reaches its bound, or when the profiles are meant
#'     to differ in their means alone.
#' @param missing What to do with missing values of the indicators.
#'
#'   * `"error"` (default): The fit stops and names the problem.
#'   * `"fiml"`: Every observed value is used, and a missing value leaves the
#'     likelihood of its row. This assumes the values are missing at random
#'     given the observed ones.
#' @param n_starts Number of sets of starting values (default `10`). More
#'   starts make it more likely that the highest log likelihood is found; the
#'   `"starts"` table shows how many reached it.
#' @param seed Optional integer seed that reproduces the starting values.
#' @param ... Further arguments of [multilpa()], with the meaning they have
#'   there: the stopping rules `max_iter` and `tol`, the bounds `min_variance`
#'   and `min_probability`, and the search of starting values `search`,
#'   `n_screen` and `screen_iter`. Every other argument is refused with
#'   `cluster`: membership covariates, weights and sampling designs,
#'   centering and scaling, ordinal and count indicators, covariances within
#'   profiles, `family`, `constraints`, `random_membership` and
#'   `estimator = "bayes"`.
#'
#' @details
#' [enumerate_classes()] does not take `cluster`. Fit each candidate with
#' `multilpa()` and set them side by side with [compare_models()].
#'
#' ## Identification
#'
#' A model is refused when the data cannot tell its classes apart:
#'
#' * more cluster classes than clusters, or more group classes than groups;
#' * several group classes with one profile, or with one row in every group,
#'   because group classes differ only in the profiles of their rows;
#' * several cluster classes with one group class, or with one group in every
#'   cluster, because cluster classes differ only in the classes of their
#'   groups.
#'
#' ## The model
#'
#' For cluster `c` with groups `j` and rows `i`, write `omega_m` for the
#' probability of cluster class `m`, `tau_hm` for the probability of group
#' class `h` in a cluster of class `m`, `pi_kh` for the probability of
#' profile `k` in a group of class `h`, and `f_k` for the density of a row's
#' indicators in profile `k`. The likelihood of the cluster is
#'
#' ```
#' L_c = sum_m omega_m prod_j sum_h tau_hm prod_i sum_k pi_kh f_k(y_i)
#' ```
#'
#' Within a profile the indicators are independent. A continuous indicator
#' is normal with the mean and variance of the profile, and a categorical
#' indicator has one probability for each category. With `K` profiles, `G`
#' group classes and `H` cluster classes, the class probabilities take
#' `(H - 1) + H (G - 1) + G (K - 1)` parameters; the others are the means,
#' variances and response probabilities.
#'
#' This is the multilevel latent class model of Vermunt (2003, 2008) with
#' classes at two higher levels. The classes take the place of a random
#' effect and need no assumption about its distribution.
#'
#' ## Estimation
#'
#' The estimates maximize the likelihood. Each set of starting values is
#' improved by the EM algorithm, which alternates between the class
#' probabilities of every row, group and cluster under the current estimates
#' and new estimates under those probabilities, with the acceleration of
#' Varadhan and Roland (2008). The start with the highest log likelihood is
#' kept and finished with Newton steps, unless one of its estimates lies on a
#' bound. When no other start reached the same log likelihood, fit again
#' with more starts.
#'
#' ## Standard errors
#'
#' [parameter_inference()], `vcov()` and `confint()` use the observed
#' information, the curvature of the log likelihood at the estimates.
#' `vcov_type = "robust"` gives the sandwich estimate with the clusters as
#' the independent units, and `"opg"` the outer product of the clusters'
#' scores. Both need more clusters than parameters.
#'
#' Intervals of probabilities are formed on the logit scale and intervals of
#' variances on the log scale, so they stay inside the range of the
#' parameter. Only the means have a test statistic and a p-value, against
#' zero. A fit that did not converge, or with an estimate on a bound, has no
#' standard errors.
#'
#' @return
#' A fitted three-level model. Printing it shows the numbers of rows, groups
#' and clusters, the log likelihood, the sizes of the classes at each level
#' and the means or response probabilities of the profiles.
#' `get_results(fit, name)` returns one table, and `"all"` a list of every
#' table:
#'
#' * `"profiles"`: One row for each profile and continuous indicator, with
#'   the `mean` and `variance` of the indicator in the profile and the
#'   `prevalence` of the profile, the estimated share of rows in it.
#' * `"responses"`: One row for each profile, categorical indicator and
#'   `category`, with the `probability` of the category in the profile.
#' * `"profile_probabilities"`: One row for each group class and profile.
#'   `probability` is the chance that a row of a group of that class is in
#'   the profile; it sums to one within a group class.
#' * `"group_class_probabilities"`: One row for each cluster class and group
#'   class. `probability` is the chance that a group of a cluster of that
#'   class is in the group class.
#' * `"cluster_classes"`: One row for each cluster class, with its
#'   `probability` (the estimated share of clusters), `count` (the sum of the
#'   clusters' probabilities of the class) and `n_assigned` (the number of
#'   clusters for which it is the most likely class).
#' * `"clusters"`: One row for each cluster, with its number of groups
#'   (`n_groups`), its part of the log likelihood, its most likely
#'   `cluster_class`, the probability of that class (`posterior`) and the
#'   probability of every class (`probability_cluster_class_1`, ...). These
#'   probabilities take the estimates as known, so they understate the
#'   uncertainty of a class in a small sample.
#' * `"groups"`: One row for each group, with its cluster, its number of
#'   rows (`n`), its most likely `group_class`, `posterior` and the
#'   probability of every group class.
#' * `"assignments"`: One row for each row of the data, with its most likely
#'   `profile`, the probability of that profile (`posterior`) and the most
#'   likely classes of its group and its cluster.
#' * `"fit"`: One row, with the numbers of classes, `log_likelihood`,
#'   `n_parameters`, `aic` and three BICs that differ in the sample size:
#'   `bic_clusters` counts the clusters and is what `BIC()` returns,
#'   `bic_groups` the groups and `bic_individual` the rows. Lower is better.
#'   `entropy_profiles`, `entropy_groups` and `entropy_clusters` run from 0
#'   to 1 and are 1 when every unit of that level is assigned with
#'   certainty: `1 + sum(p * log(p)) / (n * log(C))` for the probabilities
#'   `p` of `n` units over `C` classes, and `NA` with one class. A high
#'   entropy shows a clear assignment, not a correct number of classes.
#'   `converged` and `boundary` say whether the search converged and whether
#'   a variance lies on its bound.
#' * `"starts"`: One row for each start, with its `log_likelihood`, whether
#'   it `converged`, the `error` of a start that failed and which start was
#'   `selected`.
#' * `"data"`: The data the model was fitted to.
#'
#' Other functions read the fit:
#'
#' * [parameter_inference()] gives every estimate with its standard error
#'   and interval. `coef()`, `vcov()` and `confint()` return the same
#'   parameters by name; `scale = "unconstrained"` in `coef()` and `vcov()`
#'   gives means, log variances and logits against the last class or
#'   category.
#' * `predict()` returns the `"assignments"` table of the fitted rows, or of
#'   `newdata` with the indicator, `id` and `cluster` columns, where each
#'   cluster is classified from its own rows. `type = "posterior"` adds the
#'   probability of every profile.
#' * `simulate()` draws new classes and indicators for the fitted clusters,
#'   or for `n` clusters sampled from them with their numbers of groups and
#'   rows. The drawn classes are in `true_class`, `true_group_class` and
#'   `true_cluster_class`, and `nsim` draws are stacked under `sim`.
#' * [compare_models()] sets several three-level fits of the same data side
#'   by side with their criteria. It gives no test between them: a model
#'   with fewer classes lies on the edge of the larger one, where the
#'   likelihood ratio has no chi-squared distribution.
#' * [label_profiles()] and [label_groups()] name the profiles and the group
#'   classes in every table.
#' * `plot()` draws the means of the profiles, or the response probabilities
#'   when no indicator is continuous. `summary()` returns every table,
#'   `nobs()` the number of clusters, and `logLik()`, `AIC()` and `update()`
#'   work as for other fits.
#'
#' Three-step analysis, diagnostics and the other functions for two-level
#' fits do not take a three-level fit.
#' @references
#' Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods
#' for accelerating the convergence of any EM algorithm. *Scandinavian
#' Journal of Statistics, 35*(2), 335-353.
#' \doi{10.1111/j.1467-9469.2007.00585.x}
#'
#' Vermunt, J. K. (2003). Multilevel latent class models. *Sociological
#' Methodology, 33*(1), 213-239.
#' \doi{10.1111/j.0081-1750.2003.t01-1-00131.x}
#'
#' Vermunt, J. K. (2008). Latent class and finite mixture models for
#' multilevel data sets. *Statistical Methods in Medical Research, 17*(1),
#' 33-51. \doi{10.1177/0962280207081238}
#' @seealso
#' [multilpa()] and [multilca()] for the two-level model and the arguments
#' shared with it; multilevel-random for groups that differ by a continuous
#' random effect in place of classes; [compare_models()] to set fits with
#' different numbers of classes side by side.
#' @examples
#' \donttest{
#' # Moments within days within students. Two moods of a moment, two kinds of
#' # day that differ in how often each mood occurs, and two kinds of student
#' # that differ in how often they have each kind of day.
#' fit <- multilpa(student_esm, c("happy", "relaxed", "worried"), id = "day",
#'                 n_profiles = 2, n_group_classes = 2, cluster = "student",
#'                 n_cluster_classes = 2, variance_model = "equal",
#'                 n_starts = 2, seed = 1)
#' fit
#' # How often each mood occurs on each kind of day:
#' get_results(fit, "profile_probabilities")
#' # How often each kind of day occurs for each kind of student:
#' get_results(fit, "group_class_probabilities")
#' # The most likely class of the first students:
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
#' @param data Unused: the fit carries its data. It stands second, as in the
#'   generic, so that arguments given by position mean what they mean there.
#' @return A data frame with one row a natural parameter: its estimate,
#'   standard error, interval and, for a mean, its statistic and p-value.
#' @export
parameter_inference.multilpa_three_level <- function(
    x, data = NULL, level = 0.95, step = 1e-4,
    vcov_type = c("observed", "robust", "opg"),
    adjust = .multilpa_p_adjust_methods, ...) {
  .multilpa_reject_extra_arguments(
    c(if (!is.null(data)) list(data = data), list(...)), "parameter_inference()",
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
