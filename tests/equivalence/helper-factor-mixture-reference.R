# Independent references for factor mixture models: each likelihood written
# from the model's definition with dense covariance matrices and a
# Gauss-Hermite rule built here, and the pieces of the parameter-recovery
# comparisons. Nothing in this file calls a private function of latents: the
# parameters are read from coef() or from the fit's tables by name.

#' Gauss-Hermite rule for a standard normal variable (Golub & Welsch, 1969)
#' @param n_nodes Number of nodes.
#' @return A list with `nodes` and `weights`; the weights sum to one, and the
#'   rule integrates polynomials up to degree `2 * n_nodes - 1` exactly.
fmr_gauss_hermite <- function(n_nodes) {
  stopifnot("`n_nodes` must be an integer of two or more" =
              length(n_nodes) == 1L && n_nodes >= 2 && n_nodes == floor(n_nodes))
  # The Jacobi matrix of the probabilists' Hermite polynomials has a zero
  # diagonal and sqrt(1), ..., sqrt(n - 1) beside it.
  jacobi <- matrix(0, n_nodes, n_nodes)
  beside <- cbind(seq_len(n_nodes - 1L), seq_len(n_nodes - 1L) + 1L)
  jacobi[beside] <- sqrt(seq_len(n_nodes - 1L))
  jacobi[beside[, 2:1, drop = FALSE]] <- sqrt(seq_len(n_nodes - 1L))
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = rev(decomposition$values), weights = rev(decomposition$vectors[1L, ]^2))
}

#' Log of a sum of exponentials, by row
#' @param values A numeric matrix (a vector is one row).
#' @return One value per row.
fmr_log_sum_exp <- function(values) {
  if (!is.matrix(values)) values <- matrix(values, nrow = 1L)
  top <- apply(values, 1L, max)
  top + log(rowSums(exp(values - top)))
}

#' Log density of a multivariate normal, dense covariance, from its definition
#' @param y A numeric matrix, one row per observation; `NA` is a missing
#'   value, left out of that row's density.
#' @param mean,covariance The mean vector and the covariance matrix.
#' @return One log density per row.
fmr_log_normal <- function(y, mean, covariance) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "`mean` must have one value per column" = length(mean) == ncol(y),
            "`covariance` must be square, one row per column of `y`" =
              is.matrix(covariance) && all(dim(covariance) == ncol(y)))
  complete <- function(rows, columns) {
    sigma <- covariance[columns, columns, drop = FALSE]
    residual <- sweep(y[rows, columns, drop = FALSE], 2L, mean[columns])
    -0.5 * (length(columns) * log(2 * pi) +
              as.numeric(determinant(sigma, logarithm = TRUE)$modulus) +
              rowSums((residual %*% solve(sigma)) * residual))
  }
  if (!anyNA(y)) return(complete(seq_len(nrow(y)), seq_len(ncol(y))))
  vapply(seq_len(nrow(y)), function(row) {
    complete(row, which(!is.na(y[row, ])))
  }, numeric(1))
}

#' One named coefficient, or a fixed value where the model has none
#' @param coefficients A named vector, as `coef()` returns it.
#' @param name The coefficient's name.
#' @param fixed The value of a parameter the model does not estimate.
#' @return One number.
fmr_value <- function(coefficients, name, fixed) {
  if (name %in% names(coefficients)) coefficients[[name]] else fixed
}

#' The parameters of a two-level factor mixture, read from `coef()` by name
#'
#' Person i of cluster j is in profile c: `y = nu + between * (alpha_c + b_j) +
#' within * eta + e`; a binary indicator has `logit P(u = 1) = within * eta -
#' nu`. A parameter that `coef()` does not name is fixed: the first loadings at
#' one, the first profile's and cluster class's logits and factor mean at zero.
#' @param coefficients `coef()` of the fit.
#' @param vars The indicators.
#' @param n_profiles,n_group_classes The numbers of profiles and of classes of
#'   clusters.
#' @return A list of the blocks, variances on their own scale.
fmr_two_level_parameters <- function(coefficients, vars, n_profiles, n_group_classes) {
  profiles <- sprintf("profile_%d", seq_len(n_profiles))
  groups <- sprintf("group_class_%d", seq_len(n_group_classes))
  get <- function(name, fixed) fmr_value(coefficients, name, fixed)
  place <- if (any(startsWith(names(coefficients), "threshold."))) "threshold" else "intercept"
  nu <- array(NA_real_, c(n_profiles, n_group_classes, length(vars)))
  cells <- expand.grid(profile = seq_len(n_profiles), group = seq_len(n_group_classes),
                       item = seq_along(vars))
  nu[] <- vapply(seq_len(nrow(cells)), function(row) {
    item <- vars[cells$item[row]]
    profile <- profiles[cells$profile[row]]
    candidates <- c(sprintf("%s.%s", place, item), sprintf("%s.%s.%s", place, profile, item),
                    sprintf("%s.%s.%s.%s", place, profile, groups[cells$group[row]], item))
    found <- candidates[candidates %in% names(coefficients)]
    stopifnot("one coefficient holds each intercept or threshold" = length(found) == 1L)
    coefficients[[found]]
  }, numeric(1))
  parameters <- list(
    logit = vapply(profiles, function(profile) get(sprintf("logit.%s", profile), 0), 0),
    slope = vapply(profiles, function(profile) get(sprintf("logit_effect.%s", profile), 0), 0),
    omega = vapply(groups, function(group) get(sprintf("logit.%s", group), 0), 0),
    nu = nu,
    alpha = vapply(profiles, function(profile) get(sprintf("factor_mean.%s", profile), 0), 0),
    within = vapply(vars, function(item) get(sprintf("loading.within.%s", item), 1), 0),
    between = vapply(vars, function(item) get(sprintf("loading.between.%s", item), 1), 0),
    psi = exp(vapply(profiles, function(profile) {
      get(sprintf("log_factor_variance.within.%s", profile),
          get("log_factor_variance.within", NA_real_))
    }, 0)),
    theta = exp(vapply(vars, function(item) {
      get(sprintf("log_unique_variance.%s", item), NA_real_)
    }, 0)),
    sd = get("factor_sd.between", 0))
  used <- c("logit", "logit_effect", "intercept", "threshold", "factor_mean", "loading",
            "log_factor_variance", "log_unique_variance", "factor_sd")
  stopifnot("every coefficient is one of the model's parameters" =
              all(sub("\\..*$", "", names(coefficients)) %in% used))
  parameters
}

#' Log likelihood of a two-level factor mixture with a cluster factor
#'
#' `L_j = int int phi(b) phi(u) prod_i sum_c pi_c(u) N(y_ij; nu_c + between *
#' (alpha_c + sd * b), psi_c within within' + Theta) db du`, with
#' `pi_c(u)` the softmax of `logit_c + slope_c * u`: both integrals by a
#' Gauss-Hermite rule, the normal density with its dense covariance matrix.
#' @param y Persons by indicators.
#' @param cluster Each person's cluster.
#' @param parameters Result of `fmr_two_level_parameters()`.
#' @param n_nodes The nodes of the cluster factor's rule and of the logit
#'   effect's rule.
#' @return The log likelihood.
fmr_two_level_factor_log_likelihood <- function(y, cluster, parameters, n_nodes = c(160L, 48L)) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "one cluster per person" = length(cluster) == nrow(y) && !anyNA(cluster))
  profiles <- seq_along(parameters$logit)
  factor_rule <- fmr_gauss_hermite(n_nodes[[1L]])
  effect_rule <- if (length(profiles) > 1L) fmr_gauss_hermite(n_nodes[[2L]]) else
    list(nodes = 0, weights = 1)
  # Persons by nodes of the cluster factor, one matrix per profile.
  densities <- lapply(profiles, function(profile) {
    covariance <- parameters$psi[[profile]] * tcrossprod(parameters$within) +
      diag(parameters$theta, length(parameters$theta))
    vapply(factor_rule$nodes, function(node) {
      mean <- parameters$nu[profile, 1L, ] +
        parameters$between * (parameters$alpha[[profile]] + parameters$sd * node)
      exp(fmr_log_normal(y, mean, covariance))
    }, numeric(nrow(y)))
  })
  by_effect <- vapply(effect_rule$nodes, function(effect) {
    linear <- parameters$logit + parameters$slope * effect
    prior <- exp(linear) / sum(exp(linear))
    person <- log(Reduce(`+`, Map(`*`, densities, prior)))
    by_node <- sweep(rowsum(person, cluster), 2L, log(factor_rule$weights), "+")
    fmr_log_sum_exp(by_node)
  }, numeric(length(unique(cluster))))
  by_effect <- matrix(by_effect, ncol = length(effect_rule$nodes))
  sum(fmr_log_sum_exp(sweep(by_effect, 2L, log(effect_rule$weights), "+")))
}

#' Likelihood and posteriors of a two-level factor mixture with classes of clusters
#'
#' `L_j = sum_g omega_g prod_i sum_c pi_c p(y_ij | c, g)`. Continuous
#' indicators: `p` is the normal density with mean `nu_cg` and the dense
#' covariance `psi_c within within' + Theta`. Binary indicators: `p` is the
#' integral over the person's factor, `eta ~ N(0, psi_c)`, of the product of
#' Bernoulli probabilities with `logit P(u = 1) = within * eta - nu_cg`, by a
#' Gauss-Hermite rule. The posteriors are Bayes' rule on the same terms.
#' @param y Persons by indicators; binary ones coded 0 and 1.
#' @param cluster Each person's cluster.
#' @param parameters Result of `fmr_two_level_parameters()`.
#' @param binary Whether the indicators are binary.
#' @param n_nodes The nodes of the person's factor (binary indicators).
#' @return A list: `log_likelihood`, `group_posteriors` (clusters, in the order
#'   of `sort(unique(cluster))`, by classes of clusters) and
#'   `profile_posteriors` (persons by profiles).
fmr_two_level_classes <- function(y, cluster, parameters, binary = FALSE, n_nodes = 121L) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y),
            "one cluster per person" = length(cluster) == nrow(y) && !anyNA(cluster),
            "binary indicators are coded 0 and 1" = !binary || all(y %in% c(0, 1)))
  profiles <- seq_along(parameters$logit)
  prior <- exp(parameters$logit) / sum(exp(parameters$logit))
  omega <- exp(parameters$omega) / sum(exp(parameters$omega))
  rule <- fmr_gauss_hermite(n_nodes)
  cell <- function(profile, group) {
    if (!binary) {
      covariance <- parameters$psi[[profile]] * tcrossprod(parameters$within) +
        diag(parameters$theta, length(parameters$theta))
      return(exp(fmr_log_normal(y, parameters$nu[profile, group, ], covariance)))
    }
    eta <- sqrt(parameters$psi[[profile]]) * rule$nodes
    # Nodes by indicators: the logit of a one at each node.
    linear <- sweep(outer(eta, parameters$within), 2L, parameters$nu[profile, group, ])
    # log P(u = 1) and log P(u = 0), kept in logs: far nodes have a probability of one.
    at_nodes <- exp(y %*% t(stats::plogis(linear, log.p = TRUE)) +
                      (1 - y) %*% t(stats::plogis(-linear, log.p = TRUE)))
    drop(at_nodes %*% rule$weights)
  }
  # Per class of clusters: persons by profiles, pi_c p(y | c, g).
  joint <- lapply(seq_along(omega), function(group) {
    vapply(profiles, function(profile) prior[[profile]] * cell(profile, group),
           numeric(nrow(y)))
  })
  by_group <- vapply(seq_along(omega), function(group) {
    drop(rowsum(log(rowSums(joint[[group]])), cluster)) + log(omega[[group]])
  }, numeric(length(unique(cluster))))
  cluster_log_likelihood <- fmr_log_sum_exp(by_group)
  group_posteriors <- exp(by_group - cluster_log_likelihood)
  own <- match(cluster, sort(unique(cluster)))
  profile_posteriors <- Reduce(`+`, lapply(seq_along(omega), function(group) {
    group_posteriors[own, group] * joint[[group]] / rowSums(joint[[group]])
  }))
  list(log_likelihood = sum(cluster_log_likelihood),
       group_posteriors = unname(group_posteriors),
       profile_posteriors = unname(profile_posteriors))
}

#' Draw a two-level factor mixture from its definition
#'
#' Cluster j draws `b_j ~ N(0, sd^2)` and `u_j ~ N(0, 1)`, or a class of
#' clusters with probabilities softmax(`omega`); person i draws a profile with
#' probabilities softmax(`logit + slope * u_j`), a factor `eta ~ N(0, psi_c)`
#' and `y = nu_cg + between * (alpha_c + b_j) + within * eta + e`,
#' `e ~ N(0, theta)`; a binary indicator is one with probability
#' `plogis(within * eta - nu_cg)`.
#' @param parameters The blocks `fmr_two_level_parameters()` returns; without
#'   `between` there is no cluster factor.
#' @param n_clusters,cluster_size The design.
#' @param binary Whether the indicators are binary.
#' @param seed Seed of the draw.
#' @return A data frame: the indicators (`y1`, ... or `u1`, ...) and `cluster`.
fmr_simulate_two_level <- function(parameters, n_clusters, cluster_size, binary = FALSE, seed) {
  set.seed(seed)
  softmax <- function(linear) exp(linear) / sum(exp(linear))
  n_items <- length(parameters$within)
  cluster <- rep(seq_len(n_clusters), each = cluster_size)
  n <- length(cluster)
  cluster_factor <- stats::rnorm(n_clusters, 0, parameters$sd)
  effect <- stats::rnorm(n_clusters)
  group <- sample.int(length(parameters$omega), n_clusters, replace = TRUE,
                      prob = softmax(parameters$omega))
  profile <- vapply(cluster, function(own) {
    sample.int(length(parameters$logit), 1L,
               prob = softmax(parameters$logit + parameters$slope * effect[[own]]))
  }, integer(1))
  eta <- stats::rnorm(n, 0, sqrt(parameters$psi[profile]))
  cells <- cbind(rep(profile, n_items), rep(group[cluster], n_items),
                 rep(seq_len(n_items), each = n))
  nu <- matrix(parameters$nu[cells], n, n_items)
  values <- if (binary) {
    linear <- outer(eta, parameters$within) - nu
    matrix(stats::rbinom(n * n_items, 1L, stats::plogis(linear)), n, n_items)
  } else {
    between <- if (is.null(parameters$between)) rep(0, n_items) else parameters$between
    nu + outer(parameters$alpha[profile] + cluster_factor[cluster], between) +
      outer(eta, parameters$within) +
      matrix(stats::rnorm(n * n_items, 0, rep(sqrt(parameters$theta), each = n)), n, n_items)
  }
  data <- as.data.frame(values)
  names(data) <- sprintf("%s%d", if (binary) "u" else "y", seq_len(n_items))
  data$cluster <- cluster
  # The drawn classes, for studies of class recovery (helper-fmm-recovery.R);
  # set one by one, which leaves the row names automatic (structure() does not).
  attr(data, "profile") <- profile
  attr(data, "group_class") <- group[cluster]
  data
}

#' Generating parameters of a two-level factor mixture, named as `coef()` names them
#'
#' Fitted profile i is generating profile `profile_order[i]`, and likewise the
#' classes of clusters. The first fitted profile is the reference: its logit
#' and factor mean are zero, and with equal intercepts its factor mean moves
#' into the intercepts. The sign of the logit effect is free; its largest
#' value is positive, as in a fit.
#' @param parameters The generating blocks.
#' @param vars The indicators.
#' @param model A list: `binary`, `equal_intercepts`, `varying_factor_variances`
#'   and `cluster_factor`, each `TRUE` or `FALSE`.
#' @param profile_order,group_order The labellings.
#' @return A named vector.
fmr_two_level_truth <- function(parameters, vars, model, profile_order, group_order = 1L) {
  k <- length(profile_order)
  g <- length(group_order)
  profiles <- sprintf("profile_%d", seq_len(k))
  groups <- sprintf("group_class_%d", seq_len(g))
  rebase <- function(values, order) values[order] - values[[order[[1L]]]]
  slope <- rebase(parameters$slope, profile_order)
  slope <- slope * (if (slope[[which.max(abs(slope))]] < 0) -1 else 1)
  place <- if (model$binary) "threshold" else "intercept"
  intercepts <- if (model$equal_intercepts) {
    stats::setNames(parameters$nu[profile_order[[1L]], 1L, ] +
                      parameters$between * parameters$alpha[[profile_order[[1L]]]],
                    sprintf("%s.%s", place, vars))
  } else {
    cells <- expand.grid(profile = seq_len(k), group = seq_len(g), item = seq_along(vars))
    stats::setNames(
      parameters$nu[cbind(profile_order[cells$profile], group_order[cells$group], cells$item)],
      paste0(place, ".", profiles[cells$profile], if (g > 1L) paste0(".", groups[cells$group]),
             ".", vars[cells$item]))
  }
  c(stats::setNames(rebase(parameters$logit, profile_order)[-1L],
                    sprintf("logit.%s", profiles[-1L])),
    if (model$cluster_factor) stats::setNames(slope[-1L],
                                              sprintf("logit_effect.%s", profiles[-1L])),
    stats::setNames(rebase(parameters$omega, group_order)[-1L],
                    sprintf("logit.%s", groups[-1L])),
    intercepts,
    if (model$equal_intercepts) stats::setNames(
      rebase(parameters$alpha, profile_order)[-1L], sprintf("factor_mean.%s", profiles[-1L])),
    stats::setNames(parameters$within[-1L], sprintf("loading.within.%s", vars[-1L])),
    if (model$cluster_factor) stats::setNames(parameters$between[-1L],
                                              sprintf("loading.between.%s", vars[-1L])),
    if (model$varying_factor_variances) stats::setNames(
      log(parameters$psi[profile_order]), sprintf("log_factor_variance.within.%s", profiles)) else
        c(log_factor_variance.within = log(parameters$psi[[1L]])),
    if (!model$binary) stats::setNames(log(parameters$theta),
                                       sprintf("log_unique_variance.%s", vars)),
    if (model$cluster_factor) c(factor_sd.between = abs(parameters$sd)))
}

#' Every order of `k` labels
#' @param k Number of labels.
#' @return A list of integer vectors.
fmr_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), function(first) {
    lapply(fmr_orders(k - 1L), function(rest) c(first, setdiff(seq_len(k), first)[rest]))
  }))
}

#' The generating parameters under the labelling nearest the estimates
#' @param estimates Named estimates.
#' @param truth_for A function of one element of `orders` that returns the
#'   generating parameters named as the estimates are.
#' @param orders The candidate labellings.
#' @param scale Named standard errors: the distance is in their units, so that
#'   parameters on different scales count alike.
#' @return The generating parameters of the nearest labelling.
fmr_best_truth <- function(estimates, truth_for, orders, scale) {
  candidates <- lapply(orders, truth_for)
  distance <- vapply(candidates, function(truth) {
    sum(((estimates[names(truth)] - truth) / scale[names(truth)])^2)
  }, numeric(1))
  candidates[[which.min(distance)]]
}

#' Declare the recovery of each generating parameter
#'
#' One comparison per parameter: the estimate against the value that generated
#' the data, within four of the estimate's standard errors (a two-sided test
#' at about 6e-5 per parameter, fixed before the first run).
#' @param estimates,errors Named estimates and their standard errors.
#' @param truth Named generating parameters.
#' @param covers The functions the comparison is evidence for.
#' @param generator What drew the data.
#' @param label,seed The design and the seed of the dataset.
#' @return Nothing; called for its expectations.
fmr_expect_recovered <- function(estimates, errors, truth, covers, generator, label, seed) {
  stopifnot("every compared parameter has a standard error" =
              all(names(truth) %in% names(errors)) && all(is.finite(errors[names(truth)])),
            "every compared parameter has an estimate" = all(names(truth) %in% names(estimates)))
  invisible(lapply(names(truth), function(name) {
    expect_reference(estimates[[name]], truth[[name]],
                     reference = sprintf("independent: recovery of the parameters of %s", generator),
                     covers = covers, quantity = sprintf("%s, %s, seed %d", label, name, seed),
                     tolerance = 4 * errors[[name]], measure = "absolute",
                     note = paste("Four standard errors of the estimate (latents' observed",
                                  "information), fixed before the run."))
  }))
}

#' The recovery designs of the two-level factor mixture
#'
#' Shared by test-two-level-factor-mixture-reference.R (three seeds each) and
#' fixtures/make-two-level-factor-mixture-simulated.R (seed 101 of each, fitted
#' by Mplus and Latent GOLD).
#' @return A named list of designs: `label`, `n_clusters`, `cluster_size`,
#'   `model` (what `fmr_two_level_truth()` reads), `arguments` (of `fmm()`) and
#'   `parameters` (the generating blocks).
fmr_two_level_designs <- function() {
  block <- function(...) {
    utils::modifyList(list(logit = c(0, 0), slope = c(0, 0), omega = 0, alpha = c(0, 0),
                           between = NULL, psi = c(1, 1), theta = NULL, sd = 0), list(...))
  }
  # nu is profiles by classes of clusters by indicators.
  cells <- function(rows, n_group_classes) {
    aperm(array(unlist(rows), c(length(rows[[1L]]), 2L, n_group_classes)), c(2L, 3L, 1L))
  }
  list(
    factor_equal = list(
      label = "cluster factor, equal intercepts, 200 clusters of 10",
      n_clusters = 200L, cluster_size = 10L,
      model = list(binary = FALSE, equal_intercepts = TRUE, varying_factor_variances = FALSE,
                   cluster_factor = TRUE),
      arguments = list(intercepts = "equal", n_starts = 8),
      parameters = block(
        logit = c(0, 0.4), slope = c(0, 1), alpha = c(0, 2),
        nu = cells(list(c(0, 0.2, -0.2, 0.1, 0), c(0, 0.2, -0.2, 0.1, 0)), 1L),
        within = c(1, 0.8, 0.9, 0.7, 0.8), between = c(1, 0.9, 0.8, 0.9, 0.7),
        theta = rep(0.5, 5L), sd = 0.8)),
    factor_varying = list(
      label = "cluster factor, intercepts and factor variance by profile, 200 clusters of 10",
      n_clusters = 200L, cluster_size = 10L,
      model = list(binary = FALSE, equal_intercepts = FALSE, varying_factor_variances = TRUE,
                   cluster_factor = TRUE),
      arguments = list(factor_variances = "varying", n_starts = 8),
      parameters = block(
        logit = c(0, -0.4), slope = c(0, 1),
        nu = cells(list(c(0, 0.2, -0.2, 0.1, 0), c(2, 1.5, 2.2, 1.2, 1.8)), 1L),
        within = c(1, 0.8, 0.9, 0.7, 0.8), between = c(1, 0.9, 0.8, 0.9, 0.7),
        psi = c(1, 0.5), theta = rep(0.5, 5L), sd = 0.8)),
    classes_continuous = list(
      label = "two classes of clusters, continuous indicators, 150 clusters of 12",
      n_clusters = 150L, cluster_size = 12L,
      model = list(binary = FALSE, equal_intercepts = FALSE, varying_factor_variances = FALSE,
                   cluster_factor = FALSE),
      arguments = list(n_group_classes = 2),
      parameters = block(
        logit = c(0, -0.3), omega = c(0, -0.4),
        nu = cells(list(c(0, 0, 0, 0, 0), c(2, 2, 2, 2, 2),
                           c(1.2, 1.2, 1.2, 0, 0), c(2, 2, 3.4, 3.4, 3.4)), 2L),
        within = c(1, 0.8, 0.9, 0.7, 0.8), theta = rep(0.5, 5L))),
    classes_binary = list(
      label = "two classes of clusters, binary indicators, 300 clusters of 20",
      n_clusters = 300L, cluster_size = 20L,
      model = list(binary = TRUE, equal_intercepts = FALSE, varying_factor_variances = TRUE,
                   cluster_factor = FALSE),
      arguments = list(n_group_classes = 2, factor_variances = "varying"),
      parameters = block(
        logit = c(0, -0.3), omega = c(0, -0.4),
        nu = cells(list(rep(-1.5, 6L), rep(1.5, 6L),
                           c(-1.5, -1.5, -1.5, 1, 1, 1), c(1.5, 1.5, 1.5, -1, -1, -1)), 2L),
        within = c(1, 1.2, 0.8, 1, 1.1, 0.9), psi = c(1, 2))))
}

# ---- factor mixtures of categorical, ordinal and count indicators -----------

#' The parameters of a categorical factor mixture, read from `coef()` by name
#'
#' Within profile k the factor is `N(alpha_k, psi_k)`. A parameter that
#' `coef()` does not name is fixed: a loading and a factor variance at one, a
#' factor mean and the first profile's logit at zero. A parameter named
#' `shared` is the same in every profile.
#' @param coefficients `coef()` of the fit.
#' @param items The indicators.
#' @param family `"binary"`, `"ordinal"` or `"count"` per indicator.
#' @param n_cuts Thresholds per indicator (one for a count: its intercept).
#' @param n_profiles Number of profiles.
#' @return A list: `logit` (per profile), `thresholds` (per indicator, a
#'   profiles-by-thresholds matrix), `loadings` (profiles by indicators),
#'   `means` and `variances` (per profile).
fmr_categorical_parameters <- function(coefficients, items, family, n_cuts, n_profiles) {
  profiles <- sprintf("profile_%d", seq_len(n_profiles))
  # The profile's own coefficient, else the shared one, else the fixed value.
  held <- function(pattern, profile, fixed) {
    fmr_value(coefficients, sprintf(pattern, profile),
              fmr_value(coefficients, sprintf(pattern, "shared"), fixed))
  }
  thresholds <- lapply(seq_along(items), function(item) {
    t(vapply(profiles, function(profile) {
      vapply(seq_len(n_cuts[[item]]), function(cut) {
        pattern <- if (identical(family[[item]], "count")) {
          paste0("intercept.%s.", items[[item]])
        } else paste0("threshold.%s.", items[[item]], ".", cut)
        held(pattern, profile, NA_real_)
      }, numeric(1))
    }, numeric(n_cuts[[item]])))
  })
  thresholds <- lapply(seq_along(items), function(item) {
    matrix(thresholds[[item]], n_profiles, n_cuts[[item]])
  })
  parameters <- list(
    logit = vapply(profiles, function(profile) {
      fmr_value(coefficients, sprintf("logit.%s", profile), 0)
    }, 0),
    thresholds = thresholds,
    loadings = t(vapply(profiles, function(profile) {
      vapply(items, function(item) held(paste0("loading.%s.", item), profile, 1), 0)
    }, numeric(length(items)))),
    means = vapply(profiles, function(profile) {
      fmr_value(coefficients, sprintf("factor_mean.%s", profile), 0)
    }, 0),
    variances = exp(vapply(profiles, function(profile) {
      held("log_factor_variance.%s", profile, 0)
    }, 0)))
  stopifnot("every threshold and intercept was found in coef()" = !anyNA(unlist(thresholds)))
  parameters
}

#' Probability of each observed response at each value of the factor
#'
#' From the definitions: a binary indicator has `logit P(u = 2) = lambda f -
#' tau`; a cumulative-logit one `P(u > c) = plogis(lambda f - tau_c)`, a
#' category's probability the difference of two of them; an adjacent-category
#' one `log P(u = c + 1) / P(u = c) = lambda f - tau_c`; a count is Poisson
#' with mean `exp(nu + lambda f)`.
#' @param response One indicator: category codes from 1, or counts; `NA` is
#'   missing and has probability one.
#' @param f Values of the factor.
#' @param family,ordinal_model The indicator's family, and the model of an
#'   ordinal one (`"adjacent"` or `"cumulative"`).
#' @param loading,thresholds The indicator's parameters in one profile.
#' @return A responses-by-values matrix of probabilities.
fmr_response_probability <- function(response, f, family, ordinal_model, loading, thresholds) {
  linear <- loading * f
  by_category <- if (identical(family, "count")) NULL else if (
    identical(family, "binary") || identical(ordinal_model, "cumulative")) {
    # Values of f by categories.
    above <- cbind(1, stats::plogis(outer(linear, thresholds, "-")), 0)
    above[, -ncol(above), drop = FALSE] - above[, -1L, drop = FALSE]
  } else {
    scores <- outer(linear, seq_len(length(thresholds) + 1L) - 1L) -
      matrix(c(0, cumsum(thresholds)), length(f), length(thresholds) + 1L, byrow = TRUE)
    weights <- exp(scores - apply(scores, 1L, max))
    weights / rowSums(weights)
  }
  probability <- if (is.null(by_category)) {
    vapply(exp(thresholds[[1L]] + linear), function(mean) {
      stats::dpois(ifelse(is.na(response), 0, response), mean)
    }, numeric(length(response)))
  } else t(by_category)[ifelse(is.na(response), 1L, response), , drop = FALSE]
  probability[is.na(response), ] <- 1
  probability
}

#' Marginal likelihood of a categorical factor mixture by Gauss-Hermite quadrature
#'
#' `L_i = sum_k pi_k int N(f; alpha_k, psi_k) prod_j p(u_ij | f, k) df`, the
#' integral a Gauss-Hermite sum at `alpha_k + sqrt(psi_k) * node`.
#' @param codes Rows by indicators: category codes from 1, or counts.
#' @param parameters Result of `fmr_categorical_parameters()`.
#' @param family,ordinal_model As for `fmr_response_probability()`, `family`
#'   per indicator.
#' @param n_nodes Number of nodes.
#' @return A list: `log_likelihood` and `posteriors` (rows by profiles).
fmr_categorical_likelihood <- function(codes, parameters, family, ordinal_model = "adjacent",
                                       n_nodes = 241L) {
  stopifnot("`codes` must be a numeric matrix" = is.matrix(codes) && is.numeric(codes),
            "one family per indicator" = length(family) == ncol(codes))
  rule <- fmr_gauss_hermite(n_nodes)
  prior <- exp(parameters$logit) / sum(exp(parameters$logit))
  joint <- vapply(seq_along(prior), function(profile) {
    f <- parameters$means[[profile]] + sqrt(parameters$variances[[profile]]) * rule$nodes
    at_nodes <- Reduce(`*`, lapply(seq_len(ncol(codes)), function(item) {
      fmr_response_probability(codes[, item], f, family[[item]], ordinal_model,
                               parameters$loadings[profile, item],
                               parameters$thresholds[[item]][profile, ])
    }))
    prior[[profile]] * drop(at_nodes %*% rule$weights)
  }, numeric(nrow(codes)))
  joint <- matrix(joint, nrow(codes))
  list(log_likelihood = sum(log(rowSums(joint))), posteriors = joint / rowSums(joint))
}

#' Draw a categorical factor mixture from its definition
#' @param n Number of rows.
#' @param parameters The blocks `fmr_categorical_parameters()` returns.
#' @param items,family,ordinal_model The indicators, their families and the
#'   model of the ordinal ones.
#' @param seed Seed of the draw.
#' @return A data frame of the indicators: categories from 1, or counts.
fmr_simulate_categorical <- function(n, parameters, items, family, ordinal_model = "adjacent",
                                     seed) {
  set.seed(seed)
  prior <- exp(parameters$logit) / sum(exp(parameters$logit))
  profile <- sample.int(length(prior), n, replace = TRUE, prob = prior)
  f <- stats::rnorm(n, parameters$means[profile], sqrt(parameters$variances[profile]))
  data <- lapply(seq_along(items), function(item) {
    thresholds <- parameters$thresholds[[item]]
    if (identical(family[[item]], "count")) {
      return(stats::rpois(n, exp(thresholds[profile, 1L] +
                                   parameters$loadings[profile, item] * f)))
    }
    categories <- seq_len(ncol(thresholds) + 1L)
    # Rows by categories: the probability of each category for each row.
    probability <- matrix(NA_real_, n, length(categories))
    invisible(lapply(seq_along(prior), function(k) {
      rows <- which(profile == k)
      probability[rows, ] <<- vapply(categories, function(category) {
        drop(fmr_response_probability(category, f[rows], family[[item]], ordinal_model,
                                      parameters$loadings[k, item], thresholds[k, ]))
      }, numeric(length(rows)))
    }))
    draw <- stats::runif(n)
    1L + rowSums(draw > t(apply(probability, 1L, cumsum))[, -length(categories), drop = FALSE])
  })
  data <- stats::setNames(as.data.frame(data), items)
  attr(data, "profile") <- profile
  data
}

#' Generating parameters of a categorical factor mixture, named as `coef()` names them
#'
#' Fitted profile i is generating profile `order[i]`. Only for models whose
#' thresholds differ by profile (factor means zero): the labelling is then a
#' permutation of the profiles' own parameters.
#' @param parameters The generating blocks.
#' @param items,family The indicators and their families.
#' @param names The names of `coef()` of the fit.
#' @param order The labelling.
#' @return A named vector in the order of `names`.
fmr_categorical_truth <- function(parameters, items, family, names, order) {
  logit <- parameters$logit[order] - parameters$logit[[order[[1L]]]]
  value <- function(name) {
    parts <- strsplit(name, ".", fixed = TRUE)[[1L]]
    profile <- if (identical(parts[[2L]], "shared")) order[[1L]] else
      order[[as.integer(sub("profile_", "", parts[[2L]]))]]
    switch(parts[[1L]],
           logit = logit[[as.integer(sub("profile_", "", parts[[2L]]))]],
           threshold = parameters$thresholds[[match(parts[[3L]], items)]][
             profile, as.integer(parts[[4L]])],
           intercept = parameters$thresholds[[match(parts[[3L]], items)]][profile, 1L],
           loading = parameters$loadings[profile, match(parts[[3L]], items)],
           log_factor_variance = log(parameters$variances[[profile]]),
           stop("no generating value for ", name))
  }
  stats::setNames(vapply(names, value, numeric(1)), names)
}

#' The recovery designs of the categorical factor mixtures
#'
#' Shared by test-fmm-categorical-reference.R (three seeds each) and
#' fixtures/make-fmm-categorical-simulated.R (seed 101, fitted by Latent GOLD).
#' @return A named list of designs: `label`, `vars`, `family`,
#'   `ordinal_model`, `arguments` (of `fmm()`) and `parameters` (the
#'   generating blocks, as `fmr_categorical_parameters()` returns them).
fmr_categorical_designs <- function() {
  items <- paste0("u", 1:8)
  # One row per profile; a binary indicator has one threshold.
  columns <- function(thresholds) {
    lapply(seq_len(ncol(thresholds)), function(item) thresholds[, item, drop = FALSE])
  }
  list(
    mixture_irt = list(
      label = "mixture IRT, 8 binary items, n = 3000",
      vars = items, family = rep("binary", 8L), ordinal_model = "adjacent",
      arguments = list(loadings = "varying", factor_variances = "varying", categorical = items),
      parameters = list(
        logit = c(0, 0),
        thresholds = columns(rbind(c(2, 2.3, 2.2, 1.8, -2, -2.1, -2, -2.1),
                                      c(-2, -2.1, -1.9, -2, 2, 1.9, 1.9, 1.8))),
        loadings = rbind(c(1, 1.2, 1.3, 0.9, 0.7, 0.6, 0.6, 0.7),
                         c(1, 0.5, 0.4, 0.4, 0.9, 0.9, 1, 0.8)),
        means = c(0, 0), variances = c(2.2, 2.8))),
    mixed_rasch = list(
      label = "mixed Rasch model, 8 binary items, n = 3000",
      vars = items, family = rep("binary", 8L), ordinal_model = "adjacent",
      arguments = list(loadings = "rasch", factor_variances = "varying", categorical = items),
      parameters = list(
        logit = c(0, log(0.6 / 0.4)),
        thresholds = columns(rbind(c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2),
                                      c(2, 1.5, 1, 0.5, 0, -0.5, -1, -1.5))),
        loadings = matrix(1, 2L, 8L), means = c(0, 0), variances = c(1.5, 0.8))),
    mixed_adjacent = list(
      label = "adjacent-category ordinal, binary and count indicators, n = 3000",
      vars = c("o1", "o2", "b1", "b2", "c1"),
      family = c("ordinal", "ordinal", "binary", "binary", "count"), ordinal_model = "adjacent",
      arguments = list(categorical = c("b1", "b2"), ordinal = c("o1", "o2"), count = "c1"),
      parameters = list(
        logit = c(0, log(0.6 / 0.4)),
        thresholds = list(rbind(c(-1, 0, 1), c(0, 1, 2)), rbind(c(0.5, 0, -0.5), c(-1, -0.5, 0.5)),
                          rbind(-1, 1), rbind(0.5, -0.5), rbind(0.2, 0.9)),
        loadings = rbind(c(1.2, 0.9, 1, 0.8, 0.4), c(1.2, 0.9, 1, 0.8, 0.4)),
        means = c(0, 0), variances = c(1, 1))),
    mixed_cumulative = list(
      label = "cumulative-logit ordinal, binary and count indicators, n = 3000",
      vars = c("o1", "o2", "b1", "b2", "c1"),
      family = c("ordinal", "ordinal", "binary", "binary", "count"), ordinal_model = "cumulative",
      arguments = list(categorical = c("b1", "b2"), ordinal = c("o1", "o2"), count = "c1",
                       ordinal_model = "cumulative"),
      parameters = list(
        logit = c(0, log(0.6 / 0.4)),
        thresholds = list(rbind(c(-1, 0, 1), c(0, 1, 2)),
                          rbind(c(-1.5, -0.5, 0.5), c(-0.5, 0.5, 1.5)),
                          rbind(-1, 1), rbind(0.5, -0.5), rbind(0.2, 0.9)),
        loadings = rbind(c(1.2, 0.9, 1, 0.8, 0.4), c(1.2, 0.9, 1, 0.8, 0.4)),
        means = c(0, 0), variances = c(1, 1))))
}

# ---- factor mixtures of continuous indicators, with and without a structural part

#' A matrix from a long table of one profile
#' @param table A data frame, one row per cell.
#' @param value The column of the values.
#' @param rows,columns The columns that name a cell's row and column
#'   (`columns = NULL`: one column).
#' @param row_names,column_names The matrix's row and column names.
#' @param fixed The value of a cell the table does not hold.
#' @return A numeric matrix.
fmr_matrix <- function(table, value, rows, columns = NULL, row_names, column_names = "value",
                       fixed = 0) {
  result <- matrix(fixed, length(row_names), length(column_names),
                   dimnames = list(row_names, column_names))
  if (nrow(table) == 0L) return(result)
  at <- cbind(match(table[[rows]], row_names),
              if (is.null(columns)) 1L else match(table[[columns]], column_names))
  stopifnot("every cell of the table is a cell of the matrix" = !anyNA(at))
  result[at] <- table[[value]]
  result
}

#' Mean and covariance of the indicators in one profile of a linear factor model
#'
#' `y = nu + Lambda eta + K x + e`, `eta = alpha + B eta + Gamma x + zeta`,
#' `e ~ N(0, diag(theta))`, `zeta ~ N(0, Psi)`: with `G = Lambda (I - B)^-1`,
#' `E(y | x) = nu + G alpha + (K + G Gamma) x` and `Var(y | x) = G Psi G' +
#' diag(theta)`.
#' @param part A list with `nu`, `lambda` (indicators by factors), `theta`,
#'   `alpha`, `psi` and, for a structural model, `beta` (factors by factors),
#'   `gamma` (factors by covariates) and `kappa` (indicators by covariates).
#' @param x `NULL`, or the rows-by-covariates matrix.
#' @return A list with `mean` (a vector, or rows by indicators with `x`) and
#'   `covariance`.
fmr_factor_moments <- function(part, x = NULL) {
  q <- ncol(part$lambda)
  reduced <- part$lambda %*% solve(diag(q) - (if (is.null(part$beta)) matrix(0, q, q) else part$beta))
  centre <- drop(part$nu + reduced %*% part$alpha)
  covariance <- reduced %*% part$psi %*% t(reduced) + diag(part$theta, length(part$theta))
  if (is.null(x)) return(list(mean = centre, covariance = covariance))
  slopes <- part$kappa + reduced %*% part$gamma
  list(mean = sweep(x %*% t(slopes), 2L, centre, "+"), covariance = covariance)
}

#' Log likelihood and posteriors of a mixture of multivariate normals, dense covariances
#' @param y Rows by indicators; `NA` is missing.
#' @param prior The profiles' probabilities: one per profile, or rows by
#'   profiles.
#' @param moments One `fmr_factor_moments()` result per profile.
#' @return A list: `log_likelihood` and `posteriors` (rows by profiles).
fmr_normal_mixture <- function(y, prior, moments) {
  stopifnot("`y` must be a numeric matrix" = is.matrix(y) && is.numeric(y))
  if (!is.matrix(prior)) prior <- matrix(prior, nrow(y), length(prior), byrow = TRUE)
  joint <- vapply(seq_along(moments), function(profile) {
    centre <- moments[[profile]]$mean
    residual <- if (is.matrix(centre)) y - centre else sweep(y, 2L, centre)
    prior[, profile] * exp(fmr_log_normal(residual, rep(0, ncol(y)),
                                          moments[[profile]]$covariance))
  }, numeric(nrow(y)))
  list(log_likelihood = sum(log(rowSums(joint))), posteriors = joint / rowSums(joint))
}

#' Probabilities of the profiles from a multinomial logit
#' @param logit Profiles by terms: the intercept, then one slope per column of
#'   `z`; the reference profile's row is zero.
#' @param z `NULL`, or the rows-by-covariates matrix.
#' @param n Number of rows.
#' @return Rows by profiles.
fmr_membership <- function(logit, z = NULL, n) {
  linear <- cbind(rep(1, n), z) %*% t(logit)
  exp(linear) / rowSums(exp(linear))
}

#' Draw a factor mixture of continuous indicators from its definition
#'
#' The covariates are independent standard normal draws; the profile follows
#' the multinomial logit of `fmr_membership()`; then `zeta`, `eta = (I -
#' B)^-1 (alpha + Gamma x + zeta)`, `e` and `y = nu + Lambda eta + K x + e`.
#' @param n Number of rows.
#' @param parts One list per profile, as `fmr_factor_moments()` reads it.
#' @param logit Profiles by terms (intercept, then the membership covariates).
#' @param covariates Names of the covariates `x` (columns of `gamma` and
#'   `kappa`).
#' @param membership Names of the membership covariates, among `covariates`.
#' @param seed Seed of the draw.
#' @return A data frame: `y1`, ..., then the covariates; the drawn profiles are
#'   its attribute `profile`.
fmr_simulate_factor_mixture <- function(n, parts, logit, covariates = character(),
                                        membership = character(), seed) {
  set.seed(seed)
  d <- length(parts[[1L]]$nu)
  q <- ncol(parts[[1L]]$lambda)
  x <- matrix(stats::rnorm(n * length(covariates)), n, length(covariates),
              dimnames = list(NULL, covariates))
  probability <- fmr_membership(logit, x[, membership, drop = FALSE], n)
  profile <- 1L + rowSums(stats::runif(n) > t(apply(probability, 1L, cumsum))[
    , -ncol(probability), drop = FALSE])
  y <- matrix(NA_real_, n, d)
  invisible(lapply(seq_along(parts), function(k) {
    part <- parts[[k]]
    rows <- which(profile == k)
    zeta <- matrix(stats::rnorm(length(rows) * q), length(rows), q) %*% chol(part$psi)
    structural <- if (length(covariates) > 0L) x[rows, , drop = FALSE] %*% t(part$gamma) else 0
    beta <- if (is.null(part$beta)) matrix(0, q, q) else part$beta
    eta <- (sweep(zeta + structural, 2L, part$alpha, "+")) %*% t(solve(diag(q) - beta))
    direct <- if (length(covariates) > 0L) x[rows, , drop = FALSE] %*% t(part$kappa) else 0
    noise <- matrix(stats::rnorm(length(rows) * d, 0, rep(sqrt(part$theta), each = length(rows))),
                    length(rows), d)
    y[rows, ] <<- sweep(eta %*% t(part$lambda) + direct + noise, 2L, part$nu, "+")
  }))
  data <- as.data.frame(y)
  names(data) <- sprintf("y%d", seq_len(d))
  data <- cbind(data, as.data.frame(x))
  attr(data, "profile") <- profile
  data
}

#' The parts of each profile of a factor mixture, read from the fit's tables
#' @param tables A named list of data frames, as `as.data.frame(fit, what = )`
#'   returns them: `loadings` (profile, indicator, factor, loading),
#'   `intercepts` (profile, indicator, intercept), `unique_variances`
#'   (profile, indicator, unique_variance), `factor_means` (profile, factor,
#'   mean), `factor_covariances` (profile, factor, with, covariance) and, for
#'   a structural model, `factor_regressions` (profile, factor, predictor,
#'   estimate) and `direct_effects` (profile, indicator, covariate, estimate).
#' @param vars,covariates The indicators and the covariates.
#' @return One list per profile, as `fmr_factor_moments()` reads it.
fmr_parts_from_tables <- function(tables, vars, covariates = character()) {
  factors <- unique(tables$loadings$factor)
  of <- function(table, profile) {
    if (is.null(table)) return(data.frame())
    table[table$profile == profile, , drop = FALSE]
  }
  lapply(sort(unique(tables$loadings$profile)), function(profile) {
    covariance <- of(tables$factor_covariances, profile)
    psi <- fmr_matrix(covariance, "covariance", "factor", "with", factors, factors)
    # The table holds each pair once; the other triangle is its mirror.
    psi <- psi + t(psi) - diag(diag(psi), nrow(psi))
    regressions <- of(tables$factor_regressions, profile)
    among <- regressions$predictor %in% factors
    list(
      nu = fmr_matrix(of(tables$intercepts, profile), "intercept", "indicator",
                      row_names = vars)[, 1L],
      lambda = fmr_matrix(of(tables$loadings, profile), "loading", "indicator", "factor", vars,
                          factors),
      theta = fmr_matrix(of(tables$unique_variances, profile), "unique_variance", "indicator",
                         row_names = vars)[, 1L],
      alpha = fmr_matrix(of(tables$factor_means, profile), "mean", "factor",
                         row_names = factors)[, 1L],
      psi = psi,
      beta = fmr_matrix(regressions[among, , drop = FALSE], "estimate", "factor", "predictor",
                        factors, factors),
      gamma = fmr_matrix(regressions[!among, , drop = FALSE], "estimate", "factor", "predictor",
                         factors, covariates),
      kappa = fmr_matrix(of(tables$direct_effects, profile), "estimate", "indicator",
                         "covariate", vars, covariates))
  })
}

#' The generating parts of a factor mixture under another labelling
#'
#' Fitted profile i is generating profile `order[i]`. With intercepts shared
#' by the profiles the first profile is the reference (factor means zero):
#' its implied factor mean moves into the intercepts, `nu' = nu + Lambda (I -
#' B_r)^-1 alpha_r`, and every profile keeps its mean of the indicators with
#' `alpha_k' = (I - B_k) ((I - B_k)^-1 alpha_k - (I - B_r)^-1 alpha_r)`.
#' @param parts One list per generating profile.
#' @param order The labelling.
#' @param equal_intercepts Whether the model shares the intercepts.
#' @return One list per fitted profile.
fmr_relabel_parts <- function(parts, order, equal_intercepts) {
  moved <- parts[order]
  if (!equal_intercepts) return(moved)
  q <- ncol(moved[[1L]]$lambda)
  reduced <- function(part) {
    solve(diag(q) - (if (is.null(part$beta)) matrix(0, q, q) else part$beta))
  }
  reference <- drop(reduced(moved[[1L]]) %*% moved[[1L]]$alpha)
  lapply(moved, function(part) {
    part$nu <- drop(part$nu + part$lambda %*% reference)
    part$alpha <- drop(solve(reduced(part)) %*% (reduced(part) %*% part$alpha - reference))
    part
  })
}

#' Generating values of a structural factor mixture, one per row of its coefficients table
#'
#' The table names a parameter by `parameter`, `outcome` (`shared`, a profile,
#' or for a class logit the profile it is of) and `term` (an indicator, a
#' factor, or two names joined by a colon). The class logits are against the
#' last fitted profile.
#' @param coefficients `as.data.frame(fit)`: `parameter`, `outcome`, `term`.
#' @param parts One list per fitted profile (`fmr_relabel_parts()`), matrices
#'   with dimnames.
#' @param logit Fitted profiles by terms, named, against the last profile.
#' @return One value per row of `coefficients`.
fmr_structural_truth <- function(coefficients, parts, logit) {
  vapply(seq_len(nrow(coefficients)), function(row) {
    parameter <- coefficients$parameter[[row]]
    outcome <- coefficients$outcome[[row]]
    term <- strsplit(coefficients$term[[row]], ":", fixed = TRUE)[[1L]]
    profile <- if (identical(outcome, "shared")) 1L else as.integer(sub("profile_", "", outcome))
    part <- parts[[profile]]
    switch(parameter,
           logit = logit[profile, term],
           intercept = part$nu[[term]],
           loading = part$lambda[term[[1L]], term[[2L]]],
           unique_variance = part$theta[[term]],
           factor_mean = part$alpha[[term]],
           factor_covariance = part$psi[term[[1L]], term[[2L]]],
           factor_regression = if (term[[2L]] %in% colnames(part$gamma)) {
             part$gamma[term[[1L]], term[[2L]]]
           } else part$beta[term[[1L]], term[[2L]]],
           direct_effect = part$kappa[term[[1L]], term[[2L]]],
           stop("no generating value for ", parameter))
  }, numeric(1))
}

#' One profile's generating parts, with the names the tables use
#' @param vars,factors,covariates Names of the indicators, factors and
#'   covariates.
#' @param nu,theta One value per indicator.
#' @param lambda Indicators by factors.
#' @param alpha One value per factor.
#' @param psi Factors by factors.
#' @param beta Factors by factors (regressions among the factors), or `NULL`.
#' @param gamma Factors by covariates, or `NULL` for none.
#' @param kappa Indicators by covariates, or `NULL` for none.
#' @return A list, as `fmr_factor_moments()` reads it.
fmr_named_part <- function(vars, factors, covariates = character(), nu, lambda, theta, alpha,
                           psi, beta = NULL, gamma = NULL, kappa = NULL) {
  shaped <- function(values, rows, columns) {
    matrix(if (is.null(values)) 0 else values, length(rows), length(columns),
           dimnames = list(rows, columns))
  }
  list(nu = stats::setNames(nu, vars), lambda = shaped(lambda, vars, factors),
       theta = stats::setNames(theta, vars), alpha = stats::setNames(alpha, factors),
       psi = shaped(psi, factors, factors), beta = shaped(beta, factors, factors),
       gamma = shaped(gamma, factors, covariates), kappa = shaped(kappa, vars, covariates))
}

# ---- categorical factor mixtures with several factors ----------------------

#' The parameters of a categorical factor mixture of several factors, from `coef()`
#'
#' A parameter that `coef()` does not name is fixed at the value the model's
#' statement gives it: a loading at `fixed_loadings`, a factor mean at zero,
#' a log factor variance at zero (variance one), a factor covariance at zero.
#' @param coefficients `coef()` of the fit.
#' @param items The indicators.
#' @param family `"binary"`, `"ordinal"` or `"count"` per indicator.
#' @param n_cuts Thresholds per indicator (one for a count).
#' @param n_profiles Number of profiles.
#' @param factors The factors' names.
#' @param fixed_loadings Indicators by factors: the value of a loading the
#'   model fixes (0 or 1), `NA` where it is estimated.
#' @return A list: `logit`, `thresholds` (per indicator, profiles by cuts),
#'   `loadings` (per profile, indicators by factors), `means` and
#'   `covariances` (per profile).
fmr_multifactor_parameters <- function(coefficients, items, family, n_cuts, n_profiles, factors,
                                       fixed_loadings) {
  profiles <- sprintf("profile_%d", seq_len(n_profiles))
  held <- function(pattern, profile, fixed) {
    fmr_value(coefficients, sprintf(pattern, profile),
              fmr_value(coefficients, sprintf(pattern, "shared"), fixed))
  }
  thresholds <- lapply(seq_along(items), function(item) {
    values <- vapply(profiles, function(profile) {
      vapply(seq_len(n_cuts[[item]]), function(cut) {
        pattern <- if (identical(family[[item]], "count")) {
          paste0("intercept.%s.", items[[item]])
        } else paste0("threshold.%s.", items[[item]], ".", cut)
        held(pattern, profile, NA_real_)
      }, numeric(1))
    }, numeric(n_cuts[[item]]))
    matrix(t(matrix(values, n_cuts[[item]], n_profiles)), n_profiles, n_cuts[[item]])
  })
  stopifnot("every threshold and intercept was found in coef()" = !anyNA(unlist(thresholds)))
  q <- length(factors)
  loadings <- lapply(profiles, function(profile) {
    values <- vapply(seq_len(q), function(a) {
      vapply(seq_along(items), function(item) {
        held(paste0("loading.%s.", items[[item]], ".", factors[[a]]), profile,
             fixed_loadings[item, a])
      }, numeric(1))
    }, numeric(length(items)))
    matrix(values, length(items), q)
  })
  stopifnot("every free loading was found in coef()" = !anyNA(unlist(loadings)))
  covariances <- lapply(profiles, function(profile) {
    covariance <- diag(vapply(factors, function(factor) {
      exp(held(paste0("log_factor_variance.%s.", factor), profile, 0))
    }, numeric(1)), q)
    pairs <- which(lower.tri(covariance), arr.ind = TRUE)
    Reduce(function(current, pair) {
      value <- held(paste0("factor_covariance.%s.", factors[[pairs[pair, 1L]]], ".",
                           factors[[pairs[pair, 2L]]]), profile, 0)
      current[pairs[pair, 1L], pairs[pair, 2L]] <- value
      current[pairs[pair, 2L], pairs[pair, 1L]] <- value
      current
    }, seq_len(nrow(pairs)), covariance)
  })
  list(logit = vapply(profiles, function(profile) {
         fmr_value(coefficients, sprintf("logit.%s", profile), 0)
       }, 0),
       thresholds = thresholds, loadings = loadings,
       means = lapply(profiles, function(profile) {
         vapply(factors, function(factor) {
           fmr_value(coefficients, sprintf("factor_mean.%s.%s", profile, factor), 0)
         }, numeric(1))
       }),
       covariances = covariances)
}

#' Marginal likelihood of a categorical factor mixture of several factors
#'
#' `L_i = sum_k pi_k int N_q(f; alpha_k, Psi_k) prod_j p(u_ij | lambda_kj' f, k) df`,
#' the integral a product of Gauss-Hermite rules at `alpha_k + S z`, `S` the
#' symmetric square root of `Psi_k` (by its eigenvectors): a fixed rule at
#' the factors' own distribution, the same for every row, with no adaptive
#' placement. The distinct rows are integrated once, in blocks.
#' @param codes Rows by indicators: category codes from 1, or counts.
#' @param parameters Result of `fmr_multifactor_parameters()`.
#' @param family,ordinal_model As for `fmr_response_probability()`.
#' @param n_nodes Nodes per factor.
#' @return A list: `log_likelihood`, `posteriors` (rows by profiles) and
#'   `factor_means` (rows by factors: the posterior means of the factors).
fmr_multifactor_likelihood <- function(codes, parameters, family, ordinal_model = "adjacent",
                                       n_nodes = 81L) {
  stopifnot("`codes` must be a numeric matrix" = is.matrix(codes) && is.numeric(codes),
            "one family per indicator" = length(family) == ncol(codes))
  q <- length(parameters$means[[1L]])
  rule <- fmr_gauss_hermite(n_nodes)
  grid <- as.matrix(expand.grid(rep(list(rule$nodes), q)))
  weight <- apply(as.matrix(expand.grid(rep(list(rule$weights), q))), 1L, prod)
  label <- apply(codes, 1L, paste, collapse = " ")
  distinct <- codes[!duplicated(label), , drop = FALSE]
  row_of <- match(label, label[!duplicated(label)])
  prior <- exp(parameters$logit) / sum(exp(parameters$logit))
  blocks <- split(seq_len(nrow(distinct)),
                  (seq_len(nrow(distinct)) - 1L) %/% max(1L, 2e6 %/% nrow(grid)))
  per_profile <- lapply(seq_along(prior), function(profile) {
    spectrum <- eigen(parameters$covariances[[profile]], symmetric = TRUE)
    root <- spectrum$vectors %*% (sqrt(pmax(spectrum$values, 0)) * t(spectrum$vectors))
    f <- sweep(grid %*% root, 2L, parameters$means[[profile]], "+")
    linear <- f %*% t(parameters$loadings[[profile]])
    pieces <- lapply(blocks, function(rows) {
      at_nodes <- Reduce(`*`, lapply(seq_len(ncol(codes)), function(item) {
        fmr_response_probability(distinct[rows, item], linear[, item], family[[item]],
                                 ordinal_model, 1,
                                 parameters$thresholds[[item]][profile, ])
      }))
      cbind(drop(at_nodes %*% weight), at_nodes %*% (weight * f))
    })
    prior[[profile]] * do.call(rbind, pieces)
  })
  joint <- vapply(per_profile, function(block) block[, 1L], numeric(nrow(distinct)))
  joint <- matrix(joint, nrow(distinct))
  total <- rowSums(joint)
  moments <- Reduce(`+`, lapply(per_profile, function(block) block[, -1L, drop = FALSE])) / total
  list(log_likelihood = sum(log(total)[row_of]),
       posteriors = (joint / total)[row_of, , drop = FALSE],
       factor_means = moments[row_of, , drop = FALSE])
}
