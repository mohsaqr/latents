# Two-level factor mixtures of continuous indicators with direct effects of
# covariates on the indicators and with several factors of the person: the
# designs, the generator and the likelihood of
# test-two-level-factor-mixture-direct.R and
# test-two-level-factor-mixture-rotation.R, written from the model's
# definition. Nothing here calls a private function of latents: a model is
# described by the names coef() gives its parameters.
#
# Person i of cluster j, profile k, class of clusters g:
#   y = intercept_kg + K_k x_ij + loading.between (factor_mean_k + b_j)
#       + Lambda (factor_regression.within x_ij + eta_ij) + e_ij,
#   eta ~ N(0, Psi_k), e ~ N(0, diag(unique_k)), b_j ~ N(0, factor_sd.between^2),
#   logit P(k) = logit_k + sum_p logit_kp z_p + logit_effect_k u_j, u_j ~ N(0, 1),
#   logit P(g) = logit_g.
# One factor: Lambda = (1, loading.within), Psi = exp(log_factor_variance).
# Several: the first rows of Lambda are the identity, and Psi = L L' with the
# lower triangle of L in factor_cholesky.within, its diagonal as logarithms.

#' The parameters of one design in matrices, read from coef() by name
#' @param coefficients A named vector, as coef() returns it.
#' @param design One of `tlf_designs()`.
#' @return A list: `prior` (profiles by terms, the intercept first), `group`,
#'   `slope`, `alpha`, `within` (indicators by factors), `between`, `psi` (a
#'   list of matrices, one per profile), `sd`, `beta`, `unique` (profiles by
#'   indicators), `nu` (profiles by classes by indicators) and `direct`
#'   (profiles by indicators by covariates).
tlf_parameters <- function(coefficients, design) {
  k <- design$n_profiles
  g <- design$n_group_classes
  vars <- design$vars
  d <- length(vars)
  q <- design$n_factors
  value <- function(names, fixed = 0) {
    found <- intersect(names, names(coefficients))
    if (length(found) == 0L) fixed else coefficients[[found[[1L]]]]
  }
  profile <- sprintf("profile_%d", seq_len(k))
  group <- sprintf("group_class_%d", seq_len(g))
  factor <- g == 1L
  within <- if (q == 1L) {
    matrix(c(1, vapply(vars[-1L], \(name) value(sprintf("loading.within.%s", name)), 1)), d, 1L)
  } else {
    rbind(diag(q), t(vapply(vars[-seq_len(q)], function(name) {
      vapply(seq_len(q), \(f) value(sprintf("loading.within.factor_%d.%s", f, name)), 1)
    }, numeric(q))))
  }
  pairs <- which(lower.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  psi <- lapply(profile, function(one) {
    if (q == 1L) {
      return(matrix(exp(value(c(sprintf("log_factor_variance.within.%s", one),
                                "log_factor_variance.within")))))
    }
    entries <- vapply(seq_len(nrow(pairs)), function(pair) {
      entry <- sprintf("%d.%d", pairs[pair, 1L], pairs[pair, 2L])
      found <- value(c(sprintf("factor_cholesky.within.%s.%s", one, entry),
                       sprintf("factor_cholesky.within.%s", entry)))
      if (pairs[pair, 1L] == pairs[pair, 2L]) exp(found) else found
    }, numeric(1))
    lower <- matrix(0, q, q)
    lower[pairs] <- entries
    tcrossprod(lower)
  })
  covariates <- design$direct_covariates
  list(
    prior = do.call(rbind, lapply(profile, function(one) {
      c(value(sprintf("logit.%s", one)),
        vapply(design$member, \(name) value(sprintf("logit.%s.%s", one, name)), 1))
    })),
    group = vapply(group, \(one) value(sprintf("logit.%s", one)), 1, USE.NAMES = FALSE),
    slope = vapply(profile, \(one) value(sprintf("logit_effect.%s", one)), 1, USE.NAMES = FALSE),
    alpha = vapply(profile, \(one) value(sprintf("factor_mean.%s", one)), 1, USE.NAMES = FALSE),
    within = within,
    between = if (factor) {
      c(1, vapply(vars[-1L], \(name) value(sprintf("loading.between.%s", name)), 1))
    } else numeric(d),
    psi = psi, sd = value("factor_sd.between"),
    beta = vapply(design$within, \(name) value(sprintf("factor_regression.within.%s", name)), 1),
    unique = do.call(rbind, lapply(profile, function(one) {
      vapply(vars, function(name) {
        exp(value(c(sprintf("log_unique_variance.%s.%s", one, name),
                    sprintf("log_unique_variance.%s", name))))
      }, numeric(1), USE.NAMES = FALSE)
    })),
    nu = array(unlist(lapply(vars, function(name) lapply(group, function(class) {
      vapply(profile, function(one) {
        value(c(sprintf("intercept.%s.%s.%s", one, class, name),
                sprintf("intercept.%s.%s", one, name), sprintf("intercept.%s", name)))
      }, numeric(1))
    }))), c(k, g, d)),
    direct = array(as.numeric(unlist(lapply(covariates, function(covariate) lapply(vars, function(name) {
      vapply(profile, function(one) {
        value(c(sprintf("direct_effect.%s.%s.%s", one, name, covariate),
                sprintf("direct_effect.%s.%s", name, covariate)))
      }, numeric(1))
    })))), c(k, d, length(covariates))))
}

#' The mean of every person's indicators in a profile and class, at a cluster effect of zero
tlf_mean <- function(data, p, design, profile, group) {
  n <- nrow(data)
  d <- length(design$vars)
  mean <- matrix(p$nu[profile, group, ] + p$between * p$alpha[[profile]], n, d, byrow = TRUE)
  covariates <- design$direct_covariates
  if (length(covariates) > 0L) {
    mean <- mean + as.matrix(data[covariates]) %*%
      t(matrix(p$direct[profile, , ], d, length(covariates)))
  }
  if (length(design$within) > 0L) {
    mean <- mean + tcrossprod(drop(as.matrix(data[design$within]) %*% p$beta), p$within[, 1L])
  }
  mean
}

#' The log likelihood from the model's definition
#'
#' The normal density of a person's indicators with its dense covariance
#' matrix; Gauss-Hermite sums for the cluster factor and the logit effect.
#' @param data The data, with `cluster`.
#' @param coefficients As coef() returns them.
#' @param design One of `tlf_designs()`.
#' @param n_nodes Nodes of the two sums.
#' @param rotated `NULL`, or a list with `loadings` (indicators by factors)
#'   and `covariances` (one matrix per profile): the loadings and covariances
#'   of the factors of the person, in place of those of `coefficients`.
#' @return One number.
tlf_log_likelihood <- function(data, coefficients, design, n_nodes = c(factor = 81L, logit = 48L),
                               rotated = NULL) {
  p <- tlf_parameters(coefficients, design)
  y <- as.matrix(data[design$vars])
  k <- design$n_profiles
  factor <- design$n_group_classes == 1L
  none <- list(nodes = 0, weights = 1)
  level <- if (factor) fmr_gauss_hermite(n_nodes[["factor"]]) else none
  effect <- if (factor && k > 1L) fmr_gauss_hermite(n_nodes[["logit"]]) else none
  # Persons by nodes of the cluster factor.
  density <- function(profile, group) {
    lambda <- rotated$loadings %||% p$within
    psi <- if (is.null(rotated)) p$psi[[profile]] else rotated$covariances[[profile]]
    covariance <- lambda %*% psi %*% t(lambda) + diag(p$unique[profile, ])
    residual <- y - tlf_mean(data, p, design, profile, group)
    vapply(level$nodes, function(node) {
      exp(fmr_log_normal(residual, p$sd * node * p$between, covariance))
    }, numeric(nrow(data)))
  }
  softmax <- function(linear) exp(linear - fmr_log_sum_exp(linear))
  prior <- function(node) softmax(cbind(1, as.matrix(data[design$member])) %*% t(p$prior) +
                                    rep(p$slope * node, each = nrow(data)))
  by_group <- lapply(seq_len(design$n_group_classes), function(group) {
    cells <- lapply(seq_len(k), density, group = group)
    do.call(cbind, lapply(seq_along(effect$nodes), function(m) {
      share <- prior(effect$nodes[[m]])
      mixed <- Reduce(`+`, lapply(seq_len(k), \(profile) cells[[profile]] * share[, profile]))
      sweep(rowsum(log(mixed), data$cluster), 2L,
            log(level$weights) + log(effect$weights[[m]]), "+")
    }))
  })
  if (factor) return(sum(fmr_log_sum_exp(by_group[[1L]])))
  sum(fmr_log_sum_exp(do.call(cbind, by_group) + rep(log(softmax(t(p$group))),
                                                     each = nrow(by_group[[1L]]))))
}

#' The log likelihood of one profile with a cluster factor, without any sum
#'
#' The indicators of a cluster are jointly normal: the covariance of two
#' persons' indicators is that of the cluster's part, and a person's own has
#' the persons' part as well.
#' @param data,coefficients,design As for `tlf_log_likelihood()`.
#' @param between_residual A variance of every indicator among clusters
#'   beside the cluster factor; the model has none.
#' @return One number.
tlf_dense_log_likelihood <- function(data, coefficients, design, between_residual = 0) {
  stopifnot("one profile, a cluster factor" = design$n_profiles == 1L &&
              design$n_group_classes == 1L)
  p <- tlf_parameters(coefficients, design)
  d <- length(design$vars)
  persons <- p$within %*% p$psi[[1L]] %*% t(p$within) + diag(p$unique[1L, ])
  clusters <- p$sd^2 * tcrossprod(p$between) + diag(between_residual, d)
  sum(vapply(split(data, data$cluster), function(rows) {
    n <- nrow(rows)
    apart <- as.vector(t(as.matrix(rows[design$vars])) - p$nu[1L, 1L, ])
    covariance <- kronecker(diag(n), persons) + kronecker(matrix(1, n, n), clusters)
    -0.5 * (length(apart) * log(2 * pi) +
              as.numeric(determinant(covariance, logarithm = TRUE)$modulus) +
              sum(apart * solve(covariance, apart)))
  }, numeric(1)))
}

#' The rotated loadings and factor covariances of a fit, from its tables
#' @param fit A rotated fit of fmm(cluster = ).
#' @return A list with `loadings` and `covariances`, one matrix per profile.
tlf_rotated <- function(fit) {
  loadings <- get_results(fit, "loadings")
  loadings <- loadings[loadings$level == "within", ]
  variances <- get_results(fit, "factor_variances")
  variances <- variances[variances$level == "within", ]
  covariances <- get_results(fit, "factor_covariances")
  q <- length(unique(loadings$factor))
  profiles <- if (all(is.na(variances$profile))) NA else sort(unique(variances$profile))
  one <- function(profile) {
    chosen <- function(table) table[is.na(profile) | table$profile %in% profile, ]
    found <- diag(chosen(variances)$variance, q)
    found[lower.tri(found)] <- chosen(covariances)$covariance
    found[upper.tri(found)] <- t(found)[upper.tri(found)]
    found
  }
  list(loadings = matrix(loadings$loading, ncol = q),
       covariances = lapply(rep_len(profiles, fit$n_profiles), one))
}

#' One data set of a design
#' @param design One of `tlf_designs()`.
#' @param n_clusters,cluster_size,seed Its size and the seed.
#' @return A data frame: `cluster`, the covariates `x` (persons) and `w`
#'   (clusters), and the indicators.
tlf_simulate <- function(design, n_clusters = design$n_clusters,
                         cluster_size = design$cluster_size, seed = design$seed) {
  set.seed(seed)
  p <- tlf_parameters(design$truth, design)
  n <- n_clusters * cluster_size
  d <- length(design$vars)
  q <- design$n_factors
  cluster <- rep(seq_len(n_clusters), each = cluster_size)
  data <- data.frame(cluster = cluster, x = round(stats::rnorm(n, 0.5), 4),
                     w = round(stats::rnorm(n_clusters, 1), 4)[cluster])
  draw <- function(probability) {
    if (ncol(probability) == 1L) return(rep(1L, nrow(probability)))
    1L + rowSums(stats::runif(nrow(probability)) > t(apply(probability, 1L, cumsum)))
  }
  softmax <- function(linear) exp(linear - fmr_log_sum_exp(linear))
  group <- draw(matrix(softmax(t(p$group)), n_clusters, design$n_group_classes, byrow = TRUE))
  effect <- stats::rnorm(n_clusters)
  profile <- draw(softmax(cbind(1, as.matrix(data[design$member])) %*% t(p$prior) +
                            outer(effect[cluster], p$slope)))
  level <- stats::rnorm(n_clusters, sd = p$sd)[cluster]
  values <- matrix(0, n, d)
  invisible(lapply(seq_len(design$n_profiles), function(one) {
    invisible(lapply(seq_len(design$n_group_classes), function(class) {
      rows <- which(profile == one & group[cluster] == class)
      if (length(rows) == 0L) return(NULL)
      eta <- matrix(stats::rnorm(length(rows) * q), length(rows), q) %*% chol(p$psi[[one]])
      values[rows, ] <<- tlf_mean(data[rows, , drop = FALSE], p, design, one, class) +
        outer(level[rows], p$between) + tcrossprod(eta, p$within) +
        matrix(stats::rnorm(length(rows) * d), length(rows), d) *
          rep(sqrt(p$unique[one, ]), each = length(rows))
    }))
  }))
  cbind(data, stats::setNames(as.data.frame(round(values, 5)), design$vars))
}

#' The arguments of fmm() for a design
tlf_arguments <- function(design) {
  list(vars = design$vars, n_profiles = design$n_profiles, n_factors = design$n_factors,
       cluster = "cluster", n_group_classes = design$n_group_classes,
       intercepts = design$intercepts, factor_variances = design$factor_variances,
       profile_covariates = design$member,
       factor_regressions = if (length(design$within) > 0L) {
         sprintf("factor_1 ~ %s", design$within)
       } else character(),
       direct_effects = design$direct)
}

#' Fit a design
tlf_fit <- function(data, design, ...) do.call(fmm, c(list(data), tlf_arguments(design), list(...)))

#' The designs, small enough for Mplus
#' @return A named list; `truth` holds the generating values under the names
#'   of coef(), and `kit` says which test a design belongs to.
tlf_designs <- function() {
  design <- function(kit, vars, truth, n_profiles = 2L, n_factors = 1L, n_group_classes = 1L,
                     intercepts = "varying", factor_variances = "equal", direct = character(),
                     member = character(), within = character(), n_clusters = 60L,
                     cluster_size = 10L, seed = 21L) {
    terms <- if (is.list(direct)) names(direct) else direct
    list(kit = kit, vars = vars, truth = truth, n_profiles = n_profiles, n_factors = n_factors,
         n_group_classes = n_group_classes, intercepts = intercepts,
         factor_variances = factor_variances, direct = direct,
         direct_covariates = unique(trimws(sub(".*~", "", terms))), member = member,
         within = within, n_clusters = n_clusters, cluster_size = cluster_size, seed = seed)
  }
  named <- function(names, values) stats::setNames(rep_len(values, length(names)), names)
  y <- paste0("y", 1:4)
  six <- paste0("y", 1:6)
  factor <- c(logit.profile_2 = -0.6, logit_effect.profile_2 = 0.9)
  classes <- c(logit.profile_2 = -0.6, logit.group_class_2 = -0.5)
  one_factor <- c(named(sprintf("loading.within.%s", y[-1L]), c(0.8, 0.9, 0.7)),
                  log_factor_variance.within = log(0.5),
                  named(sprintf("log_unique_variance.%s", y), log(c(0.4, 0.5, 0.45, 0.5))))
  between <- function(vars, values) {
    c(named(sprintf("loading.between.%s", vars[-1L]), values), factor_sd.between = 0.6)
  }
  by_profile <- function(vars, first, second) {
    c(named(sprintf("intercept.profile_1.%s", vars), first),
      named(sprintf("intercept.profile_2.%s", vars), second))
  }
  by_cell <- function(vars, cells) {
    unlist(Map(function(values, cell) named(sprintf("intercept.%s.%s", cell, vars), values),
               cells, c("profile_1.group_class_1", "profile_2.group_class_1",
                        "profile_1.group_class_2", "profile_2.group_class_2")))
  }
  two_factors <- c(
    named(sprintf("loading.within.factor_1.%s", six[-(1:2)]), c(0.8, 0.1, 0.6, 0)),
    named(sprintf("loading.within.factor_2.%s", six[-(1:2)]), c(0.1, 0.9, 0.5, 0.8)),
    named(sprintf("log_unique_variance.%s", six), log(c(0.4, 0.5, 0.45, 0.5, 0.4, 0.5))))
  triangle <- function(tag, psi) {
    lower <- t(chol(psi))
    named(sprintf("factor_cholesky.within.%s%s", tag, c("1.1", "2.1", "2.2")),
          c(log(lower[1, 1]), lower[2, 1], log(lower[2, 2])))
  }
  psi <- matrix(c(0.8, 0.25, 0.25, 0.6), 2L)
  list(
    # Direct effects, one the same in both profiles and one of its own in each.
    direct_factor = design("direct", y, c(
      factor, by_profile(y, 0, c(2.2, 1.9, 2.1, 1.8)), one_factor, between(y, c(0.9, 0.8, 1.1)),
      direct_effect.y2.x = 0.4, direct_effect.profile_1.y4.x = -0.3,
      direct_effect.profile_2.y4.x = 0.5),
      direct = list("y2 ~ x" = "equal", "y4 ~ x" = "varying")),
    # Intercepts equal across profiles beside effects that differ, and the
    # covariate predicting the factor and the profile as well.
    direct_equal = design("direct", y, c(
      factor, logit.profile_2.x = 0.6, named(sprintf("intercept.%s", y), c(0.2, 0, -0.1, 0.1)),
      factor_mean.profile_2 = 2.6, one_factor, between(y, c(0.9, 0.8, 1.1)),
      factor_regression.within.x = 0.5, direct_effect.profile_1.y3.x = -0.4,
      direct_effect.profile_2.y3.x = 0.3),
      intercepts = "equal", direct = list("y3 ~ x" = "varying"), member = "x", within = "x"),
    # Classes of clusters; a covariate of the clusters with a direct effect.
    direct_classes = design("direct", y, c(
      classes, by_cell(y, list(0, c(2.5, 2.2, 2.4, 2), c(1.5, 0, 1.3, 0),
                               c(2.5, -1.5, 2.2, -1.3))), one_factor,
      direct_effect.y1.w = 0.4, direct_effect.profile_1.y3.x = -0.3,
      direct_effect.profile_2.y3.x = 0.5), n_group_classes = 2L,
      direct = list("y1 ~ w" = "equal", "y3 ~ x" = "varying")),
    # Two factors of the person: one profile, a cluster factor.
    factors_single = design("rotation", six, c(
      named(sprintf("intercept.profile_1.%s", six), c(0.2, 0, -0.1, 0.1, 0.3, -0.2)), two_factors,
      between(six, c(0.9, 0.8, 1.1, 0.7, 1)), triangle("", psi)),
      n_profiles = 1L, n_factors = 2L, n_clusters = 80L),
    # Two profiles and a cluster factor, with a direct effect.
    factors_factor = design("rotation", six, c(
      factor, by_profile(six, 0, c(2.2, 1.9, 2.1, 1.8, 2, 2.3)), two_factors,
      between(six, c(0.9, 0.8, 1.1, 0.7, 1)), triangle("", psi), direct_effect.y5.x = 0.4),
      n_factors = 2L, direct = "y5 ~ x", n_clusters = 80L),
    # Classes of clusters, the factor covariances of each profile its own.
    factors_classes = design("rotation", six, c(
      classes, by_cell(six, list(0, c(2.5, 2.2, 2.4, 2, 2.3, 2.1), c(1.5, 0, 1.3, 0, 1.4, 0),
                                 c(2.5, -1.5, 2.2, -1.3, 2.4, -1.2))), two_factors,
      triangle("profile_1.", psi), triangle("profile_2.", matrix(c(1.4, -0.3, -0.3, 0.5), 2L))),
      n_factors = 2L, n_group_classes = 2L, factor_variances = "varying", n_clusters = 80L))
}

#' Compare the free parameters of a fit with a stored Mplus run
#'
#' The rows of get_results(fit, "coefficients") against the saved results of
#' Mplus: estimates, observed-information standard errors, and robust ones
#' without the factor J / (J - 1).
#' @param fit A fit of fmm(cluster = ).
#' @param fixture The fixture, with `cases[[name]]$parameters`.
#' @param name The design.
#' @param tolerance,robust_tolerance The largest differences allowed.
#' @param note A note on the comparison, or `NULL`.
#' @return `NULL`, invisibly.
tlf_expect_mplus <- function(fit, fixture, name, tolerance, robust_tolerance, note = NULL) {
  case <- fixture$cases[[name]]
  theirs <- as.data.frame(case$parameters)
  keys <- intersect(c("block", "level", "profile", "group_class", "factor", "with",
                      "indicator", "predictor"), names(theirs))
  key <- function(table) do.call(paste, c(lapply(keys, \(column) table[[column]]), sep = "|"))
  observed <- get_results(fit, "coefficients")
  robust <- get_results(fit, "coefficients", vcov_type = "robust")
  expect_setequal(key(observed), key(theirs))
  clusters <- as.numeric(case$n_clusters)
  covers <- c("fmm()", "get_results.latents_fmm_two_level()", "vcov.latents_fmm_two_level()")
  compare <- function(ours, column, what, largest) {
    expect_reference(data.frame(key = key(observed), value = ours),
                     data.frame(key = key(theirs), value = theirs[[column]]),
                     reference = fixture, covers = covers, tolerance = largest, key = "key",
                     quantity = sprintf("%s, %s", what, name), note = note)
  }
  compare(observed$estimate, "estimate", "estimates", tolerance)
  compare(observed$std_error, "se", "observed-information standard errors", tolerance)
  compare(robust$std_error * sqrt((clusters - 1) / clusters), "se_mlr",
          "robust standard errors without J / (J - 1)", robust_tolerance)
  invisible(NULL)
}

#' The log likelihood of a fit and of the model's definition, at two points
#' @param fit,data,design,name A fit, its data and design, and the design's name.
#' @return Two rows: `key`, `ours`, `theirs`, at the estimates and at a
#'   random point near them.
tlf_likelihood_rows <- function(fit, data, design, name) {
  internal <- function(name) utils::getFromNamespace(name, "latents")
  set.seed(3)
  theta <- fit$theta + stats::rnorm(length(fit$theta), sd = 0.1)
  moved <- internal(".ftl_report")(fit$spec, fit$data, theta)$coefficients
  data.frame(
    key = paste(name, c("estimates", "random point")),
    ours = c(as.numeric(logLik(fit)),
             internal(".ftl_evaluate")(fit$spec, theta, fit$data, fit$rules)$value -
               fit$data$jacobian),
    # Away from the maximum the sums need more nodes than at it.
    theirs = c(tlf_log_likelihood(data, coef(fit), design),
               tlf_log_likelihood(data, moved, design, c(factor = 160L, logit = 96L))))
}

#' The rotated loadings and factor covariances of a fit, as Mplus names them
#'
#' The names are Mplus's statements without their values: `fw1 BY y3`,
#' `fw1 WITH fw2`, `fw1` (a variance), with `%c#k%` before those of a class.
#' Mplus's class k is the profile 3 - k.
#' @param fit A rotated fit of fmm(cluster = ).
#' @return A named numeric vector.
tlf_rotated_values <- function(fit) {
  short <- function(name) sub("factor_", "fw", name)
  within <- function(table) table[table$level == "within", ]
  class <- function(profile) ifelse(is.na(profile), "", sprintf("%%c#%d%% ", 3L - profile))
  loadings <- within(get_results(fit, "loadings"))
  variances <- within(get_results(fit, "factor_variances"))
  covariances <- within(get_results(fit, "factor_covariances"))
  c(stats::setNames(loadings$loading,
                    sprintf("%s BY %s", short(loadings$factor), loadings$indicator)),
    stats::setNames(variances$variance,
                    paste0(class(variances$profile), short(variances$factor))),
    stats::setNames(covariances$covariance,
                    sprintf("%s%s WITH %s", class(covariances$profile),
                            short(covariances$factor), short(covariances$with))))
}
