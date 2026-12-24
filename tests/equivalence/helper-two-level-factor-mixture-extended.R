# Two-level factor mixtures beyond the User's Guide models: unique variances by
# profile, covariates, and ordinal and count indicators. The designs, the
# generator and the likelihood of test-two-level-factor-mixture-extended.R,
# written from the model's definition. Nothing here calls a private function
# of latents: a model is described by the names coef() gives its parameters.
#
# Person i of cluster j, profile k, class of clusters g:
#   v_d = loading.within_d (sum_p factor_regression.within_p x_p + zeta)
#         + loading.between_d (factor_mean_k + sum_q factor_regression.between_q w_q + b_j)
#   continuous   y_d = intercept_d + v_d + e_d
#   binary       logit P(u_d = 1) = v_d - threshold_d
#   ordinal      adjacent: log P(h) / P(h - 1) = v_d - threshold_dh;
#                cumulative: logit P(u_d >= h) = v_d - threshold_dh
#   count        log mean = intercept_d + v_d
#   logit P(k) = logit_k + sum_p logit_kp z_p + logit_effect_k u_j
#   logit P(g) = logit_g + sum_q logit_gq w_q

#' The value of a parameter, or of a fixed one
tlx_value <- function(coefficients, name, fixed = 0) {
  if (name %in% names(coefficients)) coefficients[[name]] else fixed
}

#' The parameters of one design in matrices, read from coef() by name
#' @param coefficients A named vector, as coef() returns it.
#' @param design One of `tlx_designs()`.
#' @return A list: `prior` and `group` (classes by terms, the intercept
#'   first), `slope`, `alpha`, `within`, `between`, `psi`, `sd`, `beta`,
#'   `kappa`, `unique` (profiles by indicators) and `places`, a function of
#'   profile, class of clusters and indicator returning its thresholds or
#'   intercept.
tlx_parameters <- function(coefficients, design) {
  k <- seq_len(2L)
  g <- seq_len(design$n_group_classes)
  value <- function(name, fixed = 0) tlx_value(coefficients, name, fixed)
  values <- function(pattern, by, fixed = 0) {
    vapply(by, function(one) value(sprintf(pattern, one), fixed), numeric(1), USE.NAMES = FALSE)
  }
  logits <- function(class, by, columns) {
    do.call(rbind, lapply(by, function(one) c(
      value(sprintf("logit.%s_%d", class, one)),
      values(sprintf("logit.%s_%d.%%s", class, one), columns))))
  }
  first <- function(name) coefficients[[intersect(name, names(coefficients))[[1L]]]]
  factor <- design$n_group_classes == 1L
  list(
    prior = logits("profile", k, design$member), group = logits("group_class", g, design$group),
    slope = values("logit_effect.profile_%d", k), alpha = values("factor_mean.profile_%d", k),
    within = c(1, values("loading.within.%s", design$vars[-1L])),
    between = if (factor) c(1, values("loading.between.%s", design$vars[-1L])) else
      numeric(length(design$vars)),
    psi = vapply(k, function(one) exp(first(c(
      sprintf("log_factor_variance.within.profile_%d", one), "log_factor_variance.within"))),
      numeric(1)),
    sd = value("factor_sd.between"),
    beta = values("factor_regression.within.%s", design$within),
    kappa = values("factor_regression.between.%s", design$between),
    unique = if (all(design$kind == "gaussian")) do.call(rbind, lapply(k, function(one) {
      vapply(design$vars, function(name) exp(first(c(
        sprintf("log_unique_variance.profile_%d.%s", one, name),
        sprintf("log_unique_variance.%s", name)))), numeric(1), USE.NAMES = FALSE)
    })),
    places = function(profile, group, item) {
      name <- design$vars[[item]]
      where <- c("", sprintf(".profile_%d", profile),
                 sprintf(".profile_%d.group_class_%d", profile, group))
      if (design$kind[[item]] %in% c("gaussian", "count")) {
        return(first(sprintf("intercept%s.%s", where, name)))
      }
      if (design$kind[[item]] == "binary") return(first(sprintf("threshold%s.%s", where, name)))
      vapply(seq_len(design$n_categories[[item]] - 1L), function(cut) {
        first(sprintf("threshold%s.%s.%d", where, name, cut))
      }, numeric(1))
    })
}

#' The probability of every answer at given linear values
#' @param answer Persons' answers: categories from 0, or counts; `NA` missing.
#' @param linear One value per node.
#' @param kind,model The kind of indicator and the ordinal model.
#' @param places Its thresholds, or a count's intercept.
#' @return A persons-by-nodes matrix; a missing answer has probability one.
tlx_answer <- function(answer, linear, kind, model, places) {
  if (kind == "count") {
    found <- outer(answer, exp(places + linear), function(y, mean) stats::dpois(y, mean))
  } else {
    # Nodes by categories.
    by_node <- function(places, value) {
      matrix(vapply(places, value, numeric(length(linear))), length(linear))
    }
    probability <- if (kind == "ordinal" && model == "cumulative") {
      above <- cbind(1, by_node(places, function(cut) 1 / (1 + exp(cut - linear))), 0)
      above[, -ncol(above), drop = FALSE] - above[, -1L, drop = FALSE]
    } else {
      weight <- cbind(1, by_node(seq_along(places), function(category) {
        exp(category * linear - sum(places[seq_len(category)]))
      }))
      weight / rowSums(weight)
    }
    found <- t(probability)[answer + 1L, , drop = FALSE]
  }
  found[is.na(answer), ] <- 1
  found
}

#' The log likelihood from the model's definition
#'
#' Gauss-Hermite sums for the person's factor (indicators that are not
#' continuous), the cluster factor and the logit effect; the normal density of
#' continuous indicators with its dense covariance matrix.
#' @param data The data, with `cluster`.
#' @param coefficients As coef() returns them.
#' @param design One of `tlx_designs()`.
#' @param n_nodes Nodes of the three sums.
#' @return One number.
tlx_log_likelihood <- function(data, coefficients, design,
                               n_nodes = c(person = 81L, factor = 81L, logit = 48L)) {
  p <- tlx_parameters(coefficients, design)
  y <- as.matrix(data[design$vars])
  # Categories are 1, 2, ... in the data and 0, 1, ... in the formulas.
  coded <- design$kind == "ordinal"
  y[, coded] <- y[, coded] - 1
  columns <- function(names) as.matrix(data[names])
  factor <- design$n_group_classes == 1L
  none <- list(nodes = 0, weights = 1)
  level <- if (factor) fmr_gauss_hermite(n_nodes[["factor"]]) else none
  effect <- if (factor) fmr_gauss_hermite(n_nodes[["logit"]]) else none
  person <- fmr_gauss_hermite(n_nodes[["person"]])
  x <- drop(columns(design$within) %*% p$beta)
  w <- drop(columns(design$between) %*% p$kappa)
  gaussian <- all(design$kind == "gaussian")
  # Persons by nodes of the cluster factor.
  density <- function(k, g) {
    vapply(level$nodes, function(node) {
      common <- p$alpha[[k]] + p$sd * node
      if (gaussian) {
        centre <- vapply(seq_along(design$vars), function(item) p$places(k, g, item), numeric(1))
        moved <- y - outer(x, p$within) - outer(w + common, p$between)
        return(exp(fmr_log_normal(moved, centre, p$psi[[k]] * tcrossprod(p$within) +
                                    diag(p$unique[k, ]))))
      }
      given <- Reduce(`*`, lapply(seq_along(design$vars), function(item) {
        tlx_answer(y[, item], p$within[[item]] * sqrt(p$psi[[k]]) * person$nodes +
                     p$between[[item]] * common, design$kind[[item]], design$ordinal_model,
                   p$places(k, g, item))
      }))
      drop(given %*% person$weights)
    }, numeric(nrow(data)))
  }
  softmax <- function(linear) exp(linear - fmr_log_sum_exp(linear))
  prior <- function(node) softmax(cbind(1, columns(design$member)) %*% t(p$prior) +
                                    rep(p$slope * node, each = nrow(data)))
  by_group <- lapply(seq_len(design$n_group_classes), function(g) {
    cells <- lapply(1:2, density, g = g)
    # Clusters by the product of the two cluster sums.
    do.call(cbind, lapply(seq_along(effect$nodes), function(m) {
      share <- prior(effect$nodes[[m]])
      sweep(rowsum(log(cells[[1L]] * share[, 1L] + cells[[2L]] * share[, 2L]), data$cluster), 2L,
            log(level$weights) + log(effect$weights[[m]]), "+")
    }))
  })
  if (factor) return(sum(fmr_log_sum_exp(by_group[[1L]])))
  first <- data[!duplicated(data$cluster), , drop = FALSE]
  first <- first[order(first$cluster), , drop = FALSE]
  share <- softmax(cbind(1, as.matrix(first[design$group])) %*% t(p$group))
  sum(fmr_log_sum_exp(do.call(cbind, by_group) + log(share)))
}

#' One data set of a design
#' @param design One of `tlx_designs()`.
#' @param n_clusters,cluster_size,seed Its size and the seed.
#' @return A data frame: `cluster`, the covariates `x` (persons) and `w`
#'   (clusters), and the indicators.
tlx_simulate <- function(design, n_clusters = design$n_clusters,
                         cluster_size = design$cluster_size, seed = design$seed) {
  set.seed(seed)
  p <- tlx_parameters(design$truth, design)
  n <- n_clusters * cluster_size
  cluster <- rep(seq_len(n_clusters), each = cluster_size)
  data <- data.frame(cluster = cluster, x = round(stats::rnorm(n, 0.5), 4),
                     w = round(stats::rnorm(n_clusters, 1), 4)[cluster])
  choose <- function(linear) {
    1L + (stats::runif(nrow(linear)) > 1 / (1 + rowSums(exp(linear[, -1L, drop = FALSE] -
                                                              linear[, 1L]))))
  }
  columns <- function(names) as.matrix(data[names])
  first <- !duplicated(cluster)
  group <- if (design$n_group_classes == 1L) rep(1L, n_clusters) else {
    choose(cbind(1, columns(design$group)[first, , drop = FALSE]) %*% t(p$group))
  }
  effect <- stats::rnorm(n_clusters)
  profile <- choose(cbind(1, columns(design$member)) %*% t(p$prior) +
                      outer(effect[cluster], p$slope))
  eta <- drop(columns(design$within) %*% p$beta) + stats::rnorm(n, sd = sqrt(p$psi[profile]))
  common <- p$alpha[profile] + drop(columns(design$between) %*% p$kappa) +
    stats::rnorm(n_clusters, sd = p$sd)[cluster]
  values <- lapply(seq_along(design$vars), function(item) {
    linear <- p$within[[item]] * eta + p$between[[item]] * common
    places <- lapply(1:2, function(k) lapply(seq_len(design$n_group_classes), function(g) {
      p$places(k, g, item)
    }))
    own <- do.call(rbind, lapply(seq_len(n), function(i) {
      places[[profile[[i]]]][[group[[cluster[[i]]]]]]
    }))
    switch(design$kind[[item]],
      gaussian = round(own[, 1L] + linear +
                         stats::rnorm(n, sd = sqrt(p$unique[cbind(profile, item)])), 5),
      count = stats::rpois(n, exp(own[, 1L] + linear)),
      binary = as.integer(stats::runif(n) < stats::plogis(linear - own[, 1L])), {
        draw <- stats::runif(n)
        probability <- vapply(seq_len(ncol(own) + 1L) - 1L, function(answer) {
          vapply(seq_len(n), function(i) {
            tlx_answer(answer, linear[[i]], "ordinal", design$ordinal_model, own[i, ])[[1L]]
          }, numeric(1))
        }, numeric(n))
        1L + rowSums(draw > t(apply(probability, 1L, cumsum))[, -ncol(probability), drop = FALSE])
      })
  })
  cbind(data, stats::setNames(as.data.frame(values), design$vars))
}

#' The arguments of fmm() for a design
tlx_arguments <- function(design) {
  of_kind <- function(kind) design$vars[design$kind == kind]
  given <- list(
    vars = design$vars, n_profiles = 2, cluster = "cluster",
    n_group_classes = design$n_group_classes, intercepts = design$intercepts,
    factor_variances = design$factor_variances, categorical = of_kind("binary"),
    ordinal = of_kind("ordinal"), count = of_kind("count"),
    profile_covariates = design$member, group_covariates = design$group,
    factor_regressions = if (length(c(design$within, design$between)) > 0L) {
      sprintf("factor_1 ~ %s", c(design$within, design$between))
    } else character())
  if (all(design$kind == "gaussian")) given$variance_model <- design$variance_model
  if (any(design$kind == "ordinal")) given$ordinal_model <- design$ordinal_model
  given
}

#' Fit a design
tlx_fit <- function(data, design, ...) do.call(fmm, c(list(data), tlx_arguments(design), list(...)))

#' The designs: one per refusal lifted, small enough for Mplus
#' @return A named list; `truth` holds the generating values under the names
#'   of coef().
tlx_designs <- function() {
  design <- function(vars, kind = "gaussian", n_group_classes = 1L, truth, intercepts = "varying",
                     variance_model = "equal", factor_variances = "equal", n_categories = NULL,
                     ordinal_model = "adjacent", member = character(), group = character(),
                     within = character(), between = character(), n_clusters = 40L,
                     cluster_size = 10L, seed = 11L) {
    kind <- rep_len(kind, length(vars))
    list(vars = vars, kind = kind, n_group_classes = n_group_classes, truth = truth,
         intercepts = intercepts, variance_model = variance_model,
         factor_variances = factor_variances,
         n_categories = n_categories %||% ifelse(kind == "binary", 2L, NA_integer_),
         ordinal_model = ordinal_model, member = member, group = group, within = within,
         between = between, n_clusters = n_clusters, cluster_size = cluster_size, seed = seed)
  }
  named <- function(names, values) stats::setNames(rep_len(values, length(names)), names)
  y <- paste0("y", 1:4)
  u <- paste0("u", 1:5)
  b <- paste0("u", 1:7)
  within <- function(vars, values) named(sprintf("loading.within.%s", vars[-1L]), values)
  between <- function(vars, values) named(sprintf("loading.between.%s", vars[-1L]), values)
  by_profile <- function(what, vars, first, second) {
    c(named(sprintf("%s.profile_1.%s", what, vars), first),
      named(sprintf("%s.profile_2.%s", what, vars), second))
  }
  # The first cells and the second ones of a two-class model of clusters.
  by_cell <- function(what, vars, cells) {
    unlist(Map(function(values, cell) named(sprintf("%s.%s.%s", what, cell, vars), values), cells,
               c("profile_1.group_class_1", "profile_2.group_class_1",
                 "profile_1.group_class_2", "profile_2.group_class_2")), use.names = TRUE)
  }
  factor <- c(logit.profile_2 = -0.6, logit_effect.profile_2 = 0.9)
  classes <- c(logit.profile_2 = -0.6, logit.group_class_2 = -0.5)
  unique <- by_profile("log_unique_variance", y, log(c(0.4, 0.5, 0.45, 0.5)),
                       log(c(0.9, 1.1, 0.8, 1)))
  shared <- named(sprintf("log_unique_variance.%s", y), log(c(0.4, 0.5, 0.45, 0.5)))
  cells_y <- list(0, c(2.5, 2.2, 2.4, 2), c(1.5, 0, 1.3, 0), c(2.5, -1.5, 2.2, -1.3))
  cuts <- function(vars, spread) {
    unlist(lapply(seq_along(spread), function(cut) sprintf("%s.%d", vars, cut)))
  }
  ordinal <- function(model, n_group_classes) {
    vars <- c("q1", "q2", "q3", "u4", "u5")
    names <- c(sprintf("q%d.%d", rep(1:3, each = 2), 1:2), "u4", "u5")
    # Profiles that differ along the loadings look like more of the factor; these
    # cross. In the adjacent model a shift counts once per step.
    cell <- function(signs) {
      middle <- signs * if (model == "adjacent") c(0.8, 0.8, 0.8, 1.4, 1.4) else 1.4
      spread <- if (model == "adjacent") 0.2 else 0.8
      c(rep(middle[1:3], each = 2) + c(-spread, spread), middle[4:5])
    }
    first <- cell(c(1, -1, 1, 1, -1))
    second <- cell(c(-1, 1, -1, -1, 1))
    truth <- c(if (n_group_classes == 1L) {
      c(factor, by_profile("threshold", names, first, second),
        between(vars, c(1.1, 0.8, 0.9, 1)), factor_sd.between = 0.7)
    } else {
      c(classes, logit.profile_2.x = 0.8, by_cell("threshold", names, list(
        first, second, cell(c(1, 1, -1, 1, 1)), cell(c(-1, -1, 1, 1, -1)))))
    }, within(vars, c(0.9, 1.1, 0.8, 1)), log_factor_variance.within = log(0.5))
    design(vars, c("ordinal", "ordinal", "ordinal", "binary", "binary"), n_group_classes, truth,
           n_categories = c(3L, 3L, 3L, 2L, 2L), ordinal_model = model,
           member = if (n_group_classes == 2L) "x" else character(),
           # Robust standard errors need more clusters than parameters (40).
           n_clusters = if (n_group_classes == 1L) 40L else 60L, cluster_size = 15L)
  }
  n <- paste0("n", 1:4)
  list(
    unique_factor = design(y, truth = c(
      factor, by_profile("intercept", y, 0, c(2.2, 1.9, 2.1, 1.8)), within(y, c(0.8, 0.9, 0.7)),
      between(y, c(0.9, 0.8, 1.1)), log_factor_variance.within = log(0.5), unique,
      factor_sd.between = 0.6), variance_model = "varying"),
    unique_classes = design(y, n_group_classes = 2L, truth = c(
      classes, by_cell("intercept", y, cells_y), within(y, c(0.8, 0.9, 0.7)),
      log_factor_variance.within = log(0.5), unique), variance_model = "varying"),
    covariates_factor = design(y, truth = c(
      factor, logit.profile_2.x = 0.7, logit.profile_2.w = -0.5,
      named(sprintf("intercept.%s", y), c(0.2, 0, -0.1, 0.1)), factor_mean.profile_2 = 2.6,
      within(y, c(0.8, 0.9, 0.7)), between(y, c(0.9, 0.8, 1.1)),
      log_factor_variance.within = log(0.5), shared, factor_sd.between = 0.6,
      factor_regression.within.x = 0.5, factor_regression.between.w = 0.4),
      intercepts = "equal", member = c("x", "w"), within = "x", between = "w"),
    covariates_classes = design(y, n_group_classes = 2L, truth = c(
      logit.profile_2 = -0.6, logit.group_class_2 = -1.4, logit.profile_2.x = 0.7,
      logit.group_class_2.w = 0.8,
      by_cell("intercept", y, cells_y), within(y, c(0.8, 0.9, 0.7)),
      log_factor_variance.within = log(0.5), shared, factor_regression.within.x = 0.5),
      member = "x", group = "w", within = "x", n_clusters = 60L),
    binary_factor = design(b, "binary", truth = c(
      factor, by_profile("threshold", b, c(2, 1.8, 2.2, 1.9, 2, 2.1, 1.8),
                         c(-2, -1.8, -1.6, -1.9, -2.1, -1.8, -2)),
      within(b, c(0.9, 1.1, 0.8, 1, 0.9, 1.1)), between(b, c(1.1, 0.8, 0.9, 1, 1.1, 0.9)),
      log_factor_variance.within = 0, factor_sd.between = 0.7), cluster_size = 15L),
    ordinal_factor = ordinal("cumulative", 1L),
    ordinal_classes = ordinal("cumulative", 2L),
    adjacent_classes = ordinal("adjacent", 2L),
    count_factor = design(n, "count", truth = c(
      factor, by_profile("intercept", n, c(0, 0.2, 0.1, -0.1), c(1.6, 1.5, 1.7, 1.5)),
      within(n, c(0.9, 1.1, 0.8)), between(n, c(1.1, 0.8, 0.9)),
      log_factor_variance.within = log(0.2), factor_sd.between = 0.35)),
    count_classes = design(n, "count", n_group_classes = 2L, truth = c(
      classes, by_cell("intercept", n, list(
        c(0, 0.2, 0.1, -0.1), c(1.6, 1.5, 1.7, 1.5), c(1, 0.2, 1.2, -0.1),
        c(1.6, 0, 1.7, 0.2))), within(n, c(0.9, 1.1, 0.8)),
      log_factor_variance.within = log(0.2))),
    membership_classes = design(u, "binary", n_group_classes = 2L, truth = c(
      logit.profile_2 = -0.9, logit.group_class_2 = -0.5, logit.profile_2.x = 0.8, by_cell("threshold", u, list(
        1.2, -1.4, c(1.2, 1.2, -1.2, -1.2, 1.2), c(-1.4, 1.2, -1.4, 1.2, -1.4))),
      within(u, c(0.9, 1.1, 0.8, 1)), log_factor_variance.within = 0),
      member = "x", cluster_size = 20L))
}

# With a cluster factor and binary, ordinal or count indicators three
# integrals lie inside each other, and the fine rule of fmm() is out of reach
# for Mplus. Both programs then maximize the likelihood under one coarse rule:
# this many Gauss-Hermite nodes for each integral.
tlx_shared_nodes <- 10L
tlx_nested <- function(design) {
  design$n_group_classes == 1L && !all(design$kind == "gaussian")
}

# The maximum of the package's likelihood under Gauss-Hermite rules of
# `n_nodes` nodes, from the estimates of `fit`, as a fit.
tlx_refit <- function(fit, n_nodes) {
  internal <- function(name) utils::getFromNamespace(name, "latents")
  rule <- fmr_gauss_hermite(n_nodes)
  rules <- lapply(c(person = 1, factor = 1, logit = 1), function(one) {
    list(nodes = rule$nodes, log_weight = log(rule$weights))
  })
  bounds <- internal(".ftl_bounds")(fit$spec, 1e-4)
  climbed <- internal(".ftl_climb")(fit$spec, fit$data, rules, bounds, fit$theta, 500L, 1e-10)
  found <- internal(".ftl_newton")(fit$spec, fit$data, rules, bounds, climbed$theta)
  internal(".ftl_assemble")(fit$spec, fit$data, c(found, list(
    rules = rules, converged = climbed$converged || found$max_score < 1e-3,
    quadrature_error = 0)), list(call = fit$call))
}
