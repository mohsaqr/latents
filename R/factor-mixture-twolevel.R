# Two-level factor mixtures: persons in clusters (ledger FMM-08).
#
# Person i of cluster j belongs to profile c and has one factor eta. The
# clusters differ in one of two ways.
#
# A cluster factor (Mplus User's Guide example 10.4):
#
#   y_ij = nu_c + lambda_b (alpha_c + kappa'w_j + b_j) + lambda_w eta_ij + e_ij,
#   eta_ij = beta'x_ij + zeta_ij,
#   b_j ~ N(0, tau2),  zeta_ij ~ N(0, psi_c),  e_ij ~ N(0, Theta_c diagonal),
#   logit P(c) = gamma_c + Gamma_c'z_ij + delta_c u_j,  u_j ~ N(0, 1),
#   independent of b_j.
#
# Classes of clusters (example 10.5):
#
#   cluster j is in class g with a probability whose logit is
#   omega_g + Omega_g'v_j; the means nu_cg, or the thresholds, are those of
#   the pair (c, g); P(c) is the same in every class of clusters.
#
# Theta_c, x, w, z and v are optional. Binary, ordinal and count indicators
# (R/factor-mixture-twolevel-items.R) have the same linear part under their
# own distributions, without x and w.
#
# The first loading of a factor is one. For continuous indicators the person's
# factor is integrated in closed form, and the log density of a person is a
# quadratic in b, so the two cluster effects need a product of two
# one-dimensional rules; for the other indicators the person's factor needs a
# rule of its own, inside the cluster factor's. All rules are equally spaced
# nodes of the standard normal from -7 to 7, the same for every unit. The sum
# converges geometrically in the spacing (Trefethen & Weideman, 2014), the fit
# doubles the nodes until the log likelihood stays, and with the nodes held
# still the scores below are the exact derivative of what is maximized.

#' Equally spaced nodes of a standard normal effect
#' @param n_nodes Number of nodes.
#' @return A list with `nodes` and `log_weight` (normalized).
#' @noRd
.ftl_rule <- function(n_nodes) {
  nodes <- .quadrature_rule(as.integer(n_nodes))$nodes
  log_weight <- stats::dnorm(nodes, log = TRUE)
  list(nodes = nodes, log_weight = log_weight - .latents_log_sum_exp(t(log_weight))[[1L]])
}

#' The parameters of a two-level factor mixture and where they sit
#' @param vars Indicator names.
#' @param family `"gaussian"`, `"binary"` (every indicator) or `"items"`
#'   (binary, ordinal and count ones, some of them not binary).
#' @param n_profiles,n_group_classes Numbers of profiles and of classes of
#'   clusters; one class of clusters means a cluster factor.
#' @param intercepts,factor_variances `"equal"` or `"varying"` over profiles.
#' @param unique_variances `"equal"` or `"varying"` over profiles.
#' @param kind,n_categories Each indicator's kind (`"gaussian"`, `"binary"`,
#'   `"ordinal"` or `"count"`) and number of categories.
#' @param cumulative Whether ordinal indicators have cumulative thresholds.
#' @param covariates A list of column names: `member` (of the profiles'
#'   logits), `group` (of the logits of the classes of clusters), `within`
#'   and `between` (of the two factors).
#' @param direct The parsed `direct_effects` (`.fms_parse_terms()`), or `NULL`.
#' @param n_factors The number of factors of the person; with two or more the
#'   loadings are a matrix and the factor covariances are in `index$chol`
#'   (R/factor-mixture-twolevel-factors.R).
#' @return A list with the arguments, `design` (`"factor"` or `"classes"`),
#'   `n`, `names`, `cut_item` (the indicator of every threshold after the
#'   first) and `index`: the position of every parameter, `NA` where it is
#'   fixed.
#' @noRd
.ftl_spec <- function(vars, family, n_profiles, n_group_classes, intercepts,
                      factor_variances, unique_variances = "equal",
                      kind = rep(if (family == "binary") "binary" else "gaussian", length(vars)),
                      n_categories = ifelse(kind == "binary", 2L, NA_integer_),
                      cumulative = FALSE, covariates = list(), direct = NULL,
                      n_factors = 1L) {
  d <- length(vars)
  k <- n_profiles
  g <- n_group_classes
  design <- if (g > 1L) "classes" else "factor"
  equal <- identical(intercepts, "equal") && k > 1L
  position <- 0L
  labels <- character()
  take <- function(names) {
    first <- position
    position <<- position + length(names)
    labels <<- c(labels, names)
    first + seq_along(names)
  }
  profile <- sprintf("profile_%d", seq_len(k))
  group <- sprintf("group_class_%d", seq_len(g))
  random <- identical(design, "factor")
  # A row of coefficients per class after the first, whose logit is zero.
  slopes <- function(classes, names) {
    if (length(names) == 0L) return(matrix(NA_integer_, length(classes), 0L))
    rbind(NA_integer_, matrix(take(sprintf("logit.%s.%s", rep(classes[-1L], each = length(names)),
                                           names)), length(classes) - 1L, byrow = TRUE))
  }
  index <- list()
  index$logit <- c(NA, take(sprintf("logit.%s", profile[-1L])))
  index$member <- slopes(profile, covariates$member)
  index$slope <- c(NA, if (random) take(sprintf("logit_effect.%s", profile[-1L])) else
    rep(NA, k - 1L))
  index$omega <- c(NA, take(sprintf("logit.%s", group[-1L])))
  index$group <- slopes(group, covariates$group)
  # Values that differ over profiles and classes of clusters, or are shared.
  by_cell <- function(names) {
    where <- array(NA_integer_, c(k, g, length(names)))
    if (equal) {
      where[] <- rep(take(sprintf(names, "")), each = k * g)
      return(where)
    }
    cells <- expand.grid(profile = seq_len(k), group = seq_len(g), item = seq_along(names))
    where[] <- take(sprintf(names[cells$item], paste0(
      ".", profile[cells$profile], if (g > 1L) paste0(".", group[cells$group]))))
    where
  }
  steps <- ifelse(is.na(n_categories), 0L, n_categories - 2L)
  cut_item <- rep(seq_len(d), steps)
  escaped <- gsub("%", "%%", vars, fixed = TRUE)
  index$nu <- by_cell(paste0(
    ifelse(kind %in% c("binary", "ordinal"), "threshold", "intercept"), "%s.", escaped,
    ifelse(kind == "ordinal", ".1", "")))
  index$cut <- by_cell(if (length(cut_item) == 0L) character() else
    sprintf("threshold%%s.%s.%d", escaped[cut_item], sequence(steps) + 1L))
  index$alpha <- c(NA, if (equal) take(sprintf("factor_mean.%s", profile[-1L])) else
    rep(NA, k - 1L))
  wide <- if (n_factors > 1L) {
    .ftl_wide_index(vars, n_factors, k, identical(factor_variances, "varying"), take)
  }
  index$within <- wide$within %||% c(NA, take(sprintf("loading.within.%s", vars[-1L])))
  index$between <- if (random) c(NA, take(sprintf("loading.between.%s", vars[-1L]))) else
    rep(NA_integer_, d)
  index$psi <- if (!is.null(wide)) rep(NA_integer_, k) else if (
    identical(factor_variances, "varying") && k > 1L) {
    take(sprintf("log_factor_variance.within.%s", profile))
  } else rep(take("log_factor_variance.within"), k)
  index$chol <- wide$chol
  index$theta <- if (!identical(family, "gaussian")) matrix(NA_integer_, k, d) else {
    if (identical(unique_variances, "varying") && k > 1L) {
      matrix(take(sprintf("log_unique_variance.%s.%s", rep(profile, each = d), vars)), k,
             byrow = TRUE)
    } else matrix(take(sprintf("log_unique_variance.%s", vars)), k, d, byrow = TRUE)
  }
  index$sd <- if (random) take("factor_sd.between") else NA_integer_
  regression <- function(level) {
    take(sprintf("factor_regression.%s.%s", level, covariates[[level]] %||% character()))
  }
  index$beta <- regression("within")
  index$kappa <- regression("between")
  if (!is.null(direct)) {
    index$direct <- .ftl_direct_index(direct, vars, covariates$direct, k, take)
  }
  list(vars = vars, family = family, n_profiles = k, n_group_classes = g, d = d,
       design = design, intercepts = if (equal) "equal" else "varying",
       factor_variances = factor_variances,
       unique_variances = if (k > 1L) unique_variances else "equal", kind = kind,
       n_categories = n_categories, cumulative = cumulative, covariates = covariates,
       cut_item = cut_item, index = index, n = position, names = labels)
}

#' Values of one block of parameters, the fixed ones filled in
#' @param theta The packed vector.
#' @param index Positions, `NA` where fixed.
#' @param fixed The fixed value.
#' @return The values in the shape of `index`.
#' @noRd
.ftl_fill <- function(theta, index, fixed = 0) {
  values <- index
  values[] <- fixed
  free <- !is.na(index)
  values[free] <- theta[index[free]]
  storage.mode(values) <- "double"
  values
}

#' Unpack a parameter vector
#' @param spec Result of `.ftl_spec()`.
#' @param theta The packed vector.
#' @param natural Whether `theta` is on the reported scale (`coef()`), which
#'   holds cumulative thresholds themselves, not the logs of their gaps.
#' @return A list of the blocks, variances on their own scale, and `natural`.
#' @noRd
.ftl_unpack <- function(spec, theta, natural = FALSE) {
  theta <- unname(theta)
  at <- spec$index
  list(logit = .ftl_fill(theta, at$logit), member = .ftl_fill(theta, at$member),
       slope = .ftl_fill(theta, at$slope), omega = .ftl_fill(theta, at$omega),
       group = .ftl_fill(theta, at$group), nu = .ftl_fill(theta, at$nu),
       cut = .ftl_fill(theta, at$cut),
       alpha = .ftl_fill(theta, at$alpha),
       within = if (is.matrix(at$within)) .ftl_wide_fill(theta, at$within) else
         .ftl_fill(theta, at$within, 1),
       between = .ftl_fill(theta, at$between, if (is.na(at$sd)) 0 else 1),
       psi = exp(.ftl_fill(theta, at$psi)), theta = exp(.ftl_fill(theta, at$theta)),
       sd = .ftl_fill(theta, at$sd), beta = .ftl_fill(theta, at$beta),
       kappa = .ftl_fill(theta, at$kappa), natural = natural,
       chol = if (!is.null(at$chol)) .ftl_fill(theta, at$chol),
       direct = if (!is.null(at$direct)) .ftl_fill(theta, at$direct))
}

#' Pack a list of blocks
#' @param spec Result of `.ftl_spec()`.
#' @param parts As `.ftl_unpack()` returns it.
#' @return A named vector.
#' @noRd
.ftl_pack <- function(spec, parts) {
  parts$psi <- log(parts$psi)
  parts$theta <- log(parts$theta)
  theta <- stats::setNames(numeric(spec$n), spec$names)
  invisible(lapply(names(spec$index), function(block) {
    index <- spec$index[[block]]
    free <- !is.na(index)
    theta[index[free]] <<- parts[[block]][free]
  }))
  theta
}

#' The log density of every person in one profile, continuous indicators
#'
#' `a + b x - c x^2 / 2` in the cluster effect `x`. A missing indicator has a
#' zero in the inverse unique variances, which leaves it out of everything.
#' @param parts Result of `.ftl_unpack()`.
#' @param data Result of `.ftl_data()`.
#' @param profile,group The cell.
#' @return A list with the coefficients and the pieces of the scores.
#' @noRd
.ftl_gaussian <- function(parts, data, profile, group) {
  if (is.matrix(parts$within)) return(.ftl_wide(parts, data, profile, group))
  row <- data$pattern
  unique <- parts$theta[profile, ]
  inverse <- sweep(data$masks, 2L, unique, "/")
  scaled <- sweep(inverse, 2L, parts$within, "*")
  quadratic <- drop(scaled %*% parts$within)
  psi <- parts$psi[[profile]]
  shrink <- psi / (1 + psi * quadratic)
  centre <- parts$nu[profile, group, ] + parts$between * parts$alpha[[profile]]
  residual <- sweep(data$y, 2L, centre)
  # The regressions of the two factors move the means.
  person <- if (length(parts$beta) > 0L) drop(data$covariates$within$values %*% parts$beta)
  cluster <- if (length(parts$kappa) > 0L) drop(data$covariates$between$values %*% parts$kappa)
  if (!is.null(person)) residual <- residual - outer(person, parts$within)
  if (!is.null(cluster)) residual <- residual - outer(cluster, parts$between)
  residual <- .ftl_direct_residual(residual, parts, data, profile)
  z <- residual * inverse[row, , drop = FALSE]
  scaled_row <- scaled[row, , drop = FALSE]
  z <- z - shrink[row] * rowSums(residual * scaled_row) * scaled_row
  h <- sweep(inverse, 2L, parts$between, "*") -
    shrink * drop(scaled %*% parts$between) * scaled
  log_determinant <- drop(data$masks %*% log(unique)) + log1p(psi * quadratic)
  list(
    a = -0.5 * ((rowSums(data$masks) * log(2 * pi) + log_determinant)[row] +
                  rowSums(residual * z)),
    b = drop(z %*% parts$between), c = drop(h %*% parts$between)[row],
    z = z, h = h[row, , drop = FALSE], s = drop(z %*% parts$within),
    t = drop(h %*% parts$within)[row],
    loading = (scaled * (1 - shrink * quadratic))[row, , drop = FALSE],
    total = (quadratic * (1 - shrink * quadratic))[row],
    diagonal = (inverse - shrink * scaled^2)[row, , drop = FALSE],
    person = person, cluster = cluster)
}

#' Scores of one cell, continuous indicators
#' @param spec,parts The model and its parameters.
#' @param data Result of `.ftl_data()`.
#' @param cell Result of `.ftl_gaussian()`.
#' @param profile,group The cell.
#' @param moments A list of one value per person: `zero`, `one` and `two`,
#'   the posterior weight of the cell times the powers of the standardized
#'   cluster effect.
#' @return A list of `list(index, values)`, `values` persons by parameters.
#' @noRd
.ftl_gaussian_scores <- function(spec, parts, data, cell, profile, group, moments) {
  if (is.matrix(parts$within)) {
    return(.ftl_wide_scores(spec, parts, data, cell, profile, group, moments))
  }
  at <- spec$index
  p0 <- moments$zero
  p1 <- moments$one * parts$sd
  p2 <- moments$two * parts$sd^2
  psi <- parts$psi[[profile]]
  shift <- p0 * cell$z - p1 * cell$h
  along <- p1 * cell$z - p2 * cell$h
  # The scores of the factors' means, at which their covariates enter.
  person <- drop(shift %*% parts$within)
  cluster <- drop(shift %*% parts$between)
  list(
    list(at$nu[profile, group, ], shift),
    list(at$alpha[[profile]], as.matrix(cluster)),
    list(at$between, (parts$alpha[[profile]] + (cell$cluster %||% 0)) * shift + along),
    list(at$within, psi * (cell$z * (p0 * cell$s - p1 * cell$t) -
                             cell$h * (p1 * cell$s - p2 * cell$t) - p0 * cell$loading) +
           (cell$person %||% 0) * shift),
    list(at$psi[[profile]], as.matrix(psi * 0.5 * (
      p0 * cell$s^2 - 2 * p1 * cell$s * cell$t + p2 * cell$t^2 - p0 * cell$total))),
    list(at$theta[profile, ], sweep(0.5 * (p0 * cell$z^2 - 2 * p1 * cell$z * cell$h + p2 * cell$h^2 -
                                  p0 * cell$diagonal), 2L, parts$theta[profile, ],
                         "*")),
    list(at$sd, as.matrix(moments$one * cell$b - parts$sd * moments$two * cell$c)),
    if (!is.null(cell$person)) list(at$beta, person * data$covariates$within$values),
    if (!is.null(cell$cluster)) list(at$kappa, cluster * data$covariates$between$values),
    .ftl_direct_scores(spec, data, profile, shift))
}

#' The marginal likelihood of a two-level factor mixture
#' @param spec,theta The model and its packed parameters.
#' @param data Result of `.ftl_data()`.
#' @param rules A list of `.ftl_rule()`s: `person`, `factor` and `logit`.
#' @param scores Whether to return the clusters' scores.
#' @param posterior Whether to return the posteriors.
#' @return A list with `cluster` (the clusters' log likelihoods), `value`
#'   (their sum) and, as asked, `scores` (clusters by parameters),
#'   `profiles` (persons by profiles), `group_classes` (clusters by classes)
#'   and `effects` (the clusters' posterior mean and standard deviation of
#'   the factor and of the logit effect).
#' @noRd
.ftl_evaluate <- function(spec, theta, data, rules, scores = FALSE, posterior = FALSE) {
  parts <- .ftl_unpack(spec, theta)
  weighted <- scores || posterior
  if (identical(spec$design, "factor")) {
    .ftl_evaluate_factor(spec, parts, data, rules, weighted, scores)
  } else .ftl_evaluate_classes(spec, parts, data, rules, weighted, scores)
}

#' Log probabilities of classes with linear logits
#' @param intercept One value per class.
#' @param slopes Classes by covariates.
#' @param values Units by covariates, or `NULL` without any.
#' @param n The number of units.
#' @param effect,loading A random effect's value, and one loading per class.
#' @return A units-by-classes matrix.
#' @noRd
.ftl_log_prior <- function(intercept, slopes, values, n, effect = 0, loading = 0) {
  base <- intercept + loading * effect
  if (is.null(values)) {
    one <- base - .latents_log_sum_exp(t(base))[[1L]]
    return(matrix(one, n, length(base), byrow = TRUE))
  }
  linear <- tcrossprod(values, slopes) + rep(base, each = n)
  linear - .latents_log_sum_exp(linear)
}

#' The profiles' log probabilities of every person
#' @param parts,data The parameters and the data.
#' @param effect The value of the logit effect.
#' @return A persons-by-profiles matrix.
#' @noRd
.ftl_membership <- function(parts, data, effect = 0) {
  .ftl_log_prior(parts$logit, parts$member, data$covariates$member$values, data$n, effect,
                 parts$slope)
}

#' Sum contributions into a clusters-by-parameters matrix
#' @param spec,data The model and its data.
#' @param contributions A list of `list(index, values)`, persons by
#'   parameters.
#' @return A matrix named by the parameters.
#' @noRd
.ftl_collect <- function(spec, data, contributions) {
  total <- matrix(0, data$n_clusters, spec$n, dimnames = list(NULL, spec$names))
  invisible(lapply(Filter(Negate(is.null), contributions), function(one) {
    free <- !is.na(one[[1L]])
    if (!any(free)) return(NULL)
    index <- one[[1L]][free]
    total[, index] <<- total[, index] +
      rowsum(as.matrix(one[[2L]])[, free, drop = FALSE], data$cluster)
  }))
  total
}

#' @rdname dot-ftl_evaluate
#' @noRd
.ftl_evaluate_factor <- function(spec, parts, data, rules, weighted, scores) {
  profiles <- seq_len(spec$n_profiles)
  nodes <- rules$factor$nodes
  effects <- if (spec$n_profiles > 1L) rules$logit else list(nodes = 0, log_weight = 0)
  x <- parts$sd * nodes
  gaussian <- identical(spec$family, "gaussian")
  cells <- lapply(profiles, function(k) {
    if (gaussian) return(.ftl_gaussian(parts, data, k, 1L))
    lapply(x, function(one) {
      .ftl_items(spec, parts, data, k, 1L, rules$person, parts$alpha[[k]] + one, scores)
    })
  })
  density <- lapply(cells, function(cell) {
    if (gaussian) return(cell$a + outer(cell$b, x) - outer(cell$c, x^2 / 2))
    vapply(cell, `[[`, numeric(data$n_patterns), "a")[data$pattern, , drop = FALSE]
  })
  top <- do.call(pmax, density)
  density <- lapply(density, function(one) exp(one - top))
  top <- sweep(rowsum(top, data$cluster), 2L, rules$factor$log_weight, "+")
  prior <- lapply(effects$nodes, function(u) exp(.ftl_membership(parts, data, u)))
  mixed <- function(m) {
    Reduce(`+`, lapply(profiles, function(k) density[[k]] * prior[[m]][, k]))
  }
  by_effect <- lapply(seq_along(effects$nodes), function(m) {
    rowsum(log(mixed(m)), data$cluster) + top + effects$log_weight[[m]]
  })
  cluster <- .latents_log_sum_exp(do.call(cbind, by_effect))
  result <- list(cluster = unname(cluster), value = sum(cluster))
  if (!weighted) return(result)
  by_effect <- lapply(by_effect, function(one) exp(one - cluster))
  shares <- lapply(profiles, function(k) matrix(0, data$n, length(nodes)))
  logit <- matrix(0, data$n, spec$n_profiles)
  slope <- logit
  invisible(lapply(seq_along(effects$nodes), function(m) {
    weight <- by_effect[[m]][data$cluster, , drop = FALSE]
    all_profiles <- rowSums(weight)
    weight <- weight / mixed(m)
    invisible(lapply(profiles, function(k) {
      own <- weight * density[[k]] * prior[[m]][, k]
      shares[[k]] <<- shares[[k]] + own
      excess <- rowSums(own) - prior[[m]][, k] * all_profiles
      logit[, k] <<- logit[, k] + excess
      slope[, k] <<- slope[, k] + effects$nodes[[m]] * excess
    }))
  }))
  moments <- lapply(shares, function(share) {
    list(zero = rowSums(share), one = drop(share %*% nodes), two = drop(share %*% nodes^2))
  })
  result$profiles <- vapply(moments, `[[`, numeric(data$n), "zero")
  factor_weight <- Reduce(`+`, by_effect)
  effect_weight <- vapply(by_effect, rowSums, numeric(data$n_clusters))
  summary_of <- function(weight, values) {
    centre <- drop(weight %*% values)
    cbind(centre, sqrt(pmax(drop(weight %*% values^2) - centre^2, 0)))
  }
  result$effects <- cbind(summary_of(factor_weight, x), summary_of(effect_weight, effects$nodes))
  if (!scores) return(result)
  result$scores <- .ftl_collect(spec, data, c(
    list(list(spec$index$logit, logit), list(spec$index$slope, slope)),
    .ftl_slope_scores(spec$index$member, logit, data$covariates$member$values),
    unlist(Map(function(cell, k, moment) {
      if (gaussian) return(.ftl_gaussian_scores(spec, parts, data, cell, k, 1L, moment))
      # The persons' sums over the nodes of the cluster factor.
      total <- function(weight) Reduce(`+`, lapply(seq_along(nodes), function(node) {
        weight[[node]] * shares[[k]][, node] * cell[[node]]$slopes[data$pattern, , drop = FALSE]
      }))
      .ftl_items_scores(spec, parts, k, 1L, total(rep(1, length(nodes))), total(nodes))
    }, cells, profiles, moments), recursive = FALSE)))
  result
}

#' Scores of the slopes of the classes' logits
#' @param index Classes by covariates, the parameters' positions.
#' @param excess Units by classes, the scores of the logits.
#' @param values Units by covariates, or `NULL`.
#' @return A list of `list(index, values)`, one per class.
#' @noRd
.ftl_slope_scores <- function(index, excess, values) {
  if (is.null(values)) return(NULL)
  lapply(seq_len(nrow(index)), function(k) list(index[k, ], excess[, k] * values))
}

#' @rdname dot-ftl_evaluate
#' @noRd
.ftl_evaluate_classes <- function(spec, parts, data, rules, weighted, scores) {
  profiles <- seq_len(spec$n_profiles)
  groups <- seq_len(spec$n_group_classes)
  gaussian <- identical(spec$family, "gaussian")
  log_prior <- .ftl_membership(parts, data)
  log_omega <- .ftl_log_prior(parts$omega, parts$group, data$covariates$group$values,
                              data$n_clusters)
  cells <- lapply(groups, function(g) lapply(profiles, function(k) {
    if (gaussian) return(.ftl_gaussian(parts, data, k, g))
    cell <- .ftl_items(spec, parts, data, k, g, rules$person, 0, scores)
    cell$a <- cell$a[data$pattern]
    cell
  }))
  joint <- lapply(cells, function(of_group) {
    vapply(profiles, function(k) of_group[[k]]$a + log_prior[, k], numeric(data$n))
  })
  person <- lapply(joint, .latents_log_sum_exp)
  by_group <- vapply(groups, function(g) {
    drop(rowsum(person[[g]], data$cluster)) + log_omega[, g]
  }, numeric(data$n_clusters))
  cluster <- .latents_log_sum_exp(by_group)
  result <- list(cluster = unname(cluster), value = sum(cluster))
  if (!weighted) return(result)
  result$group_classes <- unname(exp(by_group - cluster))
  shares <- lapply(groups, function(g) {
    result$group_classes[data$cluster, g] * exp(joint[[g]] - person[[g]])
  })
  result$profiles <- Reduce(`+`, shares)
  if (!scores) return(result)
  pieces <- unlist(lapply(groups, function(g) unlist(lapply(profiles, function(k) {
    weight <- shares[[g]][, k]
    cell <- cells[[g]][[k]]
    if (gaussian) {
      .ftl_gaussian_scores(spec, parts, data, cell, k, g, list(zero = weight, one = 0, two = 0))
    } else {
      .ftl_items_scores(spec, parts, k, g, weight * cell$slopes[data$pattern, , drop = FALSE])
    }
  }), recursive = FALSE)), recursive = FALSE)
  excess <- result$profiles - exp(log_prior)
  result$scores <- .ftl_collect(spec, data, c(
    list(list(spec$index$logit, excess)),
    .ftl_slope_scores(spec$index$member, excess, data$covariates$member$values), pieces))
  excess <- result$group_classes - exp(log_omega)
  invisible(lapply(c(list(list(spec$index$omega, excess)), .ftl_slope_scores(
    spec$index$group, excess, data$covariates$group$values)), function(one) {
      free <- !is.na(one[[1L]])
      result$scores[, one[[1L]][free]] <<- one[[2L]][, free]
    }))
  result
}

#' The indicators, clusters and covariates as the likelihood reads them
#' @param values A numeric matrix of persons by indicators, missing as `NA`;
#'   categories coded from 0.
#' @param cluster Each person's cluster, `1..J`.
#' @param spec The model.
#' @param covariates A list of matrices as `spec$covariates`: `group` with a
#'   row per cluster, the others with a row per person.
#' @return A list; continuous indicators and all covariates are standardized
#'   (`centre`, `scale`).
#' @noRd
.ftl_data <- function(values, cluster, spec, covariates = list()) {
  observed <- !is.na(values)
  base <- list(n = nrow(values), cluster = cluster, n_clusters = max(cluster),
               n_observed = sum(observed),
               covariates = lapply(covariates, function(one) {
                 centre <- unname(colMeans(one))
                 scale <- unname(apply(one, 2L, stats::sd))
                 list(values = unname(sweep(sweep(one, 2L, centre), 2L, scale, "/")),
                      centre = centre, scale = scale)
               }))
  # The covariates of the direct effects are not centred
  # (R/factor-mixture-twolevel-factors.R).
  if (!is.null(covariates$direct)) {
    base$covariates$direct <- .ftl_direct_block(covariates$direct)
  }
  if (!identical(spec$family, "gaussian")) {
    return(c(base, .ftl_item_data(values, spec), jacobian = 0))
  }
  centre <- colMeans(values, na.rm = TRUE)
  scale <- apply(values, 2L, stats::sd, na.rm = TRUE)
  y <- sweep(sweep(values, 2L, centre), 2L, scale, "/")
  y[!observed] <- 0
  key <- apply(observed + 0L, 1L, paste, collapse = "")
  first <- !duplicated(key)
  c(base, list(y = unname(y), masks = unname(observed[first, , drop = FALSE] + 0),
               pattern = match(key, key[first]), centre = unname(centre),
               scale = unname(scale),
               jacobian = sum(colSums(observed) * log(scale))))
}

#' From the standardized variables to their own units: scale and shift
#' @param spec The model.
#' @param data Result of `.ftl_data()`.
#' @return A list with `shift` and `factor`. A parameter in the variables'
#'   units is `shift + factor * theta`, up to the origin of the covariates
#'   and the form of the thresholds (`.ftl_report()`).
#' @noRd
.ftl_units <- function(spec, data) {
  shift <- numeric(spec$n)
  factor <- rep(1, spec$n)
  at <- spec$index
  put <- function(index, shift_by, factor_by) {
    free <- !is.na(index)
    shift[index[free]] <<- rep_len(shift_by, length(index))[free]
    factor[index[free]] <<- rep_len(factor_by, length(index))[free]
  }
  by_column <- function(index, block) {
    if (length(index) > 0L) put(as.vector(index), 0, 1 / rep(block$scale, each = nrow(index)))
  }
  by_column(at$member, data$covariates$member)
  by_column(at$group, data$covariates$group)
  if (!identical(spec$family, "gaussian")) return(list(shift = shift, factor = factor))
  first <- data$scale[[1L]]
  item <- as.vector(slice.index(at$nu, 3L))
  put(as.vector(at$nu), data$centre[item], data$scale[item])
  put(at$alpha, 0, first)
  if (!is.matrix(at$within)) put(at$within, 0, data$scale / first)
  invisible(lapply(.ftl_wide_units(spec, data), function(block) do.call(put, block)))
  put(at$between, 0, data$scale / first)
  put(at$psi, 2 * log(first), 1)
  put(as.vector(at$theta), rep(2 * log(data$scale), each = spec$n_profiles), 1)
  put(at$sd, 0, first)
  if (length(at$beta) > 0L) put(at$beta, 0, first / data$covariates$within$scale)
  if (length(at$kappa) > 0L) put(at$kappa, 0, first / data$covariates$between$scale)
  list(shift = shift, factor = factor)
}

#' What the covariates' means take from the intercepts
#'
#' The search centres the covariates; the reported intercepts are the values
#' at covariates of zero.
#' @param spec,data The model and its data.
#' @param parts The parameters in the variables' units.
#' @return A list with the shifts of `logit`, `omega` and `nu` (one value per
#'   indicator).
#' @noRd
.ftl_origin <- function(spec, data, parts) {
  at_mean <- function(slopes, block) {
    if (length(slopes) == 0L) 0 else drop(slopes %*% block$centre)
  }
  covariates <- data$covariates
  list(logit = at_mean(parts$member, covariates$member) + numeric(spec$n_profiles),
       omega = at_mean(parts$group, covariates$group) + numeric(spec$n_group_classes),
       # Several factors are not regressed on covariates.
       nu = (if (is.matrix(parts$within)) 0 else {
         parts$within * at_mean(t(parts$beta), covariates$within)
       }) + parts$between * at_mean(t(parts$kappa), covariates$between))
}

#' The estimates as `coef()` reports them, from the search's
#' @param spec,data The model and its data.
#' @param theta The packed vector of the search.
#' @return A list with `coefficients` (named) and `jacobian`, their
#'   derivatives in `theta`.
#' @noRd
.ftl_report <- function(spec, data, theta) {
  units <- .ftl_units(spec, data)
  at <- spec$index
  estimates <- units$shift + units$factor * unname(theta)
  parts <- .ftl_unpack(spec, estimates)
  origin <- .ftl_origin(spec, data, parts)
  jacobian <- diag(spec$n)
  set <- function(rows, columns, values) {
    where <- cbind(as.vector(rows), as.vector(columns))
    free <- stats::complete.cases(where)
    jacobian[where[free, , drop = FALSE]] <<- rep_len(values, nrow(where))[free]
  }
  logits <- function(intercept, slopes, block) {
    if (length(slopes) == 0L) return(NULL)
    set(intercept[row(slopes)], slopes, -rep(block$centre, each = nrow(slopes)))
  }
  logits(at$logit, at$member, data$covariates$member)
  logits(at$omega, at$group, data$covariates$group)
  item <- as.vector(slice.index(at$nu, 3L))
  regressed <- function(loadings, values, index, effects, block) {
    if (length(index) == 0L) return(NULL)
    set(at$nu, loadings[item], -sum(effects * block$centre))
    invisible(lapply(seq_along(index), function(one) {
      set(at$nu, rep(index[[one]], length(at$nu)), -values[item] * block$centre[[one]])
    }))
  }
  regressed(at$within, parts$within, at$beta, parts$beta, data$covariates$within)
  regressed(at$between, parts$between, at$kappa, parts$kappa, data$covariates$between)
  parts$logit <- parts$logit - origin$logit
  parts$omega <- parts$omega - origin$omega
  parts$nu <- sweep(parts$nu, 3L, origin$nu)
  if (spec$cumulative) {
    # A further threshold is the first one plus the gaps up to it.
    gaps <- exp(parts$cut)
    invisible(lapply(seq_along(spec$cut_item), function(cut) {
      before <- which(spec$cut_item == spec$cut_item[[cut]] & seq_along(spec$cut_item) <= cut)
      first <- at$nu[, , spec$cut_item[[cut]]]
      set(at$cut[, , cut], first, 1)
      invisible(lapply(before, function(gap) {
        set(at$cut[, , cut], at$cut[, , gap], as.vector(gaps[, , gap]))
      }))
      parts$cut[, , cut] <<- parts$nu[, , spec$cut_item[[cut]]] +
        rowSums(matrix(gaps[, , before], ncol = length(before)))
    }))
  }
  list(coefficients = .ftl_pack(spec, parts),
       jacobian = jacobian * rep(units$factor, each = spec$n))
}

#' The search's vector from reported estimates
#' @param spec,data The model and its data, of a replicate for one.
#' @param coefficients As `.ftl_report()` returns them.
#' @return A named vector.
#' @noRd
.ftl_unreport <- function(spec, data, coefficients) {
  units <- .ftl_units(spec, data)
  parts <- .ftl_unpack(spec, coefficients, natural = TRUE)
  origin <- .ftl_origin(spec, data, parts)
  if (spec$cumulative) {
    further <- parts$cut
    invisible(lapply(seq_along(spec$cut_item), function(cut) {
      first <- cut == 1L || spec$cut_item[[cut - 1L]] != spec$cut_item[[cut]]
      below <- if (first) parts$nu[, , spec$cut_item[[cut]]] else further[, , cut - 1L]
      parts$cut[, , cut] <<- log(further[, , cut] - below)
    }))
  }
  parts$logit <- parts$logit + origin$logit
  parts$omega <- parts$omega + origin$omega
  parts$nu <- sweep(parts$nu, 3L, origin$nu, "+")
  packed <- .ftl_pack(spec, parts)
  (packed - units$shift) / units$factor
}

#' Labels from random centres
#'
#' Every unit joins the nearest of `k` units drawn at random.
#' @param values A units-by-variables matrix.
#' @param k Number of labels.
#' @return An integer vector.
#' @noRd
.ftl_labels <- function(values, k) {
  if (k == 1L) return(rep(1L, nrow(values)))
  distinct <- which(!duplicated(values))
  if (length(distinct) < k) return(sample(rep_len(seq_len(k), nrow(values))))
  centres <- values[distinct[sample.int(length(distinct), k)], , drop = FALSE]
  distance <- vapply(seq_len(k), function(one) {
    rowSums(sweep(values, 2L, centres[one, ])^2)
  }, numeric(nrow(values)))
  max.col(-matrix(distance, ncol = k), ties.method = "random")
}

#' Starting values from a random partition
#' @param spec,data The model and its data.
#' @return A packed vector.
#' @noRd
.ftl_start <- function(spec, data) {
  k <- spec$n_profiles
  g <- spec$n_group_classes
  y <- data$y
  size <- tabulate(data$cluster, data$n_clusters)
  group <- .ftl_labels(rowsum(y, data$cluster) / size, g)[data$cluster]
  label <- integer(data$n)
  invisible(lapply(split(seq_len(data$n), group), function(rows) {
    label[rows] <<- .ftl_labels(y[rows, , drop = FALSE], k)
  }))
  # The mean of a cell; one nobody is in takes the overall mean.
  cell <- (group - 1L) * k + label
  counts <- tabulate(cell, k * g)
  means <- matrix(rep(colMeans(y), each = k * g), k * g)
  sums <- rowsum(y, cell)
  held <- as.integer(rownames(sums))
  means[held, ] <- sums / counts[held]
  # The first principal component as loadings with the first one at one.
  component <- function(covariance) {
    found <- eigen(covariance, symmetric = TRUE)
    loading <- sqrt(max(found$values[[1L]], 0.05)) * found$vectors[, 1L]
    loading <- loading * (if (loading[[1L]] < 0) -1 else 1)
    reference <- max(loading[[1L]], 0.3 * max(abs(loading)))
    list(loading = c(1, loading[-1L] / reference), sd = reference)
  }
  residual <- y - means[cell, , drop = FALSE]
  share <- pmax(tabulate(label, k), 1) / data$n
  parts <- list(logit = log(share / share[[1L]]), slope = c(0, rep(0.5, k - 1L)),
                omega = log(pmax(tabulate(group, g), 1) / max(sum(group == 1L), 1)),
                alpha = numeric(k), between = numeric(spec$d), sd = 0,
                member = 0 * spec$index$member, group = 0 * spec$index$group,
                beta = 0 * spec$index$beta, kappa = 0 * spec$index$kappa,
                cut = 0 * spec$index$cut, direct = 0 * spec$index$direct)
  if (!identical(spec$family, "gaussian")) {
    parts <- utils::modifyList(parts, .ftl_item_starts(spec, data, cell))
    parts$within <- rep(1, spec$d)
    parts$psi <- rep(if (all(spec$kind == "count")) 0.25 else 1, k)
    parts$theta <- matrix(1, k, spec$d)
    if (identical(spec$design, "factor")) {
      parts$between <- rep(1, spec$d)
      parts$sd <- if (all(spec$kind == "count")) 0.3 else 0.6
    }
    if (identical(spec$intercepts, "equal")) {
      sign <- ifelse(spec$kind == "count", 1, -1)
      apart <- vapply(seq_len(k), function(one) {
        mean(sign * (parts$nu[one, 1L, ] - parts$nu[1L, 1L, ]))
      }, numeric(1))
      parts$alpha <- apart
      parts$nu <- parts$nu[rep(1L, k), , , drop = FALSE]
      parts$cut <- parts$cut[rep(1L, k), , , drop = FALSE]
    }
    return(.ftl_pack(spec, parts))
  }
  if (identical(spec$design, "factor")) {
    centres <- rowsum(residual, data$cluster) / size
    between <- component(stats::cov(centres))
    parts$between <- between$loading
    parts$sd <- between$sd
    residual <- residual - centres[data$cluster, , drop = FALSE]
  }
  if (identical(spec$intercepts, "equal")) {
    apart <- sweep(means, 2L, means[1L, ])
    parts$alpha <- drop(apart %*% parts$between) / sum(parts$between^2)
    means <- means[rep(1L, k), , drop = FALSE]
  }
  covariance <- stats::cov(residual)
  if (is.matrix(spec$index$within)) {
    parts$nu <- array(means, c(k, g, spec$d))
    return(.ftl_pack(spec, .ftl_wide_start(spec, parts, covariance)))
  }
  within <- component(covariance)
  parts$within <- within$loading
  parts$psi <- rep(0.8 * within$sd^2, k)
  parts$theta <- matrix(pmax(diag(covariance) - parts$within^2 * parts$psi[[1L]],
                             0.1 * diag(covariance), 0.01), k, spec$d, byrow = TRUE)
  parts$nu <- array(means, c(k, g, spec$d))
  .ftl_pack(spec, parts)
}

#' Bounds of the search, on the standardized scale
#' @param spec The model.
#' @param min_variance The smallest variance.
#' @return A list with `lower` and `upper`.
#' @noRd
.ftl_bounds <- function(spec, min_variance) {
  lower <- rep(-Inf, spec$n)
  upper <- rep(Inf, spec$n)
  at <- spec$index
  variances <- stats::na.omit(c(at$psi, at$theta))
  lower[variances] <- log(min_variance)
  # The diagonal of L, of a factor covariance L L', as a logarithm.
  if (!is.null(at$chol)) {
    pairs <- .ftl_wide_pairs(ncol(at$within))
    lower[at$chol[, pairs[, 1L] == pairs[, 2L]]] <- 0.5 * log(min_variance)
  }
  logits <- stats::na.omit(c(at$logit, at$omega, if (!identical(spec$family, "gaussian")) {
    c(at$nu, at$cut)
  }))
  # So far out, a cluster or a covariate (standardized) decides the profile or the class alone.
  logits <- c(logits, stats::na.omit(c(at$slope, at$member, at$group)))
  lower[logits] <- -15
  upper[logits] <- 15
  # The log of the gap between two cumulative thresholds.
  if (spec$cumulative) {
    lower[at$cut] <- log(1e-4)
    upper[at$cut] <- log(30)
  }
  list(lower = lower, upper = upper)
}

#' Which estimates are on a boundary
#' @param spec,theta The model and its estimates, standardized.
#' @param bounds Result of `.ftl_bounds()`.
#' @return A logical vector.
#' @noRd
.ftl_held <- function(spec, theta, bounds) {
  found <- .ftl_edge(spec, theta, bounds)
  found$edge | found$idle
}

#' Maximize from one point
#' @param spec,data,rules,bounds The model, its data, the rules and bounds.
#' @param theta The starting point.
#' @param max_iter,tol Limits.
#' @return A list with `theta`, `value` and `converged`.
#' @noRd
.ftl_climb <- function(spec, data, rules, bounds, theta, max_iter, tol) {
  # The search asks for the value and then the gradient at the same point: one
  # evaluation serves both.
  last <- NULL
  evaluate <- function(at) {
    if (!identical(last$theta, unname(at))) {
      last <<- c(list(theta = unname(at)), .ftl_evaluate(spec, at, data, rules, scores = TRUE))
    }
    last
  }
  found <- .latents_quasi_newton(
    theta, bounds$lower,
    value = function(at) {
      value <- evaluate(at)$value
      if (is.finite(value)) -value else .Machine$double.xmax / 1e10
    },
    gradient = function(at) {
      total <- -colSums(evaluate(at)$scores)
      # A wall, not a likelihood: a finite slope to step back from it.
      total[!is.finite(total)] <- 0
      total
    }, tol, list(maxit = max(max_iter, 1L), pgtol = 0,
                 factr = max(10, 1e-2 * tol / .Machine$double.eps)),
    scale = data$n_observed, upper = bounds$upper)
  list(theta = stats::setNames(found$par, spec$names), value = -found$value,
       converged = found$improved && found$converged)
}

#' Newton steps at the maximum, with the information there
#' @param spec,data,rules,bounds,theta As for `.ftl_climb()`.
#' @return The result of `.latents_newton_finish()`.
#' @noRd
.ftl_newton <- function(spec, data, rules, bounds, theta) {
  .latents_newton_finish(
    theta, value = function(at) .ftl_evaluate(spec, at, data, rules)$value,
    scores = function(at) .ftl_evaluate(spec, at, data, rules, scores = TRUE)$scores,
    held = function(at) .ftl_held(spec, at, bounds), lower = bounds$lower,
    upper = bounds$upper)
}

#' The reported start taken to its maximum
#'
#' Estimates without a finite maximum go to their bound, and Newton steps end
#' the climb. Where the score is not zero then, or the information is not
#' positive definite, the search had stopped on a small change of the
#' likelihood, short of a maximum: it goes on from there with a tighter
#' tolerance, twice at most.
#' @param spec,data,rules,bounds,theta As for `.ftl_climb()`.
#' @param controls The controls of the search.
#' @param remaining How many more times the search may go on.
#' @return The result of `.latents_newton_finish()`.
#' @noRd
.ftl_finish <- function(spec, data, rules, bounds, theta, controls, remaining = 2L) {
  theta <- .ftl_follow(spec, theta, bounds, function(at) .ftl_evaluate(spec, at, data, rules)$value)
  finished <- .ftl_newton(spec, data, rules, bounds, theta)
  free <- !finished$held
  definite <- !is.null(tryCatch(
    .inference_invert(finished$information[free, free, drop = FALSE]),
    latents_singular_information = function(condition) NULL))
  if (remaining == 0L || (definite && finished$max_score < 1e-3)) return(finished)
  further <- .ftl_climb(spec, data, rules, bounds, finished$theta, controls$max_iter,
                        min(controls$tol, 1e-12))
  if (further$value <= finished$value) return(finished)
  again <- .ftl_finish(spec, data, rules, bounds, further$theta, controls, remaining - 1L)
  if (again$value >= finished$value) again else finished
}

#' The best start that the finer grid leaves inside the bounds
#' @param starts The candidates, the best one first.
#' @param refine A function of a start: its refined result.
#' @param outside A function of a result: whether it went to a bound where the
#'   likelihood has no maximum.
#' @return The first result that did not, or that of the first start.
#' @noRd
.ftl_first_inside <- function(starts, refine, outside) {
  first <- refine(starts[[1L]])
  if (!outside(first)) return(first)
  Reduce(function(found, start) {
    if (!outside(found)) return(found)
    another <- refine(start)
    if (outside(another)) found else another
  }, starts[-1L], first)
}

#' How many starts reached the reported maximum
#' @param values,completed The starts' log likelihoods, and which were run to
#'   the end.
#' @param best The start the reported fit came from; it counts.
#' @param reported The reported fit's log likelihood on the starts' grid.
#' @param tolerance How far apart two values of one maximum may be.
#' @return A count.
#' @noRd
.ftl_replicated <- function(values, completed, best, reported, tolerance) {
  moved <- abs(values[[best]] - reported) > tolerance
  target <- if (moved) reported else values[[best]]
  sum((completed & abs(values - target) <= tolerance) | seq_along(values) == best)
}

#' Profiles and classes of clusters by decreasing size, effects positive
#' @param spec,theta The model and its estimates.
#' @param evaluation `.ftl_evaluate()` with posteriors.
#' @param keep_order Whether the profiles and classes keep their numbers (a
#'   fit started from given estimates); the signs are still made positive.
#' @return The packed vector of the same model, relabelled.
#' @noRd
.ftl_relabel <- function(spec, theta, evaluation, keep_order = FALSE) {
  parts <- .ftl_unpack(spec, theta)
  profile <- if (keep_order) seq_len(spec$n_profiles) else order(-colSums(evaluation$profiles))
  group <- if (spec$n_group_classes > 1L && !keep_order) {
    order(-colSums(evaluation$group_classes))
  } else seq_len(spec$n_group_classes)
  rebase <- function(values, order) values[order] - values[[order[[1L]]]]
  base <- parts$alpha[[profile[[1L]]]]
  parts$nu <- parts$nu[profile, group, , drop = FALSE]
  parts$cut <- parts$cut[profile, group, , drop = FALSE]
  if (identical(spec$intercepts, "equal")) {
    # A threshold is taken from the linear value, an intercept added to it.
    moved <- ifelse(spec$kind %in% c("binary", "ordinal"), -1, 1) * parts$between * base
    parts$nu <- sweep(parts$nu, 3L, moved, "+")
    if (!spec$cumulative) parts$cut <- sweep(parts$cut, 3L, moved[spec$cut_item], "+")
  }
  parts$alpha <- rebase(parts$alpha, profile)
  parts$logit <- rebase(parts$logit, profile)
  parts$slope <- rebase(parts$slope, profile)
  parts$omega <- rebase(parts$omega, group)
  rebase_rows <- function(rows, order) {
    sweep(rows[order, , drop = FALSE], 2L, rows[order[[1L]], ])
  }
  parts$member <- rebase_rows(parts$member, profile)
  parts$group <- rebase_rows(parts$group, group)
  parts$psi <- parts$psi[profile]
  if (!is.null(parts$chol)) parts$chol <- parts$chol[profile, , drop = FALSE]
  if (!is.null(parts$direct)) parts$direct <- parts$direct[profile, , , drop = FALSE]
  parts$theta <- parts$theta[profile, , drop = FALSE]
  # The sign of a standard deviation and of the logit effect is free.
  parts$sd <- abs(parts$sd)
  parts$slope <- parts$slope * (if (parts$slope[[which.max(abs(parts$slope))]] < 0) -1 else 1)
  .ftl_pack(spec, parts)
}

#' A two-level factor mixture's replicate start: the full-sample estimates
#'
#' The fit's estimates, in the units of the data, are carried to the
#' replicate's standardized scale and climbed from on the coarse grid.
#' @param spec,data The replicate's model and data.
#' @param bounds Result of `.ftl_bounds()`.
#' @param climb A function of a packed vector: the screening search from it.
#' @return The screened search from the estimates, or `NULL`: outside a
#'   replicate's fit, for a model that is not the fit's, and where the
#'   search from the estimates has no finite likelihood; the replicate then
#'   has the starts of the fit.
#' @noRd
.ftl_replicate_start <- function(spec, data, bounds, climb) {
  fit <- .latents_replicate_warm("latents_fmm_two_level")
  if (is.null(fit) || is.null(fit$coefficients)) return(NULL)
  found <- tryCatch({
    stopifnot(identical(spec$names, fit$spec$names), identical(spec$family, fit$spec$family),
              identical(spec$design, fit$spec$design))
    theta <- .ftl_unreport(spec, data, fit$coefficients)
    stopifnot(all(is.finite(theta)))
    climb(stats::setNames(pmin(pmax(theta, bounds$lower), bounds$upper), spec$names))
  }, error = \(condition) NULL)
  if (is.null(found) || !is.finite(found$value)) return(NULL)
  .latents_replicate_taken()
  found
}

#' Fit a two-level factor mixture
#' @param spec,data The model and its data.
#' @param controls `n_starts`, `max_iter`, `tol`, `min_variance`.
#' @return A list: the estimates on the standardized scale (`theta`), the
#'   final `rules`, `information`, `held`, `max_score`, `value`, the `starts`
#'   table, `converged`, `quadrature_error` and `n_best_replicated`.
#' @noRd
.ftl_search <- function(spec, data, controls) {
  bounds <- .ftl_bounds(spec, controls$min_variance)
  rules_of <- function(counts) lapply(counts, .ftl_rule)
  # A coarse grid finds the maximum, the fine one below settles it.
  coarse <- rules_of(c(person = 29L, factor = 29L, logit = 15L))
  items <- !identical(spec$family, "gaussian")
  # One integral inside another: the search takes fewer nodes of each.
  nested <- items && identical(spec$design, "factor")
  if (nested) coarse <- rules_of(c(person = 21L, factor = 21L, logit = 15L))
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates (R/replicate-weights.R).
  warm <- .ftl_replicate_start(spec, data, bounds, function(theta) {
    .ftl_climb(spec, data, coarse, bounds, theta, min(controls$max_iter, 30L), controls$tol)
  })
  screened <- if (!is.null(warm)) list(warm) else lapply(seq_len(controls$n_starts), function(start) {
    .ftl_climb(spec, data, coarse, bounds, .ftl_start(spec, data),
               min(controls$max_iter, 30L), controls$tol)
  })
  values <- vapply(screened, `[[`, numeric(1), "value")
  # Where the unique variances differ over the profiles the likelihood has no
  # bound as one of them goes to zero: a start that went there comes last.
  degenerate <- function(found) {
    unique <- unique(as.vector(spec$index$theta))
    identical(spec$unique_variances, "varying") &&
      any(found$theta[unique] <= bounds$lower[unique] + 1e-3)
  }
  finalists <- utils::head(order(vapply(screened, degenerate, logical(1)), -values),
                           max(2L, ceiling(controls$n_starts / 4)))
  results <- lapply(seq_along(screened), function(start) {
    found <- screened[[start]]
    if (!start %in% finalists) return(c(found, stage = "screened"))
    if (!found$converged && controls$max_iter > 30L) {
      found <- .ftl_climb(spec, data, coarse, bounds, found$theta, controls$max_iter,
                          controls$tol)
    }
    c(found, stage = "completed")
  })
  values <- vapply(results, `[[`, numeric(1), "value")
  completed <- vapply(results, `[[`, character(1), "stage") == "completed"
  converged <- vapply(results, `[[`, logical(1), "converged")
  inside <- completed & !vapply(results, degenerate, logical(1))
  candidates <- if (any(inside)) inside else completed
  if (any(candidates & converged)) candidates <- candidates & converged
  best <- which(candidates)[which.max(values[candidates])]
  # Doubling the nodes of one rule at a time until none moves the likelihood.
  settle <- function(theta, counts, remaining) {
    rules <- rules_of(counts)
    climbed <- .ftl_climb(spec, data, rules, bounds, theta, controls$max_iter, controls$tol)
    used <- c(if (items) "person", if (identical(spec$design, "factor")) "factor",
              if (identical(spec$design, "factor") && spec$n_profiles > 1L) "logit")
    errors <- vapply(used, function(name) {
      finer <- counts
      finer[[name]] <- 2L * counts[[name]] - 1L
      abs(.ftl_evaluate(spec, climbed$theta, data, rules_of(finer))$value - climbed$value)
    }, numeric(1))
    coarse_rules <- names(errors)[errors > 1e-5]
    if (length(coarse_rules) == 0L || remaining == 0L) {
      return(c(climbed, list(rules = rules, error = max(errors, 0))))
    }
    counts[coarse_rules] <- 2L * counts[coarse_rules] - 1L
    settle(climbed$theta, counts, remaining - 1L)
  }
  refine <- function(start) {
    settled <- settle(results[[start]]$theta, if (nested) {
      c(person = 29L, factor = 29L, logit = 29L)
    } else c(person = 57L, factor = 57L, logit = 29L), 4L)
    # A fit started from estimates keeps the order of their classes.
    theta <- .ftl_relabel(spec, settled$theta, .ftl_evaluate(spec, settled$theta, data,
                                                             settled$rules, posterior = TRUE),
                          keep_order = !is.null(warm))
    list(start = start, settled = settled,
         finished = .ftl_finish(spec, data, settled$rules, bounds, theta, controls))
  }
  others <- setdiff(which(candidates & inside), best)
  refined <- .ftl_first_inside(c(best, others[order(-values[others])]), refine,
                               function(found) degenerate(found$finished))
  best <- refined$start
  settled <- refined$settled
  finished <- refined$finished
  finished$edge <- .ftl_edge(spec, finished$theta, bounds)
  # The maximum is reached where the score is zero, whatever the search's own
  # rule said of its last step.
  reached <- finished$max_score < 1e-3
  # The finer grid, or the last climb, can take the best start to another
  # maximum than it had reached: the starts are counted against the reported one,
  # on the grid they were climbed on.
  reported <- .ftl_evaluate(spec, finished$theta, data, coarse)$value
  replicated <- .ftl_replicated(values, completed, best, reported,
                                .latents_replication_tolerance(data$n_observed))
  # Compared on the grid every start was climbed on.
  passed_over <- .latents_passed_over(values - data$jacobian, converged, completed,
                                      max(values[[best]], reported) - data$jacobian,
                                      .latents_replication_tolerance(data$n_observed))
  values[[best]] <- finished$value
  converged[[best]] <- reached
  c(finished, list(
    rules = settled$rules, quadrature_error = settled$error,
    converged = reached, passed_over = passed_over,
    n_best_replicated = replicated,
    starts = data.frame(start = seq_along(results), log_likelihood = values - data$jacobian,
                        converged = converged,
                        stage = vapply(results, `[[`, character(1), "stage"),
                        selected = seq_along(results) == best)))
}

#' The controls a two-level factor mixture takes in `...`
#' @return A character vector.
#' @noRd
.ftl_controls <- function() {
  c("n_starts", "max_iter", "tol", "min_variance", "missing", "seed", "ordinal_model")
}

#' The covariates of a two-level factor mixture, by what they predict
#'
#' A predictor of the factor belongs to the level it varies at: one that is
#' the same for everyone in a cluster predicts the cluster factor where there
#' is one, any other the person's factor.
#' @param data The rows of the caller's data that are fitted.
#' @param cluster Each row's cluster, `1..J`.
#' @param vars The indicators.
#' @param terms The caller's `profile_covariates`, `group_covariates` and
#'   `factor_regressions`.
#' @param random Whether the clusters have a factor.
#' @return A list of matrices, `member`, `group`, `within` and `between`,
#'   without the empty ones; raises the conditions of
#'   `.fms_check_covariates()`.
#' @noRd
.ftl_covariates <- function(data, cluster, vars, terms, random) {
  bad <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_argument", call = NULL))
  }
  invisible(lapply(c("profile_covariates", "group_covariates"), function(name) {
    names <- terms[[name]]
    if (length(names) > 0L && (!is.character(names) || anyNA(names) || anyDuplicated(names))) {
      bad("`%s` must be a character vector that names each column once.", name)
    }
  }))
  regressions <- .fms_parse_terms(terms$factor_regressions, "factor_regressions")
  if (!all(regressions$outcome == "factor_1") || any(regressions$predictor == "factor_1")) {
    bad(paste("Each term of `factor_regressions` must regress the factor, `factor_1`, on",
              "columns of `data`, as in \"factor_1 ~ age\"."))
  }
  if (any(regressions$varying)) {
    bad(paste("With `cluster`, a factor's regression is the same in every profile: give",
              "`factor_regressions` as a character vector."))
  }
  .fms_check_covariates(data, terms$profile_covariates, vars, "profile_covariates")
  .fms_check_covariates(data, regressions$predictor, vars, "factor_regressions")
  first <- !duplicated(cluster)
  clusters <- data[first, , drop = FALSE][order(cluster[first]), , drop = FALSE]
  shared <- function(names) {
    vapply(names, function(name) all(data[[name]] == clusters[[name]][cluster]), logical(1))
  }
  known <- intersect(terms$group_covariates, names(data))
  known <- known[!vapply(data[known], anyNA, logical(1))]
  if (!all(shared(known))) {
    bad(paste("`group_covariates` predict the class of a cluster, so each must have one value",
              "per cluster; this one varies within clusters: `%s`."),
        paste(known[!shared(known)], collapse = "`, `"))
  }
  .fms_check_covariates(clusters, terms$group_covariates, vars, "group_covariates")
  above <- random & shared(regressions$predictor)
  columns <- list(member = terms$profile_covariates, group = terms$group_covariates,
                  within = regressions$predictor[!above], between = regressions$predictor[above])
  .fms_check_covariates(clusters, columns$between, vars, "factor_regressions")
  columns <- Filter(length, columns)
  stats::setNames(lapply(names(columns), function(block) {
    as.matrix((if (block == "group") clusters else data)[columns[[block]]]) + 0
  }), names(columns))
}

#' The indicators of a two-level factor mixture, coded
#' @param data,vars,kinds The data, the indicators and the caller's
#'   `categorical`, `ordinal` and `count`.
#' @return A list with `family`, `kind`, `n_categories`, `values` (categories
#'   coded from 0) and `levels` (each indicator's categories as text, `NULL`
#'   where it has none).
#' @noRd
.ftl_code <- function(data, vars, kinds) {
  named <- unlist(kinds, use.names = FALSE)
  if (length(named) == 0L) {
    return(list(family = "gaussian", kind = rep("gaussian", length(vars)),
                n_categories = rep(NA_integer_, length(vars)), values = as.matrix(data[vars]),
                levels = NULL))
  }
  problem <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_data", call = NULL))
  }
  kind <- ifelse(vars %in% kinds$categorical, "binary",
                 ifelse(vars %in% kinds$ordinal, "ordinal", "count"))
  # Missing values are judged by the caller, with those of `categorical`.
  extra <- .latents_prepare_extra(data, kinds$ordinal, kinds$count, "fiml")
  levels <- lapply(stats::setNames(seq_along(vars), vars), function(item) {
    name <- vars[[item]]
    if (kind[[item]] == "count") return(NULL)
    if (kind[[item]] == "ordinal") return(as.character(extra$ordinal_levels[[name]]))
    found <- sort(unique(stats::na.omit(data[[name]])))
    if (length(found) != 2L) {
      problem("`%s` has %d distinct values; a binary indicator has two.", name, length(found))
    }
    as.character(found)
  })
  values <- vapply(seq_along(vars), function(item) {
    name <- vars[[item]]
    as.numeric(switch(kind[[item]], count = extra$count[, name],
                      ordinal = extra$ordinal[, name] - 1,
                      binary = match(data[[name]], sort(unique(stats::na.omit(data[[name]])))) - 1))
  }, numeric(nrow(data)))
  n_categories <- ifelse(kind == "count", NA_integer_, lengths(levels))
  # An ordinal indicator of two categories is a binary one.
  kind[kind == "ordinal" & n_categories == 2L] <- "binary"
  list(family = if (all(kind == "binary")) "binary" else "items", kind = kind,
       n_categories = n_categories, values = matrix(values, nrow(data), length(vars),
                                                    dimnames = list(NULL, vars)),
       levels = levels)
}

#' Check a call and fit its two-level factor mixture
#' @param data,vars,n_profiles,n_factors As for [fmm()].
#' @param switches The matched `loadings`, `intercepts` and
#'   `factor_variances`, and the matched `variance_model`.
#' @param kinds The caller's `categorical`, `ordinal` and `count`.
#' @param terms The caller's `profile_covariates`, `group_covariates`,
#'   `factor_regressions` and `direct_effects`.
#' @param cluster,n_group_classes As for [fmm()].
#' @param refused A named logical vector: what the model does not take, and
#'   whether it was asked for.
#' @param controls The arguments in `...`.
#' @param call The caller's call.
#' @param rotation As for [fmm()].
#' @return A `latents_fmm_two_level` fit.
#' @noRd
.ftl_entry <- function(data, vars, n_profiles, n_factors, switches, kinds, terms, cluster,
                       n_group_classes, refused, controls, call, rotation = "none") {
  .latents_require(
    "`cluster` must be a single column name of `data`, not one of `vars`" =
      is.character(cluster) && length(cluster) == 1L && !is.na(cluster) &&
      cluster %in% names(data) && !cluster %in% vars,
    "`n_group_classes` must be a single positive integer" = .mixture_is_count(n_group_classes),
    "With `cluster`, `n_factors` must be a single positive whole number: the factors of a two-level factor mixture are exploratory" =
      .mixture_is_count(n_factors),
    "A two-level factor mixture needs at least three indicators" = length(vars) >= 3L,
    "`categorical`, `ordinal` and `count` must be character vectors of names in `vars`" =
      all(vapply(kinds, function(names) {
        is.character(names) && !anyNA(names) && all(names %in% vars)
      }, logical(1))),
    "An indicator can be named in only one of `categorical`, `ordinal` and `count`" =
      !anyDuplicated(unlist(kinds, use.names = FALSE)),
    "Every argument in `...` must be named" =
      length(controls) == 0L ||
      (!is.null(names(controls)) && all(nzchar(names(controls)))))
  named <- unlist(kinds, use.names = FALSE)
  gaussian <- length(named) == 0L
  refused <- c(
    refused, .ftl_wide_refused(n_factors, length(vars), gaussian, terms),
    "loadings that differ across profiles (`loadings`)" = !identical(switches$loadings, "equal"),
    "`factor_variances = \"zero\"`" = identical(switches$factor_variances, "zero"),
    "a `variance_model` other than \"equal\" and \"varying\"" =
      !switches$variance_model %in% c("equal", "varying"),
    "`variance_model = \"varying\"` with categorical indicators, which have no unique variances" =
      !gaussian && identical(switches$variance_model, "varying"),
    "continuous indicators beside `categorical`, `ordinal` or `count` ones" =
      !gaussian && !setequal(named, vars),
    "`factor_regressions` with `categorical`, `ordinal` or `count` indicators" =
      !gaussian && length(terms$factor_regressions) > 0L,
    "`profile_covariates` with one profile" =
      length(terms$profile_covariates) > 0L && n_profiles == 1,
    "`group_covariates` without classes of clusters (give `n_group_classes` of 2 or more)" =
      length(terms$group_covariates) > 0L && n_group_classes == 1,
    "`intercepts = \"equal\"` with classes of clusters, whose means differ" =
      identical(switches$intercepts, "equal") && n_group_classes > 1)
  unknown <- setdiff(names(controls), .ftl_controls())
  if (any(refused) || length(unknown) > 0L) {
    stop(errorCondition(sprintf(paste(
      "With `cluster`, `fmm()` fits a two-level factor mixture, which does not take %s.%s"),
      paste(c(names(refused)[refused], sprintf("`%s`", unknown)), collapse = "; "),
      if (length(unknown) == 0L) "" else sprintf(
        " Its controls are %s.", paste(sprintf("`%s`", .ftl_controls()), collapse = ", "))),
      class = "latents_bad_argument", call = NULL))
  }
  ordinal_model <- .latents_match_arg(controls$ordinal_model, c("adjacent", "cumulative"),
                                      "ordinal_model")
  controls <- utils::modifyList(
    list(n_starts = 20L, max_iter = 1000L, tol = 1e-8, min_variance = 1e-4), controls)
  missing <- .latents_match_arg(controls$missing, c("error", "fiml"), "missing")
  positive <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
  }
  .latents_require(
    "`n_starts` must be a single positive integer" = .mixture_is_count(controls$n_starts),
    "`max_iter` must be a single positive integer" = .mixture_is_count(controls$max_iter),
    "`tol` must be a single positive number" = positive(controls$tol),
    "`min_variance` must be a single positive number" = positive(controls$min_variance))
  .multilpa_check_seed(controls$seed)
  rotation <- .ftl_rotation_spec(rotation, vars, n_factors, switches$factor_variances,
                                 n_profiles, controls$seed)
  problem <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_data", call = NULL))
  }
  data <- as.data.frame(data)
  group <- data[[cluster]]
  if (!is.atomic(group) || !is.null(dim(group))) {
    problem("`%s` must be a vector that names the cluster of each person.", cluster)
  }
  if (anyNA(group)) problem("`%s` has missing values: every person needs a cluster.", cluster)
  code <- .ftl_code(data, vars, kinds)
  coded <- code$values
  if (anyNA(coded) && identical(missing, "error")) {
    problem(paste("The indicators have missing values. `missing = \"fiml\"` fits the model",
                  "to the observed ones, missing at random."))
  }
  if (any(is.infinite(coded))) problem("The indicators must be finite.")
  used <- rowSums(!is.na(coded)) > 0L
  coded <- coded[used, , drop = FALSE]
  .fmm_check_profile_count(coded, n_profiles)
  if (gaussian) {
    flat <- vapply(vars, function(name) {
      !isTRUE(stats::sd(coded[, name], na.rm = TRUE) > 0)
    }, logical(1))
    if (any(flat)) problem("`%s` does not vary.", paste(vars[flat], collapse = "`, `"))
  }
  values <- sort(unique(group[used]))
  if (length(values) < 2L * max(n_group_classes, 1) || length(values) >= nrow(coded)) {
    problem(paste("`%s` has %d clusters of %d persons: a two-level model needs several",
                  "clusters, and clusters of more than one person."), cluster,
            length(values), nrow(coded))
  }
  member <- match(group[used], values)
  covariates <- .ftl_covariates(data[used, , drop = FALSE], member, vars, terms,
                                n_group_classes == 1)
  direct <- .ftl_direct_terms(data[used, , drop = FALSE], vars, terms$direct_effects,
                              unlist(lapply(covariates[c("within", "between")], colnames)))
  covariates$direct <- direct$values
  spec <- .ftl_spec(vars, code$family, as.integer(n_profiles), as.integer(n_group_classes),
                    switches$intercepts, switches$factor_variances,
                    if (gaussian) switches$variance_model else "equal", code$kind,
                    code$n_categories,
                    identical(ordinal_model, "cumulative") && any(code$kind == "ordinal"),
                    lapply(covariates, colnames), direct$terms, as.integer(n_factors))
  ready <- .ftl_data(coded, member, spec, covariates)
  found <- .mixture_with_seed(controls$seed, .ftl_search(spec, ready, controls))
  fit <- .ftl_assemble(spec, ready, found, list(
    cluster = cluster, cluster_values = values, used = which(used), call = call,
    levels = code$levels, ordinal_model = if (any(code$kind == "ordinal")) ordinal_model,
    response = if (identical(code$family, "binary")) {
      vapply(code$levels, `[[`, character(1), 2L)
    }))
  # The rotation of the factors of the person (R/factor-rotation-models.R).
  .latents_rotate_model(fit, rotation)
}

#' Build the fit
#' @param spec,data,found The model, its data and `.ftl_search()`'s result.
#' @param fields Further fields.
#' @return A `latents_fmm_two_level` fit; warns of non-convergence
#'   (`latents_unconverged`), an unsettled integral (`latents_quadrature`) and
#'   boundary estimates (`latents_boundary`).
#' @noRd
.ftl_assemble <- function(spec, data, found, fields) {
  report <- .ftl_report(spec, data, found$theta)
  evaluation <- .ftl_evaluate(spec, found$theta, data, found$rules, scores = TRUE,
                              posterior = TRUE)
  log_likelihood <- evaluation$value - data$jacobian
  warn <- function(class, ...) {
    warning(warningCondition(sprintf(...), class = class, call = NULL))
  }
  if (!found$converged) {
    warn("latents_unconverged", paste(
      "The largest derivative of the log likelihood at the reported estimates is",
      "%.2g, not zero: they are not at a maximum. Raise `max_iter` or `n_starts`,",
      "or check the starts table."), found$max_score)
  }
  if (found$quadrature_error > 1e-3) {
    warn("latents_quadrature", paste(
      "The numerical integration is off by about %.2g log-likelihood units at its most",
      "nodes; a cluster may be very large."), found$quadrature_error)
  }
  free <- !found$held
  singular <- found$converged && any(free) && is.null(tryCatch(
    .inference_invert(found$information[free, free, drop = FALSE]),
    latents_singular_information = function(condition) NULL))
  if (singular) {
    warn("latents_unidentified", paste(
      "The observed information is not positive definite: a parameter is not",
      "determined by these data, and standard errors are withheld."))
  }
  k <- length(found$theta)
  if (!is.null(evaluation$effects)) {
    evaluation$effects[, 1:2] <- evaluation$effects[, 1:2] * (data$scale[[1L]] %||% 1)
  }
  fit <- structure(c(fields, list(
    spec = spec, data = data, vars = spec$vars, family = spec$family,
    n_profiles = spec$n_profiles, n_group_classes = spec$n_group_classes,
    theta = found$theta, coefficients = report$coefficients, jacobian = report$jacobian,
    information = found$information, held = found$held, edge = found$edge,
    singular_information = singular, passed_over = found$passed_over, scores = evaluation$scores,
    rules = found$rules, posteriors = evaluation$profiles,
    group_posteriors = evaluation$group_classes, effects = evaluation$effects,
    log_likelihood = log_likelihood, n_parameters = k,
    n_observations = data$n, n_clusters = data$n_clusters,
    aic = -2 * log_likelihood + 2 * k, bic = -2 * log_likelihood + log(data$n) * k,
    converged = found$converged, boundary = any(found$held), max_score = found$max_score,
    quadrature_error = found$quadrature_error, starts = found$starts,
    n_best_replicated = found$n_best_replicated)), class = "latents_fmm_two_level")
  .latents_bound_warning(.ftl_bound_rows(fit), fit$converged && !singular)
  fit
}

#' Covariance of the packed estimates, in the indicators' units
#' @param fit A `latents_fmm_two_level` fit.
#' @param type `"observed"` or `"robust"` (clusters as the units).
#' @param held Whether the rows of the estimates on a boundary are `NA`;
#'   otherwise they are as they follow from the others (a threshold a held gap
#'   above another moves with it).
#' @return A named matrix, `NA` for an estimate on a boundary, except a
#'   threshold that meets the one before it: that one's covariances. Raises
#'   `latents_no_converge` for a fit that did not converge.
#' @noRd
.ftl_vcov <- function(fit, type = "observed", held = TRUE) {
  if (!isTRUE(fit$converged)) {
    stop(errorCondition(paste(
      "This fit did not converge, so it has no Wald covariance; fit it with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  free <- !fit$held
  covariance <- matrix(NA_real_, fit$spec$n, fit$spec$n,
                       dimnames = list(fit$spec$names, fit$spec$names))
  bread <- .inference_invert(fit$information[free, free, drop = FALSE])
  covariance[free, free] <- if (identical(type, "observed")) bread else {
    scores <- fit$scores[, free, drop = FALSE]
    .inference_require_rank(scores, paste(
      "There are fewer clusters than parameters, or their scores are collinear;",
      "robust inference is unavailable."))
    .inference_sandwich(bread, crossprod(scores), nrow(scores))
  }
  # An estimate moves with the held ones of its row of the Jacobian only where
  # it is one of them.
  jacobian <- fit$jacobian[, free, drop = FALSE]
  covariance[] <- tcrossprod(jacobian %*% covariance[free, free, drop = FALSE], jacobian)
  if (held) {
    # A fit of an earlier version does not say which thresholds are tied.
    without <- fit$held & !(fit$edge$tied %||% rep(FALSE, fit$spec$n))
    covariance[without, ] <- NA_real_
    covariance[, without] <- NA_real_
  }
  covariance
}

#' Every quantity of the model on its own scale
#' @param fit A `latents_fmm_two_level` fit.
#' @param theta The packed vector, in the indicators' units.
#' @return A data frame: `block`, `level`, `profile`, `group_class`,
#'   `indicator`, `cut` (the number of a threshold, or of a category),
#'   `predictor`, `estimate`, `kind` (of its interval) and `free`.
#' @noRd
.ftl_natural <- function(fit, theta = fit$coefficients) {
  spec <- fit$spec
  parts <- .ftl_unpack(spec, theta, natural = TRUE)
  k <- spec$n_profiles
  g <- spec$n_group_classes
  random <- identical(spec$design, "factor")
  block <- function(name, estimate, level = NA_character_, profile = NA_integer_,
                    group = NA_integer_, indicator = NA_character_, kind = "plain",
                    free = TRUE, cut = NA_integer_, predictor = NA_character_,
                    factor = NA_character_, with = NA_character_) {
    if (length(estimate) == 0L) return(NULL)
    data.frame(block = name, level = level, profile = profile, group_class = group,
               factor = factor, with = with,
               indicator = indicator, cut = cut, predictor = predictor,
               estimate = as.vector(estimate), kind = kind, free = free)
  }
  # Several factors of the person and direct effects
  # (R/factor-mixture-twolevel-factors.R).
  wide <- .ftl_wide_natural(spec, parts, block)
  direct_mean <- .ftl_direct_mean(spec, fit$data, parts)
  cells <- expand.grid(group = seq_len(g), profile = seq_len(k), item = seq_len(spec$d))
  cells <- cells[order(cells$group, cells$profile, cells$item), ]
  at <- cbind(cells$profile, cells$group, cells$item)
  named_group <- if (g > 1L) cells$group else NA_integer_
  shared <- identical(spec$intercepts, "equal")
  shown <- if (shared) which(cells$profile == 1L) else seq_len(nrow(cells))
  origin <- .ftl_origin(spec, fit$data, parts)
  # The mean, or the distribution, of an indicator in a cell, at the average
  # covariates.
  responses <- if (identical(spec$family, "gaussian")) {
    data.frame(profile = cells$profile, group = cells$group, item = cells$item,
               category = NA_integer_,
               estimate = parts$nu[at] + parts$between[cells$item] * parts$alpha[cells$profile] +
                 origin$nu[cells$item] + direct_mean[cbind(cells$profile, cells$item)])
  } else .ftl_distributions(spec, parts, fit$rules$person)
  kinds <- spec$kind[responses$item]
  respond <- function(name, chosen, kind) {
    rows <- responses[chosen, , drop = FALSE]
    block(name, rows$estimate, profile = rows$profile, group = if (g > 1L) rows$group else
      NA_integer_, indicator = spec$vars[rows$item], kind = kind, cut = rows$category)
  }
  # The classes' shares, averaged over the units and the logit effect.
  share <- function(intercept, slopes, covariates, loading = 0) {
    effects <- if (any(loading != 0)) fit$rules$logit else list(nodes = 0, log_weight = 0)
    values <- if (!is.null(covariates)) unique(cbind(covariates$values))
    weights <- if (is.null(values)) 1 else {
      key <- function(rows) do.call(paste, as.data.frame(rows))
      tabulate(match(key(covariates$values), key(values)), nrow(values)) /
        nrow(covariates$values)
    }
    scaled <- if (is.null(values)) slopes else sweep(slopes, 2L, covariates$scale, "*")
    by_node <- vapply(effects$nodes, function(u) {
      colSums(weights * exp(.ftl_log_prior(intercept, scaled, values, length(weights), u,
                                           loading)))
    }, numeric(length(intercept)))
    drop(matrix(by_node, length(intercept)) %*% exp(effects$log_weight))
  }
  shares <- share(parts$logit + origin$logit, parts$member, fit$data$covariates$member,
                  parts$slope)
  predicted <- function(name, slopes, level, profile, group) {
    if (length(slopes) == 0L) return(NULL)
    classes <- row(slopes)[-1L, , drop = FALSE]
    block(name, slopes[-1L, , drop = FALSE], level,
          profile = if (profile) as.vector(classes) else NA_integer_,
          group = if (group) as.vector(classes) else NA_integer_,
          predictor = rep(colnames(slopes), each = nrow(slopes) - 1L))
  }
  colnames(parts$member) <- spec$covariates$member
  colnames(parts$group) <- spec$covariates$group
  one_variance <- length(unique(spec$index$psi)) == 1L
  one_unique <- identical(spec$unique_variances, "equal")
  thresholds <- spec$kind %in% c("binary", "ordinal")
  placed <- function(name, chosen) {
    rows <- shown[chosen[cells$item[shown]]]
    if (length(rows) == 0L) return(NULL)
    first <- block(name, parts$nu[at[rows, , drop = FALSE]],
                   profile = if (shared) NA_integer_ else cells$profile[rows],
                   group = if (g > 1L) cells$group[rows] else NA_integer_,
                   indicator = spec$vars[cells$item[rows]],
                   cut = ifelse(spec$kind[cells$item[rows]] == "ordinal", 1L, NA_integer_))
    if (name != "threshold" || length(spec$cut_item) == 0L) return(first)
    # The further thresholds of an ordinal indicator follow its first.
    further <- lapply(rows, function(row) {
      cuts <- which(spec$cut_item == cells$item[[row]])
      if (length(cuts) == 0L) return(NULL)
      block(name, parts$cut[cells$profile[[row]], cells$group[[row]], cuts],
            profile = if (shared) NA_integer_ else cells$profile[[row]],
            group = if (g > 1L) cells$group[[row]] else NA_integer_,
            indicator = spec$vars[[cells$item[[row]]]], cut = seq_along(cuts) + 1L)
    })
    do.call(rbind, Map(function(row, more) rbind(first[row, ], more), seq_along(rows), further))
  }
  rbind(
    wide$loadings %||% block("loading", parts$within, "within", indicator = spec$vars,
                             free = !is.na(spec$index$within)),
    if (random) block("loading", parts$between, "between", indicator = spec$vars,
                      free = !is.na(spec$index$between)),
    placed("threshold", thresholds),
    placed("intercept", !thresholds),
    if (shared) block("factor_mean", parts$alpha, "between", profile = seq_len(k),
                      free = !is.na(spec$index$alpha)),
    wide$variances %||% block(
      "factor_variance", if (one_variance) parts$psi[[1L]] else parts$psi, "within",
      profile = if (one_variance) NA_integer_ else seq_len(k), kind = "positive"),
    if (random) block("factor_variance", parts$sd^2, "between", kind = "positive"),
    if (identical(spec$family, "gaussian")) {
      block("unique_variance", if (one_unique) parts$theta[1L, ] else t(parts$theta),
            profile = if (one_unique) NA_integer_ else rep(seq_len(k), each = spec$d),
            indicator = spec$vars, kind = "positive")
    },
    if (length(parts$beta) > 0L) block("factor_regression", parts$beta, "within",
                                       predictor = spec$covariates$within),
    if (length(parts$kappa) > 0L) block("factor_regression", parts$kappa, "between",
                                        predictor = spec$covariates$between),
    wide$direct,
    if (k > 1L) block("profile_logit", parts$logit[-1L], profile = seq_len(k)[-1L]),
    predicted("profile_logit_slope", parts$member, NA_character_, TRUE, FALSE),
    if (random && k == 2L) {
      block("profile_logit_variance", parts$slope[[2L]]^2, "between", profile = 2L,
            kind = "positive")
    } else if (random && k > 2L) {
      block("profile_logit_effect", parts$slope[-1L], "between", profile = seq_len(k)[-1L])
    },
    if (g > 1L) block("group_class_logit", parts$omega[-1L], group = seq_len(g)[-1L]),
    predicted("group_class_logit_slope", parts$group, NA_character_, FALSE, TRUE),
    block("profile_probability", shares, profile = seq_len(k), kind = "probability",
          free = k > 1L),
    if (g > 1L) block("group_class_probability",
                      share(parts$omega + origin$omega, parts$group, fit$data$covariates$group),
                      group = seq_len(g), kind = "probability"),
    respond("response", kinds == "gaussian", "plain"),
    respond("response", kinds == "binary", "probability"),
    respond("ordinal", kinds == "ordinal", "probability"),
    if (any(kinds == "ordinal")) {
      ordinal <- responses[kinds == "ordinal", , drop = FALSE]
      cell <- paste(ordinal$group, ordinal$profile, ordinal$item)
      first <- ordinal[!duplicated(cell), , drop = FALSE]
      block("mean_category", rowsum(ordinal$category * ordinal$estimate,
                                    factor(cell, unique(cell)), reorder = FALSE),
            profile = first$profile, group = if (g > 1L) first$group else NA_integer_,
            indicator = spec$vars[first$item])
    },
    respond("count_mean", kinds == "count", "positive"))
}

#' The quantities with their standard errors and intervals
#' @param fit A `latents_fmm_two_level` fit.
#' @param level,vcov_type Confidence level and covariance type.
#' @return `.ftl_natural()` with `std_error`, `conf_low` and `conf_high`.
#' @noRd
.ftl_inference <- function(fit, level, vcov_type) {
  table <- .ftl_natural(fit)
  # Without a maximum, or a covariance there, the tables have no errors.
  # With a singular information they say why; vcov() itself refuses.
  covariance <- if (isTRUE(fit$converged)) {
    tryCatch(.ftl_vcov(fit, vcov_type, held = FALSE),
             latents_singular_information = function(condition) {
      .multilpa_notice(sprintf(paste(
        "No standard errors in this table: %s The estimates leave a parameter undetermined",
        "(profiles or classes of clusters that coincide, for example); compare the",
        "starts and a model with fewer of them."), conditionMessage(condition)),
        class = "latents_no_standard_errors")
      NULL
    })
  }
  jacobian <- .inference_numeric_jacobian(function(theta) .ftl_natural(fit, theta)$estimate,
                                          unname(fit$coefficients))
  # A quantity that moves with an estimate on a boundary has no error of its
  # own only where it is that estimate; the others are conditional on it.
  error <- if (is.null(covariance)) rep(NA_real_, nrow(table)) else {
    .inference_delta_se(jacobian, covariance, "rowsums")
  }
  table$boundary <- .ftl_edge_rows(fit, table, jacobian)
  # A threshold that meets the one before it is at its edge and has that one's.
  tied <- table$block == "threshold" &
    rowSums(abs(jacobian[, fit$edge$tied, drop = FALSE])) > 1e-8
  error[!table$free | (table$boundary & !tied) | error <= 0] <- NA_real_
  bounds <- .multilpa_wald_bounds(table$estimate, error, table$kind,
                                  .inference_critical(level))
  table$std_error <- error
  table$conf_low <- bounds$low
  table$conf_high <- bounds$high
  table[c(setdiff(names(table), "boundary"), "boundary")]
}

#' Tables of a two-level factor mixture
#' @param fit A `latents_fmm_two_level` fit.
#' @return Table names, the primary one first.
#' @noRd
.ftl_tables <- function(fit) {
  random <- identical(fit$spec$design, "factor")
  has <- function(...) any(fit$spec$kind %in% c(...))
  c("coefficients", "loadings", if (has("binary", "ordinal")) "thresholds",
    if (has("gaussian", "count")) "intercepts",
    if (identical(fit$spec$intercepts, "equal")) "factor_means", "factor_variances",
    if (.ftl_n_factors(fit$spec) > 1L) "factor_covariances",
    if (!is.null(fit[["rotation"]])) c("factor_correlations", "rotation"),
    if (identical(fit$family, "gaussian")) "unique_variances", "profile_probabilities",
    if (!random) "group_classes",
    if (length(setdiff(names(fit$spec$covariates), "direct")) > 0L) "covariate_effects",
    if (length(fit$spec$index$direct) > 0L) "direct_effects",
    if (has("gaussian", "binary")) "responses", if (has("ordinal")) "ordinal",
    if (has("count")) "count_means", "clusters", "assignments", "fit", "starts")
}

#' The name the other fits give a standard error, for the newer tables
#' @param table A table with `std_error`.
#' @return The table with `standard_error`.
#' @noRd
.ftl_error_name <- function(table) {
  names(table)[names(table) == "std_error"] <- "standard_error"
  table
}

#' One table of a two-level factor mixture
#' @param fit A `latents_fmm_two_level` fit.
#' @param what,level,vcov_type The table, confidence level and covariance
#'   type.
#' @return A data frame.
#' @noRd
.ftl_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  # The tables a rotation changes (R/factor-mixture-twolevel-factors.R).
  if (!is.null(fit[["rotation"]])) {
    plain <- fit
    plain$rotation <- NULL
    rotated <- .ftl_rotated_table(fit, what, level, vcov_type, function(name) {
      .ftl_table(plain, name, level, vcov_type)
    })
    if (!is.null(rotated)) return(rotated)
  }
  wide <- if (.ftl_n_factors(fit$spec) > 1L) "factor"
  measured <- c("std_error", "conf_low", "conf_high", "boundary")
  pick <- function(name, columns, value = "estimate") {
    table <- .ftl_inference(fit, level, vcov_type)
    table <- table[table$block == name, c(columns, "estimate", measured), drop = FALSE]
    names(table)[names(table) == "estimate"] <- value
    rownames(table) <- NULL
    table
  }
  grouped <- if (fit$n_group_classes > 1L) "group_class"
  by_profile <- if (identical(fit$spec$intercepts, "equal")) NULL else "profile"
  cut <- if (any(fit$spec$kind == "ordinal")) "cut"
  predictor <- if (length(fit$spec$covariates) > 0L) "predictor"
  modal <- function(posterior) max.col(posterior, ties.method = "first")
  switch(what,
    coefficients = {
      table <- .ftl_inference(fit, level, vcov_type)
      derived <- c("profile_probability", "group_class_probability", "response", "ordinal",
                   "mean_category", "count_mean")
      table <- table[table$free & !table$block %in% derived,
                     c("block", "level", "profile", grouped, wide, if (!is.null(wide)) "with",
                       "indicator", cut, predictor, "estimate", measured)]
      rownames(table) <- NULL
      table
    },
    loadings = pick("loading", c("level", wide, "indicator"), "loading"),
    thresholds = pick("threshold", c(grouped, by_profile, "indicator", cut), "threshold"),
    intercepts = pick("intercept", c(grouped, by_profile, "indicator"), "intercept"),
    factor_means = pick("factor_mean", "profile", "mean"),
    factor_variances = pick("factor_variance", c("level", "profile", wide), "variance"),
    factor_covariances = pick("factor_covariance", c("level", "profile", "factor", "with"),
                              "covariance"),
    direct_effects = {
      table <- .ftl_error_name(pick("direct_effect", c("profile", "indicator", "predictor")))
      names(table)[names(table) == "predictor"] <- "covariate"
      table
    },
    unique_variances = pick("unique_variance", c(
      if (identical(fit$spec$unique_variances, "varying")) "profile", "indicator"), "variance"),
    covariate_effects = {
      table <- .ftl_inference(fit, level, vcov_type)
      outcomes <- c(profile_logit_slope = "profile", group_class_logit_slope = "group_class",
                    factor_regression = "factor")
      table <- table[table$block %in% names(outcomes), , drop = FALSE]
      data.frame(outcome = unname(outcomes[table$block]),
                 .ftl_error_name(table[c("level", "profile", grouped, "predictor", "estimate",
                                         measured)]),
                 row.names = NULL)
    },
    profile_probabilities = cbind(
      pick("profile_probability", "profile", "probability"),
      expected_size = colSums(fit$posteriors)),
    group_classes = cbind(pick("group_class_probability", "group_class", "probability"),
                          expected_size = colSums(fit$group_posteriors)),
    responses = pick("response", c(grouped, "profile", "indicator"),
                     if (identical(fit$family, "gaussian")) "mean" else "probability"),
    ordinal = {
      table <- pick("ordinal", c(grouped, "profile", "indicator", "cut"), "probability")
      table <- .ftl_error_name(table)
      names(table)[names(table) == "cut"] <- "category"
      table$category <- unlist(Map(function(name, category) fit$levels[[name]][[category]],
                                   table$indicator, table$category), use.names = FALSE)
      table
    },
    count_means = .ftl_error_name(
      pick("count_mean", c(grouped, "profile", "indicator"), "mean")),
    clusters = {
      table <- data.frame(fit$cluster_values, tabulate(fit$data$cluster, fit$n_clusters))
      names(table) <- c(fit$cluster, "n_persons")
      if (is.null(fit$effects)) {
        posterior <- stats::setNames(as.data.frame(fit$group_posteriors), sprintf(
          "posterior_group_class_%d", seq_len(fit$n_group_classes)))
        cbind(table, group_class = modal(fit$group_posteriors), posterior)
      } else {
        effects <- stats::setNames(as.data.frame(fit$effects), c(
          "factor_effect", "factor_effect_sd", "logit_effect", "logit_effect_sd"))
        cbind(table, if (fit$n_profiles > 1L) effects else effects[1:2])
      }
    },
    assignments = {
      posterior <- stats::setNames(as.data.frame(fit$posteriors), sprintf(
        "posterior_profile_%d", seq_len(fit$n_profiles)))
      cbind(data.frame(row = fit$used, cluster = fit$cluster_values[fit$data$cluster],
                       profile = modal(fit$posteriors)), posterior)
    },
    fit = {
      posterior <- fit$posteriors
      entropy <- if (fit$n_profiles == 1L) NA_real_ else {
        1 + sum(ifelse(posterior > 0, posterior * log(posterior), 0)) /
          (fit$n_observations * log(fit$n_profiles))
      }
      data.frame(
        n_profiles = fit$n_profiles, n_group_classes = fit$n_group_classes,
        log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters, aic = fit$aic,
        bic = fit$bic, bic_groups = -2 * fit$log_likelihood +
          log(fit$n_clusters) * fit$n_parameters, relative_entropy = entropy,
        n_observations = fit$n_observations, n_clusters = fit$n_clusters,
        converged = fit$converged, boundary = fit$boundary,
        n_best_replicated = fit$n_best_replicated, quadrature_error = fit$quadrature_error,
        max_score = fit$max_score)
    },
    starts = fit$starts)
}

#' Compare two-level factor mixtures
#' @param fits,labels,test As for `.latents_compare_by_criteria()`.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.ftl_compare <- function(fits, labels, test) {
  signatures <- lapply(fits, function(fit) {
    list(fit$vars, fit$spec$kind, fit$cluster, fit$cluster_values, fit$data$cluster,
         fit$data$y, fit$data$pattern, fit$data$centre, fit$data$scale,
         # Which answers are missing: `y` has a middle value in their place.
         fit$data$masks, fit$data$answers, fit$data$counted)
  })
  .latents_compare_by_criteria(fits, labels, test, signatures, "Profiles", function(fit) {
    row <- .ftl_table(fit, "fit")
    data.frame(
      n_profiles = if (fit$n_group_classes == 1L) as.character(fit$n_profiles) else
        sprintf("%d, %d of clusters", fit$n_profiles, fit$n_group_classes),
      row[c("n_parameters", "log_likelihood", "aic", "bic")], entropy = row$relative_entropy,
      smallest_share = min(colMeans(fit$posteriors)), row[c("converged", "n_best_replicated")])
  })
}

#' @noRd
#' @export
get_results.latents_fmm_two_level <- function(x, what = "coefficients", level = 0.95,
                                              vcov_type = c("observed", "robust"), ...) {
  what <- .multilpa_match_table(what, .ftl_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  .mixture_require_level(level)
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust"), "vcov_type")
  if (identical(what, "all")) {
    # The reason why the tables have no standard errors is given once.
    said <- FALSE
    return(withCallingHandlers(
      lapply(stats::setNames(nm = .ftl_tables(x)), function(name) {
        .ftl_table(x, name, level, vcov_type)
      }),
      latents_no_standard_errors = function(condition) {
        if (said) invokeRestart("muffleMessage")
        said <<- TRUE
      }))
  }
  .ftl_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_fmm_two_level <- function(x, row.names = NULL, optional = FALSE,
                                                what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, \"all\")` returns",
      "them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.latents_fmm_two_level(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
print.latents_fmm_two_level <- function(x, ...) {
  plural <- function(n, one, many) sprintf("%d %s", n, if (n == 1L) one else many)
  cat(sprintf(
    "Two-level factor mixture: %s, %s, %s indicators\n",
    plural(x$n_profiles, "profile", "profiles"),
    if (x$n_group_classes == 1L) "a cluster factor" else
      plural(x$n_group_classes, "class of clusters", "classes of clusters"),
    # "binary, ordinal and count"
    sub("(.*), ", "\\1 and ", toString(c(
      gaussian = "continuous", binary = "binary", ordinal = "ordinal",
      count = "count")[unique(x$spec$kind)]))))
  cat(sprintf(paste0(
    "%d persons in %d clusters (`%s`); log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s\n"), x$n_observations, x$n_clusters, x$cluster, x$log_likelihood,
    x$n_parameters, x$bic, if (x$converged) "yes" else "no"))
  .latents_bound_print(.ftl_bound_rows(x),
                       isTRUE(x$converged) && !isTRUE(x$singular_information))
  .latents_print_rotation(x)
  shares <- .ftl_natural(x)
  cat("Profile proportions:", paste(sprintf("%.3f", shares$estimate[
    shares$block == "profile_probability"]), collapse = " "), "\n")
  cat(sprintf(paste0("Tables by name: get_results(x, \"%s\"); also %s. ",
                     "Every table: get_results(x, \"all\"); summary(x).\n"),
              .ftl_tables(x)[[1L]],
              paste(sprintf("\"%s\"", .ftl_tables(x)[2:3]), collapse = ", ")))
  invisible(x)
}

#' @noRd
#' @export
summary.latents_fmm_two_level <- function(object, level = 0.95,
                                          vcov_type = c("observed", "robust"), ...) {
  .latents_warn_unused_arguments(list(...), "summary()", "It takes `level` and `vcov_type`.")
  structure(list(fit = object, tables = get_results.latents_fmm_two_level(
    object, "all", level = level, vcov_type = vcov_type)),
    class = "summary_latents_fmm_two_level")
}

#' @noRd
#' @export
print.summary_latents_fmm_two_level <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  print.latents_fmm_two_level(x$fit)
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_fmm_two_level <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_fmm_two_level <- function(x, row.names = NULL, optional = FALSE,
                                                        ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.latents_fmm_two_level <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_fmm_two_level <- function(object, type = c("observed", "robust"), ...,
                                       vcov_type = NULL) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `vcov_type =`.")
  chosen <- .fmm_vcov_type(type, vcov_type, missing(type))
  .ftl_vcov(object, .latents_match_arg(chosen$type, c("observed", "robust"), chosen$name))
}

#' @noRd
#' @export
logLik.latents_fmm_two_level <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_observations,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_fmm_two_level <- function(object, ...) object$n_observations

#' @noRd
#' @export
plot.latents_fmm_two_level <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  table <- .ftl_inference(x, 0.95, "observed")
  # A binary indicator is shown by the probability of its higher answer, an
  # ordinal one by its mean category, the others by their mean.
  table <- table[table$block %in% c("response", "mean_category", "count_mean"), , drop = FALSE]
  scales <- c(binary = "Probability", ordinal = "Mean category", count = "Mean count",
              gaussian = "Mean")
  table$scale <- scales[x$spec$kind[match(table$indicator, x$vars)]]
  shares <- .ftl_natural(x)
  share <- shares$estimate[shares$block == "profile_probability"]
  table$indicator <- factor(table$indicator, levels = x$vars)
  labels <- sprintf("Profile %d (%.0f%%)", seq_along(share), 100 * share)
  table$label <- factor(labels[table$profile], levels = labels)
  colours <- rep_len(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                       "#999999", "#000000"), length(labels))
  kinds <- unique(table$scale)
  mixed <- length(kinds) > 1L
  plot <- ggplot2::ggplot(table, ggplot2::aes(indicator, estimate, colour = label,
                                              shape = label, linetype = label, group = label)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_pointrange(data = table[!is.na(table$std_error), , drop = FALSE],
                             ggplot2::aes(ymin = conf_low, ymax = conf_high),
                             linetype = "solid", size = 0.5) +
    ggplot2::scale_colour_manual(values = stats::setNames(colours, labels)) +
    ggplot2::scale_shape_manual(values = stats::setNames(
      rep_len(c(16, 17, 15, 18, 8, 4, 3, 1), length(labels)), labels)) +
    ggplot2::labs(x = NULL, y = if (mixed) NULL else kinds, colour = NULL,
                  shape = NULL, linetype = NULL) +
    .gg_titles(main, subtitle, "Profiles of a two-level factor mixture", paste(
      switch(if (mixed) "" else kinds, Probability = "Probability of the higher answer",
             "Mean category" = "Mean category of each indicator", "Mean of each indicator"),
      "in each profile, with 95% intervals")) +
    ggplot2::theme_minimal(base_size = 12)
  if (x$n_group_classes == 1L) {
    return(if (mixed) plot + ggplot2::facet_wrap(~ scale, scales = "free") else plot)
  }
  size <- shares$estimate[shares$block == "group_class_probability"]
  labeller <- ggplot2::labeller(group_class = stats::setNames(
    sprintf("Clusters of class %d (%.0f%%)", seq_along(size), 100 * size), seq_along(size)))
  if (!mixed) return(plot + ggplot2::facet_wrap(~ group_class, labeller = labeller))
  plot + ggplot2::facet_wrap(~ scale + group_class, scales = "free", labeller = labeller,
                             ncol = length(size))
}

#' Factor mixtures of people in clusters
#'
#' @description
#' Adding `cluster` to [fmm()] fits a two-level factor mixture model for people
#' grouped inside clusters. Like any factor mixture, the model sorts people
#' into latent profiles while letting a shared factor explain correlations
#' within each profile. It also separates differences between people inside a
#' cluster from differences between clusters. For example, a researcher can
#' study engagement profiles across courses taken by the same students while
#' separating course-level patterns from student-level differences.
#'
#' @section When to use it:
#' Use this model when your data have two levels, such as pupils in schools or
#' courses in students, and you want both latent profiles and common factors.
#' People inside the same cluster tend to resemble one another. A one-level
#' model treats every person as independent evidence, so its standard errors
#' are usually too small, and its profiles can stand for differences between
#' clusters rather than between people. Adding `cluster` changes the model
#' structure itself rather than only attaching cluster-robust standard errors
#' to a one-level fit.
#'
#' Use `n_group_classes = 1` when clusters differ by degree along a continuous
#' cluster factor and random profile shifts. Use `n_group_classes` of 2 or more
#' when clusters fall into distinct classes with their own profile-by-class
#' intercepts or thresholds.
#'
#' @section How to ask for it:
#' ```
#' fit <- fmm(course_engagement, activity, n_profiles = 2, cluster = "student",
#'            n_group_classes = 2, profile_covariates = "previous_grade",
#'            n_starts = 4, seed = 1)
#' ```
#'
#' * `cluster`: Names the grouping variable, such as `"student"`, so the model
#'   separates within-cluster and between-cluster structure.
#' * `n_profiles`: Sets how many latent profiles people can occupy.
#' * `n_factors`: Sets how many exploratory factors a person has, for
#'   continuous indicators.
#' * `categorical`, `ordinal`, and `count`: Name the binary indicators, the
#'   ordered ones, and the counts. Continuous indicators need no extra
#'   argument.
#' * `n_group_classes`: Sets how many latent classes clusters can occupy; `1`
#'   is the default and uses a cluster factor, while 2 or more creates cluster
#'   classes.
#' * `profile_covariates`: Predicts a person's profile using a multinomial
#'   logit with the first profile as the reference.
#' * `group_covariates`: Predicts the cluster class using a multinomial logit,
#'   requiring one value per cluster and `n_group_classes` of 2 or more.
#' * `factor_regressions`: Regresses the factor on covariates for continuous
#'   indicators, written as `"factor_1 ~ age + size"`.
#' * `direct_effects`: Lets a covariate change an indicator directly, in
#'   addition to any effect through a factor, for continuous indicators. It is
#'   written as `"y3 ~ age"` or a named list with `"equal"` or `"varying"`.
#' * `intercepts`: Sets `"varying"` (the default) or `"equal"` intercepts or
#'   thresholds across profiles.
#' * `factor_variances`: Controls whether person-level factor variances are
#'   equal across profiles or separate per profile.
#' * `variance_model`: Sets `"equal"` or `"varying"` unique variances for
#'   continuous indicators.
#' * `ordinal_model`: Chooses the ordinal model, including `"cumulative"` for
#'   the graded response model.
#' * `rotation`: Rotates multiple person factors for interpretation, accepting
#'   `"geomin"`, `"oblimin"`, `"varimax"`, `"target"`, or a settings list.
#' * `n_starts`: Sets how many random starts to run (default 20).
#' * `missing`: Uses `"fiml"` to include people with some missing indicators
#'   under missing at random.
#' * `vcov_type`: Chooses `"robust"` for a sandwich covariance over clusters
#'   instead of observed information.
#' * `max_iter`, `tol`, `min_variance`, and `seed`: Control iteration limits,
#'   convergence tolerance, the floor of the unique variances, and the random
#'   seed.
#'
#' @section Reading the result:
#' Start with `"fit"` to check the log likelihood and information criteria,
#' where `bic` counts people and `bic_groups` counts clusters. Check `"starts"`
#' next to verify that several starts reach the best log likelihood before you
#' report the model. One row in `"clusters"` represents one cluster, holding
#' posterior class probabilities or posterior means and standard deviations of
#' its two effects. One row in `"assignments"` represents one person's most
#' likely profile and posterior probabilities.
#'
#' Read `"responses"` for the model-implied indicator summaries in each profile
#' at average covariates. Continuous indicators report means, binary indicators
#' report the probability of the higher category, `"ordinal"` gives category
#' probabilities, and `"count_means"` gives mean counts. Use `"loadings"`,
#' `"intercepts"` or `"thresholds"`, `"factor_means"`, `"factor_variances"`,
#' `"unique_variances"`, `"profile_probabilities"`, `"group_classes"`,
#' `"covariate_effects"`, and `"direct_effects"` to inspect the parameter
#' estimates.
#'
#' @section Requirements:
#' Covariates must have no missing values even when `missing = "fiml"` includes
#' people with missing indicators. Continuous indicators cannot be mixed in the
#' same call with `categorical`, `ordinal`, or `count` indicators, although
#' those three non-continuous types can mix.
#'
#' Multiple person factors, `direct_effects`, and `factor_regressions` require
#' continuous indicators, and `factor_regressions` requires a single person
#' factor. With cluster classes, `intercepts` must be `"varying"` because
#' classes are defined by their intercepts. `group_covariates` need one value
#' per cluster and require `n_group_classes` of 2 or more. A covariate that
#' predicts a factor cannot also have a direct effect on every indicator
#' because the two cannot be separated; leave one indicator without a direct
#' effect.
#'
#' @section Technical details:
#' ## The model
#'
#' Every person has a profile and a score on one factor. That factor explains
#' why indicators correlate among people in the same profile and cluster.
#' Loadings on this factor are equal across profiles, and the first loading is
#' fixed at one to set its scale. `n_group_classes` determines how clusters
#' differ.
#'
#' With `n_factors` of 2 or more, each person has scores on that many
#' exploratory factors for continuous indicators, so every indicator may load
#' on every factor. Estimation uses the first `n_factors` indicators of `vars`
#' as reference indicators, each with a loading of one on its own factor and
#' zero on the others, while factor variances and covariances are free. Put
#' indicators expected to measure different things first in `vars`. If two
#' reference indicators measure the same thing, the other loadings become
#' poorly determined. Equivalent factor forms fit equally well, and `rotation`
#' chooses among them, though with `n_group_classes = 1` a cluster still has
#' one factor regardless of `n_factors`.
#'
#' When `n_group_classes = 1` (the default), clusters differ by degree. Each
#' cluster has a score on a second factor with its own indicator loadings plus
#' a random effect that makes the second and later profiles more or less common
#' in that cluster; both terms are normally distributed and independent.
#' `intercepts = "equal"` gives all profiles equal intercepts or thresholds so
#' they differ only in the mean of the cluster factor (Mplus User's Guide
#' example 10.4). `intercepts = "varying"` (the default) gives each profile its
#' own intercepts or thresholds.
#'
#' When `n_group_classes` is 2 or more, clusters differ in kind, with each
#' cluster in one latent class and every profile-by-class combination having
#' its own intercepts or thresholds (example 10.5). Profile proportions are the
#' same in every cluster class, up to the effect of `profile_covariates`.
#'
#' Those proportions, the `profile_covariates` effects, and separate unique
#' variances are all that identifies which profile in one cluster class matches
#' which in another. When they are similar, the best solution can swap the
#' profile pairing. Compare the intercepts before giving two profiles the same
#' name.
#'
#' With few clusters, the data may not settle the pairing at all. Two solutions
#' with opposite pairings can fit almost equally well, and which one has the
#' higher log likelihood changes across samples. In simulated samples of 50
#' clusters with count indicators, about 4 in 50 had their highest log
#' likelihood at the pairing the data were not drawn from, and the search
#' reached that solution from every seed. In samples of 150 clusters, none did.
#' That outcome reflects a small sample rather than a failed search, so more
#' starts do not fix it, whereas more clusters do. With few clusters, check
#' `get_results(fit, "starts")` for a second log likelihood close to the best
#' one, and compare the intercepts or mean counts of the two solutions before
#' naming profiles.
#'
#' What is estimated at each level:
#'
#' | Quantity | Level | Set by |
#' |---|---|---|
#' | Profile of a person, and its proportion | person | `n_profiles` |
#' | Factors of a person: loadings, variances and covariances | person | `n_factors`; `factor_variances` (equal across profiles or separate per profile) |
#' | Unique variances (continuous indicators) | person | `variance_model` (one per indicator or one per indicator and profile) |
#' | Intercepts or thresholds | profile, and class of clusters | `intercepts` |
#' | Factor of a cluster: loadings and variance | cluster | `n_group_classes = 1` |
#' | Variation of the profile proportions | cluster | `n_group_classes = 1` |
#' | Class of a cluster, and its proportion | cluster | `n_group_classes` of 2 or more |
#'
#' Binary indicators use a logistic model of the factors, counts use a Poisson
#' model with a log link, and ordinal indicators use the generalized partial
#' credit model or the graded response model when
#' `ordinal_model = "cumulative"` (the Mplus default).
#'
#' `profile_covariates` and `group_covariates` use a multinomial logit with the
#' first profile or class as reference. `profile_covariates` can vary within a
#' cluster, such as age, or describe the cluster, such as school size.
#' `group_covariates` must describe the cluster.
#'
#' `factor_regressions` fits equal effects across profiles: with
#' `n_group_classes = 1`, a cluster-level covariate predicts the cluster factor
#' and others predict the person factor; with cluster classes, all covariates
#' predict the person factor.
#'
#' `direct_effects` capture a difference in one indicator not explained by the
#' factors, such as an item being easier for older people of the same ability.
#' The covariate may vary within clusters or describe clusters. The argument
#' can be a character vector for equal effects across profiles or a list named
#' by the terms, with the values `"equal"` or `"varying"`. Each `"varying"`
#' effect has a value per profile, as in `list("y3 ~ age" = "varying")`.
#' Estimates appear in `"direct_effects"`.
#'
#' Within-cluster covariates mix within- and between-cluster differences unless
#' you pass deviations from the cluster mean and the cluster mean as two
#' covariates; intercepts, thresholds, and logits are evaluated at covariates
#' equal to zero.
#'
#' The reference-indicator form is one of many equally fitting forms.
#' `rotation` rotates the person's factors so each indicator loads mainly on a
#' few of them, without changing log likelihood, profiles, or other tables. Its
#' methods and settings are documented in [fmm-rotation]. It adds
#' `"factor_correlations"` and `"rotation"`, which reports how the rotation was
#' found and whether starts agree. It gives delta-method standard errors for
#' rotated `"loadings"`, `"factor_variances"`, and `"factor_covariances"`, and
#' leaves `"coefficients"` in the estimation parameterization. Loadings are
#' equal across profiles, so there is one rotation. Rotated factors have
#' variance one, or variance one in the first profile (or `rotation$reference`)
#' with separate variances elsewhere when `factor_variances = "varying"`. The
#' cluster factor is not rotated, and before rotation each loading row is
#' divided by the indicator's within-profile, within-cluster standard
#' deviation, matching Mplus at the within level of a two-level exploratory
#' model; `standardize` in the list changes this. A rotated solution is chosen
#' for simplicity and does not show that indicators have this structure rather
#' than another rotation.
#'
#' `cluster` does not accept more than one cluster factor, `n_factors` as a
#' list, loadings varying across profiles, `factor_variances = "zero"`,
#' `variance_model` structures other than `"equal"` and `"varying"`, or
#' `weights`.
#'
#' ## Integration
#'
#' Effects without a closed form are evaluated by numerical integration, a
#' method that approximates an integral as a weighted sum over grid points. The
#' grid is refined until the log likelihood stops changing, and
#' `quadrature_error` in `get_results(fit, "fit")` reports the remaining
#' change. With `n_group_classes = 1`, non-continuous indicators require three
#' nested integrals, one for the person factor and two for the cluster, so
#' estimation takes much longer than for continuous indicators or cluster
#' classes. Default Mplus integration can differ from this log likelihood by a
#' few hundredths, whereas both agree when Mplus uses
#' `INTEGRATION = GAUSSHERMITE(30)`. With far fewer points, such as 10, Mplus
#' estimates and standard errors can be clearly off, especially for counts.
#'
#' ## Starting values
#'
#' Maximum likelihood estimation runs from `n_starts` random starts (default
#' 20), and you should try a few starts first on slow non-continuous models.
#' When `variance_model = "varying"`, the likelihood grows without bound as a
#' small profile's unique variance approaches zero. The reported fit is the
#' best solution whose unique variances all stay above `min_variance` (default
#' `1e-4` of the indicator's variance), whenever such a solution exists.
#'
#' ## Convergence
#'
#' Convergence holds (`converged` is `TRUE`) where log-likelihood derivatives
#' are zero, reported as `max_score` in `"fit"`. A fit that fails to reach that
#' point emits a warning and lacks standard errors; raise `max_iter` or
#' `n_starts`.
#'
#' ## Standard errors
#'
#' Standard errors come from observed information or, with
#' `vcov_type = "robust"`, a sandwich covariance over clusters (matching Mplus
#' MLR up to `J / (J - 1)` for `J` clusters). Both assume many clusters; with
#' few clusters, confidence intervals can be too narrow. With binary
#' indicators, intervals can be too narrow even with many clusters. This was
#' seen in 600 simulated samples of 300 clusters of 20 people (six items, two
#' profiles, two cluster classes). There, 95% intervals for loadings and factor
#' variances covered the true value in 89% to 93% of samples, and in 90% to 95%
#' with robust standard errors. Intervals for thresholds and logits covered it
#' in 95%.
#'
#' [compare_models()] compares fits on information criteria, which do not
#' depend on standard errors. It has no likelihood ratio test for these models.
#'
#' An estimate at a boundary, such as zero variance or a threshold of 15 or -15
#' for a response nobody in a profile gives, has no standard error. Other
#' standard errors treat it as fixed. A warning and the printed fit name it,
#' and the `boundary` column marks it. When two thresholds of an ordinal
#' indicator meet, the upper one is marked and receives the lower one's
#' standard error.
#'
#' A fit also lacks standard errors when data do not identify a parameter, such
#' as when two profiles coincide and the likelihood is invariant to how people
#' split between them. Tables report estimates with `NA` standard errors and an
#' explanatory message, and `vcov()` stops with an error. Fit fewer profiles or
#' cluster classes, or use more starts.
#'
#' @return
#' A fitted model. [get_results()] returns its tables with standard errors and
#' confidence intervals:
#'
#' * `"coefficients"`: Every free parameter.
#' * `"loadings"`: Loadings at each `level` (`"within"` for person factors and
#'   `"between"` for the cluster factor), with `factor` when a person has
#'   several.
#' * `"intercepts"` or `"thresholds"`: One row per indicator in each profile
#'   and cluster class, and per `cut` between categories of an ordinal
#'   indicator.
#' * `"factor_means"`, `"factor_variances"`, and `"unique_variances"`: Factor
#'   means, variances, and unique variances; with multiple person factors also
#'   `"factor_covariances"`, and after rotation `"factor_correlations"` and
#'   `"rotation"`.
#' * `"profile_probabilities"` and `"group_classes"`: Proportions of profiles
#'   and cluster classes averaged over covariates, plus expected counts of
#'   people or clusters.
#' * `"covariate_effects"`: Covariate effects on the logit of a profile or
#'   cluster class, or on a factor.
#' * `"direct_effects"`: Covariate effects on an indicator, with `profile`
#'   where effects differ across profiles.
#' * `"responses"`: Mean of a continuous indicator or probability of the higher
#'   category of a binary indicator in each profile at average covariates;
#'   `"ordinal"` gives category probabilities and `"count_means"` gives mean
#'   counts.
#' * `"clusters"`: One row per cluster with posterior class probabilities or
#'   posterior means and standard deviations of its two effects.
#' * `"assignments"`: Most likely profile per person and posterior
#'   probabilities.
#' * `"fit"`: Log likelihood and information criteria (`bic` counts people;
#'   `bic_groups` counts clusters).
#' * `"starts"`: Log likelihood reached by each start.
#'
#' `plot()` draws means or probabilities by profile, `simulate()` draws new
#' data from the model, and [compare_models()] compares fits of the same data
#' on their criteria.
#' @references
#' Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#' Hancock & K. M. Samuelsen (Eds.), _Advances in latent variable mixture
#' models_ (pp. 27-51). Information Age Publishing.
#'
#' Trefethen, L. N., & Weideman, J. A. C. (2014). The exponentially convergent
#' trapezoidal rule. _SIAM Review, 56_, 385-458.
#' @seealso
#' [fmm()] for the arguments; [multilpa()] for profiles of people in clusters
#' without factors.
#' @examples
#' \donttest{
#' # Courses taken by the same student: two profiles of courses, and two classes
#' # of students. Few starts, for speed.
#' activity <- c("browse", "lectures", "forum_read", "forum_post")
#' fit <- fmm(course_engagement, activity, n_profiles = 2, cluster = "student",
#'            n_group_classes = 2, profile_covariates = "previous_grade",
#'            n_starts = 4, seed = 1)
#' fit
#' # The mean of every activity in each profile and class of students.
#' get_results(fit, "responses")
#' # Does the previous grade predict the profile of a course?
#' get_results(fit, "covariate_effects")
#' }
#' @name fmm-two-level
NULL
