# Two-level factor mixtures: persons in clusters (ledger FMM-08).
#
# Person i of cluster j belongs to profile c and has one factor eta. The
# clusters differ in one of two ways.
#
# A cluster factor (Mplus User's Guide example 10.4; continuous indicators):
#
#   y_ij = nu_c + lambda_b (alpha_c + b_j) + lambda_w eta_ij + e_ij,
#   b_j ~ N(0, tau2),  eta_ij ~ N(0, psi_c),  e_ij ~ N(0, Theta diagonal),
#   logit P(c) = gamma_c + delta_c u_j,  u_j ~ N(0, 1), independent of b_j.
#
# Classes of clusters (example 10.5; continuous or binary indicators):
#
#   cluster j is in class g with probability omega_g; the means nu_cg, or the
#   thresholds tau_cg in logit P(u_ijd = 1) = lambda_d eta_ij - tau_cgd, are
#   those of the pair (c, g); P(c) is the same in every class of clusters.
#
# The first loading of a factor is one. For continuous indicators the person's
# factor is integrated in closed form, and the log density of a person is a
# quadratic in b, so the two cluster effects need a product of two
# one-dimensional rules; for binary indicators the person's factor needs one
# rule. All rules are equally spaced nodes of the standard normal from -7 to 7,
# the same for every unit. The sum converges geometrically in the spacing
# (Trefethen & Weideman, 2014), the fit doubles the nodes until the log
# likelihood stays, and with the nodes held still the scores below are the
# exact derivative of what is maximized.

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
#' @param family `"gaussian"` or `"binary"`.
#' @param n_profiles,n_group_classes Numbers of profiles and of classes of
#'   clusters; one class of clusters means a cluster factor.
#' @param intercepts,factor_variances `"equal"` or `"varying"` over profiles.
#' @return A list with the arguments, `design` (`"factor"` or `"classes"`),
#'   `n`, `names` and `index`: the position of every parameter, `NA` where it
#'   is fixed.
#' @noRd
.ftl_spec <- function(vars, family, n_profiles, n_group_classes, intercepts,
                      factor_variances) {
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
  index <- list()
  index$logit <- c(NA, take(sprintf("logit.%s", profile[-1L])))
  index$slope <- c(NA, if (random) take(sprintf("logit_effect.%s", profile[-1L])) else
    rep(NA, k - 1L))
  index$omega <- c(NA, take(sprintf("logit.%s", group[-1L])))
  place <- if (identical(family, "binary")) "threshold" else "intercept"
  index$nu <- array(NA_integer_, c(k, g, d))
  if (equal) {
    shared <- take(sprintf("%s.%s", place, vars))
    index$nu[] <- rep(shared, each = k * g)
  } else {
    cells <- expand.grid(profile = seq_len(k), group = seq_len(g), item = seq_len(d))
    index$nu[] <- take(paste0(place, ".", profile[cells$profile],
                              if (g > 1L) paste0(".", group[cells$group]), ".",
                              vars[cells$item]))
  }
  index$alpha <- c(NA, if (equal) take(sprintf("factor_mean.%s", profile[-1L])) else
    rep(NA, k - 1L))
  index$within <- c(NA, take(sprintf("loading.within.%s", vars[-1L])))
  index$between <- if (random) c(NA, take(sprintf("loading.between.%s", vars[-1L]))) else
    rep(NA_integer_, d)
  index$psi <- if (identical(factor_variances, "varying") && k > 1L) {
    take(sprintf("log_factor_variance.within.%s", profile))
  } else rep(take("log_factor_variance.within"), k)
  index$theta <- if (identical(family, "gaussian")) {
    take(sprintf("log_unique_variance.%s", vars))
  } else rep(NA_integer_, d)
  index$sd <- if (random) take("factor_sd.between") else NA_integer_
  list(vars = vars, family = family, n_profiles = k, n_group_classes = g, d = d,
       design = design, intercepts = if (equal) "equal" else "varying",
       factor_variances = factor_variances, index = index, n = position, names = labels)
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
#' @return A list of the blocks, variances on their own scale.
#' @noRd
.ftl_unpack <- function(spec, theta) {
  theta <- unname(theta)
  at <- spec$index
  list(logit = .ftl_fill(theta, at$logit), slope = .ftl_fill(theta, at$slope),
       omega = .ftl_fill(theta, at$omega), nu = .ftl_fill(theta, at$nu),
       alpha = .ftl_fill(theta, at$alpha), within = .ftl_fill(theta, at$within, 1),
       between = .ftl_fill(theta, at$between, if (is.na(at$sd)) 0 else 1),
       psi = exp(.ftl_fill(theta, at$psi)), theta = exp(.ftl_fill(theta, at$theta)),
       sd = .ftl_fill(theta, at$sd))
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
  row <- data$pattern
  inverse <- sweep(data$masks, 2L, parts$theta, "/")
  scaled <- sweep(inverse, 2L, parts$within, "*")
  quadratic <- drop(scaled %*% parts$within)
  psi <- parts$psi[[profile]]
  shrink <- psi / (1 + psi * quadratic)
  centre <- parts$nu[profile, group, ] + parts$between * parts$alpha[[profile]]
  residual <- sweep(data$y, 2L, centre)
  z <- residual * inverse[row, , drop = FALSE]
  scaled_row <- scaled[row, , drop = FALSE]
  z <- z - shrink[row] * rowSums(residual * scaled_row) * scaled_row
  h <- sweep(inverse, 2L, parts$between, "*") -
    shrink * drop(scaled %*% parts$between) * scaled
  log_determinant <- drop(data$masks %*% log(parts$theta)) + log1p(psi * quadratic)
  list(
    a = -0.5 * ((rowSums(data$masks) * log(2 * pi) + log_determinant)[row] +
                  rowSums(residual * z)),
    b = drop(z %*% parts$between), c = drop(h %*% parts$between)[row],
    z = z, h = h[row, , drop = FALSE], s = drop(z %*% parts$within),
    t = drop(h %*% parts$within)[row],
    loading = (scaled * (1 - shrink * quadratic))[row, , drop = FALSE],
    total = (quadratic * (1 - shrink * quadratic))[row],
    diagonal = (inverse - shrink * scaled^2)[row, , drop = FALSE])
}

#' Scores of one cell, continuous indicators
#' @param spec,parts The model and its parameters.
#' @param cell Result of `.ftl_gaussian()`.
#' @param profile,group The cell.
#' @param moments A list of one value per person: `zero`, `one` and `two`,
#'   the posterior weight of the cell times the powers of the standardized
#'   cluster effect.
#' @return A list of `list(index, values)`, `values` persons by parameters.
#' @noRd
.ftl_gaussian_scores <- function(spec, parts, cell, profile, group, moments) {
  at <- spec$index
  p0 <- moments$zero
  p1 <- moments$one * parts$sd
  p2 <- moments$two * parts$sd^2
  psi <- parts$psi[[profile]]
  shift <- p0 * cell$z - p1 * cell$h
  along <- p1 * cell$z - p2 * cell$h
  list(
    list(at$nu[profile, group, ], shift),
    list(at$alpha[[profile]], shift %*% parts$between),
    list(at$between, parts$alpha[[profile]] * shift + along),
    list(at$within, psi * (cell$z * (p0 * cell$s - p1 * cell$t) -
                             cell$h * (p1 * cell$s - p2 * cell$t) - p0 * cell$loading)),
    list(at$psi[[profile]], as.matrix(psi * 0.5 * (
      p0 * cell$s^2 - 2 * p1 * cell$s * cell$t + p2 * cell$t^2 - p0 * cell$total))),
    list(at$theta, sweep(0.5 * (p0 * cell$z^2 - 2 * p1 * cell$z * cell$h + p2 * cell$h^2 -
                                  p0 * cell$diagonal), 2L, parts$theta, "*")),
    list(at$sd, as.matrix(moments$one * cell$b - parts$sd * moments$two * cell$c)))
}

#' The log density of every response pattern in one cell, binary indicators
#' @param parts,data,profile,group As for `.ftl_gaussian()`.
#' @param rule Result of `.ftl_rule()` for the person's factor.
#' @return A list with `a` (one value per person), the patterns' posterior of
#'   the nodes and the probabilities at them.
#' @noRd
.ftl_binary <- function(parts, data, profile, group, rule) {
  eta <- sqrt(parts$psi[[profile]]) * rule$nodes
  linear <- sweep(outer(eta, parts$within), 2L, parts$nu[profile, group, ])
  joint <- data$ones %*% t(stats::plogis(linear, log.p = TRUE)) +
    data$zeros %*% t(stats::plogis(linear, lower.tail = FALSE, log.p = TRUE))
  joint <- sweep(joint, 2L, rule$log_weight, "+")
  total <- .latents_log_sum_exp(joint)
  list(a = total[data$pattern], posterior = exp(joint - total), eta = eta,
       probability = stats::plogis(linear))
}

#' Scores of one cell, binary indicators
#' @param spec,parts,cell,profile,group As for `.ftl_gaussian_scores()`.
#' @param data Result of `.ftl_data()`.
#' @param weight The posterior weight of the cell, one value per person.
#' @return As `.ftl_gaussian_scores()`.
#' @noRd
.ftl_binary_scores <- function(spec, parts, cell, profile, group, data, weight) {
  at <- spec$index
  observed <- data$ones + data$zeros
  mean_eta <- drop(cell$posterior %*% cell$eta)
  level <- data$ones - observed * (cell$posterior %*% cell$probability)
  along <- data$ones * mean_eta - observed * (cell$posterior %*% (cell$eta * cell$probability))
  row <- data$pattern
  list(list(at$nu[profile, group, ], -weight * level[row, , drop = FALSE]),
       list(at$within, weight * along[row, , drop = FALSE]),
       # The factor is sqrt(psi) times the node, so the score of log psi is
       # half the sum of the loadings' own.
       list(at$psi[[profile]], 0.5 * weight * (along %*% parts$within)[row, , drop = FALSE]))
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

#' Log class probabilities at a value of the logit effect
#' @param parts Result of `.ftl_unpack()`.
#' @param effect One value.
#' @return One value per profile.
#' @noRd
.ftl_log_prior <- function(parts, effect = 0) {
  linear <- parts$logit + parts$slope * effect
  linear - .latents_log_sum_exp(t(linear))[[1L]]
}

#' Sum contributions into a clusters-by-parameters matrix
#' @param spec,data The model and its data.
#' @param contributions A list of `list(index, values)`, persons by
#'   parameters.
#' @return A matrix named by the parameters.
#' @noRd
.ftl_collect <- function(spec, data, contributions) {
  total <- matrix(0, data$n_clusters, spec$n, dimnames = list(NULL, spec$names))
  invisible(lapply(contributions, function(one) {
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
  cells <- lapply(profiles, function(k) .ftl_gaussian(parts, data, k, 1L))
  density <- lapply(cells, function(cell) cell$a + outer(cell$b, x) - outer(cell$c, x^2 / 2))
  top <- do.call(pmax, density)
  density <- lapply(density, function(one) exp(one - top))
  top <- sweep(rowsum(top, data$cluster), 2L, rules$factor$log_weight, "+")
  prior <- lapply(effects$nodes, function(u) exp(.ftl_log_prior(parts, u)))
  mixed <- function(m) Reduce(`+`, Map(`*`, density, prior[[m]]))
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
      own <- weight * density[[k]] * prior[[m]][[k]]
      shares[[k]] <<- shares[[k]] + own
      excess <- rowSums(own) - prior[[m]][[k]] * all_profiles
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
    unlist(Map(function(cell, k, moment) {
      .ftl_gaussian_scores(spec, parts, cell, k, 1L, moment)
    }, cells, profiles, moments), recursive = FALSE)))
  result
}

#' @rdname dot-ftl_evaluate
#' @noRd
.ftl_evaluate_classes <- function(spec, parts, data, rules, weighted, scores) {
  profiles <- seq_len(spec$n_profiles)
  groups <- seq_len(spec$n_group_classes)
  binary <- identical(spec$family, "binary")
  log_prior <- .ftl_log_prior(parts)
  log_omega <- parts$omega - .latents_log_sum_exp(t(parts$omega))[[1L]]
  cells <- lapply(groups, function(g) lapply(profiles, function(k) {
    if (binary) .ftl_binary(parts, data, k, g, rules$person) else
      .ftl_gaussian(parts, data, k, g)
  }))
  joint <- lapply(cells, function(of_group) {
    vapply(profiles, function(k) of_group[[k]]$a + log_prior[[k]], numeric(data$n))
  })
  person <- lapply(joint, .latents_log_sum_exp)
  by_group <- vapply(groups, function(g) {
    drop(rowsum(person[[g]], data$cluster)) + log_omega[[g]]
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
    if (binary) {
      .ftl_binary_scores(spec, parts, cells[[g]][[k]], k, g, data, weight)
    } else {
      .ftl_gaussian_scores(spec, parts, cells[[g]][[k]], k, g,
                           list(zero = weight, one = 0, two = 0))
    }
  }), recursive = FALSE)), recursive = FALSE)
  result$scores <- .ftl_collect(spec, data, c(
    list(list(spec$index$logit, sweep(result$profiles, 2L, exp(log_prior)))), pieces))
  free <- groups[-1L]
  result$scores[, spec$index$omega[free]] <-
    sweep(result$group_classes[, free, drop = FALSE], 2L, exp(log_omega[free]))
  result
}

#' The indicators and clusters as the likelihood reads them
#' @param values A numeric matrix of persons by indicators, missing as `NA`;
#'   binary ones coded 0 and 1.
#' @param cluster Each person's cluster, `1..J`.
#' @param family `"gaussian"` or `"binary"`.
#' @return A list; continuous indicators are standardized (`centre`,
#'   `scale`).
#' @noRd
.ftl_data <- function(values, cluster, family) {
  observed <- !is.na(values)
  base <- list(n = nrow(values), cluster = cluster, n_clusters = max(cluster),
               n_observed = sum(observed))
  if (identical(family, "gaussian")) {
    centre <- colMeans(values, na.rm = TRUE)
    scale <- apply(values, 2L, stats::sd, na.rm = TRUE)
    y <- sweep(sweep(values, 2L, centre), 2L, scale, "/")
    y[!observed] <- 0
    key <- apply(observed + 0L, 1L, paste, collapse = "")
    first <- !duplicated(key)
    return(c(base, list(y = unname(y), masks = unname(observed[first, , drop = FALSE] + 0),
                        pattern = match(key, key[first]), centre = unname(centre),
                        scale = unname(scale),
                        jacobian = sum(colSums(observed) * log(scale)))))
  }
  key <- do.call(paste, as.data.frame(values))
  first <- !duplicated(key)
  ones <- unname(values[first, , drop = FALSE])
  zeros <- 1 - ones
  ones[is.na(ones)] <- 0
  zeros[is.na(zeros)] <- 0
  filled <- values
  filled[!observed] <- 0.5
  c(base, list(y = unname(filled), ones = ones, zeros = zeros, pattern = match(key, key[first]),
               jacobian = 0))
}

#' From the standardized indicators to their own units
#' @param spec The model.
#' @param data Result of `.ftl_data()`.
#' @return A list with `shift` and `factor`: a parameter in the indicators'
#'   units is `shift + factor * theta`.
#' @noRd
.ftl_units <- function(spec, data) {
  shift <- numeric(spec$n)
  factor <- rep(1, spec$n)
  if (identical(spec$family, "binary")) return(list(shift = shift, factor = factor))
  at <- spec$index
  put <- function(index, shift_by, factor_by) {
    free <- !is.na(index)
    shift[index[free]] <<- rep_len(shift_by, length(index))[free]
    factor[index[free]] <<- rep_len(factor_by, length(index))[free]
  }
  first <- data$scale[[1L]]
  item <- as.vector(slice.index(at$nu, 3L))
  put(as.vector(at$nu), data$centre[item], data$scale[item])
  put(at$alpha, 0, first)
  put(at$within, 0, data$scale / first)
  put(at$between, 0, data$scale / first)
  put(at$psi, 2 * log(first), 1)
  put(at$theta, 2 * log(data$scale), 1)
  put(at$sd, 0, first)
  list(shift = shift, factor = factor)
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
                alpha = numeric(k), between = numeric(spec$d), sd = 0)
  if (identical(spec$family, "binary")) {
    parts$nu <- array(-1.3 * stats::qlogis(pmin(pmax(means, 0.05), 0.95)), c(k, g, spec$d))
    parts$within <- rep(1, spec$d)
    parts$psi <- rep(1, k)
    parts$theta <- rep(1, spec$d)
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
  within <- component(covariance)
  parts$within <- within$loading
  parts$psi <- rep(0.8 * within$sd^2, k)
  parts$theta <- pmax(diag(covariance) - parts$within^2 * parts$psi[[1L]],
                      0.1 * diag(covariance), 0.01)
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
  logits <- stats::na.omit(c(at$logit, at$omega, if (identical(spec$family, "binary")) at$nu))
  lower[logits] <- -15
  upper[logits] <- 15
  list(lower = lower, upper = upper)
}

#' Which estimates are on a boundary
#' @param spec,theta The model and its estimates, standardized.
#' @param bounds Result of `.ftl_bounds()`.
#' @return A logical vector.
#' @noRd
.ftl_held <- function(spec, theta, bounds) {
  held <- theta <= bounds$lower + 1e-3 | theta >= bounds$upper - 1e-3
  # A standard deviation at zero: the likelihood is flat in its sign there.
  spread <- stats::na.omit(c(spec$index$sd, spec$index$slope))
  held[spread] <- abs(theta[spread]) < 1e-3
  unname(held)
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
    held = function(at) .ftl_held(spec, at, bounds))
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
  if (identical(spec$intercepts, "equal")) {
    parts$nu <- sweep(parts$nu, 3L, parts$between * base, "+")
  }
  parts$alpha <- rebase(parts$alpha, profile)
  parts$logit <- rebase(parts$logit, profile)
  parts$slope <- rebase(parts$slope, profile)
  parts$omega <- rebase(parts$omega, group)
  parts$psi <- parts$psi[profile]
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
    units <- .ftl_units(spec, data)
    theta <- (unname(fit$coefficients) - units$shift) / units$factor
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
  finalists <- utils::head(order(-values), max(2L, ceiling(controls$n_starts / 4)))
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
  candidates <- if (any(completed & converged)) completed & converged else completed
  best <- which(candidates)[which.max(values[candidates])]
  # Doubling the nodes of one rule at a time until none moves the likelihood.
  settle <- function(theta, counts, remaining) {
    rules <- rules_of(counts)
    climbed <- .ftl_climb(spec, data, rules, bounds, theta, controls$max_iter, controls$tol)
    used <- if (identical(spec$design, "factor")) c("factor", "logit")[
      c(TRUE, spec$n_profiles > 1L)] else if (identical(spec$family, "binary")) "person"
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
  settled <- settle(results[[best]]$theta, c(person = 57L, factor = 57L, logit = 29L), 4L)
  # A fit started from estimates keeps the order of their classes.
  theta <- .ftl_relabel(spec, settled$theta, .ftl_evaluate(spec, settled$theta, data,
                                                           settled$rules, posterior = TRUE),
                        keep_order = !is.null(warm))
  finished <- .ftl_newton(spec, data, settled$rules, bounds, theta)
  # Counted before the winner moves to the fine grid.
  replicated <- sum(completed & abs(values - values[[best]]) <=
                      .latents_replication_tolerance(data$n_observed))
  values[[best]] <- finished$value
  c(finished, list(
    rules = settled$rules, quadrature_error = settled$error,
    converged = settled$converged || finished$max_score < 1e-3,
    n_best_replicated = replicated,
    starts = data.frame(start = seq_along(results), log_likelihood = values - data$jacobian,
                        converged = converged,
                        stage = vapply(results, `[[`, character(1), "stage"),
                        selected = seq_along(results) == best)))
}

#' The controls a two-level factor mixture takes in `...`
#' @return A character vector.
#' @noRd
.ftl_controls <- function() c("n_starts", "max_iter", "tol", "min_variance", "missing", "seed")

#' Check a call and fit its two-level factor mixture
#' @param data,vars,n_profiles,n_factors As for [fmm()].
#' @param switches The matched `loadings`, `intercepts` and
#'   `factor_variances`.
#' @param categorical,other The binary indicators, and whether `ordinal` or
#'   `count` ones were named.
#' @param cluster,n_group_classes As for [fmm()].
#' @param refused A named logical vector: what the model does not take, and
#'   whether it was asked for.
#' @param controls The arguments in `...`.
#' @param call The caller's call.
#' @return A `latents_fmm_two_level` fit.
#' @noRd
.ftl_entry <- function(data, vars, n_profiles, n_factors, switches, categorical, cluster,
                       n_group_classes, refused, controls, call) {
  .latents_require(
    "`cluster` must be a single column name of `data`, not one of `vars`" =
      is.character(cluster) && length(cluster) == 1L && !is.na(cluster) &&
      cluster %in% names(data) && !cluster %in% vars,
    "`n_group_classes` must be a single positive integer" = .mixture_is_count(n_group_classes),
    "A two-level factor mixture has one factor: `n_factors = 1`" =
      is.numeric(n_factors) && length(n_factors) == 1L && isTRUE(n_factors == 1),
    "A two-level factor mixture needs at least three indicators" = length(vars) >= 3L,
    "Every argument in `...` must be named" =
      length(controls) == 0L ||
      (!is.null(names(controls)) && all(nzchar(names(controls)))))
  family <- if (length(categorical) == 0L) "gaussian" else "binary"
  refused <- c(
    refused,
    "loadings that differ across profiles (`loadings`)" = !identical(switches$loadings, "equal"),
    "`factor_variances = \"zero\"`" = identical(switches$factor_variances, "zero"),
    "`categorical` for some of the indicators only" =
      identical(family, "binary") && !setequal(categorical, vars),
    "binary indicators without classes of clusters (give `n_group_classes` of 2 or more)" =
      identical(family, "binary") && n_group_classes == 1,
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
  problem <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_data", call = NULL))
  }
  data <- as.data.frame(data)
  group <- data[[cluster]]
  if (!is.atomic(group) || !is.null(dim(group))) {
    problem("`%s` must be a vector that names the cluster of each person.", cluster)
  }
  if (anyNA(group)) problem("`%s` has missing values: every person needs a cluster.", cluster)
  coded <- if (identical(family, "gaussian")) as.matrix(data[vars]) else {
    vapply(vars, function(name) {
      levels <- sort(unique(stats::na.omit(data[[name]])))
      if (length(levels) != 2L) {
        problem(paste("`%s` has %d distinct values; a binary indicator has two."), name,
                length(levels))
      }
      as.numeric(match(data[[name]], levels) - 1L)
    }, numeric(nrow(data)))
  }
  if (anyNA(coded) && identical(missing, "error")) {
    problem(paste("The indicators have missing values. `missing = \"fiml\"` fits the model",
                  "to the observed ones, missing at random."))
  }
  if (any(is.infinite(coded))) problem("The indicators must be finite.")
  used <- rowSums(!is.na(coded)) > 0L
  coded <- coded[used, , drop = FALSE]
  .fmm_check_profile_count(coded, n_profiles)
  if (identical(family, "gaussian")) {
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
  spec <- .ftl_spec(vars, family, as.integer(n_profiles), as.integer(n_group_classes),
                    switches$intercepts, switches$factor_variances)
  ready <- .ftl_data(coded, match(group[used], values), family)
  found <- .mixture_with_seed(controls$seed, .ftl_search(spec, ready, controls))
  .ftl_assemble(spec, ready, found, list(
    cluster = cluster, cluster_values = values, used = which(used), call = call,
    response = if (identical(family, "binary")) vapply(vars, function(name) {
      # The larger of the two values, the second level of a factor.
      as.character(sort(unique(stats::na.omit(data[[name]])))[[2L]])
    }, character(1))))
}

#' Build the fit
#' @param spec,data,found The model, its data and `.ftl_search()`'s result.
#' @param fields Further fields.
#' @return A `latents_fmm_two_level` fit; warns of non-convergence
#'   (`latents_unconverged`), an unsettled integral (`latents_quadrature`) and
#'   boundary estimates (`latents_boundary`).
#' @noRd
.ftl_assemble <- function(spec, data, found, fields) {
  units <- .ftl_units(spec, data)
  evaluation <- .ftl_evaluate(spec, found$theta, data, found$rules, scores = TRUE,
                              posterior = TRUE)
  log_likelihood <- evaluation$value - data$jacobian
  warn <- function(class, ...) {
    warning(warningCondition(sprintf(...), class = class, call = NULL))
  }
  if (!found$converged) {
    warn("latents_unconverged", paste(
      "The reported start did not converge within `max_iter`; raise `max_iter` or",
      "check the starts table."))
  }
  if (found$quadrature_error > 1e-3) {
    warn("latents_quadrature", paste(
      "The numerical integration is off by about %.2g log-likelihood units at its most",
      "nodes; a cluster may be very large."), found$quadrature_error)
  }
  if (any(found$held)) {
    warn("latents_boundary", paste(
      "A boundary estimate (%s): a variance at its floor or zero, or a probability of zero",
      "or one. It has no standard error, and those of the others are conditional on it."),
      paste(spec$names[found$held], collapse = ", "))
  }
  k <- length(found$theta)
  if (!is.null(evaluation$effects)) {
    evaluation$effects[, 1:2] <- evaluation$effects[, 1:2] * data$scale[[1L]]
  }
  structure(c(fields, list(
    spec = spec, data = data, vars = spec$vars, family = spec$family,
    n_profiles = spec$n_profiles, n_group_classes = spec$n_group_classes,
    theta = found$theta, units = units,
    coefficients = stats::setNames(units$shift + units$factor * found$theta, spec$names),
    information = found$information, held = found$held, scores = evaluation$scores,
    rules = found$rules, posteriors = evaluation$profiles,
    group_posteriors = evaluation$group_classes, effects = evaluation$effects,
    log_likelihood = log_likelihood, n_parameters = k,
    n_observations = data$n, n_clusters = data$n_clusters,
    aic = -2 * log_likelihood + 2 * k, bic = -2 * log_likelihood + log(data$n) * k,
    converged = found$converged, boundary = any(found$held), max_score = found$max_score,
    quadrature_error = found$quadrature_error, starts = found$starts,
    n_best_replicated = found$n_best_replicated)), class = "latents_fmm_two_level")
}

#' Covariance of the packed estimates, in the indicators' units
#' @param fit A `latents_fmm_two_level` fit.
#' @param type `"observed"` or `"robust"` (clusters as the units).
#' @return A named matrix, `NA` for an estimate on a boundary.
#' @noRd
.ftl_vcov <- function(fit, type = "observed") {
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
  covariance * tcrossprod(fit$units$factor)
}

#' Every quantity of the model on its own scale
#' @param fit A `latents_fmm_two_level` fit.
#' @param theta The packed vector, in the indicators' units.
#' @return A data frame: `block`, `level`, `profile`, `group_class`,
#'   `indicator`, `estimate`, `kind` (of its interval) and `free`.
#' @noRd
.ftl_natural <- function(fit, theta = fit$coefficients) {
  spec <- fit$spec
  parts <- .ftl_unpack(spec, theta)
  k <- spec$n_profiles
  g <- spec$n_group_classes
  random <- identical(spec$design, "factor")
  block <- function(name, estimate, level = NA_character_, profile = NA_integer_,
                    group = NA_integer_, indicator = NA_character_, kind = "plain",
                    free = TRUE) {
    if (length(estimate) == 0L) return(NULL)
    data.frame(block = name, level = level, profile = profile, group_class = group,
               indicator = indicator, estimate = as.vector(estimate), kind = kind,
               free = free)
  }
  cells <- expand.grid(group = seq_len(g), profile = seq_len(k), item = seq_len(spec$d))
  cells <- cells[order(cells$group, cells$profile, cells$item), ]
  at <- cbind(cells$profile, cells$group, cells$item)
  named_group <- if (g > 1L) cells$group else NA_integer_
  shared <- identical(spec$intercepts, "equal")
  shown <- if (shared) which(cells$profile == 1L) else seq_len(nrow(cells))
  # The mean, or the probability, of an indicator in a cell.
  responses <- if (identical(spec$family, "binary")) {
    rule <- fit$rules$person
    vapply(seq_len(nrow(cells)), function(row) {
      linear <- sqrt(parts$psi[[cells$profile[[row]]]]) * rule$nodes *
        parts$within[[cells$item[[row]]]] - parts$nu[at[row, , drop = FALSE]]
      sum(exp(rule$log_weight) * stats::plogis(linear))
    }, numeric(1))
  } else parts$nu[at] + parts$between[cells$item] * parts$alpha[cells$profile]
  effects <- if (random && k > 1L) fit$rules$logit else list(nodes = 0, log_weight = 0)
  shares <- vapply(effects$nodes, function(u) exp(.ftl_log_prior(parts, u)), numeric(k))
  shares <- drop(matrix(shares, k) %*% exp(effects$log_weight))
  one_variance <- length(unique(spec$index$psi)) == 1L
  rbind(
    block("loading", parts$within, "within", indicator = spec$vars,
          free = !is.na(spec$index$within)),
    if (random) block("loading", parts$between, "between", indicator = spec$vars,
                      free = !is.na(spec$index$between)),
    block(if (identical(spec$family, "binary")) "threshold" else "intercept",
          parts$nu[at[shown, , drop = FALSE]],
          profile = if (shared) NA_integer_ else cells$profile[shown],
          group = if (g > 1L) cells$group[shown] else NA_integer_,
          indicator = spec$vars[cells$item[shown]]),
    if (shared) block("factor_mean", parts$alpha, "between", profile = seq_len(k),
                      free = !is.na(spec$index$alpha)),
    block("factor_variance", if (one_variance) parts$psi[[1L]] else parts$psi, "within",
          profile = if (one_variance) NA_integer_ else seq_len(k), kind = "positive"),
    if (random) block("factor_variance", parts$sd^2, "between", kind = "positive"),
    if (identical(spec$family, "gaussian")) {
      block("unique_variance", parts$theta, indicator = spec$vars, kind = "positive")
    },
    if (k > 1L) block("profile_logit", parts$logit[-1L], profile = seq_len(k)[-1L]),
    if (random && k == 2L) {
      block("profile_logit_variance", parts$slope[[2L]]^2, "between", profile = 2L,
            kind = "positive")
    } else if (random && k > 2L) {
      block("profile_logit_effect", parts$slope[-1L], "between", profile = seq_len(k)[-1L])
    },
    if (g > 1L) block("group_class_logit", parts$omega[-1L], group = seq_len(g)[-1L]),
    block("profile_probability", shares, profile = seq_len(k), kind = "probability",
          free = k > 1L),
    if (g > 1L) block("group_class_probability",
                      exp(parts$omega - .latents_log_sum_exp(t(parts$omega))[[1L]]),
                      group = seq_len(g), kind = "probability"),
    block("response", responses, profile = cells$profile, group = named_group,
          indicator = spec$vars[cells$item],
          kind = if (identical(spec$family, "binary")) "probability" else "plain"))
}

#' The quantities with their standard errors and intervals
#' @param fit A `latents_fmm_two_level` fit.
#' @param level,vcov_type Confidence level and covariance type.
#' @return `.ftl_natural()` with `std_error`, `conf_low` and `conf_high`.
#' @noRd
.ftl_inference <- function(fit, level, vcov_type) {
  table <- .ftl_natural(fit)
  covariance <- .ftl_vcov(fit, vcov_type)
  jacobian <- .inference_numeric_jacobian(function(theta) .ftl_natural(fit, theta)$estimate,
                                          unname(fit$coefficients))
  # A quantity that moves with an estimate on a boundary has no error of its
  # own only where it is that estimate; the others are conditional on it.
  usable <- covariance
  usable[is.na(usable)] <- 0
  error <- .inference_delta_se(jacobian, usable, "rowsums")
  error[!table$free | error <= 0] <- NA_real_
  bounds <- .multilpa_wald_bounds(table$estimate, error, table$kind,
                                  .inference_critical(level))
  table$std_error <- error
  table$conf_low <- bounds$low
  table$conf_high <- bounds$high
  table
}

#' Tables of a two-level factor mixture
#' @param fit A `latents_fmm_two_level` fit.
#' @return Table names, the primary one first.
#' @noRd
.ftl_tables <- function(fit) {
  random <- identical(fit$spec$design, "factor")
  c("coefficients", "loadings",
    if (identical(fit$family, "binary")) "thresholds" else "intercepts",
    if (identical(fit$spec$intercepts, "equal")) "factor_means", "factor_variances",
    if (identical(fit$family, "gaussian")) "unique_variances", "profile_probabilities",
    if (!random) "group_classes", "responses", "clusters", "assignments", "fit", "starts")
}

#' One table of a two-level factor mixture
#' @param fit A `latents_fmm_two_level` fit.
#' @param what,level,vcov_type The table, confidence level and covariance
#'   type.
#' @return A data frame.
#' @noRd
.ftl_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  measured <- c("std_error", "conf_low", "conf_high")
  pick <- function(name, columns, value = "estimate") {
    table <- .ftl_inference(fit, level, vcov_type)
    table <- table[table$block == name, c(columns, "estimate", measured), drop = FALSE]
    names(table)[names(table) == "estimate"] <- value
    rownames(table) <- NULL
    table
  }
  grouped <- if (fit$n_group_classes > 1L) "group_class"
  by_profile <- if (identical(fit$spec$intercepts, "equal")) NULL else "profile"
  modal <- function(posterior) max.col(posterior, ties.method = "first")
  switch(what,
    coefficients = {
      table <- .ftl_inference(fit, level, vcov_type)
      derived <- c("profile_probability", "group_class_probability", "response")
      table <- table[table$free & !table$block %in% derived,
                     c("block", "level", "profile", grouped, "indicator", "estimate", measured)]
      rownames(table) <- NULL
      table
    },
    loadings = pick("loading", c("level", "indicator"), "loading"),
    thresholds = pick("threshold", c(grouped, by_profile, "indicator"), "threshold"),
    intercepts = pick("intercept", c(grouped, by_profile, "indicator"), "intercept"),
    factor_means = pick("factor_mean", "profile", "mean"),
    factor_variances = pick("factor_variance", c("level", "profile"), "variance"),
    unique_variances = pick("unique_variance", "indicator", "variance"),
    profile_probabilities = cbind(
      pick("profile_probability", "profile", "probability"),
      expected_size = colSums(fit$posteriors)),
    group_classes = cbind(pick("group_class_probability", "group_class", "probability"),
                          expected_size = colSums(fit$group_posteriors)),
    responses = pick("response", c(grouped, "profile", "indicator"),
                     if (identical(fit$family, "binary")) "probability" else "mean"),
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
    list(fit$vars, fit$family, fit$cluster, fit$cluster_values, fit$data$cluster,
         fit$data$y, fit$data$pattern, fit$data$centre, fit$data$scale)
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
    return(lapply(stats::setNames(nm = .ftl_tables(x)), function(name) {
      .ftl_table(x, name, level, vcov_type)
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
    if (identical(x$family, "binary")) "binary" else "continuous"))
  cat(sprintf(paste0(
    "%d persons in %d clusters (`%s`); log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s\n"), x$n_observations, x$n_clusters, x$cluster, x$log_likelihood,
    x$n_parameters, x$bic, if (x$converged) "yes" else "no"))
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
  table <- table[table$block == "response", , drop = FALSE]
  shares <- .ftl_natural(x)
  share <- shares$estimate[shares$block == "profile_probability"]
  table$indicator <- factor(table$indicator, levels = x$vars)
  labels <- sprintf("Profile %d (%.0f%%)", seq_along(share), 100 * share)
  table$label <- factor(labels[table$profile], levels = labels)
  colours <- rep_len(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                       "#999999", "#000000"), length(labels))
  binary <- identical(x$family, "binary")
  plot <- ggplot2::ggplot(table, ggplot2::aes(indicator, estimate, colour = label,
                                              shape = label, linetype = label, group = label)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_pointrange(data = table[!is.na(table$std_error), , drop = FALSE],
                             ggplot2::aes(ymin = conf_low, ymax = conf_high),
                             linetype = "solid", size = 0.5) +
    ggplot2::scale_colour_manual(values = stats::setNames(colours, labels)) +
    ggplot2::scale_shape_manual(values = stats::setNames(
      rep_len(c(16, 17, 15, 18, 8, 4, 3, 1), length(labels)), labels)) +
    ggplot2::labs(x = NULL, y = if (binary) "Probability" else "Mean", colour = NULL,
                  shape = NULL, linetype = NULL) +
    .gg_titles(main, subtitle, "Profiles of a two-level factor mixture", paste(
      if (binary) "Probability of the higher answer" else "Mean of each indicator",
      "in each profile, with 95% intervals")) +
    ggplot2::theme_minimal(base_size = 12)
  if (x$n_group_classes == 1L) return(plot)
  size <- shares$estimate[shares$block == "group_class_probability"]
  plot + ggplot2::facet_wrap(~ group_class, labeller = ggplot2::as_labeller(
    stats::setNames(sprintf("Clusters of class %d (%.0f%%)", seq_along(size), 100 * size),
                    seq_along(size))))
}

#' Factor mixtures of persons in clusters
#'
#' @description
#' Two-level factor mixture models, with `cluster` in [fmm()]: the model, its
#' estimation, its tables and what is refused.
#'
#' @section The model:
#' Every person belongs to a profile and has one factor within the clusters,
#' whose loadings are the same in every profile. `factor_variances` gives the
#' profiles one variance of that factor (`"equal"`) or one each
#' (`"varying"`). The first loading of a factor is one. The clusters differ in
#' one of two ways.
#'
#' With `n_group_classes = 1` the clusters have a continuous factor of their
#' own, with its own loadings on the indicators, and a normal random effect on
#' the logits of the profiles, independent of that factor. The indicators are
#' continuous. Under `intercepts = "equal"` the profiles differ in the mean of
#' the cluster-level factor alone, the model of Mplus User's Guide example
#' 10.4; under `"varying"` every profile has its own indicator means.
#'
#' With `n_group_classes` of 2 or more the clusters belong to latent classes,
#' and every pair of a profile and a class of clusters has its own means, or
#' thresholds for binary indicators (`categorical` naming all of `vars`): the
#' model of example 10.5. The profile proportions are the same in every class
#' of clusters.
#'
#' @section Estimation:
#' Maximum likelihood from `n_starts` (default 20) random partitions, by a
#' quasi-Newton search with exact scores and Newton steps at the end. The
#' person's factor is integrated in closed form for continuous indicators;
#' the other effects are integrated over equally spaced nodes (Trefethen &
#' Weideman, 2014), doubled until the log likelihood no longer moves.
#' `get_results(fit, "fit")` gives the remaining `quadrature_error`. Mplus's
#' default integration differs from it by up to a few hundredths in the log
#' likelihood; with `INTEGRATION = GAUSSHERMITE(30)`, or a fixed rule of 50
#' points, the two agree.
#'
#' Standard errors are from the observed information, or with
#' `vcov_type = "robust"` from the sandwich over the clusters, which Mplus
#' reports for these models (MLR). BIC counts the persons, `bic_groups` the
#' clusters. The further controls in `...` are `max_iter`, `tol`,
#' `min_variance`, `missing` (`"error"`, or `"fiml"` for answers missing at
#' random) and `seed`.
#'
#' The intervals are Wald intervals. With binary indicators those of the
#' within loadings and of the factor variances can be too narrow where the
#' data say little about them: in 600 samples of 300 clusters of 20 persons
#' (six items, two profiles, two classes of clusters) the 95% intervals of
#' these parameters covered their generating values in 0.89 to 0.93 of the
#' samples from the observed information and in 0.90 to 0.95 from the
#' sandwich, their standard errors being 0.86 to 0.93 of the standard
#' deviation of the estimates, while the thresholds and the class logits
#' were covered in 0.95. Mplus's Monte Carlo of the same design gave 0.88 to
#' 0.96 for the loadings. The likelihood ratio of two fits
#' ([compare_models()]) does not rest on the standard errors; no
#' profile-likelihood interval is computed.
#'
#' @section Results:
#' The fit has class `latents_fmm_two_level`. [get_results()] returns
#' `"coefficients"`, `"loadings"`, `"intercepts"` or `"thresholds"`,
#' `"factor_means"`, `"factor_variances"`, `"unique_variances"`,
#' `"profile_probabilities"`, `"group_classes"`, `"responses"` (the mean, or
#' the probability of the higher answer, of every indicator),
#' `"clusters"`, `"assignments"`, `"fit"` and `"starts"`.
#' [compare_models()] compares such fits of the same data.
#'
#' @section Conditions:
#' Refused with `latents_bad_argument`: more than one factor, loadings or
#' unique variances that differ across profiles, `factor_variances = "zero"`,
#' ordinal or count indicators, covariates, `rotation`, binary indicators
#' without classes of clusters, and `intercepts = "equal"` with them. Clusters
#' of one person each raise `latents_bad_data`. A variance of zero, or a
#' probability of zero or one, is reported by `latents_boundary`; it has no
#' standard error, and those of the others are conditional on it.
#'
#' @return Nothing; this page documents [fmm()].
#' @references
#' Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#' Hancock & K. M. Samuelsen (Eds.), *Advances in latent variable mixture
#' models* (pp. 27-51). Information Age Publishing.
#'
#' Trefethen, L. N., & Weideman, J. A. C. (2014). The exponentially
#' convergent trapezoidal rule. *SIAM Review, 56*, 385-458.
#' @seealso [fmm()]; [multilpa()] for profiles of persons in clusters without
#'   factors.
#' @examples
#' \donttest{
#' set.seed(1)
#' school <- rep(1:40, each = 10)
#' climate <- rep(rnorm(40, sd = 0.6), each = 10)
#' engaged <- rbinom(400, 1, rep(plogis(rnorm(40)), each = 10))
#' ability <- rnorm(400)
#' pupils <- data.frame(
#'   school = school,
#'   reading = 3 * engaged + climate + 0.6 * ability + rnorm(400, sd = 0.5),
#'   writing = 2.4 * engaged + 0.8 * climate + 0.5 * ability + rnorm(400, sd = 0.5),
#'   science = 2.7 * engaged + 0.9 * climate + 0.7 * ability + rnorm(400, sd = 0.5))
#' fit <- fmm(pupils, c("reading", "writing", "science"), n_profiles = 2,
#'            intercepts = "equal", cluster = "school", n_starts = 4, seed = 1)
#' fit
#' get_results(fit, "factor_means")
#' get_results(fit, "factor_variances")
#' }
#' @name fmm-two-level
NULL
