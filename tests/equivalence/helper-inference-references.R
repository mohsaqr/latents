# Independent reference code of test-identification.R,
# test-standard-error-variants.R and test-separation.R: the models written
# from their definitions in natural parameters, sharing nothing with R/.

# The response-pattern probabilities of an unrestricted latent class model
# from its natural free parameters: class shares but the last, then for each
# item the probabilities of its categories but the last (classes varying
# fastest). Patterns are ordered with the first item varying fastest.
lc_pattern_probabilities <- function(eta, classes, categories) {
  shares <- c(eta[seq_len(classes - 1L)], 1 - sum(eta[seq_len(classes - 1L)]))
  rest <- eta[-seq_len(classes - 1L)]
  offsets <- cumsum(c(0L, classes * (categories - 1L)))
  tables <- lapply(seq_along(categories), \(item) {
    free <- matrix(rest[offsets[[item]] + seq_len(classes * (categories[[item]] - 1L))], classes)
    cbind(free, 1 - rowSums(free))
  })
  grid <- as.matrix(expand.grid(lapply(categories, seq_len)))
  per_class <- vapply(seq_len(classes), \(class) {
    Reduce(`*`, lapply(seq_along(categories), \(item) tables[[item]][class, grid[, item]]))
  }, numeric(nrow(grid)))
  as.vector(per_class %*% shares)
}

# The Jacobian of the pattern probabilities. They are affine in each
# parameter, so a central difference is exact up to rounding.
lc_pattern_jacobian <- function(eta, classes, categories, step = 0.01) {
  vapply(seq_along(eta), \(coordinate) {
    up <- down <- eta
    up[[coordinate]] <- up[[coordinate]] + step
    down[[coordinate]] <- down[[coordinate]] - step
    (lc_pattern_probabilities(up, classes, categories) -
       lc_pattern_probabilities(down, classes, categories)) / (2 * step)
  }, numeric(prod(categories)))
}

# The natural free parameters of shares and a list of class-by-category tables.
lc_natural <- function(shares, tables) {
  classes <- length(shares)
  c(shares[-classes], unlist(lapply(tables, \(table) as.vector(table[, -ncol(table), drop = FALSE]))))
}

# The map from the free parameters to every share and every response
# probability (classes varying fastest within an item's categories): the
# last share and the last category are one minus the others.
lc_full_map <- function(classes, categories) {
  share_block <- rbind(diag(classes - 1L), -1)
  item_blocks <- lapply(categories, \(size) {
    kronecker(rbind(diag(size - 1L), -1), diag(classes))
  })
  sizes <- c(classes - 1L, classes * (categories - 1L))
  rows <- c(classes, classes * categories)
  map <- matrix(0, sum(rows), sum(sizes))
  blocks <- c(list(share_block), item_blocks)
  row_at <- cumsum(c(0L, rows))
  column_at <- cumsum(c(0L, sizes))
  # A sequential fill of a block matrix: each block lands in its own rows.
  for (block in seq_along(blocks)) {
    map[row_at[[block]] + seq_len(rows[[block]]), column_at[[block]] + seq_len(sizes[[block]])] <-
      blocks[[block]]
  }
  map
}

# Expected-information standard errors of every share and response
# probability: n sum_y (d pi_y)(d pi_y)' / pi_y inverted, carried through the
# linear map above. Returns `shares` and `tables` shaped like the arguments.
lc_expected_errors <- function(shares, tables, n) {
  classes <- length(shares)
  categories <- vapply(tables, ncol, integer(1))
  eta <- lc_natural(shares, tables)
  jacobian <- lc_pattern_jacobian(eta, classes, categories)
  probability <- lc_pattern_probabilities(eta, classes, categories)
  information <- n * crossprod(jacobian / sqrt(probability))
  map <- lc_full_map(classes, categories)
  errors <- sqrt(diag(map %*% solve(information, t(map))))
  at <- cumsum(c(classes, classes * categories))
  list(shares = errors[seq_len(classes)],
       tables = lapply(seq_along(categories), \(item) {
         matrix(errors[(at[[item]] + 1L):at[[item + 1L]]], classes)
       }))
}

# Shares and class-by-category tables in the row order of
# parameter_inference(): per item, per class, per category; then the shares.
lc_table_order <- function(shares, tables) {
  c(unlist(lapply(tables, \(table) as.vector(t(table))), use.names = FALSE), unname(shares))
}

# The delete-one jackknife standard error of each column of `deleted` (one
# row per deleted unit): sqrt((n - 1) / n sum (theta_(i) - mean)^2) (Efron, 1982).
jackknife_errors <- function(deleted) {
  n <- nrow(deleted)
  unname(sqrt((n - 1) / n * colSums(sweep(deleted, 2L, colMeans(deleted), "-")^2)))
}

# A Gaussian mixture in natural parameters: shares but the last, the means
# (profiles by indicators, by column), the variances (the same shape, or one
# row when shared) and, for a full covariance, the covariances of each
# indicator pair (profiles by pairs, or one row when shared).
gm_unpack <- function(theta, profiles, dimension, shared, full) {
  owners <- if (shared) 1L else profiles
  pairs <- if (full) dimension * (dimension - 1L) / 2L else 0L
  at <- cumsum(c(profiles - 1L, profiles * dimension, owners * dimension, owners * pairs))
  list(shares = c(theta[seq_len(at[[1L]])], 1 - sum(theta[seq_len(at[[1L]])])),
       means = matrix(theta[(at[[1L]] + 1L):at[[2L]]], profiles, dimension),
       variances = matrix(theta[(at[[2L]] + 1L):at[[3L]]], owners, dimension),
       covariances = if (full) matrix(theta[(at[[3L]] + 1L):at[[4L]]], owners, pairs))
}
gm_covariance <- function(parts, profile, dimension) {
  owner <- if (nrow(parts$variances) == 1L) 1L else profile
  sigma <- diag(parts$variances[owner, ], dimension)
  if (!is.null(parts$covariances)) {
    sigma[lower.tri(sigma)] <- parts$covariances[owner, ]
    sigma <- sigma + t(sigma) - diag(diag(sigma), dimension)
  }
  sigma
}
gm_log_likelihood <- function(theta, data, profiles, shared, full) {
  sum(gm_unit_log_likelihood(theta, data, profiles, shared, full))
}
# The log density of each unit.
gm_unit_log_likelihood <- function(theta, data, profiles, shared, full) {
  dimension <- ncol(data)
  parts <- gm_unpack(theta, profiles, dimension, shared, full)
  density <- vapply(seq_len(profiles), \(profile) {
    sigma <- gm_covariance(parts, profile, dimension)
    centred <- sweep(data, 2L, parts$means[profile, ], "-")
    root <- chol(sigma)
    quadratic <- colSums(backsolve(root, t(centred), transpose = TRUE)^2)
    parts$shares[[profile]] * exp(-0.5 * quadratic - sum(log(diag(root))) - dimension / 2 * log(2 * pi))
  }, numeric(nrow(data)))
  log(rowSums(density))
}
# Standardised mean differences and the Mahalanobis distance of every pair of
# profiles (lower-numbered first): per pair, one difference per indicator,
# then the distance; the two covariance matrices are averaged.
gm_separation <- function(theta, profiles, dimension, shared, full) {
  parts <- gm_unpack(theta, profiles, dimension, shared, full)
  pairs <- utils::combn(profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), \(pair) {
    from <- pairs[1L, pair]
    to <- pairs[2L, pair]
    pooled <- (gm_covariance(parts, from, dimension) + gm_covariance(parts, to, dimension)) / 2
    c((parts$means[to, ] - parts$means[from, ]) / sqrt(diag(pooled)),
      sqrt(stats::mahalanobis(parts$means[to, ], parts$means[from, ], pooled)))
  }), use.names = FALSE)
}

# The posterior probabilities of the profiles (rows: units).
gm_posterior <- function(theta, data, profiles, shared, full) {
  dimension <- ncol(data)
  parts <- gm_unpack(theta, profiles, dimension, shared, full)
  density <- vapply(seq_len(profiles), \(profile) {
    sigma <- gm_covariance(parts, profile, dimension)
    parts$shares[[profile]] * exp(-0.5 * stats::mahalanobis(data, parts$means[profile, ], sigma) -
                                    0.5 * as.numeric(determinant(sigma)$modulus))
  }, numeric(nrow(data)))
  density / rowSums(density)
}

# The natural parameter vector of gm_unpack() from a fitted lpa() model.
gm_theta_of_fit <- function(fit, shared, full) {
  shares <- as.numeric(fit$profile_probabilities)
  variances <- fit$variances
  if (shared) variances <- variances[1L, , drop = FALSE]
  owners <- if (shared) 1L else length(shares)
  covariances <- if (full) {
    # Pairs by owners.
    matrix(vapply(seq_len(owners), \(owner) {
      sigma <- fit$covariances[, , owner]
      sigma[lower.tri(sigma)]
    }, numeric(ncol(fit$means) * (ncol(fit$means) - 1L) / 2L)), ncol = owners)
  }
  c(shares[-length(shares)], as.vector(fit$means), as.vector(variances),
    if (full) as.vector(t(covariances)))
}

# The same vector from the parameters of an mclust fit.
gm_theta_of_mclust <- function(parameters, shared, full) {
  profiles <- length(parameters$pro)
  sigma <- parameters$variance$sigma
  owners <- if (shared) 1L else profiles
  variances <- t(vapply(seq_len(owners), \(owner) diag(as.matrix(sigma[, , owner])),
                        numeric(dim(sigma)[[1L]])))
  covariances <- if (full) {
    vapply(seq_len(owners), \(owner) sigma[, , owner][lower.tri(sigma[, , owner])],
           numeric(dim(sigma)[[1L]] * (dim(sigma)[[1L]] - 1L) / 2L))
  }
  c(parameters$pro[-profiles], as.vector(t(parameters$mean)), as.vector(variances),
    if (full) as.vector(t(matrix(covariances, ncol = owners))))
}

# The parameters of an mclust fit in the row order of parameter_inference():
# means by profile, variances (or the lower triangle of each covariance
# matrix, by column) by profile or once when shared, then the shares.
gm_table_order_of_mclust <- function(parameters, shared, full) {
  profiles <- length(parameters$pro)
  sigma <- parameters$variance$sigma
  owners <- if (shared) 1L else profiles
  spread <- unlist(lapply(seq_len(owners), \(owner) {
    matrix <- as.matrix(sigma[, , owner])
    if (full) matrix[lower.tri(matrix, diag = TRUE)] else diag(matrix)
  }))
  unname(c(as.vector(parameters$mean), spread, parameters$pro))
}

# mclust's EM of one covariance model (`meVVI()`, ...), reached by name:
# mclust::me() looks the function up on the search path, which needs the
# package attached.
mclust_em <- function(model) getExportedValue("mclust", paste0("me", model))
# EM to a relative log-likelihood change of 1e-14: at 1e-12 a delete-one
# refit of overlapping profiles stops about 1e-4 of its jackknife deviation
# short of the maximum.
mclust_tight <- function() {
  mclust::emControl(tol = c(1e-14, sqrt(.Machine$double.eps)), itmax = c(100000L, 100000L))
}

# ---- overlap and categorical effect sizes (test-separation.R) ----------------
# The overlapping coefficient of two normal densities: one less the absolute
# difference of the two probabilities of the interval between the points
# where the densities cross (the roots of the quadratic in x that the
# difference of the log densities is, by polyroot()); with equal variances
# they cross once, half way.
normal_overlap <- function(mean_1, variance_1, mean_2, variance_2) {
  if (abs(variance_1 - variance_2) <= 1e-12 * max(variance_1, variance_2)) {
    return(2 * stats::pnorm(-abs(mean_2 - mean_1) / (2 * sqrt(variance_1))))
  }
  crossings <- sort(Re(polyroot(c(
    mean_1^2 / variance_1 - mean_2^2 / variance_2 + log(variance_1 / variance_2),
    -2 * (mean_1 / variance_1 - mean_2 / variance_2), 1 / variance_1 - 1 / variance_2))))
  between <- function(mean, variance) diff(stats::pnorm(crossings, mean, sqrt(variance)))
  1 - abs(between(mean_1, variance_1) - between(mean_2, variance_2))
}
# The Bhattacharyya coefficient of two multivariate normal densities.
normal_bhattacharyya <- function(mean_1, sigma_1, mean_2, sigma_2) {
  pooled <- (sigma_1 + sigma_2) / 2
  exp(-(stats::mahalanobis(mean_2, mean_1, pooled) / 8 +
          log(det(pooled) / sqrt(det(sigma_1) * det(sigma_2))) / 2))
}
# Of every pair of profiles of a Gaussian mixture (lower-numbered first): the
# overlap of each indicator, then the Bhattacharyya coefficient.
gm_overlap <- function(theta, profiles, dimension, shared, full) {
  parts <- gm_unpack(theta, profiles, dimension, shared, full)
  pairs <- utils::combn(profiles, 2L)
  unlist(lapply(seq_len(ncol(pairs)), \(pair) {
    from <- pairs[1L, pair]
    to <- pairs[2L, pair]
    sigma_from <- gm_covariance(parts, from, dimension)
    sigma_to <- gm_covariance(parts, to, dimension)
    c(vapply(seq_len(dimension), \(j) {
      normal_overlap(parts$means[from, j], sigma_from[j, j], parts$means[to, j], sigma_to[j, j])
    }, numeric(1)),
    normal_bhattacharyya(parts$means[from, ], sigma_from, parts$means[to, ], sigma_to))
  }), use.names = FALSE)
}

# A mixture of classes with independent normal and categorical indicators,
# in natural parameters: the shares but the last, the means (classes by
# continuous indicators, by column), the variances (the same shape, or one
# row when shared), then per categorical indicator the probabilities of its
# categories but the first (classes by categories, by column). `spec`:
# `classes`, `continuous`, `shared`, `categories` (a named integer vector,
# one count per categorical indicator). The categorical columns of the data
# are coded 1, 2, ...
mx_unpack <- function(theta, spec) {
  dimension <- length(spec$continuous)
  owners <- if (spec$shared) 1L else spec$classes
  at <- cumsum(c(spec$classes - 1L, spec$classes * dimension, owners * dimension))
  shares <- c(theta[seq_len(at[[1L]])], 1 - sum(theta[seq_len(at[[1L]])]))
  free <- spec$classes * (spec$categories - 1L)
  ends <- at[[3L]] + cumsum(free)
  list(shares = shares,
       means = matrix(theta[at[[1L]] + seq_len(spec$classes * dimension)], spec$classes, dimension),
       variances = matrix(theta[at[[2L]] + seq_len(owners * dimension)], owners, dimension)[
         if (spec$shared) rep(1L, spec$classes) else seq_len(spec$classes), , drop = FALSE],
       probabilities = stats::setNames(lapply(seq_along(free), \(item) {
         rest <- matrix(theta[(ends[[item]] - free[[item]] + 1L):ends[[item]]], spec$classes)
         cbind(1 - rowSums(rest), rest)
       }), names(spec$categories)))
}
# The log of share times density of each unit (rows) in each class.
mx_unit_log_terms <- function(parts, spec, data) {
  vapply(seq_len(spec$classes), \(class) {
    gaussian <- Reduce(`+`, lapply(seq_along(spec$continuous), \(j) {
      stats::dnorm(data[[spec$continuous[[j]]]], parts$means[class, j], sqrt(parts$variances[class, j]), log = TRUE)
    }), numeric(nrow(data)))
    discrete <- Reduce(`+`, lapply(names(spec$categories), \(item) {
      log(parts$probabilities[[item]][class, data[[item]]])
    }), numeric(nrow(data)))
    log(parts$shares[[class]]) + gaussian + discrete
  }, numeric(nrow(data)))
}
mx_log_likelihood <- function(theta, spec, data) {
  terms <- mx_unit_log_terms(mx_unpack(theta, spec), spec, data)
  top <- apply(terms, 1L, max)
  sum(top + log(rowSums(exp(terms - top))))
}
mx_pack <- function(parts, spec) {
  c(parts$shares[-spec$classes], as.vector(parts$means),
    as.vector(if (spec$shared) parts$variances[1L, , drop = FALSE] else parts$variances),
    unlist(lapply(parts$probabilities, \(block) as.vector(block[, -1L, drop = FALSE])), use.names = FALSE))
}
# The natural parameter vector of mx_unpack() from a fitted lca() or lpa() model.
mx_theta_of_fit <- function(fit, spec) {
  mx_pack(list(shares = as.numeric(fit$profile_probabilities),
               means = if (length(spec$continuous)) unname(fit$means[, spec$continuous, drop = FALSE])
               else matrix(0, spec$classes, 0L),
               variances = if (length(spec$continuous)) unname(fit$variances[, spec$continuous, drop = FALSE])
               else matrix(0, spec$classes, 0L),
               probabilities = lapply(fit$response_probabilities[names(spec$categories)], unname)), spec)
}
# The rows get_results(fit, "separation") adds to the differences and
# distances, for every pair of classes (lower-numbered first): the overlap of
# each continuous indicator and the Bhattacharyya coefficient, then per
# categorical indicator the log odds ratio, odds ratio and risk difference of
# the second category (two categories) or the total variation distance.
mx_effects <- function(theta, spec) {
  parts <- mx_unpack(theta, spec)
  dimension <- length(spec$continuous)
  pairs <- utils::combn(spec$classes, 2L)
  unlist(lapply(seq_len(ncol(pairs)), \(pair) {
    from <- pairs[1L, pair]
    to <- pairs[2L, pair]
    continuous <- if (dimension) c(
      vapply(seq_len(dimension), \(j) {
        normal_overlap(parts$means[from, j], parts$variances[from, j], parts$means[to, j], parts$variances[to, j])
      }, numeric(1)),
      normal_bhattacharyya(parts$means[from, ], diag(parts$variances[from, ], dimension), parts$means[to, ],
                           diag(parts$variances[to, ], dimension)))
    categorical <- unlist(lapply(parts$probabilities, \(block) {
      if (ncol(block) > 2L) return(sum(abs(block[to, ] - block[from, ])) / 2)
      odds <- block[, 2L] / block[, 1L]
      c(log(odds[[to]]) - log(odds[[from]]), odds[[to]] / odds[[from]], block[to, 2L] - block[from, 2L])
    }), use.names = FALSE)
    c(continuous, categorical)
  }), use.names = FALSE)
}
# EM of the same model from a start, to a change of the log likelihood below
# `tolerance`: the refit of a bootstrap resample from the sample's estimates.
mx_em <- function(theta, spec, data, tolerance = 1e-9, max_iterations = 5000L) {
  indicator <- lapply(stats::setNames(nm = names(spec$categories)), \(item) {
    outer(data[[item]], seq_len(spec$categories[[item]]), `==`) * 1
  })
  step <- function(parts) {
    terms <- mx_unit_log_terms(parts, spec, data)
    top <- apply(terms, 1L, max)
    posterior <- exp(terms - top)
    posterior <- posterior / rowSums(posterior)
    size <- colSums(posterior)
    means <- vapply(spec$continuous, \(name) colSums(posterior * data[[name]]) / size, numeric(spec$classes))
    scatter <- vapply(seq_along(spec$continuous), \(j) {
      colSums(posterior * outer(data[[spec$continuous[[j]]]], means[, j], `-`)^2)
    }, numeric(spec$classes))
    list(shares = size / nrow(data), means = matrix(means, spec$classes),
         variances = if (spec$shared) matrix(colSums(scatter) / nrow(data), spec$classes, ncol(scatter), byrow = TRUE)
         else matrix(scatter / size, spec$classes),
         probabilities = lapply(indicator, \(dummy) crossprod(posterior, dummy) / size))
  }
  parts <- mx_unpack(theta, spec)
  previous <- -Inf
  iterations <- 0L
  # A sequential iteration: each step starts from the last.
  repeat {
    current <- mx_log_likelihood(mx_pack(parts, spec), spec, data)
    if (abs(current - previous) < tolerance || iterations >= max_iterations) break
    previous <- current
    parts <- step(parts)
    iterations <- iterations + 1L
  }
  mx_pack(parts, spec)
}
