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
