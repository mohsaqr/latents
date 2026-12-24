# An independent implementation of the Rasch random-effect latent class model
# with blocks of two binary items, for test-fmm-blocks-coverage.R. It shares
# no code with latents: the likelihood of each response pattern by
# non-adaptive Gauss-Hermite product rules (Golub-Welsch nodes; fmm() places
# an equally spaced rule at each pattern's posterior), the score
# analytically, the observed information by central differences of the
# score, the sandwich from the patterns' scores.
#
#   logit P(u_ij = 1 | f, g_b, k) = f + g_b - tau_kj,  f ~ N(0, psi), g_b ~ N(0, omega)
#
# Parameters, by fmm()'s names: the logit of profile 2, the thresholds
# (profile within item), log psi, log omega. Base R only.

#' Nodes and weights of the Gauss-Hermite rule for a standard normal
#' @param n Number of nodes.
#' @return A list with `x` and `w` (the weights sum to one).
fbi_gauss_hermite <- function(n) {
  i <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- sqrt(i)
  jacobi[cbind(i + 1L, i)] <- sqrt(i)
  e <- eigen(jacobi, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1L, ]^2)
}

#' The parameter names of the model, in the order of the functions here
#' @param items The items, block after block, two a block.
#' @return A character vector.
fbi_names <- function(items) {
  c("logit.profile_2",
    sprintf("threshold.profile_%d.%s.1", rep(1:2, length(items)), rep(items, each = 2L)),
    "log_factor_variance.shared", "log_block_variance.shared")
}

#' The observed response patterns of complete 0/1 data
#' @param data Data frame of the items, block after block, two a block.
#' @return A list with `codes` (patterns by blocks; a block's code is
#'   1 + u1 + 2 u2), `counts` and `n`.
fbi_patterns <- function(data) {
  u <- as.matrix(data)
  n_blocks <- ncol(u) / 2L
  stopifnot("complete 0/1 responses, two items a block" =
              !anyNA(u) && all(u %in% 0:1) && n_blocks == round(n_blocks))
  codes <- vapply(seq_len(n_blocks), function(b) 1L + u[, 2L * b - 1L] + 2L * u[, 2L * b],
                  numeric(nrow(u)))
  key <- drop((codes - 1) %*% 4^(seq_len(n_blocks) - 1L))
  first <- !duplicated(key)
  list(codes = matrix(as.integer(codes[first, , drop = FALSE]), ncol = n_blocks),
       counts = as.vector(table(factor(key, levels = key[first]))), n = nrow(u))
}

#' Each pattern's log likelihood and score
#' @param theta The parameters, in the order of fbi_names().
#' @param patterns Result of fbi_patterns().
#' @param outer,inner Rules of fbi_gauss_hermite() for the subject factor and
#'   for a block factor.
#' @param scores Whether to compute the scores.
#' @return A list with `log_likelihood` and, with `scores`, the
#'   patterns-by-parameters `scores`.
fbi_pattern_likelihood <- function(theta, patterns, outer, inner, scores = TRUE) {
  n_blocks <- ncol(patterns$codes)
  n_patterns <- nrow(patterns$codes)
  pi2 <- stats::plogis(theta[1L])
  pi <- c(1 - pi2, pi2)
  tau <- matrix(theta[1L + seq_len(4L * n_blocks)], 2L)
  sp <- exp(theta[2L + 4L * n_blocks] / 2)
  so <- exp(theta[3L + 4L * n_blocks] / 2)
  n_outer <- length(outer$x)
  z <- base::outer(sp * outer$x, so * inner$x, `+`)
  u1 <- c(0, 1, 0, 1)
  u2 <- c(0, 0, 1, 1)
  per_profile <- lapply(1:2, function(k) {
    log_i <- array(0, c(n_outer, n_blocks, 4L))
    r_tau <- array(0, c(n_outer, n_blocks, 4L, 2L))
    r_om <- array(0, c(n_outer, n_blocks, 4L))
    r_psi <- array(0, c(n_outer, n_blocks, 4L))
    for (b in seq_len(n_blocks)) {
      p1 <- stats::plogis(z - tau[k, 2L * b - 1L])
      p2 <- stats::plogis(z - tau[k, 2L * b])
      for (code in 1:4) {
        prob <- (if (u1[code] == 1) p1 else 1 - p1) * (if (u2[code] == 1) p2 else 1 - p2)
        integral <- drop(prob %*% inner$w)
        log_i[, b, code] <- log(integral)
        if (scores) {
          d1 <- u1[code] - p1
          d2 <- u2[code] - p2
          r_tau[, b, code, 1L] <- -drop((prob * d1) %*% inner$w) / integral
          r_tau[, b, code, 2L] <- -drop((prob * d2) %*% inner$w) / integral
          both <- prob * (d1 + d2)
          r_om[, b, code] <- drop(both %*% (inner$w * inner$x)) * so / 2 / integral
          r_psi[, b, code] <- drop(both %*% inner$w) * sp * outer$x / 2 / integral
        }
      }
    }
    pick <- function(a, b) a[, b, patterns$codes[, b], drop = TRUE]
    g <- exp(Reduce(`+`, lapply(seq_len(n_blocks), function(b) pick(log_i, b)))) * outer$w
    value <- colSums(g)
    if (!scores) return(list(value = value))
    d_tau <- matrix(0, n_patterns, 2L * n_blocks)
    for (b in seq_len(n_blocks)) for (l in 1:2) {
      d_tau[, 2L * (b - 1L) + l] <- colSums(g * r_tau[, b, patterns$codes[, b], l])
    }
    d_om <- colSums(g * Reduce(`+`, lapply(seq_len(n_blocks), function(b) pick(r_om, b))))
    d_psi <- colSums(g * Reduce(`+`, lapply(seq_len(n_blocks), function(b) pick(r_psi, b))))
    list(value = value, d_tau = d_tau, d_om = d_om, d_psi = d_psi)
  })
  total <- pi[1L] * per_profile[[1L]]$value + pi[2L] * per_profile[[2L]]$value
  result <- list(log_likelihood = log(total))
  if (!scores) return(result)
  s <- matrix(0, n_patterns, length(theta))
  s[, 1L] <- pi2 * (1 - pi2) * (per_profile[[2L]]$value - per_profile[[1L]]$value) / total
  for (k in 1:2) {
    s[, 1L + 2L * (seq_len(2L * n_blocks) - 1L) + k] <- pi[k] * per_profile[[k]]$d_tau / total
  }
  s[, 2L + 4L * n_blocks] <- (pi[1L] * per_profile[[1L]]$d_psi + pi[2L] * per_profile[[2L]]$d_psi) / total
  s[, 3L + 4L * n_blocks] <- (pi[1L] * per_profile[[1L]]$d_om + pi[2L] * per_profile[[2L]]$d_om) / total
  result$scores <- s
  result
}

#' The maximum from a start, with both covariances of the estimates
#' @param patterns Result of fbi_patterns().
#' @param start Named starting values, in the order of fbi_names().
#' @param outer,inner Rules of fbi_gauss_hermite().
#' @return A list with `estimate`, `log_likelihood`, `max_score`, `observed`
#'   (the inverse of the observed information) and `robust` (the sandwich,
#'   with the factor n / (n - 1)).
fbi_fit <- function(patterns, start, outer = fbi_gauss_hermite(61L), inner = fbi_gauss_hermite(41L)) {
  objective <- function(theta) {
    -sum(patterns$counts * fbi_pattern_likelihood(theta, patterns, outer, inner, FALSE)$log_likelihood)
  }
  total_score <- function(theta) {
    colSums(patterns$counts * fbi_pattern_likelihood(theta, patterns, outer, inner)$scores)
  }
  hessian <- function(theta, h = 1e-5) {
    columns <- vapply(seq_along(theta), function(j) {
      step <- replace(numeric(length(theta)), j, h)
      (total_score(theta + step) - total_score(theta - step)) / (2 * h)
    }, numeric(length(theta)))
    (columns + t(columns)) / 2
  }
  theta <- stats::optim(start, objective, function(theta) -total_score(theta), method = "BFGS",
                        control = list(maxit = 500L, reltol = 1e-12))$par
  # Newton steps to a score of 1e-9 a subject, at most 25.
  for (iteration in seq_len(25L)) {
    gradient <- total_score(theta)
    if (max(abs(gradient)) < 1e-9 * patterns$n) break
    theta <- theta + solve(-hessian(theta), gradient)
  }
  at <- fbi_pattern_likelihood(theta, patterns, outer, inner)
  observed <- solve(-hessian(theta))
  meat <- crossprod(at$scores * sqrt(patterns$counts))
  named <- function(matrix) structure(matrix, dimnames = list(names(start), names(start)))
  list(estimate = stats::setNames(theta, names(start)),
       log_likelihood = sum(patterns$counts * at$log_likelihood),
       max_score = max(abs(colSums(patterns$counts * at$scores))),
       observed = named(observed),
       robust = named(observed %*% meat %*% observed * patterns$n / (patterns$n - 1)))
}
