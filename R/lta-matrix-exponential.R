# The matrix exponential of a transition intensity matrix and its derivative.
#
# A continuous-time Markov chain with intensity matrix Q (off-diagonal
# entries the rates of the moves, rows summing to zero) has transition
# probabilities P(t) = exp(Q t) over an interval of length t. They are
# computed from the eigendecomposition Q = A diag(lambda) A^-1, which gives
# every interval at once,
#
#   P(t) = A diag(exp(lambda t)) A^-1,
#   dP(t) / d theta = A (G o Psi(t)) A^-1,  G = A^-1 (dQ / d theta) A,
#   Psi_ij(t) = (exp(lambda_i t) - exp(lambda_j t)) / (lambda_i - lambda_j),
#   Psi_ii(t) = t exp(lambda_i t)
#
# (Kalbfleisch and Lawless 1985, section 3; Jennrich and Bright 1976). An
# intensity matrix need not be diagonalisable, and one that nearly is not has
# an ill-conditioned A. Then the exponential is computed by scaling and
# squaring with the degree-13 Pade approximant (Higham 2005), and the
# derivative as the upper right block of the exponential of
# [[Q t, (dQ / d theta) t], [0, Q t]] (Van Loan 1978).
#
# Higham, N. J. (2005). The scaling and squaring method for the matrix
# exponential revisited. SIAM Journal on Matrix Analysis and Applications,
# 26, 1179-1193.
# Jennrich, R. I., & Bright, P. B. (1976). Fitting systems of linear
# differential equations using computer generated exact derivatives.
# Technometrics, 18, 385-392.
# Kalbfleisch, J. D., & Lawless, J. F. (1985). The analysis of panel data
# under a Markov assumption. Journal of the American Statistical Association,
# 80, 863-871.
# Van Loan, C. F. (1978). Computing integrals involving the matrix
# exponential. IEEE Transactions on Automatic Control, 23, 395-404.

#' Matrix exponential by scaling and squaring with the degree-13 Pade approximant
#'
#' @param matrix A square numeric matrix.
#' @return `exp(matrix)`.
#' @noRd
.lta_ct_pade <- function(matrix) {
  stopifnot("`matrix` must be a finite square numeric matrix" =
              is.matrix(matrix) && is.numeric(matrix) &&
              nrow(matrix) == ncol(matrix) && all(is.finite(matrix)))
  size <- nrow(matrix)
  identity <- diag(size)
  norm_one <- max(colSums(abs(matrix)))
  # Higham (2005), table 2.3: the degree-13 approximant is accurate to unit
  # roundoff for a one-norm up to 5.37.
  squarings <- if (norm_one > 5.371920351148152) {
    as.integer(ceiling(log2(norm_one / 5.371920351148152)))
  } else 0L
  scaled <- matrix / 2^squarings
  b <- c(64764752532480000, 32382376266240000, 7771770303897600,
         1187353796428800, 129060195264000, 10559470521600, 670442572800,
         33522128640, 1323241920, 40840800, 960960, 16380, 182, 1)
  second <- scaled %*% scaled
  fourth <- second %*% second
  sixth <- fourth %*% second
  odd <- scaled %*% (sixth %*% (b[14L] * sixth + b[12L] * fourth + b[10L] * second) +
                       b[8L] * sixth + b[6L] * fourth + b[4L] * second +
                       b[2L] * identity)
  even <- sixth %*% (b[13L] * sixth + b[11L] * fourth + b[9L] * second) +
    b[7L] * sixth + b[5L] * fourth + b[3L] * second + b[1L] * identity
  result <- solve(even - odd, even + odd)
  # Squaring undoes the scaling: each product is the square of the last.
  Reduce(function(power, step) power %*% power, seq_len(squarings), result)
}

#' The moves of a chain: every ordered pair of distinct profiles
#' @param n_profiles Number of profiles.
#' @return A two-column integer matrix (`from`, `to`), by origin and then
#'   destination; the packing order of the intensities.
#' @noRd
.lta_ct_moves <- function(n_profiles) {
  from <- rep(seq_len(n_profiles), each = n_profiles)
  to <- rep(seq_len(n_profiles), times = n_profiles)
  matrix(c(from[from != to], to[from != to]), ncol = 2L,
         dimnames = list(NULL, c("from", "to")))
}

#' The intensity matrix of a vector of log intensities
#' @param log_intensity One log intensity per move, in the order of
#'   `.lta_ct_moves()`.
#' @param n_profiles Number of profiles.
#' @return The profiles-by-profiles intensity matrix; rows sum to zero.
#' @noRd
.lta_ct_generator <- function(log_intensity, n_profiles) {
  moves <- .lta_ct_moves(n_profiles)
  generator <- matrix(0, n_profiles, n_profiles)
  generator[moves] <- exp(log_intensity)
  diag(generator) <- -rowSums(generator)
  generator
}

#' The eigendecomposition of an intensity matrix, when it can be used
#'
#' @param generator An intensity matrix.
#' @return `NULL` when the matrix is not diagonalisable to working accuracy
#'   (the eigenvector matrix is singular or reproduces the matrix with a
#'   relative error above 1e-9); otherwise a list with `values`, `vectors`
#'   and `inverse`.
#' @noRd
.lta_ct_spectral <- function(generator) {
  decomposition <- eigen(generator, symmetric = FALSE)
  vectors <- decomposition$vectors
  if (rcond(vectors) < 1e-12) return(NULL)
  inverse <- solve(vectors)
  rebuilt <- vectors %*% (decomposition$values * inverse)
  error <- max(Mod(rebuilt - generator)) / max(1, max(abs(generator)))
  if (!is.finite(error) || error > 1e-9) return(NULL)
  list(values = decomposition$values, vectors = vectors, inverse = inverse)
}

#' The divided differences of the exponential at pairs of eigenvalues
#'
#' @param values Eigenvalues.
#' @param times Interval lengths.
#' @return A `length(times)` by `K^2` matrix; column `i + (j - 1) K` holds
#'   `(exp(lambda_i t) - exp(lambda_j t)) / (lambda_i - lambda_j)`, with its
#'   limit `t exp(lambda_i t)` where the two eigenvalues coincide.
#' @noRd
.lta_ct_divided_differences <- function(values, times) {
  size <- length(values)
  first <- rep(values, times = size)
  second <- rep(values, each = size)
  if (!is.complex(values)) {
    # The larger eigenvalue of each pair is factored out, so the remaining
    # exponent is never positive and nothing overflows:
    # t exp(t max) (1 - exp(-t |d|)) / (t |d|).
    exponent <- -outer(times, abs(first - second))
    ratio <- ifelse(abs(exponent) < 1e-8, 1 + exponent / 2,
                    expm1(exponent) / exponent)
    return(times * exp(outer(times, pmax(first, second))) * ratio)
  }
  gap <- outer(times, first - second)
  close <- Mod(gap) < 1e-5
  series <- times * exp(outer(times, second)) * (1 + gap / 2 + gap^2 / 6)
  quotient <- (exp(outer(times, first)) - exp(outer(times, second))) /
    matrix(first - second, length(times), size^2, byrow = TRUE)
  quotient[close] <- series[close]
  quotient
}

#' Transition probabilities of an intensity matrix over a set of intervals
#'
#' @param log_intensity One log intensity per move, in the order of
#'   `.lta_ct_moves()`.
#' @param n_profiles Number of profiles.
#' @param times Positive interval lengths.
#' @param derivatives Whether to return the derivatives.
#' @param method `"auto"` (the eigendecomposition where it is usable, the
#'   Pade approximant otherwise), `"eigen"` or `"pade"`.
#' @return A list with `probabilities` (`length(times)` by `K^2`; row `t`
#'   holds `exp(Q t)` column by column, so column `from + (to - 1) K` is the
#'   probability of `to` after `t` given `from`), `derivatives` (an array,
#'   intervals by `K^2` by moves: the derivative with respect to each log
#'   intensity; `NULL` unless asked for) and `method` (the one used).
#' @noRd
.lta_ct_transition_probabilities <- function(log_intensity, n_profiles, times,
                                             derivatives = TRUE,
                                             method = "auto") {
  stopifnot("`method` must be \"auto\", \"eigen\" or \"pade\"" =
              method %in% c("auto", "eigen", "pade"))
  moves <- .lta_ct_moves(n_profiles)
  generator <- .lta_ct_generator(log_intensity, n_profiles)
  spectral <- if (!identical(method, "pade") && all(is.finite(generator))) {
    .lta_ct_spectral(generator)
  }
  if (identical(method, "eigen") && is.null(spectral)) {
    stop(errorCondition(
      "The intensity matrix is not diagonalisable to working accuracy.",
      class = "latents_bad_transition", call = NULL))
  }
  n_times <- length(times)
  cells <- n_profiles^2
  if (is.null(spectral)) {
    zero <- matrix(0, n_profiles, n_profiles)
    by_time <- lapply(times, function(t) {
      probabilities <- .lta_ct_pade(generator * t)
      slopes <- if (derivatives) {
        vapply(seq_len(nrow(moves)), function(u) {
          direction <- zero
          direction[moves[u, 1L], moves[u, 2L]] <- generator[moves[u, 1L], moves[u, 2L]]
          direction[moves[u, 1L], moves[u, 1L]] <- -generator[moves[u, 1L], moves[u, 2L]]
          block <- .lta_ct_pade(rbind(cbind(generator * t, direction * t),
                                      cbind(zero, generator * t)))
          as.vector(block[seq_len(n_profiles), n_profiles + seq_len(n_profiles)])
        }, numeric(cells))
      }
      list(probabilities = as.vector(probabilities), slopes = slopes)
    })
    probabilities <- t(matrix(vapply(by_time, `[[`, numeric(cells), "probabilities"),
                              cells, n_times))
    slopes <- if (derivatives) {
      aperm(array(vapply(by_time, `[[`, numeric(cells * nrow(moves)), "slopes"),
                  c(cells, nrow(moves), n_times)), c(3L, 1L, 2L))
    }
    return(list(probabilities = pmax(probabilities, 0), derivatives = slopes,
                method = "pade"))
  }
  vectors <- spectral$vectors
  inverse <- spectral$inverse
  # Row i + (j - 1) K: the rank-one matrix a_i b_j' as a vector, with a_i a
  # column of the eigenvectors and b_j' a row of their inverse.
  pairs <- kronecker(inverse, t(vectors))
  diagonal <- (seq_len(n_profiles) - 1L) * n_profiles + seq_len(n_profiles)
  probabilities <- Re(exp(outer(times, spectral$values)) %*%
                        pairs[diagonal, , drop = FALSE])
  slopes <- NULL
  if (derivatives) {
    divided <- .lta_ct_divided_differences(spectral$values, times)
    n_moves <- nrow(moves)
    # Column u: G_u = A^-1 (dQ / d log q_u) A as a vector, where dQ has
    # q_u in the move's cell and -q_u on its origin's diagonal.
    difference <- vectors[moves[, 2L], , drop = FALSE] -
      vectors[moves[, 1L], , drop = FALSE]
    rotated <- inverse[rep(seq_len(n_profiles), times = n_profiles), moves[, 1L],
                       drop = FALSE] *
      t(difference)[rep(seq_len(n_profiles), each = n_profiles), , drop = FALSE]
    rotated <- rotated * rep(generator[moves], each = cells)
    weighted <- pairs[, rep(seq_len(cells), times = n_moves), drop = FALSE] *
      rotated[, rep(seq_len(n_moves), each = cells), drop = FALSE]
    slopes <- array(Re(divided %*% weighted), c(n_times, cells, n_moves))
  }
  list(probabilities = pmax(probabilities, 0), derivatives = slopes, method = "eigen")
}
