# Shared by test-distribution-grid.R, test-distribution-grid-mplus.R and
# test-packages-distribution-grid.R: the designs, the independent skew-t
# likelihood and the reading of a skew-t fit's public tables.

# The designs of fixtures/make-distribution-grid-mplus.R, drawn here as there
# (the same seeds and calls, rounded to 8 decimals as the files Mplus reads):
#   st1  400 units, 3 indicators, two skew-t classes of 200 (6 degrees of freedom)
#   st2  500 units, 3 indicators, classes of 0.4 and 0.6 with 4 and 10 degrees of freedom
#   og1  500 units, 2 indicators, one skew-t class (5 degrees of freedom)
#   og2  600 units, 3 indicators, two skew-normal classes of 0.5
draw_skew_t_design <- function(seed, n, class, location, skew, sd, df) {
  set.seed(seed)
  class <- class(n)
  p <- ncol(location)
  w <- if (all(is.infinite(df))) rep(1, n) else stats::rgamma(n, df[class] / 2, df[class] / 2)
  values <- location[class, , drop = FALSE] +
    (skew[class, , drop = FALSE] * abs(stats::rnorm(n)) +
       matrix(stats::rnorm(n * p, sd = sd), n, p)) / sqrt(w)
  stats::setNames(as.data.frame(round(values, 8L)), c("a", "b", "c")[seq_len(p)])
}
distribution_grid_design <- function(name) {
  switch(name,
    st1 = draw_skew_t_design(20261231, 400L, \(n) rep(1:2, each = n / 2L),
                             rbind(c(0, 0, 0), c(6, 5, -5)), rbind(c(2, 1, 0), c(-1.5, 0, 2)), 0.7,
                             c(6, 6)),
    st2 = draw_skew_t_design(20261232, 500L, \(n) sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6)),
                             rbind(c(0, 0, 0), c(7, -6, 6)), rbind(c(1.5, -1, 2), c(-2, 1.5, 1)), 0.6,
                             c(4, 10)),
    og1 = draw_skew_t_design(20261233, 500L, \(n) rep(1L, n), rbind(c(0, 0)), rbind(c(2, 1.5)), 0.6, 5),
    og2 = draw_skew_t_design(20261234, 600L, \(n) rep(1:2, each = n / 2L),
                             rbind(c(0, 0, 0), c(5, 4, -4)), rbind(c(2.5, 1.5, 0), c(-2, 0, 2.5)), 0.6,
                             c(Inf, Inf)),
    stop("unknown design"))
}
# The skew-t log density in closed form (Azzalini and Capitanio 2003):
# 2 t_p(y; location, Omega, df) T(a sqrt((df + p) / (df + d)); df + p), Omega =
# scale + skew skew', d the squared Mahalanobis distance under Omega and
# a = skew' Omega^-1 (y - location) / sqrt(1 - skew' Omega^-1 skew).
hand_st_log <- function(y, location, skew, scale, df) {
  p <- ncol(y)
  omega <- scale + tcrossprod(skew)
  solved <- solve(omega, skew)
  centred <- sweep(y, 2L, location)
  distance <- stats::mahalanobis(y, location, omega)
  a <- drop(centred %*% solved) / sqrt(1 - sum(skew * solved))
  log(2) + lgamma((df + p) / 2) - lgamma(df / 2) - (p / 2) * log(pi * df) -
    as.numeric(determinant(omega, logarithm = TRUE)$modulus) / 2 -
    ((df + p) / 2) * log1p(distance / df) +
    stats::pt(a * sqrt((df + p) / (df + distance)), df + p, log.p = TRUE)
}
# The same density from the definition alone: the half-normal u and the gamma
# w integrated out numerically.
hand_st_integral <- function(row, location, skew, scale, df) {
  inverse <- solve(scale)
  constant <- (2 * pi)^(-length(row) / 2) / sqrt(det(scale))
  given_w <- function(w) {
    vapply(w, \(one) {
      stats::integrate(\(u) {
        vapply(u, \(value) {
          residual <- row - location - skew * value / sqrt(one)
          2 * stats::dnorm(value) * constant * one^(length(row) / 2) *
            exp(-0.5 * one * drop(t(residual) %*% inverse %*% residual))
        }, numeric(1))
      }, 0, Inf, rel.tol = 1e-10, subdivisions = 500L)$value * stats::dgamma(one, df / 2, df / 2)
    }, numeric(1))
  }
  stats::integrate(given_w, 0, Inf, rel.tol = 1e-9, subdivisions = 500L)$value
}
hand_mixture <- function(log_density, proportions) {
  joint <- sweep(exp(log_density), 2L, proportions, "*")
  list(log_likelihood = sum(log(rowSums(joint))), posteriors = joint / rowSums(joint))
}
# A skew-t fit's estimates from its public tables.
st_estimates <- function(fit) {
  profiles <- as.data.frame(fit, what = "profiles")
  cells <- as.data.frame(fit, what = "covariances")
  sizes <- as.data.frame(fit, what = "profile_probabilities")
  lapply(sizes$profile, \(k) {
    one <- profiles[profiles$profile == k, ]
    scale <- matrix(0, nrow(one), nrow(one), dimnames = list(one$variable, one$variable))
    block <- cells[cells$profile == k, ]
    scale[cbind(block$variable_1, block$variable_2)] <- block$scale
    scale[cbind(block$variable_2, block$variable_1)] <- block$scale
    list(proportion = sizes$probability[sizes$profile == k], location = one$location,
         scale = scale, df = one$df[[1L]], skew = one$skew)
  })
}
structure_arguments <- list(
  EEI = list(variance_model = "equal", covariance_model = "diagonal"),
  VVI = list(variance_model = "varying", covariance_model = "diagonal"),
  EEE = list(variance_model = "equal", covariance_model = "full"),
  VVV = list(variance_model = "varying", covariance_model = "full"))

# The search of every compared fit: both programs must be at the maximum.
# Four starts walk through the directions of two profiles' skews.
distribution_grid_search <- list(n_starts = 4, seed = 1, tol = 1e-10, max_iter = 20000)

# enumerate_lpa() warns once when candidates ran out of iterations, naming
# them, and its table says the same in `converged`. Here the warning is held
# against the table (given exactly when a candidate is unfinished, and naming
# each one), and the grid is returned for the comparisons, which leave the
# unfinished candidates out by that column. A skewed candidate that ended on
# the bound of its scale warns from its own fit (`latents_boundary`) and says
# so in `boundary`; that warning is expected here.
grid_checked <- function(...) {
  told <- character()
  grid <- withCallingHandlers(enumerate_lpa(...), latents_no_converge = \(condition) {
    told <<- c(told, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }, latents_boundary = \(condition) invokeRestart("muffleWarning"))
  table <- get_candidates(grid)
  unfinished <- table$candidate[!is.na(table$converged) & !table$converged]
  testthat::expect_identical(length(told), as.integer(length(unfinished) > 0L))
  if (length(unfinished) > 0L && length(told) > 0L) {
    testthat::expect_true(all(vapply(unfinished, grepl, logical(1), x = told[[1L]], fixed = TRUE)))
  }
  grid
}

# The search of the cells of a grid held against Mplus cell by cell: the
# default criterion, and 6000 iterations, which the cells with more profiles
# than the data have groups do not all end in (they are then not compared).
distribution_grid_cell_search <- list(n_starts = 4, seed = 1, max_iter = 6000)

# The number of profiles each scope of get_best() prefers by BIC, an
# unfinished candidate that is lower than the converged choice taken in its
# place (`unfinished_below`: its BIC can only fall further).
grid_preferred <- function(grid) {
  best <- get_best(grid)
  best <- best[best$criterion == "bic", ]
  table <- get_candidates(grid)
  name <- ifelse(is.na(best$unfinished_below), best$candidate, best$unfinished_below)
  at <- match(name, table$candidate)
  data.frame(among = best$among, candidate = name, n_profiles = table$n_profiles[at],
             distribution = table$distribution[at], converged = table$converged[at])
}
