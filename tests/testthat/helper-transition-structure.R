# Shared by test-transition-structure.R and test-transition-checks.R: one
# simulated design (equivalence/lta-structure-checks/README.md) and a hand
# forward-backward computation that shares no code with the package.

structure_transition <- function(kind) {
  rows <- switch(kind,
    symmetric = c(.80, .12, .08, .14, .74, .12, .06, .14, .80),
    tridiagonal = c(.84, .15, .01, .12, .76, .12, .01, .15, .84),
    equal_moves = c(.80, .11, .09, .09, .80, .11, .11, .09, .80))
  matrix(rows, 3L, 3L, byrow = TRUE)
}

structure_means <- function() cbind(c(-3, 0, 3), c(3, 0, -3))

structure_simulate <- function(seed, transition, n = 300L, n_occasions = 5L) {
  set.seed(seed)
  n_states <- nrow(transition)
  cumulative <- t(apply(transition, 1L, cumsum))
  cumulative[, n_states] <- 1
  state <- matrix(0L, n, n_occasions)
  state[, 1L] <- sample(n_states, n, replace = TRUE)
  # A Markov chain is drawn occasion by occasion: each draw needs the last.
  for (t in seq_len(n_occasions)[-1L]) {
    state[, t] <- 1L + rowSums(stats::runif(n) > cumulative[state[, t - 1L], , drop = FALSE])
  }
  states <- as.vector(t(state))
  means <- structure_means()
  data.frame(id = rep(seq_len(n), each = n_occasions),
             time = rep(seq_len(n_occasions), n),
             y1 = stats::rnorm(n * n_occasions, means[states, 1L]),
             y2 = stats::rnorm(n * n_occasions, means[states, 2L]))
}

# Densities of every occasion: a list over occasions of units-by-states
# matrices, optionally leaving one indicator out.
structure_densities <- function(data, means, deviations, without = 0L) {
  n_occasions <- max(data$time)
  lapply(seq_len(n_occasions), function(t) {
    rows <- subset(data, time == t)
    vapply(seq_len(nrow(means)), function(k) {
      first <- if (without == 1L) 1 else stats::dnorm(rows$y1, means[k, 1L], deviations[k, 1L])
      second <- if (without == 2L) 1 else stats::dnorm(rows$y2, means[k, 2L], deviations[k, 2L])
      first * second
    }, numeric(nrow(rows)))
  })
}

# The log likelihood by the scaled forward recursion.
structure_log_likelihood <- function(data, means, deviations, initial, transition) {
  density <- structure_densities(data, means, deviations)
  alpha <- sweep(density[[1L]], 2L, initial, `*`)
  total <- sum(log(rowSums(alpha)))
  alpha <- alpha / rowSums(alpha)
  # The forward recursion runs occasion by occasion: each step needs the last.
  for (t in seq_along(density)[-1L]) {
    alpha <- (alpha %*% transition) * density[[t]]
    total <- total + sum(log(rowSums(alpha)))
    alpha <- alpha / rowSums(alpha)
  }
  total
}

# Ordinary pseudo-residuals of indicator `j` by scaled forward and backward
# recursions: the weights of the profiles at occasion t given every other
# observation are (alpha_{t-1} P)_k beta_t(k) times the other indicator's
# density. Returns a units-by-occasions matrix on the uniform scale.
structure_pseudo_residuals <- function(data, means, deviations, initial, transition, j) {
  density <- structure_densities(data, means, deviations)
  other <- structure_densities(data, means, deviations, without = j)
  n_occasions <- length(density)
  n <- nrow(density[[1L]])
  n_states <- nrow(means)
  predicted <- vector("list", n_occasions)
  predicted[[1L]] <- matrix(initial, n, n_states, byrow = TRUE)
  alpha <- predicted[[1L]] * density[[1L]]
  alpha <- alpha / rowSums(alpha)
  # Forward, occasion by occasion.
  for (t in seq_len(n_occasions)[-1L]) {
    predicted[[t]] <- alpha %*% transition
    alpha <- predicted[[t]] * density[[t]]
    alpha <- alpha / rowSums(alpha)
  }
  backward <- vector("list", n_occasions)
  backward[[n_occasions]] <- matrix(1, n, n_states)
  # Backward, occasion by occasion.
  for (t in rev(seq_len(n_occasions - 1L))) {
    beta <- (backward[[t + 1L]] * density[[t + 1L]]) %*% t(transition)
    backward[[t]] <- beta / rowSums(beta)
  }
  variable <- c("y1", "y2")[[j]]
  vapply(seq_len(n_occasions), function(t) {
    rows <- subset(data, time == t)
    weight <- predicted[[t]] * other[[t]] * backward[[t]]
    weight <- weight / rowSums(weight)
    distribution <- vapply(seq_len(n_states), function(k) {
      stats::pnorm(rows[[variable]], means[k, j], deviations[k, j])
    }, numeric(n))
    rowSums(weight * distribution)
  }, numeric(n))
}

structure_fit <- function(data, n_starts = 3, ...) {
  lta(data, vars = c("y1", "y2"), id = "id", n_profiles = 3, time = "time",
      n_starts = n_starts, seed = 1, ...)
}
