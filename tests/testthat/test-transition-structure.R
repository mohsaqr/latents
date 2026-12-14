# lta(transition_structure = ): structured transition matrices (LTA-18).
# Design and tolerances: equivalence/lta-structure-checks/README.md.

# The transition matrix of a fit with the profiles in the generating order
# (ascending mean of y1), so that it can be set beside a hand computation.
ordered_matrix <- function(fit) {
  by_mean <- order(fit$means[, 1L])
  matrix(fit$transition_probabilities[, , 1L], 3L, 3L)[by_mean, by_mean]
}

# A direct maximisation of the constrained likelihood: the hand forward
# recursion in a parametrisation that has the structure built in.
direct_maximum <- function(data, build, start) {
  unpack <- function(theta) {
    list(means = matrix(theta[1:6], 3L), deviations = exp(matrix(theta[7:12], 3L)),
         initial = exp(c(0, theta[13:14])) / sum(exp(c(0, theta[13:14]))),
         transition = build(theta[-(1:14)]))
  }
  objective <- function(theta) {
    p <- unpack(theta)
    if (any(p$transition <= 0)) return(1e10)
    -structure_log_likelihood(data, p$means, p$deviations, p$initial, p$transition)
  }
  best <- stats::optim(c(as.vector(structure_means()), rep(0, 6L), 0, 0, start), objective,
                       method = "BFGS", control = list(maxit = 1000L, reltol = 1e-14))
  list(log_likelihood = -best$value, transition = unpack(best$par)$transition,
       convergence = best$convergence)
}

builders <- list(
  symmetric = list(
    build = function(theta) {
      p <- stats::plogis(theta)
      m <- matrix(0, 3L, 3L)
      m[1L, 2L] <- m[2L, 1L] <- p[1L]
      m[1L, 3L] <- m[3L, 1L] <- p[2L]
      m[2L, 3L] <- m[3L, 2L] <- p[3L]
      diag(m) <- 1 - rowSums(m)
      m
    }, start = stats::qlogis(c(.13, .07, .13)), df = 3L, interior = TRUE),
  tridiagonal = list(
    build = function(theta) {
      middle <- exp(c(theta[2L], 0, theta[3L]))
      rbind(c(1 - stats::plogis(theta[1L]), stats::plogis(theta[1L]), 1e-300),
            middle / sum(middle),
            c(1e-300, stats::plogis(theta[4L]), 1 - stats::plogis(theta[4L])))
    }, start = c(stats::qlogis(.15), log(.12 / .76), log(.12 / .76), stats::qlogis(.15)),
    df = 2L, interior = FALSE),
  equal_moves = list(
    build = function(theta) {
      m <- matrix(stats::plogis(theta) / 2, 3L, 3L)
      diag(m) <- 1 - stats::plogis(theta)
      m
    }, start = stats::qlogis(.2), df = 5L, interior = TRUE))

seeds <- c(symmetric = 20261214, tridiagonal = 20261215, equal_moves = 20261216)

for (kind in names(builders)) {
  # One test per structure; the loop only names them.
  local({
    kind <- kind
    test_that(sprintf("\"%s\" is below the free fit and at the direct constrained maximum", kind), {
      data <- structure_simulate(seeds[[kind]], structure_transition(kind))
      free <- structure_fit(data)
      # A band is a band in one numbering of the profiles (and its reverse)
      # only, and a start lands in any of the six: more starts for it.
      fitted <- structure_fit(data, n_starts = if (kind == "tridiagonal") 12 else 3,
                              transition_structure = kind)
      expect_true(fitted$converged)
      expect_lte(fitted$log_likelihood, free$log_likelihood + 1e-8)
      # Parameter count: the free matrix's six less the structure's own.
      expect_identical(as.integer(free$n_parameters - fitted$n_parameters),
                       builders[[kind]]$df)
      # Likelihood-ratio check at the loose level of the kit (0.001): the
      # generating matrix has the structure approximately. It is made for the
      # structures that are equalities inside the parameter space. A band
      # fixes probabilities at zero, on its boundary, where the chi-square
      # reference does not hold; and the generating far moves (0.01, about
      # eight of the 1200 moves) are each decisive between profiles six
      # standard deviations apart, so that fit is only required to lie
      # strictly below the free one. Its maximum is checked directly below.
      ratio <- 2 * (free$log_likelihood - fitted$log_likelihood)
      if (builders[[kind]]$interior) {
        expect_gt(stats::pchisq(ratio, builders[[kind]]$df, lower.tail = FALSE), 0.001)
      } else {
        expect_gt(ratio, 0)
      }
      direct <- direct_maximum(data, builders[[kind]]$build, builders[[kind]]$start)
      expect_identical(direct$convergence, 0L)
      expect_lte(abs(direct$log_likelihood - fitted$log_likelihood), 1e-4)
      expect_lte(direct$log_likelihood, fitted$log_likelihood + 1e-6)
      expect_lte(max(abs(direct$transition - ordered_matrix(fitted))), 2e-3)
    })
  })
}

test_that("the default is the free matrix and the fit is unchanged", {
  data <- structure_simulate(20261214, structure_transition("symmetric"))
  plain <- structure_fit(data)
  free <- structure_fit(data, transition_structure = "free")
  expect_identical(free$log_likelihood, plain$log_likelihood)
  expect_identical(free$transition_probabilities, plain$transition_probabilities)
  expect_identical(free$means, plain$means)
  expect_identical(free$n_parameters, plain$n_parameters)
  expect_null(free$transition_constraints)
})

test_that("each structure holds exactly in the fitted matrix", {
  data <- structure_simulate(20261214, structure_transition("symmetric"))
  symmetric <- matrix(structure_fit(data, transition_structure = "symmetric")$
                        transition_probabilities[, , 1L], 3L)
  expect_equal(symmetric, t(symmetric), tolerance = 1e-10)
  expect_equal(rowSums(symmetric), rep(1, 3L), tolerance = 1e-10)
  expect_equal(colSums(symmetric), rep(1, 3L), tolerance = 1e-10)
  band <- matrix(structure_fit(data, transition_structure = "tridiagonal")$
                   transition_probabilities[, , 1L], 3L)
  expect_identical(c(band[1L, 3L], band[3L, 1L]), c(1e-10, 1e-10))
  moves <- matrix(structure_fit(data, transition_structure = "equal_moves")$
                    transition_probabilities[, , 1L], 3L)
  expect_equal(range(moves[row(moves) != col(moves)]), rep(moves[1L, 2L], 2L),
               tolerance = 1e-10)
})

test_that("a structure is the constraints table it stands for", {
  data <- structure_simulate(20261214, structure_transition("symmetric"))
  table <- data.frame(parameter = "transition", from = c(1, 2, 1, 3, 2, 3),
                      to = c(2, 1, 3, 1, 3, 2), equal = c("a", "a", "b", "b", "c", "c"))
  by_table <- structure_fit(data, constraints = table)
  by_name <- structure_fit(data, transition_structure = "symmetric")
  expect_identical(by_name$log_likelihood, by_table$log_likelihood)
  expect_identical(by_name$transition_probabilities, by_table$transition_probabilities)
  expect_identical(.lta_structure_constraints("tridiagonal", NULL, 2L, 1e-10), NULL)
  expect_identical(nrow(.lta_structure_constraints("tridiagonal", NULL, 4L, 1e-10)), 6L)
})

test_that("a structure is refused where it does not apply", {
  data <- structure_simulate(20261214, structure_transition("symmetric"), n = 60L)
  table <- data.frame(parameter = "transition", from = 1, to = 3, value = 1e-6)
  expect_error(structure_fit(data, transition_structure = "symmetric", constraints = table),
               class = "latents_bad_argument")
  expect_error(structure_fit(data, transition_structure = "banded"),
               class = "latents_bad_argument")
  expect_error(structure_fit(data, transition_structure = "symmetric",
                             transitions = "occasion"),
               class = "latents_bad_argument")
  expect_error(structure_fit(data, transition_structure = "symmetric", n_group_classes = 2),
               class = "latents_bad_argument")
})
