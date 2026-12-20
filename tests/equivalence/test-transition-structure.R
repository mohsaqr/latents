# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Structured transition matrices, lta(transition_structure = )
# (R/transition-structure.R; ledger row LTA-18). Seven datasets of the kit
# equivalence/transition-structure-references (its README.md): each of
# "symmetric", "tridiagonal" and "equal_moves" on three well separated
# profiles (300 units, 5 occasions) and on three overlapping ones (500
# units, 4 occasions), and equal moves on the first four sequences of
# `course_engagement`. References:
#   depmixS4      as a hidden Markov model: its likelihood at latents'
#                 estimate, and its maximum over the free parameters of the
#                 structure (stats::nlminb()).
# Tolerances: depmixS4's likelihood at the estimate 1e-8, its maximum 1e-6,
# its parameters there 1e-4; the number of free parameters exactly.

structure_cases <- c(sym_a = "symmetric", tri_a = "tridiagonal", eqm_a = "equal_moves",
                     sym_b = "symmetric", tri_b = "tridiagonal", eqm_b = "equal_moves",
                     eqm_real = "equal_moves")

structure_data <- function(case) {
  utils::read.csv(reference_data(sprintf("data/transition-structure-%s.csv", case)))
}

structure_fits <- lapply(stats::setNames(nm = names(structure_cases)), function(case) {
  lta(structure_data(case), c("y1", "y2"), "id", 3L, "time", n_starts = 40L, seed = 1L,
      tol = 1e-12, transition_structure = structure_cases[[case]])
})

test_that("the structured maximum is that of depmixS4's likelihood", {
  skip_without_reference("depmixS4")
  # depmixS4's parameters: the initial probabilities, the transition matrix
  # row by row, then per state the intercept and standard deviation of y1
  # and of y2. Free here: means and log SDs (y1 by profile, then y2), two
  # initial logits against profile 3, then the structure's own parameters.
  measurement <- function(psi) as.vector(rbind(psi[1:3], exp(psi[4:6]), psi[7:9], exp(psi[10:12])))
  initial <- function(psi) {
    odds <- c(exp(psi[13:14]), 1)
    odds / sum(odds)
  }
  maps <- list(
    # The three probabilities above the diagonal, each through its logit.
    symmetric = function(psi) {
      p <- stats::plogis(psi[15:17])
      moves <- matrix(c(0, p[1L], p[2L], p[1L], 0, p[3L], p[2L], p[3L], 0), 3L)
      if (any(rowSums(moves) >= 1)) return(NULL)
      diag(moves) <- 1 - rowSums(moves)
      c(initial(psi), as.vector(t(moves)), measurement(psi))
    },
    # Moves between adjacent profiles; the far ones at the engine's zero.
    tridiagonal = function(psi) {
      p <- stats::plogis(psi[15:18])
      if (p[2L] + p[3L] >= 1) return(NULL)
      moves <- matrix(c(1 - p[1L] - 1e-10, p[1L], 1e-10,
                        p[2L], 1 - p[2L] - p[3L], p[3L],
                        1e-10, p[4L], 1 - p[4L] - 1e-10), 3L, byrow = TRUE)
      c(initial(psi), as.vector(t(moves)), measurement(psi))
    },
    # One probability of moving, spread evenly over the two other profiles.
    equal_moves = function(psi) {
      m <- stats::plogis(psi[[15L]])
      moves <- matrix(m / 2, 3L, 3L)
      diag(moves) <- 1 - m
      c(initial(psi), as.vector(t(moves)), measurement(psi))
    })
  invisible(lapply(names(structure_cases), function(case) {
    fit <- structure_fits[[case]]
    structure <- structure_cases[[case]]
    data <- structure_data(case)
    model <- depmixS4::depmix(list(y1 ~ 1, y2 ~ 1), data = data, nstates = 3L,
                              family = list(stats::gaussian(), stats::gaussian()),
                              ntimes = as.vector(table(data$id)))
    parameters_of <- maps[[structure]]
    objective <- function(psi) {
      parameters <- parameters_of(psi)
      if (is.null(parameters)) return(1e10)
      -as.numeric(depmixS4::logLik(depmixS4::setpars(model, parameters)))
    }
    moves <- fit$transition_probabilities[, , 1L]
    start <- fit$initial_probabilities[1L, ]
    at_fit <- c(fit$means[, "y1"], log(sqrt(fit$variances[, "y1"])),
                fit$means[, "y2"], log(sqrt(fit$variances[, "y2"])),
                log(start[1:2] / start[[3L]]),
                stats::qlogis(switch(structure,
                  symmetric = c(moves[1L, 2L], moves[1L, 3L], moves[2L, 3L]),
                  tridiagonal = c(moves[1L, 2L], moves[2L, 1L], moves[2L, 3L], moves[3L, 2L]),
                  equal_moves = 1 - moves[1L, 1L])))
    # The number of free parameters of the structure is latents' count.
    expect_reference(as.integer(fit$n_parameters), length(at_fit), reference = "depmixS4",
                     covers = "lta()", tolerance = 0,
                     quantity = sprintf("%s: free parameters of the structured model", case))
    # From a perturbed start, then restarted where it stopped.
    optimum <- stats::nlminb(at_fit + 0.1, objective,
                             control = list(rel.tol = 1e-14, iter.max = 1000L, eval.max = 5000L))
    optimum <- stats::nlminb(optimum$par, objective,
                             control = list(rel.tol = 1e-15, iter.max = 1000L, eval.max = 5000L))
    expect_reference(fit$log_likelihood, objective(at_fit) * -1, reference = "depmixS4",
                     covers = "lta()", tolerance = 1e-8,
                     quantity = sprintf("%s: log likelihood at latents' estimate, by depmixS4", case))
    expect_reference(fit$log_likelihood, -optimum$objective, reference = "depmixS4",
                     covers = "lta()", tolerance = 1e-6,
                     quantity = sprintf("%s: structured maximum of depmixS4's likelihood", case))
    expect_reference(parameters_of(at_fit), parameters_of(optimum$par), reference = "depmixS4",
                     covers = "lta()", tolerance = 1e-4,
                     quantity = sprintf("%s: probabilities, means and SDs at that maximum", case))
  }))
})
