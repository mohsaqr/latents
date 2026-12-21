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
#   Mplus 9.1.1   the same model with PARAMETERIZATION = PROBABILITY: the
#                 transition probabilities of every occasion one set of
#                 labels, the structure written in MODEL CONSTRAINT
#                 (symmetric: p21 = p12, p31 = 1 - p11 - p12, p32 = 1 - p21 -
#                 p22; tridiagonal: p31 @0 and p12 = 1 - p11; equal moves:
#                 every move m, staying 1 - 2 m), ESTIMATOR = ML with the
#                 observed information, STARTS 60 15;
#                 fixtures/transition-structure-mplus.json.
#   depmixS4      as a hidden Markov model: its likelihood at latents'
#                 estimate, and its maximum over the free parameters of the
#                 structure (stats::nlminb()).
# Tolerances: half a unit of Mplus's last printed place (three decimals)
# plus 1e-6 of the value; counts exactly; depmixS4's likelihood at the
# estimate 1e-8, its maximum 1e-6, its parameters there 1e-4. Standard
# errors against the observed information. Profiles are matched by their
# mean of the first indicator, increasing, in both programs.

structure_covers <- c("lta()", "parameter_inference.multilpa_transitions()")
structure_cases <- c(sym_a = "symmetric", tri_a = "tridiagonal", eqm_a = "equal_moves",
                     sym_b = "symmetric", tri_b = "tridiagonal", eqm_b = "equal_moves",
                     eqm_real = "equal_moves")

structure_data <- function(case) {
  utils::read.csv(reference_data(sprintf("data/transition-structure-%s.csv", case)))
}

# The fits, with the boundary warnings each one raised. On eqm_real (106
# persons) no person starts in one of the three profiles: its initial
# probability is at the package's bound (1e-10), lta() says so with
# a `latents_boundary` warning, and Mplus reports the same ("ONE OR MORE
# PROBABILITY PARAMETERS WERE FIXED ...: Parameter 13, [ C1#1 ]", share
# 0.00007). The warning is recorded here and asserted below; the standard
# errors of that case are those with the probability held at its bound
# (`boundary = "fix"`), which is what Mplus prints after fixing it.
structure_boundary <- new.env()
structure_fits <- lapply(stats::setNames(nm = names(structure_cases)), function(case) {
  withCallingHandlers(
    lta(structure_data(case), c("y1", "y2"), "id", 3L, "time", n_starts = 40L, seed = 1L,
        tol = 1e-12, transition_structure = structure_cases[[case]]),
    latents_boundary = function(condition) {
      assign(case, conditionMessage(condition), envir = structure_boundary)
      invokeRestart("muffleWarning")
    })
})

test_that("only the real-data fit is on a boundary, the one Mplus reports too", {
  expect_identical(ls(structure_boundary), "eqm_real")
  fit <- structure_fits$eqm_real
  expect_lt(min(fit$initial_probabilities), 1e-8)
  expect_gt(min(fit$transition_probabilities), 0.05)
  expect_error(parameter_inference(fit, vcov_type = "observed"), class = "latents_boundary_fit")
})

# latents' estimates and errors in the reference's rows; `order` holds the
# fit's profile for each reference class.
structure_rows <- function(fit, rows) {
  order <- order(fit$means[, "y1"])
  held <- min(fit$initial_probabilities) < 1e-8
  inference <- parameter_inference(fit, vcov_type = "observed",
                                   boundary = if (held) "fix" else "error")
  profile <- function(class) sprintf("profile_%d", order[as.integer(class)])
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    at <- switch(row$kind,
      mean = inference$parameter == "mean" & inference$outcome == profile(row$from) &
        inference$term == row$to,
      variance = inference$parameter == "variance" & inference$outcome == profile(row$from) &
        inference$term == row$to,
      initial = inference$parameter == "initial_probability" &
        inference$outcome == profile(row$to),
      transition = inference$parameter == "transition_probability" &
        inference$outcome == profile(row$to) &
        inference$term == paste0("group_class_1:", profile(row$from)))
    estimate <- switch(row$kind,
      mean = fit$means[order[row$from], row$to],
      variance = fit$variances[order[row$from], row$to],
      initial = fit$initial_probabilities[1L, order[as.integer(row$to)]],
      transition = fit$transition_probabilities[order[row$from], order[as.integer(row$to)], 1L])
    c(estimate, if (any(at)) inference$standard_error[at] else NA_real_)
  }, numeric(2)))
  data.frame(key = sprintf("%s %s %s", rows$kind, rows$from, rows$to),
             estimate = values[, 1L], se = values[, 2L], stringsAsFactors = FALSE)
}

structure_compare <- function(case) {
  fit <- structure_fits[[case]]
  fixture <- reference_fixture("fixtures/transition-structure-mplus.json")
  expected_fit <- fixture$fit[fixture$fit$case == case, ]
  rows <- fixture$parameters[fixture$parameters$case == case, ]
  label <- sprintf("Mplus %s (%s)", case, structure_cases[[case]])
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = structure_covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = structure_covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5e-3 + 1e-6 * abs(expected_fit$log_likelihood))
  ours <- structure_rows(fit, rows)
  expect_reference(ours[c("key", "estimate")],
                   data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = structure_covers,
                   quantity = sprintf("estimates, %s", label),
                   tolerance = 0.5e-3 + 1e-6 * max(abs(rows$estimate)), key = "key")
  free <- !is.na(rows$se)
  expect_reference(ours[free, c("key", "se")],
                   data.frame(key = ours$key[free], se = rows$se[free]),
                   reference = fixture, covers = structure_covers,
                   quantity = sprintf("standard errors, %s", label),
                   tolerance = 0.5e-3 + 1e-6, key = "key")
}

test_that("a symmetric transition matrix is Mplus 9.1.1's", {
  structure_compare("sym_a")
  structure_compare("sym_b")
})

test_that("a tridiagonal transition matrix is Mplus 9.1.1's", {
  structure_compare("tri_a")
  structure_compare("tri_b")
})

test_that("a matrix of equal moves is Mplus 9.1.1's", {
  structure_compare("eqm_a")
  structure_compare("eqm_b")
  structure_compare("eqm_real")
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
