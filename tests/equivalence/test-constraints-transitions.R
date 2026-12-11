# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Fixed and equal initial and transition probabilities in lta()
# (R/transition-constraints.R; ledger row CON-01). References:
#   Mplus 9.1.1 Demo   the two models of the kit equivalence/constraints-transitions,
#                      three occasions of two Gaussian indicators with
#                      PARAMETERIZATION = PROBABILITY: lta2 (P(2 -> 1) @0.1; the
#                      initial share of profile 1 and P(1 -> 1) one label) and
#                      lta3 (P(start in 2) @0.3; P(1 -> 2) @0.05; staying in
#                      profiles 1 and 2 one label; P(2 -> 1) and P(3 -> 1) one
#                      label), under MLR and under ML with the observed
#                      information, fixtures/constraints-transitions-mplus.json.
#   Latent GOLD 6.1    lta2, as restrictions on the Markov logits (`t[2,1]`
#                      fixed, `t[1,1] = i[1,1]`),
#                      fixtures/constraints-transitions-latentgold.json.
#   depmixS4           both, as a hidden Markov model: its likelihood at latents'
#                      estimate and its maximum over the free parameters of
#                      the restrictions (stats::nlminb()).
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four) plus 1e-6 of the value; counts exactly. Mplus's
# MLR errors against latents' robust errors times sqrt((n - 1) / n); ML and
# Latent GOLD errors against the observed information. Latent GOLD's initial
# logit is profile 2's against profile 1's; its error is latents' initial
# probability's by the delta method, se(p) / (p (1 - p)). A probability the
# reference holds fixed must be named in latents' `fixed_by_constraints`.

mplus <- reference_fixture("fixtures/constraints-transitions-mplus.json")
latentgold <- reference_fixture("fixtures/constraints-transitions-latentgold.json")
covers <- c("lta()", "parameter_inference.multilpa_transitions()")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/constraints-%s.csv", name)))
}

rules <- list(
  lta2 = data.frame(parameter = c("transition", "initial", "transition"),
                    from = c(2, NA, 1), to = c(1, 1, 1),
                    value = c(0.1, NA, NA), equal = c(NA, "p", "p")),
  lta3 = data.frame(parameter = c("initial", "transition", "transition", "transition",
                                  "transition", "transition"),
                    from = c(NA, 1, 1, 2, 2, 3), to = c(2, 2, 1, 2, 1, 1),
                    value = c(0.3, 0.05, NA, NA, NA, NA),
                    equal = c(NA, NA, "stay", "stay", "move", "move")))
fits <- lapply(stats::setNames(nm = names(rules)), function(case) {
  lta(read_case(case), c("y1", "y2"), "id", if (case == "lta2") 2L else 3L, "time",
      n_starts = 50L, seed = 1L, tol = 1e-12, constraints = rules[[case]])
})

# latents' value and error of each reference row; a fixed probability's error
# is NA when latents names it in `fixed_by_constraints`.
latents_rows <- function(fit, rows, vcov_type, scale) {
  inference <- parameter_inference(fit, vcov_type = vcov_type)
  fixed <- attr(inference, "fixed_by_constraints")
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    term <- switch(row$kind,
      mean = , variance = row$to,
      initial = , initial_logit = "group_class_1",
      transition = sprintf("group_class_1:profile_%d", row$from))
    outcome <- if (row$kind %in% c("mean", "variance")) sprintf("profile_%d", row$from) else
      sprintf("profile_%s", if (row$kind == "initial_logit") "1" else row$to)
    parameter <- switch(row$kind, mean = "mean", variance = "variance",
                        initial = , initial_logit = "initial_probability",
                        transition = "transition_probability")
    at <- inference$parameter == parameter & inference$term == term &
      inference$outcome == outcome
    if (!any(at)) {
      name <- sprintf("profile.%s.%s.%s", parameter, outcome, term)
      stopifnot("a row latents leaves out is fixed by the constraints" = name %in% fixed)
      estimate <- if (parameter == "initial_probability") {
        fit$initial_probabilities[1L, as.integer(row$to)]
      } else fit$transition_probabilities[row$from, as.integer(row$to), 1L]
      return(c(estimate, NA_real_))
    }
    estimate <- inference$estimate[at]
    se <- scale * inference$standard_error[at]
    if (row$kind == "initial_logit") {
      # log(P(2) / P(1)), with P(1) = estimate in a two-profile model.
      c(log((1 - estimate) / estimate), se / (estimate * (1 - estimate)))
    } else c(estimate, se)
  }, numeric(2)))
  data.frame(key = sprintf("%s %s %s", rows$kind, rows$from, rows$to),
             estimate = values[, 1L], se = values[, 2L], stringsAsFactors = FALSE)
}

compare_case <- function(fixture, program, case, estimator, digits) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case & fixture$fit$estimator == estimator, ]
  rows <- fixture$parameters[fixture$parameters$case == case &
                               fixture$parameters$estimator == estimator, ]
  label <- sprintf("%s %s (%s)", program, case, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  robust <- identical(estimator, "MLR")
  n <- fit$n_groups
  ours <- latents_rows(fit, rows, if (robust) "robust" else "observed",
                       if (robust) sqrt((n - 1) / n) else 1)
  expect_reference(ours[c("key", "estimate")],
                   data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers,
                   quantity = sprintf("estimates, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * max(abs(rows$estimate)), key = "key")
  free <- !is.na(rows$se)
  expect_reference(ours[free, c("key", "se")],
                   data.frame(key = ours$key[free], se = rows$se[free]),
                   reference = fixture, covers = covers,
                   quantity = sprintf("standard errors, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6, key = "key")
  expect_reference(as.numeric(is.na(ours$se[!free])), rep(1, sum(!free)),
                   reference = fixture, covers = covers,
                   quantity = sprintf("probabilities held fixed carry no standard error, %s",
                                      label), tolerance = 0)
}

test_that("fixed and equal transition probabilities are Mplus 9.1.1's (ML)", {
  compare_case(mplus, "Mplus", "lta2", "ML", digits = 3L)
  compare_case(mplus, "Mplus", "lta3", "ML", digits = 3L)
})

test_that("fixed and equal transition probabilities are Mplus 9.1.1's (MLR)", {
  compare_case(mplus, "Mplus", "lta2", "MLR", digits = 3L)
  compare_case(mplus, "Mplus", "lta3", "MLR", digits = 3L)
})

test_that("fixed and equal transition probabilities are Latent GOLD 6.1's", {
  compare_case(latentgold, "Latent GOLD", "lta2", "ML", digits = 4L)
})

test_that("the constrained maximum is that of depmixS4's likelihood", {
  skip_without_reference("depmixS4")
  depmix_covers <- "lta()"
  # depmixS4's constrained fit goes through Rsolnp, which stops at its start
  # on lta3 ("Problem Inverting Hessian"); its likelihood (the forward
  # recursion of a hidden Markov model) is maximized here instead, by
  # stats::nlminb() over the free parameters of each case's restrictions.
  # depmixS4's parameters: the initial probabilities, the transition matrix
  # row by row, then per state the intercept and standard deviation of y1
  # and of y2.
  maps <- list(
    # Free: means and log SDs (y1 by profile, then y2), the logit of the
    # shared probability p = P(start in 1) = P(1 -> 1).
    lta2 = function(psi) {
      p <- stats::plogis(psi[[9L]])
      c(p, 1 - p, p, 1 - p, 0.1, 0.9,
        as.vector(rbind(psi[1:2], exp(psi[3:4]), psi[5:6], exp(psi[7:8]))))
    },
    # Free: means and log SDs, then P(start in 1) / 0.7, P(stay) / 0.95,
    # P(2 -> 1) = P(3 -> 1) and P(3 -> 2), each through its logit.
    lta3 = function(psi) {
      shares <- stats::plogis(psi[13:16])
      start_1 <- 0.7 * shares[[1L]]
      stay <- 0.95 * shares[[2L]]
      move <- shares[[3L]]
      other <- shares[[4L]]
      if (move + stay >= 1 || move + other >= 1) return(NULL)
      c(start_1, 0.3, 0.7 - start_1, stay, 0.05, 0.95 - stay,
        move, stay, 1 - move - stay, move, other, 1 - move - other,
        as.vector(rbind(psi[1:3], exp(psi[4:6]), psi[7:9], exp(psi[10:12]))))
    })
  invisible(lapply(names(fits), function(case) {
    fit <- fits[[case]]
    n_profiles <- fit$n_profiles
    model <- depmixS4::depmix(list(y1 ~ 1, y2 ~ 1), data = read_case(case),
                              nstates = n_profiles,
                              family = list(stats::gaussian(), stats::gaussian()),
                              ntimes = rep(3L, fit$n_groups))
    parameters_of <- maps[[case]]
    objective <- function(psi) {
      parameters <- parameters_of(psi)
      if (is.null(parameters)) return(1e10)
      -as.numeric(depmixS4::logLik(depmixS4::setpars(model, parameters)))
    }
    moves <- fit$transition_probabilities[, , 1L]
    at_fit <- c(fit$means[, "y1"], log(sqrt(fit$variances[, "y1"])),
                fit$means[, "y2"], log(sqrt(fit$variances[, "y2"])),
                if (case == "lta2") stats::qlogis(moves[1L, 1L]) else
                  stats::qlogis(c(fit$initial_probabilities[1L, 1L] / 0.7, moves[1L, 1L] / 0.95,
                                  moves[2L, 1L], moves[3L, 2L])))
    # From a perturbed start, then restarted where it stopped.
    optimum <- stats::nlminb(at_fit + 0.1, objective,
                             control = list(rel.tol = 1e-14, iter.max = 1000L, eval.max = 5000L))
    optimum <- stats::nlminb(optimum$par, objective,
                             control = list(rel.tol = 1e-15, iter.max = 1000L, eval.max = 5000L))
    expect_reference(fit$log_likelihood, objective(at_fit) * -1, reference = "depmixS4",
                     covers = depmix_covers, tolerance = 1e-8,
                     quantity = sprintf("%s log likelihood at latents' estimate, by depmixS4", case))
    expect_reference(fit$log_likelihood, -optimum$objective, reference = "depmixS4",
                     covers = depmix_covers, tolerance = 1e-6,
                     quantity = sprintf("%s constrained maximum of depmixS4's likelihood", case))
    expect_reference(parameters_of(at_fit), parameters_of(optimum$par), reference = "depmixS4",
                     covers = depmix_covers, tolerance = 1e-4,
                     quantity = sprintf("%s probabilities, means and SDs at that maximum", case))
  }))
})
