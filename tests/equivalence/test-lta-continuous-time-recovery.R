# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(time_model = "continuous"): the continuous-time latent transition
# (hidden Markov) model. msm, depmixS4 and Latent GOLD on the kit's data are
# in test-lta-continuous-time.R; here are three further layers:
#
#   independent code   the likelihood written from the definition in
#                      helper-lta-continuous-time.R: the matrix exponential
#                      by its power series, and for each unit the sum over
#                      every sequence of profiles, at the fit's coef(). The
#                      kit's `gaussian` and `mixed` data (a covariate on the
#                      intensities, missing values, 4 to 9 occasions) and
#                      one panel of each recovery design.
#   recovery           six panels drawn in base R from known parameters (the
#                      chain as a jump process, ct_draw_panel()): two
#                      designs of three seeds, stored in data/ by
#                      fixtures/make-lta-continuous-time-recovery.R.
#   Latent GOLD 6.1    its continuous-time Markov model on each of the six
#                      panels, estimates at full precision.
#
# Mplus has no latent transition model in continuous time with unequally
# spaced occasions, so there is no Mplus layer.

latentgold <- reference_fixture("fixtures/lta-continuous-time-recovery-latentgold.json")
cases <- ct_recovery_cases()
read_panel <- function(name) {
  utils::read.table(reference_data(sprintf("data/continuous-time-lta-%s.dat", name)),
                    header = TRUE)
}
panels <- lapply(stats::setNames(paste0("recovery-", cases$case), cases$case), read_panel)
gaussian <- read_panel("gaussian")
mixed <- read_panel("mixed")
binary_items <- paste0("u", 1:4)
fit_design <- function(panel, design) {
  if (design == "gaussian") {
    lta(panel, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
        time_model = "continuous", n_starts = 4, seed = 1)
  } else {
    lta(panel, binary_items, id = "id", time = "time", n_profiles = 3,
        categorical = binary_items, time_model = "continuous", n_starts = 3, seed = 1)
  }
}
fits <- Map(fit_design, panels, cases$design)
fit_gaussian <- lta(gaussian, c("y1", "y2"), id = "id", time = "time", n_profiles = 2,
                    time_model = "continuous", n_starts = 4, seed = 1)
fit_mixed <- lta(mixed, c("y1", "u1", "u2"), id = "id", time = "time", n_profiles = 3,
                 categorical = c("u1", "u2"), transition_covariates = "g",
                 missing = "fiml", time_model = "continuous", n_starts = 4, seed = 1)
binary_levels <- stats::setNames(rep(list(c("1", "2")), 4L), binary_items)

test_that("the log likelihood is the sum over every sequence of profiles", {
  independent <- c(
    gaussian = sum(ct_path_log_likelihoods(gaussian, coef(fit_gaussian), 2L,
                                           continuous = c("y1", "y2"))),
    mixed = sum(ct_path_log_likelihoods(
      mixed, coef(fit_mixed), 3L, continuous = "y1",
      categorical = list(u1 = c("1", "2", "3"), u2 = c("1", "2")), covariates = "g")),
    "gaussian-501" = sum(ct_path_log_likelihoods(panels[["gaussian-501"]],
                                                 coef(fits[["gaussian-501"]]), 2L,
                                                 continuous = c("y1", "y2"))),
    "binary-501" = sum(ct_path_log_likelihoods(panels[["binary-501"]],
                                               coef(fits[["binary-501"]]), 3L,
                                               categorical = binary_levels)))
  ours <- c(gaussian = as.numeric(logLik(fit_gaussian)), mixed = as.numeric(logLik(fit_mixed)),
            "gaussian-501" = as.numeric(logLik(fits[["gaussian-501"]])),
            "binary-501" = as.numeric(logLik(fits[["binary-501"]])))
  # The same sums of products with another matrix exponential (power series
  # against the package's uniformisation): 1e-10 relative.
  expect_reference(
    data.frame(data = names(ours), log_likelihood = unname(ours)),
    data.frame(data = names(independent), log_likelihood = unname(independent)),
    reference = "independent: sum over every sequence of profiles with a power-series matrix exponential, base R, at coef()",
    covers = c("lta()", "logLik.multilpa_ct_lta()", "coef.multilpa_ct_lta()"),
    quantity = "log likelihood at the estimates", tolerance = 1e-10, measure = "relative",
    key = "data",
    note = "The kit's gaussian and mixed data (covariate, missing values) and one panel of each recovery design.")
  units <- c(gaussian = length(unique(gaussian$id)), mixed = length(unique(mixed$id)))
  expect_reference(c(gaussian = as.numeric(nobs(fit_gaussian)),
                     mixed = as.numeric(nobs(fit_mixed))), units,
                   reference = "independent: number of distinct units of the data, base R",
                   covers = c("lta()", "nobs.multilpa_ct_lta()"),
                   quantity = "number of units", tolerance = 0)
})

# ---- recovery -----------------------------------------------------------------
# Each estimate of coef() must lie within four of its standard errors
# (observed information) of the parameter that generated the data: a
# two-sided test at about 6e-5 per parameter, fixed before the first run.
# 400 units of 6 occasions give a log intensity a standard error of about
# 0.1; 600 units of 7 occasions and three profiles 0.15 to 0.3. The labels
# of the profiles are arbitrary: the generating parameters are named for the
# assignment nearest the estimates.
all_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), \(first) {
    lapply(all_orders(k - 1L), \(rest) c(first, setdiff(seq_len(k), first)[rest]))
  }))
}
# The generating parameters under the names of coef() when fitted profile j
# is generating profile `state_of[j]`.
ct_truth <- function(design, state_of) {
  states <- seq_along(state_of)
  cells <- function(pattern, values) {
    items <- sprintf(if (is.null(design$second)) "y%d" else "u%d", seq_len(ncol(values)))
    stats::setNames(as.vector(values[state_of, ]),
                    sprintf(pattern, rep(states, times = length(items)),
                            rep(items, each = length(states))))
  }
  moves <- expand.grid(to = states, from = states)
  moves <- moves[moves$from != moves$to, ]
  c(if (is.null(design$second)) {
      c(cells("mean.profile_%d.%s", design$means),
        cells("log_variance.profile_%d.%s", log(design$sds^2)))
    } else cells("logit.profile_%d.%s.2", stats::qlogis(design$second)),
    stats::setNames(log(design$initial[state_of[-1L]] / design$initial[state_of[1L]]),
                    sprintf("initial.profile_%d", states[-1L])),
    stats::setNames(log(design$intensity[cbind(state_of[moves$from], state_of[moves$to])]),
                    sprintf("log_intensity.%d->%d", moves$from, moves$to)))
}

test_that("lta(time_model = 'continuous') recovers the parameters that generated the data", {
  invisible(Map(\(case, name, seed) {
    design <- ct_recovery_designs[[name]]
    fit <- fits[[case]]
    estimates <- coef(fit)
    errors <- sqrt(diag(vcov(fit)))
    candidates <- lapply(all_orders(nrow(design$intensity)), \(order) ct_truth(design, order))
    stopifnot("coef() names every generating parameter" =
                setequal(names(candidates[[1L]]), names(estimates)))
    distance <- vapply(candidates, \(truth) sum((estimates[names(truth)] - truth)^2), numeric(1))
    truth <- candidates[[which.min(distance)]]
    invisible(lapply(names(truth), \(parameter) {
      expect_reference(
        estimates[[parameter]], truth[[parameter]],
        reference = "independent: recovery of the parameters of data drawn in base R from the model",
        covers = c("lta()", "coef.multilpa_ct_lta()"),
        quantity = sprintf("%s: %s, seed %d", design$label, parameter, seed),
        tolerance = 4 * errors[[parameter]],
        note = "Four standard errors of the estimate (observed information), fixed before the run.")
    }))
  }, cases$case, cases$design, cases$seed))
})

# ---- Latent GOLD ----------------------------------------------------------------

# Latent GOLD's states in latents' labels: the assignment under which the
# means (or the items' logits) are nearest.
profile_of_state <- function(case) {
  theirs <- latentgold$measurement[latentgold$measurement$case == case &
                                     latentgold$measurement$kind != "variance", ]
  theta <- coef(fits[[case]])
  name <- function(profile) {
    ifelse(theirs$kind == "mean", sprintf("mean.profile_%d.%s", profile, theirs$indicator),
           sprintf("logit.profile_%d.%s.2", profile, theirs$indicator))
  }
  orders <- all_orders(max(theirs$state))
  distance <- vapply(orders, \(order) sum((theta[name(order[theirs$state])] - theirs$estimate)^2),
                     numeric(1))
  orders[[which.min(distance)]]
}

test_that("Latent GOLD's continuous-time Markov model reaches the same fits on six panels", {
  ours_fit <- data.frame(
    case = cases$case,
    log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1)),
    n_parameters = vapply(fits, \(fit) length(coef(fit)), numeric(1)))
  # Both maximise the same likelihood; Latent GOLD stops at a tolerance of
  # 1e-12 and its write file holds full precision. 2e-5 absolute on values
  # of 7000 to 9000.
  expect_reference(ours_fit[c("case", "log_likelihood")],
                   latentgold$fit[c("case", "log_likelihood")], reference = "Latent GOLD",
                   covers = c("lta()", "logLik.multilpa_ct_lta()"), quantity = "log likelihood",
                   tolerance = 2e-5, key = "case")
  expect_reference(ours_fit[c("case", "n_parameters")],
                   latentgold$fit[c("case", "n_parameters")], reference = "Latent GOLD",
                   covers = c("lta()", "coef.multilpa_ct_lta()"),
                   quantity = "number of free parameters", tolerance = 0, key = "case")
  rows <- lapply(cases$case, \(case) {
    fit <- fits[[case]]
    order <- profile_of_state(case)
    theta <- coef(fit)
    error <- sqrt(diag(vcov(fit)))
    moves <- latentgold$transition[latentgold$transition$case == case, ]
    move_name <- sprintf("log_intensity.%d->%d", order[moves$from], order[moves$to])
    start <- latentgold$initial[latentgold$initial$case == case, ]
    probability <- get_results(fit, "initial")
    probability <- probability$probability[match(order, probability$profile)]
    items <- latentgold$measurement[latentgold$measurement$case == case, ]
    item_name <- ifelse(
      items$kind == "mean", sprintf("mean.profile_%d.%s", order[items$state], items$indicator),
      ifelse(items$kind == "variance",
             sprintf("log_variance.profile_%d.%s", order[items$state], items$indicator),
             sprintf("logit.profile_%d.%s.2", order[items$state], items$indicator)))
    is_variance <- items$kind == "variance"
    list(
      transition = data.frame(
        parameter = sprintf("%s %d->%d", case, moves$from, moves$to),
        ours = unname(theta[move_name]), ours_se = unname(error[move_name]),
        theirs = moves$log_intensity, theirs_se = moves$se),
      initial = data.frame(
        parameter = sprintf("%s state %d", case, start$state),
        ours = log(probability[start$state] / probability[1L]), theirs = start$logit),
      measurement = data.frame(
        parameter = sprintf("%s %s %s state %d", case, items$kind, items$indicator, items$state),
        kind = items$kind,
        # A variance and its standard error from the log variance.
        ours = unname(ifelse(is_variance, exp(theta[item_name]), theta[item_name])),
        ours_se = unname(ifelse(is_variance, exp(theta[item_name]), 1) * error[item_name]),
        theirs = items$estimate, theirs_se = items$se))
  })
  stack <- function(part) do.call(rbind, lapply(rows, `[[`, part))
  pair <- function(table, column) {
    list(ours = stats::setNames(table[c("parameter", column)], c("parameter", "value")),
         theirs = stats::setNames(table[c("parameter", sub("ours", "theirs", column))],
                                  c("parameter", "value")))
  }
  compare <- function(table, column, ..., verb = expect_reference) {
    sides <- pair(table, column)
    verb(sides$ours, sides$theirs, reference = "Latent GOLD", key = "parameter", ...)
  }
  estimates <- c("lta()", "coef.multilpa_ct_lta()")
  errors <- c("lta()", "vcov.multilpa_ct_lta()")
  transition <- stack("transition")
  measurement <- stack("measurement")
  logit <- measurement$kind == "logit"
  # 1e-5 on log intensities, initial logits, means and variances; 1e-4 on
  # the logit of an item, whose derivative in the probability is up to 11
  # on these data.
  compare(transition, "ours", covers = estimates, quantity = "log intensities",
          tolerance = 1e-5)
  compare(stack("initial"), "ours", covers = c("lta()", "get_results.multilpa_ct_lta()"),
          quantity = "initial logits against the first state", tolerance = 1e-5)
  compare(measurement[!logit, ], "ours", covers = estimates,
          quantity = "means and variances of the indicators", tolerance = 1e-5)
  compare(measurement[logit, ], "ours", covers = estimates,
          quantity = "logits of the second category of the items", tolerance = 1e-4)
  # Latent GOLD's standard errors of the measurement equal latents' to the
  # four decimals of its listing on the kit's data (test-lta-continuous-time.R),
  # which is 1e-3 of their size; its information matrix differs from the
  # observed information in the block of the intensities (below).
  compare(measurement, "ours_se", covers = errors,
          quantity = "standard errors of the measurement", tolerance = 1e-3,
          measure = "relative")
  compare(transition, "ours_se", covers = errors,
          quantity = "standard errors of the log intensities", tolerance = 1e-3,
          measure = "relative", verb = expect_known_difference,
          reason = paste(
            "Latent GOLD's information matrix for the intensity parameters leaves out the",
            "second derivative of the matrix exponential; latents differences its exact",
            "score, and agrees with msm's finite-difference Hessian to 1e-3 relative",
            "(test-lta-continuous-time.R; kit equivalence/continuous-time-lta,",
            "latentgold/standard-error-cause.R)."))
})
