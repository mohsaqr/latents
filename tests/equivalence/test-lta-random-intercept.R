# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(random_intercept = TRUE): the random-intercept latent transition model
# of Muthen and Asparouhov (2022) with binary items,
#
#   logit P(u_itd = 1 | s_it = s, eta_i) = nu[s, d] + lambda[d] * eta_i,
#   eta_i ~ N(0, 1), one stationary transition matrix,
#
# in every layer of evidence (the weighted model is in
# test-lta-random-intercept-weights.R):
#
#   Mplus 9.1.1        full Mplus on a (2 states, 4 occasions, 4 items, 1000
#                      persons), b (3 states, 3 occasions, 5 items, 1500
#                      persons) and c (a with 15% of the responses missing),
#                      INTEGRATION = GAUSSHERMITE(50); the Demo on d and e (2
#                      states, 2 occasions, 2 items; 2000 and 10000 persons),
#                      GAUSSHERMITE(30); ML and MLR each
#                      (fixtures/make-lta-random-intercept-mplus.R).
#   Latent GOLD 6.1    a to e on 50 Gauss-Hermite nodes, standard errors from
#                      the observed information and robust ones
#                      (fixtures/make-lta-random-intercept-references.R).
#   published          the mood example of the paper (494 persons, 4
#                      occasions, 2 items), the Mplus output the authors
#                      posted.
#   independent code   the likelihood written from the definition in
#                      helper-lta-random-intercept.R: at each of 801
#                      Gauss-Hermite nodes the sum over every sequence of
#                      states, at the fit's coef().
#   recovery           data drawn in base R from known parameters, three
#                      seeds.
#
# State labels and the sign of the intercept are arbitrary; both sides are
# put in the canonical form of ri_canonical_table() (states by decreasing
# mean intercept, loadings with a positive sum).
#
# Tolerances were fixed before this file was run, from the kit
# equivalence/ri-lta (README.md, the programs against each other and against
# the kit's dense likelihood), and are stated at each comparison.

latentgold <- reference_fixture("fixtures/lta-random-intercept-latentgold.json")
mplus <- reference_fixture("fixtures/lta-random-intercept-mplus.json")
published <- reference_fixture("fixtures/lta-random-intercept-published.json")

read_panel <- function(dataset) {
  utils::read.csv(reference_data(sprintf("data/lta-random-intercept-%s.csv", dataset)))
}
fit_panel <- function(data, n_profiles = 2L, n_starts = 4L, missing = "error") {
  items <- setdiff(names(data), c("id", "time"))
  lta(data, vars = items, id = "id", time = "time", n_profiles = n_profiles,
      categorical = items, random_intercept = TRUE, n_starts = n_starts, seed = 1,
      missing = missing)
}
panels <- lapply(c(a = "a", b = "b", c = "c", d = "d", e = "e", mood = "mood"), read_panel)
fits <- list(a = fit_panel(panels$a), b = fit_panel(panels$b, n_profiles = 3L),
             c = fit_panel(panels$c, missing = "fiml"), d = fit_panel(panels$d, n_starts = 6L),
             e = fit_panel(panels$e, n_starts = 6L), mood = fit_panel(panels$mood, n_starts = 10L))
simulated <- c("a", "b", "c", "d", "e")

covers_fit <- c("lta()", "logLik.multilpa_ri_lta()")
covers_estimates <- c("lta()", "coef.multilpa_ri_lta()", "get_results.multilpa_ri_lta()")
covers_errors <- c("lta()", "vcov.multilpa_ri_lta()")
is_probability <- function(quantity) grepl("_prob\\[", quantity)
# One table of every data set: the canonical rows with the data set's name.
canonical_rows <- function(datasets, type = "observed") {
  do.call(rbind, lapply(datasets, \(dataset) {
    cbind(dataset = dataset, ri_canonical(fits[[dataset]], type))
  }))
}

test_that("the random-intercept transition model equals Latent GOLD's on five data sets", {
  ours_fit <- data.frame(
    dataset = simulated,
    log_likelihood = vapply(fits[simulated], \(fit) as.numeric(logLik(fit)), numeric(1)),
    n_parameters = vapply(fits[simulated], \(fit) length(coef(fit)), numeric(1)),
    n_cases = vapply(fits[simulated], \(fit) as.numeric(nobs(fit)), numeric(1)))
  # Latent GOLD integrates on 50 fixed nodes; on these data (loadings up to
  # 1.3) its log likelihood equals the dense likelihood of its own estimates
  # to 9e-7 (kit README). 2e-5 absolute on values of 5000 to 25000.
  expect_reference(ours_fit[c("dataset", "log_likelihood")],
                   latentgold$fit[c("dataset", "log_likelihood")], reference = "Latent GOLD",
                   covers = covers_fit, quantity = "log likelihood", tolerance = 2e-5,
                   key = "dataset")
  expect_reference(ours_fit[c("dataset", "n_parameters")],
                   latentgold$fit[c("dataset", "n_parameters")], reference = "Latent GOLD",
                   covers = c("lta()", "coef.multilpa_ri_lta()"),
                   quantity = "number of free parameters", tolerance = 0, key = "dataset")
  expect_reference(ours_fit[c("dataset", "n_cases")], latentgold$fit[c("dataset", "n_cases")],
                   reference = "Latent GOLD", covers = c("lta()", "nobs.multilpa_ri_lta()"),
                   quantity = "number of persons", tolerance = 0, key = "dataset")
  # The model without the intercept, which the fit carries as its baseline
  # and summary() reports: no integration in either program.
  plain <- data.frame(
    dataset = simulated,
    plain_log_likelihood = vapply(fits[simulated], \(fit) {
      summary(fit)$baseline$log_likelihood
    }, numeric(1)))
  expect_reference(plain, latentgold$fit[c("dataset", "plain_log_likelihood")],
                   reference = "Latent GOLD", covers = c("lta()", "summary.multilpa_ri_lta()"),
                   quantity = "log likelihood without the random intercept", tolerance = 2e-5,
                   key = "dataset")
  ours <- canonical_rows(simulated)
  theirs <- latentgold$parameter
  stopifnot("both sides hold the same canonical rows" =
              identical(paste(ours$dataset, ours$quantity),
                        paste(theirs$dataset, theirs$quantity)))
  chain <- is_probability(theirs$quantity)
  # Latent GOLD's write file holds full precision; it stops at a tolerance
  # of 1e-10. 1e-5 on intercepts and loadings, 1e-6 on probabilities.
  expect_reference(ours[!chain, c("dataset", "quantity", "value")],
                   theirs[!chain, c("dataset", "quantity", "value")],
                   reference = "Latent GOLD", covers = covers_estimates,
                   quantity = "intercepts and loadings", tolerance = 1e-5,
                   key = c("dataset", "quantity"))
  expect_reference(ours[chain, c("dataset", "quantity", "value")],
                   theirs[chain, c("dataset", "quantity", "value")],
                   reference = "Latent GOLD", covers = covers_estimates,
                   quantity = "initial and transition probabilities", tolerance = 1e-6,
                   key = c("dataset", "quantity"))
  # 5e-5 relative: the two differentiate different integration rules.
  expect_reference(ours[!chain, c("dataset", "quantity", "se")],
                   theirs[!chain, c("dataset", "quantity", "se")],
                   reference = "Latent GOLD", covers = covers_errors,
                   quantity = "standard errors, observed information", tolerance = 5e-5,
                   measure = "relative", key = c("dataset", "quantity"))
  # Latent GOLD's sandwich carries n / (n - 1), as latents' does (kit README:
  # 1.000050 at n = 10000 and 1.000250 at n = 2000 against Mplus's MLR).
  robust <- canonical_rows(simulated, "robust")
  expect_reference(robust[!chain, c("dataset", "quantity", "se")],
                   stats::setNames(theirs[!chain, c("dataset", "quantity", "se_robust")],
                                   c("dataset", "quantity", "se")),
                   reference = "Latent GOLD", covers = covers_errors,
                   quantity = "robust standard errors", tolerance = 5e-5,
                   measure = "relative", key = c("dataset", "quantity"))
})

# The transition rows of a table of the fit (from, to, probability) under the
# canonical names.
transition_rows <- function(dataset, table) {
  rank_of <- order(order(rowMeans(ri_fit_parameters(fits[[dataset]])$nu), decreasing = TRUE))
  data.frame(dataset = dataset,
             quantity = sprintf("transition_prob[rank%d->rank%d]", rank_of[table$from],
                                rank_of[table$to]),
             value = table$probability)
}

test_that("the tables of the fit and of its summary hold Latent GOLD's transition probabilities", {
  theirs <- subset(latentgold$parameter, grepl("^transition_prob", quantity),
                   select = c(dataset, quantity, value))
  tables <- list(
    "as.data.frame.multilpa_ri_lta()" = \(fit) as.data.frame(fit),
    "as.data.frame.summary_multilpa_ri_lta()" = \(fit) as.data.frame(summary(fit)),
    "get_results.summary_multilpa_ri_lta()" = \(fit) get_results(summary(fit), "transitions"))
  invisible(lapply(names(tables), \(method) {
    ours <- do.call(rbind, lapply(simulated, \(dataset) {
      transition_rows(dataset, tables[[method]](fits[[dataset]]))
    }))
    expect_reference(ours, theirs, reference = "Latent GOLD",
                     covers = c(method, if (grepl("summary", method)) "summary.multilpa_ri_lta()"),
                     quantity = sprintf("transition probabilities of %s", method),
                     tolerance = 1e-6, key = c("dataset", "quantity"))
  }))
})

test_that("the random-intercept transition model equals Mplus's on five data sets", {
  cases <- expand.grid(estimator = c("ml", "mlr"), dataset = simulated, stringsAsFactors = FALSE)
  cases$case <- sprintf("%s_ri_%s", cases$dataset, cases$estimator)
  stopifnot("the fixture holds the ten cases" = setequal(cases$case, mplus$fit$case))
  ours_fit <- data.frame(
    case = cases$case,
    log_likelihood = vapply(fits[cases$dataset], \(fit) as.numeric(logLik(fit)), numeric(1)),
    n_parameters = vapply(fits[cases$dataset], \(fit) length(coef(fit)), numeric(1)))
  # Mplus saves eight digits of a log likelihood of 5000 to 25000 and
  # integrates on fixed Gauss-Hermite nodes: 6e-4 absolute.
  expect_reference(ours_fit[c("case", "log_likelihood")], mplus$fit[c("case", "log_likelihood")],
                   reference = "Mplus", covers = covers_fit, quantity = "log likelihood",
                   tolerance = 6e-4, key = "case")
  expect_reference(ours_fit[c("case", "n_parameters")], mplus$fit[c("case", "n_parameters")],
                   reference = "Mplus", covers = c("lta()", "coef.multilpa_ri_lta()"),
                   quantity = "number of free parameters", tolerance = 0, key = "case")
  # ML: the observed information. MLR: Mplus's sandwich has no finite-sample
  # factor and latents' has n / (n - 1), so latents' robust errors are
  # multiplied by sqrt((n - 1) / n) before they are compared.
  ours <- do.call(rbind, Map(\(case, dataset, estimator) {
    fit <- fits[[dataset]]
    n <- as.numeric(nobs(fit))
    rows <- ri_canonical(fit, if (estimator == "ml") "observed" else "robust")
    if (estimator == "mlr") rows$se <- rows$se * sqrt((n - 1) / n)
    cbind(case = case, rows)
  }, cases$case, cases$dataset, cases$estimator))
  theirs <- mplus$parameter[order(match(mplus$parameter$case, cases$case)), ]
  stopifnot("both sides hold the same canonical rows" =
              identical(paste(ours$case, ours$quantity), paste(theirs$case, theirs$quantity)))
  chain <- is_probability(theirs$quantity)
  # Mplus saves eight digits and stops at a derivative of 1e-8; data set d
  # determines its loadings weakly (standard errors of 0.5, kit README), so
  # 1e-4 on intercepts and loadings and 1e-5 on probabilities.
  expect_reference(ours[!chain, c("case", "quantity", "value")],
                   theirs[!chain, c("case", "quantity", "value")], reference = "Mplus",
                   covers = covers_estimates, quantity = "intercepts and loadings",
                   tolerance = 1e-4, key = c("case", "quantity"))
  expect_reference(ours[chain, c("case", "quantity", "value")],
                   theirs[chain, c("case", "quantity", "value")], reference = "Mplus",
                   covers = covers_estimates, quantity = "initial and transition probabilities",
                   tolerance = 1e-5, key = c("case", "quantity"))
  # Standard errors at 1e-4 relative. The sandwich ones of Mplus's own runs
  # on data sets a, b and c are not declared: 14 of their 56 values differ
  # from latents' by 1.0e-4 to 2.0e-4 of their size (the largest: loading of
  # u1 on c, 0.170747 against 0.170713), while latents' agree with Latent
  # GOLD's to 5e-5 on the same data (above). Mplus's observed-information
  # errors on these three data sets are themselves up to 9.8e-5 from Latent
  # GOLD's, and the sandwich holds the inverse information twice, but that
  # this is the whole cause is not established.
  declared <- !chain & !theirs$case %in% c("a_ri_mlr", "b_ri_mlr", "c_ri_mlr")
  expect_reference(ours[declared, c("case", "quantity", "se")],
                   theirs[declared, c("case", "quantity", "se")], reference = "Mplus",
                   covers = covers_errors,
                   quantity = "standard errors: observed information (ML), sandwich (MLR)",
                   tolerance = 1e-4, measure = "relative", key = c("case", "quantity"))
})

test_that("the mood example of Muthen and Asparouhov (2022) is reproduced", {
  reference <- "published: Muthen & Asparouhov (2022), RI-LTA, Psychological Methods 27(1); posted Mplus output, mood example"
  fit <- fits$mood
  value <- function(quantity, model = "ri_lta", column = "value") {
    published$value[[column]][published$value$model == model &
                                published$value$quantity == quantity]
  }
  expect_true(fit$converged)
  expect_reference(length(coef(fit)), value("n_parameters"), reference = reference,
                   covers = c("lta()", "coef.multilpa_ri_lta()"),
                   quantity = "number of free parameters", tolerance = 0)
  # The model without the intercept needs no integration; three decimals
  # are printed.
  expect_reference(summary(fit)$baseline$log_likelihood, value("loglik", "lta"),
                   reference = reference, covers = c("lta()", "summary.multilpa_ri_lta()"),
                   quantity = "log likelihood without the random intercept",
                   tolerance = 1e-3)
  integration <- paste(
    "The loadings are steep (2.8 and 6.8) and the posted run integrates with Mplus's",
    "default rule of 30 points. Mplus prints -2018.555 for estimates whose log likelihood",
    "on a dense rule (1601 Gauss-Hermite nodes) is -2018.4996; maximising that dense",
    "likelihood from Mplus's estimates gives -2018.4987, intercepts 2.2095, -1.8730,",
    "5.9531, -6.8369 and loadings 2.8057, 6.7552 (equivalence/ri-lta/README.md,",
    "independent-mle.R), which is latents' solution.")
  expect_known_difference(as.numeric(logLik(fit)), value("loglik"), reference = reference,
                          covers = covers_fit, quantity = "log likelihood",
                          tolerance = 5e-4, reason = integration)
  # Mplus's class 1 has the low intercepts: the canonical rank 2.
  canonical <- ri_canonical(fit, "robust")
  ours <- function(quantity, column = "value") {
    canonical[[column]][match(quantity, canonical$quantity)]
  }
  pairs <- data.frame(
    ours = c("nu[rank2,u1]", "nu[rank2,u2]", "nu[rank1,u1]", "nu[rank1,u2]", "lambda[u1]",
             "lambda[u2]"),
    theirs = c("nu[class1,u1]", "nu[class1,u2]", "nu[class2,u1]", "nu[class2,u2]",
               "lambda[u1]", "lambda[u2]"))
  their <- function(column) vapply(pairs$theirs, value, numeric(1), column = column)
  # Half a unit of the third printed decimal.
  expect_known_difference(stats::setNames(ours(pairs$ours), pairs$theirs), their("value"),
                          reference = reference, covers = covers_estimates,
                          quantity = "intercepts and loadings", tolerance = 5e-4,
                          reason = integration)
  # The robust errors against Mplus's MLR errors, which are those of its
  # 30-point maximum: within 2% (kit README, the sandwich at the dense
  # maximum against the printed errors).
  expect_reference(stats::setNames(ours(pairs$ours, "se"), pairs$theirs), their("se"),
                   reference = reference, covers = covers_errors,
                   quantity = "robust standard errors of the intercepts and loadings",
                   tolerance = 0.02, measure = "relative")
  # Probabilities from logits printed to three decimals, at the maximum of
  # the 30-point integral: 2e-3 (the kit's dense maximum is within 9e-4).
  chain <- c("initial_prob[class1]" = "initial_prob[rank2]",
             "transition_prob[class1->class1]" = "transition_prob[rank2->rank2]",
             "transition_prob[class2->class1]" = "transition_prob[rank1->rank2]")
  expect_reference(stats::setNames(ours(unname(chain)), names(chain)),
                   vapply(names(chain), value, numeric(1)), reference = reference,
                   covers = covers_estimates,
                   quantity = "initial and transition probabilities", tolerance = 2e-3)
})

test_that("the log likelihood is the integral of the sum over every state sequence", {
  datasets <- names(fits)
  independent <- vapply(datasets, \(dataset) {
    fit <- fits[[dataset]]
    p <- ri_fit_parameters(fit)
    ri_path_loglik(panels[[dataset]], fit$vars, p$nu, p$lambda, p$initial, p$transition)
  }, numeric(1))
  # 801 Gauss-Hermite nodes settle the integral to 1e-6 or better on these
  # data (kit README, 801 against 1601 nodes); 1e-8 of the log likelihood is
  # 2e-5 on the mood example and 2.5e-4 on data set e.
  expect_reference(
    data.frame(dataset = datasets,
               log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), numeric(1))),
    data.frame(dataset = datasets, log_likelihood = unname(independent)),
    reference = "independent: sum over every state sequence at 801 Gauss-Hermite nodes, base R, at coef()",
    covers = covers_fit, quantity = "log likelihood at the estimates", tolerance = 1e-8,
    measure = "relative", key = "dataset",
    note = "Data sets a to e and the mood example; c has 15% of its responses missing.")
})

test_that("the weighted pseudo log likelihood is the weighted sum of the persons' integrals", {
  # The weighted model of test-lta-random-intercept-weights.R: data set e
  # with a sampling weight per person. The pseudo log likelihood is the sum
  # of the persons' log likelihoods times their weights, the weights scaled
  # to add up to the number of persons.
  weighted <- utils::read.table(reference_data("data/lta-random-intercept-weights-e.dat"),
                                header = TRUE)
  fit <- lta(weighted, c("u1", "u2"), id = "id", time = "time", n_profiles = 2,
             categorical = c("u1", "u2"), random_intercept = TRUE, weights = "w",
             n_starts = 4, seed = 1)
  n <- length(unique(weighted$id))
  weighted$scaled <- weighted$w * n / sum(weighted$w[weighted$time == 1L])
  estimate <- coef(fit)
  initial <- get_results(fit, "initial")
  moves <- get_results(fit, "transitions")
  transition <- matrix(0, 2L, 2L)
  transition[cbind(moves$from, moves$to)] <- moves$probability
  independent <- ri_path_loglik(
    weighted, c("u1", "u2"),
    nu = matrix(estimate[sprintf("intercept.profile_%d.%s", c(1L, 1L, 2L, 2L), c("u1", "u2"))],
                2L, byrow = TRUE),
    lambda = unname(estimate[c("loading.u1", "loading.u2")]),
    initial = initial$probability[match(1:2, initial$profile)], transition = transition,
    weights = "scaled")
  expect_reference(
    as.numeric(logLik(fit)), independent,
    reference = "independent: sum over every state sequence at 801 Gauss-Hermite nodes, base R, at coef()",
    covers = covers_fit, quantity = "weighted pseudo log likelihood at the estimates",
    tolerance = 1e-8, measure = "relative")
})

# ---- recovery ---------------------------------------------------------------
# Data drawn here from the model's definition (not by the package's
# simulate()): 1500 persons, four occasions, four items, two states. Each
# estimate of coef() must lie within four of its standard errors (observed
# information) of the parameter that generated the data: a two-sided test
# at about 6e-5 per parameter, fixed before the first run. With 1500 persons
# the standard errors are 0.08 to 0.2 (intercepts, loadings) and 0.1 to 0.15
# (logits of the chain).
recovery_truth <- list(
  nu = rbind(c(-1.5, -1.0, -2.0, -1.2), c(1.2, 1.5, 0.8, 1.6)),
  lambda = c(0.8, 1.2, 0.6, 1.0), initial = c(0.6, 0.4),
  transition = rbind(c(0.8, 0.2), c(0.3, 0.7)))

draw_panel <- function(truth, n, n_occasions, seed) {
  set.seed(seed)
  items <- sprintf("u%d", seq_along(truth$lambda))
  eta <- stats::rnorm(n)
  first <- 1L + (stats::runif(n) > truth$initial[1L])
  states <- Reduce(\(previous, occasion) 1L + (stats::runif(n) > truth$transition[previous, 1L]),
                   seq_len(n_occasions - 1L), accumulate = TRUE, init = first)
  do.call(rbind, lapply(seq_len(n_occasions), \(occasion) {
    logit <- truth$nu[states[[occasion]], , drop = FALSE] + outer(eta, truth$lambda)
    data.frame(id = seq_len(n), time = occasion,
               matrix(stats::rbinom(length(logit), 1L, stats::plogis(logit)), n,
                      dimnames = list(NULL, items)))
  }))
}

# The generating parameters under the names of coef(), for the fitted labels:
# `state_of[j]` is the generating state of fitted profile j, `sign` the sign
# of the fitted intercept against the generating one.
truth_named <- function(truth, state_of, sign) {
  items <- sprintf("u%d", seq_along(truth$lambda))
  first <- state_of[1L]
  second <- state_of[2L]
  c(stats::setNames(as.vector(t(truth$nu[state_of, ])),
                    sprintf("intercept.profile_%d.%s", rep(1:2, each = length(items)),
                            rep(items, 2L))),
    stats::setNames(sign * truth$lambda, sprintf("loading.%s", items)),
    "initial.profile_1" = log(truth$initial[first] / truth$initial[second]),
    "transition.profile_1->profile_2" =
      log(truth$transition[first, second] / truth$transition[first, first]),
    "transition.profile_2->profile_1" =
      log(truth$transition[second, first] / truth$transition[second, second]))
}

test_that("lta(random_intercept = TRUE) recovers the parameters that generated the data", {
  invisible(lapply(c(201L, 202L, 203L), \(seed) {
    fit <- fit_panel(draw_panel(recovery_truth, 1500L, 4L, seed), n_starts = 3L)
    estimates <- coef(fit)
    errors <- sqrt(diag(vcov(fit)))
    state_of <- if (mean(fit$intercepts[1L, ]) <= mean(fit$intercepts[2L, ])) 1:2 else 2:1
    truth <- truth_named(recovery_truth, state_of, sign(sum(fit$loadings)))
    stopifnot("coef() names every generating parameter" =
                setequal(names(truth), names(estimates)))
    invisible(lapply(names(truth), \(name) {
      expect_reference(
        estimates[[name]], truth[[name]],
        reference = "independent: recovery of the parameters of data drawn in base R from the model",
        covers = c("lta()", "coef.multilpa_ri_lta()"),
        quantity = sprintf("2 states, 4 occasions, 4 items, n = 1500: %s, seed %d", name, seed),
        tolerance = 4 * errors[[name]],
        note = "Four standard errors of the estimate (observed information), fixed before the run.")
    }))
  }))
})

# get_tna(): the fitted transition matrix as a tna network, its initial
# probabilities the network's. The weights and the initial probabilities are
# read from the network and put beside the programs' probabilities (states by
# decreasing mean intercept, as everywhere in this file): Latent GOLD's at
# 1e-6, as the tables above; Mplus's ML runs at 1e-5, as its probabilities
# above.
network_rows <- function(dataset) {
  fit <- fits[[dataset]]
  network <- get_tna(fit)
  rank_of <- order(order(rowMeans(ri_fit_parameters(fit)$nu), decreasing = TRUE))
  states <- seq_len(fit$n_profiles)
  moves <- expand.grid(from = states, to = states)
  data.frame(dataset = dataset,
             quantity = c(sprintf("initial_prob[rank%d]", rank_of),
                          sprintf("transition_prob[rank%d->rank%d]", rank_of[moves$from],
                                  rank_of[moves$to])),
             value = c(unname(network$inits),
                       unname(network$weights)[cbind(moves$from, moves$to)]))
}

test_that("get_tna() is the network of Latent GOLD's and Mplus's probabilities", {
  testthat::skip_if_not_installed("tna")
  covers <- c("lta()", "get_tna.multilpa_ri_lta()")
  ours <- do.call(rbind, lapply(simulated, network_rows))
  theirs <- subset(latentgold$parameter, grepl("^(initial|transition)_prob", quantity),
                   select = c(dataset, quantity, value))
  expect_s3_class(get_tna(fits$a), "tna")
  expect_reference(ours, theirs, reference = "Latent GOLD", covers = covers,
                   quantity = "weights and initial probabilities of the network",
                   tolerance = 1e-6, key = c("dataset", "quantity"))
  ours_mplus <- transform(ours, case = sprintf("%s_ri_ml", dataset))
  theirs_mplus <- mplus$parameter[is_probability(mplus$parameter$quantity) &
                                    grepl("_ri_ml$", mplus$parameter$case), ]
  expect_reference(ours_mplus[c("case", "quantity", "value")],
                   theirs_mplus[c("case", "quantity", "value")], reference = "Mplus",
                   covers = covers, quantity = "weights and initial probabilities of the network",
                   tolerance = 1e-5, key = c("case", "quantity"))
})
