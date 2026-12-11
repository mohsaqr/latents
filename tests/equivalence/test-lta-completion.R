# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Decoding and the lta() options of milestone M6 (ledger LTA-05, LTA-12, LTA-15,
# LTA-16, LTA-17): get_viterbi(), get_filtered(), measurement = "perfect",
# group_covariates, direct_effects and measurement = list(occasion = ...).
# The data are the kit equivalence/lta-completion/ (its README.md; seed 20261212),
# copied to data/lta-completion-<case>.csv. References:
#   Mplus 9.1.1 Demo   `partial` (u1's thresholds free at each occasion, u2 and
#                      u3's labelled equal), `direct` (u31 ON z1, u32 ON z2,
#                      one label) and `mixture` (two Markov chains as an LTA
#                      whose nominal indicators have intercepts fixed at
#                      +-20, c ON x1), ML with the observed information,
#                      fixtures/lta-completion-mplus.json.
#   Latent GOLD 6.1    `markov` and `mixture` (perfect measurement, as
#                      `state <- (b~err) 1 | Chain; b = -100`; the mixture with
#                      `Cluster <- 1 + x`), `decode` (Gaussian hidden Markov
#                      model) and `gaussian` (y <- z | State),
#                      fixtures/lta-completion-latentgold.json, and the
#                      `decode` run's classification=forward output,
#                      fixtures/lta-completion-latentgold-forward.csv.
#   depmixS4           the `decode` model at latents' estimates (setpars()):
#                      its likelihood, forwardbackward()$alpha and viterbi().
#   seqHMM             build_mm() and build_mmm(formula = ~ x) at latents'
#                      estimates and refitted from them (fit_model()).
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four, its forward file six significant digits) plus
# 1e-6 of the value; parameter counts and decoded paths exactly; depmixS4 and
# seqHMM, computed here at the same estimates, 1e-8. Labels: two-class
# solutions are aligned by an estimate named in each comparison.

mplus <- reference_fixture("fixtures/lta-completion-mplus.json")
latentgold <- reference_fixture("fixtures/lta-completion-latentgold.json")
forward <- reference_fixture("fixtures/lta-completion-latentgold-forward.csv")

read_case <- function(case) {
  utils::read.csv(reference_data(sprintf("data/lta-completion-%s.csv", case)))
}
items <- c("u1", "u2", "u3")
fits <- list(
  partial = lta(read_case("partial"), items, "id", 2, "time", categorical = items,
                measurement = list(occasion = "u1"), n_starts = 20, seed = 1, tol = 1e-12),
  direct = lta(read_case("direct"), items, "id", 2, "time", categorical = items,
               direct_effects = "u3 ~ z", n_starts = 20, seed = 1, tol = 1e-12),
  markov = lta(read_case("mixture"), "state", "id", 3, "time", measurement = "perfect",
               n_starts = 1, seed = 1, tol = 1e-12),
  mixture = lta(read_case("mixture"), "state", "id", 3, "time", measurement = "perfect",
                n_group_classes = 2, group_covariates = "x", n_starts = 30, seed = 1,
                tol = 1e-12),
  decode = lta(read_case("decode"), c("y1", "y2"), "id", 2, "time", n_starts = 20,
               seed = 1, tol = 1e-12),
  gaussian = lta(read_case("gaussian"), c("y", "u"), "id", 2, "time", categorical = "u",
                 direct_effects = list("y ~ z" = "varying"), n_starts = 20, seed = 1,
                 tol = 1e-12))

compare_fit <- function(fixture, program, case, digits, covers) {
  expected <- fixture$fit[fixture$fit$case == case, ]
  fit <- fits[[case]]
  expect_reference(as.integer(attr(logLik(fit), "df")), as.integer(expected$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s %s", program, case),
                   tolerance = 0)
  expect_reference(as.numeric(logLik(fit)), expected$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s %s", program, case),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected$log_likelihood))
}

test_that("partial measurement invariance is Mplus 9.1.1's", {
  covers <- c("lta()", "get_results.multilpa_lta()")
  compare_fit(mplus, "Mplus", "partial", 3L, covers)
  # Mplus's threshold is log(P(u = 0) / P(u = 1)); its class 1 is the profile
  # whose u2 threshold is negative (the high-endorsement profile).
  responses <- get_results(fits$partial, "responses")
  yes <- responses[responses$category == "1", ]
  high <- yes$profile[yes$indicator == "u2"][which.max(yes$probability[yes$indicator == "u2"])]
  rows <- mplus$thresholds
  ours <- vapply(seq_len(nrow(rows)), function(i) {
    profile <- if (rows$class[i] == 1L) high else setdiff(unique(yes$profile), high)
    at <- yes$indicator == rows$item[i] & yes$profile == profile &
      (is.na(yes$occasion) | yes$occasion == rows$occasion[i])
    stats::qlogis(1 - yes$probability[at])
  }, numeric(1))
  key <- sprintf("occasion %d class %d %s", rows$occasion, rows$class, rows$item)
  expect_reference(ours, rows$estimate, reference = mplus, covers = covers,
                   quantity = "thresholds per occasion and profile, Mplus partial",
                   tolerance = 5e-4 + 1e-6 * max(abs(rows$estimate)), key = key)
})

test_that("a categorical direct effect is Mplus 9.1.1's", {
  covers <- c("lta()", "get_results.multilpa_lta()")
  compare_fit(mplus, "Mplus", "direct", 3L, covers)
  effect <- get_results(fits$direct, "direct_effects")
  expect_reference(c(effect$estimate, effect$standard_error),
                   c(mplus$direct$estimate, mplus$direct$se), reference = mplus,
                   covers = covers, quantity = "u3 ON z and its standard error, Mplus direct",
                   tolerance = 5e-4 + 1e-6, key = c("estimate", "standard error"))
})

# Group-class logits against a reference's, up to the numbering of the two
# chains, which reverses both signs; the sign is read from the slope.
compare_cluster <- function(fixture, program, digits) {
  covers <- c("lta()", "get_results.multilpa_lta()")
  ours <- get_results(fits$mixture, "group_coefficients")
  expected <- fixture$cluster
  ours <- ours[match(expected$term, ours$term), ]
  sign <- sign(ours$estimate[ours$term == "x"]) * sign(expected$estimate[expected$term == "x"])
  expect_reference(sign * ours$estimate, expected$estimate, reference = fixture,
                   covers = covers,
                   quantity = sprintf("group-class logits on x, %s mixture", program),
                   tolerance = 0.5 * 10^-digits + 1e-6 * max(abs(expected$estimate)),
                   key = expected$term)
  expect_reference(ours$standard_error, expected$se, reference = fixture, covers = covers,
                   quantity = sprintf("standard errors of the group-class logits, %s mixture",
                                      program),
                   tolerance = 0.5 * 10^-digits + 1e-6, key = expected$term)
}

test_that("a mixture of Markov chains with a covariate is Mplus 9.1.1's", {
  compare_fit(mplus, "Mplus", "mixture", 3L, c("lta()", "get_results.multilpa_lta()"))
  compare_cluster(mplus, "Mplus", 3L)
})

test_that("Markov and mixture Markov chains are Latent GOLD 6.1's", {
  covers <- c("lta()", "get_results.multilpa_lta()")
  compare_fit(latentgold, "Latent GOLD", "markov", 4L, covers)
  compare_fit(latentgold, "Latent GOLD", "mixture", 4L, covers)
  compare_cluster(latentgold, "Latent GOLD", 4L)
})

test_that("profile-varying continuous direct effects are Latent GOLD 6.1's", {
  covers <- c("lta()", "get_results.multilpa_lta()")
  compare_fit(latentgold, "Latent GOLD", "gaussian", 4L, covers)
  compare_fit(latentgold, "Latent GOLD", "decode", 4L, covers)
  # States aligned by the intercept of y.
  profiles <- get_results(fits$gaussian, "profiles")
  effects <- get_results(fits$gaussian, "direct_effects")
  expected <- latentgold$gaussian
  ours <- effects[match(profiles$profile[order(profiles$mean)],
                        effects$profile)[rank(expected$intercept)], ]
  expect_reference(ours$estimate, expected$estimate, reference = latentgold, covers = covers,
                   quantity = "effect of z on y in each state, Latent GOLD gaussian",
                   tolerance = 5e-5 + 1e-6, key = sprintf("State %d", expected$state))
  expect_reference(ours$standard_error, expected$se, reference = latentgold, covers = covers,
                   quantity = "standard errors of the effects of z, Latent GOLD gaussian",
                   tolerance = 5e-5 + 1e-6, key = sprintf("State %d", expected$state))
})

# get_filtered() as a wide table in data order, its profiles in the order of
# the reference's states (aligned by the mean of y1).
filtered_wide <- function(fit, state_means) {
  filtered <- get_filtered(fit)
  wide <- reshape(filtered[c("group", "time", "profile", "probability")],
                  idvar = c("group", "time"), timevar = "profile", direction = "wide")
  means <- fit$means[, "y1"]
  columns <- paste0("probability.", order(means)[rank(state_means)])
  as.matrix(wide[columns])
}

test_that("filtered probabilities are Latent GOLD 6.1's classification=forward", {
  expected <- as.matrix(forward[c("state_1", "state_2")])
  ours <- filtered_wide(fits$decode, latentgold$decode_means$y1)
  expect_reference(as.vector(ours), as.vector(expected), reference = forward,
                   covers = "get_filtered()",
                   quantity = "filtered state probabilities, every row, Latent GOLD decode",
                   tolerance = 5e-6 + 1e-6)
})

test_that("filtering and Viterbi decoding are depmixS4's at the same estimates", {
  skip_without_reference("depmixS4")
  data <- read_case("decode")
  fit <- fits$decode
  model <- depmixS4::depmix(list(y1 ~ 1, y2 ~ 1), data = data, nstates = 2,
                            family = list(stats::gaussian(), stats::gaussian()),
                            ntimes = as.vector(table(data$id)))
  # depmixS4's parameter order: initial, transition rows, then per state the
  # intercept and standard deviation of each response.
  model <- depmixS4::setpars(model, c(
    fit$initial_probabilities[1L, ], as.vector(t(fit$transition_probabilities[, , 1L])),
    as.vector(rbind(fit$means[1L, ], sqrt(fit$variances[1L, ]))),
    as.vector(rbind(fit$means[2L, ], sqrt(fit$variances[2L, ])))))
  # depmixS4's logLik() is an S4 method; forwardbackward() returns the same value.
  passes <- depmixS4::forwardbackward(model)
  expect_reference(as.numeric(logLik(fit)), passes$logLike,
                   reference = "depmixS4", covers = "lta()",
                   quantity = "log likelihood at latents' estimates, decode", tolerance = 1e-8)
  filtered <- get_filtered(fit)
  expect_reference(filtered$probability, as.vector(t(passes$alpha)), reference = "depmixS4",
                   covers = "get_filtered()",
                   quantity = "filtered probabilities (forwardbackward alpha), decode",
                   tolerance = 1e-8)
  path <- depmixS4::viterbi(model)
  expect_reference(get_viterbi(fit)$profile, as.integer(path$state), reference = "depmixS4",
                   covers = "get_viterbi()", quantity = "Viterbi path, every row, decode",
                   tolerance = 0)
})

test_that("Markov and mixture Markov likelihoods are seqHMM's", {
  skip_without_reference(c("seqHMM", "TraMineR"))
  data <- read_case("mixture")
  wide <- reshape(data[c("id", "time", "state")], idvar = "id", timevar = "time",
                  direction = "wide")
  sequences <- suppressMessages(TraMineR::seqdef(wide[-1L], alphabet = c("1", "2", "3"),
                                                 cnames = as.character(1:4)))
  markov <- seqHMM::build_mm(sequences)
  expect_reference(as.numeric(logLik(fits$markov)), as.numeric(stats::logLik(markov)),
                   reference = "seqHMM", covers = "lta()",
                   quantity = "Markov chain log likelihood (build_mm)", tolerance = 1e-8)
  transitions <- get_results(fits$markov, "transitions")
  expect_reference(transitions$probability, as.vector(t(markov$transition_probs)),
                   reference = "seqHMM", covers = "lta()",
                   quantity = "Markov chain transition probabilities (build_mm)",
                   tolerance = 1e-8)
  fit <- fits$mixture
  initial <- get_results(fit, "initial")
  moves <- get_results(fit, "transitions")
  classes <- unique(initial$group_class)
  model <- seqHMM::build_mmm(
    sequences, n_clusters = 2,
    transition_probs = lapply(classes, function(h) {
      matrix(moves$probability[moves$group_class == h], 3, byrow = TRUE)
    }),
    initial_probs = lapply(classes, function(h) initial$probability[initial$group_class == h]),
    formula = ~ x, data = data[data$time == 1L, c("id", "x")],
    coefficients = cbind(0, fit$group_coefficients))
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(model)),
                   reference = "seqHMM", covers = "lta()",
                   quantity = "mixture Markov log likelihood at latents' estimates (build_mmm)",
                   tolerance = 1e-6)
  refit <- seqHMM::fit_model(model)
  expect_reference(as.numeric(logLik(fit)), refit$logLik, reference = "seqHMM",
                   covers = "lta()",
                   quantity = "mixture Markov maximum, refitted from latents' estimates",
                   tolerance = 1e-6)
})
