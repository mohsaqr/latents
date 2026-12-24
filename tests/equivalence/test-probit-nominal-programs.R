# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Probit and nominal regression mixtures against Mplus 9.1.1 (Demo) and
# Latent GOLD 6.1 on the four data sets of equivalence/mplus-fixtures case 16
# (tests/equivalence/data/probit-nominal.dat): an ordered-probit mixture
# regression, binary-probit trajectories, a nominal mixture regression with a
# slope shared by the classes, and nominal trajectories; stored in fixtures/
# probit-nominal-mplus.json and fixtures/probit-nominal-latentgold.json by
# fixtures/make-probit-nominal-mplus.R and make-probit-nominal-latentgold.R.
# The data and fits are in helper-probit-nominal.R; the references in R are in
# test-probit-nominal-regression.R.
#
# Tolerances were fixed before the first comparison; each states its basis.

# ---- Mplus 9.1.1 and Latent GOLD 6.1 -----------------------------------------------

mplus_probit_nominal <- reference_fixture("fixtures/probit-nominal-mplus.json")
latentgold_probit_nominal <- reference_fixture("fixtures/probit-nominal-latentgold.json")

# latents' class for each of a reference's classes, paired by the parameter
# case 16 pairs on.
pair_with <- function(theirs, table, model, class_column) {
  key <- list(ordprobit = c("", "x"), binprobit = c("", "(Intercept)"),
              nominal = c("c", "x"), nominaltraj = c("b", "wave"))[[model]]
  pick <- \(d, column) d[d$category == key[[1L]] & d$term == key[[2L]] & d[[column]] != "common", ]
  them <- pick(theirs, class_column)
  us <- pick(table, "class")
  ours <- us$class[order(us$estimate)]
  stats::setNames(c(ours, "common"), c(them[[class_column]][order(them$estimate)], "common"))
}

# latents' estimate and error for each stored row of a reference.
reference_rows <- function(rows, model, class_column) {
  table <- coefficient_table(probit_nominal_fits()[[model]])
  pairing <- pair_with(rows, table, model, class_column)
  at <- match(paste(pairing[rows[[class_column]]], rows$category, rows$term),
              paste(table$class, table$category, table$term))
  stopifnot("a latents coefficient for every reference row" = !anyNA(at))
  list(table = table[at, c("class", "category", "term", "estimate", "std_error")], pairing = pairing,
       key = sprintf("%s: class %s %s", model, rows[[class_column]], trimws(paste(rows$category, rows$term))))
}

test_that("probit and nominal mixtures and trajectories are Mplus 9.1.1's", {
  models <- c("ordprobit", "binprobit", "nominal", "nominaltraj")
  fits <- probit_nominal_fits()
  statistics <- do.call(rbind, lapply(models, \(model) {
    s <- as.data.frame(get_results(fits[[model]], "fit"))
    data.frame(model = model, log_likelihood = s$log_likelihood, n_parameters = s$n_parameters,
               aic = s$aic, bic = s$bic)
  }))
  stored <- mplus_probit_nominal$fit
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  expect_reference(statistics[c("model", "n_parameters")], stored[c("model", "n_parameters")],
                   reference = mplus_probit_nominal, covers = covers,
                   quantity = "number of free parameters, probit and nominal mixtures", tolerance = 0,
                   key = "model")
  # Printed to three decimals: half a unit of the last digit.
  expect_reference(statistics[c("model", "log_likelihood")], stored[c("model", "log_likelihood")],
                   reference = mplus_probit_nominal, covers = covers,
                   quantity = "log likelihood, probit and nominal mixtures", tolerance = 0.0005,
                   key = "model")
  expect_reference(statistics[c("model", "bic")], stored[c("model", "bic")],
                   reference = mplus_probit_nominal, covers = "mixture_regression()",
                   quantity = "BIC, probit and nominal mixtures", tolerance = 0.0005, key = "model")
  # SAVEDATA's eight significant digits: half a unit of the eighth, 5e-6
  # below 1000 and 5e-5 above; each program converged far past it (Mplus to
  # a log-likelihood change of 1e-10, latents to 1e-12 relative).
  expect_reference(statistics$log_likelihood, stored$log_likelihood_saved,
                   reference = mplus_probit_nominal, covers = covers,
                   quantity = "log likelihood, probit and nominal mixtures, saved digits",
                   tolerance = 5e-8, measure = "relative", key = models)
  rows <- mplus_probit_nominal$parameters
  compared <- lapply(models, \(model) reference_rows(rows[rows$model == model, ], model, "mplus_class"))
  actual <- do.call(rbind, lapply(compared, `[[`, "table"))
  key <- unlist(lapply(compared, `[[`, "key"))
  covers <- c("mixture_regression()", "get_results.latents_mixture_regression()")
  expect_reference(actual$estimate, rows$estimate, reference = mplus_probit_nominal, covers = covers,
                   quantity = "every class's thresholds and coefficients, probit and nominal mixtures",
                   tolerance = 0.0005, key = key)
  expect_reference(actual$std_error, rows$se, reference = mplus_probit_nominal,
                   covers = c(covers, "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, probit and nominal mixtures",
                   tolerance = 0.0005, key = key)
  # The same at SAVEDATA's eight significant digits: both programs converged
  # far past them, and an error near 1.6 turns a gradient of 1e-9 into
  # 3e-9; 1e-4 absolute, five times inside the printed digits.
  expect_reference(actual$estimate, rows$estimate_saved, reference = mplus_probit_nominal,
                   covers = covers,
                   quantity = "every class's thresholds and coefficients, saved digits",
                   tolerance = 1e-4, key = key)
  expect_reference(actual$std_error, rows$se_saved, reference = mplus_probit_nominal,
                   covers = c(covers, "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, saved digits",
                   tolerance = 1e-4, key = key)
  proportions <- mplus_probit_nominal$proportions
  shares <- unlist(lapply(models, \(model) {
    pairing <- compared[[match(model, models)]]$pairing
    classes <- as.data.frame(get_results(fits[[model]], "classes"))
    wanted <- proportions$mplus_class[proportions$model == model]
    classes$prior[match(pairing[as.character(wanted)], classes$class)]
  }))
  expect_reference(shares, proportions$proportion, reference = mplus_probit_nominal,
                   covers = "mixture_regression()",
                   quantity = "model-estimated class proportions, probit and nominal mixtures",
                   tolerance = 0.000005,
                   key = sprintf("%s: class %d", proportions$model, proportions$mplus_class))
})

test_that("probit and nominal mixtures and trajectories are Latent GOLD 6.1's", {
  models <- c("ordprobit", "binprobit", "nominal", "nominaltraj")
  fits <- probit_nominal_fits()
  statistics <- do.call(rbind, lapply(models, \(model) {
    s <- as.data.frame(get_results(fits[[model]], "fit"))
    data.frame(model = model, log_likelihood = s$log_likelihood, n_parameters = s$n_parameters)
  }))
  stored <- latentgold_probit_nominal$fit
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  expect_reference(statistics[c("model", "n_parameters")], stored[c("model", "n_parameters")],
                   reference = latentgold_probit_nominal, covers = covers,
                   quantity = "number of parameters, probit and nominal mixtures", tolerance = 0,
                   key = "model")
  # Latent GOLD prints four decimals: half a unit of the last digit.
  nominal <- statistics$model %in% c("nominal", "nominaltraj")
  expect_reference(statistics[nominal, c("model", "log_likelihood")],
                   stored[nominal, c("model", "log_likelihood")],
                   reference = latentgold_probit_nominal, covers = covers,
                   quantity = "log likelihood, nominal mixtures", tolerance = 0.00005, key = "model")
  # Its probit log likelihoods are not the probit likelihood at its own
  # estimates: at Latent GOLD's printed parameters the likelihood written
  # with pnorm() is -785.527299 (ordprobit) and -1158.826079 (binprobit),
  # latents' and Mplus's values, where Latent GOLD prints -785.5278 and
  # -1158.8262. Its estimates and errors agree (below).
  expect_known_difference(statistics[!nominal, c("model", "log_likelihood")],
                          stored[!nominal, c("model", "log_likelihood")],
                          reference = latentgold_probit_nominal, covers = covers,
                          quantity = "log likelihood, probit mixtures", tolerance = 0.00005,
                          key = "model",
                          reason = paste("Latent GOLD's printed log likelihood of a probit model is not",
                                         "the probit likelihood at its own printed estimates, which is",
                                         "latents' and Mplus's (to Mplus's eight saved digits); it is",
                                         "5.0e-4 lower (800 rows) and 1.2e-4 lower (2000 binary",
                                         "outcomes), as from an approximate normal distribution function."),
                          agrees_with = "the likelihood written with pnorm() at Latent GOLD's estimates")
  rows <- latentgold_probit_nominal$parameters
  compared <- lapply(models, \(model) reference_rows(rows[rows$model == model, ], model, "lg_class"))
  actual <- do.call(rbind, lapply(compared, `[[`, "table"))
  key <- unlist(lapply(compared, `[[`, "key"))
  # Cluster(2) <- 1 is the logit of Latent GOLD's class 2 against its class 1.
  logits <- latentgold_probit_nominal$logits
  logit <- vapply(seq_along(models), \(i) {
    pairing <- compared[[i]]$pairing
    classes <- as.data.frame(get_results(fits[[models[[i]]]], "classes"))
    share <- \(k) classes$prior[classes$class == pairing[[k]]]
    log(share("2") / share("1"))
  }, numeric(1))
  covers <- c("mixture_regression()", "get_results.latents_mixture_regression()")
  nominal_rows <- rows$model %in% c("nominal", "nominaltraj")
  nominal_logits <- logits$model %in% c("nominal", "nominaltraj")
  # Printed to four decimals: half a unit of the last place, plus 1e-5 for
  # where latents' search stops, which differs between processors. The
  # trajectories' intercept of class 1, printed -2.0410, sits at the rounding
  # boundary -2.04105: on GitHub's Ubuntu machines one run gave a value within
  # it (run 51540960560) and another -2.0410516, 1.6e-6 past it (run
  # 51578092978), on the same commit of R/.
  expect_reference(actual$estimate[nominal_rows], rows$estimate[nominal_rows],
                   reference = latentgold_probit_nominal, covers = covers,
                   quantity = "every class's coefficients, nominal mixtures",
                   tolerance = 0.00005 + 0.00001, key = key[nominal_rows])
  expect_reference(actual$std_error[nominal_rows], rows$se[nominal_rows],
                   reference = latentgold_probit_nominal,
                   covers = c(covers, "vcov.latents_mixture_regression()"),
                   quantity = "standard errors, nominal mixtures", tolerance = 0.00005,
                   key = key[nominal_rows])
  expect_reference(logit[nominal_logits], logits$estimate[nominal_logits],
                   reference = latentgold_probit_nominal, covers = "mixture_regression()",
                   quantity = "class logit, nominal mixtures", tolerance = 0.00005,
                   key = logits$model[nominal_logits])
  # Latent GOLD's probit estimates are not the maximum of the probit
  # likelihood: there the gradient of the likelihood written with pnorm() is
  # 3.4e-3 (ordprobit), and one Newton step on it from Latent GOLD's printed
  # estimates gives latents' and Mplus's (x of its class 1: 2.4898 to
  # 2.489204; Mplus saved 2.4892028).
  reason <- paste("Latent GOLD maximises a slightly different probit likelihood (its printed",
                  "log likelihood is not the pnorm() likelihood at its own estimates): its",
                  "ordered-probit estimates are up to 6e-4 from the exact maximum, which one",
                  "Newton step on the exact likelihood reaches from them and which is latents'",
                  "and Mplus's to Mplus's eight saved digits; its binary-probit ones up to 6.2e-5.")
  agrees <- "the maximum of the likelihood written with pnorm(), and Mplus 9.1.1"
  expect_known_difference(actual$estimate[!nominal_rows], rows$estimate[!nominal_rows],
                          reference = latentgold_probit_nominal, covers = covers,
                          quantity = "every class's thresholds and coefficients, probit mixtures",
                          tolerance = 0.00005, key = key[!nominal_rows], reason = reason,
                          agrees_with = agrees)
  expect_known_difference(actual$std_error[!nominal_rows], rows$se[!nominal_rows],
                          reference = latentgold_probit_nominal,
                          covers = c(covers, "vcov.latents_mixture_regression()"),
                          quantity = "standard errors, probit mixtures", tolerance = 0.00005,
                          key = key[!nominal_rows], reason = reason, agrees_with = agrees)
  expect_known_difference(logit[!nominal_logits], logits$estimate[!nominal_logits],
                          reference = latentgold_probit_nominal, covers = "mixture_regression()",
                          quantity = "class logit, probit mixtures", tolerance = 0.00005,
                          key = logits$model[!nominal_logits], reason = reason, agrees_with = agrees)
})
