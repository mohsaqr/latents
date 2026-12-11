# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Probit and nominal regression mixtures: mixture_regression(link =
# "probit") for binomial and ordinal outcomes, and mixture_regression(family
# = "nominal"). References:
#
# - one class: stats::glm(binomial("probit")), MASS::polr(method = "probit")
#   and nnet::multinom();
# - two classes: flexmix's FLXMRmultinom (nominal; flexmix has no probit
#   link), and a likelihood written with pnorm() and exp() alone whose
#   numDeriv Hessian gives the standard errors;
# - Mplus 9.1.1 (Demo) and Latent GOLD 6.1 on the four data sets of
#   equivalence/mplus-fixtures case 16 (tests/equivalence/data/
#   probit-nominal.dat): an ordered-probit mixture regression, binary-probit
#   trajectories, a nominal mixture regression with a slope shared by the
#   classes, and nominal trajectories; stored in fixtures/
#   probit-nominal-mplus.json and fixtures/probit-nominal-latentgold.json by
#   fixtures/make-probit-nominal-mplus.R and make-probit-nominal-latentgold.R.
#
# Tolerances were fixed before the first comparison; each states its basis.

# The four latents data sets of the file: rows (o, x, z, m), the binary panel
# (id, wave, u) and the nominal panel (id, wave, y). The file codes latents'
# nominal a, b, c as 2, 0, 1 (Mplus's reference is its last category).
probit_nominal_data <- function() {
  path <- reference_data("data/probit-nominal.dat")
  data <- stats::setNames(utils::read.table(path, na.strings = "."),
                          c("o", "x", "m", "z", paste0("b", 1:5), paste0("n", 1:4)))
  category <- \(code) factor(c("b", "c", "a")[code + 1L], levels = c("a", "b", "c"))
  long <- function(columns) {
    wide <- as.matrix(data[!is.na(data[[columns[[1L]]]]), columns])
    data.frame(id = rep(seq_len(nrow(wide)), each = length(columns)),
               wave = rep(seq_along(columns) - 1L, nrow(wide)), value = as.vector(t(wide)))
  }
  binary <- long(paste0("b", 1:5))
  nominal <- long(paste0("n", 1:4))
  list(rows = data.frame(o = data$o, x = data$x, z = data$z, m = category(data$m)),
       binary = data.frame(id = binary$id, wave = binary$wave, u = binary$value),
       nominal = data.frame(id = nominal$id, wave = nominal$wave, y = category(nominal$value)))
}

# The two-class fits of case 16, as it states them; fitted once.
probit_nominal_fits <- local({
  fits <- NULL
  function() {
    if (!is.null(fits)) return(fits)
    sets <- probit_nominal_data()
    control <- list(n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000)
    call <- \(...) do.call(mixture_regression, c(list(...), control))
    fits <<- list(
      ordprobit = call(formula = o ~ x, data = sets$rows, n_classes = 2, family = "ordinal",
                       link = "probit"),
      binprobit = call(formula = u ~ wave, data = sets$binary, n_classes = 2, family = "binomial",
                       link = "probit", id = "id", class_level = "group"),
      nominal = call(formula = m ~ x + z, data = sets$rows, n_classes = 2, family = "nominal",
                     common = "z"),
      nominaltraj = call(formula = y ~ wave, data = sets$nominal, n_classes = 2, family = "nominal",
                         id = "id", class_level = "group"))
    fits
  }
})

# A fit's coefficient table with a category column ("" for probit).
coefficient_table <- function(fit) {
  table <- as.data.frame(get_results(fit, "coefficients"))
  if (!"category" %in% names(table)) table$category <- ""
  table
}

# ---- One class ---------------------------------------------------------------

test_that("one ordered-probit class is MASS::polr(method = \"probit\")", {
  skip_without_reference("MASS")
  rows <- probit_nominal_data()$rows
  fit <- mixture_regression(o ~ x, rows, n_classes = 1, family = "ordinal", link = "probit",
                            tol = 1e-13)
  reference <- MASS::polr(factor(o) ~ x, data = rows, method = "probit", Hess = TRUE,
                          control = list(reltol = 1e-15, maxit = 10000))
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "get_results.latents_mixture_regression()")
  # One likelihood maximised by both (EM and Newton at 1e-13, BFGS at reltol
  # 1e-15): 1e-10 relative.
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                   reference = "MASS", covers = covers,
                   quantity = "log likelihood, one ordered-probit class", tolerance = 1e-10,
                   measure = "relative")
  table <- coefficient_table(fit)
  key <- c("x", "threshold:0|1", "threshold:1|2")
  ours <- table[match(key, table$term), ]
  # polr's zeta are the thresholds of P(o <= c) = Phi(zeta_c - x b): 1e-6
  # absolute on a likelihood flat to 1e-10.
  expect_reference(ours$estimate, unname(c(stats::coef(reference), reference$zeta)),
                   reference = "MASS", covers = covers,
                   quantity = "slope and thresholds, one ordered-probit class", tolerance = 1e-6,
                   key = key)
  # polr's errors are optimHess's difference of its analytic gradient (ndeps
  # 1e-3, an error of order 1e-6): 1e-4 relative.
  expect_reference(ours$std_error, unname(sqrt(diag(stats::vcov(reference)))),
                   reference = "MASS", covers = c(covers, "vcov.latents_mixture_regression()"),
                   quantity = "observed-information standard errors, one ordered-probit class",
                   tolerance = 1e-4, measure = "relative", key = key)
})

test_that("one binary-probit class is stats::glm(binomial(\"probit\")), whose errors are expected information", {
  skip_without_reference("numDeriv")
  binary <- probit_nominal_data()$binary
  fit <- mixture_regression(u ~ wave, binary, n_classes = 1, family = "binomial", link = "probit",
                            tol = 1e-13)
  reference <- stats::glm(u ~ wave, family = stats::binomial("probit"), data = binary,
                          control = stats::glm.control(epsilon = 1e-14, maxit = 100))
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "coef.latents_mixture_regression()", "vcov.latents_mixture_regression()")
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                   reference = "stats", covers = covers,
                   quantity = "log likelihood, one binary-probit class", tolerance = 1e-10,
                   measure = "relative")
  estimates <- unname(coef(fit)[c("coefficient.class_1.(Intercept)", "coefficient.class_1.wave")])
  expect_reference(estimates, unname(stats::coef(reference)), reference = "stats", covers = covers,
                   quantity = "coefficients, one binary-probit class", tolerance = 1e-7,
                   key = c("(Intercept)", "wave"))
  errors <- unname(sqrt(diag(vcov(fit)))[c("coefficient.class_1.(Intercept)", "coefficient.class_1.wave")])
  # The observed information is minus the Hessian of the log likelihood:
  # numDeriv's Richardson Hessian of the probit log likelihood written with
  # pnorm(), to 1e-6 relative.
  log_likelihood <- function(beta) {
    eta <- beta[[1L]] + beta[[2L]] * binary$wave
    sum(stats::pnorm(ifelse(binary$u == 1, eta, -eta), log.p = TRUE))
  }
  observed <- sqrt(diag(solve(-numDeriv::hessian(log_likelihood, estimates))))
  expect_reference(errors, observed, reference = "numDeriv", covers = covers,
                   quantity = "observed-information standard errors, one binary-probit class",
                   tolerance = 1e-6, measure = "relative", key = c("(Intercept)", "wave"))
  # glm's are the inverse expected (Fisher-scoring) information, which for
  # the probit link is not the observed one.
  expect_known_difference(errors, unname(sqrt(diag(stats::vcov(reference)))), reference = "stats",
                          covers = covers,
                          quantity = "standard errors against glm's expected information, one binary-probit class",
                          tolerance = 1e-6, measure = "relative", key = c("(Intercept)", "wave"),
                          reason = paste("glm() inverts the expected information (Fisher scoring);",
                                         "latents the observed one. They coincide for a canonical",
                                         "link such as the logit, not for the probit."),
                          agrees_with = "the observed information, numDeriv's Hessian above")
})

test_that("one nominal class is nnet::multinom, on rows and on a panel", {
  skip_without_reference("nnet")
  sets <- probit_nominal_data()
  cases <- list(rows = list(formula = m ~ x + z, data = sets$rows, terms = c("(Intercept)", "x", "z")),
                panel = list(formula = y ~ wave, data = sets$nominal, terms = c("(Intercept)", "wave")))
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "get_results.latents_mixture_regression()", "vcov.latents_mixture_regression()")
  invisible(Map(function(case, name) {
    fit <- mixture_regression(case$formula, case$data, n_classes = 1, family = "nominal", tol = 1e-13)
    reference <- nnet::multinom(case$formula, data = case$data, Hess = TRUE, trace = FALSE,
                                reltol = 1e-15, abstol = 1e-300, maxit = 10000)
    # BFGS to reltol 1e-15 and EM-Newton at 1e-13: 1e-10 relative.
    expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                     reference = "nnet", covers = covers,
                     quantity = sprintf("log likelihood, one nominal class (%s)", name),
                     tolerance = 1e-10, measure = "relative")
    table <- coefficient_table(fit)
    key <- as.vector(outer(c("b", "c"), case$terms, paste, sep = ":"))
    ours <- table[match(key, paste(table$category, table$term, sep = ":")), ]
    expected <- stats::coef(reference)
    errors <- matrix(sqrt(diag(stats::vcov(reference))), nrow = 2L, byrow = TRUE)
    # multinom's coefficients: 1e-5 absolute (BFGS ends on the change in the
    # objective, not the gradient); its errors invert nnet's exact Hessian:
    # 1e-5 relative.
    expect_reference(ours$estimate, as.vector(expected), reference = "nnet", covers = covers,
                     quantity = sprintf("coefficients against the first category, one nominal class (%s)", name),
                     tolerance = 1e-5, key = key)
    expect_reference(ours$std_error, as.vector(errors), reference = "nnet", covers = covers,
                     quantity = sprintf("observed-information standard errors, one nominal class (%s)", name),
                     tolerance = 1e-5, measure = "relative", key = key)
  }, cases, names(cases)))
})

# ---- Two classes: flexmix and a likelihood written out -----------------------------

test_that("two nominal classes are flexmix's FLXMRmultinom, on rows and on a panel", {
  skip_without_reference("flexmix")
  sets <- probit_nominal_data()
  cases <- list(
    rows = list(latents = list(formula = m ~ x + z, data = sets$rows),
                flexmix = m ~ x + z, terms = c("(Intercept)", "x", "z")),
    panel = list(latents = list(formula = y ~ wave, data = sets$nominal, id = "id",
                                class_level = "group"),
                 flexmix = y ~ wave | id, terms = c("(Intercept)", "wave")))
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
              "get_results.latents_mixture_regression()")
  invisible(Map(function(case, name) {
    fit <- do.call(mixture_regression, c(case$latents, list(n_classes = 2, family = "nominal",
                                                             n_starts = 20, seed = 1, tol = 1e-12,
                                                             max_iter = 5000)))
    # flexmix's EM from latents' posterior, to its own maximum; nnet's M-step
    # BFGS to reltol 1e-14.
    posterior <- as.data.frame(get_results(fit, "assignments"))
    start <- as.matrix(posterior[c("probability_class_1", "probability_class_2")])
    # One row per person under class_level = "group": spread to its rows.
    if (name == "panel") start <- start[match(case$latents$data$id, posterior$id), , drop = FALSE]
    reference <- flexmix::flexmix(case$flexmix, data = case$latents$data, cluster = start,
                                  model = flexmix::FLXMRmultinom(reltol = 1e-14, maxit = 10000),
                                  control = list(iter.max = 10000, tol = 1e-13, minprior = 0))
    # Both maximise one likelihood, flexmix's EM to a relative change of
    # 1e-13: 1e-8 relative.
    # (flexmix's logLik() is an S4 method; its slot is the value it returns.)
    expect_reference(as.numeric(logLik(fit)), reference@logLik,
                     reference = "flexmix", covers = covers,
                     quantity = sprintf("log likelihood, two nominal classes (%s)", name),
                     tolerance = 1e-8, measure = "relative")
    table <- coefficient_table(fit)
    key <- as.vector(outer(c("b", "c"), case$terms, paste, sep = ":"))
    ours <- unlist(lapply(1:2, \(k) {
      class <- table[table$class == sprintf("class_%d", k), ]
      class$estimate[match(key, paste(class$category, class$term, sep = ":"))]
    }))
    # flexmix's coefficients of component k: its (categories x terms)
    # matrix, column by column, the order of `key`.
    theirs <- unlist(lapply(1:2, \(k) as.vector(flexmix::parameters(reference, component = k))))
    # flexmix's EM converges linearly and its M-step stops on BFGS's change
    # in the objective: 1e-3 absolute in coefficients with errors near 1.
    expect_reference(ours, theirs, reference = "flexmix", covers = covers,
                     quantity = sprintf("coefficients of both classes, two nominal classes (%s)", name),
                     tolerance = 1e-3,
                     key = as.vector(outer(key, sprintf("class %d", 1:2), paste)))
  }, cases, names(cases)))
})

# The case-16 mixture likelihoods written with pnorm() and exp() alone, as a
# function of the parameter vector `theta` laid out by `layout` (class,
# category, term), the class-2 logit last.
dense_likelihoods <- function(sets) {
  softmax_log <- function(eta_b, eta_c, category) {
    eta <- cbind(0, eta_b, eta_c)
    top <- pmax(eta[, 1L], eta[, 2L], eta[, 3L])
    eta[cbind(seq_len(nrow(eta)), as.integer(category))] - top - log(rowSums(exp(eta - top)))
  }
  mix <- function(log_component, gamma) {
    # log of (1 - p) f_1 + p f_2, p = plogis(gamma), in the log scale.
    first <- log_component[[1L]] + stats::plogis(-gamma, log.p = TRUE)
    second <- log_component[[2L]] + stats::plogis(gamma, log.p = TRUE)
    top <- pmax(first, second)
    sum(top + log(exp(first - top) + exp(second - top)))
  }
  rows <- sets$rows
  binary <- sets$binary
  nominal <- sets$nominal
  list(
    ordprobit = list(
      layout = data.frame(class = rep(c("class_1", "class_2"), each = 3L), category = "",
                          term = rep(c("threshold:0|1", "threshold:1|2", "x"), 2L)),
      log_likelihood = function(theta) {
        mix(lapply(0:1, \(k) {
          cuts <- c(-Inf, theta[3L * k + 1:2], Inf)
          eta <- theta[[3L * k + 3L]] * rows$x
          log(stats::pnorm(cuts[rows$o + 2L] - eta) - stats::pnorm(cuts[rows$o + 1L] - eta))
        }), theta[[7L]])
      }),
    binprobit = list(
      layout = data.frame(class = rep(c("class_1", "class_2"), each = 2L), category = "",
                          term = rep(c("(Intercept)", "wave"), 2L)),
      log_likelihood = function(theta) {
        mix(lapply(0:1, \(k) {
          eta <- theta[[2L * k + 1L]] + theta[[2L * k + 2L]] * binary$wave
          rowsum(stats::pnorm(ifelse(binary$u == 1, eta, -eta), log.p = TRUE), binary$id)[, 1L]
        }), theta[[5L]])
      }),
    nominal = list(
      layout = data.frame(class = c(rep(c("class_1", "class_2"), each = 4L), "common", "common"),
                          category = c(rep(c("b", "b", "c", "c"), 2L), "b", "c"),
                          term = c(rep(c("(Intercept)", "x"), 4L), "z", "z")),
      log_likelihood = function(theta) {
        mix(lapply(0:1, \(k) {
          at <- 4L * k
          softmax_log(theta[[at + 1L]] + theta[[at + 2L]] * rows$x + theta[[9L]] * rows$z,
                      theta[[at + 3L]] + theta[[at + 4L]] * rows$x + theta[[10L]] * rows$z, rows$m)
        }), theta[[11L]])
      }),
    nominaltraj = list(
      layout = data.frame(class = rep(c("class_1", "class_2"), each = 4L),
                          category = rep(c("b", "b", "c", "c"), 2L),
                          term = rep(c("(Intercept)", "wave"), 4L)),
      log_likelihood = function(theta) {
        mix(lapply(0:1, \(k) {
          at <- 4L * k
          rowsum(softmax_log(theta[[at + 1L]] + theta[[at + 2L]] * nominal$wave,
                             theta[[at + 3L]] + theta[[at + 4L]] * nominal$wave, nominal$y),
                 nominal$id)[, 1L]
        }), theta[[9L]])
      }))
}

test_that("two-class probit and nominal fits have the likelihood written out, and its Hessian's errors", {
  skip_without_reference("numDeriv")
  fits <- probit_nominal_fits()
  dense <- dense_likelihoods(probit_nominal_data())
  invisible(lapply(names(dense), function(name) {
    fit <- fits[[name]]
    layout <- dense[[name]]$layout
    table <- coefficient_table(fit)
    at <- match(paste(layout$class, layout$category, layout$term),
                paste(table$class, table$category, table$term))
    membership <- as.data.frame(get_results(fit, "membership"))
    theta <- c(table$estimate[at], membership$estimate)
    errors <- c(table$std_error[at], membership$std_error)
    key <- c(trimws(paste(layout$class, layout$category, layout$term)), "class_2 logit")
    covers <- c("mixture_regression()", "logLik.latents_mixture_regression()",
                "get_results.latents_mixture_regression()", "vcov.latents_mixture_regression()")
    # The same sum of logs computed twice; only the order of the additions differs.
    expect_reference(as.numeric(logLik(fit)), dense[[name]]$log_likelihood(theta),
                     reference = "independent: mixture likelihood from stats::pnorm() and exp()",
                     covers = covers, quantity = sprintf("log likelihood, two classes (%s)", name),
                     tolerance = 1e-10, measure = "relative")
    # Thresholds, coefficients and the class logit are the table's own
    # coordinates, so the inverse observed information there is the table's
    # errors at the maximum; numDeriv's Richardson Hessian: 1e-5 relative.
    hessian <- numDeriv::hessian(dense[[name]]$log_likelihood, theta)
    expect_reference(errors, sqrt(diag(solve(-hessian))), reference = "numDeriv", covers = covers,
                     quantity = sprintf("observed-information standard errors, two classes (%s)", name),
                     tolerance = 1e-5, measure = "relative", key = key)
  }))
})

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
  expect_reference(actual$estimate[nominal_rows], rows$estimate[nominal_rows],
                   reference = latentgold_probit_nominal, covers = covers,
                   quantity = "every class's coefficients, nominal mixtures",
                   tolerance = 0.00005, key = key[nominal_rows])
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
