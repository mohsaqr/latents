# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Standard-error variants of a plain lca() or lpa() fit (ledger EST-11):
# parameter_inference(vcov_type = "expected") and
# parameter_inference(method = "jackknife"). References:
#   independent   the expected information of a latent class model coded in
#                 helper-inference-references.R from the pattern probabilities
#                 in natural parameters
#   poLCA         delete-one refits by poLCA's EM, started from the fitted
#                 tables, and Efron's (1982) jackknife formula
#   mclust        delete-one refits by mclust::me(), started from the fit's
#                 posterior probabilities, and the same formula (the one of
#                 summary.MclustBootstrap for type = "jk")
#   recovery      the standard deviation of the estimates over data sets
#                 drawn by simulab, and the coverage of the intervals
#   mclust        MclustBootstrap(type = "jk", "bs", "wlbs") from the same
#                 maximum: the jackknife and the bootstrap errors
#   Latent GOLD 6.1   fixtures/standard-error-variants-latentgold.json (kit
#                 equivalence/se-identification): standarderrors (observed
#                 information), =expected, =jackknife and =npbootstrap.
#                 Mplus 9.1.1 has neither an expected information nor a
#                 jackknife for a mixture (the kit's README) and is no
#                 reference of this file.
# Data (data/se-identification/): poLCA's cheating (Dayton, 319 students),
# values (Goodman's Stouffer-Toby items, 216 respondents) and gss82
# (McCutcheon, 1202 respondents); faithful, iris and mclust's diabetes.
# Tolerances were fixed before the first comparison:
#   expected information against the independent code   1e-6 relative
#   jackknife against delete-one refits                  1e-4 relative (the
#     refits stop at a relative log-likelihood change of 1e-12 (poLCA) or
#     1e-14 (mclust); n - 1 deviations of
#     about 1/n add up)
#   recovery   mean error within 20% of the Monte Carlo standard deviation
#     (three of its standard errors at 200 replicates, plus the estimator's
#     own finite-sample bias); coverage of the 95% interval within 0.05

error_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "se-identification", paste0(name, ".csv"))))
}
relative <- "relative"
class_fits <- lapply(c(cheating = "cheating", values = "values", gss82 = "gss82"), \(name) {
  data <- error_data(name)
  list(data = data, fit = suppressMessages(lca(data, names(data), n_classes = 2, n_starts = 20, seed = 1,
                                                tol = 1e-12)))
})
# The rows of the table that vary: every share and response probability.
varying <- function(table) table[table$level != "group", , drop = FALSE]

test_that("expected-information errors match the information coded from the model", {
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  reference <- "independent: expected information from the pattern probabilities in natural parameters"
  invisible(lapply(names(class_fits), \(name) {
    fit <- class_fits[[name]]$fit
    table <- varying(parameter_inference(fit, vcov_type = "expected"))
    shares <- as.numeric(fit$profile_probabilities)
    tables <- lapply(fit$response_probabilities, unname)
    hand <- lc_expected_errors(shares, tables, nrow(class_fits[[name]]$data))
    expect_reference(table$estimate, lc_table_order(shares, tables), reference = reference, covers = covers,
                     quantity = sprintf("estimates in the order of the reference, %s, 2 classes", name),
                     tolerance = 1e-12, measure = "absolute")
    expect_reference(table$standard_error, lc_table_order(hand$shares, hand$tables), reference = reference,
                     covers = covers,
                     quantity = sprintf("expected-information standard errors, %s, 2 classes", name),
                     tolerance = 1e-6, measure = relative)
  }))
})

polca_deleted <- function(data, fit) {
  formula <- stats::as.formula(sprintf("cbind(%s) ~ 1", paste(names(data), collapse = ", ")))
  start <- lapply(fit$response_probabilities, unname)
  t(vapply(seq_len(nrow(data)), \(unit) {
    refit <- poLCA::poLCA(formula, data[-unit, , drop = FALSE], nclass = length(fit$profile_probabilities),
                          probs.start = start, tol = 1e-12, maxiter = 100000, verbose = FALSE,
                          calc.se = FALSE)
    lc_table_order(refit$P, refit$probs)
  }, numeric(nrow(varying(parameter_inference(fit))))))
}

test_that("jackknife errors of latent class fits match delete-one refits by poLCA", {
  skip_without_reference("poLCA")
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  invisible(lapply(c("values", "cheating"), \(name) {
    fit <- class_fits[[name]]$fit
    table <- varying(quietly(parameter_inference(fit, method = "jackknife")))
    deleted <- polca_deleted(class_fits[[name]]$data, fit)
    expect_reference(table$standard_error, jackknife_errors(deleted), reference = "poLCA", covers = covers,
                     quantity = sprintf("delete-one jackknife standard errors, %s, 2 classes", name),
                     tolerance = 1e-4, measure = relative)
  }))
})

profile_cases <- list(
  faithful_vvv = list(data = "faithful", profiles = 2L, model = "VVV"),
  iris_vvi = list(data = "iris", profiles = 2L, model = "VVI"),
  diabetes_vvi = list(data = "diabetes", profiles = 3L, model = "VVI"),
  iris_eei = list(data = "iris", profiles = 3L, model = "EEI"),
  diabetes_vvv = list(data = "diabetes", profiles = 2L, model = "VVV"))
profile_fit <- function(case) {
  data <- error_data(case$data)
  suppressMessages(lpa(data, names(data), n_profiles = case$profiles, model = case$model, n_starts = 50,
                       seed = 1, tol = 1e-12))
}

test_that("jackknife errors of profile fits match delete-one refits by mclust", {
  skip_without_reference("mclust")
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  invisible(lapply(names(profile_cases), \(name) {
    case <- profile_cases[[name]]
    data <- as.matrix(error_data(case$data))
    fit <- profile_fit(case)
    shared <- startsWith(case$model, "E")
    full <- identical(case$model, "VVV")
    posterior <- gm_posterior(gm_theta_of_fit(fit, shared, full), data, case$profiles, shared, full)
    whole <- mclust_em(case$model)(data = data, z = posterior, control = mclust_tight())
    expect_reference(as.numeric(logLik(fit)), whole$loglik, reference = "mclust", covers = c("lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood, %s", name), tolerance = 1e-6, measure = "absolute")
    table <- varying(quietly(parameter_inference(fit, method = "jackknife")))
    deleted <- t(vapply(seq_len(nrow(data)), \(unit) {
      refit <- mclust_em(case$model)(data = data[-unit, , drop = FALSE], z = whole$z[-unit, , drop = FALSE],
                                     control = mclust_tight())
      gm_table_order_of_mclust(refit$parameters, shared, full)
    }, numeric(nrow(table))))
    expect_reference(table$standard_error, jackknife_errors(deleted), reference = "mclust", covers = covers,
                     quantity = sprintf("delete-one jackknife standard errors, %s", name),
                     tolerance = 1e-4, measure = relative)
  }))
})

# A replicate whose inference latents refuses (a classed error: an estimate
# on a boundary, a singular information) is counted and left out; the test
# bounds their share.
refusal_or <- function(expr) {
  tryCatch(expr, error = function(condition) {
    if (!inherits(condition, c("latents_singular_information", "latents_boundary",
                               "latents_unsupported_inference", "latents_irregular"))) stop(condition)
    class(condition)[[1L]]
  })
}
kept_runs <- function(runs, most) {
  refused <- vapply(runs, is.character, logical(1))
  if (any(refused)) message(sprintf("%d of %d replicates refused: %s", sum(refused), length(runs),
                                    toString(unique(unlist(runs[refused])))))
  expect_lte(sum(refused), most)
  runs[!refused]
}
recovery_reference <- function(generator) {
  sprintf("independent: Monte Carlo over data sets drawn by simulab %s", generator)
}

test_that("expected-information errors recover the sampling variation of lca() estimates", {
  skip_on_cran()
  skip_without_reference("simulab")
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  yes <- rbind(c(0.85, 0.80, 0.90, 0.75), c(0.20, 0.25, 0.15, 0.30))
  shares <- c(0.6, 0.4)
  probabilities <- array(0, c(2L, 4L, 2L))
  probabilities[, , 1L] <- yes
  probabilities[, , 2L] <- 1 - yes
  items <- sprintf("item_%d", 1:4)
  truth <- c(as.vector(yes), shares[[1L]])
  runs <- lapply(seq_len(200L), \(replicate) {
    data <- as.data.frame(simulab::simulate_lca(500L, probabilities = probabilities, proportions = shares,
                                                seed = 5000L + replicate))
    fit <- suppressMessages(lca(data, items, n_classes = 2, n_starts = 5, seed = 1))
    table <- refusal_or(parameter_inference(fit, vcov_type = "expected"))
    if (is.character(table)) return(table)
    first <- sprintf("%s:%s", items, colnames(fit$response_probabilities[[1L]])[[1L]])
    # The class with the larger first probability of item 1 is class 1 of the truth.
    rows <- table[table$term %in% first, , drop = FALSE]
    lead <- rows$outcome[rows$term == first[[1L]]][[which.max(rows$estimate[rows$term == first[[1L]]])]]
    order <- c(lead, setdiff(unique(rows$outcome), lead))
    pick <- c(vapply(first, \(term) match(paste(order, term), paste(table$outcome, table$term)), integer(2)),
              which(table$level == "profile" & table$outcome == lead))
    list(estimate = table$estimate[pick], error = table$standard_error[pick],
         covered = table$conf_low[pick] <= truth & truth <= table$conf_high[pick])
  })
  # At most 5% of the replicates may be refused.
  runs <- kept_runs(runs, 10L)
  estimates <- do.call(rbind, lapply(runs, `[[`, "estimate"))
  errors <- do.call(rbind, lapply(runs, `[[`, "error"))
  covered <- do.call(rbind, lapply(runs, `[[`, "covered"))
  labels <- c(sprintf("P(first category | class %d), item %d", rep(1:2, 4L), rep(1:4, each = 2L)), "share of class 1")
  expect_reference(colMeans(errors), apply(estimates, 2L, stats::sd), reference = recovery_reference("simulate_lca()"),
                   covers = covers, key = labels,
                   quantity = "mean expected-information error against the standard deviation of 200 estimates, n = 500",
                   tolerance = 0.20, measure = relative)
  expect_reference(colMeans(covered), rep(0.95, length(truth)), reference = recovery_reference("simulate_lca()"),
                   covers = covers, key = labels,
                   quantity = "coverage of the 95% interval over 200 data sets, n = 500",
                   tolerance = 0.05, measure = "absolute")
})

test_that("jackknife errors recover the sampling variation of lpa() estimates", {
  skip_on_cran()
  skip_without_reference("simulab")
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  means <- rbind(c(0, 0), c(3, 3))
  vars <- sprintf("indicator_%d", 1:2)
  truth <- c(as.vector(t(means)), rep(1, 4L), 0.5)
  runs <- lapply(seq_len(100L), \(replicate) {
    data <- as.data.frame(simulab::simulate_lpa(150L, means = means, sds = 1, proportions = c(0.5, 0.5),
                                                seed = 7000L + replicate))
    fit <- suppressMessages(lpa(data, vars, n_profiles = 2, model = "VVI", n_starts = 5, seed = 1, tol = 1e-12))
    table <- refusal_or(quietly(parameter_inference(fit, method = "jackknife")))
    if (is.character(table)) return(table)
    # The profile with the smaller mean of indicator 1 is profile 1 of the truth.
    lead <- rownames(fit$means)[[which.min(fit$means[, 1L])]]
    order <- c(lead, setdiff(rownames(fit$means), lead))
    pick <- c(match(paste("mean", rep(order, each = 2L), vars), paste(table$parameter, table$outcome, table$term)),
              match(paste("variance", rep(order, each = 2L), vars), paste(table$parameter, table$outcome, table$term)),
              which(table$level == "profile" & table$outcome == lead))
    list(estimate = table$estimate[pick], error = table$standard_error[pick],
         covered = table$conf_low[pick] <= truth & truth <= table$conf_high[pick])
  })
  runs <- kept_runs(runs, 5L)
  estimates <- do.call(rbind, lapply(runs, `[[`, "estimate"))
  errors <- do.call(rbind, lapply(runs, `[[`, "error"))
  covered <- do.call(rbind, lapply(runs, `[[`, "covered"))
  labels <- c(sprintf("mean, profile %d, indicator %d", rep(1:2, each = 2L), rep(1:2, 2L)),
              sprintf("variance, profile %d, indicator %d", rep(1:2, each = 2L), rep(1:2, 2L)), "share of profile 1")
  expect_reference(colMeans(errors), apply(estimates, 2L, stats::sd), reference = recovery_reference("simulate_lpa()"),
                   covers = covers, key = labels,
                   quantity = "mean jackknife error against the standard deviation of 100 estimates, n = 150",
                   tolerance = 0.25, measure = relative)
  expect_reference(colMeans(covered), rep(0.95, length(truth)), reference = recovery_reference("simulate_lpa()"),
                   covers = covers, key = labels,
                   quantity = "coverage of the 95% jackknife interval over 100 data sets, n = 150",
                   tolerance = 0.07, measure = "absolute")
})

# ---- mclust::MclustBootstrap ------------------------------------------------
# MclustBootstrap() (Scrucca et al., 2023, section 3.5) with type = "jk"
# (delete-one refits), "bs" (rows resampled) and "wlbs" (the weighted
# likelihood bootstrap of Newton and Raftery, 1994: each row weighted by a
# standard exponential draw). Each refit is mclust's me() from the posteriors
# of the fit it is given, here the maximum reached from latents' posteriors,
# with the EM tolerance of mclust_tight() placed in the object.
# Tolerances, fixed before the first run:
#   type = "jk"   1e-4 relative, as for the delete-one refits above (the same
#                 refits, summarised by summary.MclustBootstrap())
#   type = "bs", "wlbs"   Monte Carlo: latents draws 499 resamples, mclust
#                 4999, with different seeds. Four standard deviations of the
#                 relative difference of two bootstrap standard errors whose
#                 replicates have kurtosis 5 are
#                 4 * sqrt((5 - 1) / 4 * (1 / 499 + 1 / 4999)) = 0.188, the
#                 bound of test-bootstrap-inference.R. The weighted likelihood
#                 bootstrap estimates the same sampling error by another
#                 resampling rule (weights of variance 1 against multinomial
#                 counts of variance 1 - 1/n), so it is judged by the same bound.
mclust_maximum <- function(name) {
  case <- profile_cases[[name]]
  data <- as.matrix(error_data(case$data))
  fit <- profile_fit(case)
  shared <- startsWith(case$model, "E")
  full <- identical(case$model, "VVV")
  posterior <- gm_posterior(gm_theta_of_fit(fit, shared, full), data, case$profiles, shared, full)
  whole <- mclust_em(case$model)(data = data, z = posterior, control = mclust_tight())
  # Mclust() evaluates mclustBIC() in its caller's frame, so it is called
  # from mclust's namespace; its own maximum is replaced by the one above.
  object <- do.call(mclust::Mclust, list(data = data, G = case$profiles, modelNames = case$model,
                                         verbose = FALSE), envir = asNamespace("mclust"))
  object$z <- whole$z
  object$parameters <- whole$parameters
  object$loglik <- whole$loglik
  object$control <- mclust_tight()
  list(fit = fit, object = object, shared = shared, full = full)
}
# The standard errors of summary.MclustBootstrap() in the row order of
# parameter_inference().
mclust_resampled_errors <- function(maximum, type, nboot, seed) {
  set.seed(seed)
  boot <- mclust::MclustBootstrap(maximum$object, nboot = nboot, type = type, verbose = FALSE)
  errors <- summary(boot, what = "se")
  gm_table_order_of_mclust(list(pro = errors$pro, mean = errors$mean,
                                variance = list(sigma = errors$variance)), maximum$shared, maximum$full)
}

test_that("jackknife errors of profile fits are those of MclustBootstrap(type = \"jk\")", {
  skip_on_cran()
  skip_without_reference("mclust")
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  invisible(lapply(names(profile_cases), \(name) {
    maximum <- mclust_maximum(name)
    table <- varying(quietly(parameter_inference(maximum$fit, method = "jackknife")))
    expect_reference(table$estimate,
                     gm_table_order_of_mclust(maximum$object$parameters, maximum$shared, maximum$full),
                     reference = "mclust", covers = c("lpa()", "parameter_inference()"),
                     quantity = sprintf("estimates in the order of the reference, %s", name),
                     tolerance = 1e-5, measure = "scaled")
    expect_reference(table$standard_error, mclust_resampled_errors(maximum, "jk", nrow(maximum$object$data), 1L),
                     reference = "mclust", covers = covers,
                     quantity = sprintf("jackknife standard errors, MclustBootstrap(type = \"jk\"), %s", name),
                     tolerance = 1e-4, measure = relative)
  }))
})

test_that("bootstrap errors agree with MclustBootstrap(type = \"bs\" and \"wlbs\") within Monte Carlo error", {
  skip_on_cran()
  skip_without_reference("mclust")
  covers <- c("parameter_inference()", "as.data.frame.latents_bootstrap()")
  seeds <- list(faithful_vvv = c(latents = 20261221L, bs = 20261222L, wlbs = 20261223L),
                iris_vvi = c(latents = 20261224L, bs = 20261225L, wlbs = 20261226L))
  invisible(lapply(names(seeds), \(name) {
    maximum <- mclust_maximum(name)
    boot <- parameter_inference(maximum$fit, method = "bootstrap", iter = 499, n_starts = 3, max_iter = 10000,
                                tol = 1e-10, seed = seeds[[name]][["latents"]])
    table <- varying(as.data.frame(boot))
    expect_reference(table$estimate,
                     gm_table_order_of_mclust(maximum$object$parameters, maximum$shared, maximum$full),
                     reference = "mclust", covers = c("lpa()", "parameter_inference()"),
                     quantity = sprintf("estimates in the order of the reference, bootstrap table, %s", name),
                     tolerance = 1e-5, measure = "scaled")
    invisible(lapply(c("bs", "wlbs"), \(type) {
      expect_reference(table$standard_error,
                       mclust_resampled_errors(maximum, type, 4999L, seeds[[name]][[type]]),
                       reference = "mclust", covers = covers,
                       quantity = sprintf("bootstrap standard errors (B = 499) against MclustBootstrap(type = \"%s\", B = 4999), %s",
                                          type, name),
                       tolerance = 0.188, measure = relative,
                       note = paste("Seeded Monte Carlo: four standard deviations of the relative difference of two",
                                    "bootstrap standard errors (kurtosis 5), fixed before the run."))
    }))
  }))
})

# ---- Latent GOLD 6.1 --------------------------------------------------------
# fixtures/standard-error-variants-latentgold.json (kit
# equivalence/se-identification): the same models on the same data with
# `standarderrors` (observed information), `standarderrors=expected`,
# `=jackknife` and `=npbootstrap` (1000 resamples). Latent GOLD's parameters
# are logits; its Profile output gives the class sizes, response
# probabilities and means with standard errors, and its Parameters output the
# variances and covariances: the quantities of parameter_inference().
# Mplus 9.1.1 is no reference here: it refuses INFORMATION = EXPECTED with
# TYPE = MIXTURE and has no jackknife for a mixture (kit README).
# Tolerances, fixed before the first comparison. Latent GOLD prints four
# decimals, half a unit of the last is 5e-5; `scaled` is the difference over
# max(1, |reference|), so a variance of 64691.55 is held to 5e-5 of itself.
#   estimates, log likelihood                5e-5 scaled
#   observed and expected information        1e-4 scaled (a printed error of
#                                            0.0258 is known to 5e-5)
#   jackknife                                5e-4 scaled (n refits on each side,
#                                            each stopped by its own rule)
#   nonparametric bootstrap                  0.219 relative: four standard
#     deviations of the relative difference of two bootstrap errors from 499
#     (latents) and 1000 (Latent GOLD) resamples, kurtosis 5:
#     4 * sqrt((5 - 1) / 4 * (1 / 499 + 1 / 1000))
latentgold_errors <- reference_fixture("fixtures/standard-error-variants-latentgold.json")
# One row per parameter of a parameter_inference() table: what it is, the
# profile it belongs to (NA when shared) and a key within the profile.
keyed_rows <- function(table) {
  table <- varying(as.data.frame(table))
  pair <- strsplit(ifelse(is.na(table$term), "", table$term), ":", fixed = TRUE)
  diagonal <- table$parameter == "covariance" & vapply(pair, \(p) length(p) == 2L && p[[1L]] == p[[2L]], logical(1))
  kind <- ifelse(table$level == "profile", "share",
                 ifelse(table$parameter == "response", "probability",
                        ifelse(diagonal, "variance", table$parameter)))
  key <- ifelse(kind == "share", "share",
                ifelse(kind == "variance", vapply(pair, `[[`, character(1), 1L),
                       ifelse(kind == "covariance", vapply(pair, \(p) paste(sort(p), collapse = ":"), character(1)),
                              table$term)))
  data.frame(kind = kind, key = key, profile = suppressWarnings(as.integer(sub("^profile_", "", table$outcome))),
             estimate = table$estimate, error = table$standard_error, stringsAsFactors = FALSE)
}
# Latent GOLD's rows of a case in the order of `ours`, its classes matched to
# the profiles by the estimates.
latentgold_rows <- function(case, variant, ours) {
  rows <- latentgold_errors$errors[latentgold_errors$errors$case == case &
                                     latentgold_errors$errors$variant == variant, ]
  rows$key <- ifelse(rows$parameter == "share", "share",
                     ifelse(rows$parameter == "probability", paste(rows$indicator, rows$category, sep = ":"),
                            ifelse(rows$parameter == "covariance",
                                   vapply(seq_len(nrow(rows)), \(row) {
                                     paste(sort(c(rows$indicator[[row]], rows$category[[row]])), collapse = ":")
                                   }, character(1)), rows$indicator)))
  classes <- sort(unique(stats::na.omit(rows$class)))
  orders <- gm_orders(length(classes))
  pick <- function(order) {
    # order[class] is the profile of Latent GOLD's class.
    match(paste(ours$kind, ours$key, ours$profile),
          paste(rows$parameter, rows$key, ifelse(is.na(rows$class), NA, order[rows$class])))
  }
  distance <- vapply(orders, \(order) {
    at <- pick(order)
    if (anyNA(at)) return(Inf)
    sum(((ours$estimate - rows$estimate[at]) / (abs(ours$estimate) + abs(rows$estimate[at]) + 1e-8))^2)
  }, numeric(1))
  stopifnot("every row of the table has its row in the listing" = is.finite(min(distance)))
  rows[pick(orders[[which.min(distance)]]), ]
}
# Every ordering of 1..k.
gm_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), \(first) lapply(gm_orders(k - 1L), \(rest) c(first, setdiff(seq_len(k), first)[rest]))))
}
latentgold_fit_row <- function(case, variant) {
  latentgold_errors$fit[latentgold_errors$fit$case == case & latentgold_errors$fit$variant == variant, ]
}
# The fit of a case, kept for the blocks that follow.
fit_of_case <- local({
  kept <- list()
  function(case) {
    if (case %in% names(class_fits)) return(class_fits[[case]]$fit)
    if (is.null(kept[[case]])) kept[[case]] <<- profile_fit(profile_cases[[case]])
    kept[[case]]
  }
})
compare_with_latentgold <- function(case, variant, table, tolerance, measure, note = NULL, known = NULL) {
  covers <- c("parameter_inference()", "parameter_inference.multilpa()")
  ours <- keyed_rows(table)
  theirs <- latentgold_rows(case, variant, ours)
  labels <- paste(ours$kind, ours$key, ifelse(is.na(ours$profile), "shared", paste("class", theirs$class)))
  fit <- fit_of_case(case)
  expect_reference(as.numeric(logLik(fit)), latentgold_fit_row(case, variant)$log_likelihood,
                   reference = latentgold_errors, covers = c("lca()", "lpa()", "logLik.multilpa()"),
                   quantity = sprintf("log likelihood, %s (%s listing)", case, variant), tolerance = 5e-5,
                   measure = "scaled")
  expect_reference(ours$estimate, theirs$estimate, reference = latentgold_errors,
                   covers = c("lca()", "lpa()", "parameter_inference()"), key = labels,
                   quantity = sprintf("estimates, %s (%s listing)", case, variant), tolerance = 5e-5,
                   measure = "scaled")
  quantity <- sprintf("standard errors, %s, %s", variant, case)
  if (is.null(known)) {
    expect_reference(ours$error, theirs$se, reference = latentgold_errors, covers = covers, key = labels,
                     quantity = quantity, tolerance = tolerance, measure = measure, note = note)
  } else {
    expect_known_difference(ours$error, theirs$se, reference = latentgold_errors, covers = covers, key = labels,
                            quantity = quantity, tolerance = tolerance, measure = measure, note = note,
                            reason = known$reason, agrees_with = known$agrees_with)
  }
}

test_that("observed-information errors match Latent GOLD's standard errors", {
  cases <- c("values", "gss82", "cheating", "faithful_vvv", "iris_vvi", "diabetes_vvi", "iris_eei")
  invisible(lapply(cases, \(case) {
    compare_with_latentgold(case, "standard", parameter_inference(fit_of_case(case)), 1e-4, "scaled")
  }))
})

test_that("expected-information errors match Latent GOLD's standarderrors=expected", {
  invisible(lapply(c("values", "gss82", "cheating"), \(case) {
    compare_with_latentgold(case, "expected", parameter_inference(fit_of_case(case), vcov_type = "expected"),
                            1e-4, "scaled")
  }))
})

# The first run of this block found 9 of the 19 jackknife errors of iris_eei
# outside the bound (the largest: 0.2620 against Latent GOLD's 0.2651); the
# other five models agree. The bound was kept and the difference declared.
iris_eei_jackknife_difference <- list(
  reason = paste("Latent GOLD's jackknife errors of this model (three classes with shared variances, two of them",
                 "overlapping) differ by up to 1.2% from those of delete-one refits run to convergence, which",
                 "latents' reproduce. Its listing does not say how far each delete-one estimate is iterated."),
  agrees_with = paste("mclust: delete-one refits by me() and MclustBootstrap(type = \"jk\") on the same model, at",
                      "1e-4 relative (the mclust blocks of this file)"))

test_that("jackknife errors match Latent GOLD's standarderrors=jackknife", {
  skip_on_cran()
  cases <- c("values", "cheating", "faithful_vvv", "iris_vvi", "diabetes_vvi", "iris_eei")
  invisible(lapply(cases, \(case) {
    compare_with_latentgold(case, "jackknife", quietly(parameter_inference(fit_of_case(case), method = "jackknife")),
                            5e-4, "scaled", known = if (identical(case, "iris_eei")) iris_eei_jackknife_difference)
  }))
})

# The two classes of gss82 are weakly separated (shares 0.81 and 0.19), and
# the two programs refit a resample differently. The first run of this block
# found 8 of the 22 errors of gss82 outside the bound (the largest: 0.097
# against 0.046 for a response probability of the smaller class); the bound
# was kept and the difference declared.
gss82_bootstrap_difference <- list(
  reason = paste("Latent GOLD refits every resample from the estimates of the sample, so each replicate is the",
                 "maximum nearest them; latents refits from random starts (3 here) and keeps the best. On this",
                 "weakly separated model a refit from random starts ends at another maximum in some resamples: a",
                 "better one in a few, and with only 3 starts also an inferior one (a response probability of the",
                 "smaller class at 0). Both widen the spread of the replicates, most for the smaller class."),
  agrees_with = paste("poLCA on 299 resamples (kit equivalence/se-identification, probe-bootstrap-gss82.R): refits",
                      "from the sample's estimates reproduce Latent GOLD (0.0435 against 0.0457 for cooperat:1 of",
                      "the smaller class) and the best of 5 random starts gives 0.0649; latents with its default",
                      "10 starts gives 0.0609 on 199 resamples (probe-bootstrap-gss82-starts.R)"))

test_that("bootstrap errors agree with Latent GOLD's standarderrors=npbootstrap within Monte Carlo error", {
  skip_on_cran()
  seeds <- c(values = 20261227L, gss82 = 20261228L, faithful_vvv = 20261229L, iris_vvi = 20261230L)
  invisible(lapply(names(seeds), \(case) {
    boot <- parameter_inference(fit_of_case(case), method = "bootstrap", iter = 499, n_starts = 3, max_iter = 10000,
                                tol = 1e-10, seed = seeds[[case]])
    compare_with_latentgold(case, "npbootstrap", boot, 0.219, "relative",
                            note = paste("Seeded Monte Carlo: four standard deviations of the relative difference of",
                                         "two bootstrap standard errors (499 and 1000 resamples, kurtosis 5),",
                                         "fixed before the run."),
                            known = if (identical(case, "gss82")) gss82_bootstrap_difference)
  }))
})
