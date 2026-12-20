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
#   Latent GOLD 6.1, Mplus 9.1.1   fixtures/standard-error-variants-*.json
#                 (kit equivalence/se-identification)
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
