# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Separation effect sizes, get_results(fit, "separation") (ledger BEY-02): the
# standardised mean difference of each indicator and the Mahalanobis distance
# between each pair of profiles, with delta-method standard errors and
# intervals. References:
#   independent   the Gaussian mixture likelihood coded in
#                 helper-inference-references.R in natural parameters; its
#                 observed information by numDeriv::hessian(), the effect
#                 sizes by stats::mahalanobis() and their errors by
#                 numDeriv::jacobian() (the whole chain outside R/)
#   mclust        the effect sizes computed from the parameters of
#                 mclust::me() run to convergence on the same data
#   recovery      effect sizes of data drawn by simulab from known means and
#                 variances: coverage of the interval and the mean error
#                 against the standard deviation of the estimates
#   Mplus 9.1.1   fixtures/separation-mplus.json: the same effect sizes as
#                 NEW parameters of MODEL CONSTRAINT (kit
#                 equivalence/se-identification)
# Data (data/se-identification/): faithful, iris, mclust's diabetes.
# Tolerances, fixed before the first comparison:
#   estimates against the independent code          1e-10 absolute (a closed form)
#   errors and limits against the independent code  1e-4 relative (a numerical Hessian)
#   estimates against mclust                        1e-5 relative (two EMs)
#   recovery   mean error within 20% of the Monte Carlo standard deviation;
#     coverage of the 95% interval within 0.05 (200 replicates)

separation_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "se-identification", paste0(name, ".csv"))))
}
separation_cases <- list(
  faithful_vvv = list(data = "faithful", profiles = 2L, model = "VVV"),
  iris_vvi = list(data = "iris", profiles = 2L, model = "VVI"),
  diabetes_vvi = list(data = "diabetes", profiles = 3L, model = "VVI"),
  iris_eei = list(data = "iris", profiles = 3L, model = "EEI"),
  diabetes_vvv = list(data = "diabetes", profiles = 2L, model = "VVV"))
separation_fits <- lapply(separation_cases, \(case) {
  data <- separation_data(case$data)
  fit <- suppressMessages(lpa(data, names(data), n_profiles = case$profiles, model = case$model,
                              n_starts = 50, seed = 1, tol = 1e-12))
  list(case = case, data = as.matrix(data), fit = fit, shared = startsWith(case$model, "E"),
       full = identical(case$model, "VVV"),
       table = get_results(fit, "separation", vcov_type = "observed"))
})
covers <- c("get_results()", "get_results.multilpa()")

test_that("effect sizes, errors and intervals match the independent likelihood", {
  skip_without_reference("numDeriv")
  reference <- "independent: Gaussian mixture likelihood in natural parameters, numDeriv Hessian and Jacobian"
  invisible(lapply(names(separation_fits), \(name) {
    entry <- separation_fits[[name]]
    profiles <- entry$case$profiles
    dimension <- ncol(entry$data)
    theta <- gm_theta_of_fit(entry$fit, entry$shared, entry$full)
    expect_reference(gm_log_likelihood(theta, entry$data, profiles, entry$shared, entry$full),
                     as.numeric(logLik(entry$fit)), reference = reference, covers = c("lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood at the estimates, %s", name), tolerance = 1e-8,
                     measure = "absolute")
    # Steps of 0.5% of each parameter: numDeriv's default 10% leaves the
    # region where a covariance matrix with correlated indicators is positive definite.
    hessian <- numDeriv::hessian(gm_log_likelihood, theta, method.args = list(d = 0.005),
                                 data = entry$data, profiles = profiles,
                                 shared = entry$shared, full = entry$full)
    covariance <- solve(-hessian)
    jacobian <- numDeriv::jacobian(gm_separation, theta, profiles = profiles, dimension = dimension,
                                   shared = entry$shared, full = entry$full)
    estimate <- gm_separation(theta, profiles, dimension, entry$shared, entry$full)
    error <- sqrt(diag(jacobian %*% covariance %*% t(jacobian)))
    distance <- entry$table$measure == "mahalanobis"
    z <- stats::qnorm(0.975)
    # A distance's interval is formed on the log scale.
    low <- ifelse(distance, estimate * exp(-z * error / estimate), estimate - z * error)
    high <- ifelse(distance, estimate * exp(z * error / estimate), estimate + z * error)
    expect_reference(entry$table$estimate, estimate, reference = reference, covers = covers,
                     quantity = sprintf("standardised mean differences and Mahalanobis distances, %s", name),
                     tolerance = 1e-10, measure = "absolute")
    expect_reference(entry$table$standard_error, error, reference = reference, covers = covers,
                     quantity = sprintf("delta-method standard errors (observed information), %s", name),
                     tolerance = 1e-4, measure = "relative")
    expect_reference(entry$table$conf_low, low, reference = reference, covers = covers,
                     quantity = sprintf("lower 95%% limits, %s", name), tolerance = 1e-4, measure = "relative")
    expect_reference(entry$table$conf_high, high, reference = reference, covers = covers,
                     quantity = sprintf("upper 95%% limits, %s", name), tolerance = 1e-4, measure = "relative")
  }))
})

test_that("effect sizes match those of mclust's estimates", {
  skip_without_reference("mclust")
  invisible(lapply(names(separation_fits), \(name) {
    entry <- separation_fits[[name]]
    profiles <- entry$case$profiles
    theta <- gm_theta_of_fit(entry$fit, entry$shared, entry$full)
    posterior <- gm_posterior(theta, entry$data, profiles, entry$shared, entry$full)
    whole <- mclust_em(entry$case$model)(data = entry$data, z = posterior, control = mclust_tight())
    reference <- gm_separation(gm_theta_of_mclust(whole$parameters, entry$shared, entry$full), profiles,
                               ncol(entry$data), entry$shared, entry$full)
    expect_reference(entry$table$estimate, reference, reference = "mclust", covers = covers,
                     quantity = sprintf("standardised mean differences and Mahalanobis distances, %s", name),
                     tolerance = 1e-5, measure = "relative")
  }))
})

test_that("the intervals cover the effect sizes that generated the data", {
  skip_on_cran()
  skip_without_reference("simulab")
  reference <- "independent: Monte Carlo over data sets drawn by simulab simulate_lpa()"
  means <- rbind(c(0, 0, 0), c(2, 2.5, 1.5))
  vars <- sprintf("indicator_%d", 1:3)
  # Unit variances in both profiles: the differences are the mean differences.
  truth <- c(means[2L, ] - means[1L, ], sqrt(sum((means[2L, ] - means[1L, ])^2)))
  runs <- lapply(seq_len(200L), \(replicate) {
    data <- as.data.frame(simulab::simulate_lpa(400L, means = means, sds = 1, proportions = c(0.6, 0.4),
                                                seed = 9000L + replicate))
    fit <- suppressMessages(lpa(data, vars, n_profiles = 2, model = "VVI", n_starts = 5, seed = 1))
    table <- get_results(fit, "separation")
    # The table is `to` minus `from`; the generating order has the smaller means first.
    sign <- if (fit$means[1L, 1L] < fit$means[2L, 1L]) 1 else -1
    flip <- ifelse(table$measure == "smd", sign, 1)
    low <- pmin(flip * table$conf_low, flip * table$conf_high)
    high <- pmax(flip * table$conf_low, flip * table$conf_high)
    list(estimate = flip * table$estimate, error = table$standard_error, covered = low <= truth & truth <= high)
  })
  estimates <- do.call(rbind, lapply(runs, `[[`, "estimate"))
  errors <- do.call(rbind, lapply(runs, `[[`, "error"))
  covered <- do.call(rbind, lapply(runs, `[[`, "covered"))
  labels <- c(sprintf("standardised mean difference, indicator %d", 1:3), "Mahalanobis distance")
  expect_reference(colMeans(estimates), truth, reference = reference, covers = covers, key = labels,
                   quantity = "mean effect size over 200 data sets against the generating value, n = 400",
                   tolerance = 0.05, measure = "relative",
                   note = "Bias bound: 5% of the generating value, fixed before the run.")
  expect_reference(colMeans(errors), apply(estimates, 2L, stats::sd), reference = reference, covers = covers,
                   key = labels,
                   quantity = "mean delta-method error against the standard deviation of 200 estimates, n = 400",
                   tolerance = 0.20, measure = "relative")
  expect_reference(colMeans(covered), rep(0.95, 4L), reference = reference, covers = covers, key = labels,
                   quantity = "coverage of the 95% interval over 200 data sets, n = 400",
                   tolerance = 0.05, measure = "absolute")
})
