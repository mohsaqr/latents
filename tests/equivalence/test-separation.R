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

# ---- effectsize ---------------------------------------------------------------
# effectsize::cohens_d(pooled_sd = TRUE) and effectsize::mahalanobis_d(
# pooled_cov = TRUE) (Ben-Shachar, Ludecke and Makowski, 2020) are functions
# of two samples. Two samples of 60 rows are made whose means and covariance
# matrices are exactly those of the two profiles (MASS::mvrnorm(empirical =
# TRUE)); with equal sizes the pooled variance is the mean of the two, the
# denominator of get_results(fit, "separation"). Tolerance 1e-8 relative:
# the moments of the samples are the profiles' to rounding error.
test_that("effect sizes are effectsize's Cohen's d and Mahalanobis D of samples with the profiles' moments", {
  skip_without_reference(c("effectsize", "MASS"))
  invisible(lapply(names(separation_fits), \(name) {
    entry <- separation_fits[[name]]
    profiles <- entry$case$profiles
    dimension <- ncol(entry$data)
    parts <- gm_unpack(gm_theta_of_fit(entry$fit, entry$shared, entry$full), profiles, dimension,
                       entry$shared, entry$full)
    samples <- withr::with_seed(20261221, lapply(seq_len(profiles), \(profile) {
      MASS::mvrnorm(60L, parts$means[profile, ], gm_covariance(parts, profile, dimension), empirical = TRUE)
    }))
    pairs <- utils::combn(profiles, 2L)
    reference <- unlist(lapply(seq_len(ncol(pairs)), \(pair) {
      from <- samples[[pairs[1L, pair]]]
      to <- samples[[pairs[2L, pair]]]
      c(vapply(seq_len(dimension), \(j) {
        effectsize::cohens_d(to[, j], from[, j], pooled_sd = TRUE, ci = NULL)$Cohens_d
      }, numeric(1)),
      effectsize::mahalanobis_d(as.data.frame(to), as.data.frame(from), pooled_cov = TRUE, ci = NULL)$Mahalanobis_D)
    }))
    expect_reference(entry$table$estimate, reference, reference = "effectsize", covers = covers,
                     quantity = sprintf("standardised mean differences and Mahalanobis distances, %s", name),
                     tolerance = 1e-8, measure = "relative")
  }))
})

# ---- bootstrap intervals --------------------------------------------------------
# mclust::MclustBootstrap(type = "bs") resamples the rows and refits each
# resample by me() from the posteriors of the maximum (no label switching);
# the effect sizes of every replicate give a bootstrap standard error and a
# percentile interval. Tolerances, fixed before the first run (kit
# equivalence/separation-effect-sizes, 2026-12-14, and this file's header):
#   standard error   the delta-method error within 25% of the bootstrap
#                    standard deviation (a first-order error against a
#                    resampled one, 1999 resamples)
#   limits           each delta-method limit within 0.75 bootstrap standard
#                    deviations of the percentile limit: the delta interval is
#                    symmetric (or log-symmetric), the percentile one follows
#                    the skewness of the replicates
# Fits whose profiles are well apart (faithful, iris with two profiles): a
# resample's refit stays at the same pair of profiles.
test_that("delta-method errors and intervals agree with mclust's bootstrap of the effect sizes", {
  skip_on_cran()
  skip_without_reference("mclust")
  invisible(lapply(c("faithful_vvv", "iris_vvi"), \(name) {
    entry <- separation_fits[[name]]
    profiles <- entry$case$profiles
    dimension <- ncol(entry$data)
    theta <- gm_theta_of_fit(entry$fit, entry$shared, entry$full)
    whole <- mclust_em(entry$case$model)(data = entry$data, z = gm_posterior(theta, entry$data, profiles,
                                                                           entry$shared, entry$full),
                                         control = mclust_tight())
    object <- do.call(mclust::Mclust, list(data = entry$data, G = profiles, modelNames = entry$case$model,
                                           verbose = FALSE), envir = asNamespace("mclust"))
    object$z <- whole$z
    object$parameters <- whole$parameters
    object$loglik <- whole$loglik
    object$control <- mclust::emControl(tol = c(1e-10, 1e-10))
    boot <- withr::with_seed(20261221, mclust::MclustBootstrap(object, nboot = 1999L, type = "bs",
                                                               verbose = FALSE))
    replicates <- t(vapply(seq_len(dim(boot$pro)[[1L]]), \(b) {
      # Means as indicators by profiles, the layout of an mclust fit.
      parameters <- list(pro = boot$pro[b, ], mean = boot$mean[b, , ],
                         variance = list(sigma = boot$variance[b, , , ]))
      gm_separation(gm_theta_of_mclust(parameters, entry$shared, entry$full), profiles, dimension,
                    entry$shared, entry$full)
    }, numeric(nrow(entry$table))))
    replicates <- replicates[stats::complete.cases(replicates), , drop = FALSE]
    spread <- apply(replicates, 2L, stats::sd)
    low <- apply(replicates, 2L, stats::quantile, probs = 0.025, names = FALSE)
    high <- apply(replicates, 2L, stats::quantile, probs = 0.975, names = FALSE)
    labels <- ifelse(entry$table$measure == "smd", entry$table$indicator, "mahalanobis")
    # The bootstrap does not assume normal profiles; neither does the
    # sandwich. The observed information does: on iris the petal width of
    # setosa (recorded to 0.1, 0.1 to 0.6) has a variance whose sampling
    # error the normal model overstates, and the error and lower limit of
    # that indicator's difference are outside the bounds (found in the first
    # run, 2026-12-21; the bounds were not changed).
    normal_theory <- identical(name, "iris_vvi")
    invisible(lapply(c("robust", "observed"), \(type) {
      table <- get_results(entry$fit, "separation", vcov_type = type)
      judge <- function(actual, expected, quantity, tolerance, measure, known) {
        if (known) {
          expect_known_difference(
            actual, expected, reference = "mclust", covers = covers, key = labels, quantity = quantity,
            tolerance = tolerance, measure = measure,
            reason = paste("The observed information takes the profiles as normal; the petal width of setosa",
                           "is not (ten distinct values), and the bootstrap and the sandwich do not assume it."),
            agrees_with = "vcov_type = \"robust\"")
        } else {
          expect_reference(actual, expected, reference = "mclust", covers = covers, key = labels,
                           quantity = quantity, tolerance = tolerance, measure = measure)
        }
      }
      known <- normal_theory && identical(type, "observed")
      judge(table$standard_error, spread,
            sprintf("delta-method standard errors (%s) against the bootstrap standard deviation, %s", type, name),
            0.25, "relative", known)
      # In units of the bootstrap standard deviation.
      judge((table$conf_low - low) / spread, rep(0, length(low)),
            sprintf("lower 95%% limit (%s) less the bootstrap percentile limit, in bootstrap standard deviations, %s",
                    type, name), 0.75, "absolute", known)
      judge((table$conf_high - high) / spread, rep(0, length(high)),
            sprintf("upper 95%% limit (%s) less the bootstrap percentile limit, in bootstrap standard deviations, %s",
                    type, name), 0.75, "absolute", FALSE)
    }))
  }))
})

# ---- Mplus 9.1.1 ------------------------------------------------------------
# fixtures/separation-mplus.json (kit equivalence/se-identification): the
# same profile models with labelled means and variances and the effect sizes
# written as NEW parameters of MODEL CONSTRAINT, whose standard errors Mplus
# takes by the delta method from the observed information (ESTIMATOR = ML).

# Mplus prints three decimals: half a unit of the last place.
test_that("effect sizes and their errors match Mplus's NEW parameters", {
  mplus <- reference_fixture("fixtures/separation-mplus.json")
  cases <- intersect(names(separation_fits), sub("^sep_", "", unique(mplus$parameters$case)))
  expect_gte(length(cases), 3L)
  invisible(lapply(cases, \(name) {
    entry <- separation_fits[[name]]
    rows <- mplus$parameters[mplus$parameters$case == paste0("sep_", name), ]
    fit_row <- mplus$fit[mplus$fit$case == paste0("sep_", name), ]
    expect_reference(as.numeric(logLik(entry$fit)), fit_row$log_likelihood, reference = mplus, authority = NULL,
                     covers = c("lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood, %s", name), tolerance = 5e-4, measure = "absolute")
    # Mplus's class of each latents profile: the nearest means, in units of
    # the indicators' standard deviations.
    means <- rows[rows$block == "Means" & !is.na(rows$class), ]
    dimension <- ncol(entry$data)
    mplus_means <- matrix(means$estimate, ncol = dimension, byrow = TRUE)
    scale <- apply(entry$data, 2L, stats::sd)
    profile_of_class <- vapply(seq_len(nrow(mplus_means)), \(class) {
      which.min(colSums((t(entry$fit$means) - mplus_means[class, ])^2 / scale^2))
    }, integer(1))
    stopifnot("every Mplus class is one latents profile" = !anyDuplicated(profile_of_class))
    new <- rows[is.na(rows$class) & grepl("^D", rows$name), ]
    table <- entry$table
    ours <- do.call(rbind, lapply(seq_len(nrow(new)), \(row) {
      label <- new$name[[row]]
      distance <- startsWith(label, "DM")
      classes <- as.integer(strsplit(sub("^DM?([0-9])([0-9]).*$", "\\1 \\2", label), " ")[[1L]])
      profiles <- profile_of_class[classes]
      indicator <- if (distance) NA_character_ else colnames(entry$data)[[as.integer(sub("^.*_", "", label))]]
      at <- which(table$from == min(profiles) & table$to == max(profiles) &
                    (if (distance) table$measure == "mahalanobis" else table$indicator %in% indicator))
      stopifnot("one row of the table per NEW parameter" = length(at) == 1L)
      # Mplus's difference is its second class minus its first.
      sign <- if (distance || profiles[[1L]] < profiles[[2L]]) 1 else -1
      data.frame(estimate = sign * table$estimate[[at]], se = table$standard_error[[at]])
    }))
    expect_reference(ours$estimate, new$estimate, reference = mplus, authority = NULL, covers = covers,
                     key = new$name,
                     quantity = sprintf("standardised mean differences and Mahalanobis distances, %s", name),
                     tolerance = 5e-4, measure = "absolute")
    expect_reference(ours$se, new$se, reference = mplus, authority = NULL, covers = covers, key = new$name,
                     quantity = sprintf("delta-method standard errors, %s", name),
                     tolerance = 5e-4, measure = "absolute")
  }))
})
