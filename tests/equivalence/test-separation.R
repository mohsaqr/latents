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
# The overlaps and the categorical effect sizes (the rows after the
# differences and distances) have their own references, data and tolerances,
# stated at the head of the second half of this file.
# Tolerances, fixed before the first comparison:
#   estimates against the independent code          1e-10 absolute (a closed form)
#   errors and limits against the independent code  1e-4 relative (a numerical Hessian)
#   estimates against mclust                        1e-5 relative (two EMs)
#   recovery   mean error within 20% of the Monte Carlo standard deviation;
#     coverage of the 95% interval within 0.05 (200 replicates)

separation_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "se-identification", paste0(name, ".csv"))))
}
# The differences and distances come first in the table; the overlaps and the
# categorical effect sizes follow them (the second half of this file).
first_rows <- function(table) {
  first <- table$measure %in% c("smd", "mahalanobis")
  stopifnot("the differences and distances are the first rows" = identical(which(first), seq_len(sum(first))))
  table[first, ]
}
added_rows <- function(table) table[!table$measure %in% c("smd", "mahalanobis"), ]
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
  whole <- get_results(fit, "separation", vcov_type = "observed")
  list(case = case, data = as.matrix(data), fit = fit, shared = startsWith(case$model, "E"),
       full = identical(case$model, "VVV"),
       table = first_rows(whole), added = added_rows(whole))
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
    table <- first_rows(get_results(fit, "separation"))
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
      table <- first_rows(get_results(entry$fit, "separation", vcov_type = type))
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

# ==== overlap and categorical effect sizes =====================================
# The rows of get_results(fit, "separation") after the differences and
# distances. Per pair of profiles: the overlapping coefficient of the two
# normal densities of each continuous indicator ("overlap"), the
# Bhattacharyya coefficient of the two multivariate normal densities
# ("bhattacharyya"); per categorical indicator the log odds ratio, the odds
# ratio and the risk difference of its second category (two categories) or
# the total variation distance of the two response distributions (more).
# References:
#   independent   the likelihood of the model coded in
#                 helper-inference-references.R in natural parameters (the
#                 Gaussian mixture of the first half; a mixture with normal
#                 and categorical indicators, mx_*), its observed information
#                 by numDeriv::hessian(), the effect sizes written there from
#                 their definitions (the overlap by the crossings of the two
#                 densities from polyroot()) and their errors by
#                 numDeriv::jacobian()
#   effectsize    p_overlap() (Ben-Shachar, Ludecke and Makowski, 2020): the
#                 overlap of two normal samples of equal variance, on samples
#                 with the profiles' moments (the model with shared
#                 variances); oddsratio() and arr() on the two-way table of
#                 two classes by the two categories
#   overlapping   overlap() (Pastore and Calcagni, 2019): the overlapping
#                 area of the kernel density estimates of two samples, on
#                 200,000 draws from each fitted density
#   fpc           bhattacharyya.dist() (Hennig): the distance whose
#                 exponential is the coefficient
#   Mplus 9.1.1   fixtures/separation-effects-mplus.json: every effect size
#                 as a NEW parameter of MODEL CONSTRAINT, with the
#                 delta-method error from the observed information
#   Latent GOLD 6.1   fixtures/separation-effects-latentgold.json: the effect
#                 of the class on a dichotomous indicator (dummy coding), the
#                 log odds ratio, with its standard error
#   bootstrap     nonparametric resamples refitted from the sample's
#                 estimates: by mclust::MclustBootstrap() (profiles) and by
#                 the EM of helper-inference-references.R (mixed indicators)
#   recovery      data drawn from known classes: coverage of the intervals,
#                 bias, and the mean error against the standard deviation of
#                 the estimates
# Both stored references come from the kit equivalence/separation-effects.
# Data: data/se-identification/ (faithful, iris, diabetes, values, cheating,
# gss82) and data/bivariate-residuals/ (pima, mixsim).
# Tolerances, fixed before the first comparison:
#   estimates against the independent code          1e-10 absolute (closed forms)
#   errors and limits against the independent code  1e-4 relative (a numerical Hessian)
#     Changed after the first run (20261222-110846), the tolerance kept: a
#     limit is compared as its signed half-width on the scale the interval
#     is formed on (logit, log or the measure itself). Compared as limits,
#     3 of 240 were outside 1e-4 relative, all of `accuracy` in gss82 (log
#     odds ratio 4.05, error 2.13, lower limit -0.137): the errors agreed
#     within 3.8e-5, which is 1.2e-3 of a limit that close to zero and
#     1.6e-4 of the limits of the odds ratio (0.87 and 3751).
#   overlap against effectsize::p_overlap()         1e-8 relative
#   odds ratios, risk differences against effectsize   1e-10 relative
#   overlap against overlapping::overlap()          0.01 absolute (a kernel
#     estimate from 200,000 draws on 1024 bins)
#   Bhattacharyya coefficient against fpc           1e-10 relative
#   Mplus NEW parameters and their errors           5e-4 scaled (three printed decimals)
#   log likelihood against Mplus, Latent GOLD       5e-4, 5e-5 scaled
#   log odds ratios and errors against Latent GOLD  1e-4 scaled (four printed decimals)
#   bootstrap   the delta-method error within 25% of the bootstrap standard
#     deviation; each limit within 0.75 bootstrap standard deviations of the
#     percentile limit (the bounds of the first half)
#   recovery    bias within 5% of the generating value; mean error within
#     20% of the Monte Carlo standard deviation; coverage of the 95%
#     interval within 0.05 (the bounds of the first half; 300 replicates)

effect_cases <- utils::read.csv(reference_data("data/separation-effects/cases.csv"), stringsAsFactors = FALSE)
effect_data <- function(name) {
  path <- file.path("data", c("se-identification", "bivariate-residuals"), paste0(name, ".csv"))
  utils::read.csv(reference_data(path[file.exists(path)][[1L]]))
}
# The models with a categorical indicator (the others are the profile models
# of the first half).
effect_fits <- stats::setNames(lapply(which(!effect_cases$case %in% names(separation_fits)), \(row) {
  case <- effect_cases[row, ]
  data <- effect_data(case$data)
  continuous <- strsplit(case$continuous, " ")[[1L]]
  categorical <- setdiff(names(data), continuous)
  fit <- suppressMessages(suppressWarnings(
    if (!length(continuous)) lca(data, names(data), n_classes = case$classes, n_starts = 50, seed = 1, tol = 1e-12)
    else lpa(data, names(data), n_profiles = case$classes, model = if (case$shared) "EEI" else "VVI",
             categorical = categorical, n_starts = 50, seed = 1, tol = 1e-12)))
  spec <- list(classes = case$classes, continuous = continuous, shared = case$shared,
               categories = vapply(fit$response_probabilities[categorical], ncol, integer(1)))
  list(case = case, data = data, continuous = continuous, categorical = categorical, fit = fit, spec = spec,
       added = added_rows(get_results(fit, "separation", vcov_type = "observed")))
}), effect_cases$case[!effect_cases$case %in% names(separation_fits)])
effect_label <- function(table) {
  paste(table$from, table$to, ifelse(is.na(table$indicator), "all", table$indicator), table$measure)
}
# The two ends of an interval as signed half-widths on the scale it is
# formed on: the logit of an overlap, a Bhattacharyya coefficient or a total
# variation distance, the log of an odds ratio, the measure itself otherwise.
# On that scale the half-width is the critical value times the error, so
# its relative difference is that of the error; a limit itself can lie near
# zero, where a relative difference of 1e-4 of the error is far more of the limit.
effect_half_widths <- function(table, estimate, low, high) {
  logit <- table$measure %in% c("overlap", "bhattacharyya", "total_variation")
  log_scale <- table$measure == "odds_ratio"
  link <- function(value) {
    ifelse(logit, stats::qlogis(ifelse(logit, value, 0.5)),
           ifelse(log_scale, log(ifelse(log_scale, value, 1)), value))
  }
  list(low = link(low) - link(estimate), high = link(high) - link(estimate))
}
expect_effects <- function(table, estimate, error, reference, name, level = 0.95) {
  key <- effect_label(table)
  z <- stats::qnorm((1 + level) / 2)
  logit <- table$measure %in% c("overlap", "bhattacharyya", "total_variation")
  # The error on the scale of the interval, by the delta method.
  scaled <- error / ifelse(logit, estimate * (1 - estimate), ifelse(table$measure == "odds_ratio", estimate, 1))
  ours <- effect_half_widths(table, table$estimate, table$conf_low, table$conf_high)
  expect_reference(table$estimate, estimate, reference = reference, covers = covers, key = key,
                   quantity = sprintf("overlap and categorical effect sizes, %s", name),
                   tolerance = 1e-10, measure = "absolute")
  expect_reference(table$standard_error, error, reference = reference, covers = covers, key = key,
                   quantity = sprintf("delta-method standard errors of the overlap and categorical effect sizes (observed information), %s", name),
                   tolerance = 1e-4, measure = "relative")
  expect_reference(ours$low, -z * scaled, reference = reference, covers = covers, key = key,
                   quantity = sprintf("lower 95%% limits of the overlap and categorical effect sizes, as half-widths on the scale of the interval, %s", name),
                   tolerance = 1e-4, measure = "relative")
  expect_reference(ours$high, z * scaled, reference = reference, covers = covers, key = key,
                   quantity = sprintf("upper 95%% limits of the overlap and categorical effect sizes, as half-widths on the scale of the interval, %s", name),
                   tolerance = 1e-4, measure = "relative")
}

test_that("overlaps and Bhattacharyya coefficients, with errors and intervals, match the independent likelihood", {
  skip_without_reference("numDeriv")
  reference <- "independent: Gaussian mixture likelihood in natural parameters, numDeriv Hessian and Jacobian"
  invisible(lapply(names(separation_fits), \(name) {
    entry <- separation_fits[[name]]
    profiles <- entry$case$profiles
    dimension <- ncol(entry$data)
    theta <- gm_theta_of_fit(entry$fit, entry$shared, entry$full)
    hessian <- numDeriv::hessian(gm_log_likelihood, theta, method.args = list(d = 0.005),
                                 data = entry$data, profiles = profiles,
                                 shared = entry$shared, full = entry$full)
    jacobian <- numDeriv::jacobian(gm_overlap, theta, profiles = profiles, dimension = dimension,
                                   shared = entry$shared, full = entry$full)
    expect_identical(entry$added$measure,
                     rep(c(rep("overlap", dimension), "bhattacharyya"), times = choose(profiles, 2L)))
    expect_effects(entry$added, gm_overlap(theta, profiles, dimension, entry$shared, entry$full),
                   sqrt(diag(jacobian %*% solve(-hessian) %*% t(jacobian))), reference, name)
  }))
})

test_that("overlaps and categorical effect sizes of class and mixed models match the independent likelihood", {
  skip_without_reference("numDeriv")
  reference <- "independent: likelihood of normal and categorical indicators in natural parameters, numDeriv Hessian and Jacobian"
  invisible(lapply(names(effect_fits), \(name) {
    entry <- effect_fits[[name]]
    theta <- mx_theta_of_fit(entry$fit, entry$spec)
    expect_reference(mx_log_likelihood(theta, entry$spec, entry$data), as.numeric(logLik(entry$fit)),
                     reference = reference, covers = c("lca()", "lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood at the estimates, %s", name), tolerance = 1e-8,
                     measure = "absolute")
    hessian <- numDeriv::hessian(mx_log_likelihood, theta, method.args = list(d = 0.005),
                                 spec = entry$spec, data = entry$data)
    jacobian <- numDeriv::jacobian(mx_effects, theta, spec = entry$spec)
    expect_effects(entry$added, mx_effects(theta, entry$spec),
                   sqrt(diag(jacobian %*% solve(-hessian) %*% t(jacobian))), reference, name)
  }))
})

# ---- effectsize, overlapping, fpc ---------------------------------------------
# The moments of every pair of profiles of every model with a continuous
# indicator: the means and covariance matrices of the two.
pair_moments <- function(entry) {
  profiles <- entry$fit$n_profiles
  continuous <- entry$continuous %||% colnames(entry$data)
  sigma <- function(profile) {
    if (identical(entry$fit$covariance_model, "full")) {
      matrix(entry$fit$covariances[continuous, continuous, profile], length(continuous))
    } else diag(entry$fit$variances[profile, continuous], length(continuous))
  }
  pairs <- utils::combn(profiles, 2L)
  lapply(seq_len(ncol(pairs)), \(pair) {
    list(mean_from = unname(entry$fit$means[pairs[1L, pair], continuous]), sigma_from = sigma(pairs[1L, pair]),
         mean_to = unname(entry$fit$means[pairs[2L, pair], continuous]), sigma_to = sigma(pairs[2L, pair]))
  })
}
continuous_entries <- c(separation_fits, Filter(\(entry) length(entry$continuous) > 0L, effect_fits))

test_that("with shared variances the overlap is effectsize's p_overlap() of samples with the profiles' moments", {
  skip_without_reference(c("effectsize", "MASS"))
  shared <- Filter(\(entry) isTRUE(entry$shared) || isTRUE(entry$case$shared), continuous_entries)
  expect_gte(length(shared), 2L)
  invisible(lapply(names(shared), \(name) {
    entry <- shared[[name]]
    reference <- withr::with_seed(20261222, unlist(lapply(pair_moments(entry), \(pair) {
      from <- MASS::mvrnorm(60L, pair$mean_from, pair$sigma_from, empirical = TRUE)
      to <- MASS::mvrnorm(60L, pair$mean_to, pair$sigma_to, empirical = TRUE)
      vapply(seq_along(pair$mean_from), \(j) {
        effectsize::p_overlap(to[, j], from[, j], parametric = TRUE, ci = NULL)$Overlap
      }, numeric(1))
    })))
    rows <- entry$added[entry$added$measure == "overlap", ]
    expect_reference(rows$estimate, reference, reference = "effectsize", covers = covers, key = effect_label(rows),
                     quantity = sprintf("overlapping coefficient of each indicator, shared variances, %s", name),
                     tolerance = 1e-8, measure = "relative")
  }))
})

test_that("the overlap is overlapping's kernel estimate from draws of the two fitted densities", {
  skip_on_cran()
  skip_without_reference("overlapping")
  invisible(lapply(names(continuous_entries), \(name) {
    entry <- continuous_entries[[name]]
    reference <- withr::with_seed(20261222, unlist(lapply(pair_moments(entry), \(pair) {
      vapply(seq_along(pair$mean_from), \(j) {
        draws <- list(from = stats::rnorm(200000L, pair$mean_from[[j]], sqrt(pair$sigma_from[j, j])),
                      to = stats::rnorm(200000L, pair$mean_to[[j]], sqrt(pair$sigma_to[j, j])))
        unname(overlapping::overlap(draws, nbins = 1024L, type = "1")$OV)
      }, numeric(1))
    })))
    rows <- entry$added[entry$added$measure == "overlap", ]
    expect_reference(rows$estimate, reference, reference = "overlapping", covers = covers, key = effect_label(rows),
                     quantity = sprintf("overlapping coefficient of each indicator, %s", name),
                     tolerance = 0.01, measure = "absolute")
  }))
})

test_that("the Bhattacharyya coefficient is the exponential of fpc's Bhattacharyya distance", {
  skip_without_reference("fpc")
  invisible(lapply(names(continuous_entries), \(name) {
    entry <- continuous_entries[[name]]
    reference <- vapply(pair_moments(entry), \(pair) {
      exp(-fpc::bhattacharyya.dist(pair$mean_from, pair$mean_to, pair$sigma_from, pair$sigma_to))
    }, numeric(1))
    rows <- entry$added[entry$added$measure == "bhattacharyya", ]
    expect_reference(rows$estimate, reference, reference = "fpc", covers = covers, key = effect_label(rows),
                     quantity = sprintf("Bhattacharyya coefficient of each pair of profiles, %s", name),
                     tolerance = 1e-10, measure = "relative")
  }))
})

test_that("odds ratios and risk differences are effectsize's of the table of two classes by the categories", {
  skip_without_reference("effectsize")
  invisible(lapply(names(effect_fits), \(name) {
    entry <- effect_fits[[name]]
    binary <- names(entry$spec$categories)[entry$spec$categories == 2L]
    pairs <- utils::combn(entry$spec$classes, 2L)
    reference <- do.call(rbind, lapply(seq_len(ncol(pairs)), \(pair) do.call(rbind, lapply(binary, \(item) {
      # A million units in each class: rows the second class and the first,
      # columns the second category and the first.
      table <- as.table(1e6 * entry$fit$response_probabilities[[item]][pairs[2:1, pair], 2:1])
      dimnames(table) <- list(class = c("to", "from"), category = c("second", "first"))
      # arr() takes the groups in the columns: the share of its first row in
      # the first column less that in the second.
      data.frame(label = paste(pairs[1L, pair], pairs[2L, pair], item,
                               c("log_odds_ratio", "odds_ratio", "risk_difference")),
                 value = c(effectsize::oddsratio(table, log = TRUE, ci = NULL)[[1L]],
                           effectsize::oddsratio(table, ci = NULL)[[1L]],
                           effectsize::arr(t(table), ci = NULL)[[1L]]))
    }))))
    rows <- entry$added[match(reference$label, effect_label(entry$added)), ]
    stopifnot("every dichotomous indicator has its three rows" = !anyNA(rows$estimate))
    expect_reference(rows$estimate, reference$value, reference = "effectsize", covers = covers, key = reference$label,
                     quantity = sprintf("log odds ratio, odds ratio and risk difference of each dichotomous indicator, %s",
                                        name),
                     tolerance = 1e-10, measure = "relative")
  }))
})

# ---- Mplus 9.1.1 and Latent GOLD 6.1 ---------------------------------------------
effects_mplus <- reference_fixture("fixtures/separation-effects-mplus.json")
effects_latentgold <- reference_fixture("fixtures/separation-effects-latentgold.json")
all_entries <- c(separation_fits[intersect(names(separation_fits), effects_mplus$fit$case)], effect_fits)

# The profile of each of the other program's classes, from the classes' own
# parameters: the nearest means of the continuous indicators in units of
# their standard deviations or, without one, the nearest probabilities of
# the last category of each categorical indicator. `theirs` has a row per class.
profile_of_class <- function(entry, theirs) {
  continuous <- entry$continuous %||% colnames(entry$data)
  ours <- if (length(continuous)) {
    scale <- apply(as.matrix(as.data.frame(entry$data)[continuous]), 2L, stats::sd)
    t(t(entry$fit$means[, continuous, drop = FALSE]) / scale)
  } else vapply(entry$fit$response_probabilities, \(block) block[, ncol(block)], numeric(nrow(theirs)))
  if (length(continuous)) theirs <- t(t(theirs) / scale)
  matched <- vapply(seq_len(nrow(theirs)), \(class) which.min(colSums((t(ours) - theirs[class, ])^2)), integer(1))
  stopifnot("every class is one profile" = !anyDuplicated(matched))
  matched
}

test_that("overlaps, categorical effect sizes and their errors match Mplus's NEW parameters", {
  expect_identical(length(all_entries), 10L)
  compared <- vapply(names(all_entries), \(name) {
    entry <- all_entries[[name]]
    continuous <- entry$continuous %||% colnames(entry$data)
    categorical <- entry$categorical %||% character()
    fit_row <- effects_mplus$fit[effects_mplus$fit$case == name, ]
    expect_reference(as.numeric(logLik(entry$fit)), fit_row$log_likelihood, reference = effects_mplus,
                     authority = NULL, covers = c("lca()", "lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood, %s", name), tolerance = 5e-4, measure = "scaled")
    own <- effects_mplus$classes[effects_mplus$classes$case == name, ]
    classes <- sort(unique(own$class))
    theirs <- if (length(continuous)) {
      t(vapply(classes, \(class) own$estimate[own$class == class & own$block == "Means"], numeric(length(continuous))))
    } else {
      # The probability of the last category from its threshold.
      t(vapply(classes, \(class) {
        rows <- own[own$class == class & own$block == "Thresholds", ]
        last <- !duplicated(sub("\\$.*$", "", rows$name), fromLast = TRUE)
        1 / (1 + exp(rows$estimate[last]))
      }, numeric(length(categorical))))
    }
    profile <- profile_of_class(entry, matrix(theirs, nrow = length(classes)))
    stored <- effects_mplus$effects[effects_mplus$effects$case == name, ]
    parsed <- regmatches(stored$name, regexec("^([A-Z]+)([0-9])([0-9])(?:_([0-9]+))?$", stored$name, perl = TRUE))
    table <- entry$added
    ours <- do.call(rbind, lapply(seq_along(parsed), \(row) {
      part <- parsed[[row]]
      measure <- c(O = "overlap", BC = "bhattacharyya", L = "log_odds_ratio", R = "odds_ratio",
                   P = "risk_difference", T = "total_variation")[[part[[2L]]]]
      profiles <- profile[as.integer(part[3:4])]
      # Mplus's effect size is of its second class against its first.
      forward <- profiles[[1L]] < profiles[[2L]]
      indicator <- if (measure == "bhattacharyya") NA_character_ else
        if (measure == "overlap") continuous[[as.integer(part[[5L]])]] else categorical[[as.integer(part[[5L]])]]
      at <- which(table$from == min(profiles) & table$to == max(profiles) & table$measure == measure &
                    table$indicator %in% indicator)
      stopifnot("one row of the table per NEW parameter" = length(at) == 1L)
      # The odds ratio is stated in both directions: the one of the table's
      # is kept, the other left out.
      if (measure == "odds_ratio" && !forward) return(NULL)
      sign <- if (forward || !measure %in% c("log_odds_ratio", "risk_difference")) 1 else -1
      data.frame(name = stored$name[[row]], estimate = sign * table$estimate[[at]],
                 se = table$standard_error[[at]], theirs = stored$estimate[[row]], their_se = stored$se[[row]])
    }))
    expect_reference(ours$estimate, ours$theirs, reference = effects_mplus, authority = NULL, covers = covers,
                     key = ours$name, quantity = sprintf("overlap and categorical effect sizes, %s", name),
                     tolerance = 5e-4, measure = "scaled")
    expect_reference(ours$se, ours$their_se, reference = effects_mplus, authority = NULL, covers = covers,
                     key = ours$name,
                     quantity = sprintf("delta-method standard errors of the overlap and categorical effect sizes, %s",
                                        name),
                     tolerance = 5e-4, measure = "scaled")
    expect_identical(nrow(ours), nrow(table))
    nrow(ours)
  }, integer(1))
  expect_gte(sum(compared), 80L)
})

test_that("log odds ratios and their errors match Latent GOLD's effects of the class", {
  expect_setequal(effects_latentgold$fit$case, names(effect_fits))
  compared <- vapply(names(effect_fits), \(name) {
    entry <- effect_fits[[name]]
    fit_row <- effects_latentgold$fit[effects_latentgold$fit$case == name, ]
    expect_reference(as.numeric(logLik(entry$fit)), fit_row$log_likelihood, reference = effects_latentgold,
                     covers = c("lca()", "lpa()", "logLik.multilpa()"),
                     quantity = sprintf("log likelihood, %s", name), tolerance = 5e-5, measure = "scaled")
    printed <- effects_latentgold$profile[effects_latentgold$profile$case == name, ]
    classes <- sort(unique(printed$class))
    theirs <- if (length(entry$continuous)) {
      t(vapply(classes, \(class) {
        rows <- printed[printed$class == class & printed$parameter == "mean", ]
        rows$estimate[match(entry$continuous, rows$indicator)]
      }, numeric(length(entry$continuous))))
    } else {
      t(vapply(classes, \(class) {
        rows <- printed[printed$class == class & printed$parameter == "probability", ]
        vapply(entry$categorical, \(item) {
          own <- rows[rows$indicator == item, ]
          own$estimate[[which.max(as.integer(own$category))]]
        }, numeric(1))
      }, numeric(length(entry$categorical))))
    }
    profile <- profile_of_class(entry, matrix(theirs, nrow = length(classes)))
    binary <- names(entry$spec$categories)[entry$spec$categories == 2L]
    stored <- effects_latentgold$effects[effects_latentgold$effects$case == name &
                                           effects_latentgold$effects$indicator %in% binary, ]
    table <- entry$added
    # The effect of Class(k) is class k against class 1.
    profiles <- cbind(profile[[1L]], profile[stored$class])
    at <- match(paste(pmin(profiles[, 1L], profiles[, 2L]), pmax(profiles[, 1L], profiles[, 2L]), stored$indicator,
                      "log_odds_ratio"), effect_label(table))
    stopifnot("every effect of the class on a dichotomous indicator is a row of the table" = !anyNA(at))
    sign <- ifelse(profiles[, 1L] < profiles[, 2L], 1, -1)
    key <- paste(stored$indicator, "class", stored$class)
    expect_reference(sign * table$estimate[at], stored$estimate, reference = effects_latentgold, covers = covers,
                     key = key, quantity = sprintf("log odds ratio of each dichotomous indicator, %s", name),
                     tolerance = 1e-4, measure = "scaled")
    expect_reference(table$standard_error[at], stored$se, reference = effects_latentgold, covers = covers,
                     key = key,
                     quantity = sprintf("standard error of the log odds ratio (observed information), %s", name),
                     tolerance = 1e-4, measure = "scaled")
    nrow(stored)
  }, integer(1))
  expect_gte(sum(compared), 16L)
})

# ---- bootstrap intervals of the overlap and categorical effect sizes ---------------
# Nonparametric resamples, each refitted from the sample's estimates (no
# label switching), as mclust::MclustBootstrap() and Latent GOLD's
# npbootstrap do. The bounds are those of the first half of this file. Fits,
# by a rule fixed before the first run: every response probability between
# 0.05 and 0.95 and no overlap or Bhattacharyya coefficient below 0.01
# (elsewhere an effect size sits near a boundary, where its distribution is
# not normal and the delta method is not expected to agree with a
# resampled interval). The rule proved too weak for a small sample:
# diabetes (145 units, 19 parameters) meets it and four of its six
# comparisons are outside the bounds, declared known below with what was
# measured. Of the eleven models three meet the rule (kit:
# probe-rule.R): diabetes with two profiles and a full covariance (refitted
# by mclust::MclustBootstrap()) and the two of the seeded mixed sample
# (refitted by the EM of helper-inference-references.R). values, cheating,
# gss82 and pima have a response probability beyond 0.95, and faithful, iris
# and diabetes with three profiles an overlap or a coefficient below 0.01.
# faithful was meant to be compared and failed the rule in the first run
# (20261222-111338); its bootstrap is in the kit
# (equivalence/separation-effects/probe-bootstrap-faithful.R), not a
# declared comparison.
# `known` names, by "<vcov_type> <error|lower|upper>", the comparisons of a
# fit whose difference is declared known, each with its reason.
judge_bootstrap <- function(fit, replicates, reference, name, known = list()) {
  replicates <- replicates[stats::complete.cases(replicates), , drop = FALSE]
  spread <- apply(replicates, 2L, stats::sd)
  low <- apply(replicates, 2L, stats::quantile, probs = 0.025, names = FALSE)
  high <- apply(replicates, 2L, stats::quantile, probs = 0.975, names = FALSE)
  invisible(lapply(c("robust", "observed"), \(type) {
    table <- added_rows(get_results(fit, "separation", vcov_type = type))
    judge <- function(part, actual, expected, quantity, tolerance, measure) {
      reason <- known[[paste(type, part)]]
      if (is.null(reason)) {
        expect_reference(actual, expected, reference = reference, covers = covers, key = effect_label(table),
                         quantity = quantity, tolerance = tolerance, measure = measure)
      } else {
        expect_known_difference(actual, expected, reference = reference, covers = covers, key = effect_label(table),
                                quantity = quantity, tolerance = tolerance, measure = measure, reason = reason)
      }
    }
    judge("error", table$standard_error, spread,
          sprintf("delta-method standard errors (%s) of the overlap and categorical effect sizes against the bootstrap standard deviation, %s",
                  type, name), 0.25, "relative")
    judge("lower", (table$conf_low - low) / spread, rep(0, length(low)),
          sprintf("lower 95%% limit (%s) of the overlap and categorical effect sizes less the bootstrap percentile limit, in bootstrap standard deviations, %s",
                  type, name), 0.75, "absolute")
    judge("upper", (table$conf_high - high) / spread, rep(0, length(high)),
          sprintf("upper 95%% limit (%s) of the overlap and categorical effect sizes less the bootstrap percentile limit, in bootstrap standard deviations, %s",
                  type, name), 0.75, "absolute")
  }))
}

# Whether a fit is within the rule.
within_rule <- function(entry) {
  probabilities <- unlist(entry$fit$response_probabilities)
  all(probabilities > 0.05 & probabilities < 0.95) &&
    all(entry$added$estimate[entry$added$measure %in% c("overlap", "bhattacharyya")] > 0.01)
}

test_that("errors and intervals of the overlaps agree with mclust's bootstrap", {
  skip_on_cran()
  skip_without_reference("mclust")
  kept <- Filter(within_rule, separation_fits)
  expect_identical(names(kept), "diabetes_vvv")
  invisible(lapply(names(kept), \(name) {
    entry <- kept[[name]]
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
    boot <- withr::with_seed(20261222, mclust::MclustBootstrap(object, nboot = 1999L, type = "bs", verbose = FALSE))
    replicates <- t(vapply(seq_len(dim(boot$pro)[[1L]]), \(b) {
      parameters <- list(pro = boot$pro[b, ], mean = boot$mean[b, , ],
                         variance = list(sigma = boot$variance[b, , , ]))
      gm_overlap(gm_theta_of_mclust(parameters, entry$shared, entry$full), profiles, dimension,
                 entry$shared, entry$full)
    }, numeric(nrow(entry$added))))
    # Found in the run that first had this fit (20261222-113228); the bounds
    # were not changed. Both reasons are measured in the kit
    # (equivalence/separation-effects/probe-bootstrap-profiles.R and
    # probe-coverage-diabetes.R, runs 20261222-113844 and 20261222-114214).
    shifted <- paste(
      "With 145 units and 19 parameters the estimated overlap is biased downward: over 500 samples drawn from",
      "the fitted model the mean Bhattacharyya coefficient is 0.54 standard deviations below the generating",
      "one, and the mean of mclust's resampled coefficients is 0.52 below the estimate. A percentile interval",
      "is shifted by that bias a second time; the delta-method interval is centred on the estimate and covers",
      "the generating value in 0.90 to 0.94 (robust) and 0.92 to 0.97 (observed) of those samples.")
    normal <- paste(
      "The observed information takes the profiles as normal and the bootstrap does not: its standard deviation",
      "agrees with the sandwich error within 6.4%, and over samples drawn from the fitted normal model the",
      "observed-information error is within 7% of the standard deviation of the estimates.")
    judge_bootstrap(entry$fit, replicates, "mclust", name,
                    known = list("robust lower" = shifted, "robust upper" = shifted, "observed lower" = shifted,
                                 "observed error" = normal))
  }))
})

test_that("errors and intervals of the overlaps and categorical effect sizes agree with a bootstrap of refits", {
  skip_on_cran()
  kept <- Filter(within_rule, effect_fits)
  expect_identical(names(kept), c("mixsim_vvi_2", "mixsim_eei_2"))
  invisible(lapply(names(kept), \(name) {
    entry <- kept[[name]]
    theta <- mx_theta_of_fit(entry$fit, entry$spec)
    # The EM of the reference code stays at the fit's estimates on the sample.
    expect_reference(mx_effects(mx_em(theta, entry$spec, entry$data), entry$spec), entry$added$estimate,
                     reference = "independent: EM of normal and categorical indicators from the fit's estimates",
                     covers = covers, key = effect_label(entry$added),
                     quantity = sprintf("overlap and categorical effect sizes after the reference EM, %s", name),
                     tolerance = 1e-6, measure = "absolute")
    n <- nrow(entry$data)
    replicates <- withr::with_seed(20261222, t(vapply(seq_len(999L), \(b) {
      mx_effects(mx_em(theta, entry$spec, entry$data[sample.int(n, replace = TRUE), ]), entry$spec)
    }, numeric(nrow(entry$added)))))
    judge_bootstrap(entry$fit, replicates,
                    "independent: nonparametric bootstrap, 999 resamples refitted by EM from the sample's estimates",
                    name)
  }))
})

# ---- recovery ------------------------------------------------------------------
# Two classes with two normal, two dichotomous and one three-category
# indicator, 300 data sets of 800 units: simulab draws the continuous
# indicators (simulate_lpa(), which returns the class of each unit) and the
# categorical ones are drawn here given that class. The generating effect
# sizes are the definitions at the generating values.
test_that("the intervals of the overlaps and categorical effect sizes cover the values that generated the data", {
  skip_on_cran()
  skip_without_reference("simulab")
  reference <- "independent: Monte Carlo over data sets drawn by simulab simulate_lpa() and, given its classes, base R"
  means <- rbind(c(0, 0), c(1.8, -1.2))
  sds <- rbind(c(1, 1), c(1.5, 1))
  probabilities <- list(u1 = rbind(c(0.75, 0.25), c(0.3, 0.7)), u2 = rbind(c(0.7, 0.3), c(0.2, 0.8)),
                        u3 = rbind(c(0.6, 0.3, 0.1), c(0.15, 0.35, 0.5)))
  spec <- list(classes = 2L, continuous = c("indicator_1", "indicator_2"), shared = FALSE,
               categories = c(u1 = 2L, u2 = 2L, u3 = 3L))
  truth <- mx_effects(mx_pack(list(shares = c(0.45, 0.55), means = means, variances = sds^2,
                                   probabilities = probabilities), spec), spec)
  runs <- lapply(seq_len(300L), \(replicate) {
    drawn <- simulab::simulate_lpa(800L, means = means, sds = sds, proportions = c(0.45, 0.55),
                                   seed = 7000L + replicate)
    class <- match(as.data.frame(drawn)$profile, sprintf("Profile %d", 1:2))
    stopifnot("simulab returns the class of each unit" = !anyNA(class))
    data <- withr::with_seed(17000L + replicate, cbind(
      as.data.frame(drawn)[spec$continuous],
      lapply(probabilities, \(block) {
        vapply(class, \(k) sample.int(ncol(block), 1L, prob = block[k, ]), integer(1))
      })))
    fit <- suppressMessages(lpa(data, names(data), n_profiles = 2, model = "VVI",
                                categorical = names(probabilities), n_starts = 5, seed = 1))
    table <- added_rows(get_results(fit, "separation"))
    # The table is of profile 2 against profile 1; the generating order has
    # the smaller mean of the first indicator first. In the other order a
    # log odds ratio and a risk difference change sign and an odds ratio is
    # inverted, with its error and interval.
    forward <- fit$means[1L, 1L] < fit$means[2L, 1L]
    signed <- table$measure %in% c("log_odds_ratio", "risk_difference")
    ratio <- table$measure == "odds_ratio"
    turn <- function(value, other = value) {
      if (forward) return(value)
      ifelse(signed, -other, ifelse(ratio, 1 / other, value))
    }
    estimate <- turn(table$estimate)
    low <- turn(table$conf_low, table$conf_high)
    high <- turn(table$conf_high, table$conf_low)
    error <- if (forward) table$standard_error else
      ifelse(ratio, table$standard_error / table$estimate^2, table$standard_error)
    list(estimate = estimate, error = error, covered = low <= truth & truth <= high, key = effect_label(table))
  })
  estimates <- do.call(rbind, lapply(runs, `[[`, "estimate"))
  errors <- do.call(rbind, lapply(runs, `[[`, "error"))
  covered <- do.call(rbind, lapply(runs, `[[`, "covered"))
  labels <- runs[[1L]]$key
  expect_reference(colMeans(estimates), truth, reference = reference, covers = covers, key = labels,
                   quantity = "mean overlap and categorical effect size over 300 data sets against the generating value, n = 800",
                   tolerance = 0.05, measure = "relative",
                   note = "Bias bound: 5% of the generating value, fixed before the run.")
  expect_reference(colMeans(errors), apply(estimates, 2L, stats::sd), reference = reference, covers = covers,
                   key = labels,
                   quantity = "mean delta-method error of the overlap and categorical effect sizes against the standard deviation of 300 estimates, n = 800",
                   tolerance = 0.20, measure = "relative")
  expect_reference(colMeans(covered), rep(0.95, length(truth)), reference = reference, covers = covers, key = labels,
                   quantity = "coverage of the 95% interval of the overlap and categorical effect sizes over 300 data sets, n = 800",
                   tolerance = 0.05, measure = "absolute")
})
