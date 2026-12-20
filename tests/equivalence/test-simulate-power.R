# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Simulation and Monte Carlo studies (milestone M4): simulate() and
# monte_carlo(). References:
#   closed form        the moments and response-pattern probabilities a
#                      population implies, base R
#   mclust             mclust::sim() draws of the same Gaussian mixture
#   Mplus Demo 9.1.1   fixtures/simulate-power-mplus.json: MONTECARLO designs
#                      A (2-profile LPA, N = 300, 500 replications), B
#                      (2-class LCA, 5 binary items, N = 500, 500 replications)
#                      and C (the A population analysed with 1 and 2 classes,
#                      200 replications); population values as starts
#   Latent GOLD 6.1    fixtures/simulate-power-latentgold.json: MCstudy of
#                      designs A and B, and power = 'H1' of the y3, y4 and y2
#                      means held equal across classes (500 replications)
# Both fixtures are written by fixtures/make-simulate-power-references.R from
# the kit equivalence/simulate-power (README there).
#
# latents draws its own data sets, so a study agrees with a reference within
# Monte Carlo error only. Every such comparison declares four standard errors
# of the difference between two independent Monte Carlo means as its
# tolerance: sd * sqrt(1 / R1 + 1 / R2) for an average, with the reference's
# standard deviation of the estimates, and sqrt(p (1 - p) (1 / R1 + 1 / R2))
# for a proportion. A large simulated sample is compared with closed forms at
# four of its own standard errors.

mplus <- reference_fixture("fixtures/simulate-power-mplus.json")
latentgold <- reference_fixture("fixtures/simulate-power-latentgold.json")
quiet <- function(expr) withCallingHandlers(expr, latents_unconverged = function(w) invokeRestart("muffleWarning"))
mc_se_mean <- function(sd, r1, r2) sd * sqrt(1 / r1 + 1 / r2)
mc_se_share <- function(p, r1, r2) sqrt(max(p * (1 - p), 1 / (r1 + r2)) * (1 / r1 + 1 / r2))

# Design A: two profiles of 40% and 60%, means (0, 0, 0, 0) and (2, 1.5,
# 0.3, 0), unit variances shared by the profiles (EEI). A model at given
# values (max_iter = 0) is latents' MODEL POPULATION; the design data only
# give the columns.
vars_a <- paste0("y", 1:4)
means_a <- rbind(c(0, 0, 0, 0), c(2, 1.5, 0.3, 0))
shares_a <- c(0.4, 0.6)
design_a <- withr::with_seed(1, data.frame(y1 = stats::rnorm(300), y2 = stats::rnorm(300),
                                            y3 = stats::rnorm(300), y4 = stats::rnorm(300)))
population_a <- lpa(design_a, vars_a, n_profiles = 2, model = "EEI", max_iter = 0,
                    start = list(means = means_a, variances = matrix(1, 2, 4),
                                 profile_probabilities = rbind(shares_a), group_probabilities = 1))

# Design B: two classes of 30% and 70%; Mplus thresholds tau (P(u = 0) =
# plogis(tau)) of (-1.5, -1.5, -1, -1, 0) and (1.5, 1, 1, 1.5, 0.5).
vars_b <- paste0("u", 1:5)
thresholds_b <- rbind(c(-1.5, -1.5, -1, -1, 0), c(1.5, 1, 1, 1.5, 0.5))
shares_b <- c(0.3, 0.7)
design_b <- withr::with_seed(2, as.data.frame(matrix(stats::rbinom(2500, 1, 0.5), 500,
                                                     dimnames = list(NULL, vars_b))))
response_b <- stats::setNames(lapply(seq_along(vars_b), \(item) {
  zero <- stats::plogis(thresholds_b[, item])
  matrix(c(zero, 1 - zero), 2, dimnames = list(NULL, c("0", "1")))
}), vars_b)
population_b <- lca(design_b, vars_b, n_classes = 2, max_iter = 0,
                    start = list(response_probabilities = response_b,
                                 profile_probabilities = rbind(shares_b), group_probabilities = 1))

test_that("simulate() draws the moments its population implies", {
  covers <- "simulate.multilpa()"
  n <- 200000
  drawn <- simulate(population_a, n = n, seed = 11)
  share <- mean(drawn$true_class == 1L)
  expect_reference(share, shares_a[[1L]], reference = "stats", covers = covers,
                   quantity = "share of profile 1 in 200000 draws, design A",
                   tolerance = 4 * sqrt(0.24 / n),
                   note = "closed form: the population's profile probability")
  class_means <- unname(t(vapply(1:2, \(k) colMeans(drawn[drawn$true_class == k, vars_a]), numeric(4))))
  expect_reference(class_means, means_a, reference = "stats", covers = covers,
                   quantity = "per-profile sample means of 200000 draws, design A",
                   tolerance = 4 / sqrt(n * min(shares_a)),
                   note = "closed form: the population means")
  marginal_mean <- colSums(shares_a * means_a)
  marginal_variance <- 1 + colSums(shares_a * means_a^2) - marginal_mean^2
  expect_reference(c(colMeans(drawn[vars_a]), vapply(drawn[vars_a], stats::var, numeric(1))),
                   c(marginal_mean, marginal_variance), reference = "stats", covers = covers,
                   quantity = "marginal means and variances of 200000 draws, design A",
                   tolerance = 4 * sqrt(2 * max(marginal_variance)^2 / n),
                   note = "closed form: the moments of the two-component normal mixture")
  # Within a profile every indicator is normal: the Kolmogorov-Smirnov
  # distance of the standardised draws from N(0, 1) is within its 0.1% critical value.
  distances <- vapply(vars_a, \(item) {
    z <- drawn[[item]] - means_a[drawn$true_class, match(item, vars_a)]
    unname(stats::ks.test(z, "pnorm")$statistic)
  }, numeric(1))
  expect_reference(distances, rep(0, 4), reference = "stats", covers = covers,
                   quantity = "Kolmogorov-Smirnov distance from N(0, 1) within profile, design A",
                   tolerance = 1.95 / sqrt(n),
                   note = "stats::ks.test(); 1.95 / sqrt(n) is the 0.1% critical distance")

  # Design B: the 32 response patterns against their closed-form probabilities.
  drawn_b <- simulate(population_b, n = n, seed = 12)
  patterns <- as.matrix(expand.grid(rep(list(0:1), 5)))
  exact <- vapply(seq_len(nrow(patterns)), \(row) {
    sum(vapply(1:2, \(k) {
      one <- 1 - stats::plogis(thresholds_b[k, ])
      shares_b[[k]] * prod(ifelse(patterns[row, ] == 1, one, 1 - one))
    }, numeric(1)))
  }, numeric(1))
  codes <- as.matrix(drawn_b[vars_b]) %*% 2^(0:4)
  observed <- tabulate(codes + 1L, 32L) / n
  expect_reference(observed, exact, reference = "stats", covers = covers,
                   quantity = "response-pattern proportions of 200000 draws, design B",
                   tolerance = 4 * sqrt(max(exact * (1 - exact)) / n),
                   note = "closed form: sum over classes of the class share times the item probabilities")
})

test_that("simulate() draws the Gaussian mixture mclust::sim() draws", {
  skip_without_reference("mclust")
  covers <- "simulate.multilpa()"
  n <- 200000
  ours <- simulate(population_a, n = n, seed = 13)
  theirs <- withr::with_seed(13, mclust::simEEI(n = n, parameters = list(
    pro = shares_a, mean = t(means_a),
    variance = list(modelName = "EEI", d = 4L, G = 2L, scale = 1, shape = rep(1, 4),
                    Sigma = diag(4), sigma = array(diag(4), c(4, 4, 2))))))
  theirs <- as.data.frame(theirs)
  ours_moments <- c(colMeans(ours[vars_a]), vapply(ours[vars_a], stats::var, numeric(1)),
                    stats::cor(ours[vars_a])[upper.tri(diag(4))])
  theirs_moments <- c(colMeans(theirs[-1L]), vapply(theirs[-1L], stats::var, numeric(1)),
                      stats::cor(theirs[-1L])[upper.tri(diag(4))])
  expect_reference(unname(ours_moments), unname(theirs_moments), reference = "mclust", covers = covers,
                   quantity = "means, variances and correlations of 200000 draws, design A",
                   tolerance = 4 * sqrt(2) * sqrt(2 * 1.96^2 / n),
                   note = "two independent samples; the tolerance is four standard errors of their difference")
  expect_reference(mean(ours$true_class == 1L), mean(theirs$group == 1L), reference = "mclust",
                   covers = covers, quantity = "share of component 1 in 200000 draws",
                   tolerance = 4 * sqrt(2 * 0.24 / n))
})

test_that("a model refitted to a large simulated sample recovers its population", {
  covers <- "simulate.multilpa()"
  drawn <- simulate(population_a, n = 20000, seed = 14)
  refit <- lpa(drawn, vars_a, n_profiles = 2, model = "EEI", n_starts = 5, seed = 1)
  ordering <- order(refit$means[, "y1"])
  expect_reference(unname(refit$means[ordering, ]), means_a, reference = "stats", covers = covers,
                   quantity = "means refitted to 20000 draws, design A",
                   tolerance = 4 / sqrt(20000 * min(shares_a)),
                   note = "closed form: the population means")
  expect_reference(unname(refit$profile_probabilities[1L, ordering]), shares_a, reference = "stats",
                   covers = covers, quantity = "profile probabilities refitted to 20000 draws, design A",
                   tolerance = 4 * sqrt(0.24 / 20000))
})

# The Monte Carlo studies. Design A and B have as many replications as the
# references; the likelihood-ratio power studies have 200 (Latent GOLD 500).
reps_a <- 500L
reps_power <- 200L
study_a <- quiet(monte_carlo(population_a, n = 300, reps = reps_a, seed = 4533))
parameters_a <- as.data.frame(study_a)
replications_a <- get_replication(study_a)
summary_a <- as.data.frame(summary(study_a))
# The summary's numbers reach the comparisons through as.data.frame(): both
# methods are what a comparison of them covers.
summary_covers <- c("summary.latents_monte_carlo()",
                    "as.data.frame.summary_latents_monte_carlo()")
mplus_a <- mplus$parameters[mplus$parameters$design == "designA", ]
mplus_summary <- function(design) mplus$summary[mplus$summary$design == design, ]
# The spread of a replication's standard error, from latents' own
# replications: the Monte Carlo error of an average standard error.
se_spread <- function(replications, rows) {
  vapply(seq_len(nrow(rows)), \(i) {
    one <- replications[replications$outcome == rows$outcome[[i]] & replications$term == rows$term[[i]] &
                          replications$parameter == rows$parameter[[i]], ]
    stats::sd(one$standard_error)
  }, numeric(1))
}
row_of <- function(table, outcome, term, parameter) {
  table[table$outcome == outcome & table$term == term & table$parameter == parameter, ]
}

test_that("monte_carlo() reproduces Mplus MONTECARLO design A within Monte Carlo error", {
  covers <- c("monte_carlo()", "as.data.frame.latents_monte_carlo()")
  r_mplus <- mplus_summary("designA")$nreps_completed
  ours <- do.call(rbind, lapply(seq_len(nrow(mplus_a)), \(i) {
    item <- tolower(sub("^(Means|Variances) ", "", mplus_a$parameter[[i]]))
    if (startsWith(mplus_a$parameter[[i]], "Means Y")) {
      row_of(parameters_a, sprintf("profile_%d", mplus_a$class[[i]]), item, "mean")
    } else if (startsWith(mplus_a$parameter[[i]], "Variances")) {
      row_of(parameters_a, "shared", item, "variance")
    }
  }))
  measured <- startsWith(mplus_a$parameter, "Means Y") | startsWith(mplus_a$parameter, "Variances")
  expected <- mplus_a[measured, ]
  key <- paste(expected$section, expected$parameter)
  expect_identical(nrow(ours), nrow(expected))
  expect_reference(stats::setNames(ours$population, key), stats::setNames(expected$population, key),
                   reference = mplus, covers = covers, quantity = "population values, design A",
                   tolerance = 0.0005)
  expect_equal(unique(ours$n_estimates), reps_a)
  error <- mc_se_mean(max(expected$std_dev), reps_a, r_mplus)
  expect_reference(stats::setNames(ours$average, key), stats::setNames(expected$average, key),
                   reference = mplus, covers = covers, quantity = "average estimates, design A",
                   tolerance = 4 * error)
  # The standard deviation of a standard deviation over R draws is about
  # sd / sqrt(2 (R - 1)).
  expect_reference(stats::setNames(ours$sd, key), stats::setNames(expected$std_dev, key),
                   reference = mplus, covers = covers,
                   quantity = "standard deviations of the estimates, design A",
                   tolerance = 4 * max(expected$std_dev) * sqrt(1 / (2 * (reps_a - 1)) + 1 / (2 * (r_mplus - 1))))
  expect_reference(stats::setNames(ours$se_average, key), stats::setNames(expected$se_average, key),
                   reference = mplus, covers = covers, quantity = "average standard errors, design A",
                   tolerance = 4 * mc_se_mean(max(se_spread(replications_a, ours)), reps_a, r_mplus))
  means <- startsWith(expected$parameter, "Means")
  expect_reference(stats::setNames(ours$coverage[means], key[means]),
                   stats::setNames(expected$cover_95[means], key[means]),
                   reference = mplus, covers = covers, quantity = "95% coverage of the means, design A",
                   tolerance = 4 * mc_se_share(0.95, reps_a, r_mplus))
  expect_reference(stats::setNames(ours$power[means], key[means]),
                   stats::setNames(expected$pct_sig[means], key[means]),
                   reference = mplus, covers = covers,
                   quantity = "share significant at 0.05 (power, or type I error) of the means, design A",
                   tolerance = 4 * mc_se_share(0.5, reps_a, r_mplus))
  ll <- mplus_summary("designA")
  expect_reference(summary_a$log_likelihood_mean, ll$ll_mean, reference = mplus,
                   covers = summary_covers, quantity = "mean log likelihood, design A",
                   tolerance = 4 * mc_se_mean(ll$ll_sd, reps_a, r_mplus))
  expect_reference(c(aic = summary_a$aic_mean, bic = summary_a$bic_mean, sabic = summary_a$sabic_mean),
                   c(aic = ll$aic_mean, bic = ll$bic_mean, sabic = ll$sabic_mean),
                   reference = mplus, covers = summary_covers,
                   quantity = "mean AIC, BIC and SABIC, design A",
                   tolerance = 4 * 2 * mc_se_mean(ll$ll_sd, reps_a, r_mplus),
                   note = "AIC, BIC and SABIC are -2 LL plus a constant: their error is twice the log likelihood's")
})

# One study of design B, compared with each program.
reps_b <- 500L
study_b <- quiet(monte_carlo(population_b, n = 500, reps = reps_b, seed = 4533))

test_that("monte_carlo() reproduces Mplus MONTECARLO design B within Monte Carlo error", {
  covers <- c("monte_carlo()", "get_replication()", "summary.latents_monte_carlo()")
  replications <- get_replication(study_b)
  mplus_b <- mplus$parameters[mplus$parameters$design == "designB" &
                                startsWith(mplus$parameters$parameter, "Thresholds"), ]
  # Mplus reports thresholds, tau = logit P(u = 0); latents the response
  # probabilities. Each replication's probability is transformed, and the
  # transformed estimates are averaged as Mplus averages its thresholds.
  thresholds <- do.call(rbind, lapply(seq_len(nrow(mplus_b)), \(i) {
    item <- tolower(sub("^Thresholds (U[0-9])\\$1$", "\\1", mplus_b$parameter[[i]]))
    one <- replications[replications$outcome == sprintf("profile_%d", mplus_b$class[[i]]) &
                          replications$term == paste0(item, ":0") & replications$parameter == "response", ]
    tau <- stats::qlogis(one$estimate)
    data.frame(average = mean(tau), sd = stats::sd(tau), n = length(tau))
  }))
  key <- paste(mplus_b$section, mplus_b$parameter)
  r_mplus <- mplus_summary("designB")$nreps_completed
  expect_equal(unique(thresholds$n), reps_b)
  expect_reference(stats::setNames(thresholds$average, key), stats::setNames(mplus_b$average, key),
                   reference = mplus, covers = covers, quantity = "average thresholds, design B",
                   tolerance = 4 * mc_se_mean(max(mplus_b$std_dev), reps_b, r_mplus))
  expect_known_difference(stats::setNames(thresholds$sd, key), stats::setNames(mplus_b$std_dev, key),
                          reference = mplus, covers = covers,
                          quantity = "standard deviations of the thresholds, design B",
                          tolerance = 4 * max(mplus_b$std_dev) * sqrt(1 / (2 * (reps_b - 1)) + 1 / (2 * (r_mplus - 1))),
                          reason = paste(
                            "One of latents' 500 replications estimates P(u1 = 0 | class 1) on its",
                            "boundary (threshold -12.3), which alone raises that threshold's standard",
                            "deviation from 0.45 to 0.66; Mplus's 500 data sets have none below -4.6.",
                            "The 5%, 25%, 50%, 75% and 95% quantiles of the two agree within 0.07,",
                            "and the other nine thresholds agree."))
  fit_b <- as.data.frame(summary(study_b))
  ll <- mplus_summary("designB")
  expect_reference(fit_b$log_likelihood_mean, ll$ll_mean, reference = mplus, covers = covers,
                   quantity = "mean log likelihood, design B",
                   tolerance = 4 * mc_se_mean(ll$ll_sd, reps_b, r_mplus))
  expect_reference(c(aic = fit_b$aic_mean, bic = fit_b$bic_mean), c(aic = ll$aic_mean, bic = ll$bic_mean),
                   reference = mplus, covers = covers, quantity = "mean AIC and BIC, design B",
                   tolerance = 4 * 2 * mc_se_mean(ll$ll_sd, reps_b, r_mplus))
})

test_that("monte_carlo() reproduces Latent GOLD design B within Monte Carlo error", {
  # Latent GOLD reports the response probabilities themselves.
  lg_b <- latentgold$parameters[latentgold$parameters$design == "B" & latentgold$parameters$section == "Profile" &
                                  grepl("^P\\(u[0-9]=1\\)$", latentgold$parameters$parameter) &
                                  !is.na(latentgold$parameters$class), ]
  parameters_b <- as.data.frame(study_b)
  ours <- do.call(rbind, lapply(seq_len(nrow(lg_b)), \(i) {
    item <- sub("^P\\((u[0-9])=1\\)$", "\\1", lg_b$parameter[[i]])
    row_of(parameters_b, sprintf("profile_%d", lg_b$class[[i]]), paste0(item, ":1"), "response")
  }))
  key <- paste(lg_b$parameter, "class", lg_b$class)
  expect_reference(stats::setNames(ours$average, key), stats::setNames(lg_b$mean_estimate, key),
                   reference = latentgold, covers = c("monte_carlo()", "as.data.frame.latents_monte_carlo()"),
                   quantity = "average response probabilities, design B",
                   tolerance = 4 * mc_se_mean(max(lg_b$sd_estimate), reps_b, max(lg_b$n_replicates)))
  sizes <- latentgold$parameters[latentgold$parameters$design == "B" & latentgold$parameters$parameter == "size", ]
  ours_sizes <- vapply(sizes$class, \(k) row_of(parameters_b, sprintf("profile_%d", k), "group_class_1",
                                                "probability")$average, numeric(1))
  expect_reference(ours_sizes, sizes$mean_estimate, reference = latentgold,
                   covers = c("monte_carlo()", "as.data.frame.latents_monte_carlo()"),
                   quantity = "average class sizes, design B",
                   tolerance = 4 * mc_se_mean(max(sizes$sd_estimate), reps_b, max(sizes$n_replicates)))
})

test_that("monte_carlo() reproduces Latent GOLD's MCstudy of design A within Monte Carlo error", {
  covers <- c("monte_carlo()", "as.data.frame.latents_monte_carlo()")
  lg_a <- latentgold$parameters[latentgold$parameters$design == "A" & latentgold$parameters$section == "Profile" &
                                  !is.na(latentgold$parameters$class), ]
  ours <- do.call(rbind, lapply(seq_len(nrow(lg_a)), \(i) {
    if (identical(lg_a$parameter[[i]], "size")) {
      return(row_of(parameters_a, sprintf("profile_%d", lg_a$class[[i]]), "group_class_1", "probability"))
    }
    item <- sub("^mean\\((y[0-9])\\)$", "\\1", lg_a$parameter[[i]])
    row_of(parameters_a, sprintf("profile_%d", lg_a$class[[i]]), item, "mean")
  }))
  key <- paste(lg_a$parameter, "class", lg_a$class)
  r_lg <- max(lg_a$n_replicates)
  expect_reference(stats::setNames(ours$average, key), stats::setNames(lg_a$mean_estimate, key),
                   reference = latentgold, covers = covers, quantity = "average estimates, design A",
                   tolerance = 4 * mc_se_mean(max(lg_a$sd_estimate), reps_a, r_lg))
  expect_reference(stats::setNames(ours$sd, key), stats::setNames(lg_a$sd_estimate, key),
                   reference = latentgold, covers = covers, quantity = "standard deviations of the estimates, design A",
                   tolerance = 4 * max(lg_a$sd_estimate) * sqrt(1 / (2 * (reps_a - 1)) + 1 / (2 * (r_lg - 1))))
  expect_reference(stats::setNames(ours$se_average, key), stats::setNames(lg_a$mean_se, key),
                   reference = latentgold, covers = covers, quantity = "average standard errors, design A",
                   tolerance = 4 * mc_se_mean(max(se_spread(replications_a, ours)), reps_a, r_lg))
  expect_reference(stats::setNames(ours$coverage, key), stats::setNames(lg_a$coverage_95, key),
                   reference = latentgold, covers = covers, quantity = "95% coverage, design A",
                   tolerance = 4 * mc_se_share(0.95, reps_a, r_lg))
  statistics <- latentgold$statistics[latentgold$statistics$design == "A", ]
  expect_reference(summary_a$log_likelihood_mean, statistics$mean_LL, reference = latentgold,
                   covers = summary_covers, quantity = "mean log likelihood, design A",
                   tolerance = 4 * mc_se_mean(statistics$sd_LL, reps_a, statistics$n_replicates))
  expect_reference(c(bic = summary_a$bic_mean, aic = summary_a$aic_mean),
                   c(bic = statistics$mean_BIC, aic = statistics$mean_AIC),
                   reference = latentgold, covers = summary_covers,
                   quantity = "mean BIC and AIC, design A",
                   tolerance = 4 * 2 * mc_se_mean(statistics$sd_LL, reps_a, statistics$n_replicates))
})

test_that("monte_carlo() enumerates classes as Mplus designs C1 and C2 do", {
  covers <- c("monte_carlo()", "get_best()", "summary.latents_monte_carlo()")
  reps_c <- 200L
  study_c <- quiet(monte_carlo(population_a, n = 300, reps = reps_c, n_classes = 1:2, seed = 4533))
  fit_c <- as.data.frame(summary(study_c))
  expected <- rbind(mplus_summary("designC1"), mplus_summary("designC2"))
  expect_reference(c(k1 = fit_c$log_likelihood_mean[fit_c$model == "k1"],
                     k2 = fit_c$log_likelihood_mean[fit_c$model == "k2"]),
                   c(k1 = expected$ll_mean[[1L]], k2 = expected$ll_mean[[2L]]),
                   reference = mplus, covers = covers,
                   quantity = "mean log likelihood with 1 and 2 classes, design C",
                   tolerance = 4 * mc_se_mean(max(expected$ll_sd), reps_c, min(expected$nreps_completed)))
  best <- get_best(study_c)
  chosen <- vapply(c("aic", "bic"), \(criterion) {
    best$proportion[best$criterion == criterion & best$model == "k2"]
  }, numeric(1))
  selection <- mplus$selection
  expect_reference(chosen, stats::setNames(selection$proportion_two_classes, selection$criterion),
                   reference = mplus, covers = covers,
                   quantity = "share of replications whose AIC and BIC choose 2 classes, design C",
                   tolerance = 4 * mc_se_share(0.99, reps_c, max(selection$replications)))
  mplus_c1 <- mplus$parameters[mplus$parameters$design == "designC1", ]
  parameters_c <- as.data.frame(study_c)
  one_class <- parameters_c[parameters_c$model == "k1" & parameters_c$parameter %in% c("mean", "variance"), ]
  key <- paste(mplus_c1$parameter)
  ours <- vapply(seq_len(nrow(mplus_c1)), \(i) {
    item <- tolower(sub("^(Means|Variances) ", "", mplus_c1$parameter[[i]]))
    parameter <- if (startsWith(mplus_c1$parameter[[i]], "Means")) "mean" else "variance"
    one_class$average[one_class$term == item & one_class$parameter == parameter]
  }, numeric(1))
  expect_reference(stats::setNames(ours, key), stats::setNames(mplus_c1$average, key),
                   reference = mplus, covers = covers,
                   quantity = "average estimates of the 1-class analysis model, design C",
                   tolerance = 4 * mc_se_mean(max(mplus_c1$std_dev), reps_c, min(expected$nreps_completed)))
})

test_that("monte_carlo() gives Latent GOLD's power of the likelihood-ratio test", {
  covers <- c("monte_carlo()", "get_best()", "get_candidates()")
  power <- latentgold$power
  restricted <- function(item) {
    lpa(design_a, vars_a, n_profiles = 2, model = "EEI", n_starts = 10, seed = 1,
        constraints = data.frame(parameter = "mean", class = 1:2, indicator = item, equal = "a"))
  }
  ours <- vapply(seq_len(nrow(power)), \(i) {
    item <- sub("^H0_(y[0-9])_N[0-9]+$", "\\1", power$h0[[i]])
    study <- quiet(monte_carlo(population_a, n = power$N[[i]], reps = reps_power, seed = 4533, n_starts = 3,
                               analysis = list(full = population_a, restricted = quiet(restricted(item))),
                               lrt = c("restricted", "full")))
    best <- get_best(study)
    candidates <- get_candidates(study)
    expect_equal(unique(stats::na.omit(candidates$lrt_df)), 1L)
    best$proportion[best$criterion == "lrt" & best$model == "full"]
  }, numeric(1))
  expect_reference(stats::setNames(ours, power$h0), stats::setNames(power$power, power$h0),
                   reference = latentgold, covers = covers,
                   quantity = "power of the likelihood-ratio test at 0.05 (y3, y4, y2 equal; N = 300 and 100)",
                   tolerance = 4 * mc_se_share(0.5, reps_power, max(power$replicates)),
                   note = "y4 is equal in the population, so its power is the test's type I error rate")
})
