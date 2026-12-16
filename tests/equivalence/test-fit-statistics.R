# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Fit statistics and tests (milestone M3): goodness_of_fit() and
# get_response_patterns() (L-squared, X-squared, Cressie-Read, dissimilarity,
# TECH10 patterns), wald_test() (MODEL TEST), score_tests() (ScoreTest,
# MODINDICES), compare_models(test = "vuong"), get_indicator_entropy(),
# get_moment_residuals() (RESIDUAL, TECH7) and AIC3. References:
#   Mplus Demo 9.1.1   fixtures/fit-statistics-mplus.json (ESTIMATOR = ML;
#                      m1 f1 2-class LCA, m1m f1m with missing values, m2 f2
#                      3-class LCA, m3 f3 2-profile VVI LPA; ug7_3 and
#                      ug7_10, User's Guide examples 7.3 and 7.10 on their
#                      posted data with TECH10, TECH7, RESIDUAL, ENTROPY,
#                      MODINDICES and MODEL TEST added)
#   Latent GOLD 6.1    fixtures/fit-statistics-latentgold.json (the same data;
#                      pure ML, tolerance 1e-12)
#   poLCA              Gsq, Chisq and resid.df of the f1 model
# Both are written by fixtures/make-fit-statistics-references.R from the kit
# equivalence/fit-statistics (README there). Tolerances are fixed by the
# reference's printed precision: half a unit of its last printed place
# (Mplus three decimals, two in the TECH10 pattern table; Latent GOLD four),
# except where a comment states otherwise.

mplus <- reference_fixture("fixtures/fit-statistics-mplus.json")
latentgold <- reference_fixture("fixtures/fit-statistics-latentgold.json")
kit_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "fit-statistics", paste0(name, ".csv"))))
}
f1 <- kit_data("f1")
f1m <- kit_data("f1m")
f2 <- kit_data("f2")
f2s <- kit_data("f2s")
f3 <- kit_data("f3")
quiet <- function(expr) suppressMessages(expr)
lca_f1 <- quiet(lca(f1, vars = paste0("u", 1:5), n_classes = 2, seed = 1, n_starts = 20, tol = 1e-12))
lca_f1m <- quiet(lca(f1m, vars = paste0("u", 1:5), n_classes = 2, seed = 1, n_starts = 20,
                     tol = 1e-12, missing = "fiml"))
lca_f2 <- quiet(lca(f2, vars = paste0("v", 1:4), n_classes = 3, seed = 1, n_starts = 50, tol = 1e-12))
lca_f2s <- quiet(lca(f2s, vars = paste0("v", 1:4), n_classes = 2, seed = 1, n_starts = 50, tol = 1e-12))
lpa_vvi <- quiet(lpa(f3, vars = paste0("y", 1:4), n_profiles = 2, model = "VVI", seed = 1,
                     n_starts = 20, tol = 1e-12))
lpa_eee <- quiet(lpa(f3, vars = paste0("y", 1:4), n_profiles = 2, model = "EEE", seed = 1,
                     n_starts = 20, tol = 1e-12))
ug_data <- function(name, columns) {
  frame <- utils::read.table(reference_data(file.path("data", "fit-statistics", paste0(name, ".dat"))))
  stats::setNames(frame[seq_along(columns)], columns)
}
ex7_3 <- ug_data("ex7.3", paste0("u", 1:4))
ex7_10 <- ug_data("ex7.10", paste0("y", 1:4))
lca_ug7_3 <- quiet(lca(ex7_3, vars = paste0("u", 1:4), n_classes = 2, seed = 1, n_starts = 20,
                       tol = 1e-12))
lpa_ug7_10 <- quiet(lpa(ex7_10, vars = paste0("y", 1:4), n_profiles = 2, model = "VVI", seed = 1,
                        n_starts = 20, tol = 1e-12))
lg_fit <- function(case) latentgold$fit[latentgold$fit$case == case, , drop = FALSE]
statistic_of <- function(table, name, column = "value") table[[column]][table$statistic == name]
# Mplus's class of each latents profile of a 2-profile fit: the labelling
# under which latents' variances are nearest Mplus's model-estimated ones.
mplus_class_of <- function(fit, case) {
  rows <- mplus$moments[mplus$moments$case == case &
                          mplus$moments$indicator_1 == mplus$moments$indicator_2, ]
  labellings <- list(c(1L, 2L), c(2L, 1L))
  gaps <- vapply(labellings, function(profile_of_class) {
    ours <- fit$variances[cbind(profile_of_class[rows$class],
                                match(rows$indicator_1, colnames(fit$variances)))]
    max(abs(ours - rows$estimated))
  }, numeric(1))
  match(seq_len(2L), labellings[[which.min(gaps)]])
}
profile_fits <- list(m3 = lpa_vvi, ug7_10 = lpa_ug7_10)

test_that("goodness_of_fit() matches Latent GOLD's chi-squared statistics", {
  covers <- "goodness_of_fit()"
  fits <- list(lg01 = lca_f1, lg01m = lca_f1m, lg02 = lca_f2, lg02s = lca_f2s)
  for (case in names(fits)) {
    ours <- as.data.frame(goodness_of_fit(fits[[case]]))
    expected <- lg_fit(case)
    expect_reference(c(log_likelihood = fits[[case]]$log_likelihood,
                       likelihood_ratio = statistic_of(ours, "likelihood_ratio"),
                       pearson = statistic_of(ours, "pearson"),
                       cressie_read = statistic_of(ours, "cressie_read"),
                       dissimilarity = statistic_of(ours, "dissimilarity")),
                     c(log_likelihood = expected$log_likelihood,
                       likelihood_ratio = expected$likelihood_ratio, pearson = expected$pearson,
                       cressie_read = expected$cressie_read, dissimilarity = expected$dissimilarity),
                     reference = latentgold, covers = covers,
                     quantity = sprintf("L-squared, X-squared, Cressie-Read, dissimilarity, %s", case),
                     tolerance = 0.00005)
    # The degrees of freedom min(cells - 1 summed over missing-data patterns, N) - q:
    # f1m sums over its missing-data patterns, f2s is capped by N = 40.
    expect_reference(statistic_of(ours, "likelihood_ratio", "df"), expected$df,
                     reference = latentgold, covers = covers,
                     quantity = sprintf("degrees of freedom, %s", case), tolerance = 0)
    # p-values printed to two decimals.
    expect_reference(c(likelihood_ratio = statistic_of(ours, "likelihood_ratio", "p_value"),
                       pearson = statistic_of(ours, "pearson", "p_value")),
                     c(likelihood_ratio = expected$likelihood_ratio_p, pearson = expected$pearson_p),
                     reference = latentgold, covers = covers,
                     quantity = sprintf("asymptotic p-values of L-squared and X-squared, %s", case),
                     tolerance = 0.005)
    cressie_read_p <- statistic_of(ours, "cressie_read", "p_value")
    if (identical(case, "lg02")) {
      expect_known_difference(cressie_read_p, expected$cressie_read_p, reference = latentgold,
                              covers = covers, quantity = "asymptotic p-value of Cressie-Read, lg02",
                              tolerance = 0.005,
                              reason = paste("Latent GOLD prints 0.70 for Cressie-Read 25.6184 on",
                                             "30 df, whose upper chi-square tail is 0.6945; the",
                                             "statistic and df agree, and so do its other p-values."))
    } else {
      expect_reference(cressie_read_p, expected$cressie_read_p, reference = latentgold,
                       covers = covers, quantity = sprintf("asymptotic p-value of Cressie-Read, %s", case),
                       tolerance = 0.005)
    }
  }
})

test_that("goodness_of_fit() matches Mplus TECH10", {
  covers <- "goodness_of_fit()"
  fits <- list(m1 = lca_f1, m2 = lca_f2, ug7_3 = lca_ug7_3)
  for (case in names(fits)) {
    ours <- as.data.frame(goodness_of_fit(fits[[case]]))
    expected <- mplus$fit[mplus$fit$case == case, ]
    expect_reference(c(likelihood_ratio = statistic_of(ours, "likelihood_ratio"),
                       pearson = statistic_of(ours, "pearson"),
                       df = statistic_of(ours, "pearson", "df")),
                     c(likelihood_ratio = expected$likelihood_ratio, pearson = expected$pearson,
                       df = expected$pearson_df),
                     reference = mplus, covers = covers,
                     quantity = sprintf("TECH10 likelihood-ratio and Pearson chi-square, %s", case),
                     tolerance = 0.0005)
  }
  # With missing values Mplus tests the model on the cases observed on every
  # item (its df is that of the complete table); latents and Latent GOLD use
  # every case, one table per missing-data pattern.
  ours <- as.data.frame(goodness_of_fit(lca_f1m))
  expected <- mplus$fit[mplus$fit$case == "m1m", ]
  expect_known_difference(c(likelihood_ratio = statistic_of(ours, "likelihood_ratio"),
                            pearson = statistic_of(ours, "pearson"),
                            df = statistic_of(ours, "pearson", "df")),
                          c(likelihood_ratio = expected$likelihood_ratio, pearson = expected$pearson,
                            df = expected$pearson_df),
                          reference = mplus, covers = covers,
                          quantity = "chi-square with missing values, f1m", tolerance = 0.0005,
                          reason = paste("Mplus's chi-square test of model fit with missing values",
                                         "covers the complete cases' table only; latents follows",
                                         "Latent GOLD, which sums over the missing-data patterns."),
                          agrees_with = "Latent GOLD 6.1 (L-squared 53.2407, df 57)")
})

test_that("goodness_of_fit() matches poLCA", {
  covers <- "goodness_of_fit()"
  skip_without_reference("poLCA")
  set.seed(4)
  responses <- f1[paste0("u", 1:5)] + 1L
  polca <- poLCA::poLCA(cbind(u1, u2, u3, u4, u5) ~ 1, data = responses, nclass = 2,
                        nrep = 10, maxiter = 5000, tol = 1e-12, verbose = FALSE)
  ours <- as.data.frame(goodness_of_fit(lca_f1))
  # Every pattern of f1 is observed, so poLCA's Chisq (observed cells only)
  # is the full Pearson statistic; resid.df = min(N, cells) - q - 1 is
  # min(N, cells - 1) - q here.
  expect_reference(c(likelihood_ratio = statistic_of(ours, "likelihood_ratio"),
                     pearson = statistic_of(ours, "pearson"),
                     df = statistic_of(ours, "pearson", "df")),
                   c(likelihood_ratio = polca$Gsq, pearson = polca$Chisq, df = polca$resid.df),
                   reference = "poLCA", covers = covers,
                   quantity = "Gsq, Chisq and resid.df, f1", tolerance = 1e-4)
})

test_that("goodness_of_fit(iter = ) agrees with Latent GOLD's bootstrap p of L-squared", {
  covers <- "goodness_of_fit()"
  ours <- as.data.frame(goodness_of_fit(lca_f1, iter = 99, seed = 11, n_starts = 4))
  expected <- lg_fit("lg01")
  ours_p <- statistic_of(ours, "likelihood_ratio", "bootstrap_p")
  # Two Monte Carlo estimates of the same p: Latent GOLD's from 500
  # replicates (standard error 0.0168), ours from 99. Three combined
  # standard errors, declared before running.
  tolerance <- 3 * sqrt(expected$bootstrap_se^2 + expected$bootstrap_p * (1 - expected$bootstrap_p) / 99)
  expect_reference(ours_p, expected$bootstrap_p, reference = latentgold, covers = covers,
                   quantity = "bootstrap p-value of L-squared, f1 (Monte Carlo)",
                   tolerance = tolerance)
})

test_that("get_response_patterns() matches Mplus TECH10's response patterns", {
  covers <- "get_response_patterns()"
  fits <- list(m1 = lca_f1, ug7_3 = lca_ug7_3)
  for (case in names(fits)) {
    ours <- as.data.frame(get_response_patterns(fits[[case]]))
    ours$key <- gsub(" ", "", ours$pattern, fixed = TRUE)
    expected <- mplus$patterns[mplus$patterns$case == case, ]
    expected$key <- expected$pattern
    # TECH10 prints two decimals.
    expect_reference(ours[c("key", "observed", "expected", "standardized_residual", "pearson",
                            "likelihood_ratio")],
                     expected[c("key", "observed", "expected", "standardized_residual", "pearson",
                                "likelihood_ratio")],
                     reference = mplus, covers = covers,
                     quantity = sprintf("observed and expected frequencies, z, Pearson and LR contributions, %s",
                                        case),
                     tolerance = 0.005, key = "key")
  }
})

# The Wald test of each mean equal across the two profiles.
wald_singles_of <- function(fit) {
  do.call(rbind, lapply(paste0("y", 1:4), function(name) {
    single <- data.frame(outcome = c("profile_1", "profile_2"), term = name,
                         parameter = "mean", weight = c(1, -1))
    data.frame(test = name, statistic = as.data.frame(wald_test(fit, single))$statistic)
  }))
}

test_that("wald_test() matches Mplus MODEL TEST", {
  covers <- "wald_test()"
  # y1 and y2 equal across the profiles, jointly (MODEL TEST) and each alone
  # (Mplus's equality tests of means).
  hypothesis <- data.frame(outcome = rep(c("profile_1", "profile_2"), 2),
                           term = rep(c("y1", "y2"), each = 2), parameter = "mean",
                           weight = c(1, -1, 1, -1), restriction = rep(c("y1", "y2"), each = 2))
  for (case in names(profile_fits)) {
    joint <- as.data.frame(wald_test(profile_fits[[case]], hypothesis))
    expected <- mplus$wald[mplus$wald$case == case, ]
    expect_reference(c(statistic = joint$statistic, df = joint$df),
                     c(statistic = expected$statistic[expected$test == "joint"],
                       df = expected$df[expected$test == "joint"]),
                     reference = mplus, covers = covers,
                     quantity = sprintf("Wald statistic of two restrictions (MODEL TEST), %s", case),
                     tolerance = 0.0005)
    expect_reference(wald_singles_of(profile_fits[[case]]),
                     expected[expected$test != "joint", c("test", "statistic")],
                     reference = mplus, covers = covers,
                     quantity = sprintf("Wald test of each mean equal across profiles, %s", case),
                     tolerance = 0.0005, key = "test")
  }
})

test_that("wald_test() matches Latent GOLD's Wald(=)", {
  covers <- "wald_test()"
  expect_reference(wald_singles_of(lpa_vvi), latentgold$wald[c("test", "statistic")],
                   reference = latentgold, covers = covers,
                   quantity = "Wald(=) of each mean across profiles, f3",
                   tolerance = 0.00005, key = "test")
})

# Score statistics are second derivatives of the log likelihood at the
# estimates, which two EMs leave about 1e-6 apart: compared on the scaled
# measure |a - e| / max(1, |e|) with tolerance 1e-4, which is twice Latent
# GOLD's printed half unit (5e-5) below 1 and relative 1e-4 above it.
score_tolerance <- 1e-4

test_that("score_tests() matches Latent GOLD's ScoreTest for categorical items", {
  covers <- "score_tests()"
  expected <- latentgold$score
  scores <- function(fit) {
    table <- as.data.frame(withCallingHandlers(
      score_tests(fit),
      latents_unidentified_dependence = function(condition) invokeRestart("muffleWarning")))
    table$key <- paste(table$indicator_1, table$indicator_2, table$class)
    table
  }
  # The rows of a latents table that the reference reports.
  reported <- function(table, keys, columns) table[table$key %in% keys, c("key", columns)]
  ours <- scores(lca_f1)
  rows <- subset(expected, case == "lg01")
  rows$key <- paste(rows$indicator_1, rows$indicator_2, rows$scope)
  expect_reference(reported(ours, rows$key, c("statistic", "df")),
                   stats::setNames(rows[c("key", "score", "df")], c("key", "statistic", "df")),
                   reference = latentgold, covers = covers,
                   quantity = "score statistics of omitted associations, binary f1",
                   tolerance = score_tolerance, measure = "scaled", key = "key")
  one <- subset(rows, df == 1)
  expect_reference(reported(ours, one$key, "epc"),
                   data.frame(key = one$key, epc = as.numeric(one$epc)),
                   reference = latentgold, covers = covers,
                   quantity = "EPC(self) of one-parameter associations (log odds ratio), f1",
                   tolerance = 0.00005, key = "key")
  ours <- scores(lca_f2)
  rows <- subset(expected, case == "lg02" & scope == "shared")
  rows$key <- paste(rows$indicator_1, rows$indicator_2, rows$scope)
  expect_reference(reported(ours, rows$key, c("statistic", "df")),
                   stats::setNames(rows[c("key", "score", "df")], c("key", "statistic", "df")),
                   reference = latentgold, covers = covers,
                   quantity = "score statistics of omitted associations, polytomous f2",
                   tolerance = score_tolerance, measure = "scaled", key = "key")
  varying <- subset(expected, case == "lg02" & scope == "varying")
  varying$key <- paste(varying$indicator_1, varying$indicator_2, varying$scope)
  expect_not_comparable(reported(ours, varying$key, c("statistic", "df")),
                        stats::setNames(varying[c("key", "score", "df")], c("key", "statistic", "df")),
                        reference = latentgold, covers = covers,
                        quantity = "class-varying associations, f2",
                        reason = paste("The class-varying association of these pairs is not",
                                       "identified at the fitted 3-class estimates: Latent GOLD",
                                       "fixes three of its cells (df 9 of 12, 3 of 6); latents",
                                       "reports NA with a latents_unidentified_dependence warning."),
                        key = "key")
})

# The rows of a score table that a reference reports.
reported_scores <- function(table, keys, columns) table[table$key %in% keys, c("key", columns)]
# Rows keyed by pair and Mplus class ("shared" and "varying" keep their scope).
keyed_scores <- function(fit, case) {
  table <- as.data.frame(score_tests(fit))
  class_of <- mplus_class_of(fit, case)
  profile <- suppressWarnings(as.integer(sub("profile_", "", table$class)))
  table$key <- ifelse(is.na(profile), paste(table$indicator_1, table$indicator_2, table$class),
                      paste(table$indicator_1, table$indicator_2, class_of[profile]))
  table
}

test_that("score_tests() matches Mplus MODINDICES for continuous items", {
  covers <- "score_tests()"
  for (case in names(profile_fits)) {
    ours <- keyed_scores(profile_fits[[case]], case)
    expected <- mplus$modindices[mplus$modindices$case == case, ]
    expected$key <- paste(expected$indicator_1, expected$indicator_2, expected$class)
    expect_reference(reported_scores(ours, expected$key, c("statistic", "epc")),
                     stats::setNames(expected[c("key", "mi", "epc")], c("key", "statistic", "epc")),
                     reference = mplus, covers = covers,
                     quantity = sprintf("M.I. and E.P.C. of WITH within each profile, %s", case),
                     tolerance = 0.0005, key = "key")
  }
})

test_that("score_tests() matches Latent GOLD's ScoreTest for continuous items", {
  covers <- "score_tests()"
  ours <- keyed_scores(lpa_vvi, "m3")
  rows <- subset(latentgold$score, case == "lg03b")
  rows$key <- paste(rows$indicator_1, rows$indicator_2, rows$scope)
  varying <- subset(rows, scope == "varying")
  expect_reference(reported_scores(ours, varying$key, c("statistic", "df")),
                   stats::setNames(varying[c("key", "score", "df")], c("key", "statistic", "df")),
                   reference = latentgold, covers = covers,
                   quantity = "score statistics of y <-> y | Class, f3",
                   tolerance = score_tolerance, measure = "scaled", key = "key")
  shared <- subset(rows, scope == "shared")
  expect_known_difference(reported_scores(ours, shared$key, c("statistic", "epc")),
                          data.frame(key = shared$key, statistic = shared$score,
                                     epc = as.numeric(shared$epc)),
                          reference = latentgold, covers = covers,
                          quantity = "score statistic of a covariance common to both profiles, f3",
                          tolerance = 0.00005, key = "key",
                          reason = paste("For a dependence common to classes with different",
                                         "variances latents frees one covariance; Latent GOLD's",
                                         "class-independent y <-> y is parameterized otherwise",
                                         "(none of covariance, correlation, regression or",
                                         "precision reproduces it), and the observed-information",
                                         "score depends on the parameterization."))
})

test_that("compare_models(test = \"vuong\") matches Latent GOLD's Vuong output", {
  covers <- "compare_models()"
  ours <- as.data.frame(compare_models(lpa_vvi, lpa_eee, test = "vuong"))
  tested <- ours[2L, ]
  expected <- latentgold$vuong
  expect_reference(c(lr = tested$vuong_lr, omega2 = tested$omega2, z = tested$vuong_z),
                   c(lr = expected$likelihood_ratio, omega2 = expected$omega2, z = expected$z),
                   reference = latentgold, covers = covers,
                   quantity = "Vuong LR, variance of the differences and z, EEE against VVI, f3",
                   tolerance = 0.00005)
  # p-values printed to one significant digit (0.0004, 0.0002) or four decimals.
  expect_reference(c(lr = tested$vuong_lr_p, omega2 = tested$omega2_p, z = tested$vuong_p),
                   c(lr = expected$likelihood_ratio_p, omega2 = expected$omega2_p, z = expected$z_p),
                   reference = latentgold, covers = covers,
                   quantity = "Vuong p-values, EEE against VVI, f3", tolerance = 0.00005)
})

test_that("get_indicator_entropy() matches Mplus's univariate entropy", {
  covers <- "get_indicator_entropy()"
  fits <- list(m1 = lca_f1, m3 = lpa_vvi, ug7_3 = lca_ug7_3, ug7_10 = lpa_ug7_10)
  for (case in names(fits)) {
    ours <- as.data.frame(get_indicator_entropy(fits[[case]]))
    expected <- mplus$entropy[mplus$entropy$case == case, c("indicator", "entropy")]
    expect_reference(stats::setNames(ours[c("indicator", "relative_entropy")], c("indicator", "entropy")),
                     expected, reference = mplus, covers = covers,
                     quantity = sprintf("univariate entropy of each indicator, %s", case),
                     tolerance = 0.0005, key = "indicator")
  }
})

test_that("get_moment_residuals() matches Mplus RESIDUAL and TECH7", {
  covers <- "get_moment_residuals()"
  pair_key <- function(class, a, b) paste(class, pmin(a, b), pmax(a, b))
  for (case in names(profile_fits)) {
    fit <- profile_fits[[case]]
    ours <- as.data.frame(get_moment_residuals(fit))
    ours <- subset(ours, moment %in% c("variance", "covariance") & profile != "overall")
    class_of <- mplus_class_of(fit, case)
    ours$key <- pair_key(class_of[as.integer(sub("profile_", "", ours$profile))],
                         ours$indicator_1, ours$indicator_2)
    expected <- mplus$moments[mplus$moments$case == case, ]
    expected$key <- pair_key(expected$class, expected$indicator_1, expected$indicator_2)
    expect_reference(ours[c("key", "observed", "estimated", "residual")],
                     expected[c("key", "observed", "estimated", "residual")],
                     reference = mplus, covers = covers,
                     quantity = sprintf("within-profile covariances: TECH7, model estimated, residual, %s",
                                        case),
                     tolerance = 0.0005, key = "key")
  }
})

test_that("AIC3 matches Latent GOLD's AIC3 (based on LL)", {
  covers <- "get_results()"
  aic3 <- function(fit) {
    criteria <- get_results(fit, "information_criteria", format = "long")
    criteria$value[criteria$criterion == "aic3"]
  }
  fits <- list(lg01 = lca_f1, lg01m = lca_f1m, lg02 = lca_f2, lg02s = lca_f2s)
  ours <- vapply(fits, aic3, numeric(1))
  expected <- vapply(names(fits), function(case) lg_fit(case)$aic3, numeric(1))
  expect_reference(ours, expected, reference = latentgold, covers = covers,
                   quantity = "AIC3 = -2LL + 3 Npar, class models", tolerance = 0.00005)
  ours <- c(vvi = aic3(lpa_vvi), eee = aic3(lpa_eee))
  expected <- c(vvi = latentgold$fit$aic3[latentgold$fit$model == "vvi"],
                eee = latentgold$fit$aic3[latentgold$fit$model == "eee"])
  expect_reference(ours, expected, reference = latentgold, covers = covers,
                   quantity = "AIC3 = -2LL + 3 Npar, profile models", tolerance = 0.00005)
})
