# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# score_tests(fit, covariates = ): score tests and expected parameter changes
# of the omitted direct effects of covariates on indicators (ledger INF-06).
# References:
#   Latent GOLD 6.1    fixtures/score-covariates-latentgold.json, output
#                      ScoreTest with every effect restricted to zero as
#                      `y <- x` ("shared") and as `y <- x | Class`
#                      ("varying"): lgc1, lgc2 (s1: classes without and with
#                      `Class <- 1 + z + g`), lgp1, lgp2, lgp3 (s2: profiles
#                      with class-specific variances without and with the
#                      covariates in the model, and with equal variances),
#                      lgt1, lgt2 (s3: Markov models of binary and of
#                      continuous indicators)
#   Mplus 9.1.1        fixtures/score-covariates-mplus.json, MODINDICES (ALL):
#                      `y ON x` in each class ("profile_k") of the profile
#                      models with `c ON z g` (mp2 class-specific variances,
#                      mp3 equal variances)
# Both are written by fixtures/make-score-covariates-references.R from the kit
# equivalence/score-covariates (README there, with the tolerances as they
# were declared before the references were run): half a unit of the
# reference's last printed place (Latent GOLD four decimals, Mplus three),
# and for Latent GOLD's score statistics 1e-4 on |a - e| / max(1, |e|), the
# tolerance of test-fit-statistics.R (a second derivative at estimates two
# EMs leave about 1e-6 apart).

latentgold <- reference_fixture("fixtures/score-covariates-latentgold.json")
mplus <- reference_fixture("fixtures/score-covariates-mplus.json")
kit_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "score-covariates", paste0(name, ".csv"))))
}
s1 <- kit_data("s1")
s2 <- kit_data("s2")
s3 <- kit_data("s3")
quiet <- function(expr) suppressMessages(expr)
items <- paste0("u", 1:5)
scores <- paste0("y", 1:4)
binary <- paste0("u", 1:4)
traits <- paste0("y", 1:3)
fits <- list(
  lgc1 = quiet(lca(s1, items, n_classes = 2, seed = 1, n_starts = 20, tol = 1e-12)),
  lgc2 = quiet(lca(s1, items, n_classes = 2, seed = 1, n_starts = 20, tol = 1e-12,
                   profile_covariates = c("z", "g"))),
  lgp1 = quiet(lpa(s2, scores, n_profiles = 2, model = "VVI", seed = 1, n_starts = 20,
                   tol = 1e-12)),
  lgp2 = quiet(lpa(s2, scores, n_profiles = 2, model = "VVI", seed = 1, n_starts = 20,
                   tol = 1e-12, profile_covariates = c("z", "g"))),
  lgp3 = quiet(lpa(s2, scores, n_profiles = 2, model = "EEI", seed = 1, n_starts = 20,
                   tol = 1e-12, profile_covariates = c("z", "g"))),
  lgt1 = quiet(lta(s3, binary, id = "id", n_profiles = 2, time = "time", categorical = binary,
                   seed = 1, n_starts = 20, tol = 1e-12)),
  lgt2 = quiet(lta(s3, traits, id = "id", n_profiles = 2, time = "time", seed = 1,
                   n_starts = 20, tol = 1e-12)))
covariates <- list(lgc1 = c("z", "g"), lgc2 = c("z", "g"), lgp1 = c("z", "g"),
                   lgp2 = c("z", "g"), lgp3 = c("z", "g"), lgt1 = c("g", "w"),
                   lgt2 = c("g", "w"))
verbs <- c(lgc1 = "lca()", lgc2 = "lca()", lgp1 = "lpa()", lgp2 = "lpa()", lgp3 = "lpa()",
           lgt1 = "lta()", lgt2 = "lta()")
# The tests of every case, keyed by indicator, covariate and scope; a row
# that is not identified is NA and is compared as such.
tests <- lapply(stats::setNames(names(fits), names(fits)), function(case) {
  table <- as.data.frame(withCallingHandlers(
    score_tests(fits[[case]], covariates = covariates[[case]]),
    latents_unidentified_dependence = function(condition) invokeRestart("muffleWarning")))
  table$key <- paste(table$indicator, table$covariate, table$class)
  table
})
score_tolerance <- 1e-4
# The values that are outside the declared tolerances, each with what is
# known about it; they are recorded as known differences, at the same
# tolerances, and every other value is held to the tolerance.
lgp3_reason <- paste(
  "Differences of up to 3e-4 in three of the 32 score statistics of the model with equal",
  "variances (lgp3); the 96 statistics of the other six models are within 1e-4. Latent",
  "GOLD's listing of this model also prints score tests of three free intercepts with",
  "EPC standard errors of 83, so its information matrix of this model is close to",
  "singular in its own parameterization; latents' statistics of the same model agree",
  "with Mplus's modification indices (mp3) and with a numDeriv Hessian of a written-out",
  "likelihood (tests/testthat/test-score-covariates.R). Not explained further.")
known_scores <- list(lgp3 = c("y4 z shared", "y4 z varying", "y3 g varying"))
known_epc <- list(lgp2 = "y2 z shared")
epc_reason <- paste(
  "Latent GOLD prints -0.0314 and latents gives -0.0313488: 1.2e-6 beyond half a unit of",
  "the fourth decimal, the size of the difference two programs' estimates leave.")

test_that("the models tested are the reference's models", {
  for (case in names(fits)) {
    expected <- latentgold$fit$log_likelihood[latentgold$fit$case == case]
    expect_reference(fits[[case]]$log_likelihood, expected, reference = latentgold,
                     covers = verbs[[case]],
                     quantity = sprintf("log likelihood of the model tested, %s", case),
                     tolerance = 0.00005)
  }
})

test_that("score_tests(covariates = ) matches Latent GOLD's ScoreTest of y <- x (uniform DIF)", {
  covers <- "score_tests()"
  for (case in names(fits)) {
    rows <- latentgold$score[latentgold$score$case == case & latentgold$score$scope == "shared", ]
    rows$key <- paste(rows$indicator, rows$covariate, "shared")
    ours <- tests[[case]]
    known <- rows$key %in% known_scores[[case]]
    expect_reference(ours[ours$key %in% rows$key[!known], c("key", "statistic", "df")],
                     stats::setNames(rows[!known, c("key", "score", "df")], c("key", "statistic", "df")),
                     reference = latentgold, covers = covers,
                     quantity = sprintf("score statistic and df of each effect common to the classes, %s", case),
                     tolerance = score_tolerance, measure = "scaled", key = "key")
    if (any(known)) {
      expect_known_difference(
        ours[ours$key %in% rows$key[known], c("key", "statistic", "df")],
        stats::setNames(rows[known, c("key", "score", "df")], c("key", "statistic", "df")),
        reference = latentgold, covers = covers,
        quantity = sprintf("score statistics outside the tolerance, effects common to the classes, %s", case),
        tolerance = score_tolerance, measure = "scaled", key = "key", reason = lgp3_reason)
    }
    one <- rows[rows$df == 1, ]
    known <- one$key %in% known_epc[[case]]
    expect_reference(ours[ours$key %in% one$key[!known], c("key", "epc")], one[!known, c("key", "epc")],
                     reference = latentgold, covers = covers,
                     quantity = sprintf("EPC(self) of each one-parameter effect common to the classes, %s", case),
                     tolerance = 0.00005, measure = "scaled", key = "key")
    if (any(known)) {
      expect_known_difference(
        ours[ours$key %in% one$key[known], c("key", "epc")], one[known, c("key", "epc")],
        reference = latentgold, covers = covers,
        quantity = sprintf("EPC(self) outside the tolerance, %s", case),
        tolerance = 0.00005, measure = "scaled", key = "key", reason = epc_reason)
    }
  }
})

test_that("score_tests(covariates = ) matches Latent GOLD's ScoreTest of y <- x | Class (non-uniform DIF)", {
  covers <- "score_tests()"
  for (case in names(fits)) {
    rows <- latentgold$score[latentgold$score$case == case & latentgold$score$scope == "varying", ]
    rows$key <- paste(rows$indicator, rows$covariate, "varying")
    ours <- tests[[case]]
    # A set Latent GOLD tests with fewer parameters than it has (it fixes
    # the cells it finds not identified) is another test than ours.
    full <- rows$df == ours$df[match(rows$key, ours$key)]
    known <- rows$key %in% known_scores[[case]]
    held <- full & !known
    expect_reference(ours[ours$key %in% rows$key[held], c("key", "statistic", "df")],
                     stats::setNames(rows[held, c("key", "score", "df")], c("key", "statistic", "df")),
                     reference = latentgold, covers = covers,
                     quantity = sprintf("score statistic and df of each class-varying effect, %s", case),
                     tolerance = score_tolerance, measure = "scaled", key = "key")
    if (any(known)) {
      expect_known_difference(
        ours[ours$key %in% rows$key[known], c("key", "statistic", "df")],
        stats::setNames(rows[known, c("key", "score", "df")], c("key", "statistic", "df")),
        reference = latentgold, covers = covers,
        quantity = sprintf("score statistics outside the tolerance, class-varying effects, %s", case),
        tolerance = score_tolerance, measure = "scaled", key = "key", reason = lgp3_reason)
    }
    if (any(!full)) {
      expect_not_comparable(
        ours[ours$key %in% rows$key[!full], c("key", "statistic", "df")],
        stats::setNames(rows[!full, c("key", "score", "df")], c("key", "statistic", "df")),
        reference = latentgold, covers = covers,
        quantity = sprintf("class-varying effects Latent GOLD tests with fewer parameters, %s", case),
        reason = paste("The observed information of this class-varying effect, given the",
                       "free parameters, is not positive definite at the restricted",
                       "estimates (the covariate has a strong effect that the model",
                       "leaves out). Latent GOLD fixes one class's effect and reports the",
                       "test of the other (df 1 of 2; its statistic is below that of the",
                       "effect common to the classes); latents reports NA with a",
                       "latents_unidentified_dependence warning."),
        key = "key")
    }
  }
})

test_that("score_tests(covariates = ) matches Mplus MODINDICES of y ON x in each class", {
  covers <- "score_tests()"
  cases <- c(mp2 = "lgp2", mp3 = "lgp3")
  for (case in names(cases)) {
    fit <- fits[[cases[[case]]]]
    # Mplus's class of each profile: by the order of the means of y1.
    classes <- mplus$classes[mplus$classes$case == case, ]
    class_of_profile <- classes$class[order(classes$mean_y1)][rank(fit$means[, "y1"])]
    expect_reference(fit$log_likelihood, mplus$fit$log_likelihood[mplus$fit$case == case],
                     reference = mplus, covers = "lpa()",
                     quantity = sprintf("log likelihood of the model tested, %s", case),
                     tolerance = 0.0005)
    ours <- tests[[cases[[case]]]]
    profile <- suppressWarnings(as.integer(sub("profile_", "", ours$class)))
    ours <- ours[!is.na(profile), ]
    ours$key <- paste(ours$indicator, ours$covariate, class_of_profile[profile[!is.na(profile)]])
    expected <- mplus$modindices[mplus$modindices$case == case, ]
    expected$key <- paste(expected$indicator, expected$covariate, expected$class)
    expect_reference(ours[ours$key %in% expected$key, c("key", "statistic", "epc")],
                     stats::setNames(expected[c("key", "mi", "epc")], c("key", "statistic", "epc")),
                     reference = mplus, covers = covers,
                     quantity = sprintf("M.I. and E.P.C. of y ON x in each class, %s", case),
                     tolerance = 0.0005, key = "key")
  }
})
