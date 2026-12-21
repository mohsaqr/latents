# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Bivariate residuals of a fitted class or profile model
# (get_results(fit, "residuals")) against the two commercial programs, on
# twelve models: categorical, continuous and mixed indicators.
#
#   Latent GOLD 6.1    fixtures/bivariate-residuals-latentgold.json: output
#                      option `bvr`, the Bivariate Residuals table
#   Mplus 9.1.1        fixtures/bivariate-residuals-mplus.json: TECH10 (the
#                      bivariate Pearson chi-square of each categorical pair)
#                      and RESIDUAL (the residual covariances of the
#                      continuous indicators within each class)
# Both from the kit equivalence/bivariate-residuals (its README), stored by
# fixtures/make-bivariate-residuals-references.R.
#
# Data: poLCA's values, gss82 and cheating, iris and mclust's
# diabetes (data/se-identification/), MASS's Pima.tr with two binary
# indicators and a seeded mixed sample (data/bivariate-residuals/).
#
# What each program prints for a pair, and what is compared:
#   two categorical indicators
#     latents      Pearson X2 of the two-way table and its df
#     Mplus        the same X2 (TECH10)                         -> statistic
#     Latent GOLD  X2 / df                                      -> statistic / df
#   two continuous indicators
#     latents      the residual correlation within each profile, and overall,
#                  with a Fisher z statistic
#     Mplus        the residual covariance within each class (RESIDUAL)
#                                 -> correlation x sqrt(o_a o_b), o the
#                                    profile's own weighted variances
#     Latent GOLD  a score statistic of the covariances left out, one per
#                  class: the mean over classes of g_k^2 / i_k, with
#                  s_ik = e_ia e_ib / (v_a v_b) the unit's score in the
#                  covariance of class k, g_k = sum_i w_ik s_ik and
#                  i_k = n_k / (v_a v_b) - sum_i w_ik (1 - w_ik) s_ik^2 the
#                  complete-data information less the information lost to
#                  the uncertain classification (found by the kit's probes;
#                  it reproduces all 21 printed values, shared and
#                  class-specific variances). In latents' quantities
#                  g_k^2 / (n_k / (v_a v_b)) = n_k r_k^2 q_k, so the statistic is
#                                 -> mean_k n_k r_k^2 q_k / (1 - m_k)
#                  with r_k and n_k the residual correlation and effective n
#                  of the by-profile table, q_k = o_a o_b / (v_a v_b) the
#                  profile's own weighted variances over the model's (1 when
#                  the variances are class-specific) and m_k the lost
#                  fraction, (v_a v_b / n_k) sum_i w_ik (1 - w_ik) s_ik^2,
#                  from the posteriors.
#   one categorical and one continuous indicator
#     latents      a correlation of the residuals, without a statistic
#     Latent GOLD  a score statistic of the effects of the categories on the
#                  mean (kit: reproduced); no quantity of latents' table is
#                  that statistic, and none is compared.
#
# Tolerances, fixed before the first comparison:
#   log likelihood          5e-5 scaled (Latent GOLD, four decimals),
#                           5e-4 scaled (Mplus, three)
#   X2 against Mplus        5e-4 scaled: three printed decimals
#   X2 / df against LG      1e-4 scaled: four printed decimals, and the
#                           statistic moves with the estimates
#   residual covariance     5e-4 scaled: Mplus's three printed decimals
#   mean_k n_k r_k^2 q_k / (1 - m_k)   1e-4 scaled: four printed decimals

latentgold <- reference_fixture("fixtures/bivariate-residuals-latentgold.json")
mplus <- reference_fixture("fixtures/bivariate-residuals-mplus.json")
covers <- c("get_results()", "get_results.multilpa()")

cases <- utils::read.csv(reference_data("data/bivariate-residuals/cases.csv"), stringsAsFactors = FALSE)
case_data <- function(name) {
  path <- file.path("data", c("bivariate-residuals", "se-identification"), paste0(name, ".csv"))
  utils::read.csv(reference_data(path[file.exists(path)][[1L]]))
}
entries <- stats::setNames(lapply(seq_len(nrow(cases)), \(row) {
  case <- cases[row, ]
  data <- case_data(case$data)
  continuous <- strsplit(case$continuous, " ")[[1L]]
  categorical <- setdiff(names(data), continuous)
  model <- if (case$shared) "EEI" else "VVI"
  fit <- suppressMessages(suppressWarnings(
    if (!length(continuous)) lca(data, names(data), n_classes = case$classes, n_starts = 50, seed = 1, tol = 1e-12)
    else if (!length(categorical)) lpa(data, names(data), n_profiles = case$classes, model = model, n_starts = 50,
                                       seed = 1, tol = 1e-12)
    else lpa(data, names(data), n_profiles = case$classes, model = model, categorical = categorical,
             n_starts = 50, seed = 1, tol = 1e-12)))
  list(case = case, data = data, continuous = continuous, categorical = categorical, fit = fit,
       overall = as.data.frame(get_results(fit, "residuals", by = "overall", adjust = "none")),
       by_profile = if (length(continuous) >= 2L) {
         as.data.frame(get_results(fit, "residuals", by = "profile", adjust = "none"))
       })
}), cases$case)
pair_key <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))

test_that("the models are the ones Latent GOLD and Mplus fitted", {
  ours <- vapply(entries, \(entry) as.numeric(logLik(entry$fit)), numeric(1))
  count <- vapply(entries, \(entry) attr(logLik(entry$fit), "df"), numeric(1))
  expect_reference(ours, latentgold$fit$log_likelihood[match(names(entries), latentgold$fit$case)],
                   reference = latentgold, covers = c("lca()", "lpa()", "logLik.multilpa()"), key = names(entries),
                   quantity = "log likelihood of the twelve models", tolerance = 5e-5, measure = "scaled")
  expect_reference(count, latentgold$fit$n_parameters[match(names(entries), latentgold$fit$case)],
                   reference = latentgold, covers = c("lca()", "lpa()", "logLik.multilpa()"), key = names(entries),
                   quantity = "free parameters of the twelve models", tolerance = 0)
  expect_reference(ours, mplus$fit$log_likelihood[match(names(entries), mplus$fit$case)],
                   reference = mplus, covers = c("lca()", "lpa()", "logLik.multilpa()"), key = names(entries),
                   quantity = "log likelihood of the twelve models", tolerance = 5e-4, measure = "scaled")
})

test_that("the statistic of a categorical pair is Mplus TECH10's bivariate Pearson chi-square", {
  compared <- vapply(entries, \(entry) {
    rows <- entry$overall[entry$overall$kind == "categorical", ]
    stored <- mplus$pearson[mplus$pearson$case == entry$case$case, ]
    if (!nrow(rows)) return(0L)
    # Mplus prints the first eight characters of a name.
    at <- match(pair_key(substr(rows$indicator_1, 1L, 8L), substr(rows$indicator_2, 1L, 8L)),
                pair_key(stored$indicator_1, stored$indicator_2))
    stopifnot("every categorical pair is in TECH10" = !anyNA(at))
    expect_reference(rows$statistic, stored$pearson[at], reference = mplus, covers = covers,
                     key = pair_key(rows$indicator_1, rows$indicator_2),
                     quantity = sprintf("Pearson chi-square of each categorical pair, %s", entry$case$case),
                     tolerance = 5e-4, measure = "scaled")
    nrow(rows)
  }, integer(1))
  expect_gte(sum(compared), 20L)
})

test_that("the statistic of a categorical pair over its df is Latent GOLD's bivariate residual", {
  compared <- vapply(entries, \(entry) {
    rows <- entry$overall[entry$overall$kind == "categorical", ]
    stored <- latentgold$residuals[latentgold$residuals$case == entry$case$case, ]
    if (!nrow(rows)) return(0L)
    at <- match(pair_key(rows$indicator_1, rows$indicator_2), pair_key(stored$indicator_1, stored$indicator_2))
    stopifnot("every categorical pair is in the Bivariate Residuals table" = !anyNA(at))
    expect_reference(rows$statistic / rows$df, stored$bvr[at], reference = latentgold, covers = covers,
                     key = pair_key(rows$indicator_1, rows$indicator_2),
                     quantity = sprintf("Pearson chi-square over its df, each categorical pair, %s", entry$case$case),
                     tolerance = 1e-4, measure = "scaled")
    nrow(rows)
  }, integer(1))
  expect_gte(sum(compared), 20L)
})

# Mplus's class of each profile, by the means of the continuous indicators in
# units of their standard deviations.
mplus_class_of_profile <- function(entry) {
  moments <- mplus$moments[mplus$moments$case == entry$case$case, ]
  classes <- sort(unique(moments$class))
  scale <- vapply(entry$data[entry$continuous], stats::sd, numeric(1))
  theirs <- do.call(rbind, lapply(classes, \(class) {
    part <- moments[moments$class == class, ]
    part$mean[match(substr(entry$continuous, 1L, 8L), part$indicator)]
  }))
  ours <- entry$fit$means[, entry$continuous, drop = FALSE]
  class_of <- vapply(seq_len(nrow(ours)), \(profile) {
    which.min(colSums((t(theirs) - ours[profile, ])^2 / scale^2))
  }, integer(1))
  stopifnot("every profile is one Mplus class" = !anyDuplicated(class_of))
  classes[class_of]
}

# The posterior-weighted variance of an indicator about the fitted mean of a
# profile, for each (profile, indicator) given.
own_variance <- function(entry, profile, indicator) {
  vapply(seq_along(profile), \(row) {
    weight <- entry$fit$subject_posteriors[, profile[[row]]]
    sum(weight * (entry$data[[indicator[[row]]]] - entry$fit$means[profile[[row]], indicator[[row]]])^2) / sum(weight)
  }, numeric(1))
}

test_that("the residual correlation within a profile is Mplus RESIDUAL's residual covariance", {
  continuous_cases <- Filter(\(entry) length(entry$continuous) >= 2L, entries)
  compared <- vapply(continuous_cases, \(entry) {
    rows <- entry$by_profile[entry$by_profile$kind == "gaussian", ]
    profile <- as.integer(sub("^profile_", "", rows$profile))
    class <- mplus_class_of_profile(entry)[profile]
    stored <- mplus$residuals[mplus$residuals$case == entry$case$case, ]
    at <- match(paste(class, pair_key(substr(rows$indicator_1, 1L, 8L), substr(rows$indicator_2, 1L, 8L))),
                paste(stored$class, pair_key(stored$indicator_1, stored$indicator_2)))
    stopifnot("every pair of every profile is in RESIDUAL" = !anyNA(at))
    # latents' correlation is that of the residuals about the fitted means:
    # its denominator is the profile's own weighted variances, which are the
    # model's only when the variances are class-specific.
    covariance <- rows$observed * sqrt(own_variance(entry, profile, rows$indicator_1) *
                                         own_variance(entry, profile, rows$indicator_2))
    expect_reference(covariance, stored$residual_covariance[at], reference = mplus, covers = covers,
                     key = paste(rows$profile, pair_key(rows$indicator_1, rows$indicator_2)),
                     quantity = sprintf("residual covariance of each continuous pair within each profile, %s",
                                        entry$case$case),
                     tolerance = 5e-4, measure = "scaled")
    nrow(rows)
  }, integer(1))
  expect_gte(sum(compared), 40L)
})

test_that("the residual correlations give Latent GOLD's bivariate residual of a continuous pair", {
  continuous_cases <- Filter(\(entry) length(entry$continuous) >= 2L, entries)
  compared <- vapply(continuous_cases, \(entry) {
    rows <- entry$by_profile[entry$by_profile$kind == "gaussian", ]
    profile <- as.integer(sub("^profile_", "", rows$profile))
    variance <- entry$fit$variances
    posterior <- entry$fit$subject_posteriors
    # The fraction of the information on the covariance of a profile that
    # the uncertain classification loses.
    lost <- vapply(seq_len(nrow(rows)), \(row) {
      k <- profile[[row]]
      a <- rows$indicator_1[[row]]
      b <- rows$indicator_2[[row]]
      weight <- posterior[, k]
      score <- (entry$data[[a]] - entry$fit$means[k, a]) * (entry$data[[b]] - entry$fit$means[k, b]) /
        (variance[k, a] * variance[k, b])
      variance[k, a] * variance[k, b] / sum(weight) * sum(weight * (1 - weight) * score^2)
    }, numeric(1))
    # r_k is over the profile's own variances o; the score is over the
    # model's v (the same when the variances are class-specific).
    ratio <- own_variance(entry, profile, rows$indicator_1) * own_variance(entry, profile, rows$indicator_2) /
      (variance[cbind(profile, match(rows$indicator_1, colnames(variance)))] *
         variance[cbind(profile, match(rows$indicator_2, colnames(variance)))])
    key <- pair_key(rows$indicator_1, rows$indicator_2)
    ours <- tapply(rows$effective_n * rows$observed^2 * ratio / (1 - lost), key, mean)
    stored <- latentgold$residuals[latentgold$residuals$case == entry$case$case, ]
    theirs <- stored$bvr[match(names(ours), pair_key(stored$indicator_1, stored$indicator_2))]
    stopifnot("every continuous pair is in the Bivariate Residuals table" = !anyNA(theirs))
    expect_reference(as.numeric(ours), theirs, reference = latentgold, covers = covers, key = names(ours),
                     quantity = sprintf("mean over profiles of n_k r_k^2 q_k / (1 - m_k), each continuous pair, %s",
                                        entry$case$case),
                     tolerance = 1e-4, measure = "scaled")
    length(ours)
  }, integer(1))
  expect_gte(sum(compared), 20L)
})
