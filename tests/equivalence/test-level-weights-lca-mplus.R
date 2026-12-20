# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Sampling weights of both levels of a two-level latent class model,
# multilca(weights =, weights_within =, weight_scale =, weight_scale_between =):
# the pseudo log likelihood of test-level-weights-mplus.R with categorical
# items.
# Reference: Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE, ESTIMATOR = MLR,
# CATEGORICAL = u1-u5, CLASSES = cb(2) cw(2) with BETWEEN = cb, on one dataset
# (equivalence/mplus-level-weights, w4: 50 clusters of 8-20 rows, 5 binary
# items, log-normal weights at both levels) under eleven weightings: WEIGHT
# and BWEIGHT under the six pairs of WTSCALE (CLUSTER, ECLUSTER, UNSCALED) and
# BWTSCALE (SAMPLE, UNSCALED), WEIGHT alone under the three WTSCALE, BWEIGHT
# alone under the two BWTSCALE. BWTSCALE = SAMPLE is
# weight_scale_between = "sample_size". Values from SAVEDATA RESULTS, stored
# in fixtures/level-weights-lca-mplus.json by
# fixtures/make-level-weights-lca-mplus.R.
#
# Mplus reports thresholds and logits; latents' are formed from its
# probabilities, their errors by the delta method:
#   u$1             log(P(u = 0 | k) / P(u = 1 | k))
#   [cb#1]          log(pi_1 / pi_2)
#   [cw#1]          log(p_{1|2} / p_{2|2})
#   cw#1 ON cb#1    log(p_{1|1} / p_{2|1}) - [cw#1]
# latents' robust errors are compared times sqrt((G - 1) / G): Mplus's MLR
# sandwich has no G / (G - 1) factor.
# Tolerances (the agreement of the runs mini-ci 20261220-235725 and 20261221-000013 in brackets,
# with WEIGHT / with BWEIGHT alone, whose Mplus runs stop at looser EM
# criteria, see test-level-weights-mplus.R): Mplus writes 8 significant
# digits, up to 5e-8 of a log likelihood, compared at 1e-7 relative
# [2.2e-8 / 1.6e-8]; thresholds and logits at 5e-6 [3.6e-7 / 1.3e-6]; standard
# errors at 2e-6 [4.6e-8 / 4.3e-7]; scaling corrections at 5e-6
# [5.3e-8 / 2.0e-7].

lca_mplus <- reference_fixture("fixtures/level-weights-lca-mplus.json")
lca_data <- utils::read.csv(reference_data("data/level-weights-w4.csv"))
lca_items <- paste0("u", 1:5)
lca_covers <- c("multilca()", "parameter_inference()")

fit_lca_case <- function(case) {
  arguments <- list(data = lca_data, vars = lca_items, id = "cluster", n_profiles = 2L,
                    n_group_classes = 2L, n_starts = 20L, seed = 1L, tol = 1e-12,
                    max_iter = 5000L)
  if (case$between) {
    arguments$weights <- "bw"
    arguments$weight_scale_between <-
      c(sample = "sample_size", unscaled = "unscaled")[[case$weight_scale_between]]
  }
  if (case$within) {
    arguments$weights_within <- "ww"
    arguments$weight_scale <- case$weight_scale
  }
  do.call(multilca, arguments)
}

# latents' values in the fixture's shape, its profiles numbered as Mplus's by
# their thresholds and its group classes as Mplus's by their profile shares.
lca_long <- function(inference, mplus) {
  table <- as.data.frame(inference)
  covariance <- attr(inference, "covariance")
  number <- \(text) as.integer(ifelse(grepl("_[0-9]+$", text), sub("^.*_", "", text), NA))
  profile_of <- ifelse(table$level == "group", NA_integer_, number(table$outcome))
  class_of <- ifelse(table$level == "profile", number(table$term),
                     ifelse(table$level == "group", number(table$outcome), NA_integer_))
  # A logit as a signed sum of log probabilities: rows and their signs.
  contrast <- \(rows, signs) {
    gradient <- numeric(nrow(table))
    gradient[rows] <- signs / table$estimate[rows]
    c(estimate = sum(signs * log(table$estimate[rows])),
      standard_error = sqrt(drop(gradient %*% covariance %*% gradient)))
  }
  response_row <- \(profile, item, category) which(
    table$parameter == "response" & profile_of == profile &
      table$term == sprintf("%s:%d", item, category))
  threshold <- \(profile, item) contrast(
    c(response_row(profile, item, 0L), response_row(profile, item, 1L)), c(1, -1))
  share_row <- \(class, profile) which(table$level == "profile" & class_of == class &
                                         profile_of == profile)
  class_row <- \(class) which(table$level == "group" & class_of == class)
  share_logit <- \(class, profiles) contrast(
    c(share_row(class, profiles[[1L]]), share_row(class, profiles[[2L]])), c(1, -1))
  thresholds <- subset(mplus, parameter == "threshold")
  distance <- vapply(list(1:2, 2:1), \(order) sum(abs(
    mapply(\(profile, item) threshold(order[[profile]], item)[["estimate"]],
           thresholds$profile, thresholds$indicator) - thresholds$estimate)), numeric(1))
  profiles <- list(1:2, 2:1)[[which.min(distance)]]
  intercept <- subset(mplus, parameter == "profile_intercept")$estimate
  class_distance <- vapply(list(1:2, 2:1), \(order) abs(
    share_logit(order[[2L]], profiles)[["estimate"]] - intercept), numeric(1))
  classes <- list(1:2, 2:1)[[which.min(class_distance)]]
  values <- t(vapply(seq_len(nrow(mplus)), \(i) {
    row <- mplus[i, ]
    switch(row$parameter,
           threshold = threshold(profiles[[row$profile]], row$indicator),
           class_logit = contrast(c(class_row(classes[[1L]]), class_row(classes[[2L]])),
                                  c(1, -1)),
           profile_intercept = share_logit(classes[[2L]], profiles),
           profile_on_class = contrast(
             c(share_row(classes[[1L]], profiles[[1L]]), share_row(classes[[1L]], profiles[[2L]]),
               share_row(classes[[2L]], profiles[[1L]]), share_row(classes[[2L]], profiles[[2L]])),
             c(1, -1, -1, 1)))
  }, numeric(2)))
  data.frame(estimate = values[, "estimate"], standard_error = values[, "standard_error"])
}

test_that("weights of both levels of a two-level latent class model reproduce Mplus", {
  cases <- lca_mplus$cases
  n_clusters <- length(unique(lca_data$cluster))
  invisible(lapply(seq_len(nrow(cases)), \(i) {
    case <- cases[i, ]
    fit <- fit_lca_case(case)
    expect_true(fit$converged)
    inference <- parameter_inference(fit)
    mplus <- subset(lca_mplus$values, case == cases$case[[i]])
    ours <- lca_long(inference, mplus)
    blank <- \(value) ifelse(is.na(value), "", value)
    labels <- trimws(paste(case$case, mplus$parameter, blank(mplus$profile),
                           blank(mplus$group_class), blank(mplus$indicator)))
    weighting <- paste0(
      if (case$within) sprintf("WEIGHT, WTSCALE = %s", toupper(case$weight_scale)),
      if (case$within && case$between) "; ",
      if (case$between) sprintf("BWEIGHT, BWTSCALE = %s", toupper(case$weight_scale_between)))
    expect_reference(ours$estimate, mplus$estimate, reference = lca_mplus,
                     covers = lca_covers, tolerance = 5e-6, key = labels,
                     quantity = sprintf("thresholds and logits of a two-level latent class model, %s",
                                        weighting))
    expect_reference(ours$standard_error * sqrt((n_clusters - 1) / n_clusters),
                     mplus$standard_error, reference = lca_mplus, covers = lca_covers,
                     tolerance = 2e-6, key = labels,
                     quantity = sprintf("cluster-robust standard errors, latent class model, %s",
                                        weighting),
                     note = "latents' robust errors times sqrt((G - 1) / G): Mplus's MLR sandwich has no G / (G - 1) factor")
    statistics <- subset(lca_mplus$fit, case == cases$case[[i]])
    expect_reference(as.numeric(logLik(fit)), statistics$log_likelihood,
                     reference = lca_mplus, covers = c("multilca()", "logLik.multilpa()"),
                     tolerance = 1e-7, measure = "relative", key = case$case,
                     quantity = sprintf("pseudo log likelihood, latent class model, %s", weighting))
    expect_reference(attr(inference, "scaling_correction"), statistics$scaling_correction,
                     reference = lca_mplus, covers = lca_covers, tolerance = 5e-6,
                     key = case$case,
                     quantity = sprintf("MLR scaling correction, latent class model, %s", weighting))
  }))
})
