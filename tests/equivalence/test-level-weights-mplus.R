# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Sampling weights of both levels of a two-level mixture,
# multilpa(weights =, weights_within =, weight_scale =, weight_scale_between =),
# whose pseudo log likelihood is
#   sum_j w_j log sum_b pi_b prod_i [ sum_k p_{k|b} f_k(y_ij) ]^{w_ij}
# with w_j the scaled weight of cluster j and w_ij the scaled weight of its
# row i (Asparouhov 2006).
# Reference: Mplus 9.1.1, TYPE = TWOLEVEL MIXTURE, ESTIMATOR = MLR,
# CLASSES = cb(B) cw(K) with BETWEEN = cb, WEIGHT, BWEIGHT, WTSCALE (CLUSTER,
# ECLUSTER, UNSCALED) and BWTSCALE (SAMPLE, UNSCALED): three datasets
# (equivalence/mplus-level-weights; w1 40 clusters, 2 indicators, B = K = 2,
# integer weights; w2 60 clusters, 3 indicators, B = 2, K = 3, log-normal
# weights; w3 90 clusters, 4 indicators, B = 3, K = 3, informative weights),
# each under eleven weightings: both weights under the six pairs of scalings,
# WEIGHT alone under the three WTSCALE, BWEIGHT alone under the two BWTSCALE.
# Values from SAVEDATA RESULTS, stored in fixtures/level-weights-mplus.json by
# fixtures/make-level-weights-mplus.R.
#
# Mplus's BWTSCALE = SAMPLE scales the cluster weights so that the products of
# the weights of the two levels sum to the number of rows; that is
# weight_scale_between = "sample_size". latents' "sample" scales them to the
# number of clusters: the same estimates and errors, a pseudo log likelihood
# in the ratio of the two constants (the last test).
#
# Mplus reports logits, [cb#b], [cw#k] and cw#k ON cb#b; latents' are formed
# from its probabilities, their errors by the delta method from its
# covariance matrix. Mplus's MLR sandwich has no G / (G - 1) factor, so
# latents' robust errors are compared times sqrt((G - 1) / G), as in
# test-multilevel-random.R; the scaling correction carries no such factor in
# either program.
# Tolerances (the agreement of the kit's run of 2026-12-20, mini-ci
# 20261220-231009, in brackets; the test itself: 20261220-233159): Mplus
# writes 8 significant digits, which is up to 5e-8 of a log likelihood,
# compared at 1e-7 relative [3.2e-8].
# Estimates at 5e-6 [7.9e-7]: both programs stop EM on the likelihood. With
# WEIGHT, standard errors at 2e-6 [3.6e-7] and scaling corrections at 5e-6
# [6.4e-7]. With BWEIGHT alone no Mplus start met the kit's EM criteria
# (LOGCRITERION = 1E-12) in 20000 iterations, so those six runs stop at
# LOGCRITERION = 1E-8, MCONVERGENCE = 1E-7, and their standard errors are
# compared at 2e-5 [5.7e-6] and scaling corrections at 5e-5 [7.7e-6].

level_mplus <- reference_fixture("fixtures/level-weights-mplus.json")
level_data <- lapply(stats::setNames(nm = unique(level_mplus$cases$file)), \(file) {
  utils::read.csv(reference_data(file.path("data", file)))
})
level_covers <- c("multilpa()", "parameter_inference()")

fit_level_case <- function(case, between_scale = NULL) {
  arguments <- list(
    data = level_data[[case$file]], vars = paste0("y", seq_len(case$n_indicators)),
    id = "cluster", n_profiles = case$n_profiles, n_group_classes = case$n_group_classes,
    n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  if (case$between) {
    arguments$weights <- "bw"
    arguments$weight_scale_between <- between_scale %||%
      c(sample = "sample_size", unscaled = "unscaled")[[case$weight_scale_between]]
  }
  if (case$within) {
    arguments$weights_within <- "ww"
    arguments$weight_scale <- case$weight_scale
  }
  do.call(multilpa, arguments)
}

# Every ordering of 1..n, one per row.
orderings <- function(n) {
  if (n == 1L) return(matrix(1L, 1L, 1L))
  shorter <- orderings(n - 1L)
  do.call(rbind, lapply(seq_len(n), \(first) {
    cbind(first, matrix(setdiff(seq_len(n), first)[shorter], nrow(shorter)))
  }))
}

# latents' values in the fixture's shape: its profiles numbered as Mplus's by
# their means, its group classes as Mplus's by their profile shares.
#   [cb#b]          log(pi_b / pi_B)
#   [cw#k]          log(p_{k|B} / p_{K|B})
#   cw#k ON cb#b    log(p_{k|b} / p_{K|b}) - [cw#k]
level_long <- function(fit, inference, mplus) {
  table <- as.data.frame(inference)
  covariance <- attr(inference, "covariance")
  n_profiles <- fit$n_profiles
  n_classes <- fit$n_group_classes
  number <- \(text) as.integer(ifelse(grepl("_[0-9]+$", text), sub("^.*_", "", text), NA))
  profile_of <- ifelse(table$level == "group", NA_integer_, number(table$outcome))
  class_of <- ifelse(table$level == "profile", number(table$term),
                     ifelse(table$level == "group", number(table$outcome), NA_integer_))
  mplus_means <- subset(mplus, parameter == "mean")
  ours_mean <- \(profile, indicator) table$estimate[
    table$parameter == "mean" & profile_of == profile & table$term == indicator]
  profile_orders <- orderings(n_profiles)
  profile_distance <- apply(profile_orders, 1L, \(order) sum(abs(
    mapply(ours_mean, order[mplus_means$profile], mplus_means$indicator) -
      mplus_means$estimate)))
  profiles <- profile_orders[which.min(profile_distance), ]
  intercepts <- subset(mplus, parameter == "profile_intercept")$estimate
  slopes <- subset(mplus, parameter == "profile_on_class")
  mplus_logits <- vapply(seq_len(n_classes), \(b) {
    c(intercepts + if (b < n_classes) slopes$estimate[slopes$group_class == b] else 0, 0)
  }, numeric(n_profiles))
  mplus_shares <- t(exp(mplus_logits)) / colSums(exp(mplus_logits))
  ours_shares <- fit$profile_probabilities[, profiles, drop = FALSE]
  class_orders <- orderings(n_classes)
  class_distance <- apply(class_orders, 1L, \(order) sum(abs(
    ours_shares[order, , drop = FALSE] - mplus_shares)))
  classes <- class_orders[which.min(class_distance), ]
  share_row <- \(b, k) which(table$level == "profile" & class_of == classes[[b]] &
                               profile_of == profiles[[k]])
  class_row <- \(b) which(table$level == "group" & class_of == classes[[b]])
  # A logit as a signed sum of log probabilities: rows and their signs.
  contrast <- \(rows, signs) {
    gradient <- numeric(nrow(table))
    gradient[rows] <- signs / table$estimate[rows]
    c(estimate = sum(signs * log(table$estimate[rows])),
      standard_error = sqrt(drop(gradient %*% covariance %*% gradient)))
  }
  logit <- \(parameter, k, b) switch(
    parameter,
    class_logit = contrast(c(class_row(b), class_row(n_classes)), c(1, -1)),
    profile_intercept = contrast(c(share_row(n_classes, k), share_row(n_classes, n_profiles)),
                                 c(1, -1)),
    profile_on_class = contrast(
      c(share_row(b, k), share_row(b, n_profiles),
        share_row(n_classes, k), share_row(n_classes, n_profiles)), c(1, -1, -1, 1)))
  values <- t(vapply(seq_len(nrow(mplus)), \(i) {
    row <- mplus[i, ]
    if (row$parameter %in% c("mean", "variance")) {
      found <- which(table$parameter == row$parameter &
                       profile_of == profiles[[row$profile]] & table$term == row$indicator)
      c(estimate = table$estimate[[found]], standard_error = table$standard_error[[found]])
    } else logit(row$parameter, row$profile, row$group_class)
  }, numeric(2)))
  data.frame(estimate = values[, "estimate"], standard_error = values[, "standard_error"])
}

level_key <- function(case, mplus) {
  blank <- \(value) ifelse(is.na(value), "", value)
  trimws(paste(case$case, mplus$parameter, blank(mplus$profile), blank(mplus$group_class),
               blank(mplus$indicator)))
}

level_weighting <- function(case) {
  paste0(if (case$within) sprintf("WEIGHT, WTSCALE = %s", toupper(case$weight_scale)),
         if (case$within && case$between) "; ",
         if (case$between) sprintf("BWEIGHT, BWTSCALE = %s",
                                   toupper(case$weight_scale_between)))
}

test_that("weights of both levels and their scalings reproduce Mplus TYPE = TWOLEVEL MIXTURE", {
  cases <- level_mplus$cases
  invisible(lapply(seq_len(nrow(cases)), \(i) {
    case <- cases[i, ]
    fit <- fit_level_case(case)
    expect_true(fit$converged)
    inference <- parameter_inference(fit)
    mplus <- subset(level_mplus$values, case == cases$case[[i]])
    ours <- level_long(fit, inference, mplus)
    labels <- level_key(case, mplus)
    weighting <- level_weighting(case)
    expect_reference(ours$estimate, mplus$estimate, reference = level_mplus,
                     covers = level_covers, tolerance = 5e-6, key = labels,
                     quantity = sprintf("estimates of a two-level mixture, %s", weighting))
    n_clusters <- length(unique(level_data[[case$file]]$cluster))
    expect_reference(ours$standard_error * sqrt((n_clusters - 1) / n_clusters),
                     mplus$standard_error, reference = level_mplus,
                     covers = level_covers, tolerance = if (case$within) 2e-6 else 2e-5,
                     key = labels,
                     quantity = sprintf("cluster-robust standard errors, %s", weighting),
                     note = "latents' robust errors times sqrt((G - 1) / G): Mplus's MLR sandwich has no G / (G - 1) factor")
    statistics <- subset(level_mplus$fit, case == cases$case[[i]])
    expect_reference(as.numeric(logLik(fit)), statistics$log_likelihood,
                     reference = level_mplus, covers = c("multilpa()", "logLik.multilpa()"),
                     tolerance = 1e-7, measure = "relative", key = case$case,
                     quantity = sprintf("pseudo log likelihood, %s", weighting))
    expect_reference(attr(inference, "scaling_correction"), statistics$scaling_correction,
                     reference = level_mplus, covers = level_covers,
                     tolerance = if (case$within) 5e-6 else 5e-5, key = case$case,
                     quantity = sprintf("MLR scaling correction, %s", weighting))
  }))
})

test_that("the cluster weights scaled to the clusters differ from BWTSCALE = SAMPLE by a constant", {
  cases <- subset(level_mplus$cases, between & weight_scale_between == "sample")
  invisible(lapply(seq_len(nrow(cases)), \(i) {
    case <- cases[i, ]
    fit <- fit_level_case(case, between_scale = "sample")
    statistics <- subset(level_mplus$fit, case == cases$case[[i]])
    weighting <- level_weighting(case)
    # The two scalings' constants, from the data alone: clusters over the sum
    # of the cluster weights, rows over the sum of the products.
    data <- level_data[[case$file]]
    within <- if (!case$within) rep(1, nrow(data)) else switch(
      case$weight_scale,
      cluster = data$ww * ave(data$ww, data$cluster, FUN = length) /
        ave(data$ww, data$cluster, FUN = sum),
      ecluster = data$ww * ave(data$ww, data$cluster, FUN = sum) /
        ave(data$ww^2, data$cluster, FUN = sum),
      unscaled = data$ww)
    between <- as.vector(tapply(data$bw, data$cluster, min))
    to_rows <- nrow(data) / sum(between * tapply(within, data$cluster, sum))
    to_clusters <- length(between) / sum(between)
    expect_known_difference(
      as.numeric(logLik(fit)), statistics$log_likelihood, reference = level_mplus,
      covers = c("multilpa()", "logLik.multilpa()"), tolerance = 1e-7,
      measure = "relative", key = case$case,
      quantity = sprintf("pseudo log likelihood under weight_scale_between = \"sample\", %s",
                         weighting),
      reason = paste(
        "latents' \"sample\" scales the cluster weights to sum to the number of",
        "clusters; Mplus's BWTSCALE = SAMPLE scales them so that the products of",
        "the weights of the two levels sum to the number of rows",
        "(weight_scale_between = \"sample_size\"). The pseudo log likelihoods are in",
        "the ratio of the two constants; estimates and standard errors are the same."))
    expect_reference(as.numeric(logLik(fit)) * to_rows / to_clusters,
                     statistics$log_likelihood, reference = level_mplus,
                     covers = c("multilpa()", "logLik.multilpa()"), tolerance = 1e-7,
                     measure = "relative", key = case$case,
                     quantity = sprintf(paste("pseudo log likelihood under \"sample\" times the",
                                              "ratio of the scaling constants, %s"), weighting))
  }))
})
