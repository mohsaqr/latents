# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Three-level models, multilpa(cluster = ) and multilca(cluster = ), beside the
# model written out in base R (helper-three-level.R: the likelihood as the
# sums and products of its definition; the posterior class probabilities by
# listing every configuration of a cluster's class and its groups' classes)
# and beside numDeriv's derivatives of that likelihood (ledger row ML-06). The
# cases are those of the Latent GOLD kit (helper-three-level.R).
#
# Tolerances, declared before the comparison was run:
#   log likelihood                        1e-8 of its size
#   posterior class probabilities         1e-8
#   criteria (AIC, BIC) and entropies     1e-8 of their size
#   estimates at the fixed point          1e-6: the weighted means, variances
#     and shares the enumerated posteriors give are the estimates themselves
#     where the likelihood is at its maximum
#   covariance, errors and intervals      1e-4 of their size: numDeriv's
#     Richardson differences of a likelihood of this size carry about 1e-6

independent <- "independent: the three-level model written out in base R"
three_level_fits <- c("multilpa()", "multilca()")
case_covers <- function(case) if (case == "c222") "multilca()" else "multilpa()"

test_that("the log likelihood is the sum the model defines", {
  invisible(lapply(names(three_level_cases), function(case) {
    fit <- three_level_fit(case)
    expect_reference(as.numeric(logLik(fit)),
                     three_level_log_likelihood(three_level_data(case), three_level_parameters(fit)),
                     reference = independent,
                     covers = c(case_covers(case), "logLik.multilpa_three_level()",
                                "get_results.multilpa_three_level()"),
                     quantity = sprintf("log likelihood at the estimates, case %s", case),
                     tolerance = 1e-8, measure = "scaled")
  }))
})

test_that("with missing values the log likelihood leaves their factors out", {
  data <- three_level_data("m232")
  # A tenth of the values of each indicator, at fixed places.
  holes <- function(n, offset) seq(offset, n, by = 10L)
  data$y1[holes(nrow(data), 3L)] <- NA
  data$y2[holes(nrow(data), 5L)] <- NA
  data$u1[holes(nrow(data), 7L)] <- NA
  data$u2[holes(nrow(data), 9L)] <- NA
  fit <- multilpa(data, c("y1", "y2", "u1", "u2"), categorical = c("u1", "u2"), id = "group",
                  cluster = "cluster", n_profiles = 2L, n_group_classes = 2L,
                  n_cluster_classes = 2L, missing = "fiml", n_starts = 10L, seed = 1L)
  expect_reference(as.numeric(logLik(fit)),
                   three_level_log_likelihood(data, three_level_parameters(fit)),
                   reference = independent,
                   covers = c("multilpa()", "logLik.multilpa_three_level()"),
                   quantity = "log likelihood with a tenth of each indicator missing, case m232",
                   tolerance = 1e-8, measure = "scaled")
})

test_that("the posterior class probabilities are those of the enumerated configurations", {
  invisible(lapply(names(three_level_cases), function(case) {
    fit <- three_level_fit(case)
    data <- three_level_data(case)
    enumerated <- three_level_enumerated_posteriors(data, three_level_parameters(fit))
    keyed <- function(values, what) {
      stats::setNames(as.vector(values),
                      sprintf("%s %d, class %d", what, rep(seq_len(nrow(values)), ncol(values)),
                              rep(seq_len(ncol(values)), each = nrow(values))))
    }
    probabilities <- function(table) as.matrix(table[grep("^probability_", names(table))])
    clusters <- get_results(fit, "clusters")
    expect_reference(keyed(probabilities(clusters)[match(enumerated$cluster_ids, clusters$cluster), , drop = FALSE], "cluster"),
                     keyed(enumerated$clusters, "cluster"), reference = independent,
                     covers = c(case_covers(case), "get_results.multilpa_three_level()"),
                     quantity = sprintf("posterior probabilities of the cluster classes, case %s", case),
                     tolerance = 1e-8)
    groups <- get_results(fit, "groups")
    order <- match(unique(paste(data$cluster, data$group)), paste(groups$cluster, groups$group))
    expect_reference(keyed(probabilities(groups)[order, , drop = FALSE], "group"),
                     keyed(enumerated$groups, "group"), reference = independent,
                     covers = c(case_covers(case), "get_results.multilpa_three_level()"),
                     quantity = sprintf("posterior probabilities of the group classes, case %s", case),
                     tolerance = 1e-8)
    expect_reference(keyed(probabilities(predict(fit, type = "posterior")), "row"),
                     keyed(enumerated$rows, "row"), reference = independent,
                     covers = c(case_covers(case), "predict.multilpa_three_level()"),
                     quantity = sprintf("posterior probabilities of the profiles, case %s", case),
                     tolerance = 1e-8)
  }))
})

test_that("the profiles' table is the fixed point of the enumerated posteriors", {
  fit <- three_level_fit("p222")
  data <- three_level_data("p222")
  rows <- three_level_enumerated_posteriors(data, three_level_parameters(fit))$rows
  table <- as.data.frame(fit)
  expected <- do.call(rbind, lapply(seq_len(ncol(rows)), function(k) {
    do.call(rbind, lapply(c("y1", "y2"), function(v) {
      mean <- sum(rows[, k] * data[[v]]) / sum(rows[, k])
      data.frame(profile = sprintf("profile_%d", k), indicator = v, mean = mean,
                 variance = sum(rows[, k] * (data[[v]] - mean)^2) / sum(rows[, k]),
                 prevalence = mean(rows[, k]))
    }))
  }))
  expect_reference(table[c("profile", "indicator", "mean", "variance", "prevalence")], expected,
                   reference = independent, key = c("profile", "indicator"),
                   covers = c("multilpa()", "as.data.frame.multilpa_three_level()"),
                   quantity = "means, variances and prevalences of the profiles, case p222",
                   tolerance = 1e-6)
})

test_that("the criteria, the entropies and the count of units follow from the likelihood", {
  invisible(lapply(c("p222", "m232"), function(case) {
    fit <- three_level_fit(case)
    data <- three_level_data(case)
    p <- three_level_parameters(fit)
    log_likelihood <- three_level_log_likelihood(data, p)
    enumerated <- three_level_enumerated_posteriors(data, p)
    n_parameters <- length(coef(fit, scale = "unconstrained"))
    n_groups <- nrow(unique(data[c("cluster", "group")]))
    n_clusters <- length(unique(data$cluster))
    entropy <- function(posteriors) {
      1 + sum(ifelse(posteriors > 0, posteriors * log(posteriors), 0)) /
        (nrow(posteriors) * log(ncol(posteriors)))
    }
    expected <- c(log_likelihood = log_likelihood, n_parameters = n_parameters,
                  aic = -2 * log_likelihood + 2 * n_parameters,
                  bic_clusters = -2 * log_likelihood + log(n_clusters) * n_parameters,
                  bic_groups = -2 * log_likelihood + log(n_groups) * n_parameters,
                  bic_individual = -2 * log_likelihood + log(nrow(data)) * n_parameters,
                  entropy_profiles = entropy(enumerated$rows),
                  entropy_groups = entropy(enumerated$groups),
                  entropy_clusters = entropy(enumerated$clusters))
    expect_reference(unlist(as.data.frame(summary(fit)$fit)[names(expected)]), expected,
                     reference = independent,
                     covers = c("multilpa()", "summary.multilpa_three_level()"),
                     quantity = sprintf("fit statistics, case %s", case),
                     tolerance = 1e-8, measure = "scaled")
    expect_reference(nobs(fit), n_clusters, reference = independent,
                     covers = c("multilpa()", "nobs.multilpa_three_level()"),
                     quantity = sprintf("number of independent units (clusters), case %s", case),
                     tolerance = 0)
  }))
})

test_that("the covariance and the intervals are those of numDeriv's Hessian", {
  skip_without_reference("numDeriv")
  invisible(lapply(c("p222", "c222", "p322"), function(case) {
    fit <- three_level_fit(case)
    data <- three_level_data(case)
    template <- three_level_parameters(fit)
    theta <- coef(fit, scale = "unconstrained")
    log_likelihood <- function(point) {
      three_level_log_likelihood(data, three_level_from_free(stats::setNames(point, names(theta)), template))
    }
    hessian <- numDeriv::hessian(log_likelihood, theta)
    covariance <- solve(-hessian)
    dimnames(covariance) <- list(names(theta), names(theta))
    expect_reference(vcov(fit, scale = "unconstrained"), covariance, reference = "numDeriv",
                     covers = c(case_covers(case), "vcov.multilpa_three_level()"),
                     quantity = sprintf("covariance of the free parameters, case %s", case),
                     tolerance = 1e-4, measure = "scaled",
                     note = "numDeriv::hessian() of the log likelihood written out in base R.")
    natural <- coef(fit)
    jacobian <- numDeriv::jacobian(function(point) {
      three_level_natural(three_level_from_free(stats::setNames(point, names(theta)), template),
                          names(natural))
    }, theta)
    errors <- stats::setNames(sqrt(diag(jacobian %*% covariance %*% t(jacobian))), names(natural))
    table <- parameter_inference(fit)
    expect_reference(stats::setNames(table$standard_error, names(natural)), errors,
                     reference = "numDeriv",
                     covers = c(case_covers(case), "parameter_inference.multilpa_three_level()"),
                     quantity = sprintf("standard errors of the natural parameters, case %s", case),
                     tolerance = 1e-4, measure = "scaled")
    # The package's rule for the intervals: a mean plus and minus z errors; a
    # variance on the log scale and a probability on the logit scale, each
    # taken back, so that no interval leaves the parameter's range.
    bounds <- confint(fit)
    z <- stats::qnorm(0.975)
    variance <- grepl("^measurement\\.variance\\.", names(natural))
    probability <- grepl("\\.(probability|response)\\.", names(natural))
    interval <- function(sign) {
      bound <- natural + sign * z * errors
      bound[variance] <- natural[variance] * exp(sign * z * errors[variance] / natural[variance])
      p <- natural[probability]
      bound[probability] <- stats::plogis(stats::qlogis(p) + sign * z * errors[probability] / (p * (1 - p)))
      bound
    }
    expected <- cbind(interval(-1), interval(1))
    dimnames(expected) <- dimnames(bounds)
    expect_reference(bounds, expected, reference = "numDeriv",
                     covers = c(case_covers(case), "confint.multilpa_three_level()"),
                     quantity = sprintf("95%% intervals of the natural parameters, case %s", case),
                     tolerance = 1e-4, measure = "scaled")
  }))
})

test_that("simulate() draws from the fitted model: shares and moments at their closed forms", {
  fit <- three_level_fit("p222")
  p <- three_level_parameters(fit)
  drawn <- simulate(fit, seed = 20261228L, n = 3000L)
  closed <- "independent: the shares and moments the fitted parameters imply, base R"
  covers <- c("multilpa()", "simulate.multilpa_three_level()")
  # Four standard errors of each simulated share or moment, fixed before the run.
  compare <- function(actual, expected, error, quantity) {
    invisible(lapply(seq_along(actual), \(i) {
      expect_reference(actual[[i]], expected[[i]], reference = closed, covers = covers,
                       quantity = sprintf("%s, %s", quantity, names(actual)[[i]]),
                       tolerance = 4 * error[[i]],
                       note = "Four standard errors of the simulated value, fixed before the run.")
    }))
  }
  share <- function(classes, n_classes) {
    stats::setNames(tabulate(classes, n_classes) / length(classes), sprintf("class %d", seq_len(n_classes)))
  }
  binomial <- function(probability, n) sqrt(probability * (1 - probability) / n)
  clusters <- drawn[!duplicated(drawn$cluster), ]
  compare(share(clusters$true_cluster_class, 2L), p$omega, binomial(p$omega, nrow(clusters)),
          "share of the clusters in a cluster class")
  groups <- drawn[!duplicated(paste(drawn$cluster, drawn$group)), ]
  invisible(lapply(1:2, \(m) {
    of_class <- groups$true_group_class[groups$true_cluster_class == m]
    compare(share(of_class, 2L), p$tau[m, ], binomial(p$tau[m, ], length(of_class)),
            sprintf("share of the groups in a group class, cluster class %d", m))
  }))
  invisible(lapply(1:2, \(h) {
    of_class <- drawn$true_class[drawn$true_group_class == h]
    compare(share(of_class, 2L), p$pi[h, ], binomial(p$pi[h, ], length(of_class)),
            sprintf("share of the rows in a profile, group class %d", h))
  }))
  invisible(lapply(1:2, \(k) {
    rows <- drawn[drawn$true_class == k, ]
    compare(stats::setNames(colMeans(rows[p$continuous]), p$continuous), p$means[k, ],
            sqrt(p$variances[k, ] / nrow(rows)), sprintf("mean of the rows of profile %d", k))
    compare(stats::setNames(vapply(rows[p$continuous], stats::var, numeric(1)), p$continuous),
            p$variances[k, ], p$variances[k, ] * sqrt(2 / (nrow(rows) - 1)),
            sprintf("variance of the rows of profile %d", k))
  }))
})
