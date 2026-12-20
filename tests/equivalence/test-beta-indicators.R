# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Beta-distributed indicators of a latent profile model, lpa(proportion = ):
# a proportion in (0, 1) with a mean and a precision in every profile,
# dbeta(y, mean * precision, (1 - mean) * precision) (ledger row GRO-21).
# Data (data/beta-<case>.csv, written by the kit equivalence/beta-indicators):
#   b1  simulated, one beta indicator, two classes, n = 600
#   b2  simulated, two beta indicators and one Gaussian, three classes, n = 900
#   b3  ReadingSkills accuracy (Smithson and Verkuilen 2006; betareg), n = 44
#   b4  GasolineYield yield (Prater 1956; betareg), n = 32
# References:
#   betareg 3.2        one class: betareg(y ~ 1) on b1, b3 and b4 (mean,
#                      precision, their errors, log likelihood); two classes:
#                      betamix(y ~ 1 | 1, k = 2) on b1, b3 and b4.
#   stats::nlminb()    b2 written from its definition with dbeta() and
#                      dnorm() and maximised from the generating values;
#                      stats::optimHess() for the standard errors.
#   recovery           the generating values of b1's design, 40 seeds.
# Tolerances: betareg one class 1e-6 (scaled);
# betamix 1e-6 on the log likelihood and 1e-4 on the estimates (its EM run
# to 1e-12). The definition 1e-6 on the log likelihood, 1e-4 (scaled) on the
# estimates and errors. Recovery: the mean of the estimates within four
# Monte Carlo standard errors of the generating value, and the coverage of
# the 95% Wald intervals at least 0.85 (40 seeds).

beta_covers <- c("lpa()", "get_results.multilpa()")
beta_data <- function(case) {
  utils::read.csv(reference_data(sprintf("data/beta-%s.csv", case)))
}
# One beta indicator named `y`.
single <- list(b1 = stats::setNames(beta_data("b1"), "y"),
               b3 = stats::setNames(beta_data("b3"), "y"),
               b4 = stats::setNames(beta_data("b4"), "y"))
beta_fit <- function(data, classes, ...) {
  lpa(data, "y", classes, proportion = "y", n_starts = 20L, seed = 1L, tol = 1e-14, ...)
}
# The proportion table of a fit, its classes in the order of their means.
by_mean <- function(fit) {
  table <- as.data.frame(get_results(fit, "proportion"))
  table[order(table$mean), ]
}

test_that("one class is betareg::betareg(y ~ 1)", {
  skip_without_reference("betareg")
  invisible(lapply(names(single), function(case) {
    data <- single[[case]]
    fit <- beta_fit(data, 1L)
    reference <- betareg::betareg(y ~ 1, data = data)
    mean <- stats::plogis(stats::coef(reference)[["(Intercept)"]])
    errors <- sqrt(diag(stats::vcov(reference)))
    ours <- by_mean(fit)
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "betareg", covers = "lpa()", tolerance = 1e-6,
                     quantity = sprintf("%s, one class: log likelihood", case))
    expect_reference(c(mean = ours$mean, precision = ours$precision),
                     c(mean = mean, precision = stats::coef(reference)[["(phi)"]]),
                     reference = "betareg", covers = beta_covers, tolerance = 1e-6,
                     measure = "scaled",
                     quantity = sprintf("%s, one class: mean and precision", case))
    # betareg's error of the logit of the mean, on the mean's scale.
    expect_reference(c(mean = ours$standard_error, precision = ours$precision_standard_error),
                     c(mean = mean * (1 - mean) * errors[["(Intercept)"]],
                       precision = errors[["(phi)"]]),
                     reference = "betareg", covers = beta_covers, tolerance = 1e-6,
                     measure = "scaled",
                     quantity = sprintf("%s, one class: errors of the mean and the precision",
                                        case))
  }))
})

test_that("two classes are betareg::betamix(y ~ 1 | 1, k = 2)", {
  skip_without_reference(c("betareg", "flexmix"))
  invisible(lapply(names(single), function(case) {
    data <- single[[case]]
    fit <- beta_fit(data, 2L)
    # betamix's EM from a split at the median, run to 1e-12.
    reference <- betareg::betamix(y ~ 1 | 1, data = data, k = 2,
                                  cluster = as.integer(data$y > stats::median(data$y)) + 1L,
                                  FLXcontrol = list(tolerance = 1e-12, iter.max = 5000L))
    coefficients <- stats::coef(reference)
    order <- order(coefficients[, "(Intercept)"])
    ours <- by_mean(fit)
    sizes <- as.data.frame(get_results(fit, "profile_probabilities"))
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "betareg", covers = "lpa()", tolerance = 1e-6,
                     quantity = sprintf("%s, two classes: log likelihood", case))
    expect_reference(
      c(mean = ours$mean, precision = ours$precision,
        size = sizes$probability[match(ours$profile, sizes$profile)]),
      c(mean = stats::plogis(coefficients[order, "(Intercept)"]),
        precision = exp(coefficients[order, "(phi)_(Intercept)"]),
        size = reference$flexmix@prior[order]) |> unname() |>
        stats::setNames(c("mean1", "mean2", "precision1", "precision2", "size1", "size2")),
      reference = "betareg", covers = beta_covers, tolerance = 1e-4, measure = "scaled",
      quantity = sprintf("%s, two classes: means, precisions and class sizes", case))
  }))
})

# b2 from its definition. theta: two class logits (class 3 the reference),
# then for each class the logit of the mean and the log precision of p1 and
# of p2, the mean and the log variance of x.
b2_truth <- list(shares = c(0.3, 0.45, 0.25),
                 mean = rbind(p1 = c(0.2, 0.5, 0.8), p2 = c(0.6, 0.3, 0.7)),
                 precision = rbind(p1 = c(20, 12, 30), p2 = c(10, 25, 15)),
                 x_mean = c(-1, 0.5, 2), x_sd = c(1, 0.7, 1.2))
b2_log_likelihood <- function(theta, data) {
  weights <- c(theta[1:2], 0)
  weights <- weights - log(sum(exp(weights)))
  joint <- vapply(1:3, function(k) {
    part <- theta[2L + 6L * (k - 1L) + 1:6]
    beta <- function(y, logit, log_precision) {
      stats::dbeta(y, stats::plogis(logit) * exp(log_precision),
                   stats::plogis(-logit) * exp(log_precision), log = TRUE)
    }
    weights[[k]] + beta(data$p1, part[[1L]], part[[2L]]) + beta(data$p2, part[[3L]], part[[4L]]) +
      stats::dnorm(data$x, part[[5L]], exp(part[[6L]] / 2), log = TRUE)
  }, numeric(nrow(data)))
  top <- apply(joint, 1L, max)
  sum(top + log(rowSums(exp(joint - top))))
}

test_that("two beta indicators and a Gaussian one are the maximum of the definition", {
  data <- beta_data("b2")
  fit <- lpa(data, c("p1", "p2", "x"), 3L, proportion = c("p1", "p2"), model = "VVI",
             n_starts = 20L, seed = 1L, tol = 1e-14)
  start <- c(log(b2_truth$shares[1:2] / b2_truth$shares[[3L]]),
             as.vector(rbind(stats::qlogis(b2_truth$mean["p1", ]), log(b2_truth$precision["p1", ]),
                             stats::qlogis(b2_truth$mean["p2", ]), log(b2_truth$precision["p2", ]),
                             b2_truth$x_mean, 2 * log(b2_truth$x_sd))))
  objective <- function(theta) -b2_log_likelihood(theta, data)
  optimum <- stats::nlminb(start, objective,
                           control = list(rel.tol = 1e-14, x.tol = 1e-12, iter.max = 5000L,
                                          eval.max = 10000L))
  reference <- "independent: stats::nlminb() on the model's definition (dbeta, dnorm)"
  expect_reference(as.integer(fit$n_parameters), length(optimum$par), reference = reference,
                   covers = "lpa()", tolerance = 0,
                   quantity = "b2: number of free parameters, the definition")
  expect_reference(fit$log_likelihood, -optimum$objective, reference = reference,
                   covers = "lpa()", tolerance = 1e-6,
                   quantity = "b2: log likelihood, the definition")
  covariance <- solve(stats::optimHess(optimum$par, objective))
  parts <- matrix(optimum$par[-(1:2)], 6L, 3L)
  errors <- matrix(sqrt(diag(covariance))[-(1:2)], 6L, 3L)
  # The definition's classes are the generating ones; latents' classes are
  # matched to them by the mean of p1 (0.2, 0.5, 0.8).
  table <- as.data.frame(get_results(fit, "proportion"))
  first <- table[table$indicator == "p1", ]
  theirs_order <- order(parts[1L, ])
  ours_order <- first$profile[order(first$mean)]
  ours <- function(indicator, column) {
    rows <- table[table$indicator == indicator, ]
    rows[[column]][match(ours_order, rows$profile)]
  }
  key <- sprintf("%s class %d", rep(c("p1", "p2"), each = 3L), 1:3)
  means <- stats::plogis(parts[c(1L, 3L), theirs_order])
  precisions <- exp(parts[c(2L, 4L), theirs_order])
  expect_reference(
    data.frame(key = key, mean = c(ours("p1", "mean"), ours("p2", "mean")),
               precision = c(ours("p1", "precision"), ours("p2", "precision"))),
    data.frame(key = key, mean = as.vector(t(means)), precision = as.vector(t(precisions))),
    reference = reference, covers = beta_covers, key = "key", tolerance = 1e-4,
    measure = "scaled", quantity = "b2: means and precisions, the definition")
  # Errors of the logit and of the log precision, on the natural scales.
  expect_reference(
    data.frame(key = key,
               mean_se = c(ours("p1", "standard_error"), ours("p2", "standard_error")),
               precision_se = c(ours("p1", "precision_standard_error"),
                                ours("p2", "precision_standard_error"))),
    data.frame(key = key,
               mean_se = as.vector(t(means * (1 - means) * errors[c(1L, 3L), theirs_order])),
               precision_se = as.vector(t(precisions * errors[c(2L, 4L), theirs_order]))),
    reference = reference, covers = beta_covers, key = "key", tolerance = 1e-4,
    measure = "scaled", quantity = "b2: errors of the means and precisions, the definition")
})

test_that("a two-class beta mixture recovers the values that generated the data", {
  truth <- c(mean1 = 0.2, mean2 = 0.7, precision1 = 15, precision2 = 25)
  seeds <- 500L + seq_len(40L)
  # One row per seed: the four estimates, then whether each 95% Wald interval
  # holds the generating value.
  runs <- t(vapply(seeds, function(seed) {
    set.seed(seed)
    n <- 600L
    second <- stats::rbinom(n, 1L, 0.6) == 1L
    data <- data.frame(y = stats::rbeta(n, ifelse(second, 0.7 * 25, 0.2 * 15),
                                        ifelse(second, 0.3 * 25, 0.8 * 15)))
    table <- by_mean(lpa(data, "y", 2L, proportion = "y", n_starts = 5L, seed = 1L,
                         tol = 1e-10))
    estimates <- c(table$mean, table$precision)
    errors <- c(table$standard_error, table$precision_standard_error)
    c(estimates, abs(estimates - truth) <= stats::qnorm(0.975) * errors)
  }, numeric(8)))
  estimates <- runs[, 1:4]
  monte_carlo_error <- apply(estimates, 2L, stats::sd) / sqrt(length(seeds))
  reference <- "independent: recovery of the parameters of a beta mixture drawn in base R"
  invisible(lapply(seq_along(truth), function(at) {
    expect_reference(mean(estimates[, at]), truth[[at]], reference = reference,
                     covers = beta_covers, tolerance = 4 * monte_carlo_error[[at]],
                     quantity = sprintf("mean of the estimates over 40 seeds, n = 600: %s",
                                        names(truth)[[at]]),
                     note = paste("Four Monte Carlo standard errors of the mean of the",
                                  "estimates; fixed before the run."))
  }))
  coverage <- stats::setNames(colMeans(runs[, 5:8]), names(truth))
  expect_true(all(coverage >= 0.85), info = paste(format(coverage), collapse = " "))
})
