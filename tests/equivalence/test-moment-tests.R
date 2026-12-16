# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Skewness and kurtosis of profile models (INF-08): get_moment_residuals()
# against Mplus TECH12, goodness_of_fit() against Mplus TECH13.
# fixtures/moment-tests-mplus.json holds the full Mplus 9.1.1 runs of
# equivalence/moment-tests, whose README fixes the definitions and tolerances.

mplus <- reference_fixture("fixtures/moment-tests-mplus.json")
quiet <- function(expr) suppressMessages(expr)
f3 <- utils::read.csv(reference_data(file.path("data", "fit-statistics", "f3.csv")))
ex7_10 <- utils::read.table(reference_data(file.path("data", "fit-statistics", "ex7.10.dat")))
ex7_10 <- stats::setNames(ex7_10[1:4], paste0("y", 1:4))
fit_profiles <- function(data, n_profiles) {
  quiet(lpa(data, vars = paste0("y", 1:4), n_profiles = n_profiles, model = "VVI", seed = 1,
            n_starts = 20, tol = 1e-12))
}
fits <- list(m3 = fit_profiles(f3, 2), ug7_10 = fit_profiles(ex7_10, 2), m3_one = fit_profiles(f3, 1))

test_that("get_moment_residuals() matches the mixed skewness and kurtosis of Mplus TECH12", {
  for (case in names(fits)) {
    ours <- as.data.frame(get_moment_residuals(fits[[case]]))
    ours <- subset(ours, moment %in% c("skewness", "kurtosis"))
    ours$key <- paste(ours$moment, ours$indicator_1)
    expected <- mplus$tech12[mplus$tech12$case == case, ]
    expected$key <- paste(expected$moment, expected$indicator)
    expect_reference(ours[c("key", "observed")], expected[c("key", "observed")], reference = mplus,
                     covers = "get_moment_residuals()", tolerance = 0.0005, key = "key",
                     quantity = sprintf("observed skewness and kurtosis, %s", case))
    expect_reference(ours[c("key", "estimated")], expected[c("key", "estimated")], reference = mplus,
                     covers = "get_moment_residuals()", tolerance = 0.001, key = "key",
                     quantity = sprintf("skewness and kurtosis the mixture implies, %s", case))
  }
})

test_that("goodness_of_fit() matches the skewness and kurtosis tests of Mplus TECH13", {
  for (case in names(fits)) {
    fit <- fits[[case]]
    n <- nrow(fit$indicator_data)
    ours <- as.data.frame(goodness_of_fit(fit, iter = 1000, seed = 1))
    # Mplus's univariate tests have the variance with divisor n - 1.
    ratio <- (n - 1) / n
    to_mplus <- function(value) {
      ifelse(ours$level != "univariate", value,
             ifelse(ours$statistic == "skewness", value * ratio^1.5, (value + 3) * ratio^2 - 3))
    }
    ours$value <- to_mplus(ours$value)
    ours$mean <- to_mplus(ours$bootstrap_mean)
    key_of <- function(table) {
      paste(table$statistic, table$level, table$indicator_1, table$indicator_2)
    }
    ours$key <- key_of(ours)
    expected <- mplus$tech13[mplus$tech13$case == case, ]
    expected$key <- key_of(expected)
    expected <- expected[match(ours$key, expected$key), ]
    covers <- "goodness_of_fit()"
    expect_reference(ours[c("key", "value")], expected[c("key", "value")], reference = mplus,
                     covers = covers, tolerance = 0.0005, key = "key",
                     quantity = sprintf("multivariate, univariate and bivariate statistics, %s", case))
    # Monte Carlo on both sides: standardized by the reference's own error.
    standardized <- function(mean) mean / (expected$sd / sqrt(200))
    expect_reference(stats::setNames(standardized(ours$mean), ours$key),
                     stats::setNames(standardized(expected$mean), ours$key), reference = mplus,
                     covers = covers, tolerance = 5,
                     quantity = sprintf("mean over simulated samples, in standard errors, %s", case))
    expect_reference(stats::setNames(ours$bootstrap_sd / expected$sd, ours$key),
                     stats::setNames(rep(1, nrow(ours)), ours$key), reference = mplus,
                     covers = covers, tolerance = 0.35,
                     quantity = sprintf("standard deviation over simulated samples, ratio, %s", case))
    expect_reference(stats::setNames(ours$bootstrap_p, ours$key),
                     stats::setNames(expected$p_value, ours$key), reference = mplus,
                     covers = covers, tolerance = 0.2,
                     quantity = sprintf("two-sided p-values, %s", case))
  }
})
