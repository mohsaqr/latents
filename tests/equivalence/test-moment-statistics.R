# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The skewness and kurtosis statistics of goodness_of_fit() for a profile
# model (test-moment-tests.R holds the Mplus TECH13 comparison). Here:
#   independent code   Mardia's (1970) b1p and b2p as the double sum of their
#                      definition, and the univariate skewness and excess
#                      kurtosis from the central moments with divisor n;
#   psych              mardia() for all indicators and for each pair, skew()
#                      and kurtosi() of type 1 for each indicator;
#   published          the exact expectations of the statistics in normal
#                      samples (Mardia 1970, 1974), against the mean over the
#                      samples goodness_of_fit() draws from a one-class fit.
# Three datasets: f3 (4 indicators, n = 500), User's Guide example 7.10 (4
# indicators, n = 500) and a skewed sample drawn here (3 indicators, n = 300).
# The statistics are those of the data, so the number of profiles of the fit
# does not enter them.

quiet <- function(expr) suppressMessages(expr)
f3 <- utils::read.csv(reference_data(file.path("data", "fit-statistics", "f3.csv")))
ex7_10 <- utils::read.table(reference_data(file.path("data", "fit-statistics", "ex7.10.dat")))
ex7_10 <- stats::setNames(ex7_10[1:4], paste0("y", 1:4))
skewed_sample <- function(seed = 20261219, n = 300L) {
  set.seed(seed)
  common <- stats::rexp(n)
  data.frame(y1 = common + stats::rnorm(n), y2 = 0.5 * common + stats::rexp(n),
             y3 = stats::rt(n, 6) - 0.3 * common)
}
moment_data <- list(f3 = f3[paste0("y", 1:4)], ug7_10 = ex7_10, skewed = skewed_sample())
moment_fits <- lapply(moment_data, \(data) {
  quiet(lpa(data, vars = names(data), n_profiles = 2, model = "VVI", seed = 1, n_starts = 20,
            tol = 1e-12))
})
statistic_key <- function(table) {
  paste(table$statistic, table$level, table$indicator_1, table$indicator_2)
}

# Mardia (1970), equations 2.2 and 3.1 with the maximum-likelihood covariance
# (divisor n): b1p = sum_ij g_ij^3 / n^2, b2p = sum_i g_ii^2 / n,
# g_ij = (x_i - mean)' S^-1 (x_j - mean).
hand_mardia <- function(y) {
  n <- nrow(y)
  centred <- sweep(y, 2L, colMeans(y))
  g <- centred %*% solve(crossprod(centred) / n) %*% t(centred)
  c(skewness = sum(g^3) / n^2, kurtosis = sum(diag(g)^2) / n)
}
hand_univariate <- function(x) {
  moment <- \(power) mean((x - mean(x))^power)
  c(skewness = moment(3) / moment(2)^1.5, kurtosis = moment(4) / moment(2)^2 - 3)
}
# The table of goodness_of_fit() computed by `mardia` and `univariate`.
hand_table <- function(data, mardia, univariate) {
  y <- as.matrix(data)
  names <- colnames(y)
  pairs <- utils::combn(length(names), 2L)
  all <- mardia(y)
  each <- vapply(names, \(name) univariate(y[, name]), numeric(2L))
  paired <- vapply(seq_len(ncol(pairs)), \(j) mardia(y[, pairs[, j]]), numeric(2L))
  one <- function(statistic, row) {
    data.frame(statistic = statistic,
               level = c("multivariate", rep("univariate", length(names)),
                         rep("bivariate", ncol(pairs))),
               indicator_1 = c(NA, names, names[pairs[1L, ]]),
               indicator_2 = c(NA, rep(NA, length(names)), names[pairs[2L, ]]),
               value = unname(c(all[[row]], each[row, ], paired[row, ])))
  }
  table <- rbind(one("skewness", 1L), one("kurtosis", 2L))
  table$key <- statistic_key(table)
  table
}

test_that("goodness_of_fit() gives Mardia's statistics as their definition computes them", {
  invisible(lapply(names(moment_fits), \(case) {
    ours <- as.data.frame(goodness_of_fit(moment_fits[[case]]))
    ours$key <- statistic_key(ours)
    expected <- hand_table(moment_data[[case]], hand_mardia, hand_univariate)
    # One formula evaluated twice on the same data (a Cholesky factor here, an
    # explicit inverse and an n by n matrix there): rounding only.
    expect_reference(ours[c("key", "value")], expected[c("key", "value")], key = "key",
                     reference = paste("independent: Mardia (1970) skewness and kurtosis and the",
                                       "univariate moment ratios from their definitions, base R"),
                     covers = "goodness_of_fit()", tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("skewness and kurtosis statistics, %s", case))
  }))
})

test_that("goodness_of_fit() gives the statistics of psych::mardia(), skew() and kurtosi()", {
  skip_without_reference("psych")
  invisible(lapply(names(moment_fits), \(case) {
    ours <- as.data.frame(goodness_of_fit(moment_fits[[case]]))
    ours$key <- statistic_key(ours)
    # psych::mardia() standardises with the n - 1 covariance, Mardia (1970) and
    # goodness_of_fit() with the n one: the squared distances differ by the
    # factor (n - 1) / n, cubed in b1p and squared in b2p.
    psych_mardia <- function(y) {
      n <- nrow(y)
      result <- psych::mardia(y, plot = FALSE)
      c(result$b1p / ((n - 1) / n)^3, result$b2p / ((n - 1) / n)^2)
    }
    psych_univariate <- function(x) c(psych::skew(x, type = 1), psych::kurtosi(x, type = 1))
    expected <- hand_table(moment_data[[case]], psych_mardia, psych_univariate)
    # The same sums in another package; psych prints nothing rounded.
    expect_reference(ours[c("key", "value")], expected[c("key", "value")], key = "key",
                     reference = "psych", covers = "goodness_of_fit()", tolerance = 1e-10,
                     measure = "relative",
                     quantity = sprintf("skewness and kurtosis statistics, %s", case))
  }))
})

test_that("samples drawn from a one-class fit have the moments of Mardia's statistics", {
  # In samples of size n from a p-variate normal distribution (Mardia 1970,
  # section 3; 1974, equations 2.24 and 3.11)
  #   E b2p = p (p + 2) (n - 1) / (n + 1)
  #   E b1p = p (p + 2) ((n + 1) (p + 1) - 6) / ((n + 1) (n + 3)),
  # and both statistics are unchanged by any affine map of the data, so the
  # samples goodness_of_fit() draws from a one-class fit have exactly these
  # means whatever parameters each draw uses. For one indicator the signed
  # skewness has mean 0 and variance E b11 = 6 (n - 2) / ((n + 1) (n + 3)), and
  # the excess kurtosis has mean -6 / (n + 1).
  data <- moment_data$f3
  n <- nrow(data)
  iter <- 2000L
  fit <- quiet(lpa(data, vars = names(data), n_profiles = 1, model = "VVI", seed = 1,
                   tol = 1e-12))
  ours <- as.data.frame(goodness_of_fit(fit, iter = iter, seed = 20261219))
  expect_identical(unique(ours$n_valid), iter)
  ours$key <- statistic_key(ours)
  p <- ifelse(ours$level == "multivariate", ncol(data), ifelse(ours$level == "bivariate", 2, 1))
  expected_b1 <- p * (p + 2) * ((n + 1) * (p + 1) - 6) / ((n + 1) * (n + 3))
  expected_b2 <- p * (p + 2) * (n - 1) / (n + 1)
  expected <- ifelse(ours$statistic == "skewness",
                     ifelse(ours$level == "univariate", 0, expected_b1),
                     ifelse(ours$level == "univariate", expected_b2 - 3, expected_b2))
  reference <- "published: Mardia (1970, 1974), exact moments of b1p and b2p in normal samples"
  note <- sprintf(paste("Seeded Monte Carlo, %d samples of n = %d: both values are divided by the",
                        "standard error of the mean over the samples (their standard deviation",
                        "over sqrt(%d)), so the tolerance is four standard errors."), iter, n, iter)
  error <- ours$bootstrap_sd / sqrt(iter)
  expect_reference(stats::setNames(ours$bootstrap_mean / error, ours$key),
                   stats::setNames(expected / error, ours$key), reference = reference,
                   covers = "goodness_of_fit()", tolerance = 4, measure = "absolute", note = note,
                   quantity = "mean of the statistic over samples from a one-class fit, in standard errors")
  # The standard deviation of a signed univariate skewness; its own standard
  # error in 2000 near-normal draws is sd / sqrt(2 * 2000) = 1.6 % of it, and
  # four of them are the tolerance.
  univariate <- subset(ours, statistic == "skewness" & level == "univariate")
  expect_reference(stats::setNames(univariate$bootstrap_sd, univariate$key),
                   stats::setNames(rep(sqrt(6 * (n - 2) / ((n + 1) * (n + 3))), nrow(univariate)),
                                   univariate$key),
                   reference = reference, covers = "goodness_of_fit()",
                   tolerance = 4 / sqrt(2 * iter), measure = "relative",
                   quantity = "standard deviation of the univariate skewness over samples from a one-class fit")
})
