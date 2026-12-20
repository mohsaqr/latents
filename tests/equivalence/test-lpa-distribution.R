# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Latent profile models with non-normal profiles, lpa(distribution = ):
# multivariate t (Peel and McLachlan 2000) and multivariate skew-normal in the
# form y = location + skew |u| + e, u standard normal, e normal with the scale
# matrix (Cabral, Lachos and Prates 2012; the "restricted" skew-normal of
# Mplus). test-packages-lpa-distribution.R holds the densities and the fits
# against teigen, mixsmsn and sn. Here:
#   Mplus 9.1.1        TYPE = MIXTURE with DISTRIBUTION = TDIST and
#                      DISTRIBUTION = SKEWNORMAL, two datasets each (the second
#                      skew-normal one is not compared, see the block), full and
#                      diagonal scale matrices, degrees of freedom of each
#                      class or one for all, scale matrices of each class or
#                      one for all; fixtures/make-lpa-distribution-mplus.R.
#   independent code   the mixture likelihood written from the two densities'
#                      definitions in base R, at the reported estimates.
#   recovery           data drawn in base R from known parameters, three seeds
#                      for each distribution.
# Programs that do not fit these models: Latent GOLD 6.1 has normal, censored
# and truncated normal, gamma, beta and von Mises continuous indicators, no t
# and no skew-normal. lpa(distribution = "skew_t") is refused by the package
# itself, so Mplus DISTRIBUTION = SKEWT has nothing to be compared with.

distribution_vars <- c("a", "b", "c")
distribution_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("lpa-distribution-%s.csv", name))))
}
# The multivariate t log density, Peel and McLachlan (2000), equation 3.
hand_t_log <- function(y, mean, scale, df) {
  p <- ncol(y)
  distance <- stats::mahalanobis(y, mean, scale)
  lgamma((df + p) / 2) - lgamma(df / 2) - (p / 2) * log(pi * df) -
    as.numeric(determinant(scale, logarithm = TRUE)$modulus) / 2 -
    ((df + p) / 2) * log1p(distance / df)
}
# The skew-normal log density of y = location + skew |u| + e in closed form
# (Azzalini and Dalla Valle 1996, in the parameters of Cabral et al. 2012):
# 2 N(y; location, scale + skew skew') Phi(skew' Omega^-1 (y - location) /
# sqrt(1 - skew' Omega^-1 skew)), Omega = scale + skew skew'.
hand_sn_log <- function(y, location, skew, scale) {
  omega <- scale + tcrossprod(skew)
  solved <- solve(omega, skew)
  centred <- sweep(y, 2L, location)
  log(2) - (ncol(y) / 2) * log(2 * pi) -
    as.numeric(determinant(omega, logarithm = TRUE)$modulus) / 2 -
    stats::mahalanobis(y, location, omega) / 2 +
    stats::pnorm(drop(centred %*% solved) / sqrt(1 - sum(skew * solved)), log.p = TRUE)
}
# The same density from the definition alone, the half-normal u integrated out.
hand_sn_integral <- function(row, location, skew, scale) {
  inverse <- solve(scale)
  constant <- (2 * pi)^(-length(row) / 2) / sqrt(det(scale))
  integrand <- function(u) {
    vapply(u, \(value) {
      residual <- row - location - skew * value
      2 * stats::dnorm(value) * constant * exp(-0.5 * drop(t(residual) %*% inverse %*% residual))
    }, numeric(1))
  }
  stats::integrate(integrand, 0, Inf, rel.tol = 1e-10, subdivisions = 500L)$value
}
# Row by profile log densities times the profile probabilities, summed.
hand_mixture <- function(log_density, proportions) {
  joint <- sweep(exp(log_density), 2L, proportions, "*")
  list(log_likelihood = sum(log(rowSums(joint))), posteriors = joint / rowSums(joint))
}
# A fit's estimates from its public tables: per profile the location (the mean
# of a t profile), the scale matrix, the degrees of freedom or the skew.
fit_estimates <- function(fit, read = \(what) as.data.frame(fit, what = what)) {
  profiles <- read("profiles")
  cells <- read("covariances")
  sizes <- read("profile_probabilities")
  lapply(sizes$profile, \(k) {
    one <- profiles[profiles$profile == k, ]
    scale <- matrix(0, nrow(one), nrow(one), dimnames = list(one$variable, one$variable))
    block <- cells[cells$profile == k, ]
    scale[cbind(block$variable_1, block$variable_2)] <- block$scale
    scale[cbind(block$variable_2, block$variable_1)] <- block$scale
    list(proportion = sizes$probability[sizes$profile == k],
         location = if (is.null(one$location)) one$mean else one$location,
         scale = scale, df = if (is.null(one$df)) NA_real_ else one$df[[1L]], skew = one$skew)
  })
}

distribution_fits <- local({
  cache <- new.env()
  function(case) {
    key <- case$case
    if (is.null(cache[[key]])) {
      arguments <- c(list(data = distribution_data(case$data), vars = distribution_vars,
                          n_profiles = 2, distribution = case$distribution, n_starts = 10, seed = 1,
                          tol = 1e-12, max_iter = 10000, covariance_model = case$covariance_model,
                          variance_model = case$variance_model),
                     if (identical(case$df, "equal")) list(df = "equal"))
      cache[[key]] <- do.call(lpa, arguments)
    }
    cache[[key]]
  }
})

mplus <- reference_fixture("fixtures/lpa-distribution-mplus.json")
distribution_cases <- lapply(seq_len(nrow(mplus$cases)), \(row) as.list(mplus$cases[row, ]))

test_that("the reported log likelihood and posteriors follow from the estimates", {
  covers <- c("lpa()", "as.data.frame.latents_lpa_distribution()",
              "get_results.latents_lpa_distribution()")
  invisible(lapply(distribution_cases, \(case) {
    fit <- distribution_fits(case)
    y <- as.matrix(distribution_data(case$data)[distribution_vars])
    estimates <- fit_estimates(fit)
    log_density <- vapply(estimates, \(profile) {
      if (identical(case$distribution, "t")) hand_t_log(y, profile$location, profile$scale, profile$df) else
        hand_sn_log(y, profile$location, profile$skew, profile$scale)
    }, numeric(nrow(y)))
    hand <- hand_mixture(log_density, vapply(estimates, `[[`, numeric(1), "proportion"))
    reference <- if (identical(case$distribution, "t")) {
      "independent: t mixture likelihood from Peel and McLachlan (2000), base R"
    } else {
      "independent: skew-normal mixture likelihood from the closed-form density, base R"
    }
    # One likelihood evaluated twice at the same estimates: rounding only.
    expect_reference(as.numeric(logLik(fit)), hand$log_likelihood, reference = reference,
                     covers = c(covers, "logLik.latents_lpa_distribution()"), tolerance = 1e-10,
                     measure = "relative", quantity = sprintf("log likelihood at the estimates, %s", case$case))
    expect_reference(get_results(fit, "fit")$log_likelihood, hand$log_likelihood, reference = reference,
                     covers = covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood of the fit table, %s", case$case))
    posteriors <- as.data.frame(fit, what = "posteriors")
    # 1e-10 absolute: posteriors near zero carry no relative precision.
    expect_reference(posteriors$posterior, as.vector(hand$posteriors), reference = reference,
                     covers = covers, tolerance = 1e-10, measure = "absolute",
                     key = sprintf("row %d, profile %d", posteriors$row, posteriors$profile),
                     quantity = sprintf("posterior profile probabilities, %s", case$case))
  }))
})

test_that("the skew-normal log likelihood is that of the definition integrated numerically", {
  case <- Filter(\(case) identical(case$distribution, "skew_normal"), distribution_cases)[[1L]]
  fit <- distribution_fits(case)
  y <- as.matrix(distribution_data(case$data)[distribution_vars])
  estimates <- fit_estimates(fit)
  density <- vapply(estimates, \(profile) {
    apply(y, 1L, hand_sn_integral, location = profile$location, skew = profile$skew,
          scale = profile$scale)
  }, numeric(nrow(y)))
  hand <- hand_mixture(log(density), vapply(estimates, `[[`, numeric(1), "proportion"))
  # 1e-8: every density is a numerical integral (rel.tol = 1e-10).
  expect_reference(as.numeric(logLik(fit)), hand$log_likelihood,
                   reference = "independent: skew-normal mixture likelihood, y = location + skew |u| + e integrated with stats::integrate()",
                   covers = c("lpa()", "logLik.latents_lpa_distribution()"), tolerance = 1e-8,
                   measure = "relative", quantity = sprintf("log likelihood at the estimates, %s", case$case))
})

# One case against Mplus. `read` returns a table of the fit by its name, `label`
# starts the quantities (empty for the tables of as.data.frame()).
mplus_compare <- function(case, covers, read, label = "") {
  estimates <- fit_estimates(NULL, read)
  expected <- mplus$parameters[mplus$parameters$case == case$case, ]
  statistics <- mplus$fit[mplus$fit$case == case$case, ]
  # Mplus numbers its classes its own way: matched by the location of `a`.
  mplus_a <- expected[expected$parameter == "location" & expected$indicator == "a", ]
  ours_a <- vapply(estimates, \(profile) profile$location[[1L]], numeric(1))
  order <- vapply(mplus_a$estimate[order(mplus_a$class)], \(value) which.min(abs(ours_a - value)),
                  integer(1))
  expect_false(anyDuplicated(order) > 0L)
  ours <- do.call(rbind, lapply(seq_along(order), \(class) {
    profile <- estimates[[order[[class]]]]
    lower <- which(lower.tri(profile$scale, diag = TRUE), arr.ind = TRUE)
    rbind(
      data.frame(parameter = "location", class = class, indicator = distribution_vars,
                 indicator_2 = NA_character_, estimate = profile$location),
      data.frame(parameter = "scale", class = class, indicator = distribution_vars[lower[, "col"]],
                 indicator_2 = distribution_vars[lower[, "row"]], estimate = profile$scale[lower]),
      if (!is.null(profile$skew)) data.frame(parameter = "skew", class = class,
                                             indicator = distribution_vars,
                                             indicator_2 = NA_character_, estimate = profile$skew),
      if (!is.na(profile$df)) data.frame(parameter = "df", class = class, indicator = NA_character_,
                                         indicator_2 = NA_character_, estimate = profile$df),
      data.frame(parameter = "proportion", class = class, indicator = NA_character_,
                 indicator_2 = NA_character_, estimate = profile$proportion))
  }))
  key <- \(table) paste(table$parameter, table$class, ifelse(is.na(table$indicator), "", table$indicator),
                        ifelse(is.na(table$indicator_2), "", table$indicator_2))
  ours$key <- key(ours)
  expected$key <- key(expected)
  ours <- ours[ours$key %in% expected$key, ]
  table <- read("fit")
  # Mplus writes 8 significant digits to RESULTS: 5e-5 on a log likelihood of
  # about -1600. Both programs stop EM on the change of the likelihood; the
  # estimates then agree to about 1e-4 (a degree of freedom, whose likelihood
  # is flat, to 1e-3 of its size).
  expect_reference(table$log_likelihood, statistics$log_likelihood, reference = mplus,
                   covers = c(covers, if (identical(label, "")) "logLik.latents_lpa_distribution()"),
                   tolerance = 5e-5,
                   quantity = sprintf("%slog likelihood, %s", label, case$case))
  expect_reference(table$n_parameters, statistics$n_parameters, reference = mplus, covers = covers,
                   tolerance = 0, quantity = sprintf("%snumber of parameters, %s", label, case$case))
  expect_reference(table$bic, statistics$bic, reference = mplus, covers = covers, tolerance = 1e-4,
                   quantity = sprintf("%sBIC, %s", label, case$case))
  moments <- ours$parameter != "df"
  expect_reference(ours[moments, c("key", "estimate")],
                   expected[expected$parameter != "df", c("key", "estimate")], key = "key",
                   reference = mplus, covers = covers, tolerance = 1e-4,
                   quantity = sprintf("%slocations, scale matrices, skews and proportions, %s", label, case$case))
  if (any(!moments)) {
    expect_reference(ours[!moments, c("key", "estimate")],
                     expected[expected$parameter == "df", c("key", "estimate")], key = "key",
                     reference = mplus, covers = covers, tolerance = 1e-3, measure = "relative",
                     quantity = sprintf("%sdegrees of freedom, %s", label, case$case))
  }
}

test_that("t and skew-normal profile models agree with Mplus DISTRIBUTION = TDIST and SKEWNORMAL", {
  invisible(lapply(distribution_cases, \(case) {
    fit <- distribution_fits(case)
    mplus_compare(case, c("lpa()", "as.data.frame.latents_lpa_distribution()"),
                  \(what) as.data.frame(fit, what = what))
  }))
})

test_that("the tables of summary() agree with Mplus DISTRIBUTION = TDIST and SKEWNORMAL", {
  invisible(lapply(distribution_cases, \(case) {
    tables <- summary(distribution_fits(case))
    mplus_compare(case, "summary.latents_lpa_distribution()", \(what) as.data.frame(tables[[what]]),
                  label = "summary(): ")
  }))
})

# ---- recovery -----------------------------------------------------------------

# Standard errors from the definition: the inverse of the central-difference
# Hessian of `log_likelihood` at `theta`.
hand_errors <- function(log_likelihood, theta) {
  step <- 1e-4 * pmax(1, abs(theta))
  shifted <- function(i, j, a, b) {
    value <- theta
    value[[i]] <- value[[i]] + a * step[[i]]
    value[[j]] <- value[[j]] + b * step[[j]]
    log_likelihood(value)
  }
  cells <- which(upper.tri(diag(length(theta)), diag = TRUE), arr.ind = TRUE)
  second <- vapply(seq_len(nrow(cells)), \(cell) {
    i <- cells[cell, 1L]
    j <- cells[cell, 2L]
    (shifted(i, j, 1, 1) - shifted(i, j, 1, -1) - shifted(i, j, -1, 1) + shifted(i, j, -1, -1)) /
      (4 * step[[i]] * step[[j]])
  }, numeric(1))
  hessian <- matrix(0, length(theta), length(theta))
  hessian[cells] <- second
  hessian[cells[, 2:1, drop = FALSE]] <- second
  stats::setNames(sqrt(diag(solve(-hessian))), names(theta))
}
# Two profiles, three indicators, diagonal scale matrices. `theta`: the first
# profile's proportion, then per profile the locations, the scales, and the
# degrees of freedom (t) or the skews (skew-normal).
recovery_names <- function(distribution) {
  per_profile <- \(k) c(sprintf("location %d %s", k, distribution_vars),
                        sprintf("scale %d %s", k, distribution_vars),
                        if (identical(distribution, "t")) sprintf("df %d", k) else
                          sprintf("skew %d %s", k, distribution_vars))
  c("proportion 1", per_profile(1L), per_profile(2L))
}
recovery_log_likelihood <- function(distribution, y) {
  width <- if (identical(distribution, "t")) 7L else 9L
  function(theta) {
    log_density <- vapply(1:2, \(k) {
      part <- theta[1L + (k - 1L) * width + seq_len(width)]
      if (identical(distribution, "t")) hand_t_log(y, part[1:3], diag(part[4:6]), part[[7L]]) else
        hand_sn_log(y, part[1:3], part[7:9], diag(part[4:6]))
    }, numeric(nrow(y)))
    hand_mixture(log_density, c(theta[[1L]], 1 - theta[[1L]]))$log_likelihood
  }
}
fit_theta <- function(fit, distribution) {
  estimates <- fit_estimates(fit)
  per_profile <- \(profile) c(profile$location, diag(profile$scale),
                              if (identical(distribution, "t")) profile$df else profile$skew)
  stats::setNames(c(estimates[[1L]]$proportion, per_profile(estimates[[1L]]),
                    per_profile(estimates[[2L]])), recovery_names(distribution))
}
recovery_truth <- list(
  t = stats::setNames(c(0.45, c(0, 0, 0), c(1, 1.5, 0.8), 5, c(4, 3, -3), c(0.8, 1, 1.2), 8),
                      recovery_names("t")),
  skew_normal = stats::setNames(c(0.55, c(0, 0, 0), c(0.5, 0.6, 0.4), c(2, 1.5, -1.5),
                                  c(6, 5, -5), c(0.6, 0.5, 0.7), c(-1.5, 2, 1)),
                                recovery_names("skew_normal")))
draw_profiles <- function(distribution, seed, n) {
  truth <- recovery_truth[[distribution]]
  set.seed(seed)
  class <- 2L - (stats::runif(n) < truth[["proportion 1"]])
  value <- \(prefix) vapply(distribution_vars, \(name) {
    truth[sprintf("%s %d %s", prefix, class, name)]
  }, numeric(n))
  noise <- matrix(stats::rnorm(3L * n), n) * sqrt(value("scale"))
  y <- if (identical(distribution, "t")) {
    df <- truth[sprintf("df %d", class)]
    value("location") + noise / sqrt(stats::rchisq(n, df) / df)
  } else {
    value("location") + value("skew") * abs(stats::rnorm(n)) + noise
  }
  stats::setNames(as.data.frame(y), distribution_vars)
}

test_that("t and skew-normal profile models recover the parameters that generated the data", {
  n <- 3000L
  invisible(lapply(names(recovery_truth), \(distribution) {
    truth <- recovery_truth[[distribution]]
    invisible(lapply(c(401L, 402L, 403L), \(seed) {
      data <- draw_profiles(distribution, seed, n)
      fit <- lpa(data, distribution_vars, 2, distribution = distribution, n_starts = 5, seed = 1,
                 tol = 1e-10, max_iter = 5000)
      estimates <- fit_theta(fit, distribution)
      # The package reports no standard errors for these fits: they are taken
      # here from the Hessian of the independent likelihood at the estimates.
      errors <- hand_errors(recovery_log_likelihood(distribution, as.matrix(data)), estimates)
      invisible(lapply(names(truth), \(name) {
        expect_reference(estimates[[name]], truth[[name]],
                         reference = sprintf("independent: recovery of the parameters of a %s mixture drawn in base R",
                                             sub("_", "-", distribution)),
                         covers = c("lpa()", "as.data.frame.latents_lpa_distribution()"),
                         quantity = sprintf("%s profiles, n = %d, seed %d: %s", distribution, n, seed, name),
                         tolerance = 4 * errors[[name]], measure = "absolute",
                         note = paste("Four standard errors of the estimate, from the observed information of the",
                                      "independent likelihood (central differences); fixed before the run."))
      }))
    }))
  }))
})
