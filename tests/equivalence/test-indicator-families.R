# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Indicator families of lpa()/lca(): censored-normal (Tobit) indicators
# (`censored =`, `censoring =`), Poisson, negative-binomial and zero-inflated
# counts (`count_model =`), and cumulative logit/probit ordinal indicators
# (`ordinal_model = "cumulative"`, `link =`). References:
#
# - one profile: AER::tobit() censored below, above and on both sides;
#   pscl::zeroinfl() for zero-inflated Poisson and NB; MASS::glm.nb(); and
#   MASS::polr() with the logistic and probit links;
# - two profiles: flexmix's Poisson mixture, and a mixed censored / ZINB /
#   cumulative-probit likelihood written with pnorm(), dnorm(), dnbinom();
# - Mplus 9.1.1: the ten Demo models of equivalence/mplus-fixtures case 17
#   (two or more datasets per family and a mixed-type model) and User's
#   Guide ex7.11 (binary, censored, nominal and ZIP indicators, MLR), stored
#   in fixtures/indicator-families-mplus.json by
#   fixtures/make-indicator-families-mplus.R.

family_covers <- c("lpa()", "lca()", "multilpa()", "logLik.multilpa()", "coef.multilpa()",
                   "vcov.multilpa()")

one_indicator <- function(seed = 21, n = 700) {
  withr::with_seed(seed, {
    inflated <- stats::runif(n) < 0.25
    data.frame(y = pmin(pmax(stats::rnorm(n, 1, 1.3), 0), 3),
               zip = ifelse(inflated, 0, stats::rpois(n, 2.5)),
               zinb = ifelse(inflated, 0, stats::rnbinom(n, size = 1.5, mu = 3)),
               nb = stats::rnbinom(n, size = 2, mu = 2.2),
               o = cut(stats::rnorm(n), c(-Inf, -0.7, 0.2, 1, Inf), labels = FALSE))
  })
}

test_that("one censored profile is AER::tobit, censored below, above and on both sides", {
  skip_without_reference("AER")
  data <- one_indicator()
  invisible(lapply(c("below", "above", "both"), function(side) {
    fit <- lca(data, "y", 1, censored = "y", censoring = side, tol = 1e-14)
    reference <- AER::tobit(y ~ 1, data = data,
                            left = if (side == "above") -Inf else min(data$y),
                            right = if (side == "below") Inf else max(data$y))
    # Both maximise the same likelihood (EM at tol = 1e-14, survreg's Newton
    # to its own 1e-9): 1e-10 relative, fixed before the first run.
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "AER", covers = family_covers,
                     quantity = sprintf("log likelihood, one censored profile, %s", side),
                     tolerance = 1e-10, measure = "relative")
    estimates <- coef(fit)
    # One profile: its variance is the shared one.
    variance_name <- grep("^measurement[.]censored_variance[.]", names(estimates), value = TRUE)
    variance <- estimates[[variance_name]]
    expect_reference(c(estimates[["measurement.censored_mean.profile_1.y"]], log(sqrt(variance))),
                     c(unname(stats::coef(reference)), log(reference$scale)),
                     reference = "AER", covers = family_covers,
                     quantity = sprintf("mean and log sigma, one censored profile, %s", side),
                     tolerance = 1e-6, key = c("mean", "log sigma"))
    # The inverse observed information of both; latents' variance error
    # carried to log sigma (d log sigma / d variance = 1 / (2 variance)).
    errors <- sqrt(diag(vcov(fit)))
    expect_reference(c(errors[["measurement.censored_mean.profile_1.y"]],
                       errors[[variance_name]] / (2 * variance)),
                     unname(sqrt(diag(stats::vcov(reference)))),
                     reference = "AER", covers = family_covers,
                     quantity = sprintf("standard errors, one censored profile, %s", side),
                     tolerance = 1e-5, measure = "relative", key = c("mean", "log sigma"))
  }))
})

test_that("one zero-inflated profile is pscl::zeroinfl, Poisson and negative binomial", {
  skip_without_reference("pscl")
  data <- one_indicator()
  invisible(lapply(c(zip = "poisson", zinb = "negbin"), function(dist) {
    column <- if (identical(dist, "poisson")) "zip" else "zinb"
    model <- if (identical(dist, "poisson")) "zero_inflated_poisson" else
      "zero_inflated_negative_binomial"
    fit <- lca(data, column, 1, count = column, count_model = model, tol = 1e-14)
    reference <- pscl::zeroinfl(stats::as.formula(sprintf("%s ~ 1 | 1", column)), data = data,
                                dist = dist, control = pscl::zeroinfl.control(reltol = 1e-14))
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "pscl", covers = family_covers,
                     quantity = sprintf("log likelihood, one %s profile", model),
                     tolerance = 1e-10, measure = "relative")
    estimates <- coef(fit)
    name <- \(kind) sprintf("measurement.%s.profile_1.%s", kind, column)
    ours <- c(log(estimates[[name("count_mean")]]), stats::qlogis(estimates[[name("count_inflation")]]))
    theirs <- unname(stats::coef(reference))
    key <- c("log mean", "inflation logit")
    if (identical(dist, "negbin")) {
      ours <- c(ours, -log(estimates[[name("count_dispersion")]]))
      theirs <- c(theirs, log(reference$theta))
      key <- c(key, "log theta")
    }
    # zeroinfl's BFGS at reltol = 1e-14 and latents' EM at 1e-14.
    expect_reference(ours, theirs, reference = "pscl", covers = family_covers,
                     quantity = sprintf("coefficients, one %s profile", model),
                     tolerance = 1e-5, key = key)
    errors <- sqrt(diag(vcov(fit)))
    mean <- estimates[[name("count_mean")]]
    inflation <- estimates[[name("count_inflation")]]
    # zeroinfl's errors are optim()'s finite-difference Hessian: 1e-3
    # relative, the precision of that Hessian, fixed before the first run.
    expect_reference(c(errors[[name("count_mean")]] / mean,
                       errors[[name("count_inflation")]] / (inflation * (1 - inflation))),
                     unname(sqrt(diag(stats::vcov(reference)))[1:2]),
                     reference = "pscl", covers = family_covers,
                     quantity = sprintf("standard errors, one %s profile", model),
                     tolerance = 1e-3, measure = "relative", key = c("log mean", "inflation logit"))
  }))
})

test_that("one negative-binomial profile is MASS::glm.nb", {
  skip_without_reference("MASS")
  data <- one_indicator()
  fit <- lca(data, "nb", 1, count = "nb", count_model = "negative_binomial", tol = 1e-14)
  reference <- MASS::glm.nb(nb ~ 1, data = data, control = stats::glm.control(epsilon = 1e-14,
                                                                           maxit = 200))
  expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                   reference = "MASS", covers = family_covers,
                   quantity = "log likelihood, one negative-binomial profile",
                   tolerance = 1e-10, measure = "relative")
  estimates <- coef(fit)
  expect_reference(c(log(estimates[["measurement.count_mean.profile_1.nb"]]),
                     1 / estimates[["measurement.count_dispersion.profile_1.nb"]]),
                   c(unname(stats::coef(reference)), reference$theta),
                   reference = "MASS", covers = family_covers,
                   quantity = "log mean and theta = 1 / alpha, one negative-binomial profile",
                   tolerance = 1e-6, key = c("log mean", "theta"))
})

test_that("one cumulative ordinal profile is MASS::polr, logistic and probit", {
  skip_without_reference("MASS")
  data <- one_indicator()
  invisible(lapply(c(logit = "logistic", probit = "probit"), function(method) {
    link <- if (identical(method, "logistic")) "logit" else "probit"
    fit <- lca(data, "o", 1, ordinal = "o", ordinal_model = "cumulative", link = link,
               tol = 1e-14)
    reference <- MASS::polr(factor(o) ~ 1, data = data, method = method, Hess = TRUE,
                            control = list(reltol = 1e-14))
    expect_reference(fit$log_likelihood, as.numeric(stats::logLik(reference)),
                     reference = "MASS", covers = family_covers,
                     quantity = sprintf("log likelihood, one cumulative %s profile", link),
                     tolerance = 1e-10, measure = "relative")
    expect_reference(unname(fit$ordinal_intercepts$o), unname(reference$zeta),
                     reference = "MASS", covers = family_covers,
                     quantity = sprintf("thresholds, one cumulative %s profile", link),
                     tolerance = 1e-6, key = names(reference$zeta))
    # polr's errors come from optim()'s finite-difference Hessian in its
    # log-gap coordinates: 1e-3 relative, fixed before the first run.
    errors <- sqrt(diag(vcov(fit)))
    expect_reference(unname(errors[grep("ordinal_threshold", names(errors))]),
                     unname(sqrt(diag(stats::vcov(reference)))),
                     reference = "MASS", covers = family_covers,
                     quantity = sprintf("threshold standard errors, one cumulative %s profile", link),
                     tolerance = 1e-3, measure = "relative", key = names(reference$zeta))
  }))
})

test_that("a two-profile Poisson mixture is flexmix's", {
  skip_without_reference("flexmix")
  data <- withr::with_seed(23, {
    profile <- stats::rbinom(900, 1, 0.4) + 1
    data.frame(k = stats::rpois(900, c(1.5, 6)[profile]))
  })
  fit <- lca(data, "k", 2, count = "k", n_starts = 10, seed = 1, tol = 1e-14)
  reference <- withr::with_seed(1, flexmix::stepFlexmix(
    k ~ 1, data = data, k = 2, nrep = 5, verbose = FALSE,
    model = flexmix::FLXMRglm(family = "poisson"),
    control = list(tolerance = 1e-13, iter.max = 5000)))
  # Both EMs stop on a relative change in log likelihood (1e-14, 1e-13).
  expect_reference(fit$log_likelihood, reference@logLik,
                   reference = "flexmix", covers = family_covers,
                   quantity = "log likelihood, two Poisson profiles",
                   tolerance = 1e-9, measure = "relative")
  expect_reference(sort(unname(fit$count_means[, "k"])),
                   # One intercept per component: a named vector of log means.
                   sort(unname(exp(flexmix::parameters(reference)))),
                   reference = "flexmix", covers = family_covers,
                   quantity = "profile means, two Poisson profiles", tolerance = 1e-5,
                   key = c("smaller", "larger"))
})

test_that("two profiles of mixed families have the pnorm()/dnorm()/dnbinom() likelihood", {
  data <- withr::with_seed(25, {
    profile <- stats::rbinom(600, 1, 0.45) + 1
    inflated <- stats::runif(600) < c(0.3, 0.1)[profile]
    location <- c(-0.6, 0.7)[profile]
    data.frame(y = pmin(pmax(stats::rnorm(600, c(0.4, 1.8)[profile]), 0), 2.5),
               k = ifelse(inflated, 0, stats::rnbinom(600, size = 2, mu = c(2, 5)[profile])),
               o = 1 + (stats::rnorm(600, location) > -0.5) + (stats::rnorm(600, location) > 0.6))
  })
  fit <- lca(data, c("y", "k", "o"), 2, censored = "y", censoring = "both", count = "k",
             count_model = "zero_inflated_negative_binomial", ordinal = "o",
             ordinal_model = "cumulative", link = "probit", n_starts = 5, seed = 1, tol = 1e-12)
  lower <- min(data$y)
  upper <- max(data$y)
  density <- vapply(1:2, function(h) {
    mean <- fit$censored_means[h, "y"]
    sd <- sqrt(fit$censored_variances[h, "y"])
    censored <- ifelse(data$y <= lower, stats::pnorm((lower - mean) / sd),
                       ifelse(data$y >= upper, stats::pnorm((mean - upper) / sd),
                              stats::dnorm(data$y, mean, sd)))
    inflation <- fit$count_inflation[h, "k"]
    count <- inflation * (data$k == 0) + (1 - inflation) *
      stats::dnbinom(data$k, size = 1 / fit$count_dispersion[h, "k"], mu = fit$count_means[h, "k"])
    cuts <- c(-Inf, fit$ordinal_intercepts$o, Inf) - fit$ordinal_locations[h, "o"]
    ordinal <- stats::pnorm(cuts[data$o + 1]) - stats::pnorm(cuts[data$o])
    fit$profile_probabilities[[h]] * censored * count * ordinal
  }, numeric(nrow(data)))
  expect_reference(fit$log_likelihood, sum(log(rowSums(density))),
                   reference = paste("independent: censored, zero-inflated NB and cumulative probit",
                                     "mixture likelihood from stats::pnorm(), dnorm() and dnbinom()"),
                   covers = family_covers,
                   quantity = "log likelihood, two profiles of mixed families",
                   tolerance = 1e-10, measure = "relative")
})

mplus_families <- reference_fixture("fixtures/indicator-families-mplus.json")

# latents' fit of each Mplus model, as case 17 states it (tol = 1e-14: at
# 1e-12 the ZINB fit stopped 4.7e-9 short of Mplus's maximum on its flat
# surface, moving one SE across a printed digit).
mplus_family_fit <- function(model) {
  if (identical(model, "ex7.11")) {
    data <- stats::setNames(utils::read.table(reference_data("data/ex7.11.dat")),
                            c("u3", "y1", "u2", "u1", "c"))
    return(lca(data, c("u3", "y1", "u2", "u1"), 2, censored = "y1", count = "u3",
               count_model = "zero_inflated_poisson", n_starts = 20, seed = 1, tol = 1e-12,
               max_iter = 5000))
  }
  data <- stats::setNames(
    utils::read.table(reference_data("data/indicator-families.dat"), na.strings = "."),
    c("a_x", "a_lo", "a_hi", "b_x1", "b_x2", "b_lo", "c_x", "c_k", "d_x", "d_k1", "d_k2",
      "e_x", "e_k", "f_x", "f_k", "g_x", "g_k", "h_x", "h_o1", "h_o2", "i_x", "i_o1",
      "i_o2", "i_o3", "j_u", "j_y", "j_k", "j_o", "j_x"))
  fit <- function(columns, n_classes, ...) {
    rows <- data[stats::complete.cases(data[columns]), columns]
    lpa(rows, columns, n_classes, n_starts = 20, seed = 1, tol = 1e-14, max_iter = 5000, ...)
  }
  switch(model,
    censvar = fit(c("a_x", "a_lo", "a_hi"), 2, censored = c("a_lo", "a_hi"),
                  censoring = c(a_lo = "below", a_hi = "above")),
    censeq = fit(c("b_x1", "b_x2", "b_lo"), 3, censored = "b_lo", variance_model = "equal"),
    zip = fit(c("c_x", "c_k"), 2, count = "c_k", count_model = "zero_inflated_poisson"),
    zip2 = fit(c("d_x", "d_k1", "d_k2"), 2, count = c("d_k1", "d_k2"),
               count_model = "zero_inflated_poisson"),
    zinb = fit(c("e_x", "e_k"), 2, count = "e_k", count_model = "zero_inflated_negative_binomial"),
    poisson = fit(c("f_x", "f_k"), 2, count = "f_k"),
    nbequal = fit(c("g_x", "g_k"), 2, count = "g_k", count_model = "negative_binomial",
                  count_dispersion = "equal"),
    cumlogit = fit(c("h_x", "h_o1", "h_o2"), 2, ordinal = c("h_o1", "h_o2"),
                   ordinal_model = "cumulative"),
    cumprobit = fit(c("i_x", "i_o1", "i_o2", "i_o3"), 2, ordinal = c("i_o1", "i_o2", "i_o3"),
                    ordinal_model = "cumulative", link = "probit"),
    mixed = fit(c("j_u", "j_y", "j_k", "j_o", "j_x"), 2, categorical = "j_u", censored = "j_y",
                count = "j_k", count_model = "zero_inflated_poisson", ordinal = "j_o",
                ordinal_model = "cumulative"))
}

# Mplus's parameter of a latents profile, as a function of latents' natural
# coefficients: means and variances directly; a count's [u] is its log mean
# and [u#1] its inflation logit; a nominal item's [u#k] is
# log(P(k) / P(last)); a binary item's threshold is qlogis(P(first)); an
# ordinal indicator's class threshold k is shared threshold k minus the
# profile's location; Dispersion is latents' alpha.
mplus_family_quantity <- function(fit, header, param, profile) {
  coefficients <- names(coef(fit))
  variable <- tolower(sub("[#$].*$", "", param))
  pick <- function(kind) {
    found <- intersect(sprintf("measurement.%s.%s.%s", kind,
                               c(sprintf("profile_%d", profile), "shared"), variable),
                       coefficients)
    stopifnot("a latents coefficient for the Mplus row" = length(found) >= 1L)
    found[[1L]]
  }
  responses <- grep(sprintf("^measurement[.]response[.]profile_%d[.]%s:", profile, variable),
                    coefficients, value = TRUE)
  is_count <- variable %in% fit$count
  is_censored <- variable %in% fit$censored
  if (header == "Means" && grepl("#", param, fixed = TRUE)) {
    k <- as.integer(sub("^.*#", "", param))
    if (is_count) return(\(b) stats::qlogis(b[[pick("count_inflation")]]))
    return(\(b) log(b[[responses[[k]]]] / b[[responses[[length(responses)]]]]))
  }
  switch(header,
    Means = if (is_count) \(b) log(b[[pick("count_mean")]]) else
      \(b) b[[pick(if (is_censored) "censored_mean" else "mean")]],
    Variances = \(b) b[[pick(if (is_censored) "censored_variance" else "variance")]],
    Dispersion = \(b) b[[pick("count_dispersion")]],
    Thresholds = {
      k <- as.integer(sub("^.*\\$", "", param))
      if (variable %in% fit$ordinal) {
        thresholds <- grep(sprintf("^measurement[.]ordinal_threshold[.]shared[.]%s:", variable),
                           coefficients, value = TRUE)
        location <- sprintf("measurement.ordinal_location.profile_%d.%s", profile, variable)
        \(b) b[[thresholds[[k]]]] - (if (location %in% names(b)) b[[location]] else 0)
      } else {
        \(b) stats::qlogis(sum(vapply(responses[seq_len(k)], \(r) b[[r]], numeric(1))))
      }
    })
}

# latents' estimate and standard error of every stored Mplus row of a model,
# profiles paired with Mplus's classes by the permutation closest over every
# class-specific estimate. ex7.11 is MLR: latents' robust covariance times
# (n - 1) / n, Mplus's sandwich having no small-sample factor.
mplus_family_rows <- function(model) {
  fit <- mplus_family_fit(model)
  rows <- mplus_families$parameters[mplus_families$parameters$model == model, , drop = FALSE]
  b <- coef(fit)
  covariance <- if (identical(model, "ex7.11")) {
    vcov(fit, vcov_type = "robust") * (fit$n_observations - 1) / fit$n_observations
  } else {
    vcov(fit)
  }
  n_profiles <- fit$n_profiles
  orders <- if (n_profiles == 2L) list(1:2, 2:1) else
    list(1:3, c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L))
  quantity <- function(i, order) {
    if (is.na(rows$mplus_class[[i]])) {
      k <- as.integer(sub("^C#", "", rows$parameter[[i]]))
      share <- \(class) sprintf("profile.probability.profile_%d.group_class_1", order[[class]])
      return(\(b) log(b[[share(k)]] / b[[share(n_profiles)]]))
    }
    mplus_family_quantity(fit, rows$header[[i]], rows$parameter[[i]],
                          order[[rows$mplus_class[[i]]]])
  }
  distance <- vapply(orders, function(order) {
    sum(vapply(seq_len(nrow(rows)), \(i) (quantity(i, order)(b) - rows$estimate[[i]])^2,
               numeric(1)))
  }, numeric(1))
  order <- orders[[which.min(distance)]]
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    f <- quantity(i, order)
    gradient <- numDeriv::grad(\(theta) f(stats::setNames(theta, names(b))), unname(b))
    c(f(b), sqrt(drop(crossprod(gradient, covariance %*% gradient))))
  }, numeric(2)))
  key <- sprintf("%s: %s %s %s", model,
                 ifelse(is.na(rows$mplus_class), "overall", paste("class", rows$mplus_class)),
                 rows$header, rows$parameter)
  criteria <- get_results(fit, "information_criteria")
  list(fit = data.frame(model = model, log_likelihood = fit$log_likelihood,
                        n_parameters = fit$n_parameters, aic = criteria$aic,
                        bic = criteria$bic_individual, abic = criteria$sabic_individual),
       actual = data.frame(key = key, estimate = values[, 1L], se = values[, 2L]),
       expected = data.frame(key = key, estimate = rows$estimate, se = rows$se))
}

test_that("ten indicator-family models and UG ex7.11 are Mplus 9.1.1's", {
  skip_without_reference("numDeriv")
  models <- unique(mplus_families$fit$model)
  compared <- lapply(models, mplus_family_rows)
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  fit <- bind("fit")
  expected <- mplus_families$fit
  expect_reference(fit[c("model", "n_parameters")], expected[c("model", "n_parameters")],
                   reference = mplus_families, covers = family_covers,
                   quantity = "number of free parameters, indicator families", tolerance = 0,
                   key = "model")
  # Printed to three decimals: half a unit of the last digit, fixed before
  # the first run.
  invisible(lapply(c("log_likelihood", "aic", "bic", "abic"), function(statistic) {
    expect_reference(fit[c("model", statistic)], expected[c("model", statistic)],
                     reference = mplus_families, covers = family_covers,
                     quantity = sprintf("%s, indicator families", statistic), tolerance = 0.0005,
                     key = "model")
  }))
  expect_reference(bind("actual")[c("key", "estimate")], bind("expected")[c("key", "estimate")],
                   reference = mplus_families, covers = c(family_covers, "get_results()"),
                   quantity = paste("every class parameter and class logit (means, log means,",
                                    "inflation logits, variances, dispersions, thresholds)"),
                   tolerance = 0.0005, key = "key")
  expect_reference(bind("actual")[c("key", "se")], bind("expected")[c("key", "se")],
                   reference = mplus_families, covers = family_covers,
                   quantity = paste("standard errors (ML observed information; ex7.11 MLR),",
                                    "delta method for derived parameters"),
                   tolerance = 0.0005, key = "key")
})

latentgold_families <- reference_fixture("fixtures/indicator-families-latentgold.json")

# latents' fit of a Latent GOLD kit case, with the case's arguments.
latentgold_family_fit <- function(case) {
  row <- latentgold_families$fit[latentgold_families$fit$case == case, ]
  arguments <- lapply(jsonlite::fromJSON(row$arguments), \(v) if (is.list(v)) unlist(v) else v)
  data <- utils::read.delim(reference_data(sprintf("data/latentgold-indicator-families/%s.dat", case)),
                            na.strings = ".")
  do.call(lpa, c(list(data = data[arguments$vars], n_profiles = 2L, n_starts = 50L, seed = 1L,
                      tol = 1e-14, max_iter = 5000L), arguments))
}

test_that("censored, count, zero-inflated and cumulative-logit fits are Latent GOLD 6.1's", {
  cases <- setdiff(latentgold_families$fit$case, "g08")
  fits <- lapply(cases, latentgold_family_fit)
  expected <- latentgold_families$fit[match(cases, latentgold_families$fit$case), ]
  expect_reference(vapply(fits, `[[`, numeric(1), "n_parameters"), expected$n_parameters,
                   reference = latentgold_families, covers = family_covers,
                   quantity = "number of parameters, Latent GOLD indicator-family cases",
                   tolerance = 0, key = cases)
  # Printed to four decimals: half a unit of the last digit, declared in the
  # kit's README before the first run. The kit compares every parameter,
  # error, class size and category probability at the same tolerance.
  expect_reference(vapply(fits, `[[`, numeric(1), "log_likelihood"), expected$log_likelihood,
                   reference = latentgold_families, covers = family_covers,
                   quantity = "log likelihood, Latent GOLD indicator-family cases",
                   tolerance = 5e-5, key = cases)
})

test_that("the cumulative probit differs from Latent GOLD's by 1.9e-4 in log likelihood", {
  fit <- latentgold_family_fit("g08")
  expected <- latentgold_families$fit[latentgold_families$fit$case == "g08", ]
  expect_reference(fit$n_parameters, expected$n_parameters, reference = latentgold_families,
                   covers = family_covers,
                   quantity = "number of parameters, cumulative probit (Latent GOLD case g08)",
                   tolerance = 0)
  expect_known_difference(
    fit$log_likelihood, expected$log_likelihood, reference = latentgold_families,
    covers = family_covers, quantity = "log likelihood, cumulative probit (Latent GOLD case g08)",
    tolerance = 5e-5,
    reason = paste("Latent GOLD's best log likelihood is 1.9e-4 above the maximum of the exact",
                   "probit likelihood (pnorm()): latents' point is that maximum (BFGS from it",
                   "does not improve it), and Latent GOLD's printed estimates give -2346.04310",
                   "under the exact likelihood. latents' probit agrees with MASS::polr and with",
                   "Mplus's LINK = PROBIT (equivalence/latentgold-indicator-families, Findings)."),
    agrees_with = "the exact normal distribution function")
})
