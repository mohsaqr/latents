# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Direct effects that differ by class and direct effects on ordinal and count
# indicators: `direct_effects = list("u ~ z" = "varying")` and an effect named
# on an `ordinal =` or `count =` indicator (R/direct-effects.R,
# R/direct-categorical.R, R/direct-location.R; ledger rows LCA-08, LCA-09,
# REG-12). References:
#   Mplus 9.1.1 Demo   the kits equivalence/direct-effects-varying (v1 v2 v3:
#                      `%c#k% u ON z`, `%c#k% y ON z`) and
#                      equivalence/direct-effects-ordinal-count (o1 o3 o4 p1
#                      p2 n1 z1: CATEGORICAL and COUNT `u ON z`, the
#                      cumulative thresholds shared by MODEL CONSTRAINT), ML
#                      with the observed information and MLR,
#                      fixtures/direct-effects-m3-mplus.json.
#   Latent GOLD 6.1    v1 v2 v3 o1 o2 o3 o4 p1 p2 n1 (`y <- 1 + Cluster + z |
#                      Cluster`; o2 is the adjacent-category `ordinal`, which
#                      Mplus has no form of), fixtures/direct-effects-m3-latentgold.json.
#   MoEClust 1.6       the expert network `expert = ~ z` of a Gaussian
#                      mixture of experts, over six covariance structures.
#   stats, MASS, VGAM, pscl
#                      one-class reductions: glm(poisson), MASS::polr()
#                      (cumulative logit and probit), VGAM::vglm(acat())
#                      (adjacent categories), MASS::glm.nb(), pscl::zeroinfl()
#                      (an effect on the count part only).
#   stats::nlminb()    two models written from their definition (p2: Poisson
#                      effect by class; o1: cumulative logit), and
#                      stats::optimHess() for the standard errors.
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, Latent GOLD four) plus 1e-6 of the value; parameter counts
# exactly. Mplus's MLR errors against latents' robust errors times
# sqrt((n - 1) / n) (Mplus's sandwich has no CR1 factor); ML and Latent GOLD
# errors against the observed information. Classes of a class-varying effect
# are matched to the reference's by the order that brings the effects
# closest (two classes, effects of opposite sign or far apart in every case).
# MoEClust where its EM stops (1e-8 on the log likelihood). One-class
# reductions 1e-6 on the estimates and errors (each program's own
# convergence); the definition 1e-6 on the log likelihood, 1e-4 on the
# estimates and errors.

mplus <- reference_fixture("fixtures/direct-effects-m3-mplus.json")
latentgold <- reference_fixture("fixtures/direct-effects-m3-latentgold.json")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/direct-m3-%s.csv", name)))
}

items <- c("a", "b", "d")
# Each case: its data file and the latents call.
cases <- list(
  v1 = list(data = "v1", fit = function(data) {
    lca(data, c(items, "u"), 2, direct_effects = list("u ~ z" = "varying"),
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  v2 = list(data = "v2", fit = function(data) {
    lpa(data, c("y1", "y2", "y3"), 2, model = "VVI",
        direct_effects = list("y1 ~ z" = "equal", "y3 ~ z" = "varying"),
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  v3 = list(data = "v3", fit = function(data) {
    lpa(data, c("y1", "y2"), 2, model = "VVV",
        direct_effects = list("y1 ~ z" = "varying", "y2 ~ z" = "varying"),
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  o1 = list(data = "o", fit = function(data) {
    lca(data, c(items, "o"), 2, ordinal = "o", ordinal_model = "cumulative",
        direct_effects = "o ~ z", n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  o2 = list(data = "o", fit = function(data) {
    lca(data, c(items, "o"), 2, ordinal = "o", direct_effects = "o ~ z",
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  o3 = list(data = "o", fit = function(data) {
    lca(data, c(items, "o"), 2, ordinal = "o", ordinal_model = "cumulative",
        link = "probit", direct_effects = "o ~ z", n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  o4 = list(data = "o4", fit = function(data) {
    lca(data, c(items, "o"), 2, ordinal = "o", ordinal_model = "cumulative",
        direct_effects = list("o ~ z" = "varying"), n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  p1 = list(data = "p1", fit = function(data) {
    lca(data, c(items, "k"), 2, count = "k", direct_effects = "k ~ z",
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  p2 = list(data = "p2", fit = function(data) {
    lca(data, c(items, "k"), 2, count = "k", direct_effects = list("k ~ z" = "varying"),
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  n1 = list(data = "n1", fit = function(data) {
    lca(data, c(items, "k"), 2, count = "k", count_model = "negative_binomial",
        count_dispersion = "equal", direct_effects = "k ~ z",
        n_starts = 20L, seed = 1L, tol = 1e-12)
  }),
  z1 = list(data = "z1", fit = function(data) {
    lca(data, c(items, "k"), 2, count = "k", count_model = "zero_inflated_poisson",
        direct_effects = "k ~ z", n_starts = 20L, seed = 1L, tol = 1e-12)
  }))
fits <- lapply(cases, function(case) case$fit(read_case(case$data)))

covers <- c("lpa()", "lca()", "parameter_inference.multilpa()")

# latents' effects of z in the reference's rows: class NA for a shared effect.
# A class-varying effect's classes are put in the reference's order, the one
# of the two orders that brings the estimates closest.
latents_effects <- function(fit, rows, vcov_type, scale = 1) {
  inference <- parameter_inference(fit, vcov_type = vcov_type)
  inference <- inference[inference$parameter == "direct_effect", ]
  indicator <- sub(":z$", "", inference$term)
  by_class <- grepl("^profile_[0-9]+", inference$outcome)
  class <- rep(NA_integer_, nrow(inference))
  class[by_class] <- as.integer(sub("^profile_([0-9]+).*$", "\\1", inference$outcome[by_class]))
  pick <- function(row, order) {
    at <- indicator == rows$indicator[[row]] &
      (if (is.na(rows$class[[row]])) is.na(class) else class %in% order[[rows$class[[row]]]])
    stopifnot("one inference row per reference row" = sum(at) == 1L)
    c(inference$estimate[at], scale * inference$standard_error[at])
  }
  orders <- list(c(1L, 2L), c(2L, 1L))
  candidates <- lapply(orders, function(order) {
    t(vapply(seq_len(nrow(rows)), pick, numeric(2), order = order))
  })
  gaps <- vapply(candidates, function(values) max(abs(values[, 1L] - rows$estimate)), numeric(1))
  values <- candidates[[which.min(gaps)]]
  data.frame(key = sprintf("%s class %s", rows$indicator, rows$class),
             estimate = values[, 1L], se = values[, 2L])
}

compare_case <- function(fixture, program, case, estimator, digits) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case & fixture$fit$estimator == estimator, ]
  rows <- fixture$effects[fixture$effects$case == case & fixture$effects$estimator == estimator, ]
  label <- sprintf("%s %s (%s)", program, case, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  n <- fit$n_observations
  robust <- identical(estimator, "MLR")
  ours <- latents_effects(fit, rows, if (robust) "robust" else "observed",
                          if (robust) sqrt((n - 1) / n) else 1)
  tolerance <- 0.5 * 10^-digits + 1e-6 * max(abs(rows$estimate))
  expect_reference(ours[c("key", "estimate")], data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers,
                   quantity = sprintf("direct effects, %s", label), tolerance = tolerance,
                   key = "key")
  expect_reference(ours[c("key", "se")], data.frame(key = ours$key, se = rows$se),
                   reference = fixture, covers = covers,
                   quantity = sprintf("direct-effect standard errors, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6, key = "key")
}

mplus_cases <- c("v1", "v2", "v3", "o1", "o3", "o4", "p1", "p2", "n1", "z1")
latentgold_cases <- c("v1", "v2", "v3", "o1", "o2", "o3", "o4", "p1", "p2", "n1")

test_that("direct effects by class and on ordinal and count indicators are Mplus 9.1.1's (ML)", {
  invisible(lapply(mplus_cases, function(case) compare_case(mplus, "Mplus", case, "ML", 3L)))
})

test_that("their robust errors are Mplus 9.1.1's MLR errors", {
  invisible(lapply(mplus_cases, function(case) compare_case(mplus, "Mplus", case, "MLR", 3L)))
})

test_that("direct effects by class and on ordinal and count indicators are Latent GOLD 6.1's", {
  invisible(lapply(latentgold_cases, function(case) {
    compare_case(latentgold, "Latent GOLD", case, "ML", 4L)
  }))
})

test_that("class-varying effects on every continuous indicator are MoEClust's expert network", {
  skip_if_not_installed("MoEClust")
  data <- read_case("v3")
  invisible(lapply(c("VVV", "EEE", "VVI", "EEI", "VEV", "EII"), function(structure) {
    fit <- lpa(data, c("y1", "y2"), 2, model = structure,
               direct_effects = list("y1 ~ z" = "varying", "y2 ~ z" = "varying"),
               n_starts = 20L, seed = 1L, tol = 1e-12)
    reference <- MoEClust::MoE_clust(data[c("y1", "y2")], G = 2, expert = ~ z,
                                     network.data = data, modelNames = structure,
                                     control = MoEClust::MoE_control(tol = c(1e-12, 1e-12, 1e-12),
                                                                     itmax = c(5000L, 1000L, 1000L),
                                                                     verbose = FALSE))
    expect_reference(fit$log_likelihood, utils::tail(reference$loglik, 1L),
                     reference = "MoEClust", covers = "lpa()", tolerance = 1e-8,
                     quantity = sprintf("v3 log likelihood, %s expert network", structure))
    expect_reference(as.integer(fit$n_parameters), as.integer(reference$df),
                     reference = "MoEClust", covers = "lpa()", tolerance = 0,
                     quantity = sprintf("v3 free parameters, %s expert network", structure))
  }))
})

test_that("one class: the effects are those of glm, polr, vglm(acat), glm.nb and zeroinfl", {
  skip_if_not_installed("MASS")
  one <- function(data, indicator, ...) {
    fit <- lca(data, indicator, 1, direct_effects = sprintf("%s ~ z", indicator),
               n_starts = 1L, seed = 1L, tol = 1e-12, ...)
    inference <- parameter_inference(fit)
    inference[inference$parameter == "direct_effect", c("estimate", "standard_error")]
  }
  compare <- function(ours, estimate, error, reference, what) {
    expect_reference(unlist(ours, use.names = FALSE), c(estimate, error),
                     reference = reference, covers = c("lca()", "parameter_inference.multilpa()"),
                     tolerance = 1e-6, measure = "scaled",
                     quantity = sprintf("one-class effect and its error, %s", what))
  }
  counts <- read_case("p1")
  poisson <- stats::glm(k ~ z, family = stats::poisson, data = counts)
  compare(one(counts, "k", count = "k"), stats::coef(poisson)[["z"]],
          sqrt(stats::vcov(poisson)["z", "z"]), "stats", "Poisson against glm()")
  ordinal <- transform(read_case("o"), o_factor = factor(o, ordered = TRUE))
  invisible(lapply(c("logit", "probit"), function(link) {
    # polr()'s BFGS stops at reltol 1e-8 by default, 2.5e-6 short on the slope.
    polr <- MASS::polr(o_factor ~ z, data = ordinal, Hess = TRUE,
                       method = c(logit = "logistic", probit = "probit")[[link]],
                       control = list(reltol = 1e-15, maxit = 1000L))
    compare(one(ordinal, "o", ordinal = "o", ordinal_model = "cumulative", link = link),
            stats::coef(polr)[["z"]], sqrt(stats::vcov(polr)["z", "z"]), "MASS",
            sprintf("cumulative %s against MASS::polr()", link))
  }))
  skip_if_not_installed("VGAM")
  acat <- VGAM::vglm(o_factor ~ z, family = VGAM::acat(parallel = TRUE), data = ordinal)
  compare(one(ordinal, "o", ordinal = "o"), VGAM::coef(acat)[["z"]],
          sqrt(VGAM::vcov(acat)["z", "z"]), "VGAM",
          "adjacent categories against VGAM::vglm(acat(parallel = TRUE))")
  overdispersed <- read_case("n1")
  nb <- MASS::glm.nb(k ~ z, data = overdispersed, control = stats::glm.control(epsilon = 1e-14,
                                                                                maxit = 100L))
  ours <- one(overdispersed, "k", count = "k", count_model = "negative_binomial")
  expect_reference(ours$estimate, stats::coef(nb)[["z"]], reference = "MASS",
                   covers = "lca()", tolerance = 1e-6, measure = "scaled",
                   quantity = "one-class effect, negative binomial against MASS::glm.nb()")
  # glm.nb()'s vcov() holds theta at its estimate; latents' error is from the
  # joint information of the slope, intercept and dispersion, which is the
  # Hessian of the negative-binomial likelihood in all three.
  negative_binomial <- function(theta) {
    -sum(stats::dnbinom(overdispersed$k, size = exp(theta[[3L]]),
                        mu = exp(theta[[1L]] + theta[[2L]] * overdispersed$z), log = TRUE))
  }
  joint <- stats::optimHess(c(stats::coef(nb), log(nb$theta)), negative_binomial)
  expect_reference(ours$standard_error, sqrt(diag(solve(joint)))[[2L]], reference = "stats",
                   covers = "parameter_inference.multilpa()", tolerance = 1e-5,
                   measure = "scaled",
                   quantity = "one-class error of the effect, negative binomial, joint Hessian")
  expect_known_difference(
    ours$standard_error, sqrt(stats::vcov(nb)["z", "z"]), reference = "MASS",
    covers = "parameter_inference.multilpa()", tolerance = 1e-6, measure = "scaled",
    quantity = "one-class error of the effect, negative binomial against MASS::glm.nb()",
    reason = paste("glm.nb()'s vcov() treats the dispersion theta as known; latents'",
                   "error is from the joint information, with the dispersion estimated."),
    agrees_with = "the Hessian of the negative-binomial likelihood in all three parameters")
  skip_if_not_installed("pscl")
  inflated <- read_case("z1")
  zip <- pscl::zeroinfl(k ~ z | 1, data = inflated, dist = "poisson")
  compare(one(inflated, "k", count = "k", count_model = "zero_inflated_poisson"),
          stats::coef(zip)[["count_z"]], sqrt(stats::vcov(zip)["count_z", "count_z"]), "pscl",
          "zero-inflated Poisson (count part) against pscl::zeroinfl(k ~ z | 1)")
})

# Two-class models written from their definition: three binary items with a
# probability by class, a class logit, and the indicator with the effect.
item_log_density <- function(data, logits) {
  # logits: 3 x 2, the logit of a 1 on each item in each class.
  vapply(1:2, function(k) {
    rowSums(vapply(seq_along(items), function(j) {
      stats::dbinom(data[[items[[j]]]], 1, stats::plogis(logits[j, k]), log = TRUE)
    }, numeric(nrow(data))))
  }, numeric(nrow(data)))
}
mixture_log_likelihood <- function(class_logit, log_density) {
  weights <- log(c(stats::plogis(class_logit), stats::plogis(-class_logit)))
  joint <- sweep(log_density, 2L, weights, `+`)
  top <- apply(joint, 1L, max)
  sum(top + log(rowSums(exp(joint - top))))
}
definition_check <- function(fit, loglik, start, slopes, label) {
  optimum <- stats::nlminb(start, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 2000L,
                                          eval.max = 4000L))
  expect_reference(fit$log_likelihood, -optimum$objective, reference = "stats",
                   covers = "lca()", tolerance = 1e-6,
                   quantity = sprintf("%s log likelihood, against a general optimizer of its definition", label))
  information <- stats::optimHess(optimum$par, function(theta) -loglik(theta))
  inference <- parameter_inference(fit)
  inference <- inference[inference$parameter == "direct_effect", ]
  ours <- sort(inference$estimate)
  reference <- optimum$par[slopes]
  order <- order(reference)
  expect_reference(ours, reference[order], reference = "stats", covers = "lca()",
                   tolerance = 1e-4,
                   quantity = sprintf("%s direct effects, against a general optimizer of its definition", label))
  expect_reference(inference$standard_error[order(inference$estimate)],
                   sqrt(diag(solve(information)))[slopes][order], reference = "stats",
                   covers = "parameter_inference.multilpa()", tolerance = 1e-4,
                   quantity = sprintf("%s direct-effect errors, against the Hessian of its definition", label))
}

test_that("a Poisson effect by class is the maximum of the model's definition", {
  data <- read_case("p2")
  # theta: class logit, 6 item logits, 2 log-mean intercepts, 2 slopes.
  loglik <- function(theta) {
    logits <- matrix(theta[2:7], 3L, 2L)
    count <- vapply(1:2, function(k) {
      stats::dpois(data$k, exp(theta[[7L + k]] + theta[[9L + k]] * data$z), log = TRUE)
    }, numeric(nrow(data)))
    mixture_log_likelihood(theta[[1L]], item_log_density(data, logits) + count)
  }
  start <- c(0, -1, -1, -1, 1, 1, 1, 0, 1, 0, 0)
  definition_check(fits[["p2"]], loglik, start, slopes = 10:11, label = "p2")
})

test_that("a cumulative-logit effect is the maximum of the model's definition", {
  data <- read_case("o")
  # theta: class logit, 6 item logits, first threshold, two log gaps, class 1's
  # location (class 2's is zero), the slope.
  loglik <- function(theta) {
    logits <- matrix(theta[2:7], 3L, 2L)
    thresholds <- cumsum(c(theta[[8L]], exp(theta[9:10])))
    ordinal <- vapply(1:2, function(k) {
      location <- (if (k == 1L) theta[[11L]] else 0) + theta[[12L]] * data$z
      upper <- c(stats::plogis(outer(-location, thresholds, `+`)), rep(1, nrow(data)))
      cumulative <- cbind(0, matrix(upper, nrow(data)))
      log(cumulative[cbind(seq_len(nrow(data)), data$o + 1L)] -
            cumulative[cbind(seq_len(nrow(data)), data$o)])
    }, numeric(nrow(data)))
    mixture_log_likelihood(theta[[1L]], item_log_density(data, logits) + ordinal)
  }
  start <- c(0, -1, -1, -1, 1, 1, 1, -1, 0, 0, -1, 0)
  definition_check(fits[["o1"]], loglik, start, slopes = 12L, label = "o1")
})
