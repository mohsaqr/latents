# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# mixture_regression()'s censored-normal and count families against Latent
# GOLD 6.1 on eleven simulated data sets: Tobit regressions censored below
# (native `continuous censored`, floor 0), above and on both sides
# (interval-censored, `censored upper=`), CNORM trajectories, Poisson and
# negative-binomial (`poisson overdispersed`) regressions, and zero-inflated
# Poisson and negative-binomial regressions and trajectories with one
# inflation probability (Latent GOLD's own zero class), an inflation
# covariate or an inflation probability per class (the mixture classes at the
# group level and the structural zero a record-level zero class). The kit,
# how each family maps and the tolerances, written before running:
# equivalence/latentgold-regression-families/README.md. Stored reference:
# fixtures/regression-families-latentgold.json, by
# fixtures/make-regression-families-latentgold.R.

latentgold_families <- reference_fixture("fixtures/regression-families-latentgold.json")

# The latents fit of one kit case, as its Latent GOLD syntax states it.
latentgold_family_fit <- function(case) {
  data <- utils::read.delim(reference_data(sprintf("data/latentgold-regression-%s.dat", case$case)),
                            na.strings = ".")
  arguments <- list(formula = stats::as.formula(case$formula), n_classes = case$classes, family = case$family,
                    n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  if (!is.na(case$censoring)) arguments$censoring <- case$censoring
  if (!is.na(case$variance)) arguments$variance <- case$variance
  if (!is.na(case$inflation)) arguments$inflation <- case$inflation
  if (!is.na(case$inflation_covariates)) {
    arguments$inflation_covariates <- stats::as.formula(paste("~", case$inflation_covariates))
  }
  if (isTRUE(case$trajectory)) {
    arguments <- c(arguments, list(data = data[c("id", "wave", "y")], id = "id", class_level = "group"))
  } else {
    arguments$data <- data[intersect(c("y", "x", "z"), names(data))]
  }
  fit <- do.call(mixture_regression, arguments)
  # z02 and z05 (zero-inflated NB): at tol = 1e-12 the EM stops up to 9.4e-6
  # (z02, a dispersion) and 4.8e-5 (z05, the class logit, s.e. 0.99) short
  # along directions in which the likelihood is flat to 1e-9, enough to cross
  # Latent GOLD's fourth decimal. polish() takes them to the maximum, where
  # they are Latent GOLD's full-precision estimates (writeparameters) within
  # 1e-8 (the kit's diagnose.R).
  if (case$case %in% c("z02", "z05")) fit <- polish(fit, tol = 1e-12)
  list(fit = fit, data = data)
}

# A function of latents' estimates with its delta-method error from vcov()
# (central differences).
latentgold_delta <- function(fit, f) {
  theta <- coef(fit)
  covariance <- vcov(fit)
  free <- names(theta)[is.finite(diag(covariance)[names(theta)])]
  gradient <- vapply(free, function(name) {
    up <- theta
    up[[name]] <- up[[name]] + 1e-6
    down <- theta
    down[[name]] <- down[[name]] - 1e-6
    (f(up) - f(down)) / 2e-6
  }, numeric(1))
  c(f(theta), sqrt(drop(crossprod(gradient, covariance[free, free] %*% gradient))))
}

# latents' value, with its error, for every number Latent GOLD printed in
# one case. Latent GOLD's mixture class k is latents' class at the same rank
# of the count or outcome intercept. Its class logits (dummy-first coding)
# are log P(k) / P(1); with its own zero class (class K + 1) the classes are
# (1 - p) pi_k and p, so the zero class's logit is logit(p) - log(pi_1); a
# record-level zero class's logit is latents' logit_inflation; a residual
# variance is sigma^2, a dispersion NB2's alpha.
latentgold_family_rows <- function(case_name) {
  case <- latentgold_families$cases[latentgold_families$cases$case == case_name, ]
  fitted <- latentgold_family_fit(case)
  fit <- fitted$fit
  theta <- coef(fit)
  printed <- latentgold_families$parameters[latentgold_families$parameters$case == case_name, ]
  sizes <- latentgold_families$sizes[latentgold_families$sizes$case == case_name, ]
  native_zero <- identical(case$lg, "native-zero")
  mixture <- if (identical(case$lg, "group-zero")) "GClass" else "Cluster"
  outcome <- if (identical(case$lg, "interval")) "ylow" else "y"
  classes <- seq_len(case$classes)
  theirs <- vapply(classes, function(k) {
    printed$coef[printed$lhs == outcome & printed$term == "1" & printed$by %in% sprintf("%s(%d)", mixture, k)]
  }, numeric(1))
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  ours <- coefficients[coefficients$term == "(Intercept)", ]
  pairing <- integer(case$classes)
  pairing[order(theirs)] <- as.integer(sub("class_", "", ours$class))[order(ours$estimate)]
  membership <- function(t) {
    logits <- c(0, vapply(classes[-1L], function(k) t[[sprintf("membership.class_%d.(Intercept)", k)]], 1))
    exp(logits - max(logits)) / sum(exp(logits - max(logits)))
  }
  class_number <- function(label) as.integer(sub(".*\\(([0-9]+)\\)$", "\\1", label))
  parameter_function <- function(row) {
    ours_k <- if (is.na(row$by)) 1L else pairing[[class_number(row$by)]]
    if (row$lhs == outcome && row$term != "variance") {
      name <- sprintf("coefficient.class_%d.%s", ours_k, if (row$term == "1") "(Intercept)" else row$term)
      return(function(t) t[[name]])
    }
    if (row$lhs == outcome) {
      stem <- if (identical(case$family, "censored_normal")) "log_sigma" else "log_dispersion"
      shared <- grep(paste0("^", stem, "[.]"), names(theta), value = TRUE)
      name <- if (length(shared) == 1L) shared else sprintf("%s.class_%d", stem, ours_k)
      power <- if (identical(case$family, "censored_normal")) 2 else 1
      return(function(t) exp(power * t[[name]]))
    }
    category <- class_number(row$lhs)
    if (startsWith(row$lhs, mixture) && !(native_zero && category == case$classes + 1L)) {
      return(function(t) log(membership(t)[[pairing[[category]]]] / membership(t)[[pairing[[1L]]]]))
    }
    if (native_zero) return(function(t) t[["logit_inflation.all"]] - log(membership(t)[[pairing[[1L]]]]))
    name <- if (row$term != "1") sprintf("logit_inflation.common.%s", row$term) else
      if (is.na(row$by)) "logit_inflation.all" else sprintf("logit_inflation.class_%d", ours_k)
    function(t) t[[name]]
  }
  # A record-level zero class's size: P(zero) averaged over the records.
  zero_share <- function(t) {
    if (identical(case$inflation, "varying")) {
      return(sum(membership(t) * stats::plogis(vapply(classes, function(k)
        t[[sprintf("logit_inflation.class_%d", k)]], 1))))
    }
    covariate <- case$inflation_covariates
    slope <- if (is.na(covariate)) 0 else t[[sprintf("logit_inflation.common.%s", covariate)]] * fitted$data[[covariate]]
    mean(stats::plogis(t[["logit_inflation.all"]] + slope))
  }
  size_function <- function(size) {
    if (size$latent == mixture && size$class <= case$classes) {
      return(function(t) {
        share <- membership(t)[[pairing[[size$class]]]]
        if (native_zero) (1 - stats::plogis(t[["logit_inflation.all"]])) * share else share
      })
    }
    if (native_zero) return(function(t) stats::plogis(t[["logit_inflation.all"]]))
    function(t) if (size$class == 2L) zero_share(t) else 1 - zero_share(t)
  }
  values <- function(rows, make) t(vapply(seq_len(nrow(rows)), function(i) latentgold_delta(fit, make(rows[i, ])),
                                         numeric(2)))
  parameter_values <- values(printed, parameter_function)
  size_values <- values(sizes, size_function)
  parameter_key <- sprintf("%s: %s <- %s%s", case_name, printed$lhs, printed$term,
                           ifelse(is.na(printed$by), "", paste(" |", printed$by)))
  size_key <- sprintf("%s: size %s(%d)", case_name, sizes$latent, sizes$class)
  reference_fit <- latentgold_families$fit[latentgold_families$fit$case == case_name, ]
  list(
    counts = data.frame(key = case_name, actual = attr(logLik(fit), "df"), expected = reference_fit$n_parameters),
    likelihood = data.frame(key = case_name, actual = as.numeric(logLik(fit)),
                            expected = reference_fit$log_likelihood),
    estimates = data.frame(key = c(parameter_key, size_key), actual = c(parameter_values[, 1L], size_values[, 1L]),
                           expected = c(printed$coef, sizes$size)),
    errors = data.frame(key = c(parameter_key, size_key), actual = c(parameter_values[, 2L], size_values[, 2L]),
                        expected = c(printed$se, sizes$se)))
}

latentgold_family_compare <- function(cases, label) {
  compared <- lapply(cases, latentgold_family_rows)
  bind <- function(part) do.call(rbind, lapply(compared, `[[`, part))
  side <- function(frame, column) data.frame(key = frame$key, value = frame[[column]])
  covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
  counts <- bind("counts")
  expect_reference(side(counts, "actual"), side(counts, "expected"), reference = latentgold_families,
                   covers = covers, quantity = sprintf("number of parameters, %s", label), tolerance = 0,
                   key = "key")
  # Latent GOLD prints four decimals: half a unit of the last one, declared
  # in the kit's README.md before any case was run.
  likelihood <- bind("likelihood")
  expect_reference(side(likelihood, "actual"), side(likelihood, "expected"), reference = latentgold_families,
                   covers = covers, quantity = sprintf("log likelihood, %s", label), tolerance = 5e-5,
                   key = "key")
  estimates <- bind("estimates")
  expect_reference(side(estimates, "actual"), side(estimates, "expected"), reference = latentgold_families,
                   covers = c("mixture_regression()", "coef.latents_mixture_regression()",
                              "get_results.latents_mixture_regression()"),
                   quantity = sprintf("every printed estimate and class size, %s", label), tolerance = 5e-5,
                   key = "key")
  errors <- bind("errors")
  expect_reference(side(errors, "actual"), side(errors, "expected"), reference = latentgold_families,
                   covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   quantity = sprintf("standard errors of the estimates and class sizes, %s", label),
                   tolerance = 5e-5, key = "key",
                   note = "Sizes and class logits that are functions of several latents parameters take their errors by the delta method from vcov().")
}

test_that("censored-normal mixtures below, above and on both sides, and CNORM trajectories, are Latent GOLD 6.1's", {
  latentgold_family_compare(c("c01", "c02", "c03", "c04"), "Latent GOLD censored-normal cases")
})

test_that("Poisson and negative-binomial mixture regressions are Latent GOLD 6.1's", {
  latentgold_family_compare(c("p01", "p02"), "Latent GOLD Poisson and negative-binomial cases")
})

test_that("zero-inflated Poisson and NB mixtures, with Latent GOLD's zero class or a record-level one, are Latent GOLD 6.1's", {
  latentgold_family_compare(c("z01", "z02", "z03", "z04", "z05"), "Latent GOLD zero-inflated cases")
})
