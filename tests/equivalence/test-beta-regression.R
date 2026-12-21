# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# A beta outcome in mixture regressions and group-based trajectory models,
# mixture_regression(family = "beta"): a proportion in (0, 1) with mean
# plogis(x' b_k) and precision phi_k in class k, dbeta(y, mean * phi,
# (1 - mean) * phi) (Ferrari and Cribari-Neto 2004; ledger row GRO-21).
# Data (data/beta-regression-<name>.csv, written by the kit
# equivalence/beta-regression):
#   r1  simulated, y ~ x, two classes of rows, n = 500
#   r2  simulated, y ~ time, 150 persons with 5 occasions, two classes of persons
#   r3  ReadingSkills (Smithson and Verkuilen 2006; betareg), accuracy ~ iq *
#       dyslexia, n = 44
#   r4  GasolineYield (Prater 1956; betareg), yield ~ temp / 100, the 10
#       batches of crude oil as persons, n = 32
# References:
#   betareg 3.2        one class: betareg() on r1, r3 and r4 (coefficients,
#                      precision, log likelihood; errors from its numerical
#                      Hessian, `hessian = TRUE`, since its default errors are
#                      from the expected information and latents' from the
#                      observed). Two classes: betamix() on r1 (rows) and, with
#                      `ID`, on r2 and r4 (persons), its EM run to 1e-12.
#   Latent GOLD 6.1    `dependent <y> beta` regressed on a predictor (the
#                      logit of the mean, a dispersion sigma^2 = 1 /
#                      precision), r1, r1e (r1 with a shared slope and a
#                      shared dispersion), r2 and r4 with `caseid`; the kit
#                      equivalence/beta-regression,
#                      fixtures/beta-regression-latentgold.json.
#   stats::nlminb()    r1, r1e, r1 with x in the class membership, and r2,
#                      written from the definition with dbeta() and maximised
#                      from the generating values; stats::optimHess() for the
#                      standard errors.
#   recovery           the generating values of r1's and r2's designs, 40
#                      seeds each.
# SAS PROC TRAJ (its BETA model) is not available here and is not a reference.
# Tolerances (the kit's README.md, fixed before the comparisons were run):
# Latent GOLD half a unit of its fourth printed decimal plus 1e-6 of the
# value, parameter counts exactly, latents' errors carried to Latent GOLD's
# scale by the delta method. betareg one class 1e-6 (scaled), its numerical
# errors 1e-3 (scaled); betamix 1e-6 on the log likelihood and 1e-4 on the
# estimates. The definition 1e-6 on the log likelihood, 1e-4 (scaled) on the
# estimates and errors. Recovery: the mean of the estimates within four Monte
# Carlo standard errors of the generating value, and the coverage of the 95%
# Wald intervals at least 0.85 (40 seeds).

regression_covers <- c("mixture_regression()", "coef.latents_mixture_regression()")
error_covers <- c("mixture_regression()", "vcov.latents_mixture_regression()")
likelihood_covers <- c("mixture_regression()", "logLik.latents_mixture_regression()")
regression_data <- function(name) {
  utils::read.csv(reference_data(sprintf("data/beta-regression-%s.csv", name)))
}
# The model of each case.
beta_cases <- list(
  r1 = list(data = "r1", formula = y ~ x, predictor = "x"),
  r1e = list(data = "r1", formula = y ~ x, predictor = "x", shared = TRUE),
  r2 = list(data = "r2", formula = y ~ time, predictor = "time", id = "id"),
  r4 = list(data = "r4", formula = yield ~ temp100, predictor = "temp100", id = "id"))
beta_case_fit <- function(case, classes = 2L) {
  spec <- beta_cases[[case]]
  arguments <- c(
    list(spec$formula, regression_data(spec$data), classes, family = "beta",
         n_starts = 20L, seed = 1L, tol = 1e-13, max_iter = 5000L),
    if (!is.null(spec$id)) list(id = spec$id, class_level = "group"),
    if (isTRUE(spec$shared)) list(variance = "equal", common = spec$predictor))
  do.call(mixture_regression, arguments)
}
# A fit as one row per class in the order of the intercepts: intercept, slope,
# precision, class size, and their standard errors (the precision's by the
# delta method from the log precision's).
by_intercept <- function(fit) {
  theta <- coef(fit)
  errors <- sqrt(diag(vcov(fit)))
  classes <- seq_len(fit$spec$n_classes)
  named <- function(values, pattern) {
    unname(values[vapply(classes, function(k) {
      wanted <- c(sprintf(pattern, sprintf("class_%d", k)), sprintf(pattern, "common"),
                  sprintf(pattern, "all"))
      wanted[wanted %in% names(values)][[1L]]
    }, character(1))])
  }
  predictor <- setdiff(colnames(fit$spec$x), "(Intercept)")
  predictor <- if (length(predictor)) predictor else colnames(fit$spec$z)
  sizes <- as.data.frame(get_results(fit, "classes"))
  table <- data.frame(
    intercept = named(theta, "coefficient.%s.(Intercept)"),
    slope = named(theta, paste0("coefficient.%s.", predictor[[1L]])),
    precision = exp(named(theta, "log_precision.%s")),
    intercept_se = named(errors, "coefficient.%s.(Intercept)"),
    slope_se = named(errors, paste0("coefficient.%s.", predictor[[1L]])),
    size = sizes$prior %||% 1, size_se = sizes$prior_std_error %||% NA_real_)
  table$precision_se <- table$precision * named(errors, "log_precision.%s")
  table[order(table$intercept), ]
}

# ---- betareg -----------------------------------------------------------------

test_that("one class is betareg::betareg()", {
  skip_without_reference("betareg")
  one_class <- list(r1 = y ~ x, r3 = accuracy ~ iq * dyslexia, r4 = yield ~ temp100)
  invisible(lapply(names(one_class), function(name) {
    data <- regression_data(name)
    fit <- mixture_regression(one_class[[name]], data, 1L, family = "beta", tol = 1e-13)
    reference <- betareg::betareg(one_class[[name]], data = data,
                                  control = betareg::betareg.control(hessian = TRUE,
                                                                     reltol = 1e-14))
    theirs <- stats::coef(reference)
    ours <- coef(fit)
    expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                     reference = "betareg", covers = likelihood_covers, tolerance = 1e-6,
                     quantity = sprintf("%s, one class: log likelihood", name))
    expect_reference(
      unname(c(ours[seq_len(length(ours) - 1L)], exp(ours[["log_precision.class_1"]]))),
      unname(theirs), reference = "betareg", covers = regression_covers, tolerance = 1e-6,
      measure = "scaled",
      quantity = sprintf("%s, one class: coefficients and precision", name))
    errors <- sqrt(diag(vcov(fit)))
    expect_reference(
      unname(c(errors[seq_len(length(ours) - 1L)],
               exp(ours[["log_precision.class_1"]]) * errors[["log_precision.class_1"]])),
      unname(sqrt(diag(stats::vcov(reference)))), reference = "betareg",
      covers = error_covers, tolerance = 1e-3, measure = "scaled",
      quantity = sprintf("%s, one class: standard errors, observed information", name),
      note = paste("betareg(hessian = TRUE): the numerical Hessian of optim(); its default",
                   "errors are from the expected information, latents' from the observed."))
  }))
})

test_that("two classes are betareg::betamix()", {
  skip_without_reference(c("betareg", "flexmix"))
  control <- list(tolerance = 1e-12, iter.max = 5000L)
  # betamix's EM from a partition near the solution: the generating classes
  # (r1, r2), or latents' own assignment of the batches (r4).
  references <- list(
    r1 = function(data, fit) betareg::betamix(y ~ x | 1, data = data, k = 2,
                                              cluster = data$class, FLXcontrol = control),
    r2 = function(data, fit) betareg::betamix(y ~ time | 1, data = data, k = 2,
                                              ID = ~ id, cluster = data$class,
                                              FLXcontrol = control),
    r4 = function(data, fit) {
      assigned <- max.col(fit$expectation$group_tau)[match(data$id, sort(unique(data$id)))]
      betareg::betamix(yield ~ temp100 | 1, data = data, k = 2, ID = ~ id,
                       cluster = assigned, FLXcontrol = control)
    })
  invisible(lapply(names(references), function(case) {
    data <- regression_data(beta_cases[[case]]$data)
    fit <- beta_case_fit(case)
    reference <- references[[case]](data, fit)
    coefficients <- stats::coef(reference)
    order <- order(coefficients[, "(Intercept)"])
    ours <- by_intercept(fit)
    expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(reference)),
                     reference = "betareg", covers = likelihood_covers, tolerance = 1e-6,
                     quantity = sprintf("%s, two classes: log likelihood", case))
    expect_reference(
      c(ours$intercept, ours$slope, ours$precision, ours$size),
      unname(c(coefficients[order, 1L], coefficients[order, 2L],
               exp(coefficients[order, "(phi)_(Intercept)"]),
               reference$flexmix@prior[order])),
      reference = "betareg", covers = c(regression_covers,
                                        "get_results.latents_mixture_regression()"),
      tolerance = 1e-4, measure = "scaled",
      quantity = sprintf("%s, two classes: coefficients, precisions and class sizes", case))
  }))
})

# ---- The definition ----------------------------------------------------------

# theta: the class-2 logit (and its slope on x with `membership`), then the
# intercept and slope of each class (one shared slope when `shared`), then
# the log precisions (one when `shared`). Rows are classified, or the
# persons of `id`.
definition_log_likelihood <- function(theta, y, x, id = NULL, shared = FALSE,
                                      membership = FALSE) {
  take <- function(count) {
    values <- theta[seq_len(count)]
    theta <<- theta[-seq_len(count)]
    values
  }
  logit <- take(1L) + if (membership) take(1L) * x else 0
  intercepts <- take(2L)
  slopes <- if (shared) rep(take(1L), 2L) else take(2L)
  precisions <- exp(if (shared) rep(take(1L), 2L) else take(2L))
  density <- vapply(1:2, function(k) {
    mean <- stats::plogis(intercepts[[k]] + slopes[[k]] * x)
    stats::dbeta(y, mean * precisions[[k]], (1 - mean) * precisions[[k]], log = TRUE)
  }, numeric(length(y)))
  prior <- cbind(stats::plogis(-logit, log.p = TRUE), stats::plogis(logit, log.p = TRUE))
  if (!is.null(id)) density <- rowsum(density, id)
  if (nrow(prior) == 1L) prior <- prior[rep(1L, nrow(density)), , drop = FALSE]
  joint <- density + prior
  top <- apply(joint, 1L, max)
  sum(top + log(rowSums(exp(joint - top))))
}
# latents' estimates in the definition's order; the classes are latents' own.
definition_theta <- function(fit, shared = FALSE, membership = FALSE) {
  theta <- coef(fit)
  predictor <- setdiff(c(colnames(fit$spec$x), colnames(fit$spec$z)), "(Intercept)")
  pick <- function(pattern) unname(theta[grepl(pattern, names(theta))])
  c(pick("^membership\\."), pick("^coefficient\\.class_[12]\\.\\(Intercept\\)$"),
    pick(sprintf("^coefficient\\.(class_[12]|common)\\.%s$", predictor)),
    pick("^log_precision\\."))
}
definition_reference <- "independent: stats::nlminb() on the model's definition (dbeta)"
expect_definition <- function(fit, label, start, y, x, ...) {
  objective <- function(theta) -definition_log_likelihood(theta, y, x, ...)
  optimum <- stats::nlminb(start, objective,
                           control = list(rel.tol = 1e-14, x.tol = 1e-12, iter.max = 5000L,
                                          eval.max = 10000L))
  errors <- sqrt(diag(solve(stats::optimHess(optimum$par, objective))))
  theta <- coef(fit)
  ours <- definition_theta(fit)
  stopifnot("the definition and the fit have the same parameters" =
              length(ours) == length(optimum$par) && length(theta) == length(ours))
  ours_errors <- sqrt(diag(vcov(fit)))[match(ours, theta)]
  expect_reference(as.integer(attr(logLik(fit), "df")), length(optimum$par),
                   reference = definition_reference, covers = likelihood_covers,
                   tolerance = 0, quantity = sprintf("%s: number of free parameters", label))
  expect_reference(as.numeric(logLik(fit)), -optimum$objective,
                   reference = definition_reference, covers = likelihood_covers,
                   tolerance = 1e-6, quantity = sprintf("%s: log likelihood", label))
  expect_reference(ours, optimum$par, reference = definition_reference,
                   covers = regression_covers, tolerance = 1e-4, measure = "scaled",
                   quantity = sprintf("%s: class logits, coefficients and log precisions", label))
  expect_reference(unname(ours_errors), errors, reference = definition_reference,
                   covers = error_covers, tolerance = 1e-4, measure = "scaled",
                   quantity = sprintf("%s: standard errors", label))
}

test_that("mixtures of beta regressions are the maximum of the definition", {
  r1 <- regression_data("r1")
  r2 <- regression_data("r2")
  # Each start is the fit's own estimate: the definition must have its
  # maximum there, with the same curvature.
  free <- beta_case_fit("r1")
  expect_definition(free, "r1, coefficients and precisions by class",
                    definition_theta(free), r1$y, r1$x)
  shared <- beta_case_fit("r1e")
  expect_definition(shared, "r1e, shared slope and precision", definition_theta(shared),
                    r1$y, r1$x, shared = TRUE)
  covariate <- mixture_regression(y ~ x, r1, 2L, family = "beta", membership = ~ x,
                                  n_starts = 20L, seed = 1L, tol = 1e-13, max_iter = 5000L)
  expect_definition(covariate, "r1, x in the class membership", definition_theta(covariate),
                    r1$y, r1$x, membership = TRUE)
  persons <- beta_case_fit("r2")
  expect_definition(persons, "r2, trajectories of persons", definition_theta(persons),
                    r2$y, r2$time, id = r2$id)
})

test_that("the definition's maximum from the generating values is the fit's", {
  # Independent of latents' estimates: nlminb from the values that drew r1
  # and r2 (class 2 of the draw is latents' larger class on r1).
  r1 <- regression_data("r1")
  truth <- stats::nlminb(
    c(stats::qlogis(0.4), -1, 1, 0.8, -0.5, log(30), log(12)),
    function(theta) -definition_log_likelihood(theta, r1$y, r1$x),
    control = list(rel.tol = 1e-14, iter.max = 5000L, eval.max = 10000L))
  expect_reference(as.numeric(logLik(beta_case_fit("r1"))), -truth$objective,
                   reference = definition_reference, covers = likelihood_covers,
                   tolerance = 1e-6,
                   quantity = "r1: log likelihood, the definition from the generating values")
  r2 <- regression_data("r2")
  truth <- stats::nlminb(
    c(stats::qlogis(0.45), -1.2, 0.3, 0.5, -0.3, log(20), log(40)),
    function(theta) -definition_log_likelihood(theta, r2$y, r2$time, id = r2$id),
    control = list(rel.tol = 1e-14, iter.max = 5000L, eval.max = 10000L))
  expect_reference(as.numeric(logLik(beta_case_fit("r2"))), -truth$objective,
                   reference = definition_reference, covers = likelihood_covers,
                   tolerance = 1e-6,
                   quantity = "r2: log likelihood, the definition from the generating values")
})

# ---- Recovery ----------------------------------------------------------------

recovery_reference <- "independent: recovery of the parameters of a beta mixture drawn in base R"
expect_recovery <- function(draw, fit_one, truth, label) {
  seeds <- 700L + seq_len(40L)
  runs <- t(vapply(seeds, function(seed) {
    set.seed(seed)
    table <- by_intercept(fit_one(draw()))
    estimates <- c(table$intercept, table$slope, table$precision)
    errors <- c(table$intercept_se, table$slope_se, table$precision_se)
    c(estimates, abs(estimates - truth) <= stats::qnorm(0.975) * errors)
  }, numeric(2L * length(truth))))
  estimates <- runs[, seq_along(truth)]
  monte_carlo_error <- apply(estimates, 2L, stats::sd) / sqrt(length(seeds))
  invisible(lapply(seq_along(truth), function(at) {
    expect_reference(mean(estimates[, at]), truth[[at]], reference = recovery_reference,
                     covers = c(regression_covers, error_covers),
                     tolerance = 4 * monte_carlo_error[[at]],
                     quantity = sprintf("%s, mean of the estimates over 40 seeds: %s", label,
                                        names(truth)[[at]]),
                     note = paste("Four Monte Carlo standard errors of the mean of the",
                                  "estimates; fixed before the run."))
  }))
  coverage <- stats::setNames(colMeans(runs[, length(truth) + seq_along(truth)]), names(truth))
  expect_true(all(coverage >= 0.85), info = paste(format(coverage), collapse = " "))
}

test_that("a mixture of beta regressions recovers the values that generated the data", {
  truth <- c(intercept1 = -1, intercept2 = 1, slope1 = 0.8, slope2 = -0.5,
             precision1 = 30, precision2 = 12)
  expect_recovery(
    draw = function() {
      n <- 600L
      x <- stats::rnorm(n)
      second <- stats::rbinom(n, 1L, 0.4) == 1L
      mean <- stats::plogis(ifelse(second, 1 - 0.5 * x, -1 + 0.8 * x))
      precision <- ifelse(second, 12, 30)
      data.frame(y = stats::rbeta(n, mean * precision, (1 - mean) * precision), x = x)
    },
    fit_one = function(data) {
      mixture_regression(y ~ x, data, 2L, family = "beta", n_starts = 4L, seed = 1L,
                         tol = 1e-10)
    }, truth, "rows, n = 600")
})

test_that("beta trajectories of persons recover the values that generated the data", {
  truth <- c(intercept1 = -1.2, intercept2 = 0.3, slope1 = 0.5, slope2 = -0.3,
             precision1 = 20, precision2 = 40)
  expect_recovery(
    draw = function() {
      persons <- 150L
      second <- rep(stats::rbinom(persons, 1L, 0.45) == 1L, each = 5L)
      time <- rep(0:4, persons)
      mean <- stats::plogis(ifelse(second, 0.3 - 0.3 * time, -1.2 + 0.5 * time))
      precision <- ifelse(second, 40, 20)
      data.frame(id = rep(seq_len(persons), each = 5L), time = time,
                 y = stats::rbeta(length(time), mean * precision, (1 - mean) * precision))
    },
    fit_one = function(data) {
      mixture_regression(y ~ time, data, 2L, family = "beta", id = "id",
                         class_level = "group", n_starts = 4L, seed = 1L, tol = 1e-10)
    }, truth, "150 persons, 5 occasions")
})

# ---- Latent GOLD 6.1 ---------------------------------------------------------

latentgold_beta <- reference_fixture("fixtures/beta-regression-latentgold.json")

test_that("mixtures of beta regressions and beta trajectories are Latent GOLD 6.1's", {
  invisible(lapply(names(beta_cases), function(case) {
    spec <- beta_cases[[case]]
    fit <- beta_case_fit(case)
    of_case <- function(part) latentgold_beta[[part]][latentgold_beta[[part]]$case == case, ]
    half <- function(values) 0.5e-4 + 1e-6 * max(abs(values))
    printed <- of_case("fit")
    expect_reference(as.integer(attr(logLik(fit), "df")), as.integer(printed$n_parameters),
                     reference = latentgold_beta, covers = likelihood_covers, tolerance = 0,
                     quantity = sprintf("%s: number of free parameters", case))
    expect_reference(as.numeric(logLik(fit)), printed$log_likelihood,
                     reference = latentgold_beta, covers = likelihood_covers,
                     tolerance = half(printed$log_likelihood),
                     quantity = sprintf("%s: log likelihood", case))
    # Classes of both programs in the order of their intercepts.
    ours <- by_intercept(fit)
    coefficients <- of_case("coefficients")
    intercepts <- coefficients[coefficients$term == "1", ]
    theirs_order <- intercepts$class[order(intercepts$estimate)]
    rank_of <- function(class) ifelse(class == 0L, NA_integer_, match(class, theirs_order))
    # Latent GOLD's rows beside latents' values; a shared coefficient or
    # dispersion (class 0) is the first class's, which is every class's.
    beside <- function(table, estimate, error) {
      at <- rank_of(table$class)
      at[is.na(at)] <- 1L
      key <- sprintf("%s class %d", table$term %||% "dispersion", table$class)
      list(key = key, estimate = estimate[at], se = error[at])
    }
    compare <- function(table, ours_values, what, covers) {
      expect_reference(data.frame(key = ours_values$key, estimate = ours_values$estimate),
                       data.frame(key = ours_values$key, estimate = table$estimate),
                       reference = latentgold_beta, covers = covers, key = "key",
                       tolerance = half(table$estimate),
                       quantity = sprintf("%s: %s", case, what))
      expect_reference(data.frame(key = ours_values$key, se = ours_values$se),
                       data.frame(key = ours_values$key, se = table$se),
                       reference = latentgold_beta, covers = error_covers, key = "key",
                       tolerance = half(table$se),
                       quantity = sprintf("%s: standard errors of %s", case, what))
    }
    slopes <- coefficients[coefficients$term != "1", ]
    compare(intercepts, beside(intercepts, ours$intercept, ours$intercept_se),
            "intercepts of the logit of the mean", regression_covers)
    compare(slopes, beside(slopes, ours$slope, ours$slope_se),
            "slopes of the logit of the mean", regression_covers)
    # The dispersion 1 / precision, its error by the delta method.
    variances <- of_case("variances")
    compare(variances, beside(variances, 1 / ours$precision,
                              ours$precision_se / ours$precision^2),
            "dispersions 1 / precision", regression_covers)
    sizes <- of_case("sizes")
    at <- rank_of(sizes$class)
    key <- sprintf("class %d", sizes$class)
    expect_reference(data.frame(key = key, size = ours$size[at]),
                     data.frame(key = key, size = sizes$size),
                     reference = latentgold_beta, key = "key",
                     covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                     tolerance = half(sizes$size), quantity = sprintf("%s: class sizes", case))
    expect_reference(data.frame(key = key, se = ours$size_se[at]),
                     data.frame(key = key, se = sizes$se),
                     reference = latentgold_beta, key = "key",
                     covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                     tolerance = half(sizes$se),
                     quantity = sprintf("%s: standard errors of the class sizes", case))
  }))
})
