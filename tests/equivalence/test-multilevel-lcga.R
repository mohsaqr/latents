# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# A two-level latent class growth model with a random class logit:
# mixture_regression(u ~ time, id = <person>, class_level = "group",
# cluster = <cluster>, random_membership = TRUE). Occasions within persons
# within clusters; a person's rows follow its class's regression on time, and
# the class logits of the persons of a cluster share a normal random effect.
#
# Data (long: clus, id, time 0 to 3, u):
#   data/multilevel-lcga-ex1011.csv  Mplus User's Guide example 10.11 as posted:
#                                    1000 persons in 110 clusters, u in three
#                                    ordered categories
#   data/multilevel-lcga-bin.csv     960 persons in 80 clusters, binary u, 8% of
#                                    the occasions missing (kit, seed 601/602)
#   data/multilevel-lcga-gau.csv     600 persons in 60 clusters, Gaussian u (603)
# References:
#   Mplus User's Guide the posted output of example 10.11: log likelihood
#                      -3317.328, 7 parameters.
#   Mplus 9.1.1 Demo   TYPE = TWOLEVEL MIXTURE, MLR. Example 10.11 as posted (15
#                      adaptive points) and, for each data set,
#                      INTEGRATION = GAUSSHERMITE(40) with tight convergence.
#                      Three decimals: fixtures/multilevel-lcga-mplus.json.
#   Latent GOLD 6.1    Syntax: `Class <- 1 + GCF` with GCF a group-level
#                      continuous factor, cases with replications, 15 and 50
#                      Gauss-Hermite nodes (not adaptive), Newton-Raphson to
#                      1e-12, standard errors from the Hessian. Four decimals:
#                      fixtures/multilevel-lcga-latentgold.json.
#   independent        the cluster integral by a Gauss-Hermite rule built here
#                      (Golub-Welsch), sharing no code with the fit.
# lcmm has no cluster level above the persons, so it is no reference here.
#
# The classes are numbered differently by each program. Every comparison is of
# quantities written for one class as the reference `r` and the other as `o`:
# the logit of o against r, the standard deviation and variance of the random
# logit, the slopes, and per family the reference class's thresholds (`cut`:
# an ordinal outcome's; a binary outcome's is minus its intercept), the
# intercept of o beside r (`shift`), the intercepts and the residual variances.
# Standard errors are by the delta method from vcov(), the Jacobian by central
# differences here. Mplus's MLR errors are the sandwich without the factor
# G / (G - 1) that latents' robust errors carry (multilevel-random, Estimation):
# latents' are multiplied by sqrt((G - 1) / G) for the comparison.
# Tolerances: half a unit of the last printed decimal plus 1e-4 (6e-4 at three
# decimals, 1.5e-4 at four) unless stated.

mplus <- reference_fixture("fixtures/multilevel-lcga-mplus.json")
latentgold <- reference_fixture("fixtures/multilevel-lcga-latentgold.json")
posted <- "published: Mplus User's Guide example 10.11, posted output"
# What each comparison calls: the fit with its coef(), vcov() and logLik(),
# and, for the comparisons of the tables alone, get_results().
covers <- c("mixture_regression()", "logLik.latents_multilevel_random()",
            "coef.latents_multilevel_random()", "vcov.latents_multilevel_random()")
table_covers <- c("mixture_regression()", "get_results.latents_multilevel_random()")

sets <- c("ex1011", "bin", "gau")
families <- c(ex1011 = "ordinal", bin = "binomial", gau = "gaussian")
data_sets <- lapply(stats::setNames(sets, sets), function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("multilevel-lcga-%s.csv", name))))
})
fit_one <- function(name, points) {
  withCallingHandlers(
    mixture_regression(u ~ time, data_sets[[name]], n_classes = 2, family = families[[name]],
                       id = "id", class_level = "group", cluster = "clus",
                       random_membership = TRUE, missing = "omit", n_starts = 4, seed = 1,
                       thresholds = if (identical(name, "ex1011")) "equal" else "varying",
                       integration_points = points),
    latents_rows_dropped = function(condition) invokeRestart("muffleWarning"))
}
fits <- lapply(stats::setNames(sets, sets), fit_one, points = 40)
default_fit <- fit_one("ex1011", points = 15)

# The quantities of a packed vector with class `r` as the reference.
quantities <- function(theta, family, r) {
  o <- 3L - r
  value <- function(name) unname(theta[[name]])
  slope <- function(k) value(sprintf("trajectory.coefficient.class_%d.time", k))
  intercept <- function(k) value(sprintf("trajectory.coefficient.class_%d.(Intercept)", k))
  sign <- if (o == 2L) 1 else -1
  loading <- value("random.membership.class_2")
  shared <- c(logit = sign * value("membership.(Intercept).class_2"), sd = abs(loading),
              variance = loading^2, slope_r = slope(r), slope_o = slope(o))
  own <- switch(family,
    ordinal = {
      first <- theta[[grep("^trajectory[.]threshold[.]common", names(theta))]]
      gap <- exp(theta[[grep("^trajectory[.]log_threshold_gap[.]common", names(theta))]])
      class_intercept <- c(0, intercept(2L))
      c(cut1 = first - class_intercept[[r]], cut2 = first + gap - class_intercept[[r]],
        shift = class_intercept[[o]] - class_intercept[[r]])
    },
    binomial = c(cut1 = -intercept(r), shift = intercept(o) - intercept(r),
                 intercept_r = intercept(r), intercept_o = intercept(o)),
    gaussian = c(intercept_r = intercept(r), intercept_o = intercept(o),
                 residual_r = exp(2 * value(sprintf("trajectory.log_sigma.class_%d", r))),
                 residual_o = exp(2 * value(sprintf("trajectory.log_sigma.class_%d", o)))))
  c(shared, own)
}
# Estimates and delta-method standard errors of the quantities.
ours_table <- function(fit, r, type) {
  theta <- coef(fit)
  family <- fit$family
  estimate <- quantities(theta, family, r)
  jacobian <- vapply(seq_along(theta), function(j) {
    step <- 1e-6 * max(1, abs(theta[[j]]))
    (quantities(replace(theta, j, theta[[j]] + step), family, r) -
       quantities(replace(theta, j, theta[[j]] - step), family, r)) / (2 * step)
  }, numeric(length(estimate)))
  covariance <- vcov(fit, type = type)
  data.frame(quantity = names(estimate), estimate = unname(estimate),
             se = sqrt(diag(jacobian %*% covariance %*% t(jacobian))))
}
# The latents class whose slope is nearest a program's slope of its class.
class_of <- function(fit, slope) {
  slopes <- coef(fit)[c("trajectory.coefficient.class_1.time",
                        "trajectory.coefficient.class_2.time")]
  which.min(abs(slopes - slope))
}

# --- Mplus ------------------------------------------------------------------
# A run's rows as quantities: Mplus's class 2 is its reference (`[i@0]`), its
# class 1 the other; `C#1` is the logit of class 1 against class 2.
mplus_table <- function(run_name) {
  rows <- mplus$parameters[mplus$parameters$run == run_name, ]
  key <- paste(rows$class, rows$header, rows$name)
  names <- c("1 Means I" = "shift", "1 Means S" = "slope_o", "2 Means S" = "slope_r",
             "1 Thresholds U1$1" = "cut1", "1 Thresholds U1$2" = "cut2",
             "Categorical.Latent.Variables Means C#1" = "logit",
             "Categorical.Latent.Variables Variances C#1" = "variance")
  if (any(rows$header == "Residual.Variances")) {
    names <- c(names[-1L], "1 Means I" = "intercept_o", "2 Means I" = "intercept_r",
               "1 Residual.Variances U1" = "residual_o", "2 Residual.Variances U1" = "residual_r")
  }
  found <- match(names(names), key)
  kept <- !is.na(found)
  data.frame(quantity = unname(names[kept]), estimate = rows$estimate[found[kept]],
             se = rows$se[found[kept]])
}
mplus_runs <- c(ex1011 = "ex1011_gh40", bin = "bin_gh40", gau = "gau_gh40")

test_that("the fits agree with Mplus at 40 Gauss-Hermite points", {
  for (name in sets) {
    fit <- fits[[name]]
    run <- subset(mplus$runs, mplus$runs$run == mplus_runs[[name]])
    theirs <- mplus_table(run$run)
    r <- class_of(fit, theirs$estimate[theirs$quantity == "slope_r"])
    ours <- ours_table(fit, r, "robust")
    at <- match(theirs$quantity, ours$quantity)
    n_clusters <- fit$n_clusters
    expect_reference(as.numeric(logLik(fit)), run$log_likelihood, reference = mplus,
                     covers = covers, tolerance = 6e-4,
                     quantity = sprintf("%s: log likelihood", name))
    expect_reference(length(coef(fit)), run$n_parameters, reference = mplus, covers = covers,
                     tolerance = 0, quantity = sprintf("%s: number of parameters", name))
    expect_reference(stats::setNames(ours$estimate[at], theirs$quantity),
                     stats::setNames(theirs$estimate, theirs$quantity), reference = mplus,
                     covers = covers, tolerance = 6e-4,
                     quantity = sprintf("%s: estimates", name))
    # Standard errors: three printed decimals; the two programs' sandwiches
    # agree within 4.6e-4, inside the rounding of the print.
    expect_reference(stats::setNames(ours$se[at] * sqrt((n_clusters - 1) / n_clusters),
                                     theirs$quantity),
                     stats::setNames(theirs$se, theirs$quantity), reference = mplus,
                     covers = covers, tolerance = 6e-4,
                     quantity = sprintf("%s: robust standard errors", name))
  }
})

test_that("User's Guide example 10.11 is reproduced as posted", {
  expect_reference(as.numeric(logLik(default_fit)), -3317.328, reference = posted,
                   covers = covers, tolerance = 6e-4,
                   quantity = "example 10.11: log likelihood, 15 adaptive points")
  expect_reference(length(coef(default_fit)), 7L, reference = posted, covers = covers,
                   tolerance = 0, quantity = "example 10.11: number of parameters")
  # The Demo's run of the posted input, its printed estimates.
  run <- subset(mplus$runs, mplus$runs$run == "ex1011")
  theirs <- mplus_table("ex1011")
  r <- class_of(default_fit, theirs$estimate[theirs$quantity == "slope_r"])
  ours <- ours_table(default_fit, r, "robust")
  at <- match(theirs$quantity, ours$quantity)
  expect_reference(as.numeric(logLik(default_fit)), run$log_likelihood, reference = mplus,
                   covers = covers, tolerance = 6e-4,
                   quantity = "example 10.11 as posted: log likelihood")
  # Mplus's default convergence criteria: one unit of the third decimal more.
  expect_reference(stats::setNames(ours$estimate[at], theirs$quantity),
                   stats::setNames(theirs$estimate, theirs$quantity), reference = mplus,
                   covers = covers, tolerance = 1.6e-3,
                   quantity = "example 10.11 as posted: estimates")
})

# --- Latent GOLD ------------------------------------------------------------
# A run's rows as quantities: Class(1) is the reference; the thresholds of a
# cumulative logit are printed with the opposite sign.
latentgold_table <- function(run_name) {
  rows <- latentgold$parameters[latentgold$parameters$run == run_name, ]
  names <- c("Class(2) <- 1" = "logit", "Class(2) <- GCF" = "sd", "u(1) <- 1" = "cut1",
             "u(2) <- 1" = "cut2", "u <- Class(2)" = "shift",
             "u <- time | Class(1)" = "slope_r", "u <- time | Class(2)" = "slope_o",
             "u(1) <- 1 | Class(1)" = "intercept_r", "u(1) <- 1 | Class(2)" = "intercept_o",
             "u(1) <- time | Class(1)" = "slope_r", "u(1) <- time | Class(2)" = "slope_o",
             "u <- 1 | Class(1)" = "intercept_r", "u <- 1 | Class(2)" = "intercept_o",
             "u | Class(1)" = "residual_r", "u | Class(2)" = "residual_o")
  quantity <- unname(names[rows$term])
  stopifnot("every row of the listing is a known quantity" = !anyNA(quantity))
  sign <- ifelse(quantity %in% c("cut1", "cut2"), -1, 1)
  estimate <- sign * rows$estimate
  estimate[quantity == "sd"] <- abs(estimate[quantity == "sd"])
  data.frame(quantity = quantity, estimate = estimate, se = rows$se)
}

test_that("the fits agree with Latent GOLD at 50 nodes", {
  for (name in sets) {
    fit <- fits[[name]]
    run <- subset(latentgold$runs, latentgold$runs$data == name & latentgold$runs$nodes == 50L)
    theirs <- latentgold_table(run$run)
    r <- class_of(fit, theirs$estimate[theirs$quantity == "slope_r"])
    ours <- ours_table(fit, r, "observed")
    at <- match(theirs$quantity, ours$quantity)
    expect_reference(as.numeric(logLik(fit)), run$log_likelihood, reference = latentgold,
                     covers = covers, tolerance = 1.5e-4,
                     quantity = sprintf("%s: log likelihood", name))
    expect_reference(length(coef(fit)), run$n_parameters, reference = latentgold,
                     covers = covers, tolerance = 0,
                     quantity = sprintf("%s: number of parameters", name))
    expect_reference(stats::setNames(ours$estimate[at], theirs$quantity),
                     stats::setNames(theirs$estimate, theirs$quantity), reference = latentgold,
                     covers = covers, tolerance = 1.5e-4,
                     quantity = sprintf("%s: estimates", name))
    expect_reference(stats::setNames(ours$se[at], theirs$quantity),
                     stats::setNames(theirs$se, theirs$quantity), reference = latentgold,
                     covers = covers, tolerance = 1.5e-4,
                     quantity = sprintf("%s: standard errors (observed information)", name))
  }
})

# --- the tables ---------------------------------------------------------------
# The quantities the tables of get_results() print themselves, with class `r`
# as the reference: the slopes ("coefficients"), the standard deviation and
# variance of the random logit ("random_effects"), the reference class's
# thresholds ("thresholds") and the residual variances ("residual_variances").
table_quantities <- function(fit, r, vcov_type) {
  o <- 3L - r
  pick <- function(table, rows, quantity, estimate = "estimate", error = "standard_error") {
    data.frame(quantity = quantity, estimate = table[[estimate]][rows],
               se = table[[error]][rows])
  }
  coefficients <- as.data.frame(get_results(fit, "coefficients", vcov_type = vcov_type))
  slopes <- subset(coefficients, block == "coefficient" & term == "time")
  spread <- as.data.frame(get_results(fit, "random_effects", vcov_type = vcov_type))
  rows <- rbind(
    pick(slopes, match(c(r, o), slopes$class), c("slope_r", "slope_o")),
    pick(spread, 1L, "sd", "standard_deviation", "standard_deviation_error"),
    pick(spread, 1L, "variance", "variance"))
  if (identical(fit$family, "ordinal")) {
    thresholds <- as.data.frame(get_results(fit, "thresholds", vcov_type = vcov_type))
    rows <- rbind(rows, pick(thresholds, which(thresholds$class == r), c("cut1", "cut2")))
  }
  if (identical(fit$family, "gaussian")) {
    residual <- as.data.frame(get_results(fit, "residual_variances", vcov_type = vcov_type))
    rows <- rbind(rows, pick(residual, match(c(r, o), residual$class),
                             c("residual_r", "residual_o"), "variance"))
  }
  rows
}

test_that("the tables of get_results() carry Latent GOLD's estimates and standard errors", {
  for (name in sets) {
    fit <- fits[[name]]
    # Latent GOLD at 50 nodes, four decimals, observed information.
    run <- subset(latentgold$runs, latentgold$runs$data == name & latentgold$runs$nodes == 50L)
    theirs <- latentgold_table(run$run)
    ours <- table_quantities(fit, class_of(fit, theirs$estimate[theirs$quantity == "slope_r"]),
                             "observed")
    at <- match(ours$quantity, theirs$quantity)
    shared <- !is.na(at)
    expect_gte(sum(shared), 3L)
    expect_reference(stats::setNames(ours$estimate[shared], ours$quantity[shared]),
                     stats::setNames(theirs$estimate[at[shared]], ours$quantity[shared]),
                     reference = latentgold, covers = table_covers, tolerance = 1.5e-4,
                     quantity = sprintf("%s: estimates of the tables", name))
    expect_reference(stats::setNames(ours$se[shared], ours$quantity[shared]),
                     stats::setNames(theirs$se[at[shared]], ours$quantity[shared]),
                     reference = latentgold, covers = table_covers, tolerance = 1.5e-4,
                     quantity = sprintf("%s: standard errors of the tables (observed)", name))
  }
})

test_that("the tables of get_results() carry Mplus's estimates and standard errors", {
  for (name in sets) {
    fit <- fits[[name]]
    # Mplus at 40 points, three decimals, its sandwich without G / (G - 1).
    theirs <- mplus_table(mplus_runs[[name]])
    ours <- table_quantities(fit, class_of(fit, theirs$estimate[theirs$quantity == "slope_r"]),
                             "robust")
    at <- match(ours$quantity, theirs$quantity)
    shared <- !is.na(at)
    expect_gte(sum(shared), 3L)
    scale <- sqrt((fit$n_clusters - 1) / fit$n_clusters)
    expect_reference(stats::setNames(ours$estimate[shared], ours$quantity[shared]),
                     stats::setNames(theirs$estimate[at[shared]], ours$quantity[shared]),
                     reference = mplus, covers = table_covers, tolerance = 6e-4,
                     quantity = sprintf("%s: estimates of the tables", name))
    expect_reference(stats::setNames(ours$se[shared] * scale, ours$quantity[shared]),
                     stats::setNames(theirs$se[at[shared]], ours$quantity[shared]),
                     reference = mplus, covers = table_covers, tolerance = 6e-4,
                     quantity = sprintf("%s: robust standard errors of the tables", name))
  }
})

# --- the integral written out -----------------------------------------------
# A Gauss-Hermite rule for the standard normal weight (Golub and Welsch, 1969).
normal_rule <- function(n) {
  jacobi <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  jacobi[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- off
  jacobi[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- off
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = decomposition$values, weights = decomposition$vectors[1L, ]^2)
}
# The log likelihood from the quantities: per cluster, the sum over the nodes
# of the product over its persons of the two-class mixture of the products of
# their rows' densities.
written_log_likelihood <- function(values, family, data, n_nodes) {
  value <- function(name) values[[name]]
  rows <- function(reference) {
    slope <- value(if (reference) "slope_r" else "slope_o")
    switch(family,
      ordinal = {
        eta <- (if (reference) 0 else value("shift")) + slope * data$time
        cumulative <- cbind(0, stats::plogis(value("cut1") - eta),
                            stats::plogis(value("cut2") - eta), 1)
        index <- seq_len(nrow(data))
        cumulative[cbind(index, data$u + 2L)] - cumulative[cbind(index, data$u + 1L)]
      },
      binomial = stats::dbinom(data$u, 1L, stats::plogis(
        value(if (reference) "intercept_r" else "intercept_o") + slope * data$time)),
      gaussian = stats::dnorm(
        data$u, value(if (reference) "intercept_r" else "intercept_o") + slope * data$time,
        sqrt(value(if (reference) "residual_r" else "residual_o"))))
  }
  person <- rowsum(cbind(log(rows(TRUE)), log(rows(FALSE))), data$id)
  cluster <- data$clus[!duplicated(data$id)][order(data$id[!duplicated(data$id)])]
  rule <- normal_rule(n_nodes)
  # Persons by nodes: the log of each person's mixture at each node.
  share <- stats::plogis(outer(rep(value("logit"), nrow(person)), rule$nodes,
                               function(logit, node) logit + value("sd") * node))
  mixture <- log((1 - share) * exp(person[, 1L]) + share * exp(person[, 2L]))
  by_cluster <- rowsum(mixture, cluster)
  largest <- apply(by_cluster, 1L, max)
  sum(largest + log(drop(exp(by_cluster - largest) %*% rule$weights)))
}
complete <- lapply(data_sets, function(data) data[!is.na(data$u), ])

test_that("the log likelihood is the cluster integral by an independent rule", {
  for (name in sets) {
    fit <- fits[[name]]
    values <- quantities(coef(fit), fit$family, 1L)
    # 400 nodes, not adaptive. Agreement shown: 7e-11 (binary) and 1e-12; the
    # bound is ten times that. (Before the review of 2026-12-13 the adaptive
    # rule dropped the nodes of small Gauss-Hermite weight, 12 of the 40, and
    # was 7e-5 from the integral for the binary outcome.)
    expect_reference(
      as.numeric(logLik(fit)),
      written_log_likelihood(as.list(values), fit$family, complete[[name]], 400L),
      reference = paste("independent: the cluster integral by a Gauss-Hermite rule of 400",
                        "nodes built by the Golub-Welsch algorithm"),
      covers = covers, tolerance = 1e-9,
      quantity = sprintf("%s: log likelihood at latents' estimates", name))
  }
})

test_that("Latent GOLD's rule of 15 nodes is reproduced and its difference declared", {
  for (name in sets) {
    fit <- fits[[name]]
    run <- subset(latentgold$runs, latentgold$runs$data == name & latentgold$runs$nodes == 15L)
    theirs <- latentgold_table(run$run)
    values <- as.list(stats::setNames(theirs$estimate, theirs$quantity))
    if (identical(name, "bin")) values$cut1 <- -values$intercept_r
    # Its printed estimates (four decimals) under its own rule give its log
    # likelihood: the rule, not the model, is what differs.
    expect_reference(written_log_likelihood(values, fit$family, complete[[name]], 15L),
                     run$log_likelihood, reference = latentgold, covers = covers,
                     tolerance = 1e-3,
                     quantity = sprintf("%s: the rule of 15 nodes at its estimates", name))
    # Shown: 1.8e-3 (ordinal), 7.3e-3 (binary), 5e-4 (Gaussian): every one
    # beyond the tolerance of a comparison, every one declared.
    expect_lt(abs(as.numeric(logLik(fit)) - run$log_likelihood), 0.01)
    expect_known_difference(
      as.numeric(logLik(fit)), run$log_likelihood, reference = latentgold, covers = covers,
      tolerance = 1.5e-4, quantity = sprintf("%s: log likelihood, 15 nodes", name),
      reason = paste(
        "Latent GOLD's Gauss-Hermite rule is not adaptive: 15 fixed nodes do not",
        "integrate a cluster's likelihood exactly. Its run at 50 nodes agrees with",
        "latents within 1.5e-4, and its rule of 15 nodes evaluated here reproduces",
        "its value. The difference is below 0.01."),
      agrees_with = "Latent GOLD with quadrature nodes=50")
  }
})
