# Ledger rows REG-10 and ML-07 (kit equivalence/multilevel-partials).
#
# REG-10: classes of clusters with a random intercept of the rows within
# them: mixture_regression(id =, class_level = "group", random = "intercept"),
# the statement of Mplus User's Guide example 10.2. One class is the linear
# mixed model (lme4); two classes are checked against the closed-form
# mixture of compound-symmetric normal likelihoods, and a binary outcome
# against one-dimensional integration.
#
# ML-07: the two-step estimator of a latent class model with a covariate,
# single-level and two-level: the measurement of a first lca() held
# (`start`, `fixed = "measurement"`) while the structural model is fitted,
# against multilevLCA::multiLCA(fixedpars = 1) and a dense likelihood.

skip_on_cran()

quiet <- function(expr) suppressMessages(expr)

# The largest absolute difference is within a stated absolute tolerance.
expect_within <- function(actual, expected, tolerance) {
  difference <- as.vector(actual) - as.vector(expected)
  # The label carries the signed differences, so a failure says which side is larger.
  testthat::expect_lt(max(abs(difference)), tolerance,
                      label = sprintf("largest absolute difference (actual - expected: %s)",
                                      paste(sprintf("%+.6g", difference), collapse = ", ")))
}

# --- REG-10 -------------------------------------------------------------

reg_data <- function() {
  set.seed(1002)
  n_clusters <- 60L
  size <- 8L
  clus <- rep(seq_len(n_clusters), each = size)
  n <- length(clus)
  class <- (1L + as.integer(stats::runif(n_clusters) < 0.5))[clus]
  w <- round(stats::rnorm(n_clusters), 4)[clus]
  x1 <- round(stats::rnorm(n), 4)
  x2 <- round(stats::rnorm(n), 4)
  u <- stats::rnorm(n_clusters)[clus]
  y <- c(2.5, 0.8)[class] + c(1, 2)[class] * x1 + c(2, 1)[class] * x2 + 0.7 * w +
    sqrt(0.5) * u + stats::rnorm(n)
  ub <- as.integer(stats::runif(n) < stats::plogis(c(-1, 1)[class] + x1 + 0.8 * u))
  data.frame(clus = clus, y = round(y, 4), ub = ub, x1 = x1, x2 = x2, w = w)
}

between_fit <- function(data, ...) {
  mixture_regression(y ~ x1 + x2 + w, data, n_classes = 2, id = "clus",
                     class_level = "group", common = ~ w, membership = ~ w,
                     random = "intercept", random_covariance = "equal",
                     variance = "equal", n_starts = 5, seed = 1, tol = 1e-10, ...)
}

# Rows of softmax(design %*% gamma): the class probabilities of each row.
class_shares <- function(design, gamma) {
  eta <- design %*% gamma
  shares <- exp(eta - apply(eta, 1L, max))
  shares / rowSums(shares)
}

# log N(r; 0, sigma2 I + tau2 11') by the matrix determinant and
# Sherman-Morrison formulas.
compound_log_density <- function(r, sigma2, tau2) {
  n <- length(r)
  -0.5 * (n * log(2 * pi) + (n - 1) * log(sigma2) + log(sigma2 + n * tau2) +
            sum(r^2) / sigma2 - tau2 * sum(r)^2 / (sigma2 * (sigma2 + n * tau2)))
}

# The log likelihood of the between-class random-intercept regression at a
# fit's estimates: per cluster, a mixture over the classes of the normal
# density of its rows.
between_log_likelihood <- function(fit, data) {
  params <- fit$params
  n_classes <- ncol(params$beta)
  design <- cbind(1, data$x1, data$x2)
  first <- !duplicated(data$clus)
  shares <- class_shares(cbind(1, data$w[first]), params$gamma)
  tau2 <- vapply(seq_len(n_classes), function(k) {
    params$random_covariance[[min(k, length(params$random_covariance))]][1L, 1L]
  }, numeric(1))
  rows <- split(seq_len(nrow(data)), data$clus)
  sum(vapply(seq_along(rows), function(j) {
    at <- rows[[j]]
    by_class <- vapply(seq_len(n_classes), function(k) {
      residual <- data$y[at] - drop(design[at, , drop = FALSE] %*% params$beta[, k]) -
        params$common * data$w[at]
      compound_log_density(residual, params$sigma2[[k]], tau2[[k]])
    }, numeric(1))
    terms <- log(shares[j, ]) + by_class
    max(terms) + log(sum(exp(terms - max(terms))))
  }, numeric(1)))
}

test_that("one between-level class with a random intercept is the linear mixed model", {
  skip_if_not_installed("lme4")
  data <- reg_data()
  fit <- mixture_regression(y ~ x1 + x2 + w, data, n_classes = 1, id = "clus",
                            class_level = "group", random = "intercept",
                            n_starts = 1, seed = 1, tol = 1e-12)
  mixed <- lme4::lmer(y ~ x1 + x2 + w + (1 | clus), data, REML = FALSE)
  expect_within(as.numeric(logLik(fit)), as.numeric(stats::logLik(mixed)), 1e-5)
  expect_within(unname(fit$params$beta[, 1L]), unname(lme4::fixef(mixed)), 1e-4)
  spread <- as.data.frame(lme4::VarCorr(mixed))
  # lme4 lists the cluster variance first, the residual variance last.
  expect_equal(c(fit$params$random_covariance[[1L]][1L, 1L], fit$params$sigma2[[1L]]),
               spread$vcov, tolerance = 1e-3)
})

test_that("two between-level classes have the closed-form mixture likelihood", {
  data <- reg_data()
  fit <- between_fit(data)
  # User's Guide example 10.2: three coefficients per class, the cluster
  # covariate, one residual and one intercept variance, a class intercept
  # and its slope on the cluster covariate.
  expect_identical(as.integer(fit$n_parameters), 11L)
  expect_within(as.numeric(logLik(fit)), between_log_likelihood(fit, data), 1e-8)
  # Two classes fit at least as well as the mixed model they contain.
  one <- mixture_regression(y ~ x1 + x2 + w, data, n_classes = 1, id = "clus",
                            class_level = "group", random = "intercept",
                            n_starts = 1, seed = 1)
  expect_gt(as.numeric(logLik(fit)), as.numeric(logLik(one)))
})

test_that("the between-class fit does not depend on cluster labels or row order", {
  data <- reg_data()
  fit <- between_fit(data)
  set.seed(5)
  shuffled <- data[sample.int(nrow(data)), , drop = FALSE]
  shuffled$clus <- (61L - shuffled$clus) * 7L
  again <- between_fit(shuffled)
  expect_within(as.numeric(logLik(again)), as.numeric(logLik(fit)), 1e-6)
  expect_within(sort(as.vector(again$params$beta)), sort(as.vector(fit$params$beta)), 1e-4)
})

test_that("a binary outcome with between-level classes has the integrated likelihood", {
  data <- reg_data()
  fit <- mixture_regression(ub ~ x1, data, n_classes = 2, family = "binomial",
                            id = "clus", class_level = "group", random = "intercept",
                            random_covariance = "equal", n_starts = 5, seed = 1)
  params <- fit$params
  covariances <- latents:::.gi_covariances(params)
  shares <- drop(class_shares(matrix(1, 1L, 1L), params$gamma[1L, , drop = FALSE]))
  rows <- split(seq_len(nrow(data)), data$clus)
  exact <- sum(vapply(rows, function(at) {
    log(sum(vapply(seq_len(2L), function(k) {
      eta <- params$beta[1L, k] + params$beta[2L, k] * data$x1[at]
      spread <- sqrt(covariances[[min(k, length(covariances))]][1L, 1L])
      conditional <- function(b) {
        vapply(b, function(v) {
          exp(sum(stats::dbinom(data$ub[at], 1L, stats::plogis(eta + v), log = TRUE)))
        }, numeric(1))
      }
      # A random intercept estimated at zero spread has no integral to take.
      shares[[k]] * if (spread < 1e-6) conditional(0) else {
        stats::integrate(function(b) conditional(b) * stats::dnorm(b, 0, spread),
                         -Inf, Inf, rel.tol = 1e-12)$value
      }
    }, numeric(1))))
  }, numeric(1)))
  expect_within(as.numeric(logLik(fit)), exact, 1e-6)
})

test_that("between-level classes without their units are refused by class", {
  data <- reg_data()
  expect_error(mixture_regression(y ~ x1, data, n_classes = 2, class_level = "group",
                                  random = "intercept"),
               class = "latents_bad_argument")
  expect_error(mixture_regression(y ~ x1, data, n_classes = 2, id = "clus",
                                  class_level = "group", n_group_classes = 2,
                                  random = "intercept"),
               class = "latents_bad_argument")
})

# --- ML-07 --------------------------------------------------------------

stepwise_data <- function() {
  set.seed(7)
  n_groups <- 60
  per <- 25
  n <- n_groups * per
  group_class <- rep(1L + as.integer(stats::runif(n_groups) < 0.4), each = per)
  z <- round(stats::rnorm(n), 4)
  truth <- 1L + as.integer(stats::runif(n) < stats::plogis(c(-1, 1)[group_class] + 0.8 * z))
  items <- as.data.frame(lapply(seq_len(6), function(j) {
    stats::rbinom(n, 1L, c(0.8, 0.2)[truth])
  }))
  names(items) <- paste0("u", seq_len(6))
  data.frame(group = rep(seq_len(n_groups), each = per), items, z = z)
}
step_vars <- paste0("u", seq_len(6))

# Step one (the single-level measurement model) and step two (the structural
# model with the measurement held) for a number of group classes.
two_step <- function(data, n_group_classes) {
  one <- quiet(lca(data, step_vars, n_classes = 2, n_starts = 10, seed = 1, tol = 1e-12))
  two <- quiet(multilca(data, step_vars, "group", n_profiles = 2,
                        n_group_classes = n_group_classes, profile_covariates = "z",
                        start = starting_values(one, what = "measurement"),
                        fixed = "measurement", n_starts = 10, seed = 1, tol = 1e-12))
  list(one = one, two = two)
}

# P(item = 1 | class) of the step-one fit, items by classes: at a maximum
# the posterior-weighted item means.
step_one_items <- function(one, data) {
  posterior <- one$subject_posteriors
  crossprod(as.matrix(data[step_vars]), posterior) /
    matrix(colSums(posterior), length(step_vars), ncol(posterior), byrow = TRUE)
}

# Rows by classes: the likelihood of a row's items in each class.
step_one_densities <- function(one, data) {
  items <- as.matrix(data[step_vars])
  probabilities <- step_one_items(one, data)
  vapply(seq_len(ncol(probabilities)), function(k) {
    exp(drop(items %*% log(probabilities[, k]) + (1 - items) %*% log(1 - probabilities[, k])))
  }, numeric(nrow(items)))
}

# The group-class proportions of a covariate fit, which stores them as
# logits against the last group class.
group_shares <- function(fit) {
  logits <- c(unname(fit$group_coefficients[1L, ]), 0)
  exp(logits) / sum(exp(logits))
}

# The step-two log likelihood at a fit's estimates with the class densities
# held: per group, a mixture over the group classes of the product over its
# rows of the row's class mixture.
step_two_log_likelihood <- function(fit, densities, data) {
  coefficients <- fit$profile_coefficients
  proportions <- group_shares(fit)
  n_group_classes <- length(proportions)
  slope <- coefficients[nrow(coefficients), , drop = FALSE]
  by_group_class <- vapply(seq_len(n_group_classes), function(m) {
    shares <- class_shares(cbind(1, data$z),
                           cbind(rbind(coefficients[m, , drop = FALSE], slope), 0))
    drop(rowsum(log(rowSums(shares * densities)), data$group, reorder = FALSE))
  }, numeric(length(unique(data$group))))
  terms <- sweep(matrix(by_group_class, ncol = n_group_classes), 2L,
                 log(proportions), "+")
  peak <- apply(terms, 1L, max)
  sum(peak + log(rowSums(exp(terms - peak))))
}

# Diagnostics for the two-level comparisons with multilevLCA, emitted as
# messages so one run shows which model multiLCA() fitted: the structure of
# its result, its item probabilities against two candidate held measurements,
# and latents' fit with a slope per group class.
multilevlca_diagnostics <- function(label, theirs, data, held_start, single_items,
                                    two_level_items, ours) {
  show <- function(title, value) {
    message(sprintf("[%s] %s\n%s", label, title,
                    paste(utils::capture.output(value), collapse = "\n")))
  }
  show("str(multiLCA result)", utils::str(theirs, max.level = 1L, give.attr = FALSE))
  logit_fields <- grep("amma", names(theirs), value = TRUE)
  invisible(lapply(logit_fields, function(field) show(field, print(theirs[[field]]))))
  show("LLKSeries, last value", print(utils::tail(as.vector(theirs$LLKSeries), 1L), digits = 12))
  show("vOmega", print(theirs$vOmega))
  show("latents: log likelihood, profile and group coefficients",
       print(list(log_likelihood = as.numeric(logLik(ours)),
                  profile_coefficients = ours$profile_coefficients,
                  group_coefficients = ours$group_coefficients), digits = 10))
  if (is.null(theirs$mPhi)) {
    message(sprintf("[%s] the multiLCA result has no `mPhi`", label))
  } else {
    show("mPhi", print(theirs$mPhi, digits = 8))
    their_items <- matrix(as.vector(theirs$mPhi), nrow = length(step_vars))
    # The smaller of the two class orders, for each candidate measurement.
    gap <- function(items) {
      min(max(abs(items - their_items)), max(abs(items[, 2:1] - their_items)))
    }
    message(sprintf(paste("[%s] largest |mPhi - item probabilities|: single-level lca() %.3g;",
                          "two-level multilca() without the covariate %.3g"),
                    label, gap(single_items), gap(two_level_items)))
  }
  by_group_class <- quiet(multilca(data, step_vars, "group", n_profiles = 2,
                                   n_group_classes = 2, profile_covariates = "z",
                                   profile_slopes = "group_class", start = held_start,
                                   fixed = "measurement", n_starts = 10, seed = 1,
                                   tol = 1e-12))
  show("latents with profile_slopes = \"group_class\" on the same held measurement",
       print(list(log_likelihood = as.numeric(logLik(by_group_class)),
                  n_parameters = by_group_class$n_parameters,
                  profile_coefficients = by_group_class$profile_coefficients,
                  group_coefficients = by_group_class$group_coefficients), digits = 10))
  invisible(NULL)
}

test_that("the single-level two-step logit is the maximum with the measurement held", {
  data <- stepwise_data()
  steps <- two_step(data, 1L)
  densities <- step_one_densities(steps$one, data)
  expect_identical(as.integer(steps$two$n_parameters), 2L)
  # The held item probabilities are the step-one estimates.
  expect_equal(steps$two$response_probabilities, steps$one$response_probabilities,
               tolerance = 1e-12, ignore_attr = TRUE)
  objective <- function(coefficients) {
    -sum(log(rowSums(class_shares(cbind(1, data$z), cbind(coefficients, 0)) * densities)))
  }
  optimum <- stats::optim(c(0, 0), objective, method = "BFGS",
                          control = list(reltol = 1e-14, maxit = 1000L))
  expect_within(as.numeric(logLik(steps$two)), -optimum$value, 1e-6)
  expect_within(as.vector(steps$two$profile_coefficients), optimum$par, 1e-4)
})

test_that("the two-level two-step fit has the dense likelihood with the measurement held", {
  data <- stepwise_data()
  steps <- two_step(data, 2L)
  densities <- step_one_densities(steps$one, data)
  # One group-class proportion, an intercept per group class and one slope.
  expect_identical(as.integer(steps$two$n_parameters), 4L)
  expect_within(as.numeric(logLik(steps$two)),
               step_two_log_likelihood(steps$two, densities, data), 1e-6)
  # Holding the measurement cannot beat the one-step model, which frees it.
  one_step <- quiet(multilca(data, step_vars, "group", n_profiles = 2, n_group_classes = 2,
                             profile_covariates = "z", n_starts = 10, seed = 1))
  expect_gte(as.numeric(logLik(one_step)), as.numeric(logLik(steps$two)) - 1e-6)
})

test_that("the single-level two-step estimator matches multilevLCA's multiLCA(fixedpars = 1)", {
  skip_if_not_installed("multilevLCA")
  data <- stepwise_data()
  steps <- two_step(data, 1L)
  theirs <- multilevLCA::multiLCA(data, Y = step_vars, iT = 2, Z = "z", fixedpars = 1,
                                  verbose = FALSE)
  ours_items <- step_one_items(steps$one, data)
  their_items <- matrix(as.vector(theirs$mPhi), nrow = length(step_vars))
  # multilevLCA orders its classes itself: the same or the other way round.
  same <- sum(abs(ours_items - their_items)) < sum(abs(ours_items[, 2:1] - their_items))
  expect_within(if (same) ours_items else ours_items[, 2:1], their_items, 1e-4)
  # Ours is the logit of class 1 against class 2; theirs of its second class
  # against its first.
  ours_logit <- as.vector(steps$two$profile_coefficients)
  expect_within(if (same) -ours_logit else ours_logit, as.vector(theirs$mGamma), 1e-3)
  expect_within(as.numeric(logLik(steps$two)), utils::tail(as.vector(theirs$LLKSeries), 1L), 1e-4)
})

# multilevLCA's two-level covariate model has an intercept and a slope of the
# covariate per group class, and its stepwise estimators hold the measurement
# of the two-level model without the covariate (its `mPhi` equals that fit's
# item probabilities, not the single-level ones). The matching latents model
# is `profile_slopes = "group_class"` with that measurement held.
multilevel_steps <- function(data) {
  first <- quiet(multilca(data, step_vars, "group", n_profiles = 2, n_group_classes = 2,
                          n_starts = 20, seed = 1, tol = 1e-12))
  second <- quiet(multilca(data, step_vars, "group", n_profiles = 2, n_group_classes = 2,
                           profile_covariates = "z", profile_slopes = "group_class",
                           start = starting_values(first, what = "measurement"),
                           fixed = "measurement", n_starts = 10, seed = 1, tol = 1e-12))
  list(first = first, second = second)
}

# multilevLCA's logits (its second class against its first) from latents'
# (class 1 against class 2), whichever way multilevLCA ordered its classes.
as_their_logits <- function(logits, first, theirs, data) {
  ours_items <- step_one_items(first, data)
  their_items <- matrix(as.vector(theirs$mPhi), nrow = length(step_vars))
  same <- sum(abs(ours_items - their_items)) < sum(abs(ours_items[, 2:1] - their_items))
  if (same) -logits else logits
}

test_that("the two-level two-step estimator matches multilevLCA's multiLCA(fixedpars = 1)", {
  skip_if_not_installed("multilevLCA")
  data <- stepwise_data()
  steps <- multilevel_steps(data)
  theirs <- multilevLCA::multiLCA(data, Y = step_vars, iT = 2, id_high = "group", iM = 2,
                                  Z = "z", fixedpars = 1, verbose = FALSE)
  # A group-class proportion, and an intercept and a slope per group class.
  expect_identical(as.integer(steps$second$n_parameters), 5L)
  expect_within(as.numeric(logLik(steps$second)),
                utils::tail(as.vector(theirs$LLKSeries), 1L), 1e-4)
  expect_within(sort(group_shares(steps$second)), sort(as.vector(theirs$vOmega)), 1e-3)
  # Sorted, so the comparison does not depend on the order of the group classes.
  expect_within(sort(as_their_logits(as.vector(steps$second$profile_coefficients),
                                     steps$first, theirs, data)),
                sort(as.vector(theirs$cGamma)), 1e-3)
  multilevlca_diagnostics("two-step, fixedpars = 1", theirs, data,
                          starting_values(steps$first, what = "measurement"),
                          step_one_items(quiet(lca(data, step_vars, n_classes = 2,
                                                   n_starts = 10, seed = 1, tol = 1e-12)),
                                         data),
                          step_one_items(steps$first, data), steps$second)
})

test_that("multilevLCA's two-stage estimator also holds the group-class proportions", {
  skip_if_not_installed("multilevLCA")
  data <- stepwise_data()
  steps <- multilevel_steps(data)
  theirs <- multilevLCA::multiLCA(data, Y = step_vars, iT = 2, id_high = "group", iM = 2,
                                  Z = "z", fixedpars = 2, verbose = FALSE)
  their_likelihood <- utils::tail(as.vector(theirs$LLKSeries), 1L)
  # multiLCA(fixedpars = 2) holds the measurement and the group-class
  # proportions of the model without the covariate and estimates the logits
  # only. latents holds measurement blocks only (`fixed`), so it has no call
  # for that estimator; the constrained maximum is computed here.
  stage_one_shares <- unname(steps$first$group_probabilities)
  expect_within(sort(stage_one_shares), sort(as.vector(theirs$vOmega)), 1e-3)
  densities <- step_one_densities(steps$first, data)
  design <- cbind(1, data$z)
  # Minus the log likelihood over an intercept and a slope per group class.
  objective <- function(logits) {
    logits <- matrix(logits, 2L, 2L)
    terms <- vapply(seq_len(2L), function(m) {
      shares <- class_shares(design, cbind(logits[, m], 0))
      log(stage_one_shares[[m]]) +
        drop(rowsum(log(rowSums(shares * densities)), data$group, reorder = FALSE))
    }, numeric(length(unique(data$group))))
    peak <- apply(terms, 1L, max)
    -sum(peak + log(rowSums(exp(terms - peak))))
  }
  # From latents' free-proportion estimates under either order of the group
  # classes, since the second fit's labels need not be the first fit's.
  free <- matrix(as.vector(steps$second$profile_coefficients), 2L, 2L, byrow = TRUE)
  optima <- lapply(list(free, free[, 2:1]), function(start) {
    stats::optim(as.vector(start), objective, method = "BFGS",
                 control = list(reltol = 1e-14, maxit = 1000L))
  })
  optimum <- optima[[which.min(vapply(optima, `[[`, numeric(1), "value"))]]
  expect_identical(optimum$convergence, 0L)
  expect_within(-optimum$value, their_likelihood, 1e-4)
  expect_within(sort(as_their_logits(optimum$par, steps$first, theirs, data)),
                sort(as.vector(theirs$cGamma)), 1e-3)
  # latents' two-step frees the proportions, so it fits at least as well.
  expect_gte(as.numeric(logLik(steps$second)), their_likelihood - 1e-4)
  multilevlca_diagnostics("two-stage, fixedpars = 2", theirs, data,
                          starting_values(steps$first, what = "measurement"),
                          step_one_items(quiet(lca(data, step_vars, n_classes = 2,
                                                   n_starts = 10, seed = 1, tol = 1e-12)),
                                         data),
                          step_one_items(steps$first, data), steps$second)
  message(sprintf("[two-stage, fixedpars = 2] stage-one proportions %s; constrained maximum %.8f at %s",
                  paste(sprintf("%.7f", stage_one_shares), collapse = ", "), -optimum$value,
                  paste(sprintf("%.7f", optimum$par), collapse = ", ")))
})

test_that("a held block the model does not have is refused by class", {
  data <- stepwise_data()
  one <- quiet(lca(data, step_vars, n_classes = 2, n_starts = 2, seed = 1))
  expect_error(quiet(multilca(data, step_vars, "group", n_profiles = 2, n_group_classes = 2,
                              profile_covariates = "z",
                              start = starting_values(one, what = "measurement"),
                              fixed = "structure", n_starts = 1, seed = 1)),
               class = "latents_bad_fixed")
})
