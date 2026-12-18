# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-multilevel-partials.R's models with other R packages. They are
# here because those packages are not in Suggests.

quiet <- function(expr) suppressMessages(expr)

# Every value within a stated absolute tolerance of multilevLCA's.
expect_multilevlca <- function(actual, expected, covers, quantity, tolerance, key = NULL, note = NULL) {
  expect_reference(as.vector(actual), as.vector(expected), reference = "multilevLCA", covers = covers,
                   quantity = quantity, tolerance = tolerance, measure = "absolute", key = key, note = note)
}

# Names of items by classes, in the order as.vector() reads the matrix.
item_cells <- function() {
  as.vector(outer(step_vars, c("class_1", "class_2"), paste))
}

# Rows of softmax(design %*% gamma): the class probabilities of each row.
class_shares <- function(design, gamma) {
  eta <- design %*% gamma
  shares <- exp(eta - apply(eta, 1L, max))
  shares / rowSums(shares)
}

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

test_that("the single-level two-step estimator matches multilevLCA's multiLCA(fixedpars = 1)", {
  skip_without_reference("multilevLCA")
  data <- stepwise_data()
  steps <- two_step(data, 1L)
  theirs <- multilevLCA::multiLCA(data, Y = step_vars, iT = 2, Z = "z", fixedpars = 1,
                                  verbose = FALSE)
  ours_items <- step_one_items(steps$one, data)
  their_items <- matrix(as.vector(theirs$mPhi), nrow = length(step_vars))
  # multilevLCA orders its classes itself: the same or the other way round.
  same <- sum(abs(ours_items - their_items)) < sum(abs(ours_items[, 2:1] - their_items))
  # 1e-4 and 1e-3 absolute, the tolerances of the original test: two programs' EM maxima.
  expect_multilevlca(if (same) ours_items else ours_items[, 2:1], their_items, "lca()",
                     "step-one item probabilities, single level", 1e-4, key = item_cells(),
                     note = "Package side: the posterior-weighted item means of the lca() fit, which are its item probabilities at a maximum.")
  # Ours is the logit of class 1 against class 2; theirs of its second class
  # against its first.
  ours_logit <- as.vector(steps$two$profile_coefficients)
  expect_multilevlca(if (same) -ours_logit else ours_logit, as.vector(theirs$mGamma), "multilca()",
                     "two-step class logits (intercept, slope), single level", 1e-3)
  expect_multilevlca(as.numeric(logLik(steps$two)), utils::tail(as.vector(theirs$LLKSeries), 1L), "multilca()",
                     "two-step log likelihood, single level", 1e-4)
})

test_that("the two-level two-step estimator matches multilevLCA's multiLCA(fixedpars = 1)", {
  skip_without_reference("multilevLCA")
  data <- stepwise_data()
  steps <- multilevel_steps(data)
  theirs <- multilevLCA::multiLCA(data, Y = step_vars, iT = 2, id_high = "group", iM = 2,
                                  Z = "z", fixedpars = 1, verbose = FALSE)
  # A group-class proportion, and an intercept and a slope per group class.
  expect_identical(as.integer(steps$second$n_parameters), 5L)
  # 1e-4 and 1e-3 absolute, the tolerances of the original test: two programs' EM maxima.
  expect_multilevlca(as.numeric(logLik(steps$second)), utils::tail(as.vector(theirs$LLKSeries), 1L),
                     "multilca()", "two-step log likelihood, two levels", 1e-4)
  expect_multilevlca(sort(group_shares(steps$second)), sort(as.vector(theirs$vOmega)), "multilca()",
                     "two-step group-class proportions, sorted", 1e-3)
  # Sorted, so the comparison does not depend on the order of the group classes.
  expect_multilevlca(sort(as_their_logits(as.vector(steps$second$profile_coefficients),
                                          steps$first, theirs, data)),
                     sort(as.vector(theirs$cGamma)), "multilca()",
                     "two-step class logits per group class, sorted", 1e-3)
  multilevlca_diagnostics("two-step, fixedpars = 1", theirs, data,
                          starting_values(steps$first, what = "measurement"),
                          step_one_items(quiet(lca(data, step_vars, n_classes = 2,
                                                   n_starts = 10, seed = 1, tol = 1e-12)),
                                         data),
                          step_one_items(steps$first, data), steps$second)
})

test_that("multilevLCA's two-stage estimator also holds the group-class proportions", {
  skip_without_reference("multilevLCA")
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
  # 1e-3 and 1e-4 absolute, the tolerances of the original test: two programs' maxima.
  expect_multilevlca(sort(stage_one_shares), sort(as.vector(theirs$vOmega)), "multilca()",
                     "stage-one group-class proportions, sorted", 1e-3)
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
  constrained <- "Package side: the maximum over the class logits, found in the test by stats::optim(), of the likelihood built from the measurement and the group-class proportions of the multilca() fit without the covariate; latents has no call for this estimator."
  expect_multilevlca(-optimum$value, their_likelihood, "multilca()",
                     "two-stage log likelihood, measurement and group-class proportions held", 1e-4,
                     note = constrained)
  expect_multilevlca(sort(as_their_logits(optimum$par, steps$first, theirs, data)),
                     sort(as.vector(theirs$cGamma)), "multilca()",
                     "two-stage class logits per group class, sorted", 1e-3, note = constrained)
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
