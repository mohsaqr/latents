# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Mixture regression with several outcomes and parallel-process (multi-trajectory)
# mixtures: mixture_regression(list(...)). One class variable, each outcome with
# its own formula and family; Gaussian outcomes may share a residual covariance
# (residual_covariance) and have random effects that covary across the outcomes
# (random_cross_covariance).
#
# Data (fixtures/make-multivariate-outcomes.R copies them from the kit
# equivalence/multivariate-outcomes, simulated there by make-data.R, seed 20261212):
#   data/multivariate-outcomes-mvreg.csv     800 rows: x, w, y1, y2, count, binary
#   data/multivariate-outcomes-parallel.csv  400 persons at 3 occasions: a, b, count
#   data/multivariate-outcomes-ex8.6.dat     Mplus User's Guide example 8.6
# References:
#   Mplus 9.1.1 Demo   ML, observed information, 100 starts (20 completed):
#                      the four outcomes of mvreg with the residual covariance of y1
#                      and y2 equal across classes and class-specific; the two
#                      processes of parallel with random intercepts and slopes whose
#                      6 covariances (cross-process included) are equal across
#                      classes, with class-specific random intercepts, and with
#                      class-specific covariances of each process's intercept and
#                      slope (not positive definite in Mplus: a declared
#                      difference); User's Guide example 8.6 with
#                      its residual variances held equal over the occasions.
#                      Three decimals: fixtures/multivariate-outcomes-mplus.json.
#   Latent GOLD 6.1    syntax models of mvreg (independent outcomes; the residual
#                      covariance equal and class-specific) and a three-outcome
#                      multi-trajectory model of parallel (two Gaussian outcomes and
#                      a count per person). Four decimals:
#                      fixtures/multivariate-outcomes-latentgold.json.
#   flexmix            three FLXMRglm components (Gaussian, Poisson, binomial) with a
#                      concomitant variable, and FLXMRglmfix for a slope shared by
#                      the classes.
#   nlme               one class: lme() on the stacked outcomes, the 4 x 4
#                      random-effect covariance and a residual variance per outcome.
#   lcmm               mpjlcmm() of two hlme() processes.
# Tolerances are stated at each comparison: half a unit of the last printed
# decimal plus 1e-4 for a printed value (Mplus 6e-4, Latent GOLD 1.5e-4), and
# the reference's own convergence for a live fit.

mplus <- reference_fixture("fixtures/multivariate-outcomes-mplus.json")
latentgold <- reference_fixture("fixtures/multivariate-outcomes-latentgold.json")
covers <- c("mixture_regression()", "get_results.latents_multivariate_regression()",
            "as.data.frame.latents_multivariate_regression()",
            "logLik.latents_multivariate_regression()",
            "coef.latents_multivariate_regression()",
            "vcov.latents_multivariate_regression()")

predict_covers <- c("mixture_regression()", "predict.latents_multivariate_regression()")

mvreg <- utils::read.csv(reference_data(file.path("data", "multivariate-outcomes-mvreg.csv")))
parallel <- utils::read.csv(reference_data(file.path("data",
                                                     "multivariate-outcomes-parallel.csv")))
ex86 <- local({
  wide <- utils::read.table(reference_data(file.path("data", "multivariate-outcomes-ex8.6.dat")),
                            col.names = c("u", paste0("y", 1:4), "x", "c"))
  wide$id <- seq_len(nrow(wide))
  long <- stats::reshape(wide[c("id", "x", "u", paste0("y", 1:4))], direction = "long",
                         varying = paste0("y", 1:4), v.names = "y", timevar = "time",
                         times = 0:3, idvar = "id")
  # The distal outcome is one value per person: kept on the first occasion.
  long$u[long$time != 0] <- NA
  long
})

# Every estimate of a fit with its standard error, one row per parameter and
# class, on the scales the references print: coefficients, residual and
# random-effect variances and covariances (the delta method for a variance from
# its standard deviation), and the membership logits. A parameter equal across
# the classes is repeated for each class.
ours_rows <- function(fit) {
  classes <- paste0("class_", seq_len(fit$spec$n_classes))
  per_class <- function(rows) {
    shared <- which(rows$class %in% c("all", "common"))
    repeated <- rows[rep(shared, times = length(classes)), ]
    repeated$class <- rep(classes, each = length(shared))
    rbind(rows[setdiff(seq_len(nrow(rows)), shared), ], repeated)
  }
  pair <- function(first, second) {
    ifelse(first <= second, paste(first, second, sep = "~"), paste(second, first, sep = "~"))
  }
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  rows <- data.frame(kind = "coefficient", class = coefficients$class,
                     name = paste(coefficients$outcome, coefficients$term, sep = ":"),
                     estimate = coefficients$estimate, se = coefficients$std_error)
  residual <- as.data.frame(get_results(fit, "residual"))
  sd_rows <- subset(residual, parameter == "sd")
  rows <- rbind(rows, data.frame(kind = "residual", class = sd_rows$class,
                                 name = pair(sd_rows$outcome, sd_rows$outcome),
                                 estimate = sd_rows$estimate^2,
                                 se = 2 * sd_rows$estimate * sd_rows$std_error))
  covariance_rows <- subset(residual, parameter == "covariance")
  rows <- rbind(rows, data.frame(kind = rep("residual", nrow(covariance_rows)),
                                 class = covariance_rows$class,
                                 name = pair(covariance_rows$outcome,
                                             covariance_rows$with_outcome),
                                 estimate = covariance_rows$estimate,
                                 se = covariance_rows$std_error))
  if ("random" %in% names(get_results(fit, "all"))) {
    random <- subset(as.data.frame(get_results(fit, "random")), parameter != "correlation")
    rows <- rbind(rows, data.frame(
      kind = "random", class = random$class,
      name = pair(paste(random$outcome, random$term, sep = ":"),
                  paste(random$with_outcome, random$with_term, sep = ":")),
      estimate = random$estimate, se = random$std_error))
  }
  rows <- per_class(rows)
  membership <- as.data.frame(get_results(fit, "membership"))
  rbind(rows, data.frame(kind = "membership", class = membership$class,
                         name = membership$term, estimate = membership$estimate,
                         se = membership$std_error))
}

# A reference's rows against latents', under the labelling of the classes that
# brings the estimates closest. `rows` has kind, class (the reference's class
# number, NA for a membership logit), name, sign, estimate and se; a membership
# logit of the reference contrasts its class `contrast` with its other class.
compare_rows <- function(fit, rows, reference, which, tolerance, contrast) {
  ours <- ours_rows(fit)
  matched <- lapply(list(1:2, 2:1), function(labels) {
    class <- ifelse(is.na(rows$class), "class_2", paste0("class_", labels[rows$class]))
    # latents' logit is its class 2 against its class 1.
    sign <- ifelse(is.na(rows$class) & labels[[contrast]] == 1L, -rows$sign, rows$sign)
    found <- match(paste(rows$kind, class, rows$name), paste(ours$kind, ours$class, ours$name))
    data.frame(estimate = sign * ours$estimate[found], se = ours$se[found])
  })
  distance <- vapply(matched, \(candidate) sum(abs(candidate$estimate - rows$estimate)),
                     numeric(1))
  expect_reference(sum(!is.na(distance)), 2L, reference = reference, covers = covers,
                   quantity = sprintf("every parameter of the reference has a latents estimate, %s",
                                      which), tolerance = 0)
  chosen <- matched[[which.min(distance)]]
  label <- sprintf("%s %s class %s", rows$kind, rows$name, rows$class)
  invisible(lapply(seq_len(nrow(rows)), function(i) {
    expect_reference(chosen$estimate[[i]], rows$estimate[[i]], reference = reference,
                     covers = covers, tolerance = tolerance,
                     quantity = sprintf("estimate %s, %s", label[[i]], which))
    expect_reference(chosen$se[[i]], rows$se[[i]], reference = reference, covers = covers,
                     tolerance = tolerance,
                     quantity = sprintf("standard error %s, %s", label[[i]], which))
  }))
}

compare_fit <- function(fit, expected, reference, which, tolerance) {
  expect_reference(as.numeric(logLik(fit)), expected$log_likelihood, reference = reference,
                   covers = covers, tolerance = tolerance,
                   quantity = sprintf("log likelihood, %s", which))
  expect_reference(length(coef(fit)), as.integer(expected$n_parameters), reference = reference,
                   covers = covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, %s", which))
}

# Mplus's MODEL RESULTS in the terms of ours_rows(). `factors` names the growth
# factors (outcome:term) and `repeated` the outcomes Mplus holds as one variable
# per occasion (a0, a1, ...); the other variables are outcomes under their own names.
mplus_rows <- function(model, factors = character(), repeated = character()) {
  rows <- mplus$parameters[mplus$parameters$model == model, ]
  lower <- function(text) tolower(text)
  variable <- function(name) ifelse(name %in% names(factors), factors[name], name)
  pair <- function(first, second) {
    ifelse(first <= second, paste(first, second, sep = "~"), paste(second, first, sep = "~"))
  }
  header <- rows$header
  on <- grepl("[.]ON$", header)
  with <- grepl("[.]WITH$", header)
  target <- lower(sub("[.](ON|WITH)$", "", header))
  parameter <- lower(rows$parameter)
  is_factor <- parameter %in% names(factors)
  is_class <- rows$class == "Categorical.Latent.Variables"
  threshold <- header == "Thresholds"
  growth_slope <- on & target %in% names(factors)
  kind <- ifelse(is_class, "membership",
          ifelse(with | header %in% c("Variances", "Residual.Variances"),
                 ifelse(is_factor, "random", "residual"), "coefficient"))
  occasion <- ifelse(sub("[0-9]+$", "", parameter) %in% repeated,
                     sub("[0-9]+$", "", parameter), parameter)
  name <- ifelse(is_class, ifelse(on, parameter, "(Intercept)"),
          ifelse(with, pair(variable(target), variable(parameter)),
          ifelse(kind == "random", pair(variable(parameter), variable(parameter)),
          ifelse(kind == "residual", pair(occasion, occasion),
          ifelse(threshold, paste0(sub("[$]1$", "", parameter), ":(Intercept)"),
          ifelse(growth_slope,
                 # x on the intercept factor is x; x on the slope factor is time:x.
                 ifelse(grepl(":[(]Intercept[)]$", factors[target]),
                        paste(sub(":.*$", "", factors[target]), parameter, sep = ":"),
                        paste(factors[target], parameter, sep = ":")),
          ifelse(on, paste(target, parameter, sep = ":"),
          ifelse(is_factor, variable(parameter), paste0(parameter, ":(Intercept)")))))))))
  rows <- data.frame(kind = kind, class = as.integer(ifelse(is_class, NA, rows$class)),
                     name = unname(name), sign = ifelse(threshold, -1, 1),
                     estimate = rows$estimate, se = rows$se)
  # The residual variance of an outcome is printed once per occasion.
  unique(rows)
}

mvreg_fit <- function(outcomes, families, ...) {
  mixture_regression(lapply(outcomes, \(outcome) stats::reformulate("x", outcome)), mvreg,
                     n_classes = 2, family = families, membership = ~ w, n_starts = 10,
                     seed = 1, tol = 1e-12, ...)
}
four <- c("y1", "y2", "count", "binary")
four_families <- c("gaussian", "gaussian", "poisson", "binomial")
parallel_fit <- function(...) {
  mixture_regression(list(a ~ time, b ~ time), parallel, n_classes = 2, id = "id",
                     class_level = "group", n_starts = 10, seed = 1, tol = 1e-12, ...)
}
growth_factors <- c(ia = "a:(Intercept)", sa = "a:time", ib = "b:(Intercept)", sb = "b:time")

test_that("four outcomes of three families with a residual covariance are Mplus's", {
  invisible(lapply(c("equal", "varying"), function(covariance) {
    which <- paste0("mvreg-", covariance)
    fit <- mvreg_fit(four, four_families, residual_covariance = covariance)
    compare_fit(fit, subset(mplus$fit, model == which), mplus, which, tolerance = 6e-4)
    compare_rows(fit, mplus_rows(which), mplus, which, tolerance = 6e-4, contrast = 1L)
  }))
})

test_that("two parallel growth processes with cross-process covariances are Mplus's", {
  equal <- parallel_fit(random = ~ 1 + time, random_cross_covariance = TRUE,
                        random_covariance = "equal", variance = "equal")
  compare_fit(equal, subset(mplus$fit, model == "parallel-equal"), mplus, "parallel-equal",
              tolerance = 6e-4)
  compare_rows(equal, mplus_rows("parallel-equal", growth_factors, c("a", "b")), mplus, "parallel-equal",
               tolerance = 6e-4, contrast = 1L)
  varying <- parallel_fit(random = "intercept", random_cross_covariance = TRUE,
                          random_covariance = "varying", variance = "varying")
  compare_fit(varying, subset(mplus$fit, model == "parallel-varying"), mplus,
              "parallel-varying", tolerance = 6e-4)
  compare_rows(varying, mplus_rows("parallel-varying", growth_factors, c("a", "b")), mplus,
               "parallel-varying", tolerance = 6e-4, contrast = 1L)
})

test_that("class-specific covariances of the growth factors stop at the boundary Mplus crosses", {
  expected <- subset(mplus$fit, model == "parallel-slopes-varying")
  expect_warning(
    fit <- parallel_fit(random = ~ 1 + time, random_covariance = "varying"),
    class = "latents_random_boundary")
  expect_reference(length(coef(fit)), as.integer(expected$n_parameters), reference = mplus,
                   covers = covers, tolerance = 0,
                   quantity = "number of free parameters, parallel-slopes-varying")
  # Mplus's random-effect covariance of each class from its printed estimates.
  rows <- subset(mplus_rows("parallel-slopes-varying", growth_factors, c("a", "b")), kind == "random")
  smallest <- vapply(1:2, function(class) {
    covariance <- matrix(0, 4L, 4L, dimnames = list(growth_factors, growth_factors))
    mine <- rows[rows$class == class, ]
    at <- do.call(rbind, strsplit(mine$name, "~", fixed = TRUE))
    covariance[at] <- mine$estimate
    covariance[at[, 2:1, drop = FALSE]] <- mine$estimate
    min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(1))
  expect_reference(as.numeric(min(smallest) < 0), 1, reference = mplus, covers = covers,
                   tolerance = 0,
                   quantity = paste("Mplus's covariance of the growth factors has a negative",
                                    "eigenvalue in one class, parallel-slopes-varying"))
  expect_known_difference(
    as.numeric(logLik(fit)), expected$log_likelihood, reference = mplus, covers = covers,
    tolerance = 6e-4, quantity = "log likelihood, parallel-slopes-varying",
    reason = paste(
      "Mplus's estimate of the growth factors' covariance matrix in one class is not",
      "positive semidefinite (its output warns that PSI is not positive definite; the",
      "smallest eigenvalue of the printed matrix is negative). latents estimates the",
      "matrix through its Cholesky factor, stays on the boundary of the positive",
      "semidefinite matrices 0.065 below Mplus's value, warns",
      "(latents_random_boundary) and reports no standard errors there. With random",
      "intercepts only (parallel-varying) and with one covariance for the classes",
      "(parallel-equal) both programs are inside the boundary and agree."))
})

test_that("User's Guide example 8.6, growth with a binary distal outcome, is Mplus's", {
  expect_warning(
    fit <- mixture_regression(list(y = y ~ time + x + x:time, u = u ~ 1), ex86, n_classes = 2,
                              id = "id", class_level = "group",
                              family = c("gaussian", "binomial"),
                              common = list(y = ~ x + x:time), membership = ~ x,
                              random = list(y = ~ 1 + time), random_covariance = "equal",
                              variance = "equal", missing = "omit", n_starts = 10, seed = 1,
                              tol = 1e-12),
    class = "latents_rows_dropped")
  compare_fit(fit, subset(mplus$fit, model == "ex8.6-equal"), mplus, "ex8.6-equal",
              tolerance = 6e-4)
  compare_rows(fit, mplus_rows("ex8.6-equal", c(i = "y:(Intercept)", s = "y:time"), "y"), mplus,
               "ex8.6-equal", tolerance = 6e-4, contrast = 1L)
})

# Latent GOLD's Parameters listing in the terms of ours_rows().
latentgold_rows <- function(model) {
  rows <- latentgold$parameters[latentgold$parameters$model == model, ]
  term <- rows$term
  by_class <- grepl("[|] Cluster[(][0-9][)]$", term)
  class <- as.integer(ifelse(by_class, sub("^.*[|] Cluster[(]([0-9])[)]$", "\\1", term), NA))
  body <- trimws(sub("[|] Cluster[(][0-9][)]$", "", term))
  membership <- grepl("^Cluster[(]2[)] <-", body)
  pair <- function(first, second) {
    ifelse(first <= second, paste(first, second, sep = "~"), paste(second, first, sep = "~"))
  }
  left <- sub("[(]1[)]$", "", trimws(sub("<-.*$|<->.*$", "", body)))
  right <- trimws(sub("^.*(<->|<-)", "", body))
  right <- ifelse(right == "1", "(Intercept)", right)
  name <- ifelse(membership, right,
          ifelse(rows$section == "regression", paste(left, right, sep = ":"),
          ifelse(rows$section == "variance", pair(body, body), pair(left, right))))
  kind <- ifelse(membership, "membership",
                 ifelse(rows$section == "regression", "coefficient", "residual"))
  shared <- which(is.na(class) & !membership)
  rows <- data.frame(kind = kind, class = class, name = name, sign = 1,
                     estimate = rows$estimate, se = rows$se)
  # A parameter without a class is one value for both.
  repeated <- rows[rep(shared, times = 2L), ]
  repeated$class <- rep(1:2, each = length(shared))
  rbind(rows[setdiff(seq_len(nrow(rows)), shared), ], repeated)
}

test_that("several outcomes with and without a residual covariance are Latent GOLD's", {
  independent <- mvreg_fit(c("y1", "count", "binary"), c("gaussian", "poisson", "binomial"))
  compare_fit(independent, subset(latentgold$fit, model == "mvreg-independent"), latentgold,
              "mvreg-independent", tolerance = 1.5e-4)
  compare_rows(independent, latentgold_rows("mvreg-independent"), latentgold,
               "mvreg-independent", tolerance = 1.5e-4, contrast = 2L)
  invisible(lapply(c("equal", "varying"), function(covariance) {
    which <- paste0("mvreg-", covariance)
    fit <- mvreg_fit(four, four_families, residual_covariance = covariance)
    compare_fit(fit, subset(latentgold$fit, model == which), latentgold, which,
                tolerance = 1.5e-4)
    compare_rows(fit, latentgold_rows(which), latentgold, which, tolerance = 1.5e-4,
                 contrast = 2L)
  }))
})

test_that("a multi-trajectory model of two Gaussian outcomes and a count is Latent GOLD's", {
  fit <- mixture_regression(list(a ~ time, b ~ time, count ~ time), parallel, n_classes = 2,
                            family = c("gaussian", "gaussian", "poisson"), id = "id",
                            class_level = "group", n_starts = 10, seed = 1, tol = 1e-12)
  compare_fit(fit, subset(latentgold$fit, model == "multitrajectory"), latentgold,
              "multitrajectory", tolerance = 1.5e-4)
  compare_rows(fit, latentgold_rows("multitrajectory"), latentgold, "multitrajectory",
               tolerance = 1.5e-4, contrast = 2L)
})

test_that("a count and a binary outcome are flexmix's two components", {
  skip_without_reference("flexmix")
  data <- transform(mvreg, success = binary, failure = 1 - binary)
  flexmix_fit <- function(models, concomitant) {
    withr::with_seed(1, flexmix::stepFlexmix(
      ~ x, data = data, k = 2, nrep = 10, verbose = FALSE, model = models,
      concomitant = concomitant, control = list(tolerance = 1e-12, iter.max = 5000)))
  }
  binomial_model <- function() {
    flexmix::FLXMRglm(cbind(success, failure) ~ ., family = "binomial")
  }
  # flexmix's components in latents' order: by the intercept of one outcome.
  by_class <- function(fit, reference, outcome_name, index) {
    ours <- subset(as.data.frame(fit), outcome == outcome_name & class != "common")
    parameters <- flexmix::parameters(reference)[[index]]
    list(ours = order(ours$estimate[ours$term == "(Intercept)"]),
         theirs = order(parameters["coef.(Intercept)", ]))
  }
  estimates <- function(fit, outcome_name, classes) {
    rows <- subset(as.data.frame(fit), outcome == outcome_name)
    unname(vapply(paste0("class_", classes), \(class) rows$estimate[rows$class == class],
                  numeric(2)))
  }
  rows_of <- c("coef.(Intercept)", "coef.x")

  reference <- flexmix_fit(list(flexmix::FLXMRglm(count ~ ., family = "poisson"),
                                binomial_model()), flexmix::FLXPmultinom(~ w))
  fit <- mixture_regression(list(count ~ x, binary ~ x), mvreg, n_classes = 2,
                            family = c("poisson", "binomial"), membership = ~ w,
                            n_starts = 10, seed = 1, tol = 1e-12)
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats4::logLik(reference)),
                   reference = "flexmix", covers = covers, tolerance = 1e-6,
                   quantity = "log likelihood, a count and a binary outcome with a concomitant variable")
  expect_reference(length(coef(fit)), attr(stats4::logLik(reference), "df"),
                   reference = "flexmix", covers = covers, tolerance = 0,
                   quantity = "number of free parameters, a count and a binary outcome")
  order <- by_class(fit, reference, "count", 1L)
  expect_reference(estimates(fit, "count", order$ours),
                   unname(flexmix::parameters(reference)[[1L]][rows_of, order$theirs]),
                   reference = "flexmix", covers = covers, tolerance = 1e-4,
                   quantity = "coefficients of the Poisson outcome by class",
                   note = "flexmix's EM stops on a relative likelihood change of 1e-12")
  expect_reference(estimates(fit, "binary", order$ours),
                   unname(flexmix::parameters(reference)[[2L]][rows_of, order$theirs]),
                   reference = "flexmix", covers = covers, tolerance = 1e-4,
                   quantity = "coefficients of the binomial outcome by class")
  # flexmix's logit is its second component against its first.
  same <- identical(order$ours, order$theirs)
  expect_reference(as.data.frame(get_results(fit, "membership"))$estimate,
                   unname(reference@concomitant@coef[, 2L]) * (if (same) 1 else -1),
                   reference = "flexmix", covers = covers, tolerance = 1e-4,
                   quantity = "membership logit and its slope on the concomitant variable")

  # Predictions against flexmix's own (posterior(), clusters(), predict()), each
  # program at its own estimates: they agree to 1e-4 above, and a probability
  # or a mean moves by no more than that. latents' class j is the flexmix
  # component `component[j]`.
  component <- order$theirs[match(1:2, order$ours)]
  posterior <- predict(fit, type = "posterior")
  expect_reference(c(posterior$probability_class_1, posterior$probability_class_2),
                   as.vector(unname(flexmix::posterior(reference)[, component])),
                   reference = "flexmix", covers = predict_covers, tolerance = 1e-4,
                   quantity = "posterior class probabilities of the 800 rows, a count and a binary outcome")
  expect_reference(posterior$posterior,
                   apply(flexmix::posterior(reference), 1L, max), reference = "flexmix",
                   covers = predict_covers, tolerance = 1e-4,
                   quantity = "posterior probability of the most likely class, a count and a binary outcome")
  expect_reference(predict(fit, type = "class")$class,
                   match(flexmix::clusters(reference), component), reference = "flexmix",
                   covers = predict_covers, tolerance = 0,
                   quantity = "most likely class of the 800 rows, a count and a binary outcome")
  by_component <- flexmix::predict(reference)
  class_response <- predict(fit, type = "class_response")
  ours_mean <- function(table, outcome_name, class_name = NULL) {
    rows <- table$outcome == outcome_name &
      (if (is.null(class_name)) TRUE else table$class == class_name)
    table$fitted[rows][order(table$row[rows])]
  }
  invisible(lapply(1:2, function(class) {
    theirs <- by_component[[sprintf("Comp.%d", component[[class]])]]
    expect_reference(c(ours_mean(class_response, "count", sprintf("class_%d", class)),
                       ours_mean(class_response, "binary", sprintf("class_%d", class))),
                     as.vector(unname(theirs)), reference = "flexmix",
                     covers = predict_covers, tolerance = 1e-4,
                     quantity = sprintf("expected count and probability of every row in class %d",
                                        class))
  }))
  # flexmix weights its components' means by the concomitant model's priors.
  aggregated <- flexmix::predict(reference, aggregate = TRUE)
  response <- predict(fit, type = "response")
  expect_reference(c(ours_mean(response, "count"), ours_mean(response, "binary")),
                   c(aggregated[[1L]][, 1L], aggregated[[2L]][, 1L]), reference = "flexmix",
                   covers = predict_covers, tolerance = 1e-4,
                   quantity = "expected count and probability of every row over the classes' priors")

  shared <- flexmix_fit(list(flexmix::FLXMRglmfix(count ~ 1, fixed = ~ x, family = "poisson"),
                             binomial_model()), flexmix::FLXPconstant())
  fit_shared <- mixture_regression(list(count ~ x, binary ~ x), mvreg, n_classes = 2,
                                   family = c("poisson", "binomial"),
                                   common = list(count = ~ x), n_starts = 10, seed = 1,
                                   tol = 1e-12)
  expect_reference(as.numeric(logLik(fit_shared)), as.numeric(stats4::logLik(shared)),
                   reference = "flexmix", covers = covers, tolerance = 1e-6,
                   quantity = "log likelihood, a count slope shared by the classes (FLXMRglmfix)")
  expect_reference(subset(as.data.frame(fit_shared), outcome == "count" & term == "x")$estimate,
                   unname(flexmix::parameters(shared)[[1L]]["coef.x", 1L]),
                   reference = "flexmix", covers = covers, tolerance = 1e-4,
                   quantity = "the count slope shared by the classes (FLXMRglmfix)")
  order_shared <- by_class(fit_shared, shared, "binary", 2L)
  expect_reference(estimates(fit_shared, "binary", order_shared$ours),
                   unname(flexmix::parameters(shared)[[2L]][rows_of, order_shared$theirs]),
                   reference = "flexmix", covers = covers, tolerance = 1e-4,
                   quantity = "coefficients of the binomial outcome by class, shared count slope")
})

test_that("with a Gaussian outcome flexmix stops beside the maximum: its sigma is not the ML one", {
  skip_without_reference("flexmix")
  data <- transform(mvreg, success = binary, failure = 1 - binary)
  reference <- withr::with_seed(1, flexmix::stepFlexmix(
    ~ x, data = data, k = 2, nrep = 10, verbose = FALSE,
    model = list(flexmix::FLXMRglm(y1 ~ .), flexmix::FLXMRglm(count ~ ., family = "poisson"),
                 flexmix::FLXMRglm(cbind(success, failure) ~ ., family = "binomial")),
    concomitant = flexmix::FLXPmultinom(~ w),
    control = list(tolerance = 1e-12, iter.max = 5000)))
  fit <- mixture_regression(list(y1 ~ x, count ~ x, binary ~ x), mvreg, n_classes = 2,
                            family = c("gaussian", "poisson", "binomial"), membership = ~ w,
                            n_starts = 10, seed = 1, tol = 1e-12)
  # latents' parameter vector at flexmix's estimates, flexmix's first
  # component as latents' first class.
  parameters <- flexmix::parameters(reference)
  outcomes <- c("y1", "count", "binary")
  theta <- coef(fit)
  theta[] <- NA_real_
  for_class <- function(index, row) {
    stats::setNames(unname(parameters[[index]][row, ]),
                    sprintf("%s.coefficient.class_%d.%s", outcomes[[index]], 1:2,
                            sub("^coef[.]", "", row)))
  }
  values <- c(unlist(lapply(1:3, \(index) c(for_class(index, "coef.(Intercept)"),
                                           for_class(index, "coef.x")))),
              stats::setNames(log(unname(parameters[[1L]]["sigma", ])),
                              sprintf("y1.log_sigma.class_%d", 1:2)),
              stats::setNames(unname(reference@concomitant@coef[, 2L]),
                              c("membership.class_2.(Intercept)", "membership.class_2.w")))
  theta[names(values)] <- values
  expect_reference(sum(is.na(theta)), 0L, reference = "flexmix", covers = covers, tolerance = 0,
                   quantity = "every latents parameter has a flexmix estimate, three outcomes")
  at_flexmix <- latents:::.mvr_expectation(fit$spec, latents:::.mvr_unpack(fit$spec, theta, fit$params))
  expect_reference(at_flexmix$log_likelihood, as.numeric(stats4::logLik(reference)),
                   reference = "flexmix", covers = covers, tolerance = 1e-8,
                   quantity = "latents' log likelihood at flexmix's estimates, three outcomes")
  expect_known_difference(
    as.numeric(logLik(fit)), as.numeric(stats4::logLik(reference)), reference = "flexmix",
    covers = covers, tolerance = 1e-6,
    quantity = "log likelihood at each program's own estimates, three outcomes",
    reason = paste(
      "flexmix's M step for a Gaussian component divides the weighted residual sum of",
      "squares by the component's weight less the number of coefficients (FLXMRglm's",
      "sigma), which is not the maximum-likelihood update: its fixed point is beside the",
      "maximum and its likelihood 0.0016 lower. latents' likelihood at flexmix's",
      "estimates reproduces flexmix's value, and without the Gaussian outcome the two",
      "programs agree to 1e-6."))
})

test_that("one class of two processes is nlme's bivariate growth model", {
  skip_without_reference("nlme")
  stacked <- rbind(data.frame(id = parallel$id, time = parallel$time, y = parallel$a, o = "a"),
                   data.frame(id = parallel$id, time = parallel$time, y = parallel$b, o = "b"))
  stacked$da <- as.numeric(stacked$o == "a")
  stacked$db <- 1 - stacked$da
  reference <- nlme::lme(
    y ~ 0 + da + da:time + db + db:time, random = ~ 0 + da + da:time + db + db:time | id,
    weights = nlme::varIdent(form = ~ 1 | o), data = stacked, method = "ML",
    control = nlme::lmeControl(msMaxIter = 500, opt = "optim", msTol = 1e-12,
                               tolerance = 1e-10))
  fit <- mixture_regression(list(a ~ time, b ~ time), parallel, n_classes = 1, id = "id",
                            class_level = "group", random = ~ 1 + time,
                            random_cross_covariance = TRUE, tol = 1e-12)
  expect_reference(as.numeric(logLik(fit)), as.numeric(logLik(reference)), reference = "nlme",
                   covers = covers, tolerance = 1e-6,
                   quantity = "log likelihood, one class of two processes")
  theirs <- nlme::fixef(reference)[c("da", "da:time", "db", "time:db")]
  expect_reference(as.data.frame(fit)$estimate, unname(theirs), reference = "nlme",
                   covers = covers, tolerance = 1e-5,
                   quantity = "fixed effects of the two processes")
  errors <- sqrt(diag(stats::vcov(reference)))[c("da", "da:time", "db", "time:db")]
  # nlme's errors are conditional on the covariance parameters; with a
  # balanced design the fixed effects are orthogonal to them.
  expect_reference(as.data.frame(fit)$std_error, unname(errors), reference = "nlme",
                   covers = covers, tolerance = 1e-5,
                   quantity = "standard errors of the fixed effects of the two processes")
  covariance <- nlme::getVarCov(reference)
  labels <- c("a:(Intercept)" = "da", "a:time" = "da:time", "b:(Intercept)" = "db",
              "b:time" = "time:db")
  random <- subset(as.data.frame(get_results(fit, "random")), parameter != "correlation")
  at <- cbind(labels[paste(random$outcome, random$term, sep = ":")],
              labels[paste(random$with_outcome, random$with_term, sep = ":")])
  expect_reference(random$estimate, unname(unclass(covariance)[at]), reference = "nlme",
                   covers = covers, tolerance = 1e-4,
                   quantity = "the 10 variances and covariances of the four random effects",
                   note = "nlme's optimizer (optim, msTol 1e-12) leaves the variances at 1e-5")
  ratio <- stats::coef(reference$modelStruct$varStruct, unconstrained = FALSE)
  expect_reference(as.data.frame(get_results(fit, "residual"))$estimate,
                   unname(stats::sigma(reference) * c(1, ratio)), reference = "nlme",
                   covers = covers, tolerance = 1e-5,
                   quantity = "residual standard deviation of each process")
})

test_that("two processes with their own random effects are lcmm's mpjlcmm", {
  skip_without_reference("lcmm")
  one_a <- lcmm::hlme(a ~ time, random = ~ time, subject = "id", ng = 1, data = parallel,
                      verbose = FALSE)
  one_b <- lcmm::hlme(b ~ time, random = ~ time, subject = "id", ng = 1, data = parallel,
                      verbose = FALSE)
  two_a <- lcmm::hlme(a ~ time, mixture = ~ time, random = ~ time, subject = "id", ng = 2,
                      data = parallel, B = one_a, verbose = FALSE)
  two_b <- lcmm::hlme(b ~ time, mixture = ~ time, random = ~ time, subject = "id", ng = 2,
                      data = parallel, B = one_b, verbose = FALSE)
  reference <- lcmm::mpjlcmm(longitudinal = list(two_a, two_b), subject = "id", ng = 2,
                             data = parallel, verbose = FALSE, convB = 1e-8, convL = 1e-8,
                             convG = 1e-8, maxiter = 500)
  fit <- parallel_fit(random = ~ 1 + time, random_covariance = "equal", variance = "equal")
  expect_reference(reference$conv, 1L, reference = "lcmm", covers = covers, tolerance = 0,
                   quantity = "mpjlcmm converged on its three criteria")
  # lcmm's Fortran takes log(2 * pi) from a single-precision pi: each of the
  # 2400 observed values adds half the difference of the two logarithms.
  single_pi <- readBin(writeBin(pi, raw(), size = 4L), "numeric", size = 4L)
  shift <- -0.5 * 2 * nrow(parallel) * (log(2 * single_pi) - log(2 * pi))
  expect_reference(as.numeric(logLik(fit)) + shift, reference$loglik, reference = "lcmm",
                   covers = covers, tolerance = 1e-7,
                   quantity = paste("log likelihood, two processes without cross-process",
                                    "covariances, with lcmm's single-precision pi"))
  expect_known_difference(
    as.numeric(logLik(fit)), reference$loglik, reference = "lcmm", covers = covers,
    tolerance = 1e-7,
    quantity = "log likelihood, two processes without cross-process covariances",
    reason = paste(
      "lcmm's normal density uses log(2 * pi) with pi in single precision (3.14159274):",
      "its log likelihood is 1200 * (log(2 * 3.14159274) - log(2 * pi)) = 3.3e-5 lower",
      "at the same estimates, which agree with latents' to 1e-6."))
  expect_reference(length(coef(fit)), length(reference$best), reference = "lcmm",
                   covers = covers, tolerance = 0,
                   quantity = "number of free parameters, two processes")
  # mpjlcmm's vector: the class logit, then per process the intercepts of the
  # classes, their slopes, the random-effect covariance (variance, covariance,
  # variance) and the residual standard deviation. Its classes in latents'
  # order: by the intercept of a.
  best <- unname(reference$best)
  errors <- unname(sqrt(diag(stats::vcov(reference))))
  ours <- as.data.frame(fit)
  reversed <- order(best[2:3])[[1L]] !=
    order(subset(ours, outcome == "a" & term == "(Intercept)")$estimate)[[1L]]
  classes <- if (reversed) 2:1 else 1:2
  process <- function(first) {
    c(first + classes[[1L]] - 1L, first + 2L + classes[[1L]] - 1L,
      first + classes[[2L]] - 1L, first + 2L + classes[[2L]] - 1L)
  }
  index <- c(process(2L), process(10L))
  expect_reference(ours$estimate, best[index], reference = "lcmm", covers = covers,
                   tolerance = 1e-6,
                   quantity = "class-specific intercepts and slopes of the two processes")
  expect_reference(ours$std_error, errors[index], reference = "lcmm", covers = covers,
                   tolerance = 1e-5,
                   quantity = "standard errors of the class-specific intercepts and slopes")
  random <- subset(as.data.frame(get_results(fit, "random")), parameter != "correlation")
  expect_reference(random$estimate, best[c(6:8, 14:16)], reference = "lcmm", covers = covers,
                   tolerance = 1e-6,
                   quantity = "variances and covariance of each process's random effects")
  membership <- as.data.frame(get_results(fit, "membership"))
  expect_reference(membership$estimate, if (reversed) best[[1L]] else -best[[1L]],
                   reference = "lcmm", covers = covers, tolerance = 1e-6,
                   quantity = "membership logit, two processes")
  expect_reference(membership$std_error, errors[[1L]], reference = "lcmm", covers = covers,
                   tolerance = 1e-5,
                   quantity = "standard error of the membership logit, two processes")
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_reference(residual$estimate, abs(best[c(9L, 17L)]), reference = "lcmm",
                   covers = covers, tolerance = 1e-6,
                   quantity = "residual standard deviation of each process (lcmm)")
  expect_reference(residual$std_error, errors[c(9L, 17L)], reference = "lcmm",
                   covers = covers, tolerance = 1e-5,
                   quantity = "standard error of the residual standard deviation of each process")
  # mpjlcmm's posterior class probabilities (pprob: the person, the most
  # likely class, one column per class), each program at its own estimates,
  # which agree to 1e-6: a probability moves by a few times that.
  posterior <- predict(fit, type = "posterior")
  theirs <- reference$pprob[match(posterior$id, reference$pprob$id), ]
  columns <- if (reversed) 4:3 else 3:4
  expect_reference(c(posterior$probability_class_1, posterior$probability_class_2),
                   unlist(theirs[columns], use.names = FALSE), reference = "lcmm",
                   covers = predict_covers, tolerance = 1e-5,
                   quantity = "posterior class probabilities of the 400 persons, two processes")
  expect_reference(predict(fit, type = "class")$class,
                   if (reversed) 3L - as.integer(theirs$class) else as.integer(theirs$class),
                   reference = "lcmm", covers = predict_covers, tolerance = 0,
                   quantity = "most likely class of the 400 persons, two processes")
})


test_that("predictions of four outcomes are the class means and Bayes' rule written out", {
  # From the model's definition and the estimates in the fit's tables alone:
  # in class k the two Gaussian outcomes are bivariate normal about their
  # regression lines, the count is Poisson with a log link and the binary
  # outcome Bernoulli with a logit link, independent of the Gaussian pair; the
  # class has prior probability plogis(+-(g0 + g1 w)). Exact arithmetic on both
  # sides: 1e-10.
  classes <- c("class_1", "class_2")
  invisible(lapply(c("equal", "varying"), function(covariance) {
    fit <- mvreg_fit(four, four_families, residual_covariance = covariance)
    rows <- ours_rows(fit)
    value <- function(kind, class, name) {
      found <- rows$estimate[rows$kind == kind & rows$class == class & rows$name == name]
      stopifnot("one estimate of that name" = length(found) == 1L)
      found
    }
    eta <- function(outcome, class) {
      value("coefficient", class, paste0(outcome, ":(Intercept)")) +
        value("coefficient", class, paste0(outcome, ":x")) * mvreg$x
    }
    means <- lapply(classes, function(class) {
      cbind(y1 = eta("y1", class), y2 = eta("y2", class), count = exp(eta("count", class)),
            binary = stats::plogis(eta("binary", class)))
    })
    log_density <- vapply(seq_along(classes), function(k) {
      v1 <- value("residual", classes[[k]], "y1~y1")
      v2 <- value("residual", classes[[k]], "y2~y2")
      c12 <- value("residual", classes[[k]], "y1~y2")
      r1 <- mvreg$y1 - means[[k]][, "y1"]
      r2 <- mvreg$y2 - means[[k]][, "y2"]
      determinant <- v1 * v2 - c12^2
      -log(2 * pi) - 0.5 * log(determinant) -
        0.5 * (v2 * r1^2 - 2 * c12 * r1 * r2 + v1 * r2^2) / determinant +
        stats::dpois(mvreg$count, means[[k]][, "count"], log = TRUE) +
        stats::dbinom(mvreg$binary, 1L, means[[k]][, "binary"], log = TRUE)
    }, numeric(nrow(mvreg)))
    logit <- value("membership", "class_2", "(Intercept)") +
      value("membership", "class_2", "w") * mvreg$w
    prior <- cbind(1 - stats::plogis(logit), stats::plogis(logit))
    joint <- prior * exp(log_density - apply(log_density, 1L, max))
    bayes <- joint / rowSums(joint)
    reference <- "independent: class means and Bayes' rule from the model's definition, base R"
    label <- sprintf("four outcomes, %s residual covariance", covariance)

    posterior <- predict(fit, type = "posterior")
    expect_reference(c(posterior$probability_class_1, posterior$probability_class_2),
                     as.vector(bayes), reference = reference, covers = predict_covers,
                     tolerance = 1e-10,
                     quantity = sprintf("posterior class probabilities, %s", label))
    expect_reference(posterior$posterior, apply(bayes, 1L, max), reference = reference,
                     covers = predict_covers, tolerance = 1e-10,
                     quantity = sprintf("posterior probability of the most likely class, %s", label))
    expect_reference(predict(fit, type = "class")$class, max.col(bayes, ties.method = "first"),
                     reference = reference, covers = predict_covers, tolerance = 0,
                     quantity = sprintf("most likely class, %s", label))
    # One row per outcome, class and data row, in that order.
    class_response <- predict(fit, type = "class_response")
    expected <- do.call(rbind, lapply(four, function(outcome) {
      data.frame(outcome = outcome, row = rep(seq_len(nrow(mvreg)), 2L),
                 class = rep(classes, each = nrow(mvreg)), prior = as.vector(prior),
                 fitted = c(means[[1L]][, outcome], means[[2L]][, outcome]))
    }))
    expect_reference(class_response[c("outcome", "row", "class", "prior", "fitted")], expected,
                     reference = reference, covers = predict_covers, tolerance = 1e-10,
                     key = c("outcome", "row", "class"),
                     quantity = sprintf("prior and mean of every outcome in every class, %s", label))
    response <- predict(fit, type = "response")
    mixed <- prior[, 1L] * means[[1L]] + prior[, 2L] * means[[2L]]
    expect_reference(response[c("outcome", "row", "fitted")],
                     data.frame(outcome = rep(four, each = nrow(mvreg)),
                                row = rep(seq_len(nrow(mvreg)), length(four)),
                                fitted = as.vector(mixed[, four])),
                     reference = reference, covers = predict_covers, tolerance = 1e-10,
                     key = c("outcome", "row"),
                     quantity = sprintf("mean of every outcome over the classes' priors, %s", label))
  }))
})
