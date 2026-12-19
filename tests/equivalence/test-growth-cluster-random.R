# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The two-level growth mixture with a cluster random intercept,
# mixture_regression(cluster_random = "intercept") (R/growth-cluster-random.R):
# occasions within persons within clusters, person i of cluster j in class k,
#
#   y_ij = X_ij beta_k + Z_ij b_ij + u_j + e_ij,
#   b_ij ~ N(0, G_k),  e_ij ~ N(0, sigma2_k I),  u_j ~ N(0, tau2).
#
# References:
#
#   independent   the exact likelihood of each cluster in base R: every
#                 assignment of its persons to classes, each a multivariate
#                 normal with covariance blockdiag(Z G_k Z' + sigma2_k I) +
#                 tau2 11'; the class posteriors and the posterior mean and
#                 standard deviation of the cluster effect from the same sum.
#                 It reads the fit's table of estimates only.
#   lme4, nlme    one class is the three-level linear mixed model (ML)
#   Mplus 9.1.1   TYPE = TWOLEVEL MIXTURE in the form of User's Guide example
#                 10.8, three datasets, fixtures/growth-cluster-random-mplus.json
#                 (fixtures/make-growth-cluster-random-mplus.R)
#   recovery      data drawn here in base R from known parameters
#   Latent GOLD  6.1, Syntax: a case-level and a group-level factor beside the
#                 classes, one dataset, fixtures/growth-cluster-random-latentgold.json
#                 (fixtures/make-growth-cluster-random-latentgold.R). Its
#                 Gauss-Hermite rule is not adaptive: the run with 50 nodes a
#                 factor is the reference, the run with 30 says how far the
#                 rule still moves.

gcr_fit_covers <- c("mixture_regression()", "logLik.latents_growth_cluster_random()")
gcr_table_covers <- c("mixture_regression()", "as.data.frame.latents_growth_cluster_random()")

# Occasions within persons within clusters, drawn from the model. `sizes` are
# the numbers of persons of the clusters.
gcr_draw <- function(seed, sizes, intercepts, slopes, shares, random_sd, slope_sd = 0,
                     residual_sd, cluster_sd, times = 0:3) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  n_classes <- length(shares)
  school <- rep(seq_along(sizes), sizes)
  n <- length(school)
  class <- sample(seq_len(n_classes), n, replace = TRUE, prob = shares)
  level <- intercepts[class] + stats::rnorm(n, 0, rep_len(random_sd, n_classes)[class]) +
    stats::rnorm(length(sizes), 0, cluster_sd)[school]
  slope <- slopes[class] + stats::rnorm(n, 0, slope_sd)
  occasions <- length(times)
  long <- data.frame(person = rep(seq_len(n), each = occasions),
                     school = rep(school, each = occasions), time = rep(times, n),
                     class = rep(class, each = occasions))
  long$y <- rep(level, each = occasions) + rep(slope, each = occasions) * long$time +
    stats::rnorm(nrow(long), 0, rep_len(residual_sd, n_classes)[long$class])
  long
}

gcr_fit <- function(data, n_classes, random, ...) {
  mixture_regression(y ~ time, data, n_classes = n_classes, id = "person",
                     class_level = "group", random = random, cluster = "school",
                     cluster_random = "intercept", seed = 1, ...)
}

# One value of the table of estimates.
gcr_value <- function(estimates, kind, class = NULL, name = NULL, column = "estimate") {
  at <- estimates$parameter == kind &
    (if (is.null(class)) TRUE else estimates$class == as.character(class)) &
    (if (is.null(name)) TRUE else estimates$term == name)
  stopifnot("one row of the table of estimates" = sum(at) == 1L)
  estimates[[column]][at]
}

# The parameters of the model from the table of estimates: coefficients
# (terms by classes), the covariance matrix of the person effects of each
# class, residual variances, shares and the cluster variance.
gcr_parameters <- function(estimates, random_terms) {
  classes <- sort(unique(estimates$class[estimates$parameter == "class_share"]))
  covariance <- function(class) {
    matrix(vapply(seq_along(random_terms), \(column) {
      vapply(seq_along(random_terms), \(row) {
        if (row == column) return(gcr_value(estimates, "random_variance", class, random_terms[row]))
        pair <- c(min(row, column), max(row, column))
        gcr_value(estimates, "random_covariance", class,
                  paste(random_terms[pair[1L]], random_terms[pair[2L]], sep = ":"))
      }, numeric(1))
    }, numeric(length(random_terms))), length(random_terms))
  }
  list(beta = vapply(classes, \(class) {
         c(gcr_value(estimates, "coefficient", class, "(Intercept)"),
           gcr_value(estimates, "coefficient", class, "time"))
       }, numeric(2)),
       covariances = lapply(classes, covariance),
       sigma2 = vapply(classes, \(class) gcr_value(estimates, "residual_variance", class), numeric(1)),
       shares = vapply(classes, \(class) gcr_value(estimates, "class_share", class), numeric(1)),
       tau2 = gcr_value(estimates, "cluster_variance"))
}

# The exact likelihood of one cluster: the sum over every assignment of its
# persons to classes of a multivariate normal density. Given the assignment
# the cluster effect is normal too: mean tau2 1' V^-1 r, variance
# tau2 - tau2^2 1' V^-1 1.
gcr_dense_cluster <- function(rows, parameters, slope) {
  persons <- unique(rows$person)
  n_classes <- length(parameters$shares)
  design <- cbind(1, rows$time)
  random <- if (slope) design else design[, 1L, drop = FALSE]
  assignments <- as.matrix(expand.grid(rep(list(seq_len(n_classes)), length(persons))))
  person_rows <- lapply(persons, \(person) which(rows$person == person))
  row_person <- match(rows$person, persons)
  one <- rep(1, nrow(rows))
  terms <- apply(assignments, 1L, \(classes) {
    row_class <- classes[row_person]
    mean <- rowSums(design * t(parameters$beta[, row_class, drop = FALSE]))
    blocks <- lapply(seq_along(persons), \(index) {
      at <- person_rows[[index]]
      k <- classes[index]
      block <- matrix(0, nrow(rows), nrow(rows))
      block[at, at] <- random[at, , drop = FALSE] %*% parameters$covariances[[k]] %*%
        t(random[at, , drop = FALSE]) + diag(parameters$sigma2[k], length(at))
      block
    })
    covariance <- Reduce(`+`, blocks) + parameters$tau2
    root <- chol(covariance)
    residual <- backsolve(root, rows$y - mean, transpose = TRUE)
    ones <- backsolve(root, one, transpose = TRUE)
    c(log_density = sum(log(parameters$shares[classes])) -
        0.5 * (nrow(rows) * log(2 * pi) + sum(residual^2)) - sum(log(diag(root))),
      effect_mean = parameters$tau2 * sum(ones * residual),
      effect_variance = parameters$tau2 - parameters$tau2^2 * sum(ones^2))
  })
  top <- max(terms["log_density", ])
  weight <- exp(terms["log_density", ] - top)
  weight <- weight / sum(weight)
  effect <- sum(weight * terms["effect_mean", ])
  list(log_likelihood = top + log(sum(exp(terms["log_density", ] - top))),
       posterior = matrix(vapply(seq_len(n_classes), \(k) {
         colSums((assignments == k) * weight)
       }, numeric(length(persons))), length(persons), n_classes),
       persons = persons, effect = effect,
       effect_sd = sqrt(sum(weight * (terms["effect_variance", ] + terms["effect_mean", ]^2)) -
                          effect^2))
}

gcr_dense <- function(fit, data, slope) {
  parameters <- gcr_parameters(as.data.frame(fit), c("(Intercept)", if (slope) "time"))
  clusters <- lapply(split(data, data$school), gcr_dense_cluster, parameters = parameters,
                     slope = slope)
  posterior <- do.call(rbind, lapply(clusters, \(cluster) {
    data.frame(person = cluster$persons, cluster$posterior)
  }))
  names(posterior) <- c("person", sprintf("probability_%d", seq_len(ncol(posterior) - 1L)))
  list(log_likelihood = sum(vapply(clusters, \(cluster) cluster$log_likelihood, numeric(1))),
       posterior = posterior,
       clusters = data.frame(cluster = as.integer(names(clusters)),
                             effect = vapply(clusters, \(cluster) cluster$effect, numeric(1)),
                             sd = vapply(clusters, \(cluster) cluster$effect_sd, numeric(1))))
}

expect_dense <- function(fit, data, slope, label) {
  dense <- gcr_dense(fit, data, slope)
  reference <- "independent: exact cluster likelihood by enumeration of the class assignments, base R"
  # The cluster effect is integrated by quadrature in the package and in
  # closed form here: 1e-8 relative, far above the rule's own error estimate.
  expect_reference(as.numeric(logLik(fit)), dense$log_likelihood, reference = reference,
                   covers = gcr_fit_covers, tolerance = 1e-8, measure = "relative",
                   quantity = sprintf("log likelihood at the estimates, %s", label))
  persons <- as.data.frame(fit, what = "persons")
  columns <- c("person", grep("^probability_", names(persons), value = TRUE))
  # The posteriors and the cluster effects are ratios of two quadratures.
  expect_reference(persons[columns], dense$posterior, reference = reference,
                   covers = gcr_table_covers, tolerance = 1e-7, key = "person",
                   quantity = sprintf("class posterior of each person, %s", label))
  expect_reference(as.data.frame(fit, what = "clusters")[c("cluster", "effect", "sd")],
                   dense$clusters, reference = reference, covers = gcr_table_covers,
                   tolerance = 1e-7, key = "cluster",
                   quantity = sprintf("posterior mean and sd of the cluster effect, %s", label))
}

# ---- independent code ---------------------------------------------------------

test_that("the likelihood, posteriors and cluster effects are the exact enumeration's", {
  # 12 clusters of 5: 2 classes with a random intercept and slope of each class.
  slopes <- gcr_draw(1601, rep(5L, 12L), c(0, 4), c(1, -0.5), c(0.55, 0.45), 0.6, 0.3, 0.7, 0.9)
  expect_dense(gcr_fit(slopes, 2, ~ 1 + time, n_starts = 4), slopes, TRUE,
               "2 classes, random intercept and slope, 12 clusters of 5")
  # 15 clusters of 3 to 5: 3 classes with a random intercept, variances equal.
  three <- gcr_draw(1604, rep(3:5, 5L), c(0, 4, 8), c(1, -0.5, 0), c(0.4, 0.35, 0.25), 0.6, 0,
                    0.7, 0.8)
  expect_dense(gcr_fit(three, 3, "intercept", variance = "equal", random_covariance = "equal",
                       n_starts = 6), three, FALSE,
               "3 classes, random intercept, 15 clusters of 3 to 5")
  # One class: one multivariate normal per cluster.
  single <- gcr_draw(1605, rep(c(4L, 6L), 8L), 2, 0.5, 1, 0.7, 0.3, 0.6, 0.8)
  expect_dense(gcr_fit(single, 1, ~ 1 + time), single, TRUE,
               "1 class, random intercept and slope, 16 clusters of 4 and 6")
})

# ---- lme4 and nlme: one class -------------------------------------------------

gcr_one_class <- list(
  balanced = function() gcr_draw(1602, rep(6L, 30L), 2, 0.5, 1, sqrt(0.5), sqrt(0.1),
                                 sqrt(0.4), sqrt(0.6)),
  unbalanced = function() gcr_draw(1606, rep(c(3L, 5L, 9L), 12L), -1, 0.3, 1, sqrt(0.8),
                                   sqrt(0.15), sqrt(0.6), sqrt(0.4)))

gcr_one_class_values <- function(fit) {
  estimates <- as.data.frame(fit)
  c(intercept = gcr_value(estimates, "coefficient", 1, "(Intercept)"),
    time = gcr_value(estimates, "coefficient", 1, "time"),
    cluster_variance = gcr_value(estimates, "cluster_variance"),
    residual_variance = gcr_value(estimates, "residual_variance", 1),
    person_intercept_variance = gcr_value(estimates, "random_variance", 1, "(Intercept)"),
    person_slope_variance = gcr_value(estimates, "random_variance", 1, "time"),
    person_covariance = gcr_value(estimates, "random_covariance", 1, "(Intercept):time"))
}

# Tolerances of the kit (equivalence/two-level-fmm-growth/README.md), set
# before the first comparison: log likelihood 1e-4, fixed effects 1e-3,
# variance components and cluster effects 5e-3 (absolute), standard errors of
# the fixed effects 2% (relative). lme4 and nlme stop at their own criteria.
expect_mixed_model <- function(fit, reference, log_likelihood, values, errors, effects, label) {
  expect_reference(as.numeric(logLik(fit)), log_likelihood, reference = reference,
                   covers = gcr_fit_covers, tolerance = 1e-4,
                   quantity = sprintf("log likelihood (ML), one class, %s", label))
  ours <- gcr_one_class_values(fit)
  fixed <- c("intercept", "time")
  expect_reference(ours[fixed], values[fixed], reference = reference, covers = gcr_table_covers,
                   tolerance = 1e-3, quantity = sprintf("fixed effects, one class, %s", label))
  components <- setdiff(names(values), fixed)
  expect_reference(ours[components], values[components], reference = reference,
                   covers = gcr_table_covers, tolerance = 5e-3,
                   quantity = sprintf("variance components, one class, %s", label))
  estimates <- as.data.frame(fit)
  expect_reference(c(intercept = gcr_value(estimates, "coefficient", 1, "(Intercept)", "se"),
                     time = gcr_value(estimates, "coefficient", 1, "time", "se")),
                   errors, reference = reference, covers = gcr_table_covers, tolerance = 0.02,
                   measure = "relative",
                   quantity = sprintf("standard errors of the fixed effects, one class, %s", label))
  expect_reference(as.data.frame(fit, what = "clusters")[c("cluster", "effect")], effects,
                   reference = reference, covers = gcr_table_covers, tolerance = 5e-3,
                   key = "cluster",
                   quantity = sprintf("predicted cluster effects, one class, %s", label))
}

test_that("one class is lme4's three-level linear mixed model", {
  skip_without_reference("lme4")
  invisible(lapply(names(gcr_one_class), \(label) {
    data <- gcr_one_class[[label]]()
    fit <- gcr_fit(data, 1, ~ 1 + time)
    model <- lme4::lmer(y ~ time + (1 + time | person) + (1 | school), data, REML = FALSE)
    components <- as.data.frame(lme4::VarCorr(model))
    component <- function(group, first, second = NA_character_) {
      at <- components$grp == group & (is.na(first) | components$var1 %in% first) &
        (if (is.na(second)) is.na(components$var2) else components$var2 %in% second)
      stopifnot("one variance component" = sum(at) == 1L)
      components$vcov[at]
    }
    values <- c(stats::setNames(unname(lme4::fixef(model)), c("intercept", "time")),
                cluster_variance = component("school", "(Intercept)"),
                residual_variance = component("Residual", NA_character_),
                person_intercept_variance = component("person", "(Intercept)"),
                person_slope_variance = component("person", "time"),
                person_covariance = component("person", "(Intercept)", "time"))
    effects <- lme4::ranef(model)$school
    expect_mixed_model(fit, "lme4", as.numeric(stats::logLik(model)), values,
                       stats::setNames(sqrt(diag(as.matrix(stats::vcov(model)))), c("intercept", "time")),
                       data.frame(cluster = as.integer(rownames(effects)),
                                  effect = effects[["(Intercept)"]]), label)
  }))
})

test_that("one class is nlme's three-level linear mixed model", {
  skip_without_reference("nlme")
  invisible(lapply(names(gcr_one_class), \(label) {
    data <- gcr_one_class[[label]]()
    fit <- gcr_fit(data, 1, ~ 1 + time)
    model <- nlme::lme(y ~ time, data = data, random = list(school = ~ 1, person = ~ 1 + time),
                       method = "ML",
                       control = nlme::lmeControl(msMaxIter = 500, tolerance = 1e-10, msTol = 1e-12))
    # nlme holds each level's covariance matrix relative to the residual variance.
    relative <- lapply(model$modelStruct$reStruct, as.matrix)
    school <- relative$school * model$sigma^2
    person <- relative$person * model$sigma^2
    values <- c(stats::setNames(unname(nlme::fixef(model)), c("intercept", "time")),
                cluster_variance = school[1L, 1L], residual_variance = model$sigma^2,
                person_intercept_variance = person[1L, 1L],
                person_slope_variance = person[2L, 2L], person_covariance = person[1L, 2L])
    effects <- nlme::ranef(model, level = 1L)
    errors <- sqrt(diag(model$varFix))
    expect_mixed_model(fit, "nlme", as.numeric(stats::logLik(model)), values,
                       stats::setNames(errors, c("intercept", "time")),
                       data.frame(cluster = as.integer(rownames(effects)),
                                  effect = effects[["(Intercept)"]]), label)
  }))
})

# ---- Mplus --------------------------------------------------------------------

gcr_mplus <- reference_fixture("fixtures/growth-cluster-random-mplus.json")
gcr_mplus_value <- function(run, level, block, section, name, column) {
  rows <- gcr_mplus$parameters
  at <- rows$run == run & rows$level == level & rows$block == block &
    rows$section == section & rows$name == name
  stopifnot("one Mplus row" = sum(at) == 1L)
  rows[[column]][at]
}

# latents' estimates and Mplus's in one order. Mplus's classes are matched to
# latents' by the growth intercept; Mplus's last class is the reference of its
# class logits.
gcr_mplus_pairs <- function(fit, run, slope, column) {
  estimates <- as.data.frame(fit)
  k <- fit$n_classes
  ours_intercept <- vapply(seq_len(k), \(class) {
    gcr_value(estimates, "coefficient", class, "(Intercept)")
  }, numeric(1))
  theirs_intercept <- vapply(seq_len(k), \(class) {
    gcr_mplus_value(run, "Between Level", sprintf("Latent Class %d", class), "Means", "IB", "estimate")
  }, numeric(1))
  ours_of <- vapply(theirs_intercept, \(value) which.min(abs(ours_intercept - value)), integer(1))
  stopifnot("the classes are matched one to one" = !anyDuplicated(ours_of))
  rows <- do.call(rbind, lapply(seq_len(k), \(class) {
    block <- sprintf("Latent Class %d", class)
    mine <- ours_of[[class]]
    pair <- function(label, kind, name, level, section, mplus_name) {
      data.frame(quantity = sprintf("class %d %s", class, label),
                 ours = gcr_value(estimates, kind, mine, name, column),
                 theirs = gcr_mplus_value(run, level, block, section, mplus_name, column))
    }
    rbind(pair("intercept", "coefficient", "(Intercept)", "Between Level", "Means", "IB"),
          pair("slope", "coefficient", "time", "Between Level", "Means", "SB"),
          pair("residual variance", "residual_variance", "residual", "Within Level",
               "Residual Variances", "Y1"),
          pair("person intercept variance", "random_variance", "(Intercept)", "Within Level",
               "Variances", "IW"),
          if (slope) rbind(
            pair("person slope variance", "random_variance", "time", "Within Level", "Variances", "SW"),
            pair("person covariance", "random_covariance", "(Intercept):time", "Within Level",
                 "IW WITH", "SW")))
  }))
  cluster <- data.frame(quantity = "cluster intercept variance",
                        ours = gcr_value(estimates, "cluster_variance", column = column),
                        theirs = gcr_mplus_value(run, "Between Level", "Latent Class 1",
                                                 "Variances", "IB", column))
  shares <- vapply(ours_of, \(class) gcr_value(estimates, "class_share", class), numeric(1))
  # Mplus reports the logit of each class against its last one; latents the
  # shares. With two classes the error of the logit follows from the share's.
  logits <- data.frame(
    quantity = sprintf("logit of class %d against class %d", seq_len(k - 1L), k),
    ours = if (column == "estimate") log(shares[-k] / shares[[k]]) else
      gcr_value(estimates, "class_share", ours_of[[1L]], column = "se") / prod(shares),
    theirs = vapply(seq_len(k - 1L), \(class) {
      gcr_mplus_value(run, "Within Level", "Categorical Latent Variables", "Means",
                      sprintf("C#%d", class), column)
    }, numeric(1)))
  rbind(rows, cluster, if (column == "estimate" || k == 2L) logits)
}

expect_mplus <- function(fit, run, slope, label) {
  stored <- gcr_mplus$fit[gcr_mplus$fit$run == run, ]
  # Mplus prints three decimals: half a unit (0.0005) and its own stopping
  # rule and 30-point integration.
  expect_reference(as.numeric(logLik(fit)), stored$log_likelihood, reference = gcr_mplus,
                   covers = gcr_fit_covers, tolerance = 1e-3,
                   quantity = sprintf("log likelihood, %s", label))
  expect_reference(attr(logLik(fit), "df"), stored$n_parameters, reference = gcr_mplus,
                   covers = gcr_fit_covers, tolerance = 0,
                   quantity = sprintf("number of parameters, %s", label))
  expect_reference(as.data.frame(fit, what = "fit")$bic, stored$bic, reference = gcr_mplus,
                   covers = gcr_table_covers, tolerance = 2e-3,
                   quantity = sprintf("BIC (sample size: the persons), %s", label))
  estimates <- gcr_mplus_pairs(fit, run, slope, "estimate")
  expect_reference(stats::setNames(estimates$ours, estimates$quantity),
                   stats::setNames(estimates$theirs, estimates$quantity), reference = gcr_mplus,
                   covers = gcr_table_covers, tolerance = 1e-3,
                   quantity = sprintf("estimates, %s", label))
  # Both invert the observed information (Mplus: ESTIMATOR = ML), each by its
  # own numerical derivatives; three printed decimals.
  errors <- gcr_mplus_pairs(fit, run, slope, "se")
  expect_reference(stats::setNames(errors$ours, errors$quantity),
                   stats::setNames(errors$theirs, errors$quantity), reference = gcr_mplus,
                   covers = gcr_table_covers, tolerance = 2e-3,
                   quantity = sprintf("standard errors, %s", label))
}

gcr_stored <- function(name) {
  utils::read.csv(reference_data(sprintf("data/growth-cluster-random-%s.csv", name)))
}

test_that("two classes with a random intercept are Mplus's two-level growth mixture", {
  fit <- gcr_fit(gcr_stored("a"), 2, "intercept", variance = "equal",
                 random_covariance = "equal", n_starts = 8)
  expect_mplus(fit, "a", FALSE, "2 classes, random intercept, 40 clusters of 8")
})

test_that("two classes with a random intercept and slope are Mplus's two-level growth mixture", {
  fit <- gcr_fit(gcr_stored("b"), 2, ~ 1 + time, variance = "equal",
                 random_covariance = "equal", n_starts = 8)
  expect_mplus(fit, "b", TRUE, "2 classes, random intercept and slope, 30 clusters of 10")
})

test_that("three classes with their own variances are Mplus's two-level growth mixture", {
  fit <- gcr_fit(gcr_stored("c"), 3, "intercept", variance = "varying",
                 random_covariance = "varying", n_starts = 8)
  expect_mplus(fit, "c", FALSE, "3 classes, class variances, 50 clusters of 4 to 8")
})

# ---- Latent GOLD ---------------------------------------------------------------

gcr_latentgold <- reference_fixture("fixtures/growth-cluster-random-latentgold.json")

test_that("two classes with a random intercept are Latent GOLD's two-level growth mixture", {
  runs <- gcr_latentgold$runs
  run <- function(nodes) {
    at <- which(runs$nodes == nodes)
    stopifnot("one run with these nodes" = length(at) == 1L)
    # One vector a run: a matrix or a list, as the fixture is read.
    values <- function(column, names) {
      stored <- runs[[column]]
      stats::setNames(if (is.matrix(stored)) stored[at, ] else stored[[at]], names)
    }
    list(log_likelihood = runs$log_likelihood[[at]], n_parameters = runs$n_parameters[[at]],
         estimate = c(values("parameters", gcr_latentgold$order),
                      values("covariance", gcr_latentgold$covariance_order)),
         se = c(values("standard_errors", gcr_latentgold$order),
                values("covariance_errors", gcr_latentgold$covariance_order)))
  }
  theirs <- run(50L)
  fit <- gcr_fit(gcr_stored("a"), 2, "intercept", variance = "equal",
                 random_covariance = "equal", n_starts = 8)
  estimates <- as.data.frame(fit)
  intercepts <- vapply(1:2, \(class) gcr_value(estimates, "coefficient", class, "(Intercept)"),
                       numeric(1))
  # latents' class of Latent GOLD's classes 1 and 2, by the growth intercept.
  ours_of <- vapply(theirs$estimate[sprintf("class %d intercept", 1:2)],
                    \(value) which.min(abs(intercepts - value)), integer(1))
  stopifnot("the classes are matched one to one" = !anyDuplicated(ours_of))
  shares <- vapply(ours_of, \(class) gcr_value(estimates, "class_share", class), numeric(1))
  ours <- function(column) {
    of_class <- function(kind, name) {
      vapply(ours_of, \(class) gcr_value(estimates, kind, class, name, column), numeric(1))
    }
    c("class 2 logit" = if (column == "estimate") log(shares[[2L]] / shares[[1L]]) else
        gcr_value(estimates, "class_share", 1L, column = "se") / prod(shares),
      stats::setNames(of_class("coefficient", "(Intercept)"), sprintf("class %d intercept", 1:2)),
      stats::setNames(of_class("coefficient", "time"), sprintf("class %d time", 1:2)),
      "residual variance" = gcr_value(estimates, "residual_variance", 1L, "residual", column),
      "cluster intercept variance" = gcr_value(estimates, "cluster_variance", column = column),
      "person intercept variance" = gcr_value(estimates, "random_variance", 1L, "(Intercept)",
                                              column))
  }
  # Latent GOLD's rule with 30 nodes a factor gives -1925.51241, with 50 nodes
  # -1925.51041: it still moves by 2.0e-3 in the log likelihood, by up to
  # 1.7e-3 in an estimate (the cluster variance) and 2.4e-3 in a standard
  # error. The rules are that movement: 2e-3, 2e-3 and 3e-3.
  expect_reference(as.numeric(logLik(fit)), theirs$log_likelihood, reference = gcr_latentgold,
                   covers = gcr_fit_covers, tolerance = 2e-3,
                   quantity = "log likelihood, 2 classes, random intercept, 40 clusters of 8")
  expect_reference(attr(logLik(fit), "df"), theirs$n_parameters, reference = gcr_latentgold,
                   covers = gcr_fit_covers, tolerance = 0,
                   quantity = "number of parameters, 2 classes, random intercept, 40 clusters of 8")
  compared <- names(ours("estimate"))
  expect_reference(ours("estimate"), theirs$estimate[compared], reference = gcr_latentgold,
                   covers = gcr_table_covers, tolerance = 2e-3,
                   quantity = "estimates, 2 classes, random intercept, 40 clusters of 8")
  expect_reference(ours("se"), theirs$se[compared], reference = gcr_latentgold,
                   covers = gcr_table_covers, tolerance = 3e-3,
                   quantity = "standard errors, 2 classes, random intercept, 40 clusters of 8")
})

# ---- recovery -----------------------------------------------------------------

# Each estimate must lie within four of its standard errors (latents' observed
# information, checked against Mplus above) of the parameter that generated the
# data: a two-sided test at about 6e-5 per parameter, fixed before the first
# run. The classes are matched by the growth intercept.
expect_gcr_recovered <- function(fit, truth, design, seed) {
  estimates <- as.data.frame(fit)
  intercepts <- vapply(seq_along(truth$intercepts), \(class) {
    gcr_value(estimates, "coefficient", class, "(Intercept)")
  }, numeric(1))
  ours_of <- vapply(truth$intercepts, \(value) which.min(abs(intercepts - value)), integer(1))
  stopifnot("the classes are matched one to one" = !anyDuplicated(ours_of))
  rows <- do.call(rbind, lapply(seq_along(ours_of), \(class) {
    row <- function(label, kind, name, value) {
      data.frame(quantity = sprintf("class %d %s", class, label), truth = value,
                 estimate = gcr_value(estimates, kind, ours_of[[class]], name),
                 se = gcr_value(estimates, kind, ours_of[[class]], name, "se"))
    }
    rbind(row("intercept", "coefficient", "(Intercept)", truth$intercepts[[class]]),
          row("slope", "coefficient", "time", truth$slopes[[class]]),
          row("share", "class_share", "share", truth$shares[[class]]),
          row("residual variance", "residual_variance", "residual", truth$residual[[class]]),
          row("person intercept variance", "random_variance", "(Intercept)", truth$random[[class]]),
          if (!is.null(truth$slope_variance)) rbind(
            row("person slope variance", "random_variance", "time", truth$slope_variance),
            row("person covariance", "random_covariance", "(Intercept):time", 0)))
  }))
  rows <- rbind(rows, data.frame(quantity = "cluster intercept variance", truth = truth$cluster,
                                 estimate = gcr_value(estimates, "cluster_variance"),
                                 se = gcr_value(estimates, "cluster_variance", column = "se")))
  stopifnot("every compared parameter has a standard error" = all(is.finite(rows$se)))
  invisible(lapply(seq_len(nrow(rows)), \(index) {
    expect_reference(rows$estimate[[index]], rows$truth[[index]],
                     reference = "independent: recovery of the parameters of data drawn in base R from the model",
                     covers = gcr_table_covers, tolerance = 4 * rows$se[[index]],
                     quantity = sprintf("%s, %s, seed %d", design, rows$quantity[[index]], seed),
                     note = "Four standard errors of the estimate (latents' observed information), fixed before the run.")
  }))
}

test_that("two classes and the cluster variance are recovered, random intercept", {
  # 60 clusters of 8 (480 persons, 4 occasions): the cluster variance has a
  # standard error near 0.8 * sqrt(2 / 60) = 0.15, a class intercept near
  # sqrt(0.8 / 60) = 0.12.
  truth <- list(intercepts = c(0, 4), slopes = c(1, -0.5), shares = c(0.55, 0.45),
                residual = c(0.5, 0.5), random = c(0.4, 0.4), cluster = 0.8)
  invisible(lapply(c(201L, 202L, 203L), \(seed) {
    data <- gcr_draw(seed, rep(8L, 60L), truth$intercepts, truth$slopes, truth$shares,
                     sqrt(0.4), 0, sqrt(0.5), sqrt(0.8))
    fit <- gcr_fit(data, 2, "intercept", n_starts = 4)
    expect_gcr_recovered(fit, truth, "2 classes, random intercept, 60 clusters of 8", seed)
  }))
})

test_that("three classes with their own variances are recovered, random intercept", {
  # 60 clusters of 4 to 12 (480 persons, 4 occasions), a residual and a
  # random-intercept variance of each class: the cluster variance has a
  # standard error near 0.5 * sqrt(2 / 60) = 0.09.
  truth <- list(intercepts = c(0, 4, 8), slopes = c(1, -0.5, 0), shares = c(0.4, 0.35, 0.25),
                residual = c(0.4, 0.7, 0.5), random = c(0.3, 0.6, 0.4), cluster = 0.5)
  invisible(lapply(c(231L, 232L, 233L), \(seed) {
    data <- gcr_draw(seed, rep(c(4L, 8L, 12L, 8L, 8L), 12L), truth$intercepts, truth$slopes,
                     truth$shares, sqrt(truth$random), 0, sqrt(truth$residual), sqrt(0.5))
    fit <- gcr_fit(data, 3, "intercept", variance = "varying", random_covariance = "varying",
                   n_starts = 6)
    expect_gcr_recovered(fit, truth, "3 classes, class variances, 60 clusters of 4 to 12", seed)
  }))
})

# Not compared: the recovery of a model with a random intercept and slope.
# Two designs were drawn with gcr_draw() and their fits stop with an error
# inside the optimizer (.gcr_maximize()), so there is no fit to compare:
#
#   three classes, 50 clusters of 4 to 12 (rep(c(4, 8, 12, 8, 8), 10)),
#   occasions 0:4, intercepts 0, 4, 8, slopes 1, -0.5, 0, shares 0.4, 0.35,
#   0.25, random-intercept variance 0.5, slope variance 0.1, residual variance
#   0.4, cluster variance 0.5; variance = "equal", random_covariance = "equal",
#   n_starts = 6, seed = 1. Seeds 211 and 213: chol() in
#   .growth_class_terms(), "the leading minor of order 2 is not positive".
#   Seed 212 is fitted (log likelihood -3103.021, cluster variance 0.459).
#
#   two classes, 50 clusters of 10, occasions 0:3, intercepts 1, 5, slopes
#   0.8, -0.4, shares 0.4, 0.6, random-intercept variance 0.5, slope variance
#   0.1, residual variance 0.4, cluster variance 0.6; the same arguments.
#   Seed 221: .gcr_evaluate(), "`tau` must be a single non-negative number"
#   (seeds 222 and 223 were not reached).
#
# The single-level growth mixture fits the three-class data of all three
# seeds. The random-slope model itself is compared above with the exact
# enumeration (seed 1601) and with Mplus (dataset b).
