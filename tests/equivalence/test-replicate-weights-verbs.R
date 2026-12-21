# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Replicate weights of mixture_regression(), lta() and fmm() (EST-04):
# replicate_weights = and replicate_scale =, and the replicate covariance in
# vcov(), confint(), summary() and the result tables.
#
# Mplus 9.1.1 refuses replicate weights with a mixture model ("Analysis with
# replicate weights is not allowed with TYPE=MIXTURE"; the run is in the
# mplus-complex-verbs kit), so the outside reference is the survey package:
#   survey   as.svrepdesign() makes the replicate weights and their scales
#            (JK1, JKn, BRR and bootstrap replicates of one stratified cluster
#            sample), mse = TRUE. svyglm() on the replicate design is the
#            one-class regression; subset() of it the subpopulation;
#            withReplicates() of weighted moments the one-class factor model
#            (three indicators and one factor reproduce the covariance
#            matrix) and the models whose posteriors are fixed: with classes
#            100 residual standard deviations apart every posterior is 0 or
#            1, so a class's estimates are the weighted estimates of its
#            rows and the logits those of weighted counts.
#   independent: a replicate loop written here, for mixtures whose posteriors
#            are not fixed: the model is refitted by the public verb under
#            each column of weights (no replicate argument), the classes
#            ordered by their means, and the covariance formed from the
#            deviations; for the regression mixture the loop and the
#            covariance are survey's withReplicates().
# Tolerances: coefficients of one-class and fixed-posterior models 1e-7 (both
# programs iterate to their own tolerance), their replicate errors 1e-7.
# Against the replicate loops: the package starts each replicate from the
# full-sample estimates, the loop fits it with the verb's own starts, so the
# two reach one maximum from two sides and differ by what the convergence
# rule of each model leaves: regression mixture 1e-6 (seen 2.5e-8), factor
# mixture 5e-6 (seen 1.0e-7), transition model 5e-5 (seen 2.9e-6), growth
# mixture 1e-8 (seen 1.9e-11); mini-ci run 20261222-005402-latents-p3-repw.

clustered <- utils::read.csv(reference_data("data/strata-clustered.csv"))
clustered$inside <- clustered$y3 > -0.8
rows <- utils::read.csv(reference_data("data/strata-rows.csv"))
rows$w <- rows$npop / as.vector(table(rows$stratum)[as.character(rows$stratum)])

# The replicate weights of a survey replicate design, as columns of its data.
with_replicates <- function(design, data) {
  weights <- matrix(as.vector(as.matrix(stats::weights(design, type = "analysis"))),
                    nrow = nrow(data))
  columns <- sprintf("rw%03d", seq_len(ncol(weights)))
  list(data = cbind(data, structure(as.data.frame(weights), names = columns)),
       columns = columns, scale = design$scale * design$rscales)
}

# Four replicate designs of the stratified cluster sample (3 strata of 8
# clusters). Balanced repeated replication needs two clusters per stratum:
# the clusters are paired within their strata.
replicate_designs <- function(data) {
  rank <- stats::ave(data$cluster, data$stratum, FUN = \(cluster) match(cluster, unique(cluster)))
  data$pair <- paste(data$stratum, (rank - 1L) %/% 2L)
  stratified <- survey::svydesign(ids = ~cluster, strata = ~stratum, weights = ~w, data = data)
  list(
    JK1 = survey::as.svrepdesign(
      survey::svydesign(ids = ~cluster, weights = ~w, data = data), type = "JK1",
      compress = FALSE, mse = TRUE),
    JKn = survey::as.svrepdesign(stratified, type = "JKn", compress = FALSE, mse = TRUE),
    BRR = survey::as.svrepdesign(
      survey::svydesign(ids = ~cluster, strata = ~pair, weights = ~w, data = data),
      type = "BRR", compress = FALSE, mse = TRUE),
    bootstrap = withr::with_seed(11L, survey::as.svrepdesign(
      stratified, type = "bootstrap", replicates = 30L, compress = FALSE, mse = TRUE)))
}

test_that("a one-class regression under replicate weights is survey's svyglm() on the replicate design", {
  skip_if_not_installed("survey")
  designs <- replicate_designs(clustered)
  invisible(lapply(names(designs), \(type) {
    design <- designs[[type]]
    replicated <- with_replicates(design, clustered)
    fit <- mixture_regression(y1 ~ y2 + y3, replicated$data, n_classes = 1, weights = "w",
                              tol = 1e-12, replicate_weights = replicated$columns,
                              replicate_scale = replicated$scale)
    reference <- survey::svyglm(y1 ~ y2 + y3, design)
    ours <- as.data.frame(get_results(fit, "coefficients"))
    ours <- ours[match(names(stats::coef(reference)), ours$term), ]
    expect_reference(ours$estimate, unname(stats::coef(reference)), reference = "survey",
                     covers = "mixture_regression()", tolerance = 1e-7, key = ours$term,
                     quantity = paste("one-class regression coefficients under", type,
                                      "replicate weights"))
    expect_reference(ours$std_error, unname(survey::SE(reference)), reference = "survey",
                     covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                     tolerance = 1e-7, key = ours$term,
                     quantity = paste(type, "replicate errors of one-class regression",
                                      "coefficients, svyglm() on as.svrepdesign()"))
    regression <- grep("^coefficient", rownames(stats::vcov(fit)))
    expect_reference(as.vector(stats::vcov(fit)[regression, regression]),
                     as.vector(unclass(stats::vcov(reference))), reference = "survey",
                     covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                     tolerance = 1e-7, measure = "scaled",
                     quantity = paste(type, "replicate covariance of one-class regression",
                                      "coefficients, vcov(svyglm())"))
    # The residual standard deviation, on the log scale coef() reports.
    spread <- survey::withReplicates(design, function(w, data) {
      inside <- w > 0
      weighted <- stats::lm.wfit(cbind(1, data$y2, data$y3)[inside, , drop = FALSE],
                                 data$y1[inside], w[inside])
      0.5 * log(sum(w[inside] * weighted$residuals^2) / sum(w))
    })
    expect_reference(unname(sqrt(diag(stats::vcov(fit)))[["log_sigma.class_1"]]),
                     as.vector(survey::SE(spread)), reference = "survey",
                     covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                     tolerance = 1e-7,
                     quantity = paste(type, "replicate error of the log residual standard",
                                      "deviation, withReplicates()"))
    intervals <- stats::confint(fit)
    expect_reference(unname(intervals[regression, 2L] - intervals[regression, 1L]),
                     unname(2 * stats::qnorm(0.975) * sqrt(diag(stats::vcov(reference)))[
                       sub("^coefficient\\.class_1\\.", "", rownames(intervals)[regression])]),
                     reference = "survey",
                     covers = c("mixture_regression()", "confint.latents_mixture_regression()"),
                     tolerance = 1e-6,
                     quantity = paste(type, "width of the 95% normal intervals of one-class",
                                      "regression coefficients"))
  }))
  # A subpopulation of the replicate design.
  design <- designs$JKn
  replicated <- with_replicates(design, clustered)
  domain <- mixture_regression(y1 ~ y2 + y3, replicated$data, n_classes = 1, weights = "w",
                               tol = 1e-12, subpopulation = "inside",
                               replicate_weights = replicated$columns,
                               replicate_scale = replicated$scale)
  reference <- survey::svyglm(y1 ~ y2 + y3, subset(design, inside))
  ours <- as.data.frame(summary(domain))
  ours <- ours[match(names(stats::coef(reference)), ours$term), ]
  expect_reference(ours$std_error, unname(survey::SE(reference)), reference = "survey",
                   covers = c("mixture_regression()", "summary.latents_mixture_regression()"),
                   tolerance = 1e-7, key = ours$term,
                   quantity = paste("JKn replicate errors of a one-class regression of a",
                                    "subpopulation, svyglm(subset())"))
})

test_that("a one-class Poisson regression under bootstrap replicates is survey's svyglm()", {
  skip_if_not_installed("survey")
  rows$count <- as.integer(round(exp(0.3 + 0.2 * pmax(pmin(rows$y2, 3), -3))))
  design <- withr::with_seed(12L, survey::as.svrepdesign(
    survey::svydesign(ids = ~1, strata = ~stratum, weights = ~w, data = rows),
    type = "bootstrap", replicates = 40L, compress = FALSE, mse = TRUE))
  replicated <- with_replicates(design, rows)
  fit <- mixture_regression(count ~ y1, replicated$data, n_classes = 1, family = "poisson",
                            weights = "w", tol = 1e-12,
                            replicate_weights = replicated$columns,
                            replicate_scale = replicated$scale)
  reference <- survey::svyglm(count ~ y1, design, family = stats::quasipoisson())
  ours <- as.data.frame(get_results(fit, "coefficients"))
  ours <- ours[match(names(stats::coef(reference)), ours$term), ]
  expect_reference(ours$std_error, unname(survey::SE(reference)), reference = "survey",
                   covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                   tolerance = 1e-7, key = ours$term,
                   quantity = paste("bootstrap replicate errors of a one-class Poisson",
                                    "regression of stratified rows, svyglm()"))
})

test_that("a regression mixture with fixed posteriors has survey's replicate errors of its classes", {
  skip_if_not_installed("survey")
  # Two classes 100 apart with residuals of about 0.5: every posterior is 0
  # or 1, and a class's regression is the weighted regression of its rows.
  separated <- clustered
  separated$class <- 1L + seq_len(nrow(separated)) %% 2L
  separated$y <- c(0, 100)[separated$class] + c(1, -0.5)[separated$class] * separated$y2 +
    0.5 * separated$y1
  designs <- replicate_designs(separated)[c("JKn", "BRR")]
  invisible(lapply(names(designs), \(type) {
    design <- designs[[type]]
    replicated <- with_replicates(design, separated)
    fit <- mixture_regression(y ~ y2, replicated$data, n_classes = 2, weights = "w",
                              n_starts = 3, seed = 1, tol = 1e-12,
                              replicate_weights = replicated$columns,
                              replicate_scale = replicated$scale)
    estimate <- stats::coef(fit)
    error <- sqrt(diag(stats::vcov(fit)))
    # The class of the fit that holds the rows of each known class.
    low <- if (estimate[["coefficient.class_1.(Intercept)"]] < 50) 1L else 2L
    of_class <- c(low, 3L - low)
    invisible(lapply(1:2, \(known) {
      reference <- survey::svyglm(y ~ y2, subset(design, class == known))
      names <- sprintf("coefficient.class_%d.%s", of_class[[known]], c("(Intercept)", "y2"))
      expect_reference(unname(estimate[names]), unname(stats::coef(reference)),
                       reference = "survey", covers = "mixture_regression()",
                       tolerance = 1e-7, key = names,
                       quantity = paste("coefficients of a class with fixed posteriors,", type))
      expect_reference(unname(error[names]), unname(survey::SE(reference)),
                       reference = "survey",
                       covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                       tolerance = 1e-7, key = names,
                       quantity = paste(type, "replicate errors of a class's regression with",
                                        "fixed posteriors, svyglm(subset())"))
    }))
    # The membership logit is that of the weighted class counts.
    logit <- survey::withReplicates(design, function(w, data) {
      log(sum(w[data$class == 2L]) / sum(w[data$class == 1L]))
    })
    expect_reference(unname(error[["membership.class_2.(Intercept)"]]),
                     as.vector(survey::SE(logit)), reference = "survey",
                     covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                     tolerance = 1e-7,
                     quantity = paste(type, "replicate error of the class logit with fixed",
                                      "posteriors, withReplicates()"))
  }))
})

test_that("a transition model with fixed posteriors has survey's replicate errors of its coefficients", {
  skip_if_not_installed("survey")
  # Persons: 15 pairs of rows per stratum, a pair the two occasions. The
  # states are 50 apart on both indicators, so every posterior is 0 or 1.
  sorted <- rows[order(rows$stratum), ]
  position <- stats::ave(seq_len(nrow(sorted)), sorted$stratum, FUN = seq_along)
  kept <- sorted[position <= 30L, ]
  person <- (seq_len(nrow(kept)) + 1L) %/% 2L
  occasion <- 2L - seq_len(nrow(kept)) %% 2L
  # One state per person and occasion; some persons of each state move.
  first <- 1L + unique(person) %% 2L
  second <- ifelse(unique(person) %% 5L %in% c(0L, 3L), 3L - first, first)
  state <- ifelse(occasion == 1L, first[person], second[person])
  long <- data.frame(person = person, time = occasion, stratum = kept$stratum, w = kept$w,
                     state = state, a = 50 * (state - 1L) + kept$y1,
                     b = 50 * (state - 1L) + kept$y2)
  wide <- data.frame(person = unique(person), stratum = long$stratum[occasion == 1L],
                     w = long$w[occasion == 1L])
  design <- survey::as.svrepdesign(
    survey::svydesign(ids = ~1, strata = ~stratum, weights = ~w, data = wide), type = "JKn",
    compress = FALSE, mse = TRUE)
  weights <- matrix(as.vector(as.matrix(stats::weights(design, type = "analysis"))),
                    nrow = nrow(wide))
  columns <- sprintf("rw%03d", seq_len(ncol(weights)))
  replicated <- cbind(long, structure(as.data.frame(weights[long$person, ]), names = columns))
  fit <- lta(replicated, c("a", "b"), id = "person", n_profiles = 2, time = "time",
             n_starts = 3, seed = 1, weights = "w", replicate_weights = columns,
             replicate_scale = design$scale * design$rscales)
  estimate <- stats::coef(fit)
  # The state each profile of the fit holds.
  state_of <- if (estimate[["mean.all.profile_1.a"]] < 25) 1:2 else 2:1
  moments <- survey::withReplicates(design, function(w, data) {
    row_weight <- w[long$person]
    by_profile <- lapply(state_of, \(s) {
      inside <- long$state == s
      total <- sum(row_weight[inside])
      mean <- c(sum(row_weight[inside] * long$a[inside]),
                sum(row_weight[inside] * long$b[inside])) / total
      variance <- c(sum(row_weight[inside] * (long$a[inside] - mean[[1L]])^2),
                    sum(row_weight[inside] * (long$b[inside] - mean[[2L]])^2)) / total
      list(mean = mean, log_variance = log(variance))
    })
    from <- first[data$person]
    to <- second[data$person]
    count <- \(i, j) sum(w[from == state_of[[i]] & to == state_of[[j]]])
    c(by_profile[[1L]]$mean, by_profile[[2L]]$mean, by_profile[[1L]]$log_variance,
      by_profile[[2L]]$log_variance,
      log(sum(w[from == state_of[[1L]]]) / sum(w[from == state_of[[2L]]])),
      log(count(1L, 2L) / count(1L, 1L)), log(count(2L, 1L) / count(2L, 2L)))
  })
  names <- c("mean.all.profile_1.a", "mean.all.profile_1.b", "mean.all.profile_2.a",
             "mean.all.profile_2.b", "log_variance.all.profile_1.a",
             "log_variance.all.profile_1.b", "log_variance.all.profile_2.a",
             "log_variance.all.profile_2.b", "initial.group_class_1.profile_1.(Intercept)",
             "transition.group_class_1.profile_1->profile_2.(Intercept)",
             "transition.group_class_1.profile_2->profile_1.(Intercept)")
  expect_setequal(names, names(estimate))
  expect_reference(unname(estimate[names]), as.vector(stats::coef(moments)),
                   reference = "survey", covers = "lta()", tolerance = 1e-6, key = names,
                   quantity = paste("coefficients of a transition model with fixed posteriors:",
                                    "weighted moments and logits of weighted counts"))
  expect_reference(unname(sqrt(diag(stats::vcov(fit)))[names]), as.vector(survey::SE(moments)),
                   reference = "survey", covers = c("lta()", "vcov.multilpa_lta()"),
                   tolerance = 1e-6, key = names,
                   quantity = paste("JKn replicate errors of a transition model with fixed",
                                    "posteriors, withReplicates()"))
  table <- as.data.frame(parameter_inference(fit))
  logits <- names[9:11]
  expect_reference(sort(table$standard_error), sort(as.vector(survey::SE(moments))[9:11]),
                   reference = "survey",
                   covers = c("lta()", "parameter_inference.multilpa_lta()"),
                   tolerance = 1e-6, key = sort(logits),
                   quantity = paste("JKn replicate errors of the initial and transition logits",
                                    "in parameter_inference(), fixed posteriors"))
})

test_that("a one-class factor model under replicate weights has survey's errors of its means and covariances", {
  skip_if_not_installed("survey")
  # Three indicators and one factor reproduce the covariance matrix: the
  # implied moments are the weighted ones.
  vars <- c("y1", "y2", "y3")
  design <- withr::with_seed(13L, survey::as.svrepdesign(
    survey::svydesign(ids = ~1, strata = ~stratum, weights = ~w, data = rows),
    type = "bootstrap", replicates = 24L, compress = FALSE, mse = TRUE))
  replicated <- with_replicates(design, rows)
  fit <- fmm(replicated$data, vars, 1, weights = "w", n_starts = 2, seed = 1, tol = 1e-12,
             replicate_weights = replicated$columns, replicate_scale = replicated$scale)
  moments <- survey::withReplicates(design, function(w, data) {
    values <- as.matrix(data[vars])
    centre <- colSums(w * values) / sum(w)
    covariance <- crossprod(sweep(values, 2L, centre) * sqrt(w)) / sum(w)
    c(centre, covariance[lower.tri(covariance, diag = TRUE)])
  })
  ours <- subset(as.data.frame(parameter_inference(fit)),
                 parameter %in% c("mean", "covariance"))
  key <- paste(ours$parameter, ours$term)
  expect_identical(ours$term, c(vars, "y1:y1", "y2:y1", "y3:y1", "y2:y2", "y3:y2", "y3:y3"))
  expect_reference(ours$estimate, as.vector(stats::coef(moments)), reference = "survey",
                   covers = "fmm()", tolerance = 1e-6, key = key,
                   quantity = "implied means and covariances of a one-class one-factor model")
  expect_reference(ours$standard_error, as.vector(survey::SE(moments)), reference = "survey",
                   covers = c("fmm()", "parameter_inference.multilpa()"), tolerance = 1e-6,
                   key = key,
                   quantity = paste("bootstrap replicate errors of the implied means and",
                                    "covariances of a one-class factor model, withReplicates()"))
  expect_reference(unname(sqrt(diag(stats::vcov(fit)))[seq_along(key)]),
                   as.vector(survey::SE(moments)), reference = "survey",
                   covers = c("fmm()", "vcov.multilpa()"), tolerance = 1e-6, key = key,
                   quantity = paste("bootstrap replicate errors in vcov() of a one-class",
                                    "factor model, withReplicates()"))
})

test_that("a two-class regression mixture's replicate errors are survey's withReplicates() of its refits", {
  skip_if_not_installed("survey")
  mixed <- clustered
  mixed$class <- 1L + seq_len(nrow(mixed)) %% 2L
  mixed$y <- c(-1, 2)[mixed$class] + c(0.8, -0.4)[mixed$class] * mixed$y2 + 0.5 * mixed$y1
  design <- replicate_designs(mixed)$JKn
  replicated <- with_replicates(design, mixed)
  refit <- function(data, weights, ...) {
    mixture_regression(y ~ y2, data, n_classes = 2, weights = weights, n_starts = 3, seed = 1,
                       tol = 1e-10, ...)
  }
  # The estimates with the class of the lower intercept first; the class
  # logit is that of the higher class against the lower.
  ordered <- function(values, estimate = values) {
    low <- if (estimate[["coefficient.class_1.(Intercept)"]] <
               estimate[["coefficient.class_2.(Intercept)"]]) 1L else 2L
    classes <- c(low, 3L - low)
    c(values[sprintf("coefficient.class_%d.(Intercept)", classes)],
      values[sprintf("coefficient.class_%d.y2", classes)],
      values[sprintf("log_sigma.class_%d", classes)],
      (if (low == 1L) 1 else -1) * values[["membership.class_2.(Intercept)"]])
  }
  fit <- refit(replicated$data, "w", replicate_weights = replicated$columns,
               replicate_scale = replicated$scale)
  loop <- survey::withReplicates(design, function(w, data) {
    data$replicate <- w
    unname(ordered(stats::coef(refit(data, "replicate", vcov_type = "none"))))
  })
  error <- sqrt(diag(stats::vcov(fit)))
  ours <- abs(unname(ordered(error, stats::coef(fit))))
  key <- c("intercept low", "intercept high", "slope low", "slope high", "log sigma low",
           "log sigma high", "class logit")
  expect_reference(ours, as.vector(survey::SE(loop)), reference = "survey",
                   covers = c("mixture_regression()", "vcov.latents_mixture_regression()"),
                   tolerance = 1e-6, key = key,
                   quantity = paste("JKn replicate errors of a two-class regression mixture:",
                                    "withReplicates() around the weighted refits, classes",
                                    "ordered by intercept"))
  # The class table reports the same errors by the delta method; the
  # coefficient table the errors themselves.
  table <- as.data.frame(get_results(fit, "coefficients"))
  expect_reference(sort(table$std_error), sort(as.vector(survey::SE(loop))[1:4]),
                   reference = "survey",
                   covers = c("mixture_regression()", "get_results.latents_mixture_regression()"),
                   tolerance = 1e-6,
                   quantity = paste("JKn replicate errors in the coefficient table of a",
                                    "two-class regression mixture"))
})

# Delete-a-group jackknife weights for the independent loops below.
grouped_jackknife <- function(data, weight, unit, groups = 10L) {
  group <- (match(unit, unique(unit)) - 1L) %% groups + 1L
  weights <- vapply(seq_len(groups), \(g) {
    ifelse(group == g, 0, data[[weight]] * groups / (groups - 1L))
  }, numeric(nrow(data)))
  columns <- sprintf("rw%02d", seq_len(groups))
  list(data = cbind(data, structure(as.data.frame(weights), names = columns)),
       columns = columns, scale = (groups - 1L) / groups)
}

# The replicate covariance formed here from refits made without any
# replicate argument: `canonical` orders a refit's classes.
independent_errors <- function(replicated, refit, canonical) {
  full <- canonical(refit("w"))
  deviations <- vapply(replicated$columns, \(column) canonical(refit(column)) - full,
                       numeric(length(full)))
  sqrt(replicated$scale * rowSums(deviations^2))
}
independent <- paste("independent: replicate loop written in the test (the verb refitted under",
                     "each column of weights, classes ordered by their means)")

test_that("a growth mixture's replicate errors are those of an independent replicate loop", {
  data <- withr::with_seed(21L, {
    persons <- 60L
    class <- sample(1:2, persons, replace = TRUE)
    data <- data.frame(id = rep(seq_len(persons), each = 4L), t = rep(0:3, persons))
    data$y <- c(0, 3)[class[data$id]] + c(0.5, -0.5)[class[data$id]] * data$t +
      stats::rnorm(persons, sd = 0.5)[data$id] + stats::rnorm(nrow(data), sd = 0.5)
    data$w <- stats::runif(persons, 0.5, 2)[data$id]
    data
  })
  replicated <- grouped_jackknife(data, "w", data$id)
  growth <- function(weights, ...) {
    mixture_regression(y ~ t, replicated$data, n_classes = 2, id = "id", class_level = "group",
                       random = ~1, weights = weights, n_starts = 3, seed = 1, ...)
  }
  canonical <- function(fit) {
    estimate <- stats::coef(fit)
    low <- if (estimate[["coefficient.class_1.(Intercept)"]] <
               estimate[["coefficient.class_2.(Intercept)"]]) 1L else 2L
    classes <- c(low, 3L - low)
    unname(c(estimate[sprintf("coefficient.class_%d.(Intercept)", classes)],
             estimate[sprintf("coefficient.class_%d.t", classes)],
             estimate[sprintf("log_sigma.class_%d", classes)],
             estimate[sprintf("random.log_cholesky.class_%d.(Intercept):(Intercept)", classes)],
             (if (low == 1L) 1 else -1) * estimate[["membership.class_2.(Intercept)"]]))
  }
  fit <- growth("w", replicate_weights = replicated$columns, replicate_scale = replicated$scale)
  error <- sqrt(diag(stats::vcov(fit)))
  low <- if (stats::coef(fit)[["coefficient.class_1.(Intercept)"]] <
             stats::coef(fit)[["coefficient.class_2.(Intercept)"]]) 1L else 2L
  classes <- c(low, 3L - low)
  ours <- unname(c(error[sprintf("coefficient.class_%d.(Intercept)", classes)],
                   error[sprintf("coefficient.class_%d.t", classes)],
                   error[sprintf("log_sigma.class_%d", classes)],
                   error[sprintf("random.log_cholesky.class_%d.(Intercept):(Intercept)", classes)],
                   error[["membership.class_2.(Intercept)"]]))
  expect_reference(ours, independent_errors(replicated, \(column) growth(column, vcov_type = "none"),
                                            canonical),
                   reference = independent,
                   covers = c("mixture_regression()", "vcov.latents_growth_mixture()"),
                   tolerance = 1e-8,
                   key = c("intercept low", "intercept high", "slope low", "slope high",
                           "log sigma low", "log sigma high", "log random sd low",
                           "log random sd high", "class logit"),
                   quantity = "jackknife replicate errors of a two-class growth mixture")
  table <- subset(as.data.frame(parameter_inference(fit)), block == "coefficient")
  expect_reference(sort(table$standard_error), sort(ours[1:4]), reference = independent,
                   covers = c("mixture_regression()", "parameter_inference.latents_growth_mixture()"),
                   tolerance = 1e-8,
                   quantity = paste("jackknife replicate errors of the growth coefficients in",
                                    "parameter_inference()"))
})

test_that("a transition model's replicate errors are those of an independent replicate loop", {
  data <- withr::with_seed(22L, {
    persons <- 150L
    first <- sample(1:2, persons, replace = TRUE)
    second <- ifelse(stats::runif(persons) < 0.8, first, 3L - first)
    state <- c(first, second)
    data.frame(id = rep(seq_len(persons), 2L), time = rep(1:2, each = persons),
               w = rep(stats::runif(persons, 0.5, 2), 2L),
               y1 = c(0, 2)[state] + stats::rnorm(2L * persons),
               y2 = c(0, 2)[state] + stats::rnorm(2L * persons))
  })
  replicated <- grouped_jackknife(data, "w", data$id)
  transition <- function(weights, ...) {
    lta(replicated$data, c("y1", "y2"), id = "id", n_profiles = 2, time = "time",
        n_starts = 3, seed = 1, weights = weights, ...)
  }
  # With two profiles a swap changes the sign of the initial logit and
  # exchanges the two transition logits.
  canonical <- function(fit) {
    estimate <- stats::coef(fit)
    low <- if (estimate[["mean.all.profile_1.y1"]] < estimate[["mean.all.profile_2.y1"]]) 1L else 2L
    profiles <- c(low, 3L - low)
    unname(c(estimate[sprintf("mean.all.profile_%d.y1", profiles)],
             estimate[sprintf("mean.all.profile_%d.y2", profiles)],
             estimate[sprintf("log_variance.all.profile_%d.y1", profiles)],
             estimate[sprintf("log_variance.all.profile_%d.y2", profiles)],
             (if (low == 1L) 1 else -1) * estimate[["initial.group_class_1.profile_1.(Intercept)"]],
             estimate[sprintf("transition.group_class_1.profile_%d->profile_%d.(Intercept)",
                              profiles, rev(profiles))]))
  }
  fit <- transition("w", replicate_weights = replicated$columns,
                    replicate_scale = replicated$scale)
  error <- sqrt(diag(stats::vcov(fit)))
  low <- if (stats::coef(fit)[["mean.all.profile_1.y1"]] <
             stats::coef(fit)[["mean.all.profile_2.y1"]]) 1L else 2L
  profiles <- c(low, 3L - low)
  ours <- unname(c(error[sprintf("mean.all.profile_%d.y1", profiles)],
                   error[sprintf("mean.all.profile_%d.y2", profiles)],
                   error[sprintf("log_variance.all.profile_%d.y1", profiles)],
                   error[sprintf("log_variance.all.profile_%d.y2", profiles)],
                   error[["initial.group_class_1.profile_1.(Intercept)"]],
                   error[sprintf("transition.group_class_1.profile_%d->profile_%d.(Intercept)",
                                 profiles, rev(profiles))]))
  expect_reference(ours, independent_errors(replicated, transition, canonical),
                   reference = independent, covers = c("lta()", "vcov.multilpa_lta()"),
                   tolerance = 5e-5,
                   key = c("mean y1 low", "mean y1 high", "mean y2 low", "mean y2 high",
                           "log variance y1 low", "log variance y1 high", "log variance y2 low",
                           "log variance y2 high", "initial logit", "move from low",
                           "move from high"),
                   quantity = "jackknife replicate errors of a two-profile transition model")
})

test_that("a factor mixture's replicate errors are those of an independent replicate loop", {
  data <- withr::with_seed(23L, {
    n <- 150L
    score <- stats::rnorm(n)
    profile <- sample(1:2, n, replace = TRUE)
    data <- as.data.frame(vapply(1:4, \(j) c(0, 3)[profile] + 0.7 * score +
                                   stats::rnorm(n, sd = 0.6), numeric(n)))
    names(data) <- paste0("v", 1:4)
    data$w <- stats::runif(n, 0.5, 2)
    data
  })
  vars <- paste0("v", 1:4)
  replicated <- grouped_jackknife(data, "w", seq_len(nrow(data)))
  factor_mixture <- function(weights, ...) {
    fmm(replicated$data, vars, 2, n_starts = 3, seed = 1, weights = weights, ...)
  }
  # The means of the profile with the lower mean of v1 first, then the
  # implied covariances (equal across profiles) and that profile's share.
  canonical <- function(fit) {
    means <- unname(as.matrix(fit$means))
    low <- if (means[1L, 1L] < means[2L, 1L]) 1L else 2L
    covariance <- unname(fit$covariances[, , 1L])
    unname(c(means[low, ], means[3L - low, ],
             covariance[lower.tri(covariance, diag = TRUE)],
             fit$profile_probabilities[1L, low]))
  }
  fit <- factor_mixture("w", replicate_weights = replicated$columns,
                        replicate_scale = replicated$scale)
  table <- as.data.frame(parameter_inference(fit))
  low <- if (as.matrix(fit$means)[1L, 1L] < as.matrix(fit$means)[2L, 1L]) 1L else 2L
  mean_rows <- which(table$parameter == "mean")
  covariance_rows <- which(table$parameter == "covariance")[1:10]
  share_row <- which(table$parameter == "probability" & table$level == "profile")[[low]]
  rows_of <- c(mean_rows[(low - 1L) * 4L + 1:4], mean_rows[(2L - low) * 4L + 1:4],
               covariance_rows, share_row)
  expect_reference(table$standard_error[rows_of],
                   independent_errors(replicated, factor_mixture, canonical),
                   reference = independent,
                   covers = c("fmm()", "parameter_inference.multilpa()"), tolerance = 5e-6,
                   key = c(paste("mean low", vars), paste("mean high", vars),
                           paste("covariance", table$term[covariance_rows]), "share low"),
                   quantity = paste("jackknife replicate errors of a two-profile factor",
                                    "mixture: means, implied covariances and share"))
})
