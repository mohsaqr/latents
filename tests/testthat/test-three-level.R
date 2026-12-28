# Three-level models: multilpa(cluster = ) and multilca(cluster = ), rows in
# groups in clusters with a class at every level (R/three-level.R,
# R/three-level-methods.R). The numerical references (Latent GOLD, Mplus, the
# model written out in base R, recovery) are in tests/equivalence/.

three_level_draw <- function(n_clusters = 40L, n_groups = 5L, n_rows = 6L, seed = 11L) {
  withr::local_seed(seed)
  cluster_class <- sample(1:2, n_clusters, replace = TRUE, prob = c(0.55, 0.45))
  cluster <- rep(seq_len(n_clusters), each = n_groups)
  group_class <- vapply(cluster, \(c) {
    sample(1:2, 1L, prob = rbind(c(0.85, 0.15), c(0.2, 0.8))[cluster_class[c], ])
  }, integer(1))
  group <- rep(seq_along(cluster), each = n_rows)
  profile <- vapply(group, \(g) {
    sample(1:2, 1L, prob = rbind(c(0.8, 0.2), c(0.25, 0.75))[group_class[g], ])
  }, integer(1))
  data.frame(school = cluster[group],
             # groups numbered from one in every cluster
             class = (group - 1L) %% n_groups + 1L,
             y1 = stats::rnorm(length(group), c(0, 2.5)[profile]),
             y2 = stats::rnorm(length(group), c(1, -1.5)[profile]),
             u1 = stats::rbinom(length(group), 1L, c(0.2, 0.8)[profile]),
             u2 = stats::rbinom(length(group), 1L, c(0.7, 0.25)[profile]))
}
three_level_example <- three_level_draw()
three_level_model <- function(...) {
  multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
           n_profiles = 2, n_group_classes = 2, n_cluster_classes = 2, n_starts = 4,
           seed = 1, ...)
}
three_level_reference <- three_level_model()

# The likelihood as the model defines it, in plain sums and products.
three_level_plain_likelihood <- function(fit, data) {
  density <- vapply(seq_len(fit$n_profiles), \(k) {
    stats::dnorm(data$y1, fit$means[k, "y1"], sqrt(fit$variances[k, "y1"])) *
      stats::dnorm(data$y2, fit$means[k, "y2"], sqrt(fit$variances[k, "y2"]))
  }, numeric(nrow(data)))
  clusters <- split(seq_len(nrow(data)), data$school)
  sum(vapply(clusters, \(rows) {
    groups <- split(rows, data$class[rows])
    log(sum(vapply(seq_len(fit$n_cluster_classes), \(m) {
      fit$cluster_probabilities[[m]] * prod(vapply(groups, \(members) {
        sum(vapply(seq_len(fit$n_group_classes), \(h) {
          fit$group_class_probabilities[m, h] *
            prod(density[members, , drop = FALSE] %*% fit$profile_probabilities[h, ])
        }, numeric(1)))
      }, numeric(1)))
    }, numeric(1))))
  }, numeric(1)))
}

test_that("a three-level fit has a class at every level and the model's likelihood", {
  fit <- three_level_reference
  expect_s3_class(fit, "multilpa_three_level")
  expect_identical(c(fit$n_profiles, fit$n_group_classes, fit$n_cluster_classes), c(2L, 2L, 2L))
  expect_identical(c(fit$n_observations, fit$n_groups, fit$n_clusters), c(1200L, 200L, 40L))
  # (H - 1) + H (G - 1) + G (K - 1) and the measurement: 1 + 2 + 2 + 8.
  expect_identical(fit$n_parameters, 13L)
  expect_identical(attr(logLik(fit), "df"), 13L)
  expect_identical(nobs(fit), 40L)
  expect_true(fit$converged)
  expect_equal(fit$log_likelihood, three_level_plain_likelihood(fit, three_level_example),
               tolerance = 1e-10)
  expect_equal(fit$aic, -2 * fit$log_likelihood + 2 * 13)
  expect_equal(fit$bic_clusters, -2 * fit$log_likelihood + log(40) * 13)
  expect_equal(fit$bic_groups, -2 * fit$log_likelihood + log(200) * 13)
  expect_equal(fit$bic_individual, -2 * fit$log_likelihood + log(1200) * 13)
})

test_that("the probabilities of every level are probabilities", {
  fit <- three_level_reference
  ones <- function(n) rep(1, n)
  expect_equal(unname(rowSums(fit$profile_probabilities)), ones(2))
  expect_equal(unname(rowSums(fit$group_class_probabilities)), ones(2))
  expect_equal(sum(fit$cluster_probabilities), 1)
  expect_equal(unname(rowSums(fit$subject_posteriors)), ones(1200))
  expect_equal(unname(rowSums(fit$group_posteriors)), ones(200))
  expect_equal(unname(rowSums(fit$cluster_posteriors)), ones(40))
  # At the maximum the estimated shares are the mean posteriors.
  expect_equal(unname(colMeans(fit$cluster_posteriors)), unname(fit$cluster_probabilities),
               tolerance = 1e-6)
})

test_that("the estimate is a stationary point: the scores of the clusters sum to zero", {
  inference <- parameter_inference(three_level_reference)
  expect_lt(max(abs(attr(inference, "gradient"))), 1e-6)
})

test_that("with one cluster class the model is the two-level model", {
  one <- multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
                  n_profiles = 2, n_group_classes = 2, n_cluster_classes = 1, n_starts = 4,
                  seed = 1, tol = 1e-12, max_iter = 5000)
  data <- transform(three_level_example, unit = paste(school, class))
  two <- multilpa(data, c("y1", "y2"), id = "unit", n_profiles = 2, n_group_classes = 2,
                  n_starts = 4, seed = 1, tol = 1e-13, max_iter = 20000)
  expect_equal(one$log_likelihood, two$log_likelihood, tolerance = 1e-9)
  expect_equal(one$n_parameters, two$n_parameters)
  expect_equal(sort(one$means[, "y1"]), sort(two$means[, "y1"]), tolerance = 1e-5,
               ignore_attr = TRUE)
})

test_that("the fit does not depend on the order of the rows or on how groups are numbered", {
  fit <- three_level_reference
  shuffled <- three_level_example[withr::with_seed(3, sample(nrow(three_level_example))), ]
  again <- multilpa(shuffled, c("y1", "y2"), id = "class", cluster = "school", n_profiles = 2,
                    n_group_classes = 2, n_cluster_classes = 2, n_starts = 4, seed = 1)
  expect_equal(again$log_likelihood, fit$log_likelihood, tolerance = 1e-8)
  # Group numbers unique over the whole file name the same groups.
  unique_ids <- transform(three_level_example, class = (school - 1L) * 5L + class)
  renumbered <- multilpa(unique_ids, c("y1", "y2"), id = "class", cluster = "school",
                         n_profiles = 2, n_group_classes = 2, n_cluster_classes = 2,
                         n_starts = 4, seed = 1)
  expect_equal(renumbered$log_likelihood, fit$log_likelihood, tolerance = 1e-10)
  expect_identical(renumbered$n_groups, fit$n_groups)
})

test_that("the same seed gives the same fit", {
  expect_identical(three_level_model()$log_likelihood, three_level_reference$log_likelihood)
})

test_that("multilca() fits class models with three levels", {
  fit <- multilca(three_level_example, c("u1", "u2"), id = "class", cluster = "school",
                  n_profiles = 2, n_group_classes = 2, n_cluster_classes = 2, n_starts = 4,
                  seed = 1)
  expect_s3_class(fit, "multilpa_three_level")
  expect_identical(as.character(fit$call[[1L]]), "multilca")
  # 1 + 2 + 2 and two binary items in two classes.
  expect_identical(fit$n_parameters, 9L)
  responses <- get_results(fit, "responses")
  expect_identical(nrow(responses), 8L)
  expect_equal(sum(responses$probability), 4)
  expect_identical(nrow(get_results(fit, "profiles")), 0L)
})

test_that("continuous and categorical indicators mix, with one variance an indicator", {
  fit <- multilpa(three_level_example, c("y1", "y2", "u1"), categorical = "u1", id = "class",
                  cluster = "school", n_profiles = 2, n_group_classes = 2,
                  n_cluster_classes = 2, variance_model = "equal", n_starts = 4, seed = 1)
  # 5 for the classes, 4 means, 2 variances, 2 response probabilities.
  expect_identical(fit$n_parameters, 13L)
  expect_equal(fit$variances[1L, ], fit$variances[2L, ])
  expect_true(any(grepl("variance.shared", names(coef(fit)), fixed = TRUE)))
})

test_that("missing values are left out of the likelihood with missing = \"fiml\", and refused otherwise", {
  holes <- three_level_example
  holes$y1[c(3L, 40L, 700L)] <- NA
  holes$u1[c(8L, 90L)] <- NA
  expect_error(multilpa(holes, c("y1", "y2", "u1"), categorical = "u1", id = "class",
                        cluster = "school", n_profiles = 2, n_starts = 2, seed = 1),
               class = "latents_bad_data")
  fit <- multilpa(holes, c("y1", "y2", "u1"), categorical = "u1", id = "class",
                  cluster = "school", n_profiles = 2, missing = "fiml", n_starts = 3, seed = 1)
  expect_true(is.finite(fit$log_likelihood))
  expect_identical(nrow(fit$subject_posteriors), nrow(holes))
})

test_that("arguments the three-level model does not take are refused by class", {
  refuse <- function(...) {
    multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
             n_profiles = 2, n_starts = 2, seed = 1, ...)
  }
  expect_error(refuse(weights = "u1"), class = "latents_bad_argument")
  expect_error(refuse(estimator = "bayes"), class = "latents_bad_argument")
  expect_error(refuse(profile_covariates = "u1"), class = "latents_bad_argument")
  expect_error(refuse(family = "additive"), class = "latents_bad_argument")
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = "class", n_profiles = 2,
                        n_cluster_classes = 2), class = "latents_bad_argument")
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "scool",
                        n_profiles = 2), class = "latents_bad_data")
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "class",
                        n_profiles = 2), class = "latents_bad_data")
  expect_error(refuse(n_cluster_classes = 0), class = "latents_bad_argument")
  # Without groups there is no third level: lpa() and lca() say what to do.
  expect_error(lpa(three_level_example, c("y1", "y2"), n_profiles = 2, cluster = "school"),
               regexp = "no\\s+`id`", class = "latents_bad_argument")
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = NULL, n_profiles = 2,
                        cluster = "school"), class = "latents_bad_argument")
  # A missing identifier is refused with the name of its column.
  holes <- three_level_example
  holes$school[[7L]] <- NA
  expect_error(multilpa(holes, c("y1", "y2"), id = "class", cluster = "school", n_profiles = 2),
               regexp = "`school`", class = "latents_bad_data")
})

test_that("models the data cannot identify are refused by class", {
  few <- three_level_example[three_level_example$school <= 2L, ]
  expect_error(multilpa(few, c("y1", "y2"), id = "class", cluster = "school", n_profiles = 2,
                        n_cluster_classes = 3), class = "latents_unidentified")
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
                        n_profiles = 2, n_group_classes = 1, n_cluster_classes = 2),
               class = "latents_unidentified")
  # One profile leaves the group classes nothing to differ in, as in the
  # two-level model.
  expect_error(multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
                        n_profiles = 1, n_group_classes = 2), class = "latents_unidentified")
  # Groups of one row each: a group class is then a profile under another name.
  rows_as_groups <- transform(three_level_example, class = seq_along(class))
  expect_error(multilpa(rows_as_groups, c("y1", "y2"), id = "class", cluster = "school",
                        n_profiles = 2, n_group_classes = 2), class = "latents_unidentified")
  # Clusters of one group each: the groups are the clusters.
  groups_as_clusters <- transform(three_level_example, school = (school - 1L) * 5L + class)
  expect_error(multilpa(groups_as_clusters, c("y1", "y2"), id = "class", cluster = "school",
                        n_profiles = 2, n_group_classes = 2, n_cluster_classes = 2),
               class = "latents_unidentified")
})

test_that("one class at every level is the one-profile model", {
  one <- multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
                  n_profiles = 1, n_group_classes = 1, n_cluster_classes = 1, n_starts = 1,
                  seed = 1)
  expect_identical(one$n_parameters, 4L)
  expect_equal(one$log_likelihood,
               sum(stats::dnorm(three_level_example$y1, mean(three_level_example$y1),
                                sqrt(mean((three_level_example$y1 - mean(three_level_example$y1))^2)),
                                log = TRUE)) +
                 sum(stats::dnorm(three_level_example$y2, mean(three_level_example$y2),
                                  sqrt(mean((three_level_example$y2 - mean(three_level_example$y2))^2)),
                                  log = TRUE)), tolerance = 1e-10)
})

test_that("the tables carry the three levels", {
  fit <- three_level_reference
  tables <- get_results(fit, "all")
  expect_setequal(names(tables), c("profiles", "responses", "profile_probabilities",
                                   "group_class_probabilities", "cluster_classes", "clusters",
                                   "groups", "assignments", "fit", "starts", "data"))
  expect_identical(nrow(tables$clusters), 40L)
  expect_identical(nrow(tables$groups), 200L)
  expect_identical(nrow(tables$assignments), 1200L)
  expect_identical(nrow(tables$group_class_probabilities), 4L)
  expect_true(all(c("school", "class") %in% names(tables$groups)))
  expect_error(get_results(fit, "transitions"), class = "latents_bad_argument")
  expect_identical(names(as.data.frame(fit)),
                   c("profile", "indicator", "mean", "variance", "prevalence"))
  expect_output(print(fit), "Three-level latent profile analysis")
  expect_output(print(fit), "1,200 individuals in 200 groups in 40 clusters")
  expect_named(summary(fit), names(tables))
})

test_that("coef(), vcov() and confint() name the parameters as the two-level model does", {
  fit <- three_level_reference
  natural <- coef(fit)
  free <- coef(fit, scale = "unconstrained")
  expect_length(natural, 18L)
  expect_length(free, 13L)
  expect_true(all(c("measurement.mean.profile_1.y1", "measurement.variance.profile_2.y2",
                    "profile.probability.profile_1.group_class_2",
                    "group.probability.group_class_1.cluster_class_2",
                    "cluster.probability.cluster_class_1") %in% names(natural)))
  expect_true(all(c("measurement.log_variance.profile_1.y1",
                    "profile.logit.profile_1.group_class_1",
                    "group.logit.group_class_1.cluster_class_2",
                    "cluster.logit.cluster_class_1") %in% names(free)))
  covariance <- vcov(fit, scale = "unconstrained")
  expect_identical(dim(covariance), c(13L, 13L))
  expect_equal(covariance, t(covariance))
  expect_gt(min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_identical(dim(vcov(fit)), c(18L, 18L))
  bounds <- confint(fit)
  expect_identical(rownames(bounds), names(natural))
  expect_true(all(bounds[, 1L] < natural & natural < bounds[, 2L]))
  expect_identical(rownames(confint(fit, parm = "cluster.probability.cluster_class_1")),
                   "cluster.probability.cluster_class_1")
  expect_lt(diff(confint(fit, level = 0.5)[1L, ]), diff(bounds[1L, ]))
  expect_error(vcov(fit, type = "robust"), class = "latents_bad_argument")
})

test_that("parameter_inference() gives the table of the other models, three ways", {
  fit <- three_level_reference
  table <- parameter_inference(fit)
  expect_s3_class(table, "data.frame")
  expect_true(all(c("level", "outcome", "term", "parameter", "estimate", "standard_error",
                    "conf_low", "conf_high") %in% names(table)))
  expect_identical(nrow(table), 18L)
  expect_setequal(unique(table$level), c("measurement", "profile", "group", "cluster"))
  expect_equal(table$estimate, unname(coef(fit)))
  expect_true(all(table$standard_error > 0))
  robust <- parameter_inference(fit, vcov_type = "robust")
  outer_product <- parameter_inference(fit, vcov_type = "opg")
  expect_identical(attr(robust, "vcov_type"), "robust")
  expect_false(isTRUE(all.equal(robust$standard_error, table$standard_error)))
  expect_false(isTRUE(all.equal(outer_product$standard_error, table$standard_error)))
  # The three agree in size on data drawn from the model.
  expect_lt(max(abs(log(robust$standard_error / table$standard_error))), log(1.6))
  expect_error(parameter_inference(fit, boundary = "fix"), class = "latents_bad_argument")
  # The method's arguments stand where the generic has them, so R CMD check
  # finds them consistent and a second argument by position is `data`.
  generic <- names(formals(parameter_inference))
  method <- names(formals(
    asNamespace("latents")[["parameter_inference.multilpa_three_level"]]))
  shared <- seq_len(which(method == "...") - 1L)
  expect_identical(method[shared], generic[shared])
  expect_error(parameter_inference(fit, three_level_example), class = "latents_bad_argument")
})

test_that("inference is refused for a fit that did not converge", {
  stopped <- suppressWarnings(three_level_model(max_iter = 2))
  expect_false(stopped$converged)
  expect_warning(three_level_model(max_iter = 2), class = "latents_unconverged")
  expect_error(parameter_inference(stopped), class = "latents_no_converge")
})

test_that("predict() returns the stored classification and scores new rows", {
  fit <- three_level_reference
  classes <- predict(fit)
  expect_identical(nrow(classes), 1200L)
  expect_identical(classes$profile, sprintf("profile_%d", fit$subject_profiles))
  probabilities <- function(table) as.matrix(table[grep("^probability_", names(table))])
  posterior <- predict(fit, type = "posterior")
  expect_equal(probabilities(posterior), fit$subject_posteriors, ignore_attr = TRUE)
  # The first eight clusters as new data: their rows' posteriors are those of
  # the fit, since a cluster's posterior depends on its own rows only.
  new_rows <- three_level_example[three_level_example$school <= 8L, ]
  scored <- predict(fit, newdata = new_rows, type = "posterior")
  expect_equal(probabilities(scored), fit$subject_posteriors[seq_len(nrow(new_rows)), ],
               ignore_attr = TRUE, tolerance = 1e-10)
  expect_error(predict(fit, newdata = new_rows[c("school", "y1", "y2")]),
               class = "latents_bad_data")
  expect_error(predict(fit, type = "density"), class = "latents_bad_argument")
})

test_that("simulate() draws clusters of the model", {
  fit <- three_level_reference
  drawn <- simulate(fit, nsim = 2, seed = 5)
  expect_identical(nrow(drawn), 2400L)
  expect_true(all(c("sim", "school", "class", "y1", "y2", "true_class", "true_group_class",
                    "true_cluster_class") %in% names(drawn)))
  expect_identical(drawn, simulate(fit, nsim = 2, seed = 5))
  expect_false(identical(drawn$y1, simulate(fit, nsim = 2, seed = 6)$y1))
  more <- simulate(fit, seed = 5, n = 300)
  expect_identical(length(unique(more$school)), 300L)
  # The clusters' classes are drawn with the estimated shares.
  share <- mean(more$true_cluster_class[!duplicated(more$school)] == 1L)
  expect_lt(abs(share - fit$cluster_probabilities[[1L]]), 4 * sqrt(0.25 / 300))
  # A class is one class for the whole cluster, and for the whole group.
  per_cluster <- tapply(more$true_cluster_class, more$school, \(x) length(unique(x)))
  per_group <- tapply(more$true_group_class, paste(more$school, more$class), \(x) length(unique(x)))
  expect_true(all(per_cluster == 1L) && all(per_group == 1L))
  expect_error(simulate(fit, nsim = 0), class = "latents_bad_argument")
})

test_that("the names of label_profiles() and label_groups() reach the tables", {
  named <- label_groups(label_profiles(three_level_reference, c("low", "high")),
                        c("calm", "busy"))
  expect_setequal(unique(get_results(named, "profile_probabilities")$profile), c("low", "high"))
  expect_setequal(unique(get_results(named, "profile_probabilities")$group_class),
                  c("calm", "busy"))
  expect_true(all(c("low", "calm") %in% parameter_inference(named)$outcome))
  # The names do not change the estimates.
  expect_identical(coef(named), coef(three_level_reference))
})

test_that("compare_models() compares three-level models with each other only", {
  fit <- three_level_reference
  one <- multilpa(three_level_example, c("y1", "y2"), id = "class", cluster = "school",
                  n_profiles = 2, n_group_classes = 2, n_cluster_classes = 1, n_starts = 4,
                  seed = 1)
  table <- compare_models(one = one, two = fit)
  expect_s3_class(table, "latents_comparison")
  expect_identical(table$model, c("one", "two"))
  expect_identical(table$n_cluster_classes, c(1L, 2L))
  expect_equal(sum(table$bic_weight), 1)
  expect_equal(min(table$delta_bic), 0)
  expect_error(compare_models(one, fit, test = "lrt"), class = "latents_unsupported_inference")
  data <- transform(three_level_example, unit = paste(school, class))
  two_level <- multilpa(data, c("y1", "y2"), id = "unit", n_profiles = 2, n_starts = 2, seed = 1)
  expect_error(compare_models(two_level, fit), class = "latents_bad_argument")
  other <- multilpa(three_level_example[-1L, ], c("y1", "y2"), id = "class", cluster = "school",
                    n_profiles = 2, n_starts = 2, seed = 1)
  expect_error(compare_models(fit, other), class = "latents_incomparable_models")
})

test_that("verbs without a three-level method say so by class", {
  fit <- three_level_reference
  expect_error(starting_values(fit), class = "latents_bad_start")
  expect_error(three_step(fit, three_level_example, outcome = "u1"), class = "latents_not_a_fit")
  expect_error(diagnostics(fit), class = "latents_not_a_fit")
  expect_error(polish(fit), class = "latents_bad_argument")
})

test_that("update() refits with a changed argument", {
  one <- update(three_level_reference, n_cluster_classes = 1)
  expect_identical(one$n_cluster_classes, 1L)
  expect_identical(one$n_parameters, 11L)
})

test_that("plot() draws the profiles", {
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(three_level_reference), "ggplot")
})

test_that("the third level's arguments are appended to multilpa()", {
  arguments <- names(formals(multilpa))
  expect_identical(arguments[length(arguments) - 2:0], c("cluster", "n_cluster_classes", "..."))
  expect_null(formals(multilpa)$cluster)
  expect_identical(formals(multilpa)$n_cluster_classes, 2L)
})
