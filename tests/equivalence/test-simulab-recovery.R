# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Recovery of known parameters: simulab draws 100 datasets from parameters set
# here, latents fits each, and every parameter is judged over the 100 fits by
# the two criteria of Morris, White and Crowther (2019), fixed before the
# first run:
# - the mean of its estimates lies within 3.5 Monte Carlo standard errors of
#   the parameter that generated the data (3.5 sd / sqrt(100), a two-sided
#   test at about 0.0005 per parameter);
# - the share of its 95% intervals that contain that parameter lies in the
#   central 99.9% binomial range for 100 draws at 0.95.
# The intervals are latents' own (parameter_inference(), observed information;
# estimate +/- 1.96 standard errors from vcov() for mixture_regression()). A
# probability estimated on its bound has no interval (boundary = "fix" holds
# it there and gives the others): its estimate counts in the mean, and it
# counts as an interval that does not contain the parameter.
# The fitted classes are matched to the generating ones by the order that
# minimises the squared distance of the estimates from the truth, and a
# parameter is named by its generating class. Of the two probabilities of a
# binary item only the first is compared (the second is one minus it).
#
# This is evidence about the truth, not about other software: authority
# `independent` (simulab is the owner's package; the truth is the parameters).

recovery_seeds <- 100L + seq_len(100L)

# The replicates of a design, one per seed. They run on LATENTS_RECOVERY_CORES
# cores (every core on GitHub's machines, one elsewhere when it is not set);
# each draws and fits from its own seed, so the result does not depend on the
# number of cores. A design may ask for more datasets than the 100 of
# `recovery_seeds`; its limits then tighten with their number.
recovery_replicates <- function(one, seeds = recovery_seeds) {
  set <- Sys.getenv("LATENTS_RECOVERY_CORES")
  cores <- if (nzchar(set)) {
    as.integer(set)
  } else if (nzchar(Sys.getenv("GITHUB_ACTIONS"))) parallel::detectCores() else 1L
  if (is.na(cores) || cores < 2L || .Platform$OS.type != "unix") return(lapply(seeds, one))
  # An error is caught with its seed: mclapply() would return it for every seed of its core.
  results <- parallel::mclapply(seeds, mc.cores = cores, FUN = \(seed) {
    tryCatch(one(seed), error = \(e) sprintf("seed %d: %s", seed, conditionMessage(e)))
  })
  lost <- which(!vapply(results, is.list, logical(1)))
  if (length(lost)) stop(paste(as.character(results[[lost[[1L]]]]), collapse = " "), call. = FALSE)
  results
}

all_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), \(first) lapply(all_orders(k - 1L), \(rest) c(first, setdiff(seq_len(k), first)[rest]))))
}

# The 95% intervals of the natural parameters, named as coef() names them.
inference_intervals <- function(fit) {
  table <- parameter_inference(fit, boundary = "fix")
  # A group-class probability has no term: coef() names it level.parameter.outcome.
  names <- ifelse(is.na(table$term), sprintf("%s.%s.%s", table$level, table$parameter, table$outcome),
                  sprintf("%s.%s.%s.%s", table$level, table$parameter, table$outcome, table$term))
  list(lower = stats::setNames(table$conf_low, names), upper = stats::setNames(table$conf_high, names))
}

# `truth_for(order)`: the generating parameters named by the fitted labels,
# where order[g] is the fitted label of generating class g (a list of such
# vectors for two kinds of class). Returns the truth of the best order.
best_truth <- function(estimates, truth_for, orders) {
  candidates <- lapply(orders, truth_for)
  distance <- vapply(candidates, \(truth) sum((estimates[names(truth)] - truth)^2), numeric(1))
  candidates[[which.min(distance)]]
}

# One replicate: the estimate, interval and truth of every compared parameter,
# in the order of `truth` (the generating classes; its names are the fitted labels).
recovery_replicate <- function(estimates, intervals, truth) {
  stopifnot("every compared parameter has an estimate" = all(names(truth) %in% names(estimates)))
  list(estimate = unname(estimates[names(truth)]), lower = unname(intervals$lower[names(truth)]),
       upper = unname(intervals$upper[names(truth)]), truth = unname(truth))
}

# `labels`: the parameters by their generating classes (the truth's names under the identity order).
expect_recovered <- function(replicates, labels, covers, design) {
  r <- length(replicates)
  part <- \(name) do.call(rbind, lapply(replicates, `[[`, name))
  estimates <- part("estimate")
  truths <- part("truth")
  lower <- part("lower")
  upper <- part("upper")
  covered <- !is.na(lower) & !is.na(upper) & lower <= truths & truths <= upper
  stopifnot("every replicate has every parameter" = ncol(estimates) == length(labels) && !anyNA(estimates))
  range <- stats::qbinom(c(0.0005, 0.9995), r, 0.95) / r
  reference <- sprintf("independent: recovery of the parameters of simulab %s", design$generator)
  invisible(lapply(seq_along(labels), \(i) {
    expect_reference(mean(estimates[, i]), mean(truths[, i]), reference = reference, covers = covers,
                     quantity = sprintf("%s, %s, mean of %d estimates", design$label, labels[[i]], r),
                     tolerance = 3.5 * stats::sd(estimates[, i] - truths[, i]) / sqrt(r), measure = "absolute",
                     note = "3.5 Monte Carlo standard errors of the mean (3.5 sd / sqrt(R)), fixed before the run.")
    expect_reference(mean(covered[, i]), 0.95, reference = reference, covers = covers,
                     quantity = sprintf("%s, %s, share of %d 95%% intervals that contain it", design$label,
                                        labels[[i]], r),
                     tolerance = max(0.95 - range[[1L]], range[[2L]] - 0.95), measure = "absolute",
                     note = "The central 99.9% binomial range of the share for R intervals at 0.95, fixed before the run.")
  }))
}

# ---- lpa(): three profiles, four indicators, unit variances (EEI) ----------

lpa_design <- list(generator = "simulate_lpa()", label = "lpa(), 3 profiles EEI, n = 2000", n = 2000L,
                   proportions = c(0.4, 0.35, 0.25),
                   means = rbind(c(0, 0, 0, 0), c(4, 4, 0, 0), c(0, 4, 4, 4)))

test_that("lpa() recovers the parameters of simulab::simulate_lpa()", {
  design <- lpa_design
  vars <- sprintf("indicator_%d", 1:4)
  truth_for <- \(order) c(
    unlist(lapply(1:3, \(g) stats::setNames(design$means[g, ],
                                            sprintf("measurement.mean.profile_%d.%s", order[g], vars)))),
    stats::setNames(design$proportions, sprintf("profile.probability.profile_%d.group_class_1", order)),
    stats::setNames(rep(1, 4), sprintf("measurement.variance.shared.%s", vars)))
  replicates <- recovery_replicates(\(seed) {
    data <- as.data.frame(simulab::simulate_lpa(design$n, means = design$means, sds = 1,
                                                proportions = design$proportions, seed = seed))
    fit <- lpa(data, vars, n_profiles = 3, model = "EEI", n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, inference_intervals(fit), best_truth(estimates, truth_for, all_orders(3L)))
  })
  expect_recovered(replicates, names(truth_for(1:3)), c("lpa()", "coef.multilpa()"), design)
})

# ---- lca(): three classes, six binary items ---------------------------------

lca_design <- list(generator = "simulate_lca()", label = "lca(), 3 classes, 6 binary items, n = 3000", n = 3000L,
                   proportions = c(0.5, 0.3, 0.2),
                   yes = rbind(rep(0.9, 6L), c(0.9, 0.9, 0.9, 0.1, 0.1, 0.1), rep(0.1, 6L)))

test_that("lca() recovers the parameters of simulab::simulate_lca()", {
  design <- lca_design
  probabilities <- array(0, c(3L, 6L, 2L))
  probabilities[, , 1L] <- design$yes
  probabilities[, , 2L] <- 1 - design$yes
  items <- sprintf("item_%d", 1:6)
  truth_for <- \(order) c(
    unlist(lapply(1:3, \(g) stats::setNames(design$yes[g, ],
                                            sprintf("measurement.response.profile_%d.%s:1", order[g], items)))),
    stats::setNames(design$proportions, sprintf("profile.probability.profile_%d.group_class_1", order)))
  replicates <- recovery_replicates(\(seed) {
    data <- as.data.frame(simulab::simulate_lca(design$n, probabilities = probabilities,
                                                proportions = design$proportions, seed = seed))
    fit <- lca(data, items, n_classes = 3, n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, inference_intervals(fit), best_truth(estimates, truth_for, all_orders(3L)))
  })
  expect_recovered(replicates, names(truth_for(1:3)), c("lca()", "coef.multilpa()"), design)
})

# ---- lta(): a two-state hidden Markov chain, a three-category observation --

lta_design <- list(generator = "simulate_hmm()", label = "lta(), 2 states, 5 occasions, n = 2000", n = 2000L,
                   occasions = 5L, initial = c(0.6, 0.4),
                   transition = rbind(c(0.8, 0.2), c(0.3, 0.7)),
                   emission = rbind(c(0.8, 0.1, 0.1), c(0.1, 0.2, 0.7)))

test_that("lta() recovers the parameters of simulab::simulate_hmm()", {
  design <- lta_design
  categories <- sprintf("Observation %d", 1:3)
  truth_for <- \(order) c(
    stats::setNames(design$initial, sprintf("profile.initial_probability.profile_%d.group_class_1", order)),
    unlist(lapply(1:2, \(from) stats::setNames(
      design$transition[from, ],
      sprintf("profile.transition_probability.profile_%d.group_class_1:profile_%d", order, order[from])))),
    unlist(lapply(1:2, \(g) stats::setNames(
      design$emission[g, ], sprintf("measurement.response.profile_%d.observation:%s", order[g], categories)))))
  replicates <- recovery_replicates(\(seed) {
    data <- as.data.frame(simulab::simulate_hmm(design$n, transition = design$transition,
                                                chain_length = design$occasions, emission = design$emission,
                                                initial = design$initial, seed = seed))
    data$observation <- factor(data$observation, levels = categories)
    fit <- lta(data, "observation", id = "id", n_profiles = 2, time = "occasion", categorical = "observation",
               n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, inference_intervals(fit), best_truth(estimates, truth_for, all_orders(2L)))
  })
  expect_recovered(replicates, names(truth_for(1:2)), c("lta()", "coef.multilpa_transitions()"), design)
})

# ---- multilpa(): 100 clusters of 20, two cluster classes, three profiles ---

multilpa_design <- list(generator = "simulate_ml_lpa()",
                        label = "multilpa(), 2 cluster classes, 3 profiles, 100 clusters of 20",
                        clusters = 100L, cluster_size = 20L, class_proportions = c(0.5, 0.5),
                        means = rbind(c(0, 0, 0), c(3, 3, 0), c(0, 3, 3)),
                        profile_probabilities = rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6)))

test_that("multilpa() recovers the parameters of simulab::simulate_ml_lpa()", {
  design <- multilpa_design
  # Every pairing of a profile order with a cluster-class order.
  orders <- do.call(c, lapply(all_orders(3L), \(profiles) lapply(all_orders(2L), \(classes) {
    list(profiles = profiles, classes = classes)
  })))
  vars <- sprintf("indicator_%d", 1:3)
  truth_for <- \(order) {
    p <- order$profiles
    h <- order$classes
    c(unlist(lapply(1:3, \(g) stats::setNames(design$means[g, ], sprintf("measurement.mean.profile_%d.%s", p[g], vars)))),
      stats::setNames(rep(1, 3), sprintf("measurement.variance.shared.%s", vars)),
      stats::setNames(design$class_proportions, sprintf("group.probability.group_class_%d", h)),
      unlist(lapply(1:2, \(c) stats::setNames(design$profile_probabilities[c, ],
                                              sprintf("profile.probability.profile_%d.group_class_%d", p, h[c])))))
  }
  replicates <- recovery_replicates(\(seed) {
    data <- as.data.frame(simulab::simulate_ml_lpa(
      clusters = design$clusters, cluster_size = design$cluster_size, means = design$means,
      profile_probabilities = design$profile_probabilities,
      cluster_class_proportions = design$class_proportions, seed = seed))
    fit <- multilpa(data, vars, id = "cluster", n_profiles = 3, n_group_classes = 2, variance_model = "equal",
                    n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, inference_intervals(fit), best_truth(estimates, truth_for, orders))
  })
  expect_recovered(replicates, names(truth_for(list(profiles = 1:3, classes = 1:2))),
                   c("multilpa()", "coef.multilpa()"), design)
})

# ---- mixture_regression(): two regression lines -----------------------------

regression_design <- list(generator = "simulate_regression()",
                          label = "mixture_regression(), 2 classes of 1200 and 800 rows",
                          sizes = c(1200L, 800L), intercepts = c(1, 4), slopes = c(2, -1), sds = c(0.5, 0.7))

test_that("mixture_regression() recovers the parameters of simulab::simulate_regression()", {
  design <- regression_design
  share <- design$sizes / sum(design$sizes)
  # The membership logit is that of the fitted class 2: its truth follows the order.
  truth_for <- \(order) c(
    stats::setNames(design$intercepts, sprintf("coefficient.class_%d.(Intercept)", order)),
    stats::setNames(design$slopes, sprintf("coefficient.class_%d.x", order)),
    stats::setNames(log(design$sds), sprintf("log_sigma.class_%d", order)),
    "membership.class_2.(Intercept)" = log(share[match(2L, order)] / share[match(1L, order)]))
  replicates <- recovery_replicates(\(seed) {
    # simulab draws each class's rows from its own line; the classes are stacked.
    data <- do.call(rbind, lapply(1:2, \(g) {
      drawn <- as.data.frame(simulab::simulate_regression(
        design$sizes[g], coefficients = c("(Intercept)" = design$intercepts[g], x = design$slopes[g]),
        error_sd = design$sds[g], seed = seed * 10L + g))
      drawn[c("x", "outcome")]
    }))
    fit <- mixture_regression(outcome ~ x, data, n_classes = 2, n_starts = 5, seed = 1)
    estimates <- coef(fit)
    errors <- sqrt(diag(vcov(fit)))[names(estimates)]
    z <- stats::qnorm(0.975)
    recovery_replicate(estimates, list(lower = estimates - z * errors, upper = estimates + z * errors),
                       best_truth(estimates, truth_for, all_orders(2L)))
  })
  expect_recovered(replicates, names(truth_for(1:2)),
                   c("mixture_regression()", "coef.latents_mixture_regression()"), design)
})

# ---- Three levels: rows in groups in clusters, a class at every level ------
# simulab draws two levels; the third is drawn here. The clusters' classes are
# drawn with sample(); for the clusters of one class simulab draws their
# groups (each with its group class, at the shares of that cluster class) and
# the rows of the groups.

# The 95% intervals of a three-level fit, named as coef() names them.
three_level_intervals <- function(fit) {
  bounds <- confint(fit)
  list(lower = bounds[, 1L], upper = bounds[, 2L])
}

# The clusters' classes of one dataset and, for a cluster class, the clusters
# and group numbers of its groups in the order simulab draws them.
three_level_layout <- function(design, seed) {
  set.seed(seed)
  cluster_class <- sample(seq_along(design$cluster_proportions), design$clusters, replace = TRUE,
                          prob = design$cluster_proportions)
  list(cluster_class = cluster_class, groups_of = \(class) {
    clusters <- which(cluster_class == class)
    data.frame(school = rep(clusters, each = design$groups), group = rep(seq_len(design$groups), length(clusters)))
  })
}

# The truth of the two upper levels under an order of the classes: `g[c]` and
# `h[m]` are the fitted labels of generating group class c and cluster class m.
three_level_upper_truth <- function(design, g, h) {
  c(unlist(lapply(seq_along(h), \(m) stats::setNames(
      design$group_probabilities[m, ],
      sprintf("group.probability.group_class_%d.cluster_class_%d", g, h[m])))),
    stats::setNames(design$cluster_proportions, sprintf("cluster.probability.cluster_class_%d", h)))
}

# 300 datasets (seeds 101 to 400). With the first 100 one mean of 24 averaged
# 0.0055 where 3.5 Monte Carlo errors were 0.0054; the rows drawn in that
# profile themselves averaged 0.0049 over those seeds, and the estimates
# differed from them by 0.0007 (Monte Carlo error 0.0005). The 200 further
# datasets were added to tell a bias from the draws: a bias stays, and fails
# the narrower limit of 300 datasets (equivalence/three-level/probe-recovery.R).
three_level_lpa_design <- list(
  generator = "simulate_ml_lpa()",
  label = "multilpa(cluster = ), 2 cluster classes, 2 group classes, 3 profiles, 120 clusters of 8 groups of 10",
  datasets = 300L,
  clusters = 120L, groups = 8L, rows = 10L, cluster_proportions = c(0.5, 0.5),
  group_probabilities = rbind(c(0.8, 0.2), c(0.2, 0.8)),
  means = rbind(c(0, 0, 0), c(3, 3, 0), c(0, 3, 3)),
  profile_probabilities = rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6)))

test_that("multilpa(cluster = ) recovers the parameters of three levels drawn with simulab::simulate_ml_lpa()", {
  design <- three_level_lpa_design
  vars <- sprintf("indicator_%d", 1:3)
  orders <- do.call(c, lapply(all_orders(3L), \(p) do.call(c, lapply(all_orders(2L), \(g) {
    lapply(all_orders(2L), \(h) list(p = p, g = g, h = h))
  }))))
  truth_for <- \(order) c(
    unlist(lapply(1:3, \(k) stats::setNames(design$means[k, ], sprintf("measurement.mean.profile_%d.%s", order$p[k], vars)))),
    stats::setNames(rep(1, 3), sprintf("measurement.variance.shared.%s", vars)),
    unlist(lapply(1:2, \(c) stats::setNames(design$profile_probabilities[c, ],
                                            sprintf("profile.probability.profile_%d.group_class_%d", order$p, order$g[c])))),
    three_level_upper_truth(design, order$g, order$h))
  replicates <- recovery_replicates(\(seed) {
    layout <- three_level_layout(design, seed)
    data <- do.call(rbind, lapply(1:2, \(class) {
      groups <- layout$groups_of(class)
      drawn <- as.data.frame(simulab::simulate_ml_lpa(
        clusters = nrow(groups), cluster_size = design$rows, means = design$means,
        profile_probabilities = design$profile_probabilities,
        cluster_class_proportions = design$group_probabilities[class, ], seed = seed * 10L + class))
      cbind(groups[drawn$cluster, ], drawn[vars])
    }))
    fit <- multilpa(data, vars, id = "group", cluster = "school", n_profiles = 3, n_group_classes = 2,
                    n_cluster_classes = 2, variance_model = "equal", n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, three_level_intervals(fit), best_truth(estimates, truth_for, orders))
  }, seeds = 100L + seq_len(design$datasets))
  expect_recovered(replicates, names(truth_for(list(p = 1:3, g = 1:2, h = 1:2))),
                   c("multilpa()", "coef.multilpa_three_level()", "confint.multilpa_three_level()"), design)
})

three_level_lca_design <- list(
  generator = "simulate_lca()",
  label = "multilca(cluster = ), 2 cluster classes, 2 group classes, 2 classes, 4 binary items, 150 clusters of 6 groups of 8",
  clusters = 150L, groups = 6L, rows = 8L, cluster_proportions = c(0.5, 0.5),
  group_probabilities = rbind(c(0.8, 0.2), c(0.25, 0.75)),
  yes = rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.2, 0.1, 0.3)),
  profile_probabilities = rbind(c(0.85, 0.15), c(0.2, 0.8)))

test_that("multilca(cluster = ) recovers the parameters of three levels drawn with simulab::simulate_lca()", {
  design <- three_level_lca_design
  probabilities <- array(0, c(2L, 4L, 2L))
  probabilities[, , 1L] <- design$yes
  probabilities[, , 2L] <- 1 - design$yes
  items <- sprintf("item_%d", 1:4)
  orders <- do.call(c, lapply(all_orders(2L), \(p) do.call(c, lapply(all_orders(2L), \(g) {
    lapply(all_orders(2L), \(h) list(p = p, g = g, h = h))
  }))))
  truth_for <- \(order) c(
    unlist(lapply(1:2, \(k) stats::setNames(design$yes[k, ], sprintf("measurement.response.profile_%d.%s:1", order$p[k], items)))),
    unlist(lapply(1:2, \(c) stats::setNames(design$profile_probabilities[c, ],
                                            sprintf("profile.probability.profile_%d.group_class_%d", order$p, order$g[c])))),
    three_level_upper_truth(design, order$g, order$h))
  replicates <- recovery_replicates(\(seed) {
    # The classes of the clusters and of their groups are drawn here; simulab
    # draws the rows of the groups of one class, at that class's shares.
    layout <- three_level_layout(design, seed)
    groups <- do.call(rbind, lapply(1:2, \(class) {
      of_class <- layout$groups_of(class)
      of_class$group_class <- sample(1:2, nrow(of_class), replace = TRUE, prob = design$group_probabilities[class, ])
      of_class
    }))
    data <- do.call(rbind, lapply(1:2, \(class) {
      rows <- groups[rep(which(groups$group_class == class), each = design$rows), c("school", "group")]
      drawn <- as.data.frame(simulab::simulate_lca(nrow(rows), probabilities = probabilities,
                                                   proportions = design$profile_probabilities[class, ],
                                                   seed = seed * 10L + class))
      cbind(rows, drawn[items])
    }))
    fit <- multilca(data, items, id = "group", cluster = "school", n_profiles = 2, n_group_classes = 2,
                    n_cluster_classes = 2, n_starts = 10, seed = 1)
    estimates <- coef(fit)
    recovery_replicate(estimates, three_level_intervals(fit), best_truth(estimates, truth_for, orders))
  })
  expect_recovered(replicates, names(truth_for(list(p = 1:2, g = 1:2, h = 1:2))),
                   c("multilca()", "coef.multilpa_three_level()", "confint.multilpa_three_level()"), design)
})
