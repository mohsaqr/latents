# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lta(random_intercept = TRUE) with measurement per occasion (of every
# indicator and of one), direct effects of a covariate on indicators and
# group classes with a group covariate, against Mplus 9.1.1. Binary
# indicators: TYPE = MIXTURE, ESTIMATOR = ML, ALGORITHM = INTEGRATION,
# INTEGRATION = GAUSSHERMITE(30); continuous indicators need no numerical
# integration in Mplus. The runs are in the kit equivalence/ri-lta-options/
# (2026-12-21 and -22); their saved results are written to fixtures/ by
# fixtures/make-lta-random-intercept-options.py. The models of the three
# profiles and of the group classes are compared with Mplus's run of 60
# integration points from the best start of its search with 30: between 30
# and 60 points Mplus's standard errors of these models move by up to 3.4e-4
# of their value and its estimates by up to 7e-5 (the kit's README).
#
# Tolerances, fixed before the comparisons were run, are those of
# test-lta-random-intercept-chain.R, which has the same Mplus settings: 1e-3
# on the log likelihood, 1e-4 on estimates, 1e-4 relative on standard errors
# (both programs from the observed information).
#
# Mplus's classes are matched to the profiles by the intercepts of the
# indicators (an intercept of a binary indicator is a threshold with the
# sign changed), and its loadings are given latents' sign (a positive sum).
# Its class logits are against the last class: `[c2#k]` is the logit of
# moving into class k from the last class, and `c2#k ON c1#m` what being in
# class m adds to it. latents holds the logits of moving against staying, of
# which Mplus's are linear combinations; their standard errors are those of
# the combinations under latents' covariance.

options_covers <- c("lta()", "coef.multilpa_ri_lta()")
options_errors <- c("lta()", "vcov.multilpa_ri_lta()")

# The order of the profiles that puts them on Mplus's classes: the
# permutation whose intercepts are nearest to Mplus's.
options_classes <- function(intercepts, reference) {
  n <- nrow(intercepts)
  orders <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
  orders <- orders[apply(orders, 1L, function(order) !anyDuplicated(order)), , drop = FALSE]
  distance <- apply(orders, 1L, function(order) sum((intercepts[order, ] - reference)^2))
  unname(orders[which.min(distance), ])
}

# Estimates and standard errors of linear combinations of the coefficients:
# each combination is a vector of weights named by the coefficients it
# combines (a name may recur; its weights add).
options_combine <- function(fit, combinations) {
  theta <- coef(fit)
  weights <- t(vapply(combinations, function(combination) {
    row <- stats::setNames(numeric(length(theta)), names(theta))
    total <- tapply(combination, names(combination), sum)
    row[names(total)] <- total
    row
  }, numeric(length(theta))))
  list(estimate = drop(weights %*% theta),
       error = sqrt(diag(weights %*% vcov(fit) %*% t(weights))))
}

# Mplus's logits of one class variable given the one before, as combinations
# of latents' logits of moving against staying. `origin` and `destination`
# hold the profile that is each of Mplus's classes of the two class variables
# (with measurement per occasion the classes of an occasion are labelled on
# their own); `stem` is what precedes the move in the names of the
# coefficients (`transition.occasion_2.`). In Mplus's order: the means
# `[c#k]`, then `c#k ON previous#m` by k and m.
options_mplus_moves <- function(origin, destination, stem) {
  n <- length(origin)
  free <- seq_len(n - 1L)
  move <- function(from, to, weight) {
    if (from == to) return(numeric())
    stats::setNames(weight, sprintf("%sprofile_%d->profile_%d", stem, from, to))
  }
  # The logit of Mplus's class k against its last class, from its class m.
  logit <- function(m, k, weight = 1) {
    c(move(origin[m], destination[k], weight), move(origin[m], destination[n], -weight))
  }
  means <- lapply(free, function(k) logit(n, k))
  slopes <- unlist(lapply(free, function(k) {
    lapply(free, function(m) c(logit(m, k), logit(n, k, -1)))
  }), recursive = FALSE)
  c(means, slopes)
}

# Mplus's logits of the first class variable against its last class.
options_mplus_initial <- function(classes, stem, n_profiles) {
  last <- classes[length(classes)]
  term <- function(profile, weight) {
    if (profile == n_profiles) return(numeric())
    stats::setNames(weight, sprintf("%sprofile_%d", stem, profile))
  }
  lapply(classes[-length(classes)], function(k) c(term(k, 1), term(last, -1)))
}

expect_options_reference <- function(actual, mplus, names_of, quantity, error = FALSE,
                                     covers = if (error) options_errors else options_covers) {
  reference <- unlist(if (error) mplus$standard_error else mplus$estimate)[names_of]
  stopifnot("the fixture must hold every compared parameter" = !anyNA(reference))
  expect_reference(unname(actual), unname(reference), reference = "Mplus", covers = covers,
                   quantity = quantity, tolerance = 1e-4,
                   measure = if (error) "relative" else "absolute")
}

expect_options_fit <- function(fit, mplus, data_name) {
  expect_reference(as.numeric(logLik(fit)), mplus$log_likelihood, reference = "Mplus",
                   covers = c("lta()", "logLik.multilpa_ri_lta()"),
                   quantity = paste("log likelihood,", data_name), tolerance = 1e-3)
  expect_reference(length(coef(fit)), mplus$n_parameters, reference = "Mplus",
                   covers = options_covers,
                   quantity = paste("number of free parameters,", data_name), tolerance = 0)
}

# Loadings with their standard errors; Mplus's sign is arbitrary. With
# `reason` the standard errors are known to differ, for that reason.
expect_options_loadings <- function(fit, mplus, data_name, reason = NULL) {
  loadings <- sprintf("loading_%s", fit$vars)
  estimate <- unlist(mplus$estimate)[loadings]
  expect_reference(unname(fit$loadings), unname(sign(sum(estimate)) * estimate),
                   reference = "Mplus", covers = options_covers,
                   quantity = paste("loadings of the random intercept,", data_name),
                   tolerance = 1e-4)
  errors <- sqrt(diag(vcov(fit)))[sprintf("loading.%s", fit$vars)]
  quantity <- paste("standard errors of the loadings,", data_name)
  if (is.null(reason)) {
    return(expect_options_reference(errors, mplus, loadings, quantity, error = TRUE))
  }
  expect_known_difference(unname(errors), unname(unlist(mplus$standard_error)[loadings]),
                          reference = "Mplus", covers = options_errors, quantity = quantity,
                          tolerance = 1e-4, measure = "relative", reason = reason)
}

# The chain of a model with transitions per occasion, as Mplus's logits.
# `classes` holds, per occasion, the profile that is each of Mplus's classes.
expect_options_chain <- function(fit, mplus, classes, data_name) {
  n_occasions <- length(classes)
  combinations <- c(
    options_mplus_initial(classes[[1L]], "initial.", fit$n_profiles),
    unlist(lapply(seq_len(n_occasions)[-1L], function(occasion) {
      options_mplus_moves(classes[[occasion - 1L]], classes[[occasion]],
                          sprintf("transition.occasion_%d.", occasion))
    }), recursive = FALSE))
  free <- seq_along(classes[[1L]][-1L])
  names_of <- c(
    sprintf("c1_mean_%d", free),
    unlist(lapply(seq_len(n_occasions)[-1L], function(occasion) {
      c(sprintf("c%d_mean_%d", occasion, free),
        sprintf("c%d_%d_on_%d", occasion, rep(free, each = length(free)), free))
    })))
  ours <- options_combine(fit, combinations)
  expect_options_reference(ours$estimate, mplus, names_of,
                           paste("initial and transition logits, as Mplus's class means",
                                 "and regressions,", data_name))
  expect_options_reference(ours$error, mplus, names_of,
                           paste("standard errors of the initial and transition logits,",
                                 data_name), error = TRUE)
}

options_read <- function(name) {
  utils::read.csv(reference_data(sprintf("data/lta-random-intercept-options-%s.csv", name)))
}
options_fixture <- function(case) {
  reference_fixture(sprintf("fixtures/lta-random-intercept-options-%s-mplus.json", case))
}

# Thresholds of binary indicators per occasion and class, as intercepts.
options_thresholds <- function(mplus, items, occasions, classes) {
  grid <- expand.grid(item = items, class = classes, occasion = occasions,
                      stringsAsFactors = FALSE)
  ifelse(is.na(grid$occasion), sprintf("threshold_c%d_%s", grid$class, grid$item),
         sprintf("threshold_t%d_c%d_%s", grid$occasion, grid$class, grid$item))
}

test_that("a random-intercept model with measurement per occasion equals Mplus's", {
  mplus <- options_fixture("occ-occasion")
  items <- c("u1", "u2", "u3")
  fit <- lta(options_read("occ"), items, id = "id", time = "time", n_profiles = 2,
             categorical = items, random_intercept = TRUE, measurement = "occasion",
             transitions = "occasion", n_starts = 3, seed = 1)
  data_name <- "binary panel, measurement per occasion"
  # The classes of an occasion are labelled on their own in both programs.
  classes <- lapply(1:3, function(occasion) {
    theirs <- options_thresholds(mplus, items, occasion, 1:2)
    options_classes(fit$measurement_by_occasion[[occasion]]$intercepts,
                    matrix(-unlist(mplus$estimate)[theirs], 2L, byrow = TRUE))
  })
  expect_options_fit(fit, mplus, data_name)
  expect_options_loadings(fit, mplus, data_name)
  ours <- sprintf("intercept.occasion_%d.profile_%d.%s", rep(1:3, each = 6L),
                  rep(unlist(classes), each = 3L), items)
  theirs <- options_thresholds(mplus, items, 1:3, 1:2)
  expect_options_reference(-coef(fit)[ours], mplus, theirs,
                           paste("thresholds of the items by occasion and class,", data_name))
  expect_options_reference(sqrt(diag(vcov(fit)))[ours], mplus, theirs,
                           paste("standard errors of the thresholds,", data_name),
                           error = TRUE)
  expect_options_chain(fit, mplus, classes, data_name)
})

test_that("a random-intercept model with partial measurement invariance equals Mplus's", {
  mplus <- options_fixture("occ-partial")
  items <- c("u1", "u2", "u3")
  fit <- lta(options_read("occ"), items, id = "id", time = "time", n_profiles = 2,
             categorical = items, random_intercept = TRUE,
             measurement = list(occasion = "u1"), transitions = "occasion", n_starts = 3,
             seed = 1)
  data_name <- "binary panel, one item per occasion"
  # The items that are equal over the occasions tie the classes' labels.
  first <- sprintf("threshold_c%d_%s", rep(1:2, each = 2L), c("u2", "u3"))
  classes <- options_classes(
    fit$measurement_by_occasion[[1L]]$intercepts[, c("u2", "u3")],
    matrix(-unlist(mplus$estimate)[first], 2L, byrow = TRUE))
  expect_options_fit(fit, mplus, data_name)
  expect_options_loadings(fit, mplus, data_name)
  ours <- c(sprintf("intercept.occasion_%d.profile_%d.u1", rep(1:3, each = 2L), classes),
            sprintf("intercept.profile_%d.%s", rep(classes, each = 2L), c("u2", "u3")))
  theirs <- c(sprintf("threshold_t%d_c%d_u1", rep(1:3, each = 2L), 1:2),
              sprintf("threshold_c%d_%s", rep(1:2, each = 2L), c("u2", "u3")))
  expect_options_reference(-coef(fit)[ours], mplus, theirs,
                           paste("thresholds of the items,", data_name))
  expect_options_reference(sqrt(diag(vcov(fit)))[ours], mplus, theirs,
                           paste("standard errors of the thresholds,", data_name),
                           error = TRUE)
  expect_options_chain(fit, mplus, rep(list(classes), 3L), data_name)
})

test_that("a random-intercept model of continuous indicators per occasion equals Mplus's", {
  mplus <- options_fixture("cont-occasion")
  items <- c("y1", "y2", "y3")
  fit <- lta(options_read("cont"), items, id = "id", time = "time", n_profiles = 2,
             random_intercept = TRUE, measurement = "occasion", transitions = "occasion",
             n_starts = 3, seed = 1)
  data_name <- "continuous panel, measurement per occasion"
  classes <- lapply(1:3, function(occasion) {
    theirs <- sprintf("mean_t%d_c%d_%s", occasion, rep(1:2, each = 3L), items)
    options_classes(fit$measurement_by_occasion[[occasion]]$intercepts,
                    matrix(unlist(mplus$estimate)[theirs], 2L, byrow = TRUE))
  })
  expect_options_fit(fit, mplus, data_name)
  expect_options_loadings(fit, mplus, data_name)
  # The table of the means and residual variances, in Mplus's order: by
  # occasion, class and indicator.
  table <- as.data.frame(get_results(fit, "profiles"))
  table$class <- vapply(seq_len(nrow(table)), function(row) {
    match(table$profile[row], classes[[table$occasion[row]]])
  }, integer(1))
  table <- table[order(table$occasion, table$class, match(table$indicator, items)), ]
  cells <- sprintf("t%d_c%d_%s", table$occasion, table$class, table$indicator)
  covers <- c("lta()", "get_results.multilpa_ri_lta()")
  expect_options_reference(table$mean, mplus, paste0("mean_", cells),
                           paste("means by occasion and class,", data_name), covers = covers)
  expect_options_reference(table$variance, mplus, paste0("variance_", cells),
                           paste("residual variances by occasion and class,", data_name),
                           covers = covers)
  expect_options_reference(table$standard_error, mplus, paste0("mean_", cells),
                           paste("standard errors of the means,", data_name), error = TRUE,
                           covers = covers)
  expect_options_reference(table$variance_standard_error, mplus, paste0("variance_", cells),
                           paste("standard errors of the residual variances,", data_name),
                           error = TRUE, covers = covers)
  expect_options_chain(fit, mplus, classes, data_name)
})

test_that("a three-profile random-intercept model with direct effects equals Mplus's", {
  mplus <- options_fixture("three-direct")
  items <- c("u1", "u2", "u3", "u4")
  fit <- lta(options_read("three"), items, id = "id", time = "time", n_profiles = 3,
             categorical = items, random_intercept = TRUE,
             direct_effects = c("u1 ~ z", "u2 ~ z"), transitions = "occasion",
             n_starts = 1, seed = 1)
  data_name <- "binary panel, three profiles, direct effects"
  theirs <- options_thresholds(mplus, items, NA, 1:3)
  classes <- options_classes(fit$intercepts,
                             matrix(-unlist(mplus$estimate)[theirs], 3L, byrow = TRUE))
  expect_options_fit(fit, mplus, data_name)
  expect_options_loadings(fit, mplus, data_name, reason = paste(
    "Mplus's standard errors of the loadings depend on its number of integration",
    "points: against latents' they are 5e-4 to 1.9e-3 of their value larger with 15",
    "points, 1.3e-4 to 3.0e-4 smaller with 30 and 0.9e-4 to 2.0e-4 smaller with 60 (the",
    "fixture; Mplus takes at most 69), at estimates and a log likelihood that agree.",
    "latents' move by 2e-9 of their value when its nodes are doubled from 61 to 121",
    "(equivalence/ri-lta-options/precision.R and README.md)."))
  ours <- sprintf("intercept.profile_%d.%s", rep(classes, each = 4L), items)
  expect_options_reference(-coef(fit)[ours], mplus, theirs,
                           paste("thresholds of the items by class,", data_name))
  expect_options_reference(sqrt(diag(vcov(fit)))[ours], mplus, theirs,
                           paste("standard errors of the thresholds,", data_name),
                           error = TRUE)
  effects <- as.data.frame(get_results(fit, "direct_effects"))
  covers <- c("lta()", "get_results.multilpa_ri_lta()")
  expect_options_reference(effects$estimate, mplus, c("direct_u1_z", "direct_u2_z"),
                           paste("direct effects of the covariate,", data_name),
                           covers = covers)
  expect_options_reference(effects$standard_error, mplus, c("direct_u1_z", "direct_u2_z"),
                           paste("standard errors of the direct effects,", data_name),
                           error = TRUE, covers = covers)
  expect_options_chain(fit, mplus, rep(list(classes), 3L), data_name)
})

# The chains of two group classes with homogeneous transitions, and the
# classes' logits. In Mplus's input the logit of entering class 1 from class
# 2 is `[c2#1]` in the last class of `c` and `c2#1 ON c#1` more in its first
# class, and the slope `c2#1 ON c1#1` is one per class of `c`, all equal over
# the occasions; the last class of `c` is the reference of its logit, which
# latents takes against its first group class.
expect_options_groups <- function(fit, mplus, data_name, covariate = FALSE) {
  first <- sprintf("threshold_c%d_%s", rep(1:2, each = 3L), fit$vars)
  classes <- options_classes(fit$intercepts,
                             matrix(-unlist(mplus$estimate)[first], 2L, byrow = TRUE))
  expect_options_fit(fit, mplus, data_name)
  expect_options_loadings(fit, mplus, data_name)
  ours <- sprintf("intercept.profile_%d.%s", rep(classes, each = 3L), fit$vars)
  expect_options_reference(-coef(fit)[ours], mplus, first,
                           paste("thresholds of the items by class,", data_name))
  expect_options_reference(sqrt(diag(vcov(fit)))[ours], mplus, first,
                           paste("standard errors of the thresholds,", data_name),
                           error = TRUE)
  # The group class that is Mplus's class 1 of `c`: the one with its logit
  # of entering class 1 from class 2.
  enter <- sprintf("transition.group_class_%d.profile_%d->profile_%d", 1:2, classes[2L],
                   classes[1L])
  groups <- order(abs(coef(fit)[enter] - (mplus$estimate$c2_mean_1 + mplus$estimate$c2_on_c)))
  chain <- function(group) {
    stem <- sprintf("group_class_%d.", groups[group])
    c(options_mplus_moves(classes, classes, paste0("transition.", stem)),
      options_mplus_initial(classes, paste0("initial.", stem), 2L))
  }
  one <- chain(1L)
  two <- chain(2L)
  sign <- if (groups[1L] == 1L) 1 else -1
  combinations <- c(
    list(two[[1L]], c(one[[1L]], -two[[1L]]), one[[2L]], two[[2L]], two[[3L]],
         c(one[[3L]], -two[[3L]]),
         # The logit of Mplus's class 1 of `c` against its class 2.
         c("group.group_class_2" = -sign)),
    if (covariate) list(c("group.w.group_class_2" = -sign)))
  names_of <- c("c2_mean_1", "c2_on_c", "g1_on", "g2_on", "c1_mean_1", "c1_on_c", "c_mean",
                if (covariate) "c_on_w")
  result <- options_combine(fit, combinations)
  expect_options_reference(result$estimate, mplus, names_of,
                           paste("logits of the chains of the group classes and of the",
                                 "classes, as Mplus's,", data_name))
  expect_options_reference(result$error, mplus, names_of,
                           paste("standard errors of those logits,", data_name), error = TRUE)
}

options_group_fit <- function(...) {
  items <- c("u1", "u2", "u3")
  lta(options_read("group"), items, id = "id", time = "time", n_profiles = 2,
      categorical = items, random_intercept = TRUE, n_group_classes = 2, n_starts = 2,
      seed = 1, ...)
}

test_that("a random-intercept model with two group classes equals Mplus's", {
  mplus <- options_fixture("group-classes")
  expect_options_groups(options_group_fit(), mplus, "binary panel, two group classes")
})

test_that("a random-intercept model with a covariate of the group class equals Mplus's", {
  mplus <- options_fixture("group-covariate")
  expect_options_groups(options_group_fit(group_covariates = "w"), mplus,
                        "binary panel, two group classes and a group covariate",
                        covariate = TRUE)
})
