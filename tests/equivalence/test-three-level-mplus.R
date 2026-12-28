# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Three-level models, multilpa(cluster = ) and multilca(cluster = ), beside
# Mplus 9.1.1 (ledger row ML-06). Kit equivalence/three-level (make-mplus.R,
# run-mplus.sh); fixture fixtures/three-level-mplus.json
# (make-three-level-mplus.R); the cases are in helper-three-level.R.
#
# What Mplus fits of this model, and so what is compared:
# - Mplus refuses a mixture with three levels ("TYPE=MIXTURE cannot be used in
#   conjunction with TYPE=THREELEVEL."; the fixture keeps the message).
# - The model is a two-level mixture when a group is one record (its rows side
#   by side, a class variable a row, the cluster's class a between-level
#   class), for groups of one size: cases p222 and c222. There the equality
#   label of the rows' regressions on the group class does not hold for the
#   regression written first, and Mplus estimates 14 parameters where the
#   model has 13 (case free14 of the fixture, not compared). So Mplus was
#   given the rows' class probabilities at latents' estimates and estimated
#   the rest: its log likelihood, its estimates of the remaining parameters
#   and their standard errors are compared, the errors with latents' errors
#   conditional on those probabilities.
# - With one cluster class the model has one level in the wide form, where
#   the label holds: every parameter is Mplus's own estimate (case single).
#
# Tolerance, declared before the comparison was run: 1e-3 for the log
# likelihood, the estimates and the standard errors. Mplus prints three
# decimals (half a unit of the last is 5e-4), and as much again is left for
# where the two programs stop. The number of parameters is exact.

mplus_three_level <- reference_fixture("fixtures/three-level-mplus.json")

# The free coordinates of the natural parameters (one probability of each pair
# is left out), the model's two classes at every level.
three_level_free <- function(fit, case) {
  spec <- three_level_cases[[case]]
  continuous <- setdiff(spec$vars, spec$categorical)
  clusters <- seq_len(fit$n_cluster_classes)
  c(as.vector(outer(continuous, 1:2, \(v, k) sprintf("measurement.mean.profile_%d.%s", k, v))),
    as.vector(outer(continuous, 1:2, \(v, k) sprintf("measurement.variance.profile_%d.%s", k, v))),
    as.vector(outer(spec$categorical, 1:2, \(v, k) sprintf("measurement.response.profile_%d.%s:0", k, v))),
    sprintf("profile.probability.profile_1.group_class_%d", 1:2),
    sprintf("group.probability.group_class_1.cluster_class_%d", clusters),
    if (length(clusters) > 1L) "cluster.probability.cluster_class_1")
}

# Mplus's parameters as functions of the free coordinates: Mplus's first class
# of the rows, of the groups and of the clusters is latents' `map$k`, `map$g`
# and `map$h`.
three_level_mplus_values <- function(free, case, keys, map) {
  spec <- three_level_cases[[case]]
  logit <- function(p) log(p / (1 - p))
  other <- function(class) 3L - class
  first <- function(probability, ours) if (ours == 1L) probability else 1 - probability
  profile <- function(k) if (k == 1L) map$k else other(map$k)
  k_given <- function(g) {
    first(free[[sprintf("profile.probability.profile_1.group_class_%d", g)]], map$k)
  }
  g_given <- function(h) {
    first(free[[sprintf("group.probability.group_class_1.cluster_class_%d", h)]], map$g)
  }
  one <- function(key) {
    measurement <- regmatches(key, regexec("^(mean|variance|threshold) (\\S+) \\| k([12])$", key))[[1L]]
    if (length(measurement)) {
      k <- profile(as.integer(measurement[[4L]]))
      return(switch(measurement[[2L]],
        mean = free[[sprintf("measurement.mean.profile_%d.%s", k, measurement[[3L]])]],
        variance = free[[sprintf("measurement.variance.profile_%d.%s", k, measurement[[3L]])]],
        threshold = logit(free[[sprintf("measurement.response.profile_%d.%s:0", k, measurement[[3L]])]])))
    }
    switch(key,
      "k#1 intercept" = logit(k_given(other(map$g))),
      "k#1 on cg#1" = logit(k_given(map$g)) - logit(k_given(other(map$g))),
      "cg#1 mean" = logit(g_given(1L)),
      "cg#1 intercept" = logit(g_given(other(map$h))),
      "cg#1 on cb#1" = logit(g_given(map$h)) - logit(g_given(other(map$h))),
      "cb#1 mean" = logit(first(free[["cluster.probability.cluster_class_1"]], map$h)))
  }
  stats::setNames(vapply(keys, one, numeric(1)), keys)
}

# latents' value and error of every parameter Mplus estimated in one case.
# `held` are the coordinates Mplus was given: the errors are then conditional
# on them (the inverse of the information of the others).
three_level_mplus_rows <- function(case, fit, data_case, maps, held = character()) {
  printed <- mplus_three_level$parameters
  printed <- printed[printed$case == case & !is.na(printed$se), ]
  names <- three_level_free(fit, data_case)
  free <- coef(fit)[names]
  covariance <- vcov(fit)[names, names]
  estimated <- setdiff(names, held)
  conditional <- covariance[estimated, estimated]
  if (length(held)) {
    conditional <- conditional - covariance[estimated, held] %*%
      solve(covariance[held, held], covariance[held, estimated])
  }
  value <- function(map) \(point) {
    full <- free
    full[estimated] <- point
    three_level_mplus_values(full, data_case, printed$key, map)
  }
  distance <- vapply(maps, \(map) sum((value(map)(free[estimated]) - printed$estimate)^2), numeric(1))
  map <- maps[[which.min(distance)]]
  jacobian <- numDeriv::jacobian(value(map), free[estimated])
  list(estimate = value(map)(free[estimated]),
       se = stats::setNames(sqrt(diag(jacobian %*% conditional %*% t(jacobian))), printed$key),
       printed = printed)
}

three_level_mplus_compare <- function(ours, fit, case, covers, n_parameters, what) {
  printed_fit <- mplus_three_level$fit[mplus_three_level$fit$case == case, ]
  expect_reference(as.numeric(logLik(fit)), printed_fit$log_likelihood,
                   reference = mplus_three_level,
                   covers = c(covers, "logLik.multilpa_three_level()"),
                   quantity = sprintf("log likelihood, %s", what), tolerance = 1e-3)
  expect_reference(as.integer(n_parameters), as.integer(printed_fit$n_parameters),
                   reference = mplus_three_level,
                   covers = c(covers, "logLik.multilpa_three_level()"),
                   quantity = sprintf("number of parameters Mplus estimated, %s", what),
                   tolerance = 0)
  expect_reference(ours$estimate, stats::setNames(ours$printed$estimate, ours$printed$key),
                   reference = mplus_three_level,
                   covers = c(covers, "coef.multilpa_three_level()"),
                   quantity = sprintf("estimates, %s", what), tolerance = 1e-3)
  expect_reference(ours$se, stats::setNames(ours$printed$se, ours$printed$key),
                   reference = mplus_three_level,
                   covers = c(covers, "vcov.multilpa_three_level()"),
                   quantity = sprintf("standard errors, %s", what), tolerance = 1e-3)
}

test_that("with the rows' class probabilities given, Mplus's fit of the rest is latents'", {
  invisible(lapply(c("p222", "c222"), function(case) {
    fit <- three_level_fit(case)
    # Mplus's classes of the rows and of the groups are latents' (the values it
    # was given say so); its cluster classes are in either order.
    maps <- lapply(1:2, \(h) list(k = 1L, g = 1L, h = h))
    held <- sprintf("profile.probability.profile_1.group_class_%d", 1:2)
    ours <- three_level_mplus_rows(case, fit, case, maps, held)
    three_level_mplus_compare(
      ours, fit, case, if (case == "c222") "multilca()" else "multilpa()",
      attr(logLik(fit), "df") - length(held),
      sprintf("case %s, the rows' class probabilities held at latents' estimates", case))
  }))
})

test_that("with one cluster class every estimate is Mplus's", {
  data <- three_level_data("p222")
  fit <- multilpa(data, c("y1", "y2"), id = "group", cluster = "cluster", n_profiles = 2L,
                  n_group_classes = 2L, n_cluster_classes = 1L, n_starts = 20L, seed = 1L,
                  tol = 1e-12, max_iter = 20000L)
  maps <- do.call(c, lapply(1:2, \(k) lapply(1:2, \(g) list(k = k, g = g, h = 1L))))
  ours <- three_level_mplus_rows("single", fit, "p222", maps)
  three_level_mplus_compare(ours, fit, "single", "multilpa()", attr(logLik(fit), "df"),
                            "case p222 with one cluster class")
})
