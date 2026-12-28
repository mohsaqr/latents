# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Three-level models, multilpa(cluster = ) and multilca(cluster = ), beside
# Latent GOLD 6.1 Syntax (ledger row ML-06). Rows in groups in clusters, a
# class at every level: Latent GOLD's group-level class H is the cluster
# class, its case-level class G the group class, and its record-level class K
# (a `dynamic` latent variable with no [=0] or [-1] term, Syntax Guide section
# 6.10) the profile. Kit equivalence/three-level (make-data.R, make-kit.R,
# run-latentgold.sh); fixture fixtures/three-level-latentgold.json
# (make-three-level-latentgold.R); the cases are in helper-three-level.R.
#
# Tolerances, declared before the comparison was run:
#   log likelihood, estimates and standard errors  1e-4: Latent GOLD prints
#     four decimals (half a unit of the last is 5e-5), and as much again is
#     left for where the two programs stop
#   number of parameters                           0
#   posterior class probabilities                  1e-5 (six digits printed)
# Latent GOLD's parameters are logits against the first class or category;
# latents' are formed from its probabilities, with delta-method errors from
# vcov() of the probabilities. Latent GOLD's classes are matched to latents'
# by the nearest estimates, level by level from the profiles up.

latentgold_three_level <- reference_fixture("fixtures/three-level-latentgold.json")
three_level_fits <- c("multilpa()", "multilca()")

# latents' value and delta-method error for every row Latent GOLD printed with
# an error in one case, keyed as Latent GOLD labels it.
three_level_latentgold_rows <- function(case, fit, vcov_type = "observed") {
  rows <- latentgold_three_level$parameters
  rows <- rows[rows$case == case, ]
  spec <- three_level_cases[[sub("r$", "", case)]]
  natural <- coef(fit)
  covariance <- vcov(fit, vcov_type = vcov_type)
  continuous <- setdiff(spec$vars, spec$categorical)
  n <- stats::setNames(spec$classes, c("K", "G", "H"))
  # Latent GOLD's values of a class variable's rows, one row a conditioning class.
  theirs <- function(lhs, given) {
    part <- rows[rows$lhs == lhs & rows$given == given, ]
    matrix(part$estimate[order(part$given_class, as.integer(part$category))],
           nrow = max(1L, max(part$given_class)), byrow = TRUE)
  }
  log_ratio <- function(table) log(table) - log(table[, 1L])
  profile_name <- function(k) sprintf("profile_%d", k)
  # Profiles by their measurement: means, and logits of the nominal indicators.
  measurement <- function(read) do.call(cbind, lapply(spec$vars, read))
  ours_profiles <- measurement(\(v) if (v %in% continuous) {
    matrix(natural[sprintf("measurement.mean.profile_%d.%s", seq_len(n[["K"]]), v)])
  } else {
    categories <- unique(rows$category[rows$lhs == v])
    log_ratio(t(vapply(seq_len(n[["K"]]), \(k) {
      natural[sprintf("measurement.response.profile_%d.%s:%s", k, v, categories)]
    }, numeric(length(categories)))))
  })
  their_profiles <- measurement(\(v) {
    part <- rows[rows$lhs == v & rows$section == "regression", ]
    matrix(part$estimate[order(part$given_class)], nrow = n[["K"]], byrow = TRUE)
  })
  k_of <- three_level_match(ours_profiles, their_profiles)
  profile_table <- t(vapply(seq_len(n[["G"]]), \(g) {
    natural[sprintf("profile.probability.profile_%d.group_class_%d", k_of, g)]
  }, numeric(n[["K"]])))
  g_of <- three_level_match(log_ratio(profile_table), theirs("K", "G"))
  group_table <- t(vapply(seq_len(n[["H"]]), \(h) {
    natural[sprintf("group.probability.group_class_%d.cluster_class_%d", g_of, h)]
  }, numeric(n[["G"]])))
  h_of <- three_level_match(log_ratio(group_table), theirs("G", "H"))
  # The name in coef() of the probability behind a class or category row, and
  # of its reference (Latent GOLD's first).
  probability <- function(lhs, category, given_class) {
    if (identical(lhs, "H")) {
      sprintf("cluster.probability.cluster_class_%d", h_of[[category]])
    } else if (identical(lhs, "G")) {
      sprintf("group.probability.group_class_%d.cluster_class_%d", g_of[[category]],
              h_of[[given_class]])
    } else if (identical(lhs, "K")) {
      sprintf("profile.probability.profile_%d.group_class_%d", k_of[[category]],
              g_of[[given_class]])
    } else {
      sprintf("measurement.response.profile_%d.%s:%s", k_of[[given_class]], lhs, category)
    }
  }
  printed <- rows[!is.na(rows$se), ]
  values <- lapply(seq_len(nrow(printed)), \(i) {
    row <- printed[i, ]
    if (row$lhs %in% continuous) {
      name <- sprintf("measurement.%s.%s.%s",
                      if (row$section == "variances") "variance" else "mean",
                      if (row$given_class == 0L) "shared" else profile_name(k_of[[row$given_class]]),
                      row$lhs)
      return(c(estimate = natural[[name]], se = sqrt(covariance[name, name])))
    }
    class_row <- row$lhs %in% c("H", "G", "K")
    first <- if (class_row) 1L else rows$category[rows$lhs == row$lhs][[1L]]
    category <- if (class_row) as.integer(row$category) else row$category
    numerator <- probability(row$lhs, category, row$given_class)
    reference <- probability(row$lhs, first, row$given_class)
    gradient <- c(1 / natural[[numerator]], -1 / natural[[reference]])
    block <- covariance[c(numerator, reference), c(numerator, reference)]
    c(estimate = log(natural[[numerator]] / natural[[reference]]),
      se = sqrt(drop(gradient %*% block %*% gradient)))
  })
  key <- sprintf("%s %s%s%s", printed$section, printed$lhs,
                 ifelse(nzchar(printed$category), sprintf("(%s)", printed$category), ""),
                 ifelse(nzchar(printed$given), sprintf(" | %s(%d)", printed$given, printed$given_class), ""))
  list(estimate = stats::setNames(vapply(values, `[[`, numeric(1), "estimate"), key),
       se = stats::setNames(vapply(values, `[[`, numeric(1), "se"), key),
       printed = printed, key = key, k_of = k_of, g_of = g_of, h_of = h_of)
}

test_that("the log likelihood and the number of parameters are Latent GOLD's", {
  invisible(lapply(names(three_level_cases), function(case) {
    fit <- three_level_fit(case)
    printed <- latentgold_three_level$fit[latentgold_three_level$fit$case == case, ]
    expect_reference(as.numeric(logLik(fit)), printed$log_likelihood,
                     reference = latentgold_three_level,
                     covers = c(three_level_fits, "logLik.multilpa_three_level()"),
                     quantity = sprintf("log likelihood, case %s", case), tolerance = 1e-4)
    expect_reference(as.integer(attr(logLik(fit), "df")), as.integer(printed$n_parameters),
                     reference = latentgold_three_level,
                     covers = c(three_level_fits, "logLik.multilpa_three_level()"),
                     quantity = sprintf("number of parameters, case %s", case), tolerance = 0)
  }))
})

test_that("the estimates are Latent GOLD's", {
  invisible(lapply(names(three_level_cases), function(case) {
    ours <- three_level_latentgold_rows(case, three_level_fit(case))
    expect_reference(ours$estimate, stats::setNames(ours$printed$estimate, ours$key),
                     reference = latentgold_three_level,
                     covers = c(three_level_fits, "coef.multilpa_three_level()"),
                     quantity = sprintf("means, variances and logits, case %s", case),
                     tolerance = 1e-4)
  }))
})

test_that("the standard errors from the observed information are Latent GOLD's", {
  invisible(lapply(names(three_level_cases), function(case) {
    ours <- three_level_latentgold_rows(case, three_level_fit(case))
    expect_reference(ours$se, stats::setNames(ours$printed$se, ours$key),
                     reference = latentgold_three_level,
                     covers = c(three_level_fits, "vcov.multilpa_three_level()"),
                     quantity = sprintf("standard errors, case %s", case), tolerance = 1e-4)
  }))
})

test_that("the robust standard errors are Latent GOLD's", {
  ours <- three_level_latentgold_rows("p222r", three_level_fit("p222"), vcov_type = "robust")
  expect_reference(ours$se, stats::setNames(ours$printed$se, ours$key),
                   reference = latentgold_three_level,
                   covers = c("multilpa()", "vcov.multilpa_three_level()"),
                   quantity = "robust standard errors, clusters as the units, case p222",
                   tolerance = 1e-4)
})

test_that("the posterior class probabilities of the three levels are Latent GOLD's", {
  invisible(lapply(names(three_level_cases), function(case) {
    fit <- three_level_fit(case)
    data <- three_level_data(case)
    ours <- three_level_latentgold_rows(case, fit)
    theirs <- latentgold_three_level$posteriors[[case]]
    keyed <- function(values, ids, letter) {
      stats::setNames(as.vector(values),
                      sprintf("%s %s, %s%d", ids$what, rep(ids$id, ncol(values)), letter,
                              rep(seq_len(ncol(values)), each = nrow(values))))
    }
    their_matrix <- function(part, letter) {
      do.call(cbind, part[grep(sprintf("^%s[0-9]+$", letter), names(part), value = TRUE)])
    }
    # Clusters, in the order of the table (the clusters' own order in the data).
    clusters <- get_results(fit, "clusters")
    ours_clusters <- as.matrix(clusters[sprintf("probability_cluster_class_%d", ours$h_of)])
    at <- match(theirs$clusters$cluster, clusters$cluster)
    expect_reference(
      keyed(ours_clusters[at, , drop = FALSE], list(what = "cluster", id = theirs$clusters$cluster), "H"),
      keyed(their_matrix(theirs$clusters, "H"), list(what = "cluster", id = theirs$clusters$cluster), "H"),
      reference = latentgold_three_level,
      covers = c(three_level_fits, "get_results.multilpa_three_level()"),
      quantity = sprintf("posterior probabilities of the cluster classes, case %s", case),
      tolerance = 1e-5)
    # Groups: Latent GOLD's gid numbers the groups in their order in the file.
    groups <- get_results(fit, "groups")
    group_key <- paste(data$cluster, data$group)
    gid_of <- match(paste(groups$cluster, groups$group), unique(group_key))
    ours_groups <- as.matrix(groups[sprintf("probability_group_class_%d", ours$g_of)])
    at <- match(theirs$groups$gid, gid_of)
    expect_reference(
      keyed(ours_groups[at, , drop = FALSE], list(what = "group", id = theirs$groups$gid), "G"),
      keyed(their_matrix(theirs$groups, "G"), list(what = "group", id = theirs$groups$gid), "G"),
      reference = latentgold_three_level,
      covers = c(three_level_fits, "get_results.multilpa_three_level()"),
      quantity = sprintf("posterior probabilities of the group classes, case %s", case),
      tolerance = 1e-5)
    # Rows, in the order of the data.
    rows <- predict(fit, type = "posterior")
    ours_rows <- as.matrix(rows[sprintf("probability_profile_%d", ours$k_of)])
    expect_reference(
      keyed(ours_rows[theirs$rows$row, , drop = FALSE], list(what = "row", id = theirs$rows$row), "K"),
      keyed(their_matrix(theirs$rows, "K"), list(what = "row", id = theirs$rows$row), "K"),
      reference = latentgold_three_level,
      covers = c(three_level_fits, "predict.multilpa_three_level()"),
      quantity = sprintf("posterior probabilities of the profiles, case %s", case),
      tolerance = 1e-5)
  }))
})
