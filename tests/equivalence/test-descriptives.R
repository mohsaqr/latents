# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# descriptives(): counts, means, standard deviations, ranges and the one-way
# random-effects intraclass correlation of the model variables, for a data
# frame and for the data a fit was built from. References: base R's summaries
# (stats), and the ICC(1) from the mean squares of stats::aov() with the
# unbalanced-design group size n0 (Shrout and Fleiss 1979; Snijders and
# Bosker 2012, eq. 3.12): (MSB - MSW) / (MSB + (n0 - 1) MSW).

# The descriptive table a reader would write in base R, one row per variable.
reference_descriptives <- function(data, vars, id) {
  rows <- lapply(vars, \(variable) {
    values <- data[[variable]]
    kept <- !is.na(values)
    observed <- values[kept]
    groups <- factor(data[[id]][kept])
    squares <- summary(stats::aov(observed ~ groups))[[1L]][["Mean Sq"]]
    sizes <- as.vector(table(groups))
    k <- length(sizes)
    n0 <- (sum(sizes) - sum(sizes^2) / sum(sizes)) / (k - 1)
    data.frame(variable = variable, n = length(observed), n_missing = sum(!kept), mean = mean(observed),
               sd = stats::sd(observed), min = min(observed), max = max(observed),
               n_distinct = length(unique(observed)), n_groups = k,
               icc = (squares[[1L]] - squares[[2L]]) / (squares[[1L]] + (n0 - 1) * squares[[2L]])) |>
      transform(icc2 = (squares[[1L]] - squares[[2L]]) / squares[[1L]],
                design_effect = 1 + (mean(sizes) - 1) * icc) |>
      transform(effective_n = n / design_effect)
  })
  do.call(rbind, rows)
}

two_level_data <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(2)
  # Unequal group sizes, so that n0 differs from the mean group size.
  sizes <- rep(c(5L, 8L, 11L), 10L)
  g <- rep(seq_along(sizes), sizes)
  u <- stats::rnorm(length(sizes))[g]
  n <- length(g)
  data <- data.frame(g = g, y1 = stats::rnorm(n, ifelse(seq_len(n) %% 2 == 0, 0, 3)) + u,
                     y2 = stats::rnorm(n) + u, z = stats::rnorm(n))
  data$y2[c(4L, 50L)] <- NA
  data
}

test_that("a data frame's descriptives equal base R and the ANOVA intraclass correlation", {
  data <- two_level_data()
  # Sums, square roots and one ratio of mean squares: rounding only.
  expect_reference(descriptives(data, vars = c("y1", "y2", "z"), id = "g"),
                   reference_descriptives(data, c("y1", "y2", "z"), "g"), reference = "stats",
                   covers = c("descriptives()", "descriptives.data.frame()"),
                   quantity = "descriptives of three variables, unequal groups", tolerance = 1e-10,
                   measure = "relative", key = "variable",
                   note = "ICC(1) from the mean squares of stats::aov(); n0 = (N - sum n_j^2 / N) / (k - 1).")
})

test_that("a fit's descriptives are those of the data it was fitted to", {
  data <- two_level_data()
  complete <- subset(data, !is.na(y2))
  profile_fit <- multilpa(complete, c("y1", "y2"), id = "g", n_profiles = 2, n_group_classes = 1,
                          n_starts = 2, seed = 1)
  expected <- reference_descriptives(complete, c("y1", "y2"), "g")
  expect_reference(descriptives(profile_fit), expected, reference = "stats",
                   covers = c("multilpa()", "descriptives.multilpa()"), quantity = "descriptives of a multilpa() fit",
                   tolerance = 1e-10, measure = "relative", key = "variable")
  covariate_fit <- multilpa(complete, c("y1", "y2"), id = "g", n_profiles = 2, n_group_classes = 1,
                            profile_covariates = "z", n_starts = 2, seed = 1)
  expect_reference(descriptives(covariate_fit), expected, reference = "stats",
                   covers = c("multilpa()", "descriptives.multilpa_covariates()"),
                   quantity = "descriptives of a fit with covariates", tolerance = 1e-10, measure = "relative",
                   key = "variable")
  sequences <- subset(course_engagement, student <= 30)
  transition_fit <- lta(sequences, c("browse", "lectures"), id = "student", n_profiles = 2, time = "sequence",
                        n_starts = 2, seed = 1)
  expect_reference(descriptives(transition_fit), reference_descriptives(sequences, c("browse", "lectures"), "student"),
                   reference = "stats", covers = c("lta()", "descriptives.multilpa_transitions()"),
                   quantity = "descriptives of an lta() fit", tolerance = 1e-10, measure = "relative", key = "variable")
})

# ICC(2), the design effect and the effective sample size. ICC(2) is
# (MSB - MSW) / MSB (Bliese 2000); the design effect is 1 + (m - 1) ICC(1) with
# m the mean group size (Kish 1965; Muthen and Satorra 1995).
balanced_two_level_data <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(3)
  g <- rep(1:40, each = 6)
  u <- stats::rnorm(40)[g]
  data.frame(g = g, y1 = 0.6 * u + stats::rnorm(240), y2 = 1.5 * u + stats::rnorm(240),
             y3 = 0.3 * u + stats::rnorm(240))
}
.reliability_vars <- c("y1", "y2", "y3")
.reliability_columns <- c("variable", "icc", "icc2", "design_effect", "effective_n")

test_that("ICC(2) equals multilevel and psych with unequal groups", {
  skip_if_not_installed("multilevel")
  skip_if_not_installed("psych")
  data <- stats::na.omit(two_level_data())
  vars <- c("y1", "y2", "z")
  ours <- subset(descriptives(data, vars = vars, id = "g"), select = c(variable, icc2))
  fits <- lapply(vars, \(variable) stats::aov(data[[variable]] ~ factor(data$g)))
  # The same ratio of the same two mean squares: rounding only.
  expect_reference(ours, data.frame(variable = vars, icc2 = vapply(fits, multilevel::ICC2, numeric(1))),
                   reference = "multilevel", covers = "descriptives()",
                   quantity = "ICC(2) of three variables, unequal groups", tolerance = 1e-10,
                   measure = "absolute", key = "variable", note = "multilevel::ICC2() of stats::aov().")
  by_group <- psych::statsBy(data, "g")
  expect_reference(ours, data.frame(variable = vars, icc2 = unname(by_group$ICC2[vars])),
                   reference = "psych", covers = "descriptives()",
                   quantity = "ICC(2) of three variables, unequal groups", tolerance = 1e-10,
                   measure = "absolute", key = "variable", note = "psych::statsBy()$ICC2.")
  # Both packages put the mean group size where descriptives() puts n0, so
  # their ICC(1) is smaller in size when the groups are unequal.
  expect_known_difference(
    subset(descriptives(data, vars = vars, id = "g"), select = c(variable, icc)),
    data.frame(variable = vars, icc = vapply(fits, multilevel::ICC1, numeric(1))),
    reference = "multilevel", covers = "descriptives()",
    quantity = "ICC(1) of three variables, unequal groups", tolerance = 1e-10, measure = "absolute",
    key = "variable",
    reason = "multilevel::ICC1() divides by MSB + (m - 1) MSW with m the mean group size; descriptives() uses the size-corrected n0 of the one-way random-effects model (Snijders and Bosker 2012, eq. 3.12). The two are equal for balanced groups; here they differ by at most 0.0008.")
})

test_that("with balanced groups every statistic equals multilevel, psych, misty and lme4", {
  skip_if_not_installed("multilevel")
  skip_if_not_installed("psych")
  data <- balanced_two_level_data()
  ours <- subset(descriptives(data, vars = .reliability_vars, id = "g"), select = .reliability_columns)
  fits <- lapply(.reliability_vars, \(variable) stats::aov(data[[variable]] ~ factor(data$g)))
  by_group <- psych::statsBy(data, "g")
  expect_reference(subset(ours, select = c(variable, icc, icc2)),
                   data.frame(variable = .reliability_vars, icc = vapply(fits, multilevel::ICC1, numeric(1)),
                              icc2 = vapply(fits, multilevel::ICC2, numeric(1))),
                   reference = "multilevel", covers = "descriptives()",
                   quantity = "ICC(1) and ICC(2), 40 groups of 6", tolerance = 1e-10, measure = "absolute",
                   key = "variable", note = "With equal group sizes n0 is the group size, so ICC(1) agrees as well.")
  expect_reference(subset(ours, select = c(variable, icc, icc2)),
                   data.frame(variable = .reliability_vars, icc = unname(by_group$ICC1[.reliability_vars]),
                              icc2 = unname(by_group$ICC2[.reliability_vars])),
                   reference = "psych", covers = "descriptives()",
                   quantity = "ICC(1) and ICC(2), 40 groups of 6", tolerance = 1e-10, measure = "absolute",
                   key = "variable", note = "psych::statsBy().")
  skip_if_not_installed("misty")
  skip_if_not_installed("lme4")
  described <- misty::multilevel.descript(data, y1, y2, y3, cluster = "g", output = FALSE)$result
  # misty fits a random-intercept model by REML, which equals the ANOVA
  # estimator for balanced groups with a positive between-group variance; the
  # tolerance is the optimiser's.
  expect_reference(ours,
                   data.frame(variable = .reliability_vars, icc = unname(described$icc1.l2[.reliability_vars]),
                              icc2 = unname(described$icc2.l2[.reliability_vars]),
                              design_effect = unname(described$deff[.reliability_vars]),
                              effective_n = unname(described$n.effect[.reliability_vars])),
                   reference = "misty", covers = "descriptives()",
                   quantity = "ICC(1), ICC(2), design effect and effective sample size, 40 groups of 6",
                   tolerance = 1e-6, measure = "relative", key = "variable",
                   note = "misty::multilevel.descript(): REML variance components, design effect 1 + (m - 1) ICC(1).")
  reml <- vapply(.reliability_vars, \(variable) {
    frame <- data.frame(y = data[[variable]], g = data$g)
    components <- as.data.frame(lme4::VarCorr(lme4::lmer(y ~ 1 + (1 | g), frame)))$vcov
    components[[1L]] / sum(components)
  }, numeric(1))
  expect_reference(subset(ours, select = c(variable, icc)),
                   data.frame(variable = .reliability_vars, icc = unname(reml)),
                   reference = "lme4", covers = "descriptives()",
                   quantity = "ICC(1) from REML variance components, 40 groups of 6", tolerance = 1e-6,
                   measure = "absolute", key = "variable", note = "lme4::lmer(y ~ 1 + (1 | g)).")
})

test_that("Mplus prints a maximum-likelihood intraclass correlation close to the ANOVA one", {
  data <- balanced_two_level_data()
  ours <- subset(descriptives(data, vars = .reliability_vars, id = "g"), select = c(variable, icc))
  # Mplus 9.1.1 Demo, TYPE = TWOLEVEL BASIC, one variable per run, on this
  # data written to 15 digits (40 clusters, average cluster size 6.000).
  expect_known_difference(
    ours, data.frame(variable = .reliability_vars, icc = c(0.217, 0.565, 0.010)),
    reference = "Mplus", covers = "descriptives()",
    quantity = "intraclass correlation, 40 groups of 6", tolerance = 0.0005, measure = "absolute",
    key = "variable",
    reason = "Mplus prints, to three decimals, the intraclass correlation of its maximum-likelihood sample statistics, not the ANOVA estimator: the differences here are 0.0061, 0.0065 and 0.0038, where half the printed place is 0.0005.")
})

# as.data.frame() of a descriptives() table: the plain data frame a reader
# computes on, every numeric column of it against the base R table above
# (unequal groups, missing values) and, for the reliability columns of the
# balanced data, against multilevel's mean-square ratios.
test_that("as.data.frame() of the descriptives holds base R's numbers, column by column", {
  data <- two_level_data()
  vars <- c("y1", "y2", "z")
  plain <- as.data.frame(descriptives(data, vars = vars, id = "g"))
  expect_identical(class(plain), "data.frame")
  expected <- reference_descriptives(data, vars, "g")
  numeric_columns <- setdiff(names(expected), "variable")
  expect_true(all(numeric_columns %in% names(plain)))
  # Sums, square roots and one ratio of mean squares: rounding only.
  invisible(lapply(numeric_columns, \(column) {
    expect_reference(as.numeric(plain[[column]][match(vars, plain$variable)]),
                     as.numeric(expected[[column]]), reference = "stats",
                     covers = c("descriptives()", "as.data.frame.latents_descriptives()"),
                     quantity = sprintf("column `%s` of the plain descriptives table, unequal groups",
                                        column),
                     tolerance = 1e-10, measure = "relative", key = vars)
  }))
  skip_if_not_installed("multilevel")
  balanced <- balanced_two_level_data()
  reliability <- as.data.frame(descriptives(balanced, vars = .reliability_vars, id = "g"))
  fits <- lapply(.reliability_vars, \(variable) stats::aov(balanced[[variable]] ~ factor(balanced$g)))
  expect_reference(c(reliability$icc, reliability$icc2),
                   c(vapply(fits, multilevel::ICC1, numeric(1)), vapply(fits, multilevel::ICC2, numeric(1))),
                   reference = "multilevel", covers = c("descriptives()", "as.data.frame.latents_descriptives()"),
                   quantity = "ICC(1) and ICC(2) columns of the plain table, 40 groups of 6",
                   tolerance = 1e-10, measure = "absolute",
                   key = c(paste("icc", .reliability_vars), paste("icc2", .reliability_vars)),
                   note = "multilevel::ICC1() and ICC2() of stats::aov(); equal group sizes, so n0 is the group size.")
})
