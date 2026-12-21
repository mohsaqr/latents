# Comparison of a posterior of `estimator = "bayes"` with a reference posterior,
# shared by test-bayes-lta-occasion.R and test-bayes-two-level.R.
#
# Both sides are seeded Monte Carlo, so nothing is compared at a fixed
# numerical tolerance. Each posterior mean, median and 95% limit is divided by
# the Monte Carlo standard error of the difference of the two samplers (each
# sampler's error by batch means over 40 batches of successive draws) and
# compared at four standard errors; each posterior standard deviation is
# compared relatively at four times sqrt(1 / (2 m)), the relative standard
# error of a standard deviation from m effective draws, summed over the two
# samplers at their smallest effective sizes.

bayes_statistics <- list(mean = mean, median = stats::median,
                         lower = \(x) stats::quantile(x, 0.025, names = FALSE),
                         upper = \(x) stats::quantile(x, 0.975, names = FALSE))

# The columns of a posterior table that say which quantity a row is; a table
# without one of them (no group classes, one transition matrix) has it as NA.
bayes_identifiers <- c("parameter", "group_class", "class", "to", "occasion", "indicator", "category")
bayes_complete <- function(table) {
  absent <- setdiff(bayes_identifiers, names(table))
  table[absent] <- lapply(absent, \(name) if (name %in% c("indicator", "category")) NA_character_ else NA_integer_)
  table$category <- as.character(table$category)
  table
}
# The initial logit coefficients of a fit are those of a profile against the
# last one; named here in `to`, so that a reference holding the coefficients
# of every ordered pair of profiles is matched whatever the order of the
# fit's profiles.
bayes_against_last <- function(table) {
  initial <- table$parameter == "initial_coefficient"
  if (any(initial)) table$to[initial] <- max(table$class, na.rm = TRUE)
  table
}
# The reference's rows the fit has: of the initial coefficients, those against
# the fit's last profile.
bayes_own_reference <- function(ours, theirs) {
  last <- max(ours$class, na.rm = TRUE)
  theirs[!(theirs$parameter == "initial_coefficient" & theirs$to != last), ]
}
# The posterior table of a fit with the Monte Carlo standard error of each
# statistic by batch means: the standard deviation of the statistic over 40
# batches of successive draws, over sqrt(40).
bayes_with_errors <- function(fit) {
  table <- as.data.frame(fit)
  draws <- as.data.frame(fit, what = "draws")
  values <- as.matrix(draws[setdiff(names(draws), c("chain", "iteration", "log_posterior"))])
  stopifnot("one column of draws per parameter" = ncol(values) == nrow(table),
            "the draws divide into 40 batches" = nrow(values) %% 40L == 0L)
  batch <- rep(seq_len(40L), each = nrow(values) %/% 40L)
  errors <- vapply(bayes_statistics, \(statistic) {
    apply(values, 2L, \(column) stats::sd(tapply(column, batch, statistic)) / sqrt(40))
  }, numeric(ncol(values)))
  colnames(errors) <- paste0(colnames(errors), "_mcse")
  bayes_against_last(cbind(bayes_complete(table), errors))
}
# The name of a row, the same in the two programs.
bayes_key <- function(table) {
  part <- \(text, value) ifelse(is.na(value), "", sprintf(text, value))
  measured <- ifelse(is.na(table$indicator), table$parameter,
                     ifelse(is.na(table$category), sprintf("%s %s", table$parameter, table$indicator),
                            sprintf("%s %s = %s", table$parameter, table$indicator, table$category)))
  trimws(paste0(part("group class %d, ", table$group_class), part("class %d", table$class),
                part(" to %d", table$to), part(" into occasion %d", table$occasion),
                ifelse(is.na(table$class), "", ", "), measured))
}
# The reference's table with its classes and group classes numbered as the
# fit's: the classes by the pairing with the smallest squared distance between
# the posterior means of the measurement, then the group classes by the
# pairing nearest in the class sizes.
bayes_renumbered <- function(ours, theirs) {
  measured <- \(table) table[table$parameter %in% c("response_probability", "mean"), ]
  cell <- \(table) paste(table$parameter, table$indicator, table$category)
  classes <- sort(unique(ours$class[!is.na(ours$class)]))
  # The cells both tables have: a table of generating values may name one
  # category of a binary item only.
  cells <- intersect(unique(cell(measured(ours))), cell(measured(theirs)))
  stopifnot("the two tables share cells of the measurement" = length(cells) > 0L)
  wide <- \(table) vapply(classes, \(class) {
    rows <- measured(table)
    rows <- rows[rows$class == class, ]
    rows$mean[match(cells, cell(rows))]
  }, numeric(length(cells)))
  # Probabilities as they are; a mean in the within-class standard deviations
  # of its indicator (the fit's variances), so that no indicator's unit
  # decides the match. (Not the spread of a cell over the classes: a cell the
  # classes share would then be divided by nearly nothing and decide alone.)
  rows <- measured(ours)
  rows <- rows[match(cells, cell(rows)), ]
  scale <- vapply(seq_len(nrow(rows)), \(row) {
    if (rows$parameter[[row]] != "mean") return(1)
    sqrt(mean(ours$mean[ours$parameter == "variance" & ours$indicator == rows$indicator[[row]]]))
  }, numeric(1))
  stopifnot("every mean has the variance of its indicator" = all(is.finite(scale) & scale > 0))
  order <- latents:::.multilpa_match_order(t(wide(ours) / scale), t(wide(theirs) / scale))
  theirs$class <- match(theirs$class, order)
  theirs$to <- match(theirs$to, order)
  if (all(is.na(ours$group_class))) return(theirs)
  group_classes <- sort(unique(ours$group_class[!is.na(ours$group_class)]))
  sizes <- \(table) {
    rows <- table[table$parameter == "class_size", ]
    matrix(rows$mean[match(paste(rep(group_classes, times = length(classes)),
                                 rep(classes, each = length(group_classes))),
                           paste(rows$group_class, rows$class))], length(group_classes))
  }
  group_order <- latents:::.multilpa_match_order(sizes(ours), sizes(theirs))
  theirs$group_class <- match(theirs$group_class, group_order)
  theirs
}
# The declared comparisons of one fit with one reference posterior.
# With the environment variable LATENTS_BAYES_REPORT set, the largest
# difference of a comparison and its tolerance are printed, for the record of
# a run; the expectations are the same.
bayes_report <- function(label, largest, tolerance) {
  if (nzchar(Sys.getenv("LATENTS_BAYES_REPORT"))) {
    cat(sprintf("BAYES-REPORT | %s | largest %.4f | tolerance %.4f\n", label, largest, tolerance))
  }
  invisible(NULL)
}
bayes_expect_posterior <- function(fit, theirs, reference, case, sampler, their_draws, covers,
                                   our_draws = "4 chains of 5000 kept draws") {
  ours <- bayes_with_errors(fit)
  theirs <- bayes_own_reference(ours, bayes_renumbered(ours, bayes_complete(theirs)))
  ours <- ours[match(bayes_key(theirs), bayes_key(ours)), ]
  expect_false(anyNA(ours$mean))
  expect_identical(nrow(ours), nrow(as.data.frame(fit)))
  names_of <- bayes_key(theirs)
  invisible(lapply(names(bayes_statistics), \(statistic) {
    error <- paste0(statistic, "_mcse")
    combined <- sqrt(ours[[error]]^2 + theirs[[error]]^2)
    bayes_report(sprintf("%s | %s | %s", sampler, case, statistic),
                 max(abs(ours[[statistic]] - theirs[[statistic]]) / combined), 4)
    expect_reference(
      stats::setNames(ours[[statistic]] / combined, names_of),
      stats::setNames(theirs[[statistic]] / combined, names_of),
      reference = reference, covers = covers, tolerance = 4, measure = "absolute",
      quantity = sprintf("posterior %s in Monte Carlo standard errors, dataset %s",
                         c(mean = "means", median = "medians", lower = "2.5% limits",
                           upper = "97.5% limits")[[statistic]], case),
      note = sprintf(paste(
        "Seeded Monte Carlo: both values are divided by the Monte Carlo standard error of their",
        "difference, each sampler's error by batch means over 40 batches of successive draws (ours: %s;",
        "%s: %s), so the tolerance is four standard errors. The largest standard error of a difference",
        "here is %.5f."), our_draws, sampler, their_draws, max(combined)))
  }))
  effective <- c(min(ours$ess), min((theirs$sd / theirs$mean_mcse)^2))
  relative_error <- sqrt(sum(1 / (2 * effective)))
  bayes_report(sprintf("%s | %s | sd (relative)", sampler, case),
               max(abs(ours$sd - theirs$sd) / abs(theirs$sd)), 4 * relative_error)
  expect_reference(
    stats::setNames(ours$sd, names_of), stats::setNames(theirs$sd, names_of),
    reference = reference, covers = covers, tolerance = 4 * relative_error, measure = "relative",
    quantity = sprintf("posterior standard deviations, dataset %s", case),
    note = sprintf(paste(
      "Four relative Monte Carlo standard errors of a standard deviation, sqrt(1 / (2 m)) for each",
      "sampler at its smallest effective size (ours %.0f, %s %.0f): 4 * %.4f."),
      effective[[1L]], sampler, effective[[2L]], relative_error))
}
# The summary of a matrix of draws of a sampler written in a test, as a
# reference posterior: `layout` names the columns.
bayes_reference_table <- function(layout, draws) {
  stopifnot("one column of draws per row of the layout" = ncol(draws) == nrow(layout),
            "the draws divide into 40 batches" = nrow(draws) %% 40L == 0L)
  batch <- rep(seq_len(40L), each = nrow(draws) %/% 40L)
  error_of <- \(statistic) apply(draws, 2L, \(column) stats::sd(tapply(column, batch, statistic)) / sqrt(40))
  cbind(bayes_complete(layout),
        as.data.frame(lapply(bayes_statistics, \(statistic) apply(draws, 2L, statistic))),
        stats::setNames(as.data.frame(lapply(bayes_statistics, error_of)), paste0(names(bayes_statistics), "_mcse")),
        sd = apply(draws, 2L, stats::sd))
}
# The declared comparison of the posterior means of one fit with the values
# that generated its data, in posterior standard deviations.
bayes_expect_recovery <- function(fit, truth, reference, covers, quantity, design) {
  ours <- bayes_against_last(bayes_complete(as.data.frame(fit)))
  truth <- bayes_own_reference(ours, bayes_renumbered(ours, bayes_complete(truth)))
  ours <- ours[match(bayes_key(truth), bayes_key(ours)), ]
  expect_false(anyNA(ours$mean))
  bayes_report(sprintf("recovery | %s | %s", design, quantity), max(abs(ours$mean - truth$mean) / ours$sd), 4)
  expect_reference(
    stats::setNames(ours$mean / ours$sd, bayes_key(truth)), stats::setNames(truth$mean / ours$sd, bayes_key(truth)),
    reference = reference, covers = covers, tolerance = 4, measure = "absolute", quantity = quantity,
    note = sprintf(paste(
      "Both values are divided by the posterior standard deviation, the standard error of the design",
      "(%s; between %.4f and %.4f here), so the tolerance is four standard errors."),
      design, min(ours$sd), max(ours$sd)))
}
# A Dirichlet draw for every row of a matrix of parameters, for the samplers
# written in the tests.
bayes_dirichlet_rows <- function(shape) {
  draws <- matrix(stats::rgamma(length(shape), shape), nrow(shape))
  draws / rowSums(draws)
}
