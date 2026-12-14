# monte_carlo() over several sample sizes: power and sample size for the
# number of classes.
#
# The study is run at each sample size under one seed. Every size uses the
# same replication streams (common random numbers; Law, 2015, section 11.2),
# so the result at a size does not depend on the other sizes or their order,
# and it is the result monte_carlo() gives for that size alone. The share of
# replications in which a criterion chooses the population's number of
# classes has a Wilson (1927) score interval: its Monte Carlo error.

#' The Wilson score interval of a binomial share
#'
#' @param successes Counts.
#' @param trials Numbers of trials; an interval is `NA` where there are none.
#' @param level Confidence level.
#' @return A data frame with `conf_low` and `conf_high`, one row per count.
#' @references
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. Journal of the American Statistical Association,
#' 22, 209-212.
#' @noRd
.mc_wilson <- function(successes, trials, level) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  some <- trials > 0
  denominator <- ifelse(some, trials, NA_real_)
  share <- successes / denominator
  scale <- 1 + z^2 / denominator
  centre <- (share + z^2 / (2 * denominator)) / scale
  half <- z * sqrt(share * (1 - share) / denominator + z^2 / (4 * denominator^2)) / scale
  # The bounds are 0 and 1 exactly at no and at all successes; rounding would
  # leave them a few ulp away.
  data.frame(
    conf_low = ifelse(some, ifelse(successes == 0, 0, pmax(0, centre - half)), NA_real_),
    conf_high = ifelse(some, ifelse(successes == trials, 1, pmin(1, centre + half)),
                       NA_real_))
}

#' A Monte Carlo study at each of several sample sizes
#'
#' @param n The sample sizes.
#' @param seed `NULL` or the study's seed.
#' @param level Confidence level of the Wilson intervals.
#' @param true_classes The population's number of classes.
#' @param n_classes The candidate numbers of classes.
#' @param criteria The criteria that choose.
#' @param population_label The population model, described.
#' @param run A function of a sample size and a seed: the study at that size.
#' @return An object of class `latents_monte_carlo_sizes`.
#' @noRd
.mc_sizes <- function(n, seed, level, true_classes, n_classes, criteria,
                      population_label, run) {
  .latents_require(
    "several sample sizes in `n` need `n_classes` with at least two numbers of classes" =
      length(n_classes) >= 2L,
    "`n_classes` must contain the population's number of classes when `n` has several sample sizes" =
      true_classes %in% n_classes)
  # One seed for every size: the caller's, or one drawn from the caller's
  # stream, as monte_carlo() draws it for one size.
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  sizes <- sort(as.integer(n))
  failures <- character()
  studies <- lapply(sizes, function(size) {
    withCallingHandlers(run(size, seed), latents_failed_replicates = function(warning) {
      failures <<- c(failures, sprintf("n = %d: %s", size, conditionMessage(warning)))
      invokeRestart("muffleWarning")
    })
  })
  names(studies) <- paste0("n", sizes)
  if (length(failures) > 0L) {
    warning(warningCondition(paste(failures, collapse = "\n"),
                             class = "latents_failed_replicates", call = NULL))
  }
  with_size <- function(table_of) {
    tables <- Map(function(size, study) {
      table <- table_of(study)
      cbind(data.frame(n = rep(size, nrow(table))), table)
    }, sizes, studies)
    result <- do.call(rbind, tables)
    row.names(result) <- NULL
    result
  }
  selection <- with_size(function(study) .mc_table(study, "selection"))
  selection <- cbind(selection, .mc_wilson(selection$chosen, selection$n_valid, level))
  selection$correct <- selection$n_classes == true_classes
  selection <- selection[c("n", "criterion", "model", "n_classes", "chosen", "proportion",
                           "conf_low", "conf_high", "n_valid", "n_invalid", "correct")]
  result <- list(
    power = .mc_sizes_power(selection, true_classes),
    selection = selection,
    candidates = with_size(function(study) .mc_table(study, "candidates")),
    models = with_size(function(study) as.data.frame(summary(study))),
    studies = studies,
    settings = list(n = sizes, reps = studies[[1L]]$settings$reps, level = level,
                    seed = seed, true_classes = true_classes,
                    n_classes = as.integer(n_classes), criteria = criteria,
                    population = population_label))
  class(result) <- "latents_monte_carlo_sizes"
  result
}

#' One row per sample size and criterion: the share choosing each number
#'
#' @param selection The long table: one row per sample size, criterion and
#'   candidate, with the Wilson interval of its share.
#' @param true_classes The population's number of classes.
#' @return A data frame.
#' @noRd
.mc_sizes_power <- function(selection, true_classes) {
  cell <- paste(selection$n, selection$criterion, sep = "\n")
  groups <- split(seq_len(nrow(selection)), factor(cell, levels = unique(cell)))
  rows <- lapply(groups, function(index) {
    rows <- selection[index, , drop = FALSE]
    rows <- rows[order(rows$n_classes), , drop = FALSE]
    shares <- as.data.frame(as.list(stats::setNames(
      rows$proportion, paste0("share_k", rows$n_classes))))
    truth <- rows[rows$correct, , drop = FALSE]
    share_of <- function(chosen) {
      if (truth$n_valid > 0L) sum(rows$chosen[chosen]) / truth$n_valid else NA_real_
    }
    cbind(
      data.frame(n = truth$n, criterion = truth$criterion, true_classes = true_classes,
                 stringsAsFactors = FALSE),
      shares,
      data.frame(under = share_of(rows$n_classes < true_classes),
                 over = share_of(rows$n_classes > true_classes),
                 correct = truth$proportion, conf_low = truth$conf_low,
                 conf_high = truth$conf_high, n_correct = truth$chosen,
                 n_valid = truth$n_valid, n_invalid = truth$n_invalid))
  })
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

#' The table of a sample-size study: one row per sample size and criterion
#' @param x A `latents_monte_carlo_sizes` result.
#' @param row.names,optional Ignored.
#' @param ... Not used.
#' @return A base data frame; its columns are documented in [monte_carlo()].
#' @noRd
#' @export
as.data.frame.latents_monte_carlo_sizes <- function(x, row.names = NULL,
                                                    optional = FALSE, ...) {
  .latents_warn_unused_arguments(
    list(...), "as.data.frame()", "It returns one row per sample size and criterion.")
  x$power
}

#' One row per sample size and candidate: its fit across the replications
#' @param object A `latents_monte_carlo_sizes` result.
#' @param ... Not used.
#' @return A base data frame: the rows of `summary()` of each size's study,
#'   with `n`.
#' @noRd
#' @export
summary.latents_monte_carlo_sizes <- function(object, ...) {
  .latents_warn_unused_arguments(
    list(...), "summary()", "It returns one row per sample size and candidate.")
  object$models
}

#' Print a sample-size study
#' @param x A `latents_monte_carlo_sizes` result.
#' @param digits Significant digits printed.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @noRd
#' @export
print.latents_monte_carlo_sizes <- function(x, digits = 3L, ...) {
  settings <- x$settings
  cat(sprintf("Sample-size study: %d replications at each of n = %s from %s\n",
              settings$reps, paste(settings$n, collapse = ", "), settings$population))
  cat(sprintf("Population: %d classes; candidates: %s\n", settings$true_classes,
              paste(sort(settings$n_classes), collapse = ", ")))
  cat(sprintf(paste0("Share of the valid replications in which each criterion chooses each ",
                     "number of classes;\n`correct` with its %g%% Wilson interval\n\n"),
              100 * settings$level))
  print(x$power, digits = digits, row.names = FALSE)
  cat("\nget_best() for one row per candidate; get_candidates() for every fit;",
      "summary() for\neach candidate's fit across the replications.\n")
  invisible(x)
}
