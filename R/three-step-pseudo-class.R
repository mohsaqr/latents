# Pseudo-class draws for the step-three analysis (`three_step(method =
# "pseudo_class")`).
#
# Wang, Brown and Bandeen-Roche (2005): class membership is unobserved, so it
# is treated as missing data and multiply imputed from each unit's posterior
# class probabilities. Every draw gives a completed data set in which the
# class is known; the auxiliary model is fitted to it as if the classes had
# been observed (the uncorrected analysis `method = "modal"` runs on the
# modal classes), and the draws are pooled with Rubin's rules, by the code
# that pools imputed data sets (`.multilpa_rubin()`, R/pool-imputations.R).
# The approach does not correct for classification error: its estimates are
# attenuated like those of proportional assignment (Bolck, Croon and
# Hagenaars 2004), which is why BCH is the default.

#' Check the arguments of a pseudo-class analysis
#'
#' @param pseudo Whether `method = "pseudo_class"` was asked for.
#' @param draws,step_one,event As given to [three_step()], the choices
#'   matched.
#' @param draws_missing Whether `draws` was left at its default.
#' @param known,trajectory Whether the fit has known classes, or is a
#'   trajectory fit.
#' @return `NULL`, invisibly; `latents_bad_argument` for `draws` with another
#'   method or a `draws` that is not a whole number of at least 2, and
#'   `latents_unsupported_three_step` for an analysis the draws do not cover.
#' @noRd
.step3_pseudo_check <- function(pseudo, draws, draws_missing, step_one, known, event,
                                trajectory) {
  bad <- function(message, class = "latents_bad_argument") {
    stop(errorCondition(message, class = class, call = NULL))
  }
  if (!pseudo) {
    if (!draws_missing) {
      bad(paste("`draws` is the number of pseudo-class draws; the other methods",
                "draw nothing. Use `method = \"pseudo_class\"`."))
    }
    return(invisible(NULL))
  }
  if (!(is.numeric(draws) && length(draws) == 1L && is.finite(draws) &&
        draws >= 2 && draws == round(draws))) {
    bad(paste("`draws` must be a single whole number of at least 2: Rubin's rules",
              "need the variance between the draws."))
  }
  unsupported <- c(
    "`step_one = \"estimated\"`"[identical(step_one, "estimated")],
    "a fit with known classes"[known],
    "a time to an event (`event`)"[!is.null(event)],
    "a trajectory fit"[trajectory])
  if (length(unsupported) > 0L) {
    bad(sprintf("`method = \"pseudo_class\"` is not available for %s.",
                paste(unsupported, collapse = ", ")),
        "latents_unsupported_three_step")
  }
  invisible(NULL)
}

#' Check the arguments of a pseudo-class membership regression
#'
#' @param draws,by_group_class,dif,initial_covariates,transition_covariates As
#'   given to [r3step()].
#' @param x The fit.
#' @return `NULL`, invisibly; `latents_bad_argument` for a `draws` that is
#'   not a whole number of at least 2, `latents_unsupported_three_step` for
#'   a regression the draws do not cover.
#' @noRd
.r3step_pseudo_check <- function(draws, x, by_group_class, dif, initial_covariates,
                                 transition_covariates) {
  if (is.null(draws)) return(invisible(NULL))
  if (!(is.numeric(draws) && length(draws) == 1L && is.finite(draws) &&
        draws >= 2 && draws == round(draws))) {
    stop(errorCondition(paste(
      "`draws` must be NULL or a single whole number of at least 2: Rubin's",
      "rules need the variance between the draws."),
      class = "latents_bad_argument", call = NULL))
  }
  unsupported <- c(
    "`by_group_class = TRUE`"[isTRUE(by_group_class)],
    "`dif`"[length(dif) > 0L],
    "`initial_covariates` or `transition_covariates`"[
      length(initial_covariates) > 0L || length(transition_covariates) > 0L],
    "a fit with known classes"[inherits(x, "multilpa_known_class")],
    "a trajectory fit"[.trajectory_is_fit(x)])
  if (length(unsupported) > 0L) {
    stop(errorCondition(sprintf(
      "Pseudo-class draws (`draws`) are not available for %s.",
      paste(unsupported, collapse = ", ")),
      class = "latents_unsupported_three_step", call = NULL))
  }
  invisible(NULL)
}

#' Run the uncorrected step-three analysis on pseudo-class draws and pool it
#'
#' @param pieces The analysed units, with their posteriors.
#' @param draws The number of draws.
#' @param ci_level,adjust As in [three_step()], matched.
#' @param analyse A function of `pieces` returning the step-three table of
#'   the modal method.
#' @param overall Whether `analyse` returns the pairwise differences of a
#'   numeric outcome's class means, to be pooled into one test that they are
#'   all zero (`.step3_pseudo_overall()`).
#' @return The pooled table (`.step3_pseudo_pool()`), or the pooled test.
#' @noRd
.step3_pseudo_class <- function(pieces, draws, ci_level, adjust, analyse,
                                overall = FALSE) {
  classes <- seq_len(pieces$n_classes)
  tables <- lapply(seq_len(draws), function(draw) {
    drawn <- pieces
    # One uniform per unit, through the inverse of its cumulative posterior.
    drawn$modal <- .latents_draw_rows(pieces$posteriors)
    drawn$posteriors <- outer(drawn$modal, classes, "==") + 0
    # Rubin's rules need every draw, so a failed one is not dropped.
    tryCatch(analyse(drawn), error = function(error) {
      stop(errorCondition(sprintf(
        "Pseudo-class draw %d of %d could not be analysed (%s): %s", draw, draws,
        class(error)[1L], conditionMessage(error)),
        class = c("latents_pseudo_class_failed", "latents_pooling_failed"),
        call = NULL))
    })
  })
  if (overall) return(.step3_pseudo_overall(tables, pieces$n_classes))
  .step3_pseudo_pool(tables, ci_level, adjust)
}

#' Pool the step-three tables of the pseudo-class draws with Rubin's rules
#'
#' The tables have the same rows in the same order: the draws change which
#' units a class holds, not which classes, terms or categories there are.
#' Estimates and standard errors are pooled by `.multilpa_rubin()`; the
#' intervals and tests use Rubin's degrees of freedom. Any other numeric
#' column that moves with the draws (the effective sample size) is averaged.
#' @param tables The draws' tables.
#' @param ci_level The interval level.
#' @param adjust A [stats::p.adjust()] method, applied to the rows the single
#'   tables adjust.
#' @return The first table with the pooled values, `method`
#'   `"pseudo_class"`, and the columns `df`, `within`, `between` and `fmi`.
#' @noRd
.step3_pseudo_pool <- function(tables, ci_level, adjust) {
  first <- tables[[1L]]
  rows <- nrow(first)
  same <- vapply(tables, function(table) {
    identical(names(table), names(first)) && nrow(table) == rows
  }, logical(1))
  if (!all(same)) {
    stop(errorCondition(
      "The pseudo-class draws do not report the same rows, so they cannot be pooled.",
      class = c("latents_pseudo_class_failed", "latents_pooling_failed"), call = NULL))
  }
  tested <- "statistic" %in% names(first)
  pooled <- .multilpa_rubin(lapply(tables, function(table) {
    data.frame(level = "", outcome = "", term = "", parameter = seq_len(rows),
               estimate = table$estimate, standard_error = table$standard_error,
               statistic = if (tested) {
                 # A row is tested when any draw tests it.
                 ifelse(is.na(first$statistic), NA_real_, 1)
               } else NA_real_,
               stringsAsFactors = FALSE)
  }), ci_level, "none")
  result <- first
  moved <- setdiff(names(first)[vapply(first, is.double, logical(1))],
                   c("estimate", "standard_error", "statistic", "p_value", "p_adjusted",
                     "conf_low", "conf_high"))
  result[moved] <- lapply(moved, function(name) {
    rowMeans(matrix(vapply(tables, `[[`, numeric(rows), name), nrow = rows))
  })
  result$method <- "pseudo_class"
  shared <- c("estimate", "standard_error", "conf_low", "conf_high")
  result[shared] <- pooled[shared]
  # An interval no draw reports (a difference involving a category a class
  # lacks) stays unreported.
  hidden <- Reduce(`&`, lapply(tables, function(table) is.na(table$conf_low)))
  result$conf_low[hidden] <- NA_real_
  result$conf_high[hidden] <- NA_real_
  if (tested) {
    result$statistic <- pooled$statistic
    result$p_value <- pooled$p_value
  }
  if ("p_adjusted" %in% names(first)) {
    family <- !is.na(first$p_adjusted)
    result$p_adjusted <- NA_real_
    result$p_adjusted[family] <- stats::p.adjust(result$p_value[family], method = adjust)
  }
  result[c("df", "within", "between", "fmi")] <- pooled[c("df", "within", "between", "fmi")]
  if (!is.null(attr(first, "title"))) {
    attr(result, "title") <- sub("modal",
                                 sprintf("pseudo-class, %d draws", length(tables)),
                                 attr(first, "title"), fixed = TRUE)
  }
  attr(result, "draws") <- length(tables)
  result
}

#' Test that every class has the same mean, pooled over pseudo-class draws
#'
#' Mplus's former `AUXILIARY = (e)` (Asparouhov and Muthen 2007, "Wald test
#' of mean equality for potential latent class predictors in mixture
#' modeling"). With `d_l` the differences of the class means from the first
#' class's in draw `l` and `W_l` their covariance there, the statistic is
#'
#'   d' V^{-1} d,  d = mean_l d_l,  V = mean_l W_l + (1 + 1/L) cov_l(d_l),
#'
#' referred to a chi-square distribution with one degree of freedom per
#' class but the first. It does not depend on which differences span the
#' contrasts. `W_l` is rebuilt from the draw's table of pairwise differences:
#' the variances of `mu_a - mu_1`, `mu_b - mu_1` and `mu_b - mu_a` give the
#' covariance of the first two, whatever units the table's variance treats
#' as independent.
#' @param tables The draws' `contrast = "pairs"` tables of a numeric outcome.
#' @param n_classes The number of classes.
#' @return A one-row table: `level`, `method`, `statistic`, `df`, `p_value`;
#'   the statistic is `NA` when a draw's difference has no standard error.
#' @noRd
.step3_pseudo_overall <- function(tables, n_classes) {
  first <- tables[[1L]]
  others <- seq_len(n_classes)[-1L]
  row_of <- function(class, reference) {
    match(paste(class, reference), paste(first$class, first$reference_class))
  }
  against_first <- row_of(others, 1L)
  within_of <- function(table) {
    variance <- table$standard_error^2
    outer(others, others, Vectorize(function(a, b) {
      if (a == b) return(variance[row_of(a, 1L)])
      (variance[row_of(a, 1L)] + variance[row_of(b, 1L)] -
         variance[row_of(max(a, b), min(a, b))]) / 2
    }))
  }
  differences <- matrix(vapply(tables, function(table) table$estimate[against_first],
                               numeric(length(others))), nrow = length(others))
  pooled <- rowMeans(differences)
  within <- Reduce(`+`, lapply(tables, within_of)) / length(tables)
  between <- stats::cov(t(differences))
  total <- within + (1 + 1 / length(tables)) * between
  statistic <- if (anyNA(total)) NA_real_ else tryCatch(
    as.numeric(crossprod(pooled, solve(total, pooled))),
    error = function(condition) {
      warning(warningCondition(paste(
        "The pooled covariance of the class contrasts is singular, so the",
        "overall test has no statistic."),
        class = "latents_singular_information", call = NULL))
      NA_real_
    })
  df <- length(others)
  result <- data.frame(level = first$level[[1L]], method = "pseudo_class",
                       statistic = statistic, df = df,
                       p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
                       row.names = NULL, stringsAsFactors = FALSE)
  attr(result, "vcov_type") <- attr(first, "vcov_type")
  attr(result, "draws") <- length(tables)
  column <- .latents_column
  .latents_table(result, NULL,
                 sprintf("Distal outcome: equal across classes (pseudo-class, %d draws, Wald)",
                         length(tables)),
                 list(column("Wald", "statistic"), column("df", "df", "integer"),
                      column("p", "p_value", "p")))
}
