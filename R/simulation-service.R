# The simulation service: seed scoping, categorical draws, the cluster
# bootstrap and the bootstrap likelihood-ratio replicate loop.
#
# Every verb that draws random numbers takes a `seed`, sets it, and gives the
# caller's .Random.seed back on exit (subject to the Box-Muller cache limit
# below); every engine that simulates draws
# classes and categories by inverse CDF; the bootstrap verbs resample groups
# and refit, or simulate and refit. Each engine had its own copy of these.
# They live here once, with the arithmetic and the order of the draws exactly
# as the engines had them, so a seeded result is the same number it was.
#
# What stays with the engines is what genuinely differs: how each model
# draws its indicators (`rnorm(n, mu, sd)` and `mu + sd * rnorm(n)` differ in
# the last bit, and `sample.int(prob = )` and the inverse CDF below give
# different categories from the same stream), the order in which classes and
# occasions are visited, and each verb's policy for a failed replicate.

#' Set a seed for the calling function and restore the random state on its
#' exit
#'
#' For the default normal generator, seeded verbs leave the caller's random
#' stream unchanged: a user who
#' sets a seed, fits a model with its own `seed`, and then draws again should
#' get the draw they would have got without the fit. The previous
#' `.Random.seed` is restored when the *calling* function exits, normally or
#' by an error; when there was none, the one `set.seed()` created is removed,
#' so a fresh session stays fresh. Registering the restore on the caller's
#' frame (rather than wrapping its body) lets a call site be one line placed
#' exactly where its own block used to set the seed.
#'
#' Base R does not expose the cached normal variate of the Box-Muller
#' generator in `.Random.seed`. Its uniform seed is restored here, but an
#' outstanding cached normal cannot be preserved across `set.seed()`. The
#' caller's RNG kinds are never changed to work around that limitation.
#'
#' The seed is not validated here: each verb validates it with
#' `.multilpa_check_seed()` where it always has, so the refusal comes at the
#' same point as before.
#'
#' @param seed `NULL` (nothing is done) or a seed for [set.seed()].
#' @param frame The function frame whose exit restores the state.
#' @param after Passed to [on.exit()]: whether the restore runs after (the
#'   default) or before the caller's other exit handlers.
#' @return `NULL`, invisibly.
#' @noRd
.latents_local_seed <- function(seed, frame = parent.frame(), after = TRUE) {
  if (is.null(seed)) return(invisible(NULL))
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  restore <- function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  # `on.exit()` registers on the frame it is evaluated in, so it is called in
  # the caller's frame with a call to `restore` as its expression.
  do.call(base::on.exit, list(as.call(list(restore)), add = TRUE, after = after),
          envir = frame)
  set.seed(seed)
  invisible(NULL)
}

#' Draw one category per row from a matrix of row-wise probabilities
#'
#' Inverse-CDF sampling in one pass, one uniform per row: the category is the
#' first whose cumulative probability reaches the uniform. The last cumulative
#' probability is set to exactly one, so that a rounding shortfall (a row
#' summing to slightly less than one, as exponentiated log probabilities do)
#' cannot leave a uniform above every cumulative total; it falls in the last
#' category, not past it, and not back to the first.
#'
#' A one-column matrix still consumes one uniform per row, so a model with a
#' single class draws the same stream as one with several.
#'
#' @param probabilities Matrix whose rows each sum to one.
#' @return An integer vector, one column index per row.
#' @noRd
.latents_draw_rows <- function(probabilities) {
  stopifnot("`probabilities` must be a matrix" = is.matrix(probabilities),
            "`probabilities` must have at least one column" = ncol(probabilities) >= 1L)
  cumulative <- t(apply(probabilities, 1L, cumsum))
  if (ncol(probabilities) == 1L) cumulative <- matrix(1, nrow(probabilities), 1L)
  cumulative[, ncol(cumulative)] <- 1
  max.col(cumulative >= stats::runif(nrow(probabilities)), ties.method = "first")
}

#' One resample of the groups, as a data frame
#'
#' A group drawn twice has to become two groups, or the refit would pool the two
#' copies into one unit and the resample would carry fewer groups than it drew.
#'
#' @param data The fitting data.
#' @param rows_by_group Row indices of each group, in group order.
#' @param id The group column's name.
#' @param drawn Which groups were drawn, with replacement.
#' @return A data frame with one relabelled group per draw.
#' @noRd
.multilpa_resample_groups <- function(data, rows_by_group, id, drawn) {
  stopifnot(is.data.frame(data), is.list(rows_by_group), is.character(id),
            length(id) == 1L)
  taken <- rows_by_group[drawn]
  resampled <- data[unlist(taken, use.names = FALSE), , drop = FALSE]
  # Factor row subsetting removes the provenance needed to distinguish a
  # joined item's partial observations from ordinary category labels.
  invisible(lapply(names(data), function(name) {
    pair <- attr(data[[name]], "latents_pair", exact = TRUE)
    if (length(pair) == 2L) attr(resampled[[name]], "latents_pair") <<- pair
  }))
  resampled[[id]] <- rep(seq_along(drawn), lengths(taken))
  row.names(resampled) <- NULL
  resampled
}

#' Cluster bootstrap replicates of a fit's estimates
#'
#' Each replicate draws the groups with replacement, refits, and reads the
#' estimates in the original fit's labels. With `fit` the refit is started
#' from that fit's estimates where its engine takes such a start
#' (`.latents_bootstrap_refit()`), as Latent GOLD and mclust start their
#' bootstrap replicates: a refit from fresh starts can end at another
#' maximum or with other labels, which widens the spread of the replicates.
#' A refit that fails, does not
#' converge or cannot be matched is a row of `NA` with its reason. Every
#' replicate's groups are drawn before the first refit, so replicate `i`
#' resamples the same groups whatever the refits consume from the stream: a
#' refit that draws starting values, or one that stops early, cannot shift the
#' resamples after it (review 2026-10-26 round 2, INF2-6).
#'
#' @param data The fitting data.
#' @param group_index The group of each row (integers `1..n_groups`).
#' @param n_groups Number of groups.
#' @param id The group column's name.
#' @param iter How many resamples to draw.
#' @param refit A function of the resampled data returning a fit; it may raise
#'   (the message is recorded) and handles its own warnings.
#' @param extract A function of a converged refit and, where it takes a
#'   second argument, of the row of `data` each row of its resample is,
#'   returning its estimates in the reference
#'   labels, or a string saying why it could not. The estimates may carry
#'   the attribute `agreement`: the mean overlap of the refit's posterior
#'   class probabilities with the original fit's, over the resampled units.
#' @param reference_names The estimates' names, which also fix their number.
#' @param fit The original fit, offered to each refit as its starting point;
#'   `NULL` refits from the starts `refit` makes.
#' @return A list with `estimates` (`iter` rows, `NA` for a failed resample),
#'   `messages` (why each failed, `NA` otherwise), `start` (`"estimates"` for
#'   a replicate started from the fit's estimates, `"starts"` for one fitted
#'   from its own starts, `NA` for a failed one) and `agreement` (`NA` where
#'   the estimates report none).
#' @noRd
.latents_cluster_bootstrap <- function(data, group_index, n_groups, id, iter,
                                       refit, extract, reference_names, fit = NULL) {
  rows_by_group <- split(seq_len(nrow(data)), group_index)
  draws <- lapply(seq_len(iter), function(i) sample.int(n_groups, n_groups, replace = TRUE))
  replicates <- lapply(seq_len(iter), function(i) {
    resampled <- .multilpa_resample_groups(data, rows_by_group, id, draws[[i]])
    failure <- function(message) {
      list(estimate = rep(NA_real_, length(reference_names)), message = message,
           start = NA_character_, agreement = NA_real_)
    }
    started <- tryCatch(.latents_bootstrap_refit(fit, function() refit(resampled)),
                        error = function(error) conditionMessage(error))
    if (is.character(started)) return(failure(started))
    replicate <- started$fit
    if (!isTRUE(replicate$converged)) return(failure("the replicate did not converge"))
    rows <- unlist(rows_by_group[draws[[i]]], use.names = FALSE)
    # An `extract` of the refit alone reports no agreement.
    estimate <- tryCatch(
      if (length(formals(extract)) >= 2L) extract(replicate, rows) else extract(replicate),
      error = function(error) conditionMessage(error))
    if (is.character(estimate)) return(failure(estimate))
    if (!is.numeric(estimate) || length(estimate) != length(reference_names) ||
        any(!is.finite(estimate))) {
      return(failure("the replicate's estimates are nonfinite or have a different shape"))
    }
    agreement <- attr(estimate, "agreement", exact = TRUE)
    list(estimate = as.numeric(estimate), message = NA_character_,
         start = if (started$warm) "estimates" else "starts",
         agreement = if (is.numeric(agreement) && length(agreement) == 1L) agreement else
           NA_real_)
  })
  estimates <- do.call(rbind, lapply(replicates, `[[`, "estimate"))
  colnames(estimates) <- reference_names
  list(estimates = estimates,
       messages = vapply(replicates, `[[`, character(1), "message"),
       start = vapply(replicates, `[[`, character(1), "start"),
       agreement = vapply(replicates, `[[`, numeric(1), "agreement"))
}

#' Refit a model to a bootstrap sample, offering a fit as its starting point
#'
#' The engines take the offer where they build their starts
#' (`.latents_replicate_warm()`, R/replicate-weights.R): the refit then has
#' one start, the fit's estimates, continued to convergence. Where the
#' engine takes no start from estimates (a model with fixed blocks, a noise
#' component, a staged fit, a fit of another class) the refit has its own
#' starts, and so has one whose start from the estimates failed or stopped
#' short of convergence.
#' @param fit The fit whose estimates start the refit, or `NULL` for none.
#' @param refit A function of no arguments returning the refit.
#' @return A list: `fit`, the refit, and `warm`, whether it was started from
#'   the fit's estimates.
#' @noRd
.latents_bootstrap_refit <- function(fit, refit) {
  if (is.null(fit)) return(list(fit = refit(), warm = FALSE))
  state <- .latents_replicate_state
  state$fit <- fit
  state$taken <- FALSE
  on.exit({
    state$fit <- NULL
    state$taken <- FALSE
  }, add = TRUE)
  replicate <- tryCatch(refit(), error = identity)
  warm <- isTRUE(state$taken)
  state$fit <- NULL
  state$taken <- FALSE
  failed <- inherits(replicate, "condition")
  if (warm && (failed || !isTRUE(replicate$converged))) {
    return(list(fit = refit(), warm = FALSE))
  }
  if (failed) stop(replicate)
  list(fit = replicate, warm = warm)
}

#' The bootstrap replicates that ended far from the fit
#'
#' A replicate is far when its posterior class probabilities of the
#' resampled units overlap the fit's by less than 0.7 on average. The bound
#' is lower than that of replicate weights (0.85, `.latents_replicate_far()`):
#' a bootstrap sample moves the estimates of overlapping classes more than a
#' set of replicate weights does. In twelve samples of 200 from three
#' overlapping bivariate normal profiles with unequal variances, the six
#' whose replicates from the fit's estimates all had overlaps of 0.73 or
#' more had a largest bootstrap standard error of 1.1 to 2.2 times its Wald
#' one; replicates from fresh starts had overlaps as low as 0.21 and
#' standard errors up to 13 times the Wald ones (mini-ci run
#' 20261223-105054-latents-p5-boot).
#' @param agreement Each replicate's mean overlap with the fit's posteriors,
#'   `NA` where the model's estimates do not report it.
#' @return A logical vector, one per replicate.
#' @noRd
.latents_bootstrap_far <- function(agreement) !is.na(agreement) & agreement < 0.7

#' The overlap of a bootstrap refit's posteriors with the original fit's
#' @param ours The original fit's posterior class probabilities, one row per
#'   row of the fitting data.
#' @param theirs The refit's, one row per row of its resample, the classes
#'   matched to the original's.
#' @param rows The row of the fitting data each row of the resample is.
#' @param n The number of rows of the fitting data.
#' @return The mean overlap (`.latents_posterior_overlap()`), or `NA` where
#'   the posteriors are absent or are not one row per row of the data.
#' @noRd
.latents_bootstrap_overlap <- function(ours, theirs, rows, n) {
  if (is.null(ours) || is.null(theirs) || nrow(ours) != n ||
      nrow(theirs) != length(rows) || ncol(ours) != ncol(theirs)) return(NA_real_)
  .latents_posterior_overlap(ours[rows, , drop = FALSE], theirs)
}

#' The replicate loop of a bootstrap likelihood-ratio test
#'
#' Each replicate simulates from the null and refits both models inside one
#' call of `replicate`, so the draws interleave with the refits as they always
#' have. A replicate that raises is recorded with its message; the warnings it
#' raised are recorded too, and either muffled (the transition and additive
#' verbs, whose refits warn routinely) or passed on to the caller (the profile
#' verb, which has always shown them).
#'
#' @param iter Number of replicates.
#' @param replicate A function of the replicate number returning a list with
#'   `statistic`, `valid`, `boundary`, `logits_settled`, `null_replications`
#'   and `alternative_replications`.
#' @param muffle_warnings Whether a replicate's warnings stop at the record.
#' @return A data frame, one row per replicate.
#' @noRd
.latents_blrt_replicates <- function(iter, replicate, muffle_warnings) {
  do.call(rbind, lapply(seq_len(iter), function(i) {
    warning_text <- character()
    tryCatch(withCallingHandlers({
      outcome <- replicate(i)
      valid <- outcome$valid
      data.frame(replicate = i,
                 statistic = if (valid) max(0, outcome$statistic) else NA_real_,
                 valid = valid, boundary = outcome$boundary,
                 logits_settled = outcome$logits_settled,
                 null_replications = outcome$null_replications,
                 alternative_replications = outcome$alternative_replications,
                 warnings = if (length(warning_text) == 0L) NA_character_ else
                   paste(unique(warning_text), collapse = "; "),
                 error = if (valid) NA_character_ else
                   "Nonconvergence or reversed likelihood")
    }, warning = function(warning) {
      warning_text <<- c(warning_text, conditionMessage(warning))
      if (muffle_warnings) invokeRestart("muffleWarning")
    }), error = function(error) {
      data.frame(replicate = i, statistic = NA_real_, valid = FALSE, boundary = NA,
                 logits_settled = NA, null_replications = NA_integer_,
                 alternative_replications = NA_integer_,
                 warnings = paste(unique(warning_text), collapse = "; "),
                 error = conditionMessage(error))
    })
  }))
}

#' The bootstrap likelihood-ratio p-value from its replicates
#'
#' The p-value counts the observed statistic among the valid replicates,
#' `(1 + #{T* >= T}) / (V + 1)` with `V` valid replicates. A replicate is
#' invalid when a refit fails, does not converge or reverses the likelihood.
#' Under the null hypothesis the alternative's extra class is spurious, and a
#' spurious class is expected to drift to a boundary, a separated or empty
#' solution, or a slowly converging one: an invalid replicate is a property of
#' the null distribution rather than a failure of the test. The invalid
#' replicates are counted (`n_invalid`) and warned about, and the p-value is
#' withheld only when fewer than half of the replicates are valid, where
#' conditioning the reference distribution on a valid refit could move it
#' materially (review 2026-10-26, round 2).
#'
#' @param replicates The replicate table.
#' @param observed The observed statistic.
#' @param iter Number of replicates.
#' @return A list with `p_value`, `monte_carlo_se`, `n_valid` and
#'   `n_invalid`; warns (`latents_failed_replicates`, naming the count) when
#'   any replicate is invalid.
#' @noRd
.latents_blrt_p_value <- function(replicates, observed, iter) {
  valid <- replicates$valid %in% TRUE
  n_valid <- sum(valid)
  n_invalid <- as.integer(iter) - n_valid
  enough <- n_valid > 0L && 2L * n_valid >= iter
  p_value <- if (enough) {
    (1 + sum(replicates$statistic[valid] >= observed)) / (n_valid + 1)
  } else NA_real_
  if (n_invalid > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d of %d bootstrap replicates were invalid (a refit failed, did not",
      "converge or reversed the likelihood)%s summary() reports every",
      "replicate."), n_invalid, as.integer(iter),
      if (enough) sprintf("; the p-value uses the %d valid replicates.", n_valid) else
        "; fewer than half are valid, so p_value is NA."),
      class = "latents_failed_replicates"))
  }
  list(p_value = p_value,
       monte_carlo_se = if (enough) sqrt(p_value * (1 - p_value) / (n_valid + 1)) else
         NA_real_,
       n_valid = n_valid, n_invalid = n_invalid)
}
