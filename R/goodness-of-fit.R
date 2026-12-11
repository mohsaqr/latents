# Overall goodness of fit of a model for categorical indicators: the response
# patterns' observed and model-implied frequencies, the likelihood-ratio (L2),
# Pearson (X2) and Cressie-Read (CR2) statistics, the dissimilarity index, and
# a parametric bootstrap of all four (Agresti 2013; Cressie and Read 1984;
# Langeheine, Pannekoek and van de Pol 1996; Vermunt and Magidson's Latent
# GOLD technical guide, section 8.1.1; Mplus TECH10).

#' The response patterns of a fit, with their observed and expected counts
#'
#' Cases are grouped twice, as Latent GOLD does: by their full response
#' pattern (the cells), and by the set of indicators they observed (the
#' multinomials, one per missing-data pattern). A pattern's expected count is
#' its multinomial's size times the probability the model gives the pattern,
#' which is the case's own likelihood contribution. Rows with no observed
#' indicator enter neither.
#'
#' @param x A fitted model of this package.
#' @param verb The calling verb's name, for the refusals.
#' @return A list: `patterns` (one row per observed pattern: `pattern`,
#'   `observed_indicators`, `observed`, `expected`, `multinomial_n`), `n`
#'   (the cases), `independent_cells` (the multinomials' cells less one each,
#'   summed), and `n_parameters`. Raises `latents_unsupported_fit_statistic`
#'   for a fit the statistics are not defined for and
#'   `latents_unsupported_weights` for a weighted fit.
#' @noRd
.latents_response_patterns <- function(x, verb) {
  refuse <- function(reason) {
    stop(errorCondition(sprintf("%s() is not available for this fit: %s", verb, reason),
                        class = "latents_unsupported_fit_statistic", call = NULL))
  }
  if (!inherits(x, .latents_model_classes) && !inherits(x, "multilpa_known_class")) {
    stop(errorCondition(sprintf(
      "%s() takes a fitted class model from lca() or multilca(), but `x` is %s.",
      verb, .latents_describe(x)),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  if (!inherits(x, "multilpa") ||
      inherits(x, c("multilpa_covariates", "multilpa_transitions", "multilpa_lta",
                    "multilpa_additive", "multilpa_cross_level"))) {
    refuse(paste("the overall goodness of fit is computed for single-level class models",
                 "without covariates (lca(), or multilca() with one row per group)."))
  }
  if (!(isTRUE(x$single_level) || identical(as.integer(x$n_groups),
                                            as.integer(x$n_observations)))) {
    refuse("a two-level model's units are its groups, whose response patterns are not cells of one table.")
  }
  if (.latents_is_weighted(x)) .latents_refuse_weights(sprintf("%s()", verb))
  if (!is.null(x$extra_data$direct)) {
    refuse("a model with direct effects conditions on its covariates.")
  }
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  discrete <- x$vars %in% names(levels)
  if (!all(discrete)) {
    refuse(sprintf(paste(
      "the statistics compare cell counts, so every indicator must be categorical or",
      "ordinal; %s is not."), paste(sprintf("`%s`", x$vars[!discrete]), collapse = ", ")))
  }
  frame <- .multilpa_model_frame(x)
  values <- frame[x$vars]
  kept <- (x$informative %||% rep(TRUE, nrow(values)))
  log_likelihood <- unname(x$group_log_likelihood)
  stopifnot("one likelihood contribution per row" =
              length(log_likelihood) == nrow(values),
            "one informative flag per row" = length(kept) == nrow(values))
  values <- values[kept, , drop = FALSE]
  log_likelihood <- log_likelihood[kept]
  observed_set <- !is.na(values)
  text <- vapply(values, function(column) {
    ifelse(is.na(column), ".", as.character(column))
  }, character(nrow(values)))
  text <- matrix(text, nrow = nrow(values))
  pattern <- apply(text, 1L, paste, collapse = " ")
  multinomial <- apply(observed_set, 1L, \(row) paste(as.integer(row), collapse = ""))
  multinomial_n <- as.vector(table(multinomial)[multinomial])
  # Each pattern's cases share one likelihood contribution; the first stands
  # for them all. The check guards that assumption.
  first <- !duplicated(pattern)
  spread <- tapply(log_likelihood, pattern, \(v) diff(range(v)))
  stopifnot("cases of one pattern share their likelihood" = all(spread < 1e-8))
  counts <- as.vector(table(pattern)[pattern[first]])
  n_categories <- vapply(x$vars, \(v) length(levels[[v]]), integer(1))
  sets <- unique(observed_set[!duplicated(multinomial), , drop = FALSE])
  cells <- apply(sets, 1L, \(row) prod(n_categories[row]))
  patterns <- data.frame(
    pattern = pattern[first],
    observed_indicators = rowSums(observed_set[first, , drop = FALSE]),
    observed = counts,
    expected = multinomial_n[first] * exp(log_likelihood[first]),
    multinomial_n = multinomial_n[first],
    stringsAsFactors = FALSE)
  # Deterministic order: by the indicators' category codes, then by pattern.
  codes <- vapply(x$vars, function(v) {
    match(as.character(values[[v]][first]), levels[[v]])
  }, integer(sum(first)))
  codes <- matrix(codes, ncol = length(x$vars))
  codes[is.na(codes)] <- 0L
  ordering <- do.call(order, c(lapply(seq_len(ncol(codes)), \(j) codes[, j]),
                               list(patterns$pattern)))
  patterns <- patterns[ordering, , drop = FALSE]
  row.names(patterns) <- NULL
  list(patterns = patterns, n = nrow(values),
       independent_cells = sum(cells - 1), n_parameters = x$n_parameters,
       vars = x$vars)
}

#' The four overall statistics from observed and expected cell counts
#'
#' Sums run over the observed (non-empty) cells; the empty cells enter through
#' each multinomial's expected counts summing to its size, as Latent GOLD
#' writes them: `X2 = sum(n^2 / m) - N`, and the empty cells add
#' `N - sum(m)` to the dissimilarity index's numerator.
#'
#' @param observed,expected Counts of the observed cells.
#' @param n The number of cases.
#' @return A named numeric vector: `likelihood_ratio`, `pearson`,
#'   `cressie_read`, `dissimilarity`.
#' @noRd
.latents_fit_statistics <- function(observed, expected, n) {
  stopifnot("counts must be positive" = all(observed > 0) && all(expected > 0),
            "counts must pair up" = length(observed) == length(expected))
  c(likelihood_ratio = 2 * sum(observed * log(observed / expected)),
    pearson = sum(observed^2 / expected) - n,
    cressie_read = 1.8 * sum(observed * ((observed / expected)^(2 / 3) - 1)),
    dissimilarity = (sum(abs(observed - expected)) + max(0, n - sum(expected))) / (2 * n))
}

#' Overall goodness of fit of a model for categorical indicators
#'
#' @description
#' `goodness_of_fit()` compares the response patterns a latent class model
#' implies with those observed: the likelihood-ratio statistic `L2`
#' (also written `G2`), Pearson's `X2`, the Cressie-Read statistic and the
#' dissimilarity index, with degrees of freedom, asymptotic p-values and,
#' on request, parametric bootstrap p-values. [get_response_patterns()]
#' returns the pattern-by-pattern table the statistics are summed from.
#'
#' @details
#' Cases are grouped by their response pattern (a cell of the table of all
#' indicators) and by the indicators they observed (one multinomial per
#' missing-data pattern, of size `N_u`). A pattern's expected count is
#' `N_u` times the probability the model gives it. Summing over the `I`
#' observed patterns, with `n` observed and `m` expected counts:
#' `L2 = 2 sum n log(n / m)`, `X2 = sum n^2 / m - N`,
#' `CR2 = 1.8 sum n ((n / m)^(2/3) - 1)` and
#' `DI = (sum |n - m| + N - sum m) / (2N)`, the share of cases that would
#' have to move cells for a perfect fit. The degrees of freedom are
#' `min(sum_u (C_u - 1), N) - q`, with `C_u` the cells of multinomial `u`
#' and `q` the free parameters (Latent GOLD's definition; Mplus does not
#' bound by `N`). `p_value` is the chi-square tail of `L2`, `X2` and `CR2`;
#' it is `NA` when the degrees of freedom are not positive, and for the
#' dissimilarity index, a descriptive measure.
#'
#' In sparse tables, where `X2` and `L2` differ markedly, the chi-square
#' reference does not hold. `iter` replicates then draw `N` cases from the
#' fitted model (keeping each case's observed indicators), refit the model
#' as it was fitted and recompute the four statistics; `bootstrap_p` is
#' `(1 + #{T* >= T}) / (V + 1)` over the `V` valid replicates, as in
#' [bootstrap_lrt()].
#'
#' @param x A fitted single-level class model from [lca()] or [multilca()]
#'   whose indicators are all categorical or ordinal, without covariates,
#'   direct effects or sampling weights. Missing indicator values are
#'   allowed.
#' @param iter Number of parametric bootstrap replicates; `0` (default)
#'   reports the asymptotic p-values only.
#' @param seed `NULL`, or a whole number making the bootstrap reproducible.
#' @param n_starts `NULL` (default) refits each replicate with the starts
#'   the model was fitted with; a number overrides them.
#' @return A data frame of class `latents_table`, one row per statistic:
#'   `statistic` (`"likelihood_ratio"`, `"pearson"`, `"cressie_read"`,
#'   `"dissimilarity"`), `value`, `df`, `p_value`, `bootstrap_p`,
#'   `bootstrap_se` (its Monte Carlo standard error) and `n_valid` (the valid
#'   replicates; the bootstrap columns are `NA` when `iter = 0`).
#'
#'   Errors: `latents_unsupported_fit_statistic` for a fit with a continuous,
#'   count or censored indicator, covariates, direct effects, groups of
#'   several rows or a transition model; `latents_unsupported_weights` for a
#'   weighted fit; `latents_not_a_fit` for an object that is not a fit;
#'   `latents_bad_argument` for a bad `iter`, `seed` or `n_starts`. A
#'   bootstrap with invalid replicates warns (`latents_failed_replicates`).
#' @references
#' Agresti, A. (2013). *Categorical data analysis* (3rd ed.). Wiley.
#'
#' Cressie, N., & Read, T. R. C. (1984). Multinomial goodness-of-fit tests.
#' *Journal of the Royal Statistical Society B*, 46(3), 440-464.
#'
#' Langeheine, R., Pannekoek, J., & van de Pol, F. (1996). Bootstrapping
#' goodness-of-fit measures in categorical data analysis. *Sociological
#' Methods & Research*, 24(4), 492-516.
#'
#' Vermunt, J. K., & Magidson, J. (2016). *Technical guide for Latent GOLD
#' 5.1: Basic, advanced, and syntax*. Statistical Innovations.
#' @seealso [get_response_patterns()] for the cells; [get_residuals()] for
#'   bivariate residuals; [bootstrap_lrt()] for comparing class counts.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media", "sports",
#'                          "tv_video_games"),
#'            n_classes = 2, n_starts = 2, seed = 1)
#' goodness_of_fit(fit)
#' @export
goodness_of_fit <- function(x, iter = 0L, seed = NULL, n_starts = NULL) {
  parts <- .latents_response_patterns(x, "goodness_of_fit")
  .latents_require(
    "`iter` must be a single whole number, 0 or at least 2" =
      is.numeric(iter) && length(iter) == 1L && is.finite(iter) &&
      iter == round(iter) && (iter == 0 || iter >= 2),
    "`n_starts` must be NULL or a single positive whole number" =
      is.null(n_starts) || (is.numeric(n_starts) && length(n_starts) == 1L &&
        is.finite(n_starts) && n_starts >= 1 && n_starts == round(n_starts)))
  .multilpa_check_seed(seed)
  patterns <- parts$patterns
  values <- .latents_fit_statistics(patterns$observed, patterns$expected, parts$n)
  df <- min(parts$independent_cells, parts$n) - parts$n_parameters
  chi_square <- names(values) != "dissimilarity"
  p_value <- ifelse(chi_square & df > 0,
                    stats::pchisq(values, df = max(df, 1), lower.tail = FALSE), NA_real_)
  boot <- if (iter > 0) .latents_fit_bootstrap(x, values, as.integer(iter), seed, n_starts) else
    list(p = rep(NA_real_, 4L), se = rep(NA_real_, 4L), n_valid = NA_integer_)
  table <- data.frame(statistic = names(values), value = unname(values),
                      df = ifelse(chi_square, df, NA_real_), p_value = unname(p_value),
                      bootstrap_p = boot$p, bootstrap_se = boot$se,
                      n_valid = boot$n_valid, stringsAsFactors = FALSE)
  .latents_table(table, title = sprintf(
    "Goodness of fit: %d observed of %s possible response patterns, N = %d",
    nrow(patterns), format(parts$independent_cells + 1), parts$n))
}

#' The parametric bootstrap of the four statistics
#'
#' Each replicate draws the indicators from the fitted model, gives them the
#' observed data's missing values, refits the model with its own search and
#' stopping rule, and recomputes the statistics. A replicate whose refit fails
#' or does not converge is invalid; its count is warned about as in
#' [bootstrap_lrt()], and the p-values are withheld when fewer than half are
#' valid.
#'
#' @param x The fit.
#' @param observed The observed statistics.
#' @param iter,seed,n_starts As for [goodness_of_fit()].
#' @return A list of `p` and `se` (one per statistic) and `n_valid`.
#' @noRd
.latents_fit_bootstrap <- function(x, observed, iter, seed, n_starts) {
  .multilpa_refuse_noise(x, "goodness_of_fit(iter = )")
  .latents_refuse_restricted_refit(x, "goodness_of_fit(iter = )")
  controls <- .latents_refit_controls(x, n_starts = n_starts)
  data <- .multilpa_model_frame(x)
  arguments <- utils::modifyList(.multilpa_refit_arguments(x), list(
    n_starts = controls$n_starts, max_iter = controls$max_iter, tol = controls$tol,
    search = controls$search, n_screen = controls$n_screen,
    screen_iter = controls$screen_iter, acceleration = controls$acceleration,
    select_start = controls$select_start, boundary = controls$boundary))
  .latents_local_seed(seed)
  replicates <- lapply(seq_len(iter), function(i) {
    simulated <- .multilpa_carry_missingness(.multilpa_simulate(x), data, x$vars)
    refit <- tryCatch(do.call(multilpa, c(list(data = simulated), arguments)),
                      latents_all_starts_failed = identity,
                      latents_no_indicator_data = identity,
                      latents_bad_data = identity,
                      latents_bad_categorical = identity)
    if (inherits(refit, "condition") || !isTRUE(refit$converged)) {
      return(rep(NA_real_, length(observed)))
    }
    parts <- .latents_response_patterns(refit, "goodness_of_fit")
    .latents_fit_statistics(parts$patterns$observed, parts$patterns$expected, parts$n)
  })
  statistics <- do.call(rbind, replicates)
  valid <- stats::complete.cases(statistics)
  enough <- 2L * sum(valid) >= iter
  if (!all(valid)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d bootstrap replicates were invalid (the refit failed or did not",
      "converge)%s"), sum(!valid), iter,
      if (enough) sprintf("; the p-values use the %d valid replicates.", sum(valid)) else
        "; fewer than half are valid, so the bootstrap p-values are NA."),
      class = "latents_failed_replicates"))
  }
  p <- vapply(names(observed), function(name) {
    if (!enough) return(NA_real_)
    (1 + sum(statistics[valid, name] >= observed[[name]])) / (sum(valid) + 1)
  }, numeric(1))
  list(p = unname(p), se = unname(sqrt(p * (1 - p) / (sum(valid) + 1))),
       n_valid = sum(valid))
}

#' Get the response patterns, with their observed and model-implied counts
#'
#' @description
#' `get_response_patterns()` returns one row per observed response pattern
#' of a latent class model: how often it was observed, how often the model
#' expects it, the standardized residual, and its contributions to the
#' Pearson and likelihood-ratio statistics of [goodness_of_fit()]. It is the
#' table Mplus prints under TECH10.
#'
#' @details
#' The standardized residual is `(n - m) / sqrt(m (1 - m / N_u))`, the
#' Mplus z-score, with `n` and `m` the observed and expected counts and
#' `N_u` the cases that observed the same indicators. The Pearson
#' contribution is `(n - m)^2 / m` and the likelihood-ratio contribution
#' `2 n log(n / m)`; patterns never observed are not listed, and their
#' expected counts make up the rest of `X2`.
#'
#' @inheritParams goodness_of_fit
#' @return A data frame of class `latents_table`, one row per observed
#'   pattern, ordered by the indicators' categories: `pattern` (the
#'   categories in the order of the indicators, `.` for a missing value),
#'   `observed_indicators`, `observed`, `expected`, `standardized_residual`,
#'   `pearson` and `likelihood_ratio`.
#'
#'   Errors: as [goodness_of_fit()].
#' @references
#' Muthén, L. K., & Muthén, B. O. (1998-2017). *Mplus user's guide* (8th
#' ed.), TECH10. Muthén & Muthén.
#' @seealso [goodness_of_fit()] for the overall statistics.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media", "sports",
#'                          "tv_video_games"),
#'            n_classes = 2, n_starts = 2, seed = 1)
#' get_response_patterns(fit)
#' @export
get_response_patterns <- function(x) {
  parts <- .latents_response_patterns(x, "get_response_patterns")
  patterns <- parts$patterns
  observed <- patterns$observed
  expected <- patterns$expected
  table <- data.frame(
    pattern = patterns$pattern,
    observed_indicators = patterns$observed_indicators,
    observed = observed, expected = expected,
    standardized_residual = (observed - expected) /
      sqrt(expected * (1 - expected / patterns$multinomial_n)),
    pearson = (observed - expected)^2 / expected,
    likelihood_ratio = 2 * observed * log(observed / expected),
    stringsAsFactors = FALSE)
  .latents_table(table, title = sprintf("Response patterns of %s",
                                        paste(parts$vars, collapse = ", ")))
}
