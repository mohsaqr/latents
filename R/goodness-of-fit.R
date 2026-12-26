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
#' A pattern is keyed by one integer code per indicator, never by its
#' printed labels, so categories that hold spaces or a dot cannot make two
#' patterns one. A joined `local_dependence` item counts as its two items: a
#' row observing one of them is in the multinomial of that item alone.
#'
#' @param x A fitted model of this package.
#' @param verb The calling verb's name, for the refusals.
#' @return A list: `patterns` (one row per observed pattern: `pattern`,
#'   `observed_indicators`, `observed`, `expected`, `multinomial_n`), `n`
#'   (the cases), `independent_cells` (the multinomials' cells less one each,
#'   summed), `cells` (their cells, summed) and `n_parameters`. Raises `latents_unsupported_fit_statistic`
#'   for a fit the statistics are not defined for, `latents_no_converge` for
#'   an unfinished fit, `latents_unsupported_prior` for a posterior-mode fit
#'   and `latents_unsupported_weights` for a weighted fit.
#' @noRd
.latents_response_patterns <- function(x, verb) {
  .latents_require_pattern_fit(x, verb)
  # Covariates, groups of several rows and transition fits have their own
  # cells and expected counts (R/calibrated-fit.R).
  if (!identical(.latents_pattern_kind(x), "single")) {
    return(.latents_calibrated_patterns(x, verb))
  }
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  frame <- .multilpa_model_frame(x)
  values <- frame[x$vars]
  kept <- (x$informative %||% rep(TRUE, nrow(values)))
  log_likelihood <- unname(x$group_log_likelihood)
  stopifnot("one likelihood contribution per row" =
              length(log_likelihood) == nrow(values),
            "one informative flag per row" = length(kept) == nrow(values))
  values <- values[kept, , drop = FALSE]
  log_likelihood <- log_likelihood[kept]
  cells <- lapply(x$vars, \(v) .latents_pattern_cells(values[[v]], levels[[v]]))
  names(cells) <- x$vars
  code_of <- vapply(cells, `[[`, integer(nrow(values)), "code")
  status_of <- vapply(cells, `[[`, integer(nrow(values)), "status")
  size_of <- vapply(cells, `[[`, numeric(nrow(values)), "size")
  code_of <- matrix(code_of, nrow = nrow(values))
  status_of <- matrix(status_of, nrow = nrow(values))
  size_of <- matrix(size_of, nrow = nrow(values))
  text <- vapply(values, function(column) {
    ifelse(is.na(column), ".", as.character(column))
  }, character(nrow(values)))
  text <- matrix(text, nrow = nrow(values))
  pattern <- apply(text, 1L, paste, collapse = " ")
  # Integer codes joined by commas: one key per distinct response, whatever
  # the categories' labels hold.
  key <- apply(code_of, 1L, paste, collapse = ",")
  multinomial <- apply(status_of, 1L, paste, collapse = ",")
  multinomial_n <- as.vector(table(multinomial)[multinomial])
  # Each pattern's cases share one likelihood contribution; the first stands
  # for them all. The check guards that assumption.
  first <- !duplicated(key)
  spread <- tapply(log_likelihood, key, \(v) diff(range(v)))
  stopifnot("cases of one pattern share their likelihood" = all(spread < 1e-8))
  counts <- as.vector(table(key)[key[first]])
  # The cells of a multinomial: the product of its observed items' categories.
  distinct <- !duplicated(multinomial)
  cells_per <- apply(size_of[distinct, , drop = FALSE], 1L, prod)
  observed_indicators <- rowSums(status_of[first, , drop = FALSE] > 0L)
  patterns <- data.frame(
    pattern = pattern[first],
    observed_indicators = observed_indicators,
    observed = counts,
    expected = multinomial_n[first] * exp(log_likelihood[first]),
    multinomial_n = multinomial_n[first],
    stringsAsFactors = FALSE)
  # Deterministic order: by the indicators' category codes (missing first),
  # then by pattern and key.
  codes <- code_of[first, , drop = FALSE]
  ordering <- do.call(order, c(lapply(seq_len(ncol(codes)), \(j) codes[, j]),
                               list(patterns$pattern, key[first])))
  patterns <- patterns[ordering, , drop = FALSE]
  row.names(patterns) <- NULL
  list(patterns = patterns, n = nrow(values),
       independent_cells = sum(cells_per - 1), cells = sum(cells_per),
       n_parameters = x$n_parameters, vars = x$vars)
}

#' The cell code, observation status and category count of one indicator
#'
#' An ordinary indicator has code `match(value, levels)` (0 when missing),
#' status 1 when observed and size its number of categories (1 when
#' missing, a factor of the cells product that changes nothing). A joined
#' pair's half-observed rows (`"a::"`, `":::b"`) observe one item: status 2
#' (first item) or 3 (second), size that item's categories, and a code past
#' the joint grid that names the observed category.
#' @param value The indicator's column of the model frame.
#' @param levels Its fitted categories (the joint grid for a pair).
#' @return A list of `code`, `status` (integers) and `size` (doubles), one
#'   per row.
#' @noRd
.latents_pattern_cells <- function(value, levels) {
  labels <- as.character(value)
  missing <- is.na(labels)
  code <- match(labels, levels)
  partial <- !missing & is.na(code) & .latents_partial_levels(labels)
  if (any(!missing & is.na(code) & !partial)) {
    stop(errorCondition(
      "A response pattern holds a category the fit has no probability for.",
      class = "latents_unsupported_fit_statistic", call = NULL))
  }
  status <- ifelse(missing, 0L, 1L)
  size <- ifelse(missing, 1, length(levels))
  if (any(partial)) {
    first_halves <- unique(sub(":.*$", "", levels))
    second_halves <- unique(sub("^[^:]*:", "", levels))
    second <- partial & startsWith(labels, ":::")
    first <- partial & !second
    status[first] <- 2L
    status[second] <- 3L
    size[first] <- length(first_halves)
    size[second] <- length(second_halves)
    code[first] <- length(levels) + match(sub("::$", "", labels[first]), first_halves)
    code[second] <- length(levels) + length(first_halves) +
      match(substring(labels[second], 4L), second_halves)
  }
  code[missing] <- 0L
  stopifnot("every observed cell has a code" = !anyNA(code))
  list(code = as.integer(code), status = as.integer(status), size = as.numeric(size))
}

#' Refuse a fit the pattern statistics are not defined for
#'
#' The statistics compare the cells of one multinomial table per missing-data
#' pattern with what a converged maximum-likelihood fit implies; a fit outside
#' that is refused rather than given a reference distribution it does not
#' have.
#' @param x The object.
#' @param verb The calling verb's name, for the message.
#' @return `NULL`, invisibly, or a classed error (see
#'   `.latents_response_patterns()`).
#' @noRd
.latents_require_pattern_fit <- function(x, verb) {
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
  # A transition fit of the general engine (covariates, occasion-specific or
  # second-order transitions, movers and stayers, clusters) is not covered yet.
  if (!inherits(x, c("multilpa", "multilpa_covariates", "multilpa_transitions")) ||
      inherits(x, c("multilpa_lta", "multilpa_additive", "multilpa_cross_level"))) {
    refuse(paste("the overall goodness of fit is computed for class models from lca()",
                 "and multilca(), and for lta() models with one transition matrix and",
                 "no covariates."))
  }
  if (.latents_is_weighted(x)) .latents_refuse_weights(sprintf("%s()", verb))
  if (.latents_has_design(x)) {
    refuse(paste("`strata` and `fpc` define a design-based variance, and the multinomial",
                 "references of these statistics are not design-based."))
  }
  # Direct effects on any indicator, continuous or discrete, make each
  # case's response probabilities its own: the cells are no longer one table.
  if (length(.latents_fit_direct_argument(x$extra_data)) > 0L) {
    refuse("a model with direct effects conditions on its covariates.")
  }
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  discrete <- x$vars %in% names(levels)
  if (!all(discrete)) {
    refuse(sprintf(paste(
      "the statistics compare cell counts, so every indicator must be categorical or",
      "ordinal; %s is not."), paste(sprintf("`%s`", x$vars[!discrete]), collapse = ", ")))
  }
  if (.latents_posterior_mode(x$prior)) {
    stop(errorCondition(sprintf(paste(
      "%s() compares cell counts with a maximum-likelihood fit; this fit is",
      "estimated at a posterior mode (`prior`). Refit without `prior`, or with",
      "bayes_constants(0, 0, 0)."), verb),
      class = "latents_unsupported_prior", call = NULL))
  }
  if (!isTRUE(x$converged)) {
    stop(errorCondition(sprintf(paste(
      "%s() compares the data with a fitted model, and this fit did not",
      "converge; refit it with a larger `max_iter`."), verb),
      class = "latents_no_converge", call = NULL))
  }
  invisible(NULL)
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

#' Overall goodness of fit of a class or profile model
#'
#' @description
#' `goodness_of_fit()` checks how closely a fitted latent class or profile
#' model matches the data. For class and transition models, it compares
#' observed response patterns with model-expected counts using the
#' likelihood-ratio statistic (`L2`, also written `G2`), Pearson's `X2`, the
#' Cressie-Read statistic, and the dissimilarity index.
#' [get_response_patterns()] returns the pattern-by-pattern table behind those
#' sums. For profile models, it tests whether the indicators' skewness and
#' kurtosis match what the mixture implies.
#'
#' @details
#' ## Reading the output
#'
#' For class and transition models, the table reports four fit statistics. `L2`
#' and `X2` measure discrepancy between observed and expected counts, `CR2`
#' gives the Cressie-Read statistic, and `DI` is the dissimilarity index, the
#' share of cases that would need to move cells for a perfect fit. When degrees
#' of freedom are positive, `p_value` is the upper chi-square tail for `L2`,
#' `X2`, and `CR2`, and is `NA` otherwise or for `DI`, which is a descriptive
#' measure.
#'
#' For profile models with continuous indicators only, the function tests
#' moments rather than response-pattern cells (Mplus TECH13). It reports
#' Mardia's (1970) multivariate skewness and kurtosis across all indicators and
#' each pair, plus each indicator's skewness and excess kurtosis. The reference
#' distribution comes from `iter` samples drawn from the fitted model. Each
#' sample has its own parameters, drawn from the normal distribution of the
#' estimates (observed information), so that their uncertainty enters, and
#' nothing is refitted. `bootstrap_p` is two-sided, twice the smaller tail. A
#' small value says that the mixture does not reproduce the shape of the data,
#' as when the components are not normal or a class is missing. Mplus divides
#' by `n - 1` in the variance of its univariate tests, which changes their
#' value slightly and their p-value not at all.
#'
#' ## Response patterns and missing data
#'
#' Cases are grouped by their response pattern (a cell of the table of all
#' indicators) and by the indicators they observed. Each missing-data pattern
#' `u` forms one multinomial of size `N_u`, and the expected count of a
#' response pattern is `N_u` times the probability the model gives it. Summing
#' over `I` observed patterns with observed counts `n` and expected counts `m`:
#'
#' ```
#' L2 = 2 sum n log(n / m)
#' X2 = sum n^2 / m - N
#' CR2 = 1.8 sum n ((n / m)^(2/3) - 1)
#' DI = (sum |n - m| + N - sum m) / (2N)
#' ```
#'
#' Degrees of freedom are `min(sum_u (C_u - 1), N) - q`, where `C_u` is the
#' cell count of multinomial `u` and `q` is the number of free parameters. This
#' is the definition of Latent GOLD; Mplus does not bound by `N`. A joined
#' `local_dependence` pair counts as its two items, and a case observing one
#' item enters that item's multinomial alone.
#'
#' With missing values, each missing-data pattern is compared with the model's
#' marginal probabilities, which assumes that the values are missing completely
#' at random. When missingness depends on the observed values, a correct model
#' can be rejected. The bootstrap keeps each case's observed indicators and
#' shares the assumption.
#'
#' ## Special tables and bootstrap
#'
#' * Membership covariates: The table collapses over covariates by summing each
#'   case's model probabilities, each from its own covariates.
#' * Two-level models: Cells are row patterns with class probabilities averaged
#'   over group classes.
#' * Transition models: Cells are a unit's responses at all occasions (the
#'   Mplus TECH10 table), with degrees of freedom as above.
#'
#' The tables with covariates and of two-level models have no chi-square
#' reference, so `df` and `p_value` are `NA` and the bootstrap gives the
#' p-value. The bootstrap keeps the covariates, groups, and occasions as
#' observed.
#'
#' In sparse tables, where `X2` and `L2` differ markedly, the chi-square
#' reference does not hold. The `iter` replicates then draw `N` cases from the
#' fitted model, keeping each case's observed indicators. Each replicate refits
#' the model with its `fixed` blocks, constraints, and fitted solution as the
#' first start, and recomputes the four statistics. The p-value is
#' `bootstrap_p = (1 + #{T* >= T}) / (V + 1)` over the `V` valid replicates, as
#' in [bootstrap_lrt()]. Replicates whose refit fails or does not converge, or
#' whose draw misses a category of an indicator, are excluded. With fewer than
#' half of the replicates valid, `bootstrap_p` is `NA`.
#'
#' @param x A converged model object to evaluate. It must be a profile model
#'   from [lpa()], [multilpa()], or [fmm()] whose indicators are all continuous,
#'   complete, uncentred, and unscaled, or a class model from [lca()],
#'   [multilca()], or [lta()] whose indicators are all categorical or ordinal.
#'   Neither may include direct effects, a noise component, sampling weights, a
#'   survey design (`strata`, `fpc`), or a prior other than
#'   `bayes_constants(0, 0, 0)`, which is maximum likelihood. Membership
#'   covariates and multi-row groups are allowed, and a class model may have
#'   missing indicator values. A transition model must use one transition matrix
#'   across all occasions and have no covariates, movers and stayers, known
#'   classes, or clusters.
#' @param iter The number of parametric bootstrap replicates, defaulting to
#'   `0L` for asymptotic p-values only. A positive number must be at least `2`.
#' @param seed A whole number or `NULL` (the default) to make the bootstrap
#'   reproducible.
#' @param n_starts The number of starts used when refitting bootstrap
#'   replicates, defaulting to `NULL` to reuse the model's original starts. It
#'   applies only to class models and cannot be given for a profile model.
#' @return
#' A data frame of one row per statistic for class and transition models, with
#' columns `statistic` (`"likelihood_ratio"`, `"pearson"`, `"cressie_read"`,
#' `"dissimilarity"`), `value`, `df`, `p_value`, `bootstrap_p`, `bootstrap_se`
#' (the Monte Carlo standard error of `bootstrap_p`), and `n_valid` (the valid
#' replicates). All bootstrap columns are `NA` when `iter = 0`. For profile
#' models, one row per test with `statistic` (`"skewness"`, `"kurtosis"`),
#' `level` (`"multivariate"`, `"univariate"`, `"bivariate"`), `indicator_1`,
#' `indicator_2` (`NA` when absent), `value`, `bootstrap_mean` and
#' `bootstrap_sd` (of the simulated samples), `bootstrap_p`, and `n_valid`.
#' @references
#' Agresti, A. (2013). _Categorical data analysis_ (3rd ed.). Wiley.
#'
#' Cressie, N., & Read, T. R. C. (1984). Multinomial goodness-of-fit tests.
#' _Journal of the Royal Statistical Society B_, 46(3), 440-464.
#'
#' Langeheine, R., Pannekoek, J., & van de Pol, F. (1996). Bootstrapping
#' goodness-of-fit measures in categorical data analysis. _Sociological Methods
#' & Research_, 24(4), 492-516.
#'
#' Mardia, K. V. (1970). Measures of multivariate skewness and kurtosis with
#' applications. _Biometrika_, 57(3), 519-530.
#'
#' Vermunt, J. K., & Magidson, J. (2016). _Technical guide for Latent GOLD 5.1:
#' Basic, advanced, and syntax_. Statistical Innovations.
#' @seealso
#' [get_response_patterns()] for the cells, [get_residuals()] for bivariate
#' residuals, and [bootstrap_lrt()] for comparing class counts.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media", "sports",
#'                          "tv_video_games"),
#'            n_classes = 2, n_starts = 2, seed = 1)
#' goodness_of_fit(fit)
#'
#' profiles <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'                 n_starts = 2, seed = 1)
#' goodness_of_fit(profiles, iter = 100, seed = 1)
#' @export
goodness_of_fit <- function(x, iter = 0L, seed = NULL, n_starts = NULL) {
  profile <- .latents_is_profile_model(x) && identical(
    length(.multilpa_continuous_names(x)), length(x$vars))
  # A profile model has no cells to count; its moments are tested instead.
  if (!profile) parts <- .latents_response_patterns(x, "goodness_of_fit")
  .latents_require(
    "`iter` must be a single whole number, 0 or at least 2" =
      is.numeric(iter) && length(iter) == 1L && is.finite(iter) &&
      iter == round(iter) && (iter == 0 || iter >= 2),
    "`n_starts` must be NULL or a single positive whole number" =
      is.null(n_starts) || (is.numeric(n_starts) && length(n_starts) == 1L &&
        is.finite(n_starts) && n_starts >= 1 && n_starts == round(n_starts)))
  .multilpa_check_seed(seed)
  if (profile) {
    if (!is.null(n_starts)) {
      stop(errorCondition(paste(
        "`n_starts` is for class models, whose replicates are refitted; the",
        "skewness and kurtosis tests of a profile model refit nothing."),
        class = "latents_bad_argument", call = NULL))
    }
    return(.latents_moment_tests(x, as.integer(iter), seed))
  }
  patterns <- parts$patterns
  values <- .latents_fit_statistics(patterns$observed, patterns$expected, parts$n)
  df <- min(parts$independent_cells, parts$n) - parts$n_parameters
  # A table collapsed over covariates, or of the rows of a two-level fit, has
  # no chi-square reference: the bootstrap is its only p-value.
  if (!.latents_pattern_reference(x)) df <- NA_real_
  chi_square <- names(values) != "dissimilarity"
  p_value <- ifelse(chi_square & !is.na(df) & df > 0,
                    stats::pchisq(values, df = max(df, 1, na.rm = TRUE), lower.tail = FALSE),
                    NA_real_)
  boot <- if (iter > 0) .latents_fit_bootstrap(x, values, as.integer(iter), seed, n_starts) else
    list(p = rep(NA_real_, 4L), se = rep(NA_real_, 4L), n_valid = NA_integer_)
  table <- data.frame(statistic = names(values), value = unname(values),
                      df = ifelse(chi_square, df, NA_real_), p_value = unname(p_value),
                      bootstrap_p = boot$p, bootstrap_se = boot$se,
                      n_valid = boot$n_valid, stringsAsFactors = FALSE)
  .latents_table(table, title = sprintf(
    "Goodness of fit: %d observed of %s possible response patterns, N = %d",
    nrow(patterns), format(parts$cells), parts$n))
}

#' The parametric bootstrap of the four statistics
#'
#' Each replicate draws the indicators from the fitted model, gives them the
#' observed data's missing values, refits the same model (its search and
#' stopping rule, its `fixed` blocks and constraints, with the fitted solution
#' as the first start) and recomputes the statistics. A replicate is invalid
#' when its refit fails or does not converge, or when it cannot fit the same
#' model: a draw that misses a category of a nominal or ordinal indicator
#' would fit fewer response probabilities, so it is not refitted. The invalid
#' count is warned about as in [bootstrap_lrt()], and the p-values are
#' withheld when fewer than half are valid.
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
  fixed <- x$fixed %||% character()
  # A fit with covariates and a transition fit are refitted by their own
  # rules (`.latents_fit_replicator()`).
  own_refit <- .latents_pattern_kind(x) %in% c("covariates", "sequences")
  arguments <- if (!own_refit) utils::modifyList(.multilpa_refit_arguments(x), list(
    n_starts = controls$n_starts, max_iter = controls$max_iter, tol = controls$tol,
    search = controls$search, n_screen = controls$n_screen,
    screen_iter = controls$screen_iter, acceleration = controls$acceleration,
    select_start = controls$select_start, boundary = controls$boundary,
    # The fitted solution starts every refit, and it supplies the values a
    # `fixed` block holds, so the refit is the model that was fitted.
    start = starting_values(x)))
  if (!own_refit && length(fixed) > 0L) arguments$fixed <- fixed
  fitted_levels <- .latents_pattern_levels(x)
  replicator <- .latents_fit_replicator(x, data, arguments, controls)
  .latents_local_seed(seed)
  replicates <- lapply(seq_len(iter), function(i) {
    simulated <- replicator$draw()
    invalid <- rep(NA_real_, length(observed))
    if (!.latents_levels_drawn(simulated, fitted_levels)) return(invalid)
    refit <- tryCatch(replicator$refit(simulated),
                      latents_all_starts_failed = identity,
                      latents_no_indicator_data = identity,
                      latents_bad_data = identity,
                      latents_bad_categorical = identity)
    if (inherits(refit, "condition") || !isTRUE(refit$converged) ||
        !identical(as.integer(refit$n_parameters), as.integer(x$n_parameters)) ||
        !identical(.latents_pattern_levels(refit), fitted_levels)) {
      return(invalid)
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
      "converge, or the draw missed a category and could not refit the same model)%s"),
      sum(!valid), iter,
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

#' The fitted categories of a fit's discrete indicators
#' @param x A fit.
#' @return A named list of character vectors, in the order of the names.
#' @noRd
.latents_pattern_levels <- function(x) {
  levels <- c(x$categorical_levels %||% list(), x$extra_data$ordinal_levels %||% list())
  lapply(levels[sort(names(levels))], as.character)
}

#' Does a draw hold every fitted category of its indicators?
#'
#' A joined pair's grid is declared, so its unobserved combinations stay
#' categories; every other nominal or ordinal indicator needs each fitted
#' category drawn at least once, or its refit would estimate fewer response
#' probabilities.
#' @param simulated The drawn data, with the observed missing values.
#' @param levels From `.latents_pattern_levels()`.
#' @return A single logical.
#' @noRd
.latents_levels_drawn <- function(simulated, levels) {
  checked <- intersect(names(levels), names(simulated))
  drawn <- vapply(checked, function(name) {
    column <- simulated[[name]]
    if (length(attr(column, "latents_pair", exact = TRUE)) == 2L) return(TRUE)
    all(levels[[name]] %in% as.character(column[!is.na(column)]))
  }, logical(1))
  all(drawn)
}

#' Get the response patterns, with their observed and model-implied counts
#'
#' @description
#' `get_response_patterns()` returns a table with one row per observed response
#' pattern in a latent class model. For each pattern, it reports the observed
#' count, the model-expected count, the standardized residual, and the
#' contributions to the Pearson and likelihood-ratio statistics from
#' [goodness_of_fit()]. It is the table Mplus prints under TECH10.
#'
#' @details
#' Each row summarizes an observed pattern rather than every theoretically
#' possible pattern. Patterns that never occur in the data are omitted, and
#' their expected counts make up the rest of `X2`.
#'
#' The table computes three quantities from observed counts `n` and expected
#' counts `m`:
#'
#' * Standardized residual: `(n - m) / sqrt(m * (1 - m / N_u))`, the Mplus
#'   z-score, where `N_u` denotes the number of cases that observed the same
#'   indicators.
#' * Pearson contribution: `(n - m)^2 / m`.
#' * Likelihood-ratio contribution: `2 * n * log(n / m)`.
#'
#' @param x A converged model from [lca()], [multilca()], or [lta()] whose
#'   indicators are all categorical or ordinal. The model cannot include direct
#'   effects, sampling weights, a survey design (`strata`, `fpc`), or a prior
#'   other than `bayes_constants(0, 0, 0)` (maximum likelihood). Membership
#'   covariates and multi-row groups are allowed, and missing indicator values
#'   are permitted. A transition model must use one transition matrix across all
#'   occasions without covariates, known classes, or clusters.
#' @return
#' A data frame with one row per observed pattern, ordered by the indicators'
#' categories:
#'
#' * `pattern`: Indicator categories in indicator order, separated by spaces,
#'   with `.` for missing values. Each row represents one response, so two rows
#'   can print identically when a category contains a space.
#' * `observed_indicators`: Number of indicators observed in the pattern.
#' * `observed`: Observed count of the pattern.
#' * `expected`: Model-expected count of the pattern.
#' * `standardized_residual`: Standardized residual z-score.
#' * `pearson`: Contribution to the Pearson chi-square statistic.
#' * `likelihood_ratio`: Contribution to the likelihood-ratio statistic.
#' @references
#' Muth\enc{é}{e}n, L. K., & Muth\enc{é}{e}n, B. O. (1998-2017). _Mplus user's
#' guide_ (8th ed.), TECH10. Muth\enc{é}{e}n & Muth\enc{é}{e}n.
#' @seealso
#' [goodness_of_fit()] for the overall statistics.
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
