# Continuous-time latent transition (hidden Markov) model.
#
# The units are observed at their own, irregularly spaced times. Between
# observations the profile follows a continuous-time Markov chain with
# intensity matrix Q: q_rs (r != s) is the rate of moving from profile r to
# profile s, and q_rr = -sum_s q_rs. Over a gap of length d between two
# consecutive observations of a unit the transition probabilities are
# P(d) = exp(Q d), so two units observed at different gaps share the same
# few intensities. Covariates act on the log intensities,
# log q_rs(z) = b0_rs + z' b_rs, with z read at the observation that starts
# the gap and held until the next one (piecewise constant, as in msm). The
# measurement model is that of lta(): Gaussian indicators with diagonal
# covariance and nominal indicators, invariant over time.
#
# The likelihood is the forward recursion of a hidden Markov model with the
# transition matrix of each step taken at the step's own gap (Jackson et al.
# 2003). It is maximised by EM (closed-form measurement and initial steps,
# a quasi-Newton step for the intensities) to compare the starts, and the
# selected start is finished by quasi-Newton and Newton steps on the
# observed-data likelihood with its analytic score (Fisher's identity, the
# derivative of exp(Q d) from R/lta-matrix-exponential.R).
#
# Jackson, C. H., Sharples, L. D., Thompson, S. G., Duffy, S. W., & Couto, E.
# (2003). Multistate Markov models for disease progression with
# classification error. Journal of the Royal Statistical Society: Series D,
# 52, 193-209.
# Jackson, C. H. (2011). Multi-state models for panel data: the msm package
# for R. Journal of Statistical Software, 38(8), 1-28.
# Bockenholt, U. (2005). A latent Markov model for the analysis of
# longitudinal data collected in continuous time: states, durations, and
# transitions. Psychological Methods, 10, 65-83.

#' Continuous-time latent transition models
#'
#' `lta(time_model = "continuous")` fits a latent transition (hidden Markov)
#' model to units observed at their own, unequally spaced times, as in
#' experience sampling, log data or clinic visits. The profile changes in
#' continuous time between the observations; what is estimated is the rate
#' of each change, and from the rates the probability of a change over an
#' interval of any length.
#'
#' @section Model:
#' The profile of a unit follows a continuous-time Markov chain with
#' intensity matrix \eqn{Q}: for two profiles \eqn{r \neq s}, \eqn{q_{rs}} is
#' the rate of moving from \eqn{r} to \eqn{s} per unit of `time`, and
#' \eqn{q_{rr} = -\sum_{s \neq r} q_{rs}}. Over the gap \eqn{d} between two
#' consecutive observations of a unit the transition probabilities are the
#' matrix exponential \eqn{P(d) = \exp(Q d)}, so units observed at different
#' gaps share one set of intensities, and a chain may change profile more
#' than once within a gap. A unit stays in profile \eqn{r} for a mean time of
#' \eqn{-1 / q_{rr}} (its sojourn time). `time` holds the times of
#' observation themselves: finite numbers (or a `Date`, read in days, or a
#' `POSIXct`, read in seconds), in any unit; the intensities are per that
#' unit. The initial distribution is that of each unit's first observation.
#'
#' With `transition_covariates`, \eqn{\log q_{rs}(z) = \beta_{0,rs} + z^\top
#' \beta_{rs}}: each covariate multiplies each intensity by a hazard ratio
#' \eqn{\exp(\beta_{rs})}. The covariates are read at the observation that
#' starts a gap and held until the next one (a unit's last observation may
#' miss them), and are centred at their means over those observations, so
#' \eqn{\beta_{0,rs}} is the log intensity at the mean of the covariates.
#' The measurement model is that of [lta()] with
#' continuous indicators (normal within a profile, `variance_model` equal or
#' varying) and `categorical` indicators, the same at every time. Under
#' `missing = "fiml"` an indicator that is not observed is left out of its
#' row; the times are always needed. A unit none of whose rows observes an
#' indicator is left out of the fit: it is not counted (`nobs()`, the BIC),
#' its gaps are not among the gaps, and it is not classified.
#'
#' @section Estimation:
#' The likelihood is the forward recursion of the hidden Markov model with
#' each step's transition matrix taken at the step's own gap (Jackson et al.
#' 2003). The matrix exponential and its derivative with respect to the
#' intensities are computed by uniformisation (Jensen 1953; Grassmann 1977),
#' a sum of non-negative terms that loses no probability to cancellation,
#' with scaling and squaring over long gaps (Moler and Van Loan 2003). It
#' is formed from the logs of the intensities and gaps, so the fit does not
#' depend on the unit of time, and every result is checked to be a
#' transition matrix. Each of the `n_starts` starts runs EM (not
#' accelerated: `acceleration = "squarem"` is refused); the best is finished
#' by quasi-Newton and Newton steps on the likelihood with its exact score,
#' on standardised covariates, so neither does it depend on a covariate's
#' unit. `max_score` reports the largest derivative left (on a bound, the
#' part that points inside). An initial or response probability is at least
#' `min_probability`, in EM and in the finish. Standard errors come from
#' the observed information (the differenced score) or, with `vcov_type =
#' "robust"` or `"opg"`, the sandwich or the outer product of the units'
#' scores; those of probabilities, intensities and sojourn times by the
#' delta method, with intervals formed on the logit or log scale.
#' Intensities with many distinct covariate values need one exponential
#' each at every step, so a continuous covariate is slower than a
#' categorical one.
#'
#' @section The fit and its tables:
#' The fit has class `multilpa_ct_lta`. [get_results()] returns:
#' * `"transitions"` (also `as.data.frame(fit)`): the probability of each
#'   profile after `interval` units of time (an argument, default 1) given
#'   the profile before, one row per `from` and `to`; `interval` may hold
#'   several lengths, and the table then has one row per `from`, `to` and
#'   `interval`;
#' * `"intensities"`: the rate of each move, with `expected_steps`, the
#'   expected number of observed gaps that start in `from` and end in `to`;
#'   `diagonal = TRUE` adds the diagonal of the intensity matrix (minus the
#'   rate of leaving each profile), so the table has one row per cell;
#' * `"sojourn"`: the mean time spent in each profile per visit;
#' * `"stationary"`: the share of time spent in each profile in the long run
#'   (the distribution \eqn{\pi} with \eqn{\pi Q = 0}), one row per `profile`;
#'   `NA`, with a warning of class `latents_no_stationary`, when the
#'   intensity matrix has no unique such distribution;
#' * `"initial"`, `"profiles"` (continuous indicators), `"responses"`
#'   (categorical indicators);
#' * `"covariate_effects"`: the effect of each covariate on each log
#'   intensity, with its hazard ratio;
#' * `"coefficients"`: every parameter on its estimation scale (means, log
#'   variances, response logits against the first category, initial logits
#'   against the first profile, both of the probabilities' parts above
#'   `min_probability`, and log intensities);
#' * `"assignments"`, `"posteriors"`, `"entropy"`, `"information_criteria"`,
#'   `"fit"` and `"starts"`.
#'
#' `"transitions"`, `"intensities"`, `"sojourn"` and `"stationary"` are evaluated at the
#' means of the covariates, or at `covariates = c(name = value)` (a column
#' that is not named stays at its mean; a factor is named by its indicator
#' columns, as `"covariate_effects"` lists them). `summary()`, `coef()`,
#' `vcov()`, `logLik()` and `nobs()` apply, `plot(fit, interval = )` draws
#' the transition probabilities, and [get_viterbi()] and [get_filtered()]
#' decode the units' paths. The other verbs of the package do not take this
#' class yet.
#'
#' @section Equally spaced occasions:
#' With one gap \eqn{d} for every step the model is the discrete-time model
#' of `lta()` with transition matrix \eqn{\exp(Q d)}, and the two have the
#' same likelihood whenever the discrete-time matrix is the exponential of
#' an intensity matrix (it is embeddable). A matrix that is not, such as
#' one whose chain alternates between two profiles, is fitted less well by
#' the continuous-time model, and an intensity then stops at a bound.
#'
#' @section Conditions:
#' `latents_bad_argument` for an option the model does not combine with
#' (group classes, known classes, constraints, a random intercept, a grid of
#' occasions, occasion-specific transitions or measurement, initial or
#' group covariates, direct effects, a second-order chain, stayers, weights,
#' full covariances, ordinal, count or censored indicators, the emEM
#' search, SQUAREM); `latents_bad_time` for a `time` that is not numeric, a
#' `Date` or a `POSIXct`, or two times whose difference is not finite;
#' `latents_bad_covariate` for covariates that are constant or collinear
#' over the observations that start a gap, and `latents_bad_data` for one
#' missing there. A fit warns with `latents_boundary` when an intensity is
#' at a numerical bound (a move the data show no sign of, or one too fast
#' for the gaps to time), a probability is at `min_probability`, a variance
#' or a covariate effect is at its bound, or the information is not
#' positive definite: Wald inference is then withheld (standard errors are
#' `NA`, and `vcov()` raises `latents_boundary_fit`). `latents_unconverged`
#' reports a score that is not zero at the estimates, or a search that
#' stopped on an error. `latents_bad_transition` reports a matrix
#' exponential that could not be computed to working accuracy.
#'
#' @return Nothing; this page documents `lta(time_model = "continuous")`.
#' @references
#' Bockenholt, U. (2005). A latent Markov model for the analysis of
#' longitudinal data collected in continuous time: states, durations, and
#' transitions. *Psychological Methods*, 10, 65-83.
#'
#' Grassmann, W. K. (1977). Transient solutions in Markovian queueing
#' systems. *Computers and Operations Research*, 4, 47-53.
#'
#' Jackson, C. H., Sharples, L. D., Thompson, S. G., Duffy, S. W., & Couto,
#' E. (2003). Multistate Markov models for disease progression with
#' classification error. *Journal of the Royal Statistical Society: Series
#' D*, 52, 193-209.
#'
#' Jensen, A. (1953). Markoff chains as an aid in the study of Markoff
#' processes. *Skandinavisk Aktuarietidskrift*, 36, 87-91.
#'
#' Moler, C., & Van Loan, C. (2003). Nineteen dubious ways to compute the
#' exponential of a matrix, twenty-five years later. *SIAM Review*, 45, 3-49.
#' @seealso [lta()]; [get_viterbi()] and [get_filtered()] for decoding.
#' @examples
#' # Experience sampling: up to five beeps a day, many of them skipped, so
#' # the gaps between a student's answers differ. Time in days.
#' \donttest{
#' esm <- transform(student_esm, clock = day + beep / 5)
#' fit <- lta(
#'   esm, vars = c("happy", "relaxed", "worried", "exhausted"),
#'   id = "student", time = "clock", n_profiles = 2,
#'   variance_model = "equal", time_model = "continuous", n_starts = 2, seed = 1
#' )
#' get_results(fit, what = "intensities")
#' get_results(fit, what = "sojourn")
#' get_results(fit, what = "stationary")
#' # The probability of each mood a beep later and a day later.
#' get_results(fit, what = "transitions", interval = c(0.2, 1))
#' }
#' @name lta-continuous-time
NULL

#' Refuse the options the continuous-time model does not combine with
#' @param unsupported Named logical vector: whether each option was asked for.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.lta_ct_check_options <- function(unsupported) {
  stopifnot("`unsupported` must be a named logical vector" =
              is.logical(unsupported) && !is.null(names(unsupported)))
  if (!any(unsupported)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`time_model = \"continuous\"` fits one group class with invariant",
    "measurement of continuous and categorical indicators, and intensities",
    "that may depend on `transition_covariates`; it does not combine with %s."),
    paste(names(unsupported)[unsupported], collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' The observation times of a continuous-time fit as numbers
#' @param values The `time` column.
#' @param time Its name, for the message.
#' @return A numeric vector: the values themselves, days for a `Date` and
#'   seconds for a `POSIXct`. Raises `latents_bad_time` otherwise.
#' @noRd
.lta_ct_times <- function(values, time) {
  usable <- (is.numeric(values) || inherits(values, c("Date", "POSIXct"))) &&
    is.null(dim(values))
  if (!usable || any(!is.finite(as.numeric(values)))) {
    stop(errorCondition(sprintf(paste(
      "`time_model = \"continuous\"` reads `%s` as the times of observation:",
      "it must be finite numbers (or a Date or POSIXct), not %s."), time,
      class(values)[[1L]]),
      class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  as.numeric(values)
}

#' The description of a continuous-time model's parameters
#' @param continuous,categorical Indicator names.
#' @param n_categories Categories of each categorical indicator.
#' @param n_profiles Number of profiles.
#' @param variance_model `"varying"` or `"equal"`.
#' @param covariates Column names of the covariate design.
#' @param min_variance,min_probability The bounds.
#' @return A list of those, with `moves` from `.lta_ct_moves()`.
#' @noRd
.lta_ct_spec <- function(continuous, categorical, n_categories, n_profiles,
                         variance_model, covariates, min_variance, min_probability) {
  list(continuous = continuous, categorical = categorical,
       n_categories = as.integer(n_categories), n_profiles = as.integer(n_profiles),
       variance_model = variance_model, covariates = covariates,
       min_variance = min_variance, min_probability = min_probability,
       moves = .lta_ct_moves(n_profiles))
}

#' Positions of the parameter blocks in the packed vector
#' @param spec From `.lta_ct_spec()`.
#' @return A list of index vectors: `means` (profiles by indicators, column
#'   by column), `variances` (log variances, the same layout, or one per
#'   indicator when equal), `responses` (a list per categorical indicator of
#'   profiles by categories-less-one logits against the first category),
#'   `initial` (logits against the first profile) and `intensity` (moves by
#'   one plus the covariates: the log intensity at the covariates' means and
#'   its slopes); and `n`.
#' @noRd
.lta_ct_blocks <- function(spec) {
  n_profiles <- spec$n_profiles
  d <- length(spec$continuous)
  sizes <- c(means = n_profiles * d,
             variances = if (identical(spec$variance_model, "equal")) d else n_profiles * d,
             responses = sum(n_profiles * (spec$n_categories - 1L)),
             initial = n_profiles - 1L,
             intensity = nrow(spec$moves) * (1L + length(spec$covariates)))
  ends <- cumsum(sizes)
  starts <- ends - sizes
  ranges <- Map(function(start, size) start + seq_len(size), starts, sizes)
  item_sizes <- n_profiles * (spec$n_categories - 1L)
  item_ends <- cumsum(item_sizes)
  ranges$responses <- Map(function(end, size) starts[["responses"]] + end - size +
                            seq_len(size), item_ends, item_sizes)
  ranges$n <- as.integer(sum(sizes))
  ranges
}

#' Names of the packed parameters
#' @param spec From `.lta_ct_spec()`.
#' @param levels Category labels per categorical indicator.
#' @return A character vector in packing order.
#' @noRd
.lta_ct_names <- function(spec, levels = NULL) {
  profiles <- paste0("profile_", seq_len(spec$n_profiles))
  cells <- function(items) {
    sprintf("%s.%s", rep(profiles, times = length(items)),
            rep(items, each = spec$n_profiles))
  }
  variance <- if (identical(spec$variance_model, "equal")) spec$continuous else
    cells(spec$continuous)
  responses <- unlist(lapply(seq_along(spec$categorical), function(item) {
    labels <- (levels[[item]] %||% seq_len(spec$n_categories[item]))[-1L]
    sprintf("logit.%s.%s.%s", rep(profiles, times = length(labels)),
            spec$categorical[item], rep(labels, each = spec$n_profiles))
  }))
  move <- sprintf("%d->%d", spec$moves[, 1L], spec$moves[, 2L])
  c(if (length(spec$continuous) > 0L) sprintf("mean.%s", cells(spec$continuous)),
    if (length(spec$continuous) > 0L) sprintf("log_variance.%s", variance),
    responses, sprintf("initial.%s", profiles[-1L]),
    sprintf("log_intensity.%s", move),
    unlist(lapply(spec$covariates, function(covariate) {
      sprintf("log_intensity.%s.%s", move, covariate)
    })))
}

#' Unpack a parameter vector
#' @param theta Packed parameters.
#' @param spec From `.lta_ct_spec()`.
#' @return A list with `means` and `variances` (profiles by indicators),
#'   `response_probabilities` (a list of profiles-by-categories matrices),
#'   `initial` (probabilities) and `intensity` (moves by one plus covariates).
#'   A probability is `min_probability` plus its share of what the bounds of
#'   its row leave, the shares a softmax of the logits: no value of the
#'   logits gives a probability below the bound, in EM or after it.
#' @noRd
.lta_ct_unpack <- function(theta, spec) {
  blocks <- .lta_ct_blocks(spec)
  n_profiles <- spec$n_profiles
  d <- length(spec$continuous)
  floor <- spec$min_probability
  softmax <- function(logits) {
    shifted <- logits - .multilpa_row_max(logits)
    floor + (1 - ncol(logits) * floor) * exp(shifted) / rowSums(exp(shifted))
  }
  variances <- exp(theta[blocks$variances])
  list(means = matrix(theta[blocks$means], n_profiles, d),
       variances = if (identical(spec$variance_model, "equal")) {
         matrix(variances, n_profiles, d, byrow = TRUE)
       } else matrix(variances, n_profiles, d),
       response_probabilities = lapply(seq_along(spec$categorical), function(item) {
         softmax(cbind(0, matrix(theta[blocks$responses[[item]]], n_profiles)))
       }),
       initial = as.vector(softmax(matrix(c(0, theta[blocks$initial]), 1L))),
       intensity = matrix(theta[blocks$intensity], nrow(spec$moves)))
}

#' Pack natural parameters into one vector
#' @param parameters A list as `.lta_ct_unpack()` returns.
#' @param spec From `.lta_ct_spec()`.
#' @return The packed vector, unnamed. A probability on its bound has a
#'   share of zero, packed as the smallest share the logits' bounds allow.
#' @noRd
.lta_ct_pack <- function(parameters, spec) {
  variances <- if (identical(spec$variance_model, "equal")) {
    parameters$variances[1L, ]
  } else as.vector(parameters$variances)
  floor <- spec$min_probability
  # Logits, against the first column, of the shares above the bound.
  logits <- function(probabilities) {
    share <- pmax(probabilities - floor, exp(-2 * .lta_ct_logit_bound()))
    as.vector(log(share[, -1L, drop = FALSE]) - log(share[, 1L]))
  }
  unname(c(as.vector(parameters$means), log(variances),
           unlist(lapply(parameters$response_probabilities, logits)),
           logits(matrix(parameters$initial, 1L)),
           as.vector(parameters$intensity)))
}

#' The bound of a logit of a probability's share above `min_probability`
#' @return `25`: a share of exp(-25) is a probability on its bound.
#' @noRd
.lta_ct_logit_bound <- function() 25

#' The bound of a standardised covariate effect on a log intensity
#' @return `log(1e12)`: an intensity that changes by twelve orders of
#'   magnitude per standard deviation of a covariate, the range the
#'   intensities themselves are kept in.
#' @noRd
.lta_ct_slope_bound <- function() log(1e12)

#' How far each probability is above its bound, and its share of the room
#' @param probabilities A matrix of probabilities, a distribution per row.
#' @param floor `min_probability`.
#' @return A list with `share` (the softmax of the logits) and `ratio`
#'   (the part of the probability that is above the bound, `1 - floor / p`:
#'   the factor by which the bound flattens the score of a logit).
#' @noRd
.lta_ct_shares <- function(probabilities, floor) {
  list(share = (probabilities - floor) / (1 - ncol(probabilities) * floor),
       ratio = (probabilities - floor) / probabilities)
}

#' The data of a continuous-time fit laid out for the recursions
#'
#' @param x Rows by continuous indicators (`NA` where unobserved).
#' @param codes Rows by categorical indicators of category codes, or `NULL`.
#' @param layout Sequence layout (`occasions = "observed"`).
#' @param group_index The unit of each row.
#' @param times Observation time of each row.
#' @param covariate_rows Rows by covariates, or `NULL`; read only at the rows
#'   that start a gap, and `NA` is allowed elsewhere.
#' @return A list with the data; `gaps` (units by steps: the time from each
#'   occasion to the next, `NA` past a unit's last); `patterns` (the distinct
#'   pairs of covariate values and gap: `z`, an index into the rows of
#'   `covariates`, and `time`); `interval_pattern` (units by steps: the
#'   pattern of each step); `covariates` (the distinct covariate rows,
#'   centred at `centres`, their mean over the observations that start a
#'   gap); `scales` (their standard deviations over those observations);
#'   and `median_gap`. Raises `latents_bad_time` for a gap that is not a
#'   finite positive number (two times whose difference overflows) and
#'   `latents_bad_data` for a covariate missing where a gap starts.
#' @noRd
.lta_ct_design <- function(x, codes, layout, group_index, times, covariate_rows = NULL) {
  slot <- layout$slot
  n_units <- nrow(slot)
  steps <- seq_len(layout$n_occasions - 1L)
  origin <- slot[, steps, drop = FALSE]
  destination <- slot[, steps + 1L, drop = FALSE]
  gaps <- matrix(times[destination] - times[origin], n_units)
  inside <- !is.na(origin) & !is.na(destination)
  if (any(!is.finite(gaps[inside]))) {
    stop(errorCondition(paste(
      "The gap between two consecutive observation times of a unit is not a",
      "finite number: the times are too far apart for their difference."),
      class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  stopifnot("consecutive observations of a unit are ordered in time" =
              all(gaps[inside] > 0))
  n_covariates <- ncol(covariate_rows) %||% 0L
  started <- if (n_covariates > 0L) covariate_rows[origin[inside], , drop = FALSE] else
    matrix(0, sum(inside), 0L)
  if (anyNA(started)) {
    stop(errorCondition(paste(
      "Transition covariates must be complete at every observation that starts",
      "a gap (a unit's last observation may miss them)."),
      class = "latents_bad_data", call = NULL))
  }
  centres <- colMeans(started)
  scales <- vapply(seq_len(n_covariates), function(column) {
    spread <- sqrt(mean((started[, column] - centres[column])^2))
    if (is.finite(spread) && spread > 0) spread else 1
  }, numeric(1))
  centred <- sweep(started, 2L, centres, "-")
  # Distinct covariate rows, gaps and pairs of the two are matched on their
  # values, column by column: no arithmetic on the codes, and no text of a
  # number, can make two of them one.
  z_of_step <- .lta_distinct_rows(as.data.frame(centred), n = sum(inside))
  distinct_gaps <- sort(unique(gaps[inside]))
  gap_of_step <- match(gaps[inside], distinct_gaps)
  pattern_of_step <- .lta_distinct_rows(list(z_of_step, gap_of_step))
  # The patterns by covariate row and then gap.
  first <- match(seq_len(max(pattern_of_step)), pattern_of_step)
  sorted <- first[order(z_of_step[first], gap_of_step[first])]
  interval_pattern <- matrix(NA_integer_, n_units, length(steps))
  interval_pattern[inside] <- match(pattern_of_step, pattern_of_step[sorted])
  stopifnot("every step inside a unit's span has its own pattern" =
              !anyNA(interval_pattern[inside]) &&
              all(distinct_gaps[gap_of_step[sorted]][interval_pattern[inside]] ==
                    gaps[inside]))
  list(x = x, codes = codes, layout = layout, group_index = group_index,
       times = times, n_units = n_units, gaps = gaps,
       patterns = data.frame(z = z_of_step[sorted],
                             time = distinct_gaps[gap_of_step[sorted]]),
       interval_pattern = interval_pattern,
       covariates = centred[match(seq_len(max(z_of_step)), z_of_step), , drop = FALSE],
       centres = centres, scales = scales,
       median_gap = stats::median(gaps[inside]))
}

#' Transition probabilities of every pattern of covariates and gap
#' @param intensity Moves by one plus covariates.
#' @param design From `.lta_ct_design()`.
#' @param n_profiles Number of profiles.
#' @param derivatives Whether to return the derivatives.
#' @return A list with `probabilities` (patterns by `K^2`) and `derivatives`
#'   (patterns by `K^2` by moves, with respect to the log intensity of the
#'   pattern's own covariate values).
#' @noRd
.lta_ct_transitions <- function(intensity, design, n_profiles, derivatives = TRUE) {
  patterns <- design$patterns
  n_moves <- nrow(intensity)
  probabilities <- matrix(0, nrow(patterns), n_profiles^2)
  slopes <- if (derivatives) array(0, c(nrow(patterns), n_profiles^2, n_moves))
  by_z <- lapply(seq_len(nrow(design$covariates)), function(z) {
    rows <- which(patterns$z == z)
    # The intensities stay in logs: the exponential forms their products
    # with the gaps, so neither a rate nor a covariate effect overflows.
    log_intensity <- intensity[, 1L] +
      drop(intensity[, -1L, drop = FALSE] %*% design$covariates[z, ])
    c(list(rows = rows), .lta_ct_transition_probabilities(
      log_intensity, n_profiles, patterns$time[rows], derivatives))
  })
  # Each covariate value fills its own rows of the shared tables.
  for (part in by_z) {
    probabilities[part$rows, ] <- part$probabilities
    if (derivatives) slopes[part$rows, , ] <- part$derivatives
  }
  list(probabilities = probabilities, derivatives = slopes)
}

#' The log of a transition probability, and the weight of its derivative
#'
#' A probability below 1e-300 is taken as 1e-300, in the likelihood and in
#' its score alike: the log is then constant, and its derivative zero.
#'
#' @param probabilities Transition probabilities.
#' @return A list with `log` and `inverse` (the derivative of the log with
#'   respect to the probability), in the shape of `probabilities`.
#' @noRd
.lta_ct_log_probabilities <- function(probabilities) {
  floored <- probabilities < 1e-300
  list(log = log(ifelse(floored, 1e-300, probabilities)),
       inverse = ifelse(floored, 0, 1 / probabilities))
}

#' Measurement log densities of every row under every profile
#' @param parameters From `.lta_ct_unpack()`.
#' @param design From `.lta_ct_design()`.
#' @return Rows by profiles; an unobserved indicator contributes nothing.
#' @noRd
.lta_ct_log_density <- function(parameters, design) {
  x <- design$x
  n_profiles <- nrow(parameters$means)
  gaussian <- if (ncol(x) > 0L) {
    vapply(seq_len(n_profiles), function(k) {
      variance <- matrix(parameters$variances[k, ], nrow(x), ncol(x), byrow = TRUE)
      residual <- sweep(x, 2L, parameters$means[k, ], "-")
      terms <- -0.5 * (log(2 * pi * variance) + residual^2 / variance)
      terms[is.na(terms)] <- 0
      rowSums(terms)
    }, numeric(nrow(x)))
  } else 0
  log_density <- matrix(gaussian, nrow(x), n_profiles)
  if (is.null(design$codes)) return(log_density)
  log_density + Reduce(`+`, lapply(seq_len(ncol(design$codes)), function(item) {
    code <- design$codes[, item]
    observed <- !is.na(code)
    contribution <- matrix(0, nrow(x), n_profiles)
    contribution[observed, ] <-
      t(log(parameters$response_probabilities[[item]]))[code[observed], , drop = FALSE]
    contribution
  }))
}

#' Log likelihood, posteriors and scores of a continuous-time model
#'
#' @param theta Packed parameters.
#' @param design From `.lta_ct_design()`.
#' @param spec From `.lta_ct_spec()`.
#' @param scores Whether to compute the units' scores.
#' @return A list with `log_likelihood`; `unit_log_likelihood`; `posterior`
#'   (rows by profiles: each observation's profile probabilities given all
#'   of its unit's data); `first` (units by profiles, at the first occasion);
#'   `pattern_moves` (patterns by `K^2`: the expected number of steps of each
#'   pattern from each profile to each profile); `moves` (their sum, origins
#'   in rows); `probabilities` (patterns by `K^2`); and, with `scores`,
#'   `unit_scores` (units by parameters) and `score` (their sum).
#' @noRd
.lta_ct_evaluate <- function(theta, design, spec, scores = TRUE) {
  n_profiles <- spec$n_profiles
  n_units <- design$n_units
  layout <- design$layout
  cells <- n_profiles^2
  blocks <- .lta_ct_blocks(spec)
  parameters <- .lta_ct_unpack(theta, spec)
  log_density <- .lta_ct_log_density(parameters, design)
  emission <- .multilpa_sequence_emission(log_density, layout, validate = FALSE)
  transition <- .lta_ct_transitions(parameters$intensity, design, n_profiles, scores)
  logged <- .lta_ct_log_probabilities(transition$probabilities)
  log_probabilities <- logged$log
  later <- seq_len(layout$n_occasions)[-1L]
  # A step past a unit's last occasion is not made: the recursion holds the
  # unit there and its pair of profiles is given no weight below, so the
  # pattern it is handed is only a placeholder. Every step inside a span has
  # its own pattern (`.lta_ct_design()` checks it).
  step_pattern <- function(t) {
    pattern <- design$interval_pattern[, t - 1L]
    pattern[is.na(pattern)] <- 1L
    pattern
  }
  log_transition <- lapply(later, function(t) {
    array(log_probabilities[step_pattern(t), ], c(n_units, n_profiles, n_profiles))
  })
  log_initial <- matrix(log(parameters$initial), n_units, n_profiles, byrow = TRUE)
  pass <- .latents_forward_backward(emission$log_density, layout, log_initial,
                                    log_transition)
  unit_log_likelihood <- pass$log_scaled + emission$offset
  occasion_posterior <- lapply(seq_len(layout$n_occasions), function(t) {
    exp(pass$alpha[[t]] + pass$beta[[t]] - pass$log_scaled)
  })
  posterior <- matrix(NA_real_, layout$n_observations, n_profiles)
  # Each occasion fills the rows of the units observed at it.
  for (t in seq_len(layout$n_occasions)) {
    rows <- layout$slot[, t]
    posterior[rows[!is.na(rows)], ] <- occasion_posterior[[t]][!is.na(rows), , drop = FALSE]
  }
  to_columns <- rep(seq_len(n_profiles), each = n_profiles)
  # Units by K^2 at each step: the posterior probability of the pair of
  # profiles before and after it, zero past a unit's last occasion.
  pair <- lapply(later, function(t) {
    arrival <- emission$log_density[[t]] + pass$beta[[t]] - pass$log_scaled
    joint <- exp(as.vector(pass$alpha[[t - 1L]]) +
                   log_probabilities[step_pattern(t), ] +
                   arrival[, to_columns, drop = FALSE])
    joint[is.na(design$interval_pattern[, t - 1L]), ] <- 0
    matrix(joint, n_units, cells)
  })
  n_patterns <- nrow(design$patterns)
  pattern_moves <- Reduce(`+`, lapply(seq_along(later), function(step) {
    pattern <- factor(step_pattern(later[step]), levels = seq_len(n_patterns))
    summed <- rowsum(pair[[step]], pattern, reorder = TRUE)
    filled <- matrix(0, n_patterns, cells)
    filled[as.integer(rownames(summed)), ] <- summed
    filled
  }))
  result <- list(
    log_likelihood = sum(unit_log_likelihood),
    unit_log_likelihood = unit_log_likelihood, posterior = posterior,
    first = occasion_posterior[[1L]], pattern_moves = pattern_moves,
    moves = matrix(colSums(pattern_moves), n_profiles, n_profiles),
    probabilities = transition$probabilities)
  if (!scores) return(result)
  x <- design$x
  d <- ncol(x)
  units <- factor(design$group_index, levels = seq_len(n_units))
  by_unit <- function(row_scores) {
    if (ncol(row_scores) == 0L) return(matrix(0, n_units, 0L))
    unname(rowsum(row_scores, units, reorder = TRUE))
  }
  residual <- lapply(seq_len(d), function(j) {
    value <- outer(x[, j], parameters$means[, j], "-")
    value[is.na(value)] <- 0
    value
  })
  variance <- lapply(seq_len(d), function(j) {
    matrix(parameters$variances[, j], nrow(x), n_profiles, byrow = TRUE)
  })
  observed <- lapply(seq_len(d), function(j) !is.na(x[, j]))
  mean_scores <- do.call(cbind, c(list(matrix(0, nrow(x), 0L)), lapply(seq_len(d), function(j) {
    posterior * residual[[j]] / variance[[j]]
  })))
  variance_scores <- do.call(cbind, c(list(matrix(0, nrow(x), 0L)), lapply(seq_len(d), function(j) {
    terms <- observed[[j]] * posterior * 0.5 * (residual[[j]]^2 / variance[[j]] - 1)
    if (identical(spec$variance_model, "equal")) rowSums(terms) else terms
  })))
  response_scores <- do.call(cbind, c(
    list(matrix(0, nrow(x), 0L)),
    lapply(seq_along(spec$categorical), function(item) {
      code <- design$codes[, item]
      parts <- .lta_ct_shares(parameters$response_probabilities[[item]],
                              spec$min_probability)
      seen <- !is.na(code)
      # The observed category's part above the bound, by row and profile.
      above <- matrix(0, nrow(x), n_profiles)
      above[seen, ] <- t(parts$ratio)[code[seen], , drop = FALSE]
      do.call(cbind, lapply(seq_len(spec$n_categories[item])[-1L], function(category) {
        hit <- as.numeric(seen & code == category)
        posterior * above * (hit - seen * matrix(parts$share[, category], nrow(x),
                                                 n_profiles, byrow = TRUE))
      }))
    })))
  parts <- .lta_ct_shares(matrix(parameters$initial, 1L), spec$min_probability)
  above <- sweep(result$first, 2L, as.vector(parts$ratio), "*")
  initial_scores <- (above - outer(rowSums(above), as.vector(parts$share)))[, -1L, drop = FALSE]
  n_moves <- nrow(spec$moves)
  pattern_covariates <- design$covariates[design$patterns$z, , drop = FALSE]
  intensity_scores <- Reduce(`+`, lapply(seq_along(later), function(step) {
    pattern <- step_pattern(later[step])
    weight <- pair[[step]] * logged$inverse[pattern, , drop = FALSE]
    base <- vapply(seq_len(n_moves), function(u) {
      rowSums(weight * matrix(transition$derivatives[pattern, , u], n_units, cells))
    }, numeric(n_units))
    base <- matrix(base, n_units, n_moves)
    do.call(cbind, c(list(base), lapply(seq_len(ncol(pattern_covariates)), function(j) {
      base * pattern_covariates[pattern, j]
    })))
  }))
  unit_scores <- cbind(by_unit(mean_scores), by_unit(variance_scores),
                       by_unit(response_scores), initial_scores, intensity_scores)
  stopifnot("one score per parameter" = ncol(unit_scores) == blocks$n)
  result$unit_scores <- unit_scores
  result$score <- colSums(unit_scores)
  result
}

#' Bounds of the packed parameters
#'
#' @param spec From `.lta_ct_spec()`.
#' @param design From `.lta_ct_design()`, its covariates standardised.
#' @return A list with `lower` and `upper`: log variances from the log of
#'   `min_variance`; the logits of the probabilities' shares within
#'   `.lta_ct_logit_bound()` (the probabilities themselves are never below
#'   `min_probability`); log intensities at the covariates' means between
#'   1e-8 and 1e4 moves per median gap; the effects of the standardised
#'   covariates within `.lta_ct_slope_bound()`.
#' @noRd
.lta_ct_bounds <- function(spec, design) {
  blocks <- .lta_ct_blocks(spec)
  lower <- rep(-Inf, blocks$n)
  upper <- rep(Inf, blocks$n)
  if (spec$min_variance > 0) lower[blocks$variances] <- log(spec$min_variance)
  bounded <- c(unlist(blocks$responses), blocks$initial)
  lower[bounded] <- -.lta_ct_logit_bound()
  upper[bounded] <- .lta_ct_logit_bound()
  n_moves <- nrow(spec$moves)
  baseline <- blocks$intensity[seq_len(n_moves)]
  # In logs: a median gap need not have a representable reciprocal.
  lower[baseline] <- log(1e-8) - log(design$median_gap)
  upper[baseline] <- log(1e4) - log(design$median_gap)
  slopes <- blocks$intensity[-seq_len(n_moves)]
  lower[slopes] <- -.lta_ct_slope_bound()
  upper[slopes] <- .lta_ct_slope_bound()
  list(lower = lower, upper = upper)
}

#' One EM step of a continuous-time model
#'
#' The measurement and initial parameters have closed forms given the
#' posteriors. The intensities maximise the expected log probability of the
#' steps, `sum(N * log P(d; Q))` with `N` the expected moves of each
#' pattern, by a bounded quasi-Newton search from their current values
#' (a generalised M step: the search is short and only has to go uphill).
#'
#' @param theta Packed parameters.
#' @param evaluation `.lta_ct_evaluate()` at `theta`, without scores.
#' @param design,spec As for `.lta_ct_evaluate()`.
#' @param bounds From `.lta_ct_bounds()`.
#' @return The updated packed vector.
#' @noRd
.lta_ct_em_step <- function(theta, evaluation, design, spec, bounds) {
  n_profiles <- spec$n_profiles
  blocks <- .lta_ct_blocks(spec)
  posterior <- evaluation$posterior
  x <- design$x
  d <- ncol(x)
  seen <- !is.na(x)
  filled <- x
  filled[!seen] <- 0
  mass <- crossprod(posterior, seen)
  means <- crossprod(posterior, filled) / pmax(mass, 1e-300)
  squares <- matrix(vapply(seq_len(d), function(j) {
    residual <- outer(filled[, j], means[, j], "-")^2 * seen[, j]
    colSums(posterior * residual)
  }, numeric(n_profiles)), n_profiles, d)
  variances <- if (identical(spec$variance_model, "equal")) {
    matrix(colSums(squares) / pmax(colSums(mass), 1e-300), n_profiles, d, byrow = TRUE)
  } else squares / pmax(mass, 1e-300)
  variances <- pmax(variances, spec$min_variance, 1e-300)
  response_probabilities <- lapply(seq_along(spec$categorical), function(item) {
    code <- design$codes[, item]
    counts <- vapply(seq_len(spec$n_categories[item]), function(category) {
      colSums(posterior[!is.na(code) & code == category, , drop = FALSE])
    }, numeric(n_profiles))
    t(apply(matrix(counts, n_profiles), 1L, .multilpa_bound_probabilities,
            min_probability = spec$min_probability))
  })
  initial <- .multilpa_bound_probabilities(colSums(evaluation$first),
                                           spec$min_probability)
  current <- .lta_ct_unpack(theta, spec)
  weight <- evaluation$pattern_moves
  pattern_covariates <- design$covariates[design$patterns$z, , drop = FALSE]
  shape <- dim(current$intensity)
  objective <- function(point, derivatives) {
    transition <- .lta_ct_transitions(matrix(point, shape[1L]), design, n_profiles,
                                      derivatives)
    logged <- .lta_ct_log_probabilities(transition$probabilities)
    if (!derivatives) return(-sum(weight * logged$log))
    ratio <- weight * logged$inverse
    base <- vapply(seq_len(shape[1L]), function(u) {
      sum(ratio * matrix(transition$derivatives[, , u], nrow(ratio)))
    }, numeric(1))
    slopes <- vapply(seq_len(ncol(pattern_covariates)), function(j) {
      vapply(seq_len(shape[1L]), function(u) {
        sum(ratio * matrix(transition$derivatives[, , u], nrow(ratio)) *
              pattern_covariates[, j])
      }, numeric(1))
    }, numeric(shape[1L]))
    -c(base, slopes)
  }
  searched <- stats::optim(
    as.vector(current$intensity), fn = function(point) objective(point, FALSE),
    gr = function(point) objective(point, TRUE), method = "L-BFGS-B",
    lower = bounds$lower[blocks$intensity], upper = bounds$upper[blocks$intensity],
    control = list(maxit = 5L))
  .lta_ct_pack(list(means = means, variances = variances,
                    response_probabilities = response_probabilities,
                    initial = initial,
                    intensity = matrix(searched$par, shape[1L])), spec)
}

#' Maximise a continuous-time model from one start by EM
#' @param theta Starting values.
#' @param design,spec As for `.lta_ct_evaluate()`.
#' @param max_iter Maximum number of EM steps.
#' @param tolerance The change of the log likelihood below which EM stops.
#' @return A start attempt: `theta`, `expectation$log_likelihood`,
#'   `converged`, `iterations` and `history`.
#' @noRd
.lta_ct_em <- function(theta, design, spec, max_iter, tolerance) {
  bounds <- .lta_ct_bounds(spec, design)
  theta <- pmin(pmax(theta, bounds$lower), bounds$upper)
  current <- .lta_ct_evaluate(theta, design, spec, scores = FALSE)
  history <- current$log_likelihood
  iterations <- 0L
  converged <- FALSE
  # EM is a recursion on the current estimates.
  while (!converged && iterations < max_iter) {
    proposal <- .lta_ct_em_step(theta, current, design, spec, bounds)
    proposal <- pmin(pmax(proposal, bounds$lower), bounds$upper)
    evaluated <- .lta_ct_evaluate(proposal, design, spec, scores = FALSE)
    gain <- evaluated$log_likelihood - current$log_likelihood
    iterations <- iterations + 1L
    # A generalised M step can only fail to rise by rounding; a fall beyond
    # that ends the start where it stood.
    if (!is.finite(gain) || gain < -tolerance) break
    theta <- proposal
    current <- evaluated
    history <- c(history, current$log_likelihood)
    converged <- abs(gain) <= tolerance
  }
  list(theta = theta, expectation = list(log_likelihood = current$log_likelihood),
       converged = converged, iterations = iterations, history = history)
}

#' Observed information of a continuous-time model by differences of its score
#' @param theta Packed estimate.
#' @param design,spec As for `.lta_ct_evaluate()`.
#' @return The information matrix, or `NULL` when it is not finite and
#'   positive definite.
#' @noRd
.lta_ct_information <- function(theta, design, spec) {
  information <- tryCatch(
    .inference_score_information(function(point) {
      .lta_ct_evaluate(point, design, spec)$score
    }, theta, step = 1e-5, scheme = "central", h_rule = "plus1"),
    latents_vanished_density = function(condition) NULL)
  if (is.null(information) || any(!is.finite(information))) return(NULL)
  values <- eigen(information, symmetric = TRUE, only.values = TRUE)$values
  if (min(values) <= 1e-10 * max(values)) NULL else information
}

#' Finish the selected start on the observed-data likelihood
#'
#' EM stops on the change of the likelihood, which it approaches slowly. A
#' bounded quasi-Newton search with the analytic score continues from where
#' it stopped, and a few Newton steps with the observed information bring the
#' score to zero when no parameter is on a bound.
#'
#' @param theta The start's estimates.
#' @param design,spec As for `.lta_ct_evaluate()`.
#' @param max_iter Maximum number of quasi-Newton iterations.
#' @param max_steps Maximum number of Newton steps.
#' @return A list with `theta`, `at` (the evaluation there), `information`
#'   (`NULL` when a parameter is on a bound or it is not positive definite),
#'   `on_bound` (which parameters are on a bound), `iterations`, `steps`,
#'   `status` (the search's own: 0 for a normal end, 1 for its iteration
#'   limit, 51 and 52 for a warning and an error of L-BFGS-B) and
#'   `max_score`, the largest absolute element of the projected score: the
#'   score itself off the bounds, and on a bound the part of it that points
#'   into the feasible region, which is zero at a constrained maximum.
#' @noRd
.lta_ct_finish <- function(theta, design, spec, max_iter, max_steps = 8L) {
  bounds <- .lta_ct_bounds(spec, design)
  cache <- new.env(parent = emptyenv())
  # A trial step can reach parameters whose densities all vanish; the
  # objective is infinite there and the line search shortens the step.
  at_point <- function(point) {
    if (!identical(cache$point, point)) {
      cache$point <- point
      cache$value <- tryCatch(.lta_ct_evaluate(point, design, spec),
        latents_vanished_density = function(condition) {
          list(log_likelihood = -Inf, score = rep(0, length(point)))
        })
    }
    cache$value
  }
  searched <- stats::optim(
    theta, fn = function(point) -at_point(point)$log_likelihood,
    gr = function(point) -at_point(point)$score, method = "L-BFGS-B",
    lower = bounds$lower, upper = bounds$upper,
    control = list(maxit = max_iter, factr = 10, pgtol = 0))
  theta <- searched$par
  at <- .lta_ct_evaluate(theta, design, spec)
  at_lower <- theta <= bounds$lower + 1e-8
  at_upper <- theta >= bounds$upper - 1e-8
  on_bound <- at_lower | at_upper
  information <- if (!any(on_bound)) .lta_ct_information(theta, design, spec)
  steps <- 0L
  improving <- TRUE
  # Newton's method is a recursion on the current point.
  while (!is.null(information) && improving && steps < max_steps &&
         max(abs(at$score)) > 1e-8) {
    move <- solve(information, at$score)
    proposal <- at_point(theta + move)
    halvings <- 0L
    # Step halving: each trial halves the last move.
    while (proposal$log_likelihood < at$log_likelihood - 1e-9 && halvings < 6L) {
      halvings <- halvings + 1L
      move <- move / 2
      proposal <- at_point(theta + move)
    }
    inside <- all(theta + move > bounds$lower & theta + move < bounds$upper)
    improving <- inside && proposal$log_likelihood >= at$log_likelihood - 1e-9
    if (improving) {
      theta <- theta + move
      at <- proposal
      steps <- steps + 1L
      information <- .lta_ct_information(theta, design, spec)
    }
  }
  list(theta = theta, at = at, information = information, on_bound = on_bound,
       iterations = as.integer(searched$counts[["gradient"]]), steps = steps,
       status = as.integer(searched$convergence),
       max_score = max(abs(.lta_ct_projected_score(at$score, at_lower, at_upper))))
}

#' The score projected onto the bounds
#' @param score The score.
#' @param at_lower,at_upper Which parameters are on their lower and upper
#'   bounds.
#' @return The score off the bounds; on a bound, the part of it that points
#'   into the feasible region (a positive derivative on a lower bound, a
#'   negative one on an upper bound), zero at a constrained maximum.
#' @noRd
.lta_ct_projected_score <- function(score, at_lower, at_upper) {
  ifelse(at_lower, pmax(score, 0), ifelse(at_upper, pmin(score, 0), score))
}

#' Whether a finished search has converged
#'
#' @param status The status of L-BFGS-B: 0 for a normal end, 1 for its
#'   iteration limit, 51 and 52 for a warning and an error.
#' @param max_score The largest absolute element of the projected score.
#' @return `TRUE` when the projected score is zero to 1e-3 and the search
#'   ended of its own accord; after any other end only when the Newton steps
#'   that followed left a score that is zero to their own accuracy, 1e-6.
#' @noRd
.lta_ct_converged <- function(status, max_score) {
  isTRUE(max_score <= 1e-3) && (identical(status, 0L) || max_score <= 1e-6)
}

#' Starting values of a continuous-time model
#'
#' The measurement and initial parts are the start `lta()` would use; the
#' intensities are those whose first-order transition probabilities over the
#' median gap are that start's transition matrix, `q_rs = p_rs / gap`.
#'
#' @param start A start from `.multilpa_transition_initialize()`.
#' @param spec,design As for `.lta_ct_evaluate()`.
#' @return The packed starting vector.
#' @noRd
.lta_ct_start <- function(start, spec, design) {
  n_profiles <- spec$n_profiles
  d <- length(spec$continuous)
  transition <- matrix(start$transition_probabilities[, , 1L], n_profiles)
  intensity <- cbind(log(pmax(transition[spec$moves], 1e-6)) - log(design$median_gap),
                     matrix(0, nrow(spec$moves), length(spec$covariates)))
  .lta_ct_pack(list(
    means = matrix(start$means, n_profiles, d),
    variances = pmax(matrix(start$variances, n_profiles, d), spec$min_variance, 1e-300),
    response_probabilities = lapply(start$response_probabilities, function(probabilities) {
      matrix(probabilities, n_profiles)
    }),
    initial = as.vector(start$initial_probabilities), intensity = intensity), spec)
}

#' A continuous-time transition model's replicate start: the fit's estimates
#'
#' The estimates are reported per unit of a covariate, with the log
#' intensities at the means of the fit's covariates; the search runs on the
#' replicate's standardised covariates, centred at its own means. The slopes
#' are multiplied by the replicate's deviations and the log intensities
#' moved to its means. The profiles keep the fit's order (this engine does
#' not order them).
#' @param spec,design The replicate's specification and its search design
#'   (covariates standardised).
#' @param levels Category labels per categorical indicator.
#' @return The packed starting vector, or `NULL`: outside a replicate's fit,
#'   for a model whose parameters are not the fit's, and where the
#'   likelihood at the estimates is not finite; the replicate then has the
#'   starts of the fit.
#' @noRd
.lta_ct_replicate_start <- function(spec, design, levels) {
  fit <- .latents_replicate_warm("multilpa_ct_lta")
  if (is.null(fit)) return(NULL)
  start <- tryCatch({
    theta <- fit$coefficients
    stopifnot(identical(names(theta), .lta_ct_names(spec, levels)),
              identical(names(fit$covariate_means), spec$covariates))
    theta <- unname(theta)
    blocks <- .lta_ct_blocks(spec)
    if (length(spec$covariates) > 0L) {
      n_moves <- nrow(spec$moves)
      intensity <- matrix(theta[blocks$intensity], n_moves)
      slopes <- intensity[, -1L, drop = FALSE]
      intensity[, 1L] <- intensity[, 1L] +
        as.vector(slopes %*% (design$centres - unname(fit$covariate_means)))
      intensity[, -1L] <- sweep(slopes, 2L, design$scales, "*")
      theta[blocks$intensity] <- as.vector(intensity)
    }
    stopifnot(all(is.finite(theta)),
              is.finite(.lta_ct_evaluate(theta, design, spec, scores = FALSE)$log_likelihood))
    theta
  }, error = \(condition) NULL)
  if (!is.null(start)) .latents_replicate_taken()
  start
}

#' Prepare a continuous-time latent transition fit
#'
#' @inheritParams lta
#' @param time_values The values of `time`, from `.lta_setup()`.
#' @param call The public fitting call.
#' @return A prepared start plan for `.lta_run_plan()`.
#' @noRd
.lta_ct_setup <- function(data, vars, id, time, n_profiles, n_starts, max_iter, tol,
                          seed, missing, categorical, min_probability, select_start,
                          variance_model, min_variance, transition_covariates,
                          time_values, call) {
  if (n_profiles < 2L) {
    stop(errorCondition(
      "`n_profiles` must be at least two; a single profile has nothing to move between.",
      class = "latents_bad_transition", call = NULL))
  }
  times <- .lta_ct_times(time_values, time)
  categorical <- intersect(vars, categorical)
  measurement <- .multilpa_prepare_indicators(data, vars, categorical, missing,
                                              min_probability)
  if (min_probability * n_profiles >= 1) {
    stop(errorCondition(sprintf(
      "`min_probability` of %g leaves no room for %d profiles.", min_probability,
      n_profiles), class = "latents_bad_argument", call = NULL))
  }
  groups <- .multilpa_prepare_groups(data[[id]])
  # A unit none of whose rows observes an indicator says nothing about any
  # parameter. It is left out of the fit, as `drop_empty = TRUE` leaves it
  # out of the other transition models: its gaps do not enter the median
  # gap or the patterns, and it is not counted or classified.
  informative <- .lta_observed_rows(measurement$x, measurement$codes)
  informative_group <- seq_len(groups$n) %in% groups$index[informative]
  rows <- which(informative_group[groups$index])
  units <- which(informative_group)
  x <- measurement$x[rows, , drop = FALSE]
  codes <- if (!is.null(measurement$codes)) measurement$codes[rows, , drop = FALSE]
  unit_of_row <- match(groups$index[rows], units)
  min_variance <- .latents_resolve_min_variance(min_variance, x)
  layout <- .multilpa_sequence_layout(unit_of_row, times[rows], length(units), "observed")
  if (layout$n_occasions < 2L) {
    stop(errorCondition(
      "No group is observed at two occasions, so no transition can be estimated.",
      class = "latents_bad_transition", call = NULL))
  }
  if (!any(.lta_occupied_occasions(layout, x, codes, NULL)[-1L])) {
    stop(errorCondition(paste(
      "No occasion after the first has an observed indicator, so no transition",
      "can be estimated."), class = "latents_bad_transition", call = NULL))
  }
  # The covariates are read where a gap starts; a unit's last observation
  # starts none and may miss them.
  steps <- seq_len(layout$n_occasions - 1L)
  starting <- layout$slot[, steps][!is.na(layout$slot[, steps + 1L])]
  covariate_rows <- NULL
  if (length(transition_covariates) > 0L) {
    started <- .lta_covariate_matrix(data[rows[starting], , drop = FALSE],
                                     transition_covariates)
    covariate_rows <- matrix(NA_real_, length(rows), ncol(started),
                             dimnames = list(NULL, colnames(started)))
    covariate_rows[starting, ] <- started
  }
  reported <- .lta_ct_design(x, codes, layout, unit_of_row, times[rows], covariate_rows)
  reported$rows <- rows
  reported$units <- units
  if (!is.null(covariate_rows)) {
    started <- reported$covariates[reported$patterns$z, , drop = FALSE]
    if (qr(cbind(1, started))$rank < ncol(started) + 1L) {
      stop(errorCondition(paste(
        "The transition covariates are constant or collinear over the",
        "observations that start a gap, so their effects on the intensities",
        "are not identified."), class = "latents_bad_covariate", call = NULL))
    }
  }
  # The search runs on standardised covariates, so that its steps and its
  # bounds do not depend on a covariate's unit; the estimates are put back
  # on the covariates' own scale when the fit is assembled.
  design <- reported
  design$covariates <- sweep(reported$covariates, 2L, reported$scales, "/")
  spec <- .lta_ct_spec(measurement$continuous, categorical,
                       measurement$n_categories %||% integer(0), n_profiles,
                       variance_model, colnames(covariate_rows) %||% character(0),
                       min_variance, min_probability)
  distinct_rows <- if (is.null(codes)) nrow(unique(x)) else nrow(unique(cbind(x, codes)))
  if (n_profiles > distinct_rows) {
    stop(errorCondition("n_profiles cannot exceed the number of distinct observed indicator rows.",
        class = "latents_unidentified", call = NULL))
  }
  .latents_local_seed(seed)
  # A replicate of a fit (replicate weights, a bootstrap sample, a Monte
  # Carlo draw) has one start, the fit's estimates in this fit's coordinates
  # (R/replicate-weights.R).
  warm <- .lta_ct_replicate_start(spec, design, measurement$encoded$levels)
  if (!is.null(warm)) n_starts <- 1L
  initial <- .latents_prepare_starts(n_starts, function(start_index) {
    if (!is.null(warm)) return(warm)
    start <- .multilpa_transition_initialize(
      x, unit_of_row, n_profiles, 1L, variance_model, min_variance, start_index,
      "diagonal", codes, measurement$n_categories, min_probability)
    .lta_ct_start(start, spec, design)
  })
  n_observed <- .latents_observed_values(x, codes)
  context <- list(
    design = design, reported_design = reported, spec = spec, max_iter = max_iter,
    tol = max(tol, .lta_ct_search_tolerance()), requested_tol = tol,
    n_observed = n_observed, n_starts = n_starts, screen = NULL,
    select_start = select_start, structure = NULL, call = call, vars = vars,
    id = id, time = time, time_values = time_values, groups = groups,
    informative = informative, missing = missing,
    levels = measurement$encoded$levels,
    transition_covariates = transition_covariates, row_names = rownames(data))
  .lta_plan(context, initial, .lta_ct_run_start, .lta_ct_finalise,
            c("design", "spec", "max_iter", "tol", "n_observed"),
            n_observed = n_observed)
}

#' Which rows observe at least one indicator
#' @param x Rows by continuous indicators.
#' @param codes Rows by categorical indicators, or `NULL`.
#' @return One logical per row.
#' @noRd
.lta_observed_rows <- function(x, codes) {
  rowSums(!is.na(x)) + (if (is.null(codes)) 0L else rowSums(!is.na(codes))) > 0L
}

#' The EM stopping step, per observed value, while starts are compared
#' @return `1e-8`; the selected start is then finished to a zero score.
#' @noRd
.lta_ct_search_tolerance <- function() 1e-8

#' Run one continuous-time start
#' @param start_index Original start index.
#' @param initial Starting values.
#' @param pause,resume Unused: these fits are not screened.
#' @param context Forced inputs from setup.
#' @return One start attempt.
#' @noRd
.lta_ct_run_start <- function(start_index, initial, pause = Inf, resume = NULL,
                              context) {
  .lta_ct_em(initial, context$design, context$spec, context$max_iter,
             tolerance = context$tol * max(1, context$n_observed))
}

#' The intensity matrix at the covariates' means
#' @param theta Packed parameters.
#' @param spec From `.lta_ct_spec()`.
#' @return The profiles-by-profiles intensity matrix.
#' @noRd
.lta_ct_baseline_generator <- function(theta, spec) {
  .lta_ct_generator(.lta_ct_unpack(theta, spec)$intensity[, 1L], spec$n_profiles)
}

#' Assemble the fitted continuous-time transition model
#' @param starts The shared start-selection result.
#' @param context Evaluated setup inputs.
#' @return A `multilpa_ct_lta` fit.
#' @noRd
.lta_ct_finalise <- function(starts, context) {
  design <- context$design
  reported <- context$reported_design
  spec <- context$spec
  layout <- design$layout
  groups <- context$groups
  n_profiles <- spec$n_profiles
  attempts <- starts$attempts
  valid <- starts$valid
  best <- attempts[[starts$best_start]]
  estimated <- context$max_iter > 0L
  finished <- if (estimated) {
    .lta_ct_finish(best$theta, design, spec, max_iter = context$max_iter)
  } else {
    list(theta = best$theta, at = .lta_ct_evaluate(best$theta, design, spec),
         information = NULL, on_bound = rep(FALSE, length(best$theta)),
         iterations = 0L, steps = 0L, status = NA_integer_, max_score = NA_real_)
  }
  blocks <- .lta_ct_blocks(spec)
  n_moves <- nrow(spec$moves)
  # From the standardised covariates to their own scale: an effect per unit
  # of a covariate is the effect per standard deviation over the deviation.
  # The scores and the information change with it by the chain rule.
  unit <- rep(1, blocks$n)
  unit[blocks$intensity[-seq_len(n_moves)]] <- rep(1 / reported$scales, each = n_moves)
  theta <- stats::setNames(finished$theta * unit, .lta_ct_names(spec, context$levels))
  at <- finished$at
  information <- if (!is.null(finished$information)) {
    finished$information / outer(unit, unit)
  }
  unit_scores <- sweep(at$unit_scores, 2L, unit, "/")
  parameters <- .lta_ct_unpack(theta, spec)
  profile_names <- paste0("profile_", seq_len(n_profiles))
  dimnames(parameters$means) <- dimnames(parameters$variances) <-
    list(profile_names, spec$continuous)
  parameters$response_probabilities <- stats::setNames(
    lapply(seq_along(spec$categorical), function(item) {
      structure(parameters$response_probabilities[[item]],
                dimnames = list(profile_names, context$levels[[item]]))
    }), spec$categorical)
  generator <- .lta_ct_baseline_generator(theta, spec)
  dimnames(generator) <- list(profile_names, profile_names)
  # The units that were fitted are classified; a unit with no observed
  # indicator is not.
  n_rows <- length(groups$index)
  subject_posteriors <- matrix(NA_real_, n_rows, n_profiles,
                               dimnames = list(context$row_names, profile_names))
  subject_posteriors[reported$rows, ] <- at$posterior
  subject_profiles <- rep(NA_integer_, n_rows)
  subject_profiles[reported$rows] <- max.col(at$posterior, ties.method = "first")
  informative <- context$informative
  n_informative <- sum(informative)
  group_sample_size <- length(reported$units)
  log_likelihood <- at$log_likelihood
  n_parameters <- length(theta)
  log_rate <- parameters$intensity[, 1L]
  # A move that the data give no sign of has an intensity at its lower
  # bound; one too fast to be timed by these gaps is at its upper bound.
  intensity_boundary <- any(log_rate <= log(1e-6) - log(design$median_gap) |
                              log_rate >= log(1e3) - log(design$median_gap))
  # A probability whose share of the room above `min_probability` is gone.
  shares <- unlist(lapply(c(list(matrix(parameters$initial, 1L)),
                            parameters$response_probabilities), function(probabilities) {
    .lta_ct_shares(probabilities, spec$min_probability)$share
  }))
  probability_boundary <- any(shares <= 1e-6)
  variance_boundary <- spec$min_variance > 0 && length(spec$continuous) > 0L &&
    any(parameters$variances <= 2 * spec$min_variance)
  slope_boundary <- any(finished$on_bound[blocks$intensity[-seq_len(n_moves)]])
  # Starting values that were not estimated are on no boundary of a fit.
  intensity_boundary <- estimated && intensity_boundary
  probability_boundary <- estimated && probability_boundary
  variance_boundary <- estimated && variance_boundary
  at_bound <- intensity_boundary || probability_boundary || variance_boundary ||
    any(finished$on_bound)
  singular <- estimated && !at_bound && is.null(finished$information)
  # The projected score is zero at the estimates, and the search ended of
  # its own accord. A search that L-BFGS-B abandoned (its statuses 51 and
  # 52) or that ran out of iterations has converged only where the Newton
  # steps that followed left a score that is zero to their own accuracy.
  converged <- estimated && .lta_ct_converged(finished$status, finished$max_score)
  start_table <- do.call(rbind, lapply(seq_along(attempts), function(start_index) {
    attempt <- attempts[[start_index]]
    ok <- valid[start_index]
    data.frame(start = start_index, log_likelihood = starts$scores[start_index],
               converged = if (ok) attempt$converged else FALSE,
               iterations = if (ok) attempt$iterations else NA_integer_,
               error = if (ok) NA_character_ else attempt$error,
               selected = start_index == starts$best_start)
  }))
  replication_tolerance <- .latents_replication_tolerance(context$n_observed)
  result <- structure(list(
    call = context$call, vars = context$vars, spec = spec, design = reported,
    categorical = spec$categorical, categorical_levels = stats::setNames(
      context$levels %||% list(), spec$categorical),
    continuous = spec$continuous, id = context$id, time = context$time,
    time_model = "continuous", time_values = context$time_values,
    transition_covariates = context$transition_covariates,
    covariate_means = stats::setNames(reported$centres, spec$covariates),
    covariate_scales = stats::setNames(reported$scales, spec$covariates),
    group_ids = groups$ids, group_values = groups$values,
    group_index = groups$index, n_groups = groups$n,
    n_observations = n_rows, n_informative = n_informative,
    informative = informative, n_informative_groups = group_sample_size,
    drop_empty = TRUE, n_occasions = layout$n_occasions,
    sequence_lengths = stats::setNames(groups$sizes, groups$ids),
    median_gap = design$median_gap, missing = context$missing,
    n_profiles = n_profiles, coefficients = theta, means = parameters$means,
    variances = parameters$variances,
    response_probabilities = parameters$response_probabilities,
    initial_probabilities = stats::setNames(parameters$initial, profile_names),
    intensities = generator,
    transition_counts = structure(at$moves,
                                  dimnames = list(profile_names, profile_names)),
    subject_posteriors = subject_posteriors, subject_profiles = subject_profiles,
    information = information, unit_scores = unit_scores,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(group_sample_size) * n_parameters,
    bic_individual = -2 * log_likelihood + log(n_informative) * n_parameters,
    group_sample_size = group_sample_size, converged = converged,
    iterations = best$iterations + finished$iterations,
    log_likelihood_history = c(best$history, log_likelihood),
    newton_steps = finished$steps, max_score = finished$max_score,
    search_status = finished$status,
    starts = start_table, best_start = starts$best_start,
    n_failed_starts = sum(!valid),
    boundary = at_bound || singular, intensity_boundary = intensity_boundary,
    probability_boundary = probability_boundary,
    variance_boundary = variance_boundary, singular_information = singular,
    n_best_replicated = sum(valid & abs(starts$scores - best$expectation$log_likelihood) <=
                              replication_tolerance),
    replication_tolerance = replication_tolerance,
    n_starts = as.integer(context$n_starts), select_start = context$select_start,
    max_iter = as.integer(context$max_iter), tol = context$requested_tol,
    min_probability = spec$min_probability), class = "multilpa_ct_lta")
  if (any(!valid)) {
    warning(warningCondition(sprintf(
      paste("%d of %d starts failed; read their messages with",
            "get_results(fit, \"starts\")."), sum(!valid), length(attempts)),
      class = "latents_failed_starts", call = NULL))
  }
  if (estimated && !converged) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: the largest derivative of the log likelihood",
      "at the reported estimates is %.2g%s. Increase max_iter and inspect",
      "get_results(fit, \"starts\")."), finished$max_score,
      if (finished$status %in% c(51L, 52L)) {
        sprintf(", and the search stopped on an error (L-BFGS-B status %d)",
                finished$status)
      } else ""),
      class = "latents_unconverged", call = NULL))
  }
  if (intensity_boundary) {
    warning(warningCondition(paste(
      "A transition intensity is at its numerical bound: a move the data show",
      "no sign of (an intensity of zero), or one too fast for these gaps to",
      "time. Wald inference is withheld."),
      class = "latents_boundary", call = NULL))
  } else if (probability_boundary) {
    warning(warningCondition(sprintf(paste(
      "An initial or response probability is at its lower bound",
      "`min_probability` (%g); Wald inference is withheld."),
      spec$min_probability), class = "latents_boundary", call = NULL))
  } else if (variance_boundary) {
    warning(warningCondition(paste(
      "A variance is at its lower bound `min_variance`: a profile sits on one",
      "value of an indicator. Wald inference is withheld;",
      "`variance_model = \"equal\"` gives the profiles one variance."),
      class = "latents_boundary", call = NULL))
  } else if (estimated && slope_boundary) {
    warning(warningCondition(paste(
      "The effect of a covariate on an intensity is at its numerical bound: an",
      "intensity that is zero or unbounded at some values of the covariate.",
      "Wald inference is withheld."), class = "latents_boundary", call = NULL))
  } else if (estimated && any(finished$on_bound)) {
    warning(warningCondition(paste(
      "A parameter is at a bound of the search; Wald inference is withheld."),
      class = "latents_boundary", call = NULL))
  } else if (singular) {
    warning(warningCondition(paste(
      "The observed information is not positive definite: a parameter is not",
      "determined by these data, and standard errors are withheld."),
      class = "latents_boundary", call = NULL))
  }
  result
}

#' The hidden Markov chain of a continuous-time fit, by unit and occasion
#' @param fit A `multilpa_ct_lta` fit.
#' @return The chain in the layout of `.lta_chain()`, of the units that were
#'   fitted (a unit with no observed indicator is in no chain): each step's
#'   transition matrix is the exponential of the intensity matrix over the
#'   step's gap.
#' @noRd
.lta_ct_chain <- function(fit) {
  design <- fit$design
  spec <- fit$spec
  layout <- design$layout
  n_profiles <- spec$n_profiles
  n_units <- design$n_units
  parameters <- .lta_ct_unpack(unname(fit$coefficients), spec)
  emission <- .multilpa_sequence_emission(.lta_ct_log_density(parameters, design),
                                          layout, validate = FALSE)
  log_probabilities <- .lta_ct_log_probabilities(.lta_ct_transitions(
    parameters$intensity, design, n_profiles, derivatives = FALSE)$probabilities)$log
  log_transition <- lapply(seq_len(layout$n_occasions - 1L), function(step) {
    # Past a unit's last occasion the pattern is a placeholder: the
    # recursions hold the unit where it was.
    pattern <- design$interval_pattern[, step]
    pattern[is.na(pattern)] <- 1L
    array(log_probabilities[pattern, ], c(n_units, n_profiles, n_profiles))
  })
  # The chain is that of the units that were fitted, and its rows theirs.
  list(layout = layout, emission = emission$log_density, offset = emission$offset,
       log_initial = list(matrix(log(parameters$initial), n_units, n_profiles,
                                 byrow = TRUE)),
       log_transition = list(log_transition),
       log_prior = matrix(0, n_units, 1L),
       profile_of_state = seq_len(n_profiles), n_profiles = n_profiles,
       group_values = fit$group_values[design$units],
       group_index = design$group_index,
       time_values = fit$time_values[design$rows], known = FALSE)
}
