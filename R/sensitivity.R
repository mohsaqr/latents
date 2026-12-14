utils::globalVariables(c("seed", "status"))

# Hennig's (2007) thresholds: a class whose Jaccard with its best match in a
# resample is at most 0.5 has dissolved there; above 0.75 it was recovered.
.latents_dissolution <- 0.5
.latents_recovery <- 0.75

#' Refit a model from several random seeds and check whether it reaches the same
#' solution
#'
#' @description
#' `sensitivity()` refits a fitted mixture model from several random seeds
#' and reports whether the refits reach the same solution. Mixture-model
#' estimation can converge to different local maxima, yielding different
#' class assignments for the same data and model specification, so a
#' solution that only one seed finds should not be interpreted.
#' With `resample = "bootstrap"` it instead refits the model to bootstrap
#' resamples of the data and reports, for each class, how often the class is
#' found again (Hennig 2007).
#'
#' Each seed gives one refit of the same model to the same data. The
#' function records the refit's log likelihood, whether it converged and how
#' many iterations it took, and compares its class assignments with those of
#' the reference fit, after aligning the class labels. Log likelihoods
#' within `tolerance` of each other are grouped as one optimum, so the table
#' shows how many seeds reached the best one and whether those that did
#' assign the same observations to the same classes.
#'
#' @section Interpretation:
#' Consistent results across converged refits support numerical
#' reproducibility, but do not guarantee a global maximum or establish the
#' validity of the model. Similar likelihood values alone do not imply
#' identical parameter estimates. The analysis assesses sensitivity to
#' initialisation, rather than uncertainty arising from sampling or model
#' selection. `resample = "bootstrap"` addresses sampling: a class that
#' dissolves in many resamples is not supported by the data, however well
#' the seeds replicate it.
#'
#' @section Bootstrap stability:
#' With `resample = "bootstrap"`, each of `iter` resamples draws the units
#' (observations, or groups of a multilevel fit) with replacement, keeps each
#' drawn unit once, and refits the model to them with the reference fit's
#' controls. Each refit therefore uses about 63% of the units
#' (\eqn{1 - (1 - 1/n)^n}); keeping a unit drawn twice only once stops
#' duplicated points from producing degenerate components, such as a class
#' of copies of one observation with zero variance (Hennig 2007). For every class of the reference fit, the Jaccard coefficient of
#' its members among the resampled observations with each class of the refit
#' is computed, and the largest is the class's stability in that resample
#' (Hennig 2007; the statistic of `fpc::clusterboot()` with
#' `multipleboot = FALSE`). Being a maximum over the refit's classes, it does
#' not depend on how the refit numbers them. A class is summarised over the
#' resamples that contain at least one of its members (Hennig's
#' \eqn{B^*}{B*}); `fpc::clusterboot()` instead counts a resample without any
#' member as a Jaccard of 0, which differs only for classes of a few
#' observations. Rows with no observed indicator are not scored. In a
#' multilevel fit the groups are resampled and the table describes the
#' individual-level classes. Hennig's guidance (in
#' `fpc::clusterboot()`): a class with a mean Jaccard below 0.6 should not be
#' trusted; between 0.6 and 0.75 it indicates a pattern whose membership is
#' doubtful; 0.75 or above marks a stable class and 0.85 or above a highly
#' stable one. The
#' resamples and each refit's seed are drawn from the session's random
#' number stream: call `set.seed()` first for a reproducible table, which
#' is then the same for any `cores`.
#'
#' The bootstrap refits profile and class fits, including [fmm()] fits.
#' Transition and growth fits, [fit_staged()] results, sampling-weighted fits
#' and fits with a noise component are refused with
#' `latents_unsupported_sensitivity`, and a reference fit that did not
#' converge with `latents_no_converge`. A resample is left out of the
#' summaries when its refit fails or does not converge, or when it lacks a
#' category of a categorical indicator (the refit would be a different
#' model); it is counted in `n_dropped` and in a
#' `latents_sensitivity_dropped` warning, and fewer than two usable resamples
#' raise `latents_bootstrap_failed`. The table describes the usable resamples
#' only: if refits fail more often where the classes are unstable, the mean
#' Jaccard overstates their stability, the more so the more are dropped.
#'
#' For a grid from [enumerate_lpa()] or [enumerate_lca()], every fitted
#' candidate is refitted to each resample with its own controls, and each
#' information criterion picks its minimum among the candidates whose refit
#' converged, as `summary()` of the grid does. The table has one row per
#' criterion and candidate: `criterion` and `convention` (as in the grid's
#' summary), `candidate`, `n_profiles`, `model`, `selected` (the number of
#' resamples in which the criterion picked the candidate), `selection_rate`
#' (its share of `n_resamples`), `reference` (whether the grid's own pick is
#' this candidate), `refit_rate` (the share of resamples in which the
#' candidate's refit converged), `n_resamples` (the resamples with at least
#' one converged candidate) and `n_dropped`. A candidate that often fails to
#' converge is picked less often for that reason alone: read `refit_rate`
#' with the shares; one `latents_unconverged` warning names such candidates. The refits use about 63% of the units, so criteria that
#' penalise by the sample size lean to fewer classes than on the full data.
#' Grids over group classes, transition, family and regression grids are
#' refused with `latents_unsupported_sensitivity`.
#'
#' @details
#' Replication across seeds complements replication across starts within one
#' fit. Each refit uses the reference fit's estimation controls unless
#' alternatives are supplied.
#'
#' A seed whose refit fails gives a row with `NA` estimates, and a
#' `latents_sensitivity_dropped` warning reports how many seeds failed.
#'
#' @param x The reference fit. Accepted:
#'   * a profile or class fit from [lpa()], [lca()], [multilpa()] or
#'     [multilca()] without membership covariates. A [fit_staged()] result
#'     varies the second-stage starts while holding its first-stage
#'     measurement solution fixed;
#'   * a transition fit from [lta()], which also needs `data`;
#'   * a growth mixture ([mixture_regression()] with `random`).
#'
#'   Refused with `latents_unsupported_sensitivity`: a membership-covariate
#'   fit, and a directly fitted model with measurement blocks held fixed
#'   (`fixed`), because its original free starting values are not retained.
#'   Refused with `latents_not_a_fit`: the other `multilpa()` families
#'   (additive, dispersion and cross-level) and a mixture regression without
#'   `random`.
#'
#'   With `resample = "bootstrap"`, also a grid from [enumerate_lpa()] or
#'   [enumerate_lca()] (see "Bootstrap stability").
#' @param data The data the model was fitted to, in its original row order.
#'   Optional for a profile or class fit and for a growth mixture, which
#'   carry the columns they were built from; required for an [lta()] fit
#'   (`latents_bad_argument` otherwise). Shared identifier and indicator
#'   columns are checked against the fit (`latents_bad_inference_data`).
#' @param seeds At least two distinct integer seeds accepted by `set.seed()`.
#'   Default `1:10`. Invalid values raise `latents_bad_argument`. Reusing the
#'   reference seed reproduces its initialisation when the other fitting
#'   controls are unchanged. Not used with `resample = "bootstrap"`
#'   (supplying it there raises `latents_bad_argument`).
#' @param n_starts Starts per refit. Defaults to the number the reference fit
#'   used.
#' @param max_iter,tol Passed to each refit. Default to the reference fit's
#'   (for a fit that does not record them, to the defaults of the function
#'   that fitted it).
#' @param tolerance Maximum log-likelihood difference for grouping refits.
#'   Each group is anchored at its highest log likelihood
#'   and spans no more than `tolerance`. Only converged refits receive an
#'   optimum index or a best flag. Defaults to the reference fit's
#'   replication tolerance, 1e-6 per observed value. Not used with
#'   `resample = "bootstrap"` (supplying it there raises
#'   `latents_bad_argument`).
#' @param cores Number of processor cores (default 1). The seeds are refitted
#'   in parallel, one seed per worker at a time, each refit on one core. Every
#'   refit sets its own seed, so the result is identical to `cores = 1`.
#'   Workers are forked processes on macOS and Linux, and a socket cluster on
#'   Windows, on macOS with Apple's Accelerate BLAS and, on Linux, in a
#'   session that holds much memory, as in [multilpa()];
#'   socket workers load the installed copy of the package. More cores than
#'   seeds are not used. With `resample = "bootstrap"` the resamples are
#'   spread over the workers in the same way.
#' @param resample `"seeds"` (the default) refits the data from each of
#'   `seeds`; `"bootstrap"` refits bootstrap resamples of the data (see
#'   "Bootstrap stability").
#' @param iter Number of bootstrap resamples, at least 2 (default 100). Used
#'   only with `resample = "bootstrap"`; supplying it with
#'   `resample = "seeds"` raises `latents_bad_argument`.
#' @return A `data.frame` of class `latents_sensitivity` (which `plot()`
#'   draws), one row per seed, in the order of `seeds`, with the columns
#'   \describe{
#'     \item{`seed`}{integer: the seed of the refit.}
#'     \item{`log_likelihood`}{numeric: the refit's maximised log
#'       likelihood.}
#'     \item{`converged`}{logical: whether the refit met its convergence
#'       criterion.}
#'     \item{`iterations`}{integer: the number of iterations the refit
#'       reports.}
#'     \item{`optimum`}{integer: 1 for the group of converged refits holding
#'       the highest log likelihood, 2 for the next lower group, and so on;
#'       `NA` for a refit that did not converge.}
#'     \item{`best`}{logical: whether the refit converged to optimum 1.}
#'     \item{`agreement`}{numeric, 0 to 1: the proportion of units given the
#'       same class as in the reference fit, after label matching. The units
#'       are the observations of a profile or class fit, the occasions of a
#'       transition fit (profiles matched on the measurement) and the
#'       persons of a growth mixture (classes matched by their posterior
#'       memberships of the fitted persons). For profile and transition
#'       models, only observations included in both fits under their
#'       `drop_empty` settings are compared.}
#'   }
#'   A failed refit has `NA` in every column except `seed`, and the call
#'   warns with `latents_sensitivity_dropped`. The reference fit itself is
#'   not a row of the table. Invalid arguments raise `latents_bad_argument`;
#'   see `x` and `data` for the other refusals.
#'
#'   With `resample = "bootstrap"`, a tidy `data.frame` (a `latents_table`
#'   that prints as a report) with one row per class of the reference fit:
#'   \describe{
#'     \item{`profile`}{the class (its name once the fit is labelled with
#'       [label_profiles()]).}
#'     \item{`mean_jaccard`}{numeric, 0 to 1: the mean over the usable
#'       resamples of the class's Jaccard with its best match in the refit.}
#'     \item{`jaccard_low`, `jaccard_high`}{the 2.5th and 97.5th
#'       percentiles of the class's Jaccard values across the usable
#'       resamples: the spread of the stability, not a confidence interval
#'       for `mean_jaccard`.}
#'     \item{`dissolution_rate`}{the share of the row's resamples in which
#'       the Jaccard is at most 0.5.}
#'     \item{`recovery_rate`}{the share of the row's resamples in which it
#'       exceeds 0.75.}
#'     \item{`n_resamples`}{integer: the resamples the row summarises, those
#'       with a usable refit that contain at least one member of the class.}
#'     \item{`n_dropped`}{integer: the resamples whose refit failed or did
#'       not converge, left out (the same on every row; see "Bootstrap
#'       stability" for the bias this introduces).}
#'   }
#'   `as.data.frame()` of either table returns a plain `data.frame`, and
#'   `summary()` is that of a data frame.
#'
#'   For the seed table, `plot()` accepts `main`
#'   and `subtitle` and returns a ggplot object showing each refit's
#'   log-likelihood difference from the best converged refit and its
#'   classification agreement with the reference fit. Unfinished
#'   refits are distinguished from converged maxima; if none converged, the
#'   highest observed log likelihood is the reference instead.
#' @references
#' Hennig, C. (2007). Cluster-wise assessment of cluster stability.
#' *Computational Statistics & Data Analysis, 52*(1), 258--271.
#' \doi{10.1016/j.csda.2006.11.025}
#' @seealso [enumerate_classes()] to vary the number of classes, and
#'   [parameter_inference()] for uncertainty about the parameters of a single
#'   solution.
#' @examples
#' set.seed(7)
#' example_data <- data.frame(
#'   school = rep(seq_len(12), each = 10),
#'   score_a = c(rnorm(60, -1.5), rnorm(60, 1.5)),
#'   score_b = c(rnorm(60, -1), rnorm(60, 1))
#' )
#' fit <- multilpa(example_data, c("score_a", "score_b"), "school",
#'                 n_profiles = 2, n_group_classes = 1, n_starts = 3, seed = 1)
#' sensitivity(fit, seeds = 1:3, n_starts = 3)
#'
#' # Growth mixtures are known for local solutions.
#' growth <- mixture_regression(score ~ wave, data = subset(growth_scores, student <= 60),
#'                              n_classes = 2, id = "student", class_level = "group",
#'                              random = ~ 1, n_starts = 1, seed = 1)
#' sensitivity(growth, seeds = 1:2)
#'
#' # Stability of each profile over bootstrap resamples.
#' set.seed(1)
#' sensitivity(fit, resample = "bootstrap", iter = 5, n_starts = 2)
#' @export
sensitivity <- function(x, data = NULL, seeds = 1:10, n_starts = NULL,
                        max_iter = NULL, tol = NULL, tolerance = NULL,
                        cores = 1L, resample = c("seeds", "bootstrap"),
                        iter = 100L) {
  .latents_known_unsupported(x, "sensitivity")
  cores <- .latents_check_cores(cores)
  resample <- match.arg(resample)
  # Named families first: a covariate fit is class `multilpa`, so the general
  # path below would accept it and then refit it as the wrong model.
  if (inherits(x, "multilpa_covariates")) {
    stop(errorCondition(paste(
      "Seed sensitivity is not implemented for membership-covariate fits:",
      "refitting this family needs arguments the shared refit does not carry."),
      class = "latents_unsupported_sensitivity", call = NULL))
  }
  # A grid is taken only by the bootstrap, which refits every candidate.
  grid <- identical(resample, "bootstrap") && inherits(x, .latents_enumeration_classes)
  if (!grid) {
    .latents_require_fit(x, substitute(x),
                         c("multilpa", "multilpa_transitions", "multilpa_lta",
                           "latents_growth_mixture"),
                         "a fitted profile, class, transition or growth mixture model")
  }
  .latents_require(
    "`n_starts` must be a single positive whole number, or NULL" =
      is.null(n_starts) || (is.numeric(n_starts) && length(n_starts) == 1L &&
        is.finite(n_starts) && n_starts >= 1 &&
        n_starts == floor(n_starts) && n_starts <= .Machine$integer.max),
    # Checked here, not left to each refit: a refit's refusal is caught and
    # recorded as that seed's failure, so a mistyped control would come back
    # as a table of NA rows and a warning instead of an error.
    "`max_iter` must be a single non-negative whole number, or NULL" =
      is.null(max_iter) || (is.numeric(max_iter) && length(max_iter) == 1L &&
        is.finite(max_iter) && max_iter >= 0 && max_iter == floor(max_iter) &&
        max_iter <= .Machine$integer.max),
    "`tol` must be a single positive number, or NULL" =
      is.null(tol) || (is.numeric(tol) && length(tol) == 1L &&
                         is.finite(tol) && tol > 0),
    "`tolerance` must be a single positive number, or NULL" =
      is.null(tolerance) || (is.numeric(tolerance) && length(tolerance) == 1L &&
                               is.finite(tolerance) && tolerance > 0))
  if (identical(resample, "bootstrap")) {
    # The seed controls mean nothing to a bootstrap: a caller who gives one
    # expects it to act, so it is refused rather than ignored.
    unused <- c(seeds = !missing(seeds), tolerance = !is.null(tolerance))
    if (any(unused)) {
      stop(errorCondition(sprintf(paste(
        "`%s` is not used with `resample = \"bootstrap\"`: the resamples are",
        "drawn from the random number stream (call set.seed() first)."),
        names(unused)[unused][[1L]]),
        class = "latents_bad_argument", call = NULL))
    }
    .latents_require(
      "`iter` must be a single whole number of at least 2" =
        is.numeric(iter) && length(iter) == 1L && is.finite(iter) &&
          iter >= 2 && iter == floor(iter) && iter <= .Machine$integer.max)
    resampler <- if (grid) .sensitivity_bootstrap_grid else .sensitivity_bootstrap
    return(resampler(x, data, as.integer(iter), n_starts, max_iter, tol, cores))
  }
  if (!missing(iter)) {
    stop(errorCondition(paste(
      "`iter` is used only with `resample = \"bootstrap\"`; seed sensitivity",
      "refits once per seed."),
      class = "latents_bad_argument", call = NULL))
  }
  if (length(seeds) < 2L || !all(.multilpa_is_seed(seeds)) ||
      anyDuplicated(seeds) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`seeds` must be at least two distinct whole numbers between -%d and %d,",
      "the seeds set.seed() accepts."),
      .Machine$integer.max, .Machine$integer.max),
      class = "latents_bad_argument", call = NULL))
  }
  family <- if (inherits(x, "latents_growth_mixture")) {
    .sensitivity_growth(x, data, n_starts, max_iter, tol)
  } else if (inherits(x, c("multilpa_transitions", "multilpa_lta"))) {
    .sensitivity_transitions(x, data, n_starts, max_iter, tol)
  } else {
    .sensitivity_profiles(x, data, n_starts, max_iter, tol)
  }

  # Seeds, not starts, are spread over the workers: every family refits this
  # way (a growth mixture's refit takes no `cores`), each refit seeds itself,
  # and the results come back in the order of `seeds` whoever ran them.
  refits <- .latents_map_candidates(seeds, function(seed) {
    tryCatch(family$refit(seed), error = function(condition) condition)
  }, cores)
  failed <- vapply(refits, inherits, logical(1), "condition")
  if (any(failed)) {
    warning(warningCondition(
      sprintf("%d of %d seeds did not produce a fit; their rows are NA. First reason: %s",
              sum(failed), length(seeds),
              conditionMessage(refits[[which(failed)[1L]]])),
      class = "latents_sensitivity_dropped", call = NULL))
  }
  likelihood <- vapply(refits, function(fit)
    if (inherits(fit, "condition")) NA_real_ else fit$log_likelihood, numeric(1))
  converged <- vapply(refits, function(fit)
    if (inherits(fit, "condition")) NA else isTRUE(fit$converged), logical(1))
  iterations <- vapply(refits, function(fit)
    if (inherits(fit, "condition")) NA_integer_ else as.integer(fit$iterations),
    integer(1))
  agreement <- vapply(refits, function(fit) {
    if (inherits(fit, "condition")) NA_real_ else family$agreement(fit)
  }, numeric(1))
  tolerance <- tolerance %||% family$tolerance
  optimum <- .multilpa_optimum_index(
    ifelse(converged %in% TRUE, likelihood, NA_real_), tolerance)

  result <- data.frame(
    seed = as.integer(seeds),
    log_likelihood = likelihood,
    converged = converged,
    iterations = iterations,
    optimum = optimum,
    best = !is.na(optimum) & optimum == 1L,
    agreement = agreement,
    row.names = NULL, stringsAsFactors = FALSE)
  # Still a data frame: the class adds plot(), and the tolerance the
  # optimum index used is kept for it.
  attr(result, "tolerance") <- tolerance
  class(result) <- c("latents_sensitivity", "data.frame")
  result
}

#' @noRd
#' @export
as.data.frame.latents_sensitivity <-function(x, row.names = NULL, optional = FALSE, ...) {
  attr(x, "tolerance") <- NULL
  class(x) <- "data.frame"
  x
}

#' @noRd
#' @export
plot.latents_sensitivity <-function(x, main = NULL, subtitle = NULL, ...) {
  .gg_require()
  table <- as.data.frame(x)
  fitted <- is.finite(table$log_likelihood)
  if (!any(fitted)) {
    stop(errorCondition("No refit succeeded, so there is nothing to plot.",
                        class = c("latents_nothing_to_plot", "latents_bad_argument"),
                        call = NULL))
  }
  converged <- fitted & table$converged %in% TRUE
  tolerance <- attr(x, "tolerance") %||% 0
  best <- max(table$log_likelihood[if (any(converged)) converged else fitted])
  reached <- converged & abs(table$log_likelihood - best) <= tolerance
  status <- ifelse(!fitted, "failed",
                   ifelse(!converged, "unfinished",
                           ifelse(reached, "best maximum", "a lower maximum")))
  status <- factor(status, levels = c("best maximum", "a lower maximum", "unfinished", "failed"))
  seed <- factor(table$seed, levels = unique(table$seed))
  likelihood_panel <- if (any(converged)) "Log likelihood below the best converged refit" else
    "Log likelihood below the highest observed value"
  frame <- rbind(
    data.frame(seed = seed, status = status, panel = likelihood_panel,
               value = best - table$log_likelihood),
    data.frame(seed = seed, status = status, panel = "Agreement with the reference fit",
               value = table$agreement))
  frame$panel <- factor(frame$panel, levels = c(likelihood_panel,
                                                "Agreement with the reference fit"))
  frame <- frame[!is.na(frame$value), , drop = FALSE]
  # A failed refit has no value to draw; it keeps its place on the seed axis
  # (the scale does not drop it) and is named in the caption.
  failed_seeds <- table$seed[!fitted]
  unfinished_seeds <- table$seed[fitted & !converged]
  main <- main %||% if (any(converged)) {
    sprintf("%d of %d seeds reached the best converged maximum", sum(reached), nrow(table))
  } else "No seed converged: finite refits are unfinished"
  subtitle <- subtitle %||% paste(
    "Each seed refits the model; the top panel compares its log likelihood",
    "with the reference named on that panel, the bottom its classification agreement.")
  colours <- c("best maximum" = .gg_okabe_ito[[3L]], "a lower maximum" = .gg_okabe_ito[[5L]],
               "unfinished" = .gg_okabe_ito[[2L]],
               "failed" = .gg_reserved_grey)
  shapes <- c("best maximum" = 21L, "a lower maximum" = 24L, "unfinished" = 23L, "failed" = 4L)
  plot <- ggplot2::ggplot(frame, ggplot2::aes(seed, value, colour = status, fill = status,
                                              shape = status)) +
    # show.legend = TRUE draws the key of a status with no point, such as
    # "failed", whose refits have no value; drop = FALSE alone keeps only its label.
    ggplot2::geom_point(size = 2.6, stroke = 0.6, show.legend = TRUE) +
    ggplot2::facet_wrap(~panel, ncol = 1L, scales = "free_y") +
    ggplot2::scale_colour_manual(values = colours, drop = FALSE, name = NULL) +
    ggplot2::scale_fill_manual(values = colours, drop = FALSE, name = NULL) +
    ggplot2::scale_shape_manual(values = shapes, drop = FALSE, name = NULL) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(title = main, subtitle = subtitle, x = "Seed", y = NULL,
                  caption = paste(c(
                    if (any(converged)) sprintf(
                      "Only converged refits within %.3g of the best converged log likelihood count as reaching its maximum.",
                      tolerance),
                    if (length(unfinished_seeds) > 0L) sprintf(
                      "Refit unfinished for seed%s %s; its finite values are shown, not counted as maxima.",
                      if (length(unfinished_seeds) > 1L) "s" else "",
                      paste(unfinished_seeds, collapse = ", ")),
                    if (length(failed_seeds) > 0L) sprintf(
                      "Refit failed (no value to draw) for seed%s %s.",
                      if (length(failed_seeds) > 1L) "s" else "",
                      paste(failed_seeds, collapse = ", "))), collapse = "\n")) +
    .gg_theme() +
    ggplot2::theme(legend.position = "bottom")
  plot
}

#' How sensitivity() refits a profile model and compares its assignments
#' @return A list with `refit` (a function of a seed), `agreement` (a
#'   function of a refit) and `tolerance`.
#' @noRd
.sensitivity_profiles <- function(x, data, n_starts, max_iter, tol) {
  if (length(x$fixed %||% character()) > 0L && !isTRUE(x$staged)) {
    stop(errorCondition(paste(
      "Seed sensitivity for a directly fixed fit cannot replay its original",
      "free starting values. Use a joint fit or a fit_staged() result, whose",
      "conditional second-stage search can be repeated."),
      class = "latents_unsupported_sensitivity", call = NULL))
  }
  frame <- .multilpa_resolve_data(x, data)
  .multilpa_check_row_count(x, frame)
  .multilpa_check_alignment(x, frame)
  shared <- .multilpa_refit_arguments(x)
  if (isTRUE(x$staged)) {
    shared$start <- .multilpa_stage_start(x)
    shared$fixed <- x$fixed
  }
  shared$n_starts <- as.integer(n_starts %||% x$n_starts %||% max(nrow(x$starts), 1L))
  controls <- .latents_refit_controls(x, n_starts = shared$n_starts)
  shared$n_screen <- controls$n_screen
  shared$screen_iter <- controls$screen_iter
  shared$max_iter <- max_iter %||% x$max_iter %||% 1000L
  shared$tol <- tol %||% x$tol %||% 1e-8
  refit_data <- function(resampled, seed) {
    do.call(.latents_refit_estimator(x), c(list(data = resampled), shared, list(seed = seed)))
  }
  list(
    refit = function(seed) refit_data(frame, seed),
    refit_data = refit_data,
    frame = frame,
    agreement = function(fit) {
      included <- .multilpa_informative_rows(x) & .multilpa_informative_rows(fit)
      mean(.multilpa_align_labels(fit, x)$subject_profiles[included] ==
             x$subject_profiles[included])
    },
    tolerance = x$replication_tolerance %||% 1e-4)
}

#' How sensitivity() refits a transition model and compares its assignments
#'
#' Each occasion's modal profile is compared, after the refit's profiles are
#' matched to the reference's on the measurement (`.lta_profile_signature()`).
#' @noRd
.sensitivity_transitions <- function(x, data, n_starts, max_iter, tol) {
  if (is.null(data)) {
    stop(errorCondition(paste(
      "Seed sensitivity for a transition model needs `data`, the frame it was",
      "fitted to: each refit keeps the persons' occasions and covariates."),
      class = "latents_bad_argument", call = NULL))
  }
  .lta_check_data(x, data)
  modal <- function(fit) {
    if (inherits(fit, "multilpa_lta")) {
      max.col(fit$expectation$subject_posteriors, ties.method = "first")
    } else fit$subject_profiles
  }
  reference <- modal(x)
  starts <- as.integer(n_starts %||% x$n_starts %||% max(nrow(x$starts), 1L))
  list(
    # The reference fit's own controls, as for a profile fit: with lta()'s
    # defaults hard-coded instead, a fit made with another `tol` or
    # `max_iter` did not reproduce under its own seed (INF-4). lta() fits
    # record both; the defaults of lta() remain for one that does not.
    refit = function(seed) {
      .lta_refit(x, data, starts, max_iter %||% x$max_iter %||% 5000L,
                 tol %||% x$tol %||% 1e-10, seed = seed)
    },
    agreement = function(fit) {
      order <- .multilpa_match_order(.lta_profile_signature(x, x),
                                     .lta_profile_signature(fit, x))
      included <- .multilpa_informative_rows(x) & .multilpa_informative_rows(fit)
      mean(match(modal(fit)[included], order) == reference[included])
    },
    tolerance = x$replication_tolerance %||% 1e-4)
}

#' How sensitivity() refits a growth mixture and compares its assignments
#'
#' Persons' modal classes are compared after the refit's classes are matched
#' to the reference's by their posterior memberships of the fitted persons.
#' @noRd
.sensitivity_growth <- function(x, data, n_starts, max_iter, tol) {
  if (!is.null(data)) .trajectory_check_data(x, data)
  spec <- x$spec
  frame <- spec$model_data
  weight_column <- NULL
  if (.latents_is_weighted(x)) {
    weight_column <- ".latents_sensitivity_weight"
    frame[[weight_column]] <- spec$sampling_weights[spec$group_index]
  }
  arguments <- c(.growth_refit_arguments(x, weight_column),
                 list(n_starts = as.integer(n_starts %||% x$settings$n_starts),
                      max_iter = max_iter %||% x$settings$max_iter,
                      tol = tol %||% x$settings$tol))
  reference <- max.col(x$expectation$posterior, ties.method = "first")
  list(
    refit = function(seed) do.call(mixture_regression,
                                   c(list(data = frame), arguments, list(seed = seed))),
    agreement = function(fit) {
      matched <- .growth_match_classes(x, fit)
      mean(match(max.col(matched$posterior, ties.method = "first"), matched$order) ==
             reference)
    },
    tolerance = x$replication_tolerance %||% (1e-6 * (1 + abs(x$log_likelihood))))
}

#' Bootstrap stability of each class of a profile or class fit
#'
#' Hennig's (2007) clusterwise stability: each resample draws the units with
#' replacement and keeps each drawn unit once (`fpc::clusterboot()` with
#' `multipleboot = FALSE`), the model is refitted to those units, and each
#' reference class's Jaccard with its best match among the refit's classes
#' is recorded. Every resample and every refit seed is drawn before the
#' first refit, so a refit that consumes random numbers cannot shift the
#' resamples after it, and the table does not depend on `cores`.
#'
#' @param x The reference fit.
#' @param data The fitting data, or `NULL` for the fit's own.
#' @param iter Number of resamples.
#' @param n_starts,max_iter,tol Refit controls, `NULL` for the fit's own.
#' @param cores Workers for the refits.
#' @return A `latents_table`, one row per reference class.
#' @noRd
.sensitivity_bootstrap <- function(x, data, iter, n_starts, max_iter, tol, cores) {
  replicates <- .sensitivity_bootstrap_jaccard(x, data, iter, n_starts, max_iter,
                                               tol, cores)
  jaccard <- replicates$jaccard
  # Hennig's (2007, section 2) mean is over the resamples that contain at
  # least one member of the class (his B*): a class none of whose members was
  # drawn cannot be found again, so that resample says nothing about it. Such
  # a cell is NA in `jaccard`; each row is summarised over its own cells.
  summarise <- function(statistic) {
    vapply(seq_len(ncol(jaccard)), function(k) {
      present <- jaccard[!is.na(jaccard[, k]), k]
      if (length(present) == 0L) NA_real_ else statistic(present)
    }, numeric(1))
  }
  table <- data.frame(
    profile = seq_len(x$n_profiles),
    mean_jaccard = summarise(mean),
    # The spread of the per-resample values, not an interval for the mean.
    jaccard_low = summarise(function(values) stats::quantile(values, 0.025, names = FALSE)),
    jaccard_high = summarise(function(values) stats::quantile(values, 0.975, names = FALSE)),
    dissolution_rate = summarise(function(values) mean(values <= .latents_dissolution)),
    recovery_rate = summarise(function(values) mean(values > .latents_recovery)),
    n_resamples = as.integer(colSums(!is.na(jaccard))),
    n_dropped = replicates$iter - nrow(jaccard),
    row.names = NULL, stringsAsFactors = FALSE)
  column <- .latents_column
  .latents_table(
    .latents_relabel(table, x),
    title = sprintf("Profile stability over %d bootstrap resamples (Jaccard; Hennig 2007)",
                    replicates$iter),
    display = list(
      column("Profile", "profile", "integer"),
      column("Mean Jaccard", "mean_jaccard", "share"),
      column("Middle 95%", c("jaccard_low", "jaccard_high"), "ci", "mean_jaccard"),
      column("Dissolved", "dissolution_rate", "percent"),
      column("Recovered", "recovery_rate", "percent"),
      column("Resamples", "n_resamples", "integer"),
      column("Dropped", "n_dropped", "integer")))
}

#' The per-resample Jaccards of a bootstrap stability run
#'
#' @inheritParams .sensitivity_bootstrap
#' @param draws Optional list of drawn unit indices, one vector per resample
#'   (with repeats, as drawn), in place of drawing them: a comparison on
#'   given resamples. Its length replaces `iter`.
#' @return A list: `jaccard`, a usable-resamples by classes matrix; `iter`,
#'   the number of resamples drawn; `messages`, why each resample failed
#'   (`NA` for a usable one). Raises `latents_bootstrap_failed` below two
#'   usable resamples and warns `latents_sensitivity_dropped` for any failure.
#' @noRd
.sensitivity_bootstrap_jaccard <- function(x, data, iter, n_starts, max_iter, tol,
                                           cores, draws = NULL) {
  refuse <- function(what) {
    stop(errorCondition(sprintf(paste(
      "Bootstrap stability is implemented for profile and class fits;",
      "%s is not refitted on resamples here."), what),
      class = "latents_unsupported_sensitivity", call = NULL))
  }
  if (inherits(x, c("multilpa_transitions", "multilpa_lta"))) refuse("a transition fit")
  if (inherits(x, "latents_growth_mixture")) refuse("a growth mixture")
  if (isTRUE(x$staged)) refuse("a fit_staged() result, whose measurement is held,")
  # Resampling units with equal probability ignores the sampling design the
  # weights describe, so the resamples would not be draws of that population.
  if (.latents_is_weighted(x)) refuse("a sampling-weighted fit")
  # A noise component is not a class: an observation moving between a class
  # and the noise has no counterpart in Hennig's statistic.
  if (isTRUE(x$noise)) refuse("a fit with a noise component")
  if (!isTRUE(x$converged)) {
    stop(errorCondition(
      "The reference fit did not converge; assess its stability only once it has.",
      class = "latents_no_converge", call = NULL))
  }
  family <- .sensitivity_profiles(x, data, n_starts, max_iter, tol)
  rows_by_group <- split(seq_len(nrow(family$frame)), x$group_index)
  stopifnot("each unit of the fit has rows in the data" =
              length(rows_by_group) == x$n_groups)
  if (is.null(draws)) {
    draws <- lapply(seq_len(iter), function(i) {
      sample.int(x$n_groups, x$n_groups, replace = TRUE)
    })
  }
  refit_seeds <- sample.int(.Machine$integer.max, length(draws))
  reference <- x$subject_profiles
  scored <- .sensitivity_scored_rows(x)
  outcomes <- .latents_map_candidates(seq_along(draws), function(i) {
    units <- unique(draws[[i]])
    rows <- unlist(rows_by_group[units], use.names = FALSE)
    resampled <- .multilpa_resample_groups(family$frame, rows_by_group, x$id, units)
    fit <- tryCatch(family$refit_data(resampled, refit_seeds[[i]]),
                    error = function(condition) condition)
    if (inherits(fit, "condition")) return(conditionMessage(fit))
    if (!isTRUE(fit$converged)) return("the refit did not converge")
    # A resample that misses a rare category refits that indicator with one
    # category fewer: a different model, not a refit of this one (the rule of
    # the parameter bootstrap, R/bootstrap-inference.R).
    missed <- names(x$categorical_levels)[!vapply(names(x$categorical_levels), function(item) {
      identical(fit$categorical_levels[[item]], x$categorical_levels[[item]])
    }, logical(1))]
    if (length(missed) > 0L) {
      return(sprintf("the resample does not contain every category of %s",
                     paste(sprintf("\"%s\"", missed), collapse = ", ")))
    }
    included <- scored[rows] & .sensitivity_scored_rows(fit)
    members <- reference[rows][included]
    jaccard <- .latents_class_jaccard(members, fit$subject_profiles[included],
                                      x$n_profiles, fit$n_profiles)
    # No member of the class was drawn: the resample cannot recover it (B*).
    jaccard[tabulate(members, nbins = x$n_profiles) == 0L] <- NA_real_
    jaccard
  }, cores, on_lost = function(task, message) message)
  failed <- vapply(outcomes, is.character, logical(1))
  if (sum(!failed) < 2L) {
    stop(errorCondition(sprintf(
      "Only %d of %d resamples produced a usable refit; the first reason was: %s",
      sum(!failed), length(draws), outcomes[[which(failed)[1L]]]),
      class = "latents_bootstrap_failed", call = NULL))
  }
  if (any(failed)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d resamples did not produce a usable refit and are left out of",
      "the summaries, which describe the usable resamples only; if refits fail",
      "more often where the classes are unstable, the table overstates",
      "stability. First reason: %s"),
      sum(failed), length(draws), outcomes[[which(failed)[1L]]]),
      class = "latents_sensitivity_dropped", call = NULL))
  }
  list(jaccard = do.call(rbind, outcomes[!failed]), iter = length(draws),
       messages = vapply(outcomes, function(outcome) {
         if (is.character(outcome)) outcome else NA_character_
       }, character(1)))
}

#' Rows whose class assignment rests on data
#'
#' A row with no observed indicator is assigned by the class sizes alone; it
#' says nothing about whether a class is found again, under either
#' `drop_empty` convention, so it is never scored.
#' @param x A fitted profile or class model.
#' @return A logical vector, one per row of the fitting data.
#' @noRd
.sensitivity_scored_rows <- function(x) {
  n_rows <- NROW(x$subject_posteriors)
  (x$informative %||% rep(TRUE, n_rows)) & .multilpa_carrying_rows(x, n_rows)
}

#' Each reference class's Jaccard with its best match in another partition
#'
#' Hennig's (2007) clusterwise statistic on one resample: for reference class
#' `k`, the largest Jaccard `|A and B| / |A or B|` over the classes `B` of the
#' candidate partition, with 0/0 counted as 0 (`fpc::clujaccard(zerobyzero =
#' 0)`); a reference class with no member among the observations scores 0.
#' The two partitions describe the same observations in the same order.
#'
#' @param reference,candidate Integer class labels, one per observation.
#' @param n_reference,n_candidate Number of classes of each partition.
#' @return A numeric vector of length `n_reference`.
#' @noRd
.latents_class_jaccard <- function(reference, candidate, n_reference, n_candidate) {
  stopifnot("the partitions describe the same observations" =
              length(reference) == length(candidate),
            "every observation has a class in both partitions" =
              !anyNA(reference) && !anyNA(candidate))
  vapply(seq_len(n_reference), function(k) {
    in_reference <- reference == k
    max(c(0, vapply(seq_len(n_candidate), function(j) {
      in_candidate <- candidate == j
      both <- sum(in_reference & in_candidate)
      either <- sum(in_reference) + sum(in_candidate) - both
      if (either == 0L) 0 else both / either
    }, numeric(1))))
  }, numeric(1))
}

#' Number the distinct maxima a set of log likelihoods reached
#'
#' Sorted from the best downwards, each optimum is anchored at its best value,
#' and a new optimum begins at the first value more than `tolerance` below the
#' current anchor; that value becomes the next anchor. Every optimum therefore
#' spans at most `tolerance`, so two values more than `tolerance` apart are
#' never one optimum. Chaining from neighbour to neighbour did not have that
#' property: thirty values 0.9e-4 apart, spanning 2.6e-3, were one optimum at a
#' tolerance of 1e-4 (review 2026-10-26 round 2, INF2-5). The rule is the one
#' the equivalence harness uses (`seed_stability()`), read from the top.
#'
#' @param likelihood Maximised log likelihoods, possibly with `NA`.
#' @param tolerance How far below an optimum's best value a log likelihood may
#'   lie and still count as that optimum.
#' @return An integer vector the same length as `likelihood`; `1` is the best
#'   maximum, and a failed fit is `NA`.
#' @noRd
.multilpa_optimum_index <- function(likelihood, tolerance) {
  stopifnot(is.numeric(likelihood),
            length(tolerance) == 1L, is.finite(tolerance), tolerance > 0)
  index <- rep(NA_integer_, length(likelihood))
  observed <- which(!is.na(likelihood))
  if (length(observed) == 0L) return(index)
  ranked <- observed[order(likelihood[observed], decreasing = TRUE)]
  values <- likelihood[ranked]
  # The running state is (anchor, count); `accumulate` keeps the count each
  # value was given. Reduce() over nothing returns `init` bare, not in a list.
  if (length(values) == 1L) {
    index[ranked] <- 1L
    return(index)
  }
  counts <- Reduce(function(state, value) {
    if (state[[1L]] - value > tolerance) c(value, state[[2L]] + 1) else state
  }, values[-1L], init = c(values[[1L]], 1), accumulate = TRUE)
  index[ranked] <- as.integer(vapply(counts, `[[`, numeric(1), 2L))
  index
}
