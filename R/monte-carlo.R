# Monte Carlo studies: simulate many data sets from a population model, fit
# the analysis models to each, and summarise what the estimates, the standard
# errors, the tests and the information criteria do across the replications.
#
# The design follows Mplus MONTECARLO (User's Guide, chapter 12) and Latent
# GOLD's MCstudy and power options (Syntax Guide 6.1, section 7.4): a
# population is a fitted model (its estimates are the population values), the
# data sets are drawn by simulate(), and the analysis models are refitted by
# the same refit rules as the parametric bootstrap. The parameter table has
# Mplus's columns (average, standard deviation, average standard error, mean
# squared error, coverage, proportion significant); the selection table
# counts how often each analysis model has the lowest AIC, BIC and SABIC, and
# how often a likelihood-ratio test rejects a restricted model (Latent GOLD's
# power).
#
# Every replication has its own L'Ecuyer-CMRG stream (parallel::nextRNGStream()
# from one seed), assigned before the replication draws anything: a
# replication is the same whatever replications ran before it, and the study
# is the same on one core or many.

utils::globalVariables(c("population", "average", "parameter_label", "low", "high"))

#' Run a Monte Carlo study: simulate from a population model and refit
#'
#' @description
#' `monte_carlo()` simulates `reps` data sets of `n` units from a fitted model,
#' called the population, and refits one or more analysis models to each draw.
#' Researchers use it to check parameter recovery, standard error accuracy,
#' interval coverage, power, and model selection under a known data-generating
#' process. For example, an educational researcher might simulate 200 samples
#' of 400 students from a two-profile reading model to see whether the sample
#' size gives enough power for a class effect. For each parameter, the function
#' reports bias, standard deviation, mean squared error, average standard error
#' compared with that standard deviation, coverage of the intervals, and how
#' often each parameter is significant. That share is the power, or the Type I
#' error rate when the population value is zero. Across analysis models, it
#' reports how often each model has the lowest information criterion and, when
#' `lrt` is supplied, how often a likelihood-ratio test rejects a restricted
#' model, which is the power of that test.
#'
#' @section When to use it:
#' Use `monte_carlo()` when you want to test an estimator under a known
#' data-generating model, such as a latent profile, latent class, factor
#' mixture, transition, or regression mixture model. It answers questions about
#' sample size planning, statistical power, class enumeration, and whether an
#' information criterion or likelihood-ratio test recovers the true model.
#' Unlike a single fit on one sample, it repeats simulation and refitting
#' across many draws.
#'
#' @section How to ask for it:
#' Pass a fitted model as `population`, set `reps`, and optionally pass
#' `n_classes` for enumeration:
#'
#' ```
#' enumeration <- monte_carlo(fit, n = 150, reps = 10, n_classes = 1:3,
#'                            n_starts = 3, seed = 2)
#' ```
#'
#' The options are described under Arguments.
#'
#' @section Reading the result:
#' Use `as.data.frame()` for parameter recovery tables, [get_candidates()] for
#' per-replication model fit records, and [get_best()] for model selection
#' summaries. One row of `as.data.frame()` represents one model and parameter,
#' with `population`, `average`, `sd`, `se_average`, `se_ratio`, `bias`,
#' `relative_bias`, `mse`, `coverage`, `power`, `n_estimates`, `n_se`,
#' `n_tests`, `n_excluded`, and `aligned`. Compare `se_average` to `sd` to
#' judge standard error accuracy, check `coverage` against `level`, and read
#' `power` as the share of `n_tests` draws with `p < alpha`.
#'
#' `plot()` shows the average estimate of each parameter with one standard
#' deviation on either side, beside its population value.
#'
#' @section Requirements:
#' Each analysis model must use indicators simulated by the population model,
#' and all models must share the same indicators. `reps` must be at least `2`.
#' When `missing_pattern = "observed"`, `n` must be `NULL` and analysis models
#' must use `missing = "fiml"`. When `n` has several values, `n_classes` must
#' contain at least two numbers including the population's class count. Staged
#' fits, sampling designs (`strata`, `fpc`), and fixed parameters under another
#' class count are refused.
#'
#' @section Technical details:
#' A Monte Carlo study checks how an estimator behaves when the truth is known.
#' In each replication, `monte_carlo()` simulates a data set from the
#' population model's coefficients and refits each candidate model to those
#' same indicators.
#'
#' ## Population values and specifications
#'
#' The population values come directly from the population model's
#' coefficients, never re-estimated, including fixed or boundary values. To
#' test custom values as in Mplus `MODEL POPULATION`, fit the model with
#' `start` (see [starting_values()]) and `max_iter = 0`; its values serve as
#' the population while refits use their estimators' default iterations.
#'
#' Each analysis model is refitted under its own specification, including
#' covariance structure, constraints, fixed parameters (held at the fit's
#' values), sampling weights, centring, and scaling. A model with another
#' number of classes, a restriction or another covariance structure is studied
#' by fitting it once and passing it as `analysis`. Every analysis model must
#' use indicators that the population model simulates, and all of them must use
#' the same indicators. Staged fits, sampling designs (`strata`, `fpc`), and
#' fixed parameters under another class count are refused rather than swapped
#' to another estimator. For a transition model, a dataset with a different `n`
#' that lacks a design occasion is not refitted, because its transitions would
#' not be the population's.
#'
#' ## Class matching and alignment
#'
#' When an analysis model has the same number of classes and group classes as
#' the population, estimated classes are matched to true classes by exact
#' maximum agreement (Kuhn, 1955), with one vote per group for group classes. A
#' match is kept only when it is unique and no class is empty; otherwise the
#' replication is unmatched and excluded from parameter summaries.
#'
#' Renaming classes updates class-specific parameters such as means, variances,
#' probabilities, and transition logits against staying. Parameters coded
#' against a reference class (such as membership or initial-state logits
#' against the last class, regression coefficients, or ordinal locations)
#' change meaning under renamed classes, so they are excluded from that
#' replication and counted in `n_excluded`. Models with a different number of
#' classes or group classes have no population values, so only averages and
#' spreads are reported.
#'
#' ## Starts, failures, and tracking
#'
#' Under `starts = "population"`, the analysis model that is the population
#' model starts once from the population values in each replication, while
#' other models use random starts. A population model that is a continuous
#' factor mixture without covariates, a discrete-time transition model without
#' `random_logits`, or a profile or class model with covariates, direct
#' effects, a local dependence or ordinal, count or censored indicators does
#' not take the population values and also uses its own starts. Failed fits,
#' non-convergence, missing standard errors, boundary estimates, unmatched
#' classes, failed draws, and empty worker outputs are recorded in
#' [get_candidates()], with a reason for each replication left out of
#' something, and a warning reports how many replications were left out. Each
#' summary uses the replications that have that quantity (`n_estimates`,
#' `n_tests`).
#'
#' ## Mixture regressions and the models of the other engines
#'
#' `population` or an `analysis` model can also be one of these fits:
#'
#' * a [mixture_regression()] fit: a regression mixture, a growth mixture with
#'   normal or integrated random effects or with two parts, a survival mixture
#'   in continuous or discrete time, a joint model of a trajectory and a time
#'   to an event, or a regression with several outcomes;
#' * a profile, class, or regression fit with random effects of clusters
#'   (`random_membership`, a random intercept);
#' * an [fmm()] fit with categorical indicators, with covariates or factor
#'   regressions, or with a `cluster`;
#' * an [lta()] fit in continuous time or with `random_logits`.
#'
#' For these models:
#'
#' * Refits replace `data` in the original call and evaluate other arguments
#'   once where `monte_carlo()` is called (so referenced objects must still
#'   exist with their original values), omitting `seed` so starts draw from the
#'   replication stream.
#' * Data sets follow the fitted design with `n = NULL`, except categorical or
#'   covariate factor mixtures and continuous-time transition models, which
#'   accept `n` like profile models.
#' * Parameters are `coef()` entries in `coefficient` on their reported scale
#'   (such as a log standard deviation or a logit), with `vcov()` standard
#'   errors, and with normal tests against zero and normal intervals on that
#'   scale.
#' * Under `starts = "population"`, the population model uses one start from
#'   the population values while preserving class order, so classes are seldom
#'   renamed. If a refit cannot accept those starts (a data set without an
#'   observation in a category or period the model has a parameter for) or
#'   fails to converge from them, it falls back to its call's starts.
#' * When classes are renamed, a coefficient moves with its class only if the
#'   model defines it for every class (a class's regression coefficients,
#'   variance, or response or transition logits). Coefficients for only some
#'   classes (a membership logit, an intercept against the first class) or
#'   without a class name are excluded from that replication and counted in
#'   `n_excluded`. Their summaries then cover only the replications whose
#'   classes kept their numbers. Where classes are numbered by their estimates
#'   and the population's classes are close on that order (nearly equal sizes),
#'   those replications are a selection, and the bias shown is not that of all
#'   replications.
#' * `lrt` and `missing_pattern = "observed"` are not available.
#' * Fits with known classes, per-outcome class variables, occasion-specific
#'   profile counts, cluster classes, random class logits in latent class
#'   growth models, sampling designs, transformed outcomes, or non-evaluable
#'   calls are refused.
#'
#' ## Several sample sizes
#'
#' When `n` has multiple values, `monte_carlo()` runs the study at each sample
#' size and returns one result for all of them. It requires `n_classes` with at
#' least two numbers, including the population's class count, and reuses the
#' same replication streams so each size matches a single-size run under the
#' same `seed`, whatever the other sizes and their order.
#'
#' * `as.data.frame()`: One row per sample size and criterion, with `n`,
#'   `criterion`, and:
#'   * `true_classes`: The population's number of classes.
#'   * `share_k<number>`: One column per candidate, the share of the `n_valid`
#'     replications in which the criterion chooses that number.
#'   * `under`, `over`, `correct`: The shares choosing fewer classes than the
#'     population has, more classes, and its number.
#'   * `conf_low`, `conf_high`: The Wilson interval of `correct` at `level`,
#'     which is the Monte Carlo error of the share.
#'   * `n_correct`, `n_valid`, `n_invalid`: The numbers of replications in
#'     which the criterion chooses the population's number, in which every
#'     candidate was valid, and in which a candidate failed or did not
#'     converge.
#' * [get_best()]: Same structure as for one study plus `n`, Wilson bounds
#'   `conf_low` and `conf_high` for `proportion`, and `correct` (whether the
#'   candidate has the population's number of classes).
#' * [get_candidates()]: Same columns as for one study plus `n`.
#' * `summary()`: Same columns as for one study plus `n`.
#' * The bootstrap likelihood-ratio test is excluded from the criteria because
#'   it would refit every bootstrap draw in every replication and sample size.
#'
#' @param population The fitted model that supplies the data-generating values
#'   for simulation. It accepts a fitted object from [lpa()], [lca()],
#'   [multilpa()], [multilca()], [fmm()], [lta()] (see [latents-simulate] for
#'   what is drawn), or [mixture_regression()] (see Mixture regressions and the
#'   models of the other engines).
#' @param n The number of units in each simulated data set, such as rows,
#'   groups in a multilevel model, or persons in a transition model. The default
#'   is `NULL`, which uses the population model's own sample size, and centring
#'   and scaling are reapplied in every refit as in the original fit. Supplying
#'   several numbers runs a sample-size study of the number of classes (see
#'   Several sample sizes).
#' @param reps The number of simulated data sets (replications) to generate and
#'   refit. The default is `100L`, and the value must be at least `2`.
#' @param analysis The model specifications refitted to every simulated data
#'   set. The default is `NULL`, which uses `population`, and you may also pass a
#'   fitted model or a named list of fitted models covering profile, class,
#'   factor mixture, transition, or regression mixture models (with or without
#'   covariates), including the engine models described below.
#' @param n_classes Numbers of classes for fitting the analysis model (or
#'   `population` when `analysis` is `NULL`), producing models named `k1`, `k2`,
#'   and so on. The default is `NULL`, and passing several numbers runs a class
#'   enumeration study; a transition model requires at least two classes.
#' @param lrt Names of two analysis models, with the restricted model first,
#'   for a likelihood-ratio test in every replication. The default is `NULL`. The
#'   degrees of freedom equal the difference in parameter counts, and the first
#'   model must be a restriction of the second within the same classes, by the
#'   nesting rules of [compare_models()] and [bootstrap_lrt()]. Comparisons
#'   across class counts, whose statistic is not chi-square, are refused.
#'   Replications where the unrestricted refit has a lower likelihood (a worse
#'   optimum) or no more parameters than the restricted one produce no test and
#'   are counted in `lrt_error` ([get_candidates()]) and `n_invalid`
#'   ([get_best()]).
#' @param alpha The significance level used for parameter tests and for `lrt`.
#'   The default is `0.05`.
#' @param level The confidence level of the intervals whose coverage is
#'   counted. The default is `0.95`.
#' @param starts Controls how refits of the analysis model that matches
#'   `population` are initialized. `"population"` starts that model from the
#'   population values, while `"random"` gives every model its own random starts.
#' @param n_starts,max_iter,tol Controls for refitting each analysis model.
#'   `NULL` keeps each analysis model's own controls, with one start for a model
#'   that starts from the population values, whereas supplying values overrides
#'   them for every refit.
#' @param seed A whole number that makes the simulation reproducible and
#'   restores the caller's random stream afterwards. The default is `NULL`.
#' @param cores The number of worker processes used to run replications in
#'   parallel. The default is `1L`, and the result does not depend on it.
#' @param missing_pattern Controls whether simulated data sets are complete or
#'   carry missing values. `"complete"` draws every value, whereas `"observed"`
#'   copies the missing cells of the population model's own sample, as the
#'   parametric bootstrap of a `missing = "fiml"` fit does (the pattern is taken
#'   as fixed: missing completely at random given the pattern). It requires
#'   `n = NULL` and analysis models fitted with `missing = "fiml"`.
#' @param criteria The information criteria used to select among analysis
#'   models. Accepted values are `"aic"`, `"bic"`, `"sabic"` (sample-size
#'   adjusted BIC), and `"icl"` (integrated completed likelihood, equal to BIC
#'   plus twice the classification entropy, which adds `icl` to
#'   [get_candidates()]).
#' @param x,object The result of `monte_carlo()`, or of its `summary()` for the
#'   methods of the summary.
#' @param row.names,optional Ignored arguments kept for method compatibility.
#' @param ... Unused arguments.
#' @param digits The number of significant digits to print.
#' @param y Ignored argument kept for method compatibility.
#' @return
#' The study, whose results are read with these functions:
#'
#' * `as.data.frame()`: One row per analysis model and parameter, with `model`,
#'   the parameter label columns from [parameter_inference()] (plus measurement
#'   coefficients in block `"measurement"` named in `term` on their estimation
#'   scale for general transition models), and:
#'   * `population`: The population value. It is `NA` for a parameter the
#'     population model does not have and for every parameter of a model that
#'     is not `aligned`.
#'   * `average`, `sd`: The mean and the standard deviation of the estimates.
#'   * `se_average`, `se_ratio`: The mean standard error, and
#'     `se_average / sd`.
#'   * `bias`, `relative_bias`: `average - population`, and
#'     `bias / population`.
#'   * `mse`: The mean of `(estimate - population)^2`.
#'   * `coverage`: The share of the intervals at `level` that contain the
#'     population value.
#'   * `power`: The share of the `n_tests` replications whose p-value is below
#'     `alpha`. It is `NA` for parameters not tested by
#'     [parameter_inference()], such as variances or probabilities.
#'   * `n_estimates`, `n_se`, `n_tests`: The numbers of replications with an
#'     estimate, with a standard error and with a p-value.
#'   * `n_excluded`: The replications the parameter was left out of because
#'     their classes were renamed and it is coded against a reference class.
#'   * `aligned`: Whether the model has the population's classes, so that its
#'     replications are matched to them.
#' * [get_candidates()]: One row per replication and analysis model, with
#'   `log_likelihood`, `n_parameters`, `aic`, `bic`, `sabic` (and `icl` when
#'   requested in `criteria`), and:
#'   * `fitted`, `converged`, `boundary`, `inference`: Whether the refit
#'     returned a model, whether it converged, whether an estimate is on a
#'     boundary, and whether standard errors were computed.
#'   * `aligned`: Whether its classes were matched to the population's. It is
#'     `NA` for a model with other classes.
#'   * `relabelled`: Whether the match renamed classes.
#'   * `valid`: Whether the refit was fitted and converged, so that it enters
#'     the criteria.
#'   * `permutation`, `group_permutation`: The true class of each estimated
#'     class and group class.
#'   * `error`, `warnings`: Why the replication was left out of something, and
#'     the warnings of the refit.
#'   * `lrt_statistic`, `lrt_df`, `lrt_p_value`, `lrt_error`: The
#'     likelihood-ratio test, on the unrestricted model's row.
#' * [get_best()]: One row per criterion and analysis model. The criteria are
#'   those in `criteria`, and `lrt`. `chosen` is the number of replications in
#'   which the model was chosen. `proportion` is over the `n_valid`
#'   replications where all compared models are valid, or tested for `lrt`, and
#'   `n_invalid` counts the other replications. For `lrt`, the unrestricted
#'   model's proportion is test power.
#' * [get_replication()]: One row per replication, analysis model, and
#'   parameter, containing the estimate, standard error, p-value, interval, and
#'   `aligned`.
#' * `summary()`: One row per analysis model, reporting `n_fitted`,
#'   `n_converged`, `n_inference`, `n_boundary`, `n_aligned`, the mean and
#'   standard deviation of the log likelihood, the means of AIC, BIC and SABIC,
#'   and the selection rates of these three criteria and of `lrt`.
#' @references
#' Kuhn, H. W. (1955). The Hungarian method for the assignment problem. Naval
#' Research Logistics Quarterly, 2, 83-97. \doi{10.1002/nav.3800020109}
#'
#' Muthen, L. K., & Muthen, B. O. (2002). How to use a Monte Carlo study to
#' decide on sample size and determine power. Structural Equation Modeling, 9,
#' 599-620. \doi{10.1207/S15328007SEM0904_8}
#'
#' Muthen, L. K., & Muthen, B. O. (1998-2017). Mplus User's Guide (8th ed.),
#' chapter 12. Muthen & Muthen.
#'
#' Vermunt, J. K., & Magidson, J. (2021). Upgrade Manual for Latent GOLD Basic,
#' Advanced, Syntax, and Choice Version 6.0. Statistical Innovations.
#'
#' Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture model
#' for clustering with the integrated completed likelihood. IEEE Transactions
#' on Pattern Analysis and Machine Intelligence, 22, 719-725.
#' \doi{10.1109/34.865189}
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. Journal of the American Statistical Association, 22,
#' 209-212. \doi{10.1080/01621459.1927.10502953}
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the
#' number of classes in latent class analysis and growth mixture modeling: A
#' Monte Carlo simulation study. Structural Equation Modeling, 14, 535-569.
#' \doi{10.1080/10705510701575396}
#' @seealso
#' [latents-simulate] for one draw; [bootstrap_lrt()] for the bootstrap
#' likelihood-ratio test of a fitted pair.
#' @examples
#' # A population at given values: two profiles of 40% and 60%, unit
#' # variances, and means 0 and 1.5.
#' design <- data.frame(y1 = stats::rnorm(200), y2 = stats::rnorm(200))
#' population <- lpa(design, c("y1", "y2"), n_profiles = 2, model = "EEI",
#'   max_iter = 0,
#'   start = list(means = rbind(c(0, 0), c(1.5, 1.5)),
#'                variances = rbind(c(1, 1), c(1, 1)),
#'                profile_probabilities = rbind(c(0.4, 0.6)),
#'                group_probabilities = 1))
#' study <- monte_carlo(population, n = 200, reps = 5, seed = 1)
#' study
#'
#' # A population estimated from data.
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' study <- monte_carlo(fit, n = 100, reps = 5, seed = 1)
#' study
#' get_best(study)
#' \donttest{
#' enumeration <- monte_carlo(fit, n = 150, reps = 10, n_classes = 1:3,
#'                            n_starts = 3, seed = 2)
#' get_best(enumeration)
#' }
#' @export
monte_carlo <- function(population, n = NULL, reps = 100L, analysis = NULL,
                        n_classes = NULL, lrt = NULL, alpha = 0.05, level = 0.95,
                        starts = c("population", "random"), n_starts = NULL,
                        max_iter = NULL, tol = NULL, seed = NULL, cores = 1L,
                        missing_pattern = c("complete", "observed"),
                        criteria = c("aic", "bic", "sabic")) {
  # Where the arguments of a fit's own call are evaluated again
  # (R/monte-carlo-families.R); the study of a sample size keeps the frame of
  # the call that asked for the sizes.
  if (is.null(.mc_state$frame)) {
    .mc_state$frame <- parent.frame()
    on.exit(.mc_state$frame <- NULL, add = TRUE)
  }
  .latents_require_fit(population, substitute(population), .mc_accepted_classes(),
                       "a fitted profile, class, factor mixture, transition or regression mixture model")
  .latents_simulate_refuse(population)
  .latents_require(
    "`n` must be NULL, a positive whole number, or distinct positive whole numbers" =
      is.null(n) || (is.numeric(n) && length(n) >= 1L &&
        all(vapply(n, .mixture_is_count, logical(1))) && anyDuplicated(n) == 0L),
    "`criteria` must be distinct names among \"aic\", \"bic\", \"sabic\" and \"icl\"" =
      is.character(criteria) && length(criteria) >= 1L && !anyNA(criteria) &&
        all(criteria %in% c("aic", "bic", "sabic", "icl")) &&
        anyDuplicated(criteria) == 0L)
  starts <- .latents_match_arg(starts, c("population", "random"), "starts")
  missing_pattern <- .latents_match_arg(missing_pattern, c("complete", "observed"),
                                        "missing_pattern")
  .latents_require(
    "`reps` must be a single whole number of at least 2" =
      .mixture_is_count(reps) && reps >= 2,
    "`alpha` must be a single number between 0 and 1" =
      is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
        alpha > 0 && alpha < 1,
    "`level` must be a single number between 0 and 1" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
        level > 0 && level < 1,
    "`n_classes` must be NULL or distinct positive whole numbers" =
      is.null(n_classes) || (is.numeric(n_classes) && length(n_classes) >= 1L &&
        all(vapply(n_classes, .mixture_is_count, logical(1))) &&
        anyDuplicated(n_classes) == 0L),
    "`n_starts` must be NULL or a single positive whole number" =
      is.null(n_starts) || .mixture_is_count(n_starts),
    "`max_iter` must be NULL or a single positive whole number" =
      is.null(max_iter) || .mixture_is_count(max_iter),
    "`tol` must be NULL or a single positive number" =
      is.null(tol) || (is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0),
    "`lrt` must be NULL or the names of two analysis models" =
      is.null(lrt) || (is.character(lrt) && length(lrt) == 2L && !anyNA(lrt) &&
                         !identical(lrt[[1L]], lrt[[2L]])))
  .multilpa_check_seed(seed)
  cores <- .latents_check_cores(cores)
  # Several sample sizes: one study per size, each the study that size alone
  # gives under the same seed (R/monte-carlo-sizes.R).
  if (length(n) > 1L) {
    return(.mc_sizes(
      n, seed, level, .mc_n_classes(population), n_classes, criteria,
      .mc_describe(population),
      function(size, seed) {
        monte_carlo(population, n = size, reps = reps, analysis = analysis,
                    n_classes = n_classes, lrt = lrt, alpha = alpha, level = level,
                    starts = starts, n_starts = n_starts, max_iter = max_iter,
                    tol = tol, seed = seed, cores = cores,
                    missing_pattern = missing_pattern, criteria = criteria)
      }))
  }
  design <- .mc_design(population, n)
  truth_classes <- .mc_population_classes(population)
  models <- .mc_models(population, design, analysis, substitute(analysis), n_classes,
                       starts, n_starts, max_iter, tol, truth_classes)
  .mc_check_responses(population, models)
  .mc_check_lrt(lrt, models)
  .mc_check_missing_pattern(missing_pattern, population, models, n)
  reference <- .mc_population_table(population)
  carried <- if (identical(missing_pattern, "observed")) .latents_simulate_indicators(population)

  streams <- .mc_streams(as.integer(reps), seed)
  model_names <- names(models)
  replications <- .latents_map_candidates(seq_len(reps), function(replication) {
    .mc_replicate(replication, streams[[replication]], population, design, n,
                  models, truth_classes, level, carried)
  }, cores, on_lost = function(replication, message) {
    .mc_failed_replication(replication, models, message)
  })
  # A replication without a result (a worker that returned nothing) is a
  # failed replication of every model, never a missing row.
  absent <- vapply(replications, function(result) is.null(result$fits), logical(1))
  replications[absent] <- lapply(which(absent), function(replication) {
    .mc_failed_replication(replication, models, "the replication returned no result")
  })
  candidates <- do.call(rbind, lapply(replications, `[[`, "fits"))
  row.names(candidates) <- NULL
  # ICL is a column of the fits only when it is asked for.
  if (!"icl" %in% criteria) candidates$icl <- NULL
  candidates <- .mc_lrt(candidates, lrt, alpha)
  estimates <- .mc_bind_estimates(lapply(replications, `[[`, "estimates"))
  .mc_warn_failures(candidates, as.integer(reps))
  result <- list(
    parameters = .mc_parameters(estimates, reference, models, candidates, alpha),
    candidates = candidates,
    selection = .mc_selection(candidates, models, lrt, as.integer(reps), criteria),
    estimates = estimates %||% data.frame(),
    models = data.frame(model = model_names,
                        n_classes = vapply(models, `[[`, integer(1), "n_classes"),
                        population_start = vapply(models, `[[`, logical(1), "population_start"),
                        aligned = vapply(models, `[[`, logical(1), "population_structure"),
                        row.names = NULL, stringsAsFactors = FALSE),
    settings = list(reps = as.integer(reps), n = n,
                    n_units = .mc_n_units(population, design, n), alpha = alpha,
                    level = level, seed = seed, lrt = lrt, starts = starts,
                    missing_pattern = missing_pattern, criteria = criteria,
                    population = .mc_describe(population)))
  class(result) <- "latents_monte_carlo"
  result
}

#' The model classes simulate() draws from
#' @return A character vector.
#' @noRd
.latents_simulation_classes <- function() {
  c("multilpa", "multilpa_covariates", "multilpa_transitions", "multilpa_lta",
    "multilpa_ri_lta", "multilpa_additive", "multilpa_known_class",
    "multilpa_cross_level")
}

#' Whether a fit is a transition model of `lta()`
#' @noRd
.mc_is_transition <- function(fit) {
  inherits(fit, c("multilpa_transitions", "multilpa_lta"))
}

#' The analysis models of a study, each with its refit
#'
#' @return A named list; each element has `name`, `fit` (the specification),
#'   `n_classes`, `population_start`, `population_structure` (whether its
#'   classes are the population's: the same numbers of classes and of group
#'   classes) and `refit`, a function of a data set.
#' @noRd
.mc_models <- function(population, design, analysis, expression, n_classes, starts,
                       n_starts, max_iter, tol, truth_classes) {
  own <- is.null(analysis)
  fits <- if (own) list(population = population) else if (is.list(analysis) &&
    !inherits(analysis, .mc_accepted_classes()) && !is.data.frame(analysis)) {
    analysis
  } else list(analysis = analysis)
  .latents_require("`analysis` must hold at least one fitted model" = length(fits) >= 1L)
  if (is.null(names(fits))) names(fits) <- paste0("model_", seq_along(fits))
  .latents_require(
    "the analysis models must have distinct, non-empty names" =
      all(nzchar(names(fits))) && !anyNA(names(fits)) && anyDuplicated(names(fits)) == 0L)
  invisible(lapply(fits, function(fit) {
    .latents_require_fit(fit, expression, .mc_accepted_classes(),
                         "a fitted profile, class, factor mixture, transition or regression mixture model")
  }))
  if (!is.null(n_classes)) {
    .latents_require(
      "`n_classes` varies one analysis model; give `analysis` as one model" =
        length(fits) == 1L,
      # lta() refuses one profile, which has nothing to move between: every
      # replication of that model would fail.
      "`n_classes` of a transition model must be at least 2" =
        !(.mc_is_transition(fits[[1L]]) || .mc_family_transition(fits[[1L]])) ||
          all(n_classes >= 2))
    base <- fits[[1L]]
    fits <- stats::setNames(rep(list(base), length(n_classes)), paste0("k", n_classes))
    classes <- as.integer(n_classes)
  } else {
    classes <- vapply(fits, .mc_n_classes, integer(1))
  }
  models <- Map(function(name, fit, k) {
    # The population model itself, whether it was left to the default or
    # passed as `analysis`.
    population_start <- identical(starts, "population") && identical(fit, population) &&
      identical(k, .mc_n_classes(population)) && .mc_takes_start(fit)
    list(name = name, fit = fit, n_classes = k, population_start = population_start,
         population_structure = truth_classes$drawn &&
           identical(k, truth_classes$n_classes) &&
           identical(.mc_n_group_classes(fit), truth_classes$n_group_classes),
         refit = .mc_refitter(fit, k, population_start, n_starts, max_iter, tol, design))
  }, names(fits), fits, classes)
  stats::setNames(models, names(fits))
}

#' The number of classes of a model's individual level
#' @param fit A fitted model.
#' @return An integer.
#' @noRd
.mc_n_classes <- function(fit) {
  if (.mc_is_family(fit)) return(.mc_family_n_classes(fit))
  if (inherits(fit, "multilpa_additive")) return(length(fit$group_probabilities))
  as.integer(fit$n_profiles)
}

#' The number of group classes of a model
#' @param fit A fitted model.
#' @return An integer.
#' @noRd
.mc_n_group_classes <- function(fit) {
  if (.mc_is_family(fit)) return(.mc_family_n_group_classes(fit))
  as.integer(fit$n_group_classes %||% 1L)
}

#' Whether a fit's refit takes the population values as its start
#'
#' The profile and class models of [multilpa()] with normal and categorical
#' indicators take `start`; a factor mixture, a covariate or transition
#' model, ordinal, count and censored indicators, direct effects and joined
#' pairs do not.
#' @noRd
.mc_takes_start <- function(fit) {
  if (.mc_is_family(fit)) return(.mc_family_takes_start(fit))
  identical(class(fit), "multilpa") &&
    !.latents_is_factor_structure(fit$covariance_structure) &&
    !isTRUE(fit$staged) && length(fit$fixed %||% character()) == 0L &&
    is.null(fit$extra_data) && is.null(fit$local_dependence)
}

#' The refit of one analysis model, as a function of a data set
#'
#' The refit is the specification the fit was made with, or it is refused: a
#' model whose specification the refit cannot carry (a staged fit, a sampling
#' design, parameters held fixed for another number of classes) is not
#' replaced by a neighbouring estimator.
#' @param fit The analysis model's specification.
#' @param n_classes Its number of classes in this study.
#' @param population_start Whether it starts from its own estimates (the
#'   population values).
#' @param n_starts,max_iter,tol The caller's controls, `NULL` for the fit's.
#' @param design The population's design, whose occasions a transition
#'   model's refit must keep.
#' @return A function of `data` returning a fit.
#' @noRd
.mc_refitter <- function(fit, n_classes, population_start, n_starts, max_iter, tol,
                         design) {
  # A fit of another engine is refitted by its own call.
  if (.mc_is_family(fit)) {
    return(.mc_family_refitter(fit, n_classes, population_start, n_starts, max_iter, tol))
  }
  transition <- .mc_is_transition(fit)
  # A model at given values (fitted with max_iter = 0) records no iterations
  # to copy: its refits estimate with its estimator's default number.
  max_iter <- max_iter %||% (if (.mc_given_values(fit)) {
    as.integer(formals(if (transition) lta else multilpa)$max_iter)
  })
  refuse <- function(what) {
    stop(errorCondition(sprintf(paste(
      "monte_carlo() cannot refit %s: %s. Simulate from it with simulate() and",
      "pass an analysis model it can refit."), .latents_describe(fit), what),
      class = "latents_unsupported_simulation", call = NULL))
  }
  if (inherits(fit, c("multilpa_ri_lta", "multilpa_additive", "multilpa_known_class",
                      "multilpa_cross_level"))) {
    refuse("refitting this family to simulated data is not implemented")
  }
  if (.latents_has_design(fit)) {
    refuse(paste("its sampling design (`strata`, `fpc`) describes the sample it was",
                 "fitted to, which a simulated data set is not drawn by"))
  }
  if (transition) return(.mc_transition_refitter(fit, n_classes, n_starts, max_iter, tol, design))
  if (isTRUE(fit$staged)) {
    refuse(paste("a fit from fit_staged() is refitted by estimating both stages",
                 "again, which monte_carlo() does not do; refitting it in one",
                 "step would be another estimator"))
  }
  fixed <- fit$fixed %||% character()
  covariates <- inherits(fit, "multilpa_covariates")
  if (length(fixed) > 0L && (covariates || !identical(n_classes, .mc_n_classes(fit)))) {
    refuse(paste("its `fixed` parameters are held at values for its own number of",
                 "classes"))
  }
  controls <- .latents_refit_controls(fit, n_starts = n_starts %||%
                                        (if (population_start || length(fixed) > 0L) 1L),
                                      max_iter = max_iter, tol = tol)
  if (covariates) {
    arguments <- c(.multilpa_simulation_refit_arguments(fit, TRUE),
                   list(search = controls$search, acceleration = controls$acceleration,
                        select_start = controls$select_start,
                        boundary = controls$boundary),
                   # The sampling weights are part of the specification.
                   if (!is.null(fit$weights)) list(weights = fit$weights))
    estimator <- multilpa
  } else {
    if (isTRUE(fit$noise)) refuse("a noise component is not refitted")
    arguments <- .multilpa_refit_arguments(fit)
    estimator <- .latents_refit_estimator(fit)
  }
  arguments$n_profiles <- n_classes
  arguments <- c(arguments, list(n_starts = controls$n_starts,
                                 max_iter = controls$max_iter, tol = controls$tol,
                                 n_screen = controls$n_screen,
                                 screen_iter = controls$screen_iter))
  if (population_start) arguments$start <- starting_values(fit)
  # Parameters held fixed stay fixed at the fit's values; the others start
  # from the fit's estimates.
  if (length(fixed) > 0L) {
    arguments$fixed <- fixed
    arguments$start <- starting_values(fit)
  }
  id <- fit$id
  single_level <- isTRUE(fit$single_level) || covariates && identical(id, ".observation")
  pairs <- fit$local_dependence
  function(data) {
    # A single-level fit numbers its rows itself.
    if (single_level && !id %in% names(data)) data[[id]] <- seq_len(nrow(data))
    # Two categorical items with a local dependence are refitted as the one
    # joined item the fit was estimated on, as the bootstrap refits them.
    if (!is.null(pairs)) data <- .latents_join_pairs(data, pairs, rebuild_existing = TRUE)
    do.call(estimator, c(list(data = data), arguments))
  }
}

#' The refit of a transition model, on the population's occasions
#'
#' A data set of another size can lose an occasion (nobody drawn who was
#' observed at a middle time, or nobody with the longest sequence): `lta()`
#' would then fit a model with other occasions, whose transitions are not the
#' population's. Such a data set is not refitted: the replication fails with
#' that reason.
#' @inheritParams .mc_refitter
#' @return A function of `data` returning a fit.
#' @noRd
.mc_transition_refitter <- function(fit, n_classes, n_starts, max_iter, tol, design) {
  a <- .lta_arguments(fit)
  grid <- identical(a$occasions %||% "observed", "grid")
  needed <- c(a$id, a$time, a$vars)
  occasions_of <- function(data) {
    if (!all(needed %in% names(data))) return(NULL)
    groups <- .multilpa_prepare_groups(data[[a$id]])
    times <- .multilpa_time_values(data, a$time, a$id, a$vars)
    list(times = if (grid) sort(unique(times)),
         n = .multilpa_sequence_layout(groups$index, times, groups$n,
                                       a$occasions %||% "observed")$n_occasions)
  }
  reference <- occasions_of(design)
  function(data) {
    drawn <- occasions_of(data)
    if (!is.null(reference) && !identical(drawn, reference)) {
      stop(errorCondition(paste(
        "the data set does not have the occasions of the population's design,",
        "so its transitions are not the population's"),
        class = "latents_bad_data", call = NULL))
    }
    .lta_refit(fit, data, n_starts, max_iter, tol, seed = NULL, n_profiles = n_classes)
  }
}

#' Check that the analysis models are fitted to the responses simulated
#'
#' An analysis model reads its indicators from each data set: an indicator
#' the population model does not have would be read from the design, never
#' drawn. Models on different sets of indicators have likelihoods of
#' different data, so their criteria do not choose between them.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.mc_check_responses <- function(population, models) {
  simulated <- .mc_responses(population)
  sets <- lapply(models, function(model) sort(.mc_responses(model$fit)))
  outside <- lapply(sets, setdiff, simulated)
  if (any(lengths(outside) > 0L)) {
    at <- which(lengths(outside) > 0L)[1L]
    stop(errorCondition(sprintf(paste(
      "The analysis model `%s` has the indicator%s %s, which the population",
      "model does not simulate: every indicator of an analysis model must be",
      "an indicator of the population model."), names(models)[at],
      if (length(outside[[at]]) > 1L) "s" else "",
      paste(sprintf("`%s`", outside[[at]]), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  same <- vapply(sets, identical, logical(1), sets[[1L]])
  if (!all(same)) {
    stop(errorCondition(sprintf(paste(
      "The analysis models `%s` and `%s` have different indicators, so their",
      "likelihoods and information criteria are not comparable. Run one study",
      "per set of indicators."), names(models)[1L], names(models)[which(!same)[1L]]),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' The columns a draw of a fit replaces, as the caller's data name them
#' @param fit A fitted model.
#' @return A character vector.
#' @noRd
.mc_responses <- function(fit) {
  if (.mc_is_family(fit)) unname(.mc_family_targets(fit)) else .latents_simulate_indicators(fit)
}

#' What the population model is, for the printed study
#' @noRd
.mc_describe <- function(population) {
  if (.mc_is_family(population)) .mc_family_describe(population) else
    .latents_describe(population)
}

#' The fitted data the draws of a population are made on
#' @param population The population model.
#' @param n The `n` of the study.
#' @return A data frame, or `NULL` for a population whose draw is the whole
#'   data set.
#' @noRd
.mc_design <- function(population, n) {
  if (.mc_is_family(population)) .mc_family_design(population, n) else
    .latents_simulate_design(population)
}

#' One data set of the population
#' @return As `.latents_simulate_units()`.
#' @noRd
.mc_draw <- function(population, design, n) {
  if (.mc_is_family(population)) .mc_family_draw(population, design, n) else
    .latents_simulate_units(population, design, n)
}

#' Check `missing_pattern` against the population and the analysis models
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.mc_check_missing_pattern <- function(missing_pattern, population, models, n) {
  if (identical(missing_pattern, "complete")) return(invisible(NULL))
  fiml <- function(fit) {
    identical((if (inherits(fit, "multilpa_lta")) fit$arguments$missing else
      fit$missing) %||% "error", "fiml")
  }
  every_fiml <- all(vapply(models, function(model) fiml(model$fit), logical(1)))
  .latents_require(
    "`missing_pattern = \"observed\"` is offered for profile, class and transition models of lpa(), lca(), multilpa() and lta()" =
      !.mc_is_family(population))
  .latents_require(
    "`missing_pattern = \"observed\"` carries the population sample's own missing values: `n` must be NULL" =
      is.null(n),
    "`missing_pattern = \"observed\"` needs analysis models fitted with `missing = \"fiml\"`" =
      every_fiml)
  invisible(NULL)
}

#' Check the `lrt` pair against the analysis models
#'
#' The statistic is referred to a chi-square distribution, which holds for a
#' restriction inside the same classes: the package's own nesting rules decide
#' (`.multilpa_lrt_nesting()`, `.lta_nested()`). A comparison of numbers of
#' classes is not regular and is refused.
#' @return `NULL`, invisibly.
#' @noRd
.mc_check_lrt <- function(lrt, models) {
  if (is.null(lrt)) return(invisible(NULL))
  .latents_require("`lrt` must name two analysis models" = all(lrt %in% names(models)))
  restricted <- models[[lrt[[1L]]]]
  full <- models[[lrt[[2L]]]]
  reason <- if (.mc_is_family(restricted$fit) || .mc_is_family(full$fit)) {
    paste("the nesting of models of this family is not checked, so `lrt` is not",
          "offered for them")
  } else if (!identical(restricted$n_classes, full$n_classes) ||
                !identical(.mc_n_group_classes(restricted$fit),
                           .mc_n_group_classes(full$fit))) {
    paste("they differ in their number of classes or of group classes, for which",
          "the statistic is not chi-square")
  } else if (restricted$fit$n_parameters >= full$fit$n_parameters) {
    "the first model does not have fewer parameters than the second"
  } else if (.mc_is_transition(restricted$fit) != .mc_is_transition(full$fit)) {
    "one is a transition model and the other is not"
  } else if (.mc_is_transition(full$fit)) {
    if (!isTRUE(.lta_nested(restricted$fit, full$fit))) {
      "the first transition model is not a restriction of the second"
    }
  } else {
    .multilpa_lrt_nesting(restricted$fit, full$fit)
  }
  if (!is.null(reason)) {
    stop(errorCondition(sprintf(paste(
      "`lrt` compares a restricted model with a larger one of the same classes,",
      "whose likelihood-ratio statistic is chi-square; `%s` is not such a",
      "restriction of `%s`: %s. Models with different numbers of classes are",
      "compared by get_best() or with bootstrap_lrt()."), lrt[[1L]], lrt[[2L]], reason),
      class = "latents_bad_nesting", call = NULL))
  }
  invisible(NULL)
}

#' The population's classes in the order simulate() numbers them
#' @return The number of classes and of group classes, and whether a draw
#'   records each row's class (`drawn`; not for group classes only).
#' @noRd
.mc_population_classes <- function(population) {
  list(n_classes = .mc_n_classes(population),
       n_group_classes = .mc_n_group_classes(population),
       drawn = !inherits(population, "multilpa_additive"))
}

#' The population values, read from the population model's parameters
#'
#' The values are the model's own coefficients under the labels of its
#' parameter table: nothing is estimated, so a population at a boundary, one
#' with a singular information matrix and one at given values all have their
#' values. Every coefficient is listed, one the model holds fixed included.
#' @param population The population model.
#' @return A label frame (see `.mc_label_frame()`), or `NULL` with a
#'   `latents_no_population_values` warning for a family whose coefficients
#'   have no such table.
#' @noRd
.mc_population_table <- function(population) {
  values <- tryCatch(.mc_direct_values(population), error = function(condition) condition)
  if (is.null(values) || inherits(values, "condition")) {
    warning(warningCondition(sprintf(paste(
      "The population values of %s cannot be read as a parameter table%s, so",
      "they are NA: bias, mean squared error and coverage are not available."),
      .latents_describe(population),
      if (is.null(values)) "" else sprintf(" (%s)", conditionMessage(values))),
      class = "latents_no_population_values", call = NULL))
    return(NULL)
  }
  .mc_label_frame(values)
}

#' A model's coefficients under the labels of its parameter table
#' @param fit A fitted model.
#' @return A data frame of label columns and `estimate`, or `NULL` for a
#'   family without one.
#' @noRd
.mc_direct_values <- function(fit) {
  if (.mc_is_family(fit)) return(.mc_family_table(fit))
  if (inherits(fit, "multilpa_lta")) return(.mc_lta_values(fit))
  if (inherits(fit, "multilpa_transitions")) {
    estimates <- .multilpa_transition_encode(fit, "natural")
    labels <- .multilpa_transition_labels(names(estimates), .multilpa_transition_view(fit))
    return(data.frame(labels, estimate = unname(estimates), stringsAsFactors = FALSE))
  }
  if (inherits(fit, "multilpa_covariates")) {
    labels <- .multilpa_cov_labels(fit)
    estimates <- .multilpa_cov_natural_estimate(fit, .multilpa_cov_encode(fit), labels)
    return(data.frame(labels, estimate = unname(estimates), stringsAsFactors = FALSE))
  }
  if (!identical(class(fit), "multilpa")) return(NULL)
  data.frame(.multilpa_coefficient_labels(fit, "natural"),
             estimate = unname(.multilpa_coefficients(fit, "natural")),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Every coefficient of a general transition model, labelled
#'
#' The initial and transition logits take the labels of
#' [parameter_inference()] (`block`, `group_class`, `from`, `to`, `term` and,
#' for a second-order model, `previous`). The measurement coefficients, which
#' that table does not list, are rows of the block `"measurement"` named by
#' their coefficient (`term`), on the scale the model estimates them on: a
#' mean, a log variance, a response logit.
#' @param fit A `multilpa_lta` fit.
#' @return A data frame of label columns, `estimate` and `position` (the
#'   coefficient's place in the model's coefficient vector).
#' @noRd
.mc_lta_values <- function(fit) {
  names_all <- .lta_names(fit)
  theta <- unname(.lta_theta(fit))
  stopifnot("one name per coefficient" = length(names_all) == length(theta))
  pieces <- .lta_name_pieces(names_all)
  kind <- vapply(pieces, `[`, character(1), 1L)
  structural <- kind %in% c("initial", "transition", "transition2")
  moves <- strsplit(vapply(pieces, `[`, character(1), 3L), "->", fixed = TRUE)
  from_end <- function(back) {
    vapply(moves, function(move) {
      if (length(move) > back) move[[length(move) - back]] else NA_character_
    }, character(1))
  }
  # The engine estimates the means of centred indicators; the centres are
  # added back, indicator by indicator within each profile and block.
  means <- !structural & kind == "mean"
  theta[means] <- theta[means] + rep(unname(fit$centers), length.out = sum(means))
  table <- data.frame(
    block = ifelse(structural, kind, "measurement"),
    group_class = ifelse(structural, vapply(pieces, `[`, character(1), 2L), NA_character_),
    from = ifelse(structural & kind != "initial", from_end(1L), NA_character_),
    to = ifelse(structural, from_end(0L), NA_character_),
    term = ifelse(structural, .lta_coefficient_term(names_all), names_all),
    stringsAsFactors = FALSE)
  if (any(kind == "transition2")) {
    table$previous <- ifelse(kind == "transition2", from_end(2L), NA_character_)
  }
  table$estimate <- theta
  table$position <- seq_along(theta)
  table
}

#' The measurement rows of a general transition model's estimates
#'
#' @param fit A `multilpa_lta` fit.
#' @param covariance The covariance of its coefficients, from
#'   [parameter_inference()].
#' @param level Confidence level.
#' @return A data frame as a parameter table: label columns, `estimate`,
#'   `standard_error`, `p_value`, `conf_low` and `conf_high`.
#' @noRd
.mc_lta_measurement <- function(fit, covariance, level) {
  values <- .mc_lta_values(fit)
  rows <- values[values$block == "measurement", , drop = FALSE]
  if (nrow(rows) == 0L) return(NULL)
  errors <- if (is.null(covariance) || nrow(covariance) != nrow(values)) {
    rep(NA_real_, nrow(rows))
  } else sqrt(pmax(diag(covariance)[rows$position], 0))
  critical <- .inference_critical(level, "upper")
  rows$standard_error <- unname(errors)
  # A mean is tested against zero, as in the profile models' tables; a log
  # variance or a logit against zero is no hypothesis of the model.
  tested <- startsWith(rows$term, "mean.") & is.finite(errors) & errors > 0
  rows$p_value <- ifelse(tested, 2 * stats::pnorm(-abs(rows$estimate / errors)), NA_real_)
  rows$conf_low <- rows$estimate - critical * errors
  rows$conf_high <- rows$estimate + critical * errors
  rows$position <- NULL
  rows
}

#' Whether a fit is a model at given values
#'
#' A model fitted from `start` with `max_iter = 0` holds the values it was
#' given, as Mplus's MODEL POPULATION does: it is a population model, not an
#' estimate that stopped early.
#' @param fit A fitted model.
#' @return `TRUE` or `FALSE`.
#' @noRd
.mc_given_values <- function(fit) {
  identical(as.integer(fit[["max_iter", exact = TRUE]]), 0L)
}

#' A parameter table as label columns (text) and the numbers a study reads
#'
#' Every text column of the table is a label, wherever it stands: the
#' `previous` state of a second-order transition follows the numbers in its
#' table and is part of the parameter's identity all the same.
#' @param table A table from [parameter_inference()].
#' @return A data frame: the label columns as text, `estimate`,
#'   `standard_error`, `p_value`, `conf_low`, `conf_high` and `key`.
#' @noRd
.mc_label_frame <- function(table) {
  labels <- names(table)[vapply(table, function(column) {
    is.character(column) || is.factor(column)
  }, logical(1))]
  frame <- data.frame(lapply(table[labels], as.character), stringsAsFactors = FALSE)
  if (length(labels) == 0L) frame <- data.frame(row.names = seq_len(nrow(table)))
  numbers <- c("estimate", "standard_error", "p_value", "conf_low", "conf_high")
  frame[numbers] <- lapply(numbers, function(name) {
    if (name %in% names(table)) as.numeric(table[[name]]) else rep(NA_real_, nrow(table))
  })
  frame$key <- .mc_key(frame[labels])
  attr(frame, "labels") <- labels
  frame
}

#' One key per row of label columns
#'
#' A label that is `NA` is left out of the key, so a row has the same key in
#' a table that has a label column it does not use and in one without it.
#' @noRd
.mc_key <- function(labels) {
  if (ncol(labels) == 0L) return(rep("", nrow(labels)))
  pieces <- Map(function(column, name) {
    ifelse(is.na(column), "", paste0(name, "=", column))
  }, labels, names(labels))
  key <- do.call(paste, c(unname(pieces), sep = "\r"))
  gsub("^\r+|\r+$", "", gsub("\r+", "\r", key))
}

#' Stack label frames whose label columns differ
#'
#' The tables of a homogeneous and of a general transition model, or of a
#' profile and a covariate model, have different label columns: each frame
#' gets the columns it lacks, as `NA`.
#' @param frames A list of data frames with a `labels` attribute; `NULL`s are
#'   dropped.
#' @return One data frame with the union of the columns and of the `labels`,
#'   or `NULL` when there is none.
#' @noRd
.mc_bind_estimates <- function(frames) {
  frames <- Filter(Negate(is.null), frames)
  if (length(frames) == 0L) return(NULL)
  labels <- unique(unlist(lapply(frames, attr, "labels")))
  columns <- unique(unlist(lapply(frames, names)))
  leading <- intersect(c("replication", "model"), columns)
  columns <- c(leading, labels, setdiff(columns, c(leading, labels)))
  bound <- do.call(rbind, lapply(frames, function(frame) {
    frame[setdiff(columns, names(frame))] <- NA_character_
    frame[columns]
  }))
  row.names(bound) <- NULL
  attr(bound, "labels") <- labels
  bound
}

#' One L'Ecuyer-CMRG stream per replication
#'
#' The streams follow from one seed: the caller's, or one drawn from the
#' caller's stream when `seed` is `NULL`. The caller's generator and state
#' are restored when the calling function exits (with a `seed`, the state as
#' it was; without one, as it was after that one draw).
#' @param reps Number of replications.
#' @param seed `NULL` or a whole number.
#' @param frame The calling function's frame.
#' @return A list of `.Random.seed` vectors.
#' @noRd
.mc_streams <- function(reps, seed, frame = parent.frame()) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  old_kind <- RNGkind()
  restore <- function() {
    RNGkind(old_kind[[1L]], old_kind[[2L]], old_kind[[3L]])
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
  do.call(base::on.exit, list(as.call(list(restore)), add = TRUE, after = FALSE),
          envir = frame)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  first <- get(".Random.seed", envir = globalenv())
  Reduce(function(stream, index) parallel::nextRNGStream(stream), seq_len(reps - 1L),
         first, accumulate = TRUE)
}

#' Start a replication's random stream
#'
#' The Box-Muller normal generator keeps the second variate of each pair for
#' the next call, outside `.Random.seed`: installing a stream does not clear
#' it, so a replication's first normal would be one the replication before it
#' left behind (and another under another order of the replications).
#' Selecting the normal generator again clears it.
#' @param stream A `.Random.seed` vector.
#' @return `NULL`, invisibly.
#' @noRd
.mc_set_stream <- function(stream) {
  assign(".Random.seed", stream, envir = globalenv())  # nolint: object_name_linter. R's name for the RNG state.
  if (identical(RNGkind()[[2L]], "Box-Muller")) RNGkind(normal.kind = "Box-Muller")
  invisible(NULL)
}

#' One replication: draw a data set and fit every analysis model to it
#'
#' An error anywhere in the replication (drawing the data set included) is
#' that replication's failure, with its reason, not the study's.
#' @return A list with `fits` (one row per model) and `estimates` (one row per
#'   model and parameter, `NULL` when none).
#' @noRd
.mc_replicate <- function(replication, stream, population, design, n, models,
                          truth_classes, level, carried = NULL) {
  .mc_set_stream(stream)
  drawn <- tryCatch({
    drawn <- .mc_draw(population, design, n)
    # The population sample's missing values, cell for cell.
    if (!is.null(carried)) {
      drawn$data <- .multilpa_carry_missingness(drawn$data, design, carried)
    }
    drawn
  }, error = function(error) error)
  if (inherits(drawn, "condition")) {
    return(.mc_failed_replication(replication, models, paste(
      "the data set could not be drawn:", conditionMessage(drawn))))
  }
  results <- lapply(models, function(model) {
    tryCatch(.mc_fit_one(model, drawn, truth_classes, level, replication),
             error = function(error) {
      list(row = .mc_failed_row(replication, model, conditionMessage(error)),
           estimates = NULL)
    })
  })
  list(fits = do.call(rbind, lapply(results, `[[`, "row")),
       estimates = .mc_bind_estimates(lapply(results, `[[`, "estimates")))
}

#' The record of a fit that could not be used, with its reason
#' @return A one-row data frame, as `.mc_fit_one()` returns in `row`.
#' @noRd
.mc_failed_row <- function(replication, model, reason = NA_character_) {
  data.frame(replication = replication, model = model$name,
             n_classes = model$n_classes, log_likelihood = NA_real_,
             n_parameters = NA_integer_, aic = NA_real_, bic = NA_real_,
             sabic = NA_real_, icl = NA_real_, fitted = FALSE, converged = FALSE, boundary = NA,
             inference = FALSE, aligned = NA, relabelled = NA, valid = FALSE,
             permutation = NA_character_, group_permutation = NA_character_,
             error = reason, warnings = NA_character_, stringsAsFactors = FALSE)
}

#' A replication no model could be fitted in
#' @return As `.mc_replicate()`.
#' @noRd
.mc_failed_replication <- function(replication, models, reason) {
  rows <- lapply(models, function(model) .mc_failed_row(replication, model, reason))
  list(fits = do.call(rbind, rows), estimates = NULL)
}

#' Fit one analysis model to one data set and read its estimates
#' @return A list with `row` (the fit's record) and `estimates`.
#' @noRd
.mc_fit_one <- function(model, drawn, truth_classes, level, replication) {
  warning_text <- character()
  collect <- function(warning) {
    warning_text <<- c(warning_text, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }
  finish <- function(row, estimates = NULL) {
    if (length(warning_text) > 0L) {
      row$warnings <- paste(unique(warning_text), collapse = "; ")
    }
    list(row = row, estimates = estimates)
  }
  row <- .mc_failed_row(replication, model)
  fit <- tryCatch(withCallingHandlers(model$refit(drawn$data), warning = collect),
                  error = function(error) error)
  if (inherits(fit, "condition")) {
    row$error <- conditionMessage(fit)
    return(finish(row))
  }
  row$fitted <- TRUE
  row$log_likelihood <- fit$log_likelihood
  row$n_parameters <- as.integer(fit$n_parameters)
  if (.mc_is_family(fit)) {
    row[c("aic", "bic", "sabic", "icl")] <- .mc_family_criteria(fit)
  } else {
    criteria <- .multilpa_criteria_table(fit, format = "long")
    pick <- function(name, convention) {
      at <- criteria$criterion == name &
        (if (is.na(convention)) is.na(criteria$convention) else
           criteria$convention %in% convention)
      if (any(at)) criteria$value[which(at)[1L]] else NA_real_
    }
    row$aic <- pick("aic", NA)
    row$bic <- pick("bic", "groups")
    row$sabic <- pick("sabic", "groups")
    row$icl <- pick("icl", "groups")
  }
  row$converged <- isTRUE(fit$converged)
  row$boundary <- isTRUE(fit$boundary)
  if (!row$converged) {
    row$error <- "the fit did not converge"
    return(finish(row))
  }
  row$valid <- TRUE
  alignment <- if (!model$population_structure) list(aligned = FALSE) else tryCatch(
    .mc_alignment(fit, drawn, model$n_classes, truth_classes),
    error = function(error) list(aligned = FALSE, reason = conditionMessage(error)))
  if (model$population_structure) {
    row$aligned <- alignment$aligned
    if (!alignment$aligned) {
      row$error <- paste("classes not matched to the population's:", alignment$reason)
    }
  }
  permuted <- function(permutation) {
    !is.null(permutation) && !identical(permutation, seq_along(permutation))
  }
  relabelled <- isTRUE(alignment$aligned) &&
    (permuted(alignment$class) || permuted(alignment$group_class))
  if (isTRUE(alignment$aligned)) {
    row$relabelled <- relabelled
    row$permutation <- paste(alignment$class, collapse = " ")
    if (!is.null(alignment$group_class)) {
      row$group_permutation <- paste(alignment$group_class, collapse = " ")
    }
  }
  frame <- tryCatch(withCallingHandlers(.mc_estimate_frame(fit, level), warning = collect),
                    error = function(error) error)
  if (inherits(frame, "condition")) {
    row$error <- paste(c(if (!is.na(row$error)) row$error,
                         paste("no standard errors:", conditionMessage(frame))),
                       collapse = "; ")
    return(finish(row))
  }
  row$inference <- any(is.finite(frame$standard_error))
  labels <- attr(frame, "labels")
  frame$reference_coded <- if (.mc_is_family(fit)) {
    .mc_family_reference_coded(frame$coefficient, model$n_classes)
  } else .mc_reference_coded(frame)
  if (relabelled) {
    # A parameter coded against a reference class is another parameter once
    # the classes are renamed (a logit against the last class is not the
    # logit against the class renamed last): it is left out of this
    # replication rather than set beside a population value it is not.
    frame <- frame[!frame$reference_coded, , drop = FALSE]
    frame[labels] <- lapply(frame[labels], function(column) {
      column <- .mc_relabel(.mc_relabel(column, "profile_", alignment$class),
                            "group_class_", alignment$group_class)
      # The coefficients of the other engines number their classes `class_<j>`.
      if (.mc_is_family(fit)) .mc_relabel(column, "class_", alignment$class) else column
    })
    frame$key <- .mc_key(frame[labels])
  }
  frame$aligned <- rep(isTRUE(alignment$aligned), nrow(frame))
  estimates <- cbind(data.frame(replication = rep(replication, nrow(frame)),
                                model = rep(model$name, nrow(frame)),
                                stringsAsFactors = FALSE), frame)
  attr(estimates, "labels") <- labels
  finish(row, estimates)
}

#' A refit's parameter table as a label frame
#'
#' The table of [parameter_inference()]; for a general transition model, whose
#' table lists the initial and transition logits, the measurement
#' coefficients are added from the same covariance.
#' @param fit A refit.
#' @param level Confidence level.
#' @return A label frame (see `.mc_label_frame()`).
#' @noRd
.mc_estimate_frame <- function(fit, level) {
  if (.mc_is_family(fit)) return(.mc_label_frame(.mc_family_table(fit, level)))
  table <- .latents_inference(fit, level = level)
  frame <- .mc_label_frame(as.data.frame(table))
  if (!inherits(fit, "multilpa_lta")) return(frame)
  measurement <- .mc_lta_measurement(fit, attr(table, "covariance_unconstrained"), level)
  if (is.null(measurement)) return(frame)
  .mc_bind_estimates(list(frame, .mc_label_frame(measurement)))
}

#' Which parameters are coded against a reference class
#'
#' Renaming the classes renames a class's own parameters (a mean, a variance,
#' a probability, a transition logit against staying) and nothing else. A
#' parameter that contrasts a class with a reference class (a membership or
#' initial-state logit against the last class, a location with shared
#' thresholds) would have to be re-based, with its covariance, which is not
#' done: such a parameter is recognised here so that it is never compared
#' under a renamed label. A parameter of a kind not known to be a class's own
#' counts as reference-coded.
#' @param frame A label frame.
#' @return One logical per row.
#' @noRd
.mc_reference_coded <- function(frame) {
  if ("block" %in% names(frame)) {
    own <- frame$block %in% c("transition", "transition2") |
      (frame$block == "measurement" & grepl("^(mean|log_variance|logit)\\.", frame$term))
    return(!own)
  }
  if (!"parameter" %in% names(frame)) return(rep(TRUE, nrow(frame)))
  !frame$parameter %in% c("mean", "variance", "covariance", "probability",
                          "initial_probability", "transition_probability", "response",
                          "count_mean", "count_dispersion", "count_inflation",
                          "censored_mean", "censored_variance")
}

#' Match a refit's classes to the classes the data were drawn from
#'
#' The estimated class of each row (its modal class) is set against the class
#' it was drawn from; the group classes are matched the same way, one vote
#' per group. A match is used only when it is the only best one and every
#' class, estimated and true, has members: a tie or an empty class leaves the
#' classes unmatched.
#' @param fit The refit.
#' @param drawn The draw it was fitted to, with its true classes.
#' @param n_classes The refit's number of classes.
#' @param truth_classes The population's numbers of classes.
#' @return A list with `aligned`; when `TRUE`, `class` (the true class of
#'   each estimated class) and `group_class` (`NULL` with one group class);
#'   when `FALSE`, `reason`.
#' @noRd
.mc_alignment <- function(fit, drawn, n_classes, truth_classes) {
  unmatched <- function(reason) list(aligned = FALSE, reason = reason)
  estimated <- if (.mc_is_family(fit)) .mc_family_modal(fit, length(drawn$class)) else
    .mc_modal_classes(fit)
  if (is.null(drawn$class) || length(estimated) != length(drawn$class)) {
    return(unmatched("the refit does not classify the rows that were drawn"))
  }
  class <- .mc_match_classes(estimated, drawn$class, n_classes)
  if (is.null(class)) return(unmatched("a class is empty or the best match is tied"))
  n_group_classes <- truth_classes$n_group_classes
  if (n_group_classes <= 1L) return(list(aligned = TRUE, class = class, group_class = NULL))
  posteriors <- fit$group_posteriors
  index <- fit$group_index
  if (is.null(posteriors) || is.null(index) || is.null(drawn$group_class) ||
      length(index) != length(drawn$group_class) ||
      ncol(posteriors) != n_group_classes) {
    return(unmatched("the refit does not classify the groups that were drawn"))
  }
  # One vote per group, whatever its number of rows.
  first_row <- match(seq_len(nrow(posteriors)), index)
  group_class <- .mc_match_classes(max.col(posteriors, ties.method = "first"),
                                   drawn$group_class[first_row], n_group_classes)
  if (is.null(group_class)) {
    return(unmatched("a group class is empty or the best match is tied"))
  }
  list(aligned = TRUE, class = class, group_class = group_class)
}

#' Each row's modal class in a fit
#' @noRd
.mc_modal_classes <- function(fit) {
  if (!is.null(fit$subject_profiles)) return(as.integer(fit$subject_profiles))
  posteriors <- fit$subject_posteriors %||% fit$expectation$subject_posteriors
  max.col(posteriors, ties.method = "first")
}

#' The unique best match of estimated to true classes, or `NULL`
#' @param estimated,truth One class per unit (`NA` for a unit not classified).
#' @param k Number of classes.
#' @return The true class of each estimated class, or `NULL` when a class has
#'   no unit or another match agrees as well.
#' @noRd
.mc_match_classes <- function(estimated, truth, k) {
  if (k == 1L) return(1L)
  agreement <- .mc_agreement(estimated, truth, k)
  if (any(rowSums(agreement) == 0L) || any(colSums(agreement) == 0L)) return(NULL)
  best <- .mc_assignment(agreement)
  score <- sum(agreement[cbind(seq_len(k), best)])
  # The match is unique when forbidding any one of its pairs lowers the best
  # agreement that remains.
  tied <- any(vapply(seq_len(k), function(row) {
    without <- agreement
    without[row, best[row]] <- -sum(agreement) - 1
    other <- .mc_assignment(without)
    sum(without[cbind(seq_len(k), other)]) >= score
  }, logical(1)))
  if (tied) NULL else best
}

#' Estimated by true classes: how many units each pair shares
#' @noRd
.mc_agreement <- function(estimated, truth, k) {
  classified <- !is.na(estimated) & !is.na(truth)
  matrix(tabulate((estimated[classified] - 1L) * k + truth[classified], nbins = k * k),
         k, k, byrow = TRUE)
}

#' The permutation of `k` estimated classes agreeing best with the true ones
#' @return An integer vector: the true class of each estimated class.
#' @noRd
.mc_best_permutation <- function(estimated, truth, k) {
  if (k == 1L) return(1L)
  .mc_assignment(.mc_agreement(estimated, truth, k))
}

#' The assignment of rows to columns with the largest total score
#'
#' The Hungarian algorithm in its shortest-augmenting-path form (Kuhn, 1955;
#' Munkres, 1957; Jonker & Volgenant, 1987), exact for any size in `k^3`
#' steps.
#' @references
#' Kuhn, H. W. (1955). The Hungarian method for the assignment problem. Naval
#' Research Logistics Quarterly, 2, 83-97.
#' @param score A square numeric matrix.
#' @return An integer vector: the column assigned to each row.
#' @noRd
.mc_assignment <- function(score) {
  k <- nrow(score)
  stopifnot("`score` must be a square matrix" = is.matrix(score) && ncol(score) == k)
  if (k == 1L) return(1L)
  cost <- max(score) - score
  # Position 1 of the column vectors is a virtual column the path starts in.
  row_potential <- numeric(k)
  column_potential <- numeric(k + 1L)
  row_of_column <- integer(k + 1L)
  previous <- integer(k + 1L)
  # Loops, not apply: each row is added by one augmenting path through the
  # assignment the rows before it left, and each step of a path depends on
  # the potentials the step before it updated.
  for (row in seq_len(k)) {
    row_of_column[1L] <- row
    current <- 1L
    slack <- rep(Inf, k + 1L)
    visited <- rep(FALSE, k + 1L)
    repeat {
      visited[current] <- TRUE
      active <- row_of_column[current]
      open <- which(!visited)
      reduced <- cost[active, open - 1L] - row_potential[active] - column_potential[open]
      improved <- reduced < slack[open]
      slack[open[improved]] <- reduced[improved]
      previous[open[improved]] <- current
      step <- min(slack[open])
      nearest <- open[which.min(slack[open])]
      reached <- which(visited)
      row_potential[row_of_column[reached]] <- row_potential[row_of_column[reached]] + step
      column_potential[reached] <- column_potential[reached] - step
      slack[open] <- slack[open] - step
      current <- nearest
      if (row_of_column[current] == 0L) break
    }
    while (current != 1L) {
      before <- previous[current]
      row_of_column[current] <- row_of_column[before]
      current <- before
    }
  }
  assigned <- integer(k)
  assigned[row_of_column[-1L]] <- seq_len(k)
  assigned
}

#' Rename numbered classes in labels by a permutation
#' @param text Label text.
#' @param prefix `"profile_"` or `"group_class_"`.
#' @param permutation The new number of each class, or `NULL` (no change).
#' @return `text` with every `prefix<j>` replaced by `prefix<permutation[j]>`.
#' @noRd
.mc_relabel <- function(text, prefix, permutation) {
  if (is.null(permutation) || identical(permutation, seq_along(permutation))) return(text)
  marked <- Reduce(function(current, j) {
    gsub(sprintf("(?<![a-z_])%s%d(?![0-9])", prefix, j),
         sprintf("\001%d\002", permutation[[j]]), current, perl = TRUE)
  }, seq_along(permutation), text)
  gsub("\001([0-9]+)\002", paste0(prefix, "\\1"), marked)
}

#' Add the likelihood-ratio test of the `lrt` pair to the replication rows
#'
#' A replication gives a test when both models converged, the refits differ
#' in their numbers of parameters as a restriction does, and the unrestricted
#' refit has the likelihood of the restricted one at least. A statistic
#' below zero by more than rounding means the unrestricted refit stopped in a
#' worse optimum: it is no test, and is counted as such, not as a statistic
#' of zero.
#' @return `candidates` with `lrt_statistic`, `lrt_df`, `lrt_p_value` and
#'   `lrt_error` (why a replication with both models gives no test), filled
#'   on the unrestricted model's rows.
#' @noRd
.mc_lrt <- function(candidates, lrt, alpha) {
  candidates$lrt_statistic <- NA_real_
  candidates$lrt_df <- NA_integer_
  candidates$lrt_p_value <- NA_real_
  candidates$lrt_error <- NA_character_
  if (is.null(lrt)) return(candidates)
  restricted <- candidates[candidates$model == lrt[[1L]], , drop = FALSE]
  full_rows <- which(candidates$model == lrt[[2L]])
  at <- match(candidates$replication[full_rows], restricted$replication)
  both <- candidates$valid[full_rows] & restricted$valid[at] & !is.na(at)
  statistic <- 2 * (candidates$log_likelihood[full_rows] - restricted$log_likelihood[at])
  df <- candidates$n_parameters[full_rows] - restricted$n_parameters[at]
  rounding <- sqrt(.Machine$double.eps) *
    (1 + abs(candidates$log_likelihood[full_rows]))
  reason <- ifelse(!both, "a model failed or did not converge",
    ifelse(!is.na(df) & df < 1L,
           "the refits do not differ in their number of parameters as the models do",
    ifelse(!is.na(statistic) & statistic < -rounding,
           "the unrestricted refit has the lower likelihood (a worse optimum)",
           NA_character_)))
  usable <- both & is.na(reason)
  candidates$lrt_statistic[full_rows] <- ifelse(usable, pmax(statistic, 0), NA_real_)
  candidates$lrt_df[full_rows] <- ifelse(usable, df, NA_integer_)
  candidates$lrt_p_value[full_rows] <- ifelse(
    usable, stats::pchisq(pmax(statistic, 0), pmax(df, 1L), lower.tail = FALSE), NA_real_)
  candidates$lrt_error[full_rows] <- reason
  attr(candidates, "alpha") <- alpha
  candidates
}

#' Warn when replications failed, naming how many per model
#' @noRd
.mc_warn_failures <- function(candidates, reps) {
  models <- factor(candidates$model, unique(candidates$model))
  count <- function(flag) tapply(flag, models, sum)
  listed <- function(counts) {
    shown <- counts[counts > 0L]
    paste(sprintf("%d (%s)", shown, names(shown)), collapse = ", ")
  }
  failed <- count(!candidates$valid)
  without <- count(candidates$valid & !candidates$inference)
  unmatched <- count(candidates$valid & candidates$aligned %in% FALSE)
  if (sum(failed) + sum(without) + sum(unmatched) == 0L) return(invisible(NULL))
  parts <- c(
    if (sum(failed) > 0L) sprintf("%s failed or did not converge", listed(failed)),
    if (sum(without) > 0L) sprintf("%s have no standard errors", listed(without)),
    if (sum(unmatched) > 0L) sprintf(
      "%s have classes that could not be matched to the population's", listed(unmatched)))
  warning(warningCondition(sprintf(paste(
    "Of %d replications, %s; they are left out of the summaries they cannot",
    "enter and listed with their reasons by get_candidates()."),
    reps, paste(parts, collapse = "; ")),
    class = "latents_failed_replicates", call = NULL))
}

#' One table of a study, for get_best(), get_candidates() and get_replication()
#' @param x A `latents_monte_carlo` result.
#' @param table `"selection"`, `"candidates"` or `"estimates"`.
#' @return A base data frame.
#' @noRd
.mc_table <- function(x, table) {
  result <- x[[table]]
  if (identical(table, "estimates") && nrow(result) > 0L) {
    result <- result[setdiff(names(result), c("key", "reference_coded"))]
  }
  attr(result, "labels") <- NULL
  attr(result, "alpha") <- NULL
  row.names(result) <- NULL
  result
}

#' The number of units of each data set
#' @noRd
.mc_n_units <- function(population, design, n) {
  if (!is.null(n)) return(as.integer(n))
  if (.mc_is_family(population)) return(.mc_family_n_units(population))
  column <- .latents_simulate_unit_column(population)
  if (is.null(column)) nrow(design) else length(unique(design[[column]]))
}

#' The parameter table of a study
#'
#' A model with the population's classes is summarised over the replications
#' whose classes were matched, against the population values. A model with
#' other classes has no population values: its class labels are arbitrary,
#' so only what its estimates do is reported.
#' @return A data frame, one row per analysis model and parameter.
#' @noRd
.mc_parameters <- function(estimates, reference, models, candidates, alpha) {
  if (is.null(estimates) || nrow(estimates) == 0L) return(data.frame())
  labels <- attr(estimates, "labels")
  structure_of <- vapply(models, `[[`, logical(1), "population_structure")
  comparable <- unname(structure_of[estimates$model])
  # A replication of such a model whose classes were not matched is counted
  # (`aligned` in get_candidates()) and left out.
  estimates <- estimates[!comparable | estimates$aligned, , drop = FALSE]
  if (nrow(estimates) == 0L) return(data.frame())
  comparable <- unname(structure_of[estimates$model])
  population <- if (is.null(reference)) rep(NA_real_, nrow(estimates)) else
    ifelse(comparable, reference$estimate[match(estimates$key, reference$key)], NA_real_)
  relabelled <- tapply(candidates$inference & candidates$relabelled %in% TRUE,
                       factor(candidates$model, names(models)), sum)
  cell <- paste(estimates$model, estimates$key, sep = "\n")
  groups <- split(seq_len(nrow(estimates)), factor(cell, levels = unique(cell)))
  rows <- lapply(groups, function(index) {
    estimate <- estimates$estimate[index]
    estimate <- estimate[is.finite(estimate)]
    error <- estimates$standard_error[index]
    truth <- population[index[1L]]
    model <- estimates$model[index[1L]]
    average <- if (length(estimate) > 0L) mean(estimate) else NA_real_
    spread <- if (length(estimate) > 1L) stats::sd(estimate) else NA_real_
    with_error <- is.finite(error)
    se_average <- if (any(with_error)) mean(error[with_error]) else NA_real_
    covered <- estimates$conf_low[index] <= truth & truth <= estimates$conf_high[index]
    p_value <- estimates$p_value[index]
    tested <- is.finite(p_value)
    data.frame(
      population = truth, average = average, sd = spread, se_average = se_average,
      se_ratio = if (isTRUE(spread > 0)) se_average / spread else NA_real_,
      bias = average - truth,
      relative_bias = if (isTRUE(abs(truth) > sqrt(.Machine$double.eps)))
        (average - truth) / truth else NA_real_,
      mse = if (is.na(truth) || length(estimate) == 0L) NA_real_ else
        mean((estimate - truth)^2),
      coverage = if (is.na(truth) || !any(is.finite(covered))) NA_real_ else
        mean(covered[is.finite(covered)]),
      power = if (any(tested)) mean(p_value[tested] < alpha) else NA_real_,
      n_estimates = length(estimate), n_se = sum(with_error),
      n_tests = sum(tested),
      n_excluded = if (isTRUE(estimates$reference_coded[index[1L]]))
        as.integer(relabelled[[model]]) else 0L,
      aligned = unname(structure_of[[model]]))
  })
  first <- vapply(groups, `[[`, integer(1), 1L)
  result <- cbind(estimates[first, c("model", labels), drop = FALSE], do.call(rbind, rows))
  # The models in their order; in each, the population model's parameters in
  # its order, then the others as they first appear.
  place <- if (is.null(reference)) rep(NA_integer_, length(first)) else
    match(estimates$key[first], reference$key)
  result <- result[order(match(result$model, names(models)), place, seq_along(first)), ,
                   drop = FALSE]
  row.names(result) <- NULL
  result
}

#' How often each analysis model is chosen by each criterion and by `lrt`
#' @return A data frame, one row per criterion and model.
#' @noRd
.mc_selection <- function(candidates, models, lrt, reps,
                          criteria = c("aic", "bic", "sabic")) {
  names_of <- names(models)
  replications <- split(candidates, candidates$replication)
  criterion_rows <- lapply(criteria, function(criterion) {
    chosen <- vapply(replications, function(rows) {
      if (!all(rows$valid) || nrow(rows) != length(names_of) ||
          anyNA(rows[[criterion]])) return(NA_character_)
      rows$model[which.min(rows[[criterion]])]
    }, character(1))
    .mc_choice_rows(criterion, chosen, names_of, reps)
  })
  lrt_rows <- if (!is.null(lrt)) {
    full <- candidates[candidates$model == lrt[[2L]], , drop = FALSE]
    alpha <- attr(candidates, "alpha")
    chosen <- ifelse(is.na(full$lrt_p_value), NA_character_,
                     ifelse(full$lrt_p_value < alpha, lrt[[2L]], lrt[[1L]]))
    .mc_choice_rows("lrt", chosen, lrt, reps)
  }
  result <- do.call(rbind, c(criterion_rows, list(lrt_rows)))
  result$n_classes <- vapply(result$model, function(name) models[[name]]$n_classes,
                             integer(1))
  result <- result[c("criterion", "model", "n_classes", "chosen", "proportion", "n_valid",
                     "n_invalid")]
  row.names(result) <- NULL
  result
}

#' Count the choices of one criterion
#' @noRd
.mc_choice_rows <- function(criterion, chosen, names_of, reps) {
  valid <- !is.na(chosen)
  counts <- vapply(names_of, function(name) sum(chosen[valid] == name), integer(1))
  data.frame(criterion = criterion, model = names_of, chosen = unname(counts),
             proportion = if (any(valid)) unname(counts) / sum(valid) else NA_real_,
             n_valid = sum(valid), n_invalid = reps - sum(valid),
             stringsAsFactors = FALSE)
}

#' One row per analysis model: its fit across the replications
#' @noRd
.mc_model_summary <- function(x) {
  candidates <- x$candidates
  selection <- x$selection
  rows <- lapply(x$models$model, function(name) {
    rows <- candidates[candidates$model == name, , drop = FALSE]
    valid <- rows$valid
    moment <- function(column, f) if (any(valid)) f(rows[[column]][valid]) else NA_real_
    spread <- function(values) if (length(values) > 1L) stats::sd(values) else NA_real_
    rate <- function(criterion) {
      at <- selection$criterion == criterion & selection$model == name
      if (any(at)) selection$proportion[at] else NA_real_
    }
    counts <- rows$n_parameters[!is.na(rows$n_parameters)]
    data.frame(model = name, n_classes = rows$n_classes[1L],
               n_parameters = if (length(counts) > 0L) max(counts) else NA_integer_,
               n_valid = sum(valid), n_failed = sum(!valid),
               n_fitted = sum(rows$fitted), n_converged = sum(rows$converged),
               n_inference = sum(rows$inference),
               n_boundary = sum(rows$boundary %in% TRUE),
               n_aligned = if (all(is.na(rows$aligned))) NA_integer_ else
                 sum(rows$aligned %in% TRUE),
               log_likelihood_mean = moment("log_likelihood", mean),
               log_likelihood_sd = moment("log_likelihood", spread),
               aic_mean = moment("aic", mean), bic_mean = moment("bic", mean),
               sabic_mean = moment("sabic", mean),
               chosen_aic = rate("aic"), chosen_bic = rate("bic"),
               chosen_sabic = rate("sabic"), lrt_power = rate("lrt"),
               stringsAsFactors = FALSE)
  })
  result <- do.call(rbind, rows)
  if (is.null(x$settings$lrt)) result$lrt_power <- NULL else {
    result$lrt_power[result$model != x$settings$lrt[[2L]]] <- NA_real_
    tests <- selection$n_valid[selection$criterion == "lrt"][1L]
    result$lrt_tests <- ifelse(result$model == x$settings$lrt[[2L]], tests, NA_integer_)
  }
  row.names(result) <- NULL
  result
}

#' @rdname monte_carlo
#' @export
as.data.frame.latents_monte_carlo <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be a `latents_monte_carlo` result" = inherits(x, "latents_monte_carlo"))
  .latents_warn_unused_arguments(list(...), "as.data.frame()",
                                 "It returns the parameter table.")
  x$parameters
}

#' @rdname monte_carlo
#' @export
summary.latents_monte_carlo <- function(object, ...) {
  stopifnot("`object` must be a `latents_monte_carlo` result" =
              inherits(object, "latents_monte_carlo"))
  .latents_warn_unused_arguments(list(...), "summary()",
                                 "It returns one row per analysis model.")
  result <- .mc_model_summary(object)
  class(result) <- c("summary_latents_monte_carlo", "data.frame")
  result
}

#' @rdname monte_carlo
#' @export
as.data.frame.summary_latents_monte_carlo <- function(x, row.names = NULL,
                                                      optional = FALSE, ...) {
  class(x) <- "data.frame"
  x
}

#' @rdname monte_carlo
#' @export
print.summary_latents_monte_carlo <- function(x, digits = NULL, ...) {
  cat("Monte Carlo study: the analysis models across the replications\n\n")
  print(as.data.frame(x), digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname monte_carlo
#' @export
print.latents_monte_carlo <- function(x, digits = 3L, ...) {
  settings <- x$settings
  candidates <- x$candidates
  cat(sprintf("Monte Carlo study: %d replications of %d units from %s\n",
              settings$reps, settings$n_units, settings$population))
  cat(sprintf("Analysis models: %s\n", paste(x$models$model, collapse = ", ")))
  counts <- c(fitted = sum(candidates$fitted), converged = sum(candidates$converged),
              `with standard errors` = sum(candidates$inference),
              `on a boundary` = sum(candidates$boundary %in% TRUE))
  cat(sprintf("Fits: %d; %s\n", nrow(candidates),
              paste(sprintf("%d %s", counts, names(counts)), collapse = ", ")))
  unmatched <- sum(candidates$aligned %in% FALSE)
  if (unmatched > 0L) {
    cat(sprintf("%d fits with classes not matched to the population's, left out below\n",
                unmatched))
  }
  cat(sprintf("Coverage of %g%% intervals; power at alpha = %g over the %s\n\n",
              100 * settings$level, settings$alpha,
              "replications with a test (n_tests)"))
  table <- x$parameters
  if (nrow(table) > 0L) {
    shown <- table[setdiff(names(table), c("n_se", "n_excluded", "aligned"))]
    print(shown, digits = digits, row.names = FALSE)
    if (any(table$n_excluded > 0L)) {
      cat("\nParameters coded against a reference class are left out of the",
          "replications whose\nclasses were renamed to match the population's",
          "(n_excluded in as.data.frame()).\n")
    }
  }
  cat("\nget_best() for the models each criterion chooses; get_candidates() for",
      "every fit;\nsummary() for each model's fit across the replications.\n")
  invisible(x)
}

#' @rdname monte_carlo
#' @export
plot.latents_monte_carlo <- function(x, y, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  table <- x$parameters
  table <- table[is.finite(table$population), , drop = FALSE]
  if (nrow(table) == 0L) {
    stop(errorCondition(
      "No parameter of this study has a population value to plot.",
      class = c("latents_nothing_to_plot", "latents_bad_argument"), call = NULL))
  }
  .gg_require()
  labels <- setdiff(names(table), c("model", "population", "average", "sd", "se_average",
                                    "se_ratio", "bias", "relative_bias", "mse",
                                    "coverage", "power", "n_estimates", "n_se",
                                    "n_tests", "n_excluded", "aligned"))
  table$parameter_label <- trimws(do.call(paste, c(lapply(table[labels], function(column) {
    ifelse(is.na(column), "", column)
  }), sep = " ")))
  table$parameter_label <- factor(table$parameter_label,
                                  levels = rev(unique(table$parameter_label)))
  table$low <- table$average - table$sd
  table$high <- table$average + table$sd
  # Estimate and population are told apart by shape as well as colour.
  ggplot2::ggplot(table, ggplot2::aes(y = parameter_label)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = low, xmax = high), width = 0,
                           colour = "#0072B2", orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(x = average, shape = "Average estimate",
                                     colour = "Average estimate"), size = 2) +
    ggplot2::geom_point(ggplot2::aes(x = population, shape = "Population value",
                                     colour = "Population value"), size = 2.5) +
    ggplot2::scale_shape_manual(values = c("Average estimate" = 16,
                                           "Population value" = 4), name = NULL) +
    ggplot2::scale_colour_manual(values = c("Average estimate" = "#0072B2",
                                            "Population value" = "#D55E00"), name = NULL) +
    ggplot2::facet_wrap(~model, scales = "free_x") +
    ggplot2::labs(x = "Average estimate, plus and minus one standard deviation", y = NULL,
                  title = "Monte Carlo recovery of the population values",
                  subtitle = sprintf("%d replications of %d units", x$settings$reps,
                                     x$settings$n_units)) +
    .gg_theme() +
    ggplot2::theme(legend.position = "bottom")
}
