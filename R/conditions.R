#' Errors, warnings and diagnostic messages
#'
#' latents reports errors, warnings and messages to communicate problems with
#' input data, difficulties during estimation, and limitations of requested
#' analyses. Errors indicate that an operation could not be completed.
#' Warnings identify issues requiring attention when interpreting or using a
#' result. Messages provide progress updates or supplementary information.
#'
#' This reference describes the conditions that trigger these signals and
#' their associated classes. In automated analyses, conditions can be handled
#' by class using [tryCatch()] or [withCallingHandlers()]. Class-based handling
#' allows scripts to respond to specific situations without depending on
#' message wording, which may change between versions.
#'
#' @section Input validation:
#' \describe{
#'   \item{`latents_bad_data`}{The data frame, the indicator columns or the
#'     group column are invalid: too few rows, a duplicated or absent column
#'     name, an indicator that is not a numeric vector, an indicator that is
#'     constant or entirely unobserved, missing or non-finite values under
#'     `missing = "error"`, or a missing group identifier. Also raised when
#'     an outcome, covariate or variable named in an argument is not a column
#'     of the data given to [three_step()], [r3step()] or [descriptives()];
#'     when `newdata` given to `predict()` cannot be used
#'     ([latents-predict]); and when `imputed` given to [pool_imputations()]
#'     is not a list of two or more data frames of the same shape.}
#'   \item{`latents_unweightable_level`}{The stored sampling weights cannot be
#'     aligned with a classification level, for example in an older cross-level
#'     fit without a row-to-group mapping. [diagnostics()] handles this condition
#'     internally and reports the affected checks as `n/a`.}
#'   \item{`latents_not_a_fit`}{A function requiring a fitted model received
#'     an unsupported object or a model from an unsupported family. The message
#'     identifies the supplied object. Also inherits from
#'     `latents_bad_argument`.}
#'   \item{`latents_bad_argument`}{An argument has an invalid value: a scalar
#'     such as `n_profiles`, `n_group_classes`, `n_starts`, `max_iter`, `tol`
#'     or `min_variance`; a `seed` or `seeds` that is not a whole number
#'     accepted by `set.seed()`; a `what` naming a table or view the object
#'     does not have, or a `what` that is `NA`, not text or more than one
#'     name; an enumerated option such as `missing`, `boundary`,
#'     `select_start`, `acceleration`, `centering`, `scaling`,
#'     `variance_model`, `covariance_model`, `vcov_type` or `adjust` given a
#'     value outside its choices; or an argument the function or table ignores.}
#'   \item{`latents_bad_time`}{`time` is missing, repeats in a group, or overflows.}
#'   \item{`latents_bad_categorical`}{A categorical indicator cannot be
#'     encoded, or `min_probability` is too large for its categories.}
#'   \item{`latents_bad_start`}{Supplied starting values lack a block the
#'     model needs, have the wrong shape, or carry labels naming an indicator
#'     or category the fit does not have.}
#'   \item{`latents_bad_fixed`}{A `fixed` request names a block the model does
#'     not have or that `start` does not supply, or `start` is absent.}
#'   \item{`latents_bad_constraints`}{The `constraints` of [lca()], [lpa()],
#'     [mixture_regression()] or [lta()] ([latents-constraints], [lta-options]) are not a table of
#'     fixed and equal parameters it can meet: an unknown parameter, class,
#'     indicator, category or term, a value out of range,
#'     a parameter named twice, a set of one or of two kinds, or constraints
#'     no parameters satisfy.}
#'   \item{`latents_bad_stage`}{A `measurement` fit given to [fit_staged()]
#'     already has more than one group class; was fitted to different
#'     indicators, profiles or measurement options than the stage requests; or
#'     was fitted with `weights`, `centering`, or ordinal or count indicators.}
#'   \item{`latents_bad_transition`}{A transition model with fewer than two
#'     profiles or no group at two occasions; a matrix exponential that failed.}
#'   \item{`latents_bad_inference_data`}{Data supplied with a fitted model
#'     differ from the fitting data in row count, values or group ordering.}
#'   \item{`latents_no_indicator_data`}{A fit carries no stored indicators, so
#'     the request needs the original data.}
#'   \item{`latents_incomplete_fit`}{A fit lacks fields the request needs,
#'     usually because it was made by an older version.}
#' }
#'
#' @section Estimation and identification:
#' \describe{
#'   \item{`latents_unidentified`}{The requested model is not identified from
#'     the data: more profiles than distinct observed indicator rows, more
#'     group classes than groups, or more than one group class with only one
#'     profile or only singleton groups, a known structurally unidentified short-panel transition
#'     specification, or [lta()] logit `constraints` equating two group classes. Raised as a warning, and the fit
#'     returned, for a model of complete categorical and ordinal indicators
#'     with one group class that has more free parameters than free cells of
#'     its table (negative degrees of freedom); a model with membership
#'     covariates is not judged by that count. Raised as a warning too by
#'     [fmm()] and [enumerate_fmm()] for a latent class factor analysis
#'     (FMM-1) whose fitted factor means span fewer dimensions than it has
#'     factors, leaving loadings the likelihood does not depend on, and by [fmm()] with covariates or regressions when the information does not identify the parameters at the estimate.}
#'   \item{`latents_all_starts_failed`}{Every EM start failed, so no fit was
#'     produced. The message gives the distinct start errors.}
#'   \item{`latents_empty_profile`}{A profile has no observed responses for an
#'     indicator, so its response probabilities are not identified; or a group
#'     class has no effective membership, so its profile prevalences are not
#'     defined; or, under `bayes_constants()`, an empty profile has no
#'     previous means to keep.}
#'   \item{`latents_too_few_groups`}{There are too few independent groups to
#'     form the covariance of the reported quantities. Raised by robust and
#'     OPG [parameter_inference()], and by [three_step()] and [r3step()], whose
#'     cluster-robust contributions sum to zero at the estimate and so span at
#'     most one dimension fewer than the number of groups.}
#'   \item{`latents_inseparable_classes`}{The classes are not separated well
#'     enough for the requested three-step correction.}
#'   \item{`latents_too_many_cores`}{`cores` exceeds the machine's core count;
#'     the fit uses the machine's count instead.}
#'   \item{`latents_memory_limited`}{On Linux, the memory left allows fewer
#'     workers than `cores` requests; the fit uses the number that fits (fields
#'     `requested`, `used` and `available`, in bytes). Results are unchanged.}
#'   \item{`latents_memory_required`}{[fmm()] with categorical indicators
#'     needs more memory for its response patterns than the option
#'     `latents.fmm_memory_limit` (fields `required`, `limit`, bytes); an error.}
#'   \item{`latents_unknown_cores`}{`cores` is above one but the platform (for
#'     example R in WebAssembly) reports no processor count; one core is used.}
#'   \item{`latents_no_converge`}{A required fit did not converge.}
#'   \item{`latents_vanished_density`}{Every component density is zero, or one
#'     overflowed, at a point EM reached: the start is recorded as failed
#'     (`get_results(x, "starts")`), and a fit whose every start fails
#'     raises `latents_all_starts_failed`.}
#'   \item{`latents_boundary_fit`}{A variance or response probability is at
#'     its bound, a mixing probability is zero, or a membership logit
#'     coefficient diverges (separation), including pooled and transition
#'     three-step membership regressions, and the class regressions, count and
#'     survival models of [three_step()] (no residual variance, a dispersion at
#'     the Poisson limit, a class of zero counts or without an event). The normal approximation for
#'     Wald inference does not apply at the parameter boundary, so standard
#'     errors are unavailable under the requested inference method.}
#'   \item{`latents_singular_information`}{The observed information is not
#'     positive definite or is numerically singular, so no standard error can
#'     be formed; also raised by [score_tests()] when the information of the
#'     fitted parameters is not positive definite.}
#'   \item{`latents_unknown_candidate`}{The requested profile and group-class
#'     combination was not enumerated.}
#'   \item{`latents_failed_candidate`}{An enumerated candidate could not be
#'     fitted. The message gives that candidate's error.}
#'   \item{`latents_no_group_classes`}{A table, level or view that needs
#'     discrete group classes was requested from a model without them, for
#'     example `level = "groups"` for a fit without group classes, or a
#'     group-level plot of a fit with fewer than two group classes.}
#'   \item{`latents_replicate_failed`}{The refit under one column of
#'     `replicate_weights` failed (an error, no convergence, or classes that
#'     cannot be matched to the fit's, or a category without weight), so no replicate variance is formed.
#'     The message names the column.}
#'   \item{`latents_replicate_far`}{A warning: some replicate fits classify
#'     the units unlike the full-sample fit (their posterior class
#'     probabilities overlap the fit's by less than 0.85 on average), a
#'     switch of class labels or another maximum. They stay in the replicate
#'     covariance, which is then too large; the fit's design lists them in
#'     `replicates_far` and `replicate_agreement`.}
#' }
#'
#' @section Model comparison:
#' \describe{
#'   \item{`latents_bad_nesting`}{Two models are not nested as the comparison
#'     requires, including a [bootstrap_lrt()] pair whose held measurement
#'     blocks differ, are held at different values, or are held in only one of
#'     the two models; or a [monte_carlo()] `lrt` pair whose first model is
#'     not a restriction of its second inside the same classes.}
#'   \item{`latents_singular_restriction`}{Two models are nested, but the
#'     restriction is singular at the null, so the likelihood-ratio statistic
#'     has no chi-square reference: in `compare_models(test = "lrt")`, a
#'     spherical covariance structure (EII, VII) within EVE, VVE, EEV or VEV,
#'     or a null whose constraints make every profile the same.
#'     Also inherits from `latents_bad_nesting`. Raised alone by
#'     [wald_test()] when a test's restrictions are linearly dependent, so
#'     their covariance cannot be inverted.}
#'   \item{`latents_incomparable_models`}{Two models were fitted to different
#'     data, or differ in covariance structure, centering, scaling mode,
#'     `drop_empty` or, in a scaled likelihood-ratio test, sampling design where
#'     the comparison requires them to match.}
#'   \item{`latents_parallel_failure`}{The worker cluster could not be started,
#'     or a broken cluster's surviving processes could not be stopped safely.
#'     A process lost during fitting is otherwise retried and reported with
#'     `latents_worker_lost` instead.}
#'   \item{`latents_worker_lost`}{One or more worker tasks returned no result,
#'     possibly because the operating system terminated them for excessive
#'     memory use. Missing results
#'     are retried once with fewer workers, and after a loss fewer forked
#'     workers run at a time. The warning reports the numbers
#'     lost, recovered and still failed, and suggests fewer `cores`. Persistent
#'     losses become failed starts or candidate rows, retaining other results.
#'     After a socket connection failure, the affected batch is retried and
#'     results from previously completed batches are retained.}
#'   \item{`latents_suspect_categorical`}{A numeric indicator fitted as
#'     categorical has non-integer values or more than ten categories, so it
#'     may be continuous. Every distinct value is fitted as a category. The
#'     warning names the indicators (field `indicators`) and is given once per
#'     call, including an enumeration.}
#'   \item{`latents_progress`}{A message from [enumerate_classes()] with
#'     `verbose = TRUE` (the default when `cores > 1`): one as the candidates
#'     are prepared, one as their starts are fitted, and one when the grid is
#'     done. Muffle it with `suppressMessages(classes = "latents_progress")`
#'     or `verbose = FALSE`.}
#'   \item{`latents_candidate_failed`}{A candidate of an enumeration that was
#'     fitted as one worker task lost that worker twice. It is recorded as the
#'     candidate's error in its grid row; the other candidates are returned.}
#'   \item{`latents_reversed_likelihood`}{The larger nested model has a lower
#'     likelihood, so at least one fit has not reached its global maximum.}
#'   \item{`latents_bad_outcome`}{A distal outcome given to [three_step()] is
#'     a measurement indicator, varies within a group when a group-level
#'     outcome is requested (within a person, for a trajectory model), or
#'     takes a single category or value among the units analysed, so it has
#'     no distribution to compare across classes.}
#'   \item{`latents_bad_covariate`}{A predictor given to [r3step()] varies
#'     within a group when group-level membership is predicted, makes the
#'     design rank deficient, or is a measurement indicator; or a predictor
#'     given to `multilpa(profile_covariates =, group_covariates =)` is an
#'     indicator or the group identifier, or makes the membership design rank
#'     deficient; or the covariates of a structural [fmm()] are collinear.}
#'   \item{`multilpa_indicator_reused`}{A measurement indicator was given as
#'     an outcome to [three_step()] or as a predictor to [r3step()]. Raised
#'     together with `latents_bad_outcome` or `latents_bad_covariate`.}
#'   \item{`latents_bad_scores`}{Robust sandwich scores could not be formed.}
#' }
#'
#' @section Unsupported requests:
#' The classes raised when a model or a verb does not cover a request are
#' listed in [latents-conditions-unsupported].
#' @section Plotting:
#' \describe{
#'   \item{`latents_no_continuous`, `latents_no_categorical`}{The requested
#'     panel needs indicators of a kind the fit does not have.}
#'   \item{`latents_nothing_to_describe`}{[descriptives()] has no variables to
#'     describe: `vars` named none, or the frame has no numeric column outside
#'     `id` and `by`.}
#'   \item{`latents_nothing_to_plot`}{The requested panel has no rows to draw.}
#'   \item{`latents_inaccurate_probability`}{Numerical integration for a
#'     Lo-Mendell-Rubin p-value did not meet the required accuracy, so the
#'     p-value is unavailable.}
#'   \item{`latents_no_local_dependence`}{`get_results(fit, "local_dependence")`
#'     on a fit made without `local_dependence`.}
#'   \item{`latents_no_direct_effects`}{`get_results(fit, "direct_effects")`
#'     on a fit made without `direct_effects`.}
#'   \item{`latents_partial_pair`}{Not raised. A row observing one item of a
#'     `local_dependence` pair contributes that item, with the pair's other
#'     item summed out.}
#'   \item{`latents_no_lmr`}{`get_results(x, "lmr")` on a grid with no two
#'     converged candidates one profile or one group class apart. Also of class
#'     `latents_nothing_to_plot`.}
#'   \item{`latents_invalid_lmr`}{The alternative of a nested LMR comparison
#'     has a lower likelihood than the null beyond numerical roundoff. The
#'     comparison table retains its row with unavailable statistics and the
#'     reason in `note`; improve the alternative's fit before comparing.}
#'   \item{`latents_no_tree`}{A tree would have fewer than two rows, or the
#'     group level of a grid with one group class was requested. Also of
#'     class `latents_nothing_to_plot`; `get_results(x, "all")` leaves the
#'     `"tree"` table out.}
#'   \item{`latents_unsupported_view`}{A grid function ([plot_enumeration()],
#'     [plot_selection()], [plot_tree()] or `plot()` of a grid) was called for
#'     a view that this kind of grid cannot draw, such as the tree of a
#'     group-class family or regression grid. The message gives the reason
#'     and the views the grid offers; `plot_views(x)` lists them. Also of
#'     class `latents_bad_argument`.}
#'   \item{`latents_unknown_category`, `latents_unknown_criterion`}{A named
#'     category or information criterion does not exist in the fit. An
#'     unknown criterion of a grid is also of class `latents_bad_argument`.}
#'   \item{`latents_bad_scale`}{An unrecognised plotting scale was requested,
#'     or `scale = "standardized"` met an indicator with zero or undefined
#'     standard deviation.}
#' }
#'
#' @section Additional errors, warnings and messages:
#' These conditions report limitations of a returned result or an inability to
#' complete estimation. Message-only conditions are identified explicitly.
#' \describe{
#'   \item{`latents_failed_starts`}{Some, but not all, EM starts failed. The
#'     remaining starts are in `get_results(fit, "starts")`.}
#'   \item{`latents_not_identified`}{[mixture_regression()] with a binary
#'     outcome and one trial per class assignment, where a mixture of
#'     Bernoulli regressions is not identified; a repeated categorical mixture
#'     exceeding the distinguishable response-pattern capacity; a growth
#'     covariance decomposition that is rank deficient on the observed rows, or
#'     a two-part positive part its amounts cannot estimate; `direct_effects` whose covariates
#'     are collinear with each other and a constant on an indicator's rows
#'     (in [lta()] with `measurement = "occasion"`, on the rows of each
#'     occasion, where a covariate constant at one occasion is refused too); or
#'     [fmm()] with categorical indicators whose response-table Jacobian is
#'     rank deficient; or [lta-random-logits] with one unit in every cluster.}
#'   \item{`latents_missing_data`}{[mixture_regression()] with
#'     `missing = "error"` met a missing value in a variable the model uses.}
#'   \item{`latents_rows_dropped`}{[mixture_regression()] with
#'     `missing = "omit"` dropped incomplete rows; the message states how
#'     many, and a joint model warns of the persons left out with them.}
#'   \item{`latents_no_valid_start`}{Every [mixture_regression()] start
#'     degenerated: a class emptied or its variance collapsed.}
#'   \item{`latents_degenerate_start`}{Some [mixture_regression()] starts
#'     degenerated and were set aside.}
#'   \item{`latents_separation`}{A [mixture_regression()] logit or log-link
#'     coefficient diverged (perfect separation), or a two-part class has no
#'     zeros or no positive amounts; its standard error is unreliable or NA.}
#'   \item{`latents_em_decrease`}{The [mixture_regression()] EM likelihood
#'     decreased beyond rounding error. This indicates a defect and should be
#'     reported.}
#'   \item{`latents_not_polished`}{[polish()] found no point with a higher
#'     log-likelihood than the fit it was given, which is returned unchanged.}
#'   \item{`latents_unconverged`}{The selected start did not satisfy the
#'     convergence criterion before `max_iter`, or an inference check found a
#'     non-negligible score. The returned estimate requires further assessment.}
#'   \item{`latents_boundary`}{A variance, or a covariance eigenvalue, is at
#'     `min_variance`, or an initial, transition or group-class probability
#'     of a transition fit is at its bound, so the fit is bound-active and
#'     its standard errors are not valid at that parameter. Also a warning
#'     from `three_step(method = "ml")` when a class probability of a
#'     categorical outcome is estimated at 0 or 1 (the estimates are reported
#'     without standard errors, intervals or tests), or when a class variance
#'     of a numeric outcome reached its lower bound. From
#'     [fmm()] it names the estimates at the edge of their range (field
#'     `parameters`, a data frame): these have no standard error, and those of
#'     the others are conditional on them.}
#'   \item{`latents_coincident_profiles`}{A factor mixture of categorical
#'     indicators ([fmm()] with `categorical`, `ordinal` or `count`) ended
#'     where two profiles have the same thresholds, loadings, factor mean and
#'     factor variance (within `1e-3`): the model with one profile fewer,
#'     where the proportions of the two are not determined. The fit has
#'     `coincident_profiles` `TRUE` in its `"fit"` table and no Wald
#'     inference. The condition also has class `latents_boundary`.}
#'   \item{`latents_atomic_groups`}{Under `centering = "person"` with
#'     `scaling = "person"`, some groups have fewer than three observations of
#'     an indicator. Two standardized values are exactly `-1/sqrt(2)` and
#'     `1/sqrt(2)`, a sign pattern a profile can collapse onto. The message
#'     gives the share of such rows; when every group is like that, the fit
#'     is refused with `latents_bad_data`.}
#'   \item{`latents_negative_scaling`}{Under `compare_models(test =
#'     "scaled_lrt")`, the scaling of a difference came out zero or negative
#'     (small samples, or a badly fitting restricted model); that row's
#'     scaled statistic and p-value are `NA`.}
#'   \item{`latents_small_classes`}{A profile or group class has an effective
#'     membership below one observation; or, in [three_step()] with any
#'     `method`, a class is carried by a single unit (fewer than 1.5 effective
#'     carrying units, by Kish's formula), or a term of its class regressions
#'     has scores that sum to zero within every independent unit, so the
#'     standard error is reported as `NA`.}
#'   \item{`latents_cross_level_criteria`}{A cross-level fit has group
#'     classes. Its likelihood counts the ratings twice, so its criteria do
#'     not choose the number of group classes or the form.}
#'   \item{`latents_unweighted_descriptives`}{[descriptives()] received a fit
#'     with sampling weights. Its table describes recorded rows without
#'     weights, including zero-weight rows, and its ICC is unweighted.}
#'   \item{`latents_thin_profiles`}{A Gaussian component with free variances
#'     of its own has posterior membership mass below the number of free
#'     parameters in its Gaussian density. This is a heuristic prompt to
#'     inspect the solution, not a proof of singularity or nonidentification.
#'     Covariances held at zero and held means are excluded, and held
#'     variances do not trigger it. Memberships use normalized sampling
#'     weights and only rows with an observed Gaussian indicator; this mass
#'     is not an independent sample count or a weight effective sample size.
#'     Transition models check occasion-specific measurement separately;
#'     cross-level models check both Gaussian levels. The estimate is
#'     returned unchanged. See `get_results(fit, "gaussian_diagnostics")` for
#'     continuous covariance and support diagnostics; none supplies an
#'     automatic spike classification or an identification guarantee.}
#'   \item{`latents_few_observations`}{A factor mixture of continuous
#'     indicators from [fmm()] has more free parameters than rows that
#'     observe an indicator. The data cannot determine that many estimates,
#'     although the search can end at a maximum: fit fewer profiles or
#'     factors, or hold more parameters equal across the profiles.}
#'   \item{`latents_collinear_references`}{[fmm()] or [enumerate_fmm()]
#'     with two or more factors, no pattern and a model of Clark et al.: the
#'     first `n_factors` indicators, the references, define factors that
#'     correlate beyond 0.95, so the factor covariances are nearly singular
#'     and EM may not converge. Put an indicator of each factor first in
#'     `vars`, or name each factor's indicators in `n_factors`.}
#'   \item{`latents_all_starts_boundary`}{`boundary = "exclude"` found every
#'     start with a variance at `min_variance`, so none was set aside and the
#'     best start across all of them is reported.}
#'   \item{`latents_weak_class`}{`multilpa(family = "additive")` only: a
#'     group class is supported by fewer than 50 effective groups (see
#'     `effective_groups` in [get_results()]), because it is small, poorly
#'     separated, or both. Standard errors are reported, but intervals for
#'     class means and weights may be miscalibrated.}
#'   \item{`latents_unidentified_dependence`}{Warning from [score_tests()]: a
#'     freed dependence is not identified at the fitted estimates (its
#'     information given the free parameters is not positive definite), so
#'     its statistic is `NA`.}
#'   \item{`latents_failed_replicates`}{Some bootstrap replicates failed
#'     validation, so the bootstrap p-value is `NA`. Also raised by
#'     `goodness_of_fit(iter = )` when replicates fail to refit, and by
#'     [monte_carlo()] for replications that fail, do not converge, lack
#'     standard errors or cannot be matched ([get_candidates()] lists them).}
#'   \item{`latents_no_population_values`}{[monte_carlo()] has no parameter
#'     table of the population model: population, bias, MSE, coverage `NA`.}
#'   \item{`latents_single_level`}{A message, not a warning: `id = NULL` was
#'     passed, so the fit has one observation per unit and no second level.
#'     Raised by [multilpa()] on every such fit and once by an
#'     [enumerate_classes()] grid; `suppressMessages()` or a
#'     `latents_single_level` handler silences it.}
#'   \item{`latents_single_start`}{A message, not a warning: one or more
#'     converged candidates of an [enumerate_classes()], [enumerate_lpa()]
#'     or [enumerate_lca()] grid, fitted from two or more starts, reached
#'     their best log likelihood from one start only, so a higher maximum may exist that no start found.
#'     The message names them; refit those you consider with
#'     more `n_starts`. Raised once per grid.}
#'   \item{`latents_bootstrap_dropped`}{Some resamples did not produce a
#'     usable fit and were excluded from the interval. Raised by
#'     `parameter_inference(method = "bootstrap")`; the message states how
#'     many.}
#'   \item{`latents_bootstrap_far`}{Some bootstrap refits classify their
#'     resampled units unlike the fit (their posterior class probabilities
#'     overlap the fit's by less than 0.7 on average), a switch of class
#'     labels or another maximum. They stay in the standard errors and
#'     intervals, which are then too wide. Raised by
#'     `parameter_inference(method = "bootstrap")`; the table's attributes
#'     `replicates_far` and `replicate_agreement` list them.}
#'   \item{`latents_sensitivity_dropped`}{One or more seeds did not produce a
#'     fit in [sensitivity()]. Their rows are `NA`, and the warning states how
#'     many failed and the first reason.}
#'   \item{`latents_extreme_coefficients`}{A membership logit coefficient is
#'     extreme after adjustment for covariate location and scale. This may
#'     indicate separation or sparse class membership and requires inspection
#'     before interpreting the coefficient or its standard error. Raised too
#'     when a direct effect on a categorical indicator, or a class's logit on
#'     such an indicator, is extreme (see *Direct effects on categorical
#'     indicators* in [lca()]); Wald inference is then refused with
#'     `latents_boundary_fit`. A structural [fmm()] warns so at a separated or empty profile.}
#'   \item{`latents_empty_transition_row`}{A profile is never occupied before
#'     a final occasion, so its transition row is uniform by construction
#'     rather than estimated; `get_results(fit, "transitions", estimated =
#'     FALSE)` lists such rows. The general [lta()] engine raises it too, for
#'     an origin profile (or pair, under `order = 2`) that no move leaves,
#'     and under `transitions = "occasion"` for an origin nobody occupies
#'     before one of the moves (that move's intercepts): its
#'     logits are fixed at zero and marked `estimated = FALSE` in
#'     `get_results(fit, "transitions")` and [parameter_inference()]. In both
#'     engines such a row is not counted in `n_parameters`, AIC or BIC. The
#'     transition-network handoff also warns when it includes such a row.}
#'   \item{`latents_weak_transition_support`}{A transition origin has positive
#'     but less than one expected outgoing move. Its formal parameters remain
#'     counted, but its rows are marked `supported = FALSE`, their expected
#'     counts are reported, and Wald inference is refused. This diagnostic
#'     threshold signals weak information rather than structural identification.}
#'   \item{`latents_unidentified_occasion`}{An [lta()] fit with
#'     `transitions = "occasion"` has an occasion at which no row observes an
#'     indicator, followed by an occasion that does. The moves into and out of
#'     the empty occasion (or, for an empty first occasion, the initial
#'     distribution and the first move) enter the likelihood only through
#'     their product, so their logits are not separately identified: the
#'     distinct parameter combinations yield the same likelihood. Their
#'     standard errors are not interpretable, although the parameter count
#'     includes them. Occasions
#'     after the last observed one are not counted and do not warn.}
#'   \item{`latents_unverified_alignment`}{A supplied `data` frame has too
#'     little fitted information to verify row order (for example only a
#'     repeated group identifier). The result assumes the rows are in fitting
#'     order.}
#'   \item{`latents_pooled_errors`}{[three_step()] on a fit with direct
#'     effects: classification errors vary with the covariate but are pooled.}
#'   \item{`latents_random_boundary`}{A growth mixture's random-effect
#'     covariance is degenerate in a class (a variance at its floor, or
#'     perfectly correlated random effects), or, with `residual_correlation`,
#'     the residual variance, process variance or process rate is on its
#'     bound, or a cluster random effect of [multilevel-random] or [lta-random-logits] has no spread; the standard errors of those parameters are not reported.}
#'   \item{`latents_quadrature`}{[fmm()] with categorical indicators or with
#'     `cluster`: the log likelihood still changes on a finer rule than the
#'     fit's own, so the integral over the factors is not settled; the message
#'     gives the change. With categorical indicators the fit is reported as
#'     not converged; with several factors, raise `integration_points`. With
#'     `cluster`, a cluster may be very large.}
#'   \item{`latents_quadrature_inaccurate`}{[growth-integration], [multilevel-random], [lta-random-logits]: four more
#'     quadrature points per random effect change the log likelihood at the estimates by more than 0.01; raise `integration_points` ([lta-random-logits] chooses its own number of points and warns when its finest rule still moves the log likelihood). With a Monte Carlo rule ([growth-integration]): the Monte Carlo standard error of the log likelihood at the estimates, from the fit's draws and independent ones of the same number, is above 0.1; raise the draws.}
#'   \item{`latents_quadrature_multimodal`}{[multilevel-random], [lta-random-logits]: integrating clusters over all the modes of their integrands changes the log likelihood by more than 0.01.}
#'   \item{`latents_singular_covariance`}{A growth mixture with correlated
#'     residuals met a marginal covariance that is numerically singular (a
#'     process variance far larger than the residual variance). During
#'     fitting this is treated as a rejected step; it reaches the caller only
#'     for parameter values supplied explicitly.}
#'   \item{`latents_unused_argument`}{A method that accepts `...` (several
#'     `plot()` methods, `summary()` of the fits and grids whose summary
#'     takes no `level` or `vcov_type`,
#'     `vcov()`, `predict()` and [descriptives()] of a data frame) was given
#'     an argument it does not use, or [multilpa()] or [lta()] was given a
#'     `count_model` or `count_dispersion` that changes nothing (no `count`
#'     indicator, or a dispersion option for a Poisson model). The call
#'     proceeds and the warning names the argument.}
#'   \item{`latents_unused_category`}{An ordinal indicator is a factor with
#'     levels never observed in the data. Their intercepts diverge, so Wald
#'     inference is refused; call `droplevels()` before fitting. It is a
#'     warning rather than an error because bootstrap refits keep the fitted
#'     categories.}
#'   \item{`latents_no_standard_errors`}{A message, not a warning: a table
#'     that includes standard errors by default could not compute them for
#'     this fit (a bound-active or unconverged fit, singular information, or a
#'     family or noise component without inference), so they are `NA` and the
#'     message gives the reason. Passing `data` to
#'     `get_results(x, "profiles")` or `"responses"` raises the underlying
#'     condition instead.}
#'   \item{`latents_unsupported_distribution`}{A non-normal `distribution`
#'     of [lpa()] was combined with something it does not take yet (missing
#'     indicator values, `known_class`, `defaults`), or a grid of
#'     [enumerate_lpa()] over distributions with an argument or a covariance
#'     structure those fits do not take. Also inherits from
#'     `latents_bad_argument`.}
#'   \item{`latents_unsupported_guideline`}{`get_checks(guideline = )` was
#'     given a guideline that does not apply to the fit, such as GRoLTS
#'     for a model that is not a trajectory model, or the list of Weller et
#'     al. for one that is no latent class or profile model. Also inherits from
#'     `latents_bad_argument`.}
#'   \item{`latents_no_flagged_effects`}{A refit of the flagged direct
#'     effects was requested, and the screen flags none.}
#'   \item{`latents_refit_failed`}{The refit with the flagged direct effects
#'     stopped; the message carries the cause, whose classes it also has.}
#'   \item{`latents_nothing_to_impute`}{[impute_from()] was given a fit whose
#'     data have no missing indicator value.}
#'   \item{`latents_unsupported_imputation`}{[impute_from()] was given a fit
#'     it cannot draw from: it needs a single-level latent profile or class
#'     model fitted with `missing = "fiml"`.}
#'   \item{`latents_imputation_failed`}{The bootstrap refit behind one
#'     imputation stopped; the message names the imputation and the cause.}
#'   \item{`latents_pseudo_class_failed`}{A pseudo-class draw of
#'     [three_step()] could not be analysed, or the draws do not report the
#'     same rows. Also inherits from `latents_pooling_failed`.}
#'   \item{`latents_class_tree_node`}{Warning: a node of [class_tree()]
#'     could not be split and was kept as a leaf; the message gives the node
#'     and the reason.}
#'   \item{`latents_cv_training`}{Warning: training fits of a
#'     cross-validated enumeration failed or warned. A candidate with a
#'     failed fold has `NA` cross-validation columns.}
#'   \item{`latents_influence_not_finite`}{Warning: the likelihood is not
#'     finite at the one-step deleted estimate of some units, whose
#'     likelihood displacement is `NA`.}
#'   \item{`latents_no_stationary`}{Warning: the intensity matrix of a
#'     continuous-time transition fit has no unique stationary distribution,
#'     so the `"stationary"` table holds `NA`.}
#' }
#'
#' @return Nothing; this page documents conditions rather than a function.
#' @examples
#' fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2,
#'            n_starts = 2, seed = 1)
#' # A fit made without `time` has no sequences; handle that by its class.
#' tryCatch(get_results(fit, "sequences"),
#'          latents_no_time = function(condition) {
#'   "No occasion ordering was specified for this fit."
#' })
#' # Every condition of the package can be caught and inspected the same way.
#' tryCatch(three_step(fit, faithful, "eruptions"),
#'          latents_bad_outcome = function(condition) conditionMessage(condition))
#' @name latents-conditions
NULL

#' Conditions raised for requests a model does not support
#'
#' @description
#' The condition classes latents raises when a model, an argument or a verb
#' does not cover what the call requests. They follow the contract of [latents-
#' conditions].
#'
#' @section Unsupported requests:
#' These are raised when the package does not implement the requested
#' analysis.
#' \describe{
#'   \item{`latents_unsupported_simulation`}{[simulate()] cannot draw from the
#'     fit (cross-level family, noise component, person-centred or -scaled
#'     indicators), or [monte_carlo()] cannot refit a model as specified
#'     (known classes, random-intercept transitions, additive or cross-level
#'     family, [fit_staged()], sampling design, `fixed` under another number
#'     of classes).}
#'   \item{`latents_unsupported_inference`}{Standard errors are not available
#'     for this fit. Raised by [parameter_inference()] for a fit made with
#'     `prior` (Wald method), for the cross-level families, for a covariate fit
#'     made by an older version, and for a fit recording a covariance
#'     structure code this version does not know; and by
#'     `parameter_inference(method = "bootstrap")` for an additive or
#'     covariate fit, a multilevel growth mixture, or a fit holding a
#'     measurement block through `fixed`, or a staged fit whose measurement
#'     was estimated on different data or has unknown provenance. Also raised by
#'     `vcov(scale = "unconstrained")` for a bootstrap covariance, and by the
#'     bootstrap, [bootstrap_lrt()] and seed sensitivity for a fit with a pair
#'     dependent in some classes only (`local_dependence = list(...)`); and
#'     by `compare_models(test = "vuong")` for known-class, membership-covariate
#'     and transition fits.}
#'   \item{`latents_unsupported_fit_statistic`}{A fit statistic was requested
#'     for a fit it is not defined or implemented for: [goodness_of_fit()]
#'     for continuous and categorical indicators together, missing
#'     continuous values or a noise component; it
#'     and [get_response_patterns()] for count indicators,
#'     membership covariates, transitions, two-level fits, direct effects on
#'     any indicator, sampling weights or a survey design (`strata`, `fpc`);
#'     [get_indicator_entropy()] for membership covariates, group classes, a
#'     noise component or a direct effect on a discrete indicator;
#'     [get_moment_residuals()] without continuous indicators, with missing
#'     continuous values, direct effects, centering or scaling, or a noise
#'     component; [score_tests()] outside its single-level, diagonal (EEI,
#'     VVI) or all-categorical scope, or for a fit with constraints, a
#'     parameter on its bound, a survey design or a prior.}
#'   \item{`latents_unsupported_prior`}{`multilpa(prior = )` was combined
#'     with an option the conjugate prior is not defined for: the VEE, EVE,
#'     VVE or EVV covariance structure (mclust defines none), categorical
#'     indicators, a `fixed` block, membership covariates, or missing
#'     indicator values; or `prior = bayes_constants()` was combined with an
#'     option its priors are not defined for here (see [bayes_constants()]),
#'     when it also inherits from `latents_bad_argument`.}
#'   \item{`latents_unsupported_noise`}{`multilpa(noise = TRUE)` was combined
#'     with more than one group class, categorical indicators, a `fixed`
#'     block, membership covariates or missing indicator values; or a fit with
#'     a noise component was given to a function that does not support one:
#'     [parameter_inference()], [three_step()], [r3step()], [bootstrap_lrt()],
#'     [starting_values()], bivariate residuals, [fit_staged()] or a
#'     posterior plot. Also raised by `predict()` for partially observed rows
#'     when the fitted model has a noise component, because its stored
#'     hypervolume does not define the required marginal noise density.}
#'   \item{`latents_bch_out_of_range`}{Warning from [three_step()] when the
#'     BCH weights give a categorical outcome a class probability outside
#'     `[0, 1]`, or a count outcome a negative class mean; it is reported
#'     without an interval or test.}
#'   \item{`latents_bad_weights`}{`weights` does not name a column, or its
#'     values are missing, negative, non-finite, vary within a unit, or are
#'     positive for fewer than two units.}
#'   \item{`latents_unsupported_weights`}{A weighted fit was given to a function
#'     or option that does not support sampling weights: [bootstrap_lrt()],
#'     `enumerate_regressions(bootstrap = )`, [three_step()], [r3step()],
#'     `prior` or `noise`; or a `vcov_type` other than `"robust"` was
#'     requested for it.}
#'   \item{`latents_unsupported_indicator`}{`ordinal` or `count` indicators
#'     were combined with an option that does not support them: membership
#'     covariates, `start`, `fixed`, `prior` or `noise`.}
#'   \item{`latents_pooling_failed`}{A fit or its inference failed for one
#'     imputation in [pool_imputations()], or the imputations' fits report
#'     different parameters. No imputation is dropped; the message names the
#'     imputation and gives the original reason.}
#'   \item{`latents_bootstrap_failed`}{Fewer than two resamples produced a
#'     usable fit. Raised by `parameter_inference(method = "bootstrap")`; the
#'     message gives the first reason a resample failed.}
#'   \item{`latents_no_free_parameters`}{The fit holds every parameter fixed,
#'     so there is no standard error to report. Raised by
#'     [parameter_inference()] and [vcov()].}
#'   \item{`latents_held_parameter`}{A parameter named in `parm` was held
#'     fixed by the fit and has no confidence interval. Raised by
#'     [confint()].}
#'   \item{`latents_unsupported_sensitivity`}{[sensitivity()] cannot refit the
#'     requested model or align its class labels: a membership-covariate fit,
#'     or a directly fitted fixed-measurement model whose original free
#'     starting values were not retained.}
#'   \item{`latents_unsupported_three_step`}{[three_step()] or [r3step()] was
#'     called on a fit the correction does not cover: a membership-covariate
#'     fit, whose classification errors depend on the predictors (the
#'     correction uses one unconditional error matrix); a multilevel growth
#'     mixture; a general [lta()] fit (occasion-varying, second-order or
#'     covariate transitions, occasion-specific measurement, a stayer class,
#'     or ordinal or count indicators), except that [r3step()] takes
#'     `initial_covariates` and `transition_covariates` for one with
#'     invariant measurement, one group class, no covariates and no stayer
#'     class; an additive, dispersion or cross-level [multilpa()] fit; or a
#'     mixture regression with observation classes. Also raised by
#'     `three_step(step_one = "estimated")` for a transition fit, a
#'     trajectory model, a staged fit or a fit holding a measurement block
#'     fixed, and for a fit with known classes by `invariance = "none"` or
#'     `step_one = "estimated"`.}
#'   \item{`latents_unsupported_bootstrap`}{[bootstrap_lrt()] was called on a
#'     person-centred fit, for which raw data cannot be simulated under the
#'     null model because the group baselines were removed before
#'     estimation; or on an [lta()] fit with `group_covariates`,
#'     `direct_effects` or partially invariant measurement, which it cannot
#'     yet simulate from; or the case bootstrap of an [lta()] fit with `cluster`.}
#'   \item{`latents_unsupported_tna`}{[get_tna()] or [get_group_tna()] was
#'     called on a general transition fit (an [lta()] fit with
#'     occasion-varying or covariate-dependent transitions, a second order,
#'     movers and stayers, or ordinal, count or weighted data), which has no
#'     single transition matrix; its transitions are given by
#'     `get_results(x, "transitions")`.}
#'   \item{`latents_unsupported_decoding`}{[get_viterbi()] or [get_filtered()]
#'     on an [lta()] fit with `random_intercept = TRUE`; [get_filtered()] also with `cluster`.}
#'   \item{`latents_no_plot`}{`plot(x, what = "all")` was called on an object
#'     whose plot method has no views to draw.}
#'   \item{`latents_no_time`}{A sequence table or function was requested for a
#'     fit made without `time`.}
#'   \item{`latents_unsupported_prediction`}{`predict()` was called on a
#'     latent transition fit with covariates, occasion-specific transitions
#'     or measurement, or known classes, or on a [joint-survival] fit, for which
#'     prediction is not implemented; the posterior probabilities of the
#'     fitted rows are `get_results(x, "posteriors")`.}
#'   \item{`latents_unsupported_scoring`}{[get_scoring()] was called on a
#'     fit whose classification rule has no scoring equations: a two-level
#'     model, a noise component, ordinal, count or censored indicators,
#'     direct effects, local dependence, known classes, or centred or scaled
#'     indicators. Also inherits `latents_bad_argument`.}
#'   \item{`latents_missing_package`}{A required package from `Suggests` is
#'     not installed. Raised by the plot functions when `ggplot2` is absent,
#'     by [get_tna()] and [get_group_tna()] when `tna` is absent, and by
#'     [pool_imputations()] for a `mids` object when `mice` is absent; the
#'     message names the package and how to install it.}
#' }
#' @return Nothing; this page documents [latents-conditions].
#' @seealso [latents-conditions]
#' @name latents-conditions-unsupported
NULL
