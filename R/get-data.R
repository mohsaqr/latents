#' Get results as data frames
#'
#' @description
#' `get_results()` extracts named result tables from a fitted model,
#' enumeration grid, model comparison, bootstrap test, starting-value set,
#' diagnostics result, or pooled imputations as data frames. Each object stores
#' several tables, so researchers can inspect parameter estimates,
#' classifications, or fit checks without writing custom extraction code. For
#' example, a researcher studying student engagement across courses might first
#' read the profile means and then check how sharp the classification is. Many
#' tables also have dedicated functions that accept the same objects, such as
#' [get_entropy()], [get_best()], or [get_tree()].
#'
#' @section When to use it:
#' Use `get_results()` when you already have a fitted model, a grid of
#' candidate models, a comparison, or a diagnostics result and want its tables
#' in standard data-frame form. The tables answer practical questions: which
#' indicators define each class, how strongly classes separate, how well
#' assignments agree with known labels, or which candidate model has the lowest
#' criterion.
#'
#' @section How to ask for it:
#' ```
#' get_results(fit)
#' get_results(fit, what = "profile_probabilities")
#' ```
#'
#' The first call returns the primary table and the second a table by its name.
#' The names are listed under Technical details.
#'
#' @section Reading the result:
#' For a quick check, `get_results(fit)` returns the primary table, and
#' `get_results(fit, what = "all")` returns the default collection. In most
#' tables, one row represents one unit, one class or profile, one pair, or one
#' candidate model, and columns name the relevant indices and estimates.
#'
#' Output tables print rounded under readable headers, with empty and repeated
#' columns hidden. Calling `as.data.frame()` on a returned table preserves
#' every column without rounding. Calling `print(x, html = TRUE)` opens the
#' table as a page, and knitted documents format it as a table. The caller's
#' `data` and the `assignments` print as they are.
#'
#' With `what = "all"`, tables are returned using default arguments. It leaves
#' out:
#'
#' * Tables the object cannot produce, such as sequence tables when `time` was
#'   not supplied.
#' * `"group_posteriors"` when a fit has fewer than two group classes.
#' * Tables made only on demand. These are the tables marked below as excluded
#'   from `"all"`, and `"recovery"` in other model families.
#'
#' @section Requirements:
#' `x` must be one of the supported objects, and `what` must be the full name
#' of one of its tables. A table-specific argument that the table does not
#' accept is refused. The exceptions are a cross-level fit and a transition or
#' family grid, which ignore it with a warning.
#'
#' @section Technical details:
#' The first eight sections describe the tables of fits from [lpa()], [lca()],
#' [multilpa()], or [multilca()], with or without membership covariates, and of
#' the basic transition model from [lta()]. Other [lta()] fits and other model
#' families (mixture regressions, growth mixtures, factor mixtures, survival
#' mixtures) have tables of their own, documented in [get-results-models].
#'
#' ## Measurement tables
#'
#' These tables describe the profiles.
#'
#' * `"profiles"`: Gaussian measurement parameters, with one row per profile
#'   and continuous indicator. Columns: `profile`, `indicator`, `mean`,
#'   `variance`, `standard_deviation`, `mean_standard_error`, and
#'   `variance_standard_error`. Accepts `scale` and `data`.
#' * `"responses"`: Categorical measurement parameters, with one row per
#'   profile, indicator, and category. Columns: `profile`, `indicator`,
#'   `category`, `probability`, `threshold`, and `probability_standard_error`.
#'   The threshold is `qlogis(P(y <= category))`, and `NA` for the last
#'   category. Accepts `data`.
#' * `"covariances"`: Pairwise indicator covariances, with one row per profile
#'   and ordered pair of continuous indicators. Columns: `profile`,
#'   `indicator`, `indicator_2`, and `covariance`. Under a diagonal structure
#'   the values off the diagonal are exact zeros.
#' * `"ordinal"`: Measurement parameters of ordinal indicators, with one row
#'   per profile, indicator, and category. Columns: `profile`, `indicator`,
#'   `category`, `probability`, `location`, and `location_standard_error`.
#'   `location` is the profile's location on the indicator's latent scale.
#'   Under `ordinal_model = "cumulative"` there is also `threshold`, the shared
#'   threshold minus the location, `NA` for the last category. Accepts `data`.
#' * `"count_means"`: Measurement parameters of count indicators, with one row
#'   per profile and indicator. Columns: `profile`, `indicator`, `mean`, and
#'   `standard_error`. Under a negative-binomial or zero-inflated `count_model`
#'   it adds `dispersion`, `inflation` (the structural-zero probability), and
#'   their standard errors. Accepts `data`.
#' * `"censored"`: Parameters of `censored` indicators, with one row per
#'   profile and indicator. Columns: `profile`, `indicator`, `censoring`,
#'   `lower`, `upper`, `mean`, `variance`, `standard_error`, and
#'   `variance_standard_error`. `lower` and `upper` are the censoring points,
#'   infinite on uncensored sides. `mean` and `variance` are those of the
#'   latent normal. Accepts `data`.
#'
#' ## Associations, covariates, and class proportions
#'
#' * `"local_dependence"`: Within-profile indicator associations when requested
#'   on the fit. Every row has `pair`, `kind`, `profile`, `item_1`, and
#'   `item_2`.
#'   * A categorical pair has one row per profile and category combination,
#'     named by `category_1` and `category_2`. `probability` is the joint
#'     probability, `independent` the product of the marginals, and `ratio`
#'     their ratio.
#'   * A continuous pair has one row per profile with `covariance` and
#'     `correlation`.
#' * `"direct_effects"`: Covariate effects on indicators when requested on the
#'   fit, with one row per effect. Columns: `indicator`, `covariate`,
#'   `estimate`, `standard_error`, `statistic`, `p_value`, `conf_low`, and
#'   `conf_high`.
#'   * Effects on categorical indicators have one row per non-reference
#'     category, named in `category` after `covariate`. They are log odds
#'     against the first category, and `"responses"` is then evaluated at
#'     covariate zero. `category` is `NA` for continuous indicators.
#'   * Effects that vary by class have one row per class, with `profile` in the
#'     first column.
#' * `"coefficients"`: Membership covariate estimates, for fits with
#'   `profile_covariates` or `group_covariates`. Columns: `level`, `outcome`,
#'   `term`, `parameter` (fixed to `"logit"`), and `estimate`. Standard errors
#'   come from [parameter_inference()].
#' * `"profile_probabilities"`: Class-profile probabilities, for fits without
#'   membership covariates or transitions. Columns: `group_class`, `profile`,
#'   `probability`, and `group_class_probability`.
#' * `"data"`: The data frame passed to the model, including unused columns. A
#'   saved fit contains this data; fits saved before `1.4.28` return only
#'   columns used by the model.
#'
#' ## Classification tables
#'
#' * `"assignments"`: Observation-level assignments. It holds the columns of
#'   the fitted data or of `data`, and adds these:
#'   * `profile`, any `group_class`, and `uncertainty`, one minus the assigned
#'     posterior.
#'   * `posterior_profile_*` columns.
#'   * `posterior_noise` for noise fits, where the noise component is profile
#'     `0`.
#' * `"posteriors"`: Posterior probabilities, with one row per observation and
#'   profile. Columns: `row`, `group`, `profile`, `posterior`, and `modal`.
#'   Excluded rows remain with `NA`. Accepts `format`.
#' * `"group_posteriors"`: Group-level posterior probabilities, with one row
#'   per group and group class. Columns: `group`, `group_size`,
#'   `log_likelihood`, `group_class`, `posterior`, and `modal`. Accepts
#'   `format`.
#' * `"counts"`: Effective class sizes from summed posteriors, with one row per
#'   level and class. Columns: `level`, `class`, `effective_count`, and
#'   `effective_proportion`.
#' * `"classification"`: Classification summaries, with one row per level and
#'   class. Columns: `level`, `class`, `n_modal`, `proportion_modal`,
#'   `estimated_n`, `estimated_proportion`, `average_posterior`, and
#'   `odds_correct_classification`. Accepts `level`.
#' * `"average_posteriors"`: The mean posterior for every class among the units
#'   assigned to each class, summing to `1` within each assigned class.
#'   Columns: `level`, `assigned_class`, `class`, `n_assigned`, and
#'   `average_posterior`. Accepts `level`.
#' * `"classification_errors"`: The probability that a unit of one true class
#'   is assigned to another. Columns: `level`, `true_class`, `assigned_class`,
#'   and `probability`. Accepts `level`.
#' * `"bch_weights"`: BCH adjustment weights, which invert the classification
#'   errors. Columns: `level`, `unit`, `assigned_class`, `class`, and `weight`.
#'   Accepts `level`.
#' * `"entropy"`: Classification entropy by level. Columns: `level`,
#'   `n_classes`, `n_units`, `entropy_sum`, and `relative_entropy`.
#'
#' In `"assignments"`, a fitted column named like one of the added columns
#' becomes `<name>_data`; a `data` with such a column is refused. The table
#' accepts `data` and `truth`. With `drop_empty = TRUE`, empty rows receive
#' `NA` profile while keeping a group class supported by other rows.
#'
#' Under covariates, `"classification_errors"` and `"bch_weights"` are marginal
#' over units. Neither table, nor `"residuals"`, is available for a fit with a
#' noise component.
#'
#' ## Fit and starting-value tables
#'
#' * `"model"`: One-row fit summary covering dimensions, likelihood, parameter
#'   counts, criteria, convergence, and boundary status.
#' * `"information_criteria"`: One row of fit criteria in a common layout
#'   across families. Accepts `format` and `definitions`.
#' * `"replication"`: One-row start summary reporting runs, screened,
#'   converged, failed, and `n_best_replicated`, the starts within `tolerance`
#'   of the best log likelihood.
#' * `"starts"`: Per-start optimization log. Columns: `start`,
#'   `log_likelihood`, `converged`, `iterations`, `error`, and the recorded
#'   `boundary`.
#'   * Under `search = "emEM"` it adds `kind`, `stage` (`"final"` or
#'     `"screened"`), and `screened_log_likelihood`.
#'   * Under [bayes_constants()] it adds `log_posterior`, and
#'     `screened_log_posterior` replaces `screened_log_likelihood`.
#' * `"stages"`: Estimation stages, for fits without membership covariates or
#'   transitions, with two rows for [fit_staged()]. Columns: `stage`,
#'   `group_classes`, `fixed`, `log_likelihood`, `parameters`,
#'   `parameters_with_measurement`, and `converged`.
#' * `"gaussian_diagnostics"`: For fits with continuous indicators, one row per
#'   Gaussian component. It describes the component's posterior mass,
#'   concentration, and variances relative to the data, with no cutoff or
#'   effect on start selection. Columns: `context`, `profile`, `gaussian_mass`,
#'   `positive_rows`, `weight_effective_n`, `min_variance_ratio`,
#'   `min_standardized_eigenvalue`, and `boundary`.
#'
#' ## Sequence and transition tables
#'
#' Fits with `time` have two tables:
#'
#' * `"sequences"`: Occasion-ordered assignments, with `group`, `group_class`,
#'   `time`, and `profile`. Accepts `format`.
#' * `"sequence_summary"`: Summaries per group class. Columns: `group_class`,
#'   `groups`, `observations`, `mean_length`, `median_length`, `shortest`,
#'   `longest`, `complete`, and `gaps`.
#'
#' [lta()] fits have three more:
#'
#' * `"transitions"`: Transition probabilities and counts, with one row per
#'   group class and ordered pair of profiles. Columns: `group_class`, `from`,
#'   `to`, `probability`, `expected_count`, `origin_expected_count`,
#'   `supported`, `stable`, `estimated`, and `group_class_probability`. Accepts
#'   `estimated` and `stable`.
#' * `"initial"`: Initial states, with one row per group class and profile.
#'   Columns: `group_class`, `profile`, `probability`, `prevalence`, and
#'   `group_class_probability`.
#' * `"sequence_lengths"`: One row per group. Columns: `group`, `group_class`,
#'   `occasions`, `observations`, and `complete`.
#'
#' ## Separation of the profiles
#'
#' `"separation"` gives pairwise profile effect sizes, for a profile or class
#' fit without membership covariates. Delta-method standard errors and
#' confidence intervals come from [parameter_inference()]. Columns: `from`,
#' `to`, `indicator`, `measure`, `estimate`, `standard_error`, `conf_low`, and
#' `conf_high`, for `to` against `from`. It accepts `data`, `level` (default
#' `0.95`), and `vcov_type`, and is excluded from `"all"`.
#'
#' Continuous indicators have these values of `measure`:
#'
#' * `"smd"`: The standardized mean difference
#'   `(mean_to - mean_from) / sqrt((variance_from + variance_to) / 2)`, per
#'   pair and indicator.
#' * `"mahalanobis"`: The distance on the average of the two profiles'
#'   covariances, with `indicator` missing.
#' * `"overlap"`: The area under the smaller of the two normal densities, per
#'   pair and indicator. It equals `2 * pnorm(-abs(smd) / 2)` for equal
#'   variances.
#' * `"bhattacharyya"`: The integral of the root of the product of densities,
#'   with `indicator` missing. It is `1` for identical densities and never
#'   below overlap.
#'
#' Categorical indicators have these:
#'
#' * `"log_odds_ratio"`, `"odds_ratio"`, and `"risk_difference"`: For an
#'   indicator with two categories, about the second category.
#' * `"total_variation"`: For more than two categories, half the sum of
#'   absolute probability differences. For two categories it would be the
#'   absolute risk difference.
#'
#' Some indicators have no rows: ordinal indicators, categorical indicators
#' with direct effects, and indicators in `local_dependence`. The table is not
#' available for a fit with direct effects on a continuous, ordinal, or count
#' indicator.
#'
#' The intervals are formed on different scales:
#'
#' * Difference and log-odds-ratio intervals are symmetric.
#' * Distance and odds-ratio intervals are formed on the log scale.
#' * Overlap, Bhattacharyya, and total-variation intervals are formed on the
#'   logit scale.
#'
#' Three cautions apply:
#'
#' * Small-sample `smd` is skewed, so bootstrap intervals are preferable.
#' * `total_variation` lacks a delta-method error when probabilities tie.
#' * Estimated overlap or Bhattacharyya values are biased downward in small
#'   samples, because estimated profiles separate more than true ones. In
#'   simulations with 145 persons and 19 parameters, the bias was a quarter to
#'   half of their standard error, and coverage was 0.90 to 0.97.
#'
#' ## Identification and influence
#'
#' These three tables are for plain [lpa()] or [lca()] fits and are excluded
#' from `"all"`.
#'
#' `"identification"` checks whether the data can tell the parameters apart,
#' with one row per evaluation point: `"estimate"`, then `"random_1"`, and so
#' on. `rank` is that of the Jacobian, the matrix of first derivatives with
#' respect to the free parameters. The derivatives are those of the
#' response-pattern probabilities in a latent class model, and of the unit
#' scores in a profile model. Its columns are:
#'
#' * `point`, `n_parameters`, `rank`, `deficiency`, and `identified`.
#' * `singular_1` to `singular_3`, the three smallest singular values, and
#'   `singular_max`.
#' * `null_parameters`, the coordinates that load on a null direction.
#'
#' It accepts `n_points` (default `5` random parameter values), `seed`, and
#' `tol` (default `1e-8`, relative to the largest singular value).
#'
#' `"unit_log_likelihood"` has the log-likelihood contribution of each unit.
#' Its columns are `unit` (the row of the data) and `log_likelihood`, which
#' sums to the total log likelihood.
#'
#' `"influence"` shows how much the fit depends on each unit, by leaving one
#' unit out at a time. Its columns are:
#'
#' * `unit` and `log_likelihood`.
#' * `likelihood_displacement`: Twice the drop of the full-data log likelihood
#'   at the estimate without the unit.
#' * `cooks_distance`: The parameter shift in the observed-information metric,
#'   without dividing by the parameter count. It is computed in the free
#'   coordinates, which are means, log variances, and logits, so values depend
#'   on the parameterization beyond first order.
#' * `method`.
#'
#' Its argument `method` takes one of two values:
#'
#' * `"one_step"` (default): Works from the unit's score and the information.
#' * `"exact"`: Solves every leave-one-out estimate, for small samples.
#'
#' ## Bivariate residuals
#'
#' `"residuals"` tests, pair by pair, whether indicators are independent within
#' a profile, using posterior weights. There is one row per pair and profile,
#' or per pair with `by = "overall"`. It accepts `data`, `by`, and `adjust`.
#' Its columns are:
#'
#' * `profile`, `indicator_1`, `indicator_2`, and `kind`.
#' * `observed`, `expected`, `residual`, and `effective_n`.
#' * `statistic`, `df`, `p_value`, and `p_adjusted`.
#'
#' The test depends on the `kind` of the pair:
#'
#' * `"gaussian"`: Compares posterior-weighted and model-implied residual
#'   correlations. The statistic is the difference of their Fisher transforms
#'   times `sqrt(effective_n - 3)`, referred to the normal distribution.
#' * `"categorical"`: Categorical or ordinal pairs. The statistic is the
#'   Pearson chi-square of the posterior-weighted table against the model's,
#'   and `observed` and `expected` are Cramer's V. The statistic is the
#'   bivariate residual of Latent GOLD times `df = (R - 1)(C - 1)`. The
#'   reference ignores that the model's table is estimated from the same data
#'   and can be conservative.
#' * `"mixed"` and `"count"`: Report posterior-weighted correlations of the
#'   values against zero, without a test. A categorical indicator enters by its
#'   category numbers, and an indicator with direct effects by its departures
#'   from the row's class expectation.
#'
#' One case differs. Under `by = "overall"` for a single-level profile fit
#' without covariates, direct effects, or weights, a Gaussian-categorical pair
#' reports a score statistic. It concerns the effects of the categories on the
#' mean of the Gaussian indicator that the model leaves out.
#'
#' The statistic is `sum_m g_m^2 / (-h_mm)` with `df = categories - 1` and no
#' `p_value`. Here `g_m` and `h_mm` are the first and second derivative of the
#' log likelihood in the effect of category `m` at zero. It is the bivariate
#' residual of Latent GOLD times `df`. The categories are taken one at a time,
#' so there is no exact chi-square reference.
#'
#' Adjusted `p_adjusted` values apply across tested pairs, and weighted fits
#' return descriptive columns only.
#'
#' ## Weights and known classes
#'
#' Under sampling weights, population quantities across fit and grid tables use
#' the weights:
#'
#' * Counts, proportions, average posteriors, and odds of correct
#'   classification.
#' * Entropy, classification errors, and BCH weights.
#' * Criteria, and the `mass` of the tree.
#'
#' Modal counts count positive-weight units unweighted. Zero-weight units keep
#' rows and posteriors without entering statistics.
#'
#' With `known_class` in [lpa()] or [lca()], the profile and classification
#' tables add a `known_class` column. The table `"known_classes"` holds `n` and
#' `proportion`. Under `invariance = "none"` the profiles are numbered
#' separately. Such a fit has no `"counts"`, `"classification_errors"`,
#' `"bch_weights"`, or `"residuals"` table. Mixture regressions and growth
#' mixtures stack tables similarly (see [known-classes-mixture]).
#'
#' ## Enumeration grids
#'
#' Grids from [enumerate_lpa()], [enumerate_lca()], or [enumerate_classes()]
#' provide these tables. [get_candidates()], [get_best()], [get_deltas()],
#' [get_knees()], and [get_tree()] give the tables of the same names directly.
#'
#' * `"candidates"`: One row per candidate, including failures. Accepts
#'   `cutoff` (default `0.8`) for `avepp_below`, which counts a class with no
#'   assigned unit. [get_candidates()] drops the columns that are empty in
#'   every row. The table holds:
#'   * `candidate`, class counts, `model`, log likelihood, and parameter count.
#'   * Criteria under both conventions, both entropies, and each level's AvePP
#'     summaries.
#'   * Convergence, boundary, replication, and Gaussian diagnostics.
#'   * `warnings` and `error`.
#' * `"best"`: The lowest-criterion converged candidate per criterion and
#'   sample-size convention. Its older alias `"criteria"` is still in `"all"`.
#' * `"classification"`: Candidate classification rows with `candidate`, class
#'   counts, `model`, fit classification columns, and `relative_entropy`.
#' * `"deltas"`: The decrease of one criterion from the converged candidate
#'   with one fewer profile (`delta_profile`) or group class
#'   (`delta_group_class`). It is positive when this candidate is lower and
#'   `NA` without that neighbour.
#' * `"knees"`: For each line of the grid along profiles, group classes, or
#'   parameters, the candidate furthest below the chord of the line
#'   (`knee_candidate`). This is a simplified Kneedle rule. It needs three
#'   candidates for a knee and four for `stable`.
#' * `"tree"`: The class flows of [plot_tree()], with one row per pair of
#'   classes in consecutive rows of a tree. `mass` is the share of all units
#'   the two classes share, summed over the products of their posteriors.
#'   Accepts `n_group_classes`, `n_profiles` (`n_classes` on regression grids),
#'   `model`, `candidates`, `from`, `to`, and `level` (default
#'   `"individuals"`).
#' * `"lmr"`: Vuong-Lo-Mendell-Rubin and adjusted Lo-Mendell-Rubin tests,
#'   described below. Excluded from `"all"`.
#'
#' `"deltas"` and `"knees"` take the criterion in `using` (default
#' `"bic_groups"`). They are evidence on that one criterion, and neither
#' selects a model.
#'
#' `"lmr"` has one row per pair of converged candidates that differ by one
#' profile or one group class at the same structure. Its columns are:
#'
#' * `direction`, `null_candidate`, `alternative_candidate`, and the
#'   alternative's class counts and `model`.
#' * `n_units`, `parameters_added`, `lr`, and `vlmr_p`.
#' * `adjusted_lr`, which is
#'   `lr / (1 + 1 / (parameters_added * log(n_units)))`, and `almr_p`.
#' * `reference_mean`, `reference_sd`, and `note`.
#'
#' The reference distribution is a chi-square weighted by the eigenvalues of
#' Vuong's matrix, computed with Imhof's method. A pair with a singular
#' information matrix or a boundary candidate has `NA` and the reason in
#' `note`.
#'
#' Other grids have fewer tables:
#'
#' * Transition grids (`enumerate_classes(time = )`) and family grids
#'   (`enumerate_classes(family = )`) have `"candidates"`, `"best"`, and
#'   `"tree"`, which is not in `"all"`. `"best"` has one row and accepts
#'   `criterion`: `"bic"` (default), `"aic"`, or `"bic_individual"`.
#' * Regression grids from [enumerate_regressions()] have three tables:
#'   * `"fit"`: One row per candidate, with `note` and with `best_bic`, which
#'     is `TRUE` for the converged candidate with the lowest BIC.
#'   * `"tree"`: As above, using `n_classes`.
#'   * `"model"`: The fitted model object selected by `n_classes` and
#'     `n_group_classes` (default `1`), not in `"all"`. Other grids and
#'     comparisons give models through [get_candidate()].
#'
#' ## Other objects
#'
#' * [compare_models()]: `"comparison"`, with one row per model, and
#'   `"classification"`, only when all models are profile, class, covariate, or
#'   transition fits.
#' * [bootstrap_lrt()]: `"test"`, with one row, and `"replicates"`, with one
#'   row per simulated dataset.
#' * [starting_values()]: `"profiles"`, `"responses"`,
#'   `"profile_probabilities"`, and `"covariances"`. They contain estimates
#'   only, without standard errors or thresholds.
#' * [diagnostics()]: `"entropy"`, `"classification"`, `"average_posteriors"`,
#'   `"replication"`, `"checks"` (from [get_checks()]), and `"residuals"`. The
#'   last is for profile, class, or basic transition fits, with or without
#'   known classes.
#'
#' ## Table arguments
#'
#' * `data`: Observation-level data in fitted order; `NULL` uses stored
#'   columns. Standard errors for `"profiles"` and `"responses"` come from
#'   [parameter_inference()] on these data. Where they cannot be computed, they
#'   are `NA` when `data` is omitted, and the call is refused when it is given.
#' * `scale`: For `"profiles"`.
#'   * `"raw"` (default): The values as fitted.
#'   * `"standardized"`: Deviations from the grand mean in population
#'     standard-deviation units, weighted without zero-weight rows when
#'     weighted.
#' * `format`: The layout of a table.
#'   * For posterior tables and `"sequences"`: `"long"` (default) has one row
#'     per unit and class, and `"wide"` one row per unit.
#'   * For `"information_criteria"`: `"wide"` (default) has one row, and
#'     `"long"` one row per criterion and convention.
#' * `level`: `"individuals"`, `"groups"`, or `"both"` for classification
#'   tables. `NULL` gives `"both"` with at least two group classes, and
#'   otherwise `"individuals"`. For `"separation"` and in other model families
#'   it is the confidence level (default `0.95`).
#' * `truth`: Known label columns for `"assignments"`, which then returns a
#'   cross-tabulation, described below.
#' * `by`: For `"residuals"`, `"profile"` (default) or `"overall"`.
#' * `adjust`: For `"residuals"`, the `stats::p.adjust()` correction across the
#'   pairs. The default is `"BH"`, and `"none"` applies no correction.
#' * `definitions`: For long `"information_criteria"`, `TRUE` adds formulas and
#'   references (default `FALSE`).
#' * `estimated` and `stable`: For `"transitions"` of a basic transition fit.
#'   `NULL` keeps all rows, and `FALSE` keeps the rows that `TRUE` leaves out.
#'   * `estimated = TRUE`: Keeps the rows estimated from observed occupancy.
#'   * `stable = TRUE`: Keeps the diagonal staying cells.
#'
#' With `truth`, there is one row per class and truth value, with `assignment`,
#' `class`, `truth`, `value`, `n`, and `proportion`. `proportion` is the share
#' of units with that value in that class. Excluded units stand under
#' `class = NA`. The `assignment` is `group_class` for a truth constant within
#' every group of a fit with group classes, and `profile` otherwise. Labels are
#' arbitrary, so a value assigned mostly to a differently labelled class is
#' relabelling.
#'
#' ## Information criteria
#'
#' The formulas use `q` free parameters, sample size `n`, log likelihood `L`,
#' and classification entropy `EN`:
#'
#' * `deviance = -2L`
#' * `aic = -2L + 2q`
#' * `bic = -2L + q log(n)`
#' * `sabic = -2L + q log((n + 2) / 24)`
#' * `caic = -2L + q (log(n) + 1)`
#' * `awe = -2(L - EN) + 2q (1.5 + log(n))`
#' * `icl = -2L + q log(n) + 2 EN`
#' * `kic = -2L + 3(q + 1)`, computed as in tidyLPA
#' * `aic3 = -2L + 3q`, the AIC3 of Latent GOLD
#' * `clc = -2L + 2 EN`, which uses the entropy sum, so it is not comparable
#'   with the CLC of tidyLPA
#'
#' `EN` is complete-data soft entropy. In two-level fits it is the group-class
#' entropy plus the within-group profile entropy.
#'
#' Sample-size criteria are reported with `n` the number of groups (`"groups"`)
#' and with `n` the number of rows (`"individuals"`). The two are equal in a
#' single-level model. Use one convention across candidates; transition fits
#' keep one entropy per level. Empty rows, empty groups, and zero-weight units
#' do not enter `n` or entropy.
#'
#' ## Classification quality
#'
#' Odds of correct classification equal `(p / (1 - p)) / (r / (1 - r))` from
#' average posterior `p` and estimated proportion `r`. Near one, the
#' classification is no better than the class proportions. Five is a
#' conventional benchmark, not a test. The odds are `NA` for missing or zero
#' `p` or for `r` of zero or one, and `Inf` for `p = 1` at interior `r`.
#'
#' Relative entropy is `1 - entropy_sum / (n log K)` in `[0, 1]`, higher
#' meaning sharper classification. It is `NA` for one class. The
#' `"classification"` table reports individuals only when there are no group
#' classes.
#'
#' @param x The object whose table you want to extract. It accepts a fitted
#'   model, an enumeration grid, a model comparison, a bootstrap test, a
#'   starting-value set, a diagnostics result, or pooled imputations. It also
#'   accepts the `summary()` output of a fitted model, profile or class grid, or
#'   bootstrap test. A `summary()` object holds the tables that `"all"` returns,
#'   and these take no further arguments.
#' @param what The name of the table to return. Names must match in full rather
#'   than by prefix.
#'   * `NULL` (default): The object's primary table, which matches
#'     `as.data.frame(x)` and is the first table listed for that object below. A
#'     general transition fit returns `"transitions"`. A profile or class fit
#'     without continuous indicators returns the first available table among
#'     `"responses"`, `"ordinal"`, `"count_means"`, `"censored"`, `"positive"`,
#'     and `"proportion"`.
#'   * `"all"`: A named list of every default table the object builds.
#' @param ... Additional arguments forwarded to the requested table. Each
#'   table's entry below and the Table arguments section list the accepted names
#'   and their effects. A name the table does not accept is refused, except that
#'   a cross-level fit and a transition or family grid ignore it with a warning.
#' @return
#' For a single table, a data frame structured as described above. For
#' `what = "all"`, a named list of data frames built with default arguments,
#' omitting unavailable and on-demand tables.
#' @seealso
#' `as.data.frame()`, `summary()`, [diagnostics()], [get_checks()],
#' [get_entropy()], [get_classification()], [get_avepp()], [get_residuals()],
#' [get_replication()], [get_candidates()], [get_best()], [get_deltas()],
#' [get_knees()], [get_tree()].
#' @examples
#' fit <- multilpa(
#'   course_engagement,
#'   vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'   id = "student", n_profiles = 2, n_group_classes = 2, n_starts = 4,
#'   seed = 1
#' )
#' get_results(fit)
#' get_results(fit, what = "profile_probabilities")
#' get_results(fit, what = "entropy")
#' names(get_results(fit, what = "all"))
#'
#' # Compare estimated assignments with the generating classes at both levels.
#' get_results(fit, what = "assignments", data = course_engagement,
#'             truth = c("engagement", "student_type"))
#' @export
get_results <- function(x, what = NULL, ...) {
  UseMethod("get_results")
}

#' @noRd
#' @export
get_results.default <-function(x, what = NULL, ...) {
  stop(errorCondition(sprintf(
    "`get_results()` has no method for an object of class %s.",
    paste(sprintf("`%s`", class(x)), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' @noRd
#' @export
get_results.multilpa <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.multilpa_covariates <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.multilpa_transitions <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}


#' @noRd
#' @export
get_results.multilpa_enumeration <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.latents_comparison <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.multilpa_bootstrap_lrt <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.multilpa_start <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.multilpa_diagnostics <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.summary_multilpa <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.summary_multilpa_covariates <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}


#' @noRd
#' @export
get_results.summary_multilpa_transitions <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.summary_multilpa_enumeration <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' @noRd
#' @export
get_results.summary_multilpa_bootstrap_lrt <-function(x, what = NULL, ...) {
  .multilpa_dispatch_table(x, what, list(...))
}

#' Coerce an object of this package to its primary table
#'
#' The one body behind every `as.data.frame()` method here, so no class can
#' coerce to something other than the first entry of its own catalogue.
#'
#' @param x The object.
#' @param row.names The caller's `row.names`.
#' @param extra `list(...)` as the method received it, which must be empty.
#' @return A base `data.frame`.
#' @noRd
.multilpa_coerce <- function(x, row.names, extra) {
  .multilpa_reject_extra_arguments(
    extra, "as.data.frame()",
    "It coerces to the primary table; get_results(x, what = ) has the others.")
  # A base data frame: the unrounded table, under its column names.
  result <- as.data.frame(get_results(x))
  row.names(result) <- row.names
  result
}

#' Resolve one `what` against an object's catalogue and build that table
#'
#' The single place `what` is matched, arguments are checked and a table is
#' built, so every method is the same three words and no class can drift from
#' the shared contract.
#'
#' @param x The object.
#' @param what The caller's `what`, possibly `NULL`.
#' @param extra `list(...)` as the method received it.
#' @return A `data.frame`, or a named list of them for `what = "all"`.
#' @noRd
.multilpa_dispatch_table <- function(x, what, extra) {
  catalogue <- .multilpa_catalogue(x)
  if (is.null(what)) what <- .multilpa_primary_table(x, names(catalogue))
  what <- .multilpa_match_table(what, names(catalogue))
  if (identical(what, "all")) {
    return(.latents_relabel(.multilpa_all_tables(x, catalogue, extra), x))
  }
  entry <- catalogue[[what]]
  .multilpa_check_table_arguments(what, entry$args, extra)
  .latents_relabel(
    do.call(entry$build, c(list(x), extra[intersect(names(extra), entry$args)])), x,
    what)
}

#' The primary table of an object: what `get_results(x)` and
#' `as.data.frame(x)` return
#'
#' The first catalogue entry, except for a fitted model without continuous
#' indicators, whose profile-mean table would be empty: its primary table is
#' the first of its categorical, ordinal and count tables that it has.
#'
#' @param x The object.
#' @param choices The catalogue's names.
#' @return A single table name.
#' @noRd
.multilpa_primary_table <- function(x, choices) {
  stopifnot("`choices` must name at least one table" =
              is.character(choices) && length(choices) > 0L)
  first <- choices[[1L]]
  if (!identical(first, "profiles") || .multilpa_any_summary(x) ||
      !.multilpa_any_fit(x) || length(.multilpa_continuous_names(x)) > 0L) {
    return(first)
  }
  carried <- c(responses = length(x$response_probabilities) > 0L,
               ordinal = !is.null(x$extra_data$ordinal),
               count_means = !is.null(x$extra_data$count),
               censored = !is.null(x$extra_data$censored),
               positive = !is.null(x$extra_data$positive),
               proportion = !is.null(x$extra_data$proportion))
  available <- names(carried)[carried & names(carried) %in% choices]
  if (length(available) == 0L) first else available[[1L]]
}

#' Match a requested table name against what an object offers
#'
#' Exact matching rather than `match.arg()`'s partial matching: the catalogues
#' run to nineteen entries and share prefixes -- `starts`, `stages`,
#' `sequences`, `sequence_summary` -- so a partial match would resolve to
#' whichever happened to come first. The refusal lists every available name, so
#' nothing is lost by being exact.
#'
#' @param what The caller's `what`, possibly `NULL`.
#' @param choices The catalogue's names.
#' @return A single table name, or `"all"`.
#' @noRd
.multilpa_match_table <- function(what, choices) {
  if (is.null(what)) return(choices[1L])
  .latents_require("`what` must be a single table name, or NULL for the first one" =
                     is.character(what) && length(what) == 1L && !is.na(what))
  if (identical(what, "all") || what %in% choices) return(what)
  # An earlier name of a table still finds it, so scripts written against a
  # released version keep working.
  aliases <- c(criteria = "best")
  if (what %in% names(aliases) && aliases[[what]] %in% choices) return(aliases[[what]])
  stop(errorCondition(sprintf(
    "`what = \"%s\"` is not a table of this object. It has %s, and \"all\".",
    what, paste(sprintf("\"%s\"", choices), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Refuse an argument the requested table does not take
#'
#' A dropped argument returns a table that answers a different question from
#' the one asked, and does so without a word. Naming it back costs the caller
#' one correction and saves them a wrong number.
#'
#' @param what The table name, for the message.
#' @param accepted The argument names that table takes.
#' @param extra `list(...)` as the method received it.
#' @return `NULL`, invisibly, when there is nothing to refuse.
#' @noRd
.multilpa_check_table_arguments <- function(what, accepted, extra) {
  if (length(extra) == 0L) return(invisible(NULL))
  supplied <- names(extra) %||% rep("", length(extra))
  unknown <- is.na(match(supplied, accepted)) | !nzchar(supplied)
  if (!any(unknown)) return(invisible(NULL))
  labels <- ifelse(nzchar(supplied[unknown]),
                   sprintf("`%s`", supplied[unknown]), "an unnamed argument")
  takes <- if (length(accepted) == 0L) "takes no further arguments" else
    sprintf("takes %s", paste(sprintf("`%s`", accepted), collapse = ", "))
  stop(errorCondition(sprintf("`what = \"%s\"` does not use %s; it %s.",
                              what, paste(labels, collapse = ", "), takes),
                      class = "latents_bad_argument", call = NULL))
}

#' Classed refusals that mean "this object has no such table"
#'
#' `what = "all"` walks the whole catalogue, and some of its entries cannot be
#' built for every object: a fit made without `time` has no sequences, a fit
#' without discrete group classes has no bivariate residuals. Those are refusals about
#' the object, not failures, and `"all"` leaves the table out. Every other
#' condition propagates, so a genuine defect is never swallowed.
#'
#' @return A character vector of condition classes.
#' @noRd
.multilpa_absent_table_conditions <- function() {
  c("latents_no_time", "latents_no_group_classes",
    "latents_no_indicator_data", "latents_incomplete_fit",
    "latents_no_continuous", "latents_no_categorical",
    # A fit whose classes cannot be separated has no three-step correction to
    # report, which is a fact about the fit and not a reason for `summary()`
    # to fail.
    "latents_inseparable_classes",
    # A noise component has no classification-error correction yet.
    "latents_unsupported_noise",
    # A grid with one solution per model has no tree.
    "latents_no_tree",
    # A fit without locally dependent pairs has no table of them.
    "latents_no_local_dependence",
    # Nor does a fit without direct effects.
    "latents_no_direct_effects")
}

#' Build every table an object can produce
#'
#' @param x The object.
#' @param catalogue Its catalogue.
#' @param extra `list(...)`, which must be empty.
#' @return A named list of `data.frame`s, without the ones this object has not.
#' @noRd
.multilpa_all_tables <- function(x, catalogue, extra) {
  .multilpa_check_table_arguments("all", character(), extra)
  absent <- .multilpa_absent_table_conditions()
  catalogue <- Filter(function(entry) !isFALSE(entry$in_all), catalogue)
  tables <- lapply(catalogue, function(entry) {
    # Errors only: a table that warns is still a table, and the warning is the
    # fit's own, so it is left to reach the caller who asked for every table.
    tryCatch(entry$build(x), error = function(condition) {
      if (inherits(condition, absent)) return(NULL)
      stop(condition)
    })
  })
  Filter(Negate(is.null), tables)
}

#' The tables an object offers, and the arguments each of them takes
#'
#' One definition per table, shared by `what = <name>` and by `what = "all"`,
#' so the two cannot return differently built versions of the same table. The
#' first entry is the object's primary table, which is what `as.data.frame()`
#' and a `NULL` `what` return.
#'
#' A table the family defines but this particular object cannot produce stays
#' in the catalogue and raises its classed condition, so the refusal names the
#' reason. A table another family defines is absent, and the refusal lists what
#' this one has.
#'
#' @param x The object.
#' @return A named list of `list(build =, args =)` entries, in reporting order:
#'   the measurement model, then the mixing structure, then the unit-level
#'   tables, then the diagnostics, then the sequence tables, then provenance.
#' @noRd
.multilpa_catalogue <- function(x) {
  if (inherits(x, "multilpa_enumeration")) {
    return(list(
      candidates = .multilpa_table(
        function(x, cutoff = 0.8) .multilpa_enumeration_grid(x, cutoff),
        "cutoff"),
      best = .multilpa_table(
        function(x) .multilpa_enumeration_minima(.multilpa_enumeration_grid(x))),
      criteria = .multilpa_table(
        function(x) .multilpa_enumeration_minima(.multilpa_enumeration_grid(x))),
      classification = .multilpa_table(.multilpa_enumeration_classification),
      deltas = .multilpa_table(
        function(x, using = "bic_groups") .latents_deltas_table(x, using), "using"),
      knees = .multilpa_table(
        function(x, using = "bic_groups") .latents_knees_table(x, using), "using"),
      tree = .multilpa_table(.latents_tree_table, .latents_tree_arguments()),
      # Every candidate's information matrix: computed when asked for, not by
      # get_results(x, "all") or summary().
      lmr = .multilpa_table(.latents_lmr_table, in_all = FALSE)))
  }
  if (inherits(x, "multilpa_known_class")) return(.latents_known_catalogue(x))
  if (inherits(x, "latents_comparison")) {
    catalogue <- list(comparison = .multilpa_table(function(x) {
      attr(x, "models") <- NULL
      x
    }))
    models <- attr(x, "models")
    if (is.null(models) || all(vapply(models, .latents_comparison_measurement_fit,
                                    logical(1)))) {
      catalogue$classification <- .multilpa_table(.latents_comparison_classification)
    }
    return(catalogue)
  }
  if (inherits(x, "multilpa_bootstrap_lrt")) {
    return(list(
      test = .multilpa_table(.multilpa_bootstrap_test_frame),
      replicates = .multilpa_table(function(x) x$replicates)))
  }
  if (inherits(x, "multilpa_start")) {
    return(list(
      profiles = .multilpa_table(.multilpa_start_profile_frame),
      responses = .multilpa_table(.multilpa_start_response_frame),
      profile_probabilities = .multilpa_table(.multilpa_start_probability_frame),
      covariances = .multilpa_table(.multilpa_start_covariance_frame)))
  }
  if (inherits(x, "multilpa_diagnostics")) {
    # The entropy table stays the default (as in 0.9.21); the checks follow.
    tables <- list(
      entropy = .multilpa_table(function(x) x$entropy),
      classification = .multilpa_table(function(x) x$classification),
      average_posteriors = .multilpa_table(function(x) x$average_posteriors),
      residuals = .multilpa_table(.multilpa_diagnostic_residuals),
      # A diagnostics object saved before 0.97.5 has no stored table.
      replication = .multilpa_table(function(x) {
        x$replication %||% .multilpa_replication_table(x$fit)
      }),
      checks = .multilpa_table(function(x) x$checks))
    # The family tables a fit did not produce (a family without the profile
    # classification tables, or an object saved before the checks) are absent.
    present <- c(checks = !is.null(x$checks), entropy = !is.null(x$entropy),
                 classification = !is.null(x$classification),
                 average_posteriors = !is.null(x$average_posteriors),
                 residuals = !is.null(x$fit) && (.multilpa_any_fit(x$fit) ||
                                                   inherits(x$fit, "multilpa_known_class")),
                 replication = TRUE)
    return(tables[present[names(tables)]])
  }
  if (.multilpa_any_summary(x)) return(.multilpa_stored_catalogue(x))
  stopifnot("`x` must be an object of this package" = .multilpa_any_fit(x))
  c(.multilpa_measurement_catalogue(),
    # Only a mixture of factor analysers (fmm()) has loadings. Their errors
    # are parameter_inference()'s: `vcov_type = NULL` takes its default
    # (robust for a weighted fit).
    if (.latents_is_factor_structure(x$covariance_structure)) list(
      loadings = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_loadings_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type")),
      unique_variances = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_unique_variance_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type")),
      # Factor scores and standardized estimates (R/factor-mixture-structural-methods.R);
      # built when asked for, so `what = "all"` and summary() are what they were.
      factor_scores = .multilpa_table(
        function(x, data = NULL) .fms_view_table(x, "factor_scores", data),
        "data", in_all = FALSE),
      class_factor_scores = .multilpa_table(
        function(x, data = NULL) .fms_view_table(x, "class_factor_scores", data),
        "data", in_all = FALSE),
      standardized = .multilpa_table(
        function(x, data = NULL, level = 0.95, vcov_type = NULL) {
          if (is.null(x$rotation)) .fms_view_table(x, "standardized", data, level, vcov_type) else
            .latents_rotated_standardized(x, data, level, vcov_type)
        },
        c("data", "level", "vcov_type"), in_all = FALSE),
      r_squared = .multilpa_table(
        function(x, data = NULL, level = 0.95, vcov_type = NULL)
          .fms_view_table(x, "r_squared", data, level, vcov_type),
        c("data", "level", "vcov_type"), in_all = FALSE)),
    # A rotated exploratory fit (fmm(rotation = )) has the correlations of its
    # rotated factors and the record of the rotation; no other fit lists them.
    if (!is.null(x$rotation)) list(
      factor_correlations = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_factor_correlation_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type")),
      rotation = .multilpa_table(.latents_rotation_frame)),
    # The correlations of the factors of a confirmatory list
    # (R/factor-mixture-correlated.R).
    if (.latents_is_correlated_structure(x$covariance_structure)) list(
      factor_covariances = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_factor_covariance_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type"))),
    # Clark et al.'s factor mixture models also have factor means and
    # (co)variances, and intercepts apart from the profile means.
    if (.latents_is_clark_structure(x$covariance_structure)) list(
      intercepts = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_intercept_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type")),
      factor_means = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_factor_mean_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type")),
      factor_covariances = .multilpa_table(
        function(x, data = NULL, vcov_type = NULL)
          .latents_factor_covariance_frame(x, data = data, vcov_type = vcov_type),
        c("data", "vcov_type"))),
    # Only a fit made with `constraints` has the table, so every other fit's
    # catalogue is what it was.
    if (.latents_has_constraints(x))
      list(constraints = .multilpa_table(.latents_constraints_frame)),
    # A transition fit's fixed and equal initial and transition probabilities.
    if (!is.null(x$transition_constraints))
      list(constraints = .multilpa_table(.lta_constraints_frame)),
    if (!is.null(x$gaussian_diagnostics) && nrow(x$gaussian_diagnostics) > 0L)
      list(gaussian_diagnostics = .multilpa_table(function(x) x$gaussian_diagnostics)),
    .latents_extra_catalogue(x),
    .multilpa_mixing_catalogue(x),
    .multilpa_unit_catalogue(x),
    .multilpa_diagnostic_catalogue(),
    # Identification, unit log likelihoods and influence (R/inference-output.R);
    # built when asked for, so `what = "all"` and summary() are what they were.
    .io_catalogue(x),
    .multilpa_sequence_catalogue(x),
    .multilpa_provenance_catalogue(x),
    # Mardia's within-profile skewness and kurtosis (R/lpa-distribution.R):
    # built when asked for, so `what = "all"` and summary() are what they were.
    if (isTRUE(x$single_level) && inherits(x, "multilpa") &&
        length(.multilpa_continuous_names(x)) > 0L)
      list(normality = .multilpa_table(.latents_normality_table, in_all = FALSE)),
    # Only a fit made with a preset of another program's defaults has it.
    if (!is.null(x$defaults)) list(defaults = .multilpa_table(.latents_defaults_frame)))
}

#' One catalogue entry
#' @param build A function of the object and that table's own arguments.
#' @param args The argument names it accepts.
#' @param in_all `FALSE` leaves the table out of `what = "all"` (and so of
#'   `summary()`), for a table too costly to build unasked.
#' @return A list of the three.
#' @noRd
.multilpa_table <- function(build, args = character(), in_all = TRUE) {
  list(build = build, args = args, in_all = in_all)
}

#' Is this the summary of a fitted model of this package?
#' @param x Any object.
#' @return A single logical.
#' @noRd
.multilpa_any_summary <- function(x) {
  inherits(x, c("summary_multilpa", "summary_multilpa_covariates",
                "summary_multilpa_transitions",
                "summary_multilpa_enumeration",
                "summary_multilpa_bootstrap_lrt"))
}

#' A catalogue over the tables a summary already carries
#'
#' A summary is built by asking the fit for every table, so its own catalogue
#' serves them back rather than recomputing them. That is what makes
#' `get_results(summary(fit), what)` and `get_results(fit, what)` the same table
#' rather than two computations that could diverge.
#'
#' @param x A summary object.
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_stored_catalogue <- function(x) {
  tables <- x$tables
  if (!is.list(tables) || length(tables) == 0L) {
    stop(errorCondition(paste(
      "This summary carries no tables, so it was made by an older version of",
      "the package. Take the tables from the fit instead."),
      class = "latents_incomplete_fit", call = NULL))
  }
  lapply(tables, function(table) {
    force(table)
    .multilpa_table(function(x) table)
  })
}

#' The measurement tables every fitted family offers
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_measurement_catalogue <- function() {
  list(
    profiles = .multilpa_table(
      function(x, data = NULL, scale = c("raw", "standardized"))
        .multilpa_profile_frame(x, data = data,
                                scale = .latents_match_arg(scale, c("raw", "standardized"),
                                                           "scale"),
                                standard_errors = TRUE),
      c("data", "scale")),
    responses = .multilpa_table(
      function(x, data = NULL) .multilpa_response_frame(x, data = data,
                                                        standard_errors = TRUE),
      "data"),
    covariances = .multilpa_table(.multilpa_covariance_frame),
    local_dependence = .multilpa_table(.latents_local_dependence_table),
    direct_effects = .multilpa_table(
      function(x, data = NULL) .latents_direct_frame(x, data = data), "data"),
    # Effect sizes between the profiles (R/separation.R). They need the
    # information matrix, so they are built when asked for and
    # `what = "all"` and summary() are what they were.
    separation = .multilpa_table(
      function(x, data = NULL, level = 0.95, vcov_type = NULL)
        .latents_separation_frame(x, data = data, level = level, vcov_type = vcov_type),
      c("data", "level", "vcov_type"), in_all = FALSE))
}

#' The mixing-structure tables, which differ by model family
#' @param x A fitted model of this package.
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_mixing_catalogue <- function(x) {
  counts <- list(counts = .multilpa_table(.multilpa_count_frame))
  if (inherits(x, "multilpa_transitions")) {
    return(c(list(
      transitions = .multilpa_table(
        function(x, estimated = NULL, stable = NULL)
          .multilpa_transitions_table(x, estimated = estimated,
                                      stable = stable),
        c("estimated", "stable")),
      initial = .multilpa_table(.multilpa_initial_frame)), counts))
  }
  if (inherits(x, "multilpa_covariates")) {
    return(c(list(coefficients = .multilpa_table(.multilpa_coefficient_frame)),
             counts))
  }
  c(list(profile_probabilities = .multilpa_table(.multilpa_probability_frame)),
    counts)
}

#' The one-row-per-unit tables
#' @param x A fitted model of this package.
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_unit_catalogue <- function(x) {
  posteriors <- list(posteriors = .multilpa_table(
    function(x, format = c("long", "wide"))
      .multilpa_posterior_frame(x, .latents_match_arg(format, c("long", "wide"), "format")),
    "format"))
  assignments <- list(assignments = .multilpa_table(
    function(x, data = NULL, truth = NULL)
      .multilpa_hide_fabricated_id(
        x, .multilpa_assignments(x, data = data, truth = truth)),
    c("data", "truth")))
  # A single-level fit, or one with one group class, classifies nothing at
  # the group level: its group posteriors stay available by name but are left
  # out of "all" and summary() (API-9).
  c(posteriors,
    list(group_posteriors = .multilpa_table(
      function(x, format = c("long", "wide"))
        .multilpa_group_posterior_frame(
          x, .latents_match_arg(format, c("long", "wide"), "format")),
      "format", in_all = .multilpa_has_group_classes(x))),
    assignments)
}

#' The classification and model-fit tables every fitted family offers
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_diagnostic_catalogue <- function() {
  # `level` follows the fit rather than a fixed default: a two-level model is
  # asked about at both levels, and a family with one level has only one to
  # report. This is the rule `diagnostics()` already applies.
  by_level <- function(verb) {
    .multilpa_table(function(x, level = NULL)
      verb(x, level = .multilpa_default_level(x, level)), "level")
  }
  list(
    classification = by_level(.multilpa_classification_table),
    average_posteriors = by_level(.multilpa_average_posteriors),
    classification_errors = by_level(.multilpa_classification_errors),
    bch_weights = by_level(.multilpa_bch_weights),
    entropy = .multilpa_table(.multilpa_entropy_table),
    replication = .multilpa_table(.multilpa_replication_table),
    residuals = .multilpa_table(
      function(x, data = NULL, by = c("profile", "overall"), adjust = "BH")
        .multilpa_bivariate_residuals(
          x, data = data, by = .latents_match_arg(by, c("profile", "overall"), "by"),
          adjust = .latents_match_arg(adjust, .multilpa_p_adjust_methods, "adjust")),
      c("data", "by", "adjust")),
    information_criteria = .multilpa_table(
      function(x, definitions = FALSE, format = c("wide", "long"))
        .multilpa_information_criteria(
          x, definitions = definitions,
          format = .latents_match_arg(format, c("wide", "long"), "format")),
      c("definitions", "format")),
    model = .multilpa_table(.multilpa_fit_frame))
}

#' The occasion-ordered tables
#' @param x A fitted model of this package.
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_sequence_catalogue <- function(x) {
  shared <- list(
    sequences = .multilpa_table(
      function(x, format = c("long", "wide"))
        .multilpa_sequences(x, format = .latents_match_arg(format, c("long", "wide"),
                                                           "format")),
      "format"),
    sequence_summary = .multilpa_table(.multilpa_sequence_summary))
  if (!inherits(x, "multilpa_transitions")) return(shared)
  c(shared,
    list(sequence_lengths = .multilpa_table(.multilpa_sequence_length_frame)))
}

#' The tables that record how the fit was produced
#' @param x A fitted model of this package.
#' @return A named list of catalogue entries.
#' @noRd
.multilpa_provenance_catalogue <- function(x) {
  stages <- if (inherits(x, "multilpa"))
    list(stages = .multilpa_table(.multilpa_stage_frame)) else list()
  c(stages,
    list(starts = .multilpa_table(function(x) x$starts),
         data = .multilpa_table(function(x)
           .latents_fit_data(x) %||%
             .multilpa_hide_fabricated_id(x, .multilpa_model_frame(x)))))
}

#' Hide the unit column a single-level fit fabricated for itself
#'
#' `id = NULL` numbers the rows so the two-level machinery has a unit to group
#' by, and every internal rebuild of the fitting data needs that column --
#' `parameter_inference()` checks the frame against it. What the caller never
#' wrote, though, they should not be handed back, so it is dropped here, at the
#' table the caller reads, rather than at the rebuild the package relies on.
#'
#' @param x A fitted model of this package.
#' @param frame A table that may carry the fabricated column.
#' @return `frame`, without that column when the fit fabricated one.
#' @noRd
.multilpa_hide_fabricated_id <- function(x, frame) {
  if (!isTRUE(x$single_level) || !x$id %in% names(frame)) return(frame)
  frame[setdiff(names(frame), x$id)]
}

#' Which classification levels to report when the caller named none
#' @param x A fitted model of this package.
#' @param level The caller's `level`, possibly `NULL`.
#' @return A single level name.
#' @noRd
.multilpa_default_level <- function(x, level) {
  if (!is.null(level)) return(level)
  # The rule `diagnostics()` applies: a single-level fit, or one with one
  # group class, has no group-level classification to report (API-9).
  if (.multilpa_has_group_classes(x)) "both" else "individuals"
}

#' The bivariate residuals a diagnostics object holds, or the reason it has none
#' @param x A `multilpa_diagnostics` object.
#' @return The residual table.
#' @noRd
.multilpa_diagnostic_residuals <- function(x) {
  if (!is.null(x$residuals)) return(x$residuals)
  if (isTRUE(x$fit$noise)) {
    stop(errorCondition(paste(
      "This fit has no bivariate residuals: they do not account for a noise",
      "component yet."),
      class = "latents_unsupported_noise", call = NULL))
  }
  stop(errorCondition(
    "This fit has no bivariate residuals: they need a discrete group-class model.",
    class = "latents_no_group_classes", call = NULL))
}

#' How many occasions each group of a transition fit contributes
#' @param x A fitted `multilpa_transitions` model.
#' @return One row per group.
#' @noRd
.multilpa_sequence_length_frame <- function(x) {
  group_classes <- x$group_classes
  group_classes[!.multilpa_reported_groups(x)] <- NA_integer_
  data.frame(group = x$group_values, group_class = group_classes,
             occasions = unname(x$sequence_lengths),
             observations = unname(tabulate(x$group_index, nbins = x$n_groups)),
             complete = unname(x$sequence_lengths) == x$n_occasions,
             row.names = NULL)
}

#' Print every table an object carries
#'
#' A summary is the whole of what an object holds, so its `print()` shows every
#' table rather than a chosen few. A table longer than `rows` is shown to that
#' depth with its remaining row count and the call that returns it whole: the
#' alternative is either a console dump or a table the reader cannot tell was
#' truncated.
#'
#' @param tables A named list of `data.frame`s, as `get_results(x, "all")` gives.
#' @param rows How many rows of each table to show.
#' @param digits `NULL` for readable decimals, or printed significant digits.
#' @return `NULL`, invisibly. Called for the printing.
#' @noRd
.multilpa_print_tables <- function(tables, rows = 10L, digits = NULL) {
  stopifnot(
    "`rows` must be a single non-negative whole number" =
      is.numeric(rows) && length(rows) == 1L && is.finite(rows) && rows >= 0 &&
      rows == as.integer(rows),
    "the tables must be a named list of data frames" =
      is.list(tables) && !is.null(names(tables)))
  invisible(lapply(names(tables), function(name) {
    frame <- tables[[name]]
    cat(sprintf("\n-- %s %s\n", name,
                strrep("-", max(3L, 64L - nchar(name)))))
    if (nrow(frame) == 0L) {
      cat("   (no rows)\n")
      return(invisible(NULL))
    }
    # `rows = 0` asks for the headings alone; printing a zero-row head would
    # dump the column names as if the table were empty.
    if (rows > 0) {
      shown <- .latents_result(utils::head(frame, rows), name)
      if (inherits(shown, c("latents_result", "latents_table"))) {
        print(shown, n = rows, digits = digits, row.names = FALSE)
      } else print(shown, digits = digits %||% 4L, row.names = FALSE)
    }
    if (nrow(frame) > rows) {
      cat(sprintf("   ... %d more rows.  get_results(x, \"%s\")\n",
                  nrow(frame) - rows, name))
    }
    invisible(NULL)
  }))
}

#' The closing line of a summary that has printed its tables
#' @param tables The tables that were printed.
#' @return `NULL`, invisibly.
#' @noRd
.multilpa_print_table_footer <- function(tables) {
  cat(sprintf(paste0(
    "\n%d tables above, truncated to fit. get_results(x, \"<name>\") returns any\n",
    "of them whole by its name, and get_results(x, \"all\") returns every one.\n"),
    length(tables)))
  invisible(NULL)
}

#' Validate the two printing controls every summary print method takes
#' @param digits The caller's `digits`.
#' @param rows The caller's `rows`.
#' @return `NULL`, invisibly.
#' @noRd
.multilpa_check_print_arguments <- function(digits, rows) {
  stopifnot(
    "`digits` must be a single number between 1 and 22" =
      is.null(digits) || (is.numeric(digits) && length(digits) == 1L &&
                            is.finite(digits) && digits >= 1 && digits <= 22),
    "`rows` must be a single non-negative whole number" =
      is.numeric(rows) && length(rows) == 1L && is.finite(rows) && rows >= 0 &&
      rows == as.integer(rows))
  invisible(NULL)
}

#' The profile means as one row per profile
#'
#' The long measurement table is one row per profile *and* indicator, which is
#' the right shape to compute on and the wrong one to read: three profiles over
#' five indicators is fifteen lines of console for a table that has three rows.
#' This is the shape the means are read in. It is built by reshaping the long
#' table rather than from `x$means`, so the two cannot report different numbers.
#'
#' @param x A fitted model of this package.
#' @return A `data.frame` with one row per profile and one column per
#'   continuous indicator.
#' @noRd
.multilpa_wide_means <- function(x) {
  long <- .multilpa_profile_frame(x)
  wide <- stats::reshape(long[c("profile", "indicator", "mean")],
                         idvar = "profile", timevar = "indicator",
                         direction = "wide")
  names(wide) <- sub("^mean\\.", "", names(wide))
  row.names(wide) <- NULL
  wide
}

#' Response probabilities one row per indicator category, one column per class
#' @param x A fitted model with categorical indicators.
#' @return A data frame: `indicator`, `category`, then `profile_1`, ...
#' @noRd
.multilpa_wide_responses <- function(x) {
  long <- .multilpa_response_frame(x)
  key <- paste(long$indicator, long$category, sep = "\r")
  keys <- unique(key)
  first <- match(keys, key)
  profiles <- sort(unique(long$profile))
  columns <- lapply(profiles, function(profile) {
    mine <- long$profile == profile
    long$probability[mine][match(keys, key[mine])]
  })
  names(columns) <- paste0("profile_", profiles)
  data.frame(indicator = long$indicator[first], category = long$category[first],
             columns, check.names = FALSE, stringsAsFactors = FALSE)
}

#' Print the estimated class sizes, and the group-class sizes of a two-level fit
#' @param x A fitted model.
#' @return `NULL`, invisibly.
#' @noRd
.multilpa_print_class_sizes <- function(x) {
  sizes <- .multilpa_count_frame(x)
  line <- function(level, label, prefix) {
    rows <- sizes[sizes$level == level, , drop = FALSE]
    if (nrow(rows) == 0L) return(invisible(NULL))
    # A named class is printed by its name, as everywhere else; which number
    # it is, is said once in the line of names under the sizes.
    given <- .latents_labelling(x)[[if (identical(level, "groups")) "groups" else "profiles"]]
    named <- !is.null(given) & rows$class >= 1L & rows$class <= length(given)
    ids <- ifelse(named, given[pmax(rows$class, 1L)], sprintf("%s%s", prefix, rows$class))
    cat(sprintf("%-14s%s\n", label, paste(sprintf("%s %.1f%% (%.0f)", ids,
                                                   100 * rows$effective_proportion,
                                                   rows$effective_count),
                                           collapse = "   ")))
  }
  cat("\n")
  line("individuals", "Class sizes", "profile_")
  if (!isTRUE(x$single_level) && !identical(as.integer(x$n_group_classes), 1L)) {
    line("groups", "Group classes", "group_class_")
  }
  # The numbers behind the names, which coef() and vcov() still use.
  labelling <- .latents_labelling(x)
  said <- function(given, prefix) {
    if (is.null(given)) return(NULL)
    sprintf("%s%d = %s", prefix, seq_along(given), given)
  }
  key <- c(said(labelling$profiles, "profile_"),
           if (!isTRUE(x$single_level)) said(labelling$groups, "group_class_"))
  if (length(key) > 0L) cat(sprintf("%-14s%s\n", "Names", paste(key, collapse = ", ")))
  invisible(NULL)
}

#' The heading of a profile's column in a printed table: its name, or
#' `profile_k` for an unnamed fit
#' @param x The fit.
#' @param number Profile numbers.
#' @return A character vector as long as `number`.
#' @noRd
.multilpa_profile_heading <- function(x, number) {
  given <- .latents_labelling(x)$profiles
  named <- !is.null(given) & number >= 1L & number <= length(given)
  ifelse(named, given[pmax(number, 1L)], paste0("profile_", number))
}

#' Print a fit's primary table under its header
#'
#' A fitted model auto-prints its own estimates. The alternative is a header
#' that describes a result the reader then has to fetch with a second call,
#' which is the ritual this package exists to remove: `fit` and
#' `as.data.frame(fit)` would otherwise be two calls showing one thing.
#'
#' The measurement model is the primary table, and an all-categorical fit has
#' none, so that fit prints its response probabilities instead of an empty
#' block under a heading promising means.
#'
#' @param x A fitted model of this package.
#' @param rows How many rows to print before truncating.
#' @return `NULL`, invisibly. Called for the printing.
#' @noRd
.multilpa_print_primary <- function(x, rows = 20L) {
  stopifnot("`rows` must be a single non-negative whole number" =
              is.numeric(rows) && length(rows) == 1L && is.finite(rows) &&
              rows >= 0 && rows == as.integer(rows))
  name <- names(.multilpa_catalogue(x))[1L]
  # Printing shows the estimates; the standard errors belong to the tables
  # asked for by name, and computing them on every print would be slow.
  table <- if (identical(name, "profiles")) .multilpa_profile_frame(x) else
    get_results(x)
  ## The Gaussian measurement is printed one row per profile. Everything else
  ## keeps the catalogue's own shape, which is already one row per thing.
  if (identical(name, "profiles") && nrow(table) > 0L) {
    ## How big each profile is comes first: a mean is read differently when it
    ## describes two percent of the sample. The means follow one row per
    ## indicator and one column per profile, as a class model's probabilities
    ## do, so many indicators lengthen the table instead of wrapping it.
    .multilpa_print_class_sizes(x)
    # Read by position from the wide table, never by name: an indicator may
    # itself be called "profile".
    wide <- .multilpa_wide_means(x)
    indicators <- names(wide)[-1L]
    means <- data.frame(indicator = indicators, stringsAsFactors = FALSE)
    invisible(lapply(seq_len(nrow(wide)), function(index) {
      means[[.multilpa_profile_heading(x, wide[[1L]][[index]])]] <<-
        round(vapply(wide[index, -1L], as.numeric, numeric(1)), 3L)
    }))
    cat("\nMeans\n")
    if (rows > 0) print(utils::head(means, rows), row.names = FALSE)
    if (nrow(means) > rows) {
      cat(sprintf("   ... %d more indicators.  get_results(x, \"profiles\")\n",
                  nrow(means) - rows))
    }
    # A factor mixture names its own tables (fmm(), R/factor-mixture.R).
    if (.latents_is_factor_structure(x$covariance_structure)) {
      cat("\nLoadings: get_results(x, \"loadings\"); unique variances: ",
          "get_results(x, \"unique_variances\").\n",
          "Standard errors of the means: get_results(x, \"profiles\"). ",
          "Every table: get_results(x, \"all\").\n", sep = "")
      return(invisible(NULL))
    }
    cat("\nVariances and standard errors: get_results(x, \"profiles\").\n",
        "Every other table by its name: get_results(x, \"<name>\"), or get_results(x, \"all\").\n", sep = "")
    return(invisible(NULL))
  }
  if (nrow(table) == 0L && length(x$categorical %||% character()) > 0L) {
    # A class model reads as a profile of response probabilities: one row per
    # indicator category, one column per class, under the class sizes.
    .multilpa_print_class_sizes(x)
    wide <- .multilpa_wide_responses(x)
    headed <- grepl("^profile_[0-9]+$", names(wide))
    names(wide)[headed] <- .multilpa_profile_heading(
      x, as.integer(sub("^profile_", "", names(wide)[headed])))
    numeric_columns <- vapply(wide, is.numeric, logical(1))
    wide[numeric_columns] <- lapply(wide[numeric_columns], round, digits = 3L)
    cat("\nResponse probabilities\n")
    if (rows > 0) print(utils::head(wide, rows), row.names = FALSE)
    if (nrow(wide) > rows) {
      cat(sprintf("   ... %d more rows.  get_results(x, \"responses\")\n", nrow(wide) - rows))
    }
    cat("\nThresholds and standard errors: get_results(x, \"responses\").\n",
        "Every other table by its name: get_results(x, \"<name>\"), or get_results(x, \"all\").\n", sep = "")
    return(invisible(NULL))
  }
  if (nrow(table) == 0L) return(invisible(NULL))
  cat("\n")
  if (rows > 0) print(utils::head(table, rows), row.names = FALSE)
  if (nrow(table) > rows) {
    cat(sprintf("   ... %d more rows.  get_results(x, \"%s\")\n",
                nrow(table) - rows, name))
  }
  cat("\nEvery other table by its name: get_results(x, \"<name>\"), or get_results(x, \"all\").\n")
  invisible(NULL)
}

#' Tables of regression, growth, factor and survival mixtures
#'
#' @description
#' The [get_results()] function returns summary and diagnostic tables for model
#' fits other than profile, class, and transition models. This page documents
#' those tables by model family and fit class.
#'
#' @details
#' Each model family provides its own set of tables, and the first table listed
#' for each family is the primary one. Tables that report intervals, except
#' those of pooled imputations, accept `level` (the confidence level,
#' defaulting to `0.95`) and `vcov_type` (`"observed"`, `"robust"`, or `"opg"`;
#' `NULL` reuses the variance-covariance type stored with a regression fit).
#'
#' When an identifier column collides with an output column name, the output
#' uses an `id_` or `cluster_` prefix, adding a unique suffix if needed.
#'
#' ## Mixture regression ([mixture_regression()])
#'
#' * `"coefficients"`: One row per class and term, with `class`, `term`,
#'   `estimate`, `std_error`, `statistic`, `p_value`, `conf_low`, `conf_high`,
#'   `p_adjusted` (Benjamini-Hochberg adjustment over non-intercept terms),
#'   and, for a link with an odds or rate ratio, `exp_estimate` (`NA` for
#'   intercepts).
#' * `"classes"`: One row per class, with `class`, `share`, `count`,
#'   `n_assigned`, `mean_posterior`, `prior`, `prior_std_error`, and residual
#'   standard deviation `sigma` with `sigma_std_error` for Gaussian or
#'   censored-normal models.
#' * `"membership"`: One row per coefficient of the class membership model,
#'   giving the logit `estimate` against a `reference` class together with its
#'   standard error, test statistic, interval, and `odds_ratio`.
#' * `"group_classes"`: Empty unless the fit has two levels; otherwise one row
#'   per group class and class with within-group `probability` and
#'   `group_share`.
#' * `"inflation"`: Empty unless the fit uses a zero-inflated family; otherwise
#'   one row per structural-zero logit coefficient with `class` (`"class_k"`,
#'   `"all"` when shared, or `"common"` for `inflation_covariates` slopes),
#'   `term`, test statistic, interval, and `odds_ratio`.
#' * `"fit"`: One row reporting the family, nesting, class counts, observation
#'   and group counts, log likelihood, parameter count, `aic`, `bic` (on rows
#'   under observation nesting, or on groups under group or two-level nesting),
#'   `bic_rows`, `sabic`, `icl`, `entropy`, `group_entropy`, `smallest_share`,
#'   convergence, and replication.
#' * `"assignments"`: One row per observation, with `row`, the identifier,
#'   `class`, `posterior`, and one `probability_class_*` column per class.
#' * `"groups"`: Empty unless the fit includes `id` and its classes or group
#'   classes are those of the groups; otherwise one row per group with its row
#'   count, class or group class, and posterior probabilities.
#' * `"fitted"`: One row per observation, with `row`, `observed`, `fitted`,
#'   `fitted_modal`, `residual`, and `class`, where an ordinal outcome is
#'   scored `1, ..., C`.
#' * `"starts"`: One row per start, with `start`, `kind`, `log_likelihood`,
#'   `converged`, `iterations`, `stage` (`"screened"` or `"completed"`),
#'   `degenerate`, and `selected`.
#' * `"classification"`: For units assigned to each class, their mean posterior
#'   probability for every class, with `assigned`, `class`, `mean_posterior`,
#'   and `n_assigned`.
#' * `"recovery"`: Compares assigned classes against known ones with `n` and
#'   `share` per assigned class and truth value; requires `data` and `truth`
#'   (one column of `data`), accepts `by = "class"` (default) or
#'   `"group_class"`, and is not returned by `"all"`.
#' * `"standardized"`: For Gaussian fits with `variance = "varying"` or
#'   `"equal"` and no random effects, reports standardized intercepts, slopes,
#'   and residual variances per class (`class`, `parameter`, `term`,
#'   `standardization`, `unstandardized`, `estimate`, `std_error` via delta
#'   method, `statistic`, `p_value`, `conf_low`, `conf_high`). The column
#'   `standardization` is `"stdyx"` (by the model standard deviation of the
#'   response in the class and the standard deviation of the predictor in the
#'   class, with rows weighted by posterior probabilities), `"stdy"` (by the
#'   response alone), or `"std"` (the estimate itself). Not returned by
#'   `"all"`.
#'
#' ## Growth mixture ([mixture_regression()] with `class_level = "group"` and `random`)
#'
#' * `"coefficients"`: One row per class and growth-curve term, including
#'   standard error, test statistic, and interval.
#' * `"classes"`: One row per class, reporting `share` with its standard error
#'   and interval, `expected_persons`, `assigned_persons`, `average_posterior`,
#'   and `residual_sd` (`NA` when residual variances are occasion-specific).
#' * `"random"`: Variances, standard deviations, and correlations of the random
#'   effects, one row per class and parameter, with intervals on the log and
#'   Fisher scales.
#' * `"membership"`: Coefficients of the class membership model.
#' * `"fit"`: One row with class count, persons, observations, random-effect
#'   structure, parameter count, log likelihood, `aic`, `bic`, `bic_rows`,
#'   `sabic`, `icl`, `entropy`, `smallest_share`, convergence, and replication;
#'   in multilevel growth mixtures, `bic` is computed on clusters and
#'   `bic_persons` on persons.
#' * `"assignments"`: One row per person, with the identifier, `class`,
#'   `probability`, and one `posterior_*` column per class.
#' * `"random_effects"`: One row per person, with the identifier, `class`, and
#'   predicted random effects.
#' * `"trajectories"` and `"individual"`: Both require `time` (the name of the
#'   numeric time variable); `"trajectories"` gives each class's mean curve and
#'   band (`class`, time variable, `estimate`, `std_error`, `conf_low`,
#'   `conf_high`), and `"individual"` gives each person's curve (identifier,
#'   time variable, `class`, `observed`, `class_mean`, `predicted`).
#' * `"starts"`: One row per start, matching mixture regression.
#' * `"group_classes"` and `"clusters"`: Returned only for multilevel growth
#'   mixtures, providing group classes and clusters.
#' * `"residual_variances"`: Returned only under `variance = "occasion"` or
#'   `"occasion_by_class"`, with one row per occasion (and class when separate)
#'   containing `class` (`"all"` when shared), `occasion`, time column value,
#'   `n_observations`, variance as `estimate`, `std_error`, `conf_low`,
#'   `conf_high` (log scale), and `boundary`.
#' * `"recovery"`: Matches mixture regression recovery without `by`, and is not
#'   returned by `"all"`.
#'
#' ## Additive fit ([multilpa()] with `family = "additive"`, `"dispersion"`, or `"additive_dispersion"`)
#'
#' * `"parameters"`: Class means, between- and within-group variances, and
#'   class weights (`level`, `group_class`, `indicator`, `parameter`,
#'   `estimate`, `standard_error`, `statistic`, `p_value`, `p_adjusted`,
#'   `conf_low`, `conf_high`), with log-scale variance intervals and
#'   logit-scale weight intervals. The table takes the argument `adjust`
#'   (`"none"` by default).
#' * `"group_classes"`: One row per group class, with `group_class`, `weight`,
#'   `count`, `n_assigned`, `mean_posterior`, and `effective_groups` (the
#'   number of perfectly classified groups that would estimate the weight as
#'   precisely; below `50`, intervals warn).
#' * `"groups"`: One row per group, with identifier, `n`, `group_class`,
#'   `posterior`, and one `probability_group_class_*` column per group class.
#' * `"intercepts"` and `"conditional_intercepts"`: Predicted group intercepts
#'   on each indicator (`intercept_mean`, `intercept_variance`), one row per
#'   group and indicator or per group, indicator, and group class.
#' * `"assignments"`: One row per observation, carrying its group's group
#'   class.
#' * `"classification"`: Mean posterior probability of every group class for
#'   groups assigned to each group class.
#' * `"fit"`, `"starts"`, and `"data"`: One row describing the fit, one row per
#'   start, and all columns of the fitted data.
#' * `"recovery"`: Compares assigned group classes against known ones; requires
#'   `data` and `truth`, and is not returned by `"all"`.
#'
#' ## Cross-level fit (`multilpa(family = "restricted_cross_level")` or `"full_cross_level"`)
#'
#' * `"profiles"`: Profiles followed by group classes' means of group means
#'   (`level`, `profile`, `indicator`, `mean`, `variance`, `prevalence`).
#' * `"group_classes"`: One row per group class, with `group_class`, `weight`,
#'   `count`, and `n_assigned`.
#' * `"composition"`: Share of each profile within each group class
#'   (`group_class`, `profile`, `share`), model-implied for the full family and
#'   a posterior-weighted description for the restricted family.
#' * `"groups"` and `"assignments"`: One row per group and one row per
#'   observation, each with classes and posterior probabilities.
#' * `"fit"`, `"starts"`, `"gaussian_diagnostics"`, and `"data"`: One row
#'   describing the fit, the start record (one row per part of the search for
#'   the restricted family), one row per Gaussian component, and the data.
#'
#' Criteria for a cross-level fit come from a working likelihood and do not
#' select the number of group classes or model form; see [multilpa()].
#'
#' ## General transition fit ([lta()])
#'
#' This is the fit that [lta()] returns for the extensions of the basic
#' transition model listed on its page. In `"profiles"`, `"covariances"`,
#' `"responses"`, `"gaussian_diagnostics"`, and the transition and initial
#' tables, profiles are named `"profile_1"`, and so on; in the other tables,
#' `profile` is the profile number.
#'
#' * `"transitions"` and `"initial"`: Model-implied transition and initial
#'   probabilities averaged over applicable groups and occasions.
#'   `"transitions"` has one row per group class, occasion (`NA` when invariant
#'   across occasions), and ordered profile pair (`group_class`, `occasion`,
#'   `from`, `to`, `probability`, `origin_expected_count`, `supported`,
#'   `estimated`). `"initial"` has `group_class`, `profile`, and `probability`.
#' * `"transition_coefficients"` and `"initial_coefficients"`: The same
#'   parameters as log odds, one row per coefficient with standard error, test
#'   statistic, interval, and `odds_ratio`.
#' * `"second_order_transitions"` and `"second_order_coefficients"`: Returned
#'   only when `order = 2`.
#' * `"profiles"`, `"covariances"`, `"responses"`, `"ordinal"`,
#'   `"count_means"`, and `"censored"`: Measurement-model tables with an
#'   `occasion` column, covering profile means and variances, covariances (when
#'   `covariance_model = "full"`), and categorical, ordinal, count, and
#'   censored indicator models.
#' * `"group_classes"`: One row per group class, with `group_class`, `weight`,
#'   and `count`.
#' * `"assignments"`, `"posteriors"`, `"entropy"`, and
#'   `"information_criteria"`: Same structure and arguments as the other
#'   transition fits.
#' * `"fit"`, `"starts"`, `"gaussian_diagnostics"`, and `"data"`: One row
#'   describing the fit, one row per start, one row per Gaussian component for
#'   continuous indicators, and all columns of the fitted data.
#'
#' ## Pooled imputations ([pool_imputations()])
#'
#' * `"estimates"`: One row per pooled parameter, with `level`, `outcome`,
#'   `term`, `parameter`, `estimate`, `standard_error`, `statistic`, `p_value`,
#'   `p_adjusted`, `conf_low`, `conf_high`, `df`, `within` and `between`
#'   variances, `riv`, and `fmi`.
#' * `"imputations"`: Aligned estimates for each imputation, one row per
#'   imputation and parameter.
#' * `"fits"`: One row per imputation, with `imputation`, `log_likelihood`,
#'   `n_parameters`, `converged`, and the label orders used for alignment.
#'
#' @return
#' Nothing; this page documents [get_results()].
#' @seealso
#' [get_results()]
#' @name get-results-models
NULL
