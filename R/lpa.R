# Single-level latent profile and latent class analysis.
#
# The package's models are two-level: observations nested in groups, with
# latent classes at both levels. A single-level model is the special case with
# one observation per unit and no group classes. `multilpa(id = NULL)` fits it;
# these two verbs name it, so that the ordinary analysis reads as what it is.

#' Fit a latent profile model that groups observations by their pattern on
#' continuous indicators
#'
#' @description
#' `lpa()` fits a latent profile model, which describes heterogeneity in
#' continuous indicators through a specified number of latent profiles. Each
#' profile represents a pattern of indicator means and within-profile variation,
#' estimated as a finite mixture of multivariate normal distributions.
#'
#' By default, indicators are independent within profiles and their variances
#' differ across profiles. Alternative covariance structures allow associations
#' between indicators within profiles and equality constraints across profiles.
#' The fitted model provides profile means, variances, proportions, and
#' posterior membership probabilities for each observation, together with
#' model-fit and classification summaries.
#'
#' The model treats observations as independent. For observations nested within
#' groups, use [multilpa()]. Additional measurement options support mixed
#' continuous and discrete indicators.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns. Numeric columns are continuous
#'   indicators; categorical ones are named in `categorical`.
#' @param n_profiles Number of profiles; a positive integer.
#' @param ... Further arguments, passed to [multilpa()], which documents all
#'   of them. The ones used most often:
#'   * `variance_model`: `"varying"` (default) gives each profile its own
#'     variances; `"equal"` gives all profiles the same variances.
#'   * `covariance_model`: `"diagonal"` (default) treats the indicators as
#'     uncorrelated within a profile; `"full"` estimates their within-profile
#'     covariances.
#'   * `model`: the covariance structure as one of mclust's fourteen codes
#'     (`"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`,
#'     `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`),
#'     instead of `variance_model` and `covariance_model`. The default
#'     structure is `"VVI"`.
#'   * `missing`: `"error"` (default) stops when an indicator has a missing
#'     value; `"fiml"` keeps every row and uses the values it has.
#'   * `categorical`, `ordinal`, `count`, `censored`: indicators in `vars`
#'     that are not continuous; `count_model` (Poisson, negative binomial,
#'     zero-inflated), `censoring` (`"below"`, `"above"`, `"both"`) and
#'     `ordinal_model` / `link` (adjacent-category, or cumulative logit or
#'     probit) choose their models.
#'   * `positive`, `proportion`: indicators in `vars` that are greater than
#'     zero and skewed (`positive_model`: gamma, lognormal, Weibull or
#'     zero-truncated normal) or proportions strictly between 0 and 1 (beta).
#'   * `n_starts` (default 10) and `seed`: the number of starts and the seed
#'     that makes them reproducible.
#'   * `boundary`: `"allow"` (default) or `"exclude"`, whether a solution
#'     with a variance at its lower bound may be reported.
#'   * `prior`, `noise` and `profile_covariates`: a prior on the Gaussian
#'     parameters, a noise component for outliers, and covariates that
#'     predict profile membership.
#'   * `direct_effects`: covariates that act on an indicator within the
#'     profiles, written `"indicator ~ covariate"`, shifting a continuous
#'     indicator's mean (or a categorical indicator's log odds, an ordinal
#'     one's location, a count's log mean) by the same amount in every
#'     profile, or by one amount per profile with
#'     `list("indicator ~ covariate" = "varying")`. [multilpa()] documents
#'     the argument and [lca()] the model on categorical indicators.
#'
#'   `id` and `n_group_classes` are not accepted: they belong to the
#'   two-level model.
#' @param known_class `NULL` (default), or the name of a column of `data`
#'   holding an observed grouping (gender, country, cohort) without missing
#'   values: a class variable whose membership is known, Mplus's
#'   `KNOWNCLASS`. Its values are the known classes. See *Known classes*.
#' @param invariance With `known_class`, what is equal across the known
#'   classes:
#'   * `"measurement"` (default): the profile means and variances, so the
#'     profiles are the same in every known class and only their sizes
#'     differ;
#'   * `"full"`: the profile sizes too;
#'   * `"means"`: the profile means only; the variances (covariances) and
#'     sizes differ (a diagonal structure only);
#'   * `"none"`: nothing, a separate mixture in every known class.
#' @param defaults Whose defaults fill in the arguments the call leaves out:
#'   `"latents"` (default), the package's own, or `"mplus"`, those of Mplus
#'   9.1. An argument given in the call always wins. See *Program defaults*.
#' @param distribution The distribution of the indicators within a profile:
#'   `"normal"` (default) or `"t"`, a multivariate t distribution with estimated
#'   degrees of freedom (Peel and McLachlan 2000), which keeps heavy tails from
#'   being fitted as extra profiles. A `"t"` fit takes `variance_model`,
#'   `covariance_model`, `n_starts`, `max_iter`, `tol` and `seed` through `...`,
#'   and `df`: `"varying"` (default; one value per profile), `"equal"`, or a
#'   number that fixes it; estimated values stay within 2 and 200. A profile
#'   whose value reaches 200 is all but normal, and is given its limit, a
#'   normal profile, when that does not lower the log likelihood: its degrees
#'   of freedom are then reported as `Inf`, with `at_bound` `TRUE` in the
#'   `"degrees_of_freedom"` table, and still count as a parameter. It needs
#'   complete data and returns a fit of class `latents_lpa_distribution` whose
#'   tables are `"profiles"` (mean, scale, implied variance and degrees of
#'   freedom per profile and indicator), `"covariances"`, `"degrees_of_freedom"`,
#'   `"profile_probabilities"`, `"fit"`, `"posteriors"`, `"normality"` and
#'   `"starts"`. `"skew_normal"` fits multivariate skew-normal profiles
#'   (Azzalini and Dalla Valle 1996; Cabral, Lachos and Prates 2012), an
#'   indicator being `location + skew * |u| + e` with `u` standard normal and
#'   `e` normal with the profile's scale matrix; it takes the same arguments
#'   without `df`, and its `"profiles"` table has the implied mean, the
#'   location, the skew, the scale and the implied variance. `"skew_t"` fits
#'   multivariate skew-t profiles (Azzalini and Capitanio 2003; Cabral, Lachos
#'   and Prates 2012; `DISTRIBUTION = SKEWT` of Mplus), an indicator being
#'   `location + (skew * |u| + e) / sqrt(w)` with `w` a gamma variable of shape
#'   and rate `df / 2`: skewed profiles with heavy tails. It takes the
#'   arguments of `"t"`, `df` included, and its tables are those of
#'   `"skew_normal"` with the degrees of freedom; the degrees of freedom
#'   maximise the log likelihood itself at every iteration. The scale matrix
#'   of a skewed profile (`"skew_normal"`, `"skew_t"`) can run to a singular
#'   one, a profile with a hard edge on one side, which the likelihood
#'   approaches without a maximum short of it. Its variances (the eigenvalues
#'   of a full scale matrix) are kept at or above `min_variance` (in `...`;
#'   by default 1e-5 of the smallest variance among the indicators), and a
#'   start that reaches the bound ends there: the fit is a boundary fit, with
#'   a `latents_boundary` warning, `boundary` `TRUE` in the `"fit"` and
#'   `"starts"` tables, and a log likelihood that depends on `min_variance`.
#'   `boundary = "exclude"` (in `...`) reports the best start that is not on
#'   the bound, when there is one. Two or more skewed profiles are given one
#'   start beyond `n_starts` (when `n_starts` is at least 2), from an inner
#'   and an outer shell of the largest group: the start of two profiles that
#'   share their origin and differ in spread, which a skewed group with heavy
#'   tails is fitted by. [enumerate_lpa()] crosses the distributions with the
#'   numbers of profiles.
#' @param estimator `"ml"` (default): maximum likelihood, as described above.
#'   `"bayes"`: the posterior distribution by Gibbs sampling with data
#'   augmentation of profile membership, for numeric indicators that are
#'   uncorrelated within a profile and have profile-specific variances (the
#'   structure `"VVI"`). The priors are independent: Dirichlet(`class_prior`)
#'   on the profile sizes (default 1), a normal on every mean (`mean_prior =
#'   c(mean, variance)`; default the indicator's mean and 100 times its
#'   variance) and an inverse gamma on every variance (`variance_prior =
#'   c(shape, scale)`; default shape 1 and the indicator's variance as scale).
#'   That default moves the variance of a tight profile up by about 10% at 120
#'   units; give `variance_prior` a smaller scale for estimates nearer to
#'   maximum likelihood.
#'   The sampler takes, in `...`, only `n_chains`, `n_iter`, `burn_in`,
#'   `thin`, `seed`, `class_prior`, `mean_prior`, `variance_prior` and
#'   `pivot`, and returns a `latents_bayes` result with the tables described
#'   for `estimator` in [lca()]; its parameters are `class_size`, `mean` and
#'   `variance`.
#' @return A fitted model of class `multilpa`, or `multilpa_covariates` when
#'   `profile_covariates` is given, or `multilpa_known_class` with
#'   `known_class`. Printing it shows the log likelihood,
#'   convergence, profile sizes and profile means; `summary()` prints every
#'   table. [get_results()] returns the tables by name, among them:
#'   * `"profiles"` (also `as.data.frame(fit)`): one row per profile and
#'     indicator, with the mean, variance and their standard errors;
#'   * `"profile_probabilities"`: the proportion of each profile;
#'   * `"assignments"`: the data with each row's most likely profile and its
#'     posterior probabilities;
#'   * `"classification"` and `"entropy"`: how clearly the rows are
#'     classified;
#'   * `"information_criteria"`: the log likelihood, AIC, BIC and related
#'     criteria;
#'   * `"starts"`: the log likelihood and convergence of every start.
#'
#'   `get_results(fit, "all")` returns every table. The fit's `call` records
#'   the original `lpa()` call.
#' @section Conditions:
#'   Errors: `latents_bad_argument` when `id` or `n_group_classes` is passed
#'   or an argument has a value that is not accepted; `latents_bad_data` when
#'   a column is missing from `data` or an indicator has missing values under
#'   `missing = "error"`; `latents_unidentified` when there are more profiles
#'   than distinct rows. Warnings: `latents_unconverged` when the reported
#'   start did not converge, `latents_boundary` when a variance is at its
#'   lower bound, and `latents_small_classes` when a profile is nearly empty.
#'   [multilpa()] raises the others, and [latents-conditions] lists them all.
#' @section Clustered observations:
#'   `lpa()` treats the rows as independent. For rows nested in clusters,
#'   such as students in schools (Mplus `TYPE = COMPLEX`), fit the same model
#'   with [multilpa()], `id` the cluster and `n_group_classes = 1`: its
#'   estimates and likelihood are those of `lpa()`, while
#'   `parameter_inference(fit, vcov_type = "robust")` gives standard errors
#'   clustered on `id` and `compare_models(test = "scaled_lrt")` scales the
#'   likelihood-ratio test for the clustering.
#' @section Known classes:
#'   With `known_class` the model has two class variables, the observed one
#'   and the profiles: a multiple-group mixture. Its likelihood is
#'   `prod_i P(g_i) sum_k P(k | g_i) f(y_i | k, g_i)`, with `P(g)` the
#'   observed proportions; as in Mplus, the log likelihood includes their
#'   multinomial term and the parameter count their `G - 1` proportions, so
#'   both equal Mplus's. The levels are nested (`"full"` within
#'   `"measurement"` within `"means"` within `"none"`), and
#'   `compare_models(..., test = "lrt")` tests one against the next, the
#'   likelihood-ratio test of measurement invariance. Every table has a
#'   `known_class` column; under `"none"` the profiles are numbered separately
#'   in each known class. `"known_classes"` lists the known classes and their
#'   sizes, and [parameter_inference()] gives Wald standard errors
#'   (`known_class` is `NA` for a parameter shared by every known class).
#'
#'   `known_class` takes the structure arguments, `missing`, `categorical`,
#'   the start and convergence controls; `ordinal` and `count` only under
#'   `"none"`. Covariates, weights, `prior`, `noise`, `start`, `fixed`,
#'   `local_dependence`, `direct_effects`, centring and scaling are refused
#'   (`latents_bad_argument`), as are a column with missing values or a single
#'   value (`latents_bad_data`). `coef()`, `vcov()` and `confint()`
#'   ([known-class-coefficients]) agree with [parameter_inference()];
#'   [diagnostics()] reports classification and local independence in every
#'   known class and over all units; [label_profiles()] names the profiles
#'   except under `"none"`; [three_step()] and [r3step()] take it except under
#'   `"none"`, with the classification errors pooled over the known classes.
#'   [enumerate_lpa()], [bootstrap_lrt()], [sensitivity()] and the bootstrap
#'   of [parameter_inference()] refuse the fit, saying why; `plot()` draws the
#'   profile means in every known class.
#' @section Program defaults:
#'   `defaults` sets other arguments to the values another program uses when
#'   its user leaves them out, so that the fit is the model that program fits
#'   by default (the model, not every digit it prints). It is the same as
#'   writing those arguments in the call, and an argument the call gives wins
#'   (for `variance_model`, also `model`, `volume`, `shape` or `orientation`).
#'   `print()` names the preset, and `get_results(fit, "defaults")` has one
#'   row per argument it sets: `preset`, `program`, `argument`, `value` and
#'   `applied` (`FALSE` where the call's own argument won). [update()] keeps
#'   the preset, the bootstrap, [bootstrap_lrt()] and [sensitivity()] refit
#'   the same model, and [enumerate_lpa()] and [enumerate_lca()] take
#'   `defaults` for every candidate.
#'   * `"mplus"` (Mplus 9.1, `TYPE = MIXTURE`): `variance_model = "equal"`,
#'     variances equal across the profiles and covariances zero, and
#'     `missing = "fiml"`, every row with an observed indicator. In [lca()]
#'     `missing = "fiml"` only, as Mplus's latent class model is latents'
#'     own; growth mixtures are in [mixture_regression()].
#'   * Latent GOLD 6.1 has no preset: its Cluster model (profile-specific
#'     variances, local independence) is latents' own, and its Bayes
#'     constants of 1, which make its estimates posterior modes, are
#'     `prior = bayes_constants()` ([bayes_constants()]).
#'   * The preset does not cover the standard errors (Mplus's MLR errors are
#'     `vcov_type = "robust"` without the factor n/(n - 1)), the entropy
#'     (latents' is Mplus's; Latent GOLD's entropy R-squared divides by the
#'     entropy of the class sizes), the reference class of covariate tables
#'     (the last class in latents and Mplus, effect coding in Latent GOLD),
#'     the random starts and convergence criteria (they decide whether the
#'     maximum is found, not which model has it), or ordinal and count
#'     indicators, which are fitted as latents fits them.
#'
#'   Compared in `equivalence/presets` with default runs of the Mplus Demo
#'   9.1.1 and Latent GOLD 6.1 on the User's Guide examples 7.9, 7.3 and 8.1,
#'   with and without missing values: the log likelihood, parameter count,
#'   estimates and standard errors agree. Latent GOLD's default
#'   (posterior-mode) run of example 7.9 has a log likelihood 0.002 lower.
#' @section Fixed and equal means, variances and class proportions:
#'   `constraints` (see [lca()] for response probabilities) also fixes and
#'   equates means, variances and class proportions, as Mplus does with `@`
#'   and equality labels in a class-specific `MODEL` and Latent GOLD with
#'   `=` restrictions. Its rows carry `parameter`: `"mean"` and
#'   `"variance"` with `class` (or `profile`) and `indicator`;
#'   `"proportion"` with `class` alone; and either `value`, the number the
#'   parameter is fixed at (on the data's own scale), or `equal`, a label
#'   shared by parameters held equal, across classes or indicators. A row
#'   without `parameter` (or with `"probability"`) is a response
#'   probability, so the tables [lca()] takes are unchanged.
#'   * Under a structure with equal variances (`"EEI"`) a class has no
#'     variance of its own: a variance row restricts the shared variance of
#'     its indicator, whichever class it names.
#'   * Estimation: a constrained M-step, exact for the proportions (one
#'     simplex, as for response probabilities) and conditional for the
#'     Gaussian part, an expectation/conditional-maximisation step (Meng and
#'     Rubin, 1993): the means given the previous variances (an equality
#'     set is the precision-weighted pooled mean), then the variances given
#'     the means (an equality set pools the sums of squares). Each step
#'     raises the likelihood, missing values are integrated out under
#'     `missing = "fiml"`, and every start begins on the constraints. The
#'     parameter count is the dimension of the constrained set; a fixed
#'     parameter has no standard error (`NA` in `"profiles"`, named in
#'     `fixed_by_constraints`), equal parameters share one, and
#'     `compare_models(constrained, free, test = "lrt")` tests the
#'     constraints. Class numbers are kept as described in [lca()].
#'   * Means and variances are constrained under a diagonal structure,
#'     `"VVI"` or `"EEI"` (`variance_model` and `covariance_model` at their
#'     defaults, or `"equal"`), and not with centring or scaling, known
#'     classes, `prior`, `noise`, `fixed` or `direct_effects`
#'     (`latents_bad_argument`). They take `profile_covariates`; the
#'     proportions do not, as membership covariates make them functions of
#'     the covariates.
#'     A row that names an unknown class or indicator, fixes a variance
#'     below `min_variance` or a proportion outside (0, 1), sets
#'     proportions that cannot sum to one, names a parameter twice or puts
#'     two kinds in one set is refused with `latents_bad_constraints`.
#'
#'   Compared in `equivalence/constraints-parameters` with the Mplus Demo
#'   9.1.1 (ML and MLR) and Latent GOLD 6.1 on three data sets, with missing
#'   values and a binary indicator: log likelihood, parameter count,
#'   estimates and standard errors agree. Mplus's errors of a fixed class
#'   proportion with the others free, which it can write only through
#'   `MODEL CONSTRAINT`, are up to 3% from the inverse Hessian, which
#'   latents gives. Equal proportions also agree with mclust's `equalPro`,
#'   MoEClust and Rmixmod. With a membership covariate, compared in
#'   `equivalence/constraints-covariates` with both programs.
#' @section Direct effects by class and on ordinal and count indicators:
#'   An effect on an ordinal indicator adds `b' z` to its class location: in
#'   the adjacent-category model `log P(c + 1) / P(c) = a_c + eta_k + b' z`, in
#'   the cumulative one `P(u <= c) = F(tau_c - eta_k - b' z)` (Mplus `u ON z`
#'   for a `CATEGORICAL` item, with the class thresholds held parallel;
#'   `MASS::polr()` with one class). An effect on a count indicator multiplies
#'   its class mean by `exp(b' z)` (Mplus `COUNT` `u ON z`; `glm()`,
#'   `MASS::glm.nb()` and `pscl::zeroinfl(u ~ z | 1)` with one class). The
#'   class locations and means are reported at covariate zero.
#'
#'   `list("u ~ z" = "varying")` estimates one effect per class (Mplus
#'   `%c#k% u ON z`, Latent GOLD `u <- 1 + Cluster + z | Cluster`), on any
#'   kind of indicator; `"direct_effects"` then has a first column `profile`,
#'   `NA` for an effect the classes share. With every continuous indicator
#'   given the same class-varying covariates the model is the expert network
#'   of a Gaussian mixture of experts (`MoEClust::MoE_clust(expert = ~ z)`;
#'   Murphy and Murphy 2020), fitted under any of the 14 covariance structures
#'   by a weighted least squares per class (Zellner 1962). Otherwise effects on
#'   continuous indicators need a diagonal structure (EEI or VVI).
#'   Class-varying effects on continuous indicators are not combined with
#'   factor structures; effects on ordinal and count indicators, like those on
#'   categorical ones, combine with membership covariates and not with `time`,
#'   `prior`, `noise`, `fixed` or `start`; censored indicators take none.
#'   `equivalence/direct-effects-varying` and
#'   `equivalence/direct-effects-ordinal-count` compare the models with Mplus
#'   9.1.1 (ML and MLR), Latent GOLD 6.1 and MoEClust.
#'
#' @references
#'   Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via
#'   the ECM algorithm: A general framework. *Biometrika*, 80(2), 267-278.
#'   \doi{10.1093/biomet/80.2.267}
#'
#'   Murphy, K., & Murphy, T. B. (2020). Gaussian parsimonious clustering
#'   models with covariates and a noise component. *Advances in Data
#'   Analysis and Classification*, 14(2), 293-325.
#'   \doi{10.1007/s11634-019-00373-8}
#'
#'   Zellner, A. (1962). An efficient method of estimating seemingly
#'   unrelated regressions and tests for aggregation bias. *Journal of the
#'   American Statistical Association*, 57(298), 348-368.
#'   \doi{10.1080/01621459.1962.10480664}
#' @seealso [lca()] for categorical indicators; [multilpa()] for the two-level
#'   model; [enumerate_lpa()] to compare numbers of profiles.
#' @examples
#' fit <- lpa(srl, c("cognitive_strategies", "intrinsic_value",
#'                   "self_efficacy", "self_regulation", "test_anxiety"),
#'            n_profiles = 2, variance_model = "equal",
#'            covariance_model = "full", n_starts = 3, seed = 1)
#' fit
#' get_results(fit, "profile_probabilities")
#' plot(fit, what = "raincloud")
#'
#' # Profiles in two known classes: equal measurement, then equal means only.
#' scores <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
#' vars <- c("cognitive_strategies", "self_efficacy", "test_anxiety")
#' same <- lpa(scores, vars, n_profiles = 2, model = "EEI",
#'             known_class = "half", n_starts = 2, seed = 1)
#' means <- lpa(scores, vars, n_profiles = 2, model = "EEI",
#'              known_class = "half", invariance = "means", n_starts = 2,
#'              seed = 1)
#' get_results(same, "profile_probabilities")
#' compare_models(same, means, test = "lrt")
#'
#' # The model Mplus fits by default: variances equal across the profiles.
#' mplus <- lpa(srl, vars, n_profiles = 2, defaults = "mplus", n_starts = 2,
#'              seed = 1)
#' get_results(mplus, "defaults")
#'
#' # Profiles equally large, with the same test-anxiety mean; tested
#' # against the free model.
#' rules <- data.frame(class = c(1, 2, 1, 2),
#'                     parameter = c("mean", "mean", "proportion", "proportion"),
#'                     indicator = c("test_anxiety", "test_anxiety", NA, NA),
#'                     equal = c("anxiety", "anxiety", "size", "size"))
#' free <- lpa(srl, vars, n_profiles = 2, n_starts = 3, seed = 1)
#' constrained <- lpa(srl, vars, n_profiles = 2, constraints = rules,
#'                    n_starts = 3, seed = 1)
#' get_results(constrained, "constraints")
#' compare_models(constrained, free, test = "lrt")
#' @export
lpa <- function(data, vars, n_profiles, ..., known_class = NULL,
                invariance = c("measurement", "full", "means", "none"),
                defaults = c("latents", "mplus"),
                distribution = c("normal", "t", "skew_normal", "skew_t"),
                estimator = c("ml", "bayes")) {
  .latents_check_data_frame(data, substitute(data))
  distribution <- .latents_match_arg(distribution, .lpa_distribution_choices(),
                                     "distribution")
  # Non-normal profiles have their own engine (R/lpa-distribution.R); the
  # normal model below is what it was.
  if (!identical(distribution, "normal")) {
    plain_call <- is.null(known_class) && missing(defaults)
    .latents_require(
      "`known_class` and `defaults` are not available with a non-normal `distribution` yet" =
        plain_call,
      .class = c("latents_unsupported_distribution", "latents_bad_argument"))
    return(.lpa_distribution_fit(data, vars, n_profiles, distribution, list(...),
                                 match.call()))
  }
  if (identical(.latents_match_arg(estimator, c("ml", "bayes"), "estimator"), "bayes")) {
    return(.latents_bayes_dispatch(
      data, vars, n_profiles, list(...),
      c(known_class = !is.null(known_class), invariance = !missing(invariance),
        defaults = !missing(defaults)),
      match.call(), engine = .latents_bayes_lpa))
  }
  .multilpa_single_level_call("lpa", "multilpa", list(...))
  preset <- .latents_preset_resolve(
    .latents_match_arg(defaults, c("latents", "mplus"), "defaults"),
    "lpa", ...names())
  if (!is.null(known_class)) {
    fit <- .latents_known_class_fit(
      data, vars, n_profiles, c(list(...), preset$arguments), known_class,
      .latents_match_arg(invariance, c("measurement", "full", "means", "none"),
                         "invariance"), "lpa", match.call())
    fit$defaults <- preset$record
    return(.latents_keep_data(fit, data))
  }
  .latents_known_unused(!missing(invariance))
  fit <- .multilpa_quiet_single_level(if (length(preset$arguments) == 0L) {
    multilpa(data, vars, id = NULL, n_profiles = n_profiles, ...)
  } else {
    .latents_preset_fit(multilpa, c(list(data = data, vars = vars, id = NULL,
                                         n_profiles = n_profiles), list(...)), preset)
  })
  # The call the caller wrote, so that `update()` refits from the caller's
  # objects rather than from this function's argument names.
  fit$call <- match.call()
  fit$defaults <- preset$record
  fit
}

#' Fit a latent class model that groups observations by their pattern of
#' categorical responses
#'
#' @description
#' `lca()` fits a latent class model, which describes heterogeneity in
#' categorical response patterns through a specified number of latent classes.
#' Each class is characterized by the probabilities of the response categories
#' for each indicator, which describe how response patterns differ between
#' classes.
#'
#' `lca()` estimates the class-specific response probabilities and class
#' proportions, together with posterior membership probabilities for each
#' observation. Indicators are assumed independent conditional on class
#' membership unless associations between selected indicators are explicitly
#' specified. The posterior probabilities describe uncertainty in
#' classification; an observation's assigned class is a summary of these
#' probabilities.
#'
#' The model treats observations as independent. For observations nested within
#' groups, use [multilca()]. Ordinal and count indicators can also be fitted
#' using the structured measurement models described in [multilpa()].
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the discrete indicator columns. Numeric, integer,
#'   logical, character and factor columns are accepted, and every distinct
#'   value of a column is one category. Columns named in `ordinal` or `count`
#'   (through `...`) are modelled as such; the rest are categorical.
#' @param n_classes Number of classes; a positive integer.
#' @param ... Further arguments, passed through [multilca()] to [multilpa()],
#'   which documents all of them. The ones used most often:
#'   * `missing`: `"error"` (default) stops when an indicator has a missing
#'     value; `"fiml"` keeps every row and uses the responses it has.
#'   * `ordinal`, `count`, `censored`: indicators in `vars` modelled as
#'     ordered categories, as counts or as censored-normal values instead of
#'     as unordered categories, with `ordinal_model`, `link`, `count_model`
#'     and `censoring` as under [multilpa()].
#'   * `local_dependence`: pairs of indicators, written `"item1:item2"`,
#'     that stay associated within a class; a named list,
#'     `list("item1:item2" = 1)`, keeps a pair associated in the classes it
#'     names only. See *Local dependence in chosen classes*.
#'   * `n_starts` (default 10) and `seed`: the number of starts and the seed
#'     that makes them reproducible.
#'   * `min_probability`: the lower bound on a response probability (default
#'     `1e-10`).
#'   * `profile_covariates`: covariates that predict class membership.
#'   * `direct_effects`: covariates that act on an indicator within the
#'     classes, written `"indicator ~ covariate"`: the covariate moves the
#'     log odds of each category against the first by the same amount in
#'     every class (item bias), and `"responses"` reports the probabilities
#'     at covariate zero; `get_results(fit, "direct_effects")` has the
#'     effects. See *Direct effects on categorical indicators*. On an
#'     `ordinal` or `count` indicator the covariate moves its location or
#'     log mean, and `list("u ~ z" = "varying")` gives one effect per class;
#'     [lpa()] describes both under *Direct effects by class and on
#'     ordinal and count indicators*.
#'   * `penalty = "lasso"`, with `profile_covariates` and binary indicators:
#'     a regularised screen for item bias. Every covariate x indicator
#'     direct effect is free under an L1 penalty `lambda` (on the effects
#'     of the standardised covariates, per observation; `NULL`, the
#'     default, takes a grid of 20), and the BIC, counting the non-zero
#'     effects, chooses one. The result is not a fit but a screen:
#'     `as.data.frame()` has one row per `lambda`, `indicator` and
#'     `covariate` with the `estimate`, `selected` (not zero at the chosen
#'     lambda) and `chosen` (the row's lambda is the chosen one);
#'     `as.data.frame(x, what = "path")` has the log likelihood and BIC per
#'     lambda.
#'
#'   `id` and `n_group_classes` are not accepted (they belong to the
#'   two-level model), and neither is `n_profiles`: the number of classes is
#'   `n_classes`.
#' @param known_class `NULL` (default), or the name of a column of `data`
#'   holding an observed grouping without missing values: a class variable
#'   whose membership is known, Mplus's `KNOWNCLASS`. See *Known classes* in
#'   [lpa()], which applies here with response probabilities in place of
#'   means and variances.
#' @param invariance With `known_class`, what is equal across the known
#'   classes: `"measurement"` (default), the response probabilities;
#'   `"full"`, the class sizes too; `"none"`, nothing (a separate latent
#'   class model in every known class).
#' @param constraints `NULL` (default), or a data frame of fixed and equal
#'   response probabilities, one row per probability: `class` (or
#'   `profile`), `indicator`, `category` (a label as in the `"responses"`
#'   table), and either `value`, the number the probability is fixed at, or
#'   `equal`, a label shared by probabilities held equal. See *Fixed and
#'   equal response probabilities*. A `parameter` column (default
#'   `"probability"`) also fixes and equates means, variances and class
#'   proportions; see *Fixed and equal means, variances and class
#'   proportions* in [lpa()].
#' @param defaults Whose defaults fill in the arguments the call leaves out:
#'   `"latents"` (default) or `"mplus"` (Mplus 9.1: `missing = "fiml"`). An
#'   argument given in the call
#'   wins. See *Program defaults* in [lpa()]; `get_results(fit, "defaults")`
#'   lists what the preset set.
#' @param class_variables `NULL` (default), or a named list that assigns the
#'   indicators to two class variables, such as
#'   `list(a = c("u1", "u2", "u3"), b = c("u4", "u5", "u6"))`. The model then
#'   has two latent class variables, each measured by its own indicators;
#'   `n_classes` gives a number of classes for each, such as
#'   `c(a = 2, b = 3)`, and `vars` can be left out. The fit has class
#'   `latents_class_variables`; `as.data.frame(fit, what = )` returns its
#'   tables: `"items"` (item probabilities per class variable), `"joint"`,
#'   `"marginal"` and `"conditional"` (the class tables; the conditional
#'   table is that of the second class variable given the first),
#'   `"regression"` (the same table as logits of the second class variable on
#'   the first, last classes as reference), `"posterior"`, `"classification"`
#'   and `"fit"`. Besides the model arguments such a fit takes `n_starts`
#'   (default 10), `seed`, `max_iter` and `tol`. Standard errors are not
#'   computed yet.
#' @param association With `class_variables`, the joint distribution of the
#'   two class variables: `"saturated"` (default), a full table of joint class
#'   probabilities, which is also the regression of the second class variable
#'   on the first; or `"independent"`, the product of the two marginal
#'   distributions.
#' @param factor_levels `NULL` (default), or the number of ordered levels of each
#'   discrete factor, for a latent class factor model (Magidson and Vermunt
#'   2001; Latent GOLD's DFactor): `3` is one factor with three levels, `c(2, 2)`
#'   two independent dichotomous factors. The levels of a factor have the equally
#'   spaced scores 0 to 1, the classes are the combinations of the levels, and
#'   the logit of each response category against the first is an intercept plus
#'   one loading per factor times its score, so the response probabilities are
#'   restricted instead of free in every class. Leave `n_classes` out. The
#'   controls are `n_starts`, `max_iter`, `tol`, `seed` and `missing`; the fit
#'   has class `latents_discrete_factors`, and `as.data.frame(fit, what = )`
#'   returns `"parameters"` (intercepts and loadings with standard errors),
#'   `"levels"` (level probabilities), `"classes"`, `"probabilities"` (the
#'   implied response probabilities of every class) or `"posteriors"`.
#' @param response_style `NULL` (default), or `"extreme"` or `"midpoint"` to
#'   add a response-style class to a model whose indicators are all ordinal.
#'   Beside the `n_classes` content classes, which move every item up or down
#'   its categories as with `ordinal`, two style classes differ in how much
#'   they use the two end categories (`"extreme"`) or the middle category
#'   (`"midpoint"`) of every item, by one logit shared by all items (Moors
#'   2003; Morren, Gelissen and Vermunt 2011). Content and style classes are
#'   independent. The fit has class `latents_response_style`;
#'   `as.data.frame(fit)` gives its parameters, one row per parameter
#'   (`parameter`, `indicator`, `class`, `style`, `category`, `estimate`),
#'   `as.data.frame(fit, what = "posteriors")` one row per unit, content class
#'   and style class, and `as.data.frame(fit, what = "fit")` the log
#'   likelihood and criteria. Only `ordinal` and `n_starts` are taken from the
#'   other arguments; standard errors are not computed.
#' @param estimator `"ml"` (default): maximum likelihood, as described above.
#'   `"bayes"`: the posterior distribution by Gibbs sampling with data
#'   augmentation of class membership, under a Dirichlet(`class_prior`) prior
#'   on the class sizes and a Dirichlet(`item_prior`) prior on each class's
#'   response probabilities of an indicator (both default 1, uniform). The
#'   sampler takes, in `...`, only `n_chains` (default 4), `n_iter` (sweeps
#'   per chain, default 2000), `burn_in` (default half of `n_iter`), `thin`
#'   (default 1), `seed`, `class_prior`, `item_prior` and `pivot`. Every draw
#'   is relabelled to the pivot, `"ml"` (default, the maximum likelihood
#'   solution) or `"map"` (the draw of highest posterior density), with the
#'   matching of [align_labels()]. The result has class `latents_bayes`:
#'   `as.data.frame()` (also [get_results()]) gives one row per parameter
#'   with `parameter`, `class`, `indicator`, `category`, the posterior
#'   `mean`, `median` and `sd`, the 95% credible interval `lower` and
#'   `upper`, the split `rhat` (Gelman and Rubin 1992) and the effective
#'   sample size `ess`; `what = "posteriors"` one row per unit with its
#'   posterior class probabilities; `what = "chains"` one row per chain with
#'   the share of draws relabelled; `what = "draws"` one row per kept draw.
#'   A missing response is left out of the unit's likelihood. A largest
#'   R-hat above 1.1 raises a `latents_no_converge` warning.
#' @return A fitted model of class `multilpa`, or `multilpa_covariates` when
#'   `profile_covariates` is given, or `multilpa_known_class` with
#'   `known_class`. The classes are numbered 1, 2, and so on
#'   in the `profile` column of its tables. [get_results()] returns the
#'   tables by name, among them:
#'   * `"responses"` (also `as.data.frame(fit)`): one row per class,
#'     indicator and category, with the response probability and its
#'     standard error;
#'   * `"constraints"` (with `constraints` only): one row per constrained
#'     parameter, `profile`, `parameter`, `indicator`, `category`,
#'     `constraint` (`"fixed"` or `"equal"`), `set`, `value` and
#'     `estimate`;
#'   * `"profile_probabilities"`: the proportion of each class;
#'   * `"assignments"`: the data with each row's most likely class and its
#'     posterior probabilities;
#'   * `"classification"` and `"entropy"`: how clearly the rows are
#'     classified;
#'   * `"residuals"`: bivariate residuals, which show pairs of indicators
#'     the classes do not explain;
#'   * `"information_criteria"` and `"starts"`.
#'
#'   The fit's `call` records the original `lca()` call.
#' @section Conditions:
#'   Errors: `latents_bad_argument` when `id`, `n_group_classes` or
#'   `n_profiles` is passed; `latents_bad_data` when a column is missing from
#'   `data` or an indicator has missing values under `missing = "error"`;
#'   `latents_bad_categorical` when `categorical` names a column not in
#'   `vars`. Warnings: `latents_unidentified` when the model has more free
#'   parameters than the table of response patterns has free cells,
#'   `latents_unconverged` when the reported start did not converge, and
#'   `latents_small_classes` when a class is nearly empty. [multilpa()]
#'   raises the others, and [latents-conditions] lists them all.
#' @section Clustered observations:
#'   `lca()` treats the rows as independent. For rows nested in clusters,
#'   such as students in schools (Mplus `TYPE = COMPLEX`), fit the same model
#'   with [multilca()], `id` the cluster and `n_group_classes = 1`: its
#'   estimates and likelihood are those of `lca()`, while
#'   `parameter_inference(fit, vcov_type = "robust")` gives standard errors
#'   clustered on `id` and `compare_models(test = "scaled_lrt")` scales the
#'   likelihood-ratio test for the clustering.
#' @section Fixed and equal response probabilities:
#'   `constraints` restricts chosen response probabilities, as Mplus does
#'   with `@` and equality labels on thresholds (User's Guide example 7.13)
#'   and Latent GOLD with `=` restrictions. A row with `value` fixes one
#'   probability (between `min_probability` and one minus it: a practical
#'   zero is `plogis(-15)`, Mplus's threshold of 15); rows sharing an
#'   `equal` label are equal, across items, classes or categories
#'   (`P(u = 0 | 2) = P(u = 1 | 1)` is example 7.13's `p2 = -p1`). Each
#'   class's probabilities still sum to one, so a binary item's other
#'   category follows a fixed one. Functions of parameters (Mplus's general
#'   `MODEL CONSTRAINT`, ratios, inequalities) are not offered.
#'   * Class numbers: the class a row names is the class of that number in
#'     every table. Every start begins on the constraints and fitting never
#'     renumbers classes; [align_labels()], the bootstrap and seed
#'     sensitivity swap only classes the constraints treat alike.
#'   * Estimation: the restrictions are linear in the probabilities, so the
#'     M-step is the exact maximum over an affine set: closed form for a
#'     fixed probability and for one probability equal across items or
#'     classes (the pooled proportion), Newton's method on the convex dual
#'     otherwise. The parameter count is the dimension of that set. Standard
#'     errors use the observed (or robust) information in it; a fixed or
#'     determined probability has none (`NA` in `"responses"`, named in the
#'     `fixed_by_constraints` attribute of [parameter_inference()]), equal
#'     probabilities share one.
#'   * `compare_models(constrained, free, test = "lrt")` tests the
#'     constraints; the second fit's constraints must hold in the first.
#'   * Constraints take `missing`, weights, the start controls, continuous
#'     indicators beside the categorical ones and `profile_covariates`
#'     (the membership model is fitted with the constrained measurement;
#'     Mplus's `c ON x` with `@` and labels); not `known_class`,
#'     `group_covariates`, `direct_effects`, `local_dependence`,
#'     `fixed`, `prior`, `noise`, ordinal or count indicators
#'     (`latents_bad_argument`). A table that is malformed, names an unknown
#'     class, indicator or category, fixes a value out of range, names a
#'     probability twice, has a set of one, or cannot be met by any
#'     probabilities is refused with `latents_bad_constraints`.
#'
#'   Compared with Mplus example 7.13 (log likelihood -2208.165, 5
#'   parameters), Latent GOLD 6.1 and the Mplus Demo on a nominal item
#'   (`equivalence/mplus-ug-constraints`).
#' @section Direct effects on categorical indicators:
#'   `direct_effects = "u ~ z"` makes a covariate act on an item within the
#'   classes, by the same amount in every class, so that what the covariate
#'   explains is not read as a difference between the classes (differential
#'   item functioning; Bandeen-Roche et al. 1997). For an item with
#'   categories `1..C` (binary or nominal),
#'   `log P(u = c | k, z) / P(u = 1 | k, z) = a_kc + b_c' z`: the first
#'   category is the reference, with one effect per covariate and
#'   non-reference category. Covariates are numeric and observed in every row.
#'
#'   * A binary item's effect is the slope of `glm(u ~ z, family = binomial)`
#'     and of Mplus's `u ON z` for a `CATEGORICAL` item; Mplus's threshold is
#'     `tau_k = -a_k2`, the `threshold` column of `"responses"`. For an Mplus
#'     `NOMINAL` item, measured against its last category, `u#c ON z` is
#'     `b_c - b_C`.
#'   * `"responses"` reports the probabilities at `z = 0`, as the profile
#'     means of a continuous indicator with a direct effect are at `z = 0`;
#'     posteriors, assignments, residuals and [predict()] use each row's own
#'     covariate values. `"direct_effects"` has one row per effect with a
#'     `category` column, the category whose log odds against the first the
#'     effect moves.
#'   * The effects combine with `profile_covariates` (Mplus User's Guide
#'     example 7.12), two-level fits, `missing = "fiml"` (an unobserved item
#'     contributes nothing), sampling weights, `local_dependence` between
#'     other items and continuous indicators; not with `time`, `prior`,
#'     `noise`, `fixed` or `start` (`latents_bad_argument`), and ordinal and
#'     count items take none.
#'   * Each item's M-step is a weighted multinomial logistic regression with
#'     class intercepts and common slopes, solved by Newton steps that never
#'     lower the expected log likelihood. An effect beyond 20 logits per
#'     standard deviation of its covariate, or a class logit at the
#'     covariates' means beyond 15, is at the edge of the parameter space: the
#'     fit warns (`latents_extreme_coefficients`) and Wald inference is
#'     refused (`latents_boundary_fit`). A covariate whose zero lies so far
#'     from its values that the probabilities at zero underflow (a logit
#'     beyond 700) fails every start (`latents_all_starts_failed`); centre it.
#'
#'   Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J.
#'   (1997). Latent variable regression for multiple discrete outcomes.
#'   *Journal of the American Statistical Association*, 92, 1375-1386.
#' @section Local dependence in chosen classes:
#'   `local_dependence = list("u2:u3" = 1)` gives the two items a free joint
#'   distribution in class 1 and keeps them independent in the other
#'   classes: Mplus's `u2 WITH u3` under `%c#1%` (User's Guide example 7.16,
#'   `PARAMETERIZATION = RESCOVARIANCES`, the same model) and Latent GOLD's
#'   association restricted to chosen clusters. Each value lists the classes
#'   in which its pair is dependent (`1:2`, every class of two, is
#'   `"u2:u3"` exactly; an empty `integer()`, no class, is the model without
#'   the dependence). Several pairs are named in one list.
#'
#'   * The class numbers are the fit's own: the restriction is part of the
#'     model, so the class in which the pair is free is class 1 of every
#'     start and of the reported fit (`profile_1` in the tables). Which
#'     group of respondents it describes is whatever the maximum finds; a
#'     different choice of class is a different model, compared on its log
#'     likelihood. [align_labels()] renumbers the restriction with the classes.
#'   * In the other classes the pair's probabilities in `"responses"` are the
#'     products of its two items' probabilities, and the `ratio` column of
#'     `get_results(fit, "local_dependence")` is 1 there. Each such class
#'     has `(C1 - 1)(C2 - 1)` parameters fewer, `C1` and `C2` the items'
#'     categories.
#'   * Wald inference charts the pair log-linearly: its coordinates on the
#'     unconstrained scale are the items' logits against their last
#'     categories (`response_logit`) and the log odds ratios
#'     (`response_association`), held at zero where the items are
#'     independent; Mplus's WITH estimate is that log odds ratio.
#'     The bootstrap of [parameter_inference()], [bootstrap_lrt()] and seed
#'     sensitivity refuse such a fit (`latents_unsupported_inference`).
#'   * Only categorical pairs; not combined with membership covariates or
#'     `fixed`. A class beyond `n_classes`, a value that is not distinct
#'     whole numbers, or a continuous pair raises `latents_bad_argument`.
#' @seealso [lpa()] for continuous indicators; [multilca()] for the
#'   two-level model; [enumerate_lca()] to compare numbers of classes.
#' @examples
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                           "tv_video_games", "sports"),
#'            n_classes = 2, n_starts = 3, seed = 1)
#' fit
#' get_results(fit, "profile_probabilities")
#' plot(fit, what = "heatmap")
#'
#' # The same classes early and late in the study, with sizes that may differ.
#' timing <- transform(student_esm, period = ifelse(day <= 3, "early", "late"))
#' periods <- lca(timing, c("time_with_friends", "on_social_media",
#'                          "tv_video_games", "sports"),
#'                n_classes = 2, known_class = "period", n_starts = 2, seed = 1)
#' get_results(periods, "profile_probabilities")
#'
#' # Two items associated in class 1 only, independent in class 2.
#' paired <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                              "tv_video_games", "sports"), n_classes = 2,
#'               local_dependence = list("on_social_media:tv_video_games" = 1),
#'               n_starts = 2, seed = 1)
#' get_results(paired, "local_dependence")
#'
#' # Class 1 never uses social media (a practical zero), and time with friends
#' # is as likely in both classes; tested against the free model.
#' rules <- data.frame(class = c(1, 1, 2),
#'                     indicator = c("on_social_media", "time_with_friends",
#'                                   "time_with_friends"),
#'                     category = "yes", value = c(plogis(-15), NA, NA),
#'                     equal = c(NA, "friends", "friends"))
#' constrained <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                                   "tv_video_games", "sports"),
#'                    n_classes = 2, constraints = rules, n_starts = 3, seed = 1)
#' get_results(constrained, "constraints")
#' compare_models(constrained, fit, test = "lrt")
#' @export
lca <- function(data, vars, n_classes, ..., known_class = NULL,
                invariance = c("measurement", "full", "none"), constraints = NULL,
                defaults = c("latents", "mplus"), class_variables = NULL,
                association = c("saturated", "independent"),
                factor_levels = NULL,
                response_style = NULL,
                estimator = c("ml", "bayes")) {
  .latents_check_data_frame(data, substitute(data))
  # A regularised screen of direct effects is its own engine (R/lasso-dif.R).
  if ("penalty" %in% ...names()) {
    return(.latents_lasso_dif(
      data, vars, n_classes,
      c(list(...), if (!is.null(known_class)) list(known_class = known_class),
        if (!is.null(constraints)) list(constraints = constraints)), match.call()))
  }
  # Several class variables are a model of their own (R/class-variables.R);
  # without `class_variables` the call is the one it always was.
  if (!is.null(class_variables)) {
    if (!is.null(known_class) || !is.null(constraints)) {
      stop(errorCondition(paste(
        "A model with `class_variables` does not take `known_class` or",
        "`constraints`."), class = "latents_bad_argument", call = NULL))
    }
    return(.scv_fit(data, class_variables, n_classes, association,
                    if (missing(vars)) NULL else vars, list(...), match.call()))
  }
  if (!missing(association)) {
    stop(errorCondition(
      "`association` applies to a model with `class_variables`.",
      class = "latents_bad_argument", call = NULL))
  }
  # Discrete ordered factors are their own engine (R/discrete-factors.R).
  if (!is.null(factor_levels)) {
    .latents_check_constraint_conflicts(c("discrete factors" = !is.null(constraints)))
    .latents_require("`known_class` cannot be combined with `factor_levels`." =
                       is.null(known_class))
    return(.latents_discrete_factors(
      data, vars, factor_levels,
      n_classes = if (missing(n_classes)) NULL else n_classes,
      call = match.call(), ...))
  }
  if (!is.null(response_style)) {
    return(.response_style_lca(
      data, vars, n_classes, response_style, list(...),
      c(known_class = !is.null(known_class), invariance = !missing(invariance),
        constraints = !is.null(constraints), defaults = !missing(defaults)),
      match.call()))
  }
  if (identical(.latents_match_arg(estimator, c("ml", "bayes"), "estimator"), "bayes")) {
    return(.latents_bayes_dispatch(
      data, vars, n_classes, list(...),
      c(known_class = !is.null(known_class), invariance = !missing(invariance),
        constraints = !is.null(constraints), defaults = !missing(defaults)),
      match.call()))
  }
  .multilpa_single_level_call("lca", "multilca", list(...))
  if ("n_profiles" %in% names(list(...))) {
    stop(errorCondition(
      "`lca()` takes the number of classes as `n_classes`, not `n_profiles`.",
      class = "latents_bad_argument", call = NULL))
  }
  preset <- .latents_preset_resolve(
    .latents_match_arg(defaults, c("latents", "mplus"), "defaults"),
    "lca", ...names())
  if (!is.null(known_class)) {
    .latents_check_constraint_conflicts(c("known classes" = !is.null(constraints)))
    fit <- .latents_known_class_fit(
      data, vars, n_classes, c(list(...), preset$arguments), known_class,
      .latents_match_arg(invariance, c("measurement", "full", "none"), "invariance"),
      "lca", match.call())
    fit$defaults <- preset$record
    return(.latents_keep_data(fit, data))
  }
  .latents_known_unused(!missing(invariance))
  # Passed on only when given, so a fit without constraints is the call it
  # always was.
  fit <- .multilpa_quiet_single_level(if (length(preset$arguments) > 0L) {
    .latents_preset_fit(multilca, c(list(data = data, vars = vars, id = NULL,
                                         n_profiles = n_classes), list(...),
                                    if (!is.null(constraints))
                                      list(constraints = constraints)), preset)
  } else if (is.null(constraints)) {
    multilca(data, vars, id = NULL, n_profiles = n_classes, ...)
  } else {
    multilca(data, vars, id = NULL, n_profiles = n_classes, ...,
             constraints = constraints)
  })
  fit$call <- match.call()
  fit$defaults <- preset$record
  fit
}

#' Fit latent profile models with different numbers of profiles and covariance
#' structures, and compare them
#'
#' @description
#' `enumerate_lpa()` fits latent profile models with different numbers of
#' profiles and specified covariance structures. It brings together evidence
#' about fit, classification, and estimation stability to support selection
#' of the number of profiles and their covariance specification. Each fitted
#' candidate remains available for detailed examination.
#'
#' @details
#' This is the single-level interface to [enumerate_classes()].
#' For observations nested in groups, use [enumerate_classes()] with the
#' grouping column as `id`, which also varies the number of group classes.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns.
#' @param n_profiles Numbers of profiles to compare, specified as positive
#'   integers. Default `1:4`.
#' @param model The covariance structures to fit at every number of
#'   profiles; each structure with each number of profiles is one candidate.
#'   * `"basic"` (default): four structures. `"EEI"`: the profiles share
#'     their variances and the indicators are uncorrelated within a profile.
#'     `"VVI"`: each profile has its own variances, still uncorrelated.
#'     `"EEE"`: the profiles share one covariance matrix. `"VVV"`: each
#'     profile has its own covariance matrix.
#'   * `"all"`: all fourteen structures of mclust.
#'   * One or more of the codes `"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`,
#'     `"VVI"`, `"EEE"`, `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`,
#'     `"EVV"`, `"VVV"`: those structures only. [multilpa()] explains the
#'     three letters.
#'   * `NULL`: no structures are crossed, and every candidate has the
#'     structure [multilpa()] fits by default (`"VVI"`).
#'
#'   Giving `variance_model`, `covariance_model`, `volume`, `shape` or
#'   `orientation` in `...` sets one structure for every candidate; `model`
#'   must then be left out.
#' @param ... Further arguments for [multilpa()], used for every candidate,
#'   such as `missing` (`"error"` or `"fiml"`), `n_starts`, `seed`,
#'   `boundary` (`"allow"` or `"exclude"`) and `categorical`. `id` and
#'   `n_group_classes` are not accepted. `cv`, a number of folds, adds the
#'   cross-validated log likelihood of every candidate, as in
#'   [enumerate_classes()].
#' @param defaults As in [lpa()], for every candidate: `"latents"` (default),
#'   or `"mplus"`. Under `"mplus"` every candidate has equal
#'   variances unless `model` (or a structure in `...`) is given; each
#'   candidate records the preset.
#' @param distribution The distributions of the indicators within a profile
#'   to cross with the numbers of profiles and the structures: one or more of
#'   `"normal"` (default), `"t"`, `"skew_normal"` and `"skew_t"`, as in
#'   [lpa()]. With `"normal"` alone the grid is the one described above. Any
#'   other value gives a grid over distributions: a skewed or heavy-tailed
#'   scale is fitted by normal profiles as several profiles (Bauer and Curran
#'   2003), and the grid shows whether the number of profiles the criteria
#'   prefer is still preferred when a profile may be skewed or heavy-tailed.
#'   Such a grid fits the structures `"EEI"`, `"VVI"`, `"EEE"` and `"VVV"`
#'   (`model = "basic"` is all four, `NULL` is `"VVI"`), needs complete data,
#'   and takes `n_starts`, `max_iter`, `tol`, `seed`, `df`, `min_variance`
#'   and `boundary` in `...`, as [lpa()] does for those distributions; a
#'   candidate that ended on a bound has `boundary` `TRUE` in the table of
#'   candidates.
#' @return An object of class `multilpa_enumeration`, as [enumerate_classes()]
#'   returns. [get_candidates()] (also [as.data.frame()]) gives one row per
#'   candidate with its log likelihood, information criteria, entropy,
#'   convergence and replication; [get_best()] and [summary()] the candidate
#'   with the lowest value of each criterion; [plot()] the criteria against
#'   the number of profiles; and [get_candidate()] one fitted candidate, a
#'   `multilpa` fit. A candidate that could not be fitted keeps its row,
#'   with `NA` values.
#'
#'   A grid over distributions has the class
#'   `latents_distribution_enumeration`. Every candidate is the fit [lpa()]
#'   returns for its number of profiles, structure and distribution.
#'   [get_candidates()] (also [as.data.frame()]) has one row per candidate:
#'   `candidate` (its name, such as `"profiles2_VVI_skew_t"`), `n_profiles`,
#'   `distribution`, `model`, `log_likelihood`, `n_parameters`, `aic`, `bic`
#'   and `sabic` (computed from the number of rows in one way for every
#'   distribution), `entropy`, `smallest_profile` (the smallest profile
#'   share), `min_df` (the smallest degrees of freedom of a t or skew-t
#'   candidate), `converged`, `n_best_replicated` and `error`. [get_best()]
#'   (also [summary()]) has one row per criterion and scope: `criterion`,
#'   `among` (`"all"`, or a distribution: the candidate that criterion
#'   prefers among the candidates of that distribution), `candidate`,
#'   `n_profiles`, `distribution`, `model`, `value` and `unfinished_below`. The
#'   choice is among the converged candidates; a candidate that ran out of
#'   iterations has criteria above their final values, and `unfinished_below`
#'   names the lowest one that is below the chosen value all the same (the
#'   chosen candidate is then not the best of its scope; raise `max_iter`),
#'   `NA` when there is none. [plot()] draws BIC
#'   against the number of profiles, a line per distribution, and
#'   [get_candidate()] returns one fit by its name.
#' @section Conditions:
#'   `latents_bad_argument` when `id`, `n_group_classes` or `known_class`
#'   is passed, when `model` names an unknown structure, and when `model` is given together
#'   with `variance_model`, `covariance_model`, `volume`, `shape` or
#'   `orientation`. A `latents_single_start` message names the candidates
#'   whose best log likelihood was reached from one start only.
#'   `latents_unsupported_distribution` (also `latents_bad_argument`) when a
#'   grid over distributions is given a structure, an argument or `defaults`
#'   that the non-normal fits do not take; `latents_bad_argument` for an
#'   unknown `distribution`.
#' @references Bauer, D. J., & Curran, P. J. (2003). Distributional
#'   assumptions of growth mixture models: Implications for overextraction of
#'   latent trajectory classes. *Psychological Methods, 8*(3), 338-363.
#' @seealso [lpa()] to fit one model; [enumerate_lca()] for categorical
#'   indicators; [bootstrap_lrt()] to test one number of profiles against
#'   another.
#' @examples
#' models <- enumerate_lpa(srl, c("cognitive_strategies", "intrinsic_value",
#'                                "self_efficacy", "self_regulation",
#'                                "test_anxiety"),
#'                         n_profiles = 1:3, n_starts = 2, seed = 1)
#' summary(models)
#' plot(models)
#' # One skewed group looks like two normal profiles; a skew-normal profile
#' # needs one.
#' skewed <- data.frame(score = qchisq(ppoints(300), df = 3))
#' checked <- enumerate_lpa(skewed, "score", n_profiles = 1:2, model = "VVI",
#'                          distribution = c("normal", "skew_normal"),
#'                          n_starts = 2, seed = 1)
#' get_best(checked)
#' @export
enumerate_lpa <- function(data, vars, n_profiles = 1:4, model = "basic", ...,
                          defaults = c("latents", "mplus"), distribution = "normal") {
  .multilpa_single_level_call("enumerate_lpa", "enumerate_classes", list(...))
  # Preserve omission: the default gives way to legacy covariance switches
  # and to all-categorical data, whereas an explicit model does not.
  data_expression <- substitute(data)
  .latents_check_data_frame(data, data_expression)
  # A grid over within-profile distributions has its own table
  # (R/lpa-distribution-enumeration.R); the normal grid below is what it was.
  distribution <- .lpa_enumeration_distributions(distribution)
  if (!identical(distribution, "normal")) {
    .latents_require(
      "`defaults` is not available with a non-normal `distribution` yet" = missing(defaults),
      .class = c("latents_unsupported_distribution", "latents_bad_argument"))
    return(.lpa_distribution_enumerate(data, vars, n_profiles, model, !missing(model),
                                       distribution, list(...), data_expression,
                                       match.call()))
  }
  # A preset's structure is one structure for every candidate, so it gives way
  # to a `model` the caller names, as `variance_model` does.
  preset <- .latents_preset_resolve(
    .latents_match_arg(defaults, c("latents", "mplus"), "defaults"),
    "lpa", c(...names(), if (!missing(model)) "model"))
  if (length(preset$arguments) > 0L) {
    arguments <- c(list(data = data, vars = vars, id = NULL, n_profiles = n_profiles),
                   if (!missing(model)) list(model = model), list(...))
    return(.latents_preset_grid(.latents_candidate_data(.multilpa_quiet_single_level(
      .latents_preset_fit(enumerate_classes, arguments, preset)), data_expression),
      preset))
  }
  if (missing(model)) {
    return(.latents_preset_grid(.latents_candidate_data(.multilpa_quiet_single_level(
      enumerate_classes(data, vars, id = NULL, n_profiles = n_profiles, ...)),
      data_expression), preset))
  }
  .latents_preset_grid(.latents_candidate_data(.multilpa_quiet_single_level(
    enumerate_classes(data, vars, id = NULL, n_profiles = n_profiles,
                      model = model, ...)), data_expression), preset)
}

#' Fit latent class models with different numbers of classes, and compare them
#'
#' @description
#' `enumerate_lca()` fits latent class models with different numbers of classes
#' to examine heterogeneity in categorical response patterns. It brings
#' together evidence about fit, classification, and estimation stability to
#' support selection of the number of classes. Each fitted candidate remains
#' available for examination of its class-specific response probabilities and
#' class proportions.
#'
#' @details
#' This is the single-level interface to [enumerate_classes()] for categorical
#' indicators. Every indicator is categorical unless named in `ordinal` or
#' `count`, as in [lca()].
#'
#' For observations nested in groups, use [enumerate_classes()] with the
#' grouping column as `id` and the indicators as `categorical`.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the categorical indicator columns.
#' @param n_classes Numbers of classes to compare, specified as positive
#'   integers. Default `1:4`.
#' @param ... Further arguments for [multilca()], used for every candidate,
#'   such as `missing` (`"error"` or `"fiml"`), `n_starts`, `seed` and
#'   `min_probability`. `id` and `n_group_classes` are not accepted, and
#'   neither is `model`: a latent class model has no covariance structure.
#'   Every indicator is categorical unless named in `ordinal` or `count`.
#'   `categorical` is accepted but has no further effect; its names must be
#'   in `vars`. `cv`, a number of folds, adds the cross-validated log
#'   likelihood of every candidate, as in [enumerate_classes()].
#' @param defaults As in [lca()], for every candidate: `"latents"` (default),
#'   or `"mplus"`; each candidate records the preset.
#' @return An object of class `multilpa_enumeration`, as [enumerate_classes()]
#'   returns. [get_candidates()] (also [as.data.frame()]) gives one row per
#'   candidate with its log likelihood, information criteria, entropy,
#'   convergence and replication; [get_best()] and [summary()] the candidate
#'   with the lowest value of each criterion; [plot()] the criteria against
#'   the number of classes; and [get_candidate()] one fitted candidate. The
#'   number of classes is in the `n_profiles` column of the candidates table,
#'   and [get_candidate()] selects it through its `n_profiles` argument. A
#'   candidate that could not be fitted keeps its row, with `NA` values.
#' @section Conditions:
#'   `latents_bad_argument` when `id`, `n_group_classes` or `known_class`
#'   is passed, or when `model` is passed (no indicator is continuous); `latents_bad_categorical`
#'   when `categorical` names a column not in `vars`. A candidate with more
#'   free parameters than the table of response patterns has free cells
#'   warns with class `latents_unidentified`. A `latents_single_start`
#'   message names the candidates whose best log likelihood was reached from
#'   one start only.
#' @seealso [lca()] to fit one model; [enumerate_lpa()] for continuous
#'   indicators.
#' @examples
#' models <- enumerate_lca(student_esm, c("time_with_friends",
#'                                        "on_social_media", "tv_video_games",
#'                                        "sports"),
#'                         n_classes = 1:3, n_starts = 2, seed = 1)
#' summary(models)
#' @export
enumerate_lca <- function(data, vars, n_classes = 1:4, ...,
                          defaults = c("latents", "mplus")) {
  .latents_check_data_frame(data, substitute(data))
  extra <- list(...)
  .multilpa_single_level_call("enumerate_lca", "enumerate_classes", extra)
  preset <- .latents_preset_resolve(
    .latents_match_arg(defaults, c("latents", "mplus"), "defaults"),
    "lca", names(extra))
  # As in multilca(), a `categorical` adds to the set; every indicator stays
  # categorical.
  categorical <- .latents_lca_categorical(vars, extra)
  extra$categorical <- NULL
  .latents_preset_grid(.latents_candidate_data(.multilpa_quiet_single_level(
    do.call(enumerate_classes, c(list(data = data, vars = vars, id = NULL,
                                      n_profiles = n_classes,
                                      categorical = categorical), extra,
                                 preset$arguments))),
    substitute(data)), preset)
}

#' Refuse the two-level arguments in a single-level verb
#' @param verb,two_level The verb's name and the two-level verb to point to.
#' @param extra `list(...)` as the verb received it.
#' @return `NULL`, invisibly.
#' @noRd
.multilpa_single_level_call <- function(verb, two_level, extra) {
  # `lpa()` and `lca()` take `known_class` as their own argument, so it reaches
  # `...` only from the enumeration verbs, which do not fit it.
  known <- intersect(c("known_class", "invariance"), names(extra))
  if (length(known) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`%s()` does not fit known classes (%s). Fit each number of classes",
      "with lpa() or lca() and `known_class`, and compare the fits with",
      "compare_models()."), verb, paste(sprintf("`%s`", known), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  refused <- intersect(c("id", "n_group_classes"), names(extra))
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`%s()` fits a single-level model, which has no %s. For observations",
      "nested in groups use `%s()` with the grouping column as `id`."),
      verb, paste(sprintf("`%s`", refused), collapse = " or "), two_level),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Evaluate a single-level fit without its single-level notice
#'
#' The notice tells a caller of `multilpa(id = NULL)` that the model has one
#' level. A caller of `lpa()` or `lca()` asked for exactly that by name.
#' @param expr The fitting call.
#' @return Its value.
#' @noRd
.multilpa_quiet_single_level <- function(expr) {
  withCallingHandlers(expr, latents_single_level = function(notice) {
    invokeRestart("muffleMessage")
  })
}
