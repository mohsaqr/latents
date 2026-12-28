# Single-level latent profile and latent class analysis.
#
# The package's models are two-level: observations nested in groups, with
# latent classes at both levels. A single-level model is the special case with
# one observation per unit and no group classes. `multilpa(id = NULL)` fits it;
# these two verbs name it, so that the ordinary analysis reads as what it is.

#' Fit a latent profile model
#'
#' @description
#' `lpa()` fits a latent profile model that groups observations by their
#' pattern on continuous indicators. Each profile represents a pattern of
#' indicator means and within-profile variation, estimated as a finite mixture
#' of multivariate normal distributions. For example, an educational researcher
#' might use it to see whether students fall into distinct study-habit profiles
#' across test anxiety, self-efficacy, and cognitive strategies.
#'
#' The fitted model gives profile means, variances, proportions, and posterior
#' membership probabilities for each observation, together with model-fit and
#' classification summaries.
#'
#' @section When to use it:
#' Use `lpa()` when you have a single-level sample of continuous indicators and
#' want to group observations into latent profiles. It differs from latent
#' class analysis because the indicators are continuous rather than
#' categorical. It differs from standard regression because it groups cases
#' into unobserved classes instead of predicting one outcome from predictors.
#'
#' By default, indicators are independent within profiles and variances differ
#' across profiles. Alternative covariance structures allow within-profile
#' associations or equality constraints across profiles. Additional measurement
#' options support mixed continuous and discrete indicators.
#'
#' The model treats observations as independent. For observations nested within
#' groups, use [multilpa()].
#'
#' @section Basic usage:
#' ```
#' fit <- lpa(srl, c("cognitive_strategies", "intrinsic_value",
#'                   "self_efficacy", "self_regulation", "test_anxiety"),
#'            n_profiles = 2, variance_model = "equal",
#'            covariance_model = "full", n_starts = 3, seed = 1)
#' ```
#'
#' The options are described under Arguments, and those of `...` in full under
#' [multilpa()].
#'
#' @section Reading the result:
#' Printing the fitted object shows log likelihood, convergence, profile sizes,
#' and profile means, while `summary()` prints every table. [get_results()]
#' extracts tables by name.
#'
#' Start with these:
#'
#' * `"profiles"`: One row is one profile and one indicator, with its mean,
#'   variance, and standard errors. The means show what each profile looks
#'   like.
#' * `"profile_probabilities"`: The proportion of each profile.
#' * `"entropy"` and `"classification"`: How clearly the observations are
#'   classified.
#'
#' @section Requirements:
#' `data` must be a data frame with one row per observation, and `vars` must
#' name the indicator columns. `n_profiles` must be a positive integer no
#' larger than the number of distinct rows. All non-normal distributions
#' require complete data.
#'
#' @section Technical details:
#' ## Clustered observations
#'
#' `lpa()` treats the rows as independent. For rows nested in clusters, such as
#' students in schools (Mplus `TYPE = COMPLEX`), fit the same model with
#' [multilpa()], `id` set to the cluster, and `n_group_classes = 1`. Its
#' estimates and likelihood match `lpa()`.
#'
#' `parameter_inference(fit, vcov_type = "robust")` then gives standard errors
#' clustered on `id`, and `compare_models(test = "scaled_lrt")` scales the
#' likelihood-ratio test for the clustering.
#'
#' ## Known classes
#'
#' With `known_class`, the model has two class variables: the observed grouping
#' and the latent profiles. Its likelihood is
#' `prod_i P(g_i) sum_k P(k | g_i) f(y_i | k, g_i)`, where `P(g)` are the
#' observed proportions. As in Mplus, the log likelihood includes their
#' multinomial term and the parameter count includes their `G - 1` proportions,
#' so both equal those of Mplus.
#'
#' The invariance levels are nested: `"full"` within `"measurement"`, within
#' `"means"`, within `"none"`. `compare_models(..., test = "lrt")` therefore
#' tests one level against the next, the likelihood-ratio test of measurement
#' invariance.
#'
#' The parameter and classification tables include a `known_class` column, and
#' `"known_classes"` lists the classes and their sizes. [parameter_inference()]
#' gives Wald standard errors, with `known_class` `NA` for shared parameters.
#' Under `"none"`, profiles are numbered separately in each known class.
#'
#' `known_class` accepts the structure arguments, `missing`, `categorical`, and
#' the start and convergence controls. `ordinal` and `count` are accepted only
#' under `"none"`. Except under `"none"`, every known class must contain every
#' category of a categorical indicator. These are not accepted:
#'
#' * Covariates, weights, and `direct_effects`.
#' * `prior`, `noise`, `start`, `fixed`, and `constraints`.
#' * `local_dependence`, centering, and scaling.
#' * `censored`, `positive`, or `proportion` indicators.
#'
#' Other functions take the fit as follows:
#'
#' * `coef()`, `vcov()`, and `confint()` match [parameter_inference()] (see
#'   [known-class-coefficients]).
#' * [diagnostics()] reports classification and local independence per known
#'   class and overall.
#' * [label_profiles()] names profiles except under `"none"`.
#' * [three_step()] and [r3step()] accept the fit except under `"none"`, with
#'   the classification errors pooled over the known classes.
#' * `plot()` draws profile means in every known class.
#' * [enumerate_lpa()], [bootstrap_lrt()], [sensitivity()], and bootstrap
#'   [parameter_inference()] do not accept the fit.
#'
#' ## Program defaults
#'
#' `defaults` sets omitted arguments to another program's defaults, so the
#' fitted model is the one that program fits by default. It is the model that
#' agrees, not every digit the program prints. The preset is the same as
#' writing those arguments in the call.
#'
#' Explicit arguments in the call win. For `variance_model`, so do `model`,
#' `volume`, `shape`, or `orientation`. `print()` names the preset.
#' `get_results(fit, "defaults")` has one row per argument the preset sets,
#' with `preset`, `program`, `argument`, `value`, and `applied`, which is
#' `FALSE` where the call's own argument won.
#'
#' `update()` keeps the preset. The bootstrap, [bootstrap_lrt()], and
#' [sensitivity()] refit the same model, and [enumerate_lpa()] and
#' [enumerate_lca()] take `defaults` for every candidate.
#'
#' `"mplus"` (Mplus 9.1, `TYPE = MIXTURE`) sets two arguments:
#'
#' * `variance_model = "equal"`: Equal variances across profiles, zero
#'   covariances.
#' * `missing = "fiml"`: Every row with an observed indicator is used.
#'
#' In [lca()], only `missing = "fiml"` applies, because Mplus's latent class
#' model is the package's own. Growth mixtures are in [mixture_regression()].
#'
#' Latent GOLD 6.1 has no preset. Its Cluster model, with profile-specific
#' variances and local independence, is the package's own. Its Bayes constants
#' of 1, which make its estimates posterior modes, correspond to
#' `prior = bayes_constants()`.
#'
#' The preset does not change the following:
#'
#' * The standard errors. The MLR errors of Mplus are `vcov_type = "robust"`
#'   without the factor `n / (n - 1)`.
#' * The entropy. It is that of Mplus; the entropy R-squared of Latent GOLD
#'   divides by the entropy of the class sizes.
#' * The reference class of covariate tables. It is the last class here and in
#'   Mplus, while Latent GOLD uses effect coding.
#' * The random starts and convergence criteria. They decide whether the
#'   maximum is found, not which model has it.
#' * Ordinal and count indicators, which are fitted as the package fits them.
#'
#' The presets were compared with default runs of Mplus Demo 9.1.1 and Latent
#' GOLD 6.1. The runs use User's Guide examples 7.9, 7.3, and 8.1, with and
#' without missing values. The log likelihood, parameter count, estimates, and
#' standard errors agree. The one exception is that Latent GOLD's
#' posterior-mode run of example 7.9 has a log likelihood 0.002 lower.
#'
#' ## Constraints on means, variances, and proportions
#'
#' `constraints` can fix or equate means, variances, and class proportions,
#' matching Mplus `@` / equality labels and Latent GOLD `=` restrictions.
#' [lca()] describes it for response probabilities. Each row of the table has
#' these columns:
#'
#' * `parameter`: `"mean"`, `"variance"`, or `"proportion"`. Rows without
#'   `parameter` or with `"probability"` remain response-probability
#'   constraints.
#' * `class` or `profile`: The class.
#' * `indicator`: The indicator, for a mean or a variance. A proportion is
#'   named by `class` alone.
#' * `value`: A fixed value on the data scale.
#' * `equal`: Instead of `value`, a label shared by parameters held equal,
#'   across classes or indicators.
#'
#' Under an equal-variance structure such as `"EEI"`, a variance constraint
#' restricts the shared indicator variance regardless of which class is named.
#'
#' Estimation is exact for the proportions. For the Gaussian part it uses an
#' expectation/conditional-maximisation step (Meng and Rubin, 1993), which
#' updates one block of parameters while holding the other fixed. The step
#' first computes precision-weighted pooled means given the previous variances,
#' then pooled sums of squares given the means. Each step raises the
#' likelihood, with missing values integrated out under `missing = "fiml"` and
#' every start initialized on the constraints.
#'
#' The parameter count is the dimension of the constrained set, and class
#' numbers are kept as described in [lca()]. Fixed parameters have `NA`
#' standard errors in `"profiles"` (listed in `fixed_by_constraints`), and
#' equal parameters share a standard error.
#' `compare_models(constrained, free, test = "lrt")` tests the constraints.
#'
#' The constraints must satisfy these rules:
#'
#' * Mean and variance constraints require the diagonal structure `"VVI"` or
#'   `"EEI"`.
#' * They cannot be combined with centering, scaling, known classes, `prior`,
#'   `noise`, `fixed`, or `direct_effects`.
#' * They allow `profile_covariates`, whereas proportion constraints do not.
#' * A fixed variance cannot be below `min_variance`.
#' * A fixed proportion must lie strictly between 0 and 1, and the constrained
#'   proportions must be able to sum to one.
#' * Each parameter may be named once, and an equality set holds parameters of
#'   one kind.
#'
#' The results match Mplus Demo 9.1.1 (ML and MLR) and Latent GOLD 6.1. The
#' comparison uses three data sets, with missing values and a binary indicator,
#' and includes models with a membership covariate.
#'
#' The exception is the standard errors of a fixed class proportion with the
#' others free, which Mplus can write only through `MODEL CONSTRAINT`. They are
#' up to 3% from the inverse Hessian, which `lpa()` gives. The equal
#' proportions also match `mclust`'s `equalPro`, `MoEClust`, and `Rmixmod`.
#'
#' ## Direct effects
#'
#' A direct effect moves an indicator within the profiles. By default it moves
#' it by the same amount in every profile:
#'
#' * A continuous indicator: the mean.
#' * A categorical indicator: the log odds. [lca()] describes this model.
#' * An ordinal indicator: `b' z` is added to its class location. This gives
#'   `log P(c + 1) / P(c) = a_c + eta_k + b' z` for adjacent-category models
#'   and `P(u <= c) = F(tau_c - eta_k - b' z)` for cumulative models.
#' * A count indicator: the class mean is multiplied by `exp(b' z)`.
#'
#' Class locations and means are reported at covariate zero.
#'
#' The effect on an ordinal indicator is Mplus `u ON z` for a `CATEGORICAL`
#' item, with the class thresholds held parallel, and `MASS::polr()` for one
#' class. The effect on a count indicator is Mplus `COUNT` `u ON z`. For one
#' class it matches `glm()`, `MASS::glm.nb()`, and `pscl::zeroinfl(u ~ z | 1)`.
#'
#' `list("u ~ z" = "varying")` estimates class-specific effects on any
#' indicator type that takes direct effects. This is Mplus `%c#k% u ON z` and
#' Latent GOLD `u <- 1 + Cluster + z | Cluster`. It adds a `profile` column to
#' `"direct_effects"`, `NA` for shared effects.
#'
#' When every continuous indicator shares the same class-varying covariates,
#' the model matches the expert network of a Gaussian mixture of experts
#' (`MoEClust::MoE_clust(expert = ~ z)`; Murphy and Murphy 2020). It is then
#' fitted under any of the 14 covariance structures by per-class weighted least
#' squares (Zellner 1962). Otherwise continuous-indicator effects require
#' `"EEI"` or `"VVI"`, and class-varying ones cannot use factor structures.
#'
#' Ordinal, count, and categorical effects combine with membership covariates
#' but not with `time`, `prior`, `noise`, `fixed`, or `start`. Censored
#' indicators take none.
#'
#' These models were compared with Mplus 9.1.1 (ML and MLR), Latent GOLD 6.1,
#' and MoEClust.
#'
#' ## Non-normal distributions
#'
#' For `distribution = "t"`, `...` accepts `variance_model`,
#' `covariance_model`, `n_starts`, `max_iter`, `tol`, `seed`, and `df`. `df`
#' sets the degrees of freedom:
#'
#' * `"varying"` (default): Estimated per profile.
#' * `"equal"`: One estimate shared by the profiles.
#' * A number: Fixed at that value.
#'
#' Estimated values stay in `[2, 200]`. A profile hitting 200 is assigned its
#' normal limit when the log likelihood does not drop. It then reports `Inf`
#' degrees of freedom with `at_bound = TRUE` in `"degrees_of_freedom"`, while
#' still counting as a parameter.
#'
#' `"skew_normal"` models an indicator as `location + skew * |u| + e`, with `u`
#' standard normal and `e` normal with the profile's scale matrix. It uses the
#' same arguments without `df`.
#'
#' `"skew_t"` models an indicator as `location + (skew * |u| + e) / sqrt(w)`,
#' with `w` a gamma variable of shape and rate `df / 2`. This gives skewed
#' profiles with heavy tails. It accepts the `"t"` arguments including `df`,
#' and the degrees of freedom maximise the log likelihood itself at every
#' iteration.
#'
#' The returned object has these tables:
#'
#' * `"profiles"`: One row per profile and indicator. Under `"t"` it has the
#'   mean, scale, implied variance, and degrees of freedom. Under
#'   `"skew_normal"` it has the implied mean, location, skew, scale, and
#'   implied variance. Under `"skew_t"` it has those of `"skew_normal"` with
#'   the degrees of freedom.
#' * `"covariances"`, `"degrees_of_freedom"`, and `"profile_probabilities"`.
#' * `"fit"`, `"posteriors"`, `"normality"`, and `"starts"`.
#'
#' [enumerate_lpa()] crosses distributions with profile counts.
#'
#' ## Boundary solutions of skewed profiles
#'
#' Skewed profiles can approach singular scale matrices, a profile with a hard
#' edge on one side, which the likelihood approaches without a maximum short of
#' it. Variances, or eigenvalues of a full scale matrix, are therefore kept at
#' or above `min_variance`. It is given in `...`, and its default is `1e-5`
#' times the smallest indicator variance.
#'
#' A start that reaches the bound ends there, and its log likelihood depends on
#' `min_variance`. Boundary starts are flagged with `boundary = TRUE` in
#' `"fit"` and `"starts"`, and `boundary = "exclude"` picks the best
#' non-boundary start when available.
#'
#' Two or more skewed profiles add one extra start beyond `n_starts` (when
#' `n_starts >= 2`) from inner and outer shells of the largest group. It starts
#' two profiles that share their origin and differ in spread, which a skewed
#' group with heavy tails is fitted by.
#'
#' ## Bayesian estimation
#'
#' For `estimator = "bayes"`, the priors are independent:
#'
#' * Dirichlet(`class_prior`) on the profile sizes (default `1`).
#' * Normal on each mean, set by `mean_prior = c(mean, variance)`. The default
#'   is the indicator mean and 100 times its variance.
#' * Inverse gamma on each variance, set by `variance_prior = c(shape, scale)`.
#'   The default is shape `1` with the indicator variance as scale, which
#'   raises a tight profile's variance by about 10% at 120 units. A smaller
#'   scale gives estimates nearer to maximum likelihood.
#'
#' Gibbs sampling draws each block of parameters in turn from its distribution
#' given the others. In `...` it accepts only these arguments:
#'
#' * `n_chains`, `n_iter`, `burn_in`, and `thin`.
#' * `class_prior`, `mean_prior`, and `variance_prior`.
#' * `seed` and `pivot`.
#'
#' The result has the tables described for `estimator` in [lca()], and its
#' parameters are `class_size`, `mean`, and `variance`.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the indicator columns. Numeric columns are continuous
#'   indicators; categorical ones are named in `categorical`.
#' @param n_profiles Number of profiles; a positive integer, no larger than the
#'   number of distinct rows.
#' @param ... Further arguments, passed to [multilpa()], which documents all of
#'   them. The `id` and `n_group_classes` arguments are not accepted because they
#'   belong to the two-level model. The most common arguments are:
#'   * `variance_model`: `"varying"` (default) gives each profile its own
#'     variances; `"equal"` gives all profiles the same variances.
#'   * `covariance_model`: `"diagonal"` (default) treats the indicators as
#'     uncorrelated within a profile; `"full"` estimates their within-profile
#'     covariances.
#'   * `model`: Covariance structure as one of mclust's fourteen codes (`"EII"`,
#'     `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`, `"VEE"`, `"EVE"`,
#'     `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`), used instead of
#'     `variance_model` and `covariance_model`. The default structure is `"VVI"`.
#'   * `missing`: `"error"` (default) stops when an indicator has a missing
#'     value; `"fiml"` keeps every row and uses the values it has.
#'   * `categorical`: Indicators in `vars` with categories.
#'   * `ordinal`: Ordered indicators. `ordinal_model` and `link` choose an
#'     adjacent-category model, or a cumulative logit or probit model.
#'   * `count`: Counts. `count_model` chooses a Poisson, negative binomial, or
#'     zero-inflated model.
#'   * `censored`: Censored indicators. `censoring` is `"below"`, `"above"`, or
#'     `"both"`.
#'   * `positive`: Indicators that are greater than zero and skewed.
#'     `positive_model` chooses gamma, lognormal, Weibull, or zero-truncated
#'     normal.
#'   * `proportion`: Proportions strictly between 0 and 1, modelled as beta.
#'   * `n_starts` (default 10) and `seed`: Number of starts and the seed that
#'     makes them reproducible.
#'   * `boundary`: `"allow"` (default) or `"exclude"`, controlling whether a
#'     solution with a variance at its lower bound may be reported.
#'   * `prior`, `noise`, and `profile_covariates`: A prior on the Gaussian
#'     parameters, a noise component for outliers, and covariates that predict
#'     profile membership.
#'   * `direct_effects`: Covariates that act on an indicator within the profiles,
#'     written `"indicator ~ covariate"`. The effect is the same in every
#'     profile, or one per profile with
#'     `list("indicator ~ covariate" = "varying")`. See Direct effects.
#' @param known_class `NULL` (default), or the name of a column of `data`
#'   holding an observed grouping, such as gender, country, or cohort. Its values
#'   are the known classes (Mplus's `KNOWNCLASS`). The column has no missing
#'   values and at least two different values. See Known classes.
#' @param invariance With `known_class`, what is equal across the known
#'   classes.
#'   * `"measurement"` (default): Profile means and variances are equal, so only
#'     sizes differ.
#'   * `"full"`: Profile sizes are equal too.
#'   * `"means"`: Only profile means are equal, while variances (covariances) and
#'     sizes differ. It takes diagonal structures only.
#'   * `"none"`: A separate mixture is fitted in every known class.
#' @param defaults Which program's defaults fill in arguments left out of the
#'   call. `"latents"` (default) uses the package's own defaults, and `"mplus"`
#'   uses those of Mplus 9.1. An argument given in the call always wins. See
#'   Program defaults.
#' @param distribution Distribution of the indicators within a profile. The
#'   non-normal ones do not currently accept `known_class` or `defaults`, and
#'   `invariance` and `estimator` have no effect with them. See Non-normal
#'   distributions.
#'   * `"normal"` (default): A normal mixture.
#'   * `"t"`: A multivariate t distribution with estimated degrees of freedom
#'     (Peel and McLachlan 2000). It keeps heavy tails from being fitted as extra
#'     profiles.
#'   * `"skew_normal"`: Multivariate skew-normal profiles (Azzalini and Dalla
#'     Valle 1996; Cabral, Lachos and Prates 2012).
#'   * `"skew_t"`: Multivariate skew-t profiles (Azzalini and Capitanio 2003;
#'     Cabral, Lachos and Prates 2012), as with Mplus `DISTRIBUTION = SKEWT`.
#' @param estimator How the model is estimated.
#'   * `"ml"` (default): Maximum likelihood.
#'   * `"bayes"`: The posterior distribution, by Gibbs sampling with data
#'     augmentation of profile membership, for numeric indicators under `"VVI"`.
#'     It does not accept `known_class`, `invariance`, or `defaults`. See
#'     Bayesian estimation.
#' @return
#' A fitted latent profile model. `get_results(fit, "all")` returns its tables
#' together, and the `call` element of the fit stores the original `lpa()`
#' call. The tables of non-normal and Bayesian fits are described above. For
#' the default model they include:
#'
#' * `"profiles"` (also `as.data.frame(fit)`): One row per profile and
#'   indicator with mean, variance, and standard errors.
#' * `"profile_probabilities"`: Proportion of each profile.
#' * `"assignments"`: Input data with each row's most likely profile and
#'   posterior probabilities.
#' * `"classification"` and `"entropy"`: Classification clarity summaries.
#' * `"information_criteria"`: Log likelihood, AIC, BIC, and related criteria.
#' * `"starts"`: Log likelihood and convergence for every start.
#' @references
#' Azzalini, A., & Capitanio, A. (2003). Distributions generated by
#' perturbation of symmetry with emphasis on a multivariate skew
#' t-distribution. _Journal of the Royal Statistical Society: Series B_, 65(2),
#' 367-389. \doi{10.1111/1467-9868.00391}
#'
#' Azzalini, A., & Dalla Valle, A. (1996). The multivariate skew-normal
#' distribution. _Biometrika_, 83(4), 715-726. \doi{10.1093/biomet/83.4.715}
#'
#' Cabral, C. R. B., Lachos, V. H., & Prates, M. O. (2012). Multivariate
#' mixture modeling using skew-normal independent distributions. _Computational
#' Statistics & Data Analysis_, 56(1), 126-142.
#' \doi{10.1016/j.csda.2011.06.026}
#'
#' Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
#' ECM algorithm: A general framework. _Biometrika_, 80(2), 267-278.
#' \doi{10.1093/biomet/80.2.267}
#'
#' Murphy, K., & Murphy, T. B. (2020). Gaussian parsimonious clustering models
#' with covariates and a noise component. _Advances in Data Analysis and
#' Classification_, 14(2), 293-325. \doi{10.1007/s11634-019-00373-8}
#'
#' Zellner, A. (1962). An efficient method of estimating seemingly unrelated
#' regressions and tests for aggregation bias. _Journal of the American
#' Statistical Association_, 57(298), 348-368.
#' \doi{10.1080/01621459.1962.10480664}
#'
#' Peel, D., & McLachlan, G. J. (2000). Robust mixture modelling using the t
#' distribution. _Statistics and Computing_, 10(4), 339-348.
#' \doi{10.1023/a:1008981510081}
#' @seealso
#' [lca()] for categorical indicators; [multilpa()] for the two-level model;
#' [enumerate_lpa()] to compare numbers of profiles.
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

#' Fit a latent class model that groups observations by their pattern of categorical responses
#'
#' @description
#' `lca()` fits a latent class model that groups observations by their response
#' patterns on categorical indicators. Each latent class has its own
#' probabilities for each response category. The model estimates class
#' proportions, class-specific response probabilities, and posterior membership
#' probabilities for each observation. For example, a researcher might prompt
#' students several times a day to report what they are doing, and group these moments by
#' which of four activities they report.
#'
#' Indicators are treated as independent within a class unless you specify
#' associations between selected items. Posterior probabilities show
#' classification uncertainty, and an assigned class summarizes them.
#'
#' @section When to use it:
#' Use `lca()` for independent observations when you want to discover
#' unobserved subgroups from discrete response patterns. A regression model
#' predicts one outcome from predictors, whereas `lca()` groups respondents
#' across several indicators at once.
#'
#' For observations nested within groups, use [multilca()]. You can also model
#' ordinal and count indicators using the structured measurement options
#' documented in [multilpa()].
#'
#' @section Basic usage:
#' ```
#' fit <- lca(student_esm, c("time_with_friends", "on_social_media",
#'                            "tv_video_games", "sports"),
#'            n_classes = 2, n_starts = 3, seed = 1)
#' ```
#'
#' The options are described under Arguments, and those of `...` in full under
#' [multilpa()].
#'
#' @section Reading the result:
#' [get_results()] extracts the tables by name. Start with these:
#'
#' * `"responses"`: One row is one class, indicator, and category, with its
#'   response probability and standard error. The probabilities show what each
#'   class looks like.
#' * `"profile_probabilities"`: The proportion of each class.
#' * `"entropy"` and `"classification"`: How clearly the classes are separated.
#' * `"residuals"`: Pairs of indicators the classes do not explain.
#'
#' The classes are numbered 1, 2, and so on in the `profile` column of the
#' tables.
#'
#' @section Requirements:
#' `data` must be a data frame with one row per observation, and `vars` must
#' name columns in `data`. `n_classes` must be a positive integer unless
#' `factor_levels` replaces it. The combinations that are not accepted are
#' named with each argument.
#'
#' @section Technical details:
#' ## Clustered observations
#'
#' `lca()` treats rows as independent. For clustered data such as students in
#' schools (Mplus `TYPE = COMPLEX`), fit the model with [multilca()], setting
#' `id` to the cluster and `n_group_classes = 1`. Its estimates and likelihood
#' are those of `lca()`.
#'
#' `parameter_inference(fit, vcov_type = "robust")` then gives standard errors
#' clustered on `id`, and `compare_models(test = "scaled_lrt")` scales the
#' likelihood-ratio test for the clustering.
#'
#' ## Fixed and equal response probabilities
#'
#' `constraints` holds one row per restricted probability. Mplus does the same
#' with `@` and equality labels on thresholds (User's Guide example 7.13), and
#' Latent GOLD with `=` restrictions. Its columns are:
#'
#' * `class` (or `profile`): The number of the class.
#' * `indicator`: The indicator.
#' * `category`: The category, labelled as in the `"responses"` table.
#' * `value`: The number the probability is fixed at, between `min_probability`
#'   and one minus it. A practical zero is `plogis(-15)`, the threshold of 15
#'   in Mplus.
#' * `equal`: A label shared by probabilities held equal, across items,
#'   classes, or categories. `P(u = 0 | 2) = P(u = 1 | 1)` is `p2 = -p1` in
#'   example 7.13.
#' * `parameter`: An optional column (default `"probability"`) that also fixes
#'   and equates means, variances, and class proportions, as described in
#'   [lpa()].
#'
#' Each row has either a `value` or an `equal` label. The probabilities of each
#' class still sum to one, so the other category of a binary item follows a
#' fixed one. Each probability may be named once, an equality set needs at
#' least two members, and the restrictions must be possible together. Functions
#' of parameters (the general `MODEL CONSTRAINT` of Mplus, ratios,
#' inequalities) are not offered.
#'
#' The class a row names is the class of that number in every table. Every
#' start begins on the constraints, and fitting never renumbers classes.
#' [align_labels()], the bootstrap, and seed sensitivity swap only classes the
#' constraints treat alike.
#'
#' The restrictions are linear in the probabilities, so the M-step, the update
#' of the parameters in each iteration, is an exact maximum. It has a closed
#' form for a fixed probability. It also has one for a probability equal across
#' items or classes, which is the pooled proportion. Otherwise it uses Newton's
#' method on the convex dual.
#'
#' The parameter count is the dimension of the restricted set. Standard errors
#' use the observed or robust information in that set. A fixed or determined
#' probability has none: it is `NA` in `"responses"` and named in the
#' `fixed_by_constraints` attribute of [parameter_inference()]. Equal
#' probabilities share one.
#'
#' `compare_models(constrained, free, test = "lrt")` tests the constraints; the
#' constraints of the second fit must hold in the first.
#'
#' Constraints can be combined with:
#'
#' * `missing`, weights, and the start controls.
#' * continuous indicators beside the categorical ones.
#' * `profile_covariates` (`c ON x` in Mplus).
#'
#' They cannot be combined with:
#'
#' * `group_covariates`, `direct_effects`, or `local_dependence`.
#' * `fixed`, `prior`, or `noise`.
#' * ordinal, count, or censored indicators.
#'
#' The results were compared with Mplus example 7.13 (log likelihood -2208.165,
#' 5 parameters), and with Latent GOLD 6.1 and the Mplus Demo on a nominal
#' item.
#'
#' ## Direct effects on categorical indicators
#'
#' A direct effect `"u ~ z"` lets a covariate shift an indicator within classes
#' by the same amount in every class. What the covariate explains is then not
#' read as a difference between the classes. This is called differential item
#' functioning (Bandeen-Roche et al. 1997).
#'
#' For an item with categories 1 to C,
#' `log P(u = c | k, z) / P(u = 1 | k, z) = a_kc + b_c' z`. The first category
#' is the reference, with one effect per covariate and non-reference category.
#' Covariates are numeric and observed in every row.
#'
#' The effect on a binary item is the slope of `glm(u ~ z, family = binomial)`
#' and of `u ON z` in Mplus for a `CATEGORICAL` item. The Mplus threshold is
#' `tau_k = -a_k2`, the `threshold` column of `"responses"`. For a `NOMINAL`
#' item, which Mplus measures against its last category, `u#c ON z` is
#' `b_c - b_C`.
#'
#' `"responses"` reports the probabilities at `z = 0`, while posteriors,
#' assignments, residuals, and `predict()` use each row's own covariate values.
#' `"direct_effects"` has one row per effect. Its `category` column names the
#' category whose log odds against the first the effect moves.
#'
#' The effects combine with:
#'
#' * `profile_covariates` (Mplus example 7.12) and two-level fits.
#' * `missing = "fiml"`, where an unobserved item contributes nothing.
#' * sampling weights, `local_dependence` between other items, and continuous
#'   indicators.
#'
#' They do not combine with `time`, `prior`, `noise`, `fixed`, or `start`.
#'
#' The M-step of each item is a weighted multinomial logistic regression with
#' class intercepts and common slopes. It is solved by Newton steps that never
#' lower the expected log likelihood.
#'
#' An effect beyond 20 logits per standard deviation of its covariate, or a
#' class logit beyond 15 at the covariates' means, is at the edge of the
#' parameter space. The fit then warns, and Wald inference is not available.
#'
#' Centre a covariate whose zero lies so far from its values that the
#' probabilities at zero underflow (a logit beyond 700), because every start
#' then fails.
#'
#' ## Local dependence in chosen classes
#'
#' A named list in `local_dependence` gives a pair of items a free joint
#' distribution in the classes it names and keeps them independent in the
#' others. `list("u2:u3" = 1)` is `u2 WITH u3` under `%c#1%` in Mplus. That is
#' User's Guide example 7.16, whose `PARAMETERIZATION = RESCOVARIANCES` is the
#' same model. In Latent GOLD it is the association restricted to chosen
#' clusters.
#'
#' Each value lists the classes in which the pair is dependent. Every class
#' (`1:2` of two) is `"u2:u3"` exactly, and an empty `integer()` is the model
#' without the dependence. One list can name several pairs.
#'
#' The restriction is part of the model, so the class in which the pair is free
#' is class 1 of every start and of the reported fit (`profile_1` in the
#' tables). Which respondents it describes is whatever the maximum finds. A
#' different choice of class is a different model, compared on its log
#' likelihood. [align_labels()] renumbers the restriction with the classes.
#'
#' In the other classes, the pair's probabilities in `"responses"` are the
#' products of the two items' probabilities, and the `ratio` column of
#' `get_results(fit, "local_dependence")` is 1. Each such class has
#' `(C1 - 1)(C2 - 1)` parameters fewer, where `C1` and `C2` are the numbers of
#' categories.
#'
#' Wald inference uses the items' logits against their last categories
#' (`response_logit`) and the log odds ratios (`response_association`). The log
#' odds ratios are held at zero where the items are independent. The `WITH`
#' estimate of Mplus is that log odds ratio.
#'
#' The bootstrap of [parameter_inference()], [bootstrap_lrt()], and seed
#' sensitivity do not accept such a fit. Only categorical pairs can be named,
#' and the list cannot be combined with membership covariates or `fixed`.
#'
#' ## Lasso screen for item bias
#'
#' With `penalty = "lasso"`, every covariate by indicator direct effect is free
#' under an L1 penalty `lambda`, which shrinks small effects to zero. The
#' penalty is on the effects of the standardised covariates, per observation.
#' `NULL`, the default of `lambda`, takes a grid of 20 values, and the BIC,
#' counting the non-zero effects, chooses one.
#'
#' The result is not a fit but a screen. `as.data.frame()` has one row per
#' `lambda`, `indicator`, and `covariate`, with these columns:
#'
#' * `estimate`: The effect.
#' * `selected`: Whether it is not zero at the chosen `lambda`.
#' * `chosen`: Whether the row's `lambda` is the chosen one.
#'
#' `as.data.frame(x, what = "path")` has the log likelihood and BIC per
#' `lambda`.
#'
#' ## Two class variables
#'
#' `class_variables` estimates two latent class variables, each measured by its
#' own indicators. Besides the model arguments, such a fit takes `n_starts`
#' (default `10`), `seed`, `max_iter`, and `tol`. Standard errors are not
#' computed yet. `as.data.frame(fit, what = )` returns its tables:
#'
#' * `"items"`: Item probabilities per class variable.
#' * `"joint"` and `"marginal"`: The joint and the marginal class
#'   probabilities.
#' * `"conditional"`: The probabilities of the second class variable given the
#'   first.
#' * `"regression"`: The same table as logits of the second class variable on
#'   the first, with the last classes as reference.
#' * `"posterior"`, `"classification"`, and `"fit"`: Posterior probabilities,
#'   assigned classes, and the fit.
#'
#' ## Discrete factors
#'
#' `factor_levels` fits a latent class factor model (Magidson and Vermunt 2001;
#' DFactor in Latent GOLD). The levels of a factor have the equally spaced
#' scores 0 to 1, and the classes are the combinations of the levels. The logit
#' of each response category against the first is an intercept plus one loading
#' per factor times its score. The response probabilities are therefore
#' restricted instead of free in every class.
#'
#' The controls are `n_starts`, `max_iter`, `tol`, `seed`, and `missing`.
#' `as.data.frame(fit, what = )` returns these tables:
#'
#' * `"parameters"`: Intercepts and loadings with standard errors.
#' * `"levels"`: Level probabilities.
#' * `"classes"`.
#' * `"probabilities"`: The implied response probabilities of every class.
#' * `"posteriors"`.
#'
#' ## Response styles
#'
#' `response_style` adds two style classes to the `n_classes` content classes,
#' which move every item up or down its categories as with `ordinal`. The style
#' classes differ in how much they use certain categories of every item, by one
#' logit shared by all items (Moors 2003; Morren, Gelissen and Vermunt 2011):
#'
#' * `"extreme"`: The two end categories.
#' * `"midpoint"`: The middle category.
#'
#' Content and style classes are independent. Only `ordinal` and `n_starts` are
#' taken from the other arguments. Standard errors are not computed. The tables
#' are:
#'
#' * `as.data.frame(fit)`: One row per parameter, with `parameter`,
#'   `indicator`, `class`, `style`, `category`, and `estimate`.
#' * `what = "posteriors"`: One row per unit, content class, and style class.
#' * `what = "fit"`: The log likelihood and criteria.
#'
#' ## Estimation and convergence
#'
#' Maximum likelihood (`estimator = "ml"`) uses multiple starts (`n_starts`)
#' and enforces `min_probability` as a lower bound.
#'
#' Bayesian estimation (`estimator = "bayes"`) uses Gibbs sampling with data
#' augmentation of class membership: it draws the classes and the parameters in
#' turn, each given the other. The Dirichlet priors are `class_prior` on the
#' class sizes and `item_prior` on each class's response probabilities of an
#' indicator. Both default to `1`, uniform. Besides the priors, the sampler
#' accepts only these arguments:
#'
#' * `n_chains`: The number of chains (default `4`).
#' * `n_iter`: Sweeps per chain (default `2000`).
#' * `burn_in`: The sweeps dropped at the start (default half of `n_iter`).
#' * `thin`: Which sweeps are kept (default `1`, every one).
#' * `seed`.
#' * `pivot`: The solution every draw is relabelled to, with the matching of
#'   [align_labels()]. `"ml"` (default) is the maximum likelihood solution, and
#'   `"map"` the draw of highest posterior density.
#'
#' Missing indicator values are omitted from the likelihood. A largest R-hat
#' above 1.1 means that the chains have not converged, and the fit warns.
#'
#' The result of the sampler has these tables, from `as.data.frame()` or
#' [get_results()]:
#'
#' * The default table has one row per parameter, with `parameter`, `class`,
#'   `indicator`, and `category`. It gives the posterior `mean`, `median`, and
#'   `sd`, and the 95% credible interval `lower` and `upper`. It also gives the
#'   split `rhat` (Gelman and Rubin 1992) and the effective sample size `ess`.
#' * `what = "posteriors"` has one row per unit with its posterior class
#'   probabilities.
#' * `what = "chains"` has one row per chain with the share of draws
#'   relabelled.
#' * `what = "draws"` has one row per kept draw.
#'
#' @param data A data frame with one row per observation.
#' @param vars Names of the discrete indicator columns in `data`. Numeric,
#'   integer, logical, character, and factor columns are accepted, and every
#'   distinct value becomes one category. Columns named in `ordinal` or `count`
#'   through `...` follow those indicator models, while remaining columns are
#'   categorical.
#' @param n_classes The number of latent classes as a positive integer. Leave
#'   it out when fitting a discrete factor model with `factor_levels`. With
#'   `class_variables` it gives a number of classes for each variable, such as
#'   `c(a = 2, b = 3)`.
#' @param ... Additional arguments passed through [multilca()] to [multilpa()],
#'   which documents all of them. Common options include:
#'   * `missing`: Controls missing indicator values. `"error"` (the default)
#'     stops on missing values, and `"fiml"` keeps every row and uses available
#'     responses.
#'   * `ordinal`, `count`, `censored`: Model named columns in `vars` as ordered
#'     categories, counts, or censored-normal outcomes instead of unordered
#'     categories. Use `ordinal_model`, `link`, `count_model`, and `censoring` as
#'     in [multilpa()].
#'   * `local_dependence`: Specifies pairs of indicators kept associated within
#'     classes, such as `"item1:item2"`, or a named list such as
#'     `list("item1:item2" = 1)` for selected classes. See Local dependence in
#'     chosen classes.
#'   * `n_starts` and `seed`: Set the number of random starts (default `10`) and
#'     the seed for reproducibility.
#'   * `min_probability`: Sets the lower bound on response probabilities (default
#'     `1e-10`).
#'   * `profile_covariates`: Covariates that predict class membership.
#'   * `direct_effects`: Covariates acting on an indicator within classes,
#'     written as `"indicator ~ covariate"`. See Direct effects on categorical
#'     indicators. On an `ordinal` or `count` indicator the covariate moves its
#'     location or log mean. `list("u ~ z" = "varying")` requests one effect per
#'     class. [lpa()] describes both.
#'   * `penalty = "lasso"`: With `profile_covariates` and binary indicators, runs
#'     a regularized screen for item bias. See Lasso screen for item bias.
#'   * Excluded arguments: `id`, `n_group_classes`, and `n_profiles` are not
#'     accepted in `lca()`. The first two belong to the two-level model, and the
#'     number of classes is `n_classes`.
#' @param known_class Optional column name in `data` giving observed group
#'   membership without missing values (Mplus's `KNOWNCLASS`). See Known classes
#'   in [lpa()], which applies here with response probabilities in place of means
#'   and variances. It cannot be combined with `constraints` or `factor_levels`.
#' @param invariance With `known_class`, what is equal across the known groups.
#'   * `"measurement"` (default): The response probabilities.
#'   * `"full"`: The response probabilities and the class sizes.
#'   * `"none"`: Nothing; a separate model is fitted per group.
#' @param constraints Optional data frame fixing response probabilities or
#'   equating them across classes, indicators, or categories. A `parameter`
#'   column also fixes and equates means, variances, and class proportions. See
#'   Fixed and equal response probabilities. It cannot be combined with
#'   `known_class`, `class_variables`, or `factor_levels`.
#' @param defaults The preset for omitted arguments, `"latents"` (default) or
#'   `"mplus"`. The second sets `missing = "fiml"`, as Mplus 9.1 does. Explicit
#'   arguments in the call override the preset. See Program defaults in [lpa()];
#'   `get_results(fit, "defaults")` lists what the preset set.
#' @param class_variables Optional named list assigning indicators to two
#'   latent class variables, such as
#'   `list(a = c("u1", "u2", "u3"), b = c("u4", "u5", "u6"))`. `vars` can then be
#'   left out. It cannot be combined with `known_class` or `constraints`. See Two
#'   class variables.
#' @param association The joint distribution of the two class variables. It is
#'   accepted only with `class_variables`.
#'   * `"saturated"` (default): A full table of joint class probabilities, which
#'     is also the regression of the second class variable on the first.
#'   * `"independent"`: The product of the two marginal distributions.
#' @param factor_levels Optional vector giving the number of ordered levels per
#'   discrete factor for a latent class factor model. `3` is one factor with
#'   three levels, and `c(2, 2)` is two independent dichotomous factors. It
#'   cannot be combined with `constraints` or `known_class`. See Discrete
#'   factors.
#' @param response_style Optional `"extreme"` or `"midpoint"` to add a
#'   response-style class to a model whose indicators are all ordinal. See
#'   Response styles.
#' @param estimator `"ml"` (default) for maximum likelihood or `"bayes"` for
#'   Gibbs sampling with data augmentation. See Estimation and convergence.
#' @return
#' Returns a fitted model object whose `call` records the original `lca()`
#' call. The results of `class_variables`, `factor_levels`, `response_style`,
#' the lasso screen, and `estimator = "bayes"` have tables of their own,
#' described above.
#'
#' For the other fits, use [get_results()] to extract tables such as:
#'
#' * `"responses"` (also `as.data.frame(fit)`): Response probabilities and
#'   standard errors by class, indicator, and category.
#' * `"constraints"`: With `constraints` only, one row per constrained
#'   parameter. Columns: `profile`, `parameter`, `indicator`, `category`,
#'   `constraint` (`"fixed"` or `"equal"`), `set`, `value`, and `estimate`.
#' * `"profile_probabilities"`: Class proportions.
#' * `"assignments"`: Data with most likely class and posterior probabilities.
#' * `"classification"` and `"entropy"`: Classification separation summaries.
#' * `"residuals"`: Bivariate residuals, which show pairs of indicators the
#'   classes do not explain.
#' * `"information_criteria"` and `"starts"`: Fit criteria and start summaries.
#' @references
#' Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J.
#' (1997). Latent variable regression for multiple discrete outcomes. *Journal
#' of the American Statistical Association*, 92, 1375-1386.
#'
#' Gelman, A., & Rubin, D. B. (1992). Inference from iterative simulation using
#' multiple sequences. *Statistical Science*, 7(4), 457-472.
#' \doi{10.1214/ss/1177011136}
#'
#' Magidson, J., & Vermunt, J. K. (2001). Latent class factor and cluster
#' models, bi-plots, and related graphical displays. *Sociological
#' Methodology*, 31(1), 223-264. \doi{10.1111/0081-1750.00096}
#'
#' Moors, G. (2003). Diagnosing response style behavior by means of a
#' latent-class factor approach. *Quality and Quantity*, 37(3), 277-302.
#' \doi{10.1023/a:1024472110002}
#'
#' Morren, M., Gelissen, J. P. T. M., & Vermunt, J. K. (2011). Dealing with
#' extreme response style in cross-cultural research: A restricted latent class
#' factor analysis approach. *Sociological Methodology*, 41(1), 13-47.
#' \doi{10.1111/j.1467-9531.2011.01238.x}
#' @seealso
#' [lpa()] for continuous indicators, [multilca()] for the two-level model, and
#' [enumerate_lca()] to compare numbers of classes.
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

#' Fit latent profile models with different numbers of profiles and covariance structures, and compare them
#'
#' @description
#' `enumerate_lpa()` fits latent profile models across several numbers of
#' profiles and covariance structures, then compares the candidates. It helps
#' researchers select a profile count and covariance specification by gathering
#' fit, classification, and stability evidence in one place. Each fitted
#' candidate remains available for later inspection.
#'
#' @details
#' Use `enumerate_lpa()` for single-level data when you want to compare
#' candidate profile counts and covariance structures before choosing one
#' model. For observations nested within groups, use [enumerate_classes()] with
#' the grouping column supplied as `id`, which also varies the number of group
#' classes.
#'
#' When `distribution` includes any value other than `"normal"`, the function
#' fits a grid over distributions. Skewed or heavy-tailed indicators can appear
#' as multiple normal profiles (Bauer and Curran, 2003), so comparing
#' distributions checks whether the preferred profile count holds.
#'
#' * Candidate structures in a distributional grid: `"EEI"`, `"VVI"`, `"EEE"`,
#'   and `"VVV"` (`"basic"` covers all four, and `NULL` uses `"VVI"`).
#' * Data and arguments in a distributional grid: Requires complete data and
#'   accepts `n_starts`, `max_iter`, `tol`, `seed`, `df`, `min_variance`,
#'   `boundary`, `variance_model`, and `covariance_model` in `...`.
#'   `min_variance` reaches only the candidates with a non-normal distribution,
#'   and `df` only the t and skew-t candidates.
#' * Boundary indicator: A candidate ending on a parameter bound records `TRUE`
#'   in the `boundary` column of the candidate table.
#'
#' @param data A data frame containing one row per observation. There is no
#'   default. Changing it switches the dataset analysed by every candidate model.
#' @param vars Names of the indicator columns in `data`. There is no default.
#'   Changing it selects which observed variables define the profiles.
#' @param n_profiles Numbers of profiles to compare, given as positive
#'   integers. The default is `1:4`. Changing it expands or narrows the grid of
#'   candidate profile counts.
#' @param model Covariance structures to cross with every value in
#'   `n_profiles`, forming one candidate per pair. The default is `"basic"`,
#'   which fits `"EEI"` (shared variances, uncorrelated indicators), `"VVI"`
#'   (profile-specific variances, uncorrelated indicators), `"EEE"` (shared
#'   covariance matrix), and `"VVV"` (profile-specific covariance matrices).
#'   Other options are:
#'   * `"all"`: Fits all fourteen covariance structures of mclust.
#'   * One or more structure codes from `"EII"`, `"VII"`, `"EEI"`, `"VEI"`,
#'     `"EVI"`, `"VVI"`, `"EEE"`, `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`,
#'     `"EVV"`, and `"VVV"`: Fits only those specified structures.
#'   * `NULL`: Does not cross structures and uses the default `"VVI"` structure
#'     for every candidate. You can also pass `variance_model`,
#'     `covariance_model`, `volume`, `shape`, or `orientation` in `...` to set
#'     one structure for all candidates, in which case `model` must be omitted.
#' @param ... Additional arguments forwarded to every candidate fit, such as
#'   `missing` (`"error"` or `"fiml"`), `n_starts`, `seed`, `boundary` (`"allow"`
#'   or `"exclude"`), and `categorical`. The arguments `id`, `n_group_classes`,
#'   and `known_class` are not accepted. `cv`, a number of folds, adds
#'   cross-validated log likelihoods for each candidate, as in
#'   [enumerate_classes()].
#' @param defaults Preset rule for normal-distribution runs, choosing
#'   `"latents"` (default) or `"mplus"`. Under `"mplus"`, candidates use equal
#'   variances unless `model` or a structure argument in `...` is supplied, and
#'   each candidate records the preset. It cannot be supplied when `distribution`
#'   is not `"normal"`.
#' @param distribution Within-profile indicator distributions to cross with
#'   `n_profiles` and `model`, chosen from `"normal"` (default), `"t"`,
#'   `"skew_normal"`, and `"skew_t"`. Using `"normal"` alone keeps the standard
#'   grid above, whereas including any other distribution builds a distributional
#'   comparison grid.
#' @return
#' For `"normal"` runs, returns an enumeration object whose candidate table is
#' available through [get_candidates()] or `as.data.frame()`. Each row lists
#' log likelihood, information criteria, entropy, convergence, and replication,
#' with `NA` values for candidates that could not be fitted. [get_best()] and
#' `summary()` return the lowest-scoring candidate per criterion, `plot()`
#' plots criteria against `n_profiles`, and [get_candidate()] extracts one
#' fitted candidate.
#'
#' For grids over distributions, returns an enumeration object in which every
#' candidate is the fit [lpa()] returns for its number of profiles, structure,
#' and distribution. Candidate tables from [get_candidates()] or
#' `as.data.frame()` include these columns:
#'
#' * `candidate`: Candidate label, such as `"profiles2_VVI_skew_t"`.
#' * `n_profiles`: Number of profiles in the candidate.
#' * `distribution`: Within-profile distribution name.
#' * `model`: Covariance structure code.
#' * `log_likelihood`: Fitted log likelihood.
#' * `n_parameters`: Number of estimated parameters.
#' * `aic`, `bic`, `sabic`: Information criteria computed from row count in one
#'   way across distributions.
#' * `entropy`: Classification entropy.
#' * `smallest_profile`: Smallest profile mixing proportion.
#' * `min_df`: Smallest degrees of freedom for a `t` or `skew_t` candidate.
#' * `converged`: Convergence indicator.
#' * `boundary`: Whether the candidate ended on a parameter bound.
#' * `n_best_replicated`: Number of starts reaching the best log likelihood.
#' * `error`: Error message if fitting failed.
#'
#' [get_best()] and `summary()` return one row per criterion and scope with
#' columns `criterion`, `among` (`"all"` or a single distribution),
#' `candidate`, `n_profiles`, `distribution`, `model`, `value`, and
#' `unfinished_below`. Selection runs over converged candidates, while
#' `unfinished_below` names the lowest unconverged candidate that is below the
#' chosen value (or `NA` if none), signalling that `max_iter` should be raised.
#' `plot()` draws `bic` against `n_profiles` with one line per distribution and
#' one panel per structure, and [get_candidate()] returns one fit by name.
#' @references
#' Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of growth
#' mixture models: Implications for overextraction of latent trajectory
#' classes. _Psychological Methods, 8_(3), 338-363.
#' @seealso
#' [lpa()] to fit one model; [enumerate_lca()] for categorical indicators;
#' [bootstrap_lrt()] to test one number of profiles against another.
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
