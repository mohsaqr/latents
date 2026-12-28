# latents 1.8.29

New

* `multilpa()` and `multilca()` have two new arguments after `estimator`,
  `cluster` and `n_cluster_classes`: a third level above the `id` groups, as
  in moments within days within students or students within classrooms
  within schools. Each cluster belongs to one cluster class, which sets how
  likely each group class is for its groups (the multilevel latent class
  model of Vermunt, 2003, 2008, with one more level; in Latent GOLD a group
  class, a case class and a dynamic class). Indicators are continuous,
  categorical or both, with `variance_model` and `missing = "fiml"`;
  `n_cluster_classes = 1` is the two-level model. The fit has
  `get_results()`, `parameter_inference()`, `coef()`, `vcov()` and
  `confint()` with observed, robust and outer-product standard errors,
  `predict()`, `simulate()`, `plot()`, `compare_models()`,
  `label_profiles()` and `label_groups()`. Covariates, weights, class
  enumeration and tests between models are not available for it, and the
  other arguments of `multilpa()` are refused with `cluster`. See
  `?"three-level"`.

This option is not in the CRAN release 1.1.9.

# latents 1.8.26

Fixed

* `mixture_regression()` with `class_level = "observation"` and `random` or
  `random_membership`, and `multilpa()` and `multilca()` with
  `random_membership = TRUE`, go on with 31 and then 61 integration points
  (31 at most with two random effects) where the default 15 do not settle the
  log likelihood. A fit that settled with 15 points is unchanged, and so is a
  fit with `integration_points`. The convergence warning names
  `integration_points` first.

These options are not in the CRAN release 1.1.9.

# latents 1.8.16

New

* `fmm()` has a new last argument, `distribution`, with the values of
  `lpa()`: `"t"`, `"skew_normal"` and `"skew_t"` give the factors and
  residuals of each profile heavy tails, a skew or both (the restricted
  multivariate skew-t distribution of Asparouhov and Muthén, 2016; Mplus
  `DISTRIBUTION = TDISTRIBUTION`, `SKEWNORMAL`, `SKEWT`), for continuous
  indicators of one level with or without `profile_covariates`. `skew` in
  `...` puts the skews on the factors (default) or on the residuals, and `df`
  estimates the degrees of freedom of each profile, one value for all, or
  fixes them. The skews and degrees of freedom are in `coef()`, `vcov()`,
  `get_results(fit, "coefficients")`, `"skews"` and `"degrees_of_freedom"`,
  and `simulate()` draws from the fitted distribution; the help page is
  `?"fmm-distribution"`. Compared with Mplus 9.1.1 on 10 models: log
  likelihoods within 4.8e-5, estimates within 1.1e-4, ML standard errors
  within 4.7e-5 and MLR standard errors within 1.7e-4. `distribution =
  "normal"`, the default, is the fit `fmm()` gave before.
* `fmm(cluster = )` takes `n_factors` of 2 or more for continuous indicators:
  every person has that many factors, with loadings on all of them and factor
  covariances that are the same in every profile or of each profile; the
  cluster keeps one factor.
* `fmm(cluster = )` takes `direct_effects`: effects of covariates on
  continuous indicators within profiles, the same in every profile or of its
  own in each, reported in `get_results(fit, "direct_effects")`.
* `fmm(cluster = , rotation = )` rotates the factors of the person (geomin,
  oblimin, varimax, target) with delta-method standard errors, and
  `get_results()` gives `"factor_covariances"`, `"factor_correlations"` and
  `"rotation"` for these fits. The estimates agree with Mplus 9.1.1 and the
  rotations of a model of one profile with lavaan.
* The help of two-level models says what to expect of count models with
  classes of clusters and few clusters: in about 4 of 50 samples of 50
  clusters the highest log likelihood pairs the profiles of the two classes
  of clusters the other way, a property of small samples and not a failed
  search.

* `fmm(cluster = )`, the two-level factor mixture, takes ordinal and count
  indicators, and binary ones also with a factor of the clusters;
  `profile_covariates`, `factor_regressions` and `variance_model = "varying"`
  with continuous indicators; and a new last argument, `group_covariates`,
  whose columns predict the class of each cluster. Compared with Mplus 9.1.1
  on 11 designs: log likelihoods within 4.9e-5, estimates within 8.9e-5, ML
  standard errors within 6.3e-5 and MLR standard errors within 3.5e-4. The
  three designs with categorical or count items and a factor of the clusters
  were compared at a shared rule of 10 integration points; `fmm()`'s own
  adaptive rule is much more accurate.
* The help page of the two-level factor mixture is rewritten.
* `fmm(rotation = )` rotates exploratory factor mixtures with binary, ordinal
  or count indicators and two or more factors (geomin, oblimin, varimax or a
  target), with standard errors for the rotated loadings, factor means,
  covariances and correlations, and factor scores of the rotated factors. A
  rotated fit of such a model also has the table `"standardized"`: the
  loadings divided by the standard deviation of the latent response, the
  loadings Mplus prints for these models. The results agree with Mplus 9.1.1
  (TYPE = MIXTURE EFA, one and two classes, binary and ordinal items) to the
  three decimals it prints. Latent class factor analysis and confirmatory
  models are still not rotated.
* `fmm()` with binary, ordinal or count indicators and several factors: when
  the thresholds differ by profile, half of the starts now begin from a
  latent class solution. With few indicators
  per factor the search used to end, in about a third of simulated samples,
  at a maximum where the factors carry the differences between the groups and
  the factor correlation has the wrong sign; it now reaches the highest known
  log likelihood in nearly all of them, in no more time. Seeded fits of such
  models follow another random stream. With `intercepts = "equal"` the
  starts are the random ones, as before. Fits with one factor, and fits with
  continuous indicators, are unchanged.
* The help of `fmm()` with blocks of repeated items states how well its Wald
  intervals cover by sample size: in 1000 simulated samples each, standard
  errors from the observed information were 6% too small with 2000 subjects
  and 1% with 32000 (coverage 0.935 and 0.948), while the robust intervals
  covered in 0.95 throughout. The standard errors agree with Mplus, randomLCA
  and an independent computation on the same data, which a new declared
  comparison checks.
* A recovery study of `fmm()` by simulation (21 designs: mixtures of factor
  analysers, the models of Clark et al., covariates and regressions, binary
  and ordinal items, two levels) found the standard errors of the observed
  information and of the robust covariance in line with the spread of the
  estimates at the larger sample sizes; a declared test keeps nine of the
  designs.

Changed

* `fmm()`: an estimate at the edge of its range (a unique variance of zero,
  a response probability of 0 or 1, a count mean of zero, an empty profile)
  is named by indicator and profile and marked `boundary = TRUE` in the
  tables, in all four engines. It has no standard error; the other standard
  errors are conditional on it, as in Mplus. Before, one such estimate could
  remove every standard error of the fit.
* `fmm()`: a threshold that meets the one before it, because nobody in the
  profile gives the answer between them, has that threshold's standard error
  (checked against Mplus).
* `fmm(rotation = )`: rotated tables of categorical indicators keep their
  standard errors when another estimate is at its edge.
* `fmm(cluster = )`: `converged` is `TRUE` only where the score is near zero,
  and a fit whose information is singular says why its tables have no
  standard errors.
* `compare_models()` has a last column `boundary`.
* `fmm()` with binary, ordinal or count indicators and several factors:
  * `predict(newdata = )` works; it failed before.
  * Indicator and factor names that contain a dot can no longer make two
    loadings into one parameter.
  * A model of four factors is now checked for identification by its
    response table, and one that is not identified is refused. The fit
    records in `identification_checked` whether its model was checked;
    models with five or more factors or a count indicator are not.
  * `integration_points` of 45 or more no longer fails when the rule is
    refined to 67 points; `seed = .Machine$integer.max` is accepted with
    Monte Carlo integration; with eight or nine factors the check of the
    integration error no longer builds a rule of millions of nodes.
  * Two profiles are compared by log variances and factor correlations when
    the fit checks whether they coincide, and a profile that is another with
    its factors reversed in sign is recognised as the same profile.
  * Factors correlated at exactly one give a fit marked at the edge of its
    range in place of an error.
  * With `factor_variances = "varying"` or Rasch loadings, `min_variance` is
    now the least variance of each factor on its own. Before, it bounded the
    variance a factor has beyond the factors named before it, so the same
    model could end at the edge or not with the order of the factors: with
    variances of 1 and 0.001 and a correlation of 0.96, the small factor was
    held at the bound when it was named second and not when it was named
    first. Factors correlated at one are now found in these models as they
    are with unit variances. Fits away from the edge are unchanged.
  * The help says that `max_iter` and `screen_iter` count quasi-Newton steps
    for models with several factors or with blocks.
* `simulate()` works for a categorical factor mixture whose `n_factors` is a
  list of one factor.
* `fmm()` with the default `boundary = "exclude"` sets aside every start that
  ends with a variance on its bound, whether EM or the finish of the search
  took it there. Before, a start that the finish put on the bound stayed a
  candidate, and which of the two happened could turn on the last digits of
  the machine. In these models such maxima are usually a profile of a few
  rows whose variance has shrunk to zero: on one test data set Mplus reports
  one with a negative variance and Latent GOLD without its priors one with
  variances near zero, while the reported fit is the interior maximum that
  Mplus also finds. `boundary = "allow"` reports such starts, as Mplus does.
* `fmm()`: when a start's variance was put on its bound and EM from there
  returned to a higher maximum away from the bound, that maximum was
  discarded and the unconverged point on the bound reported. The start is
  now that maximum.
* `fmm()` refuses a confirmatory model whose factors the covariances of the
  indicators do not identify, and names the factor. The case that arises is
  a factor of two indicators with `factor_variances = "uncorrelated"`, which
  was fitted before and ended on a bound. Two-indicator factors that are
  correlated with another factor are fitted as before, and `enumerate_fmm()`
  keeps the row of such a candidate with the reason.
* `compare_models(test = "vuong")` refuses a factor mixture with an estimate
  at the edge of its range, where Vuong's reference distributions do not
  hold.
* `align_labels()` moves the estimates under replicate weights with the
  profiles. Before, the replicate standard errors of a relabelled fit
  compared one profile's estimates with another's and were wrong.
* The standard errors of rotated loadings no longer disappear when a
  covariate or an indicator is recorded in very large or very small units.
* The bootstrap, `bootstrap_lrt()` and `sensitivity()` repeat the default
  search of `fmm()` with three or more profiles as it was run, with its
  second pool of starts.
* `enumerate_fmm()` takes `finish`, as its help said, and keeps a latent
  class factor analysis candidate with too few profiles as a failed row
  instead of stopping.
* `fmm()` fits latent class factor analysis (FMM-1) with factors named by
  their indicators from two profiles when each indicator has one factor; it
  was refused before.
* The help describes the bound on the variance the factors give the
  indicators, and the standardized rotated loading, as they are computed.

# latents 1.8.15

Refit if a model has

* `fmm()` with a list of two or more factors in `n_factors`: the factors are
  now correlated, with the same correlations in every profile. Before, the
  correlations were fixed at zero without saying so (on data with a
  correlation of .5, the log likelihood rises from -7941.28 to -7844.21 with
  one parameter more). `factor_variances = "uncorrelated"` gives the earlier
  model. The results agree with lavaan (one profile) and Mplus 9.1.1 (two
  profiles).
* `fmm()` with continuous indicators: each start is now carried from where EM
  stops to its maximum (`finish = FALSE` keeps the old behaviour), and with
  three or more profiles 350 more starts are screened and their best 20 run
  beside the first 30. With one profile, and in part of the second pool, the
  starts also vary the loadings and variances, so that starts with the same
  division of the rows are no longer one start. On the review's data a model
  that had ended below a smaller model nested in it (-4460.90 against
  -4434.28) now reaches -4320.89.
* `fmm()` where a variance goes to zero (a Heywood case): the search used to
  stop just short of the bound and call it a maximum. Such a start is now put
  on the bound and stays a candidate, and the fit is marked as on a bound.
  The log likelihoods agree with Latent GOLD 6.1, with Mplus 9.1.1 with the
  variances kept above zero, and with lavaan's bounded fit.
* `enumerate_fmm()` fits each candidate with the search of `fmm()`; it took
  the ten k-means starts of `multilpa()` and could end lower than `fmm()`
  for the same model.

New

* `fmm(rotation = )` rotates the factor mixture models of Clark et al.
  (FMM-2E, FMM-2, FMM-3, FMM-4), models with `profile_covariates`,
  `factor_regressions` and `direct_effects`, and fits with `strata`, `fpc`,
  `subpopulation` or `replicate_weights`, with delta-method or design-based
  standard errors. With loadings equal across profiles and varying factor
  variances, the factors have variance one in a reference profile,
  `rotation = list(reference = )`, as in the multiple-group rotation of
  Mplus. Compared with Mplus 9.1.1 and Latent GOLD 6.1.
* `fmm()` warns (`latents_few_observations`) when a model has more free
  parameters than observations.
* `fmm()` with binary, ordinal or count indicators takes several factors:
  `n_factors = 2, 3, ...` or a list of each factor's indicators, integrated
  out by adaptive Gauss-Hermite product rules or by Monte Carlo
  (`integration_points`). One factor gives the same numbers as before.
  Compared with Mplus 9.1.1 (log likelihood, every estimate, ML and MLR
  standard errors, class probabilities, factor scores) and Latent GOLD 6.1.
* `factor_variances = "uncorrelated"` fixes the correlations of confirmatory
  factors at zero, for continuous and categorical indicators alike.
* `fmm()` with categorical indicators warns when two profiles end with the
  same parameters: the fit is a boundary fit with a profile too many, has no
  Wald standard errors, and is marked `coincident_profiles` in its `"fit"`
  table.
* `get_checks()` compares the smallest class of a factor mixture with the
  number of parameters it has of its own.

Changed

* The standardized and R-squared tables of a factor fit with `strata`, `fpc`
  or `subpopulation` but no weights withhold their standard errors with a
  notice; they reported errors that ignored the design.
* `fmm()` reads a data.table with covariates, takes binary indicators held as
  factors in a two-level model, and refuses a cluster column that is not a
  vector, and more profiles than distinct rows, in every engine.
* Printed summaries name tables as `get_results(x, "<name>")`.
* A bootstrap or Monte Carlo replicate of `fmm()` with `profile_covariates`
  starts from the fit's estimates; its variance bounds no longer ruled the
  start out.
* The help of `fmm()` reports the coverage of Wald intervals with blocks of
  repeated items and in the two-level model of binary items, from simulation
  studies; the robust errors with blocks agree with Mplus's MLR.
* The help page of the rotation of `fmm()` is rewritten for readers; it states
  that geomin intervals of loadings that are zero in the population cover
  less than their level.

# latents 1.8.14

Refit if a model has

* `enumerate_fmm()` with `"FMM-1"` (latent class factor analysis) and fewer
  than one more profile than factors: such a candidate was fitted although
  its loadings are not identified (one profile, log likelihood far below the
  other candidates). It is now refused when fitted, and the grid keeps its
  row with the reason in `error`, as `fmm()` already refused it.

New

* `fmm()` fits with covariates, with binary, ordinal or count indicators, or
  with `cluster` take `predict()` (with `newdata`, except two-level fits),
  `confint()` and `parameter_inference()` (Wald intervals); `compare_models()`
  compares two fits of one such class on their information criteria.
  `vcov()` takes `vcov_type` on every `fmm()` fit; `type` still works.

Changed

* The summary print of a single-level enumeration no longer speaks of group
  classes, shows each criterion once when the two sample-size conventions
  agree, and states why no knee was found instead of printing a table of
  `NA`. Knee and plot lines name only what the grid varies (a line that holds
  nothing fixed is "all candidates").
* Printed counts take the noun in the right number ("1 candidate failed")
  across the package's print methods.
* `print()` of an `fmm()` fit names its tables in plain words, and the
  printed `summary()` names the model as `print()` does.
* `fmm()` and `enumerate_fmm()` without `data` or `vars`, and a `level` that is
  not a name for the `classification_errors` and `bch_weights` tables, are
  refused with `latents_bad_argument`.
* The help pages of `fmm()`, `enumerate_fmm()` and the factor mixtures of
  categorical indicators are rewritten for readers.

# latents 1.8.13

Refit if a model has

* `lpa(distribution = "skew_normal")` or `"skew_t"` with two or more
  profiles: the search adds one start from an inner and an outer shell of
  the largest group, which finds maxima where profiles share a centre and
  differ in skew and spread (one cell of the Mplus comparison now equals
  Mplus, another ends above it). The scale of a skewed profile is held at
  `min_variance`, and a start that reaches it ends as a boundary fit
  (`latents_boundary`, `boundary` in the fit and starts tables) instead of
  running to `max_iter`; `boundary = "exclude"` leaves such starts out.
* a bootstrap, replicate weights or a `monte_carlo()` study of a survival,
  discrete-time survival, joint, integrated or two-part growth,
  multivariate regression, multilevel random, categorical, structural or
  two-level factor mixture, continuous-time or random-logit transition
  model: refits now start from the fit's estimates and keep their class
  order. Classes of nearly equal size used to swap in about half the
  refits, which inflated bootstrap and replicate standard errors and biased
  reference-coded coefficients in a study.

# latents 1.8.12

New models

* `lta(random_intercept = TRUE)` takes a stayer class together with
  measurement of a part of the indicators per occasion (compared with
  Mplus). Every pair of options Mplus can state is now offered; a
  second-order chain with group classes or group covariates stays refused,
  as Mplus has no statement of that model to compare with.

# latents 1.8.11

Refit if a model has

* `lpa(distribution = "t")` with a profile whose degrees of freedom reached
  the bound of 200: such a profile is now continued as a normal one and
  reported with `df = Inf` when that fits no worse, so its log likelihood
  is no longer below the normal fit's. The t fit takes an ECME step for the
  degrees of freedom and both the t and skew-normal fits an accelerated EM
  step, so fits that stopped unfinished at `max_iter` now converge; a
  single skew-normal profile is started from both directions of its skew.
* a bootstrap (`parameter_inference(method = "bootstrap")`,
  `bootstrap_lrt()`): each replicate is now refitted from the fit's
  estimates (the null model of a bootstrap likelihood ratio test from the
  generating values), with the fit's own starts only where that start does
  not converge. Fresh starts let replicates land on switched labels or
  other maxima and inflated bootstrap standard errors. A warning
  `latents_bootstrap_far` counts replicates that still classify the units
  unlike the fit. Results for a given seed change.

New models

* `mixture_regression(cluster_random = "slope")` gives the clusters a
  correlated random intercept and slope of the growth factors, with classes
  of clusters (`n_group_classes`, `group_membership`); with
  `slope_on_intercept = TRUE` the persons' slope factor is regressed on
  their intercept factor with a coefficient of each cluster class (Mplus
  User's Guide example 10.8).

New in existing verbs

* `monte_carlo()` runs a study from mixture regressions, growth, two-part,
  survival and joint models, multivariate regressions, mixtures with random
  effects of clusters, two-level, categorical and structural factor
  mixtures, and continuous-time and random-logit transition models: the
  population is the fit, data sets are drawn by `simulate()` and refitted
  by the fit's own call.

Documentation

* The help of `fmm()`, `lta()` and `mixture_regression()` lost every
  argument after `replicate_weights` to a quote in a formula; restored.
* `latents_replicate_failed`, `latents_replicate_far` and
  `latents_bootstrap_far` are on the conditions page; the separation
  table notes the small-sample bias of an overlap.

# latents 1.8.10

New models

* `lta(random_intercept = TRUE)`: five more pairs of options are compared
  with Mplus and offered. `order = 2` with `direct_effects`, with
  `mover_stayer = TRUE`, or with measurement of a part of the indicators per
  occasion; and `mover_stayer = TRUE` with `direct_effects` or with
  `measurement = "occasion"`. Still refused with `latents_bad_argument`:
  `order = 2` with `n_group_classes` above 1 or `group_covariates`, and a
  stayer class with measurement of a part of the indicators per occasion.

# latents 1.8.9

New models

* `lta(random_intercept = TRUE)` takes a stayer class or a second-order
  chain together with other options. Compared with Mplus and offered:
  `order = 2` with `transitions = "occasion"`, `initial_covariates`,
  `transition_covariates` or `measurement = "occasion"`; and
  `mover_stayer = TRUE` with `initial_covariates`, `group_covariates` or
  `n_group_classes` above 1. The other pairs (`order = 2` with a stayer
  class, direct effects, group classes or partial measurement; a stayer
  class with direct effects or non-invariant measurement) are still refused
  with `latents_bad_argument` until their comparison is made.

New in existing verbs

* `get_results(fit, "separation")` adds, after the differences and
  distances, the overlapping coefficient of each continuous indicator and
  the Bhattacharyya coefficient; for categorical indicators the log odds
  ratio, odds ratio and risk difference (two categories) or the total
  variation distance. A class fit (`lca()`) has the table too. The overlap
  measures are biased downward in small samples.
* `get_results(fit, "residuals")` has a statistic for a pair of one
  categorical and one continuous indicator, equal to Latent GOLD's.

# latents 1.8.8

Refit if a model has

* `lpa(proportion = )` with a profile on one repeated value: the likelihood
  is unbounded there and the fit was returned as converged. A beta precision
  is now held at a ceiling, and a fit at it is a flagged boundary fit;
* `mixture_regression(random = )` with a membership covariate that divides
  the classes: there was no separation flag, no warning and no standard
  errors. The fit is now flagged, warns `latents_separation`, and the other
  parameters have standard errors;
* replicate weights in `lpa()`, `lca()` or `multilpa()`: each replicate was
  fitted from new starts and could end at another maximum, which inflates the
  standard errors. Replicates now start from the full-sample estimates, and
  `latents_replicate_far` counts those that still end elsewhere.

Compute again

* `simulate()` of a piecewise exponential mixture: the draws followed the
  Cox form. `simulate()` of a discrete-time survival mixture now returns one
  row per person (`time`, `status`, `true_class`), as the other survival fits.

New models

* `fmm(vars = <list of blocks>, categorical = )`: the latent class model with
  a random effect of each repeated block of items.
* `lpa(distribution = "skew_t")`, and `enumerate_lpa(distribution = )`, which
  crosses numbers of profiles, covariance structures and the normal, t,
  skew-normal and skew-t distributions; `get_best()` names an unfinished
  candidate with a lower BIC in `unfinished_below`.
* `mixture_regression(family = "beta")` for a proportion, also with `random`,
  `known_class`, `restrict` and as one of several outcomes.
* `lta(random_intercept = TRUE)` takes `mover_stayer = TRUE`, `order = 2`,
  `measurement = "occasion"` or a list, `direct_effects`, `n_group_classes`
  above 1 and `group_covariates`; a stayer class or a second-order chain
  together with one of the last four is refused.
* `mixture_regression()` with `random_membership` and `n_group_classes`
  together, and occasion residual variances with `cluster_random` (Mplus
  User's Guide examples 10.9 and 10.10).
* `estimator = "bayes"` in `multilca()` and `multilpa()` with group classes,
  and in `lta()` with `transitions = "occasion"`, `initial_covariates` and
  `transition_covariates`.
* `integration_points = "montecarlo"` or `c(montecarlo = n)`: Monte Carlo
  integration of random effects, and integration over more than three.

New in existing verbs

* `score_tests(covariates = )`: the score test and expected parameter change
  of each omitted direct effect of a covariate on an indicator, in one class,
  shared by the classes and class-varying, without refitting.
* `replicate_weights` and `replicate_scale` in `mixture_regression()`,
  `lta()` and `fmm()`; `vcov()`, `confint()`, `summary()` and the tables
  report the replicate covariance. `strata`, `fpc` and `subpopulation` in the
  enumeration of transition and factor mixtures.
* `simulate()` for joint survival models, mixtures with random effects of
  clusters, random-logit transition models, two-level factor mixtures and
  sequential-process mixtures.
* The integration rule of a two-level growth mixture is doubled until the log
  likelihood settles, and its search is restarted from where it stopped.

# latents 1.8.7

* `mixture_regression(list(y ~ time, Surv(period, event) ~ x), family =
  "discrete_survival")` fits trajectory classes that predict a discrete-time
  event (Muthén and Masyn 2005; Mplus User's Guide example 8.16), with period
  logits shared by the classes and a level per class; `variance = c(y =
  "occasion")` gives a joint model a residual variance per occasion.
* The verification article has the verification matrix by function as an
  appendix and states the version its evidence was run on.

# latents 1.8.6

Refit if a model has

* a random intercept in `lta()` with continuous or count indicators: two
  different response patterns could be read as one;
* `lta(transitions = "occasion")` with a profile that nobody occupies before
  a move: parameters that the data cannot inform were counted in AIC and BIC;
* `mixture_regression(restrict = )`: the search under the bounds could stop
  with a class left empty, at a lower log likelihood than the maximum.

Compute again

* `get_residuals()` of a model with direct effects: the association that the
  covariates induce is no longer reported as residual;
* `parameter_inference(method = "bootstrap")` of a model with several direct
  effects: replicates could exchange the effects' terms;
* `enumerate_regressions(bootstrap = )` of a binary, ordinal, nominal or count
  outcome: replicates with a separated class are now kept. Leaving them out
  made the p-value too small where they were common, which favoured too many
  classes;
* `parameter_inference(method = "jackknife")` that warned of delete-one
  estimates that did not settle: its standard errors were wrong; those
  estimates are now solved by Newton steps.

Other results of 1.6.0 are unchanged.

## Growth mixtures and regressions

* `mixture_regression(random = )` fits binary, ordinal, count and censored
  outcomes, and semicontinuous ones with `family = "two_part"`.
* A list of formulas fits several outcomes with one class variable: parallel
  processes, multi-trajectory models, a distal outcome, and a trajectory with
  a time to an event.
* `n_classes = c(3, 2)` with two formulas gives each outcome its own classes,
  the second regressed on the first (sequential growth processes).
* Survival mixtures: `family = "exponential"`, `"weibull"`, `"lognormal"`,
  `"loglogistic"`, `"cox"` and `"discrete_survival"`.
* `dropout = ` compares a growth mixture with models of dropout that is not at
  random.
* `constraints = ` fixes or equates coefficients, `restrict = ` sets their
  sign or order, `training = ` takes partly known classes, and
  `random_membership = TRUE` lets class proportions vary between clusters.
* `get_marginal_effects()` and `get_marginal_means()`.
* `enumerate_regressions()` and `enumerate_classes()` take `cv = ` for
  cross-validation.

* `link = "beta"`, `"splines"`, `"<n>-equi-splines"` or `"<n>-quant-splines"`
  with `random` fits a growth mixture of a transformed outcome, the
  transformation estimated with the model; `get_results(fit, "link")` gives it.
* `family = "piecewise_exponential"` with `breaks` fits survival mixtures with
  a piecewise-constant baseline hazard.
* `strata`, `fpc` and `subpopulation` give design-based standard errors of a
  complex sample; also in `lta()` and `fmm()`.
* `simulate()` draws from regressions with known classes, two-part growth
  mixtures, survival mixtures and regressions with several outcomes.

## Profile and class models

* `lpa()` and `lca()`: fixed or equal means, variances, proportions and
  response probabilities (`constraints = `); direct effects that vary by class
  and on ordinal and count indicators.
* New indicators: positive (gamma, lognormal, Weibull), proportions (beta),
  and binomial, beta-binomial and zero-truncated counts.
* `lpa(distribution = )` fits skewed and heavy-tailed profiles.
* `lca()`: two class variables (`class_variables = `), ordered latent levels
  (`factor_levels = `), a response-style factor (`response_style = `) and a
  lasso screen of direct effects (`penalty = "lasso"`).
* `estimator = "bayes"` in `lpa()` and `lca()`: Gibbs sampling.
* `bayes_constants()`: Latent GOLD's Bayes constants as priors.
* `strata = ` and `fpc = `: standard errors of stratified samples; weights
  within and between groups in `multilpa()`.
* `class_tree()`: a tree of two-class splits.
* `multilpa(family = "additive")` and the dispersion families take
  `missing = "fiml"`.

* `positive_model = "truncated_normal"` fits zero-truncated normal indicators.
* `predict(fit, newdata, type = "known_class")` gives the probability of each
  known class from the indicators (a discriminant model).
* `subpopulation` analyses a domain of a complex sample; `replicate_weights`
  and `replicate_scale` give replicate-weight standard errors in
  `parameter_inference()`.
* `weight_scale_between = "sample_size"` scales the cluster weights as Mplus
  `BWTSCALE = SAMPLE` does. `"sample"` is unchanged; it gives the same
  estimates and standard errors, and a log likelihood on another scale.

## Factor mixtures

* `fmm()` takes binary, ordinal and count indicators, including mixture Rasch
  models (`loadings = "rasch"`).
* `fmm(cluster = )` fits two-level factor mixtures, with a factor of the
  clusters or, with `n_group_classes = `, classes of clusters.
* Covariates of membership, factors and indicators, and regressions among
  factors (`profile_covariates = `, `factor_regressions = `,
  `direct_effects = `).
* `rotation = `: geomin, oblimin, varimax and target rotation with standard
  errors. Factor scores and standardized estimates.

## Transition models

* `lta()`: Markov models of observed states (`measurement = "perfect"`),
  partial invariance, direct effects, covariates of the group classes, and
  fixed, equal or structured transitions.
* `time_model = "continuous"` for unequal intervals between occasions.
* `cluster = ` with group classes or random effects (`random_logits = `) of
  clusters.
* The random-intercept model takes sampling weights.
* `get_viterbi()`, `get_filtered()` and `get_transition_checks()`.

* `lta(estimator = "bayes")` samples the basic transition model.
* `lta(random_intercept = TRUE)` takes `transitions = "occasion"`,
  `initial_covariates` and `transition_covariates`.

## External variables

* `three_step()`: covariates of the outcome, Poisson, negative binomial and
  survival outcomes, inverse propensity weights, outcomes of transitions, and
  the methods `"lanza"`, `"two_stage"` and `"pseudo_class"`.
* `r3step(dif = )`: classification errors that differ between groups.
* `plot()` on the result of `r3step()` draws its odds ratios, and on that of
  `three_step()` the means, probabilities or class differences, as a forest
  plot with the numbers beside it. Significant rows are highlighted.

* `three_step(method = "lanza")` takes a categorical outcome, and
  `method = "pseudo_class"` gives the overall test with `contrast = "overall"`.

## Evaluation

* `goodness_of_fit()`, `get_response_patterns()`, `get_moment_residuals()` and
  `get_indicator_entropy()`.
* `lta(n_profiles = c(2, 3, 3))` fits a different number of profiles at each
  occasion.
* `goodness_of_fit()` of a profile model tests the indicators' skewness and
  kurtosis against the fitted mixture, together, in pairs and one by one.
* `wald_test()`, `score_tests()` and `compare_models(test = "vuong")`.
* `monte_carlo()`: simulation studies of power and of the number of classes;
  `simulate()` for nearly every model.
* `impute_from()`: multiple imputation from a fitted model.
* `get_scoring()`: the equations that classify new cases.
* `get_checks(guideline = "grolts")`: the GRoLTS reporting list.
* AIC3 among the information criteria.

## Describing the data

* `plot_icc()`, `plot_group_means()` and `plot_group_series()` draw how
  variables differ between and within groups. In `plot_group_series()` every
  group is a moving-average line coloured by its mean, and `representative`
  adds summary lines.
* `plot_raincloud()` takes a data frame with `vars = `, and `descriptives()`
  has a `plot()` method.

## Reports

* Every result table and enumeration grid prints as a readable table: plain
  headers, rounded numbers, intervals in one column. `as.data.frame()` has
  every column unrounded, and `print(x, digits = )` the former print.
* `print(x, html = TRUE)` opens a table as a page; a knitted document sets it
  as a table (HTML, PDF or Word).

* `get_checks(guideline = "weller")` answers the reporting list of Weller,
  Bowen and Faubert (2020) for a latent class or profile fit.

# latents 1.6.0

Closes the second parity milestone. No function changes its results from
1.5.18.

* Verification: every equivalence shard, the validation harness, the argument
  sweep and the recovery kits were rerun on this code (results under
  `validation/matrix-refresh-2026-12-12/`), and every `has` row of the parity
  ledger has current evidence.
* The equivalence workflow installs AER, censReg, fpc, pscl and survival,
  which the censored, zero-inflated, indicator-family and bootstrap
  comparisons call.

# latents 1.5.18

## Bug fixes

* Zero-inflated `mixture_regression()`: the inflation update read class 1's
  probability of a zero for every class, so a fit with a class of small
  counts could stop with an internal likelihood-decrease error. Each class now
  uses its own. A class with less than one positive count is a boundary: it is
  warned (`latents_boundary`), its count part is held with no standard
  errors, and `polish()` refuses the fit.
* Zero-inflated count indicators in `lpa()`, `lca()` and `lta()`: a profile
  with less than one positive count (where the inflation and the count mean
  are not separately identified) is a boundary fit, and Wald inference is
  refused (`latents_boundary_fit`).

# latents 1.5.17

* Tests only: a numerical-gradient reference with a stable step.

# latents 1.5.16

* Portable code: a print label written with a `\u` escape (`R CMD check`).

# latents 1.5.15

## Bug fixes

* Censored (Tobit) indicators: the M-step no longer depends on the
  indicator's origin and scale; an occasion's block keeps the variance floor
  of the whole data (occasion-specific `lta()` with FIML no longer fails); a
  profile with less than one value inside the bounds is a boundary fit;
  row alignment checks the censored values; refits keep the fitted censoring
  points; `lta()` counts censored indicators when checking distinct rows; a
  categorical plus censored `lca()` no longer warns of negative degrees of
  freedom.
* Zero-inflated counts: the inflation update is its exact maximum with the
  count part held, so EM no longer stops far from the maximum after the
  inflation reaches its floor; an inflation at its cap refuses Wald inference.
* Cumulative ordinal indicators in `lta()`: the quasi-Newton finish keeps the
  thresholds ordered, and an indicator declaring an unobserved category
  refuses Wald inference under either ordinal model. Bootstrap label matching
  reads cumulative items and censored variances.
* An unused `count_model` no longer breaks fits whose prepared indicators
  hold no counts.
* The known-class help example uses the bundled `growth_schools` data.

# latents 1.5.14

## Bug fixes

* Known classes, `invariance = "none"`: each known class is now fitted on its
  part of one specification built on all the data, so every known class shares
  the design (spline knots included), the outcome categories, the censoring
  bounds, the row numbers and the evaluated seed. A known class missing a
  category, an occasion, a design column or every outcome is refused
  (`latents_bad_data`).
* `compare_models()` on known-class fits: the LRT accepts only pairs that
  differ in `invariance` alone (`latents_bad_nesting` names what differs); the
  fitted samples are compared unit by unit, known class included; plain and
  known-class `lta()` fits are not compared with each other.
* Known classes in `lta()`: parametric simulation keeps each unit's known
  class, bootstrap refits keep `known_class`, a known class without observed
  indicators is refused, and tables accept a data column named `group_class`.
* One latent class with two known classes now fits; a membership covariate
  named like a generated column no longer collides; `smallest_share` and the
  start counts are reported per known class.
* `enumerate_regressions()` and `enumerate_classes()` refuse `known_class`
  (`latents_bad_argument`): fit each candidate and use `compare_models()`.

# latents 1.5.13

## Bug fixes

* Probit `mixture_regression()` fits: the curvature far in the tails keeps its
  sign (it could turn negative beyond |eta| of about 40), very short
  ordered-probit intervals keep a finite log probability, and complete
  separation is now detected by vanishing curvature and warned
  (`latents_separation`).
* Nominal family: the softmax and the M-step stay exact under large predictor
  values (the fit no longer depends on the predictors' origin); a category
  label containing `:` is refused, since it would make coefficient names
  ambiguous; whole-number categories are labelled in full (`1e15 + 2` no
  longer merges with `1e15`); an offset term is refused on the formula.
* Identification guards refuse two repeated categorical outcomes per person
  without predictors (Kruskal 1977; Allman, Matias & Rhodes 2009), groups
  holding one weighted row, patterns found only on zero-weight rows, and
  zero-trial rows padding a one-trial binomial response.
* A binomial factor outcome in new data is read by the fitted levels;
  `three_step()` refuses a variable used inside a two-column count response;
  the grouped nominal coefficient plot names the category; the bootstrap LRT
  of `enumerate_regressions()` keeps the trials of an `I(cbind())` response.

# latents 1.5.12

## New features

* `mixture_regression()` gains `known_class =` and `invariance =`: known
  classes (Mplus `KNOWNCLASS`) in mixture regressions and growth mixtures,
  with or without random effects. `invariance` sets what else is equal across
  the known classes: `"measurement"` (default), `"variances"`, `"full"` or
  `"none"`. The log likelihood includes the known classes' multinomial term
  and the parameter count their H - 1 logits, as Mplus's do. Tables carry a
  `known_class` column; `get_results(fit, "known_classes")` gives their counts
  and proportions; `coef()`, `vcov()` and `compare_models()` (with
  `test = "lrt"` across nested invariance levels) take the fits. See
  `?known-classes-mixture`. Verified against Mplus 9.1.1 (User's Guide ex8.8
  and simulated designs), Latent GOLD 6.1 and `lcmm::hlme()`.
* `lta()` gains `known_class =`: initial and transition probabilities free in
  every known class, the measurement model shared (User's Guide ex8.13).
  Verified against Mplus 9.1.1 (ex8.13 and simulated designs), Latent GOLD 6.1
  and LMest.
* Wider verification of the censored-normal and zero-inflated mixture
  regressions: Mplus 9.1.1 on six more models (heavy censoring, ceilings, ZINB
  with an inflation covariate, ZIP and ZINB trajectories), Latent GOLD 6.1 on
  eleven mixtures, censReg, flexmix and crimCV.

# latents 1.5.11

## New features

* `lpa()`, `lca()`, `multilpa()`, `multilca()` and `lta()` take censored-normal
  (Tobit) indicators: `censored =` names them, censored at the observed
  minimum, maximum or both (`censoring = c("below", "above", "both")`, one side
  for all or a vector named by indicator), variances by `variance_model`;
  `get_results(fit, "censored")` (Mplus `CENSORED ARE (b)` / `(a)`).
* `count_model` takes `"zero_inflated_poisson"` and
  `"zero_inflated_negative_binomial"`: one structural-zero probability per
  profile and count indicator, with its standard error in
  `get_results(fit, "count_means")` (Mplus `COUNT ARE u (i)` / `(nbi)`).
* `ordinal_model = "cumulative"` with `link = c("logit", "probit")`:
  cumulative-link (proportional-odds) ordinal indicators with shared
  thresholds and a location per profile (Latent GOLD `cumlogit` / `probit`);
  the adjacent-category model stays the default.
* Verified against `AER::tobit()`, `pscl::zeroinfl()`, `MASS::glm.nb()`,
  `MASS::polr()`, flexmix, Mplus 9.1.1 (ten models, 328 of 328 rows, and
  User's Guide example 7.11) and Latent GOLD 6.1 (seven cases in every row;
  its cumulative probit a recorded known difference, its approximate normal
  CDF).

## Documentation

* The help pages of `get_results()`, `mixture_regression()` and `multilpa()`
  are tightened to stay within 600 lines; no argument, value, column or
  condition was dropped.

# latents 1.5.10

## New features

* `mixture_regression(link = c("logit", "probit"))`: binary-probit and
  ordered-probit mixtures, P = pnorm(eta) and P(Y <= c) = pnorm(t_c - eta),
  with exact derivatives (inverse Mills ratios in logs, both tails). Refused
  with families other than binomial and ordinal; probit coefficient tables
  carry no `exp_estimate`.
* `mixture_regression(family = "nominal")`: multinomial-logit mixtures with the
  first category as reference (as `nnet::multinom()`), one coefficient per
  category for every class and `common` term, a `category` column in the
  coefficient table; `predict()` gives category probabilities,
  `get_results(fit, "fitted")` the observed and most likely categories,
  `simulate()` draws categories and `plot()` shows each class's category
  probabilities along a predictor.
* Verified against `glm()`, `MASS::polr()`, `nnet::multinom()`, flexmix, a
  pnorm/exp likelihood, Mplus 9.1.1 (ordered probit, binary-probit
  trajectories, nominal regression and nominal trajectories; 92 of 92 rows)
  and Latent GOLD 6.1 (nominal models agree; its probit likelihood is
  approximate, a recorded known difference: one Newton step on the exact
  likelihood from its estimates lands on latents' and Mplus's values).

# latents 1.5.9

## Bug fixes

An independent review of the zero-inflated, censored-normal and SQUAREM code
of `mixture_regression()` (1.5.4-1.5.8) found these; each has a regression test.

* The zero-inflated negative-binomial dispersion step subtracted the term of
  its curvature it should add, so Newton took longer steps than the objective's
  own (the maximum was unchanged; it was reached more slowly). A dispersion held
  at its floor now leaves it when a higher interior value exists.
* Zero-weight rows with `inflation_covariates` failed ("non-conformable
  arrays"); a zero-weight row could move a censoring bound.
* `plot(what = "fitted")`, trajectories and predictions of fits with
  `inflation_covariates` reused the training rows' inflation design.
* Censored-normal trajectories now draw each class's expected observed outcome
  (as the observed means drawn with them), not its latent mean; the censored
  mean is computed from upper tails and stays within the censoring points;
  the Tobit information is exact far beyond a bound (Laplace's continued
  fraction for the Mills ratio).
* `predict()` refuses a censored outcome outside the fitted censoring points.
* Linearly dependent inflation covariates are refused as not identified; the
  per-class inflation refusal now follows identification: it refuses
  singleton `id` groups and allows inflation covariates with shared slopes.
* A slope separating zeros from counts in the inflation model is warned about
  (`latents_separation`).
* SQUAREM no longer steps from a failed (non-finite) plain EM step, and a
  singular Newton system (an empty ordinal category reached by an accelerated
  step) takes the modified Newton direction instead of failing.

# latents 1.5.8

## New features

* `mixture_regression(family = "censored_normal")` fits mixtures of
  censored-normal (Tobit) regressions: a latent normal outcome observed at
  its floor or ceiling when it lies beyond it (Tobin, 1958). `censoring =
  "below"` (default), `"above"` or `"both"` puts the censoring points at the
  observed minimum, maximum or both, as Mplus's `CENSORED ARE y (b)` and
  `(a)`; the residual standard deviation is per class or shared
  (`variance`). With a time predictor, `id` and `class_level = "group"` it is
  PROC TRAJ's censored-normal (`CNORM`) trajectory model. One class is
  `AER::tobit()` (likelihood, coefficients and standard errors, below,
  above, both and weighted); a Tobit mixture regression and CNORM
  trajectories agree with Mplus 9.1.1 in every printed estimate, standard
  error and fit statistic (46 of 46).

## Bug fixes

* Trajectory plots and tables of person-level zero-inflated fits
  (`family = "zero_inflated_poisson"` or `"zero_inflated_negative_binomial"`
  with `class_level = "group"`) failed with "attempt to apply
  non-function". They now draw each class's mean count, `exp(eta) * (1 -
  inflation)`, with a delta-method band over the coefficients and the
  inflation estimates.

# latents 1.5.7

Changes since the CRAN release 1.1.9.

## Refit a model made with 1.1.9 if

* you used `three_step(missing = "exclude")` with an outcome missing for
  some units. Classification errors are now those of every classified unit,
  as in Mplus; estimates change slightly;
* it is a two-step model with covariates and categorical indicators
  (`fixed = "measurement"`). Its standard errors can be substantially
  smaller;
* you compared a staged fit with a jointly estimated one in
  `compare_models()`. Criteria now count the staged fit's measurement
  parameters, which can reverse the ranking;
* you used the local-independence check of `diagnostics()`. It now applies
  the Benjamini-Hochberg adjustment it states;
* you filtered on `p_adjusted` from `get_results(fit, "residuals")`. It was
  the raw p-value (`adjust = "none"` gives it);
* it uses grand centring or scaling. The mean and standard deviation are
  now weighted by any sampling weights, and the standard deviation is the
  population one;
* you used OPG standard errors (`vcov_type = "opg"`) on a fit with grand
  centring or scaling. Probability standard errors no longer depend on the
  centring;
* it is a `"full_cross_level"` fit with groups of unequal size. Its profile
  prevalences are now the profiles' shares of the individuals;
* it is a `multilpa(id =, n_group_classes = 1)` fit with sampling weights
  and clusters of unequal size. Its pseudo log likelihood, criteria and
  scaling correction now weight the rows as Mplus `TYPE = COMPLEX` does;
  estimates and standard errors are unchanged;
* it is an `lta()` fit with homogeneous transitions and
  `drop_empty = FALSE`. Its BIC now counts every row with a positive weight;
* it is a `mixture_regression()` fit, growth mixtures included. The default
  search can now reach a higher likelihood, never a lower one;
  `search = "random"` gives the earlier fit.

## Warnings

* A cross-level fit with group classes warns that its likelihood counts the
  ratings twice, so its criteria favour group classes.
* Enumerations name the candidates that reached their best log likelihood
  from one start only.
* A transition row with fewer than one expected outgoing move is marked
  unsupported; its Wald tests are refused.
* `descriptives()` warns that it describes the recorded rows without
  weights.

## New features

* `mixture_regression(acceleration = "squarem")`, the new default, runs EM
  with SQUAREM (Varadhan and Roland, 2008), as `multilpa()`, `lta()` and
  `fmm()` do: typically a half to a quarter of the iterations, ending nearer
  the maximum. A cycle is kept only where it ends no lower than two plain EM
  steps, so a fit's log likelihood is never lower than plain EM's; where plain
  EM stopped short (a start still climbing at `max_iter`, or a class
  collapsing onto a few rows along a separating direction) the accelerated
  fit can end higher, with the separation warning. `acceleration = "none"`
  gives plain EM and the fits of 1.5.6 exactly, except the zero-inflated
  families, whose inner steps changed (below; the same maxima, not the same
  digits). Growth mixtures (`random`) are unchanged.
* Zero-inflated negative-binomial mixtures fit several times faster: the
  dispersion and inflation steps use the exact derivatives of their
  objective, so their Newton steps converge instead of being halved away.
* `fmm()` fits mixtures of factor analysers: profiles with their own means
  and common factors within each profile, the loadings and unique variances
  equal or varying across profiles (pgmm's CCU, CUU, UCU and UUU).
  `get_results(fit, "loadings")` and `"unique_variances"` give them with
  standard errors. With `intercepts = "equal"` and `factor_variances` it
  also fits the factor mixture models of Clark et al. (2013), FMM-1 to
  FMM-4, and FMM-2E (FMM-2 with factor covariances equal across profiles),
  whose profiles differ in factor means and variances;
  `"intercepts"`, `"factor_means"` and `"factor_covariances"` give those
  estimates, with observed or robust (MLR) standard errors. A named list in
  `n_factors` fits a confirmatory model, each factor with its own
  indicators. `enumerate_fmm()` compares numbers of profiles and factor
  structures; the bootstrap, `bootstrap_lrt()` and `sensitivity()` refit
  these models; `plot()` draws their profile means and loadings. Its default
  search is the screened emEM search from 30 random starts, which reached
  maxima that k-means starts missed in a comparison with Latent GOLD. The
  reported solution is the best converged start with no variance at its
  bound.
* `sensitivity(fit, resample = "bootstrap")` reports the stability of each
  profile over bootstrap resamples: the mean Jaccard coefficient with its
  best match in each refit, and how often the profile dissolves or is
  recovered (Hennig, 2007).
* `polish(fit)` takes a fitted `lpa()`, `lca()`, `multilpa()` or
  `mixture_regression()` model the
  last distance to its maximum by a quasi-Newton search and Newton steps on
  the scores. EM stops a little short of the maximum where profiles
  overlap; the polished fit is for comparing estimates digit by digit.
* `mixture_regression()` fits mixtures of zero-inflated count regressions,
  for counts with more zeros than their distribution gives, including latent
  class growth models of such counts: `family = "zero_inflated_poisson"` and
  `"zero_inflated_negative_binomial"`. Each
  class has its own zero-inflation probability, or all share one with
  `inflation = "equal"`. `inflation_covariates` regresses the inflation
  logit on covariates with slopes shared by the classes, as Mplus does
  (`u#1 ON x`); `get_results(fit, "inflation")` gives those logits. One
  class reproduces `pscl::zeroinfl(y ~ x | z)`, and the Mplus User's Guide
  examples 7.2 (mixture regression) and 8.11 (latent class growth) agree
  with Mplus 9.1.1 in every estimate and MLR error.
* `screen_iter` sets the EM iterations of each screened start of the emEM
  search (20 by default). With `n_screen` and `n_starts` it corresponds to the
  Mplus `STARTS` and `STITERATIONS` options; a screened start stops at the
  end of the accelerated EM cycle that reaches `screen_iter`, at most two
  iterations later.
* `compare_models(test = "scaled_lrt")` scales the likelihood-ratio test
  as Mplus's MLR difference test (Satorra and Bentler, 2001), for clustered
  groups, sampling weights and misspecification. For rows nested in clusters,
  `multilpa(id = cluster, n_group_classes = 1)` fits the single-level model
  with clustered standard errors and tests; its scaling corrections are those
  Mplus prints under `TYPE = COMPLEX`.
* A fit keeps the data frame it was fitted to. `get_results(fit, "data")`
  returns every column, and `get_results(fit, "assignments")` adds the
  classes to them.
* `lta(random_intercept = TRUE)` fits the random-intercept latent transition
  model of Muthen and Asparouhov (2022) with binary, ordinal, count and
  continuous indicators: one group class, homogeneous transitions, no
  covariates or weights. A fit takes seconds to minutes, and has its own
  tables, `summary()`, `plot()` and `get_tna()`; the other verbs do not take
  it yet.
* `defaults = "mplus"` in `lpa()`, `lca()`, their enumerations and growth
  mixtures fills in the arguments the call leaves out with Mplus 9.1's
  defaults; `get_results(fit, "defaults")` lists what it set.
* Known classes (Mplus's `KNOWNCLASS`): `lpa()` and `lca()` take
  `known_class`, an observed grouping, and `invariance` (`"measurement"`,
  `"full"`, `"means"` or `"none"`) for multiple-group mixtures and tests of
  measurement invariance. `label_profiles()`, `coef()`, `vcov()`,
  `confint()`, `diagnostics()`, `three_step()` and `r3step()` work on such
  fits; growth mixtures and `lta()` do not take `known_class` yet.
* `mixture_regression()` adds informed starts to its default search
  (`search = "informed"`), which cluster the units on their own trajectories
  and membership covariates; a fit takes about 1.4 times as long.
* `mixture_regression(family = "ordinal", thresholds = "equal")` shares the
  thresholds across the classes.
* Growth mixtures take occasion-specific residual variances:
  `variance = "occasion"` (Mplus's default) or `"occasion_by_class"`.
* `lca(constraints = )` fixes response probabilities or holds them equal;
  `get_results(fit, "constraints")` lists them and
  `compare_models(test = "lrt")` tests them. Functions of parameters are
  not offered.
* `local_dependence` takes a named list of the classes in which each pair
  is dependent, as in `list("u2:u3" = 1)`; categorical pairs only.
* `direct_effects` takes binary and nominal indicators in `lca()`,
  `multilca()`, `lpa()` and `multilpa()`; not ordinal or count indicators.
* `label_profiles()` and `label_groups()` give the profiles and the group
  classes names and, optionally, colours, shown in every table and plot. The
  estimates and column names are unchanged; `align_labels()` moves the names
  with the profiles.
* New dataset `engagement_momentum`: simulated engagement states,
  trajectories and course grades.
* One function per plot (`plot_sizes()`, `plot_entropy()`, `plot_heatmap()`
  and others; `plot_all()` draws them all) and per table (`get_checks()`,
  `get_entropy()`, `get_classification()`, `get_avepp()`, `get_residuals()`,
  `get_replication()`), on any object the package returns. `overview()`
  prints and draws everything.
* Enumeration grids have a verb per table (`get_candidates()`,
  `get_best()`, `get_deltas()`, `get_knees()`, `get_tree()`) and print a
  one-screen summary.
* `align_labels(fit, reference)` numbers one fit's profiles and group
  classes like another's.
* `profile_covariates` and `group_covariates` work with every covariance
  structure and take `start` and `fixed` (the two-step estimator).
* `three_step()` takes a categorical outcome, an overall test
  (`contrast = "overall"`), `step_one = "estimated"` and
  `missing = "exclude"`. `vcov_type = "observed"` gives the ML method's
  errors from the observed information, as Mplus reports them for DU3STEP
  and DE3STEP under `ESTIMATOR = ML`.
* `parameter_inference(boundary = "fix")`, `vcov()` and `confint()` work for
  more `lta()` fits.
* `plot()` of a bootstrap draws each estimate with its interval.
* General transition fits have the `"posteriors"`, `"entropy"`,
  `"information_criteria"` and `"covariances"` tables.
* More plots of `lta()` fits and of fits whose indicators are all ordinal.
* `descriptives()` with `id` reports the within- and between-person
  standard deviations.
* `plot_individuals()` takes `persons`: how many persons, or which.
* Every function has its own help page.

## Bug fixes

* `cores` in a session holding much memory lost its workers on Linux, and
  could exhaust the machine: each forked worker came to hold a copy of the
  session. Such a session now gets separate worker processes, no more than
  the memory left allows, and fewer run at a time after a loss.
* `compare_models(test = "lrt")` accepted pairs that are not nested or were
  fitted to different covariate values; they are now refused. Comparing shared with group-class slopes failed.
* `lca(count_dispersion = )` fitted the count indicator as Gaussian.
* `confint()` failed on a covariate fit with `fixed = "measurement"`.
* `get_results(fit)` and `as.data.frame(fit)` returned an empty profile
  table for a fit without continuous indicators, `lca()` fits included;
  they now return its response table.
* `three_step()`: BCH contrasts involving a probability outside [0, 1] were
  tested; an outcome category seen only on excluded rows removed every
  categorical ML standard error.
* `mixture_regression()` under separation stopped with an error from
  `eigen()`; it now returns the fit with `NA` standard errors and a warning.
* A bootstrap table whose rows were reordered attached replicates to the
  wrong parameters; such tables are now refused.
* Person centring of an indicator observed once in a group fitted
  artificial zero deviations; it is now refused.
* Unused factor levels became membership or random-effect parameters and
  were counted in BIC.
* Two-occasion growth and stayer models that are not identified were
  reported as converged; they are now refused.
* `r3step()` reported Wald tests for a separated membership regression; they
  are now refused.
* `bootstrap_lrt()` failed every replicate for a categorical fit with a
  `local_dependence` pair.
* A one-slope ordinal `mixture_regression()` failed at inference.
* A ragged transition bootstrap crashed; incompatible resamples now count
  as failures.
* Weighted fits: some plot subtitles and the posterior-strip means were
  unweighted, and cross-level prevalence and sample counts included
  zero-weight groups.
* `diagnostics()` reported "2 of 2 starts" for restricted cross-level fits
  and false thin-profile warnings for constrained covariate fits.
* `predict()` ignored a misnamed argument; `get_results(pooled, "all")` was
  refused; `vcov(pooled, type = )` ignored `type`.
* Count-model arguments that do not apply were dropped in silence; they now
  warn.
* An invalid option value raises an error that names the argument and its
  accepted values.
* Assignment tables lost an identifier column named `class`; small
  coefficients lost precision beside large intercepts; regression
  intercepts were shown as odds or rate ratios.
* The growth individuals view dropped classes beyond the fourth.
* `plot_sequences()` failed on an occasion no group answered.
* `plot_parallel()` bridged a missing middle indicator and did not draw a
  case with one answered value between gaps.
* `plot_all()` of an ordinal `lta()` fit failed.
* Plot legends left out the key of a status no candidate had.
* A platform that does not report its processor count failed in `fork()`;
  it now runs on one core with a warning.

# latents 1.1.9

Changes since the CRAN release 0.9.21.

## Refit a model made with 0.9.21 if

* its Gaussian indicators are recorded in small units (proportions, metres,
  rates). The variance floor and the EM stopping rule now do not depend on
  the units, and fits in small units can reach a much higher likelihood;
* its occasions are labelled `T1` ... `T10`. They were ordered
  alphabetically; such labels are now refused, so give the order with
  `factor(levels = )`;
* it uses sampling weights with zeros. Units of weight zero now count for
  nothing;
* it has several group classes. The classes may now be numbered the other
  way round, with the same estimates;
* it is an EII, EEI or EEE model, which now defaults to `search = "emEM"`
  and can reach a higher maximum (`search = "kmeans"` gives the old fit);
* you compared models on ICL, AWE or CLC, which now use the entropy of the
  complete classification.

## New features

* `compare_models(..., test = "lrt")` tests each nested model against the
  one before it.
* `get_results(grid, "lmr")`: Vuong-Lo-Mendell-Rubin and adjusted
  Lo-Mendell-Rubin tests.
* `local_dependence = "item1:item2"` models a pair of indicators jointly
  within each class.
* `direct_effects = "y ~ z"` lets a covariate shift an indicator's mean in
  every profile.
* `three_step(method = "ml")` for distal outcomes, and `r3step()` on `lta()`
  fits.
* `predict()` for growth mixtures.
* `diagnostics()` reports estimation, class sizes, classification, local
  independence and information, one row per quantity.
* `print()` says how many starts reached the best log likelihood.
* `cores` runs the starts of one fit, an enumeration or `sensitivity()` in
  parallel, with the same result as one core.
* New arguments: `scaling` (grand or within-person z-scores),
  `boundary = "exclude"` (set aside starts with a variance at its bound) and
  `drop_empty` (rows with no observed indicator).
* New and extended plots: `plot_sequences()`, `plot_selection()`, more views
  in `plot_profiles()`, group-level views in `plot_diagnostics()`, and one
  plot per tree in `plot_tree()` (`combine = TRUE` for one panel).

## Bug fixes

* `coef()` of some `lta()` fits returned centred means.
* `sensitivity(fit, data = )` dropped every seed for single-level fits.
* Rows with no observed indicator were assigned a class and counted in the
  classification error and three-step estimates.
* `mixture_regression(common = "intercept")` had no effect; it is now
  refused.

# latents 0.9.21

* First release on CRAN.
