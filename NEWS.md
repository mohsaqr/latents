# latents 1.4.21

Changes since the CRAN release 1.1.9.

## Refit a model made with 1.1.9 if

* you used `three_step(missing = "exclude")` with an outcome missing for
  some units (1.4.8 and earlier development versions). The classification
  errors, and the class sizes the ML model holds fixed, are now those of
  every classified unit, as in Mplus's BCH, DU3STEP and DE3STEP; they were
  those of the units with the outcome. Estimates change slightly (0.02 to
  0.05 standard errors in the verification case); with no missing outcome
  nothing changes;
* it is a two-step model with covariates and categorical indicators
  (`fixed = "measurement"`). Its standard errors now hold the response
  probabilities, as documented, and can be substantially smaller;
* you compared a staged fit with a jointly estimated one in
  `compare_models()`. Criteria now count the staged fit's measurement
  parameters, which can reverse the ranking;
* you used the local-independence check of `diagnostics()`. It used
  unadjusted p-values and flagged a pair in up to half of correctly
  specified models; it now applies the Benjamini-Hochberg adjustment it
  states;
* you filtered on `p_adjusted` from `get_results(fit, "residuals")`. It was
  the raw p-value and is now Benjamini-Hochberg, as in `get_residuals()`;
  `adjust = "none"` gives the raw values;
* it uses grand scaling. The standard deviation is now the population one,
  weighted by any sampling weights, so likelihoods and scales change
  slightly;
* it is an `lta()` fit with homogeneous transitions and
  `drop_empty = FALSE`. Its BIC now counts every row with a positive
  weight, as the general transition engine's does;
* it is a `mixture_regression()` fit, growth mixtures included, whose random
  starts may all have stopped at a local maximum (most likely with covariates
  on the class). The default search now adds informed starts and can reach a
  higher likelihood; it never reports a lower one, and `search = "random"`
  gives the earlier fit.

## Warnings

* A cross-level fit with group classes warns that its likelihood counts the
  ratings twice, so its criteria favour group classes and the full form even
  on data with no group structure.
* Enumerations name the candidates that reached their best log likelihood
  from one start only; refit those with more `n_starts` before comparing
  their criteria.
* A transition row with fewer than one expected outgoing move warns and is
  marked unsupported; its Wald tests are refused.
* `descriptives()` warns that it describes the recorded rows without
  weights.

## New features

* Presets of another program's defaults: `defaults = "mplus"` in `lpa()`,
  `lca()`, `enumerate_lpa()`, `enumerate_lca()` and growth mixtures
  (`mixture_regression(random = )`) fills in the arguments the call leaves
  out with Mplus 9.1's: profile variances equal across the profiles and
  full-information likelihood for missing values; in growth mixtures,
  residual variances per occasion and a random-effect covariance shared by
  the classes. An argument the call gives wins. Latent GOLD has no preset: its
  Cluster model is latents' own, and its Bayes constants (posterior-mode
  estimates) have no counterpart. `print()` names the preset and `get_results(fit,
  "defaults")` lists what it set. With `defaults = "mplus"` and no other
  model argument, the fits reproduce Mplus Demo 9.1.1 default runs of the
  User's Guide examples 7.9, 7.3 and 8.1, with and without missing values
  (log likelihood, parameter count, estimates, MLR standard errors);
  standard errors, entropy and covariate coding are not changed by a
  preset. Nothing a fit without `defaults` returns changes.
* `three_step()` and `r3step()` take fits with known classes whose profiles
  are shared (`invariance` `"full"`, `"measurement"` or `"means"`), with the
  classification errors pooled over the known classes: one error matrix from
  every classified unit, as Mplus's BCH weights under KNOWNCLASS use (Mplus
  refuses its automatic three-step methods there). `three_step()` reports the
  class means or category probabilities over every unit and, for the BCH,
  proportional and modal methods, in each known class with the same pooled
  errors, in a table with a leading `known_class` column; ML gives the rows
  over every unit. `r3step()` fits one membership regression over every unit,
  to which an indicator of the known class can be added as a covariate. The
  BCH weights equal Mplus's saved BCHWEIGHTS unit by unit (three decimals),
  and the BCH, ML and R3STEP estimates and standard errors equal Mplus Demo's
  manual three-step runs. Under `invariance = "none"`, where each known class
  numbers its own profiles, both still refuse the fit
  (`latents_unsupported_three_step`), as do `level = "groups"` and
  `step_one = "estimated"`. Nothing a fit without known classes returns
  changes.
* `mixture_regression()` (and its growth mixtures) searches informed starts
  by default (`search = "informed"`): besides the residual start and the
  `n_starts` random partitions, `ceiling(n_starts / 2)` starts cluster the
  units on their own level and slopes and their membership covariates.
  Random partitions start every class on the same trajectory, unrelated to
  the covariates; in a latent class growth model of an ordinal outcome with
  a covariate on the class (Mplus User's Guide 8.10 design), all 300 of
  them stopped 2.32 log-likelihood units below the maximum Mplus and Latent
  GOLD reach, which the default now reaches, with their estimates and
  standard errors. The random starts run exactly as before, the informed
  ones are screened separately, and an informed start is reported only when
  it reaches a higher maximum (by more than the replication tolerance), so a
  fit is either exactly the fit of 1.4.19 or one with a higher likelihood
  (7 of 633 fits in the test suites and kits, none lower), at about 1.4
  times the run time. `search = "random"` is the search of 1.4.19 and
  reproduces its fits exactly.
* Fits with known classes take `label_profiles()`, `coef()`, `vcov()`,
  `confint()` and `diagnostics()`. `label_profiles()` names the profiles in
  every known class (not under `invariance = "none"`, where each known
  class numbers its own profiles). `coef()`, `vcov()` and `confint()` give
  the estimates, covariance and intervals of `parameter_inference()`, a
  parameter of one known class named `known_class_<value>.<parameter>`.
  `diagnostics()` reports classification, class sizes and local
  independence in every known class, and the entropy (and, with shared
  profiles, the classification) over all units, each with a `known_class`
  column; it reproduces Mplus's classification results for the seven
  KNOWNCLASS cases of the kit (entropy, average posteriors, pattern counts).
  `bootstrap_lrt()`, `sensitivity()` and the enumerations still refuse the
  fit, now saying why: Mplus offers no TECH11 or TECH14 with KNOWNCLASS.
  Nothing a fit
  without known classes returns changes.
* Ordinal regression mixtures take thresholds shared by the classes:
  `mixture_regression(family = "ordinal", thresholds = "equal")` gives one
  set of thresholds to every class, and each class but the first an
  intercept, its level against the first class's (C - 1 + K - 1 parameters
  instead of (C - 1) K). With a time predictor and `class_level = "group"`
  it is Mplus's latent class growth model of an ordinal outcome. The shared
  thresholds appear once in the coefficient table, under class `"common"`;
  standard errors, `predict()`, `simulate()`, trajectories, `print()` and
  `summary()` follow the restriction. The Mplus User's Guide example 8.10 is
  reproduced (log likelihood -1706.048 with 6 parameters, every estimate,
  MLR standard error and category probability), and two simulated data sets
  agree with the Mplus Demo and Latent GOLD. The default, `"varying"`, is
  unchanged.
* `local_dependence` takes a named list of the classes in which each pair
  is dependent: `lca(data, vars, 2, local_dependence = list("u2:u3" = 1))`
  gives the pair a free joint distribution in class 1 and keeps the two
  items independent in class 2. This is Mplus's `u2 WITH u3` in one class
  (User's Guide example 7.16, `PARAMETERIZATION = RESCOVARIANCES`), the
  same model: latents reproduces the Mplus 9.1.1 Demo's log likelihood,
  10 parameters, every threshold, the WITH estimate (the log odds ratio)
  and their MLR standard errors to Mplus's printed precision, and an
  independent likelihood to 1e-6. (The User's Guide's posted -2598.111 is
  not a maximum; it is below the plain model's -2598.080.) The class
  numbers are the fit's own, and the restriction moves with
  `align_labels()`. A character vector, and a list naming every class, fit
  exactly as before. Categorical pairs only; the bootstrap,
  `bootstrap_lrt()` and seed sensitivity refuse such a fit.
* Fixed and equal response probabilities in `lca()`: `constraints` takes a
  table with one row per probability (`class`, `indicator`, `category`, and
  `value` to fix it or `equal`, a label shared by probabilities held
  equal), Mplus's `@` and equality labels and Latent GOLD's `=`
  restrictions, across items, classes or categories. The M-step is the
  exact constrained maximum (closed form, or Newton's method on its convex
  dual), the parameter count drops by what the constraints remove, and
  standard errors are taken in the constrained parameters: a fixed
  probability has none, equal ones share one. The constrained class keeps
  its number in every table; `get_results(fit, "constraints")` lists the
  constraints with their estimates, and `compare_models(constrained, free,
  test = "lrt")` tests them. The Mplus User's Guide example 7.13 (with its
  `p2 = -p1`, an equality of two probabilities) is reproduced: log
  likelihood -2208.165 with 5 parameters and every threshold, probability
  and MLR standard error to Mplus's printed digits; Latent GOLD 6.1 and the
  Mplus Demo agree on a three-class model with a three-category item. A
  general constraint language (functions of parameters) is not offered. A
  fit without `constraints` is unchanged.
* Growth mixtures (`mixture_regression(random =)`) take occasion-specific
  residual variances: `variance = "occasion"` gives each occasion (a
  distinct value of the time column, `residual_time`) its own residual
  variance, shared by the classes, which is Mplus's default for a growth
  mixture; `variance = "occasion_by_class"` gives each class its own too.
  A person missing an occasion contributes the occasions they have. The
  variances are in `get_results(fit, "residual_variances")`, one row per
  occasion, and in `parameter_inference()`, `print()`, `summary()`,
  `predict()` and `simulate()`. The Mplus User's Guide examples 8.1 and 8.2
  now fit in latents and agree with Mplus to its printed precision (log
  likelihood, the 15 parameters and their MLR standard errors). An occasion
  must be observed on at least a tenth of the persons; occasion variances
  are not combined with `residual_correlation`. The default, `"varying"`,
  is unchanged.
* `direct_effects` takes categorical indicators, binary and nominal, in
  `lca()`, `multilca()`, `lpa()` and `multilpa()`: `lca(data, vars, 2,
  direct_effects = "u4 ~ x")` lets `x` move the log odds of each category
  of `u4` against its first category by the same amount in every class
  (differential item functioning), alongside membership covariates
  (`profile_covariates`, `group_covariates`) if given. The probabilities in
  `"responses"` are at `x = 0`, as the means of a continuous indicator with
  a direct effect are; `get_results(fit, "direct_effects")` gains a
  `category` column for such effects, and posteriors, `predict()`,
  residuals, standard errors (observed and robust), simulation and refits
  use each row's covariate values. A binary item's effect is the slope of
  `glm(u ~ x, family = binomial)` and of Mplus's `u ON x`. The Mplus User's
  Guide example 7.12 (latent classes with a covariate and a direct effect
  on a binary item) is reproduced: log likelihood -1255.396 with 11
  parameters and every estimate and MLR standard error to Mplus's printed
  digits; Latent GOLD 6.1 agrees on it and on a nominal item. Fits without
  effects on categorical indicators are unchanged. Ordinal and count
  indicators do not take direct effects.
* Known classes (Mplus's `KNOWNCLASS`): `lpa()` and `lca()` take
  `known_class`, an observed grouping such as gender or country, as a class
  variable whose membership is known, for multiple-group mixtures and tests
  of measurement invariance across groups. `invariance` says what is equal
  across the known classes: `"measurement"` (default; the class sizes
  differ), `"full"`, `"means"` (profile means only, as in the Mplus User's
  Guide example 7.21) or `"none"` (a separate mixture in each group).
  `compare_models(..., test = "lrt")` tests one level against the next. As
  in Mplus, the log likelihood includes the known classes' own multinomial
  term and the parameter count their proportions, so both equal Mplus's
  (example 7.21: -6273.830, 19 parameters). Every table names the known
  classes by their values; `parameter_inference()`, `predict()`, `plot()`,
  `summary()` and the information criteria work on the fit. Growth
  mixtures and `lta()` do not take `known_class` yet. A fit without
  `known_class` is unchanged.
* `label_profiles()` and `label_groups()` give the profiles (classes) and
  the group classes of a fitted model names and, optionally, colours:
  `label_profiles(fit, c("Engaged", "Passive"), colours = c("#009E73", "#D55E00"))`.
  The tables of `get_results()` and of the verbs built on it, `summary()`,
  `diagnostics()`, `three_step()`, `r3step()`, `predict()`, `descriptives()`,
  the transition networks and every plot then show the names in place of
  the numbers, and a plot draws each profile in its colour. The names are
  for display: the estimates, the order of the profiles and the names of
  columns and of `coef()` are unchanged, and a fit that was not labelled
  returns exactly what it returned before. `align_labels()` moves the names
  with the profiles.
* New dataset `engagement_momentum`: simulated engagement states and
  trajectories over a study programme, with three states, three student
  trajectories and course grades, for the engagement case studies.
* One function per plot or table, taking any object the package returns:
  `plot_sizes()`, `plot_entropy()`, `plot_posteriors()`, `plot_avepp()`,
  `plot_heatmap()`, `plot_bars()`, `plot_raincloud()`, `plot_parallel()`,
  `plot_pairs()`, `plot_trajectories()`, `plot_individuals()`,
  `plot_classification()`, `plot_coefficients()`, `plot_criteria()`,
  `plot_deltas()`, `plot_trust()` and `plot_all()`; `get_checks()`,
  `get_entropy()`, `get_classification()`, `get_avepp()`, `get_residuals()`
  and `get_replication()`. `overview()` prints and draws everything about an
  object.
* Enumeration grids have a verb per table (`get_candidates()`,
  `get_best()`, `get_deltas()`, `get_knees()`, `get_tree()`) and print a
  one-screen summary that warns about edge minima, single-start maxima and
  low average posteriors.
* `align_labels(fit, reference)` numbers one fit's profiles and group
  classes like another's, for comparing samples or waves.
* `profile_covariates` and `group_covariates` work with every covariance
  structure and take `start` and `fixed`; holding the measurement model
  gives the two-step estimator.
* `three_step()` takes a categorical outcome, tests that the classes share
  one mean or distribution (`contrast = "overall"`), propagates the
  measurement model's uncertainty (`step_one = "estimated"`) and can leave
  units with a missing outcome out (`missing = "exclude"`).
* `parameter_inference(boundary = "fix")`, `vcov()` and `confint()` work for
  `lta()` fits without covariates, occasion-specific measurement, second
  order or stayers, and `get_results()` then reports the standard errors of
  the means and variances.
* `plot()` of a bootstrap from `parameter_inference(method = "bootstrap")`
  draws each estimate with its interval; `as.data.frame(boot, what =
  "replicates")` returns the replicates.
* General transition fits have the `"posteriors"`, `"entropy"` and
  `"information_criteria"` tables, and `"covariances"` with
  `covariance_model = "full"`.
* More views of `lta()` fits: `plot_sequences()` and `plot_profiles()` for
  ordinal, count, weighted and mover-stayer fits; the transition network
  (`get_tna()`, `get_group_tna()`) when transitions are homogeneous and
  first order; `plot_raincloud()`, `plot_parallel()` and `plot_pairs()` with
  homogeneous transitions, each answered occasion a case.
* Fits whose indicators are all ordinal draw `plot_profiles()` (each
  profile's expected category), `plot_responses()` and `plot_heatmap()`.
* `plot_sequences()` sorts the units within each class by their most
  frequent profile.
* `descriptives()` with `id` reports the within- and between-person
  standard deviations.
* `plot_individuals()` takes `persons`: how many persons, or which.
* `plot_pairs()` marks each profile's density with its marker, so the
  curves are told apart by shape as well as colour.
* Every function has its own help page with a verb-led title; each page
  lists every argument's values and default, the fits it accepts and
  refuses, and the columns it returns.
* Every vignette and article except the verification report has a PDF
  version; the Resources page on the website lists them all.

## Bug fixes

* `compare_models(test = "lrt")` accepted pairs that are not nested; they
  are now refused. Comparing shared with group-class slopes failed.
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
* Unused factor levels became membership or random-effect parameters.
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
