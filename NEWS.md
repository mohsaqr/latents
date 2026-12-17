# latents 1.5.23

## New features

* `plot()` on the result of `r3step()` draws its odds ratios, and on that of
  `three_step()` the means, probabilities or class differences, as a forest
  plot with the numbers beside it. Significant rows are highlighted.

# latents 1.5.22

## Changes

* `plot_group_series()` is redrawn. Every group is one line, the moving
  average of `smooth` of its values (default 7; `1` for the values
  themselves), coloured by where the group's mean stands among the group
  means, from blue through green to orange. The left margin has one dot per
  value and the right margin one dot per group at its mean. Each variable's
  name is inside its panel.
* `representative` adds summary lines: a number draws the average line of
  each of that many equal sets of groups by mean, `"mean"` the mean of all
  values at each occasion, and `"mean_sd"` the mean with a dashed line one
  standard deviation either side. The default, `0`, draws none.
* `highlight` is removed from `plot_group_series()`; a call that passes it
  fails.

# latents 1.5.21

* The `plot_group_means()` help page is shortened to stay within the length
  limit for plot pages; no change in behaviour.

# latents 1.5.20

## New features

* `plot_group_means()` prints the mean of the group means and the grand mean
  in each panel, in their lines' colours. `mean_labels` places them
  (`"corner"`, the default; `"line"`, `"title"`, `"below"` or `"none"`) and
  `digits` sets the decimal places, which by default follow each variable's
  standard deviation.
* `descriptives()` returns a `latents_descriptives` table, which prints as
  before and has a `plot()` method: with `id`, each variable's standard
  deviations between and within groups and its intraclass correlation; without
  `id`, each variable's mean and range; with `by`, one panel per stratum.
  `as.data.frame()` gives the plain table, and `plot_icc()` accepts the result.

## Bug fixes

* `plot_group_means()`: each group's line is now its 10th to 90th percentile,
  not one standard deviation either side of its mean, which ran outside the
  range of the data on a bounded, skewed scale (below zero for most persons on
  ratings piled up at zero). The density of the group means is reflected at
  the smallest and largest value, so means piled up at a bound peak there.

# latents 1.5.19

## New features

* `plot_raincloud()` takes a data frame with `vars`: one row per variable,
  each with its density, the interquartile range with the median, and its
  values as points, so the data can be described before any model is fitted.
  Calls on fits are unchanged.
* `plot_icc()` plots, for each variable, the standard deviation between and
  within groups, labelled with the intraclass correlation and ordered by it.
* `plot_group_means()` plots each group's mean of each variable, ranked up the
  vertical axis, with one standard deviation either side (the spread within
  groups) and the density of the group means below them (the spread between
  groups). An orange dashed line marks the mean of the group means, each group
  counted once, and a grey line the mean of all values, each value counted
  once; the two differ when the groups have different numbers of values.
* `plot_group_series()` draws, one panel per variable, every group's values
  in order as faint lines, picks out the groups at chosen percentiles of the
  group means (`highlight`, by default the 10th, 50th and 90th), and sets
  each picked group's distribution in the right margin at its mean, with the
  distribution of all values in the left margin. `time` names a column that
  orders the values; without it, row order is used.
* Both take a data frame with `vars` and `id`, or a two-level profile fit,
  which is drawn on its own indicators and groups; their numbers are those of
  `descriptives()`.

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
