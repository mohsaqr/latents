# Changelog

## latents 1.4.33

Changes since the CRAN release 1.1.9.

### Refit a model made with 1.1.9 if

- you used `three_step(missing = "exclude")` with an outcome missing for
  some units. Classification errors are now those of every classified
  unit, as in Mplus; estimates change slightly;
- it is a two-step model with covariates and categorical indicators
  (`fixed = "measurement"`). Its standard errors can be substantially
  smaller;
- you compared a staged fit with a jointly estimated one in
  [`compare_models()`](https://pak.dynasite.org/latents/reference/compare_models.md).
  Criteria now count the staged fit’s measurement parameters, which can
  reverse the ranking;
- you used the local-independence check of
  [`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md).
  It now applies the Benjamini-Hochberg adjustment it states;
- you filtered on `p_adjusted` from `get_results(fit, "residuals")`. It
  was the raw p-value (`adjust = "none"` gives it);
- it uses grand scaling. The standard deviation is now the population
  one, weighted by any sampling weights;
- it is a `multilpa(id =, n_group_classes = 1)` fit with sampling
  weights and clusters of unequal size. Its pseudo log likelihood,
  criteria and scaling correction now weight the rows as Mplus
  `TYPE = COMPLEX` does; estimates and standard errors are unchanged;
- it is an [`lta()`](https://pak.dynasite.org/latents/reference/lta.md)
  fit with homogeneous transitions and `drop_empty = FALSE`. Its BIC now
  counts every row with a positive weight;
- it is a
  [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md)
  fit, growth mixtures included. The default search can now reach a
  higher likelihood, never a lower one; `search = "random"` gives the
  earlier fit.

### Warnings

- A cross-level fit with group classes warns that its likelihood counts
  the ratings twice, so its criteria favour group classes.
- Enumerations name the candidates that reached their best log
  likelihood from one start only.
- A transition row with fewer than one expected outgoing move is marked
  unsupported; its Wald tests are refused.
- [`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
  warns that it describes the recorded rows without weights.

### New features

- `screen_iter` sets the EM iterations of each screened start of the
  emEM search (20 by default). With `n_screen` and `n_starts` it
  reproduces the Mplus `STARTS` and `STITERATIONS` options.
- `compare_models(test = "scaled_lrt")` scales the likelihood-ratio test
  as Mplus’s MLR difference test (Satorra and Bentler, 2001), for
  clustered groups, sampling weights and misspecification. For rows
  nested in clusters, `multilpa(id = cluster, n_group_classes = 1)` fits
  the single-level model with clustered standard errors and tests; its
  scaling corrections are those Mplus prints under `TYPE = COMPLEX`.
- A fit keeps the data frame it was fitted to.
  `get_results(fit, "data")` returns every column, and
  `get_results(fit, "assignments")` adds the classes to them.
- `lta(random_intercept = TRUE)` fits the random-intercept latent
  transition model of Muthen and Asparouhov (2022) with binary, ordinal,
  count and continuous indicators: one group class, homogeneous
  transitions, no covariates or weights. A fit takes seconds to minutes,
  and has its own tables,
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`get_tna()`](https://pak.dynasite.org/latents/reference/get_tna.md);
  the other verbs do not take it yet.
- `defaults = "mplus"` in
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md),
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md), their
  enumerations and growth mixtures fills in the arguments the call
  leaves out with Mplus 9.1’s defaults; `get_results(fit, "defaults")`
  lists what it set.
- Known classes (Mplus’s `KNOWNCLASS`):
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) and
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) take
  `known_class`, an observed grouping, and `invariance`
  (`"measurement"`, `"full"`, `"means"` or `"none"`) for multiple-group
  mixtures and tests of measurement invariance.
  [`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md),
  [`three_step()`](https://pak.dynasite.org/latents/reference/three_step.md)
  and [`r3step()`](https://pak.dynasite.org/latents/reference/r3step.md)
  work on such fits; growth mixtures and
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) do not
  take `known_class` yet.
- [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md)
  adds informed starts to its default search (`search = "informed"`),
  which cluster the units on their own trajectories and membership
  covariates; a fit takes about 1.4 times as long.
- `mixture_regression(family = "ordinal", thresholds = "equal")` shares
  the thresholds across the classes.
- Growth mixtures take occasion-specific residual variances:
  `variance = "occasion"` (Mplus’s default) or `"occasion_by_class"`.
- `lca(constraints = )` fixes response probabilities or holds them
  equal; `get_results(fit, "constraints")` lists them and
  `compare_models(test = "lrt")` tests them. Functions of parameters are
  not offered.
- `local_dependence` takes a named list of the classes in which each
  pair is dependent, as in `list("u2:u3" = 1)`; categorical pairs only.
- `direct_effects` takes binary and nominal indicators in
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md),
  [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md),
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) and
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md);
  not ordinal or count indicators.
- [`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md)
  and
  [`label_groups()`](https://pak.dynasite.org/latents/reference/label_profiles.md)
  give the profiles and the group classes names and, optionally,
  colours, shown in every table and plot. The estimates and column names
  are unchanged;
  [`align_labels()`](https://pak.dynasite.org/latents/reference/align_labels.md)
  moves the names with the profiles.
- New dataset `engagement_momentum`: simulated engagement states,
  trajectories and course grades.
- One function per plot
  ([`plot_sizes()`](https://pak.dynasite.org/latents/reference/plot_sizes.md),
  [`plot_entropy()`](https://pak.dynasite.org/latents/reference/plot_entropy.md),
  [`plot_heatmap()`](https://pak.dynasite.org/latents/reference/plot_heatmap.md)
  and others;
  [`plot_all()`](https://pak.dynasite.org/latents/reference/plot_all.md)
  draws them all) and per table
  ([`get_checks()`](https://pak.dynasite.org/latents/reference/get_checks.md),
  [`get_entropy()`](https://pak.dynasite.org/latents/reference/get_entropy.md),
  [`get_classification()`](https://pak.dynasite.org/latents/reference/get_classification.md),
  [`get_avepp()`](https://pak.dynasite.org/latents/reference/get_avepp.md),
  [`get_residuals()`](https://pak.dynasite.org/latents/reference/get_residuals.md),
  [`get_replication()`](https://pak.dynasite.org/latents/reference/get_replication.md)),
  on any object the package returns.
  [`overview()`](https://pak.dynasite.org/latents/reference/overview.md)
  prints and draws everything.
- Enumeration grids have a verb per table
  ([`get_candidates()`](https://pak.dynasite.org/latents/reference/get_candidates.md),
  [`get_best()`](https://pak.dynasite.org/latents/reference/get_best.md),
  [`get_deltas()`](https://pak.dynasite.org/latents/reference/get_deltas.md),
  [`get_knees()`](https://pak.dynasite.org/latents/reference/get_knees.md),
  [`get_tree()`](https://pak.dynasite.org/latents/reference/get_tree.md))
  and print a one-screen summary.
- `align_labels(fit, reference)` numbers one fit’s profiles and group
  classes like another’s.
- `profile_covariates` and `group_covariates` work with every covariance
  structure and take `start` and `fixed` (the two-step estimator).
- [`three_step()`](https://pak.dynasite.org/latents/reference/three_step.md)
  takes a categorical outcome, an overall test (`contrast = "overall"`),
  `step_one = "estimated"` and `missing = "exclude"`.
- `parameter_inference(boundary = "fix")`,
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) work for more
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fits.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  bootstrap draws each estimate with its interval.
- General transition fits have the `"posteriors"`, `"entropy"`,
  `"information_criteria"` and `"covariances"` tables.
- More plots of
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fits and
  of fits whose indicators are all ordinal.
- [`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
  with `id` reports the within- and between-person standard deviations.
- [`plot_individuals()`](https://pak.dynasite.org/latents/reference/plot_individuals.md)
  takes `persons`: how many persons, or which.
- Every function has its own help page.
- Every vignette and article except the verification report has a PDF
  version.

### Bug fixes

- `cores` in a session holding much memory lost its workers on Linux,
  and could exhaust the machine: each forked worker came to hold a copy
  of the session. Such a session now gets separate worker processes, no
  more than the memory left allows, and fewer run at a time after a
  loss.
- `compare_models(test = "lrt")` accepted pairs that are not nested;
  they are now refused. Comparing shared with group-class slopes failed.
- `lca(count_dispersion = )` fitted the count indicator as Gaussian.
- [`confint()`](https://rdrr.io/r/stats/confint.html) failed on a
  covariate fit with `fixed = "measurement"`.
- `get_results(fit)` and `as.data.frame(fit)` returned an empty profile
  table for a fit without continuous indicators,
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) fits
  included; they now return its response table.
- [`three_step()`](https://pak.dynasite.org/latents/reference/three_step.md):
  BCH contrasts involving a probability outside \[0, 1\] were tested; an
  outcome category seen only on excluded rows removed every categorical
  ML standard error.
- [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md)
  under separation stopped with an error from
  [`eigen()`](https://rdrr.io/r/base/eigen.html); it now returns the fit
  with `NA` standard errors and a warning.
- A bootstrap table whose rows were reordered attached replicates to the
  wrong parameters; such tables are now refused.
- Person centring of an indicator observed once in a group fitted
  artificial zero deviations; it is now refused.
- Unused factor levels became membership or random-effect parameters.
- A ragged transition bootstrap crashed; incompatible resamples now
  count as failures.
- Weighted fits: some plot subtitles and the posterior-strip means were
  unweighted, and cross-level prevalence and sample counts included
  zero-weight groups.
- [`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md)
  reported “2 of 2 starts” for restricted cross-level fits and false
  thin-profile warnings for constrained covariate fits.
- [`predict()`](https://rdrr.io/r/stats/predict.html) ignored a misnamed
  argument; `get_results(pooled, "all")` was refused;
  `vcov(pooled, type = )` ignored `type`.
- Count-model arguments that do not apply were dropped in silence; they
  now warn.
- An invalid option value raises an error that names the argument and
  its accepted values.
- Assignment tables lost an identifier column named `class`; small
  coefficients lost precision beside large intercepts; regression
  intercepts were shown as odds or rate ratios.
- The growth individuals view dropped classes beyond the fourth.
- [`plot_sequences()`](https://pak.dynasite.org/latents/reference/plot_sequences.md)
  failed on an occasion no group answered.
- [`plot_parallel()`](https://pak.dynasite.org/latents/reference/plot_parallel.md)
  bridged a missing middle indicator and did not draw a case with one
  answered value between gaps.
- [`plot_all()`](https://pak.dynasite.org/latents/reference/plot_all.md)
  of an ordinal
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fit
  failed.
- Plot legends left out the key of a status no candidate had.
- A platform that does not report its processor count failed in
  `fork()`; it now runs on one core with a warning.

## latents 1.1.9

CRAN release: 2026-11-01

Changes since the CRAN release 0.9.21.

### Refit a model made with 0.9.21 if

- its Gaussian indicators are recorded in small units (proportions,
  metres, rates). The variance floor and the EM stopping rule now do not
  depend on the units, and fits in small units can reach a much higher
  likelihood;
- its occasions are labelled `T1` … `T10`. They were ordered
  alphabetically; such labels are now refused, so give the order with
  `factor(levels = )`;
- it uses sampling weights with zeros. Units of weight zero now count
  for nothing;
- it has several group classes. The classes may now be numbered the
  other way round, with the same estimates;
- it is an EII, EEI or EEE model, which now defaults to
  `search = "emEM"` and can reach a higher maximum (`search = "kmeans"`
  gives the old fit);
- you compared models on ICL, AWE or CLC, which now use the entropy of
  the complete classification.

### New features

- `compare_models(..., test = "lrt")` tests each nested model against
  the one before it.
- `get_results(grid, "lmr")`: Vuong-Lo-Mendell-Rubin and adjusted
  Lo-Mendell-Rubin tests.
- `local_dependence = "item1:item2"` models a pair of indicators jointly
  within each class.
- `direct_effects = "y ~ z"` lets a covariate shift an indicator’s mean
  in every profile.
- `three_step(method = "ml")` for distal outcomes, and
  [`r3step()`](https://pak.dynasite.org/latents/reference/r3step.md) on
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fits.
- [`predict()`](https://rdrr.io/r/stats/predict.html) for growth
  mixtures.
- [`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md)
  reports estimation, class sizes, classification, local independence
  and information, one row per quantity.
- [`print()`](https://rdrr.io/r/base/print.html) says how many starts
  reached the best log likelihood.
- `cores` runs the starts of one fit, an enumeration or
  [`sensitivity()`](https://pak.dynasite.org/latents/reference/sensitivity.md)
  in parallel, with the same result as one core.
- New arguments: `scaling` (grand or within-person z-scores),
  `boundary = "exclude"` (set aside starts with a variance at its bound)
  and `drop_empty` (rows with no observed indicator).
- New and extended plots:
  [`plot_sequences()`](https://pak.dynasite.org/latents/reference/plot_sequences.md),
  [`plot_selection()`](https://pak.dynasite.org/latents/reference/plot_selection.md),
  more views in
  [`plot_profiles()`](https://pak.dynasite.org/latents/reference/plot_profiles.md),
  group-level views in
  [`plot_diagnostics()`](https://pak.dynasite.org/latents/reference/plot_diagnostics.md),
  and one plot per tree in
  [`plot_tree()`](https://pak.dynasite.org/latents/reference/plot_tree.md)
  (`combine = TRUE` for one panel).

### Bug fixes

- [`coef()`](https://rdrr.io/r/stats/coef.html) of some
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fits
  returned centred means.
- `sensitivity(fit, data = )` dropped every seed for single-level fits.
- Rows with no observed indicator were assigned a class and counted in
  the classification error and three-step estimates.
- `mixture_regression(common = "intercept")` had no effect; it is now
  refused.

## latents 0.9.21

CRAN release: 2026-10-16

- First release on CRAN.
