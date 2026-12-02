# Fit a latent class model that groups observations by their pattern of categorical responses

`lca()` fits a latent class model, which describes heterogeneity in
categorical response patterns through a specified number of latent
classes. Each class is characterized by the probabilities of the
response categories for each indicator, which describe how response
patterns differ between classes.

`lca()` estimates the class-specific response probabilities and class
proportions, together with posterior membership probabilities for each
observation. Indicators are assumed independent conditional on class
membership unless associations between selected indicators are
explicitly specified. The posterior probabilities describe uncertainty
in classification; an observation's assigned class is a summary of these
probabilities.

The model treats observations as independent. For observations nested
within groups, use
[`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md).
Ordinal and count indicators can also be fitted using the structured
measurement models described in
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md).

## Usage

``` r
lca(
  data,
  vars,
  n_classes,
  ...,
  known_class = NULL,
  invariance = c("measurement", "full", "none")
)
```

## Arguments

- data:

  A data frame with one row per observation.

- vars:

  Names of the discrete indicator columns. Numeric, integer, logical,
  character and factor columns are accepted, and every distinct value of
  a column is one category. Columns named in `ordinal` or `count`
  (through `...`) are modelled as such; the rest are categorical.

- n_classes:

  Number of classes; a positive integer.

- ...:

  Further arguments, passed through
  [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md)
  to
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md),
  which documents all of them. The ones used most often:

  - `missing`: `"error"` (default) stops when an indicator has a missing
    value; `"fiml"` keeps every row and uses the responses it has.

  - `ordinal`, `count`: indicators in `vars` modelled as ordered
    categories or as counts instead of as unordered categories.

  - `local_dependence`: pairs of indicators, written `"item1:item2"`,
    that stay associated within a class.

  - `n_starts` (default 10) and `seed`: the number of starts and the
    seed that makes them reproducible.

  - `min_probability`: the lower bound on a response probability
    (default `1e-10`).

  - `profile_covariates`: covariates that predict class membership.

  - `direct_effects`: covariates that act on an indicator within the
    classes, written `"indicator ~ covariate"`: the covariate moves the
    log odds of each category against the first by the same amount in
    every class (item bias), and `"responses"` reports the probabilities
    at covariate zero; `get_results(fit, "direct_effects")` has the
    effects. See *Direct effects on categorical indicators*.

  `id` and `n_group_classes` are not accepted (they belong to the
  two-level model), and neither is `n_profiles`: the number of classes
  is `n_classes`.

- known_class:

  `NULL` (default), or the name of a column of `data` holding an
  observed grouping without missing values: a class variable whose
  membership is known, Mplus's `KNOWNCLASS`. See *Known classes* in
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md), which
  applies here with response probabilities in place of means and
  variances.

- invariance:

  With `known_class`, what is equal across the known classes:
  `"measurement"` (default), the response probabilities; `"full"`, the
  class sizes too; `"none"`, nothing (a separate latent class model in
  every known class).

## Value

A fitted model of class `multilpa`, or `multilpa_covariates` when
`profile_covariates` is given, or `multilpa_known_class` with
`known_class`. The classes are numbered 1, 2, and so on in the `profile`
column of its tables.
[`get_results()`](https://pak.dynasite.org/latents/reference/get_results.md)
returns the tables by name, among them:

- `"responses"` (also `as.data.frame(fit)`): one row per class,
  indicator and category, with the response probability and its standard
  error;

- `"profile_probabilities"`: the proportion of each class;

- `"assignments"`: the data with each row's most likely class and its
  posterior probabilities;

- `"classification"` and `"entropy"`: how clearly the rows are
  classified;

- `"residuals"`: bivariate residuals, which show pairs of indicators the
  classes do not explain;

- `"information_criteria"` and `"starts"`.

The fit's `call` records the original `lca()` call.

## Conditions

Errors: `latents_bad_argument` when `id`, `n_group_classes` or
`n_profiles` is passed; `latents_bad_data` when a column is missing from
`data` or an indicator has missing values under `missing = "error"`;
`latents_bad_categorical` when `categorical` names a column not in
`vars`. Warnings: `latents_unidentified` when the model has more free
parameters than the table of response patterns has free cells,
`latents_unconverged` when the reported start did not converge, and
`latents_small_classes` when a class is nearly empty.
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
raises the others, and
[latents-conditions](https://pak.dynasite.org/latents/reference/latents-conditions.md)
lists them all.

## Direct effects on categorical indicators

`direct_effects = "u ~ z"` makes a covariate act on an item within the
classes, by the same amount in every class, so that what the covariate
explains is not read as a difference between the classes (differential
item functioning; Bandeen-Roche et al. 1997). For an item with
categories `1..C` (binary or nominal),
`log P(u = c | k, z) / P(u = 1 | k, z) = a_kc + b_c' z`: the first
category is the reference, with one effect per covariate and
non-reference category. Covariates are numeric and observed in every
row.

- A binary item's effect is the slope of `glm(u ~ z, family = binomial)`
  and of Mplus's `u ON z` for a `CATEGORICAL` item; Mplus's threshold is
  `tau_k = -a_k2`, the `threshold` column of `"responses"`. For an Mplus
  `NOMINAL` item, measured against its last category, `u#c ON z` is
  `b_c - b_C`.

- `"responses"` reports the probabilities at `z = 0`, as the profile
  means of a continuous indicator with a direct effect are at `z = 0`;
  posteriors, assignments, residuals and
  [`predict()`](https://rdrr.io/r/stats/predict.html) use each row's own
  covariate values. `"direct_effects"` has one row per effect with a
  `category` column, the category whose log odds against the first the
  effect moves.

- The effects combine with `profile_covariates` (Mplus User's Guide
  example 7.12), two-level fits, `missing = "fiml"` (an unobserved item
  contributes nothing), sampling weights, `local_dependence` between
  other items and continuous indicators; not with `time`, `prior`,
  `noise`, `fixed` or `start` (`latents_bad_argument`), and ordinal and
  count items take none.

- Each item's M-step is a weighted multinomial logistic regression with
  class intercepts and common slopes, solved by Newton steps that never
  lower the expected log likelihood. An effect beyond 20 logits per
  standard deviation of its covariate, or a class logit at the
  covariates' means beyond 15, is at the edge of the parameter space:
  the fit warns (`latents_extreme_coefficients`) and Wald inference is
  refused (`latents_boundary_fit`). A covariate whose zero lies so far
  from its values that the probabilities at zero underflow (a logit
  beyond 700) fails every start (`latents_all_starts_failed`); centre
  it.

Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J.
(1997). Latent variable regression for multiple discrete outcomes.
*Journal of the American Statistical Association*, 92, 1375-1386.

## See also

[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) for
continuous indicators;
[`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md)
for the two-level model;
[`enumerate_lca()`](https://pak.dynasite.org/latents/reference/enumerate_lca.md)
to compare numbers of classes.

## Examples

``` r
fit <- lca(student_esm, c("time_with_friends", "on_social_media",
                          "tv_video_games", "sports"),
           n_classes = 2, n_starts = 3, seed = 1)
fit
#> Latent class analysis: 2 classes
#> 2582 observations; 4 categorical indicators
#> Classes are labelled profile_1, profile_2, ... in every table.
#> Log likelihood: -4560.239231 | AIC: 9138.478 | BIC: 9191.185
#> Converged: TRUE | iterations: 69 | best log likelihood reached by 3 of 3 starts (3 converged)
#> 
#> Class sizes   profile_1 35.6% (919)   profile_2 64.4% (1663)
#> 
#> Response probabilities
#>          indicator category profile_1 profile_2
#>  time_with_friends       no     0.782     0.897
#>  time_with_friends      yes     0.218     0.103
#>    on_social_media       no     1.000     0.552
#>    on_social_media      yes     0.000     0.448
#>     tv_video_games       no     1.000     0.670
#>     tv_video_games      yes     0.000     0.330
#>             sports       no     0.902     0.943
#>             sports      yes     0.098     0.057
#> 
#> Thresholds and standard errors: get_results(x, "responses").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
get_results(fit, "profile_probabilities")
#>   group_class profile probability group_class_probability
#> 1           1       1   0.3557785                       1
#> 2           1       2   0.6442215                       1
plot(fit, what = "heatmap")


# The same classes early and late in the study, with sizes that may differ.
timing <- transform(student_esm, period = ifelse(day <= 3, "early", "late"))
periods <- lca(timing, c("time_with_friends", "on_social_media",
                         "tv_video_games", "sports"),
               n_classes = 2, known_class = "period", n_starts = 2, seed = 1)
get_results(periods, "profile_probabilities")
#>   known_class profile probability known_class_probability
#> 1       early       1   0.3333584               0.2606507
#> 2       early       2   0.6666416               0.2606507
#> 3        late       1   0.4453410               0.7393493
#> 4        late       2   0.5546590               0.7393493
```
