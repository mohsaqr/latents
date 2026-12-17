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
  invariance = c("measurement", "full", "none"),
  constraints = NULL,
  defaults = c("latents", "mplus")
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

  - `ordinal`, `count`, `censored`: indicators in `vars` modelled as
    ordered categories, as counts or as censored-normal values instead
    of as unordered categories, with `ordinal_model`, `link`,
    `count_model` and `censoring` as under
    [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md).

  - `local_dependence`: pairs of indicators, written `"item1:item2"`,
    that stay associated within a class; a named list,
    `list("item1:item2" = 1)`, keeps a pair associated in the classes it
    names only. See *Local dependence in chosen classes*.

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

- constraints:

  `NULL` (default), or a data frame of fixed and equal response
  probabilities, one row per probability: `class` (or `profile`),
  `indicator`, `category` (a label as in the `"responses"` table), and
  either `value`, the number the probability is fixed at, or `equal`, a
  label shared by probabilities held equal. See *Fixed and equal
  response probabilities*.

- defaults:

  Whose defaults fill in the arguments the call leaves out: `"latents"`
  (default) or `"mplus"` (Mplus 9.1: `missing = "fiml"`). An argument
  given in the call wins. See *Program defaults* in
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md);
  `get_results(fit, "defaults")` lists what the preset set.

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

- `"constraints"` (with `constraints` only): one row per constrained
  probability, `profile`, `indicator`, `category`, `constraint`
  (`"fixed"` or `"equal"`), `set`, `value` and the estimate
  `probability`;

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

## Clustered observations

`lca()` treats the rows as independent. For rows nested in clusters,
such as students in schools (Mplus `TYPE = COMPLEX`), fit the same model
with
[`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md),
`id` the cluster and `n_group_classes = 1`: its estimates and likelihood
are those of `lca()`, while
`parameter_inference(fit, vcov_type = "robust")` gives standard errors
clustered on `id` and `compare_models(test = "scaled_lrt")` scales the
likelihood-ratio test for the clustering.

## Fixed and equal response probabilities

`constraints` restricts chosen response probabilities, as Mplus does
with `@` and equality labels on thresholds (User's Guide example 7.13)
and Latent GOLD with `=` restrictions. A row with `value` fixes one
probability (between `min_probability` and one minus it: a practical
zero is `plogis(-15)`, Mplus's threshold of 15); rows sharing an `equal`
label are equal, across items, classes or categories
(`P(u = 0 | 2) = P(u = 1 | 1)` is example 7.13's `p2 = -p1`). Each
class's probabilities still sum to one, so a binary item's other
category follows a fixed one. Functions of parameters (Mplus's general
`MODEL CONSTRAINT`, ratios, inequalities) are not offered.

- Class numbers: the class a row names is the class of that number in
  every table. Every start begins on the constraints and fitting never
  renumbers classes;
  [`align_labels()`](https://pak.dynasite.org/latents/reference/align_labels.md),
  the bootstrap and seed sensitivity swap only classes the constraints
  treat alike.

- Estimation: the restrictions are linear in the probabilities, so the
  M-step is the exact maximum over an affine set: closed form for a
  fixed probability and for one probability equal across items or
  classes (the pooled proportion), Newton's method on the convex dual
  otherwise. The parameter count is the dimension of that set. Standard
  errors use the observed (or robust) information in it; a fixed or
  determined probability has none (`NA` in `"responses"`, named in the
  `fixed_by_constraints` attribute of
  [`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)),
  equal probabilities share one.

- `compare_models(constrained, free, test = "lrt")` tests the
  constraints; the second fit's constraints must hold in the first.

- Constraints take `missing`, weights and the start controls; not
  `known_class`, covariates, `direct_effects`, `local_dependence`,
  `fixed`, `prior`, `noise`, ordinal, count or continuous indicators
  (`latents_bad_argument`). A table that is malformed, names an unknown
  class, indicator or category, fixes a value out of range, names a
  probability twice, has a set of one, or cannot be met by any
  probabilities is refused with `latents_bad_constraints`.

Compared with Mplus example 7.13 (log likelihood -2208.165, 5
parameters), Latent GOLD 6.1 and the Mplus Demo on a nominal item
(`equivalence/mplus-ug-constraints`).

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

## Local dependence in chosen classes

`local_dependence = list("u2:u3" = 1)` gives the two items a free joint
distribution in class 1 and keeps them independent in the other classes:
Mplus's `u2 WITH u3` under `%c#1%` (User's Guide example 7.16,
`PARAMETERIZATION = RESCOVARIANCES`, the same model) and Latent GOLD's
association restricted to chosen clusters. Each value lists the classes
in which its pair is dependent (`1:2`, every class of two, is `"u2:u3"`
exactly; an empty [`integer()`](https://rdrr.io/r/base/integer.html), no
class, is the model without the dependence). Several pairs are named in
one list.

- The class numbers are the fit's own: the restriction is part of the
  model, so the class in which the pair is free is class 1 of every
  start and of the reported fit (`profile_1` in the tables). Which group
  of respondents it describes is whatever the maximum finds; a different
  choice of class is a different model, compared on its log likelihood.
  [`align_labels()`](https://pak.dynasite.org/latents/reference/align_labels.md)
  renumbers the restriction with the classes.

- In the other classes the pair's probabilities in `"responses"` are the
  products of its two items' probabilities, and the `ratio` column of
  `get_results(fit, "local_dependence")` is 1 there. Each such class has
  `(C1 - 1)(C2 - 1)` parameters fewer, `C1` and `C2` the items'
  categories.

- Wald inference charts the pair log-linearly: its coordinates on the
  unconstrained scale are the items' logits against their last
  categories (`response_logit`) and the log odds ratios
  (`response_association`), held at zero where the items are
  independent; Mplus's WITH estimate is that log odds ratio. The
  bootstrap of
  [`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md),
  [`bootstrap_lrt()`](https://pak.dynasite.org/latents/reference/bootstrap_lrt.md)
  and seed sensitivity refuse such a fit
  (`latents_unsupported_inference`).

- Only categorical pairs; not combined with membership covariates or
  `fixed`. A class beyond `n_classes`, a value that is not distinct
  whole numbers, or a continuous pair raises `latents_bad_argument`.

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

# Two items associated in class 1 only, independent in class 2.
paired <- lca(student_esm, c("time_with_friends", "on_social_media",
                             "tv_video_games", "sports"), n_classes = 2,
              local_dependence = list("on_social_media:tv_video_games" = 1),
              n_starts = 2, seed = 1)
get_results(paired, "local_dependence")
#>                             pair        kind profile          item_1 category_1
#> 1 on_social_media:tv_video_games categorical       1 on_social_media         no
#> 2 on_social_media:tv_video_games categorical       1 on_social_media         no
#> 3 on_social_media:tv_video_games categorical       1 on_social_media        yes
#> 4 on_social_media:tv_video_games categorical       1 on_social_media        yes
#> 5 on_social_media:tv_video_games categorical       2 on_social_media         no
#> 6 on_social_media:tv_video_games categorical       2 on_social_media         no
#> 7 on_social_media:tv_video_games categorical       2 on_social_media        yes
#> 8 on_social_media:tv_video_games categorical       2 on_social_media        yes
#>           item_2 category_2  probability independent        ratio covariance
#> 1 tv_video_games         no 9.114028e-01 0.848056042 1.074696e+00         NA
#> 2 tv_video_games        yes 1.909173e-02 0.082438445 2.315877e-01         NA
#> 3 tv_video_games         no 8.625166e-07 0.063347576 1.361562e-05         NA
#> 4 tv_video_games        yes 6.950465e-02 0.006157937 1.128700e+01         NA
#> 5 tv_video_games         no 4.395359e-01 0.439535919 1.000000e+00         NA
#> 6 tv_video_games        yes 1.651351e-01 0.165135097 1.000000e+00         NA
#> 7 tv_video_games         no 2.873650e-01 0.287365003 1.000000e+00         NA
#> 8 tv_video_games        yes 1.079640e-01 0.107963981 1.000000e+00         NA
#>   correlation
#> 1          NA
#> 2          NA
#> 3          NA
#> 4          NA
#> 5          NA
#> 6          NA
#> 7          NA
#> 8          NA

# Class 1 never uses social media (a practical zero), and time with friends
# is as likely in both classes; tested against the free model.
rules <- data.frame(class = c(1, 1, 2),
                    indicator = c("on_social_media", "time_with_friends",
                                  "time_with_friends"),
                    category = "yes", value = c(plogis(-15), NA, NA),
                    equal = c(NA, "friends", "friends"))
constrained <- lca(student_esm, c("time_with_friends", "on_social_media",
                                  "tv_video_games", "sports"),
                   n_classes = 2, constraints = rules, n_starts = 3, seed = 1)
get_results(constrained, "constraints")
#>   profile         indicator category constraint     set        value
#> 1       1   on_social_media      yes      fixed    <NA> 3.059022e-07
#> 2       1 time_with_friends      yes      equal friends           NA
#> 3       2 time_with_friends      yes      equal friends           NA
#>    probability
#> 1 3.059022e-07
#> 2 1.436871e-01
#> 3 1.436871e-01
compare_models(constrained, fit, test = "lrt")
#> Warning: fit has a parameter at a numerical bound: a boundary can make the chi-square reference of the likelihood-ratio test inaccurate.
#> Model comparison
#> 
#> Model        Classes  k    LogLik      BIC  ΔBIC  Weight       ICL  Entropy  Min AvePP  < 0.8     LR  df      p
#> -----------  -------  -  --------  -------  ----  ------  --------  -------  ---------  -----  -----  --  -----
#> constrained        2  7  -4572.62  9200.24  9.06   0.011  11426.08     0.38       0.67      1                  
#> fit                2  9  -4560.24  9191.19  0.00   0.989  11216.46     0.43       0.60      1  24.77   2  <.001
```
