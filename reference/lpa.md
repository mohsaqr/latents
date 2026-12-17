# Fit a latent profile model that groups observations by their pattern on continuous indicators

`lpa()` fits a latent profile model, which describes heterogeneity in
continuous indicators through a specified number of latent profiles.
Each profile represents a pattern of indicator means and within-profile
variation, estimated as a finite mixture of multivariate normal
distributions.

By default, indicators are independent within profiles and their
variances differ across profiles. Alternative covariance structures
allow associations between indicators within profiles and equality
constraints across profiles. The fitted model provides profile means,
variances, proportions, and posterior membership probabilities for each
observation, together with model-fit and classification summaries.

The model treats observations as independent. For observations nested
within groups, use
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md).
Additional measurement options support mixed continuous and discrete
indicators.

## Usage

``` r
lpa(
  data,
  vars,
  n_profiles,
  ...,
  known_class = NULL,
  invariance = c("measurement", "full", "means", "none"),
  defaults = c("latents", "mplus")
)
```

## Arguments

- data:

  A data frame with one row per observation.

- vars:

  Names of the indicator columns. Numeric columns are continuous
  indicators; categorical ones are named in `categorical`.

- n_profiles:

  Number of profiles; a positive integer.

- ...:

  Further arguments, passed to
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md),
  which documents all of them. The ones used most often:

  - `variance_model`: `"varying"` (default) gives each profile its own
    variances; `"equal"` gives all profiles the same variances.

  - `covariance_model`: `"diagonal"` (default) treats the indicators as
    uncorrelated within a profile; `"full"` estimates their
    within-profile covariances.

  - `model`: the covariance structure as one of mclust's fourteen codes
    (`"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`,
    `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`),
    instead of `variance_model` and `covariance_model`. The default
    structure is `"VVI"`.

  - `missing`: `"error"` (default) stops when an indicator has a missing
    value; `"fiml"` keeps every row and uses the values it has.

  - `categorical`, `ordinal`, `count`, `censored`: indicators in `vars`
    that are not continuous; `count_model` (Poisson, negative binomial,
    zero-inflated), `censoring` (`"below"`, `"above"`, `"both"`) and
    `ordinal_model` / `link` (adjacent-category, or cumulative logit or
    probit) choose their models.

  - `n_starts` (default 10) and `seed`: the number of starts and the
    seed that makes them reproducible.

  - `boundary`: `"allow"` (default) or `"exclude"`, whether a solution
    with a variance at its lower bound may be reported.

  - `prior`, `noise` and `profile_covariates`: a prior on the Gaussian
    parameters, a noise component for outliers, and covariates that
    predict profile membership.

  - `direct_effects`: covariates that act on an indicator within the
    profiles, written `"indicator ~ covariate"`, shifting a continuous
    indicator's mean (or a categorical indicator's log odds) by the same
    amount in every profile.
    [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
    documents the argument and
    [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) the
    model on categorical indicators.

  `id` and `n_group_classes` are not accepted: they belong to the
  two-level model.

- known_class:

  `NULL` (default), or the name of a column of `data` holding an
  observed grouping (gender, country, cohort) without missing values: a
  class variable whose membership is known, Mplus's `KNOWNCLASS`. Its
  values are the known classes. See *Known classes*.

- invariance:

  With `known_class`, what is equal across the known classes:

  - `"measurement"` (default): the profile means and variances, so the
    profiles are the same in every known class and only their sizes
    differ;

  - `"full"`: the profile sizes too;

  - `"means"`: the profile means only; the variances (covariances) and
    sizes differ (a diagonal structure only);

  - `"none"`: nothing, a separate mixture in every known class.

- defaults:

  Whose defaults fill in the arguments the call leaves out: `"latents"`
  (default), the package's own, or `"mplus"`, those of Mplus 9.1. An
  argument given in the call always wins. See *Program defaults*.

## Value

A fitted model of class `multilpa`, or `multilpa_covariates` when
`profile_covariates` is given, or `multilpa_known_class` with
`known_class`. Printing it shows the log likelihood, convergence,
profile sizes and profile means;
[`summary()`](https://rdrr.io/r/base/summary.html) prints every table.
[`get_results()`](https://pak.dynasite.org/latents/reference/get_results.md)
returns the tables by name, among them:

- `"profiles"` (also `as.data.frame(fit)`): one row per profile and
  indicator, with the mean, variance and their standard errors;

- `"profile_probabilities"`: the proportion of each profile;

- `"assignments"`: the data with each row's most likely profile and its
  posterior probabilities;

- `"classification"` and `"entropy"`: how clearly the rows are
  classified;

- `"information_criteria"`: the log likelihood, AIC, BIC and related
  criteria;

- `"starts"`: the log likelihood and convergence of every start.

`get_results(fit, "all")` returns every table. The fit's `call` records
the original `lpa()` call.

## Conditions

Errors: `latents_bad_argument` when `id` or `n_group_classes` is passed
or an argument has a value that is not accepted; `latents_bad_data` when
a column is missing from `data` or an indicator has missing values under
`missing = "error"`; `latents_unidentified` when there are more profiles
than distinct rows. Warnings: `latents_unconverged` when the reported
start did not converge, `latents_boundary` when a variance is at its
lower bound, and `latents_small_classes` when a profile is nearly empty.
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
raises the others, and
[latents-conditions](https://pak.dynasite.org/latents/reference/latents-conditions.md)
lists them all.

## Clustered observations

`lpa()` treats the rows as independent. For rows nested in clusters,
such as students in schools (Mplus `TYPE = COMPLEX`), fit the same model
with
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md),
`id` the cluster and `n_group_classes = 1`: its estimates and likelihood
are those of `lpa()`, while
`parameter_inference(fit, vcov_type = "robust")` gives standard errors
clustered on `id` and `compare_models(test = "scaled_lrt")` scales the
likelihood-ratio test for the clustering.

## Known classes

With `known_class` the model has two class variables, the observed one
and the profiles: a multiple-group mixture. Its likelihood is
`prod_i P(g_i) sum_k P(k | g_i) f(y_i | k, g_i)`, with `P(g)` the
observed proportions; as in Mplus, the log likelihood includes their
multinomial term and the parameter count their `G - 1` proportions, so
both equal Mplus's. The levels are nested (`"full"` within
`"measurement"` within `"means"` within `"none"`), and
`compare_models(..., test = "lrt")` tests one against the next, the
likelihood-ratio test of measurement invariance. Every table has a
`known_class` column; under `"none"` the profiles are numbered
separately in each known class. `"known_classes"` lists the known
classes and their sizes, and
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
gives Wald standard errors (`known_class` is `NA` for a parameter shared
by every known class).

`known_class` takes the structure arguments, `missing`, `categorical`,
the start and convergence controls; `ordinal` and `count` only under
`"none"`. Covariates, weights, `prior`, `noise`, `start`, `fixed`,
`local_dependence`, `direct_effects`, centring and scaling are refused
(`latents_bad_argument`), as are a column with missing values or a
single value (`latents_bad_data`).
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html)
([known-class-coefficients](https://pak.dynasite.org/latents/reference/known-class-coefficients.md))
agree with
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md);
[`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md)
reports classification and local independence in every known class and
over all units;
[`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md)
names the profiles except under `"none"`;
[`three_step()`](https://pak.dynasite.org/latents/reference/three_step.md)
and [`r3step()`](https://pak.dynasite.org/latents/reference/r3step.md)
take it except under `"none"`, with the classification errors pooled
over the known classes.
[`enumerate_lpa()`](https://pak.dynasite.org/latents/reference/enumerate_lpa.md),
[`bootstrap_lrt()`](https://pak.dynasite.org/latents/reference/bootstrap_lrt.md),
[`sensitivity()`](https://pak.dynasite.org/latents/reference/sensitivity.md)
and the bootstrap of
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
refuse the fit, saying why;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
profile means in every known class.

## Program defaults

`defaults` sets other arguments to the values another program uses when
its user leaves them out, so that the fit is the model that program fits
by default (the model, not every digit it prints). It is the same as
writing those arguments in the call, and an argument the call gives wins
(for `variance_model`, also `model`, `volume`, `shape` or
`orientation`). [`print()`](https://rdrr.io/r/base/print.html) names the
preset, and `get_results(fit, "defaults")` has one row per argument it
sets: `preset`, `program`, `argument`, `value` and `applied` (`FALSE`
where the call's own argument won).
[`update()`](https://rdrr.io/r/stats/update.html) keeps the preset, the
bootstrap,
[`bootstrap_lrt()`](https://pak.dynasite.org/latents/reference/bootstrap_lrt.md)
and
[`sensitivity()`](https://pak.dynasite.org/latents/reference/sensitivity.md)
refit the same model, and
[`enumerate_lpa()`](https://pak.dynasite.org/latents/reference/enumerate_lpa.md)
and
[`enumerate_lca()`](https://pak.dynasite.org/latents/reference/enumerate_lca.md)
take `defaults` for every candidate.

- `"mplus"` (Mplus 9.1, `TYPE = MIXTURE`): `variance_model = "equal"`,
  variances equal across the profiles and covariances zero, and
  `missing = "fiml"`, every row with an observed indicator. In
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md)
  `missing = "fiml"` only, as Mplus's latent class model is latents'
  own; growth mixtures are in
  [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md).

- Latent GOLD 6.1 has no preset: its Cluster model (profile-specific
  variances, local independence) is latents' own, and its Bayes
  constants of 1, which make its estimates posterior modes, have no
  argument here (set them to 0 in Latent GOLD to compare).

- The preset does not cover the standard errors (Mplus's MLR errors are
  `vcov_type = "robust"` without the factor n/(n - 1)), the entropy
  (latents' is Mplus's; Latent GOLD's entropy R-squared divides by the
  entropy of the class sizes), the reference class of covariate tables
  (the last class in latents and Mplus, effect coding in Latent GOLD),
  the random starts and convergence criteria (they decide whether the
  maximum is found, not which model has it), or ordinal and count
  indicators, which are fitted as latents fits them.

Compared in `equivalence/presets` with default runs of the Mplus Demo
9.1.1 and Latent GOLD 6.1 on the User's Guide examples 7.9, 7.3 and 8.1,
with and without missing values: the log likelihood, parameter count,
estimates and standard errors agree. Latent GOLD's default
(posterior-mode) run of example 7.9 has a log likelihood 0.002 lower.

## See also

[`lca()`](https://pak.dynasite.org/latents/reference/lca.md) for
categorical indicators;
[`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
for the two-level model;
[`enumerate_lpa()`](https://pak.dynasite.org/latents/reference/enumerate_lpa.md)
to compare numbers of profiles.

## Examples

``` r
fit <- lpa(srl, c("cognitive_strategies", "intrinsic_value",
                  "self_efficacy", "self_regulation", "test_anxiety"),
           n_profiles = 2, variance_model = "equal",
           covariance_model = "full", n_starts = 3, seed = 1)
fit
#> Latent profile analysis: 2 profiles
#> 300 observations; equal full residual covariance (EEE)
#> Log likelihood: -600.924999 | AIC: 1253.850 | BIC: 1350.148
#> Converged: TRUE | iterations: 18 | best log likelihood reached by 3 of 3 starts (3 converged; emEM: 15 screened)
#> Smallest standardized Gaussian eigenvalue: 0.1025 (profiles, profile_1); Gaussian mass: 93.07; weight effective n: 111.8.
#> 
#> Class sizes   profile_1 31.0% (93)   profile_2 69.0% (207)
#> 
#> Means
#>             indicator profile_1 profile_2
#>  cognitive_strategies     5.215     5.928
#>       intrinsic_value     5.516     6.386
#>         self_efficacy     5.392     6.167
#>       self_regulation     5.108     5.740
#>          test_anxiety     3.845     3.635
#> 
#> Variances and standard errors: get_results(x, "profiles").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
get_results(fit, "profile_probabilities")
#>   group_class profile probability group_class_probability
#> 1           1       1   0.3102479                       1
#> 2           1       2   0.6897521                       1
plot(fit, what = "raincloud")


# Profiles in two known classes: equal measurement, then equal means only.
scores <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
vars <- c("cognitive_strategies", "self_efficacy", "test_anxiety")
same <- lpa(scores, vars, n_profiles = 2, model = "EEI",
            known_class = "half", n_starts = 2, seed = 1)
means <- lpa(scores, vars, n_profiles = 2, model = "EEI",
             known_class = "half", invariance = "means", n_starts = 2,
             seed = 1)
get_results(same, "profile_probabilities")
#>   known_class profile probability known_class_probability
#> 1        high       1  0.04752693               0.5366667
#> 2        high       2  0.95247307               0.5366667
#> 3         low       1  0.95271009               0.4633333
#> 4         low       2  0.04728991               0.4633333
compare_models(same, means, test = "lrt")
#> Model comparison, known classes
#> 
#> Model  Invariance    k   LogLik      BIC  ΔBIC  Weight  Entropy     LR  df      p
#> -----  -----------  --  -------  -------  ----  ------  -------  -----  --  -----
#> same   measurement  12  -794.58  1657.61  6.71   0.034     0.89                  
#> means  means        15  -782.67  1650.90  0.00   0.966     0.93  23.82   3  <.001

# The model Mplus fits by default: variances equal across the profiles.
mplus <- lpa(srl, vars, n_profiles = 2, defaults = "mplus", n_starts = 2,
             seed = 1)
get_results(mplus, "defaults")
#>   preset   program       argument value applied
#> 1  mplus Mplus 9.1 variance_model equal    TRUE
#> 2  mplus Mplus 9.1        missing  fiml    TRUE
```
