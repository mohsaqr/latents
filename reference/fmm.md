# Fit a factor mixture model, a latent profile model whose indicators share common factors within each profile

`fmm()` fits a factor mixture model for continuous indicators: a latent
profile model in which, within each profile, the indicators are
explained by a small number of common factors and their own unique
variances. Each profile has its own indicator means; the factor loadings
and the unique variances are either equal across the profiles or free in
each, the four mixtures of factor analysers of McNicholas and Murphy
(2008). The fitted model gives profile means, proportions and posterior
membership, the loadings and unique variances, and the covariance they
imply in every profile. With `intercepts = "equal"` the profiles share
their intercepts and differ in their factor means, and
`factor_variances` sets the factor variances to zero, equal or varying
across profiles: the factor mixture models (Lubke & Muthen, 2005) FMM-1
to FMM-4 of Clark et al. (2013), and FMM-2E, their FMM-2 with factor
covariances equal across profiles.

Within profile `k` the indicators are normal with mean `mu_k` and
covariance `Lambda_k Lambda_k' + Psi_k`, with `n_factors` factors of
mean zero and variance one, `Lambda_k` the loadings and `Psi_k` the
diagonal matrix of unique variances. With no factors this is the latent
profile model of
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) with a
diagonal covariance; with one profile it is the maximum likelihood
factor analysis of
[`stats::factanal()`](https://rdrr.io/r/stats/factanal.html). In the
models of Clark et al. the factors have mean `alpha_k` and covariance
`Phi_k`, so that `mu_k = nu_k + Lambda_k alpha_k` and the covariance is
`Lambda_k Phi_k Lambda_k' + Psi_k`, with `nu_k` the intercepts.

## Usage

``` r
fmm(
  data,
  vars,
  n_profiles = 2,
  n_factors = 1,
  loadings = c("equal", "varying"),
  variance_model = c("equal", "varying"),
  intercepts = c("varying", "equal"),
  factor_variances = c("equal", "varying", "zero"),
  ...
)
```

## Arguments

- data:

  A data frame with one row per observation.

- vars:

  Names of the indicator columns, all numeric.

- n_profiles:

  Number of profiles; a positive integer.

- n_factors:

  Number of factors within each profile; a positive integer below the
  number of indicators small enough for the factor model to be
  identified (the Ledermann bound, `(d - q)^2 >= d + q` for `d`
  indicators and `q` factors; latent class factor analysis, FMM-1, is
  identified by the differences between the profile means instead, and
  needs more profiles than factors). Or a confirmatory model: a list
  with one element per factor, the names of its indicators, named by the
  factor
  (`list(cognition = c("a", "b", "c"), motivation = c("d", "e", "f"))`);
  an indicator may load on more than one factor. See *Rotation*.

- loadings:

  `"equal"` (default), the same loadings in every profile, or
  `"varying"`, each profile its own.

- variance_model:

  `"equal"` (default), the same unique variances in every profile, or
  `"varying"`, each profile its own.

- intercepts:

  `"varying"` (default), each profile its own indicator means and factor
  means of zero, or `"equal"`, the same intercepts in every profile and
  the profiles' factor means free, the first profile's zero. Equal
  intercepts need equal loadings.

- factor_variances:

  `"equal"` (default), `"varying"` or `"zero"`: the factor variances and
  covariances are the same in every profile, free in each, or zero
  (latent class factor analysis, which needs `intercepts = "equal"`).
  See *Models*.

- ...:

  Fitting controls shared with
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) and
  documented in
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md):
  `n_starts` (default 30), `seed`, `max_iter`, `tol`, `min_variance`
  (the lower bound on every unique and factor variance), `missing`,
  `weights`, `search` (default `"emEM"`), `n_screen`, `screen_iter`,
  `select_start` (default `"converged"`), `boundary` (default
  `"exclude"`), `acceleration` and `cores`. Other arguments are refused.
  The reported start is the best among the converged starts with no
  variance at its bound: with variances that differ across profiles the
  likelihood is unbounded at degenerate solutions (a profile of a few
  rows), which random starts reach and which are not estimates. Factor
  mixture likelihoods have many local maxima; the default search found
  the best regular maximum in most but not all comparisons with Latent
  GOLD, so refit a model that will be reported with `n_starts = 100` and
  check that the best log likelihood is replicated
  (`get_results(fit, "starts")`).

## Value

A fitted model of class `multilpa`, which every verb for an
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) fit takes.
Printing it shows the log likelihood, convergence, profile sizes and
profile means.
[`get_results()`](https://pak.dynasite.org/latents/reference/get_results.md)
returns the tables by name, those of an
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) fit with a
full covariance and more:

- `"loadings"`: one row per profile, indicator and factor (`profile`,
  `indicator`, `factor`, `loading`, `standard_error`), in the form
  *Rotation* describes;

- `"unique_variances"`: one row per profile and indicator (`profile`,
  `indicator`, `unique_variance`, `standard_error`);

- for the models of Clark et al. (all but the four mixtures of factor
  analysers), `"intercepts"`, one row per profile and indicator
  (`profile`, `indicator`, `intercept`, `standard_error`);
  `"factor_means"`, one row per profile and factor (`profile`, `factor`,
  `mean`, `standard_error`); and `"factor_covariances"`, one row per
  profile and pair of factors (`profile`, `factor`, `with`,
  `covariance`, `standard_error`), a variance where `factor` and `with`
  are the same;

- `"profiles"` and `"covariances"`: the profile means and the
  covariances the model implies;

- `"profile_probabilities"`, `"assignments"`, `"classification"`,
  `"information_criteria"` and `"starts"`, as for
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md).

The factor tables take `vcov_type`, `"observed"` or `"robust"` for
sandwich (MLR) standard errors; omitted, it is
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)'s
default (robust for a fit with `weights`). A fixed value (a reference
loading, the first profile's factor means) has none.

The covariance structure is recorded as a code followed by the number of
factors. A mixture of factor analysers has pgmm's code for the loadings
and unique variances (`C` equal, `U` varying, then `U` for a diagonal
`Psi`): `"CUU-2"` is equal loadings, unique variances varying across
profiles and two factors. A model of Clark et al. has its number, with
`R` when the unique variances vary: `"FMM2-1"`, `"FMM2E-1"`,
`"FMM4R-2"`. The number of parameters of a mixture of factor analysers
is McNicholas and Murphy's: `d q - q (q - 1) / 2` per loading matrix and
`d` per set of unique variances, besides the means and the profile
proportions; a model of Clark et al. counts its free loadings,
intercepts, factor means and factor covariances as Mplus does.

## Models

Clark et al.'s (2013) four models, from latent class factor analysis to
measurement non-invariance, with unique variances equal
(`variance_model` `"varying"` gives each with profile-specific unique
variances, the code suffixed `R`), and FMM-2E, Clark et al.'s FMM-2 with
the factor covariances equal across profiles, a restriction they do not
number:

|        |              |                    |             |              |
|--------|--------------|--------------------|-------------|--------------|
| Model  | `intercepts` | `factor_variances` | `loadings`  | Factor means |
| FMM-1  | `"equal"`    | `"zero"`           | `"equal"`   | free         |
| FMM-2  | `"equal"`    | `"varying"`        | `"equal"`   | free         |
| FMM-3  | `"varying"`  | `"varying"`        | `"equal"`   | zero         |
| FMM-4  | `"varying"`  | `"varying"`        | `"varying"` | zero         |
| FMM-2E | `"equal"`    | `"equal"`          | `"equal"`   | free         |

With intercepts varying and factor variances equal (the defaults) the
model is a mixture of factor analysers. With loadings varying each
profile's loadings carry the scale of its factors, so factor variances
`"equal"` and `"varying"` are the same model (FMM-4 is the mixture of
factor analysers UCU), reported in the two parameterizations *Rotation*
describes. Combinations that define no model are refused: equal
intercepts with varying loadings (the factor means would not be on one
scale), and factor variances of zero with varying intercepts (the
factors would explain nothing; that is
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md)). Latent
class factor analysis needs at least one more profile than factors.

## Rotation

Loadings are identified only up to a rotation of the factors. A mixture
of factor analysers (intercepts varying, factor variances equal) has
factors of variance one, and its loadings are reported, and their
standard errors computed, in one canonical form: the first indicator
loads on the first factor only, the second on the first two, and so on
(zeros above the diagonal), and each factor's sign makes its loadings
sum to a positive number. Equal loadings share one canonical form. The
models of Clark et al. are reported in theirs and Mplus's: the first
loading of each factor is one and the factor variances are estimated;
with two or more factors, indicator `j` loads one on factor `j` and zero
on the other first `n_factors` factors, an exploratory solution with
correlated factors. The order of `vars` therefore decides the rotation
when there are two or more factors. The implied covariances, the
likelihood and the profiles do not depend on it, but convergence does:
put a good indicator of each factor first, since reference indicators of
one factor make the factors nearly collinear and the EM algorithm very
slow; `fmm()` warns when they are.

A confirmatory model (`n_factors` a list) has no rotation: every loading
outside the list is zero. A mixture of factor analysers then has
uncorrelated factors of variance one, every listed loading free and each
factor's sign making its loadings sum to a positive number. A model of
Clark et al. has correlated factors, each identified by its first listed
indicator, its reference, which loads one on its factor and on no other.
Each factor needs two indicators, the references must differ, and with
two or more factors each factor needs at least `n_factors - 1`
indicators that do not load on it.

## Estimation

The EM algorithm of the profile models, accelerated by SQUAREM. For a
mixture of factor analysers the M-step takes alternating conditional
maximization cycles for the loadings and unique variances (Ghahramani &
Hinton, 1997; McNicholas & Murphy, 2008). For the models of Clark et al.
it is an expectation-conditional maximization (Meng & Rubin, 1993): the
intercepts and factor means by generalized least squares, then the
loadings, unique variances and factor variances from the expected factor
scores; every cycle raises the likelihood. Unique variances, and the
eigenvalues of the factor covariances, are bounded below by
`min_variance`; a variance on its bound (a Heywood case) is reported by
a `latents_boundary` warning. Mixtures with profile-specific unique
variances or loadings have spurious maxima with a small profile of
nearly collinear rows; check `get_results(fit, "profile_probabilities")`
and the starts. With two or more starts and profiles, the last start
begins from the profiles of
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) with a full
covariance (`"EEE"`, or `"VVV"` when the model's covariances differ
across profiles), which reaches maxima the k-means starts can miss; the
starts table names it `"lpa"` under the emEM search.

Standard errors are Wald errors from the observed information
([`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md),
`vcov_type = "robust"` for sandwich errors and the MLR scaling
correction) in the free loadings, log unique variances, intercepts,
factor means and factor covariances. The bootstrap
(`parameter_inference(fit, method = "bootstrap")`),
[`bootstrap_lrt()`](https://pak.dynasite.org/latents/reference/bootstrap_lrt.md)
and
[`sensitivity()`](https://pak.dynasite.org/latents/reference/sensitivity.md)
refit the model by `fmm()` with its own arguments.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
profile means and the loadings;
[`enumerate_fmm()`](https://pak.dynasite.org/latents/reference/enumerate_fmm.md)
compares numbers of profiles and factor structures.

## Conditions

Errors: `latents_bad_argument` for an argument outside its range, a
non-numeric indicator, `n_factors` not below the number of indicators, a
control `fmm()` does not take, or a combination of `intercepts`,
`loadings` and `factor_variances` that defines no model (see *Models*);
`latents_unidentified` for a number of factors above the Ledermann
bound, latent class factor analysis with too few profiles, or a list in
`n_factors` that identifies no model (see *Rotation*);
`latents_bad_argument` also for a list naming a column not in `vars` or
one factor twice. Warnings: `latents_collinear_references` when the
reference indicators of an exploratory model of Clark et al. define
factors that correlate beyond 0.95. The fitting conditions are those of
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md).

## References

Clark, S. L., Muthen, B., Kaprio, J., D'Onofrio, B. M., Viken, R., &
Rose, R. J. (2013). Models and strategies for factor mixture analysis:
An example concerning the structure underlying psychological disorders.
*Structural Equation Modeling, 20*, 681-703.

Ghahramani, Z., & Hinton, G. E. (1997). *The EM algorithm for mixtures
of factor analyzers* (Technical Report CRG-TR-96-1). University of
Toronto.

Lubke, G. H., & Muthen, B. (2005). Investigating population
heterogeneity with factor mixture models. *Psychological Methods, 10*,
21-39.

Lubke, G. H., & Muthen, B. O. (2007). Performance of factor mixture
models as a function of model size, covariate effects, and
class-specific parameters. *Structural Equation Modeling, 14*, 26-47.

McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.

McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
models. *Statistics and Computing, 18*, 285-296.

Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via
the ECM algorithm: A general framework. *Biometrika, 80*, 267-278.

## See also

[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) for
profiles without factors;
[`enumerate_fmm()`](https://pak.dynasite.org/latents/reference/enumerate_fmm.md)
to compare numbers of profiles and factor structures.

## Examples

``` r
set.seed(1)
srl_vars <- c("cognitive_strategies", "intrinsic_value", "self_efficacy",
              "self_regulation", "test_anxiety")
# Five starts keep the example short; the default is 30.
fit <- fmm(srl, srl_vars, n_profiles = 2, n_factors = 1,
           variance_model = "varying", n_starts = 5)
fit
#> Mixture of factor analysers: 2 profiles, 1 factor
#> 300 observations; loadings equal and unique variances varying across profiles (CUU-1)
#> Log likelihood: -604.421793 | AIC: 1260.844 | BIC: 1357.142
#> Converged: TRUE | iterations: 28 | best log likelihood reached by 5 of 5 starts (5 converged; emEM: 25 screened)
#> Smallest standardized Gaussian eigenvalue: 0.08964 (profiles, profile_2); Gaussian mass: 127.7; weight effective n: 160.2.
#> 
#> Class sizes   profile_1 57.4% (172)   profile_2 42.6% (128)
#> 
#> Means
#>             indicator profile_1 profile_2
#>  cognitive_strategies     5.510     5.973
#>       intrinsic_value     5.943     6.350
#>         self_efficacy     5.699     6.233
#>       self_regulation     5.491     5.616
#>          test_anxiety     3.503     3.965
#> 
#> Variances and standard errors: get_results(x, "profiles").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
get_results(fit, "loadings")
#>    profile            indicator   factor    loading standard_error
#> 1        1 cognitive_strategies factor_1  0.4565420     0.03036321
#> 2        1      intrinsic_value factor_1  0.4263218     0.02968406
#> 3        1        self_efficacy factor_1  0.4456761     0.03502980
#> 4        1      self_regulation factor_1  0.4718115     0.02220142
#> 5        1         test_anxiety factor_1 -0.2197795     0.03427613
#> 6        2 cognitive_strategies factor_1  0.4565420     0.03036321
#> 7        2      intrinsic_value factor_1  0.4263218     0.02968406
#> 8        2        self_efficacy factor_1  0.4456761     0.03502980
#> 9        2      self_regulation factor_1  0.4718115     0.02220142
#> 10       2         test_anxiety factor_1 -0.2197795     0.03427613
get_results(fit, "unique_variances")
#>    profile            indicator unique_variance standard_error
#> 1        1 cognitive_strategies      0.03593469    0.006051365
#> 2        1      intrinsic_value      0.06038772    0.008440093
#> 3        1        self_efficacy      0.06849396    0.011497543
#> 4        1      self_regulation      0.02206383    0.006656541
#> 5        1         test_anxiety      0.19615364    0.026430079
#> 6        2 cognitive_strategies      0.02445880    0.005715028
#> 7        2      intrinsic_value      0.03409849    0.006285683
#> 8        2        self_efficacy      0.08483508    0.014105766
#> 9        2      self_regulation      0.02453497    0.006065532
#> 10       2         test_anxiety      0.46970080    0.076159946

# \donttest{
# FMM-2: equal intercepts, profiles differing in factor mean and variance
fmm2 <- fmm(srl, srl_vars, n_profiles = 2, n_factors = 1,
            intercepts = "equal", factor_variances = "varying", n_starts = 5)
fmm2
#> Factor mixture model FMM-2 (Clark et al., 2013): 2 profiles, 1 factor
#> 300 observations; intercepts equal, loadings equal, factor variances varying and unique variances equal across profiles (FMM2-1)
#> Log likelihood: -633.412013 | AIC: 1302.824 | BIC: 1369.492
#> Converged: TRUE | iterations: 43 | best log likelihood reached by 5 of 5 starts (5 converged; emEM: 25 screened)
#> Smallest standardized Gaussian eigenvalue: 0.1273 (profiles, profile_1); Gaussian mass: 88.08; weight effective n: 155.7.
#> 
#> Class sizes   profile_1 29.4% (88)   profile_2 70.6% (212)
#> 
#> Means
#>             indicator profile_1 profile_2
#>  cognitive_strategies     6.156     5.520
#>       intrinsic_value     6.535     5.942
#>         self_efficacy     6.377     5.739
#>       self_regulation     5.939     5.380
#>          test_anxiety     3.603     3.740
#> 
#> Variances and standard errors: get_results(x, "profiles").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
get_results(fmm2, "factor_means")
#>   profile   factor       mean standard_error
#> 1       1 factor_1  0.0000000             NA
#> 2       2 factor_1 -0.6359384      0.1127373
get_results(fmm2, "factor_covariances")
#>   profile   factor     with covariance standard_error
#> 1       1 factor_1 factor_1 0.05626045     0.04575797
#> 2       2 factor_1 factor_1 0.22653117     0.05611119
if (requireNamespace("ggplot2", quietly = TRUE)) plot(fmm2)


# }
```
