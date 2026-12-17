# Fit factor mixture models with different numbers of profiles and factor structures, and compare them

`enumerate_fmm()` fits factor mixture models
([`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md)) with
different numbers of profiles, numbers of factors and factor structures.
It brings together evidence about fit, classification, and estimation
stability to support the choice among them, as
[`enumerate_lpa()`](https://pak.dynasite.org/latents/reference/enumerate_lpa.md)
does for latent profile models. Each fitted candidate remains available
for detailed examination.

## Usage

``` r
enumerate_fmm(data, vars, n_profiles = 1:4, n_factors = 1, model = NULL, ...)
```

## Arguments

- data:

  A data frame with one row per observation.

- vars:

  Names of the continuous indicator columns.

- n_profiles:

  Numbers of profiles to compare, specified as positive integers.
  Default `1:4`.

- n_factors:

  The factor structures: one or more numbers of factors (exploratory
  models, as in
  [`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md)), or one
  named list of the indicators of each factor (a confirmatory model).
  Default `1`.

- model:

  `NULL` (default), the structure the switches in `...` set (as in
  [`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md): equal
  loadings and unique variances when none is given); or the structures
  to cross, by name:

  - `"CCU"`, `"CUU"`, `"UCU"`, `"UUU"`: mixtures of factor analysers
    (McNicholas and Murphy, 2008), the first letter for the loadings and
    the second for the unique variances, constrained equal (`C`) or
    unconstrained (`U`) across profiles;

  - `"FMM-1"` to `"FMM-4"`: the factor mixture models of Clark et al.
    (2013), and `"FMM-2E"`, their FMM-2 with factor covariances equal
    across profiles, all with equal unique variances; `"FMM-1R"`,
    `"FMM-2ER"`, `"FMM-2R"`, `"FMM-3R"` and `"FMM-4R"` the same with
    unique variances varying across profiles.
    [`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md)
    describes them.

  Giving `loadings`, `variance_model`, `intercepts` or
  `factor_variances` in `...` sets one structure for every candidate;
  `model` must then be left out.

- ...:

  Further arguments for
  [`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md), used for
  every candidate: the switches above, or the controls `n_starts`,
  `seed`, `max_iter`, `tol`, `min_variance`, `missing`, `weights`,
  `search`, `n_screen`, `screen_iter`, `select_start`, `boundary`,
  `acceleration` and `cores`.

## Value

An object of class `multilpa_enumeration`, as
[`enumerate_classes()`](https://pak.dynasite.org/latents/reference/enumerate_classes.md)
returns.
[`get_candidates()`](https://pak.dynasite.org/latents/reference/get_candidates.md)
(also [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html))
gives one row per candidate with its log likelihood, information
criteria, entropy, convergence and replication, the `model` column
naming its structure code (such as `"CCU-1"`, or `"FMM2-2"` for two
factors);
[`get_best()`](https://pak.dynasite.org/latents/reference/get_best.md)
and [`summary()`](https://rdrr.io/r/base/summary.html) the candidate
with the lowest value of each criterion;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) the criteria
against the number of profiles; and
[`get_candidate()`](https://pak.dynasite.org/latents/reference/get_candidate.md)
one fitted candidate, an
[`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md) fit. A
candidate that could not be fitted keeps its row, with `NA` values.

## Details

Every number of profiles is crossed with every entry of `n_factors` and
every structure in `model`; each combination is one candidate, fitted as
[`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md) fits it.
The grid is an
[`enumerate_classes()`](https://pak.dynasite.org/latents/reference/enumerate_classes.md)
grid, so
[`get_candidates()`](https://pak.dynasite.org/latents/reference/get_candidates.md),
[`get_best()`](https://pak.dynasite.org/latents/reference/get_best.md),
[`get_candidate()`](https://pak.dynasite.org/latents/reference/get_candidate.md),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`compare_models()`](https://pak.dynasite.org/latents/reference/compare_models.md)
and `get_results(grid, "lmr")` read it as they read a grid of latent
profile models.

## Conditions

`latents_bad_argument` for an unknown name in `model`, for `model`
together with a switch in `...`, for an argument
[`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md) does not
take, and for a switch combination that defines no model;
`latents_unidentified` for more factors than the indicators identify or
a pattern that identifies none; a `latents_collinear_references` warning
as in [`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md). A
`latents_single_start` message names the candidates whose best log
likelihood was reached from one start only.

## References

Clark, S. L., Muthén, B., Kaprio, J., D'Onofrio, B. M., Viken, R., &
Rose, R. J. (2013). Models and strategies for factor mixture analysis:
An example concerning the structure underlying psychological disorders.
*Structural Equation Modeling, 20*(4), 681-703.
[doi:10.1080/10705511.2013.824786](https://doi.org/10.1080/10705511.2013.824786)

McNicholas, P. D., & Murphy, T. B. (2008). Parsimonious Gaussian mixture
models. *Statistics and Computing, 18*(3), 285-296.
[doi:10.1007/s11222-008-9056-0](https://doi.org/10.1007/s11222-008-9056-0)

## See also

[`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md) to fit one
model;
[`enumerate_lpa()`](https://pak.dynasite.org/latents/reference/enumerate_lpa.md)
for latent profile models;
[`bootstrap_lrt()`](https://pak.dynasite.org/latents/reference/bootstrap_lrt.md)
to test one number of profiles against another.

## Examples

``` r
models <- enumerate_fmm(srl, c("cognitive_strategies", "intrinsic_value",
                               "self_efficacy", "self_regulation",
                               "test_anxiety"),
                        n_profiles = 1:2, model = c("CCU", "FMM-2"),
                        n_starts = 2, seed = 1)
summary(models)
#> Class enumeration: 4 candidates, 4 converged, 0 failed to fit
#> 2 distinct candidate(s) are minimal under some criterion.
#> No candidate is selected automatically. Choose one convention and keep it.
#> 
#> ! 1 candidates have a class with average posterior below 0.8
#>     (profiles2_FMM2-1).
#> 
#> -- lowest value of each criterion --------------------------------
#>  criterion  convention       candidate value
#>        aic        <NA> profiles2_CCU-1  1298
#>        kic        <NA> profiles2_CCU-1  1322
#>        bic      groups profiles1_CCU-1  1366
#>        bic individuals profiles1_CCU-1  1366
#>      sabic      groups profiles2_CCU-1  1309
#>      sabic individuals profiles2_CCU-1  1309
#>       caic      groups profiles1_CCU-1  1381
#>       caic individuals profiles1_CCU-1  1381
#>        awe      groups profiles1_CCU-1  1496
#>        awe individuals profiles1_CCU-1  1496
#>        icl      groups profiles1_CCU-1  1366
#>        icl individuals profiles1_CCU-1  1366
#>        clc      groups profiles1_CCU-1  1280
#>        clc individuals profiles1_CCU-1  1280
#> 
#> -- knees of bic_groups ----------------------------------------
#>   direction                   line knee_candidate knee_without_largest stable
#>    profiles   1 group class, CCU-1           <NA>                 <NA>     NA
#>    profiles  1 group class, FMM2-1           <NA>                 <NA>     NA
#>  parameters  all candidates, CCU-1           <NA>                 <NA>     NA
#>  parameters all candidates, FMM2-1           <NA>                 <NA>     NA
#> 
#> Tables: get_candidates(x), get_best(x), get_deltas(x), get_knees(x),
#>         get_tree(x), get_classification(x), get_entropy(x), get_checks(x).
#> Plots:  plot_criteria(x), plot_deltas(x), plot_avepp(x), plot_tree(x), plot_all(x).
```
