# Known classes in mixture regressions and growth mixtures

`mixture_regression(known_class = )` fits a mixture regression or a
growth mixture in several observed groups at once, the multiple-group
mixture of Mplus's `KNOWNCLASS` option (User's Guide example 8.8): every
unit of `id` belongs to one known class `h`, taken from a column of the
data, and to one of the latent classes `k`, which are crossed with the
known classes.

The likelihood of unit `i` of known class `h` with membership covariates
`w_i` is

\$\$L_i = P(h) \sum_k P(k \mid h, w_i) f(y_i \mid k, h),\$\$

where `P(h)` is the known class's observed proportion and `P(k | h, w)`
a multinomial logit with a known-class intercept (Mplus's `c ON cg`). As
in Mplus, the reported log likelihood includes the known classes' own
term \\\sum_h n_h \log(n_h / n)\\ and the parameter count their `H - 1`
logits, so it is Mplus's; without that term it is the likelihood of a
model with the known class as a covariate of the latent classes (Latent
GOLD's, for example).

## Details

`invariance` says what the known classes share:

- `"measurement"` (default): the class-specific regressions (the
  trajectories of a growth mixture), residual variances and
  random-effect covariances are the same in every known class; the class
  sizes differ.

- `"full"`: the class sizes are the same too; the model is the plain fit
  plus the known classes' term.

- `"variances"`: the class-specific coefficients (trajectories) are free
  in every known-by-latent class pattern; the coefficients named in
  `common`, the residual variances and the random-effect covariance stay
  shared. With `random_covariance = "equal"` and `variance = "occasion"`
  this is Mplus example 8.8.

- `"none"`: a separate mixture in every known class, fitted one known
  class at a time to that class's part of the model built on all the
  data (the same design, spline knots included, outcome categories,
  censoring bounds and seed as every other level).

The levels are nested in this order, from `"full"` to `"none"`.

Classes are ordered by size: under `"none"` within each known class, so
class 1 of one known class is not class 1 of another (the plot says so);
otherwise over all units, and class `k` of every known class is one
class only through what the known classes share. Under `"variances"`
with no class-specific shared parameter (residual variances,
random-effect covariance and membership effects all equal across
classes) the classes of each known class can be permuted without
changing the likelihood, so read their numbers within a known class.
`smallest_share` in `"fit"` is the smallest class of any known class.

Every unit's known class must be the same at all its rows, and every
known class needs more units than latent classes. `known_class` needs
`id` with `class_level = "group"`, and is not combined with `cluster`,
`n_group_classes` above 1, `weights`, `residual_correlation` or
`group_membership`; `"variances"` is not available for the ordinal
family. Under `"variances"` and `"none"` every known class must observe
every column of the class-specific design (and, under `"none"`, of
`common` and `membership`), every outcome category and every occasion of
occasion-specific variances. The known-class column may not appear in
the model's formulas.

The result, a `latents_known_mixture`, is read with
[`get_results()`](https://pak.dynasite.org/latents/reference/get_results.md):
`"fit"` (log likelihood with the known classes' term, parameters, AIC,
BIC with the number of units, entropy), `"known_classes"` (units and
proportion of each known class) and every table of the fit without known
classes, stacked over the known classes with a leading `known_class`
column: for a growth mixture `"coefficients"`, `"classes"`, `"random"`,
`"membership"`, `"trajectories"`, `"random_effects"`, `"individual"` and
`"assignments"`, whose `row` is the row of `data`. Each known class's
table is read at the joint estimates and carries the joint model's
standard errors. Under `"none"`, `"known_classes"` also has each known
class's `n_best_replicated`, the starts of its own search that reached
its best log likelihood (`"fit"` has the fewest).
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html) (units),
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) (the
coefficients) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the
trajectories, one panel per known class) complete it.
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) (`type =`) give the fitted
model's estimates: the crossed model's, or under `"none"` each known
class's (`known_<level>.` names, block-diagonal covariance); the known
classes' `H - 1` logits are their observed proportions.
[`compare_models()`](https://pak.dynasite.org/latents/reference/compare_models.md)
compares fits of the same persons, in the same known classes, with the
same outcomes (`latents_incomparable_models` otherwise) on their
information criteria, and with `test = "lrt"` each invariance level
against the more restricted one listed before it, when the two differ
only in `invariance`: the same number of classes, settings and designs
in every known class (`latents_bad_nesting` otherwise).
[`enumerate_regressions()`](https://pak.dynasite.org/latents/reference/enumerate_regressions.md)
does not take `known_class`; fit each number of classes and compare
them.

Refusals: `known_class` without `id` and `class_level = "group"`, with
an option above, or an unknown `invariance` (`latents_bad_argument`); a
known class that varies within a unit, has too few fitted units, misses
a design column, category or occasion as above, or a column used in the
formulas (`latents_bad_data`).

## References

Clogg, C. C., & Goodman, L. A. (1985). Simultaneous latent structure
analysis in several groups. Sociological Methodology, 15, 81-110.

Muthén, L. K., & Muthén, B. O. (1998-2017). Mplus User's Guide (8th
ed.), example 8.8. Muthén & Muthén.

## See also

[`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md);
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) and
[`lca()`](https://pak.dynasite.org/latents/reference/lca.md) for known
classes in latent profile and class models;
[`lta()`](https://pak.dynasite.org/latents/reference/lta.md) for them in
latent transition models.

## Examples

``` r
# Students (id) are nested in supportive or struggling schools, a known class:
fit <- mixture_regression(score ~ wave, growth_schools, n_classes = 2,
                          id = "student", class_level = "group",
                          known_class = "school_type", n_starts = 2, seed = 1)
fit
#> Mixture regression with known classes: 2 classes, 2 known classes of `school_type` (supportive, struggling)
#> 600 persons, 2780 observations; invariance "measurement": trajectories equal across known classes, class shares free
#> Log likelihood: -7992.342 (known classes' own term -412.883 included) | parameters: 9
#> AIC: 16002.684 | BIC: 16042.256 | entropy 0.813 | converged | best log likelihood reached by 4 start(s)
#> 
#> Classes
#> 
#> Known class  Class    Share  Expected  Groups assigned  Avg. posterior  Residual SD
#> -----------  -------  -----  --------  ---------------  --------------  -----------
#> supportive   Class 1  0.415    136.99              137           0.937         3.46
#> supportive   Class 2  0.585    193.01              193           0.955         3.17
#> struggling   Class 1  0.793    214.17              219           0.957         3.46
#> struggling   Class 2  0.207     55.83               51           0.910         3.17
#> 
#> Regression coefficients (95% CI)
#> 
#> Known class  Class    Term       Estimate          95% CI      p
#> -----------  -------  ---------  --------  --------------  -----
#> supportive   Class 1  Intercept     54.85  [54.45, 55.25]  <.001
#> supportive   Class 1  wave           1.23  [ 1.08,  1.37]  <.001
#> supportive   Class 2  Intercept     46.94  [46.51, 47.37]  <.001
#> supportive   Class 2  wave           2.63  [ 2.47,  2.79]  <.001
#> struggling   Class 1  Intercept     54.85  [54.45, 55.25]  <.001
#> struggling   Class 1  wave           1.23  [ 1.08,  1.37]  <.001
#> struggling   Class 2  Intercept     46.94  [46.51, 47.37]  <.001
#> struggling   Class 2  wave           2.63  [ 2.47,  2.79]  <.001
#> 
#> Every table: get_results(x, what = ), or get_results(x, "all"); plot(x).
get_results(fit, "classes")
#> Classes
#> 
#> Known class  Class    Share  Expected  Groups assigned  Avg. posterior  Residual SD
#> -----------  -------  -----  --------  ---------------  --------------  -----------
#> supportive   Class 1  0.415    136.99              137           0.937         3.46
#> supportive   Class 2  0.585    193.01              193           0.955         3.17
#> struggling   Class 1  0.793    214.17              219           0.957         3.46
#> struggling   Class 2  0.207     55.83               51           0.910         3.17
get_results(fit, "known_classes")
#> Known classes of `school_type`
#> 
#> Known class  Persons  Proportion
#> -----------  -------  ----------
#> supportive       330       0.550
#> struggling       270       0.450
```
