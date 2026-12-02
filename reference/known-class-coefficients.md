# Coefficients, covariance and intervals of a fit with known classes

[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) of a fit from
[`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) or
[`lca()`](https://pak.dynasite.org/latents/reference/lca.md) with
`known_class` give the parameters
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
reports, in the same order, as a named vector, the covariance matrix of
the Wald inference and its intervals.

A name is the decomposition `level.parameter.outcome.term` every fit of
the package uses, with `known_class_<value>.` in front of a parameter of
one known class (a class size, or under `"means"` and `"none"` a
variance or response probability): `measurement.mean.profile_1.y1` is a
mean shared by every known class,
`known_class_north.profile.probability.profile_1` the size of profile 1
among `north`, and `known_class.probability.north` the proportion of
`north` itself. The names keep the profile numbers on a fit labelled by
[`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md).

## Usage

``` r
# S3 method for class 'multilpa_known_class'
coef(object, ...)

# S3 method for class 'multilpa_known_class'
vcov(
  object,
  vcov_type = c("observed", "robust", "opg"),
  step = 1e-04,
  ...
)

# S3 method for class 'multilpa_known_class'
confint(
  object,
  parm,
  level = 0.95,
  vcov_type = c("observed", "robust", "opg"),
  step = 1e-04,
  ...
)
```

## Arguments

- object:

  A fit from
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) or
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) with
  `known_class`.

- ...:

  Not used; any argument raises `latents_bad_argument`.

- vcov_type, step:

  As in
  [`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md).

- parm:

  The coefficients, by name or position; all by default.

- level:

  The confidence level.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): a named numeric vector,
one value per row of `parameter_inference(object)`.
[`vcov()`](https://rdrr.io/r/stats/vcov.html): a symmetric matrix with
those names on both margins; the square roots of its diagonal are the
`standard_error` column of
`parameter_inference(object, vcov_type = vcov_type)`. The separate fits
of `"none"` are independent, so their blocks are zero, and the
known-class proportions have the multinomial covariance
`(diag(p) - tcrossprod(p)) / n` and none with the rest.
[`confint()`](https://rdrr.io/r/stats/confint.html): a matrix with one
row per coefficient in `parm` and the lower and upper limits, the
`conf_low` and `conf_high` of
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md).

[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) raise what
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
raises (`latents_boundary_fit` for an estimate at a bound,
`latents_no_converge`, `latents_singular_information`);
[`confint()`](https://rdrr.io/r/stats/confint.html) raises
`latents_bad_argument` for a `parm` that is not a coefficient.

## Examples

``` r
scores <- transform(srl, half = ifelse(intrinsic_value > 6.2, "high", "low"))
fit <- lpa(scores, c("cognitive_strategies", "self_efficacy"),
           n_profiles = 2, model = "EEI", known_class = "half",
           n_starts = 2, seed = 1)
coef(fit)
#>  measurement.mean.profile_1.cognitive_strategies 
#>                                       5.26661523 
#>         measurement.mean.profile_1.self_efficacy 
#>                                       5.47109089 
#>  measurement.mean.profile_2.cognitive_strategies 
#>                                       6.09334566 
#>         measurement.mean.profile_2.self_efficacy 
#>                                       6.32529583 
#> measurement.variance.shared.cognitive_strategies 
#>                                       0.12136379 
#>        measurement.variance.shared.self_efficacy 
#>                                       0.16187106 
#>   known_class_high.profile.probability.profile_1 
#>                                       0.04899485 
#>   known_class_high.profile.probability.profile_2 
#>                                       0.95100515 
#>    known_class_low.profile.probability.profile_1 
#>                                       0.95138109 
#>    known_class_low.profile.probability.profile_2 
#>                                       0.04861891 
#>                     known_class.probability.high 
#>                                       0.53666667 
#>                      known_class.probability.low 
#>                                       0.46333333 
confint(fit, "measurement.mean.profile_1.self_efficacy")
#>                                             2.5 %   97.5 %
#> measurement.mean.profile_1.self_efficacy 5.393869 5.548313
```
