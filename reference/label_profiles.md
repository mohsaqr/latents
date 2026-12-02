# Name the profiles or the group classes of a fitted model, and give them colours

A fitted model numbers its latent categories: `profile` 1, 2, ...
(called classes in a latent class, regression or growth model) and, in a
two-level model, `group_class` 1, 2, .... `label_profiles()` gives the
profiles names and `label_groups()` gives the group classes names. Every
table, printed summary and plot of the returned fit then shows the names
in place of the numbers, and each plot draws a profile in the colour
given to it.

The names are for display. The fit itself is unchanged: the same
estimates, the same order of the profiles, the same numbers behind the
names.

## Usage

``` r
label_profiles(x, labels = NULL, colours = NULL)

label_groups(x, labels = NULL, colours = NULL)
```

## Arguments

- x:

  A fitted model of this package: from
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md),
  [`lca()`](https://pak.dynasite.org/latents/reference/lca.md),
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md),
  [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md),
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md),
  [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md)
  or a growth mixture.

- labels:

  A character vector with one name per profile (per group class for
  `label_groups()`), in the order of their numbers, or named by the
  numbers. The names must differ from each other. `NULL` (default) keeps
  the current names, to set `colours` alone.

- colours:

  A character vector with one colour per profile (per group class), in
  the same order or named in the same way: any colour
  [`grDevices::col2rgb()`](https://rdrr.io/r/grDevices/col2rgb.html)
  reads. `NULL` (default) keeps the current colours.

## Value

`x`, with the names and colours stored in it. Its class and its
estimates are unchanged.

Conditions raised, all of class `latents_bad_argument`: `x` is not a
fitted model; the model has no profiles (an additive model) or no group
classes (a single-level model); `labels` or `colours` has the wrong
length, a missing, empty or repeated value, names that are not the
numbers 1 to the number of profiles, a name that reads as a number or as
`profile_1`, or a colour that R does not know; both are `NULL`; a fit
with known classes given to `label_groups()`, or fitted with
`invariance = "none"`.

## Details

Which number is which profile is read from the unlabelled fit, for
example from `get_results(x)` or `plot_profiles(x)`. `labels` is then
given in that order, or as a named vector whose names are the numbers,
which does not depend on the order it is written in:
`c("2" = "Engaged", "1" = "Disengaged")`. The names `profile_2`,
`class_2` and `group_class_2` are read as the number 2.

On a labelled fit:

- a column that identifies a profile or a group class (`profile`,
  `group_class`, `class`, `assigned_class`, `true_class`, `from`, `to`,
  ...) holds the names, as character. Where such a column held integers
  it is character on a labelled fit, so a comparison such as
  `profile == 1` is written `profile == "Engaged"`;

- a name such as `profile_2` or `group_class_1` inside the `outcome`,
  `term` or `reference` of a coefficient table is replaced by the name;

- a column of one profile is headed by its name: `posterior_profile_1`
  becomes `posterior_Engaged`;

- [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) keep the numbered
  parameter names (`profile_1`), which are identifiers; printing the fit
  lists which number has which name;

- a noise component, which the tables number 0, reads `"noise"`;

- a level that was not labelled keeps its numbers.

Without `colours`, plots choose colours as they do for an unlabelled
fit, from the Okabe-Ito palette by size of the profile. With `colours`,
a profile has its colour in every plot whatever its size.

[`align_labels()`](https://pak.dynasite.org/latents/reference/align_labels.md)
reorders the names with the profiles.
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md)
of a labelled fit are labelled. A new fit (from
[`update()`](https://rdrr.io/r/stats/update.html), an enumeration or a
bootstrap) is not: the numbering of a new fit is its own.

A fit with known classes
([`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) or
[`lca()`](https://pak.dynasite.org/latents/reference/lca.md) with
`known_class`) names its profiles in every known class at once, since
they are the same profiles there; its known classes keep the values of
their column as names. Under `invariance = "none"` each known class is a
mixture of its own, numbered on its own, so its profiles are not named.

## Examples

``` r
set.seed(1)
scores <- data.frame(effort = c(rnorm(60, 0), rnorm(60, 3)),
                     interest = c(rnorm(60, 0), rnorm(60, 3)))
fit <- lpa(scores, c("effort", "interest"), n_profiles = 2, n_starts = 2)
get_results(fit)
#>   profile indicator        mean  variance standard_deviation
#> 1       1    effort  0.14107709 0.7933075          0.8906781
#> 2       1  interest -0.04350834 1.0229728          1.0114212
#> 3       2    effort  3.10773864 0.8609660          0.9278826
#> 4       2  interest  2.94098170 1.0267674          1.0132953
#>   mean_standard_error variance_standard_error
#> 1           0.1203088               0.1592539
#> 2           0.1340361               0.1939394
#> 3           0.1254670               0.1721780
#> 4           0.1378161               0.2076571
named <- label_profiles(fit, c("Low", "High"),
                        colours = c("#D55E00", "#009E73"))
get_results(named)
#>   profile indicator        mean  variance standard_deviation
#> 1     Low    effort  0.14107709 0.7933075          0.8906781
#> 2     Low  interest -0.04350834 1.0229728          1.0114212
#> 3    High    effort  3.10773864 0.8609660          0.9278826
#> 4    High  interest  2.94098170 1.0267674          1.0132953
#>   mean_standard_error variance_standard_error
#> 1           0.1203088               0.1592539
#> 2           0.1340361               0.1939394
#> 3           0.1254670               0.1721780
#> 4           0.1378161               0.2076571
```
