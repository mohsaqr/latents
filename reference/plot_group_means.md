# Plot each group's mean of each variable, ranked, with its spread and the distribution of the group means

`plot_group_means()` plots, in one panel per variable, every group's
mean as a point, the groups ranked up the vertical axis from the lowest
mean to the highest, with a line over the middle 80% of the group's
values, from its 10th to its 90th percentile. Below the groups sits the
density of the group means.

## Usage

``` r
plot_group_means(
  x,
  vars = NULL,
  id = NULL,
  main = NULL,
  subtitle = NULL,
  mean_labels = c("corner", "line", "title", "below", "none"),
  digits = NULL
)
```

## Arguments

- x:

  A data frame, with `vars` and `id` naming its columns, or a two-level
  profile fit that
  [`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
  accepts (from
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
  or [`lta()`](https://pak.dynasite.org/latents/reference/lta.md)),
  which is drawn on its own indicators and groups.

- vars:

  For a data frame: the numeric columns to draw; `NULL` (default) draws
  every numeric column except `id`.

- id:

  For a data frame: the column that identifies the groups.

- main, subtitle:

  Title and subtitle of the plot. `NULL` (default) keeps the plot's own
  text.

- mean_labels:

  Where the two means are printed: `"corner"` (default) writes both in
  each panel's top-left corner, `"line"` beside their own lines at the
  top of the panel, `"title"` in the panel title, `"below"` under the
  density where the lines end, and `"none"` leaves them out.

- digits:

  Decimal places of the printed means. `NULL` (default) chooses them per
  variable from its standard deviation, three significant digits of it:
  one decimal for ratings on 0 to 100.

## Value

A ggplot object.

Errors: as
[`plot_icc()`](https://pak.dynasite.org/latents/reference/plot_icc.md),
except that a variable needs only one group; `latents_bad_argument` for
a `mean_labels` or `digits` it cannot use.

## Details

The panel separates the two parts of a variable's spread. Each group's
line is its spread around its own mean: the variation within groups. The
density along the bottom is the distribution of the group means: the
variation between groups. A narrow density under long lines is a
variable that differs little between groups; a wide density under short
lines differs mostly between them.

Two vertical lines mark two means, which differ when the groups have
different numbers of values. The orange dashed line, which also crosses
the density, is the mean of the group means, each group counted once:
the centre of the between-group distribution. The grey line is the grand
mean, the mean of all the values, each value counted once, which is the
group means weighted by their sizes. Both values are printed in the
panel, in their lines' colours and named in words; `mean_labels` chooses
where, and `digits` how many decimals.

The line is a percentile range, not a standard deviation either side of
the mean, so it stays within the observed values and shows their skew:
on ratings piled up at zero it runs from the floor into the tail, where
a standard deviation would run below zero.

The density is a Gaussian kernel density of the group means
([`stats::bw.nrd0()`](https://rdrr.io/r/stats/bandwidth.html)
bandwidth), reflected at the smallest and largest observed value
(Silverman, 1986) so that means piled up at a bound peak there; it is
drawn over the range of the group means.

A group's mean and percentiles use its observed values of the variable;
a group with one value has no line, and a group with none is left out of
that panel. The density needs at least two distinct group means and is
left out of a panel that has fewer.

## References

Silverman, B. W. (1986). *Density estimation for statistics and data
analysis*. Chapman and Hall.

## See also

[`plot_icc()`](https://pak.dynasite.org/latents/reference/plot_icc.md)
for the same spread summarised by variable;
[`plot_group_series()`](https://pak.dynasite.org/latents/reference/plot_group_series.md)
for the groups' values in order;
[`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
for the numbers.

## Examples

``` r
plot_group_means(course_engagement, vars = c("browse", "lectures"),
                 id = "student")
```
