# Plot how each variable's spread divides between and within groups

`plot_icc()` plots, for each variable, the standard deviation of the
group means and the standard deviation of the values around their own
group's mean, joined by a bar, and labels each variable with its
intraclass correlation.

## Usage

``` r
plot_icc(x, vars = NULL, id = NULL, main = NULL, subtitle = NULL)
```

## Arguments

- x:

  A data frame, with `vars` and `id` naming its columns; a two-level
  profile fit that
  [`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
  accepts (from
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
  or [`lta()`](https://pak.dynasite.org/latents/reference/lta.md)),
  which is drawn on its own indicators and groups; or a
  [`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
  result computed with `id`, which is drawn as it stands (one panel per
  stratum when it was computed with `by`).

- vars:

  For a data frame: the numeric columns to draw; `NULL` (default) draws
  every numeric column except `id`.

- id:

  For a data frame: the column that identifies the groups.

- main, subtitle:

  Title and subtitle of the plot. `NULL` (default) keeps the plot's own
  text.

## Value

A ggplot object.

Errors: `latents_bad_argument` for a data frame without `id`, or a fit
given `vars` or `id`; `latents_bad_data` for a column `x` does not have,
a non-numeric column, or a variable with no observed value;
`latents_nothing_to_plot` for a single-level fit or one without
continuous indicators; `latents_not_a_fit` for any other object;
`latents_missing_package` when ggplot2 is not installed.

## Details

One row per variable, ordered by the intraclass correlation, the highest
at the top. The circle is the standard deviation between groups, the
triangle the standard deviation within groups; the two also differ in
colour. The label on the right is the intraclass correlation, the share
of the variance that lies between groups. Every number is the one
[`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
reports for the same data, which also documents how each is estimated;
missing values are left out variable by variable.

A multilevel profile analysis needs variance between groups: an ICC(1)
near zero leaves the groups nothing to differ in.

## References

Bliese, P. D. (2000). Within-group agreement, non-independence, and
reliability: Implications for data aggregation and analysis. In K. J.
Klein & S. W. J. Kozlowski (Eds.), *Multilevel theory, research, and
methods in organizations* (pp. 349-381). Jossey-Bass.

## See also

[`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md)
for the same numbers as a table;
[`plot_group_means()`](https://pak.dynasite.org/latents/reference/plot_group_means.md)
and
[`plot_raincloud()`](https://pak.dynasite.org/latents/reference/plot_raincloud.md).

## Examples

``` r
plot_icc(course_engagement, vars = c("browse", "lectures", "forum_read"),
         id = "student")
```
