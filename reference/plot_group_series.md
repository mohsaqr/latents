# Plot every group's series of values as a moving average, with the values and the group means as dots in the margins

`plot_group_series()` draws, for each variable in its own panel, every
group's values in order as one line, smoothed by a moving average, with
one dot per value in the left margin and one dot per group, at its mean,
in the right margin.

## Usage

``` r
plot_group_series(
  x,
  vars = NULL,
  id = NULL,
  time = NULL,
  smooth = 7,
  representative = 0,
  main = NULL,
  subtitle = NULL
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

- time:

  Optional name of a numeric column that orders each group's values and
  places them on the x-axis. `NULL` (the default) uses the order of each
  group's rows, numbered from one. A fitted model is always drawn in row
  order.

- smooth:

  Number of values in the centred moving average: an odd whole number
  (default 7). `1` draws the values themselves.

- representative:

  The representative lines of each variable: a number of sets (default
  `0`, none), `"mean"` or `"mean_sd"`. With a number, the groups are
  split by their mean into that many sets of equal size, and each set's
  bold line is the average of its groups' lines at each occasion.
  `"mean"` draws the mean of all the values at each occasion;
  `"mean_sd"` adds a dashed line one standard deviation either side,
  kept within the range of the values. A line stops where fewer than a
  fifth of its groups (or fewer than three) have a value.

- main, subtitle:

  Title and subtitle of the plot. `NULL` (default) keeps the plot's own
  text.

## Value

A ggplot object.

Errors: as
[`plot_icc()`](https://pak.dynasite.org/latents/reference/plot_icc.md);
`latents_bad_argument` for a `time` column that is missing or not
numeric, for `smooth` that is not an odd whole number, or for
`representative` that is none of these.

## Details

Each line is the centred moving average of one group's values, taken in
their order; the window shrinks at the two ends of a series. A line's
colour is where its group's mean stands among the group means of that
variable, from blue (lowest) through green to orange (highest), and the
lines are lighter the more groups there are. A panel ends at the
occasion where 95% of the groups have ended; the margins hold all the
values.

The left margin has one dot per value, in its group's colour, spread
sideways in the shape of the values' density; it holds the variation
within and between groups. The right margin has one dot per group at its
mean, stacked over 50 bins of the value axis; it holds the variation
between groups alone.

Each panel has its own value axis and its variable's name inside it.
Without `time`, a group's values are taken in the order of its rows.

## See also

[`plot_group_means()`](https://pak.dynasite.org/latents/reference/plot_group_means.md)
for every group's mean and spread, ranked.

## Examples

``` r
plot_group_series(course_engagement, vars = c("browse", "lectures"),
                  id = "student")
```
