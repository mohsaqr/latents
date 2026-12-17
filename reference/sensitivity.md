# Refit a model from several random seeds and check whether it reaches the same solution

`sensitivity()` refits a fitted mixture model from several random seeds
and reports whether the refits reach the same solution. Mixture-model
estimation can converge to different local maxima, yielding different
class assignments for the same data and model specification, so a
solution that only one seed finds should not be interpreted. With
`resample = "bootstrap"` it instead refits the model to bootstrap
resamples of the data and reports, for each class, how often the class
is found again (Hennig 2007).

Each seed gives one refit of the same model to the same data. The
function records the refit's log likelihood, whether it converged and
how many iterations it took, and compares its class assignments with
those of the reference fit, after aligning the class labels. Log
likelihoods within `tolerance` of each other are grouped as one optimum,
so the table shows how many seeds reached the best one and whether those
that did assign the same observations to the same classes.

## Usage

``` r
sensitivity(
  x,
  data = NULL,
  seeds = 1:10,
  n_starts = NULL,
  max_iter = NULL,
  tol = NULL,
  tolerance = NULL,
  cores = 1L,
  resample = c("seeds", "bootstrap"),
  iter = 100L
)
```

## Arguments

- x:

  The reference fit. Accepted:

  - a profile or class fit from
    [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md),
    [`lca()`](https://pak.dynasite.org/latents/reference/lca.md),
    [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
    or
    [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md)
    without membership covariates. A
    [`fit_staged()`](https://pak.dynasite.org/latents/reference/fit_staged.md)
    result varies the second-stage starts while holding its first-stage
    measurement solution fixed;

  - a transition fit from
    [`lta()`](https://pak.dynasite.org/latents/reference/lta.md), which
    also needs `data`;

  - a growth mixture
    ([`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md)
    with `random`).

  Refused with `latents_unsupported_sensitivity`: a membership-covariate
  fit, and a directly fitted model with measurement blocks held fixed
  (`fixed`), because its original free starting values are not retained.
  Refused with `latents_not_a_fit`: the other
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
  families (additive, dispersion and cross-level) and a mixture
  regression without `random`.

- data:

  The data the model was fitted to, in its original row order. Optional
  for a profile or class fit and for a growth mixture, which carry the
  columns they were built from; required for an
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fit
  (`latents_bad_argument` otherwise). Shared identifier and indicator
  columns are checked against the fit (`latents_bad_inference_data`).

- seeds:

  At least two distinct integer seeds accepted by
  [`set.seed()`](https://rdrr.io/r/base/Random.html). Default `1:10`.
  Invalid values raise `latents_bad_argument`. Reusing the reference
  seed reproduces its initialisation when the other fitting controls are
  unchanged. Not used with `resample = "bootstrap"` (supplying it there
  raises `latents_bad_argument`).

- n_starts:

  Starts per refit. Defaults to the number the reference fit used.

- max_iter, tol:

  Passed to each refit. Default to the reference fit's (for a fit that
  does not record them, to the defaults of the function that fitted it).

- tolerance:

  Maximum log-likelihood difference for grouping refits. Each group is
  anchored at its highest log likelihood and spans no more than
  `tolerance`. Only converged refits receive an optimum index or a best
  flag. Defaults to the reference fit's replication tolerance, 1e-6 per
  observed value. Not used with `resample = "bootstrap"` (supplying it
  there raises `latents_bad_argument`).

- cores:

  Number of processor cores (default 1). The seeds are refitted in
  parallel, one seed per worker at a time, each refit on one core. Every
  refit sets its own seed, so the result is identical to `cores = 1`.
  Workers are forked processes on macOS and Linux, and a socket cluster
  on Windows, on macOS with Apple's Accelerate BLAS and, on Linux, in a
  session that holds much memory, as in
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md);
  socket workers load the installed copy of the package. More cores than
  seeds are not used. With `resample = "bootstrap"` the resamples are
  spread over the workers in the same way.

- resample:

  `"seeds"` (the default) refits the data from each of `seeds`;
  `"bootstrap"` refits bootstrap resamples of the data (see "Bootstrap
  stability").

- iter:

  Number of bootstrap resamples, at least 2 (default 100). Used only
  with `resample = "bootstrap"`; supplying it with `resample = "seeds"`
  raises `latents_bad_argument`.

## Value

A `data.frame` of class `latents_sensitivity` (which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws), one row
per seed, in the order of `seeds`, with the columns

- `seed`:

  integer: the seed of the refit.

- `log_likelihood`:

  numeric: the refit's maximised log likelihood.

- `converged`:

  logical: whether the refit met its convergence criterion.

- `iterations`:

  integer: the number of iterations the refit reports.

- `optimum`:

  integer: 1 for the group of converged refits holding the highest log
  likelihood, 2 for the next lower group, and so on; `NA` for a refit
  that did not converge.

- `best`:

  logical: whether the refit converged to optimum 1.

- `agreement`:

  numeric, 0 to 1: the proportion of units given the same class as in
  the reference fit, after label matching. The units are the
  observations of a profile or class fit, the occasions of a transition
  fit (profiles matched on the measurement) and the persons of a growth
  mixture (classes matched by their posterior memberships of the fitted
  persons). For profile and transition models, only observations
  included in both fits under their `drop_empty` settings are compared.

A failed refit has `NA` in every column except `seed`, and the call
warns with `latents_sensitivity_dropped`. The reference fit itself is
not a row of the table. Invalid arguments raise `latents_bad_argument`;
see `x` and `data` for the other refusals.

With `resample = "bootstrap"`, a tidy `data.frame` (a `latents_table`
that prints as a report) with one row per class of the reference fit:

- `profile`:

  the class (its name once the fit is labelled with
  [`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md)).

- `mean_jaccard`:

  numeric, 0 to 1: the mean over the usable resamples of the class's
  Jaccard with its best match in the refit.

- `jaccard_low`, `jaccard_high`:

  the 2.5th and 97.5th percentiles of the class's Jaccard values across
  the usable resamples: the spread of the stability, not a confidence
  interval for `mean_jaccard`.

- `dissolution_rate`:

  the share of the row's resamples in which the Jaccard is at most 0.5.

- `recovery_rate`:

  the share of the row's resamples in which it exceeds 0.75.

- `n_resamples`:

  integer: the resamples the row summarises, those with a usable refit
  that contain at least one member of the class.

- `n_dropped`:

  integer: the resamples whose refit failed or did not converge, left
  out (the same on every row; see "Bootstrap stability" for the bias
  this introduces).

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of either
table returns a plain `data.frame`, and
[`summary()`](https://rdrr.io/r/base/summary.html) is that of a data
frame.

For the seed table,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) accepts `main`
and `subtitle` and returns a ggplot object showing each refit's
log-likelihood difference from the best converged refit and its
classification agreement with the reference fit. Unfinished refits are
distinguished from converged maxima; if none converged, the highest
observed log likelihood is the reference instead.

## Details

Replication across seeds complements replication across starts within
one fit. Each refit uses the reference fit's estimation controls unless
alternatives are supplied.

A seed whose refit fails gives a row with `NA` estimates, and a
`latents_sensitivity_dropped` warning reports how many seeds failed.

## Interpretation

Consistent results across converged refits support numerical
reproducibility, but do not guarantee a global maximum or establish the
validity of the model. Similar likelihood values alone do not imply
identical parameter estimates. The analysis assesses sensitivity to
initialisation, rather than uncertainty arising from sampling or model
selection. `resample = "bootstrap"` addresses sampling: a class that
dissolves in many resamples is not supported by the data, however well
the seeds replicate it.

## Bootstrap stability

With `resample = "bootstrap"`, each of `iter` resamples draws the units
(observations, or groups of a multilevel fit) with replacement, keeps
each drawn unit once, and refits the model to them with the reference
fit's controls. Each refit therefore uses about 63% of the units (\\1 -
(1 - 1/n)^n\\); keeping a unit drawn twice only once stops duplicated
points from producing degenerate components, such as a class of copies
of one observation with zero variance (Hennig 2007). For every class of
the reference fit, the Jaccard coefficient of its members among the
resampled observations with each class of the refit is computed, and the
largest is the class's stability in that resample (Hennig 2007; the
statistic of `fpc::clusterboot()` with `multipleboot = FALSE`). Being a
maximum over the refit's classes, it does not depend on how the refit
numbers them. A class is summarised over the resamples that contain at
least one of its members (Hennig's \\B^\*\\); `fpc::clusterboot()`
instead counts a resample without any member as a Jaccard of 0, which
differs only for classes of a few observations. Rows with no observed
indicator are not scored. In a multilevel fit the groups are resampled
and the table describes the individual-level classes. Hennig's guidance
(in `fpc::clusterboot()`): a class with a mean Jaccard below 0.6 should
not be trusted; between 0.6 and 0.75 it indicates a pattern whose
membership is doubtful; 0.75 or above marks a stable class and 0.85 or
above a highly stable one. The resamples and each refit's seed are drawn
from the session's random number stream: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for a
reproducible table, which is then the same for any `cores`.

The bootstrap refits profile and class fits, including
[`fmm()`](https://pak.dynasite.org/latents/reference/fmm.md) fits.
Transition and growth fits,
[`fit_staged()`](https://pak.dynasite.org/latents/reference/fit_staged.md)
results, sampling-weighted fits and fits with a noise component are
refused with `latents_unsupported_sensitivity`, and a reference fit that
did not converge with `latents_no_converge`. A resample is left out of
the summaries when its refit fails or does not converge, or when it
lacks a category of a categorical indicator (the refit would be a
different model); it is counted in `n_dropped` and in a
`latents_sensitivity_dropped` warning, and fewer than two usable
resamples raise `latents_bootstrap_failed`. The table describes the
usable resamples only: if refits fail more often where the classes are
unstable, the mean Jaccard overstates their stability, the more so the
more are dropped.

## References

Hennig, C. (2007). Cluster-wise assessment of cluster stability.
*Computational Statistics & Data Analysis, 52*(1), 258–271.
[doi:10.1016/j.csda.2006.11.025](https://doi.org/10.1016/j.csda.2006.11.025)

## See also

[`enumerate_classes()`](https://pak.dynasite.org/latents/reference/enumerate_classes.md)
to vary the number of classes, and
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
for uncertainty about the parameters of a single solution.

## Examples

``` r
set.seed(7)
example_data <- data.frame(
  school = rep(seq_len(12), each = 10),
  score_a = c(rnorm(60, -1.5), rnorm(60, 1.5)),
  score_b = c(rnorm(60, -1), rnorm(60, 1))
)
fit <- multilpa(example_data, c("score_a", "score_b"), "school",
                n_profiles = 2, n_group_classes = 1, n_starts = 3, seed = 1)
sensitivity(fit, seeds = 1:3, n_starts = 3)
#>   seed log_likelihood converged iterations optimum best agreement
#> 1    1      -396.1633      TRUE          9       1 TRUE         1
#> 2    2      -396.1633      TRUE          9       1 TRUE         1
#> 3    3      -396.1633      TRUE          9       1 TRUE         1

# Growth mixtures are known for local solutions.
growth <- mixture_regression(score ~ wave, data = subset(growth_scores, student <= 60),
                             n_classes = 2, id = "student", class_level = "group",
                             random = ~ 1, n_starts = 1, seed = 1)
sensitivity(growth, seeds = 1:2)
#>   seed log_likelihood converged iterations optimum best agreement
#> 1    1      -1175.788      TRUE         81       1 TRUE         1
#> 2    2      -1175.788      TRUE         81       1 TRUE         1

# Stability of each profile over bootstrap resamples.
set.seed(1)
sensitivity(fit, resample = "bootstrap", iter = 5, n_starts = 2)
#> Profile stability over 5 bootstrap resamples (Jaccard; Hennig 2007)
#> 
#> Profile  Mean Jaccard    Middle 95%  Dissolved  Recovered  Resamples  Dropped
#> -------  ------------  ------------  ---------  ---------  ---------  -------
#>       1         0.991  [0.96, 1.00]       0.0%     100.0%          5        0
#>       2         0.993  [0.97, 1.00]       0.0%     100.0%          5        0
```
