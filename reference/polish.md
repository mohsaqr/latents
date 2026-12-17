# Polish a fitted model to its maximum

`polish()` takes a fitted model the last distance to its maximum. EM is
reliable from far away and slow close to a maximum, and its stopping
rule, a small change in the log likelihood between iterations, is met a
little short of it: by about 1e-5 in an estimate where profiles overlap.
From the fitted estimates `polish()` maximises the log likelihood by a
quasi-Newton search (L-BFGS-B) with the analytic scores, takes Newton
steps until the scores vanish, then refits the model from that point, so
the result is a fit like any other. The log likelihood never falls.
Fitting itself is unchanged; `polish()` is for results compared with
another program digit by digit.

## Usage

``` r
polish(x, tol = 1e-12)
```

## Arguments

- x:

  A fitted model:

  - from [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md),
    [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) or
    [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md)
    with profiles (`family = "profiles"`) and continuous, binary or
    nominal indicators, without covariates, a prior or a noise
    component, and with no variance or probability at its bound. Factor
    mixtures and fits with ordinal or count indicators are not taken
    yet;

  - from
    [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md),
    with no estimate at a bound and no separating class. Growth mixtures
    are finished by a quasi-Newton search when they are fitted and are
    not taken.

- tol:

  The convergence tolerance: of the refit from the polished estimates,
  and of the quasi-Newton search.

## Value

The fitted model, of the same class as `x`, at the polished estimates.
`get_results(fit, "fit")` describes it as it does any fit. A mixture
regression keeps its record of starts, and its standard errors are
recomputed at the polished estimates. A fit that cannot be polished is
refused with a `latents_bad_argument` error; a search that does not
raise the log likelihood returns `x` with a `latents_not_polished`
warning.

## References

Byrd, R. H., Lu, P., Nocedal, J., & Zhu, C. (1995). A limited memory
algorithm for bound constrained optimization. *SIAM Journal on
Scientific Computing*, 16(5), 1190-1208.
[doi:10.1137/0916069](https://doi.org/10.1137/0916069)

## Examples

``` r
fit <- lpa(iris, c("Sepal.Length", "Sepal.Width", "Petal.Length"),
           n_profiles = 2, seed = 1)
polished <- polish(fit)
logLik(polished) - logLik(fit)
#> 'log Lik.' -5.684342e-14 (df=13)
```
