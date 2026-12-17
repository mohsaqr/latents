# Fit a mixture regression model in which the relationship between an outcome and its predictors differs across latent classes

`mixture_regression()` fits a mixture of class-specific regressions, in
which the relationship between an outcome and its predictors differs
across latent classes. Classes can differ in outcome level, in predictor
associations or in trajectory over time. Regression parameters and class
probabilities are estimated jointly by maximum likelihood.

Predictors in `formula` describe variation within classes; covariates in
`membership` describe who belongs to which class. A coefficient may be
shared by every class (`common`). Class membership can belong to each
row or to every row of a unit (`class_level`); with a time predictor and
shared membership the classes are trajectories, and `random` adds
within-class variation around them (a growth mixture model). Outcomes
can be Gaussian, binomial (logit or probit), Poisson, negative binomial,
ordinal (logit or probit), nominal or censored normal.

## Usage

``` r
mixture_regression(
  formula,
  data,
  n_classes,
  family = c("gaussian", "binomial", "poisson", "negative_binomial",
    "zero_inflated_poisson", "zero_inflated_negative_binomial", "ordinal",
    "censored_normal", "nominal"),
  id = NULL,
  class_level = c("observation", "group"),
  n_group_classes = 1L,
  common = NULL,
  membership = ~1,
  group_membership = ~1,
  variance = c("varying", "equal", "occasion", "occasion_by_class"),
  n_starts = 10L,
  max_iter = 1000L,
  tol = 1e-08,
  min_variance = 1e-06,
  seed = NULL,
  missing = c("error", "omit"),
  select_start = c("likelihood", "converged"),
  vcov_type = c("observed", "robust", "opg", "none"),
  weights = NULL,
  random = NULL,
  random_covariance = c("varying", "equal", "proportional"),
  random_diagonal = FALSE,
  cluster = NULL,
  residual_correlation = c("none", "ar", "brownian"),
  residual_time = NULL,
  thresholds = c("varying", "equal"),
  inflation = c("varying", "equal"),
  inflation_covariates = NULL,
  defaults = c("latents", "mplus"),
  search = c("informed", "random"),
  acceleration = c("squarem", "none"),
  censoring = c("below", "above", "both"),
  link = c("logit", "probit"),
  known_class = NULL,
  invariance = c("measurement", "full", "variances", "none")
)
```

## Arguments

- formula:

  A model formula `outcome ~ predictors`. Factors, interactions and
  [`offset()`](https://rdrr.io/r/stats/offset.html) are supported.

- data:

  A data frame.

- n_classes:

  Number of regression classes; a positive integer.

- family:

  The distribution of the outcome within a class: `"gaussian"` (default)
  for a continuous outcome, `"binomial"` for a binary outcome or counts
  of successes and failures, `"poisson"` and `"negative_binomial"` for
  counts (the second more dispersed than a Poisson),
  `"zero_inflated_poisson"` and `"zero_inflated_negative_binomial"` for
  such counts with more zeros, `"ordinal"` for ordered categories,
  `"censored_normal"` for a continuous outcome with a floor or ceiling
  (Tobit; see `censoring`) and `"nominal"` for unordered categories.
  *Families* gives each link and the accepted outcome codings.

- id:

  `NULL` (default), or the column identifying the units (persons,
  schools) the rows belong to.

- class_level:

  What a class is assigned to (see *Nesting*). Under `"observation"`
  (default) each row has its own class, so two rows of one unit can
  differ in class; under `"group"` all rows of a unit share one class,
  so the classes are kinds of units. `"group"` needs `id`.

- n_group_classes:

  Number of second-level group classes (default 1, none). For
  `class_level = "observation"` with `id`, classes of the units: a
  unit's class sets the class probabilities of its rows. For a growth
  mixture with `cluster`, classes of the clusters. More than one needs
  `id`.

- common:

  Predictor terms whose coefficients are shared by every class, as names
  (`"age"`) or a one-sided formula (`~ age`). Each term must appear in
  `formula`; the intercept cannot be shared. `NULL` (default) lets every
  coefficient differ between classes.

- membership:

  Covariates of class membership, a multinomial logit with the first
  class as reference: names or a one-sided formula (`~ 1`, the default,
  for none). Row-level under `"observation"`, constant within units
  under `"group"`.

- group_membership:

  Covariates of the group class, as names or a one-sided formula (`~ 1`,
  the default, for none); constant within the units that carry group
  classes (the `id` units, or the clusters under `cluster`).

- variance:

  For the Gaussian and negative-binomial families (an error with the
  others), whether the classes share their residual variation.
  `"varying"` (default) gives each class its own residual standard
  deviation (or negative-binomial dispersion); `"equal"` shares one, so
  the classes differ only in their coefficients. With `random` only,
  `"occasion"` gives one residual variance per occasion (a distinct
  value of `residual_time`) shared by the classes, Mplus's default for a
  growth mixture, and `"occasion_by_class"` one per occasion and class
  (see *Growth mixture models*).

- n_starts:

  Number of random starts (default 10), besides one start built from the
  residuals of a pooled regression (and, with the default `search`, half
  as many informed starts). Each start runs up to 50 EM iterations; the
  better half (at least two) continue to convergence.

- max_iter:

  Maximum EM iterations per start (default 1000).

- tol:

  Convergence tolerance (default `1e-8`), per row: EM stops when a step
  changes the log likelihood by no more than `tol` times the number of
  rows of positive weight.

- min_variance:

  Floor on a Gaussian residual variance, as a fraction of the outcome's
  variance (default `1e-6`). A start in which a class's residual
  variance reaches the floor is excluded from selection. In a growth
  mixture the same floor bounds each random effect's conditional
  variance; a random-effect variance at the floor is kept and warned
  about.

- seed:

  Optional integer seed; when given, the caller's random-number state is
  restored on exit.

- missing:

  Rows with a missing value in a variable the model uses stop the fit
  under `"error"` (default), which counts them, and are dropped under
  `"omit"`, with a `latents_rows_dropped` warning that counts them.

- select_start:

  Which start is reported: `"likelihood"` (default) the highest log
  likelihood, converged or not, and `"converged"` the highest among the
  converged starts, or among all when none converged. Starts in which a
  class emptied or a residual variance reached its floor are set aside
  under either rule.

- vcov_type:

  The covariance matrix of the estimates stored with the fit, the source
  of the standard errors and confidence intervals: `"observed"`
  (default, the inverse observed information), `"robust"` (the sandwich,
  clustered on the independent units), `"opg"` (the outer product of the
  scores) or `"none"`. Under `"none"` the fit skips the computation, and
  a table that needs standard errors computes them on request (observed
  information; the sandwich for a weighted fit). A weighted fit uses
  `"robust"` by default and accepts only `"robust"` or `"none"`.

- weights:

  Name of a numeric column holding a sampling weight per independent
  unit (per row without `id`, per unit with it): pseudo maximum
  likelihood with robust standard errors. A unit of weight zero is
  absent from the fit and every criterion but keeps its row and
  posterior. `NULL` (default) weights every unit equally.

- random:

  `NULL` (default), or the random effects within classes: names such as
  `"time"` (a random intercept and a random slope on time) or
  `"intercept"`, or a one-sided formula such as `~ 1 + time`
  (`~ 0 + time` for a slope alone). Giving `random` fits a growth
  mixture model; it needs the Gaussian family, `id` and
  `class_level = "group"`. See *Growth mixture models*.

- random_covariance:

  With `random`, the covariance matrix of the random effects: one per
  class (`"varying"`, default), one shared (`"equal"`,
  `lcmm::hlme(nwg = FALSE)`), or a shared matrix times a class-specific
  scale, the last class's scale one (`"proportional"`, `nwg = TRUE`).

- random_diagonal:

  With `random`: `FALSE` (default) estimates the covariances between the
  random effects; `TRUE` sets them to zero, so the random effects are
  uncorrelated (`idiag = TRUE` in lcmm).

- cluster:

  Column grouping the units of `id` into clusters, such as schools, for
  the multilevel growth mixture model (with `random`): each cluster
  belongs to one of `n_group_classes` group classes, which sets the
  trajectory-class probabilities of its persons. The clusters are the
  independent units of the likelihood, the standard errors and the BIC.
  `NULL` (default) has no cluster level. Not combined with `weights`.
  See *Growth mixture models*.

- residual_correlation:

  With `random`, how the residuals of one unit are correlated over time.
  `"none"` (default) keeps them independent. `"ar"` adds a
  continuous-time autoregressive process with covariance
  `sd^2 * exp(-rate * |t - s|)` between times `t` and `s`
  (`lcmm::hlme(cor = AR(time))`); `"brownian"` adds Brownian motion with
  covariance `sd^2 * min(t, s)` (`cor = BM(time)`). The process is
  shared by the classes. One the data cannot separate from the residual
  variance or the random effects stays on its bound, warns, and has no
  standard error. These fits refine one class placement from the model
  without the process; `n_best_replicated` is `NA`, and `"starts"`
  reports the correlated fit rather than the initialization's
  replication count.

- residual_time:

  Numeric time column of the residual process, or, with
  `variance = "occasion"` or `"occasion_by_class"`, the column whose
  distinct values are the occasions; default the first numeric variable
  in `random`, otherwise in the predictors. Brownian motion needs
  non-negative times. Given without `residual_correlation` or an
  occasion `variance`, it is an error.

- thresholds:

  For the ordinal family (an error with the others): thresholds per
  class (`"varying"`, default), or one set shared by the classes
  (`"equal"`), which then differ in level by a class intercept, the
  first class's zero. The second is Mplus's latent class growth model of
  an ordinal outcome (User's Guide example 8.10). See *Families*.

- inflation:

  For the zero-inflated families (an error with the others): a
  zero-inflation probability per class (`"varying"`, default) or one
  shared (`"equal"`). See *Families*.

- inflation_covariates:

  For the zero-inflated families: `NULL` (default), or variable names or
  a one-sided formula (`~ x1 + x2`, or `~ time` for a trend over
  occasions) regressing the logit of the zero-inflation probability on
  covariates. The slopes are shared by the classes; the intercept
  follows `inflation`. See *Families*.

- defaults:

  Whose defaults fill in the arguments the call leaves out, as in
  [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) (*Program
  defaults*): `"latents"` (default) or, for a growth mixture (`random`),
  `"mplus"`, Mplus 9.1's growth mixture: `variance = "occasion"`,
  `random_covariance = "equal"` (the random effects' covariances free,
  the matrix shared by the classes) and `missing = "omit"` (a person's
  missing occasions are left out, as Mplus's full-information likelihood
  does with wide data; Mplus also drops a person missing a covariate,
  latents only that row). An argument given in the call wins;
  `get_results(fit, "defaults")` lists what the preset set. Not covered:
  covariate effects on the growth factors, equal across the classes in
  Mplus, are stated with `common`, and Mplus's MLR standard errors are
  `vcov_type = "robust"` without the factor n/(n - 1). `"mplus"` without
  `random` has no audited default and is refused.

- search:

  The set of starting partitions. `"random"` is the residual start and
  `n_starts` random partitions of the units, the search of versions up
  to 1.4.19 (with `acceleration = "none"`, their fits exactly).
  `"informed"` (default from 1.4.20) adds `ceiling(n_starts / 2)`
  informed starts, each a k-means clustering of the units on their own
  data (under `class_level = "group"` a person's least-squares level and
  slopes on the class-specific predictors, on the link scale; a row's
  pooled-regression residual otherwise) and the membership covariates,
  all standardized, plus normal noise of standard deviation 0.5. They
  are screened among themselves on their own random-number stream, so
  the other starts are exactly those of `"random"`, and one is reported
  only where it beats the best other start by more than the replication
  tolerance (1e-6 per observation, within which two starts count as one
  maximum). Random partitions ignore the covariates and start every
  class on one trajectory, so they can all end at one local maximum (in
  a latent class growth model with a class covariate, 300 of 300 ended
  2.3 log-likelihood units below the maximum Mplus and Latent GOLD
  reach). `get_results(fit, "starts")` gives the kind of each start.

- acceleration:

  How EM is run, as in
  [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md).
  `"squarem"` (default from 1.5.7) accelerates it with SQUAREM (Varadhan
  and Roland, 2008) in the unconstrained coordinates, which usually
  needs a half to a quarter of the iterations and ends nearer the
  maximum; a cycle is kept only where it ends no lower than two plain EM
  steps. `"none"` is plain EM, which reproduces the fits of versions up
  to 1.5.6 except zero-inflated ones (inner steps changed in 1.5.7; same
  maxima). A growth mixture (`random`) seeds its own EM and quasi-Newton
  finish with plain EM either way.

- censoring:

  Where a `"censored_normal"` outcome is censored: at its observed
  minimum (`"below"`, the default: a floor), its observed maximum
  (`"above"`: a ceiling) or both. A value at a censoring point says only
  that the outcome lies at or beyond it. Refused with any other family.

- link:

  The link of a `"binomial"` or `"ordinal"` outcome: `"logit"` (the
  default) or `"probit"`, under which the response probability is the
  standard normal distribution function of the linear predictor (a
  probit regression, or an ordered probit with thresholds). `"probit"`
  is refused with any other family. Probit coefficients have no ratio
  scale, so their coefficient table has no `exp_estimate` column.

- known_class:

  `NULL` (default), or a column of `data` holding an observed grouping
  of the units of `id` (Mplus `KNOWNCLASS`), the same at every occasion
  of a unit. Needs `id` and `class_level = "group"`; the result is a
  `latents_known_mixture`, described in
  [known-classes-mixture](https://pak.dynasite.org/latents/reference/known-classes-mixture.md).

- invariance:

  With `known_class`, what is equal across the known classes:
  `"measurement"` (default; the class trajectories, class sizes free),
  `"full"`, `"variances"` (trajectories free too, variances and
  random-effect covariance shared) or `"none"`. See
  [known-classes-mixture](https://pak.dynasite.org/latents/reference/known-classes-mixture.md).

## Value

A fitted model of class `latents_mixture_regression`, or of class
`latents_growth_mixture` when `random` is given. Printing it shows the
fit, the classes and the coefficients.
[`get_results()`](https://pak.dynasite.org/latents/reference/get_results.md)
returns its tables by name. `"coefficients"` (also `as.data.frame(fit)`)
has one row per class and term (and category, for a nominal outcome)
with the estimate, standard error, confidence limits and p-value.
`"classes"` has each class's share, assigned rows, average posterior
probability and residual standard deviation; `"membership"` the
membership coefficients; `"fit"` the log likelihood, number of
parameters, AIC, BIC, SABIC, ICL and entropy; `"assignments"` each row's
(or unit's) most likely class and posteriors; `"starts"` the log
likelihood and convergence of every start. A regression mixture also has
`"fitted"`, `"classification"`, `"groups"` and `"group_classes"`; a
growth mixture has `"random"` (the random-effect variances),
`"random_effects"`, `"trajectories"` and `"individual"`, and with
occasion-specific residual variances `"residual_variances"` (one row per
occasion, and class).
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (and
[`plot_trajectories()`](https://pak.dynasite.org/latents/reference/plot_trajectories.md),
[`plot_coefficients()`](https://pak.dynasite.org/latents/reference/plot_coefficients.md)),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html) and
[`nobs()`](https://rdrr.io/r/stats/nobs.html) apply. The within-class
coefficients are conditional associations under the specified model, not
causal effects; check the starts table and the classification
diagnostics before reading substance into the classes.

## Conditions

Errors: `latents_bad_argument` for an argument value or combination that
is not accepted (for example `class_level = "group"` without `id`,
`variance` with a family that has none, `thresholds = "equal"` without
`family = "ordinal"`, `link = "probit"` with a family other than
`"binomial"` or `"ordinal"`,
[`offset()`](https://rdrr.io/r/stats/offset.html) with
`family = "nominal"`, `random` without `class_level = "group"`, an
occasion `variance` without `random` or with `residual_correlation`, or
a `defaults` preset without an audited default for the model);
`latents_bad_data` for a variable that `data` does not have, an outcome
the family cannot take, or occasions observed on too few persons;
`latents_missing_data` for missing values under `missing = "error"`;
`latents_not_identified` for the models listed under *Families*;
`latents_no_valid_start` when a class emptied or a variance collapsed in
every start; `latents_unsupported_weights` for a weighted fit asked for
a `vcov_type` other than `"robust"` or `"none"`, or combined with
`cluster`.

Warnings: `latents_unconverged` when the reported start did not
converge; `latents_degenerate_start` when some starts were set aside;
`latents_rows_dropped` for rows left out under `missing = "omit"`;
`latents_random_boundary` for a random-effect variance at its floor.

## Nesting

- `id = NULL`:

  Each row is an independent unit.

- `class_level = "group"`:

  All rows of a unit share a class, the regression mixture for repeated
  measures (`flexmix(y ~ x | id)`); a unit's likelihood is the product
  of its rows' densities.

- `class_level = "observation"` with `id` and `n_group_classes >= 2`:

  Each row has its own class, and a group class of its unit sets the
  class probabilities. With `n_group_classes = 1`, `id` clusters the
  robust standard errors and is the unit of `weights`.

## Growth mixture models

With repeated measurements (`id`, `class_level = "group"`) and time in
`formula`, the classes are trajectories: without random effects a latent
class growth model, with `random` a growth mixture model. For unit `i`
in class `k`,

\$\$y_i = X_i \beta_k + Z_i b_i + e_i, \quad b_i \sim N(0, G_k), \quad
e_i \sim N(0, \sigma_k^2 I),\$\$

with `Z` the design of `random`. Random effects need the Gaussian
family, `id`, `class_level = "group"` and, for a random intercept,
repeated rows in at least some units. With `residual_correlation`, `e_i`
also carries the autoregressive or Brownian process over
`residual_time`.

With `variance = "occasion"`, `e_i ~ N(0, diag(sigma^2_t))`: each
occasion `t` has its own residual variance, shared by the classes, as in
Mplus's growth mixture (outcomes `y1`, ..., `yT` in wide form are the
occasions); `"occasion_by_class"` gives each class its own as well. The
occasions are the distinct values of `residual_time` (by default the
time variable of `random`), and a person missing an occasion contributes
only the occasions they have. Each occasion must be observed on at least
a tenth of the persons, and on two (Mplus's default minimum coverage): a
time measured almost continuously is refused (`latents_bad_data`).
Occasion variances are not combined with `residual_correlation`
(`latents_bad_argument`). The variances are in
`get_results(fit, "residual_variances")`.

With `cluster`, persons are nested in clusters and each cluster belongs
to a group class `h` that sets the trajectory-class logits of its
persons (a class-specific intercept with shared covariate slopes):

\$\$L = \prod_j \sum_h \omega_h \prod\_{i \in j} \sum_k \pi\_{k\|h}
f_k(y_i)\$\$

`group_membership` names cluster-level covariates of the group class;
the group classes are in `get_results(fit, "group_classes")` and
`"clusters"`. With `n_group_classes = 1` the fit is comparable by BIC
with fits that add group classes.

## Families

`"gaussian"`: identity link, a residual standard deviation per class or
one shared. `"binomial"`: logit link, or with `link = "probit"` the
probit \\P(Y = 1 \mid x, k) = \Phi(x'\beta_k)\\ (Bliss, 1934); the
outcome is 0/1, logical, a two-level factor (second level the success)
or `cbind(successes, failures)`. `"poisson"`: log link,
[`offset()`](https://rdrr.io/r/stats/offset.html) honoured.
`"negative_binomial"`: log link, NB2 (variance `mu + alpha * mu^2`) with
a dispersion per class or one shared; a dispersion estimated at zero is
the Poisson limit, reported with a warning and no standard error.
`"zero_inflated_poisson"`: in each class a count is a structural zero
with probability `inflation`, and otherwise Poisson with a log link
(Lambert, 1992), so the class mean is `(1 - inflation) * exp(eta)`. Each
class has its own `inflation`, or all share one (`inflation = "equal"`).
One estimated at 0 is a class with no excess zeros, reported with a
warning and no standard error. A probability per class needs several
outcomes per class assignment (`id` with `class_level = "group"`) or a
`membership` covariate; otherwise the fit is refused with
`latents_not_identified`. `inflation_covariates` regresses the logit of
the probability on covariates, with slopes shared by the classes:
`logit(inflation) = a_k + w * g` for one covariate `w` with slope `g`,
and `a_k` the class's (or the shared) intercept. This is the default of
Mplus (`u#1 ON x` in `%OVERALL%`, the inflation intercept equal across
classes as `inflation = "equal"`; User's Guide examples 7.2 and 8.11).
`get_results(fit, "inflation")` gives the logits; the classes table
gives each class's probability averaged over its rows.
`"zero_inflated_negative_binomial"`: the same structural zero over NB2
counts (Greene, 1994), with the dispersion of `"negative_binomial"`.

`"censored_normal"`: a latent normal outcome with an identity link and a
residual standard deviation per class or one shared (`variance`),
observed at the censoring point when it lies beyond it (Tobin, 1958): a
value at the point contributes the probability of lying beyond it, any
other value the normal density. The points are the observed minimum and
maximum, as Mplus takes them (`CENSORED ARE y (b)` and `(a)`), on the
sides `censoring` names. The coefficients and the residual standard
deviation are those of the latent outcome; the class mean (fitted
values) is the mean of the censored outcome. With a time predictor, `id`
and `class_level = "group"` it is the censored-normal trajectory model
of PROC TRAJ (`CNORM`).

`"ordinal"`: a cumulative-logit (proportional-odds) regression within
each class, \\P(Y \le c \mid x, k) = \mathrm{plogis}(t\_{kc} -
x'\beta_k)\\, with ordered thresholds per class in place of the
intercept and the sign convention of
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html): a positive
slope raises the probability of a higher category. The outcome is an
ordered factor, a factor (levels in order) or whole numbers; the
categories are those observed, at least two. The formula keeps its
intercept, which the thresholds replace. Thresholds appear in the
coefficient table as `"threshold:<lower>|<upper>"`, and `exp_estimate`
of a slope is a cumulative odds ratio. The class mean of an ordinal
outcome (fitted values, trajectories) is the expected category score
with categories scored 1 to C; `predict(type = "probabilities")` gives
the category probabilities. With `link = "probit"` it is the ordered
probit, \\P(Y \le c \mid x, k) = \Phi(t\_{kc} - x'\beta_k)\\, the
parameterization of `MASS::polr(method = "probit")`, of Mplus's
`LINK = PROBIT` (whose thresholds are these) and of Latent GOLD's
`probit` dependent variables.

`"nominal"`: a multinomial (baseline-category) logit regression within
each class (McFadden, 1974), \\\log P(Y = c \mid x, k) / P(Y = 1 \mid x,
k) = x'\beta\_{kc}\\ for every category \\c\\ but the first, which is
the reference, as in
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html). The
outcome is a factor (levels in order), text (sorted) or whole numbers;
the categories are those observed, at least two, and none may contain
`:`, which separates category and term in a coefficient's name. A class
has a coefficient for every term and category but the first, and a
`common` term one per category, shared by the classes; the coefficient
table has a `category` column naming the category each row compares with
the reference, and `exp_estimate` of a slope is that odds ratio.
[`offset()`](https://rdrr.io/r/stats/offset.html) is refused: it would
have no single linear predictor to enter. A nominal outcome has no class
mean: [`predict()`](https://rdrr.io/r/stats/predict.html) gives each
row's category probabilities (`type = "response"`, under its class
mixture; `"class_response"` and `"probabilities"`, under every class),
`get_results(fit, "fitted")` the observed and most probable categories
with the posterior-weighted probability of the observed one, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) the classes'
category probabilities along a numeric predictor (trajectory views are
refused with `latents_bad_argument`).

With `thresholds = "equal"` the classes share the thresholds and differ
in level, \\P(Y \le c \mid x, k) = \mathrm{plogis}(t_c - a_k -
x'\beta_k)\\ with \\a_1 = 0\\: \\C - 1 + K - 1\\ threshold and level
parameters instead of \\(C - 1) K\\. The shared thresholds appear once,
under class `"common"`, and each class but the first has an
`"(Intercept)"`, its level against the first class's; a positive
intercept raises the probability of a higher category. With a time
predictor and `class_level = "group"` this is Mplus's latent class
growth model of an ordinal outcome, whose thresholds are held equal
across classes and whose last class has the zero level.

Identification. Call the thing that carries a class the unit: a row, or
an `id` group under `class_level = "group"`. An ordinal mixture whose
units have one outcome each and no predictors is not identified (a
mixture of categorical distributions is itself one) and is refused, as
is such a nominal mixture. A binary mixture with one trial per unit
(rows of zero trials aside), and an ordinal or nominal one with one
outcome per unit and two categories, are refused too: whether such a
model is identified depends on the covariate design, which the package
does not assess. Give each unit several outcomes
(`class_level = "group"`) or, for binomial, counts with more than one
trial per row. A single-level ordinal or nominal mixture is also refused
when it has more free parameters than the distinct covariate patterns of
its rows of positive weight can identify. Groups of one row each count
as rows. Repeated binary, ordinal or nominal outcomes without predictors
must also have enough distinct response-count patterns to identify the
class parameters, and repeated ordinal or nominal ones at least three
outcomes from some unit: with two, the class probabilities are not
identified (Kruskal, 1977; Allman, Matias and Rhodes, 2009). A growth
model is refused when its random-effects and residual covariance
components cannot be separated by the observed designs. With
class-specific residual variances, two common waves do not identify an
unrestricted random intercept and slope covariance. A diagonal
covariance can be identified there, as can proportional class
covariances with a shared residual variance.

Unused factor levels in membership and random-effects formulas are
dropped before fitting. In output tables, an identifier whose name
conflicts with a result column is prefixed with `id_` or `cluster_` (for
example, an `id = "class"` column is returned as `id_class`, beside the
latent `class`). A numeric suffix is added if that name is also
occupied.

Every refusal and warning is a classed condition;
[latents-conditions](https://pak.dynasite.org/latents/reference/latents-conditions.md)
lists them.

## References

Allman, E. S., Matias, C., & Rhodes, J. A. (2009). Identifiability of
parameters in latent structure models with many observed variables. The
Annals of Statistics, 37(6A), 3099-3132.

Bliss, C. I. (1934). The method of probits. Science, 79(2037), 38-39.

Greene, W. H. (1994). Accounting for excess zeros and sample selection
in Poisson and negative binomial regression models. NYU Working Paper
EC-94-10.

Kruskal, J. B. (1977). Three-way arrays: Rank and uniqueness of
trilinear decompositions, with application to arithmetic complexity and
statistics. Linear Algebra and its Applications, 18(2), 95-138.

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. Technometrics, 34(1), 1-14.

McFadden, D. (1974). Conditional logit analysis of qualitative choice
behavior. In P. Zarembka (Ed.), Frontiers in Econometrics (pp. 105-142).
Academic Press.

Tobin, J. (1958). Estimation of relationships for limited dependent
variables. Econometrica, 26(1), 24-36.

Varadhan, R., & Roland, C. (2008). Simple and globally convergent
methods for accelerating the convergence of any EM algorithm.
Scandinavian Journal of Statistics, 35(2), 335-353.

## See also

[`enumerate_regressions()`](https://pak.dynasite.org/latents/reference/enumerate_regressions.md)
to compare numbers of classes;
[`plot_trajectories()`](https://pak.dynasite.org/latents/reference/plot_trajectories.md),
[`plot_coefficients()`](https://pak.dynasite.org/latents/reference/plot_coefficients.md)
and, for fits that classify persons,
[`plot_classification()`](https://pak.dynasite.org/latents/reference/plot_classification.md);
[known-classes-mixture](https://pak.dynasite.org/latents/reference/known-classes-mixture.md)
for `known_class`.

## Examples

``` r
fit <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
                          n_starts = 3, seed = 1)
fit
#> Mixture of gaussian regressions: 2 classes (one class per row)
#> score ~ hours
#> 900 rows | log likelihood -3144.0073 | BIC 6335.63 | entropy 0.443
#> Converged: TRUE | iterations: 26 | best likelihood reached by 6 of 6 completed starts (6 run)
#> 
#> Classes
#> 
#> Class    Share  Expected  Rows assigned  Avg. posterior  Residual SD
#> -------  -----  --------  -------------  --------------  -----------
#> Class 1  0.564    507.90            573           0.789         5.24
#> Class 2  0.436    392.10            327           0.829         6.89
#> 
#> Regression coefficients (95% CI)
#> 
#> Class    Term       Estimate          95% CI      p
#> -------  ---------  --------  --------------  -----
#> Class 1  Intercept     34.36  [32.95, 35.77]  <.001
#> Class 1  hours          4.56  [ 4.36,  4.77]  <.001
#> Class 2  Intercept     54.91  [52.76, 57.05]  <.001
#> Class 2  hours          0.81  [ 0.47,  1.14]  <.001
#> 
#> Every table: get_results(x, what = ), e.g. "classes", "membership", "fit", "assignments".
as.data.frame(fit)
#> Regression coefficients (95% CI)
#> 
#> Class    Term       Estimate          95% CI      p
#> -------  ---------  --------  --------------  -----
#> Class 1  Intercept     34.36  [32.95, 35.77]  <.001
#> Class 1  hours          4.56  [ 4.36,  4.77]  <.001
#> Class 2  Intercept     54.91  [52.76, 57.05]  <.001
#> Class 2  hours          0.81  [ 0.47,  1.14]  <.001
get_results(fit, "classes")
#> Classes
#> 
#> Class    Share  Expected  Rows assigned  Avg. posterior  Residual SD
#> -------  -----  --------  -------------  --------------  -----------
#> Class 1  0.564    507.90            573           0.789         5.24
#> Class 2  0.436    392.10            327           0.829         6.89

# One class per student, several rows per student:
by_student <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
                                 id = "student", class_level = "group",
                                 n_starts = 3, seed = 1)
get_results(by_student, "fit")
#> Model fit
#> 
#> Family          gaussian
#> Nesting         group
#> Classes         2
#> Group classes   1
#> Observations    900
#> Groups          150
#> Parameters      7
#> Log likelihood  -3177.76
#> AIC             6369.52
#> BIC             6390.60
#> SABIC           6368.44
#> ICL             6451.29
#> Entropy         0.708
#> Smallest class  46.9%
#> Converged       yes

# \donttest{
# Students nested in schools, each school in one of two group classes:
schools <- mixture_regression(score ~ wave, growth_schools, n_classes = 2,
                              id = "student", class_level = "group",
                              random = "wave", random_covariance = "equal",
                              cluster = "school", n_group_classes = 2,
                              n_starts = 2, seed = 1)
get_results(schools, "group_classes")
#> Group classes: trajectory classes within each
#> 
#> Group class    Class    Probability     SE  Share of clusters  Clusters
#> -------------  -------  -----------  -----  -----------------  --------
#> Group class 1  Class 1        0.842  0.024              0.544        22
#> Group class 1  Class 2        0.158  0.024              0.544        22
#> Group class 2  Class 1        0.233  0.030              0.456        18
#> Group class 2  Class 2        0.767  0.030              0.456        18
# }
```
