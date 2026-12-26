#' Fit a mixture regression model in which the relationship between an outcome and its predictors differs across latent classes
#'
#' @description
#' `mixture_regression()` fits a mixture of class-specific regressions in which
#' the relationship between an outcome and its predictors differs across latent
#' classes. Researchers use it when unobserved subgroups have different outcome
#' levels, different predictor slopes, or different trajectories over time.
#' Maximum likelihood estimates the regression parameters and class
#' probabilities jointly. For example, a researcher might study whether study
#' hours relate differently to exam scores across two unobserved student
#' groups.
#'
#' @section When to use it:
#' Use `mixture_regression()` when your outcome data may come from unobserved
#' subgroups with distinct regression relationships, levels, or trajectories
#' over time. Predictors in `formula` explain variation within each class,
#' while covariates in `membership` explain who belongs to which class. A
#' standard regression assumes one slope and one intercept for everyone,
#' whereas this model lets both differ across classes.
#'
#' With repeated measures and a time predictor, the classes become
#' trajectories, and adding `random` introduces within-class variation around
#' them as a growth mixture model. You can also share selected slopes across
#' classes with `common`, or attach membership to a whole unit instead of each
#' row using `class_level`.
#'
#' @section How to ask for it:
#' ```
#' fit <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
#'                           n_starts = 3, seed = 1)
#' ```
#'
#' Every option that changes this model is listed under Arguments.
#'
#' @section Reading the result:
#' Printing the fit shows the model summary, classes, and coefficients, while
#' [get_results()] extracts named tables for closer inspection. The main tables
#' are `"coefficients"`, `"classes"`, `"membership"`, and `"fit"`.
#'
#' Each row of `"coefficients"` gives a parameter estimate, standard error,
#' confidence limits, and p-value for a class, term, and (for nominal outcomes)
#' category. In `"classes"`, read the class shares, assigned rows, average
#' posterior probability, and residual standard deviation. In `"fit"`, read the
#' log likelihood, parameter count, information criteria, and entropy.
#'
#' Within-class coefficients represent conditional associations under the
#' specified model rather than causal effects. Inspect the `"starts"` table and
#' classification diagnostics before interpreting classes.
#'
#' @section Requirements:
#' The call requires a two-sided `formula` (or list of formulas), a `data`
#' frame, and a positive integer `n_classes`. When `class_level = "group"`,
#' `known_class`, or more than one group class is requested, `id` must be
#' provided. Options that cannot be combined are named with each option under
#' Arguments and Technical details.
#'
#' @section Technical details:
#' ## The model
#'
#' In a mixture regression, each latent class has its own regression
#' relationship between the outcome and the predictors in `formula`. A
#' multinomial logit, a regression of the class on covariates with the first
#' class as reference, models class membership using `membership`.
#'
#' How rows and units relate depends on `id` and `class_level`:
#'
#' * When `id` is `NULL`, each row is an independent unit.
#' * Under `class_level = "group"`, all rows of a unit share one class. The
#'   unit likelihood multiplies its rows' densities, as in
#'   `flexmix(y ~ x | id)`.
#' * Under `class_level = "observation"` with `id` and `n_group_classes >= 2`,
#'   each row has its own class, while the unit's group class sets row class
#'   probabilities.
#' * With `n_group_classes = 1`, `id` clusters robust standard errors and
#'   defines the unit of `weights`.
#'
#' ## Growth mixtures
#'
#' With repeated measures (`id`, `class_level = "group"`) and time in
#' `formula`, classes represent trajectories. Without random effects this is a
#' latent class growth model; `random` makes it a growth mixture.
#'
#' For unit `i` in class `k`, the growth mixture writes
#' `y_i = X_i beta_k + Z_i b_i + e_i`. Here `b_i ~ N(0, G_k)` are the random
#' effects, `e_i ~ N(0, sigma_k^2 I)` are the residuals, and `Z_i` is the
#' design of `random`.
#'
#' A Gaussian random intercept requires repeated observations in at least some
#' units so it is distinguishable from residual variance. With another family
#' the random effects enter its linear predictor and are integrated numerically
#' (see growth-integration).
#'
#' Under occasion-specific variances, `e_i ~ N(0, diag(sigma^2_t))` across
#' distinct values of `residual_time`, with class-specific values under
#' `"occasion_by_class"`. Each occasion must appear on at least one-tenth of
#' persons and at least two persons. A time measured almost continuously is
#' therefore refused. A person missing an occasion contributes only the
#' occasions they have. Occasion variances cannot be combined with
#' `residual_correlation`.
#'
#' ## Correlated residuals
#'
#' With `residual_correlation`, `e_i` also carries the autoregressive or
#' Brownian process over `residual_time`. A process that the data cannot
#' separate from the residual variance or the random effects stays on its
#' bound, with a warning and no standard error.
#'
#' Each fit refines one class placement from the uncorrelated model, sets
#' `n_best_replicated` to `NA`, and records the correlated fit in `"starts"`.
#'
#' ## Classes of clusters
#'
#' With `cluster`, the likelihood is
#' `prod_j sum_h omega_h prod_(i in j) sum_k pi_(k|h) f_k(y_i)`. The group
#' class `h` of a cluster sets the trajectory-class logits of its persons
#' through its own intercepts, while covariate slopes are shared.
#'
#' The group classes are in `get_results(fit, "group_classes")` and
#' `"clusters"`. A fit with `n_group_classes = 1` is comparable by BIC with
#' fits that add group classes.
#'
#' ## Random effects of clusters
#'
#' `cluster_random` needs a Gaussian growth mixture with `id`,
#' `class_level = "group"`, `random`, and `cluster`. The growth classes stay
#' with the persons. `as.data.frame(fit, what = )` returns the `"estimates"`,
#' `"persons"`, `"clusters"`, and `"fit"` tables.
#'
#' Under `"intercept"`, the random intercept of the clusters has one variance
#' for all classes, and `variance` may take any of its values.
#' `integration_points` is an odd number, by default 31. Two options extend
#' this model:
#'
#' * `random_membership = TRUE` adds an independent normal effect of the
#'   clusters on the class logits of their persons. It has a loading per class,
#'   the first 0. With two classes the squared loading is the variance of the
#'   class logit between clusters.
#' * `n_group_classes` above 1 gives the clusters classes that shift the growth
#'   intercept, with `group_membership` as their covariates. The first class
#'   has the lowest intercept and a shift of 0.
#'
#' Both effects are then integrated by a product rule of `integration_points`
#' points each. Without `integration_points`, that rule starts at 31 points. It
#' is doubled (61, 121) for as long as doubling moves the log likelihood at the
#' estimates by more than `1e-5`. A cluster covariate of the class logits goes
#' in `membership`.
#'
#' Under `"slope"`, the clusters have a correlated normal random intercept and
#' slope on the two growth factors of their persons. The model needs
#' `n_classes = 1`, `random = ~ 1 + time`, and one residual variance. Given its
#' class a cluster is multivariate normal, so `integration_points` does not
#' apply.
#'
#' `n_group_classes` above 1 gives the clusters classes that shift the means of
#' both growth factors, with the same order and covariates as above. They are
#' searched from `n_starts` divisions of the clusters by their effects under
#' one class.
#'
#' Under `"slope"`, `vcov_type` may be one of these:
#'
#' * `"observed"`.
#' * `"robust"`, the sandwich with the clusters as independent units, which is
#'   Mplus's MLR.
#' * `"none"`.
#'
#' The estimates table of a `"slope"` fit holds the fixed coefficients and the
#' variances of the persons' and the clusters' effects. With classes of
#' clusters it adds their means of the growth factors (`cluster_class_mean`),
#' shifts, logit coefficients, and shares. The `"clusters"` table gains
#' `slope_effect` and `slope_sd`.
#'
#' ## Slope regressed on the intercept
#'
#' With `slope_on_intercept = TRUE`, the regression of the slope factor
#' replaces the covariance of the two factors. The intercept factor of a person
#' is their random intercept plus the fixed terms that are constant within the
#' person and vary within their cluster. A cluster covariate and the cluster's
#' effects are not part of it.
#'
#' In cluster class `g` the slope of a person is `s_g` times that factor, plus
#' the slope's own fixed terms, the cluster's part, and a residual. The
#' estimates table then has one `slope_on_intercept` row per cluster class. The
#' `random_variance` of the slope is its residual variance given the intercept
#' factor. The coefficient of a slope-by-person-covariate term is likewise the
#' direct effect given the intercept factor.
#'
#' With one cluster class the model is a reparameterization of the one with a
#' covariance. This is Mplus's `s | sw ON iw` with a mean of `s` for each
#' between-level class and its variance at 0 (User's Guide example 10.8).
#'
#' ## Transformation of a curvilinear outcome
#'
#' A score with a ceiling or a floor can be transformed while the growth
#' mixture is estimated, and the growth mixture is then the model of the
#' transformed outcome. This is the latent process mixed model of Proust-Lima,
#' Philipps and Liquet (2017), as `lcmm::lcmm()` fits it. The options of `link`
#' are:
#'
#' * `"beta"`: The beta distribution function, with two shape parameters, of
#'   the outcome rescaled to its range. The range is widened at each end by
#'   half the smallest distance between two values, and by at least a 200th of
#'   the range.
#' * `"splines"`: Integrated quadratic M-splines, smooth curves that never
#'   decrease, on five equidistant knots.
#' * `"<n>-equi-splines"`: The same with `n` knots placed equidistantly (lcmm's
#'   name).
#' * `"<n>-quant-splines"`: The same with `n` knots at the quantiles of the
#'   outcome (lcmm's name).
#'
#' The transformed outcome lies between 0 and 1; the spline one is 0 at the
#' smallest outcome and 1 at the largest. Coefficients, variances,
#' trajectories, and predictions are on that scale. The log likelihood is that
#' of the outcome itself, so it compares with the fit of the untransformed
#' outcome.
#'
#' `get_results(x, "link")` gives the estimated transformation, and the
#' standard errors of the growth parameters carry its estimation.
#'
#' A transformation requires `class_level = "group"` and `variance = "varying"`
#' or `"equal"`. The model of lcmm is `"equal"`, and its `"thresholds"` link is
#' `family = "ordinal"` with `link = "probit"`. A transformation cannot be
#' combined with:
#'
#' * `cluster` or `random_membership`.
#' * `weights` or a sampling design.
#' * `known_class`, `constraints`, `restrict`, or `training`.
#' * `residual_correlation` or `dropout`.
#'
#' ## Order restrictions and training data
#'
#' In `restrict`, a design column takes `"positive"` or `"negative"` for the
#' sign of its coefficient. A factor predictor takes `"increasing"` or
#' `"decreasing"` for its effect across its levels, in their order. A
#' class-specific term is restricted in every class.
#'
#' A coefficient on its bound has no standard error, and remaining standard
#' errors are conditional on active bounds while parameter counts stay
#' unchanged. `get_results(fit, "restrictions")` lists the bounds, with
#' `active` marking those the estimate is on.
#'
#' In `training`, one column holds class numbers, with `NA` where the class is
#' unknown. Otherwise there is one weight per row and class:
#'
#' * A weight of 0 excludes the row from that class, so a 0/1 row allows a
#'   subset of the classes.
#' * Other non-negative weights are prior weights of the row's classes.
#' * A row of ones, or of `NA`, is unrestricted.
#'
#' Posteriors are multiplied by the weights and renormalized, and the classes
#' keep the numbers given. `get_results(fit, "training")` lists each row's
#' `status` and weights.
#'
#' One use is the complier average causal effect mixture. The coefficient of a
#' treatment is fixed at 0 in one class with `constraints`, and the class is
#' known for the treated.
#'
#' `training` cannot be combined with:
#'
#' * `id`-level classes, `cluster`, or `known_class`.
#' * `random` or `random_membership`.
#' * `weights`.
#' * multiple outcomes or survival families.
#'
#' ## Dropout model
#'
#' `dropout` serves as a sensitivity analysis for occasions not missing at
#' random. Occasions are the distinct values of the time variable: the first
#' numeric variable of `random`, or else of the predictors in `formula`. A
#' person leaves at the first occasion after the last observed one.
#'
#' * `"class"` gives each class its own hazard of leaving at each occasion, the
#'   probability of leaving then for a person still observed (latent-class
#'   dropout; Roy, 2003; Muth\enc{é}{e}n et al., 2011).
#' * `"trend"` gives each class a hazard whose logit is linear in time.
#' * `"selection"` is the selection model of Diggle and Kenward (1994) with
#'   classes. The logit also depends on the outcome at the previous occasion
#'   and on the current one. Where the person has left, the current outcome is
#'   integrated over its distribution by Gauss-Hermite quadrature. Every person
#'   must be observed at every occasion up to their last. The model takes no
#'   offset and no occasion-specific residual variances.
#'
#' The returned fit remains the missing-at-random fit, and [get_results()]
#' returns the dropout summaries:
#'
#' * `"dropout"`: The hazards by class and occasion, with standard errors
#'   except under `"selection"`.
#' * `"dropout_coefficients"`: The coefficients of the dropout model on the
#'   logit scale.
#' * `"dropout_comparison"`: The growth parameters with and without the dropout
#'   model.
#' * `"dropout_fit"`: Its log likelihood and convergence.
#'
#' ## Sampling design and replicate weights
#'
#' The sampled units are the rows, or the `id` groups when `id` is given. This
#' is Mplus `TYPE = COMPLEX` with `STRATIFICATION`, `FINITE`, and
#' `SUBPOPULATION`. The estimates are those of the fit without the design, or
#' of the rows of the subpopulation.
#'
#' The standard errors are design-based: the sandwich, with unit scores
#' centered within strata. `vcov_type` can only be `"robust"` or `"none"`.
#'
#' A design is fitted with one group class, for a regression mixture and for a
#' growth mixture with normal random effects (`random` with
#' `family = "gaussian"`). It cannot be combined with:
#'
#' * `known_class`, `constraints`, `restrict`, or `training`.
#' * `cluster` or `dropout`.
#' * several outcomes, or the survival and two-part families.
#' * the bootstrap.
#'
#' With `replicate_weights`, the model is refitted under each set of weights
#' from the original estimates, or from the fit's own starts where that start
#' does not converge. Classes are matched by posterior membership. The
#' covariance is `sum_r scale_r (theta_r - theta) t(theta_r - theta)` on the
#' `coef()` scale. `vcov()`, `confint()`, `summary()`, and the tables of
#' [get_results()] then report it, and no other covariance is formed.
#'
#' Replicate weights carry the design, so `strata` and `fpc` are not given with
#' them, while `subpopulation` can be. They take the same models as `strata`.
#'
#' A replicate that does not converge or cannot be matched stops the call.
#' Replicates with average posterior overlap below 0.85 are counted in a
#' warning and retained in the covariance. Mplus does not take replicate
#' weights with a mixture model.
#'
#' ## Integration
#'
#' Numerical integration, approximating an integral by a weighted sum over
#' chosen points, is used in three cases: non-Gaussian growth mixtures,
#' multilevel-random fits, and `cluster_random = "intercept"`.
#' `integration_points` sets the number of points, as described under
#' Arguments. The page growth-integration describes the first case, and Random
#' effects of clusters above the third.
#'
#' ## Starting values
#'
#' Estimation combines a pooled-residual start, informed starts, and `n_starts`
#' random starts. Each random start runs up to 50 EM iterations, and the better
#' half (at least two starts) continue to convergence. Informed starts are
#' screened among themselves. A growth mixture has one more start, built from
#' the persons' own trajectories.
#'
#' Informed starts cluster the units on their own data and on the membership
#' covariates, all standardized. Under `class_level = "group"` the data of a
#' person are their least-squares level and slopes on the class-specific
#' predictors, on the link scale. Otherwise they are the row's residual from
#' the pooled regression.
#'
#' Informed starts are drawn on their own random-number stream, so the other
#' starts are exactly those of `"random"`. One is reported only when it beats
#' the best other start by more than `1e-6` per observation, within which two
#' starts count as one maximum.
#'
#' Informed starts can prevent local maxima when covariates predict class
#' membership, because pure random partitions ignore covariates and start every
#' class on one trajectory. In a latent class growth model with a class
#' covariate, 300 of 300 random partitions ended 2.3 log-likelihood units below
#' the maximum that Mplus and Latent GOLD reach. `get_results(fit, "starts")`
#' gives the kind of each start.
#'
#' ## Convergence
#'
#' The fit uses expectation-maximization (EM), an algorithm that alternates
#' between computing class probabilities and updating parameters. It stops at
#' `max_iter` or by the rule of `tol`.
#'
#' `"squarem"` accelerates EM in the unconstrained coordinates and keeps a
#' cycle only if it finishes no lower than two plain EM steps. It usually needs
#' a half to a quarter of the iterations and ends nearer the maximum. Growth
#' mixtures seed their own EM and quasi-Newton finish with plain EM either way.
#'
#' Starts that reach the floor `min_variance` on a class residual variance are
#' excluded from selection. In a growth mixture the same floor bounds each
#' random effect's conditional variance, and a random-effect variance at the
#' floor is kept with a warning.
#'
#' ## Standard errors
#'
#' `vcov_type` chooses the source of the standard errors, as listed under
#' Arguments. Under `vcov_type = "none"`, fits omit stored covariance matrices.
#' Tables that need standard errors then compute them on request, using
#' observed information, or the sandwich for weighted fits.
#'
#' ## Defaults of Mplus
#'
#' `defaults = "mplus"` sets the growth mixture of Mplus 9.1. The random
#' effects covary freely, with one matrix shared by the classes.
#' `variance = "occasion"` is set only for a family that has a residual
#' variance or a dispersion. A beta outcome does not take it, so give
#' `variance` in the call for that family.
#'
#' A person's missing occasions are left out, as Mplus's full-information
#' likelihood does with wide data. Mplus also drops a person missing a
#' covariate, whereas latents drops only that row.
#' `get_results(fit, "defaults")` lists what the preset set.
#'
#' Two defaults of Mplus are not covered. Covariate effects on the growth
#' factors, equal across the classes in Mplus, are stated with `common`.
#' Mplus's MLR standard errors are `vcov_type = "robust"` without the factor
#' `n/(n - 1)`.
#'
#' @param formula A two-sided model formula of the form `outcome ~ predictors`,
#'   or a list of formulas for several outcomes (see multivariate-outcomes).
#'   Factors, interactions, and `offset()` are supported.
#' @param data A data frame containing the outcome, predictors, and any
#'   grouping or design variables.
#' @param n_classes A positive integer giving the number of regression classes.
#'   When `formula` is a list of two formulas, two counts such as `c(3, 2)`
#'   assign each outcome its own class variable (see multivariate-outcomes).
#' @param family The outcome distribution within a class. The page
#'   mixture-regression-families gives the link of each family and the outcome
#'   codings it accepts.
#'   * `"gaussian"` (default): Continuous outcomes.
#'   * `"binomial"`: Binary outcomes, or counts of successes and failures.
#'   * `"poisson"`, `"negative_binomial"`: Counts, with overdispersion allowed in
#'     the second.
#'   * `"zero_inflated_poisson"`, `"zero_inflated_negative_binomial"`: Counts
#'     with excess zeros.
#'   * `"ordinal"`: Ordered categories.
#'   * `"nominal"`: Unordered categories.
#'   * `"censored_normal"`: Continuous outcomes with a floor or ceiling.
#'   * `"two_part"`: Amounts with zeros (see growth-two-part).
#'   * `"beta"`: Proportions strictly between 0 and 1.
#'   * `"exponential"`, `"weibull"`, `"lognormal"`, `"loglogistic"`, `"cox"`,
#'     `"discrete_survival"`, `"piecewise_exponential"`: Times to an event (see
#'     survival-mixtures).
#' @param link The link function, or the transformation of a curvilinear
#'   outcome.
#'   * `"logit"` (default) or `"probit"`: The link of a `"binomial"` outcome, an
#'     `"ordinal"` outcome, or the binary part of a `"two_part"` outcome. Under
#'     `"probit"` the response probability is the standard normal distribution
#'     function of the linear predictor. Probit tables omit `exp_estimate`,
#'     because probit coefficients have no ratio scale.
#'   * `"beta"` or `"splines"`: With `random` and `family = "gaussian"`, a
#'     monotone transformation of the outcome to values between 0 and 1,
#'     estimated together with the growth mixture. The names `"<n>-equi-splines"`
#'     and `"<n>-quant-splines"` are also accepted. See Transformation of a
#'     curvilinear outcome.
#' @param censoring Where a `"censored_normal"` outcome is censored. Values at
#'   a censoring boundary indicate that the outcome lies at or beyond that limit.
#'   The argument applies to this family only.
#'   * `"below"` (default): A floor at the observed minimum.
#'   * `"above"`: A ceiling at the observed maximum.
#'   * `"both"`: A floor and a ceiling.
#' @param positive The distribution of the positive part of a `"two_part"`
#'   outcome, `"lognormal"` (default) or `"normal"`. See growth-two-part.
#' @param binary_random Random effects for the binary part of a `"two_part"`
#'   outcome, as variable names or a one-sided formula. See growth-two-part.
#' @param residual_covariance For multivariate outcomes, how the Gaussian
#'   outcomes covary: `"none"` (default), `"equal"`, or `"varying"`. See
#'   multivariate-outcomes.
#' @param random_cross_covariance Logical controlling cross-covariances between
#'   random effects of multiple outcomes; defaults to `FALSE`. See
#'   multivariate-outcomes.
#' @param thresholds For `"ordinal"` outcomes, whether the classes share their
#'   thresholds. `"equal"` is refused with the other families.
#'   * `"varying"` (default): Thresholds are estimated per class.
#'   * `"equal"`: The classes share the thresholds, and class intercepts shift
#'     their levels, with the first intercept fixed to 0. This is Mplus's latent
#'     class growth model of an ordinal outcome (User's Guide example 8.10).
#' @param inflation For zero-inflated families, `"varying"` (default) estimates
#'   a zero-inflation probability per class, and `"equal"` shares one across
#'   classes. `"equal"` is refused with the other families.
#' @param inflation_covariates Optional variable names or a one-sided formula
#'   (default `NULL`). They regress the logit of the zero-inflation probability
#'   on covariates, with slopes shared across classes. For example, `~ time`
#'   gives a trend over occasions. The intercept follows `inflation`.
#' @param id Optional name of the column identifying the units that rows belong
#'   to, such as persons or schools. The default is `NULL`.
#' @param class_level Whether a latent class belongs to each row
#'   (`"observation"`, the default) or is shared by all rows of an `id` unit. The
#'   second, `"group"`, requires `id`.
#' @param n_group_classes Positive integer giving the number of second-level
#'   group classes (default `1`). Under `class_level = "observation"` with `id`,
#'   a unit's group class sets the class probabilities of its rows. In a growth
#'   mixture with `cluster`, they are classes of the clusters. More than one
#'   requires `id`.
#' @param common Optional predictor names or a one-sided formula (default
#'   `NULL`) whose coefficients are shared across every class. Each term must
#'   appear in `formula`, and the intercept cannot be shared.
#' @param membership Covariates for class membership in a multinomial logit
#'   with the first class as reference, given as names or a one-sided formula
#'   (default `~1`). Values are row-level under `"observation"` and constant
#'   within units under `"group"`.
#' @param group_membership Covariates for the group class, as names or a
#'   one-sided formula (default `~1`). They are constant within the units
#'   carrying group classes, which are the `id` units, or the clusters under
#'   `cluster`.
#' @param known_class Optional name of a column holding an observed grouping of
#'   `id` units, identical across occasions (Mplus `KNOWNCLASS`). The default is
#'   `NULL`. It requires `id` and `class_level = "group"`. See
#'   known-classes-mixture.
#' @param invariance With `known_class`, which parameters are equal across the
#'   known classes. See known-classes-mixture.
#'   * `"measurement"` (default): The class trajectories are equal, and the class
#'     sizes are free.
#'   * `"full"`: The class sizes are equal too.
#'   * `"variances"`: The trajectories are free too, while the variances and the
#'     random-effect covariance are shared.
#'   * `"none"`: Nothing is shared.
#' @param constraints Optional data frame (default `NULL`) specifying fixed or
#'   equal regression coefficients. Its columns are `class`, which is `NA` for a
#'   term of `common`; `term`, a design column such as `"(Intercept)"`; and
#'   `value` or `equal`. See latents-constraints.
#' @param restrict Optional named list (default `NULL`) of order restrictions
#'   on the regression effects of a Gaussian, binomial, Poisson, or beta mixture
#'   regression. An example is `list(x1 = "positive", dose = "increasing")`. See
#'   Order restrictions and training data.
#' @param training Optional partially known row membership (Mplus `TRAINING`).
#'   Give a column name, with `NA` for unknowns, or class-weight columns or a
#'   matrix. The default is `NULL`. See Order restrictions and training data.
#' @param random Optional within-class random effects (default `NULL`). Give
#'   names, such as `"time"` or `"intercept"`, or a one-sided formula, such as
#'   `~ 1 + time` or `~ 0 + time`. With `id` and `class_level = "group"` it fits
#'   a growth mixture. With `class_level = "observation"`, `"intercept"` fits a
#'   random intercept for `id` units, whose rows are classified one by one (see
#'   multilevel-random).
#' @param random_covariance With `random`, how the classes share the covariance
#'   matrix of the random effects.
#'   * `"varying"` (default): One matrix per class.
#'   * `"equal"`: One matrix shared across classes, as in
#'     `lcmm::hlme(nwg = FALSE)`.
#'   * `"proportional"`: A shared matrix scaled by class, with the last class at
#'     1, as with `nwg = TRUE`.
#' @param random_diagonal Logical (default `FALSE`). When `TRUE`, covariances
#'   among random effects within a class are fixed to zero (`idiag = TRUE` in
#'   lcmm).
#' @param variance How residual variation differs across classes, for the
#'   Gaussian, censored normal, negative binomial, and beta families. The
#'   zero-inflated negative binomial is included. Weibull, lognormal, and
#'   loglogistic outcomes also take `"equal"` (see survival-mixtures). The other
#'   families accept only the default.
#'   * `"varying"` (default): Each class has its own residual standard deviation,
#'     dispersion, or beta precision.
#'   * `"equal"`: The classes share one, so they differ only in their
#'     coefficients.
#'   * `"occasion"`: With `random`, one residual variance per occasion, shared
#'     across classes. This is Mplus's default for a growth mixture. The beta
#'     family does not take it.
#'   * `"occasion_by_class"`: With `random`, one residual variance per occasion
#'     and class. The beta family does not take it.
#' @param residual_correlation With `random`, the correlation over time of the
#'   residuals within a unit. The classes share the process. See Correlated
#'   residuals.
#'   * `"none"` (default): The residuals are uncorrelated.
#'   * `"ar"`: A continuous-time autoregressive process with covariance
#'     `sd^2 * exp(-rate * |t - s|)`, as in `lcmm::hlme(cor = AR(time))`.
#'   * `"brownian"`: Brownian motion with covariance `sd^2 * min(t, s)`, as with
#'     `cor = BM(time)`.
#' @param residual_time Optional numeric time column for residual correlation
#'   or occasion variances. The default, `NULL`, uses the first numeric variable
#'   in `random`, or else in the predictors of `formula`. Brownian motion
#'   requires non-negative times. Giving `residual_time` without a correlation or
#'   occasion variance is rejected.
#' @param integration_points Quadrature points per random effect. It applies to
#'   non-Gaussian growth mixtures (see growth-integration), to multilevel-random
#'   fits, and to `cluster_random = "intercept"`. Non-Gaussian growth mixtures
#'   also take `"montecarlo"` (500 draws) or `c(montecarlo = n)`, with any number
#'   of random effects.
#' @param cluster Optional name of a column grouping `id` units into clusters,
#'   such as schools, for multilevel growth mixtures with `random`. The default
#'   is `NULL`. Each cluster belongs to one of `n_group_classes` group classes,
#'   which sets the trajectory-class probabilities of its persons. Clusters serve
#'   as the independent units for likelihood, standard errors, and BIC. The
#'   option cannot be combined with `weights`.
#' @param cluster_random Cluster-level random effects in growth mixtures. See
#'   Random effects of clusters.
#'   * `"none"` (default): No random effects of the clusters.
#'   * `"intercept"`: A normal random intercept on the growth intercepts,
#'     integrated by quadrature.
#'   * `"slope"`: A correlated normal random intercept and slope, in a
#'     closed-form growth model with one growth class.
#' @param slope_on_intercept Logical (default `FALSE`). When `TRUE` with
#'   `cluster_random = "slope"`, each person's slope factor is regressed on their
#'   intercept factor within clusters, with a coefficient per cluster class. See
#'   Random effects of clusters.
#' @param random_membership Logical (default `FALSE`). When `TRUE`, the class
#'   logits have a normal random effect, of the `id` units under
#'   `class_level = "observation"` and of the `cluster` units under
#'   `class_level = "group"`. `group_membership` then holds covariates of that
#'   effect. See multilevel-random.
#' @param dropout Dropout sensitivity analysis for Gaussian growth mixtures.
#'   See Dropout model.
#'   * `"none"` (default): No dropout model.
#'   * `"class"`: Class-specific hazards by occasion.
#'   * `"trend"`: Logits linear in time.
#'   * `"selection"`: The Diggle and Kenward selection model.
#' @param missing What happens to rows with missing values in model variables.
#'   `"error"` (default) stops with a count of affected rows, and `"omit"` drops
#'   those rows with a warning that counts them.
#' @param defaults Preset defaults for omitted arguments, `"latents"` (default)
#'   or `"mplus"`. The second is for growth mixtures and is rejected without
#'   `random`. It sets `variance = "occasion"` (when applicable),
#'   `random_covariance = "equal"`, and `missing = "omit"`, unless the call gives
#'   them. See Defaults of Mplus.
#' @param weights Optional name of a numeric column giving sampling weights for
#'   pseudo maximum likelihood, one per independent unit. The unit is the row
#'   without `id` and the `id` unit with it. Units with weight zero are excluded
#'   from the fit and criteria while retaining their row and posterior. `NULL`
#'   (default) weights every unit equally.
#' @param strata Optional column name naming each unit's stratum in a complex
#'   sampling design. See Sampling design and replicate weights.
#' @param fpc Optional column name naming each stratum's finite population
#'   correction. The values are sampling fractions if all are at most 1, and
#'   otherwise population sizes, as `survey::svydesign()` reads them.
#' @param subpopulation Optional column marking rows in the target
#'   subpopulation (`TRUE` or `1`) while keeping all sampled units in the design.
#' @param replicate_weights Optional column names holding one set of sampling
#'   weights per replicate alongside the full-sample `weights`, which is then
#'   required. See Sampling design and replicate weights.
#' @param replicate_scale Scaling factors for `replicate_weights`, documented
#'   under [multilpa()] for each replication method.
#' @param vcov_type Source of the covariance matrix for standard errors and
#'   confidence intervals. Weighted fits default to `"robust"` and accept only
#'   `"robust"` or `"none"`; replicate-weight fits report `"replicate"`.
#'   * `"observed"` (default): The inverse observed information.
#'   * `"robust"`: The sandwich clustered on independent units.
#'   * `"opg"`: The outer product of the scores.
#'   * `"none"`: No covariance matrix is stored.
#' @param n_starts Non-negative integer (default `10`) giving the number of
#'   random starts in addition to the pooled-residual start and informed starts.
#' @param search How starting partitions are found. See Starting values.
#'   * `"informed"` (default from 1.4.20): Adds `ceiling(n_starts / 2)` k-means
#'     starts on the standardized data of the units, with normal noise of
#'     standard deviation 0.5.
#'   * `"random"`: Uses only the residual start and random partitions, the search
#'     of versions up to 1.4.19.
#' @param acceleration Whether the EM algorithm is accelerated. See
#'   Convergence.
#'   * `"squarem"` (default from 1.5.7): Accelerates EM with the SQUAREM method
#'     of Varadhan and Roland (2008).
#'   * `"none"`: Uses plain EM, which reproduces the fits of versions up to 1.5.6
#'     except zero-inflated ones.
#' @param max_iter Non-negative integer (default `1000`) setting the maximum EM
#'   iterations per start.
#' @param tol Positive convergence tolerance per row (default `1e-8`). EM stops
#'   when a step changes the log likelihood by at most `tol` times the count of
#'   positive-weight rows.
#' @param min_variance Positive floor on Gaussian residual variance as a
#'   fraction of outcome variance (default `1e-6`). See Convergence.
#' @param select_start Rule for selecting the reported start. Starts with an
#'   empty class or a residual variance at the floor are set aside under both
#'   rules.
#'   * `"likelihood"` (default): The highest log likelihood, converged or not.
#'   * `"converged"`: The highest among converged starts, or among all if none
#'     converged.
#' @param seed Optional integer seed (default `NULL`); when supplied, the
#'   caller's random-number state is restored on exit.
#' @param breaks Positive increasing cut points for the piecewise-constant
#'   baseline hazard of `"piecewise_exponential"`. The hazard is constant on
#'   `(0, a_1]`, `(a_1, a_2]`, and so on, and beyond the last cut point. `NULL`
#'   (default) uses one interval, a constant baseline hazard.
#' @return
#' A fitted model object whose class reflects the chosen specification, such as
#' regression mixture, growth mixture, integrated growth mixture, or multilevel
#' random fit. [get_results()] extracts named tables:
#'
#' * `"coefficients"`, also returned by `as.data.frame(fit)`: Estimates,
#'   standard errors, confidence limits, and p-values by class, term, and (for
#'   nominal outcomes) category.
#' * `"classes"`: Class shares, assigned rows, average posterior probability,
#'   and residual standard deviation.
#' * `"membership"`: Membership regression coefficients.
#' * `"fit"`: Log likelihood, parameter count, AIC, BIC, SABIC, ICL, and
#'   entropy.
#' * `"assignments"`: Most likely class and posterior probabilities per row or
#'   unit.
#' * `"starts"`: Log likelihood and convergence status for every start.
#' * Regression-mixture extras: `"fitted"`, `"classification"`, `"groups"`, and
#'   `"group_classes"`.
#' * Growth-mixture extras: `"random"`, `"random_effects"`, `"trajectories"`,
#'   `"individual"`, and (for occasion variances) `"residual_variances"`.
#'
#' Standard generics including `predict()`, `plot()`, [plot_trajectories()],
#' [plot_coefficients()], `summary()`, `coef()`, `vcov()`, `confint()`,
#' `logLik()`, and `nobs()` apply.
#' @references
#' Allman, E. S., Matias, C., & Rhodes, J. A. (2009). Identifiability of
#' parameters in latent structure models with many observed variables. The
#' Annals of Statistics, 37(6A), 3099-3132.
#'
#' Bliss, C. I. (1934). The method of probits. Science, 79(2037), 38-39.
#'
#' Diggle, P., & Kenward, M. G. (1994). Informative drop-out in longitudinal
#' data analysis. Applied Statistics, 43(1), 49-93. \doi{10.2307/2986113}
#'
#' Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates
#' and proportions. Journal of Applied Statistics, 31(7), 799-815.
#'
#' Greene, W. H. (1994). Accounting for excess zeros and sample selection in
#' Poisson and negative binomial regression models. NYU Working Paper EC-94-10.
#'
#' Kruskal, J. B. (1977). Three-way arrays: Rank and uniqueness of trilinear
#' decompositions, with application to arithmetic complexity and statistics.
#' Linear Algebra and its Applications, 18(2), 95-138.
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. Technometrics, 34(1), 1-14.
#'
#' McFadden, D. (1974). Conditional logit analysis of qualitative choice
#' behavior. In P. Zarembka (Ed.), Frontiers in Econometrics (pp. 105-142).
#' Academic Press.
#'
#' Muth\enc{é}{e}n, B., Asparouhov, T., Hunter, A. M., & Leuchter, A. F.
#' (2011). Growth modeling with nonignorable dropout: Alternative analyses of
#' the STAR*D antidepressant trial. Psychological Methods, 16(1), 17-33.
#' \doi{10.1037/a0022634}
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#' mixed models using latent classes and latent processes: The R package lcmm.
#' Journal of Statistical Software, 78(2), 1-56. \doi{10.18637/jss.v078.i02}
#'
#' Ramsay, J. O. (1988). Monotone regression splines in action. Statistical
#' Science, 3(4), 425-441.
#'
#' Roy, J. (2003). Modeling longitudinal data with nonignorable dropouts using
#' a latent dropout class model. Biometrics, 59(4), 829-836.
#' \doi{10.1111/j.0006-341x.2003.00097.x}
#'
#' Tobin, J. (1958). Estimation of relationships for limited dependent
#' variables. Econometrica, 26(1), 24-36.
#'
#' Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods
#' for accelerating the convergence of any EM algorithm. Scandinavian Journal
#' of Statistics, 35(2), 335-353.
#' @seealso
#' [enumerate_regressions()] to compare numbers of classes;
#' [plot_trajectories()], [plot_coefficients()] and, for fits that classify
#' persons, [plot_classification()]; known-classes-mixture for `known_class`.
#' @examples
#' fit <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
#'                           n_starts = 3, seed = 1)
#' fit
#' as.data.frame(fit)
#' get_results(fit, "classes")
#'
#' # One class per student, several rows per student:
#' by_student <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
#'                                  id = "student", class_level = "group",
#'                                  n_starts = 3, seed = 1)
#' get_results(by_student, "fit")
#'
#' \donttest{
#' # Students nested in schools, each school in one of two group classes:
#' schools <- mixture_regression(score ~ wave, growth_schools, n_classes = 2,
#'                               id = "student", class_level = "group",
#'                               random = "wave", random_covariance = "equal",
#'                               cluster = "school", n_group_classes = 2,
#'                               n_starts = 2, seed = 1)
#' get_results(schools, "group_classes")
#' }
#' @export
mixture_regression <- function(formula, data, n_classes,
                   family = c("gaussian", "binomial", "poisson", "negative_binomial",
                              "zero_inflated_poisson",
                              "zero_inflated_negative_binomial", "ordinal",
                              "censored_normal", "nominal", "two_part", "exponential",
                              "weibull", "lognormal", "loglogistic", "cox",
                              "discrete_survival", "piecewise_exponential", "beta"),
                   id = NULL, class_level = c("observation", "group"),
                   n_group_classes = 1L, common = NULL, membership = ~1,
                   group_membership = ~1,
                   variance = c("varying", "equal", "occasion", "occasion_by_class"),
                   n_starts = 10L, max_iter = 1000L, tol = 1e-8,
                   min_variance = 1e-6, seed = NULL,
                   missing = c("error", "omit"),
                   select_start = c("likelihood", "converged"),
                   vcov_type = c("observed", "robust", "opg", "none"),
                   weights = NULL, random = NULL,
                   random_covariance = c("varying", "equal", "proportional"),
                   random_diagonal = FALSE, cluster = NULL,
                   residual_correlation = c("none", "ar", "brownian"),
                   residual_time = NULL, thresholds = c("varying", "equal"),
                   inflation = c("varying", "equal"),
                   inflation_covariates = NULL,
                   defaults = c("latents", "mplus"),
                   search = c("informed", "random"),
                   acceleration = c("squarem", "none"),
                   censoring = c("below", "above", "both"),
                   link = c("logit", "probit", "beta", "splines"), known_class = NULL,
                   invariance = c("measurement", "full", "variances", "none"),
                   constraints = NULL, integration_points = NULL,
                   residual_covariance = c("none", "equal", "varying"),
                   random_cross_covariance = FALSE,
                   positive = c("lognormal", "normal"), binary_random = NULL,
                   random_membership = FALSE, restrict = NULL,
                   training = NULL,
                   dropout = c("none", "class", "trend", "selection"),
                   cluster_random = c("none", "intercept", "slope"), breaks = NULL,
                   strata = NULL, fpc = NULL, subpopulation = NULL,
                   replicate_weights = NULL, replicate_scale = NULL,
                   slope_on_intercept = FALSE) {
  # Cut points of a baseline hazard belong to the piecewise exponential family.
  .survmix_breaks_scope(breaks, family, eval(formals()$family))
  # A transformation of the outcome (R/growth-link.R) belongs to a Gaussian
  # growth mixture; the categorical links are read further down.
  growth_link <- .glink_parse(link, !missing(link))
  .glink_check_arguments(growth_link, c(
    "one outcome (a single formula)" = !.mvr_is_multivariate(formula),
    "`random`" = !is.null(random),
    "`family = \"gaussian\"`" = identical(family, "gaussian") ||
      identical(family, eval(formals()$family)),
    "persons classified (`class_level = \"group\"`)" = identical(class_level, "group"),
    "no sampling design (`strata`, `fpc`, `subpopulation`, `replicate_weights`)" =
      is.null(strata) && is.null(fpc) && is.null(subpopulation) &&
      is.null(replicate_weights) && is.null(replicate_scale),
    "no `cluster`" = is.null(cluster), "no `weights`" = is.null(weights),
    "no `known_class`" = is.null(known_class), "no `constraints`" = is.null(constraints),
    "no `restrict`" = is.null(restrict), "no `training`" = is.null(training),
    "`variance = \"varying\"` or `\"equal\"`" =
      identical(variance, eval(formals()$variance)) ||
      (is.character(variance) && length(variance) == 1L &&
         variance %in% c("varying", "equal")),
    "`residual_correlation = \"none\"`" = identical(residual_correlation, "none") ||
      identical(residual_correlation, eval(formals()$residual_correlation)),
    "`dropout = \"none\"`" = identical(dropout, "none") ||
      identical(dropout, eval(formals()$dropout)),
    "`cluster_random = \"none\"`" = identical(cluster_random, "none") ||
      identical(cluster_random, eval(formals()$cluster_random)),
    "`random_membership = FALSE`" = isFALSE(random_membership)))
  if (!is.null(growth_link)) link <- "logit"
  # A sampling design (R/survey-design.R) changes the variance only: the
  # model is fitted without it, to the rows of the subpopulation when one is
  # named, and its sandwich is then the design's.
  if (!is.null(strata) || !is.null(fpc) || !is.null(subpopulation) ||
      !is.null(replicate_weights) || !is.null(replicate_scale)) {
    .latents_check_data_frame(data, substitute(data))
    return(.mixture_design_fit(match.call(), parent.frame(), data, strata, fpc,
                               subpopulation,
                               if (missing(vcov_type)) NULL else vcov_type,
                               replicate_weights, replicate_scale))
  }
  # Order restrictions (R/order-restrictions.R) belong to the plain mixture
  # regression; every other engine refuses them here, before it is chosen.
  .restrict_check_scope(restrict, formula, family, random, known_class, constraints,
                        weights, cluster, n_group_classes, random_membership)
  # A dropout model (R/growth-dropout.R) belongs to a Gaussian growth mixture.
  dropout <- .latents_match_arg(dropout, .dropout_levels(), "dropout")
  .dropout_check_arguments(dropout, c(
    "one outcome (a single formula)" = !.mvr_is_multivariate(formula),
    "`random`" = !is.null(random),
    "`family = \"gaussian\"`" = identical(family, "gaussian") ||
      identical(family, eval(formals()$family)),
    "persons classified (`class_level = \"group\"`)" = identical(class_level, "group"),
    "no `cluster`" = is.null(cluster), "no `weights`" = is.null(weights),
    "no `known_class`" = is.null(known_class),
    "`residual_correlation = \"none\"`" = identical(residual_correlation, "none") ||
      identical(residual_correlation, eval(formals()$residual_correlation)),
    "`random_membership = FALSE`" = isFALSE(random_membership)))
  # A continuous random intercept of the clusters of persons in a growth
  # mixture is its own fit (R/growth-cluster-random.R); "none" changes nothing.
  # A regression of the persons' slope factor on their intercept factor
  # belongs to the model with a cluster random intercept and slope.
  if (.gcs_match_regression(slope_on_intercept)) {
    .latents_require(
      "`slope_on_intercept = TRUE` needs `cluster_random = \"slope\"`" =
        !missing(cluster_random) && identical(.gcr_match(cluster_random), "slope"))
  }
  if (!missing(cluster_random) && identical(.gcr_match(cluster_random), "intercept")) {
    .latents_check_data_frame(data, substitute(data))
    return(.gcr_fit(as.list(environment()), names(match.call())[-1L], match.call()))
  }
  # A random intercept and slope of the clusters, classes of clusters and the
  # regression of the slope factor on the intercept factor: a closed-form
  # likelihood (R/growth-cluster-slope.R).
  if (!missing(cluster_random) && identical(.gcr_match(cluster_random), "slope")) {
    .latents_check_data_frame(data, substitute(data))
    return(.gcs_fit(as.list(environment()), names(match.call())[-1L], match.call()))
  }
  # Several outcomes (a list of formulas) are one joint model
  # (R/mixture-regression-multivariate.R).
  if (.mvr_is_multivariate(formula)) {
    .mixture_training_scope(training, c("several outcomes" = TRUE))
    .latents_check_data_frame(data, substitute(data))
    return(.mvr_mixture_regression(as.list(environment()), names(match.call())[-1L],
                                   match.call()))
  }
  .mvr_single_outcome_only(residual_covariance, random_cross_covariance)
  # Survival families (R/survival-mixture.R) are fitted by their own engine.
  # An abbreviation is matched among the families of the earlier releases
  # first, so one that was unique there (`"c"`, censored normal) still is.
  family <- .survmix_match_family(family, eval(formals()$family))
  if (family %in% .survmix_families()) {
    .mixture_training_scope(training, c("a survival family" = TRUE))
    return(.survmix_entry(
      formula, data, n_classes, family,
      arguments = mget(setdiff(names(formals()), c("formula", "data", "n_classes",
                                                    "family"))),
      given = names(match.call())[-1L], call = match.call()))
  }
  vcov_defaulted <- missing(vcov_type)
  positive_given <- !missing(positive)
  invariance_given <- !missing(invariance)
  censoring_given <- !missing(censoring)
  # A preset fills in the arguments the caller left out, before any of them is
  # read; the fit is then the one that call with them written out would give.
  defaults <- .latents_match_formal(defaults)
  .latents_preset_growth_check(defaults, random)
  family <- .latents_match_formal(family)
  # A family without a residual variance or a dispersion has no `variance`
  # for a preset to set (Mplus's categorical and Poisson growth mixtures have
  # none either): the preset's value is recorded as not applied.
  preset <- .latents_preset_resolve(
    defaults, "growth",
    c(names(match.call())[-1L],
      if (!(.gi_normal(family) || .mixture_overdispersed(family) ||
              .mixture_beta(family))) "variance"))
  list2env(preset$arguments, envir = environment())
  thresholds <- .latents_match_formal(thresholds)
  inflation <- .latents_match_formal(inflation)
  search <- .latents_match_formal(search)
  acceleration <- .latents_match_formal(acceleration)
  censoring <- .latents_match_formal(censoring)
  link <- .latents_match_formal(link)
  positive <- .latents_match_formal(positive)
  random_covariance <- .latents_match_formal(random_covariance)
  residual_correlation <- .latents_match_formal(residual_correlation)
  # Variable names may stand in for a one-sided formula, so no `~` is needed.
  common <- .mixture_as_formula(common, "common")
  membership <- .mixture_as_formula(membership, "membership")
  group_membership <- .mixture_as_formula(group_membership, "group_membership")
  random <- .mixture_as_formula(random, "random")
  inflation_covariates <- .mixture_as_formula(inflation_covariates,
                                              "inflation_covariates")
  binary_random <- .mixture_as_formula(binary_random, "binary_random")
  class_level <- .latents_match_formal(class_level)
  variance <- .latents_match_formal(variance)
  missing <- .latents_match_formal(missing)
  select_start <- .latents_match_formal(select_start)
  vcov_type <- .latents_match_formal(vcov_type)
  .latents_check_data_frame(data, substitute(data))
  .latents_require(
    "`formula` must be a two-sided formula" =
      inherits(formula, "formula") && length(formula) == 3L,
    "`data` must be a data frame" = is.data.frame(data),
    "`n_classes` must be a single positive integer" =
      .mixture_is_count(n_classes),
    "`n_group_classes` must be a single positive integer" =
      .mixture_is_count(n_group_classes),
    "`id` must be NULL or a single column name" =
      is.null(id) || (is.character(id) && length(id) == 1L && !is.na(id)),
    "`cluster` must be NULL or a single column name" =
      is.null(cluster) || (is.character(cluster) && length(cluster) == 1L &&
                             !is.na(cluster)),
    "`common` must be NULL, variable names or a one-sided formula" =
      is.null(common) || (inherits(common, "formula") && length(common) == 2L),
    "`membership` must be variable names or a one-sided formula" =
      inherits(membership, "formula") && length(membership) == 2L,
    "`group_membership` must be variable names or a one-sided formula" =
      inherits(group_membership, "formula") && length(group_membership) == 2L,
    "`inflation_covariates` must be NULL, variable names or a one-sided formula" =
      is.null(inflation_covariates) ||
      (inherits(inflation_covariates, "formula") && length(inflation_covariates) == 2L),
    "`n_starts` must be a single non-negative integer" =
      is.numeric(n_starts) && length(n_starts) == 1L && is.finite(n_starts) &&
      n_starts >= 0 && n_starts == floor(n_starts) && n_starts <= .Machine$integer.max,
    "`max_iter` must be a single non-negative integer" =
      is.numeric(max_iter) && length(max_iter) == 1L && is.finite(max_iter) &&
      max_iter >= 0 && max_iter == floor(max_iter) && max_iter <= .Machine$integer.max,
    "`tol` must be a single positive number" =
      is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0,
    "`min_variance` must be a single positive number" =
      is.numeric(min_variance) && length(min_variance) == 1L &&
      is.finite(min_variance) && min_variance > 0,
    "`seed` must be NULL or a single number" =
      is.null(seed) || (is.numeric(seed) && length(seed) == 1L)
  )
  .multilpa_check_seed(seed)
  n_classes <- as.integer(n_classes)
  n_group_classes <- as.integer(n_group_classes)
  fitting_call <- match.call()
  # Training data (R/training-data.R) restricts the classes of the rows.
  .mixture_training_scope(training, c(
    "`random`" = !is.null(random), "`random_membership`" = !isFALSE(random_membership),
    "`cluster`" = !is.null(cluster),
    "`class_level = \"group\"`" = identical(class_level, "group"),
    "`n_group_classes` above 1" = n_group_classes > 1L,
    "`known_class`" = !is.null(known_class), "`weights`" = !is.null(weights),
    "`family = \"two_part\"`" = identical(family, "two_part")))
  # Rows classified within the units of `id`, the units with normal random
  # effects (R/multilevel-random.R): a random intercept of the outcome
  # (`random`) or a random effect on the class logits (`random_membership`).
  if (.mlr_regression_requested(random, class_level, random_membership, cluster)) {
    # Persons with a trajectory classified within their clusters: occasions
    # in persons (`id`, `class_level = "group"`) in clusters (`cluster`).
    if (identical(class_level, "group") && is.null(random)) {
      return(.mlr_trajectory_fit(
        formula, data, n_classes, family, id, cluster, n_group_classes, common,
        membership, group_membership, variance, thresholds, link, as.integer(n_starts),
        as.integer(max_iter), tol, min_variance, seed, missing, random,
        integration_points, select_start, names(fitting_call)[-1L], fitting_call))
    }
    return(.mlr_regression_fit(
      formula, data, n_classes, family, id, class_level, n_group_classes, common,
      membership, group_membership, variance, as.integer(n_starts),
      as.integer(max_iter), tol, min_variance, seed, missing, random,
      random_membership, integration_points, select_start, names(fitting_call)[-1L],
      fitting_call))
  }
  # Known classes (R/known-class-regression.R): the specification is built on
  # every known class at once; "none" then fits it on each known class's
  # persons, the other levels cross it below.
  known <- NULL
  if (!is.null(known_class)) {
    invariance <- .latents_match_arg(invariance, .mixture_known_levels(), "invariance")
    known <- .mixture_known_check(data, known_class, invariance, list(
      id = id, class_level = class_level, cluster = cluster,
      n_group_classes = n_group_classes, weights = weights,
      residual_correlation = residual_correlation, group_membership = group_membership,
      family = family, formulas = list(formula, common, membership, random,
                                       inflation_covariates)))
  } else {
    .latents_known_unused(invariance_given)
  }
  # Random effects of a non-Gaussian outcome are integrated numerically
  # (R/growth-integrated.R), with what that engine covers.
  # A semicontinuous outcome (R/growth-two-part.R) is specified as its
  # amounts and then stacked into its binary and continuous rows.
  two_part <- identical(family, "two_part")
  .tp_check_arguments(family, random, positive_given, binary_random, formula, common)
  integrated <- !is.null(random) && !identical(family, "gaussian")
  if (integrated) {
    .gi_check_arguments(family, random_covariance, cluster, weights, known_class,
                        residual_correlation, constraints, integration_points)
  } else if (!is.null(integration_points)) {
    stop(errorCondition(paste(
      "`integration_points` sets the quadrature of random effects of a",
      "non-Gaussian outcome; it needs `random` and a family other than \"gaussian\"."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(random) || !is.null(cluster)) {
    .growth_check_arguments(random, if (integrated) "gaussian" else family, id,
                            class_level, n_group_classes, random_diagonal, cluster)
  }
  occasion_time <- NULL
  if (variance %in% c("occasion", "occasion_by_class")) {
    # The residual variance belongs to the occasions of a time column; the
    # column is named as for a residual process (growth-mixture-occasion.R).
    occasion_time <- .growth_occasion_time(
      variance, residual_correlation, residual_time,
      # A two-part outcome's time may be in either part's random effects.
      if (two_part) .tp_time_formula(random, binary_random) else random, formula, data)
    residual_time <- NULL
  } else if (!identical(residual_correlation, "none")) {
    residual_time <- .growth_residual_time(residual_correlation, residual_time, random,
                                          formula, data)
  } else if (!is.null(residual_time)) {
    stop(errorCondition(paste(
      "`residual_time` is the time scale of correlated residuals: give",
      "`residual_correlation = \"ar\"` or `\"brownian\"` as well."),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(cluster) && !is.null(weights)) {
    .latents_refuse_weights("a multilevel growth mixture (`cluster`)")
  }
  spec <- .mixture_spec(formula, data, n_classes,
                       if (two_part) "gaussian" else family, id, class_level,
                       n_group_classes, common, membership, group_membership,
                       variance, min_variance, missing, random, cluster,
                       support = .mixture_row_support(data, weights),
                       thresholds = thresholds, inflation = inflation,
                       inflation_covariates = inflation_covariates,
                       censoring = if (identical(family, "censored_normal")) censoring else
                         if (censoring_given) "given",
                       link = if (two_part) "logit" else link,
                       also_used = if (two_part) all.vars(binary_random %||% ~1))
  if (!is.null(weights)) {
    spec <- .mixture_weight_spec(spec, data, weights, min_variance)
    if (!identical(vcov_type, "none")) {
      # Only a growth fit (`random`) has a bootstrap to name.
      vcov_type <- .latents_weighted_vcov(TRUE, vcov_type, vcov_defaulted,
                                          bootstrap = !is.null(random))
    }
  }
  # Fixed and equal coefficients (R/coefficient-constraints.R) are compiled
  # against the fitted design, so a term is named as its column is.
  if (!is.null(constraints)) {
    .mixture_check_constraint_options(family, random, known_class)
    spec$coefficient_constraints <- .mixture_compile_constraints(constraints, spec)
  }
  if (!is.null(restrict)) spec$restrictions <- .restrict_compile(restrict, spec, data)
  if (!is.null(training)) {
    spec <- .mixture_training_attach(
      spec, .mixture_training_weights(training, data, n_classes))
  }
  # A growth mixture's own EM ends in a quasi-Newton finish; its seeds, from
  # the model without random effects, stay plain EM to a loose tolerance.
  spec$acceleration <- if (is.null(random)) acceleration else "none"
  .mixture_check_group_capacity(spec)
  if (!is.null(random)) {
    carrying <- (spec$row_weights %||% rep(1, spec$n)) > 0
    if ("(Intercept)" %in% colnames(spec$random_design) &&
        all(tabulate(spec$group_index[carrying], spec$n_groups) <= 1L) &&
        !.gi_singleton_identified(spec, carrying)) {
      stop(errorCondition(paste(
        "Every person of positive weight has only one observation.",
        if (family %in% c("gaussian", "censored_normal")) paste(
          "A random intercept variance and a residual variance are then",
          "indistinguishable;") else if (.mixture_beta(family)) paste(
          "One proportion tells a random intercept from the precision only by",
          "the shape of its density;") else paste(
          "One binary or ordinal observation cannot tell a random intercept",
          "from the scale of the link;"),
        "repeated observations are needed for a growth mixture."),
        class = "latents_not_identified", call = NULL))
    }
    spec$random_covariance <- random_covariance
    spec$random_diagonal <- random_diagonal
    if (!is.null(occasion_time)) spec <- .growth_occasion_spec(spec, data, occasion_time)
    if (two_part) {
      spec <- .tp_spec(spec, data, binary_random, positive, min_variance)
      if (identical(link, "probit")) spec$link <- "probit"
    }
    if (integrated) {
      spec <- .gi_spec(spec, random_covariance, random_diagonal, integration_points,
                       seed)
      .gi_check_covariance_design(spec)
      fit <- .mixture_with_seed(seed, .gi_fit(
        spec, as.integer(n_starts), as.integer(max_iter), tol, select_start, search))
      fit$call <- fitting_call
      fit$defaults <- preset$record
      fit$settings <- list(n_starts = as.integer(n_starts),
                           max_iter = as.integer(max_iter), tol = tol,
                           min_variance = min_variance, seed = seed,
                           select_start = select_start, search = search)
      class(fit) <- c(if (two_part) "latents_growth_two_part", "latents_growth_integrated")
      if (!identical(vcov_type, "none")) fit$inference <- .gi_inference(fit, vcov_type)
      return(fit)
    }
    if (!is.null(growth_link)) {
      # The outcome's transformation is estimated with the growth mixture
      # (R/growth-link.R); the linear model's search places the classes.
      search_growth <- function(spec) {
        standard <- .growth_standardize(spec)
        .growth_check_covariance_design(standard$spec)
        .growth_unstandardize_fit(.growth_fit(
          standard$spec, as.integer(n_starts), as.integer(max_iter), tol, select_start,
          search), spec, standard)
      }
      fit <- .mixture_with_seed(seed, .glink_fit(spec, growth_link, search_growth, tol,
                                                 min_variance))
      fit$call <- fitting_call
      fit$defaults <- preset$record
      fit$settings <- list(n_starts = as.integer(n_starts),
                           max_iter = as.integer(max_iter), tol = tol,
                           min_variance = min_variance, seed = seed,
                           select_start = select_start, search = search,
                           acceleration = acceleration)
      if (!identical(vcov_type, "none")) fit$inference <- .growth_inference(fit, vcov_type)
      return(fit)
    }
    known <- .mixture_known_attach(known, spec)
    if (!is.null(known)) spec <- known$spec
    # Fits one specification: the model's, or under `invariance = "none"`
    # each known class's part of it.
    fit_growth <- function(spec) {
      # Fitted on a standardized outcome and mapped back exactly, so the search
      # and its stopping rules do not depend on the outcome's units (G2).
      standard <- .growth_standardize(spec)
      .growth_check_covariance_design(standard$spec)
      # A replicate of a fit with replicate weights has one start, the fit's
      # estimates in this fit's standard coordinates (R/replicate-weights.R).
      warm <- if (is.null(known) && identical(residual_correlation, "none")) {
        .growth_replicate_start(spec, standard)
      }
      fit <- .mixture_with_seed(seed, .growth_fit(
        standard$spec, as.integer(n_starts), as.integer(max_iter), tol, select_start, search,
        start = warm))
      if (!identical(residual_correlation, "none")) {
        # The model without the process places the classes; the process is then
        # estimated with everything else (growth-mixture-correlated.R).
        times <- data[[residual_time]][spec$kept_rows]
        if (anyNA(times) || any(!is.finite(times))) {
          stop(errorCondition("`residual_time` must be finite on every fitted row.",
                              class = "latents_bad_data", call = NULL))
        }
        process <- list(residual_correlation = residual_correlation,
                        residual_time = residual_time, residual_times = times)
        spec[names(process)] <- process
        spec$model_data[[residual_time]] <- times
        standard$spec[names(process)] <- process
        standard$spec$model_data[[residual_time]] <- times
        fit <- .growth_correlated_refit(standard$spec, fit, as.integer(max_iter), tol)
      }
      fit <- .growth_unstandardize_fit(fit, spec, standard)
      fit$call <- fitting_call
      fit$defaults <- preset$record
      fit$settings <- list(n_starts = as.integer(n_starts),
                           max_iter = as.integer(max_iter), tol = tol,
                           min_variance = min_variance, seed = seed,
                           select_start = select_start, search = search,
                           acceleration = acceleration)
      fit$weights <- weights
      fit$sampling_weights <- spec$sampling_weights
      if (!identical(vcov_type, "none")) {
        fit$inference <- .growth_inference(fit, vcov_type)
      }
      if (!identical(dropout, "none")) {
        time_name <- .dropout_time_name(random, formula, data)
        fit$dropout <- .dropout_fit(fit, data[[time_name]][spec$kept_rows], dropout,
                                    time_name, as.integer(max_iter))
      }
      fit
    }
    return(.mixture_known_fit(fit_growth, spec, known, fitting_call))
  }
  known <- .mixture_known_attach(known, spec)
  if (!is.null(known)) spec <- known$spec
  fit_regression <- function(spec) {
    # A unit of weight zero is absent: every start, and the selection among
    # them, sees the units of positive weight only (as the growth mixture does).
    # Its posterior is then restored from the selected estimates.
    carrying <- .mixture_carrying_spec(spec)
    # A replicate of a fit with replicate weights has one start, the fit's
    # estimates (R/replicate-weights.R).
    warm <- if (is.null(known)) .mixture_replicate_start(carrying, as.integer(max_iter), tol)
    results <- if (!is.null(warm)) list(warm) else .mixture_with_seed(seed, .mixture_run_starts(
      carrying, as.integer(n_starts), as.integer(max_iter), tol, search))
    fit <- .mixture_select(carrying, results, select_start,
                          tie = tol * max(1, .mixture_observed(carrying)))
    if (!is.null(spec$restrictions)) {
      fit <- .mixture_with_seed(seed, .restrict_fit(
        fit, results, as.integer(max_iter), as.integer(n_starts), search))
    }
    if (carrying$n < spec$n) {
      fit$spec <- spec
      fit$expectation <- .mixture_expectation(spec, fit$params, weighted = FALSE)
    }
    fit$call <- fitting_call
    fit$settings <- list(n_starts = as.integer(n_starts),
                         max_iter = as.integer(max_iter), tol = tol,
                         min_variance = min_variance, seed = seed,
                         select_start = select_start, search = search,
                         acceleration = acceleration)
    fit$weights <- weights
    fit$sampling_weights <- spec$sampling_weights
    if (!identical(vcov_type, "none")) {
      fit$inference <- .mixture_inference(fit, vcov_type)
    }
    fit
  }
  .mixture_known_fit(fit_regression, spec, known, fitting_call)
}

#' Read variable names as a one-sided formula
#'
#' `"time"` means `~ 1 + time` and `c("age", "sex")` means `~ 1 + age + sex`;
#' `"intercept"` alone means `~ 1`. Formulas pass through unchanged, so
#' anything names cannot say (no intercept, interactions, transformations) is
#' still written as a formula.
#'
#' A formula built from names, or one without variables (the default
#' `~ 1`), gets the base environment: its variables all come from the data,
#' and the environment it was made in -- the fitting function's own frame,
#' holding the data and every start's result -- would otherwise be stored
#' (and serialized) with the fit.
#'
#' @param value `NULL`, a character vector or a formula.
#' @param argument The argument's name, for the message.
#' @return `NULL` or a one-sided formula; raises `latents_bad_argument`.
#' @noRd
.mixture_as_formula <- function(value, argument) {
  if (is.null(value)) return(NULL)
  if (inherits(value, "formula")) {
    if (length(all.vars(value)) == 0L) environment(value) <- baseenv()
    return(value)
  }
  if (!is.character(value) || length(value) == 0L || anyNA(value) ||
      !all(nzchar(value))) {
    stop(errorCondition(sprintf(paste(
      "`%s` must be variable names such as \"time\" (or \"intercept\"), or a",
      "one-sided formula such as `~ 1 + time`."), argument),
      class = "latents_bad_argument", call = NULL))
  }
  terms <- setdiff(value, c("intercept", "1"))
  if (length(terms) == 0L) return(stats::as.formula("~ 1", env = baseenv()))
  stats::reformulate(sprintf("`%s`", terms), env = baseenv())
}

#' Attach sampling weights to a mixture-regression specification
#'
#' The independent units are the rows, or the `id` groups when `id` is given
#' (they cluster the rows even when classes sit on the rows). Weights are read
#' on the rows the complete-case pass kept.
#'
#' @param spec The specification.
#' @param data The data frame passed to the fit.
#' @param weights Name of the weight column.
#' @param min_variance Optional relative Gaussian variance floor, recomputed
#'   on the rows of positive weight rather than on absent units.
#' @return `spec` with `sampling_weights` (per unit), `row_weights` and
#'   `weights`.
#' @noRd
.mixture_weight_spec <- function(spec, data, weights, min_variance = NULL) {
  if (is.character(weights) && length(weights) == 1L && weights %in% names(data) &&
      length(spec$kept_rows) < nrow(data) && anyNA(data[[weights]])) {
    .latents_refuse_weights("missing weights; drop those rows first")
  }
  frame <- data[spec$kept_rows, , drop = FALSE]
  unit_index <- if (is.null(spec$group_index)) seq_len(spec$n) else spec$group_index
  n_units <- if (is.null(spec$group_index)) spec$n else spec$n_groups
  unit_weights <- .latents_sampling_weights(frame, weights, unit_index, n_units)
  spec$sampling_weights <- unit_weights
  spec$row_weights <- unit_weights[unit_index]
  spec$weights <- weights
  if (.mixture_normal(spec$family) && !is.null(min_variance)) {
    carrying <- spec$row_weights > 0
    reference <- .mixture_gaussian_reference(
      spec$y[carrying], spec$offset[carrying],
      cbind(spec$x, spec$z)[carrying, , drop = FALSE])
    spec$min_variance <- min_variance * reference
  }
  spec
}

#' Reference variance and constant-response check for Gaussian regression
#'
#' A constant raw response need not have zero residual variance: an offset or
#' a design without an intercept can leave nonzero residuals. Refuse only a
#' constant adjusted response the design can fit identically. For a constant
#' raw response the adjusted spread (or its squared level without an intercept)
#' supplies a positive, outcome-unit-aware variance reference.
#' @param y,offset Response and fixed offset on rows of positive weight.
#' @param design The full regression design on those rows.
#' @return A positive variance reference in outcome-squared units.
#' @noRd
.mixture_gaussian_reference <- function(y, offset, design) {
  stopifnot(is.numeric(y), length(y) > 0L, length(offset) == length(y),
            is.matrix(design), nrow(design) == length(y))
  adjusted <- y - offset
  constant <- max(adjusted) == min(adjusted)
  if (constant && ("(Intercept)" %in% colnames(design) || adjusted[[1L]] == 0)) {
    stop(errorCondition(paste(
      "The outcome after its offset takes the same value in every row of positive weight,",
      "and the regression fits that constant exactly, leaving no residual variation."),
      class = "latents_bad_data", call = NULL))
  }
  reference <- stats::var(y)
  if (!is.finite(reference) || reference <= 0) {
    reference <- if (constant) mean(adjusted^2) else stats::var(adjusted)
  }
  max(reference, .Machine$double.xmin)
}

#' Is a value a single positive whole number?
#' @noRd
.mixture_is_count <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 &&
    x == floor(x) && x <= .Machine$integer.max
}

#' Evaluate code under a seed, restoring the caller's exposed RNG seed
#'
#' The expression form of `.latents_local_seed()`, for callers that scope a
#' seed to one expression rather than to their whole body.
#' @param seed `NULL` or a number.
#' @param code Expression, evaluated lazily.
#' @return The value of `code`.
#' @noRd
.mixture_with_seed <- function(seed, code) {
  .latents_local_seed(seed, after = FALSE)
  code
}

#' Build the model specification from a formula and data
#'
#' Resolves the outcome, the class-specific and shared designs, the offset,
#' the membership designs and the group index, after one complete-case pass
#' over every variable the model uses.
#'
#' @param support `NULL`, or one logical per row of `data`: `FALSE` for a row
#'   of sampling weight zero. Factor levels and ordinal categories are then
#'   those of the rows of positive weight, and a zero-weight row carrying a
#'   level none of them has is left out (`latents_rows_dropped`): no weighted
#'   observation informs its parameter, which would otherwise be counted in
#'   the BIC and make the robust covariance rank deficient.
#' @param thresholds `"varying"` or `"equal"` (ordinal family only): whether
#'   the classes share their thresholds. `"equal"` is recorded as
#'   `spec$thresholds`; a varying fit has no such field, so its specification
#'   is the one it has always been.
#' @param joint Whether the outcome is one of several of a joint model, which
#'   counts the units itself.
#' @param also_used Names of further variables the model uses (those of a
#'   two-part outcome's `binary_random`): they join the complete-case pass
#'   and `model_data`.
#' @return A list consumed by the engine; see the fields assigned below.
#' @noRd
.mixture_spec <- function(formula, data, n_classes, family, id, class_level,
                         n_group_classes, common, membership,
                         group_membership, variance, min_variance, missing,
                         random = NULL, cluster = NULL, support = NULL,
                         thresholds = "varying", inflation = "varying",
                         inflation_covariates = NULL, censoring = NULL,
                         link = "logit", joint = FALSE, also_used = NULL) {
  bad_argument <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (identical(inflation, "equal") && !.mixture_zero_inflated(family)) {
    bad_argument(paste("`inflation = \"equal\"` shares the zero-inflation",
                       "probability between the classes; it needs a",
                       "zero-inflated `family`."))
  }
  if (!is.null(inflation_covariates) && !.mixture_zero_inflated(family)) {
    bad_argument(paste("`inflation_covariates` regresses the zero-inflation",
                       "logit on covariates; it needs a zero-inflated `family`."))
  }
  if (identical(thresholds, "equal") && !identical(family, "ordinal")) {
    bad_argument(paste("`thresholds = \"equal\"` shares the thresholds of an",
                       "ordinal outcome between the classes; it needs",
                       "`family = \"ordinal\"`."))
  }
  nesting <- if (identical(class_level, "group")) "group" else if (
    !is.null(id) && n_group_classes > 1L) "two-level" else "observation"
  if (identical(class_level, "group") && is.null(id)) {
    bad_argument(paste("`class_level = \"group\"` assigns every row of a group",
                       "to one class, so it needs `id` naming the groups."))
  }
  if (n_group_classes > 1L && is.null(id)) {
    bad_argument(sprintf(paste(
      "`n_group_classes = %d` needs groups to classify; pass `id`."),
      n_group_classes))
  }
  if (n_group_classes > 1L && identical(class_level, "group") && is.null(cluster)) {
    bad_argument(paste(
      "Group classes shift the class shares of rows within a group; with",
      "`class_level = \"group\"` a group already has a single class. Use",
      "`class_level = \"observation\"` for the two-level model."))
  }
  if (identical(link, "probit") && !family %in% c("binomial", "ordinal")) {
    bad_argument(paste("`link = \"probit\"` is the link of a binary or ordinal",
                       "outcome; it needs `family = \"binomial\"` or `\"ordinal\"`."))
  }
  if (!is.null(censoring) && !identical(family, "censored_normal")) {
    bad_argument(paste("`censoring` names the bounds of a censored outcome; it",
                       "needs `family = \"censored_normal\"`."))
  }
  if (!identical(variance, "varying") &&
      !(.mixture_normal(family) || .mixture_overdispersed(family) ||
          .mixture_beta(family))) {
    bad_argument(paste("`variance` applies to the gaussian, censored normal,",
                       "negative binomial and beta families only."))
  }
  if (.mixture_beta(family) && !variance %in% c("varying", "equal")) {
    bad_argument(paste("A beta outcome has one precision per class",
                       "(`variance = \"varying\"`) or one shared (`\"equal\"`)."))
  }
  if (!is.null(id) && !id %in% names(data)) {
    bad_argument(sprintf("`id` names column `%s`, which `data` does not have.",
                         id))
  }
  if (!identical(nesting, "two-level") && is.null(cluster) &&
      length(all.vars(group_membership)) > 0L) {
    bad_argument(paste("`group_membership` applies to the two-level model",
                       "only (`id` with `n_group_classes >= 2`)."))
  }
  if (!isTRUE(attr(stats::terms(membership), "intercept") == 1L)) {
    bad_argument("`membership` must keep its intercept.")
  }

  used <- unique(c(all.vars(formula), all.vars(common %||% ~1),
                   all.vars(membership), all.vars(group_membership),
                   all.vars(random %||% ~1),
                   all.vars(inflation_covariates %||% ~1), id, cluster, also_used))
  absent <- setdiff(used, names(data))
  if (length(absent) > 0L) {
    stop(errorCondition(sprintf("`data` has no column%s %s.",
                                if (length(absent) > 1L) "s" else "",
                                paste(sprintf("`%s`", absent), collapse = ", ")),
                        class = "latents_bad_data", call = NULL))
  }
  complete <- stats::complete.cases(data[used])
  if (!all(complete)) {
    if (identical(missing, "error")) {
      stop(errorCondition(sprintf(paste(
        "%d of %d rows have a missing value in a variable the model uses.",
        "Describe the missingness first; pass `missing = \"omit\"` to drop",
        "those rows."), sum(!complete), length(complete)),
        class = "latents_missing_data", call = NULL))
    }
    warning(warningCondition(sprintf(paste(
      "Dropped %d of %d rows with a missing value in a model variable",
      "(complete-case analysis)."), sum(!complete), length(complete)),
      class = "latents_rows_dropped", call = NULL))
  }
  kept_rows <- which(complete)
  formulas <- list(formula, membership, group_membership, random,
                   inflation_covariates)
  outside <- if (is.null(support)) rep(FALSE, length(kept_rows)) else
    .mixture_outside_support(data[kept_rows, , drop = FALSE],
                             support[kept_rows], formulas,
                             ordinal = family %in% c("ordinal", "nominal"))
  kept_rows <- kept_rows[!outside]
  data <- data[kept_rows, , drop = FALSE]
  n <- nrow(data)
  # Refuse a one-level factor before announcing the dropped rows, so a
  # subgroup selected by zero weights is told the real reason only.
  .mixture_require_levels(data, formulas, weighted = !is.null(support))
  if (any(outside)) {
    warning(warningCondition(sprintf(paste(
      "Left out %d row%s of weight zero carrying a factor level or outcome",
      "category that no row of positive weight has: the model has no",
      "parameter for it."), sum(outside), if (sum(outside) > 1L) "s" else ""),
      class = "latents_rows_dropped", call = NULL))
  }

  frame <- stats::model.frame(formula, data = data, na.action = stats::na.fail,
                              drop.unused.levels = TRUE)
  model_terms <- stats::terms(frame)
  full_design <- stats::model.matrix(model_terms, frame)
  offset <- stats::model.offset(frame) %||% rep(0, n)
  if (any(!is.finite(full_design)) || any(!is.finite(offset))) {
    stop(errorCondition("The evaluated regression design and offsets must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  response <- .mixture_response(stats::model.response(frame), family)
  ordinal <- identical(family, "ordinal")
  categorical <- family %in% c("ordinal", "nominal")
  # Refused on the formula, not on its values: an offset of zeros at the fit
  # would be ignored for new data whose offset is not (review 2026-12-11).
  if (identical(family, "nominal") && !is.null(attr(model_terms, "offset"))) {
    bad_argument(paste("A nominal outcome has one linear predictor per category",
                       "but the first, so an offset has no single place in it;",
                       "remove `offset()` from `formula`."))
  }
  if (ordinal && !isTRUE(attr(model_terms, "intercept") == 1L)) {
    bad_argument(paste("An ordinal regression's thresholds take the intercept's",
                       "place, so `formula` must keep its intercept (no `- 1`",
                       "or `0 +`)."))
  }

  common_names <- if (is.null(common)) character() else
    .mixture_common_columns(common, model_terms, full_design)
  # The thresholds stand in for an ordinal regression's intercept, and they
  # always vary across classes.
  varying_names <- setdiff(colnames(full_design),
                           c(common_names, if (ordinal) "(Intercept)"))
  if (length(varying_names) == 0L && !ordinal) {
    bad_argument("At least one term must vary across classes.")
  }
  x <- full_design[, varying_names, drop = FALSE]
  z <- full_design[, common_names, drop = FALSE]

  group_values <- if (!is.null(id)) data[[id]] else NULL
  group_levels <- if (!is.null(id)) sort(unique(group_values)) else NULL
  group_index <- if (!is.null(id)) match(group_values, group_levels) else NULL
  n_groups <- length(group_levels)

  membership_design <- .mixture_membership_design(membership, data)
  group_membership_design <- .mixture_membership_design(group_membership, data)
  row_membership <- membership_design$matrix
  inflation_design <- .mixture_inflation_design(inflation_covariates, data)
  w <- row_membership
  v <- matrix(1, max(n_groups, 1L), 1L, dimnames = list(NULL, "(Intercept)"))
  if (identical(nesting, "group")) {
    w <- .mixture_group_design(row_membership, group_index, "membership")
  }
  if (identical(nesting, "two-level")) {
    w <- row_membership[, colnames(row_membership) != "(Intercept)",
                        drop = FALSE]
    v <- .mixture_group_design(group_membership_design$matrix,
                              group_index, "group_membership")
  }

  # Rows of weight zero are not in the sample, so they neither add a repeat
  # to a person nor a covariate pattern (review 2026-12-11).
  carried <- if (is.null(support)) rep(TRUE, n) else support[kept_rows]
  # A person seen once is a row: singleton groups identify no more than rows.
  singleton_groups <- identical(nesting, "group") &&
    all(tabulate(group_index[carried], n_groups) <= 1L)
  # A row of zero trials carries no outcome: the guard reads the others.
  if (n_classes > 1L && identical(family, "binomial") &&
      all(response$trials[carried & response$trials > 0] == 1) &&
      (!identical(nesting, "group") || singleton_groups)) {
    stop(errorCondition(paste(
      "A mixture of binary regressions with one binary outcome per class",
      "assignment is not supported. Identification depends on the covariate",
      "design and model constraints. Give each",
      "class assignment several outcomes with `id` and",
      "`class_level = \"group\"`, or supply binomial counts as",
      "`cbind(successes, failures)`."),
      class = "latents_not_identified", call = NULL))
  }
  # Inflation covariates with slopes shared by the classes identify each
  # class's intercept through the ratios of the counts' state masses.
  one_row_each <- identical(nesting, "observation") || singleton_groups
  if (n_classes > 1L && .mixture_zero_inflated(family) && one_row_each &&
      identical(inflation, "varying") && ncol(w) == 1L && is.null(inflation_design)) {
    # The mixture is sum_k w_k pi_k at zero plus the Poisson parts weighted
    # w_k (1 - pi_k): K free quantities for the 2K - 1 parameters w and pi.
    stop(errorCondition(paste(
      "A zero-inflation probability per class is not identified when every",
      "row has its own class and the class probabilities have no covariate:",
      "the data cannot say which class a structural zero belongs to. Use",
      "`inflation = \"equal\"`, or give each class assignment several",
      "outcomes with `id` and `class_level = \"group\"`."),
      class = "latents_not_identified", call = NULL))
  }
  if (categorical) {
    # An intercept of a nominal outcome is a design column like any other.
    .ordinal_check_identified(length(response$levels), n_classes,
                              if (singleton_groups) "observation" else nesting,
                              length(setdiff(c(varying_names, common_names), "(Intercept)")),
                              family)
  }
  # Classes sit on rows except under `class_level = "group"`; group classes
  # (two-level) sit on groups and are checked below.
  units <- if (identical(nesting, "group")) n_groups else n
  # One of several outcomes (`joint`) may be on few rows: the joint model
  # counts its units (R/mixture-regression-multivariate.R).
  if (!joint && units <= n_classes) {
    stop(errorCondition(sprintf(paste(
      "%d %s cannot support %d classes."), units,
      if (identical(nesting, "group")) "groups" else "rows", n_classes),
      class = "latents_bad_data", call = NULL))
  }
  if (identical(nesting, "two-level") && n_groups <= n_group_classes) {
    stop(errorCondition(sprintf("%d groups cannot support %d group classes.",
                                n_groups, n_group_classes),
                        class = "latents_bad_data", call = NULL))
  }

  if (.mixture_beta(family) && max(response$y[carried]) == min(response$y[carried])) {
    stop(errorCondition(paste(
      "The beta outcome takes one value in every row of positive weight: it has",
      "no spread for a precision to describe."), class = "latents_bad_data", call = NULL))
  }
  bounds <- if (identical(family, "censored_normal")) {
    # Rows of zero weight neither set nor move a bound.
    .mixture_censoring_bounds(response$y[carried], censoring)
  }
  y_variance <- if (.mixture_normal(family))
    .mixture_gaussian_reference(response$y, offset, full_design) else 1
  clusters <- if (is.null(cluster)) NULL else
    .growth_cluster_spec(data[[cluster]], group_index, row_membership,
                         group_membership_design$matrix, n_group_classes)
  random_frame <- if (is.null(random)) NULL else stats::model.frame(
    random, data = data, na.action = stats::na.fail, drop.unused.levels = TRUE)
  random_design <- if (is.null(random)) NULL else
    stats::model.matrix(stats::terms(random_frame), random_frame)
  if (any(!is.finite(random_design))) {
    stop(errorCondition("The evaluated random-effects design must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  spec <- c(list(
    family = family, nesting = nesting, variance = variance,
    n = n, n_classes = n_classes,
    n_group_classes = if (identical(nesting, "two-level")) n_group_classes else 1L,
    y = response$y, trials = response$trials,
    log_normalizer = switch(family,
      gaussian = ,
      censored_normal = rep(0, n),
      binomial = lchoose(response$trials, response$y),
      poisson = ,
      zero_inflated_poisson = ,
      zero_inflated_negative_binomial = ,
      negative_binomial = -lgamma(response$y + 1),
      beta = ,
      ordinal = ,
      nominal = rep(0, n)),
    x = x, z = z, offset = as.numeric(offset),
    w = w, v = v,
    intercept_only = ncol(w) == 1L && identical(colnames(w), "(Intercept)"),
    group_intercept_only = ncol(v) == 1L &&
      identical(colnames(v), "(Intercept)"),
    id = id, group_index = group_index, group_levels = group_levels,
    n_groups = n_groups,
    min_variance = min_variance * max(y_variance, .Machine$double.xmin),
    kept_rows = kept_rows,
    terms = model_terms, xlevels = stats::.getXlevels(model_terms, frame),
    contrasts = attr(full_design, "contrasts"), model_data = data[used],
    formula = formula, common = common, membership = membership,
    membership_design = membership_design,
    group_membership_design = group_membership_design,
    group_membership = group_membership, response_name =
      deparse1(formula[[2L]]),
    random = random,
    random_design = random_design,
    random_terms = if (is.null(random)) NULL else stats::terms(random_frame),
    random_xlevels = if (is.null(random)) NULL else
      stats::.getXlevels(stats::terms(random_frame), random_frame),
    cluster = cluster), clusters,
    if (categorical) list(n_categories = length(response$levels),
                      category_levels = response$levels,
                      category_values = response$values,
                      category_kind = response$kind),
    if (identical(thresholds, "equal")) list(thresholds = "equal"),
    if (identical(link, "probit")) list(link = "probit"),
    if (!is.null(response$binary_levels)) list(binary_levels = response$binary_levels),
    if (!is.null(bounds)) list(censoring = censoring, bounds = bounds),
    # The largest precision of a beta class, from the rows of positive weight
    # (R/positive-indicators.R): a class that fits its rows exactly has none.
    if (.mixture_beta(family)) list(
      precision_ceiling = .latents_beta_precision_ceiling(response$y[carried])),
    if (.mixture_zero_inflated(family)) list(
      inflation = inflation, inflation_covariates = inflation_covariates,
      inflation_design = inflation_design,
      inflation_x = inflation_design$matrix))
  if (categorical) .ordinal_check_patterns(spec, carried, one_row_each)
  spec
}

#' Censoring points of a censored-normal outcome
#'
#' The observed minimum (`"below"`), maximum (`"above"`) or both, as Mplus
#' takes them for `CENSORED ARE y (b)` and `(a)`: a value at a censoring
#' point says only that the latent normal outcome lies at or beyond it.
#' @param y The outcome on the fitted rows.
#' @param censoring `"below"`, `"above"` or `"both"`.
#' @return A named vector `c(lower =, upper =)`, infinite on a side that is
#'   not censored; `latents_not_identified` when every value is at a bound
#'   (the residual standard deviation then has no information).
#' @noRd
.mixture_censoring_bounds <- function(y, censoring) {
  bounds <- c(lower = if (censoring %in% c("below", "both")) min(y) else -Inf,
              upper = if (censoring %in% c("above", "both")) max(y) else Inf)
  if (all(y <= bounds[["lower"]] | y >= bounds[["upper"]])) {
    stop(errorCondition(paste(
      "Every value of the censored outcome is at a censoring point, so its",
      "spread cannot be estimated. Check `censoring`, or use a binary family."),
      class = "latents_not_identified", call = NULL))
  }
  bounds
}

#' Refuse repeated categorical mixtures with too few response patterns
#'
#' With no predictors and constant offsets, repeated observations of a person
#' are exchangeable within class. Their count vector determines the person's
#' likelihood, so it bounds the number of identifiable parameters.
#'
#' A categorical outcome also needs three repeats. With two, the data are the
#' pair distribution A diag(pi) A' of the classes' category probabilities A
#' (C x K), a symmetric matrix of rank K that a continuum of other pairs
#' (B, rho), B = A M for invertible M, factor the same way: the mixture is
#' not identified whatever the count of parameters (review 2026-12-11: K = 2,
#' C = 3 and T = 2 passed the count bound, 5 against 5). Three conditionally
#' independent repeats identify it generically (Kruskal 1977; Allman, Matias
#' and Rhodes 2009).
#' @param spec The regression specification.
#' @return `NULL`, invisibly; raises `latents_not_identified`.
#' @references Kruskal, J. B. (1977). Three-way arrays: Rank and uniqueness
#'   of trilinear decompositions, with application to arithmetic complexity
#'   and statistics. Linear Algebra and its Applications, 18(2), 95-138.
#'   Allman, E. S., Matias, C., & Rhodes, J. A. (2009).
#'   Identifiability of parameters in latent structure models with many
#'   observed variables. The Annals of Statistics, 37(6A), 3099-3132.
#' @noRd
.mixture_check_group_capacity <- function(spec) {
  stopifnot(is.list(spec))
  if (!identical(spec$nesting, "group") || spec$n_classes < 2L ||
      !spec$family %in% c("binomial", "ordinal", "nominal") ||
      !is.null(spec$random) || !is.null(spec$cluster) ||
      !spec$intercept_only || ncol(spec$z) > 0L ||
      any(colnames(spec$x) != "(Intercept)") ||
      length(unique(spec$offset)) != 1L) return(invisible(NULL))
  groups <- spec$group_index[(spec$row_weights %||% rep(1, spec$n)) > 0]
  if (identical(spec$family, "binomial")) {
    trials <- spec$trials[(spec$row_weights %||% rep(1, spec$n)) > 0]
    capacity <- max(rowsum(trials, groups, reorder = FALSE))
  } else {
    largest <- max(tabulate(groups, spec$n_groups))
    if (largest < 3L) {
      stop(errorCondition(sprintf(paste(
        "A mixture of repeated %s outcomes without predictors needs at least",
        "three outcomes from some class assignment; with at most %d, the",
        "classes' category probabilities are not identified (the pair",
        "distribution has many class decompositions). Give persons three or",
        "more outcomes, or add predictors."), spec$family, largest),
        class = "latents_not_identified", call = NULL))
    }
    capacity <- choose(largest + spec$n_categories - 1L,
                       spec$n_categories - 1L) - 1
  }
  parameters <- .mixture_count_parameters(spec)
  if (capacity < parameters) {
    stop(errorCondition(sprintf(paste(
      "The repeated %s outcomes without predictors identify at most %g",
      "response-count parameters, but this model has %d. Use fewer classes",
      "or a design with more repeated outcomes."), spec$family, capacity,
      parameters), class = "latents_not_identified", call = NULL))
  }
  invisible(NULL)
}

#' Which rows of a weighted fit carry positive weight
#'
#' Read before the weights are validated, so that only an exact zero marks a
#' row as absent; a missing or negative weight is left for
#' `.latents_sampling_weights()` to refuse.
#' @param data The data frame passed to the fit.
#' @param weights `NULL`, or the weight argument as given.
#' @return `NULL` when no row has weight zero, otherwise one logical per row
#'   of `data`, `FALSE` for a row of weight zero.
#' @noRd
.mixture_row_support <- function(data, weights) {
  if (!is.character(weights) || length(weights) != 1L || is.na(weights) ||
      !weights %in% names(data) || !is.numeric(data[[weights]])) {
    return(NULL)
  }
  value <- data[[weights]]
  supported <- is.na(value) | value != 0
  if (all(supported)) NULL else supported
}

#' Zero-weight rows whose categorical values the rows of positive weight lack
#'
#' Checks every factor, character or logical variable of the model frames
#' (the predictors, the membership covariates and the random effects), and an
#' ordinal outcome.
#' @param data The complete rows.
#' @param carrying One logical per row, `FALSE` for weight zero.
#' @param formulas The model's formulas; `NULL` entries are skipped.
#' @param ordinal Whether the outcome is ordinal (its categories then count).
#' @return One logical per row, `TRUE` for a row to leave out.
#' @noRd
.mixture_outside_support <- function(data, carrying, formulas, ordinal) {
  none <- rep(FALSE, nrow(data))
  # With no row of positive weight there is no support to restrict to: the
  # weights check refuses the fit (`latents_bad_weights`) once the design is
  # built, as it did before zero-weight rows were dropped.
  if (all(carrying) || !any(carrying)) return(none)
  columns <- .mixture_categorical_columns(data, formulas, ordinal = ordinal,
                                          logical = TRUE)
  Reduce(`|`, lapply(columns, function(column) {
    !carrying & !(column %in% column[carrying])
  }), none)
}

#' The categorical variables of the model's formulas
#'
#' @param data The rows to evaluate the formulas on.
#' @param formulas The model's formulas; `NULL` entries are skipped.
#' @param ordinal Whether an ordinal outcome counts (otherwise the outcome is
#'   left out).
#' @param logical Whether logical variables count.
#' @return A named list of the factor and character (and, with `logical`,
#'   logical) columns of the model frames, named by the variable.
#' @noRd
.mixture_categorical_columns <- function(data, formulas, ordinal = FALSE,
                                         logical = FALSE) {
  unlist(lapply(Filter(Negate(is.null), formulas), function(formula) {
    frame <- stats::model.frame(formula, data, na.action = stats::na.pass)
    categorical <- vapply(frame, function(column) {
      is.null(dim(column)) && (is.factor(column) || is.character(column) ||
                                 (logical && is.logical(column)))
    }, logical(1))
    response <- attr(attr(frame, "terms"), "response")
    if (isTRUE(response > 0L)) categorical[response] <- ordinal
    as.list(frame[categorical])
  }), recursive = FALSE)
}

#' Refuse a factor predictor with a single observed level
#'
#' A factor or character predictor (in the regression, membership or
#' random-effects formula) needs two distinct values among the rows fitted:
#' with one there is nothing to contrast, and base R's model matrix stops
#' with an unclassed error. With sampling weights the fitted rows are those
#' of positive weight (and any zero-weight row sharing their levels), so a
#' subgroup selected by zero weights whose indicator is in the formula lands
#' here.
#' @param data The fitted rows.
#' @param formulas The model's formulas; `NULL` entries are skipped.
#' @param weighted Whether rows of weight zero were left out first (only
#'   changes the message).
#' @return `NULL`, invisibly; raises `latents_bad_data`.
#' @noRd
.mixture_require_levels <- function(data, formulas, weighted = FALSE) {
  columns <- .mixture_categorical_columns(data, formulas)
  single <- vapply(columns, function(column) {
    length(unique(as.character(column))) < 2L
  }, logical(1))
  if (any(single)) {
    offending <- unique(names(columns)[single])
    several <- length(offending) > 1L
    stop(errorCondition(sprintf(paste(
      "%s %s a single value among the %s rows, so %s nothing to contrast.",
      "Drop %s from the model or fit the subgroup without it."),
      paste(sprintf("`%s`", offending), collapse = ", "),
      if (several) "take" else "takes",
      if (weighted) "fitted (positive-weight)" else "fitted",
      if (several) "they have" else "it has",
      if (several) "them" else "it"),
      class = "latents_bad_data", call = NULL))
  }
  invisible(NULL)
}

#' The design columns of the terms shared by every class
#'
#' A `common` term is matched to a term of `formula` by the variables it
#' involves (so `~ b:a` matches `a:b`), and contributes every design column
#' that term produces in `formula`'s own coding: a factor shares its contrast
#' columns, not the full dummy set a formula without intercept would build.
#' Columns follow the order of the terms in `common`.
#'
#' @param common A one-sided formula.
#' @param model_terms The terms of the fitted formula.
#' @param full_design Its model matrix (with the `assign` attribute).
#' @return A character vector of column names of `full_design`; raises
#'   `latents_bad_argument` for a term `formula` does not have, or for a
#'   `common` with no term at all (a shared intercept).
#' @noRd
.mixture_common_columns <- function(common, model_terms, full_design) {
  term_keys <- function(terms) {
    factors <- attr(terms, "factors")
    if (length(factors) == 0L) return(character())
    vapply(seq_len(ncol(factors)), function(j) {
      paste(sort(rownames(factors)[factors[, j] > 0]), collapse = "\r")
    }, character(1))
  }
  common_terms <- stats::terms(common)
  labels <- attr(common_terms, "term.labels")
  if (length(labels) == 0L) {
    # `"intercept"` and `~ 1` used to be accepted and to change nothing: the
    # intercept stayed class-specific without a word (REG-8).
    stop(errorCondition(paste(
      "`common` names no predictor term. An intercept shared by every class",
      "is not supported (`\"intercept\"` and `~ 1` ask for one); give the",
      "predictor terms whose coefficients the classes share, or leave",
      "`common = NULL`."), class = "latents_bad_argument", call = NULL))
  }
  position <- match(term_keys(common_terms), term_keys(model_terms))
  if (anyNA(position)) {
    stop(errorCondition(sprintf(paste(
      "`common` names %s, which `formula` does not produce; every shared",
      "term must also be in `formula`."),
      paste(sprintf("`%s`", labels[is.na(position)]), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  assign <- attr(full_design, "assign")
  columns <- unlist(lapply(position, function(term) which(assign == term)))
  colnames(full_design)[as.integer(columns)]
}

#' Retain the membership design's coding for prediction
#' @noRd
.mixture_membership_design <- function(formula, data) {
  frame <- stats::model.frame(formula, data, na.action = stats::na.fail,
                              drop.unused.levels = TRUE)
  terms <- stats::terms(frame)
  design <- stats::model.matrix(terms, frame)
  if (any(!is.finite(design))) {
    stop(errorCondition("The evaluated membership design must be finite.",
                        class = "latents_bad_data", call = NULL))
  }
  list(matrix = design, terms = terms,
       xlevels = stats::.getXlevels(terms, frame),
       contrasts = attr(design, "contrasts"))
}

#' Design of the zero-inflation logit's covariates
#'
#' The covariates of `inflation_covariates`, without an intercept column: the
#' intercept is the class's (or the shared) inflation logit itself.
#' @param formula A one-sided formula, or `NULL`.
#' @param data The kept rows.
#' @return `NULL` when there is no covariate; otherwise the list of
#'   `.mixture_membership_design()` with its `matrix` stripped of the
#'   intercept.
#' @noRd
.mixture_inflation_design <- function(formula, data) {
  if (is.null(formula)) return(NULL)
  design <- .mixture_membership_design(formula, data)
  design$matrix <- design$matrix[, colnames(design$matrix) != "(Intercept)",
                                 drop = FALSE]
  if (ncol(design$matrix) == 0L) return(NULL)
  rank <- qr(cbind(1, design$matrix))$rank
  if (rank < ncol(design$matrix) + 1L) {
    stop(errorCondition(paste(
      "The zero-inflation covariates are linearly dependent (with each other",
      "or the intercept), so their slopes are not identified. Drop the",
      "redundant terms."), class = "latents_not_identified", call = NULL))
  }
  constant <- vapply(seq_len(ncol(design$matrix)), function(j) {
    isTRUE(all.equal(min(design$matrix[, j]), max(design$matrix[, j])))
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(paste(
      "The zero-inflation covariate%s %s %s constant, so %s the intercept",
      "of the inflation logit."), if (sum(constant) > 1L) "s" else "",
      paste(sprintf("`%s`", colnames(design$matrix)[constant]), collapse = ", "),
      if (sum(constant) > 1L) "are" else "is",
      if (sum(constant) > 1L) "they duplicate" else "it duplicates"),
      class = "latents_not_identified", call = NULL))
  }
  design
}

#' Resolve the outcome to counts and trials
#' @param response The model response (vector, factor or two-column matrix).
#' @param family Family name.
#' @param levels For the ordinal and nominal families on new data: the
#'   fitted categories; for a binomial factor outcome on new data, its two
#'   fitted levels (failure, success).
#' @return A list of numeric `y` and `trials` (and, for the ordinal and
#'   nominal families, the categories; see `.ordinal_response()` and
#'   `.nominal_response()`; for a binomial factor, `binary_levels`).
#' @noRd
.mixture_response <- function(response, family, levels = NULL) {
  if (identical(family, "ordinal")) return(.ordinal_response(response, levels))
  if (identical(family, "nominal")) return(.nominal_response(response, levels))
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  whole <- function(v) all(abs(v - round(v)) < sqrt(.Machine$double.eps))
  if (identical(family, "binomial")) {
    if (!is.null(levels) && (is.factor(response) || is.character(response))) {
      # New data of a factor fit: success is the fitted second level, by
      # label, whatever the new factor's own levels (review 2026-12-11).
      values <- as.character(response)
      unknown <- setdiff(unique(values), levels)
      if (length(unknown) > 0L) {
        bad_data(sprintf(
          "The outcome has categories the model was not fitted with: %s.",
          paste(sprintf("`%s`", unknown), collapse = ", ")))
      }
      return(list(y = as.numeric(values == levels[2L]),
                  trials = rep(1, length(values))))
    }
    if (!is.numeric(response) && !is.logical(response) && !is.factor(response)) {
      bad_data("A binomial outcome must be numeric, logical or a two-level factor.")
    }
    if (is.matrix(response)) {
      if (ncol(response) != 2L) {
        bad_data("A binomial matrix outcome must be cbind(successes, failures).")
      }
      y <- as.numeric(response[, 1L])
      trials <- y + as.numeric(response[, 2L])
    } else if (is.factor(response)) {
      if (nlevels(response) != 2L) {
        bad_data("A factor outcome for the binomial family needs two levels.")
      }
      y <- as.numeric(response == levels(response)[2L])
      trials <- rep(1, length(y))
    } else {
      y <- as.numeric(response)
      trials <- rep(1, length(y))
    }
    if (any(!is.finite(y)) || any(!is.finite(trials)) ||
        any(y < 0) || any(y > trials) || !whole(y) || !whole(trials)) {
      bad_data(paste("A binomial outcome must be 0/1, logical, a two-level",
                     "factor, or whole-number counts with successes not",
                     "exceeding trials."))
    }
    return(c(list(y = y, trials = trials),
             if (is.factor(response)) list(binary_levels = levels(response))))
  }
  if (is.matrix(response) || is.factor(response) || !is.numeric(response)) {
    bad_data(sprintf("The %s family needs a numeric outcome.", family))
  }
  y <- as.numeric(response)
  if (any(!is.finite(y))) bad_data("The outcome must contain only finite values.")
  if (family %in% c("poisson", "negative_binomial", "zero_inflated_poisson",
                    "zero_inflated_negative_binomial") &&
      (any(y < 0) || !whole(y))) {
    bad_data(sprintf("A %s outcome must be non-negative whole numbers.", family))
  }
  if (identical(family, "beta") && any(y <= 0 | y >= 1)) {
    bad_data(paste("A beta outcome must hold numbers strictly between 0 and 1;",
                   "a beta density has no mass at 0 or 1."))
  }
  list(y = y, trials = rep(1, length(y)))
}

#' Collapse a row-level design to one row per group, checking constancy
#' @param design Row-level design matrix.
#' @param group_index Integer group of each row.
#' @param argument Argument name, for the message.
#' @return A `G x r` design matrix.
#' @noRd
.mixture_group_design <- function(design, group_index, argument) {
  first <- match(seq_len(max(group_index)), group_index)
  collapsed <- design[first, , drop = FALSE]
  spread <- abs(design - collapsed[group_index, , drop = FALSE])
  if (any(spread > sqrt(.Machine$double.eps) * (1 + abs(design)))) {
    stop(errorCondition(sprintf(paste(
      "`%s` covariates must be constant within each group, because they",
      "predict a group-level class."), argument),
      class = "latents_bad_data", call = NULL))
  }
  rownames(collapsed) <- NULL
  collapsed
}

#' Outcome families of a mixture regression
#'
#' @description
#' This reference explains the outcome distributions that
#' [mixture_regression()] fits through the `family` argument. It covers link
#' functions, model parameters, and family-specific options for continuous,
#' count, proportion, censored, ordinal, and nominal outcomes. For example, a
#' researcher studying student persistence might compare latent classes using a
#' binary pass-fail outcome or an ordinal engagement rating. The family
#' `"two_part"` is described in [growth-two-part], and the families of a time
#' to an event in [survival-mixtures].
#'
#' @section When to use it:
#' Researchers use these families when an outcome is not a plain continuous
#' score, or when distinct latent classes follow different response rules. Each
#' family matches a measurement scale, such as counts, proportions, censored
#' scores, ordered categories, or unordered categories.
#'
#' Compared with a single-class regression, a mixture regression allows
#' parameters to differ across unobserved classes. Compared with a basic latent
#' class model that ignores covariates, these families let class responses
#' depend on predictors, longitudinal trajectories, or random effects.
#'
#' @section How to ask for it:
#' Pass a family name to `family` inside [mixture_regression()], for example
#' `mixture_regression(..., family = "binomial")`.
#'
#' * `family`: Selects the outcome distribution, such as `"gaussian"`,
#'   `"binomial"`, `"poisson"`, `"negative_binomial"`,
#'   `"zero_inflated_poisson"`, `"zero_inflated_negative_binomial"`, `"beta"`,
#'   `"censored_normal"`, `"ordinal"`, or `"nominal"`.
#' * `link`: Chooses the link function where supported, such as `"probit"` for
#'   `"binomial"` or `"ordinal"`.
#' * `variance`: Controls whether the residual standard deviation, dispersion,
#'   or precision is class-specific or, with `"equal"`, shared across classes.
#' * `inflation`: Controls whether structural-zero probabilities in the
#'   zero-inflated families are class-specific or shared via
#'   `inflation = "equal"`.
#' * `inflation_covariates`: Adds covariates to model structural-zero
#'   probabilities in the zero-inflated families.
#' * `censoring`: Names the sides on which a `"censored_normal"` outcome is
#'   censored.
#' * `thresholds`: Controls whether `"ordinal"` thresholds are class-specific
#'   or shared via `thresholds = "equal"`.
#'
#' @section Reading the result:
#' The main outputs are the coefficient table, the classes table, fitted or
#' predicted values, and plots. In a coefficient table, one row represents a
#' model term or threshold for a class, and `exp_estimate` reports
#' exponentiated effects where applicable.
#'
#' In `"zero_inflated_poisson"`, `get_results(fit, "inflation")` returns
#' logits, while the classes table reports each class's inflation probability
#' averaged over its rows. In `"beta"`, the classes table reports each class
#' `precision`. In `"censored_normal"`, coefficients and residual standard
#' deviations describe the latent outcome, while class means are the censored
#' outcome means. In `"ordinal"`, thresholds appear as
#' `"threshold:<lower>|<upper>"`, shared thresholds appear under `"common"`,
#' and classes after the first report `"(Intercept)"` as a relative level. In
#' `"nominal"`, the coefficient table includes a `category` column, `predict()`
#' returns category probabilities, and `get_results(fit, "fitted")` returns the
#' observed and most probable categories with the posterior-weighted
#' probability of the observed one.
#'
#' @section Requirements:
#' Outcomes must match the chosen family and contain at least two observed
#' categories for ordinal and nominal models. The categories are those
#' observed. Values of `0` or `1` are refused for `"beta"`. For `"nominal"`,
#' category labels cannot contain `:`, which separates category and term in a
#' coefficient's name, and `offset()` is refused.
#'
#' Identification requires enough information per unit, where a unit is a row
#' or an `id` group under `class_level = "group"`. Single-outcome ordinal or
#' nominal mixtures without predictors are refused because they are not
#' identified: a mixture of categorical distributions is itself a categorical
#' distribution. Binary mixtures with one trial per unit, aside from zero-trial
#' rows, are refused. Ordinal or nominal mixtures with one outcome per unit and
#' two categories are also refused. In both cases, whether they are identified
#' depends on the covariate design, which the package does not assess. Give
#' each unit several outcomes, or for a binomial outcome counts with more than
#' one trial per row. Single-level ordinal or nominal mixtures are refused when
#' they have more free parameters than the distinct covariate patterns of their
#' rows of positive weight can identify. Growth models are refused when
#' random-effects and residual covariances cannot be separated.
#'
#' @section Technical details:
#' ## The model
#'
#' * `"gaussian"` uses an identity link with a residual standard deviation per
#'   class or one shared across classes.
#' * `"binomial"` uses a logit link by default, or a probit link when
#'   `link = "probit"` with `P(Y = 1 | x, k) = pnorm(x' beta_k)` (Bliss, 1934).
#'   Outcomes may be `0/1`, logical, a two-level factor with the second level
#'   as success, or `cbind(successes, failures)`.
#' * `"poisson"` uses a log link and honours `offset()`.
#' * `"negative_binomial"` uses a log link with an NB2 variance of
#'   `mu + alpha * mu^2` and class-specific or shared dispersion. A dispersion
#'   estimated at zero corresponds to the Poisson limit and is reported with a
#'   warning and no standard error.
#' * `"zero_inflated_poisson"` treats each count in a class as a structural
#'   zero with probability `inflation`, and otherwise uses a log-link Poisson
#'   model (Lambert, 1992). The class mean is `(1 - inflation) * exp(eta)`.
#'   Classes may have separate `inflation` values or share one with
#'   `inflation = "equal"`. A zero estimate means that the class has no excess
#'   zeros and is reported with a warning and no standard error. Estimating
#'   class-specific `inflation` requires several outcomes per class assignment
#'   via `id` with `class_level = "group"`, a `membership` covariate, or
#'   `inflation_covariates`; otherwise the fit is refused.
#'   `inflation_covariates` models `logit(inflation) = a_k + w * g` with
#'   covariate `w`, slope `g` shared across classes, and intercept `a_k` of the
#'   class or shared by all. With `inflation = "equal"` this matches the Mplus
#'   defaults, `u#1 ON x` in `%OVERALL%` (User's Guide examples 7.2 and 8.11).
#' * `"zero_inflated_negative_binomial"` combines a structural zero probability
#'   with NB2 counts (Greene, 1994), using the dispersion structure of
#'   `"negative_binomial"`.
#' * `"beta"` models proportions strictly between `0` and `1` with mean
#'   `mu = plogis(eta)`, a logit link, and precision `phi` per class or shared
#'   when `variance = "equal"`. Its parameterization is
#'   `y ~ Beta(mu * phi, (1 - mu) * phi)` with variance
#'   `mu * (1 - mu) / (1 + phi)` (Ferrari and Cribari-Neto, 2004), matching
#'   `betareg::betareg()` and, with classes, `betareg::betamix()`. With `id`
#'   and `class_level = "group"`, it fits a group-based trajectory model for
#'   proportions. A class that fits its rows exactly has no maximum, because
#'   its precision rises without bound, so `1 + phi` is capped at
#'   `1e6 * m * (1 - m) / v` using outcome mean `m` and variance `v`. Starts
#'   hitting that ceiling are set aside with a warning, like Gaussian classes
#'   at `min_variance`. With `random`, persons receive normal random effects on
#'   the logit of the mean, as described in [growth-integration], and
#'   `known_class`, `restrict`, and multi-outcome lists work as in other
#'   families.
#' * `"censored_normal"` models a latent normal outcome with an identity link
#'   and class-specific or shared residual standard deviation (`variance`). It
#'   is observed at the censoring bound when beyond it (Tobin, 1958). Values at
#'   a bound contribute the tail probability, and other values contribute the
#'   normal density. Bounds are the observed minimum and maximum on sides named
#'   by `censoring`, matching Mplus `CENSORED ARE y (b)` and `(a)`. With a time
#'   predictor, `id`, and `class_level = "group"`, it gives the censored-normal
#'   trajectory model of PROC TRAJ (`CNORM`).
#' * `"ordinal"` fits cumulative-logit (proportional-odds) models within
#'   classes, `P(Y <= c | x, k) = plogis(t_kc - x' beta_k)` using ordered
#'   thresholds per class in place of an intercept and the `MASS::polr()` sign
#'   convention where positive slopes raise higher-category probabilities.
#'   Outcomes may be ordered factors, factors with their levels taken in order,
#'   or whole numbers. Formulas keep their intercept, which thresholds replace,
#'   and `exp_estimate` on a slope is a cumulative odds ratio. The class mean
#'   (fitted values, trajectories) is the expected category score with
#'   categories scored `1` to `C`, and `predict(type = "probabilities")`
#'   returns category probabilities. With `link = "probit"`, it fits ordered
#'   probit, `P(Y <= c | x, k) = pnorm(t_kc - x' beta_k)`, matching
#'   `MASS::polr(method = "probit")`, Mplus `LINK = PROBIT`, and Latent GOLD
#'   probit outcomes. With `thresholds = "equal"`, classes share thresholds and
#'   differ in level via `P(Y <= c | x, k) = plogis(t_c - a_k - x' beta_k)`
#'   with `a_1 = 0`, giving `C - 1 + K - 1` parameters instead of
#'   `(C - 1) * K`. Shared thresholds appear once, under class `"common"`, and
#'   every class but the first reports an `"(Intercept)"`, its level relative
#'   to class `1`. A positive intercept raises the probability of a higher
#'   category. With time and `class_level = "group"`, this matches Mplus
#'   ordinal latent class growth models with equal thresholds and zero level in
#'   the last class.
#' * `"nominal"` fits multinomial baseline-category logit models (McFadden,
#'   1974), `log P(Y = c | x, k) / P(Y = 1 | x, k) = x' beta_kc`, using the
#'   first category as reference as in `nnet::multinom()`. Outcomes may be
#'   factors (levels in order), text (sorted), or whole numbers. Classes have
#'   coefficients for each non-reference category and term, plus one shared
#'   parameter per category for `common` terms, and `exp_estimate` on a slope
#'   is an odds ratio against the reference. Because no single linear predictor
#'   applies, `offset()` is refused. Nominal outcomes have no class mean.
#'   `predict()` returns category probabilities: `"response"` under the
#'   mixture, and `"class_response"` and `"probabilities"` by class. `plot()`
#'   shows the classes' category probabilities along a numeric predictor and
#'   refuses trajectory views.
#'
#' ## Identification
#'
#' Groups of one row each count as rows. Repeated binary, ordinal, or nominal
#' outcomes without predictors need enough distinct response-count patterns to
#' identify class parameters. Ordinal or nominal cases without predictors need
#' at least three outcomes from some unit (Kruskal, 1977; Allman, Matias, and
#' Rhodes, 2009). Growth models are refused when random-effects and residual
#' covariances cannot be separated. With class-specific residual variances, two
#' common waves do not identify an unrestricted random intercept-slope
#' covariance. Diagonal covariances or proportional class covariances with a
#' shared residual variance can be identified.
#'
#' ## Bookkeeping and output naming
#'
#' Unused factor levels in `membership` and random-effects formulas are dropped
#' before fitting. Identifier names that collide with result columns receive an
#' `id_` or `cluster_` prefix, such as `id = "class"` becoming `id_class`
#' alongside latent `class`, plus a numeric suffix if that name is also taken.
#'
#' ## Standard errors
#'
#' Zero dispersion estimates in `"negative_binomial"` and zero estimates of a
#' class's inflation probability in `"zero_inflated_poisson"` have no standard
#' error.
#'
#' @return
#' Nothing; this page documents [mixture_regression()].
#' @references
#' Allman, E. S., Matias, C., & Rhodes, J. A. (2009). Identifiability of
#' parameters in latent structure models with many observed variables. The
#' Annals of Statistics, 37(6A), 3099-3132.
#'
#' Bliss, C. I. (1934). The method of probits. Science, 79(2037), 38-39.
#'
#' Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates
#' and proportions. Journal of Applied Statistics, 31(7), 799-815.
#'
#' Greene, W. H. (1994). Accounting for excess zeros and sample selection in
#' Poisson and negative binomial regression models. NYU Working Paper EC-94-10.
#'
#' Kruskal, J. B. (1977). Three-way arrays: Rank and uniqueness of trilinear
#' decompositions, with application to arithmetic complexity and statistics.
#' Linear Algebra and its Applications, 18(2), 95-138.
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. Technometrics, 34(1), 1-14.
#'
#' McFadden, D. (1974). Conditional logit analysis of qualitative choice
#' behavior. In P. Zarembka (Ed.), Frontiers in Econometrics (pp. 105-142).
#' Academic Press.
#'
#' Tobin, J. (1958). Estimation of relationships for limited dependent
#' variables. Econometrica, 26(1), 24-36.
#' @seealso
#' [mixture_regression()]
#' @name mixture-regression-families
NULL
