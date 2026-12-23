#' Fit a mixture regression model in which the relationship between an outcome
#' and its predictors differs across latent classes
#'
#' @description
#' `mixture_regression()` fits a mixture of class-specific regressions, in
#' which the relationship between an outcome and its predictors differs across
#' latent classes. Classes can differ in outcome level, in predictor
#' associations or in trajectory over time. Regression parameters and class
#' probabilities are estimated jointly by maximum likelihood.
#'
#' Predictors in `formula` describe variation within classes; covariates in
#' `membership` describe who belongs to which class. A coefficient may be
#' shared by every class (`common`). Class membership can belong to each row
#' or to every row of a unit (`class_level`); with a time predictor and
#' shared membership the classes are trajectories, and `random` adds
#' within-class variation around them (a growth mixture model). Outcomes can
#' be Gaussian, binomial (logit or probit), Poisson, negative binomial,
#' ordinal (logit or probit), nominal or censored normal.
#'
#' @param formula A model formula `outcome ~ predictors` (factors, interactions
#'   and `offset()` are supported), or a list of them: [multivariate-outcomes].
#' @param data A data frame.
#' @param n_classes Number of regression classes; a positive integer. With a
#'   list of two formulas, two numbers such as `c(3, 2)` give each outcome its
#'   own class variable: see *A class variable per outcome* in
#'   [multivariate-outcomes].
#' @param family The distribution of the outcome within a class:
#'   `"gaussian"` (default) for a continuous outcome, `"binomial"` for a
#'   binary outcome or counts of successes and failures, `"poisson"` and
#'   `"negative_binomial"` for counts (the second more dispersed than a
#'   Poisson), `"zero_inflated_poisson"` and
#'   `"zero_inflated_negative_binomial"` for such counts with more zeros,
#'   `"ordinal"` for ordered categories, `"censored_normal"` for a continuous
#'   outcome with a floor or ceiling (Tobit; see `censoring`), `"nominal"` for
#'   unordered categories, `"two_part"` for an amount with zeros
#'   ([growth-two-part]), `"beta"` for a proportion strictly between 0 and 1;
#'   or a survival family of [survival-mixtures].
#'   *Families* gives each link and the accepted outcome codings.
#' @param id `NULL` (default), or the column identifying the units (persons,
#'   schools) the rows belong to.
#' @param class_level What a class is assigned to (see *Nesting*). Under
#'   `"observation"` (default) each row has its own class, so two rows of one
#'   unit can differ in class; under `"group"` all rows of a unit share one
#'   class, so the classes are kinds of units. `"group"` needs `id`.
#' @param n_group_classes Number of second-level group classes (default 1,
#'   none). For `class_level = "observation"` with `id`, classes of the
#'   units: a unit's class sets the class probabilities of its rows. For a
#'   growth mixture with `cluster`, classes of the clusters. More than one
#'   needs `id`.
#' @param common Predictor terms whose coefficients are shared by every
#'   class, as names (`"age"`) or a one-sided formula (`~ age`). Each term
#'   must appear in `formula`; the intercept cannot be shared. `NULL`
#'   (default) lets every coefficient differ between classes.
#' @param membership Covariates of class membership, a multinomial logit
#'   with the first class as reference: names or a one-sided formula (`~ 1`,
#'   the default, for none). Row-level under `"observation"`, constant within
#'   units under `"group"`.
#' @param group_membership Covariates of the group class, as names or a
#'   one-sided formula (`~ 1`, the default, for none); constant within the
#'   units that carry group classes (the `id` units, or the clusters under
#'   `cluster`).
#' @param variance For the Gaussian, negative-binomial and beta families (an
#'   error with the others), whether the classes share their residual variation.
#'   `"varying"` (default) gives each class its own residual standard
#'   deviation (or negative-binomial dispersion, or beta precision); `"equal"`
#'   shares one, so the classes differ only in their coefficients. With `random` only,
#'   `"occasion"` gives one residual variance per occasion (a distinct value
#'   of `residual_time`) shared by the classes, Mplus's default for a growth
#'   mixture, and `"occasion_by_class"` one per occasion and class (see
#'   *Growth mixture models*).
#' @param n_starts Number of random starts (default 10), besides one start
#'   built from the residuals of a pooled regression (and, with the default
#'   `search`, half as many informed starts). Each start runs up to 50 EM
#'   iterations; the better half (at least two) continue to convergence.
#' @param max_iter Maximum EM iterations per start (default 1000).
#' @param tol Convergence tolerance (default `1e-8`), per row: EM stops when
#'   a step changes the log likelihood by no more than `tol` times the number
#'   of rows of positive weight.
#' @param min_variance Floor on a Gaussian residual variance, as a fraction
#'   of the outcome's variance (default `1e-6`). A start in which a class's
#'   residual variance reaches the floor is excluded from selection. In a
#'   growth mixture the same floor bounds each random effect's conditional
#'   variance; a random-effect variance at the floor is kept, with a warning.
#' @param seed Optional integer seed; when given, the caller's random-number
#'   state is restored on exit.
#' @param missing Rows with a missing value in a variable the model uses
#'   stop the fit under `"error"` (default), which counts them, and are
#'   dropped under `"omit"`, with a `latents_rows_dropped` warning that
#'   counts them.
#' @param select_start Which start is reported: `"likelihood"` (default)
#'   the highest log likelihood, converged or not, and `"converged"` the
#'   highest among the converged starts, or among all when none converged.
#'   Starts in which a class emptied or a residual variance reached its
#'   floor are set aside under either rule.
#' @param vcov_type The covariance matrix of the estimates stored with the
#'   fit, the source of the standard errors and confidence intervals:
#'   `"observed"` (default, the inverse observed information), `"robust"`
#'   (the sandwich, clustered on the independent units), `"opg"` (the outer
#'   product of the scores) or `"none"`. Under `"none"` the fit skips the
#'   computation, and a table that needs standard errors computes them on
#'   request (observed information; the sandwich for a weighted fit). A
#'   weighted fit uses `"robust"` by default and accepts only `"robust"` or
#'   `"none"`.
#' @param weights Name of a numeric column holding a sampling weight per
#'   independent unit (per row without `id`, per unit with it): pseudo
#'   maximum likelihood with robust standard errors. A unit of weight zero
#'   is absent from the fit and every criterion but keeps its row and
#'   posterior. `NULL` (default) weights every unit equally.
#' @param random `NULL` (default), or the random effects within classes:
#'   names such as `"time"` (a random intercept and a random slope on time)
#'   or `"intercept"`, or a one-sided formula such as `~ 1 + time` (`~ 0 +
#'   time` for a slope alone). With `id` and `class_level = "group"` it fits a growth mixture model (*Growth mixture models*; [growth-integration] for families other than Gaussian); with `class_level = "observation"`,
#'   `"intercept"` is a random intercept of the units of `id`, whose rows
#'   are classified one by one ([multilevel-random]).
#' @param random_covariance With `random`, the covariance matrix of the
#'   random effects: one per class (`"varying"`, default), one shared
#'   (`"equal"`, `lcmm::hlme(nwg = FALSE)`), or a shared matrix times a
#'   class-specific scale, the last class's scale one (`"proportional"`,
#'   `nwg = TRUE`).
#' @param random_diagonal With `random`: `FALSE` (default) estimates the
#'   covariances between the random effects; `TRUE` sets them to zero, so
#'   the random effects are uncorrelated (`idiag = TRUE` in lcmm).
#' @param cluster Column grouping the units of `id` into clusters, such as
#'   schools, for the multilevel growth mixture model (with `random`): each
#'   cluster belongs to one of `n_group_classes` group classes, which sets
#'   the trajectory-class probabilities of its persons. The clusters are the
#'   independent units of the likelihood, the standard errors and the BIC.
#'   `NULL` (default) has no cluster level. Not combined with `weights`. See
#'   *Growth mixture models*.
#' @param residual_correlation With `random`, how the residuals of one unit are
#'   correlated over time. `"none"` (default) keeps them independent. `"ar"`
#'   adds a continuous-time autoregressive process with covariance
#'   `sd^2 * exp(-rate * |t - s|)` between times `t` and `s`
#'   (`lcmm::hlme(cor = AR(time))`); `"brownian"` adds Brownian motion with
#'   covariance `sd^2 * min(t, s)` (`cor = BM(time)`). The process is shared by
#'   the classes. One the data cannot separate from the residual variance or the
#'   random effects stays on its bound, warns, and has no standard error. These
#'   fits refine one class placement from the model without the process;
#'   `n_best_replicated` is `NA`, and `"starts"` reports the correlated fit
#'   rather than the initialization's replication count.
#' @param residual_time Numeric time column of the residual process, or,
#'   with `variance = "occasion"` or `"occasion_by_class"`, the column whose
#'   distinct values are the occasions; default the first numeric variable
#'   in `random`, otherwise in the predictors. Brownian motion needs
#'   non-negative times. Given without `residual_correlation` or an occasion
#'   `variance`, it is an error.
#' @param thresholds For the ordinal family (an error with the others):
#'   thresholds per class (`"varying"`, default), or one set shared by the
#'   classes (`"equal"`), which then differ in level by a class intercept,
#'   the first class's zero. The second is Mplus's latent class growth model
#'   of an ordinal outcome (User's Guide example 8.10). See *Families*.
#' @param inflation For the zero-inflated families (an error with the
#'   others): a zero-inflation probability per class (`"varying"`, default)
#'   or one shared (`"equal"`). See *Families*.
#' @param inflation_covariates For the zero-inflated families: `NULL`
#'   (default), or variable names or a one-sided formula (`~ x1 + x2`, or
#'   `~ time` for a trend over occasions) regressing the logit of the
#'   zero-inflation probability on covariates. The slopes are shared by the
#'   classes; the intercept follows `inflation`. See *Families*.
#' @param defaults Whose defaults fill in the arguments the call leaves out,
#'   as in [lpa()] (*Program defaults*): `"latents"` (default) or, for a
#'   growth mixture (`random`), `"mplus"`, Mplus 9.1's growth mixture:
#'   `variance = "occasion"`, `random_covariance = "equal"` (the random
#'   effects' covariances free, the matrix shared by the classes) and
#'   `missing = "omit"` (`variance` only for a family that has one: the
#'   Gaussian, censored normal and negative binomial; a person's missing
#'   occasions are left out, as Mplus's
#'   full-information likelihood does with wide data; Mplus also drops a
#'   person missing a covariate, latents only that row). An argument given in
#'   the call wins; `get_results(fit, "defaults")` lists what the preset set.
#'   Not covered: covariate effects on the growth factors, equal across the
#'   classes in Mplus, are stated with `common`, and Mplus's MLR standard
#'   errors are `vcov_type = "robust"` without the factor n/(n - 1).
#'   `"mplus"` without `random` has no audited default and is refused.
#' @param search The set of starting partitions. `"random"` is the residual
#'   start and `n_starts` random partitions of the units, the search of versions
#'   up to 1.4.19 (with `acceleration = "none"`, their fits exactly).
#'   `"informed"` (default from 1.4.20) adds `ceiling(n_starts / 2)` informed
#'   starts, each a k-means clustering of the units on their own data (under
#'   `class_level = "group"` a person's least-squares level and slopes on the
#'   class-specific predictors, on the link scale; a row's pooled-regression
#'   residual otherwise) and the membership covariates, all standardized, plus
#'   normal noise of standard deviation 0.5. They are screened among themselves
#'   on their own random-number stream, so the other starts are exactly those of
#'   `"random"`, and one is reported only where it beats the best other start by
#'   more than the replication tolerance (1e-6 per observation, within which two
#'   starts count as one maximum). Random partitions ignore the covariates and
#'   start every class on one trajectory, so they can all end at one local
#'   maximum (in a latent class growth model with a class covariate, 300 of 300
#'   ended 2.3 log-likelihood units below the maximum Mplus and Latent GOLD
#'   reach). `get_results(fit, "starts")` gives the kind of each start.
#' @param acceleration How EM is run, as in [multilpa()]. `"squarem"`
#'   (default from 1.5.7) accelerates it with SQUAREM (Varadhan and Roland,
#'   2008) in the unconstrained coordinates, which usually needs a half to a
#'   quarter of the iterations and ends nearer the maximum; a cycle is kept
#'   only where it ends no lower than two plain EM steps. `"none"` is plain
#'   EM, which reproduces the fits of versions up to 1.5.6 except
#'   zero-inflated ones (inner steps changed in 1.5.7; same maxima). A growth
#'   mixture (`random`) seeds its own EM and quasi-Newton finish with plain
#'   EM either way.
#' @param censoring Where a `"censored_normal"` outcome is censored: at
#'   its observed minimum (`"below"`, the default: a floor), its observed
#'   maximum (`"above"`: a ceiling) or both. A value at a censoring point says
#'   only that the outcome lies at or beyond it. Refused with other families.
#' @param link The link of a `"binomial"` or `"ordinal"` outcome, or of the
#'   binary part of a `"two_part"` one: `"logit"` (the default) or `"probit"`
#'   (the response probability is the standard normal distribution function
#'   of the linear predictor), refused with any other family. Probit
#'   coefficients have no ratio scale, so their table has no `exp_estimate`.
#'
#'   With `random` and a `"gaussian"` outcome, `"beta"` or `"splines"`
#'   estimates a monotone transformation of a curvilinear outcome (a score
#'   with a ceiling or a floor, say) together with the growth mixture, which
#'   is then the model of the transformed outcome: the latent process mixed
#'   model of Proust-Lima, Philipps and Liquet (2017), as `lcmm::lcmm()` fits
#'   it. `"beta"` is the beta distribution function (two shape parameters)
#'   of the outcome rescaled to its range, widened at each end by half the
#'   smallest distance between two values; `"splines"` is a combination of
#'   integrated quadratic M-splines on five equidistant knots, and
#'   `"<n>-equi-splines"` or `"<n>-quant-splines"` (lcmm's names) puts `n`
#'   knots equidistantly or at the quantiles of the outcome. The
#'   transformed outcome lies between 0 and 1 (the spline one is 0 at the
#'   smallest outcome and 1 at the largest), so coefficients, variances,
#'   trajectories and predictions are on that scale, and the log likelihood
#'   is the outcome's (it includes the Jacobian, and compares with the fit of
#'   the untransformed outcome).
#'   `get_results(x, "link")` is the estimated transformation; standard
#'   errors of the growth parameters carry its estimation. lcmm's
#'   `"thresholds"` link is `family = "ordinal"` with `link = "probit"`.
#'   A transformation needs `class_level = "group"`, `variance = "varying"`
#'   or `"equal"` (lcmm's model is `"equal"`), and no `cluster`, `weights`,
#'   `known_class`, `constraints`, `residual_correlation` or `dropout`.
#' @param known_class `NULL` (default), or a column of `data` holding an
#'   observed grouping of the units of `id` (Mplus `KNOWNCLASS`), the same at
#'   every occasion of a unit. Needs `id` and `class_level = "group"`; the
#'   result is a `latents_known_mixture`, described in [known-classes-mixture].
#' @param invariance With `known_class`, what is equal across the known
#'   classes: `"measurement"` (default; the class trajectories, class sizes
#'   free), `"full"`, `"variances"` (trajectories free too, variances and
#'   random-effect covariance shared) or `"none"`. See [known-classes-mixture].
#' @param constraints `NULL` (default), or a data frame of fixed and equal
#'   regression coefficients, one row per coefficient: `class` (`NA` for a
#'   `common` term), `term` (a design column, e.g. `"(Intercept)"`), and
#'   `value` or `equal`. See [latents-constraints].
#' @param restrict `NULL` (default), or a named list of order restrictions on
#'   the regression effects of a Gaussian, binomial, Poisson or beta mixture
#'   regression, e.g. `list(x1 = "positive", dose = "increasing")`. A design
#'   column takes `"positive"` or `"negative"` (the sign of its coefficient);
#'   a factor predictor takes `"increasing"` or `"decreasing"` (its effect
#'   across its levels, in their order). A class-specific term is restricted
#'   in every class. A coefficient estimated on its bound has no standard
#'   error, and the other standard errors are conditional on the bounds that
#'   hold; `get_results(fit, "restrictions")` lists the bounds, with `active`
#'   marking those the estimate is on. The number of parameters is unchanged.
#' @param integration_points Quadrature points per random effect of a growth
#'   mixture of a family other than `"gaussian"` ([growth-integration]) or of [multilevel-random].
#'   For the former also `"montecarlo"`, a Monte Carlo rule of 500 draws, or
#'   `c(montecarlo = n)` for `n` draws, with any number of random effects
#'   ([growth-integration], *Monte Carlo integration*).
#' @param random_membership `TRUE` gives the units of `id` a normal random effect on the class logits of their rows (`class_level = "observation"`), or the clusters of `cluster` one on the class logits of their persons (`class_level = "group"`); `group_membership` then holds covariates of that effect. See [multilevel-random]. Default `FALSE`.
#' @param training `NULL` (default), or partially known class membership of
#'   the rows (Mplus `TRAINING`): the name of one column of `data` holding
#'   class numbers, `NA` where the class is unknown; or one weight per row and
#'   class, as the names of `n_classes` columns of `data` or as a matrix. A
#'   weight of 0 excludes the row from that class, so a 0/1 row allows a
#'   subset of the classes; other non-negative weights are prior weights of
#'   the row's classes; a row of ones (or of `NA`) is unrestricted. The
#'   posterior probabilities are multiplied by the weights and renormalised,
#'   the classes keep the numbers given, and `get_results(fit, "training")`
#'   lists each row's `status` and weights. With the coefficient of a
#'   treatment fixed at 0 in one class (`constraints`) and the class known
#'   for the treated, this is the complier average causal effect mixture.
#'   Not combined with `id`-level classes, `random`, `cluster`, `weights`,
#'   `known_class`, several outcomes or the survival families
#'   (`latents_bad_argument`).
#' @param cluster_random `"intercept"` gives the clusters of `cluster` a normal random intercept on the growth intercept of their persons, with one variance for all classes, in a Gaussian growth mixture (`id`, `class_level = "group"`, `random`); the growth classes stay with the persons and the cluster effect is integrated by quadrature (`integration_points`, an odd number, default 31). The fit has class `latents_growth_cluster_random`; `as.data.frame(fit, what = )` returns its `"estimates"`, `"persons"`, `"clusters"` and `"fit"` tables. Default `"none"`.
#'   With it, `random_membership = TRUE` adds an independent normal effect of
#'   the clusters on the class logits of their persons (a loading per class,
#'   the first 0; with two classes its square is the variance of the class
#'   logit between clusters), and `n_group_classes` above 1 gives the clusters
#'   classes that shift the growth intercept (the first, with the lowest
#'   intercept, by 0), with `group_membership` their covariates. Both effects
#'   are then integrated by a product rule of `integration_points` points
#'   each; without `integration_points` the rule starts at 31 points and is
#'   doubled (61, 121) for as long as doubling moves the log likelihood at the
#'   estimates by more than 1e-5. A cluster covariate of the class logits goes
#'   in `membership`. `variance` may be any of its values.
#'   `"slope"` gives the clusters a normal random intercept and a normal
#'   random slope, correlated, on the two growth factors of their persons in
#'   a growth model with one growth class (`n_classes = 1`, `id`,
#'   `class_level = "group"`, `random = ~ 1 + time`, one residual variance);
#'   `n_group_classes` above 1 then gives the clusters classes that shift the
#'   means of both growth factors (the first, with the lowest intercept, by
#'   0), with `group_membership` their covariates. Given its class a cluster
#'   is multivariate normal, so the likelihood is closed form and
#'   `integration_points` does not apply. `vcov_type` may be `"observed"`,
#'   `"robust"` (the sandwich with the clusters as the independent units,
#'   Mplus's MLR) or `"none"`. The cluster classes are searched from
#'   `n_starts` divisions of the clusters by their effects under one class.
#'   The table of estimates has the fixed coefficients, the variances of the
#'   persons' and the clusters' effects, and, with classes of clusters, their
#'   means of the growth factors (`cluster_class_mean`), shifts, logit
#'   coefficients and shares; `as.data.frame(fit, what = "clusters")` gains
#'   `slope_effect` and `slope_sd`.
#' @param breaks The cut points of the piecewise-constant baseline hazard of
#'   `family = "piecewise_exponential"` ([survival-mixtures]): positive
#'   numbers in increasing order. The hazard is constant on `(0, a_1]`,
#'   `(a_1, a_2]`, ... and beyond the last cut point. `NULL` (default) is one
#'   interval, a constant baseline hazard. Refused with any other family
#'   (`latents_bad_argument`).
#' @param strata,fpc,subpopulation A complex sampling design, as in [multilpa()]: `strata` names the column of each unit's stratum, `fpc` the column of each stratum's finite population correction (sampling fractions when all are at most 1, else population sizes, as `survey::svydesign()` reads them) and `subpopulation` the column marking the rows of the analysed subpopulation (`TRUE` or 1); the model is then estimated from those rows while every sampled unit stays in the design (Mplus `TYPE = COMPLEX` with `STRATIFICATION`, `FINITE` and `SUBPOPULATION`). The sampled units are the rows, or the `id` groups when `id` is given. The estimates are those of the fit without the design; the standard errors are design-based (the sandwich, unit scores centred within strata), the only `vcov_type` being `"robust"`. Fitted for a regression mixture and for a growth mixture with normal random effects (`random`, `family = "gaussian"`), with one group class; `known_class`, `constraints`, `restrict`, `training`, `cluster`, `dropout`, several outcomes, the survival and two-part families and the bootstrap are refused (`latents_bad_argument`).
#' @param slope_on_intercept `TRUE` regresses the persons' slope factor on their intercept factor within clusters, in place of the covariance of the two, with a coefficient of each cluster class: needs `cluster_random = "slope"` (`latents_bad_argument` otherwise). The intercept factor of a person is their random intercept plus the fixed terms that are constant within the person and vary within their cluster (person covariates); a cluster covariate and the cluster's effects are not part of it. In cluster class `g` the slope of a person is `s_g` times that intercept factor, plus the slope's own fixed terms, the cluster's part and a residual. The table of estimates then has one `slope_on_intercept` row per cluster class, the `random_variance` of the slope is its residual variance given the intercept factor, and the coefficient of a slope-by-person-covariate term is the direct effect, given the intercept factor. With one cluster class the model is a reparameterization of the one with a covariance. This is Mplus's `s | sw ON iw` with a mean of `s` of each between-level class and its variance at 0 (User's Guide example 10.8). Default `FALSE`.
#' @param replicate_weights,replicate_scale Replicate weights of a complex sample, as in [multilpa()], which documents `replicate_scale` for each replication method: `replicate_weights` names the columns holding one set of sampling weights per replicate, beside the full-sample `weights`, which is then required. The model is fitted again under each set from the fit's estimates as its one start (with the fit's own starts where that start does not converge), each refit's classes are matched to the fit's by their posterior memberships, and the covariance of the estimates is `sum_r scale_r (theta_r - theta) t(theta_r - theta)`, taken on the scale [coef()] reports: [vcov()], [confint()], [summary()] and the tables of [get_results()] then report it (`vcov_type` `"replicate"`), and no other covariance is formed. The replicate weights carry the design, so `strata` and `fpc` are not given with them; `subpopulation` is. The models and the refusals are those of `strata`. A replicate whose fit does not converge or cannot be matched raises `latents_replicate_failed`; replicates whose posterior class probabilities overlap the fit's by less than 0.85 on average (a label switch or another maximum) are counted in a `latents_replicate_far` warning and stay in the covariance. Mplus does not take replicate weights with a mixture model.
#' @param positive,binary_random The two parts of a `family = "two_part"`
#'   outcome (an error with the others); see [growth-two-part].
#' @param residual_covariance,random_cross_covariance With several outcomes, how the Gaussian ones covary: [multivariate-outcomes].
#'
#' @return A fitted model of class `latents_mixture_regression`, or of class
#'   `latents_growth_mixture` when `random` is given (`latents_growth_integrated`
#'   for other families, [growth-integration]; `latents_multilevel_random` for random effects of units whose rows are classified, [multilevel-random]). Printing it shows the
#'   fit, the classes and the coefficients. [get_results()] returns its
#'   tables by name. `"coefficients"` (also `as.data.frame(fit)`) has one row
#'   per class and term (and category, for a nominal outcome) with the
#'   estimate, standard error, confidence limits and p-value. `"classes"` has
#'   each class's share, assigned rows, average posterior probability and
#'   residual standard deviation; `"membership"` the membership coefficients;
#'   `"fit"` the log likelihood, number of parameters, AIC, BIC, SABIC, ICL
#'   and entropy; `"assignments"` each row's (or unit's) most likely class and
#'   posteriors; `"starts"` the log likelihood and convergence of every
#'   start. A regression mixture also has `"fitted"`, `"classification"`,
#'   `"groups"` and `"group_classes"`; a growth mixture has `"random"` (the
#'   random-effect variances), `"random_effects"`, `"trajectories"` and
#'   `"individual"`, and with occasion-specific residual variances
#'   `"residual_variances"` (one row per occasion, and class). [predict()],
#'   `plot()` (and [plot_trajectories()], [plot_coefficients()]), `summary()`, `coef()`, `vcov()`, `confint()`,
#'   `logLik()` and `nobs()` apply. The within-class coefficients are
#'   conditional associations under the specified model, not causal effects;
#'   check the starts table and the classification diagnostics before
#'   reading substance into the classes.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` for an argument value or combination that
#' is not accepted (for example `class_level = "group"` without `id`,
#' `variance` with a family that has none, `thresholds = "equal"` without
#' `family = "ordinal"`, `link = "probit"` with a family other than
#' `"binomial"` or `"ordinal"`, `offset()` with `family = "nominal"`, `random` without
#' `class_level = "group"`, an occasion `variance` without `random` or
#' with `residual_correlation`, or a `defaults` preset without an audited
#' default for the model); `latents_bad_data` for a variable that
#' `data` does not have, an outcome the family cannot take, or occasions
#' observed on too few persons;
#' `latents_missing_data` for missing values under `missing = "error"`;
#' `latents_not_identified` for the models listed under *Families*;
#' `latents_no_valid_start` when a class emptied or a variance collapsed in
#' every start; `latents_unsupported_weights` for a weighted fit asked for
#' a `vcov_type` other than `"robust"` or `"none"`, or combined with
#' `cluster`.
#'
#' Warnings: `latents_unconverged` when the reported start did not
#' converge; `latents_degenerate_start` when some starts were set aside;
#' `latents_rows_dropped` for rows left out under `missing = "omit"`;
#' `latents_random_boundary` for a random-effect variance at its floor.
#'
#' @section Nesting:
#' \describe{
#'   \item{`id = NULL`}{Each row is an independent unit.}
#'   \item{`class_level = "group"`}{All rows of a unit share a class, the
#'     regression mixture for repeated measures (`flexmix(y ~ x | id)`); a
#'     unit's likelihood is the product of its rows' densities.}
#'   \item{`class_level = "observation"` with `id` and
#'     `n_group_classes >= 2`}{Each row has its own class, and a group class
#'     of its unit sets the class probabilities. With
#'     `n_group_classes = 1`, `id` clusters the robust standard errors and
#'     is the unit of `weights`.}
#' }
#'
#' @section Growth mixture models:
#' With repeated measurements (`id`, `class_level = "group"`) and time in
#' `formula`, the classes are trajectories: without random effects a latent
#' class growth model, with `random` a growth mixture model. For unit `i`
#' in class `k`,
#'
#' \deqn{y_i = X_i \beta_k + Z_i b_i + e_i, \quad b_i \sim N(0, G_k), \quad
#'   e_i \sim N(0, \sigma_k^2 I),}{y_i = X_i beta_k + Z_i b_i + e_i,
#'   b_i ~ N(0, G_k), e_i ~ N(0, sigma_k^2 I),}
#'
#' with `Z` the design of `random`. Random effects need `id`,
#' `class_level = "group"` and, for a random intercept, repeated rows in at
#' least some units; with another family they enter its linear predictor and
#' are integrated numerically ([growth-integration], which also says when
#' one row per person identifies a random intercept there). With one row per
#' person a Gaussian random intercept is refused (`latents_not_identified`):
#' its variance adds to the residual variance. With `residual_correlation`,
#' `e_i` also carries the autoregressive or Brownian process over
#' `residual_time`.
#'
#' With `variance = "occasion"`, `e_i ~ N(0, diag(sigma^2_t))`: each
#' occasion `t` has its own residual variance, shared by the classes, as
#' in Mplus's growth mixture (outcomes `y1`, ..., `yT` in wide form are the
#' occasions); `"occasion_by_class"` gives each class its own as well. The
#' occasions are the distinct values of `residual_time` (by default the
#' time variable of `random`), and a person missing an occasion contributes
#' only the occasions they have. Each occasion must be observed on at least
#' a tenth of the persons, and on two (Mplus's default minimum coverage):
#' a time measured almost continuously is refused (`latents_bad_data`).
#' Occasion variances are not combined with `residual_correlation`
#' (`latents_bad_argument`); see `get_results(fit, "residual_variances")`.
#'
#' With `cluster`, persons are nested in clusters and each cluster belongs
#' to a group class `h` that sets the trajectory-class logits of its
#' persons (a class-specific intercept with shared covariate slopes):
#'
#' \deqn{L = \prod_j \sum_h \omega_h \prod_{i \in j} \sum_k \pi_{k|h}
#'   f_k(y_i)}{L = prod_j sum_h omega_h prod_(i in j) sum_k pi_(k|h) f_k(y_i)}
#'
#' `group_membership` names cluster-level covariates of the group class; the
#' group classes are in `get_results(fit, "group_classes")` and `"clusters"`.
#' With `n_group_classes = 1` the fit is comparable by BIC with fits that add
#' group classes.
#'
#' @section Families:
#' The outcome distributions of `family`, with their links, parameters and
#' arguments, are described in [mixture-regression-families].
#' @seealso [enumerate_regressions()] to compare numbers of classes;
#'   [plot_trajectories()], [plot_coefficients()] and, for fits that classify
#'   persons, [plot_classification()]; [known-classes-mixture] for
#'   `known_class`.
#' @references
#' Allman, E. S., Matias, C., & Rhodes, J. A. (2009). Identifiability of parameters in latent structure models with many observed variables. The Annals of Statistics, 37(6A), 3099-3132.
#'
#' Bliss, C. I. (1934). The method of probits. Science, 79(2037), 38-39.
#'
#' Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates and proportions. Journal of Applied Statistics, 31(7), 799-815.
#'
#' Greene, W. H. (1994). Accounting for excess zeros and sample selection in Poisson and negative binomial regression models. NYU Working Paper EC-94-10.
#'
#' Kruskal, J. B. (1977). Three-way arrays: Rank and uniqueness of trilinear decompositions, with application to arithmetic complexity and statistics. Linear Algebra and its Applications, 18(2), 95-138.
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to defects in manufacturing. Technometrics, 34(1), 1-14.
#'
#' McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. In P. Zarembka (Ed.), Frontiers in Econometrics (pp. 105-142). Academic Press.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended mixed models using latent classes and latent processes: The R package lcmm. Journal of Statistical Software, 78(2), 1-56. \doi{10.18637/jss.v078.i02}
#'
#' Ramsay, J. O. (1988). Monotone regression splines in action. Statistical Science, 3(4), 425-441.
#'
#' Tobin, J. (1958). Estimation of relationships for limited dependent variables. Econometrica, 26(1), 24-36.
#'
#' Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods for accelerating the convergence of any EM algorithm. Scandinavian Journal of Statistics, 35(2), 335-353.
#'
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
#' The outcome distributions `mixture_regression()` fits with `family`, their
#' links and parameters, and the arguments each one takes.
#'
#' @section Families:
#' `"gaussian"`: identity link, a residual standard deviation per class or
#' one shared. `"binomial"`: logit link, or with `link = "probit"` the probit
#' \eqn{P(Y = 1 \mid x, k) = \Phi(x'\beta_k)}{P(Y = 1 | x, k) = pnorm(x' beta_k)}
#' (Bliss, 1934); the outcome is 0/1, logical, a
#' two-level factor (second level the success) or `cbind(successes,
#' failures)`. `"poisson"`: log link, `offset()` honoured.
#' `"negative_binomial"`: log link, NB2 (variance `mu + alpha * mu^2`) with a
#' dispersion per class or one shared; a dispersion estimated at zero is the
#' Poisson limit, reported with a warning and no standard error.
#' `"zero_inflated_poisson"`: in each class a count is a structural zero with
#' probability `inflation`, and otherwise Poisson with a log link (Lambert,
#' 1992), so the class mean is `(1 - inflation) * exp(eta)`. Each class has
#' its own `inflation`, or all share one (`inflation = "equal"`). One
#' estimated at 0 is a class with no excess zeros, reported with a warning
#' and no standard error. A probability per class needs several outcomes per
#' class assignment (`id` with `class_level = "group"`) or a `membership`
#' covariate; otherwise the fit is refused with `latents_not_identified`.
#' `inflation_covariates` regresses the logit of the probability on
#' covariates, with slopes shared by the classes: `logit(inflation) = a_k +
#' w * g` for one covariate `w` with slope `g`, and `a_k` the class's (or
#' the shared) intercept. This is the default of Mplus (`u#1 ON x` in
#' `\%OVERALL\%`, the inflation intercept
#' equal across classes as `inflation = "equal"`; User's Guide examples 7.2
#' and 8.11). `get_results(fit, "inflation")` gives the logits; the classes
#' table gives each class's probability averaged over its rows.
#' `"zero_inflated_negative_binomial"`: the same structural zero over NB2
#' counts (Greene, 1994), with the dispersion of `"negative_binomial"`.
#'
#' `"beta"`: a proportion strictly between 0 and 1 with mean `mu =
#' plogis(eta)` (logit link) and a precision `phi` per class or one shared
#' (`variance = "equal"`): `y ~ Beta(mu * phi, (1 - mu) * phi)`, variance `mu
#' * (1 - mu) / (1 + phi)` (Ferrari and Cribari-Neto, 2004), the model of
#' `betareg::betareg()` and, with classes, `betareg::betamix()`. With `id` and
#' `class_level = "group"` it is a group-based trajectory model of
#' proportions. The classes table gives each class's `precision`. A class
#' that fits its rows exactly has no maximum (its precision rises without
#' bound); the precision is held at a ceiling, `1 + phi` at most 1e6 times
#' `m * (1 - m) / v` for the outcome's mean `m` and variance `v`, and a start
#' that ends there is set aside with a `latents_degenerate_start` warning, as
#' a Gaussian class at `min_variance` is. Values of 0 or 1 are refused
#' (`latents_bad_data`). With `random` the persons have normal random effects
#' on the logit of the mean ([growth-integration]); `known_class`, `restrict`
#' and a list of several outcomes take a beta outcome as they take the others.
#'
#' `"censored_normal"`: a latent normal outcome with an identity link and a
#' residual standard deviation per class or one shared (`variance`),
#' observed at the censoring point when it lies beyond it (Tobin, 1958): a
#' value at the point contributes the probability of lying beyond it, any
#' other value the normal density. The points are the observed minimum and
#' maximum, as Mplus takes them (`CENSORED ARE y (b)` and `(a)`), on the
#' sides `censoring` names. The coefficients and the residual standard
#' deviation are those of the latent outcome; the class mean (fitted values)
#' is the mean of the censored outcome. With a time predictor, `id` and
#' `class_level = "group"` it is the censored-normal trajectory model of
#' PROC TRAJ (`CNORM`).
#'
#' `"ordinal"`: a cumulative-logit (proportional-odds) regression within each
#' class, \eqn{P(Y \le c \mid x, k) = \mathrm{plogis}(t_{kc}
#' - x'\beta_k)}{P(Y <= c | x, k) = plogis(t_kc - x' beta_k)}, with ordered thresholds per class in place of the intercept
#' and the sign convention of `MASS::polr()`: a positive slope raises the
#' probability of a higher category. The outcome is an ordered factor, a
#' factor (levels in order) or whole numbers; the categories are those
#' observed, at least two. The formula keeps its intercept, which the
#' thresholds replace. Thresholds appear in the
#' coefficient table as `"threshold:<lower>|<upper>"`, and `exp_estimate` of a
#' slope is a cumulative odds ratio. The class mean of an ordinal outcome
#' (fitted values, trajectories) is the expected category score with
#' categories scored 1 to C; `predict(type = "probabilities")` gives the
#' category probabilities. With `link = "probit"` it is the ordered probit,
#' \eqn{P(Y \le c \mid x, k) = \Phi(t_{kc} - x'\beta_k)}{P(Y <= c | x, k) =
#' pnorm(t_kc - x' beta_k)}, the parameterization of `MASS::polr(method =
#' "probit")`, of Mplus's `LINK = PROBIT` (whose thresholds are these) and of
#' Latent GOLD's `probit` dependent variables.
#'
#' `"nominal"`: a multinomial (baseline-category) logit regression within
#' each class (McFadden, 1974), \eqn{\log P(Y = c \mid x, k) / P(Y = 1 \mid
#' x, k) = x'\beta_{kc}}{log P(Y = c | x, k) / P(Y = 1 | x, k) = x' beta_kc}
#' for every category \eqn{c}{c} but the first, which is the reference, as in
#' `nnet::multinom()`. The outcome is a factor (levels in order), text
#' (sorted) or whole numbers; the categories are those observed, at least
#' two, and none may contain `:`, which separates category and term in a
#' coefficient's name. A class has a coefficient for every term and category but the
#' first, and a `common` term one per category, shared by the classes; the
#' coefficient table has a `category` column naming the category each row
#' compares with the reference, and `exp_estimate` of a slope is that odds
#' ratio. `offset()` is refused: it would have no single linear predictor
#' to enter. A nominal outcome has no class mean: `predict()` gives each
#' row's category probabilities (`type = "response"`, under its class
#' mixture; `"class_response"` and `"probabilities"`, under every class),
#' `get_results(fit, "fitted")` the observed and most probable categories
#' with the posterior-weighted probability of the observed one, and `plot()`
#' the classes' category probabilities along a numeric predictor
#' (trajectory views are refused with `latents_bad_argument`).
#'
#' With `thresholds = "equal"` the classes share the thresholds and differ in
#' level, \eqn{P(Y \le c \mid x, k) = \mathrm{plogis}(t_c - a_k -
#' x'\beta_k)}{P(Y <= c | x, k) = plogis(t_c - a_k - x' beta_k)} with
#' \eqn{a_1 = 0}{a_1 = 0}: \eqn{C - 1 + K - 1}{C - 1 + K - 1} threshold and
#' level parameters instead of \eqn{(C - 1) K}{(C - 1) K}. The shared
#' thresholds appear once, under class `"common"`, and each class but the
#' first has an `"(Intercept)"`, its level against the first class's; a
#' positive intercept raises the probability of a higher category. With a
#' time predictor and `class_level = "group"` this is Mplus's latent class
#' growth model of an ordinal outcome, whose thresholds are held equal across
#' classes and whose last class has the zero level.
#'
#' Identification. Call the thing that carries a class the unit: a row, or
#' an `id` group under `class_level = "group"`. An ordinal mixture whose
#' units have one outcome each and no predictors is not identified (a
#' mixture of categorical distributions is itself one) and is refused, as is
#' such a nominal mixture. A
#' binary mixture with one trial per unit (rows of zero trials aside), and an ordinal or nominal one with one
#' outcome per unit and two categories, are refused too: whether such a
#' model is identified depends on the covariate design, which the package
#' does not assess. Give each unit several
#' outcomes (`class_level = "group"`) or, for binomial, counts with more than
#' one trial per row. A single-level ordinal or nominal mixture is also refused when it
#' has more free parameters than the distinct covariate patterns of its rows
#' of positive weight can identify. Groups of one row each count as rows.
#' Repeated binary, ordinal or nominal outcomes without predictors must also have
#' enough distinct response-count patterns to identify the class parameters,
#' and repeated ordinal or nominal ones at least three outcomes from some
#' unit: with two, the class probabilities are not identified (Kruskal,
#' 1977; Allman, Matias and Rhodes, 2009).
#' A growth model is refused when its random-effects and residual covariance
#' components cannot be separated by the observed designs. With class-specific
#' residual variances, two common waves do not identify an unrestricted random
#' intercept and slope covariance. A diagonal covariance can be identified
#' there, as can proportional class covariances with a shared residual variance.
#'
#' Unused factor levels in membership and random-effects formulas are dropped
#' before fitting. In output tables, an identifier whose name conflicts with
#' a result column is prefixed with `id_` or `cluster_` (for example, an
#' `id = "class"` column is returned as `id_class`, beside the latent `class`).
#' A numeric suffix is added if that name is also occupied.
#'
#' Every refusal and warning is a classed condition; [latents-conditions]
#' lists them.
#' @return Nothing; this page documents [mixture_regression()].
#' @seealso [mixture_regression()]
#' @name mixture-regression-families
NULL
