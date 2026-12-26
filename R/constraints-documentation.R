#' Fixed and equal parameters: the 'constraints' table
#'
#' @description
#' The `constraints` argument lets you fix selected model parameters at chosen
#' numbers or force several parameters to share one estimated value. You supply
#' one table with one row per restricted parameter, using a `parameter` column
#' to name the parameter type, similar to `@` and equality labels in Mplus or
#' `=` restrictions in Latent GOLD. For example, an education researcher
#' studying student engagement might fix a zero-only class in a count
#' regression to model structural zeros alongside covariate-driven class
#' membership. General functions of parameters, such as Mplus
#' `MODEL CONSTRAINT`, ratios, or inequalities, are not supported.
#'
#' @section When to use it:
#' Use `constraints` when your research question compares a restricted latent
#' model against a freer baseline, such as testing whether transition stability
#' is equal across profiles. In [mixture_regression()], you can fix all
#' coefficients of a class to create a class of known shape, or place an
#' equality set across every class to match a `common` term. In [lta()], you
#' can fix rare or impossible moves at a small value, set equal staying
#' probabilities with an equality label, or link an initial and a transition
#' probability in one equality set.
#'
#' @section How to ask for it:
#' Pass a data frame to `constraints` when calling [lca()], [lpa()],
#' [mixture_regression()], or [lta()], as in this example for
#' [mixture_regression()]:
#'
#' ```
#' rules <- data.frame(class = 1, term = c("(Intercept)", "x1", "x3"),
#'                     value = c(-15, 0, 0))
#' mixture_regression(u1 ~ x1 + x3, data, n_classes = 2, family = "poisson",
#'                    membership = ~ x1 + x3, constraints = rules)
#' ```
#'
#' For [lta()], the rows name initial and transition probabilities:
#'
#' ```
#' rules <- data.frame(parameter = c("initial", "transition", "transition", "transition"),
#'                     from = c(NA, 1, 1, 2), to = c(2, 2, 1, 2),
#'                     value = c(0.3, 0.05, NA, NA), equal = c(NA, NA, "stay", "stay"))
#' lta(data, c("y1", "y2"), id = "id", n_profiles = 3, time = "time",
#'     constraints = rules)
#' ```
#'
#' * `parameter`: Names the parameter type on each row (`"probability"` as the
#'   default in [lca()] and [lpa()], `"mean"` or `"variance"` in [lpa()],
#'   `"proportion"` in [lca()] and [lpa()], `"coefficient"` as the default in
#'   [mixture_regression()], or `"initial"` and `"transition"` in [lta()]).
#' * `value`: Sets the fixed number on the relevant scale, such as a logit or
#'   log rate.
#' * `equal`: Names an equality set so all members share one estimated value.
#' * `class`: Identifies the latent class or profile, using `NA` for a `common`
#'   term in [mixture_regression()].
#' * `term`: Matches a column name of the regression design, such as
#'   `"(Intercept)"`, a predictor, or a factor level like `"groupb"`.
#' * `indicator` and `category`: Identify the response probability, mean, or
#'   residual variance in [lca()] and [lpa()].
#' * `from` and `to`: Identify the starting and destination profiles in
#'   [lta()], using `NA` for `from` when `parameter` is `"initial"`.
#'
#' @section Reading the result:
#' Call `get_results(fit, "constraints")` to inspect the constrained parameters
#' and their estimates. One row represents one restricted regression
#' coefficient or one restricted initial or transition probability. In
#' [mixture_regression()], fixed coefficients have no standard error (`NA` in
#' `"coefficients"` and `confint()`), while members of an equality set share
#' one standard error. In [lta()], probabilities fixed or determined by
#' constraints are omitted from [parameter_inference()] and appear in its
#' `fixed_by_constraints` attribute.
#'
#' @section Requirements:
#' The `constraints` argument must be a single table with one row per
#' restricted parameter. Identifying columns must match the chosen `parameter`
#' value, and `value` must sit on the scale of the linear predictor or
#' probability. Every fixed value must be finite, and no equality set may have
#' size one. The table cannot be malformed, name the same coefficient twice,
#' refer to unknown terms or classes, or contain contradictory rules.
#'
#' @section Technical details:
#' ## The model
#'
#' Each row in `constraints` either fixes a parameter at `value` or groups
#' parameters under an equality label in `equal`. Response probabilities,
#' means, variances, and proportions are documented with [lca()] and [lpa()].
#'
#' In [mixture_regression()], each row names a `class` and a `term`, and fixed
#' values sit on the scale of the linear predictor. Mplus User's Guide
#' example 7.25 fixes one class's count intercept at `-15` and its slopes at
#' `0` to represent a zero-only class. Paired with membership regressed on
#' covariates, this expresses a zero-inflated Poisson regression as a two-class
#' model. Membership coefficients have the opposite sign from Mplus because
#' `latents` uses the first class as the reference whereas Mplus uses the last.
#' Coefficient constraints work with Gaussian, binomial, Poisson, negative
#' binomial, zero-inflated, censored-normal, and beta families, all nestings,
#' and sampling weights. They cannot be used with an ordinal or nominal
#' outcome, `known_class`, or `random`.
#'
#' In [lta()], rows with `parameter = "initial"` use `to` for the share of
#' units starting in profile `to`. Rows with `parameter = "transition"` use
#' `from` and `to` for the probability of moving from profile `from` to profile
#' `to` between consecutive occasions.
#'
#' Probability constraints apply only to homogeneous transitions with one group
#' class. When `n_group_classes` is greater than `1`, `constraints` is instead
#' a table of the logits held equal across the group classes, as documented in
#' [lta-options]. A probability table cannot be used with `known_class`,
#' `random_intercept`, occasion-specific or covariate transitions, `order = 2`,
#' `mover_stayer`, `measurement = "occasion"`, weights, or ordinal, count, or
#' censored indicators. Transition constraints match Mplus restrictions under
#' `PARAMETERIZATION = PROBABILITY`, such as `[c1#2@0.3]`, `c2#2 ON c1#1@0.05`,
#' and equality labels.
#'
#' ## Estimation
#'
#' For regression coefficients, linear restrictions define an affine subspace
#' `theta = theta0 + N * psi`, where one coordinate in `psi` represents each
#' free coefficient and each equality set. For transition models, each initial
#' distribution or transition row touched by `constraints` is a simplex. Its
#' M-step maximizes expected initial or move counts in the same way [lca()]
#' maximizes response probabilities.
#'
#' ## Starting values
#'
#' Every start begins on the constraints. In [mixture_regression()], classes
#' keep the numbers given in the rows from the start. In [lta()], the profiles
#' keep the numbers given in the rows from the start.
#'
#' ## Convergence
#'
#' In [mixture_regression()], the M-step updates `psi` with Newton's method,
#' and the parameter count equals the dimension of `psi`. In [lta()],
#' `SQUAREM`, a fixed-point acceleration method for expectation-maximization
#' updates, extrapolates probabilities linearly so they stay on the
#' constraints. Restrictions reduce the parameter count in [lta()] accordingly.
#'
#' ## Standard errors
#'
#' In [mixture_regression()], observed, robust, or OPG standard errors come
#' from the information in `psi`, so fixed coefficients have no standard error
#' and equality-set members share one. Comparisons agree in log likelihood,
#' parameter count, estimates, and standard errors with Mplus Demo 9.1.1 (ML
#' and MLR) and Latent GOLD 6.1 on Mplus User's Guide example 7.25 (log
#' likelihood `-724.663`, `6` parameters), as well as a Gaussian and a Poisson
#' mixture. The zero class also agrees with `pscl::zeroinfl()`, and equality
#' sets agree with `flexmix` nested coefficients.
#'
#' In [lta()], Wald standard errors are computed for the free probabilities of
#' constrained rows, while fixed or constraint-determined probabilities are
#' omitted from [parameter_inference()] and listed in `fixed_by_constraints`.
#' The restrictions were compared with Mplus Demo 9.1.1
#' (`PARAMETERIZATION = PROBABILITY`, ML and MLR), Latent GOLD 6.1 (Markov
#' logit restrictions, two profiles), and `depmixS4`.
#'
#' @return
#' Nothing; this page documents an argument rather than a function.
#' @seealso
#' [lca()], [lpa()], [mixture_regression()], [lta()], [latents-conditions].
#' @name latents-constraints
NULL
