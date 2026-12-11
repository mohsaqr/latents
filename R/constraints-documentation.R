#' Fixed and equal parameters: the `constraints` table
#'
#' The fitting functions that take `constraints` take one table: one row per
#' restricted parameter, which either fixes it at a `value` or puts it in an
#' equality set named by `equal` (every member of a set is estimated as one
#' value). A `parameter` column says which kind of parameter a row restricts,
#' as Mplus does with `@` and equality labels and Latent GOLD with `=`
#' restrictions. Functions of parameters (Mplus's general
#' `MODEL CONSTRAINT`, ratios, inequalities) are not offered.
#'
#' | Function | `parameter` | The row names | A `value` is |
#' |---|---|---|---|
#' | [lca()], [lpa()] | `"probability"` (default) | `class`, `indicator`, `category` | a response probability |
#' | [lpa()] | `"mean"`, `"variance"` | `class`, `indicator` | a mean or residual variance |
#' | [lca()], [lpa()] | `"proportion"` | `class` | a class proportion |
#' | [mixture_regression()] | `"coefficient"` (default) | `class` (`NA` for a `common` term), `term` | a regression coefficient |
#' | [lta()] | `"initial"`, `"transition"` | `from` (`NA` for `"initial"`), `to` | an initial or transition probability |
#'
#' The response probabilities, means, variances and proportions are
#' documented with [lca()] and [lpa()]. This page describes the coefficients
#' of [mixture_regression()] and the initial and transition probabilities of
#' [lta()].
#'
#' @section Coefficients of a mixture regression:
#' A row names a class and a `term`, a column of the regression design as the
#' `"coefficients"` table spells it (`"(Intercept)"`, a predictor, a factor
#' level such as `"groupb"`); a term every class shares (`common`) has
#' `class = NA`. Fixed values are on the scale of the linear predictor (the
#' logit, the log rate). A class whose coefficients are all fixed is a class
#' of known shape: Mplus User's Guide example 7.25 fixes one class's
#' intercept of a count at -15 and its slopes at 0, a class that yields only
#' zeros, which with the membership regressed on the covariates is a
#' zero-inflated Poisson regression written as a two-class model:
#'
#' ```
#' rules <- data.frame(class = 1, term = c("(Intercept)", "x1", "x3"),
#'                     value = c(-15, 0, 0))
#' mixture_regression(u1 ~ x1 + x3, data, n_classes = 2, family = "poisson",
#'                    membership = ~ x1 + x3, constraints = rules)
#' ```
#'
#' The membership coefficients are those of Mplus with the opposite sign:
#' latents' first class is the reference, Mplus's last.
#'
#' * Estimation: the restrictions are linear in the coefficients, so the
#'   constrained set is affine, theta = theta0 + N psi, with one coordinate
#'   psi per free coefficient and per equality set. The regression M-step is
#'   Newton's method in psi, every start begins on the constraints, and the
#'   classes keep the numbers the rows give them. The parameter count is the
#'   dimension of psi. Standard errors (observed, robust or OPG) come from the
#'   information in psi: a fixed coefficient has none (`NA` in
#'   `"coefficients"` and in `confint()`), members of a set share one.
#'   `get_results(fit, "constraints")` lists the constrained coefficients
#'   with their estimates.
#' * An equality set over every class is the same model as a `common` term.
#' * Coefficients are constrained with the Gaussian, binomial, Poisson,
#'   negative binomial, zero-inflated and censored-normal families, every
#'   nesting and sampling weights; not with an ordinal or nominal outcome,
#'   `known_class` or `random` (`latents_bad_argument`). A table that is
#'   malformed, names an unknown term or class, names a coefficient twice,
#'   fixes a value that is not finite, has a set of one or contradicts itself
#'   is refused with `latents_bad_constraints`.
#'
#' Compared in `equivalence/constraints-coefficients` with the Mplus Demo
#' 9.1.1 (ML and MLR) and Latent GOLD 6.1 on example 7.25 (log likelihood
#' -724.663, 6 parameters), a Gaussian and a Poisson mixture: log
#' likelihood, parameter count, estimates and standard errors agree. The
#' zero class also agrees with `pscl::zeroinfl()`, and equalities with
#' flexmix's nested coefficients.
#'
#' @section Initial and transition probabilities of a latent transition model:
#' A row names a probability of the homogeneous transition model: `parameter
#' = "initial"` and `to`, the share of the units that start in profile `to`;
#' `parameter = "transition"`, `from` and `to`, the probability of moving
#' from profile `from` to profile `to` between successive occasions. A move
#' that does not happen is fixed at a small value; stability the same in every profile is an equality set over the
#' probabilities of staying; an equality may join an initial and a
#' transition probability. These are the restrictions Mplus writes with
#' `PARAMETERIZATION = PROBABILITY` as `[c1#2@0.3]`, `c2#2 ON c1#1@0.05` and
#' equality labels:
#'
#' ```
#' rules <- data.frame(parameter = c("initial", "transition", "transition", "transition"),
#'                     from = c(NA, 1, 1, 2), to = c(2, 2, 1, 2),
#'                     value = c(0.3, 0.05, NA, NA), equal = c(NA, NA, "stay", "stay"))
#' lta(data, c("y1", "y2"), id = "id", n_profiles = 3, time = "time",
#'     constraints = rules)
#' ```
#'
#' * Estimation: an initial distribution or a transition row a row of the
#'   table touches is a simplex whose constrained M-step maximizes the
#'   expected initial or move counts, as the response probabilities of
#'   [lca()] are maximized; SQUAREM extrapolates the probabilities linearly,
#'   which keeps them on the constraints. Every start begins on them, and
#'   the profiles keep the numbers the rows give them. The parameter count
#'   drops by the restrictions; Wald standard errors are taken in the free
#'   probabilities of the constrained rows, and a probability fixed or
#'   determined by them leaves [parameter_inference()]'s table, named in its
#'   `fixed_by_constraints` attribute. `get_results(fit, "constraints")` lists
#'   the constrained probabilities with their estimates.
#' * Homogeneous transitions with one group class only: `n_group_classes`
#'   above 1, `known_class`, `random_intercept`, occasion-specific or
#'   covariate transitions, `order = 2`, `mover_stayer`, `measurement =
#'   "occasion"`, `weights`, and ordinal, count or censored indicators are
#'   refused (`latents_bad_argument`), as are the malformed tables above
#'   (`latents_bad_constraints`).
#'
#' Compared in `equivalence/constraints-transitions` with the Mplus Demo
#' 9.1.1 (`PARAMETERIZATION = PROBABILITY`, ML and MLR), Latent GOLD 6.1
#' (restrictions on the Markov logits, two profiles) and depmixS4.
#'
#' @return Nothing; this page documents an argument rather than a function.
#' @seealso [lca()], [lpa()], [mixture_regression()], [lta()], [latents-conditions].
#' @name latents-constraints
NULL
