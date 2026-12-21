# Tables and methods of a cluster random-effect mixture
# (`latents_multilevel_random`, R/multilevel-random.R).

#' Mixtures with normal random effects of the clusters
#'
#' A two-level mixture in which the clusters differ by a normally distributed
#' random effect rather than, or besides, by latent group classes: the
#' parametric multilevel latent class model (Vermunt, 2003; Mplus User's Guide
#' example 10.6; Latent GOLD's group-level continuous factor) and the
#' two-level regression mixture with a random intercept (Muthen & Asparouhov,
#' 2009; User's Guide example 10.1). The units (rows) of a cluster are
#' classified one by one; the random effects belong to the cluster.
#'
#' * [multilpa()] and [multilca()] with `random_membership = TRUE`: the
#'   logits of the profiles have a random effect of the groups of `id`.
#' * [mixture_regression()] with `id`, `class_level = "observation"` and
#'   `random = "intercept"` (a random intercept of the outcome among the
#'   units of `id`), `random_membership = TRUE` (a random effect on the class
#'   logits), or both. `family = "gaussian"`.
#' * [mixture_regression()] with `id` (the persons), `class_level = "group"`,
#'   `cluster` (the clusters of the persons) and `random_membership = TRUE`:
#'   a two-level latent class growth model, see the section below.
#'
#' @details
#' Unit \eqn{i} of cluster \eqn{j} is in class \eqn{k} with probability
#' \deqn{P(c_{ij} = k \mid u_j) = \frac{\exp(\eta_{ijk})}{\sum_l \exp(\eta_{ijl})},
#'   \quad \eta_{ijk} = \gamma_k + z_{ij}'a_k + \lambda_k (u_j + w_j'b),
#'   \quad u_j \sim N(0, 1),}{P(c_ij = k | u_j) = exp(eta_ijk) / sum_l exp(eta_ijl),
#'   eta_ijk = gamma_k + z_ij' a_k + lambda_k (u_j + w_j' b), u_j ~ N(0, 1),}
#' with the reference class's \eqn{\eta} zero (the last profile in
#' [multilpa()], the first class in [mixture_regression()]), \eqn{z} the
#' membership covariates (`profile_covariates`, `membership`) and \eqn{w} the
#' cluster-level covariates of the random effect (`group_covariates`,
#' `group_membership`). One random effect serves every logit through its
#' loading \eqn{\lambda_k}: the logit of class \eqn{k} against the reference
#' has between-cluster variance \eqn{\lambda_k^2}, and two logits correlate
#' perfectly (Mplus's `f BY c#1 c#2`, Latent GOLD's `Class <- 1 + GCFactor`).
#' With two classes this is a random intercept of the logit with variance
#' \eqn{\lambda^2}. With `n_group_classes` above one the intercepts
#' \eqn{\gamma_{gk}} depend on the cluster's group class as well.
#'
#' In a regression, the outcome of a unit in class \eqn{k} is
#' \deqn{y_{ij} = x_{ij}'\beta_k + c_{ij}'\beta_c + \tau v_j + e_{ij}, \quad
#'   v_j \sim N(0, 1), \quad e_{ij} \sim N(0, \sigma_k^2),}{y_ij = x_ij' beta_k +
#'   c_ij' beta_c + tau v_j + e_ij, v_j ~ N(0, 1), e_ij ~ N(0, sigma_k^2),}
#' a random intercept with variance \eqn{\tau^2} shared by the classes,
#' independent of \eqn{u_j}. The likelihood of a cluster is the integral over
#' its random effects of the product of its units' mixture densities (summed
#' over the group classes), so the units of a cluster are dependent and the
#' clusters are the independent units.
#'
#' @section Estimation:
#' The integral is taken by adaptive Gauss-Hermite quadrature (Liu & Pierce,
#' 1994; Pinheiro & Bates, 1995): each cluster's rule of `integration_points`
#' nodes per random effect (default 15) is
#' centred at the mode of the cluster's integrand and spread by its curvature
#' there, placed afresh at every evaluation. A cluster's integrand is a
#' product of its units' mixtures and can have several modes far apart
#' (small clusters, such as dyads, with well separated classes and a random
#' intercept), which a rule centred on one of them misses whatever its
#' number of points. At the start and at the end of every search the rule is
#' therefore compared with one over every mode found by a scan of the
#' integrand on a fixed grid (the modes' normal approximations mixed as the
#' proposal); when the two differ by more than 1e-6 in the log likelihood
#' the fit uses the rule over every mode (`multimodal_clusters` in `"fit"`)
#' and, when they differ by more than 0.01, warns
#' (`latents_quadrature_multimodal`).
#'
#' The model without random effects is fitted first, by the entry point's
#' own search with `n_starts` starts; it is the model at a variance of zero,
#' and its log likelihood is kept (`baseline_log_likelihood` in `"fit"`). The
#' adaptive log likelihood is then maximized by quasi-Newton steps with
#' analytic scores from starts of four kinds (`kind` in `"starts"`): that
#' model with a positive standard deviation (`"baseline"`); `n_starts`
#' perturbations of it with standard deviations of either sign
#' (`"perturbed"`); half as many with larger noise and standard deviations
#' of two to several times the first start's (`"wide"`); and, with a random
#' intercept, the classes of the outcome centred within its clusters, what
#' separates the clusters given to the random intercept (`"centred"`). The
#' perturbed and wide starts are screened for 20 iterations and the best of
#' each finished (a quarter, at least two and one); the others are always
#' finished. A start has converged when a Newton step with the differenced
#' gradient and curvature of the adaptive log likelihood would gain no more
#' than `tol` per unit (at least 1e-4). `select_start` chooses the reported
#' start as in the other fits: `"likelihood"` (default) the highest log
#' likelihood whether or not that start converged (the fit then warns),
#' `"converged"` the highest among the converged ones (the fit warns when a
#' start that did not converge ended higher). A wide or centred start is
#' reported only when it ends above the others by more than 1e-6 per unit.
#' The accuracy of the integration is reported as `quadrature_change`, the
#' change of the log likelihood under four more points per random effect
#' (every node of both rules is used). It shows the size of the error, not a
#' bound: with a large spread of the random logit the error was about twice
#' the change.
#'
#' Standard errors are from the observed information (central differences of
#' the score, the nodes following the point); `vcov_type = "robust"` in
#' `get_results()` and `type = "robust"` in `vcov()` give the sandwich with
#' the clusters' scores and the factor \eqn{G / (G - 1)}, `"opg"` the outer
#' product. The sign of each random effect is not identified: the largest
#' loading and \eqn{\tau} are reported non-negative. The standard deviations
#' of the random effects (\eqn{\lambda_k}, \eqn{\tau}) have no Wald statistic
#' or p-value, since zero is the boundary of a variance; \eqn{\tau} and a
#' single loading have their interval on the log scale.
#'
#' A random effect is on the boundary of its variance when the log
#' likelihood with its standard deviations at zero (the other estimates as
#' they are) is within the convergence gain (`tol` per unit, at least 1e-4)
#' of the maximum: the fit warns, those standard deviations are reported as
#' zero without a standard error, and the model is the one without the
#' effect. `"fit"` gives the likelihood-ratio statistic against the model
#' without random effects (the higher of its own search's maximum and its
#' likelihood at this fit's other estimates); its p-value is the 50:50
#' mixture of zero and a chi-square with one degree of freedom (Self &
#' Liang, 1987) when one variance is added, and not given otherwise. The
#' number of parameters, AIC and BIC count a standard deviation held at zero.
#'
#' The covariates of the random effect enter through it, \eqn{\lambda_k (u_j
#' + w_j'b)} (Mplus's `f ON w` with the factor's residual variance one), so
#' they move the logit of class \eqn{k} by \eqn{\lambda_k b} per unit, which
#' `"membership"` reports with a delta-method error. When the effect has no
#' residual spread beside its covariates, \eqn{\lambda} goes to zero and
#' \eqn{b} to infinity with their product finite: the two are then not
#' identified and the fit is refused (`latents_not_identified`); the
#' covariates then belong among the membership covariates of the model
#' without the random effect.
#'
#' The clusters are the independent units. They must outnumber the
#' cluster-level parameters (the standard deviations, the slopes of the
#' effect's covariates, and the means they vary about), and some cluster
#' must have more than one row.
#'
#' @section Persons with a trajectory within clusters:
#' With `class_level = "group"` the units classified are the persons of
#' `id`, each with several rows (occasions), and the random effect belongs
#' to the clusters of `cluster`: occasions within persons within clusters
#' (Mplus User's Guide example 10.11; Latent GOLD's group-level continuous
#' factor on the classes of cases with replications). A person's rows follow
#' the regression of its class on the predictors of the formula (time),
#' without random effects within the class, and are independent given the
#' class: a latent class growth model. `family` is `"binomial"`,
#' `"ordinal"`, `"gaussian"` or `"poisson"`; `thresholds = "equal"` gives an
#' ordinal outcome one set of thresholds and every class but the first an
#' intercept; `common`, `membership` (covariates of the persons),
#' `group_membership` (cluster-level covariates of the random effect),
#' `variance` and `link` apply. A cluster's likelihood is the integral over
#' \eqn{u_j} of the product of its persons' mixture densities,
#' \deqn{L_j = \int \prod_{i \in j} \sum_k P(c_{ij} = k \mid u)
#'   \prod_t f_k(y_{ijt}) \, \phi(u) \, du,}{L_j = int prod_i sum_k
#'   P(c_ij = k | u) prod_t f_k(y_ijt) phi(u) du,}
#' the model without the random effect being the latent class growth model
#' of [mixture_regression()] with `class_level = "group"`. In the tables a
#' unit is a person: `"assignments"` has one row per person with its
#' cluster, and `"trajectories"` gives each class's linear predictor and
#' expected outcome over the observed values of the first numeric predictor
#' (`"thresholds"` an ordinal outcome's thresholds in every class).
#' `n_group_classes` stays one.
#'
#' @section Tables:
#' `get_results()` (`as.data.frame()` gives `"coefficients"`) returns one
#' tidy data frame per name; the class column is `profile` for [multilpa()]
#' and `class` for [mixture_regression()].
#' * `"coefficients"`: one row per free parameter (`parameter`, `block`,
#'   class, `group_class`, `term`) with `estimate`, `standard_error`,
#'   `statistic`, `p_value`, `conf_low`, `conf_high`. Standard deviations of
#'   the outcome are on the log scale (`log_sd`), category probabilities as
#'   logits against the first category.
#' * `"random_effects"`: one row per loading \eqn{\lambda_k} and for
#'   \eqn{\tau}: `standard_deviation`, its error, the `variance` and its
#'   standard error and interval (on the log scale).
#' * `"membership"`: the class logits' intercepts and slopes (`effect`
#'   `"logit"`), the slopes \eqn{b} of the random effect on cluster
#'   covariates (`"random_effect"`) and the slopes \eqn{\lambda_k b} they
#'   give the logits (`"logit_through_random_effect"`).
#' * `"classes"`: the model-implied class proportions (averaged over the
#'   units, group classes and random effect) with delta-method errors, the
#'   expected sizes and the modal counts.
#' * `"responses"` (categorical indicators), `"profiles"` (continuous ones:
#'   means and standard deviations), `"residual_variances"` (a regression)
#'   and `"group_classes"` (with group classes).
#' * `"clusters"`: one row per cluster: its units, the posterior mean and
#'   standard deviation of each random effect (`membership_effect` in
#'   standard units, `intercept_effect` in the outcome's units), the group
#'   class posterior and the cluster's log likelihood.
#' * `"assignments"` (one row per unit, with the data), `"posteriors"`,
#'   `"entropy"`, `"information_criteria"`, `"fit"`, `"starts"` and `"data"`.
#'
#' `print()`, `summary()`, `plot()` (each cluster's random effects with their
#' posterior intervals), `coef()`, `vcov()`, `confint()`, `logLik()` and
#' `nobs()` apply. `bic` and `sabic` count the clusters, as `nobs()` and
#' `stats::BIC()` do; `bic_individual` counts the units, as Mplus does.
#' `simulate()` draws each cluster's group class and standard normal
#' effects, each unit's class given them, and the unit's data: a class or
#' profile model returns the fitted data with the indicators drawn,
#' `true_class` and, with classes of clusters, `true_group_class`, the data
#' sets stacked under `sim`; a regression or a latent class growth model one
#' column per draw (`sim_1`, ...). `predict()` is not implemented.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` for an option this model does not take
#' (it names the options it takes), `integration_points` outside 3 to 100, a
#' `random` other than the intercept, a family other than `"gaussian"`
#' (rows classified) or outside the four of a trajectory, `random` with
#' `class_level = "group"`, several outcomes, or an enumeration
#' ([enumerate_classes()], [enumerate_regressions()]); `latents_bad_data`
#' for a covariate of the random effect that varies within clusters, has
#' missing values or is not numeric, or a person in several clusters; `latents_not_identified` when every
#' cluster is a single row, or the random effect has no spread beside its
#' covariates; `latents_too_few_groups` for no more clusters than
#' cluster-level parameters, or a robust covariance with no more clusters
#' than parameters; `latents_no_converge` from `vcov()` of a fit that did
#' not converge; `latents_unsupported_prediction`. Warnings: `latents_no_converge` when
#' the reported start did not converge, or a higher one was passed over;
#' `latents_random_boundary` for a random effect without spread or a
#' variance on its floor; `latents_boundary` for response probabilities at
#' 0 or 1 (in a trajectory: a class with an empty category or without counts,
#' judged by what the likelihood could still gain; its coefficients and
#' thresholds are held, without standard errors);
#' `latents_quadrature_inaccurate` when four more points change the
#' log likelihood by more than 0.01; `latents_quadrature_multimodal` when
#' integrating clusters over several modes changes it by as much;
#' `latents_singular_information` when the information matrix is singular.
#'
#' @return The fitting functions return an object of class
#'   `latents_multilevel_random`: a list with the estimates (`theta`), the log
#'   likelihood, the units' class posteriors, the clusters' random-effect
#'   posteriors and scores, and the tables above through `get_results()`.
#'
#' @references
#' Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#' Hancock & K. M. Samuelsen (Eds.), Advances in latent variable mixture
#' models (pp. 27-51). Information Age.
#'
#' Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#' Biometrika, 81(3), 624-629.
#'
#' Muthen, B., & Asparouhov, T. (2009). Multilevel regression mixture
#' analysis. Journal of the Royal Statistical Society: Series A, 172(3),
#' 639-657.
#'
#' Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#' log-likelihood function in the nonlinear mixed-effects model. Journal of
#' Computational and Graphical Statistics, 4(1), 12-35.
#'
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. Journal of the American Statistical Association, 82(398),
#' 605-610.
#'
#' Vermunt, J. K. (2003). Multilevel latent class models. Sociological
#' Methodology, 33(1), 213-239.
#'
#' @seealso [multilca()] and [multilpa()] for group classes, the
#'   nonparametric alternative; [mixture_regression()] with
#'   `class_level = "group"` and `random` for a growth mixture, where the
#'   units themselves are classified.
#' @examples
#' \donttest{
#' # Course sessions nested in students: two engagement profiles of
#' # sessions, the students differing in how often they are in each.
#' activity <- c("browse", "lectures", "forum_read", "forum_post", "attendance")
#' fit <- multilpa(course_engagement, activity, "student", n_profiles = 2,
#'                 random_membership = TRUE, n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "random_effects")
#' get_results(fit, "profiles")
#'
#' schools <- mixture_regression(score ~ wave, data = growth_schools,
#'                               n_classes = 2, id = "school",
#'                               random = "intercept", n_starts = 2, seed = 1)
#' get_results(schools, "random_effects")
#' get_results(schools, "coefficients")
#'
#' # Students with a trajectory nested in schools: two trajectory classes
#' # of students, the schools differing in how many are in each.
#' growth <- mixture_regression(score ~ wave, data = growth_schools,
#'                              n_classes = 2, id = "student",
#'                              class_level = "group", cluster = "school",
#'                              random_membership = TRUE, n_starts = 2, seed = 1)
#' get_results(growth, "random_effects")
#' get_results(growth, "trajectories")
#' }
#' @name multilevel-random
#' @aliases latents_multilevel_random
NULL

utils::globalVariables(c("cluster_rank", "effect", "effect_low", "effect_high",
                         "effect_kind"))

#' Names of the tables a cluster random-effect mixture offers
#' @param fit A `latents_multilevel_random` fit.
#' @return A character vector; the first is the primary table.
#' @noRd
.mlr_tables <- function(fit) {
  c("coefficients", "random_effects", "membership", "classes",
    if (length(fit$categorical)) "responses", if (length(fit$continuous)) "profiles",
    if (identical(fit$kind, "regression") ||
        (identical(fit$kind, "trajectory") && identical(fit$family, "gaussian")))
      "residual_variances",
    if (identical(fit$kind, "trajectory") && identical(fit$family, "ordinal")) "thresholds",
    if (identical(fit$kind, "trajectory")) "trajectories",
    if (fit$n_group_classes > 1L) "group_classes",
    "clusters", "assignments", "posteriors", "entropy", "information_criteria", "fit",
    "starts", if (!is.null(fit[["data"]])) "data")
}

#' Where each packed parameter sits
#' @param spec The specification.
#' @return A data frame with one row per parameter: `parameter`, `block`
#'   (`"group"`, `"membership"`, `"random"` or a measurement block's), `class`,
#'   `group_class` and `term`.
#' @noRd
.mlr_layout <- function(spec) {
  groups <- seq_len(spec$n_group_classes)
  free <- spec$free
  several <- spec$n_group_classes > 1L
  terms <- colnames(spec$covariates)
  rows <- function(block, class, group_class, term) {
    data.frame(block = rep(block, length(term)), class = as.integer(class),
               group_class = as.integer(group_class), term = term)
  }
  engine <- rbind(
    rows("group", rep(NA, length(groups) - 1L), groups[-1L],
         rep("(Intercept)", length(groups) - 1L)),
    rows("membership", rep(free, each = length(groups)),
         if (several) rep(groups, length(free)) else rep(NA, length(free)),
         rep("(Intercept)", length(groups) * length(free))),
    rows("membership", rep(free, each = length(terms)), rep(NA, length(terms) * length(free)),
         rep(terms, length(free))),
    if (spec$random_membership) rows("random", free, rep(NA, length(free)),
                                     rep("membership", length(free))),
    rows("random", rep(NA, ncol(spec$factor_covariates)),
         rep(NA, ncol(spec$factor_covariates)), colnames(spec$factor_covariates)),
    if (spec$random_intercept) rows("random", NA, NA, "intercept"))
  measured <- do.call(rbind, lapply(spec$blocks, function(block) {
    data.frame(block = block$layout$block, class = block$layout$class,
               group_class = NA_integer_, term = block$layout$term)
  }))
  data.frame(parameter = spec$names, rbind(engine, measured), row.names = NULL)
}

#' The model-implied class proportions
#'
#' The units' class probabilities averaged over the units, the group classes
#' and the random effect on the logits (61 Gauss-Hermite points for the
#' standard normal weight).
#' @param spec The specification.
#' @param theta A packed vector.
#' @return One proportion per class.
#' @noRd
.mlr_class_proportions <- function(spec, theta) {
  parts <- .mlr_unpack(spec, theta)
  context <- .mlr_context(spec, parts)
  rule <- if (spec$random_membership) .agh_hermite(61L) else list(nodes = 0, weights = 1)
  cells <- expand.grid(m = seq_along(rule$nodes), g = seq_len(spec$n_group_classes))
  Reduce(`+`, lapply(seq_len(nrow(cells)), function(cell) {
    g <- cells$g[cell]
    eta <- context$fixed + rep(parts$intercepts[g, ], each = spec$n_units) +
      outer(rule$nodes[cells$m[cell]] + context$factor_mean, parts$loadings)
    exp(parts$log_group[g]) * rule$weights[cells$m[cell]] *
      colMeans(exp(eta - .latents_log_sum_exp(eta)))
  }))
}

#' The derived quantities of a fit and their transformation
#' @param fit A `latents_multilevel_random` fit.
#' @return A list with `layout` (one row per quantity: `kind`, `class`,
#'   `term`, `scale`) and `transform`, a function of a packed vector.
#' @noRd
.mlr_derived <- function(fit) {
  spec <- fit$spec
  classes <- seq_len(spec$n_classes)
  frame <- function(kind, class, term, scale) {
    data.frame(kind = rep(kind, length(term)), class = as.integer(class), term = term,
               scale = rep(scale, length(term)))
  }
  block_layout <- function(block) {
    switch(block$kind,
      categorical = do.call(rbind, lapply(seq_along(block$items), function(d) {
        levels <- block$levels[[d]]
        frame("response", rep(classes, each = length(levels)),
              rep(sprintf("%s:%s", block$items[d], levels), length(classes)), "probability")
      })),
      gaussian = frame("sd", rep(classes, each = length(block$items)),
                       rep(block$items, length(classes)), "positive"),
      regression = rbind(frame("residual_sd", classes, rep("(residual)", length(classes)),
                               "positive"),
                         frame("residual_variance", classes,
                               rep("(residual)", length(classes)), "positive")),
      # A trajectory's natural parameters: an ordinal outcome's thresholds in
      # every class, a Gaussian one's residual spread.
      trajectory = switch(block$family,
        ordinal = {
          labels <- .ordinal_threshold_labels(block$outcome)
          frame("threshold", rep(classes, each = length(labels)),
                rep(labels, length(classes)), "real")
        },
        gaussian = rbind(frame("residual_sd", classes, rep("(residual)", length(classes)),
                               "positive"),
                         frame("residual_variance", classes,
                               rep("(residual)", length(classes)), "positive"))))
  }
  block_values <- function(block, par) {
    switch(block$kind,
      categorical = unlist(lapply(block$log_probabilities(par), function(table) {
        as.vector(t(exp(table)))
      })),
      gaussian = as.vector(t(matrix(exp(par[block$sd_index]), spec$n_classes))),
      regression = c(exp(par[block$sd_index]), exp(2 * par[block$sd_index])),
      trajectory = switch(block$family,
        ordinal = as.vector(block$unpack(par)$thresholds),
        gaussian = {
          variance <- rep_len(block$unpack(par)$sigma2, spec$n_classes)
          c(sqrt(variance), variance)
        }))
  }
  layout <- rbind(
    frame("proportion", classes, rep(NA_character_, length(classes)), "probability"),
    if (spec$n_group_classes > 1L) {
      frame("group_proportion", seq_len(spec$n_group_classes),
            rep(NA_character_, spec$n_group_classes), "probability")
    },
    if (spec$random_membership) frame("variance", spec$free,
                                      rep("membership", length(spec$free)), "positive"),
    if (spec$random_intercept) frame("variance", NA, "intercept", "positive"),
    # A cluster covariate moves the logit of class k by lambda_k b.
    if (ncol(spec$factor_covariates)) {
      frame("logit_slope", rep(spec$free, each = ncol(spec$factor_covariates)),
            rep(colnames(spec$factor_covariates), length(spec$free)), "real")
    },
    do.call(rbind, lapply(spec$blocks, block_layout)))
  transform <- function(theta) {
    parts <- .mlr_unpack(spec, theta)
    c(.mlr_class_proportions(spec, theta),
      if (spec$n_group_classes > 1L) exp(parts$log_group),
      if (spec$random_membership) theta[spec$index$loadings]^2,
      if (spec$random_intercept) theta[[spec$index$tau]]^2,
      as.vector(outer(theta[spec$index$factor_slopes], theta[spec$index$loadings])),
      unlist(Map(block_values, spec$blocks, parts$blocks)))
  }
  list(layout = layout, transform = transform)
}

#' Whether a fit has a Wald covariance
#' @noRd
.mlr_has_covariance <- function(fit) isTRUE(fit$converged) && !is.null(fit$information)

#' Estimates, standard errors and intervals of parameters and derived
#' quantities
#'
#' A fit that did not converge has no standard errors; a held coordinate (a
#' random effect without spread) has none, and neither has a quantity that
#' depends on it. The standard deviations of the random effects (the
#' loadings and tau) carry no Wald statistic or p-value: zero is the boundary
#' of a variance, where the estimator is not normal (the likelihood-ratio
#' test of `"fit"` is the test). The interval of a standard deviation whose
#' sign is not identified (tau, a single loading) is formed on the log
#' scale, as the growth mixtures' are; with several loadings each is a
#' signed quantity beside the largest and keeps its symmetric interval.
#' @param fit A `latents_multilevel_random` fit.
#' @param level Confidence level.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `coefficients` and `derived`, each with `estimate`,
#'   `standard_error`, `statistic`, `p_value`, `conf_low` and `conf_high`.
#' @noRd
.mlr_wald <- function(fit, level, vcov_type) {
  theta <- fit$theta
  available <- .mlr_has_covariance(fit)
  covariance <- if (available) .mlr_covariance(fit, vcov_type)
  standard_error <- if (available) sqrt(pmax(diag(covariance), 0)) else
    rep(NA_real_, length(theta))
  derived <- .mlr_derived(fit)
  values <- derived$transform(theta)
  derived_error <- rep(NA_real_, length(values))
  if (available) {
    jacobian <- .inference_numeric_jacobian(derived$transform, unname(theta),
                                            scale = standard_error)
    held <- is.na(standard_error)
    known <- covariance
    known[is.na(known)] <- 0
    derived_error <- .inference_delta_se(jacobian, known)
    # A quantity that moves with a held coordinate has no standard error.
    derived_error[rowSums(abs(jacobian[, held, drop = FALSE])) > 1e-3] <- NA_real_
    derived_error[derived$layout$kind == "variance" &
                    rep(length(fit$held) > 0L, length(values)) &
                    values < 1e-5] <- NA_real_
  }
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  spec <- fit$spec
  kind <- rep("real", length(theta))
  kind[c(if (length(spec$index$loadings) == 1L) spec$index$loadings,
         spec$index$tau)] <- "positive"
  coefficients <- wald(theta, standard_error, kind)
  coefficients[.mlr_random_positions(spec), c("statistic", "p_value")] <- NA_real_
  list(coefficients = coefficients,
       derived = cbind(derived$layout, wald(values, derived_error, derived$layout$scale)))
}

#' The information criteria of a cluster random-effect mixture
#'
#' The wide layout of the other fits: `_groups` counts the clusters, the
#' independent units, and `_individual` the units that observe something.
#' @param fit A `latents_multilevel_random` fit.
#' @return A one-row data frame.
#' @noRd
.mlr_criteria <- function(fit) {
  q <- fit$n_parameters
  deviance <- -2 * fit$log_likelihood
  entropy <- if (fit$n_classes > 1L) fit$entropy_sum else 0
  scaled <- function(n) {
    c(bic = q * log(n), sabic = q * log((n + 2) / 24), caic = q * (log(n) + 1),
      awe = 2 * q * (1.5 + log(n)) + 2 * entropy, icl = q * log(n) + 2 * entropy,
      clc = 2 * entropy)
  }
  wide <- c(stats::setNames(deviance + scaled(fit$n_clusters),
                            paste0(names(scaled(1)), "_groups")),
            stats::setNames(deviance + scaled(fit$n_informative),
                            paste0(names(scaled(1)), "_individual")))
  data.frame(log_likelihood = fit$log_likelihood, n_parameters = q,
             aic = deviance + 2 * q, kic = deviance + 3 * (q + 1), aic3 = deviance + 3 * q,
             as.list(wide[.multilpa_enumeration_criteria()[-(1:3)]]))
}

#' The likelihood-ratio comparison with the model without random effects
#'
#' The statistic is twice the gain in log likelihood. A single variance
#' tested at zero is on the boundary of its range: the statistic is then a
#' 50:50 mixture of zero and a chi-square with one degree of freedom (Self &
#' Liang, 1987; Stram & Lee, 1994), which the p-value uses. With more than
#' one added parameter the reference distribution is not a single such
#' mixture and no p-value is given. The null log likelihood is the higher of
#' the two values the fit has of the model without random effects.
#' @param fit A `latents_multilevel_random` fit.
#' @return A list with `statistic`, `df` and `p_value`.
#' @references Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of
#'   maximum likelihood estimators and likelihood ratio tests under
#'   nonstandard conditions. Journal of the American Statistical Association,
#'   82, 605-610. Stram, D. O., & Lee, J. W. (1994). Variance components
#'   testing in the longitudinal mixed effects model. Biometrics, 50,
#'   1171-1177.
#' @noRd
.mlr_variance_test <- function(fit) {
  # The model without random effects at its own search's maximum, or at
  # this fit's estimates with the standard deviations at zero when that is
  # higher (the two searches may have ended in different class solutions).
  null <- max(fit$baseline$log_likelihood, fit$null_log_likelihood)
  statistic <- max(2 * (fit$log_likelihood - null), 0)
  df <- fit$n_parameters - fit$baseline$n_parameters
  list(statistic = statistic, df = df,
       p_value = if (df == 1L) stats::pchisq(statistic, 1, lower.tail = FALSE) / 2 else
         NA_real_)
}

#' The class trajectories of a two-level latent class growth model
#'
#' Each class's linear predictor and mean of the outcome over the observed
#' values of the first numeric predictor (time), other numeric predictors at
#' their means and factors at their first level: a probability (binary), the
#' expected category scored 1 to C (ordinal), the mean (Gaussian) or the
#' expected count.
#' @param fit A `latents_multilevel_random` fit of kind `"trajectory"`.
#' @return A data frame: `class`, the time variable, `linear_predictor` and
#'   `response`.
#' @noRd
.mlr_trajectory_table <- function(fit) {
  block <- fit$spec$blocks[[1L]]
  outcome <- block$outcome
  params <- block$unpack(fit$theta[fit$spec$index$blocks[[1L]]])
  predictors <- all.vars(stats::delete.response(outcome$terms))
  numeric_ones <- predictors[vapply(predictors, function(name) {
    is.numeric(outcome$model_data[[name]])
  }, logical(1))]
  if (length(numeric_ones) == 0L) {
    stop(errorCondition("The model has no numeric predictor to draw trajectories along.",
                        class = "latents_bad_argument", call = NULL))
  }
  time <- numeric_ones[[1L]]
  grid <- sort(unique(outcome$model_data[[time]]))
  at <- .mvr_outcome_rows(outcome, .mixture_typical_rows(
    outcome$model_data[predictors], time, grid))
  k <- fit$n_classes
  # Shared thresholds hold a class's intercept: t_k = t - a_k.
  intercepts <- if (identical(outcome$family, "ordinal") && .ordinal_shared(outcome)) {
    params$thresholds[1L, 1L] - params$thresholds[1L, ]
  } else rep(0, k)
  predictor <- .mixture_linear_predictors(at, params) + rep(intercepts, each = length(grid))
  table <- data.frame(class = rep(seq_len(k), each = length(grid)), time = rep(grid, k),
                      linear_predictor = as.vector(predictor),
                      response = as.vector(.mvr_response(at, params)))
  names(table)[names(table) == "time"] <- time
  table
}

#' One table of a cluster random-effect mixture
#' @param fit A `latents_multilevel_random` fit.
#' @param what Table name.
#' @param level,vcov_type Confidence level and covariance type.
#' @return A data frame; the class column is named `profile` for a profile
#'   or latent class model and `class` for a regression.
#' @noRd
.mlr_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  spec <- fit$spec
  noun <- fit$class_noun
  classes <- seq_len(fit$n_classes)
  measured <- c("estimate", "standard_error", "statistic", "p_value", "conf_low",
                "conf_high")
  needs_inference <- c("coefficients", "random_effects", "membership", "classes",
                       "responses", "profiles", "residual_variances", "group_classes",
                       "thresholds")
  inference <- if (what %in% needs_inference) .mlr_wald(fit, level, vcov_type)
  layout <- .mlr_layout(spec)
  coefficients <- if (!is.null(inference)) cbind(layout, inference$coefficients)
  named <- function(frame) {
    names(frame)[names(frame) == "class"] <- noun
    row.names(frame) <- NULL
    frame
  }
  derived <- function(kind) inference$derived[inference$derived$kind %in% kind, , drop = FALSE]
  split_term <- function(term) {
    cut <- regexpr(":[^:]*$", term)
    list(indicator = substr(term, 1L, cut - 1L), category = substr(term, cut + 1L, nchar(term)))
  }
  posterior_names <- paste0("posterior_", noun, "_", classes)
  switch(what,
    coefficients = named(coefficients),
    random_effects = {
      loading <- coefficients[.mlr_random_positions(spec), , drop = FALSE]
      variance <- derived("variance")
      named(data.frame(
        effect = loading$term, class = loading$class, standard_deviation = loading$estimate,
        standard_deviation_error = loading$standard_error, variance = variance$estimate,
        standard_error = variance$standard_error, conf_low = variance$conf_low,
        conf_high = variance$conf_high))
    },
    membership = {
      rows <- coefficients$block == "membership" |
        seq_len(nrow(coefficients)) %in% spec$index$factor_slopes
      implied <- derived("logit_slope")
      named(rbind(
        data.frame(
          coefficients[rows, c("class", "group_class", "term"), drop = FALSE],
          effect = ifelse(coefficients$block[rows] == "random", "random_effect", "logit"),
          coefficients[rows, measured, drop = FALSE]),
        data.frame(
          class = implied$class, group_class = rep(NA_integer_, nrow(implied)),
          term = implied$term, effect = rep("logit_through_random_effect", nrow(implied)),
          implied[measured])))
    },
    classes = {
      cells <- derived("proportion")
      informative <- fit$informative
      named(data.frame(
        class = classes, probability = cells$estimate,
        cells[c("standard_error", "conf_low", "conf_high")],
        expected_size = colSums(fit$class_posterior[informative, , drop = FALSE]),
        n_assigned = tabulate(fit$classes[informative], fit$n_classes)))
    },
    responses = {
      cells <- derived("response")
      term <- split_term(cells$term)
      named(data.frame(class = cells$class, indicator = term$indicator,
                       category = term$category, probability = cells$estimate,
                       cells[c("standard_error", "conf_low", "conf_high")]))
    },
    profiles = {
      means <- coefficients[coefficients$block == "mean", , drop = FALSE]
      spread <- derived("sd")
      at <- match(paste(means$class, means$term), paste(spread$class, spread$term))
      named(data.frame(
        class = means$class, indicator = means$term, mean = means$estimate,
        mean_error = means$standard_error, mean_low = means$conf_low,
        mean_high = means$conf_high, sd = spread$estimate[at],
        sd_error = spread$standard_error[at]))
    },
    thresholds = {
      cells <- derived("threshold")
      named(data.frame(class = cells$class, threshold = cells$term,
                       cells[measured[c(1L, 2L, 5L, 6L)]]))
    },
    trajectories = .mlr_trajectory_table(fit),
    residual_variances = {
      spread <- derived("residual_sd")
      variance <- derived("residual_variance")
      named(data.frame(class = spread$class, sd = spread$estimate,
                       sd_error = spread$standard_error, variance = variance$estimate,
                       standard_error = variance$standard_error,
                       conf_low = variance$conf_low, conf_high = variance$conf_high))
    },
    group_classes = {
      cells <- derived("group_proportion")
      data.frame(group_class = cells$class, probability = cells$estimate,
                 cells[c("standard_error", "conf_low", "conf_high")],
                 expected_size = colSums(fit$group_posterior), row.names = NULL)
    },
    clusters = {
      frame <- stats::setNames(data.frame(fit$cluster_values), fit$id)
      frame$n_units <- tabulate(spec$cluster, spec$n_clusters)
      if (fit$n_group_classes > 1L) {
        frame$group_class <- max.col(fit$group_posterior, ties.method = "first")
        frame[paste0("posterior_group_class_", seq_len(fit$n_group_classes))] <-
          as.data.frame(fit$group_posterior)
      }
      if (spec$random_membership) {
        frame$membership_effect <- fit$random_mean[, 1L]
        frame$membership_effect_sd <- fit$random_sd[, 1L]
      }
      if (spec$random_intercept) {
        tau <- fit$theta[[spec$index$tau]]
        frame$intercept_effect <- tau * fit$random_mean[, spec$n_random]
        frame$intercept_effect_sd <- abs(tau) * fit$random_sd[, spec$n_random]
      }
      frame$log_likelihood <- fit$cluster_log_likelihood
      frame
    },
    assignments = {
      modal <- cbind(seq_len(fit$n_observations), fit$classes)
      added <- stats::setNames(
        data.frame(fit$classes, 1 - fit$class_posterior[modal], unname(fit$class_posterior),
                   row.names = NULL),
        c(noun, "uncertainty", posterior_names))
      added[!fit$informative, ] <- NA
      # A trajectory's units are persons: the person and its cluster.
      frame <- if (identical(fit$kind, "trajectory")) {
        stats::setNames(data.frame(fit$person_values, fit$cluster_values[spec$cluster]),
                        c(fit$person, fit$id))
      } else .latents_joinable_data(fit, names(added))
      if (!identical(fit$kind, "trajectory") && !is.null(frame) && !is.null(fit$kept_rows)) {
        frame <- .latents_mark_data(frame[fit$kept_rows, , drop = FALSE], names(frame))
        row.names(frame) <- NULL
      }
      .latents_unmark_data(cbind(frame %||% data.frame(row = seq_len(fit$n_observations)),
                                 added))
    },
    posteriors = {
      # A trajectory's units are persons: named by the person and its
      # cluster, as in "assignments", not by a row of the data.
      unit <- if (identical(fit$kind, "trajectory")) {
        stats::setNames(data.frame(fit$person_values, fit$cluster_values[spec$cluster]),
                        c(fit$person, fit$id))
      } else data.frame(row = seq_len(fit$n_observations))
      named(cbind(
        unit[rep(seq_len(fit$n_observations), times = fit$n_classes), , drop = FALSE],
        data.frame(
          class = rep(classes, each = fit$n_observations),
          posterior = as.vector(fit$class_posterior),
          modal = rep(fit$classes, times = fit$n_classes) ==
            rep(classes, each = fit$n_observations)), row.names = NULL))
    },
    entropy = data.frame(n_classes = fit$n_classes, n_units = fit$n_informative,
                         entropy_sum = fit$entropy_sum,
                         relative_entropy = fit$relative_entropy),
    information_criteria = .mlr_criteria(fit),
    fit = {
      test <- .mlr_variance_test(fit)
      data.frame(
        n_classes = fit$n_classes, n_group_classes = fit$n_group_classes,
        random_membership = spec$random_membership,
        random_intercept = spec$random_intercept,
        log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
        aic = fit$aic, bic = fit$bic, bic_individual = fit$bic_individual,
        sabic = fit$sabic, n_observations = fit$n_informative,
        n_clusters = fit$n_clusters, converged = fit$converged, boundary = fit$boundary,
        n_best_replicated = fit$n_best_replicated,
        integration_points = spec$integration_points,
        quadrature_change = fit$quadrature_change,
        multimodal_clusters = fit$n_multimodal, multimodal_change = fit$mode_change,
        baseline_log_likelihood = fit$baseline$log_likelihood,
        lr_statistic = test$statistic, lr_df = test$df, lr_p_value = test$p_value)
    },
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' @noRd
#' @export
get_results.latents_multilevel_random <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = c("observed", "robust",
                                                                "opg"), ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .mlr_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.mlr_tables(x), function(name) {
      .mlr_table(x, name, level, vcov_type)
    }), .mlr_tables(x)))
  }
  .mlr_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_multilevel_random <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.latents_multilevel_random(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' A model's name in words
#' @param x A `latents_multilevel_random` fit or its summary.
#' @return A single string.
#' @noRd
.mlr_model_name <- function(x) {
  effects <- c(if (isTRUE(x$random_membership)) "the class logits",
               if (isTRUE(x$random_intercept)) "the outcome's intercept")
  sprintf("%s with a normal random effect of the clusters on %s: %d %s%s",
          switch(x$kind, regression = "Two-level mixture regression",
                 trajectory = "Two-level latent class growth model", "Two-level mixture"),
          paste(effects, collapse = " and "), x$n_classes,
          if (identical(x$kind, "profiles")) "profiles" else "classes",
          if (x$n_group_classes > 1L) sprintf(", %d group classes", x$n_group_classes) else "")
}

#' The header fields a print or summary needs
#' @noRd
.mlr_header <- function(x) {
  list(kind = x$kind, n_classes = x$n_classes, n_group_classes = x$n_group_classes,
       random_membership = x$spec$random_membership,
       random_intercept = x$spec$random_intercept, n_observations = x$n_informative,
       n_clusters = x$n_clusters, n_parameters = x$n_parameters,
       log_likelihood = x$log_likelihood, aic = x$aic, bic = x$bic,
       bic_individual = x$bic_individual, converged = x$converged, boundary = x$boundary,
       n_best_replicated = x$n_best_replicated,
       integration_points = x$spec$integration_points,
       quadrature_change = x$quadrature_change,
       baseline_log_likelihood = x$baseline$log_likelihood)
}

#' @noRd
#' @export
print.latents_multilevel_random <- function(x, ...) {
  header <- .mlr_header(x)
  cat(.mlr_model_name(header), "\n", sep = "")
  cat(sprintf(paste0(
    "%d observations in %d clusters; log-likelihood %.3f, %d parameters, ",
    "BIC (clusters) %.3f\n",
    "converged: %s; %d adaptive quadrature points per random effect; ",
    "without random effects the log-likelihood is %.3f\n"),
    header$n_observations, header$n_clusters, header$log_likelihood, header$n_parameters,
    header$bic, if (header$converged) "yes" else "no", header$integration_points,
    header$baseline_log_likelihood))
  variances <- .mlr_derived(x)
  shown <- variances$layout$kind == "variance"
  cat("Random-effect variances:",
      paste(sprintf("%s%s %.3f", variances$layout$term[shown],
                    ifelse(is.na(variances$layout$class[shown]), "",
                           sprintf(" (%s %d)", x$class_noun, variances$layout$class[shown])),
                    variances$transform(x$theta)[shown]), collapse = "; "), "\n")
  cat("Class proportions:",
      paste(sprintf("%.3f", .mlr_class_proportions(x$spec, x$theta)), collapse = " "), "\n")
  cat("Tables: get_results(x, \"random_effects\"), \"coefficients\", \"classes\",",
      "\"clusters\", ...; summary(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_multilevel_random <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "This fit's summary takes `level` and `vcov_type`.")
  structure(c(.mlr_header(object), list(
    tables = do.call(get_results.latents_multilevel_random,
                     c(list(object, "all"), extra)))),
    class = "summary_latents_multilevel_random")
}

#' @noRd
#' @export
print.summary_latents_multilevel_random <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  cat(.mlr_model_name(x), "\n", sep = "")
  cat(sprintf(paste0("Observations: %d in %d clusters; parameters: %d; converged: %s; ",
                     "quadrature points: %d\n"),
              x$n_observations, x$n_clusters, x$n_parameters, x$converged,
              x$integration_points))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f; BIC (clusters): %.3f; BIC (units): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  cat(sprintf("Log likelihood without random effects: %.6f\n", x$baseline_log_likelihood))
  cat(sprintf("Starts reaching the best log likelihood: %d\n", x$n_best_replicated))
  if (!isTRUE(x$converged)) cat("WARNING: the fit did not converge.\n")
  if (isTRUE(x$boundary)) cat("WARNING: the fit is at a boundary.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_multilevel_random <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional As in the generic.
#' @export
as.data.frame.summary_latents_multilevel_random <- function(x, row.names = NULL,
                                                            optional = FALSE,
                                                            what = NULL, ...) {
  result <- .latents_unrounded(get_results.summary_latents_multilevel_random(x, what = what, ...))
  if (!is.data.frame(result)) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
coef.latents_multilevel_random <- function(object, ...) object$theta

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_multilevel_random <- function(object, type = c("observed", "robust", "opg"),
                                           ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  type <- .latents_match_formal(type)
  if (!isTRUE(object$converged)) {
    stop(errorCondition(paste(
      "This fit did not converge: its estimates are not at a maximum, so the",
      "information there is not the covariance of an estimator. Refit with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  .mlr_covariance(object, type)
}

#' @noRd
#' @export
logLik.latents_multilevel_random <- function(object, ...) {
  # The clusters are the independent units, as the groups of multilpa():
  # stats::BIC() is then the fit's `bic`.
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_clusters, class = "logLik")
}

#' @noRd
#' @export
nobs.latents_multilevel_random <- function(object, ...) object$n_clusters

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @param level Confidence level.
#' @export
confint.latents_multilevel_random <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the observed information; for another covariance, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  # The table's intervals: a standard deviation's is not symmetric about it.
  out <- .mlr_table(object, "coefficients", level)[c("parameter", "estimate", "conf_low",
                                                    "conf_high")]
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, out$parameter), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
predict.latents_multilevel_random <- function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for mixtures with random effects of the",
    "clusters: a new row's class depends on its cluster's random effect and",
    "so on the cluster's other rows. The fitted rows' posteriors are",
    "get_results(x, \"posteriors\") and the clusters' effects",
    "get_results(x, \"clusters\")."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' @noRd
#' @export
plot.latents_multilevel_random <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  clusters <- .mlr_table(x, "clusters")
  kinds <- c(if (x$spec$random_membership) "membership",
             if (x$spec$random_intercept) "intercept")
  labels <- c(membership = "Class logits (standard units)",
              intercept = "Outcome intercept")
  frame <- do.call(rbind, lapply(kinds, function(kind) {
    value <- clusters[[paste0(kind, "_effect")]]
    spread <- clusters[[paste0(kind, "_effect_sd")]]
    data.frame(effect_kind = labels[[kind]], cluster_rank = rank(value, ties.method = "first"),
               effect = value, effect_low = value - stats::qnorm(0.975) * spread,
               effect_high = value + stats::qnorm(0.975) * spread)
  }))
  frame$effect_kind <- factor(frame$effect_kind, levels = unname(labels[kinds]))
  ggplot2::ggplot(frame, ggplot2::aes(x = cluster_rank, y = effect, colour = effect_kind,
                                      shape = effect_kind)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = effect_low, ymax = effect_high),
                            alpha = 0.5) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(ggplot2::vars(effect_kind), scales = "free_y", ncol = 1L) +
    ggplot2::scale_colour_manual(values = rep_len(.gg_class_palette, length(kinds))) +
    ggplot2::scale_shape_manual(values = c(16L, 17L)[seq_along(kinds)]) +
    .gg_theme() +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(x = "Cluster, ordered by its effect",
                  y = "Posterior mean and 95% interval") +
    .gg_titles(main, subtitle, "Random effects of the clusters",
               .mlr_model_name(.mlr_header(x)), NULL)
}
