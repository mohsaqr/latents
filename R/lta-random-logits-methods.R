# Tables and methods of a transition model with random logits of clusters
# (`multilpa_random_lta`, R/lta-random-logits.R).

#' Latent transition models with random effects of clusters
#'
#' @description
#' The [lta()] function fits a two-level latent transition model when you
#' supply both `cluster` and `random_logits`. In this model, clusters differ by
#' normally distributed random effects on the logits of initial profiles,
#' transitions, or destinations (Asparouhov & Muthen, 2008; Mplus User's Guide
#' example 10.12). It is a mixed hidden Markov model (Altman, 2007).
#' Researchers use it to model between-cluster variation in longitudinal state
#' dynamics without assuming discrete cluster classes. For example, a study
#' might track students across waves inside schools where schools differ in how
#' often students start in a given reading profile.
#'
#' @section When to use it:
#' Use this model with longitudinal data where units belong to higher-level
#' clusters, such as students within schools. You want to ask whether clusters
#' vary continuously in their starting profiles, their transition rates, or
#' their destination preferences.
#'
#' It differs from a standard latent transition model because units inside the
#' same cluster share random shifts and become dependent. It uses continuous
#' random effects rather than latent classes of clusters. When you want latent
#' classes of clusters, use `n_group_classes` with `cluster` as described in
#' [lta-options].
#'
#' @section How to ask for it:
#' ```
#' fit <- lta(growth_schools, "score", id = "student", n_profiles = 2, time = "wave",
#'            variance_model = "equal", cluster = "school",
#'            random_logits = "initial", n_starts = 1, seed = 1)
#' ```
#'
#' See [lta()] and [lta-options] for the base model arguments.
#'
#' * `cluster`: Names the grouping variable for higher-level clusters, such as
#'   schools.
#' * `random_logits`: Chooses which logits get cluster-level random effects:
#'   `"initial"`, `"transition"`, `"destination"`, or `"initial"` with one of
#'   the other two.
#' * `n_starts`: Sets how many perturbed starting sets surround the baseline
#'   fit, and creates wide starts at half that count. It also sets the starts
#'   of the model without random effects. The default comes from [lta()], and
#'   larger values explore more starting regions at higher computing cost.
#' * `search`: Controls how [lta()] searches when it fits the model without
#'   random effects. The default comes from [lta()], and changing it alters how
#'   the zero-variance baseline is found.
#' * `seed`: Sets the random seed for the baseline search and random-effect
#'   starts. The default comes from [lta()], and changing it reproduces a
#'   different set of starting values.
#' * `cores`: Has no effect with `random_logits`; the whole fit runs on one
#'   core. Warnings of the first model, the one without random effects, begin
#'   with `"In the model without random effects:"`.
#'
#' @section Reading the result:
#' Call [get_results()] to extract tables, or call `as.data.frame()` to return
#' `"coefficients"`. Start with `"coefficients"`, `"random_effects"`,
#' `"random_variances"`, `"initial"`, `"transitions"`, and `"clusters"`.
#'
#' One row in `"coefficients"` is one parameter with `parameter`, `block`,
#' `estimate`, `standard_error`, `statistic`, `p_value`, `conf_low`, and
#' `conf_high`. Those rows cover category logits against the first category,
#' means and log standard deviations, logit coefficients, and loadings.
#'
#' One row in `"random_effects"` is one loading with `effect`, `from`, `to`,
#' its factor, and its estimate, standard error, and interval. One row in
#' `"random_variances"` is one random coefficient or pair with variance or
#' covariance, `correlation`, delta-method standard errors, and log-scale
#' intervals for variances.
#'
#' The tables `"initial"` and `"transitions"` report probabilities averaged
#' over units and moves in two rows per probability. Each uses
#' `random_effect = "mean"` at zero deviation and `"marginal"` averaged over
#' the normal distribution, plus delta-method standard errors. The table
#' `"clusters"` gives one row per cluster with unit count, posterior means and
#' standard deviations of each factor and deviation, and cluster log
#' likelihood.
#'
#' In `"information_criteria"`, `bic` counts units as in Mplus, and
#' `bic_clusters` counts clusters. The `plot()` method shows each cluster's
#' deviations with posterior intervals.
#'
#' @section Requirements:
#' Each unit must stay in one cluster across all rows, and at least one cluster
#' must contain more than one unit. The number of clusters must exceed the
#' number of loadings plus the number of random coefficients.
#'
#' Cluster-level covariates enter through `initial_covariates` and
#' `transition_covariates` and must be constant within a cluster. Transitions
#' must be homogeneous and first-order, measurement must be invariant across
#' time, and indicators must be categorical or continuous with diagonal
#' covariances.
#'
#' `missing = "fiml"` applies. Several [lta()] options are not supported with
#' `random_logits`: group classes, `known_class`, `random_intercept`,
#' continuous time, transitions by occasion, second-order transitions, stayers,
#' weights, ordinal, count, or censored indicators, full covariances,
#' `group_covariates`, `direct_effects`, and a `constraints` table of
#' probabilities.
#'
#' @section Technical details:
#' ## The model
#'
#' Consider a cluster `j` containing units `i` observed across occasions `t`.
#' Each unit starts in profile `s` and moves from profile `k` to profile `l`
#' using the multinomial logits of [lta()]. The last profile and staying in the
#' same profile serve as references.
#'
#' Cluster deviations shift the linear predictors as
#' `eta0_ijs = x_ij' b0_s + d0_js` and `eta_ijtkl = x_ijt' b_kl + d_jkl`. Here
#' `d_j = G Lambda z_j` and `z_j ~ N(0, I)`, where `Lambda` holds the loadings
#' and `G` carries each random coefficient to the logits it moves.
#'
#' Each cluster's likelihood integrates over `z` for the product of its units'
#' transition likelihoods. Units within a cluster are therefore dependent,
#' while distinct clusters are independent.
#'
#' ## Options for `random_logits`
#'
#' The values of `random_logits` set the rows of the loading matrix `Lambda`.
#' `"initial"` adds one random coefficient per initial logit. The option
#' `"transition"` adds one random coefficient per transition from `k` to `l`.
#'
#' The option `"destination"` adds one random coefficient `g_jl` per profile
#' except the last. It shifts the log odds of destination `l` relative to the
#' last profile from every origin, so a move from `k` to `l` shifts by
#' `g_jl - g_jk` (matching the random intercept of `c2#l` in Mplus). This
#' option pairs with `"destination"` rows in `constraints` for covariates,
#' described in [lta-options].
#'
#' ## Factor structure
#'
#' One requested kind of random effect uses one standard normal factor `z_j`
#' with a loading for each coefficient. A coefficient's variance equals its
#' squared loading, and two coefficients correlate perfectly (`f BY` in Mplus,
#' matching the group-level continuous factor of Latent GOLD).
#'
#' With two profiles, `"initial"` or `"destination"` acts as a random intercept
#' with a variance. When `"initial"` combines with one of the other two kinds,
#' two factors are used: initial coefficients load on the first factor, and
#' transition coefficients load on both, producing variances for both kinds and
#' their covariance. With two profiles and `"destination"`, these are the
#' variances of the two random intercepts and their covariance
#' (`c1#1; c2#1; c2#1 ON c1#1` on the between level in Mplus).
#'
#' ## Tables and methods
#'
#' The remaining tables from [get_results()] are `"profiles"`, `"responses"`,
#' `"assignments"`, `"posteriors"`, `"information_criteria"`, `"fit"`,
#' `"starts"`, and `"data"`. Those provide continuous profile tables,
#' categorical response tables, assignments, posteriors, information criteria,
#' fit summaries, start records, and data. The assignments have one row per row
#' of the data, and the posteriors one row per row of the data and profile.
#'
#' The `simulate()` method draws cluster effects from the standard normal
#' distribution, profiles from transition logits, and indicators of every row.
#' It returns the fitted data with drawn indicators and `true_class`, with the
#' data sets stacked under `sim`. The `predict()` method is not implemented,
#' and [get_viterbi()], [bootstrap_lrt()], [compare_models()],
#' [parameter_inference()], [get_tna()], and [enumerate_classes()] do not
#' accept this fit.
#'
#' ## Integration
#'
#' Integrals use adaptive Gauss-Hermite quadrature, a rule that approximates an
#' integral as a weighted sum over nodes (Liu & Pierce, 1994). The nodes sit at
#' each cluster's integrand mean and scale by its covariance from an initial
#' mode rule (Naylor & Smith, 1982).
#'
#' The software re-places the nodes at every evaluation and keeps all nodes. A
#' cluster whose units are about as likely in either profile has a flat-topped
#' integrand, so the node count follows the data.
#'
#' Fitting starts at `15` nodes per effect and steps through `15, 25, 41, 61`,
#' or `15, 21, 29` for two effects, while the sum of absolute cluster
#' log-likelihood changes exceeds `1e-5`. The software maximizes the model
#' again under each new rule, and `integration_points` in `"fit"` records the
#' kept count.
#'
#' After the last rule, the software compares a rule one step further. If it
#' still changes clusters by more than `1e-5`, the fit warns and `rule_settled`
#' is `FALSE`, while `rule_change` records the last comparison.
#'
#' The quantity `quadrature_change` sums absolute cluster log-likelihood shifts
#' under four extra nodes, with a warning above `0.01`. At the start and end of
#' each search, a grid scan checks for multiple modes.
#'
#' In clusters with more than one mode, the software compares the rule against
#' one over every mode. When the two differ by more than `1e-6`, those clusters
#' use integration over every mode (`multimodal_clusters`) and others keep
#' their rule; a difference above `0.01` warns.
#'
#' ## Starting values
#'
#' The software fits the model without random effects first using [lta()]'s
#' search as the zero-variance baseline. Optimization then maximizes the
#' adaptive log likelihood with quasi-Newton steps and analytic scores from
#' that maximum with loadings of `0.5` (`"baseline"` in `"starts"`).
#'
#' It also optimizes from `n_starts` perturbations of that maximum with
#' loadings of either sign (`"perturbed"`). Finally, it optimizes from half as
#' many starts with larger noise and loadings (`"wide"`).
#'
#' Perturbed and wide starts are screened for `20` iterations before finishing
#' the best of each.
#'
#' ## Convergence
#'
#' A start converges when a Newton step using differenced gradients and
#' curvature of the adaptive log likelihood gains no more than `tol` per unit.
#' That criterion has a floor of `1e-4` for the whole sample.
#'
#' ## Standard errors
#'
#' Standard errors come from observed information via central differences of
#' the score with moving nodes. The option `vcov_type = "robust"` gives a
#' sandwich with cluster scores and the factor `G / (G - 1)` for `G` clusters,
#' while `"opg"` gives the outer product.
#'
#' Both `vcov_type` options need more clusters than parameters. Signs are
#' unidentified, so the software reports the largest loading on a factor's own
#' coefficients as positive.
#'
#' Loadings have no Wald test or p-value because zero is a variance boundary.
#' An effect sits on that boundary when setting its loadings to zero, holding
#' other estimates fixed, stays within the convergence gain of the maximum.
#'
#' On that boundary, the fit warns and reports loadings as zero without
#' standard errors, while parameters, AIC, and BIC still count them. Response
#' probabilities estimated at `0` or `1` also warn and have no standard errors.
#'
#' With two effects and zero variance on the first kind, the second kind's
#' loadings rotate so its first cross-loading is zero and stays fixed, keeping
#' other standard errors. The `"fit"` table gives the likelihood-ratio
#' statistic against the model without random effects.
#'
#' Its p-value uses a `50:50` mixture of `0` and chi-square with `1` degree of
#' freedom (Self & Liang, 1987) for one added loading, and is omitted
#' otherwise.
#'
#' @return
#' [lta()] returns a list containing the parameter estimates (`theta`), log
#' likelihood, row-level profile posteriors, cluster random-effect posteriors
#' and scores, and the tables described above via [get_results()]. Standard
#' methods (`print()`, `summary()`, `plot()`, `coef()`, `vcov()`, `confint()`,
#' `logLik()`, and `nobs()`) apply to the returned object.
#' @references
#' Naylor, J. C., & Smith, A. F. M. (1982). Applications of a method for the
#' efficient computation of posterior distributions. Applied Statistics, 31,
#' 214-225.
#'
#' Altman, R. M. (2007). Mixed hidden Markov models: an extension of the hidden
#' Markov model to the longitudinal data setting. Journal of the American
#' Statistical Association, 102(477), 201-210.
#'
#' Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#' Hancock & K. M. Samuelsen (Eds.), Advances in latent variable mixture models
#' (pp. 27-51). Information Age.
#'
#' Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#' Biometrika, 81(3), 624-629.
#'
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. Journal of the American Statistical Association, 82(398),
#' 605-610.
#' @seealso
#' [lta()], [lta-options] for classes of clusters, [multilevel-random] for the
#' cross-sectional models.
#' @examples
#' \donttest{
#' # Students tested on five occasions, nested in schools: two profiles of the
#' # reading score, the schools differing in the profile their students
#' # start in.
#' fit <- lta(growth_schools, "score", id = "student", n_profiles = 2, time = "wave",
#'            variance_model = "equal", cluster = "school",
#'            random_logits = "initial", n_starts = 1, seed = 1)
#' fit
#' get_results(fit, "random_variances")
#' get_results(fit, "transitions")
#' }
#' @name lta-random-logits
#' @aliases multilpa_random_lta
NULL

utils::globalVariables(c("cluster_rank", "deviation", "deviation_low", "deviation_high",
                         "coefficient"))

#' Names of the tables a transition model with random logits offers
#' @param fit A `multilpa_random_lta` fit.
#' @return A character vector; the first is the primary table.
#' @noRd
.lrl_tables <- function(fit) {
  c("coefficients", "random_effects", "random_variances", "initial", "transitions",
    if (length(fit$continuous)) "profiles", if (length(fit$categorical)) "responses",
    "clusters", "assignments", "posteriors", "information_criteria", "fit", "starts",
    if (!is.null(fit[["data"]])) "data")
}

#' The initial and transition probabilities averaged over the units
#'
#' At given deviations of the logits, or averaged over the normal
#' distribution of the standard effects by a whole Gauss-Hermite rule at the
#' prior (15 nodes per effect; the integrand is bounded and smooth).
#' @param spec The specification.
#' @param parts The unpacked parameters.
#' @param marginal Whether to average over the effects.
#' @return A vector: the initial probabilities, then the transition
#'   probabilities by origin and destination (origin varying slowest).
#' @noRd
.lrl_probabilities <- function(spec, parts, marginal) {
  n_profiles <- spec$n_profiles
  n_free <- n_profiles - 1L
  free <- seq_len(n_free)
  fixed <- spec$initial %*% parts$initial
  moving <- lapply(spec$transition, function(design) design %*% parts$transition)
  moved <- do.call(rbind, lapply(seq_along(moving), function(index) {
    moving[[index]][spec$within[, index + 1L], , drop = FALSE]
  }))
  at <- function(shift) {
    initial <- colMeans(.lrl_softmax(cbind(sweep(fixed, 2L, shift[free], "+"), 0)))
    transition <- unlist(lapply(seq_len(n_profiles), function(k) {
      columns <- (k - 1L) * n_free + free
      logits <- matrix(0, nrow(moved), n_profiles)
      logits[, -k] <- sweep(moved[, columns, drop = FALSE], 2L, shift[n_free + columns], "+")
      colMeans(.lrl_softmax(logits))
    }))
    c(initial, transition)
  }
  if (!marginal) return(at(rep(0, nrow(parts$shift))))
  # A trapezoid sum over seven standard deviations each way, its step one
  # over the largest standard deviation s of a logit (at most a half): the
  # integrand is a logistic of a linear form, analytic in a strip of
  # half-width pi / s, so the error falls as exp(-2 pi^2 / (s h)), about 1e-8
  # here at any s. A Gauss-Hermite rule converges slowly on such near-steps
  # (15 nodes are 1.5e-2 off at s = 6).
  spread <- max(sqrt(rowSums(parts$shift^2)), 1e-8)
  step <- min(0.5, 1 / spread)
  half <- ceiling(7 / step)
  grid <- seq(-half, half) * step
  nodes <- as.matrix(expand.grid(rep(list(grid), ncol(parts$shift))))
  weight <- exp(rowSums(stats::dnorm(nodes, log = TRUE)))
  weight <- weight / sum(weight)
  Reduce(`+`, lapply(seq_len(nrow(nodes)), function(m) {
    weight[m] * at(drop(parts$shift %*% nodes[m, ]))
  }))
}

#' Quantities derived from the packed vector, and their layout
#'
#' The variances and covariances of the random coefficients, the initial and
#' transition probabilities at a deviation of zero and averaged over the
#' effects, the response probabilities and the standard deviations of the
#' continuous indicators.
#' @param fit A `multilpa_random_lta` fit.
#' @return A list with `layout` (one row per quantity: `kind`, `scale` and
#'   its labels) and `transform`, a function of the packed vector.
#' @noRd
.lrl_derived <- function(fit) {
  spec <- fit$spec
  labels <- spec$effects$labels
  profiles <- paste0("profile_", seq_len(spec$n_profiles))
  pairs <- which(lower.tri(diag(nrow(labels)), diag = TRUE), arr.ind = TRUE)
  covariance <- data.frame(
    kind = "covariance", scale = ifelse(pairs[, 1L] == pairs[, 2L], "positive", "real"),
    first = labels$name[pairs[, 2L]], second = labels$name[pairs[, 1L]])
  probability <- function(random_effect) {
    rbind(
      data.frame(kind = "initial", scale = "probability", first = NA_character_,
                 second = profiles, random_effect = random_effect),
      data.frame(kind = "transition", scale = "probability",
                 first = rep(profiles, each = spec$n_profiles),
                 second = rep(profiles, spec$n_profiles), random_effect = random_effect))
  }
  covariance$random_effect <- NA_character_
  blocks <- do.call(rbind, lapply(spec$blocks, function(block) {
    if (identical(block$kind, "categorical")) {
      do.call(rbind, lapply(block$items, function(item) {
        levels <- block$levels[[item]]
        data.frame(kind = "response", scale = "probability", first = item,
                   second = sprintf("%s\r%s", rep(profiles, length(levels)),
                                    rep(levels, each = spec$n_profiles)),
                   random_effect = NA_character_)
      }))
    } else {
      data.frame(kind = "sd", scale = "positive",
                 first = rep(block$items, each = spec$n_profiles),
                 second = rep(profiles, length(block$items)), random_effect = NA_character_)
    }
  }))
  transform <- function(theta) {
    parts <- .lrl_unpack(spec, theta)
    implied <- tcrossprod(parts$loadings)
    c(implied[pairs],
      .lrl_probabilities(spec, parts, FALSE), .lrl_probabilities(spec, parts, TRUE),
      unlist(lapply(seq_along(spec$blocks), function(b) {
        block <- spec$blocks[[b]]
        if (identical(block$kind, "categorical")) {
          unlist(lapply(block$log_probabilities(parts$blocks[[b]]),
                        function(table) as.vector(exp(table))))
        } else as.vector(exp(parts$blocks[[b]][block$sd_index]))
      })))
  }
  list(layout = rbind(covariance, probability("mean"), probability("marginal"), blocks),
       transform = transform)
}

#' Whether a fit has a Wald covariance
#' @noRd
.lrl_has_covariance <- function(fit) isTRUE(fit$converged) && !is.null(fit$information)

#' Estimates, standard errors and intervals of parameters and derived
#' quantities
#'
#' A fit that did not converge has no standard errors; a held coordinate has
#' none, and neither has a quantity that depends on it. A loading carries no
#' Wald statistic or p-value: zero is the boundary of a variance.
#' @param fit A `multilpa_random_lta` fit.
#' @param level Confidence level.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A list with `coefficients` and `derived`.
#' @noRd
.lrl_wald <- function(fit, level, vcov_type) {
  theta <- fit$theta
  available <- .lrl_has_covariance(fit)
  covariance <- if (available) .lrl_covariance(fit, vcov_type)
  standard_error <- if (available) sqrt(pmax(diag(covariance), 0)) else
    rep(NA_real_, length(theta))
  derived <- .lrl_derived(fit)
  values <- derived$transform(theta)
  derived_error <- rep(NA_real_, length(values))
  if (available) {
    jacobian <- .inference_numeric_jacobian(derived$transform, unname(theta),
                                            scale = standard_error)
    held <- is.na(standard_error)
    known <- covariance
    known[is.na(known)] <- 0
    derived_error <- .inference_delta_se(jacobian, known)
    # A quantity that moves with a held coordinate has no standard error; a
    # variance of a held effect is zero whatever its loading's derivative.
    derived_error[rowSums(abs(jacobian[, held, drop = FALSE])) > 1e-3] <- NA_real_
    derived_error[derived$layout$kind == "covariance" & length(fit$held_effects) > 0L &
                    abs(values) < 1e-10] <- NA_real_
  }
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  coefficients <- wald(theta, standard_error, rep("real", length(theta)))
  coefficients[fit$spec$index$loadings, c("statistic", "p_value")] <- NA_real_
  list(coefficients = coefficients,
       derived = cbind(derived$layout, wald(values, derived_error, derived$layout$scale)))
}

#' The likelihood-ratio comparison with the model without random effects
#'
#' As `.mlr_variance_test()`: twice the gain over the higher of the two
#' values the fit has of the model without random effects; the p-value is
#' the 50:50 mixture of zero and a chi-square with one degree of freedom
#' (Self & Liang, 1987) when one loading is added, and not given otherwise.
#' @param fit A `multilpa_random_lta` fit.
#' @return A list with `statistic`, `df` and `p_value`.
#' @noRd
.lrl_variance_test <- function(fit) {
  null <- max(fit$baseline$log_likelihood, fit$null_log_likelihood)
  statistic <- max(2 * (fit$log_likelihood - null), 0)
  df <- length(fit$spec$index$loadings)
  list(statistic = statistic, df = df,
       p_value = if (df == 1L) stats::pchisq(statistic, 1, lower.tail = FALSE) / 2 else
         NA_real_)
}

#' One table of a transition model with random logits
#' @param fit A `multilpa_random_lta` fit.
#' @param what A table name.
#' @param level Confidence level.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @return A data frame.
#' @noRd
.lrl_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  spec <- fit$spec
  measured <- c("estimate", "standard_error", "conf_low", "conf_high")
  inferred <- c("coefficients", "random_effects", "random_variances", "initial",
                "transitions", "profiles", "responses")
  inference <- if (what %in% inferred) .lrl_wald(fit, level, vcov_type)
  derived <- function(kind) {
    inference$derived[inference$derived$kind %in% kind, , drop = FALSE]
  }
  block_of <- rep(c(vapply(spec$blocks, `[[`, character(1), "kind"), "logit", "loading"),
                  c(lengths(spec$index$blocks), length(spec$index$logits),
                    length(spec$index$loadings)))
  profile_names <- paste0("profile_", seq_len(spec$n_profiles))
  out <- switch(what,
    coefficients = cbind(data.frame(parameter = names(fit$theta), block = block_of),
                         inference$coefficients),
    random_effects = {
      labels <- spec$effects$labels[spec$loading_at[, 1L], , drop = FALSE]
      cbind(data.frame(effect = labels$effect, from = labels$from, to = labels$to,
                       standard_effect = spec$loading_at[, 2L]),
            stats::setNames(inference$coefficients[spec$index$loadings, measured],
                            c("loading", "standard_error", "conf_low", "conf_high")))
    },
    random_variances = {
      rows <- derived("covariance")
      implied <- tcrossprod(.lrl_unpack(spec, fit$theta)$loadings)
      dimnames(implied) <- list(spec$effects$labels$name, spec$effects$labels$name)
      spread <- sqrt(diag(implied))
      product <- spread[rows$first] * spread[rows$second]
      # No correlation is defined where either coefficient has no variance.
      correlation <- ifelse(product > 0, implied[cbind(rows$first, rows$second)] / product,
                            NA_real_)
      data.frame(coefficient = rows$first, with = rows$second,
                 parameter = ifelse(rows$first == rows$second, "variance", "covariance"),
                 rows[measured], correlation = unname(correlation))
    },
    initial = {
      rows <- derived("initial")
      data.frame(profile = rows$second, random_effect = rows$random_effect,
                 probability = rows$estimate, rows[measured[-1L]])
    },
    transitions = {
      rows <- derived("transition")
      data.frame(from = rows$first, to = rows$second, random_effect = rows$random_effect,
                 probability = rows$estimate, rows[measured[-1L]])
    },
    responses = {
      rows <- derived("response")
      parts <- strsplit(rows$second, "\r", fixed = TRUE)
      data.frame(indicator = rows$first, profile = vapply(parts, `[[`, character(1), 1L),
                 category = vapply(parts, `[[`, character(1), 2L),
                 probability = rows$estimate, rows[measured[-1L]])
    },
    profiles = {
      block <- spec$blocks[[which(vapply(spec$blocks, `[[`, character(1), "kind") ==
                                    "gaussian")]]
      at <- spec$index$blocks[[which(vapply(spec$blocks, `[[`, character(1), "kind") ==
                                       "gaussian")]]
      means <- inference$coefficients[at[as.vector(block$mean_index)], , drop = FALSE]
      spreads <- derived("sd")
      data.frame(indicator = rep(block$items, each = spec$n_profiles),
                 profile = rep(profile_names, length(block$items)),
                 mean = means$estimate, mean_standard_error = means$standard_error,
                 mean_conf_low = means$conf_low, mean_conf_high = means$conf_high,
                 standard_deviation = spreads$estimate,
                 standard_deviation_error = spreads$standard_error)
    },
    clusters = {
      loadings <- .lrl_unpack(spec, fit$theta)$loadings
      q <- spec$n_random
      mean <- fit$random_mean
      spread <- fit$random_sd
      second <- spread^2
      deviation <- mean %*% t(loadings)
      cross <- if (q == 2L) fit$random_cross - mean[, 1L] * mean[, 2L] else 0
      deviation_sd <- sqrt(pmax(second %*% t(loadings^2) +
        (if (q == 2L) 2 * outer(cross, loadings[, 1L] * loadings[, 2L]) else 0), 0))
      colnames(mean) <- sprintf("effect_%d", seq_len(q))
      colnames(spread) <- sprintf("effect_%d_sd", seq_len(q))
      colnames(deviation) <- spec$effects$labels$name
      colnames(deviation_sd) <- sprintf("%s_sd", spec$effects$labels$name)
      data.frame(stats::setNames(list(fit$cluster_ids), fit$cluster),
                 n_units = fit$cluster_sizes, mean, spread, deviation, deviation_sd,
                 log_likelihood = fit$cluster_log_likelihood, check.names = FALSE)
    },
    assignments = {
      posterior <- fit$subject_posteriors
      colnames(posterior) <- paste0("posterior_", profile_names)
      data <- .latents_unmark_data(.latents_fit_data(fit))
      cbind(if (!is.null(data)) data,
            data.frame(profile = fit$subject_profiles, posterior))
    },
    posteriors = {
      data.frame(row = rep(seq_len(spec$n_rows), spec$n_profiles),
                 profile = rep(profile_names, each = spec$n_rows),
                 posterior = as.vector(fit$subject_posteriors))
    },
    information_criteria = data.frame(
      log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
      aic = fit$aic, bic = fit$bic, sabic = fit$sabic, bic_clusters = fit$bic_clusters),
    fit = {
      test <- .lrl_variance_test(fit)
      data.frame(
        n_profiles = spec$n_profiles,
        random_logits = paste(fit$random_logits, collapse = ", "),
        log_likelihood = fit$log_likelihood, n_parameters = fit$n_parameters,
        aic = fit$aic, bic = fit$bic, sabic = fit$sabic, bic_clusters = fit$bic_clusters,
        n_units = fit$n_groups, n_clusters = fit$n_clusters,
        n_observations = fit$n_informative, converged = fit$converged,
        boundary = fit$boundary, n_best_replicated = fit$n_best_replicated,
        integration_points = spec$integration_points,
        quadrature_change = fit$quadrature_change,
        rule_settled = fit$rule_settled %||% NA, rule_change = fit$rule_change %||% NA_real_,
        multimodal_clusters = fit$n_multimodal, multimodal_change = fit$mode_change,
        baseline_log_likelihood = fit$baseline$log_likelihood,
        lr_statistic = test$statistic, lr_df = test$df, lr_p_value = test$p_value)
    },
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
  row.names(out) <- NULL
  out
}

#' @noRd
#' @export
get_results.multilpa_random_lta <- function(x, what = "coefficients", level = 0.95,
                                            vcov_type = c("observed", "robust", "opg"),
                                            ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .lrl_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.lrl_tables(x), function(name) {
      .lrl_table(x, name, level, vcov_type)
    }), .lrl_tables(x)))
  }
  .lrl_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.multilpa_random_lta <- function(x, row.names = NULL, optional = FALSE,
                                              what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.multilpa_random_lta(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' A model's name in words
#' @param x A `multilpa_random_lta` fit or its summary's header.
#' @return A single string.
#' @noRd
.lrl_model_name <- function(x) {
  sprintf(paste("Latent transition model with normal random effects of the clusters",
                "on the %s logits: %d profiles, %d occasions"),
          paste(x$random_logits, collapse = " and "), x$n_profiles, x$n_occasions)
}

#' The header fields a print or summary needs
#' @noRd
.lrl_header <- function(x) {
  x[c("random_logits", "n_profiles", "n_occasions", "n_groups", "n_clusters",
      "n_parameters", "log_likelihood", "aic", "bic", "bic_clusters", "converged",
      "boundary", "n_best_replicated", "quadrature_change")] |>
    c(list(integration_points = x$spec$integration_points,
           baseline_log_likelihood = x$baseline$log_likelihood))
}

#' @noRd
#' @export
print.multilpa_random_lta <- function(x, ...) {
  cat(.lrl_model_name(x), "\n", sep = "")
  cat(sprintf(paste0(
    "%d units in %d clusters; log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s; %d adaptive quadrature points per random effect; ",
    "without random effects the log-likelihood is %.3f\n"),
    x$n_groups, x$n_clusters, x$log_likelihood, x$n_parameters, x$bic,
    if (isTRUE(x$converged)) "yes" else "no", x$spec$integration_points,
    x$baseline$log_likelihood))
  variances <- diag(tcrossprod(.lrl_unpack(x$spec, x$theta)$loadings))
  cat("Random-effect variances:",
      paste(sprintf("%s %.3f", x$spec$effects$labels$name, variances), collapse = "; "),
      "\n")
  cat("Tables: get_results(x, \"random_effects\"), \"random_variances\",",
      "\"transitions\", \"clusters\", ...; summary(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.multilpa_random_lta <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "This fit's summary takes `level` and `vcov_type`.")
  structure(c(.lrl_header(object), list(
    tables = do.call(get_results.multilpa_random_lta, c(list(object, "all"), extra)))),
    class = "summary_multilpa_random_lta")
}

#' @noRd
#' @export
print.summary_multilpa_random_lta <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  cat(.lrl_model_name(x), "\n", sep = "")
  cat(sprintf(paste0("Units: %d in %d clusters; parameters: %d; converged: %s; ",
                     "quadrature points: %d\n"),
              x$n_groups, x$n_clusters, x$n_parameters, x$converged, x$integration_points))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f; BIC (units): %.3f; BIC (clusters): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_clusters))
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
get_results.summary_multilpa_random_lta <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional As in the generic.
#' @export
as.data.frame.summary_multilpa_random_lta <- function(x, row.names = NULL,
                                                      optional = FALSE, what = NULL, ...) {
  result <- .latents_unrounded(get_results.summary_multilpa_random_lta(x, what = what, ...))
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
coef.multilpa_random_lta <- function(object, ...) object$theta

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.multilpa_random_lta <- function(object, type = c("observed", "robust", "opg"), ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  type <- .latents_match_formal(type)
  if (!isTRUE(object$converged)) {
    stop(errorCondition(paste(
      "This fit did not converge: its estimates are not at a maximum, so the",
      "information there is not the covariance of an estimator. Refit with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  if (is.null(object$information)) {
    stop(errorCondition(paste(
      "The observed information of this fit is not positive definite; it has",
      "no covariance of the estimates."),
      class = "latents_singular_information", call = NULL))
  }
  .lrl_covariance(object, type)
}

#' @noRd
#' @export
logLik.multilpa_random_lta <- function(object, ...) {
  # The units are counted, as in the other transition fits and as Mplus's
  # BIC does: stats::BIC() is then the fit's `bic`.
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_groups,
            class = "logLik")
}

#' @noRd
#' @export
nobs.multilpa_random_lta <- function(object, ...) object$n_groups

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @param level Confidence level.
#' @export
confint.multilpa_random_lta <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the observed information; for another covariance, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  out <- .lrl_table(object, "coefficients", level)[c("parameter", "estimate", "conf_low",
                                                     "conf_high")]
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, out$parameter), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
predict.multilpa_random_lta <- function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for a transition model with random effects",
    "of the clusters (`random_logits`): a new unit's profiles depend on its",
    "cluster's effect. The fitted rows' posteriors are",
    "get_results(x, \"posteriors\") and the clusters' effects",
    "get_results(x, \"clusters\")."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' @noRd
#' @export
plot.multilpa_random_lta <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  clusters <- .lrl_table(x, "clusters")
  names <- x$spec$effects$labels$name
  frame <- do.call(rbind, lapply(names, function(name) {
    value <- clusters[[name]]
    spread <- clusters[[paste0(name, "_sd")]]
    data.frame(coefficient = name, cluster_rank = rank(value, ties.method = "first"),
               deviation = value, deviation_low = value - stats::qnorm(0.975) * spread,
               deviation_high = value + stats::qnorm(0.975) * spread)
  }))
  frame$coefficient <- factor(frame$coefficient, levels = names)
  ggplot2::ggplot(frame, ggplot2::aes(x = cluster_rank, y = deviation,
                                      colour = coefficient, shape = coefficient)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = deviation_low, ymax = deviation_high),
                            alpha = 0.5) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(ggplot2::vars(coefficient), scales = "free_y", ncol = 1L) +
    ggplot2::scale_colour_manual(values = rep_len(.gg_class_palette, length(names))) +
    ggplot2::scale_shape_manual(values = rep_len(c(16L, 17L, 15L, 18L, 3L, 4L),
                                                 length(names))) +
    .gg_theme() +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(x = "Cluster, ordered by its deviation",
                  y = "Posterior mean and 95% interval of the logit's deviation") +
    .gg_titles(main, subtitle, "Random effects of the clusters", .lrl_model_name(x), NULL)
}
