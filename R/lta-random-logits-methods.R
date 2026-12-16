# Tables and methods of a transition model with random logits of clusters
# (`multilpa_random_lta`, R/lta-random-logits.R).

#' Latent transition models with random effects of clusters
#'
#' A two-level latent transition model in which the clusters of the units
#' differ by normally distributed random effects on the logits of the
#' initial profile and of the transitions (Asparouhov & Muthen, 2008; Mplus
#' User's Guide example 10.12; a mixed hidden Markov model, Altman, 2007):
#' [lta()] with `cluster` and `random_logits`. The alternative with classes
#' of clusters in place of a normal effect is `n_group_classes` with
#' `cluster` (see [lta-options]).
#'
#' @details
#' Unit \eqn{i} of cluster \eqn{j} starts in profile \eqn{s} and moves from
#' \eqn{k} to \eqn{l} with the multinomial logits of [lta()], the last
#' profile and staying the references, each with a deviation of the cluster:
#' \deqn{\eta^{0}_{ijs} = x_{ij}'b^{0}_{s} + d^{0}_{js}, \qquad
#'   \eta_{ijtkl} = x_{ijt}'b_{kl} + d_{jkl}, \qquad d_j = G \Lambda z_j, \quad
#'   z_j \sim N(0, I).}{eta0_ijs = x_ij' b0_s + d0_js, eta_ijtkl = x_ijt' b_kl +
#'   d_jkl, d_j = G Lambda z_j, z_j ~ N(0, I).}
#' `random_logits` names the random coefficients, the rows of \eqn{\Lambda}:
#' * `"initial"`: one per initial logit;
#' * `"transition"`: one per move \eqn{k \to l};
#' * `"destination"`: one per profile but the last, \eqn{g_{jl}}, which moves
#'   the log odds of destination \eqn{l} against the last profile from every
#'   origin, so the move \eqn{k \to l} by \eqn{g_{jl} - g_{jk}} (Mplus's
#'   random intercept of `c2#l`; it goes with `"destination"` rows of
#'   `constraints` for the covariates, see [lta-options]).
#'
#' One kind has one standard normal effect \eqn{z_j} with a loading per
#' coefficient: a coefficient's variance is its squared loading, and two
#' coefficients correlate perfectly (Mplus's `f BY`, Latent GOLD's group-level
#' continuous factor). With two profiles `"initial"` or `"destination"` is a
#' random intercept with a variance. `"initial"` with one of the other two
#' has two effects: the initial coefficients load on the first, the
#' transition coefficients on both, so the two kinds have their variances
#' and a covariance (with two profiles and `"destination"`: the variances of
#' the two random intercepts and their covariance, Mplus's `c1#1; c2#1;
#' c2#1 ON c1#1` on the between level). Covariates of the clusters enter as
#' `initial_covariates` and `transition_covariates`, constant within a
#' cluster. The transitions are homogeneous and of first order, the
#' measurement invariant, the indicators categorical or continuous with
#' diagonal covariances; `missing = "fiml"` applies.
#'
#' A cluster's likelihood is the integral over \eqn{z} of the product of its
#' units' transition likelihoods, so the units of a cluster are dependent
#' and the clusters are the independent units.
#'
#' @section Estimation:
#' The integral is taken by adaptive Gauss-Hermite quadrature (Liu & Pierce,
#' 1994): each cluster's product rule is placed at the mean of the cluster's
#' integrand and spread by its covariance (Naylor & Smith, 1982), which a
#' first rule at the integrand's mode gives; it is placed afresh at every
#' evaluation and every node is kept. A cluster whose units are about as
#' likely in either profile has an integrand with a flat top, so the number
#' of nodes follows the data: a fit starts with 15 per effect, and while the
#' next rule of 15, 25, 41, 61 (two effects: 15, 21, 29) changes the
#' clusters' log likelihoods at the estimates by more than 1e-5 (summed in
#' absolute value, so that errors of opposite sign do not cancel), the model
#' is maximized again under it (`integration_points` in `"fit"`). After the
#' last rule one as far above it as the last step is compared; if that still
#' moves the clusters by more than 1e-5 the fit warns and reports
#' `rule_settled = FALSE` (`rule_change` is the last comparison).
#' `quadrature_change` is the change under four more nodes than the rule
#' kept, summed over clusters in absolute value, warned of above 0.01. At the
#' start and the end of every search the rule is also compared with one over
#' every mode found by a scan of the integrand on a fixed grid, in the
#' clusters where the scan finds more than one mode; when they differ by more
#' than 1e-6 those clusters are integrated over every mode, the others
#' keeping their rule (`multimodal_clusters` in `"fit"`), and when by more
#' than 0.01 the fit warns.
#'
#' The model without random effects is fitted first by [lta()]'s own search
#' (`n_starts`, `search`, `seed`); it is the model at variances of zero. The
#' adaptive log likelihood is then maximized by quasi-Newton steps with
#' analytic scores from that maximum with loadings of 0.5 (`"baseline"` in
#' `"starts"`), `n_starts` perturbations of it with loadings of either sign
#' (`"perturbed"`) and half as many with larger noise and loadings
#' (`"wide"`); the perturbed and wide starts are screened for 20 iterations
#' and the best of each finished. A start has converged when a Newton step
#' with the differenced gradient and curvature of the adaptive log
#' likelihood would gain no more than `tol` per unit (at least 1e-4).
#'
#' Standard errors are from the observed information (central differences
#' of the score, the nodes following the point); `vcov_type = "robust"`
#' gives the sandwich with the clusters' scores and the factor
#' \eqn{G / (G - 1)}, `"opg"` the outer product. The sign of an effect is not
#' identified: its largest loading on its own kind of coefficient is
#' reported positive. A loading has no Wald statistic or p-value, since zero
#' is the boundary of a variance. An effect is on that boundary when the log
#' likelihood with its loadings at zero, the other estimates as they are, is
#' within the convergence gain of the maximum: the fit warns
#' (`latents_random_boundary`), the loadings are reported as zero without
#' standard errors, and the parameters, AIC and BIC still count them. With
#' two effects the first kind of coefficient has no variance when its own
#' loadings can be set to zero in the same sense; the second kind's loadings
#' are then rotated so that its first cross-loading is zero, and that
#' cross-loading is held with them (it only fixed the rotation), the other
#' parameters keeping their standard errors.
#' `"fit"` gives the likelihood-ratio statistic against the model without
#' random effects; its p-value is the 50:50 mixture of zero and a chi-square
#' with one degree of freedom (Self & Liang, 1987) when one loading is
#' added, and is not given otherwise.
#'
#' @section Tables:
#' [get_results()] (`as.data.frame()` gives `"coefficients"`):
#' * `"coefficients"`: one row per parameter (`parameter`, `block`) with
#'   `estimate`, `standard_error`, `statistic`, `p_value`, `conf_low`,
#'   `conf_high`: the logits of the response categories against the first,
#'   the means and log standard deviations, the logit coefficients and the
#'   loadings.
#' * `"random_effects"`: one row per loading: the random coefficient
#'   (`effect`, `from`, `to`), the standard normal effect it loads on and
#'   the loading with its standard error and interval.
#' * `"random_variances"`: one row per random coefficient and per pair of
#'   them: the variance or covariance of the clusters' deviations, the
#'   pair's `correlation`, delta-method standard errors, a variance's
#'   interval on the log scale.
#' * `"initial"` and `"transitions"`: the initial and transition
#'   probabilities averaged over the units (and their moves), in two rows per
#'   probability: `random_effect = "mean"` at a deviation of zero, and
#'   `"marginal"` averaged over the clusters' normal distribution; with
#'   delta-method standard errors.
#' * `"clusters"`: one row per cluster: its units, the posterior mean and
#'   standard deviation of each standard normal effect and of each random
#'   coefficient's deviation, and the cluster's log likelihood.
#' * `"profiles"` (continuous indicators), `"responses"` (categorical ones),
#'   `"assignments"` and `"posteriors"` (one row per row of the data),
#'   `"information_criteria"`, `"fit"`, `"starts"` and `"data"`.
#'
#' `print()`, `summary()`, `plot()` (each cluster's deviations with their
#' posterior intervals), `coef()`, `vcov()`, `confint()`, `logLik()` and
#' `nobs()` apply. `bic` counts the units, as Mplus does; `bic_clusters` the
#' clusters. `predict()` and `simulate()` are not implemented
#' (`latents_unsupported_prediction`, `latents_unsupported_simulation`), and
#' the verbs written for the other transition fits ([get_viterbi()],
#' [bootstrap_lrt()], [compare_models()], [parameter_inference()],
#' [get_tna()], [monte_carlo()]) refuse this one (`latents_not_a_fit`,
#' `latents_bad_argument`), as does [enumerate_classes()].
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` for a `random_logits` other than the kinds
#' above, a missing `cluster`, or an option the model does not take (group
#' classes, `known_class`, `random_intercept`, continuous time, transitions
#' by occasion, second order, stayers, weights, ordinal, count or censored
#' indicators, full covariances, `group_covariates`, `direct_effects`, a
#' `constraints` table of probabilities); `latents_bad_data` for a cluster
#' that changes within a unit; `latents_not_identified` when every cluster
#' is one unit; `latents_too_few_groups` for no more clusters than loadings
#' and the logits they move, or a robust covariance with no more clusters
#' than parameters; `latents_no_converge` from `vcov()` of a fit that did not
#' converge, and `latents_singular_information` from `vcov()` of one whose
#' information is singular. Warnings: `latents_no_converge`, `latents_random_boundary`,
#' `latents_boundary` (response probabilities at 0 or 1),
#' `latents_quadrature_inaccurate` (four more nodes change the clusters' log
#' likelihoods by more than 0.01 in all, or the ladder of rules ended
#' unsettled), `latents_quadrature_multimodal` and
#' `latents_singular_information`. The model without random effects is
#' fitted first with one core whatever `cores` is; its own warnings come
#' with "In the model without random effects:" before them.
#'
#' @return [lta()] returns an object of class `multilpa_random_lta`: a list
#'   with the estimates (`theta`), the log likelihood, the rows' profile
#'   posteriors, the clusters' random-effect posteriors and scores, and the
#'   tables above through [get_results()].
#'
#' @references Naylor, J. C., & Smith, A. F. M. (1982). Applications of a
#'   method for the efficient computation of posterior distributions.
#'   Applied Statistics, 31, 214-225.
#'
#' Altman, R. M. (2007). Mixed hidden Markov models: an extension of the
#' hidden Markov model to the longitudinal data setting. Journal of the
#' American Statistical Association, 102(477), 201-210.
#'
#' Asparouhov, T., & Muthen, B. (2008). Multilevel mixture models. In G. R.
#' Hancock & K. M. Samuelsen (Eds.), Advances in latent variable mixture
#' models (pp. 27-51). Information Age.
#'
#' Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#' Biometrika, 81(3), 624-629.
#'
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. Journal of the American Statistical Association, 82(398),
#' 605-610.
#'
#' @seealso [lta()], [lta-options] for classes of clusters,
#'   [multilevel-random] for the cross-sectional models.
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
simulate.multilpa_random_lta <- function(object, nsim = 1, seed = NULL, ...) {
  stop(errorCondition(paste(
    "simulate() is not implemented for a transition model with random effects",
    "of the clusters (`random_logits`)."),
    class = "latents_unsupported_simulation", call = NULL))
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
