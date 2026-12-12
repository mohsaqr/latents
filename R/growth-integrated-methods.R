# Tables, printing and accessors of growth mixtures with numerically
# integrated random effects (class `latents_growth_integrated`; the engine is
# R/growth-integrated.R).

#' Growth mixtures of binary, ordinal, count and censored outcomes
#'
#' `mixture_regression()` with `random` and a `family` other than
#' `"gaussian"` fits a growth mixture model whose random effects are
#' integrated numerically: Mplus's `ALGORITHM = INTEGRATION` growth mixtures
#' of a categorical, count or censored outcome (User's Guide examples 8.3 to
#' 8.5).
#'
#' Within class \eqn{k}, the outcomes of person \eqn{i} follow the class's
#' regression of the chosen family, with linear predictor
#' \deqn{\eta_{ijk} = x_{ij}'\beta_k + c_{ij}'\beta_c + z_{ij}'b_i, \quad
#'   b_i \sim N(0, G_k),}{eta_ijk = x_ij' beta_k + c_ij' beta_c + z_ij' b_i,
#'   b_i ~ N(0, G_k),}
#' with `z` the design of `random` (one to three random effects, such as an
#' intercept and a slope) and \eqn{c} the `common` terms. The class density
#' of a person is the integral over \eqn{b_i} of the product of the row
#' densities: the logit or probit (`"binomial"`), the cumulative logit or
#' probit (`"ordinal"`), Poisson, negative binomial, zero-inflated Poisson
#' or negative binomial, or the censored normal (Tobit) density of the
#' families of [mixture_regression()].
#'
#' @section Estimation:
#' The integral is taken by adaptive Gauss-Hermite quadrature (Pinheiro and
#' Bates, 1995): each person's product rule of `integration_points` nodes per
#' random effect is centred at the mode of its posterior in each class and
#' spread by the inverse curvature there. The defaults are 15 points for one
#' random effect (as Mplus), 11 for two and 7 for three. The log likelihood is
#' maximized by quasi-Newton steps with the nodes held fixed and an analytic
#' score, the nodes re-placed between rounds until the log likelihood changes
#' by no more than `tol` per observation (so the estimates are the fixed point
#' of the rounds, which approaches the maximum of the adaptive rule as the
#' points grow). With the nodes held fixed, one point (the Laplace
#' approximation) would leave the scale of the random effects free and two do
#' not settle: `integration_points` is from 3 to 50.
#' `get_results(fit, "fit")` reports the
#' change of the log likelihood under a rule of four more points per random
#' effect (`quadrature_change`); a change well below the differences being
#' compared means the integration is accurate enough. The starts are the
#' maxima of the latent class growth model of the same family (the fit without
#' `random`) over `n_starts` random and informed partitions, each given a
#' small random-effect covariance. `ceiling(n_starts / 4)` starts are refined:
#' the best distinct maxima and, when there are fewer of them, random
#' perturbations of them (class coefficients, class intercepts of the
#' membership model and the random-effect scale), as Mplus perturbs its
#' starting values; the highest log likelihood is reported
#' (`get_results(fit, "starts")`, one row per start; `perturbed_from` names
#' the start a perturbed one came from). Standard errors come from the observed
#' information (numerical derivatives of the analytic score) or, with
#' `vcov_type = "robust"`, the sandwich with the persons' scores.
#'
#' With `variance = "occasion"` (or `"occasion_by_class"`) a censored outcome
#' has one residual variance per occasion and a negative-binomial one a
#' dispersion per occasion, shared by the classes (or per class), as Mplus
#' estimates them; they are in `get_results(fit, "residual_variances")`. With
#' `thresholds = "equal"` an ordinal outcome's thresholds are shared and the
#' classes differ in level, the first class's zero, Mplus's parameterization
#' of a categorical growth mixture. The random-effect covariance is one per
#' class (`random_covariance = "varying"`) or shared (`"equal"`, Mplus's
#' default), with or without covariances (`random_diagonal`).
#'
#' Not covered here (they need the Gaussian family and are refused with
#' `latents_bad_argument`): `cluster`, `known_class`, `residual_correlation`,
#' `constraints` and `random_covariance = "proportional"`; sampling `weights`
#' are refused with `latents_unsupported_weights`, and more than three random
#' effects, or `family = "nominal"`, with `latents_bad_argument`.
#'
#' @section Tables:
#' `get_results()` (`as.data.frame()` gives `"coefficients"`) returns one
#' tidy data frame per name: `"coefficients"`, one row per class
#' (`"common"` for shared terms) and term, with the thresholds
#' (`"threshold:0|1"`), dispersions, residual standard deviations and
#' inflation logits (`"inflation:(Intercept)"`, `"inflation:<covariate>"`) as
#' rows of their own (`parameter` names the kind), and `estimate`,
#' `std_error`, `statistic`, `p_value`, `conf_low`, `conf_high`; `"random"`,
#' the variances, standard deviations, covariances and correlations of the
#' random effects (intervals on the log scale, or Fisher's z for a
#' correlation); `"classes"`, `"membership"`, `"fit"`, `"assignments"` (one
#' row per person, with every class posterior), `"random_effects"` (each
#' person's posterior mean of \eqn{b_i} in its most likely class),
#' `"trajectories"` (each class's linear predictor at \eqn{b = 0} over the
#' time variable, with its interval, and the response there: probability,
#' expected category scored 1 to C, expected count of the count part, or
#' latent mean), `"starts"` and, with occasion variances,
#' `"residual_variances"`. `print()`, `summary()`, `plot()` (the class
#' trajectories), `coef()`, `vcov()`, `confint()`, `logLik()` and `nobs()`
#' (persons) apply.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` as above; `latents_no_valid_start` when
#' every start degenerates. Warnings: `latents_unconverged` when the reported
#' start did not converge; `latents_random_boundary` when a random-effect
#' standard deviation, a variance or a dispersion is on its lower bound
#' (it then has no standard error).
#'
#' @references
#' Muthen, B., & Shedden, K. (1999). Finite mixture modeling with mixture
#' outcomes using the EM algorithm. Biometrics, 55(2), 463-469.
#'
#' Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#' log-likelihood function in the nonlinear mixed-effects model. Journal of
#' Computational and Graphical Statistics, 4(1), 12-35.
#'
#' Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of extended
#' mixed models using latent classes and latent processes: The R package
#' lcmm. Journal of Statistical Software, 78(2), 1-56.
#'
#' @seealso [mixture_regression()] for the arguments; the Gaussian growth
#'   mixture integrates its random effects in closed form.
#' @examples
#' \donttest{
#' passed <- transform(growth_scores, passed = as.integer(score >= 50))
#' fit <- mixture_regression(passed ~ wave, data = passed, n_classes = 2,
#'                           family = "binomial", id = "student",
#'                           class_level = "group", random = "intercept",
#'                           n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "random")
#' }
#' @name growth-integration
NULL

utils::globalVariables(c("trajectory_time", "response", "class_label"))

#' Every reported quantity of an integrated growth mixture
#'
#' One row per quantity on the scale it is reported on: coefficients and
#' logits as estimated, thresholds as thresholds (not their log gaps),
#' dispersions, residual variances and random-effect variances and
#' covariances on their natural scales. `value(theta)` recomputes the
#' estimates at a packed vector, for the delta method.
#' @param x The fit.
#' @return A list with `table` (columns `block`, `class`, `term`, `parameter`)
#'   and `value`, a function of the packed vector.
#' @noRd
.gi_natural <- function(x) {
  spec <- x$spec
  params <- x$params
  classes <- paste0("class_", seq_len(spec$n_classes))
  theta <- .gi_pack(spec, params)
  names_theta <- names(theta)
  parts <- strsplit(names_theta, ".", fixed = TRUE)
  head_of <- vapply(parts, `[`, character(1), 1L)
  owner_of <- vapply(parts, `[`, character(1), 2L)
  rest_of <- vapply(parts, function(p) paste(p[-(1:2)], collapse = "."), character(1))
  rows <- list()
  add <- function(block, class, term, parameter) {
    rows[[length(rows) + 1L]] <<- data.frame(block = block, class = class, term = term,
                                             parameter = parameter,
                                             stringsAsFactors = FALSE)
  }
  coefficient <- head_of == "coefficient"
  add("coefficients", ifelse(owner_of[coefficient] == "common", "common",
                             owner_of[coefficient]), rest_of[coefficient], "coefficient")
  shared_thresholds <- identical(spec$family, "ordinal") && .ordinal_shared(spec)
  if (identical(spec$family, "ordinal")) {
    labels <- rownames(params$thresholds) %||%
      sprintf("%d", seq_len(nrow(params$thresholds)))
    owners <- if (shared_thresholds) "common" else classes
    add("coefficients", rep(owners, each = length(labels)),
        rep(paste0("threshold:", labels), length(owners)), "threshold")
  }
  dispersion <- head_of %in% c("log_dispersion", "log_sigma") &
    !grepl("occasion_", names_theta, fixed = TRUE)
  if (any(dispersion)) {
    add("coefficients", ifelse(owner_of[dispersion] == "all", "common", owner_of[dispersion]),
        if (.mixture_normal(spec$family)) "residual_sd" else "dispersion",
        if (.mixture_normal(spec$family)) "residual_sd" else "dispersion")
  }
  inflation <- head_of == "logit_inflation"
  if (any(inflation)) {
    add("coefficients", ifelse(owner_of[inflation] %in% c("all", "common"), "common",
                               owner_of[inflation]),
        ifelse(rest_of[inflation] == "", "inflation:(Intercept)",
               paste0("inflation:", rest_of[inflation])), "inflation_logit")
  }
  if (.growth_is_occasion(spec)) {
    occasion_classes <- if (identical(spec$variance, "occasion")) "common" else classes
    add("residual_variances", rep(occasion_classes, each = length(spec$occasion_levels)),
        rep(as.character(seq_along(spec$occasion_levels)), length(occasion_classes)),
        if (.mixture_normal(spec$family)) "variance" else "dispersion")
  }
  terms <- colnames(spec$random_design)
  owners <- if (identical(spec$random_covariance, "equal")) "common" else classes
  pairs <- which(lower.tri(diag(length(terms))), arr.ind = TRUE)
  invisible(lapply(owners, function(owner) {
    add("random", owner, terms, "Variance")
    add("random", owner, terms, "SD")
    if (nrow(pairs) > 0L && !isTRUE(spec$random_diagonal)) {
      add("random", owner, sprintf("%s ~ %s", terms[pairs[, 2L]], terms[pairs[, 1L]]),
          "Covariance")
      add("random", owner, sprintf("%s ~ %s", terms[pairs[, 2L]], terms[pairs[, 1L]]),
          "Correlation")
    }
  }))
  membership <- head_of == "membership"
  if (any(membership)) add("membership", owner_of[membership], rest_of[membership], "logit")
  value <- function(v) {
    point <- .gi_unpack(spec, v, params)
    c(v[coefficient],
      if (identical(spec$family, "ordinal")) {
        # Shared thresholds are the first class's column, whose level is 0.
        if (shared_thresholds) point$thresholds[, 1L] else as.vector(point$thresholds)
      },
      exp(v[dispersion]),
      v[inflation],
      if (.growth_is_occasion(spec)) {
        if (identical(spec$variance, "occasion")) point$occasion_variance[, 1L] else
          as.vector(point$occasion_variance)
      },
      unlist(lapply(.gi_covariances(point), function(covariance) {
        sd <- sqrt(diag(covariance))
        c(diag(covariance), sd,
          if (nrow(pairs) > 0L && !isTRUE(spec$random_diagonal))
            c(covariance[pairs], covariance[pairs] / (sd[pairs[, 1L]] * sd[pairs[, 2L]])))
      })),
      v[membership])
  }
  list(table = do.call(rbind, rows), value = value)
}

#' The inference of a fit, computing it when absent or of another type
#' @noRd
.gi_resolve_inference <- function(x, vcov_type = NULL) {
  stored <- x$inference
  if (!is.null(stored) && (is.null(vcov_type) || identical(stored$vcov_type, vcov_type))) {
    return(stored)
  }
  .gi_inference(x, vcov_type %||% "observed")
}

#' Wald table of the reported quantities of one block
#' @noRd
.gi_wald_block <- function(x, block, level, inference) {
  natural <- .gi_natural(x)
  theta <- inference$theta
  vcov <- inference$vcov
  held <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  jacobian <- .inference_numeric_jacobian(natural$value, theta,
                                          scale = sqrt(pmax(diag(vcov), 0)))
  estimate <- natural$value(theta)
  std_error <- .inference_delta_se(jacobian, vcov)
  # A quantity moved by a held coordinate has no standard error.
  std_error[as.vector(abs(jacobian[, held, drop = FALSE]) %*% rep(1, sum(held))) > 0] <- NA_real_
  # Standard deviations and correlations are reported without a test.
  wald <- .inference_wald(estimate, std_error, level)
  out <- cbind(natural$table, wald)
  out <- out[out$block == block, setdiff(names(out), "block"), drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
.gi_coefficient_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "coefficients", level, inference)
  out[c("class", "term", "parameter", "estimate", "std_error", "statistic", "p_value",
        "conf_low", "conf_high")]
}

#' @noRd
.gi_random_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "random", level, inference)
  out$boundary <- is.na(out$std_error)
  # Variances and standard deviations are bounded below by zero and a
  # correlation by -1 and 1: their intervals are Wald intervals of the log
  # and of Fisher's z, carried back.
  z <- .inference_critical(level)
  positive <- out$parameter %in% c("Variance", "SD") & out$estimate > 0
  spread <- z * out$std_error[positive] / out$estimate[positive]
  out$conf_low[positive] <- out$estimate[positive] * exp(-spread)
  out$conf_high[positive] <- out$estimate[positive] * exp(spread)
  correlation <- out$parameter == "Correlation" & abs(out$estimate) < 1
  centre <- atanh(out$estimate[correlation])
  half <- z * out$std_error[correlation] / (1 - out$estimate[correlation]^2)
  out$conf_low[correlation] <- tanh(centre - half)
  out$conf_high[correlation] <- tanh(centre + half)
  out[c("class", "parameter", "term", "estimate", "std_error", "conf_low", "conf_high",
        "boundary")]
}

#' @noRd
.gi_membership_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "membership", level, inference)
  out[c("class", "term", "estimate", "std_error", "statistic", "p_value", "conf_low",
        "conf_high")]
}

#' @noRd
.gi_occasion_table <- function(x, level, inference) {
  out <- .gi_wald_block(x, "residual_variances", level, inference)
  time <- x$spec$occasion_time
  occasion <- as.integer(out$term)
  observations <- tabulate(x$spec$occasion_index, length(x$spec$occasion_levels))
  table <- data.frame(class = out$class, time = x$spec$occasion_levels[occasion],
                      n_observations = observations[occasion],
                      parameter = out$parameter, estimate = out$estimate,
                      std_error = out$std_error, conf_low = out$conf_low,
                      conf_high = out$conf_high, boundary = is.na(out$std_error))
  names(table)[names(table) == "time"] <- time
  table
}

#' Class sizes, assigned persons and average posteriors
#' @noRd
.gi_class_table <- function(x) {
  posterior <- x$evaluation$posterior
  modal <- max.col(posterior, ties.method = "first")
  k <- x$spec$n_classes
  data.frame(class = paste0("class_", seq_len(k)),
             share = colMeans(posterior),
             assigned_persons = tabulate(modal, k),
             average_posterior = vapply(seq_len(k), function(j) {
               if (any(modal == j)) mean(posterior[modal == j, j]) else NA_real_
             }, numeric(1)),
             stringsAsFactors = FALSE)
}

#' Fit statistics of an integrated growth mixture
#' @noRd
.gi_fit_table <- function(x) {
  posterior <- x$evaluation$posterior
  n_persons <- nrow(posterior)
  log_likelihood <- x$log_likelihood
  n_parameters <- x$n_parameters
  entropy_sum <- -sum(posterior * log(pmax(posterior, .Machine$double.xmin)))
  bic <- -2 * log_likelihood + n_parameters * log(n_persons)
  data.frame(
    n_classes = x$spec$n_classes, n_persons = n_persons,
    n_observations = x$spec$n, family = x$spec$family,
    random = .growth_random_description(x$spec),
    random_covariance = x$spec$random_covariance,
    integration_points = x$spec$integration_points,
    n_parameters = n_parameters, log_likelihood = log_likelihood,
    aic = -2 * log_likelihood + 2 * n_parameters, bic = bic,
    sabic = -2 * log_likelihood + n_parameters * log((n_persons + 2) / 24),
    icl = bic + 2 * entropy_sum,
    entropy = if (x$spec$n_classes > 1L)
      1 - entropy_sum / (n_persons * log(x$spec$n_classes)) else 1,
    smallest_share = min(colMeans(posterior)),
    quadrature_change = x$quadrature_change,
    converged = x$converged, random_boundary = length(x$boundary) > 0L,
    stringsAsFactors = FALSE)
}

#' Each person's most likely class and its posterior
#' @noRd
.gi_assignment_table <- function(x) {
  posterior <- x$evaluation$posterior
  identifiers <- .mixture_output_identifiers(x$spec)
  modal <- max.col(posterior, ties.method = "first")
  out <- data.frame(id = x$spec$group_levels,
                    class = paste0("class_", modal),
                    probability = posterior[cbind(seq_along(modal), modal)],
                    stringsAsFactors = FALSE)
  posteriors <- as.data.frame(posterior)
  names(posteriors) <- paste0("posterior_class_", seq_len(ncol(posterior)))
  out <- cbind(out, posteriors)
  names(out)[1L] <- identifiers$id
  out
}

#' Predicted random effects: each person's posterior mean in its most
#' likely class, b = L u averaged over the nodes
#' @noRd
.gi_random_effects_table <- function(x) {
  spec <- x$spec
  posterior <- x$evaluation$posterior
  modal <- max.col(posterior, ties.method = "first")
  n_persons <- spec$n_groups
  factors <- .gi_factors(spec, x$params)
  q <- spec$n_random
  means <- vapply(seq_len(spec$n_classes), function(k) {
    rows <- (k - 1L) * n_persons + seq_len(n_persons)
    weights <- x$evaluation$node_posterior[[k]]
    u <- vapply(seq_len(q), function(a) rowSums(weights * x$nodes$u[[a]][rows, , drop = FALSE]),
                numeric(n_persons))
    matrix(u, n_persons, q) %*% t(factors[[k]])
  }, matrix(0, n_persons, q))
  means <- array(means, c(n_persons, q, spec$n_classes))
  chosen <- t(vapply(seq_len(n_persons), function(i) means[i, , modal[i]], numeric(q)))
  chosen <- matrix(chosen, n_persons, q, dimnames = list(NULL, colnames(spec$random_design)))
  identifiers <- .mixture_output_identifiers(spec)
  out <- data.frame(id = spec$group_levels, class = paste0("class_", modal),
                    stringsAsFactors = FALSE)
  names(out)[1L] <- identifiers$id
  cbind(out, as.data.frame(chosen, check.names = FALSE))
}

#' Class trajectories at the random effects' mean (b = 0)
#'
#' The linear predictor of each class over a grid of the time variable, the
#' other predictors at their means, on the link scale with its Wald interval,
#' and the class's response at b = 0 (for an ordinal outcome the expected
#' category score, categories scored 1 to C; for a censored one the latent
#' mean).
#' @noRd
.gi_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  spec <- x$spec
  time <- .growth_time_variable(x, time)
  data <- spec$model_data
  grid <- seq(min(data[[time]]), max(data[[time]]), length.out = n_points)
  predictors <- union(setdiff(all.vars(stats::delete.response(spec$terms)), spec$id),
                      all.vars(spec$inflation_covariates %||% ~1))
  design <- .growth_design(x, .mixture_typical_rows(data[predictors], time, grid))
  specific <- design[, colnames(spec$x), drop = FALSE]
  shared <- design[, colnames(spec$z), drop = FALSE]
  theta <- inference$theta
  vcov <- inference$vcov
  vcov[!is.finite(vcov)] <- 0
  # Shared ordinal thresholds carry each class's level: class k's column is
  # the first class's less its level.
  level_shift <- identical(spec$family, "ordinal") && .ordinal_shared(spec)
  predictor <- function(v) {
    point <- .gi_unpack(spec, v, x$params)
    eta <- specific %*% point$beta
    if (ncol(shared) > 0L) eta <- eta + drop(shared %*% point$common)
    if (level_shift) {
      eta <- sweep(eta, 2L, point$thresholds[1L, 1L] - point$thresholds[1L, ], "+")
    }
    as.vector(eta + attr(design, "offset"))
  }
  estimate <- predictor(theta)
  jacobian <- .inference_numeric_jacobian(predictor, theta)
  wald <- .inference_wald(estimate, .inference_delta_se(jacobian, vcov), level)
  k <- spec$n_classes
  eta <- matrix(estimate, n_points, k)
  response <- switch(spec$family,
    binomial = .mixture_inverse_link(eta, .mixture_link(spec)),
    ordinal = .ordinal_expected_scores(
      if (level_shift) sweep(eta, 2L, x$params$thresholds[1L, 1L] -
                               x$params$thresholds[1L, ], "-") else eta,
      x$params$thresholds, .mixture_link(spec)),
    censored_normal = eta,
    exp(eta))
  out <- data.frame(class = rep(paste0("class_", seq_len(k)), each = n_points),
                    time = rep(grid, k), linear_predictor = estimate,
                    conf_low = wald$conf_low, conf_high = wald$conf_high,
                    response = as.vector(response), stringsAsFactors = FALSE)
  names(out)[2L] <- time
  out
}

#' Names of the tables of an integrated growth mixture
#' @noRd
.gi_tables <- function(x = NULL) {
  c("coefficients", "classes", "random", "membership", "fit", "assignments",
    "random_effects", "trajectories", "starts",
    if (!is.null(x) && .growth_is_occasion(x$spec)) "residual_variances")
}

#' One table of an integrated growth mixture, with its printed layout
#' @noRd
.gi_table <- function(x, what, level = 0.95, vcov_type = NULL, time = NULL) {
  inference <- if (what %in% c("coefficients", "random", "membership", "trajectories",
                               "residual_variances")) .gi_resolve_inference(x, vcov_type)
  table <- switch(what,
    coefficients = .gi_coefficient_table(x, level, inference),
    classes = .gi_class_table(x),
    random = .gi_random_table(x, level, inference),
    membership = .gi_membership_table(x, level, inference),
    fit = .gi_fit_table(x),
    assignments = .gi_assignment_table(x),
    random_effects = .gi_random_effects_table(x),
    trajectories = .gi_trajectory_table(x, level, inference, time),
    starts = x$starts,
    residual_variances = .gi_occasion_table(x, level, inference))
  .gi_present(table, what, level, x)
}

#' Attach the printed layout of a table
#' @noRd
.gi_present <- function(table, what, level, x) {
  column <- .latents_column
  percent <- format(100 * level)
  interval <- function(from) {
    column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci", from)
  }
  id <- .mixture_output_identifiers(x$spec)$id
  plan <- switch(what,
    coefficients = list(
      title = sprintf("Trajectory coefficients (%s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    classes = list(
      title = "Classes",
      display = list(column("Class", "class", "label"), column("Share", "share"),
                     column("Persons", "assigned_persons", "integer"),
                     column("Avg. posterior", "average_posterior"))),
    random = list(
      title = sprintf("Random effects (%s%% CI)", percent),
      display = list(column("Class", "class", "label"),
                     column("Parameter", "parameter", "label"),
                     column("Term", "term", "label"), column("Estimate", "estimate"),
                     interval("estimate"))),
    membership = list(
      title = sprintf("Class membership (log odds against Class 1, %s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    fit = list(
      title = "Model fit",
      display = list(column("Classes", "n_classes", "integer"),
                     column("Persons", "n_persons", "integer"),
                     column("Observations", "n_observations", "integer"),
                     column("Family", "family", "text"),
                     column("Random effects", "random", "text"),
                     column("Covariance", "random_covariance", "text"),
                     column("Quadrature points", "integration_points", "integer"),
                     column("Parameters", "n_parameters", "integer"),
                     column("Log likelihood", "log_likelihood"),
                     column("AIC", "aic"), column("BIC", "bic"), column("SABIC", "sabic"),
                     column("ICL", "icl"), column("Entropy", "entropy"),
                     column("Smallest class", "smallest_share", "percent"),
                     column("Change, finer rule", "quadrature_change"),
                     column("Converged", "converged", "logical"),
                     column("Boundary", "random_boundary", "logical"))),
    assignments = list(
      title = "Class assignments",
      display = list(column(id, id, "text"), column("Class", "class", "label"),
                     column("Probability", "probability"))),
    random_effects = list(
      title = "Predicted random effects (most likely class)",
      display = c(list(column(id, id, "text"), column("Class", "class", "label")),
                  lapply(colnames(x$spec$random_design), function(term) {
                    column(.latents_label(term), term)
                  }))),
    trajectories = list(
      title = sprintf("Class trajectories at the random effects' mean (%s%% CI)", percent),
      display = list(column("Class", "class", "label"),
                     column(names(table)[2L], names(table)[2L]),
                     column("Linear predictor", "linear_predictor"),
                     interval("linear_predictor"), column("Response", "response"))),
    starts = list(title = "Starts", display = NULL),
    residual_variances = list(
      title = sprintf("%s by occasion (%s%% CI)",
                      if (.mixture_normal(x$spec$family)) "Residual variances" else
                        "Dispersions", percent),
      display = list(column("Class", "class", "label"),
                     column(x$spec$occasion_time, x$spec$occasion_time),
                     column("Observations", "n_observations", "integer"),
                     column("Estimate", "estimate"), interval("estimate"))))
  table <- .latents_table(table, level, plan$title, plan$display)
  if (identical(what, "fit")) attr(table, "card") <- TRUE
  if (what %in% c("random", "residual_variances")) {
    attr(table, "marks") <- ifelse(table$boundary, "  boundary: no interval", "")
  }
  table
}

#' @noRd
#' @export
get_results.latents_growth_integrated <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = NULL, time = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A growth mixture's tables take `level`, `vcov_type` and `time`."))
  what <- .multilpa_match_table(what, .gi_tables(x))
  .mixture_require_level(level)
  if (identical(what, "all")) {
    return(.latents_relabel(stats::setNames(lapply(.gi_tables(x), function(w) {
      .gi_table(x, w, level, vcov_type, time)
    }), .gi_tables(x)), x))
  }
  .latents_relabel(.gi_table(x, what, level, vcov_type, time), x)
}

#' @noRd
#' @param row.names,optional Unused; for the generic.
#' @export
as.data.frame.latents_growth_integrated <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "coefficients", ...) {
  get_results.latents_growth_integrated(x, what = what, ...)
}

#' @noRd
#' @export
print.latents_growth_integrated <- function(x, digits = 4L, ...) {
  fit <- .gi_fit_table(x)
  cat(sprintf("Growth mixture model of a %s outcome\n",
              gsub("_", " ", x$spec$family, fixed = TRUE)))
  cat(sprintf("  %d classes, %d persons, %d observations\n", fit$n_classes,
              fit$n_persons, fit$n_observations))
  random <- paste("random", .growth_random_description(x$spec))
  cat(sprintf("  %s%s, covariance %s; adaptive quadrature, %d points per effect\n",
              toupper(substr(random, 1L, 1L)), substring(random, 2L),
              if (identical(fit$random_covariance, "equal")) "shared across classes" else
                "class-specific", fit$integration_points))
  cat(sprintf("  Log likelihood %.3f, BIC %.2f, entropy %.2f, %s\n", fit$log_likelihood,
              fit$bic, fit$entropy, if (fit$converged) "converged" else "NOT converged"))
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nMore: get_results(x, \"random\"), plot(x), summary(x)\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_growth_integrated <- function(object, level = 0.95, vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- c("fit", "classes", "coefficients", "random",
              if (.growth_is_occasion(object$spec)) "residual_variances", "membership")
  structure(.latents_relabel(stats::setNames(lapply(tables, function(w) {
    .gi_table(object, w, level, vcov_type)
  }), tables), object), class = "summary_latents_growth_mixture")
}

#' @noRd
#' @param object A `latents_growth_integrated` fit.
#' @export
coef.latents_growth_integrated <- function(object, ...) .gi_pack(object$spec, object$params)

#' @noRd
#' @param type As `vcov_type`.
#' @export
vcov.latents_growth_integrated <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .gi_resolve_inference(object, type)$vcov
}

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @export
confint.latents_growth_integrated <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the covariance stored with the fit; for another, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  inference <- .gi_resolve_inference(object)
  table <- .inference_wald(unname(inference$theta),
                           sqrt(pmax(diag(inference$vcov), 0)), level)
  out <- data.frame(parameter = names(inference$theta),
                    table[c("estimate", "conf_low", "conf_high")],
                    stringsAsFactors = FALSE)
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, names(inference$theta)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
logLik.latents_growth_integrated <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = nobs(object), class = "logLik")
}

#' @noRd
#' @export
nobs.latents_growth_integrated <- function(object, ...) object$spec$n_groups

#' @noRd
#' @param time The time variable to draw along; the first numeric one of the
#'   model by default.
#' @export
plot.latents_growth_integrated <- function(x, time = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  table <- as.data.frame(.gi_trajectory_table(x, 0.95, .gi_resolve_inference(x), time))
  names(table)[2L] <- "trajectory_time"
  table$class_label <- .latents_label(table$class)
  palette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00",
               "#CC79A7", "#999999", "#000000")
  # Classes differ in colour and in line type, so the plot reads without colour.
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, response, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = rep_len(palette, x$spec$n_classes)) +
    ggplot2::labs(x = .growth_time_variable(x, time),
                  y = switch(x$spec$family,
                             binomial = "Probability at the random effects' mean",
                             ordinal = "Expected category (1 to C)",
                             censored_normal = "Latent mean",
                             "Expected count at the random effects' mean"),
                  colour = "Class", linetype = "Class") +
    ggplot2::theme_minimal(base_size = 12)
}
