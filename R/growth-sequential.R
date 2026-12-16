# Sequential-process growth mixtures (ledger GRO-13): two outcomes followed
# over time, each with its own latent class variable, and the second class
# variable regressed on the first (Mplus User's Guide example 8.7,
# `CLASSES = c1(3) c2(2); c2 ON c1;`). `mixture_regression()` fits them when
# `formula` is a list of two formulas and `n_classes` holds one number each.
#
# The model is the several-outcome mixture (R/mixture-regression-
# multivariate.R) whose classes are the pairs (class of the first process,
# class of the second), with the parameters of a process equal in all the
# pairs that share its class. The saturated table of the pairs is the
# multinomial regression of the second variable on the first. So the engine's
# likelihood and scores are used as they are: its packed vector is
# theta = M psi, with M the map from the free parameters psi to the pairs'
# (each row of M has a single 1), the score in psi is M' of the score in
# theta, and the covariance of theta is M Var(psi) M'.

#' Refuse what a sequential-process mixture does not take
#' @param sizes The numbers of classes.
#' @param outcomes,family The outcomes' names and families.
#' @param class_level,id,membership,residual_covariance,random_covariance As
#'   given to `mixture_regression()`.
#' @param has_random Whether an outcome has random effects.
#' @param given The names of the arguments the caller gave.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.gsq_check <- function(sizes, outcomes, family, class_level, id, membership,
                       residual_covariance, random_covariance, has_random, given) {
  problem <- if (length(outcomes) != 2L || length(sizes) != 2L) {
    sprintf(paste("it takes two formulas and two numbers of classes, not %d and %d;",
                  "with one number in `n_classes` the outcomes share one class variable"),
            length(outcomes), length(sizes))
  } else if (!all(family == "gaussian")) {
    "its outcomes are Gaussian"
  } else if (is.null(id) || !identical(class_level, "group")) {
    "the classes are those of persons: give `id` and `class_level = \"group\"`"
  } else if (length(all.vars(membership)) > 0L) {
    "it does not take covariates of the classes (`membership`)"
  } else if (!identical(residual_covariance, "none")) {
    "it does not take `residual_covariance`"
  } else if (has_random && "random_covariance" %in% given &&
               !identical(random_covariance, "equal")) {
    paste("the classes share the covariance matrix of the random effects",
          "(`random_covariance = \"equal\"`, its only value here)")
  }
  if (is.null(problem)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "With several numbers in `n_classes` each outcome has its own class variable (a",
    "sequential-process mixture): %s."), problem), class = "latents_bad_argument",
    call = NULL))
}

#' Which parameters of the pairs are one parameter
#' @param spec The specification of the several-outcome mixture of the pairs.
#' @param params A parameter list (for the shapes).
#' @param cells A matrix, one row per pair and one column per process: the
#'   process's class.
#' @return A list with `index` (the free parameter of every packed
#'   coordinate) and `names` (the free parameters' names).
#' @noRd
.gsq_ties <- function(spec, params, cells) {
  layout <- .mvr_layout(spec, params)
  pattern <- "class_([0-9]+)"
  has_class <- grepl(pattern, layout$local)
  pair <- rep(NA_integer_, nrow(layout))
  pair[has_class] <- as.integer(sub(sprintf("^.*?%s.*$", pattern), "\\1",
                                    layout$local[has_class], perl = TRUE))
  # The process a coordinate belongs to; a residual variance of the Gaussian
  # block carries its outcome in its label.
  process <- match(layout$part, spec$outcome_names)
  of_block <- which(layout$kind == "block" & has_class)
  if (length(of_block) > 0L) {
    block <- spec$block
    label <- sub("^log_sigma\\.(.*)\\.class_[0-9]+$", "\\1", layout$local[of_block])
    member <- block$sigma_member[match(label, block$sigma_label)]
    stopifnot("every class-specific coordinate of the block is a residual variance" =
                !anyNA(member))
    process[of_block] <- match(block$members[member], spec$outcome_names)
  }
  own <- layout$name
  tied <- which(layout$kind != "membership" & has_class)
  own[tied] <- mapply(function(name, class) sub(pattern, paste0("class_", class), name),
                      layout$name[tied], cells[cbind(pair[tied], process[tied])])
  membership <- which(layout$kind == "membership")
  own[membership] <- sprintf("membership.%s_%d.%s_%d", spec$outcome_names[[1L]],
                             cells[pair[membership], 1L], spec$outcome_names[[2L]],
                             cells[pair[membership], 2L])
  list(index = match(own, unique(own)), names = unique(own))
}

#' The columns of an outcome's parameters, one per class, in another set
#' @param params One outcome's parameter list.
#' @param columns For every new class, the class it takes its values from.
#' @return The parameter list with `length(columns)` classes.
#' @noRd
.gsq_take <- function(params, columns) {
  params$beta <- params$beta[, columns, drop = FALSE]
  colnames(params$beta) <- paste0("class_", seq_along(columns))
  params$sigma2 <- params$sigma2[columns]
  params$gamma <- matrix(0, 1L, length(columns))
  params
}

#' M-step under conditional independence, each process on its own classes
#' @param spec The specification of the pairs, without its Gaussian block.
#' @param params The parameter list.
#' @param expectation Its E-step.
#' @param cells The pairs, as for `.gsq_ties()`.
#' @return The updated parameter list.
#' @noRd
.gsq_maximization <- function(spec, params, expectation, cells) {
  params$outcomes <- stats::setNames(lapply(seq_along(spec$outcome_names), function(j) {
    outcome <- spec$outcomes[[j]]
    classes <- seq_len(max(cells[, j]))
    own <- .gsq_take(params$outcomes[[j]], match(classes, cells[, j]))
    outcome$n_classes <- length(classes)
    tau <- (expectation$tau %*% outer(cells[, j], classes, `==`))[
      outcome$unit_index, , drop = FALSE]
    updated <- .mixture_update_regression(outcome, own, tau)
    .gsq_take(.mixture_update_variance(outcome, updated, tau), cells[, j])
  }), spec$outcome_names)
  .mixture_update_mixing(spec$structure, params, expectation)
}

#' EM from starting parameters
#' @param spec,cells As for `.gsq_maximization()`.
#' @param params Starting parameters.
#' @param max_iter,tol EM limits.
#' @return A list with `params`, `expectation`, `converged`, `iterations` and
#'   `degenerate` (a class of a process emptied or a variance collapsed).
#' @noRd
.gsq_em <- function(spec, params, cells, max_iter, tol) {
  fit <- .latents_em(params, function(point) .mvr_expectation(spec, point),
                     function(point, expectation) {
                       .gsq_maximization(spec, point, expectation, cells)
                     }, max_iter, tol, .mixture_em_settings(stop_scale = spec$n_observations))
  list(params = fit$state, expectation = fit$expectation, converged = fit$converged,
       iterations = fit$iterations,
       degenerate = .gsq_degenerate(spec, fit$state, fit$expectation, cells))
}

#' Whether a class of a process emptied or a residual variance collapsed
#'
#' An empty pair is no degeneration: nobody moves from that class of the
#' first process to that class of the second.
#' @param spec,params,expectation,cells As for `.gsq_maximization()`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gsq_degenerate <- function(spec, params, expectation, cells) {
  sizes <- colSums(expectation$tau)
  emptied <- any(vapply(seq_len(ncol(cells)), function(j) {
    any(rowsum(sizes, cells[, j]) < 1)
  }, logical(1)))
  full <- expectation
  full$tau <- matrix(1, 2L, spec$n_classes)
  emptied || .mvr_degenerate(spec, params, full)
}

#' The likelihood in the free parameters
#' @param spec The specification of the pairs, with its block.
#' @param template A parameter list (for the shapes).
#' @param ties From `.gsq_ties()`.
#' @return A list of functions of a free vector: `params`, `value` (the log
#'   likelihood) and `scores` (units by free parameters).
#' @noRd
.gsq_objective <- function(spec, template, ties) {
  params_at <- function(psi) .mvr_unpack(spec, unname(psi)[ties$index], template)
  list(
    params = params_at,
    value = function(psi) .mvr_expectation(spec, params_at(psi))$log_likelihood,
    scores = function(psi) {
      params <- params_at(psi)
      scores <- .mvr_unit_scores(spec, params, .mvr_expectation(spec, params, TRUE))
      out <- t(rowsum(t(scores), ties$index, reorder = TRUE))
      colnames(out) <- ties$names
      out
    })
}

#' The free vector of a parameter list whose tied coordinates agree
#' @param spec,params,ties As for `.gsq_objective()`.
#' @return A named vector.
#' @noRd
.gsq_free <- function(spec, params, ties) {
  theta <- .mvr_pack(spec, params)
  stats::setNames(theta[match(seq_along(ties$names), ties$index)], ties$names)
}

#' The observed information in the free parameters
#' @param objective From `.gsq_objective()`.
#' @param psi The free vector.
#' @return A square matrix.
#' @noRd
.gsq_information <- function(objective, psi) {
  spread <- sqrt(colSums(objective$scores(psi)^2))
  information <- .inference_score_information(
    function(point) colSums(objective$scores(point)), psi, 1e-3, scheme = "central",
    h_rule = "scaled", scale = 1 / pmax(spread, 1e-8 * max(spread)))
  dimnames(information) <- list(names(psi), names(psi))
  information
}

#' Finish a start on the full likelihood
#'
#' L-BFGS-B with the analytic gradient in the free parameters, from the EM
#' solution without the random effects.
#' @param spec,params,ties The model with its block, the EM solution and the
#'   ties.
#' @param max_iter,tol Limits.
#' @return A list with `params`, `expectation` and `converged`.
#' @noRd
.gsq_finish <- function(spec, params, ties, max_iter, tol) {
  objective <- .gsq_objective(spec, params, ties)
  first <- match(seq_along(ties$names), ties$index)
  bounds <- lapply(.mvr_bounds(spec, params), `[`, first)
  finish <- .latents_quasi_newton(
    .gsq_free(spec, params, ties), bounds$lower,
    value = function(psi) {
      current <- objective$value(psi)
      if (is.finite(current)) -current else .Machine$double.xmax / 1e10
    },
    gradient = function(psi) {
      total <- -colSums(objective$scores(psi))
      # A wall, not a likelihood: a finite slope to step back from it.
      total[!is.finite(total)] <- 0
      total
    }, tol,
    list(maxit = max(max_iter, 1L), pgtol = 0,
         factr = max(10, 1e-3 * tol / .Machine$double.eps)),
    scale = spec$n_observations, parscale = bounds$parscale, upper = bounds$upper)
  if (finish$improved) params <- objective$params(finish$par)
  list(params = params, expectation = .mvr_expectation(spec, params),
       converged = finish$improved && finish$converged)
}

#' Which free parameters are on a bound
#'
#' A residual or random-effect variance at its floor, and the logit of a pair
#' of classes nobody is expected in.
#' @param spec,params,ties As for `.gsq_objective()`.
#' @param tau The units' posteriors of the pairs.
#' @return A logical vector over the free parameters.
#' @noRd
.gsq_held <- function(spec, params, ties, tau) {
  layout <- .mvr_layout(spec, params)
  held <- .mvr_boundary(spec, params, .mvr_pack(spec, params), tau)
  held[layout$kind == "membership"] <- colSums(tau)[-1L] < 0.01
  as.vector(tapply(held, ties$index, any))
}

#' Newton steps to the maximum
#' @param spec,params,ties As for `.gsq_objective()`.
#' @return A list with `params`, `psi`, `information`, `held` and
#'   `max_score`.
#' @noRd
.gsq_newton <- function(spec, params, ties) {
  objective <- .gsq_objective(spec, params, ties)
  state_at <- function(psi) {
    current <- objective$params(psi)
    expectation <- .mvr_expectation(spec, current)
    held <- .gsq_held(spec, current, ties, expectation$tau)
    total <- colSums(objective$scores(psi))
    list(psi = psi, value = expectation$log_likelihood, held = held, total = total,
         max_score = max(abs(total[!held]), 0))
  }
  advance <- function(at, remaining) {
    information <- .gsq_information(objective, at$psi)
    at$information <- information
    if (remaining == 0L || at$max_score <= 1e-7) return(at)
    free <- !at$held
    inverse <- tryCatch(.inference_invert(information[free, free, drop = FALSE]),
                        latents_singular_information = function(condition) NULL)
    if (is.null(inverse)) return(at)
    direction <- replace(numeric(length(at$psi)), which(free), drop(inverse %*% at$total[free]))
    accepted <- Find(function(size) {
      reached <- objective$value(at$psi + size * direction)
      is.finite(reached) && reached >= at$value - 1e-10 * max(1, abs(at$value))
    }, 2^-(0:8))
    if (is.null(accepted)) return(at)
    reached <- state_at(at$psi + accepted * direction)
    if (reached$max_score >= at$max_score) return(at)
    advance(reached, remaining - 1L)
  }
  at <- advance(state_at(.gsq_free(spec, params, ties)), 8L)
  c(list(params = objective$params(at$psi)), at[c("psi", "information", "held", "max_score")])
}

#' Fit a sequential-process mixture
#'
#' @param spec The specification of the pairs.
#' @param sizes The two numbers of classes.
#' @param n_starts,max_iter,tol,select_start,search As in
#'   `mixture_regression()`.
#' @return A `latents_sequential_growth` fit without its inference.
#' @noRd
.gsq_fit <- function(spec, sizes, n_starts, max_iter, tol, select_start, search) {
  cells <- unname(as.matrix(expand.grid(lapply(sizes, seq_len))))
  simple <- .mvr_independent(spec)
  units <- spec$n_units
  features <- lapply(spec$outcome_names, function(name) {
    alone <- spec
    alone$outcomes <- spec$outcomes[name]
    .mvr_features(alone)
  })
  informed <- identical(search, "informed") && all(vapply(features, ncol, integer(1)) > 0L)
  random_labels <- function() lapply(sizes, \(k) sample(rep_len(seq_len(k), units)))
  partition <- function(draw) Map(\(values, k) {
    if (k == 1L) rep(1L, units) else draw(values, k)
  }, features, sizes)
  launches <- c(
    list(if (informed) list(
      labels = partition(\(values, k) .multilpa_start_kmeans(values, k)$cluster),
      kind = "informed") else list(labels = random_labels(), kind = "random")),
    lapply(seq_len(n_starts), \(start) list(labels = random_labels(), kind = "random")),
    if (informed) .mixture_side_stream(lapply(
      seq_len(.mixture_informed_count(n_starts)),
      \(start) list(labels = partition(.mixture_informed_labels), kind = "informed"))))
  null <- .mvr_null_params(simple)
  screening <- min(max_iter, 50L)
  screened <- lapply(launches, function(launch) {
    soft <- Map(.mixture_soften, launch$labels, sizes)
    tau <- soft[[1L]][, cells[, 1L], drop = FALSE] * soft[[2L]][, cells[, 2L], drop = FALSE]
    start <- .gsq_maximization(simple, null, list(tau = tau), cells)
    c(.gsq_em(simple, start, cells, screening, tol), kind = launch$kind, stage = "screened")
  })
  value_of <- function(results) vapply(results, function(result) {
    value <- result$expectation$log_likelihood
    if (is.finite(value) && !result$degenerate) value else -Inf
  }, numeric(1))
  finalists <- utils::head(order(-value_of(screened)), max(2L, ceiling(length(screened) / 2)))
  ties <- .gsq_ties(simple, null, cells)
  # The covariance parameters start from the residual variances.
  with_block <- function(params) {
    if (is.null(spec$block)) return(params)
    variances <- vapply(spec$block$members, \(name) params$outcomes[[name]]$sigma2,
                        numeric(spec$n_classes))
    start <- .mtraj_start(spec$block, t(matrix(variances, spec$n_classes)))
    params$block <- .mtraj_unpack(spec$block, .mtraj_pack(spec$block, start))
    params
  }
  results <- lapply(seq_along(screened), function(start) {
    result <- screened[[start]]
    if (!start %in% finalists || result$degenerate) return(result)
    if (!result$converged && max_iter > screening) {
      continued <- .gsq_em(simple, result$params, cells, max_iter - screening, tol)
      continued$iterations <- continued$iterations + result$iterations
      result[names(continued)] <- continued
    }
    result$stage <- "completed"
    if (!is.null(spec$block) && !result$degenerate) {
      params <- with_block(result$params)
      finished <- .gsq_finish(spec, params, .gsq_ties(spec, params, cells), max_iter, tol)
      result[names(finished)] <- finished
      result$degenerate <- .gsq_degenerate(spec, result$params, result$expectation, cells)
    }
    result
  })
  log_likelihood <- value_of(results)
  converged <- vapply(results, `[[`, logical(1), "converged")
  degenerate <- vapply(results, `[[`, logical(1), "degenerate")
  completed <- vapply(results, `[[`, character(1), "stage") == "completed"
  usable <- is.finite(log_likelihood) & completed
  if (!any(usable)) {
    stop(errorCondition(sprintf(paste(
      "Every one of the %d starts degenerated: a class emptied or a residual",
      "variance collapsed. Fewer classes or more starts may help."), length(results)),
      class = "latents_no_valid_start", call = NULL))
  }
  if (any(degenerate)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d starts degenerated (an emptied class or a collapsed variance) and",
      "were set aside."), sum(degenerate), length(results)),
      class = "latents_degenerate_start", call = NULL))
  }
  candidates <- if (identical(select_start, "converged") && any(usable & converged)) {
    usable & converged
  } else usable
  best <- which(candidates)[which.max(log_likelihood[candidates])]
  # Each process's classes by decreasing size; then the pairs by decreasing
  # size, so that the first, the reference of the logits, is not empty.
  params <- results[[best]]$params
  expected <- colSums(results[[best]]$expectation$tau)
  ranks <- lapply(1:2, \(j) rank(-as.vector(rowsum(expected, cells[, j])), ties.method = "first"))
  pair_order <- order(-expected)
  params <- .mvr_permute(spec, params, pair_order)
  cells <- cbind(ranks[[1L]][cells[pair_order, 1L]], ranks[[2L]][cells[pair_order, 2L]])
  ties <- .gsq_ties(spec, params, cells)
  settled <- .gsq_newton(spec, params, ties)
  expectation <- .mvr_expectation(spec, settled$params)
  log_likelihood[best] <- expectation$log_likelihood
  tolerance <- .latents_replication_tolerance(spec$n_observations)
  fit_converged <- converged[[best]]
  if (!fit_converged) {
    warning(warningCondition(paste(
      "The reported start did not converge within `max_iter`; raise `max_iter`",
      "or check the starts table."), class = "latents_unconverged", call = NULL))
  }
  if (any(settled$held)) {
    warning(warningCondition(sprintf(paste(
      "A boundary estimate (%s): a variance at its floor, or a pair of classes nobody",
      "is in. It has no standard error, and those of the others are conditional on it."),
      paste(ties$names[settled$held], collapse = ", ")),
      class = "latents_boundary", call = NULL))
  }
  structure(list(
    joint = structure(list(
      spec = spec, params = settled$params, expectation = expectation,
      log_likelihood = expectation$log_likelihood, n_parameters = length(ties$names),
      converged = fit_converged), class = "latents_multivariate_regression"),
    outcome_names = spec$outcome_names, n_classes = sizes, cells = cells, ties = ties,
    coefficients = settled$psi, information = settled$information, held = settled$held,
    max_score = settled$max_score, log_likelihood = expectation$log_likelihood,
    n_parameters = length(ties$names), converged = fit_converged,
    iterations = as.integer(results[[best]]$iterations),
    n_best_replicated = sum(usable & abs(log_likelihood - log_likelihood[best]) <= tolerance),
    starts = data.frame(
      start = seq_along(results), kind = vapply(results, `[[`, character(1), "kind"),
      log_likelihood = ifelse(is.finite(log_likelihood), log_likelihood, NA_real_),
      converged = converged,
      iterations = vapply(results, \(r) as.integer(r$iterations), integer(1)),
      stage = vapply(results, `[[`, character(1), "stage"), degenerate = degenerate,
      selected = seq_along(results) == best)),
    class = "latents_sequential_growth")
}

#' Covariance of the free parameters
#' @param fit A `latents_sequential_growth` fit.
#' @param type `"observed"`, `"robust"` or `"opg"`.
#' @return A named matrix, `NA` for a parameter on a bound.
#' @noRd
.gsq_vcov <- function(fit, type = "observed") {
  objective <- .gsq_objective(fit$joint$spec, fit$joint$params, fit$ties)
  free <- !fit$held
  covariance <- fit$information
  covariance[] <- NA_real_
  scores <- if (!identical(type, "observed")) {
    objective$scores(fit$coefficients)[, free, drop = FALSE]
  }
  if (!identical(type, "observed")) {
    .inference_require_rank(scores, paste(
      "The unit scores are rank deficient; robust inference is unavailable."))
  }
  covariance[free, free] <- if (identical(type, "opg")) .inference_invert(crossprod(scores)) else {
    bread <- .inference_invert(fit$information[free, free, drop = FALSE])
    if (identical(type, "observed")) bread else
      .inference_sandwich(bread, crossprod(scores), nrow(scores))
  }
  covariance
}

#' The several-outcome fit of the pairs, with the covariance of its estimates
#' @param fit A `latents_sequential_growth` fit.
#' @param type Covariance type.
#' @return A `latents_multivariate_regression` fit whose `inference` is that
#'   of the tied model.
#' @noRd
.gsq_joint <- function(fit, type) {
  joint <- fit$joint
  theta <- .mvr_pack(joint$spec, joint$params)
  covariance <- .gsq_vcov(fit, type)[fit$ties$index, fit$ties$index]
  dimnames(covariance) <- list(names(theta), names(theta))
  joint$inference <- list(theta = theta, vcov = covariance, vcov_type = type,
                          information = NULL, score_norm = fit$max_score,
                          held = stats::setNames(fit$held[fit$ties$index], names(theta)),
                          clustered_on = NA_character_)
  joint
}

#' A table of the pairs reduced to each process's own classes
#' @param fit A `latents_sequential_growth` fit.
#' @param table A table with `outcome` and `class` (the pair).
#' @return The rows of one pair per class of each process, `class` the
#'   process's class.
#' @noRd
.gsq_collapse <- function(fit, table) {
  pair <- suppressWarnings(as.integer(sub("^class_", "", as.character(table$class))))
  process <- match(table$outcome, fit$outcome_names)
  own <- fit$cells[cbind(pair, process)]
  first <- is.na(pair) | pair == vapply(seq_along(pair), function(row) {
    if (is.na(own[row])) 0L else match(own[row], fit$cells[, process[row]])
  }, integer(1))
  table$class <- ifelse(is.na(pair), as.character(table$class), as.character(own))
  table <- table[first, , drop = FALSE]
  table <- table[order(match(table$outcome, fit$outcome_names),
                       suppressWarnings(as.integer(table$class))), , drop = FALSE]
  # The correction for several tests counts each parameter once.
  if (!is.null(table$p_adjusted)) {
    tested <- !is.na(table$p_adjusted)
    table$p_adjusted[tested] <- stats::p.adjust(table$p_value[tested], "BH")
  }
  rownames(table) <- NULL
  table
}

#' The classes of the two processes and the moves between them
#' @param fit A `latents_sequential_growth` fit.
#' @param level,type Confidence level and covariance type.
#' @return A data frame: `from` (class of the first process), `to` (of the
#'   second), the conditional `probability` with its standard error and
#'   interval, and `joint_probability`.
#' @noRd
.gsq_transition_table <- function(fit, level, type) {
  membership <- grep("^membership\\.", fit$ties$names)
  cells <- fit$cells
  shares <- function(logits) {
    joint <- exp(c(0, logits) - max(0, logits))
    joint / sum(joint)
  }
  conditional <- function(logits) {
    joint <- shares(logits)
    joint / as.vector(rowsum(joint, cells[, 1L]))[cells[, 1L]]
  }
  logits <- unname(fit$coefficients[membership])
  covariance <- .gsq_vcov(fit, type)[membership, membership, drop = FALSE]
  covariance[is.na(covariance)] <- 0
  error <- .inference_delta_se(.inference_numeric_jacobian(conditional, logits), covariance)
  estimate <- conditional(logits)
  error[c(FALSE, fit$held[membership]) | error <= 0] <- NA_real_
  bounds <- .multilpa_wald_bounds(estimate, error, rep("probability", length(estimate)),
                                  .inference_critical(level))
  table <- data.frame(from = cells[, 1L], to = cells[, 2L], probability = estimate,
                      std_error = error, conf_low = bounds$low, conf_high = bounds$high,
                      joint_probability = shares(logits))
  table <- table[order(table$from, table$to), ]
  rownames(table) <- NULL
  table
}

#' The posteriors of each process's classes
#' @param fit A `latents_sequential_growth` fit.
#' @return A list of two units-by-classes matrices.
#' @noRd
.gsq_posteriors <- function(fit) {
  lapply(1:2, function(j) {
    fit$joint$expectation$tau %*% outer(fit$cells[, j], seq_len(fit$n_classes[[j]]), `==`)
  })
}

#' Tables of a sequential-process fit
#' @param fit A `latents_sequential_growth` fit, or `NULL`.
#' @return Table names, the primary one first.
#' @noRd
.gsq_tables <- function(fit = NULL) {
  c("coefficients", "transitions", "classes", "residual",
    if (is.null(fit) || (!is.null(fit$joint$spec$block) &&
                           fit$joint$spec$block$n_random > 0L)) "random",
    "fit", "assignments",
    if (is.null(fit) || length(.mvr_time_outcomes(fit$joint, NULL, quiet = TRUE)) > 0L)
      "trajectories", "starts")
}

#' One table of a sequential-process fit
#' @param fit A `latents_sequential_growth` fit.
#' @param what,level,type,time The table, confidence level, covariance type
#'   and the trajectories' time variable.
#' @return A data frame.
#' @noRd
.gsq_table <- function(fit, what, level = 0.95, type = "observed", time = NULL) {
  from_joint <- function() {
    .gsq_collapse(fit, as.data.frame(.mvr_table(.gsq_joint(fit, type), what, level, type, time)))
  }
  sizes <- fit$n_classes
  units <- fit$joint$spec$n_units
  switch(what,
    coefficients = , residual = , trajectories = from_joint(),
    random = {
      table <- as.data.frame(.mvr_table(.gsq_joint(fit, type), what, level, type, time))
      rownames(table) <- NULL
      table
    },
    transitions = .gsq_transition_table(fit, level, type),
    classes = {
      posteriors <- .gsq_posteriors(fit)
      do.call(rbind, unname(Map(function(posterior, name) {
        data.frame(outcome = name, class = seq_len(ncol(posterior)),
                   share = colSums(posterior) / units,
                   n_assigned = tabulate(max.col(posterior, "first"), ncol(posterior)))
      }, posteriors, fit$outcome_names)))
    },
    fit = {
      entropy <- vapply(.gsq_posteriors(fit), function(posterior) {
        if (ncol(posterior) == 1L) return(NA_real_)
        total <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
        1 - total / (units * log(ncol(posterior)))
      }, numeric(1))
      log_likelihood <- fit$log_likelihood
      k <- fit$n_parameters
      data.frame(n_classes = paste(sizes, collapse = ", "), log_likelihood = log_likelihood,
                 n_parameters = k, aic = -2 * log_likelihood + 2 * k,
                 bic = -2 * log_likelihood + log(units) * k,
                 entropy_first = entropy[[1L]], entropy_second = entropy[[2L]],
                 n_units = units, n_observations = fit$joint$spec$n_observations,
                 converged = fit$converged, boundary = any(fit$held),
                 n_best_replicated = fit$n_best_replicated, max_score = fit$max_score)
    },
    assignments = {
      posteriors <- .gsq_posteriors(fit)
      columns <- do.call(cbind, Map(function(posterior, name) {
        stats::setNames(data.frame(max.col(posterior, "first"), posterior),
                        c(paste0(name, "_class"),
                          sprintf("%s_posterior_%d", name, seq_len(ncol(posterior)))))
      }, unname(posteriors), fit$outcome_names))
      cbind(stats::setNames(data.frame(fit$joint$spec$unit_levels), fit$joint$spec$id), columns)
    },
    starts = fit$starts)
}

#' Compare sequential-process fits
#' @param fits,labels,test As for `.latents_compare_by_criteria()`.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.gsq_compare <- function(fits, labels, test) {
  signatures <- lapply(fits, function(fit) {
    spec <- fit$joint$spec
    list(units = spec$unit_levels, outcomes = lapply(spec$outcomes, function(outcome) {
      list(unname(outcome$y), outcome$unit_index)
    }))
  })
  .latents_compare_by_criteria(fits, labels, test, signatures, "Classes", function(fit) {
    row <- .gsq_table(fit, "fit")
    data.frame(row[c("n_classes", "n_parameters", "log_likelihood", "aic", "bic")],
               entropy = min(row$entropy_first, row$entropy_second, na.rm = TRUE),
               smallest_share = min(.gsq_table(fit, "classes")$share),
               row[c("converged", "n_best_replicated")])
  })
}

#' @noRd
#' @export
get_results.latents_sequential_growth <- function(x, what = "coefficients", level = 0.95,
                                                  vcov_type = c("observed", "robust", "opg"),
                                                  time = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "The tables of a sequential-process mixture take `level`, `vcov_type` and, for",
    "\"trajectories\", `time`."))
  what <- .multilpa_match_table(what, .gsq_tables(x))
  .mixture_require_level(level)
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(what, "all")) {
    return(lapply(stats::setNames(nm = .gsq_tables(x)), \(name) {
      .gsq_table(x, name, level, vcov_type, time)
    }))
  }
  .gsq_table(x, what, level, vcov_type, time)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_sequential_growth <- function(x, row.names = NULL, optional = FALSE,
                                                    what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, what = \"all\")` returns",
      "them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.latents_sequential_growth(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' @noRd
#' @export
print.latents_sequential_growth <- function(x, ...) {
  fit <- .gsq_table(x, "fit")
  cat(sprintf(paste0(
    "Sequential-process mixture: %d classes of %s, then %d classes of %s\n",
    "%d units, %d observations; log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "converged: %s\n"),
    x$n_classes[[1L]], x$outcome_names[[1L]], x$n_classes[[2L]], x$outcome_names[[2L]],
    fit$n_units, fit$n_observations, fit$log_likelihood, fit$n_parameters, fit$bic,
    if (x$converged) "yes" else "no"))
  cat(paste("Tables: get_results(x, what = ), e.g. \"coefficients\", \"transitions\",",
            "\"classes\"; summary(x).\n"))
  invisible(x)
}

#' @noRd
#' @export
summary.latents_sequential_growth <- function(object, level = 0.95,
                                              vcov_type = c("observed", "robust", "opg"),
                                              ...) {
  .latents_warn_unused_arguments(list(...), "summary()", "It takes `level` and `vcov_type`.")
  structure(list(fit = object, tables = get_results.latents_sequential_growth(
    object, "all", level = level, vcov_type = vcov_type)),
    class = "summary_latents_sequential_growth")
}

#' @noRd
#' @export
print.summary_latents_sequential_growth <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  print.latents_sequential_growth(x$fit)
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_sequential_growth <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_sequential_growth <- function(x, row.names = NULL,
                                                            optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.latents_sequential_growth <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_sequential_growth <- function(object, type = c("observed", "robust", "opg"), ...) {
  .latents_warn_unused_arguments(list(...), "vcov()", "Choose the covariance with `type =`.")
  .gsq_vcov(object, .latents_match_arg(type, c("observed", "robust", "opg"), "type"))
}

#' @noRd
#' @export
logLik.latents_sequential_growth <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$joint$spec$n_units, class = "logLik")
}

#' @noRd
#' @export
nobs.latents_sequential_growth <- function(object, ...) object$joint$spec$n_units

#' @noRd
#' @param time The time variable of the trajectories.
#' @export
plot.latents_sequential_growth <- function(x, time = NULL, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  table <- .gsq_table(x, "trajectories", time = time)
  time <- attr(.mvr_time_outcomes(x$joint, time), "time")
  names(table)[names(table) == time] <- "trajectory_time"
  table$outcome <- factor(table$outcome, levels = x$outcome_names)
  shares <- .gsq_table(x, "classes")
  key <- paste(shares$outcome, shares$class)
  share <- shares$share[match(paste(table$outcome, table$class), key)]
  table$class_label <- sprintf("Class %s", table$class)
  ends <- table[table$trajectory_time == stats::ave(table$trajectory_time, table$outcome,
                                                    FUN = max), , drop = FALSE]
  ends$end_label <- sprintf("%.0f%%", 100 * share[as.integer(rownames(ends))])
  labels <- unique(table$class_label)
  colours <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#999999",
               "#000000")
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, response, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_text(data = ends, ggplot2::aes(label = end_label), hjust = -0.15,
                       size = 3.2, show.legend = FALSE) +
    ggplot2::facet_wrap(~ outcome, scales = "free_y") +
    ggplot2::scale_colour_manual(values = stats::setNames(rep_len(colours, length(labels)),
                                                          labels)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::labs(x = time, y = "Class mean", colour = "Class", linetype = "Class") +
    .gg_titles(main, subtitle, "Class trajectories of each process",
               "Each process has its own classes; the labels are their shares") +
    ggplot2::theme_minimal(base_size = 12)
}
