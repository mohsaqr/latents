# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Mixtures with normal random effects of the clusters (R/multilevel-random.R;
# ledger rows ML-04, REG-09, REG-10): multilpa()/multilca() with
# random_membership, mixture_regression() with rows classified within the units
# of id and random = "intercept", random_membership or group classes.
# References:
#   Mplus 9.1.1      TYPE = TWOLEVEL MIXTURE with ALGORITHM = INTEGRATION (MLR),
#                    fixtures/multilevel-random-mplus.json: User's Guide examples
#                    10.6 (three classes, f BY c#1 c#2, f ON w, c ON x) and 10.1
#                    (regression mixture, random intercept and random class
#                    logit) as posted, run by the full program; and the Demo's
#                    runs of a two-profile LPA, two- and three-class LCAs and
#                    three regression mixtures at 15 and at 40 integration
#                    points.
#   Latent GOLD 6.1  group-level continuous factors (GCFactor) on the class
#                    logits and on the outcome, at 15 and 50 non-adaptive
#                    Gauss-Hermite nodes (15 and 25 a factor with two factors),
#                    fixtures/multilevel-random-latentgold.json: latents'
#                    likelihood under Latent GOLD's own rule at its estimates
#                    reproduces its value; latents' adaptive maximum is
#                    compared with the finer run of each model.
#   lme4             lmer()'s maximum likelihood fit of the one-class random
#                    intercept model.
# Both programs' parameters are carried to latents' coordinates (class logits
# against latents' reference class, loadings = standard deviations of the
# logits, log standard deviations) under the pairing of classes that brings the
# class-specific parameters closest. Standard errors are compared where that
# carrying is a function of one parameter: latents' robust errors times
# sqrt((G - 1) / G) with Mplus's MLR errors (no CR1 factor there), latents'
# observed errors with Latent GOLD's. Not compared, for want of a reference
# value: the error of the second loading with three classes and of the slope
# b of the random effect on a cluster covariate (Mplus prints the error of
# f BY c#2 and of f ON w, not their covariance with the factor's variance,
# which the carrying needs; Latent GOLD's reference class is not latents').
#
# Tolerances are the agreement shown in the kit's comparison.txt
# (equivalence/multilevel-parametric) with the margin stated at each; a known
# difference is bounded above by an expectation beside it.

mplus <- reference_fixture("fixtures/multilevel-random-mplus.json")
latentgold <- reference_fixture("fixtures/multilevel-random-latentgold.json")
covers <- c("multilpa(random_membership = TRUE)", "multilca(random_membership = TRUE)",
            "mixture_regression(random_membership = TRUE)",
            "get_results.latents_multilevel_random()",
            "as.data.frame.latents_multilevel_random()", "logLik.latents_multilevel_random()",
            "coef.latents_multilevel_random()", "vcov.latents_multilevel_random()")

random_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("multilevel-random-%s.csv", name))))
}
items <- paste0("u", 1:6)
random_fit <- function(model) {
  lca <- function(...) {
    multilca(random_data("ex106"), items, "clus", random_membership = TRUE, n_starts = 4,
             seed = 1, ...)
  }
  regression <- function(formula, data, ...) {
    mixture_regression(formula, random_data(data), n_classes = 2, id = "clus", n_starts = 4,
                       seed = 1, ...)
  }
  switch(model,
    lpa = multilpa(random_data("lpa"), paste0("y", 1:4), "clus", n_profiles = 2,
                   random_membership = TRUE, variance_model = "varying", n_starts = 4, seed = 1),
    lca2 = lca(n_profiles = 2),
    lca3 = lca(n_profiles = 3),
    lca3x = lca(n_profiles = 3, profile_covariates = "x"),
    ex106 = lca(n_profiles = 3, profile_covariates = "x", group_covariates = "w"),
    rega = regression(y ~ x + w, "rega", common = ~ w, random = "intercept"),
    regb = regression(y ~ x + w, "regb", common = ~ w, random = "intercept",
                      random_membership = TRUE),
    regg = regression(y ~ x, "regg", n_group_classes = 2, random = "intercept"),
    ex101 = regression(y ~ x1 + x2 + w, "ex101", common = ~ x1 + w, membership = ~ x1 + w,
                       random = "intercept", random_membership = TRUE))
}
fit_cache <- new.env()
fit_of <- function(model) {
  if (is.null(fit_cache[[model]])) fit_cache[[model]] <- random_fit(model)
  fit_cache[[model]]
}

# --- a reference's parameters in latents' terms ------------------------------
# `natural`: the class logits (group classes by classes), their slopes, the
# loadings of the random effect (per class), its slopes on cluster covariates,
# the group-class logits, the random intercept's standard deviation, and the
# class-specific and common parameters named as latents names them, all in the
# reference's own class labels and with its own reference class (a 0 with
# standard error 0). Each part is a list of `value` and `se`.
part <- function(value, se = NA_real_ * value) list(value = value, se = se)
block_rows <- function(name, value, se = NA_real_) data.frame(name = name, value = value, se = se)

# Latent GOLD: first class the reference, parameters in the write file's order.
natural_latentgold <- function(model, run) {
  values <- run$parameters[[1L]]
  errors <- run$standard_errors[[1L]]
  take <- function(n) {
    stopifnot(length(values) >= n)
    taken <- list(value = values[seq_len(n)], se = errors[seq_len(n)])
    values <<- values[-seq_len(n)]
    errors <<- errors[-seq_len(n)]
    taken
  }
  based <- function(taken) part(c(0, taken$value), c(0, taken$se))
  variances <- function(taken) list(value = 0.5 * log(taken$value),
                                    se = taken$se / (2 * taken$value))
  n_classes <- if (model %in% c("lca3", "lca3x")) 3L else 2L
  classes <- seq_len(n_classes)
  natural <- list()
  if (identical(model, "regg")) {
    natural$group <- based(take(1L))
    logits <- take(2L)
    natural$logit <- part(cbind(0, logits$value), cbind(0, logits$se))
  } else {
    logits <- based(take(n_classes - 1L))
    natural$logit <- part(matrix(logits$value, 1L), matrix(logits$se, 1L))
  }
  if (!model %in% c("rega", "regg")) natural$loading <- based(take(n_classes - 1L))
  if (identical(model, "lca3x")) natural$slopes <- list(x = based(take(2L)))
  if (model %in% c("lca2", "lca3", "lca3x")) {
    taken <- take(6L * n_classes)
    natural$block <- block_rows(
      sprintf("response.%s.class_%d.1", rep(items, each = n_classes), rep(classes, 6L)),
      taken$value, taken$se)
  } else if (identical(model, "lpa")) {
    means <- take(8L)
    spread <- variances(take(8L))
    cells <- sprintf("y%d.class_%d", rep(1:4, each = 2L), rep(1:2, 4L))
    natural$block <- rbind(block_rows(paste0("mean.", cells), means$value, means$se),
                           block_rows(paste0("log_sd.", cells), spread$value, spread$se))
  } else {
    intercepts <- take(2L)
    slopes <- take(2L)
    shared <- if (identical(model, "regg")) NULL else take(1L)
    tau <- take(1L)
    spread <- variances(take(2L))
    natural$tau <- part(tau$value, tau$se)
    natural$block <- rbind(
      block_rows(sprintf("coefficient.(Intercept).class_%d", 1:2), intercepts$value, intercepts$se),
      block_rows(sprintf("coefficient.x.class_%d", 1:2), slopes$value, slopes$se),
      if (!is.null(shared)) block_rows("coefficient.w", shared$value, shared$se),
      block_rows(sprintf("log_sd.class_%d", 1:2), spread$value, spread$se))
  }
  stopifnot("every Latent GOLD parameter is read" = length(values) == 0L)
  natural
}

# Mplus: the last class the reference; thresholds are minus latents' logits; a
# variance of the class logit is the square of latents' loading; f BY c#1@1
# c#2 with variance psi gives the loadings sqrt(psi) (1, l, 0) and f ON w the
# slope b = beta / sqrt(psi) of latents' standard normal effect.
natural_mplus <- function(model, rows) {
  one <- function(header, name, class = NULL, level = NULL, column = "estimate") {
    keep <- rows$header %in% header & toupper(rows$name) == name
    if (!is.null(class)) keep <- keep & rows$class == class_tag(class)
    if (!is.null(level)) keep <- keep & rows$level == level
    stopifnot("the Mplus parameter is in the output" = any(keep))
    rows[[column]][which(keep)[[1L]]]
  }
  both <- function(...) list(value = one(...), se = one(..., column = "se"))
  log_sd <- function(variance) list(value = 0.5 * log(variance$value),
                                    se = variance$se / (2 * variance$value))
  sd_of <- function(variance) list(value = sqrt(variance$value),
                                   se = variance$se / (2 * sqrt(variance$value)))
  stack <- function(name, parts) {
    block_rows(name, vapply(parts, `[[`, 0, "value"), vapply(parts, `[[`, 0, "se"))
  }
  n_classes <- if (model %in% c("lca3", "ex106")) 3L else 2L
  classes <- seq_len(n_classes)
  free <- classes[-n_classes]
  natural <- list()
  # Mplus prints the logits as means, or as intercepts when they are regressed.
  intercept_header <- c("Means", "Intercepts")
  # With group classes the sections are the patterns "cb.c"; the first serves.
  class_tag <- function(k) if (identical(model, "regg")) sprintf("1.%d", k) else as.character(k)
  if (identical(model, "regg")) {
    group <- both("Means", "CB#1")
    natural$group <- part(c(group$value, 0), c(group$se, 0))
    # c ON cb: the logit of class 1 is the intercept in the last group class
    # and the intercept plus the slope in the first.
    intercept <- both(intercept_header, "C#1")
    slope <- both("C#1.ON", "CB#1")
    natural$logit <- part(rbind(c(intercept$value + slope$value, 0), c(intercept$value, 0)),
                          rbind(c(NA_real_, 0), c(intercept$se, 0)))
  } else {
    logits <- lapply(free, function(k) both(intercept_header, sprintf("C#%d", k)))
    natural$logit <- part(matrix(c(vapply(logits, `[[`, 0, "value"), 0), 1L),
                          matrix(c(vapply(logits, `[[`, 0, "se"), 0), 1L))
  }
  if (model %in% c("lca3", "ex106")) {
    psi <- sd_of(both(if (identical(model, "ex106")) "Residual.Variances" else "Variances", "F"))
    second <- one("F.BY", "C#2")
    natural$loading <- part(psi$value * c(1, second, 0), c(psi$se, NA_real_, 0))
  } else if (model %in% c("lpa", "lca2", "regb", "ex101")) {
    psi <- sd_of(both(if (identical(model, "ex101")) "Residual.Variances" else "Variances", "C#1"))
    natural$loading <- part(c(psi$value, 0), c(psi$se, 0))
  }
  if (identical(model, "ex106")) {
    slopes <- lapply(free, function(k) both(sprintf("C#%d.ON", k), "X"))
    natural$slopes <- list(x = part(c(vapply(slopes, `[[`, 0, "value"), 0),
                                    c(vapply(slopes, `[[`, 0, "se"), 0)))
    natural$factor_slopes <- part(c(w = one("F.ON", "W") / psi$value), c(w = NA_real_))
  }
  if (identical(model, "ex101")) {
    natural$slopes <- lapply(c(x1 = "X1", w = "W"), function(name) {
      slope <- both("C#1.ON", name)
      part(c(slope$value, 0), c(slope$se, 0))
    })
  }
  if (model %in% c("lca2", "lca3", "ex106")) {
    cells <- expand.grid(class = classes, item = toupper(items))
    thresholds <- Map(function(item, class) both("Thresholds", paste0(item, "$1"), class),
                      as.character(cells$item), cells$class)
    natural$block <- block_rows(
      sprintf("response.%s.class_%d.1", tolower(cells$item), cells$class),
      -vapply(thresholds, `[[`, 0, "value"), vapply(thresholds, `[[`, 0, "se"))
  } else if (identical(model, "lpa")) {
    cells <- expand.grid(class = classes, item = paste0("Y", 1:4))
    means <- Map(function(item, class) both("Means", item, class),
                 as.character(cells$item), cells$class)
    spread <- Map(function(item, class) log_sd(both("Variances", item, class)),
                  as.character(cells$item), cells$class)
    tags <- sprintf("%s.class_%d", tolower(cells$item), cells$class)
    natural$block <- rbind(stack(paste0("mean.", tags), means),
                           stack(paste0("log_sd.", tags), spread))
  } else {
    varying <- if (identical(model, "ex101")) "X2" else "X"
    natural$tau <- sd_of(both(c("Residual.Variances", "Variances"), "Y", level = "Between"))
    natural$block <- rbind(
      stack(sprintf("coefficient.(Intercept).class_%d", classes),
            lapply(classes, function(k) both(c("Intercepts", "Means"), "Y", k, level = "Between"))),
      stack(sprintf("coefficient.%s.class_%d", tolower(varying), classes),
            lapply(classes, function(k) both("Y.ON", varying, k))),
      if (identical(model, "ex101")) stack("coefficient.x1", list(both("Y.ON", "X1"))),
      if (!identical(model, "regg")) stack("coefficient.w", list(both("Y.ON", "W"))),
      stack(sprintf("log_sd.class_%d", classes),
            lapply(classes, function(k) {
              log_sd(both("Residual.Variances", "Y", k, level = "Within"))
            })))
  }
  natural
}

# Every ordering of 1..n.
orderings <- function(n) {
  if (n == 1L) return(list(1L))
  unlist(lapply(seq_len(n), function(first) {
    lapply(orderings(n - 1L), function(rest) c(first, seq_len(n)[-first][rest]))
  }), recursive = FALSE)
}

# `natural` as latents' packed vector when latents' class k is the
# reference's class classes[k] (and group class g its groups[g]): the logits
# are taken against latents' reference class. A standard error survives when
# the reference's own reference class is latents' too, or with two classes
# (the logit changes sign only).
carry <- function(fit, natural, classes, groups) {
  spec <- fit$spec
  theta <- se <- stats::setNames(rep(NA_real_, length(spec$names)), spec$names)
  put <- function(name, value, error) {
    stopifnot("the parameter is latents'" = all(name %in% spec$names))
    theta[name] <<- value
    se[name] <<- error
  }
  base <- classes[[spec$reference]]
  rebase <- function(piece) {
    value <- piece$value[classes] - piece$value[[base]]
    error <- if (isTRUE(piece$se[[base]] == 0)) {
      piece$se[classes]
    } else if (length(classes) == 2L) {
      rev(piece$se[classes])
    } else {
      rep(NA_real_, length(classes))
    }
    list(value = value[spec$free], se = error[spec$free])
  }
  tag <- if (spec$n_group_classes > 1L) sprintf(".group_class_%d", seq_along(groups)) else ""
  invisible(lapply(seq_along(groups), function(g) {
    row <- rebase(list(value = natural$logit$value[groups[[g]], ],
                       se = natural$logit$se[groups[[g]], ]))
    put(sprintf("membership.(Intercept).class_%d%s", spec$free, tag[[g]]), row$value, row$se)
  }))
  invisible(lapply(names(natural$slopes), function(term) {
    row <- rebase(natural$slopes[[term]])
    put(sprintf("membership.%s.class_%d", term, spec$free), row$value, row$se)
  }))
  if (!is.null(natural$loading)) {
    row <- rebase(natural$loading)
    put(sprintf("random.membership.class_%d", spec$free), row$value, row$se)
  }
  if (!is.null(natural$factor_slopes)) {
    put(paste0("random.membership.", names(natural$factor_slopes$value)),
        natural$factor_slopes$value, natural$factor_slopes$se)
  }
  if (!is.null(natural$group)) {
    value <- natural$group$value[groups] - natural$group$value[[groups[[1L]]]]
    # Two group classes: the logit changes sign only.
    put(sprintf("group.(Intercept).group_class_%d", seq_along(groups)[-1L]), value[-1L],
        max(natural$group$se))
  }
  if (!is.null(natural$tau)) put("random.intercept", natural$tau$value, natural$tau$se)
  # Class c of the reference is latents' class match(c, classes).
  renamed <- natural$block$name
  labelled <- regmatches(renamed, regexpr("class_[0-9]+", renamed))
  regmatches(renamed, regexpr("class_[0-9]+", renamed)) <-
    sprintf("class_%d", match(as.integer(sub("class_", "", labelled)), classes))
  put(renamed, natural$block$value, natural$block$se)
  stopifnot("every latents parameter has a reference value" = !anyNA(theta))
  list(theta = theta, se = se, block = renamed)
}

# The pairing of classes (and group classes) under which the reference's
# class-specific parameters are closest to latents', with the random effects'
# signs as latents reports them.
carried <- function(fit, natural) {
  estimates <- coef(fit)
  candidates <- unlist(lapply(orderings(fit$spec$n_classes), function(classes) {
    lapply(orderings(fit$spec$n_group_classes), function(groups) {
      carry(fit, natural, classes, groups)
    })
  }), recursive = FALSE)
  distance <- vapply(candidates, function(candidate) {
    logits <- grep("^membership\\.\\(Intercept\\)", names(estimates), value = TRUE)
    sum((candidate$theta[candidate$block] - estimates[candidate$block])^2) +
      1e-3 * sum((candidate$theta[logits] - estimates[logits])^2)
  }, numeric(1))
  best <- candidates[[which.min(distance)]]
  loadings <- grep("^random\\.membership\\.", names(estimates), value = TRUE)
  if (length(loadings) && sum(best$theta[loadings] * estimates[loadings]) < 0) {
    best$theta[loadings] <- -best$theta[loadings]
  }
  if ("random.intercept" %in% names(estimates)) {
    best$theta[["random.intercept"]] <- abs(best$theta[["random.intercept"]]) *
      (if (estimates[["random.intercept"]] < 0) -1 else 1)
  }
  best
}

# latents' log likelihood at `theta`: with its adaptive rule placed there, or
# (`points` given) under a non-adaptive product rule centred at 0, Latent
# GOLD's.
log_likelihood_at <- function(fit, theta, points = NULL) {
  spec <- fit$spec
  nodes <- if (is.null(points)) {
    latents:::.mlr_locate(spec, theta)
  } else {
    rows <- spec$n_clusters * spec$n_group_classes
    identity <- matrix(as.vector(diag(spec$n_random)), rows, spec$n_random^2, byrow = TRUE)
    latents:::.agh_nodes(matrix(0, rows, spec$n_random), identity,
                         latents:::.agh_rule(points, spec$n_random))
  }
  latents:::.mlr_evaluate(spec, unname(theta), nodes)$log_likelihood
}

compare_estimates <- function(fit, reference_values, reference, label, tolerance) {
  estimates <- coef(fit)
  invisible(lapply(names(estimates), function(name) {
    expect_reference(estimates[[name]], reference_values$theta[[name]], reference = reference,
                     covers = covers, tolerance = tolerance(name),
                     quantity = sprintf("estimate %s, %s", name, label))
  }))
}
compare_errors <- function(errors, reference_values, reference, label, relative, held = character(),
                           absolute = 0) {
  comparable <- setdiff(names(errors)[!is.na(reference_values$se[names(errors)])], held)
  invisible(lapply(comparable, function(name) {
    expect_reference(errors[[name]], reference_values$se[[name]], reference = reference,
                     covers = covers, tolerance = absolute + relative * reference_values$se[[name]],
                     quantity = sprintf("standard error %s, %s", name, label))
  }))
}

test_that("Latent GOLD's likelihood is latents' under its rule, and its maximum latents'", {
  skip_on_cran()
  runs <- latentgold$runs
  invisible(lapply(seq_len(nrow(runs)), function(i) {
    run <- runs[i, ]
    fit <- fit_of(run$model)
    theirs <- carried(fit, natural_latentgold(run$model, run))
    expect_reference(length(coef(fit)), run$n_parameters, reference = latentgold, covers = covers,
                     quantity = sprintf("number of free parameters, %s", run$run), tolerance = 0)
    expect_reference(log_likelihood_at(fit, theirs$theta, points = run$nodes), run$log_likelihood,
                     reference = latentgold, covers = covers, tolerance = 1e-6,
                     quantity = sprintf("log likelihood at Latent GOLD's estimates under its %d-node rule, %s",
                                        run$nodes, run$run))
    if (run$nodes < max(runs$nodes[runs$model == run$model])) return(invisible())
    # Latent GOLD's rule is not adaptive: its 15-node value is 0.115 above its
    # 50-node value in the random-intercept regression (the finer run is compared).
    # Shown: within 1.4e-4 at 50 nodes a factor, 6.9e-4 at 25 x 25 nodes
    # (regb); twice the first, one and a half times the second. regb is
    # latents' whole rule of 15 x 15 adaptive nodes, 1.2e-3 below the integral
    # at its estimates (a rule of 60 x 60, and one of 100 x 100 nodes at the
    # prior: -1944.60137); with the corner nodes dropped, as before the
    # review of 2026-12-13, it was 1.7e-3 below and 1.1e-3 from Latent GOLD.
    two_factors <- identical(run$model, "regb")
    expect_reference(as.numeric(logLik(fit)), run$log_likelihood, reference = latentgold,
                     covers = covers, tolerance = if (two_factors) 1.1e-3 else 3e-4,
                     quantity = sprintf("maximized log likelihood, %s", run$run),
                     note = sprintf("latents: adaptive rule; Latent GOLD: %d non-adaptive nodes a factor",
                                    run$nodes))
    # Estimates shown within 1.5e-4 (3.0e-4 for regb), observed standard
    # errors within 7.5e-4 of their size (1.8e-3 for regb): twice that.
    compare_estimates(fit, theirs, latentgold, run$run,
                      function(name) if (two_factors) 6e-4 else 3e-4)
    compare_errors(sqrt(diag(vcov(fit))), theirs, latentgold, run$run,
                   relative = if (two_factors) 4e-3 else 1.5e-3)
  }))
})

# Compares a fit with one Mplus run. Mplus prints three decimals: half a unit
# of the third (5e-4) is allowed beside each margin. Shown in comparison.txt:
# * log likelihood: within 1.0e-3 of the 40-point runs (tolerance 1.6e-3) and
#   1.6e-3 of the Demo's 15-point runs (2.5e-3); 3.4e-3 for example 10.1, a
#   15-point run of the full program (5e-3);
# * latents' maximum less its likelihood at Mplus's printed estimates, which
#   may not be negative: up to 2.6e-4 (40 points; within [0, 6e-4]), 1.4e-3
#   (15 points; [0, 3e-3]) and 3.8e-3 (example 10.1; [0, 6e-3]);
# * estimates: within 0.014 robust standard errors of the 40-point runs
#   (5e-4 + 0.02 se) and 0.034 of the 15-point runs (5e-4 + 0.045 se);
# * standard errors: ratios in [0.994, 1.010] (40 points; 5e-4 + 1.5%) and
#   [0.987, 1.037] (15 points; 5e-4 + 4.5%).
# Three known differences, each with its cause and an upper bound: Mplus's
# log likelihood of regg, the Demo's 15-point run of lca3, and the boundary
# of example 10.1.
test_that("Mplus's two-level mixtures with random effects are reproduced", {
  skip_on_cran()
  # Example 10.1's random class logit has no spread: Mplus prints a variance
  # of 0.003 (standard error 0.003), latents the boundary.
  expect_warning(fit_of("ex101"), class = "latents_random_boundary")
  runs <- mplus$runs
  invisible(lapply(seq_len(nrow(runs)), function(i) {
    run <- runs[i, ]
    fit <- fit_of(run$model)
    rows <- mplus$parameters[mplus$parameters$run == run$run, ]
    theirs <- carried(fit, natural_mplus(run$model, rows))
    n_clusters <- fit$spec$n_clusters
    fine <- run$integration_points > 15L
    expect_reference(length(coef(fit)), run$n_parameters, reference = mplus, covers = covers,
                     quantity = sprintf("number of free parameters, %s", run$run), tolerance = 0)
    difference <- as.numeric(logLik(fit)) - run$log_likelihood
    if (identical(run$model, "regg")) {
      expect_known_difference(
        as.numeric(logLik(fit)), run$log_likelihood, reference = mplus, covers = covers,
        tolerance = 5e-3, quantity = sprintf("log likelihood, %s", run$run),
        reason = paste(
          "With between-level classes and a random intercept Mplus prints -1864.967 at 15",
          "and -1864.973 at 40 integration points at estimates equal to latents' (compared",
          "below). latents' -1864.9472 is the value of stats::integrate() cluster by cluster",
          "at those estimates (-1864.9472) and of Latent GOLD at 50 nodes (-1864.9473)."))
      # Shown: 0.020 and 0.026 above Mplus; never below it.
      expect_gt(difference, 0)
      expect_lt(difference, 0.04)
    } else if (identical(run$run, "lca3")) {
      expect_known_difference(
        as.numeric(logLik(fit)), run$log_likelihood, reference = mplus, covers = covers,
        tolerance = 2.5e-3, quantity = sprintf("log likelihood, %s", run$run),
        reason = paste(
          "The Demo's 15-point run of the three-class model stops 0.012 below the maximum",
          "that its 40-point run (lca3_fine) and Latent GOLD reach with latents."))
      expect_gt(difference, 0)
      expect_lt(difference, 0.02)
    } else {
      expect_reference(as.numeric(logLik(fit)), run$log_likelihood, reference = mplus,
                       covers = covers,
                       # regb: Mplus prints -1944.604 at 15 and at 40 points, 2.6e-3
                       # below the integral at latents' estimates (-1944.60137);
                       # latents' 15 x 15 rule is 1.2e-3 below it, so 1.4e-3 apart.
                       tolerance = if (fine) 1.6e-3 else if (identical(run$model, "ex101")) 5e-3 else 2.5e-3,
                       quantity = sprintf("log likelihood, %s", run$run),
                       note = sprintf("Mplus integrates with %d adaptive points and prints three decimals",
                                      run$integration_points))
    }
    gap <- as.numeric(logLik(fit)) - log_likelihood_at(fit, theirs$theta)
    gap_quantity <- sprintf("latents' maximum less its likelihood at Mplus's estimates, %s", run$run)
    if (identical(run$run, "lca3")) {
      expect_known_difference(
        gap, 1.5e-3, reference = mplus, covers = covers, tolerance = 1.5e-3,
        quantity = gap_quantity,
        reason = paste(
          "The Demo's 15-point run of the three-class model stops 0.012 below the maximum",
          "(a loading of -3.1 with standard error 7.3); its 40-point run (lca3_fine,",
          "compared in full) and Latent GOLD reach latents' maximum."))
      # Shown: 0.0116. Its estimates and standard errors are compared in the
      # 40-point run only.
      expect_lt(gap, 0.02)
      return(invisible())
    }
    half_gap <- if (fine) 3e-4 else if (identical(run$model, "ex101")) 3e-3 else 1.5e-3
    expect_reference(gap, half_gap, reference = mplus, covers = covers, tolerance = half_gap,
                     quantity = gap_quantity,
                     note = sprintf("within [0, %g]: Mplus's printed point (three decimals) is no higher than latents' maximum",
                                    2 * half_gap))
    robust <- sqrt(diag(vcov(fit, type = "robust"))) * sqrt((n_clusters - 1) / n_clusters)
    estimates <- coef(fit)
    invisible(lapply(setdiff(names(estimates), fit$held), function(name) {
      expect_reference(estimates[[name]], theirs$theta[[name]], reference = mplus, covers = covers,
                       tolerance = 5e-4 + (if (fine) 0.02 else 0.045) * robust[[name]],
                       quantity = sprintf("estimate %s, %s", name, run$run))
    }))
    invisible(lapply(fit$held, function(name) {
      expect_known_difference(
        estimates[[name]], theirs$theta[[name]], reference = mplus, covers = covers,
        tolerance = 1e-3, quantity = sprintf("estimate %s, %s", name, run$run),
        reason = paste(
          "The standard deviation of a random effect without spread: latents reports the",
          "boundary 0, Mplus a variance of 0.003 with standard error 0.003; latents'",
          "likelihood at Mplus's point is no higher than at the boundary."))
      # Shown: sqrt(0.003) = 0.055.
      expect_lt(abs(estimates[[name]] - theirs$theta[[name]]), 0.08)
    }))
    compare_errors(robust, theirs, mplus, run$run, relative = if (fine) 0.015 else 0.045,
                   held = fit$held, absolute = 5e-4)
  }))
})

test_that("a one-class random intercept is lmer's maximum likelihood fit", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  data <- random_data("rega")
  fit <- mixture_regression(y ~ x + w, data, n_classes = 1, id = "clus", random = "intercept",
                            n_starts = 1, seed = 1)
  mixed <- lme4::lmer(y ~ x + w + (1 | clus), data, REML = FALSE,
                      control = lme4::lmerControl(optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-12)))
  estimates <- coef(fit)
  expect_reference(as.numeric(logLik(fit)), as.numeric(stats::logLik(mixed)), reference = "lme4",
                   covers = covers, tolerance = 1e-6, quantity = "log likelihood, one class")
  expect_reference(unname(estimates[c("coefficient.(Intercept).class_1", "coefficient.x.class_1",
                                      "coefficient.w.class_1")]),
                   unname(lme4::fixef(mixed)), reference = "lme4", covers = covers,
                   tolerance = 1e-4, quantity = "fixed effects, one class")
  spread <- as.data.frame(lme4::VarCorr(mixed))
  expect_reference(c(abs(estimates[["random.intercept"]]), exp(estimates[["log_sd.class_1"]])),
                   spread$sdcor, reference = "lme4", covers = covers, tolerance = 1e-4,
                   quantity = "standard deviations of the random intercept and the residual")
  expect_reference(unname(sqrt(diag(vcov(fit)))[c("coefficient.(Intercept).class_1",
                                                  "coefficient.x.class_1",
                                                  "coefficient.w.class_1")]),
                   unname(sqrt(diag(as.matrix(stats::vcov(mixed))))), reference = "lme4",
                   covers = covers, tolerance = 1e-3, measure = "relative",
                   quantity = "standard errors of the fixed effects, one class")
})
