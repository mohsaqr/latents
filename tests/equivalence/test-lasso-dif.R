# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lca(penalty = "lasso"): a latent class model with covariates z on class
# membership and a direct effect b_jp of every covariate on every binary
# indicator, equal across classes,
#
#   P(class k | z) = multinomial logit, g_k0 + g_k' z (g_1 = 0),
#   logit P(u_j = 1 | k, z) = a_jk + b_j' z,
#
# maximising l(theta) / n - lambda * sum |b_jp| at standardised covariates
# (mean 0, standard deviation 1 with divisor n). References:
#
# - independent: the log likelihood of every point of the path, the effects on
#   the raw scale, BIC and its choice, written from that definition in base R;
# - independent: the Karush-Kuhn-Tucker conditions of the penalised likelihood,
#   with the gradient of the likelihood above taken by numDeriv;
# - independent: the same penalised likelihood maximised by stats::optim()
#   (L-BFGS-B on b = p - m, p, m >= 0, where the penalty is linear);
# - glmnet: with one class the model is one L1-penalised logistic regression
#   per indicator, with glmnet's own scaling of the penalty;
# - independent: recovery at lambda = 0 of the effects of a base R generator,
#   three seeds, and the true effect in the set BIC selects;
# - Mplus 9.1.1 and Latent GOLD 6.1 at lambda = 0, the model with every direct
#   effect by maximum likelihood (fixtures/make-lasso-dif.R), three datasets.
#
# Neither Mplus nor Latent GOLD has an L1 penalty on maximum likelihood, so
# neither fits a penalised point of the path. regDIF penalises DIF in an item
# response model with a continuous trait, which is not a latent class model.
# No published example of this screen in a latent class model exists (Belzak
# and Bauer 2020 and Tutz and Schauberger 2015 are item response models).

ld_covers <- c("lca()", "as.data.frame.latents_lasso_dif()")

ld_data <- function(name) {
  utils::read.delim(reference_data(sprintf("data/lasso-dif-%s.dat", name)))
}

# Classes, and the penalties of the path (NULL: the grid lca() chooses).
ld_cases <- list(l1 = list(n_classes = 2L, lambda = NULL),
                 l2 = list(n_classes = 2L, lambda = c(0.08, 0.04, 0.02, 0.01)),
                 l3 = list(n_classes = 3L, lambda = c(0.06, 0.03, 0.015)))

ld_columns <- function(data) {
  list(items = grep("^u[0-9]+$", names(data), value = TRUE),
       covariates = grep("^u[0-9]+$", names(data), value = TRUE, invert = TRUE))
}

# A screen, converged to 1e-9 in the Karush-Kuhn-Tucker conditions.
ld_screen_of <- function(data, n_classes, lambda) {
  columns <- ld_columns(data)
  quietly(lca(data, columns$items, n_classes, profile_covariates = columns$covariates,
              penalty = "lasso", lambda = lambda, n_starts = 10, seed = 1, tol = 1e-9))
}

# The screens of the stored datasets, kept for the blocks that follow.
ld_screen <- local({
  kept <- list()
  function(name, lambda = ld_cases[[name]]$lambda) {
    key <- paste(name, paste(format(lambda, digits = 15), collapse = " "))
    if (is.null(kept[[key]])) {
      kept[[key]] <<- ld_screen_of(ld_data(name), ld_cases[[name]]$n_classes, lambda)
    }
    kept[[key]]
  }
})

# ---- the model, from its definition ----------------------------------------

# The responses, the covariates standardised with divisor n, and their
# standard deviations.
ld_design <- function(data) {
  columns <- ld_columns(data)
  raw <- as.matrix(data[columns$covariates])
  centred <- sweep(raw, 2L, colMeans(raw))
  scale <- sqrt(colMeans(centred^2))
  list(u = as.matrix(data[columns$items]), z = sweep(centred, 2L, scale, "/"), scale = scale,
       items = columns$items, covariates = columns$covariates)
}

# sum_i log sum_k P(k | z_i) prod_j P(u_ij | k, z_i). `theta`: intercepts
# (items x classes), effects (items x covariates), membership ((1 +
# covariates) x classes, first column zero).
ld_log_likelihood <- function(theta, u, z) {
  linear <- cbind(1, z) %*% theta$membership
  prior <- exp(linear) / rowSums(exp(linear))
  shift <- z %*% t(theta$effects)
  per_class <- vapply(seq_len(ncol(prior)), function(k) {
    probability <- stats::plogis(sweep(shift, 2L, theta$intercepts[, k], "+"))
    prior[, k] * exp(rowSums(log(ifelse(u == 1, probability, 1 - probability))))
  }, numeric(nrow(u)))
  sum(log(rowSums(per_class)))
}

ld_pack <- function(theta) {
  c(theta$intercepts, theta$effects, theta$membership[, -1L])
}

ld_unpack <- function(vector, n_items, n_covariates, n_classes) {
  at <- cumsum(c(n_items * n_classes, n_items * n_covariates))
  list(intercepts = matrix(vector[seq_len(at[[1L]])], n_items, n_classes),
       effects = matrix(vector[seq.int(at[[1L]] + 1L, at[[2L]])], n_items, n_covariates),
       membership = cbind(0, matrix(vector[-seq_len(at[[2L]])], 1L + n_covariates,
                                    n_classes - 1L)))
}

ld_names <- function(design, n_classes) {
  c(sprintf("intercept %s class %d", rep(design$items, n_classes),
            rep(seq_len(n_classes), each = length(design$items))),
    sprintf("effect %s on %s", rep(design$items, length(design$covariates)),
            rep(design$covariates, each = length(design$items))),
    sprintf("membership %s class %d", rep(c("(Intercept)", design$covariates), n_classes - 1L),
            rep(seq_len(n_classes)[-1L], each = 1L + length(design$covariates))))
}

ld_label <- function(lambda) sprintf("lambda %s", format(lambda, digits = 6))

test_that("the path's log likelihoods, raw effects, BIC and choice follow the definition", {
  invisible(lapply(names(ld_cases), function(name) {
    data <- ld_data(name)
    design <- ld_design(data)
    n_classes <- ld_cases[[name]]$n_classes
    screen <- ld_screen(name)
    path <- as.data.frame(screen, what = "path")
    reference <- paste("independent: sum over units of the log of sum over classes of",
                       "P(class | z) prod_j P(u_j | class, z), in base R")
    log_likelihood <- vapply(screen$standardized, ld_log_likelihood, numeric(1L),
                             u = design$u, z = design$z)
    expect_reference(path$log_likelihood, log_likelihood, reference = reference,
                     covers = ld_covers,
                     quantity = sprintf("log likelihood of each point of the path, %s", name),
                     tolerance = 1e-10, measure = "relative", key = ld_label(path$lambda))
    # An effect on the raw scale is the standardised one over the covariate's
    # standard deviation (divisor n).
    expected <- do.call(rbind, lapply(seq_along(path$lambda), function(index) {
      raw <- sweep(screen$standardized[[index]]$effects, 2L, design$scale, "/")
      data.frame(lambda = path$lambda[[index]],
                 indicator = rep(design$items, times = length(design$covariates)),
                 covariate = rep(design$covariates, each = length(design$items)),
                 estimate = as.vector(raw))
    }))
    expect_reference(as.data.frame(screen), expected,
                     reference = "independent: b / sd(covariate), divisor n, in base R",
                     covers = ld_covers,
                     quantity = sprintf("direct effects on the raw scale, %s", name),
                     tolerance = 1e-12, key = c("lambda", "indicator", "covariate"))
    # BIC counts the non-zero effects beside the intercepts and the
    # membership logits (Zou, Hastie and Tibshirani 2007).
    df <- vapply(screen$standardized, function(theta) sum(theta$effects != 0), numeric(1L))
    n_base <- length(design$items) * n_classes +
      (n_classes - 1L) * (1L + length(design$covariates))
    bic <- -2 * log_likelihood + (n_base + df) * log(nrow(data))
    reference <- "independent: -2 log likelihood + (free parameters + non-zero effects) log n"
    expect_reference(path$n_parameters, n_base + df, reference = reference, covers = ld_covers,
                     quantity = sprintf("parameters counted at each point of the path, %s", name),
                     tolerance = 0, key = ld_label(path$lambda))
    expect_reference(path$bic, bic, reference = reference, covers = ld_covers,
                     quantity = sprintf("BIC of each point of the path, %s", name),
                     tolerance = 1e-10, measure = "relative", key = ld_label(path$lambda))
    expect_reference(screen$lambda, path$lambda[[which.min(bic)]], reference = reference,
                     covers = ld_covers, quantity = sprintf("the lambda BIC chooses, %s", name),
                     tolerance = 0)
    chosen <- expected[expected$lambda == path$lambda[[which.min(bic)]] & expected$estimate != 0,
                       c("indicator", "covariate", "estimate")]
    expect_reference(as.data.frame(screen, what = "selected"), chosen, reference = reference,
                     covers = ld_covers,
                     quantity = sprintf("the effects selected at the chosen lambda, %s", name),
                     tolerance = 1e-12, key = c("indicator", "covariate"))
  }))
})

test_that("every point of the path satisfies the Karush-Kuhn-Tucker conditions", {
  skip_without_reference("numDeriv")
  invisible(lapply(names(ld_cases), function(name) {
    data <- ld_data(name)
    design <- ld_design(data)
    n_classes <- ld_cases[[name]]$n_classes
    screen <- ld_screen(name)
    path <- as.data.frame(screen, what = "path")
    # Every fifth point of the grid of 20; every point of a shorter path.
    points <- if (nrow(path) > 5L) seq.int(5L, nrow(path), by = 5L) else seq_len(nrow(path))
    n_items <- length(design$items)
    n_covariates <- length(design$covariates)
    is_effect <- seq_len(n_items * n_covariates) + n_items * n_classes
    scores <- lapply(points, function(index) {
      theta <- screen$standardized[[index]]
      # The gradient of the log likelihood per observation.
      gradient <- numDeriv::grad(function(vector) {
        ld_log_likelihood(ld_unpack(vector, n_items, n_covariates, n_classes), design$u,
                          design$z) / nrow(data)
      }, ld_pack(theta))
      names(gradient) <- sprintf("%s, %s", ld_label(path$lambda[[index]]),
                                 ld_names(design, n_classes))
      effect <- as.vector(theta$effects)
      list(free = gradient[-is_effect], score = gradient[is_effect], effect = effect,
           lambda = path$lambda[[index]])
    })
    part <- function(f) do.call(c, lapply(scores, f))
    reference <- paste("independent: Karush-Kuhn-Tucker conditions of l / n - lambda sum |b|,",
                       "gradient of the base R likelihood by numDeriv")
    # The screen stops at 1e-9 in these conditions and numDeriv's Richardson
    # gradient is good to about 1e-9 here: 1e-7, fixed before the first run.
    free <- part(function(score) score$free)
    expect_reference(free, stats::setNames(numeric(length(free)), names(free)),
                     reference = reference, covers = ld_covers,
                     quantity = sprintf("score of intercepts and membership logits, %s", name),
                     tolerance = 1e-7)
    active <- part(function(score) score$score[score$effect != 0])
    expect_reference(active,
                     part(function(score) {
                       (score$lambda * sign(score$effect))[score$effect != 0]
                     }) |> stats::setNames(names(active)),
                     reference = reference, covers = ld_covers,
                     quantity = sprintf("score of a non-zero effect is lambda sign(b), %s", name),
                     tolerance = 1e-7)
    excess <- part(function(score) {
      (pmax(abs(score$score) - score$lambda, 0))[score$effect == 0]
    })
    expect_reference(excess, stats::setNames(numeric(length(excess)), names(excess)),
                     reference = reference, covers = ld_covers,
                     quantity = sprintf("score of a zero effect beyond lambda, %s", name),
                     tolerance = 1e-7)
  }))
  # lambda_max, the smallest penalty without an effect: the largest absolute
  # score of an effect at the fit without direct effects, which is the first
  # point of the chosen grid.
  design <- ld_design(ld_data("l1"))
  screen <- ld_screen("l1")
  theta <- screen$standardized[[1L]]
  gradient <- numDeriv::grad(function(vector) {
    ld_log_likelihood(ld_unpack(vector, 5L, 2L, 2L), design$u, design$z) / nrow(design$u)
  }, ld_pack(theta))
  expect_reference(screen$lambda_max, max(abs(gradient[10L + seq_len(10L)])),
                   reference = paste("independent: largest absolute score of an effect at the fit",
                                     "without direct effects, gradient by numDeriv"),
                   covers = ld_covers, quantity = "lambda_max, l1", tolerance = 1e-7)
})

test_that("a point of the path is the maximum stats::optim() finds for the same objective", {
  skip_without_reference("numDeriv")
  cases <- list(list(name = "l1", lambda = c(0.05, 0.02)), list(name = "l2", lambda = c(0.04, 0.01)))
  invisible(lapply(cases, function(case) {
    data <- ld_data(case$name)
    design <- ld_design(data)
    n <- nrow(data)
    n_items <- length(design$items)
    n_covariates <- length(design$covariates)
    screen <- ld_screen(case$name, lambda = case$lambda)
    path <- as.data.frame(screen, what = "path")
    n_effects <- n_items * n_covariates
    is_effect <- seq_len(n_effects) + n_items * 2L
    # b = p - m with p, m >= 0: the penalty lambda sum(p + m) is linear, and
    # the box-constrained problem is smooth.
    split <- function(vector) {
      c(vector[seq_len(n_items * 2L)],
        vector[is_effect] - vector[is_effect + n_effects],
        vector[-seq_len(n_items * 2L + 2L * n_effects)])
    }
    # A start that does not come from the screen: the items split at their
    # overall log odds, no effect, no covariate on membership.
    centre <- stats::qlogis(colMeans(design$u))
    start <- c(centre - 1, centre + 1, numeric(2L * n_effects), numeric(1L + n_covariates))
    lower <- rep(-Inf, length(start))
    lower[c(is_effect, is_effect + n_effects)] <- 0
    solved <- lapply(path$lambda, function(lambda) {
      objective <- function(vector) {
        -ld_log_likelihood(ld_unpack(split(vector), n_items, n_covariates, 2L), design$u,
                           design$z) / n +
          lambda * sum(vector[c(is_effect, is_effect + n_effects)])
      }
      found <- stats::optim(start, objective, gr = function(vector) numDeriv::grad(objective, vector),
                            method = "L-BFGS-B", lower = lower,
                            control = list(factr = 10, pgtol = 0, maxit = 5000))
      stopifnot("L-BFGS-B converged" = found$convergence == 0L)
      list(value = -found$value, effects = split(found$par)[is_effect])
    })
    penalised <- vapply(seq_along(path$lambda), function(index) {
      path$log_likelihood[[index]] / n -
        path$lambda[[index]] * sum(abs(screen$standardized[[index]]$effects))
    }, numeric(1L))
    reference <- paste("independent: l / n - lambda sum |b| maximised by stats::optim()",
                       "L-BFGS-B on b = p - m, likelihood in base R, gradient by numDeriv")
    # Two maxima of one objective, both stopped near machine precision in the
    # objective: 1e-9 relative for its value.
    expect_reference(penalised, vapply(solved, `[[`, numeric(1L), "value"), reference = reference,
                     covers = ld_covers,
                     quantity = sprintf("penalised log likelihood per observation, %s", case$name),
                     tolerance = 1e-9, measure = "relative", key = ld_label(path$lambda))
    names <- sprintf("%s on %s", rep(design$items, n_covariates),
                     rep(design$covariates, each = n_items))
    ours <- do.call(c, lapply(seq_along(path$lambda), function(index) {
      stats::setNames(as.vector(screen$standardized[[index]]$effects),
                      sprintf("%s, %s", ld_label(path$lambda[[index]]), names))
    }))
    theirs <- do.call(c, lapply(seq_along(path$lambda), function(index) {
      stats::setNames(solved[[index]]$effects,
                      sprintf("%s, %s", ld_label(path$lambda[[index]]), names))
    }))
    # A maximiser is determined to about the square root of the precision of
    # its objective: 1e-5, fixed before the first run.
    expect_reference(ours, theirs, reference = reference, covers = ld_covers,
                     quantity = sprintf("standardised direct effects, %s", case$name),
                     tolerance = 1e-5)
  }))
})

# ---- glmnet -----------------------------------------------------------------

test_that("with one class the screen is glmnet's lasso logistic regression of each item", {
  skip_without_reference("glmnet")
  lambda <- c(0.08, 0.04, 0.02, 0.005)
  invisible(lapply(c("l1", "l2"), function(name) {
    design <- ld_design(ld_data(name))
    n_items <- length(design$items)
    n_covariates <- length(design$covariates)
    # lca() fits two or more classes; the engine behind it takes one. Each
    # penalty is fitted from the same start: no effect, the overall log odds.
    start <- list(intercepts = matrix(stats::qlogis(colMeans(design$u)), n_items, 1L),
                  effects = matrix(0, n_items, n_covariates),
                  membership = matrix(0, 1L + n_covariates, 1L))
    ours <- lapply(lambda, function(penalty) {
      latents:::.latents_lasso_fit(design$u, design$z, start, penalty, tol = 1e-10,
                                   max_iter = 20000L)$theta
    })
    # glmnet minimises -l / n + lambda sum |b|: the same objective. Its
    # standardisation is turned off; the covariates are standardised already.
    theirs <- lapply(seq_len(n_items), function(j) {
      as.matrix(stats::coef(glmnet::glmnet(design$z, design$u[, j], family = "binomial",
                                           alpha = 1, lambda = lambda, standardize = FALSE,
                                           control = list(thresh = 1e-14, maxit = 1e6))))
    })
    cell <- expand.grid(covariate = design$covariates, item = design$items,
                        lambda = ld_label(lambda), stringsAsFactors = FALSE)
    key <- sprintf("%s, %s on %s", cell$lambda, cell$item, cell$covariate)
    # glmnet's coordinate descent stops on the change of its objective
    # (thresh = 1e-14): 1e-6 on a coefficient, fixed before the first run.
    expect_reference(
      do.call(c, lapply(ours, function(theta) as.vector(t(theta$effects)))),
      do.call(c, lapply(seq_along(lambda), function(index) {
        do.call(c, lapply(theirs, function(coefficients) coefficients[-1L, index]))
      })),
      reference = "glmnet", covers = "lca()",
      quantity = sprintf("standardised effects of the one-class engine, %s", name),
      tolerance = 1e-6, key = key)
    expect_reference(
      do.call(c, lapply(ours, function(theta) theta$intercepts[, 1L])),
      do.call(c, lapply(seq_along(lambda), function(index) {
        vapply(theirs, function(coefficients) coefficients[1L, index], numeric(1L))
      })),
      reference = "glmnet", covers = "lca()",
      quantity = sprintf("intercepts of the one-class engine, %s", name), tolerance = 1e-6,
      key = sprintf("%s, %s", rep(ld_label(lambda), each = n_items), rep(design$items, length(lambda))))
  }))
})

# ---- recovery ---------------------------------------------------------------

ld_recovery <- list(
  n = 2000L, seeds = c(101L, 102L, 103L),
  membership = cbind(0, c(0, 0.5, 0)),
  yes = cbind(c(.2, .2, .8, .2, .2), c(.8, .8, .2, .8, .8)),
  effects = rbind(c(0, 0), c(0, 0), c(0, 0), c(0, 0), c(1, 0)))

# The generator, from the model's definition: covariates, a class from its
# multinomial logit, then each item from its logit with the direct effects.
ld_draw <- function(seed, design) {
  withr::with_seed(seed, {
    x <- cbind(z = stats::rnorm(design$n), w = stats::rnorm(design$n))
    linear <- cbind(1, x) %*% design$membership
    prior <- exp(linear) / rowSums(exp(linear))
    class <- 1L + (stats::runif(design$n) > prior[, 1L])
    items <- lapply(seq_len(nrow(design$yes)), function(j) {
      stats::rbinom(design$n, 1L, stats::plogis(stats::qlogis(design$yes[j, class]) +
                                                  drop(x %*% design$effects[j, ])))
    })
    cbind(as.data.frame(x), stats::setNames(as.data.frame(items), paste0("u", seq_along(items))))
  })
}

test_that("the direct effects of data drawn from the model are recovered and selected", {
  skip_without_reference("numDeriv")
  design <- ld_recovery
  invisible(lapply(design$seeds, function(seed) {
    data <- ld_draw(seed, design)
    prepared <- ld_design(data)
    unpenalised <- ld_screen_of(data, 2L, lambda = 0)
    theta <- unpenalised$standardized[[1L]]
    # Standard errors of the standardised effects from the observed
    # information of the base R likelihood; a raw effect is b / sd.
    hessian <- numDeriv::hessian(function(vector) {
      ld_log_likelihood(ld_unpack(vector, 5L, 2L, 2L), prepared$u, prepared$z)
    }, ld_pack(theta))
    errors <- matrix(sqrt(diag(solve(-hessian)))[10L + seq_len(10L)], 5L, 2L)
    errors <- sweep(errors, 2L, prepared$scale, "/")
    effects <- as.data.frame(unpenalised)
    invisible(lapply(seq_len(nrow(effects)), function(row) {
      item <- match(effects$indicator[[row]], prepared$items)
      covariate <- match(effects$covariate[[row]], prepared$covariates)
      expect_reference(
        effects$estimate[[row]], design$effects[item, covariate],
        reference = "independent: recovery of the parameters of a base R generator of the model",
        covers = ld_covers,
        quantity = sprintf("direct effect of %s on %s at lambda = 0, seed %d",
                           effects$covariate[[row]], effects$indicator[[row]], seed),
        tolerance = 4 * errors[item, covariate],
        note = paste("n = 2000. Four standard errors of the estimate, from the observed",
                     "information of the likelihood written in this file (numDeriv); fixed",
                     "before the run."))
    }))
    # The screen over its own grid: the effect that generated the data is in
    # the set BIC selects.
    selected <- as.data.frame(ld_screen_of(data, 2L, lambda = NULL), what = "selected")
    expect_reference(
      "u5 on z" %in% sprintf("%s on %s", selected$indicator, selected$covariate), TRUE,
      reference = "independent: recovery of the parameters of a base R generator of the model",
      covers = ld_covers,
      quantity = sprintf("the generating effect (u5 on z) is selected by BIC, seed %d", seed),
      tolerance = 0)
  }))
})

# ---- Mplus and Latent GOLD at lambda = 0 -----------------------------------

# The unpenalised end of the screen against a stored maximum-likelihood fit of
# the model with every direct effect.
ld_unpenalised <- function(stored, name) {
  screen <- ld_screen(name, lambda = 0)
  path <- as.data.frame(screen, what = "path")
  list(fit = c(log_likelihood = path$log_likelihood, n_parameters = path$n_parameters),
       expected = stored$fit[stored$fit$data == name, ],
       effects = as.data.frame(screen),
       stored_effects = stored$effects[stored$effects$data == name,
                                       c("indicator", "covariate", "estimate")])
}

ld_mplus <- reference_fixture("fixtures/lasso-dif-mplus.json")

test_that("at lambda = 0 the screen is Mplus 9.1.1's model with every direct effect", {
  invisible(lapply(names(ld_cases), function(name) {
    compared <- ld_unpenalised(ld_mplus, name)
    expect_reference(compared$fit[["n_parameters"]], compared$expected$n_parameters,
                     reference = ld_mplus, covers = ld_covers,
                     quantity = sprintf("free parameters at lambda = 0, %s", name), tolerance = 0)
    # Printed to three decimals: half a unit of the last digit.
    expect_reference(compared$fit[["log_likelihood"]], compared$expected$log_likelihood,
                     reference = ld_mplus, covers = ld_covers,
                     quantity = sprintf("log likelihood at lambda = 0, %s", name),
                     tolerance = 0.0005)
    expect_reference(compared$effects, compared$stored_effects, reference = ld_mplus,
                     covers = ld_covers,
                     quantity = sprintf("direct effects at lambda = 0, %s", name),
                     tolerance = 0.0005, key = c("indicator", "covariate"))
  }))
})

ld_latentgold <- reference_fixture("fixtures/lasso-dif-latentgold.json")

test_that("at lambda = 0 the screen is Latent GOLD 6.1's model with every direct effect", {
  invisible(lapply(names(ld_cases), function(name) {
    compared <- ld_unpenalised(ld_latentgold, name)
    expect_reference(compared$fit[["n_parameters"]], compared$expected$n_parameters,
                     reference = ld_latentgold, covers = ld_covers,
                     quantity = sprintf("number of parameters at lambda = 0, %s", name),
                     tolerance = 0)
    # Printed to four decimals: half a unit of the last digit.
    expect_reference(compared$fit[["log_likelihood"]], compared$expected$log_likelihood,
                     reference = ld_latentgold, covers = ld_covers,
                     quantity = sprintf("log likelihood at lambda = 0, %s", name),
                     tolerance = 5e-5)
    expect_reference(compared$effects, compared$stored_effects, reference = ld_latentgold,
                     covers = ld_covers,
                     quantity = sprintf("direct effects at lambda = 0, %s", name),
                     tolerance = 5e-5, key = c("indicator", "covariate"))
  }))
})
