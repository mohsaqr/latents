# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lca(response_style = ): ordinal items under the adjacent-category model with
# a content class c and an independent style class s,
#
#   log P(y_j = k | c, s) = a_jk + (k - 1) b_jc + d_s e_k - log(normaliser),
#
# a_j1 = 0, b_jC = 0, d_1 = 0; e_k = 1 on the two end categories ("extreme")
# or on the middle one, the two middle ones when K is even ("midpoint").
# References:
#
# - independent: the likelihood and the posteriors written from that
#   definition in base R, at the fit's parameter table, on three datasets;
# - independent: recovery of the parameters of a base R generator, three
#   seeds, n = 3000, each estimate within four standard errors of its
#   generating value (observed information of the likelihood above, numDeriv);
# - Mplus 9.1.1, which has no such model as an option: nominal items whose
#   logits MODEL CONSTRAINT writes as the model above (the same likelihood);
# - Latent GOLD 6.1, which fits the model as written (`~ers`, `~mrs`);
#   both stored by fixtures/make-response-style.R, three datasets.
#
# No R package fits this model (poLCA, glca and randomLCA have no
# adjacent-category items with a restricted style term), and the published
# applications (Moors 2003; Morren, Gelissen and Vermunt 2011) use data that
# are not public and a covariate model: neither layer can be filled.

rs_covers <- c("lca()", "logLik.latents_response_style()",
               "as.data.frame.latents_response_style()")

rs_designs <- list(r1 = list(style = "extreme", n_classes = 2L),
                   r2 = list(style = "midpoint", n_classes = 2L),
                   r3 = list(style = "extreme", n_classes = 3L))

rs_data <- function(name) {
  utils::read.delim(reference_data(sprintf("data/response-style-%s.dat", name)))
}

# latents' fit of a dataset, kept for the blocks that follow. The random
# starts are drawn from the session's stream: one seed before the call.
rs_fit <- local({
  kept <- list()
  function(name) {
    if (is.null(kept[[name]])) {
      data <- rs_data(name)
      kept[[name]] <<- withr::with_seed(1, lca(
        data, names(data), n_classes = rs_designs[[name]]$n_classes,
        response_style = rs_designs[[name]]$style, n_starts = 20))
    }
    kept[[name]]
  }
})

# ---- the model, from its definition ----------------------------------------

rs_scores <- function(k, style) {
  position <- seq_len(k)
  if (identical(style, "extreme")) as.numeric(position %in% c(1L, k)) else
    as.numeric(position %in% c(floor((k + 1) / 2), ceiling((k + 1) / 2)))
}

# The parameter table as matrices: class and style shares, d of the second
# style class, intercepts (items x categories) and locations (items x classes).
# Every item of these datasets has the same number of categories.
rs_parts <- function(table) {
  rows <- function(name) table[table$parameter == name, ]
  intercepts <- rows("intercept")
  locations <- rows("location")
  items <- unique(intercepts$indicator)
  list(class_share = rows("class_probability")$estimate[order(rows("class_probability")$class)],
       style_share = rows("style_probability")$estimate[order(rows("style_probability")$style)],
       effect = rows("style_effect")$estimate[rows("style_effect")$style == 2L],
       intercepts = do.call(rbind, lapply(items, function(item) {
         part <- intercepts[intercepts$indicator == item, ]
         part$estimate[order(as.numeric(part$category))]
       })),
       locations = do.call(rbind, lapply(items, function(item) {
         part <- locations[locations$indicator == item, ]
         part$estimate[order(part$class)]
       })))
}

# One column per (class, style) cell, the class varying fastest:
# P(c) P(s) prod_j P(y_j | c, s).
rs_weights <- function(data, parts, style) {
  k <- ncol(parts$intercepts)
  score <- rs_scores(k, style)
  cells <- expand.grid(class = seq_along(parts$class_share), style = 1:2)
  weights <- vapply(seq_len(nrow(cells)), function(cell) {
    class <- cells$class[[cell]]
    effect <- c(0, parts$effect)[[cells$style[[cell]]]]
    items <- vapply(seq_len(nrow(parts$intercepts)), function(j) {
      logits <- parts$intercepts[j, ] + (seq_len(k) - 1) * parts$locations[j, class] +
        effect * score
      (exp(logits) / sum(exp(logits)))[data[[j]]]
    }, numeric(nrow(data)))
    parts$class_share[[class]] * parts$style_share[[cells$style[[cell]]]] *
      exp(rowSums(log(items)))
  }, numeric(nrow(data)))
  list(cells = cells, weights = weights)
}

rs_log_likelihood <- function(data, parts, style) {
  sum(log(rowSums(rs_weights(data, parts, style)$weights)))
}

test_that("the log likelihood, criteria and posteriors are the model's, from its definition", {
  invisible(lapply(names(rs_designs), function(name) {
    design <- rs_designs[[name]]
    data <- rs_data(name)
    fit <- rs_fit(name)
    parts <- rs_parts(as.data.frame(fit))
    log_likelihood <- rs_log_likelihood(data, parts, design$style)
    categories <- vapply(data, function(item) length(unique(item)), integer(1L))
    # Class and style logits, intercepts, locations, and one style effect.
    n_parameters <- (design$n_classes - 1) + 1 + sum(categories - 1) +
      ncol(data) * (design$n_classes - 1) + 1
    reference <- paste("independent: sum over units of the log of sum over (c, s) of",
                       "P(c) P(s) prod_j P(y_j | c, s), adjacent-category logits with the",
                       "style term, in base R")
    expect_reference(as.numeric(logLik(fit)), log_likelihood, reference = reference,
                     covers = rs_covers, quantity = sprintf("log likelihood, %s", name),
                     tolerance = 1e-10, measure = "relative")
    expect_reference(attr(logLik(fit), "df"), n_parameters, reference = reference,
                     covers = rs_covers, quantity = sprintf("free parameters, %s", name),
                     tolerance = 0)
    expect_reference(
      unlist(as.data.frame(fit, what = "fit")[c("log_likelihood", "n_parameters", "aic", "bic")]),
      c(log_likelihood = log_likelihood, n_parameters = n_parameters,
        aic = -2 * log_likelihood + 2 * n_parameters,
        bic = -2 * log_likelihood + log(nrow(data)) * n_parameters),
      reference = reference, covers = rs_covers, quantity = sprintf("fit table, %s", name),
      tolerance = 1e-10, measure = "relative")
    evaluated <- rs_weights(data, parts, design$style)
    posterior <- evaluated$weights / rowSums(evaluated$weights)
    expect_reference(
      as.data.frame(fit, what = "posteriors"),
      data.frame(row = rep(seq_len(nrow(data)), times = nrow(evaluated$cells)),
                 class = rep(evaluated$cells$class, each = nrow(data)),
                 style = rep(evaluated$cells$style, each = nrow(data)),
                 posterior = as.vector(posterior)),
      reference = "independent: Bayes' rule on the cells (c, s), in base R",
      covers = rs_covers, quantity = sprintf("posterior of each (class, style) cell, %s", name),
      tolerance = 1e-10, key = c("row", "class", "style"))
  }))
})

# ---- labels -----------------------------------------------------------------

rs_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), function(first) {
    lapply(rs_orders(k - 1L), function(rest) c(first, setdiff(seq_len(k), first)[rest]))
  }))
}

# The same model with the content classes in another order (order[g] is the
# present label of the new class g) and, with `flip`, the style classes
# exchanged. The reference class moves, so the parameters change:
# b'_c = b_order[c] - b_order[C], a'_k = a_k + (k - 1) b_order[C]; exchanging
# the style classes gives d' = -d and a'_k = a_k + d e_k, less its first value.
rs_relabelled <- function(parts, order, flip, style) {
  k <- ncol(parts$intercepts)
  base <- parts$locations[, order[[length(order)]]]
  intercepts <- parts$intercepts + outer(base, seq_len(k) - 1)
  if (flip) {
    intercepts <- intercepts + matrix(parts$effect * rs_scores(k, style), nrow(intercepts), k,
                                      byrow = TRUE)
    intercepts <- intercepts - intercepts[, 1L]
  }
  list(class_share = parts$class_share[order],
       style_share = if (flip) rev(parts$style_share) else parts$style_share,
       effect = if (flip) -parts$effect else parts$effect,
       intercepts = intercepts, locations = parts$locations[, order, drop = FALSE] - base)
}

# The free parameters by name: a<item>_<category>, b<item>_<class>, d, and the
# shares of every class but the last and of the first style class.
rs_named <- function(parts) {
  n_items <- nrow(parts$intercepts)
  k <- ncol(parts$intercepts)
  n_classes <- length(parts$class_share)
  c(stats::setNames(as.vector(t(parts$intercepts[, -1L, drop = FALSE])),
                    sprintf("a%d_%d", rep(seq_len(n_items), each = k - 1L), rep(2:k, n_items))),
    stats::setNames(as.vector(t(parts$locations[, -n_classes, drop = FALSE])),
                    sprintf("b%d_%d", rep(seq_len(n_items), each = n_classes - 1L),
                            rep(seq_len(n_classes - 1L), n_items))),
    d = parts$effect,
    stats::setNames(parts$class_share[-n_classes],
                    sprintf("class_share_%d", seq_len(n_classes - 1L))),
    style_share_1 = parts$style_share[[1L]])
}

# The labelling of the fit that is closest to `target`, a named vector of
# some or all of the free parameters.
rs_aligned <- function(parts, target, style) {
  candidates <- do.call(c, lapply(rs_orders(length(parts$class_share)), function(order) {
    lapply(c(FALSE, TRUE), function(flip) rs_relabelled(parts, order, flip, style))
  }))
  distance <- vapply(candidates, function(candidate) {
    sum((rs_named(candidate)[names(target)] - target)^2)
  }, numeric(1L))
  candidates[[which.min(distance)]]
}

# ---- recovery ---------------------------------------------------------------

rs_recovery <- list(
  n = 3000L, seeds = c(101L, 102L, 103L), style = "extreme",
  class_share = c(0.5, 0.5), style_share = c(0.6, 0.4), effect = 2,
  intercepts = matrix(c(0, 0.6, 0.9, 0.6, 0), 6, 5, byrow = TRUE),
  locations = cbind(rep(0.8, 6), 0))

# The generator, from the model's definition: a content class and a style
# class per unit, then each item from its category probabilities.
rs_draw <- function(seed, design) {
  withr::with_seed(seed, {
    k <- ncol(design$intercepts)
    class <- sample(seq_along(design$class_share), design$n, replace = TRUE,
                    prob = design$class_share)
    styled <- sample(1:2, design$n, replace = TRUE, prob = design$style_share)
    score <- rs_scores(k, design$style)
    items <- lapply(seq_len(nrow(design$intercepts)), function(j) {
      logits <- matrix(design$intercepts[j, ], design$n, k, byrow = TRUE) +
        outer(design$locations[j, class], seq_len(k) - 1) +
        outer(c(0, design$effect)[styled], score)
      cumulative <- t(apply(exp(logits) / rowSums(exp(logits)), 1L, cumsum))
      1L + rowSums(stats::runif(design$n) > cumulative[, -k, drop = FALSE])
    })
    stats::setNames(as.data.frame(items), paste0("q", seq_along(items)))
  })
}

# Standard errors of the free parameters, in the order of rs_named(): the
# observed information of rs_log_likelihood(), differentiated numerically.
rs_standard_errors <- function(data, parts, style) {
  estimate <- rs_named(parts)
  n_items <- nrow(parts$intercepts)
  k <- ncol(parts$intercepts)
  n_classes <- length(parts$class_share)
  value <- function(theta) {
    theta <- stats::setNames(theta, names(estimate))
    pick <- function(pattern) unname(theta[grep(pattern, names(theta))])
    shares <- pick("^class_share_")
    rs_log_likelihood(data, list(
      class_share = c(shares, 1 - sum(shares)),
      style_share = c(theta[["style_share_1"]], 1 - theta[["style_share_1"]]),
      effect = theta[["d"]],
      intercepts = cbind(0, matrix(pick("^a[0-9]"), n_items, k - 1L, byrow = TRUE)),
      locations = cbind(matrix(pick("^b[0-9]"), n_items, n_classes - 1L, byrow = TRUE), 0)),
      style)
  }
  stopifnot("the parameters rebuild the likelihood" =
              abs(value(estimate) - rs_log_likelihood(data, parts, style)) < 1e-8)
  stats::setNames(sqrt(diag(solve(-numDeriv::hessian(value, unname(estimate))))),
                  names(estimate))
}

test_that("the parameters of data drawn from the model are recovered", {
  skip_without_reference("numDeriv")
  design <- rs_recovery
  truth <- rs_named(design[c("class_share", "style_share", "effect", "intercepts", "locations")])
  invisible(lapply(design$seeds, function(seed) {
    data <- rs_draw(seed, design)
    fit <- withr::with_seed(1, lca(data, names(data), n_classes = 2,
                                   response_style = design$style, n_starts = 10))
    parts <- rs_aligned(rs_parts(as.data.frame(fit)), truth, design$style)
    estimates <- rs_named(parts)
    errors <- rs_standard_errors(data, parts, design$style)
    invisible(lapply(names(truth), function(name) {
      expect_reference(
        estimates[[name]], truth[[name]],
        reference = "independent: recovery of the parameters of a base R generator of the model",
        covers = rs_covers, quantity = sprintf("%s, seed %d", name, seed),
        tolerance = 4 * errors[[name]],
        note = paste("n = 3000. Four standard errors of the estimate, from the observed",
                     "information of the likelihood written in this file (numDeriv); fixed",
                     "before the run."))
    }))
  }))
})

# ---- Mplus and Latent GOLD --------------------------------------------------

rs_mplus <- reference_fixture("fixtures/response-style-mplus.json")

test_that("the response-style model is Mplus 9.1.1's constrained nominal model", {
  invisible(lapply(names(rs_designs), function(name) {
    fit <- rs_fit(name)
    expected <- rs_mplus$fit[rs_mplus$fit$data == name, ]
    table <- as.data.frame(fit, what = "fit")
    expect_reference(table$n_parameters, expected$n_parameters, reference = rs_mplus,
                     covers = rs_covers, quantity = sprintf("free parameters, %s", name),
                     tolerance = 0)
    # Printed to three decimals: half a unit of the last digit.
    expect_reference(unlist(table[c("log_likelihood", "aic", "bic")]),
                     unlist(expected[c("log_likelihood", "aic", "bic")]), reference = rs_mplus,
                     covers = rs_covers,
                     quantity = sprintf("log likelihood, AIC and BIC, %s", name),
                     tolerance = 0.0005)
    stored <- rs_mplus$parameters[rs_mplus$parameters$data == name, ]
    target <- stats::setNames(stored$estimate, stored$parameter)
    parts <- rs_aligned(rs_parts(as.data.frame(fit)), target, rs_designs[[name]]$style)
    expect_reference(rs_named(parts)[names(target)], target, reference = rs_mplus,
                     covers = rs_covers,
                     quantity = sprintf("intercepts a, locations b and style effect d, %s", name),
                     tolerance = 0.0005)
    proportions <- rs_mplus$proportions[rs_mplus$proportions$data == name, ]
    # Printed to five decimals; compared at half a unit of the fourth, the
    # precision a BFGS maximum and Mplus's share.
    expect_reference(
      c(parts$class_share, parts$style_share), proportions$proportion, reference = rs_mplus,
      covers = rs_covers, quantity = sprintf("content and style class proportions, %s", name),
      tolerance = 0.00005,
      key = sprintf("%s %d", proportions$class_variable, proportions$class))
  }))
})

rs_latentgold <- reference_fixture("fixtures/response-style-latentgold.json")

test_that("the response-style model is Latent GOLD 6.1's ~ers and ~mrs model", {
  cases <- names(rs_designs)
  fits <- lapply(cases, rs_fit)
  expected <- rs_latentgold$fit[match(cases, rs_latentgold$fit$data), ]
  expect_reference(vapply(fits, function(fit) attr(logLik(fit), "df"), numeric(1L)),
                   expected$n_parameters, reference = rs_latentgold, covers = rs_covers,
                   quantity = "number of parameters, response-style model", tolerance = 0,
                   key = cases)
  # Printed to four decimals: half a unit of the last digit.
  expect_reference(vapply(fits, function(fit) as.numeric(logLik(fit)), numeric(1L)),
                   expected$log_likelihood, reference = rs_latentgold, covers = rs_covers,
                   quantity = "log likelihood, response-style model", tolerance = 5e-5,
                   key = cases)
  # The style classes are labelled in either order: the effect is compared
  # as that of the style class with the larger one, and the logit as that
  # class against the other. Printed to four decimals.
  oriented <- function(effect, logit) c(abs(effect), sign(effect) * logit)
  ours <- vapply(fits, function(fit) {
    parts <- rs_parts(as.data.frame(fit))
    oriented(parts$effect, log(parts$style_share[[2L]] / parts$style_share[[1L]]))
  }, numeric(2L))
  theirs <- vapply(seq_along(cases), function(case) {
    oriented(expected$style_effect[[case]], expected$style_logit[[case]])
  }, numeric(2L))
  expect_reference(ours[1L, ], theirs[1L, ], reference = rs_latentgold, covers = rs_covers,
                   quantity = "style effect d of the responding style class", tolerance = 5e-5,
                   key = cases)
  expect_reference(ours[2L, ], theirs[2L, ], reference = rs_latentgold, covers = rs_covers,
                   quantity = "logit of the responding style class against the other",
                   tolerance = 5e-5, key = cases)
})

# ---- Latent GOLD 6.1: every coefficient and every posterior -------------------
# fixtures/response-style-latentgold-parameters.json (kit
# equivalence/response-style-latentgold, maker
# fixtures/make-response-style-latentgold-parameters.R): the Parameters output
# and the classification file of the same three models. Latent GOLD's
# reference class is its first (`parameters=first`) and its ordinal scores
# are 1..K; latents' reference class is its last and its scores 0..K-1, a
# constant that cancels within an item. With Latent GOLD's classes in their
# own order, latents' parameters in Latent GOLD's coding are
#   intercept of category k   a_k + (k - 1) b_1
#   location of class c       b_c - b_1
# Tolerances, fixed before the first comparison:
#   coefficients   1e-4: one unit of the last printed decimal, half of it the
#                  rounding of the listing, half the two programs' maxima
#   posteriors     1e-4: the classification file has six significant digits;
#                  a posterior moves with the coefficients, held to 1e-4
rs_latentgold_parameters <- reference_fixture("fixtures/response-style-latentgold-parameters.json")

# Latent GOLD's coefficients of a dataset as the matrices of rs_parts(), in
# its own coding (first class the reference).
rs_latentgold_parts <- function(name) {
  rows <- rs_latentgold_parameters$coefficients
  rows <- rows[rows$data == name, ]
  pick <- function(term_pattern, on_pattern) {
    rows[grepl(term_pattern, rows$term) & grepl(on_pattern, rows$on), ]
  }
  share <- function(logits) exp(logits) / sum(exp(logits))
  items <- names(rs_data(name))
  list(class_share = share(pick("^Cluster\\(", "^1$")$estimate),
       style_share = share(pick("^Style\\(", "^1$")$estimate),
       effect = pick(sprintf("^%s$", items[[1L]]), "^Style\\(2\\)$")$estimate,
       same_effect = vapply(items, \(item) pick(sprintf("^%s$", item), "^Style\\(2\\)$")$estimate, numeric(1)),
       intercepts = do.call(rbind, lapply(items, \(item) pick(sprintf("^%s\\(", item), "^1$")$estimate)),
       locations = do.call(rbind, lapply(items, \(item) pick(sprintf("^%s$", item), "^Cluster\\(")$estimate)))
}

test_that("every coefficient and posterior of the response-style model is Latent GOLD 6.1's", {
  invisible(lapply(names(rs_designs), \(name) {
    style <- rs_designs[[name]]$style
    data <- rs_data(name)
    theirs <- rs_latentgold_parts(name)
    stopifnot("Latent GOLD's style effect is one parameter for all items" =
                length(unique(theirs$same_effect)) == 1L)
    n_classes <- length(theirs$class_share)
    k <- ncol(theirs$intercepts)
    # Latent GOLD's solution in latents' coding (last class the reference),
    # its classes in their own order: the target of the alignment.
    target <- rs_named(rs_relabelled(theirs[c("class_share", "style_share", "effect", "intercepts", "locations")],
                                     seq_len(n_classes), FALSE, style))
    ours <- rs_aligned(rs_parts(as.data.frame(rs_fit(name))), target, style)
    first <- ours$locations[, 1L]
    items <- names(data)
    expect_reference(as.vector(t(ours$intercepts + outer(first, seq_len(k) - 1))), as.vector(t(theirs$intercepts)),
                     reference = rs_latentgold_parameters, covers = rs_covers,
                     key = sprintf("%s(%d)", rep(items, each = k), rep(seq_len(k), length(items))),
                     quantity = sprintf("category intercepts in Latent GOLD's coding, %s", name), tolerance = 1e-4)
    expect_reference(as.vector(t(ours$locations - first)), as.vector(t(theirs$locations)),
                     reference = rs_latentgold_parameters, covers = rs_covers,
                     key = sprintf("%s <- Cluster(%d)", rep(items, each = n_classes),
                                   rep(seq_len(n_classes), length(items))),
                     quantity = sprintf("class locations in Latent GOLD's coding, %s", name), tolerance = 1e-4)
    expect_reference(c(log(ours$class_share / ours$class_share[[1L]]), ours$effect,
                       log(ours$style_share[[2L]] / ours$style_share[[1L]])),
                     c(log(theirs$class_share / theirs$class_share[[1L]]), theirs$effect,
                       log(theirs$style_share[[2L]] / theirs$style_share[[1L]])),
                     reference = rs_latentgold_parameters, covers = rs_covers,
                     key = c(sprintf("Cluster(%d) <- 1", seq_len(n_classes)), "style effect", "Style(2) <- 1"),
                     quantity = sprintf("class logits, style effect and style logit, %s", name), tolerance = 1e-4)
    # The posterior of every (class, style) cell at the aligned parameters:
    # the fit's own posteriors (the block "from its definition" above) in
    # Latent GOLD's labelling.
    evaluated <- rs_weights(data, ours, style)
    posterior <- evaluated$weights / rowSums(evaluated$weights)
    stored <- as.data.frame(rs_latentgold_parameters$posteriors, stringsAsFactors = FALSE)
    stored <- stored[stored$data == name, ]
    expect_reference(
      data.frame(row = rep(seq_len(nrow(data)), times = nrow(evaluated$cells)),
                 class = rep(evaluated$cells$class, each = nrow(data)),
                 style = rep(evaluated$cells$style, each = nrow(data)), posterior = as.vector(posterior)),
      stored[c("row", "class", "style", "posterior")], reference = rs_latentgold_parameters,
      covers = rs_covers,
      quantity = sprintf("posterior of each (class, style) cell, %s", name), tolerance = 1e-4,
      key = c("row", "class", "style"))
  }))
})
