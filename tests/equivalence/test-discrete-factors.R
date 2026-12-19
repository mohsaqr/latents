# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Latent class factor models, lca(factor_levels = ): discrete factors with
# ordered levels at the scores 0, 1/(L - 1), ..., 1, mutually independent, each
# indicator a multinomial logit linear in the scores (Magidson and Vermunt
# 2001). test-packages-discrete-factors.R holds the poLCA comparison of the
# one-factor, two-level model. Here:
#   Latent GOLD 6.1    its DFactor model (latent ... ordinal, scores 0 to 1),
#                      on three datasets: one factor of three levels and eight
#                      binary items (a), two dichotomous factors and six
#                      binary items (b), one factor of three levels and five
#                      three-category items (c); fixtures/make-discrete-factors.R.
#   Mplus 9.1.1        the same model as a latent class model whose thresholds
#                      are linear in the level (MODEL CONSTRAINT), datasets a
#                      and b; one class variable per factor in b.
#   independent code   the likelihood written from the model's definition in
#                      base R, evaluated at the reported estimates.
#   recovery           data drawn in base R from known parameters, three
#                      designs, two seeds each.
# Programs that do not fit the model: no other R package fits discrete factors
# with ordered levels (poLCA, randomLCA and glca fit unrestricted classes only).

factor_vars <- function(data) setdiff(names(data), "id")
factor_data <- function(case) {
  utils::read.csv(reference_data(file.path("data", sprintf("discrete-factors-%s.csv", case))))
}
factor_fits <- local({
  cache <- new.env()
  function(case, factor_levels) {
    if (is.null(cache[[case]])) {
      data <- factor_data(case)
      cache[[case]] <- lca(data, factor_vars(data), factor_levels = factor_levels, n_starts = 20,
                           seed = 1)
    }
    cache[[case]]
  }
})
factor_cases <- list(a = 3L, b = c(2L, 2L), c = 3L)

# The model from its definition. `levels`: factor, level, score, probability;
# `parameters`: indicator, category, term, factor, estimate (the first
# category of an indicator is the reference); `data`: the indicator columns.
# Joint classes run over the levels of the first factor fastest.
hand_factor_model <- function(levels, parameters, data) {
  by_factor <- split(levels, levels$factor)
  grid <- expand.grid(lapply(by_factor, \(one) seq_len(nrow(one))))
  scores <- vapply(seq_along(by_factor), \(f) by_factor[[f]]$score[grid[[f]]], numeric(nrow(grid)))
  scores <- matrix(scores, nrow = nrow(grid))
  prior <- Reduce(`*`, lapply(seq_along(by_factor), \(f) by_factor[[f]]$probability[grid[[f]]]))
  probabilities <- lapply(stats::setNames(nm = names(data)), \(item) {
    rows <- parameters[parameters$indicator == item, ]
    categories <- unique(rows$category)
    logits <- vapply(categories, \(category) {
      one <- rows[rows$category == category, ]
      intercept <- one$estimate[one$term == "intercept"]
      loading <- one$estimate[one$term == "loading"][order(one$factor[one$term == "loading"])]
      intercept + drop(scores %*% loading)
    }, numeric(nrow(grid)))
    exponent <- cbind(1, exp(matrix(logits, nrow = nrow(grid))))
    probability <- exponent / rowSums(exponent)
    colnames(probability) <- c(setdiff(as.character(sort(unique(data[[item]]))), categories),
                               categories)
    probability
  })
  joint <- Reduce(`*`, lapply(names(data), \(item) {
    t(probabilities[[item]][, as.character(data[[item]]), drop = FALSE])
  }))
  joint <- sweep(joint, 2L, prior, "*")
  list(grid = grid, prior = prior, probabilities = probabilities,
       log_likelihood = sum(log(rowSums(joint))), posteriors = joint / rowSums(joint))
}

test_that("the reported log likelihood, classes and posteriors follow from the estimates", {
  reference <- "independent: latent class factor likelihood from its definition, base R"
  covers <- c("lca()", "as.data.frame.latents_discrete_factors()")
  invisible(lapply(names(factor_cases), \(case) {
    fit <- factor_fits(case, factor_cases[[case]])
    data <- factor_data(case)[factor_vars(factor_data(case))]
    hand <- hand_factor_model(as.data.frame(fit, what = "levels"),
                              as.data.frame(fit, what = "parameters"), data)
    # One likelihood evaluated twice at the same estimates: rounding only.
    expect_reference(as.numeric(logLik(fit)), hand$log_likelihood, reference = reference,
                     covers = c(covers, "logLik.latents_discrete_factors()"),
                     quantity = sprintf("log likelihood at the estimates, dataset %s", case),
                     tolerance = 1e-10, measure = "relative")
    classes <- as.data.frame(fit, what = "classes")
    expect_reference(stats::setNames(classes$probability, sprintf("class %d", classes$class)),
                     stats::setNames(hand$prior, sprintf("class %d", seq_along(hand$prior))),
                     reference = reference, covers = covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("joint class probabilities, dataset %s", case))
    implied <- as.data.frame(fit, what = "probabilities")
    implied$key <- paste(implied$indicator, implied$category, implied$class)
    hand_implied <- do.call(rbind, lapply(names(hand$probabilities), \(item) {
      probability <- hand$probabilities[[item]]
      data.frame(key = paste(item, rep(colnames(probability), each = nrow(probability)),
                             rep(seq_len(nrow(probability)), times = ncol(probability))),
                 probability = as.vector(probability))
    }))
    expect_reference(implied[c("key", "probability")], hand_implied, key = "key",
                     reference = reference, covers = covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("implied response probabilities, dataset %s", case))
    posteriors <- as.data.frame(fit, what = "posteriors")
    ours <- as.matrix(posteriors[grep("^probability_", names(posteriors))])
    # 1e-10 absolute: posteriors near zero carry no relative precision.
    expect_reference(as.vector(ours), as.vector(hand$posteriors), reference = reference,
                     covers = covers, tolerance = 1e-10, measure = "absolute",
                     quantity = sprintf("posterior class probabilities, dataset %s", case))
  }))
})

# ---- other programs -----------------------------------------------------------

# The fitted model with factors `turned` read from the top level down, which
# is the same model: intercept + loading, minus the loading, the levels in
# reverse. Standard errors of the turned intercepts come from the covariance
# matrix of the estimates, whose order is that of the parameter table after
# the level logits (R/discrete-factors.R, the file header).
turned_parameters <- function(fit, turned) {
  table <- as.data.frame(fit, what = "parameters")
  n_logits <- sum(fit$factor_levels - 1L)
  covariance <- fit$vcov[n_logits + seq_len(nrow(table)), n_logits + seq_len(nrow(table))]
  map <- diag(nrow(table))
  cell <- paste(table$indicator, table$category)
  invisible(lapply(which(table$term == "loading" & table$factor %in% which(turned)), \(row) {
    map[row, row] <<- -1
    map[which(cell == cell[[row]] & table$term == "intercept"), row] <<- 1
  }))
  table$estimate <- drop(map %*% table$estimate)
  table$se <- sqrt(diag(map %*% covariance %*% t(map)))
  table
}
turned_levels <- function(fit, turned) {
  table <- as.data.frame(fit, what = "levels")
  do.call(rbind, lapply(split(table, table$factor), \(one) {
    if (turned[[one$factor[[1L]]]]) one[c("probability", "se")] <- one[rev(seq_len(nrow(one))), c("probability", "se")]
    one
  }))
}
# Every relabelling of the fitted model: an order of the factors and a
# direction of each.
factor_labellings <- function(n_factors) {
  orders <- if (n_factors == 1L) list(1L) else list(1:2, 2:1)
  directions <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), n_factors)))
  do.call(c, lapply(orders, \(order) lapply(seq_len(nrow(directions)), \(row) {
    list(order = order, turned = unname(directions[row, ]))
  })))
}
# The fit in the labelling closest to the reference's loadings.
in_reference_labelling <- function(fit, reference_parameters) {
  key <- \(table) paste(table$indicator, table$category, table$term,
                        ifelse(is.na(table$factor), "", table$factor))
  candidates <- lapply(factor_labellings(length(fit$factor_levels)), \(labelling) {
    parameters <- turned_parameters(fit, labelling$turned)
    parameters$factor <- match(parameters$factor, labelling$order)
    levels <- turned_levels(fit, labelling$turned)
    levels$factor <- match(levels$factor, labelling$order)
    list(parameters = parameters, levels = levels)
  })
  distance <- vapply(candidates, \(candidate) {
    sum((candidate$parameters$estimate[match(key(reference_parameters), key(candidate$parameters))] -
           reference_parameters$estimate)^2)
  }, numeric(1))
  chosen <- candidates[[which.min(distance)]]
  chosen$parameters$key <- key(chosen$parameters)
  chosen$levels$key <- paste(chosen$levels$factor, chosen$levels$level)
  chosen
}

test_that("discrete factor models agree with Latent GOLD's DFactor models", {
  latentgold <- reference_fixture("fixtures/discrete-factors-latentgold.json")
  covers <- c("lca()", "as.data.frame.latents_discrete_factors()")
  invisible(lapply(names(factor_cases), \(case) {
    fit <- factor_fits(case, factor_cases[[case]])
    expected <- lapply(latentgold[c("fit", "parameters", "levels")], \(table) table[table$case == case, ])
    expected$parameters$key <- paste(expected$parameters$indicator, expected$parameters$category,
                                     expected$parameters$term,
                                     ifelse(is.na(expected$parameters$factor), "", expected$parameters$factor))
    expected$levels$key <- paste(expected$levels$factor, expected$levels$level)
    ours <- in_reference_labelling(fit, expected$parameters)
    # Latent GOLD's write= file holds full doubles. Two programs' maxima of one
    # likelihood: the log likelihood (about -3000) at 1e-9 of its size; the
    # estimates differ by the two stopping rules, some 1e-6 on a logit with a
    # standard error of 0.2 to 0.7 and less on a probability.
    expect_reference(as.numeric(logLik(fit)), expected$fit$log_likelihood, reference = latentgold,
                     covers = c(covers, "logLik.latents_discrete_factors()"), tolerance = 1e-9,
                     measure = "relative", quantity = sprintf("log likelihood, dataset %s", case))
    expect_reference(attr(logLik(fit), "df"), expected$fit$n_parameters, reference = latentgold,
                     covers = "logLik.latents_discrete_factors()", tolerance = 0,
                     quantity = sprintf("number of parameters, dataset %s", case))
    expect_reference(ours$parameters[c("key", "estimate")], expected$parameters[c("key", "estimate")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-4,
                     quantity = sprintf("intercepts and loadings, dataset %s", case))
    expect_reference(ours$levels[c("key", "probability")], expected$levels[c("key", "probability")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-5,
                     quantity = sprintf("level probabilities, dataset %s", case))
    # Both programs invert the observed information; latents differentiates its
    # analytic score numerically (step 1e-5), so the errors agree to about 1e-4
    # of their size.
    expect_reference(ours$parameters[c("key", "se")], expected$parameters[c("key", "se")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-3,
                     measure = "relative",
                     quantity = sprintf("standard errors of the intercepts and loadings, dataset %s", case))
    expect_reference(ours$levels[c("key", "se")], expected$levels[c("key", "se")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-3,
                     measure = "relative",
                     quantity = sprintf("standard errors of the level probabilities, dataset %s", case))
  }))
})

test_that("discrete factor models agree with Mplus latent class models with linear thresholds", {
  mplus <- reference_fixture("fixtures/discrete-factors-mplus.json")
  covers <- c("lca()", "as.data.frame.latents_discrete_factors()")
  invisible(lapply(unique(mplus$fit$case), \(case) {
    fit <- factor_fits(case, factor_cases[[case]])
    expected <- lapply(mplus[c("fit", "parameters", "levels")], \(table) table[table$case == case, ])
    expected$parameters$key <- paste(expected$parameters$indicator, expected$parameters$category,
                                     expected$parameters$term,
                                     ifelse(is.na(expected$parameters$factor), "", expected$parameters$factor))
    expected$levels$key <- paste(expected$levels$factor, expected$levels$level)
    ours <- in_reference_labelling(fit, expected$parameters)
    # Mplus writes 8 significant digits to RESULTS: 5e-5 on a log likelihood of
    # about -3000. Its thresholds, turned here into intercepts and loadings,
    # stop where its EM stops: 1e-4 on a logit, 1e-5 on a probability.
    expect_reference(as.numeric(logLik(fit)), expected$fit$log_likelihood, reference = mplus,
                     covers = c(covers, "logLik.latents_discrete_factors()"), tolerance = 5e-5,
                     quantity = sprintf("log likelihood, dataset %s", case))
    expect_reference(attr(logLik(fit), "df"), expected$fit$n_parameters, reference = mplus,
                     covers = "logLik.latents_discrete_factors()", tolerance = 0,
                     quantity = sprintf("number of parameters, dataset %s", case))
    expect_reference(ours$parameters[c("key", "estimate")], expected$parameters[c("key", "estimate")],
                     key = "key", reference = mplus, covers = covers, tolerance = 1e-4,
                     quantity = sprintf("intercepts and loadings, dataset %s", case))
    expect_reference(ours$levels[c("key", "probability")], expected$levels[c("key", "probability")],
                     key = "key", reference = mplus, covers = covers, tolerance = 1e-5,
                     quantity = sprintf("level probabilities, dataset %s", case))
  }))
})

# ---- recovery -----------------------------------------------------------------

# One draw from the model's definition: a level of each factor, then each item
# from its multinomial logit at the scores. `intercepts` and each factor's
# `loadings` are items by non-reference categories.
draw_factor_data <- function(seed, n, level_probabilities, intercepts, loadings) {
  set.seed(seed)
  scores <- vapply(level_probabilities, \(probability) {
    (sample.int(length(probability), n, replace = TRUE, prob = probability) - 1) /
      (length(probability) - 1)
  }, numeric(n))
  items <- vapply(seq_len(nrow(intercepts)), \(j) {
    logits <- cbind(0, matrix(intercepts[j, ], n, ncol(intercepts), byrow = TRUE) +
                      Reduce(`+`, lapply(seq_along(loadings), \(f) outer(scores[, f], loadings[[f]][j, ]))))
    probability <- exp(logits) / rowSums(exp(logits))
    cumulative <- t(apply(probability, 1L, cumsum))
    1 + rowSums(stats::runif(n) > cumulative[, -ncol(cumulative), drop = FALSE])
  }, numeric(n))
  stats::setNames(as.data.frame(items), sprintf("y%d", seq_len(ncol(items))))
}
recovery_designs <- list(
  "one factor, 3 levels, 8 binary items, n = 3000" = list(
    n = 3000L, levels = list(c(0.3, 0.4, 0.3)),
    intercepts = cbind(c(-2, -1.8, -1.6, -1.4, -1.2, -1, -0.8, -0.6)),
    loadings = list(cbind(c(3, 3.2, 3.4, 3.6, 3.8, 4, 4.2, 4.4)))),
  "two dichotomous factors, 6 binary items, n = 3000" = list(
    n = 3000L, levels = list(c(0.5, 0.5), c(0.6, 0.4)),
    intercepts = cbind(rep(-1.2, 6)),
    loadings = list(cbind(c(3, 3, 3, 0, 0, 1)), cbind(c(0, 0, 0, 3, 3, 3)))),
  "one factor, 3 levels, 5 three-category items, n = 3000" = list(
    n = 3000L, levels = list(c(0.35, 0.35, 0.3)),
    intercepts = cbind(c(-0.5, -0.2, 0.1, -0.8, 0), c(-2, -1.8, -2.2, -1.6, -2.5)),
    loadings = list(cbind(c(2, 1.6, 2.4, 1.8, 1), c(5, 4.5, 5.5, 4.2, 5)))))

test_that("discrete factor models recover the parameters that generated the data", {
  invisible(lapply(names(recovery_designs), \(label) {
    design <- recovery_designs[[label]]
    n_categories <- ncol(design$intercepts) + 1L
    items <- sprintf("y%d", seq_len(nrow(design$intercepts)))
    truth_parameters <- rbind(
      data.frame(indicator = rep(items, n_categories - 1L),
                 category = rep(as.character(seq_len(n_categories)[-1L]), each = length(items)),
                 term = "intercept", factor = NA_integer_, estimate = as.vector(design$intercepts)),
      do.call(rbind, lapply(seq_along(design$loadings), \(f) {
        data.frame(indicator = rep(items, n_categories - 1L),
                   category = rep(as.character(seq_len(n_categories)[-1L]), each = length(items)),
                   term = "loading", factor = f, estimate = as.vector(design$loadings[[f]]))
      })))
    truth_parameters$key <- paste(truth_parameters$indicator, truth_parameters$category,
                                  truth_parameters$term,
                                  ifelse(is.na(truth_parameters$factor), "", truth_parameters$factor))
    truth_levels <- do.call(rbind, lapply(seq_along(design$levels), \(f) {
      data.frame(key = paste(f, seq_along(design$levels[[f]])), probability = design$levels[[f]])
    }))
    invisible(lapply(c(301L, 302L), \(seed) {
      data <- draw_factor_data(seed, design$n, design$levels, design$intercepts, design$loadings)
      fit <- lca(data, items, factor_levels = lengths(design$levels), n_starts = 20, seed = 1)
      ours <- in_reference_labelling(fit, truth_parameters)
      reference <- "independent: recovery of the parameters of a latent class factor model drawn in base R"
      note <- paste("Four standard errors of the estimate (latents' observed information, checked",
                    "against Latent GOLD above), fixed before the run.")
      parameters <- ours$parameters[match(truth_parameters$key, ours$parameters$key), ]
      invisible(lapply(seq_len(nrow(truth_parameters)), \(row) {
        expect_reference(parameters$estimate[[row]], truth_parameters$estimate[[row]],
                         reference = reference, covers = c("lca()", "as.data.frame.latents_discrete_factors()"),
                         quantity = sprintf("%s, seed %d: %s", label, seed, truth_parameters$key[[row]]),
                         tolerance = 4 * parameters$se[[row]], measure = "absolute", note = note)
      }))
      levels <- ours$levels[match(truth_levels$key, ours$levels$key), ]
      invisible(lapply(seq_len(nrow(truth_levels)), \(row) {
        expect_reference(levels$probability[[row]], truth_levels$probability[[row]],
                         reference = reference, covers = c("lca()", "as.data.frame.latents_discrete_factors()"),
                         quantity = sprintf("%s, seed %d: probability of level %s", label, seed, truth_levels$key[[row]]),
                         tolerance = 4 * levels$se[[row]], measure = "absolute", note = note)
      }))
    }))
  }))
})
