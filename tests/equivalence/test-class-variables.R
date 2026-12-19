# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lca(class_variables = ): a latent class model with two class variables, each
# measured by its own categorical indicators, whose joint table is saturated
# or the product of its margins (`association =`). References:
#
# - independent: the likelihood, the posteriors and the derived tables written
#   from the model's definition in base R, at the fit's item probabilities and
#   joint table, on three datasets and both associations;
# - independent: recovery of the parameters of a base R generator, three seeds,
#   n = 3000, each estimate within four standard errors of its generating value
#   (standard errors from the observed information of the likelihood above,
#   differentiated by numDeriv);
# - poLCA: independent class variables are two separate latent class models;
# - Mplus 9.1.1 (two class variables, PARAMETERIZATION = LOGLINEAR) and Latent
#   GOLD 6.1 (two nominal latent variables), three datasets and both
#   associations, stored by fixtures/make-class-variables.R.
#
# Mplus User's Guide example 7.14 has two class variables but continuous
# indicators of the second one, and example 7.15 three class variables:
# neither is a model of lca(class_variables = ), so there is no published
# example here.

cv_covers <- c("lca()", "logLik.latents_class_variables()",
               "as.data.frame.latents_class_variables()")

cv_designs <- list(
  d1 = list(sets = list(a = paste0("u", 1:3), b = paste0("u", 4:7)), sizes = c(a = 2, b = 3)),
  d2 = list(sets = list(a = paste0("u", 1:5), b = paste0("u", 6:10)), sizes = c(a = 2, b = 3)),
  d3 = list(sets = list(a = paste0("u", 1:4), b = paste0("u", 5:8)), sizes = c(a = 2, b = 2)))
cv_runs <- expand.grid(association = c("saturated", "independent"), data = names(cv_designs),
                       stringsAsFactors = FALSE)

cv_data <- function(name) {
  utils::read.delim(reference_data(sprintf("data/class-variables-%s.dat", name)),
                    na.strings = ".")
}

# latents' fit of a dataset, kept for the blocks that follow. tol = 1e-10 on
# the change of the log likelihood (about 50 ulp of the largest one here).
cv_fit <- local({
  kept <- list()
  function(name, association) {
    key <- paste(name, association)
    if (is.null(kept[[key]])) {
      design <- cv_designs[[name]]
      kept[[key]] <<- lca(cv_data(name), class_variables = design$sets,
                          n_classes = design$sizes, association = association,
                          n_starts = 20, seed = 1, tol = 1e-10, max_iter = 20000)
    }
    kept[[key]]
  }
})

# ---- the model, from its definition ----------------------------------------

# P(the responses to one class variable's indicators | each of its classes):
# the product over the indicators of the probability of the observed
# category; a missing response contributes 1. `items` is the tidy table
# class_variable, class, indicator, category, probability.
cv_density <- function(data, items, label) {
  part <- items[items$class_variable == label, ]
  Reduce(`*`, lapply(unique(part$indicator), function(indicator) {
    rows <- part[part$indicator == indicator, ]
    table <- tapply(rows$probability, list(rows$category, rows$class), identity)
    response <- match(as.character(data[[indicator]]), rownames(table))
    stopifnot("every observed category has a probability" =
                identical(is.na(response), is.na(data[[indicator]])))
    picked <- table[ifelse(is.na(response), 1L, response), , drop = FALSE]
    picked[is.na(response), ] <- 1
    unname(picked)
  }))
}

# One column per joint class (a, b): P(a, b) P(responses | a) P(responses | b).
# `joint` is the tidy table a, b, probability.
cv_weights <- function(data, items, joint) {
  density_a <- cv_density(data, items, "a")
  density_b <- cv_density(data, items, "b")
  density_a[, joint$a, drop = FALSE] * density_b[, joint$b, drop = FALSE] *
    rep(joint$probability, each = nrow(data))
}

cv_log_likelihood <- function(data, items, joint) {
  sum(log(rowSums(cv_weights(data, items, joint))))
}

# Posterior probability of each class of each class variable, by Bayes' rule.
cv_posterior <- function(data, items, joint) {
  weights <- cv_weights(data, items, joint)
  posterior <- weights / rowSums(weights)
  do.call(rbind, lapply(c("a", "b"), function(label) {
    do.call(rbind, lapply(sort(unique(joint[[label]])), function(class) {
      data.frame(observation = seq_len(nrow(data)), class_variable = label, class = class,
                 probability = rowSums(posterior[, joint[[label]] == class, drop = FALSE]))
    }))
  }))
}

# Free parameters by hand: (categories - 1) per indicator and class of its
# variable, and C1 C2 - 1 joint cells or (C1 - 1) + (C2 - 1) margins.
cv_n_parameters <- function(data, design, association) {
  categories <- vapply(data, function(item) length(unique(item[!is.na(item)])), integer(1L))
  measurement <- sum(vapply(c("a", "b"), function(label) {
    design$sizes[[label]] * sum(categories[design$sets[[label]]] - 1L)
  }, numeric(1L)))
  measurement + if (identical(association, "saturated")) prod(design$sizes) - 1 else
    sum(design$sizes - 1)
}

test_that("the log likelihood and criteria are the model's, from its definition", {
  invisible(lapply(seq_len(nrow(cv_runs)), function(index) {
    name <- cv_runs$data[[index]]
    association <- cv_runs$association[[index]]
    data <- cv_data(name)
    fit <- cv_fit(name, association)
    log_likelihood <- cv_log_likelihood(data, as.data.frame(fit), as.data.frame(fit, what = "joint"))
    n_parameters <- cv_n_parameters(data, cv_designs[[name]], association)
    reference <- paste("independent: sum over units of the log of sum over (a, b) of",
                       "P(a, b) prod P(response | a) prod P(response | b), in base R")
    # The same arithmetic in another order: 1e-10 relative.
    expect_reference(as.numeric(logLik(fit)), log_likelihood, reference = reference,
                     covers = cv_covers,
                     quantity = sprintf("log likelihood, %s, %s", name, association),
                     tolerance = 1e-10, measure = "relative")
    expect_reference(attr(logLik(fit), "df"), n_parameters, reference = reference,
                     covers = cv_covers,
                     quantity = sprintf("free parameters, %s, %s", name, association),
                     tolerance = 0)
    expect_reference(
      unlist(as.data.frame(fit, what = "fit")[c("log_likelihood", "n_parameters", "n_obs",
                                                "aic", "bic")]),
      c(log_likelihood = log_likelihood, n_parameters = n_parameters, n_obs = nrow(data),
        aic = -2 * log_likelihood + 2 * n_parameters,
        bic = -2 * log_likelihood + log(nrow(data)) * n_parameters),
      reference = reference, covers = cv_covers,
      quantity = sprintf("fit table, %s, %s", name, association),
      tolerance = 1e-10, measure = "relative")
  }))
})

test_that("posteriors and modal classes are Bayes' rule on the joint table", {
  invisible(lapply(c("d1", "d3"), function(name) {
    data <- cv_data(name)
    fit <- cv_fit(name, "saturated")
    posterior <- cv_posterior(data, as.data.frame(fit), as.data.frame(fit, what = "joint"))
    reference <- "independent: Bayes' rule on P(a, b) and the item probabilities, in base R"
    expect_reference(as.data.frame(fit, what = "posterior"), posterior, reference = reference,
                     covers = cv_covers,
                     quantity = sprintf("posterior class probabilities, %s, saturated", name),
                     tolerance = 1e-10, key = c("observation", "class_variable", "class"))
    modal <- function(label) {
      part <- posterior[posterior$class_variable == label, ]
      max.col(matrix(part$probability, nrow(data)), ties.method = "first")
    }
    expect_reference(as.data.frame(fit, what = "classification"),
                     data.frame(observation = seq_len(nrow(data)), a = modal("a"), b = modal("b")),
                     reference = reference, covers = cv_covers,
                     quantity = sprintf("modal class of each class variable, %s, saturated", name),
                     tolerance = 0, key = "observation")
  }))
})

test_that("margins, conditional table and logits are those of the joint table", {
  invisible(lapply(seq_len(nrow(cv_runs)), function(index) {
    name <- cv_runs$data[[index]]
    association <- cv_runs$association[[index]]
    fit <- cv_fit(name, association)
    joint <- as.data.frame(fit, what = "joint")
    table <- tapply(joint$probability, list(joint$a, joint$b), identity)
    sizes <- dim(table)
    reference <- "independent: sums, ratios and log ratios of the joint class table, in base R"
    label <- sprintf("%s, %s", name, association)
    expect_reference(
      as.data.frame(fit, what = "marginal"),
      data.frame(class_variable = rep(c("a", "b"), sizes),
                 class = c(seq_len(sizes[[1L]]), seq_len(sizes[[2L]])),
                 probability = c(rowSums(table), colSums(table))),
      reference = reference, covers = cv_covers,
      quantity = sprintf("marginal class probabilities, %s", label), tolerance = 1e-12,
      key = c("class_variable", "class"))
    conditional <- table / rowSums(table)
    expect_reference(
      as.data.frame(fit, what = "conditional"),
      data.frame(a = as.vector(row(table)), b = as.vector(col(table)),
                 probability = as.vector(conditional)),
      reference = reference, covers = cv_covers,
      quantity = sprintf("P(b | a), %s", label), tolerance = 1e-12, key = c("a", "b"))
    # Logit of class k of b against its last class: in the last class of a
    # (the intercept), and the difference of each other class of a from it.
    logit <- log(conditional / conditional[, sizes[[2L]]])
    outcomes <- seq_len(sizes[[2L]] - 1L)
    others <- seq_len(sizes[[1L]] - 1L)
    expected <- do.call(rbind, lapply(outcomes, function(k) {
      data.frame(outcome_class = k,
                 term = c("(Intercept)", sprintf("a: class %d", others)),
                 estimate = c(logit[sizes[[1L]], k], logit[others, k] - logit[sizes[[1L]], k]))
    }))
    expect_reference(as.data.frame(fit, what = "regression"), expected, reference = reference,
                     covers = cv_covers,
                     quantity = sprintf("multinomial logits of b on a, %s", label),
                     tolerance = 1e-10, key = c("outcome_class", "term"))
    if (identical(association, "independent")) {
      expect_reference(
        joint,
        data.frame(a = as.vector(row(table)), b = as.vector(col(table)),
                   probability = as.vector(outer(rowSums(table), colSums(table)))),
        reference = "independent: P(a, b) = P(a) P(b) under independence, in base R",
        covers = cv_covers, quantity = sprintf("joint table as the product of its margins, %s", name),
        tolerance = 1e-12, key = c("a", "b"))
    }
  }))
})

# ---- class labels -----------------------------------------------------------

cv_orders <- function(k) {
  if (k == 1L) return(list(1L))
  do.call(c, lapply(seq_len(k), function(first) {
    lapply(cv_orders(k - 1L), function(rest) c(first, setdiff(seq_len(k), first)[rest]))
  }))
}

# The fit's tables with the classes of each class variable renamed as the
# reference names them: for each variable the order whose item probabilities
# are closest to the reference's. `reference_items` has the columns of the
# item table.
cv_aligned <- function(fit, reference_items) {
  items <- as.data.frame(fit)
  joint <- as.data.frame(fit, what = "joint")
  order_of <- function(label) {
    ours <- items[items$class_variable == label, ]
    theirs <- reference_items[reference_items$class_variable == label, ]
    orders <- cv_orders(length(unique(ours$class)))
    distance <- vapply(orders, function(order) {
      # order[g] is the fit's label of the reference's class g.
      renamed <- transform(ours, class = match(class, order))
      both <- merge(renamed, theirs, by = c("class", "indicator", "category"))
      stopifnot("every reference probability has a counterpart" = nrow(both) == nrow(theirs))
      sum((both$probability.x - both$probability.y)^2)
    }, numeric(1L))
    orders[[which.min(distance)]]
  }
  orders <- list(a = order_of("a"), b = order_of("b"))
  items$class <- ifelse(items$class_variable == "a", match(items$class, orders$a),
                        match(items$class, orders$b))
  joint$a <- match(joint$a, orders$a)
  joint$b <- match(joint$b, orders$b)
  list(items = items, joint = joint)
}

# ---- recovery ---------------------------------------------------------------

cv_binary <- function(p) cbind(1 - p, p)

cv_recovery <- list(
  n = 3000L, seeds = c(101L, 102L, 103L),
  joint = matrix(c(.25, .05, .10, .15, .05, .40), 2),
  items = list(
    a = stats::setNames(rep(list(cv_binary(c(.9, .1))), 5), paste0("u", 1:5)),
    b = stats::setNames(list(cv_binary(c(.9, .9, .1)), cv_binary(c(.9, .1, .9)),
                             cv_binary(c(.1, .9, .9)), cv_binary(c(.9, .1, .1)),
                             cv_binary(c(.1, .9, .1))), paste0("u", 6:10))))

# The generator, from the model's definition: a joint class from the table,
# then each response from the row of its class variable's class.
cv_draw <- function(seed, design) {
  withr::with_seed(seed, {
    cell <- sample.int(length(design$joint), design$n, replace = TRUE,
                       prob = as.vector(design$joint))
    classes <- list(a = row(design$joint)[cell], b = col(design$joint)[cell])
    respond <- function(item, class) {
      cumulative <- t(apply(item, 1L, cumsum))[class, -ncol(item), drop = FALSE]
      1L + rowSums(stats::runif(design$n) > cumulative)
    }
    as.data.frame(c(lapply(design$items$a, respond, class = classes$a),
                    lapply(design$items$b, respond, class = classes$b)))
  })
}

cv_truth <- function(design) {
  items <- do.call(rbind, lapply(c("a", "b"), function(label) {
    do.call(rbind, lapply(names(design$items[[label]]), function(indicator) {
      item <- design$items[[label]][[indicator]]
      data.frame(class_variable = label, class = as.vector(row(item)), indicator = indicator,
                 category = as.character(as.vector(col(item))), probability = as.vector(item))
    }))
  }))
  list(items = items,
       joint = data.frame(a = as.vector(row(design$joint)), b = as.vector(col(design$joint)),
                          probability = as.vector(design$joint)))
}

# Standard errors of the free parameters (every item probability but the last
# category's, every joint cell but the last) from the observed information of
# cv_log_likelihood(), differentiated numerically.
cv_standard_errors <- function(data, items, joint) {
  last <- as.character(stats::ave(as.integer(items$category),
                                  items$class_variable, items$class, items$indicator,
                                  FUN = max))
  free_item <- items$category != last
  free_joint <- seq_len(nrow(joint)) < nrow(joint)
  group <- paste(items$class_variable, items$class, items$indicator)
  value <- function(theta) {
    items$probability[free_item] <- theta[seq_len(sum(free_item))]
    used <- tapply(ifelse(free_item, items$probability, 0), group, sum)
    items$probability[!free_item] <- 1 - used[group[!free_item]]
    joint$probability[free_joint] <- theta[-seq_len(sum(free_item))]
    joint$probability[!free_joint] <- 1 - sum(joint$probability[free_joint])
    cv_log_likelihood(data, items, joint)
  }
  estimate <- c(items$probability[free_item], joint$probability[free_joint])
  # numDeriv's default first step is 10% of each value, which carries a
  # probability above 0.91 past 1; a 1% step keeps every evaluation inside.
  information <- -numDeriv::hessian(value, estimate, method.args = list(d = 0.01))
  errors <- sqrt(diag(solve(information)))
  stopifnot("every standard error is a positive number" = all(is.finite(errors) & errors > 0))
  list(items = cbind(items[free_item, c("class_variable", "class", "indicator", "category")],
                     error = errors[seq_len(sum(free_item))]),
       joint = cbind(joint[free_joint, c("a", "b")], error = errors[-seq_len(sum(free_item))]))
}

test_that("the parameters of data drawn from the model are recovered", {
  skip_without_reference("numDeriv")
  design <- cv_recovery
  truth <- cv_truth(design)
  invisible(lapply(design$seeds, function(seed) {
    data <- cv_draw(seed, design)
    fit <- lca(data, class_variables = lapply(design$items, names), n_classes = c(a = 2, b = 3),
               n_starts = 20, seed = 1, tol = 1e-10, max_iter = 20000)
    aligned <- cv_aligned(fit, truth$items)
    errors <- cv_standard_errors(data, aligned$items, aligned$joint)
    reference <- "independent: recovery of the parameters of a base R generator of the model"
    note <- paste("n = 3000. Four standard errors of the estimate, from the observed information",
                  "of the likelihood written in this file (numDeriv); fixed before the run.")
    items <- merge(merge(aligned$items, truth$items, suffixes = c("", "_truth"),
                         by = c("class_variable", "class", "indicator", "category")),
                   errors$items, by = c("class_variable", "class", "indicator", "category"))
    stopifnot("every free item probability is compared" = nrow(items) == nrow(errors$items))
    invisible(lapply(seq_len(nrow(items)), function(row) {
      expect_reference(
        items$probability[[row]], items$probability_truth[[row]], reference = reference,
        covers = cv_covers,
        quantity = sprintf("P(%s = %s | %s = %d), seed %d", items$indicator[[row]],
                           items$category[[row]], items$class_variable[[row]],
                           items$class[[row]], seed),
        tolerance = 4 * items$error[[row]], note = note)
    }))
    joint <- merge(merge(aligned$joint, truth$joint, by = c("a", "b"), suffixes = c("", "_truth")),
                   errors$joint, by = c("a", "b"))
    stopifnot("every free joint cell is compared" = nrow(joint) == nrow(errors$joint))
    invisible(lapply(seq_len(nrow(joint)), function(row) {
      expect_reference(
        joint$probability[[row]], joint$probability_truth[[row]], reference = reference,
        covers = cv_covers,
        quantity = sprintf("P(a = %d, b = %d), seed %d", joint$a[[row]], joint$b[[row]], seed),
        tolerance = 4 * joint$error[[row]], note = note)
    }))
  }))
})

# ---- poLCA ------------------------------------------------------------------

test_that("independent class variables are two poLCA models", {
  skip_without_reference("poLCA")
  invisible(lapply(names(cv_designs), function(name) {
    design <- cv_designs[[name]]
    data <- cv_data(name)
    fit <- cv_fit(name, "independent")
    separate <- lapply(c(a = "a", b = "b"), function(label) {
      formula <- stats::as.formula(sprintf("cbind(%s) ~ 1",
                                           paste(design$sets[[label]], collapse = ", ")))
      withr::with_seed(1, poLCA::poLCA(formula, data, nclass = design$sizes[[label]],
                                       nrep = 20, tol = 1e-12, maxiter = 20000, na.rm = FALSE,
                                       verbose = FALSE))
    })
    # Two EMs that stop on the change of the same log likelihood (1e-10 and
    # 1e-12): 1e-8 relative, 3e-5 on the smallest value here.
    expect_reference(as.numeric(logLik(fit)), separate$a$llik + separate$b$llik,
                     reference = "poLCA", covers = cv_covers,
                     quantity = sprintf("log likelihood as the sum of two models, %s", name),
                     tolerance = 1e-8, measure = "relative")
    theirs <- do.call(rbind, lapply(c("a", "b"), function(label) {
      do.call(rbind, lapply(design$sets[[label]], function(indicator) {
        item <- separate[[label]]$probs[[indicator]]
        data.frame(class_variable = label, class = as.vector(row(item)), indicator = indicator,
                   category = as.character(as.vector(col(item))), probability = as.vector(item))
      }))
    }))
    aligned <- cv_aligned(fit, theirs)
    # A parameter is less sharply determined than the log likelihood by an EM
    # that stops on the log likelihood: 1e-4, fixed before the first run.
    expect_reference(aligned$items, theirs, reference = "poLCA", covers = cv_covers,
                     quantity = sprintf("item probabilities, %s", name), tolerance = 1e-4,
                     key = c("class_variable", "class", "indicator", "category"))
    margins <- stats::aggregate(probability ~ a, aligned$joint, sum)
    expect_reference(margins$probability, unname(separate$a$P), reference = "poLCA",
                     covers = cv_covers, quantity = sprintf("class shares of a, %s", name),
                     tolerance = 1e-4, key = sprintf("class %d", margins$a))
    margins <- stats::aggregate(probability ~ b, aligned$joint, sum)
    expect_reference(margins$probability, unname(separate$b$P), reference = "poLCA",
                     covers = cv_covers, quantity = sprintf("class shares of b, %s", name),
                     tolerance = 1e-4, key = sprintf("class %d", margins$b))
  }))
})

# ---- Mplus and Latent GOLD --------------------------------------------------

cv_mplus <- reference_fixture("fixtures/class-variables-mplus.json")

test_that("two class variables are Mplus 9.1.1's, saturated and independent", {
  rows_of <- function(table, name, association) {
    table[table$data == name & table$association == association, , drop = FALSE]
  }
  invisible(lapply(seq_len(nrow(cv_runs)), function(index) {
    name <- cv_runs$data[[index]]
    association <- cv_runs$association[[index]]
    label <- sprintf("%s, %s", name, association)
    fit <- cv_fit(name, association)
    expected <- rows_of(cv_mplus$fit, name, association)
    table <- as.data.frame(fit, what = "fit")
    expect_reference(table$n_parameters, expected$n_parameters, reference = cv_mplus,
                     covers = cv_covers, quantity = sprintf("free parameters, %s", label),
                     tolerance = 0)
    # Printed to three decimals: half a unit of the last digit.
    expect_reference(unlist(table[c("log_likelihood", "aic", "bic")]),
                     unlist(expected[c("log_likelihood", "aic", "bic")]), reference = cv_mplus,
                     covers = cv_covers,
                     quantity = sprintf("log likelihood, AIC and BIC, %s", label),
                     tolerance = 0.0005)
    probabilities <- rows_of(cv_mplus$probabilities, name, association)
    probabilities$category <- as.character(probabilities$category)
    aligned <- cv_aligned(fit, probabilities)
    keys <- c("class_variable", "class", "indicator", "category")
    expect_reference(aligned$items, probabilities[c(keys, "probability")], reference = cv_mplus,
                     covers = cv_covers, quantity = sprintf("item probabilities, %s", label),
                     tolerance = 0.0005, key = keys)
    # Printed to five decimals; compared at half a unit of the fourth, the
    # precision two EM maxima that stop on the log likelihood share.
    patterns <- rows_of(cv_mplus$patterns, name, association)
    expect_reference(aligned$joint,
                     data.frame(a = patterns$a, b = patterns$b, probability = patterns$proportion),
                     reference = cv_mplus, covers = cv_covers,
                     quantity = sprintf("joint class probabilities, %s", label),
                     tolerance = 0.00005, key = c("a", "b"))
  }))
})

cv_latentgold <- reference_fixture("fixtures/class-variables-latentgold.json")

test_that("two class variables are Latent GOLD 6.1's, saturated and independent", {
  key <- sprintf("%s, %s", cv_runs$data, cv_runs$association)
  fits <- lapply(seq_len(nrow(cv_runs)), function(index) {
    cv_fit(cv_runs$data[[index]], cv_runs$association[[index]])
  })
  expected <- merge(cv_runs, cv_latentgold$fit, sort = FALSE)
  stopifnot("the stored fits are in the order of the runs" =
              identical(sprintf("%s, %s", expected$data, expected$association), key))
  expect_reference(vapply(fits, function(fit) attr(logLik(fit), "df"), numeric(1L)),
                   expected$n_parameters, reference = cv_latentgold, covers = cv_covers,
                   quantity = "number of parameters, two class variables", tolerance = 0,
                   key = key)
  # Printed to four decimals: half a unit of the last digit.
  expect_reference(vapply(fits, function(fit) as.numeric(logLik(fit)), numeric(1L)),
                   expected$log_likelihood, reference = cv_latentgold, covers = cv_covers,
                   quantity = "log likelihood, two class variables", tolerance = 5e-5,
                   key = key)
})
