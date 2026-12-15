# lca(class_variables = ): a latent class model with two class variables
# (ledger LCA-14). The designs, references and tolerances are those of
# equivalence/several-class-variables/README.md, fixed before any comparison.

skip_on_cran()

# Draw a two-class-variable data set: `joint` is the C1 x C2 table, `items_a`
# and `items_b` are lists of classes-by-categories probability matrices.
.scv_simulate <- function(n, joint, items_a, items_b) {
  cell <- sample.int(length(joint), n, replace = TRUE, prob = as.vector(joint))
  class_a <- row(joint)[cell]
  class_b <- col(joint)[cell]
  draw <- function(items, classes) {
    lapply(items, function(item) {
      vapply(classes, function(k) sample.int(ncol(item), 1L, prob = item[k, ]),
             integer(1L))
    })
  }
  data <- as.data.frame(c(draw(items_a, class_a), draw(items_b, class_b)))
  names(data) <- paste0("u", seq_along(data))
  data
}

# Largest absolute difference below an absolute tolerance (the kit's tolerances
# are absolute; `expect_equal()` compares relatively).
expect_close <- function(object, expected, tolerance) {
  expect_lt(max(abs(unlist(object) - unlist(expected))), tolerance)
}

.scv_binary <- function(p) cbind(1 - p, p)

# D1 of the kit.
.scv_d1 <- local({
  set.seed(20261214)
  joint <- matrix(c(.25, .05, .10, .15, .05, .40), 2)
  items_a <- rep(list(.scv_binary(c(.85, .15))), 3)
  items_b <- list(.scv_binary(c(.9, .5, .1)), .scv_binary(c(.9, .1, .5)),
                  .scv_binary(c(.1, .9, .5)),
                  rbind(c(.7, .2, .1), c(.1, .2, .7), c(.2, .6, .2)))
  list(data = .scv_simulate(600, joint, items_a, items_b), joint = joint,
       items_a = items_a, items_b = items_b,
       sets = list(a = paste0("u", 1:3), b = paste0("u", 4:7)))
})

.scv_fit_d1 <- function(association) {
  lca(.scv_d1$data, class_variables = .scv_d1$sets, n_classes = c(a = 2, b = 3),
      association = association, n_starts = 10, seed = 1, tol = 1e-10)
}

# The log likelihood of an ordinary latent class model: `shares` over K
# classes, `items` a named list of K-by-categories matrices. Written out by
# hand, with no package code.
.scv_plain_log_likelihood <- function(data, shares, items) {
  per_class <- vapply(seq_along(shares), function(k) {
    shares[[k]] * Reduce(`*`, lapply(names(items), function(indicator) {
      items[[indicator]][k, match(as.character(data[[indicator]]),
                                  colnames(items[[indicator]]))]
    }))
  }, numeric(nrow(data)))
  sum(log(rowSums(per_class)))
}

# The saturated fit as an ordinary C1*C2-class model: joint cell k is a class,
# and an item's probabilities are those of its own variable's class in the cell.
.scv_mapped <- function(fit) {
  sizes <- fit$n_classes
  cell_a <- rep(seq_len(sizes[[1L]]), times = sizes[[2L]])
  cell_b <- rep(seq_len(sizes[[2L]]), each = sizes[[1L]])
  list(shares = as.vector(fit$joint),
       items = c(lapply(fit$item_probabilities[[1L]], function(item) item[cell_a, ]),
                 lapply(fit$item_probabilities[[2L]], function(item) item[cell_b, ])))
}

test_that("an independent model is two separate latent class models (T1, T2, T7)", {
  fit <- .scv_fit_d1("independent")
  separate_a <- quietly(lca(.scv_d1$data, .scv_d1$sets$a, 2, n_starts = 10, seed = 1,
                            tol = 1e-10))
  separate_b <- quietly(lca(.scv_d1$data, .scv_d1$sets$b, 3, n_starts = 10, seed = 1,
                            tol = 1e-10))
  expect_s3_class(fit, "latents_class_variables")
  expect_true(fit$converged)
  expect_close(fit$log_likelihood,
               separate_a$log_likelihood + separate_b$log_likelihood, tolerance = 1e-5)
  expect_identical(fit$n_parameters,
                   as.integer(separate_a$n_parameters + separate_b$n_parameters))
  expect_identical(fit$n_parameters, as.integer(1 + 2 + 2 * 3 + 3 * (3 + 2)))
  # Classes are matched by their sorted shares and their sorted probabilities
  # of each indicator's first category.
  marginal <- as.data.frame(fit, what = "marginal")
  expect_close(sort(subset(marginal, class_variable == "a")$probability),
               sort(as.vector(separate_a$profile_probabilities)), tolerance = 1e-3)
  expect_close(sort(subset(marginal, class_variable == "b")$probability),
               sort(as.vector(separate_b$profile_probabilities)), tolerance = 1e-3)
  ordered <- function(items, shares) {
    lapply(items, function(item) unname(item[order(shares), , drop = FALSE]))
  }
  expect_close(
    ordered(fit$item_probabilities$a, rowSums(fit$joint)),
    ordered(unname(separate_a$response_probabilities[.scv_d1$sets$a]),
            as.vector(separate_a$profile_probabilities)), tolerance = 1e-3)
  expect_close(
    ordered(fit$item_probabilities$b, colSums(fit$joint)),
    ordered(unname(separate_b$response_probabilities[.scv_d1$sets$b]),
            as.vector(separate_b$profile_probabilities)), tolerance = 1e-3)
  # The joint table of an independent model is the product of its margins.
  expect_equal(unname(fit$joint),
               unname(outer(rowSums(fit$joint), colSums(fit$joint))),
               tolerance = 1e-12)
})

test_that("a saturated model is a constrained C1*C2-class model (T3, T4, T7)", {
  fit <- .scv_fit_d1("saturated")
  mapped <- .scv_mapped(fit)
  expect_true(fit$converged)
  # By hand.
  expect_close(.scv_plain_log_likelihood(.scv_d1$data, mapped$shares, mapped$items),
               fit$log_likelihood, tolerance = 1e-8)
  # By the released single-class-variable density.
  indicators <- unlist(.scv_d1$sets, use.names = FALSE)
  codes <- vapply(indicators, function(indicator) {
    match(as.character(.scv_d1$data[[indicator]]), colnames(mapped$items[[indicator]]))
  }, integer(nrow(.scv_d1$data)))
  density <- .multilpa_categorical_log_density(codes, unname(mapped$items[indicators]))
  expect_close(sum(log(rowSums(exp(density) * rep(mapped$shares, each = nrow(codes))))),
               fit$log_likelihood, tolerance = 1e-8)
  expect_close(.scv_log_likelihood(fit, .scv_d1$data), fit$log_likelihood, tolerance = 1e-10)
  expect_identical(fit$n_parameters, as.integer(5 + 2 * 3 + 3 * (3 + 2)))
  # Nesting: independent within saturated within the unrestricted 6-class model.
  independent <- .scv_fit_d1("independent")
  unrestricted <- quietly(lca(.scv_d1$data, indicators, 6, n_starts = 20, seed = 1))
  expect_lte(independent$log_likelihood, fit$log_likelihood + 1e-6)
  expect_lte(fit$log_likelihood, unrestricted$log_likelihood + 1e-6)
})

test_that("the estimates are a stationary point of the likelihood", {
  fit <- .scv_fit_d1("saturated")
  # Moving any joint cell's mass to another cell lowers the likelihood.
  moved <- vapply(seq_len(5L), function(cell) {
    other <- fit
    shift <- min(0.01, other$joint[cell] / 2)
    other$joint[cell] <- other$joint[cell] - shift
    other$joint[cell + 1L] <- other$joint[cell + 1L] + shift
    .scv_log_likelihood(other, .scv_d1$data)
  }, numeric(1L))
  expect_true(all(moved < fit$log_likelihood))
})

test_that("the tables are tidy and consistent (T5)", {
  fit <- .scv_fit_d1("saturated")
  items <- as.data.frame(fit)
  expect_named(items, c("class_variable", "class", "indicator", "category", "probability"))
  expect_identical(nrow(items), as.integer(2 * 2 * 3 + 3 * 2 * 3 + 3 * 3))
  totals <- aggregate(probability ~ class_variable + class + indicator, items, sum)
  expect_equal(totals$probability, rep(1, nrow(totals)), tolerance = 1e-12)
  joint <- as.data.frame(fit, what = "joint")
  expect_named(joint, c("a", "b", "probability"))
  expect_equal(sum(joint$probability), 1, tolerance = 1e-12)
  conditional <- as.data.frame(fit, what = "conditional")
  expect_equal(aggregate(probability ~ a, conditional, sum)$probability, c(1, 1),
               tolerance = 1e-12)
  marginal <- as.data.frame(fit, what = "marginal")
  expect_equal(aggregate(probability ~ class_variable, marginal, sum)$probability,
               c(1, 1), tolerance = 1e-12)
  posterior <- as.data.frame(fit, what = "posterior")
  expect_identical(nrow(posterior), as.integer(600 * 5))
  sums <- aggregate(probability ~ observation + class_variable, posterior, sum)
  expect_equal(sums$probability, rep(1, 1200), tolerance = 1e-10)
  # The posterior means are the marginal class probabilities (an EM identity).
  expect_equal(aggregate(probability ~ class + class_variable, posterior, mean)$probability,
               marginal$probability, tolerance = 1e-4)
  classification <- as.data.frame(fit, what = "classification")
  expect_named(classification, c("observation", "a", "b"))
  expect_identical(nrow(classification), 600L)
  expect_identical(nrow(as.data.frame(fit, what = "fit")), 1L)
  # The regression of b on a rebuilds the conditional table.
  regression <- as.data.frame(fit, what = "regression")
  expect_named(regression, c("outcome", "outcome_class", "term", "estimate"))
  expect_identical(nrow(regression), 4L)
  logits <- matrix(regression$estimate, 2, 2)  # rows: intercept, slope of a class 1
  linear <- rbind(c(logits[1, ] + logits[2, ], 0), c(logits[1, ], 0))
  rebuilt <- exp(linear) / rowSums(exp(linear))
  expect_equal(as.vector(rebuilt), conditional$probability, tolerance = 1e-10)
  expect_equal(as.numeric(logLik(fit)), fit$log_likelihood)
  expect_output(print(fit), "two class variables: a \\(2 classes, 3 indicators\\), b \\(3 classes, 4 indicators\\)")
  expect_output(print(fit), "Association: saturated")
  # Registered, so a fit prints this way at the console and not as a list.
  expect_false(is.null(utils::getS3method("print", "latents_class_variables",
                                          optional = TRUE, envir = globalenv())))
})

test_that("the generating parameters are recovered (T6)", {
  set.seed(20261215)
  joint <- matrix(c(.25, .05, .10, .15, .05, .40), 2)
  items_a <- rep(list(.scv_binary(c(.9, .1))), 5)
  items_b <- list(.scv_binary(c(.9, .9, .1)), .scv_binary(c(.9, .1, .9)),
                  .scv_binary(c(.1, .9, .9)), .scv_binary(c(.9, .1, .1)),
                  .scv_binary(c(.1, .9, .1)))
  data <- .scv_simulate(3000, joint, items_a, items_b)
  fit <- lca(data, class_variables = list(a = paste0("u", 1:5), b = paste0("u", 6:10)),
             n_classes = c(a = 2, b = 3), n_starts = 10, seed = 1)
  # Match the classes of each variable to the generating ones by the nearest
  # item-probability profile.
  profile <- function(items) vapply(items, function(item) item[, 2L], numeric(nrow(items[[1L]])))
  match_classes <- function(estimated, truth) {
    apply(truth, 1L, function(row) which.min(colSums((t(estimated) - row)^2)))
  }
  order_a <- match_classes(profile(fit$item_probabilities$a), profile(items_a))
  order_b <- match_classes(profile(fit$item_probabilities$b), profile(items_b))
  expect_identical(sort(order_a), 1:2)
  expect_identical(sort(order_b), 1:3)
  expect_lt(max(abs(profile(fit$item_probabilities$a)[order_a, ] - profile(items_a))), 0.05)
  expect_lt(max(abs(profile(fit$item_probabilities$b)[order_b, ] - profile(items_b))), 0.05)
  expect_lt(max(abs(fit$joint[order_a, order_b] - joint)), 0.04)
})

test_that("missing responses are skipped, not dropped", {
  data <- .scv_d1$data
  data$u1[1:40] <- NA
  data$u5[30:80] <- NA
  fit <- lca(data, class_variables = .scv_d1$sets, n_classes = c(a = 2, b = 3),
             n_starts = 5, seed = 1)
  expect_identical(fit$n_obs, 600L)
  mapped <- .scv_mapped(fit)
  by_hand <- vapply(seq_along(mapped$shares), function(k) {
    mapped$shares[[k]] * Reduce(`*`, lapply(names(mapped$items), function(indicator) {
      value <- mapped$items[[indicator]][k, match(as.character(data[[indicator]]),
                                                  colnames(mapped$items[[indicator]]))]
      ifelse(is.na(value), 1, value)
    }))
  }, numeric(600))
  expect_close(sum(log(rowSums(by_hand))), fit$log_likelihood, tolerance = 1e-8)
})

test_that("lca() without class_variables is the call it always was", {
  indicators <- .scv_d1$sets$a
  before <- quietly(multilca(.scv_d1$data, indicators, id = NULL, n_profiles = 2,
                             n_starts = 2, seed = 1))
  after <- quietly(lca(.scv_d1$data, indicators, 2, n_starts = 2, seed = 1))
  expect_s3_class(after, "multilpa")
  expect_identical(after$log_likelihood, before$log_likelihood)
  expect_identical(after$response_probabilities, before$response_probabilities)
})

test_that("bad arguments are refused by class", {
  data <- .scv_d1$data
  sets <- .scv_d1$sets
  bad <- function(...) expect_error(lca(data, ...), class = "latents_bad_argument")
  bad(class_variables = sets, n_classes = c(a = 2, b = 3), association = "partial")
  bad(class_variables = c(sets, list(c = "u7")), n_classes = c(2, 3, 2))
  bad(class_variables = list(a = c("u1", "u2"), b = c("u2", "u3")), n_classes = c(2, 2))
  bad(class_variables = list(a = c("u1", "u2"), b = c("u3", "nope")), n_classes = c(2, 2))
  bad(class_variables = sets, n_classes = c(a = 2, c = 3))
  bad(class_variables = sets, n_classes = c(2, 3), model = "EEE")
  bad(class_variables = sets, n_classes = c(2, 3), known_class = "u1")
  bad(vars = c("u1", "u2"), class_variables = sets, n_classes = c(2, 3))
  bad(vars = sets$a, n_classes = 2, association = "independent")
  bad(class_variables = list(probability = sets$a, b = sets$b), n_classes = c(2, 3))
  expect_error(lca(data, class_variables = sets, n_classes = 2))
  expect_error(lca(data, class_variables = unname(sets), n_classes = c(2, 3)))
  constant <- transform(data, u1 = 1L)
  expect_error(lca(constant, class_variables = sets, n_classes = c(2, 3)),
               class = "latents_bad_data")
  expect_warning(lca(data, class_variables = sets, n_classes = c(2, 3), n_starts = 1,
                     seed = 1, max_iter = 2),
                 class = "latents_no_converge")
  fit <- .scv_fit_d1("independent")
  expect_error(as.data.frame(fit, what = "nothing"), class = "latents_bad_argument")
})

test_that("a seed makes the fit reproducible and leaves the caller's stream alone", {
  set.seed(99)
  expected <- runif(1)
  set.seed(99)
  first <- .scv_fit_d1("saturated")
  expect_identical(runif(1), expected)
  expect_identical(.scv_fit_d1("saturated")$log_likelihood, first$log_likelihood)
})
