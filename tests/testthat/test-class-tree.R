# Latent class trees (van den Bergh, Schmittmann and Vermunt 2017):
# class_tree(). Designs and tolerances: equivalence/class-trees-response-styles.

skip_on_cran()

# D1: two top classes on y1-y4, two subclasses inside each on y5-y8.
nested_items <- function(seed = 20261214, n = 800) {
  set.seed(seed)
  top <- rep(c(1L, 2L), each = n / 2)
  sub <- rep(c(1L, 2L, 1L, 2L), each = n / 4)
  draw <- function(class) rbinom(n, 1, ifelse(class == 1L, 0.9, 0.1))
  items <- as.data.frame(c(replicate(4, draw(top), simplify = FALSE),
                           replicate(4, draw(sub), simplify = FALSE)))
  names(items) <- paste0("y", 1:8)
  list(data = items, truth = 2L * (top - 1L) + sub)
}

# D2: one class.
flat_items <- function(seed = 20261215, n = 400) {
  set.seed(seed)
  items <- as.data.frame(replicate(6, rbinom(n, 1, 0.5), simplify = FALSE))
  names(items) <- paste0("y", 1:6)
  items
}

# D3: continuous, nested.
nested_scores <- function(seed = 20261216, n = 600) {
  set.seed(seed)
  top <- rep(c(-4, 4), each = n / 2)
  sub <- rep(c(-2, 2, -2, 2), each = n / 4)
  list(data = data.frame(x1 = rnorm(n, top), x2 = rnorm(n, top),
                         x3 = rnorm(n, sub), x4 = rnorm(n, sub)),
       truth = rep(1:4, each = n / 4))
}

# D4: two classes, a weight per unit, five units of weight zero.
weighted_items <- function(seed = 20261217, n = 300) {
  set.seed(seed)
  class <- sample(1:2, n, TRUE)
  items <- as.data.frame(replicate(
    5, rbinom(n, 1, ifelse(class == 1L, 0.85, 0.15)), simplify = FALSE))
  names(items) <- paste0("y", 1:5)
  items$w <- runif(n)
  items$w[1:5] <- 0
  items
}

# Share of units whose modal leaf maps onto their true class, each leaf
# mapped to the true class it holds most of.
leaf_agreement <- function(tree, truth) {
  posteriors <- as.data.frame(tree, what = "posteriors")
  modal <- subset(posteriors, modal)
  modal <- modal[order(modal$row), ]
  counts <- table(modal$leaf, truth)
  sum(apply(counts, 1L, max)) / length(truth)
}

# An independent weighted EM for a two-class model of binary items: maximises
# sum_i w_i log sum_k pi_k prod_j p_jk^y (1 - p_jk)^(1 - y).
hand_em <- function(y, w, posterior, iterations = 20000L, tolerance = 1e-13) {
  log_likelihood <- function(share, p) {
    density <- vapply(1:2, function(k) {
      share[k] * exp(y %*% log(p[, k]) + (1 - y) %*% log(1 - p[, k]))
    }, numeric(nrow(y)))
    list(value = sum(w * log(rowSums(density))),
         posterior = density / rowSums(density))
  }
  m_step <- function(posterior) {
    weighted <- w * posterior
    list(share = colSums(weighted) / sum(weighted),
         p = crossprod(y, weighted) / rep(colSums(weighted), each = ncol(y)))
  }
  state <- m_step(posterior)
  first <- log_likelihood(state$share, state$p)
  previous <- first
  # A loop because each EM step needs the previous one's posterior.
  for (iteration in seq_len(iterations)) {
    state <- m_step(previous$posterior)
    current <- log_likelihood(state$share, state$p)
    done <- abs(current$value - previous$value) < tolerance
    previous <- current
    if (done) break
  }
  list(at_start = first$value, value = previous$value, p = state$p,
       share = state$share)
}

test_that("the first split is the ordinary two-class fit", {
  design <- nested_items()
  set.seed(11)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 1)
  set.seed(11)
  # The root fits one class, then two: the same draws as these two calls.
  one <- lca(design$data, names(design$data), n_classes = 1)
  two <- lca(design$data, names(design$data), n_classes = 2)
  nodes <- as.data.frame(tree)
  root <- subset(nodes, node == 1)
  expect_equal(root$log_likelihood_with, two$log_likelihood, tolerance = 1e-8,
               scale = 1)
  expect_equal(root$log_likelihood_without, one$log_likelihood, tolerance = 1e-8,
               scale = 1)
  # One class in closed form: sum over items of n_c log(n_c / n).
  closed <- sum(vapply(design$data, function(item) {
    counts <- table(item)
    sum(counts * log(counts / length(item)))
  }, numeric(1L)))
  expect_equal(root$log_likelihood_without, closed, tolerance = 1e-8, scale = 1)
  # The criterion by hand, with the node's size.
  n <- nrow(design$data)
  expect_equal(root$size, n)
  expect_equal(root$criterion_with,
               -2 * two$log_likelihood + two$n_parameters * log(n),
               tolerance = 1e-8, scale = 1)
  expect_equal(root$criterion_without, -2 * closed + 8 * log(n),
               tolerance = 1e-8, scale = 1)
  expect_true(root$kept)
  expect_identical(nodes$node, 1:3)
  expect_identical(nodes$parent, c(NA, 1L, 1L))
  # Nodes at max_depth are not fitted.
  expect_true(all(is.na(nodes$criterion_with[2:3])))
  expect_true(all(nodes$leaf[2:3]))
})

test_that("the root split agrees with poLCA", {
  skip_if_not_installed("poLCA")
  design <- nested_items()
  set.seed(11)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 1)
  coded <- design$data + 1L
  set.seed(3)
  reference <- poLCA::poLCA(
    as.formula(sprintf("cbind(%s) ~ 1", paste(names(coded), collapse = ","))),
    coded, nclass = 2, nrep = 5, verbose = FALSE, tol = 1e-12, maxiter = 5000)
  expect_equal(subset(as.data.frame(tree), node == 1)$log_likelihood_with,
               reference$llik, tolerance = 1e-4, scale = 1)
})

test_that("four nested classes come back as a depth-2 tree", {
  design <- nested_items()
  set.seed(12)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 3)
  nodes <- as.data.frame(tree)
  leaves <- subset(nodes, leaf)
  expect_identical(nrow(leaves), 4L)
  expect_identical(leaves$depth, rep(2L, 4L))
  expect_identical(subset(nodes, kept)$node, 1:3)
  expect_gte(leaf_agreement(tree, design$truth), 0.90)
  # Children partition their parent.
  child_total <- tapply(nodes$size[-1L], nodes$parent[-1L], sum)
  expect_equal(as.vector(child_total),
               nodes$size[match(as.integer(names(child_total)), nodes$node)],
               tolerance = 1e-8, scale = 1)
  # The larger child has the even number.
  expect_true(all(nodes$size[match(c(2L, 4L, 6L), nodes$node)] >=
                    nodes$size[match(c(3L, 5L, 7L), nodes$node)]))
})

test_that("leaf posteriors sum to one and are the product along the path", {
  design <- nested_items()
  set.seed(12)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 2)
  posteriors <- as.data.frame(tree, what = "posteriors")
  expect_identical(names(posteriors), c("row", "leaf", "posterior", "modal"))
  totals <- tapply(posteriors$posterior, posteriors$row, sum)
  expect_equal(as.vector(totals), rep(1, nrow(design$data)), tolerance = 1e-12,
               scale = 1)
  expect_identical(as.vector(tapply(posteriors$modal, posteriors$row, sum)),
                   rep(1L, nrow(design$data)))
  # Product along the path, from the stored two-class fits.
  records <- tree$nodes
  numbers <- vapply(records, function(record) record$row$node, integer(1L))
  split_posterior <- function(parent, child) {
    record <- records[[which(numbers == parent)]]
    record$fit$subject_posteriors[, record$children[child - 2L * parent + 1L]]
  }
  by_hand <- split_posterior(1L, 2L) * split_posterior(2L, 5L)
  expect_equal(subset(posteriors, leaf == 5L)$posterior, by_hand,
               tolerance = 1e-12, scale = 1)
})

test_that("a one-class design gives no split", {
  items <- flat_items()
  set.seed(13)
  tree <- class_tree(items, names(items), type = "lca")
  nodes <- as.data.frame(tree)
  expect_identical(nrow(nodes), 1L)
  expect_false(nodes$kept)
  expect_true(nodes$leaf)
  expect_gt(nodes$criterion_with, nodes$criterion_without)
  posteriors <- as.data.frame(tree, what = "posteriors")
  expect_identical(posteriors$posterior, rep(1, nrow(items)))
  expect_identical(nrow(as.data.frame(tree, what = "parameters")), 0L)
})

test_that("continuous indicators: a nested design is a depth-2 tree", {
  design <- nested_scores()
  set.seed(14)
  tree <- class_tree(design$data, names(design$data), type = "lpa", max_depth = 2)
  set.seed(14)
  one <- lpa(design$data, names(design$data), n_profiles = 1)
  two <- lpa(design$data, names(design$data), n_profiles = 2)
  nodes <- as.data.frame(tree)
  root <- subset(nodes, node == 1)
  expect_equal(root$log_likelihood_with, two$log_likelihood, tolerance = 1e-8,
               scale = 1)
  expect_equal(root$log_likelihood_without, one$log_likelihood, tolerance = 1e-8,
               scale = 1)
  expect_identical(sum(nodes$leaf), 4L)
  expect_identical(subset(nodes, leaf)$depth, rep(2L, 4L))
  expect_gte(leaf_agreement(tree, design$truth), 0.95)
  means <- as.data.frame(tree, what = "parameters")
  expect_identical(names(means), c("parent", "node", "indicator", "mean",
                                   "variance", "standard_deviation"))
  expect_identical(sort(unique(means$node)), 2:7)
  totals <- tapply(as.data.frame(tree, what = "posteriors")$posterior,
                   as.data.frame(tree, what = "posteriors")$row, sum)
  expect_equal(as.vector(totals), rep(1, nrow(design$data)), tolerance = 1e-12,
               scale = 1)
})

test_that("a weighted node fit is the fit of the weighted likelihood", {
  items <- weighted_items()
  vars <- paste0("y", 1:5)
  y <- as.matrix(items[vars])
  set.seed(15)
  tree <- class_tree(items, vars, type = "lca", max_depth = 1, weights = "w")
  nodes <- as.data.frame(tree)
  root <- subset(nodes, node == 1)
  # Root weights sum to the number of units of positive weight.
  w <- items$w * sum(items$w > 0) / sum(items$w)
  expect_equal(root$size, sum(items$w > 0), tolerance = 1e-8, scale = 1)
  # One class in closed form: weighted proportions.
  closed <- sum(vapply(vars, function(name) {
    p <- sum(w * items[[name]]) / sum(w)
    sum(w * (items[[name]] * log(p) + (1 - items[[name]]) * log(1 - p)))
  }, numeric(1L)))
  expect_equal(root$log_likelihood_without, closed, tolerance = 1e-8, scale = 1)
  # Two classes: the hand EM started from the package's posteriors stays there.
  record <- tree$nodes[[1L]]
  package_posterior <- record$fit$subject_posteriors
  package_posterior[w <= 0, ] <- 0.5
  by_hand <- hand_em(y, w, package_posterior)
  expect_equal(root$log_likelihood_with, by_hand$value, tolerance = 1e-6, scale = 1)
  # The response probabilities of the two children are the hand EM's.
  parameters <- as.data.frame(tree, what = "parameters")
  expect_identical(names(parameters), c("parent", "node", "indicator", "category",
                                        "probability", "threshold"))
  endorsed <- subset(parameters, category == "1")
  expect_identical(endorsed$indicator, rep(vars, times = 2L))
  expect_equal(endorsed$probability,
               as.vector(by_hand$p[, record$children]), tolerance = 1e-5,
               scale = 1)
  # ... and from a start of its own it reaches the same maximum.
  own <- hand_em(y, w, cbind(rowMeans(y) > 0.5, rowMeans(y) <= 0.5) * 0.8 + 0.1)
  expect_equal(root$log_likelihood_with, own$value, tolerance = 1e-6, scale = 1)
  # Units of weight zero are in no node.
  posteriors <- as.data.frame(tree, what = "posteriors")
  expect_true(all(is.na(subset(posteriors, row <= 5)$posterior)))
  expect_false(anyNA(subset(posteriors, row > 5)$posterior))

  # A child node: weights = root weight x posterior, on that scale.
  set.seed(16)
  deep <- class_tree(items, vars, type = "lca", max_depth = 2, weights = "w",
                     criterion = "aic")
  deep_nodes <- as.data.frame(deep)
  child <- subset(deep_nodes, node == 2)
  child_weights <- deep$nodes[[which(vapply(
    deep$nodes, function(record) record$row$node, integer(1L)) == 2L)]]$weights
  expect_equal(child$size, sum(child_weights), tolerance = 1e-8, scale = 1)
  child_closed <- sum(vapply(vars, function(name) {
    p <- sum(child_weights * items[[name]]) / sum(child_weights)
    sum(child_weights * (items[[name]] * log(p) + (1 - items[[name]]) * log(1 - p)))
  }, numeric(1L)))
  expect_equal(child$log_likelihood_without, child_closed, tolerance = 1e-8,
               scale = 1)
  expect_equal(child$criterion_without, -2 * child_closed + 2 * 5,
               tolerance = 1e-8, scale = 1)
})

test_that("invalid arguments are refused by class", {
  items <- flat_items()
  expect_error(class_tree(items, names(items), type = "lta"),
               class = "latents_bad_argument")
  expect_error(class_tree(items, names(items), criterion = "icl"),
               class = "latents_bad_argument")
  expect_error(class_tree(items, names(items), max_depth = 0),
               class = "latents_bad_argument")
  expect_error(class_tree(items, names(items), max_depth = 1.5),
               class = "latents_bad_argument")
  expect_error(class_tree(items, c("y1", "nope")), class = "latents_bad_argument")
  expect_error(class_tree(items, names(items), n_classes = 3),
               class = "latents_bad_argument")
  expect_error(class_tree(items, names(items), weights = "nope"),
               class = "latents_bad_weights")
  expect_error(class_tree(as.matrix(items), names(items)))
  set.seed(13)
  tree <- class_tree(items, names(items), max_depth = 1)
  expect_error(as.data.frame(tree, what = "leaves"), class = "latents_bad_argument")
})

test_that("the tree prints", {
  design <- nested_items()
  set.seed(12)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 2)
  printed <- capture.output(print(tree))
  expect_match(printed[1L], "Latent class tree \\(lca, criterion BIC")
  expect_match(printed[1L], "4 leaves from 7 nodes")
  expect_false(any(grepl("$", printed, fixed = TRUE)))
  expect_identical(summary(tree), as.data.frame(tree))
})
