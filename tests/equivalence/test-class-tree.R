# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Latent class trees, class_tree() (van den Bergh, Schmittmann and Vermunt
# 2017): every node is fitted with one and with two classes on the data
# weighted by the units' posterior membership of the node, and a split is kept
# when the two-class criterion is lower. test-packages-class-tree.R holds the
# poLCA comparison of one root split. Here:
#   Latent GOLD 6.1    its latent class tree (`tree` options, `latent Cluster
#                      nominal 2 tree`), three datasets: eight binary items in
#                      a nested design of four classes (a), nine binary items
#                      with one branch that splits again and one that does not
#                      (b), four continuous indicators in a nested design of
#                      four profiles, with variances equal across the classes
#                      of a split (c); fixtures/make-class-tree-latentgold.R.
#   other R packages   every root split against poLCA (a, b) and mclust (c);
#                      the splits below the root of c against mclust's
#                      weighted EM, me.weighted().
#   independent code   the weighted log likelihoods of every node, the
#                      criteria and the leaf posteriors, written from the
#                      definition in base R at the reported estimates.
#   recovery           a nested tree drawn in base R, three seeds.
# Programs that do not fit the model: Mplus has no latent class tree. A node
# below the root is a model on fractional weights, which poLCA and BayesLCA do
# not take and flexmix refuses ("only integer weights allowed"), so the
# categorical splits below the root have no other R package.
# Dataset c has one variance per indicator in a split ("EEI"): with a variance
# of each class the two-class likelihood of a node is unbounded, and a program
# stops wherever its variance bound or its starts leave it.

tree_cases <- list(a = "lca", b = "lca", c = "lpa")
tree_data <- function(case) {
  data <- utils::read.csv(reference_data(file.path("data", sprintf("class-tree-%s.csv", case))))
  data[setdiff(names(data), "id")]
}
# 100 starts: the two-class model of a node that is not split has a flat
# likelihood with several local maxima. On dataset a, node 4, 20 and 50 starts
# end at -539.5267 and 100 starts at -539.2728, Latent GOLD's value.
tree_fits <- local({
  cache <- new.env()
  function(case) {
    if (is.null(cache[[case]])) {
      data <- tree_data(case)
      arguments <- c(list(data = data, vars = names(data), type = tree_cases[[case]], max_depth = 3,
                          n_starts = 100, tol = 1e-10, max_iter = 5000),
                     if (identical(tree_cases[[case]], "lpa")) list(model = "EEI"))
      set.seed(11)
      cache[[case]] <- do.call(class_tree, arguments)
    }
    cache[[case]]
  }
})

# A unit's weight in every node: the sum of its posteriors of the leaves below
# the node (node k has the children 2k and 2k + 1).
is_below <- function(leaf, node) {
  vapply(leaf, \(one) node %in% (one %/% 2^(0:floor(log2(one)))), logical(1))
}
node_weights <- function(tree) {
  posteriors <- as.data.frame(tree, what = "posteriors")
  nodes <- as.data.frame(tree)$node
  weights <- vapply(nodes, \(node) {
    below <- posteriors[is_below(posteriors$leaf, node), ]
    as.vector(tapply(below$posterior, below$row, sum))
  }, numeric(length(unique(posteriors$row))))
  colnames(weights) <- nodes
  weights
}
# The weighted maximum-likelihood one-class model in closed form: weighted
# category shares (categorical), weighted means and variances with divisor the
# sum of the weights (continuous).
hand_one_class <- function(type, data, weights) {
  total <- sum(weights)
  per_item <- vapply(data, \(item) {
    if (identical(type, "lca")) {
      counts <- tapply(weights, item, sum)
      sum(counts[counts > 0] * log(counts[counts > 0] / total))
    } else {
      mean <- sum(weights * item) / total
      -total / 2 * (log(2 * pi * sum(weights * (item - mean)^2) / total) + 1)
    }
  }, numeric(1))
  sum(per_item)
}
# The two-class model of a split at the reported class-specific parameters:
# units by children log densities, from the split's rows of the parameter table.
child_log_density <- function(type, data, parameters) {
  children <- sort(unique(parameters$node))
  density <- vapply(children, \(child) {
    rows <- parameters[parameters$node == child, ]
    per_item <- vapply(names(data), \(item) {
      one <- rows[rows$indicator == item, ]
      if (identical(type, "lca")) {
        log(one$probability[match(as.character(data[[item]]), as.character(one$category))])
      } else {
        stats::dnorm(data[[item]], one$mean, sqrt(one$variance), log = TRUE)
      }
    }, numeric(nrow(data)))
    rowSums(per_item)
  }, numeric(nrow(data)))
  colnames(density) <- children
  density
}
hand_split <- function(type, data, weights, parameters, proportions) {
  joint <- sweep(exp(child_log_density(type, data, parameters)), 2L, proportions, "*")
  list(log_likelihood = sum(weights * log(rowSums(joint))), posteriors = joint / rowSums(joint))
}
# Free parameters: per class the category probabilities (categorical) or the
# means, with one variance per indicator for all classes (continuous).
n_free <- function(type, data, n_classes) {
  if (identical(type, "lca")) {
    return(n_classes * sum(vapply(data, \(item) length(unique(item)) - 1, numeric(1))) + n_classes - 1)
  }
  n_classes * ncol(data) + ncol(data) + n_classes - 1
}

test_that("every node's log likelihoods, criteria and posteriors follow from the estimates", {
  reference <- "independent: weighted latent class and profile likelihoods of a tree's nodes, base R"
  covers <- c("class_tree()", "as.data.frame.latents_class_tree()")
  invisible(lapply(names(tree_cases), \(case) {
    type <- tree_cases[[case]]
    tree <- tree_fits(case)
    data <- tree_data(case)
    nodes <- as.data.frame(tree)
    parameters <- as.data.frame(tree, what = "parameters")
    weights <- node_weights(tree)
    fitted <- nodes[!is.na(nodes$log_likelihood_with), ]
    label <- sprintf("node %d", fitted$node)
    without <- vapply(fitted$node, \(node) {
      hand_one_class(type, data, weights[, as.character(node)])
    }, numeric(1))
    # A closed form against a one-class fit: rounding only.
    expect_reference(fitted$log_likelihood_without, without, reference = reference, covers = covers,
                     tolerance = 1e-10, measure = "relative", key = label,
                     quantity = sprintf("weighted one-class log likelihood, dataset %s", case))
    kept <- nodes[nodes$kept, ]
    splits <- lapply(kept$node, \(node) {
      children <- c(2L * node, 2L * node + 1L)
      # At a maximum the class proportions are the children's shares of the node.
      hand_split(type, data, weights[, as.character(node)], parameters[parameters$parent == node, ],
                 nodes$size[match(children, nodes$node)] / nodes$size[nodes$node == node])
    })
    with <- vapply(splits, `[[`, numeric(1), "log_likelihood")
    # The same likelihood at the reported parameters; the proportions are read
    # from the node sizes, which equal the fitted ones where EM stopped (1e-10
    # on the log likelihood), hence 1e-8.
    expect_reference(kept$log_likelihood_with, with, reference = reference, covers = covers,
                     tolerance = 1e-8, measure = "relative", key = sprintf("node %d", kept$node),
                     quantity = sprintf("weighted two-class log likelihood of the kept splits, dataset %s", case))
    penalty <- log(fitted$size)
    expect_reference(fitted$criterion_without, -2 * without + n_free(type, data, 1) * penalty,
                     reference = reference, covers = covers, tolerance = 1e-10, measure = "relative",
                     key = label, quantity = sprintf("BIC without the split, dataset %s", case))
    expect_reference(kept$criterion_with, -2 * with + n_free(type, data, 2) * log(kept$size),
                     reference = reference, covers = covers, tolerance = 1e-8, measure = "relative",
                     key = sprintf("node %d", kept$node),
                     quantity = sprintf("BIC with the split, kept splits, dataset %s", case))
    # A child's weights are the node's weights times the split's posteriors.
    children <- do.call(cbind, lapply(seq_along(splits), \(position) {
      weights[, as.character(kept$node[[position]])] * splits[[position]]$posteriors
    }))
    colnames(children) <- unlist(lapply(kept$node, \(node) c(2L * node, 2L * node + 1L)))
    posteriors <- as.data.frame(tree, what = "posteriors")
    hand_posterior <- children[cbind(posteriors$row, match(posteriors$leaf, colnames(children)))]
    # The proportions of a split are read here from the node sizes, the sums of
    # the reported posteriors, which are one E-step ahead of the proportions
    # the fit used; where EM stopped (1e-10 on the log likelihood) the two
    # differ by some 1e-8, and a posterior near 0.5 moves by as much: 1e-7.
    expect_reference(posteriors$posterior, hand_posterior, reference = reference, covers = covers,
                     tolerance = 1e-7, measure = "absolute",
                     key = sprintf("row %d, leaf %d", posteriors$row, posteriors$leaf),
                     quantity = sprintf("leaf posteriors, dataset %s", case))
    expect_reference(nodes$size[match(colnames(children), nodes$node)], unname(colSums(children)),
                     reference = reference, covers = covers, tolerance = 1e-8, measure = "relative",
                     key = sprintf("node %s", colnames(children)),
                     quantity = sprintf("size of the child nodes, dataset %s", case))
  }))
})

test_that("the tree agrees with Latent GOLD's latent class tree", {
  latentgold <- reference_fixture("fixtures/class-tree-latentgold.json")
  covers <- c("class_tree()", "as.data.frame.latents_class_tree()")
  invisible(lapply(names(tree_cases), \(case) {
    nodes <- as.data.frame(tree_fits(case))
    expected <- latentgold$nodes[latentgold$nodes$case == case, ]
    n <- nodes$size[nodes$node == 1L]
    key <- \(table) sprintf("node %d", table$node)
    nodes$key <- key(nodes)
    expected$key <- key(expected)
    nodes$split <- as.numeric(nodes$kept)
    expected$split <- as.numeric(expected$split)
    expect_reference(nodes[c("key", "split")], expected[c("key", "split")], key = "key",
                     reference = latentgold, covers = covers, tolerance = 0,
                     quantity = sprintf("whether a node is split (1) or a leaf (0), dataset %s", case))
    # A node's weights are posteriors of the splits above it, so they carry the
    # distance between the two programs' maxima of those splits: 1e-5 of the size.
    expect_reference(nodes[c("key", "size")], expected[c("key", "size")], key = "key",
                     reference = latentgold, covers = covers, tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("node sizes, dataset %s", case))
    below <- expected[!is.na(expected$log_likelihood_without), ]
    ours <- nodes[match(below$key, nodes$key), ]
    # Latent GOLD prints the node log likelihoods with four decimals, and the
    # weights differ as above: 1e-5 of the log likelihood.
    expect_reference(ours[c("key", "log_likelihood_without")], below[c("key", "log_likelihood_without")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-5,
                     measure = "relative",
                     quantity = sprintf("one-class log likelihood of the nodes below the root, dataset %s", case))
    expect_reference(nodes[c("key", "log_likelihood_with")], expected[c("key", "log_likelihood_with")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-5,
                     measure = "relative",
                     quantity = sprintf("two-class log likelihood of every node, dataset %s", case))
    # Latent GOLD's BIC of a node has the logarithm of the whole sample's size,
    # class_tree() that of the node's own size (the sum of its weights).
    convention <- \(log_likelihood, parameters) -2 * log_likelihood + parameters * log(n)
    expect_reference(stats::setNames(convention(ours$log_likelihood_without, ours$parameters_without), ours$key),
                     stats::setNames(below$bic_without, below$key), reference = latentgold, covers = covers,
                     tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("BIC without the split, with log(n of the sample), dataset %s", case))
    expect_reference(stats::setNames(convention(ours$log_likelihood_with, ours$parameters_with), ours$key),
                     stats::setNames(below$bic_with, below$key), reference = latentgold, covers = covers,
                     tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("BIC with the split, with log(n of the sample), dataset %s", case))
    expect_known_difference(
      stats::setNames(ours$criterion_with, ours$key), stats::setNames(below$bic_with, below$key),
      reference = latentgold, covers = covers, tolerance = 1e-5, measure = "relative",
      quantity = sprintf("BIC with the split as class_tree() reports it, dataset %s", case),
      reason = paste("Below the root Latent GOLD's BIC is -2 log likelihood + parameters * log(n) with n",
                     "the size of the whole sample (its samplesizebic); class_tree() uses the size of",
                     "the node, the sum of its weights, as its help page says."),
      agrees_with = "-2 * log_likelihood_with + parameters_with * log(size of the root)")
    posteriors <- as.data.frame(tree_fits(case), what = "posteriors")
    stored <- latentgold$posteriors[latentgold$posteriors$case == case, ]
    cell <- \(table) sprintf("row %d, leaf %d", table$row, table$leaf)
    posteriors$key <- cell(posteriors)
    stored$key <- cell(stored)
    # 1e-5 absolute on a probability: the two programs' maxima of up to two splits.
    expect_reference(posteriors[posteriors$key %in% stored$key, c("key", "posterior")],
                     stored[c("key", "posterior")], key = "key", reference = latentgold, covers = covers,
                     tolerance = 1e-5, quantity = sprintf("leaf posteriors of the first units, dataset %s", case))
  }))
})

test_that("summary() gives the node table Latent GOLD's latent class tree gives", {
  latentgold <- reference_fixture("fixtures/class-tree-latentgold.json")
  covers <- "summary.latents_class_tree()"
  invisible(lapply(names(tree_cases), \(case) {
    nodes <- summary(tree_fits(case))
    expected <- latentgold$nodes[latentgold$nodes$case == case, ]
    key <- \(table) sprintf("node %d", table$node)
    nodes$key <- key(nodes)
    expected$key <- key(expected)
    nodes$split <- as.numeric(nodes$kept)
    expected$split <- as.numeric(expected$split)
    expect_reference(nodes[c("key", "split")], expected[c("key", "split")], key = "key",
                     reference = latentgold, covers = covers, tolerance = 0,
                     quantity = sprintf("summary(): whether a node is split (1) or a leaf (0), dataset %s", case))
    # The tolerances of the comparison of as.data.frame() above: 1e-5 of the
    # size and of the log likelihood (the two programs' maxima of the splits
    # above a node, and Latent GOLD's four printed decimals).
    expect_reference(nodes[c("key", "size")], expected[c("key", "size")], key = "key",
                     reference = latentgold, covers = covers, tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("summary(): node sizes, dataset %s", case))
    below <- expected[!is.na(expected$log_likelihood_without), ]
    expect_reference(nodes[match(below$key, nodes$key), c("key", "log_likelihood_without")],
                     below[c("key", "log_likelihood_without")], key = "key", reference = latentgold,
                     covers = covers, tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("summary(): one-class log likelihood of the nodes below the root, dataset %s",
                                        case))
    expect_reference(nodes[c("key", "log_likelihood_with")], expected[c("key", "log_likelihood_with")],
                     key = "key", reference = latentgold, covers = covers, tolerance = 1e-5,
                     measure = "relative",
                     quantity = sprintf("summary(): two-class log likelihood of every node, dataset %s", case))
  }))
})

test_that("the continuous splits below the root are mclust's weighted EM maxima", {
  skip_without_reference("mclust")
  covers <- c("class_tree()", "as.data.frame.latents_class_tree()")
  tree <- tree_fits("c")
  y <- as.matrix(tree_data("c"))
  nodes <- as.data.frame(tree)
  parameters <- as.data.frame(tree, what = "parameters")
  weights <- node_weights(tree)
  kept <- nodes$node[nodes$kept & nodes$node > 1L]
  expect_gte(length(kept), 2L)
  invisible(lapply(kept, \(node) {
    weight <- weights[, as.character(node)]
    # me.weighted() runs EM on the weighted likelihood from a start of its
    # own here: k-means of the units that mostly belong to the node.
    inside <- weight > 0.5
    start <- matrix(0.5, nrow(y), 2L)
    start[inside, ] <- mclust::unmap(withr::with_seed(3, stats::kmeans(y[inside, ], 2L, nstart = 5L))$cluster)
    reference <- mclust::me.weighted(y, modelName = "EEI", z = start, weights = weight,
                                     control = mclust::emControl(tol = c(1e-12, 1e-12)))
    # me.weighted() reports sum(w * log f) / mean(w), with the weights as given
    # when none exceeds 1 (a node's weights are posteriors).
    expect_lte(max(weight), 1)
    # Two EM maxima of one weighted likelihood.
    expect_reference(nodes$log_likelihood_with[nodes$node == node], reference$loglik * mean(weight),
                     reference = "mclust", covers = covers, tolerance = 1e-8, measure = "relative",
                     quantity = sprintf("weighted two-profile log likelihood of node %d, dataset c", node))
    children <- c(2L * node, 2L * node + 1L)
    ours <- vapply(children, \(child) {
      rows <- parameters[parameters$node == child, ]
      rows$mean[match(colnames(y), rows$indicator)]
    }, numeric(ncol(y)))
    order <- latents:::.multilpa_match_order(t(ours), t(reference$parameters$mean))
    cells <- sprintf("node %d, %s", rep(children, each = ncol(y)), rep(colnames(y), times = 2L))
    # 1e-5: the means where two EM runs stop (the weighted likelihood is flat
    # to second order there).
    expect_reference(stats::setNames(as.vector(ours), cells),
                     stats::setNames(as.vector(reference$parameters$mean[, order]), cells),
                     reference = "mclust", covers = covers, tolerance = 1e-5, measure = "absolute",
                     quantity = sprintf("means of the two children of node %d, dataset c", node))
    expect_reference(stats::setNames(nodes$size[match(children, nodes$node)], sprintf("node %d", children)),
                     stats::setNames(reference$parameters$pro[order] * sum(weight), sprintf("node %d", children)),
                     reference = "mclust", covers = covers, tolerance = 1e-5, measure = "relative",
                     quantity = sprintf("sizes of the two children of node %d, dataset c", node))
  }))
})

test_that("the root split of each dataset agrees with poLCA", {
  skip_without_reference("poLCA")
  invisible(lapply(names(Filter(\(type) identical(type, "lca"), tree_cases)), \(case) {
    data <- tree_data(case)
    coded <- data - min(data) + 1L
    reference <- withr::with_seed(3, poLCA::poLCA(
      stats::as.formula(sprintf("cbind(%s) ~ 1", paste(names(coded), collapse = ","))), coded,
      nclass = 2, nrep = 5, verbose = FALSE, tol = 1e-12, maxiter = 5000))
    root <- subset(as.data.frame(tree_fits(case)), node == 1)
    # Two programs' EM maxima of the two-class model of the whole sample.
    expect_reference(root$log_likelihood_with, reference$llik, reference = "poLCA",
                     covers = c("class_tree()", "as.data.frame.latents_class_tree()"),
                     tolerance = 1e-8, measure = "relative",
                     quantity = sprintf("two-class log likelihood at the root, dataset %s", case))
    expect_reference(root$criterion_with, reference$bic, reference = "poLCA",
                     covers = c("class_tree()", "as.data.frame.latents_class_tree()"),
                     tolerance = 1e-8, measure = "relative",
                     quantity = sprintf("BIC with the split at the root, dataset %s", case))
  }))
})

test_that("the root split of the continuous dataset agrees with mclust", {
  skip_without_reference("mclust")
  y <- as.matrix(tree_data("c"))
  # EM from a k-means start, by me.weighted() with unit weights (Mclust() and
  # me() need the package attached).
  start <- mclust::unmap(withr::with_seed(3, stats::kmeans(y, 2L, nstart = 5L))$cluster)
  reference <- mclust::me.weighted(y, modelName = "EEI", z = start, weights = rep(1, nrow(y)),
                                   control = mclust::emControl(tol = c(1e-12, 1e-12)))
  root <- subset(as.data.frame(tree_fits("c")), node == 1)
  # Two programs' EM maxima; mclust stops on the relative change of the likelihood.
  expect_reference(root$log_likelihood_with, reference$loglik, reference = "mclust",
                   covers = c("class_tree()", "as.data.frame.latents_class_tree()"),
                   tolerance = 1e-8, measure = "relative",
                   quantity = "two-profile log likelihood at the root, dataset c")
  expect_reference(root$parameters_with, mclust::nMclustParams("EEI", d = ncol(y), G = 2),
                   reference = "mclust",
                   covers = c("class_tree()", "as.data.frame.latents_class_tree()"), tolerance = 0,
                   quantity = "number of parameters of the two-profile model, dataset c")
})

# ---- recovery -----------------------------------------------------------------

# A nested tree of four classes on eleven binary items. Two branches (0.6 and
# 0.4) differ on y1-y5 (0.9 against 0.1). The first branch splits in halves on
# y6-y8 (0.9 against 0.1) and answers y9-y11 with 0.2; the second splits in
# halves on y9-y11 and answers y6-y8 with 0.2.
tree_truth <- rbind(c(rep(0.9, 5), rep(0.9, 3), rep(0.2, 3)), c(rep(0.9, 5), rep(0.1, 3), rep(0.2, 3)),
                    c(rep(0.1, 5), rep(0.2, 3), rep(0.9, 3)), c(rep(0.1, 5), rep(0.2, 3), rep(0.1, 3)))
tree_shares <- c(0.3, 0.3, 0.2, 0.2)
draw_tree <- function(seed, n) {
  set.seed(seed)
  class <- sample.int(4L, n, replace = TRUE, prob = tree_shares)
  items <- (matrix(stats::runif(n * ncol(tree_truth)), n) < tree_truth[class, ]) + 0L
  stats::setNames(as.data.frame(items), sprintf("y%d", seq_len(ncol(items))))
}

test_that("a tree recovers the nested classes that generated the data", {
  n <- 3000L
  items <- sprintf("y%d", seq_len(ncol(tree_truth)))
  invisible(lapply(c(201L, 202L, 203L), \(seed) {
    data <- draw_tree(seed, n)
    set.seed(11)
    tree <- class_tree(data, items, type = "lca", max_depth = 3)
    nodes <- as.data.frame(tree)
    expect_identical(nodes$node[nodes$kept], 1:3)
    expect_identical(nodes$node[nodes$leaf], 4:7)
    parameters <- subset(as.data.frame(tree, what = "parameters"), category == "1" & parent > 1)
    fitted <- vapply(4:7, \(node) {
      rows <- parameters[parameters$node == node, ]
      rows$probability[match(items, rows$indicator)]
    }, numeric(length(items)))
    # Each leaf is the generating class whose probabilities are nearest.
    class_of <- apply(fitted, 2L, \(leaf) which.min(colSums((t(tree_truth) - leaf)^2)))
    expect_false(anyDuplicated(class_of) > 0L)
    reference <- "independent: recovery of a nested latent class tree drawn in base R"
    covers <- c("class_tree()", "as.data.frame.latents_class_tree()")
    invisible(lapply(seq_along(class_of), \(position) {
      truth <- tree_truth[class_of[[position]], ]
      share <- tree_shares[[class_of[[position]]]]
      # A proportion estimated from the n * share units of a leaf.
      expect_reference(stats::setNames(fitted[, position], items), stats::setNames(truth, items),
                       reference = reference, covers = covers,
                       tolerance = 4 * sqrt(0.9 * 0.1 / (n * share)), measure = "absolute",
                       quantity = sprintf("response probabilities of generating class %d, seed %d",
                                          class_of[[position]], seed),
                       note = sprintf(paste("Four standard errors of a proportion of 0.9 or 0.1 in the %d units",
                                            "of the class, sqrt(0.09 / %d) = %.4f each; the proportions of 0.2",
                                            "are held to the same bound."), round(n * share), round(n * share),
                                      sqrt(0.09 / (n * share))))
      expect_reference(nodes$share[nodes$node == (4:7)[[position]]], share, reference = reference,
                       covers = covers, tolerance = 4 * sqrt(share * (1 - share) / n), measure = "absolute",
                       quantity = sprintf("share of generating class %d, seed %d", class_of[[position]], seed),
                       note = sprintf("Four standard errors of a share in n = %d, sqrt(p (1 - p) / n).", n))
    }))
  }))
})
