#' Fit a latent class tree that splits the sample into two classes, and each class again, for as long as a split improves the fit
#'
#' @description
#' `class_tree()` fits a latent class tree model (van den Bergh, Schmittmann
#' and Vermunt 2017) that splits a sample into two classes and repeats the
#' split on each resulting class while fit improves.
#'
#' The algorithm starts with the full sample as one root class. At each node,
#' it compares a one-class fit against a two-class fit, both weighted by each
#' unit's posterior probability of belonging to that node. If the two-class
#' model has a lower information criterion, the split stays and both child
#' classes become new nodes, up to `max_depth`. Otherwise the node becomes a
#' leaf.
#'
#' Because each class at one depth is the union of its two children, the
#' resulting classes are nested. An ordinary model with the same number of
#' classes from [lca()] or [lpa()] does not enforce that hierarchy and usually
#' achieves a higher log likelihood.
#'
#' @details
#' ## Node weights and split criteria
#'
#' A unit's weight in a node equals its weight in the parent node multiplied by
#' its posterior probability of the class that formed that node. At the root,
#' the weight is `1` when `weights` is `NULL`, or the unit's sampling weight
#' otherwise. A unit with zero weight in a node does not enter that node's
#' fits. Node size is the sum of its weights.
#'
#' Each split compares `-2 * log likelihood + penalty * parameters` using the
#' weighted log likelihood. The penalty is `log(size)` for `"bic"`, `2` for
#' `"aic"`, and `3` for `"aic3"`.
#'
#' ## Leaf posteriors and starting values
#'
#' A unit's posterior probability for a leaf is the product of the posterior
#' probabilities along the path from the root to that leaf. Across all leaves,
#' a unit's posteriors sum to `1`. A unit with a sampling weight of zero has
#' `NA` posteriors.
#'
#' Node fits rely on random starting values, so call `set.seed()` beforehand to
#' reproduce a tree.
#'
#' @param data A data frame containing one row per unit. The function reads
#'   indicator and optional weight columns from this object. Changing it changes
#'   the sample and variables analysed.
#' @param vars A character vector naming the indicator columns in `data`. It
#'   has no default and must identify the observed variables used to form the
#'   classes. Changing it changes which indicators define each split.
#' @param type The measurement model used at every split, with `"lca"` as the
#'   default for categorical indicators and `"lpa"` for continuous indicators.
#'   Switching between them routes node fits to [lca()] or [lpa()].
#' @param criterion The information criterion that decides whether a split is
#'   kept, defaulting to `"bic"`. Accepted values are `"bic"`, `"aic"`, and
#'   `"aic3"`. Choosing a stricter penalty can leave fewer splits in the tree.
#' @param max_depth The maximum depth of any node in the tree, defaulting to
#'   `3L`. It must be a single positive whole number, with the root at depth `0`,
#'   so a tree has at most `2^max_depth` leaves. Raising it allows deeper
#'   branches and more splits.
#' @param weights Either `NULL` (the default) or the name of a numeric column
#'   in `data` holding sampling weights per unit. When supplied, weights are
#'   scaled to sum to the number of units with positive weight, as in [lca()] and
#'   [lpa()]. Changing it alters how units contribute to node sizes and fits.
#' @param ... Additional arguments forwarded to [lca()] or [lpa()] for every
#'   fit in the tree. There is no fixed default because arguments are optional.
#'   Passing options such as `n_starts` or, for `"lpa"`, `model` changes the
#'   estimation settings of each node fit. Arguments that set the numbers of
#'   classes or group classes, `id`, `known_class`, `invariance`, and
#'   `constraints` are not accepted.
#' @return
#' The function returns a class tree object. Printing it displays the tree
#' structure.
#'
#' Calling `as.data.frame(x)` returns one row per node with these columns:
#'
#' * `node`: Node number, where `1` is the root and children of `k` are `2k`
#'   and `2k + 1` with the larger child first.
#' * `parent`: Parent node number, or `NA` for the root.
#' * `depth`: Depth of the node, starting at `0` for the root.
#' * `size`: Sum of node weights.
#' * `share`: Node `size` divided by the root size.
#' * `log_likelihood_without`: Weighted log likelihood of the one-class model
#'   at the node.
#' * `log_likelihood_with`: Weighted log likelihood of the two-class model at
#'   the node.
#' * `parameters_without`: Number of free parameters in the one-class model.
#' * `parameters_with`: Number of free parameters in the two-class model.
#' * `criterion_without`: Criterion value without the split.
#' * `criterion_with`: Criterion value with the split.
#' * `converged`: Whether both models at the node converged.
#' * `kept`: Whether the split was kept.
#' * `leaf`: Whether the node is a leaf.
#'
#' Nodes at `max_depth` are not split further, so their model columns are `NA`.
#' When the models of a node below the root cannot be fitted, that node becomes
#' a leaf with a warning, and its model columns are `NA` too.
#'
#' Calling `as.data.frame(x, what = "posteriors")` returns one row per unit and
#' leaf with columns `row` (the row of `data`), `leaf` (the node number),
#' `posterior`, and `modal` (whether the leaf is most probable for that unit).
#' Calling `as.data.frame(x, what = "parameters")` returns class-specific
#' parameters for every kept split, with one row per child node and indicator,
#' and per category for `"lca"`: `parent` (the node that was split), `node`
#' (the child), `indicator`, and either `category`, `probability`, and
#' `threshold` (for `"lca"`) or `mean`, `variance`, and `standard_deviation`
#' (for `"lpa"`).
#' @references
#' van den Bergh, M., Schmittmann, V. D., & Vermunt, J. K. (2017). Building
#' latent class trees, with an application to a study of social capital.
#' _Methodology_, 13, 13-22. \doi{10.1027/1614-2241/a000128}
#'
#' van den Bergh, M., & Vermunt, J. K. (2018). Building latent class growth
#' trees. _Structural Equation Modeling_, 25(3), 331-342.
#' \doi{10.1080/10705511.2017.1389610}
#' @seealso
#' [lca()] and [lpa()] fit flat latent class and latent profile models.
#' [get_tree()] shows how classes from ordinary models with different class
#' counts relate to one another.
#' @examples
#' \donttest{
#' set.seed(1)
#' upper <- rep(c(0.9, 0.1), each = 200)
#' lower <- rep(c(0.9, 0.1, 0.9, 0.1), each = 100)
#' items <- data.frame(
#'   a = rbinom(400, 1, upper), b = rbinom(400, 1, upper),
#'   c = rbinom(400, 1, upper), d = rbinom(400, 1, upper),
#'   e = rbinom(400, 1, lower), f = rbinom(400, 1, lower),
#'   g = rbinom(400, 1, lower), h = rbinom(400, 1, lower)
#' )
#' tree <- class_tree(items, vars = names(items), type = "lca", max_depth = 2)
#' tree
#' as.data.frame(tree)
#' head(as.data.frame(tree, what = "posteriors"))
#' }
#' @export
class_tree <- function(data, vars, type = c("lca", "lpa"),
                       criterion = c("bic", "aic", "aic3"), max_depth = 3L,
                       weights = NULL, ...) {
  .latents_check_data_frame(data, substitute(data))
  type <- .latents_match_arg(type, c("lca", "lpa"), "type")
  criterion <- .latents_match_arg(criterion, c("bic", "aic", "aic3"), "criterion")
  .class_tree_check(data, vars, max_depth, ...names())
  n_units <- nrow(data)
  root_weights <- if (is.null(weights)) rep(1, n_units) else
    .latents_sampling_weights(data, weights, seq_len(n_units), n_units)
  setup <- list(data = data, vars = vars, type = type, criterion = criterion,
                max_depth = as.integer(max_depth), extra = list(...),
                # A root without sampling weights is fitted without weights, so
                # its two-class model is the ordinary lca() or lpa() fit.
                weighted_root = !is.null(weights))
  nodes <- .class_tree_grow(setup, node = 1L, parent = NA_integer_, depth = 0L,
                            node_weights = root_weights)
  result <- list(nodes = nodes, type = type, criterion = criterion,
                 max_depth = setup$max_depth, vars = vars, weights = weights,
                 n_units = n_units, call = match.call())
  class(result) <- "latents_class_tree"
  result
}

#' Validate the arguments of class_tree()
#' @param data,vars,max_depth As in [class_tree()].
#' @param extra_names Names of the arguments passed through `...`.
#' @return `NULL`, invisibly; raises `latents_bad_argument` otherwise.
#' @noRd
.class_tree_check <- function(data, vars, max_depth, extra_names) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!is.character(vars) || length(vars) < 1L || anyNA(vars) ||
      anyDuplicated(vars) > 0L || !all(vars %in% names(data))) {
    refuse("`vars` must name distinct indicator columns of `data`.")
  }
  if (!is.numeric(max_depth) || length(max_depth) != 1L || !is.finite(max_depth) ||
      max_depth < 1 || abs(max_depth - round(max_depth)) > 0) {
    refuse("`max_depth` must be a single positive whole number.")
  }
  owned <- intersect(c("n_classes", "n_profiles", "known_class", "invariance",
                       "constraints", "id", "n_group_classes"), extra_names)
  if (length(owned) > 0L) {
    refuse(sprintf(paste(
      "`class_tree()` fits one and two classes in every node and does not",
      "take %s."), paste(sprintf("`%s`", owned), collapse = ", ")))
  }
  invisible(NULL)
}

#' The penalty per parameter of an information criterion
#' @param criterion `"bic"`, `"aic"` or `"aic3"`.
#' @param size The effective sample size of the node.
#' @return A single number.
#' @noRd
.class_tree_penalty <- function(criterion, size) {
  switch(criterion, bic = log(size), aic = 2, aic3 = 3)
}

#' Fit one model of a node on the node weights
#'
#' The fitting verbs scale sampling weights to sum to the number of units of
#' positive weight. The node's log likelihood is on the scale of the node
#' weights themselves, so the fitted value is scaled back by the ratio of the
#' two totals.
#'
#' @param setup The tree's settings.
#' @param n_classes 1 or 2.
#' @param node_weights One non-negative weight per unit.
#' @param weighted Whether to pass the weights to the fit.
#' @return A list with `fit`, `log_likelihood` (on the node-weight scale),
#'   `n_parameters` and `converged`.
#' @noRd
.class_tree_fit <- function(setup, n_classes, node_weights, weighted) {
  data <- setup$data
  arguments <- c(list(vars = setup$vars), setup$extra)
  if (weighted) {
    # A column name that cannot collide with a column of the data.
    column <- utils::tail(make.unique(c(names(data), ".node_weight")), 1L)
    data[[column]] <- node_weights
    arguments$weights <- column
  }
  # By name, so the fit's stored call does not carry a copy of the data.
  arguments$data <- quote(data)
  fit <- if (identical(setup$type, "lca")) {
    do.call(lca, c(arguments, list(n_classes = n_classes)))
  } else {
    do.call(lpa, c(arguments, list(n_profiles = n_classes)))
  }
  scale <- if (weighted) sum(node_weights) / sum(fit$sampling_weights) else 1
  list(fit = fit, log_likelihood = as.numeric(fit$log_likelihood) * scale,
       n_parameters = as.integer(fit$n_parameters),
       converged = isTRUE(fit$converged))
}

#' One row of the node table
#' @param node,parent,depth,size Scalars describing the node.
#' @param without,with The one-class and two-class results of
#'   `.class_tree_fit()`, or `NULL` when the node was not fitted.
#' @param criterion The criterion's name.
#' @return A one-row data frame.
#' @noRd
.class_tree_row <- function(node, parent, depth, size, without = NULL,
                            with = NULL, criterion = "bic") {
  fitted <- !is.null(without) && !is.null(with)
  value <- function(result) {
    -2 * result$log_likelihood +
      .class_tree_penalty(criterion, size) * result$n_parameters
  }
  row <- data.frame(
    node = node, parent = parent, depth = depth, size = size,
    log_likelihood_without = if (fitted) without$log_likelihood else NA_real_,
    log_likelihood_with = if (fitted) with$log_likelihood else NA_real_,
    parameters_without = if (fitted) without$n_parameters else NA_integer_,
    parameters_with = if (fitted) with$n_parameters else NA_integer_,
    criterion_without = if (fitted) value(without) else NA_real_,
    criterion_with = if (fitted) value(with) else NA_real_,
    converged = if (fitted) without$converged && with$converged else NA,
    kept = FALSE, leaf = TRUE)
  row$kept <- fitted && is.finite(row$criterion_with) &&
    is.finite(row$criterion_without) && row$criterion_with < row$criterion_without
  row$leaf <- !row$kept
  row
}

#' Grow the tree below one node
#'
#' @param setup The tree's settings.
#' @param node,parent,depth The node's number, its parent's and its depth.
#' @param node_weights One non-negative weight per unit: the unit's weight in
#'   this node.
#' @return A list of node records, this node first. Each record holds `row`
#'   (one row of the node table), `weights` (the node weights) and, for a kept
#'   split, `fit` (the two-class fit) and `children` (the class of the fit
#'   that became each child, larger first).
#' @noRd
.class_tree_grow <- function(setup, node, parent, depth, node_weights) {
  size <- sum(node_weights)
  leaf <- function(row) list(list(row = row, weights = node_weights))
  if (depth >= setup$max_depth) {
    return(leaf(.class_tree_row(node, parent, depth, size,
                                criterion = setup$criterion)))
  }
  weighted <- node > 1L || setup$weighted_root
  fit_both <- function() {
    list(without = .class_tree_fit(setup, 1L, node_weights, weighted),
         with = .class_tree_fit(setup, 2L, node_weights, weighted))
  }
  # The root's errors are the caller's (bad data, bad arguments). Below the
  # root a node can be too small or too sparse to fit; it becomes a leaf and
  # the reason is reported, not hidden.
  fits <- if (node == 1L) fit_both() else tryCatch(fit_both(), error = function(e) {
    warning(warningCondition(sprintf(
      "Node %d (size %.1f) could not be split and is a leaf: %s", node, size,
      conditionMessage(e)), class = "latents_class_tree_node", call = NULL))
    NULL
  })
  if (is.null(fits)) {
    return(leaf(.class_tree_row(node, parent, depth, size,
                                criterion = setup$criterion)))
  }
  row <- .class_tree_row(node, parent, depth, size, fits$without, fits$with,
                         setup$criterion)
  if (!row$kept) return(leaf(row))
  posteriors <- .multilpa_class_posteriors(fits$with$fit)
  # A unit absent from the node (weight zero) is absent from its children,
  # whatever posterior the fit carries for its row.
  child_weights <- node_weights * posteriors
  child_weights[node_weights <= 0, ] <- 0
  # Larger child first, so node numbers do not depend on the label order of
  # the fit; ties go to the fit's first class.
  classes <- order(-colSums(child_weights), seq_len(ncol(child_weights)))
  grown <- lapply(seq_along(classes), function(position) {
    .class_tree_grow(setup, node = 2L * node + position - 1L, parent = node,
                     depth = depth + 1L,
                     node_weights = child_weights[, classes[[position]]])
  })
  c(list(list(row = row, weights = node_weights, fit = fits$with$fit,
              children = classes)),
    unlist(grown, recursive = FALSE))
}

#' The node table of a tree
#' @param x A `latents_class_tree`.
#' @return One row per node, ordered by node number.
#' @noRd
.class_tree_nodes <- function(x) {
  table <- do.call(rbind, lapply(x$nodes, function(record) record$row))
  table <- table[order(table$node), , drop = FALSE]
  root_size <- table$size[table$node == 1L]
  table$share <- table$size / root_size
  columns <- c("node", "parent", "depth", "size", "share",
               setdiff(names(table), c("node", "parent", "depth", "size", "share")))
  table <- table[, columns, drop = FALSE]
  rownames(table) <- NULL
  table
}

#' Unit by leaf posteriors of a tree
#'
#' A unit's weight in a leaf is its root weight times the product of the
#' posteriors along the path, so dividing by the root weight gives the leaf
#' posterior. A unit of root weight zero is in no node and has `NA`.
#'
#' @param x A `latents_class_tree`.
#' @return One row per unit and leaf.
#' @noRd
.class_tree_posteriors <- function(x) {
  numbers <- vapply(x$nodes, function(record) record$row$node, integer(1L))
  leaves <- vapply(x$nodes, function(record) record$row$leaf, logical(1L))
  root_weights <- x$nodes[[which(numbers == 1L)]]$weights
  leaf_order <- order(numbers[leaves])
  leaf_numbers <- numbers[leaves][leaf_order]
  posteriors <- vapply(x$nodes[leaves][leaf_order], function(record) {
    ifelse(root_weights > 0, record$weights / root_weights, NA_real_)
  }, numeric(x$n_units))
  posteriors <- matrix(posteriors, nrow = x$n_units)
  modal <- rep(NA_integer_, x$n_units)
  present <- root_weights > 0
  modal[present] <- leaf_numbers[max.col(posteriors[present, , drop = FALSE],
                                         ties.method = "first")]
  leaf <- rep(leaf_numbers, each = x$n_units)
  data.frame(row = rep(seq_len(x$n_units), times = length(leaf_numbers)),
             leaf = leaf, posterior = as.vector(posteriors),
             modal = leaf == rep(modal, times = length(leaf_numbers)))
}

#' Class-specific parameters of every kept split
#'
#' The measurement table of each two-class fit: response probabilities for
#' `"lca"`, means and variances for `"lpa"`. Estimates only: a node's standard
#' errors would ignore that its weights are themselves estimated.
#'
#' @param x A `latents_class_tree`.
#' @return One row per kept split, class and indicator (and category), with
#'   the node that was split and the child each class became.
#' @noRd
.class_tree_parameters <- function(x) {
  kept <- Filter(function(record) isTRUE(record$row$kept), x$nodes)
  tables <- lapply(kept, function(record) {
    table <- if (identical(x$type, "lca")) {
      .multilpa_response_frame(record$fit, standard_errors = FALSE)
    } else {
      .multilpa_profile_frame(record$fit, standard_errors = FALSE)
    }
    parent <- record$row$node
    # `children` lists the fit's classes in child order.
    child <- 2L * parent + match(table$profile, record$children) - 1L
    cbind(data.frame(parent = rep(parent, nrow(table)), node = child),
          table[setdiff(names(table), "profile")])
  })
  # A tree without a kept split has no class parameters: the same columns,
  # no rows.
  if (length(tables) == 0L) {
    measures <- if (identical(x$type, "lca")) {
      data.frame(indicator = character(), category = character(),
                 probability = numeric(), threshold = numeric())
    } else {
      data.frame(indicator = character(), mean = numeric(), variance = numeric(),
                 standard_deviation = numeric())
    }
    return(cbind(data.frame(parent = integer(), node = integer()), measures))
  }
  result <- do.call(rbind, tables)
  result <- result[order(result$node), , drop = FALSE]
  rownames(result) <- NULL
  result
}

#' @noRd
#' @export
as.data.frame.latents_class_tree <- function(x, row.names = NULL, optional = FALSE,
                                             what = c("nodes", "posteriors",
                                                      "parameters"), ...) {
  what <- .latents_match_arg(what, c("nodes", "posteriors", "parameters"), "what")
  switch(what,
         nodes = .class_tree_nodes(x),
         posteriors = .class_tree_posteriors(x),
         parameters = .class_tree_parameters(x))
}

#' @noRd
#' @export
print.latents_class_tree <- function(x, ...) {
  nodes <- .class_tree_nodes(x)
  cat(sprintf(paste0("Latent class tree (%s, criterion %s, maximum depth %d): ",
                     "%d leaves from %d nodes\n"),
              x$type, toupper(x$criterion), x$max_depth, sum(nodes$leaf),
              nrow(nodes)))
  if (!is.null(x$weights)) cat(sprintf("Sampling weights `%s`\n", x$weights))
  describe <- function(position) {
    row <- nodes[position, , drop = FALSE]
    status <- if (row$kept) {
      sprintf("split (%s %.2f without, %.2f with)", toupper(x$criterion),
              row$criterion_without, row$criterion_with)
    } else if (is.na(row$criterion_with)) {
      "leaf (not split further)"
    } else {
      sprintf("leaf (%s %.2f without, %.2f with)", toupper(x$criterion),
              row$criterion_without, row$criterion_with)
    }
    sprintf("%snode %d: size %.1f (%.1f%%), %s%s", strrep("  ", row$depth),
            row$node, row$size, 100 * row$share, status,
            if (isFALSE(row$converged)) " [not converged]" else "")
  }
  # Depth-first, the larger child first: a node number read in binary is the
  # path from the root, so sorting those paths as text gives that order.
  path <- vapply(nodes$node, function(number) {
    paste(rev(as.integer(intToBits(number))[seq_len(floor(log2(number)) + 1L)]),
          collapse = "")
  }, character(1L))
  cat(vapply(order(path), describe, character(1L)), sep = "\n")
  cat("Node table: as.data.frame(x); leaf posteriors: ",
      "as.data.frame(x, what = \"posteriors\").\n", sep = "")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_class_tree <- function(object, ...) {
  .class_tree_nodes(object)
}
