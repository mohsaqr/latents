# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Comparisons of tests/testthat/test-class-tree.R's models with other R packages. They are
# here because those packages are not in Suggests.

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

test_that("the root split agrees with poLCA", {
  skip_without_reference("poLCA")
  design <- nested_items()
  set.seed(11)
  tree <- class_tree(design$data, names(design$data), type = "lca", max_depth = 1)
  coded <- design$data + 1L
  set.seed(3)
  reference <- poLCA::poLCA(
    as.formula(sprintf("cbind(%s) ~ 1", paste(names(coded), collapse = ","))),
    coded, nclass = 2, nrep = 5, verbose = FALSE, tol = 1e-12, maxiter = 5000)
  # 1e-4: two programs' EM maxima of the two-class model at the root.
  expect_reference(subset(as.data.frame(tree), node == 1)$log_likelihood_with, reference$llik,
                   reference = "poLCA", covers = c("class_tree()", "as.data.frame.latents_class_tree()"),
                   quantity = "log likelihood of the two-class split at the root", tolerance = 1e-4,
                   measure = "absolute")
})
