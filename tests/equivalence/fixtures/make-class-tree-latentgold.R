# Writes fixtures/class-tree-latentgold.json, the Latent GOLD reference of
# test-class-tree.R, and the three datasets it is fitted to
# (tests/equivalence/data/class-tree-{a,b,c}.csv). The data are drawn here in
# base R, the syntax is written and run here (Latent GOLD 6.1 under Wine,
# batch), and the listing and the classification file are read.
#
#   a  800 units, 8 binary items: two classes on y1-y4 (0.9 / 0.1), two
#      subclasses inside each on y5-y8 (0.9 / 0.1); the design of
#      tests/testthat/test-class-tree.R
#   b  1200 units, 9 binary items: two branches (0.6 / 0.4) on y1-y5 (0.85 /
#      0.15); the first splits in halves on y6-y9 (0.9 / 0.1), the second
#      answers y6-y9 with 0.5 and does not split
#   c  600 units, 4 normal indicators with unit variance: two branches on x1
#      and x2 (means -2 / 2), two halves inside each on x3 and x4 (-1.5 / 1.5);
#      fitted with one variance per indicator, equal across the two classes
#      of a split (no `x | Cluster`; model "EEI" of lpa()). With a variance of
#      each class the two-class likelihood of a node is unbounded, and the
#      two programs stop at different degenerate solutions.
#
# Latent GOLD: `tree bic maxlevels=4`, `latent Cluster nominal 2 tree`, Bayes
# constants 0 (maximum likelihood), 50 start sets. The categorical items are
# coded 1 and 2 in the data files.
#
#   nodes       case, node (the root is 1, the children of node k are 2k and
#               2k + 1, the larger first, as class_tree() numbers them),
#               latentgold_node (its label in the Tree Summary; "0" the root),
#               size (the sum of the node's weights in the classification
#               file, full precision), log_likelihood_without,
#               log_likelihood_with, bic_without, bic_with (the Tree Summary's
#               LL(1), LL(2), BIC(1), BIC(2), four decimals; for the root only
#               the two-class values, from the write= file and the listing),
#               split
#   posteriors  case, row, leaf, posterior: the end-node posteriors of the
#               first 20 units
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-class-tree-latentgold.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
wine <- Sys.getenv("WINE", path.expand("~/Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
prefix <- Sys.getenv("WINEPREFIX", path.expand("~/.wine-latentgold"))
stopifnot("Wine is installed" = file.exists(wine), "the Latent GOLD prefix exists" = dir.exists(prefix))
data_dir <- file.path("tests", "equivalence", "data")
# Latent GOLD reads and writes inside the prefix's drive C.
work <- file.path(prefix, "drive_c", "latents-fixtures", "class-tree")
dir.create(work, recursive = TRUE, showWarnings = FALSE)

draw_binary <- function(n, probability) stats::rbinom(n, 1L, probability) + 1L
draw_a <- function() {
  set.seed(20261214)
  n <- 800L
  top <- rep(c(1L, 2L), each = n / 2)
  sub <- rep(c(1L, 2L, 1L, 2L), each = n / 4)
  items <- c(replicate(4, draw_binary(n, ifelse(top == 1L, 0.9, 0.1)), simplify = FALSE),
             replicate(4, draw_binary(n, ifelse(sub == 1L, 0.9, 0.1)), simplify = FALSE))
  stats::setNames(as.data.frame(items), sprintf("y%d", 1:8))
}
draw_b <- function() {
  set.seed(20261220)
  n <- 1200L
  top <- sample(1:2, n, replace = TRUE, prob = c(0.6, 0.4))
  sub <- sample(1:2, n, replace = TRUE)
  lower <- ifelse(top == 2L, 0.5, ifelse(sub == 1L, 0.9, 0.1))
  items <- c(replicate(5, draw_binary(n, ifelse(top == 1L, 0.85, 0.15)), simplify = FALSE),
             replicate(4, draw_binary(n, lower), simplify = FALSE))
  stats::setNames(as.data.frame(items), sprintf("y%d", 1:9))
}
draw_c <- function() {
  set.seed(20261216)
  n <- 600L
  top <- rep(c(-2, 2), each = n / 2)
  sub <- rep(c(-1.5, 1.5, -1.5, 1.5), each = n / 4)
  # x1, x2, x3, x4 in this order of draws.
  round(data.frame(x1 = stats::rnorm(n, top), x2 = stats::rnorm(n, top),
                   x3 = stats::rnorm(n, sub), x4 = stats::rnorm(n, sub)), 6L)
}
datasets <- list(a = draw_a(), b = draw_b(), c = draw_c())
types <- c(a = "nominal", b = "nominal", c = "continuous")

targets <- vapply(names(datasets), \(case) {
  data <- cbind(id = seq_len(nrow(datasets[[case]])), datasets[[case]])
  target <- file.path(data_dir, sprintf("class-tree-%s.csv", case))
  utils::write.csv(data, target, row.names = FALSE)
  utils::write.table(data, file.path(work, sprintf("tree%s.dat", case)), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  target
}, character(1))

syntax <- function(case) {
  vars <- names(datasets[[case]])
  c("//LG6.1//", "version = 6.1", sprintf("infile 'tree%s.dat'", case), "", "model",
    sprintf("title 'tree%s';", case), "options", "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-012 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues", "      seed=1 sets=50 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing excludeall;", "   tree", "      bic maxlevels=4;",
    "   output", sprintf("      parameters=first profile write='tree%s_write.txt';", case),
    sprintf("   outfile 'tree%s_class.txt' classification keep id;", case),
    "variables", "   caseid id;",
    sprintf("   dependent %s;", paste(sprintf("%s %s", vars, types[[case]]), collapse = ", ")),
    "   latent Cluster nominal 2 tree;", "equations", "   Cluster <- 1;",
    sprintf("   %s <- 1 + Cluster;", vars), "end model")
}
inputs <- lapply(stats::setNames(nm = names(datasets)), syntax)

run <- function(case) {
  name <- sprintf("tree%s", case)
  writeLines(inputs[[case]], file.path(work, paste0(name, ".lgs")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(name, c(".lst", "_write.txt", "_class.txt")))
  system2(wine, c(shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), paste0(name, ".lgs"), "/b",
                  "/o", paste0(name, ".lst")),
          stdout = FALSE, stderr = FALSE, env = sprintf("WINEPREFIX=%s", shQuote(prefix)))
  stopifnot("Latent GOLD wrote its listing" = file.exists(paste0(name, ".lst")),
            "Latent GOLD wrote the classification file" = file.exists(paste0(name, "_class.txt")))
  list(listing = readLines(paste0(name, ".lst"), warn = FALSE, encoding = "latin1"),
       write = readLines(paste0(name, "_write.txt"), warn = FALSE),
       classification = utils::read.delim(paste0(name, "_class.txt"), check.names = FALSE))
}
outputs <- lapply(stats::setNames(nm = names(datasets)), run)

# The Tree Summary: one tab-separated row per node below the root.
read_summary <- function(listing) {
  listing <- iconv(listing, "latin1", "UTF-8", sub = "")
  from <- grep("^Tree Summary", listing)[[1L]]
  rows <- listing[seq(from + 2L, length(listing))]
  rows <- rows[cumsum(!grepl("^[0-9]+\t", rows)) == 0L]
  fields <- strsplit(rows, "\t")
  number <- \(position) as.numeric(vapply(fields, `[[`, character(1), position))
  data.frame(latentgold_node = vapply(fields, `[[`, character(1), 1L), size_printed = number(2L),
             split = vapply(fields, `[[`, character(1), 3L) == "Node is split",
             log_likelihood_without = number(4L), log_likelihood_with = number(5L),
             bic_without = number(7L), bic_with = number(8L))
}
# Latent GOLD labels a node by the path of class numbers from the root ("21":
# class 2 of the root, then class 1 of that node). class_tree() numbers the
# larger child of node k as 2k and the other as 2k + 1.
renumber <- function(summary, sizes) {
  labels <- summary$latentgold_node[order(nchar(summary$latentgold_node), summary$latentgold_node)]
  Reduce(\(number_of, label) {
    parent <- substr(label, 1L, nchar(label) - 1L)
    sibling <- paste0(parent, setdiff(c("1", "2"), substr(label, nchar(label), nchar(label))))
    larger <- sizes[[label]] > sizes[[sibling]] ||
      (isTRUE(all.equal(sizes[[label]], sizes[[sibling]])) && label < sibling)
    parent_number <- number_of[[if (nzchar(parent)) parent else "0"]]
    c(number_of, stats::setNames(2L * parent_number + if (larger) 0L else 1L, label))
  }, labels, c("0" = 1L))
}
read_case <- function(case) {
  output <- outputs[[case]]
  classification <- output$classification
  summary <- read_summary(output$listing)
  weight_columns <- sprintf("NodeWeight_%s", summary$latentgold_node)
  stopifnot("every node of the summary has its weights" = all(weight_columns %in% names(classification)))
  sizes <- stats::setNames(colSums(classification[weight_columns]), summary$latentgold_node)
  stopifnot("the summed weights are the printed sizes" = all(abs(sizes - summary$size_printed) < 1e-3))
  number_of <- renumber(summary, sizes)
  statistics <- as.numeric(strsplit(grep(",Statistics,", output$write, value = TRUE)[[1L]], ",")[[1L]][-(1:5)])
  value <- function(pattern) {
    line <- grep(pattern, iconv(output$listing, "latin1", "UTF-8", sub = ""), value = TRUE)[[1L]]
    as.numeric(strsplit(line, "\t")[[1L]][[2L]])
  }
  root <- data.frame(case = case, node = 1L, latentgold_node = "0", size = nrow(classification),
                     log_likelihood_without = NA_real_, log_likelihood_with = statistics[[1L]],
                     bic_without = NA_real_, bic_with = value("^BIC \\(based on LL\\)"),
                     split = TRUE)
  below <- data.frame(case = case, node = unname(number_of[summary$latentgold_node]),
                      latentgold_node = summary$latentgold_node, size = unname(sizes),
                      summary[c("log_likelihood_without", "log_likelihood_with", "bic_without",
                                "bic_with", "split")])
  nodes <- rbind(root, below)
  nodes <- nodes[order(nodes$node), ]
  # End nodes: the nodes of the summary that are not split.
  leaves <- summary$latentgold_node[!summary$split]
  leaf_columns <- sprintf("EndNodePost_%s", leaves)
  stopifnot("every leaf has its posterior column" = all(leaf_columns %in% names(classification)))
  first <- seq_len(20L)
  posteriors <- do.call(rbind, lapply(seq_along(leaves), \(position) {
    data.frame(case = case, row = first, leaf = unname(number_of[[leaves[[position]]]]),
               posterior = classification[[leaf_columns[[position]]]][first])
  }))
  list(nodes = nodes, posteriors = posteriors)
}
read <- lapply(stats::setNames(nm = names(datasets)), read_case)
nodes <- do.call(rbind, lapply(read, `[[`, "nodes"))
posteriors <- do.call(rbind, lapply(read, `[[`, "posteriors"))
rownames(nodes) <- rownames(posteriors) <- NULL

content <- list(
  nodes = nodes, posteriors = posteriors,
  cases = data.frame(case = names(datasets), data = basename(targets),
                     type = ifelse(types == "nominal", "lca", "lpa"),
                     n = vapply(datasets, nrow, integer(1))),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-class-tree-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Latent GOLD 6.1 under Wine, batch (lg61.exe <case>.lgs /b), latent class tree",
                   "(tree bic maxlevels=4; latent Cluster nominal 2 tree), Bayes constants 0, 50",
                   "start sets; node log likelihoods and BIC from the Tree Summary of the listing",
                   "(four decimals), node sizes and end-node posteriors from the classification",
                   "file; inputs in `inputs`, written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "class-tree-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
