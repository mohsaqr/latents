# Writes fixtures/bayes-gibbs-mplus.json, the Mplus reference of
# test-bayes-gibbs.R, and the three datasets it is fitted to
# (tests/equivalence/data/bayes-gibbs-{lca-a,lca-b,lpa}.csv). The data are
# drawn here in base R, the Mplus inputs are written and run here (TYPE =
# MIXTURE, ESTIMATOR = BAYES, two chains of 20000 iterations, the second
# half of each kept), and the draws of SAVEDATA BPARAMETERS are summarised.
#
#   lca-a  300 units, 5 binary items, classes of 0.6 and 0.4
#   lca-b  500 units, 6 binary items, classes of 0.7 and 0.3
#   lpa    400 units, 3 normal indicators, classes of 0.55 and 0.45 with their
#          own variances
#
# The priors are those of lca(estimator = "bayes") and lpa(estimator =
# "bayes"), stated in Mplus's terms:
#   class sizes       D(1, 1): a Dirichlet with concentration 1
#   response          Mplus's Bayes estimator has a probit link, so a N(0, 1)
#   probabilities     prior on a threshold is a uniform prior on the
#                     probability: Dirichlet(1, 1), `item_prior = 1`
#   means, variances  N(0, 100) and IG(1, 1): `mean_prior = c(0, 100)`,
#                     `variance_prior = c(1, 1)`
#
#   posterior  case, parameter (class_size, response_probability, mean,
#              variance), class (Mplus's), indicator, category (the data
#              value), mean, sd, mcse. `mcse` is the Monte Carlo standard
#              error of the mean by batch means: the standard deviation of
#              the means of 40 batches of 500 successive draws (20 from each
#              chain), over sqrt(40).
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-bayes-gibbs-mplus.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
stopifnot("Mplus is installed" = file.exists(mplus))
data_dir <- file.path("tests", "equivalence", "data")
work <- file.path(tempdir(), "bayes-gibbs-mplus")
dir.create(work, showWarnings = FALSE)
n_iterations <- 20000L

draw_binary <- function(seed, n, shares, probabilities) {
  set.seed(seed)
  class <- sample(1:2, n, replace = TRUE, prob = shares)
  items <- (matrix(stats::runif(n * ncol(probabilities)), n) < probabilities[class, ]) + 0L
  stats::setNames(as.data.frame(items), sprintf("u%d", seq_len(ncol(items))))
}
draw_normal <- function() {
  set.seed(4202)
  n <- 400L
  class <- sample(1:2, n, replace = TRUE, prob = c(0.55, 0.45))
  round(data.frame(y1 = stats::rnorm(n, c(0, 3)[class], c(1, 1.5)[class]),
                   y2 = stats::rnorm(n, c(1, -2)[class], c(0.8, 1)[class]),
                   y3 = stats::rnorm(n, c(0, 2.5)[class], 1)), 6L)
}
datasets <- list(
  "lca-a" = draw_binary(4201, 300L, c(0.6, 0.4), rbind(c(0.9, 0.85, 0.9, 0.8, 0.9),
                                                       c(0.1, 0.15, 0.2, 0.1, 0.15))),
  "lca-b" = draw_binary(4203, 500L, c(0.7, 0.3), rbind(c(0.8, 0.75, 0.85, 0.7, 0.8, 0.9),
                                                       c(0.2, 0.3, 0.15, 0.25, 0.1, 0.3))),
  "lpa" = draw_normal())
targets <- vapply(names(datasets), \(case) {
  target <- file.path(data_dir, sprintf("bayes-gibbs-%s.csv", case))
  utils::write.csv(datasets[[case]], target, row.names = FALSE)
  utils::write.table(datasets[[case]], file.path(work, sprintf("%s.dat", case)), row.names = FALSE,
                     col.names = FALSE)
  target
}, character(1))

analysis <- c("ANALYSIS: TYPE = MIXTURE;", "  ESTIMATOR = BAYES;", "  PROCESSORS = 1;", "  CHAINS = 2;",
              "  BSEED = 4201;", sprintf("  FBITERATIONS = %d;", n_iterations), "  POINT = MEAN;")
# The start values keep the classes apart, so the two chains label them alike.
binary_input <- function(case) {
  items <- names(datasets[[case]])
  last <- length(items)
  c(sprintf("TITLE: Bayes latent class model %s, uniform priors;", case),
    sprintf("DATA: FILE = %s.dat;", case), sprintf("VARIABLE: NAMES = u1-u%d;", last),
    sprintf("  CATEGORICAL = u1-u%d;", last), "  CLASSES = c (2);", analysis, "MODEL:",
    "  %OVERALL%", "  [c#1] (d1);", "  %c#1%", sprintf("  [%s$1*-1] (a%d);", items, seq_along(items)),
    "  %c#2%", sprintf("  [%s$1*1] (b%d);", items, seq_along(items)), "MODEL PRIORS:",
    "  d1 ~ D(1,1);", sprintf("  a1-a%d ~ N(0,1);", last), sprintf("  b1-b%d ~ N(0,1);", last),
    "OUTPUT: TECH1 TECH8;", sprintf("SAVEDATA: BPARAMETERS = %s-draws.dat;", case))
}
inputs <- list(
  "lca-a" = binary_input("lca-a"), "lca-b" = binary_input("lca-b"),
  "lpa" = c("TITLE: Bayes latent profile model, stated priors;", "DATA: FILE = lpa.dat;",
            "VARIABLE: NAMES = y1-y3;", "  CLASSES = c (2);", analysis, "MODEL:", "  %OVERALL%",
            "  [c#1] (d1);", "  %c#1%", "  [y1*0 y2*1 y3*0] (m1-m3);", "  y1-y3 (v1-v3);", "  %c#2%",
            "  [y1*3 y2*-2 y3*2.5] (m4-m6);", "  y1-y3 (v4-v6);", "MODEL PRIORS:", "  d1 ~ D(1,1);",
            "  m1-m6 ~ N(0,100);", "  v1-v6 ~ IG(1,1);", "OUTPUT: TECH1 TECH8;",
            "SAVEDATA: BPARAMETERS = lpa-draws.dat;"))

run <- function(case) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[case]]) < 90L))
  writeLines(inputs[[case]], file.path(work, paste0(case, ".inp")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(case, c(".out", "-draws.dat")))
  status <- system2(mplus, paste0(case, ".inp"), stdout = FALSE)
  stopifnot("Mplus ran" = status == 0L)
  lines <- readLines(paste0(case, ".out"))
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  list(lines = lines, draws = as.matrix(utils::read.table(paste0(case, "-draws.dat"))))
}
# The printed posterior means, in order: MODEL RESULTS and, for categorical
# items, RESULTS IN PROBABILITY SCALE.
read_printed <- function(lines) {
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^TECHNICAL 1 OUTPUT", lines)[[1L]]
  pattern <- "^\\s+\\S+( [0-9]+)?\\s+(-?[0-9]+\\.[0-9]+)\\s+[0-9]+\\.[0-9]+\\s+[0-9]+\\.[0-9]+\\s+-?[0-9].*$"
  rows <- grep(pattern, lines[seq(from, to)], value = TRUE)
  as.numeric(sub(pattern, "\\2", rows))
}
# The columns of BPARAMETERS after the chain and the iteration, in the order
# of the printed results.
layout <- function(case) {
  items <- names(datasets[[case]])
  row <- \(parameter, class, indicator, category) data.frame(
    parameter = parameter, class = class, indicator = indicator, category = category)
  sizes <- row("class_size", 1:2, NA_character_, NA_character_)
  logit <- row("logit", NA_integer_, NA_character_, NA_character_)
  if (identical(case, "lpa")) {
    per_class <- \(class) rbind(row("mean", class, items, NA_character_),
                                row("variance", class, items, NA_character_))
    return(rbind(per_class(1L), per_class(2L), logit, sizes))
  }
  thresholds <- \(class) row("threshold", class, items, NA_character_)
  # Mplus's first category is the data value 0.
  probabilities <- \(class) row("response_probability", class, rep(items, each = 2L),
                                rep(c("0", "1"), times = length(items)))
  rbind(thresholds(1L), thresholds(2L), logit, sizes, probabilities(1L), probabilities(2L))
}
read_case <- function(case) {
  output <- run(case)
  columns <- layout(case)
  draws <- output$draws
  stopifnot("BPARAMETERS has the chain, the iteration and the layout's columns" =
              ncol(draws) == nrow(columns) + 2L,
            "two chains of the stated length" = nrow(draws) == 2L * n_iterations)
  # Mplus summarises the second half of each chain.
  kept <- draws[draws[, 2L] > n_iterations / 2, ]
  values <- kept[, -(1:2), drop = FALSE]
  means <- colMeans(values)
  printed <- read_printed(output$lines)
  stopifnot("the summarised draws are the printed posterior means" =
              length(printed) == length(means) && all(abs(printed - means) < 5.1e-4))
  batch <- rep(seq_len(40L), each = 500L)
  stopifnot("40 batches of 500 draws" = length(batch) == nrow(values))
  batch_means <- apply(values, 2L, \(column) tapply(column, batch, mean))
  reported <- columns$parameter %in% c("class_size", "response_probability", "mean", "variance")
  list(posterior = data.frame(case = case, columns[reported, ], mean = means[reported],
                              sd = apply(values, 2L, stats::sd)[reported],
                              mcse = (apply(batch_means, 2L, stats::sd) / sqrt(40))[reported]),
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", output$lines, value = TRUE)[[1L]]))
}
results <- lapply(stats::setNames(nm = names(datasets)), read_case)
version <- unique(vapply(results, `[[`, character(1), "version"))
stopifnot("one Mplus version" = length(version) == 1L)
posterior <- do.call(rbind, lapply(results, `[[`, "posterior"))
rownames(posterior) <- NULL

content <- list(
  posterior = posterior,
  cases = data.frame(case = names(datasets), data = basename(targets),
                     n = vapply(datasets, nrow, integer(1))),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-bayes-gibbs-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = BAYES, CHAINS = 2,",
                   "FBITERATIONS = 20000, BSEED = 4201; posterior means, standard deviations and",
                   "batch-means Monte Carlo errors computed by the generating script from the second",
                   "half of each chain of SAVEDATA BPARAMETERS; inputs in `inputs`")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "bayes-gibbs-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
