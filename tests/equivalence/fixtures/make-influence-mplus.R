# Writes fixtures/influence-mplus.json, the Mplus reference of
# test-influence.R, and the six datasets it is fitted to
# (tests/equivalence/data/influence-*.csv). The data are drawn here in base R
# (the srl case is the package's own data), the Mplus inputs are written and
# run here (TYPE = MIXTURE, ESTIMATOR = ML) and the file of SAVEDATA: SAVE =
# LOGLIKELIHOOD INFLUENCE COOKS is read (FORMAT = F20.12).
#
#   lca-a  300 units, 4 binary items, 2 classes (the design D1 of
#          tests/testthat/test-inference-output.R)
#   lca-b  500 units, 3 binary and 2 three-category items, 2 classes
#   lca-c  1000 units, 6 binary items, 3 classes (no estimate on a boundary:
#          the influence statistics need an interior estimate)
#   lpa-a  120 units, 2 indicators, 2 profiles with their own variances (D3)
#   lpa-b  400 units, 3 indicators, 3 profiles with equal variances
#   srl    the 300 respondents of `srl`, 5 indicators, 2 profiles with equal
#          variances
#
#   cases  case, data, model (lca or lpa), n_classes, variance_model
#   fit    case, log_likelihood, n_parameters
#   units  case, unit (row of the data), log_likelihood (OUTLOGL),
#          influence (OUTINFL, the log-likelihood distance), cooks (OUTCOOK)
#
# The Mplus inputs, outputs and saved files stay in
# equivalence/influence-mplus/ (the kit). Run from the package root, Mplus at
# /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-influence-mplus.R
# With the outputs already in the kit and no Mplus, the script only reads them.

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
data_dir <- file.path("tests", "equivalence", "data")
work <- file.path("equivalence", "influence-mplus")
dir.create(work, showWarnings = FALSE, recursive = TRUE)

draw_items <- function(seed, n, shares, probabilities) {
  # `probabilities`: one classes-by-categories matrix per item.
  set.seed(seed)
  class <- sample(length(shares), n, replace = TRUE, prob = shares)
  items <- lapply(probabilities, \(table) {
    cumulative <- t(apply(table, 1L, cumsum))[class, , drop = FALSE]
    rowSums(stats::runif(n) > cumulative[, -ncol(cumulative), drop = FALSE])
  })
  stats::setNames(as.data.frame(items), paste0("y", seq_along(items)))
}
binary <- function(first, second, third = NULL) {
  lapply(seq_along(first), \(item) {
    yes <- c(first[[item]], second[[item]], third[[item]])
    cbind(1 - yes, yes)
  })
}
draw_profiles <- function(seed, n, shares, means, sd) {
  set.seed(seed)
  class <- sample(length(shares), n, replace = TRUE, prob = shares)
  values <- means[class, , drop = FALSE] +
    matrix(stats::rnorm(n * ncol(means)), n) * sd[class, , drop = FALSE]
  stats::setNames(as.data.frame(round(values, 8L)), letters[seq_len(ncol(means))])
}
draw_d3 <- function() {
  set.seed(103)
  round(data.frame(a = c(stats::rnorm(60), stats::rnorm(60, 3)),
                   b = c(stats::rnorm(60), stats::rnorm(60, 3))), 8L)
}
read_srl <- function() {
  frame <- new.env()
  load(file.path("data", "srl.rda"), envir = frame)
  stats::setNames(round(frame$srl, 8L), c("cs", "iv", "se", "sr", "ta"))
}
datasets <- list(
  "lca-a" = {
    set.seed(101)
    class <- sample(2L, 300L, replace = TRUE, prob = c(0.6, 0.4))
    probabilities <- rbind(c(0.9, 0.8, 0.85, 0.7), c(0.2, 0.3, 0.15, 0.25))
    stats::setNames(as.data.frame(lapply(seq_len(4L), \(item) {
      stats::rbinom(300L, 1L, probabilities[class, item])
    })), paste0("y", seq_len(4L)))
  },
  "lca-b" = draw_items(20261220, 500L, c(0.45, 0.55), c(
    binary(c(0.85, 0.8, 0.75), c(0.25, 0.3, 0.2)),
    list(rbind(c(0.6, 0.3, 0.1), c(0.15, 0.3, 0.55)),
         rbind(c(0.7, 0.2, 0.1), c(0.2, 0.3, 0.5))))),
  "lca-c" = draw_items(20261221, 1000L, c(0.4, 0.35, 0.25),
                       binary(c(0.78, 0.78, 0.78, 0.78, 0.78, 0.78), c(0.25, 0.25, 0.25, 0.78, 0.78, 0.78),
                              c(0.22, 0.22, 0.22, 0.22, 0.22, 0.22))),
  "lpa-a" = draw_d3(),
  "lpa-b" = draw_profiles(20261222, 400L, c(0.3, 0.45, 0.25),
                          rbind(c(0, 0, 0), c(2.5, 0.5, -2), c(4.5, 3, 1)),
                          matrix(c(1, 0.8, 1.2), 3L, 3L, byrow = TRUE)),
  "srl" = read_srl())
cases <- data.frame(
  case = names(datasets), data = names(datasets),
  model = c("lca", "lca", "lca", "lpa", "lpa", "lpa"),
  n_classes = c(2L, 2L, 3L, 2L, 3L, 2L),
  variance_model = c(NA, NA, NA, "varying", "equal", "equal"))
targets <- vapply(names(datasets), \(name) {
  target <- file.path(data_dir, sprintf("influence-%s.csv", name))
  utils::write.csv(datasets[[name]], target, row.names = FALSE)
  utils::write.table(cbind(datasets[[name]], id = seq_len(nrow(datasets[[name]]))),
                     file.path(work, sprintf("%s.dat", name)), row.names = FALSE, col.names = FALSE)
  target
}, character(1))

input <- function(case) {
  vars <- names(datasets[[case$data]])
  own <- sprintf("  %s;", paste(vars, collapse = " "))
  classes <- seq_len(case$n_classes)
  c(sprintf("TITLE: influence %s;", case$case), sprintf("DATA: FILE = %s.dat;", case$data),
    sprintf("VARIABLE: NAMES = %s id;", paste(vars, collapse = " ")),
    sprintf("  USEVARIABLES = %s;", paste(vars, collapse = " ")),
    if (identical(case$model, "lca")) sprintf("  CATEGORICAL = %s;", paste(vars, collapse = " ")),
    "  IDVARIABLE = id;", sprintf("  CLASSES = k (%d);", case$n_classes),
    "ANALYSIS: TYPE = MIXTURE;", "  ESTIMATOR = ML;", "  PROCESSORS = 1;", "  STARTS = 100 20;",
    "  CONVERGENCE = 0.00000001;", "  LOGCRITERION = 0.0000000001;",
    "  RLOGCRITERION = 0.000000000001;", "  MCONVERGENCE = 0.0000001;", "  MITERATIONS = 10000;",
    "MODEL:", "  %OVERALL%",
    if (identical(case$variance_model, "varying")) {
      unlist(lapply(classes, \(class) c(sprintf("  %%k#%d%%", class), own)))
    },
    "OUTPUT: TECH1;",
    sprintf("SAVEDATA: FILE = %s-saved.dat;", case$case), "  FORMAT = F20.12;",
    "  SAVE = LOGLIKELIHOOD INFLUENCE COOKS;")
}
case_list <- lapply(seq_len(nrow(cases)), \(row) as.list(cases[row, ]))
names(case_list) <- cases$case
inputs <- lapply(case_list, input)

run <- function(case) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[case]]) < 90L))
  output <- file.path(work, paste0(case, ".out"))
  saved <- file.path(work, paste0(case, "-saved.dat"))
  if (file.exists(mplus)) {
    writeLines(inputs[[case]], file.path(work, paste0(case, ".inp")))
    old <- setwd(work)
    unlink(paste0(case, c(".out", "-saved.dat")))
    status <- system2(mplus, paste0(case, ".inp"), stdout = FALSE)
    setwd(old)
    stopifnot("Mplus ran" = status == 0L)
  }
  stopifnot("the Mplus output is in the kit" = file.exists(output) && file.exists(saved),
            "the kit's input is the one written here" =
              identical(readLines(file.path(work, paste0(case, ".inp"))), inputs[[case]]))
  list(lines = readLines(output), saved = utils::read.table(saved, na.strings = "*"))
}

read_case <- function(case) {
  output <- run(case$case)
  lines <- output$lines
  stopifnot("the best log likelihood was replicated" =
              any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
            "the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)),
            "no threshold is at a boundary" = !any(grepl("THRESHOLDS APPROACHED EXTREME VALUES", lines)))
  # The columns of the saved file, as the output lists them.
  from <- grep("Order and format of variables", lines)[[1L]]
  to <- grep("Save file format", lines)[[1L]]
  listed <- trimws(lines[seq(from + 1L, to - 1L)])
  columns <- sub("\\s+\\S+$", "", listed[nzchar(listed)])
  stopifnot("the saved file has the listed columns" = length(columns) == ncol(output$saved),
            "the three statistics were saved" = all(c("OUTLOGL", "OUTINFL", "OUTCOOK", "ID") %in% columns))
  saved <- stats::setNames(output$saved, columns)
  saved <- saved[order(saved$ID), ]
  number <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  stopifnot("every unit was saved once" = identical(as.integer(saved$ID), seq_len(nrow(datasets[[case$data]]))),
            "the saved contributions sum to the printed log likelihood" =
              abs(sum(saved$OUTLOGL) - number("^\\s+H0 Value")) < 6e-4)
  list(units = data.frame(case = case$case, unit = as.integer(saved$ID), log_likelihood = saved$OUTLOGL,
                          influence = saved$OUTINFL, cooks = saved$OUTCOOK),
       fit = data.frame(case = case$case, log_likelihood = sum(saved$OUTLOGL),
                        n_parameters = number("Number of Free Parameters")),
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", lines, value = TRUE)[[1L]]))
}
results <- lapply(case_list, read_case)
version <- unique(vapply(results, `[[`, character(1), "version"))
stopifnot("one Mplus version" = length(version) == 1L)
bind <- function(part) {
  table <- do.call(rbind, lapply(results, `[[`, part))
  rownames(table) <- NULL
  table
}

content <- list(
  cases = cases, fit = bind("fit"), units = bind("units"),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-influence-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = ML, STARTS = 100 20;",
                   "SAVEDATA: SAVE = LOGLIKELIHOOD INFLUENCE COOKS with FORMAT = F20.12;",
                   "inputs in `inputs`, written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "influence-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
