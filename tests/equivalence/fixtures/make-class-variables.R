# Writes fixtures/class-variables-mplus.json and
# fixtures/class-variables-latentgold.json, the stored references of
# test-class-variables.R: latent class models with two class variables, each
# measured by its own categorical indicators, with a saturated joint table of
# the two and with independent class variables.
#
# Three datasets, drawn here in base R from the model's definition and written
# to tests/equivalence/data/class-variables-<name>.dat (tab-delimited, a header,
# `.` for a missing response):
#
#   d1  n = 600, a: 2 classes on u1-u3 (binary), b: 3 classes on u4-u7 (u7 has
#       three categories); the design D1 of equivalence/several-class-variables
#   d2  n = 3000, a: 2 classes on u1-u5, b: 3 classes on u6-u10, all binary
#   d3  n = 1000, a: 2 classes on u1-u4 (binary), b: 2 classes on u5-u8 (u7 and
#       u8 have three categories); 10% of u2 and of u6 missing completely at
#       random
#
# Mplus 9.1.1: TYPE = MIXTURE, PARAMETERIZATION = LOGLINEAR, `a WITH b` for
#   the saturated table and no such statement for independence, ML with
#   STARTS = 200 50, PROCESSORS = 1. Stored as printed: log likelihood, free
#   parameters, the class-pattern proportions of the estimated model, and the
#   item probabilities (RESULTS IN PROBABILITY SCALE).
# Latent GOLD 6.1: two nominal latent variables, `a <-> b` for the saturated
#   table, Bayes constants 0, tolerance 1e-10, 100 start sets. Stored: log
#   likelihood, number of parameters.
#
# The inputs and outputs are kept in equivalence/several-class-variables/parity.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-class-variables.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "parity-programs.R"))
kit <- file.path("equivalence", "several-class-variables", "parity")
dir.create(kit, showWarnings = FALSE, recursive = TRUE)

binary <- function(p) cbind(1 - p, p)

# One row per unit: the joint class from `joint` (rows a, columns b), then each
# indicator from the row of its class variable's class.
draw <- function(n, joint, items_a, items_b) {
  cell <- sample.int(length(joint), n, replace = TRUE, prob = as.vector(joint))
  class_a <- row(joint)[cell]
  class_b <- col(joint)[cell]
  responses <- function(items, classes) {
    lapply(items, function(item) {
      vapply(classes, function(k) sample.int(ncol(item), 1L, prob = item[k, ]), integer(1L))
    })
  }
  data <- as.data.frame(c(responses(items_a, class_a), responses(items_b, class_b)))
  names(data) <- paste0("u", seq_along(data))
  data
}

designs <- list(
  d1 = local({
    set.seed(20261214)
    data <- draw(600, matrix(c(.25, .05, .10, .15, .05, .40), 2),
                 rep(list(binary(c(.85, .15))), 3),
                 list(binary(c(.9, .5, .1)), binary(c(.9, .1, .5)), binary(c(.1, .9, .5)),
                      rbind(c(.7, .2, .1), c(.1, .2, .7), c(.2, .6, .2))))
    list(data = data, sets = list(a = paste0("u", 1:3), b = paste0("u", 4:7)),
         sizes = c(a = 2L, b = 3L))
  }),
  d2 = local({
    set.seed(20261215)
    data <- draw(3000, matrix(c(.25, .05, .10, .15, .05, .40), 2),
                 rep(list(binary(c(.9, .1))), 5),
                 list(binary(c(.9, .9, .1)), binary(c(.9, .1, .9)), binary(c(.1, .9, .9)),
                      binary(c(.9, .1, .1)), binary(c(.1, .9, .1))))
    list(data = data, sets = list(a = paste0("u", 1:5), b = paste0("u", 6:10)),
         sizes = c(a = 2L, b = 3L))
  }),
  d3 = local({
    set.seed(20261216)
    data <- draw(1000, matrix(c(.35, .10, .15, .40), 2),
                 rep(list(binary(c(.8, .2))), 4),
                 list(binary(c(.85, .2)), binary(c(.25, .8)),
                      rbind(c(.6, .3, .1), c(.1, .3, .6)), rbind(c(.2, .2, .6), c(.5, .4, .1))))
    data$u2[stats::runif(1000) < 0.10] <- NA
    data$u6[stats::runif(1000) < 0.10] <- NA
    list(data = data, sets = list(a = paste0("u", 1:4), b = paste0("u", 5:8)),
         sizes = c(a = 2L, b = 2L))
  }))

data_path <- function(name) {
  file.path("tests", "equivalence", "data", sprintf("class-variables-%s.dat", name))
}
invisible(lapply(names(designs), function(name) {
  utils::write.table(designs[[name]]$data, data_path(name), sep = "\t", quote = FALSE,
                     row.names = FALSE, na = ".")
  # Mplus reads the same values without the header.
  utils::write.table(designs[[name]]$data, file.path(kit, paste0(name, ".dat")),
                     quote = FALSE, row.names = FALSE, col.names = FALSE, na = ".")
}))

associations <- c("saturated", "independent")
runs <- expand.grid(association = associations, data = names(designs),
                    stringsAsFactors = FALSE)

# ---- Mplus ------------------------------------------------------------------

mplus_input <- function(name, association) {
  design <- designs[[name]]
  items <- names(design$data)
  categories <- vapply(design$data, function(item) length(unique(item[!is.na(item)])),
                       integer(1L))
  thresholds <- function(set) {
    unlist(lapply(set, function(item) {
      sprintf("    [%s$%d];", item, seq_len(categories[[item]] - 1L))
    }))
  }
  part <- function(label) {
    c(sprintf("MODEL %s:", label),
      unlist(lapply(seq_len(design$sizes[[label]]), function(class) {
        c(sprintf("  %%%s#%d%%", label, class), thresholds(design$sets[[label]]))
      })))
  }
  c(sprintf("TITLE: class variables, %s, %s", name, association),
    sprintf("DATA: FILE IS %s.dat;", name),
    sprintf("VARIABLE: NAMES ARE %s-%s;", items[[1L]], items[[length(items)]]),
    sprintf("  CATEGORICAL = %s-%s;", items[[1L]], items[[length(items)]]),
    "  MISSING = .;",
    sprintf("  CLASSES = a (%d) b (%d);", design$sizes[["a"]], design$sizes[["b"]]),
    "ANALYSIS: TYPE = MIXTURE;",
    "  ESTIMATOR = ML;",
    "  PARAMETERIZATION = LOGLINEAR;",
    "  STARTS = 200 50;",
    "  PROCESSORS = 1;",
    "  MCONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.00000001;",
    "MODEL:",
    "  %OVERALL%",
    if (identical(association, "saturated")) "  a WITH b;" else
      "  ! no a WITH b: the class variables are independent",
    part("a"), part("b"),
    "OUTPUT: TECH1;")
}

mplus_patterns <- function(lines) {
  from <- grep("^FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASS PATTERNS", lines)[[1L]]
  stopifnot("the first pattern table is of the estimated model" =
              grepl("^BASED ON THE ESTIMATED MODEL", lines[[from + 1L]]))
  block <- lines[seq.int(from + 2L, grep("^CLASSIFICATION QUALITY", lines)[[1L]] - 1L)]
  rows <- grep("^ +[0-9]+ +[0-9]+ +[0-9.]+ +[0-9.]+ *$", block, value = TRUE)
  values <- do.call(rbind, lapply(strsplit(trimws(rows), " +"), as.numeric))
  # The estimated-model table is the first; later tables repeat the patterns.
  values <- values[!duplicated(values[, 1:2]), , drop = FALSE]
  data.frame(a = as.integer(values[, 1L]), b = as.integer(values[, 2L]),
             proportion = values[, 4L])
}

mplus_probabilities <- function(lines) {
  from <- grep("^RESULTS IN PROBABILITY SCALE", lines)[[1L]]
  ends <- grep("^(LATENT CLASS INDICATOR ODDS RATIOS|QUALITY OF NUMERICAL RESULTS|TECHNICAL)",
               lines)
  block <- lines[seq.int(from, min(ends[ends > from]) - 1L)]
  class_at <- grep("^Latent Class [A-Z]+#[0-9]+", block)
  item_at <- grep("^ [A-Z0-9]+ *$", block)
  rows <- grep("^ +Category [0-9]+ ", block)
  class_of <- block[class_at][findInterval(rows, class_at)]
  data.frame(
    class_variable = tolower(sub("^Latent Class ([A-Z]+)#.*$", "\\1", class_of)),
    class = as.integer(sub("^Latent Class [A-Z]+#([0-9]+).*$", "\\1", class_of)),
    indicator = tolower(trimws(block[item_at][findInterval(rows, item_at)])),
    category = as.integer(sub("^ +Category ([0-9]+) .*$", "\\1", block[rows])),
    probability = vapply(block[rows], function(row) printed_numbers(row)[[1L]], numeric(1L),
                         USE.NAMES = FALSE))
}

mplus <- lapply(seq_len(nrow(runs)), function(index) {
  name <- sprintf("%s-%s", runs$data[[index]], runs$association[[index]])
  writeLines(mplus_input(runs$data[[index]], runs$association[[index]]),
             file.path(kit, paste0(name, ".inp")))
  lines <- run_mplus(kit, name)
  stopifnot("the best log likelihood was replicated" =
              !any(grepl("BEST LOGLIKELIHOOD VALUE WAS NOT REPLICATED", lines)))
  label <- data.frame(data = runs$data[[index]], association = runs$association[[index]])
  list(version = mplus_version(lines), fit = cbind(label, mplus_fit(lines)),
       patterns = cbind(label, mplus_patterns(lines)),
       probabilities = cbind(label, mplus_probabilities(lines)))
})
versions <- unique(vapply(mplus, `[[`, character(1L), "version"))
stopifnot("one Mplus version" = length(versions) == 1L)
bind <- function(results, part) do.call(rbind, lapply(results, `[[`, part))
write_fixture(list(
  fit = bind(mplus, "fit"), patterns = bind(mplus, "patterns"),
  probabilities = bind(mplus, "probabilities"),
  provenance = list(
    program = "Mplus", version = versions,
    generated_by = "tests/equivalence/fixtures/make-class-variables.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Mplus", versions, "run by the generator: TYPE = MIXTURE, ESTIMATOR = ML,",
      "PARAMETERIZATION = LOGLINEAR, STARTS = 200 50, PROCESSORS = 1; inputs and",
      "outputs in equivalence/several-class-variables/parity/<data>-<association>"))),
  "class-variables-mplus.json")

# ---- Latent GOLD ------------------------------------------------------------

latentgold_input <- function(name, association) {
  design <- designs[[name]]
  items <- names(design$data)
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s.txt'", name), "", "model",
    sprintf("title '%s-%s';", name, association),
    "options",
    "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-010 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues",
    "      seed=1 sets=100 tolerance=1e-005 iterations=250;",
    "   bayes",
    "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing includeall;",
    "   output",
    "      parameters=first standarderrors profile;",
    "variables",
    sprintf("   dependent %s;", paste(sprintf("%s nominal", items), collapse = ", ")),
    sprintf("   latent a nominal %d, b nominal %d;", design$sizes[["a"]], design$sizes[["b"]]),
    "equations",
    "   a <- 1;",
    "   b <- 1;",
    if (identical(association, "saturated")) "   a <-> b;",
    sprintf("   %s <- 1 + a;", design$sets$a),
    sprintf("   %s <- 1 + b;", design$sets$b),
    "end model")
}

latentgold <- do.call(rbind, lapply(seq_len(nrow(runs)), function(index) {
  data <- runs$data[[index]]
  name <- sprintf("%s-%s", data, runs$association[[index]])
  writeLines(latentgold_input(data, runs$association[[index]]),
             file.path(kit, paste0(name, ".lgs")))
  text <- file.path(kit, paste0(data, ".txt"))
  stopifnot(file.copy(data_path(data), text, overwrite = TRUE))
  lines <- run_latentgold(kit, name, text)
  cbind(data.frame(data = data, association = runs$association[[index]]),
        latentgold_fit(lines))
}))
write_fixture(list(
  fit = latentgold,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-class-variables.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Latent GOLD 6.1 Syntax module under Wine, run by the generator: two nominal",
      "latent variables, ML (Bayes constants 0), tolerance 1e-10, 100 start sets;",
      "syntax and listings in equivalence/several-class-variables/parity/<data>-<association>"))),
  "class-variables-latentgold.json")
