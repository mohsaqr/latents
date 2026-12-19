# Writes fixtures/discrete-factors-latentgold.json and
# fixtures/discrete-factors-mplus.json, the references of
# test-discrete-factors.R, and the three datasets they are fitted to
# (tests/equivalence/data/discrete-factors-{a,b,c}.csv). The data are drawn
# here in base R from the model
#
#   log P(y_j = k | levels) / P(y_j = 1 | levels) = a_jk + sum_f b_jfk s_f,
#
# s_f the score of factor f's level (0, 1/(L - 1), ..., 1), the factors
# independent; the programs' inputs are written and run here and their output
# is read.
#
#   a  2000 units, one factor of 3 levels, 8 binary items
#   b  1000 units, two dichotomous factors, 6 binary items (y1-y3 on the
#      first, y4-y6 on the second, y6 on both)
#   c  1500 units, one factor of 3 levels, 5 items of 3 categories
#
# Latent GOLD 6.1 (a, b, c): DFactor models, `latent DFactor1 ordinal L
# scores=(...)`, nominal items, parameters=first (first category and first
# level the reference), Bayes constants 0, 50 start sets; every number from
# the write= file (full doubles), standard errors from the observed
# information (the program's default).
# Mplus 9.1.1 (a, b): a latent class model whose thresholds are linear in the
# level by MODEL CONSTRAINT: three classes with the middle threshold the mean
# of the outer two (a); two class variables with additive thresholds (b). The
# estimates are read from SAVEDATA RESULTS (8 significant digits) and turned
# into the model's intercepts, loadings and level probabilities.
#
# Both fixtures: `fit` (case, log_likelihood, n_parameters), `parameters`
# (case, indicator, category, term, factor, estimate, and for Latent GOLD se),
# `levels` (case, factor, level, probability, and for Latent GOLD se), in the
# program's own direction and order of the factors.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-discrete-factors.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
wine <- Sys.getenv("WINE", path.expand("~/Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
prefix <- Sys.getenv("WINEPREFIX", path.expand("~/.wine-latentgold"))
stopifnot("Mplus is installed" = file.exists(mplus), "Wine is installed" = file.exists(wine),
          "the Latent GOLD prefix exists" = dir.exists(prefix))
data_dir <- file.path("tests", "equivalence", "data")
# Latent GOLD reads and writes inside the prefix's drive C.
work <- file.path(prefix, "drive_c", "latents-fixtures", "discrete-factors")
dir.create(work, recursive = TRUE, showWarnings = FALSE)

# `intercepts` and each factor's `loadings`: items by non-reference categories.
draw <- function(design) {
  set.seed(design$seed)
  n <- design$n
  scores <- vapply(design$levels, \(probability) {
    (sample.int(length(probability), n, replace = TRUE, prob = probability) - 1) /
      (length(probability) - 1)
  }, numeric(n))
  items <- vapply(seq_len(nrow(design$intercepts)), \(j) {
    logits <- cbind(0, matrix(design$intercepts[j, ], n, ncol(design$intercepts), byrow = TRUE) +
                      Reduce(`+`, lapply(seq_along(design$loadings),
                                         \(f) outer(scores[, f], design$loadings[[f]][j, ]))))
    probability <- exp(logits) / rowSums(exp(logits))
    cumulative <- t(apply(probability, 1L, cumsum))
    1 + rowSums(stats::runif(n) > cumulative[, -ncol(cumulative), drop = FALSE])
  }, numeric(n))
  stats::setNames(as.data.frame(items), sprintf("y%d", seq_len(ncol(items))))
}
designs <- list(
  a = list(seed = 1402, n = 2000L, levels = list(c(0.3, 0.4, 0.3)),
           intercepts = cbind(c(-2, -1.8, -1.6, -1.4, -1.2, -1, -0.8, -0.6)),
           loadings = list(cbind(c(3, 3.2, 3.4, 3.6, 3.8, 4, 4.2, 4.4)))),
  b = list(seed = 1404, n = 1000L, levels = list(c(0.5, 0.5), c(0.6, 0.4)),
           intercepts = cbind(rep(-1.2, 6)),
           loadings = list(cbind(c(3, 3, 3, 0, 0, 1)), cbind(c(0, 0, 0, 3, 3, 3)))),
  c = list(seed = 1403, n = 1500L, levels = list(c(0.35, 0.35, 0.3)),
           intercepts = cbind(c(-0.5, -0.2, 0.1, -0.8, 0), c(-2, -1.8, -2.2, -1.6, -2.5)),
           loadings = list(cbind(c(2, 1.6, 2.4, 1.8, 1), c(5, 4.5, 5.5, 4.2, 5)))))
datasets <- lapply(designs, draw)
targets <- vapply(names(datasets), \(case) {
  data <- cbind(id = seq_len(nrow(datasets[[case]])), datasets[[case]])
  target <- file.path(data_dir, sprintf("discrete-factors-%s.csv", case))
  utils::write.csv(data, target, row.names = FALSE)
  utils::write.table(data, file.path(work, sprintf("df%s.dat", case)), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  utils::write.table(data, file.path(work, sprintf("df%s-mplus.dat", case)), row.names = FALSE,
                     col.names = FALSE)
  target
}, character(1))
provenance_data <- lapply(unname(targets), \(target) {
  list(path = target, sha256 = unname(tools::sha256sum(target)))
})
n_levels <- lapply(designs, \(design) lengths(design$levels))
n_categories <- lapply(designs, \(design) ncol(design$intercepts) + 1L)
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", name),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}

# ---- Latent GOLD ----------------------------------------------------------------

latentgold_syntax <- function(case) {
  items <- names(datasets[[case]])
  factors <- sprintf("DFactor%d", seq_along(n_levels[[case]]))
  scores <- vapply(n_levels[[case]], \(levels) {
    paste(format(seq(0, 1, length.out = levels)), collapse = " ")
  }, character(1))
  c("//LG6.1//", "version = 6.1", sprintf("infile 'df%s.dat'", case), "", "model",
    sprintf("title 'df%s';", case), "options", "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-014 emtolerance=1e-012 emiterations=5000 nriterations=500;",
    "   startvalues", "      seed=1 sets=50 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing excludeall;", "   output",
    sprintf("      parameters=first standarderrors profile write='df%s_write.txt';", case),
    "variables", "   caseid id;",
    sprintf("   dependent %s;", paste(sprintf("%s nominal", items), collapse = ", ")),
    sprintf("   latent %s;", paste(sprintf("%s ordinal %d scores=(%s)", factors, n_levels[[case]], scores),
                                   collapse = ", ")),
    "equations", sprintf("   %s <- 1;", factors),
    sprintf("   %s <- 1 + %s;", items, paste(factors, collapse = " + ")), "end model")
}
latentgold_inputs <- lapply(stats::setNames(nm = names(datasets)), latentgold_syntax)
run_latentgold <- function(case) {
  name <- sprintf("df%s", case)
  writeLines(latentgold_inputs[[case]], file.path(work, paste0(name, ".lgs")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(name, c(".lst", "_write.txt")))
  system2(wine, c(shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), paste0(name, ".lgs"), "/b",
                  "/o", paste0(name, ".lst")),
          stdout = FALSE, stderr = FALSE, env = sprintf("WINEPREFIX=%s", shQuote(prefix)))
  stopifnot("Latent GOLD wrote its results" = file.exists(paste0(name, "_write.txt")))
  list(write = readLines(paste0(name, "_write.txt"), warn = FALSE),
       listing = iconv(readLines(paste0(name, ".lst"), warn = FALSE, encoding = "latin1"),
                       "latin1", "UTF-8", sub = ""))
}
# One line of the write= file: the numbers after its five leading fields.
write_line <- function(lines, name) {
  line <- grep(sprintf(",%s,", name), lines, fixed = TRUE, value = TRUE)[[1L]]
  as.numeric(strsplit(line, ",")[[1L]][-(1:5)])
}
# The layout of `Parameters` under parameters=first: the level logits of each
# factor, then per item the intercepts of categories 2..K and, factor by
# factor, the loadings of categories 2..K. `Profile` starts with the level
# probabilities of each factor.
read_latentgold <- function(case) {
  output <- run_latentgold(case)
  items <- names(datasets[[case]])
  levels <- n_levels[[case]]
  categories <- as.character(seq_len(n_categories[[case]])[-1L])
  layout <- do.call(rbind, lapply(items, \(item) {
    data.frame(indicator = item, category = rep(categories, times = 1L + length(levels)),
               term = rep(c("intercept", rep("loading", length(levels))), each = length(categories)),
               factor = rep(c(NA_integer_, seq_along(levels)), each = length(categories)))
  }))
  estimates <- write_line(output$write, "Parameters")
  errors <- write_line(output$write, "Parameters-SE")
  n_logits <- sum(levels - 1L)
  stopifnot("the parameter line has the model's length" = length(estimates) == n_logits + nrow(layout),
            "every estimate has its standard error" = length(errors) == length(estimates))
  profile <- write_line(output$write, "Profile")
  profile_errors <- write_line(output$write, "Profile-SE")
  level_rows <- data.frame(case = case, factor = rep(seq_along(levels), levels),
                           level = sequence(levels), probability = profile[seq_len(sum(levels))],
                           se = profile_errors[seq_len(sum(levels))])
  # The level probabilities follow from the level logits.
  implied <- unlist(lapply(seq_along(levels), \(f) {
    at <- sum(levels[seq_len(f - 1L)] - 1L) + seq_len(levels[[f]] - 1L)
    exp(c(0, estimates[at])) / sum(exp(c(0, estimates[at])))
  }))
  stopifnot("Profile starts with the level probabilities" =
              isTRUE(all.equal(implied, level_rows$probability, tolerance = 1e-10)))
  parameters_line <- grep("^Number of parameters", output$listing, value = TRUE)[[1L]]
  list(fit = data.frame(case = case, log_likelihood = write_line(output$write, "Statistics")[[1L]],
                        n_parameters = as.numeric(strsplit(parameters_line, "\t")[[1L]][[2L]])),
       parameters = data.frame(case = case, layout, estimate = estimates[-seq_len(n_logits)],
                               se = errors[-seq_len(n_logits)]),
       levels = level_rows)
}
latentgold <- lapply(stats::setNames(nm = names(datasets)), read_latentgold)
bind <- function(results, part) {
  table <- do.call(rbind, lapply(results, `[[`, part))
  rownames(table) <- NULL
  table
}
write_fixture(list(
  fit = bind(latentgold, "fit"), parameters = bind(latentgold, "parameters"),
  levels = bind(latentgold, "levels"), inputs = lapply(latentgold_inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-discrete-factors.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = provenance_data,
    source = paste("Latent GOLD 6.1 under Wine, batch (lg61.exe <case>.lgs /b), DFactor models (ordinal",
                   "latent variables with scores 0 to 1), parameters=first, Bayes constants 0, tolerance",
                   "1e-14, 50 start sets; values from the write= files at full precision; inputs in",
                   "`inputs`, written and run by the generating script"))),
  "discrete-factors-latentgold.json")

# ---- Mplus ------------------------------------------------------------------------

mplus_head <- function(case, classes) c(
  sprintf("TITLE: discrete factors %s, thresholds linear in the level;", case),
  sprintf("DATA: FILE = df%s-mplus.dat;", case),
  sprintf("VARIABLE: NAMES = id y1-y%d;", ncol(datasets[[case]])),
  sprintf("  USEVARIABLES = y1-y%d;", ncol(datasets[[case]])),
  sprintf("  CATEGORICAL = y1-y%d;", ncol(datasets[[case]])),
  sprintf("  CLASSES = %s;", classes),
  "ANALYSIS: TYPE = MIXTURE;", "  ESTIMATOR = ML;", "  PROCESSORS = 1;", "  STARTS = 100 20;",
  "  LOGCRITERION = 0.0000000001;", "  RLOGCRITERION = 0.000000000001;",
  "  MCONVERGENCE = 0.0000001;", "  MITERATIONS = 10000;", "MODEL:", "  %OVERALL%")
cells <- expand.grid(g = 1:2, f = 1:2)
mplus_inputs <- list(
  a = c(mplus_head("a", "f (3)"),
        unlist(lapply(1:3, \(k) c(sprintf("  %%f#%d%%", k), sprintf("  [y%d$1] (t%d_%d);", 1:8, 1:8, k)))),
        "MODEL CONSTRAINT:", sprintf("  0 = 2*t%d_2 - t%d_1 - t%d_3;", 1:8, 1:8, 1:8),
        "OUTPUT: TECH1;", "SAVEDATA: RESULTS = dfa-results.dat;"),
  b = c(mplus_head("b", "f (2) g (2)"),
        unlist(lapply(seq_len(nrow(cells)), \(i) {
          c(sprintf("  %%f#%d.g#%d%%", cells$f[[i]], cells$g[[i]]),
            sprintf("  [y%d$1] (t%d_%d%d);", 1:6, 1:6, cells$f[[i]], cells$g[[i]]))
        })),
        "MODEL CONSTRAINT:", sprintf("  0 = t%d_11 - t%d_12 - t%d_21 + t%d_22;", 1:6, 1:6, 1:6, 1:6),
        "OUTPUT: TECH1;", "SAVEDATA: RESULTS = dfb-results.dat;"))
run_mplus <- function(case) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(mplus_inputs[[case]]) < 90L))
  name <- sprintf("df%s", case)
  writeLines(mplus_inputs[[case]], file.path(work, paste0(name, ".inp")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(name, c(".out", "-results.dat")))
  status <- system2(mplus, paste0(name, ".inp"), stdout = FALSE)
  stopifnot("Mplus ran" = status == 0L)
  lines <- readLines(paste0(name, ".out"))
  stopifnot("the best log likelihood was replicated" =
              any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
            "the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  # The final-stage log likelihoods, for the reader of the run: how often the best one was reached.
  stage <- lines[seq(grep("Final stage loglikelihood", lines)[[1L]], grep("THE BEST LOGLIKELIHOOD", lines)[[1L]])]
  message(sprintf("Mplus %s, final-stage log likelihoods: %s", case, paste(utils::capture.output(
    print(table(vapply(strsplit(trimws(grep("^\\s+-[0-9.]+\\s", stage, value = TRUE)), "\\s+"), `[[`,
                       character(1), 1L)))), collapse = " ")))
  list(lines = lines, results = scan(paste0(name, "-results.dat"), quiet = TRUE))
}
# RESULTS holds the estimates in the order of TECH1 (per class the thresholds
# of y1-y6, then the class logits), their standard errors, then the number of
# parameters and the log likelihood. Checked here against the printed
# thresholds (three decimals).
read_mplus <- function(case) {
  output <- run_mplus(case)
  n_classes <- prod(n_levels[[case]])
  n_logits <- sum(n_levels[[case]] - 1L)
  items <- names(datasets[[case]])
  n_items <- length(items)
  n_estimates <- n_items * n_classes + n_logits
  estimates <- output$results[seq_len(n_estimates)]
  tail_values <- output$results[2L * n_estimates + 1:2]
  from <- grep("^MODEL RESULTS", output$lines)[[1L]]
  to <- grep("^(QUALITY OF NUMERICAL RESULTS|RESULTS IN PROBABILITY SCALE)", output$lines)
  body <- output$lines[seq(from, min(to[to > from]))]
  printed <- as.numeric(sub("^\\s+Y[1-9]\\$1\\s+(-?[0-9.]+)\\s.*$", "\\1",
                            grep("^\\s+Y[1-9]\\$1\\s", body, value = TRUE)))
  stopifnot("RESULTS has the thresholds in the printed order" =
              length(printed) == n_items * n_classes &&
              all(abs(printed - estimates[seq_along(printed)]) < 5.1e-4),
            "RESULTS gives the printed number of free parameters" =
              tail_values[[1L]] == as.numeric(sub(".*\\s([0-9]+)\\s*$", "\\1", grep(
                "Number of Free Parameters", output$lines, value = TRUE)[[1L]])))
  thresholds <- matrix(estimates[seq_len(n_items * n_classes)], nrow = n_items)
  logits <- estimates[n_items * n_classes + seq_len(n_logits)]
  row <- \(term, factor, estimate) data.frame(case = case, indicator = items, category = "2",
                                             term = term, factor = factor, estimate = estimate)
  # A threshold is minus the logit of the second category.
  if (identical(case, "a")) {
    parameters <- rbind(row("intercept", NA_integer_, -thresholds[, 1L]),
                        row("loading", 1L, thresholds[, 1L] - thresholds[, 3L]))
    levels <- data.frame(case = case, factor = 1L, level = 1:3,
                         probability = exp(c(logits, 0)) / sum(exp(c(logits, 0))))
  } else {
    # Classes in the order f1.g1, f1.g2, f2.g1, f2.g2.
    parameters <- rbind(row("intercept", NA_integer_, -thresholds[, 1L]),
                        row("loading", 1L, thresholds[, 1L] - thresholds[, 3L]),
                        row("loading", 2L, thresholds[, 1L] - thresholds[, 2L]))
    levels <- data.frame(case = case, factor = rep(1:2, each = 2L), level = rep(1:2, times = 2L),
                         probability = c(stats::plogis(logits[[1L]]), stats::plogis(-logits[[1L]]),
                                         stats::plogis(logits[[2L]]), stats::plogis(-logits[[2L]])))
  }
  list(fit = data.frame(case = case, log_likelihood = tail_values[[2L]], n_parameters = tail_values[[1L]]),
       parameters = parameters, levels = levels,
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", output$lines, value = TRUE)[[1L]]))
}
mplus_results <- lapply(stats::setNames(nm = names(mplus_inputs)), read_mplus)
version <- unique(vapply(mplus_results, `[[`, character(1), "version"))
stopifnot("one Mplus version" = length(version) == 1L)
write_fixture(list(
  fit = bind(mplus_results, "fit"), parameters = bind(mplus_results, "parameters"),
  levels = bind(mplus_results, "levels"), inputs = lapply(mplus_inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-discrete-factors.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = provenance_data[match(c("a", "b"), names(datasets))],
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = ML, STARTS = 100 20; latent",
                   "class models with thresholds linear in the level by MODEL CONSTRAINT; estimates",
                   "from SAVEDATA RESULTS (8 significant digits), turned into intercepts, loadings and",
                   "level probabilities by the generating script; inputs in `inputs`"))),
  "discrete-factors-mplus.json")
