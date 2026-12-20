# Writes the Mplus references of test-mplus-ug-two-level-regression.R
# (fixtures/mplus-ug-two-level-regression.json: User's Guide examples 10.2 and
# 10.3) and of test-mplus-ug-two-level-growth.R
# (fixtures/mplus-ug-two-level-growth.json: examples 10.9 and 10.10).
#
# The data are the posted files of the examples (statmodel.com, Mplus User's
# Guide, chapter 10), kept unchanged in tests/equivalence/data/mplus-ug-ex10.*.dat.
# The MODEL commands are the posted ones; ANALYSIS is tightened: convergence
# criteria of 1e-8 and smaller, and an integration that does not carry the
# error of the default (15 adaptive points; LEARNINGS, "Mplus adaptive
# quadrature"): 200 points with ADAPTIVE = OFF for the one-dimensional
# integrals of 10.2 and 10.3, 30 adaptive points a dimension for the
# two-dimensional ones of 10.9 and 10.10. Examples 10.2 and 10.3 are run with
# 40 random starts (10 final optimizations), with ESTIMATOR = ML (standard
# errors from the observed information) and with the default MLR (sandwich).
# Examples 10.9 and 10.10 are run with ML from one set of starting values
# (STARTS = 0, as the posted input of 10.9 has it): 900 integration points
# make a random start that converges slowly cost an hour under these
# criteria. 10.9 starts from its posted values; 10.10, whose posted input has
# none, from class means near those of its posted output ([ib*3 sb*1],
# [ib*0 sb*0.5], [ib2*2]): starting values only, the model is the posted one.
# In place of a replicated best log likelihood, each of the two must reach
# the best of the 100 random starts of the posted run (User's Guide outputs:
# -5919.509 and -11854.500, with the default integration) within 0.01.
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate with a standard error: run, level, block, section,
# name, estimate, se.
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-mplus-ug-two-level.R [regression|growth]
# MPLUS_UG_WORK names a folder to run in; an output already there is read, not
# run again.

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
sets <- commandArgs(trailingOnly = TRUE)
if (!length(sets)) sets <- c("regression", "growth")
stopifnot("the sets are regression and growth" = all(sets %in% c("regression", "growth")))
work <- Sys.getenv("MPLUS_UG_WORK", file.path(tempdir(), "mplus-ug-two-level"))
dir.create(work, showWarnings = FALSE, recursive = TRUE)
data_file <- function(example) {
  file.path("tests", "equivalence", "data", sprintf("mplus-ug-%s.dat", example))
}

tight <- c("  LOGCRITERION = 1E-10; RLOGCRITERION = 1E-12; CONVERGENCE = 1E-8;",
           "  MCONVERGENCE = 1E-8; MITERATIONS = 20000;")
analysis <- function(type, estimator, integration, starts) c(
  sprintf("ANALYSIS: TYPE = %s;", type),
  sprintf("  ESTIMATOR = %s; PROCESSORS = 1;", estimator),
  sprintf("  STARTS = %s;", starts),
  sprintf("  ALGORITHM = INTEGRATION; %s", integration),
  tight)
head_lines <- list(
  ex10.2 = c("TITLE: User's Guide example 10.2;", "DATA: FILE = ex10.2.dat;",
             "VARIABLE: NAMES ARE y x1 x2 w dummy clus;", "  USEVARIABLES = y-w;",
             "  CLASSES = cb(2);", "  WITHIN = x1 x2;", "  BETWEEN = cb w;", "  CLUSTER = clus;"),
  ex10.3 = c("TITLE: User's Guide example 10.3;", "DATA: FILE = ex10.3.dat;",
             "VARIABLE: NAMES ARE u1-u6 y x1 x2 w dummy clus;", "  USEVARIABLES = u1-w;",
             "  CATEGORICAL = u1-u6; CLASSES = cb(2);", "  WITHIN = x1 x2;",
             "  BETWEEN = cb w u1-u6;", "  CLUSTER = clus;"),
  ex10.9 = c("TITLE: User's Guide example 10.9;", "DATA: FILE IS ex10.9.dat;",
             "VARIABLE: NAMES ARE y1-y4 x w class clus;", "  USEVARIABLES = y1-y4 x w;",
             "  CLASSES = c (2);", "  WITHIN = x;", "  BETWEEN = w;", "  CLUSTER = clus;"),
  ex10.10 = c("TITLE: User's Guide example 10.10;", "DATA: FILE = ex10.10.dat;",
              "VARIABLE: NAMES ARE y1-y4 x w dummyb dummy clus;", "  USEVARIABLES = y1-w;",
              "  CLASSES = cb(2) c(2);", "  WITHIN = x;", "  BETWEEN = cb w;",
              "  CLUSTER = clus;"))
types <- c(ex10.2 = "TWOLEVEL MIXTURE RANDOM", ex10.3 = "TWOLEVEL MIXTURE",
           ex10.9 = "TWOLEVEL MIXTURE", ex10.10 = "TWOLEVEL MIXTURE")
models <- list(
  ex10.2 = c("MODEL:", "  %WITHIN%", "  %OVERALL%", "  s1 | y ON x1;", "  s2 | y ON x2;",
             "  %BETWEEN%", "  %OVERALL%", "  cb y ON w; s1-s2@0;", "  %cb#1%", "  [s1 s2];",
             "  %cb#2%", "  [s1 s2];"),
  ex10.3 = c("MODEL:", "  %WITHIN%", "  %OVERALL%", "  y ON x1 x2;", "  %BETWEEN%",
             "  %OVERALL%", "  cb ON w;", "  y ON w;"),
  ex10.9 = c("MODEL:", "  %WITHIN%", "  %OVERALL%", "  iw sw | y1@0 y2@1 y3@2 y4@3;",
             "  iw sw ON x;", "  c ON x;", "  %BETWEEN%", "  %OVERALL%",
             "  ib sb | y1@0 y2@1 y3@2 y4@3;", "  y1-y4@0;", "  ib sb ON w;", "  sb@0;",
             "  c#1 ON w;", "  c#1*1;", "  %c#1%", "  [ib sb];", "  %c#2%", "  [ib*3 sb*1];"),
  ex10.10 = c("MODEL:", "  %WITHIN%", "  %OVERALL%", "  iw sw | y1@0 y2@1 y3@2 y4@3;",
              "  iw sw ON x;", "  c ON x;", "  %BETWEEN%", "  %OVERALL%",
              "  ib sb | y1@0 y2@1 y3@2 y4@3;", "  ib2 | y1-y4@1;", "  y1-y4@0;",
              "  ib sb ON w;", "  c#1 ON w;", "  sb@0; c#1;", "  ib2@0;", "  cb ON w;",
              "MODEL c:", "  %BETWEEN%", "  %c#1%", "  [ib*3 sb*1];", "  %c#2%",
              "  [ib*0 sb*0.5];",
              "MODEL cb:", "  %BETWEEN%", "  %cb#1%", "  [ib2@0];", "  %cb#2%", "  [ib2*2];"))
fixed <- "INTEGRATION = 200; ADAPTIVE = OFF;"
runs <- rbind(
  data.frame(set = "regression", example = rep(c("ex10.2", "ex10.3"), each = 2L),
             tag = c("ml", "mlr"), estimator = c("ML", "MLR"), integration = fixed,
             starts = "40 10", posted = NA_real_),
  data.frame(set = "growth", example = c("ex10.9", "ex10.10"), tag = "ml-a30",
             estimator = "ML", integration = "INTEGRATION = 30;", starts = "0",
             posted = c(-5919.509, -11854.500)))
runs$run <- paste(runs$example, runs$tag, sep = "-")
runs <- runs[runs$set %in% sets, ]
# MPLUS_UG_RUNS (run names separated by commas) keeps some of the runs only: a
# fixture written that way is partial and is not the one to commit.
only <- strsplit(Sys.getenv("MPLUS_UG_RUNS", ""), ",", fixed = TRUE)[[1L]]
if (length(only)) runs <- runs[runs$run %in% only, ]
stopifnot("there is a run to read" = nrow(runs) > 0L)
input_of <- function(row) {
  example <- runs$example[[row]]
  c(head_lines[[example]],
    analysis(types[[example]], runs$estimator[[row]], runs$integration[[row]],
             runs$starts[[row]]),
    models[[example]], "OUTPUT: TECH1;")
}
inputs <- stats::setNames(lapply(seq_len(nrow(runs)), input_of), runs$run)

run_one <- function(row) {
  name <- runs$run[[row]]
  example <- runs$example[[row]]
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[name]]) < 90L))
  output <- file.path(work, paste0(name, ".out"))
  if (!file.exists(output)) {
    stopifnot("Mplus is installed" = file.exists(mplus))
    file.copy(data_file(example), file.path(work, paste0(example, ".dat")), overwrite = TRUE)
    writeLines(inputs[[name]], file.path(work, paste0(name, ".inp")))
    old <- setwd(work)
    on.exit(setwd(old), add = TRUE, after = FALSE)
    status <- system2(mplus, c(paste0(name, ".inp"), paste0(name, ".out")), stdout = FALSE)
    stopifnot("Mplus ran" = status == 0L)
    setwd(old)
  }
  readLines(output)
}
outputs <- stats::setNames(lapply(seq_len(nrow(runs)), run_one), runs$run)
# The input recorded with a run is the file Mplus read: for an output found in
# MPLUS_UG_WORK, the input beside it (the same commands; its layout may differ).
inputs <- stats::setNames(lapply(runs$run, \(name) {
  beside <- file.path(work, paste0(name, ".inp"))
  if (file.exists(beside)) readLines(beside) else inputs[[name]]
}), runs$run)

read_fit <- function(name) {
  lines <- outputs[[name]]
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  posted <- runs$posted[[match(name, runs$run)]]
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)),
            "the best log likelihood was replicated, or the posted run's best was reached" =
              if (is.na(posted)) any(grepl("BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)) else
                value("H0 Value") > posted - 0.01)
  data.frame(run = name, log_likelihood = value("H0 Value"),
             n_parameters = value("Number of Free Parameters"),
             bic = value("Bayesian \\(BIC\\)"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]))
}
read_results <- function(name) {
  lines <- outputs[[name]]
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  level_row <- grepl("^(Within|Between) Level", body)
  block_row <- grepl("^(Latent Class|Categorical Latent)", body)
  header_row <- !numeric_row & !block_row & !level_row & !grepl("Two-Tailed|Estimate", body)
  # Each estimate belongs to the last level, block and section heading above it.
  last <- function(is_heading) {
    c(NA_character_, trimws(body[is_heading]))[cumsum(is_heading) + 1L]
  }
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  rows <- data.frame(run = name, level = last(level_row)[numeric_row],
                     block = gsub("\\s+", " ", last(block_row)[numeric_row]),
                     section = gsub("\\s+", " ", last(header_row | block_row)[numeric_row]),
                     name = vapply(fields, `[[`, character(1), 1L),
                     estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)),
                     se = as.numeric(vapply(fields, `[[`, character(1), 3L)))
  # Fixed loadings and fixed zeros are not estimates.
  rows[rows$se > 0, , drop = FALSE]
}

write_set <- function(set) {
  names_of <- runs$run[runs$set == set]
  fit <- do.call(rbind, lapply(names_of, read_fit))
  stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
  parameters <- do.call(rbind, lapply(names_of, read_results))
  rownames(parameters) <- NULL
  targets <- data_file(unique(runs$example[runs$set == set]))
  content <- list(
    fit = fit[c("run", "log_likelihood", "n_parameters", "bic")],
    parameters = parameters,
    inputs = lapply(inputs[names_of], paste, collapse = "\n"),
    provenance = list(
      program = "Mplus", version = fit$version[[1L]],
      generated_by = "tests/equivalence/fixtures/make-mplus-ug-two-level.R",
      generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data = lapply(targets, \(target) {
        list(path = target, sha256 = unname(tools::sha256sum(target)))
      }),
      source = paste("Mplus", fit$version[[1L]], "(full), the posted MODEL commands of the",
                     "User's Guide examples on their posted data, ANALYSIS tightened;",
                     "inputs in `inputs`, written and run by the generating script")))
  jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                          sprintf("mplus-ug-two-level-%s.json", set)),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
invisible(lapply(sets, write_set))
