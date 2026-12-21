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
# quadrature").
#
# Examples 10.2 and 10.3 (one dimension of integration): 200 points with
# ADAPTIVE = OFF, 40 random starts (10 final optimizations), ESTIMATOR = ML
# (standard errors from the observed information) and the default MLR
# (sandwich).
#
# Examples 10.9 and 10.10 (two dimensions): ESTIMATOR = ML from one set of
# starting values (STARTS = 0, as the posted input of 10.9 has it), which are
# latents' estimates to seven decimals: starting values only, the model is the
# posted one and Mplus is free to leave them (under its default rule it does,
# and ends at the posted estimates). Each example is run under several rules,
# to tell the rule's part of a difference from the model's:
#   gh30off, gh50off  Gauss-Hermite, 30 and 50 points a dimension, ADAPTIVE = OFF
#   s50off            the rectangular rule, 50 points a dimension, ADAPTIVE = OFF
#   a15, a30          the default (15 adaptive points) and 30 adaptive points
# `fit$reference` marks the run the test compares estimates with (gh50off);
# the others give the log likelihood and the estimates Mplus reaches under
# their rule. The derivative criterion of these runs is 1e-6: with 1e-8 the
# default-rule run of 10.10 was still iterating after 1200 iterations with the
# log likelihood unchanged in its seventh decimal (the kit keeps its console).
# In place of a replicated best log likelihood, each run must reach the best of
# the 100 random starts of the posted run (User's Guide outputs: -5919.509 and
# -11854.500, with the default integration) within 0.01.
# `parameters` has one row per printed estimate with a standard error: run,
# level, block, section, name, estimate, se, as Mplus prints them (three
# decimals). The growth runs also save Mplus's RESULTS file (eight significant
# digits): `estimate_full` and `se_full` are its values, each matched to the
# printed pair it rounds to, and `fit$log_likelihood` is its log likelihood.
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

tight <- function(derivative) {
  c("  LOGCRITERION = 1E-10; RLOGCRITERION = 1E-12; CONVERGENCE = 1E-8;",
    sprintf("  MCONVERGENCE = %s; MITERATIONS = 20000;", derivative))
}
analysis <- function(type, estimator, integration, starts, derivative) c(
  sprintf("ANALYSIS: TYPE = %s;", type),
  sprintf("  ESTIMATOR = %s; PROCESSORS = 1;", estimator),
  sprintf("  STARTS = %s;", starts),
  sprintf("  ALGORITHM = INTEGRATION; %s", integration),
  tight(derivative))
head_lines <- list(
  ex10.2 = c("TITLE: User's Guide example 10.2;", "DATA: FILE = ex10.2.dat;",
             "VARIABLE: NAMES ARE y x1 x2 w dummy clus;", "  USEVARIABLES = y-w;",
             "  CLASSES = cb(2);", "  WITHIN = x1 x2;", "  BETWEEN = cb w;", "  CLUSTER = clus;"),
  ex10.3 = c("TITLE: User's Guide example 10.3;", "DATA: FILE = ex10.3.dat;",
             "VARIABLE: NAMES ARE u1-u6 y x1 x2 w dummy clus;", "  USEVARIABLES = u1-w;",
             "  CATEGORICAL = u1-u6; CLASSES = cb(2);", "  WITHIN = x1 x2;",
             "  BETWEEN = cb w u1-u6;", "  CLUSTER = clus;"),
  ex10.9 = c("TITLE: User's Guide example 10.9, from latents' estimates;",
             "DATA: FILE IS ex10.9.dat;",
             "VARIABLE: NAMES ARE y1-y4 x w class clus;", "  USEVARIABLES = y1-y4 x w;",
             "  CLASSES = c (2);", "  WITHIN = x;", "  BETWEEN = w;", "  CLUSTER = clus;"),
  ex10.10 = c("TITLE: User's Guide example 10.10, from latents' estimates;",
              "DATA: FILE = ex10.10.dat;",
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
             "  iw ON x*1.02331032;", "  sw ON x*0.70584160;", "  c ON x*1.05827415;",
             "  [c#1*0.04135088];",
             "  y1*0.26243148 y2*0.28639999 y3*0.20693744 y4*0.31337647;",
             "  iw*0.91296461 sw*0.36582834;", "  iw WITH sw*-0.03247597;",
             "  %BETWEEN%", "  %OVERALL%", "  ib sb | y1@0 y2@1 y3@2 y4@3;", "  y1-y4@0;",
             "  ib ON w*0.50602547;", "  sb ON w*0.28542614;", "  sb@0;",
             "  ib*0.44949136;", "  c#1 ON w*1.03265552;", "  c#1*1.33296274;",
             "  %c#1%", "  [ib*-0.00988947 sb*0.50249820];",
             "  %c#2%", "  [ib*3.05705610 sb*0.99557973];"),
  ex10.10 = c("MODEL:", "  %WITHIN%", "  %OVERALL%", "  iw sw | y1@0 y2@1 y3@2 y4@3;",
              "  iw ON x*1.0131945;", "  sw ON x*0.7171760;", "  c ON x*-1.0967303;",
              "  [c#1*0.4761838];",
              "  y1*0.2600864 y2*0.2620933 y3*0.2170411 y4*0.3063627;",
              "  iw*1.0824167 sw*0.3863792;", "  iw WITH sw*-0.0360880;",
              "  %BETWEEN%", "  %OVERALL%", "  ib sb | y1@0 y2@1 y3@2 y4@3;",
              "  ib2 | y1-y4@1;", "  y1-y4@0;", "  ib ON w*0.6172296;",
              "  sb ON w*0.2827715;", "  c#1 ON w*-1.1536193;",
              "  sb@0; c#1*0.7276676;", "  ib*0.4747742;", "  ib2@0;",
              "  cb ON w*1.9813861;", "  [cb#1*-0.1743904];",
              "MODEL c:", "  %BETWEEN%", "  %c#1%", "  [ib*3.0692740 sb*0.9793766];",
              "  %c#2%", "  [ib*0.0463894 sb*0.5530335];",
              "MODEL cb:", "  %BETWEEN%", "  %cb#1%", "  [ib2@0];", "  %cb#2%",
              "  [ib2*2.0769806];"))
fixed <- "INTEGRATION = 200; ADAPTIVE = OFF;"
rules <- c(gh30off = "INTEGRATION = GAUSSHERMITE(30); ADAPTIVE = OFF;",
           gh50off = "INTEGRATION = GAUSSHERMITE(50); ADAPTIVE = OFF;",
           s50off = "INTEGRATION = STANDARD(50); ADAPTIVE = OFF;",
           a15 = "INTEGRATION = 15;", a30 = "INTEGRATION = 30;")
runs <- rbind(
  data.frame(set = "regression", example = rep(c("ex10.2", "ex10.3"), each = 2L),
             tag = c("ml", "mlr"), estimator = c("ML", "MLR"), integration = fixed,
             starts = "40 10", posted = NA_real_, derivative = "1E-8"),
  data.frame(set = "growth", example = rep(c("ex10.9", "ex10.10"), each = length(rules)),
             tag = names(rules), estimator = "ML", integration = unname(rules), starts = "0",
             posted = rep(c(-5919.509, -11854.500), each = length(rules)),
             derivative = "1E-6"))
reference_tag <- "gh50off"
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
             runs$starts[[row]], runs$derivative[[row]]),
    models[[example]],
    if (runs$set[[row]] == "growth") {
      c("OUTPUT: TECH1 TECH8;", sprintf("SAVEDATA: RESULTS ARE %s.res;", runs$run[[row]]))
    } else "OUTPUT: TECH1;")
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
# For the growth runs it must be the input this script writes, line for line.
inputs <- stats::setNames(lapply(runs$run, \(name) {
  beside <- file.path(work, paste0(name, ".inp"))
  if (!file.exists(beside)) return(inputs[[name]])
  stopifnot("the input beside a growth output is the one this script writes" =
              runs$set[[match(name, runs$run)]] != "growth" ||
              identical(readLines(beside), inputs[[name]]))
  readLines(beside)
}), runs$run)

# The log likelihood of a run's RESULTS file (eight significant digits: one
# decimal more than printed below 10000), which follows the estimates, the
# standard errors and the number of parameters; the printed one without a
# RESULTS file.
full_log_likelihood <- function(name, printed, n_parameters) {
  results <- file.path(work, paste0(name, ".res"))
  if (!file.exists(results)) return(printed)
  numbers <- scan(results, quiet = TRUE)
  stopifnot("the RESULTS file has the fit after the estimates and standard errors" =
              numbers[[2L * n_parameters + 1L]] == n_parameters &&
              abs(numbers[[2L * n_parameters + 2L]] - printed) < 5.01e-4)
  numbers[[2L * n_parameters + 2L]]
}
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
  data.frame(run = name, example = runs$example[[match(name, runs$run)]],
             integration = runs$integration[[match(name, runs$run)]],
             reference = runs$tag[[match(name, runs$run)]] == reference_tag,
             log_likelihood = full_log_likelihood(name, value("H0 Value"),
                                                  value("Number of Free Parameters")),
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
  rows <- rows[rows$se > 0, , drop = FALSE]
  results <- file.path(work, paste0(name, ".res"))
  if (!file.exists(results)) return(rows)
  # The RESULTS file: the estimates in the order of TECH1, their standard
  # errors in the same order, then the fit. A printed row is the value whose
  # estimate and standard error both round to it.
  n_parameters <- as.numeric(sub(".*\\s([0-9]+)\\s*$", "\\1",
                                 grep("Number of Free Parameters", lines, value = TRUE)[[1L]]))
  numbers <- scan(results, quiet = TRUE)
  estimates <- numbers[seq_len(n_parameters)]
  errors <- numbers[n_parameters + seq_len(n_parameters)]
  at <- vapply(seq_len(nrow(rows)), \(row) {
    hit <- which(abs(estimates - rows$estimate[[row]]) < 5.01e-4 &
                   abs(errors - rows$se[[row]]) < 5.01e-4)
    stopifnot("a printed estimate is one value of the RESULTS file" =
                length(unique(estimates[hit])) == 1L)
    hit[[1L]]
  }, integer(1))
  rows$estimate_full <- estimates[at]
  rows$se_full <- errors[at]
  rows
}

write_set <- function(set) {
  names_of <- runs$run[runs$set == set]
  fit <- do.call(rbind, lapply(names_of, read_fit))
  stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
  parameters <- do.call(rbind, lapply(names_of, read_results))
  rownames(parameters) <- NULL
  targets <- data_file(unique(runs$example[runs$set == set]))
  content <- list(
    fit = fit[c("run", if (set == "growth") c("example", "integration", "reference"),
                "log_likelihood", "n_parameters", "bic")],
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
