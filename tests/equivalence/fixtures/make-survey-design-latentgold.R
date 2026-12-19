# Writes fixtures/survey-design-latentgold.json, the Latent GOLD reference of
# test-survey-design-programs.R, from the two datasets of the Mplus kit
# (tests/equivalence/data/strata-clustered.csv and strata-rows.csv, written
# by make-survey-design-mplus.R). The syntax is written and run here (Latent
# GOLD 6.1 under Wine, batch) and the write= files are read (full doubles).
#
# The four cases of test-survey-design.R, as Latent GOLD's survey options:
#   s01  stratumid stratum; psuid cluster;                 2 classes
#   s02  s01 with samplingweight w rescale; populationsize npsu;
#   s03  stratumid stratum; populationsize npop; (rows)    2 classes
#   s04  the design of s02, one class
# `npsu` is the number of clusters of a stratum divided by its sampling
# fraction `sf` (20, 40 and 80), written to the data file here. Profile
# models with a variance of each class and indicator (`y | Cluster`), Bayes
# constants 0, 50 start sets. With a stratum or a primary sampling unit
# Latent GOLD's standard errors are the linearization (sandwich) ones.
#
#   cases   case, data, n_profiles, id, weights, fpc: the arguments of lpa()
#           and multilpa() that fit the same model
#   fit     case, log_likelihood
#   values  case, parameter (mean, variance, probability), class (Latent
#           GOLD's), indicator, estimate, standard_error
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-survey-design-latentgold.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
wine <- Sys.getenv("WINE", path.expand("~/Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
prefix <- Sys.getenv("WINEPREFIX", path.expand("~/.wine-latentgold"))
stopifnot("Wine is installed" = file.exists(wine), "the Latent GOLD prefix exists" = dir.exists(prefix))
data_dir <- file.path("tests", "equivalence", "data")
# Latent GOLD reads and writes inside the prefix's drive C.
work <- file.path(prefix, "drive_c", "latents-fixtures", "survey-design")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
indicators <- c("y1", "y2", "y3")

sources <- c(clustered = file.path(data_dir, "strata-clustered.csv"),
             rows = file.path(data_dir, "strata-rows.csv"))
clustered <- utils::read.csv(sources[["clustered"]])
rows <- utils::read.csv(sources[["rows"]])
clusters_per_stratum <- tapply(clustered$cluster, clustered$stratum, \(cluster) length(unique(cluster)))
clustered$npsu <- as.vector(clusters_per_stratum[as.character(clustered$stratum)]) / clustered$sf
clustered$id <- seq_len(nrow(clustered))
utils::write.table(clustered, file.path(work, "clustered.dat"), sep = "\t", quote = FALSE,
                   row.names = FALSE)
utils::write.table(rows, file.path(work, "rows.dat"), sep = "\t", quote = FALSE, row.names = FALSE)

cases <- data.frame(
  case = c("s01", "s02", "s03", "s04"),
  data = c("strata-clustered.csv", "strata-clustered.csv", "strata-rows.csv", "strata-clustered.csv"),
  n_profiles = c(2L, 2L, 2L, 1L), id = c("cluster", "cluster", NA, "cluster"),
  weights = c(NA, "w", NA, "w"), fpc = c(NA, "sf", "npop", "sf"))
design <- list(
  s01 = c("   stratumid stratum;", "   psuid cluster;"),
  s02 = c("   stratumid stratum;", "   psuid cluster;", "   samplingweight w rescale;",
          "   populationsize npsu;"),
  s03 = c("   stratumid stratum;", "   populationsize npop;"),
  s04 = c("   stratumid stratum;", "   psuid cluster;", "   samplingweight w rescale;",
          "   populationsize npsu;"))
syntax <- function(row) {
  case <- cases$case[[row]]
  c("//LG6.1//", "version = 6.1",
    sprintf("infile '%s'", if (is.na(cases$id[[row]])) "rows.dat" else "clustered.dat"), "", "model",
    sprintf("title '%s';", case), "options", "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-012 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues", "      seed=1 sets=50 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing excludeall;", "   output",
    sprintf("      parameters=first standarderrors profile write='%s_write.txt';", case),
    "variables", "   caseid id;", design[[case]],
    sprintf("   dependent %s;", paste(sprintf("%s continuous", indicators), collapse = ", ")),
    sprintf("   latent Cluster nominal %d;", cases$n_profiles[[row]]),
    "equations", "   Cluster <- 1;", sprintf("   %s <- 1 + Cluster;", indicators),
    sprintf("   %s | Cluster;", indicators), "end model")
}
inputs <- stats::setNames(lapply(seq_len(nrow(cases)), syntax), cases$case)

run <- function(case) {
  writeLines(inputs[[case]], file.path(work, paste0(case, ".lgs")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(case, c(".lst", "_write.txt")))
  system2(wine, c(shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), paste0(case, ".lgs"), "/b",
                  "/o", paste0(case, ".lst")),
          stdout = FALSE, stderr = FALSE, env = sprintf("WINEPREFIX=%s", shQuote(prefix)))
  stopifnot("Latent GOLD wrote its results" = file.exists(paste0(case, "_write.txt")))
  readLines(paste0(case, "_write.txt"), warn = FALSE)
}
# One line of the write= file: the numbers after its five leading fields.
write_line <- function(lines, name) {
  line <- grep(sprintf(",%s,", name), lines, fixed = TRUE, value = TRUE)[[1L]]
  as.numeric(strsplit(line, ",")[[1L]][-(1:5)])
}
# `Profile`: the class sizes, then per indicator the class means (then the
# overall means). `Parameters` ends with the variances, per indicator the
# classes'. The -SE lines have the same layout.
read_case <- function(row) {
  case <- cases$case[[row]]
  n_classes <- cases$n_profiles[[row]]
  lines <- run(case)
  classes <- seq_len(n_classes)
  n_cells <- n_classes * length(indicators)
  profile <- write_line(lines, "Profile")
  profile_errors <- write_line(lines, "Profile-SE")
  parameters <- write_line(lines, "Parameters")
  parameter_errors <- write_line(lines, "Parameters-SE")
  cell <- \(parameter, estimate, error) data.frame(
    case = case, parameter = parameter, class = rep(classes, times = length(indicators)),
    indicator = rep(indicators, each = n_classes), estimate = estimate, standard_error = error)
  values <- rbind(
    cell("mean", profile[n_classes + seq_len(n_cells)], profile_errors[n_classes + seq_len(n_cells)]),
    cell("variance", utils::tail(parameters, n_cells), utils::tail(parameter_errors, n_cells)),
    if (n_classes > 1L) data.frame(case = case, parameter = "probability", class = classes,
                                   indicator = NA_character_, estimate = profile[classes],
                                   standard_error = profile_errors[classes]))
  list(values = values,
       fit = data.frame(case = case, log_likelihood = write_line(lines, "Statistics")[[1L]]))
}
results <- lapply(seq_len(nrow(cases)), read_case)
bind <- function(part) {
  table <- do.call(rbind, lapply(results, `[[`, part))
  rownames(table) <- NULL
  table
}

content <- list(
  cases = cases, fit = bind("fit"), values = bind("values"),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-survey-design-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(sources), \(source) {
      list(path = source, sha256 = unname(tools::sha256sum(source)))
    }),
    source = paste("Latent GOLD 6.1 under Wine, batch (lg61.exe <case>.lgs /b), profile models with",
                   "the survey options stratumid, psuid, samplingweight (rescale) and populationsize;",
                   "Bayes constants 0, 50 start sets; values from the write= files at full precision;",
                   "inputs in `inputs`, written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "survey-design-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
