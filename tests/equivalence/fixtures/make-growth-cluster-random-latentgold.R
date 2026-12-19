# Writes fixtures/growth-cluster-random-latentgold.json, the Latent GOLD 6.1
# reference of test-growth-cluster-random.R: the two-level growth mixture with
# a random intercept of the persons (a case-level factor) and of the clusters
# (a group-level factor), fitted to tests/equivalence/data/growth-cluster-random-a.csv
# (written by make-growth-cluster-random-mplus.R: 2 classes, 40 clusters of 8).
#
# Latent GOLD integrates the two factors with a non-adaptive Gauss-Hermite
# product rule of `nodes` points a factor. The data are run with 30 and with
# 50 nodes: the difference between the two says how far the rule is from the
# integral. The syntax is written and run here (Wine); the numbers are read at
# full precision from the write file, whose Parameters line is in the order
# stated in `order`.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-growth-cluster-random-latentgold.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
wine <- file.path(Sys.getenv("HOME"), "Applications", "Wine Devel.app", "Contents", "Resources",
                  "wine", "bin", "wine")
prefix <- file.path(Sys.getenv("HOME"), ".wine-latentgold")
stopifnot("Wine and the Latent GOLD prefix are installed" = file.exists(wine) && dir.exists(prefix))
data_dir <- file.path("tests", "equivalence", "data")
work <- file.path(prefix, "drive_c", "parity-reg-growth-cluster-random")
dir.create(work, showWarnings = FALSE)

targets <- c(a = file.path(data_dir, "growth-cluster-random-a.csv"))
runs <- expand.grid(nodes = c(30L, 50L), data = names(targets), stringsAsFactors = FALSE)
runs$run <- sprintf("gcr%s%d", runs$data, runs$nodes)

syntax <- function(run, data, nodes) c(
  "//LG6.1//",
  "version = 6.1",
  sprintf("infile 'gcr%s.dat'", data),
  "",
  "model",
  sprintf("title '%s';", run),
  "options",
  "   maxthreads=1;",
  "   algorithm",
  "      tolerance=1e-012 emtolerance=1e-010 emiterations=10000 nriterations=1000;",
  "   startvalues",
  "      seed=0 sets=4 tolerance=1e-005 iterations=100;",
  "   bayes",
  "      categorical=0 variances=0 latent=0 poisson=0;",
  sprintf("   quadrature nodes=%d;", nodes),
  "   missing excludeall;",
  "   output",
  sprintf("      parameters=first standarderrors write='%s_write.txt';", run),
  "variables",
  "   groupid school;",
  "   caseid person;",
  "   dependent y continuous;",
  "   independent time numeric;",
  "   latent GF group continuous, F continuous, Class nominal 2;",
  "equations",
  "   Class <- 1;",
  "   GF;",
  "   F;",
  "   y <- 1 | Class + time | Class + (1) GF + (1) F;",
  "   y;",
  "end model")

invisible(lapply(names(targets), \(name) {
  utils::write.table(utils::read.csv(targets[[name]]), file.path(work, sprintf("gcr%s.dat", name)),
                     sep = "\t", row.names = FALSE, quote = FALSE)
}))
run_one <- function(index) {
  run <- runs$run[[index]]
  writeLines(syntax(run, runs$data[[index]], runs$nodes[[index]]),
             file.path(work, paste0(run, ".lgs")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  system2(wine, c(shQuote("C:\\Program Files\\LatentGOLD6.1\\lg61.exe"), paste0(run, ".lgs"),
                  "/b", "/o", paste0(run, ".lst")),
          env = sprintf("WINEPREFIX=%s", shQuote(prefix)), stdout = FALSE, stderr = FALSE)
  stopifnot("Latent GOLD wrote its results" = file.exists(paste0(run, "_write.txt")))
  lines <- readLines(paste0(run, "_write.txt"))
  field <- function(label) {
    line <- grep(sprintf(",%s,", label), lines, value = TRUE, fixed = TRUE)[[1L]]
    as.numeric(utils::tail(strsplit(line, ",", fixed = TRUE)[[1L]], -5L))
  }
  listing <- readLines(paste0(run, ".lst"), warn = FALSE)
  list(run = run, data = runs$data[[index]], nodes = runs$nodes[[index]],
       log_likelihood = field("Statistics")[[1L]], parameters = field("Parameters"),
       standard_errors = field("Parameters-SE"), covariance = field("(Co)variancesLatent"),
       covariance_errors = field("(Co)variancesLatent-SE"),
       n_parameters = as.numeric(sub(".*\t([0-9]+)\\s*$", "\\1",
                                     grep("Number of parameters", listing, value = TRUE,
                                          useBytes = TRUE)[[1L]])))
}
results <- lapply(seq_len(nrow(runs)), run_one)

content <- list(
  runs = results,
  order = c("class 2 logit", "chol cluster factor", "chol person factor", "class 1 intercept",
            "class 2 intercept", "class 1 time", "class 2 time", "residual variance"),
  covariance_order = c("cluster intercept variance", "person intercept variance"),
  syntax = paste(syntax("gcra50", "a", 50L), collapse = "\n"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-growth-cluster-random-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Latent GOLD 6.1 Syntax module under Wine, batch (lg61.exe <run>.lgs /b), ML",
                   "(Bayes constants 0), 4 start sets, tolerance 1e-12, a group-level and a",
                   "case-level factor at 30 and 50 quadrature nodes; syntax in `syntax`,",
                   "written and run by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-cluster-random-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
