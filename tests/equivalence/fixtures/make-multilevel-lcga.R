# Writes fixtures/multilevel-lcga-mplus.json and
# fixtures/multilevel-lcga-latentgold.json, the stored references of
# test-multilevel-lcga.R, from the kit equivalence/multilevel-lcga, and copies
# the kit's data to tests/equivalence/data/multilevel-lcga-*.csv.
#
# Mplus 9.1.1 Demo (TYPE = TWOLEVEL MIXTURE, MLR): per run the log likelihood
#   and the number of free parameters as printed, the integration stated in
#   the output, and every free parameter of MODEL RESULTS (level, class,
#   header, name, estimate and standard error, three decimals). `ex1011` is
#   User's Guide example 10.11 as posted (15 adaptive points); the `_gh40`
#   runs use INTEGRATION = GAUSSHERMITE(40) and tight convergence criteria.
# Latent GOLD 6.1 (Syntax, a group-level continuous factor on the classes of
#   cases with replications, Newton-Raphson to 1e-12, 15 and 50 Gauss-Hermite
#   nodes): per run the log likelihood and parameter count and every
#   estimated row of the Regression Parameters and Variances listings (the
#   term as printed, estimate and standard error, four decimals).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-multilevel-lcga.R

kit <- file.path("equivalence", "multilevel-lcga")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/multilevel-lcga is restored" = dir.exists(kit))
sets <- c("ex1011", "bin", "gau")
data_paths <- file.path("tests", "equivalence", "data", sprintf("multilevel-lcga-%s.csv", sets))
stopifnot(all(file.copy(file.path(kit, "data", paste0(sets, ".csv")), data_paths,
                        overwrite = TRUE)))
data_record <- lapply(data_paths, \(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
})
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

# --- Mplus ------------------------------------------------------------------
mplus_runs <- data.frame(run = c("ex1011", "ex1011_gh40", "bin_gh40", "gau_gh40"),
                         data = c("ex1011", "ex1011", "bin", "gau"))
read_mplus <- function(run) {
  path <- file.path(kit, "mplus", paste0(run, ".out"))
  model <- MplusAutomation::readModels(path, what = c("summaries", "parameters"), quiet = TRUE)
  stopifnot("the Mplus run ended normally" = !is.null(model$summaries$LL))
  lines <- readLines(path, warn = FALSE)
  field <- function(pattern) {
    trimws(sub(pattern, "", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  rows <- subset(model$parameters$unstandardized, se > 0)
  list(log_likelihood = model$summaries$LL,
       n_parameters = as.integer(model$summaries$Parameters),
       integration_type = field("^ +Type +"),
       integration_points = as.integer(field("^ +Number of integration points +")),
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", lines, value = TRUE)[[1L]]),
       parameters = data.frame(run = run, level = rows$BetweenWithin, class = rows$LatentClass,
                               header = rows$paramHeader, name = as.character(rows$param),
                               estimate = rows$est, se = rows$se))
}
mplus_read <- lapply(mplus_runs$run, read_mplus)
mplus_runs$log_likelihood <- vapply(mplus_read, \(run) run$log_likelihood, numeric(1))
mplus_runs$n_parameters <- vapply(mplus_read, \(run) run$n_parameters, integer(1))
mplus_runs$integration_type <- vapply(mplus_read, \(run) run$integration_type, character(1))
mplus_runs$integration_points <- vapply(mplus_read, \(run) run$integration_points, integer(1))
version <- unique(vapply(mplus_read, \(run) run$version, character(1)))
stopifnot("one Mplus version" = length(version) == 1L)
jsonlite::write_json(list(
  runs = mplus_runs,
  parameters = do.call(rbind, lapply(mplus_read, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-multilevel-lcga.R", generated_at = stamp,
    data = data_record,
    source = paste(
      "equivalence/multilevel-lcga/mplus, Mplus 9.1.1 Demo, TYPE = TWOLEVEL MIXTURE,",
      "MLR, STARTS = 40 10, PROCESSORS = 1: ex1011.out (User's Guide example 10.11",
      "as posted, on its posted data), ex1011_gh40.out, bin_gh40.out and gau_gh40.out",
      "(INTEGRATION = GAUSSHERMITE(40), MCONVERGENCE = 1e-4, LOGCRITERION = 1e-8) on",
      "the posted data and the kit's simulated data (make-kit.R)"))),
  file.path("tests", "equivalence", "fixtures", "multilevel-lcga-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")

# --- Latent GOLD ------------------------------------------------------------
listings <- file.path(kit, "latentgold", "returned")
latentgold_runs <- data.frame(
  run = c("ex1011_n15", "ex1011_n50", "bin_n15", "bin_n50", "gau_n15", "gau_n50"),
  data = rep(sets, each = 2L), nodes = rep(c(15L, 50L), 3L))
read_listing <- function(run) {
  lines <- iconv(readLines(file.path(listings, paste0(run, ".lst")), warn = FALSE,
                           encoding = "latin1"), "latin1", "UTF-8")
  value <- function(label) {
    line <- grep(paste0("^", label, "\t"), lines, value = TRUE)[[1L]]
    as.numeric(strsplit(line, "\t")[[1L]][[2L]])
  }
  block <- lines[seq.int(grep("^Regression Parameters", lines)[[1L]],
                         grep("^Variances / Covariances continuous latent", lines)[[1L]] - 1L)]
  rows <- lapply(block, \(line) {
    fields <- strsplit(line, "\t")[[1L]]
    if (length(fields) < 7L) return(NULL)
    if (!all(grepl("^-?[0-9]+[.]?[0-9]*(e-?[0-9]+)?$", fields[6:7]))) return(NULL)
    data.frame(run = run, term = trimws(gsub(" +", " ", paste(fields[1:5], collapse = " "))),
               estimate = as.numeric(fields[[6L]]), se = as.numeric(fields[[7L]]))
  })
  list(log_likelihood = value("Log-likelihood \\(LL\\)"),
       n_parameters = as.integer(value("Number of parameters \\(Npar\\)")),
       parameters = do.call(rbind, rows))
}
latentgold_read <- lapply(latentgold_runs$run, read_listing)
latentgold_runs$log_likelihood <- vapply(latentgold_read, \(run) run$log_likelihood, numeric(1))
latentgold_runs$n_parameters <- vapply(latentgold_read, \(run) run$n_parameters, integer(1))
jsonlite::write_json(list(
  runs = latentgold_runs,
  parameters = do.call(rbind, lapply(latentgold_read, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-multilevel-lcga.R", generated_at = stamp,
    data = data_record,
    source = paste(
      "equivalence/multilevel-lcga/latentgold, Latent GOLD 6.1 syntax under Wine,",
      "bayes constants 0, tolerance 1e-12, standard errors from the Hessian, the",
      "group-level factor integrated by Gauss-Hermite quadrature with the number of",
      "nodes in each file's name:",
      paste(paste0(latentgold_runs$run, ".lst"), collapse = ", "), "in returned/"))),
  file.path("tests", "equivalence", "fixtures", "multilevel-lcga-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
