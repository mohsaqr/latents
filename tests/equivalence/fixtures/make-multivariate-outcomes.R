# Writes fixtures/multivariate-outcomes-mplus.json and
# fixtures/multivariate-outcomes-latentgold.json, the stored references of
# test-multivariate-outcomes.R, from the kit equivalence/multivariate-outcomes
# (Mplus 9.1.1 Demo outputs in mplus/, Latent GOLD 6.1 listings in
# latentgold/returned/), and copies the kit's data to tests/equivalence/data/.
#
# Mplus:      per model the log likelihood and free-parameter count as
#             printed, and every free parameter of MODEL RESULTS (header,
#             parameter, class, estimate and standard error, three decimals).
# Latent GOLD: per model the log likelihood and parameter count, and every
#             estimated row of the Parameters listing (section, term,
#             estimate and standard error, four decimals).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-multivariate-outcomes.R

kit <- file.path("equivalence", "multivariate-outcomes")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/multivariate-outcomes is restored" = dir.exists(kit))

data_files <- c("mvreg.csv" = "multivariate-outcomes-mvreg.csv",
                "parallel.csv" = "multivariate-outcomes-parallel.csv")
targets <- file.path("tests", "equivalence", "data", data_files)
stopifnot(file.copy(file.path(kit, "data", names(data_files)), targets, overwrite = TRUE))
ug_target <- file.path("tests", "equivalence", "data", "multivariate-outcomes-ex8.6.dat")
stopifnot(file.copy(file.path(kit, "mplus", "ex8.6.dat"), ug_target, overwrite = TRUE))
data_record <- function(paths) {
  lapply(paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
}

mplus_models <- c("mvreg-equal", "mvreg-varying", "parallel-equal", "parallel-varying",
                  "parallel-slopes-varying", "ex8.6-equal")
mplus_outputs <- stats::setNames(lapply(mplus_models, \(model) {
  MplusAutomation::readModels(file.path(kit, "mplus", paste0(model, ".out")), quiet = TRUE)
}), mplus_models)
mplus_fit <- do.call(rbind, lapply(mplus_models, \(model) {
  summaries <- mplus_outputs[[model]]$summaries
  data.frame(model = model, log_likelihood = summaries$LL,
             n_parameters = summaries$Parameters)
}))
mplus_parameters <- do.call(rbind, lapply(mplus_models, \(model) {
  rows <- mplus_outputs[[model]]$parameters$unstandardized
  # A fixed parameter is printed with a standard error of zero.
  rows <- subset(rows, se > 0)
  data.frame(model = model, header = rows$paramHeader, parameter = rows$param,
             class = rows$LatentClass, estimate = rows$est, se = rows$se)
}))
mplus_version <- unique(vapply(mplus_models, \(model) {
  lines <- readLines(file.path(kit, "mplus", paste0(model, ".out")), warn = FALSE)
  sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", lines, value = TRUE)[[1L]])
}, character(1)))
stopifnot("one Mplus version" = length(mplus_version) == 1L)
jsonlite::write_json(list(
  fit = mplus_fit, parameters = mplus_parameters,
  provenance = list(
    program = "Mplus", version = mplus_version,
    generated_by = "tests/equivalence/fixtures/make-multivariate-outcomes.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(c(targets, ug_target)),
    source = paste(
      "equivalence/multivariate-outcomes/mplus, Mplus 9.1.1 Demo, ESTIMATOR = ML,",
      "INFORMATION = OBSERVED, STARTS = 100 20, PROCESSORS = 1: mvreg-equal.out,",
      "mvreg-varying.out, parallel-equal.out, parallel-varying.out,",
      "parallel-slopes-varying.out and ex8.6-equal.out (User's Guide example 8.6 on",
      "its posted data, residual variances held equal over the occasions)"))),
  file.path("tests", "equivalence", "fixtures", "multivariate-outcomes-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")

latentgold_models <- c("mvreg-independent", "mvreg-equal", "mvreg-varying",
                       "multitrajectory")
read_listing <- function(model) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(model, ".lst")),
                     warn = FALSE, encoding = "latin1")
  lines <- iconv(lines, "latin1", "UTF-8")
  value <- function(label) {
    line <- grep(paste0("^", label, "\t"), lines, value = TRUE)[[1L]]
    as.numeric(strsplit(line, "\t")[[1L]][[2L]])
  }
  from <- grep("^Regression Parameters", lines)[[1L]]
  to <- grep("^Paired Comparisons", lines)[[1L]]
  block <- lines[seq.int(from, to - 1L)]
  section <- cumsum(block %in% c("Regression Parameters\t", "Variances\t",
                                 "Covariances / Associations\t"))
  names <- c("regression", "variance", "covariance")
  rows <- lapply(seq_along(block), \(index) {
    fields <- strsplit(block[[index]], "\t")[[1L]]
    # A parameter row: five term fields, then the estimate and its error.
    if (length(fields) < 7L) return(NULL)
    if (!all(grepl("^-?[0-9]+[.]?[0-9]*(e-?[0-9]+)?$", fields[6:7]))) return(NULL)
    numbers <- as.numeric(fields[6:7])
    data.frame(model = model, section = names[[section[[index]]]],
               term = trimws(gsub(" +", " ", paste(fields[1:5], collapse = " "))),
               estimate = numbers[[1L]], se = numbers[[2L]])
  })
  list(fit = data.frame(model = model, log_likelihood = value("Log-likelihood \\(LL\\)"),
                        n_parameters = value("Number of parameters \\(Npar\\)")),
       parameters = do.call(rbind, rows))
}
listings <- lapply(latentgold_models, read_listing)
jsonlite::write_json(list(
  fit = do.call(rbind, lapply(listings, `[[`, "fit")),
  parameters = do.call(rbind, lapply(listings, `[[`, "parameters")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-multivariate-outcomes.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(targets),
    source = paste(
      "equivalence/multivariate-outcomes/latentgold, Latent GOLD 6.1 syntax under Wine,",
      "bayes constants 0, 50 start sets, tolerance 1e-12: mvreg-independent.lst,",
      "mvreg-equal.lst, mvreg-varying.lst and multitrajectory.lst in returned/"))),
  file.path("tests", "equivalence", "fixtures", "multivariate-outcomes-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
