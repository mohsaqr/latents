# Writes the stored references of test-bivariate-residuals.R from the Latent
# GOLD 6.1 listings and Mplus 9.1.1 outputs of the kit
# equivalence/bivariate-residuals (its README: the data, the inputs, the
# tolerances):
#   fixtures/bivariate-residuals-latentgold.json   the Bivariate Residuals table
#   fixtures/bivariate-residuals-mplus.json        TECH10's bivariate Pearson
#       chi-squares of the categorical pairs; RESIDUAL's estimated variances
#       and residual covariances of the continuous indicators in each class
# The data are tests/equivalence/data/se-identification/ and
# tests/equivalence/data/bivariate-residuals/ (written by the kit's make-kit.R).
#
# Run from the package root, with the kit's returned/ in place:
#   Rscript tests/equivalence/fixtures/make-bivariate-residuals-references.R [output folder]
# The output folder defaults to tests/equivalence/fixtures.

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "latentgold-listing.R"))
returned <- file.path("equivalence", "bivariate-residuals", "returned")
stopifnot("the kit's returned/ is in place" = dir.exists(returned))
arguments <- commandArgs(TRUE)
target <- if (length(arguments)) arguments[[1L]] else file.path("tests", "equivalence", "fixtures")
dir.create(target, showWarnings = FALSE, recursive = TRUE)
generated_by <- "tests/equivalence/fixtures/make-bivariate-residuals-references.R"
store <- file.path("tests", "equivalence", "data")
cases <- utils::read.csv(file.path(store, "bivariate-residuals", "cases.csv"), stringsAsFactors = FALSE)
data_path <- function(name) {
  path <- file.path(store, c("bivariate-residuals", "se-identification"), paste0(name, ".csv"))
  path[file.exists(path)][[1L]]
}
data_record <- lapply(c(vapply(unique(cases$data), data_path, character(1)),
                        file.path(store, "bivariate-residuals", "cases.csv")),
                      \(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(target, name), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}
stamp <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

# ---- Latent GOLD ---------------------------------------------------------------
latentgold <- lapply(cases$case, \(case) {
  fields <- lg_fields(file.path(returned, sprintf("latentgold-bvr_%s.lst", case)))
  list(fit = data.frame(case = case, log_likelihood = lg_number(fields, "Log-likelihood (LL)"),
                        n_parameters = lg_number(fields, "Number of parameters (Npar)"), stringsAsFactors = FALSE),
       residuals = cbind(case = case, lg_bivariate(fields), stringsAsFactors = FALSE))
})
write_fixture(list(
  fit = do.call(rbind, lapply(latentgold, `[[`, "fit")),
  residuals = do.call(rbind, lapply(latentgold, `[[`, "residuals")),
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by, generated_at = stamp(),
    data = data_record,
    source = paste("Latent GOLD 6.1 Syntax module under Wine on kit/latentgold/bvr_*.lgs of",
                   "equivalence/bivariate-residuals: ML (Bayes constants 0), tolerance 1e-12, 100 start sets,",
                   "output option `bvr`; the log likelihood, the number of parameters and the Bivariate",
                   "Residuals of the dependent variables as printed, four decimals"))),
  "bivariate-residuals-latentgold.json")

# ---- Mplus ---------------------------------------------------------------------
mplus_lines <- function(case) readLines(file.path(returned, sprintf("mplus-bvr_%s.out", case)), warn = FALSE)
last_number <- function(line) {
  fields <- strsplit(trimws(line), " +")[[1L]]
  as.numeric(fields[[length(fields)]])
}
# The rows of a lower-triangular matrix printed under the heading at `at`
# (names, a rule, then one row per variable).
lower_triangle <- function(lines, at) {
  names <- strsplit(trimws(lines[[at + 1L]]), " +")[[1L]]
  rows <- lines[at + 2L + seq_along(names)]
  values <- do.call(rbind, lapply(seq_along(names), \(i) {
    fields <- strsplit(trimws(rows[[i]]), " +")[[1L]]
    stopifnot("the row is the variable's" = identical(fields[[1L]], names[[i]]), length(fields) == i + 1L)
    c(as.numeric(fields[-1L]), rep(NA_real_, length(names) - i))
  }))
  dimnames(values) <- list(names, names)
  values
}
mplus <- lapply(cases$case, \(case) {
  lines <- mplus_lines(case)
  stopifnot("Mplus terminated normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines, fixed = TRUE)))
  fit <- data.frame(case = case, log_likelihood = last_number(grep("H0 Value", lines, value = TRUE)[[1L]]),
                    n_parameters = last_number(grep("Number of Free Parameters", lines, value = TRUE)[[1L]]),
                    stringsAsFactors = FALSE)
  pearson <- grep("^ +Bivariate Pearson Chi-Square", lines)
  headers <- grep("^     [A-Z][A-Z0-9_]* +[A-Z][A-Z0-9_]* *$", lines)
  tables <- if (length(pearson)) do.call(rbind, lapply(pearson, \(at) {
    pair <- strsplit(trimws(lines[[max(headers[headers < at])]]), " +")[[1L]]
    data.frame(case = case, indicator_1 = tolower(pair[[1L]]), indicator_2 = tolower(pair[[2L]]),
               pearson = last_number(lines[[at]]), stringsAsFactors = FALSE)
  }))
  class_at <- grep("ESTIMATED MODEL AND RESIDUALS \\(OBSERVED - ESTIMATED\\) FOR CLASS", lines)
  classes <- if (length(class_at)) lapply(seq_along(class_at), \(index) {
    end <- if (index < length(class_at)) class_at[[index + 1L]] else length(lines)
    within <- function(heading) {
      at <- grep(heading, lines, fixed = TRUE)
      at[at > class_at[[index]] & at < end][[1L]]
    }
    means_at <- within("Model Estimated Means")
    names <- tolower(strsplit(trimws(lines[[means_at + 1L]]), " +")[[1L]])
    means <- as.numeric(strsplit(trimws(lines[[means_at + 3L]]), " +")[[1L]])
    estimated <- lower_triangle(lines, within("Model Estimated Covariances"))
    residual <- lower_triangle(lines, within("Residuals for Covariances"))
    pairs <- utils::combn(length(names), 2L)
    list(moments = data.frame(case = case, class = index, indicator = names, mean = means,
                              variance = diag(estimated), residual_variance = diag(residual),
                              stringsAsFactors = FALSE, row.names = NULL),
         residuals = data.frame(case = case, class = index, indicator_1 = names[pairs[1L, ]],
                                indicator_2 = names[pairs[2L, ]],
                                covariance = estimated[cbind(pairs[2L, ], pairs[1L, ])],
                                residual_covariance = residual[cbind(pairs[2L, ], pairs[1L, ])],
                                stringsAsFactors = FALSE))
  })
  list(fit = fit, tables = tables, moments = do.call(rbind, lapply(classes, `[[`, "moments")),
       residuals = do.call(rbind, lapply(classes, `[[`, "residuals")))
})
version <- sub("^Mplus VERSION ([0-9.]+).*$", "\\1", grep("^Mplus VERSION", mplus_lines(cases$case[[1L]]), value = TRUE)[[1L]])
write_fixture(list(
  fit = do.call(rbind, lapply(mplus, `[[`, "fit")),
  pearson = do.call(rbind, lapply(mplus, `[[`, "tables")),
  moments = do.call(rbind, lapply(mplus, `[[`, "moments")),
  residuals = do.call(rbind, lapply(mplus, `[[`, "residuals")),
  provenance = list(
    program = "Mplus", version = version, generated_by = generated_by, generated_at = stamp(), data = data_record,
    source = paste("Mplus run on kit/mplus/bvr_*.inp of equivalence/bivariate-residuals: TYPE = MIXTURE,",
                   "ESTIMATOR = ML, STARTS = 400 100. TECH10: the bivariate Pearson chi-square of every pair of",
                   "categorical indicators. RESIDUAL: in each class the estimated means and variances of the",
                   "continuous indicators and the residuals (observed - estimated) of their variances and",
                   "covariances. As printed, three decimals; variable names in lower case"))),
  "bivariate-residuals-mplus.json")
cat("fixtures written to", target, "\n")
