# Writes the stored reference of test-fmm-skew-t.R from the Mplus runs kept in
# equivalence/fmm-skew-t/ (make-data.R, make-inputs.sh and run.sh there):
# two-class, one-factor mixtures of four continuous indicators under
# DISTRIBUTION = TDISTRIBUTION, SKEWNORMAL and SKEWT, Mplus 9.1.1 (Demo), STARTS =
# 80 20 with convergence criteria of 1e-8 and tighter.
#
#   fixtures/fmm-skew-t-mplus.json   for every case: the fmm() arguments of the
#       same model, the log likelihood and the number of free parameters, how
#       many of the 20 final-stage starts reached the best log likelihood, and
#       every free parameter with its estimate and standard error (eight
#       significant digits, SAVEDATA: RESULTS) at its place in TECH1: the
#       matrix (NU, LAMBDA, THETA, ALPHA, PSI, SKEW, DF, ALPHA(C), GAMMA(C)), the
#       class, the row and the column.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-skew-t.R [KIT]
# (KIT: the kit's folder, equivalence/fmm-skew-t by default).

args <- commandArgs(trailingOnly = TRUE)
kit <- if (length(args) >= 1L) args[[1L]] else file.path("equivalence", "fmm-skew-t")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit is there" = dir.exists(file.path(kit, "mplus")))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

# The cases: the data set and the fmm() call that states Mplus's model.
cases <- list(
  "c1-st-fmm2e-factor" = list(
    data = "a", vcov_type = "observed",
    model = "Mplus's default factor mixture (FMM-2E), skew-t, skew of the factor, df per class",
    arguments = list(intercepts = "equal", distribution = "skew_t")),
  "c2-st-ccu-residual" = list(
    data = "d", vcov_type = "observed",
    model = "mixture of factor analysers CCU, skew-t, skews of the residuals, one df",
    arguments = list(distribution = "skew_t", skew = "indicators", df = "equal")),
  "c3-sn-fmm2-factor" = list(
    data = "b", vcov_type = "observed",
    model = "FMM-2 (factor variances differ), skew-normal, skew of the factor",
    arguments = list(intercepts = "equal", factor_variances = "varying",
                     distribution = "skew_normal")),
  "c4-t-uuu" = list(
    data = "c", vcov_type = "observed",
    model = "mixture of factor analysers UUU (loadings and residual variances differ), t, df per class",
    arguments = list(loadings = "varying", variance_model = "varying", distribution = "t")),
  "c5-st-cuu-factor" = list(
    data = "g", vcov_type = "observed",
    model = "mixture of factor analysers CUU, skew-t, skew of the factor, one df",
    arguments = list(variance_model = "varying", distribution = "skew_t", df = "equal")),
  "c6-sn-ccu-residual-covariate" = list(
    data = "e", vcov_type = "observed",
    model = "mixture of factor analysers CCU, skew-normal residuals, a covariate of the class",
    arguments = list(distribution = "skew_normal", skew = "indicators",
                     profile_covariates = "x")),
  "c7-t-fmm2e-missing" = list(
    data = "f", vcov_type = "observed",
    model = "Mplus's default factor mixture (FMM-2E), t, 12% of the values missing",
    arguments = list(intercepts = "equal", distribution = "t", missing = "fiml")),
  "c8-st-fmm3-fixed-df" = list(
    data = "g", vcov_type = "observed",
    model = "FMM-3 (intercepts and factor variances differ), skew-t, skew of the factor, df fixed at 6",
    arguments = list(intercepts = "varying", factor_variances = "varying",
                     distribution = "skew_t", df = 6)),
  "c9-st-ccu-residual-mlr" = list(
    data = "d", vcov_type = "robust",
    model = "c2 with the sandwich errors of ESTIMATOR = MLR",
    arguments = list(distribution = "skew_t", skew = "indicators", df = "equal")),
  "c10-st-fmm2e-factor-apart" = list(
    data = "g", vcov_type = "observed",
    model = "c1 on a data set whose classes are apart",
    arguments = list(intercepts = "equal", distribution = "skew_t")))

# Where each free parameter sits: TECH1's PARAMETER SPECIFICATION, one record
# per cell with a parameter number.
read_specification <- function(lines) {
  from <- grep("PARAMETER SPECIFICATION FOR LATENT CLASS 1", lines, fixed = TRUE)[[1L]]
  to <- grep("STARTING VALUES FOR LATENT CLASS 1", lines, fixed = TRUE)[[1L]]
  lines <- lines[from:(to - 1L)]
  records <- list()
  class <- NA_integer_
  at <- 1L
  matrix_name <- "^\\s+(NU|LAMBDA|THETA|ALPHA|BETA|PSI|ALPHA\\(C\\)|GAMMA\\(C\\))\\s*$"
  while (at <= length(lines)) {
    line <- lines[[at]]
    if (grepl("FOR LATENT CLASS [0-9]+", line)) {
      class <- as.integer(sub("^.*FOR LATENT CLASS ([0-9]+).*$", "\\1", line))
    }
    if (grepl("LATENT CLASS REGRESSION MODEL PART", line, fixed = TRUE)) class <- NA_integer_
    name <- if (grepl(matrix_name, line)) trimws(line) else
      if (grepl("^\\s+SKEW AND DF PARAMETERS FOR LATENT CLASS", line)) "SKEW"
    if (is.null(name)) {
      at <- at + 1L
      next
    }
    columns <- strsplit(trimws(lines[[at + 1L]]), "\\s+")[[1L]]
    # TDISTRIBUTION prints the number of DF under the title, with no column name.
    if (identical(name, "SKEW") && length(columns) == 1L && grepl("^[0-9]+$", columns)) {
      records[[length(records) + 1L]] <- data.frame(
        matrix = "DF", class = class, row = "", col = "DF", number = as.integer(columns),
        stringsAsFactors = FALSE)
      at <- at + 2L
      next
    }
    at <- at + 3L
    while (at <= length(lines) && nzchar(trimws(lines[[at]]))) {
      tokens <- strsplit(trimws(lines[[at]]), "\\s+")[[1L]]
      labelled <- !grepl("^[0-9]+$", tokens[[1L]])
      numbers <- as.integer(if (labelled) tokens[-1L] else tokens)
      records[[length(records) + 1L]] <- data.frame(
        matrix = if (identical(name, "SKEW") && identical(columns, "DF")) "DF" else name,
        class = class, row = if (labelled) tokens[[1L]] else "",
        col = columns[seq_along(numbers)], number = numbers, stringsAsFactors = FALSE)
      at <- at + 1L
    }
  }
  found <- do.call(rbind, records)
  found[found$number > 0L, ]
}

read_case <- function(name) {
  case <- cases[[name]]
  out <- readLines(file.path(kit, "mplus", paste0(name, ".out")))
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", out)))
  cells <- read_specification(out)
  n_free <- max(cells$number)
  saved <- scan(file.path(kit, "mplus", paste0(name, "-results.dat")), quiet = TRUE)
  # MLR saves an eighth statistic, the scaling correction factor, after the
  # log likelihood.
  stopifnot("the saved results hold the estimates, the errors and seven or eight statistics" =
              length(saved) - 2L * n_free == (if (identical(case$vcov_type, "robust")) 8L else 7L),
            saved[[2L * n_free + 1L]] == n_free)
  stopifnot("TECH1 places every free parameter" = setequal(cells$number, seq_len(n_free)))
  cells$estimate <- saved[cells$number]
  cells$se <- saved[n_free + cells$number]
  # The final-stage log likelihoods, best first.
  starts <- grep("^\\s+-?[0-9]+\\.[0-9]+\\s+([0-9]+|unperturbed)\\s+[0-9]+\\s*$", out, value = TRUE)
  finals <- as.numeric(vapply(strsplit(trimws(starts), "\\s+"), `[[`, character(1), 1L))
  list(case = name, model = case$model, data = sprintf("data/fmm-skew-t-%s.csv", case$data),
       arguments = case$arguments, vcov_type = case$vcov_type,
       log_likelihood = saved[[2L * n_free + 2L]], n_parameters = n_free,
       final_starts = length(finals),
       replicated = sum(abs(finals - max(finals)) <= 0.0015),
       warnings = trimws(grep("WARNING|NOT |FIXED", out[seq_len(grep("^MODEL FIT INFORMATION",
                                                                     out)[[1L]])], value = TRUE)),
       parameters = cells)
}

done <- names(cases)[file.exists(file.path(kit, "mplus", paste0(names(cases), "-results.dat")))]
stopifnot("some case has run" = length(done) > 0L)
content <- lapply(stats::setNames(nm = done), read_case)
inputs <- lapply(sort(unique(vapply(content, `[[`, character(1), "data"))), function(path) {
  file <- file.path("tests", "equivalence", path)
  list(path = file, sha256 = unname(tools::sha256sum(file)))
})
fixture <- list(
  program = "Mplus", version = "9.1.1 (Demo)",
  generated_by = "tests/equivalence/fixtures/make-fmm-skew-t.R",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
  source = paste("equivalence/fmm-skew-t/mplus/<case>.inp, .out and -results.dat (make-inputs.sh,",
                 "run.sh); the log likelihood, estimates and standard errors have eight",
                 "significant digits"),
  cases = content)
jsonlite::write_json(fixture, file.path(fixture_dir, "fmm-skew-t-mplus.json"), auto_unbox = TRUE,
                     digits = NA, pretty = TRUE, na = "null")
cat(sprintf("%s: %d cases (%s)\n", file.path(fixture_dir, "fmm-skew-t-mplus.json"), length(done),
            paste(done, collapse = ", ")))
