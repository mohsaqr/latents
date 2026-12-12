# Writes the stored references of test-fmm-rotation.R from the factor-rotation
# kit (equivalence/factor-rotation/, 2026-12-12; see its README.md), and copies
# their data files to tests/equivalence/data/:
#
#   fixtures/fmm-rotation-mplus.json          Mplus 9.1.1 Demo, ESEM with one
#       class (f1-f2 BY y1-y6 (*1)) under each rotation: loadings, factor
#       correlation, their standard errors and the STDYX loadings, at the
#       eight digits of SAVEDATA: RESULTS (mplus/esem-*.res)
#   fixtures/fmm-rotation-mplus-mixture.json  Mplus 9.1.1 Demo, TYPE = MIXTURE
#       EFA 2 2 with two classes: the printed output, three decimals
#       (mplus/mixefa-*.out)
#   fixtures/fmm-rotation-mplus-ug.json       Mplus User's Guide example 4.4
#       (Mplus 8.8), as posted: the two-factor solution, three decimals
#       (mplus-ug/ex4.4.out)
#   fixtures/fmm-rotation-latentgold.json     Latent GOLD 6.1, `rotation`
#       option: loadings, factor correlations and default (expected
#       information) standard errors of the write= files
#       (latentgold/returned/*_write.txt)
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-fmm-rotation.R

kit <- file.path("equivalence", "factor-rotation")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/factor-rotation is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

copy_data <- function(from, to) {
  target <- file.path(data_dir, to)
  stopifnot(file.copy(from, target, overwrite = TRUE))
  list(path = target, sha256 = unname(tools::sha256sum(target)))
}
inputs <- list(
  one = copy_data(file.path(kit, "data", "rot-one.csv"), "fmm-rotation-one.csv"),
  two = copy_data(file.path(kit, "data", "rot-two.csv"), "fmm-rotation-two.csv"),
  ex4.4 = copy_data(file.path(kit, "mplus-ug", "ex4.4.dat"), "fmm-ex4.4.dat"))

stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
provenance <- function(program, version, data, source) {
  list(program = program, version = version,
       generated_by = "tests/equivalence/fixtures/make-fmm-rotation.R",
       generated_at = stamp, data = unname(data), source = source)
}
write_fixture <- function(content, name) {
  jsonlite::write_json(content, file.path(fixture_dir, name), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE, na = "null")
}
indicators <- paste0("y", seq_len(6L))
factors <- paste0("factor_", seq_len(2L))

# --- Mplus ESEM, one class ---------------------------------------------------
# RESULTS holds 25 estimates (6 intercepts, 12 loadings by indicator, 6
# residual variances, the factor covariance), their 25 errors, the 25 STDYX
# estimates and their errors, then the fit (the log likelihood second).
esem_cases <- sub("[.]res$", "", list.files(file.path(kit, "mplus"), "^esem-.*[.]res$"))
esem_rows <- do.call(rbind, lapply(esem_cases, function(case) {
  values <- scan(file.path(kit, "mplus", paste0(case, ".res")), quiet = TRUE)
  # 117 values under ML; MLR adds its three scaling corrections after the
  # log likelihoods.
  stopifnot("a RESULTS file of 117 or 120 values" = length(values) %in% c(117L, 120L))
  part <- function(block) values[(block - 1L) * 25L + seq_len(25L)]
  rbind(
    data.frame(case = case, quantity = "loading",
               indicator = rep(indicators, each = 2L), factor = rep(factors, times = 6L),
               estimate = part(1L)[7:18], standard_error = part(2L)[7:18],
               standardized = part(3L)[7:18], standardized_error = part(4L)[7:18]),
    data.frame(case = case, quantity = "factor_correlation", indicator = NA, factor = NA,
               estimate = part(1L)[25L], standard_error = part(2L)[25L],
               standardized = part(3L)[25L], standardized_error = part(4L)[25L]),
    data.frame(case = case, quantity = "log_likelihood", indicator = NA, factor = NA,
               estimate = values[102L], standard_error = NA, standardized = NA,
               standardized_error = NA))
}))
write_fixture(list(
  results = esem_rows,
  provenance = provenance("Mplus", "9.1.1 Demo", inputs["one"], paste(
    "equivalence/factor-rotation/mplus/esem-*.inp run by run-all.sh; SAVEDATA:",
    "RESULTS, eight significant digits"))), "fmm-rotation-mplus.json")

# --- Mplus EFA output, by class ----------------------------------------------
# The numbers under a block title: rows that start with `label`, stars dropped.
block_rows <- function(lines, title, label) {
  plain <- trimws(sub(" [(][*] significant at 5% level[)]", "", lines))
  at <- which(plain == title)
  stopifnot("the block is printed once" = length(at) == 1L)
  rest <- lines[seq(at + 1L, length(lines))]
  blank <- which(!nzchar(trimws(rest)))
  # The block ends at the first blank line after its first data row.
  first <- grep(label, rest)[1L]
  body <- rest[seq(first, min(blank[blank > first]) - 1L)]
  lapply(strsplit(trimws(gsub("[*]", "", body)), " +"), function(fields) as.numeric(fields[-1L]))
}
unique_block <- function(lines, title) {
  # Printed five to a line under repeated titles: every numeric line that
  # follows a line of dashes within three lines of a title.
  at <- which(trimws(lines) == title)
  unlist(lapply(at, function(index) {
    as.numeric(strsplit(trimws(lines[index + 3L]), " +")[[1L]])
  }))
}
efa_classes <- function(path, rotation) {
  lines <- readLines(path, warn = FALSE)
  two <- grep("^EXPLORATORY FACTOR ANALYSIS WITH 2 FACTOR", lines)[1L]
  lines <- lines[seq(two, length(lines))]
  starts <- grep("MINIMUM ROTATION FUNCTION VALUE", lines)
  ends <- c(starts[-1L] - 1L, length(lines))
  likelihood <- as.numeric(sub(".*H0 Value +", "", grep("H0 Value", lines, value = TRUE)[1L]))
  parameters <- as.integer(sub(".*Parameters +", "",
                               grep("Number of Free Parameters", lines, value = TRUE)[1L]))
  oblique <- any(grepl(sprintf("%s FACTOR CORRELATIONS", rotation), lines, fixed = TRUE))
  rows <- do.call(rbind, lapply(seq_along(starts), function(class) {
    chunk <- lines[seq(starts[class], ends[class])]
    n_items <- length(block_rows(chunk, sprintf("%s ROTATED LOADINGS", rotation), "^ +Y[0-9]"))
    names <- paste0("y", seq_len(n_items))
    matrix_of <- function(title) {
      do.call(rbind, block_rows(chunk, title, "^ +Y[0-9]"))
    }
    loadings <- matrix_of(sprintf("%s ROTATED LOADINGS", rotation))
    errors <- matrix_of(sprintf("S.E. %s ROTATED LOADINGS", rotation))
    correlation <- function(title) {
      if (!oblique) return(NA_real_)
      # A row is its number and then decimals; the header has numbers only.
      block_rows(chunk, title, "^ +[0-9]+ +-?[0-9]*[.][0-9]")[[2L]][1L]
    }
    rbind(
      data.frame(class = class, quantity = "loading", indicator = rep(names, times = 2L),
                 factor = rep(factors, each = n_items), estimate = as.vector(loadings),
                 standard_error = as.vector(errors)),
      data.frame(class = class, quantity = "factor_correlation", indicator = NA, factor = NA,
                 estimate = correlation(sprintf("%s FACTOR CORRELATIONS", rotation)),
                 standard_error = correlation(sprintf("S.E. %s FACTOR CORRELATIONS", rotation))),
      data.frame(class = class, quantity = "unique_variance", indicator = names, factor = NA,
                 estimate = unique_block(chunk, "ESTIMATED RESIDUAL VARIANCES"),
                 standard_error = unique_block(chunk, "S.E. ESTIMATED RESIDUAL VARIANCES")),
      data.frame(class = class, quantity = "mean", indicator = names, factor = NA,
                 estimate = unique_block(chunk, "ESTIMATED MEANS"), standard_error = NA),
      data.frame(class = class, quantity = "rotation_criterion", indicator = NA, factor = NA,
                 estimate = as.numeric(sub(".*VALUE +", "", chunk[1L])), standard_error = NA))
  }))
  list(rows = rows, log_likelihood = likelihood, n_parameters = parameters)
}
mixture_cases <- c("mixefa-geomin" = "GEOMIN", "mixefa-oblimin" = "OBLIMIN",
                   "mixefa-geomin-orth" = "GEOMIN")
mixture <- lapply(names(mixture_cases), function(case) {
  efa_classes(file.path(kit, "mplus", paste0(case, ".out")), mixture_cases[[case]])
})
write_fixture(list(
  results = do.call(rbind, unname(Map(function(case, found) cbind(case = case, found$rows),
                                      names(mixture_cases), mixture))),
  fit = data.frame(case = names(mixture_cases),
                   log_likelihood = vapply(mixture, `[[`, numeric(1), "log_likelihood"),
                   n_parameters = vapply(mixture, `[[`, integer(1), "n_parameters")),
  provenance = provenance("Mplus", "9.1.1 Demo", inputs["two"], paste(
    "equivalence/factor-rotation/mplus/mixefa-*.inp run by run-all.sh; the printed",
    "output (MLR, correlation metric), three decimals"))), "fmm-rotation-mplus-mixture.json")

ug <- efa_classes(file.path(kit, "mplus-ug", "ex4.4.out"), "GEOMIN")
write_fixture(list(
  results = ug$rows,
  fit = data.frame(log_likelihood = ug$log_likelihood, n_parameters = ug$n_parameters,
                   bic = 44101.083, scaling_correction = 1.0048),
  provenance = provenance("Mplus", "8.8", inputs["ex4.4"], paste(
    "Mplus User's Guide example 4.4, input, data and output as posted at",
    "statmodel.com/usersguide/chap4 (equivalence/factor-rotation/mplus-ug/); the",
    "two-factor solution (MLR, correlation metric), three decimals"))),
  "fmm-rotation-mplus-ug.json")

# --- Latent GOLD -------------------------------------------------------------
written <- function(case, section) {
  lines <- readLines(file.path(kit, "latentgold", "returned", paste0(case, "_write.txt")))
  line <- lines[grepl(sprintf(",%s,", section), lines, fixed = TRUE)][1L]
  as.numeric(strsplit(line, ",", fixed = TRUE)[[1L]][-seq_len(5L)])
}
lg_block <- function(case, class, estimate, error, oblique) {
  rbind(
    data.frame(case = case, class = class, quantity = "loading",
               indicator = rep(indicators, times = 2L), factor = rep(factors, each = 6L),
               estimate = estimate[seq_len(12L)], standard_error = error[seq_len(12L)]),
    if (oblique) data.frame(case = case, class = class, quantity = "factor_correlation",
                            indicator = NA, factor = NA, estimate = estimate[13L],
                            standard_error = error[13L]))
}
# One class: 6 intercepts, 6 unique variances, the loadings on F1 and on F2,
# then the factor covariance when the model has one.
lg_one <- c("lg-one-geomin" = TRUE, "lg-one-oblimin" = TRUE, "lg-one-varimax" = FALSE,
            "lg-one-geomin-orth" = FALSE)
lg_one_rows <- do.call(rbind, lapply(names(lg_one), function(case) {
  estimate <- written(case, "Parameters")
  error <- written(case, "Parameters-SE")
  stopifnot("the parameter count of the model" = length(estimate) == 24L + lg_one[[case]])
  rbind(lg_block(case, 1L, estimate[-seq_len(12L)], error[-seq_len(12L)], lg_one[[case]]),
        data.frame(case = case, class = 1L, quantity = "log_likelihood", indicator = NA,
                   factor = NA, estimate = written(case, "Statistics")[1L],
                   standard_error = NA))
}))
# Two classes: the class logit, 12 intercepts by class within indicator, then
# per class 6 unique variances, 12 loadings and the factor covariance.
lg_two_rows <- do.call(rbind, lapply(c("lg-two-geomin", "lg-two-oblimin"), function(case) {
  estimate <- written(case, "Parameters")
  error <- written(case, "Parameters-SE")
  stopifnot("the parameter count of the model" = length(estimate) == 51L)
  per_class <- function(values, class) values[13L + (class - 1L) * 19L + 6L + seq_len(13L)]
  rbind(
    do.call(rbind, lapply(1:2, function(class) {
      rbind(lg_block(case, class, per_class(estimate, class), per_class(error, class), TRUE),
            data.frame(case = case, class = class, quantity = "mean_y1", indicator = "y1",
                       factor = NA, estimate = estimate[1L + class], standard_error = NA))
    })),
    data.frame(case = case, class = NA, quantity = "log_likelihood", indicator = NA,
               factor = NA, estimate = written(case, "Statistics")[1L], standard_error = NA))
}))
write_fixture(list(
  results = rbind(lg_one_rows, lg_two_rows),
  provenance = provenance("Latent GOLD", "6.1", inputs[c("one", "two")], paste(
    "equivalence/factor-rotation/latentgold/*.lgs run under Wine by run.sh; the",
    "write= files, full precision; default (\"standard\") standard errors"))),
  "fmm-rotation-latentgold.json")
