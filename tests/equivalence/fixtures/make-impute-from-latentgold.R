# Writes fixtures/impute-from-latentgold.json, the stored reference of
# test-impute-from.R, from the Latent GOLD 6.1 runs of the kit
# equivalence/impute-from/ (its README.md), and copies the kit's data to
# tests/equivalence/data/impute-from-<case>.dat.
#
# Per case Latent GOLD wrote 200 completed data sets drawn from the ML
# estimates (`outfile ... imputation=200 em seed=101`, <case>-em.txt) and 200
# with the parameters of a nonparametric bootstrap refit (`imputation=200
# seed=202`, <case>-boot.txt). The fixture holds the statistics of
# tests/equivalence/helper-impute-from.R of both sets, not the data sets:
#
#   cases       case, classes, categorical and continuous indicators (comma
#               separated), log likelihood and free parameters of the
#               imputation model, m
#   statistics  case, mode ("em" or "boot"), statistic, its mean and standard
#               deviation over the m data sets, m
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-impute-from-latentgold.R

kit <- file.path("equivalence", "impute-from", "latentgold")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/impute-from/latentgold is there" = dir.exists(kit))
source(file.path("tests", "equivalence", "helper-impute-from.R"))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")

designs <- list(
  i1 = list(classes = 2L, categorical = paste0("u", 1:5), continuous = character()),
  i2 = list(classes = 3L, categorical = paste0("u", 1:6), continuous = character()),
  i3 = list(classes = 3L, categorical = character(), continuous = paste0("y", 1:4)),
  i4 = list(classes = 2L, categorical = c("u1", "u2", "u3"), continuous = c("y1", "y2")),
  r1 = list(classes = 2L, categorical = character(), continuous = c("ozone", "solar", "wind", "temp")),
  r2 = list(classes = 3L, categorical = c("moralg", "caresg", "knowg", "leadg", "dishong", "intelg",
                                           "moralb", "caresb", "knowb", "leadb", "dishonb", "intelb"),
            continuous = character()))
designs <- designs[file.exists(file.path(kit, paste0(names(designs), "-boot.txt")))]
data_files <- file.path(data_dir, paste0("impute-from-", names(designs), ".dat"))
invisible(file.copy(file.path(kit, paste0(names(designs), ".dat")), data_files, overwrite = TRUE))

read_one <- function(case) {
  design <- designs[[case]]
  vars <- c(design$categorical, design$continuous)
  data <- utils::read.delim(file.path(kit, paste0(case, ".dat")), na.strings = ".")
  stopifnot("the kit data has the design's indicators" = setequal(names(data), vars))
  # Latent GOLD writes the indicators in the order of its syntax: the
  # categorical ones, then the continuous ones.
  data <- data[vars]
  lines <- iconv(readLines(file.path(kit, paste0(case, "-em.lst")), warn = FALSE), "latin1", "UTF-8")
  fields <- strsplit(lines, "\t", fixed = TRUE)
  statistic <- function(label) as.numeric(fields[[grep(paste0("^", label), lines)[[1L]]]][[2L]])
  statistics <- do.call(rbind, lapply(c("em", "boot"), function(mode) {
    # Latent GOLD stacks the completed data sets, the rows in the order of the
    # data, with the data set's number in a last column.
    stacked <- utils::read.delim(file.path(kit, sprintf("%s-%s.txt", case, mode)), header = FALSE, skip = 1L)
    stopifnot("indicators and the imputation number" = ncol(stacked) == length(vars) + 1L,
              "no missing value is left" = !anyNA(stacked))
    names(stacked) <- c(vars, "imputation")
    sets <- unname(split(stacked[vars], stacked$imputation))
    observed <- !is.na(as.matrix(data))
    stopifnot("every data set has the rows of the data" = all(vapply(sets, nrow, integer(1)) == nrow(data)),
              "observed values are unchanged in every data set" = all(vapply(sets, function(set) {
                isTRUE(all.equal(as.matrix(set)[observed], as.matrix(data)[observed], tolerance = 1e-6,
                                 check.attributes = FALSE))
              }, logical(1))))
    cbind(case = case, mode = mode, impute_statistics(sets, data, design$categorical, design$continuous),
          stringsAsFactors = FALSE)
  }))
  list(case = data.frame(case = case, classes = design$classes,
                         categorical = paste(design$categorical, collapse = ","),
                         continuous = paste(design$continuous, collapse = ","),
                         log_likelihood = statistic("Log-likelihood \\(LL\\)"),
                         n_parameters = statistic("Number of parameters \\(Npar\\)"),
                         m = statistics$m[[1L]], stringsAsFactors = FALSE),
       statistics = statistics)
}

all_cases <- lapply(names(designs), read_one)
fixture <- list(
  cases = do.call(rbind, lapply(all_cases, `[[`, "case")),
  statistics = do.call(rbind, lapply(all_cases, `[[`, "statistics")),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-impute-from-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("equivalence/impute-from/latentgold/*-{em,boot}.txt: Latent GOLD 6.1 syntax,",
                   "outfile imputation=200 (em: from the ML estimates, seed 101; otherwise",
                   "nonparametric bootstrap, seed 202), 100 start sets, tolerance 1e-12,",
                   "Bayes constants 0, missing includeall")))
jsonlite::write_json(fixture, file.path(fixture_dir, "impute-from-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
