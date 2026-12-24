# Writes fixtures/fmm-bounds-mplus.json from the kit equivalence/fmm-bounds/mplus
# (gitignored): inputs, listings and SAVEDATA: RESULTS files (eight digits) of
# Mplus 9.1.1 for factor mixtures with a parameter at the edge of its range.
#
# Cases, each with ESTIMATOR = ML and (`-robust`) MLR:
#   threshold      five binary items, two classes, one factor: a class gives
#                  every member the same answer to u3; Mplus fixes its
#                  threshold and says so
#   count-zero     four counts, c1 zero throughout a class; Mplus fixes the
#                  intercept
#   heywood-fixed  five continuous indicators, two classes: the unique variance
#                  of y1 fixed at 0.000001 (free, Mplus lets it go to -0.131:
#                  heywood.inp)
#   middle         an ordinal item (cumulative) whose middle answer nobody in a
#                  class gives, and four binary items: its two thresholds
#                  meet, with one standard error
# The parameters are in the order of TECH1: by class, the loadings and the
# places (intercepts or thresholds) and unique variances, then the logit of
# class 1.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-bounds-mplus.R
kit <- file.path("equivalence", "fmm-bounds", "mplus")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Mplus runs are present" = dir.exists(kit))
layouts <- list(
  "threshold" = c(paste0("loading.u", 1:5), paste0("place.1.u", 1:5), paste0("place.2.u", 1:5),
                  "logit.1"),
  "count-zero" = c(paste0("place.1.c", 1:4), paste0("loading.c", 1:4), paste0("place.2.c", 1:4),
                   "logit.1"),
  "heywood-fixed" = c(paste0("place.1.y", 1:5), paste0("loading.y", 1:5),
                      paste0("unique.y", 2:5), paste0("place.2.y", 1:5), "logit.1"),
  "middle" = c("loading.o", paste0("loading.u", 1:4), paste0("place.1.", c("o.1", "o.2", paste0("u", 1:4))),
               paste0("place.2.", c("o.1", "o.2", paste0("u", 1:4))), "logit.1"))
read_case <- function(name) {
  layout <- layouts[[name]]
  one <- function(file) {
    values <- scan(file.path(kit, paste0(file, ".res")), quiet = TRUE)
    p <- length(layout)
    listing <- readLines(file.path(kit, paste0(file, ".out")))
    stopifnot("the file has the layout's parameters" = values[2L * p + 1L] == p,
              "Mplus ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", listing)))
    list(estimates = as.list(stats::setNames(values[seq_len(p)], layout)),
         standard_errors = as.list(stats::setNames(values[p + seq_len(p)], layout)),
         log_likelihood = values[2L * p + 2L])
  }
  list(n_parameters = length(layout), ml = one(name), mlr = one(paste0(name, "-robust")))
}
data_paths <- file.path("tests", "equivalence", "data",
                        sprintf("fmm-bounds-%s.csv", c("threshold", "count-zero", "heywood", "middle")))
jsonlite::write_json(list(
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-fmm-bounds-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_paths, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = "equivalence/fmm-bounds/mplus/<case>.inp, .out and .res"),
  cases = lapply(stats::setNames(nm = names(layouts)), read_case)),
  file.path("tests", "equivalence", "fixtures", "fmm-bounds-mplus.json"),
  digits = NA, auto_unbox = TRUE, pretty = TRUE)
