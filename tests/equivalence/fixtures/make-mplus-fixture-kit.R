# Writes fixtures/mplus-fixture-kit.json and fixtures/mplus-fixture-kit/, the
# Mplus 9.1.1 reference of test-mplus-fixture-kit.R, from the fixture kit
# equivalence/mplus-fixtures (README.md there: one file per case in cases/,
# make-kit.R writes the data and inputs, kit/run-kit.R runs Mplus into
# returned/). The six cases whose full-Mplus outputs were produced on
# 2026-12-20 are carried here as declared comparisons:
#
#   knownclass-lca    lca(known_class = ), invariant and non-invariant, g(3) c(3)
#   enumeration       enumerate_lpa() 1-5 profiles, TECH11 and TECH14
#   fmm-clark         fmm(): Clark et al. FMM-2, FMM-3, FMM-4, MLR, 2 factors
#   fmm-clark-small   its twin, 1 factor, 6 indicators, 2 classes
#   fmm-mfa           fmm(): mixtures of factor analysers CCU, UCU, UUU, ML
#   fmm-mfa-small     its twin
#
# Copied: helpers.R, the case files, the data files Mplus read (data/*.dat,
# written by make-kit.R from the case files' seeded draws) and Mplus's
# outputs of those cases (outputs/*.out and the SAVEDATA RESULTS files, which
# the enumeration case reads at eight digits). The JSON holds the kit's
# manifest and provenance rows of the inputs (checksums of each input, of its
# data file and of Mplus's output; Mplus's version; when it ran).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-mplus-fixture-kit.R

kit <- file.path("equivalence", "mplus-fixtures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/mplus-fixtures is restored" = dir.exists(kit))
cases <- c("knownclass-lca", "enumeration", "fmm-clark", "fmm-clark-small", "fmm-mfa",
           "fmm-mfa-small")
case_files <- c("11-knownclass-lca.R", "12-enumeration.R", "13-fmm-clark.R", "14-fmm-mfa.R")
target <- file.path("tests", "equivalence", "fixtures", "mplus-fixture-kit")
dir.create(file.path(target, "cases"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(target, "outputs"), showWarnings = FALSE)
dir.create(file.path(target, "data"), showWarnings = FALSE)

manifest <- utils::read.csv(file.path(kit, "kit", "MANIFEST.csv"), stringsAsFactors = FALSE)
provenance <- utils::read.csv(file.path(kit, "returned", "provenance.csv"),
                              stringsAsFactors = FALSE)
manifest <- manifest[manifest$case %in% cases, ]
runs <- merge(manifest[c("case", "model", "input", "data", "input_md5", "data_md5")],
              provenance[c("input", "input_md5", "data_md5", "status", "mplus", "run_at",
                           "output_md5")],
              by = "input", suffixes = c("", "_run"))
stopifnot("every input of the six cases ran" = nrow(runs) == nrow(manifest) &&
            all(runs$status == "ran"),
          "Mplus ran the kit's inputs and data" =
            all(runs$input_md5 == runs$input_md5_run & runs$data_md5 == runs$data_md5_run))
outputs <- sub("[.]inp$", ".out", runs$input)
saved <- sub("[.]inp$", "-results.dat", runs$input)
data_files <- unique(runs$data)
stopifnot(
  all(file.copy(file.path(kit, "returned", c(outputs, saved)),
                file.path(target, "outputs"), overwrite = TRUE)),
  all(file.copy(file.path(kit, "kit", data_files), file.path(target, "data"),
                overwrite = TRUE)),
  "the data are those Mplus read" =
    all(unname(tools::md5sum(file.path(target, "data", runs$data))) == runs$data_md5),
  all(file.copy(file.path(kit, "cases", case_files), file.path(target, "cases"),
                overwrite = TRUE)),
  file.copy(file.path(kit, "helpers.R"), target, overwrite = TRUE),
  "the outputs are those Mplus wrote" =
    all(unname(tools::md5sum(file.path(target, "outputs", outputs))) == runs$output_md5))
version <- unique(sub("^Mplus VERSION ([0-9.]+).*$", "\\1", runs$mplus))
stopifnot("one Mplus version" = length(version) == 1L)

content <- list(
  runs = runs[c("case", "model", "input", "data", "input_md5", "data_md5", "output_md5",
                "run_at")],
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-mplus-fixture-kit.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(file.path(target, "data", data_files), function(file) {
      list(path = file, sha256 = unname(tools::sha256sum(file)))
    }),
    source = paste("full Mplus", version, "(Mac), kit equivalence/mplus-fixtures",
                   "(kit/*.inp and *.dat, returned/*.out, returned/provenance.csv)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "mplus-fixture-kit.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
