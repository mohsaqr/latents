# Writes fixtures/sample-sizes-mplus.json: the number of observations and of
# clusters that Mplus 9.1.1 prints for the runs of two kits, the stored
# reference of the nobs() comparisons in test-growth-sequential.R and
# test-two-level-factor-mixture.R. The other numbers of the same outputs are in
# fixtures/growth-sequential-mplus.json and two-level-factor-mixture-mplus.json.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-sample-sizes-mplus.R
runs <- list("growth-sequential" = c("ug8_7", "nocross"),
             "two-level-factor-mixture" = c("ug10_4", "means10_4", "classes10_4", "ug10_5"))
data_files <- c(file.path("tests", "equivalence", "data", "growth-sequential", "ex8.7.dat"),
                file.path("tests", "equivalence", "data", "two-level-factor-mixture",
                          c("ex10.4.dat", "ex10.5.dat")))
stopifnot("run from the package root, with equivalence/ restored" =
            all(dir.exists(file.path("equivalence", names(runs)))),
          "the data files of the two kits are in tests/equivalence/data" =
            all(file.exists(data_files)))
read_run <- function(kit, design) {
  lines <- trimws(readLines(file.path("equivalence", kit, "returned", paste0(design, ".out")),
                            warn = FALSE))
  value <- function(label) {
    found <- grep(label, lines, value = TRUE)
    if (length(found) == 0L) NA_integer_ else as.integer(sub(".* ", "", found[[1L]]))
  }
  data.frame(kit = kit, design = design, n_observations = value("^Number of observations"),
             n_clusters = value("^Number of clusters"))
}
sizes <- do.call(rbind, lapply(names(runs), \(kit) {
  do.call(rbind, lapply(runs[[kit]], \(design) read_run(kit, design)))
}))
stopifnot("every run states its number of observations" = !anyNA(sizes$n_observations))
jsonlite::write_json(
  list(sizes = sizes,
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-sample-sizes-mplus.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
         data = lapply(data_files, \(path) {
           list(path = path, sha256 = unname(tools::sha256sum(path)))
         }),
         source = paste("equivalence/growth-sequential and equivalence/two-level-factor-mixture,",
                        "full Mplus 9.1.1: 'Number of observations' and 'Number of clusters'",
                        "of returned/<design>.out"))),
  file.path("tests", "equivalence", "fixtures", "sample-sizes-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
