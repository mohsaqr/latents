# Writes fixtures/indicator-families-latentgold.json, the stored Latent GOLD
# reference of test-indicator-families.R, from the Latent GOLD 6.1 listings
# of equivalence/latentgold-indicator-families (README.md there: the cases,
# Latent GOLD's form of each family, the tolerances declared before running,
# and the parameter-by-parameter comparison in comparison.csv), and copies
# each case's data to tests/equivalence/data/latentgold-indicator-families/.
#
#   fit  case, Latent GOLD's log likelihood and number of parameters, the
#        latents arguments of the case (as JSON)
#
# Case g06 is left out: Latent GOLD's solution there is degenerate (the
# kit's README, Findings); g06b is its well-posed form.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-indicator-families-latentgold.R

kit <- file.path("equivalence", "latentgold-indicator-families")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the Latent GOLD kit is restored" = dir.exists(file.path(kit, "returned")))
cases <- readRDS(file.path(kit, "kit", "cases.rds"))
names_kept <- setdiff(names(cases), "g06")
value_of <- function(lines, label) {
  hit <- grep(label, lines, fixed = TRUE, value = TRUE)
  stopifnot("the listing has the label" = length(hit) >= 1L)
  as.numeric(strsplit(hit[[1L]], "\t", fixed = TRUE)[[1L]][2L])
}
target_dir <- file.path("tests", "equivalence", "data", "latentgold-indicator-families")
dir.create(target_dir, showWarnings = FALSE, recursive = TRUE)
fit <- do.call(rbind, lapply(names_kept, function(name) {
  lines <- iconv(readLines(file.path(kit, "returned", paste0(name, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  stopifnot(file.copy(file.path(kit, "kit", paste0(name, ".dat")),
                      file.path(target_dir, paste0(name, ".dat")), overwrite = TRUE))
  data.frame(case = name, log_likelihood = value_of(lines, "Log-likelihood (LL)"),
             n_parameters = value_of(lines, "Number of parameters (Npar)"),
             # A named argument (censoring by indicator) is kept as an object.
             arguments = as.character(jsonlite::toJSON(
               lapply(cases[[name]]$latents, \(v) if (is.null(names(v))) v else as.list(v)),
               auto_unbox = TRUE)))
}))
targets <- file.path(target_dir, paste0(names_kept, ".dat"))
content <- list(
  fit = fit,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-indicator-families-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("equivalence/latentgold-indicator-families, Latent GOLD 6.1 Syntax module under",
                   "Wine: pure ML (Bayes constants 0), tolerance 1e-12, 50 start sets;",
                   "returned/<case>.lst")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "indicator-families-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
