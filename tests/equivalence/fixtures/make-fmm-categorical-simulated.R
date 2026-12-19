# Writes the stored Latent GOLD references of test-fmm-categorical-reference.R
# on simulated data:
#
#   data/fmm-categorical-simulated-<design>.dat
#     One dataset per design of fmr_categorical_designs()
#     (helper-factor-mixture-reference.R) that Latent GOLD fits, seed 101,
#     n = 3000, drawn in base R from the model's definition by
#     fmr_simulate_categorical(); with a header.
#   fixtures/fmm-categorical-simulated-latentgold.json
#     Latent GOLD 6.1, 100 quadrature nodes, the syntax of the kit
#     equivalence/fmm-categorical (mixture IRT, mixed Rasch, mixed families
#     with adjacent-category ordinal indicators): log likelihood (the written
#     file, full precision) and parameter count; each case stores its syntax.
#
# Latent GOLD's ordinal model is the adjacent-category one, so the
# cumulative-logit design is not run.
#
# Latent GOLD runs one case at a time on one thread, in a folder inside the
# Wine prefix.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-fmm-categorical-simulated.R
stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "helper-factor-mixture-reference.R"))
slot <- Sys.getenv("LATENTS_SLOT", "")
run <- function(command, arguments, directory) {
  old <- setwd(directory)
  on.exit(setwd(old), add = TRUE)
  if (nzchar(slot)) system2(slot, c("local", "2", shQuote(command), shQuote(arguments))) else
    system2(command, shQuote(arguments))
}
designs <- fmr_categorical_designs()[c("mixture_irt", "mixed_rasch", "mixed_adjacent")]
data_path <- function(name) {
  file.path("tests", "equivalence", "data", sprintf("fmm-categorical-simulated-%s.dat", name))
}
invisible(lapply(names(designs), function(name) {
  design <- designs[[name]]
  data <- fmr_simulate_categorical(3000L, design$parameters, design$vars, design$family,
                                   design$ordinal_model, seed = 101L)
  utils::write.table(data, data_path(name), quote = FALSE, row.names = FALSE)
}))
lg_input <- function(name, design) {
  items <- design$vars
  kind <- ifelse(design$family == "count", "poisson", "ordinal")
  equations <- switch(
    name,
    mixture_irt = c("F1 | Cluster;", sprintf("%s <- 1 | Cluster + (1) F1;", items[[1L]]),
                    sprintf("%s <- 1 | Cluster + F1 | Cluster;", items[-1L])),
    mixed_rasch = c("F1 | Cluster;", sprintf("%s <- 1 | Cluster + (1) F1;", items)),
    mixed_adjacent = sprintf("%s <- 1 | Cluster + F1;", items))
  c("//LG6.1//", "version = 6.1", "infile 'data.dat'", "", "model",
    sprintf("title '%s';", name), "options", "   maxthreads=1;", "   algorithm",
    "      tolerance=1e-012 emtolerance=1e-010 emiterations=10000 nriterations=1000;",
    "   startvalues", "      seed=20261218 sets=100 tolerance=1e-005 iterations=250;",
    "   bayes", "      categorical=0 variances=0 latent=0 poisson=0;",
    "   quadrature nodes=100;", "   missing excludeall;", "   output",
    sprintf("      parameters=first standarderrors estimatedvalues=model write='%s_write.txt';",
            name),
    "variables", sprintf("   dependent %s;", paste(items, kind, collapse = ", ")),
    "   latent", "      Cluster nominal 2, F1 continuous;", "equations", "   Cluster <- 1;",
    paste0("   ", equations), "end model")
}
wine <- Sys.getenv("WINE", file.path(Sys.getenv("HOME"),
                                     "Applications/Wine Devel.app/Contents/Resources/wine/bin/wine"))
prefix <- Sys.getenv("WINEPREFIX", file.path(Sys.getenv("HOME"), ".wine-latentgold"))
Sys.setenv(WINEPREFIX = prefix)
read <- lapply(stats::setNames(nm = names(designs)), function(name) {
  work <- file.path(prefix, "drive_c", "fmmcatsim", name)
  unlink(work, recursive = TRUE)
  dir.create(work, recursive = TRUE)
  utils::write.table(utils::read.table(data_path(name), header = TRUE),
                     file.path(work, "data.dat"), quote = FALSE, row.names = FALSE, sep = "\t")
  input <- lg_input(name, designs[[name]])
  writeLines(input, file.path(work, paste0(name, ".lgs")))
  run(wine, c("C:\\Program Files\\LatentGOLD6.1\\lg61.exe", paste0(name, ".lgs"), "/b", "/o",
              paste0(name, ".lst")), work)
  written <- file.path(work, paste0(name, "_write.txt"))
  stopifnot("Latent GOLD wrote its estimates" = file.exists(written))
  fields <- strsplit(readLines(written, warn = FALSE), ",", fixed = TRUE)
  statistics <- Filter(function(row) length(row) > 5L && identical(row[[5L]], "Statistics"),
                       fields)[[1L]]
  listing <- iconv(readLines(file.path(work, paste0(name, ".lst")), warn = FALSE),
                   "latin1", "UTF-8")
  count <- grep("Number of parameters", listing, value = TRUE)
  list(case = name, log_likelihood = as.numeric(statistics[[6L]]),
       n_parameters = as.numeric(sub(".*\\s", "", trimws(count[[1L]]))), input = input)
})
jsonlite::write_json(
  list(provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-simulated.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_path(names(designs)), function(path) {
      list(path = path, sha256 = unname(tools::sha256sum(path)))
    }),
    source = paste("Latent GOLD 6.1 under Wine, run by the generating script on data it drew",
                   "(seed 101); each case stores its syntax in `input`")),
    cases = read),
  file.path("tests", "equivalence", "fixtures", "fmm-categorical-simulated-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
