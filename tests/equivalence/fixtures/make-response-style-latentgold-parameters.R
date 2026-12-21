# Writes fixtures/response-style-latentgold-parameters.json, a stored
# reference of test-response-style.R: every coefficient of Latent GOLD 6.1's
# response-style model (`~ers`, `~mrs`) on the three datasets of that test,
# and the posterior probability of every (Cluster, Style) cell for every unit.
# The listings and classification files are those of the kit
# equivalence/response-style-latentgold (its README).
#
# Latent GOLD's coding (`parameters=first`): q_j(k) <- 1 is the intercept of
# category k (0 for the first), q_j <- Cluster(c) the location of class c (0
# for the first class) multiplying the category score, q_j <- Style(2) the
# style effect, Cluster(c) <- 1 and Style(2) <- 1 the logits against the
# first class.
#
# Run from the package root, with the kit's returned/ in place:
#   Rscript tests/equivalence/fixtures/make-response-style-latentgold-parameters.R [output folder]

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "latentgold-listing.R"))
returned <- file.path("equivalence", "response-style-latentgold", "returned")
stopifnot("the kit's returned/ is in place" = dir.exists(returned))
arguments <- commandArgs(TRUE)
target <- if (length(arguments)) arguments[[1L]] else file.path("tests", "equivalence", "fixtures")
dir.create(target, showWarnings = FALSE, recursive = TRUE)
names <- c("r1", "r2", "r3")
data_path <- file.path("tests", "equivalence", "data", sprintf("response-style-%s.dat", names))
runs <- lapply(names, \(name) {
  fields <- lg_fields(file.path(returned, sprintf("latentgold-%s.lst", name)))
  section <- lg_section(fields, "Parameters")
  rows <- Filter(\(row) length(row) >= 5L && row[[2L]] == "<-" && is_number(row[[4L]]), section)
  coefficients <- do.call(rbind, lapply(rows, \(row) {
    data.frame(data = name, term = row[[1L]], on = row[[3L]], estimate = as.numeric(row[[4L]]),
               stringsAsFactors = FALSE)
  }))
  classification <- utils::read.delim(file.path(returned, sprintf("latentgold-%s-classification.txt", name)),
                                      check.names = FALSE)
  joint <- grep("^joint0_", names(classification), value = TRUE)
  cells <- do.call(rbind, strsplit(sub("^joint0_", "", joint), "_", fixed = TRUE))
  posteriors <- data.frame(data = name, row = rep(classification$id, times = length(joint)),
                           class = rep(as.integer(cells[, 1L]), each = nrow(classification)),
                           style = rep(as.integer(cells[, 2L]), each = nrow(classification)),
                           posterior = unlist(classification[joint], use.names = FALSE), stringsAsFactors = FALSE)
  list(fit = data.frame(data = name, log_likelihood = lg_number(fields, "Log-likelihood (LL)"),
                        n_parameters = lg_number(fields, "Number of parameters (Npar)"), stringsAsFactors = FALSE),
       coefficients = coefficients, posteriors = posteriors)
})
jsonlite::write_json(list(
  fit = do.call(rbind, lapply(runs, `[[`, "fit")),
  coefficients = do.call(rbind, lapply(runs, `[[`, "coefficients")),
  # By column (one array per column): 17800 rows.
  posteriors = as.list(do.call(rbind, lapply(runs, `[[`, "posteriors"))),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-response-style-latentgold-parameters.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_path, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("Latent GOLD 6.1 Syntax module under Wine on kit/r*.lgs of equivalence/response-style-latentgold:",
                   "ordinal dependents, a nominal Cluster and a nominal Style with one ~ers or ~mrs parameter",
                   "for all items; ML (Bayes constants 0), tolerance 1e-12, 100 start sets. The coefficients of",
                   "the Parameters output as printed (four decimals) and the joint posterior probabilities of",
                   "`outfile ... classification` (six significant digits)"))),
  file.path(target, "response-style-latentgold-parameters.json"), auto_unbox = TRUE, digits = NA, na = "null")
cat("fixture written to", target, "\n")
