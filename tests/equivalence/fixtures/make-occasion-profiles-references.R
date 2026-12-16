# Writes fixtures/occasion-profiles-mplus.json, the stored reference of
# test-occasion-profiles.R, and the designs' data, from the Mplus 9.1.1
# outputs of equivalence/lta-occasion-profiles (its README: the designs and
# the tolerances).
#   fit         log likelihood and parameter count
#   measurement means, variances and thresholds by class variable and class
#   logits      the multinomial logits of the class variables
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-occasion-profiles-references.R
kit <- file.path("equivalence", "lta-occasion-profiles")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(kit))
designs <- c("a", "b", "c")
read_design <- function(design) {
  lines <- trimws(readLines(file.path(kit, "returned", paste0(design, ".out")), warn = FALSE))
  value <- function(label) as.numeric(sub(".* ", "", grep(label, lines, value = TRUE)[[1L]]))
  block <- lines[(grep("^MODEL RESULTS$", lines)[[1L]] + 1L):
                   (grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]] - 1L)]
  # The heading each row stands under is the last one seen above it.
  carry <- function(pattern) {
    found <- grep(pattern, block)
    at <- findInterval(seq_along(block), found)
    c(NA_character_, sub(pattern, "\\1", block[found]))[at + 1L]
  }
  class <- carry("^Latent Class (C[0-9]#[0-9])$")
  section <- carry("^(Means|Variances|Thresholds|C[0-9]#[0-9] +ON)$")
  latent <- seq_along(block) > grep("^Categorical Latent Variables$", block)[[1L]]
  rows <- grep("^[A-Z0-9#$]+( +-?[0-9.]+){4}$", block)
  cells <- do.call(rbind, strsplit(block[rows], " +"))
  table <- data.frame(design = design, class = class[rows], section = section[rows],
                      parameter = cells[, 1L], estimate = as.numeric(cells[, 2L]),
                      se = as.numeric(cells[, 3L]), latent = latent[rows])
  list(fit = data.frame(design = design, log_likelihood = value("^H0 Value"),
                        n_parameters = value("^Number of Free Parameters")), table = table)
}
read <- lapply(designs, read_design)
rows <- do.call(rbind, lapply(read, `[[`, "table"))
stopifnot("every free parameter was read" = identical(
  as.integer(table(rows$design)),
  as.integer(vapply(read, \(one) one$fit$n_parameters, 1))))
targets <- file.path("tests", "equivalence", "data", "occasion-profiles", paste0(designs, ".dat"))
dir.create(dirname(targets[[1L]]), showWarnings = FALSE, recursive = TRUE)
stopifnot(file.copy(file.path(kit, "kit", paste0(designs, ".dat")), targets, overwrite = TRUE))
jsonlite::write_json(
  list(fit = do.call(rbind, lapply(read, `[[`, "fit")),
       measurement = subset(rows, !latent, select = -latent),
       logits = subset(rows, latent, select = c(design, section, parameter, estimate, se)),
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-occasion-profiles-references.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
         data = lapply(targets, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
         source = paste("equivalence/lta-occasion-profiles, full Mplus 9.1.1, ESTIMATOR = ML,",
                        "INFORMATION = OBSERVED; returned/a.out, b.out, c.out"))),
  file.path("tests", "equivalence", "fixtures", "occasion-profiles-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
