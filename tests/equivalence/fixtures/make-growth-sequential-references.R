# Writes fixtures/growth-sequential-mplus.json, the stored reference of
# test-growth-sequential.R, from the Mplus 9.1.1 outputs of
# equivalence/growth-sequential (its README: the designs and the tolerances).
# The data are User's Guide example 8.7.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-growth-sequential-references.R
kit <- file.path("equivalence", "growth-sequential")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(kit))
designs <- c("ug8_7", "nocross")
read_design <- function(design) {
  lines <- trimws(readLines(file.path(kit, "returned", paste0(design, ".out")), warn = FALSE))
  value <- function(label) as.numeric(sub(".* ", "", grep(label, lines, value = TRUE)[[1L]]))
  block <- lines[(grep("^MODEL RESULTS$", lines)[[1L]] + 1L):
                   (grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]] - 1L)]
  # The heading each row stands under is the last one seen above it.
  carry <- function(pattern) {
    found <- grep(pattern, block)
    c(NA_character_, sub(pattern, "\\1", block[found]))[findInterval(seq_along(block), found) + 1L]
  }
  class <- carry("^Latent Class (C[0-9]#[0-9])$")
  section <- gsub(" +", " ", carry(
    "^(Means|Variances|Residual Variances|Intercepts|[A-Z0-9]+ +\\||[A-Z0-9]+ +WITH|C[0-9]#[0-9] +ON)$"))
  rows <- grep("^[A-Z0-9#]+( +-?[0-9.]+){4}$", block)
  cells <- do.call(rbind, strsplit(block[rows], " +"))
  table <- data.frame(design = design, class = class[rows], section = section[rows],
                      parameter = cells[, 1L], estimate = as.numeric(cells[, 2L]),
                      se = as.numeric(cells[, 3L]))
  # Fixed parameters have a standard error of zero.
  table <- table[table$se > 0, ]
  latent <- startsWith(table$parameter, "C")
  table$class[latent] <- NA
  list(fit = data.frame(design = design, log_likelihood = value("^H0 Value"),
                        n_parameters = value("^Number of Free Parameters")), table = table)
}
read <- lapply(designs, read_design)
rows <- do.call(rbind, lapply(read, `[[`, "table"))
# The single residual variance of a process in `nocross` is printed four times.
stopifnot("every free parameter was read" =
            identical(as.vector(table(factor(rows$design, designs))), c(33L, 23L + 6L)))
target <- file.path("tests", "equivalence", "data", "growth-sequential", "ex8.7.dat")
dir.create(dirname(target), showWarnings = FALSE, recursive = TRUE)
stopifnot(file.copy(file.path(kit, "kit", "ex8.7.dat"), target, overwrite = TRUE))
jsonlite::write_json(
  list(fit = do.call(rbind, lapply(read, `[[`, "fit")), parameters = rows,
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-growth-sequential-references.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
         data = list(list(path = target, sha256 = unname(tools::sha256sum(target)))),
         source = paste("equivalence/growth-sequential, full Mplus 9.1.1, User's Guide example",
                        "8.7, ESTIMATOR = ML, INFORMATION = OBSERVED; returned/ug8_7.out,",
                        "nocross.out"))),
  file.path("tests", "equivalence", "fixtures", "growth-sequential-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
