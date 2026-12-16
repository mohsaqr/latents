# Writes fixtures/two-level-factor-mixture-mplus.json, the stored reference of
# test-two-level-factor-mixture.R, from the Mplus 9.1.1 outputs of
# equivalence/two-level-factor-mixture (its README: the designs, the
# tolerances and the integration rules). The data are User's Guide examples
# 10.4 and 10.5.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-two-level-factor-mixture-references.R
kit <- file.path("equivalence", "two-level-factor-mixture")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(kit))
outputs <- c(ug10_4 = "ug10_4_fixed50", means10_4 = "means10_4_fixed50",
             classes10_4 = "classes10_4", ug10_5 = "ug10_5_gh30")
read_design <- function(design) {
  lines <- trimws(readLines(file.path(kit, "returned", paste0(outputs[[design]], ".out")),
                            warn = FALSE))
  value <- function(label) as.numeric(sub(".* ", "", grep(label, lines, value = TRUE)[[1L]]))
  block <- lines[(grep("^MODEL RESULTS$", lines)[[1L]] + 1L):
                   (grep("^QUALITY OF NUMERICAL RESULTS$", lines)[[1L]] - 1L)]
  # The heading each row stands under is the last one seen above it.
  carry <- function(pattern) {
    found <- grep(pattern, block)
    c(NA_character_, sub(pattern, "\\1", block[found]))[findInterval(seq_along(block), found) + 1L]
  }
  level <- carry("^(Within|Between) Level$")
  class <- carry("^(?:Latent Class (?:Pattern )?)([0-9]( [0-9])?)$|^Categorical Latent Variables$")
  section <- gsub(" +", " ", carry(
    "^(Means|Variances|Residual Variances|Intercepts|Thresholds|[A-Z0-9]+ +BY)$"))
  rows <- grep("^[A-Z0-9#$]+( +-?[0-9.]+){4}$", block)
  cells <- do.call(rbind, strsplit(block[rows], " +"))
  table <- data.frame(design = design, level = level[rows], class = class[rows],
                      section = section[rows], parameter = cells[, 1L],
                      estimate = as.numeric(cells[, 2L]), se = as.numeric(cells[, 3L]))
  # Fixed parameters have a standard error of zero.
  table <- table[table$se > 0, ]
  list(fit = data.frame(design = design, log_likelihood = value("^H0 Value"),
                        n_parameters = value("^Number of Free Parameters"),
                        # Mplus replaces ML by MLR where a class logit is random.
                        estimator = sub(".* ", "", grep("^Estimator ", lines, value = TRUE)[[1L]])),
       table = table)
}
read <- lapply(names(outputs), read_design)
rows <- do.call(rbind, lapply(read, `[[`, "table"))
targets <- file.path("tests", "equivalence", "data", "two-level-factor-mixture",
                     c("ex10.4.dat", "ex10.5.dat"))
dir.create(dirname(targets[[1L]]), showWarnings = FALSE, recursive = TRUE)
stopifnot(file.copy(file.path(kit, "kit", basename(targets)), targets, overwrite = TRUE))
jsonlite::write_json(
  list(fit = do.call(rbind, lapply(read, `[[`, "fit")), parameters = rows,
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-two-level-factor-mixture-references.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
         data = lapply(targets, function(path) {
           list(path = path, sha256 = unname(tools::sha256sum(path)))
         }),
         source = paste0("equivalence/two-level-factor-mixture, full Mplus 9.1.1, User's Guide ",
                         "examples 10.4 and 10.5, ESTIMATOR = ML, INFORMATION = OBSERVED; ",
                         paste0("returned/", outputs, ".out", collapse = ", ")))),
  file.path("tests", "equivalence", "fixtures", "two-level-factor-mixture-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
