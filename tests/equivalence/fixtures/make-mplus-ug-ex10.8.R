# Writes the Mplus reference of User's Guide example 10.8 for
# test-mplus-ug-two-level-growth.R (fixtures/mplus-ug-ex10.8.json).
#
# The data are the posted file of the example (statmodel.com, Mplus User's
# Guide, chapter 10), kept unchanged in tests/equivalence/data/mplus-ug-ex10.8.dat.
# The output read here is that of the posted input run unchanged by Mplus
# 9.1.1 (TYPE = TWOLEVEL MIXTURE RANDOM, MLR, STARTS = 100 25, the default
# integration: 15 points in each of two dimensions); it prints the numbers of
# the User's Guide's own output. The output is kept with the verification
# material (repository equivalence, mplus-ug-fixtures/listings/ex10.8.out) and
# in the kit (equivalence/ug-two-level-growth/ex10.8.out).
#
# `parameters` has one row per printed estimate with a standard error: level,
# block, section, name, estimate, se, as Mplus prints them (three decimals).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-mplus-ug-ex10.8.R [ex10.8.out]

arguments <- commandArgs(trailingOnly = TRUE)
output <- if (length(arguments)) arguments[[1L]] else "equivalence/ug-two-level-growth/ex10.8.out"
lines <- readLines(output, warn = FALSE)
number_after <- function(pattern) {
  line <- grep(pattern, lines, value = TRUE)[[1L]]
  as.numeric(utils::tail(strsplit(trimws(line), "\\s+")[[1L]], 1L))
}
results <- lines[seq(grep("^MODEL RESULTS", lines)[[1L]] + 1L,
                     grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]] - 1L)]
level <- block <- section <- NA_character_
rows <- list()
for (line in results) { # each line sets the place or is a printed estimate
  text <- trimws(line)
  fields <- strsplit(text, "\\s+")[[1L]]
  if (!nzchar(text) || grepl("^(Two-Tailed|Estimate)", text)) next
  if (grepl("Level$", text)) {
    level <- text
  } else if (grepl("^(Latent Class|Categorical Latent)", text)) {
    block <- text
  } else if (length(fields) == 5L && !anyNA(suppressWarnings(as.numeric(fields[-1L])))) {
    rows[[length(rows) + 1L]] <- data.frame(
      level = level, block = block, section = section, name = fields[[1L]],
      estimate = as.numeric(fields[[2L]]), se = as.numeric(fields[[3L]]))
  } else {
    section <- gsub("\\s+", " ", sub("\\s*\\|$", " |", text))
  }
}
parameters <- do.call(rbind, rows)
parameters <- parameters[parameters$se > 0, ]
rownames(parameters) <- NULL
data_file <- "tests/equivalence/data/mplus-ug-ex10.8.dat"
content <- list(
  fit = list(log_likelihood = number_after("H0 Value"),
             n_parameters = number_after("Number of Free Parameters"),
             aic = number_after("Akaike \\(AIC\\)"), bic = number_after("Bayesian \\(BIC\\)"),
             integration_points = number_after("Number of integration points"),
             integration_dimensions = number_after("Dimensions of numerical integration")),
  parameters = parameters,
  provenance = list(
    program = "Mplus", version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1", lines[[1L]]),
    generated_by = "tests/equivalence/fixtures/make-mplus-ug-ex10.8.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = data_file, sha256 = unname(tools::sha256sum(data_file)))),
    source = paste("Mplus 9.1.1, the posted input of User's Guide example 10.8 on its posted",
                   "data, run unchanged (MLR, the default integration); numbers as printed")))
jsonlite::write_json(content, "tests/equivalence/fixtures/mplus-ug-ex10.8.json",
                     auto_unbox = TRUE, digits = NA, pretty = TRUE)
