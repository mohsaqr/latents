# Writes fixtures/discrete-survival-growth-mplus.json, the Mplus 9.1.1 reference
# of test-discrete-survival-growth.R, from the outputs of the kit
# equivalence/discrete-survival-growth (make-data.R, data/*.dat and *.csv,
# mplus/*.inp and *.out; mplus/run-all.sh runs them), and copies the kit's
# data to tests/equivalence/data/discrete-survival-growth-*.csv.
#
# The model is that of Mplus User's Guide example 8.16, discrete-time survival
# predicted by growth trajectory classes (the posted data file of the example
# is not available, so the data are simulated: make-data.R):
#
#   ex8.16a          the input as posted (MLR, Mplus's default starts and
#                    convergence), on data a
#   dtsaml, dtsamlr  the same model at tight convergence, ML and MLR, data a
#   dtsbml, dtsbmlr  data b (other trajectories, lower hazards, more censoring)
#   dtscml, dtscmlr  three classes, data c
#   dtsdml, dtsdmlr  a covariate of the hazard (u1-u4 ON x (1)), data d
#
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate: run, block ("Latent Class 1", "Categorical Latent
# Variables"), section ("Means", "Thresholds", "Variances", "S WITH",
# "Residual Variances", "U1 ON"), name, estimate, se.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-discrete-survival-growth-mplus.R

kit <- file.path("equivalence", "discrete-survival-growth")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/discrete-survival-growth is restored" = dir.exists(kit))

read_results <- function(run) {
  lines <- readLines(file.path(kit, "mplus", paste0(run, ".out")))
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", lines)[[1L]]
  body <- lines[seq(from + 1L, to - 1L)]
  body <- body[nzchar(trimws(body))]
  numeric_row <- grepl("^\\s+\\S+\\s+-?[0-9.]+\\s+[0-9.]+\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", body)
  block_row <- grepl("^(Latent Class|Categorical Latent)", body)
  header_row <- !numeric_row & !block_row & !grepl("Two-Tailed|Estimate", body)
  # Each estimate belongs to the last block and section heading above it.
  last <- function(is_heading) {
    index <- cumsum(is_heading)
    c(NA_character_, trimws(body[is_heading]))[index + 1L]
  }
  block <- last(block_row)
  section <- last(header_row | block_row)
  fields <- strsplit(trimws(body[numeric_row]), "\\s+")
  rows <- data.frame(run = run, block = block[numeric_row],
                     section = gsub("\\s+", " ", section[numeric_row]),
                     name = vapply(fields, `[[`, character(1), 1L),
                     estimate = as.numeric(vapply(fields, `[[`, character(1), 2L)),
                     se = as.numeric(vapply(fields, `[[`, character(1), 3L)),
                     stringsAsFactors = FALSE)
  # The fixed loadings and the outcomes' zero intercepts are not estimates.
  rows[rows$se > 0, , drop = FALSE]
}
read_fit <- function(run) {
  lines <- readLines(file.path(kit, "mplus", paste0(run, ".out")))
  value <- function(pattern) {
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", grep(pattern, lines, value = TRUE)[[1L]]))
  }
  data.frame(run = run, log_likelihood = value("H0 Value"),
             n_parameters = value("Number of Free Parameters"),
             bic = value("Bayesian \\(BIC\\)"),
             version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                           grep("^Mplus VERSION", lines, value = TRUE)[[1L]]),
             stringsAsFactors = FALSE)
}
runs <- c("ex8.16a", "dtsaml", "dtsamlr", "dtsbml", "dtsbmlr", "dtscml", "dtscmlr",
          "dtsdml", "dtsdmlr")
fit <- do.call(rbind, lapply(runs, read_fit))
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
parameters <- do.call(rbind, lapply(runs, read_results))
rownames(parameters) <- NULL

sets <- c("a", "b", "c", "d")
targets <- file.path("tests", "equivalence", "data",
                     sprintf("discrete-survival-growth-%s.csv", sets))
stopifnot(all(file.copy(file.path(kit, "data", paste0(sets, ".csv")), targets,
                        overwrite = TRUE)))

content <- list(
  fit = fit[c("run", "log_likelihood", "n_parameters", "bic")],
  parameters = parameters,
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-discrete-survival-growth-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, function(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus 9.1.1, kit equivalence/discrete-survival-growth/mplus",
                   "(*.inp, *.out)")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "discrete-survival-growth-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
