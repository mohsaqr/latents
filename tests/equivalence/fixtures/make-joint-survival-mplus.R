# Writes fixtures/joint-survival-mplus.json, the Mplus 9.1.1 (Demo) reference
# of test-joint-survival.R, from the outputs of the kit
# equivalence/joint-survival/mplus (inputs *.inp, data joint.dat, outputs
# *.out; run-all.sh runs them), and copies the kit's data to
# tests/equivalence/data/joint-survival*.csv.
#
#   jointcox2     growth mixture of y0-y3 (random intercept and slope, one
#                 covariance matrix, one residual variance) with a Cox time to
#                 an event (SURVIVAL = t (ALL)): class trajectories, class log
#                 hazard ratios of x, a class intercept of the hazard; ML
#   jointcox2mlr  the same with MLR standard errors
#
# Every number is as Mplus prints it (three decimals). `parameters` has one
# row per printed estimate: run, block ("Latent Class 1", "Categorical Latent
# Variables"), section ("T ON", "Means", "Variances", "I WITH", "Intercepts",
# "Residual Variances"), name, estimate, se.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-joint-survival-mplus.R

kit <- file.path("equivalence", "joint-survival")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/joint-survival is restored" = dir.exists(kit))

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
runs <- c("jointcox2", "jointcox2mlr")
fit <- do.call(rbind, lapply(runs, read_fit))
stopifnot("one Mplus version" = length(unique(fit$version)) == 1L)
parameters <- do.call(rbind, lapply(runs, read_results))
rownames(parameters) <- NULL

copies <- c("joint.csv" = "joint-survival.csv", "joint-short.csv" = "joint-survival-short.csv")
targets <- file.path("tests", "equivalence", "data", unname(copies))
stopifnot(all(file.copy(file.path(kit, "data", names(copies)), targets, overwrite = TRUE)))

content <- list(
  fit = fit[c("run", "log_likelihood", "n_parameters", "bic")],
  parameters = parameters,
  provenance = list(
    program = "Mplus", version = fit$version[[1L]],
    generated_by = "tests/equivalence/fixtures/make-joint-survival-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = targets[[2L]], sha256 = unname(tools::sha256sum(targets[[2L]])))),
    source = "Mplus Demo 9.1.1, kit equivalence/joint-survival/mplus (*.inp, *.out)"))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "joint-survival-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
