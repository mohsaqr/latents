# Writes fixtures/direct-effects-structures-mplus.json, the stored reference
# of test-direct-effects-structures.R, from the Mplus runs of the kit
# equivalence/direct-effects-covariance-structures/ (ledger row REG-12), and
# copies the kit's second dataset to tests/equivalence/data/. The first
# dataset (s2) is direct-m3-v3.csv, already there.
#
#   Mplus 9.1.1   s2 (n = 600, two classes) and s3 (n = 900, three classes),
#                 y1 y2 ON z in every class, under the covariance structures
#                 VII VEI EVI VEE EVE VVE EEV EVV, each written by MODEL
#                 CONSTRAINT from its definition; ESTIMATOR = ML with
#                 INFORMATION = OBSERVED (`<dataset>-<structure>.out`), and
#                 MLR on s2 (`-mlr.out`); STARTS 200 50, LOGCRITERION 1e-10,
#                 RLOGCRITERION 1e-12, MCONVERGENCE 1e-9.
#
#   fit      dataset, structure, estimator, log likelihood, free parameters,
#            as printed
#   effects  dataset, structure, estimator, class (as Mplus numbers them),
#            indicator, estimate and standard error of the direct effect of
#            z, as printed
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-direct-effects-structures.R

kit <- file.path("equivalence", "direct-effects-covariance-structures")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit is restored" = dir.exists(kit))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
data_files <- c(s2 = file.path(data_dir, "direct-m3-v3.csv"),
                s3 = file.path(data_dir, "direct-structures-s3.csv"))
stopifnot("the kit's s2 is the stored v3" =
            identical(unname(tools::md5sum(file.path(kit, "data", "s2.csv"))),
                      unname(tools::md5sum(data_files[["s2"]]))),
          "s3 copied" = file.copy(file.path(kit, "data", "s3.csv"), data_files[["s3"]],
                                  overwrite = TRUE))
inputs <- lapply(unname(data_files), function(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
})

structures <- c("VII", "VEI", "EVI", "VEE", "EVE", "VVE", "EEV", "EVV")

mplus_read <- function(dataset, structure, estimator) {
  file <- file.path(kit, "mplus",
                    sprintf("%s-%s%s.out", dataset, tolower(structure),
                            if (identical(estimator, "MLR")) "-mlr" else ""))
  lines <- readLines(file)
  stopifnot("the best log likelihood was replicated" =
              any(grepl("THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED", lines)),
            "the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(dataset = dataset, structure = structure, estimator = estimator,
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  end <- start + grep("^(QUALITY OF NUMERICAL RESULTS|Categorical Latent Variables)",
                      lines[-seq_len(start)])[[1L]]
  block <- lines[(start + 1L):(end - 1L)]
  # Carry the class and the `ON` header down to every value line.
  carry <- function(marks) {
    Reduce(function(previous, current) if (is.na(current)) previous else current,
           marks, accumulate = TRUE)
  }
  class <- carry(ifelse(grepl("^Latent Class [0-9]+$", block),
                        sub("^Latent Class ", "", block),
                        ifelse(grepl("^[A-Z]", block), "none", NA)))
  header <- carry(ifelse(grepl("^ \\S+ +ON$", block), tolower(sub("^ (\\S+) +ON$", "\\1", block)),
                         ifelse(grepl("^ [A-Z]", block), "none", NA)))
  values <- regmatches(block, regexec("^ {4}Z +(-?[0-9.]+) +(-?[0-9.]+) +", block))
  rows <- which(lengths(values) > 0L & header != "none")
  effects <- data.frame(dataset = dataset, structure = structure, estimator = estimator,
                        class = as.integer(class[rows]), indicator = header[rows],
                        estimate = as.numeric(vapply(values[rows], `[[`, "", 2L)),
                        se = as.numeric(vapply(values[rows], `[[`, "", 3L)))
  list(fit = fit, effects = effects)
}

runs <- rbind(expand.grid(dataset = c("s2", "s3"), structure = structures, estimator = "ML",
                          stringsAsFactors = FALSE),
              expand.grid(dataset = "s2", structure = structures, estimator = "MLR",
                          stringsAsFactors = FALSE))
all_runs <- Map(mplus_read, runs$dataset, runs$structure, runs$estimator)
mplus <- list(
  fit = do.call(rbind, lapply(unname(all_runs), `[[`, "fit")),
  effects = do.call(rbind, lapply(unname(all_runs), `[[`, "effects")),
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-direct-effects-structures.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/direct-effects-covariance-structures/mplus/*.out: Mplus 9.1.1,",
                   "TYPE = MIXTURE, the covariance structure by MODEL CONSTRAINT, STARTS 200 50,",
                   "ESTIMATOR = ML with INFORMATION = OBSERVED, and MLR on s2")))

classes <- c(s2 = 2L, s3 = 3L)
effect_rows <- table(paste(mplus$effects$dataset, mplus$effects$structure, mplus$effects$estimator))
stopifnot("every run has one effect per class and indicator" =
            all(effect_rows == 2L * classes[substr(names(effect_rows), 1L, 2L)]),
          "every run read" = nrow(mplus$fit) == nrow(runs),
          "no missing number" = !anyNA(mplus$effects[c("estimate", "se")]) && !anyNA(mplus$fit))

jsonlite::write_json(mplus, file.path(fixture_dir, "direct-effects-structures-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message("wrote ", nrow(mplus$fit), " runs")
