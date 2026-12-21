# Writes fixtures/score-covariates-latentgold.json and
# fixtures/score-covariates-mplus.json, the stored references of
# test-score-covariates.R, from the Latent GOLD 6.1 listings and Mplus 9.1.1
# outputs of equivalence/score-covariates (its README: the data sets, the
# models, the tolerances), and copies the kit's data to
# tests/equivalence/data/score-covariates/.
#
# Latent GOLD (returned/lg*.lst), output ScoreTest
#   fit     case, log likelihood, number of parameters
#   score   every restricted effect of a covariate on an indicator: case,
#           indicator, covariate, scope ("shared" for `y <- x`, "varying" for
#           `y <- x | Class`), score, df, and the EPC(self) of a
#           one-parameter set
# Mplus (returned/mp*.out), MODINDICES (ALL 0)
#   fit         case, log likelihood
#   classes     case, class, the model-estimated mean of y1 (to match the
#               classes with the profiles of a latents fit)
#   modindices  `y ON x` of a covariate in each class: case, class,
#               indicator, covariate, M.I., E.P.C.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-score-covariates-references.R

kit <- file.path("equivalence", "score-covariates")
returned <- file.path(kit, "returned")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the score-covariates kit is restored" = dir.exists(returned))

# --- Latent GOLD ---------------------------------------------------------
lg_lines <- function(name) {
  iconv(readLines(file.path(returned, paste0(name, ".lst")), warn = FALSE), "latin1", "UTF-8") |>
    sub(pattern = "\r$", replacement = "")
}
lg_field <- function(lines, label) {
  at <- grep(label, lines, fixed = TRUE)[[1L]]
  as.numeric(strsplit(lines[at], "\t", fixed = TRUE)[[1L]][[2L]])
}
# The covariates of each case; its latent variable is Class or State.
lg_cases <- list(lgc1 = c("z", "g"), lgc2 = c("z", "g"), lgp1 = c("z", "g"),
                 lgp2 = c("z", "g"), lgp3 = c("z", "g"), lgt1 = c("g", "w"),
                 lgt2 = c("g", "w"))
lg_score_rows <- function(case, covariates) {
  lines <- lg_lines(case)
  start <- grep("^EPC\\(other\\) & Score", lines)[[1L]]
  rows <- lines[(start + 2L):length(lines)]
  rows <- rows[seq_len(which(!grepl("\t<-\t", rows))[[1L]] - 1L)]
  parameters <- lines[seq_len(start - 1L)]
  # The restricted effects of the covariates. (With equal variances, lgp3,
  # Latent GOLD also lists `y <- 1 | Class` of three indicators with a score
  # of 0.0000; those are no omitted effects and are not read.)
  rows <- strsplit(rows, "\t", fixed = TRUE)
  rows <- Filter(function(parts) trimws(parts[[3L]]) %in% covariates, rows)
  do.call(rbind, lapply(rows, function(parts) {
    indicator <- parts[[1L]]
    covariate <- trimws(parts[[3L]])
    varying <- identical(parts[[4L]], "|")
    values <- as.numeric(parts[length(parts) - 2:1])
    # EPC(self): the rows of this effect in the Parameters table. The free
    # cells have a standard error of their EPC; the reference category of a
    # nominal indicator prints ".".
    cells <- parameters[grepl(sprintf("^%s(\\([^)]*\\))?\t<-\t%s\t", indicator, covariate),
                              parameters)]
    cells <- cells[xor(!varying, grepl(sprintf("\t<-\t%s\t|\t", covariate), cells, fixed = TRUE))]
    fields <- strsplit(cells, "\t", fixed = TRUE)
    free <- vapply(fields, function(cell) !identical(cell[[11L]], "."), logical(1))
    epc <- vapply(fields[free], function(cell) as.numeric(cell[[10L]]), numeric(1))
    stopifnot("one EPC per freed parameter" = length(epc) == values[[2L]])
    data.frame(case = case, indicator = indicator, covariate = covariate,
               scope = if (varying) "varying" else "shared", score = values[[1L]],
               df = values[[2L]], epc = if (length(epc) == 1L) epc else NA_real_)
  }))
}
lg_score <- do.call(rbind, Map(lg_score_rows, names(lg_cases), lg_cases))
rownames(lg_score) <- NULL
lg_fit <- do.call(rbind, lapply(names(lg_cases), function(case) {
  lines <- lg_lines(case)
  data.frame(case = case, log_likelihood = lg_field(lines, "Log-likelihood (LL)"),
             n_parameters = lg_field(lines, "Number of parameters (Npar)"))
}))

# --- Mplus ---------------------------------------------------------------
mplus_lines <- function(name) readLines(file.path(returned, paste0(name, ".out")), warn = FALSE)
mplus_cases <- c("mp2", "mp3")
mplus_number <- function(line, position) as.numeric(strsplit(trimws(line), " +")[[1L]][[position]])
mplus_fit <- do.call(rbind, lapply(mplus_cases, function(case) {
  lines <- mplus_lines(case)
  data.frame(case = case,
             log_likelihood = mplus_number(lines[grep("H0 Value", lines, fixed = TRUE)[[1L]]], 3L))
}))
mplus_classes <- do.call(rbind, lapply(mplus_cases, function(case) {
  lines <- mplus_lines(case)
  results <- grep("^MODEL RESULTS", lines)[[1L]]
  class_at <- grep("^Latent Class [0-9]+$", lines)
  class_at <- class_at[class_at > results][1:2]
  data.frame(case = case, class = 1:2, mean_y1 = vapply(class_at, function(at) {
    means <- grep("^ Means", lines)
    means <- means[means > at][[1L]]
    mplus_number(lines[means + 1L], 2L)
  }, numeric(1)))
}))
mplus_modindices <- do.call(rbind, lapply(mplus_cases, function(case) {
  lines <- mplus_lines(case)
  section <- lines[grep("MODEL MODIFICATION INDICES", lines, fixed = TRUE)[[1L]]:length(lines)]
  class_at <- grep("^Latent Class [0-9]+$", section)
  rows <- grep("^Y[0-9]+ +ON +(Z|G) +-?[0-9]", section)
  do.call(rbind, lapply(rows, function(at) {
    parts <- strsplit(trimws(section[at]), " +")[[1L]]
    data.frame(case = case,
               class = as.integer(sub("Latent Class ", "", section[max(class_at[class_at < at])])),
               indicator = tolower(parts[[1L]]), covariate = tolower(parts[[3L]]),
               mi = as.numeric(parts[[4L]]), epc = as.numeric(parts[[5L]]))
  }))
}))

# --- write ---------------------------------------------------------------
target_dir <- file.path("tests", "equivalence", "data", "score-covariates")
dir.create(target_dir, showWarnings = FALSE, recursive = TRUE)
data_names <- c("s1", "s2", "s3")
targets <- file.path(target_dir, paste0(data_names, ".csv"))
stopifnot(file.copy(file.path(kit, "kit", paste0(data_names, ".csv")), targets, overwrite = TRUE))
provenance_of <- function(names) {
  lapply(file.path(target_dir, paste0(names, ".csv")), function(target) {
    list(path = target, sha256 = unname(tools::sha256sum(target)))
  })
}
stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
generator <- "tests/equivalence/fixtures/make-score-covariates-references.R"
jsonlite::write_json(
  list(fit = lg_fit, score = lg_score,
       provenance = list(
         program = "Latent GOLD", version = "6.1", generated_by = generator,
         generated_at = stamp, data = provenance_of(data_names),
         source = paste("equivalence/score-covariates, Latent GOLD 6.1 Syntax module under",
                        "Wine: pure ML (Bayes constants 0), tolerance 1e-12, 50 start sets,",
                        "output ScoreTest; returned/lgc1.lst, lgc2.lst (s1), lgp1.lst,",
                        "lgp2.lst, lgp3.lst (s2), lgt1.lst, lgt2.lst (s3)"))),
  file.path("tests", "equivalence", "fixtures", "score-covariates-latentgold.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(
  list(fit = mplus_fit, classes = mplus_classes, modindices = mplus_modindices,
       provenance = list(
         program = "Mplus", version = "9.1.1", generated_by = generator,
         generated_at = stamp, data = provenance_of("s2"),
         source = paste("equivalence/score-covariates, Mplus 9.1.1, TYPE = MIXTURE,",
                        "ESTIMATOR = ML, STARTS = 100 20, MODINDICES (ALL 0);",
                        "returned/mp2.out (class-specific variances) and mp3.out (equal",
                        "variances), both with c ON z g, on s2"))),
  file.path("tests", "equivalence", "fixtures", "score-covariates-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
cat("fixtures written\n")
