# Writes fixtures/three-step-transitions-mplus.json, the stored reference of
# test-three-step-transitions.R, from the Mplus 9.1.1 runs of the kit
# equivalence/three-step-transitions-mplus/ (its README.md), and copies the
# kit's data to tests/equivalence/data/:
#
#   fit         case, model ("ml", "ml_equal", "bch", "bch_equal"), design
#               ("plain", "cluster"), log likelihood, free parameters
#   not_terminated  the runs Mplus did not finish (BCH of t3 with a variance
#               by class: a negative variance in a class of 62 pairs)
#   parameters  case, model, design, kind ("mean", "variance", or
#               "probability" for a binary outcome), key (the pair's class
#               (from - 1) K + to; for a probability the class and the
#               outcome's category, "0" or "1"), estimate and standard error
#               as printed.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-three-step-transitions-mplus.R

kit <- file.path("equivalence", "three-step-transitions-mplus")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit's Mplus outputs are there" = dir.exists(file.path(kit, "mplus")))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
cases <- c("t1", "t2", "t3", "t4", "t5")
data_files <- file.path(data_dir, paste0("three-step-transitions-", cases, ".csv"))
invisible(file.copy(file.path(kit, paste0(cases, ".csv")), data_files, overwrite = TRUE))
inputs <- lapply(data_files, function(path) list(path = path, sha256 = unname(tools::sha256sum(path))))
carry <- function(values) {
  Reduce(function(previous, current) if (is.na(current)) previous else current,
         values, accumulate = TRUE)
}
number <- "(-?[0-9]+\\.[0-9]+)"

mplus_read <- function(file) {
  run <- sub("\\.out$", "", basename(file))
  parts <- regmatches(run, regexec("^(t[0-9])_(ml_equal|ml|bch_equal|bch)_(plain|cluster)$", run))[[1L]]
  lines <- readLines(file)
  # A run Mplus did not finish is named in `not_terminated` and gives no rows.
  if (!any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines))) return(run)
  statistic <- function(pattern) {
    as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  fit <- data.frame(case = parts[[2L]], model = parts[[3L]], design = parts[[4L]],
                    log_likelihood = statistic("H0 Value"),
                    n_parameters = statistic("Number of Free Parameters"))
  section <- function(title) {
    start <- grep(sprintf("^%s$", title), lines)
    if (length(start) == 0L) return(character())
    later <- grep("^[A-Z][A-Z /-]+$", lines)
    end <- min(later[later > start[[1L]]], length(lines) + 1L)
    lines[(start[[1L]] + 1L):(end - 1L)]
  }
  read_block <- function(block, kinds) {
    class <- carry(ifelse(grepl("^Latent Class [0-9]+$", block),
                          sub("^Latent Class ", "", block), NA))
    header <- carry(ifelse(grepl("^ [A-Z][A-Za-z]*$", block), trimws(block), NA))
    values <- regmatches(block, regexec(
      sprintf("^ {4}(\\S+(?: [0-9]+)?) +%s +%s +%s +%s$", number, number, number, number),
      block, perl = TRUE))
    rows <- which(lengths(values) > 0L & !is.na(class) & header %in% names(kinds))
    field <- function(i) vapply(values[rows], `[[`, "", i)
    data.frame(class = as.integer(class[rows]), kind = unname(kinds[header[rows]]),
               label = field(2L), estimate = as.numeric(field(3L)), se = as.numeric(field(4L)),
               stringsAsFactors = FALSE)
  }
  results <- section("MODEL RESULTS")
  stop_at <- grep("^Categorical Latent Variables", results)
  if (length(stop_at)) results <- results[seq_len(stop_at[[1L]] - 1L)]
  outcome <- read_block(results, c(Means = "mean", Variances = "variance"))
  outcome <- outcome[outcome$label == "Y", ]
  outcome$key <- as.character(outcome$class)
  probability <- read_block(section("RESULTS IN PROBABILITY SCALE"), c(Y = "probability"))
  # Category 1 is the outcome's lower value, 0.
  probability$key <- paste(probability$class,
                           as.integer(sub("^Category ", "", probability$label)) - 1L)
  rows <- rbind(outcome, probability)
  list(fit = fit,
       parameters = data.frame(case = parts[[2L]], model = parts[[3L]], design = parts[[4L]],
                               rows[c("kind", "key", "estimate", "se")], stringsAsFactors = FALSE))
}

outputs <- sort(list.files(file.path(kit, "mplus"), pattern = "\\.out$", full.names = TRUE))
mplus_read_all <- lapply(outputs, mplus_read)
mplus_all <- Filter(is.list, mplus_read_all)
mplus <- list(
  not_terminated = unlist(Filter(is.character, mplus_read_all)),
  fit = do.call(rbind, lapply(mplus_all, `[[`, "fit")),
  parameters = do.call(rbind, lapply(mplus_all, `[[`, "parameters")),
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-three-step-transitions-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    source = paste("equivalence/three-step-transitions-mplus/mplus/*.out: Mplus 9.1.1, the",
                   "manual three-step with the pair of profiles as the latent class: ML with",
                   "the assigned pair NOMINAL at fixed logits, or TRAINING = (BCH) weights;",
                   "plain (ML, observed information; BCH under MLR) and TYPE = COMPLEX with",
                   "the person as cluster")))
jsonlite::write_json(mplus, file.path(fixture_dir, "three-step-transitions-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
