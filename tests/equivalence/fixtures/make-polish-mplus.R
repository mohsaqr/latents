# Writes fixtures/polish-mplus.json from the Mplus 9.1.1 runs of the kit
# equivalence/p2-polish-mplus (README there): four mixtures fitted with tight
# convergence criteria, their estimates read in full precision from the
# files Mplus writes with SAVEDATA: RESULTS.
#
#   Rscript tests/equivalence/fixtures/make-polish-mplus.R [kit] [output]
#
# The RESULTS file holds the free parameters in the order of TECH1 and the
# output prints every parameter with three decimals under its name. A printed
# row takes the full-precision value that rounds to it; the script stops when
# two different saved values round to one printed row's number, so that no
# name can take another parameter's value.

arguments <- commandArgs(trailingOnly = TRUE)
kit <- if (length(arguments) >= 1L) arguments[[1L]] else file.path("equivalence", "p2-polish-mplus")
output <- if (length(arguments) >= 2L) arguments[[2L]] else
  file.path("tests", "equivalence", "fixtures", "polish-mplus.json")
data_files <- c(srl_eei3 = "srl.dat", course_vvi3 = "course.dat", esm_lca2 = "esm.dat",
                study_reg2 = "study.dat")

#' The printed model results of an Mplus mixture output
#' @param lines The lines of the output.
#' @return One row per printed parameter: `class`, `header`, `name`, `printed`.
printed_results <- function(lines) {
  start <- grep("^MODEL RESULTS$", lines)[[1L]]
  after <- grep("^[A-Z][A-Z ,]+$", lines)
  block <- lines[(start + 1L):(after[after > start][[1L]] - 1L)]
  sections <- grep("^(Latent Class [0-9]+|Categorical Latent Variables)$", block)
  headers <- grep("^ [A-Za-z]", block)
  values <- regmatches(block, regexec(
    "^ {4}(\\S+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+) +(-?[0-9.]+)$", block))
  rows <- which(lengths(values) > 0L)
  data.frame(class = sub("^Latent Class ", "", block[sections[findInterval(rows, sections)]]),
             header = gsub(" +", " ", trimws(block[headers[findInterval(rows, headers)]])),
             name = vapply(values[rows], `[[`, character(1), 2L),
             printed = as.numeric(vapply(values[rows], `[[`, character(1), 3L)),
             stringsAsFactors = FALSE)
}

#' One case: the printed rows with their full-precision estimates
#' @param case The case's name (the stem of its files).
#' @return A list with `fit` and `parameters`.
read_case <- function(case) {
  lines <- sub("\r$", "", readLines(file.path(kit, paste0(case, ".out"))))
  number <- function(pattern) {
    as.numeric(sub("^.* ([-0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
  }
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  n_parameters <- number("^Number of Free Parameters")
  saved <- scan(text = gsub("D", "E", readLines(file.path(kit, paste0(case, ".res")))),
                quiet = TRUE)
  estimates <- saved[seq_len(n_parameters)]
  rows <- printed_results(lines)
  # A threshold is saved with the opposite sign of the one printed (the file
  # holds the intercept of the item's logit), so its row takes minus the
  # saved value that rounds to minus the printed one.
  sign <- ifelse(rows$header == "Thresholds", -1, 1)
  rows$estimate <- vapply(seq_len(nrow(rows)), function(row) {
    value <- sign[[row]] * rows$printed[[row]]
    near <- estimates[abs(estimates - value) <= 5e-4 + 1e-9]
    stopifnot("a printed row has a saved estimate" = length(near) > 0L,
              "one saved estimate rounds to a printed row" = diff(range(near)) < 1e-9)
    sign[[row]] * near[[1L]]
  }, numeric(1))
  list(fit = data.frame(case = case, log_likelihood = number("H0 Value"),
                        n_parameters = n_parameters,
                        n_observations = number("^Number of observations")),
       parameters = cbind(case = case, rows))
}

# A case whose run did not end normally has no results file and is left out.
ended <- vapply(names(data_files), function(case) {
  any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY",
            readLines(file.path(kit, paste0(case, ".out"))), fixed = TRUE))
}, logical(1))
if (!all(ended)) {
  message("left out, the run did not end normally: ", paste(names(ended)[!ended], collapse = ", "))
}
cases <- lapply(names(data_files)[ended], read_case)
fixture <- list(
  provenance = list(
    program = "Mplus", version = "9.1.1 (Mac)",
    generated_by = "tests/equivalence/fixtures/make-polish-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = "the package's data sets srl, course_engagement, student_esm and study_hours, written by the kit equivalence/p2-polish-mplus",
    cases = names(data_files)[ended],
    source = paste("equivalence/p2-polish-mplus/<case>.out and <case>.res: TYPE = MIXTURE,",
                   "ESTIMATOR = ML, STARTS = 200 50, MCONVERGENCE 1e-10, LOGCRITERION 1e-12,",
                   "RLOGCRITERION 1e-13 (srl_eei3: 1e-8, 1e-8 and 1e-11, the tightest at which",
                   "its run ends); estimates in full precision from SAVEDATA: RESULTS")),
  fit = do.call(rbind, lapply(cases, `[[`, "fit")),
  parameters = do.call(rbind, lapply(cases, `[[`, "parameters")))
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(fixture, output, digits = NA, auto_unbox = TRUE, pretty = TRUE)
