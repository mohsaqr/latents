# Writes fixtures/moment-tests-mplus.json, the stored reference of
# test-moment-tests.R, from the Mplus 9.1.1 outputs of equivalence/moment-tests
# (its README: the cases, the definitions, the tolerances).
#   tech12   observed and estimated mixed skewness and kurtosis per indicator
#   tech13   each test: sample value, mean, standard deviation, p-value
# The data are those of tests/equivalence/data/fit-statistics/ (f3, ex7.10).
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-moment-tests-references.R
returned <- file.path("equivalence", "moment-tests", "returned")
stopifnot("run from the package root, with equivalence/ restored" = dir.exists(returned))
cases <- c("m3", "ug7_10", "m3_one")
numbers <- function(line) {
  pattern <- "(?<![A-Za-z0-9.])-?[0-9]+\\.[0-9]+"
  as.numeric(regmatches(line, gregexpr(pattern, line, perl = TRUE))[[1L]])
}
read_case <- function(case) readLines(file.path(returned, paste0(case, ".out")), warn = FALSE)
tech12 <- do.call(rbind, lapply(cases, function(case) {
  lines <- read_case(case)
  do.call(rbind, lapply(c("Skewness", "Kurtosis"), function(moment) {
    block <- function(label) {
      at <- grep(paste(label, moment), lines, fixed = TRUE)[[1L]]
      list(names = tolower(strsplit(trimws(lines[at + 1L]), " +")[[1L]]),
           values = numbers(lines[at + 3L]))
    }
    observed <- block("Observed")
    data.frame(case = case, moment = tolower(moment), indicator = observed$names,
               observed = observed$values, estimated = block("Estimated Mixed")$values)
  }))
}))
tech13 <- do.call(rbind, lapply(cases, function(case) {
  lines <- read_case(case)
  lines <- lines[seq(grep("TECHNICAL 13 OUTPUT", lines, fixed = TRUE), length(lines))]
  do.call(rbind, lapply(c("SKEW", "KURTOSIS"), function(statistic) {
    name <- c(SKEW = "skewness", KURTOSIS = "kurtosis")[[statistic]]
    at <- grep(sprintf("TWO-SIDED MULTIVARIATE %s TEST", statistic), lines)[[1L]]
    whole <- data.frame(level = "multivariate", indicator_1 = NA, indicator_2 = NA,
                        t(vapply(lines[at + 2:5], numbers, numeric(1), USE.NAMES = FALSE)))
    own <- do.call(rbind, lapply(c("UNIVARIATE", "BIVARIATE"), function(level) {
      start <- grep(sprintf("TWO-SIDED %s %s TESTS", level, statistic), lines)[[1L]] + 2L
      blank <- which(!nzchar(trimws(lines)))
      rows <- lines[start:(min(blank[blank > start]) - 1L)]
      labels <- strsplit(tolower(trimws(sub("-?[0-9]+\\.[0-9]+.*$", "", rows))), " and ")
      data.frame(level = tolower(level), indicator_1 = vapply(labels, `[`, "", 1L),
                 indicator_2 = vapply(labels, `[`, "", 2L),
                 do.call(rbind, lapply(rows, numbers)))
    }))
    out <- rbind(whole, own)
    names(out)[4:7] <- c("value", "mean", "sd", "p_value")
    cbind(case = case, statistic = name, out)
  }))
}))
# 4 indicators: 1 multivariate, 4 univariate, 6 bivariate tests of each statistic.
stopifnot("every row of TECH12 was read" = nrow(tech12) == 3L * 2L * 4L && !anyNA(tech12),
          "every row of TECH13 was read" = nrow(tech13) == 3L * 2L * 11L &&
            !anyNA(tech13[c("value", "mean", "sd", "p_value")]))
data_files <- file.path("tests", "equivalence", "data", "fit-statistics", c("f3.csv", "ex7.10.dat"))
jsonlite::write_json(
  list(tech12 = tech12, tech13 = tech13,
       provenance = list(
         program = "Mplus", version = "9.1.1",
         generated_by = "tests/equivalence/fixtures/make-moment-tests-references.R",
         generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
         data = lapply(data_files, \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
         source = paste("equivalence/moment-tests, full Mplus 9.1.1, ESTIMATOR = ML,",
                        "OUTPUT: TECH12 TECH13; returned/m3.out and m3_one.out (f3),",
                        "ug7_10.out (User's Guide example 7.10)"))),
  file.path("tests", "equivalence", "fixtures", "moment-tests-mplus.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
cat("fixture written\n")
