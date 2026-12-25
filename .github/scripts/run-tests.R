# Runs one shard of the test files of latents against the package source.
#
#   Rscript .github/scripts/run-tests.R <shard> <shards> [pattern]
#
# The files are tests/testthat/test-*.R and tests/equivalence/test-*.R, or those
# listed in .github/test-list.txt when a branch carries one. A pattern (a
# regular expression on the path) narrows them. Every shard sorts the files by
# size, the best measure of their time we have before running them, and deals
# them out greedily to the shard with the least so far, so that each shard
# computes the same division and takes its own part.
#
# Writes results/shard-<k>.csv (one row a file), results/tests-<k>.csv (one row a
# test: the evidence the verification matrix and the parity ledger read) and
# results/shard-<k>.txt (the message of every failed expectation), and prints a
# DONE line per file.

args <- commandArgs(trailingOnly = TRUE)
shard <- as.integer(args[[1L]])
shards <- as.integer(args[[2L]])
pattern <- if (length(args) >= 3L && nzchar(args[[3L]])) args[[3L]] else NULL

Sys.setenv(NOT_CRAN = "true", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

files <- if (file.exists(".github/test-list.txt")) {
  lines <- trimws(readLines(".github/test-list.txt"))
  lines[nzchar(lines) & !startsWith(lines, "#")]
} else {
  c(list.files("tests/testthat", "^test-.*\\.R$", full.names = TRUE),
    list.files("tests/equivalence", "^test-.*\\.R$", full.names = TRUE))
}
files <- files[file.exists(files)]
if (!is.null(pattern)) files <- files[grepl(pattern, files)]

sizes <- file.size(files)
files <- files[order(-sizes, files)]
sizes <- sort(sizes, decreasing = TRUE)
load <- numeric(shards)
owner <- integer(length(files))
for (i in seq_along(files)) {
  k <- which.min(load)
  owner[i] <- k
  load[k] <- load[k] + sizes[i]
}
mine <- files[owner == shard]
cat(sprintf("shard %d of %d: %d of %d files\n", shard, shards, length(mine), length(files)))

dir.create("results", showWarnings = FALSE)
csv <- sprintf("results/shard-%02d.csv", shard)
tests_csv <- sprintf("results/tests-%02d.csv", shard)
txt <- sprintf("results/shard-%02d.txt", shard)
empty <- data.frame(file = character(), nb = integer(), passed = integer(),
                    failed = integer(), skipped = integer(), errors = integer(),
                    warnings = integer(), seconds = numeric(), failing = character())
no_tests <- data.frame(file = character(), test = character(), nb = integer(), passed = integer(),
                       failed = integer(), skipped = integer(), error = integer())
if (length(mine) == 0L) {
  utils::write.csv(empty, csv, row.names = FALSE)
  utils::write.csv(no_tests, tests_csv, row.names = FALSE)
  file.create(txt)
  quit(save = "no")
}

one <- function(file) {
  started <- proc.time()[["elapsed"]]
  messages <- character()
  # A file that stops outside its tests is one failed test named "(file)".
  tests <- data.frame(file = file, test = "(file)", nb = 0L, passed = 0L, failed = 0L,
                      skipped = 0L, error = 1L)
  row <- tryCatch({
    pkgload::load_all(".", quiet = TRUE)
    found <- testthat::test_file(file, package = "latents", load_package = "none",
                                 stop_on_failure = FALSE, reporter = "silent")
    for (test in found) {
      for (result in test$results) {
        if (inherits(result, c("expectation_failure", "expectation_error"))) {
          messages <- c(messages, sprintf("--- %s\n[%s] %s\n%s\n", file, test$test,
                                          class(result)[[1L]], conditionMessage(result)))
        }
      }
    }
    r <- as.data.frame(found)
    tests <- if (nrow(r) == 0L) no_tests else data.frame(
      file = file, test = r$test, nb = as.integer(r$nb), passed = as.integer(r$passed),
      failed = as.integer(r$failed), skipped = as.integer(r$skipped), error = as.integer(r$error))
    data.frame(file = file, nb = sum(r$nb), passed = sum(r$passed), failed = sum(r$failed),
               skipped = sum(r$skipped), errors = sum(r$error), warnings = sum(r$warning),
               seconds = 0, failing = paste(r$test[r$failed > 0L | r$error], collapse = " | "))
  }, error = function(e) {
    messages <<- c(messages, sprintf("--- %s\n[file] error\n%s\n", file, conditionMessage(e)))
    data.frame(file = file, nb = 0L, passed = 0L, failed = 0L, skipped = 0L, errors = 1L,
               warnings = 0L, seconds = 0, failing = conditionMessage(e))
  })
  row$seconds <- round(proc.time()[["elapsed"]] - started, 1)
  cat(sprintf("DONE %s nb %d failed %d errors %d skipped %d %.0fs %s\n", row$file, row$nb,
              row$failed, row$errors, row$skipped, row$seconds, row$failing))
  list(row = row, tests = tests, messages = messages)
}

cores <- as.integer(Sys.getenv("LATENTS_TEST_CORES", "2"))
out <- parallel::mclapply(mine, one, mc.cores = cores, mc.preschedule = FALSE)
broken <- !vapply(out, is.list, logical(1))
if (any(broken)) {
  out[broken] <- lapply(mine[broken], function(file) list(
    row = data.frame(file = file, nb = 0L, passed = 0L, failed = 0L, skipped = 0L, errors = 1L,
                     warnings = 0L, seconds = NA_real_, failing = "the worker died"),
    tests = data.frame(file = file, test = "(file)", nb = 0L, passed = 0L, failed = 0L,
                       skipped = 0L, error = 1L),
    messages = sprintf("--- %s\n[file] the worker died\n", file)))
}
res <- do.call(rbind, lapply(out, `[[`, "row"))
utils::write.csv(res, csv, row.names = FALSE)
utils::write.csv(do.call(rbind, c(list(no_tests), lapply(out, `[[`, "tests"))), tests_csv,
                 row.names = FALSE)
writeLines(unlist(lapply(out, `[[`, "messages")), txt)
cat(sprintf("TOTAL shard %d: files %d, expectations %d, passed %d, failed %d, skipped %d, errors %d\n",
            shard, nrow(res), sum(res$nb), sum(res$passed), sum(res$failed), sum(res$skipped),
            sum(res$errors)))
