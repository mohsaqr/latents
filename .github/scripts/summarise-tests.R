# Gathers the shards' results: results/all.csv, results/tests.csv, results/failures.txt,
# and a summary for the run's page. Exits with status 1 when a test failed.
files <- list.files("results", "^shard-.*\\.csv$", full.names = TRUE, recursive = TRUE)
res <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
res <- res[order(res$file), , drop = FALSE]
utils::write.csv(res, "results/all.csv", row.names = FALSE)
notes <- list.files("results", "^shard-.*\\.txt$", full.names = TRUE, recursive = TRUE)
writeLines(unlist(lapply(notes, readLines)), "results/failures.txt")
# One row a test, with the commit it ran on: the evidence of the verification
# matrix and the parity ledger.
pieces <- list.files("results", "^tests-.*\\.csv$", full.names = TRUE, recursive = TRUE)
tests <- do.call(rbind, lapply(pieces, utils::read.csv, stringsAsFactors = FALSE))
if (!is.null(tests)) {
  tests <- tests[order(tests$file, tests$test), , drop = FALSE]
  tests$commit <- if (nrow(tests)) Sys.getenv("GITHUB_SHA", NA_character_) else character()
  utils::write.csv(tests, "results/tests.csv", row.names = FALSE)
}

bad <- res[res$failed > 0L | res$errors > 0L, , drop = FALSE]
total <- sprintf("TOTAL files %d, expectations %d, passed %d, failed %d, skipped %d, errors %d",
                 nrow(res), sum(res$nb), sum(res$passed), sum(res$failed), sum(res$skipped),
                 sum(res$errors))
cat(total, "\n")
summary <- c("## Tests", "", total, "")
if (nrow(bad) > 0L) {
  summary <- c(summary, "| file | failed | errors | tests |", "|---|---:|---:|---|",
               sprintf("| %s | %d | %d | %s |", bad$file, bad$failed, bad$errors,
                       gsub("|", "/", bad$failing, fixed = TRUE)), "")
}
slow <- utils::head(res[order(-res$seconds), c("file", "seconds")], 10L)
summary <- c(summary, "Slowest files:", "", sprintf("- %s: %.0f s", slow$file, slow$seconds))
out <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(out)) write(summary, out, append = TRUE)
if (nrow(bad) > 0L) {
  print(bad[c("file", "nb", "failed", "errors", "failing")], right = FALSE)
  quit(status = 1L, save = "no")
}
