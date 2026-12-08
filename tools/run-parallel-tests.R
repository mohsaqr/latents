# The parallel test files against a fresh install, as socket workers load the
# installed package.   Rscript tools/run-parallel-tests.R
library_path <- tempfile("latents-lib")
dir.create(library_path)
stopifnot("install failed" = system2("R", c("CMD", "INSTALL", "--no-docs",
  paste0("--library=", library_path), ".")) == 0L)
Sys.setenv(R_LIBS = paste(c(library_path, Sys.getenv("R_LIBS")), collapse = ":"))
.libPaths(c(library_path, .libPaths()))
results <- as.data.frame(devtools::test(
  filter = "parallel|sensitivity|search|audit-validation-fork", reporter = "summary",
  stop_on_failure = FALSE))
totals <- aggregate(cbind(failed, skipped, error, warning, passed = nb - failed) ~ file,
                    data = results, FUN = sum)
print(totals, row.names = FALSE)
cat(sprintf("TOTAL failed %d, errors %d, warnings %d, skipped %d, expectations %d\n",
            sum(results$failed), sum(results$error), sum(results$warning),
            sum(results$skipped), sum(results$nb)))
quit(status = as.integer(sum(results$failed) + sum(results$error) > 0))
