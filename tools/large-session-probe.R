# Workers of a session that holds much memory: forked, and as the package
# now starts them. Each task collects garbage once, as any fit does, and
# reports the memory that is its process's own. Run on Linux:
#   Rscript tools/large-session-probe.R

library_path <- tempfile("latents-lib")
dir.create(library_path)
stopifnot("install failed" = system2("R", c("CMD", "INSTALL", "--no-docs",
  paste0("--library=", library_path), ".")) == 0L)
Sys.setenv(R_LIBS = paste(c(library_path, Sys.getenv("R_LIBS")), collapse = ":"))
library(latents, lib.loc = library_path)

map_tasks <- getFromNamespace(".latents_map_candidates", "latents")
gigabytes <- function(bytes) round(bytes / 2^30, 2)

# Earlier results kept in the workspace: many small objects, 1.5 GB.
workspace <- lapply(seq_len(8.5e6), \(i) numeric(10))
invisible(gc())
held <- getFromNamespace(".latents_process_memory", "latents")()
available <- getFromNamespace(".latents_available_memory", "latents")()
cat(sprintf("session holds %.2f GB; %.2f GB available\n", gigabytes(held),
            gigabytes(available)))

task <- local(function(index) {
  invisible(gc())
  rollup <- readLines("/proc/self/smaps_rollup")
  private <- grep("^Private_Dirty", rollup, value = TRUE)
  data.frame(task = index, process = Sys.getpid(),
             private_gb = round(as.numeric(gsub("[^0-9]", "", private)) / 2^20, 2))
}, envir = baseenv())

forked <- do.call(rbind, map_tasks(seq_len(2L), task, cores = 2L, backend = "fork"))
cat("\nforked workers (two, as eight would exhaust this machine):\n")
print(forked, row.names = FALSE)

plan <- getFromNamespace(".latents_memory_plan", "latents")(8L, FALSE)
cat(sprintf("\nplan for cores = 8: %d workers, separate processes %s, limited %s\n",
            plan$workers, plan$socket, plan$limited))
chosen <- do.call(rbind, map_tasks(seq_len(8L), task, cores = 8L))
cat("\nworkers as the package starts them for cores = 8:\n")
print(chosen, row.names = FALSE)
cat(sprintf("\nprivate memory in all: forked %.2f GB for 2 workers; chosen %.2f GB for %d\n",
            sum(forked$private_gb), sum(chosen$private_gb),
            length(unique(chosen$process))))
