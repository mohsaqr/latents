# How much of the parent's heap a forked R process makes private.
#
# A forked child shares the parent's pages until one of them is written. R's
# garbage collector writes its mark into every object's header, so a
# collection in the child copies each page that holds a header. Run on Linux:
#   Rscript tools/fork-memory-probe.R

private_mb <- function() {
  rollup <- readLines("/proc/self/smaps_rollup")
  line <- grep("^Private_Dirty", rollup, value = TRUE)
  as.numeric(gsub("[^0-9]", "", line)) / 1024
}

probe <- function(label, parent_mb) {
  job <- parallel::mcparallel({
    at_start <- private_mb()
    invisible(gc())
    c(at_start = at_start, after_gc = private_mb())
  })
  child <- parallel::mccollect(job)[[1L]]
  data.frame(parent = label, parent_heap_mb = round(parent_mb),
             child_private_at_start_mb = round(child[["at_start"]]),
             child_private_after_gc_mb = round(child[["after_gc"]]))
}

heap_mb <- function(...) sum(vapply(list(...), \(x) as.numeric(utils::object.size(x)),
                                    numeric(1))) / 2^20

empty <- probe("empty session", 0)
one_vector <- numeric(5e7)
single <- probe("one 400 MB vector", heap_mb(one_vector))
rm(one_vector)
invisible(gc())
matrices <- lapply(seq_len(5000), \(i) matrix(0, 100, 100))
medium <- probe("5000 matrices of 80 kB", heap_mb(matrices))
rm(matrices)
invisible(gc())
small <- lapply(seq_len(4e6), \(i) numeric(10))
many <- probe("4 million vectors of 10 numbers", heap_mb(small))

print(rbind(empty, single, medium, many), row.names = FALSE)
