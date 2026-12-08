# Memory of one multilevel latent class fit at the size of the bea run
# (257 persons, about 40,000 rows, four classes, five group classes, FIML):
# what the starts hold in the parent, and what one start needs.
#   Rscript tools/start-memory-probe.R

pkgload::load_all(".", quiet = TRUE)

status_mb <- function(field) {
  status <- readLines("/proc/self/status")
  line <- grep(paste0("^", field, ":"), status, value = TRUE)
  as.numeric(gsub("[^0-9]", "", line)) / 1024
}
size_mb <- function(x) as.numeric(utils::object.size(x)) / 2^20

set.seed(1)
n_persons <- 257L
n_occasions <- 156L
n_items <- 10L
n_rows <- n_persons * n_occasions
person_class <- sample.int(5L, n_persons, replace = TRUE)
row_person <- rep(seq_len(n_persons), each = n_occasions)
row_class <- vapply(person_class[row_person],
                    \(g) sample.int(4L, 1L, prob = prop.table(1 + (seq_len(4L) == (g %% 4L + 1L)) * 3)),
                    integer(1))
items <- vapply(seq_len(n_items), \(j) {
  value <- pmin(5L, pmax(1L, row_class + sample(-1:1, n_rows, replace = TRUE) + (j %% 2L)))
  value[sample.int(n_rows, n_rows %/% 10L)] <- NA_integer_
  value
}, integer(n_rows))
colnames(items) <- paste0("item", seq_len(n_items))
esm <- data.frame(PersonID = row_person,
                  Sequence = rep(seq_len(n_occasions), times = n_persons), items)
cat(sprintf("data: %d rows, %d persons, %d items, %.1f MB\n", nrow(esm), n_persons,
            n_items, size_mb(esm)))

trace(.latents_map_candidates, where = asNamespace("latents"), print = FALSE,
      tracer = quote(cat(sprintf(
        "  mapper: %d tasks; captured by the task function: %s\n", length(indices),
        paste(vapply(ls(environment(fun)), \(name) sprintf(
          "%s %.1f MB", name,
          as.numeric(utils::object.size(get(name, environment(fun)))) / 2^20),
          character(1)), collapse = ", ")))))
trace(.latents_select_starts, where = asNamespace("latents"), print = FALSE,
      tracer = quote(cat(sprintf("  attempts returned: %d, %.1f MB in all, %.1f MB each\n",
        length(attempts), as.numeric(utils::object.size(attempts)) / 2^20,
        as.numeric(utils::object.size(attempts)) / 2^20 / length(attempts)))))

fit_once <- function(n_starts, cores) {
  invisible(gc(reset = TRUE))
  before <- status_mb("VmRSS")
  elapsed <- system.time(fit <- multilca(
    esm, vars = colnames(items), id = "PersonID", n_profiles = 4, n_starts = n_starts,
    time = "Sequence", n_group_classes = 5, seed = 1, missing = "fiml",
    cores = cores, max_iter = 40))[["elapsed"]]
  cat(sprintf(paste("n_starts %d, cores %d: %.0f s; parent before %.0f MB, after %.0f MB,",
                    "peak %.0f MB; R heap peak %.0f MB; fit %.1f MB\n"),
              n_starts, cores, elapsed, before, status_mb("VmRSS"), status_mb("VmHWM"),
              sum(gc()[, 6L]), size_mb(fit)))
  invisible(fit)
}

fit <- fit_once(n_starts = 2L, cores = 1L)
fit <- fit_once(n_starts = 8L, cores = 2L)
sizes <- vapply(unclass(fit), size_mb, numeric(1))
print(round(sort(sizes, decreasing = TRUE)[seq_len(min(8L, length(sizes)))], 1))
