# Time of a multilevel latent class fit and of a latent transition fit on the
# same data at the size of the bea run (257 persons, 156 occasions, ten
# five-category items with missing values, four classes, five group classes),
# two starts, at most 40 iterations, one core.
#   Rscript tools/lca-versus-lta-time.R
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
n_persons <- 257L
n_occasions <- 156L
n_rows <- n_persons * n_occasions
person_class <- sample.int(5L, n_persons, replace = TRUE)
row_person <- rep(seq_len(n_persons), each = n_occasions)
row_class <- vapply(person_class[row_person],
                    \(g) sample.int(4L, 1L, prob = prop.table(1 + (seq_len(4L) == (g %% 4L + 1L)) * 3)),
                    integer(1))
items <- vapply(seq_len(10L), \(j) {
  value <- pmin(5L, pmax(1L, row_class + sample(-1:1, n_rows, replace = TRUE) + (j %% 2L)))
  value[sample.int(n_rows, n_rows %/% 10L)] <- NA_integer_
  value
}, integer(n_rows))
colnames(items) <- paste0("item", seq_len(10L))
esm <- data.frame(PersonID = row_person,
                  Sequence = rep(seq_len(n_occasions), times = n_persons), items)
peak_mb <- function() {
  status <- readLines("/proc/self/status")
  as.numeric(gsub("[^0-9]", "", grep("^VmHWM:", status, value = TRUE))) / 1024
}
lca_seconds <- system.time(classes <- multilca(
  esm, vars = colnames(items), id = "PersonID", time = "Sequence", n_profiles = 4,
  n_group_classes = 5, n_starts = 2, seed = 1, missing = "fiml", max_iter = 40))[["elapsed"]]
lca_peak <- peak_mb()
lta_seconds <- system.time(moves <- lta(
  esm, vars = colnames(items), categorical = colnames(items), id = "PersonID",
  time = "Sequence", n_profiles = 4, n_group_classes = 5, n_starts = 2, seed = 1,
  missing = "fiml", max_iter = 40))[["elapsed"]]
print(data.frame(model = c("multilca", "lta"), seconds = round(c(lca_seconds, lta_seconds), 1),
                 process_peak_mb = round(c(lca_peak, peak_mb()))), row.names = FALSE)
