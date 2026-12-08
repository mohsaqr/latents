# Whether lta(mover_stayer = TRUE) runs with categorical indicators and FIML.
#   Rscript tools/mover-stayer-probe.R
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
n_persons <- 120L
n_occasions <- 12L
stays <- rep(seq_len(n_persons) <= 40L, each = n_occasions)
state <- unlist(lapply(seq_len(n_persons), \(person) {
  if (person <= 40L) rep(sample.int(2L, 1L), n_occasions) else
    Reduce(\(previous, step) if (runif(1) < 0.7) previous else 3L - previous,
           seq_len(n_occasions - 1L), accumulate = TRUE, sample.int(2L, 1L))
}))
items <- vapply(seq_len(5L), \(j) {
  value <- ifelse(runif(length(state)) < 0.85, state, 3L - state)
  value[sample.int(length(state), 60L)] <- NA_integer_
  value
}, integer(length(state)))
colnames(items) <- paste0("item", seq_len(5L))
esm <- data.frame(person = rep(seq_len(n_persons), each = n_occasions),
                  occasion = rep(seq_len(n_occasions), times = n_persons), items)
fit <- lta(esm, vars = colnames(items), categorical = colnames(items), id = "person",
           time = "occasion", n_profiles = 2, mover_stayer = TRUE, missing = "fiml",
           n_starts = 6, seed = 1)
print(class(fit))
print(get_results(fit, "group_classes"))
cat(sprintf("simulated share of stayers: %.3f\n", 40 / n_persons))
