# The same simulated data fitted as a latent class model with counted
# transitions and as a latent transition model. Truth: two states, a person
# stays with probability 0.8, five binary items agree with the state with
# probability 0.75.   Rscript tools/lca-versus-lta-probe.R
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
n_persons <- 250L
n_occasions <- 40L
state <- unlist(lapply(seq_len(n_persons), \(person) {
  Reduce(\(previous, step) if (runif(1) < 0.8) previous else 3L - previous,
         seq_len(n_occasions - 1L), accumulate = TRUE, sample.int(2L, 1L))
}))
items <- vapply(seq_len(5L), \(j) ifelse(runif(length(state)) < 0.75, state, 3L - state),
                integer(length(state)))
colnames(items) <- paste0("item", seq_len(5L))
esm <- data.frame(person = rep(seq_len(n_persons), each = n_occasions),
                  occasion = rep(seq_len(n_occasions), times = n_persons), items)

classes <- multilca(esm, vars = colnames(items), id = "person", time = "occasion",
                    n_profiles = 2, n_group_classes = 1, n_starts = 10, seed = 1)
moves <- lta(esm, vars = colnames(items), categorical = colnames(items), id = "person",
             time = "occasion", n_profiles = 2, n_starts = 10, seed = 1)

cat("\ntruth: staying probability 0.80 in both states; item agreement 0.75\n")
cat("\nlatent class model, transitions counted from assigned classes:\n")
print(round(get_tna(classes)$weights, 3))
cat("\nlatent transition model, estimated transitions:\n")
print(round(get_tna(moves)$weights, 3))
assigned_lca <- get_results(classes, "assignments")
assigned_lta <- get_results(moves, "assignments")
cat("\ncolumns of the assignment tables:\n")
print(names(assigned_lca))
print(names(assigned_lta))

# Class assignments: the two fits against each other and against the truth.
# With two classes the labels either agree or are swapped.
agreement <- function(first, second) {
  same <- mean(as.integer(factor(first)) == as.integer(factor(second)))
  max(same, 1 - same)
}
compared <- merge(
  transform(assigned_lca, lca_profile = profile, lca_uncertainty = uncertainty),
  transform(assigned_lta, lta_profile = profile, lta_uncertainty = uncertainty),
  by = c("person", "occasion"))
compared <- merge(compared, data.frame(person = esm$person, occasion = esm$occasion,
                                       true_state = state), by = c("person", "occasion"))
stopifnot(nrow(compared) == nrow(esm))
print(with(compared, data.frame(
  occasions = length(true_state),
  lca_correct = agreement(lca_profile, true_state),
  lta_correct = agreement(lta_profile, true_state),
  lca_lta_same = agreement(lca_profile, lta_profile),
  lca_mean_uncertainty = mean(lca_uncertainty),
  lta_mean_uncertainty = mean(lta_uncertainty))), row.names = FALSE)

# Whether the two fits can be put side by side with the package's own verbs.
print(BIC(classes, moves))
print(tryCatch(compare_models(classes, moves),
               error = function(condition) class(condition)))
