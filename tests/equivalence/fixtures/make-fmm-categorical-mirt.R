# Writes fixtures/fmm-categorical-mirt.json, a stored reference of
# test-fmm-categorical-reference.R: the mixture IRT model of the Mplus User's
# Guide ex7.27 data (data/fmm-categorical-ex727.dat) fitted by mirt.
#
#   mirt::multipleGroup(items, 1, itemtype = "2PL", dentype = "mixture-2")
#
# Two classes, each a two-parameter logistic model with a standard normal
# trait: the model of fmm(loadings = "varying", factor_variances = "varying",
# categorical = ) in another parameterization (a slope is lambda sqrt(psi),
# an intercept minus the threshold). mirt integrates over 241 fixed points
# on [-8, 8] and its EM stops at a change of 1e-9 in the parameters. A
# mixture has local maxima: the fit is run from `n_starts` random starts
# (GenRandomPars, seeds 1, 2, ...), each on one thread, and the best is
# stored with the number of starts that reached it.
#
# Stored: log likelihood, number of parameters, the class proportions, and
# per class and item the slope `a1` and intercept `d` (mirt's slope-intercept
# form, logit P(u = 1) = a1 theta + d).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-fmm-categorical-mirt.R
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "mirt is installed" = requireNamespace("mirt", quietly = TRUE))
data_path <- file.path("tests", "equivalence", "data", "fmm-categorical-ex727.dat")
items <- paste0("u", 1:8)
responses <- utils::read.table(data_path, header = TRUE)[items]
n_starts <- 6L
fit_from <- function(seed) {
  mirt::multipleGroup(responses, 1, itemtype = "2PL", dentype = "mixture-2",
                      GenRandomPars = TRUE, verbose = FALSE, quadpts = 241, TOL = 1e-9,
                      technical = list(NCYCLES = 20000, set.seed = seed, theta_lim = c(-8, 8)))
}
fits <- lapply(seq_len(n_starts), fit_from)
log_likelihoods <- vapply(fits, function(fit) mirt::extract.mirt(fit, "logLik"), numeric(1))
converged <- vapply(fits, function(fit) mirt::extract.mirt(fit, "converged"), logical(1))
stopifnot("a start converged" = any(converged))
best <- which(converged)[which.max(log_likelihoods[converged])]
fit <- fits[[best]]
classes <- mirt::coef(fit, simplify = TRUE)
item_table <- do.call(rbind, lapply(seq_along(classes), function(class) {
  table <- classes[[class]]$items
  data.frame(class = class, item = rownames(table), a1 = unname(table[, "a1"]),
             d = unname(table[, "d"]))
}))
proportions <- vapply(classes, function(class) class$class_proportion$pi, numeric(1))
jsonlite::write_json(
  list(provenance = list(
    program = "mirt", version = as.character(utils::packageVersion("mirt")),
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-mirt.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = data_path, sha256 = unname(tools::sha256sum(data_path)))),
    source = paste("mirt::multipleGroup(u1-u8, 1, itemtype = '2PL', dentype = 'mixture-2',",
                   "quadpts = 241, theta_lim = c(-8, 8), TOL = 1e-9), the best of",
                   n_starts, "random starts")),
    log_likelihood = log_likelihoods[[best]],
    n_parameters = mirt::extract.mirt(fit, "nest"),
    n_starts = n_starts,
    start_log_likelihoods = log_likelihoods,
    n_best_replicated = sum(abs(log_likelihoods - log_likelihoods[[best]]) < 1e-3),
    class_proportions = unname(proportions),
    items = item_table),
  file.path("tests", "equivalence", "fixtures", "fmm-categorical-mirt.json"),
  auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
