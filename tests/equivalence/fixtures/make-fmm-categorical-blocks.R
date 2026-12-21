# Writes fixtures/fmm-categorical-blocks-randomlca.json from the kit
# equivalence/lca-level2/ (gitignored; the verification material of
# fmm(categorical =, blocks =), the random-effect latent class model with a
# second level). Nothing here fits a model: the reference fits are read from
#
#   randomlca/symptoms-p0.1-q<Q>.rds  randomLCA 1.1.5, randomLCA(symptoms[, 1:16],
#                                  freq = Freq, nclass = 2, random = TRUE,
#                                  level2 = TRUE, level2size = 4,
#                                  constload = FALSE, penalty = 0.1,
#                                  quadpoints = Q), its help page's example
#                                  (Q = 21) and the same with Q = 41, written
#                                  by randomlca/run-symptoms.R. Its estimates
#                                  maximize a penalized likelihood: each case
#                                  stores the point and randomLCA's
#                                  unpenalized log likelihood at it, for a
#                                  check of the integral, not of a maximum;
#   randomlca/simulated-q21.rds    the kit's simulated data (generate.R,
#                                  n = 1000): design A with constload = FALSE
#                                  and design B (one loading) with
#                                  constload = TRUE, penalty = 0, written by
#                                  randomlca/run-simulated.R. On design B
#                                  randomLCA stops at a lower point from its
#                                  own starts (kept as a case for the
#                                  integral);
#   randomlca/simulated-b-from-latents-q21.rds  randomLCA's fitting routine
#                                  (fitAdaptRandom2(), calcSE = TRUE) started
#                                  at latents' maximum of design B, written by
#                                  randomlca/run-from-latents.R;
#   randomlca/simulated-c-q21.rds  the kit's third data set (design C,
#                                  n = 1000, whole blocks missing), constload
#                                  = FALSE, penalty = 0, written by
#                                  randomlca/run-missing.R (2026-12-21): from
#                                  randomLCA's own starts, which stop at a
#                                  lower point (kept as a case for the
#                                  integral), and its fitting routine started
#                                  at the maximum Mplus 9.1.1 and Latent GOLD
#                                  6.1 report.
#
# Each reference is put on fmm()'s scale: thresholds are minus randomLCA's
# outcome logits, the profile logit is its class logit, a loading is its
# lambda (signs turned so that the loadings sum to a positive number, as
# fmm() reports them), the log block variance is 2 log taucoef; with one
# loading (constload = TRUE, fmm()'s Rasch loadings) the log factor variance
# is 2 log lambda and the log block variance 2 log lambda + 2 log taucoef.
# Standard errors on that scale are the delta method's from the inverse of
# randomLCA's Hessian (nlm's, of minus its log likelihood; with
# penalty = 0, of the likelihood itself).
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-fmm-categorical-blocks.R
kit <- file.path("equivalence", "lca-level2")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/lca-level2 is present" =
            file.exists(file.path(kit, "randomlca", "symptoms-p0.1-q21.rds")),
          "the 41-point symptoms reference is present" =
            file.exists(file.path(kit, "randomlca", "symptoms-p0.1-q41.rds")))
data_files <- c(symptoms = "symptoms.dat", simulated_a = "simulated-a.dat", simulated_b = "simulated-b.dat",
                simulated_c = "simulated-c.dat")
data_paths <- file.path("tests", "equivalence", "data",
                        paste0("fmm-categorical-blocks-", data_files))
invisible(file.copy(file.path(kit, "data", data_files), data_paths, overwrite = TRUE))
names(data_paths) <- names(data_files)

# randomLCA's estimates and their covariance on fmm()'s scale.
on_fmm_scale <- function(fit, items, first_block, constant) {
  n_class <- fit$nclass
  n_items <- length(items)
  estimate <- fit$fit$estimate
  covariance <- solve(fit$fit$hessian)
  n_lambda <- length(fit$lambdacoef)
  transform <- function(point) {
    logit <- point[seq_len(n_class - 1L)]
    outcome <- point[n_class - 1L + seq_len(n_class * n_items)]
    lambda <- point[n_class - 1L + n_class * n_items + seq_len(n_lambda)]
    log_tau <- point[length(point)]
    if (constant) {
      c(logit, -outcome, 2 * log(abs(lambda)), 2 * log(abs(lambda)) + 2 * log_tau)
    } else {
      c(logit, -outcome, lambda * sign(sum(fit$lambdacoef)), 2 * log_tau)
    }
  }
  names <- c("logit.profile_2",
             sprintf("threshold.profile_%d.%s.1", rep(seq_len(n_class), n_items),
                     rep(items, each = n_class)),
             if (constant) "log_factor_variance.shared" else
               sprintf("loading.shared.%s", first_block),
             "log_block_variance.shared")
  value <- transform(estimate)
  jacobian <- vapply(seq_along(estimate), function(j) {
    h <- 1e-6 * max(1, abs(estimate[j]))
    up <- estimate
    down <- estimate
    up[j] <- up[j] + h
    down[j] <- down[j] - h
    (transform(up) - transform(down)) / (2 * h)
  }, numeric(length(value)))
  # A negative variance (randomLCA's Hessian at a point where an outcome
  # logit runs off, design B from randomLCA's own starts) has no standard
  # error: NA, written as null.
  variances <- diag(jacobian %*% covariance %*% t(jacobian))
  list(estimates = stats::setNames(as.list(value), names),
       standard_errors = stats::setNames(as.list(ifelse(variances >= 0, sqrt(pmax(variances, 0)), NA_real_)),
                                         names))
}
reference_case <- function(entry, items, blocks, data_path, source, constant = FALSE) {
  fit <- entry$fit
  scale <- on_fmm_scale(fit, items, blocks[[1L]], constant)
  margins <- entry$margprob
  list(source = source, data = data_path, log_likelihood = fit$logLik,
       penalized_log_likelihood = fit$penlogLik, n_parameters = length(fit$fit$estimate), class_probabilities = as.list(fit$classp),
       nlm_code = fit$fit$code, elapsed_seconds = unname(entry$elapsed[["elapsed"]]),
       estimates = scale$estimates, standard_errors = scale$standard_errors,
       # calcMargProb(): each class's probability of a response, averaged
       # over both random effects (51 x 51 Gauss-Hermite points), by item.
       marginal_probabilities = stats::setNames(
         as.list(margins$outcomep),
         sprintf("profile_%s.%s", margins$class,
                 items[(as.integer(margins$block) - 1L) * length(blocks[[1L]]) +
                         as.integer(margins$outcome)])))
}
symptoms_q21 <- readRDS(file.path(kit, "randomlca", "symptoms-p0.1-q21.rds"))
symptoms_q41 <- readRDS(file.path(kit, "randomlca", "symptoms-p0.1-q41.rds"))
symptom_items <- names(utils::read.table(data_paths[["symptoms"]], header = TRUE, nrows = 1))
simulated <- readRDS(file.path(kit, "randomlca", "simulated-q21.rds"))
from_latents <- readRDS(file.path(kit, "randomlca", "simulated-b-from-latents-q21.rds"))
items_a <- names(utils::read.table(data_paths[["simulated_a"]], header = TRUE, nrows = 1))
items_b <- names(utils::read.table(data_paths[["simulated_b"]], header = TRUE, nrows = 1))
missing <- readRDS(file.path(kit, "randomlca", "simulated-c-q21.rds"))
items_c <- names(utils::read.table(data_paths[["simulated_c"]], header = TRUE, nrows = 1))
blocks_of <- function(items, size) unname(split(items, rep(seq_len(length(items) / size), each = size)))
symptoms_call <- "randomLCA(symptoms[, 1:16], freq = symptoms$Freq, nclass = 2, random = TRUE, level2 = TRUE, level2size = 4, constload = FALSE, penalty = 0.1, quadpoints = %d, cores = 1, seed = 20261213)"
cases <- list(
  symptoms_q21 = reference_case(symptoms_q21, symptom_items, blocks_of(symptom_items, 4L),
                                data_paths[["symptoms"]], sprintf(symptoms_call, 21L)),
  symptoms_q41 = reference_case(symptoms_q41, symptom_items, blocks_of(symptom_items, 4L),
                                data_paths[["symptoms"]], sprintf(symptoms_call, 41L)),
  simulated_free = reference_case(simulated$free, items_a, blocks_of(items_a, 3L),
                                  data_paths[["simulated_a"]],
                                  "randomLCA(data, nclass = 2, random = TRUE, level2 = TRUE, level2size = 3, constload = FALSE, penalty = 0, quadpoints = 21, cores = 1, seed = 20261213)"),
  simulated_constant = reference_case(from_latents, items_b, blocks_of(items_b, 2L),
                                      data_paths[["simulated_b"]],
                                      "randomLCA:::fitAdaptRandom2(patterns, freq, nclass = 2, calcSE = TRUE, start = latents' maximum, gh = norm.gauss.hermite(21), constload = TRUE, level2size = 2, penalty = 0)",
                                      constant = TRUE),
  simulated_constant_own_starts = reference_case(simulated$constant, items_b, blocks_of(items_b, 2L),
                                                 data_paths[["simulated_b"]],
                                                 "randomLCA(data, nclass = 2, random = TRUE, level2 = TRUE, level2size = 2, constload = TRUE, penalty = 0, quadpoints = 21, cores = 1, seed = 20261213)",
                                                 constant = TRUE),
  simulated_missing = reference_case(missing$started, items_c, blocks_of(items_c, 3L),
                                     data_paths[["simulated_c"]],
                                     "randomLCA:::fitAdaptRandom2(patterns, freq, nclass = 2, calcSE = TRUE, start = the maximum of Mplus 9.1.1 and Latent GOLD 6.1, gh = norm.gauss.hermite(21), constload = FALSE, level2size = 3, penalty = 0)"),
  simulated_missing_own_starts = reference_case(missing$own, items_c, blocks_of(items_c, 3L),
                                                data_paths[["simulated_c"]],
                                                "randomLCA(data, nclass = 2, random = TRUE, level2 = TRUE, level2size = 3, constload = FALSE, penalty = 0, quadpoints = 21, cores = 1, seed = 20261213)"))
fixture <- list(
  provenance = list(
    program = "randomLCA", version = simulated$version,
    generated_by = "tests/equivalence/fixtures/make-fmm-categorical-blocks.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(data_paths), function(path) {
      list(path = path, sha256 = unname(tools::sha256sum(path)))
    }),
    source = "equivalence/lca-level2/randomlca/run-symptoms.R 21 0.1, run-symptoms.R 41 0.1, run-simulated.R 21, run-from-latents.R and run-missing.R"),
  cases = cases)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "fmm-categorical-blocks-randomlca.json"),
                     digits = NA, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
cat("wrote", length(cases), "cases\n")
