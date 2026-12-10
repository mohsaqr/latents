# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# sensitivity(resample = "bootstrap") against fpc (Hennig 2007): ledger row
# BEY-01, kit equivalence/beyond/stability/ (README there). The stored
# reference, fixtures/stability-oracle.rds, was written by that kit's oracle.R
# with fpc 2.2.15 and mclust (noisemclustCBI, VVI): 200 clusterboot()
# resamples of three cases (srl with K = 3; a simulated three-class VVI set
# with K = 3, and with K = 4, one class spurious), the index vectors, mclust's
# partition of each resample, the clujaccard() values and clusterboot()'s
# summaries. Nothing here reruns fpc.
#
# Tolerances, fixed in the kit README before either side was run:
# * T1: latents' Jaccard code on the saved partitions = clujaccard(), exactly.
# * P: latents' reference fit and mclust's partition agree (each class's best
#   Jaccard >= 0.95); otherwise T2 is recorded as not comparable.
# * T2: latents' own refits of the same resamples, mean Jaccard per class
#   within 4 * sqrt(s_L^2 / B_L + s_F^2 / B_F) of clusterboot()'s bootmean.
# * T2b: dissolution and recovery rates within 4 * sqrt(p (1 - p) (1/B_L + 1/B_F)),
#   p pooled; equal when p is 0 or 1.
# * T3: simulated K = 3, every class >= 0.85; K = 4, some class <= 0.6.

oracle <- reference_fixture("fixtures/stability-oracle.rds")
cases <- oracle$cases

# Each latents class's best mclust class on the full data, with that Jaccard.
pair_with_mclust <- function(fit, case) {
  n_mclust <- max(case$reference_partition)
  # overlap[k, j]: Jaccard of latents class k with mclust class j.
  overlap <- vapply(seq_len(n_mclust), function(j) {
    vapply(seq_len(fit$n_profiles), function(k) {
      in_k <- fit$subject_profiles == k
      in_j <- case$reference_partition == j
      sum(in_k & in_j) / sum(in_k | in_j)
    }, numeric(1))
  }, numeric(fit$n_profiles))
  data.frame(latents = seq_len(fit$n_profiles),
             mclust = max.col(overlap, ties.method = "first"),
             jaccard = apply(overlap, 1L, max))
}

latents_fit <- function(case) {
  quietly(lpa(case$data, case$vars, n_profiles = case$K, model = "VVI",
              n_starts = 10L, seed = 1L))
}

test_that("T1: latents' Jaccard reproduces fpc::clujaccard() on the saved resamples", {
  invisible(lapply(names(cases), function(name) {
    case <- cases[[name]]
    n_reference <- nrow(case$jaccard)
    actual <- vapply(seq_len(case$B), function(b) {
      distinct <- unique(case$indices[[b]])
      latents:::.latents_class_jaccard(case$reference_partition[distinct], case$partitions[[b]],
                                       n_reference, max(case$partitions[[b]]))
    }, numeric(n_reference))
    expect_identical(unname(actual), unname(case$jaccard))
    # T0, as oracle.R checked it when the fixture was written: clusterboot()'s
    # own per-resample values are the clujaccard() values.
    expect_identical(unname(case$bootresult), unname(case$jaccard))
    expect_reference(as.vector(actual), as.vector(case$jaccard), reference = oracle,
                     covers = "sensitivity()", authority = "open-source",
                     quantity = sprintf("%s: Jaccard of each class with its best match, per resample (K x 200)", name),
                     tolerance = 0, measure = "absolute",
                     note = "Package side: .latents_class_jaccard(), the statistic of sensitivity(resample = 'bootstrap'), on fpc's saved resample partitions; reference: fpc::clujaccard(zerobyzero = 0), maximum over the resample's clusters, as clusterboot() computes it.")
  }))
})

test_that("T2: latents' refits of the same resamples agree with clusterboot()", {
  skip_on_cran()
  invisible(lapply(names(cases), function(name) {
    case <- cases[[name]]
    fit <- latents_fit(case)
    pairing <- pair_with_mclust(fit, case)
    if (any(pairing$jaccard < 0.95) || anyDuplicated(pairing$mclust) > 0L) {
      expect_not_comparable(fit$log_likelihood, NA_real_, reference = oracle,
                            covers = "sensitivity()", authority = "open-source",
                            quantity = sprintf("%s: mean Jaccard per class", name),
                            reason = sprintf("Precondition P failed: latents' and mclust's reference partitions differ (best Jaccards %s).",
                                             toString(round(pairing$jaccard, 3))))
      return(invisible(NULL))
    }
    set.seed(20261210)
    replicates <- quietly(latents:::.sensitivity_bootstrap_jaccard(
      fit, NULL, case$B, NULL, NULL, NULL, 1L, draws = case$indices))
    ours <- replicates$jaccard
    theirs <- t(case$bootresult)[, pairing$mclust, drop = FALSE]
    n_ours <- nrow(ours)
    n_theirs <- nrow(theirs)
    invisible(lapply(seq_len(fit$n_profiles), function(k) {
      bound <- 4 * sqrt(stats::var(ours[, k]) / n_ours + stats::var(theirs[, k]) / n_theirs)
      expect_reference(mean(ours[, k]), unname(case$bootmean[pairing$mclust[k]]),
                       reference = oracle, covers = "sensitivity()", authority = "open-source",
                       quantity = sprintf("%s: mean Jaccard of class %d over the 200 resamples", name, k),
                       tolerance = bound, measure = "absolute",
                       note = "Tolerance 4 * sqrt(s_L^2/B_L + s_F^2/B_F) (kit README, T2); both sides refit the same resamples, latents with lpa(model = 'VVI') and its own starts, fpc with mclust's hierarchical start.")
      rates <- list(
        dissolution = list(ours = mean(ours[, k] <= 0.5),
                           theirs = unname(case$bootbrd[pairing$mclust[k]]) / n_theirs),
        recovery = list(ours = mean(ours[, k] > 0.75),
                        theirs = unname(case$bootrecover[pairing$mclust[k]]) / n_theirs))
      invisible(lapply(names(rates), function(rate) {
        pooled <- (rates[[rate]]$ours * n_ours + rates[[rate]]$theirs * n_theirs) / (n_ours + n_theirs)
        expect_reference(rates[[rate]]$ours, rates[[rate]]$theirs,
                         reference = oracle, covers = "sensitivity()", authority = "open-source",
                         quantity = sprintf("%s: %s rate of class %d", name, rate, k),
                         tolerance = 4 * sqrt(pooled * (1 - pooled) * (1 / n_ours + 1 / n_theirs)),
                         measure = "absolute",
                         note = "Tolerance 4 * sqrt(p(1 - p)(1/B_L + 1/B_F)), p pooled; 0 when p is 0 or 1 (kit README, T2b).")
      }))
    }))
  }))
})

test_that("T3: true classes are stable and a spurious class is not, in both programs", {
  skip_on_cran()
  three <- cases$sim_vvi3
  four <- cases$sim_vvi4
  expect_true(all(three$bootmean >= 0.85))
  expect_lte(min(four$bootmean), 0.6)
  set.seed(1)
  stable <- as.data.frame(sensitivity(latents_fit(three), resample = "bootstrap", iter = 100L))
  set.seed(1)
  spurious <- as.data.frame(quietly(sensitivity(latents_fit(four), resample = "bootstrap",
                                                iter = 100L)))
  expect_true(all(stable$mean_jaccard >= 0.85))
  expect_lte(min(spurious$mean_jaccard), 0.6)
})
