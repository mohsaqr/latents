# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# monte_carlo() over several sample sizes: per sample size and criterion, the
# share of replications in which the criterion chooses each number of
# classes, with a Wilson interval for the share choosing the population's
# number. References:
#
# - stats::prop.test(correct = FALSE), the Wilson (1927) score interval;
# - independent: the shares, counts and per-candidate summaries recounted in
#   base R from the study's own table of fits (get_candidates());
# - Mplus 9.1.1 MONTECARLO on the same populations and sample sizes, 200
#   samples of its own (fixtures/make-monte-carlo-sizes.R): the two programs
#   draw different samples, so the shares agree within Monte Carlo error.
#
# Two populations of two equal classes on two normal indicators with unit
# variances: means (0, 0) and (4, 4) at n = 200 and 400 (design a), means
# (0, 0) and (2.5, 2.5) at n = 100 and 250 (design c). 200 replications each.
#
# Latent GOLD's Monte Carlo options simulate one model's parameters, power of
# Wald and likelihood-ratio tests and bootstrap p-values; it has no study of
# the number of classes chosen by a criterion across sample sizes. No R
# package runs such a study on a stated population with common random
# numbers, and the published tables (Nylund, Asparouhov and Muthen 2007; Tein,
# Coxe and Cham 2013) are of other populations, with replications that are
# not available. Parameter recovery does not apply: the verb returns shares.

mcs_covers <- c("monte_carlo()", "as.data.frame.latents_monte_carlo_sizes()")
mcs_reps <- 200L
mcs_designs <- list(a = list(distance = 4, n = c(200L, 400L), seed = 11L),
                    c = list(distance = 2.5, n = c(100L, 250L), seed = 13L))

# The population at given values: no estimation (max_iter = 0). The carrier
# sample has both classes in it, 75 rows each.
mcs_population <- function(distance) {
  carrier <- withr::with_seed(8, {
    shift <- rep(c(0, distance), each = 75L)
    data.frame(y1 = stats::rnorm(150) + shift, y2 = stats::rnorm(150) + shift)
  })
  lpa(carrier, c("y1", "y2"), n_profiles = 2, model = "EEI", max_iter = 0,
      start = list(means = rbind(c(0, 0), c(distance, distance)),
                   variances = rbind(c(1, 1), c(1, 1)),
                   profile_probabilities = rbind(c(0.5, 0.5)), group_probabilities = 1))
}

# A design's study, kept for the blocks that follow.
mcs_study <- local({
  kept <- list()
  function(name) {
    if (is.null(kept[[name]])) {
      design <- mcs_designs[[name]]
      kept[[name]] <<- quietly(monte_carlo(
        mcs_population(design$distance), n = design$n, reps = mcs_reps, n_classes = 1:3,
        n_starts = 5, seed = design$seed, criteria = c("aic", "bic", "sabic", "icl")))
    }
    kept[[name]]
  }
})

test_that("the interval of a share is stats::prop.test()'s Wilson interval", {
  invisible(lapply(names(mcs_designs), function(name) {
    study <- mcs_study(name)
    wilson <- function(successes, trials) {
      t(vapply(seq_along(successes), function(row) {
        as.numeric(stats::prop.test(successes[[row]], trials[[row]], correct = FALSE)$conf.int)
      }, numeric(2L)))
    }
    power <- as.data.frame(study)
    expected <- wilson(power$n_correct, power$n_valid)
    # The same closed form in another order of operations: 1e-10.
    expect_reference(
      power[c("n", "criterion", "conf_low", "conf_high")],
      data.frame(n = power$n, criterion = power$criterion, conf_low = expected[, 1L],
                 conf_high = expected[, 2L]),
      reference = "stats", covers = mcs_covers,
      quantity = sprintf("95%% interval of the share choosing two classes, design %s", name),
      tolerance = 1e-10, key = c("n", "criterion"))
    best <- get_best(study)
    expected <- wilson(best$chosen, best$n_valid)
    expect_reference(
      best[c("n", "criterion", "n_classes", "conf_low", "conf_high")],
      data.frame(n = best$n, criterion = best$criterion, n_classes = best$n_classes,
                 conf_low = expected[, 1L], conf_high = expected[, 2L]),
      reference = "stats", covers = c(mcs_covers, "get_best()"),
      quantity = sprintf("95%% interval of the share choosing each number of classes, design %s",
                         name),
      tolerance = 1e-10, key = c("n", "criterion", "n_classes"))
  }))
})

test_that("shares and counts are recounted from the table of fits", {
  criteria <- c("aic", "bic", "sabic", "icl")
  invisible(lapply(names(mcs_designs), function(name) {
    study <- mcs_study(name)
    candidates <- get_candidates(study)
    # A replication counts when each of its three candidates is valid; the
    # criterion's choice is the candidate with its smallest value.
    cells <- unique(candidates[c("n", "replication")])
    counted <- do.call(rbind, lapply(seq_len(nrow(cells)), function(index) {
      rows <- candidates[candidates$n == cells$n[[index]] &
                           candidates$replication == cells$replication[[index]], ]
      valid <- nrow(rows) == 3L && all(rows$valid)
      data.frame(n = cells$n[[index]], criterion = criteria, valid = valid,
                 choice = vapply(criteria, function(criterion) {
                   if (valid) rows$n_classes[[which.min(rows[[criterion]])]] else NA_integer_
                 }, integer(1L)))
    }))
    expected <- do.call(rbind, lapply(split(counted, list(counted$n, counted$criterion)),
                                      function(part) {
      n_valid <- sum(part$valid)
      share <- function(k) sum(part$choice == k, na.rm = TRUE) / n_valid
      data.frame(n = part$n[[1L]], criterion = part$criterion[[1L]], share_k1 = share(1L),
                 share_k2 = share(2L), share_k3 = share(3L), under = share(1L),
                 over = share(3L), correct = share(2L),
                 n_correct = sum(part$choice == 2L, na.rm = TRUE), n_valid = n_valid,
                 n_invalid = mcs_reps - n_valid)
    }))
    reference <- paste("independent: per replication the candidate with the smallest value of",
                       "the criterion, counted over the replications, in base R")
    expect_reference(as.data.frame(study), expected, reference = reference, covers = mcs_covers,
                     quantity = sprintf("shares and counts per sample size and criterion, design %s",
                                        name),
                     tolerance = 1e-12, key = c("n", "criterion"))
    # The per-candidate summary: means and the standard deviation over the
    # candidate's valid replications.
    groups <- split(candidates, list(candidates$n, candidates$n_classes))
    summarised <- do.call(rbind, lapply(groups, function(rows) {
      kept <- rows[rows$valid, ]
      data.frame(n = rows$n[[1L]], n_classes = rows$n_classes[[1L]], n_valid = nrow(kept),
                 n_failed = sum(!rows$valid),
                 log_likelihood_mean = mean(kept$log_likelihood),
                 log_likelihood_sd = stats::sd(kept$log_likelihood), aic_mean = mean(kept$aic),
                 bic_mean = mean(kept$bic), sabic_mean = mean(kept$sabic))
    }))
    expect_reference(summary(study), summarised,
                     reference = "independent: means and standard deviations of the table of fits",
                     covers = c("monte_carlo()", "summary.latents_monte_carlo_sizes()"),
                     quantity = sprintf("fit of each candidate across the replications, design %s",
                                        name),
                     tolerance = 1e-10, measure = "relative", key = c("n", "n_classes"))
    # summary() has the share choosing a candidate in one column per criterion.
    sizes <- sort(unique(expected$n))
    chosen <- do.call(rbind, lapply(1:3, function(k) {
      share_of <- function(criterion) {
        part <- expected[expected$criterion == criterion, ]
        part[[sprintf("share_k%d", k)]][match(sizes, part$n)]
      }
      data.frame(n = sizes, n_classes = k, chosen_aic = share_of("aic"),
                 chosen_bic = share_of("bic"), chosen_sabic = share_of("sabic"))
    }))
    expect_reference(summary(study), chosen, reference = reference,
                     covers = c("monte_carlo()", "summary.latents_monte_carlo_sizes()"),
                     quantity = sprintf("share choosing each candidate, per criterion, design %s",
                                        name),
                     tolerance = 1e-12, key = c("n", "n_classes"))
  }))
})

mcs_mplus <- reference_fixture("fixtures/monte-carlo-sizes-mplus.json")

test_that("the shares are those of Mplus 9.1.1 MONTECARLO within Monte Carlo error", {
  stopifnot("the stored study has the replications of this one" = mcs_mplus$reps == mcs_reps)
  invisible(lapply(names(mcs_designs), function(name) {
    power <- as.data.frame(mcs_study(name))
    stored <- mcs_mplus$selection[mcs_mplus$selection$design == name, ]
    invisible(lapply(seq_len(nrow(stored)), function(row) {
      ours <- power[power$n == stored$n[[row]] & power$criterion == stored$criterion[[row]], ]
      stopifnot("one row of the study for the stored one" = nrow(ours) == 1L)
      invisible(lapply(1:3, function(k) {
        count <- stored[[sprintf("chosen_k%d", k)]][[row]]
        valid <- stored$n_valid[[row]]
        # Two independent shares of 200 replications each differ by a standard
        # error of sqrt(2 p (1 - p) / 200). p is Mplus's share with two
        # successes and two failures added (Agresti and Coull 1998), so that a
        # share of 0 or 1 has an error; four standard errors, from the stored
        # counts alone and so fixed before latents' study is run.
        adjusted <- (count + 2) / (valid + 4)
        expect_reference(
          ours[[sprintf("share_k%d", k)]], count / valid, reference = mcs_mplus,
          covers = mcs_covers,
          quantity = sprintf("share choosing %d classes by %s, design %s, n = %d", k,
                             stored$criterion[[row]], name, stored$n[[row]]),
          tolerance = 4 * sqrt(2 * adjusted * (1 - adjusted) / valid),
          note = paste("Different samples in the two programs: agreement within four standard",
                       "errors of the difference of two shares of 200 replications."))
      }))
    }))
  }))
})
