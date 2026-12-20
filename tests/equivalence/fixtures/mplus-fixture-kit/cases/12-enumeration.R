# Class enumeration of a profile model: 1 to 5 profiles on ten continuous
# indicators (n = 600, three profiles simulated), variances equal across
# profiles (Mplus's default, latents' model = "EEI"), one Mplus input per
# number of profiles with OUTPUT: TECH11 TECH14 (from two profiles on).
# latents: enumerate_lpa() over the same numbers of profiles, the
# Vuong-Lo-Mendell-Rubin and adjusted LMR tests of get_results(grid, "lmr"),
# and bootstrap_lrt() of each number of profiles against one fewer.
# The Demo twin `enumeration-small` enumerates 1 to 4 profiles on the first
# six indicators of the same data.
#
# A profile model rather than a binary latent class model: the
# Lo-Mendell-Rubin test was derived for normal mixtures, and over-extracted
# binary class models put item probabilities on the boundary, where Mplus
# fixes logit thresholds at +-15 while latents bounds the probabilities, so
# the larger models would not be the same model in both programs.
#
# Compared, for every number of profiles: log likelihood, free parameters,
# AIC, BIC, SABIC, entropy and the profile means and variances (classes
# paired by their whole mean vectors, which stays unambiguous in
# over-extracted models). TECH11 and TECH14, for every number of profiles
# against one fewer:
# - deterministic, at the printed place: the H0 log likelihood (Mplus
#   re-estimates the model with one profile fewer, starting from the larger
#   one with its first class deleted, K-1STARTS and LRTSTARTS random starts;
#   latents' is the enumeration's fit), 2 times the log likelihood
#   difference, the difference in the number of parameters, and the adjusted
#   LMR statistic;
# - qualitative, the decision at the 5% level: the VLMR and adjusted LMR
#   p-values (Mplus's reference weights follow another construction than
#   Vuong's, which latents implements as Latent GOLD does; their means, SDs
#   and p-values differ, equivalence/test-features-vlmr.R) and the bootstrap
#   p-value (both programs simulate it: Mplus from LRTBOOTSTRAP = 50 draws,
#   latents from 49; neither p-value is an exact quantity). Measured on the
#   twin, 3 against 4 profiles: Mplus's VLMR reference mean 28.486, SD
#   28.375, p 0.676 (adjusted 0.684), latents' 10.54, 7.40, p 0.295 (0.307),
#   bootstrap p 0.74 and 0.64; at 1 vs 2 and 2 vs 3 every p-value is below
#   0.001 in both programs, except latents' bootstrap p at its floor, 0.02
#   for 49 draws.
#
# Convergence: Mplus runs at the criteria of the LTA cases (LOGCRITERION
# 1e-10, RLOGCRITERION 1e-12, MCONVERGENCE 1e-9) and latents at tol = 1e-12.
# Measured on the twin's four-profile model, a flat over-extracted
# likelihood: latents at tol = 1e-10 stopped 1.3e-4 short of the maximum in
# two means (y3 of one profile -0.54540 against -0.54550, y5 of another
# -0.29861 against -0.29847; log likelihood equal to 1e-6), flipping their
# printed digits; at 1e-12 every mean is within 1.6e-5 of Mplus's at the
# tight criteria (OPTSEED rerun, saved results). One of those means,
# -0.54550135, lies 1.4e-6 past a rounding boundary, so the means and
# variances are compared with Mplus's saved results (eight significant
# digits), at the printed tolerance.

enumeration_case <- function(size = c("full", "demo")) {
  size <- match.arg(size)
  indicators <- paste0("y", seq_len(if (size == "full") 10L else 6L))
  max_profiles <- if (size == "full") 5L else 4L
  id <- if (size == "full") "enumeration" else "enumeration-small"

  simulate <- function() {
    with_seed(112L, {
      n <- 600L
      class <- sample(1:3, n, replace = TRUE, prob = c(0.45, 0.35, 0.2))
      means <- rbind(rep(0, 10L), c(1.5, 1.5, 1, 0.5, 0, 0, 1, 1.2, 0.3, 0.8),
                     c(0.5, -1, 1.5, 1.5, 1, 2, -0.5, 0.4, 1.5, 1.2))
      values <- round(means[class, ] + matrix(stats::rnorm(n * 10L), n), 6)
      colnames(values) <- paste0("y", 1:10)
      as.data.frame(values[, indicators])
    })
  }

  model <- function(k) {
    tests <- k > 1L
    \(names) mplus_input(
      title = sprintf("%s, %d profiles", id, k),
      names = names, use = indicators,
      variable = sprintf("CLASSES = c(%d);", k),
      # One profile has a single maximum: no random starts (with 400 starts
      # at these criteria the one-profile run took 5 min on the Demo; the
      # four-profile run with TECH11 and TECH14 takes 13 s).
      analysis = c("TYPE = MIXTURE;", "ESTIMATOR = MLR;",
                   # Five profiles over-extract and have many local maxima:
                   # with 400 100 starts Mplus's best (-9032.127, replicated)
                   # was 1.383 under the maximum latents found from 50 starts
                   # (2026-12-20), so that run gets five times the starts.
                   if (tests) c(if (k >= 5L) "STARTS = 2000 500;" else "STARTS = 400 100;",
                                "K-1STARTS = 200 50;",
                                "LRTSTARTS = 0 0 40 10;", "LRTBOOTSTRAP = 50;")
                   else "STARTS = 0;",
                   "PROCESSORS = 1;", "LOGCRITERION = 0.0000000001;",
                   "RLOGCRITERION = 0.000000000001;", "MCONVERGENCE = 0.000000001;",
                   "MITERATIONS = 5000;"),
      model = "%OVERALL%", output = if (tests) "TECH1 TECH11 TECH14" else "TECH1")
  }
  models <- stats::setNames(lapply(seq_len(max_profiles), model),
                            sprintf("k%d", seq_len(max_profiles)))

  fit <- function(data) {
    # tol = 1e-12: at 1e-10 the over-extracted four-profile model of the
    # twin stopped 1.3e-4 short in two means (log likelihood equal to 1e-6),
    # enough to flip a printed digit; at 1e-12 it is within 1.6e-5 of
    # Mplus's estimates at the criteria above (see header).
    grid <- latents::enumerate_lpa(data, indicators, n_profiles = seq_len(max_profiles),
                                   model = "EEI", n_starts = 50, seed = 1, tol = 1e-12,
                                   max_iter = 100000)
    candidate <- \(k) latents::get_candidate(grid, sprintf("profiles%d", k))
    # Each bootstrap on one core; its p-value is compared qualitatively only.
    bootstrap <- lapply(seq_len(max_profiles)[-1L], \(k)
      as.data.frame(latents::bootstrap_lrt(candidate(k - 1L), candidate(k), data = data,
                                           iter = 49, n_starts = 5, seed = 1)))
    list(grid = grid, fits = lapply(seq_len(max_profiles), candidate),
         lmr = as.data.frame(latents::get_results(grid, "lmr")),
         bootstrap = do.call(rbind, bootstrap))
  }

  compare <- function(outputs, fits, data) {
    rows <- lapply(seq_len(max_profiles), \(k) {
      output <- outputs[[sprintf("k%d", k)]]
      rbind(compare_profiles(output, fits$fits[[k]], k, indicators),
            if (k > 1L) compare_tests(output, fits, k))
    })
    do.call(rbind, rows)
  }

  mplus_fixture(
    id = id,
    title = sprintf("LPA enumeration, 1 to %d profiles on %d indicators, TECH11 and TECH14",
                    max_profiles, length(indicators)),
    covers = c("enumerate_lpa(model = \"EEI\")", "get_results(grid, \"lmr\")",
               "bootstrap_lrt()", "get_entropy()"),
    demo = size == "demo", data = simulate, models = models, fit = fit, compare = compare)
}

# One number of profiles: fit summary and the profile means and variances.
compare_profiles <- function(output, fit, k, indicators) {
  summary <- mplus_summary(output)
  criteria <- latents::get_results(fit, "information_criteria")
  label <- sprintf("%d profiles", k)
  entropy <- if (k > 1L) {
    ours <- latents::get_entropy(fit)
    compare_rows(sprintf("%s, entropy", label), output$summaries$Entropy,
                 ours$relative_entropy[ours$level == "individuals"], decimals = 3)
  }
  fit_rows <- rbind(
    compare_rows(sprintf("%s, log likelihood", label), summary[["log_likelihood"]],
                 criteria$log_likelihood, decimals = 3),
    compare_rows(sprintf("%s, free parameters", label), summary[["parameters"]],
                 criteria$n_parameters, decimals = 0),
    compare_rows(sprintf("%s, %s", label, c("AIC", "BIC", "sample-size adjusted BIC")),
                 c(output$summaries$AIC, output$summaries$BIC, output$summaries$aBIC),
                 c(criteria$aic, criteria$bic_groups, criteria$sabic_groups), decimals = 3),
    entropy)
  theirs <- mplus_saved_moments(output, indicators)
  ours <- as.data.frame(latents::get_results(fit, "profiles"))
  pairs <- pair_by_means(theirs[theirs$parameter == "mean", ], ours)
  # Against the saved estimates (eight significant digits), at the printed
  # tolerance: the twin's four-profile maximum has a mean of y3 at
  # -0.54550135, 1.4e-6 past a rounding boundary, so its printed -0.546
  # could not be met by an estimate converged to 1.5e-5 on the other side
  # (-0.54549; see header). The saved values take the printing out.
  moment_rows <- lapply(seq_len(nrow(theirs)), \(i) {
    row <- theirs[i, ]
    match <- ours[ours$profile == pairs[[as.character(row$class)]] & ours$indicator == row$term, ]
    stopifnot("one latents profile row for each Mplus parameter" = nrow(match) == 1L)
    compare_rows(sprintf("%s, class %d, %s %s", label, row$class, row$term, row$parameter),
                 row$est, match[[row$parameter]], decimals = 3,
                 basis = "saved results, printed tolerance")
  })
  rbind(fit_rows, do.call(rbind, moment_rows))
}

# Mplus's profile means and variances from its saved results (SAVEDATA:
# RESULTS, eight significant digits, in TECH1 order), numbered by TECH1's NU
# and THETA of each class. Returns class, parameter, term, est.
mplus_saved_moments <- function(output, indicators) {
  saved <- scan(sub("[.]out$", "-results.dat", attr(output, "filename")), quiet = TRUE)
  specification <- output$tech1$parameterSpecification
  classes <- grep("^LATENT[.]CLASS[.][0-9]+$", names(specification), value = TRUE)
  # A one-class model has a single, unnumbered block.
  blocks <- if (length(classes)) specification[classes] else list(specification)
  rows <- lapply(seq_along(blocks), \(k) {
    terms <- toupper(indicators)
    means <- unlist(blocks[[k]]$nu[1, terms])
    variances <- diag(as.matrix(blocks[[k]]$theta[terms, terms]))
    stopifnot("TECH1 numbers every mean and variance" = all(c(means, variances) > 0))
    data.frame(class = k, parameter = rep(c("mean", "variance"), each = length(terms)),
               term = rep(indicators, 2L), est = saved[c(means, variances)])
  })
  do.call(rbind, rows)
}

# Pair Mplus's classes with latents' profiles by the whole vector of means:
# the permutation with the smallest summed squared difference (at most 5!
# orders), so that two profiles with close means of one indicator in an
# over-extracted model are still told apart.
# Returns, named by Mplus class, the latents profile number.
pair_by_means <- function(theirs, ours) {
  classes <- sort(unique(theirs$class))
  profiles <- sort(unique(as.integer(ours$profile)))
  stopifnot("as many profiles as Mplus classes" = length(classes) == length(profiles))
  theirs_matrix <- tapply(theirs$est, list(theirs$class, theirs$term), identity)
  ours_matrix <- tapply(ours$mean, list(ours$profile, ours$indicator), identity)
  ours_matrix <- ours_matrix[, colnames(theirs_matrix), drop = FALSE]
  orders <- permutations(length(classes))
  cost <- vapply(orders, \(order) sum((theirs_matrix - ours_matrix[order, , drop = FALSE])^2),
                 numeric(1))
  best <- orders[[which.min(cost)]]
  stats::setNames(as.integer(rownames(ours_matrix)[best]), rownames(theirs_matrix))
}

# Every ordering of 1..k, as a list of integer vectors.
permutations <- function(k) {
  if (k <= 1L) return(list(seq_len(k)))
  unlist(lapply(seq_len(k), \(first) lapply(permutations(k - 1L), \(rest)
    c(first, setdiff(seq_len(k), first)[rest]))), recursive = FALSE)
}

# TECH11 and TECH14 of k profiles against k - 1.
compare_tests <- function(output, fits, k) {
  tech11 <- mplus_tech11(output$output)
  tech14 <- mplus_tech14(output$output)
  stopifnot("TECH11 and TECH14 test k - 1 against k" =
              tech11$null == k - 1L && tech14$null == k - 1L)
  lmr <- fits$lmr[fits$lmr$direction == "profiles" & fits$lmr$n_profiles == k, ]
  bootstrap <- fits$bootstrap[fits$bootstrap$alternative_profiles == k, ]
  stopifnot("one LMR row and one bootstrap row" = nrow(lmr) == 1L && nrow(bootstrap) == 1L)
  null_likelihood <- latents::get_results(fits$fits[[k - 1L]],
                                          "information_criteria")$log_likelihood
  label <- sprintf("%d vs %d profiles", k - 1L, k)
  decision <- \(p) as.numeric(p < 0.05)
  qualitative <- "decision at 5% only (see header)"
  rbind(
    compare_rows(sprintf("%s, TECH11 H0 log likelihood", label), tech11$h0, null_likelihood,
                 decimals = 3),
    compare_rows(sprintf("%s, TECH11 2 times the log likelihood difference", label),
                 tech11$lr, lmr$lr, decimals = 3),
    compare_rows(sprintf("%s, TECH11 difference in parameters", label), tech11$parameters,
                 lmr$parameters_added, decimals = 0),
    compare_rows(sprintf("%s, TECH11 adjusted LMR statistic", label), tech11$adjusted,
                 lmr$adjusted_lr, decimals = 3),
    compare_rows(sprintf("%s, TECH11 VLMR p < 0.05", label), decision(tech11$p),
                 decision(lmr$vlmr_p), decimals = 0, basis = qualitative),
    compare_rows(sprintf("%s, TECH11 adjusted LMR p < 0.05", label), decision(tech11$adjusted_p),
                 decision(lmr$almr_p), decimals = 0, basis = qualitative),
    compare_rows(sprintf("%s, TECH14 H0 log likelihood", label), tech14$h0, null_likelihood,
                 decimals = 3),
    compare_rows(sprintf("%s, TECH14 2 times the log likelihood difference", label),
                 tech14$lr, bootstrap$statistic, decimals = 3),
    compare_rows(sprintf("%s, TECH14 difference in parameters", label), tech14$parameters,
                 fits$fits[[k]]$n_parameters - fits$fits[[k - 1L]]$n_parameters, decimals = 0),
    compare_rows(sprintf("%s, TECH14 bootstrap p < 0.05", label), decision(tech14$p),
                 decision(bootstrap$p_value), decimals = 0, basis = qualitative))
}

# The value at the end of the first line of `section` matching `pattern`.
printed_number <- function(section, pattern) {
  line <- grep(pattern, section, value = TRUE)[1L]
  stopifnot("the output prints the value" = !is.na(line))
  as.numeric(utils::tail(strsplit(trimws(line), " +")[[1L]], 1L))
}

# TECHNICAL 11: the VLMR test ("VUONG-LO-MENDELL-RUBIN LIKELIHOOD RATIO
# TEST FOR k - 1 (H0) VERSUS k CLASSES") and the adjusted LMR test.
mplus_tech11 <- function(lines) {
  start <- grep("^TECHNICAL 11 OUTPUT$", lines)
  stopifnot("the output has TECH11" = length(start) == 1L)
  section <- lines[start:grep("^TECHNICAL 14 OUTPUT$|^RESULTS SAVING INFORMATION$", lines)[1]]
  heading <- grep("VUONG-LO-MENDELL-RUBIN LIKELIHOOD RATIO TEST FOR", section, value = TRUE)
  adjusted <- section[grep("LO-MENDELL-RUBIN ADJUSTED LRT TEST", section):length(section)]
  list(null = as.integer(sub("^.*TEST FOR ([0-9]+) \\(H0\\).*$", "\\1", heading)),
       h0 = printed_number(section, "H0 Loglikelihood Value"),
       lr = printed_number(section, "2 Times the Loglikelihood Difference"),
       parameters = printed_number(section, "Difference in the Number of Parameters"),
       mean = printed_number(section, "^ +Mean "),
       sd = printed_number(section, "Standard Deviation"),
       p = printed_number(section, "P-Value"),
       adjusted = printed_number(adjusted, "Value"),
       adjusted_p = printed_number(adjusted, "P-Value"))
}

# TECHNICAL 14: the parametric bootstrapped likelihood ratio test.
mplus_tech14 <- function(lines) {
  start <- grep("^TECHNICAL 14 OUTPUT$", lines)
  stopifnot("the output has TECH14" = length(start) == 1L)
  section <- lines[start:length(lines)]
  heading <- grep("PARAMETRIC BOOTSTRAPPED LIKELIHOOD RATIO TEST FOR", section, value = TRUE)
  list(null = as.integer(sub("^.*TEST FOR ([0-9]+) \\(H0\\).*$", "\\1", heading)),
       h0 = printed_number(section, "H0 Loglikelihood Value"),
       lr = printed_number(section, "2 Times the Loglikelihood Difference"),
       parameters = printed_number(section, "Difference in the Number of Parameters"),
       p = printed_number(section, "Approximate P-Value"),
       draws = printed_number(section, "Successful Bootstrap Draws"))
}

cases <- list(enumeration_case("full"), enumeration_case("demo"))
