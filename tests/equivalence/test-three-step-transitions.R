# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# A distal outcome of a latent transition, three_step(level = "transitions")
# (R/three-step-transitions.R; ledger row BEY-07), on the five datasets of the
# kit equivalence/three-step-transitions-mplus (its README.md): t1 (600
# persons, 2 occasions, 2 profiles), t2 (300 persons, 4 occasions, 2
# profiles), t3 (500 persons, 3 occasions, 3 profiles: 9 transitions), t4 (the
# data of t2, a binary outcome) and t5 (`course_engagement`, sequences 1 to 5,
# the forum posts of the later sequence). References:
#   independent   step two written out here in base R from the fit's means,
#                 variances and pooled shares: occasion posteriors, modal
#                 profiles, the error matrix D, the pair's matrix D %x% D,
#                 the assigned pairs and the pair shares.
#   Mplus 9.1.1   step three by the manual three-step method with the pair as
#                 the latent class (fixtures/three-step-transitions-mplus.json):
#                 ML with the assigned pair NOMINAL and its logits fixed at
#                 log(D2[c, a] / D2[c, K^2]) and the class logits fixed at the
#                 pair shares, the outcome's variance free by class or equal;
#                 BCH with TRAINING = (BCH) weights. `plain` runs take the
#                 pairs as independent (ML with the observed information; BCH
#                 and the binary outcome under MLR); `cluster` runs are TYPE = COMPLEX with the
#                 person as cluster.
#                 The BCH runs once more with SAVEDATA: RESULTS, which
#                 writes eight digits (kit folder mplus-precise;
#                 fixtures/three-step-transitions-mplus-precise.json).
# Tolerances: step two 1e-10 (pair shares 1e-6: the package's EM stops at a
# change of 1e-10 in a share); Mplus's estimates and standard errors half a
# unit of the last printed place (three decimals) plus 1e-6 of the value;
# the full-precision BCH means and standard errors 1e-6.
#
# The finite-sample factor of the sandwich. `vcov_type = "independent"`
# multiplies the variance by n / (n - 1), n the number of pairs, and
# `"cluster"` by G / (G - 1), G the number of persons
# (`.multilpa_step_clusters()`). Mplus applies G / (G - 1) under TYPE =
# COMPLEX and no factor under plain MLR: on t1, where every person has one
# pair, its two standard errors of a mean are 0.073610826 and 0.073672245,
# whose ratio is sqrt(600 / 599). The comparison with a plain MLR run
# therefore takes the package's standard error times sqrt((n - 1) / n); the
# cluster runs are compared as they are. Without that, five plain BCH errors
# round to another third decimal than Mplus's (kit README, run
# 20261221-000834: 0.14852 against 0.148, whose eight digits are 0.14844148).

transitions_mplus_covers <- "three_step()"
transitions_cases <- list(
  t1 = list(vars = c("y1", "y2", "y3"), k = 2L, outcome = "distal"),
  t2 = list(vars = c("y1", "y2"), k = 2L, outcome = "distal"),
  t3 = list(vars = c("y1", "y2"), k = 3L, outcome = "distal"),
  t4 = list(vars = c("y1", "y2"), k = 2L, outcome = "high"),
  t5 = list(vars = c("y1", "y2", "y3"), k = 2L, outcome = "distal"))

transitions_data <- function(name) {
  data <- utils::read.csv(reference_data(sprintf("data/three-step-transitions-%s.csv", name)))
  if ("high" %in% names(data)) data$high <- factor(data$high)
  data
}

transitions_fits <- lapply(stats::setNames(nm = names(transitions_cases)), function(name) {
  case <- transitions_cases[[name]]
  lta(transitions_data(name), case$vars, "id", n_profiles = case$k, time = "time",
      n_starts = 10, seed = 1, tol = 1e-12)
})

# Step two from the definitions, in base R; nothing of the package's
# three-step code is used.
transitions_step_two <- function(fit, data, vars, k) {
  shares <- colMeans(fit$subject_posteriors)
  density <- vapply(seq_len(k), function(c) {
    Reduce(`*`, lapply(vars, function(v) {
      stats::dnorm(data[[v]], fit$means[c, v], sqrt(fit$variances[c, v]))
    }))
  }, numeric(nrow(data)))
  joint <- sweep(density, 2L, shares, "*")
  posterior <- joint / rowSums(joint)
  modal <- max.col(posterior, ties.method = "first")
  # D[c, a]: the posterior mass of profile c among occasions assigned to a.
  errors <- t(vapply(seq_len(k), function(c) {
    vapply(seq_len(k), function(a) sum(posterior[modal == a, c]), numeric(1)) /
      sum(posterior[, c])
  }, numeric(k)))
  second <- which(duplicated(data$id))
  second <- second[data$time[second] == data$time[second - 1L] + 1L]
  first <- second - 1L
  ratio <- density[first, rep(seq_len(k), each = k), drop = FALSE] *
    density[second, rep(seq_len(k), times = k), drop = FALSE]
  pair_shares <- rep(1 / k^2, k^2)
  # EM for the pair shares with the measurement fixed: each update needs the last.
  for (iteration in seq_len(20000L)) {  # iterative by nature
    weighted <- sweep(ratio, 2L, pair_shares, "*")
    updated <- colMeans(weighted / rowSums(weighted))
    done <- max(abs(updated - pair_shares)) < 1e-14
    pair_shares <- updated
    if (done) break
  }
  list(errors = errors, pair_errors = kronecker(errors, errors),
       assigned = (modal[first] - 1L) * k + modal[second], pair_shares = pair_shares)
}

test_that("step two of a transition outcome is the base R computation", {
  invisible(lapply(names(transitions_cases), function(name) {
    case <- transitions_cases[[name]]
    data <- transitions_data(name)
    fit <- transitions_fits[[name]]
    expected <- transitions_step_two(fit, data, case$vars, case$k)
    pieces <- latents:::.lta_pair_pieces(fit, data)
    reference <- "independent: step two of a transition outcome (occasion posteriors, D, D %x% D, pair shares), base R"
    note <- "Package side: the internal pieces (.lta_pair_pieces) three_step(level = 'transitions') estimates from."
    expect_reference(unname(pieces$occasion_errors), expected$errors, reference = reference,
                     covers = transitions_mplus_covers, tolerance = 1e-10, note = note,
                     quantity = sprintf("%s: classification-error matrix of an occasion", name))
    expect_reference(unname(pieces$errors), expected$pair_errors, reference = reference,
                     covers = transitions_mplus_covers, tolerance = 1e-10, note = note,
                     quantity = sprintf("%s: classification-error matrix of a pair", name))
    expect_reference(as.integer(pieces$modal), as.integer(expected$assigned),
                     reference = reference, covers = transitions_mplus_covers, tolerance = 0,
                     note = note, quantity = sprintf("%s: assigned pairs", name))
    expect_reference(unname(colMeans(pieces$posteriors)), expected$pair_shares,
                     reference = reference, covers = transitions_mplus_covers, tolerance = 1e-6,
                     note = note, quantity = sprintf("%s: shares of the pairs", name))
  }))
})

# What takes the package's sandwich error to Mplus's plain MLR one: the
# square root of (n - 1) / n, n the number of pairs (the head of this file);
# one for the observed information and for the cluster runs.
transitions_mlr_factor <- function(name, vcov_type) {
  if (!identical(vcov_type, "independent")) return(1)
  pairs <- nrow(latents:::.lta_pair_pieces(transitions_fits[[name]], transitions_data(name))$posteriors)
  sqrt((pairs - 1) / pairs)
}

# One Mplus run against three_step(): `model` "ml", "ml_equal" or "bch";
# `design` "plain" or "cluster".
transitions_compare <- function(name, model, design) {
  fixture <- reference_fixture("fixtures/three-step-transitions-mplus.json")
  case <- transitions_cases[[name]]
  rows <- fixture$parameters[fixture$parameters$case == name & fixture$parameters$model == model &
                               fixture$parameters$design == design &
                               fixture$parameters$kind %in% c("mean", "probability"), ]
  stopifnot("the fixture holds the run" = nrow(rows) > 0L)
  # A binary outcome has no observed-information errors in three_step(); its
  # plain ML run is under MLR, the sandwich over independent pairs.
  vcov_type <- if (design == "cluster") "cluster" else
    if (startsWith(model, "bch") || is.factor(transitions_data(name)[[case$outcome]])) "independent" else
      "observed"
  # `variance` belongs to the ML model of a numeric outcome only.
  result <- if (startsWith(model, "ml") && !is.factor(transitions_data(name)[[case$outcome]])) {
    three_step(transitions_fits[[name]], transitions_data(name), case$outcome,
               level = "transitions", method = "ml",
               variance = if (model == "ml_equal") "equal" else "varying", vcov_type = vcov_type)
  } else {
    three_step(transitions_fits[[name]], transitions_data(name), case$outcome,
               level = "transitions", method = if (startsWith(model, "bch")) "bch" else "ml",
               vcov_type = vcov_type)
  }
  class <- (result$from - 1L) * case$k + result$to
  key <- if ("category" %in% names(result)) paste(class, result$category) else as.character(class)
  ours <- data.frame(key = key, estimate = result$estimate,
                     se = result$standard_error * transitions_mlr_factor(name, vcov_type),
                     stringsAsFactors = FALSE)
  expected <- data.frame(key = rows$key, estimate = rows$estimate, se = rows$se,
                         stringsAsFactors = FALSE)
  ours <- ours[match(expected$key, ours$key), ]
  label <- sprintf("%s, %s, %s (Mplus)", name, model, design)
  expect_reference(ours[c("key", "estimate")], expected[c("key", "estimate")],
                   reference = fixture, covers = transitions_mplus_covers, key = "key",
                   tolerance = 0.5e-3 + 1e-6 * max(abs(expected$estimate)),
                   quantity = sprintf("estimates by transition, %s", label))
  if ("variance" %in% names(result)) {
    variances <- fixture$parameters[fixture$parameters$case == name &
                                      fixture$parameters$model == model &
                                      fixture$parameters$design == design &
                                      fixture$parameters$kind == "variance", ]
    expect_reference(data.frame(key = key, variance = result$variance, stringsAsFactors = FALSE),
                     data.frame(key = variances$key, variance = variances$estimate,
                                stringsAsFactors = FALSE),
                     reference = fixture, covers = transitions_mplus_covers, key = "key",
                     tolerance = 0.5e-3 + 1e-6 * max(abs(variances$estimate)),
                     quantity = sprintf("outcome variances by transition, %s", label))
  }
  expect_reference(ours[c("key", "se")], expected[c("key", "se")],
                   reference = fixture, covers = transitions_mplus_covers, key = "key",
                   tolerance = 0.5e-3 + 1e-6,
                   quantity = sprintf("standard errors (%s), %s", vcov_type, label))
}

test_that("the ML means of a transition are those of Mplus's manual three-step", {
  invisible(lapply(c("t1", "t2", "t3", "t5"), function(name) {
    transitions_compare(name, "ml", "plain")
    transitions_compare(name, "ml", "cluster")
    transitions_compare(name, "ml_equal", "plain")
    transitions_compare(name, "ml_equal", "cluster")
  }))
})

test_that("the BCH means of a transition are those of Mplus's BCH weights", {
  invisible(lapply(c("t1", "t2", "t5"), function(name) {
    transitions_compare(name, "bch", "plain")
    transitions_compare(name, "bch", "cluster")
  }))
  # Mplus did not finish t3 with a variance by class (a negative variance);
  # its BCH means are those of the run with one variance.
  transitions_compare("t3", "bch_equal", "plain")
  transitions_compare("t3", "bch_equal", "cluster")
})

test_that("the BCH means and standard errors of a transition are Mplus's at eight digits", {
  fixture <- reference_fixture("fixtures/three-step-transitions-mplus-precise.json")
  runs <- list(t1 = "bch", t2 = "bch", t3 = "bch_equal", t5 = "bch")
  invisible(lapply(names(runs), function(name) {
    case <- transitions_cases[[name]]
    invisible(lapply(c("plain", "cluster"), function(design) {
      vcov_type <- if (design == "cluster") "cluster" else "independent"
      rows <- fixture$parameters[fixture$parameters$case == name &
                                   fixture$parameters$design == design, ]
      stopifnot("the fixture holds the run" = nrow(rows) == case$k^2)
      result <- three_step(transitions_fits[[name]], transitions_data(name), case$outcome,
                           level = "transitions", method = "bch", vcov_type = vcov_type)
      at <- match(rows$key, as.character((result$from - 1L) * case$k + result$to))
      label <- sprintf("%s, %s, %s (Mplus, SAVEDATA: RESULTS)", name, runs[[name]], design)
      expect_reference(data.frame(key = rows$key, estimate = result$estimate[at]),
                       rows[c("key", "estimate")], reference = fixture,
                       covers = transitions_mplus_covers, key = "key", tolerance = 1e-6,
                       quantity = sprintf("BCH means by transition at full precision, %s", label))
      expect_reference(data.frame(key = rows$key,
                                  se = result$standard_error[at] *
                                    transitions_mlr_factor(name, vcov_type)),
                       rows[c("key", "se")], reference = fixture,
                       covers = transitions_mplus_covers, key = "key", tolerance = 1e-6,
                       quantity = sprintf("BCH standard errors (%s) at full precision, %s",
                                          vcov_type, label),
                       note = if (design == "plain") paste(
                         "The package's error times sqrt((n - 1) / n), n the number of pairs:",
                         "Mplus's plain MLR sandwich has no finite-sample factor.") else paste(
                         "As they are: both programs multiply the cluster sandwich by G / (G - 1)."))
    }))
  }))
})

test_that("the probabilities of a binary outcome by transition are Mplus's", {
  transitions_compare("t4", "ml", "plain")
  transitions_compare("t4", "ml", "cluster")
  transitions_compare("t4", "bch", "plain")
  transitions_compare("t4", "bch", "cluster")
})

# Recovery: data drawn in base R from a chain of two profiles whose distal
# outcome has mean 0, 1, 2, 3 in the transitions 1 -> 1, 1 -> 2, 2 -> 1 and
# 2 -> 2 (standard deviation 1). Two designs of three seeds. Each corrected
# mean must lie within four of its standard errors (persons as clusters) of
# the truth; the bound is fixed before the run.
transitions_recovery_data <- function(seed, n, occasions, separation, n_indicators) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(seed)
  state <- matrix(NA_integer_, n, occasions)
  state[, 1L] <- sample(2L, n, replace = TRUE)
  # Sequential by construction: each occasion's state depends on the last.
  for (t in seq_len(occasions)[-1L]) {  # simulation only
    state[, t] <- ifelse(stats::runif(n) > 0.7, 3L - state[, t - 1L], state[, t - 1L])
  }
  s <- as.vector(t(state))
  p <- as.vector(t(cbind(NA_integer_, state[, -occasions, drop = FALSE])))
  data <- data.frame(id = rep(seq_len(n), each = occasions),
                     time = rep(seq_len(occasions), n))
  indicators <- vapply(seq_len(n_indicators), function(j) {
    stats::rnorm(nrow(data), c(-1, 1)[s] * separation / 2, 1)
  }, numeric(nrow(data)))
  colnames(indicators) <- paste0("y", seq_len(n_indicators))
  data <- cbind(data, indicators)
  data$distal <- stats::rnorm(nrow(data), ifelse(is.na(p), 0, (p - 1L) * 2L + s - 1L), 1)
  data
}

test_that("the means of a distal outcome by transition are recovered", {
  designs <- list(
    list(label = "500 persons, 3 occasions, 2 indicators 2.4 apart", n = 500L, occasions = 3L,
         separation = 2.4, n_indicators = 2L, seeds = c(101L, 102L, 103L)),
    list(label = "800 persons, 2 occasions, 3 indicators 2 apart", n = 800L, occasions = 2L,
         separation = 2, n_indicators = 3L, seeds = c(201L, 202L, 203L)))
  invisible(lapply(designs, function(design) {
    invisible(lapply(design$seeds, function(seed) {
      data <- transitions_recovery_data(seed, design$n, design$occasions, design$separation,
                                        design$n_indicators)
      vars <- paste0("y", seq_len(design$n_indicators))
      fit <- lta(data, vars, "id", n_profiles = 2, time = "time", n_starts = 5, seed = 1)
      # The simulated profile 1 has the lower means; the fit may number it 2.
      reversed <- fit$means[1L, "y1"] > fit$means[2L, "y1"]
      invisible(lapply(c("bch", "ml"), function(method) {
        result <- three_step(fit, data, "distal", level = "transitions", method = method)
        truth <- (result$from - 1L) * 2L + result$to - 1L
        if (reversed) truth <- 3L - truth
        invisible(lapply(seq_len(nrow(result)), function(i) {
          expect_reference(
            result$estimate[[i]], truth[[i]],
            reference = "independent: recovery of the transition means of data drawn in base R from the model",
            covers = transitions_mplus_covers,
            quantity = sprintf("%s, seed %d, %s: mean of the outcome in the transition with true mean %d",
                               design$label, seed, method, truth[[i]]),
            tolerance = 4 * result$standard_error[[i]],
            note = "Four standard errors of the estimate (sandwich over persons), fixed before the run.")
        }))
      }))
    }))
  }))
})
