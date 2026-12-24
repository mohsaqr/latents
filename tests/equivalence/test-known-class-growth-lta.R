# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Known classes (Mplus KNOWNCLASS) in growth mixtures,
# mixture_regression(known_class = ), and in latent transition models,
# lta(known_class = ). References:
#   Mplus 9.1.1   User's Guide examples 8.8 (growth mixture, MLR) and 8.13
#                 (latent transition model, ML) rerun at tight convergence,
#                 and the six models of equivalence/mplus-fixtures case 19
#                 (ML, observed information), stored in
#                 fixtures/known-class-mplus.json by
#                 fixtures/make-known-class-mplus.R. Mplus's likelihood
#                 includes the known classes' multinomial term and its count
#                 their H - 1 logits, as latents' do.
#   Latent GOLD 6.1   the same models with the known class as a nominal
#                 covariate (it has no KNOWNCLASS), stored in
#                 fixtures/known-class-latentgold.json by
#                 fixtures/make-known-class-latentgold.R: its likelihood is
#                 conditional on the known class, latents' less the
#                 multinomial term.
#   lcmm, LMest   the same conditional models (hlme's classmb ~ g + x;
#                 LMest's initial and transition logits on g).
# The Latent GOLD block registers two diagnosed rounding-boundary rows as
# known differences (equivalence/latentgold-known-class/known-differences.csv).
# Tolerances are fixed by the reference's printed precision: half a unit of
# its last printed place (Mplus three decimals, Latent GOLD four), and for
# the R packages by where their EM stops.

known_term <- function(g) {
  n <- as.vector(table(g))
  sum(n * log(n / sum(n)))
}

# All orderings of k classes.
orderings <- function(k) {
  if (k == 1L) return(list(1L))
  unlist(lapply(seq_len(k), function(first) lapply(orderings(k - 1L), function(rest) {
    c(first, setdiff(seq_len(k), first)[rest])
  })), recursive = FALSE)
}

# The ordering perm (perm[j] is latents' class shown as the reference's class
# j) under which `values(perm)` is nearest `printed`.
closest_ordering <- function(k, printed, values) {
  gaps <- vapply(orderings(k), function(perm) max(abs(values(perm) - printed)), numeric(1))
  orderings(k)[[which.min(gaps)]]
}

mplus_known <- reference_fixture("fixtures/known-class-mplus.json")

mplus_rows <- function(model) {
  mplus_known$parameters[mplus_known$parameters$model == model, , drop = FALSE]
}

# Wide growth data to long: y1..yT at times 0..T-1.
growth_long <- function(wide, waves) {
  wide$id <- seq_len(nrow(wide))
  long <- do.call(rbind, lapply(seq_len(waves), function(t) {
    data.frame(id = wide$id, time = t - 1L, y = wide[[paste0("y", t)]], g = wide$g,
               x = if ("x" %in% names(wide)) wide$x else 0)
  }))
  long[order(long$id, long$time), ]
}

# Wide transition data (prefix, occasion, item) to long.
transition_long <- function(wide, prefix, occasions, items) {
  long <- do.call(rbind, lapply(seq_len(occasions), function(t) {
    values <- wide[sprintf("%s%d%d", prefix, t, seq_len(items))]
    names(values) <- sprintf("v%d", seq_len(items))
    data.frame(id = seq_len(nrow(wide)), time = t, g = wide$g, values)
  }))
  long[order(long$id, long$time), ]
}

# latents' value of each Mplus growth-factor mean (Intercepts or Means of I and
# S, LatentClass "h.k" for known class h and class k, or "k" when the means are
# the same in every known class), classes paired on the intercepts of known
# class 1. `scale` turns latents' robust errors into Mplus's MLR errors.
# `coefficients`: the coefficient table the values are read from (the fit's by
# default; the summary's in expect_summary_tables()).
growth_mean_rows <- function(fit, printed, known_levels, label, vcov_type = NULL, scale = 1,
                             coefficients = as.data.frame(fit, vcov_type = vcov_type)) {
  # Sections under MODEL c are read as "C#k", under patterns as "h.k".
  printed$latent_class <- sub("^C#([0-9]+)$", "\\1", printed$latent_class)
  means <- printed[printed$header %in% c("Intercepts", "Means") & printed$parameter %in% c("I", "S") &
                     grepl("^[0-9]+([.][0-9]+)?$", printed$latent_class), ]
  parts <- strsplit(means$latent_class, ".", fixed = TRUE)
  means$h <- vapply(parts, function(x) if (length(x) == 2L) as.integer(x[[1L]]) else 1L, integer(1))
  means$k <- vapply(parts, function(x) as.integer(x[[length(x)]]), integer(1))
  value <- function(h, k, parameter, perm, column = "estimate") {
    at <- coefficients$known_class == known_levels[[h]] &
      coefficients$class == sprintf("class_%d", perm[[k]]) &
      coefficients$term == c(I = "(Intercept)", S = "time")[[parameter]]
    stopifnot("one coefficient per Mplus growth-factor mean" = sum(at) == 1L)
    coefficients[[column]][at]
  }
  key <- means[means$h == 1L & means$parameter == "I", ]
  perm <- closest_ordering(2L, key$estimate[order(key$k)],
                           function(perm) vapply(1:2, function(k) value(1L, k, "I", perm), numeric(1)))
  data.frame(key = sprintf("%s: cg %d c %d %s", label, means$h, means$k, means$parameter),
             estimate = mapply(value, means$h, means$k, means$parameter, MoreArgs = list(perm = perm)),
             se = scale * mapply(value, means$h, means$k, means$parameter,
                                 MoreArgs = list(perm = perm, column = "std_error")),
             conf_low = mapply(value, means$h, means$k, means$parameter,
                               MoreArgs = list(perm = perm, column = "conf_low")),
             conf_high = mapply(value, means$h, means$k, means$parameter,
                                MoreArgs = list(perm = perm, column = "conf_high")),
             expected_estimate = means$estimate, expected_se = means$se)
}

# latents' value of each Mplus probability of a transition model under
# PARAMETERIZATION = PROBABILITY: C1#j ON CG#h is P(c1 = j | cg = h), C2#j ON
# C1#i in block CG#h is P(c2 = j | c1 = i, cg = h), Means CG#h is P(cg = h).
# Every state's thresholds too (occasion 1's rows; equal over occasions).
# States paired on the first item's threshold (logit P(u = 0)).
lta_probability_rows <- function(fit, printed, known_labels, label, scale = 1) {
  # A probability at zero (ltabin's P(c2 = 3 | c1 = 1, cg = 1); Mplus prints
  # 0.000 and holds its logit at the bound): errors conditional on it.
  inference <- as.data.frame(parameter_inference(fit, vcov_type = if (scale != 1) "robust",
                                                 boundary = "fix"))
  k <- fit$n_profiles
  # as.data.frame() of the fit is its response table, with Mplus's threshold
  # logit P(u = 0) and the probability's error.
  responses <- as.data.frame(fit)
  responses <- responses[responses$category == 0, ]
  thresholds <- printed[printed$header == "Thresholds" & grepl("^C1#", printed$latent_class), ]
  state <- as.integer(sub("^C1#", "", thresholds$latent_class))
  item <- sprintf("v%s", substr(thresholds$parameter, 3L, 3L))
  response <- function(profile, indicator) {
    at <- responses$profile == profile & responses$indicator == indicator
    stopifnot("one response row per Mplus threshold" = sum(at) == 1L)
    responses[at, ]
  }
  first <- thresholds[item == "v1", ]
  perm <- closest_ordering(k, first$estimate[order(first$latent_class)], function(perm) {
    vapply(perm, function(profile) response(profile, "v1")$threshold, numeric(1))
  })
  threshold_rows <- do.call(rbind, lapply(seq_len(nrow(thresholds)), function(i) {
    row <- response(perm[[state[[i]]]], item[[i]])
    p <- row$probability
    data.frame(key = sprintf("%s: threshold %s in %s", label, thresholds$parameter[[i]],
                             thresholds$latent_class[[i]]),
               estimate = row$threshold,
               se = scale * row$probability_standard_error / (p * (1 - p)),
               expected_estimate = thresholds$estimate[[i]], expected_se = thresholds$se[[i]])
  }))
  one <- function(parameter, outcome, term) {
    at <- inference$parameter == parameter & inference$outcome == outcome & inference$term == term
    stopifnot("one latents probability per Mplus probability" = sum(at) == 1L)
    c(inference$estimate[at], scale * inference$standard_error[at])
  }
  initial <- printed[grepl("^C1#[0-9]+[.]ON$", printed$header), ]
  moves <- printed[grepl("^C2#[0-9]+[.]ON$", printed$header), ]
  shares <- printed[printed$header == "Means" & grepl("^CG#", printed$parameter) &
                      printed$latent_class == "Categorical.Latent.Variables", ]
  ours <- rbind(
    t(vapply(seq_len(nrow(initial)), function(i) {
      j <- as.integer(sub("^C1#([0-9]+)[.]ON$", "\\1", initial$header[[i]]))
      h <- as.integer(sub("^CG#", "", initial$parameter[[i]]))
      one("initial_probability", sprintf("profile_%d", perm[[j]]), known_labels[[h]])
    }, numeric(2))),
    t(vapply(seq_len(nrow(moves)), function(i) {
      j <- as.integer(sub("^C2#([0-9]+)[.]ON$", "\\1", moves$header[[i]]))
      from <- as.integer(sub("^C1#", "", moves$parameter[[i]]))
      h <- as.integer(sub("^CG#", "", moves$latent_class[[i]]))
      one("transition_probability", sprintf("profile_%d", perm[[j]]),
          sprintf("%s:profile_%d", known_labels[[h]], perm[[from]]))
    }, numeric(2))),
    t(vapply(seq_len(nrow(shares)), function(i) {
      h <- as.integer(sub("^CG#", "", shares$parameter[[i]]))
      at <- inference$parameter == "probability" & inference$level == "group" &
        inference$outcome == known_labels[[h]]
      c(inference$estimate[at], scale * inference$standard_error[at])
    }, numeric(2))))
  printed_rows <- rbind(initial, moves, shares)
  rbind(threshold_rows,
        data.frame(key = sprintf("%s: %s %s in %s", label, printed_rows$header, printed_rows$parameter,
                                 printed_rows$latent_class),
                   estimate = ours[, 1L], se = ours[, 2L],
                   expected_estimate = printed_rows$estimate, expected_se = printed_rows$se))
}

# Compares the fit statistics and the parameter rows of one model.
expect_mplus_model <- function(model, statistics, rows, covers, se_note) {
  expected <- mplus_known$fit[mplus_known$fit$model == model, ]
  expect_reference(statistics$n_parameters, expected$n_parameters, reference = mplus_known,
                   covers = covers, quantity = sprintf("number of free parameters, %s", model),
                   tolerance = 0)
  # Printed to three decimals: half a unit of the last place.
  expect_reference(c(log_likelihood = statistics$log_likelihood, bic = statistics$bic),
                   c(log_likelihood = expected$log_likelihood, bic = expected$bic),
                   reference = mplus_known, covers = covers,
                   quantity = sprintf("log likelihood and BIC, %s", model), tolerance = 0.0005)
  expect_reference(rows[c("key", "estimate")],
                   stats::setNames(rows[c("key", "expected_estimate")], c("key", "estimate")),
                   reference = mplus_known, covers = covers,
                   quantity = sprintf("estimates, %s", model), tolerance = 0.0005, key = "key")
  expect_reference(rows[c("key", "se")], stats::setNames(rows[c("key", "expected_se")], c("key", "se")),
                   reference = mplus_known, covers = covers,
                   quantity = sprintf("%s, %s", se_note, model), tolerance = 0.0005, key = "key")
}

# Mplus's Means CG#h against the known classes' proportions of summary():
# P(cg = h) under PARAMETERIZATION = PROBABILITY, log(p_h / p_H) otherwise.
# They are the observed proportions, so Mplus's printed values are compared.
expect_known_shares <- function(model, proportions, probability, covers) {
  printed <- mplus_rows(model)
  printed <- printed[printed$header == "Means" & grepl("^CG#", printed$parameter) &
                       printed$latent_class == "Categorical.Latent.Variables", ]
  h <- as.integer(sub("^CG#", "", printed$parameter))
  ours <- if (probability) proportions[h] else log(proportions[h] / proportions[[length(proportions)]])
  expect_reference(ours, printed$estimate, reference = mplus_known, covers = covers,
                   quantity = sprintf("known-class proportions (Means CG#h), %s", model),
                   tolerance = 0.0005, key = printed$parameter)
}

growth_covers <- c("mixture_regression()", "as.data.frame.latents_known_mixture()",
                   "get_results.latents_known_mixture()", "logLik.latents_known_mixture()",
                   "nobs.latents_known_mixture()")
lta_covers <- c("lta()", "parameter_inference.multilpa_transitions()",
                "get_results.multilpa_known_transitions()", "as.data.frame.multilpa_known_transitions()")

# The tables of summary() of a known-class growth mixture against the same
# Mplus output: the coefficient table through as.data.frame() and through
# get_results() of the summary (growth-factor means, their standard errors
# and, for errors Mplus prints on latents' scale, the 95% Wald limits formed
# from Mplus's printed estimate and error), the fit table (parameter count,
# log likelihood, AIC and BIC) and the known classes' proportions.
# Tolerances: half a unit of Mplus's third decimal; a limit adds 1.96 such
# half units of the error to that of the estimate, 0.0015.
expect_summary_tables <- function(fit, model, known_levels, label, se_note, vcov_type = NULL,
                                  scale = 1) {
  result <- summary(fit, vcov_type = vcov_type)
  sources <- list(
    list(table = as.data.frame(result), via = "as.data.frame() of the summary",
         covers = c("mixture_regression()", "summary.latents_known_mixture()",
                    "as.data.frame.summary_latents_known_mixture()")),
    list(table = as.data.frame(get_results(result, "coefficients")),
         via = "get_results() of the summary",
         covers = c("mixture_regression()", "summary.latents_known_mixture()",
                    "get_results.summary_latents_known_mixture()")))
  invisible(lapply(sources, function(source) {
    rows <- growth_mean_rows(fit, mplus_rows(model), known_levels, label, scale = scale,
                             coefficients = source$table)
    expect_reference(rows[c("key", "estimate")],
                     stats::setNames(rows[c("key", "expected_estimate")], c("key", "estimate")),
                     reference = mplus_known, covers = source$covers, tolerance = 0.0005,
                     key = "key",
                     quantity = sprintf("growth-factor means, %s, %s", source$via, model))
    expect_reference(rows[c("key", "se")],
                     stats::setNames(rows[c("key", "expected_se")], c("key", "se")),
                     reference = mplus_known, covers = source$covers, tolerance = 0.0005,
                     key = "key", quantity = sprintf("%s, %s, %s", se_note, source$via, model))
    if (scale == 1) {
      half <- stats::qnorm(0.975) * rows$expected_se
      expect_reference(c(rows$conf_low, rows$conf_high),
                       c(rows$expected_estimate - half, rows$expected_estimate + half),
                       reference = mplus_known, covers = source$covers, tolerance = 0.0015,
                       key = c(paste(rows$key, "low"), paste(rows$key, "high")),
                       quantity = sprintf("95%% Wald limits of the growth-factor means, %s, %s",
                                          source$via, model))
    }
  }))
  table_covers <- sources[[2L]]$covers
  statistics <- as.data.frame(get_results(result, "fit"))
  expected <- mplus_known$fit[mplus_known$fit$model == model, ]
  expect_reference(statistics$n_parameters, expected$n_parameters, reference = mplus_known,
                   covers = table_covers, tolerance = 0,
                   quantity = sprintf("number of free parameters, summary's fit table, %s", model))
  measures <- c("log_likelihood", "aic", "bic")
  expect_reference(unlist(statistics[measures]), unlist(expected[measures]),
                   reference = mplus_known, covers = table_covers, tolerance = 0.0005,
                   key = measures,
                   quantity = sprintf("log likelihood, AIC and BIC, summary's fit table, %s", model))
  expect_known_shares(model, as.data.frame(get_results(result, "known_classes"))$proportion,
                      FALSE, table_covers)
}

growth_statistics <- function(fit) {
  statistics <- as.data.frame(get_results(fit, "fit"))
  list(n_parameters = attr(logLik(fit), "df"), log_likelihood = as.numeric(logLik(fit)),
       bic = -2 * as.numeric(logLik(fit)) + attr(logLik(fit), "df") * log(nobs(fit)),
       table_bic = statistics$bic)
}

lta_statistics <- function(fit) {
  criteria <- as.data.frame(get_results(fit, "information_criteria"))
  list(n_parameters = criteria$n_parameters, log_likelihood = criteria$log_likelihood,
       bic = criteria$bic_groups)
}

test_that("User's Guide ex8.13, a transition model with a known class, is Mplus 9.1.1's", {
  # The posted file also holds the generating classes; Mplus reads the first 11.
  wide <- utils::read.table(reference_data("data/known-class-ex8.13.dat"))[1:11]
  names(wide) <- c(sprintf("u1%d", 1:5), sprintf("u2%d", 1:5), "g")
  items <- sprintf("v%d", 1:5)
  fit <- lta(transition_long(wide, "u", 2L, 5L), items, id = "id", n_profiles = 3L, time = "time",
             categorical = items, known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-12)
  rows <- lta_probability_rows(fit, mplus_rows("ex8.13"), c("g = 0", "g = 1"), "ex8.13")
  expect_mplus_model("ex8.13", lta_statistics(fit), rows, lta_covers,
                     "observed-information standard errors")
  expect_known_shares("ex8.13", summary(fit)[["tables"]][["known_classes"]]$proportion, TRUE,
                      c("lta()", "summary.multilpa_known_transitions()"))
})

test_that("User's Guide ex8.8, a growth mixture with a known class, is Mplus 9.1.1's (MLR)", {
  wide <- utils::read.table(reference_data("data/known-class-ex8.8.dat"))[1:6]
  names(wide) <- c("g", sprintf("y%d", 1:4), "x")
  fit <- mixture_regression(y ~ time + x + x:time, growth_long(wide, 4L), n_classes = 2L, id = "id",
                            class_level = "group", common = ~ x + x:time, membership = ~ x,
                            random = ~ time, random_covariance = "equal", variance = "occasion",
                            known_class = "g", invariance = "variances", n_starts = 20L, seed = 1L,
                            tol = 1e-12)
  n <- nrow(wide)
  rows <- growth_mean_rows(fit, mplus_rows("ex8.8"), c("0", "1"), "ex8.8", vcov_type = "robust",
                           scale = sqrt((n - 1) / n))
  expect_mplus_model("ex8.8", growth_statistics(fit), rows, growth_covers,
                     "MLR standard errors (latents' robust times sqrt((n - 1) / n))")
  expect_known_shares("ex8.8", summary(fit)[["known_classes"]]$proportion, FALSE,
                      c("mixture_regression()", "summary.latents_known_mixture()"))
  expect_summary_tables(fit, "ex8.8", c("0", "1"), "ex8.8",
                        "MLR standard errors (latents' robust times sqrt((n - 1) / n))",
                        vcov_type = "robust", scale = sqrt((n - 1) / n))
})

test_that("case 19's growth models with three known classes are Mplus 9.1.1's", {
  wide <- utils::read.table(reference_data("data/known-class-growth.dat"))
  names(wide) <- c(sprintf("y%d", 1:5), "g", "x")
  long <- growth_long(wide, 5L)
  control <- list(n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  lcga <- do.call(mixture_regression, c(list(y ~ time, long, n_classes = 2L, id = "id",
                                             class_level = "group", membership = ~ x,
                                             known_class = "g"), control))
  expect_mplus_model("known-growth-lcgameas", growth_statistics(lcga),
                     growth_mean_rows(lcga, mplus_rows("known-growth-lcgameas"), c("1", "2", "3"),
                                      "lcgameas"),
                     growth_covers, "observed-information standard errors")
  expect_known_shares("known-growth-lcgameas", summary(lcga)[["known_classes"]]$proportion, FALSE,
                      c("mixture_regression()", "summary.latents_known_mixture()"))
  expect_summary_tables(lcga, "known-growth-lcgameas", c("1", "2", "3"), "lcgameas",
                        "observed-information standard errors")
  gmm <- do.call(mixture_regression, c(list(y ~ time + x + x:time, long, n_classes = 2L, id = "id",
                                            class_level = "group", random = ~ time,
                                            random_covariance = "equal", variance = "occasion",
                                            common = ~ x + x:time, membership = ~ x,
                                            known_class = "g", invariance = "variances"), control))
  expect_mplus_model("known-growth-gmmvar", growth_statistics(gmm),
                     growth_mean_rows(gmm, mplus_rows("known-growth-gmmvar"), c("1", "2", "3"), "gmmvar"),
                     growth_covers, "observed-information standard errors")
  expect_summary_tables(gmm, "known-growth-gmmvar", c("1", "2", "3"), "gmmvar",
                        "observed-information standard errors")
})

test_that("case 19's transition models with known classes are Mplus 9.1.1's", {
  binary <- utils::read.table(reference_data("data/known-class-lta.dat"))
  names(binary) <- c(sprintf("u1%d", 1:5), sprintf("u2%d", 1:5), "g")
  items <- sprintf("v%d", 1:5)
  # P(c2 = 3 | c1 = 1, cg = 1) is zero in both programs (Mplus prints 0.000).
  expect_warning(
    fit <- lta(transition_long(binary, "u", 2L, 5L), items, id = "id", n_profiles = 3L, time = "time",
               categorical = items, known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-12),
    class = "latents_boundary")
  expect_mplus_model("known-lta-ltabin", lta_statistics(fit),
                     lta_probability_rows(fit, mplus_rows("known-lta-ltabin"),
                                          sprintf("g = %d", 1:3), "ltabin"),
                     lta_covers, "observed-information standard errors")
  # Continuous indicators, three occasions, transitions homogeneous in each
  # known class: every state mean and variance (occasion 1's rows; Mplus
  # holds them equal over occasions), states paired on the first mean.
  continuous <- utils::read.table(reference_data("data/known-class-lta-continuous.dat"))
  names(continuous) <- c(sprintf("y%d%d", rep(1:3, each = 3L), rep(1:3, 3L)), "g")
  indicators <- sprintf("v%d", 1:3)
  fit <- lta(transition_long(continuous, "y", 3L, 3L), indicators, id = "id", n_profiles = 2L,
             time = "time", variance_model = "varying", known_class = "g", n_starts = 20L, seed = 1L,
             tol = 1e-12)
  printed <- mplus_rows("known-lta-continuous-ltacont")
  printed <- printed[printed$header %in% c("Means", "Variances") & grepl("^C1#", printed$latent_class), ]
  measurement <- as.data.frame(parameter_inference(fit))
  measurement <- measurement[measurement$level == "measurement", ]
  value <- function(state, parameter, item, column = "estimate") {
    at <- measurement$outcome == sprintf("profile_%d", state) & measurement$term == item &
      measurement$parameter == parameter
    stopifnot("one latents value per Mplus state parameter" = sum(at) == 1L)
    measurement[[column]][at]
  }
  first <- printed[printed$header == "Means" & printed$parameter == "Y11", ]
  perm <- closest_ordering(2L, first$estimate[order(first$latent_class)],
                           function(perm) vapply(perm, value, numeric(1), parameter = "mean", item = "v1"))
  state <- perm[as.integer(sub("^C1#", "", printed$latent_class))]
  parameter <- ifelse(printed$header == "Means", "mean", "variance")
  item <- sprintf("v%s", substr(printed$parameter, 3L, 3L))
  rows <- data.frame(key = sprintf("ltacont: %s %s in %s", printed$header, printed$parameter,
                                   printed$latent_class),
                     estimate = mapply(value, state, parameter, item),
                     se = mapply(value, state, parameter, item, MoreArgs = list(column = "standard_error")),
                     expected_estimate = printed$estimate, expected_se = printed$se)
  expect_mplus_model("known-lta-continuous-ltacont", lta_statistics(fit), rows, lta_covers,
                     "observed-information standard errors")
  expect_known_shares("known-lta-continuous-ltacont", summary(fit)[["tables"]][["known_classes"]]$proportion,
                      FALSE, c("lta()", "summary.multilpa_known_transitions()"))
})

test_that("case 19's small twins are Mplus 9.1.1's", {
  growth <- utils::read.table(reference_data("data/known-class-growth-demo.dat"))
  names(growth) <- c("y1", "y2", "g")
  fit <- mixture_regression(y ~ time, growth_long(growth, 2L), n_classes = 2L, id = "id",
                            class_level = "group", known_class = "g", n_starts = 20L, seed = 1L,
                            tol = 1e-12)
  expect_mplus_model("known-growth-demo-lcgameas", growth_statistics(fit),
                     growth_mean_rows(fit, mplus_rows("known-growth-demo-lcgameas"), c("1", "2"),
                                      "demo lcgameas"),
                     growth_covers, "observed-information standard errors")
  expect_summary_tables(fit, "known-growth-demo-lcgameas", c("1", "2"), "demo lcgameas",
                        "observed-information standard errors")
  transitions <- utils::read.table(reference_data("data/known-class-lta-demo.dat"))
  names(transitions) <- c("u11", "u12", "u21", "u22", "g")
  items <- c("v1", "v2")
  lta_fit <- lta(transition_long(transitions, "u", 2L, 2L), items, id = "id", n_profiles = 2L,
                 time = "time", categorical = items, known_class = "g", n_starts = 20L, seed = 1L,
                 tol = 1e-12)
  expect_mplus_model("known-lta-demo-ltademo", lta_statistics(lta_fit),
                     lta_probability_rows(lta_fit, mplus_rows("known-lta-demo-ltademo"),
                                          sprintf("g = %d", 1:2), "ltademo"),
                     lta_covers, "observed-information standard errors")
})

# ---------------------------------------------------------------------------
# R packages: the known class as a covariate. Their likelihoods are
# conditional on it, latents' less the known classes' multinomial term.

# flexmix (FLXMRglm with a concomitant ~ g + x) was tried and set aside: its
# Gaussian components estimate sigma with the residual degrees of freedom
# (sum w r^2 / (sum w - p)), so its fit is not the maximum likelihood one
# (0.002 below it on case 19's data).
test_that("latent class growth with known classes is lcmm::hlme's with the known class in classmb", {
  skip_without_reference("lcmm")
  wide <- utils::read.table(reference_data("data/known-class-growth.dat"))
  names(wide) <- c(sprintf("y%d", 1:5), "g", "x")
  long <- growth_long(wide, 5L)
  long$known <- factor(long$g)
  hlme_fit <- function(fixed, mixture) {
    one <- lcmm::hlme(fixed, subject = "id", ng = 1, data = long, verbose = FALSE)
    hlme <- lcmm::hlme
    model <- bquote(hlme(.(fixed), mixture = .(mixture), subject = "id", ng = 2, classmb = ~ known + x,
                         data = long, verbose = FALSE, convB = 1e-10, convL = 1e-10, convG = 1e-10,
                         maxiter = 1000))
    withr::with_seed(2, eval(bquote(lcmm::gridsearch(.(model), rep = 20, maxiter = 30, minit = one))))
  }
  # hlme's residual variance is one for both classes: variance = "equal".
  ours_fit <- function(level) {
    mixture_regression(y ~ time, long, n_classes = 2L, id = "id", class_level = "group",
                       membership = ~ x, known_class = "g", invariance = level, variance = "equal",
                       n_starts = 20L, seed = 1L, tol = 1e-14)
  }
  measurement <- ours_fit("measurement")
  variances <- ours_fit("variances")
  theirs_measurement <- hlme_fit(y ~ time, ~ time)
  theirs_variances <- hlme_fit(y ~ known * time, ~ known * time)
  expect_equal(c(theirs_measurement$conv, theirs_variances$conv), c(1, 1))
  covers <- c("mixture_regression()", "logLik.latents_known_mixture()")
  expect_reference(c(attr(logLik(measurement), "df"), attr(logLik(variances), "df")) - 2L,
                   c(length(theirs_measurement$best), length(theirs_variances$best)),
                   reference = "lcmm", covers = covers,
                   quantity = "number of parameters less the known-class logits, both levels",
                   tolerance = 0, key = c("measurement", "variances"))
  # hlme's reported log likelihood carries a constant 6.26e-5 below the
  # Gaussian mixture's (checked: the mixture likelihood written with dnorm()
  # at hlme's estimates is latents' to 1e-8), the same in both models; the
  # likelihood-ratio statistic between the levels cancels it. Both stop at
  # 1e-10 in the parameters: 1e-6.
  expect_reference(as.numeric(logLik(variances)) - as.numeric(logLik(measurement)),
                   theirs_variances$loglik - theirs_measurement$loglik, reference = "lcmm", covers = covers,
                   quantity = "log-likelihood ratio, invariance = \"variances\" against \"measurement\"",
                   tolerance = 1e-6)
  # The measurement model's parameters, classes paired on the intercepts;
  # hlme's class-membership logits are of its class 1 against class 2.
  theta <- stats::coef(measurement$estimation[[1L]])
  # hlme's layout: the classmb logits (intercept, known2, known3, x), the
  # class intercepts, the class slopes, the residual SD; its names repeat
  # ("intercept class1" is a logit and a trajectory), so it is read by place.
  best <- unname(theirs_measurement$best)
  intercepts <- c(theta[["coefficient.class_1.(Intercept)"]], theta[["coefficient.class_2.(Intercept)"]])
  perm <- closest_ordering(2L, best[5:6],
                           function(perm) intercepts[perm])
  sign <- if (identical(perm[[1L]], 1L)) -1 else 1
  logit <- function(term) sign * theta[[sprintf("membership.class_2.%s", term)]]
  ours <- c(logit("(Intercept)"), logit(".known_2"), logit(".known_3"), logit("x"),
            intercepts[perm],
            c(theta[["coefficient.class_1.time"]], theta[["coefficient.class_2.time"]])[perm],
            exp(theta[["log_sigma.all"]]))
  # The two optimisers' stopping points: 1e-5.
  expect_reference(ours, best, reference = "lcmm",
                   covers = c("mixture_regression()", "as.data.frame.latents_known_mixture()"),
                   quantity = "class logits on the known class and x, trajectories, residual SD",
                   tolerance = 1e-5,
                   key = c(sprintf("logit %s", c("intercept", "g = 2", "g = 3", "x")),
                           sprintf("intercept %d", 1:2), sprintf("slope %d", 1:2), "residual SD"))
})

test_that("ex8.13's transition model with a known class is LMest's with the class on the initial and transition logits", {
  skip_without_reference("LMest")
  # The posted file also holds the generating classes; Mplus reads the first 11.
  wide <- utils::read.table(reference_data("data/known-class-ex8.13.dat"))[1:11]
  names(wide) <- c(sprintf("u1%d", 1:5), sprintf("u2%d", 1:5), "g")
  items <- sprintf("v%d", 1:5)
  long <- transition_long(wide, "u", 2L, 5L)
  fit <- lta(long, items, id = "id", n_profiles = 3L, time = "time", categorical = items,
             known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-12)
  # LMest's tol is the relative change of its log likelihood: at 1e-12 its EM
  # stopped 1e-4 short in the probabilities (checked), so 1e-15. Its progress
  # table is printed with cat(); capture.output() keeps it off the console.
  fits <- lapply(seq_len(10L), function(s) {
    utils::capture.output(fit <- LMest::lmest(
      responsesFormula = v1 + v2 + v3 + v4 + v5 ~ NULL, latentFormula = ~ g | g,
      index = c("id", "time"), data = long, k = 3L, modBasic = 0L, start = if (s == 1L) 0L else 1L,
      seed = s, tol = 1e-15, maxit = 1000000L, out_se = FALSE))
    fit
  })
  reference <- fits[[which.max(vapply(fits, function(f) f$lk, numeric(1)))]]
  # Both EMs stop where the log likelihood changes by 1e-11 or less: 1e-6.
  expect_reference(as.numeric(logLik(fit)) - known_term(wide$g), reference$lk, reference = "LMest",
                   covers = c("lta()", "get_results.multilpa_known_transitions()"),
                   quantity = "log likelihood less the known-class term, ex8.13", tolerance = 1e-6)
  expect_reference(fit$n_parameters - 1L, reference$np, reference = "LMest", covers = "lta()",
                   quantity = "number of parameters less the known-class logit, ex8.13", tolerance = 0)
  # Initial and transition probabilities of a person in each known class.
  inference <- as.data.frame(parameter_inference(fit))
  first <- c(which(wide$g == 0)[[1L]], which(wide$g == 1)[[1L]])
  responses <- reference$Psi[2L, , ]
  measurement <- inference[inference$level == "measurement" & inference$term == "v1:1", ]
  perm <- closest_ordering(3L, responses[, 1L], function(perm) {
    measurement$estimate[match(sprintf("profile_%d", perm), measurement$outcome)]
  })
  labels <- c("g = 0", "g = 1")
  ours <- unlist(lapply(1:2, function(h) {
    initial <- vapply(1:3, function(j) {
      inference$estimate[inference$parameter == "initial_probability" &
                           inference$outcome == sprintf("profile_%d", perm[[j]]) &
                           inference$term == labels[[h]]]
    }, numeric(1))
    moves <- vapply(1:3, function(j) vapply(1:3, function(i) {
      inference$estimate[inference$parameter == "transition_probability" &
                           inference$outcome == sprintf("profile_%d", perm[[j]]) &
                           inference$term == sprintf("%s:profile_%d", labels[[h]], perm[[i]])]
    }, numeric(1)), numeric(3))
    c(initial, as.vector(moves))
  }))
  theirs <- unlist(lapply(1:2, function(h) {
    c(reference$Piv[first[[h]], ], as.vector(reference$PI[, , first[[h]], 2L]))
  }))
  keys <- unlist(lapply(labels, function(h) {
    c(sprintf("%s initial %d", h, 1:3), sprintf("%s %d to %d", h, rep(1:3, 3L), rep(1:3, each = 3L)))
  }))
  # Probabilities at the two EMs' stopping points: 1e-5.
  expect_reference(ours, theirs, reference = "LMest",
                   covers = c("lta()", "parameter_inference.multilpa_transitions()"),
                   quantity = "initial and transition probabilities in each known class, ex8.13",
                   tolerance = 1e-5, key = keys)
})

# ---------------------------------------------------------------------------
# Latent GOLD 6.1: the known class as a nominal covariate (first-category
# coding), so its likelihood is conditional on it and its count H - 1 lower.
# Its terms are computed from latents' coefficients; their errors by the delta
# method from latents' observed-information covariance (central differences,
# step 1e-6: error O(1e-12), far inside the printed precision).

latentgold_known <- reference_fixture("fixtures/known-class-latentgold.json")

delta_values <- function(map, theta, covariance, step = 1e-6) {
  value <- map(theta)
  jacobian <- vapply(seq_along(theta), function(i) {
    up <- theta
    down <- theta
    up[[i]] <- up[[i]] + step
    down[[i]] <- down[[i]] - step
    (map(up) - map(down)) / (2 * step)
  }, numeric(length(value)))
  jacobian <- matrix(jacobian, nrow = length(value))
  data.frame(term = names(value), estimate = unname(value),
             se = sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0)))
}

# Latent GOLD's terms of the two-class growth model with g (1-3) and x on the
# class logits; `crossed`: the trajectories free in each known class, Latent
# GOLD's g2, g3, g2t, g3t the differences from known class 1.
latentgold_growth_map <- function(perm, crossed) {
  function(theta) {
    gamma <- function(k, term) if (k == 1L) 0 else theta[[sprintf("membership.class_%d.%s", k, term)]]
    logit <- function(term, label) stats::setNames(gamma(perm[[2L]], term) - gamma(perm[[1L]], term), label)
    coefficient <- function(k, term, h = 1L) {
      theta[[sprintf("coefficient.class_%d.%s", k, if (crossed) sprintf(".known_%d:%s", h, term) else term)]]
    }
    by_class <- function(f, label) stats::setNames(vapply(1:2, function(j) f(perm[[j]]), numeric(1)),
                                                   sprintf(label, 1:2))
    shift <- function(k, term, h) coefficient(k, term, h) - coefficient(k, term)
    c(logit("(Intercept)", "Class(2)<-1"), logit(".known_2", "Class(2)<-g(2)"),
      logit(".known_3", "Class(2)<-g(3)"), logit("x", "Class(2)<-x"),
      by_class(function(k) coefficient(k, "(Intercept)"), "y<-1|Class(%d)"),
      by_class(function(k) coefficient(k, "time"), "y<-time|Class(%d)"),
      if (crossed) c(by_class(function(k) shift(k, "(Intercept)", 2L), "y<-g2|Class(%d)"),
                     by_class(function(k) shift(k, "(Intercept)", 3L), "y<-g3|Class(%d)"),
                     by_class(function(k) shift(k, "time", 2L), "y<-g2t|Class(%d)"),
                     by_class(function(k) shift(k, "time", 3L), "y<-g3t|Class(%d)")),
      by_class(function(k) exp(2 * theta[[sprintf("log_sigma.class_%d", k)]]), "y|Class(%d)"))
  }
}

# Latent GOLD's terms of the three-state transition model with g (0, 1) on the
# initial and the transition logits, items | State.
latentgold_lta_map <- function(perm) {
  function(theta) {
    initial <- function(j, h) {
      theta[[sprintf("profile.initial_probability.profile_%d.group_class_%d", perm[[j]], h)]]
    }
    move <- function(i, j, h) {
      theta[[sprintf("profile.transition_probability.profile_%d.group_class_%d:profile_%d",
                     perm[[j]], h, perm[[i]])]]
    }
    later <- 2:3
    c(stats::setNames(vapply(later, function(j) log(initial(j, 1L) / initial(1L, 1L)), numeric(1)),
                      sprintf("State[=0](%d)<-1", later)),
      stats::setNames(vapply(later, function(j) {
        log(initial(j, 2L) / initial(1L, 2L)) - log(initial(j, 1L) / initial(1L, 1L))
      }, numeric(1)), sprintf("State[=0](%d)<-g(1)", later)),
      unlist(lapply(1:3, function(i) c(
        stats::setNames(vapply(later, function(j) log(move(i, j, 1L) / move(i, 1L, 1L)), numeric(1)),
                        sprintf("State(%d)<-1|State[-1](%d)", later, i)),
        stats::setNames(vapply(later, function(j) {
          log(move(i, j, 2L) / move(i, 1L, 2L)) - log(move(i, j, 1L) / move(i, 1L, 1L))
        }, numeric(1)), sprintf("State(%d)<-g(1)|State[-1](%d)", later, i))))),
      unlist(lapply(sprintf("v%d", 1:5), function(item) {
        stats::setNames(vapply(1:3, function(j) {
          stats::qlogis(theta[[sprintf("measurement.response.profile_%d.%s:1", perm[[j]], item)]])
        }, numeric(1)), sprintf("%s(1)<-1|State(%d)", item, 1:3))
      })))
  }
}

# Compares one Latent GOLD case: likelihood, parameters, every printed term.
expect_latentgold_case <- function(case, fit, joint, maps, units, covers) {
  printed <- latentgold_known$parameters[latentgold_known$parameters$case == case, ]
  expected <- latentgold_known$fit[latentgold_known$fit$case == case, ]
  theta <- stats::coef(joint)
  gaps <- vapply(maps, function(map) {
    value <- map(theta)
    max(abs(value - printed$estimate[match(names(value), printed$term)]))
  }, numeric(1))
  ours <- delta_values(maps[[which.min(gaps)]], theta, stats::vcov(joint))
  at <- match(ours$term, printed$term)
  stopifnot("every term is printed by Latent GOLD" = !anyNA(at))
  # Printed to four decimals: half a unit of the last place.
  expect_reference(as.numeric(logLik(fit)) - known_term(units$g), expected$log_likelihood,
                   reference = latentgold_known, covers = covers,
                   quantity = sprintf("log likelihood less the known-class term, %s", case),
                   tolerance = 0.00005)
  expect_reference(attr(logLik(fit), "df") - (length(unique(units$g)) - 1L), expected$n_parameters,
                   reference = latentgold_known, covers = covers,
                   quantity = sprintf("number of parameters less the known-class logits, %s", case),
                   tolerance = 0)
  compare <- function(actual, expected, what) {
    keys <- sprintf("%s %s", what, ours$term)
    known <- keys %in% names(boundary_rows)
    flat <- keys %in% names(flat_rows)
    expect_reference(actual[!known & !flat], expected[!known & !flat], reference = latentgold_known,
                     covers = covers, quantity = sprintf("every term's %s, %s", what, case),
                     tolerance = 0.00005, key = ours$term[!known & !flat])
    invisible(lapply(which(flat), function(i) {
      expect_reference(actual[[i]], expected[[i]], reference = latentgold_known, covers = covers,
                       quantity = sprintf("%s, %s", keys[[i]], case), tolerance = 0.00005 + 0.00001,
                       note = flat_rows[[keys[[i]]]])
    }))
    invisible(lapply(which(known), function(i) {
      expect_known_difference(actual[[i]], expected[[i]], reference = latentgold_known, covers = covers,
                              quantity = sprintf("%s, %s", keys[[i]], case), tolerance = 0.00005,
                              reason = boundary_rows[[keys[[i]]]])
    }))
  }
  compare(ours$estimate, printed$estimate[at], "estimate")
  compare(ours$se, printed$standard_error[at], "standard error")
}

# A row past Latent GOLD's rounding boundary by less than 1 % of the
# tolerance, diagnosed (equivalence/latentgold-known-class/known-differences.csv).
boundary_rows <- c(
  "estimate y<-g3|Class(2)" = paste(
    "A rounding boundary: latents' 0.85955025 is 2.5e-7 above the boundary between 0.8595 and 0.8596;",
    "an independent likelihood with a numDeriv Newton step puts the maximum within 1.3e-8 of it, and",
    "Latent GOLD prints 0.8595 even at tolerance 1e-16 on a coordinate whose error is 0.155."))
# A row whose value is itself determined to 1e-5 only, and lies at Latent
# GOLD's rounding boundary: on macOS it is past the boundary by less than
# 1e-6 and on GitHub's Ubuntu within it (GITHUB_VALUE), so a declared
# difference held on one platform only. Its bound is half a unit of the last
# printed place plus that 1e-5.
flat_rows <- c(
  "standard error State(3)<-g(1)|State[-1](1)" = paste(
    "Latent GOLD prints 2.8809, so its boundary is 2.88095. The coordinate is flat (the logit of a",
    "transition probability of 0.029, error 2.88) and the error moves with where the search stops:",
    "latents 2.880994 at tol 1e-12 and 2.880950 at 1e-15, an independent numDeriv Hessian 2.880939",
    "at its own optimum. The bound is half a unit of the last printed place plus 1e-5, the distance",
    "between the last two."))

test_that("latent class growth with known classes is Latent GOLD 6.1's with g on the classes", {
  long <- utils::read.delim(reference_data("data/known-class-lg-growth.dat"))
  units <- long[!duplicated(long$id), ]
  # tol = 1e-15, as the kit's compare.R: at 1e-12 a flat transition logit (k03)
  # still moved by 3e-5.
  control <- list(n_starts = 20L, seed = 1L, tol = 1e-15, max_iter = 100000L)
  invisible(lapply(c(k01 = "measurement", k02 = "variances"), function(level) {
    fit <- do.call(mixture_regression, c(list(y ~ time, long, n_classes = 2L, id = "id",
                                              class_level = "group", membership = ~ x,
                                              known_class = "g", invariance = level), control))
    case <- if (identical(level, "measurement")) "k01" else "k02"
    expect_latentgold_case(case, fit, fit$estimation[[1L]],
                           lapply(orderings(2L), latentgold_growth_map, crossed = level == "variances"),
                           units, c("mixture_regression()", "logLik.latents_known_mixture()",
                                   "coef.latents_mixture_regression()", "vcov.latents_mixture_regression()"))
  }))
})

test_that("ex8.13's transition model with a known class is Latent GOLD 6.1's with g on the dynamics", {
  long <- utils::read.delim(reference_data("data/known-class-lg-lta.dat"))
  items <- sprintf("v%d", 1:5)
  fit <- lta(long, items, id = "id", n_profiles = 3L, time = "time", categorical = items,
             known_class = "g", n_starts = 20L, seed = 1L, tol = 1e-15, max_iter = 100000L)
  expect_latentgold_case("k03", fit, fit, lapply(orderings(3L), latentgold_lta_map),
                         long[!duplicated(long$id), ], c("lta()", "coef.multilpa_transitions()", "vcov.multilpa_transitions()"))
})
