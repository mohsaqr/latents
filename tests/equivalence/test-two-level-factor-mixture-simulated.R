# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures with classes of clusters, fmm(cluster =,
# n_group_classes = ), against Mplus 9.1.1 and Latent GOLD 6.1 on further
# datasets: one simulated dataset for each of the two designs of
# fmr_two_level_designs() with classes of clusters
# (helper-factor-mixture-reference.R, seed 101, stored in
# data/two-level-factor-mixture/simulated-<design>.dat), and for Latent GOLD
# also the User's Guide data of test-two-level-factor-mixture.R. The stored
# references are written by fixtures/make-two-level-factor-mixture-simulated.R,
# which holds the inputs.
#
# Mplus, with the rules and the tolerances of test-two-level-factor-mixture.R
# (equivalence/two-level-factor-mixture/README.md): log likelihood 2e-3
# without numerical integration (continuous) and 0.01 with it (binary,
# GAUSSHERMITE(30)), parameter count equal, estimates 5e-3 (Mplus prints
# three decimals and stops at its convergence criteria), standard errors
# 5e-3 or 2%.
#
# Latent GOLD integrates the person's factor numerically (50 nodes with
# continuous indicators, 100 with binary ones); its log likelihood is
# compared at 1e-5 relative, and the parameter count exactly.
#
# The designs with a cluster factor (and a random class logit) are compared
# with neither program here: under the fixed 50-point rule that agrees with
# latents, Mplus's EM had not converged on a simulated dataset of 2000 rows
# after 58 minutes, and Latent GOLD, with two continuous group-level factors
# of 30 nodes each, had not finished the 1000 rows of ex10.4 after 34 minutes
# (the generating script).
# test-two-level-factor-mixture-cluster-factor.R compares them with Mplus on
# four smaller datasets, Mplus started at the estimates of fmm().

sim_mplus <- reference_fixture("fixtures/two-level-factor-mixture-simulated-mplus.json")
sim_latentgold <- reference_fixture("fixtures/two-level-factor-mixture-latentgold.json")
sim_designs <- fmr_two_level_designs()
sim_vars <- function(design) {
  sprintf("%s%d", if (design$model$binary) "u" else "y", seq_along(design$parameters$within))
}
sim_fits <- lapply(stats::setNames(nm = c("classes_continuous", "classes_binary")), function(name) {
  design <- sim_designs[[name]]
  data <- utils::read.table(reference_data(file.path(
    "data", "two-level-factor-mixture", sprintf("simulated-%s.dat", name))), header = TRUE)
  vars <- sim_vars(design)
  do.call(fmm, c(list(data, vars, n_profiles = 2, cluster = "cluster", seed = 1),
                 if (design$model$binary) list(categorical = vars), design$arguments))
})

test_that("the log likelihoods and parameter counts match Mplus on the simulated datasets", {
  fits <- sim_fits[sim_mplus$fit$design]
  ours <- data.frame(design = names(fits),
                     log_likelihood = vapply(fits, function(fit) as.numeric(logLik(fit)), 1))
  integrated <- sim_mplus$fit$design != "classes_continuous"
  compare <- function(rows, tolerance, quantity) {
    expect_reference(ours[rows, ], sim_mplus$fit[rows, c("design", "log_likelihood")],
                     reference = sim_mplus, covers = c("fmm()", "logLik.latents_fmm_two_level()"),
                     tolerance = tolerance, key = "design", quantity = quantity)
  }
  compare(!integrated, 2e-3, "log likelihood, simulated two-level factor mixture in closed form")
  compare(integrated, 0.01, "log likelihood, simulated two-level factor mixture by quadrature")
  expect_reference(
    data.frame(design = names(fits),
               n_parameters = vapply(fits, function(fit) attr(logLik(fit), "df"), 1L)),
    sim_mplus$fit[c("design", "n_parameters")], reference = sim_mplus,
    covers = c("fmm()", "logLik.latents_fmm_two_level()"), tolerance = 0, key = "design",
    quantity = "number of free parameters, simulated two-level factor mixture")
})

# One row per parameter of a fit, in the terms the Mplus output is read in
# (as in test-two-level-factor-mixture.R).
sim_our_rows <- function(fit, vcov_type) {
  table <- function(what) as.data.frame(fit, what = what, vcov_type = vcov_type)
  rows <- function(key, value, table) {
    data.frame(key = key, estimate = table[[value]], se = table$std_error)
  }
  loadings <- table("loadings")
  variances <- table("factor_variances")
  binary <- identical(fit$family, "binary")
  cells <- if (binary) table("thresholds") else table("responses")
  group <- if (is.null(cells$group_class)) 1L else cells$group_class
  unique_rows <- if (!binary) {
    unique <- table("unique_variances")
    rows(paste("unique", unique$indicator), "variance", unique)
  }
  found <- rbind(
    rows(paste("loading", loadings$level, loadings$indicator), "loading", loadings),
    rows(paste("factor variance", variances$level,
               ifelse(is.na(variances$profile), "", variances$profile)), "variance", variances),
    rows(paste("cell", group, cells$profile, cells$indicator),
         if (binary) "threshold" else "mean", cells), unique_rows)
  found[!is.na(found$se), ]
}

# The Mplus rows in the same terms, its classes renamed by the cell whose
# first indicator is nearest.
sim_their_rows <- function(design, ours) {
  rows <- sim_mplus$parameters[sim_mplus$parameters$design == design, ]
  pair <- ifelse(nchar(rows$class) == 1L, paste("1", rows$class), rows$class)
  item <- tolower(sub("\\$1", "", rows$parameter))
  is_item <- grepl("^[yu][0-9]$", item)
  is_cell <- is_item & rows$section %in% c("Means", "Intercepts", "Thresholds")
  first <- is_cell & item %in% c("y1", "u1")
  our_first <- ours[grepl("^cell .*[yu]1$", ours$key), ]
  # With equal intercepts Mplus prints those of the class whose factor mean is
  # zero; that class's means are the intercepts.
  renamed <- vapply(rows$estimate[first], function(value) {
    sub("^cell (.*) [yu]1$", "\\1", our_first$key[which.min(abs(our_first$estimate - value))])
  }, "")
  cell <- renamed[match(pair, pair[first])]
  profile <- sub("^.* ", "", cell)
  shared <- any(ours$key == "factor variance within ")
  key <- ifelse(
    is_cell, paste("cell", cell, item), ifelse(
      is_item & grepl("BY$", rows$section),
      paste("loading", tolower(rows$level), item), ifelse(
        is_item, paste("unique", item), ifelse(
          rows$section == "Variances" & rows$parameter %in% c("F", "FW"),
          paste("factor variance within", if (shared) "" else profile), ifelse(
            rows$parameter == "FB" & rows$section == "Variances",
            "factor variance between ", NA)))))
  table <- data.frame(key = key, estimate = rows$estimate, se = rows$se, cell = cell)
  table[!is.na(key) & !duplicated(key), ]
}
sim_robust <- function(design) sim_mplus$fit$estimator[sim_mplus$fit$design == design] == "MLR"

test_that("the estimates and standard errors match Mplus on the simulated datasets", {
  invisible(lapply(sim_mplus$fit$design, function(design) {
    ours <- sim_our_rows(sim_fits[[design]], if (sim_robust(design)) "robust" else "observed")
    theirs <- sim_their_rows(design, ours)
    expect_setequal(ours$key, theirs$key)
    theirs <- theirs[match(ours$key, theirs$key), ]
    expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                     reference = sim_mplus,
                     covers = c("fmm()", "get_results.latents_fmm_two_level()",
                                "as.data.frame.latents_fmm_two_level()"),
                     tolerance = 5e-3, key = "key",
                     quantity = sprintf("estimates, simulated two-level factor mixture %s", design))
    # 5e-3, or 2% where that is larger.
    expect_true(all(abs(ours$se - theirs$se) <= pmax(5e-3, 0.02 * theirs$se)), label = design)
  }))
})

test_that("the class logits match Mplus up to the class order", {
  compared <- do.call(rbind, lapply(sim_mplus$fit$design, function(design) {
    ours <- as.data.frame(sim_fits[[design]],
                          vcov_type = if (sim_robust(design)) "robust" else "observed")
    theirs <- sim_mplus$parameters[sim_mplus$parameters$design == design, ]
    pick <- function(block, parameter, section) {
      mine <- ours[ours$block == block & !(block == "factor_mean" & ours$profile == 1L), ]
      other <- theirs[theirs$parameter == parameter & theirs$section == section, ]
      if (nrow(mine) == 0L) return(NULL)
      data.frame(key = paste(design, block), ours = abs(mine$estimate), our_se = mine$std_error,
                 theirs = abs(other$estimate), their_se = other$se)
    }
    rbind(pick("profile_logit", "C#1", "Means"), pick("group_class_logit", "CB#1", "Means"))
  }))
  expect_identical(nrow(compared), 4L)
  expect_reference(data.frame(key = compared$key, estimate = compared$ours),
                   data.frame(key = compared$key, estimate = compared$theirs),
                   reference = sim_mplus,
                   covers = c("fmm()", "get_results.latents_fmm_two_level()",
                              "as.data.frame.latents_fmm_two_level()"),
                   tolerance = 5e-3, key = "key",
                   quantity = "class logits, simulated two-level factor mixture")
  expect_true(all(abs(compared$our_se - compared$their_se) <=
                    pmax(5e-3, 0.02 * compared$their_se)))
})

# ---- Latent GOLD ------------------------------------------------------------

sim_read <- function(name, columns) {
  stats::setNames(utils::read.table(reference_data(
    file.path("data", "two-level-factor-mixture", name))), columns)
}
sim_y <- paste0("y", 1:5)
sim_u <- paste0("u", 1:8)
sim_continuous <- sim_read("ex10.4.dat", c(sim_y, "class", "clus"))
sim_binary <- sim_read("ex10.5.dat", c(sim_u, "dumb", "dum", "clus"))
sim_latentgold_fits <- c(
  list(classes10_4 = fmm(sim_continuous, sim_y, n_profiles = 2, cluster = "clus",
                         n_group_classes = 2, seed = 1),
       ug10_5 = fmm(sim_binary, sim_u, n_profiles = 2, categorical = sim_u,
                    factor_variances = "varying", cluster = "clus", n_group_classes = 2,
                    seed = 1)),
  sim_fits)

test_that("fmm(cluster = ) reaches Latent GOLD's maximum", {
  cases <- intersect(names(sim_latentgold_fits), names(sim_latentgold$cases))
  expect_identical(length(cases), length(sim_latentgold_fits))
  from_fixture <- function(field) {
    vapply(cases, function(case) as.numeric(sim_latentgold$cases[[case]][[field]]), numeric(1))
  }
  # 1e-5 relative: Latent GOLD's quadrature against latents' settled integral.
  expect_reference(
    data.frame(case = cases, log_likelihood = vapply(cases, function(case) {
      as.numeric(logLik(sim_latentgold_fits[[case]]))
    }, numeric(1))),
    data.frame(case = cases, log_likelihood = from_fixture("log_likelihood")),
    reference = sim_latentgold, covers = c("fmm()", "logLik.latents_fmm_two_level()"),
    tolerance = 1e-5, measure = "relative", key = "case",
    quantity = "log likelihood, two-level factor mixtures")
  expect_reference(
    data.frame(case = cases, n_parameters = vapply(cases, function(case) {
      as.numeric(attr(logLik(sim_latentgold_fits[[case]]), "df"))
    }, numeric(1))),
    data.frame(case = cases, n_parameters = from_fixture("n_parameters")),
    reference = sim_latentgold, covers = c("fmm()", "logLik.latents_fmm_two_level()"),
    tolerance = 0, key = "case", quantity = "number of free parameters, two-level factor mixtures")
})
