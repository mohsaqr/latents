# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# enumerate_lpa(distribution = ) and lpa(distribution = "skew_t") against Mplus
# 9.1.1, TYPE = MIXTURE with DISTRIBUTION = NORMAL, TDIST, SKEWNORMAL and SKEWT
# (the skew-t of Asparouhov and Muthen 2016): six two-class skew-t fits with
# their estimates on two datasets, and the grids of 1 and 2 classes x four
# distributions on three datasets (one of them under two structures). The
# fixture is written by fixtures/make-distribution-grid-mplus.R. The other
# layers (independent likelihood, identity, recovery, mixsmsn) are in
# test-distribution-grid.R and test-packages-distribution-grid.R.

grid_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", sprintf("distribution-grid-%s.csv", name))))
}
search <- distribution_grid_search
mplus <- reference_fixture("fixtures/distribution-grid-mplus.json")
fit_cases <- lapply(which(mplus$cases$part == "fits"), \(row) as.list(mplus$cases[row, ]))

skew_t_fits <- local({
  cache <- new.env()
  function(case) {
    if (is.null(cache[[case$case]])) {
      data <- grid_data(case$data)
      cache[[case$case]] <- do.call(lpa, c(
        list(data = data, vars = names(data), n_profiles = case$n_profiles, distribution = "skew_t"),
        structure_arguments[[case$model]], search, if (identical(case$df, "equal")) list(df = "equal")))
    }
    cache[[case$case]]
  }
})
grids <- local({
  cache <- new.env()
  function(data_name, model) {
    key <- paste(data_name, model)
    if (is.null(cache[[key]])) {
      data <- grid_data(data_name)
      cache[[key]] <- do.call(grid_checked, c(
        list(data = data, vars = names(data), n_profiles = grid_counts, model = model,
             distribution = c("normal", "t", "skew_normal", "skew_t")),
        distribution_grid_cell_search))
    }
    cache[[key]]
  }
})
grid_counts <- sort(unique(mplus$cases$n_profiles[mplus$cases$part == "grid"]))
grid_sets <- unique(mplus$cases[mplus$cases$part == "grid", c("data", "model")])
grid_sets <- lapply(seq_len(nrow(grid_sets)), \(row) as.list(grid_sets[row, ]))
# The fixture's cell names: data-classes-structure-distribution.
cell_case <- function(data_name, table) {
  sprintf("%s-%d-%s-%s", data_name, table$n_profiles, table$model, sub("_", "", table$distribution))
}

test_that("the data Mplus read are the designs the other files draw", {
  invisible(lapply(c("st1", "st2", "og1", "og2"), \(name) {
    expect_equal(grid_data(name), distribution_grid_design(name), tolerance = 1e-12, info = name)
  }))
})

test_that("skew-t profile models agree with Mplus DISTRIBUTION = SKEWT", {
  covers <- c("lpa()", "as.data.frame.latents_lpa_distribution()")
  invisible(lapply(fit_cases, \(case) {
    fit <- skew_t_fits(case)
    vars <- names(grid_data(case$data))
    estimates <- st_estimates(fit)
    expected <- mplus$parameters[mplus$parameters$case == case$case, ]
    statistics <- mplus$fit[mplus$fit$case == case$case, ]
    # Mplus numbers its classes its own way: matched by the location of `a`.
    mplus_a <- expected[expected$parameter == "location" & expected$indicator == "a", ]
    ours_a <- vapply(estimates, \(profile) profile$location[[1L]], numeric(1))
    order <- vapply(mplus_a$estimate[order(mplus_a$class)], \(value) which.min(abs(ours_a - value)),
                    integer(1))
    expect_false(anyDuplicated(order) > 0L)
    ours <- do.call(rbind, lapply(seq_along(order), \(class) {
      profile <- estimates[[order[[class]]]]
      lower <- which(lower.tri(profile$scale, diag = TRUE), arr.ind = TRUE)
      rbind(
        data.frame(parameter = "location", class = class, indicator = vars,
                   indicator_2 = NA_character_, estimate = profile$location),
        data.frame(parameter = "scale", class = class, indicator = vars[lower[, "col"]],
                   indicator_2 = vars[lower[, "row"]], estimate = profile$scale[lower]),
        data.frame(parameter = "skew", class = class, indicator = vars, indicator_2 = NA_character_,
                   estimate = profile$skew),
        data.frame(parameter = "df", class = class, indicator = NA_character_,
                   indicator_2 = NA_character_, estimate = profile$df),
        data.frame(parameter = "proportion", class = class, indicator = NA_character_,
                   indicator_2 = NA_character_, estimate = profile$proportion))
    }))
    key <- \(table) paste(table$parameter, table$class, ifelse(is.na(table$indicator), "", table$indicator),
                          ifelse(is.na(table$indicator_2), "", table$indicator_2))
    ours$key <- key(ours)
    expected$key <- key(expected)
    ours <- ours[ours$key %in% expected$key, ]
    table <- as.data.frame(fit, what = "fit")
    # The tolerances of the t and skew-normal comparison with Mplus
    # (test-lpa-distribution.R): Mplus writes 8 significant digits to RESULTS,
    # 5e-5 on a log likelihood of about -2000; estimates to 1e-4. The skew-t
    # likelihood is flat along its degrees of freedom: 1e-3 of their size.
    expect_reference(table$log_likelihood, statistics$log_likelihood, reference = mplus,
                     covers = c(covers, "logLik.latents_lpa_distribution()"), tolerance = 5e-5,
                     quantity = sprintf("log likelihood, %s", case$case))
    expect_reference(table$n_parameters, statistics$n_parameters, reference = mplus, covers = covers,
                     tolerance = 0, quantity = sprintf("number of parameters, %s", case$case))
    expect_reference(table$bic, statistics$bic, reference = mplus, covers = covers, tolerance = 1e-4,
                     quantity = sprintf("BIC, %s", case$case))
    moments <- ours$parameter != "df"
    expect_reference(ours[moments, c("key", "estimate")],
                     expected[expected$parameter != "df", c("key", "estimate")], key = "key",
                     reference = mplus, covers = covers, tolerance = 1e-4,
                     quantity = sprintf("locations, scale matrices, skews and proportions, %s", case$case))
    expect_reference(ours[!moments, c("key", "estimate")],
                     expected[expected$parameter == "df", c("key", "estimate")], key = "key",
                     reference = mplus, covers = covers, tolerance = 1e-3, measure = "relative",
                     quantity = sprintf("degrees of freedom, %s", case$case))
  }))
})

test_that("the grid over distributions agrees with Mplus cell by cell", {
  covers <- c("enumerate_lpa()", "get_candidates()", "as.data.frame.latents_distribution_enumeration()")
  invisible(lapply(grid_sets, \(set) {
    table <- get_candidates(grids(set$data, set$model))
    table$case <- cell_case(set$data, table)
    expected <- mplus$fit[match(table$case, mplus$fit$case), ]
    expect_false(anyNA(expected$case))
    label <- sprintf("%s %s", set$data, set$model)
    # Mplus counts the parameters of every cell it ended, whatever became of
    # its search (a run stopped at the fixture's time limit printed nothing).
    counted <- !is.na(expected$n_parameters)
    expect_reference(table$n_parameters[counted], expected$n_parameters[counted], reference = mplus,
                     covers = covers, tolerance = 0, key = table$case[counted],
                     quantity = sprintf("number of parameters of each cell, %s", label))
    # A cell is compared when Mplus ended normally at a replicated best log
    # likelihood without a warning about its estimates, and latents converged
    # inside the parameter space: a skewed profile on the bound of its scale
    # (`boundary`) has a log likelihood that depends on `min_variance`.
    sound <- expected$terminated_normally & expected$replicated & !expected$flagged
    # st1-2-VVI-normal: the normal profiles of latents end at -2225.451, a
    # local maximum that Mplus's own final-stage starts have too (2 of 8; its
    # best, -2224.632, is the end of the other 6: st1-2-VVI-normal.out of the
    # kit). The k-means starts of the normal engine all lead to the lower one
    # (4 to 50 starts tried).
    local_maximum <- table$case == "st1-2-VVI-normal"
    # og1-2-VVV-skewnormal: latents ends at -1546.343, an interior maximum
    # above Mplus's best (-1548.412, the end of 2 of its 8 final-stage starts;
    # the other 6 did not converge: og1-2-VVV-skewnormal.out of the kit). EM
    # started from Mplus's estimates stays there (-1548.4116, a stationary
    # point of this likelihood too); the start from an inner and an outer
    # shell reaches the higher one.
    higher <- table$case == "og1-2-VVV-skewnormal"
    compared <- sound & table$converged & !(table$boundary %in% TRUE) & !local_maximum & !higher
    if (any(higher)) {
      expect_lt(abs(table$log_likelihood[higher] + 1546.3435), 1e-3)
      expect_false(table$boundary[higher])
      expect_known_difference(
        table$log_likelihood[higher], expected$log_likelihood[higher], reference = mplus,
        covers = covers, tolerance = 1e-3, key = table$case[higher],
        quantity = sprintf("log likelihood of each cell, %s", label),
        reason = paste("latents ends at a higher maximum inside the parameter space (-1546.343; Mplus's",
                       "best is -1548.412, replicated by 2 of 8 final-stage starts, 6 not converged).",
                       "Mplus's estimates are a stationary point of the likelihood of latents as well."))
      expect_known_difference(
        table$bic[higher], expected$bic[higher], reference = mplus, covers = covers,
        tolerance = 2e-3, key = table$case[higher],
        quantity = sprintf("BIC of each cell, %s", label),
        reason = "The log likelihood of this cell is that of a higher maximum (see its log likelihood).")
    }
    if (any(local_maximum)) {
      expect_lt(abs(table$log_likelihood[local_maximum] + 2225.451), 6e-4)
      expect_known_difference(
        table$log_likelihood[local_maximum], expected$log_likelihood[local_maximum], reference = mplus,
        covers = covers, tolerance = 1e-3, key = table$case[local_maximum],
        quantity = sprintf("log likelihood of each cell, %s", label),
        reason = paste("latents ends at the second of the two local maxima Mplus's final-stage starts",
                       "list (-2225.451; Mplus's best is -2224.632): the starts of the released normal",
                       "profile model, from k-means partitions, do not reach the higher one on these data."))
      expect_known_difference(
        table$bic[local_maximum], expected$bic[local_maximum], reference = mplus, covers = covers,
        tolerance = 2e-3, key = table$case[local_maximum],
        quantity = sprintf("BIC of each cell, %s", label),
        reason = "The log likelihood of this cell is that of a lower local maximum (see its log likelihood).")
    }
    # 1e-3 on a log likelihood (and 2e-3 on BIC = -2 log L + ...): the cells
    # with more classes or parameters than the data need have flat
    # likelihoods (degrees of freedom at a bound, a skew near zero), where two
    # programs stop within their own criteria; fixed before the run.
    expect_reference(table$log_likelihood[compared], expected$log_likelihood[compared],
                     reference = mplus, covers = covers, tolerance = 1e-3, key = table$case[compared],
                     quantity = sprintf("log likelihood of each cell, %s", label))
    expect_reference(table$bic[compared], expected$bic[compared], reference = mplus, covers = covers,
                     tolerance = 2e-3, key = table$case[compared],
                     quantity = sprintf("BIC of each cell, %s", label))
    left <- !compared & !local_maximum & !higher
    if (any(left)) {
      expect_not_comparable(
        table$log_likelihood[left], expected$log_likelihood[left], reference = mplus,
        covers = covers, key = table$case[left],
        quantity = sprintf("log likelihood of each cell, %s", label),
        reason = paste("Mplus did not replicate its best log likelihood, did not end normally (or was",
                       "stopped at the fixture's time limit) or warned about the estimates of these",
                       "cells (the fixture's `replicated`, `terminated_normally`, `stopped` and",
                       "`flagged`), or latents did not converge or ended on the bound of a skewed",
                       "profile's scale matrix (`boundary`): there is no maximum of the one program",
                       "to hold the other to."))
    }
  }))
})

test_that("the grid's preferred number of classes within each distribution is Mplus's", {
  covers <- c("enumerate_lpa()", "get_best()", "summary.latents_distribution_enumeration()")
  invisible(lapply(grid_sets, \(set) {
    grid <- grids(set$data, set$model)
    # An unfinished candidate that is already lower than the converged choice
    # is the preferred one (`unfinished_below` of get_best()).
    best <- grid_preferred(grid)
    cells <- mplus$cases[mplus$cases$part == "grid" & mplus$cases$data == set$data &
                           mplus$cases$model == set$model, ]
    cells$bic <- mplus$fit$bic[match(cells$case, mplus$fit$case)]
    # A scope with a cell Mplus did not end (no BIC in the fixture) has no
    # preferred number of classes of Mplus's.
    theirs <- vapply(best$among, \(scope) {
      within <- if (identical(scope, "all")) cells else cells[cells$distribution == scope, ]
      if (anyNA(within$bic)) NA_integer_ else within$n_profiles[[which.min(within$bic)]]
    }, integer(1))
    complete <- !is.na(theirs)
    quantity <- sprintf("number of classes with the lowest BIC, overall and within each distribution, %s %s",
                        set$data, set$model)
    expect_reference(best$n_profiles[complete], unname(theirs)[complete], reference = mplus,
                     covers = covers, tolerance = 0, key = best$among[complete], quantity = quantity)
    if (any(!complete)) {
      expect_not_comparable(best$n_profiles[!complete], unname(theirs)[!complete], reference = mplus,
                            covers = covers, key = best$among[!complete], quantity = quantity,
                            reason = paste("Mplus did not end one of the cells of these scopes within the",
                                           "fixture's time limit (`stopped`), so it has no lowest BIC there."))
    }
    if (complete[[which(best$among == "all")]]) {
      their_distribution <- cells$distribution[[which.min(cells$bic)]]
      expect_identical(best$distribution[best$among == "all"], their_distribution)
    }
    expect_identical(as.data.frame(summary(grid)), as.data.frame(get_best(grid)))
  }))
})

