# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Unit log-likelihood contributions and influence statistics (ledger OUT-04):
# get_results(fit, "unit_log_likelihood") and get_results(fit, "influence",
# method = "exact") against Mplus SAVEDATA: SAVE = LOGLIKELIHOOD INFLUENCE
# COOKS, on three latent class and three latent profile datasets. Fixture and
# Mplus inputs: fixtures/make-influence-mplus.R; kit equivalence/influence-mplus/.

.inf_reference <- function() reference_fixture(file.path("fixtures", "influence-mplus.json"))

.inf_case <- local({
  cache <- list()
  function(name, reference) {
    if (!is.null(cache[[name]])) return(cache[[name]])
    case <- reference$cases[reference$cases$case == name, ]
    data <- utils::read.csv(reference_data(file.path("data", sprintf("influence-%s.csv", case$data))))
    vars <- names(data)
    fit <- if (identical(case$model, "lca")) {
      data[vars] <- lapply(data[vars], \(item) factor(item, levels = sort(unique(item))))
      lca(data, vars, n_classes = case$n_classes, n_starts = 20, seed = 1, tol = 1e-12)
    } else {
      lpa(data, vars, n_profiles = case$n_classes, variance_model = case$variance_model,
          n_starts = 20, seed = 1, tol = 1e-12)
    }
    theirs <- reference$units[reference$units$case == name, ]
    cache[[name]] <<- list(
      case = case, fit = fit, theirs = theirs[order(theirs$unit), ],
      exact = as.data.frame(get_results(fit, "influence", method = "exact")))
    cache[[name]]
  }
})

test_that("the fits are Mplus's solutions", {
  reference <- .inf_reference()
  invisible(lapply(reference$cases$case, \(name) {
    case <- .inf_case(name, reference)
    theirs <- reference$fit[reference$fit$case == name, ]
    expect_reference(as.numeric(stats::logLik(case$fit)), theirs$log_likelihood, reference = reference,
                     covers = c("lpa()", "lca()")[1L + identical(case$case$model, "lca")],
                     tolerance = 1e-5, quantity = sprintf("log likelihood (%s)", name))
    expect_identical(attr(stats::logLik(case$fit), "df"), as.integer(theirs$n_parameters))
  }))
})

test_that("unit log-likelihood contributions are Mplus's OUTLOGL", {
  reference <- .inf_reference()
  invisible(lapply(reference$cases$case, \(name) {
    case <- .inf_case(name, reference)
    ours <- as.data.frame(get_results(case$fit, "unit_log_likelihood"))
    expect_identical(ours$unit, case$theirs$unit)
    expect_reference(ours$log_likelihood, case$theirs$log_likelihood, reference = reference,
                     covers = "get_results.multilpa()", tolerance = 1e-5,
                     quantity = sprintf("log-likelihood contribution of every unit (%s)", name),
                     note = "Mplus SAVEDATA: SAVE = LOGLIKELIHOOD (OUTLOGL), FORMAT = F20.12.")
  }))
})

test_that("the exact likelihood displacement is Mplus's log-likelihood distance", {
  reference <- .inf_reference()
  invisible(lapply(reference$cases$case, \(name) {
    case <- .inf_case(name, reference)
    expect_identical(case$exact$unit, case$theirs$unit)
    expect_reference(case$exact$likelihood_displacement, case$theirs$influence, reference = reference,
                     covers = "get_results.multilpa()", tolerance = 2e-5,
                     quantity = sprintf("likelihood displacement of every unit, exact deletion (%s)", name),
                     note = paste("Mplus SAVEDATA: SAVE = INFLUENCE (OUTINFL);",
                                  "get_results(fit, \"influence\", method = \"exact\")."))
  }))
})

# Mplus's coordinates of a decoded parameter set: means, variances, the logits
# of the class sizes against the last class and, for every categorical item
# and class, the logits of the cumulative category probabilities (Mplus's
# thresholds). The package's free coordinates are means, log variances and
# baseline-category logits; the two sets differ by a nonlinear map for a
# variance and for an item of three or more categories.
.inf_mplus_coordinates <- function(parameters) {
  shares <- as.vector(parameters$profile_probabilities)
  thresholds <- lapply(parameters$response_probabilities, \(table) {
    cumulative <- t(apply(table, 1L, cumsum))
    stats::qlogis(cumulative[, -ncol(cumulative), drop = FALSE])
  })
  c(as.vector(parameters$means), as.vector(parameters$variances),
    log(shares[-length(shares)] / shares[[length(shares)]]), unlist(thresholds, use.names = FALSE))
}

# Cook's distance in Mplus's coordinates, from the package's own leave-one-out
# estimates and observed information: the squared move of the coordinates in
# the metric of the inverse of their covariance, J V J'. The coordinates
# repeat a variance that the classes share, so the inverse is taken on the
# range of the covariance (its rank is the number of free parameters).
.inf_cooks_mplus_coordinates <- function(fit) {
  model <- latents:::.io_settled(fit, NULL, "the comparison")
  deleted <- latents:::.io_leave_one_out(model)
  stopifnot("every leave-one-out estimate settled" = all(attr(deleted, "converged")))
  coordinates <- function(theta) {
    .inf_mplus_coordinates(latents:::.multilpa_decode(model$fill(theta), model$object))
  }
  at_estimate <- coordinates(model$theta)
  step <- 1e-5
  jacobian <- vapply(seq_along(model$theta), \(coordinate) {
    shift <- replace(numeric(length(model$theta)), coordinate, step)
    (coordinates(model$theta + shift) - coordinates(model$theta - shift)) / (2 * step)
  }, numeric(length(at_estimate)))
  covariance <- jacobian %*% model$inverse %*% t(jacobian)
  spectrum <- eigen(covariance, symmetric = TRUE)
  kept <- seq_along(model$theta)
  metric <- spectrum$vectors[, kept, drop = FALSE] %*%
    (t(spectrum$vectors[, kept, drop = FALSE]) / spectrum$values[kept])
  moves <- sweep(t(apply(deleted, 1L, coordinates)), 2L, at_estimate, "-")
  rowSums((moves %*% metric) * moves)
}

# Whether Mplus's coordinates are a linear map of the package's: no variance,
# and two categories per item.
.inf_same_coordinates <- function(case) {
  identical(case$case$model, "lca") &&
    all(vapply(case$fit$response_probabilities, ncol, integer(1)) == 2L)
}

test_that("Cook's distance of a fit of binary items is Mplus's OUTCOOK", {
  reference <- .inf_reference()
  cases <- lapply(stats::setNames(nm = reference$cases$case), .inf_case, reference = reference)
  invisible(lapply(Filter(.inf_same_coordinates, cases), \(case) {
    expect_reference(case$exact$cooks_distance, case$theirs$cooks, reference = reference,
                     covers = "get_results.multilpa()", tolerance = 2e-5,
                     quantity = sprintf("Cook's distance of every unit, exact deletion (%s)", case$case$case),
                     note = paste("Mplus SAVEDATA: SAVE = COOKS (OUTCOOK). Both programs measure the move",
                                  "of the estimate in logits (Mplus's thresholds of a binary item are logits)."))
  }))
})

test_that("Cook's distance with variances or polytomous items is Mplus's after a change of coordinates", {
  reference <- .inf_reference()
  cases <- lapply(stats::setNames(nm = reference$cases$case), .inf_case, reference = reference)
  invisible(lapply(Filter(Negate(.inf_same_coordinates), cases), \(case) {
    name <- case$case$case
    expect_known_difference(
      case$exact$cooks_distance, case$theirs$cooks, reference = reference,
      covers = "get_results.multilpa()", tolerance = 2e-5,
      quantity = sprintf("Cook's distance of every unit, exact deletion (%s)", name),
      reason = paste("Cook's distance is the squared move of the deleted estimate in the metric of the",
                     "information, which depends on the coordinates beyond first order: the package moves",
                     "a variance on the log scale and a polytomous item in baseline-category logits, Mplus",
                     "moves a variance on the variance scale and the item in cumulative logits (thresholds)."),
      agrees_with = "the same leave-one-out estimates expressed in Mplus's coordinates")
    expect_reference(.inf_cooks_mplus_coordinates(case$fit), case$theirs$cooks, reference = reference,
                     covers = "get_results.multilpa()", tolerance = 2e-5,
                     quantity = sprintf("Cook's distance of every unit in Mplus's coordinates, exact deletion (%s)",
                                        name),
                     note = paste("Computed in the test from the package's leave-one-out estimates and",
                                  "observed information; Mplus SAVEDATA: SAVE = COOKS (OUTCOOK)."))
  }))
})

test_that("the one-step statistics order the units as Mplus's exact ones", {
  reference <- .inf_reference()
  invisible(lapply(reference$cases$case, \(name) {
    case <- .inf_case(name, reference)
    one_step <- as.data.frame(get_results(case$fit, "influence", method = "one_step"))
    expect_reference(c(displacement = stats::cor(one_step$likelihood_displacement, case$theirs$influence,
                                                 method = "spearman"),
                       cooks = stats::cor(one_step$cooks_distance, case$theirs$cooks, method = "spearman")),
                     c(displacement = 1, cooks = 1), reference = reference,
                     covers = "get_results.multilpa()", tolerance = 0.05,
                     quantity = sprintf(paste("rank correlation of the one-step likelihood displacement and",
                                              "Cook's distance with Mplus's exact ones (%s)"), name),
                     note = "The one-step statistics are a first-order approximation of the exact deletion.")
  }))
})
