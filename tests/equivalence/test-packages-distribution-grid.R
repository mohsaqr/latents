# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# lpa(distribution = "skew_t") and the grid of enumerate_lpa(distribution = )
# against R packages that are not in Suggests: mixsmsn (Prates, Cabral and
# Lachos 2013), whose smsn.mmix(family = "Skew.t") fits the same skew-t
# mixture with full scale matrices of each component and one number of degrees
# of freedom for all, and whose families "Normal", "t" and "Skew.normal" are
# the other three columns of the grid. Mplus and the independent likelihood
# are in test-distribution-grid.R.

packages_grid_data <- distribution_grid_design
# mixsmsn's (Sigma, shape) in the package's (skew, scale). smsn.mmix() returns
# the matrix square root of its scale matrix as `Sigma` (its last step):
# skew = Sigma^(1/2) delta, delta = shape / sqrt(1 + shape' shape), and the
# package's scale is Sigma - skew skew'.
mixsmsn_parameters <- function(reference) {
  parts <- lapply(seq_along(reference$pii), \(k) {
    sigma <- tcrossprod(reference$Sigma[[k]])
    decomposition <- eigen(sigma, symmetric = TRUE)
    root <- decomposition$vectors %*% diag(sqrt(decomposition$values), nrow(sigma)) %*%
      t(decomposition$vectors)
    shape <- reference$shape[[k]]
    skew <- drop(root %*% (shape / sqrt(1 + sum(shape^2))))
    list(location = reference$mu[[k]], skew = skew, scale = sigma - tcrossprod(skew))
  })
  parts[order(vapply(parts, \(part) part$location[[1L]], numeric(1)))]
}

test_that("the skew-t fit agrees with mixsmsn", {
  skip_without_reference("mixsmsn")
  data <- packages_grid_data("st1")
  y <- as.matrix(data)
  set.seed(1)
  reference <- mixsmsn::smsn.mmix(y, nu = 6, g = 2, family = "Skew.t", get.init = TRUE,
                                  criteria = TRUE, group = FALSE, error = 1e-10,
                                  iter.max = 5000, uni.Gama = FALSE, calc.im = FALSE)
  theirs <- mixsmsn_parameters(reference)
  fit <- lpa(data, names(data), 2, distribution = "skew_t", covariance_model = "full",
             df = "equal", n_starts = 4, seed = 1, tol = 1e-10, max_iter = 20000)
  ours <- as.data.frame(fit, what = "fit")
  # The tolerances of the skew-normal comparison with mixsmsn
  # (test-packages-lpa-distribution.R), absolute: two programs' EM maxima.
  # latents is not below mixsmsn, whose degrees of freedom are updated by a
  # one-dimensional search at a looser precision.
  expect_gte(ours$log_likelihood, reference$logLik - 1e-4)
  expect_reference(ours$log_likelihood, reference$logLik, reference = "mixsmsn",
                   covers = c("lpa()", "as.data.frame.latents_lpa_distribution()"),
                   quantity = "maximised log likelihood, skew-t, st1", tolerance = 1e-3, measure = "absolute")
  cells <- list(c("profile_1", "profile_2"), colnames(y))
  expect_reference(matrix(fit$parameters$means, 2L, dimnames = cells),
                   matrix(do.call(rbind, lapply(theirs, `[[`, "location")), 2L, dimnames = cells),
                   reference = "mixsmsn", covers = "lpa()", quantity = "profile locations, skew-t, st1",
                   tolerance = 1e-2, measure = "absolute")
  expect_reference(matrix(fit$parameters$skews, 2L, dimnames = cells),
                   matrix(do.call(rbind, lapply(theirs, `[[`, "skew")), 2L, dimnames = cells),
                   reference = "mixsmsn", covers = "lpa()", quantity = "profile skews, skew-t, st1",
                   tolerance = 1e-2, measure = "absolute")
  # The likelihood is flat in the degrees of freedom: 5 percent of their size.
  expect_reference(fit$parameters$df[[1L]], reference$nu, reference = "mixsmsn", covers = "lpa()",
                   quantity = "degrees of freedom (one for both profiles), skew-t, st1",
                   tolerance = 0.05, measure = "relative")
})

test_that("the grid over distributions agrees with mixsmsn's four families", {
  skip_without_reference("mixsmsn")
  data <- packages_grid_data("og2")
  y <- as.matrix(data)
  families <- c(normal = "Normal", t = "t", skew_normal = "Skew.normal", skew_t = "Skew.t")
  # One and two components; mixsmsn has full scale matrices of each component
  # (VVV) and one number of degrees of freedom for all (df = "equal").
  grid <- grid_checked(data, names(data), n_profiles = 1:2, model = "VVV",
                        distribution = names(families), df = "equal", n_starts = 4, seed = 1,
                        tol = 1e-10, max_iter = 20000)
  table <- get_candidates(grid)
  theirs <- vapply(seq_len(nrow(table)), \(row) {
    set.seed(1)
    mixsmsn::smsn.mmix(y, nu = 6, g = table$n_profiles[[row]],
                       family = families[[table$distribution[[row]]]], get.init = TRUE,
                       criteria = TRUE, group = FALSE, error = 1e-10, iter.max = 5000,
                       uni.Gama = FALSE, calc.im = FALSE)$logLik
  }, numeric(1))
  # One skew-normal profile has a maximum for each direction of its skew, and
  # the released skew-normal fit of one profile has one start whatever
  # `n_starts` is: on these data it ends at the lower maximum (-3100.985);
  # mixsmsn's (-3094.826) is where the same EM ends from the opposite direction
  # (equivalence/over-extraction/RESULTS.md). The skew-t fit of one profile
  # starts from both.
  single <- table$candidate == "profiles1_VVV_skew_normal"
  # 1e-2 absolute on log likelihoods of about -3000: mixsmsn stops on its own
  # criterion and searches the degrees of freedom coarsely; fixed before the
  # run. latents must not be below it by more than that.
  expect_true(all(table$log_likelihood[!single] >= theirs[!single] - 1e-2))
  quantity <- "log likelihood of each cell, og2, 1 and 2 profiles x four distributions, VVV"
  expect_reference(table$log_likelihood[!single], theirs[!single], reference = "mixsmsn",
                   covers = c("enumerate_lpa()", "get_candidates()"), tolerance = 1e-2,
                   measure = "absolute", key = table$candidate[!single], quantity = quantity)
  expect_known_difference(
    table$log_likelihood[single], theirs[single], reference = "mixsmsn",
    covers = c("enumerate_lpa()", "get_candidates()"), tolerance = 1e-2, measure = "absolute",
    key = table$candidate[single], quantity = quantity,
    reason = paste("One skew-normal profile is fitted from one start (the released engine), which ends",
                   "at the lower of the two maxima, one for each direction of the skew, on these data."))
})

test_that("the t cells of the grid agree with teigen", {
  skip_without_reference("teigen")
  # st1: two heavy-tailed groups (6 degrees of freedom), so the degrees of
  # freedom of the t cells are inside their bounds. teigen's "UUUU" is full
  # scale matrices and degrees of freedom of each component (VVV), "UUUC" one
  # number of degrees of freedom for all (df = "equal").
  data <- packages_grid_data("st1")
  y <- as.matrix(data)
  compare <- function(teigen_model, counts, ...) {
    grid <- grid_checked(data, names(data), n_profiles = counts, model = "VVV", distribution = "t",
                          n_starts = 4, seed = 1, tol = 1e-10, max_iter = 20000, ...)
    table <- get_candidates(grid)
    theirs <- lapply(table$n_profiles, \(g) {
      teigen::teigen(y, Gs = g, models = teigen_model, scale = FALSE, dfupdate = "numeric",
                     init = "kmeans", verbose = FALSE, eps = c(1e-10, 1e-10))
    })
    their_log_likelihood <- vapply(theirs, \(reference) reference$logl, numeric(1))
    # The tolerances of the t comparison with teigen
    # (test-packages-lpa-distribution.R), absolute: two programs' EM maxima.
    expect_true(all(table$log_likelihood >= their_log_likelihood - 1e-4))
    expect_reference(table$log_likelihood, their_log_likelihood, reference = "teigen",
                     covers = c("enumerate_lpa()", "get_candidates()",
                                "as.data.frame.latents_distribution_enumeration()"),
                     tolerance = 1e-3, measure = "absolute", key = table$candidate,
                     quantity = sprintf("log likelihood of each t cell, st1, VVV (%s)", teigen_model))
    # teigen's BIC is 2 logL - m log(n).
    their_parameters <- vapply(theirs, \(reference) {
      (2 * reference$logl - reference$bic) / log(nrow(y))
    }, numeric(1))
    expect_reference(table$n_parameters, their_parameters, reference = "teigen",
                     covers = c("enumerate_lpa()", "get_candidates()"), tolerance = 1e-8,
                     measure = "relative", key = table$candidate,
                     quantity = sprintf("number of parameters of each t cell, st1 (%s)", teigen_model))
    expect_reference(table$min_df, vapply(theirs, \(reference) min(reference$parameters$df), numeric(1)),
                     reference = "teigen", covers = c("enumerate_lpa()", "get_candidates()"),
                     tolerance = 1e-2, measure = "absolute", key = table$candidate,
                     quantity = sprintf("smallest degrees of freedom of each t cell, st1 (%s)", teigen_model))
  }
  compare("UUUU", 1:2)
  # One component has nothing to hold equal, and teigen fits no "UUUC" model to it.
  compare("UUUC", 2L, df = "equal")
})
