# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# predict(fit, newdata, type = "known_class") of a fit with known classes: the probability of each known class given
# the indicators, P(h | y) proportional to P(h) f_h(y). Under invariance = "none" every known class has its own
# mixture and the model is mclust's MclustDA (Fraley and Raftery 2002): mclust::MclustDA() fits the same mixtures
# with its own EM and predict.MclustDA() applies the same rule with the training proportions as priors.
#
# Three kinds of case. (1) iris, one full-covariance component per species (MclustDA's EDDA form): both programs
# have the closed-form maximum (class means and covariances), so the posteriors agree to rounding. (2) Simulated
# classes of two well-separated components each (VVI): two EM runs to their own stopping rules reach the same
# maximum, and the posteriors agree to the precision of mclust's stopping rule (relative likelihood change 1e-5).
# (3) iris and the Swiss banknotes (mclust::banknote, 100 genuine and 100 counterfeit, six measurements; 40 notes
# held out), two VVI components per class: MclustDA's EM, started from its hierarchical clustering, stops at a
# lower likelihood than the 20 starts of lpa() in some classes (the test states by how much), so the two fits are
# different estimates and their posteriors are not compared. The rule itself is compared there with mclust's
# density at latents' estimates: mclust::dens() evaluates each class's mixture and the rule is applied in base R.

covers <- "predict.multilpa_known_class()"

discriminant_ours <- function(data, vars, known, n_profiles, model, rows = seq_len(nrow(data))) {
  fit <- lpa(data, vars, n_profiles = n_profiles, known_class = known, invariance = "none", model = model,
             n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000)
  predicted <- predict(fit, data[rows, vars, drop = FALSE], type = "known_class")
  levels <- sort(unique(as.character(data[[known]])))
  list(fit = fit,
       posterior = data.frame(row = rep(predicted$row, length(levels)), known_class = rep(levels, each = length(rows)),
                              probability = unlist(predicted[paste0("probability_", levels)], use.names = FALSE)),
       class = data.frame(row = predicted$row, known_class = match(predicted$known_class, levels)))
}

discriminant_theirs <- function(data, vars, known, n_profiles, model, rows = seq_len(nrow(data))) {
  # mclust evaluates a call to mclustBIC() in the caller's frame, where it is found only when mclust is attached.
  mclustBIC <- mclust::mclustBIC
  fit <- mclust::MclustDA(data[vars], data[[known]], G = n_profiles, modelNames = model, verbose = FALSE)
  predicted <- predict(fit, newdata = data[rows, vars, drop = FALSE])
  levels <- sort(unique(as.character(data[[known]])))
  list(fit = fit,
       posterior = data.frame(row = rep(seq_along(rows), length(levels)), known_class = rep(levels, each = length(rows)),
                              probability = as.vector(predicted$z[, levels])),
       class = data.frame(row = seq_along(rows), known_class = match(as.character(predicted$classification), levels)),
       log_likelihood = vapply(levels, \(h) fit$models[[h]]$loglik, numeric(1)))
}

class_log_likelihoods <- function(fit) {
  vapply(fit$views, \(view) view$log_likelihood, numeric(1))
}

test_that("one component per class: the posteriors of the known classes equal MclustDA's (iris)", {
  skip_without_reference("mclust")
  vars <- names(datasets::iris)[1:4]
  ours <- discriminant_ours(datasets::iris, vars, "Species", 1, "VVV")
  theirs <- discriminant_theirs(datasets::iris, vars, "Species", 1, "XXX")
  expect_reference(ours$posterior, theirs$posterior, reference = "mclust", covers = covers,
                   quantity = "probability of each known class given the indicators (iris, 1 VVV component per species)",
                   tolerance = 1e-8, key = c("row", "known_class"))
  expect_reference(ours$class, theirs$class, reference = "mclust", covers = covers,
                   quantity = "most probable known class (iris, 1 VVV component per species)", tolerance = 0, key = "row")
})

# mclust's log density of the rows of `x` under the mixture latents fitted in one known class (a view), its diagonal
# covariances given to mclust as its VVV model.
mclust_view_density <- function(view, x) {
  estimates <- coef(view)
  vars <- colnames(x)
  k <- view$n_profiles
  means <- vapply(seq_len(k), \(j) estimates[sprintf("measurement.mean.profile_%d.%s", j, vars)], numeric(length(vars)))
  variances <- vapply(seq_len(k), \(j) estimates[sprintf("measurement.variance.profile_%d.%s", j, vars)],
                      numeric(length(vars)))
  shares <- estimates[sprintf("profile.probability.profile_%d.group_class_1", seq_len(k))]
  sigma <- array(unlist(lapply(seq_len(k), \(j) diag(variances[, j]))), c(length(vars), length(vars), k))
  parameters <- list(pro = unname(shares), mean = unname(means),
                     variance = list(modelName = "VVV", d = length(vars), G = k, sigma = sigma,
                                     cholsigma = array(apply(sigma, 3L, chol), dim(sigma))))
  mclust::dens(data = x, modelName = "VVV", parameters = parameters, logarithm = TRUE)
}

# P(h | y) proportional to P(h) f_h(y), with f_h from mclust at latents' estimates.
rule_at_estimates <- function(fit, x) {
  levels <- fit$known_class$levels
  joint <- vapply(levels, \(h) log(fit$known_class$proportions[[h]]) + mclust_view_density(fit$views[[h]], x),
                  numeric(nrow(x)))
  weights <- exp(joint - apply(joint, 1L, max))
  posterior <- weights / rowSums(weights)
  data.frame(row = rep(seq_len(nrow(x)), length(levels)), known_class = rep(levels, each = nrow(x)),
             probability = as.vector(posterior))
}

separated_classes <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, globalenv()), add = TRUE)
  set.seed(31)
  n <- 400
  group <- sample(c("control", "treated"), n, replace = TRUE, prob = c(0.6, 0.4))
  component <- sample(1:2, n, replace = TRUE, prob = c(0.55, 0.45))
  shift <- ifelse(group == "control", 0, 1.5)
  data.frame(group = group, y1 = shift + c(-3, 3)[component] + stats::rnorm(n, sd = c(0.8, 1.1)[component]),
             y2 = -shift + c(2.5, -2.5)[component] + stats::rnorm(n, sd = c(1, 0.7)[component]),
             y3 = shift * c(1, -1)[component] + stats::rnorm(n), stringsAsFactors = FALSE)
}

test_that("two separated components per class: the same maxima and the same posteriors as MclustDA", {
  skip_without_reference("mclust")
  data <- separated_classes()
  vars <- c("y1", "y2", "y3")
  ours <- discriminant_ours(data, vars, "group", 2, "VVI")
  theirs <- discriminant_theirs(data, vars, "group", 2, "VVI")
  expect_reference(data.frame(known_class = names(theirs$log_likelihood),
                              log_likelihood = unname(class_log_likelihoods(ours$fit)[names(theirs$log_likelihood)])),
                   data.frame(known_class = names(theirs$log_likelihood), log_likelihood = unname(theirs$log_likelihood)),
                   reference = "mclust", covers = covers,
                   quantity = "log likelihood of each known class's mixture (simulated, 2 VVI components per class)",
                   tolerance = 1e-3, key = "known_class")
  expect_reference(ours$posterior, theirs$posterior, reference = "mclust", covers = covers,
                   quantity = "probability of each known class given the indicators (simulated, 2 VVI components per class)",
                   tolerance = 5e-3, key = c("row", "known_class"))
})

test_that("two components per class: the rule equals mclust's density at latents' estimates (iris, banknote)", {
  skip_without_reference("mclust")
  vars <- names(datasets::iris)[1:4]
  ours <- discriminant_ours(datasets::iris, vars, "Species", 2, "VVI")
  expect_reference(ours$posterior, rule_at_estimates(ours$fit, as.matrix(datasets::iris[vars])), reference = "mclust",
                   covers = covers,
                   quantity = "probability of each known class from mclust's densities at latents' estimates (iris, 2 VVI)",
                   tolerance = 1e-10, key = c("row", "known_class"))
  # MclustDA's own EM stops below latents' maximum in some class, never above it.
  theirs <- discriminant_theirs(datasets::iris, vars, "Species", 2, "VVI")
  gain <- class_log_likelihoods(ours$fit)[names(theirs$log_likelihood)] - theirs$log_likelihood
  expect_true(all(gain > -1e-3))
  expect_gt(max(gain), 1)

  utils::data("banknote", package = "mclust", envir = environment())
  notes <- setdiff(names(banknote), "Status")
  banknote$Status <- as.character(banknote$Status)
  held_out <- seq(5L, 200L, by = 5L)
  training <- banknote[-held_out, ]
  fit <- lpa(training, notes, n_profiles = 2, known_class = "Status", invariance = "none", model = "VVI",
             n_starts = 20, seed = 1, tol = 1e-12, max_iter = 5000)
  predicted <- predict(fit, banknote[held_out, notes], type = "known_class")
  levels <- fit$known_class$levels
  expect_reference(data.frame(row = rep(predicted$row, 2L), known_class = rep(levels, each = nrow(predicted)),
                              probability = unlist(predicted[paste0("probability_", levels)], use.names = FALSE)),
                   rule_at_estimates(fit, as.matrix(banknote[held_out, notes])), reference = "mclust", covers = covers,
                   quantity = "probability of each known class of 40 held-out banknotes from mclust's densities at latents' estimates (2 VVI)",
                   tolerance = 1e-10, key = c("row", "known_class"))
  # Against the truth: the held-out notes' own status.
  expect_gte(mean(predicted$known_class == banknote$Status[held_out]), 0.95)
})
