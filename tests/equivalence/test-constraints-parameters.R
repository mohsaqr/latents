# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Fixed and equal means, variances and class proportions in lpa():
# `constraints` with a `parameter` column (R/parameter-constraints.R;
# ledger rows CON-01 and LPA-09). References:
#   Mplus 9.1.1 Demo   four models of the kit equivalence/constraints-parameters
#                      (`@` and equality labels on means and variances,
#                      [c#1@0], MODEL CONSTRAINT for one class proportion
#                      fixed with the others free), under MLR and under ML
#                      with the observed information, stored in
#                      fixtures/constraints-parameters-mplus.json.
#   Latent GOLD 6.1    three of the four with its fixed and equality
#                      restrictions (lpa3's restriction is not linear in its
#                      logits), fixtures/constraints-parameters-latentgold.json.
#   mclust 6.1.3       equal mixing proportions (emControl(equalPro = TRUE)),
#                      the Mplus `[c#1@0]` of a two-class model, for EEI
#                      (its meVVI() ignores equalPro); MoEClust's equalPro
#                      for EEI and VVI; Rmixmod's Gaussian_p_Lk_Bk (VVI).
#   stats::nlminb()    the constrained likelihood written from its definition,
#                      and stats::optimHess() for the standard errors.
# Tolerances: half a unit of the reference's last printed place (Mplus three
# decimals, its class proportions five; Latent GOLD four) plus 1e-6 of the
# value; mclust, MoEClust and Rmixmod where their EM stops (1e-5 on the log
# likelihood, 1e-4 on the means). Mplus's MLR errors
# against latents' robust errors times sqrt((n - 1) / n) (Mplus's sandwich
# has no CR1 factor); every ML and Latent GOLD error against the observed
# information. A parameter the reference holds fixed must have no standard
# error in latents.

mplus <- reference_fixture("fixtures/constraints-parameters-mplus.json")
latentgold <- reference_fixture("fixtures/constraints-parameters-latentgold.json")

read_case <- function(name) {
  utils::read.csv(reference_data(sprintf("data/constraints-%s.csv", name)))
}

# The latents constraints of each case: the restrictions of the Mplus input
# (and the Latent GOLD syntax) written as a table.
cases <- list(
  lpa2 = list(data = "lpa2", vars = c("y1", "y2", "y3"), k = 2L, model = "VVI",
              categorical = character(),
              rules = data.frame(
                class = c(1, 1, 2, 1, 2, 1, 2),
                parameter = c("mean", "mean", "mean", "variance", "variance",
                              "proportion", "proportion"),
                indicator = c("y1", "y3", "y2", "y2", "y2", NA, NA),
                value = c(0, NA, NA, 1, 1, NA, NA),
                equal = c(NA, "m", "m", NA, NA, "p", "p"))),
  lpa3 = list(data = "lpa3", vars = c("y1", "y2", "y3"), k = 3L, model = "EEI",
              categorical = character(),
              rules = data.frame(
                class = c(1, 2, 3, 1, 1),
                parameter = c("variance", "variance", "proportion", "mean", "mean"),
                indicator = c("y1", "y2", NA, "y1", "y2"),
                value = c(NA, NA, 0.5, NA, NA), equal = c("v", "v", NA, "q", "q"))),
  lpa3fix = list(data = "lpa3", vars = c("y1", "y2", "y3"), k = 3L, model = "EEI",
                 categorical = character(),
                 rules = data.frame(
                   class = c(1, 2, 3, 2, 1, 3, 1),
                   parameter = c("proportion", "proportion", "proportion", "mean", "mean",
                                 "mean", "variance"),
                   indicator = c(NA, NA, NA, "y3", "y1", "y2", "y3"),
                   value = c(0.2, 0.3, 0.5, 1, NA, NA, 2),
                   equal = c(NA, NA, NA, NA, "r", "r", NA))),
  mixed = list(data = "mixed", vars = c("y1", "y2", "u"), k = 2L, model = "VVI",
               categorical = "u",
               rules = data.frame(
                 class = c(1, 2, 1), parameter = c("mean", "mean", "probability"),
                 indicator = c("y1", "y1", "u"), category = c(NA, NA, "1"),
                 value = c(NA, NA, 0.2), equal = c("m", "m", NA))))

fit_case <- function(case) {
  spec <- cases[[case]]
  lpa(read_case(spec$data), spec$vars, spec$k, model = spec$model,
      categorical = spec$categorical, missing = "fiml", constraints = spec$rules,
      n_starts = 20L, seed = 1L, tol = 1e-12)
}
fits <- lapply(stats::setNames(names(cases), names(cases)), fit_case)

# latents' value and error of each reference row. Classes are pinned by the
# constraints in every case, so they are compared by number.
latents_rows <- function(fit, rows, vcov_type, scale = 1) {
  inference <- parameter_inference(fit, vcov_type = vcov_type)
  covariance <- attr(inference, "covariance")
  k <- fit$n_profiles
  one <- function(parameter, outcome, term) {
    at <- inference$parameter == parameter & inference$outcome == outcome &
      (is.na(term) & is.na(inference$term) | inference$term %in% term)
    if (!any(at)) return(c(NA_real_, NA_real_))
    stopifnot("one inference row" = sum(at) == 1L)
    c(inference$estimate[at], scale * inference$standard_error[at])
  }
  shared <- identical(fit$variance_model, "equal")
  probability_name <- function(j) sprintf("profile.probability.profile_%d.group_class_1", j)
  values <- t(vapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    switch(row$kind,
      mean = {
        estimate <- fit$means[row$class, row$indicator]
        c(estimate, one("mean", sprintf("profile_%d", row$class), row$indicator)[[2L]])
      },
      variance = {
        outcome <- if (shared) "shared" else sprintf("profile_%d", row$class)
        c(fit$variances[if (shared) 1L else row$class, row$indicator],
          one("variance", outcome, row$indicator)[[2L]])
      },
      threshold = , logit = {
        p0 <- fit$response_probabilities[[row$indicator]][row$class, "0"]
        error <- one("response", sprintf("profile_%d", row$class),
                     sprintf("%s:0", row$indicator))[[2L]] / (p0 * (1 - p0))
        sign <- if (identical(row$kind, "threshold")) 1 else -1
        c(sign * stats::qlogis(p0), error)
      },
      class_logit = {
        # Delta method from the proportions' covariance; a proportion the
        # constraints fix has none.
        p <- fit$profile_probabilities[1L, ]
        gradient <- stats::setNames(c(1 / p[[row$class]], -1 / p[[k]]),
                                    c(probability_name(row$class), probability_name(k)))
        gradient <- gradient[names(gradient) %in% rownames(covariance)]
        error <- if (length(gradient) == 0L) NA_real_ else
          sqrt(drop(gradient %*% covariance[names(gradient), names(gradient)] %*% gradient)) *
            scale
        c(log(p[[row$class]] / p[[k]]), error)
      },
      proportion = c(fit$profile_probabilities[1L, row$class],
                     one("probability", sprintf("profile_%d", row$class), "group_class_1")[[2L]]),
      stop("no latents value for kind ", row$kind))
  }, numeric(2)))
  data.frame(key = sprintf("class %s %s %s", rows$class, rows$kind,
                           ifelse(is.na(rows$indicator), "", rows$indicator)),
             estimate = values[, 1L], se = values[, 2L], stringsAsFactors = FALSE)
}

covers <- c("lpa()", "parameter_inference.multilpa()", "get_results.multilpa()")

compare_case <- function(fixture, program, case, estimator, digits, proportion_digits = digits) {
  fit <- fits[[case]]
  expected_fit <- fixture$fit[fixture$fit$case == case & fixture$fit$estimator == estimator, ]
  rows <- fixture$parameters[fixture$parameters$case == case &
                               fixture$parameters$estimator == estimator &
                               fixture$parameters$kind != "new", ]
  label <- sprintf("%s %s (%s)", program, case, estimator)
  expect_reference(as.integer(fit$n_parameters), as.integer(expected_fit$n_parameters),
                   reference = fixture, covers = covers,
                   quantity = sprintf("number of free parameters, %s", label), tolerance = 0)
  expect_reference(fit$log_likelihood, expected_fit$log_likelihood, reference = fixture,
                   covers = covers, quantity = sprintf("log likelihood, %s", label),
                   tolerance = 0.5 * 10^-digits + 1e-6 * abs(expected_fit$log_likelihood))
  n <- fit$n_observations
  robust <- identical(estimator, "MLR")
  ours <- latents_rows(fit, rows, if (robust) "robust" else "observed",
                       if (robust) sqrt((n - 1) / n) else 1)
  place <- ifelse(rows$kind == "proportion", proportion_digits, digits)
  tolerance <- max(0.5 * 10^-place + 1e-6 * abs(rows$estimate))
  expect_reference(ours[c("key", "estimate")],
                   data.frame(key = ours$key, estimate = rows$estimate),
                   reference = fixture, covers = covers,
                   quantity = sprintf("estimates, %s", label), tolerance = tolerance, key = "key")
  free <- !is.na(rows$se)
  if (identical(program, "Mplus") && identical(case, "lpa3")) {
    # One class proportion fixed with the others free is not linear in
    # Mplus's logits, so the input writes it through a NEW parameter in MODEL
    # CONSTRAINT. Mplus's errors of that model are a few percent off the
    # inverse Hessian of the likelihood (ML; T 0.166 against 0.1715) and from
    # the sandwich (MLR; T 0.158 against 0.1678), which stats::optimHess()
    # and the scores of the model's definition give and latents reproduces
    # (the test "with one proportion fixed" below); estimates and likelihood agree.
    # Latent GOLD has no such restriction to compare.
    expect_known_difference(
      ours[free, c("key", "se")], data.frame(key = ours$key[free], se = rows$se[free]),
      reference = fixture, covers = covers,
      quantity = sprintf("standard errors, %s", label),
      tolerance = 0.5 * 10^-digits + 1e-6, key = "key",
      reason = paste("Mplus's errors of a model constrained through a NEW parameter in MODEL",
                     "CONSTRAINT (one class proportion fixed, the others free) differ from the",
                     "inverse Hessian (ML, up to 3.3%) and the sandwich (MLR, up to 7%) of the",
                     "model's definition; latents' equal both."),
      agrees_with = "the inverse Hessian and sandwich of the model's definition (stats::optimHess())")
  } else {
    expect_reference(ours[free, c("key", "se")],
                     data.frame(key = ours$key[free], se = rows$se[free]),
                     reference = fixture, covers = covers,
                     quantity = sprintf("standard errors, %s", label),
                     tolerance = 0.5 * 10^-digits + 1e-6, key = "key")
  }
  # A parameter the reference holds fixed has no standard error in latents.
  held <- !free & rows$kind != "proportion"
  if (any(held)) {
    expect_reference(as.numeric(is.na(ours$se[held])), rep(1, sum(held)),
                     reference = fixture, covers = covers,
                     quantity = sprintf("parameters held fixed carry no standard error, %s", label),
                     tolerance = 0)
  }
}

test_that("fixed and equal means, variances and proportions are Mplus 9.1.1's (ML)", {
  invisible(lapply(c("lpa2", "lpa3", "lpa3fix", "mixed"), function(case) {
    compare_case(mplus, "Mplus", case, "ML", digits = 3L, proportion_digits = 5L)
  }))
})

test_that("fixed and equal means, variances and proportions are Mplus 9.1.1's (MLR)", {
  invisible(lapply(c("lpa2", "lpa3", "lpa3fix", "mixed"), function(case) {
    compare_case(mplus, "Mplus", case, "MLR", digits = 3L, proportion_digits = 5L)
  }))
})

test_that("fixed and equal means, variances and proportions are Latent GOLD 6.1's", {
  invisible(lapply(c("lpa2", "lpa3fix", "mixed"), function(case) {
    compare_case(latentgold, "Latent GOLD", case, "ML", digits = 4L)
  }))
})

test_that("the constrained maximum is the maximum of the model's definition", {
  # lpa2 written from its definition: class 1's y1 mean 0, its y3 mean equal
  # to class 2's y2 mean, y2's variances 1, proportions one half; eight free
  # parameters (means and log variances).
  fit <- fits[["lpa2"]]
  data <- as.matrix(read_case("lpa2"))
  loglik <- function(theta) {
    mean_1 <- c(0, theta[[1L]], theta[[2L]])
    mean_2 <- c(theta[[3L]], theta[[2L]], theta[[4L]])
    sd_1 <- sqrt(c(exp(theta[[5L]]), 1, exp(theta[[6L]])))
    sd_2 <- sqrt(c(exp(theta[[7L]]), 1, exp(theta[[8L]])))
    density <- function(mean, sd) {
      exp(rowSums(stats::dnorm(data, rep(mean, each = nrow(data)),
                               rep(sd, each = nrow(data)), log = TRUE)))
    }
    sum(log(0.5 * density(mean_1, sd_1) + 0.5 * density(mean_2, sd_2)))
  }
  at_fit <- c(fit$means[1L, "y2"], fit$means[1L, "y3"], fit$means[2L, "y1"],
              fit$means[2L, "y3"], log(fit$variances[1L, c("y1", "y3")]),
              log(fit$variances[2L, c("y1", "y3")]))
  optimum <- stats::nlminb(at_fit + 0.1, function(theta) -loglik(theta),
                           control = list(rel.tol = 1e-14, iter.max = 1000L))
  expect_reference(fit$log_likelihood, -optimum$objective, reference = "stats",
                   covers = "lpa()", tolerance = 1e-6,
                   quantity = "lpa2 log likelihood, against a general optimizer of its definition")
  expect_reference(unname(at_fit), optimum$par, reference = "stats",
                   covers = "lpa()", tolerance = 1e-4,
                   quantity = "lpa2 estimates, against a general optimizer of its definition")
  information <- stats::optimHess(at_fit, function(theta) -loglik(theta))
  inference <- parameter_inference(fit)
  error_of <- function(outcome, term) {
    inference$standard_error[inference$parameter == "mean" & inference$outcome == outcome &
                               inference$term == term]
  }
  mean_errors <- c(error_of("profile_1", "y2"), error_of("profile_1", "y3"),
                   error_of("profile_2", "y1"), error_of("profile_2", "y3"))
  expect_reference(mean_errors, sqrt(diag(solve(information)))[1:4],
                   reference = "stats", covers = "parameter_inference.multilpa()",
                   tolerance = 1e-5,
                   quantity = "lpa2 mean standard errors, against the Hessian of its definition")
})

test_that("with one proportion fixed, the errors are the inverse Hessian of the definition", {
  # lpa3: EEI, one shared variance for y1 and y2, class 1's y1 and y2 means
  # equal, class 3's proportion 0.5 (p1 = plogis(t) / 2, p2 = 0.5 - p1); the
  # reference Mplus differs from in its errors (above).
  fit <- fits[["lpa3"]]
  data <- as.matrix(read_case("lpa3"))
  loglik <- function(theta, total = TRUE) {
    means <- rbind(c(theta[[1L]], theta[[1L]], theta[[2L]]), theta[3:5], theta[6:8])
    sd <- sqrt(exp(theta[c(9L, 9L, 10L)]))
    share <- stats::plogis(theta[[11L]]) / 2
    density <- vapply(1:3, function(k) {
      log_density <- stats::dnorm(data, rep(means[k, ], each = nrow(data)),
                                  rep(sd, each = nrow(data)), log = TRUE)
      log_density[is.na(log_density)] <- 0
      exp(rowSums(log_density))
    }, numeric(nrow(data)))
    each <- log(drop(density %*% c(share, 0.5 - share, 0.5)))
    if (total) sum(each) else each
  }
  m <- fit$means
  at_fit <- c(m[1L, "y1"], m[1L, "y3"], m[2L, ], m[3L, ], log(fit$variances[1L, c("y1", "y3")]),
              stats::qlogis(2 * fit$profile_probabilities[1L, 1L]))
  expect_reference(fit$log_likelihood, loglik(at_fit), reference = "stats", covers = "lpa()",
                   tolerance = 1e-8, quantity = "lpa3 log likelihood, from the model's definition")
  covariance <- solve(stats::optimHess(at_fit, function(theta) -loglik(theta)))
  inference <- parameter_inference(fit)
  error_of <- function(outcome, term) {
    inference$standard_error[inference$parameter == "mean" & inference$outcome == outcome &
                               inference$term == term]
  }
  ours <- c(error_of("profile_1", "y1"), error_of("profile_1", "y3"),
            vapply(c("y1", "y2", "y3"), function(term) error_of("profile_2", term), 1),
            vapply(c("y1", "y2", "y3"), function(term) error_of("profile_3", term), 1),
            inference$standard_error[inference$parameter == "probability" &
                                       inference$outcome == "profile_1"])
  share <- stats::plogis(at_fit[[11L]])
  errors_of <- function(covariance) {
    c(sqrt(diag(covariance))[1:8], sqrt(covariance[11L, 11L]) * share * (1 - share) / 2)
  }
  expect_reference(unname(ours), unname(errors_of(covariance)), reference = "stats",
                   covers = "parameter_inference.multilpa()", tolerance = 1e-5,
                   quantity = "lpa3 errors of the means and of class 1's proportion, against the Hessian of its definition")
  # The sandwich: the same bread, the scores of each observation by central
  # differences (Mplus's MLR, without the factor n / (n - 1)).
  scores <- vapply(seq_along(at_fit), function(j) {
    step <- replace(numeric(length(at_fit)), j, 1e-5)
    (loglik(at_fit + step, total = FALSE) - loglik(at_fit - step, total = FALSE)) / 2e-5
  }, numeric(nrow(data)))
  sandwich <- covariance %*% crossprod(scores) %*% covariance
  robust <- parameter_inference(fit, vcov_type = "robust")
  robust_error <- function(outcome, term) {
    robust$standard_error[robust$parameter == "mean" & robust$outcome == outcome &
                            robust$term == term]
  }
  n <- nrow(data)
  ours_robust <- sqrt((n - 1) / n) *
    c(robust_error("profile_1", "y1"), robust_error("profile_1", "y3"),
      vapply(c("y1", "y2", "y3"), function(term) robust_error("profile_2", term), 1),
      vapply(c("y1", "y2", "y3"), function(term) robust_error("profile_3", term), 1),
      robust$standard_error[robust$parameter == "probability" &
                              robust$outcome == "profile_1"])
  expect_reference(unname(ours_robust), unname(errors_of(sandwich)), reference = "stats",
                   covers = "parameter_inference.multilpa()", tolerance = 1e-5,
                   quantity = "lpa3 robust errors, against the sandwich of its definition")
})

test_that("equal proportions are mclust's equalPro, MoEClust's and Rmixmod's", {
  data <- as.matrix(read_case("lpa2"))
  equal <- data.frame(class = 1:2, parameter = "proportion", equal = "p")
  ours <- lapply(c(EEI = "EEI", VVI = "VVI"), function(model) {
    lpa(as.data.frame(data), c("y1", "y2", "y3"), 2L, model = model, constraints = equal,
        n_starts = 20L, seed = 1L, tol = 1e-12)
  })
  # Classes in the order of their y1 means, as each reference numbers its own.
  sorted_means <- function(means) as.vector(means[, order(means[1L, ]), drop = FALSE])
  ours_means <- function(fit) sorted_means(t(fit$means))
  skip_without_reference("mclust")
  # mclust's own EM from a k-means partition, the proportions held equal. EEI
  # only: mclust 6.1.3's meVVI() with equalPro = TRUE returns the class counts
  # as proportions and a positive log likelihood, so it is no reference there.
  start <- mclust::unmap(withr::with_seed(1L, stats::kmeans(data, 2L, nstart = 20L))$cluster)
  reference <- mclust::meEEI(data, z = start,
                             control = mclust::emControl(equalPro = TRUE, tol = c(1e-12, 1e-12),
                                                         itmax = c(1e6, 1e6)))
  expect_reference(ours$EEI$log_likelihood, reference$loglik, reference = "mclust",
                   covers = "lpa()", tolerance = 1e-5,
                   quantity = "log likelihood with equal proportions, EEI")
  expect_reference(ours_means(ours$EEI), sorted_means(reference$parameters$mean),
                   reference = "mclust", covers = "lpa()", tolerance = 1e-4,
                   quantity = "means with equal proportions, EEI")
  expect_reference(unname(ours$EEI$profile_probabilities[1L, ]),
                   unname(reference$parameters$pro), reference = "mclust", covers = "lpa()",
                   tolerance = 1e-12, quantity = "equal proportions, EEI")
  expect_reference(as.integer(ours$EEI$n_parameters),
                   as.integer(mclust::nMclustParams("EEI", 3L, 2L, equalPro = TRUE)),
                   reference = "mclust", covers = "lpa()", tolerance = 0,
                   quantity = "parameter count with equal proportions, EEI")
  skip_without_reference("MoEClust")
  invisible(lapply(c("EEI", "VVI"), function(model) {
    moe <- MoEClust::MoE_clust(as.data.frame(data), G = 2L, modelNames = model, equalPro = TRUE,
                               tol = c(1e-12, 1e-12, 1e-8), itmax = c(1e6, 1e6, 1e6),
                               verbose = FALSE)
    expect_reference(ours[[model]]$log_likelihood, utils::tail(moe$loglik, 1L),
                     reference = "MoEClust", covers = "lpa()", tolerance = 1e-5,
                     quantity = sprintf("log likelihood with equal proportions, %s", model))
    expect_reference(ours_means(ours[[model]]), sorted_means(moe$parameters$mean),
                     reference = "MoEClust", covers = "lpa()", tolerance = 1e-4,
                     quantity = sprintf("means with equal proportions, %s", model))
    expect_reference(as.integer(ours[[model]]$n_parameters), as.integer(moe$df),
                     reference = "MoEClust", covers = "lpa()", tolerance = 0,
                     quantity = sprintf("parameter count with equal proportions, %s", model))
  }))
  skip_without_reference("Rmixmod")
  mixmod <- Rmixmod::mixmodCluster(
    as.data.frame(data), nbCluster = 2L,
    models = Rmixmod::mixmodGaussianModel(listModels = "Gaussian_p_Lk_Bk"),
    strategy = Rmixmod::mixmodStrategy(algo = "EM", nbTry = 10L, initMethod = "smallEM",
                                       epsilonInAlgo = 1e-12, nbIterationInAlgo = 5000L),
    seed = 1L)
  expect_reference(ours$VVI$log_likelihood, mixmod@bestResult@likelihood, reference = "Rmixmod",
                   covers = "lpa()", tolerance = 1e-5,
                   quantity = "log likelihood with equal proportions (Gaussian_p_Lk_Bk, VVI)")
  expect_reference(ours_means(ours$VVI), sorted_means(t(mixmod@bestResult@parameters@mean)),
                   reference = "Rmixmod", covers = "lpa()", tolerance = 1e-4,
                   quantity = "means with equal proportions (Gaussian_p_Lk_Bk, VVI)")
})
