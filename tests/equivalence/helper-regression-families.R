# The six models of equivalence/mplus-fixtures case 18 (regression-families-wide),
# fitted in latents as the case states them, and their rows lined up with the
# stored Mplus 9.1.1 reference (fixtures/regression-families-mplus.json, by
# fixtures/make-regression-families-mplus.R). Used by
# test-censored-regression.R and test-zero-inflated-regression.R.

regression_families_columns <- c("ya", "xa", "za", "yb", "xb", paste0("c", 1:5), "ud", "xd", "zd",
                                 paste0("e", 1:5), paste0("f", 1:5))

#' The case's data: one column group per model, padded with missing values
#' @return A data frame of 1200 rows.
regression_families_data <- function() {
  path <- reference_data("data/regression-families-wide.dat")
  stats::setNames(utils::read.table(path, na.strings = "."), regression_families_columns)
}

#' Five waves of one trajectory model, long, one row per person and wave
#' @param data regression_families_data().
#' @param prefix The model's wave columns ("c", "e" or "f").
#' @return A data frame: id, wave (0-4), score.
regression_families_long <- function(data, prefix) {
  wide <- data[!is.na(data[[paste0(prefix, 1L)]]), paste0(prefix, 1:5)]
  data.frame(id = rep(seq_len(nrow(wide)), each = 5L), wave = rep(0:4, nrow(wide)),
             score = as.vector(t(as.matrix(wide))))
}

#' The latents fit of one model, as the Mplus input states it
#' @param model One of the case's model names.
#' @return A latents_mixture_regression fit.
regression_families_fit <- function(model) {
  data <- regression_families_data()
  rows <- function(columns) data[stats::complete.cases(data[columns]), columns]
  # tol = 1e-12 as the case; cnormabove at 1e-14, where at 1e-12 the EM
  # stopped 3.4e-6 short in the class shares (a direction in which the
  # likelihood is flat to 1e-8; diagnosed against Mplus's eight-digit
  # RESULTS file in case 18).
  common <- list(n_starts = 20L, seed = 1L, tol = 1e-12, max_iter = 5000L)
  call <- switch(model,
    tobitheavy = list(formula = ya ~ xa + za, data = rows(c("ya", "xa", "za")), n_classes = 2,
                      family = "censored_normal", censoring = "below"),
    tobitabove = list(formula = yb ~ xb, data = rows(c("yb", "xb")), n_classes = 3, family = "censored_normal",
                      censoring = "above", variance = "equal"),
    cnormabove = list(formula = score ~ wave, data = regression_families_long(data, "c"), n_classes = 2,
                      family = "censored_normal", censoring = "above", id = "id", class_level = "group",
                      variance = "equal", tol = 1e-14),
    zinbcov = list(formula = ud ~ xd, data = rows(c("ud", "xd", "zd")), n_classes = 2,
                   family = "zero_inflated_negative_binomial", inflation = "equal",
                   inflation_covariates = ~ zd),
    ziptraj = list(formula = score ~ wave, data = regression_families_long(data, "e"), n_classes = 2,
                   family = "zero_inflated_poisson", id = "id", class_level = "group", inflation = "varying"),
    zinbtraj = list(formula = score ~ wave, data = regression_families_long(data, "f"), n_classes = 2,
                    family = "zero_inflated_negative_binomial", id = "id", class_level = "group",
                    inflation = "equal", inflation_covariates = ~ wave, variance = "equal"))
  # modifyList() keeps only named elements: the formula is named in each call.
  do.call(mixture_regression, utils::modifyList(common, call))
}

#' latents' values for every stored Mplus row of the given models
#'
#' Classes are paired by their intercept (latents' class for Mplus's class
#' k is the one at the same rank). A residual variance is latents' sigma^2
#' with error 2 sigma se(sigma); a dispersion is latents' NB2 alpha; an
#' inflation logit is read from get_results(fit, "inflation"). Mplus's
#' [c#j] = log(P(j) / P(K)) is a contrast of latents' membership
#' intercepts, its error by the delta method from vcov().
#' @param models Model names.
#' @param fixture reference_fixture() of regression-families-mplus.json.
#' @return A list of data frames, each `key` plus `actual` and `expected`
#'   columns: fit (log likelihood, parameters, BIC), estimates, errors,
#'   proportions, logits.
regression_families_rows <- function(models, fixture) {
  one <- function(model) {
    fit <- regression_families_fit(model)
    rows <- fixture$parameters[fixture$parameters$model == model, , drop = FALSE]
    coefficients <- as.data.frame(get_results(fit, "coefficients"))
    classes <- as.data.frame(get_results(fit, "classes"))
    inflation <- if (any(rows$kind == "inflation")) as.data.frame(get_results(fit, "inflation"))
    theirs <- rows[rows$kind == "coefficient" & rows$term == "(Intercept)", , drop = FALSE]
    ours <- coefficients[coefficients$term == "(Intercept)", , drop = FALSE]
    pairing <- stats::setNames(as.integer(sub("class_", "", ours$class[order(ours$estimate)])),
                               theirs$mplus_class[order(theirs$estimate)])
    latents_class <- function(k) sprintf("class_%d", pairing[[as.character(k)]])
    values <- t(vapply(seq_len(nrow(rows)), function(i) {
      class <- if (is.na(rows$mplus_class[[i]])) NA_character_ else latents_class(rows$mplus_class[[i]])
      term <- rows$term[[i]]
      on_class <- classes$class == class
      switch(rows$kind[[i]],
        coefficient = unlist(coefficients[coefficients$class == class & coefficients$term == term,
                                          c("estimate", "std_error")]),
        variance = c(classes$sigma[on_class]^2, 2 * classes$sigma[on_class] * classes$sigma_std_error[on_class]),
        dispersion = c(classes$dispersion[on_class], classes$dispersion_std_error[on_class]),
        inflation = unlist(inflation[inflation$class %in% c(if (is.na(class)) "all" else class, "common") &
                                       inflation$term == term, c("estimate", "std_error")]))
    }, numeric(2)))
    key <- sprintf("%s: %s %s %s", model,
                   ifelse(is.na(rows$mplus_class), "all classes", paste("class", rows$mplus_class)),
                   rows$kind, rows$term)
    estimates <- stats::coef(fit)
    covariance <- stats::vcov(fit)
    n_classes <- nrow(classes)
    logits <- fixture$logits[fixture$logits$model == model, , drop = FALSE]
    contrast <- vapply(logits$j, function(j) {
      weights <- stats::setNames(numeric(length(estimates)), names(estimates))
      add <- function(k, sign) {
        if (k != 1L) {
          name <- sprintf("membership.class_%d.(Intercept)", k)
          weights[[name]] <<- weights[[name]] + sign
        }
      }
      add(pairing[[as.character(j)]], 1)
      add(pairing[[as.character(n_classes)]], -1)
      c(sum(weights * estimates), sqrt(drop(crossprod(weights, covariance %*% weights))))
    }, numeric(2))
    statistics <- as.data.frame(get_results(fit, "fit"))
    reference_fit <- fixture$fit[fixture$fit$model == model, , drop = FALSE]
    proportions <- fixture$proportions[fixture$proportions$model == model, , drop = FALSE]
    shares <- stats::setNames(classes$prior, classes$class)
    list(
      fit = data.frame(key = paste0(model, ": ", c("log likelihood", "parameters", "BIC")),
                       quantity = c("log likelihood", "parameters", "BIC"),
                       actual = c(statistics$log_likelihood, statistics$n_parameters, statistics$bic),
                       expected = c(reference_fit$log_likelihood, reference_fit$n_parameters, reference_fit$bic)),
      estimates = data.frame(key = key, actual = values[, 1L], expected = rows$estimate),
      errors = data.frame(key = key, actual = values[, 2L], expected = rows$se),
      proportions = data.frame(key = sprintf("%s: class %d", model, proportions$mplus_class),
                               actual = unname(shares[vapply(proportions$mplus_class, latents_class, "")]),
                               expected = proportions$proportion),
      logits = data.frame(key = sprintf("%s: [c#%d]", model, logits$j), actual = contrast[1L, ],
                          expected = logits$estimate, actual_se = contrast[2L, ], expected_se = logits$se))
  }
  compared <- lapply(models, one)
  parts <- c("fit", "estimates", "errors", "proportions", "logits")
  stats::setNames(lapply(parts, function(part) do.call(rbind, lapply(compared, `[[`, part))), parts)
}

#' One side of a lined-up table, as expect_reference() compares it
#' @param frame A part of regression_families_rows().
#' @param column "actual", "expected", "actual_se" or "expected_se".
#' @return A data frame: key, value.
regression_families_side <- function(frame, column) {
  data.frame(key = frame$key, value = frame[[column]])
}
