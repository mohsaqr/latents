# The factor mixture models of Clark et al. (2013), FMM-2, FMM-3 and FMM-4,
# Mplus TYPE = MIXTURE with MLR, against fmm(intercepts =, factor_variances =):
#   fmm2: intercepts and loadings equal across classes, factor means by class
#         (the first class's zero), one factor covariance matrix
#         (fmm(intercepts = "equal", factor_variances = "equal"));
#   fmm3: as fmm2 with a factor covariance matrix in every class
#         (fmm(intercepts = "equal", factor_variances = "varying"));
#   fmm4: intercepts by class, factor means zero, a factor covariance matrix in
#         every class, loadings equal (fmm(factor_variances = "varying")).
# Unique variances are equal across classes in all three. Compared: the log
# likelihood, parameter count, criteria and MLR scaling correction; the class
# proportions; every loading, intercept, unique variance, factor mean, factor
# variance and covariance with its robust error; and the class means and
# covariances the model implies (OUTPUT: RESIDUAL).
#
# Parameterisation. fmm() identifies the factors by reference indicators: with
# q factors, indicator j <= q loads one on factor j and zero on the other
# first q factors, the other loadings free, and the factors correlate. With
# two factors this is an exploratory model (no simple structure), written
# here as Mplus's F1 BY y1@1 y2@0 y3-y8; F2 BY y1@0 y2@1 y3-y8 (as
# ../fmm-oracles/mplus/make-efa-inputs.R). y1 and y2 measure different
# simulated factors: reference indicators of one factor make the factors
# nearly collinear, and every Mplus start fails (../fmm-oracles/mplus,
# Finding 7). Equal intercepts carry labels in every class (nu1-nu8): Mplus's
# mixture default lets intercepts vary, and naming them in %OVERALL% does not
# hold them equal (../fmm-oracles/mplus/README.md). Every factor mean, factor
# variance and covariance is stated in every class rather than left to
# Mplus's mixture defaults.
#
# Conventions compared, not loosened:
# - Mplus's MLR standard errors carry no small-sample factor (CR0); latents'
#   robust errors are CR1, sqrt(n / (n - 1)) times larger (../test-mplus-robust.R),
#   so latents' are compared times sqrt((n - 1) / n).
# - Mplus's reference class (factor means fixed at zero) is its class 1, and
#   fmm()'s is its first profile. The classes are paired by the implied mean of
#   y1 and fmm()'s profiles renumbered to Mplus's (the internal
#   latents:::.multilpa_permute_profiles(), as ../test-fmm-oracles.R), which
#   moves its reference (the intercepts become the new first profile's means,
#   the factor means are measured from it) and recomputes the errors in that
#   parameterisation.
#
# FMM-1 is lpa()'s EEI at two classes, and FMM-5 is the mixture of factor
# analysers UCU (case 14); they are not repeated here.
#
# The full case (two factors, eight indicators, three classes) needs full
# Mplus; its twin (one factor, six indicators, two classes) runs on the Mplus
# Demo and checks the inputs and the comparison on real Mplus output. One
# constructor builds both.

fmm_clark_case <- function(size = c("full", "demo")) {
  size <- match.arg(size)
  full <- identical(size, "full")
  n_factors <- if (full) 2L else 1L
  n_classes <- if (full) 3L else 2L
  n_indicators <- if (full) 8L else 6L
  indicators <- paste0("y", seq_len(n_indicators))
  factors <- paste0("F", seq_len(n_factors))
  span <- sprintf("%s-%s", indicators[1L], indicators[n_indicators])

  # FMM-3 is the truth: equal intercepts and loadings, factor means and factor
  # covariances by class. The factor means are 3 to 3.5 factor standard
  # deviations apart, so the classes are well separated and every class holds
  # at least a quarter of the rows (no small-class maxima).
  simulate <- function() {
    with_seed(113L, {
      if (full) {
        n <- 1000L
        factor_of <- c(1L, 2L, 1L, 1L, 1L, 2L, 2L, 2L)
        sizes <- c(1, 1, 0.9, 0.8, 1.1, 0.9, 1.2, 0.8)
        intercepts <- c(0, 0, 0.5, -0.3, 0.2, 0.4, -0.2, 0.1)
        uniques <- c(0.4, 0.5, 0.45, 0.5, 0.35, 0.4, 0.5, 0.45)
        factor_means <- rbind(c(0, 0), c(3.5, 0.5), c(1, 3.5))
        factor_covariances <- list(matrix(c(1, 0.3, 0.3, 1), 2L),
                                   matrix(c(0.6, 0.2, 0.2, 1.2), 2L),
                                   matrix(c(1.3, 0.4, 0.4, 0.7), 2L))
        shares <- c(0.4, 0.35, 0.25)
      } else {
        n <- 800L
        factor_of <- rep(1L, n_indicators)
        sizes <- c(1, 0.9, 0.8, 1.1, 0.7, 1.2)
        intercepts <- c(0, 0.3, -0.2, 0.1, 0.4, -0.3)
        uniques <- c(0.4, 0.5, 0.45, 0.5, 0.35, 0.45)
        factor_means <- rbind(0, 3)
        factor_covariances <- list(matrix(1), matrix(0.6))
        shares <- c(0.6, 0.4)
      }
      loadings <- matrix(0, n_indicators, n_factors)
      loadings[cbind(seq_len(n_indicators), factor_of)] <- sizes
      class <- sample(seq_len(n_classes), n, replace = TRUE, prob = shares)
      roots <- lapply(factor_covariances, chol)
      scores <- t(vapply(class, \(k) factor_means[k, ] +
                           drop(stats::rnorm(n_factors) %*% roots[[k]]), numeric(n_factors)))
      scores <- matrix(scores, n, n_factors)
      values <- matrix(intercepts, n, n_indicators, byrow = TRUE) + scores %*% t(loadings) +
        matrix(stats::rnorm(n * n_indicators), n) %*% diag(sqrt(uniques))
      colnames(values) <- indicators
      as.data.frame(values)
    })
  }

  # Mplus's switches of each model, as fmm()'s.
  switches <- list(
    fmm2 = list(name = "FMM-2", intercepts = "equal", factor_variances = "equal"),
    fmm3 = list(name = "FMM-3", intercepts = "equal", factor_variances = "varying"),
    fmm4 = list(name = "FMM-4", intercepts = "varying", factor_variances = "varying"))

  model <- function(which) {
    switch_set <- switches[[which]]
    equal_intercepts <- identical(switch_set$intercepts, "equal")
    by_class <- identical(switch_set$factor_variances, "varying")
    # Reference indicators: indicator j <= q loads 1 on factor j, 0 on the
    # other first q factors; the rest are free.
    by_lines <- vapply(seq_len(n_factors), \(f) sprintf(
      "%s BY %s;", factors[f], paste(c(sprintf("%s@%d", indicators[seq_len(n_factors)],
                                               as.integer(seq_len(n_factors) == f)),
                                       indicators[-seq_len(n_factors)]), collapse = " ")),
      character(1))
    covariance_lines <- c(sprintf("%s;", factors),
                          if (n_factors > 1L) sprintf("%s WITH %s;", factors[1L], factors[2L]))
    class_lines <- \(k) c(
      sprintf("%%c#%d%%", k),
      sprintf("[%s];", paste0(factors, if (equal_intercepts && k > 1L) "" else "@0",
                              collapse = " ")),
      if (by_class) covariance_lines,
      if (equal_intercepts) sprintf("[%s] (nu1-nu%d);", span, n_indicators) else
        sprintf("[%s];", span))
    lines <- c("%OVERALL%", by_lines, covariance_lines, sprintf("[%s];", span),
               sprintf("%s;", span), unlist(lapply(seq_len(n_classes), class_lines)))
    \(names) mplus_input(
      title = sprintf("%s: %s, %d factor(s), %d classes, MLR",
                      if (full) "fmm-clark" else "fmm-clark-small", switch_set$name,
                      n_factors, n_classes),
      names = names, use = indicators,
      variable = sprintf("CLASSES = c(%d);", n_classes),
      analysis = c("TYPE = MIXTURE;", "ESTIMATOR = MLR;", "STARTS = 400 80;",
                   "STITERATIONS = 20;", "PROCESSORS = 1;",
                   # Converge past Mplus's defaults, as ../fmm-oracles/mplus: fmm()
                   # fits at tol = 1e-14.
                   "LOGCRITERION = 0.0000000001;", "RLOGCRITERION = 0.000000000001;",
                   "MCONVERGENCE = 0.000000001;", "MITERATIONS = 5000;"),
      model = lines, output = "TECH1 RESIDUAL")
  }

  # tol = 1e-14: the estimates are compared at Mplus's three printed decimals
  # and the class proportions at five. fmm()'s EM is slow along flat
  # directions of the likelihood: on these data's first six indicators (two
  # factors, three classes), FMM-3 and FMM-4 at tol = 1e-12 stopped with
  # gradients up to 7e-4 and factor covariances and class proportions up to
  # 1.2e-5 from the maximum (log likelihood within 4e-12), enough to flip
  # printed digits; at 1e-14 the gradient is below 1e-5.
  fit <- function(data) {
    one <- \(which) {
      switch_set <- switches[[which]]
      latents::fmm(data, indicators, n_profiles = n_classes, n_factors = n_factors,
                   intercepts = switch_set$intercepts,
                   factor_variances = switch_set$factor_variances,
                   n_starts = 20, seed = 1, tol = 1e-14, max_iter = 20000)
    }
    stats::setNames(lapply(names(switches), one), names(switches))
  }

  compare <- function(outputs, fits, data) {
    rows <- lapply(names(fits), \(name) compare_clark(outputs[[name]], fits[[name]], name,
                                                      n = nrow(data)))
    do.call(rbind, rows)
  }

  compare_clark <- function(output, fit, name, n) {
    label <- switches[[name]]$name
    implied <- mplus_class_implied(output$output)
    # Pair by the implied mean of y1, then renumber fmm()'s profiles so that
    # profile k is Mplus's class k (and fmm()'s reference is Mplus's class 1).
    key <- implied$means[implied$means$indicator == "y1", ]
    ours <- as.data.frame(latents::get_results(fit, "profiles"))
    ours <- ours[ours$indicator == "y1", ]
    pairs <- pair_classes(stats::setNames(key$mean, key$class),
                          stats::setNames(ours$mean, ours$profile))
    order <- unname(pairs[as.character(seq_len(n_classes))])
    fit <- latents:::.multilpa_permute_profiles(fit, order)
    summary <- mplus_summary(output)
    criteria <- latents::get_results(fit, "information_criteria")
    robust <- latents::parameter_inference(fit, vcov_type = "robust")
    proportions <- mplus_model_proportions(output$output)
    shares <- as.data.frame(latents::get_results(fit, "profile_probabilities"))
    shares <- shares$probability[match(proportions$class, shares$profile)]
    fit_rows <- rbind(
      compare_rows(sprintf("%s, log likelihood", label), summary[["log_likelihood"]],
                   criteria$log_likelihood, decimals = 3),
      compare_rows(sprintf("%s, free parameters", label), summary[["parameters"]],
                   criteria$n_parameters, decimals = 0),
      compare_rows(sprintf("%s, %s", label, c("AIC", "BIC", "sample-size adjusted BIC")),
                   c(output$summaries$AIC, output$summaries$BIC, output$summaries$aBIC),
                   c(criteria$aic, criteria$bic_individual, criteria$sabic_individual),
                   decimals = 3),
      compare_rows(sprintf("%s, MLR scaling correction", label), summary[["scaling"]],
                   attr(robust, "scaling_correction"), decimals = 4),
      compare_rows(sprintf("%s, class %d proportion", label, proportions$class),
                   proportions$proportion, shares, decimals = 5))
    rbind(fit_rows, compare_estimates(output, fit, label, n),
          compare_implied(implied, fit, label))
  }

  # Every class-specific parameter Mplus prints, against fmm()'s tables (robust
  # errors). A parameter Mplus fixed (S.E. printed 0) has no latents error.
  compare_estimates <- function(output, fit, label, n) {
    get <- \(table) as.data.frame(latents::get_results(fit, table, vcov_type = "robust"))
    factor_of <- \(x) sub("^factor_", "F", x)
    loadings <- get("loadings")
    intercepts <- get("intercepts")
    uniques <- get("unique_variances")
    means <- get("factor_means")
    covariances <- get("factor_covariances")
    ours <- rbind(
      data.frame(key = sprintf("%d %s BY %s", loadings$profile, factor_of(loadings$factor),
                               loadings$indicator),
                 estimate = loadings$loading, se = loadings$standard_error),
      data.frame(key = sprintf("%d intercept %s", intercepts$profile, intercepts$indicator),
                 estimate = intercepts$intercept, se = intercepts$standard_error),
      data.frame(key = sprintf("%d residual variance %s", uniques$profile, uniques$indicator),
                 estimate = uniques$unique_variance, se = uniques$standard_error),
      data.frame(key = sprintf("%d mean %s", means$profile, factor_of(means$factor)),
                 estimate = means$mean, se = means$standard_error),
      data.frame(key = ifelse(covariances$factor == covariances$with,
                              sprintf("%d variance %s", covariances$profile,
                                      factor_of(covariances$factor)),
                              sprintf("%d %s WITH %s", covariances$profile,
                                      factor_of(covariances$factor),
                                      factor_of(covariances$with))),
                 estimate = covariances$covariance, se = covariances$standard_error))
    p <- output$parameters$unstandardized
    p <- p[p$LatentClass %in% as.character(seq_len(n_classes)), ]
    # Keys as fmm()'s: "1 F1 BY y3", "2 F1 WITH F2", "2 mean F1", "1 intercept y1".
    headers <- c(Intercepts = "intercept", Residual.Variances = "residual variance",
                 Means = "mean", Variances = "variance")
    term <- ifelse(p$param %in% factors, p$param, tolower(p$param))
    theirs <- data.frame(
      key = sprintf("%s %s", p$LatentClass, ifelse(
        grepl("[.]BY$", p$paramHeader),
        sprintf("%s BY %s", sub("[.]BY$", "", p$paramHeader), term),
        ifelse(grepl("[.]WITH$", p$paramHeader),
               sprintf("%s WITH %s", sub("[.]WITH$", "", p$paramHeader), term),
               sprintf("%s %s", headers[p$paramHeader], term)))),
      est = p$est, se = p$se)
    at <- match(theirs$key, ours$key)
    stopifnot("every Mplus parameter is in fmm()'s tables" = !anyNA(at),
              "fmm() has no parameter Mplus lacks" = nrow(ours) == nrow(theirs))
    fixed <- theirs$se == 0
    stopifnot("a parameter Mplus fixed has no latents error" = all(is.na(ours$se[at][fixed])))
    factor <- sqrt((n - 1) / n)
    rbind(compare_rows(sprintf("%s, class %s estimate", label, theirs$key), theirs$est,
                       ours$estimate[at], decimals = 3),
          compare_rows(sprintf("%s, class %s robust SE", label, theirs$key[!fixed]),
                       theirs$se[!fixed], ours$se[at][!fixed] * factor, decimals = 3,
                       basis = "printed, MLR without CR1"))
  }

  # The class means and covariances the model implies, Mplus's RESIDUAL
  # output against fmm()'s "profiles" and "covariances".
  compare_implied <- function(implied, fit, label) {
    profiles <- as.data.frame(latents::get_results(fit, "profiles"))
    covariances <- as.data.frame(latents::get_results(fit, "covariances"))
    means <- merge(implied$means, data.frame(class = as.integer(profiles$profile),
                                             indicator = profiles$indicator,
                                             ours = profiles$mean))
    cells <- merge(implied$covariances,
                   data.frame(class = as.integer(covariances$profile),
                              row = covariances$indicator, column = covariances$indicator_2,
                              ours = covariances$covariance))
    stopifnot("every implied moment is matched" =
                nrow(means) == nrow(implied$means) && nrow(cells) == nrow(implied$covariances))
    rbind(compare_rows(sprintf("%s, class %d implied mean %s", label, means$class,
                               means$indicator), means$mean, means$ours, decimals = 3,
                       basis = "printed, RESIDUAL"),
          compare_rows(sprintf("%s, class %d implied covariance %s %s", label, cells$class,
                               cells$row, cells$column), cells$covariance, cells$ours,
                       decimals = 3, basis = "printed, RESIDUAL"))
  }

  mplus_fixture(
    id = if (full) "fmm-clark" else "fmm-clark-small",
    title = sprintf(paste("Factor mixture models FMM-2, FMM-3, FMM-4 (Clark et al., 2013),",
                          "%d factor(s), %d indicators, %d classes, MLR"),
                    n_factors, n_indicators, n_classes),
    covers = c("fmm(intercepts = \"equal\", factor_variances = \"equal\")",
               "fmm(intercepts = \"equal\", factor_variances = \"varying\")",
               "fmm(factor_variances = \"varying\")",
               paste("get_results(vcov_type = \"robust\"): loadings, intercepts,",
                     "unique_variances, factor_means, factor_covariances"),
               "parameter_inference(vcov_type = \"robust\") scaling correction"),
    demo = !full, data = simulate,
    models = lapply(stats::setNames(names(switches), names(switches)), model),
    fit = fit, compare = compare)
}

# Mplus's RESIDUAL output of a mixture: for each class, the "Model Estimated
# Means" and "Model Estimated Covariances" of the indicators (three decimals),
# which MplusAutomation's readers leave out of read_mplus(). Mplus prints at
# most five columns a block and repeats the heading over each further block;
# a covariance block is a lower triangle, one row per indicator. Returns
# list(means = class, indicator, mean; covariances = class, row, column,
# covariance), indicators in lower case.
mplus_class_implied <- function(lines) {
  starts <- grep("^ +ESTIMATED MODEL AND RESIDUALS \\(OBSERVED - ESTIMATED\\) FOR CLASS [0-9]+$",
                 lines)
  stopifnot("the output has RESIDUAL by class (OUTPUT: RESIDUAL)" = length(starts) > 0L)
  last <- grep("^[A-Z]", lines)
  ends <- c(starts[-1L] - 1L, last[last > starts[length(starts)]][1L] - 1L)
  # The blocks under one heading: a header of names, a rule, then rows up to
  # a blank line; a row is values only (means) or a name and values.
  blocks <- function(section, heading) {
    at <- grep(sprintf("^ +%s", heading), section)
    stopifnot("the RESIDUAL block is printed" = length(at) > 0L)
    do.call(rbind, lapply(at, \(i) {
      columns <- tolower(strsplit(trimws(section[i + 1L]), " +")[[1L]])
      body <- section[(i + 3L):length(section)]
      body <- body[seq_len(match(TRUE, !nzchar(trimws(body))) - 1L)]
      do.call(rbind, lapply(strsplit(trimws(body), " +"), \(cells) {
        named <- !grepl("^-?[0-9.]+$", cells[1L])
        values <- as.numeric(if (named) cells[-1L] else cells)
        data.frame(row = if (named) tolower(cells[1L]) else NA_character_,
                   column = columns[seq_along(values)], value = values)
      }))
    }))
  }
  per_class <- lapply(seq_along(starts), \(i) {
    section <- lines[starts[i]:ends[i]]
    class <- as.integer(sub(".* FOR CLASS ([0-9]+)$", "\\1", lines[starts[i]]))
    means <- blocks(section, "Model Estimated Means")
    covariances <- blocks(section, "Model Estimated Covariances")
    list(means = data.frame(class = class, indicator = means$column, mean = means$value),
         covariances = data.frame(class = class, row = covariances$row,
                                  column = covariances$column, covariance = covariances$value))
  })
  list(means = do.call(rbind, lapply(per_class, `[[`, "means")),
       covariances = do.call(rbind, lapply(per_class, `[[`, "covariances")))
}

cases <- list(fmm_clark_case("full"), fmm_clark_case("demo"))
