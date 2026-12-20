# Mixtures of factor analysers (McNicholas & Murphy, 2008), Mplus TYPE =
# MIXTURE with ESTIMATOR = ML and the observed information, against
# fmm(loadings =, variance_model =) (intercepts by class, factors of mean zero
# and variance one in every class):
#   ccu: loadings and unique variances equal across classes;
#   ucu: loadings by class, unique variances equal;
#   uuu: loadings and unique variances by class.
# Compared: the log likelihood, parameter count and criteria; the class
# proportions; the class means (Mplus's intercepts), loadings and unique
# variances with their observed-information errors; and the class means and
# covariances the model implies (OUTPUT: RESIDUAL), which do not depend on
# the rotation of the factors.
#
# Parameterisation. The loadings of q factors are identified only up to a
# rotation. fmm() reports them in a canonical form: the first indicator loads
# on the first factor only, the second on the first two, and so on (zeros above
# the diagonal), with each factor's sign making its loadings sum to a positive
# number. The Mplus inputs fit the same form: factors of variance one, mean
# zero and uncorrelated (F@1; [F@0]; F1 WITH F2@0, stated in every class), and
# F2 BY y1@0, the one restriction that pins the rotation of two factors. That
# leaves the sign of each factor (of each class, when the loadings vary), so
# Mplus's loadings are compared after each column of each class is turned to a
# positive sum; the unique variances, means, criteria and implied moments do
# not depend on the signs. As in case 13, y1 and y2 measure different
# simulated factors.
#
# The full case (two factors, ten indicators, three classes) needs full Mplus;
# its twin (one factor, six indicators, two classes) runs on the Mplus Demo and
# checks the inputs and the comparison on real Mplus output. One constructor
# builds both.

fmm_mfa_case <- function(size = c("full", "demo")) {
  size <- match.arg(size)
  full <- identical(size, "full")
  n_factors <- if (full) 2L else 1L
  n_classes <- if (full) 3L else 2L
  n_indicators <- if (full) 10L else 6L
  indicators <- paste0("y", seq_len(n_indicators))
  factors <- paste0("F", seq_len(n_factors))
  span <- sprintf("%s-%s", indicators[1L], indicators[n_indicators])

  # UUU is the truth: each class its own means, loadings (scaled by class, and
  # with two factors a class-specific cross loading of the first factor's
  # indicators on the second) and unique variances. The class means are far
  # apart, so the classes are well separated, every class holds at least a
  # quarter of the rows, and the mean of y1 orders them.
  simulate <- function() {
    with_seed(114L, {
      if (full) {
        n <- 1500L
        factor_of <- c(1L, 2L, 1L, 1L, 1L, 2L, 2L, 2L, 1L, 2L)
        base <- c(0.9, 0.8, 0.7, 1, 0.8, 0.9, 0.7, 1, 0.6, 0.8)
        means <- rbind(rep(0, n_indicators), rep_len(c(2.5, 0, 2.5, 1), n_indicators),
                       rep_len(c(1.2, 2.5, 1, 2.5), n_indicators))
        scale <- rbind(rep(1, n_indicators), rep_len(c(1.2, 0.8, 1, 0.7), n_indicators),
                       rep_len(c(0.7, 1.1, 1.3, 0.9), n_indicators))
        cross <- c(0, 0.3, -0.3)
        uniques <- rbind(rep_len(c(0.4, 0.5), n_indicators),
                         rep_len(c(0.3, 0.6, 0.45), n_indicators),
                         rep_len(c(0.5, 0.35), n_indicators))
        shares <- c(0.4, 0.35, 0.25)
      } else {
        n <- 800L
        factor_of <- rep(1L, n_indicators)
        base <- c(0.9, 0.8, 0.7, 1, 0.8, 0.9)
        means <- rbind(rep(0, n_indicators), c(2.5, 2, 0, 1.5, 2.5, 1))
        scale <- rbind(rep(1, n_indicators), c(1.2, 0.7, 1, 0.8, 1.3, 0.9))
        cross <- c(0, 0)
        uniques <- rbind(rep_len(c(0.4, 0.5), n_indicators),
                         rep_len(c(0.3, 0.6, 0.45), n_indicators))
        shares <- c(0.6, 0.4)
      }
      loadings <- lapply(seq_len(n_classes), \(k) {
        block <- matrix(0, n_indicators, n_factors)
        block[cbind(seq_len(n_indicators), factor_of)] <- base * scale[k, ]
        if (n_factors > 1L) block[factor_of == 1L, 2L] <- cross[k]
        block
      })
      class <- sample(seq_len(n_classes), n, replace = TRUE, prob = shares)
      values <- t(vapply(class, \(k) means[k, ] + drop(loadings[[k]] %*% stats::rnorm(n_factors)) +
                           sqrt(uniques[k, ]) * stats::rnorm(n_indicators), numeric(n_indicators)))
      colnames(values) <- indicators
      as.data.frame(values)
    })
  }

  switches <- list(ccu = c(loadings = "equal", variance_model = "equal"),
                   ucu = c(loadings = "varying", variance_model = "equal"),
                   uuu = c(loadings = "varying", variance_model = "varying"))

  model <- function(which) {
    varying_loadings <- identical(switches[[which]][["loadings"]], "varying")
    varying_uniques <- identical(switches[[which]][["variance_model"]], "varying")
    # Factor f: the first f - 1 indicators fixed at zero, the f-th freed (Mplus
    # would fix it at one), the rest free.
    by_lines <- vapply(seq_len(n_factors), \(f) sprintf(
      "%s BY %s;", factors[f], paste(c(sprintf("%s@0", indicators[seq_len(f - 1L)]),
                                       paste0(indicators[f], "*"),
                                       indicators[-seq_len(f)]), collapse = " ")),
      character(1))
    factor_lines <- c(sprintf("%s;", paste0(factors, "@1", collapse = " ")),
                      sprintf("[%s];", paste0(factors, "@0", collapse = " ")),
                      if (n_factors > 1L) sprintf("%s WITH %s@0;", factors[1L], factors[2L]))
    class_lines <- \(k) c(sprintf("%%c#%d%%", k), if (varying_loadings) by_lines, factor_lines,
                          sprintf("[%s];", span), if (varying_uniques) sprintf("%s;", span))
    lines <- c("%OVERALL%", by_lines, factor_lines, sprintf("[%s];", span),
               sprintf("%s;", span), unlist(lapply(seq_len(n_classes), class_lines)))
    \(names) mplus_input(
      title = sprintf("%s: MFA %s, %d factor(s), %d classes, ML",
                      if (full) "fmm-mfa" else "fmm-mfa-small", toupper(which), n_factors,
                      n_classes),
      names = names, use = indicators,
      variable = sprintf("CLASSES = c(%d);", n_classes),
      analysis = c("TYPE = MIXTURE;", "ESTIMATOR = ML;", "INFORMATION = OBSERVED;",
                   "STARTS = 400 80;", "STITERATIONS = 20;", "PROCESSORS = 1;",
                   # Converge past Mplus's defaults, as ../fmm-oracles/mplus: fmm()
                   # fits at tol = 1e-14.
                   "LOGCRITERION = 0.0000000001;", "RLOGCRITERION = 0.000000000001;",
                   "MCONVERGENCE = 0.000000001;", "MITERATIONS = 5000;"),
      model = lines, output = "TECH1 RESIDUAL")
  }

  # tol = 1e-14, as case 13 (where fmm()'s EM at tol = 1e-12 stopped up to
  # 1.2e-5 short of the maximum in a factor covariance, enough to flip printed
  # digits): the estimates are compared at Mplus's three printed decimals and
  # the class proportions at five.
  fit <- function(data) {
    one <- \(which) latents::fmm(data, indicators, n_profiles = n_classes, n_factors = n_factors,
                                 loadings = switches[[which]][["loadings"]],
                                 variance_model = switches[[which]][["variance_model"]],
                                 n_starts = 20, seed = 1, tol = 1e-14, max_iter = 20000)
    stats::setNames(lapply(names(switches), one), names(switches))
  }

  compare <- function(outputs, fits, data) {
    rows <- lapply(names(fits), \(name) compare_mfa(outputs[[name]], fits[[name]], name))
    do.call(rbind, rows)
  }

  compare_mfa <- function(output, fit, name) {
    label <- toupper(name)
    implied <- mplus_class_implied(output$output)
    # Pair by the implied mean of y1 and renumber fmm()'s profiles so that
    # profile k is Mplus's class k.
    key <- implied$means[implied$means$indicator == "y1", ]
    ours <- as.data.frame(latents::get_results(fit, "profiles"))
    ours <- ours[ours$indicator == "y1", ]
    pairs <- pair_classes(stats::setNames(key$mean, key$class),
                          stats::setNames(ours$mean, ours$profile))
    order <- unname(pairs[as.character(seq_len(n_classes))])
    fit <- latents:::.multilpa_permute_profiles(fit, order)
    summary <- mplus_summary(output)
    criteria <- latents::get_results(fit, "information_criteria")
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
      compare_rows(sprintf("%s, class %d proportion", label, proportions$class),
                   proportions$proportion, shares, decimals = 5))
    rbind(fit_rows, compare_estimates(output, fit, label), compare_implied(implied, fit, label))
  }

  # Mplus's class-specific loadings, intercepts and residual variances against
  # fmm()'s loadings, means and unique variances (observed-information errors).
  # The factors' own means, variances and covariance are fixed in both.
  compare_estimates <- function(output, fit, label) {
    loadings <- as.data.frame(latents::get_results(fit, "loadings"))
    uniques <- as.data.frame(latents::get_results(fit, "unique_variances"))
    inference <- as.data.frame(latents::parameter_inference(fit))
    means <- inference[inference$parameter == "mean", ]
    ours <- rbind(
      data.frame(key = sprintf("%d %s BY %s", loadings$profile,
                               sub("^factor_", "F", loadings$factor), loadings$indicator),
                 estimate = loadings$loading, se = loadings$standard_error),
      data.frame(key = sprintf("%s intercept %s", sub("^profile_", "", means$outcome), means$term),
                 estimate = means$estimate, se = means$standard_error),
      data.frame(key = sprintf("%d residual variance %s", uniques$profile, uniques$indicator),
                 estimate = uniques$unique_variance, se = uniques$standard_error))
    p <- output$parameters$unstandardized
    p <- p[p$LatentClass %in% as.character(seq_len(n_classes)), ]
    factor_rows <- p$param %in% factors | grepl("[.]WITH$", p$paramHeader)
    stopifnot("Mplus fixed the factors' means, variances and covariance" =
                all(p$se[factor_rows] == 0) &&
                isTRUE(all.equal(p$est[factor_rows],
                                 as.numeric(p$paramHeader[factor_rows] == "Variances"))))
    p <- p[!factor_rows, ]
    loading <- grepl("[.]BY$", p$paramHeader)
    # Each factor of each class turned to a positive sum of its loadings, as
    # fmm()'s canonical form.
    sign <- stats::ave(ifelse(loading, p$est, 0), p$LatentClass, p$paramHeader,
                       FUN = \(values) if (sum(values) < 0) -1 else 1)
    theirs <- data.frame(
      key = sprintf("%s %s", p$LatentClass, ifelse(
        loading, sprintf("%s BY %s", sub("[.]BY$", "", p$paramHeader), tolower(p$param)),
        sprintf("%s %s", c(Intercepts = "intercept",
                           Residual.Variances = "residual variance")[p$paramHeader],
                tolower(p$param)))),
      est = ifelse(loading, sign * p$est, p$est), se = p$se)
    at <- match(theirs$key, ours$key)
    stopifnot("every Mplus parameter is in fmm()'s tables" = !anyNA(at),
              "fmm() has no parameter Mplus lacks" = nrow(ours) == nrow(theirs))
    fixed <- theirs$se == 0
    stopifnot("a loading Mplus fixed has no latents error" = all(is.na(ours$se[at][fixed])))
    rbind(compare_rows(sprintf("%s, class %s estimate", label, theirs$key), theirs$est,
                       ours$estimate[at], decimals = 3,
                       basis = ifelse(grepl(" BY ", theirs$key), "printed, sign aligned",
                                      "printed")),
          compare_rows(sprintf("%s, class %s SE", label, theirs$key[!fixed]),
                       theirs$se[!fixed], ours$se[at][!fixed], decimals = 3))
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
    id = if (full) "fmm-mfa" else "fmm-mfa-small",
    title = sprintf(paste("Mixtures of factor analysers CCU, UCU, UUU,",
                          "%d factor(s), %d indicators, %d classes, ML"),
                    n_factors, n_indicators, n_classes),
    covers = c("fmm(loadings = \"equal\", variance_model = \"equal\")",
               "fmm(loadings = \"varying\", variance_model = \"equal\")",
               "fmm(loadings = \"varying\", variance_model = \"varying\")",
               "get_results(): loadings (canonical form), unique_variances, profiles, covariances",
               "parameter_inference() means"),
    demo = !full, data = simulate,
    models = lapply(stats::setNames(names(switches), names(switches)), model),
    fit = fit, compare = compare)
}

# Mplus's RESIDUAL output of a mixture, by class: the "Model Estimated Means"
# and "Model Estimated Covariances" of the indicators (three decimals), which
# read_mplus() does not give. The same reader as case 13's (a case file
# cannot see another's functions). Mplus prints at most five columns a block
# and repeats the heading over each further block; a covariance block is a
# lower triangle, one row per indicator. Returns list(means = class,
# indicator, mean; covariances = class, row, column, covariance), indicators
# in lower case.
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

cases <- list(fmm_mfa_case("full"), fmm_mfa_case("demo"))
