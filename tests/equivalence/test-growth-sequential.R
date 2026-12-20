# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two growth processes with a class variable each (GRO-13),
# mixture_regression(n_classes = c(3, 2)), against Mplus User's Guide example
# 8.7. fixtures/growth-sequential-mplus.json holds the full Mplus 9.1.1 runs
# of equivalence/growth-sequential, whose README fixes the tolerances.

mplus <- reference_fixture("fixtures/growth-sequential-mplus.json")
wide <- utils::read.table(reference_data(file.path("data", "growth-sequential", "ex8.7.dat")))
long <- data.frame(id = rep(seq_len(nrow(wide)), 4), time = rep(0:3, each = nrow(wide)),
                   first = unlist(wide[1:4]), second = unlist(wide[5:8]))
fit_with <- function(...) {
  mixture_regression(list(first = first ~ time, second = second ~ time), long,
                     n_classes = c(3, 2), id = "id", class_level = "group", random = ~ time,
                     seed = 1, ...)
}
fits <- list(ug8_7 = fit_with(random_cross_covariance = TRUE, variance = "occasion"),
             nocross = fit_with(variance = "equal"))

test_that("the log likelihood and parameter count of example 8.7 match Mplus", {
  ours <- data.frame(design = names(fits),
                     log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), 1))
  expect_reference(ours, mplus$fit[c("design", "log_likelihood")], reference = mplus,
                   covers = "mixture_regression()", tolerance = 2e-3, key = "design",
                   quantity = "log likelihood, sequential growth mixture")
  expect_equal(unname(vapply(fits, \(fit) attr(logLik(fit), "df"), 1L)), mplus$fit$n_parameters)
})

test_that("the estimates and standard errors of example 8.7 match Mplus", {
  for (design in names(fits)) {
    fit <- fits[[design]]
    theirs <- mplus$parameters[mplus$parameters$design == design, ]
    # Mplus's classes in latents' order, by the mean of the intercept.
    means <- as.data.frame(fit)
    intercepts <- subset(means, term == "(Intercept)")
    own_class <- function(class) {
      process <- as.integer(substr(class, 2L, 2L))
      at <- theirs$estimate[match(paste(class, sprintf("I%d", process)),
                                  paste(theirs$class, theirs$parameter))]
      candidates <- subset(intercepts, outcome == c("first", "second")[process])
      as.integer(candidates$class[which.min(abs(candidates$estimate - at))])
    }
    term <- c(I = "(Intercept)", S = "time")
    factor_of <- function(name) {
      paste(c("first", "second")[as.integer(substr(name, 2L, 2L))], term[substr(name, 1L, 1L)])
    }
    key <- function(rows) vapply(seq_len(nrow(rows)), function(row) {
      at <- rows[row, ]
      if (at$section == "Means") {
        sprintf("mean %s %d", factor_of(at$parameter), own_class(at$class))
      } else if (at$section == "Residual Variances") {
        item <- as.integer(sub("Y", "", at$parameter))
        sprintf("residual %s%s", if (item > 4L) "second" else "first",
                if (design == "ug8_7") sprintf(" time=%d", (item - 1L) %% 4L) else "")
      } else paste("random", paste(sort(factor_of(c(at$parameter, if (at$section == "Variances")
        at$parameter else sub(" WITH", "", at$section)))), collapse = " | "))
    }, character(1))
    continuous <- subset(theirs, !startsWith(parameter, "C"))
    continuous$key <- key(continuous)
    continuous <- continuous[!duplicated(continuous$key), ]
    residual <- get_results(fit, "residual") |> as.data.frame()
    random <- subset(as.data.frame(get_results(fit, "random")),
                     parameter %in% c("variance", "covariance"))
    pairs <- mapply(\(a, b, c, d) paste(sort(c(paste(a, b), paste(c, d))), collapse = " | "),
                    random$outcome, random$term, random$with_outcome, random$with_term)
    ours <- rbind(
      data.frame(key = sprintf("mean %s %s %s", means$outcome, means$term, means$class),
                 estimate = means$estimate, se = means$std_error),
      data.frame(key = paste0("residual ", residual$outcome,
                              if (design == "ug8_7") paste0(" ", residual$occasion)),
                 estimate = residual$estimate^2, se = 2 * residual$estimate * residual$std_error),
      data.frame(key = paste("random", pairs), estimate = random$estimate, se = random$std_error))
    expect_setequal(ours$key, continuous$key)
    continuous <- continuous[match(ours$key, continuous$key), ]
    expect_reference(ours[c("key", "estimate")], continuous[c("key", "estimate")],
                     reference = mplus, covers = "mixture_regression()", tolerance = 2e-3,
                     key = "key", quantity = sprintf("growth factors and residuals, %s", design))
    # 2e-3, or 2% where that is larger.
    expect_true(all(abs(ours$se - continuous$se) <= pmax(2e-3, 0.02 * continuous$se)))

    # The regression of the second class variable on the first, as Mplus has
    # it: intercepts in the last class, slopes against it.
    logits <- subset(theirs, startsWith(parameter, "C"))
    moves <- as.data.frame(get_results(fit, "transitions"))
    second <- vapply(c("C2#1", "C2#2"), own_class, 1L)
    first <- vapply(c("C1#1", "C1#2", "C1#3"), own_class, 1L)
    log_odds <- vapply(first, \(from) {
      p <- moves$probability[moves$from == from]
      log(p[second[[1L]]] / p[second[[2L]]])
    }, 1)
    slopes <- subset(logits, section == "C2#1 ON")
    expect_reference(
      data.frame(key = c("C2#1", slopes$parameter),
                 estimate = unname(c(log_odds[[3L]], log_odds[slopes$parameter] - log_odds[[3L]]))),
      data.frame(key = c("C2#1", slopes$parameter),
                 estimate = c(logits$estimate[logits$section == "Means" & logits$parameter == "C2#1"],
                              slopes$estimate)),
      reference = mplus, covers = "mixture_regression()", tolerance = 2e-3, key = "key",
      quantity = sprintf("logits of the second class variable, %s", design))
    last <- subset(moves, from == first[[3L]] & to == second[[1L]])
    expect_equal(last$std_error / (last$probability * (1 - last$probability)),
                 logits$se[logits$section == "Means" & logits$parameter == "C2#1"],
                 tolerance = 0.02)
  }
})

# ---- the methods of the fit, each against the same Mplus runs -----------------
#
# coef(), vcov(), logLik(), nobs(), get_results() and summary() with its two
# readers. The growth factor means are parameters of both programs on the
# same scale (coef() holds them as `<outcome>.coefficient.class_<k>.<term>`),
# so they are compared as they are returned: 2e-3 for an estimate, a standard
# error and the log likelihood (Mplus prints three decimals; the tolerances of
# equivalence/growth-sequential/README.md). The classes of a process are
# paired with Mplus's by the order of their intercepts. The number of
# observations is the one Mplus prints (fixtures/sample-sizes-mplus.json).

sizes <- reference_fixture("fixtures/sample-sizes-mplus.json")
term_of <- c(I = "(Intercept)", S = "time")
# Mplus's growth factor means of one design, keyed as coef() names them.
mplus_means <- function(design, fit) {
  all_rows <- mplus$parameters
  rows <- all_rows[all_rows$design == design & all_rows$section == "Means" &
                     grepl("^[IS][12]$", all_rows$parameter), ]
  rows$outcome <- c("first", "second")[as.integer(substr(rows$parameter, 2L, 2L))]
  rows$term <- unname(term_of[substr(rows$parameter, 1L, 1L)])
  ours <- coef(fit)
  rows$own <- unsplit(lapply(split(rows, rows$outcome), \(process) {
    intercepts <- process[process$term == "(Intercept)", ]
    found <- ours[sprintf("%s.coefficient.class_%d.(Intercept)", process$outcome[[1L]],
                          seq_len(nrow(intercepts)))]
    # The k-th smallest Mplus intercept is the class with our k-th smallest.
    paired <- order(found)[rank(intercepts$estimate)]
    paired[match(process$class, intercepts$class)]
  }), rows$outcome)
  rows$key <- sprintf("%s.coefficient.class_%d.%s", rows$outcome, rows$own, rows$term)
  rows
}
table_rows <- function(table, theirs) {
  at <- match(paste(theirs$outcome, theirs$own, theirs$term),
              paste(table$outcome, table$class, table$term))
  data.frame(key = theirs$key, estimate = table$estimate[at], se = table$std_error[at])
}

test_that("coef(), vcov(), logLik() and nobs() of the sequential growth mixture match Mplus", {
  invisible(lapply(names(fits), \(design) {
    fit <- fits[[design]]
    theirs <- mplus_means(design, fit)
    expect_identical(anyDuplicated(theirs$key), 0L)
    expect_reference(data.frame(key = theirs$key, estimate = unname(coef(fit)[theirs$key])),
                     theirs[c("key", "estimate")], reference = mplus, key = "key",
                     covers = "coef.latents_sequential_growth()", tolerance = 2e-3,
                     quantity = sprintf("growth factor means read from coef(), %s", design))
    expect_reference(data.frame(key = theirs$key, se = unname(sqrt(diag(vcov(fit)))[theirs$key])),
                     theirs[c("key", "se")], reference = mplus, key = "key",
                     covers = "vcov.latents_sequential_growth()", tolerance = 2e-3,
                     quantity = sprintf("standard errors of the growth factor means from vcov(), %s",
                                        design),
                     note = "Observed information on both sides (Mplus INFORMATION = OBSERVED).")
    statistics <- mplus$fit[mplus$fit$design == design, ]
    expect_reference(as.numeric(logLik(fit)), statistics$log_likelihood, reference = mplus,
                     covers = "logLik.latents_sequential_growth()", tolerance = 2e-3,
                     quantity = sprintf("log likelihood from logLik(), %s", design))
    expect_reference(attr(logLik(fit), "df"), statistics$n_parameters, reference = mplus,
                     covers = "logLik.latents_sequential_growth()", tolerance = 0,
                     quantity = sprintf("number of free parameters, the df of logLik(), %s", design))
    observations <- sizes$sizes$n_observations[sizes$sizes$kit == "growth-sequential" &
                                                 sizes$sizes$design == design]
    expect_reference(nobs(fit), observations, reference = sizes,
                     covers = "nobs.latents_sequential_growth()", tolerance = 0,
                     quantity = sprintf("number of observations (persons), %s", design))
    expect_reference(attr(logLik(fit), "nobs"), observations, reference = sizes,
                     covers = "logLik.latents_sequential_growth()", tolerance = 0,
                     quantity = sprintf("number of observations, the nobs of logLik(), %s", design))
  }))
})

test_that("the tables of get_results() and summary() of the sequential growth mixture match Mplus", {
  invisible(lapply(names(fits), \(design) {
    fit <- fits[[design]]
    theirs <- mplus_means(design, fit)
    statistics <- mplus$fit[mplus$fit$design == design, ]
    summarised <- summary(fit)
    readers <- list(
      "get_results.latents_sequential_growth()" = \(what) as.data.frame(get_results(fit, what = what)),
      "summary.latents_sequential_growth()" = \(what) as.data.frame(summarised$tables[[what]]),
      "get_results.summary_latents_sequential_growth()" =
        \(what) as.data.frame(get_results(summarised, what = what)))
    invisible(lapply(names(readers), \(reader) {
      ours <- table_rows(readers[[reader]]("coefficients"), theirs)
      expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")], reference = mplus,
                       key = "key", covers = reader, tolerance = 2e-3,
                       quantity = sprintf("growth factor means in the coefficients table of %s, %s",
                                          reader, design))
      expect_reference(ours[c("key", "se")], theirs[c("key", "se")], reference = mplus, key = "key",
                       covers = reader, tolerance = 2e-3,
                       quantity = sprintf("their standard errors in the coefficients table of %s, %s",
                                          reader, design))
      statistic <- readers[[reader]]("fit")
      expect_reference(statistic$log_likelihood, statistics$log_likelihood, reference = mplus,
                       covers = reader, tolerance = 2e-3,
                       quantity = sprintf("log likelihood in the fit table of %s, %s", reader, design))
      expect_reference(statistic$n_parameters, statistics$n_parameters, reference = mplus,
                       covers = reader, tolerance = 0,
                       quantity = sprintf("number of parameters in the fit table of %s, %s", reader,
                                          design))
    }))
    # as.data.frame() of the summary is its primary table, the coefficients.
    primary <- table_rows(as.data.frame(summarised), theirs)
    covers <- "as.data.frame.summary_latents_sequential_growth()"
    expect_reference(primary[c("key", "estimate")], theirs[c("key", "estimate")], reference = mplus,
                     key = "key", covers = covers, tolerance = 2e-3,
                     quantity = sprintf("growth factor means in as.data.frame(summary()), %s", design))
    expect_reference(primary[c("key", "se")], theirs[c("key", "se")], reference = mplus, key = "key",
                     covers = covers, tolerance = 2e-3,
                     quantity = sprintf("their standard errors in as.data.frame(summary()), %s", design))
  }))
})
