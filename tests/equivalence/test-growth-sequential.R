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

# as.data.frame(fit, what = ): each table of the fit as a plain data frame,
# against the same Mplus 9.1.1 runs of example 8.7. Mplus's printed estimates
# are mapped onto each table's own scale:
#   coefficients   the growth factor means of each class, their standard
#                  errors, 95% limits (estimate -+ 1.96 S.E.) and z (Est./S.E.)
#   residual       sqrt of the residual variance, its error by the delta method
#   random         the growth factors' variances and covariances
#   transitions    P(C2 | C1) = plogis(mean of C2#1 + C2#1 ON C1#k), and the
#                  joint probability with the C1 shares, softmax of the C1 means
#   classes        the shares of the classes of each process
#   trajectories   intercept mean + time x slope mean
#   fit            log likelihood, parameter count, AIC and BIC from them
# "assignments" (each unit's posteriors) and "starts" (the optimiser's record)
# have no counterpart in the stored Mplus output and are not compared here.
sequential_reference <- function(design) {
  fit <- fits[[design]]
  theirs <- mplus$parameters[mplus$parameters$design == design, ]
  value <- function(section, parameter, class = NA, column = "estimate") {
    at <- theirs$section == section & theirs$parameter == parameter &
      (if (is.na(class)) is.na(theirs$class) else !is.na(theirs$class) & theirs$class == class)
    stopifnot("one Mplus row" = sum(at) == 1L)
    theirs[[column]][at]
  }
  processes <- c("first", "second")
  sizes <- c(3L, 2L)
  coefficients <- as.data.frame(fit, what = "coefficients")
  intercepts <- subset(coefficients, term == "(Intercept)")
  # Mplus's class of each of latents' classes, by the nearest intercept mean.
  mplus_class <- lapply(seq_along(processes), function(process) {
    own <- subset(intercepts, outcome == processes[[process]])
    theirs_means <- vapply(seq_len(sizes[[process]]), function(class) {
      value("Means", sprintf("I%d", process), sprintf("C%d#%d", process, class))
    }, numeric(1))
    found <- vapply(own$estimate, \(estimate) which.min(abs(theirs_means - estimate)), integer(1))
    stopifnot("a one-to-one match of the classes" = !anyDuplicated(found))
    stats::setNames(found, own$class)
  })
  factor_mean <- function(outcome, class, letter, column = "estimate") {
    process <- match(outcome, processes)
    value("Means", sprintf("%s%d", letter, process),
          sprintf("C%d#%d", process, mplus_class[[process]][[as.character(class)]]), column)
  }
  letters_of <- c("(Intercept)" = "I", time = "S")
  mean_column <- function(table, column) {
    vapply(seq_len(nrow(table)), function(row) {
      factor_mean(table$outcome[[row]], table$class[[row]], letters_of[[table$term[[row]]]], column)
    }, numeric(1))
  }
  # The C1 shares and P(C2 = Mplus's class 1 | C1), in Mplus's class order.
  first_logits <- c(value("Means", "C1#1"), value("Means", "C1#2"), 0)
  first_share <- exp(first_logits) / sum(exp(first_logits))
  to_one <- stats::plogis(value("Means", "C2#1") +
                            c(value("C2#1 ON", "C1#1"), value("C2#1 ON", "C1#2"), 0))
  conditional <- cbind(to_one, 1 - to_one)
  list(fit = fit, theirs = theirs, value = value, coefficients = coefficients,
       mean_column = mean_column, factor_mean = factor_mean, mplus_class = mplus_class,
       first_share = first_share, conditional = conditional)
}

test_that("as.data.frame() of example 8.7: coefficients, trajectories and fit are Mplus's", {
  covers <- c("mixture_regression()", "as.data.frame.latents_sequential_growth()")
  z <- stats::qnorm(0.975)
  invisible(lapply(names(fits), function(design) {
    at <- sequential_reference(design)
    table <- at$coefficients
    key <- paste(table$outcome, table$term, table$class)
    estimate <- at$mean_column(table, "estimate")
    error <- at$mean_column(table, "se")
    # 2e-3 as the file's other estimates (equivalence/growth-sequential/README.md).
    expect_reference(table$estimate, estimate, reference = mplus, covers = covers,
                     tolerance = 2e-3, key = key,
                     quantity = sprintf("`estimate` of as.data.frame(what = \"coefficients\"), %s", design))
    expect_reference(table$std_error, error, reference = mplus, covers = covers,
                     tolerance = 2e-3, key = key,
                     quantity = sprintf("`std_error` of as.data.frame(what = \"coefficients\"), %s", design))
    # Estimate -+ 1.96 S.E. of Mplus's printed values: both tolerances.
    expect_reference(c(table$conf_low, table$conf_high), c(estimate - z * error, estimate + z * error),
                     reference = mplus, covers = covers, tolerance = 2e-3 * (1 + z),
                     key = c(paste(key, "low"), paste(key, "high")),
                     quantity = sprintf("95%% limits of as.data.frame(what = \"coefficients\"), %s", design))
    # z of the means away from zero (|z| > 5), where the ratio of two numbers
    # printed to three decimals is known to 2%.
    clear <- abs(estimate / error) > 5
    expect_reference(table$statistic[clear], (estimate / error)[clear], reference = mplus,
                     covers = covers, tolerance = 0.02, measure = "relative", key = key[clear],
                     quantity = sprintf("`statistic` of as.data.frame(what = \"coefficients\"), %s", design))

    curves <- as.data.frame(at$fit, what = "trajectories")
    expected <- vapply(seq_len(nrow(curves)), function(row) {
      at$factor_mean(curves$outcome[[row]], curves$class[[row]], "I") +
        curves$time[[row]] * at$factor_mean(curves$outcome[[row]], curves$class[[row]], "S")
    }, numeric(1))
    # Intercept + time x slope, time up to 3: four times the tolerance of one mean.
    expect_reference(curves$linear_predictor, expected, reference = mplus, covers = covers,
                     tolerance = 8e-3, key = paste(curves$outcome, curves$class, curves$time),
                     quantity = sprintf("class trajectories of as.data.frame(what = \"trajectories\"), %s",
                                        design))

    criteria <- as.data.frame(at$fit, what = "fit")
    theirs <- mplus$fit[mplus$fit$design == design, ]
    n <- length(unique(long$id))
    expect_reference(
      c(criteria$log_likelihood, criteria$n_parameters, criteria$aic, criteria$bic),
      c(theirs$log_likelihood, theirs$n_parameters,
        -2 * theirs$log_likelihood + 2 * theirs$n_parameters,
        -2 * theirs$log_likelihood + log(n) * theirs$n_parameters),
      reference = mplus, covers = covers, tolerance = 4e-3,
      key = c("log_likelihood", "n_parameters", "aic", "bic"),
      quantity = sprintf("as.data.frame(what = \"fit\"), %s", design),
      note = "AIC and BIC from Mplus's log likelihood and parameter count: twice the 2e-3 of the log likelihood.")
  }))
})

test_that("as.data.frame() of example 8.7: residual and random-effect tables are Mplus's", {
  covers <- c("mixture_regression()", "as.data.frame.latents_sequential_growth()")
  invisible(lapply(names(fits), function(design) {
    at <- sequential_reference(design)
    residual <- as.data.frame(at$fit, what = "residual")
    # Y1..Y4 are the first process at times 0..3, Y5..Y8 the second.
    item <- 4L * (match(residual$outcome, c("first", "second")) - 1L) +
      if (identical(design, "ug8_7")) as.integer(sub("time=", "", residual$occasion)) + 1L else 1L
    variance <- vapply(item, \(i) at$value("Residual Variances", sprintf("Y%d", i)), numeric(1))
    variance_error <- vapply(item, \(i) at$value("Residual Variances", sprintf("Y%d", i), NA, "se"),
                             numeric(1))
    key <- paste(residual$outcome, if (identical(design, "ug8_7")) residual$occasion)
    expect_reference(residual$estimate, sqrt(variance), reference = mplus, covers = covers,
                     tolerance = 2e-3, key = key,
                     quantity = sprintf("residual standard deviations, as.data.frame(what = \"residual\"), %s",
                                        design),
                     note = "The square root of Mplus's residual variance.")
    expect_reference(residual$std_error, variance_error / (2 * sqrt(variance)), reference = mplus,
                     covers = covers, tolerance = 2e-3, key = key,
                     quantity = sprintf("errors of the residual standard deviations (delta method), %s",
                                        design))

    random <- subset(as.data.frame(at$fit, what = "random"),
                     parameter %in% c("variance", "covariance"))
    label <- function(outcome, term) {
      paste0(c("(Intercept)" = "I", time = "S")[term], match(outcome, c("first", "second")))
    }
    a <- label(random$outcome, random$term)
    b <- label(random$with_outcome, random$with_term)
    rows <- at$theirs
    pick <- function(column) {
      vapply(seq_along(a), function(i) {
        hit <- if (identical(a[[i]], b[[i]])) {
          rows$section == "Variances" & rows$parameter == a[[i]]
        } else {
          (rows$section == paste(a[[i]], "WITH") & rows$parameter == b[[i]]) |
            (rows$section == paste(b[[i]], "WITH") & rows$parameter == a[[i]])
        }
        stopifnot("one Mplus row" = sum(hit) == 1L)
        rows[[column]][hit]
      }, numeric(1))
    }
    expect_reference(random$estimate, pick("estimate"), reference = mplus, covers = covers,
                     tolerance = 2e-3, key = paste(a, b),
                     quantity = sprintf("variances and covariances of the growth factors, as.data.frame(what = \"random\"), %s",
                                        design))
    # 2e-3, or 2% of Mplus's error where that is larger (the file's rule): the
    # largest printed error of these rows is 0.155.
    expect_reference(random$std_error, pick("se"), reference = mplus, covers = covers,
                     tolerance = 0.02 * 0.155, key = paste(a, b),
                     quantity = sprintf("errors of the growth factors' variances and covariances, %s",
                                        design))
  }))
})

test_that("as.data.frame() of example 8.7: transitions and class shares are Mplus's logits on the probability scale", {
  covers <- c("mixture_regression()", "as.data.frame.latents_sequential_growth()")
  invisible(lapply(names(fits), function(design) {
    at <- sequential_reference(design)
    moves <- as.data.frame(at$fit, what = "transitions")
    from <- unname(at$mplus_class[[1L]][as.character(moves$from)])
    to <- unname(at$mplus_class[[2L]][as.character(moves$to)])
    probability <- at$conditional[cbind(from, to)]
    key <- paste(moves$from, "to", moves$to)
    # A probability moves by at most a quarter of the change in its logit,
    # the sum of two logits printed to three decimals: 2e-3 covers both.
    expect_reference(moves$probability, probability, reference = mplus, covers = covers,
                     tolerance = 2e-3, key = key,
                     quantity = sprintf("P(second class | first class), as.data.frame(what = \"transitions\"), %s",
                                        design))
    expect_reference(moves$joint_probability, at$first_share[from] * probability,
                     reference = mplus, covers = covers, tolerance = 2e-3, key = key,
                     quantity = sprintf("joint class probabilities, as.data.frame(what = \"transitions\"), %s",
                                        design))
    # From Mplus's last first-process class the logit is the C2#1 mean alone:
    # the probability's error is p (1 - p) times that mean's error.
    last <- from == 3L
    expect_reference(moves$std_error[last],
                     probability[last] * (1 - probability[last]) * at$value("Means", "C2#1", NA, "se"),
                     reference = mplus, covers = covers, tolerance = 2e-3, key = key[last],
                     quantity = sprintf("errors of the transition probabilities from Mplus's reference class, %s",
                                        design))

    shares <- as.data.frame(at$fit, what = "classes")
    is_first <- shares$outcome == "first"
    second_share <- colSums(at$first_share * at$conditional)
    expected <- ifelse(is_first, NA_real_, NA_real_)
    expected[is_first] <- at$first_share[at$mplus_class[[1L]][as.character(shares$class[is_first])]]
    expected[!is_first] <- second_share[at$mplus_class[[2L]][as.character(shares$class[!is_first])]]
    expect_reference(shares$share, expected, reference = mplus, covers = covers, tolerance = 2e-3,
                     key = paste(shares$outcome, shares$class),
                     quantity = sprintf("class shares, as.data.frame(what = \"classes\"), %s", design),
                     note = "The softmax of Mplus's C1 means; for C2, summed over the C1 classes.")
  }))
})
