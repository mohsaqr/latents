# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Zero-truncated normal indicators, lpa(positive = , positive_model =
# "truncated_normal"). References:
#
#   one class      VGAM::vglm(family = posnormal()), the positive (zero-
#                  truncated) normal regression of Yee's VGAM
#   2, 3 classes   the mixture likelihood written here with stats::dnorm()
#                  and pnorm() and maximized by stats::optim() from a start of
#                  its own; Latent GOLD 6.1 (`continuous truncated`, Syntax
#                  Guide p. 38-40), stored in
#                  fixtures/positive-truncated-normal-latentgold.json
#
# Data, Latent GOLD inputs and listings: the kit equivalence/truncated-normal.

truncated_data <- function(classes) {
  utils::read.csv(reference_data(sprintf("data/truncated-normal-k%d.csv", classes)))
}
truncated_fit <- function(data, indicators, classes) {
  lpa(data, indicators, classes, positive = indicators,
      positive_model = "truncated_normal", n_starts = 10, tol = 1e-12, seed = 1)
}
truncated_table <- function(fit) as.data.frame(get_results(fit, "positive"))
table_covers <- c("lpa()", "multilpa()", "get_results.multilpa()", "as.data.frame.multilpa()")
fit_covers <- c("lpa()", "multilpa()")

test_that("one zero-truncated normal class is VGAM's positive normal", {
  skip_without_reference("VGAM")
  data <- truncated_data(1L)
  indicators <- c("a", "b", "c")
  fit <- truncated_fit(data, indicators, 1L)
  table <- truncated_table(fit)
  references <- lapply(indicators, function(name) {
    VGAM::vglm(stats::as.formula(paste(name, "~ 1")), VGAM::posnormal(), data = data,
               maxit = 200L)
  })
  # VGAM: the mean on the identity scale, the standard deviation on the log
  # scale; its iterations stop at its default tolerance (a tighter one ends in
  # half-steps), so the estimates are compared to four decimals.
  location <- vapply(references, function(reference) VGAM::coef(reference)[[1L]], numeric(1))
  log_scale <- vapply(references, function(reference) VGAM::coef(reference)[[2L]], numeric(1))
  expect_reference(as.numeric(logLik(fit)),
                   sum(vapply(references, function(reference) VGAM::logLik(reference),
                              numeric(1))),
                   reference = "VGAM", covers = fit_covers, tolerance = 1e-8,
                   measure = "relative", quantity = "log likelihood, one class, three indicators")
  expect_reference(table$location, location, reference = "VGAM", covers = table_covers,
                   tolerance = 1e-4, key = indicators,
                   quantity = "location of the normal before truncation, one class")
  expect_reference(table$scale, exp(log_scale), reference = "VGAM", covers = table_covers,
                   tolerance = 1e-4, key = indicators,
                   quantity = "scale of the normal before truncation, one class")
  location_error <- vapply(references, function(reference) {
    sqrt(diag(VGAM::vcov(reference)))[[1L]]
  }, numeric(1))
  log_scale_error <- vapply(references, function(reference) {
    sqrt(diag(VGAM::vcov(reference)))[[2L]]
  }, numeric(1))
  # Both invert an information matrix at the same estimates; VGAM's working
  # weights and latents' observed information agree to five digits here.
  expect_reference(table$location_standard_error, location_error, reference = "VGAM",
                   covers = table_covers, tolerance = 1e-3, measure = "relative",
                   key = indicators,
                   quantity = "standard error of the location, one class")
  expect_reference(table$scale_standard_error, exp(log_scale) * log_scale_error,
                   reference = "VGAM", covers = table_covers, tolerance = 1e-3,
                   measure = "relative", key = indicators,
                   quantity = "standard error of the scale, one class")
})

# The mixture likelihood written without the package. `theta`: class logits
# against class 1, then per indicator and class the location and log scale.
independent_truncated <- function(data, indicators, classes) {
  values <- as.matrix(data[indicators])
  function(theta) {
    logits <- c(0, theta[seq_len(classes - 1L)])
    rest <- array(theta[-seq_len(classes - 1L)], c(2L, classes, length(indicators)))
    by_class <- vapply(seq_len(classes), function(class) {
      rowSums(vapply(seq_along(indicators), function(j) {
        location <- rest[1L, class, j]
        scale <- exp(rest[2L, class, j])
        stats::dnorm(values[, j], location, scale, log = TRUE) -
          stats::pnorm(0, location, scale, lower.tail = FALSE, log.p = TRUE)
      }, numeric(nrow(values))))
    }, numeric(nrow(values)))
    joint <- sweep(by_class, 2L, logits - log(sum(exp(logits))), `+`)
    top <- apply(joint, 1L, max)
    sum(top + log(rowSums(exp(joint - top))))
  }
}
packed_truncated <- function(fit, indicators, classes) {
  table <- truncated_table(fit)
  shares <- as.numeric(fit$profile_probabilities)
  pairs <- unlist(lapply(indicators, function(name) {
    rows <- table[table$indicator == name, ]
    rows <- rows[order(rows$profile), ]
    as.vector(rbind(rows$location, log(rows$scale)))
  }))
  c(log(shares[-1L] / shares[[1L]]), pairs)
}

test_that("two and three zero-truncated normal classes maximize the likelihood written in base R", {
  cases <- list(list(classes = 2L, indicators = c("a", "b", "c")),
                list(classes = 3L, indicators = c("a", "b")))
  invisible(lapply(cases, function(case) {
    data <- truncated_data(case$classes)
    fit <- truncated_fit(data, case$indicators, case$classes)
    ours <- packed_truncated(fit, case$indicators, case$classes)
    log_likelihood <- independent_truncated(data, case$indicators, case$classes)
    label <- sprintf("%d classes", case$classes)
    expect_reference(as.numeric(logLik(fit)), log_likelihood(ours),
                     reference = "independent: the mixture likelihood from dnorm() and pnorm()",
                     covers = fit_covers, tolerance = 1e-10, measure = "relative",
                     quantity = sprintf("log likelihood at the estimates, %s", label))
    # A start of its own: the estimates rounded to one decimal.
    objective <- function(theta) -log_likelihood(theta)
    searched <- stats::optim(round(ours, 1), objective, method = "BFGS",
                             control = list(reltol = 1e-14, maxit = 5000L))
    searched <- stats::optim(searched$par, objective, method = "BFGS",
                             control = list(reltol = 1e-14, maxit = 5000L))
    expect_reference(as.numeric(logLik(fit)), -searched$value, reference = "stats",
                     covers = fit_covers, tolerance = 1e-6,
                     quantity = sprintf("maximized log likelihood, %s", label))
    expect_reference(ours, searched$par, reference = "stats", covers = table_covers,
                     tolerance = 2e-3,
                     quantity = sprintf("class logits, locations and log scales, %s", label))
    table <- truncated_table(fit)
    hessian <- stats::optimHess(ours, objective)
    errors <- sqrt(diag(solve(hessian)))[-seq_len(case$classes - 1L)]
    # In the order of `packed_truncated()`: location, log scale, class by class.
    ordered <- do.call(rbind, lapply(case$indicators, function(name) {
      rows <- table[table$indicator == name, ]
      rows[order(rows$profile), ]
    }))
    expect_reference(as.vector(rbind(ordered$location_standard_error,
                                     ordered$scale_standard_error / ordered$scale)),
                     errors, reference = "stats", covers = table_covers, tolerance = 2e-3,
                     measure = "relative",
                     quantity = sprintf("standard errors from the Hessian of the base R likelihood, %s", label))
  }))
})

latentgold <- reference_fixture("fixtures/positive-truncated-normal-latentgold.json")

test_that("zero-truncated normal classes are Latent GOLD's `continuous truncated`", {
  invisible(lapply(seq_len(nrow(latentgold$fit)), function(index) {
    run <- latentgold$fit$run[[index]]
    classes <- latentgold$fit$classes[[index]]
    theirs <- latentgold$parameters[latentgold$parameters$run == run, , drop = FALSE]
    indicators <- unique(theirs$indicator)
    fit <- truncated_fit(truncated_data(classes), indicators, classes)
    table <- truncated_table(fit)
    label <- sprintf("%d class%s", classes, if (classes == 1L) "" else "es")
    expect_reference(as.numeric(logLik(fit)), latentgold$fit$log_likelihood[[index]],
                     reference = latentgold, covers = fit_covers, tolerance = 1e-6,
                     quantity = sprintf("log likelihood, %s", label))
    expect_reference(as.numeric(attr(logLik(fit), "df")),
                     as.numeric(latentgold$fit$n_parameters[[index]]),
                     reference = latentgold, covers = fit_covers, tolerance = 0,
                     quantity = sprintf("number of parameters, %s", label))
    # Classes are matched by the location of the first indicator.
    first <- table[table$indicator == indicators[[1L]], ]
    our_order <- first$profile[order(first$location)]
    first_theirs <- theirs[theirs$indicator == indicators[[1L]], ]
    their_order <- first_theirs$class[order(first_theirs$location)]
    column <- function(name) {
      unlist(lapply(indicators, function(indicator) {
        rows <- table[table$indicator == indicator, ]
        rows[[name]][match(our_order, rows$profile)]
      }))
    }
    reference <- function(field) {
      unlist(lapply(indicators, function(indicator) {
        rows <- theirs[theirs$indicator == indicator, ]
        rows[[field]][match(their_order, rows$class)]
      }))
    }
    key <- paste(rep(indicators, each = classes), "class",
                 rep(seq_len(classes), length(indicators)))
    shares <- latentgold$shares[latentgold$shares$run == run, , drop = FALSE]
    expect_reference(as.numeric(fit$profile_probabilities)[our_order],
                     shares$share[match(their_order, shares$class)],
                     reference = latentgold, covers = c("lpa()", "multilpa()"),
                     tolerance = 1e-5, quantity = sprintf("class shares, %s", label))
    expect_reference(column("location"), reference("location"), reference = latentgold,
                     covers = table_covers, tolerance = 1e-4, key = key,
                     quantity = sprintf("locations of the normals before truncation, %s", label))
    expect_reference(column("scale")^2, reference("variance"), reference = latentgold,
                     covers = table_covers, tolerance = 1e-4, key = key,
                     quantity = sprintf("variances of the normals before truncation, %s", label))
    expect_reference(column("mean"), reference("mean"), reference = latentgold,
                     covers = table_covers, tolerance = 1e-4, key = key,
                     quantity = sprintf("means of the truncated normals (Latent GOLD's profile), %s", label))
    expect_reference(column("location_standard_error"), reference("location_se"),
                     reference = latentgold, covers = table_covers, tolerance = 1e-3,
                     measure = "relative", key = key,
                     quantity = sprintf("standard errors of the locations, %s", label))
    # The variance's error from the scale's: 2 s se(s).
    expect_reference(2 * column("scale") * column("scale_standard_error"),
                     reference("variance_se"), reference = latentgold, covers = table_covers,
                     tolerance = 1e-3, measure = "relative", key = key,
                     quantity = sprintf("standard errors of the variances, %s", label))
  }))
})
