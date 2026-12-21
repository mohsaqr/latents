# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Pseudo-class draws (ledger STEP-09): three_step(method = "pseudo_class") and
# r3step(draws = ) against tidySEM::pseudo_class(), sandwich, mice and nnet on
# the same draws. Datasets: fixtures/make-pseudo-class-data.R; kit
# equivalence/pseudo-class-references/ (Mplus 9.1.1 has dropped AUXILIARY (e)
# and (r), so there is no Mplus reference).

.pc_cases <- c("pc-a", "pc-b", "pc-c", "srl")

.pc_case <- local({
  cache <- list()
  function(name) {
    if (!is.null(cache[[name]])) return(cache[[name]])
    data <- utils::read.csv(reference_data(file.path("data", sprintf("pseudo-class-%s.csv", name))))
    vars <- setdiff(names(data), c("y", "z"))
    fit <- switch(name,
      "pc-a" = lpa(data, vars, n_profiles = 2, n_starts = 10, seed = 1, tol = 1e-12),
      "pc-b" = lpa(data, vars, n_profiles = 3, variance_model = "equal", n_starts = 10,
                   seed = 1, tol = 1e-12),
      "pc-c" = {
        data[vars] <- lapply(data[vars], factor, levels = c(0, 1))
        lca(data, vars, n_classes = 2, n_starts = 10, seed = 1, tol = 1e-12)
      },
      "srl" = lpa(data, vars, n_profiles = 2, variance_model = "equal", n_starts = 10,
                  seed = 1, tol = 1e-12))
    cache[[name]] <<- list(data = data, fit = fit, vars = vars,
                           n_classes = if (identical(name, "pc-b")) 3L else 2L)
    cache[[name]]
  }
})

# The draws of three_step() and r3step(), repeated here: one uniform per unit
# and draw, through the inverse of the unit's cumulative posterior.
.pc_draws <- function(fit, draws, seed) {
  posteriors <- latents:::.multilpa_level_assignments(fit, "individuals")$posteriors
  cumulative <- t(apply(posteriors, 1L, cumsum))
  set.seed(seed)
  lapply(seq_len(draws), \(draw) {
    uniform <- stats::runif(nrow(posteriors))
    1L + rowSums(cumulative[, -ncol(cumulative), drop = FALSE] < uniform)
  })
}

# The stacked data sets tidySEM::pseudo_class() analyses (its class
# "class_draws": the data, the drawn `class` and `id_dataset`).
.pc_class_draws <- function(data, classes, n_classes) {
  stacked <- do.call(rbind, lapply(seq_along(classes), \(draw) {
    cbind(data, class = factor(classes[[draw]], levels = seq_len(n_classes)), id_dataset = draw)
  }))
  class(stacked) <- c("class_draws", "data.frame")
  stacked
}

# mice::pool() warns "Large sample assumed." when the complete-data degrees of
# freedom are infinite, which is what is asked for here (Rubin's 1987 degrees
# of freedom, those of the package); only that warning is muffled.
.pc_large_sample <- function(expr) {
  withCallingHandlers(expr, warning = \(condition) {
    if (identical(conditionMessage(condition), "Large sample assumed.")) invokeRestart("muffleWarning")
  })
}

.pc_n_draws <- 20L
.pc_seed <- 2026L

test_that("pseudo-class means are those of tidySEM::pseudo_class() on the same draws", {
  skip_without_reference(c("tidySEM", "mice"))
  invisible(lapply(.pc_cases, \(name) {
    case <- .pc_case(name)
    set.seed(.pc_seed)
    ours <- as.data.frame(three_step(case$fit, case$data, "y", method = "pseudo_class",
                                     draws = .pc_n_draws))
    stacked <- .pc_class_draws(case$data, .pc_draws(case$fit, .pc_n_draws, .pc_seed),
                               case$n_classes)
    theirs <- as.data.frame(.pc_large_sample(tidySEM::pseudo_class(
      stacked, model = stats::lm(y ~ 0 + class, data = data), df_complete = Inf)))
    expect_identical(nrow(ours), case$n_classes)
    expect_reference(ours$estimate, theirs$estimate, reference = "tidySEM",
                     covers = "three_step()", tolerance = 1e-8,
                     quantity = sprintf("pseudo-class mean of the outcome by class, 20 draws (%s)", name),
                     note = paste("tidySEM::pseudo_class() analyses the same 20 drawn classes with",
                                  "lm(y ~ 0 + class) and pools with mice::pool()."))
  }))
})

test_that("pseudo-class standard errors are the sandwich of each draw pooled by mice", {
  skip_without_reference(c("sandwich", "mice"))
  invisible(lapply(.pc_cases, \(name) {
    case <- .pc_case(name)
    set.seed(.pc_seed)
    ours <- as.data.frame(three_step(case$fit, case$data, "y", method = "pseudo_class",
                                     draws = .pc_n_draws, vcov_type = "independent"))
    classes <- .pc_draws(case$fit, .pc_n_draws, .pc_seed)
    by_draw <- lapply(classes, \(class) {
      frame <- data.frame(y = case$data$y, class = factor(class, levels = seq_len(case$n_classes)))
      fitted <- stats::lm(y ~ 0 + class, data = frame)
      # Units as clusters: HC0 times G / (G - 1), the package's sandwich.
      list(estimate = unname(stats::coef(fitted)),
           variance = unname(diag(sandwich::vcovCL(fitted, cluster = seq_len(nrow(frame)),
                                                   type = "HC0", cadjust = TRUE))))
    })
    estimates <- vapply(by_draw, `[[`, numeric(case$n_classes), "estimate")
    variances <- vapply(by_draw, `[[`, numeric(case$n_classes), "variance")
    pooled <- lapply(seq_len(case$n_classes), \(class) {
      mice::pool.scalar(estimates[class, ], variances[class, ], n = Inf)
    })
    part <- function(field) vapply(pooled, `[[`, numeric(1), field)
    reference <- data.frame(class = seq_len(case$n_classes), standard_error = sqrt(part("t")),
                            within = part("ubar"), between = part("b"), df = part("df"))
    actual <- data.frame(class = seq_len(case$n_classes), ours[c("standard_error", "within", "between", "df")])
    expect_reference(actual, reference, reference = "mice", covers = "three_step()", key = "class",
                     tolerance = 1e-8, measure = "relative",
                     quantity = sprintf(paste("pseudo-class class means: pooled standard error, within and",
                                              "between variance, Rubin's degrees of freedom (%s)"), name),
                     note = paste("Each draw: lm(y ~ 0 + class) with sandwich::vcovCL(cluster = unit,",
                                  "type = \"HC0\", cadjust = TRUE); pooled by mice::pool.scalar(n = Inf)."))
  }))
})

test_that("pseudo-class slopes within class are tidySEM's pooled lm() slopes", {
  skip_without_reference(c("tidySEM", "mice"))
  invisible(lapply(setdiff(.pc_cases, "srl"), \(name) {
    case <- .pc_case(name)
    set.seed(.pc_seed)
    ours <- as.data.frame(three_step(case$fit, case$data, "y", method = "pseudo_class",
                                     draws = .pc_n_draws, covariates = "z"))
    stacked <- .pc_class_draws(case$data, .pc_draws(case$fit, .pc_n_draws, .pc_seed),
                               case$n_classes)
    theirs <- as.data.frame(.pc_large_sample(tidySEM::pseudo_class(
      stacked, model = stats::lm(y ~ 0 + class + class:z, data = data), df_complete = Inf)))
    slopes <- subset(ours, term == "z")
    intercepts <- subset(ours, term == "(Intercept)")
    expect_identical(nrow(slopes), case$n_classes)
    expect_reference(c(intercepts$estimate[order(intercepts$class)], slopes$estimate[order(slopes$class)]),
                     theirs$estimate, reference = "tidySEM", covers = "three_step()", tolerance = 1e-6,
                     quantity = sprintf("pseudo-class intercept and slope of y on z by class, 20 draws (%s)", name),
                     note = paste("tidySEM::pseudo_class() with lm(y ~ 0 + class + class:z) on the same",
                                  "draws; the step-three regression is solved numerically."))
  }))
})

test_that("the pseudo-class membership regression is tidySEM's pooled logit of the draws", {
  skip_without_reference(c("tidySEM", "mice", "nnet"))
  # tidySEM before 0.3.0 pools the multinomial logit with other degrees of
  # freedom and another row order: the comparison is with 0.3.0 or later.
  testthat::skip_if(utils::packageVersion("tidySEM") < "0.3.0", "tidySEM is older than 0.3.0")
  invisible(lapply(.pc_cases, \(name) {
    case <- .pc_case(name)
    set.seed(.pc_seed)
    ours <- as.data.frame(r3step(case$fit, case$data, "z", draws = .pc_n_draws,
                                 vcov_type = "observed"))
    # The last class is the reference of r3step().
    stacked <- .pc_class_draws(case$data, .pc_draws(case$fit, .pc_n_draws, .pc_seed),
                               case$n_classes)
    stacked$class <- stats::relevel(stacked$class, ref = as.character(case$n_classes))
    theirs <- as.data.frame(.pc_large_sample(tidySEM::pseudo_class(
      stacked, model = nnet::multinom(class ~ z, data = data, trace = FALSE, reltol = 1e-12,
                                      maxit = 1000),
      df_complete = Inf)))
    # tidySEM names a row `term.class` when the logit has several classes.
    their_term <- sub("\\.[0-9]+$", "", theirs$term)
    their_class <- ifelse(grepl("\\.[0-9]+$", theirs$term), sub("^.*\\.", "", theirs$term), "1")
    expect_setequal(their_term, c("(Intercept)", "z"))
    theirs <- theirs[order(as.integer(their_class), match(their_term, c("(Intercept)", "z"))), ]
    expect_identical(nrow(ours), 2L * (case$n_classes - 1L))
    ours <- ours[order(ours$outcome, match(ours$term, c("(Intercept)", "z"))), ]
    actual <- data.frame(row = seq_len(nrow(ours)), estimate = ours$estimate,
                         standard_error = ours$standard_error)
    reference <- data.frame(row = seq_len(nrow(theirs)), estimate = theirs$estimate,
                            standard_error = theirs$std.error)
    expect_reference(actual, reference, reference = "tidySEM", covers = "r3step()", key = "row",
                     tolerance = 1e-4,
                     quantity = sprintf(paste("pseudo-class multinomial logit of the class on z: pooled",
                                              "coefficients and standard errors, 20 draws (%s)"), name),
                     note = paste("tidySEM::pseudo_class() with nnet::multinom(class ~ z) on the same",
                                  "draws, pooled by mice::pool(); r3step(vcov_type = \"observed\")."))
    expect_reference(ours$df, theirs$df, reference = "tidySEM", covers = "r3step()",
                     tolerance = 1e-3, measure = "relative",
                     quantity = sprintf("pseudo-class multinomial logit: Rubin's degrees of freedom (%s)", name))
  }))
})
