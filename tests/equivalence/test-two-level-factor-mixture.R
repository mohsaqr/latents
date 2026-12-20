# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# Two-level factor mixtures (FMM-08), fmm(cluster =, n_group_classes =),
# against Mplus User's Guide examples 10.4 and 10.5 and two variants.
# fixtures/two-level-factor-mixture-mplus.json holds the full Mplus 9.1.1 runs
# of equivalence/two-level-factor-mixture, whose README fixes the tolerances
# and says why the runs use an accurate integration rule.

mplus <- reference_fixture("fixtures/two-level-factor-mixture-mplus.json")
read_example <- function(name, columns) {
  stats::setNames(utils::read.table(reference_data(
    file.path("data", "two-level-factor-mixture", name))), columns)
}
items <- list(y = paste0("y", 1:5), u = paste0("u", 1:8))
continuous <- read_example("ex10.4.dat", c(items$y, "class", "clus"))
binary <- read_example("ex10.5.dat", c(items$u, "dumb", "dum", "clus"))
fits <- list(
  ug10_4 = fmm(continuous, items$y, n_profiles = 2, intercepts = "equal", cluster = "clus",
               n_starts = 8, seed = 1),
  means10_4 = fmm(continuous, items$y, n_profiles = 2, factor_variances = "varying",
                  cluster = "clus", n_starts = 8, seed = 1),
  classes10_4 = fmm(continuous, items$y, n_profiles = 2, cluster = "clus",
                    n_group_classes = 2, seed = 1),
  ug10_5 = fmm(binary, items$u, n_profiles = 2, categorical = items$u,
               factor_variances = "varying", cluster = "clus", n_group_classes = 2, seed = 1))

test_that("the log likelihoods and parameter counts match Mplus", {
  ours <- data.frame(design = names(fits),
                     log_likelihood = vapply(fits, \(fit) as.numeric(logLik(fit)), 1))
  integrated <- mplus$fit$design != "classes10_4"
  compare <- function(rows, tolerance, quantity) {
    expect_reference(ours[rows, ], mplus$fit[rows, c("design", "log_likelihood")],
                     reference = mplus, covers = "fmm()", tolerance = tolerance,
                     key = "design", quantity = quantity)
  }
  compare(!integrated, 2e-3, "log likelihood, two-level factor mixture in closed form")
  compare(integrated, 0.01, "log likelihood, two-level factor mixture by quadrature")
  expect_equal(unname(vapply(fits, \(fit) attr(logLik(fit), "df"), 1L)), mplus$fit$n_parameters)
})

# One row per parameter of a fit, in the terms the Mplus output is read in.
our_rows <- function(fit, vcov_type,
                     table = function(what) as.data.frame(fit, what = what, vcov_type = vcov_type)) {
  rows <- function(key, value, table) {
    data.frame(key = key, estimate = table[[value]], se = table$std_error)
  }
  loadings <- table("loadings")
  variances <- table("factor_variances")
  binary <- identical(fit$family, "binary")
  cells <- if (binary) table("thresholds") else table("responses")
  group <- if (is.null(cells$group_class)) 1L else cells$group_class
  unique_rows <- if (!binary) {
    unique <- table("unique_variances")
    rows(paste("unique", unique$indicator), "variance", unique)
  }
  found <- rbind(
    rows(paste("loading", loadings$level, loadings$indicator), "loading", loadings),
    rows(paste("factor variance", variances$level,
               ifelse(is.na(variances$profile), "", variances$profile)), "variance", variances),
    rows(paste("cell", group, cells$profile, cells$indicator),
         if (binary) "threshold" else "mean", cells), unique_rows)
  found[!is.na(found$se), ]
}

# The Mplus rows in the same terms, with its classes renamed by the cell whose
# first indicator is nearest.
their_rows <- function(design, ours) {
  rows <- mplus$parameters[mplus$parameters$design == design, ]
  pair <- ifelse(nchar(rows$class) == 1L, paste("1", rows$class), rows$class)
  item <- tolower(sub("\\$1", "", rows$parameter))
  is_item <- grepl("^[yu][0-9]$", item)
  is_cell <- is_item & rows$section %in% c("Means", "Intercepts", "Thresholds")
  first <- is_cell & item %in% c("y1", "u1")
  our_first <- ours[grepl("^cell .*[yu]1$", ours$key), ]
  # With equal intercepts Mplus prints those of the class whose factor mean is
  # zero; that class's means are the intercepts.
  renamed <- vapply(rows$estimate[first], function(value) {
    sub("^cell (.*) [yu]1$", "\\1", our_first$key[which.min(abs(our_first$estimate - value))])
  }, "")
  cell <- renamed[match(pair, pair[first])]
  profile <- sub("^.* ", "", cell)
  shared <- any(ours$key == "factor variance within ")
  key <- ifelse(
    is_cell, paste("cell", cell, item), ifelse(
      is_item & grepl("BY$", rows$section),
      paste("loading", tolower(rows$level), item), ifelse(
        is_item, paste("unique", item), ifelse(
          rows$section == "Variances" & rows$parameter %in% c("F", "FW"),
          paste("factor variance within", if (shared) "" else profile), ifelse(
            rows$parameter == "FB" & rows$section == "Variances",
            "factor variance between ", NA)))))
  table <- data.frame(key = key, estimate = rows$estimate, se = rows$se, cell = cell)
  table[!is.na(key) & !duplicated(key), ]
}

test_that("the estimates and standard errors match Mplus", {
  invisible(lapply(names(fits), function(design) {
    robust <- mplus$fit$estimator[mplus$fit$design == design] == "MLR"
    ours <- our_rows(fits[[design]], if (robust) "robust" else "observed")
    theirs <- their_rows(design, ours)
    # Equal intercepts: Mplus's are the means of one class, ours of both.
    if (design == "ug10_4") ours <- ours[ours$key %in% theirs$key, ]
    expect_setequal(ours$key, theirs$key)
    theirs <- theirs[match(ours$key, theirs$key), ]
    expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                     reference = mplus, covers = "fmm()", tolerance = 5e-3, key = "key",
                     quantity = sprintf("estimates, two-level factor mixture %s", design))
    # 5e-3, or 2% where that is larger.
    expect_true(all(abs(ours$se - theirs$se) <= pmax(5e-3, 0.02 * theirs$se)), label = design)
  }))
})

test_that("the factor mean and the class logits match Mplus up to the class order", {
  compared <- do.call(rbind, lapply(names(fits), function(design) {
    robust <- mplus$fit$estimator[mplus$fit$design == design] == "MLR"
    ours <- as.data.frame(fits[[design]], vcov_type = if (robust) "robust" else "observed")
    theirs <- mplus$parameters[mplus$parameters$design == design, ]
    pick <- function(block, parameter, section) {
      mine <- ours[ours$block == block & !(block == "factor_mean" & ours$profile == 1L), ]
      other <- theirs[theirs$parameter == parameter & theirs$section == section, ]
      if (nrow(mine) == 0L) return(NULL)
      data.frame(key = paste(design, block), ours = abs(mine$estimate), our_se = mine$std_error,
                 theirs = abs(other$estimate), their_se = other$se)
    }
    rbind(pick("factor_mean", "FB", "Means"), pick("profile_logit", "C#1", "Means"),
          pick("profile_logit_variance", "C#1", "Variances"),
          pick("group_class_logit", "CB#1", "Means"))
  }))
  expect_identical(nrow(compared), 9L)
  expect_reference(data.frame(key = compared$key, estimate = compared$ours),
                   data.frame(key = compared$key, estimate = compared$theirs),
                   reference = mplus, covers = "fmm()", tolerance = 5e-3, key = "key",
                   quantity = "factor mean and class logits, two-level factor mixture")
  expect_true(all(abs(compared$our_se - compared$their_se) <=
                    pmax(5e-3, 0.02 * compared$their_se)))
})

# ---- the other methods of the fit, each against the same Mplus runs -----------
#
# vcov() and nobs(), and summary() with get_results() of the summary. The
# loadings are parameters of both programs on the same scale and do not depend
# on the order of the classes (coef() holds them as `loading.<level>.<item>`),
# so vcov() is compared on them: 5e-3, the tolerance of the standard errors
# above where 2% of the error is smaller. The number of observations is the
# one Mplus prints (fixtures/sample-sizes-mplus.json).

sizes <- reference_fixture("fixtures/sample-sizes-mplus.json")
type_of <- function(design) {
  if (mplus$fit$estimator[mplus$fit$design == design] == "MLR") "robust" else "observed"
}

test_that("vcov() and nobs() of the two-level factor mixture match Mplus", {
  invisible(lapply(names(fits), function(design) {
    fit <- fits[[design]]
    theirs <- their_rows(design, our_rows(fit, type_of(design)))
    theirs <- theirs[startsWith(theirs$key, "loading "), ]
    name <- sub("^loading (within|between) (.*)$", "loading.\\1.\\2", theirs$key)
    expect_true(all(name %in% names(coef(fit))) && length(name) >= 4L)
    errors <- sqrt(diag(vcov(fit, type = type_of(design))))
    expect_reference(data.frame(key = name, se = unname(errors[name])),
                     data.frame(key = name, se = theirs$se), reference = mplus, key = "key",
                     covers = "vcov.latents_fmm_two_level()", tolerance = 5e-3,
                     quantity = sprintf("standard errors of the loadings from vcov(type = \"%s\"), %s",
                                        type_of(design), design),
                     note = "Mplus ESTIMATOR = MLR against type = \"robust\", ML against \"observed\".")
    printed <- sizes$sizes[sizes$sizes$kit == "two-level-factor-mixture" &
                             sizes$sizes$design == design, ]
    expect_reference(nobs(fit), printed$n_observations, reference = sizes,
                     covers = "nobs.latents_fmm_two_level()", tolerance = 0,
                     quantity = sprintf("number of observations (persons), %s", design))
  }))
})

test_that("the tables of summary() of the two-level factor mixture match Mplus", {
  invisible(lapply(names(fits), function(design) {
    summarised <- summary(fits[[design]], vcov_type = type_of(design))
    readers <- list(
      "summary.latents_fmm_two_level()" = function(what) as.data.frame(summarised$tables[[what]]),
      "get_results.summary_latents_fmm_two_level()" =
        function(what) as.data.frame(get_results(summarised, what = what)))
    invisible(lapply(names(readers), function(reader) {
      ours <- our_rows(fits[[design]], type_of(design), table = readers[[reader]])
      theirs <- their_rows(design, ours)
      # Equal intercepts: Mplus's are the means of one class, ours of both.
      if (design == "ug10_4") ours <- ours[ours$key %in% theirs$key, ]
      expect_setequal(ours$key, theirs$key)
      theirs <- theirs[match(ours$key, theirs$key), ]
      expect_reference(ours[c("key", "estimate")], theirs[c("key", "estimate")],
                       reference = mplus, covers = reader, tolerance = 5e-3, key = "key",
                       quantity = sprintf("estimates in the tables of %s, %s", reader, design))
      # 5e-3, or 2% where that is larger.
      expect_true(all(abs(ours$se - theirs$se) <= pmax(5e-3, 0.02 * theirs$se)),
                  label = paste(reader, design))
      statistic <- readers[[reader]]("fit")
      integrated <- design != "classes10_4"
      expect_reference(statistic$log_likelihood,
                       mplus$fit$log_likelihood[mplus$fit$design == design], reference = mplus,
                       covers = reader, tolerance = if (integrated) 0.01 else 2e-3,
                       quantity = sprintf("log likelihood in the fit table of %s, %s", reader, design))
    }))
  }))
})

# as.data.frame() of summary(): the coefficient table of the summary as a
# plain data frame, against the same Mplus runs. The rows are named as
# our_rows() names them, so their_rows() finds Mplus's row of each.
summary_rows <- function(table) {
  group <- if (is.null(table$group_class)) 1L else table$group_class
  key <- ifelse(
    table$block == "loading", paste("loading", table$level, table$indicator), ifelse(
      table$block %in% c("intercept", "threshold"),
      paste("cell", group, table$profile, table$indicator), ifelse(
        table$block == "unique_variance", paste("unique", table$indicator), ifelse(
          table$block == "factor_variance",
          paste("factor variance", table$level, ifelse(is.na(table$profile), "", table$profile)),
          NA))))
  data.frame(key = key, block = table$block, estimate = table$estimate, se = table$std_error,
             conf_low = table$conf_low, conf_high = table$conf_high)[!is.na(key), ]
}

test_that("as.data.frame() of the summary holds Mplus's estimates, errors and limits", {
  covers <- c("fmm()", "as.data.frame.summary_latents_fmm_two_level()")
  z <- stats::qnorm(0.975)
  # Classes of clusters and profiles of persons, continuous indicators (ML,
  # observed information): every free parameter of the summary's table.
  design <- "classes10_4"
  table <- as.data.frame(summary(fits[[design]], vcov_type = "observed"))
  expect_identical(class(table), "data.frame")
  ours <- summary_rows(table)
  theirs <- their_rows(design, ours)
  expect_setequal(ours$key, theirs$key)
  theirs <- theirs[match(ours$key, theirs$key), ]
  # 5e-3 as the file's other estimates (equivalence/two-level-factor-mixture/README.md).
  expect_reference(ours$estimate, theirs$estimate, reference = mplus, covers = covers,
                   tolerance = 5e-3, key = ours$key,
                   quantity = sprintf("`estimate` of as.data.frame(summary()), %s", design))
  expect_reference(ours$se, theirs$se, reference = mplus, covers = covers, tolerance = 5e-3,
                   key = ours$key,
                   quantity = sprintf("`std_error` of as.data.frame(summary()), %s", design))
  # Limits: estimate -+ 1.96 S.E. of Mplus's printed values for loadings and
  # means, and on the log scale for variances, estimate x exp(-+ 1.96 S.E. /
  # estimate), as latents reports them; the tolerances of both numbers.
  logged <- grepl("variance", ours$block)
  low <- ifelse(logged, theirs$estimate * exp(-z * theirs$se / theirs$estimate),
                theirs$estimate - z * theirs$se)
  high <- ifelse(logged, theirs$estimate * exp(z * theirs$se / theirs$estimate),
                 theirs$estimate + z * theirs$se)
  expect_reference(c(ours$conf_low, ours$conf_high), c(low, high), reference = mplus,
                   covers = covers, tolerance = 5e-3 * (1 + z),
                   key = c(paste(ours$key, "low"), paste(ours$key, "high")),
                   quantity = sprintf("95%% limits of as.data.frame(summary()), %s", design))
  # The class logits, up to the class order: Mplus's are those of its class 1.
  logits <- table[table$block %in% c("profile_logit", "group_class_logit"), ]
  rows <- mplus$parameters[mplus$parameters$design == design, ]
  mplus_logit <- function(parameter, column) {
    rows[[column]][rows$parameter == parameter & rows$section == "Means"]
  }
  expect_reference(abs(logits$estimate),
                   abs(c(mplus_logit("C#1", "estimate"), mplus_logit("CB#1", "estimate"))),
                   reference = mplus, covers = covers, tolerance = 5e-3, key = logits$block,
                   quantity = sprintf("class logits of as.data.frame(summary()), in size, %s", design))
  expect_reference(logits$std_error, c(mplus_logit("C#1", "se"), mplus_logit("CB#1", "se")),
                   reference = mplus, covers = covers, tolerance = 5e-3, key = logits$block,
                   quantity = sprintf("errors of the class logits of as.data.frame(summary()), %s",
                                      design))
})
