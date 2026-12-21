# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# The identification check, get_results(fit, "identification") (ledger INF-12):
# the rank of the Jacobian of the response-pattern probabilities of a latent
# class model with respect to its free parameters, at random parameter values.
# References:
#   published          Latent GOLD 6.1 Syntax Guide, table 7-1 (Vermunt and
#                      Magidson, 2021, p. 106): the number of non-identified
#                      parameters of 2- to 5-class models by the number of
#                      indicators and their categories; its row of 3 classes
#                      and 4 dichotomous items is Goodman's (1974) example
#   independent        the Jacobian coded here from the model's definition
#                      (natural parameters, exact central differences of a
#                      multilinear function), its rank by singular values
#                      for a profile fit, the rank of the unit scores of a
#                      Gaussian mixture likelihood coded there in natural
#                      parameters (numDeriv::jacobian())
#   Latent GOLD 6.1    fixtures/identification-latentgold.json: the
#                      `identification` output of the same models on the same
#                      data (kit equivalence/se-identification)
#   Mplus 9.1.1        fixtures/identification-mplus.json: whether Mplus
#                      reports a non-identified model at its estimate
# Data: poLCA's values (Goodman's Stouffer-Toby items, 216 respondents),
# carcinoma (Agresti, 118 slides) and gss82 (McCutcheon, 1202 respondents),
# copied to data/se-identification/; faithful, iris and mclust's diabetes for
# the profile fits. A rank and a count of parameters are
# integers: tolerance 0.

identification_data <- function(name) {
  utils::read.csv(reference_data(file.path("data", "se-identification", paste0(name, ".csv"))))
}
identification_cases <- utils::read.csv(reference_data(
  file.path("data", "se-identification", "identification-cases.csv")), stringsAsFactors = FALSE)

# Table 7-1 of the Syntax Guide as a rule: the number of non-identified
# parameters for `classes` classes and indicators with `categories`
# categories, or NA where the table has no row.
table_7_1 <- function(classes, categories) {
  items <- length(categories)
  least <- function(count, size) sum(categories >= size) >= count
  binary <- all(categories == 2L)
  if (classes == 2L) return(if (items == 2L) 2 else 0)
  if (items >= 5L) return(0)
  if (classes == 3L) {
    if (items == 2L) return(if (binary) 5 else 6)
    if (items == 3L) return(if (binary) 4 else if (least(2L, 3L)) 0 else 3)
    return(if (binary) 1 else 0)
  }
  if (classes == 4L) {
    if (items == 2L) {
      return(if (binary) 8 else if (least(1L, 4L)) 12 else if (least(2L, 3L)) 11 else 10)
    }
    if (items == 3L) {
      return(if (sum(categories == 2L) >= 2L) 8 else if (all(categories == 3L)) 2
             else if (least(3L, 3L) && least(1L, 4L)) 0 else if (sum(categories == 2L) == 1L) 6
             else NA_real_)
    }
    return(if (binary) 4 else 0)
  }
  if (classes == 5L) {
    if (items == 2L) {
      return(if (binary) 11 else if (all(categories == 3L)) 16 else if (least(1L, 5L)) 20
             else NA_real_)
    }
    if (items == 3L) {
      return(if (binary) 12 else if (all(categories == 3L)) 8 else if (all(categories >= 4L)) 0
             else NA_real_)
    }
    return(if (binary) 9 else if (least(3L, 3L) || (least(2L, 3L) && least(1L, 4L))) 0
           else NA_real_)
  }
  NA_real_
}

# Independent code (helper-inference-references.R): the pattern probabilities
# and their Jacobian in natural parameters.
random_parameters <- function(classes, categories) {
  shares <- prop.table(stats::runif(classes, 0.5, 1.5))
  c(shares[-classes], unlist(lapply(categories, \(size) {
    table <- matrix(stats::runif(classes * size, 0.2, 1), classes)
    as.vector((table / rowSums(table))[, -size, drop = FALSE])
  })))
}
independent_deficiency <- function(classes, categories, seed) {
  set.seed(seed)
  eta <- random_parameters(classes, categories)
  values <- svd(lc_pattern_jacobian(eta, classes, categories), nu = 0L, nv = 0L)$d
  length(eta) - sum(values > 1e-8 * max(values))
}

identification_tables <- lapply(seq_len(nrow(identification_cases)), \(row) {
  case <- identification_cases[row, ]
  data <- identification_data(case$data)
  vars <- strsplit(case$vars, " ", fixed = TRUE)[[1L]]
  categories <- vapply(data[vars], \(column) length(unique(column)), integer(1))
  # lca() refuses more classes than distinct response patterns, so such a
  # model has no fit to check (5 classes on two dichotomous items).
  if (case$classes > nrow(unique(data[vars]))) return(NULL)
  # A model with more parameters than cells has no unique estimate, and lca()
  # says so (`latents_unidentified`); the check at random parameter values
  # needs only the model, so two starts are enough.
  fit <- quietly(suppressMessages(lca(data, vars, n_classes = case$classes, n_starts = 2, seed = 1)),
                 classes = c(.multilpa_expected_warnings, "latents_unidentified"))
  table <- get_results(fit, "identification", n_points = 10, seed = 20261220)
  list(case = case, categories = categories, table = table,
       random = table[table$point != "estimate", , drop = FALSE])
})
names(identification_tables) <- identification_cases$case
identification_tables <- Filter(Negate(is.null), identification_tables)
# The deficiency met most often over the random points (Latent GOLD's rule).
modal_deficiency <- function(random) as.numeric(names(which.max(table(random$deficiency))))
case_label <- function(entry) {
  sprintf("%s, %d classes, items %s (%s categories)", entry$case$data, entry$case$classes,
          entry$case$vars, paste(entry$categories, collapse = "/"))
}
covers <- c("get_results()", "get_results.multilpa()")

test_that("the number of non-identified parameters is that of the Syntax Guide's table 7-1", {
  reference <- "published: Vermunt and Magidson (2021), LG-Syntax User's Guide for Latent GOLD 6.1, table 7-1"
  compared <- vapply(identification_tables, \(entry) {
    published <- table_7_1(entry$case$classes, entry$categories)
    if (is.na(published)) return(FALSE)
    expect_reference(modal_deficiency(entry$random), published, reference = reference, covers = covers,
                     quantity = sprintf("non-identified parameters, %s", case_label(entry)),
                     tolerance = 0, measure = "absolute")
    TRUE
  }, logical(1))
  expect_gte(sum(compared), 30L)
})

test_that("Goodman's three-class model of four dichotomous items lacks one parameter", {
  entry <- Filter(\(entry) entry$case$data == "values" && entry$case$classes == 3L &&
                    entry$case$items == 4L, identification_tables)[[1L]]
  reference <- "published: Goodman (1974), Biometrika 61, 215-231"
  expect_reference(unique(entry$random$n_parameters), 14, reference = reference, covers = covers,
                   quantity = "free parameters, 3 classes, 4 dichotomous items (Stouffer-Toby data)",
                   tolerance = 0, measure = "absolute")
  expect_reference(entry$random$rank, rep(13, nrow(entry$random)), reference = reference, covers = covers,
                   quantity = "rank of the Jacobian at 10 random points, 3 classes, 4 dichotomous items",
                   tolerance = 0, measure = "absolute")
})

test_that("rank, deficiency and parameter count match an independent Jacobian", {
  reference <- "independent: Jacobian of the pattern probabilities in natural parameters, coded in the test"
  invisible(lapply(identification_tables, \(entry) {
    classes <- entry$case$classes
    parameters <- (classes - 1L) + classes * sum(entry$categories - 1L)
    deficiency <- vapply(seq_len(3L), \(seed) independent_deficiency(classes, entry$categories, seed),
                         numeric(1))
    stopifnot("the independent rank is the same at every point" = length(unique(deficiency)) == 1L)
    expect_reference(unique(entry$random$n_parameters), parameters, reference = reference, covers = covers,
                     quantity = sprintf("free parameters, %s", case_label(entry)),
                     tolerance = 0, measure = "absolute")
    expect_reference(entry$random$deficiency, rep(deficiency[[1L]], nrow(entry$random)),
                     reference = reference, covers = covers,
                     quantity = sprintf("rank deficiency at each of 10 random points, %s", case_label(entry)),
                     tolerance = 0, measure = "absolute")
    expect_identical(entry$random$identified, entry$random$deficiency == 0L)
  }))
})

test_that("a profile fit's rank is that of the unit scores of an independent likelihood", {
  skip_without_reference("numDeriv")
  reference <- "independent: unit scores of a Gaussian mixture likelihood in natural parameters, numDeriv Jacobian"
  cases <- list(faithful_vvv = list(data = "faithful", profiles = 2L, model = "VVV"),
                iris_vvi = list(data = "iris", profiles = 2L, model = "VVI"),
                diabetes_vvi = list(data = "diabetes", profiles = 3L, model = "VVI"),
                iris_eei = list(data = "iris", profiles = 3L, model = "EEI"))
  invisible(lapply(names(cases), \(name) {
    case <- cases[[name]]
    data <- identification_data(case$data)
    fit <- suppressMessages(lpa(data, names(data), n_profiles = case$profiles, model = case$model,
                                n_starts = 50, seed = 1, tol = 1e-12))
    shared <- startsWith(case$model, "E")
    full <- identical(case$model, "VVV")
    theta <- gm_theta_of_fit(fit, shared, full)
    scores <- numDeriv::jacobian(gm_unit_log_likelihood, theta, data = as.matrix(data),
                                 profiles = case$profiles, shared = shared, full = full)
    # Columns scaled to unit length: the natural parameters carry the data's units.
    values <- svd(sweep(scores, 2L, sqrt(colSums(scores^2)), "/"), nu = 0L, nv = 0L)$d
    table <- get_results(fit, "identification", n_points = 0)
    expect_reference(table$n_parameters, length(theta), reference = reference, covers = covers,
                     quantity = sprintf("free parameters, %s", name), tolerance = 0, measure = "absolute")
    expect_reference(table$rank, sum(values > 1e-8 * max(values)), reference = reference, covers = covers,
                     quantity = sprintf("rank of the unit scores at the estimate, %s", name),
                     tolerance = 0, measure = "absolute")
    expect_true(table$identified)
  }))
})

# ---- Latent GOLD 6.1 and Mplus 9.1.1 ----------------------------------------
# Latent GOLD's output option `identification` computes the rank of the
# Jacobian at 10 random parameter sets and prints the rank deficiency at each
# (LG-Syntax User's Guide, section 7.12); its model summary gives the number
# of non-identified parameters. The same 44 models on the same data; the
# random sets are each program's own, and the rank is the same at every
# regular point, so the deficiencies are compared as integers.
test_that("the rank deficiency at random points is the one Latent GOLD's identification check prints", {
  latentgold <- reference_fixture("fixtures/identification-latentgold.json")
  compared <- vapply(identification_tables, \(entry) {
    row <- latentgold$cases[latentgold$cases$case == entry$case$case, ]
    stopifnot("the case has one Latent GOLD model" = nrow(row) == 1L)
    expect_reference(unique(entry$random$n_parameters), row$n_parameters, reference = latentgold, covers = covers,
                     quantity = sprintf("free parameters, %s", case_label(entry)), tolerance = 0,
                     measure = "absolute")
    expect_reference(c(least = min(entry$random$deficiency), most = max(entry$random$deficiency)),
                     c(least = row$deficiency_min, most = row$deficiency_max), reference = latentgold,
                     covers = covers,
                     quantity = sprintf("smallest and largest rank deficiency over 10 random points, %s",
                                        case_label(entry)),
                     tolerance = 0, measure = "absolute")
    expect_reference(modal_deficiency(entry$random), row$non_identified, reference = latentgold, covers = covers,
                     quantity = sprintf("non-identified parameters of the model summary, %s", case_label(entry)),
                     tolerance = 0, measure = "absolute")
    TRUE
  }, logical(1))
  expect_gte(sum(compared), 40L)
})

# Mplus has no identification check; at its estimate it fixes the parameters
# that make the information matrix singular and lists them ("ONE OR MORE
# PARAMETERS WERE FIXED TO AVOID SINGULARITY OF THE INFORMATION MATRIX. THE
# SINGULARITY IS MOST LIKELY BECAUSE THE MODEL IS NOT IDENTIFIED"). Their
# number is the rank deficiency: none for two classes of the four
# Stouffer-Toby items, one for three classes (Goodman's example), four for
# three classes of three items.
test_that("the rank deficiency is the number of parameters Mplus fixes to avoid a singular information", {
  mplus <- reference_fixture("fixtures/identification-mplus.json")
  models <- list(ident_values_2 = c(items = 4L, classes = 2L), ident_values_3 = c(items = 4L, classes = 3L),
                 ident_values3_3 = c(items = 3L, classes = 3L))
  invisible(lapply(names(models), \(name) {
    model <- models[[name]]
    entry <- Filter(\(entry) entry$case$data == "values" && entry$case$items == model[["items"]] &&
                      entry$case$classes == model[["classes"]], identification_tables)[[1L]]
    row <- mplus$fit[mplus$fit$case == name, ]
    expect_reference(unique(entry$random$n_parameters), row$n_parameters, reference = mplus, covers = covers,
                     quantity = sprintf("free parameters, %s", case_label(entry)), tolerance = 0,
                     measure = "absolute")
    expect_reference(modal_deficiency(entry$random), row$n_fixed, reference = mplus, covers = covers,
                     quantity = sprintf("rank deficiency against the parameters Mplus fixed, %s", case_label(entry)),
                     tolerance = 0, measure = "absolute")
  }))
})
