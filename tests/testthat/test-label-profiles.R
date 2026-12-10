# label_profiles() and label_groups(): names and colours are a display layer
# over the class numbers. The tests check (1) that a labelled table is the
# unlabelled table with names in place of numbers and nothing else changed,
# (2) that every family's tables, printing and plots take a labelled fit, and
# (3) that names follow their classes when the classes are reordered.

# More than 0.9 s under CRAN's settings: skipped there to keep the check within
# its time limit; it runs in CI and locally.
skip_on_cran()

label_vars <- c("browse", "lectures", "forum_read")

label_fit_single <- lpa(engagement_small, label_vars, n_profiles = 2, n_starts = 2, seed = 1)
label_fit_two_level <- multilpa(engagement_small, label_vars, "student", n_profiles = 2,
                                n_group_classes = 2, n_starts = 2, seed = 1)

# The class numbers behind a column of names.
label_numbers <- function(named, names) match(named, names)

test_that("a labelled table is the numbered table with names in the class columns", {
  names <- c("Low", "High")
  named_fit <- label_profiles(label_fit_single, names)
  numbered <- get_results(label_fit_single, "all")
  named <- get_results(named_fit, "all")
  expect_identical(names(named), names(numbered))
  # Every column that does not identify a class is untouched.
  ids <- unlist(latents:::.latents_id_columns, use.names = FALSE)
  for (table in names(numbered)) {
    others <- setdiff(names(numbered[[table]]), c(ids, grep("^posterior_", names(numbered[[table]]),
                                                         value = TRUE)))
    expect_identical(named[[table]][others], numbered[[table]][others], info = table)
    expect_identical(dim(named[[table]]), dim(numbered[[table]]), info = table)
  }
  # Integer profile numbers became the names of those numbers.
  expect_identical(label_numbers(named$profiles$profile, names), numbered$profiles$profile)
  expect_identical(label_numbers(named$posteriors$profile, names),
                   numbered$posteriors$profile)
  expect_identical(label_numbers(named$assignments$profile, names),
                   numbered$assignments$profile)
  # "profile_k" text became the same names.
  expect_identical(named$gaussian_diagnostics$profile,
                   names[as.integer(sub("profile_", "", numbered$gaussian_diagnostics$profile))])
  # A wide column of one profile is headed by its name.
  expect_true(all(c("posterior_Low", "posterior_High") %in% names(named$assignments)))
  expect_identical(named$assignments$posterior_Low, numbered$assignments$posterior_profile_1)
})

test_that("a column that can hold either level is named by the row's level", {
  named_fit <- label_groups(label_profiles(label_fit_two_level, c("Low", "High")),
                            c("Calm", "Busy"))
  counts <- get_results(named_fit, "counts")
  numbered <- get_results(label_fit_two_level, "counts")
  individual <- numbered$level == "individuals"
  expect_identical(counts$class[individual], c("Low", "High")[numbered$class[individual]])
  expect_identical(counts$class[!individual], c("Calm", "Busy")[numbered$class[!individual]])
  errors <- get_results(named_fit, "classification_errors")
  expect_setequal(errors$true_class[errors$level == "groups"], c("Calm", "Busy"))
  expect_setequal(errors$assigned_class[errors$level == "individuals"], c("Low", "High"))
  shares <- get_results(named_fit, "profile_probabilities")
  expect_setequal(shares$group_class, c("Calm", "Busy"))
  expect_setequal(shares$profile, c("Low", "High"))
})

test_that("a level that was not labelled keeps its numbers", {
  only_profiles <- label_profiles(label_fit_two_level, c("Low", "High"))
  shares <- get_results(only_profiles, "profile_probabilities")
  expect_type(shares$group_class, "integer")
  expect_type(shares$profile, "character")
  counts <- get_results(only_profiles, "counts")
  expect_setequal(counts$class[counts$level == "groups"], c("1", "2"))
  only_groups <- label_groups(label_fit_two_level, c("Calm", "Busy"))
  expect_type(get_results(only_groups, "profiles")$profile, "integer")
})

test_that("an unlabelled fit returns what it returned before", {
  expect_null(label_fit_single$labelling)
  expect_type(get_results(label_fit_single, "profiles")$profile, "integer")
  expect_identical(latents:::.latents_relabel(get_results(label_fit_single), label_fit_single),
                   get_results(label_fit_single))
})

test_that("names may be given by number, in any order", {
  by_name <- label_profiles(label_fit_single, c("2" = "High", "1" = "Low"))
  by_token <- label_profiles(label_fit_single, c(profile_2 = "High", profile_1 = "Low"))
  in_order <- label_profiles(label_fit_single, c("Low", "High"))
  expect_identical(by_name$labelling, in_order$labelling)
  expect_identical(by_token$labelling, in_order$labelling)
})

test_that("colours alone keep the names, and names alone keep the colours", {
  named <- label_profiles(label_fit_single, c("Low", "High"))
  coloured <- label_profiles(named, colours = c("#D55E00", "#009E73"))
  expect_identical(coloured$labelling$profiles, c("Low", "High"))
  renamed <- label_profiles(coloured, c("A", "B"))
  expect_identical(renamed$labelling$profiles_colours, c("#D55E00", "#009E73"))
  expect_identical(renamed$labelling$profiles, c("A", "B"))
})

test_that("bad names, colours and objects are refused by class", {
  refuse <- function(code) expect_error(code, class = "latents_bad_argument")
  refuse(label_profiles(engagement_small, c("a", "b")))
  refuse(label_profiles(label_fit_single))
  refuse(label_profiles(label_fit_single, c("a", "b", "c")))
  refuse(label_profiles(label_fit_single, c("a", "a")))
  refuse(label_profiles(label_fit_single, c("a", "")))
  refuse(label_profiles(label_fit_single, c("a", NA)))
  refuse(label_profiles(label_fit_single, 1:2))
  refuse(label_profiles(label_fit_single, c("profile_2", "b")))
  refuse(label_profiles(label_fit_single, c("1", "b")))
  refuse(label_profiles(label_fit_single, c("noise", "b")))
  refuse(label_profiles(label_fit_single, c("3" = "a", "1" = "b")))
  refuse(label_profiles(label_fit_single, c(x = "a", y = "b")))
  refuse(label_profiles(label_fit_single, c("a", "b"), colours = c("red", "notacolour")))
  refuse(label_profiles(label_fit_single, c("a", "b"), colours = "red"))
  # A single-level fit has no group classes to name.
  refuse(label_groups(label_fit_single, c("a", "b")))
})

test_that("plots show the names and use the given colours", {
  skip_if_not_installed("ggplot2")
  named <- label_profiles(label_fit_single, c("Low", "High"),
                          colours = c("#D55E00", "#009E73"))
  key <- latents:::.gg_profile_key(named)
  plain <- latents:::.gg_profile_key(label_fit_single)
  expect_identical(sub(" \\([^()]*\\)$", "", as.character(key$label)), c("Low", "High"))
  expect_identical(key$colour, c("#D55E00", "#009E73"))
  # Nothing but the label text and the colour differs from the unnamed key.
  same <- setdiff(names(key), c("label", "colour"))
  expect_identical(key[same], plain[same])
  # Without colours the palette is the unnamed fit's.
  expect_identical(latents:::.gg_profile_key(label_profiles(label_fit_single, c("Low", "High")))$colour,
                   plain$colour)
  drawn <- ggplot2::ggplot_build(plot_profiles(named))
  expect_s3_class(drawn, "ggplot_built")
  group_key <- latents:::.gg_level(
    label_groups(label_fit_two_level, c("Calm", "Busy"), colours = c("black", "grey50")),
    "groups")$key
  expect_identical(sub(" \\([^()]*\\)$", "", as.character(group_key$label)), c("Calm", "Busy"))
  expect_identical(group_key$colour, c("black", "grey50"))
})

test_that("names move with their profiles when the profiles are reordered", {
  named <- label_profiles(label_fit_single, c("Low", "High"),
                          colours = c("#D55E00", "#009E73"))
  swapped <- latents:::.multilpa_permute_profiles(named, c(2L, 1L))
  expect_identical(swapped$labelling$profiles, c("High", "Low"))
  expect_identical(swapped$labelling$profiles_colours, c("#009E73", "#D55E00"))
  before <- get_results(named, "profiles")
  after <- get_results(swapped, "profiles")
  ordered <- function(table) table[order(table$profile, table$indicator), c("profile", "indicator", "mean")]
  expect_equal(ordered(after), ordered(before), ignore_attr = TRUE)
  # align_labels() to the fit itself is the identity, names included.
  expect_identical(align_labels(named, named)$labelling, named$labelling)
})

test_that("summary, diagnostics, three_step, predict and descriptives are named", {
  named <- label_profiles(label_fit_single, c("Low", "High"))
  expect_setequal(get_results(summary(named), "profiles")$profile, c("Low", "High"))
  quality <- diagnostics(named, plots = FALSE)
  classification <- get_results(quality, "classification")
  expect_setequal(classification$class[classification$level == "individuals"], c("Low", "High"))
  expect_setequal(get_classification(named)$class, c("Low", "High"))
  distal <- three_step(named, engagement_small, "forum_post")
  expect_setequal(distal$class, c("Low", "High"))
  expect_output(print(distal), "Low")
  expect_setequal(predict(named, engagement_small)$profile, c("Low", "High"))
  expect_setequal(descriptives(named, by = "profile")$profile, c("Low", "High"))
  printed <- capture.output(print(named))
  expect_true(any(grepl("profile_1 = Low, profile_2 = High", printed, fixed = TRUE)))
  expect_false(any(grepl("profile_[0-9]", grep("^Names", printed, value = TRUE, invert = TRUE))))
  inference <- parameter_inference(named)
  expect_false(any(grepl("profile_[0-9]", inference$outcome)))
  expect_true(any(inference$outcome == "Low"))
  # coef() keeps the numbered parameter names, and the values are the same.
  expect_identical(coef(named), coef(label_fit_single))
  expect_equal(inference$estimate, parameter_inference(label_fit_single)$estimate)
  expect_true(any(grepl("High", printed, fixed = TRUE)))
})

# Every family: its tables, its printing and its plots take a labelled fit, and
# its primary class table shows the names.
label_sweep <- function(fit, profiles = NULL, groups = NULL) {
  named <- fit
  if (!is.null(profiles)) named <- label_profiles(named, profiles)
  if (!is.null(groups)) named <- label_groups(named, groups)
  tables <- get_results(named, "all")
  numbered <- get_results(fit, "all")
  expect_identical(names(tables), names(numbered))
  expect_identical(lapply(tables, dim), lapply(numbered, dim))
  text <- unlist(lapply(tables, function(table) {
    unlist(lapply(table[vapply(table, is.character, logical(1))], unique), use.names = FALSE)
  }), use.names = FALSE)
  expect_true(all(c(profiles, groups) %in% text))
  # No numbered name of a labelled level is left in a class column.
  ids <- unlist(latents:::.latents_id_columns[c("profiles", "groups", "either")],
                use.names = FALSE)
  left <- unlist(lapply(tables, function(table) {
    unlist(lapply(table[intersect(ids, names(table))], function(column) {
      grep("^(profile|class|group_class)_[0-9]+$", as.character(column), value = TRUE)
    }), use.names = FALSE)
  }), use.names = FALSE)
  if (!is.null(profiles)) expect_length(grep("^(profile|class)_", left), 0L)
  if (!is.null(groups)) expect_length(grep("^group_class_", left), 0L)
  expect_output(print(named))
  expect_output(print(summary(named)))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_no_error(plots <- plot_all(named))
    expect_no_error(plot(named))
  }
  invisible(named)
}

test_that("profile and class fits at one and two levels", {
  label_sweep(label_fit_single, c("Low", "High"))
  label_sweep(label_fit_two_level, c("Low", "High"), c("Calm", "Busy"))
  set.seed(4)
  items <- as.data.frame(lapply(1:4, function(j) {
    factor(sample(c("no", "yes"), 200, replace = TRUE))
  }))
  names(items) <- paste0("item", 1:4)
  classes <- lca(items, names(items), n_classes = 2, n_starts = 2, seed = 1)
  label_sweep(classes, c("Rare", "Common"))
})

test_that("membership covariates and transitions", {
  with_covariate <- lpa(engagement_small, label_vars, n_profiles = 2,
                        profile_covariates = "previous_grade", n_starts = 2, seed = 1)
  named <- label_sweep(with_covariate, c("Low", "High"))
  coefficients <- get_results(named, "coefficients")
  expect_false(any(grepl("profile_[0-9]", coefficients$outcome)))
  moves <- lta(engagement_small, label_vars, "student", n_profiles = 2, time = "sequence",
               n_starts = 2, seed = 1)
  named_moves <- label_sweep(moves, c("Low", "High"))
  transitions <- get_results(named_moves, "transitions")
  expect_setequal(transitions$from, c("Low", "High"))
  expect_setequal(transitions$to, c("Low", "High"))
  skip_if_not_installed("tna")
  network <- get_tna(named_moves)
  expect_setequal(network$labels, c("Low", "High"))
})

test_that("mixture regression and growth mixture", {
  regression <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
                                   n_starts = 2, seed = 1)
  label_sweep(regression, c("Steep", "Flat"))
  growth <- mixture_regression(score ~ wave, growth_scores, n_classes = 2, id = "student",
                               class_level = "group", random = "wave",
                               random_covariance = "equal", n_starts = 2, seed = 1)
  label_sweep(growth, c("Rising", "Level"))
})

test_that("general transition fits, with a stayer class", {
  expect_no_error(suppressWarnings(
    moves <- lta(engagement_small, label_vars, "student", n_profiles = 2, time = "sequence",
                 mover_stayer = TRUE, n_starts = 2, seed = 1)))
  expect_s3_class(moves, "multilpa_lta")
  named <- label_sweep(moves, c("Low", "High"), c("Movers", "Stay put"))
  transitions <- get_results(named, "transitions")
  expect_setequal(transitions$group_class, c("Movers", "Stay put"))
  expect_true(all(transitions$from %in% c("Low", "High")))
  expect_setequal(get_results(named, "profiles")$profile, c("Low", "High"))
  expect_setequal(get_results(named, "posteriors")$profile, c("Low", "High"))
})

test_that("cross-level and additive families", {
  set.seed(5)
  type <- rep(1:2, each = 40L)
  profile_means <- rbind(c(-1.5, -1), c(1.5, 1))
  teams <- do.call(rbind, lapply(seq_along(type), function(j) {
    shares <- if (type[j] == 1L) c(0.8, 0.2) else c(0.25, 0.75)
    k <- sample(1:2, 6L, replace = TRUE, prob = shares)
    data.frame(team = sprintf("t%02d", j),
               y1 = stats::rnorm(6L, profile_means[k, 1L], 0.6),
               y2 = stats::rnorm(6L, profile_means[k, 2L], 0.6))
  }))
  cross <- suppressWarnings(multilpa(teams, c("y1", "y2"), "team", n_profiles = 2,
                                     n_group_classes = 2, family = "full_cross_level",
                                     seed = 1, n_starts = 1))
  named <- label_sweep(cross, c("Low", "High"), c("Calm", "Busy"))
  composition <- get_results(named, "composition")
  expect_setequal(composition$profile, c("Low", "High"))
  expect_setequal(composition$group_class, c("Calm", "Busy"))
  # The profile table holds profiles on individual rows and group classes on
  # group rows, in one column.
  profiles <- get_results(named, "profiles")
  expect_setequal(profiles$profile[profiles$level == "individual"], c("Low", "High"))
  expect_setequal(profiles$profile[profiles$level == "group"], c("Calm", "Busy"))

  ratings <- additive_draw(list(means = rbind(c(-1, 0.5), c(1.2, -0.7)),
                                between = rbind(c(0.3, 0.4), c(0.5, 0.2)),
                                within = c(0.8, 1.1), weights = c(0.45, 0.55)),
                           rep(c(2L, 3L, 5L, 6L), 15L), seed = 20260930)
  additive <- suppressWarnings(multilpa(ratings, c("y1", "y2"), "group", n_group_classes = 2,
                                        family = "additive", n_starts = 1, seed = 1))
  # An additive model has group classes only.
  expect_error(label_profiles(additive, c("a", "b")), class = "latents_bad_argument")
  # Sixty small groups support each class thinly, and every table says so.
  named_additive <- withCallingHandlers(
    label_sweep(additive, groups = c("Calm", "Busy")),
    latents_weak_class = function(w) invokeRestart("muffleWarning"))
  expect_setequal(get_results(named_additive, "group_classes")$group_class, c("Calm", "Busy"))
})
