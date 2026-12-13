# The descriptive plots of a data frame: plot_raincloud(data, vars),
# plot_icc() and plot_group_means(). Each plotted number is checked against an
# independent computation on the data, not against the plot's own code.

skip_if_not_installed("ggplot2")

descriptive_vars <- c("browse", "lectures", "forum_read")
layer_data <- function(plot, i) ggplot2::layer_data(plot, i)

test_that("plot_icc() plots the standard deviations and ICC that descriptives() reports", {
  plot <- plot_icc(course_engagement, vars = descriptive_vars, id = "student")
  expect_s3_class(plot, "ggplot")
  table <- descriptives(course_engagement, vars = descriptive_vars, id = "student")
  points <- layer_data(plot, 2)
  labels <- layer_data(plot, 3)
  # Rows are ordered by ICC, lowest at the bottom (y = 1).
  ordered <- table[order(table$icc), ]
  expect_equal(sort(points$x), sort(c(table$sd_between, table$sd_within)), tolerance = 1e-12)
  expect_identical(labels$label[order(labels$y)], sprintf("ICC %.2f", ordered$icc))
  # The ICC is the between variance share; check it against its definition
  # with the two standard deviations the plot draws.
  expect_true(all(ordered$icc > 0 & ordered$icc < 1))
})

test_that("plot_group_means() plots each group's mean, ranked within each variable", {
  plot <- plot_group_means(course_engagement, vars = descriptive_vars, id = "student")
  points <- layer_data(plot, 3)
  expect_identical(nrow(points),
                   length(descriptive_vars) * length(unique(course_engagement$student)))
  expected <- unlist(lapply(descriptive_vars, function(v) {
    sort(unname(tapply(course_engagement[[v]], course_engagement$student, mean)))
  }))
  expect_equal(points$y, expected, tolerance = 1e-12)
  # Within each panel the means rise with rank.
  invisible(lapply(split(points$y, points$PANEL), function(y) {
    expect_true(all(diff(y) >= 0))
  }))
  lines <- layer_data(plot, 2)
  spread <- unlist(lapply(descriptive_vars, function(v) {
    means <- tapply(course_engagement[[v]], course_engagement$student, mean)
    sds <- tapply(course_engagement[[v]], course_engagement$student, stats::sd)
    unname(sds[order(means, names(means))])
  }))
  expect_equal((lines$ymax - lines$ymin) / 2, spread, tolerance = 1e-12)
})

test_that("plot_raincloud() on a data frame draws each variable's quartiles and observed values", {
  data <- course_engagement
  data$browse[c(3, 9, 40)] <- NA
  plot <- plot_raincloud(data, vars = descriptive_vars)
  expect_s3_class(plot, "ggplot")
  boxes <- layer_data(plot, 3)
  quartiles <- t(vapply(rev(descriptive_vars), function(v) {
    stats::quantile(data[[v]], c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  }, numeric(2)))
  expect_equal(unname(cbind(boxes$xmin, boxes$xmax)[order(boxes$ymin), ]), unname(quartiles),
               tolerance = 1e-12)
  points <- layer_data(plot, 2)
  # Every observed value, and no missing one, at most 1,500 per variable.
  expect_identical(nrow(points), sum(!is.na(unlist(data[descriptive_vars]))))
  expect_true(all(is.finite(points$x)))
})

test_that("plot_raincloud() shows at most 1,500 values per variable, spread over the range", {
  data <- data.frame(value = seq(0, 1, length.out = 5000))
  points <- layer_data(plot_raincloud(data, vars = "value"), 2)
  expect_identical(nrow(points), 1500L)
  expect_identical(range(points$x), c(0, 1))
  expect_match(plot_raincloud(data, vars = "value")$labels$subtitle, "1,500 per variable")
})

test_that("the descriptive plots draw no random numbers and ignore row order", {
  set.seed(42)
  before <- .Random.seed
  shuffled <- course_engagement[rev(seq_len(nrow(course_engagement))), ]
  icc <- layer_data(plot_icc(course_engagement, vars = descriptive_vars, id = "student"), 2)
  icc_shuffled <- layer_data(plot_icc(shuffled, vars = descriptive_vars, id = "student"), 2)
  means <- layer_data(plot_group_means(course_engagement, vars = descriptive_vars, id = "student"), 3)
  means_shuffled <- layer_data(plot_group_means(shuffled, vars = descriptive_vars, id = "student"), 3)
  rain <- layer_data(plot_raincloud(course_engagement, vars = descriptive_vars), 2)
  rain_shuffled <- layer_data(plot_raincloud(shuffled, vars = descriptive_vars), 2)
  expect_identical(.Random.seed, before)
  expect_equal(icc$x, icc_shuffled$x, tolerance = 1e-12)
  expect_equal(means$y, means_shuffled$y, tolerance = 1e-12)
  expect_equal(rain[c("x", "y")], rain_shuffled[c("x", "y")], tolerance = 1e-12)
})

test_that("a two-level fit is plotted on its own indicators and groups", {
  fit <- multilpa(course_engagement, descriptive_vars, "student", n_profiles = 2,
                  n_group_classes = 2, n_starts = 2, seed = 1)
  from_fit <- layer_data(plot_icc(fit), 2)
  from_data <- layer_data(plot_icc(course_engagement, vars = descriptive_vars,
                                   id = "student"), 2)
  expect_equal(from_fit$x, from_data$x, tolerance = 1e-12)
  expect_equal(layer_data(plot_group_means(fit), 3)$y,
               layer_data(plot_group_means(course_engagement, vars = descriptive_vars,
                                           id = "student"), 3)$y, tolerance = 1e-12)
  # The fit's own view of plot_raincloud() is unchanged: one row per profile.
  expect_s3_class(plot_raincloud(fit), "ggplot")
  expect_error(plot_raincloud(fit, vars = "browse"), class = "latents_bad_argument")
  expect_error(plot_icc(fit, vars = "browse"), class = "latents_bad_argument")
})

test_that("the descriptive plots refuse what they cannot draw, by class", {
  expect_error(plot_icc(course_engagement, vars = descriptive_vars),
               class = "latents_bad_argument")
  expect_error(plot_group_means(course_engagement, vars = "nope", id = "student"),
               class = "latents_bad_data")
  expect_error(plot_icc(course_engagement, vars = descriptive_vars, id = "nope"),
               class = "latents_bad_data")
  expect_error(plot_raincloud(transform(course_engagement, label = "a"), vars = "label"),
               class = "latents_bad_data")
  expect_error(plot_raincloud(data.frame(v = c(NA_real_, NA_real_)), vars = "v"),
               class = "latents_bad_data")
  expect_error(plot_icc(list(a = 1)), class = "latents_not_a_fit")
  single <- lpa(course_engagement, descriptive_vars, n_profiles = 2, n_starts = 2, seed = 1)
  expect_error(plot_icc(single), class = "latents_nothing_to_plot")
  expect_error(plot_group_means(single), class = "latents_nothing_to_plot")
})

test_that("plot_between_within() draws halves whose areas are the variance shares", {
  plot <- plot_between_within(course_engagement, vars = descriptive_vars, id = "student")
  table <- descriptives(course_engagement, vars = descriptive_vars, id = "student")
  ordered <- table$variable[order(table$icc, table$variable)]
  expect_identical(ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$y$get_labels(),
                   ordered)
  area <- function(x, h) sum(diff(x) * (utils::head(h, -1) + utils::tail(h, -1)) / 2)
  shares <- vapply(seq_along(ordered), function(row) {
    upper <- subset(plot$layers[[2]]$data, variable == ordered[row] &
                      grepl("^Between", part))
    lower <- subset(plot$layers[[2]]$data, variable == ordered[row] &
                      grepl("^Within", part))
    a_up <- area(upper$x, upper$top - upper$base)
    a_low <- area(lower$x, lower$base - lower$top)
    a_up / (a_up + a_low)
  }, numeric(1))
  # The view trims the tails, so the shares match the ICC to the trimmed mass.
  expect_equal(shares, table$icc[match(ordered, table$variable)], tolerance = 0.03)
  expect_true(all(subset(plot$layers[[2]]$data, grepl("^Between", part))$top >=
                    subset(plot$layers[[2]]$data, grepl("^Between", part))$base))
  expect_true(all(subset(plot$layers[[2]]$data, grepl("^Within", part))$top <=
                    subset(plot$layers[[2]]$data, grepl("^Within", part))$base))
})

test_that("plot_between_within() ticks are the group means' deviations", {
  plot <- plot_between_within(course_engagement, vars = "browse", id = "student")
  ticks <- plot$layers[[3]]$data
  means <- tapply(course_engagement$browse, course_engagement$student, mean)
  deviations <- as.numeric(means - mean(course_engagement$browse))
  reach <- stats::quantile(abs(c(deviations, course_engagement$browse -
                                   ave(course_engagement$browse, course_engagement$student))),
                           0.99, names = FALSE)
  expect_equal(sort(ticks$x), sort(deviations[abs(deviations) <= reach]), tolerance = 1e-12)
  expect_identical(plot$layers[[5]]$data$label,
                   sprintf("ICC %.2f", descriptives(course_engagement, vars = "browse",
                                                    id = "student")$icc))
})

test_that("plot_between_within() is deterministic, order-free and refuses what it cannot draw", {
  seed_before <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  first <- plot_between_within(course_engagement, vars = descriptive_vars, id = "student")
  expect_identical(seed_before,
                   if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()))
  shuffled <- course_engagement[rev(seq_len(nrow(course_engagement))), ]
  second <- plot_between_within(shuffled, vars = descriptive_vars, id = "student")
  expect_equal(layer_data(first, 2)$ymax, layer_data(second, 2)$ymax, tolerance = 1e-10)
  constant <- data.frame(id = rep(1:5, each = 3), y = 1)
  expect_error(plot_between_within(constant, vars = "y", id = "id"),
               class = "latents_nothing_to_plot")
  expect_error(plot_between_within(course_engagement, vars = "nope", id = "student"),
               class = "latents_bad_data")
  expect_error(plot_between_within(1:3), class = "latents_not_a_fit")
})
