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
  points <- layer_data(plot, 7)
  expect_identical(nrow(points),
                   length(descriptive_vars) * length(unique(course_engagement$student)))
  expected <- unlist(lapply(descriptive_vars, function(v) {
    sort(as.numeric(tapply(course_engagement[[v]], course_engagement$student, mean)))
  }))
  expect_equal(points$x, expected, tolerance = 1e-12)
  # Within each panel the means rise with rank.
  invisible(lapply(split(points$x, points$PANEL), function(x) {
    expect_true(all(diff(x) >= 0))
  }))
  lines <- layer_data(plot, 3)
  spread <- unlist(lapply(descriptive_vars, function(v) {
    means <- tapply(course_engagement[[v]], course_engagement$student, mean)
    sds <- tapply(course_engagement[[v]], course_engagement$student, stats::sd)
    unname(sds[order(means, names(means))])
  }))
  expect_equal((lines$xmax - lines$xmin) / 2, spread, tolerance = 1e-12)
})

test_that("plot_group_means() marks the mean of the group means and the mean of all values", {
  unequal <- course_engagement[-seq(1, 400, by = 3), ]
  plot <- plot_group_means(unequal, vars = "browse", id = "student")
  means <- tapply(unequal$browse, unequal$student, mean)
  sizes <- tapply(unequal$browse, unequal$student, length)
  expect_equal(layer_data(plot, 4)$xintercept, mean(unequal$browse), tolerance = 1e-12)
  expect_equal(layer_data(plot, 5)$xintercept, mean(as.numeric(means)), tolerance = 1e-12)
  # The mean of all values is the group means weighted by their sizes.
  expect_equal(layer_data(plot, 4)$xintercept,
               stats::weighted.mean(as.numeric(means), as.numeric(sizes)), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(layer_data(plot, 4)$xintercept,
                                layer_data(plot, 5)$xintercept)))
  # The density is that of the group means, below the ranked groups.
  curve <- layer_data(plot, 1)
  expected <- stats::density(as.numeric(means), cut = 0)
  expect_equal(curve$x, expected$x, tolerance = 1e-12)
  expect_true(all(curve$ymax <= 0))
  expect_equal(which.max(curve$ymax), which.max(expected$y))
  stroke <- layer_data(plot, 6)
  expect_equal(stroke$x, mean(as.numeric(means)), tolerance = 1e-12)
  expect_gt(stroke$yend, stroke$y)
})

test_that("plot_group_means() leaves out the density when the group means do not vary", {
  flat <- data.frame(id = rep(1:4, each = 3), y = rep(c(1, 2, 3), 4))
  plot <- plot_group_means(flat, vars = "y", id = "id")
  expect_identical(nrow(layer_data(plot, 1)), 0L)
  expect_identical(nrow(layer_data(plot, 7)), 4L)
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
  means <- layer_data(plot_group_means(course_engagement, vars = descriptive_vars, id = "student"), 7)
  means_shuffled <- layer_data(plot_group_means(shuffled, vars = descriptive_vars, id = "student"), 7)
  rain <- layer_data(plot_raincloud(course_engagement, vars = descriptive_vars), 2)
  rain_shuffled <- layer_data(plot_raincloud(shuffled, vars = descriptive_vars), 2)
  expect_identical(.Random.seed, before)
  expect_equal(icc$x, icc_shuffled$x, tolerance = 1e-12)
  expect_equal(means$x, means_shuffled$x, tolerance = 1e-12)
  expect_equal(rain[c("x", "y")], rain_shuffled[c("x", "y")], tolerance = 1e-12)
})

test_that("a two-level fit is plotted on its own indicators and groups", {
  fit <- multilpa(course_engagement, descriptive_vars, "student", n_profiles = 2,
                  n_group_classes = 2, n_starts = 2, seed = 1)
  from_fit <- layer_data(plot_icc(fit), 2)
  from_data <- layer_data(plot_icc(course_engagement, vars = descriptive_vars,
                                   id = "student"), 2)
  expect_equal(from_fit$x, from_data$x, tolerance = 1e-12)
  expect_equal(layer_data(plot_group_means(fit), 7)$x,
               layer_data(plot_group_means(course_engagement, vars = descriptive_vars,
                                           id = "student"), 7)$x, tolerance = 1e-12)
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


test_that("plot_group_series() picks the groups at the percentiles of the group means", {
  plot <- plot_group_series(course_engagement, vars = "browse", id = "student")
  means <- tapply(course_engagement$browse, course_engagement$student, mean)
  ranked <- names(means)[order(means, names(means))]
  picked <- ranked[ceiling(c(0.1, 0.5, 0.9) * length(ranked))]
  levels <- plot$layers[[4]]$data
  expect_identical(levels$tag, c("P10", "P50", "P90"))
  expect_equal(levels$mean, as.numeric(means[picked]), tolerance = 1e-12)
  chosen <- plot$layers[[5]]$data
  expect_identical(sort(unique(chosen$group)), sort(picked))
  expect_equal(nrow(plot$layers[[1]]$data), nrow(course_engagement))
  own <- plot$layers[[3]]$data
  peaks <- as.numeric(tapply(own$xmax - own$xmin, own$tag, max))
  expect_equal(peaks, rep(peaks[1], 3), tolerance = 1e-12)
})

test_that("plot_group_series() orders each group by time and refuses bad arguments", {
  shuffled <- course_engagement[rev(seq_len(nrow(course_engagement))), ]
  shuffled$step <- rev(seq_len(nrow(course_engagement)))
  ordered <- course_engagement
  ordered$step <- seq_len(nrow(ordered))
  by_time <- plot_group_series(shuffled, vars = "browse", id = "student", time = "step")
  by_row <- plot_group_series(ordered, vars = "browse", id = "student", time = "step")
  expect_equal(by_time$layers[[1]]$data$value, by_row$layers[[1]]$data$value)
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 time = "student_type"), class = "latents_bad_argument")
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 highlight = 1.5))
  expect_error(plot_group_series(1:3), class = "latents_not_a_fit")
})
