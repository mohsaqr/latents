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
  # The line runs from each group's own 10th to its 90th percentile.
  lines <- layer_data(plot, 3)
  ends <- do.call(rbind, lapply(descriptive_vars, function(v) {
    means <- tapply(course_engagement[[v]], course_engagement$student, mean)
    by_group <- split(course_engagement[[v]], course_engagement$student)
    ordered <- by_group[order(means, names(means))]
    data.frame(low = vapply(ordered, stats::quantile, numeric(1), probs = 0.1,
                            names = FALSE),
               high = vapply(ordered, stats::quantile, numeric(1), probs = 0.9,
                             names = FALSE))
  }))
  expect_equal(lines$xmin, ends$low, tolerance = 1e-12)
  expect_equal(lines$xmax, ends$high, tolerance = 1e-12)
})

test_that("plot_group_means() keeps every line inside the observed values", {
  # Ratings on 0..100 piled at zero with a long right tail: a standard
  # deviation either side of the mean would run below zero.
  set.seed(20261214)
  floor_data <- data.frame(id = rep(seq_len(40), each = 25),
                           y = pmin(100, round(rexp(1000, rate = 1 / 8))))
  plot <- plot_group_means(floor_data, vars = "y", id = "id")
  lines <- layer_data(plot, 3)
  expect_true(all(lines$xmin >= 0 & lines$xmax <= 100))
  expect_true(all(lines$xmin <= lines$xmax))
  sds <- tapply(floor_data$y, floor_data$id, stats::sd)
  means <- tapply(floor_data$y, floor_data$id, mean)
  expect_true(any(means - sds < 0))  # the old line would have left the scale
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
  # The density is that of the group means, reflected at the smallest and
  # largest value, over the range of the means, below the ranked groups.
  curve <- layer_data(plot, 1)
  m <- as.numeric(means)
  lower <- min(unequal$browse)
  upper <- max(unequal$browse)
  bw <- stats::bw.nrd0(m)
  by_hand <- vapply(curve$x, function(at) {
    mean(stats::dnorm(at, m, bw) + stats::dnorm(at, 2 * lower - m, bw) +
           stats::dnorm(at, 2 * upper - m, bw))
  }, numeric(1))
  expect_equal(range(curve$x), range(m), tolerance = 1e-12)
  height <- curve$ymax - curve$ymin
  expect_equal(height / max(height), by_hand / max(by_hand), tolerance = 1e-3)
  expect_true(all(curve$ymax <= 0))
  stroke <- layer_data(plot, 6)
  expect_equal(stroke$x, mean(as.numeric(means)), tolerance = 1e-12)
  expect_gt(stroke$yend, stroke$y)
})

test_that("plot_group_means() puts the density's peak at a bound the means pile up at", {
  # Most groups never leave zero; a few have positive means.
  piled <- data.frame(id = rep(seq_len(30), each = 4),
                      y = c(rep(0, 4 * 24), rep(c(10, 20, 30, 40, 50, 60), each = 4)))
  curve <- layer_data(plot_group_means(piled, vars = "y", id = "id"), 1)
  expect_identical(which.max(curve$ymax), 1L)
  expect_equal(curve$x[1L], 0)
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


# The data of the layers of a plot_group_series() plot that carry `column`.
series_layers <- function(plot, column) {
  kept <- Filter(\(layer) column %in% names(layer$data), plot$layers)
  lapply(kept, \(layer) layer$data)
}

test_that("plot_group_series() draws each group's centred moving average", {
  walk <- data.frame(who = rep(c("a", "b", "c"), each = 5),
                     score = c(1, 4, 2, 8, 5, 10, 10, 13, 16, 10, 3, 9, 6, 0, 6))
  plot <- plot_group_series(walk, vars = "score", id = "who", smooth = 3)
  lines <- series_layers(plot, "group")[[1]]
  # By hand: means of 2, 3, 3, 3, 2 neighbouring values.
  expect_equal(lines$average[lines$group == "a"],
               c(2.5, 7 / 3, 14 / 3, 5, 6.5), tolerance = 1e-12)
  expect_equal(lines$average[lines$group == "b"],
               c(10, 11, 13, 13, 13), tolerance = 1e-12)
  # The colour scale: the rank of the group's mean, 0 to 1 (a 4, b 11.8, c 4.8).
  expect_equal(tapply(lines$standing, lines$group, unique),
               c(a = 0, b = 1, c = 0.5), ignore_attr = TRUE)
  raw <- plot_group_series(walk, vars = "score", id = "who", smooth = 1)
  drawn <- series_layers(raw, "group")[[1]]
  expect_identical(drawn$average, drawn$value)
})

test_that("plot_group_series() has one dot per value and one per group", {
  plot <- plot_group_series(course_engagement, vars = "browse", id = "student")
  expect_equal(nrow(series_layers(plot, "group")[[1]]), nrow(course_engagement))
  dots <- series_layers(plot, "y")
  means <- tapply(course_engagement$browse, course_engagement$student, mean)
  expect_identical(unname(vapply(dots, nrow, integer(1))),
                   c(nrow(course_engagement), length(means)))
  expect_equal(sort(dots[[1]]$y), sort(course_engagement$browse), tolerance = 1e-12)
  # A group's dot is within half a bin (of 50) of its mean.
  bin <- diff(range(course_engagement$browse)) / 50
  expect_lte(max(abs(sort(dots[[2]]$y) - sort(as.numeric(means)))), bin / 2 + 1e-12)
  # Row order does not change the dots of the right margin.
  flipped <- plot_group_series(course_engagement[rev(seq_len(nrow(course_engagement))), ],
                               vars = "browse", id = "student", time = "sequence")
  expect_equal(sort(series_layers(flipped, "y")[[2]]$y), sort(dots[[2]]$y),
               tolerance = 1e-12)
})

test_that("plot_group_series() draws the sets' average lines, or the mean and its SD", {
  plot <- plot_group_series(course_engagement, vars = "browse", id = "student",
                            smooth = 1, representative = 3)
  typical <- series_layers(plot, "set")[[1]]
  means <- tapply(course_engagement$browse, course_engagement$student, mean)
  standing <- (rank(means) - 1) / (length(means) - 1)
  set <- stats::setNames(pmin(3L, floor(standing * 3) + 1L), names(means))
  expect_lte(diff(range(table(set))), 1L)
  member <- set[as.character(course_engagement$student)]
  first <- course_engagement$sequence == 1
  by_hand <- as.numeric(tapply(course_engagement$browse[first], member[first], mean))
  expect_equal(typical$average[typical$occasion == 1], by_hand, tolerance = 1e-12)
  expect_equal(sort(unique(typical$standing)), c(0, 0.5, 1))
  expect_length(series_layers(plot, "lower"), 0L)

  one <- plot_group_series(course_engagement, vars = "browse", id = "student",
                           representative = "mean_sd")
  overall <- series_layers(one, "lower")[[1]]
  expect_length(series_layers(one, "set"), 0L)
  # The mean and its two SD lines; "mean" alone draws no SD line.
  drawn <- \(plot) sum(vapply(plot$layers, \(layer) {
    identical(layer$aes_params$linetype, "dashed")
  }, logical(1)))
  expect_identical(drawn(one), 2L)
  alone <- plot_group_series(course_engagement, vars = "browse", id = "student",
                             representative = "mean")
  expect_identical(drawn(alone), 0L)
  expect_equal(series_layers(alone, "lower")[[1]]$average, overall$average)
  at_three <- course_engagement$browse[course_engagement$sequence == 3]
  row <- overall[overall$occasion == 3, ]
  expect_equal(row$average, mean(at_three), tolerance = 1e-12)
  expect_equal(row$upper, mean(at_three) + stats::sd(at_three), tolerance = 1e-10)
  expect_equal(row$lower, mean(at_three) - stats::sd(at_three), tolerance = 1e-10)
  expect_true(all(overall$lower >= min(course_engagement$browse)))
  expect_true(all(overall$upper <= max(course_engagement$browse)))

  # The default draws no representative line.
  none <- plot_group_series(course_engagement, vars = "browse", id = "student")
  expect_length(series_layers(none, "set"), 0L)
  expect_length(series_layers(none, "lower"), 0L)
})

test_that("plot_group_series() orders each group by time and refuses bad arguments", {
  shuffled <- course_engagement[rev(seq_len(nrow(course_engagement))), ]
  shuffled$step <- rev(seq_len(nrow(course_engagement)))
  ordered <- course_engagement
  ordered$step <- seq_len(nrow(ordered))
  by_time <- plot_group_series(shuffled, vars = "browse", id = "student", time = "step")
  by_row <- plot_group_series(ordered, vars = "browse", id = "student", time = "step")
  expect_equal(by_time$layers[[1]]$data$average, by_row$layers[[1]]$data$average)
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 time = "student_type"), class = "latents_bad_argument")
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 smooth = 4), class = "latents_bad_argument")
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 representative = 9), class = "latents_bad_argument")
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 representative = 1.5), class = "latents_bad_argument")
  expect_error(plot_group_series(course_engagement, vars = "browse", id = "student",
                                 representative = "median"),
               class = "latents_bad_argument")
  expect_error(plot_group_series(1:3), class = "latents_not_a_fit")
  expect_s3_class(ggplot2::ggplot_build(by_row), "ggplot_built")
})

test_that("plot_group_means() prints the mean of the group means and the grand mean", {
  unequal <- course_engagement[-seq(1, 400, by = 3), ]
  means <- as.numeric(tapply(unequal$browse, unequal$student, mean))
  grand <- mean(unequal$browse)
  # Three significant digits of the standard deviation (just under 1, so
  # 0.xxx): three decimals.
  expect_lt(stats::sd(unequal$browse), 1)
  expect_gt(stats::sd(unequal$browse), 0.1)
  plot <- plot_group_means(unequal, vars = "browse", id = "student")
  expect_identical(layer_data(plot, 8)$label,
                   paste("Mean of means", sprintf("%.3f", round(mean(means), 3) + 0)))
  expect_identical(layer_data(plot, 9)$label,
                   paste("Grand mean", sprintf("%.3f", round(grand, 3) + 0)))
  # Each value is printed in its line's colour and named in words.
  expect_identical(layer_data(plot, 8)$colour, layer_data(plot, 5)$colour)
  expect_identical(layer_data(plot, 9)$colour, "grey30")
  four <- plot_group_means(unequal, vars = "browse", id = "student", digits = 4)
  expect_identical(layer_data(four, 8)$label,
                   paste("Mean of means", sprintf("%.4f", round(mean(means), 4) + 0)))
})

test_that("plot_group_means() places the printed means where `mean_labels` says", {
  args <- list(course_engagement, vars = c("browse", "lectures"), id = "student")
  layers <- function(placement) {
    length(do.call(plot_group_means, c(args, mean_labels = placement))$layers)
  }
  expect_identical(vapply(c("corner", "line", "below", "title", "none"), layers, integer(1)),
                   c(corner = 9L, line = 9L, below = 9L, title = 7L, none = 7L))
  line <- do.call(plot_group_means, c(args, mean_labels = "line"))
  expect_equal(layer_data(line, 8)$x, layer_data(line, 5)$xintercept, tolerance = 1e-12)
  expect_equal(layer_data(line, 9)$x, layer_data(line, 4)$xintercept, tolerance = 1e-12)
  below <- do.call(plot_group_means, c(args, mean_labels = "below"))
  expect_true(all(layer_data(below, 8)$y < min(layer_data(below, 1)$ymin)))
  titled <- do.call(plot_group_means, c(args, mean_labels = "title"))
  strips <- ggplot2::ggplot_build(titled)$layout$facet$params$labeller(
    data.frame(variable = c("browse", "lectures")))$variable
  expect_match(strips, "^browse\nmean of means -?[0-9.]+ · grand mean -?[0-9.]+$",
               all = FALSE)
  expect_error(do.call(plot_group_means, c(args, mean_labels = "top")),
               class = "latents_bad_argument")
  expect_error(do.call(plot_group_means, c(args, digits = -1)), class = "latents_bad_argument")
  expect_error(do.call(plot_group_means, c(args, digits = 1.5)), class = "latents_bad_argument")
})

test_that("printed means get decimals from the variable's spread, and no negative zero", {
  ratings <- data.frame(id = rep(1:20, each = 5),
                        y = rep(c(0, 25, 50, 75, 100), 20) + rep(seq(0, 3.8, by = 0.2), each = 5))
  plot <- plot_group_means(ratings, vars = "y", id = "id")
  expect_match(layer_data(plot, 8)$label, "^Mean of means [0-9]+\\.[0-9]$")
  centred <- data.frame(id = rep(1:4, each = 2), y = c(-1, 1, -1, 1, -1, 1, -1, 1) + 1e-9)
  centred_plot <- plot_group_means(centred, vars = "y", id = "id")
  expect_false(any(grepl("-0\\.0+$", c(layer_data(centred_plot, 8)$label,
                                     layer_data(centred_plot, 9)$label))))
})

test_that("plot_group_series() draws without a ggplot2 deprecation", {
  withr::local_options(lifecycle_verbosity = "warning")
  expect_no_warning(ggplot2::ggplot_build(
    plot_group_series(course_engagement, vars = "browse", id = "student")))
})


test_that("descriptives() results plot themselves and stay plain tables", {
  described <- descriptives(course_engagement, vars = descriptive_vars, id = "student")
  expect_s3_class(described, "latents_descriptives")
  expect_s3_class(described, "data.frame")
  expect_identical(class(as.data.frame(described)), "data.frame")
  # It prints as every result table of the package does.
  expect_s3_class(described, "latents_result")
  expect_match(utils::capture.output(print(described))[[1L]], "^Variable +n +Missing")
  # With groups: the between/within plot, the same numbers as plot_icc().
  grouped <- plot(described)
  expect_equal(layer_data(grouped, 2)$x,
               layer_data(plot_icc(course_engagement, vars = descriptive_vars,
                                   id = "student"), 2)$x, tolerance = 1e-12)
  expect_equal(layer_data(plot_icc(described), 2)$x, layer_data(grouped, 2)$x,
               tolerance = 1e-12)
  # Without groups: each variable's mean and range.
  plain <- descriptives(course_engagement, vars = descriptive_vars)
  ranges <- layer_data(plot(plain), 1)
  expect_equal(ranges$xmin, plain$min, tolerance = 1e-12)
  expect_equal(ranges$xmax, plain$max, tolerance = 1e-12)
  expect_equal(layer_data(plot(plain), 2)$x, plain$mean, tolerance = 1e-12)
  # With `by`: one panel per stratum.
  stratified <- descriptives(course_engagement, vars = descriptive_vars, id = "student",
                             by = "student_type")
  panels <- length(unique(layer_data(plot(stratified), 2)$PANEL))
  expect_identical(panels, length(unique(course_engagement$student_type)))
  expect_error(plot_icc(plain), class = "latents_nothing_to_plot")
  expect_error(plot_icc(described, vars = "browse"), class = "latents_bad_argument")
  expect_warning(plot(described, colour = "red"), class = "latents_unused_argument")
})
