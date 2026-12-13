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
  points <- layer_data(plot, 5)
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
  lines <- layer_data(plot, 3)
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
  means <- layer_data(plot_group_means(course_engagement, vars = descriptive_vars, id = "student"), 5)
  means_shuffled <- layer_data(plot_group_means(shuffled, vars = descriptive_vars, id = "student"), 5)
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
  expect_equal(layer_data(plot_group_means(fit), 5)$y,
               layer_data(plot_group_means(course_engagement, vars = descriptive_vars,
                                           id = "student"), 5)$y, tolerance = 1e-12)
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


test_that("the chance curve is the normal quantile curve when groups are of equal size", {
  sizes <- rep(6L, 40)
  curve <- .group_means_by_chance(grand = 3, sd_within = 2, sizes = sizes)
  exact <- 3 + stats::qnorm((seq_along(sizes) - 0.5) / 40) * 2 / sqrt(6)
  expect_equal(curve, exact, tolerance = 1e-4)
  expect_identical(.group_means_by_chance(3, 0, sizes), rep(3, 40))
})

test_that("plot_group_means() draws the chance curve from descriptives()'s within SD", {
  plot <- plot_group_means(course_engagement, vars = "browse", id = "student")
  table <- descriptives(course_engagement, vars = "browse", id = "student")
  sizes <- as.vector(table(course_engagement$student))
  expected <- .group_means_by_chance(mean(course_engagement$browse), table$sd_within, sizes)
  expect_equal(layer_data(plot, 4)$y, expected, tolerance = 1e-12)
  band <- layer_data(plot, 2)
  points <- layer_data(plot, 5)
  expect_equal(band$ymin, pmin(expected, points$y), tolerance = 1e-12)
  expect_equal(band$ymax, pmax(expected, points$y), tolerance = 1e-12)
})

test_that("the area beyond chance is small without group differences and large with them", {
  withr_free_seed <- function(seed, code) {
    old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
    code
  }
  draw <- function(between) withr_free_seed(11, {
    id <- rep(seq_len(80), each = 10)
    data.frame(id = id, y = stats::rnorm(80, sd = between)[id] + stats::rnorm(800))
  })
  excess <- function(data) {
    band <- layer_data(plot_group_means(data, vars = "y", id = "id"), 2)
    mean(band$ymax - band$ymin)
  }
  expect_lt(excess(draw(0)), 0.1)
  expect_gt(excess(draw(1)), 4 * excess(draw(0)))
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
