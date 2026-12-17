# plot() of the tables of three_step() and r3step() (R/three-step-plot.R).

step_three_data <- function() {
  withr::with_seed(21, {
    truth <- sample(1:3, 450, TRUE)
    data.frame(g = rep(seq_len(45), each = 10),
               a = rnorm(450, c(-2, 0, 2)[truth]), b = rnorm(450, c(-2, 0, 2)[truth]),
               age = rnorm(450, c(0.6, 0, -0.6)[truth]), hours = rnorm(450),
               grade = rnorm(450, c(-1, 0, 1)[truth]),
               passed = factor(ifelse(runif(450) < c(0.2, 0.5, 0.8)[truth], "yes", "no")),
               site = rep(c("north", "south"), each = 225))
  })
}
example <- step_three_data()
fit <- multilpa(example, c("a", "b"), "g", n_profiles = 3, n_group_classes = 1,
                n_starts = 3, seed = 1)

# Every text drawn beside the panel, in all layers.
drawn_text <- function(plot) {
  unlist(lapply(plot$layers, function(layer) as.character(layer$geom_params$grob$label)))
}

test_that("r3step() draws its odds ratios and no intercept", {
  skip_if_not_installed("ggplot2")
  table <- r3step(fit, example, c("age", "hours"))
  drawing <- plot(table)
  expect_s3_class(drawing, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(drawing))
  slopes <- subset(as.data.frame(table), term != "(Intercept)")
  slopes <- slopes[order(slopes$term, slopes$outcome), ]
  expect_equal(drawing$data$estimate, exp(slopes$estimate))
  expect_equal(drawing$data$conf_low, exp(slopes$conf_low))
  expect_equal(drawing$data$conf_high, exp(slopes$conf_high))
  # Covariates are headings, the two non-reference classes their rows.
  expect_equal(drawing$data$position, c(5, 4, 2, 1))
  expect_true(all(c("age", "hours", "Profile 1", "Profile 2", "OR", "Adj. p", "95% CI") %in%
                    drawn_text(drawing)))
  expect_match(drawing$labels$caption, "against Profile 3", fixed = TRUE)
  # The panel is linear in the log odds, and its breaks are read as ratios.
  expect_equal(drawing$data$at, slopes$estimate)
  panel <- ggplot2::ggplot_build(drawing)$layout$panel_params[[1L]]$x
  expect_equal(exp(panel$get_breaks()), as.numeric(panel$get_labels()))
  # A ratio of 1 lies inside the axis, with room on both sides.
  limits <- .gg_forest_limits(drawing$data, 1, TRUE)
  expect_lt(limits[1L], 1)
  expect_gt(limits[2L], 1)
})

test_that("three_step() draws class means and their differences", {
  skip_if_not_installed("ggplot2")
  means <- three_step(fit, example, "grade")
  drawing <- plot(means)
  expect_equal(drawing$data$estimate, as.data.frame(means)$estimate)
  expect_equal(as.character(drawing$data$key), c("Profile 1", "Profile 2", "Profile 3"))
  # Means have no p-value, so no column for one.
  expect_false(any(c("p", "Adj. p") %in% drawn_text(drawing)))
  pairs <- three_step(fit, example, "grade", contrast = "pairs", ci_level = 0.9)
  drawing <- plot(pairs)
  expect_equal(drawing$data$p, as.data.frame(pairs)$p_adjusted)
  expect_true(all(c("Profile 2 - Profile 1", "90% CI") %in% drawn_text(drawing)))
  # Without a correction the raw p-values are drawn under "p".
  raw <- three_step(fit, example, "grade", contrast = "pairs", adjust = "none")
  expect_true("p" %in% drawn_text(plot(raw)))
  expect_equal(plot(raw)$data$p, as.data.frame(raw)$p_value)
})

test_that("a categorical outcome and known classes become headings", {
  skip_if_not_installed("ggplot2")
  shares <- plot(three_step(fit, example, "passed"))
  expect_true(all(c("no", "yes", "Prob.") %in% drawn_text(shares)))
  # One block per category: the classes stand next to each other within it.
  expect_equal(shares$data$heading, rep(c("no", "yes"), each = 3))
  known <- lpa(example, c("a", "b"), n_profiles = 2, known_class = "site", n_starts = 2, seed = 1)
  expect_true(all(c("All units", "north", "south") %in%
                    drawn_text(plot(three_step(known, example, "grade")))))
})

test_that("names and colours of a labelled fit are used", {
  skip_if_not_installed("ggplot2")
  named <- label_profiles(fit, c("Low", "Middle", "High"))
  drawing <- plot(r3step(named, example, "age"))
  expect_equal(as.character(drawing$data$key), c("Low", "Middle"))
  expect_match(drawing$labels$caption, "against High", fixed = TRUE)
  expect_true("High - Low" %in%
                drawn_text(plot(three_step(named, example, "grade", contrast = "pairs"))))
})

test_that("the tables keep their values and subset() keeps them drawable", {
  table <- r3step(fit, example, c("age", "hours"))
  expect_s3_class(table, "data.frame")
  plain <- as.data.frame(table)
  expect_identical(class(plain), "data.frame")
  expect_null(attr(plain, "step_three"))
  skip_if_not_installed("ggplot2")
  expect_equal(unique(plot(subset(table, term == "age"))$data$heading), "age")
})

test_that("a missing interval leaves the point, its cell blank", {
  skip_if_not_installed("ggplot2")
  table <- three_step(fit, example, "grade")
  table$conf_low[2L] <- table$conf_high[2L] <- NA_real_
  drawing <- plot(table)
  expect_equal(nrow(drawing$data), 3L)
  expect_match(drawing$labels$caption, "without an interval")
  expect_no_warning(ggplot2::ggplot_build(drawing))
})

test_that("tables without a plot say so", {
  skip_if_not_installed("ggplot2")
  expect_error(plot(three_step(fit, example, "grade", contrast = "overall")),
               class = "latents_nothing_to_plot")
  expect_error(plot(three_step(fit, example, "grade", covariates = "hours")),
               class = "latents_nothing_to_plot")
  expect_error(plot(subset(r3step(fit, example, "age"), term == "(Intercept)")),
               class = "latents_nothing_to_plot")
})

test_that("rows are highlighted by the p-value drawn beside them", {
  skip_if_not_installed("ggplot2")
  table <- r3step(fit, example, c("age", "hours"))
  drawing <- plot(table)
  expect_equal(drawing$data$highlight, drawing$data$p < 0.05)
  # The example has rows of both kinds, and only the others are hollow.
  expect_setequal(drawing$data$highlight, c(TRUE, FALSE))
  expect_equal(drawing$data$fill == "white", !drawing$data$highlight)
  expect_match(drawing$labels$caption, "adjusted p < .05", fixed = TRUE)
  # The level follows the interval's.
  strict <- r3step(fit, example, c("age", "hours"), ci_level = 0.99)
  expect_match(plot(strict)$labels$caption, "adjusted p < .01", fixed = TRUE)
  # The class differences share one colour, which fills the highlighted ones.
  pairs <- plot(three_step(fit, example, "grade", contrast = "pairs"))$data
  expect_true(any(pairs$highlight))
  expect_equal(pairs$fill, ifelse(pairs$highlight, "#0072B2", "white"))
  # Means are not tested, so none is marked or hollow.
  means <- plot(three_step(fit, example, "grade"))
  expect_true(all(is.na(means$data$highlight)))
  expect_false(any(means$data$fill == "white"))
})
