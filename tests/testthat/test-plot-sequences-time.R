# plot_sequences(time = ): ordering a fit made without `time` within each group.

local({
  data <- course_engagement
  vars <- c("browse", "lectures", "forum_read")
  fit_plain <- multilpa(data, vars, "student", n_profiles = 2, n_group_classes = 2,
                        n_starts = 2, seed = 1)
  fit_timed <- multilpa(data, vars, "student", n_profiles = 2, n_group_classes = 2,
                        n_starts = 2, seed = 1, time = "sequence")

  test_that("a fit made without time is refused without `time` and drawn with it", {
    skip_if_not_installed("ggplot2")
    expect_error(plot_sequences(fit_plain), class = "latents_no_time")
    expect_s3_class(plot_sequences(fit_plain, time = "sequence"), "ggplot")
  })

  test_that("positions are each group's rank of `time`, whatever its values", {
    stamped <- fit_plain
    # Calendar-like stamps unique to each row: a shared-occasion grid would
    # have one column per row, the within-group order has one per position.
    stamped$data$stamp <- 1e6 * stamped$data$student + 37 * stamped$data$sequence
    ordered <- .multilpa_order_within_groups(stamped, "stamp")
    expected <- unsplit(lapply(split(data$sequence, data$student), rank),
                        data$student)
    expect_identical(ordered$time_values, as.integer(expected))
    expect_lte(max(ordered$time_values), max(table(data$student)))
  })

  test_that("ordering by consecutive occasions draws the same cells as fitting with them", {
    skip_if_not_installed("ggplot2")
    from_plot <- ggplot2::layer_data(plot_sequences(fit_plain, time = "sequence"))
    from_fit <- ggplot2::layer_data(plot_sequences(fit_timed))
    expect_identical(from_plot[c("x", "y", "fill")], from_fit[c("x", "y", "fill")])
  })

  test_that("bad `time` values are refused by class", {
    expect_error(plot_sequences(fit_timed, time = "sequence"), class = "latents_bad_time")
    expect_error(plot_sequences(fit_plain, time = "no_such_column"), class = "latents_bad_time")
    repeated <- fit_plain
    repeated$data$sequence[2] <- repeated$data$sequence[1]
    expect_error(.multilpa_order_within_groups(repeated, "sequence"), class = "latents_bad_time")
    holed <- fit_plain
    holed$data$sequence[1] <- NA
    expect_error(.multilpa_order_within_groups(holed, "sequence"), class = "latents_bad_time")
  })

  test_that("a long grid labels about ten positions, a short one every position", {
    skip_if_not_installed("ggplot2")
    breaks_of <- function(plot) {
      breaks <- ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$x$breaks
      breaks[!is.na(breaks)]
    }
    expect_length(breaks_of(plot_sequences(fit_plain, time = "sequence")),
                  max(table(data$student)))
    blocks <- transform(data, block = rep(seq_len(20), length.out = nrow(data)),
                        row = seq_len(nrow(data)))
    fit_long <- multilpa(blocks, vars, "block", n_profiles = 2, n_group_classes = 2,
                         n_starts = 1, seed = 1)
    long_breaks <- breaks_of(plot_sequences(fit_long, time = "row"))
    expect_gt(max(table(blocks$block)), 40L)
    expect_lte(length(long_breaks), 12L)
    expect_gte(length(long_breaks), 5L)
  })
})
