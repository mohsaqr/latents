# Result tables at the console, in a knitted document and as a page
# (R/latents-table.R).

skip_if_not_installed("knitr")

document_table <- function() {
  .latents_table(
    data.frame(class = c("High", "Low & mid"), estimate = c(-0.192, 0.0157),
               conf_low = c(-0.277, -0.218), conf_high = c(-0.107, 0.250),
               p_value = c(8.8e-6, 0.895)),
    0.95, "Differences",
    list(.latents_column("Class", "class", "integer"),
         .latents_column("Difference", "estimate"),
         .latents_column("95% CI", c("conf_low", "conf_high"), "ci", "estimate"),
         .latents_column("p", "p_value", "p")))
}

knitted <- function(x, to) {
  old <- knitr::opts_knit$get("rmarkdown.pandoc.to")
  on.exit(knitr::opts_knit$set(rmarkdown.pandoc.to = old), add = TRUE)
  knitr::opts_knit$set(rmarkdown.pandoc.to = to)
  as.character(knitr::knit_print(x))
}

test_that("an HTML document gets a ruled table with the printed table's values", {
  html <- knitted(document_table(), "html")
  expect_match(html, "class=\"latents-table\"", fixed = TRUE)
  expect_match(html, "Differences", fixed = TRUE)
  expect_match(html, "−0.192", fixed = TRUE)
  expect_match(html, "[−0.277, −0.107]", fixed = TRUE)
  expect_match(html, "[−0.218, 0.250]", fixed = TRUE)
  # Escaped, not read as a tag or an entity.
  expect_match(html, "&lt;.001", fixed = TRUE)
  expect_match(html, "Low &amp; mid", fixed = TRUE)
})

test_that("other documents get a booktabs or a Markdown table", {
  expect_match(knitted(document_table(), "latex"), "\\toprule", fixed = TRUE)
  word <- knitted(document_table(), "docx")
  expect_match(word, "|Class", fixed = TRUE)
  expect_false(grepl("<table|<style", word))
})

test_that("marks, a one-row card, long and empty tables are set", {
  marked <- document_table()
  attr(marked, "marks") <- c("", "  boundary: no interval")
  expect_match(knitted(marked, "html"), "boundary: no interval", fixed = TRUE)
  card <- .latents_table(data.frame(bic = 10.5, groups = NA_real_), NULL, "Model fit",
                         list(.latents_column("BIC", "bic"), .latents_column("Groups", "groups")))
  attr(card, "card") <- TRUE
  html <- knitted(card, "html")
  expect_match(html, "10.50", fixed = TRUE)
  expect_false(grepl("<thead>|Groups", html))
  long <- .latents_table(data.frame(row = 1:105))
  expect_match(knitted(long, "html"), "5 more rows", fixed = TRUE)
  expect_no_error(utils::capture.output(knitted(long[0L, , drop = FALSE], "html")))
})

test_that("a document chunk uses the method, and print() stays the console table", {
  source <- withr::local_tempfile(fileext = ".Rmd")
  target <- withr::local_tempfile(fileext = ".md")
  writeLines(c("```{r, echo=FALSE}", "x", "```", "", "```{r, echo=FALSE}", "print(x)", "```"),
             source)
  knitr::knit(source, target, quiet = TRUE,
              envir = list2env(list(x = document_table()), parent = globalenv()))
  lines <- readLines(target)
  expect_true(any(grepl("^\\|Class", lines)))
  expect_true(any(grepl("^## +Class", lines)))
})

test_that("a plain result table is a data frame that a document sets as a table", {
  fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2, n_starts = 2, seed = 1)
  inference <- parameter_inference(fit)
  expect_s3_class(inference, c("latents_result", "data.frame"), exact = TRUE)
  # `digits` and as.data.frame() give the data frame's own print.
  expect_s3_class(as.data.frame(inference), "data.frame", exact = TRUE)
  expect_identical(utils::capture.output(print(inference, digits = 5)),
                   utils::capture.output(print(as.data.frame(inference), digits = 5)))
  html <- knitted(inference, "html")
  expect_match(html, "class=\"latents-table\"", fixed = TRUE)
  expect_match(html, "Profile 1", fixed = TRUE)
  expect_match(html, ">SE<", fixed = TRUE)
  expect_false(grepl("conf_low|p_value|standard_error", html))
  # The first rows are still such a table; the tables of a list are each one.
  expect_s3_class(utils::head(get_results(fit), 2L), "latents_result")
  expect_true(all(vapply(get_results(fit, "all"), inherits, logical(1), "data.frame")))
  expect_s3_class(descriptives(faithful), "latents_result")
})

test_that("headers are readable and empty columns are left out", {
  expect_identical(.latents_headers(c("p_value", "n_profiles", "bic_groups", "indicator")),
                   c("p", "Profiles", "BIC groups", "Indicator"))
  table <- .latents_result(data.frame(outcome = "profile_1", estimate = 0.5, note = NA,
                                      conf_low = 0.25, conf_high = 0.75))
  pieces <- .latents_document_cells(table)
  expect_identical(unname(pieces$labels), c("Outcome", "Estimate", "CI"))
  expect_identical(pieces$cells[[3L]], "[0.250, 0.750]")
})

test_that("an enumeration grid is set as its table of candidates", {
  grid <- enumerate_lpa(faithful, c("eruptions", "waiting"), n_profiles = 1:2,
                        n_starts = 2, seed = 1)
  html <- knitted(grid, "html")
  expect_match(html, "class=\"latents-table\"", fixed = TRUE)
  expect_match(html, "Log likelihood", fixed = TRUE)
  checks <- .latents_document_cells(get_checks(get_candidate(grid, 2, model = "VVV")))
  expect_identical(sum(checks$labels == "Value"), 1L)
  expect_false("Display" %in% checks$labels)
})

test_that("a plain result table prints readably and within the console", {
  fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2, n_starts = 2, seed = 1)
  inference <- parameter_inference(fit)
  withr::local_options(width = 80)
  lines <- utils::capture.output(print(inference))
  expect_lte(max(nchar(lines)), 80L)
  expect_match(lines[[1L]], "Outcome +Term +Parameter +Estimate +95% CI")
  expect_false(any(grepl("conf_low|e-[0-9][0-9]", lines)))
  expect_true(any(grepl("95% CI", lines, fixed = TRUE)))
  # Every column is drawn once beside the repeated leading ones.
  blocks <- .latents_column_blocks(c(10L, 10L, 30L, 30L, 30L), c(FALSE, FALSE, TRUE, TRUE, TRUE),
                                   60L)
  expect_identical(blocks, list(c(1L, 2L, 3L), c(1L, 2L, 4L), c(1L, 2L, 5L)))
  expect_identical(.latents_column_blocks(c(5L, 5L), c(TRUE, TRUE), 80L), list(1:2))
})

test_that("print(html = TRUE) writes the table as a page", {
  fit <- lpa(faithful, c("eruptions", "waiting"), n_profiles = 2, n_starts = 2, seed = 1)
  expect_message(print(get_results(fit), html = TRUE), "latents-table-.*html")
  page <- .latents_html(.latents_document_cells(get_results(fit)), "A & B")
  expect_match(page, "<caption>A &amp; B</caption>", fixed = TRUE)
  expect_match(page, "eruptions", fixed = TRUE)
  expect_message(print(document_table(), html = TRUE), "Table written to")
})

test_that("the caller's data stay plain, and as.data.frame() is plain for a fit", {
  data <- data.frame(y = c(seq(-3, -1, length.out = 20), seq(1, 3, length.out = 20)))
  fit <- lpa(data, "y", n_profiles = 2, n_starts = 2, seed = 1)
  plain <- function(table) identical(class(table), "data.frame")
  expect_identical(get_results(fit, "data"), data)
  expect_true(plain(get_results(fit, "assignments")))
  # A summary stores its tables and serves them the same way.
  stored <- get_results(summary(fit), "all")
  expect_true(plain(stored$data))
  expect_true(plain(stored$assignments))
  expect_s3_class(stored$profiles, "latents_result")
  moves <- suppressWarnings(lta(engagement_small, c("browse", "lectures"), "student",
                                n_profiles = 2, time = "sequence", n_starts = 1, seed = 1))
  expect_true(plain(as.data.frame(moves)))
  # A value that is not finite is printed, not an error.
  table <- .latents_result(data.frame(indicator = c("a", "b"), odds_ratio = c(2, Inf)))
  expect_output(print(table), "Inf")
})

test_that("a split table keeps the class of each row, and one wide row is a card", {
  withr::local_options(width = 60)
  table <- .latents_result(data.frame(
    level = "individuals", class = 1:2, proportion_modal = c(0.4, 0.6),
    estimated_proportion = c(0.41, 0.59), average_posterior = c(0.9, 0.95),
    odds_correct_classification = c(12.5, 14.5)))
  lines <- utils::capture.output(print(table))
  headers <- grep("^Level", lines, value = TRUE)
  expect_gt(length(headers), 1L)
  expect_true(all(grepl("^Level +Class ", headers)))
  one <- utils::capture.output(print(utils::head(table, 1L)))
  expect_match(one, "^Average posterior +0.9", all = FALSE)
  expect_identical(.latents_headers("sabic_groups"), "SABIC groups")
})
