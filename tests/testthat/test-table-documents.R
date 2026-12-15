# Result tables in a knitted document (R/latents-table.R, knit_print()).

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
  long <- .latents_table(data.frame(row = 1:25))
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
