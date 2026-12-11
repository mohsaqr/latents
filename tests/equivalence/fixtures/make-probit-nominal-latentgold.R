# Writes fixtures/probit-nominal-latentgold.json, the stored reference of the
# Latent GOLD comparisons in test-probit-nominal-regression.R, from the Latent
# GOLD 6.1 listings of equivalence/latentgold-probit-nominal (make-kit.R
# builds q1-q4 from the data of Mplus case 16, tests/equivalence/data/
# probit-nominal.dat; run-kit.sh runs them under Wine into returned/).
#
#   fit         model, log likelihood, number of parameters, as printed
#   parameters  model, Latent GOLD class, category, term, estimate and
#               standard error as printed (four decimals), in latents'
#               parameterization: a `probit` intercept o(c) models
#               P(o >= c), so it is minus latents' threshold below c (the
#               file's codes are latents' categories plus one); a binary
#               probit's u(1) is latents' intercept; nominal contrasts with
#               `coding=first` are latents' against the first category
#               (codes 2 and 3 are b and c), the reference rows (0, no
#               error) left out; a term without `| Cluster` is "common"
#   logits      model, the Cluster(2) <- 1 logit and its standard error
#
# Run from the package root, after make-kit.R and run-kit.sh:
#   Rscript tests/equivalence/fixtures/make-probit-nominal-latentgold.R

base <- file.path("equivalence", "latentgold-probit-nominal")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the Latent GOLD listings are present" =
            all(file.exists(file.path(base, "returned", sprintf("q%d.lst", 1:4)))))
models <- c(q1 = "ordprobit", q2 = "binprobit", q3 = "nominal", q4 = "nominaltraj")

listing <- function(name) {
  iconv(readLines(file.path(base, "returned", paste0(name, ".lst")), warn = FALSE), "latin1", "UTF-8")
}
grab <- function(lines, label) as.numeric(strsplit(grep(label, lines, value = TRUE)[1L], "\t")[[1L]][2L])

# The rows `<outcome>(<code>) <- <term> [| Cluster(<k>)]` of the parameter
# table, with their estimate and standard error.
regression_rows <- function(lines) {
  start <- grep("^Regression Parameters", lines)
  stopifnot("one parameter table" = length(start) == 1L)
  fields <- strsplit(lines[seq(start + 1L, length(lines))], "\t")
  # An estimated row has numbers in both columns; a reference row has "." as its error.
  number <- "^-?[0-9]+([.][0-9]+)?(e-?[0-9]+)?$"
  rows <- Filter(\(f) length(f) >= 7L && identical(f[[2L]], "<-") && !startsWith(f[[1L]], "Cluster") &&
                   grepl(number, f[[6L]]) && grepl(number, f[[7L]]),
                 fields)
  data.frame(outcome = vapply(rows, `[[`, "", 1L), term = trimws(vapply(rows, `[[`, "", 3L)),
             cluster = vapply(rows, `[[`, "", 5L),
             estimate = vapply(rows, \(f) as.numeric(f[[6L]]), numeric(1)),
             se = vapply(rows, \(f) as.numeric(f[[7L]]), numeric(1)))
}

parameters <- do.call(rbind, lapply(names(models), \(name) {
  model <- models[[name]]
  rows <- regression_rows(listing(name))
  code <- as.integer(sub("^.*\\(([0-9]+)\\)$", "\\1", ifelse(grepl("\\(", rows$outcome), rows$outcome, "(0)")))
  class <- ifelse(nzchar(rows$cluster), sub("^Cluster\\(([0-9]+)\\)$", "\\1", rows$cluster), "common")
  intercept <- rows$term == "1"
  if (model == "ordprobit") {
    term <- ifelse(intercept, sprintf("threshold:%d|%d", code - 2L, code - 1L), rows$term)
    estimate <- ifelse(intercept, -rows$estimate, rows$estimate)
    category <- ""
  } else if (model == "binprobit") {
    term <- ifelse(intercept, "(Intercept)", rows$term)
    estimate <- rows$estimate
    category <- ""
  } else {
    term <- ifelse(intercept, "(Intercept)", rows$term)
    estimate <- rows$estimate
    category <- c("a", "b", "c")[code]
  }
  data.frame(model = model, lg_class = class, category = category, term = term,
             estimate = estimate, se = rows$se)
}))
fit <- do.call(rbind, lapply(names(models), \(name) {
  lines <- listing(name)
  data.frame(model = models[[name]], log_likelihood = grab(lines, "^Log-likelihood \\(LL\\)"),
             n_parameters = grab(lines, "^Number of parameters"))
}))
logits <- do.call(rbind, lapply(names(models), \(name) {
  row <- strsplit(grep("^Cluster\\(2\\)\t<-\t1", listing(name), value = TRUE)[[1L]], "\t")[[1L]]
  data.frame(model = models[[name]], estimate = as.numeric(row[[6L]]), se = as.numeric(row[[7L]]))
}))
stopifnot("every model has its parameters" = setequal(unique(parameters$model), models),
          "no reference row is left" = all(parameters$category != "a"))

data_file <- file.path("tests", "equivalence", "data", "probit-nominal.dat")
content <- list(
  fit = fit, parameters = parameters, logits = logits,
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-probit-nominal-latentgold.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = list(list(path = data_file, sha256 = unname(tools::sha256sum(data_file)))),
    source = paste("equivalence/latentgold-probit-nominal q1-q4, Latent GOLD 6.1 Syntax under Wine,",
                   "bayes constants 0, tolerance 1e-12, 50 start sets, maxthreads 1,",
                   "parameters=first standarderrors: returned/q<k>.lst")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "probit-nominal-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
