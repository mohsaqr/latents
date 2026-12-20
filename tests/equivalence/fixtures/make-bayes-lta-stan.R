# Writes fixtures/bayes-lta-stan.json, the Stan reference of test-bayes-lta.R,
# and the two datasets it was fitted to (tests/equivalence/data/
# bayes-lta-stan-{bin,gauss}.csv, one row per unit and occasion).
#
# The draws were made on 2026-12-10 with rstan 2.32.7 by the bayes-oracles kit
# (equivalence/bayes-oracles/r/run-stan.R, model stan/lta2.stan: a two-occasion
# latent transition model with the profiles summed out of the likelihood,
# sampled by NUTS; 4 chains of 1000 warm-up and 1500 kept iterations, seed
# 20261210, adapt_delta 0.99, no divergent transition). This script only
# summarises them; the draws, the model and the wide data are copied in
# equivalence/bayes-lta/stan/.
#
#   bin    lta_bin: 300 units, 3 binary items, 2 profiles. Priors: initial
#          Dirichlet(2, 2), transition rows Dirichlet(1, 1), probit thresholds
#          N(0, 1), a uniform prior on each response probability.
#   gauss  lta_gauss: 300 units, 2 normal indicators with variances shared by
#          the profiles. Priors: initial Dirichlet(2, 2), rows Dirichlet(1, 1),
#          means N(0, 100), variances inverse gamma(1, 2).
#
#   posterior  as in fixtures/bayes-lta-mplus.json; the Monte Carlo standard
#              errors are by batch means over 40 batches of 150 successive
#              draws (10 from each chain).
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-bayes-lta-stan.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
kit <- file.path("equivalence", "bayes-lta", "stan")
data_dir <- file.path("tests", "equivalence", "data")
cases <- data.frame(
  case = c("stan-bin", "stan-gauss"), run = c("ltabin-lta-k2-unit", "ltagauss-lta-k2-weak"),
  wide = c("lta_bin.csv", "lta_gauss.csv"), data = c("bayes-lta-stan-bin.csv", "bayes-lta-stan-gauss.csv"),
  n_profiles = 2L, class_prior = 2, transition_prior = 1, mean_prior = c(NA, "0, 100"),
  variance_prior = c(NA, "1, 2"), variance_model = c(NA, "equal"), stringsAsFactors = FALSE)

# One row per unit and occasion from the kit's wide file (item_t1, item_t2).
long_data <- function(wide) {
  columns <- grep("_t[12]$", names(wide), value = TRUE)
  items <- unique(sub("_t[12]$", "", columns))
  occasion <- \(t) stats::setNames(wide[sprintf("%s_t%d", items, t)], items)
  cbind(data.frame(id = rep(seq_len(nrow(wide)), times = 2L), time = rep(1:2, each = nrow(wide))),
        rbind(occasion(1L), occasion(2L)))
}
summarise <- function(values) {
  stopifnot("the draws divide into 40 batches" = length(values) %% 40L == 0L)
  batch <- rep(seq_len(40L), each = length(values) %/% 40L)
  statistics <- list(mean = mean, median = stats::median,
                     lower = \(x) stats::quantile(x, 0.025, names = FALSE),
                     upper = \(x) stats::quantile(x, 0.975, names = FALSE))
  estimate <- vapply(statistics, \(statistic) statistic(values), numeric(1))
  error <- vapply(statistics, \(statistic) stats::sd(tapply(values, batch, statistic)) / sqrt(40), numeric(1))
  c(estimate, stats::setNames(error, paste0(names(error), "_mcse")), sd = stats::sd(values))
}
read_case <- function(index) {
  case <- cases[index, ]
  utils::write.csv(long_data(utils::read.csv(file.path(kit, case$wide))), file.path(data_dir, case$data),
                   row.names = FALSE)
  stored <- readRDS(file.path(kit, paste0(case$run, ".rds")))
  stopifnot("no divergent transition" = stored$diagnostics$divergent == 0L,
            "chains follow one another" = !is.unsorted(stored$chain))
  draws <- stored$draws
  names_of <- colnames(draws)
  pattern <- "^([a-z]+)\\[([^],]+)(,([^]]+))?\\]$"
  stopifnot("every stored column is a named parameter" = all(grepl(pattern, names_of)))
  kind <- sub(pattern, "\\1", names_of)
  first <- sub(pattern, "\\2", names_of)
  second <- sub(pattern, "\\4", names_of)
  row <- \(parameter, class, to, indicator, category, values) {
    cbind(data.frame(case = case$case, parameter = parameter, class = class, to = to, indicator = indicator,
                     category = category, stringsAsFactors = FALSE), t(summarise(values)))
  }
  # The model's transformed parameter `prob` is Phi(-theta) whatever the
  # indicators; for normal indicators it is not a parameter of the model.
  read <- which(!(kind == "prob" & grepl("^y", second)))
  rows <- unlist(lapply(read, \(column) {
    values <- draws[, column]
    switch(kind[column],
      initial = list(row("initial", as.integer(first[column]), NA_integer_, NA_character_, NA_character_, values)),
      trans = list(row("transition", as.integer(first[column]), as.integer(second[column]), NA_character_,
                       NA_character_, values)),
      # The stored probability is that of the data value 1.
      prob = list(row("response_probability", as.integer(first[column]), NA_integer_, second[column], "1", values),
                  row("response_probability", as.integer(first[column]), NA_integer_, second[column], "0",
                      1 - values)),
      mean = list(row("mean", as.integer(first[column]), NA_integer_, second[column], NA_character_, values)),
      var = list(row("variance", NA_integer_, NA_integer_, first[column], NA_character_, values)),
      stop("a stored parameter of a kind this script does not read: ", names_of[column]))
  }), recursive = FALSE)
  list(posterior = do.call(rbind, rows), rstan = stored$diagnostics$rstan, ran_at = stored$diagnostics$ran_at,
       draws = nrow(draws))
}
results <- lapply(seq_len(nrow(cases)), read_case)
posterior <- do.call(rbind, lapply(results, `[[`, "posterior"))
rownames(posterior) <- NULL
version <- unique(vapply(results, `[[`, character(1), "rstan"))
stopifnot("one rstan version" = length(version) == 1L)
cases$draws <- sprintf("4 chains of %d kept draws", vapply(results, `[[`, integer(1), "draws") %/% 4L)
targets <- file.path(data_dir, cases$data)
content <- list(
  posterior = posterior, cases = cases,
  provenance = list(
    program = "Stan", version = version,
    generated_by = "tests/equivalence/fixtures/make-bayes-lta-stan.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target, sha256 = unname(tools::sha256sum(target)))),
    source = paste("rstan", version, "NUTS draws of the bayes-oracles kit, sampled",
                   paste(vapply(results, `[[`, character(1), "ran_at"), collapse = " and "),
                   "(model lta2.stan: a two-occasion latent transition model with the profiles summed out;",
                   "4 chains of 1000 warm-up and 1500 kept iterations, seed 20261210, adapt_delta 0.99);",
                   "summaries and batch-means Monte Carlo errors computed by the generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "bayes-lta-stan.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
