# Writes fixtures/step-three-regression.json, the stored references of
# test-step-three-regression.R, from the runs of the kit
# equivalence/step-three-regression/ (ledger rows STEP-06, STEP-07), and
# copies the kit's data to tests/equivalence/data/step-three-regression-<case>.csv.
#
#   Mplus 9.1.1 Demo   manual three-step: BCH as TRAINING = w1-wK (BCH) with
#                      latents' BCH weights, ESTIMATOR = MLR; ML with the
#                      modal class as a NOMINAL indicator whose logits are
#                      fixed at latents' classification errors, `c ON x` and
#                      `%c#k% y ON x`, ESTIMATOR = ML (INFORMATION = OBSERVED)
#                      and MLR. Estimates and standard errors from SAVEDATA
#                      RESULTS (eight significant digits) where the printed
#                      pair matches one saved pair, the printed three
#                      decimals otherwise.
#   Latent GOLD 6.1    Step3 syntax on latents' posteriors (`posterior =`),
#                      `step3 modal bch` and `step3 modal ml simultaneous`
#                      with `Cluster <- 1 + x` and `y <- 1 | Cluster +
#                      x | Cluster`, model-based and robust standard errors,
#                      four decimals.
#
# Run from the package root after the kit's run-kit.sh:
#   Rscript tests/equivalence/fixtures/make-step-three-regression.R
kit <- file.path("equivalence", "step-three-regression")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit has been run" = dir.exists(file.path(kit, "returned")))
pkgload::load_all(".", quiet = TRUE)
source(file.path(kit, "common.R"))
source(file.path(kit, "parse.R"))
analyses <- utils::read.csv(file.path(kit, "kit", "analyses.csv"), stringsAsFactors = FALSE)
data_dir <- file.path("tests", "equivalence", "data")
data_files <- vapply(step3_cases, function(case) {
  path <- file.path(data_dir, sprintf("step-three-regression-%s.csv", case))
  utils::write.csv(step3_case(case)$data, path, row.names = FALSE)
  path
}, character(1))
inputs <- unname(lapply(data_files, function(path) {
  list(path = path, sha256 = unname(tools::sha256sum(path)))
}))

term_of <- function(text, outcome) {
  text <- tolower(text)
  ifelse(text %in% c("1", tolower(outcome)), "(Intercept)", text)
}

mplus_rows <- function(row, method, estimator) {
  name <- sprintf("%s_%s_%s", row$name, method, tolower(estimator))
  parsed <- mplus_results(file.path(kit, "returned", "mplus", paste0(name, ".out")))
  parsed <- parsed[parsed$class != "c" & !grepl("^N#", parsed$variable), , drop = FALSE]
  section <- parsed$section
  term <- ifelse(grepl(" ON$", section), tolower(parsed$variable),
                 ifelse(section %in% c("Intercepts", "Means"), "(Intercept)",
                        ifelse(section %in% c("Residual Variances", "Variances"),
                               "residual_variance",
                               ifelse(section == "Dispersion", "dispersion", NA))))
  data.frame(reference = "Mplus", analysis = row$name, method = method,
             standard_errors = if (identical(estimator, "ML")) "observed" else "robust",
             class = as.integer(parsed$class), term = term,
             estimate = parsed$estimate_precise, standard_error = parsed$standard_error_precise,
             tolerance_estimate = ifelse(parsed$saved, 1e-6, 5e-4 + 1e-8),
             tolerance_error = ifelse(parsed$saved, 1e-6, 5e-4 + 1e-8),
             log_likelihood = parsed$log_likelihood, wald_equal = NA_real_,
             stringsAsFactors = FALSE)
}

lg_rows <- function(row, method, robust) {
  name <- sprintf("%s_%s%s", row$name, method, if (robust) "_robust" else "")
  parsed <- lg_results(file.path(kit, "returned", "latentgold", paste0(name, ".lst")))
  parsed <- parsed[parsed$lhs == row$outcome, , drop = FALSE]
  # Under BCH Latent GOLD prints a negative binomial's dispersion as a fixed
  # 0.0000 without an error, although its coefficients are those of the
  # dispersed model; that row reports nothing and is left out.
  parsed <- parsed[!(parsed$section == "Variances" & is.na(parsed$standard_error)), ,
                   drop = FALSE]
  term <- ifelse(parsed$section == "Variances",
                 if (identical(row$family, "gaussian")) "residual_variance" else "dispersion",
                 term_of(parsed$rhs, row$outcome))
  data.frame(reference = "Latent GOLD", analysis = row$name, method = method,
             standard_errors = if (robust) "robust" else "model-based",
             class = as.integer(sub("^Cluster\\(([0-9]+)\\)$", "\\1", parsed$by)),
             term = term, estimate = parsed$estimate,
             standard_error = parsed$standard_error,
             tolerance_estimate = half_unit(parsed$estimate_text) + 1e-8,
             tolerance_error = half_unit(parsed$standard_error_text) + 1e-8,
             log_likelihood = attr(parsed, "log_likelihood"),
             wald_equal = parsed$wald_equal, stringsAsFactors = FALSE)
}

rows <- do.call(rbind, lapply(seq_len(nrow(analyses)), function(i) {
  row <- analyses[i, ]
  rbind(mplus_rows(row, "bch", "MLR"), mplus_rows(row, "ml", "ML"), mplus_rows(row, "ml", "MLR"),
        lg_rows(row, "bch", FALSE), lg_rows(row, "bch", TRUE),
        lg_rows(row, "ml", FALSE), lg_rows(row, "ml", TRUE))
}))
rows <- rows[!is.na(rows$term), , drop = FALSE]
fixture <- list(
  provenance = list(
    program = "Mplus; Latent GOLD", version = "Mplus 9.1.1 Demo (Mac); Latent GOLD 6.1 (Wine)",
    generated_by = "tests/equivalence/fixtures/make-step-three-regression.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), data = inputs,
    kit = "equivalence/step-three-regression",
    kit_inputs = readLines(file.path(kit, "returned", "INPUTS.md5"))),
  analyses = analyses, parameters = rows)
jsonlite::write_json(fixture, file.path("tests", "equivalence", "fixtures",
                                        "step-three-regression.json"),
                     digits = NA, pretty = TRUE, auto_unbox = TRUE)
cat("rows:", nrow(rows), "\n")
print(table(rows$reference, rows$analysis))
